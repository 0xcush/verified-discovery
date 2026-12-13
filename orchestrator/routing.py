#!/usr/bin/env python3
"""Order each role's model chain by measured outcomes instead of a hand-written preference.

The chains in `common.MODEL_CHAINS` were my guess at which model is best for research, review, revision
and planning. A guess is the wrong thing to hardcode in a system whose whole point is that claims get
checked: the evidence for which model writes better briefs is sitting in the backlog, where every brief
records the model that produced it and the score two independent reviewers gave it.

So this computes that and writes `runs/routing.json`, which `common.chain_for()` reads.

What is measured, per (role, model):

* **research** — mean merged review score of its briefs, acceptance rate, rate of runs killed at the wall
  clock, and rate of briefs blocked by the deterministic verifier. Quality is the review score; the other
  three are the ways a run wastes a budget.
* **review** — valid-output rate, mean score given, the spread of scores given, and mean absolute
  distance from the co-reviewer on the same brief. These are reported but are deliberately NOT used to
  reorder the review chain, because none of them is a quality measure. The first version of this file
  ranked reviewers on "agreement with the deterministic verifier", which scored a reviewer correct for
  accepting any brief the verifier had passed — so accepting everything scored perfectly, and the
  most lenient reviewer of the four (mean score 8.4) came out on top. That metric measured leniency and
  called it calibration. Until there is a real signal, the configured review order stands.
* **revise / plan / finish** — completion rate only. There is no quality signal for these yet, and
  inventing one would be worse than admitting it.

Exploration, so this cannot lock itself into a local optimum: any available model with no measurements
at all goes to the FRONT of the chain. Every model earns its ranking by being tried at least
`MIN_RUNS` times; below that it keeps its configured position rather than being ranked on one sample.

  routing.py build          # recompute runs/routing.json
  routing.py show [--role research]
"""
import argparse, json, os, sys
from collections import defaultdict
from common import *  # noqa

ROUTING = RUNS / "routing.json"
MIN_RUNS = int(os.environ.get("BIO_ROUTING_MIN_RUNS", "3"))


def _blocked(task):
    """Did the deterministic verifier block this brief? Critical failures are the only blocking kind.

    This read `v.get("n_critical")`, `v.get("failed")` and `v.get("failures")` — and
    `cycle.mechanical()` writes `{"passed", "n_critical_failed", "n_major_failed"}`. None of the three
    keys it looked for has ever existed, so the function returned False for every brief and the
    "blocked by the verifier" half of the research ranking's waste penalty measured nothing. Checked
    against the live backlog when it was found: 22 briefs carry a verification record, exactly one has
    `n_critical_failed > 0`, and `_blocked` reported zero.

    `passed is False` is the last resort rather than the first: the verifier withholds `passed` only
    for a critical failure (a major-only failure leaves it True), so the two agree — but the count is
    the more specific fact and is preferred where it is present.
    """
    v = task.get("verification") or {}
    for key in ("n_critical_failed", "n_critical"):
        n = v.get(key)
        if isinstance(n, (int, float)):
            return n > 0
    fails = v.get("failed") or v.get("failures") or []
    if isinstance(fails, dict):
        fails = list(fails)
    if fails:
        return any("critical" in str(f).lower() for f in fails)
    return v.get("passed") is False


def measure():
    tasks = load_backlog()["tasks"]
    research = defaultdict(lambda: {"n": 0, "scores": [], "accepted": 0, "timed_out": 0, "blocked": 0,
                                    "salvaged": 0, "durations_ms": []})
    for t in tasks:
        m = t.get("research_model")
        if not m:
            continue
        r = research[m]
        r["n"] += 1
        sc = (t.get("review_merged") or {}).get("score")
        if isinstance(sc, (int, float)):
            r["scores"].append(float(sc))
        if t.get("status") == "accepted":
            r["accepted"] += 1
        if t.get("timed_out"):
            r["timed_out"] += 1
        if t.get("salvaged"):
            r["salvaged"] += 1
        if _blocked(t):
            r["blocked"] += 1
        if isinstance(t.get("research_duration_ms"), (int, float)):
            r["durations_ms"].append(t["research_duration_ms"])

    reviewers = defaultdict(lambda: {"n": 0, "invalid": 0, "scores": [], "co_reviewer_gaps": []})
    for t in tasks:
        pair = {k: (t.get(k) or {}) for k in ("review", "review2")}
        for key, rv in pair.items():
            m = rv.get("model")
            if not m:
                continue
            s = reviewers[m]
            s["n"] += 1
            if rv.get("score") in (None, 0) and rv.get("verdict") == "reject":
                s["invalid"] += 1          # the shape `review()` writes when a reviewer returns no JSON
            if isinstance(rv.get("score"), (int, float)):
                s["scores"].append(float(rv["score"]))
            # Distance from the other reviewer of the SAME brief. This is inter-rater spread, not
            # accuracy: it says the two disagreed, never which of them was right.
            other = pair["review2" if key == "review" else "review"]
            if isinstance(rv.get("score"), (int, float)) and isinstance(other.get("score"), (int, float)) \
                    and other.get("model") and other.get("model") != m:
                s["co_reviewer_gaps"].append(abs(float(rv["score"]) - float(other["score"])))

    other = defaultdict(lambda: {"n": 0, "ok": 0})
    for ev in read_journal():
        if ev.get("event") != "end":
            continue
        role, m = ev.get("role"), ev.get("model")
        if role in (None, "research", "review", "review2") or not m:
            continue
        o = other[(role, m)]
        o["n"] += 1
        o["ok"] += 1 if ev.get("ok") else 0
    return research, reviewers, other


def _mean(xs):
    return round(sum(xs) / len(xs), 3) if xs else None


def _sd(xs):
    if len(xs) < 2:
        return None
    m = sum(xs) / len(xs)
    return round((sum((x - m) ** 2 for x in xs) / (len(xs) - 1)) ** 0.5, 3)


def _explore_after_leader(measured, unmeasured, configured):
    """Best measured model first, untried models next, remaining measured models after that.

    Putting untried models at the very front sent *every* run to an unmeasured model until it reached the
    minimum sample size — a 12-run model averaging 8.06 would have been demoted below two models with no
    record at all. Second place is the right slot for exploration: a chain is only consumed past its head
    when the leader is out of quota or fails, so this costs nothing while the best model is reachable and
    explores by itself exactly when it is not.
    """
    if not measured:
        return list(configured)
    return measured[:1] + unmeasured + measured[1:]


def rank_research(stats):
    """Rank by mean review score, penalised by the share of runs that produced nothing usable.

    A model that writes an 8-scoring brief half the time and burns the budget the other half is not
    better than one that reliably writes a 7.
    """
    ranked = []
    for m, s in stats.items():
        if s["n"] < MIN_RUNS:
            continue
        mean_score = _mean(s["scores"])
        if mean_score is None:
            continue
        waste = (s["timed_out"] + s["blocked"]) / max(1, s["n"])
        ranked.append((m, round(mean_score * (1 - 0.5 * min(1.0, waste)), 3), mean_score, waste))
    ranked.sort(key=lambda r: -r[1])
    return ranked


def build():
    research, reviewers, other = measure()
    out = {"generated_at": now(), "min_runs": MIN_RUNS, "roles": {}}

    rr = rank_research(research)
    configured = MODEL_CHAINS["research"]
    measured = [m for m, *_ in rr]
    unmeasured = [m for m in configured if m not in measured]
    out["roles"]["research"] = {
        "ranked": _explore_after_leader(measured, unmeasured, configured),
        "ranked_by_measurement": measured,
        "untried_or_undersampled": unmeasured,
        "stats": {m: {"n": s["n"], "mean_review_score": _mean(s["scores"]), "accepted": s["accepted"],
                      "timed_out": s["timed_out"], "blocked_by_verifier": s["blocked"],
                      "salvaged": s["salvaged"], "mean_duration_min": (
                          round(_mean(s["durations_ms"]) / 60000, 1) if s["durations_ms"] else None)}
                  for m, s in sorted(research.items())},
        "note": ("ranked on mean merged review score discounted by the share of runs that timed out or "
                 "were blocked by the verifier; models with fewer than %d runs are not ranked and go "
                 "first so they get measured" % MIN_RUNS)}

    out["roles"]["review"] = {
        # Not reordered. See the module docstring: every candidate signal here is confounded with
        # leniency, and a reviewer chain ranked on leniency would systematically promote the reviewer
        # least likely to catch anything.
        "ranked": list(MODEL_CHAINS["review"]),
        "ranked_by_measurement": [],
        "stats": {m: {"n": s["n"], "invalid_output": s["invalid"], "mean_score_given": _mean(s["scores"]),
                      "score_spread": _sd(s["scores"]),
                      "mean_gap_from_co_reviewer": _mean(s["co_reviewer_gaps"]),
                      "n_paired": len(s["co_reviewer_gaps"])}
                  for m, s in sorted(reviewers.items())},
        "note": ("descriptive only — NOT used to order the chain. mean_score_given is leniency, not "
                 "accuracy; score_spread near zero means the reviewer carries little information "
                 "whatever its mean; mean_gap_from_co_reviewer is disagreement, which says nothing "
                 "about which reviewer was right. The configured order stands until a real quality "
                 "signal exists.")}

    for role in ("revise", "plan", "finish"):
        rows = {m: v for (r, m), v in other.items() if r == role}
        ranked = sorted(((m, round(v["ok"] / max(1, v["n"]), 3)) for m, v in rows.items()
                         if v["n"] >= MIN_RUNS), key=lambda r: -r[1])
        measured_r = [m for m, _ in ranked]
        cfg = MODEL_CHAINS.get(role if role in MODEL_CHAINS else "research")
        out["roles"][role] = {"ranked": _explore_after_leader(measured_r, [m for m in cfg if m not in measured_r], cfg),
                              "ranked_by_measurement": measured_r,
                              "stats": {m: v for m, v in sorted(rows.items())},
                              "note": "completion rate only; no quality signal exists for this role yet"}
    ROUTING.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("build", "show"))
    ap.add_argument("--role")
    a = ap.parse_args()
    out = build() if a.cmd == "build" else (json.loads(ROUTING.read_text()) if ROUTING.exists() else build())
    if a.role:
        print(json.dumps(out["roles"].get(a.role, {}), indent=2))
    else:
        print(json.dumps(out, indent=2)[:6000])


if __name__ == "__main__":
    main()
