#!/usr/bin/env python3
"""Meta-evaluation: is the system actually getting better, and are its judges trustworthy?

Writes runs/evaluation.json. Everything here is computed from the journal, the backlog and the per-brief
artifacts; no model is asked for an opinion.

The reviewer-reliability block exists because 2026 meta-evaluations put LLM-judge accuracy below 55%.
If this system's reviewers disagree with each other, or systematically disagree with the deterministic
verifier, then review scores are noise and should not be presented as evidence of quality.
"""
import json, statistics, subprocess, sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))
from common import BRIEFS, RUNS, load_backlog, read_journal, now  # noqa: E402

OUT = RUNS / "evaluation.json"


def jload(p):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return None


def boot_mean_ci(xs, n_boot=4000, seed=11):
    """Percentile bootstrap interval for a mean, or ``[None, None]`` when there is no interval.

    One observation used to return ``[xs[0], xs[0]]`` — a **zero-width** interval, which is the exact
    shape `verify.check_fake_precision` fails as critical in a brief, published by the system's own
    meta-evaluation. Every bootstrap resample of a single value is that value, so the interval is
    arithmetically correct and scientifically empty: it asserts certainty from one sample. `score_trend`
    buckets by day, so a day on which one brief was finalised would have carried it, and the dashboard
    draws a `ci` as a band.

    A degenerate bootstrap is not a certainty, so there is no interval to report and the fields say so.
    """
    import random
    if not xs or len(xs) < 2:
        return [None, None]
    rng = random.Random(seed)
    means = sorted(statistics.fmean(rng.choices(xs, k=len(xs))) for _ in range(n_boot))
    lo, hi = round(means[int(0.025 * n_boot)], 2), round(means[int(0.975 * n_boot)], 2)
    # A sample of identical values resamples to identical values, so the interval collapses — and that
    # is still a zero-width interval, whatever produced it. Three briefs that all scored 7 say nothing
    # about the population; reporting [7.0, 7.0] would assert that they do. No interval, same as n < 2.
    return [None, None] if lo == hi else [lo, hi]


def artifacts():
    """Per-brief view combining backlog, reviews, verification and replication."""
    rows = []
    for t in load_backlog()["tasks"]:
        d = BRIEFS / t["slug"]
        r1, r2 = jload(d / "review.json"), jload(d / "review2.json")
        rows.append({
            "slug": t["slug"], "status": t.get("status"), "domain": t.get("domain", "biodiversity"),
            "finalized_at": t.get("finalized_at") or t.get("updated_at") or t.get("created_at"),
            "result": jload(d / "result.json"), "review": r1, "review2": r2,
            "verification": jload(d / "verification.json"), "replication": jload(d / "replication.json"),
            "research_model": t.get("research_model"), "duration_ms": t.get("research_duration_ms"),
        })
    return [r for r in rows if r["result"] or r["review"]]


def score_of(row):
    s = [x["score"] for x in (row["review"], row["review2"]) if x and isinstance(x.get("score"), (int, float)) and not x.get("invalid")]
    return statistics.fmean(s) if s else None


def main():
    rows, J = artifacts(), read_journal()

    # ---- score trend over time -------------------------------------------------
    by_day = defaultdict(list)
    for r in rows:
        s = score_of(r)
        if s is not None and r["finalized_at"]:
            by_day[str(r["finalized_at"])[:10]].append(s)
    trend = [{"date": d, "mean_score": round(statistics.fmean(v), 2), "n": len(v), "ci": boot_mean_ci(v)}
             for d, v in sorted(by_day.items())]

    # ---- per-model, per-role performance ---------------------------------------
    runs = defaultdict(lambda: {"n": 0, "ok": 0, "dur": [], "out_tokens": 0})
    for j in J:
        if j.get("event") != "end":
            continue
        k = (j.get("model") or "?", j.get("role") or "?")
        runs[k]["n"] += 1
        runs[k]["ok"] += 1 if j.get("ok") else 0
        if j.get("duration_ms"):
            runs[k]["dur"].append(j["duration_ms"])
        runs[k]["out_tokens"] += (j.get("usage") or {}).get("outputTokens", 0)
    model_scores = defaultdict(list)
    for r in rows:
        s = score_of(r)
        if s is not None and r["research_model"]:
            model_scores[(r["research_model"], "research")].append(s)
    by_model = []
    for (m, role), v in sorted(runs.items(), key=lambda kv: -kv[1]["n"]):
        sc = model_scores.get((m, role), [])
        by_model.append({"model": m, "role": role, "n": v["n"], "ok_rate": round(v["ok"] / v["n"], 2) if v["n"] else None,
                         "mean_duration_ms": int(statistics.fmean(v["dur"])) if v["dur"] else None,
                         "out_tokens": v["out_tokens"],
                         "mean_score": round(statistics.fmean(sc), 2) if sc else None, "n_scored": len(sc)})

    # ---- reviewer reliability: are the judges worth listening to? ---------------
    pairs = [(r["review"]["score"], r["review2"]["score"]) for r in rows
             if r["review"] and r["review2"] and not r["review"].get("invalid") and not r["review2"].get("invalid")
             and isinstance(r["review"].get("score"), (int, float)) and isinstance(r["review2"].get("score"), (int, float))]
    verdict_pairs = [(r["review"].get("verdict"), r["review2"].get("verdict")) for r in rows
                     if r["review"] and r["review2"] and not r["review"].get("invalid") and not r["review2"].get("invalid")]
    # Does an LLM reviewer's verdict agree with the deterministic verifier's pass/fail?
    agree, n_vv = 0, 0
    for r in rows:
        v, rv = r["verification"], r["review"]
        if not v or not rv or rv.get("invalid"):
            continue
        n_vv += 1
        reviewer_ok = rv.get("verdict") == "accept"
        if reviewer_ok == bool(v.get("passed")):
            agree += 1
    reliability = {
        "n_pairs": len(pairs),
        "inter_reviewer_mae": round(statistics.fmean(abs(a - b) for a, b in pairs), 2) if pairs else None,
        "inter_reviewer_agreement_rate": round(sum(1 for a, b in verdict_pairs if a == b) / len(verdict_pairs), 2) if verdict_pairs else None,
        "verifier_vs_reviewer_agreement": round(agree / n_vv, 2) if n_vv else None,
        "n_verifier_compared": n_vv,
        "note": "Inter-reviewer MAE is on the 0-10 rubric. Verifier agreement is the fraction of briefs where "
                "the first reviewer's accept/not-accept matches the deterministic verifier's pass/fail. Low "
                "agreement means the reviewers are not tracking mechanical correctness, which is why the "
                "verifier, not the reviewer, gates acceptance.",
    }

    # ---- calibration: does stated confidence predict outcomes? ------------------
    calib = []
    for r in rows:
        res, s = r["result"], score_of(r)
        if not res or not isinstance(res.get("confidence"), (int, float)):
            continue
        calib.append({"slug": r["slug"], "worker_confidence": res["confidence"], "review_score": s,
                      "replicated": bool((r["replication"] or {}).get("ok")),
                      "verified": bool((r["verification"] or {}).get("passed")),
                      "status": r["status"], "domain": r["domain"]})
    xs = [(c["worker_confidence"], c["review_score"]) for c in calib if c["review_score"] is not None]
    corr = None
    if len(xs) >= 3:
        a = [p[0] for p in xs]; b = [p[1] for p in xs]
        try:
            corr = round(statistics.correlation(a, b), 2)
        except statistics.StatisticsError:
            corr = None

    # ---- verifier pass rates by check ------------------------------------------
    check_stats = defaultdict(lambda: {"n": 0, "failed": 0, "severity": None})
    for r in rows:
        for c in (r["verification"] or {}).get("checks", []):
            cs = check_stats[c["name"]]
            cs["n"] += 1
            cs["failed"] += 0 if c["passed"] else 1
            cs["severity"] = c.get("severity")
    checks = [{"name": k, "n": v["n"], "failed": v["failed"], "severity": v["severity"],
               "pass_rate": round(1 - v["failed"] / v["n"], 2) if v["n"] else None}
              for k, v in sorted(check_stats.items(), key=lambda kv: -kv[1]["failed"])]

    # ---- capability gaps requested by workers ----------------------------------
    gaps = defaultdict(int)
    for r in rows:
        for g in (r["result"] or {}).get("capability_gaps", []) or []:
            gaps[str(g).strip()[:160]] += 1
    gap_rows = [{"gap": g, "n_requests": n, "status": "open"} for g, n in sorted(gaps.items(), key=lambda kv: -kv[1])]

    # ---- process versions: tie outcomes to the contract that produced them ------
    try:
        log = subprocess.check_output(
            ["git", "-C", str(REPO), "log", "--follow", "--format=%h|%aI|%s", "--", "AGENTS.md"], text=True).strip().splitlines()
    except Exception:
        log = []
    versions = []
    for i, line in enumerate(log):
        h, d, msg = line.split("|", 2)
        versions.append({"version": f"v{len(log) - i}", "commit": h, "date": d[:10], "note": msg[:110]})

    n_verified = sum(1 for r in rows if (r["verification"] or {}).get("passed"))
    n_with_verif = sum(1 for r in rows if r["verification"])
    n_repl = sum(1 for r in rows if (r["replication"] or {}).get("ok"))
    n_with_repl = sum(1 for r in rows if r["replication"])
    scores = [s for s in (score_of(r) for r in rows) if s is not None]

    out = {
        "generated_at": now(),
        "summary": {
            "n_briefs": len(rows),
            "mean_score": round(statistics.fmean(scores), 2) if scores else None,
            "mean_score_ci": boot_mean_ci(scores),
            "verifier_pass_rate": round(n_verified / n_with_verif, 2) if n_with_verif else None,
            "n_verified": n_verified, "n_with_verification": n_with_verif,
            "replication_rate": round(n_repl / n_with_repl, 2) if n_with_repl else None,
            "n_replicated": n_repl, "n_with_replication": n_with_repl,
            "confidence_score_correlation": corr,
        },
        "score_trend": trend,
        "by_model": by_model,
        "reviewer_reliability": reliability,
        "calibration": calib,
        "verifier_checks": checks,
        "capability_gaps": gap_rows,
        "process_versions": versions,
    }
    OUT.write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print(json.dumps(out["summary"], indent=1))
    return out


if __name__ == "__main__":
    main()
