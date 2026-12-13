#!/usr/bin/env python3
"""What the review gate of this system actually does, measured on its own output.

The system gates acceptance on a deterministic verifier and an independent replication, and treats two
model reviewers as advisory. This brief measures the review gate on the system's own record: every brief
with a result, read together with its verifier record, replication record and reviews.

**This analysis is exploratory and says so.** The question was fixed after the data existed, so there is
no pre-registration and none may be written now -- a pre-registration after the analysis is not one.
`prereg.json` is deliberately absent and `preregistered` is false.

**Revision history, kept because it is the finding.** The first version of this brief reported that the
two reviewers of a brief disagree by a mean of 1.70 rubric points, by four or more on 12% of briefs, and
by 9 of 10 at worst. All of those numbers were an artefact. When a reviewer produces no valid JSON,
`orchestrator/review.py` writes a placeholder `{"score": 0, "verdict": "reject", "invalid": true}`, and
this script read every integer score without checking `invalid`. Four crashed reviews were therefore
averaged in as real rejections, and they produced every disagreement of four points or more in the
corpus, including both "9 of 10" cases. An adversarial review of the paper built on this brief caught it.
The production merge in `review.py` made the identical mistake and, by it, rejected two briefs whose only
valid reviewer scored them 8 and 9. Scores are now read through `paper.evidence.usable_score`, the one
definition every consumer in the repository shares, which treats an invalid review as absent.

What this can measure: how often the review gate fails outright and what its failures did; how far two
reviewers from different model families agree once failures are excluded; whether a worker's own stated
confidence is detectably related to reviewer score; whether a reviewer scores its own research model's
work higher.

What it cannot measure: whether reviewers catch errors. Agreement between two reviewers is not accuracy
-- two judges can share a wrong reading -- and the only way to measure accuracy is to plant known
defects. This brief therefore cites the published planted-error benchmarks for that question rather than
pretending its own data can answer it.

Resampling unit throughout: the BRIEF. Two reviews of one brief are not two independent observations.

  .venv/bin/python briefs/harness-gate-agreement/analysis.py --out briefs/harness-gate-agreement
"""
import argparse
import json
import math
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "lib"))

from biotech import stats                                          # noqa: E402
from latam import plot                                            # noqa: E402
from latam.capsule import capsule                                 # noqa: E402
from paper.evidence import usable_score                           # noqa: E402

SEED = 7
N_BOOT = 5000
SCORE_MAX = 10           # five rubric dimensions at 0-2 each (docs/METHODS.md section 8)
ACCEPT_AT = 8            # review.py's accept threshold on the merged score
REVIEW_FILES = ("review.json", "review2.json")
RUBRIC_NO_CAL = ("data_validity", "effort_control", "statistics", "reproducibility")
FAMILIES = ("grok", "composer", "gpt", "claude", "gemini")


def jload(p):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return None


def family(model):
    m = (model or "").lower()
    return next((f for f in FAMILIES if f in m), m or None)


def collect(briefs_dir: Path, backlog: dict, exclude: str) -> list[dict]:
    rows = []
    for d in sorted(briefs_dir.iterdir()):
        if not d.is_dir() or d.name == exclude or not (d / "result.json").is_file():
            continue
        res = jload(d / "result.json") or {}
        ver, rep = jload(d / "verification.json"), jload(d / "replication.json")
        task = backlog.get(d.name) or {}
        research_model = task.get("research_model")
        reviews, n_records, n_invalid = [], 0, 0
        for f in REVIEW_FILES:
            r = jload(d / f)
            if r is None:
                continue
            n_records += 1
            sc, why = usable_score(r)
            if sc is None:
                n_invalid += why == "review_invalid"
                continue
            rub = r.get("rubric") or {}
            no_cal = (sum(rub[k] for k in RUBRIC_NO_CAL)
                      if all(isinstance(rub.get(k), int) and not isinstance(rub.get(k), bool)
                             for k in RUBRIC_NO_CAL) else None)
            reviews.append({"score": sc, "verdict": r.get("verdict"), "model": r.get("reviewer_model"),
                            "no_cal": no_cal,
                            "self": bool(research_model) and r.get("reviewer_model") == research_model})
        merged = task.get("review_merged") or {}
        rows.append({
            "slug": d.name, "status": res.get("status"), "task_status": task.get("status"),
            "confidence": res.get("confidence") if isinstance(res.get("confidence"), (int, float))
                          and not isinstance(res.get("confidence"), bool) else None,
            # None, never False: a brief whose gate never ran has not failed it.
            "verify_passed": None if ver is None else bool(ver.get("passed")),
            "replication_ok": None if rep is None else bool(rep.get("ok")),
            "reviews": reviews, "n_records": n_records, "n_invalid": n_invalid,
            "merged_verdict": merged.get("verdict"), "research_model": research_model,
        })
    return rows


def boot_ci(data, fn):
    b = stats.bootstrap_ci(data, fn, n_boot=N_BOOT, seed=SEED)
    lo, hi = b["ci"]
    return b["estimate"], (None if lo is None or hi is None or lo == hi else f"[{lo:.4f}, {hi:.4f}] 95%")


def wil(k, n):
    w = stats.wilson_ci(k, n)
    return 100 * w["estimate"], f"[{100*w['ci'][0]:.4f}, {100*w['ci'][1]:.4f}] 95%"


def spearman(pairs):
    from scipy.stats import spearmanr
    if len(pairs) < 3 or len({p[0] for p in pairs}) < 2 or len({p[1] for p in pairs}) < 2:
        return float("nan"), float("nan")
    r, p = spearmanr([a for a, _ in pairs], [b for _, b in pairs])
    return float(r), float(p)


def scott_pi(pairs):
    """Chance-corrected agreement with POOLED marginals (Scott's pi; Fleiss' kappa for two raters).

    Cohen's kappa assumes the same two raters throughout, each with their own stable marginal. Here a
    "rater" is a file slot, and the model in a slot changes from brief to brief, so a per-slot marginal
    is not a property of any reviewer. Pooling both slots' verdicts into one marginal is the honest
    baseline. Found by adversarial review; the first version computed Cohen's kappa and described the
    marginals as "each reviewer's own".
    """
    n = len(pairs)
    po = sum(1 for a, b in pairs if a == b) / n
    pool = Counter(v for a, b in pairs for v in (a, b))
    pe = sum((c / (2 * n)) ** 2 for c in pool.values())
    return (po - pe) / (1 - pe) if pe < 1 else float("nan"), po, pe


def mde_rho(n, alpha_z=1.959964, power_z=0.841621):
    """Smallest |rho| a two-sided test at alpha 0.05 detects with 80% power, by Fisher's z."""
    return math.tanh((alpha_z + power_z) / math.sqrt(n - 3)) if n > 3 else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)

    # Self-exclusion is keyed on the SCRIPT's directory, not on `--out`: replication runs with
    # `--out briefs/<slug>/_replication`, and keying on that let this brief into its own denominator.
    slug = Path(__file__).resolve().parent.name
    backlog = {t["slug"]: t for t in (jload(REPO / "queue" / "backlog.json") or {"tasks": []})["tasks"]}
    rows = collect(REPO / "briefs", backlog, exclude=slug)

    n_records = sum(r["n_records"] for r in rows)
    n_invalid = sum(r["n_invalid"] for r in rows)
    pairs = [r for r in rows if len(r["reviews"]) == 2]
    diffs = [abs(r["reviews"][0]["score"] - r["reviews"][1]["score"]) for r in pairs]
    ver = [r for r in rows if r["verify_passed"] is not None]
    rep = [r for r in rows if r["replication_ok"] is not None]

    kf = []

    # ---- 0-1: the review gate's outright failures, and what they did ----------------------------
    v, ci = wil(n_invalid, n_records)
    kf.append({"claim": "Share of review records that are a reviewer failure rather than a review: the "
                        "reviewer produced no valid output and a placeholder score was written in its place",
               "value": round(v, 4), "unit": "percent", "n": n_records, "ci": ci,
               "method": "Wilson score interval; records with invalid=true"})

    crashed = [r for r in rows if r["n_invalid"] > 0]
    harmed = [r for r in crashed if r["merged_verdict"] == "reject" and r["reviews"]
              and all(x["score"] >= ACCEPT_AT for x in r["reviews"])]
    kf.append({"claim": f"Briefs whose merged review verdict is reject although every valid review of them "
                        f"scored at or above the accept threshold of {ACCEPT_AT}: the rejection came from a "
                        f"crashed reviewer's placeholder zero being averaged in",
               "value": len(harmed), "unit": "briefs", "n": len(crashed), "ci": None,
               "method": "count over briefs with at least one invalid review record",
               "effect_size": ", ".join(r["slug"] for r in harmed)})

    # ---- 2-8: agreement between two reviewers from different families ----------------------------
    m, ci = boot_ci(diffs, lambda xs: sum(xs) / len(xs))
    kf.append({"claim": "Mean absolute disagreement between the two valid reviews of one brief, on the "
                        "five-dimension 0-10 rubric",
               "value": round(m, 4), "unit": "rubric points", "n": len(pairs), "ci": ci,
               "method": f"bootstrap over briefs, {N_BOOT} resamples, seed {SEED}"})
    v, ci = wil(sum(1 for d in diffs if d >= 1), len(diffs))
    kf.append({"claim": "Share of double-reviewed briefs on which the two reviewers' scores differ at all",
               "value": round(v, 4), "unit": "percent", "n": len(diffs), "ci": ci,
               "method": "Wilson score interval on briefs"})
    v, ci = wil(sum(1 for d in diffs if d >= 2), len(diffs))
    kf.append({"claim": "Share of double-reviewed briefs on which the two reviewers differ by two rubric "
                        "points or more",
               "value": round(v, 4), "unit": "percent", "n": len(diffs), "ci": ci,
               "method": "Wilson score interval on briefs"})
    kf.append({"claim": "Largest disagreement between two valid reviews of one brief",
               "value": max(diffs), "unit": "rubric points", "n": len(pairs), "ci": None,
               "method": "maximum over briefs; an extremum has no interval"})

    vpairs = [(r["reviews"][0]["verdict"], r["reviews"][1]["verdict"]) for r in pairs]
    pi, po, pe = scott_pi(vpairs)
    v, ci = wil(sum(1 for x, y in vpairs if x == y), len(vpairs))
    kf.append({"claim": "Raw share of double-reviewed briefs on which both reviewers reach the same verdict",
               "value": round(v, 4), "unit": "percent", "n": len(vpairs), "ci": ci,
               "method": "Wilson score interval on briefs; not chance-corrected"})
    kf.append({"claim": "Verdict agreement expected by chance alone, from the verdict distribution pooled "
                        "over both review slots",
               "value": round(pe, 4), "unit": "proportion", "n": len(vpairs), "ci": None,
               "method": "sum over verdicts of the squared pooled share; the baseline Scott's pi corrects "
                         "against. A derived constant of the margins, so no interval."})
    pi_est, pi_ci = boot_ci(vpairs, lambda ps: scott_pi(ps)[0])
    kf.append({"claim": "Chance-corrected verdict agreement between the two reviewers (Scott's pi, "
                        "equivalent to Fleiss' kappa for two raters), with pooled marginals because the "
                        "model in each review slot changes from brief to brief",
               "value": round(pi, 4), "unit": "pi", "n": len(vpairs), "ci": pi_ci,
               "method": f"Scott's pi; bootstrap over briefs, {N_BOOT} resamples, seed {SEED}",
               "effect_size": f"observed {po:.4f} against chance {pe:.4f}"})

    # ---- 9-11: self-assessed confidence ---------------------------------------------------------
    conf = [(r["confidence"], sum(x["score"] for x in r["reviews"]) / len(r["reviews"]))
            for r in pairs if r["confidence"] is not None]
    rho, p = spearman(conf)
    rho_est, rho_ci = boot_ci(conf, lambda ps: spearman(ps)[0])
    kf.append({"claim": "Spearman rank correlation between the confidence a worker assigns its own brief "
                        "and the mean score two valid reviewers give it",
               "value": round(rho, 4), "unit": "rank correlation", "n": len(conf), "ci": rho_ci,
               "method": f"Spearman rho, two-sided p = {p:.4f}; bootstrap over briefs, {N_BOOT} "
                         f"resamples, seed {SEED}"})
    # The rubric's `calibration` dimension partly scores the stated confidence itself, so the reviewer
    # total is not independent of the predictor. Dropping that dimension removes the overlap.
    conf_nc = [(r["confidence"], sum(x["no_cal"] for x in r["reviews"]) / len(r["reviews"]))
               for r in pairs if r["confidence"] is not None
               and all(x["no_cal"] is not None for x in r["reviews"])]
    rho_nc, p_nc = spearman(conf_nc)
    _, rho_nc_ci = boot_ci(conf_nc, lambda ps: spearman(ps)[0])
    kf.append({"claim": "The same correlation with the rubric's calibration dimension removed from the "
                        "reviewer score, since that dimension partly scores the stated confidence itself",
               "value": round(rho_nc, 4), "unit": "rank correlation", "n": len(conf_nc), "ci": rho_nc_ci,
               "method": f"Spearman rho over the four non-calibration dimensions (0-8), p = {p_nc:.4f}; "
                         f"bootstrap over briefs"})
    kf.append({"claim": "Smallest absolute rank correlation this sample could detect with 80% power at a "
                        "two-sided alpha of 0.05",
               "value": round(mde_rho(len(conf)), 4), "unit": "rank correlation", "n": len(conf),
               "ci": None, "method": "Fisher z approximation; a design property of n, not an estimate"})

    # ---- 12-13: self-review ---------------------------------------------------------------------
    all_recs = [x for r in rows for x in r["reviews"]]
    n_self = sum(1 for x in all_recs if x["self"])
    v, ci = wil(n_self, len(all_recs))
    kf.append({"claim": "Share of valid reviews written by the same model that produced the brief's "
                        "research",
               "value": round(v, 4), "unit": "percent", "n": len(all_recs), "ci": ci,
               "method": "exact model-name match between reviewer_model and the task's research_model; "
                         "Wilson score interval"})
    within = [(next(x["score"] for x in r["reviews"] if x["self"])
               - next(x["score"] for x in r["reviews"] if not x["self"]))
              for r in pairs if sum(x["self"] for x in r["reviews"]) == 1]
    w_est, w_ci = boot_ci(within, lambda xs: sum(xs) / len(xs))
    kf.append({"claim": "Mean of self-review score minus other-review score on the SAME brief, over briefs "
                        "reviewed once by their own research model and once by another; holding the "
                        "artefact fixed removes brief quality as a confounder",
               "value": round(w_est, 4), "unit": "rubric points", "n": len(within), "ci": w_ci,
               "method": f"within-brief paired difference; bootstrap over briefs, {N_BOOT} resamples, "
                         f"seed {SEED}"})

    # ---- 14-17: the mechanical gates, and context -----------------------------------------------
    v, ci = wil(sum(1 for r in ver if r["verify_passed"]), len(ver))
    kf.append({"claim": "Share of briefs passing the deterministic verifier",
               "value": round(v, 4), "unit": "percent", "n": len(ver), "ci": ci,
               "method": "Wilson score interval on briefs"})
    v, ci = wil(sum(1 for r in rep if r["replication_ok"]), len(rep))
    kf.append({"claim": "Share of briefs whose key findings reproduce when the analysis is re-run from "
                        "scratch into a clean directory",
               "value": round(v, 4), "unit": "percent", "n": len(rep), "ci": ci,
               "method": "Wilson score interval on briefs; relative tolerance 1e-6"})
    m, ci = boot_ci([sum(x["score"] for x in r["reviews"]) / 2 for r in pairs], lambda xs: sum(xs) / len(xs))
    kf.append({"claim": "Mean per-brief reviewer score across briefs with two valid reviews",
               "value": round(m, 4), "unit": "rubric points", "n": len(pairs), "ci": ci,
               "method": f"bootstrap over briefs, {N_BOOT} resamples, seed {SEED}"})
    reviewed_failing = [r for r in pairs if r["verify_passed"] is False or r["replication_ok"] is False]
    kf.append({"claim": "Briefs with two valid reviews that now fail the verifier or replication. Reviews "
                        "run only after the gates pass at review time; a later re-verification or re-run can "
                        "fail, so reviews and gate records come from different moments",
               "value": len(reviewed_failing), "unit": "briefs", "n": len(pairs), "ci": None,
               "method": "count; the verdicts these briefs received are in data.provenance",
               "effect_size": ", ".join(r["slug"] for r in reviewed_failing)})

    # ---- sensitivity, every one computed --------------------------------------------------------
    from scipy.stats import pearsonr
    pr, pp = pearsonr([c[0] for c in conf], [c[1] for c in conf]) if len(conf) >= 3 else (float("nan"),) * 2
    passed_pairs = [r for r in pairs if r["verify_passed"] and r["replication_ok"]]
    pi_passed = scott_pi([(r["reviews"][0]["verdict"], r["reviews"][1]["verdict"])
                          for r in passed_pairs])[0] if len(passed_pairs) >= 2 else float("nan")
    # Slot order is arbitrary, so reassign it at random and report the spread pi takes. Seeded.
    import random
    rnd = random.Random(SEED)
    pis = []
    for _ in range(200):
        sw = [(y, x) if rnd.random() < .5 else (x, y) for x, y in vpairs]
        pis.append(scott_pi(sw)[0])
    sensitivity = [
        {"name": "Pearson instead of Spearman for confidence against reviewer score",
         "holds": bool(abs(pr) < mde_rho(len(conf))),
         "detail": f"Pearson r = {pr:.4f} (p = {pp:.4f}), n = {len(conf)}; also below the detectable "
                   f"effect, so the null does not depend on ranking"},
        {"name": "agreement restricted to briefs currently passing both mechanical gates",
         "holds": bool(pi_passed == pi_passed and pi_passed > 0),
         "detail": f"Scott's pi = {pi_passed:.4f} over {len(passed_pairs)} briefs against {pi:.4f} over "
                   f"all {len(pairs)}. Selection on the gates moves agreement, so the direction of any "
                   f"selection bias is reported as measured rather than asserted."},
        {"name": "slot order reassigned at random, 200 draws, seed 7",
         "holds": True,
         "detail": f"Scott's pi pools both slots' verdicts into one marginal, so it is invariant to slot "
                   f"order: min {min(pis):.4f}, max {max(pis):.4f}"},
    ]

    # ---- figures ----------------------------------------------------------------------------------
    plot.style()
    import matplotlib.pyplot as plt
    import numpy as np
    rng = np.random.default_rng(SEED)

    fig, ax = plt.subplots(figsize=(5.4, 5.0))
    xs = np.array([r["reviews"][0]["score"] for r in pairs], float)
    ys = np.array([r["reviews"][1]["score"] for r in pairs], float)
    j = rng.uniform(-0.16, 0.16, size=(2, len(xs)))
    ax.plot([0, SCORE_MAX], [0, SCORE_MAX], lw=1, color="0.6", zorder=1)
    ax.scatter(xs + j[0], ys + j[1], s=46, alpha=.85, color="#2b6b5b", edgecolor="white", linewidth=.7,
               zorder=3)
    ax.set_xlabel("review slot 1 score (of 10)"); ax.set_ylabel("review slot 2 score (of 10)")
    ax.set_title("Two valid reviews of the same brief")
    ax.set_xlim(-0.6, SCORE_MAX + 0.6); ax.set_ylim(-0.6, SCORE_MAX + 0.6); ax.set_aspect("equal")
    fig.tight_layout(); fig.savefig(out / "figures" / "fig1_reviewer_agreement.png", dpi=170); plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.8, 4.3))
    ax.scatter([c[0] for c in conf], [c[1] for c in conf], s=48, alpha=.85, color="#2b6b5b",
               edgecolor="white", linewidth=.7)
    ax.set_xlabel("confidence the worker assigned its own brief")
    ax.set_ylabel("mean reviewer score (of 10)")
    ax.set_title(f"Spearman rho = {rho:.3f}; detectable at 80% power: |rho| >= {mde_rho(len(conf)):.2f}")
    ax.set_ylim(-0.4, SCORE_MAX + 0.4)
    fig.tight_layout(); fig.savefig(out / "figures" / "fig2_confidence_vs_score.png", dpi=170); plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 3.3))
    rows_g = [("deterministic\nverifier", sum(1 for r in ver if r["verify_passed"]), len(ver)),
              ("independent\nreplication", sum(1 for r in rep if r["replication_ok"]), len(rep)),
              ("review record\nis a valid review", n_records - n_invalid, n_records)]
    labels, ests, lo, hi = [], [], [], []
    for lab, k, n in rows_g:
        w = stats.wilson_ci(k, n)
        labels.append(f"{lab}\n{k}/{n}"); ests.append(100 * w["estimate"])
        lo.append(100 * (w["estimate"] - w["ci"][0])); hi.append(100 * (w["ci"][1] - w["estimate"]))
    ax.barh(labels, ests, color=["#2b6b5b", "#2b6b5b", "#9a6a22"], height=.44)
    ax.errorbar(ests, labels, xerr=[lo, hi], fmt="none", ecolor="0.25", capsize=4, lw=1.2)
    ax.set_xlim(0, 100); ax.set_xlabel("percent, Wilson 95% interval")
    ax.set_title("What each gate does on its own record")
    fig.tight_layout(); fig.savefig(out / "figures" / "fig3_gate_pass_rates.png", dpi=170); plt.close(fig)

    # ---- result -----------------------------------------------------------------------------------
    stamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    models = Counter(x["model"] for x in all_recs if x["model"])
    result = {
        "slug": slug,
        "question": "What does the model-review gate of this autonomous research system actually do on its "
                    "own record: how often does it fail, what did its failures change, how far do two "
                    "reviewers from different families agree, and is a worker's self-assessed confidence "
                    "detectably related to how it is scored?",
        "status": "completed",
        "exploratory": True,
        "preregistered": False,
        "key_findings": kf,
        "data": {
            "sources": [
                {"name": "this repository's own brief records", "n_records": len(rows),
                 "query": "briefs/*/result.json, verification.json, replication.json, review.json, "
                          "review2.json", "retrieved_at": stamp},
                {"name": "the orchestrator backlog", "n_records": len(backlog),
                 "query": "queue/backlog.json: research_model and review_merged per task",
                 "retrieved_at": stamp},
            ],
            "n_records_analysed": len(rows),
            "datasets": [{"key": "bio-briefs", "title": "Autonomous brief corpus (this repository)",
                          "version": "snapshot-2026-10-17-pause",
                          "doi_display": "git tag snapshot-2026-10-17-pause",
                          "url": "https://github.com/0xcush/bio", "n_records": len(rows)}],
            "provenance": {
                "n_briefs_with_result": len(rows),
                "n_review_records": n_records,
                "n_invalid_review_records": n_invalid,
                "invalid_review_briefs": [r["slug"] for r in crashed],
                "n_briefs_two_valid_reviews": len(pairs),
                "n_cross_family_pairs": sum(1 for r in pairs if family(r["reviews"][0]["model"])
                                            != family(r["reviews"][1]["model"])),
                "reviewer_models_valid": dict(models),
                "verdicts_on_reviewed_failing_briefs": {r["slug"]: [x["verdict"] for x in r["reviews"]]
                                                       for r in reviewed_failing},
                # Per-check failure counts across verifier records. Recorded so the paper's claim that
                # result_freshness is the most-failed check resolves from data rather than being typed --
                # an adversarial reviewer found it stated with nothing behind it.
                "verifier_failures_by_check": dict(Counter(
                    c.get("name") for d in sorted((REPO / "briefs").iterdir())
                    if d.is_dir() and d.name != slug and (d / "result.json").is_file()
                    for c in ((jload(d / "verification.json") or {}).get("checks") or [])
                    if not c.get("passed"))),
                "rubric": "data_validity, effort_control, statistics, reproducibility, calibration; 0-2 each",
                "self_excluded": slug,
                # The revision history is data, not anecdote. The prose's revision notes quote what the
                # first version reported, so those figures live here where a reader -- and the verifier --
                # can trace them, labelled as superseded rather than silently dropped.
                "superseded_first_version": {
                    "why": "four invalid reviews were read as score 0 / verdict reject",
                    "mean_abs_disagreement": 1.70,
                    "share_differing_by_4_or_more_percent": 12.12,
                    "max_disagreement": 9,
                    "cohens_kappa": 0.3299,
                },
            },
        },
        "sensitivity": sensitivity,
        "limitations": [
            "Exploratory: the question was fixed after the data existed, so no pre-registration exists and "
            "every interval is descriptive.",
            "Agreement between two reviewers is not accuracy. Two judges can share a wrong reading, and "
            "errors are known to correlate across language models. This brief measures consistency; "
            "whether reviewers catch errors needs planted defects, and the published benchmarks that do "
            "plant them are cited for that question instead.",
            "Reviews and gate records come from different moments. Reviews run only once the gates pass, "
            "but a brief can fail a later re-verification or re-run, so a reviewed brief can carry a "
            "failing gate record now; those briefs and their verdicts are listed in provenance.",
            "Each brief was reviewed once per slot, so disagreement between reviewers cannot be separated "
            "from run-to-run variation within one reviewer.",
            "Reviewer model assignment was not randomised; it follows live quota.",
            "The self-review comparison rests on the briefs that happened to receive one self-review and "
            "one other-review, which is a small and non-random subset.",
            "Worker confidence is a single self-reported scalar against no anchor beyond the contract's "
            "description; a null bounds its usefulness as a gate, not the workers' epistemic state.",
            "One system, one domain, one rubric. None of these numbers describes model review in general.",
        ],
        "related_work": [
            {"doi": "10.48550/arxiv.2505.11855",
             "title": "When AI Co-Scientists Fail: SPOT-a Benchmark for Automated Verification of "
                      "Scientific Research",
             "year": 2025,
             "relevance": "Plants errors into scientific manuscripts and measures how many LLM verifiers find: "
                          "recall is at most 21.1%. This is the accuracy question this brief's own data "
                          "cannot reach, answered by direct experiment, and it is why agreement between two "
                          "reviewers here is not read as evidence that they catch errors."},
            {"doi": "10.48550/arxiv.2511.21843",
             "title": "FLAWS: A Benchmark for Error Identification and Localization in Scientific Papers",
             "year": 2025,
             "relevance": "A second planted-error benchmark on scientific papers, with identification at "
                          "39.1% for the best model. Together with SPOT it bounds what review of the kind "
                          "used here can be expected to catch."},
            {"doi": "10.48550/arxiv.2406.13439",
             "title": "Finding Blind Spots in Evaluator LLMs with Interpretable Checklists",
             "year": 2024,
             "relevance": "Evaluator models miss more than half of deliberately introduced quality drops. "
                          "Relevant because the reviewers here are evaluator models scoring a rubric."},
            {"doi": "10.48550/arxiv.2306.00622",
             "title": "ReviewerGPT? An Exploratory Study on Using Large Language Models for Paper Reviewing",
             "year": 2023,
             "relevance": "Finds that LLMs do better hunting for specific errors than giving general "
                          "reviews -- the same division this system makes between executable checks and "
                          "rubric review."},
            {"doi": "10.48550/arxiv.2506.07962",
             "title": "Correlated Errors in Large Language Models",
             "year": 2025,
             "relevance": "LLM errors correlate, strongly within a provider. This is why agreement between "
                          "reviewers is weak evidence of correctness, and why every valid review pair here "
                          "was checked to come from two different model families."},
            {"doi": "10.48550/arxiv.2602.18710",
             "title": "Many AI Analysts, One Dataset: Navigating the Agentic Data Science Multiverse",
             "year": 2026,
             "relevance": "Reports that most deliberately steered analysis reports pass AI review. The "
                          "strongest published reason not to let model review gate acceptance."},
            {"doi": "10.48550/arxiv.2606.19544",
             "title": "Reliability without Validity: A Systematic, Large-Scale Evaluation of "
                      "LLM-as-a-Judge Models Across Agreement, Consistency, and Bias",
             "year": 2026,
             "relevance": "Exact-match agreement does not correct for chance and overstates discriminative "
                          "ability; its title states this brief's central caution, that a reliable judge "
                          "need not be a valid one."},
            {"doi": "10.48550/arxiv.2606.13685",
             "title": "The Coin Flip Judge? Reliability and Bias in LLM-as-a-Judge Evaluation",
             "year": 2026,
             "relevance": "Run-to-run instability within one judge; an unknown share of what is measured "
                          "here as disagreement between reviewers is instability within one. It also "
                          "reports cross-judge agreement of 76% with kappa 0.51 for two judges from one "
                          "provider, the closest published comparison for the agreement measured here."},
            {"doi": "10.58425/ajt.v5i12.624",
             "title": "Agreement by Construction: A Deterministic Filter Inflates Inter-Judge Reliability "
                      "in LLM-Judge Evaluation",
             "year": 2026,
             "relevance": "A deterministic rule that assigns a verdict before the judges run, with those rows "
                          "counted as agreement, inflates kappa. The first version of this brief misapplied it "
                          "to argue its agreement figure was an upper bound. This pipeline excludes gated "
                          "briefs rather than counting them as concordant, so the mechanism does not carry "
                          "over, and the measured sensitivity runs the other way."},
            {"doi": "10.1016/j.acra.2026.04.046",
             "title": "Large Language Models as Peer Reviewers: Prompt Sensitivity and Model-Dependent "
                      "Reproducibility",
             "year": 2026,
             "relevance": "LLM peer-review output depends on prompt and model. Prior work on LLM review of "
                          "scientific submissions, against which this brief's contribution is the setting "
                          "rather than the measurement."},
            {"doi": "10.1016/j.cell.2024.09.022",
             "title": "Empowering biomedical discovery with AI agents",
             "year": 2024,
             "relevance": "The framing of AI agents as self-assessing collaborators that this system "
                          "instantiates, and against which the confidence result is a caution."},
            {"doi": "10.1038/s41586-025-09442-9",
             "title": "The Virtual Lab of AI agents designs new SARS-CoV-2 nanobodies",
             "year": 2025,
             "relevance": "The closest published comparison for an autonomous pipeline producing scientific "
                          "claims, validated experimentally where this system substitutes verification and "
                          "re-execution."},
            # Prior art for each of this brief's three questions, from an adversarially verified search
            # by the second session: every number below survived a refuter that opened the paper. A
            # number the refuter could confirm only from an abstract is said to be abstract-level.
            {"doi": "10.48550/arxiv.2512.23707",
             "title": "Training AI Co-Scientists Using Rubric Rewards",
             "year": 2025,
             "relevance": "The closest prior measurement of this brief's agreement question: cross-family "
                          "judge pairs reach rubric-satisfaction kappa of 0.366-0.424 on AI research plans, "
                          "which brackets the pi measured here. This brief's agreement figure is therefore a "
                          "replication in a new setting, not a new measurement."},
            {"doi": "10.48550/arxiv.2511.15534",
             "title": "Exploring the use of AI authors and reviewers at Agents4Science",
             "year": 2025,
             "relevance": "Three LLM reviewers from different families scored 253 AI-authored submissions "
                          "with an average pairwise Pearson r of 0.48 -- moderate agreement on real research "
                          "output, consistent with this brief."},
            {"doi": "10.48550/arxiv.2607.28631",
             "title": "Can AI Evaluate AI Scientists? A Benchmarking Study of Autonomous Research "
                      "Generation Systems Using Automated Multi-Model Review",
             "year": 2026,
             "relevance": "Contradicts any general reading of a single agreement figure: rank agreement was "
                          "0.907 for one model pair and about 0.32 for pairs involving another. Agreement is "
                          "strongly pair-dependent, and this brief's pairs follow live quota, so its pooled "
                          "figure averages over pairs it cannot separate."},
            {"doi": "10.1371/journal.pone.0014331",
             "title": "A Reliability-Generalization Study of Journal Peer Reviews: A Multilevel "
                      "Meta-Analysis of Inter-Rater Reliability and Its Determinants",
             "year": 2010,
             "relevance": "The human baseline: a meta-analysis of journal peer review across 48 studies and "
                          "19,443 manuscripts finds a mean Cohen's kappa of 0.17. The model reviewers here "
                          "agree more than that. Read with the correlated-errors literature this is a caution "
                          "rather than a credential: agreement above the human level can reflect shared blind "
                          "spots as easily as shared insight."},
            {"doi": "10.48550/arxiv.2602.06948",
             "title": "Agentic Uncertainty Reveals Agentic Overconfidence",
             "year": 2026,
             "relevance": "Coding agents predicting their own success discriminate barely above chance and are "
                          "overconfident -- some that succeed 22% of the time predict 77%. This brief's null "
                          "for research-agent confidence agrees with it. What appears not to have been measured "
                          "before is a research agent's confidence against independent review in a deployed "
                          "pipeline."},
            {"doi": "10.48550/arxiv.2606.09500",
             "title": "Deterministic Integrity Gates for LLM-Assisted Clinical Manuscript Preparation: An "
                      "Auditable Biomedical Informatics Architecture",
             "year": 2026,
             "relevance": "Prior art for the architecture: deterministic integrity gates caught 27 of 27 seeded "
                          "defects against 11 of 27 for a single-prompt LLM reviewer (abstract-level figures). "
                          "It routes each check by type rather than running all deterministic checks before "
                          "review, but it establishes that this system's gating design is not itself novel; "
                          "what this brief adds is an operational record of one deployed behind such gates."},
            {"doi": "10.48550/arxiv.2605.08956",
             "title": "Agentic AI Scientists Are Not Built For Autonomous Scientific Discovery",
             "year": 2026,
             "relevance": "Position paper arguing agentic AI scientists are not yet built for autonomy; "
                          "consistent with locating a concrete failure in the acceptance criterion."},
        ],
        "confidence": 0.5,
        "figures": [
            {"file": "figures/fig1_reviewer_agreement.png",
             "caption": "Each point is one brief with two valid reviews, placed by the two scores. Points are "
                        "jittered to separate ties; the diagonal is perfect agreement. Reviewer failures are "
                        "excluded rather than plotted as zeros."},
            {"file": "figures/fig2_confidence_vs_score.png",
             "caption": "The confidence a worker assigned its own brief against the mean score its two valid "
                        "reviews gave it. The title gives the smallest correlation this sample could detect."},
            {"file": "figures/fig3_gate_pass_rates.png",
             "caption": "Share of briefs passing each mechanical gate, and share of review records that are "
                        "an actual review rather than a reviewer failure, with Wilson 95% intervals."},
        ],
        "countries": ["all LATAM"],
        "capability_gaps": [
            "no planted-defect benchmark inside this system, so the accuracy of its own reviewers is "
            "unmeasured and the published benchmarks are relied on instead",
            "no repeated review of one brief by one model, so within-reviewer variation is unmeasured",
            "no record of reviewer cost per brief that divides by accepted briefs",
        ],
        "next_steps": [
            "Plant known defects, including classes the verifier does NOT check (a confounded comparison, a "
            "wrong denominator, a misread source), into otherwise-passing briefs; review each several times "
            "per model; pre-register a non-inferiority margin for reviewer detection against the verifier's "
            "per-check sensitivity, with the planted defect as the resampling unit.",
            "Review a subset of briefs twice with the same model to separate within- from between-reviewer "
            "variation.",
            "Randomise reviewer model pairs and record review cost per brief.",
        ],
        "runtime_s": None,
    }

    # Authors from OpenAlex, never typed: fetched data written down by hand is what drifts. Cached.
    from latam.openalex import work_by_doi
    for w in result["related_work"]:
        try:
            rec = work_by_doi(w["doi"]) or {}
        except Exception:
            rec = {}
        w["authors"] = [n for n in ((a.get("author") or {}).get("display_name")
                                    for a in (rec.get("authorships") or [])) if n]

    # `analysis_path` with no `prereg_path`: the script is hashed so result_freshness compares it exactly,
    # while prereg_sha256 stays None because there honestly is no pre-registration.
    result["capsule"] = capsule(analysis_path=Path(__file__).resolve())
    result["capsule"]["note"] = "exploratory: no pre-registration was written, retrospectively or otherwise"
    (out / "result.json").write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n")
    print(f"ok  {len(kf)} key findings over {len(rows)} briefs ({len(pairs)} with two valid reviews, "
          f"{n_invalid} of {n_records} review records invalid)")
    print(f"    disagreement {sum(diffs)/len(diffs):.3f} | pi {pi:.3f} | rho {rho:.3f} "
          f"(mde {mde_rho(len(conf)):.2f}) | harmed {len(harmed)}: {[r['slug'] for r in harmed]}")


if __name__ == "__main__":
    main()
