#!/usr/bin/env python3
"""Measurements about the harness itself, for the systems paper.

The question the paper turns on: this system gates acceptance on a deterministic verifier and an
independent replication, and treats two model reviewers as advisory. Is that ordering justified by the
data, or is it just a design preference? That is answerable here, because 39 briefs have been through all
three gates and every verdict is on disk.

Run from the repo root with the venv:
    .venv/bin/python ops/harness_stats.py

Uncertainty follows the standard the harness imposes on its own workers (docs/METHODS.md): a bootstrap
interval resampling the BRIEF, because two reviewer scores on one brief are not two independent
observations, and a Wilson interval for a proportion.
"""
import json
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))
from biotech import stats  # noqa: E402
from paper.evidence import usable_score  # noqa: E402

SEED = 7


def jload(p):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return None


def collect():
    rows = []
    for d in sorted((REPO / "briefs").iterdir()):
        if not (d / "result.json").is_file():
            continue
        res = jload(d / "result.json") or {}
        ver = jload(d / "verification.json")
        rep = jload(d / "replication.json")
        revs = [jload(d / f) for f in ("review.json", "review2.json")]
        # One shared definition of a usable score (paper.evidence.usable_score), which refuses an invalid
        # review rather than reading its placeholder 0 as a rejection. Scores and verdicts are taken
        # together from the same accepted record: built separately, the two lists could fall out of
        # alignment, and a verdict would be compared against another review's score.
        scores, verdicts = [], []
        for r in revs:
            sc, _why = usable_score(r)
            if sc is not None:
                scores.append(sc)
                verdicts.append((r or {}).get("verdict"))
        rows.append({
            "slug": d.name,
            "status": res.get("status"),
            "confidence": res.get("confidence"),
            "n_findings": len(res.get("key_findings") or []),
            "prereg": (d / "prereg.json").is_file(),
            "verify_passed": None if ver is None else bool(ver.get("passed")),
            "n_critical": None if ver is None else ver.get("n_critical_failed"),
            "failed_checks": [] if ver is None else
                             [c["name"] for c in ver.get("checks", []) if not c.get("passed")],
            "replication_ok": None if rep is None else bool(rep.get("ok")),
            "replication_inconclusive": None if rep is None else bool(rep.get("inconclusive")),
            "scores": scores,
            "verdicts": verdicts,
            "reviewer_models": [(r or {}).get("reviewer_model") for r in revs if r],
        })
    return rows


def wilson(k, n, label):
    if n == 0:
        return f"{label}: no data"
    out = stats.wilson_ci(k, n)
    lo, hi = out["ci"]
    return f"{label}: {k}/{n} = {100*k/n:.1f}%  Wilson 95% [{100*lo:.1f}, {100*hi:.1f}]"


def boot(values, label, fmt="{:.3f}"):
    """Bootstrap mean over briefs. One value per brief, so the brief IS the resampling unit."""
    vals = [v for v in values if v is not None]
    if len(vals) < 2:
        return f"{label}: n={len(vals)}, not estimable"
    out = stats.bootstrap_ci(vals, lambda xs: sum(xs) / len(xs), n_boot=5000, seed=SEED)
    lo, hi = out["ci"]
    m = out["estimate"]
    return (f"{label}: mean {fmt.format(m)} 95% CI [{fmt.format(lo)}, {fmt.format(hi)}]  "
            f"n={len(vals)} briefs")


def main():
    rows = collect()
    both = [r for r in rows if len(r["scores"]) == 2]
    print(f"=== corpus")
    print(f"briefs with a result: {len(rows)}")
    print(f"  completed {sum(1 for r in rows if r['status']=='completed')}, "
          f"inconclusive {sum(1 for r in rows if r['status']=='inconclusive')}")
    print(f"  pre-registered: {sum(1 for r in rows if r['prereg'])}")
    print(f"  key findings: {sum(r['n_findings'] for r in rows)}")
    print(f"briefs scored by two reviewers: {len(both)}")

    print(f"\n=== gate 1: the deterministic verifier")
    vr = [r for r in rows if r["verify_passed"] is not None]
    print(wilson(sum(1 for r in vr if r["verify_passed"]), len(vr), "verifier pass rate"))
    fc = Counter(c for r in vr for c in r["failed_checks"])
    print("most-failed checks:", ", ".join(f"{k} ({v})" for k, v in fc.most_common(6)) or "none")

    print(f"\n=== gate 2: independent replication")
    rr = [r for r in rows if r["replication_ok"] is not None]
    print(wilson(sum(1 for r in rr if r["replication_ok"]), len(rr), "replication ok"))

    print(f"\n=== gate 3: two model reviewers")
    print(boot([sum(r["scores"])/2 for r in both], "per-brief mean reviewer score", "{:.2f}"))
    diffs = [abs(r["scores"][0] - r["scores"][1]) for r in both]
    print(boot(diffs, "absolute disagreement between the two reviewers", "{:.2f}"))
    print(f"  max disagreement: {max(diffs)} of 10 "
          f"({[r['slug'] for r in both if abs(r['scores'][0]-r['scores'][1])==max(diffs)]})")
    for k in (1, 2, 3, 4):
        print("  " + wilson(sum(1 for d in diffs if d >= k), len(diffs),
                            f"briefs where reviewers differ by >= {k}"))
    same_verdict = sum(1 for r in both if len(set(r["verdicts"])) == 1)
    print("  " + wilson(same_verdict, len(both), "briefs where both reviewers gave the same verdict"))

    print(f"\n=== does the advisory gate agree with the mechanical ones?")
    # The paper's claim is that models cannot be trusted to gate acceptance. The test: among briefs a
    # reviewer was willing to ACCEPT, how many had already failed a mechanical gate? Reviews are skipped
    # when a gate has already failed, so this is only computable where reviews exist at all.
    acc = [r for r in both if "accept" in r["verdicts"]]
    bad_mech = [r for r in acc if r["verify_passed"] is False or r["replication_ok"] is False]
    print(f"briefs with at least one 'accept' verdict: {len(acc)}")
    print(f"  of those, failing the verifier or replication right now: {len(bad_mech)}"
          + (f" -> {[r['slug'] for r in bad_mech]}" if bad_mech else ""))
    hi_score_bad = [r for r in both if sum(r["scores"])/2 >= 8
                    and (r["verify_passed"] is False or r["replication_ok"] is False)]
    print(f"briefs scoring >= 8/10 on average that fail a mechanical gate: {len(hi_score_bad)}"
          + (f" -> {[(r['slug'], sum(r['scores'])/2) for r in hi_score_bad]}" if hi_score_bad else ""))

    print(f"\n=== worker calibration: stated confidence vs reviewer score")
    pairs = [(r["confidence"], sum(r["scores"])/2) for r in both
             if isinstance(r["confidence"], (int, float))]
    if len(pairs) >= 3:
        xs, ys = [p[0] for p in pairs], [p[1] for p in pairs]
        # biotech.stats has no rank correlation, so scipy is used directly and the brief is still the
        # unit: one (confidence, score) pair per brief, no clustering needed.
        from scipy.stats import spearmanr
        rho, p = spearmanr(xs, ys)
        print(f"Spearman(stated confidence, mean reviewer score) = {rho:.3f} (p={p:.3f}), "
              f"n={len(pairs)} briefs")
        print(boot([y for y in ys], "mean reviewer score", "{:.2f}"))
        print(boot([x for x in xs], "mean stated confidence", "{:.3f}"))

    print(f"\n=== reviewer models actually used")
    print(dict(Counter(m for r in rows for m in r["reviewer_models"] if m)))


if __name__ == "__main__":
    main()


# ---- structured API, for the dashboard's architecture page ------------------
# The page states these numbers in prose, so they are computed here rather than retyped there. A count
# written into a document goes stale silently; this is the same argument the paper layer makes about
# manuscripts, applied to documentation.

def measure() -> dict:
    """The same measurements `main()` prints, as data. Absences stay None, never 0."""
    rows = collect()
    both = [r for r in rows if len(r["scores"]) == 2]
    diffs = [abs(r["scores"][0] - r["scores"][1]) for r in both]
    ver = [r for r in rows if r["verify_passed"] is not None]
    rep = [r for r in rows if r["replication_ok"] is not None]
    conf = [(r["confidence"], sum(r["scores"]) / 2) for r in both
            if isinstance(r["confidence"], (int, float))]

    def ci_prop(k, n):
        if not n:
            return None
        out = stats.wilson_ci(k, n)
        return {"k": k, "n": n, "pct": 100 * k / n,
                "lo": 100 * out["ci"][0], "hi": 100 * out["ci"][1]}

    def ci_mean(vals):
        vals = [v for v in vals if v is not None]
        if len(vals) < 2:
            return None
        out = stats.bootstrap_ci(vals, lambda xs: sum(xs) / len(xs), n_boot=5000, seed=SEED)
        return {"mean": out["estimate"], "lo": out["ci"][0], "hi": out["ci"][1], "n": len(vals)}

    rho = p = None
    if len(conf) >= 3:
        from scipy.stats import spearmanr
        rho, p = (float(x) for x in spearmanr([c[0] for c in conf], [c[1] for c in conf]))

    return {
        "n_briefs": len(rows),
        "n_double_reviewed": len(both),
        "verifier": ci_prop(sum(1 for r in ver if r["verify_passed"]), len(ver)),
        "replication": ci_prop(sum(1 for r in rep if r["replication_ok"]), len(rep)),
        "mean_score": ci_mean([sum(r["scores"]) / 2 for r in both]),
        "disagreement": ci_mean(diffs),
        "max_disagreement": max(diffs) if diffs else None,
        "max_disagreement_briefs": [r["slug"] for r in both
                                    if diffs and abs(r["scores"][0] - r["scores"][1]) == max(diffs)],
        "any_disagreement": ci_prop(sum(1 for d in diffs if d >= 1), len(diffs)),
        "big_disagreement": ci_prop(sum(1 for d in diffs if d >= 4), len(diffs)),
        "same_verdict": ci_prop(sum(1 for r in both if len(set(r["verdicts"])) == 1), len(both)),
        "confidence_rho": rho, "confidence_p": p, "confidence_n": len(conf),
        "mean_confidence": ci_mean([c[0] for c in conf]),
        # Censored by the architecture: reviewers are not run once a mechanical gate has failed, so this
        # is not evidence that reviewers never accept broken work -- only that we cannot see it here.
        "n_accept_verdict": sum(1 for r in both if "accept" in r["verdicts"]),
        "n_accept_but_failing": sum(1 for r in both if "accept" in r["verdicts"]
                                    and (r["verify_passed"] is False or r["replication_ok"] is False)),
        "reviewer_models": dict(Counter(m for r in rows for m in r["reviewer_models"] if m)),
    }
