#!/usr/bin/env python3
"""Tests for orchestrator/evaluate.py — the system's own answer to "is this working".

No coverage before this, and the meta-evaluation was publishing the exact defect the verifier fails a
brief for: `boot_mean_ci` returned `[x, x]` for a single observation. `score_trend` buckets by day, so
any day on which one brief was finalised carried a zero-width interval, and the dashboard draws a `ci`
as a band.

Run: .venv/bin/python tests/test_evaluate.py   (pure arithmetic over the live artifacts)
"""
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))

import evaluate as E  # noqa: E402

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def test_a_single_observation_has_no_interval():
    check("no observations gives no interval", E.boot_mean_ci([]) == [None, None])
    check("one observation gives no interval, not a zero-width one",
          E.boot_mean_ci([7.0]) == [None, None], str(E.boot_mean_ci([7.0])))
    lo, hi = E.boot_mean_ci([6.0, 8.0])
    check("two observations give a real interval that contains their mean",
          lo is not None and lo <= 7.0 <= hi and lo < hi, f"[{lo}, {hi}]")
    xs = [7, 8, 6, 9, 7, 8, 7, 6, 8, 7, 9, 6]
    lo, hi = E.boot_mean_ci(xs)
    check("and a larger sample gives a narrower one",
          hi - lo < 2.0 and lo < sum(xs) / len(xs) < hi, f"[{lo}, {hi}]")
    check("the interval is deterministic, because the seed is fixed",
          E.boot_mean_ci(xs) == E.boot_mean_ci(xs))
    # A sample of identical values resamples to identical values, so the percentile interval collapses.
    # That is still a zero-width interval whatever produced it: three briefs that all scored 7 say
    # nothing about the population, and [7.0, 7.0] would assert that they do.
    check("a constant sample gives no interval either, not a point interval",
          E.boot_mean_ci([7.0, 7.0, 7.0]) == [None, None], str(E.boot_mean_ci([7.0, 7.0, 7.0])))
    check("and the same holds however many identical values there are",
          E.boot_mean_ci([6.0] * 40) == [None, None], str(E.boot_mean_ci([6.0] * 40)))


def test_nothing_published_has_a_zero_width_interval():
    """The whole evaluation file, checked the way the verifier checks a brief."""
    p = REPO / "runs" / "evaluation.json"
    if not p.is_file():
        check("runs/evaluation.json exists", False, "not written yet")
        return
    d = json.loads(p.read_text())

    def walk(o, path=""):
        if isinstance(o, dict):
            for k, v in o.items():
                yield from walk(v, f"{path}.{k}")
        elif isinstance(o, list):
            if len(o) == 2 and all(isinstance(x, (int, float)) for x in o) and o[0] == o[1]:
                yield (path, o)
            for i, v in enumerate(o):
                yield from walk(v, f"{path}[{i}]")

    # A pair of equal numbers anywhere named `ci` is the shape that matters; the generic walk is kept
    # wide so a new field cannot reintroduce it under another name.
    zw = [(p_, v) for p_, v in walk(d) if "ci" in p_.split(".")[-1].lower() or p_.endswith("_ci")]
    check("no interval published in the evaluation has zero width", not zw, str(zw[:4]))

    trend = d.get("score_trend") or []
    check("every trend point reports an n beside its interval",
          all("n" in t for t in trend), str(trend[:2]))
    single = [t for t in trend if t.get("n") == 1]
    check("and a day with one brief reports no interval rather than a point interval",
          all(t.get("ci") in ([None, None], None) for t in single),
          str(single[:3]) if single else "no single-brief day in the record yet")


def test_the_summary_counts_are_consistent():
    p = REPO / "runs" / "evaluation.json"
    d = json.loads(p.read_text())
    s = d["summary"]
    check("the verifier pass rate is a share of the briefs that have a verification record",
          s["n_verified"] <= s["n_with_verification"] <= s["n_briefs"],
          f'{s["n_verified"]}/{s["n_with_verification"]}/{s["n_briefs"]}')
    check("and the replication rate likewise",
          s["n_replicated"] <= s["n_with_replication"] <= s["n_briefs"],
          f'{s["n_replicated"]}/{s["n_with_replication"]}/{s["n_briefs"]}')
    if s.get("verifier_pass_rate") is not None:
        check("the published pass rate matches its own numerator and denominator",
              abs(s["verifier_pass_rate"] - s["n_verified"] / s["n_with_verification"]) < 0.005,
              str(s["verifier_pass_rate"]))
    if s.get("mean_score") is not None and s.get("mean_score_ci") != [None, None]:
        lo, hi = s["mean_score_ci"]
        check("the mean score lies inside its own interval",
              lo <= s["mean_score"] <= hi, f'{s["mean_score"]} in [{lo}, {hi}]')


if __name__ == "__main__":
    for fn in (test_a_single_observation_has_no_interval,
               test_nothing_published_has_a_zero_width_interval,
               test_the_summary_counts_are_consistent):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
