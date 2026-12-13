#!/usr/bin/env python3
"""Tests for orchestrator/routing.py — which model gets the work.

No coverage before this, and the "blocked by the verifier" half of the research ranking's waste
penalty measured nothing: `_blocked` looked for `n_critical`, `failed` and `failures`, while
`cycle.mechanical()` writes `{"passed", "n_critical_failed", "n_major_failed"}`. None of the three keys
has ever existed, so the function returned False for every brief in the backlog.

Run: .venv/bin/python tests/test_routing.py   (pure arithmetic: no models, no network)
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))

import routing as R  # noqa: E402

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def test_blocked_reads_the_key_that_is_actually_written():
    # The shape cycle.mechanical() writes.
    written = {"verification": {"passed": False, "n_critical_failed": 2, "n_major_failed": 0}}
    clean = {"verification": {"passed": True, "n_critical_failed": 0, "n_major_failed": 4}}
    check("a brief with n_critical_failed > 0 is blocked", R._blocked(written) is True)
    check("a brief with majors only is not blocked, because majors do not withhold passed",
          R._blocked(clean) is False)
    check("a brief with no verification record is not blocked", R._blocked({}) is False)

    # Legacy shapes must still work, since old records are what the backlog holds.
    check("the older n_critical key is still honoured",
          R._blocked({"verification": {"n_critical": 1}}) is True)
    check("a failed-check list is still honoured",
          R._blocked({"verification": {"failed": ["ci_coherence (critical)"]}}) is True)
    check("and a list with no critical in it is not blocked",
          R._blocked({"verification": {"failed": ["sensitivity_present (minor)"]}}) is False)
    # passed is the last resort, not the first: the count is the more specific fact.
    check("passed False alone is enough to count as blocked",
          R._blocked({"verification": {"passed": False}}) is True)
    check("but a count of zero beats a passed flag that disagrees",
          R._blocked({"verification": {"passed": False, "n_critical_failed": 0}}) is False)


def test_the_waste_penalty_uses_it():
    """A model that writes good briefs half the time and burns the budget otherwise is not better."""
    stats = {
        "steady": {"n": 10, "scores": [7.0] * 10, "accepted": 5, "timed_out": 0, "blocked": 0,
                   "salvaged": 0, "durations_ms": []},
        "erratic": {"n": 10, "scores": [8.0] * 10, "accepted": 3, "timed_out": 5, "blocked": 0,
                    "salvaged": 0, "durations_ms": []},
        "gated": {"n": 10, "scores": [8.0] * 10, "accepted": 0, "timed_out": 0, "blocked": 5,
                  "salvaged": 0, "durations_ms": []},
        "untried": {"n": 1, "scores": [9.9], "accepted": 1, "timed_out": 0, "blocked": 0,
                    "salvaged": 0, "durations_ms": []},
    }
    ranked = R.rank_research(stats)
    names = [m for m, *_ in ranked]
    check("a model below MIN_RUNS is not ranked on one sample", "untried" not in names, str(names))
    check("a steady 7 outranks an 8 that times out half the time",
          names.index("steady") < names.index("erratic"), str(ranked))
    check("and verifier-blocked runs are penalised exactly like timeouts, which they were not",
          abs(dict((m, sc) for m, sc, *_ in ranked)["gated"]
              - dict((m, sc) for m, sc, *_ in ranked)["erratic"]) < 1e-9, str(ranked))


def test_exploration_sits_in_second_place():
    """Untried models at the very FRONT sent every run to an unmeasured model."""
    measured, unmeasured, configured = ["best", "ok"], ["new1", "new2"], ["best", "ok", "new1", "new2"]
    out = R._explore_after_leader(measured, unmeasured, configured)
    check("the measured leader stays first", out[0] == "best", str(out))
    check("untried models come next, so they are reached only when the leader is unavailable",
          out[1:3] == ["new1", "new2"], str(out))
    check("and the remaining measured models follow", out[3:] == ["ok"], str(out))
    check("every configured model is still in the chain exactly once",
          sorted(out) == sorted(configured), str(out))
    check("with nothing measured at all the configured order stands",
          R._explore_after_leader([], unmeasured, configured) == configured)


def test_summary_statistics():
    check("mean of nothing is None, not zero", R._mean([]) is None)
    check("mean is rounded", R._mean([1.0, 2.0]) == 1.5, str(R._mean([1.0, 2.0])))
    check("standard deviation of one sample is None, not zero",
          R._sd([5.0]) is None, str(R._sd([5.0])))
    check("and of none is None", R._sd([]) is None)
    check("the sample standard deviation uses n-1",
          abs(R._sd([2.0, 4.0]) - 1.414) < 0.001, str(R._sd([2.0, 4.0])))


def test_the_review_chain_is_not_reordered():
    """Every candidate signal for reviewer quality is confounded with leniency."""
    out = R.build()
    sys.path.insert(0, str(REPO / "orchestrator"))
    from common import MODEL_CHAINS
    check("the review chain is the configured one, in order",
          out["roles"]["review"]["ranked"] == list(MODEL_CHAINS["review"]),
          str(out["roles"]["review"]["ranked"]))
    check("and nothing is claimed to have been measured for it",
          out["roles"]["review"]["ranked_by_measurement"] == [])
    check("the note says why, so the next reader does not re-add a leniency metric",
          "leniency, not" in out["roles"]["review"]["note"], out["roles"]["review"]["note"][:60])
    # The research role must report the blocked count it now measures.
    stats = out["roles"]["research"]["stats"]
    check("the research stats carry a blocked_by_verifier count per model",
          all("blocked_by_verifier" in s for s in stats.values()), str(list(stats)[:3]))
    check("and the live backlog's one critically-failed brief is counted, where it used to be zero",
          sum(s["blocked_by_verifier"] for s in stats.values()) >= 1,
          str({m: s["blocked_by_verifier"] for m, s in stats.items()}))


if __name__ == "__main__":
    for fn in (test_blocked_reads_the_key_that_is_actually_written, test_the_waste_penalty_uses_it,
               test_exploration_sits_in_second_place, test_summary_statistics,
               test_the_review_chain_is_not_reordered):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
