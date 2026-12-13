#!/usr/bin/env python3
"""Tests for orchestrator/review.py — the two adversarial reviewers, and the arithmetic that merges them.

No coverage before this, in a module whose output decides acceptance. Three defects, all of the shape
"a model's own claim was trusted" or "a gate that could not run was treated as one that passed":

  * the score was recomputed from the rubric only when a rubric was present; a reviewer writing
    `"score": 99` with no rubric had that number carried into `if rv["score"] >= 8`
  * the critical-issue-to-reject rule consulted only the FIRST reviewer's verdict, so a second reviewer
    rejecting on a critical issue was downgraded whenever the first said revise
  * with one of two reviewers failing to return valid JSON, the merged score was one model's score
    alone and could accept the brief

Run: .venv/bin/python tests/test_review.py   (no models are called: run_agent is stubbed)
"""
import json
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))
sys.path.insert(0, str(REPO / "lib"))

import review as RV  # noqa: E402

PASS, FAIL = [], []

GOOD_RUBRIC = {"data_validity": 2, "effort_control": 2, "statistics": 2, "reproducibility": 2,
               "calibration": 2}


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def harness(reviews, validator=(), citations=None):
    """Drive review()/dual_review() against stubbed reviewers.

    `reviews` is one dict per review call, written to the outfile the way a reviewer model would, or
    None to simulate a reviewer that produced no valid JSON.
    """
    tmp = Path(tempfile.mkdtemp())
    (tmp / "T").mkdir()
    (tmp / "T" / "result.json").write_text(json.dumps({"slug": "T", "related_work": []}))
    calls = {"n": 0, "models": []}
    pending = list(reviews)

    def fake_run_agent(prompt, **kw):
        i = calls["n"]
        calls["n"] += 1
        model = f"model-{i}"
        calls["models"].append(model)
        body = pending[i] if i < len(pending) else None
        # The reviewer writes the file; review() reads it back, exactly as in production.
        outfile = "review2.json" if kw.get("role") == "review2" else "review.json"
        if body is not None:
            (tmp / "T" / outfile).write_text(json.dumps(body))
        return {"log": f"run{i}.log", "usage": {}, "ok": True, "result_text": "", "duration_ms": 1,
                "model": model}

    orig = (RV.BRIEFS, RV.run_agent, RV.set_task, RV.prechecks, RV.journal)
    RV.BRIEFS = tmp
    RV.run_agent = fake_run_agent
    RV.set_task = lambda *a, **k: None
    RV.journal = lambda **k: None
    RV.prechecks = lambda slug: {
        "validator": list(validator),
        "citations": citations or {"n": 3, "n_verified": 3, "unverified": [], "verified": []},
        "prereg": {"present": True, "hash_matches_capsule": True, "content": {}},
        "datasets_cited": 2, "sensitivity_holds": [True]}
    try:
        yield_obj = {"tmp": tmp, "calls": calls}
        return yield_obj, orig
    finally:
        pass


def restore(orig):
    (RV.BRIEFS, RV.run_agent, RV.set_task, RV.prechecks, RV.journal) = orig


def run_dual(reviews, validator=(), n=2):
    ctx, orig = harness(reviews, validator=validator)
    try:
        return RV.dual_review("T", n_reviewers=n), ctx
    finally:
        restore(orig)


def run_single(body, validator=()):
    ctx, orig = harness([body], validator=validator)
    try:
        return RV.review("T"), ctx
    finally:
        restore(orig)


def test_a_self_reported_score_is_not_used():
    rv, _ = run_single({"slug": "T", "score": 99, "verdict": "accept",
                        "summary": "trust me", "issues": []})
    check("a review with no rubric scores zero, not the number it wrote",
          rv["score"] == 0, str(rv["score"]))
    check("and says why it could not be scored", "rubric" in (rv.get("unscorable") or ""),
          str(rv.get("unscorable"))[:70])
    check("and the verdict is not accept", rv["verdict"] != "accept", rv["verdict"])

    # A partial rubric is the same situation: four of five fields cannot be summed to a score out of ten.
    rv, _ = run_single({"slug": "T", "score": 10, "rubric": {"data_validity": 2, "statistics": 2},
                        "verdict": "accept", "issues": []})
    check("a rubric missing fields is also unscorable", rv["score"] == 0 and "unscorable" in rv,
          str(rv.get("score")))

    # And a complete rubric is used, clamped, with the reviewer's own sum ignored.
    rv, _ = run_single({"slug": "T", "score": 3, "rubric": dict(GOOD_RUBRIC, statistics=7),
                        "verdict": "revise", "issues": []})
    check("a complete rubric is summed after clamping each field to 0..2",
          rv["score"] == 10 and rv["rubric"]["statistics"] == 2, str(rv["score"]))
    check("and a clean rubric with no critical issue accepts", rv["verdict"] == "accept", rv["verdict"])


def test_the_second_reviewer_can_reject():
    mild = {"slug": "T", "rubric": dict(GOOD_RUBRIC, statistics=1, calibration=1), "verdict": "revise",
            "issues": [{"severity": "minor", "text": "wording", "fix": "x"}]}       # score 8
    harsh = {"slug": "T", "rubric": {k: 0 for k in RV.RUBRIC}, "verdict": "reject",
             "issues": [{"severity": "critical", "text": "the headline is invalidated by X",
                         "fix": "redo"}]}                                            # score 0
    merged, _ = run_dual([mild, harsh])
    check("two reviews are merged", merged["n_valid_reviews"] == 2, str(merged))
    check("a second reviewer's critical reject is not downgraded by a milder first verdict",
          merged["verdict"] == "reject", f'{merged["verdict"]} on scores {merged["scores"]}')

    # The reverse order must give the same verdict, or the rule depends on which reviewer ran first.
    merged2, _ = run_dual([harsh, mild])
    check("and the verdict does not depend on the order the reviewers ran in",
          merged2["verdict"] == merged["verdict"], f'{merged2["verdict"]} vs {merged["verdict"]}')


def test_acceptance_needs_the_reviews_it_asked_for():
    good = {"slug": "T", "rubric": GOOD_RUBRIC, "verdict": "accept", "issues": []}   # score 10
    merged, _ = run_dual([good, None])
    check("one valid review of two is counted honestly",
          merged["n_valid_reviews"] == 1 and merged["n_reviewers_asked"] == 2, str(merged)[:90])
    check("and a perfect single score does not accept the brief",
          merged["verdict"] == "revise", f'{merged["verdict"]} on {merged["scores"]}')
    check("and the reason is recorded rather than left to be inferred",
          "acceptance needs both" in (merged.get("withheld") or ""), str(merged.get("withheld"))[:70])

    merged_ok, _ = run_dual([good, good])
    check("two valid reviews at the same score do accept",
          merged_ok["verdict"] == "accept" and merged_ok["n_valid_reviews"] == 2, str(merged_ok)[:80])

    # With one reviewer asked for, one review is enough and nothing is withheld.
    merged_one, _ = run_dual([good], n=1)
    check("asking for one reviewer and getting one accepts",
          merged_one["verdict"] == "accept" and "withheld" not in merged_one, str(merged_one)[:80])


def test_validator_errors_are_critical():
    good = {"slug": "T", "rubric": GOOD_RUBRIC, "verdict": "accept", "issues": []}
    rv, _ = run_single(good, validator=["key_findings[0].value must be a number"])
    check("a validator error is added as a critical issue",
          any(i["severity"] == "critical" for i in rv["issues"]), str(rv["issues"])[:80])
    check("and withholds acceptance however high the rubric",
          rv["verdict"] != "accept" and rv["score"] == 10, f'{rv["verdict"]} at {rv["score"]}')


if __name__ == "__main__":
    for fn in (test_a_self_reported_score_is_not_used, test_the_second_reviewer_can_reject,
               test_acceptance_needs_the_reviews_it_asked_for, test_validator_errors_are_critical):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
