#!/usr/bin/env python3
"""Tests for orchestrator/dispatch.py — how a pending question becomes a running research agent.

No coverage before this. Two defects, both latent rather than live, and both of a class this
repository has already paid for elsewhere: a blind status write where a claim belongs, and a failure
mode labelled as a different failure mode.

Run: .venv/bin/python tests/test_dispatch.py   (no agents are run)
"""
import json
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))
sys.path.insert(0, str(REPO / "lib"))

import dispatch as D  # noqa: E402

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def harness(agent_result, status="pending", result_json=None, brief=True):
    """Drive run_one() against one stubbed agent and an in-memory task."""
    tmp = Path(tempfile.mkdtemp())
    tasks = {"T": {"slug": "T", "title": "t", "question": "q", "status": status, "budget_min": 20}}
    saved = {}
    journalled = []

    def fake_claim(slug, expect, status_, **f):
        want = set(expect) if isinstance(expect, (list, tuple, set)) else {expect}
        if tasks[slug].get("status") not in want:
            return False
        tasks[slug].update(f, status=status_)
        saved.update(f, status=status_)
        return True

    def fake_set(slug, **f):
        tasks[slug].update(f)
        saved.update(f)

    def fake_agent(prompt, **kw):
        d = tmp / "T"
        (d / "figures").mkdir(parents=True, exist_ok=True)
        if result_json is not None:
            (d / "result.json").write_text(json.dumps(result_json))
        if brief:
            (d / "brief.md").write_text("# brief\n")
        return agent_result

    orig = (D.BRIEFS, D.run_agent, D.set_task, D.claim_task, D.get_task, D.journal, D.validate_result)
    D.BRIEFS = tmp
    D.run_agent = fake_agent
    D.set_task = fake_set
    D.claim_task = fake_claim
    D.get_task = lambda s: tasks.get(s)
    D.journal = lambda **ev: journalled.append(ev)
    D.validate_result = lambda p: ([] if result_json is not None else ["result.json not produced"])
    try:
        out = D.run_one("T", model=None, timeout_min=30)
    finally:
        (D.BRIEFS, D.run_agent, D.set_task, D.claim_task, D.get_task, D.journal,
         D.validate_result) = orig
    return out, saved, journalled, tasks


OK_AGENT = {"ok": True, "result_text": "done", "usage": {}, "duration_ms": 1000, "log": "x.log",
            "timed_out": False, "model": "m", "quota": False, "exit": 0}


def test_dispatch_claims_the_task():
    out, saved, _, tasks = harness(OK_AGENT, result_json={"slug": "T"})
    check("a pending task is claimed and run", out["ok"] is True and tasks["T"]["status"] == "reviewing",
          f'{out}, status {tasks["T"]["status"]}')

    # A task someone else is already running must not be dispatched a second time: two research agents
    # on one question is the cost, and the status transition is the only thing that can prevent it.
    out2, saved2, j2, tasks2 = harness(OK_AGENT, status="running", result_json={"slug": "T"})
    check("a task that is already running is not claimed",
          out2["ok"] is False and out2["error"] == "not claimed", str(out2))
    check("and the refusal is journalled",
          any(e.get("event") == "dispatch_not_claimed" for e in j2), str(j2)[:80])
    check("and nothing about the task is touched", "finished_at" not in saved2, str(saved2))

    for status in ("reviewing", "accepted", "revising", "parked"):
        o, _, _, _ = harness(OK_AGENT, status=status, result_json={"slug": "T"})
        check(f"a task in `{status}` is not dispatched", o["ok"] is False, str(o))


def test_a_timeout_is_not_every_failure():
    """routing.rank_research penalises a model for timing out, so the label has to mean that."""
    timed_out = dict(OK_AGENT, ok=False, timed_out=True, exit=-9)
    _, saved, _, _ = harness(timed_out, result_json={"slug": "T"})
    check("a run killed at the wall clock is recorded as timed out",
          saved["timed_out"] is True and saved["agent_ok"] is False, str(saved.get("timed_out")))

    crashed = dict(OK_AGENT, ok=False, timed_out=False, exit=1)
    _, saved, _, _ = harness(crashed, result_json={"slug": "T"})
    check("a run that crashed is NOT recorded as timed out",
          saved["timed_out"] is False, str(saved.get("timed_out")))
    check("but the failure is still recorded, with the exit status",
          saved["agent_ok"] is False and saved["agent_exit"] == 1, str(saved)[:80])

    quota = dict(OK_AGENT, ok=False, timed_out=False, quota=True, exit=-1)
    _, saved, _, _ = harness(quota, result_json={"slug": "T"})
    check("an exhausted quota is not a timeout either, and says so",
          saved["timed_out"] is False and saved["quota_exhausted"] is True, str(saved)[:80])

    _, saved, _, _ = harness(OK_AGENT, result_json={"slug": "T"})
    check("and a clean run is neither", saved["timed_out"] is False and saved["agent_ok"] is True)


def test_run_subcommand_calls_run_one():
    """`dispatch.py run SLUG` is the command the detached research unit executes.

    It has to invoke run_one for that slug and nothing else. The test stubs the agent
    and the headroom wait: a real run would sleep and then start cursor-agent.
    """
    called = []
    orig = (D.has_headroom, D.time.sleep, D.run_one)
    old_argv = sys.argv
    D.has_headroom = lambda: True
    D.time.sleep = lambda s: None
    D.run_one = lambda slug, model, timeout: called.append((slug, model, timeout)) or {"slug": slug, "ok": True}
    try:
        sys.argv = ["dispatch.py", "run", "alpha"]
        D.main()
    finally:
        sys.argv = old_argv
        D.has_headroom, D.time.sleep, D.run_one = orig
    check("run SLUG invokes run_one once for that slug",
          called == [("alpha", None, 50)], str(called))


def test_a_brief_with_no_result_fails():
    out, saved, _, tasks = harness(OK_AGENT, result_json=None)
    check("a run that produced no result.json is failed, not reviewed",
          out["ok"] is False and tasks["T"]["status"] == "failed", f'{out["ok"]}, {tasks["T"]["status"]}')
    check("and the validator errors are kept on the task",
          saved["validator_errors"] == ["result.json not produced"], str(saved.get("validator_errors")))


if __name__ == "__main__":
    for fn in (test_dispatch_claims_the_task, test_a_timeout_is_not_every_failure,
               test_run_subcommand_calls_run_one, test_a_brief_with_no_result_fails):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
