#!/usr/bin/env python3
"""The question generator is the top of the funnel, so a silent failure there starves everything.

It failed silently for twelve hours: three plan runs completed `ok=True` and added zero questions
while every loop looked healthy and the pending queue drained to three. The cause was a greedy regex;
the reason nobody noticed was a failure path that printed instead of journalling.
"""
import json, sys, tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))
sys.path.insert(0, str(REPO / "lib"))

import common, plan

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


GOOD = [{"slug": "a-question", "title": "T", "question": "Q?", "approach": "A"},
        {"slug": "b-question", "title": "T2", "question": "Q2?", "approach": "A2"}]


def test_extract():
    arr = json.dumps(GOOD)

    check("a bare array parses", plan.extract_array(arr) == GOOD)
    check("a fenced json block parses", plan.extract_array(f"Here you go:\n```json\n{arr}\n```\n") == GOOD)
    check("an unfenced array after prose parses", plan.extract_array(f"Some reasoning first.\n{arr}") == GOOD)

    # The actual defect. `re.search(r"\[.*\]", txt, re.S)` is greedy: it runs from the FIRST '[' to the
    # LAST ']' in the whole reply, so one bracket in the prose on either side swallows the JSON and
    # everything after it, and the parse fails. Each of these is a reply shape a model really produces.
    check("a bracketed citation BEFORE the array does not swallow it",
          plan.extract_array(f"As shown in [1], these are worth doing:\n{arr}") == GOOD,
          "greedy match spans from the citation bracket")
    check("a bracketed aside AFTER the array does not swallow it",
          plan.extract_array(f"{arr}\n\nNote [see METHODS.md] for the standard.") == GOOD)
    check("brackets on both sides still parse",
          plan.extract_array(f"Per [1] and [2]:\n{arr}\nCaveats [none].") == GOOD)
    check("a nested array inside a field survives",
          plan.extract_array(json.dumps([{**GOOD[0], "tags": ["x", "y"]}]))[0]["tags"] == ["x", "y"])
    # The longest balanced candidate wins, so a short decorative array nearby cannot win over the real one.
    check("a decoy short array does not win over the proposals",
          plan.extract_array(f"Priorities [1, 2, 3] then:\n{arr}") == GOOD)

    check("prose with no array at all returns None", plan.extract_array("I could not think of any.") is None)
    check("an unparseable near-array returns None rather than raising",
          plan.extract_array("[{slug: no quotes}]") is None)
    check("an array of plain strings is not a proposal list",
          plan.extract_array('["a-question", "b-question"]') is None)
    check("an empty reply returns None", plan.extract_array("") is None)


def _with_backlog(tasks, reply, fn):
    """Run propose() against a throwaway backlog and a stubbed agent reply."""
    d = Path(tempfile.mkdtemp())
    (d / ".locks").mkdir(parents=True, exist_ok=True)
    saved = (common.BACKLOG, common.LOCKS, common.JOURNAL,
             plan.BACKLOG if hasattr(plan, "BACKLOG") else None, plan.run_agent, plan.journal)
    events = []
    common.BACKLOG, common.LOCKS, common.JOURNAL = d / "backlog.json", d / ".locks", d / "journal.jsonl"
    if hasattr(plan, "BACKLOG"):
        plan.BACKLOG = common.BACKLOG
    common.BACKLOG.write_text(json.dumps({"tasks": tasks}, indent=2))
    plan.run_agent = lambda *a, **k: {"result_text": reply, "model": "stub", "log": "x.log", "usage": {}}
    plan.journal = lambda **ev: events.append(ev)
    try:
        return fn(), json.loads(common.BACKLOG.read_text())["tasks"], events
    finally:
        (common.BACKLOG, common.LOCKS, common.JOURNAL, _b, plan.run_agent, plan.journal) = saved
        if hasattr(plan, "BACKLOG") and _b is not None:
            plan.BACKLOG = _b


def test_propose():
    added, tasks, events = _with_backlog([], json.dumps(GOOD), lambda: plan.propose(2))
    check("both proposals are added", added == ["a-question", "b-question"], str(added))
    check("and each lands as pending with a created_at and an updated_at",
          all(t["status"] == "pending" and t.get("created_at") and t.get("updated_at") for t in tasks),
          str(tasks))

    # The slug was normalised AFTER the duplicate test, so `A_Question` cleared a check against an
    # existing `a-question` and was appended as a SECOND task with the same slug. get_task, set_task
    # and claim_task all match the first hit, so one of the two became permanently unreachable — a
    # brief that could never be dispatched, finalized or reaped.
    dupe = json.dumps([{"slug": "A_Question", "title": "T", "question": "Q?", "approach": "A"}])
    added, tasks, events = _with_backlog([{"slug": "a-question", "status": "accepted"}], dupe,
                                         lambda: plan.propose(1))
    check("a slug that only collides after normalisation is rejected", added == [], str(added))
    check("and the backlog still holds exactly one task with that slug",
          sum(1 for t in tasks if t["slug"] == "a-question") == 1, str(tasks))
    check("and the rejection is recorded, not swallowed",
          any(e.get("event") == "plan" and e.get("skipped") for e in events), str(events))

    # A proposal missing a required field is skipped, and said so.
    thin = json.dumps([{"slug": "c-question", "title": "T"}, GOOD[0]])
    added, tasks, events = _with_backlog([], thin, lambda: plan.propose(2))
    check("a proposal missing required fields is skipped, the good one still lands",
          added == ["a-question"], str(added))
    check("and n_proposed records what the model actually offered",
          any(e.get("n_proposed") == 2 for e in events), str(events))

    # The silent failure itself: an unparseable reply must reach the journal, with the reply tail.
    added, tasks, events = _with_backlog([], "I have no ideas today.", lambda: plan.propose(3))
    check("an unparseable reply adds nothing", added == [], str(added))
    check("and journals plan_failed rather than printing to a stream nobody reads",
          any(e.get("event") == "plan_failed" for e in events), str(events))
    check("and carries the reply tail, because the next question is what the model said",
          any("no ideas" in (e.get("reply_tail") or "") for e in events), str(events))
    check("and does not write a task", tasks == [], str(tasks))


def test_ensure():
    pend = [{"slug": f"p{i}", "status": "pending"} for i in range(4)]
    added, tasks, _ = _with_backlog(pend, json.dumps(GOOD), lambda: plan.ensure(3))
    check("ensure proposes nothing when the queue is already deep enough",
          added == [] and len(tasks) == 4, str(added))
    added, tasks, _ = _with_backlog(pend, json.dumps(GOOD), lambda: plan.ensure(10))
    check("and tops the queue up when it is short", added == ["a-question", "b-question"], str(added))


if __name__ == "__main__":
    for fn in (test_extract, test_propose, test_ensure):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
