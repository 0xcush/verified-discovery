"""Control-flow tests for cycle.finalize(): the gate order and the review skip.

These matter because finalize() is what the systemd timer runs unattended. A bug here does not show up
as a wrong number, it shows up as the system quietly accepting work it should not, or burning two model
reviews on a brief that cannot be accepted. verify and replicate are stubbed so the test is fast and
offline; what is under test is the order and the branching, not the checks themselves.

Run: .venv/bin/python tests/test_cycle_gates.py
"""
import ast
import contextlib
import json
import os
import signal
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))
sys.path.insert(0, str(REPO / "lib"))

import common  # noqa: E402
import cycle  # noqa: E402

# Redirect the journal for the whole module, before any test runs.
#
# `run_case` patches `cycle.journal`, but the `sweep()` harness below does not, so the `sweep_deadline`
# and `finalize_raised` events raised inside sweep's thread pool went to the PRODUCTION
# `runs/journal.jsonl` -- 80 rows of events that never happened, with fixture task names ("bad", "r0" ..
# "r4") and tracebacks pointing at this file. `learn.py` and `evaluate.py` read that journal to decide
# what the system should change about itself, and the dashboard renders it, so the test suite was feeding
# fiction to the self-improvement loop. Every selftest run added more.
#
# Patching each harness is the same mistake one layer up: it relies on the next harness remembering. The
# path itself is redirected instead, so a `journal()` call this file forgets to stub still cannot reach
# the real log. `journal()` resolves `JOURNAL` out of `common`'s globals at call time, which is why
# rebinding it here works even though `cycle` imported the name with `from common import *`.
_JOURNAL_TMP = Path(tempfile.mkdtemp(prefix="cycle-gates-journal-")) / "journal.jsonl"
common.JOURNAL = _JOURNAL_TMP

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def run_case(name, verify_ok, replicate_ok, review_verdict="accept", rounds=0, revise_fixes=False,
             revise_shifts=False, inconclusive_from=None, headroom=True, deadline=None,
             withheld=None, review_defers=0, agent_raises=False, agent_result=None, extra=None):
    """Drive finalize() with stubbed gates and record what was called.

    `inconclusive_from` is the 1-based replicate call at which the stub starts reporting that the box
    killed the run, which is how a machine failure reaches finalize().
    """
    calls = {"verify": 0, "replicate": 0, "review": 0, "revise": 0, "order": []}
    state = {"verify_ok": verify_ok, "replicate_ok": replicate_ok, "failing_check": "number_provenance"}

    def fake_verify(slug, write=True):
        calls["verify"] += 1
        calls["order"].append("verify")
        ok = state["verify_ok"]
        return {"slug": slug, "passed": ok, "n_critical_failed": 0 if ok else 1, "n_major_failed": 0,
                "checks": [{"name": state["failing_check"], "passed": ok, "severity": "critical"}]}

    def fake_replicate(slug):
        calls["replicate"] += 1
        calls["order"].append("replicate")
        if inconclusive_from is not None and calls["replicate"] >= inconclusive_from:
            return {"ok": False, "inconclusive": True, "n_diffs": 0,
                    "infra_failure": "killed by SIGKILL with no traceback",
                    "mem_available_gb_at_start": 0.4}
        return {"ok": state["replicate_ok"], "inconclusive": False,
                "n_diffs": 0 if state["replicate_ok"] else 3}

    def fake_review(slug):
        calls["review"] += 1
        calls["order"].append("review")
        out = {"verdict": review_verdict, "score": 9.0 if review_verdict == "accept" else 6.0}
        if withheld:
            # What review.dual_review returns when fewer reviews came back than were asked for.
            out.update(verdict="revise", score=10, n_valid_reviews=1, n_reviewers_asked=2,
                       withheld=withheld)
        return out

    def fake_run_agent(prompt, **kw):
        calls["revise"] += 1
        calls["order"].append("revise")
        # Captured at call time, before the agent returns. The counter must still be the
        # value the brief arrived with: it moves only after this function returns.
        calls["revisions_when_agent_started"] = tasks["T"].get("revisions")
        if agent_raises:
            raise RuntimeError("killed during revise")
        if agent_result is not None:
            return dict(agent_result)
        if revise_fixes:                       # the revision repairs whatever was broken
            state["verify_ok"] = state["replicate_ok"] = True
        elif revise_shifts:
            # Progress without a fix: a different check is failing now, so another round is warranted.
            state["failing_check"] = f"check_{calls['revise']}"
        return {"log": "x.log", "usage": {}, "ok": True, "result_text": "", "duration_ms": 1}

    tasks = {"T": {"slug": "T", "revisions": rounds, "status": "reviewing",
                   "review_defers": review_defers, **(extra or {})}}
    saved = {}

    def fake_claim(slug, expect, status, **f):
        """The real compare-and-set, against the fixture: finalize must win it before doing any work."""
        want = set(expect) if isinstance(expect, (list, tuple, set)) else {expect}
        if tasks[slug].get("status") not in want:
            return False
        tasks[slug].update(f, status=status)
        saved.update(f, status=status)
        return True

    def fake_set(s, **f):
        tasks[s].update(f)          # so a later claim or held() sees what was just written
        saved.update(f)

    orig = (cycle.vf.verify, cycle.rp.replicate, cycle.rv.dual_review, cycle.run_agent,
            cycle.get_task, cycle.set_task, cycle.claim_task, cycle.journal,
            cycle.has_headroom, cycle.running_agents)
    cycle.vf.verify, cycle.rp.replicate, cycle.rv.dual_review = fake_verify, fake_replicate, fake_review
    cycle.run_agent = fake_run_agent
    cycle.get_task = lambda s: tasks[s]
    cycle.set_task = fake_set
    cycle.claim_task = fake_claim
    cycle.journal = lambda **ev: calls["order"].append("journal:" + str(ev.get("event")))
    # finalize now waits for agent headroom before a revision. Unstubbed, these read the real box and
    # a loaded machine would make every revision sleep out its ten-minute budget inside a unit test.
    cycle.has_headroom = lambda: headroom
    cycle.running_agents = lambda: 0 if headroom else 5
    # The no-headroom path sleeps out its bounded wait; 30 s x 20 would be ten minutes of unit test.
    orig_sleep = cycle.time.sleep
    cycle.time.sleep = lambda s: None
    try:
        try:
            slug, final, score = cycle.finalize("T", deadline=deadline)
        except RuntimeError:
            if not agent_raises:
                raise
            final, score = "raised", None
    finally:
        (cycle.vf.verify, cycle.rp.replicate, cycle.rv.dual_review, cycle.run_agent,
         cycle.get_task, cycle.set_task, cycle.claim_task, cycle.journal,
         cycle.has_headroom, cycle.running_agents) = orig
        cycle.time.sleep = orig_sleep
    # `saved` accumulates every field written by claim_task/set_task, so it carries the final status
    # and the revision count without the caller needing the task dict itself.
    return final, calls, saved


def run_sweep_case(tasks, finalize_results, reaped=(), deadline_min=None):
    """Drive sweep() over a backlog and report what it selected and whether it counts as work."""
    picked = []

    def fake_finalize(slug, deadline=None):
        picked.append(slug)
        return finalize_results.get(slug, (slug, "accepted", 9.0))

    orig = (cycle.finalize, cycle.load_backlog, cycle.reap_orphaned_statuses,
            cycle.reap_orphaned_analyses)
    cycle.finalize = fake_finalize
    cycle.load_backlog = lambda: {"tasks": [dict(t) for t in tasks]}
    cycle.reap_orphaned_statuses = lambda *a, **k: list(reaped)
    # Stubbed because the real one SIGKILLs live processes. An earlier test in tests/test_infra.py
    # called it unstubbed and killed a running brief's analysis.py on this machine; sweep() calls it
    # on every pass, so leaving it live here would do the same thing from a different file.
    cycle.reap_orphaned_analyses = lambda *a, **k: []
    try:
        return picked, cycle.sweep(workers=1, deadline_min=deadline_min)
    finally:
        (cycle.finalize, cycle.load_backlog, cycle.reap_orphaned_statuses,
         cycle.reap_orphaned_analyses) = orig


def run_orphan_case():
    """Drive reap_orphaned_statuses() over a backlog holding every case it must distinguish.

    The real instance: a worker's ESM-2 panel exhausted the box's memory, the running cycle was killed,
    and two briefs were left in `revising` and `finalizing` — statuses rescue.py protects and the
    cycle's sweep does not pick up, so nothing would ever have retried them.
    """
    from datetime import datetime, timezone, timedelta

    def ago(minutes):
        return (datetime.now(timezone.utc) - timedelta(minutes=minutes)).isoformat(timespec="seconds")

    tasks = [
        {"slug": "revising-orphan", "status": "revising", "revisions": 1, "updated_at": ago(90)},
        {"slug": "finalizing-orphan", "status": "finalizing", "updated_at": ago(90)},
        {"slug": "fresh", "status": "revising", "updated_at": ago(10)},     # inside the window
        {"slug": "live", "status": "finalizing", "updated_at": ago(300)},   # but a process holds it
        {"slug": "accepted", "status": "accepted", "updated_at": ago(900)},
        {"slug": "revise", "status": "revise", "updated_at": ago(900)},
    ]
    saved = {}
    by_slug = {t["slug"]: dict(t) for t in tasks}

    def fake_claim(slug, expect, status, **f):
        """The real compare-and-set: reaping a brief back is a claim, not a blind write."""
        want = set(expect) if isinstance(expect, (list, tuple, set)) else {expect}
        if by_slug[slug].get("status") not in want:
            return False
        by_slug[slug].update(f, status=status)
        saved.setdefault(slug, {}).update(f, status=status)
        return True

    orig = (cycle.load_backlog, cycle.set_task, cycle.claim_task, cycle.get_task, cycle.journal,
            cycle.rescue.agent_alive_for)
    cycle.load_backlog = lambda: {"tasks": [dict(t) for t in tasks]}
    cycle.set_task = lambda s, **f: saved.setdefault(s, {}).update(f)
    cycle.claim_task = fake_claim
    cycle.get_task = lambda s: by_slug.get(s)
    cycle.journal = lambda **ev: None
    cycle.rescue.agent_alive_for = lambda s: s == "live"
    try:
        cycle.reap_orphaned_statuses()
    finally:
        (cycle.load_backlog, cycle.set_task, cycle.claim_task, cycle.get_task, cycle.journal,
         cycle.rescue.agent_alive_for) = orig
    out = {t["slug"]: (saved.get(t["slug"]) or {}).get("status") for t in tasks}
    # The revision count must survive: it is what stops the loop from running forever.
    out["revisions_preserved"] = "revisions" not in (saved.get("revising-orphan") or {})
    return out


class _Runner:
    """Stand-in for subprocess.run. Records argv and never starts a unit."""

    def __init__(self, version_ok=True, start_ok=True):
        self.cmds = []
        self.version_ok = version_ok
        self.start_ok = start_ok

    def __call__(self, cmd, **kw):
        cmd = [str(c) for c in cmd]
        self.cmds.append(cmd)
        if "--version" in cmd:
            return subprocess.CompletedProcess(cmd, 0 if self.version_ok else 1, "", "")
        return subprocess.CompletedProcess(cmd, 0 if self.start_ok else 1, "",
                                           "" if self.start_ok else "start failed")


def tick_case(tasks, **kw):
    """Drive run_tick with every side effect stubbed. `sweep` is recorded, not called."""
    events, calls = [], []
    runner = kw.pop("runner", None) or _Runner()
    which = kw.pop("which", lambda name: "/bin/systemd-run")
    active = kw.pop("active_units", 0)
    headroom_ok = kw.pop("headroom_ok", True)
    deadline_min = kw.pop("deadline_min", 25)
    workers = kw.pop("workers", 2)
    no_plan = kw.pop("no_plan", False)
    no_research = kw.pop("no_research", False)
    mono = kw.pop("mono", None)
    on_route = kw.pop("on_route", None)
    by = {t["slug"]: t for t in tasks}

    def build():
        calls.append("routing")
        if on_route:
            on_route()

    def candidates(limit=2):
        calls.append("rescue")
        return []

    def ensure(n):
        calls.append(("plan", n))
        return 0

    def run_one(slug, model, timeout):
        calls.append(("run_one", slug, timeout))
        return {"slug": slug, "ok": True}

    def no_sweep(*a, **k):
        calls.append("sweep")
        return {"finalized": [], "reaped": [], "changed": False, "skipped": [], "idle": []}

    orig = (cycle.routing.build, cycle.rescue.candidates, cycle.rescue.rescue_and_finish,
            cycle.plan.ensure, cycle.load_backlog, cycle.get_task, cycle.journal,
            cycle.dispatch.run_one, cycle.sweep)
    cycle.routing.build = build
    cycle.rescue.candidates = candidates
    cycle.rescue.rescue_and_finish = lambda *a, **k: calls.append("rescue_finish") or {}
    cycle.plan.ensure = ensure
    cycle.load_backlog = lambda: {"tasks": [dict(t) for t in tasks]}
    cycle.get_task = lambda s: by.get(s)
    cycle.journal = lambda **ev: events.append(ev)
    cycle.dispatch.run_one = run_one
    cycle.sweep = no_sweep
    try:
        out = cycle.run_tick(workers=workers, min_pending=4, no_plan=no_plan,
                             no_research=no_research, deadline_min=deadline_min,
                             run=runner, active_units=active, headroom_ok=headroom_ok,
                             mono=mono, which=which)
    finally:
        (cycle.routing.build, cycle.rescue.candidates, cycle.rescue.rescue_and_finish,
         cycle.plan.ensure, cycle.load_backlog, cycle.get_task, cycle.journal,
         cycle.dispatch.run_one, cycle.sweep) = orig
    return out, events, calls, runner


def improve_case(*, deadline_min=40, no_learn=False, mono=None, build_result="__default__",
                 porcelains=("before\n", "after\n")):
    # None is a real builder return ("nothing built"). The default stands in for a run
    # that changed something, which is what the happy-path test wants.
    if build_result == "__default__":
        build_result = {"ok": True}
    events, calls, pub = [], [], {}
    state = {"n": 0}

    @contextlib.contextmanager
    def fake_flock(name, block=False):
        calls.append(("flock", name))
        yield True

    def porc():
        i = min(state["n"], len(porcelains) - 1)
        state["n"] += 1
        return porcelains[i]

    def build(min_requests=2, model=None):
        calls.append(("capability", min_requests))
        return build_result

    def sh(*cmd, **kw):
        text = " ".join(str(c) for c in cmd)
        if "learn.py" in text:
            calls.append("learn")
        elif "selftest.py" in text:
            calls.append("selftest")
        else:
            calls.append(("sh", text))

    def publish(n, deploy=True, include_lib=False):
        pub.update(n=n, deploy=deploy, include_lib=include_lib)
        calls.append("publish")

    orig = (cycle.flock, cycle.journal, cycle.ev.main, cycle.sh, cycle.capability.build,
            cycle.lib_porcelain, cycle.publish)
    cycle.flock = fake_flock
    cycle.journal = lambda **ev: events.append(ev)
    cycle.ev.main = lambda: calls.append("evaluate")
    cycle.sh = sh
    cycle.capability.build = build
    cycle.lib_porcelain = porc
    cycle.publish = publish
    try:
        out = cycle.run_improve(no_learn=no_learn, no_deploy=True, deadline_min=deadline_min, mono=mono)
    finally:
        (cycle.flock, cycle.journal, cycle.ev.main, cycle.sh, cycle.capability.build,
         cycle.lib_porcelain, cycle.publish) = orig
    return out, events, calls, pub


@contextlib.contextmanager
def temp_backlog(tasks):
    """Point the backlog and its lock at a throwaway directory. Never the live queue."""
    d = Path(tempfile.mkdtemp(prefix="cycle-gates-backlog-"))
    locks = d / "locks"
    locks.mkdir()
    path = d / "backlog.json"
    path.write_text(json.dumps({"tasks": tasks}))
    saved = (common.BACKLOG, common.LOCKS, cycle.get_task, cycle.claim_task,
             cycle.set_task, cycle.load_backlog, cycle.journal)
    events = []
    common.BACKLOG, common.LOCKS = path, locks
    cycle.get_task = common.get_task
    cycle.claim_task = common.claim_task
    cycle.set_task = common.set_task
    cycle.load_backlog = common.load_backlog
    cycle.journal = lambda **ev: events.append(ev)
    try:
        yield events
    finally:
        (common.BACKLOG, common.LOCKS, cycle.get_task, cycle.claim_task,
         cycle.set_task, cycle.load_backlog, cycle.journal) = saved


def scheduler_tests():
    """The tick detaches research, stops at its deadline, and does not finalize."""
    tasks = [
        {"slug": "alpha", "status": "pending", "budget_min": 90},
        {"slug": "beta", "status": "pending"},
        {"slug": "held", "status": "reviewing"},
    ]
    out, events, calls, runner = tick_case(tasks, workers=2, active_units=0)
    check("the scheduler tick does not finalize", "sweep" not in calls and "rescue_finish" not in calls,
          str(calls))
    check("the tick still routes, rescues and plans before it dispatches",
          calls[:3] == ["routing", "rescue", ("plan", 4)], str(calls[:3]))
    check("research is detached and only pending briefs are started",
          out["path"] == "detached" and out["started"] == ["alpha", "beta"], str(out))
    starts = [c for c in runner.cmds if "--version" not in c]
    check("one systemd-run per brief, and the probe is not a start",
          len(starts) == 2 and all(c[0] == "systemd-run" and "--user" in c for c in starts),
          str(starts)[:200])
    cmd = starts[0]
    check("the unit name, runtime and kill mode are the ones the tick promised",
          "--unit=bio-research-alpha" in cmd and "RuntimeMaxSec=110min" in cmd
          and "KillMode=mixed" in cmd and cmd[-2:] == ["run", "alpha"]
          and cmd[-3].endswith("dispatch.py"), str(cmd))
    check("a brief with no budget gets the 45 minute default plus the twenty minute slack",
          "RuntimeMaxSec=65min" in starts[1], str(starts[1]))
    check("the detached path is journalled, and run_one is not called",
          any(e.get("event") == "research_dispatch" and e.get("path") == "detached" for e in events)
          and not any(isinstance(c, tuple) and c[0] == "run_one" for c in calls), str(events)[:180])

    out, events, calls, runner = tick_case(tasks, workers=2, active_units=2)
    check("active research units count against the worker cap",
          out["path"] == "skipped" and out.get("reason") == "concurrency" and out["started"] == []
          and runner.cmds == [], str(out))

    out, events, calls, runner = tick_case(tasks, headroom_ok=False)
    check("no headroom means the tick does not start a unit and does not wait",
          out.get("reason") == "no-headroom" and runner.cmds == []
          and any(e.get("event") == "research_dispatch" and e.get("reason") == "no-headroom"
                  for e in events), str(out))

    out, events, calls, runner = tick_case(tasks, which=lambda name: None, workers=2)
    check("without systemd-run the tick falls back to in-process and says so",
          out["path"] == "in-process"
          and [c for c in calls if isinstance(c, tuple) and c[0] == "run_one"]
          == [("run_one", "alpha", 45), ("run_one", "beta", 45)]
          and any(e.get("event") == "research_dispatch" and e.get("path") == "in-process" for e in events),
          str(out))

    bad = _Runner(start_ok=False)
    out, events, calls, _ = tick_case(tasks, runner=bad, workers=1)
    check("a failed start does not fall back into this process",
          out["path"] == "detached" and out["started"] == []
          and not any(isinstance(c, tuple) and c[0] == "run_one" for c in calls)
          and any(e.get("event") == "research_dispatch_failed" for e in events), str(out))

    clock = {"t": 0.0}

    def mono():
        return clock["t"]

    def jump():
        clock["t"] = 26 * 60

    out, events, calls, runner = tick_case(tasks, mono=mono, on_route=jump, deadline_min=25)
    check("a stage past the deadline is not started",
          calls == ["routing"] and runner.cmds == []
          and {e.get("stage") for e in events if e.get("event") == "cycle_past_deadline"}
          >= {"rescue", "plan", "research"}, str(calls))


def improve_tests():
    out, events, calls, pub = improve_case()
    body = [c for c in calls if c != ("flock", "improve")]
    check("improve takes the improve flock and runs the tail in order",
          ("flock", "improve") in calls
          and body == ["evaluate", "learn", ("capability", 2), "selftest", "publish"], str(calls))
    check("a builder that changed lib/ is the only reason publish stages lib/",
          pub.get("include_lib") is True and pub.get("deploy") is False, str(pub))
    check("capability_reported_change is false when the builder did not run or lib/ did not move",
          cycle.capability_reported_change({"ok": True}, "a\n", "b\n") is True
          and cycle.capability_reported_change(None, "a\n", "b\n") is False
          and cycle.capability_reported_change({"ok": True}, "a\n", "a\n") is False)

    _, _, calls, pub = improve_case(build_result=None, porcelains=("a\n", "b\n"))
    check("a builder that returned nothing does not stage lib/",
          pub.get("include_lib") is False, str(pub))

    _, _, calls, pub = improve_case(no_learn=True)
    body = [c for c in calls if c != ("flock", "improve")]
    check("--no-learn still evaluates and publishes, and skips the code-writing stages",
          body == ["evaluate", "publish"] and pub.get("include_lib") is False, str(calls))

    _, events, calls, pub = improve_case(deadline_min=0, mono=lambda: 0.0)
    check("improve does not start a stage that is already past its deadline",
          "evaluate" not in calls and "publish" not in calls
          and any(e.get("event") == "cycle_past_deadline" and e.get("stage") == "evaluate" for e in events),
          str(calls))


def revision_accounting_tests():
    final_r, calls_r, saved_r = run_case("killed-mid-revise", False, True, "revise", rounds=1,
                                        agent_raises=True)
    check("a revise agent that does not return is not charged a revision",
          final_r == "raised" and calls_r.get("revisions_when_agent_started") == 1
          and (saved_r.get("revisions") or 1) == 1,
          f"{final_r} at-start {calls_r.get('revisions_when_agent_started')} saved {saved_r.get('revisions')}")

    final_q, calls_q, saved_q = run_case(
        "quota-probe", False, True, "revise", rounds=1,
        agent_result={"ok": False, "quota": True, "log": "", "duration_ms": 0, "usage": {}})
    check("a revise agent that never started is handed back and not charged",
          final_q == "revise-not-started" and calls_q["revise"] == 1
          and (saved_q.get("revisions") or 1) == 1 and saved_q.get("status") == "revise",
          f"{final_q} rev {saved_q.get('revisions')} status {saved_q.get('status')}")

    final_x, calls_x, saved_x = run_case("exhausted", False, True, "accept", rounds=cycle.MAX_REVISIONS)
    check("a brief at the revision cap whose last review did not accept is exhausted",
          final_x == "exhausted" and saved_x.get("status") == "exhausted" and calls_x["revise"] == 0
          and "journal:revisions_exhausted" in calls_x["order"],
          f"{final_x} {saved_x.get('status')} {calls_x['order'][-4:]}")

    final_ok, _, saved_ok = run_case("accept-at-cap", True, True, "accept", rounds=cycle.MAX_REVISIONS)
    check("an accept at the cap is still an accept",
          final_ok == "accepted" and saved_ok.get("status") == "accepted", f"{final_ok}")

    final_h, _, saved_h = run_case("hold-at-cap", True, True, "accept", rounds=cycle.MAX_REVISIONS,
                                   extra={"operator_note": "still wrong"})
    check("an operator hold whose review accepted stays revise, it is not exhausted",
          final_h == "revise" and saved_h.get("status") == "revise", f"{final_h} {saved_h.get('status')}")

    _, s_idle = run_sweep_case([{"slug": "ready", "status": "reviewing"}],
                               {"ready": ("ready", "revise-not-started", None)})
    check("a revision that never started is not a change worth publishing",
          not s_idle["changed"] and s_idle["finalized"] == [] and len(s_idle["idle"]) == 1, str(s_idle))

    picked_ex, _ = run_sweep_case(
        [{"slug": "spent-terminal", "status": "exhausted", "revisions": cycle.MAX_REVISIONS}], {})
    check("an exhausted brief is terminal: the sweep does not revise it again",
          picked_ex == [], str(picked_ex))


def reopen_and_kill_tests():
    tasks = [
        {"slug": "spent", "status": "revise", "revisions": cycle.MAX_REVISIONS},
        {"slug": "open", "status": "revise", "revisions": 1},
        {"slug": "fresh", "status": "reviewing", "revisions": 0},
    ]
    with temp_backlog(tasks) as events:
        moved = cycle.migrate_exhausted()
        check("migrate-exhausted moves only revise tasks already at the cap",
              moved == ["spent"] and common.get_task("spent")["status"] == "exhausted"
              and common.get_task("open")["status"] == "revise"
              and common.get_task("fresh")["status"] == "reviewing",
              str(moved))
        check("and journals revisions_exhausted for each one",
              any(e.get("event") == "revisions_exhausted" and e.get("task") == "spent" and e.get("via") == "migrate"
                  for e in events), str(events))
        ok = cycle.reopen("spent", "verifier false positive fixed")
        t = common.get_task("spent")
        check("--reopen resets revisions and puts the brief back in reviewing",
              ok and t["status"] == "reviewing" and t["revisions"] == 0, str(t))
        check("and journals reopened with the reason",
              any(e.get("event") == "reopened" and e.get("task") == "spent"
                  and e.get("reason") == "verifier false positive fixed" for e in events), str(events)[-200:])
        check("reopen of an unknown slug does not invent a task",
              cycle.reopen("no-such-brief", "x") is False and common.get_task("no-such-brief") is None)

    with temp_backlog([
        {"slug": "held", "status": "finalizing", "revisions": 1},
        {"slug": "running-one", "status": "running"},
        {"slug": "done", "status": "accepted"},
    ]) as events:
        cycle._KILLED = False
        cycle._CLEANED = False
        cycle._STAGE = "finalize"
        cycle._hold("held", "reviewing")
        cycle._hold("running-one", "pending")
        cycle._hold("done", "reviewing")
        try:
            try:
                cycle._on_term(signal.SIGTERM, None)
                code = None
            except SystemExit as e:
                code = e.code
            cycle._killed_cleanup()
            n_events = len(events)
            cycle._killed_cleanup()
            held, running, done = common.get_task("held"), common.get_task("running-one"), common.get_task("done")
        finally:
            cycle._KILLED = False
            cycle._CLEANED = False
            cycle._HELD.clear()
            cycle._STAGE = "startup"
        check("SIGTERM raises SystemExit 143 so finally-blocks run", code == 143, str(code))
        check("and journals cycle_killed with the stage that was in progress",
              any(e.get("event") == "cycle_killed" and e.get("stage") == "finalize"
                  and e.get("signal") == signal.SIGTERM for e in events) and len(events) == n_events,
              str(events))
        check("a claim this process held is returned to its pre-claim status",
              held["status"] == "reviewing" and held["revisions"] == 1
              and running["status"] == "pending",
              f"held {held['status']} running {running['status']}")
        check("a brief that is no longer in a transient status is left where it is",
              done["status"] == "accepted", done["status"])


def publish_and_unit_tests():
    cmds = []

    @contextlib.contextmanager
    def fake_flock(name, block=False):
        yield True

    def sh(*cmd, **kw):
        cmds.append(tuple(str(c) for c in cmd))
        return subprocess.CompletedProcess(cmd, 0)

    orig = (cycle.sh, cycle.flock)
    cycle.sh, cycle.flock = sh, fake_flock
    old = os.environ.get("BIO_COAUTHOR")
    try:
        os.environ.pop("BIO_COAUTHOR", None)
        cycle.publish(3, deploy=False, include_lib=False)
        first = list(cmds)
        cmds.clear()
        os.environ["BIO_COAUTHOR"] = "Co-Authored-By: Test <t@example.com>"
        cycle.publish(1, deploy=False, include_lib=True)
        second = list(cmds)
    finally:
        cycle.sh, cycle.flock = orig
        if old is None:
            os.environ.pop("BIO_COAUTHOR", None)
        else:
            os.environ["BIO_COAUTHOR"] = old

    def args(batch):
        return [a for cmd in batch for a in cmd]

    check("publish does not stage the whole worktree",
          "-A" not in args(first) and "-A" not in args(second), str(first))
    check("publish stages the paths the loop owns",
          "briefs" in args(first) and "queue" in args(first)
          and "docs/LESSONS.md" in args(first) and "docs/LESSONS_MEASURED.md" in args(first)
          and "-u" in args(first) and "runs" in args(first), str(first))
    check("lib/ is staged only when capability.build reported a change, and papers/ never is",
          "lib" not in args(first) and "lib" in args(second)
          and not any("papers" in a for a in args(first) + args(second)),
          str(args(second)))
    msg1 = next(c[-1] for c in first if len(c) > 2 and c[1] == "commit")
    msg2 = next(c[-1] for c in second if len(c) > 2 and c[1] == "commit")
    check("the co-author trailer defaults to the historical value and follows BIO_COAUTHOR",
          "Co-Authored-By: Claude Opus 5 <noreply@anthropic.com>" in msg1
          and "Co-Authored-By: Test <t@example.com>" in msg2, msg2[:80])
    check("deploy is skipped when asked",
          not any("deploy.sh" in a for a in args(first)), str(first)[-120:])

    ops = REPO / "ops"
    for name in ("bio-improve.service", "bio-improve.timer", "bio-alert@.service"):
        check(f"{name} is installed in ops/", (ops / name).is_file(), name)
    check("bio-cycle times out at 40 minutes and states its deadline",
          "TimeoutStartSec=40min" in (ops / "bio-cycle.service").read_text()
          and "--deadline-min 25" in (ops / "bio-cycle.service").read_text())
    improve = (ops / "bio-improve.service").read_text()
    check("bio-improve times out at 50 minutes and runs --improve",
          "TimeoutStartSec=50min" in improve and "--improve" in improve and "--deadline-min 40" in improve)
    check("the improve timer is hourly",
          "OnUnitActiveSec=60min" in (ops / "bio-improve.timer").read_text())
    n_fail = sum(p.read_text().count("OnFailure=") for p in ops.glob("*.service"))
    check("OnFailure is on every bio service except the alert template",
          n_fail >= 5 and "OnFailure=" not in (ops / "bio-alert@.service").read_text(), str(n_fail))
    check("install.sh ships the improve unit and the alert template",
          "bio-improve" in (ops / "install.sh").read_text()
          and "bio-alert@.service" in (ops / "install.sh").read_text())
    check("reviewer scratch is gitignored", "briefs/*/_review/" in (REPO / ".gitignore").read_text())

    dest = Path(tempfile.mkdtemp(prefix="cycle-gates-alert-")) / "alerts.jsonl"
    live = REPO / "runs" / "alerts.jsonl"
    live_before = live.read_bytes() if live.exists() else None
    env = os.environ.copy()
    env["BIO_ALERTS_PATH"] = str(dest)
    proc = subprocess.run(["bash", str(ops / "alert.sh"), "bio-cycle.service"],
                          env=env, capture_output=True, text=True)
    rec = json.loads(dest.read_text().splitlines()[-1]) if dest.exists() else {}
    live_after = live.read_bytes() if live.exists() else None
    check("alert.sh appends ts, unit and result and does not touch the live alerts log",
          proc.returncode == 0 and rec.get("unit") == "bio-cycle.service" and rec.get("result") == "failed"
          and str(rec.get("ts", "")).endswith("Z") and live_before == live_after,
          f"exit {proc.returncode} {rec} {proc.stderr[-200:]}")

    src = (REPO / "orchestrator" / "cycle.py").read_text()
    tree = ast.parse(src)
    fn = [n for n in tree.body if getattr(n, "name", "") == "main"][0]
    check("main calls sweep only from the sweep path", ast.unparse(fn).count("sweep(") == 1)
    check("the source does not add the whole worktree", "add -A" not in src and 'add", "-A"' not in src)


def wiring_tests():
    events, seen = [], {}

    @contextlib.contextmanager
    def fake_flock(name, block=False):
        seen.setdefault("locks", []).append(name)
        yield True

    def tick(**kw):
        seen["tick"] = dict(kw)
        return {"path": "detached", "started": ["a"], "skipped": ["b"]}

    def fake_sweep(**kw):
        seen["sweep"] = dict(kw)
        return {"finalized": [], "reaped": [], "skipped": [], "idle": [], "changed": False}

    def fake_improve(**kw):
        seen["improve"] = dict(kw)
        return {"locked": False, "include_lib": False}

    orig = (cycle.flock, cycle.journal, cycle.run_tick, cycle.sweep, cycle.run_improve,
            cycle.migrate_exhausted, cycle.reopen)
    cycle.flock = fake_flock
    cycle.journal = lambda **ev: events.append(ev)
    cycle.run_tick = tick
    cycle.sweep = fake_sweep
    cycle.run_improve = fake_improve
    cycle.migrate_exhausted = lambda: seen.update(migrate=True) or ["spent"]
    cycle.reopen = lambda slug, reason="": seen.update(reopen=(slug, reason)) or True
    try:
        cycle.main(["--workers", "4", "--min-pending", "10", "--no-deploy"])
        check("the tick defaults to a 25 minute deadline and does not sweep",
              seen.get("tick", {}).get("deadline_min") == 25 and seen.get("tick", {}).get("workers") == 4
              and "sweep" not in seen and seen.get("locks") == ["cycle"], str(seen))
        check("the tick journals which dispatch path it used",
              any(e.get("event") == "cycle_end" and e.get("path") == "detached" for e in events), str(events))
        seen.clear(); events.clear()
        cycle.main(["--sweep", "--no-deploy"])
        check("a sweep with no deadline stays unbounded",
              seen.get("sweep", {}).get("deadline_min") is None and seen.get("sweep", {}).get("max_revise") == 1
              and seen.get("locks") == ["sweep"], str(seen))
        seen.clear()
        cycle.main(["--sweep", "--deadline-min", "75", "--no-deploy"])
        check("a sweep deadline is the one the unit passed",
              seen.get("sweep", {}).get("deadline_min") == 75, str(seen.get("sweep")))
        seen.clear()
        cycle.main(["--improve"])
        check("improve defaults to a 40 minute deadline and does not sweep",
              seen.get("improve", {}).get("deadline_min") == 40 and "sweep" not in seen, str(seen))
        seen.clear()
        cycle.main(["--migrate-exhausted"])
        check("migrate-exhausted is a one-shot entry point", seen.get("migrate") is True, str(seen))
        seen.clear()
        cycle.main(["--reopen", "spent-brief", "--reason", "gates moved"])
        check("reopen is a one-shot entry point and keeps the reason",
              seen.get("reopen") == ("spent-brief", "gates moved"), str(seen.get("reopen")))
    finally:
        (cycle.flock, cycle.journal, cycle.run_tick, cycle.sweep, cycle.run_improve,
         cycle.migrate_exhausted, cycle.reopen) = orig
        cycle._KILLED = False
        cycle._CLEANED = False


def main():
    # 1. the happy path: every gate passes, reviews run, the brief is accepted
    final, calls, _ = run_case("clean", True, True, "accept")
    first_three = [c for c in calls["order"] if c in ("verify", "replicate", "review")][:3]
    check("a clean brief runs verify, then replicate, then review, in that order",
          first_three == ["verify", "replicate", "review"], str(first_three))
    check("a clean brief with an accept verdict is accepted", final == "accepted", final)

    # 2. the verifier fails: the reviews must not be spent
    final, calls, _ = run_case("verify-fail", False, True, "accept", rounds=1)
    check("a critical verifier failure skips the model reviews entirely",
          calls["review"] == 0, f"review called {calls['review']}x")
    check("and the brief is not accepted on the reviewer's accept verdict",
          final != "accepted", final)
    check("and the skip is journalled with its reason",
          any(c == "journal:review_skipped" for c in calls["order"]), str(calls["order"]))

    # 3. replication fails: same
    final, calls, _ = run_case("replicate-fail", True, False, "accept", rounds=1)
    check("a replication failure also skips the model reviews",
          calls["review"] == 0, f"review called {calls['review']}x")
    check("and blocks acceptance", final != "accepted", final)

    # 4. one revision round, and it repairs the brief
    final, calls, _ = run_case("revise-fix", False, True, "accept", rounds=0, revise_fixes=True)
    check("a failing brief gets exactly one revision round",
          calls["revise"] == 1, f"revise called {calls['revise']}x")
    check("the gates are re-run after the revision",
          calls["verify"] == 2 and calls["replicate"] == 2,
          f"verify {calls['verify']}x replicate {calls['replicate']}x")
    check("reviews run once the mechanical gates pass on the second round",
          calls["review"] == 1, f"review called {calls['review']}x")
    check("a repaired brief can then be accepted", final == "accepted", final)

    # 5. a revision that does not repair it does not loop forever
    final, calls, _ = run_case("revise-nofix", False, True, "accept", rounds=0, revise_fixes=False)
    check("a revision that does not fix the brief is not retried again",
          calls["revise"] == 1, f"revise called {calls['revise']}x")
    check("and the brief ends unaccepted", final != "accepted", final)

    # 5b. a revision that changes WHICH gate is failing has made progress and earns another round,
    #     up to the cap. A single round used to be the limit, which stranded briefs permanently.
    final, calls, saved = run_case("revise-shift", False, True, "accept", rounds=0, revise_shifts=True)
    check("a revision that changes the blocking check earns another round",
          calls["revise"] == cycle.MAX_REVISIONS, f"revise called {calls['revise']}x, cap {cycle.MAX_REVISIONS}")
    check("but never more than the configured cap",
          calls["revise"] <= cycle.MAX_REVISIONS, str(calls["revise"]))

    # 5c. stalling is recorded, so the cycle's re-finalize sweep knows not to pick it up again
    final, calls, saved = run_case("revise-stall", False, True, "accept", rounds=0, revise_fixes=False)
    check("a stalled revision records the blockers it stalled on",
          bool(saved.get("stalled")) and "number_provenance" in (saved["stalled"] or {}).get("blockers", []),
          str(saved.get("stalled")))
    check("and journals that it stalled",
          any(c == "journal:revision_stalled" for c in calls["order"]), str(calls["order"]))

    # 7. recheck() re-runs the mechanical gates without buying fresh reviews
    rc = {"verify": 0, "replicate": 0, "review": 0}
    tasks = {"T": {"slug": "T", "review_merged": {"verdict": "accept", "score": 9.0}}}
    saved2 = {}
    orig = (cycle.vf.verify, cycle.rp.replicate, cycle.rv.dual_review, cycle.get_task,
            cycle.set_task, cycle.journal)
    try:
        def v(slug, write=True):
            rc["verify"] += 1
            return {"passed": True, "n_critical_failed": 0, "n_major_failed": 0, "checks": []}
        cycle.vf.verify = v
        cycle.rp.replicate = lambda slug: (rc.__setitem__("replicate", rc["replicate"] + 1), {"ok": True})[1]
        cycle.rv.dual_review = lambda slug: rc.__setitem__("review", rc["review"] + 1)
        cycle.get_task = lambda s: tasks[s]
        cycle.set_task = lambda s, **f: saved2.update(f)
        cycle.journal = lambda **ev: None
        _, final_rc, score_rc = cycle.recheck("T")
    finally:
        (cycle.vf.verify, cycle.rp.replicate, cycle.rv.dual_review, cycle.get_task,
         cycle.set_task, cycle.journal) = orig
    check("recheck re-runs the mechanical gates", rc["verify"] == 1 and rc["replicate"] == 1, str(rc))
    check("recheck spends no model reviews", rc["review"] == 0, str(rc))
    check("recheck restores acceptance when the gates now pass and the prior verdict was accept",
          final_rc == "accepted" and score_rc == 9.0, f"{final_rc} {score_rc}")

    # 8. an operator note is a hold: a defect found outside the automated gates still blocks acceptance
    tasks = {"T": {"slug": "T", "revisions": 9, "status": "reviewing",
                   "operator_note": "the headline is a chain artifact"}}
    saved3 = {}
    orig = (cycle.vf.verify, cycle.rp.replicate, cycle.rv.dual_review, cycle.get_task,
            cycle.set_task, cycle.claim_task, cycle.journal)
    seen = []
    try:
        cycle.claim_task = lambda s, expect, status, **f: bool(saved3.update(f, status=status) or True)
        cycle.vf.verify = lambda slug, write=True: {"passed": True, "n_critical_failed": 0,
                                                    "n_major_failed": 0, "checks": []}
        cycle.rp.replicate = lambda slug: {"ok": True}
        cycle.rv.dual_review = lambda slug: {"verdict": "accept", "score": 10.0}
        cycle.get_task = lambda s: tasks[s]
        cycle.set_task = lambda s, **f: saved3.update(f)
        cycle.journal = lambda **ev: seen.append(ev.get("event"))
        _, final_op, _ = cycle.finalize("T")
    finally:
        (cycle.vf.verify, cycle.rp.replicate, cycle.rv.dual_review, cycle.get_task,
         cycle.set_task, cycle.claim_task, cycle.journal) = orig
    check("an operator note blocks acceptance even with both gates clean and a 10 from reviewers",
          final_op != "accepted", final_op)
    check("and the hold is journalled", "operator_hold" in seen, str(seen))

    # 8b. The hold must drive a revision, not merely relabel the outcome. Applied only at the end, a
    #     brief with clean gates would be marked `revise` with no revision ever run, and the cycle's
    #     sweep would pick it up and do the same thing again indefinitely.
    calls_op = {"revise": 0}
    tasks2 = {"T": {"slug": "T", "revisions": 0, "status": "reviewing",
                    "operator_note": "a chain artifact"}}
    saved4 = {}
    orig = (cycle.vf.verify, cycle.rp.replicate, cycle.rv.dual_review, cycle.run_agent,
            cycle.get_task, cycle.set_task, cycle.claim_task, cycle.journal,
            cycle.has_headroom, cycle.running_agents)
    try:
        cycle.claim_task = lambda s, expect, status, **f: bool(saved4.update(f, status=status) or True)
        cycle.has_headroom, cycle.running_agents = (lambda: True), (lambda: 0)
        cycle.vf.verify = lambda slug, write=True: {"passed": True, "n_critical_failed": 0,
                                                    "n_major_failed": 0, "checks": []}
        cycle.rp.replicate = lambda slug: {"ok": True}
        cycle.rv.dual_review = lambda slug: {"verdict": "accept", "score": 10.0}

        def _agent(prompt, **kw):
            calls_op["revise"] += 1
            calls_op["prompt"] = prompt
            return {"log": "x.log", "usage": {}, "ok": True, "result_text": "", "duration_ms": 1}
        cycle.run_agent = _agent
        cycle.get_task = lambda s: {**tasks2[s], **saved4}
        cycle.set_task = lambda s, **f: saved4.update(f)
        cycle.journal = lambda **ev: None
        _, final_op2, _ = cycle.finalize("T")
    finally:
        (cycle.vf.verify, cycle.rp.replicate, cycle.rv.dual_review, cycle.run_agent,
         cycle.get_task, cycle.set_task, cycle.claim_task, cycle.journal,
         cycle.has_headroom, cycle.running_agents) = orig
    check("a held brief actually gets a revision run, exactly once",
          calls_op["revise"] == 1, f"revise called {calls_op['revise']}x")
    check("and the note text is handed to that revision",
          "chain artifact" in (calls_op.get("prompt") or ""), "note not in revise prompt")
    check("and it still is not accepted until the note is cleared",
          final_op2 != "accepted", final_op2)

    # 8c. Two processes now sweep this backlog: the 5-minute bio-sweep and the full cycle, which can sit
    #     for two hours waiting on research. The status transition to `finalizing` is the claim, and the
    #     loser must do nothing at all — not verify, not replicate, and above all not review, because
    #     two reviewers on one brief is twice the model quota for the same verdict.
    lost_calls = {"verify": 0, "replicate": 0, "review": 0}
    orig = (cycle.vf.verify, cycle.rp.replicate, cycle.rv.dual_review, cycle.get_task,
            cycle.set_task, cycle.claim_task, cycle.journal)
    try:
        cycle.vf.verify = lambda slug, write=True: lost_calls.__setitem__("verify", 1)
        cycle.rp.replicate = lambda slug: lost_calls.__setitem__("replicate", 1)
        cycle.rv.dual_review = lambda slug: lost_calls.__setitem__("review", 1)
        cycle.get_task = lambda s: {"slug": s, "status": "finalizing"}
        cycle.set_task = lambda s, **f: None
        cycle.claim_task = lambda s, expect, status, **f: False       # someone else got there first
        cycle.journal = lambda **ev: None
        _, final_lost, score_lost = cycle.finalize("T")
    finally:
        (cycle.vf.verify, cycle.rp.replicate, cycle.rv.dual_review, cycle.get_task,
         cycle.set_task, cycle.claim_task, cycle.journal) = orig
    check("a brief another process already claimed is not finalized twice",
          final_lost == "not-claimed" and score_lost is None, f"{final_lost} {score_lost}")
    check("and the loser spends no gate on it at all",
          lost_calls == {"verify": 0, "replicate": 0, "review": 0}, str(lost_calls))

    # 6d. an optional stage may fail without stopping the cycle, but never without leaving a record.
    #     Every one of these was `except Exception as e: print(...)`, and the planner failed that way
    #     for twelve hours — runs completing ok=True and adding zero questions, the pending queue
    #     draining to three, every loop reporting healthy — because the only trace was a line on a
    #     oneshot service's stdout that no dashboard, learner or journal reader ever sees.
    seen_stage = []
    orig_j = cycle.journal
    try:
        cycle.journal = lambda **ev: seen_stage.append(ev)
        reached = False
        with cycle.stage("demo", min_pending=10):
            raise ValueError("boom")
        reached = True          # the cycle must continue past the failure
    finally:
        cycle.journal = orig_j
    check("a failing stage does not propagate, so the rest of the cycle still runs", reached)
    ev0 = seen_stage[0] if seen_stage else {}
    check("and it journals stage_failed with the stage name and the exception",
          ev0.get("event") == "stage_failed" and ev0.get("stage") == "demo"
          and "ValueError: boom" == ev0.get("error"), str(ev0))
    check("and the traceback and the caller's context go with it",
          "ValueError" in (ev0.get("traceback") or "") and ev0.get("min_pending") == 10, str(ev0))
    seen_stage.clear()
    orig_j = cycle.journal
    try:
        cycle.journal = lambda **ev: seen_stage.append(ev)
        with cycle.stage("quiet"):
            pass
    finally:
        cycle.journal = orig_j
    check("and a stage that succeeds journals nothing", seen_stage == [], str(seen_stage))

    # 6. the reviewers alone cannot withhold acceptance arbitrarily, nor grant it past a gate
    final, _, _ = run_case("reviewers-reject", True, True, "reject", rounds=1)
    check("a reviewer reject verdict still rejects even when both gates pass",
          final == "rejected", final)

    # 6b. briefs stranded in a transient status by a killed cycle must be returned to a retryable one
    orph = run_orphan_case()
    check("a brief idle in `revising` with no process is returned to `revise`",
          orph["revising-orphan"] == "revise", str(orph))
    check("and keeps its revision count, so the loop continues instead of re-buying reviews",
          orph["revisions_preserved"], str(orph))
    check("a brief idle in `finalizing` with no process is returned to `reviewing`",
          orph["finalizing-orphan"] == "reviewing", str(orph))
    check("a brief inside the idle window is left alone",
          orph["fresh"] is None, str(orph))
    check("a brief with a live process is left alone however idle",
          orph["live"] is None, str(orph))
    check("and a status that is not transient is never touched",
          orph["accepted"] is None and orph["revise"] is None, str(orph))

    # 6c. the sweep is what the 5-minute timer runs, and it publishes. It must select exactly the work
    #     whose research has finished, and it must not call an empty pass "a change" — at that period an
    #     unconditional publish is 288 empty commits and 288 pointless redeploys a day, which buries the
    #     commits that record something.
    sweep_tasks = [
        {"slug": "ready", "status": "reviewing"},
        {"slug": "needs-work", "status": "revise", "revisions": 0},
        {"slug": "stuck", "status": "revise", "revisions": 0, "stalled": {"at_round": 1}},
        {"slug": "spent", "status": "revise", "revisions": cycle.MAX_REVISIONS},
        {"slug": "mid-flight", "status": "finalizing"},
        {"slug": "busy", "status": "revising"},
        {"slug": "done", "status": "accepted"},
        {"slug": "waiting", "status": "pending"},
    ]
    picked, s = run_sweep_case(sweep_tasks, {})
    check("the sweep takes briefs whose research has finished",
          set(picked) == {"ready", "needs-work"}, str(picked))

    # The revise cap is what bounds how long a sweep runs, and the standalone 5-minute sweep passes 1.
    # Every `reviewing` brief is still taken on the same pass — capping revisions must never starve the
    # new work the loop exists for.
    many = ([{"slug": f"r{i}", "status": "reviewing"} for i in range(4)]
            + [{"slug": f"v{i}", "status": "revise", "revisions": 0} for i in range(4)])
    picked_cap, _ = run_sweep_case(many, {}, )
    check("max_revise defaults to 3 revisions alongside every reviewing brief",
          len([p for p in picked_cap if p.startswith("v")]) == 3
          and len([p for p in picked_cap if p.startswith("r")]) == 4, str(picked_cap))
    check("and leaves a stalled revision, a spent one, a claimed one and unstarted work alone",
          not ({"stuck", "spent", "mid-flight", "busy", "done", "waiting"} & set(picked)), str(picked))
    check("a sweep that finalized something counts as a change worth publishing",
          s["changed"] and len(s["finalized"]) == 2, str(s))

    picked, s = run_sweep_case([{"slug": "done", "status": "accepted"}], {})
    check("a sweep with nothing to do publishes nothing",
          picked == [] and not s["changed"], str(s))

    picked, s = run_sweep_case([{"slug": "ready", "status": "reviewing"}],
                               {"ready": ("ready", "not-claimed", None)})
    check("a brief the other sweeper already claimed is not this sweep's work",
          picked == ["ready"] and s["finalized"] == [] and not s["changed"], str(s))

    _, s = run_sweep_case([{"slug": "done", "status": "accepted"}], {},
                          reaped=[("x", "revising", "revise", 99.0)])
    check("but reaping an orphan is a change, so the recovery reaches the dashboard",
          s["changed"] and len(s["reaped"]) == 1, str(s))

    # 7. a replication the machine killed is not evidence against the brief.
    # replicate() used to report every non-zero exit as the diff "analysis.py failed or produced no
    # result.json". An out-of-memory kill then reached the worker as a reproducibility defect, sending
    # it to hunt a bug that was not in its code — and because the blocking set would not change, the
    # brief would stall after two wasted rounds. Infrastructure failure must defer, not accuse.
    final, calls_inc, saved_inc = run_case("replication-killed", True, True, "accept",
                                           inconclusive_from=1)
    check("an inconclusive replication spends no model reviews",
          calls_inc["review"] == 0, f"review called {calls_inc['review']}x")
    check("and triggers no revision round",
          calls_inc["revise"] == 0, f"revise called {calls_inc['revise']}x")
    check("and does not mark the brief revise, rejected or accepted",
          final == "deferred", final)
    check("and puts it back at reviewing, which the cycle sweep re-picks up",
          saved_inc.get("status") == "reviewing", str(saved_inc.get("status")))
    check("and records why, so a deferral is never silent",
          "SIGKILL" in str(saved_inc.get("replication_deferred")), str(saved_inc.get("replication_deferred")))

    # 7b. the regression guard for the above: a replication that genuinely disagrees must still block.
    final, calls_bad, _ = run_case("replication-differs", True, False, "accept", rounds=1)
    check("a replication that genuinely differs still blocks acceptance and skips reviews",
          final != "accepted" and calls_bad["review"] == 0, f"{final}, review {calls_bad['review']}x")

    # 7c. a kill arriving only after a revision must not be read as the revision having failed
    final, calls_late, saved_late = run_case("killed-after-revision", False, True, "accept",
                                              revise_fixes=True, inconclusive_from=2)
    check("a kill on the post-revision replication defers instead of rejecting",
          final == "deferred", final)
    check("and the revision that already ran is kept on the record",
          (saved_late.get("revisions") or 0) >= 1, str(saved_late.get("revisions")))

    # 8. A loop that ends by being killed abandons its claims; one that returns gives them back.
    #
    # Measured on this machine on 2026-10-17: bio-sweep.service hit TimeoutStartSec=90min, systemd
    # SIGTERMed it and then logged "Failed to kill control group ... Invalid argument" followed by
    # "Unit process 965751 remains running after unit stopped" twice — two finalize threads outlived
    # their own service still holding claims. At the same moment six briefs sat in `revising` against
    # three live agents, load 9.3 on four cores and 1.5 GB available against the 1.8 GB floor
    # has_headroom() exists to defend: every one of them had waited out the bounded headroom wait and
    # dispatched anyway, which makes backpressure a delay rather than backpressure.

    # 8a. A finalize with no room left for a replication must not claim the brief at all. Claiming and
    # releasing would be visible as a touch on a brief nothing was done to.
    final_pd, calls_pd, saved_pd = run_case("past-deadline", True, True, "accept",
                                            deadline=cycle.time.monotonic() + 60)
    check("a finalize past its deadline declines the brief instead of claiming it",
          final_pd == "past-deadline", final_pd)
    check("and runs no gate at all, so nothing is paid for and nothing is half-done",
          calls_pd["verify"] == 0 and calls_pd["replicate"] == 0 and calls_pd["review"] == 0,
          str(calls_pd))
    check("and leaves the status untouched for the next pass",
          saved_pd.get("status") is None, str(saved_pd))

    # 8b. A deadline generous enough for the replication must not interfere.
    final_room, calls_room, _ = run_case("deadline-with-room", True, True, "accept",
                                         deadline=cycle.time.monotonic() + (cycle.MIN_LEFT_FOR_FINALIZE_MIN + 30) * 60)
    check("a deadline with room for a replication changes nothing",
          final_room == "accepted" and calls_room["replicate"] == 1, f"{final_room} {calls_room}")

    # 8c. No headroom after the bounded wait: hand the brief back rather than dispatch into a box that
    # has already refused. The revision count must NOT move, or repeated postponements would spend
    # MAX_REVISIONS on rounds that never ran.
    final_nh, calls_nh, saved_nh = run_case("no-headroom", False, True, "revise", rounds=1,
                                            headroom=False)
    check("with no headroom the revision is postponed, not dispatched",
          calls_nh["revise"] == 0, str(calls_nh))
    check("and the brief is handed back to `revise` for a later pass",
          final_nh == "no-headroom" and saved_nh.get("status") == "revise",
          f"{final_nh}, status {saved_nh.get('status')}")
    check("and no revision is charged for a round that never ran",
          (saved_nh.get("revisions") or 1) == 1, str(saved_nh.get("revisions")))
    check("and the release is journalled, so a postponement is never silent",
          "journal:finalize_released" in calls_nh["order"], str(calls_nh["order"][-4:]))

    # 8d. Headroom present: the same case must still revise, or 8c proves nothing.
    _, calls_hr, saved_hr = run_case("headroom", False, True, "revise", rounds=1, headroom=True)
    check("with headroom the same brief does revise, so the postponement is the headroom's doing",
          calls_hr["revise"] == 1 and (saved_hr.get("revisions") or 0) == 2,
          f"revise {calls_hr['revise']}x, revisions {saved_hr.get('revisions')}")
    check("and the counter has not moved yet when the agent is entered",
          calls_hr.get("revisions_when_agent_started") == 1,
          str(calls_hr.get("revisions_when_agent_started")))

    # 8e. The sweep stops submitting at its deadline and SAYS what it left — a sweep that truncates
    # quietly reads like a sweep that found nothing.
    ready = [{"slug": f"r{i}", "status": "reviewing"} for i in range(5)]
    picked_dl, s_dl = run_sweep_case(ready, {}, deadline_min=1)
    check("a sweep whose deadline has no room for a replication starts nothing",
          picked_dl == [], str(picked_dl))
    check("and names every brief it left for the next pass",
          s_dl["skipped"] == [t["slug"] for t in ready], str(s_dl["skipped"]))
    check("and a sweep that started nothing publishes nothing",
          not s_dl["changed"], str(s_dl))

    # 8f. A brief handed straight back is not work, so it must not trigger a commit and a deploy.
    _, s_idle = run_sweep_case([{"slug": "ready", "status": "reviewing"}],
                               {"ready": ("ready", "no-headroom", None)})
    check("a brief handed back for want of headroom is not a change worth publishing",
          not s_idle["changed"] and s_idle["finalized"] == [] and len(s_idle["idle"]) == 1,
          str(s_idle))

    # 8h. A reviewer that did not run is not a verdict. review.dual_review withholds acceptance when
    # fewer reviews came back than were asked for (a model quota failure, usually), and the merged
    # verdict is then `revise` — which would send a 45-60 minute revision agent to fix a brief whose
    # only problem is that a reviewer failed. Same reasoning as the inconclusive-replication deferral.
    final_w, calls_w, saved_w = run_case("review-withheld", True, True, "accept",
                                         withheld="1 of 2 reviewers produced a valid review")
    check("a withheld acceptance defers for re-review instead of revising",
          final_w == "review-deferred" and calls_w["revise"] == 0, f'{final_w}, revise {calls_w["revise"]}x')
    check("and the brief goes back to `reviewing`, which the sweep picks up",
          saved_w.get("status") == "reviewing", str(saved_w.get("status")))
    check("and the deferral is counted, so it cannot bounce for ever",
          saved_w.get("review_defers") == 1, str(saved_w.get("review_defers")))
    check("and the reason is recorded on the task",
          "valid review" in str((saved_w.get("review_deferred") or {}).get("why")),
          str(saved_w.get("review_deferred"))[:80])

    # Past the cap it stops deferring and says the brief needs a reviewer model, not a revision.
    final_x, calls_x, saved_x = run_case("review-withheld-exhausted", True, True, "accept",
                                         withheld="1 of 2 reviewers produced a valid review",
                                         review_defers=3)
    check("past the deferral cap the brief stops bouncing",
          final_x == "review-unavailable" and saved_x.get("status") == "revise",
          f'{final_x}, status {saved_x.get("status")}')
    check("and says it needs a reviewer model rather than a revision",
          "needs a reviewer" in str((saved_x.get("review_unavailable") or {}).get("note")),
          str(saved_x.get("review_unavailable"))[:90])
    check("and still spends no revision agent", calls_x["revise"] == 0, str(calls_x["revise"]))

    # 8f-2. Oldest first. A replication costs up to an hour and the sweep runs two at a time, so the
    # order of `todo` decides who waits: pathogen-sequencing-capacity-latam sat in `reviewing` for six
    # hours this morning behind briefs that became ready after it, purely because the backlog is
    # insertion-ordered.
    jumbled = [
        {"slug": "newest", "status": "reviewing", "updated_at": "2026-10-17T06:00:00+00:00"},
        {"slug": "oldest", "status": "reviewing", "updated_at": "2026-10-17T01:15:00+00:00"},
        {"slug": "middle", "status": "reviewing", "updated_at": "2026-10-17T03:30:00+00:00"},
        {"slug": "rev-new", "status": "revise", "revisions": 0, "updated_at": "2026-10-17T05:00:00+00:00"},
        {"slug": "rev-old", "status": "revise", "revisions": 0, "updated_at": "2026-10-17T02:00:00+00:00"},
    ]
    picked_order, _ = run_sweep_case(jumbled, {})
    check("the sweep takes the longest-waiting brief first, not the first one inserted",
          picked_order[:3] == ["oldest", "middle", "newest"], str(picked_order))
    check("and reviewing still outranks revise, however long the revise has waited",
          picked_order.index("oldest") < picked_order.index("rev-old")
          and picked_order.index("newest") < picked_order.index("rev-old"), str(picked_order))
    # And when the revise cap bites, it is the longest-waiting revise that gets the slot.
    picked_cap2, _ = run_sweep_case([t for t in jumbled if t["status"] == "revise"], {})
    orig_max = cycle.MAX_REVISIONS
    check("the revise slot goes to the longest-waiting revision",
          picked_cap2[0] == "rev-old", str(picked_cap2))
    assert cycle.MAX_REVISIONS == orig_max

    # 8f-3. Reaping a brief back out of a transient status is a claim, so a brief that moved on in
    # the meantime keeps its holder. Without the compare-and-set, the reaper's blind write could take a
    # brief away from a finalize that was merely quiet — a replication runs for up to 1,476 seconds
    # with nothing touching the task, and after a revision agent exits there is no live cursor-agent
    # for agent_alive_for to find either.
    moved = [{"slug": "moved-on", "status": "revising", "updated_at": "2026-01-01T00:00:00+00:00"}]
    lost = {}
    orig_r = (cycle.load_backlog, cycle.claim_task, cycle.get_task, cycle.journal,
              cycle.rescue.agent_alive_for)
    cycle.load_backlog = lambda: {"tasks": [dict(t) for t in moved]}
    cycle.claim_task = lambda sl, expect, status, **f: False       # someone else got there first
    cycle.get_task = lambda sl: {"slug": sl, "status": "accepted"}
    cycle.journal = lambda **ev: lost.setdefault(ev.get("event"), 0) or lost.update(
        {ev.get("event"): lost.get(ev.get("event"), 0) + 1})
    cycle.rescue.agent_alive_for = lambda sl: False
    try:
        got = cycle.reap_orphaned_statuses()
    finally:
        (cycle.load_backlog, cycle.claim_task, cycle.get_task, cycle.journal,
         cycle.rescue.agent_alive_for) = orig_r
    check("a brief whose status moved on is not reaped out from under its holder",
          got == [], str(got))
    check("and the lost reap is journalled rather than passed over in silence",
          lost.get("orphan_reap_lost") == 1, str(lost))

    # 8g. A finalize that raises must not take the whole sweep down with it.
    def boom(slug, deadline=None):
        raise RuntimeError("gate exploded")

    orig_fin, orig_bl, orig_ros, orig_roa = (cycle.finalize, cycle.load_backlog,
                                             cycle.reap_orphaned_statuses, cycle.reap_orphaned_analyses)
    cycle.finalize = boom
    cycle.load_backlog = lambda: {"tasks": [{"slug": "bad", "status": "reviewing"}]}
    cycle.reap_orphaned_statuses = lambda *a, **k: []
    cycle.reap_orphaned_analyses = lambda *a, **k: []
    try:
        s_boom = cycle.sweep(workers=1)
    finally:
        (cycle.finalize, cycle.load_backlog, cycle.reap_orphaned_statuses,
         cycle.reap_orphaned_analyses) = (orig_fin, orig_bl, orig_ros, orig_roa)
    check("a finalize that raises is recorded and the sweep still returns",
          len(s_boom["finalized"]) == 1 and "error: RuntimeError" in s_boom["finalized"][0][1],
          str(s_boom["finalized"]))

    # Scheduler tick, improvement tail, revision accounting, kill path, publish, units.
    # These stub every agent, every systemd-run and the live backlog. Nothing here
    # starts a unit or writes queue/backlog.json.
    scheduler_tests()
    improve_tests()
    revision_accounting_tests()
    reopen_and_kill_tests()
    publish_and_unit_tests()
    wiring_tests()

    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
