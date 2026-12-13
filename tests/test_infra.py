#!/usr/bin/env python
"""Tests for the orchestrator's own machinery: measured routing, rescue, and cache warming.

Run: .venv/bin/python tests/test_infra.py

Most of these are regressions for defects that were actually in this code. Two of them were caught only
by looking at the numbers the new code produced — a routing rule that demoted the best-measured model
below untried ones, and a rescue guard that could not see an already-running rescue — so they are the
cases most worth pinning down.
"""
import json, os, sys, tempfile, time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))
sys.path.insert(0, str(REPO / "lib"))

import common, routing, rescue, warm, replicate

_checks = []


def check(name):
    def deco(fn):
        _checks.append((name, fn))
        return fn
    return deco


# ---- routing ----------------------------------------------------------------
@check("routing: the best measured model leads and untried models explore from second place")
def t_explore():
    cfg = ["opus", "sol", "grok", "composer", "auto"]
    out = routing._explore_after_leader(["opus", "grok"], ["sol", "composer", "auto"], cfg)
    assert out[0] == "opus", f"best measured model must lead, got {out}"
    assert out[1] == "sol", f"untried models explore from second, got {out}"
    assert out[-1] == "grok", f"worse measured models come last, got {out}"
    assert sorted(out) == sorted(cfg), f"routing must not add or drop models: {out}"


@check("routing: with nothing measured, the configured order is kept")
def t_explore_empty():
    cfg = ["a", "b", "c"]
    assert routing._explore_after_leader([], cfg, cfg) == cfg


@check("routing: a reviewer is never ranked, because every available signal is leniency")
def t_no_reviewer_rank():
    out = routing.build()
    rev = out["roles"]["review"]
    assert rev["ranked"] == list(common.MODEL_CHAINS["review"]), \
        "the review chain must stay as configured"
    assert rev["ranked_by_measurement"] == [], "reviewers must not be ranked on the current signals"
    assert "leniency" in rev["note"], "the note must say why the chain is not reordered"
    for m, st in rev["stats"].items():
        assert "mean_score_given" in st and "score_spread" in st, f"{m} missing descriptive stats"


@check("routing: research ranking discounts a model whose runs time out")
def t_discount():
    stats = {
        "steady": {"n": 10, "scores": [7.0] * 10, "timed_out": 0, "blocked": 0},
        "spiky": {"n": 10, "scores": [8.0] * 10, "timed_out": 8, "blocked": 0},
    }
    ranked = routing.rank_research(stats)
    assert ranked[0][0] == "steady", f"a reliable 7 must outrank an unreliable 8: {ranked}"


@check("chain_for: only reorders the configured chain, never introduces a model")
def t_chain_closed():
    for role in ("research", "review", "revise", "plan"):
        got = common.chain_for(role)
        cfg = common.MODEL_CHAINS[role]
        assert sorted(got) == sorted(cfg), f"{role}: chain_for changed the member set: {got} vs {cfg}"


@check("chain_for: a corrupt or missing routing file falls back to the configured chain")
def t_chain_fallback():
    orig = common.ROUTING_STATE
    with tempfile.TemporaryDirectory() as d:
        bad = Path(d) / "routing.json"
        bad.write_text("{not json")
        common.ROUTING_STATE = bad
        try:
            assert common.chain_for("research") == list(common.MODEL_CHAINS["research"])
            common.ROUTING_STATE = Path(d) / "absent.json"
            assert common.chain_for("research") == list(common.MODEL_CHAINS["research"])
        finally:
            common.ROUTING_STATE = orig


# ---- rescue -----------------------------------------------------------------
@check("rescue: refuses a script that does not parse")
def t_unparseable():
    with tempfile.TemporaryDirectory() as d:
        p = Path(d)
        (p / "analysis.py").write_text("def broken(:\n    pass\n")
        ok, why = rescue.analysis_runnable(p)
        assert not ok and "does not parse" in why, (ok, why)


@check("rescue: refuses a script with no --out contract")
def t_no_out():
    with tempfile.TemporaryDirectory() as d:
        p = Path(d)
        (p / "analysis.py").write_text("print('hello')\n")
        ok, why = rescue.analysis_runnable(p)
        assert not ok and "--out" in why, (ok, why)


@check("rescue: accepts a script that parses and takes --out")
def t_runnable():
    with tempfile.TemporaryDirectory() as d:
        p = Path(d)
        (p / "analysis.py").write_text("import argparse\nap=argparse.ArgumentParser()\nap.add_argument('--out')\n")
        ok, why = rescue.analysis_runnable(p)
        assert ok, why


@check("rescue: never offers a published or under-review brief as a candidate")
def t_protected():
    for st in ("accepted", "reviewing", "revising", "finalizing", "rejected"):
        assert st in rescue.PROTECTED_STATUS, f"{st} must be protected from an in-place re-run"
    slugs = {c["slug"] for c in rescue.candidates()}
    for t in common.load_backlog()["tasks"]:
        if t.get("status") in rescue.PROTECTED_STATUS:
            assert t["slug"] not in slugs, f"{t['slug']} is {t.get('status')} and must not be rescued"


@check("rescue: refuses to run when something is already working on the slug")
def t_alive_guard():
    # A real defect: the guard scanned only for cursor-agent, so an already-running rescue — which is a
    # bare `python briefs/<slug>/analysis.py` — was invisible and a sweep would start a second copy.
    import subprocess, time
    slug = "zz-guard-probe"
    d = REPO / "briefs" / slug
    d.mkdir(parents=True, exist_ok=True)
    (d / "analysis.py").write_text("import argparse,time\n"
                                   "ap=argparse.ArgumentParser(); ap.add_argument('--out'); ap.parse_args()\n"
                                   "time.sleep(30)\n")
    p = subprocess.Popen([str(REPO / ".venv/bin/python"), f"briefs/{slug}/analysis.py", "--out", f"briefs/{slug}"],
                         cwd=str(REPO), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        time.sleep(2.0)
        assert rescue.agent_alive_for(slug), "a live analysis.py for this slug must be detected"
        r = rescue.rescue(slug)
        assert not r["ok"] and "still running" in (r.get("error") or ""), r
    finally:
        p.kill(); p.wait()
        import shutil; shutil.rmtree(d, ignore_errors=True)
    # A shell command that merely mentions the slug is not a worker.
    assert not rescue.agent_alive_for(slug), "the guard must clear once the process is gone"


@check("rescue: a live agent run on the slug is seen through its delegate marker, not its argv")
def t_alive_guard_marker():
    # The agent's argv no longer carries the prompt, so nothing in a process scan names the slug while a
    # research run is live. The `orch delegate` in-flight marker does: its task is delegate:<role>:<slug>.
    import shutil, subprocess
    slug = "zz-guard-marker-probe"
    inflight, saved = Path(tempfile.mkdtemp(prefix="bio-inflight-")), common.INFLIGHT
    common.INFLIGHT = inflight
    dead = subprocess.Popen([sys.executable, "-c", "pass"])
    dead.wait()
    try:
        assert not rescue.agent_alive_for(slug), "no marker, no process: nothing is working on it"
        (inflight / f"delegate-{dead.pid}.json").write_text(json.dumps({"pid": dead.pid, "task": f"delegate:research:{slug}"}))
        assert not rescue.agent_alive_for(slug), "a marker whose delegate is gone is not a live run"
        (inflight / f"delegate-{os.getpid()}.json").write_text(json.dumps({"pid": os.getpid(), "task": f"delegate:research:x{slug}"}))
        assert not rescue.agent_alive_for(slug), "a different slug that merely ends the same way is not this one"
        (inflight / f"delegate-{os.getpid()}.json").write_text(json.dumps({"pid": os.getpid(), "task": f"delegate:revise:{slug}"}))
        assert rescue.agent_alive_for(slug), "a live delegate on this slug must block a rescue"
    finally:
        common.INFLIGHT = saved
        shutil.rmtree(inflight, ignore_errors=True)


# ---- headroom ---------------------------------------------------------------
@check("headroom: refuses a new worker when the box is already saturated")
def t_headroom_load():
    # Starting a worker onto a saturated box adds timeouts, not throughput: every running analysis gets
    # slower and they approach their wall clocks together. This guard was memory-only, and the box hit a
    # load average of 8.65 on four cores with six workers live.
    orig = common.LOAD_CEILING_PER_CPU
    try:
        common.LOAD_CEILING_PER_CPU = 0.0001      # any real load is above this
        assert not common.has_headroom(), "a saturated box must not take another worker"
        common.LOAD_CEILING_PER_CPU = 10_000.0
        # With the load ceiling out of the way the remaining conditions decide, and all of them are
        # real measurements of this machine — so assert only that the call works and returns a bool.
        assert isinstance(common.has_headroom(), bool)
    finally:
        common.LOAD_CEILING_PER_CPU = orig


@check("headroom: load_avg and n_cpus return usable numbers")
def t_load_helpers():
    assert common.load_avg() >= 0.0
    assert common.n_cpus() >= 1


# ---- replication: infra failure vs irreproducibility ------------------------
@check("replicate: a SIGKILL with no traceback is a machine failure, not a bad analysis")
def t_machine_killed():
    # replicate() used to record every non-zero exit as "analysis.py failed or produced no result.json",
    # which reads to the revising worker as a reproducibility defect. One worker's ESM-2 panel took the
    # box to zero available memory and 3 GB of swap; a replication started into that is killed, and the
    # brief would have been sent to hunt a bug that was not in its code.
    assert replicate.machine_killed(-9, "") == "SIGKILL"
    assert replicate.machine_killed(137, "some progress output\n") == "SIGKILL"
    assert replicate.machine_killed(-15, "") == "SIGTERM"
    assert replicate.machine_killed(143, "") == "SIGTERM"


@check("replicate: a real Python error is never excused as a machine failure")
def t_traceback_wins():
    # The dangerous direction of the same rule: if the script raised and something then killed it, the
    # code failure is the real one. Excusing it would let an irreproducible brief through the gate.
    tb = 'Traceback (most recent call last):\n  File "a.py", line 1\nValueError: no\n'
    assert replicate.machine_killed(-9, tb) is None
    assert replicate.machine_killed(137, tb) is None
    assert replicate.machine_killed(1, "") is None          # ordinary failure
    assert replicate.machine_killed(0, "") is None           # success


@check("replicate: waits for memory, and gives up rather than waiting forever")
def t_wait_for_memory():
    orig = replicate.mem_available_gb
    try:
        replicate.mem_available_gb = lambda: 0.1
        ok, seen = replicate.wait_for_memory(need_gb=8.0, max_wait_s=0, step_s=0)
        assert ok is False and seen == 0.1, (ok, seen)
        replicate.mem_available_gb = lambda: 6.0
        ok, seen = replicate.wait_for_memory(need_gb=1.5, max_wait_s=0, step_s=0)
        assert ok is True and seen == 6.0, (ok, seen)
        replicate.mem_available_gb = lambda: None     # unreadable /proc must not block the pipeline
        ok, seen = replicate.wait_for_memory(need_gb=1.5, max_wait_s=0, step_s=0)
        assert ok is True and seen is None, (ok, seen)
    finally:
        replicate.mem_available_gb = orig


@check("replicate: diff_results reports value, n, length and status disagreements")
def t_diff_results():
    same = {"key_findings": [{"value": 1.0, "n": 10}], "status": "completed"}
    assert replicate.diff_results(same, same) == []
    assert replicate.diff_results(same, {"key_findings": [], "status": "completed"}) == \
        ["key_findings length 1 vs 0"]
    d = replicate.diff_results(same, {"key_findings": [{"value": 2.0, "n": 10}], "status": "completed"})
    assert d == ["key_findings[0].value: 1.0 vs 2.0"], d
    d = replicate.diff_results(same, {"key_findings": [{"value": 1.0, "n": 9}], "status": "completed"})
    assert d == ["key_findings[0].n: 10 vs 9"], d
    d = replicate.diff_results(same, {"key_findings": [{"value": 1.0, "n": 10}], "status": "inconclusive"})
    assert d == ["status completed vs inconclusive"], d
    # float noise at the 1e-9 level is not a difference; a real change is
    near = {"key_findings": [{"value": 1.0 + 1e-12, "n": 10}], "status": "completed"}
    assert replicate.diff_results(same, near) == []


@check("replicate: the sandbox is seeded with the brief's inputs, so reading prereg.json is not a defect")
def t_seed_inputs():
    # `scaffold-promiscuity-confound` replicated as ok:false with "analysis.py failed or produced no
    # result.json" -- it died on FileNotFoundError for _replication/prereg.json. The sanctioned command
    # in AGENTS.md is `--out briefs/<slug>`, where prereg.json IS in the out dir, so 18 of 45 analyses
    # read it from there. That is a harness defect being recorded as a reproducibility defect, and a
    # brief that cannot replicate cannot be quoted in a paper.
    with tempfile.TemporaryDirectory() as td:
        d, out = Path(td) / "brief", Path(td) / "brief" / "_replication"
        (out / "figures").mkdir(parents=True)
        (d / "prereg.json").write_text('{"hypothesis": "x"}')
        (d / "task.md").write_text("do the thing")
        (d / "result.json").write_text('{"key_findings": [{"value": 1.0, "n": 10}]}')
        (d / "brief.md").write_text("# prose")
        seeded = replicate.seed_inputs(d, out)
        assert sorted(seeded) == ["prereg.json", "task.md"], seeded
        assert (out / "prereg.json").read_text() == '{"hypothesis": "x"}'
        # The guard that matters: seeding result.json would let a script that writes nothing be diffed
        # against the stored result and pass, which is the whole point of replication inverted.
        assert not (out / "result.json").exists(), "result.json must never be seeded"
        assert not (out / "brief.md").exists(), "only declared inputs are seeded"


@check("replicate: seeding is silent about inputs the brief does not have")
def t_seed_inputs_absent():
    with tempfile.TemporaryDirectory() as td:
        d, out = Path(td) / "brief", Path(td) / "brief" / "_replication"
        (out / "figures").mkdir(parents=True)
        assert replicate.seed_inputs(d, out) == []       # an exploratory brief has no prereg.json
        (d / "prereg.json").mkdir()                       # a directory where a file was expected
        assert replicate.seed_inputs(d, out) == []


# ---- warm -------------------------------------------------------------------
@check("warm: yields to live work above the load ceiling")
def t_quiet():
    # Both conditions have to be stubbed. An earlier version of this test only moved the load ceiling
    # and so failed whenever research workers happened to be running — a test that depends on what else
    # is on the box tells you nothing about the code.
    orig_load, orig_agents = warm.LOAD_CEILING, warm.MAX_AGENTS_FOR_WARM
    try:
        warm.LOAD_CEILING, warm.MAX_AGENTS_FOR_WARM = -1.0, 10_000
        assert not warm.quiet_enough(), "warming must stand down when the load average is high"
        assert warm.quiet_enough(force=True), "--force must override the ceiling"
        warm.LOAD_CEILING, warm.MAX_AGENTS_FOR_WARM = 10_000.0, -1
        assert not warm.quiet_enough(), "warming must stand down when workers are live"
        warm.LOAD_CEILING, warm.MAX_AGENTS_FOR_WARM = 10_000.0, 10_000
        assert warm.quiet_enough(), "warming must proceed when the box is idle"
    finally:
        warm.LOAD_CEILING, warm.MAX_AGENTS_FOR_WARM = orig_load, orig_agents


# ---- backlog concurrency ----------------------------------------------------
import concurrent.futures as cf
import contextlib


@contextlib.contextmanager
def _temp_backlog(tasks):
    """Point common at a throwaway backlog, so these tests never touch the live queue."""
    d = Path(tempfile.mkdtemp())
    (d / ".locks").mkdir(parents=True, exist_ok=True)
    saved = (common.BACKLOG, common.LOCKS, common.JOURNAL)
    common.BACKLOG, common.LOCKS, common.JOURNAL = d / "backlog.json", d / ".locks", d / "journal.jsonl"
    common.BACKLOG.write_text(json.dumps({"tasks": tasks}, indent=2))
    try:
        yield
    finally:
        common.BACKLOG, common.LOCKS, common.JOURNAL = saved


@check("backlog: concurrent set_task on different tasks loses no update")
def t_no_lost_update():
    # This is a regression guard for a measured defect, not a hypothetical. set_task used to read the
    # backlog outside the lock and write the whole document inside it, so two writers touching
    # different tasks both rebuilt the file from the same snapshot and the later write silently
    # discarded the earlier one's fields. On the code before the fix, 24 concurrent updates across 12
    # threads landed 13 and lost 11 — and a dropped `status` is exactly how a brief ends up stranded
    # in a transient state that no path retries.
    n = 24
    with _temp_backlog([{"slug": f"t{i}", "status": "pending"} for i in range(n)]):
        with cf.ThreadPoolExecutor(max_workers=12) as ex:
            list(ex.map(lambda i: common.set_task(f"t{i}", status="done", marker=i), range(n)))
        tasks = common.load_backlog()["tasks"]
        assert len(tasks) == n, f"task count changed: {len(tasks)}"
        lost = [t["slug"] for t in tasks if t.get("status") != "done"]
        assert not lost, f"{len(lost)} lost status updates: {lost}"
        missing = [t["slug"] for t in tasks if "marker" not in t]
        assert not missing, f"{len(missing)} lost field updates: {missing}"


@check("backlog: claim_task has exactly one winner and refuses the wrong status")
def t_claim_single_winner():
    # The claim is what makes it safe for the 5-minute sweep and the slow full cycle to read the same
    # backlog: whoever flips the status owns the brief. Without it both see `reviewing`, both set
    # `finalizing`, and the brief is verified, replicated and reviewed twice for one verdict.
    with _temp_backlog([{"slug": "x", "status": "reviewing", "score": 7}]):
        with cf.ThreadPoolExecutor(max_workers=12) as ex:
            wins = list(ex.map(lambda _: common.claim_task("x", ("reviewing", "revise"), "finalizing"), range(12)))
        assert sum(bool(w) for w in wins) == 1, f"{sum(bool(w) for w in wins)} winners, must be 1"
        t = common.get_task("x")
        assert t["status"] == "finalizing", t["status"]
        assert t["score"] == 7, "claim clobbered a field it was not given"
        assert common.claim_task("x", "reviewing", "finalizing") is False, \
            "claimed a task that is no longer in the expected status"
        assert common.claim_task("ghost", "reviewing", "finalizing") is False, \
            "claimed a task that does not exist"


@check("backlog: a newly created task carries updated_at, which the orphan reaper reads")
def t_new_task_timestamps():
    # reap_orphaned_statuses measures idleness from updated_at and falls back to created_at. A task
    # created without updated_at used to make that fallback the only path; set it at birth so the
    # reaper is reading the field it means to read.
    with _temp_backlog([]):
        common.set_task("fresh", status="pending")
        t = common.get_task("fresh")
        assert t.get("created_at") and t.get("updated_at"), t


@check("reap: a dead `running` task returns to review if its result is on disk, to pending if not")
def t_orphan_target_running():
    # ORPHAN_RETURN covered `revising` and `finalizing` -- the two statuses observed when the reaper was
    # written -- and not `running`. `plm-entropy-vs-population-variation` then sat at `running` for 7.5
    # hours: its agent hit a model quota, restarted, wrote a result.json that passes the verifier with 0
    # critical and 0 major, and was cut off mid tool-call. Nothing on any path retries `running`, so the
    # brief never reached replication or review, and because the paper layer quotes only briefs with both
    # gates green it silently blocked a manuscript.
    import cycle
    orig = cycle.BRIEFS
    try:
        with tempfile.TemporaryDirectory() as td:
            cycle.BRIEFS = Path(td)
            (cycle.BRIEFS / "finished").mkdir()
            (cycle.BRIEFS / "finished" / "result.json").write_text("{}")
            (cycle.BRIEFS / "started").mkdir()           # directory exists, no result written
            # A finished analysis must not be thrown away and re-bought from a second research agent.
            assert cycle.orphan_target("finished", "running") == "reviewing"
            # An empty directory must not be handed to two reviewers.
            assert cycle.orphan_target("started", "running") == "pending"
            assert cycle.orphan_target("never-dispatched", "running") == "pending"
            # The statuses the reaper already handled are unchanged, and a settled task is not reapable.
            assert cycle.orphan_target("finished", "revising") == "revise"
            assert cycle.orphan_target("finished", "finalizing") == "reviewing"
            for settled in ("accepted", "rejected", "pending", "revise", "reviewing", "parked", None):
                assert cycle.orphan_target("finished", settled) is None, settled
    finally:
        cycle.BRIEFS = orig


@check("reap: an analysis nobody is waiting for is orphaned; one under a supervisor never is")
def t_supervised():
    # The real case this was written for: a cursor-agent was SIGKILLed at its wall clock and the
    # analysis.py it had launched survived, because cursor-agent runs each tool command in its own
    # session and so the agent's process group did not contain it. The chain left behind was
    # analysis.py -> orphaned shell -> init, which is why orphanhood is decided by walking the parent
    # chain and not by testing for ppid 1.
    import subprocess as sp

    # `supervised` walks ancestors. This suite is sometimes launched by the engineering
    # worker, whose ancestors are cursor-agent and dispatch.py — both supervisors — so
    # every pid in this tree reads as supervised, including the "plain" interpreter the
    # assertions below need to be unsupervised. That is the function working. The
    # assertions are about a runner whose ancestors are ordinary shells, which is how
    # selftest runs under systemd. Skipping here is not a pass of the logic; the logic
    # is unreachable from inside a supervisor. The kill decision is covered by the
    # ps fixture in t_reap_orphaned_analyses, which does not need a live process tree.
    if common.supervised(os.getpid()):
        return

    # This interpreter is a child of the test runner's shell, which is not a supervisor.
    assert common.supervised(os.getpid()) is False, "a plain process must not read as supervised"
    # ppid 1 and a missing pid are both "nobody is waiting", not an exception.
    assert common.supervised(1) is False
    assert common.supervised(2 ** 30) is False
    # A run launched by replication is supervised by name. A live agent is not named at all: it is
    # recognised by its `orch delegate` parent's pid, from the in-flight marker (checked below).
    assert "replicate.py" in common.SUPERVISORS, "a run launched by replication must never be reaped"
    assert not any("agent" in m for m in common.SUPERVISORS), \
        "an agent is matched by its delegate's marker pid, never by a name a shell can also say"

    # A real child, with this test as its parent. Its chain reaches this process, which is not a
    # supervisor, so it reads as orphaned — and the age bound is then the only thing protecting it.
    #
    # Nothing here calls reap_orphaned_analyses() itself. An earlier version of this test did, with
    # max_age_min=0 and no stubs, and it SIGKILLed a live 2h30m analysis on the box the moment it ran.
    # The reaper did exactly what it was asked; the test had no business asking. A unit test asserts on
    # behaviour, never on the machine it happens to be running on — the reaper is exercised against a
    # fixed `ps` fixture in t_reap_orphaned_analyses, which is the only safe way to exercise a kill.
    p = sp.Popen([sys.executable, "-c", "import time; time.sleep(30)"])
    try:
        assert common.supervised(p.pid) is False, "a child of a non-supervisor reads as orphaned"
    finally:
        p.kill(); p.wait()

    # A shell whose command line merely MENTIONS a supervisor is not one. This is the dangerous
    # direction and it was a real bug: the shell running this very test named the agent binary in an
    # unrelated grep, and a genuinely orphaned analysis read as supervised and so became unreapable.
    # In production it is a worker's tool-call shell naming replicate.py or the delegate script.
    # No `exec`, and a trailing `true`: bash implicitly execs the LAST command of a -c script, which
    # would replace the shell and leave no shell ancestor to test against.
    #
    # The same shell then becomes a live delegate the only way one can: an in-flight marker carrying
    # its pid. `orch delegate` is a bash script that starts the agent as its own child, so that marker,
    # not anything in argv, is what makes an analysis under a live agent supervised.
    import shutil, tempfile
    sh = sp.Popen(["bash", "-c", 'echo orch/lib/delegate.sh replicate.py cycle.py >/dev/null; '
                                 '"$0" -c "import time; time.sleep(30)"; true', sys.executable])
    inflight, saved_inflight = Path(tempfile.mkdtemp(prefix="bio-inflight-")), common.INFLIGHT
    common.INFLIGHT = inflight
    try:
        kid = None
        for _ in range(100):
            kids = [int(x) for x in os.listdir("/proc")
                    if x.isdigit() and common._ppid(int(x)) == sh.pid]
            if kids:
                kid = kids[0]
                break
            time.sleep(0.05)
        assert kid is not None, "could not observe the shell's child"
        assert "delegate.sh" in common._cmdline(sh.pid), "fixture did not put the name in the shell argv"
        assert common._comm(sh.pid) in common.SHELLS, f"fixture parent is not a shell: {common._comm(sh.pid)}"
        assert common.supervised(kid) is False, \
            "a shell that merely names a supervisor must not count as one"
        (inflight / f"delegate-{sh.pid}.json").write_text(json.dumps(
            {"pid": sh.pid, "task": "delegate:research:zz", "dir": str(REPO)}))
        assert common.supervised(kid) is True, "an analysis under a live delegate is supervised"
    finally:
        common.INFLIGHT = saved_inflight
        shutil.rmtree(inflight, ignore_errors=True)
        if kid:
            try:
                os.kill(kid, 9)
            except ProcessLookupError:
                pass
        sh.kill(); sh.wait()


@check("reap: the orphaned-analysis reaper never kills an agent or a young process")
def t_reap_orphaned_analyses():
    # Every live worker's own prompt text contains `briefs/<slug>/analysis.py`, so the path pattern
    # alone matches agents too. Killing an agent is reap_stale_agents' job, at a much longer threshold.
    import subprocess as sp
    orig = sp.check_output
    rows = ("  PID ETIMES COMMAND\n"
            " 4001 9000 /home/build/bio/.venv/bin/python briefs/a-slug/analysis.py --out briefs/a-slug\n"
            " 4002 9000 /home/build/.local/bin/cursor-agent -p --workspace /home/build/bio "
            "-f Your task is briefs/b-slug/analysis.py run it\n"
            " 4003 60 /home/build/bio/.venv/bin/python briefs/c-slug/analysis.py --out x\n"
            " 4004 9000 /bin/bash -c echo briefs/d-slug/analysis.py\n")
    seen = []
    try:
        sp.check_output = lambda *a, **k: rows
        common.subprocess.check_output = lambda *a, **k: rows
        orig_kill, orig_sup, orig_journal = os.kill, common.supervised, common.journal
        try:
            os.kill = lambda pid, sig: seen.append(pid)
            common.supervised = lambda pid, **kw: False       # nothing is supervised in this fixture
            common.journal = lambda **ev: None
            killed = common.reap_orphaned_analyses(max_age_min=60)
        finally:
            os.kill, common.supervised, common.journal = orig_kill, orig_sup, orig_journal
    finally:
        sp.check_output = orig
        common.subprocess.check_output = orig
    slugs = {k["slug"] for k in killed}
    assert slugs == {"a-slug"}, f"killed {slugs}, expected only the orphaned analysis.py"
    assert seen == [4001], f"signalled {seen}"
    assert killed[0]["age_min"] == 150.0, killed[0]
    # 4002 is an agent, 4003 is inside the age bound, 4004 is a shell that merely names the path.


@check("warm: trials_latam uses query_cond and a failed call is not a success")
def t_trials_query_keys():
    # `condition=` is not a ClinicalTrials.gov parameter. The job used to pass it,
    # catch the HTTP 400, and return normally, so the sweep recorded ok true for a
    # job that had counted nothing. This stub never touches the network.
    import bio.trials as trials_mod
    seen = []

    class Fake:
        def count(self, **q):
            seen.append(("count", dict(q)))
            if "condition" in q or "query_cond" not in q:
                raise TypeError(f"bad count keys {sorted(q)}")
            return 4

        def by_country(self, countries=None, **q):
            seen.append(("by_country", dict(q), len(countries or [])))
            if "condition" in q or "query_cond" not in q:
                raise TypeError(f"bad by_country keys {sorted(q)}")
            return {"Brazil": 1, "Mexico": 2}

    class Down:
        def count(self, **q):
            if "condition" in q:
                raise TypeError("condition is not a parameter")
            raise RuntimeError("HTTP 400")

        def by_country(self, countries=None, **q):
            raise AssertionError("by_country should not be reached after count fails")

    orig_trials, orig_quiet = trials_mod.Trials, warm.quiet_enough
    warm.quiet_enough = lambda force=False: True
    try:
        trials_mod.Trials = Fake
        out = warm.job_trials_latam()
        assert out["Chagas Disease"] == {"total": 4, "latam": 3}, out["Chagas Disease"]
        assert seen and all("condition" not in kw for kind, kw, *rest in seen), seen
        assert all(kw.get("query_cond") for kind, kw, *rest in seen), seen
        assert any(kind == "by_country" and rest[0] >= 20 for kind, kw, *rest in seen), seen
        trials_mod.Trials = Down
        try:
            warm.job_trials_latam()
            raised = False
        except RuntimeError as e:
            raised = "trials_latam failed" in str(e)
        assert raised, "a failing trials job must raise so the sweep can journal ok false"
    finally:
        trials_mod.Trials, warm.quiet_enough = orig_trials, orig_quiet


@check("warm: a job that raises is journalled ok false")
def t_warm_job_failure():
    # The sweep used to treat a returned error string as success. ok false has to be
    # the journal line, not only a field buried in the result, and this must not
    # write the live warm state or the live journal.
    d = Path(tempfile.mkdtemp())
    (d / "locks").mkdir()
    saved = (common.JOURNAL, common.LOCKS, warm.STATE, warm.JOBS)
    common.JOURNAL = d / "journal.jsonl"
    common.LOCKS = d / "locks"
    warm.STATE = d / "warm.json"

    def boom():
        raise RuntimeError("registry down")

    warm.JOBS = {"trials_latam": boom}
    orig_nice = os.nice
    os.nice = lambda n: 0
    try:
        out = warm.sweep(jobs=["trials_latam"], force=True)
    finally:
        common.JOURNAL, common.LOCKS, warm.STATE, warm.JOBS = saved
        os.nice = orig_nice
    assert out["trials_latam"]["ok"] is False, out
    ev = [json.loads(line) for line in (d / "journal.jsonl").read_text().splitlines()]
    ends = [e for e in ev if e.get("event") == "warm_end" and e.get("task") == "trials_latam"]
    assert ends and ends[-1]["ok"] is False, ev


@check("warm: every registered job is callable and the panels are non-empty")
def t_jobs():
    assert warm.JOBS, "no warm jobs registered"
    for name, fn in warm.JOBS.items():
        assert callable(fn), f"{name} is not callable"
    assert warm.PARASITES and all(v.startswith("UP") for v in warm.PARASITES.values()), \
        "parasite panel must map to UniProt proteome ids"
    assert len(warm.PHARMACOGENES) >= 10


def main():
    passed, failed = 0, []
    for name, fn in _checks:
        try:
            fn()
            print(f"  ok    {name}")
            passed += 1
        except Exception as e:
            print(f"  FAIL  {name}\n          {type(e).__name__}: {e}")
            failed.append(name)
    print(f"\n{passed}/{len(_checks)} passed")
    if failed:
        print("failed: " + "; ".join(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
