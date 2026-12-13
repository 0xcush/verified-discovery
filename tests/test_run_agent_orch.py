#!/usr/bin/env python3
"""run_agent launches every agent through `orch delegate`, never by starting the agent binary itself.

The direct path put the whole prompt in argv, which is what any `pkill -f <pattern>` on the box matches
(one such pattern killed five workers on 2026-10-21), kept no usage-ledger row and left the router blind
to bio's runs. These tests put a fake `orch` first on PATH and read what it was called with; no model is
called and nothing touches runs/journal.jsonl or runs/quota.json.

Run: .venv/bin/python tests/test_run_agent_orch.py   (or under pytest)
"""
import json, os, shutil, stat, subprocess, sys, tempfile, time
from contextlib import contextmanager
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))

import common

KEYS = {"ok", "result_text", "usage", "duration_ms", "session_id", "exit", "log", "timed_out", "model", "quota"}
PROMPT = "Your task is briefs/zz-orch-probe/analysis.py UNIQUE-PROMPT-MARKER-7f3a\nsecond line"

# The fake `orch`. Its behaviour per model comes from FAKE_ORCH_PLAN, and every call is appended to
# FAKE_ORCH_CALLS with its argv, the prompt it read from -f, that file's mode, and bio's run tag.
FAKE = r'''#!PYTHON
import json, os, stat, sys
args = sys.argv[1:]
opt = lambda k: args[args.index(k) + 1] if k in args else None
model, pf, out = opt("-m"), opt("-f"), opt("--out")
plan = json.loads(open(os.environ["FAKE_ORCH_PLAN"]).read()).get(model, {})
rec = {"argv": sys.argv, "prompt": open(pf).read() if pf else None,
       "mode": oct(stat.S_IMODE(os.stat(pf).st_mode)) if pf else None,
       "tag": os.environ.get("BIO_RUN_AGENT"), "cursor_key": "CURSOR_API_KEY" in os.environ}
with open(os.environ["FAKE_ORCH_CALLS"], "a") as fh:
    fh.write(json.dumps(rec) + "\n")
kept = os.path.join(os.environ["FAKE_ORCH_DIR"], model.replace(":", "_") + ".out")
with open(kept, "w") as fh:
    fh.write(plan.get("raw", ""))
if out is not None and "answer" in plan:
    with open(out, "w") as fh:
        fh.write(plan["answer"] + "\n")
sys.stderr.write(plan.get("stderr", "").replace("{KEPT}", kept))
sys.exit(plan.get("exit", 0))
'''


def _result(text, session, is_error=False):
    return json.dumps({"type": "result", "subtype": "error" if is_error else "success", "is_error": is_error,
                       "result": text, "session_id": session,
                       "usage": {"inputTokens": 120, "outputTokens": 34}})


def _ok_stderr(model, session):
    return (f"orch delegate: ok tier=build model={model} label=x 3s in=120 out=34 "
            f"session={session} log={{KEPT}}\n")


@contextmanager
def fake_orch(plan, chain=("m-first", "m-second")):
    tmp = Path(tempfile.mkdtemp(prefix="bio-fake-orch-"))
    logs = REPO / "runs" / "logs" / f"_test_run_agent_orch_{os.getpid()}"
    logs.mkdir(parents=True, exist_ok=True)
    bindir = tmp / "bin"
    bindir.mkdir()
    exe = bindir / "orch"
    exe.write_text(FAKE.replace("#!PYTHON", "#!" + sys.executable))
    exe.chmod(0o755)
    (tmp / "plan.json").write_text(json.dumps(plan))
    (tmp / "journal.jsonl").write_text("")
    saved_env = {k: os.environ.get(k) for k in
                 ("PATH", "BIO_ORCH", "FAKE_ORCH_PLAN", "FAKE_ORCH_CALLS", "FAKE_ORCH_DIR", "CURSOR_API_KEY")}
    saved = (common.JOURNAL, common.LOGS, common.LOCKS, common.QUOTA_STATE, common.ROUTING_STATE,
             dict(common.MODEL_CHAINS))
    os.environ.pop("BIO_ORCH", None)
    os.environ.update(PATH=f"{bindir}:{os.environ.get('PATH', '')}", FAKE_ORCH_PLAN=str(tmp / "plan.json"),
                      FAKE_ORCH_CALLS=str(tmp / "calls.jsonl"), FAKE_ORCH_DIR=str(tmp),
                      CURSOR_API_KEY="not-a-real-key")
    common.JOURNAL, common.LOGS, common.LOCKS = tmp / "journal.jsonl", logs, tmp
    common.QUOTA_STATE, common.ROUTING_STATE = tmp / "quota.json", tmp / "no-routing.json"
    common.MODEL_CHAINS["zztest"] = list(chain)

    def calls():
        f = tmp / "calls.jsonl"
        return [json.loads(l) for l in f.read_text().splitlines()] if f.exists() else []

    def journal():
        return [json.loads(l) for l in (tmp / "journal.jsonl").read_text().splitlines() if l.strip()]

    def quota():
        return json.loads((tmp / "quota.json").read_text()) if (tmp / "quota.json").exists() else {}

    try:
        yield calls, journal, quota
    finally:
        (common.JOURNAL, common.LOGS, common.LOCKS, common.QUOTA_STATE, common.ROUTING_STATE, chains) = saved
        common.MODEL_CHAINS.clear()
        common.MODEL_CHAINS.update(chains)
        for k, v in saved_env.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        shutil.rmtree(tmp, ignore_errors=True)
        shutil.rmtree(logs, ignore_errors=True)


def _run(**kw):
    kw.setdefault("role", "zztest")
    kw.setdefault("task", "zz-orch-probe")
    kw.setdefault("timeout_min", 2)
    return common.run_agent(PROMPT, **kw)


def _opt(argv, k):
    return argv[argv.index(k) + 1] if k in argv else None


def test_no_direct_agent_binary():
    src = (REPO / "orchestrator" / "common.py").read_text()
    assert "cursor-agent" not in src, "orchestrator/common.py still names the agent binary"


def test_prompt_never_in_argv():
    plan = {"m-first": {"raw": _result("done", "sess-1") + "\n", "answer": "done",
                        "stderr": _ok_stderr("m-first", "sess-1")}}
    with fake_orch(plan) as (calls, _, _q):
        r = _run()
        c = calls()
    assert len(c) == 1, c
    argv = c[0]["argv"]
    joined = "\0".join(argv)
    assert "UNIQUE-PROMPT-MARKER" not in joined and "second line" not in joined, argv
    assert c[0]["prompt"] == PROMPT, "the prompt must reach orch through the -f file, intact"
    assert c[0]["mode"] == "0o600", f"prompt file mode {c[0]['mode']}"
    assert not Path(_opt(argv, "-f")).exists(), "the prompt file must be removed after the run"
    assert not Path(_opt(argv, "--out")).exists(), "the answer file must be removed after the run"
    assert c[0]["tag"] == "zztest:zz-orch-probe", "the delegate must carry bio's run tag (the reaper keys on it)"
    assert c[0]["cursor_key"] is False, "CURSOR_API_KEY is dropped from the delegate's environment"
    assert r["ok"] is True, r


def test_delegate_arguments_and_tier():
    plan = {"m-first": {"raw": _result("done", "s") + "\n", "answer": "done", "stderr": _ok_stderr("m-first", "s")}}
    with fake_orch(plan) as (calls, _, _q):
        _run(timeout_min=7)                          # edits: build
        _run(mode="ask", timeout_min=3, cwd=REPO / "briefs")   # read-only: scout
        c = calls()
    build, scout = c[0]["argv"], c[1]["argv"]
    assert build[1] == "delegate", build
    assert _opt(build, "-t") == "build" and _opt(scout, "-t") == "scout", (build, scout)
    assert _opt(build, "-m") == "m-first"
    assert _opt(build, "-l") == "zztest:zz-orch-probe"
    assert _opt(build, "-d") == str(REPO) and _opt(scout, "-d") == str(REPO / "briefs")
    assert _opt(build, "--timeout") == "420" and _opt(scout, "--timeout") == "180"
    assert _opt(build, "--out") and _opt(build, "-f")
    assert "--raw" in build, "callers parse the reply themselves; orch must not pick a JSON object out of it"
    assert "--mode" not in build and "--workspace" not in build, build


def test_editing_role_builds_in_the_repo():
    # The research loop's own call shape: an editing role, no mode, no cwd. It must be a build-tier
    # delegate run in the repo itself, which is on main; orch.toml's delegate_on_base lets that through.
    first = common.MODEL_CHAINS["research"][0]
    plan = {first: {"raw": _result("done", "s") + "\n", "answer": "done", "stderr": _ok_stderr(first, "s")}}
    with fake_orch(plan) as (calls, _, _q):
        r = common.run_agent(PROMPT, role="research", task="zz-orch-probe", timeout_min=5)
        c = calls()
    assert len(c) == 1 and r["ok"] is True and r["model"] == first, (c, r)
    argv = c[0]["argv"]
    assert _opt(argv, "-t") == "build" and _opt(argv, "-d") == str(common.REPO), argv
    assert _opt(argv, "-l") == "research:zz-orch-probe" and _opt(argv, "-m") == first, argv


def test_dict_shape_session_usage_and_log():
    plan = {"m-first": {"raw": '{"type":"system","session_id":"from-raw"}\n' + _result("raw text", "from-raw") + "\n",
                        "answer": "the answer", "stderr": "orch delegate: auto -> cc:sonnet@b (headroom)\n"
                        + _ok_stderr("cc:sonnet@b", "sess-from-stderr")}}
    with fake_orch(plan) as (_, journal, _q):
        r = _run()
        log = REPO / r["log"]
        log_text = log.read_text() if log.exists() else ""
        ev = journal()
    assert set(r) == KEYS, sorted(r)
    assert r["ok"] is True and r["exit"] == 0 and r["quota"] is False and r["timed_out"] is False
    assert r["model"] == "m-first", "model is the chain entry that ran"
    assert r["session_id"] == "sess-from-stderr", r["session_id"]
    assert r["result_text"] == "the answer", r["result_text"]
    assert r["usage"] == {"inputTokens": 120, "outputTokens": 34}, r["usage"]
    assert isinstance(r["duration_ms"], int)
    assert r["log"].startswith("runs/logs/") and '"type": "result"' in log_text and "session=sess-from-stderr" in log_text
    ends = [e for e in ev if e.get("event") == "end"]
    assert ends and ends[-1]["routed"] == "cc:sonnet@b" and ends[-1]["session_id"] == "sess-from-stderr", ends


def test_chain_fallback_on_quota_exit():
    plan = {"m-first": {"exit": 1, "raw": _result("You've hit your usage limit", "q1", is_error=True) + "\n",
                        "stderr": "orch delegate: FAILED tier=build model=m-first session=q1 log={KEPT}\n"},
            "m-second": {"raw": _result("done", "s2") + "\n", "answer": "done", "stderr": _ok_stderr("m-second", "s2")}}
    with fake_orch(plan) as (calls, journal, quota):
        r = _run()
        c, ev, q = calls(), journal(), quota()
    assert [_opt(x["argv"], "-m") for x in c] == ["m-first", "m-second"], c
    assert r["ok"] is True and r["model"] == "m-second" and r["session_id"] == "s2", r
    assert set(r) == KEYS, sorted(r)
    assert "m-first" in q, "an exhausted model is recorded in quota.json"
    assert any(e.get("event") == "quota" and e.get("model") == "m-first" for e in ev), ev
    # The instant probe's start entry is dropped; only the real run's start and end remain.
    starts = [e for e in ev if e.get("event") == "start"]
    assert [e["model"] for e in starts] == ["m-second"], starts


def test_refused_out_of_usage_falls_through_without_quota_mark():
    plan = {"m-first": {"exit": 2, "stderr": "orch delegate: Cursor of m-first is marked out of usage (orch route)\n"},
            "m-second": {"raw": _result("done", "s2") + "\n", "answer": "done", "stderr": _ok_stderr("m-second", "s2")}}
    with fake_orch(plan) as (calls, _, quota):
        r = _run()
        c, q = calls(), quota()
    assert [_opt(x["argv"], "-m") for x in c] == ["m-first", "m-second"], c
    assert r["model"] == "m-second" and r["ok"] is True and "refused" not in r
    assert "m-first" not in q, "orch's own marker is authoritative; bio must not pin it out for six hours"


def test_other_refusal_stops_the_chain():
    msg = "orch delegate: refusing a build-tier delegate on 'main' — claim a lane first\n"
    plan = {"m-first": {"exit": 2, "stderr": msg}, "m-second": {"answer": "never"}}
    with fake_orch(plan) as (calls, journal, quota):
        r = _run()
        c, ev, q = calls(), journal(), quota()
    assert len(c) == 1, "a refusal that is the same for every model must not walk the chain"
    assert set(r) == KEYS and r["ok"] is False and r["quota"] is False and r["exit"] == 2, r
    assert not q
    assert any(e.get("event") == "end" and "refusing" in (e.get("error") or "") for e in ev), ev


def test_all_models_out_of_quota():
    plan = {m: {"exit": 2, "stderr": f"orch delegate: Cursor of {m} is marked out of usage (orch route)\n"}
            for m in ("m-first", "m-second")}
    with fake_orch(plan) as (calls, _, _q):
        r = _run()
    assert r["quota"] is True and r["log"] == "" and r["ok"] is False, r
    assert set(r) - {"quota_note"} == KEYS, sorted(r)


def test_timeout():
    plan = {"m-first": {"exit": 124, "raw": '{"type":"assistant","session_id":"t1"}\n', "answer": "partial",
                        "stderr": "orch delegate: timed out after 120s (tier=build model=m-first label=x; output in {KEPT})\n"
                                  "orch delegate: session=t1 transcript=not found\n"}}
    with fake_orch(plan) as (calls, _, quota):
        r = _run()
        c, q = calls(), quota()
    assert len(c) == 1 and not q, "a timeout is not quota and does not fall through"
    assert r["timed_out"] is True and r["ok"] is False and r["exit"] == -9 and r["session_id"] == "t1", r


@contextmanager
def _inflight():
    tmp = Path(tempfile.mkdtemp(prefix="bio-inflight-"))
    saved = common.INFLIGHT
    common.INFLIGHT = tmp
    try:
        yield tmp
    finally:
        common.INFLIGHT = saved
        shutil.rmtree(tmp, ignore_errors=True)


def _marker(d, pid, where, started="2026-10-24T00:00:00Z"):
    (d / f"delegate-{pid}.json").write_text(json.dumps({"pid": pid, "dir": where, "task": "delegate:x",
                                                       "started": started, "since": started}))


def test_running_agents_from_markers():
    dead = subprocess.Popen([sys.executable, "-c", "pass"])
    dead.wait()
    with _inflight() as d:
        _marker(d, os.getpid(), str(REPO))
        _marker(d, dead.pid, str(REPO))
        _marker(d, os.getppid(), "/somewhere/else")
        assert common.running_agents() == 1


def test_reaper_kills_only_tagged_stale_runs():
    env = {**os.environ, "BIO_RUN_AGENT": "zztest:x"}
    tagged = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"], env=env)
    plain = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    young = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"], env=env)
    saved = common.journal
    common.journal = lambda **ev: None
    try:
        with _inflight() as d:
            _marker(d, tagged.pid, str(REPO), "2020-01-01T00:00:00Z")
            _marker(d, plain.pid, str(REPO), "2020-01-01T00:00:00Z")
            _marker(d, young.pid, str(REPO), time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
            killed = common.reap_stale_agents(max_age_min=180)
        assert killed == [tagged.pid], killed
        assert tagged.wait(10) is not None
        assert plain.poll() is None and young.poll() is None
    finally:
        common.journal = saved
        for p in (tagged, plain, young):
            p.kill()
            p.wait()


def test_supervised_by_a_live_delegate():
    # A shell parent is a supervisor only when it is a live delegate, by pid, never by what its argv says.
    sh = subprocess.Popen(["bash", "-c", '"$0" -c "import time; time.sleep(30)"; true', sys.executable])
    try:
        kid = None
        for _ in range(100):
            kids = [int(x) for x in os.listdir("/proc") if x.isdigit() and common._ppid(int(x)) == sh.pid]
            if kids:
                kid = kids[0]
                break
            time.sleep(0.05)
        assert kid is not None
        with _inflight() as d:
            if common.supervised(kid):
                return              # this suite itself runs under a supervisor; see test_infra.t_supervised
            _marker(d, sh.pid, str(REPO))
            assert common.supervised(kid) is True
    finally:
        sh.kill()
        sh.wait()


if __name__ == "__main__":
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    passed, failed = [], []
    for name, fn in tests:
        try:
            fn()
            passed.append(name)
            print(f"  ok   {name}")
        except Exception as e:
            failed.append(name)
            print(f"  FAIL {name}  — {type(e).__name__}: {e}")
    print(f"\n{len(passed)} passed, {len(failed)} failed")
    sys.exit(1 if failed else 0)
