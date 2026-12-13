"""Shared bits for the orchestrator: paths, journal, backlog, the agent runner (via `orch delegate`)."""
import fcntl, json, os, re, shutil, signal, subprocess, tempfile, time
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
BACKLOG = REPO / "queue" / "backlog.json"
BRIEFS = REPO / "briefs"
RUNS = REPO / "runs"
JOURNAL = RUNS / "journal.jsonl"
LOGS = RUNS / "logs"
LOCKS = RUNS / ".locks"
for d in (RUNS, LOGS, LOCKS, BRIEFS):
    d.mkdir(parents=True, exist_ok=True)

# Preference-ordered model chains per role. The first model with quota wins; a "usage limit" error moves
# to the next one (journaled as event=quota, not as a failure). Override with BIO_<ROLE>_MODELS="a,b,c".
MODEL_CHAINS = {
    # Order is preference, not availability: _available() skips a model recorded as out of quota in
    # runs/quota.json, so the strongest model stays first and is used again the moment quota returns.
    "research": os.environ.get("BIO_RESEARCH_MODELS",
                               "claude-opus-5-thinking-high,gpt-5.6-sol-high,grok-4.7-xhigh,composer-2.5,auto").split(","),
    "review": os.environ.get("BIO_REVIEW_MODELS",
                             "gpt-5.3-codex-high,claude-sonnet-5-thinking-high,grok-4.7-xhigh,composer-2.5,auto").split(","),
    "revise": os.environ.get("BIO_REVISE_MODELS",
                             "claude-opus-5-thinking-high,gpt-5.6-sol-high,grok-4.7-xhigh,composer-2.5,auto").split(","),
    "plan": os.environ.get("BIO_PLAN_MODELS",
                           "claude-sonnet-5-thinking-high,grok-4.7-xhigh,composer-2.5,auto").split(","),
}
DEFAULT_MODELS = {k: v[0] for k, v in MODEL_CHAINS.items()}
# Cursor's own wording, plus the Claude CLI's ("You've hit your session limit") and orch's, since `auto` can
# route a run to either backend.
QUOTA_RE = re.compile(r"hit your (?:\w+ )?limit|usage limit|out of usage|credit balance is too low|ActionRequiredError", re.I)
QUOTA_STATE = RUNS / "quota.json"
QUOTA_COOLDOWN_S = 6 * 3600     # Cursor quota resets monthly, so re-probing hourly just burns runs


def _quota_load():
    try:
        return json.loads(QUOTA_STATE.read_text())
    except Exception:
        return {}


def _quota_mark(model, note=""):
    """Record a model as out of quota, on disk so every dispatcher and cycle sees it.

    In-process state was not enough: each new dispatcher re-probed every exhausted model and lost
    minutes of wall clock to it before falling through, once per run.
    """
    with flock("quota", block=True):
        st = _quota_load()
        st[model] = {"seen_at": time.time(), "iso": now(), "note": note[:200]}
        QUOTA_STATE.write_text(json.dumps(st, indent=2, ensure_ascii=False) + "\n")


ROUTING_STATE = RUNS / "routing.json"


def chain_for(role):
    """The role's model chain, reordered by measured outcomes when there is evidence to reorder it.

    `MODEL_CHAINS` is a hand-written preference. `runs/routing.json`, built by routing.py, is the measured
    one: mean review score per research model, discounted by how often that model's runs time out or get
    blocked by the verifier. Where measurement exists it wins; the configured chain stays the safety net.

    Two deliberate properties:
    * A model is never *introduced* here. Only the configured chain's members are reordered, so a typo or
      a stale routing file can never route work to a model this repo was not set up to use.
    * Untried models are ranked FIRST by routing.py, so the system keeps measuring rather than locking
      itself to whatever happened to win early. Quota availability is applied separately, in run_agent.
    """
    configured = MODEL_CHAINS.get(role, MODEL_CHAINS["research"])
    try:
        ranked = json.loads(ROUTING_STATE.read_text())["roles"][role]["ranked"]
    except Exception:
        return list(configured)
    allowed = set(configured)
    out = [m for m in ranked if m in allowed]
    out += [m for m in configured if m not in out]      # anything routing did not mention keeps its place
    return out


def _available(model):
    rec = _quota_load().get(model)
    if not rec:
        return True
    return time.time() - float(rec.get("seen_at", 0)) > QUOTA_COOLDOWN_S


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def journal(**ev):
    ev = {"ts": now(), **ev}
    with open(JOURNAL, "a") as f:
        f.write(json.dumps(ev) + "\n")
    return ev


def read_journal():
    if not JOURNAL.exists():
        return []
    return [json.loads(l) for l in JOURNAL.read_text().splitlines() if l.strip()]


@contextmanager
def flock(name, block=False):
    f = open(LOCKS / f"{name}.lock", "a+")
    try:
        fcntl.flock(f, fcntl.LOCK_EX | (0 if block else fcntl.LOCK_NB))
    except BlockingIOError:
        f.close()
        yield False
        return
    f.seek(0); f.truncate(); f.write(f"pid={os.getpid()} since={now()}\n"); f.flush()
    try:
        yield True
    finally:
        f.close()


# ---- backlog ---------------------------------------------------------------
def load_backlog():
    return json.loads(BACKLOG.read_text()) if BACKLOG.exists() else {"tasks": []}


def _write_backlog(b):
    tmp = BACKLOG.with_suffix(".tmp")
    tmp.write_text(json.dumps(b, indent=2, ensure_ascii=False) + "\n")
    tmp.replace(BACKLOG)


def save_backlog(b):
    """Replace the whole document. Only for a caller that built `b` from a fresh read under no
    contention (plan.py adding tasks). Anything that changes one task must use `update_backlog`."""
    with flock("backlog", block=True):
        _write_backlog(b)


def update_backlog(mutate):
    """Read, mutate and write the backlog inside ONE lock, returning whatever `mutate` returns.

    `set_task` used to read outside the lock and write inside it. Two writers touching different
    tasks therefore both rebuilt the entire document from the same snapshot, and the later write
    silently discarded the earlier one's field — a lost update with no error anywhere. This is not
    hypothetical: a cycle finalizes two briefs concurrently while dispatching four research workers,
    and every one of them calls `set_task`. Measured on this code before the fix, 24 concurrent
    updates across 12 threads landed 13 and lost 11. A dropped `status` is exactly how a brief ends
    up stranded in a transient state that no path retries, so the orphan reaper in cycle.py was
    cleaning up after this race, not after a killed process.
    """
    with flock("backlog", block=True):
        b = json.loads(BACKLOG.read_text()) if BACKLOG.exists() else {"tasks": []}
        out = mutate(b)
        _write_backlog(b)
    return out


def set_task(slug, **fields):
    def mutate(b):
        for t in b["tasks"]:
            if t["slug"] == slug:
                t.update(fields)
                t["updated_at"] = now()
                return
        b["tasks"].append({"slug": slug, "created_at": now(), "updated_at": now(), **fields})
    return update_backlog(mutate)


def claim_task(slug, expect, status, **fields):
    """Atomically move a task out of `expect` into `status`. True if this caller won the claim.

    The status transition IS the claim, so exactly one writer can take a brief even when two
    processes sweep the same backlog. Without this, a fast sweep and a long cycle both read
    `reviewing`, both set `finalizing`, and the brief is verified, replicated and reviewed twice —
    spending two reviewers' worth of model quota to reach the same verdict.
    """
    want = set(expect) if isinstance(expect, (list, tuple, set)) else {expect}

    def mutate(b):
        for t in b["tasks"]:
            if t["slug"] == slug:
                if t.get("status") not in want:
                    return False
                t.update(fields)
                t["status"] = status
                t["updated_at"] = now()
                return True
        return False
    return update_backlog(mutate)


def get_task(slug):
    for t in load_backlog()["tasks"]:
        if t["slug"] == slug:
            return t
    return None


# ---- resources -------------------------------------------------------------
def mem_available_gb():
    try:
        kb = int(re.search(r"MemAvailable:\s+(\d+)", Path("/proc/meminfo").read_text()).group(1))
        return kb / 1024 ** 2
    except Exception:
        return None


# Six was set from a single quiet-moment reading — load 0.64 with four workers live, which suggested the
# box was purely model-bound. Running six for an hour contradicted it: load reached 9.6 on four cores and
# available memory fell to 1.29 GB, because workers are model-bound only until their analyses start
# computing, and then they all compute at once. Five, with the load and memory guards below, is what this
# machine actually sustains.
MAX_CONCURRENT_AGENTS = int(os.environ.get("BIO_MAX_AGENTS", "5"))
# An agent worker plus a mid-size analysis is comfortably over a gigabyte, so a 1.2 GB floor let the
# box get within one allocation of the OOM killer. 1.8 leaves room for the analysis a worker is about to start.
MIN_FREE_GB = float(os.environ.get("BIO_MIN_FREE_GB", "1.8"))


# `orch delegate` leaves one in-flight marker per live run (the router counts them); that, not a process
# scan, is how a run is found now. The agent's argv no longer carries the workspace or the prompt, so the
# old `pgrep` over it would match nothing.
INFLIGHT = Path(os.environ.get("ORCH_INFLIGHT_DIR") or Path.home() / ".claude" / "orch-workers")
RUN_TAG = "BIO_RUN_AGENT"       # set in the env of every delegate run_agent starts: what the reaper may kill


def _alive(pid):
    try:
        os.kill(pid, 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True


def _in_repo(d):
    return bool(d) and (d == str(REPO) or d.startswith(str(REPO) + "/"))


def live_agents():
    """Live `orch delegate` runs: their marker dicts, from the router's in-flight directory."""
    out = []
    for f in sorted(INFLIGHT.glob("delegate-*.json")):
        try:
            m = json.loads(f.read_text())
            pid = int(m["pid"])
        except Exception:
            continue
        if _alive(pid):
            out.append(m)
    return out


def running_agents():
    """How many headless workers are alive in this repo right now, across all dispatchers and timers."""
    return sum(1 for m in live_agents() if _in_repo(m.get("dir")))


def _environ(pid):
    try:
        return Path(f"/proc/{pid}/environ").read_bytes().split(b"\0")
    except Exception:
        return []


def _started_epoch(m):
    try:
        return datetime.strptime(m.get("started") or m.get("since"), "%Y-%m-%dT%H:%M:%SZ") \
            .replace(tzinfo=timezone.utc).timestamp()
    except Exception:
        return None


def reap_stale_agents(max_age_min=180):
    """Stop repo workers that have outlived any plausible budget.

    A hung worker holds a headroom slot forever, and since `has_headroom()` counts live runs, one hung
    worker permanently reduces the system's capacity by one and several stop it entirely. The threshold
    is deliberately far above the largest task budget so a slow-but-working agent is never killed.

    `orch delegate` enforces each run's own timeout, so this is the backstop for a delegate that is itself
    stuck. Only runs this module started (tagged `BIO_RUN_AGENT` in their environment) are touched, never
    another session's delegate that happens to work in this folder. The delegate gets SIGTERM, which its
    trap turns into INT/TERM/KILL of the agent's own process group. Returns the pids it signalled.
    """
    killed = []
    tag = RUN_TAG.encode() + b"="
    for m in live_agents():
        if not _in_repo(m.get("dir")):
            continue
        pid, t0 = int(m["pid"]), _started_epoch(m)
        if t0 is None or (time.time() - t0) / 60 < max_age_min:
            continue
        if not any(e.startswith(tag) for e in _environ(pid)):
            continue
        try:
            os.kill(pid, signal.SIGTERM)
            killed.append(pid)
        except (ProcessLookupError, PermissionError):
            pass
    if killed:
        journal(event="reaped", role="orchestrator", pids=killed, max_age_min=max_age_min)
    return killed


# Anything in a parent chain that means some process is still waiting for this analysis's output.
# A live agent is recognised by its delegate (the in-flight marker's pid, see `delegate_pids`), not by name.
SUPERVISORS = ("replicate.py", "rescue.py", "cycle.py", "dispatch.py")
ORPHAN_ANALYSIS_AFTER_MIN = int(os.environ.get("BIO_ORPHAN_ANALYSIS_AFTER_MIN", "60"))


def _ppid(pid):
    try:
        # field 4 of /proc/<pid>/stat is ppid; comm (field 2) can contain spaces and parentheses, so
        # split after the last ')' rather than on whitespace from the left.
        stat = Path(f"/proc/{pid}/stat").read_text()
        return int(stat[stat.rindex(")") + 1:].split()[1])
    except Exception:
        return None


def _cmdline(pid):
    try:
        return Path(f"/proc/{pid}/cmdline").read_bytes().replace(b"\0", b" ").decode(errors="replace")
    except Exception:
        return ""


def _comm(pid):
    try:
        return Path(f"/proc/{pid}/comm").read_text().strip()
    except Exception:
        return ""


SHELLS = {"bash", "sh", "dash", "zsh", "fish", "ksh"}


def delegate_pids():
    """Pids of live `orch delegate` runs. Each one is the parent of its agent (the agent is started with
    `setsid` from the delegate's own subshell), so an analysis under a live agent has one as an ancestor."""
    return {int(m["pid"]) for m in live_agents()}


def supervised(pid, max_hops=12):
    """True if any ancestor of `pid` is a process that would read this analysis's result.

    A shell ancestor is walked past rather than matched against, because `bash -c "... replicate.py
    ..."` puts a supervisor's name in its own argv without being one. `agent_alive_for` already carried
    that guard; this function did not, and a test caught it at once — the shell running the test
    mentioned the agent binary in an unrelated `grep -v`, and a genuinely orphaned analysis therefore
    read as supervised. In production that is the dangerous direction: a worker's tool-call shell naming
    `replicate.py` or the agent binary would make a leaked analysis permanently unreapable.

    The delegate is a bash script, so it is a shell too; it is matched by pid, from its in-flight marker,
    which a shell that merely names it cannot fake.
    """
    seen = set()
    agents = None
    cur = _ppid(pid)
    for _ in range(max_hops):
        if cur is None or cur <= 1 or cur in seen:
            return False
        seen.add(cur)
        if _comm(cur) in SHELLS:
            if agents is None:
                agents = delegate_pids()
            if cur in agents:
                return True
        elif any(m in _cmdline(cur) for m in SUPERVISORS):
            return True
        cur = _ppid(cur)
    return False


def reap_orphaned_analyses(max_age_min=ORPHAN_ANALYSIS_AFTER_MIN):
    """Kill `briefs/<slug>/analysis.py` runs that nothing is waiting for any more.

    `orch delegate` kills its agent's process *group*, which is right, but the agent runs each tool
    command in a session of its own, so an `analysis.py` it launched is not in that group and survives
    the agent's death — reparented to init behind an orphaned shell, where `reap_stale_agents` never
    looked because that only ever matches agent runs.

    One such process was found holding **1.4 GB and 177% CPU for 2h28m** after its agent was SIGKILLed
    at the wall clock, having written nothing. It cost more than the capacity it wasted: `has_headroom`
    counts load and memory, so it shrank the whole system's throughput, and `rescue.agent_alive_for`
    correctly refuses to start a second copy of an analysis that is already running — which meant the
    brief could never be rescued either. A leak and a permanent stall from one unkilled child.

    Orphanhood is decided by walking the parent chain rather than by testing for ppid 1, because the
    chain here was analysis.py -> orphaned shell -> init. A legitimate run launched by replicate.py,
    rescue.py or a live agent has one of those as an ancestor and is never touched, however long it has
    been going; the age bound only guards against racing a process that is still being set up.
    """
    killed = []
    try:
        out = subprocess.check_output(["ps", "-eo", "pid,etimes,args"], text=True)
    except subprocess.CalledProcessError:
        return killed
    for line in out.splitlines()[1:]:
        parts = line.split(None, 2)
        if len(parts) < 3:
            continue
        pid, etimes, args = parts
        m = re.search(r"briefs/([A-Za-z0-9_-]+)/analysis\.py", args)
        # Anything whose argv merely names the path (an agent's command line, a shell's `echo`) is not the
        # analysis. Killing agents is reap_stale_agents' job and it uses a different, much longer
        # threshold; this reaper must only ever see the interpreter running the script.
        if not m or not os.path.basename(args.split()[0]).startswith("python"):
            continue
        try:
            pid_i, age_min = int(pid), int(etimes) / 60
        except ValueError:
            continue
        if age_min < max_age_min or supervised(pid_i):
            continue
        try:
            os.kill(pid_i, signal.SIGKILL)
            killed.append({"pid": pid_i, "slug": m.group(1), "age_min": round(age_min, 1)})
        except (ProcessLookupError, PermissionError):
            pass
    if killed:
        journal(event="reaped_orphaned_analysis", role="orchestrator", killed=killed,
                max_age_min=max_age_min)
    return killed


def load_avg():
    try:
        return os.getloadavg()[0]
    except OSError:
        return 0.0


def n_cpus():
    return os.cpu_count() or 4


# Starting a worker onto an already-saturated box does not add throughput, it adds timeouts: every
# running analysis gets slower, so they all approach their wall clock together. Measured on this box, an
# ESM-2 forward pass goes from ~0.5 s to ~10 s under contention. The ceiling is generous because a
# research worker spends most of its life waiting on the model rather than on CPU — load sat at 0.64
# with four workers live — so this only bites when several analyses are genuinely computing at once.
LOAD_CEILING_PER_CPU = float(os.environ.get("BIO_LOAD_CEILING_PER_CPU", "1.75"))


def has_headroom():
    """Room for one more worker: disk, memory, CPU load, and the live-agent count.

    Several dispatchers and the systemd timer can all be starting workers at once and each only sees its
    own, so every condition here is measured from the machine rather than tracked in process.
    """
    if shutil.disk_usage(REPO).free / 1024 ** 3 < 2:
        return False
    m = mem_available_gb()
    if m is not None and m < MIN_FREE_GB:
        return False
    if load_avg() > LOAD_CEILING_PER_CPU * n_cpus():
        return False
    return running_agents() < MAX_CONCURRENT_AGENTS


# ---- agent runner (orch delegate) ---------------------------------------------
# Every run goes through `orch delegate`, so it is routed by quota, written to the machine-wide usage
# ledger, visible to the router as an in-flight marker while it runs, and its raw output is kept. The
# prompt travels in a 0600 file (`-f`), never in argv: a prompt in argv is what any `pkill -f <pattern>`
# on the box matches, which is how one pattern killed five workers on 2026-10-21.
DELEGATE_EXIT_REFUSED, DELEGATE_EXIT_TIMEOUT = 2, 124
REFUSED_OUT_RE = re.compile(r"marked out of usage", re.I)
SESSION_RE = re.compile(r"\bsession[= ]([A-Za-z0-9_-]+)")
RAW_RE = re.compile(r"(?:\blog=|kept in |output in )(\S+?\.out)\b")
ROUTED_RE = re.compile(r"auto -> (\S+)")
# Past its own --timeout the delegate INTs, TERMs and KILLs the agent (10 s grace each) and writes its
# ledger row; this is how much longer than the budget we wait for that before stopping it ourselves.
DELEGATE_GRACE_S = 120


def orch_bin(env=None):
    """`orch`, wherever it is. The systemd units' PATH does not include ~/orch/bin."""
    env = env or os.environ
    return env.get("BIO_ORCH") or shutil.which("orch", path=env.get("PATH")) \
        or str(Path.home() / "orch" / "bin" / "orch")


def run_agent(prompt, *, role, task, model=None, timeout_min=40, cwd=None, mode=None, extra_env=None):
    """Run one headless agent through `orch delegate`, falling through the role's model chain on quota.
    Returns dict(ok, result_text, usage, duration_ms, session_id, exit, log, model, quota)."""
    chain = [model] if model else []
    chain += [m for m in chain_for(role) if m not in chain]
    last = None
    for m in chain:
        if not _available(m):
            continue
        out = _run_agent_once(prompt, role=role, task=task, model=m, timeout_min=timeout_min, cwd=cwd, mode=mode, extra_env=extra_env)
        if not out.get("quota"):
            return out
        # orch's own out-of-usage marker already refused the launch; it knows when the pool resets, so
        # copying it into quota.json for a fixed six hours would only keep the model out after it is back.
        if not out.pop("refused", False):
            _quota_mark(m, out.get("quota_note", ""))
        journal(event="quota", role=role, task=task, model=m,
                after_ms=out.get("duration_ms"), mid_run=out.get("duration_ms", 0) >= 120_000)
        last = out
    return last or {"ok": False, "result_text": "", "usage": {}, "duration_ms": 0, "session_id": None, "exit": -1,
                    "log": "", "timed_out": False, "model": None, "quota": True}


def _delegate_cmd(*, role, task, model, timeout_min, cwd, mode, prompt_file, answer_file, env):
    # `mode` used to mean "not --force": ask/plan runs could not write. That is the scout tier now; a run
    # that edits is build, which orch refuses on the base branch and without a .cursor/cli.json cage.
    # --raw: the reply as written. Without it, a prompt saying "Reply with ONLY a JSON array" (plan.py) makes
    # orch hand back the last JSON *object* in the reply, one element of the array; callers parse it themselves.
    tier = "scout" if mode else "build"
    return [orch_bin(env), "delegate", "-t", tier, "-m", model, "-l", f"{role}:{task}", "-d", cwd,
            "--timeout", str(int(timeout_min * 60)), "-f", prompt_file, "--out", answer_file, "--raw"]


def _private_file(prefix, text=""):
    fd, path = tempfile.mkstemp(prefix=prefix)          # mkstemp creates 0600
    with os.fdopen(fd, "w") as fh:
        fh.write(text)
    return path


def _last_result(raw):
    for line in reversed(raw.splitlines()):
        line = line.strip()
        if line.startswith("{") and '"type":"result"' in line.replace(" ", ""):
            try:
                return json.loads(line)
            except json.JSONDecodeError:
                continue
    return None


def _run_agent_once(prompt, *, role, task, model, timeout_min, cwd, mode, extra_env):
    cwd = str(cwd or REPO)
    log = LOGS / f"{time.strftime('%Y%m%dT%H%M%S')}-{role}-{task}.log"
    env = {**os.environ, **(extra_env or {}), RUN_TAG: f"{role}:{task}"}
    env.pop("CURSOR_API_KEY", None)
    prompt_file = _private_file("bio-prompt-", prompt)
    answer_file = _private_file("bio-answer-")
    cmd = _delegate_cmd(role=role, task=task, model=model, timeout_min=timeout_min, cwd=cwd, mode=mode,
                        prompt_file=prompt_file, answer_file=answer_file, env=env)
    start = time.time()
    journal(event="start", role=role, task=task, model=model, log=str(log.relative_to(REPO)))
    try:
        p = subprocess.Popen(cmd, cwd=cwd, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                             stderr=subprocess.PIPE, text=True, env=env, start_new_session=True)
        try:
            _, err = p.communicate(timeout=timeout_min * 60 + DELEGATE_GRACE_S)
            exit_code = p.returncode
        except subprocess.TimeoutExpired:
            # The delegate's TERM trap stops the agent's group and removes its marker; KILL is the last resort.
            os.killpg(p.pid, signal.SIGTERM)
            try:
                _, err = p.communicate(timeout=60)
            except subprocess.TimeoutExpired:
                os.killpg(p.pid, signal.SIGKILL)
                _, err = p.communicate()
            exit_code = DELEGATE_EXIT_TIMEOUT
        answer = Path(answer_file).read_text(errors="replace").rstrip("\n")
    finally:
        for f in (prompt_file, answer_file):
            Path(f).unlink(missing_ok=True)
    err = err or ""
    dur = int((time.time() - start) * 1000)
    timed_out = exit_code == DELEGATE_EXIT_TIMEOUT
    raw_path = (RAW_RE.findall(err) or [None])[-1]
    try:
        raw = Path(raw_path).read_text(errors="replace") if raw_path else ""
    except OSError:
        raw = ""
    # The kept output plus orch's own account of the run, so the log stands alone after orch prunes its copy.
    log.write_text(raw + ("\n" if raw and not raw.endswith("\n") else "") + err)
    routed = (ROUTED_RE.findall(err) or [None])[-1]
    out = {"ok": False, "result_text": "", "usage": {}, "duration_ms": dur, "session_id": None,
           "exit": -9 if timed_out else exit_code, "log": str(log.relative_to(REPO)), "timed_out": timed_out,
           "model": model, "quota": False}
    # Quota is the *terminating* reason when the message sits at the end of the output, not merely anywhere
    # in it. Duration cannot be the discriminator: a run exhausted its Opus quota after six minutes of
    # real work and was recorded as an ordinary failure, so no other model was tried and the task was
    # marked failed with the work half-done. A refusal (exit 2) is orch declining to launch: only its
    # out-of-usage refusal moves down the chain; any other (build tier on the base branch, no cage) is the
    # same for every model and is returned as a failure.
    tail = (raw + "\n" + err)[-4000:]
    refused = exit_code == DELEGATE_EXIT_REFUSED and bool(REFUSED_OUT_RE.search(err))
    if refused or (exit_code not in (0, DELEGATE_EXIT_REFUSED) and not timed_out and QUOTA_RE.search(tail)):
        hit = QUOTA_RE.search(tail) or REFUSED_OUT_RE.search(tail)
        out["quota"] = True
        out["refused"] = refused
        out["quota_note"] = tail[max(0, hit.start() - 20):][:180] if hit else ""
        if dur < 120_000:
            # An instant failure is a probe, not a run: drop its log and its journal entry so the
            # agent-run counts stay honest.
            log.unlink(missing_ok=True)
            lines = JOURNAL.read_text().splitlines()
            if lines and '"event": "start"' in lines[-1] and f'"task": "{task}"' in lines[-1] and f'"model": "{model}"' in lines[-1]:
                JOURNAL.write_text("\n".join(lines[:-1]) + ("\n" if len(lines) > 1 else ""))
            out["log"] = ""
        return out
    result = _last_result(raw) or {}
    sessions = SESSION_RE.findall(err)
    out.update(result_text=answer or result.get("result") or "", usage=result.get("usage") or {},
               session_id=(sessions[-1] if sessions else None) or result.get("session_id"),
               ok=exit_code == 0)
    journal(event="end", role=role, task=task, model=model, routed=routed, ok=out["ok"], exit=out["exit"],
            timed_out=timed_out, duration_ms=dur, usage=out["usage"], session_id=out["session_id"], log=out["log"],
            **({"error": err.strip().splitlines()[-1][:300]} if exit_code == DELEGATE_EXIT_REFUSED and err.strip() else {}))
    return out
