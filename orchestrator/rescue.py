#!/usr/bin/env python3
"""Recover a research run that was killed at its wall clock, without spending any model quota.

The salvage path in dispatch.py can only rescue a run whose `result.json` already validates: it writes
the missing brief.md and nothing else. That left the more common failure untouched. A worker is killed
while its analysis is still *running* in a background terminal, so there is no result.json at all, and a
complete 1,900-line analysis.py is thrown away.

Nothing about that situation needs a model. The script is written, its inputs are cached, and running it
is pure CPU. Two real cases measured on 2026-10-17: `antiparasitic-frequent-hitters` was killed at its
45-minute budget and finished headless in 54 seconds; `repurposing-structural-similarity` was killed
twice, at 45 and at 90 minutes. Both wall clocks went to API pulls and model turns, not to compute, so
once the cache is warm the analysis is nearly free.

So: run the analysis ourselves, and only then hand the brief to the model-driven salvage path.

  rescue.py sweep [--limit N] [--finish]     # every candidate in the backlog
  rescue.py run SLUG [--finish]              # one task
  rescue.py status
"""
import argparse, ast, json, os, shutil, subprocess, sys, time
from pathlib import Path
from common import *  # noqa
sys.path.insert(0, str(REPO / "lib"))
from latam.brief import validate_result  # noqa

PY = REPO / ".venv" / "bin" / "python"
# Far above the ~1 minute a warm-cache analysis takes, because a cold cache means the script is also
# doing the API pulls the killed worker never got to finish.
RESCUE_TIMEOUT_S = int(os.environ.get("BIO_RESCUE_TIMEOUT_S", str(100 * 60)))
# Statuses whose result.json is published or under review. Re-running an analysis in place would
# overwrite numbers two reviewers have already scored, which is the exact failure that got
# `citizen-science-share` rejected. Never rescue these.
PROTECTED_STATUS = {"accepted", "reviewing", "revising", "finalizing", "rejected"}
# A rescue is cheap in quota and expensive in CPU, so an analysis that cannot finish must not be
# retried forever. `homology-leakage-inflation` ran 2h30m, wrote nothing, and held 1.4 GB and 177% of a
# core the whole time; with a 100-minute timeout on a 15-minute timer, retrying it indefinitely is a
# permanent drain on a four-core box shared with live workers. Two attempts is enough to distinguish a
# run killed by circumstance from an analysis that does not terminate. What is left then is a scientific
# problem — the analysis is too big for this machine — and that needs a revision, not another re-run.
MAX_RESCUE_ATTEMPTS = int(os.environ.get("BIO_MAX_RESCUE_ATTEMPTS", "2"))


def agent_alive_for(slug):
    """True if anything is already working on this slug: a live agent run, or an analysis.py run.

    Two processes writing the same result.json is the one way a rescue could do damage. An agent run is
    found by its `orch delegate` in-flight marker, whose task is `delegate:<role>:<slug>`: the agent's
    argv no longer carries the prompt, so the old scan for the slug in it would see nothing. The second
    case is not hypothetical: a rescue launched earlier is itself a bare `python briefs/<slug>/analysis.py`,
    which no agent marker would ever show, so a sweep would happily start a second copy of it.
    """
    if any(str(m.get("task") or "").endswith(":" + slug) for m in live_agents()):
        return True
    try:
        out = subprocess.check_output(["pgrep", "-af", f"briefs/{slug}"], text=True)
    except subprocess.CalledProcessError:
        return False
    mine = str(os.getpid())
    for l in out.splitlines():
        pid = l.split(None, 1)[0]
        if pid == mine:
            continue
        if "/bin/bash" in l or "pgrep" in l:
            continue            # a shell command that merely mentions the slug is not a worker
        if f"briefs/{slug}/analysis.py" in l:
            return True
    return False


def analysis_runnable(d):
    """The script has to exist, parse, and expose the --out contract replication will use."""
    f = d / "analysis.py"
    if not f.exists():
        return False, "no analysis.py"
    src = f.read_text(errors="replace")
    try:
        ast.parse(src)
    except SyntaxError as e:
        return False, f"analysis.py does not parse: line {e.lineno}: {e.msg}"
    if "--out" not in src:
        return False, "analysis.py has no --out argument"
    return True, ""


def candidates(limit=None):
    """Tasks with a complete analysis.py and no usable result.json, which no worker is still touching."""
    out = []
    for t in load_backlog()["tasks"]:
        slug, status = t["slug"], t.get("status")
        if status in PROTECTED_STATUS or status in ("pending", "parked"):
            continue
        d = BRIEFS / slug
        ok, why = analysis_runnable(d)
        if not ok:
            continue
        errs = validate_result(d / "result.json") if (d / "result.json").exists() else ["result.json missing"]
        if not errs:
            continue                      # dispatch.py's own salvage path already covers this
        if agent_alive_for(slug):
            continue
        if (t.get("rescue_attempts") or 0) >= MAX_RESCUE_ATTEMPTS:
            continue                      # it does not terminate here; a re-run only burns the CPU again
        out.append({"slug": slug, "status": status, "validator_errors": errs[:3],
                    "rescue_attempts": t.get("rescue_attempts") or 0})
    out.sort(key=lambda c: c["slug"])
    return out[:limit] if limit else out


def rescue(slug, timeout_s=RESCUE_TIMEOUT_S):
    """Run briefs/<slug>/analysis.py headlessly and report whether result.json now validates."""
    d = BRIEFS / slug
    ok, why = analysis_runnable(d)
    if not ok:
        return {"slug": slug, "ok": False, "stage": "precondition", "error": why}
    if agent_alive_for(slug):
        return {"slug": slug, "ok": False, "stage": "precondition", "error": "a worker is still running for this slug"}
    t = get_task(slug) or {}
    if t.get("status") in PROTECTED_STATUS:
        return {"slug": slug, "ok": False, "stage": "precondition",
                "error": f"status {t.get('status')} is published or under review; refusing to overwrite result.json"}
    # Keep whatever partial result existed, so a rescue can never destroy evidence.
    res = d / "result.json"
    if res.exists():
        shutil.copy2(res, d / "result.before-rescue.json")
    attempt = (t.get("rescue_attempts") or 0) + 1
    if attempt > MAX_RESCUE_ATTEMPTS:
        return {"slug": slug, "ok": False, "stage": "precondition",
                "error": f"{attempt - 1} rescues already failed; the analysis does not finish on this box"}
    set_task(slug, rescue_attempts=attempt)
    log = LOGS / f"{time.strftime('%Y%m%dT%H%M%S')}-rescue-{slug}.log"
    journal(event="rescue_start", role="rescue", task=slug, attempt=attempt,
            log=str(log.relative_to(REPO)))
    start = time.time()
    with open(log, "w") as lf:
        # nice: a rescue is background work and must never slow a live worker's analysis.
        p = subprocess.Popen(["nice", "-n", "10", str(PY), f"briefs/{slug}/analysis.py", "--out", f"briefs/{slug}"],
                             cwd=str(REPO), stdout=lf, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            exit_code = p.wait(timeout=timeout_s)
            timed_out = False
        except subprocess.TimeoutExpired:
            timed_out = True
            os.killpg(p.pid, 9)
            exit_code = -9
    dur = int(time.time() - start)
    errs = validate_result(res) if res.exists() else ["result.json not produced"]
    ok = not errs
    tail = log.read_text(errors="replace")[-1200:]
    exhausted = not ok and attempt >= MAX_RESCUE_ATTEMPTS
    journal(event="rescue_end", role="rescue", task=slug, ok=ok, exit=exit_code, timed_out=timed_out,
            duration_s=dur, attempt=attempt, exhausted=exhausted,
            validator_errors=errs[:3], log=str(log.relative_to(REPO)))
    set_task(slug, rescue={"ok": ok, "exit": exit_code, "timed_out": timed_out, "duration_s": dur,
                           "log": str(log.relative_to(REPO)), "validator_errors": errs[:5], "at": now()},
             # Naming the reason matters more than the status: "we re-ran it twice and it still does not
             # finish here" is a scoping problem for a revision to solve, not a thing to retry.
             **({"rescue_exhausted": {"attempts": attempt, "at": now(),
                                      "why": "the analysis does not finish on this machine; it needs "
                                             "scoping down, not another re-run"}} if exhausted else {}))
    return {"slug": slug, "ok": ok, "stage": "analysis", "exit": exit_code, "timed_out": timed_out,
            "duration_s": dur, "validator_errors": errs, "log_tail": tail}


def rescue_and_finish(slug, timeout_s=RESCUE_TIMEOUT_S, finish=True, finish_min=15):
    """Rescue the computation, then spend model quota only on the write-up that is actually missing."""
    r = rescue(slug, timeout_s)
    if not r["ok"] or not finish:
        return r
    if (BRIEFS / slug / "brief.md").exists():
        set_task(slug, status="reviewing", validator_errors=[])
        r["finish"] = {"skipped": "brief.md already present"}
        return r
    sys.path.insert(0, str(REPO / "orchestrator"))
    import dispatch
    r["finish"] = dispatch.finish_one(slug, model=None, timeout_min=finish_min)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("sweep", "run", "status"))
    ap.add_argument("slugs", nargs="*")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--finish", action="store_true", help="also spend model quota writing the missing brief.md")
    ap.add_argument("--timeout-s", type=int, default=RESCUE_TIMEOUT_S)
    a = ap.parse_args()
    if a.cmd == "status":
        print(json.dumps(candidates(a.limit), indent=2))
        return
    slugs = a.slugs if a.cmd == "run" else [c["slug"] for c in candidates(a.limit)]
    if not slugs:
        print("nothing to rescue")
        return
    out = []
    for s in slugs:
        r = rescue_and_finish(s, a.timeout_s, finish=a.finish)
        print(json.dumps({k: v for k, v in r.items() if k != "log_tail"}, indent=2))
        if not r.get("ok"):
            print((r.get("log_tail") or "")[-600:])
        out.append(r)
    print(f"\nrescued {sum(1 for r in out if r.get('ok'))}/{len(out)}")


if __name__ == "__main__":
    main()
