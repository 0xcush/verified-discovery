#!/usr/bin/env python3
"""Run research workers in parallel.

  dispatch.py run SLUG [SLUG ...] [--model M] [--max-workers N] [--timeout-min T]
  dispatch.py next N  [--model M] ...      # take the N oldest pending tasks
  dispatch.py status
"""
import argparse, concurrent.futures as cf, sys, time
from pathlib import Path
from common import *  # noqa
sys.path.insert(0, str(REPO / "lib"))
from latam.brief import validate_result  # noqa

PROMPT = """You are an autonomous research worker. Working directory: {repo}.
First read AGENTS.md, docs/METHODS.md and docs/CONTRACT.md completely and follow them exactly. Your task is briefs/{slug}/task.md.
Pre-register briefs/{slug}/prereg.json BEFORE writing analysis code.
Write analysis.py, run it with `.venv/bin/python briefs/{slug}/analysis.py --out briefs/{slug}`,
produce figures/, result.json (validate it with `.venv/bin/python lib/latam/brief.py briefs/{slug}/result.json`)
and brief.md. Only write inside briefs/{slug}/ and data/cache/. Do not commit. Be rigorous, honest,
and finish within {budget} minutes; scope down if needed and say so.

Checkpoint discipline, because you will be stopped at the wall clock and unfinished work is thrown away:
as soon as result.json validates, write a complete brief.md immediately — every required section, even
if some are one line. Only then go back and improve either file. A validated result.json with a rough
brief.md survives; a perfect analysis with no brief.md does not.
"""

FINISH_PROMPT = """You are finishing an autonomous research brief that was cut off by its wall clock.
Working directory: {repo}. Everything in briefs/{slug}/ already exists except a complete brief.md:
result.json validates and the figures are written.

Read AGENTS.md and docs/CONTRACT.md, then read briefs/{slug}/task.md, prereg.json, analysis.py and
result.json, and write briefs/{slug}/brief.md with exactly the required sections. Do not re-run the
analysis, do not change result.json, analysis.py, prereg.json or any figure, and do not add any number
that is not already in result.json — a number in the prose with no match in result.json fails the
automated verifier. If result.json says a sensitivity analysis did not hold, say that it did not hold.
Write only briefs/{slug}/brief.md. Do not commit. You have {budget} minutes.
"""


def ensure_task_dir(t):
    d = BRIEFS / t["slug"]
    (d / "figures").mkdir(parents=True, exist_ok=True)
    (d / "task.md").write_text(
        f"# {t['title']}\n\n**Slug:** `{t['slug']}`\n\n## Question\n{t['question']}\n\n"
        f"## Why it matters\n{t.get('why', '')}\n\n## Suggested data & approach\n{t.get('approach', '')}\n\n"
        f"## Countries in scope\n{', '.join(t.get('countries', ['all LATAM']))}\n\n"
        f"## Done when\n- result.json passes the validator with status completed or inconclusive\n"
        f"- brief.md written with all required sections\n- at least one sensitivity analysis\n"
        f"- uncertainty reported for every headline number\n")
    return d


def run_one(slug, model, timeout_min):
    t = get_task(slug)
    if not t:
        return {"slug": slug, "ok": False, "error": "unknown task"}
    d = ensure_task_dir(t)
    # A task may declare its own wall clock. Compute-heavy work (protein language model forward passes,
    # large bioactivity pulls) does not fit the default, and a task killed at the cap wastes the whole run.
    budget = int(t.get("budget_min") or timeout_min)
    # The status transition is the claim, as everywhere else that two processes can reach one task.
    # `dispatch.py next N` selects pending tasks and then dispatches them, so a hand-run dispatch and
    # the cycle's own could both take the same brief and pay for two research agents on one question.
    if not claim_task(slug, ("pending",), "running", started_at=now(), budget_min=budget):
        journal(event="dispatch_not_claimed", task=slug, status=(get_task(slug) or {}).get("status"))
        return {"slug": slug, "ok": False, "error": "not claimed",
                "status": (get_task(slug) or {}).get("status")}
    r = run_agent(PROMPT.format(repo=REPO, slug=slug, budget=max(5, budget - 10)),
                  role="research", task=slug, model=model, timeout_min=budget)
    if r.get("quota") and not r.get("log"):
        set_task(slug, status="pending", started_at=None)
        return {"slug": slug, "ok": False, "error": "all research models out of quota"}
    set_task(slug, research_model=r.get("model"))
    errs = validate_result(d / "result.json") if (d / "result.json").exists() else ["result.json not produced"]
    has_brief = (d / "brief.md").exists()
    salvaged = False
    # Salvage: a validated result.json with no brief.md is finished work missing only its write-up. A
    # short second pass that is forbidden to touch the analysis recovers it instead of discarding it.
    if not errs and not has_brief:
        journal(event="salvage_start", role="finish", task=slug)
        f = run_agent(FINISH_PROMPT.format(repo=REPO, slug=slug, budget=12),
                      role="finish", task=slug, model=model, timeout_min=15)
        has_brief = (d / "brief.md").exists()
        errs = validate_result(d / "result.json")          # the finisher must not have changed it
        salvaged = has_brief and not errs
        journal(event="salvage_end", role="finish", task=slug, salvaged=salvaged, log=f.get("log"))
        set_task(slug, salvage_run=f.get("log"), salvage_usage=f.get("usage"))
    ok = bool(not errs and has_brief)
    # `timed_out` is what run_agent measured, not "the run failed somehow". The two were conflated as
    # `not r["ok"]`, which also labels a quota exhaustion, a crash and a non-zero exit as a timeout —
    # and routing.rank_research penalises a model for timing out, so a model that died for any other
    # reason was being charged for burning a wall clock it never reached. Every non-ok research run in
    # the backlog so far was in fact a timeout (16 of 16 agree with the journal), so this is a latent
    # mislabel rather than a wrong number today.
    set_task(slug, status="reviewing" if ok else "failed", finished_at=now(), research_run=r["log"],
             research_usage=r["usage"], research_duration_ms=r["duration_ms"],
             validator_errors=errs, salvaged=salvaged,
             timed_out=bool(r.get("timed_out")),
             agent_ok=bool(r.get("ok")), agent_exit=r.get("exit"), quota_exhausted=bool(r.get("quota")),
             worker_summary=r["result_text"][-1500:])
    return {"slug": slug, "ok": ok, "errors": errs, "salvaged": salvaged,
            "duration_ms": r["duration_ms"], "usage": r["usage"]}


def finish_one(slug, model, timeout_min=15):
    """Write brief.md for a task whose result.json already validates. Used to recover a timed-out run."""
    d = BRIEFS / slug
    errs = validate_result(d / "result.json") if (d / "result.json").exists() else ["result.json not produced"]
    if errs:
        return {"slug": slug, "ok": False, "errors": errs, "note": "nothing to salvage"}
    journal(event="salvage_start", role="finish", task=slug)
    f = run_agent(FINISH_PROMPT.format(repo=REPO, slug=slug, budget=max(5, timeout_min - 3)),
                  role="finish", task=slug, model=model, timeout_min=timeout_min)
    errs = validate_result(d / "result.json")
    ok = (d / "brief.md").exists() and not errs
    journal(event="salvage_end", role="finish", task=slug, salvaged=ok, log=f.get("log"))
    set_task(slug, status="reviewing" if ok else "failed", salvaged=ok, salvage_run=f.get("log"),
             salvage_usage=f.get("usage"), validator_errors=errs)
    return {"slug": slug, "ok": ok, "errors": errs, "duration_ms": f.get("duration_ms")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "next", "status", "finish"])
    ap.add_argument("args", nargs="*")
    ap.add_argument("--model")
    ap.add_argument("--max-workers", type=int, default=3)
    ap.add_argument("--timeout-min", type=int, default=50)   # per-task budget_min overrides this
    a = ap.parse_args()
    if a.cmd == "status":
        b = load_backlog()
        from collections import Counter
        print(Counter(t.get("status", "pending") for t in b["tasks"]))
        for t in b["tasks"]:
            print(f"{t.get('status','pending'):10} {t['slug']:45} {t.get('review',{}).get('score','-')}")
        return
    if a.cmd == "finish":
        for s_ in a.args:
            print(json.dumps(finish_one(s_, a.model)))
        return
    if a.cmd == "next":
        n = int(a.args[0]) if a.args else 1
        slugs = [t["slug"] for t in load_backlog()["tasks"] if t.get("status", "pending") == "pending"][:n]
    else:
        slugs = a.args
    if not slugs:
        print("nothing to run"); return
    print(f"dispatching {len(slugs)} tasks, max {a.max_workers} parallel: {slugs}")
    results = []
    with cf.ThreadPoolExecutor(max_workers=a.max_workers) as ex:
        futs = []
        for s in slugs:
            waited = 0
            while not has_headroom():
                # A hung worker would otherwise hold a slot forever and shrink capacity permanently.
                if waited and waited % 300 == 0:
                    for pid in reap_stale_agents():
                        print(f"reaped stale agent {pid}")
                print("waiting for memory headroom…")
                time.sleep(30)
                waited += 30
            futs.append(ex.submit(run_one, s, a.model, a.timeout_min))
            time.sleep(3)
        for f in cf.as_completed(futs):
            r = f.result(); results.append(r)
            print(json.dumps(r))
    print(f"done: {sum(r['ok'] for r in results)}/{len(results)} ok")


if __name__ == "__main__":
    main()
