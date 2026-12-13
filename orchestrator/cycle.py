#!/usr/bin/env python3
"""Autonomous loop entry points. Safe to run from a timer: a second instance exits immediately.

  cycle.py [--workers 3] [--min-pending 4] [--deadline-min 25] [--no-research] [--no-plan]
  cycle.py --sweep [--deadline-min 75]
  cycle.py --improve [--deadline-min 40]
  cycle.py --reopen SLUG [--reason TEXT]
  cycle.py --migrate-exhausted

The tick is routing, a bounded rescue, planning, and detached research. It does not
finalize and it does not learn. bio-sweep finalizes every five minutes; bio-improve
runs the self-improvement tail hourly. Those used to be the tail of this process.
From 2026-10-16 22:21 UTC systemd killed bio-cycle at TimeoutStartSec=4h on every
start — two sweeps with no deadline (~95 min each once reviews ran ~18 min) plus a
research join of 110-150 min — so evaluate/learn/capability/selftest/publish stopped.
"""
import argparse, contextlib, os, concurrent.futures as cf, json, subprocess, sys, threading, time, traceback
from common import *  # noqa
import shutil, signal
import dispatch, review as rv, replicate as rp, plan, verify as vf, evaluate as ev, learn, capability, rescue, routing

REVISE_PROMPT = """You are an autonomous research worker revising your own brief after peer review.
Working directory: {repo}. Read docs/LESSONS.md first — it is mined from the verifier failures and reviews of
earlier briefs, so it is the shortest list of the mistakes most likely to be in yours right now. Then AGENTS.md,
docs/METHODS.md, docs/CONTRACT.md, then briefs/{slug}/task.md, your previous analysis.py, result.json,
brief.md, prereg.json, and then — in this order of authority —
  1. briefs/{slug}/verification.json: the deterministic verifier. It is not a model and cannot be argued with. Every failed
     check names exactly what is wrong. Fix all critical failures and every major one you can.
  2. briefs/{slug}/replication.json: a clean re-run of your own code. If `ok` is false, your stored numbers do not come
     from your stored analysis.py, or your script does not survive a fresh run. Nothing else matters until that is fixed.
  3. briefs/{slug}/review.json and review2.json, if present. The reviewers are skipped when a mechanical gate failed,
     so their absence means the verifier or the replication blocked the brief, not that nobody looked.
  4. the operator note below, if there is one. It records a defect found outside the automated gates, with the
     evidence that established it. Treat it with the authority of the verifier: it is a measurement, not an opinion.
{operator_note}
Address EVERY critical and major issue (and minor ones
where cheap). Re-run `.venv/bin/python briefs/{slug}/analysis.py --out briefs/{slug}` — a revision that edits result.json
or brief.md without re-running the analysis leaves numbers no code reproduces, and the verifier now fails that outright.
Re-validate result.json,
update brief.md (add a short 'Revision notes' section listing what changed). If the original run had no prereg.json,
do NOT write one now: a pre-registration after the analysis is not a pre-registration. Set "preregistered": false,
label the analysis exploratory in brief.md, and propose the confirmatory decision rule a future replication should use.
Address clustered/overdispersed uncertainty honestly (e.g. year-block or dataset-block bootstrap) rather than iid Wilson
intervals on hundreds of millions of records. Only write inside briefs/{slug}/
and data/cache/. Do not commit. Finish within {budget} minutes; if you are running out of time, make sure a
re-run result.json and an updated brief.md are on disk before you stop, because an unfinished revision is discarded.
"""


def sh(*cmd, check=True, **kw):
    print("+", " ".join(cmd)); return subprocess.run(cmd, cwd=REPO, check=check, text=True, **kw)


# What this process is inside, so a SIGTERM can say so. `stage()` keeps it current; the
# signal handler copies it, because the stage's own finally would otherwise restore the
# previous name before the journal line is written.
_STAGE = "startup"
_HELD = {}
_HELD_LOCK = threading.Lock()
_KILLED = False
_KILL_STAGE = "startup"
_KILL_SIGNAL = None
_CLEANED = False
# Statuses this process puts a task in while it works, and nowhere else. A kill gives
# those back. A status we set on purpose (accepted, revise, exhausted, ...) is not here,
# so a late signal cannot undo a verdict that already landed.
_TRANSIENT = ("finalizing", "revising", "running")


@contextlib.contextmanager
def stage(name, **ctx):
    """Run an optional stage. A failure must not stop the cycle, and must not be invisible either.

    Each of these used to be `except Exception as e: print(...)`. The planner then failed that way for
    twelve hours — plan runs completing `ok=True` and adding zero questions, while the pending queue
    drained to three and every loop reported healthy — because the only record of the failure was a
    line on a oneshot service's stdout, which no dashboard, no learner and no journal reader ever sees.
    Swallowing an exception is a decision about control flow; it is never a decision to forget.
    """
    global _STAGE
    prev = _STAGE
    _STAGE = name
    try:
        yield
    except Exception as e:
        print(f"{name} failed:", e)
        journal(event="stage_failed", stage=name, error=f"{type(e).__name__}: {e}",
                traceback=traceback.format_exc()[-1200:], **ctx)
    finally:
        # Leave the name in place if we are dying: the kill record wants the stage that
        # was interrupted, not whichever one called this one.
        if not _KILLED:
            _STAGE = prev


def _hold(slug, prev):
    """Remember the status to restore if this process is killed while it owns `slug`."""
    with _HELD_LOCK:
        _HELD[slug] = prev


def _unhold(slug):
    """Drop a claim we finished on purpose. A kill must still see it, so keep it then."""
    with _HELD_LOCK:
        if _KILLED:
            return
        _HELD.pop(slug, None)


def _release_held():
    """Give every claim this process still holds back to the status it had before the claim.

    The 4h kill left claims for the 60-minute orphan reaper because nothing in this process
    runs on SIGTERM. Compare-and-set, same as every other release: if the task moved on,
    the holder keeps it.
    """
    with _HELD_LOCK:
        items = list(_HELD.items())
        _HELD.clear()
    released = []
    for slug, prev in items:
        if not prev:
            continue
        cur = (get_task(slug) or {}).get("status")
        if cur not in _TRANSIENT:
            released.append({"task": slug, "to": prev, "was": cur, "ok": False, "why": "not-transient"})
            continue
        ok = claim_task(slug, (cur,), prev, released_by="cycle_killed")
        released.append({"task": slug, "to": prev, "was": cur, "ok": bool(ok)})
    return released


def _on_term(signum, frame):
    """Raise so `finally` and context managers run. The journal happens after they release locks.

    Journaling and releasing from inside the handler deadlocks when the signal arrives while
    this thread already holds the backlog flock: a second exclusive flock on that file waits
    for a lock the same thread is holding. The flag is the whole handler; `call_guarded`
    writes the journal once the locks have unwound.
    """
    global _KILLED, _KILL_STAGE, _KILL_SIGNAL
    _KILL_STAGE = _STAGE
    _KILL_SIGNAL = signum
    _KILLED = True
    raise SystemExit(143)


def _killed_cleanup():
    global _CLEANED
    if not _KILLED or _CLEANED:
        return
    _CLEANED = True
    try:
        released = _release_held()
    except Exception as e:
        released = [{"error": f"{type(e).__name__}: {e}"}]
    try:
        journal(event="cycle_killed", stage=_KILL_STAGE, signal=_KILL_SIGNAL, released=released)
    except Exception as e:
        print("cycle_killed journal failed:", e)


def call_guarded(fn):
    """Run `fn` with a SIGTERM handler that exits 143 after finally-blocks have run."""
    global _KILLED, _CLEANED, _KILL_STAGE, _KILL_SIGNAL
    _KILLED = False
    _CLEANED = False
    _KILL_STAGE = _STAGE
    _KILL_SIGNAL = None
    prev = signal.signal(signal.SIGTERM, _on_term)
    try:
        return fn()
    finally:
        signal.signal(signal.SIGTERM, prev)
        _killed_cleanup()


def _past(deadline, stage_name, mono=None):
    """True when `deadline` (a monotonic instant) has arrived, and say so.

    A stage that starts with no time left is how a 25-minute tick becomes the 4h kill
    again. The check is before the stage starts; it does not interrupt one already running.
    """
    if deadline is None:
        return False
    mono = mono or time.monotonic
    left = deadline - mono()
    if left > 0:
        return False
    journal(event="cycle_past_deadline", stage=stage_name, left_s=round(left))
    return True


MAX_REVISIONS = int(os.environ.get("BIO_MAX_REVISIONS", "2"))
REVISE_MIN = int(os.environ.get("BIO_REVISE_MIN", "60"))


def finalize(slug, deadline=None):
    """Verify, replicate, then review; one revision round if anything asks.

    `deadline` is an absolute `time.monotonic()` value after which this call must not START anything
    expensive. It does not interrupt work already running — it stops the function from beginning a
    stage it cannot finish before the timer that launched it runs out of patience. See `sweep`.

    Order matters, and it is cheapest-and-hardest first. The deterministic verifier runs FIRST and its
    critical failures gate acceptance on their own, because the 2026 evidence is that a language-model
    judge cannot be relied on for exactly this (docs/SELF_IMPROVEMENT.md §1). Replication runs SECOND,
    because it is deterministic and because of what citizen-science-share cost: two reviewers scored a
    brief whose stored numbers no code in the repository could regenerate, and only the replication run
    afterwards revealed it. A brief that fails either mechanical gate cannot be accepted whatever a
    reviewer says, so the two model reviews are skipped and the revision is driven by the verifier's own
    output, which is more specific than a reviewer's prose anyway. The reviewers add interpretation, not
    permission.
    """
    # The status transition is the claim. Two processes now sweep this backlog — the slow full cycle and
    # the fast sweep timer — and a blind `set_task(status="finalizing")` let both take the same brief,
    # verifying, replicating and reviewing it twice to reach one verdict at twice the model cost.
    # Check the deadline BEFORE claiming, so a brief this call has no time for is left exactly as it
    # was for the next pass rather than claimed, released and counted as touched.
    if deadline is not None and time.monotonic() + MIN_LEFT_FOR_FINALIZE_MIN * 60 > deadline:
        journal(event="finalize_past_deadline", task=slug,
                left_s=round(deadline - time.monotonic()), need_min=MIN_LEFT_FOR_FINALIZE_MIN)
        return slug, "past-deadline", None
    prev = (get_task(slug) or {}).get("status")
    if not claim_task(slug, ("reviewing", "revise"), "finalizing"):
        journal(event="finalize_not_claimed", task=slug, status=(get_task(slug) or {}).get("status"))
        return slug, "not-claimed", None
    # Held until we return on purpose. A SIGTERM in the middle gives the brief back to
    # `prev` instead of leaving it in `finalizing` for the orphan reaper.
    _hold(slug, prev)
    try:
        return _finalize_claimed(slug, deadline)
    finally:
        _unhold(slug)


def revision_completed(run):
    """True once a revise agent has started and come back.

    `run_agent` returns `quota` with an empty log when every model was skipped or the
    attempt was the instant probe it deletes because it was not a run. Counting that
    against MAX_REVISIONS is how a kill — or a quota wall — burned a slot. Persisting
    `revisions=rounds+1` before the agent returned left 20 briefs at `revise` with
    `revisions == MAX_REVISIONS`: sweep() will not pick those up, and the dashboard
    still says "Needs revision". A timeout, a crash and a clean exit all count: the
    agent ran.
    """
    if not isinstance(run, dict):
        return False
    if run.get("quota") and not run.get("log"):
        return False
    return True


def _finalize_claimed(slug, deadline):
    """finalize() after this process owns the claim."""
    t = get_task(slug)
    rounds = int(t.get("revisions") or 0)

    def release(to, why, **extra):
        """Hand the brief back to a retryable status, by compare-and-set so no other sweeper is stomped.

        A claim this process cannot act on has to be given back. The alternative is what the orphan
        reaper was written to clean up after: a transient status with nothing behind it, waiting out
        ORPHAN_AFTER_MIN before anything retries the brief.
        """
        got = claim_task(slug, ("finalizing", "revising"), to)
        journal(event="finalize_released", task=slug, to=to, why=why, released=got, **extra)
        return slug, why, None

    def mechanical():
        # A heartbeat before the longest unattended stage. The orphan reaper reads `updated_at` and an
        # hour of silence means "nothing is behind this any more" — but a replication legitimately runs
        # for 1,476 seconds with nothing touching the task, and after a revision agent exits there is
        # no live cursor-agent for `agent_alive_for` to find either. Touching the task here means the
        # hour is measured from the start of that stage rather than from whatever last happened to
        # write to it.
        set_task(slug, gate_started_at=now())
        v = vf.verify(slug)
        set_task(slug, verification={"passed": v.get("passed"), "n_critical_failed": v.get("n_critical_failed"),
                                     "n_major_failed": v.get("n_major_failed")})
        journal(event="verify", task=slug, passed=v.get("passed"),
                failed=[c["name"] for c in v.get("checks", []) if not c["passed"]])
        rp_ = rp.replicate(slug)
        return v, rp_

    def judge(v, rp_):
        """Two model reviews, but only on a brief that could still be accepted."""
        if not v.get("passed") or not rp_["ok"]:
            why = []
            if not v.get("passed"):
                why += [c["name"] for c in v.get("checks", []) if not c["passed"] and c["severity"] == "critical"]
            if not rp_["ok"]:
                why.append("replication")
            journal(event="review_skipped", task=slug, reason=why)
            return {"verdict": "revise", "score": None, "skipped": True, "blocked_by": why,
                    "summary": ("Review skipped: the brief failed a mechanical gate (" + ", ".join(why)
                                + ") and cannot be accepted on any reviewer's verdict. Fix that first.")}
        return rv.dual_review(slug)

    def blockers(v, rp_):
        """What is actually withholding acceptance right now, as a comparable set."""
        b = {c["name"] for c in v.get("checks", []) if not c["passed"] and c["severity"] == "critical"}
        if not rp_["ok"] and not rp_.get("inconclusive"):
            b.add("replication")
        return b

    def defer(rp_):
        """Put the brief back in the queue when the machine, not the brief, broke the replication.

        An inconclusive replication is not a verdict. If the box killed the re-run for want of memory,
        the stored numbers are neither confirmed nor refuted, and spending two reviews or a revision
        round on that would be telling a worker to fix a defect we have no evidence of. `reviewing` is
        the status the cycle's own sweep picks up, so a later pass retries it when the box is quieter.
        """
        journal(event="finalize_deferred", task=slug, reason=rp_.get("infra_failure"),
                mem_available_gb=rp_.get("mem_available_gb_at_start"))
        set_task(slug, status="reviewing",
                 replication_deferred={"at": now(), "why": rp_.get("infra_failure")})
        return slug, "deferred", None

    MAX_REVIEW_DEFERS = int(os.environ.get("BIO_MAX_REVIEW_DEFERS", "3"))

    def defer_review(merged):
        """A reviewer that did not run is not a verdict, so do not spend a revision agent on it.

        `review.dual_review` withholds acceptance when fewer reviews came back than were asked for —
        usually a model quota failure. The merged verdict is then `revise`, which would send a 45-60
        minute revision agent to fix a brief whose only problem is that a reviewer failed. This is the
        same reasoning as `defer()` above: `reviewing` is the status the sweep picks up, so the brief is
        re-reviewed on a later pass instead. Bounded, because a persistent quota shortage would
        otherwise bounce the brief between the two statuses for ever, buying one review each time.
        """
        t_ = get_task(slug) or {}
        n_def = (t_.get("review_defers") or 0) + 1
        if n_def > MAX_REVIEW_DEFERS:
            journal(event="review_defer_exhausted", task=slug, defers=n_def - 1,
                    withheld=merged.get("withheld"))
            set_task(slug, status="revise", review_defers=n_def - 1,
                     parked_reason=None,
                     review_unavailable={"at": now(), "why": merged.get("withheld"),
                                         "defers": n_def - 1,
                                         "note": "the second review never materialised across "
                                                 f"{n_def - 1} passes; this brief needs a reviewer "
                                                 "model to be available, not a revision"})
            return slug, "review-unavailable", None
        journal(event="finalize_deferred_review", task=slug, defers=n_def,
                withheld=merged.get("withheld"), n_valid=merged.get("n_valid_reviews"))
        set_task(slug, status="reviewing", review_defers=n_def,
                 review_deferred={"at": now(), "why": merged.get("withheld"),
                                  "n_valid_reviews": merged.get("n_valid_reviews")})
        return slug, "review-deferred", None

    def held():
        """An operator note is an open defect until it is explicitly cleared."""
        tt = get_task(slug) or {}
        return bool(tt.get("operator_note")) and not tt.get("operator_note_cleared")

    ver, rep = mechanical()
    if rep.get("inconclusive"):
        return defer(rep)
    r = judge(ver, rep)
    # Acceptance withheld only because a reviewer did not run: re-review, do not revise.
    if r.get("withheld") and not held():
        return defer_review(r)
    # More than one revision round, but only while revision is demonstrably helping. A single round left
    # briefs stranded: two were held at `revise` by a *stale* verification record written before a
    # verifier false positive was fixed, and nothing ever re-checked them — one of them had been scored
    # 9 by both reviewers. Stalling is detected by comparing the blocking set across rounds: if a
    # revision changes nothing about what is blocking, another round will not either.
    # The operator note has to enter the loop condition, not only the final verdict. With the mechanical
    # gates clean and the reviewers accepting, a hold applied only at the end would mark the brief
    # `revise` without ever having run a revision, and the cycle's sweep would then pick it up and do
    # the same thing again forever. A note earns one revision pass, after which the brief waits for the
    # note to be cleared deliberately — a defect found by hand is confirmed fixed by hand.
    while (r.get("verdict") == "revise" or not ver.get("passed") or not rep["ok"]
           or (held() and not (get_task(slug) or {}).get("operator_note_revised"))) and rounds < MAX_REVISIONS:
        before = blockers(ver, rep)
        # Budgets sized for a model averaging 37 minutes a run are the wrong budgets for one averaging
        # 64 and killed at the wall clock on five runs of eight. A task's own budget wins where it has one.
        rev_min = max(45, int((t.get("budget_min") or 0) * 0.6) or REVISE_MIN)
        # A revision is a 45-60 minute agent, so it must not be STARTED without the time to finish it.
        if deadline is not None and time.monotonic() + rev_min * 60 > deadline:
            return release("revise", "no-time-to-revise",
                           rev_min=rev_min, left_s=round(deadline - time.monotonic()))
        # `run_agent` does not enforce the agent cap — every caller has to, and this one never did.
        # That was survivable while the research loop was the only path that span up agents; now the
        # sweep timer and the full cycle can both be revising at once, so wait for room.
        #
        # This wait used to proceed REGARDLESS once the bound expired, which made backpressure a delay
        # and nothing more. Measured on this box at 07:10 on 2026-10-17: six briefs held `revising`
        # against three live agents, load 9.3 on four cores and 1.5 GB available against the 1.8 GB
        # floor `has_headroom` exists to defend — every one of them dispatched after its ten minutes
        # were up. The brief loses nothing by waiting: `revise` is a queue, the next sweep is five
        # minutes away, and the gates already paid for are recorded on the task.
        waited = 0
        while not has_headroom() and waited < 600:
            time.sleep(30); waited += 30
        if waited:
            journal(event="revise_waited_for_headroom", task=slug, waited_s=waited,
                    got_room=has_headroom(), agents=running_agents())
        if not has_headroom():
            return release("revise", "no-headroom", waited_s=waited, agents=running_agents(),
                           load=round(load_avg(), 2), mem_available_gb=mem_available_gb())
        # The status moves now so a second sweeper does not start another revision of the
        # same brief. The counter does not. Writing revisions=rounds+1 before the agent
        # returned charged MAX_REVISIONS for a round a kill (or a quota probe) cut off,
        # and those briefs then sat at `revise` forever because sweep() skips anyone who
        # has used the budget. The counter moves only after the agent has exited.
        set_task(slug, status="revising")
        note = (get_task(slug) or {}).get("operator_note")
        run = run_agent(REVISE_PROMPT.format(repo=REPO, slug=slug, budget=rev_min - 5,
                                             operator_note=("\nOPERATOR NOTE: " + note + "\n") if note else ""),
                        role="revise", task=slug, model=t.get("research_model"), timeout_min=rev_min)
        if not revision_completed(run):
            return release("revise", "revise-not-started", quota=bool(run.get("quota")),
                           duration_ms=run.get("duration_ms"))
        rounds += 1
        set_task(slug, revisions=rounds, revise_run=run.get("log"), revise_usage=run.get("usage"),
                 **({"operator_note_revised": True} if held() else {}))
        ver, rep = mechanical()
        if rep.get("inconclusive"):
            return defer(rep)       # the revision may well have worked; we just cannot tell yet
        r = judge(ver, rep)
        after = blockers(ver, rep)
        if after and after == before:
            journal(event="revision_stalled", task=slug, round=rounds, blockers=sorted(after))
            set_task(slug, stalled={"at_round": rounds, "blockers": sorted(after), "at": now()})
            break
        set_task(slug, stalled=None)
    verdict = r.get("verdict", "reject")
    if held():
        journal(event="operator_hold", task=slug,
                revised=bool((get_task(slug) or {}).get("operator_note_revised")))
        verdict = "revise"
    final = {"accept": "accepted", "revise": "revise", "reject": "rejected"}.get(verdict, "rejected")
    # Three independent gates. Any one of them can withhold acceptance; none of them can grant it alone.
    if final == "accepted" and not rep["ok"]:
        final = "revise"
    if final == "accepted" and not ver.get("passed"):
        final = "revise"
    # `revise` at the cap is not a queue. sweep() will not take it (revisions < MAX is
    # the filter) and the dashboard keeps saying it needs revision. `exhausted` is the
    # terminal state: the budget was spent and the last review did not accept. An accept
    # that an operator note is still holding stays `revise` — that one is waiting on a
    # person, and --reopen is how it comes back.
    if final == "revise" and rounds >= MAX_REVISIONS and r.get("verdict") != "accept":
        final = "exhausted"
        journal(event="revisions_exhausted", task=slug, revisions=rounds, verdict=r.get("verdict"))
    set_task(slug, status=final, finalized_at=now())
    journal(event="final", task=slug, status=final, score=r.get("score"),
            replicated=rep["ok"], verified=ver.get("passed"))
    return slug, final, r.get("score")


# Replication re-runs the brief's own analysis.py with `timeout_min=30, attempts=2`, so a single
# finalize can legitimately spend an hour inside one subprocess. A finalize is therefore not STARTED
# unless the deadline leaves that much room.
#
# Shortening the replication budget to fit a schedule was the obvious alternative and it is wrong:
# `replicate()` records a timeout as `diffs: ["replication timed out"]` with `inconclusive: False` —
# deliberately, because an analysis that cannot finish in half an hour is a real property of the brief.
# Cutting that budget for a scheduling reason would publish a scheduling constraint as a scientific
# verdict about the brief, and send a worker to fix a defect that does not exist. The schedule gives
# way to the measurement, not the other way round.
MIN_LEFT_FOR_FINALIZE_MIN = int(os.environ.get("BIO_MIN_LEFT_FOR_FINALIZE_MIN", "65"))

ORPHAN_AFTER_MIN = int(os.environ.get("BIO_ORPHAN_AFTER_MIN", "60"))
# `revising` and `finalizing` are held by a live finalize() thread, and nothing else ever clears them.
# `running` is held by a live research agent, and is handled by orphan_target() below because where it
# should return to depends on how far the dead run actually got.
ORPHAN_RETURN = {"revising": "revise", "finalizing": "reviewing", "running": None}


def orphan_target(slug, status):
    """Where a stranded task should go back to, or None if this status is not reapable.

    A dead `running` run is the one case that cannot be answered from the status alone. The research
    agent writes `result.json` and runs the verifier itself before it reports, so a run that died after
    that point has finished the science and needs only the gates and the reviewers -- while one that died
    before it has nothing on disk and has to start over. Sending the first back to `pending` would throw
    away a completed analysis and buy a second research agent for a question already answered; sending
    the second to `reviewing` would review an empty directory.

    Measured case: `plm-entropy-vs-population-variation` sat at `running` for 7.5 hours. Its agent hit a
    model quota, restarted on `auto`, wrote a result.json that passes the verifier with 0 critical and 0
    major at 12:34, and was then cut off mid tool-call. Nothing on any path retries `running`, so the
    brief never reached replication or review -- and because the paper layer quotes only briefs with both
    gates green, it silently blocked the paper `protein-ml-evaluation-honesty`.
    """
    if status != "running":
        return ORPHAN_RETURN.get(status)
    # `reviewing` is the status this cycle's own sweep picks up; `pending` is dispatched from scratch.
    return "reviewing" if (BRIEFS / slug / "result.json").exists() else "pending"


def reap_orphaned_statuses(after_min=ORPHAN_AFTER_MIN):
    """Return briefs stuck in a transient status with no process behind them to a retryable one.

    Found live rather than reasoned about: a worker's ESM-2 panel took this box to zero available
    memory, the running cycle was killed mid-flight, and two briefs were left holding transient
    statuses that nothing on any path retries. `plm-variant-ancestry-bias` sat in `revising` with
    `revise_run: None` — the agent call never returned, so the line that records it never ran — and
    `scaffold-split-ai-premium` sat in `finalizing` after its review agent died. `rescue.py` protects
    both statuses by design, and this cycle's own sweep picks up only `reviewing` and `revise`, so
    both would have stayed there indefinitely.

    `revising` returns to `revise` rather than `reviewing`, so the revision count is preserved and the
    brief continues its revision loop instead of restarting it and re-buying the reviews it already has.

    The window is deliberately wide. Nothing updates the task during a long gate run, and a replication
    has legitimately taken 1,476 seconds here, so a tight threshold would reap briefs that are merely
    slow. An hour is far above anything observed and the cost of waiting is one cycle.
    """
    reaped = []
    for t in load_backlog()["tasks"]:
        nxt = orphan_target(t["slug"], t.get("status"))
        if not nxt:
            continue
        age_min = (datetime.now(timezone.utc)
                   - datetime.fromisoformat(t.get("updated_at") or t.get("created_at"))).total_seconds() / 60
        if age_min < after_min or rescue.agent_alive_for(t["slug"]):
            continue
        # Compare-and-set, not a blind write. The status is how a brief is claimed, so taking one back
        # has to be the same kind of operation as taking it: if the brief moved on between the read
        # above and this line, the holder keeps it.
        if not claim_task(t["slug"], (t["status"],), nxt,
                          orphaned={"from": t["status"], "idle_min": round(age_min, 1), "at": now()}):
            journal(event="orphan_reap_lost", task=t["slug"], was=t["status"],
                    now_status=(get_task(t["slug"]) or {}).get("status"))
            continue
        journal(event="orphan_reaped", task=t["slug"], was=t["status"], now=nxt,
                idle_min=round(age_min, 1))
        reaped.append((t["slug"], t["status"], nxt, round(age_min, 1)))
    return reaped


def recheck(slug):
    """Re-run only the mechanical gates and recompute the verdict from the reviews already on file.

    The gates in this repository keep changing — the verifier has gained checks and had false positives
    removed — so a stored `verification.passed: false` can be a record of a bug rather than of a defect.
    Two briefs were stranded in `revise` exactly that way, one of them scored 9 by both reviewers, and a
    full re-finalize would have fixed them only by buying two fresh reviews.

    That would be the wrong trade twice over: it spends model quota re-deciding something no evidence
    has changed about, and under a quota wall the new reviews would come from weaker models than the
    originals, so a brief could lose acceptance because the gates got *better*. The reviews are still
    valid; only the mechanical record was stale. So re-run the cheap deterministic gates and leave the
    reviews alone.
    """
    t = get_task(slug) or {}
    prior = t.get("review_merged") or {}
    if not prior.get("verdict"):
        return slug, t.get("status"), "no prior review to recheck against"
    v = vf.verify(slug)
    set_task(slug, verification={"passed": v.get("passed"), "n_critical_failed": v.get("n_critical_failed"),
                                 "n_major_failed": v.get("n_major_failed")})
    rp_ = rp.replicate(slug)
    # A recheck exists so a brief is never demoted by a change in the machinery rather than in the
    # evidence, and a replication the box killed is exactly that: no evidence either way. Demoting on it
    # would defeat the point of this function, so leave the status alone and let a later sweep retry.
    if rp_.get("inconclusive"):
        journal(event="recheck_deferred", task=slug, reason=rp_.get("infra_failure"))
        set_task(slug, replication_deferred={"at": now(), "why": rp_.get("infra_failure")})
        return slug, t.get("status"), "replication inconclusive; status left unchanged"
    final = {"accept": "accepted", "revise": "revise", "reject": "rejected"}.get(prior["verdict"], "revise")
    if final == "accepted" and not (v.get("passed") and rp_["ok"]):
        final = "revise"
    set_task(slug, status=final, rechecked_at=now())
    journal(event="recheck", task=slug, status=final, verified=v.get("passed"), replicated=rp_["ok"],
            prior_verdict=prior["verdict"], score=prior.get("score"))
    return slug, final, prior.get("score")


class _DaemonPool(cf.ThreadPoolExecutor):
    """A pool whose workers are daemons, so a killed interpreter can leave.

    `daemon` has to be set before the thread starts: a live thread raises
    "cannot set daemon status of active thread". Non-daemon workers are why
    bio-sweep's finalize threads outlived the unit on 2026-10-17 ("Unit process
    remains running after unit stopped") — the SIGTERM handler cannot finish
    while those threads are still inside a replication. This is CPython 3.12's
    `_adjust_thread_count` with that one assignment added.
    """

    def _adjust_thread_count(self):
        import weakref
        from concurrent.futures import thread as _t
        if self._idle_semaphore.acquire(timeout=0):
            return

        def weakref_cb(_, q=self._work_queue):
            q.put(None)

        if len(self._threads) < self._max_workers:
            thread_name = "%s_%d" % (self._thread_name_prefix or self, len(self._threads))
            t = threading.Thread(name=thread_name, target=_t._worker,
                                 args=(weakref.ref(self, weakref_cb),
                                       self._work_queue,
                                       self._initializer,
                                       self._initargs))
            t.daemon = True
            t.start()
            self._threads.add(t)
            _t._threads_queues[t] = self._work_queue


def sweep(workers=2, max_revise=3, deadline_min=None):
    """Clear every brief whose research has already finished. No model research, no planning.

    This is the bookkeeping half of a cycle and it costs minutes, while the research half costs hours.
    They were in one sequence, research first, so nine briefs sat in `reviewing` with finished analyses
    for over an hour while a single 140-minute worker ran — and because the timer is `OnUnitActiveSec`
    on a `oneshot`, the next cycle could not start either. The nominal 20-minute period was really
    2h+ and acceptance was hostage to the slowest analysis in the batch. Splitting it out means a brief
    that is ready to be judged is judged on the next sweep, whatever research is in flight.

    `deadline_min` bounds the wall clock. Without it this loop ends by being KILLED, which is a
    different thing from ending: at 06:00 on 2026-10-17 systemd hit `TimeoutStartSec=90min` on
    bio-sweep.service, SIGTERMed it, and logged `Failed to kill control group ... Invalid argument`
    followed by `Unit process 965751 remains running after unit stopped` — twice. Two finalize threads
    outlived their own service, still holding claims, and the orphan reaper had to clean up after a
    kill that was only necessary because nothing here stopped on its own. A loop that returns releases
    its claims; a loop that is killed abandons them.
    """
    reaped = []
    with stage("orphan reap"):
        reaped = reap_orphaned_statuses()
        for slug, was, nxt, idle in reaped:
            print(f"orphan: {slug} {was} -> {nxt} after {idle:.0f} min idle")
    # An analysis.py whose agent died is not in the agent's process group, so it survives the kill and
    # nothing ever reads its output. It then blocks its own brief's rescue, because rescue correctly
    # refuses to run a second copy of a live analysis. This has to happen before the reap above is of
    # any use to such a brief, and it costs nothing when there is nothing to kill.
    with stage("orphaned-analysis reap"):
        for k in reap_orphaned_analyses():
            print(f"orphaned analysis: killed pid {k['pid']} for {k['slug']} after {k['age_min']:.0f} min")
    deadline = None if deadline_min is None else time.monotonic() + deadline_min * 60
    tasks = load_backlog()["tasks"]
    # `reviewing` is new work. `revise` is work that stopped short of acceptance and, unless it has
    # stalled on the same blockers, deserves another pass — not least because the gates themselves keep
    # improving, so a brief can be held by a verdict the current code would no longer reach.
    # Oldest first, within each class. The backlog is insertion-ordered, which means a brief that has
    # just become ready can outrank one that has been waiting all night: `pathogen-sequencing-capacity-latam`
    # sat in `reviewing` for six hours this morning behind briefs that arrived after it, because a
    # replication costs up to an hour and two workers clear at most two of those per hour. Starvation
    # under load is a scheduling choice, and insertion order is the wrong one.
    def waited_since(t):
        return t.get("updated_at") or t.get("finished_at") or t.get("created_at") or ""

    ready = sorted((t for t in tasks if t.get("status") == "reviewing"), key=waited_since)
    again = sorted((t for t in tasks if t.get("status") == "revise" and not t.get("stalled")
                    and (t.get("revisions") or 0) < MAX_REVISIONS), key=waited_since)
    todo = [t["slug"] for t in ready] + [t["slug"] for t in again[:max_revise]]
    print("finalize:", todo)
    out, skipped = [], []
    # Not `with ThreadPoolExecutor`: its exit waits for the workers, and a SIGTERM that
    # has to wait out a finalize never reaches the finally that journals the kill.
    # Daemon threads are what let the process actually leave. bio-sweep was killed at
    # its timeout and systemd logged "Unit process remains running after unit stopped"
    # because the finalize threads were not daemons and nothing here returned.
    ex = _DaemonPool(max_workers=workers, thread_name_prefix="bio-finalize")
    try:
        futures = {}
        for slug in todo:
            # Submitting everything up front would queue work behind a deadline the queued item cannot
            # see. Each one is submitted only while there is still time, and what is left over is named
            # rather than dropped quietly — a sweep that silently truncates reads like a sweep that
            # found nothing to do.
            if deadline is not None and time.monotonic() + MIN_LEFT_FOR_FINALIZE_MIN * 60 > deadline:
                skipped = todo[todo.index(slug):]
                break
            futures[ex.submit(finalize, slug, deadline)] = slug
        for fut in cf.as_completed(futures):
            try:
                res = fut.result()
            except Exception as e:
                res = (futures[fut], f"error: {type(e).__name__}: {e}", None)
                journal(event="finalize_raised", task=futures[fut], error=f"{type(e).__name__}: {e}",
                        traceback=traceback.format_exc()[-1200:])
            print("final:", res)
            out.append(res)
    finally:
        # wait=False on a kill: the workers are daemons, so the process can exit
        # and the finally above this one can journal the kill. Waiting here is the
        # 90-minute finalize the timeout was trying to stop.
        ex.shutdown(wait=not _KILLED, cancel_futures=_KILLED)
    if skipped:
        print("past the deadline, left for the next sweep:", skipped)
        journal(event="sweep_deadline", skipped=skipped, deadline_min=deadline_min)
    # A brief the other sweeper had already claimed, or one this pass handed straight back, is not work
    # this one did — and publishing on it would commit and deploy for nothing.
    # `revise-not-started` handed the brief back: the agent never ran, so this pass did
    # no revision work worth a commit. Same rule as no-headroom.
    IDLE = ("not-claimed", "past-deadline", "no-headroom", "no-time-to-revise",
            "revise-not-started")
    done = [r for r in out if r and r[1] not in IDLE]
    return {"finalized": done, "reaped": reaped, "skipped": skipped,
            "idle": [r for r in out if r and r[1] in IDLE],
            "changed": bool(done or reaped)}


def tests_line():
    """One line on the state of the regression suite, for the commit message."""
    try:
        d = json.loads((REPO / "runs" / "tests.json").read_text())
    except Exception:
        return "tests: no recorded run"
    if d.get("ok"):
        return f"tests: {d.get('passed')} passed across {d.get('n_suites')} suites"
    return (f"tests: {d.get('failed')} FAILING ({d.get('passed')} passed); "
            f"broken: {', '.join(d.get('broken') or []) or 'unknown'}")


def _coauthor():
    """Trailer on automated commits. BIO_COAUTHOR replaces it without a source edit.

    The previous value is the default so existing history stays attributable the same way.
    """
    return os.environ.get("BIO_COAUTHOR", "Co-Authored-By: Claude Opus 5 <noreply@anthropic.com>")


def lib_porcelain():
    """`git status` of lib/, or empty when git cannot answer. Compared around capability.build."""
    try:
        p = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain", "--", "lib"],
                           capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.TimeoutExpired):
        return ""
    return p.stdout or ""


def capability_reported_change(build_result, before, after):
    """Stage lib/ only when the builder ran and the tree actually moved.

    `capability.build` returns None when there was nothing to build or it touched a
    protected file and reverted. Staging lib/ on that return would publish whoever
    else was editing it — the same leak as adding the whole worktree.
    """
    return build_result is not None and before != after


def publish(n_finalized, deploy=True, include_lib=False):
    """Build the dashboard, commit, push and deploy — serialised, because two processes reach here.

    The commit stages only the paths this loop owns. Adding the whole worktree published
    operator edits and other sessions' files inside automated commits. papers/ belongs
    to the manuscript session; nothing here writes it, so it is not staged. lib/ is
    staged only when capability.build changed it. runs/ is limited to files git already
    tracks, so a new log, lock or alert cannot enter the commit.
    """
    with flock("publish", block=True):
        sh(str(REPO / ".venv/bin/python"), "dashboard/build.py", check=False)
        if (REPO / ".git").exists():
            sh("git", "add", "--", "briefs", "queue",
               "docs/LESSONS.md", "docs/LESSONS_MEASURED.md", check=False)
            sh("git", "add", "-u", "--", "runs", check=False)
            if include_lib:
                sh("git", "add", "--", "lib", check=False)
            sh("git", "commit", "-q", "-m",
               f"cycle {now()}: {n_finalized} finalized\n\n{tests_line()}\n\n{_coauthor()}",
               check=False)
            sh("git", "push", "-q", check=False)
        if deploy:
            sh("bash", "ops/deploy.sh", check=False)


# A rescue started with less than this left would be killed by the tick's own deadline
# and recorded as an analysis that does not finish. rescue() increments rescue_attempts
# on a timeout, so a short budget is a false scientific verdict. Skip instead.
RESCUE_BOUND_S = 20 * 60
# Detached research units live this long past the task budget. The extra twenty minutes
# is the salvage pass dispatch.py may run after the analysis, which the task budget
# itself does not cover. RuntimeMaxSec is what kills the unit; this process does not wait.
RESEARCH_SLACK_MIN = 20


def research_unit(slug):
    """systemd unit name for one brief. Instance names are a subset of the slug alphabet."""
    safe = "".join(ch if ch.isalnum() or ch in "-_" else "-" for ch in slug).strip("-") or "brief"
    return f"bio-research-{safe}"


def research_argv(slug, budget_min):
    """Argv for one detached research worker. This process must not wait on it.

    The cycle used to join every worker in-process, so the slowest 110-150 minute
    analysis sat inside the same oneshot as two sweeps. systemd then killed the whole
    thing at 4h, including the improvement tail that had not started. A transient
    unit does not inherit the cycle service's environment, and cursor-agent is not on
    systemd's default PATH, so WorkingDirectory and PATH are set here. `--collect`
    unloads the unit when it exits; without that, the next tick's start of the same
    name is refused and the brief never retries.
    """
    runtime = f"{int(budget_min) + RESEARCH_SLACK_MIN}min"
    py = str(REPO / ".venv" / "bin" / "python")
    script = str(REPO / "orchestrator" / "dispatch.py")
    home = os.environ.get("HOME") or os.path.expanduser("~")
    env_path = os.environ.get(
        "PATH", f"{home}/.local/bin:{home}/.bun/bin:/usr/local/bin:/usr/bin:/bin")
    agents = os.environ.get("BIO_MAX_AGENTS", "5")
    return [
        "systemd-run", "--user", "--collect",
        f"--unit={research_unit(slug)}",
        "-p", f"RuntimeMaxSec={runtime}",
        "-p", "KillMode=mixed",
        "-p", f"WorkingDirectory={REPO}",
        "-p", f"Environment=PATH={env_path}",
        "-p", f"Environment=HOME={home}",
        "-p", "Environment=PYTHONUNBUFFERED=1",
        "-p", "Environment=BIO_TORCH_THREADS=1",
        "-p", f"Environment=BIO_MAX_AGENTS={agents}",
        py, script, "run", slug,
    ]


def systemd_run_available(run, which=None):
    """False when detached research cannot be started. Callers then run in-process."""
    which = which or shutil.which
    exe = which("systemd-run")
    if not exe:
        return False
    try:
        p = run([exe, "--user", "--version"], capture_output=True, text=True, timeout=15)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return getattr(p, "returncode", 1) == 0


def count_research_units(run=None):
    """How many bio-research-* units are still active, or None if systemd cannot say.

    The tick no longer joins research, so the concurrency cap is this count plus
    has_headroom(). A unit that has exited must not hold a slot.
    """
    run = run or subprocess.run
    try:
        p = run(["systemctl", "--user", "list-units", "bio-research-*",
                 "--no-legend", "--plain", "--state=active,activating"],
                capture_output=True, text=True, timeout=15)
    except (OSError, subprocess.TimeoutExpired):
        return None
    if getattr(p, "returncode", 1) != 0:
        return None
    return sum(1 for line in (getattr(p, "stdout", "") or "").splitlines()
               if line.strip().startswith("bio-research-"))


def _run_one_held(slug, model, timeout_min):
    """In-process research, tracked so a kill returns the brief to pending."""
    prev = (get_task(slug) or {}).get("status") or "pending"
    _hold(slug, prev)
    try:
        return dispatch.run_one(slug, model, timeout_min)
    finally:
        _unhold(slug)


def dispatch_research(slugs, *, workers, run=None, active_units=0, headroom_ok=True, which=None):
    """Start research without waiting for it, unless systemd-run itself is missing.

    `run` is injectable so a test never launches a unit. The cap is active
    bio-research-* units and has_headroom(); the old tick slept until the box
    was free, which is part of how it outlived a 4h timeout. A start that fails
    does not fall back to in-process: that fallback is only for systemd-run
    being unavailable, or one failure would hide a supervisor problem by
    putting the long join back inside this process.
    """
    run = run or subprocess.run
    slugs = list(slugs)
    if not slugs:
        journal(event="research_dispatch", path="none", started=[], skipped=[])
        return {"path": "none", "started": [], "skipped": [], "commands": []}
    if not headroom_ok:
        journal(event="research_dispatch", path="skipped", reason="no-headroom",
                started=[], skipped=slugs)
        return {"path": "skipped", "started": [], "skipped": slugs, "reason": "no-headroom",
                "commands": []}
    room = max(0, int(workers) - int(active_units))
    if room <= 0:
        journal(event="research_dispatch", path="skipped", reason="concurrency",
                active=active_units, workers=workers, started=[], skipped=slugs)
        return {"path": "skipped", "started": [], "skipped": slugs, "reason": "concurrency",
                "commands": []}
    take, leave = slugs[:room], slugs[room:]
    if not systemd_run_available(run, which=which):
        # Joined, and only because there is no supervisor to detach into. Sequential
        # so a SIGTERM on this thread still unwinds the claim; a pool would hide the
        # worker from the handler the way the old sweep did.
        journal(event="research_dispatch", path="in-process", reason="systemd-run unavailable",
                started=list(take), skipped=list(leave))
        for s in take:
            print(json.dumps(_run_one_held(s, None, 45)))
        if leave:
            journal(event="research_skipped_concurrency", skipped=list(leave),
                    active=active_units, workers=workers)
        return {"path": "in-process", "started": list(take), "skipped": list(leave), "commands": []}
    started, failed, commands = [], [], []
    for s in take:
        t = get_task(s) or {}
        budget = int(t.get("budget_min") or 45)
        cmd = research_argv(s, budget)
        commands.append(cmd)
        try:
            p = run(cmd, capture_output=True, text=True, timeout=30)
        except (OSError, subprocess.TimeoutExpired) as e:
            journal(event="research_dispatch_failed", task=s, error=f"{type(e).__name__}: {e}")
            failed.append(s)
            continue
        if getattr(p, "returncode", 1) != 0:
            err = (getattr(p, "stderr", None) or getattr(p, "stdout", None) or "")[-400:]
            journal(event="research_dispatch_failed", task=s, error=err)
            failed.append(s)
            continue
        started.append(s)
        journal(event="research_started", task=s, unit=research_unit(s), budget_min=budget,
                runtime_max=f"{budget + RESEARCH_SLACK_MIN}min")
    skipped = failed + list(leave)
    journal(event="research_dispatch", path="detached", started=started, skipped=skipped,
            active=active_units, workers=workers)
    if leave:
        journal(event="research_skipped_concurrency", skipped=list(leave),
                active=active_units, workers=workers)
    return {"path": "detached", "started": started, "skipped": skipped, "commands": commands}


def _rescue_bounded(deadline, mono):
    """At most two rescues, and none that cannot finish inside the tick's deadline."""
    mono = mono or time.monotonic
    for c in rescue.candidates(limit=2):
        left = RESCUE_BOUND_S if deadline is None else deadline - mono()
        if left < RESCUE_BOUND_S:
            journal(event="cycle_past_deadline", stage="rescue", task=c["slug"],
                    left_s=round(left), need_s=RESCUE_BOUND_S)
            break
        r = rescue.rescue_and_finish(c["slug"], timeout_s=RESCUE_BOUND_S)
        print("rescue:", json.dumps({k: v for k, v in r.items() if k != "log_tail"}))


def run_tick(*, workers, min_pending, no_plan, no_research, deadline_min,
             run=None, active_units=None, headroom_ok=None, mono=None, which=None):
    """One scheduler tick. Does not finalize and does not learn.

    bio-sweep owns finalization (every five minutes, its own flock, its own deadline).
    The two sweep() calls that used to live here ran under the *cycle* flock, so they
    duplicated that work for ~95 minutes each and raced it. Research is detached.
    """
    global _STAGE
    mono = mono or time.monotonic
    deadline = None if deadline_min is None else mono() + deadline_min * 60
    if not _past(deadline, "routing", mono):
        _STAGE = "routing"
        with stage("routing"):
            routing.build()
    if not _past(deadline, "rescue", mono):
        _STAGE = "rescue"
        with stage("rescue"):
            _rescue_bounded(deadline, mono)
    if not no_plan and not _past(deadline, "plan", mono):
        _STAGE = "plan"
        with stage("plan", min_pending=min_pending):
            print("plan: added", plan.ensure(min_pending))
    dispatched = {"path": "none", "started": [], "skipped": [], "commands": []}
    if not no_research and not _past(deadline, "research", mono):
        _STAGE = "research"
        with stage("research"):
            pend = [t["slug"] for t in load_backlog()["tasks"]
                    if t.get("status", "pending") == "pending"]
            print("research:", pend)
            if active_units is None:
                active_units = count_research_units(run)
                if active_units is None:
                    # Cannot see the units already out. Starting more would pile
                    # workers on a box this tick cannot measure, which is the
                    # oversubscription has_headroom() exists to stop.
                    journal(event="research_units_unknown")
                    active_units = workers
            room_head = has_headroom() if headroom_ok is None else bool(headroom_ok)
            dispatched = dispatch_research(
                pend, workers=workers, run=run, active_units=active_units,
                headroom_ok=room_head, which=which)
            print("research path:", dispatched.get("path"), "started:", dispatched.get("started"))
    return dispatched


def run_improve(*, no_learn, no_deploy, deadline_min, mono=None):
    """evaluate → learn → capability → selftest → publish, under the improve flock.

    This is the tail the 4h kill kept from running. It has its own unit
    (TimeoutStartSec=50min) and its own deadline so a long capability build
    cannot take the scheduler tick down with it.
    """
    global _STAGE
    mono = mono or time.monotonic
    deadline = None if deadline_min is None else mono() + deadline_min * 60
    include_lib = False
    with flock("improve") as got:
        if not got:
            print("another improve is running; exiting")
            journal(event="improve_skipped", reason="lock")
            return {"locked": True, "include_lib": False}
        t0 = time.time()
        journal(event="improve_start", deadline_min=deadline_min)
        if not _past(deadline, "evaluate", mono):
            _STAGE = "evaluate"
            with stage("evaluate"):
                ev.main()
        if not no_learn:
            if not _past(deadline, "learn", mono):
                _STAGE = "learn"
                with stage("learn"):
                    sh(str(REPO / ".venv/bin/python"), "orchestrator/learn.py",
                       "--min-briefs", "2", check=False)
            if not _past(deadline, "capability build", mono):
                _STAGE = "capability build"
                before = lib_porcelain()
                built = None
                with stage("capability build"):
                    built = capability.build(min_requests=2)
                include_lib = capability_reported_change(built, before, lib_porcelain())
            if not _past(deadline, "selftest", mono):
                _STAGE = "selftest"
                with stage("selftest"):
                    sh(str(REPO / ".venv/bin/python"), "orchestrator/selftest.py",
                       "--quiet", check=False)
        if not _past(deadline, "publish", mono):
            _STAGE = "publish"
            publish(0, deploy=not no_deploy, include_lib=include_lib)
        journal(event="improve_end", duration_s=round(time.time() - t0), include_lib=include_lib)
        return {"locked": False, "include_lib": include_lib}


def reopen(slug, reason=""):
    """Put a spent brief back in the review queue. revisions returns to 0.

    exhausted (and a revise that has used its budget) is terminal on purpose.
    Coming back is a decision, with a reason in the journal, not a timer.
    """
    t = get_task(slug)
    reason = reason or ""
    if not t:
        journal(event="reopened", task=slug, reason=reason, ok=False, error="unknown task")
        print(f"reopen: no such task {slug}")
        return False
    set_task(slug, revisions=0, status="reviewing", reopened_at=now(), reopen_reason=reason)
    journal(event="reopened", task=slug, reason=reason, ok=True, was=t.get("status"),
            revisions_were=t.get("revisions"))
    print(f"reopen: {slug} {t.get('status')} -> reviewing (revisions 0)")
    return True


def migrate_exhausted():
    """Move every `revise` task already at the revision cap to `exhausted`.

    One-shot. Does not run unless asked, and must not be pointed at the live
    backlog from a test: sweep() never selects these, so without the move they
    stay "Needs revision" on the dashboard forever.
    """
    moved = []
    for t in load_backlog()["tasks"]:
        if t.get("status") != "revise":
            continue
        if int(t.get("revisions") or 0) < MAX_REVISIONS:
            continue
        slug = t["slug"]
        if not claim_task(slug, ("revise",), "exhausted"):
            journal(event="migrate_exhausted_lost", task=slug,
                    status=(get_task(slug) or {}).get("status"))
            continue
        journal(event="revisions_exhausted", task=slug, revisions=t.get("revisions"), via="migrate")
        moved.append(slug)
    return moved


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--min-pending", type=int, default=4)
    ap.add_argument("--no-deploy", action="store_true")
    ap.add_argument("--no-research", action="store_true")
    ap.add_argument("--no-plan", action="store_true")
    ap.add_argument("--no-learn", action="store_true")
    ap.add_argument("--deadline-min", type=int, default=None,
                    help="stop STARTING work after this many minutes and exit cleanly. "
                         "The scheduler tick defaults to 25, under bio-cycle's 40min timeout; "
                         "--improve defaults to 40, under its 50min timeout; --sweep keeps "
                         "going until it is finished unless this is set (the unit passes 75). "
                         "A process that returns gives its claims back. One that is killed does not.")
    ap.add_argument("--sweep", action="store_true",
                    help="finalize every brief whose research has already finished, then publish; "
                         "no planning, no research, no learning. Holds its own lock so it runs while "
                         "a scheduler tick is dispatching research.")
    ap.add_argument("--improve", action="store_true",
                    help="evaluate, learn, capability build, selftest, publish. Own flock, own unit.")
    ap.add_argument("--reopen", metavar="SLUG",
                    help="reset revisions to 0, set status reviewing, journal the reason")
    ap.add_argument("--reason", default="", help="recorded on the reopened journal event")
    ap.add_argument("--migrate-exhausted", action="store_true",
                    help="move revise tasks at the revision cap to exhausted, and journal each")
    ap.add_argument("--recheck", nargs="*", metavar="SLUG",
                    help="re-run the mechanical gates on these briefs (or every stranded one) and stop")
    a = ap.parse_args(argv)
    # The tick's budget is 25 minutes because that is what fits under a 40-minute
    # TimeoutStartSec with room for one stage to overrun. --sweep stays unbounded
    # when the flag is omitted: bio-sweep.service passes 75 itself, and a manual
    # sweep that used to run until it was done must still be able to.
    if a.deadline_min is None and a.improve:
        a.deadline_min = 40
    elif a.deadline_min is None and not a.sweep:
        a.deadline_min = 25

    def body():
        global _STAGE
        if a.recheck is not None:
            _STAGE = "recheck"
            slugs = a.recheck or [t["slug"] for t in load_backlog()["tasks"]
                                  if t.get("status") == "revise" and (t.get("review_merged") or {}).get("verdict")]
            for sl in slugs:
                print("recheck:", json.dumps(recheck(sl)))
            return
        if a.migrate_exhausted:
            _STAGE = "migrate-exhausted"
            moved = migrate_exhausted()
            print(f"migrated {len(moved)} to exhausted: {moved}")
            return
        if a.reopen:
            _STAGE = "reopen"
            reopen(a.reopen, a.reason)
            return
        if a.sweep:
            _STAGE = "sweep"
            with flock("sweep") as got:
                if not got:
                    print("another sweep is running; exiting")
                    return
                t0 = time.time()
                journal(event="sweep_start")
                # One revision per standalone sweep. A revision is a 45-60 minute agent
                # and the sweep does not return until its last finalize does. The
                # scheduler tick does not finalize at all, so this cap is what keeps a
                # brief that just became ready from waiting behind a pile of revisions.
                s = sweep(max_revise=1, deadline_min=a.deadline_min)
                # Every five minutes, so publish only on a real change. An empty sweep used to mean an
                # empty commit and a pointless redeploy — 288 of each a day, which buries the commits that
                # record something and spends a deploy quota on nothing.
                if s["changed"]:
                    publish(len(s["finalized"]), deploy=not a.no_deploy)
                journal(event="sweep_end", n=len(s["finalized"]), reaped=len(s["reaped"]),
                        published=s["changed"], duration_s=round(time.time() - t0),
                        skipped=s.get("skipped") or [], idle=[r[1] for r in s.get("idle") or []])
            return
        if a.improve:
            _STAGE = "improve"
            run_improve(no_learn=a.no_learn, no_deploy=a.no_deploy, deadline_min=a.deadline_min)
            return
        # Scheduler tick. Finalizing lives in --sweep; the improvement tail lives in
        # --improve. Both used to run here, under this flock, with no deadline, and
        # the oneshot was killed at 4h before either could finish.
        _STAGE = "cycle"
        with flock("cycle") as got:
            if not got:
                print("another cycle is running; exiting")
                return
            t0 = time.time()
            journal(event="cycle_start", workers=a.workers, deadline_min=a.deadline_min)
            dispatched = run_tick(workers=a.workers, min_pending=a.min_pending,
                                  no_plan=a.no_plan, no_research=a.no_research,
                                  deadline_min=a.deadline_min)
            journal(event="cycle_end", duration_s=round(time.time() - t0),
                    path=dispatched.get("path"),
                    n_dispatched=len(dispatched.get("started") or []),
                    skipped=dispatched.get("skipped") or [])

    call_guarded(body)


if __name__ == "__main__":
    main()
