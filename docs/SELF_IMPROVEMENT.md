# Designing a research system that improves itself

Written 2026-10-16. This is the architecture for the autonomous loop, and the reasoning behind it. It is
derived from the 2026 evaluation literature on autonomous research agents, which is unusually blunt about
what fails.

## 1. What the evidence says fails

Four findings from the 2026 literature shape every decision below.

1. **LLM judges are weak exactly where we need them.** Meta-evaluations put LLM-judge accuracy below 55%,
   with evidence verification the weakest sub-skill. A review step staffed only by language models is
   therefore close to a coin flip on the thing it exists to check.
2. **"Correct answer, wrong mechanism."** Agents reach plausible results through reasoning that does not
   survive a change of conditions. Checking the output alone cannot detect this.
3. **No metacognitive loop.** Audits of agent trajectories find agents systematically fail to check their
   own conclusions against their own intermediate findings. Overclaiming is among the most common patterns.
4. **The artifacts improve, the process does not.** Current self-improving systems optimise what they
   produce while leaving how they produce it fixed. Making the process improvable is the open problem.

## 2. The response: verification that does not depend on a judge's opinion

The core design decision is that **every check that can be made deterministic, is**. The language-model
reviewer keeps its role, but it is now one of three independent layers, and the only one that can be wrong
in a correlated way with the worker.

| Layer | Mechanism | Catches |
|---|---|---|
| **Deterministic verifier** (`orchestrator/verify.py`) | executable checks over result.json, brief.md and analysis.py | fabricated numbers, impossible statistics, claims with no computation behind them, prose/data mismatch, forking against the preregistration |
| **Replication** (`orchestrator/replicate.py`) | re-runs analysis.py from scratch and diffs every key finding | non-determinism, hidden state, hand-edited results |
| **Adversarial review** (`orchestrator/review.py`) | two models from different families, rubric-scored | interpretation errors, domain mistakes, overclaiming that is still arithmetically consistent |

A brief cannot be accepted if any deterministic check fails, regardless of what the reviewers say. This
inverts the usual arrangement, in which the model's judgement is the gate.

### The deterministic checks

Fourteen, named as they appear in `orchestrator/verify.py` so this list can be audited against the code.
A **critical** failure blocks acceptance whatever any reviewer says; **major** failures are reported and
do not block; **minor** are advisory. Each one exists because something went wrong, and several were
added after a real brief got through the other gates.

**Critical**

- `number_provenance` — every number in `brief.md` must appear in `result.json`. A number in the prose
  that is in no machine-readable field is either a typo or an invention, and both matter. Matching uses
  the half-unit rule: a prose value matches when it is within half a display unit at the precision shown,
  which is exactly the set of values that print as that number under any rounding convention.
- `no_hardcoded_results` — a `key_findings` value that appears as a typed literal in `analysis.py` was
  not computed. Detected by parsing the source, not by regex. Integers stay exempt (a year, a count or
  a threshold in the source is ordinary code — 13 integer findings in this repository match a literal in
  their own `analysis.py` and all 13 are benign), as do the convention constants, which describe a
  method. The third exemption was `abs(v) > 1`, and it was a hole: **a proportion is the most common
  shape of headline finding here and every one of them was exempt**, so a false-cliff rate of `0.2425`
  typed as a literal was indistinguishable from a computed one. The exemption now turns on precision
  rather than magnitude — a value at or below 1 is checked only when it carries three or more decimal
  places, which keeps `0.25` (one over four) and `0.2` out of it. Measured over the 265 numeric key
  findings in this repository the tightened rule flags zero briefs, so it is a free tightening and not
  a new verdict on anything already published.
- `ci_coherence` — intervals must be ordered and must contain their own point estimate.
- `value_ranges` — a percentage outside 0–100, a probability outside 0–1, a correlation outside −1–1.
  It also refuses a `value` that is not a number and a `key_findings` entry with no `n`, because **the
  type is itself a gate and it was not one**: every numeric check in the verifier guards with
  `isinstance(v, (int, float))` and continues otherwise, so a finding written as
  `{"value": "4.89", "n": 10, "ci": "[9.0, 2.0] 95%"}` passed `ci_coherence` with a reversed interval,
  passed `fake_precision`, and passed this check. Quoting a number removed a finding from three
  critical gates. All 265 numeric key findings in this repository are ints or floats and none is a
  bool, so the refusal fails no brief that exists. `n` is refused when absent for the same reason —
  `fake_precision` measures an interval against what `n` supports — while `n == 0` stays legal, since
  zero records found is sometimes the honest answer. `lib/latam/brief.py`, which workers run before
  finishing, refuses the same shapes, so a worker learns it from its own validator rather than from
  the gate.
- `sensitivity_language` — a sensitivity entry with `holds: false` must not be described in words that
  say it passed. Added after the lessons loop caught a brief whose arithmetic was right and whose prose
  said "the same direction" over a computed flag that said otherwise; extended to the brief's sensitivity
  section after a second case where the entry was honest and the paragraph about it was not.
- `result_freshness` — `analysis.py` must not be newer than `result.json`, outside a 120-second grace
  window for a script touched right after the run that wrote the result. Added after a brief whose
  stored numbers came from a version of its code that no longer existed was scored by two reviewers
  before replication revealed it — and then moved from major to critical, because at major it did not
  withhold `passed` and so the two reviews were still bought, which is the one thing it was written to
  prevent. It had no test, which is how that survived. Promoting it demoted no brief: of 24 briefs with
  results, the only two stale ones were already rejected or already failing other critical checks.
  It answers by HASH wherever the capsule carries one: `capsule()` records `analysis_sha256` at the
  moment it stamps the result, so comparing that against the file on disk asks exactly "did this code
  produce these numbers", with no grace window and no way to defeat it by touching the file. The
  modification-time arm remains for briefs written before the capsule recorded it. The same commit also
  added `git_dirty`, because `git_commit` alone was never code identity here: a worker writes
  `analysis.py`, runs it, and the orchestrator commits afterwards, so at stamping time the tree is
  virtually always dirty and the commit named in the capsule predates the script.
- `fake_precision` — an interval implausibly narrow for its stated `n`, which is what iid Wilson
  intervals on hundreds of millions of clustered rows look like, plus a 95% interval of zero width,
  which is not an interval at all. Moved from major to critical for the same reason as
  `result_freshness`, and the reasoning generalises: **a check whose failure is disqualifying and whose
  severity does not withhold `passed` is not a gate, it is a log line.** Of all the defects here this is
  the least reviewable — a reader sees a number and an interval and has no way to recompute either — so
  leaving it to the reviewers was leaving it to nobody. Across 28 briefs holding a result.json it fires
  exactly once and demotes nothing already accepted. Neither arm can fire on correctly-computed
  uncertainty: clustering only ever makes an interval *wider* than the iid binomial minimum, so the only
  ways to come in under half of it are an inflated `n` or a broken interval. The single firing is
  `[0.000000, 0.000000] 95%` on a precision-at-10 of 0, where every bootstrap resample returned the same
  value because resampling 962 items rarely changes a top-10 list — the degenerate-bootstrap trap
  `docs/LESSONS.md` already names. The honest form is a one-sided bound, or the point estimate with the
  bootstrap declared uninformative and why; it is never `[x, x]` labelled 95%.

**Major**

- `prereg_fidelity` — the hash in the capsule must match `prereg.json`, and findings are compared against
  the plan's vocabulary so a metric that appears only in the result is flagged as a possible fork.
- `citations` — every DOI resolved against OpenAlex with its title compared. An outage or an exhausted
  request budget is recorded as *unchecked* and never counted against the brief: "the DOI does not exist"
  and "we could not check" must not collapse into the same answer. A sub-check in the same entry fails
  any `related_work[].authors` that is not a list of non-empty name strings, or whose names look
  truncated: against the OpenAlex record when the DOI verified (a surname cut mid-word, or a name the
  record does not carry), otherwise a lone author token under three letters. An omitted or null field
  passes. On 2026-10-18 it newly failed 3 of 40 briefs (two with comma-joined strings, one naming two
  people who are not authors of the cited paper).
- `source_reality` — each declared data source must correspond to cached API responses that exist on
  disk, so a brief cannot claim a pull it never made.
- `figure_integrity` — figures present, non-trivial in size, and captioned.
- `determinism` — randomness must be seeded, resolved through the abstract syntax tree so a seed reached
  via a module constant and a function default counts, and so the word "bootstrap" in a docstring does not.
- `predictive_rigour` — METHODS.md §3b enforced: a fitted model needs a realistic split and a baseline,
  and a superiority claim needs an interval on the difference or an explicit statement that the
  comparison is unpaired. It distinguishes importing `sklearn.metrics` for an AUC from actually fitting.
- `sensitivity_majority` — when more than half of a brief's own robustness checks report `holds: false`,
  the brief must say so: status `inconclusive`, confidence at or below 0.5, or a statement in the
  limitations or the sensitivity section that the result is not robust. The check does not dictate the
  confidence — that is the reviewers' calibration criterion — only that the failure reach the reader.

**Minor**

- `sensitivity_present` — at least one sensitivity analysis, every entry carrying an explicit boolean
  `holds`.

Every one of these has a regression case in `tests/test_verify.py`, and most of that file is false
positives found in real briefs and fixed: comma-grouped integers read as three numbers, magnitudes
flagged against negative stored values, `SHA-256` parsed as the number 256, taxon keys and date stamps
treated as results, statistical convention constants flagged, and correctly-seeded code called unseeded.
A verifier that blocks correct work gets switched off, so each fix is pinned by a test.

## 3. The improvement loop

The system improves along four tracks, each closing a different feedback loop.

### Track 1: lessons (Reflexion-style episodic memory, but earned)
`orchestrator/learn.py` mines every review, verification report and replication result, clusters recurring
issues, and writes `docs/LESSONS.md`, which every worker reads as part of its contract. A lesson is not
kept because a model wrote it; it is kept because it is **recurrent and predictive**. Each candidate lesson
carries the number of briefs it was raised on and the mean score of those briefs. Lessons that stop
recurring are retired, so the file stays short enough to actually be read.

That retirement rule is right for a mined lesson and wrong for a measured one, which is a distinction the
loop did not originally make. The prompt tells the model to write lessons "only for evidence given
below", and the evidence is mined from reviews and verifier failures — so a lesson earned by *probing*,
with no recurrence count behind it, is not in the evidence and gets dropped on the next run. The API that
answers an unsupported filter with HTTP 200 and the unfiltered set was found by sending it a deliberate
typo, not by a reviewer complaining twice; the one-log noise floor was found by measuring it. **Eleven
hand-authored lessons were one model run from silent deletion**, which is the same shape as everything in
Track 9 and Track 11: a loop quietly discarding work while reporting success.

So `docs/LESSONS_MEASURED.md` holds the hand-authored lessons, each carrying the measurement that
established it, and `learn.py` appends it to `docs/LESSONS.md` verbatim after the model writes the mined
section. Workers still read one file. Composition is idempotent, so a model echoing a previous copy back
cannot duplicate it; a compose that loses the section is treated as a failed learn run and the previous
file is restored; and the file is in `capability.PROTECTED`, so no autonomous agent may write it either.
The general rule: **what a loop may rewrite and what a loop may delete are different permissions**, and
knowledge that cost a measurement to get should only be removable by hand.

### Track 2: capability growth (a skill library)
When a worker cannot do something because a tool is missing, it records the gap in
`result.json.capability_gaps`. `orchestrator/capability.py` collects gaps, and a builder agent implements
the missing helper in `lib/`, with tests, as a normal reviewed change. The research system therefore grows
its own instrument set instead of repeatedly working around the same hole.

### Track 3: meta-evaluation (measuring whether any of this works)
`orchestrator/evaluate.py` computes, over the whole journal:
- score trend over time, with a bootstrap interval, so "is it improving" is answerable;
- per-model, per-role performance, so routing can be based on evidence rather than preference;
- **reviewer reliability**: inter-reviewer agreement, and agreement between reviewer verdicts and the
  deterministic verifier. Given the sub-55% judge accuracy finding, the reviewers are themselves on trial;
- **calibration**: whether worker-stated confidence predicts review score and replication success. A
  well-calibrated worker's confidence should correlate with outcomes; if it does not, the confidence field
  is decoration.

### Track 4: process modification (the part most systems skip)
The loop may propose changes to its own process: edits to `AGENTS.md`, to the rubric, to the model chains.
These are written as a diff plus a justification citing the evidence that motivated it, committed to git so
every process change is attributable and reversible. The contract itself is versioned, so a score trend can
be read against the process version that produced it.

### Track 5: measured model routing

`orchestrator/routing.py` replaces the hand-written model preference in `common.MODEL_CHAINS` with the
measured one. Every brief records the model that produced it and the score two independent reviewers gave
it, so the question "which model writes better briefs" is already answered in the backlog and does not
need guessing. Research models are ranked on mean merged review score **discounted by the share of runs
that timed out or were blocked by the verifier** — a model that writes an 8-scoring brief half the time
and burns the budget the other half is not better than one that reliably writes a 7. `common.chain_for()`
reads the result; `MODEL_CHAINS` remains the safety net, and routing may only *reorder* its members,
never introduce a model the repository was not set up to use.

The first measurements made the discount necessary rather than theoretical. Over 12 runs
`claude-opus-5-thinking-high` averaged 8.06 and was killed at the wall clock once; over 8 runs
`grok-4.7-xhigh` averaged 5.5, was killed on **five of eight**, and took 70% longer per run. Raw score
alone understates that gap badly.

Exploration is deliberate but cheap: the best measured model goes first and untried models go
**second**. An earlier version put untried models at the very front, which would have demoted a 12-run
model averaging 8.06 below two models with no record at all. A chain is only consumed past its head when
the leader is out of quota or fails, so second place costs nothing while the best model is reachable and
explores by itself exactly when it is not.

**One candidate metric was built, measured and thrown away**, and it is worth recording why. Reviewers
were initially ranked on "agreement with the deterministic verifier": a reviewer was scored correct when
it accepted a brief the verifier had passed. That rewards accepting everything. The most lenient reviewer
of the four — mean score 8.4, score spread 0.89 — came out top, and it was top *because* it was lenient.
The metric measured leniency and called it calibration, and a review chain ordered by it would have
systematically promoted the reviewer least likely to catch anything. Reviewer statistics are now reported
descriptively and explicitly **not** used to order the chain: mean score given is leniency, score spread
near zero means the reviewer carries little information whatever its mean, and distance from the
co-reviewer is disagreement, which says nothing about which of the two was right. The configured review
order stands until a real quality signal exists.

### Track 6: recovering work instead of repeating it

`orchestrator/rescue.py` closes a loop that was silently throwing away most of a failed run. The salvage
path in `dispatch.py` could only rescue a run whose `result.json` already validated, which left the
commoner failure untouched: a worker killed while its analysis was still running, leaving a complete
analysis script and no result at all.

Nothing about that needs a model. The script is written, its inputs are cached, and running it is pure
CPU. Measured on 2026-10-17: `antiparasitic-frequent-hitters` was killed at its 45-minute budget and
finished headless in **54 seconds**, then passed all 15 verifier checks including number provenance on
111 prose numbers — the re-run reproduced the numbers the worker had already written into its brief.
`repurposing-structural-similarity` was killed twice, at 45 and at 90 minutes. The wall clock in each case
had gone to API paging and model turns, not to computation.

Rescue refuses to run when a worker (or an earlier rescue) is already touching the slug, refuses any
brief whose status is published or under review, and copies any existing `result.json` aside first — a
re-run that overwrote numbers two reviewers had already scored would recreate the exact defect that got
`citizen-science-share` rejected.

### Track 7: not stranding work, and not re-deciding settled work

Revision was capped at one round. A brief that still failed a gate after it simply sat in `revise`
forever, because nothing retried it. Two were stranded there by a **stale verification record** — written
before a verifier false positive was fixed — and one of them had been scored 9 by both reviewers. The
gates in this repository keep changing, so a stored failure can be a record of a bug rather than of a
defect.

`finalize()` now revises up to `BIO_MAX_REVISIONS` (default 2) and stops the moment a round leaves the
*blocking set* unchanged. That comparison is the useful signal: a revision that changes which check is
failing has made progress and earns another round, while one that leaves the same check failing will not
do better on a third attempt. Stalling is journalled and recorded on the task, so the cycle's sweep
knows not to pick it up again.

`cycle.py --recheck` handles the other half: it re-runs only the deterministic gates and recomputes the
verdict from the reviews **already on file**. A full re-finalize would buy two fresh reviews to
re-decide something about which no evidence has changed — and under a quota wall those reviews come from
weaker models than the originals, so a brief could lose its acceptance because the gates got *better*.
The reviews stay valid; only the mechanical record was stale.

A third stranding path showed up only once the box ran out of memory. `revising` and `finalizing` are
transient statuses held by a live `finalize()` thread, and when that process is killed the brief keeps
the status forever: `rescue.py` protects both by design, and the cycle's sweep picks up only `reviewing`
and `revise`. Two briefs were stranded exactly so — one in `revising` with `revise_run: None`, because
the agent call never returned and the line that records it never ran, and one in `finalizing` after its
review agent died. `reap_orphaned_statuses()` now runs at the top of every cycle and returns a brief
with no process behind it to a retryable status: `revising` to `revise`, which **preserves the revision
count** so the loop continues instead of restarting and re-buying the reviews it already has, and
`finalizing` to `reviewing`. The idle window is an hour, far wider than it looks like it needs to be,
because nothing updates a task during a long gate run and a replication has legitimately taken 1,476
seconds here — a tight threshold would reap briefs that are merely slow, and the cost of waiting one
more cycle is nothing.

The same reasoning constrains concurrency. `has_headroom()` guarded disk, memory and the live-agent
count, but not CPU load, and the box reached a load average of 8.65 on four cores with six workers live.
Starting another worker there does not add throughput: it slows every running analysis so that they all
approach their wall clocks together, which is precisely the failure Track 6 exists to clean up after.
Headroom now also requires the load average to be under 1.75x the core count — generous, because a
worker spends most of its life waiting on a model rather than on CPU, so it bites only when several
analyses are genuinely computing at once.

### Track 8: an infrastructure failure must never be reported as a scientific one

A gate that cannot tell "your numbers are wrong" from "we could not find out" produces the most
expensive kind of false accusation, because the system acts on it with full confidence.

`replicate()` recorded every non-zero exit as the diff `analysis.py failed or produced no result.json`.
That string reaches two places: the reviewers, as a reproducibility defect, and the revising worker, as
an instruction to go and fix it. Neither is true when the box simply ran out of memory. One worker's
protein-language-model panel took this machine to zero available memory and 3 GB of swap, and a
replication started into that is killed outright — so a brief whose numbers reproduce perfectly would be
sent to hunt a bug that is not in its code, and because the blocking set would not change between
rounds, stall after two wasted revisions and sit there.

So `replicate()` now distinguishes the two and the pipeline respects the distinction:

- A kill (`SIGKILL`/`SIGTERM`, as a negative code or 128+n) **with no Python traceback** is an
  infrastructure failure. It sets `inconclusive: true` and records `infra_failure`, and it appends
  **nothing** to `diffs`. If a traceback is present the script had already raised, so the code failure is
  the real one and takes precedence — that direction matters more than the other, since excusing a
  genuine error would let an irreproducible brief through.
- It waits, briefly and boundedly, for memory before starting at all, and retries once after a kill.
- A timeout stays a diff. How long an analysis takes is a property of the analysis.
- `finalize()` and `recheck()` **defer** on an inconclusive replication: no reviews, no revision round,
  no status change beyond putting the brief back at `reviewing`, which is the status the cycle's own
  sweep re-picks up when the box is quieter. `blockers()` excludes it too, so stall detection is not
  confused by a machine failure. Deferral is journalled as `finalize_deferred` with the memory reading,
  so it is never silent.

A cgroup memory cap was the obvious alternative and is the wrong tool here: `systemd-run --user --scope
-p MemoryMax=200M -p MemorySwapMax=0` on this kernel produced 277,465 OOM events with `oom_kill 0` — the
process livelocked in reclaim instead of dying, which is worse than no limit at all. Detecting the kill
is cheap and correct; preventing it with a cap is neither.

### A fourth gate: evidence found outside the automated ones

The three gates are deterministic verification, independent replication, and two adversarial reviews.
All three can miss the same class of thing: a **domain** error that is internally consistent. A brief
comparing AlphaFold cavities with experimental ones reported a mean displacement of 24.82 A and
near-zero lining overlap — reproducible, internally coherent, and an artifact, because the analysis
never restricted the experimental structure to a chain and so compared a predicted monomer with a
crystallised assembly. The verifier cannot see that, replication reproduces it faithfully, and the
reviewers reachable under the quota wall have a score spread of 0.76, meaning they barely discriminate.

So a task may carry an `operator_note`: a defect established by measurement outside the gates, recorded
with the evidence that established it. It is handed to the revision with the authority of the verifier —
it is a measurement, not an opinion — and a brief carrying one cannot be accepted whatever the gates and
reviewers say. The hold earns exactly one revision pass and is then cleared deliberately
(`operator_note_cleared`), because a defect found by hand is confirmed fixed by hand. Every note and
every hold is in the backlog and the journal, so this is an auditable intervention rather than a quiet
override: it can only ever *withhold* acceptance, never grant it.

### Track 9: shared state needs a lock around the read, and a claim instead of a write

Two processes cooperating through a JSON file is the cheapest coordination there is, and it was wrong in
the two ways that are hardest to see, because neither raises anything.

**The lost update.** `set_task` read the backlog, changed one task, and wrote the whole document — with
the lock held only around the write. Two writers touching *different* tasks therefore both rebuilt the
entire file from the same snapshot, and the later write silently discarded the earlier one's fields. The
cycle finalizes two briefs concurrently while dispatching four research workers, and every one of them
calls `set_task`, so this was not a corner case. Measured on the old code: **24 concurrent updates
across 12 threads landed 13 and lost 11.** The symptom was briefs stranded in a transient status that no
path retried — which is to say, Track 7's orphan reaper was cleaning up after this race and I had
diagnosed it as killed processes. A reaper that quietly repairs a corruption also hides it. The fix is
`update_backlog(mutate)`: read, mutate and write inside one lock, with `save_backlog` left only for the
caller that legitimately replaces the whole document.

**The claim.** Once two loops sweep the same queue, "set the status to `finalizing`" is not a claim — both
see `reviewing`, both write `finalizing`, and the brief is verified, replicated and reviewed twice to
reach one verdict, at two reviewers' worth of quota. `claim_task(slug, expect, status)` is a
compare-and-set under the same lock, so the transition itself is the claim and exactly one writer wins
it. `finalize()` now does nothing at all if it loses — not even a verification — and the test asserts
that, because a loser that still runs the cheap gates is the version of this bug that looks fixed.

The general rule: **state shared between loops needs the lock around the read-modify-write, and a
transition that can be won rather than a field that can be set.** Anything less is a race whose only
symptom is work that quietly disappears.

### Track 10: a cheap stage must never queue behind an expensive one

A cycle did two unrelated things in one sequence: research, which costs hours of model time, and
judging, which costs minutes of deterministic checks. Research came first.

The consequence was visible in the queue and I had been reading it as normal: **nine briefs sat in
`reviewing` with finished analyses, one of them for over an hour, while a single 140-minute worker
ran.** And because the timer is `OnUnitActiveSec` on a `oneshot` unit, the next cycle could not start
until the current one exited — so a nominal 20-minute period was really 2h+, and the acceptance of every
finished brief was hostage to the slowest analysis in the batch. Nothing had failed; the throughput was
simply bounded by the wrong thing.

The sweep — reap orphans, then verify → replicate → review → revise anything whose research is done — is
now a function, called both before and after research inside a full cycle, and reachable on its own as
`cycle.py --sweep` under its own lock. As `bio-sweep` every 5 minutes it means a brief that is ready to be
judged is judged on the next sweep, whatever research is in flight. On its first run it reaped two briefs
stranded 157 and 144 minutes and began clearing the queue.

Two things had to be true before that was safe, and both are Track 9: the claim, so the two sweepers
cannot take the same brief, and a headroom wait on the revision path — `run_agent` does not enforce the
agent cap, every caller must, and `finalize` never did, which was survivable only while the research
loop was the one thing starting agents.

### Track 11: a swallowed exception is a decision about control flow, never a decision to forget

The question generator stopped working for twelve hours and every indicator said the system was healthy.

`plan.ensure()` is called each cycle and tops the pending queue up to ten. Three consecutive plan runs
completed with `ok=True`, exit 0, no timeout — and added **zero** questions, while the pending backlog
drained to three. The journal held no record of it at all, because both failure paths in `propose()`
ended in `print(...)` and `return []`, and a `print` from a `oneshot` service goes to a stdout that no
dashboard, no learner and no journal reader ever looks at. The loop was not broken. It was silent, which
is worse, because a broken loop shows up as a stalled queue within one period.

The bug underneath was a greedy regex: `re.search(r"\[.*\]", txt, re.S)` runs from the **first** `[`
in the reply to the **last** `]` anywhere in it. One bracket in the surrounding prose — a `[1]` citation
marker, a bracketed aside — swallows the proposal array along with everything after it, and the parse
fails. Replies like that are not unusual; they are what a model writes when it explains itself. The
extractor now collects every fenced block and every *balanced* top-level `[...]`, tries them longest
first, and takes the first that parses to a list of objects.

Two more defects were in the same twenty lines. The slug was normalised **after** the duplicate test, so
a proposal of `A_Question` cleared a check against an existing `a-question` and was appended as a second
task with the same slug — and `get_task`, `set_task` and `claim_task` all match the first hit, so one of
the pair becomes permanently unreachable: a brief that can never be dispatched, finalized or reaped. And
it wrote the whole backlog with `save_backlog` after a fifteen-minute model call, which with a
five-minute sweep running is Track 9's lost update by another route.

So: `except Exception: print(...)` is now `with stage(name)`, which prints *and* journals
`stage_failed` with the stage, the exception and the traceback. Seven of those paths existed in
`cycle.py` — routing, both reapers, rescue, plan, evaluate, learn, capability build — each one a place
where the cycle would carry on looking healthy while a stage did nothing. Deciding not to stop is
correct for an optional stage. Deciding not to record is never correct, and the test asserts both
directions: a failing stage does not propagate, and a succeeding stage journals nothing.

### The loops that run these tracks

Four independent systemd user timers, kept separate so a slow loop never blocks a cheap one:

| loop | period | what it does |
|---|---|---|
| `bio-cycle` | 20 min | plan → research → sweep → learn → dashboard → deploy |
| `bio-sweep` | 5 min | verify → replicate → review → revise any brief whose research has finished; its own lock, so judging never waits on a 140-minute analysis |
| `bio-rescue` | 15 min | re-run the analysis of any run killed at its wall clock; **costs no model quota** |
| `bio-warm` | 30 min | fill the data and compute caches the pending backlog is about to need |

`orchestrator/warm.py` exists because of the same measurement. Workers were spending their budget paging
bioactivity records, resolving accessions and running protein language model forward passes — all
cacheable, none of it needing a model, and all of it repeated by the next worker to touch the same
proteins. Warming runs at `nice 10`, checks the load average and live-agent count between jobs, and skips
rather than competing: an ESM-2 forward pass goes from about 0.5 s alone to about 10 s under contention,
so a warm job that ignored live work would make the system slower, not faster.

### Track 12: a loop must end by returning, and a refusal must actually refuse

Track 10 split the sweep out so that judging would not queue behind research. Running it revealed two
ways a loop can look alive while doing the opposite of its job, both found by reading the systemd
journal for a unit I had assumed was working.

**A killed loop abandons its claims.** `bio-sweep.service` is a `Type=oneshot` on a five-minute timer
with `TimeoutStartSec=90min`. At 06:00 on 2026-10-17 it hit that timeout, and systemd logged
`Failed to kill control group ... Invalid argument` followed twice by
`Unit process ... remains running after unit stopped`. Two `finalize()` threads outlived their own
service, each holding a brief in a transient status. The orphan-status reaper of Track 7 recovers
those sixty minutes later — so it had not been cleaning up after the OOM killer it was written for, it
had been cleaning up after a *scheduled* kill that happened only because nothing in the loop stopped
on its own.

`sweep()` now takes `--deadline-min`, stops **starting** finalizes once the deadline is near, exits,
and journals the briefs it left (`sweep_deadline`) — a loop that silently truncates reads exactly like
a loop that found nothing to do. `TimeoutStartSec` is 2h against a 75-minute deadline, so the kill path
should not be reached at all.

The deadline has to leave room for the longest stage a finalize can start, which is replication: a
brief's own `analysis.py`, re-run with `timeout_min=30, attempts=2`. The tempting alternative was to
shorten that budget so more briefs fit in a pass, and it is wrong for a Track 8 reason:
`replicate()` records a timeout as `diffs: ["replication timed out"]` with `inconclusive: False`,
deliberately, because an analysis that cannot finish in half an hour is a real property of the brief.
Cutting the budget for a scheduling reason would publish a scheduling constraint as a verdict about the
science and send a worker to fix a defect that does not exist. The schedule gives way to the
measurement, never the other way round.

**A bounded wait that proceeds anyway is a delay, not backpressure.** The headroom wait Track 10 added
to the revision path was bounded at ten minutes and then dispatched regardless — written as a kindness
to a brief whose gates were already paid for. Measured at 07:10 on 2026-10-17: six briefs holding
`revising` against three live agents, load 9.3 on four cores, 1.5 GB available against the 1.8 GB floor
`has_headroom()` exists to defend. Every one had waited out its bound and started anyway, which is how
a cap of five agents produced six.

It now hands the brief back to `revise` and returns. The queue is what makes refusing safe: the next
sweep is five minutes away and the gate results are already recorded on the task. Two details make
that a refusal rather than a livelock — the revision count is incremented *after* the wait succeeds,
so a postponement no longer charges one of `MAX_REVISIONS` for a round that never ran; and the release
is a compare-and-set out of the transient status (Track 9), so a postponing process cannot stomp
whatever has claimed the brief since.

**Starvation is a scheduling choice.** With judging bounded by an hour-long replication and two
workers, the order of the queue decides who waits.
`pathogen-sequencing-capacity-latam` finished its research at 01:15 and was still `reviewing` at
07:10, six hours behind briefs that became ready after it, because the backlog is insertion-ordered.
Both classes are now sorted oldest-first, `reviewing` still ahead of `revise`.

And the whole investigation needed `PYTHONUNBUFFERED=1`, now set on all four units. `cycle.py` prints
the list it is about to finalize and the outcome of each, and none of it reached the journal until the
process exited, because stdout to a pipe is block-buffered. For seventy minutes the only way to see
what the running sweep was doing was to read `/proc` for its children. A loop whose operational output
appears only once it is over is not observable while it matters.

### Track 13: the primitives that produce every number need the same scepticism as the sources

Track 8 is about an API returning an infrastructure condition dressed as a fact. The same failure lives
one layer in, in our own code. `lib/biotech/stats.py` is where every brief's uncertainty comes from, and
until 2026-10-17 not one of its functions validated its own arguments. On `k=5, n=20`:
`wilson_ci(conf=1.5)` returned `(0.0, 1.0)` labelled "Wilson score 150% CI"; `conf=0.0` returned
`(0.25, 0.25)`, a **zero-width** interval of exactly the shape `verify.check_fake_precision` was just
promoted to fail as critical; `conf=0.999999` was labelled "99% CI" by `int()` truncation;
`bootstrap_ci(n_boot=0)` returned `(nan, nan)` with a note blaming the caller's statistic for a
condition the caller created; `permutation_test(n_perm=0)` returned `p_value: 1.0`; and
`benjamini_hochberg(alpha=1.5)` rejected every hypothesis it was given, which is how a scan of 200
targets returns one finding per target.

The mechanism behind the interval cases is worth internalising: `norm.ppf(1.25)` is NaN, and every NaN
comparison is False, so `max(0.0, NaN)` is `0.0` and `min(1.0, NaN)` is `1.0`. The two clamps that
exist to keep a Wilson interval inside `[0, 1]` silently widened it to the entire support. **A clamp is
not a validation; it is a way of losing the evidence that something went wrong.**

All of them now raise `ValueError` naming the parameter and the value, with the boundary left open
where it is meaningful (`n_boot=1` is useless but legitimate). The general rule for this repository:
a library function that will be called by an autonomous worker must refuse an argument it cannot
honour, because the worker has no reviewer standing behind it to notice that "150% CI" is not a thing.

### Track 14: a reviewer's own claim about itself is not a measurement either

Track 1 says a language model cannot be relied on to verify evidence, which is why the verifier is
deterministic. `orchestrator/review.py` then had three places where a model's claim about its own
review was taken at face value, and the module had no tests at all.

**The score was the reviewer's, not the rubric's.** `review()` recomputed the score from the five
rubric fields, clamping each to 0–2 — but only `if isinstance(rv.get("rubric"), dict)`. A reviewer that
wrote `"score": 99` and no rubric had that number carried straight into `if rv["score"] >= 8`, which is
the line that sets `verdict: "accept"`. The whole reason the rubric has five fields is so the number
can be *derived*; a review with no usable rubric now scores zero and says so, and its prose is still
passed to the revision prompt because the issues may be worth reading.

**Only the first reviewer's verdict could reject.** The merge rule read
`elif merged["critical"] and "reject" in (r1["verdict"],)`. A second reviewer that rejected on a
critical issue was downgraded to `revise` whenever the first said `revise` — the stricter of two
adversarial reviews overruled by the milder, and the outcome depending on which model happened to run
first. Both verdicts now decide it, and a test asserts the verdict is the same in either order.

**One review of two could accept.** When a reviewer returned no valid JSON — usually quota — the merged
score was one model's score alone, and a perfect ten from one model accepted the brief. Acceptance now
requires the number of reviews that were asked for, and `withheld` records why it was held back. This
is the same principle as the OpenAlex title check: a gate that could not run has not passed.

That change needed a matching one in `finalize`, or it would have been a regression dressed as a fix:
a withheld acceptance comes back as `revise`, which would have sent a 45–60 minute revision agent to
fix a brief whose only problem is that a reviewer failed. It now defers to `reviewing` for a later
sweep, exactly as Track 8's inconclusive replication does, bounded at three deferrals — after which the
brief says it needs a reviewer model rather than a revision, instead of bouncing between two statuses
for ever and buying one review each time.

### Track 15: what two rounds of adversarial repair actually found

Five capabilities were built from reported gaps, broken into by an independent reviewer, repaired,
broken into again, and repaired again. Ten agents per round. The second round's verdicts: four of five
`safe_to_commit`, **zero** residual defects still broken, **zero** weakened assertions, **zero**
circular tests — against six, nine and seven *new* minor findings per module, which is what an
adversarial pass looks like when it is working.

Three things are worth keeping from how it went.

**The reviewers earned their keep by probing the siblings of what they were sent to check.** The
ChEMBL reviewer was given a list of classification defects and came back with the one wrong-number risk
in the module: `self.truncated` is overwritten by the assay pull inside `activities_with_assay`, and
three live briefs call it. That was outside its assignment, pre-existing, and the most valuable thing
it said.

**Mutation testing is how "the test has teeth" stops being a claim.** Each confirming agent reverted
each fix in a *copy* of the module, loaded the copy under the real module name, and ran the unmodified
suite against it, requiring the named test to fail and no others. One reported, unprompted, that its
own rewritten coverage test was "not independent of the implementation" — it re-implements the module's
own rule over a different field — and then attacked that gap with a genuinely independent scan to show
the exposure is theoretical today. A reviewer volunteering the limit of its own evidence is the
behaviour this structure is for.

**The one `safe_to_commit: False` was a guard added in the previous round failing open** (see the
measured lesson of that name). Which is the argument for the second round: the first round's repair
introduced it, the first round's reviewer never saw it, and nothing in the deterministic layer could
have caught a guard that evaluates to "no problem".

What it cost: 3.08 million subagent tokens and 1,049 tool calls across the two rounds, for five
capabilities, 34 defects fixed, and 125 test checks over 7,572 lines. What it did not buy: the five
modules' remaining minor findings are recorded in their docstrings rather than fixed, because the
return per round is visibly falling — round one found headline defects that inverted conclusions, round
two found a failed-open guard, and round three would find docstring numbers that drift with new
submissions.

## 4. Guard rails on self-modification

Self-improvement is also how a system drifts into optimising its own scoreboard. Four constraints:

- **The verifier is not self-modifiable.** `orchestrator/verify.py` and `lib/latam/brief.py` are excluded
  from the capability and process-modification tracks. A system that can relax its own checks has no checks.
- **Acceptance thresholds are fixed in the repository**, not in the learned state.
- **Every process change is a git commit** with its justification, so a reviewer can see what the system
  changed about itself and why.
- **Lessons are additive guidance, never a relaxation.** A lesson may tell a worker to do more; it may not
  tell it to skip a requirement.

**The guard cannot depend on the state of the index, and it no longer does.** It was enforced with
`git status --porcelain <protected paths>`, while `bio-sweep` commits with `git add -A` every five
minutes. A commit landing between the builder's edit and the check — or a builder that committed, which
it is told not to do and nothing stopped — made `git status` clean, so the guard saw nothing and let the
modification stand; and `git checkout --` would then have restored the *committed* modification. Every
protected file is now hashed before the builder runs and compared afterwards, and a violation is
reverted from the recorded bytes. `tests/test_capability.py` asserts the detection with
`subprocess.check_output` replaced by something that raises, so the hash path is proved to need no git
at all.

**What is protected is now the whole of `orchestrator/`**, plus `lib/latam/brief.py`, `AGENTS.md`,
`docs/METHODS.md`, `docs/CONTRACT.md`, `docs/SELF_IMPROVEMENT.md` and `docs/LESSONS_MEASURED.md` — 20
files, generated by globbing the directory rather than enumerated. An enumerated list left every new
gate unprotected on the day it was written: the sweep's deadline, the orphan reaper, the claim, the
model routing and the review merge were all added after the list and none of them was on it. The
builder may write only in `lib/` and `tests/`, so any orchestrator file it touches is a violation by
definition.
## 5. Why this is measurable

The point of Track 3 is that this document makes a falsifiable claim: that mean review score, replication
rate and verifier pass rate rise over process versions. The dashboard shows those series directly. If they
are flat, the loop is decoration and should be said to be decoration.
