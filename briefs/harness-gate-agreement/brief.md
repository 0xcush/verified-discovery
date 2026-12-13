# What the review gate of this system actually does

**Status:** completed · **Exploratory:** yes · **Pre-registered:** no · **Confidence:** 0.5

## Question

This system decides whether a research brief is acceptable using three gates in a fixed order of
authority: a deterministic verifier that executes checks over the result, the prose and the analysis
code; an independent replication that re-runs the code and diffs every key finding; and two model
reviewers who score five dimensions at 0–2 each. The first two bind. The third advises.

This brief measures the third gate on the system's own record. It asks four things: how often the review
gate fails outright and what its failures changed; how far two reviewers from different model families
agree once failures are excluded; whether a worker's self-assessed confidence is detectably related to
reviewer score; and whether a reviewer scores its own research model's work higher.

**This analysis is exploratory and says so.** The question was fixed after the data existed, so there is
no `prereg.json`, and writing one now would backfill a plan that never guided anything.

## Revision notes

The first version of this brief reported that two reviewers of one brief disagree by a mean of 1.70
rubric points, by four or more on 12% of briefs, and by 9 of 10 at worst. **All of those numbers were an
artefact.** When a reviewer produces no valid JSON, `orchestrator/review.py` writes a placeholder record
with a score of 0 and a verdict of reject, flagged `invalid: true`. The analysis read every integer score
without checking that flag, so four crashed reviews were averaged in as real rejections — and they were
every disagreement of four points or more in the corpus, including both "9 of 10" cases. An adversarial
review of the paper built on this brief caught it.

The production merge in `review.py` made the identical mistake, and that one changed outcomes. Scores are
now read through `paper.evidence.usable_score`, the single definition every consumer in the repository
shares, which treats an invalid review as absent rather than as zero.

The same review found three further errors, all corrected here: the original claimed the selection of
briefs by the mechanical gates made the agreement figure an upper bound, which the data contradict; it
withheld intervals from κ and from the confidence correlation because they were wide, which is a reason
to report them; and it described a Pearson sensitivity analysis that the code never computed.

## Why it matters for Latin America

The practical case for an autonomous pipeline in a region with little research funding is throughput:
questions no funded group will ask get asked anyway. That case holds only if the output can be trusted
without someone being paid to read it, so the trustworthiness of the gates is the proposition rather than
an implementation detail. A gate that quietly converts an infrastructure failure into a scientific
verdict is worse than no gate, because its output looks like judgement.

## Data

The corpus is this repository at tag `snapshot-2026-10-17-pause`: 39 briefs with a `result.json`, read
with their verifier record, replication record and reviews, together with each task's research model and
merged review record from the orchestrator backlog. This brief excludes itself.

There are 67 review records. 4 are reviewer failures, leaving 29 briefs with two valid reviews. All 29 of
those pairs come from two different model families, so no agreement figure here is two samples of one
model agreeing with itself.

## Method

Every interval resamples the **brief**, not the review: two reviews of one brief see the same artefact and
are not independent observations. Proportions carry Wilson score intervals; means and correlations carry
bootstrap intervals over briefs at 5,000 resamples and seed 7.

Verdict agreement is chance-corrected with **Scott's π** (Fleiss' κ for two raters), using verdicts pooled
over both review slots. Cohen's κ assumes the same two raters throughout; here a "rater" is a file slot
and the model in it changes from brief to brief, so a per-slot marginal belongs to no reviewer.

The confidence correlation is reported with its interval and with the smallest effect this sample could
detect. The rubric's *calibration* dimension partly scores the stated confidence itself, so the
correlation is repeated with that dimension removed from the reviewer score.

Self-preference is tested within briefs: where one brief received one review from its own research model
and one from another model, the difference is taken on the same artefact, which removes brief quality as a
confounder.

## Results

**The review gate fails outright on 5.9701% of its records** ([2.3459, 14.3695], n = 67), and its
failures changed outcomes. In **2** of the 4 briefs with a crashed reviewer, the merged verdict is reject
although every valid review scored the brief at or above the accept threshold:
`antiparasitic-frequent-hitters` and `pubchem-chembl-activity-concordance`. The rejection came from the
placeholder zero. Those briefs were rejected by an infrastructure failure, not by a reviewer.

**Once failures are excluded, the two reviewers mostly agree on scores.** Mean absolute disagreement is
**0.7931** rubric points ([0.5517, 1.0345], n = 29) on a 0–10 scale. The scores differ at all on
**65.5172%** of briefs ([47.3451, 80.0593]), by two points or more on **13.7931%** ([5.4974, 30.5590]),
and never by more than **2**.

**Verdict agreement is moderate and poorly determined.** The two reviewers reach the same verdict on
**72.4138%** of briefs ([54.2829, 85.3012]). Against a chance baseline of **0.5386** from the pooled
verdict distribution, Scott's π is **0.4021** ([0.0068, 0.7086]). The point estimate is moderate; the
interval runs from essentially no agreement beyond chance to substantial agreement, so 29 briefs do not
pin it down. Most of the raw agreement is the arithmetic of a skewed margin: reviewers overwhelmingly say
`revise`.

**No detectable relationship between self-assessed confidence and reviewer score.** Spearman
ρ = **0.0204** ([−0.4530, 0.4493], n = 29). With the calibration dimension removed from the reviewer score
it is **0.0114** ([−0.4567, 0.4435]), so the overlap between predictor and outcome does not explain it
away. But the smallest correlation this sample could detect with 80% power is |ρ| = **0.5001**: these data
cannot exclude a moderate relationship. The defensible statement is that self-reported confidence showed
no detectable signal here, not that it carries none.

**No detectable self-preference.** **26.9841%** of valid reviews ([17.5838, 39.0299], n = 63) were written
by the same model that produced the brief's research. On the 16 briefs reviewed once by their own research
model and once by another, the self-review scored **0.0625** points higher on average
([−0.4375, 0.5000]). That interval is wide and the subset is not random, so this is no detectable
self-preference rather than evidence against it.

**The mechanical gates.** The verifier passes **86.8421%** of briefs ([72.6731, 94.2461], n = 38) and
replication **94.5946%** ([82.2953, 98.5049], n = 37). Mean reviewer score over briefs with two valid
reviews is **6.8793** ([6.4138, 7.2931]).

**Reviews and gate records come from different moments.** **4** briefs with two valid reviews now fail
the verifier or replication: reviews run only after the gates pass at review time, and a later
re-verification or re-run can still fail. None of the four received an accept: one received two rejects
and now fails replication, and three received two `revise` verdicts and now fail the freshness or
provenance checks.

## Sensitivity & triangulation

Three sensitivity analyses, each computed, all holding.

Pearson instead of Spearman gives r = −0.1219 (p = 0.5286), also below the detectable effect, so the null
does not depend on ranking. Restricting agreement to the 25 briefs currently passing both mechanical gates
**lowers** Scott's π to 0.3007, against 0.4021 over all 29: selection on the gates moves agreement, and
in this direction. The first version of this brief asserted the opposite and is corrected. Reassigning
review slots at random leaves π unchanged, because pooled marginals do not depend on slot order.

Triangulation against the literature is where the accuracy question has to be answered, because this
brief measures consistency and two reviewers can share a wrong reading. Planted-error benchmarks on
scientific manuscripts put the best LLM verifier's recall at 21.1% or less on one benchmark and
identification at 39.1% on another; evaluator models miss more than half of deliberately introduced
quality drops; LLM errors are correlated, strongly within a provider; and most deliberately steered
analysis reports pass AI review. Moderate agreement between two reviewers is therefore weak evidence that
either is right.

## Limitations

Exploratory: every interval is descriptive. Agreement is not accuracy, and this design cannot measure
accuracy. Reviews and gate records were made at different moments. Each brief was reviewed once per slot,
so disagreement between reviewers cannot be separated from run-to-run variation within one. Reviewer
assignment followed quota, not a design. The self-review comparison rests on a small, non-random subset.
Worker confidence is one self-reported scalar. One system, one domain, one rubric.

## Related work

* **SPOT** (doi 10.48550/arxiv.2505.11855) — planted errors in scientific manuscripts; LLM verifier recall
  at most 21.1%.
* **FLAWS** (doi 10.48550/arxiv.2511.21843) — error identification and localisation in scientific papers;
  best identification 39.1%.
* **Finding Blind Spots in Evaluator LLMs** (doi 10.48550/arxiv.2406.13439) — evaluators miss more than
  half of deliberately introduced quality drops.
* **ReviewerGPT?** (doi 10.48550/arxiv.2306.00622) — targeted error-hunting beats general review.
* **Correlated Errors in Large Language Models** (doi 10.48550/arxiv.2506.07962) — why agreement is weak
  evidence of correctness, and why every pair here was checked to be cross-family.
* **Many AI Analysts, One Dataset** (doi 10.48550/arxiv.2602.18710) — most steered reports pass AI review.
* **Reliability without Validity** (doi 10.48550/arxiv.2606.19544) — chance correction, and why a reliable
  judge need not be a valid one.
* **The Coin Flip Judge?** (doi 10.48550/arxiv.2606.13685) — instability within one judge.

The canonical self-preference paper (doi 10.48550/arxiv.2404.13076) is not cited: its archive record carries the
correct abstract but a wrong title, so a citation could either fail title verification or print a title
known to be wrong.

## What would change our mind

A planted-defect benchmark inside this system: inject known defects into otherwise-passing briefs,
**including classes the verifier does not check** — a confounded comparison, a wrong denominator, a
misread source — so the design does not favour the verifier by construction; review each several times
per model; and pre-register a non-inferiority margin for reviewer detection against the verifier's
per-check sensitivity, with the planted defect as the resampling unit. If reviewers catch what code misses
at a comparable rate, review deserves to bind.

## Next steps

Fix the merge so a crashed reviewer is absent rather than zero, and re-review the two briefs it rejected.
Run the planted-defect benchmark. Review a subset of briefs twice with the same model. Randomise reviewer
pairs. Record review cost per brief.
