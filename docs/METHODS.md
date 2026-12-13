# Methods standard for autonomous briefs

Domain: biotech (therapeutics, diagnostics, target informatics, clinical-research landscape, population
genomics) in Latin America, from public data. Source-specific guidance is in `docs/BIOTECH_STRATEGY.md`.

This is the protocol every brief is held to. It is designed so that a reader can trust an accepted finding
without trusting the model that produced it.

## 1. Pre-registration
A worker writes `prereg.json` (hypothesis, primary metric, null model, decision rule, planned sensitivity
analyses, data plan) before the analysis. Its SHA-256 is stamped into the result capsule; the reviewer lists
every deviation. Exploratory findings are allowed but must be labelled exploratory in the brief.

## 1b. Two tracks: confirmatory and exploratory

**Confirmatory** briefs test a pre-registered hypothesis and are the default. **Exploratory** briefs
measure a landscape or generate hypotheses, where pre-registering a decision rule would be meaningless.
An exploratory brief sets `exploratory: true` and `preregistered: false`, states in its limitations that
every threshold was analyst-selected, and is labelled exploratory everywhere it is displayed. It can be
accepted on the same rubric but its findings are marked as hypothesis-generating, not confirmatory.
Backfilling a `prereg.json` after an analysis is forbidden and is treated as a critical issue.

## 2. Record bias (the biotech equivalent of sampling bias)

Every public biotech database records what someone chose to publish, register or sequence. Acceptable
controls, by source:
- **ChEMBL**: holds published results, so negative data is largely missing and potency distributions are
  truncated. Filter to comparable assays (`assay_type`, `standard_type`) and use `pchembl_value`; report
  target `confidence_score`. Flag promiscuous compounds (active across many unrelated targets) as likely
  assay artefacts before drawing structure-activity conclusions.
- **ClinicalTrials.gov**: a study count is a count of *registrations*. Registration practice varies by
  country, sponsor type and era (ICMJE requirement from 2005), so pre-2008 trends and cross-country
  comparisons must say so, and a comparator disease or a per-capita/per-burden denominator is required.
- **gnomAD / GWAS Catalog**: ancestry labels are coarse. gnomAD "admixed American" is a sample set, not a
  national population; GWAS Catalog ancestry fields are semi-structured. State what the label covers and
  never equate it with a country.
- **Literature (Europe PMC, OpenAlex)**: publication and language bias; regional journals are
  under-indexed, so a count of papers understates regional work.
- **Structures (PDB, AlphaFold)**: experimental structures concentrate on commercially interesting targets;
  AlphaFold pLDDT below 70 marks low-confidence or disordered regions, which must not be called druggable.

Absence of a record is never evidence of absence of the phenomenon. Identifier mapping is lossy: report how
many identifiers failed to resolve.

## 2b. Cross-source triangulation

A headline claim is checked against a second, independently produced source wherever one exists (ChEMBL
activity trends against Europe PMC publication counts; trial geography against WHO burden; gnomAD sample
composition against GWAS Catalog ancestry). The check is recorded as a sensitivity entry with `holds`.
Where no second source exists, the brief says so and confidence is capped.

## 3. Estimation and uncertainty
- Every headline number has a 95% interval: non-parametric bootstrap (resampling the natural unit: years,
  countries, species, datasets), exact binomial/Wilson for proportions, or permutation tests.
- Effect sizes with units, plus n. P-values alone are not findings.
- Scanning many units (species, states, countries) requires Benjamini–Hochberg FDR control or an explicit
  pre-registered shortlist.
- Trends: Theil–Sen or Mann–Kendall preferred over OLS on counts; year-block bootstrap for autocorrelation.
- Decision rules are stated in advance (pre-registration) and reported as met / not met.

## 3a. Assay comparability

State the assay filters for any bioactivity work — `assay_type`, whether `pchembl_value` is required,
and the target `confidence_score` — and state them as a choice with consequences. `confidence_score`
describes how confidently ChEMBL assigned the assay to a molecular target: 9 direct single-protein,
8 homologous, and **1 for a whole-organism phenotypic assay, which was never assigned to a target at
all**. A target-based claim needs the filter; a phenotypic dataset is destroyed by it and should instead
carry an explicit statement that the assays are whole-organism and no target assignment exists.
`ChEMBL.activities_with_assay(min_confidence=...)` performs the join and reports how many records it
dropped and how many it could not join; both numbers belong in `limitations`.

## 3b. Predictive claims: realistic splits and paired comparisons

Any claim that something *predicts* something — a model, a score, a biomarker, an embedding — is held to
three extra requirements. They exist because the standard way a predictive claim in biology turns out to
be wrong is not a bad model but a flattering evaluation, and because a point-estimate comparison between
two models carries no evidence about which is better.

1. **The split must be realistic, and the optimistic split may be shown only beside it.** A random split
   of bioactivity data leaks chemical series across the boundary; a random split of proteins leaks
   homologues; a random split of anything collected over time leaks the future. Use
   `biotech.ml.scaffold_split` (Bemis–Murcko groups, no scaffold on both sides), `ml.grouped_split` (any
   cluster label: assay, paper, target, country), or `ml.time_split` (train up to a cut year, test after
   it — the only split that answers "would this have worked prospectively"). `ml.random_split` may appear
   in the table as the optimistic reference, clearly labelled as such, and never alone.
2. **A constant baseline is mandatory.** `biotech.ml.baselines()` includes `constant`, which predicts the
   training mean or the majority class. A model that does not beat `constant` has produced no result, and
   a brief that omits the comparison has not tested its own claim. A linear baseline (`ridge`,
   `logistic`) is required whenever a nonlinear model is reported.
3. **"A beats B" requires a paired interval.** `biotech.ml.compare(y_test, pred_a, pred_b, groups=...)`
   scores both models on each resample of the *same* test items, so the shared difficulty of the items
   cancels. Pass `groups` when the test items are clustered. Two non-overlapping marginal intervals do
   not establish a difference; a paired interval that excludes zero does. Report the delta, the interval,
   and the metric. A comparison across *different* test sets — e.g. random-split performance against
   scaffold-split performance — cannot be paired: report it as a difference of two estimates and say
   explicitly that it is unpaired.

4. **A prediction without an interval is not a result.** `biotech.ml.conformal_regression` gives
   distribution-free prediction intervals from a held-out calibration split: for exchangeable data the
   true value falls inside with probability at least `1 - alpha`, whatever the model is. Report the
   **measured** coverage from `ml.coverage`, never the nominal level — the guarantee rests on
   exchangeability, and a scaffold, grouped or temporal split breaks exchangeability *by design*. In this
   repository's own test, a test set whose residual scale differs from the calibration set's covered 36%
   against a nominal 90%. Quoting the nominal number under a realistic split repeats the exact error the
   split was introduced to prevent.
5. **Say which predictions are extrapolations.** `ml.applicability_domain` scores each test point by its
   similarity to its nearest training neighbours. A molecule unlike anything in training is an
   extrapolation and its error is not the error the headline metric reports. Show the metric across the
   range of that score rather than averaging over it; if you impose a cut-off, state it as a choice.

Hyperparameters are fixed in advance or tuned strictly inside the training split, with the procedure
stated. A search that touched the test set makes every number in the brief an upper bound, not an estimate.

## 3c. Protein language model scores

`biotech.plm` computes masked-marginal variant-effect scores (the ESM-1v method). Three rules:
a score is a likelihood ratio under a language model, so it ranks and does not calibrate — never convert
it to a probability of pathogenicity or disease; the model available here is 35M parameters against the
650M+ of the published results, so benchmark it rather than citing someone else's numbers for it; and
every variant must be scored against the exact isoform its coordinates refer to. `plm.score_variants`
refuses any variant whose asserted wild-type residue is not the residue present, and the rejection rate
is itself a reportable quantity — a high rate means the coordinates and the sequence disagree.

## 3d. Structure-derived claims

`biotech.struct.pockets()` detects cavities geometrically and is validated against where ligands actually
bind, but a cavity is not a binding site and a binding site is not a drug target. Three rules: report the
parameters (`spacing`, `min_psp`, `reach`) and vary `min_psp` as a sensitivity analysis, since a single
setting is a choice and not a measurement; on a predicted model, gate on lining pLDDT, because a cavity
lined by residues at pLDDT 40 is a cavity in noise; and state that only one conformation was scored, so
cryptic pockets are invisible by construction. The phrase "has a druggable pocket" is not supportable by
this tool alone and reviewers treat it as a critical error.

## 4. Sensitivity
At least one of: alternative time window, alternative threshold, alternative taxon scope, alternative
basisOfRecord filter, exclusion of the dominant dataset. Each reports `holds: true|false`.

## 5. Literature grounding
≥3 peer-reviewed related works with DOIs, found via OpenAlex and verified automatically (DOI exists,
title matches). The brief states whether the result agrees, extends, or conflicts with them.

## 6. Data citation
Every database used is listed in `data.datasets` with its name, release/version where exposed, and the
API base URL. The retrieval date is recorded for each query, and all responses are cached so the exact
inputs can be replayed.

## 7. Reproducibility capsule
`result.json.capsule` records the git commit, Python and package versions, run time, and the prereg hash.
`analysis.py --out <dir>` must regenerate every number and figure deterministically; all API responses are
cached under `data/cache/` so replication uses identical inputs.

## 8. Adversarial review (rubric, 0–2 each, sum = score /10)
| Criterion | 0 | 1 | 2 |
|---|---|---|---|
| Data validity | wrong identifier/filter/population | minor filter issues | identifiers resolved, assay/registration filters correct, mapping failures reported |
| Record bias & triangulation | none | partial | denominator appropriate and a second source checked |
| Statistics | no uncertainty / invalid | present but weak | appropriate, CIs, multiple-comparison aware; any predictive claim carries a realistic split, a constant baseline and a paired interval (§3b) |
| Reproducibility | fails to re-run | re-runs with differences | identical re-run, prereg followed |
| Calibration & claims | overclaims | somewhat | confidence matches evidence; limitations honest |

Verdict: `accept` needs score ≥ 8 and no critical issue; `reject` if < 5 or a critical issue invalidates the
headline; otherwise `revise`. Two reviewers from different model families when quota allows; the mean score
is used and any critical issue from either blocks acceptance. Inter-reviewer agreement is tracked.

## 9. Replication
`orchestrator/replicate.py` re-runs `analysis.py` into a scratch directory and compares every key finding
(relative tolerance 1e-6). Any difference blocks acceptance.

## 10. Acceptance
`accepted` = mean reviewer score ≥ 8 ∧ no critical issues ∧ replication identical ∧ validator passes.
One revision round is allowed; after that the brief is `revise` (parked) or `rejected`.


## 3e. Statistics that count distinct things

A quantity that depends on how many items are **distinct** — singleton-scaffold fraction, species
richness, number of unique targets or compounds — cannot take a naive bootstrap interval. Resampling with
replacement duplicates items, and a duplicated item is no longer distinct, so the resampled statistic is
biased sharply downward: simulated on 3,939 long-tailed documents, an observed singleton fraction of
63.95% bootstraps to a mean of 37.66%, a bias of -26.3 percentage points, with the observed value falling
outside its own 95% interval.

Binding, for any such claim:

* **Do not report a naive percentile or block bootstrap interval on it.** The verifier's `ci_coherence`
  check will usually catch the symptom — an estimate outside its own interval — but passing that check is
  not evidence the interval is valid.
* Choose one of: report the point estimate with no interval and state why; use rarefaction or subsampling
  at a **fixed sample size** so distinctness is comparable across groups; use an estimator designed for
  the problem (Chao1, Good-Turing) with its own variance; or re-express the estimand as a proportion of
  **records** rather than of distinct items, which bootstraps correctly.
* Whichever you choose, say in the Method section that the quantity counts distinct items and name the
  treatment. A reviewer should not have to infer it.
