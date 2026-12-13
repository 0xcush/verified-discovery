# Do conformal prediction intervals keep their promised coverage on a scaffold split?

**Status:** completed · **Confidence:** 0.57 · **Runtime:** 533.6 s

## Question

When potency is predicted for chemically novel scaffolds, does a split-conformal interval calibrated at 90% actually cover 90% of held-out measurements, and how does measured coverage fall as test compounds move further from the calibration set in chemical space?

## Why it matters for Latin America

Groups across Latin America use public ChEMBL bioactivity and machine-learning prioritisation for neglected tropical diseases (Chagas, leishmaniasis) without proprietary assay archives. Conformal intervals are often presented as distribution-free safety rails. A Bemis–Murcko scaffold split mimics prioritising chemotypes not seen in training — the realistic case for open-data compound triage. Reporting **measured** coverage under that split, not the nominal 90%, is what an honest deployment review requires.

## Pre-registered hypothesis

Split-conformal 90% intervals on *Trypanosoma cruzi* whole-organism phenotypic potency (ChEMBL target CHEMBL368) would show **under-coverage** on a scaffold split (coverage gap CI excluding 0) while matching nominal on a row-wise random split (gap CI containing 0), with coverage falling as applicability-domain similarity to training decreases. See `prereg.json`.

## Data

ChEMBL (release via EBI API, cached under `data/cache/`) for CHEMBL368 (12,508 joined activity rows → 12,475 after filters → 7,938 molecules analysed) and CHEMBL3563 cruzipain replication (31,558 filtered rows → 29,531 molecules; scaffold test n = 5,906). Filters: `standard_relation = '='`, standard types in {IC50, EC50, Ki, Kd, GI50, XC50, Potency}, non-null `canonical_smiles` and `pchembl_value`; one row per `molecule_chembl_id` (median pChEMBL). Morgan fingerprints (radius 2, 1024 bits; 0 fingerprint failures; 47 acyclic pseudo-scaffolds). Whole-organism CHEMBL368 assays carry `confidence_score` 1 (no molecular target assignment). Cruzipain rows are 96.7% document CHEMBL1201862 (PubChem qHTS; Potency-dominated); median molecule pChEMBL 4.5 with 87.5% of molecules ≤ 5.0.

## Method

Gradient-boosted trees (`biotech.ml.baselines`, fixed hyperparameters) predict pChEMBL, with a **training-mean constant** baseline on the same scaffold split for comparison (`ml.compare` on test RMSE, clustered bootstrap). Training fraction 0.8; within training, 75% of scaffolds (scaffold split) or rows (random split) for model fitting and 25% for split-conformal calibration (`ml.conformal_regression`, α = 0.10). **`ml.scaffold_split` / `ml.grouped_split` assign largest Murcko scaffolds first** (seed does not move the partition): fit block 4,762 molecules / 736 scaffolds (median 4 molecules per scaffold), calibration 1,588 / 1,316 scaffolds (65.7% global singleton scaffolds, median size 1), test 1,588 singleton held-out scaffolds. The conformal quantile is therefore estimated on the **small-scaffold tier**, not the large series used to fit the GBT. Test coverage via `ml.coverage`. Primary estimand: Wilson 95% interval on the coverage gap = measured coverage − 0.90 on the scaffold-split test set (n = 1,588). Applicability domain: mean Tanimoto to five nearest training neighbours; pre-fixed bin edges [0, 0.25, …, 1.01]. Median AD on the test set is **0.452** under the scaffold split versus **0.670** under the random split (same molecules).

## Results

On CHEMBL368 the **pre-registered decision rule was not met**. Scaffold split (GBT): measured coverage 0.9055, coverage gap **+0.0055** proportion points (Wilson 95% CI [−0.009838, 0.018963], n = 1,588) — the interval **includes** zero. Random split: gap **−0.0033** (Wilson 95% CI [−0.019212, 0.010748], n = 1,588), also consistent with nominal. Mean interval width on the scaffold test set was 2.6132 pChEMBL units (150 of 1,588 labels outside the interval).

The constant-mean predictor on the **same** scaffold split achieved gap **+0.0087** (Wilson 95% CI [−0.006481, 0.021889], width 2.9698) — coverage near nominal without tighter intervals. GBT improved test RMSE versus constant (0.8020 vs 0.9634; paired ΔRMSE **−0.1615**, 95% CI [−0.196620, −0.125113], n = 1,588), but that accuracy gain did not translate into materially different 90% coverage.

The applicability-domain curve did **not** rise monotonically with similarity (`monotone_increasing_with_similarity`: false). Endpoint bins: highest Tanimoto (0.70–1.01, n = 180) coverage 0.8667; lowest (0.00–0.25, n = 65) coverage 0.8462 — high-minus-low difference **+0.0205** proportion points (95% CI [−0.081629, 0.122655], n = 245 endpoint molecules). All six bin-wise Wilson intervals include nominal 0.90.

At nominal **80%** (α = 0.20), scaffold-split measured coverage was **0.8193** (gap **+0.0193**, Wilson 95% CI [−0.000419, 0.037418] — **includes** zero versus 0.80); random-split measured coverage **0.7840** (gap −0.0160, CI through zero). S1 **does not hold** under the pre-registered two-sided CI rule (scaffold gap CI must exclude 0).

**IC50-only** scaffold run (post-hoc): gap **−0.0049** (Wilson 95% CI [−0.022582, 0.010556], n_test = 1,316) — primary null unchanged.

## Sensitivity & triangulation

| Analysis | Holds |
|----------|-------|
| S1 Nominal 80% (α = 0.20), Wilson CIs | false |
| S2 Calibration fraction 0.5 vs 0.75 | true |
| S3 Ridge vs GBT on scaffold split | false |
| S4 CHEMBL3563 vs CHEMBL368 (prereg sign under-coverage) | false |
| S5 Phenotypic vs cruzipain gaps | false |
| IC50-only scaffold labels (post-hoc) | true |

**Four of five** pre-registered sensitivity checks did not hold (S1–S5); the IC50-only row is an extra label check, not in `prereg.json`. CHEMBL3563 scaffold gap was −0.0048 on n_test = 5,906 with Wilson CI through zero — not independent assay-regime triangulation given one-document dominance and compressed pChEMBL. No second public database supplied a matched conformal pipeline (noted in limitations).

## Limitations

- ChEMBL holds published bioactivities without negative results; intervals describe deposited potency error, not full assay outcomes.
- CHEMBL368 phenotypic assays have no molecular target assignment (`confidence_score` 1).
- **63** molecules had within-molecule pChEMBL spread > 2.0 log units before median aggregation.
- Scaffold test molecules are **singleton scaffolds**; Wilson gap intervals treat test rows as iid.
- Filter drops: **28** standard_type, **5** missing SMILES; **47** acyclic pseudo-scaffolds.
- Conformal calibration sits on the small-scaffold tier of a largest-first split (see `scaffold_blocks` in `result.json`).
- No non-ChEMBL conformal triangulation; cruzipain replication is **96.7%** one PubChem document.
- **Primary decision and most directional sensitivities failed**; conclusions are null-to-mild at 90% nominal on CHEMBL368.

## Related work

Verified DOIs in `result.json` are conformal-prediction studies in drug discovery and QSAR (e.g. 10.1186/s13321-018-0325-4, 10.1016/j.xphs.2020.09.055, 10.1007/s10472-013-9378-2). They report conformal methodology and coverages in other settings; **none measured split-conformal coverage under a Murcko scaffold shift on CHEMBL368**. Our empirical null (+0.0055 gap at 90% nominal, Wilson CI through zero) should be compared to their stated coverages, not read as confirmation of split advice alone.

## What would change our mind

A scaffold-split coverage gap whose Wilson 95% CI excludes zero at α = 0.10 on CHEMBL368 with pre-registered filters; or a monotonic increase in bin-wise coverage toward high Tanimoto with non-overlapping bin CIs; or independent replication in PubChem with the same pipeline showing consistent under-coverage on held-out scaffolds.

## Next steps

Repeat on a time-based split (`ml.time_split`); pre-specify applicability-domain thresholds; benchmark cruzipain rows excluding CHEMBL1201862; align measured coverage with conformal-QSAR benchmarks from the cited literature.

## Revision notes

- Replaced Wald/bootstrap-normal **coverage gap** intervals with **Wilson 95%** intervals on test-molecule hits; α = 0.20 scaffold gap no longer excludes zero.
- Documented **largest-first** scaffold partitioning (`scaffold_blocks`) and median AD **0.452** (scaffold) vs **0.670** (random).
- Scored **S1** from the pre-registered two-sided CI rule (removed post-hoc `require_undercoverage`).
- **S4/S5** report cruzipain pChEMBL compression; removed cruzipain from the sensitivity figure; dropped the non-preregistered PubChem triangulation row from the sensitivity table.
- Added **IC50-only** scaffold conformal run; retitled coverage-vs-similarity figure with Wilson error bars and per-bin **n**.
- Refreshed **related_work** toward conformal drug-discovery/QSAR papers; confidence **0.57**.
