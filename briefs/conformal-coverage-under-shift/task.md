# Do conformal prediction intervals keep their promised coverage on a scaffold split?

**Slug:** `conformal-coverage-under-shift`

## Question
When potency is predicted for chemically novel scaffolds, does a split-conformal interval calibrated at 90% actually cover 90% of held-out measurements, and by how much does measured coverage fall as the test set gets chemically further from the calibration set?

## Why it matters
Conformal prediction is sold as distribution-free uncertainty, and its guarantee holds only under exchangeability — which a scaffold split deliberately breaks. Any group using a predictive model to prioritise compounds is relying on these intervals. An honest measured coverage curve is worth more than the nominal number.

## Suggested data & approach
ChEMBL activities for a few well-populated targets. ml.conformal_regression with ml.coverage to measure realised coverage under ml.random_split (exchangeable, the control) and ml.scaffold_split (shifted). Primary metric: measured coverage minus nominal 0.90, with a bootstrap interval; decision rule: the interval excludes 0 under the scaffold split but contains it under the random split. Bin the test set by ml.applicability_domain nearest-neighbour similarity and report coverage per bin — that curve is the real result. Sensitivity: alpha in {0.1, 0.2}, calibration set size (ml.conformal_regression refuses alphas the calibration set cannot support, so report any refusal), model family, and target.

## Countries in scope
all LATAM

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
