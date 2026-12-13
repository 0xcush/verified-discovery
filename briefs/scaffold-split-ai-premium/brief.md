# Scaffold splits and the nonlinear advantage on neglected-disease bioactivity

**Slug:** `scaffold-split-ai-premium` · **Status:** completed · **Confidence:** 0.5 · **Countries:** AR, BO, BR, CL, CO, CR, EC, GT, HN, MX, NI, PA, PE, PY, SV, UY, VE

## Question

What is the paired difference in predictive performance between a gradient-boosted tree, a ridge model and a constant baseline on LATAM-priority neglected-disease bioactivity, under a Bemis-Murcko scaffold split and under a row-wise random split?

## Why it matters for Latin America

Chagas disease, the leishmaniases and schistosomiasis are regional health priorities with thin commercial pipelines, and the public bioactivity record for them is small and organised into chemical series from a limited number of screening papers. A model evaluation that puts near analogues on both sides of a random split will look successful on exactly these sets, and that is the number a group deciding whether to invest in a nonlinear model would be shown. The relevant number is what remains once a Bemis-Murcko scaffold cannot sit in both the training and the test set, judged against a constant baseline and a linear model rather than against a leaderboard.

## Pre-registered hypothesis

Pre-registered in `prereg.json` before this analysis was written (`preregistered: true`). The file was not edited after the run; its SHA-256 is `result.json.capsule.prereg_sha256`.

The hypothesis says the gradient-boosted tree's advantage over the constant baseline is substantially smaller under a Bemis-Murcko scaffold split than under a row-wise random split, and that under the scaffold split the tree does not beat ridge by a paired interval excluding zero. It is falsified if the scaffold-split ridge-minus-gbt interval lies entirely above zero, or if the scaffold-split advantage over the constant baseline is detectably as large as the random-split advantage. The primary dataset is ChEMBL target CHEMBL368.

Outcome on this run: **falsified**. The random-split premium is present: the random-split paired interval for constant minus gbt lies entirely above the scaffold-split interval. The hypothesis also required that, under the scaffold split, the tree not beat ridge. It does beat ridge: the paired interval for ridge minus gbt lies entirely above zero. That is the clause that falsifies the hypothesis. The tree also beats the constant baseline under the scaffold split.

## Data

ChEMBL REST (`ChEMBL_37`, release date 2026-05-01), via `ChEMBL.activities_with_assay` with `require_pchembl=True` and `min_confidence` left unset. Whole-organism phenotypic targets legitimately carry confidence score 1, and applying a minimum of 8 or 9 would delete them. Targets were resolved with `targets_for_organism` for Trypanosoma cruzi, Leishmania donovani and Schistosoma mansoni. 4 of the 4 pre-specified target identifiers were found in those lists; 0 failed to map.

Records were kept only when `standard_relation` was `=`, `canonical_smiles` was present, and `standard_type` was one of IC50, EC50, Ki, Kd, GI50, XC50 or Potency. Pooling those types is the pre-registered choice; IC50 and Ki are not the same assay, and the limitation is stated below. Each molecule is one row: the label is the median pChEMBL value, and the publication group is the most frequent `document_chembl_id` with ties broken by the identifier string. Morgan fingerprints are radius 2 and 1024 bits. No hyperparameter was tuned.

Primary target CHEMBL368 (Trypanosoma cruzi, ORGANISM): 12508 activity records with a pChEMBL value, 0 of them with no assay record to join, 12475 records after the standard-type and relation filter, 7938 molecules after fingerprint parsing (0 SMILES failed). 63 molecules have a within-molecule pChEMBL range above 2, and 156 carry more than one standard type. Confidence-score counts on the joined records are {"1": 12508}. Assay-type counts are {"F": 12503, "B": 5}.

CHEMBL367 (Leishmania donovani, ORGANISM, regime phenotypic): 7884 pChEMBL activity records, 0 unjoined, 5126 molecules, 2404 Murcko scaffolds, largest scaffold 95 molecules, largest document 488 molecules. Confidence counts {"1": 7884}.
CHEMBL3563 (Cruzipain, SINGLE PROTEIN, regime target): 31596 pChEMBL activity records, 0 unjoined, 29531 molecules, 16134 Murcko scaffolds, largest scaffold 178 molecules, largest document 28800 molecules. Confidence counts {"9": 31579, "8": 17}.
CHEMBL6110 (Thioredoxin glutathione reductase, SINGLE PROTEIN, regime target): 28538 pChEMBL activity records, 0 unjoined, 28380 molecules, 16244 Murcko scaffolds, largest scaffold 616 molecules, largest document 28335 molecules. Confidence counts {"9": 28538}.

Molecules entering a model, summed across analysed datasets: 70975. That is a count of molecules after the filters above, not a count of distinct chemical matter in nature. Activity-record counts for each target are the source totals.

## Method

Four models, taken from `biotech.ml.baselines('regression')` with the library defaults and seed 20261016: a constant model predicting the training-set mean pChEMBL value, ridge (standardised fingerprint, alpha 1.0), 5-nearest neighbours, and a gradient-boosted tree. The realistic split is `ml.scaffold_split` at training fraction 0.8. The row-wise `ml.random_split` at the same fraction is reported only as the optimistic reference. The publication split is `ml.grouped_split` on `document_chembl_id`. Scaffold assignment is largest-group-first, which is what the library implements, so the big chemical series land in training and the test set is the smaller scaffolds.

The primary metric is the paired difference in test RMSE, constant minus gbt, so a positive value means the tree beats the constant floor. The linear comparison is ridge minus gbt, again positive when the tree is better. Both intervals are `ml.compare` percentile intervals, 2000 resamples, resampling the test molecules' Bemis-Murcko scaffold labels, seed 20261016. Spearman correlation is the secondary metric for the tree-versus-ridge ranking comparison, because a constant prediction has no rank correlation. The random-split premium is not a paired comparison: the two splits have different test sets. A premium is declared only when the two paired intervals do not overlap and the random-split estimate is larger. The interval reported on the difference of those two estimates is the conservative interval formed from the two paired intervals, and it excludes zero in the same cases.

Split-conformal intervals for the tree use a scaffold-disjoint calibration subset of the training scaffolds (fit fraction 0.75), nominal coverage 0.90, and the number reported is the measured coverage on the scaffold test set. The applicability domain is the mean Tanimoto similarity to the 5 nearest training neighbours.

## Results

On the primary set the scaffold split does not remove the nonlinear model. The tree's test RMSE is lower than the constant baseline and lower than ridge, and both paired intervals lie entirely above zero. The random split still inflates the advantage over the constant baseline: its paired interval lies entirely above the scaffold-split interval. The pre-registered hypothesis asked for both a smaller constant-baseline advantage and no residual win over ridge. Only the first of those is what happened.

- Paired difference in test RMSE of pChEMBL on Trypanosoma cruzi phenotypic bioactivity (CHEMBL368) under a Bemis-Murcko scaffold split: constant model minus gradient-boosted tree. Positive means the nonlinear model beats the constant baseline. Value 0.2029 pChEMBL RMSE difference, interval [0.171921, 0.234031] 95%, n=1588. RMSE gbt 0.7554 versus constant 0.9584
- Paired difference in test RMSE under the same scaffold split: ridge minus gradient-boosted tree. Positive means the nonlinear model beats the linear baseline. This is decision rule (2). Value 0.1501 pChEMBL RMSE difference, interval [0.119965, 0.179904] 95%, n=1588. RMSE gbt 0.7554 versus ridge 0.9056
- Paired difference in test RMSE under the row-wise random split of the same CHEMBL368 molecules, reported only as the optimistic reference: constant minus gradient-boosted tree. Value 0.3660 pChEMBL RMSE difference, interval [0.305087, 0.428155] 95%, n=1588. RMSE gbt 0.7245 versus constant 1.0905
- Unpaired random-split premium: random-split delta RMSE (constant minus gbt) minus the scaffold-split value of the same delta, on CHEMBL368. The two estimates use different test sets, so this is not a paired comparison. The interval is the conservative interval formed from the two paired intervals and excludes zero only when those intervals do not overlap. Value 0.1631 pChEMBL RMSE difference, interval [0.071056, 0.256234] 95%, n=3176.
- Measured coverage of split-conformal 90% prediction intervals for the gradient-boosted tree on the CHEMBL368 scaffold-split test set, calibrated on a scaffold-disjoint subset of the training scaffolds. The nominal level is not the result. Value 0.9055 proportion, interval [0.891221, 0.919863] 95%, n=1588. mean interval width 2.6179 pChEMBL units, n_cal=1588

Under the scaffold split, 0 of 1588 test molecules share a training scaffold, which is the split working as specified. Under the random split, 1036 of 1588 test molecules share a training scaffold (65.2%, Wilson interval 62.9 to 67.5).

Test RMSE on the scaffold split, constant / ridge / knn / gbt: 0.958 / 0.906 / 0.824 / 0.755. On the random split: 1.091 / 0.746 / 0.639 / 0.725. Nearest neighbours sit between ridge and the tree under the scaffold split, and ahead of both under the random split, which is what a similarity lookup does when analogues leak across the split.

The replication deltas for constant minus gbt stay positive, and they are smaller than the primary delta. Two of those sets are not independent chemical collections.
CHEMBL3563 has 28800 of 29531 molecules from one document.
CHEMBL6110 has 28335 of 28380 molecules from one document.
CHEMBL368's largest document is 673 of 7938 molecules, and CHEMBL367's is 488 of 5126.

Confidence is 0.5. Every pre-registered check held and the primary intervals sit clear of zero. It is not higher because there is no external activity set, and because the two target-based replications are single-document screens.

## Sensitivity & triangulation

No pre-registered sensitivity check failed.

- S1 Replication across CHEMBL367, CHEMBL3563 and CHEMBL6110: sign of the scaffold-split delta RMSE (constant minus gbt) versus the primary dataset. This check held. Primary sign is positive. CHEMBL367 scaffold delta RMSE constant minus gbt = 0.0683 (95% CI 0.0449 to 0.0926); CHEMBL3563 scaffold delta RMSE constant minus gbt = 0.0503 (95% CI 0.0296 to 0.0736); CHEMBL6110 scaffold delta RMSE constant minus gbt = 0.0111 (95% CI 0.0077 to 0.0147). The sign matches on all three.
- S2 Grouped split by document_chembl_id on the primary dataset. The bootstrap still resamples scaffold labels, as pre-registered. This check held. Document-split delta RMSE constant minus gbt = 0.2105 (95% CI 0.1526 to 0.2642), n_test=1588. Rule (1) verdict matches the scaffold split. 326 of 1588 test molecules still share a Murcko scaffold with training.
- S3 Spearman rank correlation instead of RMSE for the nonlinear-versus-linear comparison on the primary scaffold split. This check held. Paired delta Spearman gbt minus ridge = 0.0867 (95% CI 0.0516 to 0.1218). RMSE says gbt beats ridge: True. Spearman says gbt beats ridge: True. The verdict matches.
- S4 Applicability domain: scaffold-split test molecules split at the median mean-Tanimoto to the 5 nearest training neighbours. Holds when near-half Spearman exceeds far-half Spearman. This check held. Median similarity 0.4521. Near half Spearman 0.5937 (95% CI 0.5414 to 0.6460, n=794). Far half Spearman 0.3787 (95% CI 0.3141 to 0.4433, n=794). Near half is higher.
- S5 Split-conformal 90% intervals for gbt, calibrated on a scaffold-disjoint subset of training scaffolds, measured on the scaffold test set. Bar is measured coverage 0.80. This check held. Measured coverage 0.9055 (95% CI 0.8912 to 0.9199), mean interval width 2.6179 pChEMBL units, n_cal=1588, n_test=1588, nominal 0.90. Coverage is at least 0.80.
- S6 Direction of the random-minus-scaffold change in delta RMSE (constant minus gbt), phenotypic targets versus target-based targets. This check held. Phenotypic changes (random delta minus scaffold delta): [0.1631, 0.118]. Target-based changes: [0.0627, 0.0124]. Regime signs 1 and 1. The two regimes move in the same direction.
- S7 Drop PAINS-flagged molecules from the primary dataset and recompute rules (1) and (2). This check held. PAINS flagged 772 of 7938 molecules. After exclusion, scaffold delta constant minus gbt = 0.2048 (95% CI 0.1704 to 0.2357); ridge minus gbt = 0.1460 (95% CI 0.1141 to 0.1763). Rule (1) True versus True; rule (2) True versus True. Both verdicts are unchanged.

There is no second external bioactivity database in this analysis. The phenotypic-versus-target comparison (S6) is two assay regimes inside ChEMBL, not an independent curation. Confidence is capped because of that.

## Limitations

- ChEMBL stores what was published. Inactive molecules are largely absent, so the pChEMBL distribution on CHEMBL368 is a truncated one (standard deviation 1.092 on the analysed molecules) and every RMSE is an error among reported actives.
- The pre-registered standard-type list pools IC50, EC50, Ki, Kd, GI50, XC50 and Potency. On CHEMBL368, 156 molecules carry more than one of those types, and the label is their median. That is a choice with consequences, not a claim that the assays are interchangeable.
- 63 primary-dataset molecules have a within-molecule pChEMBL range above 2. That spread is label noise no fingerprint model can remove, and the median does not make it go away.
- The random-versus-scaffold premium compares two different test sets. It is reported as an unpaired difference. Only model-versus-model comparisons inside one split are paired.
- Whole-organism targets are not assigned to a protein. min_confidence was not applied, because a confidence-score floor of 8 or 9 would delete the phenotypic sets. The confidence counts above are the assignment codes ChEMBL recorded, not a quality grade.
- No second laboratory or database re-measured these activities. S6 compares assay regimes inside ChEMBL. Confidence is capped for that reason.
- Hyperparameters are the library defaults. A tuned tree, a graph network, or a model trained on more than one target at once could move these deltas. The result is about these four fixed models.
- The publication-split interval resamples scaffold labels, which is the pre-registered interval method, so molecules from the same paper that do not share a scaffold are treated as independent inside that interval.
- Identifier mapping: 0 of 4 pre-specified target identifiers were absent from targets_for_organism for the three named species. Fingerprint failures on the primary set: 0. Scaffold parse failures among fingerprinted molecules: 0. Acyclic molecules, each its own singleton group: 47.
- PAINS flags come from a catalogue built on AlphaScreen, applied here to phenotypic antiparasitic assays. S7 is a sensitivity, not a claim that every flagged molecule is an artefact. Promiscuity across unrelated targets was not computed; that would be one activity query per molecule.
- Conformal coverage is measured under a scaffold split, which breaks exchangeability on purpose. The nominal 90% level is not a guarantee on this test set, and the measured coverage is the number.
- Largest-scaffold and largest-document counts are reported with each dataset. CHEMBL3563 and CHEMBL6110 are each dominated by one document, so their positive signs are not three independent chemical collections. A scaffold split inside one screening deck still holds out scaffolds, and it does not create a second literature.

## Related work

- Time-Split Cross-Validation as a Method for Estimating the Goodness of Prospective Prediction. (2013). Sheridan RP.. DOI 10.1021/ci400084k. Agrees that a random split is an optimistic picture of performance on new chemistry. The realistic split here is a Bemis-Murcko scaffold split rather than a time split. Under that split the tree still beats both the constant baseline and ridge.
- Beyond the hype: deep neural networks outperform established methods using a ChEMBL bioactivity benchmark set (2017). Lenselink EB, Ten Dijke N, Bongers B, Papadatos G. DOI 10.1186/s13321-017-0232-0. Same direction as the scaffold-split model comparison here: a nonlinear model beats a simpler one on ChEMBL bioactivity. Extended by requiring the Bemis-Murcko split, the constant baseline, and neglected-disease phenotypic records, where that advantage remains.
- MoleculeNet: a benchmark for molecular machine learning (2017). Wu Z, Ramsundar B, Feinberg EN, Gomes J. DOI 10.1039/c7sc02664a. Agrees that separating chemical series, rather than splitting rows at random, is the harder evaluation: on the primary phenotypic set the random-split advantage over the constant baseline exceeds the scaffold-split advantage. The scaffold-split tree still beats ridge, which is the clause of the pre-registered hypothesis that failed.
- Extended Activity Cliffs‐Driven Approaches on Data Splitting for the Study of Bioactivity Machine Learning Predictions (2024). López-Pérez K, Miranda-Quintana RA.. DOI 10.1002/minf.202400054. Related point about evaluation design: the split changes the apparent advantage. Here the random split inflates the advantage over the constant baseline, and the tree still beats ridge once scaffolds are separated.

## What would change our mind

The finding to overturn is the one above, not the hypothesis that failed. A scaffold-split paired interval for ridge minus gbt that included zero would remove the claim that the tree beats the linear model. A premium interval that included zero would remove the claim that the random split inflates the advantage over the constant baseline. A replication whose scaffold-split constant-minus-gbt delta was negative would mean the primary sign does not travel. Refitting CHEMBL3563 and CHEMBL6110 after dropping the dominant document, and seeing the sign flip, would mean those two replications were one paper each rather than a second chemical regime. Measured conformal coverage below the pre-registered bar of 0.80 would mean the tree's residuals do not transfer to new scaffolds even as an interval.

## Next steps

A prospective time split, training on documents up to a cut year, would answer a different question from the scaffold split and is the right next pre-registration. Restricting each target to a single standard type, and refitting after dropping the dominant document, would show how much of the present estimate is one paper or one assay protocol. Neither was part of this pre-registration.

