# Activity cliffs and the measurement floor

**Question.** At Morgan Tanimoto >= 0.8 and an absolute pChEMBL gap of 1.0, what fraction of the within-assay cliff rate on whole-organism Trypanosoma cruzi assays is the same-compound measurement floor, and does that contrast differ from a pre-registered human target panel?

**Status.** completed. Confidence 0.58.

## Question

At Morgan Tanimoto >= 0.8 and an absolute pChEMBL gap of 1.0, what fraction of the within-assay cliff rate on whole-organism Trypanosoma cruzi assays is the same-compound measurement floor, and does that contrast differ from a pre-registered human target panel?

## Why it matters for Latin America

Chagas disease and leishmaniasis are concentrated in Latin America, and the compound lists a laboratory can actually order are short. A conventional activity cliff, Morgan Tanimoto at least 0.8 and an absolute pChEMBL gap of 1.0, is often treated as a reason to make the more potent analogue. That gap sits near ordinary assay spread. If the cliff rate on whole-organism Trypanosoma cruzi screens does not clear the false-cliff rate of the same assays, a cliff shortlist is selecting measurement scatter.

## Pre-registered hypothesis

On whole-organism phenotypic Trypanosoma cruzi functional assays, the within-assay analogue cliff rate at Morgan Tanimoto >= 0.8 and absolute delta pChEMBL >= 1.0, after identical-fingerprint pairs are excluded, exceeds the within-assay same-compound false-cliff noise floor measured on the same activity rows. The contrast (cliff rate minus noise floor) has a 95% cluster-bootstrap interval that excludes zero. That phenotypic contrast differs from the same contrast on a pre-registered human single-protein target panel (thrombin CHEMBL204, factor X CHEMBL244, VEGFR2 CHEMBL279, mu opioid CHEMBL233, dopamine D2 CHEMBL217, hERG CHEMBL240).

Decision rule: Primary: the 95% cluster-bootstrap interval for the Trypanosoma cruzi contrast excludes zero. Secondary, also pre-registered: the interval for (T. cruzi contrast minus human-panel contrast) excludes zero. If the within-assay replicate stratum has fewer than 10 molecule clusters, the contrast is not estimated and the brief is inconclusive. A sensitivity holds only when its own contrast or difference interval excludes zero.

## Data

Phenotypic rows are activities whose assay was run on the organism (`activities_for_assay_organism`), restricted to functional assays (`assay_type` F). The primary phenotypic standard types are IC50 and EC50. No `confidence_score` cut is applied there. The human arm is the six single-protein targets named in the pre-registration, with the potency types used by the published noise-floor panel. Rows are kept only when `standard_relation` is '=', units are nM, and, on the primary analysis, ChEMBL's `potential_duplicate` flag is off. Variant-mutation assays are dropped. Parents are the grouping unit. Assay groups with more than 350 parents are left out of the primary cliff rate and listed.

Trypanosoma cruzi functional assays matched 3418 and this pull queried 3418, returning 41866 pChEMBL activities (973 assays with activity). Activity batches capped: 0 of 69. Assay pull truncated: False.

Leishmania donovani functional assays matched 2259 and this pull queried 2259, returning 6832 pChEMBL activities. Activity batches capped: 0 of 46.

Human-panel pChEMBL rows pulled: 69340. Targets with a truncated pull: 0.

Confidence and target-organism histograms for the phenotypic pulls are in `result.json`. A whole-organism assay is often unassigned (`confidence_score` 0 or 1). That is a property of the annotation, and the primary analysis does not delete those rows.

## Method

Inside each assay and standard type, each parent contributes one median pChEMBL. Analogue pairs use Morgan fingerprints, radius 2, 2048 bits. A pair is similar at Tanimoto >= 0.8. A pair with Tanimoto >= 1 is an identical fingerprint: it is counted in `n_identical_pairs` and `n_identical_cliffs` and removed from the cliff rate. The cliff rate is then the fraction of the remaining similar pairs whose absolute potency gap reaches the cut.

The noise floor uses the same kept rows. Replicate groups are `(parent, target, standard type)` with at least two measurements. Groups larger than 12 are refused and listed, not truncated. `replicate_pairs` labels each pair within-assay, cross-assay same document, or cross-document. The primary floor is the within-assay stratum, because the analogue pairs were formed inside one assay. The builder was checked against `replicate_groups` on thrombin before the rates were computed; the strata counts match. The within-assay point estimate was also checked against `false_cliff_rate`.

Intervals resample clusters with `stats.bootstrap_ci` (seed 7, 800 resamples). Each cluster is stored as its pair-success count and its pair count, which is the same proportion as resampling the pairs and is the unit the interval uses. Analogue pairs are clustered on the lexicographically smaller parent. Replicate pairs are clustered on `(parent, target, standard type)`. The contrast interval resamples the union of those two cluster sets. When every replicate pair sits below the cut, that bootstrap has zero width. The interval used then is a one-sided Wilson upper bound on the molecule-cluster count, and the result says so. The attributable fraction is the floor divided by the cliff rate. It describes the set of pairs. It is not subtracted from any pair.

The cut sweep is 0.5, 1.0, 1.5, 2.0, 2.5 and 3.0. The reported cut is the smallest of these at which the cliff-rate interval lies entirely above the floor interval. Non-overlap of the two marginal intervals is a stronger condition than a contrast interval that excludes zero.

Distinct-item counts (how many scaffolds, how many assays) are reported as counts without a bootstrap interval. The rates above are proportions of pairs, which the cluster bootstrap can carry.

## Results

On Trypanosoma cruzi functional IC50 and EC50 rows, the within-assay contrast (cliff rate excluding identical fingerprints, minus the within-assay false-cliff rate) is 0.1040 (95% CI [0.0529, 0.1432] 95%, n = 1807 clusters). The interval excludes zero. Primary decision met: True.

The cliff rate is 0.1474 (95% CI [0.1300, 0.1642] 95%; 482 of 3270 structural similar pairs; 1520 molecule clusters). The within-assay noise floor is 0.0434 (95% CI [0.0080, 0.0912] 95%; 18 of 415 replicate pairs; 287 molecule clusters).

The set-level attributable fraction, floor divided by cliff rate, is 0.2943 (95% CI [0.0548, 0.6232] 95%, n = 1807 clusters). A value above 1 means the same-compound within-assay spread clears the 1-log cut at least as often as analogue pairs do.

Identical-fingerprint pairs at the similarity threshold: 515, of which 83 would have been called cliffs at the 1-log cut. Same-SMILES pairs among those identical fingerprints: 0. They are excluded from the cliff rate.

Within-assay median absolute delta pChEMBL on the Trypanosoma cruzi replicate pairs is 0.0800 (95% CI [0.0600, 0.1151] 95%, n = 287 clusters).

The smallest pre-registered cut at which the cliff-rate interval lies entirely above the floor interval is 0.5. The sweep starts at 0.5, so this is the smallest cut that was tested. Cuts in the sweep where that happened: 2.

On Leishmania donovani functional IC50 and EC50 rows the same within-assay contrast is 0.0541 (95% CI [0.0446, 0.0640] 95%, n = 1338 clusters). Cliff rate 0.0541 (95% CI [0.0446, 0.0646] 95%). Within-assay floor 0.0000 (95% CI [0.0000, 0.0217] 95%; 179 pairs, 173 clusters).

On the human single-protein panel the same contrast is 0.0477 (95% CI [0.0313, 0.0643] 95%, n = 17285 clusters). Human cliff rate 0.1539 (95% CI [0.1486, 0.1595] 95%). Human within-assay floor 0.1062 (95% CI [0.0914, 0.1228] 95%; 2241 pairs, 1516 clusters).

Trypanosoma cruzi contrast minus human-panel contrast is 0.0563 (95% CI [-0.0011, 0.1024] 95%, n = 19092 clusters). The interval includes zero. Secondary decision met: False.

The published six-target within-assay false-cliff rate, measured previously on this panel and copied here from `PANEL_MEASURED` rather than re-used as our estimate, is 0.1062 (95% CI [0.0905, 0.1230] 95%). The published cross-document rate is 0.2425 (95% CI [0.2220, 0.2629] 95%). Our human-panel floor is recomputed on a fresh pull. The sensitivity entry tests whether that recomputed interval is separated from the published within-assay figure.

Oversized Trypanosoma cruzi assay groups excluded from the primary cliff rate: 2. Replicate groups refused for size: 8 (94328 pairs not formed).

On assay CHEMBL2028073 (IC50, 222 molecules) our pair loop and `activity_cliffs` report the same similar-pair and cliff counts: library structural cliffs 0, ours 0, library similar pairs 5, ours 5.

## Sensitivity & triangulation

2 of 8 sensitivity analyses did not hold under the pre-registered exclusion rule. An entry holds only when its interval excludes zero. A failed entry is a difference that was not detected, or a contrast that was not separated from zero, as that entry's result states.

- Duplicate deposition kept: Rows carrying potential_duplicate among the phenotypic IC50 and EC50 rows: 0. Contrast 0.1040, interval [0.0529, 0.1432] 95%, n = 1807 clusters, floor clusters 287, structural similar pairs 3270. The interval excludes zero.
- Phenotypic Potency endpoint included: Contrast 0.1092, interval [0.0751, 0.1379] 95%, n = 2115 clusters, floor clusters 514, structural similar pairs 3451. The interval excludes zero.
- Confidence score at least 8: Contrast 0.0000, interval [0.0000, 0.0308] 95%, n = 121 clusters, floor clusters 112, structural similar pairs 9. The interval does not exclude zero. Rows kept 616 against 11272 on the unfiltered phenotypic arm. Low-confidence rows dropped 10656.
- Assay-clustered bootstrap: Contrast 0.1040, interval [0.0478, 0.1652] 95%, n = 382 clusters, floor clusters 21, structural similar pairs 3270. The interval excludes zero.
- Leishmania donovani phenotypic arm: Contrast 0.0541, interval [0.0446, 0.0640] 95%, n = 1338 clusters, floor clusters 173, structural similar pairs 2662. The interval excludes zero.
- PubChem cross-AID potency spread: PubChem cross-AID 1-log rate 0.3339, interval [0.3242, 0.6592] 95%, n = 6 compound clusters, pairs 225310. ChEMBL phenotypic cross-document floor 0.0971, interval [0.0563, 0.1398] 95%. Unpaired difference interval [0.1844, 0.6029] excludes zero.
- Human panel floor versus published six-target floor: Our human within-assay floor 0.1062, interval [0.0914, 0.1228] 95%. Published within-assay rate 0.1062. Difference interval [-0.0148, 0.0166] does not exclude zero.
- Seeded subsample of oversized assay groups: Oversized groups in the primary set: 2. Contrast 0.1014, interval [0.0530, 0.1423] 95%, n = 1859 clusters, floor clusters 287, structural similar pairs 3349. The interval excludes zero.

## Limitations

- ChEMBL records what was published. A compound measured once contributes no replicate pair, and a missing measurement is not evidence that the compound is quiet.
- When the cluster bootstrap of a zero rate has zero width, the reported interval is a one-sided Wilson upper bound on the number of molecule clusters. That bound assumes cluster-level binomial trials and is wider than a pair-level interval would be.
- The floor is the false-positive rate of a cliff rule across a set of same-compound pairs. It folds assay-format differences in with transcription error. It was not subtracted from any pair or any molecule.
- Analogue pairs are formed inside one assay and compared with the within-assay floor. A conventional dataset-wide cliff, which mixes laboratories inside a single median potency, is a different estimand and is not the primary result.
- Assay groups with more than 350 parents are absent from the primary cliff rate. A seeded subsample of those groups is a sensitivity, not the primary.
- Replicate groups larger than 12 measurements are refused. The floor does not include the most-replicated reference compounds.
- Identical Morgan fingerprints include true duplicate structures, stereoisomers the fingerprint cannot see, and bit collisions. All of those are removed from the cliff rate because this representation cannot attribute the potency gap to a structural change.
- The phenotypic arm keeps every confidence score. Many whole-organism assays are legitimately unassigned. Filtering at 8 is reported as a sensitivity because it deletes that annotation class.
- Target organism on an activity row is the assigned target's organism, which is often not the organism in the well. The assay-organism join is the phenotypic definition.
- PubChem triangulation uses up to 6 named compounds that happened to carry a pref_name and a resolvable CID. That is not a sample of the cliff pairs. Cross-AID spread is the matching stratum for different assays, not for within-assay replication.
- Countries are not a factor in these assays. The Latin American link is the disease geography of T. cruzi and Leishmania, not the location of the screening laboratory.

## Related work

Titles below are the strings returned by OpenAlex for the DOI.

- Exploring Activity Cliffs in Medicinal Chemistry (2012). Dagmar Stumpfe, Jürgen Bajorath. DOI `10.1021/jm201706b`. Defines activity cliffs as small structural changes with large potency changes; this brief asks how often a 1-log gap is assay spread.
- Recent Progress in Understanding Activity Cliffs and Their Utility in Medicinal Chemistry (2013). Dagmar Stumpfe, Ye Hu, Dilyana Dimova. DOI `10.1021/jm401120g`. Quantifies how far replicate potency measurements move; this brief uses that spread as the null for a cliff call.
- Activity Cliff Networks for Medicinal Chemistry (2014). Dagmar Stumpfe, Jürgen Bajorath. DOI `10.1002/ddr.21208`. Treats cliffs and matched pairs as structure-activity signal; identical structures and same-compound replicates are separated here before that claim.
- Predicting Activity Cliffs for Autonomous Medicinal Chemistry (2026). Michael F. Cuccarese. DOI `10.48550/arxiv.2604.07560`. Places the 1-log convention in a chemical-similarity framework this analysis keeps, then compares the rate with a same-compound floor.

## What would change our mind

A within-assay contrast whose interval excludes zero on a later ChEMBL release, after the same duplicate-deposition filter, the same identical-fingerprint exclusion, and the same organism-level assay join, would reverse an inconclusive or a null result. Plate-level replicates that were never deposited, if they showed a much tighter within-assay floor on these same assays, would raise the contrast. A cliff definition that first clears the floor only at a higher cut would move the shortlist threshold even if the 1-log contrast stayed inside zero.

## Next steps

Repeat the contrast on Leishmania infantum and Leishmania braziliensis, which are the species behind most Latin American leishmaniasis, once this T. cruzi and L. donovani measurement is stable. Where a series is large enough, replace the fingerprint cliff with a matched-pair transform and cluster on the chemical context. Do not subtract the floor from a single pair.
