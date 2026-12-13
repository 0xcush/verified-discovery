# Activity cliffs and the measurement floor

**Question.** At Morgan Tanimoto >= 0.8 and an absolute pChEMBL gap of 1.0, what fraction of the within-assay cliff rate on whole-organism Trypanosoma cruzi assays is the same-compound measurement floor, and does that contrast differ from a pre-registered human target panel?

**Status.** completed. Confidence 0.46.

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

Intervals resample clusters with `stats.bootstrap_ci` (seed 7, 800 resamples). Each cluster is stored as its pair-success count and its pair count, which is the same proportion as resampling the pairs and is the unit the interval uses. Analogue pairs are clustered on the lexicographically smaller parent. Replicate pairs are clustered on `(parent, target, standard type)`. The contrast interval resamples the union of those two cluster sets when both sides move. When a side's cluster bootstrap has zero width, that side is reported with a one-sided Wilson upper bound on its molecule clusters, and the contrast is not given a Wilson bound on the pooled cluster count. If only the floor is stuck at zero, the contrast lower bound is the cliff lower bound minus the floor's Wilson upper. If both sides are stuck at zero, the contrast is not estimated. The set-level rate ratio is the floor divided by the cliff rate. It describes two different pair sets. It is not subtracted from any pair, and a zero-width bootstrap of that ratio is not published as an interval.

The cut sweep is 0.5, 1.0, 1.5, 2.0, 2.5 and 3.0. The reported cut is the smallest of these at which the cliff-rate interval lies entirely above the floor interval. The grid starts at 0.5, so a reported cut of 0.5 is the bottom of the grid. Non-overlap of the two marginal intervals is a stronger condition than a contrast interval that excludes zero. The primary decision stays on the 1.0 contrast.

Distinct-item counts (how many scaffolds, how many assays) are reported as counts without a bootstrap interval. The rates above are proportions of pairs, which the cluster bootstrap can carry.

## Results

Two decisions were pre-registered. The secondary comparison, Trypanosoma cruzi contrast minus the human-panel contrast, is 0.0563 (95% CI [-0.0011, 0.1024] 95%, n = 19092 clusters). That interval includes zero. Secondary decision met: False. The headline below is the primary within-assay contrast only. Figure 2 plots the arm difference beside the three arm contrasts.

On Trypanosoma cruzi functional IC50 and EC50 rows, the within-assay contrast (cliff rate excluding identical fingerprints, minus the within-assay false-cliff rate) is 0.1040 (95% CI [0.0529, 0.1432] 95%, n = 1807 clusters). The interval excludes zero. Primary decision met: True.

The cliff rate is 0.1474 (95% CI [0.1300, 0.1642] 95%; 482 of 3270 structural similar pairs; 1520 molecule clusters). The within-assay noise floor is 0.0434 (95% CI [0.0080, 0.0912] 95%; 18 of 415 replicate pairs; 287 molecule clusters).

Those replicate pairs come from 21 assays. Those assays contain 13 of 482 one-log cliffs and 105 of 3270 structural similar pairs. The other 469 cliffs sit in assays that contributed no within-assay replicate pair. The primary contrast therefore transports this floor onto the remaining cliff assays.

Restricted to the 21 overlap assays, the cliff rate is 0.1238 (95% CI [0.0673, 0.1889] 95%; 13 of 105 structural similar pairs; n = 74 clusters). The overlap contrast, that cliff rate minus the same within-assay floor, is 0.0804 (95% CI [0.0010, 0.1514] 95%, n = 361 clusters). That interval excludes zero. This is the same-assay reading. It is not the pre-registered primary contrast.

Of 18 within-assay pairs at or above 1 log, 14 are in assay CHEMBL2448754 and 10 are parent CHEMBL2448750 on CHEMBL368 (IC50, 21 pairs in that molecule cluster).

Dropping CHEMBL2448754 leaves a within-assay floor of 0.0132 (95% CI [0.0000, 0.0315] 95%; 4 of 303 pairs; n = 261 clusters).

Dropping parent CHEMBL2448750 leaves a within-assay floor of 0.0203 (95% CI [0.0052, 0.0368] 95%; 8 of 394 pairs; n = 286 clusters).

Clustering the same within-assay pairs by assay gives a floor of 0.0434 (95% CI [0.0038, 0.0867] 95%, n = 21 assays).

Assay CHEMBL1863510 (IC50, 667 parents) is excluded from the cliff rate by the 350-parent cap and still contributes 54 of 415 within-assay floor pairs. Floor pairs from all oversized cliff assays: 54.

The set-level rate ratio, within-assay floor divided by cliff rate, has 95% CI [0.0548, 0.6232] 95% around 0.2943 (n = 1807 clusters). The interval is wide. The two rates are different pair sets. The ratio is not a share of cliffs removed from any pair.

On the human panel the same descriptive ratio is 0.6900 (95% CI [0.5855, 0.7960] 95%, n = 17285 clusters). That comparison was not pre-registered and is not a decision.

Identical-fingerprint pairs at the similarity threshold: 515, of which 83 would have been called cliffs at the 1-log cut. Same-SMILES pairs among those identical fingerprints: 0. They are excluded from the cliff rate.

Within-assay median absolute delta pChEMBL on the Trypanosoma cruzi replicate pairs is 0.0800 (95% CI [0.0600, 0.1151] 95%, n = 287 clusters).

Marginal cliff-above-floor separation holds at cuts 0.5, 1.0 (2 of 6). It is lost at 1.5, 2.0, 2.5, 3.0. The smallest separating cut in this grid is 0.5, and 0.5 is the bottom of the pre-registered grid, not a shortlist threshold. The primary decision remains the 1.0 contrast interval.

On Leishmania donovani functional IC50 and EC50 rows the same within-assay contrast is 0.0541 (95% CI [0.0229, 0.0646] 95%, n = 1338 clusters). Cliff rate 0.0541 (95% CI [0.0446, 0.0646] 95%). Within-assay floor 0.0000 (95% CI [0.0000, 0.0217] 95%; 179 pairs, 173 clusters).
That L. donovani contrast interval is the cliff cluster-bootstrap interval shifted by the floor's one-sided Wilson upper bound. The floor cluster bootstrap has zero width, so Figure 2 draws a shifted bound for that arm.

On the human single-protein panel the same contrast is 0.0477 (95% CI [0.0313, 0.0643] 95%, n = 17285 clusters). Human cliff rate 0.1539 (95% CI [0.1486, 0.1595] 95%). Human within-assay floor 0.1062 (95% CI [0.0914, 0.1228] 95%; 2241 pairs, 1516 clusters).

The arm-difference interval is the secondary decision stated at the start of Results and drawn as the fourth bar of Figure 2.

The published six-target within-assay false-cliff rate, measured previously on this panel and copied here from `PANEL_MEASURED` rather than re-used as our estimate, is 0.1062 (95% CI [0.0905, 0.1230] 95%). The published cross-document rate is 0.2425 (95% CI [0.2220, 0.2629] 95%). Our human-panel floor is recomputed on a fresh pull. The sensitivity entry scores agreement when the published point lies inside that recomputed interval.

Kept IC50/EC50 rows with no target id: 0. Those rows can enter analogue pairs and do not enter replicate groups, because a replicate group requires a target id.

Oversized Trypanosoma cruzi assay groups excluded from the primary cliff rate: 2. Replicate groups refused for size: 8 (94328 pairs not formed). Of those refused pairs, 2 are within-assay (0 reach 1 log) and 93593 enumerated pairs are cross-document (17133 reach 1 log). The primary within-assay floor does not include the refused groups. Figure 3's cross-document bars are the pairs the size cap kept.

Enumerated refused cross-document pairs: 17133 of 93593 at 1 log, rate 0.1831 (95% CI [0.1451, 0.2075] 95%, n = 8 clusters). Included plus enumerated refused pairs: 17250 of 94798, rate 0.1820 (95% CI [0.0926, 0.1863] 95%, n = 524 clusters). The largest refused group is BENZNIDAZOLE (CHEMBL110) on CHEMBL368, with 84627 enumerated cross-document pairs and 15639 at 1 log. The diamond in Figure 3 is that pooled rate. The within-assay bar is unchanged.

On the largest included assay `CHEMBL2028073` (IC50, 222 molecules) the pair loop and `activity_cliffs` report the same similar-pair and cliff counts: library structural cliffs 0, ours 0, library similar pairs 5, ours 5.

On the cliff-bearing assay `CHEMBL3110415` (IC50, 38 molecules) the pair loop and `activity_cliffs` report the same similar-pair and cliff counts: library structural cliffs 80, ours 80, library similar pairs 203, ours 203.

## Sensitivity & triangulation

3 of 11 sensitivity analyses did not hold. A contrast entry holds only when its interval excludes zero. The published-floor entry holds when the published point lies inside the recomputed interval. The Potency entry does not hold when the parent cap removes most Potency rows, because that screen was not tested on its own. A failed entry is a difference that was not detected, a contrast that was not separated from zero, or an endpoint the cap did not test, as that entry's result states.

- Duplicate deposition kept: Rows carrying potential_duplicate among the phenotypic IC50 and EC50 rows: 0. Contrast 0.1040, interval [0.0529, 0.1432] 95%, n = 1807 clusters, floor clusters 287, structural similar pairs 3270. The interval excludes zero.
- Phenotypic Potency endpoint included: Contrast 0.1092, interval [0.0751, 0.1379] 95%, n = 2115 clusters, floor clusters 514, structural similar pairs 3451. The interval excludes zero. Potency rows kept 30566. The 350-parent cap removes 30204 of 30566 Potency rows. Structural similar pairs 3451 against 3270 on the IC50/EC50 arm. Those capped rows are the Potency screen, so this entry does not test that endpoint on its own and does not hold.
- Confidence score at least 8: The contrast is not estimable. not estimable: cliff side and floor side both have a zero-width cluster bootstrap, so no contrast interval is reported. Cliff pairs 0 of 9. Cliff-side Wilson interval on those pairs [0.0000, 0.2991] 95%. Within-assay replicate pairs 116, floor-side Wilson interval on those pairs [0.0000, 0.0321] 95%. Rows kept 616 against 11272 on the unfiltered phenotypic arm. Low-confidence rows dropped 10656. Rows on CHEMBL368 inside this slice: 0. The confidence filter drops the unassigned whole-organism target rather than repeating the primary sample. Leading targets by row count: CHEMBL1075110 373, CHEMBL4662925 152, CHEMBL4662930 69, CHEMBL4662926 21, CHEMBL3593 1.
- Assay-clustered bootstrap: Contrast 0.1040, interval [0.0478, 0.1652] 95%, n = 382 clusters, floor clusters 21, structural similar pairs 3270. The interval excludes zero.
- Leishmania donovani phenotypic arm: Contrast 0.0541, interval [0.0229, 0.0646] 95%, n = 1338 clusters, floor clusters 173, structural similar pairs 2662. The interval excludes zero. The within-assay floor is 0.0000 on 179 pairs and its cluster bootstrap has zero width, so the published upper bound is 0.0217. The contrast lower bound is the cliff lower bound minus that upper bound.
- PubChem cross-AID potency spread: Within-AID 1-log rate 0.1500, interval [0.0000, 0.2571] 95%, n = 5 compound clusters, pairs 20. ChEMBL within-assay floor 0.0434, interval [0.0080, 0.0912] 95%. Unpaired difference interval [-0.0912, 0.2491] does not exclude zero. Per CID, BENZNIDAZOLE CID 31593: cross-AID 61426 of 189420 pairs, within-AID 0 of 1; NIFURTIMOX CID 6842999: cross-AID 11672 of 32640 pairs, within-AID 0 of 6; POSACONAZOLE CID 468595: cross-AID 2065 of 3003 pairs, within-AID 0 of 1; KETOCONAZOLE CID 47576: cross-AID 7 of 10 pairs, within-AID 3 of 11; MEGAZOL CID 29698: cross-AID 60 of 171 pairs, within-AID 0 of 1; BRAZILIZONE A CID 136180640: cross-AID 0 of 66 pairs, within-AID 0 of 0. Cross-AID pairs 225310, of which BENZNIDAZOLE CID 31593 contributes 189420. That cross-AID stratum is not the within-assay estimand. Refused ChEMBL replicate groups contain 2 within-assay pairs (0 at 1 log) and 93593 enumerated cross-document pairs (17133 at 1 log). Six named drugs are a convenience sample, not a sample of the cliff pairs. Seeded subsample of the refused groups gives a cross-document rate 0.0923, interval [0.0570, 0.1330] 95%, n = 524 clusters. That subsample is not the decision for this entry.
- Human panel floor versus published six-target floor: Our human within-assay floor 0.1062, interval [0.0914, 0.1228] 95%. Published within-assay rate 0.1062. The published point lies inside the recomputed interval. Difference interval [-0.0148, 0.0166] does not exclude zero. This entry is scored on whether the published point lies inside the recomputed interval.
- Seeded subsample of oversized assay groups: Oversized groups in the primary set: 2. Contrast 0.1014, interval [0.0530, 0.1423] 95%, n = 1859 clusters, floor clusters 287, structural similar pairs 3349. The interval excludes zero.
- Cliff rate on assays that supply within-assay replicates: Overlap assays 21. One-log cliffs inside those assays 13 of 482. Structural similar pairs inside those assays 105 of 3270. Restricted contrast 0.0804, interval [0.0010, 0.1514] 95%, n = 361 clusters. The interval excludes zero. The primary contrast still pools cliff assays that contributed no within-assay replicate pair.
- Leave-one-assay within-assay floor: Dropped CHEMBL2448754. Remaining false cliffs 4 of 303 pairs, 261 clusters. Floor 0.0132, interval [0.0000, 0.0315] 95%, n = 261 clusters. Cliff-rate interval [0.1300, 0.1642] 95%. The floor interval lies entirely below the cliff-rate interval.
- Leave-one-molecule-cluster within-assay floor: Dropped CHEMBL2448750. Remaining false cliffs 8 of 394 pairs, 286 clusters. Floor 0.0203, interval [0.0052, 0.0368] 95%, n = 286 clusters. Cliff-rate interval [0.1300, 0.1642] 95%. The floor interval lies entirely below the cliff-rate interval.

## Limitations

- ChEMBL records what was published. A compound measured once contributes no replicate pair, and a missing measurement is not evidence that the compound is quiet.
- When the cluster bootstrap of a zero rate has zero width, that rate is reported with a one-sided Wilson upper bound on its molecule clusters. A contrast is not given that bound on the pooled cluster count. If the floor alone is stuck at zero, the contrast lower bound subtracts the floor's Wilson upper from the cliff lower bound. If both sides are stuck at zero, the contrast is not estimated.
- Rows with no target_chembl_id stay in the analogue-pair table and are skipped when replicate groups are built. The count is n_rows_no_target on each arm.
- Replicate groups above the size cap are absent from the primary floor. Almost all of the pairs those groups would have formed are cross-document. The within-assay pair count inside them is in refused_census.
- The floor is the false-positive rate of a cliff rule across a set of same-compound pairs. It folds assay-format differences in with transcription error. It was not subtracted from any pair or any molecule.
- The primary contrast pools cliff pairs from every included assay and replicate pairs from the assays that happen to contain a within-assay repeat. Most one-log cliffs sit outside that replicate-assay set, so the primary contrast transports the floor onto assays that did not supply it. The overlap-restricted contrast is the same-assay reading.
- The within-assay false-cliff count can concentrate in one assay and one parent. The leave-one-assay and leave-one-molecule floors are the check on that concentration.
- The cross-document bar in Figure 3 is the rate on pairs the size cap kept. The diamond is the cluster-bootstrap rate after enumerated refused pairs are added. Groups above 800 measurements are not in that diamond.
- Analogue pairs are formed inside one assay and compared with the within-assay floor. A conventional dataset-wide cliff, which mixes laboratories inside a single median potency, is a different estimand and is not the primary result.
- Assay groups with more than 350 parents are absent from the primary cliff rate. A seeded subsample of those groups is a sensitivity, not the primary.
- Replicate groups larger than 12 measurements are refused. The floor does not include the most-replicated reference compounds.
- Identical Morgan fingerprints include true duplicate structures, stereoisomers the fingerprint cannot see, and bit collisions. All of those are removed from the cliff rate because this representation cannot attribute the potency gap to a structural change.
- The phenotypic arm keeps every confidence score. Many whole-organism assays are legitimately unassigned. Filtering at 8 is reported as a sensitivity because it deletes that annotation class.
- Target organism on an activity row is the assigned target's organism, which is often not the organism in the well. The assay-organism join is the phenotypic definition.
- PubChem uses up to 6 named compounds that happened to carry a pref_name and a resolvable CID. That is a convenience sample of reference drugs, not a sample of the cliff pairs. The sensitivity decision compares the within-AID rate with the ChEMBL within-assay floor. Cross-AID spread is a different stratum and does not decide the entry.
- Countries are not a factor in these assays. The Latin American link is the disease geography of T. cruzi and Leishmania, not the location of the screening laboratory.

## Related work

Titles below are the strings returned by OpenAlex for the DOI.

- The Experimental Uncertainty of Heterogeneous Public Ki Data (2012). Christian Krämer, Tuomo Kalliokoski, Peter Gedeck. DOI `10.1021/jm300131x`. Measures experimental uncertainty in heterogeneous public Ki compilations and treats that uncertainty as a ceiling on model accuracy. This brief uses a same-compound false-cliff rate as the null for a 1-log call. The paper is about pooled Ki values, not T. cruzi phenotypic assays.
- Comparability of Mixed IC50 Data – A Statistical Analysis (2013). Tuomo Kalliokoski, Christian Krämer, Anna Vulpetti. DOI `10.1371/journal.pone.0061007`. Analyses how public IC50 values compare once measurements from different assays are mixed. This brief forms analogue pairs inside one assay so that mixture is not the primary estimand.
- Advances in exploring activity cliffs (2020). Dagmar Stumpfe, Huabin Hu, Jürgen Bajorath. DOI `10.1007/s10822-020-00315-z`. Reviews activity cliffs as pairs of structurally similar compounds with a large potency difference, and how those pairs are explored in medicinal chemistry. The abstract does not report a same-compound noise floor.
- Predicting Activity Cliffs for Autonomous Medicinal Chemistry (2026). Michael F. Cuccarese. DOI `10.48550/arxiv.2604.07560`. Describes a position-level matched-pair model for where a small structural change shifts potency, using SALI on ChEMBL targets. The abstract does not compare a cliff rate with a same-compound measurement floor.

## What would change our mind

The primary 1-log contrast interval excludes zero on this release. It would stop being support for a 1-log shortlist if a later ChEMBL release, under the same duplicate filter, the same identical-fingerprint exclusion and the same organism-level assay join, moved that interval onto zero. The marginal intervals already overlap at 1.5, 2.0, 2.5 and 3.0, so a higher cut is not separated from the floor on this grid. The human-panel difference already includes zero, so a claim that these phenotypic screens differ from that panel is unsupported here. A deposited plate-level file that tightened the within-assay floor enough to push the 1-log contrast interval onto zero would reverse the primary call.

## Next steps

Repeat the contrast on Leishmania infantum and Leishmania braziliensis, which are the species behind most Latin American leishmaniasis. Where a series is large enough, replace the fingerprint cliff with a matched-pair transform and cluster on the chemical context. Do not subtract the floor from a single pair.

## Revision notes

This revision reports the overlap between cliff assays and the assays that supply the within-assay floor, the cliff rate and contrast restricted to that overlap, and leave-one-assay and leave-one-molecule floors. Results name the assay and the parent that hold most of the one-log replicate pairs, and the oversized assay that still contributes floor pairs. Figure 3 keeps the size-capped stratum bars and adds the T. cruzi cross-document rate after enumerated refused pairs are included. Figure 1 names cuts whose floor bar is a Wilson upper bound. Figure 2 names the L. donovani bar as a Wilson-shifted bound when the floor bootstrap has zero width. The published-floor sensitivity is scored as concordance when the published point lies inside the recomputed interval. The Potency sensitivity does not hold when the parent cap removes most Potency rows. The primary decision is still the pre-registered pooled contrast.
