# Scaffold potency and the promiscuity confound

**Confidence: 0.42.** Status: completed.

## Question

Among scaffolds that look potent against Trypanosoma cruzi or Leishmania, what share of their apparent advantage disappears once promiscuous compounds and PAINS-flagged structures are removed, and does the ranking of the top scaffolds survive?

## Why it matters for Latin America

Chagas disease and the leishmaniases are concentrated in Latin America, and a scaffold shortlist is often what a small chemistry group uses to decide which analogues to order. This brief is not stratified by country. The scope sentinel is all LATAM because the published chemistry, not a national cohort, is what the shortlist is drawn from. The analysis uses 6477 IC50 or EC50 rows at pChEMBL >= 6 from assays performed on Trypanosoma cruzi or six Leishmania species.

## Pre-registered hypothesis

Among Bemis-Murcko scaffolds with at least 3 distinct canonical SMILES whose median IC50 or EC50 pChEMBL is built from ChEMBL assays performed on Trypanosoma cruzi or a pre-registered Leishmania species (rows with pChEMBL >= 6), removing molecules that carry a PAINS alert or are active at pChEMBL >= 6 against 5 or more distinct ChEMBL targets lowers the Spearman rank correlation of scaffold median pChEMBL, on the intersection of scaffolds that still have at least 3 molecules, so that the scaffold-resampled 95% CI lies entirely below 0.9.

Decision rule: the scaffold-resampled 95% CI for Spearman rho lies entirely below 0.9. Met: false.

## Data

ChEMBL ChEMBL_37 (release date 2026-05-01), activities whose assay organism is one of seven pre-registered names, pChEMBL >= 6, no confidence_score filter on the primary set. Pulled activity rows: 7739. Primary IC50/EC50 rows: 6477. Distinct canonical SMILES in the primary rows: 4368. Parse failures: 0. Acyclic molecules excluded from scaffolds: 50. Qualifying scaffolds (at least 3 molecules): 342, containing 2202 molecules. Intersection after the filter: 303. Promiscuity panel: 4785 molecules, measured 4785, zero 0, unknown to ChEMBL 0, unresolved 0. Truncated promiscuity pages: 0. Confidence-score histogram on primary rows: {"1": 5291, "9": 572, "0": 304, "8": 310}. Assay-type histogram on primary rows: {"F": 5554, "B": 923}. The largest document in the primary rows is CHEMBL1862790 with 657 rows.

Whole-organism phenotypic assays are included. confidence_score 1 is a missing target assignment, not a failed assay, and the primary analysis does not drop it. Rows with confidence_score >= 8: 882.

## Method

Molecule potency is the median pChEMBL of its IC50 and EC50 rows. The scaffold score is the median of those molecule medians. The filter removes a molecule if RDKit marks a PAINS alert, or if promiscuity_panel reports at least 5 distinct ChEMBL targets at pChEMBL >= 6, or if that status is not measured (zero, unresolved, unknown, or missing). An unmeasured status is unclassified, not selective. Spearman rho uses only scaffolds with at least 3 molecules before and after the filter. The change in median scaffold pChEMBL is the median of the filtered scores minus the median of the unfiltered scores on that intersection. The advantage of a top-20 scaffold is its unfiltered score minus the median score of all qualifying scaffolds. After the filter, a scaffold with no remaining molecule has advantage 0; otherwise the advantage uses the filtered score and the same baseline, recomputed inside each bootstrap draw. Uncertainty is a percentile bootstrap with 2000 resamples, seed 7, resampling scaffolds rather than activity rows. A count of distinct scaffolds is not given an interval. The PubChem contrast resolves one CID from the canonical SMILES, checks it with verify_cid, and keeps a molecule only when hit_rate reports a known denominator. Up to 24 molecules are attempted per class and at most 8 measured rates are kept. That cap was fixed in this script before the hit rates were read.

## Results

The filter does not break the scaffold ranking. The Spearman interval lies entirely above 0.9, so the pre-registered decision, which required the interval to lie entirely below 0.9, is not met.

The top-20 advantage-share interval includes 0, so the potency gap of that shortlist is not clearly smaller after the filter.

39 of 342 qualifying scaffolds fall below 3 molecules after the filter. Of the top 20, 0 have no remaining molecule and 2 fall below 3 molecules.

- Spearman rank correlation of scaffold median pChEMBL before versus after removing PAINS-flagged or promiscuous molecules, for Trypanosoma cruzi or Leishmania scaffolds that keep at least 3 molecules: 0.986006 spearman rho ([0.967740, 0.997995] 95%, n=303).
- Change in median scaffold pChEMBL after the PAINS and promiscuity filter, on the same intersection of Trypanosoma cruzi or Leishmania scaffolds: 0.000000 pChEMBL ([-0.025000, 0.025000] 95%, n=303).
- Share of the top-20 scaffold potency advantage that disappears after the PAINS and promiscuity filter, resampling qualifying Trypanosoma cruzi or Leishmania scaffolds: 0.030155 share of advantage ([-0.001418, 0.135815] 95%, n=342).

Bucket counts among molecules in qualifying scaffolds: {"alert": 145, "both": 13, "kept": 1970, "promiscuous": 74}.

## Sensitivity & triangulation

Each Spearman entry uses the hypothesis bar: the interval must lie entirely below 0.9. An entry whose interval lies above 0.9 does not meet that bar. The PubChem contrast uses a different null, a hit-rate difference of 0, and it meets its bar only if that interval lies entirely above 0. An entry that does not meet its bar is marked as such.

0 of 13 sensitivity entries meet their pre-registered bar. The others do not.

- Promiscuity threshold 10 targets at pChEMBL >= 6. Spearman rho 0.989155, 95% CI [0.973933, 0.999208] 95%, n=316 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 26. Top-20 emptied: 0. Top-20 below the size minimum: 1. This entry does not meet the pre-registered bar.
- Promiscuity threshold 3 targets at pChEMBL >= 6. Spearman rho 0.989919, 95% CI [0.974712, 0.997762] 95%, n=261 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 81. Top-20 emptied: 1. Top-20 below the size minimum: 4. This entry does not meet the pre-registered bar.
- Brenk alerts instead of PAINS, same promiscuity rule. Spearman rho 0.991592, 95% CI [0.983359, 0.997198] 95%, n=176 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 166. Top-20 emptied: 5. Top-20 below the size minimum: 8. This entry does not meet the pre-registered bar.
- PAINS only, no promiscuity filter. Spearman rho 0.994605, 95% CI [0.982546, 0.999969] 95%, n=319 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 23. Top-20 emptied: 0. Top-20 below the size minimum: 0. This entry does not meet the pre-registered bar.
- Promiscuity only, no PAINS filter. Spearman rho 0.992380, 95% CI [0.980999, 0.998873] 95%, n=322 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 20. Top-20 emptied: 0. Top-20 below the size minimum: 2. This entry does not meet the pre-registered bar.
- Minimum scaffold size 5 molecules. Spearman rho 0.996908, 95% CI [0.991356, 0.999563] 95%, n=136 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 18. Top-20 emptied: 0. Top-20 below the size minimum: 1. This entry does not meet the pre-registered bar.
- confidence_score >= 8 only. Spearman rho 0.998166, 95% CI [0.987750, 1.000000] 95%, n=32 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 6. Top-20 emptied: 0. Top-20 below the size minimum: 4. This entry does not meet the pre-registered bar.
- Trypanosoma cruzi assays only. Spearman rho 0.988901, 95% CI [0.968102, 0.999365] 95%, n=207 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 21. Top-20 emptied: 0. Top-20 below the size minimum: 1. This entry does not meet the pre-registered bar.
- Leishmania species assays only. Spearman rho 0.975669, 95% CI [0.943024, 0.996706] 95%, n=114 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 23. Top-20 emptied: 7. Top-20 below the size minimum: 9. This entry does not meet the pre-registered bar.
- Drop the single largest document. Spearman rho 0.983402, 95% CI [0.962618, 0.997201] 95%, n=256 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 39. Top-20 emptied: 0. Top-20 below the size minimum: 2. This entry does not meet the pre-registered bar.
- Include Ki with IC50 and EC50. Spearman rho 0.985915, 95% CI [0.969333, 0.996963] 95%, n=326 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 45. Top-20 emptied: 3. Top-20 below the size minimum: 6. This entry does not meet the pre-registered bar.
- Generic Bemis-Murcko carbon skeleton instead of the atom-typed scaffold. Spearman rho 0.980567, 95% CI [0.963798, 0.992827] 95%, n=281 scaffolds in the intersection (2000 of 2000 resamples finite). The interval lies entirely below 0.9: false. Scaffolds lost below the size minimum: 39. Top-20 emptied: 0. Top-20 below the size minimum: 3. This entry does not meet the pre-registered bar.
- PubChem assay hit-rate contrast of promiscuous versus single-target molecules. Mean PubChem assay hit rate, ChEMBL-promiscuous minus single-target: -0.209950 (promiscuous mean 0.790050, n=8 molecules, median assay denominator 19.5, sum of denominators 1459; single-target mean 1.000000, n=8 molecules, median assay denominator 2.0, sum of denominators 15). 95% CI [-0.445190, -0.021959] 95%, resampling molecules within class, 2000 resamples, seed 7. The interval lies entirely above 0: false. This null is a difference of 0, which is not the Spearman bar. An unweighted mean gives a molecule tested in one assay the same weight as one tested in several hundred. This entry does not meet the pre-registered bar.

## Limitations

- ChEMBL stores published measurements. Rows below pChEMBL 6 were not pulled, so the potency distribution is truncated by the pre-registered floor and by the absence of negatives.
- A promiscuity count is a count of distinct ChEMBL targets with a published pChEMBL >= 6. It is not a count of targets the molecule was tested against and failed. Related targets in one family are not collapsed.
- Whole-organism phenotypic assays are kept in the primary set. Their confidence_score is often 1 because no molecular target was assigned. Filtering at confidence_score >= 8 is a sensitivity, and it answers a target-assigned question rather than the phenotypic one.
- Molecules inside a scaffold often share a document. The bootstrap resamples scaffolds, which respects that a scaffold is one shortlist entry, and it does not remove the fact that one paper can still create several scaffolds.
- The single largest primary document is CHEMBL1862790 with 657 IC50 or EC50 rows. Dropping it is a pre-registered sensitivity.
- PAINS alerts were derived from an AlphaScreen panel. Applying them to whole-cell Trypanosoma and Leishmania assays is an extrapolation. Brenk is the pre-registered alternative alert set.
- An unmeasured promiscuity status removes the molecule from every filter that uses the promiscuity rule. Those removals are unclassified, not evidence of promiscuity.
- Ki is excluded from the primary median because a Ki and an IC50 are different measurements. The pre-registered sensitivity puts Ki back in.
- The analysis is not country-specific. all LATAM is the scope sentinel, not a sample of national laboratories.
- The top-20 cutoff, the size minimum of 3, and the rank bar of 0.9 are pre-registered choices. A different shortlist length would be a different estimand.
- Spearman rho is computed only on scaffolds that still have at least 3 molecules after the filter. Scaffolds that shrink below that minimum leave the correlation, so a high rho does not by itself say the top of the shortlist was untouched. The advantage share is the estimand that keeps the original top 20, including scaffolds that empty.
- In the PubChem sample the single-target class has median assay denominator 2.0 and the promiscuous class 19.5. A hit rate of 1 on a denominator of 1 or 2 is not a selectivity measurement. The unweighted mean gives those molecules the same weight as a compound with hundreds of assays, so this contrast does not corroborate the ChEMBL target counts.

## Related work

- Daniel Ion, George Mihai Nițulescu (2019). Drugs and PAINs: A DrugBank analysis of pan-assay interference compounds. Addresses pan-assay interference or frequent-hitter behaviour, which is the confound this brief quantifies on parasite scaffolds.
- Peter W. Kenny (2017). Comment on The Ecstasy and Agony of Assay Interference Compounds. Addresses pan-assay interference or frequent-hitter behaviour, which is the confound this brief quantifies on parasite scaffolds.
- Lewis R. Vidler, Ian A. Watson, Brandon J. Margolis, David J. Cummins (2018). Investigating the Behavior of Published PAINS Alerts Using a Pharmaceutical Company Data Set. Addresses pan-assay interference or frequent-hitter behaviour, which is the confound this brief quantifies on parasite scaffolds.
- Erik Gilberg, Dagmar Stumpfe, Jürgen Bajorath (2017). Activity profiles of analog series containing pan assay interference compounds. Addresses pan-assay interference or frequent-hitter behaviour, which is the confound this brief quantifies on parasite scaffolds.

## What would change our mind

A scaffold-resampled Spearman interval lying entirely above 0.9 would say the ranking is preserved at the pre-registered bar. An advantage-share interval covering 0 would say the top-20 potency gap is not clearly reduced. A PubChem hit-rate difference whose interval covered 0, or sat entirely below 0, would say the ChEMBL target count is not tracking deposited screening promiscuity in this sample. Collapsing targets to protein families before the count of 5, if that flip moved the Spearman interval across 0.9, would also change the decision.

## Next steps

Repeat the target count after collapsing ChEMBL protein-family lineages, and recompute the top-20 shortlist on the molecules that remain, with the document of origin kept as a blocking factor. A matched-pair analysis inside the scaffolds that lose the most median pChEMBL would separate a single promiscuous analogue from a promiscuous series.
