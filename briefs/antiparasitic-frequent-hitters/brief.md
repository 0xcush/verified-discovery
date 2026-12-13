# How much of the antiparasitic hit literature is a frequent hitter?

**Status:** completed. **Confidence:** 0.25.

## Question

Among compounds reported active at pChEMBL >= 6 against Trypanosoma cruzi or Leishmania, what fraction are promiscuous (at least 10 unrelated target families), and is that fraction higher than for human cyclic-nucleotide phosphodiesterases?

## Why it matters for Latin America

Chagas disease and leishmaniasis are concentrated in Latin America, and the published chemical starting points are a scarce input to a small discovery effort. Molecules that are active on many unrelated targets — frequent hitters, aggregators, redox-cyclers — inflate those hit lists. The fraction that a screener should discount is the question. The bioactivity rows are global ChEMBL records, not a country sample. The country list is the Latin American endemic setting this measurement is meant to inform.

## Pre-registered hypothesis

The pre-registered hypothesis says the promiscuity proportion among molecules active at pChEMBL >= 6 on Trypanosoma cruzi or a listed Leishmania organism is higher than the same proportion among molecules active at that threshold on a human cyclic-nucleotide phosphodiesterase. Promiscuous means at least 10 unrelated target families. The decision rule is a document-clustered 95% bootstrap interval for the difference, in percentage points, lying entirely above 0 (4000 resamples, seed 7). The rule is not met. The primary difference is 0.75 percentage points (95% CI -0.27 to 1.94; n = 400 antiparasitic molecules and 400 phosphodiesterase molecules).

## Data

ChEMBL ChEMBL_37 (release date 2026-05-01), REST base https://www.ebi.ac.uk/chembl/api/data. Antiparasitic activities at pChEMBL >= 6: 8002 rows, 5088 molecules, 691 documents, 1330 assays, across 16 organism strings. Assay types on those rows: functional (F) 7021, binding (B) 981. Human cyclic-nucleotide phosphodiesterase targets kept: 22 (excluded by the name rule: 18). Phosphodiesterase activities at pChEMBL >= 6: 26088 rows, 14341 molecules, 644 documents. Analysis samples: 400 and 400 molecules (cap 400; antiparasitic sample drawn: true; phosphodiesterase sample drawn: true). Molecules present in both populations: 2. Profile rows used for the tally: 2329. Truncated molecule histories excluded: antiparasitic 0, phosphodiesterase 0. Fetch misses excluded: antiparasitic 0, phosphodiesterase 0.

No confidence_score cutoff was applied. On antiparasitic assays that joined, confidence_score 1 (whole-organism, no molecular target assigned) covers 1158 of 1330 assays. Unjoined antiparasitic assays: 0. On phosphodiesterase assays that joined, confidence_score 9 covers 1156 of 1435 assays. Unjoined phosphodiesterase assays: 0.

## Method

A molecule enters the antiparasitic cohort if it has at least one activity with a pChEMBL value at or above 6 and target_organism in the pre-registered list. It enters the comparator if it has such an activity on a kept human cyclic-nucleotide phosphodiesterase target. The unrelated-family tally counts distinct normalized target_pref_name values among that molecule's database-wide activities at pChEMBL >= 6, after dropping any family that includes a cohort-defining activity (a listed parasite organism, or a kept phosphodiesterase target). Orthologs that share a normalized name count once. The primary pools every standard type ChEMBL has already mapped onto pChEMBL; IC50 and EC50 are a sensitivity, not the primary filter. The point estimate is the difference of the two sample proportions, in percentage points. The interval resamples document_chembl_id clusters inside each analysis sample. The entry document is the cohort activity with the highest pChEMBL, breaking ties by the smallest activity_id. Cohen's h for the two proportions is 0.1003 (negligible). An iid Wilson interval is stored beside each proportion and is not the decision interval: antiparasitic 0.39 to 2.54, phosphodiesterase 0.04 to 1.40.

## Results

The pre-registered decision rule is not met. Antiparasitic promiscuity is 1.00% (95% CI 0.22 to 2.05; 4 of 400 molecules; 179 document clusters). Phosphodiesterase promiscuity is 0.25% (95% CI 0.00 to 0.85; 1 of 400 molecules; 195 document clusters). The difference, antiparasitic minus phosphodiesterase, is 0.75 percentage points (95% CI -0.27 to 1.94). Median unrelated-family tally: antiparasitic 0.0, phosphodiesterase 0.0.

These are counts of published ChEMBL activity records, not of how many targets each molecule was tested against. A molecule assayed only on the parasite cannot record an unrelated active, so absence of promiscuity is not evidence of selectivity.

## Sensitivity and triangulation

10 of 12 sensitivity analyses did not hold. A sensitivity holds only when its own 95% interval lies entirely above 0. Intervals that include 0, or arms below the pre-registered size floor, did not hold. Compound contrasts resample document_chembl_id. The literature share resamples publication-year blocks, because a Newcombe interval on the hit counts would treat each MEDLINE record as an independent trial.

- Threshold 5 unrelated target families: difference 2.75 percentage points (95% CI 1.12 to 4.79; n = 400 and 400). The interval lies entirely above 0.
- Distinct target_chembl_id without pref_name collapse at threshold 10: difference 0.75 percentage points (95% CI -0.27 to 1.94; n = 400 and 400). The interval does not lie entirely above 0.
- Cohort entry restricted to assay_type F: not estimable (empty arm (n_antiparasitic=360, n_phosphodiesterase=0)). This check did not meet the decision rule.
- Cohort entry restricted to assay_type B: difference -0.25 percentage points (95% CI -0.85 to 0.00; n = 48 and 395). The interval does not lie entirely above 0.
- IC50 and EC50 only: difference 0.86 percentage points (95% CI 0.00 to 2.08; n = 349 and 311). The interval does not lie entirely above 0.
- Drop activities with a non-null data_validity_comment: difference 0.75 percentage points (95% CI -0.27 to 1.94; n = 400 and 400). The interval does not lie entirely above 0.
- Drop activities flagged potential_duplicate: difference 0.75 percentage points (95% CI -0.25 to 1.93; n = 400 and 400). The interval does not lie entirely above 0.
- Strict across-organisms tally of 10 distinct target organisms: difference 0.25 percentage points (95% CI 0.00 to 0.89; n = 400 and 400). The interval does not lie entirely above 0.
- Drop the largest document cluster in each cohort: difference 0.87 percentage points (95% CI -0.25 to 2.10; n = 352 and 381). The interval does not lie entirely above 0.
- Remove molecules present in both cohorts: difference 0.75 percentage points (95% CI -0.26 to 1.91; n = 399 and 400). The interval does not lie entirely above 0.
- PAINS alert rate within the antiparasitic sample: not estimable (n_promiscuous=4, n_other=396, document clusters=179; need at least 40 in each arm and 10 clusters). This check did not meet the decision rule.
- Europe PMC artefact-mention share: difference 0.27 percentage points (year-block 95% CI 0.13 to 0.42; n = 100209 and 123566). The pre-registered Newcombe interval on the unpartitioned hit counts is 0.27 percentage points (0.19 to 0.34) and treats each hit as an independent trial. Dated coverage is 100.00% and 100.00% of the two base counts, across 11 paired year blocks. Block sums minus unpartitioned base counts: 2 and 1 records, accepted within a slack of 25. The interval lies entirely above 0.

Europe PMC counts papers, not compounds. It is a second source and a different estimand. No second database here records the same molecule-level unrelated-target tally, so the confidence cap is 0.60. Deviation from the pre-registration: the literature sensitivity is decided by the year-block interval, and only when dated blocks cover at least 80 percent of each unpartitioned base count. The Newcombe interval named in the data plan is stored beside it and is not that decision.
Unpartitioned base hit counts: 100207 and 123565. Dated papers inside the year blocks: 100209 and 123566.

## Limitations

- ChEMBL stores published actives. A molecule tested in a single parasite assay cannot accumulate unrelated targets, so a low tally is not evidence of selectivity. The phosphodiesterase series are optimized ligands and are profiled differently from phenotypic hit lists; that difference in testing breadth is confounded with assay artefact.
- Antiparasitic assays are mostly whole-organism. Of 1330 joined assays, 1158 have confidence_score 1, which means ChEMBL assigned no molecular target. Unjoined assays: 0. The primary analysis does not filter on confidence_score, because that filter would delete the phenotypic set. Phosphodiesterase joined assays: 1435, of which 1156 have confidence_score 9. Unjoined: 0.
- The family key is a normalized target_pref_name, not a ChEMBL protein class or a Pfam family. Two unrelated proteins that share a name collapse, and a parasite protein and a human protein with the same name collapse into one cohort-defining family. Orthologs with different pref_names can count as unrelated.
- The analysis scores a simple random sample of at most 400 molecules per cohort (antiparasitic population 5088, phosphodiesterase population 14341). The interval resamples documents inside that sample. It is not a census of every published active.
- pChEMBL pools standard types (IC50, EC50, Ki, Kd, Potency and others). The primary follows the pre-registered pChEMBL threshold and does not restrict the type. The IC50/EC50 sensitivity is the comparable-potency check.
- The unit is molecule_chembl_id. The scored antiparasitic sample has 400 parent molecules among 400 molecule ids, and the phosphodiesterase sample has 400 parents among 400 molecule ids. In this sample every molecule id is its own parent, so salt splitting does not add rows.
- Europe PMC artefact-mention shares count MEDLINE papers, not molecules, and do not measure the unrelated-target tally. The decision interval resamples paired FIRST_PDATE year blocks. The pre-registered Newcombe interval treats each hit as an independent trial and is stored, not used to mark the sensitivity as held. No second compound-level source was available. Confidence is capped for that reason.
- The assay_type F sensitivity asks for cohort entry on a functional assay. The phosphodiesterase class is binding assays, so an empty comparator arm is the class having no functional entry in the sample. An empty arm is not a measured difference of zero.
- The comparator is the human cyclic-nucleotide phosphodiesterase class because that class is small enough to pull completely. It is not a random sample of human targets, and kinases were not used because several single kinases already exceed five thousand binding actives.
- A majority of the pre-registered sensitivity analyses did not hold, so the primary contrast is not robust.
- The pre-registered decision rule was not met. The interval for the primary difference does not lie entirely above 0, so this brief does not claim that antiparasitic actives are more promiscuous than phosphodiesterase actives.

## Related work

- Stephen J. Capuzzi, Eugene N. Muratov, Alexander Tropsha (2017). Phantom PAINS: Problems with the Utility of Alerts for P an- A ssay IN terference Compound S. Peer-reviewed context for frequent-hitter and assay-interference filters in screening collections. Cited as motivation, not as a numerical benchmark. DOI 10.1021/acs.jcim.6b00465.
- Imanol Peña, M. Pilar Manzano, Juan Cantizani, Albane Kessler (2015). New Compound Sets Identified from High Throughput Phenotypic Screening Against Three Kinetoplastid Parasites: An Open Resource. Peer-reviewed context for frequent-hitter and assay-interference filters in screening collections. Cited as motivation, not as a numerical benchmark. DOI 10.1038/srep08771.
- Esther Bettiol, Marie I. Samanovic, Andrew S. Murkin, Jayne Raper (2009). Identification of Three Classes of Heteroaromatic Compounds with Activity against Intracellular Trypanosoma cruzi by Chemical Library Screening. Peer-reviewed context for frequent-hitter and assay-interference filters in screening collections. Cited as motivation, not as a numerical benchmark. DOI 10.1371/journal.pntd.0000384.
- Julio Alonso-Padilla, Ana Rodrı́guez (2014). High Throughput Screening for Anti–Trypanosoma cruzi Drug Discovery. Peer-reviewed context for frequent-hitter and assay-interference filters in screening collections. Cited as motivation, not as a numerical benchmark. DOI 10.1371/journal.pntd.0003259.
- Peter W. Kenny (2017). Comment on The Ecstasy and Agony of Assay Interference Compounds. Peer-reviewed context for frequent-hitter and assay-interference filters in screening collections. Cited as motivation, not as a numerical benchmark. DOI 10.1021/acs.jcim.7b00313.

The result does not re-estimate those papers. Baell-type PAINS filters and frequent-hitter catalogues motivate the tally; they are not a numerical benchmark this brief claims to match.

## What would change our mind

The pre-registered decision rule is not met, so this brief does not claim that the antiparasitic proportion is higher. The claim would be supported only by a document-clustered 95% interval for the same difference lying entirely above 0, with both arms still at least 80 molecules and 15 document clusters. The assay_type B difference is -0.25 percentage points (95% CI -0.85 to 0.00). A source of inactive results that conditioned the unrelated-target tally on targets tested, and that then produced a document-clustered interval lying entirely above 0, would support reading a gap as assay artefact rather than as a difference in how widely the two series were profiled.

## Next steps

Join ChEMBL protein classifications so the family key is not a pref_name proxy, and repeat the contrast on a second biochemical class once a full kinase pull is affordable. Conditioning on the number of distinct assays per molecule requires inactive results this cache does not have.

## Revision notes

A fresh run into a separate output directory wrote result.json and then exited because validation looks for prereg.json beside that output. The script now copies the existing pre-registration beside the output before validation. The pre-registration file is unchanged.
The literature sensitivity had called MEDLINE hit counts document clusters and had used a Newcombe interval that treats each hit as an independent trial. The decision interval is now a bootstrap over paired publication-year blocks. The Newcombe interval is still stored. That literature share is not drawn on the compound-level forest plot.
The parent-molecule limitation now states the parent counts in the two scored samples. The section on what would change the conclusion now matches a primary interval that includes 0.
