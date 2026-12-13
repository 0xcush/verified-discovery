# Target-similarity ranking of approved drugs against recorded T. cruzi activity

Confidence: 0.3

## Question

Among approved small molecules in ChEMBL with no use of their own Trypanosoma cruzi activity in the score, which have a Homo sapiens mechanism target whose ESM-2 embedding neighbour is a ChEMBL-druggable T. cruzi protein, and does that ranking recover the approved molecules ChEMBL already records as active when those labels are held out of the score?

## Why it matters for Latin America

Chagas disease, caused by Trypanosoma cruzi, is a Latin American public-health problem with a thin clinical pipeline. A ranking that rediscovers molecules already known to be active, under a pre-registered null, is a minimum test before anyone treats an unlabelled high rank as a repurposing hypothesis. The country list on this brief is the Latin American scope of that question. The estimate is not stratified by country.

## Pre-registered hypothesis

The estimand is ROC AUC minus one half for an ESM-2 35M maximum-cosine ranking. The positive class is a parent molecule with at least one qualifying T. cruzi activity at pChEMBL >= 5. The decision rule requires at least 12 evaluable positives and a target-cluster bootstrap interval for the difference that lies entirely above zero. That rule is not met in this run. Novel candidates are reported only when the rule is met. Embedding similarity is not evidence of binding.

## Data

ChEMBL ChEMBL_37 (2026-05-01). Phase-4 mechanism rows: 3814. Phase-4 small molecules: 3475. Parents with a mechanism and a small-molecule record: 1770. Homo sapiens single-protein mechanism targets with an accession: 314. Targets whose organism string starts with Trypanosoma cruzi: 29 (exact organism string 20, strain CL Brener 8, Dm28c 1).

Activity rows pulled at pChEMBL >= 5: 14040. Rows kept for the label after assay type, relation, validity and duplicate filters: 13887. Distinct parents with a kept label: 10118. Bank candidates at pChEMBL >= 6 before the confidence filter: 1234. Assays fetched: 128. Unjoined activities: 0. Dropped for confidence below 8: 0. Missing confidence: 0. Qualifying bank activities: 1234. Druggable single-protein targets in the primary bank: 14. Of those, with organism exactly Trypanosoma cruzi: 11; strain CL Brener: 3.

Named clinical drugs looked up in ChEMBL, as a check on whether the evaluable set can see them:
- BENZNIDAZOLE (CHEMBL110): evaluable false, positive label true, human mechanism targets in the scored set 0.
- nifurtimox (CHEMBL1486475): evaluable false, positive label false, human mechanism targets in the scored set 0.
- NIFURTIMOX (CHEMBL290960): evaluable false, positive label true, human mechanism targets in the scored set 0.

UniProt sequences requested: 334. Unmapped: 1. Dropped for nonstandard-residue fraction above 0.05: 0. Sequences longer than 1022 residues, truncated for the model and for the alignment window: 58. Residues outside the alignment alphabet mapped to X: 2. Evaluable drugs (a phase-4 small molecule with at least one scored human sequence): 962. Recorded actives inside that set: 29. Drugs with a human single-protein mechanism but no usable sequence: 0. Small-molecule parents whose mechanisms were not on a human single protein: 808.

## Method

The label is positive-unlabelled. A parent is positive when a kept activity at pChEMBL >= 5 hits any ChEMBL target whose organism starts with Trypanosoma cruzi, including the organism-level target. Assay types are binding or functional, the standard relation is '=', validity comments and duplicate flags are removed, and confidence_score is not applied. Whole-organism assays have no molecular-target assignment; filtering them on confidence would delete the phenotypic label. The druggable bank is the opposite case: single-protein targets only, pChEMBL >= 6, and assay confidence_score >= 8, because that score is a target-assignment claim.

The score of a drug is the maximum cosine, over its Homo sapiens single-protein mechanism targets, to the nearest bank protein, using mean-pooled ESM-2 35M embeddings. The pre-registered activity filter does not restrict standard_type, so Potency is retained. T. cruzi activities are not features. The constant-score baseline has ROC AUC 0.5000. The substantive baseline is global sequence identity (BLOSUM62, gap open -10, gap extend -1) on the same N-terminal window of 1022 residues, aggregated by the same maximum. Uncertainty resamples target clusters (326 clusters), 2000 times, seed 20261016. A paired cluster bootstrap compares the embedding AUC with the identity AUC on the same drugs. No supervised model is fit, so there is no row-wise split to leak chemical series; dependence is handled by the cluster resample.

## Results

Before the AUC: the 29 evaluable positives are not the approved anti-T. cruzi drugs. They rest on 43 kept activity rows. Standard types on those rows, which the pre-registered filter does not drop, are IC50 16, EC50 13, Potency 11, Ki 3. Potency contributes 11 rows and appears on 9 positives; 7 positives have only Potency. 16 of 29 positives have every kept row inside two documents, and 19 of 29 touch at least one of them. Those two documents, chosen as the pair that covers the most positives entirely, are CHEMBL1201862 (PubChem BioAssay data set); CHEMBL1629460 (Image-based high-throughput drug screening targeting the intracellular stage of Trypanosoma cruzi, the agent of Chagas' disease., 2010). Only 4 of 29 evaluable positives reach pChEMBL >= 6.

Of 28 phase-4 small-molecule parents with a kept activity at pChEMBL >= 6, 24 are unscored and 4 are inside the evaluable set. 12 of the unscored parents have a non-human sterol 14-demethylase mechanism.
- CLOTRIMAZOLE (CHEMBL104), max pChEMBL 8.2200, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).
- FLUCONAZOLE (CHEMBL106), max pChEMBL 6.6400, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).
- TIOCONAZOLE (CHEMBL1200438), max pChEMBL 7.1900, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).
- OXICONAZOLE (CHEMBL1262), max pChEMBL 6.4100, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).
- POSACONAZOLE (CHEMBL1397), max pChEMBL 9.6000, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).
- KETOCONAZOLE (CHEMBL157101), max pChEMBL 9.5200, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).
- TERCONAZOLE (CHEMBL1714574), max pChEMBL 6.4000, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).
- BIFONAZOLE (CHEMBL277535), max pChEMBL 8.5200, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL4662933, Fungi).
- VORICONAZOLE (CHEMBL638), max pChEMBL 7.0100, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).
- ITRACONAZOLE (CHEMBL64391), max pChEMBL 8.4000, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).
- ECONAZOLE (CHEMBL808), max pChEMBL 7.4000, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).
- MICONAZOLE (CHEMBL91), max pChEMBL 7.4000, unscored, mechanism Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).

Kept rows from the following documents match a colloid or simulated-intestinal title. data_validity_comment was empty, so the pre-registered filter kept them. A sensitivity drops those documents.
- CHEMBL1155470: Colloid formation by drugs in simulated intestinal fluid. (2010). Parents among evaluable positives: 2. Kept rows in that document: 2.

The AUC below is recovery of this pre-registered label. It is not a test of whether target similarity recovers the unscored azoles or the clinical nitroheterocycles, and it is not evidence about CYP51 binding.

The pre-registered difference, ROC AUC minus one half, is -0.0395 (95% interval [-0.159342, 0.086626] 95%) on 962 approved small molecules, of which 29 are recorded actives in 22 target clusters. The interval does not lie entirely above zero, so the decision rule is not met. The ROC AUC itself is 0.4605 (95% interval [0.340658, 0.586626] 95%).

A sensitivity then scores phase-4 molecules whose mechanism is a non-human sterol 14-demethylase. Mechanism targets: 5. Mapped accessions: 7. Accessions whose window identity to the bank demethylase exceeds 0.3000: 0. Molecules added because they were outside the evaluable set: 19, of which 12 carry a positive label. Evaluable molecules keep their human-target score, so this comparison with the primary AUC is unpaired.
- Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast), P10613), window identity 0.2791 to Sterol 14-alpha demethylase (Q7Z1V1).
- Lanosterol 14-alpha demethylase (CHEMBL3307221, Trichophyton rubrum (strain ATCC MYA-4607 / CBS 118892) (Athlete'sfoot fungus), F2SHH3), window identity 0.2621 to Sterol 14-alpha demethylase (Q7Z1V1).
- Lanosterol 14-alpha demethylase (CHEMBL3390824, Aspergillus, B8NUK6), window identity 0.2743 to Sterol 14-alpha demethylase (Q7Z1V1).
- Lanosterol 14-alpha demethylase (CHEMBL3390824, Aspergillus, Q9P8R0), window identity 0.2941 to Sterol 14-alpha demethylase (Q7Z1V1).
- Lanosterol 14-alpha demethylase (CHEMBL3390824, Aspergillus, G4WW85), window identity 0.2871 to Sterol 14-alpha demethylase (Q7Z1V1).
- Lanosterol 14-alpha demethylase (CHEMBL3390825, Mucorales, A0A0A1P6P0) had no sequence, so no identity was computed.
- Lanosterol 14-alpha demethylase (CHEMBL4662933, Fungi, P10613), window identity 0.2791 to Sterol 14-alpha demethylase (Q7Z1V1).
On that expanded set, ROC AUC minus one half is 0.1146 (95% interval [-0.125675, 0.295264] 95%). The interval does not lie entirely above zero. Molecules that share one demethylase sequence share a cluster.
- Added positive CLOTRIMAZOLE (CHEMBL104), max pChEMBL 8.2200, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- Added positive FLUCONAZOLE (CHEMBL106), max pChEMBL 6.6400, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- Added positive TIOCONAZOLE (CHEMBL1200438), max pChEMBL 7.1900, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- Added positive OXICONAZOLE (CHEMBL1262), max pChEMBL 6.4100, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- Added positive POSACONAZOLE (CHEMBL1397), max pChEMBL 9.6000, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- Added positive KETOCONAZOLE (CHEMBL157101), max pChEMBL 9.5200, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- Added positive TERCONAZOLE (CHEMBL1714574), max pChEMBL 6.4000, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- Added positive BIFONAZOLE (CHEMBL277535), max pChEMBL 8.5200, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- Added positive VORICONAZOLE (CHEMBL638), max pChEMBL 7.0100, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- Added positive ITRACONAZOLE (CHEMBL64391), max pChEMBL 8.4000, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- Added positive ECONAZOLE (CHEMBL808), max pChEMBL 7.4000, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- Added positive MICONAZOLE (CHEMBL91), max pChEMBL 7.4000, cosine 0.9896, nearest Sterol 14-alpha demethylase (Q7Z1V1).

Precision at 10 is 0.0000 (0 recorded actives among the 10 highest scores; the proportion's denominator is 10). The reported interval is a one-sided-upper 95% Clopper-Pearson bound [0.000000, 0.258866] 95%. The lower endpoint is the boundary at zero when the top-10 count is zero, not a percentile-bootstrap lower limit. The prevalence of recorded actives in the evaluable set, which is the precision of a random ranking, is 0.0301. The precision bound does not lie entirely above that prevalence. The target-cluster bootstrap of precision at 10 spanned 0.0000 to 0.0000 (width 0.0000) on 2000 valid resamples, of which 0 placed a recorded active in the top 10. That bootstrap is not the confidence interval. The highest-scoring recorded active is rank 43 (ATORVASTATIN CHEMBL1487, cosine 0.9673, nearest Glyceraldehyde-3-phosphate dehydrogenase, glycosomal P22513). The top 10 scores span 0.9834 to 0.9873 and name 3 bank proteins. 1 of those top-10 rows has a nearest protein with fewer than two qualifying parents. The bank contains 4 such proteins. The nearest protein of the highest-scoring recorded active has 1 qualifying parent.

The paired difference, embedding AUC minus identity AUC, is -0.0506 (95% interval [-0.230767, 0.116302] 95%). The interval does not lie entirely above zero. Identity AUC on the same drugs is 0.5111; embedding AUC inside the paired comparison is 0.4605. The fraction of drugs whose nearest bank protein is the same under both scores is 0.2557 (246 of 962). This comparison is descriptive of whether the language-model rank adds anything beyond the alignment.

Reported novel candidates: 0. The decision rule was not met, so no unlabelled drug is reported as a candidate.

Head of the embedding ranking, for inspection of the score. A row here is not a candidate unless it also appears in the candidate list.

- MITOTANE (CHEMBL1670), unlabelled, cosine 0.9873, identity 0.1989, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- LEVOKETOCONAZOLE (CHEMBL295698), unlabelled, cosine 0.9873, identity 0.2079, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- AMINOGLUTETHIMIDE (CHEMBL488), unlabelled, cosine 0.9873, identity 0.1976, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- EXEMESTANE (CHEMBL1200374), unlabelled, cosine 0.9870, identity 0.1906, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- ANASTROZOLE (CHEMBL1399), unlabelled, cosine 0.9870, identity 0.1906, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- LETROZOLE (CHEMBL1444), unlabelled, cosine 0.9870, identity 0.1906, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- TESTOLACTONE (CHEMBL1571), unlabelled, cosine 0.9870, identity 0.1906, nearest Sterol 14-alpha demethylase (Q7Z1V1).
- BEMPEDOIC ACID (CHEMBL3545313), unlabelled, cosine 0.9839, identity 0.1762, nearest Glyceraldehyde-3-phosphate dehydrogenase, glycosomal (P22513).
- AUROTHIOGLUCOSE (CHEMBL1697725), unlabelled, cosine 0.9834, identity 0.2596, nearest Trypanothione reductase (P28593).
- ARSENIC TRIOXIDE (CHEMBL5483015), unlabelled, cosine 0.9834, identity 0.2596, nearest Trypanothione reductase (P28593).

Stereoisomer splits between an unlabelled evaluable molecule and a different parent that carries a kept T. cruzi label: 1. Splits inside the top 10: 1. The ROC counts the evaluable molecule under its own label. A sensitivity moves the label onto the evaluable stereoisomer when the partner is unscored.
- LEVOKETOCONAZOLE (CHEMBL295698) is rank 2, unlabelled, cosine 0.9873, nearest Sterol 14-alpha demethylase (Q7Z1V1). KETOCONAZOLE (CHEMBL157101) has max pChEMBL 9.5200 and evaluable false. Mechanism: Lanosterol 14-alpha demethylase (CHEMBL1780, Candida albicans (strain SC5314 / ATCC MYA-2876) (Yeast)).

Among recorded actives, 0.0345 have global identity above 0.3000 to their best bank protein (95% Wilson interval [0.006113, 0.171756] 95%; 1 of 29). This fraction is descriptive. It is not the decision rule. Embedding scores on the evaluable set span 0.7583 to 0.9873 (median 0.9163). Identity scores span 0.1581 to 0.3724.

## Sensitivity & triangulation

14 of 15 sensitivities did not place their interval entirely above the null. A sensitivity meets the rule only when that interval lies entirely above its null.
The pattern is not robust: most of these intervals miss the null-exclusion rule.

- ESM-2 150M on a seeded drug subsample versus the random-ranking null: Estimate 0.0166; 95% interval [-0.109006, 0.142360] 95%; null 0.0000. The interval is not entirely above the null. n 129, positives 29, clusters 87, resample target cluster.
- Single human mechanism target only: Estimate -0.1041; 95% interval [-0.238553, 0.039305] 95%; null 0.0000. The interval is not entirely above the null. n 732, positives 23, clusters 197, resample target cluster.
- Positive label at pChEMBL 6 instead of 5: Estimate 0.0791; 95% interval [-0.276193, 0.396059] 95%; null 0.0000. The interval is not entirely above the null. n 962, positives 4, clusters 326, resample target cluster. The positive count is 4, below the pre-registered floor of 12, so this row is underpowered relative to the decision rule.
- Druggable bank built only from non-approved molecules: The non-approved-molecule rule removed 0 of 14 bank proteins. Every protein already had a qualifying activity whose parent is outside the phase-4 mechanism set. No interval is reported, because a bank that did not differ from the primary bank does not test leakage through approved ligands. The null-exclusion rule is not met.
- Scaffold-cluster bootstrap of the primary AUC: Estimate -0.0395; 95% interval [-0.160586, 0.083607] 95%; null 0.0000. The interval is not entirely above the null. n 962, positives 29, clusters 651, resample scaffold.
- Promiscuity filter on a measured subset: The cohort is every evaluable positive plus 80 seeded negatives, after promiscuous parents are removed. Top-ranked molecules are measured for the ranking table and are not added unless they were already in that sample. Estimate -0.0168; 95% interval [-0.327599, 0.360482] 95%; null 0.0000. The interval is not entirely above the null. n 72, positives 9, clusters 52, resample target cluster. The positive count is 9, below the pre-registered floor of 12, so this row is underpowered relative to the decision rule.
- Sequence identity baseline paired against ESM-2 35M: Estimate -0.0506; 95% interval [-0.230767, 0.116302] 95%; null 0.0000. The interval is not entirely above the null. n 962, positives 29, clusters 326, resample target cluster.
- Europe PMC corroboration of ChEMBL positive labels: This row is a MEDLINE co-mention difference, not an embedding AUC. Estimate 0.4828; 95% interval [0.256839, 0.695341] 95%; null 0.0000. The interval is entirely above the null. n 58, positives 29.
- Document-block bootstrap of the primary AUC: Each positive is assigned to the document of its highest pChEMBL kept row. Negatives are singleton clusters. Estimate -0.0395; 95% interval [-0.143543, 0.156693] 95%; null 0.0000. The interval is not entirely above the null. n 962, positives 29, clusters 945, resample document.
- Drop the two documents that cover the most evaluable positives: Kept rows from those two documents were removed and the labels rebuilt. Estimate 0.1043; 95% interval [-0.081203, 0.265311] 95%; null 0.0000. The interval is not entirely above the null. n 962, positives 13, clusters 326, resample target cluster.
- Positive label excluding standard_type Potency: Potency rows were removed and the labels rebuilt. Estimate 0.0225; 95% interval [-0.105022, 0.154794] 95%; null 0.0000. The interval is not entirely above the null. n 962, positives 22, clusters 326, resample target cluster.
- Drop activities whose document title describes colloid formation: Kept rows from 1 colloid-titled document were removed and the labels rebuilt. Estimate -0.0226; 95% interval [-0.145789, 0.102106] 95%; null 0.0000. The interval is not entirely above the null. n 962, positives 28, clusters 326, resample target cluster.
- Bank restricted to proteins with at least two qualifying parents: The bank drops 4 proteins with fewer than two qualifying parents. Estimate -0.0489; 95% interval [-0.170988, 0.083692] 95%; null 0.0000. The interval is not entirely above the null. n 962, positives 29, clusters 326, resample target cluster.
- Score phase-4 molecules with a non-human sterol 14-demethylase mechanism: This row adds 19 phase-4 molecules outside the evaluable set, of which 12 are positive. Evaluable molecules keep their human-target score. 0 of 7 mechanism accessions exceed identity 0.3000 to the bank demethylase on the truncated window. Name match alone is not called an ortholog. The interval is not a paired difference against the primary AUC. Estimate 0.1146; 95% interval [-0.125675, 0.295264] 95%; null 0.0000. The interval is not entirely above the null. n 981, positives 41, clusters 329, resample target cluster.
- Transfer a positive label onto an unscored stereoisomer partner: The positive label was copied onto 1 unlabelled evaluable stereoisomers whose partner is unscored. Estimate -0.0211; 95% interval [-0.138844, 0.111161] 95%; null 0.0000. The interval is not entirely above the null. n 962, positives 30, clusters 326, resample target cluster.

Europe PMC MEDLINE co-mention of the preferred name and Trypanosoma cruzi is a second source for the labels, not a second embedding. That co-mention row does not test the ranking, and a bank row that removes no protein does not test leakage through approved ligands.
Related-work titles and DOIs were taken from OpenAlex.
No second experimental binding panel was available, so confidence stays capped.

## Limitations

- Unlabelled molecules are not known inactives. ChEMBL stores published activity, so the ROC AUC measures recovery of recorded actives in a positive-unlabelled set. A high rank among unlabelled drugs is not evidence that the label is wrong, and an interval that includes the null can reflect either a weak ranking or true actives that were never deposited.
- The positive label does not filter on assay confidence_score. Whole-organism assays on the organism-level target are included and were never assigned to a molecular target. The druggable bank does filter at confidence_score >= 8, and that filter is about target assignment rather than a quality grade.
- Mean-pooled ESM-2 35M embeddings discard position. Similarity in this space is not homology and is not a binding measurement. Absolute cosines are compressed, so only the order is interpreted. The model is the 35M-parameter ESM-2, not a 650M-scale model, and a failure here is not a refutation of larger models.
- The parasite bank is the set of ChEMBL single-protein targets whose organism string starts with Trypanosoma cruzi, not a UniProt reference proteome. Proteins that never became ChEMBL targets are absent. Strain CL Brener and Dm28c are counted separately from the exact organism string, because sterol 14-alpha demethylase is annotated on the CL Brener string.
- Identifier losses: 1 accessions had no UniProt sequence, 0 sequences were dropped for nonstandard residues, 0 drugs lost every human sequence, and 0 mechanism targets were not returned by ChEMBL.
- The 150M check, when it ran, used a seeded subsample and a cap on the number of sequences. It is not a second estimate on the full evaluable set.
- Promiscuity counts distinct targets at pChEMBL >= 6 on the parent molecule id, capped at 400 activity rows. Activities recorded only on a salt can be missed, and a parent that hits the cap with 10 or fewer targets leaves the promiscuity subset as unresolved.
- Global identity uses the same N-terminal window the language model sees, with residues outside the alignment alphabet mapped to X. The pre-registration calls the baseline a global alignment; that alignment is global on the truncated window, not on the full sequence, for every sequence longer than the model limit. It is an alignment identity, not a BLAST or HMMER search, and a short high-identity stretch is penalised by the global denominator.
- The pre-registered activity filter does not restrict standard_type, so Potency rows are kept. Several evaluable positives are supported only by one or two documents. That concentration is a property of the label, and the target-cluster bootstrap does not resample those documents. A document-block bootstrap is reported as a sensitivity.
- Approved molecules whose only mechanism is a non-human sterol 14-demethylase are outside the evaluable set. An unlabelled stereoisomer of a potent unscored parent can still sit in the ranking. The AUC is recovery of the pre-registered label, not of CYP51 pharmacology.
- The target-cluster bootstrap of precision at 10 did not move, so it is not reported as a confidence interval. The interval on that finding is a Clopper-Pearson bound on the ten ranked places.
- Mechanism annotations are the stated targets of the drug, not a full off-target profile. Molecules with only a protein-family or complex mechanism are outside the score.
- The analysis is not stratified by country. The country field is the Latin American scope of the question.
- Activity-filter counts are stored with the census. Relation, assay type, validity and duplicate filters removed rows before the label was assigned (kept rows 13887).
- The result is not robust: most of the sensitivity analyses failed to place their interval entirely above the null.
- The pre-registered interval includes zero and at least half of the evaluable positives have every kept row inside two documents, so the number is not a statement that human-target similarity fails on the clinical anti-Chagas set.

## Related work

- A Critical Review on Chagas Disease Chemotherapy (2002). José Rodrigues Coura, Solange Lisboa de Castro. DOI 10.1590/s0074-02762002000100001. Coura and de Castro review clinical chemotherapy of Chagas disease, including nifurtimox and benznidazole. The present result does not agree with using that review as evidence that an embedding rank recovers approved actives, and it does not conflict with the clinical conclusions: both drugs are positive in ChEMBL and neither enters the human-single-protein evaluable set. The paper is not a computational method being extended.
- Rational Modification of a Candidate Cancer Drug for Use Against Chagas Disease (2009). James M. Kraus, Christophe L. M. J. Verlinde, Mandana Karimi, Galina I. Lepesheva. DOI 10.1021/jm801313t. Kraus and colleagues modified a human cancer drug for T. cruzi using similarity between the human and parasite farnesyltransferase targets. The pre-registered recovery test conflicts with using that kind of human-to-parasite target similarity as a ranking device for approved drugs: the target-cluster interval on ROC AUC minus one half includes zero, and no novel candidate is reported. The brief does not re-test their chemical modifications and does not agree with a claim that the similarity ranking recovers actives.
- Recent developments in sterol 14-demethylase inhibitors for Chagas disease (2012). Frederick S. Buckner, Julio Alberto Urbina. DOI 10.1016/j.ijpddr.2011.12.002. This review covers sterol 14-demethylase inhibitors for Chagas disease, including azoles. The present result conflicts with reading a human-target embedding rank as recovery of that CYP51 pharmacology, because the potent azoles are outside the evaluable set when their only mechanism is a fungal demethylase. It does not extend the medicinal-chemistry conclusions and it does not agree with them as a ranking result.
- In Vitro and In Vivo Studies of the Antiparasitic Activity of Sterol 14α-Demethylase (CYP51) Inhibitor VNI against Drug-Resistant Strains of Trypanosoma cruzi (2013). Maria de Nazaré Correia Soeiro, Elen Mello de Souza, Cristiane França da Silva, Denise da Gama Jaén Batista. DOI 10.1128/aac.00070-13. This paper reports in vitro and in vivo activity of the CYP51 inhibitor VNI against drug-resistant T. cruzi. That is an experimental antiparasitic result, not a computational ranking. The present negative recovery test does not conflict with those measurements and does not extend them: VNI is not an approved drug in this evaluable set. The brief does not agree with treating an embedding neighbour as a substitute for that experiment.
- The Evolution of Azole Resistance in Candida albicans Sterol 14α-Demethylase (CYP51) through Incremental Amino Acid Substitutions (2019). Andrew G. S. Warrilow, Andrew T. Nishimoto, Josie E. Parker, Claire Louise Price. DOI 10.1128/aac.02586-18. This paper follows amino-acid substitutions that confer azole resistance in Candida albicans sterol 14-demethylase. It is resistance biology of the fungal enzyme, not a computational repurposing method, so the present result neither extends it nor agrees with a ranking claim it does not make. It also does not conflict with that resistance account. The fungal enzyme is the mechanism class that leaves approved azoles unscored under the human-single-protein rule.

## What would change our mind

A target-cluster interval for ROC AUC minus one half that lies entirely above zero, with at least 12 evaluable positives, on a label set that is not dominated by two documents and that includes the approved azoles whose mechanism is a non-human sterol 14-demethylase. The confirmatory rule for this pre-registered estimand stays the one in the plan: the target-cluster interval of ROC AUC minus one half lies entirely above zero. A paired interval for the embedding AUC minus the identity AUC that lies entirely above zero would be a separate claim. Direct binding or phenotypic measurements are outside this brief; similarity would still not be that measurement.

## Next steps

Fix the druggable bank before the activity dates of the molecules being ranked, so the test is prospective. Repeat the recovery test on a label that keeps the azole demethylase mechanisms and drops the two documents that cover the most positives. Require at least two qualifying parents before a protein enters the bank. Do not advance an unlabelled high rank to a bench list unless the decision rule is met and the molecule is selective.

## Revision notes

The pre-registered estimand is unchanged: ROC AUC minus one half, target-cluster bootstrap, seed and resample count as planned. Precision at 10 no longer carries a zero-width percentile interval. The reported bound is Clopper-Pearson on the ten ranked places, and the bootstrap width is stated separately because that bootstrap did not move. The results now open with the document and standard-type composition of the evaluable positives, the phase-4 molecules at pChEMBL >= 6 that the human-target rule leaves unscored, and the stereoisomer split in the ranking head. Sensitivities added after review drop the two covering documents, drop Potency, drop colloid-titled documents, resample by document, score non-human demethylase mechanisms, move stereoisomer labels, and restrict the bank to proteins with at least two parents. The non-approved-molecule bank row reports how many proteins that rule removed. It does not reprint the primary interval when the bank did not differ. The promiscuity cohort is the pre-registered set of evaluable positives plus the seeded negatives. Related-work notes now say whether the result agrees, extends, or conflicts with each paper. The OpenAlex sentence is written only from the recorded query error.
