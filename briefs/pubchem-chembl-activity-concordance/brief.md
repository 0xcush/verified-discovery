# Do ChEMBL and PubChem agree on which compounds are active?

**Status:** completed  
**Confidence:** 0.4

## Question

For compounds tested against the same protein targets in both ChEMBL and PubChem BioAssay, how often do the two sources agree on whether a compound is active, and does disagreement concentrate in particular assay types, potency ranges or compound classes?

## Why it matters for Latin America

Chagas and malaria programmes in Latin America use published potency tables to decide which chemotypes are worth a chemist's time. Those tables, in this repository and elsewhere, are usually ChEMBL, and ChEMBL stores what a paper reported. PubChem is the public source that also deposits Inactive outcomes. A number for how often the two sources give the same active or inactive call, on proteins that include cruzipain and Plasmodium falciparum DHFR-TS as well as two human comparators, is a bound on how much a single-source call should be trusted. The bound is not a substitute for an assay.

## Pre-registered hypothesis

For compounds with a determinate activity call against the same protein in both ChEMBL and an independently deposited PubChem BioAssay, observed agreement exceeds chance agreement given the two sources' active rates.

Primary metric: excess agreement in percentage points: observed active/inactive agreement minus chance agreement p_chembl*p_pubchem + (1-p_chembl)*(1-p_pubchem), on paired compound-by-PubChem-AID rows, pooled across the pre-registered target panel

Null: chance agreement computed from the two marginal active rates on the same paired rows. The null is excess agreement equal to zero. Agreement equal to zero is not the null, because both sources can be mostly active or mostly inactive.

Decision rule: The pre-registered alternative is excess agreement greater than zero. It is supported only when the PubChem-AID cluster percentile bootstrap 95 percent interval for excess agreement lies entirely above zero (2000 resamples, seed 7). An interval containing zero does not support the hypothesis. An interval entirely below zero is systematic disagreement beyond chance. The primary estimand is reported as inconclusive when fewer than 30 paired rows or fewer than 5 PubChem AIDs are available, or when the bootstrap interval is degenerate (zero width).

## Data

ChEMBL release ChEMBL_37 (release date 2026-05-01) and PubChem PUG-REST. The panel is four single-protein targets named in the pre-registration: cruzipain (Trypanosoma cruzi, P25779, CHEMBL3563), cathepsin B (human, P07858, CHEMBL4072), P. falciparum DHFR-TS (P13922, CHEMBL1939) and carbonic anhydrase 2 (human, P00918, CHEMBL205). ChEMBL rows are IC50, Ki, EC50 and Kd with a pChEMBL value. Activity rows read: 16704. Rows dropped as potential duplicates: 3354. Rows dropped for a data-validity comment: 7. Rows whose SMILES did not yield an InChIKey: 17.

PubChem AIDs returned for those UniProt accessions are mostly ChEMBL deposits. Mirror AIDs excluded: 2247. Independent AIDs listed: 154. Independent AIDs with more than 80000 CIDs, not downloaded: 0. Concise tables used: 153. A ChEMBL-deposited AID is the same curation seen through a second URL, so it is not a second database. BindingDB, the Broad Institute, PCMD and the Shanghai Institute of Organic Chemistry remain.

Primary ChEMBL compounds (median of equality-relation measurements, confidence score 9): 8937. Of those, PubChem resolved a full InChIKey for 8410 and did not resolve 527. Compounds with at least one determinate independent PubChem AID: 626. Paired rows (compound × target × AID): 973. PubChem AIDs in those rows: 114. Multi-fragment SMILES, kept as the salt that was written down and not stripped: 262.

## Method

A ChEMBL compound is active on a target when the median pChEMBL of its '=' relations is at least 6, and inactive when that median is below 6. Rows with '>' or '<' relations do not enter the median. The primary set requires assay confidence_score 9. A PubChem CID×AID is active if any determinate row is Active, and inactive if the determinate rows are Inactive only. Inconclusive and unspecified outcomes are dropped. The two sides meet on the RDKit standard InChIKey. One paired row is one compound on one target in one PubChem AID. Observed agreement is the share of those rows whose calls match. Chance agreement is p_chembl × p_pubchem + (1 − p_chembl) × (1 − p_pubchem) on the same rows. Excess agreement is the difference, in percentage points. The interval resamples PubChem AIDs, 2000 times, seed 7. Resampling rows would treat a qHTS as if each well were a new experiment. A missing PubChem row is not called inactive in the primary analysis; that reading is only a sensitivity. Four targets were named in advance, so the per-target numbers are strata, not a scan that needs a false-discovery correction. No predictive model is fit, so a train/test split and a constant baseline are not applicable.

## Results

Pooled excess agreement is 2.79 percentage points (interval [0.5504, 5.8933] 95%, n = 973 paired rows, 114 PubChem AIDs). Observed agreement is 75.85 percent. Chance agreement is 73.06 percent. ChEMBL active rate on the paired rows: 74.31 percent (723 of 973). PubChem active rate: 97.43 percent (948 of 973). Cohen's kappa: 0.104. Decision: supported. The interval lies above zero. The margin is the gap between observed agreement and chance agreement, 2.79 percentage points, and PubChem calls 97.43 percent of the paired rows active. Most matching rows are the cell in which both sources say active.

Per target, excess agreement in percentage points:

- Cruzipain (T. cruzi): estimate 2.77, interval [0.0000, 3.1250] 95%, paired rows 17, AIDs 2, ChEMBL compounds with a call 735, of which 17 have a PubChem call. The interval includes zero, so this stratum alone does not meet the decision rule.
- Cathepsin B (human): estimate 1.92, interval [0.0000, 6.6678] 95%, paired rows 216, AIDs 22, ChEMBL compounds with a call 1081, of which 182 have a PubChem call. The interval includes zero, so this stratum alone does not meet the decision rule.
- PfDHFR-TS (P. falciparum): estimate not estimable, interval withheld, paired rows 0, AIDs 0, ChEMBL compounds with a call 0, of which 0 have a PubChem call. InChIKey-bearing ChEMBL rows 1003; confidence_score counts {'8': 1003}. The primary rule keeps only score 9, so this target contributes no paired rows.
- Carbonic anhydrase 2 (human): estimate 3.08, interval [0.3270, 7.4021] 95%, paired rows 740, AIDs 91, ChEMBL compounds with a call 7121, of which 427 have a PubChem call.

Disagreement concentrates where ChEMBL's median is below 6 and PubChem still says active. Inside a bin where one source does not vary, excess over chance collapses even when the calls differ on most rows. Bins are descriptive strata of the primary paired rows. An interval that the bootstrap did not move is withheld rather than reported as a point.

- pChEMBL below 5: disagreement 66.67 percent (interval [41.3012, 92.5949] 95%), excess agreement -0.00 percentage points (interval withheld), rows 39.
- pChEMBL 5 to 6: disagreement 96.68 percent (interval [89.4730, 100.0000] 95%), excess agreement -0.00 percentage points (interval withheld), rows 211.
- pChEMBL 6 to 7: disagreement 2.01 percent (interval [0.3355, 4.8311] 95%), excess agreement 0.00 percentage points (interval withheld), rows 249.
- pChEMBL at least 7: disagreement 0.00 percent (interval withheld), excess agreement 0.00 percentage points (interval withheld), rows 474.

## Sensitivity & triangulation

4 of 11 pre-registered checks did not hold. A check on excess agreement holds only when its AID-cluster interval lies entirely above zero. The cross-document check holds only when pooled observed agreement is at least the lower endpoint of ChEMBL's own cross-document agreement interval.

- pChEMBL active threshold 5 instead of 6: holds. Excess agreement is 2.4662 percentage points on 973 paired rows and 114 clusters, interval [0.3141, 5.4939] 95%. The interval lies entirely above zero.
- pChEMBL active threshold 7 instead of 6: holds. Excess agreement is 2.5034 percentage points on 973 paired rows and 114 clusters, interval [0.7721, 4.8181] 95%. The interval lies entirely above zero.
- no confidence_score filter instead of confidence_score 9: holds. Excess agreement is 2.7587 percentage points on 1170 paired rows and 119 clusters, interval [0.7581, 5.6841] 95%. The interval lies entirely above zero.
- ChEMBL assay_type B binding only: holds. Excess agreement is 2.8289 percentage points on 962 paired rows and 113 clusters, interval [0.5802, 5.7745] 95%. The interval lies entirely above zero.
- PubChem confirmatory assays only: holds. Excess agreement is 3.4076 percentage points on 816 paired rows and 108 clusters, interval [0.7570, 7.0054] 95%. The interval lies entirely above zero.
- exclude BindingDB depositions: does not hold. No interval. bootstrap interval has zero width. Point estimate 0.0000 percentage points. Paired rows 175, clusters 9.
- connectivity InChIKey (first 14 characters) instead of the full standard InChIKey: holds. Excess agreement is 2.7439 percentage points on 1108 paired rows and 114 clusters, interval [0.5997, 5.5583] 95%. The interval lies entirely above zero.
- treat a missing PubChem row as inactive: does not hold. Excess agreement is -0.0758 percentage points on 9284 paired rows and 8425 clusters, interval [-1.2577, 1.1618] 95%. The interval does not lie entirely above zero.
- compounds with ChEMBL median pChEMBL between 5 and 7: does not hold. Excess agreement is 0.6651 percentage points on 464 paired rows and 75 clusters, interval [-1.4882, 3.7885] 95%. The interval does not lie entirely above zero.
- PAINS-flagged compounds versus the primary paired set: does not hold. Excess agreement is 9.3333 percentage points on 30 paired rows and 16 clusters, interval [0.0000, 20.1600] 95%. The interval does not lie entirely above zero.
- ChEMBL cross-document agreement at the same threshold as a reproducibility ceiling: holds. ChEMBL cross-document observed agreement is 72.1353 percent, interval [69.6727, 79.6463] 95%, on 1597 document pairs and 222 compound clusters. Pooled PubChem-ChEMBL observed agreement (75.8479 percent) is greater than or equal to the lower endpoint 69.6727.

There is no third public bioactivity database in this environment that deposits Inactive outcomes at assay level. The cross-document ChEMBL comparison is the reproducibility ceiling that stands in for that missing source. It answers a different question — whether two ChEMBL documents on the same compound agree with each other — and it is labelled as that ceiling, not as a second copy of the PubChem comparison.

## Limitations

- PubChem AIDs whose depositor is ChEMBL were excluded. What remains is dominated by BindingDB, which curates the journal literature, as ChEMBL does. Agreement can mean two curators read the same paper, not two laboratories measured the same compound.
- A compound with no row in the downloaded PubChem assays is not called inactive in the primary analysis. The paired set is compounds tested in both sources, which is a selected subset of each source.
- ChEMBL active means median pChEMBL at least 6 on IC50, Ki, EC50 or Kd. PubChem active means the depositor's own Activity Outcome. Those cuts are not the same concentration, and the concise table does not state the depositor's cutoff.
- Independent assays with more than 80000 CIDs were not downloaded (0 AIDs). A prefix of a qHTS is not a sample, so those assays are absent rather than truncated. The cathepsin B primary screen sits under this cap; a larger campaign would not.
- Full InChIKey resolution failed for 527 of 8937 primary ChEMBL compounds. SMILES that RDKit could not turn into an InChIKey: 17. Salts were not stripped, so a salt form that PubChem indexes only as the parent is counted as unresolved.
- The bootstrap resamples PubChem AIDs. Two AIDs from the same screening campaign remain two clusters, so the interval can be too narrow when a campaign was deposited as several AIDs.
- confidence_score 9 keeps direct single-protein assignments. A whole-organism phenotypic assay is legitimately scored 1 and is not in the primary set; the sensitivity that lifts the filter is the place that question is answered.
- The four proteins were a pre-registered shortlist chosen because both databases can name them, not a draw from kinetoplastid or Latin American chemical space. Cruzipain and PfDHFR-TS are the disease-relevant members; carbonic anhydrase 2 and cathepsin B are human comparators.
- No third bioactivity database with deposited inactive outcomes was available, so the triangulation is ChEMBL's own cross-document agreement rather than an independent archive.
- Every InChIKey-bearing ChEMBL row for P. falciparum DHFR-TS has confidence_score 8 (1003 rows), not 9. Score 8 is a homologous assignment, here because the ChEMBL target is the K1 strain protein. The primary rule therefore contributes 0 compounds from that target. Those rows are in the sensitivity that drops the confidence filter.

## Related work

- Sunghwan Kim, Paul A Thiessen, Evan Bolton, Jie Chen (2015). PubChem Substance and Compound databases. https://doi.org/10.1093/nar/gkv951. Peer-reviewed work on public bioactivity resources, retrieved as context for how deposited assay outcomes are curated.
- Barbara Zdrazil, Eloy Félix, Fiona M. I. Hunter, Emma J. Manners (2023). The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. https://doi.org/10.1093/nar/gkad1004. Peer-reviewed work on public bioactivity resources, retrieved as context for how deposited assay outcomes are curated.
- George Papadatos, Anna Gaulton, Anne Hersey, John P. Overington (2015). Activity, assay and target data curation and quality in the ChEMBL database. https://doi.org/10.1007/s10822-015-9860-5. Peer-reviewed work on public bioactivity resources, retrieved as context for how deposited assay outcomes are curated.
- David Méndez, Anna Gaulton, A. Patrícia Bento, Jon K. Chambers (2018). ChEMBL: towards direct deposition of bioassay data. https://doi.org/10.1093/nar/gky1075. Peer-reviewed work on public bioactivity resources, retrieved as context for how deposited assay outcomes are curated.

## What would change our mind

The excess-agreement conclusion would change if the AID-cluster interval covered zero after BindingDB depositions were removed and at least 5 non-BindingDB AIDs and 30 paired rows remained, or if the connectivity-InChIKey sensitivity (first 14 characters) moved the interval from entirely above zero to covering zero or the reverse. A primary-screen panel — PCMD, Broad, NCGC — with deposited inactives for the same compounds ChEMBL holds, large enough to clear the 30-row and 5-AID rule without BindingDB, would replace this estimate.

## Next steps

Join on the depositor's own cutoff, which the concise table does not state, for the confirmatory AIDs that do report a micromolar value. Extend the non-mirror AID list only where CIDCountAll stays under the pre-registered cap, or draw an explicit sample inside a larger qHTS rather than skipping it. Repeat the paired-call design on a pre-registered kinetoplastid target list once those proteins have non-ChEMBL assays with more than a handful of deposited compounds.
