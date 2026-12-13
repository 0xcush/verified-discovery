# Is published antiparasitic chemistry drug-like, or assay-artefact chemistry?

**Slug:** `ntd-chemical-space-quality` · **Status:** completed · **Confidence:** 0.48 · pre-registered

## Question

Comparing compounds with reported activity (pChEMBL >= 6) against *Trypanosoma cruzi* or *Leishmania* with
approved drugs (ChEMBL max_phase 4), what fraction of each carries PAINS substructure alerts, and how do
their physicochemical property distributions and scaffold diversity differ?

## Why it matters for Latin America

Chagas disease and the leishmaniases are endemic across Latin America, and both are treated with chemistry
that predates modern medicinal chemistry. If the published hit list that is supposed to replace those drugs
is enriched in promiscuity-prone chemotypes, the apparent size of the pipeline overstates what is actually
followable, and a screening group in the region — working with a fraction of the budget of a commercial
discovery programme — would spend it chasing starting points that were never going to advance. The
actionable output is the fraction of published antiparasitic starting points that warrants a counter-screen
before any follow-up chemistry.

## Pre-registered hypothesis

Distinct compounds with reported potency of pChEMBL >= 6 against *T. cruzi* or *Leishmania* spp. carry PAINS
substructure alerts at a **higher** rate than approved drugs, and occupy a physicochemically distinguishable
region of property space (higher cLogP, lower fraction of sp3 carbon). The primary metric is the difference
in the percentage of distinct molecules carrying at least one PAINS alert, actives minus approved drugs, in
percentage points. The null model is the full set of ChEMBL max_phase 4 molecules with a parseable SMILES —
a denominator defined by regulatory approval and so unable to move with the numerator. **Decision rule:** the
hypothesis is supported only if the 95% clustered-bootstrap CI for the difference excludes 0 and is positive.
Descriptor comparisons use document-clustered permutation p-values with Benjamini–Hochberg FDR control at
alpha = 0.05 across six descriptors (including aromatic ring count, which the hypothesis names), and a
descriptor difference is called only if it survives correction *and* its Cliff's delta reaches the
pre-registered "small" magnitude threshold (0.147) *and* the document-block bootstrap interval excludes 0 on
the same side as the estimate. The pre-registration hash is stamped in `result.json.capsule`.

## Data

All data is public and aggregate: database records of published chemistry, no patient-level data.

- **ChEMBL activity endpoint** (`pchembl_value__isnull=false`, `pchembl_value__gte=6`, `target_organism`
  each of seven exact strings): 7928 activity records, resolving to 5062 distinct molecules. By organism:
  *T. cruzi* 4931, *L. donovani* 1461, *L. infantum* 543, *L. major* 472, *L. mexicana* 238,
  *L. amazonensis* 237, *L. braziliensis* 46.
- **ChEMBL molecule endpoint** (`max_phase=4`): 4225 approved drugs pulled, of which 808 carry no small-molecule
  structure and so cannot be scored, leaving 3417 in the comparator.
- **Assay composition of the actives:** assay_type F (functional) 6941 records and B (binding) 981; the BAO
  assay-format labels are dominated by organism-based format (5952), then single protein format (862),
  generic assay format (797) and cell-based format (311). These are whole-organism phenotypic screens for
  the most part, with no molecular target assignment.
- **ChEMBL activity endpoint per molecule** for the promiscuity sensitivity analysis: 384 records across a
  seeded 200-molecule subsample.
- **Europe PMC** (MEDLINE subset) for the record-base triangulation: 113490 records.
- **Alert catalogues:** RDKit `FilterCatalogs.PAINS` (480 catalogue entries, Baell & Holloway) and
  `FilterCatalogs.BRENK` (105 catalogue entries). Hit counts are stored separately from catalogue size.

RDKit parsed every SMILES in both sets: 0 parse failures among the actives and 0 among the drugs. 41
molecules appear in both sets; they were kept in both, which makes the comparison slightly conservative.
Records analysed: 8479 distinct molecules.

## Method

Activity records were deduplicated to distinct `molecule_chembl_id`, keeping the maximum pChEMBL value and
using the earliest-sorted `document_chembl_id` as the molecule's cluster label; the actives come from 522
distinct source documents. Each molecule was standardised and scored for PAINS and Brenk alerts, RDKit
descriptors (molecular weight, Crippen cLogP, TPSA, fraction sp3 carbon, QED, aromatic ring count) and its
Bemis–Murcko scaffold. Salts and multi-fragment SMILES were retained for the primary descriptors.

Alert-rate **differences** carry a percentile bootstrap that resamples **ChEMBL document clusters** for the
actives (and molecule blocks for the approved-drug arm where each drug is its own cluster), seed 20261016,
5000 resamples for alert rates and 2000 for Cliff's delta. Wilson intervals on individual molecule proportions
are stored in provenance for comparison; they treat molecules as independent and are not the pre-registered
decision estimand. Property distributions are compared with Cliff's delta, with two-sided document-clustered
permutation p-values and Benjamini–Hochberg correction across six descriptors.

**Scaffold diversity:** the singleton-scaffold fraction is the share of **distinct** Bemis–Murcko scaffolds
represented by exactly one molecule. That quantity counts distinct items, so a document-block bootstrap
interval is invalid (resampling duplicates scaffolds and biases the singleton fraction downward; METHODS
section 3e). We report the singleton-fraction difference as a **point estimate only**. As a record-level
complement, we report the difference in the percentage of scaffold-bearing molecules that sit in a scaffold
of at least 10 members, with a document-block bootstrap interval. Mean pairwise Tanimoto distance is computed
on a seeded subsample of 1200 molecules per set (no interval; quadratic cost).

## Results

**The pre-registered decision rule was not met.** Published antiparasitic actives carry PAINS alerts at
7.17% (95% document-block bootstrap CI 5.00 to 10.06, n = 5062) against 5.56% (95% molecule-block bootstrap
CI 4.77 to 6.32, n = 3417) for approved drugs. The difference is **1.61 percentage points, 95% document-block
bootstrap CI −0.75 to 4.79** (n = 8479), which contains 0. Cohen's h = 0.066 and the rate ratio is 1.29
(95% CI 0.87 to 1.90). Roughly one published antiparasitic active in fourteen carries a PAINS substructure,
and that rate is not distinguishable from the approved-drug rate at the pre-registered standard.

The alerts that fire are chemically interpretable: among actives the commonest are quinone_A (72 molecules),
dyes5A (47), amino_acridine_A (45), anil_di_alk_C (40) and anil_di_alk_A (35). Among approved drugs the
commonest are catechol_A (41), quinone_A (22) and azo_A (14).

**Physicochemistry separates the sets** even though PAINS does not. Three of six descriptors are called
(Benjamini–Hochberg rejection, |Cliff's delta| ≥ 0.147, clustered bootstrap interval excluding 0 on the same
side as the estimate):

| Descriptor | Median, actives vs drugs | Cliff's delta (95% CI) | BH-adjusted p |
|---|---|---|---|
| cLogP | 3.93 vs 2.44 | 0.42 (0.36 to 0.48) | 0.00019998 |
| fraction sp3 carbon | 0.263 vs 0.417 | −0.39 (−0.44 to −0.34) | 0.00019998 |
| molecular weight (Da) | 402.36 vs 376.37 | 0.12 (0.07 to 0.18) | 0.02234777 |
| TPSA (Å²) | 75.19 vs 83.83 | −0.12 (−0.20 to −0.03) | 0.22029797 |
| QED | 0.516 vs 0.508 | 0.03 (−0.10 to 0.14) | 0.79942006 |
| aromatic ring count | 3.00 vs 2.00 | 0.50 (0.45 to 0.54) | 0.00019998 |

Published antiparasitic actives are greasier, flatter and more aromatic than approved drugs. Molecular weight
passes BH correction but not the magnitude gate; TPSA and QED are not called.

**Scaffold diversity.** The actives span 2668 distinct Bemis–Murcko scaffolds; 72.71% are singletons (one
molecule each). Approved drugs span 1445 scaffolds with a 50.93% singleton rate. The difference in
singleton-scaffold fraction is **21.78 percentage points (point estimate only; no valid bootstrap interval
for a distinct-scaffold count)**. Both sets' largest scaffold cluster is benzene (`c1ccccc1`: 78 actives,
285 drugs); the next-largest active scaffold holds 76 molecules and is a genuine series, not a one-off.
Only 18.66% of scaffold-bearing actives sit in a scaffold of size ≥ 10, against 20.84% of drugs; the
difference is −2.18 pp (95% document-block bootstrap CI −2.88 to 18.84, includes 0). Mean pairwise Tanimoto
distance on seeded subsamples is 0.884 for actives versus 0.9042 for drugs (difference −0.0202; no interval).

Figures: `figures/fig1_alert_rates.png` (alert rates with document-block bootstrap intervals),
`figures/fig2_property_delta.png` (Cliff's delta with clustered-bootstrap intervals),
`figures/fig3_clogp_ecdf.png` (cLogP cumulative distributions),
`figures/fig4_sensitivity.png` (PAINS-rate difference under pre-registered and post-hoc arms).

## Sensitivity & triangulation

**Seven of eleven sensitivity entries did not hold** on their pre-registered flags (plus four post-hoc checks
with their own rules). Confidence is capped at 0.48 because the primary PAINS interval includes 0, Brenk
triangulation disagrees in sign, and a few document deposits carry a large share of molecules.

- **S1 — potency threshold pChEMBL >= 7 (1840 molecules): did not hold.** PAINS rate 5.71%; difference 0.15 pp
  (95% CI −2.74 to 4.74).
- **S2 — assay type: did not hold.** Functional subset n = 4433, PAINS 7.51%, difference 1.95 pp (95% CI −0.62
  to 5.63); binding subset n = 724, PAINS 4.14%, difference −1.42 pp (95% CI −3.77 to 1.91).
- **S3 — promiscuity exclusion: holds.** 1 of 200 subsampled actives exceeds the target-count cut. Subsample
  PAINS rate 10.50%; remainder n = 199, PAINS 10.55% (Wilson CI 7.01 to 15.59) versus approved-drug rate
  5.56%. Document-clustered difference 4.99 pp (95% CI 0.16 to 11.44).
- **S4 — MW 150–700 Da: did not hold.** 4910 actives and 2912 drugs in range; difference 1.69 pp (95% CI −0.67
  to 4.81).
- **S5 — organism split: did not hold.** *T. cruzi* difference −0.69 pp (95% CI −2.53 to 1.98); *Leishmania*
  spp. difference 5.63 pp (95% CI 1.22 to 10.92). Only the *Leishmania* arm excludes 0.
- **T1 — Brenk catalogue: did not hold.** Difference −6.82 pp (95% CI −17.89 to 5.78), opposite sign from PAINS.
- **T2 — record base: holds.** Europe PMC indexes 40783 *T. cruzi* and 72707 *Leishmania* MEDLINE records; 522
  document clusters among actives.
- **Post-hoc P1 (drop dominant deposit clusters): holds** for interval direction after excluding 1440 molecules
  in three clusters — outside clusters PAINS 8.83%, difference 3.27 pp (95% CI 0.69 to 6.21). **P2** (drop
  cruzain qHTS cluster, 436 molecules) and **P3** (organism split after P1) did not meet their post-hoc flags.
  **P4** (largest-fragment cLogP) holds the same sign as primary cLogP (Cliff's delta 0.418, 95% CI 0.357 to
  0.479).

## Limitations

See `result.json` for the full list. Headline constraints: ChEMBL is publication-biased; PAINS is an
extrapolation from protein counter-screens to whole-cell antiparasitic data; the comparator is attrition-selected;
assay `confidence_score` was not joined (HTTP 500 on a bulk assay pull); singleton-scaffold diversity has no
interval; Tanimoto diversity is subsampled without uncertainty.

## Related work

- Baell & Holloway (2010), [PAINS filters](https://doi.org/10.1021/jm901137j)
- Brenk et al. (2008), [neglected-disease library design](https://doi.org/10.1002/cmdc.200700139)
- Jasial, Hu & Bajorath (2017), [PAINS activity profiles](https://doi.org/10.1021/acs.jmedchem.7b00154)
- Capuzzi, Muratov & Tropsha (2017), [Phantom PAINS](https://doi.org/10.1021/acs.jcim.6b00465)
- Field, Horn & Fairlamb (2017), [anti-trypanosomatid discovery](https://doi.org/10.1038/nrmicro.2016.193)

## What would change our mind

Independent replication of the *Leishmania*-only PAINS excess on newly deposited compounds; experimental
counter-screen data for flagged actives; a second compound database scoring the same SMILES; or agreement
between PAINS and Brenk on a sign-stable interval.

## Next steps

1. Pre-register the organism split as the primary estimand for PAINS, not a pooled average.
2. Use cLogP and fraction sp3 carbon at triage where PAINS is inconclusive.
3. Bulk-join assay metadata when the ChEMBL assay endpoint is reliable enough for this pull.
4. Ask whether any scaffold series exist beyond benzene — the series-membership metric (−2.18 pp, wide CI)
   is the estimand that supports bootstrap uncertainty.

## Revision notes

- **Singleton-scaffold difference:** removed the invalid document-block bootstrap interval; report point estimate
  only (METHODS 3e / operator note). Series-membership (≥10 molecules per scaffold) retains a document-block CI.
- **Prose provenance:** descriptor BH-adjusted p-values, S3 Wilson interval, catalogue entry counts, bootstrap
  (not Wilson) primary intervals, confidence 0.48, and promiscuity subsample counts aligned to `result.json`.
- **Replication:** re-ran `analysis.py` so `result.json` matches the stored script hash.
