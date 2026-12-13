# Structurally ready, chemically dark: the reviewed *Trypanosoma cruzi* proteome

**Status:** completed · **Confidence:** 0.72 · **Pre-registered:** yes (`prereg.json`, hash stamped in `result.json.capsule`)

## Question

Across the reviewed (Swiss-Prot) *Trypanosoma cruzi* proteome, what fraction of proteins have an
experimental PDB structure, a confident AlphaFold model (mean pLDDT ≥ 70) and any ChEMBL bioactivity, and
which proteins are structurally well covered yet have no reported ligand at all?

## Why it matters for Latin America

Chagas disease is caused by *T. cruzi*, is concentrated almost entirely in Latin America, and has two
drugs, both from the 1970s, both with serious tolerability problems. A protein that already has a usable
structure but no reported chemistry is the cheapest possible entry point for a screening or
structure-based design campaign: the structural work is already paid for and the chemical space is
unclaimed. Naming that set converts a diffuse "we need new Chagas targets" into a concrete,
publicly-auditable shortlist that a medicinal chemistry or structural biology group can act on.

## Pre-registered hypothesis

Among reviewed *T. cruzi* proteins that are **structurally ready** — a confident AlphaFold model
(mean pLDDT ≥ 70) and/or at least one experimental PDB structure — **more than half have no reported
small-molecule bioactivity in ChEMBL at all**.

**Primary metric:** the proportion of structurally ready proteins that are chemically untouched (zero
ChEMBL activity records carrying a `pchembl_value` against any ChEMBL target whose `target_components`
include that accession), with a Wilson score 95% interval.
**Decision rule, fixed in advance:** supported if the Wilson 95% lower bound exceeds 50%; refuted if the
upper bound falls below 50%; otherwise inconclusive.

## Data

| Source | Query | Records |
|---|---|---|
| UniProtKB/Swiss-Prot | `taxonomy_id:5693 AND reviewed:true` | 115 reviewed proteins (primary denominator) |
| UniProtKB/Swiss-Prot | `organism_id:5693 AND reviewed:true` | 57 reviewed proteins (sensitivity scope) |
| AlphaFold DB | `prediction/<accession>`, one call per accession | 114 models, mean pLDDT from `globalMetricValue` |
| RCSB PDB search API | `reference_sequence_identifiers.database_accession` exact match, per accession | independent experimental-structure flag |
| ChEMBL target | `organism__icontains=Trypanosoma cruzi`, plus a batched reverse lookup on `target_components__accession__in` over all 115 accessions | 29 target records resolved, 9 mapped into the reviewed set |
| ChEMBL activity / assay | `pchembl_value__isnull=false` per mapped target; `assay_type__in=B,F`; `assay.json?confidence_score__gte=8` | 32,487 pchembl-bearing activities on mapped targets |
| Europe PMC | protein/gene name AND (*T. cruzi* OR Chagas) AND (inhibitor OR inhibition OR "drug target") | per-protein medicinal-chemistry co-mention counts |

The denominator is pulled from UniProt alone and cannot move with either the AlphaFold numerator or the
ChEMBL numerator. Two scope decisions were fixed before the analysis and are recorded in `prereg.json`:
the primary population is the taxonomy-wide reviewed set (115 entries, which includes strain-level
entries such as CL Brener) rather than the species-level set of 57 that `task.md` suggested, with the
narrower set retained as a pre-registered sensitivity analysis; and the unreviewed proteome is out of
scope, so this covers 115 of roughly 19,242 entries in the CL Brener reference proteome UP000002296.

## Method

Each reviewed accession carries three independent flags. *Experimental structure*: any PDB
cross-reference in the UniProt entry, cross-checked against a per-accession RCSB search query.
*Model confidence*: AlphaFold DB mean pLDDT, thresholded at 70 (and at 90 for sensitivity).
*Chemical coverage*: at least one ChEMBL activity record with a `pchembl_value` against a ChEMBL target
whose components include that accession; identifier resolution was done in both directions (organism
string and batched accession reverse lookup) and every mapping failure is counted below.

Proportions carry Wilson score 95% intervals. The headline was additionally re-estimated with a
clustered bootstrap that resamples paralogue/gene families rather than individual accessions, because
reviewed entries include paralogue families and strain duplicates. The pre-registered null for the
structure–chemistry relationship is independence between experimental-structure status and chemical
coverage, tested by a permutation test (10,000 permutations) on the 2×2 table with the difference in
coverage proportions as the statistic. All randomness is seeded from a single integer in `analysis.py`.

## Results

**The hypothesis is supported, with room to spare.** Of the 97 structurally ready reviewed *T. cruzi*
proteins, **90.72% (95% CI 83.30–95.04, 88 of 97) have no reported ligand in ChEMBL at all** — the
pre-registered lower bound of 83.30% is far above the 50% decision threshold.

The two coverage axes are wildly asymmetric. AlphaFold has a model for 99.13% (95.24–99.85) of the
reviewed proteome and a confident one (mean pLDDT ≥ 70) for 83.48% (75.63–89.16); 37.39%
(29.09–46.51) clear the stricter pLDDT ≥ 90 bar. Experimental structures exist for 18.26%
(12.27–26.31). Against that, **any ChEMBL bioactivity exists for only 7.83% (4.17–14.21), i.e. 9 of 115
proteins**, and the fully covered fraction the question asks about — experimental structure *and*
confident model *and* chemistry together — is **6.09% (2.98–12.03), 7 of 115 proteins**. Taking the whole
reviewed proteome as the denominator, 76.52% (68.00–83.33) of it is simultaneously structurally ready and
chemically dark.

Chemical coverage is not random with respect to structural work: proteins with an experimental PDB
structure are **31.21 percentage points (10.89–52.94) more likely** to carry ChEMBL chemistry than those
without, and the independence null is rejected (permutation p = 0.0002). The same commercial and academic
attention that produced a crystal structure also produced the chemistry — which is precisely why the
AlphaFold-only proteins are unclaimed.

**Fourteen of the 88 dark proteins already have an experimental PDB structure**, so they need no
structural work at all before a screen. The highest-confidence members of the dark set include tyrosine
aminotransferase (pLDDT 98.4, 1 PDB entry), proline racemase A and B (97.8 and 97.6), dihydroorotate
dehydrogenase (97.6, with 58 PDB entries), dihydrolipoyl dehydrogenase (97.0), arginine kinase (96.0),
chagasin (95.4) and glycosomal phosphoenolpyruvate carboxykinase (94.5). The full ranked list is in
`shortlist_full.json`; the top 15 are in `result.json.shortlist` and Figure 3.

## Sensitivity & triangulation

All seven pre-registered checks hold.

- **pLDDT ≥ 90 instead of ≥ 70:** dark share 81.25% (68.06–89.81) on n = 48 (39 dark). Lower than the
  primary estimate — the best-modelled proteins are slightly better studied — but still decisively above 50%.
- **Species-level reviewed set only (`organism_id:5693`, 57 entries):** dark share 83.33% (69.40–91.68) on
  n = 42 structurally ready, 35 dark.
- **Chemistry restricted to binding/functional assays against targets with an assay at
  `confidence_score` ≥ 8:** 90.72% (83.30–95.04), 88 dark — identical to the primary, because every one
  of the 9 chemically touched proteins survives the stricter assay filter. No protein was counted dark
  through a failed lookup in this run.
- **Clustered uncertainty:** resampling the 86 gene/paralogue families instead of accessions gives
  90.72% (84.62–96.00), essentially the Wilson interval, so the result does not rest on treating
  paralogues as independent.
- **Triangulation A (structures, independent source):** the UniProt PDB cross-reference flag and a direct
  per-accession RCSB PDB search agree on 115 of 115 accessions, 100.00% (96.77–100.00).
- **Triangulation B (chemistry, independent source):** Europe PMC medicinal-chemistry co-mentions are far
  thinner for the dark set than for the chemically touched set — median 2.0 hits versus 141.0, Cliff's
  delta 0.664 (large). ChEMBL emptiness therefore tracks a real absence of medicinal-chemistry
  literature rather than being purely a curation artefact, though see the limitations.
- **Null model:** independence between experimental-structure status and chemical coverage is rejected
  (p = 0.0002), as described above.

## Limitations

- **The denominator is the curated proteome, which is the most-studied slice.** 115 reviewed entries
  against roughly 19,242 in UP000002296. Swiss-Prot entries are curated because someone studied the
  protein, so this estimate is almost certainly a *floor* on how chemically dark the full proteome is.
- **Absence of a ChEMBL record is absence of a published, curated measurement.** ChEMBL holds no negative
  results, so a protein counted as dark may have been screened unsuccessfully and never reported.
  Dihydroorotate dehydrogenase, with 58 deposited structures and no ChEMBL activity against the *T. cruzi*
  accession, is the clearest illustration that curation and accession-level annotation, not biology, can
  put a protein in the dark set.
- **Identifier mapping is lossy and is reported, not hidden.** 106 of 115 reviewed accessions resolve to
  no ChEMBL target at all, 1 has no AlphaFold model, and only 9 of the 29 resolved ChEMBL *T. cruzi*
  target records map onto a reviewed accession. In this proteome, "has a ChEMBL protein target" and "has
  ChEMBL chemistry" coincide exactly, so the bottleneck is as much ChEMBL's protein-target annotation as
  it is the absence of screening.
- **A confident model is not a druggable pocket.** No pocket detection, ligandability scoring or docking
  was run. "Structurally ready" here means "a usable structure exists", not "a binding site exists".
- **Mean pLDDT is a whole-chain average**, so a protein with an ordered domain and a long disordered tail
  can fall below the threshold while being perfectly tractable at the domain level.
- **Whole-organism and cell-based ChEMBL targets carry no protein accession**, so *T. cruzi* phenotypic
  screening data is invisible to a protein-level mapping and is excluded by construction.
- **Triangulation B is term-based and noisy.** Generic protein names inflate Europe PMC counts — actin
  returns 3,632 hits on a query that cannot distinguish the parasite protein from any other actin — so
  the medians are indicative, not a clean measurement.
- Wilson intervals assume independent proteins; the clustered bootstrap is reported alongside for that reason.

## Related work

- Pedro-Rodríguez et al. (2022), *The Use of AlphaFold for In Silico Exploration of Drug Targets in the
  Parasite Trypanosoma cruzi*, [10.3389/fcimb.2022.944748](https://doi.org/10.3389/fcimb.2022.944748) —
  the closest prior work; we extend it by joining model confidence to ChEMBL chemical coverage and
  quantifying the dark fraction with intervals and a pre-registered decision rule.
- Field et al. (2022), *Anti-trypanosomatid drug discovery: progress and challenges*,
  [10.1038/s41579-022-00777-y](https://doi.org/10.1038/s41579-022-00777-y) — establishes the thin pipeline
  that our chemical-coverage denominator measures directly; our result agrees and gives it a number.
- *Identification of novel compounds against Trypanosoma cruzi using AlphaFold structures* (2025),
  [10.1016/j.csbj.2025.05.002](https://doi.org/10.1016/j.csbj.2025.05.002) — the downstream use case this
  shortlist is meant to feed.
- *A resource for improved predictions of Trypanosoma and Leishmania protein three-dimensional structure*
  (2021), [10.1371/journal.pone.0259871](https://doi.org/10.1371/journal.pone.0259871) — earlier structure
  prediction resource; our result quantifies how far structural coverage has since outrun chemistry.
- *Prioritization of chemical scaffolds using the TDR Targets database* (2026),
  [10.1371/journal.pntd.0014648](https://doi.org/10.1371/journal.pntd.0014648) — a complementary,
  chemistry-first route to the same prioritisation problem.

## What would change our mind

- A pocket-detection or ligandability run showing that most of the dark shortlist has no tractable
  binding site would make "structurally ready" the wrong description, even though the coverage arithmetic
  would stand.
- Extending the analysis to the full 19,242-entry unreviewed proteome could move the estimate in either
  direction: more dark proteins, but also many low-pLDDT entries that would never have been called ready.
- Evidence that ChEMBL's accession-level annotation systematically misses *T. cruzi* chemistry — for
  instance a manual check of the dihydroorotate dehydrogenase literature recovering published inhibitors
  that ChEMBL links only to a whole-organism target — would shrink the dark set.
- A reviewer substituting a per-domain pLDDT for the whole-chain mean could change which proteins clear
  the confidence bar, although the pLDDT ≥ 90 sensitivity suggests the direction of that effect is small.

## Next steps

1. Run pocket detection and ligandability scoring over the 88 dark structures; re-rank the shortlist by
   pocket quality rather than by pLDDT.
2. Check essentiality and phenotype evidence for the shortlist in TriTrypDB/TDR Targets, which carry
   parasite-specific evidence that UniProt and ChEMBL do not.
3. Repeat the coverage measurement on the unreviewed proteome in partitions, reporting the reviewed set
   as the upper bound on annotation quality.
4. Compare against *Leishmania* and *T. brucei* to test whether the structural-versus-chemical asymmetry
   is a *T. cruzi* phenomenon or a kinetoplastid-wide one.
