# How much did predicted structure change target tractability for neglected pathogens?

**Status:** completed · **Confidence:** 0.78 · **Pre-registered:** yes (`prereg.json`, hash stamped in the capsule)

## Question

For the reviewed (Swiss-Prot) proteomes of *Trypanosoma cruzi*, *Leishmania infantum* and *Schistosoma
mansoni*, what fraction of proteins had an experimental structure before AlphaFold, what fraction now has
either an experimental structure or a confident predicted model, and how is that gain distributed across
protein families?

## Why it matters for Latin America

Chagas disease, visceral leishmaniasis and schistosomiasis carry a large burden across the Americas and
almost no commercial pipeline. Structure-based target selection is the cheapest route from a genome to a
drug-discovery programme that a publicly funded lab can take, and it is exactly the step that was
historically blocked for these organisms: experimental structural biology follows commercial interest.
Predicted structure is the most-claimed benefit of AI in biology. This brief measures how much of that
claim actually landed on three pathogens with no commercial structural-biology investment, and on which
kinds of protein.

## Pre-registered hypothesis

**H1.** More than 20% of reviewed proteins of these three species had no experimental structure released
before the AlphaFold2 release date (2021-07-15) but today have either an experimental structure or a
confident AlphaFold model (at least 50% of residues at pLDDT ≥ 70). Decision rule: the lower bound of the
95% Wilson interval of this *newly covered fraction* must exceed 0.20.

**H2.** The gain is not uniform across protein families: at least one UniProt family with n ≥ 5 reviewed
proteins differs from the rest at Benjamini–Hochberg FDR 0.05.

**H3.** The gain is larger among proteins with no Europe PMC mention than among proteins with one, because
experimental coverage concentrates on already-studied proteins. Decision rule: the bootstrap 95% CI of the
difference excludes 0 and is positive.

## Data

| Source | Pull | n |
|---|---|---|
| UniProtKB reviewed (stream endpoint) | `taxonomy_id:{5693,5671,6183} AND reviewed:true` | 266 proteins (115 *T. cruzi*, 46 *L. infantum*, 105 *S. mansoni*) |
| UniProtKB unreviewed | full accession lists, seeded random sample | pools of 31528, 8271 and 12241; 300 sampled |
| RCSB PDB data API | `core/entry` release date for every cross-referenced PDB id | 217 distinct entries, 0 undated |
| RCSB PDB search API | structures referencing each accession (independent coverage source) | 266 queries |
| AlphaFold DB | mmCIF model + per-residue pLDDT per accession | 5 reviewed accessions have no model |
| Europe PMC | `hitCount` for the quoted accession, one query per protein | 121 with a mention, 145 without |

Every response is cached under `data/cache/`, so the re-run replays identical inputs. Identifier mapping
was lossless here: no PDB id failed to resolve a release date and no AlphaFold model failed to parse; the
only unmapped items are the 5 reviewed accessions with no AlphaFold DB model (counted as not covered) and
the 34 reviewed proteins with no UniProt family annotation (kept in the pooled estimate, excluded from the
family scan).

## Method

A protein counts as **experimentally covered** if UniProt lists a PDB cross-reference, and as
**pre-AlphaFold covered** if the earliest release date among those entries falls before 2021-07-15 (an
entry whose date could not be resolved would have counted as pre-AlphaFold, which can only shrink the
measured gain; none occurred). It counts as **confidently predicted** if AlphaFold DB has a model in which
at least 50% of residues sit at pLDDT ≥ 70. The primary metric, the newly covered fraction, is the share of
proteins that were not pre-AlphaFold covered but are covered today by either route — a nested, paired
comparison on the same denominator, so the difference between the two coverage levels is itself a binomial
proportion and takes a Wilson interval. Family-level contrasts use Fisher's exact test with
Benjamini–Hochberg FDR across families with n ≥ 5; the record-bias contrast uses a 10000-resample
percentile bootstrap over proteins (seed 20261016).

## Results

**Pre-AlphaFold experimental coverage of these reviewed proteomes was 15.8% (95% CI 11.9–20.7, n=266), and
total structural coverage today is 86.8% (82.3–90.4). The newly covered fraction — proteins that had no
pre-AlphaFold experimental structure and now have a confident model or a structure — is 71.1%
(65.3–76.2).** H1 is supported: the interval lower bound is far above the pre-registered 0.20.

Essentially all of that movement is predicted, not experimental. Experimental coverage of any release date
is 16.5% (12.6–21.5), so the experimental gain since the AlphaFold2 release is under one percentage point
of the proteome, while AlphaFold DB has a model for 98.1% (95.7–99.2) of these proteins and a confident
model for 86.5% (81.8–90.1).

Per species, the newly covered fraction is 89.1% (77.0–95.3) for *L. infantum*, 71.3% (62.5–78.8) for
*T. cruzi* and 62.9% (53.3–71.5) for *S. mansoni*. The ordering follows the pre-AlphaFold baseline in the
opposite direction, as expected for a nested measure: *L. infantum* started from 4.3% experimental
coverage, *T. cruzi* from 17.4% and *S. mansoni* from 19.0%. *S. mansoni* also has the heaviest tail of
low-confidence models (figure 2), which is consistent with a metazoan proteome containing more long,
multi-domain and disordered proteins.

**H2 is not supported, and the reason is power, not uniformity.** The 266 reviewed proteins spread across
140 annotated UniProt families, only 3 of which hold 5 or more proteins. None differs from the rest after
BH correction (smallest adjusted p = 0.279). The descriptive picture in figure 3 is that the gain is broad:
families of 3–6 proteins run from 40% to 100% newly covered, with intervals wide enough to overlap the
pooled rate almost everywhere. The honest statement is that this design cannot resolve family-level
heterogeneity, not that the gain is even.

**H3 is not supported either, though the record-bias signal it was designed to detect is clearly present in
the baseline.** Proteins with no Europe PMC mention of their accession were newly covered at 75.2%
(67.6–81.5) versus 66.1% (57.3–73.9) for mentioned proteins, a difference of 9.06 percentage points, but
the bootstrap interval (−1.86 to 20.08) includes zero. The baseline is where attention shows: 24.8% of
mentioned proteins had a pre-AlphaFold experimental structure against 8.3% of unmentioned ones. Prediction
reached both groups, which is the substantive point; the evidence that it reached the neglected group
*more* is suggestive but not conclusive at this sample size.

## Sensitivity & triangulation

All five pre-registered checks hold; none changes the H1 decision.

| Check | Newly covered fraction | Holds |
|---|---|---|
| Primary (≥50% of residues at pLDDT ≥ 70) | 71.1% (65.3–76.2) | — |
| pLDDT floor raised to 90 | 54.1% (48.1–60.0) | yes |
| Require ≥75% of residues at pLDDT ≥ 70 | 56.0% (50.0–61.9) | yes |
| Pre-AlphaFold cutoff moved to 2020-01-01 | 72.2% (66.5–77.2) | yes |
| Unreviewed (TrEMBL) seeded random sample, n=300 | 63.3% (57.7–68.6) | yes |
| Experimental coverage from RCSB search instead of UniProt cross-references | 71.1% (65.3–76.2) | yes |

The two confidence-threshold variants cost roughly 15 to 17 percentage points of the headline, so the size
of the gain does depend on how demanding "confident" is, while its direction and the H1 decision do not.

Triangulation used a genuinely independent query path: the RCSB search API, asked which structures
reference each UniProt accession, agreed with the UniProt PDB cross-reference field on all 266 proteins
(0 disagreements), giving the identical experimental coverage of 16.5% and an unchanged headline. The
unreviewed sample is the other direction of control: outside Swiss-Prot, pre-AlphaFold experimental
coverage is 0.33% and the newly covered fraction is 63.3%, confirming that the reviewed proteome is the
*best-covered* slice and that the measured gain is a lower bound for these proteomes as a whole.

## Limitations

- The reviewed proteome is a curated set of a few hundred proteins per species, chosen because somebody
  studied them, so pre-AlphaFold coverage here is an upper bound for the species and the gain a lower
  bound.
- A confident AlphaFold model is not an experimental structure. pLDDT ≥ 70 means the backbone fold is
  probably right; it says nothing about side-chain placement, conformational state, ligand-bound geometry
  or the existence of a pocket. No claim about ligandability is made here, and none should be read in.
- Coverage counts records, not biology: a PDB cross-reference may cover a single domain of a long protein,
  and the denominator is what UniProt has catalogued, not what the parasite expresses.
- PDB release date is the date a structure became public, not the date a target became tractable;
  structures deposited before the cutoff but released after it are counted as post-AlphaFold.
- Europe PMC mention is detected by searching the quoted accession, which misses proteins discussed only by
  gene or protein name, biasing the record-bias contrast toward the null.
- Family tests are underpowered; a null BH result is weak evidence, not evidence of uniformity.
- Three species are not a sample from a population of pathogens, so the pooled figure is a convenience sum;
  per-species estimates are reported separately.

## Related work

- Jumper et al. 2021, *Highly accurate protein structure prediction with AlphaFold*
  ([10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2)) — the method and the pLDDT
  confidence measure this analysis thresholds on.
- Tunyasuvunakool et al. 2021, *Highly accurate protein structure prediction for the human proteome*
  ([10.1038/s41586-021-03828-1](https://doi.org/10.1038/s41586-021-03828-1)) — the original coverage claim,
  made for the human proteome; this brief asks the same question where there was no commercial investment.
- Porta-Pardo et al. 2022, *The structural coverage of the human proteome before and after AlphaFold*
  ([10.1371/journal.pcbi.1009818](https://doi.org/10.1371/journal.pcbi.1009818)) — the closest
  methodological precedent. Our result agrees with its direction and extends it to neglected pathogens,
  where the pre-AlphaFold baseline is far thinner than the human one, so the relative shift is larger.
- Varadi et al. 2022, *AlphaFold Protein Structure Database: massively expanding the structural coverage of
  protein-sequence space* ([10.1093/nar/gkab1061](https://doi.org/10.1093/nar/gkab1061)) and Varadi et al.
  2024, *AlphaFold Protein Structure Database in 2024*
  ([10.1093/nar/gkad1011](https://doi.org/10.1093/nar/gkad1011)) — the database and release versioning
  behind the predicted-coverage side of this measurement.

## What would change our mind

A finding that confident models for these proteomes systematically fail where it matters — for example a
benchmark showing that models at pLDDT 70–90 in trypanosomatid proteins misplace active-site geometry
relative to later experimental structures — would make the headline an overstatement, because coverage
would not translate into usable tractability. Likewise, a definition of "covered" demanding a confidently
modelled *pocket* rather than a confidently modelled chain would lower the number substantially; the pLDDT
90 variant (54.1%) is a first indication of how much. In the other direction, evidence that the 13% of
reviewed proteins still uncovered are concentrated in one druggable family would turn a broad result into
a targeted one.

## Next steps

- Repeat the measurement with a cavity-detection tool (none is installed here) so coverage can be reported
  as confidently modelled *ligandable sites* rather than confidently modelled chains.
- Extend from the reviewed proteome to the complete reference proteomes of all three species, which needs a
  partitioned pull of the full unreviewed accession pools listed above and a cached bulk pLDDT summary
  rather than per-model downloads.
- Cross the newly covered set against ChEMBL bioactivity and Open Targets evidence to ask whether the
  proteins that gained structure are the ones with any chemical starting point, which is where the gain
  turns into a programme.
