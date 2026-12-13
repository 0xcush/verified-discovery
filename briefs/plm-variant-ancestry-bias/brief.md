# Does an ESM-2 variant-effect score carry the same allele-frequency information in Admixed American as in European gnomAD data?

**Status: inconclusive.** Confidence 0.35.

## Question

Is the slope of the ESM-2 masked-marginal variant-effect score on log10 allele frequency the same in
gnomAD's Admixed American (`amr`) genetic-ancestry group as in Non-Finnish European (`nfe`), once the
sample-size asymmetry between the two groups is handled?

## Why it matters for Latin America

Zero-shot variant-effect prediction from a protein language model is the most widely deployed
AI-in-genomics capability, and it is increasingly used to triage variants of uncertain significance.
The reference allele-frequency data it is read against is overwhelmingly European: at v4 exome
missense sites analysed here the median allele number in `nfe` is 1111826 against 44698 in `amr`, a
ratio of 24.87 to 1. If score behaviour differs where reference depth is thin, deployment in the
region inherits a bias that is invisible in the usual benchmarks. The question is therefore not whether
the model is good, but whether its relationship to population data is the same on both sides.

## Pre-registered hypothesis

`prereg.json` (written before any analysis code) states H0 as slope_amr − slope_nfe = 0 after depth
matching, with the hypothesis rejected if the 95% gene-clustered bootstrap interval of that
difference excludes 0. Primary metric: the difference of ordinary-least-squares slopes of the ESM-2
masked-marginal score (nats) on log10 depth-matched allele frequency, in nats per decade of allele
frequency.

## Data

* **gnomAD v4.1** (GraphQL API), missense variants on the canonical transcript of all 16 pre-registered
  genes: 5378 scored variants (5026 exome rows enter the primary estimand; 352 genome rows are a
  separate stratum).
* **gnomAD v3.1.2 genomes**, for triangulation: 1782 depth-matched rows after restricting to protein
  positions already scored (1804 selected, 22 outside scored positions).
* **UniProtKB/Swiss-Prot** reviewed human sequences for 16 genes. `gene_exact:NAT2` returned three
  reviewed hits (P11245, Q9H2H9, Q6N069); the analysis kept P11245 and recorded the ambiguity in
  `result.json` provenance.
* **ESM-2 `esm2_t12_35M_UR50D`**, run locally on CPU, masked-marginal scoring.

Identifier and coordinate bookkeeping: 628 non-canonical transcript rows were dropped by the client,
and the wild-type rejection rate of `plm.score_variants` was 0 percent of 5378 submitted variants.

Scope note: `countries` is `all LATAM` because the question is regional; gnomAD does not expose
country-level strata for these ancestry groups, so no per-country estimate was possible.

## Method

The **primary** slope uses **gnomAD v4 exome rows only** (genome rows pooled a different call set
and ~9.6-fold smaller ancestry-specific allele numbers). For every exome variant both groups' allele
counts are hypergeometrically downsampled to N = min(AN_amr, AN_nfe) with seed 20261016, so the two
groups share one detection threshold. Because `amr` is almost always the limiting sample, matched and
raw `amr` slopes coincide (attenuation 0.0). Within each group the OLS slope of score on log10
allele frequency is fitted over variants with at least one depth-matched allele copy (796 `amr` and
813 `nfe` observations across 16 genes). Intervals are 1500-resample percentile bootstraps that
resample whole **genes** and score both groups on the same resample. A second interval redraws the
hypergeometric thinning on every bootstrap resample (`primary_redraw` in `result.json`).

## Results

On the fixed-seed exome depth-matched draw the slope difference is **0.0960 nats per decade, 95% CI
[-0.0249, 0.2017]**, which **contains 0**. The pre-registered paired-variant estimand on the 242
variants observed in both groups gives **0.01959 [-0.1666, 0.1792]**. With thinning redrawn inside
the gene-clustered bootstrap the difference is **0.09068 [-0.0543, 0.2039]**, also spanning zero.

Neither within-group slope is distinguishable from zero: `amr` 0.0623 [-0.1397, 0.2299] and `nfe`
-0.0337 [-0.2414, 0.1573]. Spearman rho is -0.02681 [-0.0874, 0.0275] in `amr` and -0.02285
[-0.0873, 0.0400] in `nfe`, difference -0.00396 [-0.1002, 0.0831]. At 35M parameters this model
carries almost no allele-frequency signal in either group over these genes.

Twenty further hypergeometric draws move the point estimate over [-0.0386, 0.1990] with standard
deviation 0.0682 nats per decade. Status is **inconclusive**: the data do not support rejecting equal
slopes on the estimands that fix the variant set or integrate thinning noise, and the fixed-seed
interval already includes zero.

## Sensitivity & triangulation

Of 7 checks, 5 hold under the rule “same exclude-zero conclusion as the fixed-seed primary” (which
here means all intervals contain zero). Two exploratory checks do not hold (draw range crosses zero
when judged by sign alone; genome-only stratum too small for a stable slope).

| Check | Delta (nats/decade) | 95% CI | Holds |
|---|---|---|---|
| Primary, v4 exome depth-matched | 0.0960 | [-0.0249, 0.2017] | — |
| Thinning redrawn in bootstrap | 0.09068 | [-0.0543, 0.2039] | — |
| No depth matching (raw AN) | 0.1765 | [-0.0492, 0.3488] | yes |
| Singletons excluded (AC ≥ 2) | 0.1192 | [-0.1234, 0.4035] | yes |
| Paired variants (242 shared) | 0.01959 | [-0.1666, 0.1792] | yes |
| `afr` minus `nfe` | 0.1579 | [-0.0493, 0.3572] | yes |
| v3 disjoint sets | 0.1672 | [-0.1662, 0.4167] | yes |
| v3 paired (141 shared) | 0.03468 | [-0.2361, 0.2418] | yes |

The v3 disjoint-set delta can look larger than the v4 primary while the **paired** v3 contrast
(0.03468) stays near the v4 paired contrast (0.01959); triangulation `holds` on that paired agreement,
not on reproducing a significant disjoint-set gap. The genome-only stratum (45 `amr` / 28 `nfe` obs)
is reported but not interpreted.

Per-gene slope differences (figure 3) now include SOD1 and show variant-level bootstrap bars where
enough `amr` variants exist; 10 of 16 genes share the sign of the pooled estimate, which is not a
formal stability test (G6PD is opposite-signed at large magnitude).

## Limitations

* gnomAD's `amr` label is an Admixed American **sample set**, not a Latin American population.
* Model size 35M; near-zero slopes may reflect the checkpoint, not biology.
* Allele frequency is an indirect proxy; OTC and G6PD are X-linked without ploidy adjustment.
* NAT2 UniProt ambiguity recorded; primary uses exome rows only; 352 genome rows excluded from the
  headline estimand.
* Hypergeometric downsampling does not equalise demography.

## Related work

* Meier et al. — [10.1101/2021.07.09.450648](https://doi.org/10.1101/2021.07.09.450648). Masked-marginal method.
* Brandes et al. — [10.1038/s41588-023-01465-0](https://doi.org/10.1038/s41588-023-01465-0). Clinical calibration of PLM scores.
* Marquet et al. — [10.1007/s00439-021-02411-y](https://doi.org/10.1007/s00439-021-02411-y). Conservation mechanism.
* Chen et al. — [10.1038/s41586-023-06045-0](https://doi.org/10.1038/s41586-023-06045-0). gnomAD v3 callset.
* Sirugo et al. — [10.1016/j.cell.2019.02.048](https://doi.org/10.1016/j.cell.2019.02.048); Popejoy & Fullerton —
  [10.1038/538161a](https://doi.org/10.1038/538161a). Reference-cohort skew.
* Bergström et al. — [10.1126/science.aay5012](https://doi.org/10.1126/science.aay5012). Population-history context
  for allele-frequency structure outside European panels (does not measure a language-model score).

## What would change our mind

A larger ESM checkpoint with clearly non-zero within-group slopes; more genes for clustering; and
paired-variant or thinning-integrated intervals that exclude zero while an `afr` contrast stays near
zero would support an `amr`-specific difference. If `afr` and `amr` move together, the read would be
depth and demography, not ancestry labels.

## Next steps

1. Larger checkpoint; report delta as a fraction of the `nfe` slope.
2. ClinVar or ProteinGym labels stratified by label cohort ancestry.
3. Exome-only primary with explicit genome stratum (now implemented).

## Revision notes

* Scored all 16 pre-registered genes (removed ad hoc compute drops).
* Primary estimand restricted to gnomAD v4 **exome** rows; genome stratum separated.
* Reported NAT2 three-hit UniProt resolution; fixed `key_findings` cluster n and regression counts.
* Added gene-clustered bootstrap with **hypergeometric redraw**; v3 **paired** triangulation; per-gene
  intervals and corrected forest labels; `decision_rule_outcome` aligned with inconclusive status.

---

*Pre-registered: yes (`prereg.json`). Status inconclusive when paired-variant or thinning-integrated
intervals contain 0 even if sample-size thresholds are met. Regenerate with*
`.venv/bin/python briefs/plm-variant-ancestry-bias/analysis.py --out briefs/plm-variant-ancestry-bias`*.*
