# Does gnomAD's exome/genome split change a pharmacogenomic ancestry contrast?

**Status:** completed · **Confidence:** 0.45

## Question

Across CPIC pharmacogenes, how much does gnomAD's exome/genome split shift the panel mean admixed American (amr) versus non-Finnish European (nfe) allele-frequency contrast, and do published-style conclusions flip when exome and genome rows are analysed separately rather than pooled?

## Why it matters for Latin America

Pharmacogenomic guidelines are often calibrated on European-ancestry cohorts, while prescribing in Latin America relies on labels that rarely match any single national population. Prior briefs in this repository compare allele frequencies *within* a variant, where both ancestry groups share one call set. Any analysis that *aggregates* across variants pools two gnomAD denominators: on CYP2C9, exome rows carry roughly tenfold more allele numbers than genome rows. Whether that mixing changes an amr–nfe panel mean in actionable genes is a cheap methodological check before interpreting population contrasts in PGx pipelines.

## Pre-registered hypothesis

Pooling exome-preferred missense rows does not materially shift the panel mean amr–nfe contrast away from the exome-only mean (H0: Δ_pool_minus_exome = mean(d_pooled) − mean(d_exome) = 0). The pre-registered decision rule is a 95% variant-clustered bootstrap interval on Δ_pool_minus_exome; exclusion of zero rejects H0. This estimand is a **composition check** on rare missense rows; it does not by itself test whether quoting amr allele frequency at common star-allele sites would change.

## Data

- **gnomAD v4** (`gnomad_r4`, GRCh38) via GraphQL; release described in **10.1038/s41586-024-07448-x** (`data.datasets` `doi_display`). Canonical-transcript missense variants for 14 CPIC pharmacogenes and an eight-gene descriptive panel (BRCA1, BRCA2, TP53, NF1, RB1, MEN1, VHL, SDHB).
- Per variant: exome and genome population allele counts for `amr` and `nfe`; quality filter AN ≥ 1000 in both groups for the call set used.
- Mapping losses: 525 non-canonical-transcript missense rows dropped, 0 unparseable HGVS protein strings; 10,479 exome-sourced rows and 686 genome-sourced rows in `missense_table` metadata; 2,043 rows carry gnomAD `segdup` flags.

## Method

For each variant, d = AF_amr − AF_nfe (missing when AN = 0 for either group). d_pooled follows `missense_table` (exome when present, else genome). d_exome and d_genome use the respective call sets. **Primary (pre-registered) estimand:** Δ_pool_minus_exome = mean(d_pooled) − mean(d_exome) over 11,165 variants. Because exome preference sets d_pooled = d_exome whenever exome data exist, this Δ is a **686-variant genome-only composition shift**, not paired exome–genome disagreement on shared variants. **Paired secondary estimand:** mean(d_exome − d_genome) on the 2,737 variants with both contrasts, with median and 5% trimmed mean reported descriptively. Uncertainty: percentile bootstrap with cluster = `variant_id` (or gene for gene-clustered paired and sign-flip summaries), n_boot = 2000, seed 20261017. **Exploratory:** mean absolute amr AF gap |AF_exome − AF_genome| at five curated PGx missense sites (n = 5).

## Results

- **Primary Δ_pool_minus_exome:** 0.000003 allele-frequency points, 95% CI [−0.000002, 0.000008], n = 11,165. Interval includes zero; **decision_met** is false. Only genome-only rows move this mean (mean contrast on those 686 rows: 0.000002, 95% CI [0.000000, 0.000005], n = 686).
- **Mean amr–nfe contrast on pooled rows:** −0.000046 (95% CI [−0.000119, 0.000027], n = 11,165). **Mean on exome rows only:** −0.000049 (95% CI [−0.000128, 0.000031], n = 10,479). No gene-level mean flipped sign between pooled and exome-only summaries (0 of 14 genes).
- **Paired d_exome − d_genome (secondary):** panel mean −0.000199 (95% CI [−0.000320, −0.000077], n = 2,737), but **median 0.0** (n = 2,737) and **5% trimmed mean −0.000006** (n = 2,737). After dropping segdup-flagged pairs, the variant-clustered mean is −0.000112 with 95% CI [−0.000239, 0.000004] (n = 2,117), which **includes zero**. Gene-clustered bootstrap on the full paired panel gives the same mean −0.000199 with 95% CI [−0.000322, −0.000081] (n = 14 genes).
- **Mean on genome rows:** 0.000008 (95% CI [−0.000191, 0.000190], n = 3,423). **Δ_pool_minus_genome:** −0.000054 (95% CI [−0.000184, 0.000068], n = 11,165).
- **Sign flips (all paired variants):** 0.300329 (822 of 2737), Wilson 95% CI [0.283445, 0.317772]; gene-clustered bootstrap 95% CI [0.278440, 0.320542] (n = 14 genes). Among both contrasts non-zero: 0.151392 (261 of 1724, CI [0.135249, 0.169085]). With max(|d|) ≥ 0.01: 0.068182 (3 of 44); with max(|d|) ≥ 0.05: 0.0 (0 of 19).
- **Curated PGx missense sites** (exome vs genome amr AF): mean absolute gap 0.046045 AF points (n = 5 sites; 1 of 5 flips sign of d). CYP2C9 p.Arg144Cys gap 0.025600 (no sign flip); NAT2 p.Arg197Gln 0.046579; **NUDT15 p.Arg139Cys 0.020593** (no sign flip); CYP2D6 p.Ser486Thr 0.078448 (segdup); CYP2D6 p.Arg296Cys sign flip (segdup).

## Sensitivity & triangulation

| Analysis | Result | Holds |
|----------|--------|-------|
| Drop genome-only rows | Δ = 0 by definition; n_removed = 686, n_remaining = 10,479 | yes |
| Full pooled panel (primary) | Δ = 0.000003, CI [−0.000002, 0.000008]; n_remaining = 11,165 | yes |
| AN ≥ 5000 | Δ = 0.000003, CI [−0.000002, 0.000008]; n_removed = 0 | yes |
| Gene-clustered bootstrap (Δ) | Δ = 0.000003, CI [−0.000001, 0.000008] | yes |
| Cancer-gene panel (same API) | Δ = −0.000001, CI [−0.000003, 0.000002]; point inside primary CI | **yes** |
| Drop segdup (Δ_pool−exome) | Δ = 0.000000, CI [−0.000004, 0.000005]; n_removed = 2043 | yes |
| Drop ABCB1 | Δ = 0.000003, CI [−0.000002, 0.000009]; n_removed = 1504 | yes |
| Paired mean, drop segdup | −0.000112, CI [−0.000239, 0.000004]; n_remaining = 2117 | yes |
| ami group | Does not enter amr–nfe contrasts | yes |

Pre-registered depth floors AN ≥ 1000 and AN ≥ 5000 remove zero rows on this panel (every analysed variant already meets AN ≥ 1000). Triangulation **holds** because the cancer-panel Δ lies inside the CPIC primary interval; the source is still not independent (same gnomAD v4 API).

## Limitations

- gnomAD `amr` is an admixed-American **sample set**, not a Latin American population; this brief is about call-set mixing, not country-level PGx risk.
- Primary Δ_pool_minus_exome cannot detect exome–genome disagreement on variants with exome data; use paired summaries and curated-site AF gaps for actionable alleles.
- Canonical **missense-only** panel; star alleles defined by non-missense variants (e.g. CYP2C19*2, CYP3A5*3) are outside scope.
- ABCB1 is in the CPIC gene list but lacks a published CPIC dosing guideline (ClinPGx provisional level C); a drop-ABCB1 sensitivity leaves Δ unchanged in sign and magnitude.
- G6PD is X-linked; ploidy is not adjusted.

## Related work

gnomAD v4 documents separate exome and genome call sets and ancestry groups that differ between call sets (**10.1038/s41586-024-07448-x**, dataset DOI). A 2025 Nature Communications paper improves allele frequencies through **local ancestry inference** within Admixed American and African American subsamples (10.1038/s41467-025-63340-2); it does not describe exome-versus-genome pooling. Under-representation of non-European cohorts motivates caution when transferring amr–nfe contrasts to Latin American care (10.1016/j.cell.2019.02.048). CPIC-actionable catalogues (10.24875/ric.20003239) motivate the gene panel; this brief tests a **data artefact**, not guideline performance.

## What would change our mind

A confirmatory replication should pre-register a fixed CPIC star-allele or high–max-AF site list with decision rules on |AF_amr,exome − AF_amr,genome| and on sign(d_exome) versus sign(d_genome), with variant- or gene-clustered intervals. A genome-heavy panel where genome-only rows are a large fraction *and* genome-only mean contrasts systematically differ would also shift Δ_pool_minus_exome.

## Next steps

Extend to non-missense star-allele-defining variants; test PASS-filtered allele counts; compare exome-only versus genome-only reporting in PGx pipelines that aggregate across variants.

## Revision notes

- Softened paired “disagree” language: report median 0.0, 5% trimmed mean −0.000006, and segdup-dropped paired CI [−0.000239, 0.000004] including zero; figure 3 annotates median, mean, and trimmed mean.
- Implemented pre-registered triangulation **holds** rule (cancer-panel Δ inside primary CI); figure 1 plots four distinct Δ estimates (primary, segdup drop, ABCB1 drop, triangulation).
- Added gene-clustered bootstrap for paired mean and sign-flip fraction; bootstrap CI for genome-only mean; exploratory curated-site mean |ΔAF_amr| (0.046045, n = 5) including NUDT15; ami sensitivity documented as non-operative for amr–nfe.
- Related work: v4 call-set structure cited via dataset DOI; Nat Commun paper scoped to local ancestry only; citations remain OpenAlex-verified in `related_work`.
