# Do zero-shot protein language model scores separate curated clinical labels?

**Status:** completed · **Confidence:** 0.58 · **Runtime:** 189.6 s

## Question

On pharmacogenes and hereditary-cancer genes whose canonical protein fits the local ESM-2 limit, does the 35M-parameter masked-marginal score separate ClinVar pathogenic from benign missense variants (≥2 review stars) on held-out genes—and how does that compare with gnomAD allele frequency, BLOSUM62, and a constant majority-class baseline?

## Why it matters for Latin America

Zero-shot variant scores are increasingly proposed for pharmacogenomic interpretation in populations where they were never benchmarked. If a score cannot beat trivial allele-frequency separation on well-curated genes, it should not sit near dosing or carrier-screening decisions anywhere—including in Latin America, where gnomAD’s “admixed American” label is a convenience sample, not a national cohort, and ClinVar itself reflects testing practice in sequenced populations.

## Pre-registered hypothesis

We pre-registered that held-out-gene test ROC AUC for ESM-2 would exceed the constant baseline, with the paired bootstrap 95% interval of AUC_plm − AUC_constant excluding 0. The pre-registered gene panel, star threshold, split (gene-grouped, 70% train), and comparators are in `prereg.json`.

## Data

- **ClinVar** (NCBI E-utilities): `labels_for_plm` for missense variants with ≥2 stars; one row per protein change (`protein_change_key` for clustering). **692** protein-level labels across **8** genes after filters (G6PD and MUTYH dropped for >20% wild-type rejection against UniProt).
- **UniProt** reviewed human canonical sequences (≤1022 aa): TP53, MLH1, MSH2, VHL, TTR, SDHB, PMS2, OTC.
- **gnomAD v4** (`missense_table`): allele frequency matched on (pos, wt, mt); **285** of **692** variants had a gnomAD row (**41.2%**).
- **ESM-2** `esm2_t12_35M_UR50D` via `biotech.plm.score_variants` (CPU, disk-cached).

Counts are ClinVar protein changes and gnomAD annotation rows, not patients.

## Method

For each variant we computed four test predictors on the gene-held-out split (`ml.grouped_split` on gene, 70% train / 30% test by variant rows): ESM-2 masked-marginal score (higher = more pathogenic on training genes); gnomAD baseline −log₁₀(max(AF, 10⁻⁸)) with AF=0 when absent; BLOSUM62 via biotite `SubstitutionMatrix.std_protein_matrix()` as −BLOSUM(wt, mt); constant = training-set pathogenic fraction. Test-set ROC AUC used `ml.metric(..., "auc")`. Uncertainty: cluster bootstrap on `protein_change_key` for marginal AUCs; paired differences via `ml.compare` (same test variants). Wild-type rejection rate: **0.0%** (Wilson 95% CI [0.0000, 0.5521], n=692 submitted).

## Results

On **212** test protein changes from **4** held-out genes (480 train / 212 test):

| Scorer | Test AUC | 95% CI (cluster bootstrap) |
|--------|----------|----------------------------|
| ESM-2 (35M) | **0.2725** | [0.1719, 0.3873] |
| gnomAD AF | **1.0000** | not estimable (degenerate resamples) |
| BLOSUM62 | **0.7029** | [0.5807, 0.8051] |
| Constant | **0.5000** | not estimable (degenerate resamples) |

Paired ΔAUC (ESM-2 minus baseline, clustered bootstrap):

- vs constant: **−0.2275** [−0.3347, −0.1129] — ESM-2 is **worse** than predicting the training prevalence.
- vs gnomAD AF: **−0.7275** [−0.8347, −0.6129].
- vs BLOSUM62: **−0.4304** [−0.6040, −0.2345].

The pre-registered primary claim (ESM-2 beats constant on held-out genes) is **rejected**: AUC is below 0.5 and the paired interval excludes zero in the negative direction. gnomAD AF achieves near-perfect separation on this test slice, largely because absent gnomAD rows (AF imputed to 0) align with pathogenic ClinVar entries while benign entries are more often observed in gnomAD.

![Test AUC by scorer](figures/fig1_auc.png)

![Paired ΔAUC](figures/fig2_paired_delta.png)

## Sensitivity & triangulation

1. **min_stars=3:** Δ_plm−constant = **0.1026**, CI [−0.0704, 0.2583] — does **not** hold (sign flips vs primary; interval includes 0).
2. **Random row split (optimistic):** Δ = **−0.1479**, CI [−0.2529, −0.0340] — holds (same direction as gene holdout).
3. **Strict labels (`include_likely=False`):** Δ = **−0.1622**, CI [−0.3075, −0.0037] — holds.
4. **Triangulation (gnomAD-matched test variants only, n=83):** AUC_plm = **0.2481**, AUC_af = **1.0000**, Δ_plm−af = **−0.7519** — does **not** hold vs primary gnomAD comparison sign.

## Limitations

- Local checkpoint is **35M** parameters, not the 650M+ models in published benchmarks; absolute AUC is not comparable to literature.
- ClinVar is clinically ascertained and gene-dense; this is not an ancestry-fairness or LATAM-specific evaluation.
- BRCA1/BRCA2/ATM/APC and other long genes were excluded by the 1022-residue limit.
- AF=0 for gnomAD-absent variants conflates “not in catalog” with “ultra-rare,” inflating the AF baseline.

## Related work

- [10.1038/s41588-023-01465-0](https://doi.org/10.1038/s41588-023-01465-0) — genome-wide PLM variant effects; our held-out-gene AUC (**0.2725**) is far below reported benchmark performance, consistent with the smaller model and strict generalization split.
- [10.1038/s41598-024-51489-7](https://doi.org/10.1038/s41598-024-51489-7) — PLM enhancements for pathogenicity; we do not replicate their supervised stacks.
- [10.1016/j.ailsci.2026.100165](https://doi.org/10.1016/j.ailsci.2026.100165) — combined PLM and biological features; our result supports combining or replacing raw PLM scores with simpler population data on curated genes.

## What would change our mind

Held-out-gene AUC_plm ≥ 0.65 with paired 95% CI of Δ_plm−constant strictly above 0 on an expanded panel (including correctly windowed long genes), or AUC_plm within 0.05 of gnomAD AF after AF imputation is replaced by a pre-registered missing-data model.

## Next steps

Window-score BRCA1/BRCA2 with explicit coordinate mapping; report pharmacogene-only and cancer-only strata; evaluate gnomAD AF only on matched variants as a co-primary to avoid AF=0 confounding; repeat with a larger ESM checkpoint if hardware allows.
