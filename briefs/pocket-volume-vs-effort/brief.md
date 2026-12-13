# Does cavity geometry predict ChEMBL binding-assay records in kinetoplastids, once study effort is held constant?

**Slug:** `pocket-volume-vs-effort` · **Status:** inconclusive · **Confidence:** 0.45

## Question

Does the largest geometric cavity on an AlphaFold monomer add predictive signal over Europe PMC study effort for ChEMBL binding-assay bioactivity (with `pchembl_value` present), under a homology-grouped train/test split and a paired model comparison? All nine positive labels are *Trypanosoma cruzi* proteins; *Leishmania infantum* contributes negatives only.

## Why it matters for Latin America

Chagas disease and visceral leishmaniasis drive drug-discovery work across the region, but target prioritisation still leans on literature attention and model confidence. Brief `plddt-predicts-ligandability` showed that raw Europe PMC effort ranks proteins with ChEMBL binding assays about as well as mean pLDDT, without measuring pockets. A cavity detector is now available to ask whether geometry adds anything beyond effort proxies.

## Pre-registered hypothesis

Largest LIGSITE cavity volume (`plddt_min` = 70 inside `struct.pockets` before top-pocket truncation) is associated with assay-filtered ChEMBL bioactivity and adds out-of-sample discrimination once UniProt annotation score, Europe PMC hits, sequence length and years since first public are in the model. The primary test is whether the 95% paired bootstrap CI of the test AUC difference (volume + effort minus effort only) on a family-grouped split excludes zero (`prereg.json`).

## Data

- **Cohort:** 161 reviewed UniProtKB entries for *T. cruzi* (**115 of 31,643** total *T. cruzi* UniProtKB records) and *L. infantum* (**46 of 8,317** total); 160 with AlphaFold models (`n_records_analysed` = 160). Fifty-eight entries are *T. cruzi* strain CL Brener.
- **Label:** ChEMBL reverse-mapping; positive if ≥1 binding assay (`assay_type=B`) with `pchembl_value` present. Nine positives (5.625%, Wilson CI [2.987, 10.344]); **0 of 46** *L. infantum* proteins are positive. Only **9 of 160** accessions return a non-empty ChEMBL target list (all positives); 151 have empty lists (`n_unmapped` = 0 means no API failure).
- **Effort:** Europe PMC hit count per recommended protein name and organism, plus UniProt annotation score, log sequence length, years since first public. Post-hoc checks: winsorize name-query hits at the 95th percentile and median-impute generic names (actin, calmodulin, histone, sialidase).
- **Structure:** AlphaFold v6 monomer; LIGSITE (`spacing` 0.8 Å, `min_psp` 5, `min_volume` 60 Å³, `plddt_min` 70 in the scan, top 8 pockets returned); `log1p(volume_a3)` as predictor.
- **Sources:** UniProtKB, AlphaFold DB, Europe PMC, ChEMBL (see `result.json` `data.datasets`).

## Method

Homology groups follow UniProt SIMILARITY comments (subfamily token after “superfamily” when present; otherwise parsed “family” name excluding “superfamily”), else Pfam, else singleton accessions (98 families). Uncertainty uses family-clustered bootstrap (5000 resamples, seed 20261016). Out-of-sample evaluation: `biotech.ml.grouped_split` at 70% train (112 proteins, 48 test, **7 test positives**). The split is **deterministic** (largest families to train). **Features are standardised using training rows only** before fitting. Models are L2 logistic classifiers with mandatory constant baseline; incremental claim uses `biotech.ml.compare` paired on test families. In-sample AUC uses the Mann–Whitney ROC form.

## Results

**Primary (out-of-sample):** Adding `log1p(largest cavity volume)` to the effort model changes test AUC by **+0.0035** (95% CI **[0.0000, 0.0187]**, n = 48); effort-only AUC **0.8815** vs volume+effort **0.8850**. The interval **includes zero**, so the pre-registered decision rule is **not met**. The prior pipeline that standardised on all 160 proteins before the split gave the same point delta (+0.003) in this homology grouping (`eval_grouped_legacy_full_sample_std`).

**Marginal vs conditional volume:** In-sample AUC of cavity volume alone is **0.582** (95% CI **[0.3833, 0.7742]**, n = 160), which **includes 0.5** and reflects mostly pocket detection (all 22 `volume=0` proteins are label-negative; detection-indicator AUC **0.5728**). Among **138** proteins with `volume_a3 > 0`, volume does **not** rank the label (AUC **0.5108**, 95% CI **[0.2791, 0.7277]**). The mean `log1p(volume)` contrast between binding-assay-positive and negative proteins (**+0.7964** [-0.0367, 1.6489]) mixes zero inflation with continuous size (family-level label permutation on the mean contrast p = 0.344).

**Effort and structure comparators:** Europe PMC effort in-sample AUC **0.8742** vs volume **0.5820** (paired delta **+0.2921** [0.0964, 0.4995]). Mean pLDDT AUC **0.8425** (paired delta vs volume **+0.2605** [0.0930, 0.4426]).

**Adjusted association:** Standardised coefficient of `log1p(volume)` with effort covariates **0.2277** (95% CI **[-0.2751, 0.7746]**, n = 160), interval includes zero.

**Volume-only vs constant** on the grouped split: test AUC delta **+0.1655** [-0.0435, 0.3611] (does not beat constant by a paired interval).

**22 proteins (13.75%)** had no detected pocket above gates in the returned pocket list (Wilson CI [9.26, 19.94]%).

With only **9 positives**, the pre-registration declares the analysis **underpowered** (<15); **status: inconclusive** even aside from the null incremental interval.

## Sensitivity & triangulation

| Variant | Result | Holds |
|--------|--------|-------|
| `min_psp` = 7 | AUC 0.602 [0.394, 0.812] | false |
| Lining pLDDT ≥ 90 | marginal AUC 0.778; detection AUC 0.692; volume given pocket 0.640 [0.384, 0.871]; **OOS vol-only − constant +0.294 [0.112, 0.448]**; OOS increment +0.021 [-0.006, 0.056] | false |
| *T. cruzi* only (n=114, 9 positives) | AUC 0.586 [0.388, 0.768] | false |
| Structural comparator: pLDDT vs volume (paired) | delta +0.260 [0.093, 0.443] | true |
| 30% random hold-out | AUC 0.644 [0.348, 0.875] | false |
| OOS incremental volume | delta +0.003 [-0.000, 0.019] | false |
| Europe PMC gene symbol (n=63 with symbol; 97 excluded) | gene-symbol AUC 0.928 [0.839, 0.988]; paired delta vs volume +0.343 [0.046, 0.789] | true |
| PMC winsorized at 95th pct (146 hits) | AUC 0.873 [0.792, 0.940] | true |
| PMC generic names median-imputed | AUC 0.909 [0.832, 0.967] | true |

Triangulation is **not** an independent database: it compares two scores from the same AlphaFold models. pLDDT outranks cavity volume; Europe PMC name effort remains stronger than volume. The pLDDT ≥ 90 **out-of-sample volume-only** contrast beats constant, but the **incremental** volume+effort test still includes zero. Gene-symbol Europe PMC metrics are exploratory and restricted to proteins with a symbol.

## Limitations

See `result.json` `limitations` for the full list. Headline constraints: Swiss-Prot slice of two kinetoplastid proteomes; nine *T. cruzi* binding-assay positives only; marginal volume AUC is a detection story; Europe PMC name queries are brittle; top-eight pocket truncation; deterministic singleton hold-out.

## Related work

- Jubb et al. (2015) [10.1016/j.pbiomolbio.2015.01.009](https://doi.org/10.1016/j.pbiomolbio.2015.01.009) — pocket flexibility and druggability framing; our null incremental volume signal is weaker than pocket-first narratives for this cohort.
- Hetényi & van der Spoel (2011) [10.1002/pro.618](https://doi.org/10.1002/pro.618) — LIGSITE-class pocket search methods; not evidence that volume predicts bioactivity without effort control.
- Kuhlman & Bradley (2019) [10.1038/s41580-019-0163-x](https://doi.org/10.1038/s41580-019-0163-x) — pre-AlphaFold2 structure-prediction review; pLDDT remains a stronger correlate than volume here.
- Johnson & Karanicolas (2013) [10.1371/journal.pcbi.1002951](https://doi.org/10.1371/journal.pcbi.1002951) — surface pockets at interaction sites; we do not claim druggability.
- Greener & Sternberg (2015) [10.1186/s12859-015-0771-1](https://doi.org/10.1186/s12859-015-0771-1) — allosteric pockets; single-structure scan only.

## What would change our mind

A paired out-of-sample AUC increment whose 95% CI excludes zero with ≥15 assay-filtered positives; or volume beating Europe PMC in a paired in-sample comparison on a cohort with events in both species; or replicated signal on an independent bioactivity source with the same effort controls.

## Next steps

Chain-matched PDB monomers for pocket comparison; test local volume near co-crystal ligands; expand positives with explicit whole-organism ChEMBL assays if phenotypic claims are needed.

## Revision notes

- **Train-only standardisation** for out-of-sample logistic models (METHODS §3b); primary paired OOS delta is now **+0.0035** [0.0000, 0.0187] (effort-only AUC 0.8815 vs volume+effort 0.8850); legacy full-cohort scaling stored for comparison.
- **`plddt_min` = 70** applied inside `struct.pockets` before top-pocket truncation (cache version 2); pocket volumes recomputed.
- **UniProt family keys** keep subfamily tokens after “superfamily”; reported **115/31,643** and **46/8,317** reviewed-vs-total denominators.
- **Gene-symbol Europe PMC** sensitivity restricted to n = 63 proteins with symbols (97 excluded); winsorized and generic-name PMC effort checks added.
- **Fig. 4** shows detection AUC, conditional volume AUC, and OOS paired deltas; pLDDT ≥ 90 **OOS vol-only − constant** (+0.294 [0.112, 0.448]) reported in sensitivity table.
- **ChEMBL provenance** documents n_with_target = 9 and n_empty_target = 151; family-level permutation on mean volume contrast; test AUC granularity 1/(7×41).

---

*Reproduce:* `.venv/bin/python briefs/pocket-volume-vs-effort/analysis.py --out briefs/pocket-volume-vs-effort` (last run `runtime_s` in `result.json`). All headline numbers are in `result.json`.
