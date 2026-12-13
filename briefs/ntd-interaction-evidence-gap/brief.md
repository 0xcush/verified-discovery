# How much of the protein-interaction evidence for neglected-disease pathogens is literature co-mention rather than experiment?

**Status:** inconclusive · **Confidence:** 0.45 · **Runtime:** ~4 s (cached STRING replay)

## Question

Across matched protein panels in *Trypanosoma cruzi*, *Leishmania infantum*, *Trypanosoma brucei* and *Homo sapiens*, what fraction of STRING interaction partners are supported by curated experimental or database evidence rather than text-mining, and how large is the gap versus human?

## Why it matters for Latin America

Chagas disease and leishmaniasis are endemic across much of Latin America; human African trypanosomiasis is included here as a kinetoplastid comparator in STRING, not as a regional burden claim. Network-based target prioritisation for kinetoplastid proteins often leans on STRING confidence scores, but for these organisms a large share of that score can reflect abstract co-mention rather than direct experimental assays. Quantifying how thin the curated layer is—and whether it lags behind a human reference—signals where public interaction databases are mirroring literature effort instead of bench evidence.

## Pre-registered hypothesis

We pre-registered (`prereg.json`) the expectation that the mean fraction of top STRING partners clearing a curated-only (escore+dscore) score of 0.4 would be higher in a seeded human Swiss-Prot panel than in the unweighted mean across the three kinetoplastid panels, with a 95% bootstrap interval (resampling proteins within species) that excludes zero. A literature-effort control predicted that this gap would shrink after matching proteins on length and Europe PMC mention deciles.

## Data

- **UniProtKB (Swiss-Prot):** Reviewed entries for taxonomy IDs 9606, 5693, 5671 and 5691 with sequence length ≥100 aa; up to 50 proteins per species sampled with seed 20261017 (all eligible *L. infantum* entries when fewer than 50). Human reviewed search returned **20,432** entries (not truncated at `max_records=25,000`). Sampled versus mapped counts by UniProt `taxonId` are in `result.json` (`uniprot_taxon_tabulation`; e.g. T. cruzi sampled **27** strain **353153** and **23** parent **5693**, all **25** mapped proteins are **353153**).
- **STRING v12 REST:** Up to **200** interaction partners per protein with **`required_score=0`** (no combined-score floor), ranked by STRING combined score; species parameter per taxon (T. cruzi → strain taxon **353153**, T. brucei → **185431**). Curated support recomputed with `combine_channels` on escore+dscore only. Minimum observed combined score **0.15**; **18** of **89** truncated lists have the 200th partner at combined score ≥ **0.4**.
- **Europe PMC:** `hitCount` for each quoted UniProt accession (literature-mention covariate and matching bins).

After STRING identifier mapping, **125 proteins** entered the partner analysis (**20,611** partner edges). Mapping dropped 68 of 193 sampled accessions; **89** proteins returned exactly 200 partners (list truncated at the cap).

## Method

For each panel protein we took STRING’s top 200 partners (combined score ranking, `required_score=0`), recombined escore and dscore into a curated confidence, and recorded the fraction of partners with curated score ≥ 0.4. The primary estimand is **Δ = mean(human) − mean(NTD)**, where the NTD mean is the unweighted average of species means for *T. cruzi*, *L. infantum* and *T. brucei*. Uncertainty: percentile bootstrap with 2,000 resamples (seed 20261017), resampling proteins independently within each species panel. We also report **medians** per species and **edge-pooled** curated fractions; among partners failing the curated cut, we tabulate which STRING channel is largest (human **75.62%**, *T. brucei* **27.03%** of non-curated partner edges are `tscore`-dominant; `run_meta.tscore_dominant_non_curated_pct_rounded`). Pre-registered sensitivities varied the curated threshold, channel set, partner window, panel size, and length/mention matching (joint **quintile** bins, bootstrap only when each species present in a bin has ≥2 proteins); triangulation used tie-corrected Spearman ρ between Europe PMC hits and the fraction of partners high on text-mining (`tscore` ≥ 0.4).

## Results

**Primary test (not met):** Δ = **−5.52** percentage points (95% CI **−15.52** to **4.15**; n = **125** proteins). Human mean curated partner fraction **22.53%** (95% CI **16.24–28.97**; n = **47**; median **16.0%**) versus NTD average **28.05%** (species means: *T. cruzi* **27.86%**, median **23.0%**, CI **16.88–40.56**, n = **25**; *L. infantum* **28.21%**, median **10.8%**, CI **16.01–40.91**, n = **32**; *T. brucei* **28.07%**, median **11.0%**, CI **14.80–42.67**, n = **21**). The contrast of medians (human **16.0%** minus the unweighted mean of species medians **14.94%**) is **+1.06** percentage points—opposite in sign to the mean contrast. Edge-pooled curated fractions were **23.33%** (human), **32.61%** (*T. cruzi*), **36.71%** (*L. infantum*) and **31.45%** (*T. brucei*). The pre-registered 95% interval includes zero, so we do **not** claim a positive human–NTD gap in curated partner support on these panels.

The task’s illustrative cruzipain versus TP53 contrast is **not** representative of this Swiss-Prot panel design.

Figures: `figures/curated_fraction_by_species.png`, `figures/curated_fraction_distribution.png`, `figures/epmc_vs_tscore.png`.

## Sensitivity & triangulation

| Analysis | Holds? | Summary |
|----------|--------|---------|
| Curated threshold 0.3 | false | Δ 95% CI includes 0 |
| Curated threshold 0.5 | false | Δ = **−0.1169** (fraction), 95% CI **−0.2017** to **−0.0357** — excludes 0 on the **negative** side; `holds=false` because the pre-registered rule requires a **positive** interval, not because the CI spans zero |
| escore-only channels | false | Δ = **−0.0376** (fraction), CI includes 0; human **13.57%**, *T. cruzi* **17.85%**, *L. infantum* **23.26%**, *T. brucei* **10.90%** |
| New World (human vs mean *T. cruzi* + *L. infantum*) | false | Δ 95% CI includes 0 |
| Partner limit 100 | true | Primary inconclusive decision unchanged |
| Panel n=30 (human & *T. brucei*) | true | Primary inconclusive decision unchanged |
| Length + Europe PMC quintile matching | false | Point Δ_matched = **−0.2943** (fraction); **no** bootstrap CI (`estimable=False`, **2** of **7** bins with ≥2 proteins per species); **67** proteins in joint bins — not an effort-controlled effect estimate |
| Europe PMC vs tscore fraction | false | Tie-corrected ρ = **0.35** (human), **0.35** (*T. cruzi*), **−0.08** (*L. infantum*), **0.39** (*T. brucei*); primary gap not established |

**Six of eight** sensitivity analyses did **not** support the pre-registered directional claims; the two that “hold” only indicate robustness of the **inconclusive** primary decision under narrower partner windows or smaller human/*T. brucei* panels.

Mention overlap remains thin: human Europe PMC median **6** hits (**4** of **47** proteins at zero) versus **0** for each kinetoplastid panel (**18**/**25**, **22**/**32**, **15**/**21** zeros).

## Limitations

- Swiss-Prot panels oversample proteins already deemed important; human draws from **19,675** eligible reviewed entries while *L. infantum* uses almost the full reviewed proteome (**43** eligible).
- STRING mapping failed for **68** accessions; mapped parasite proteins are reference-strain subsets (retention **50%** *T. cruzi*, **74%** *L. infantum*, **42%** *T. brucei* vs **94%** human).
- `required_score=0` still returns edges only above STRING’s residual combined-score floor (**0.15**); **18** truncated protein lists may omit additional curated neighbours beyond rank 200.
- High escore on conserved parasite neighbourhoods (often with zero accession-level Europe PMC hits) can pull **means** above **medians**; escore+dscore ≥ 0.4 is not synonymous with in-species experiment.
- Europe PMC accession queries miss gene-name citations, weakening mention matching.
- STRING edges are associations, not validated physical interactions. We did not merge STRING channels with the independent *T. brucei* complex map (Gazestani et al. 2016; DOI [10.1371/journal.pntd.0004533](https://doi.org/10.1371/journal.pntd.0004533)).

## Related work

- **STRING channels** ([10.1093/nar/gky1131](https://doi.org/10.1093/nar/gky1131)): defines the escore/dscore/tscore decomposition our curated cut applies.
- ***T. brucei* complex map** ([10.1371/journal.pntd.0004533](https://doi.org/10.1371/journal.pntd.0004533)): experimental PPI layer not integrated here; a future confirmatory analysis could compare escore neighbourhoods to that resource.
- **Leishmania structural PPI network** ([10.1186/s12859-018-2105-6](https://doi.org/10.1186/s12859-018-2105-6)): targeted network on structural evidence—extends, rather than contradicts, our panel-level null on mean curated fractions.
- **Regional *L. braziliensis* PPI** ([10.1590/0074-02760180506](https://doi.org/10.1590/0074-02760180506)): agrees that parasite PPIs can be assembled; does not test species-mean STRING channel gaps.
- **TDR Targets** ([10.1093/nar/gkr1053](https://doi.org/10.1093/nar/gkr1053)): chemogenomics prioritisation context, orthogonal to STRING channel mixing.

## What would change our mind

- A pre-registered panel drawn from **whole proteomes** (not only Swiss-Prot) or from ChEMBL drug targets could shift absolute fractions and the primary Δ.
- Independent PPI evidence (e.g. curated IMEx or the *T. brucei* complex map) triangulated against STRING channels per protein.
- A confirmatory run should keep `required_score=0`, report truncation counts, pre-specify reference-strain mapping, and require ≥2 proteins per species in each effort-matching bin before reporting a matched CI.

## Next steps

Report per protein the joint distribution of combined score versus curated score. For target programmes, treat STRING **combined** scores as channel-mixed: on this panel we did **not** resolve a human–NTD deficit in escore+dscore ≥ 0.4 among top-200 partners; check curated channels on the protein of interest rather than assuming a species-level gap.

## Revision notes

Second revision after peer review (full re-run):

1. **Robust summaries:** Added per-species **medians**, edge-pooled fractions, and **median contrast** (+1.06 pp); decomposed non-curated partners by dominant STRING channel.
2. **Effort matching:** Switched joint bins to **quintiles**; require ≥2 proteins per species per bin for bootstrap; export **per-bin counts**; omit matched CI when `estimable=False` (was a degenerate ~8 pp interval on singleton bins).
3. **Provenance fixes:** Parse UniProt `organism.taxonId`; tabulate sampled vs mapped taxa; compute human Europe PMC **median 6** from analyzed proteins (replacing incorrect **9**); document **18**/**89** truncation cases with marginal combined score ≥ 0.4 and minimum combined **0.15**.
4. **Prose corrections:** Threshold **0.5** sensitivity CI **excludes 0 negatively**; matched analysis no longer quoted as a −22 pp effort effect; related-work relevance strings differentiated; runtime synced to `result.json`.
