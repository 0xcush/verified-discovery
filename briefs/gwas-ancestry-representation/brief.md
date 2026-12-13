# Is Latin American ancestry still missing from GWAS?

**Status:** completed · **Confidence:** 0.59 · **Runtime:** 78.4 s

## Question

What share of GWAS Catalog studies report any Hispanic or Latin American ancestry sample, what share of total participants do those samples represent, and has either share changed across 2010–2025?

## Why it matters for Latin America

Polygenic scores and variant interpretation transfer poorly across ancestries. Discovery-cohort composition therefore bounds how well precision-medicine tools built from GWAS will work for admixed and Latin American populations. A reproducible, current estimate from the main public catalog is a prerequisite for arguing about cohort investment in the region.

## Pre-registered hypothesis

We pre-registered (`prereg.json`) that (H1) Hispanic/Latin American representation in published GWAS Catalog studies (2010–2025) is low relative to the admixed American (AMR) fraction in gnomAD v4 exomes, and (H2) the annual **accession-level** study-inclusion share did not rise detectably over 2010–2025 (Theil–Sen slope 95% year-block bootstrap CI includes 0). H2 is falsified only if that CI excludes 0.

## Data

- **GWAS Catalog API v2** (`GET /studies`, all pages, cached): 231,865 study records retrieved; **199,020** trait accessions with publication year 2010–2025 map to **7,199** PubMed-indexed publications (`discoverySampleAncestry` and `replicationSampleAncestry` fields).
- **gnomAD v4** (GraphQL, HFE exome population allele numbers): triangulation uses the **median** AMR allele-number share across **1,387** HFE exome variants with total AN ≥ 1,000,000 (range **2.931%** to **4.033%**); the pre-registered reference variant **6-26087372-C-A** yields **3.294%** AMR (AN 44,570 / 1,353,062).

Ancestry strings were parsed with a leading count (`^\d+ label`); labels were classified against a pre-registered keyword list (Hispanic/Latin American, admixed American, Latin American country names and demonyms). **0** ancestry strings failed the numeric-prefix parser; **19,120** entries had multiple labels under one count (included in participant denominators but not the conservative latam numerator).

## Method

**Pre-registered inclusion (metric A):** one row per **GWAS Catalog trait accession**; Wilson 95% CI on the binomial proportion.

**Primary participant share (metric B):** one trait accession per **PubMed ID** (largest participant denominator among accessions from that paper); single-label latam numerator; **paper-cluster bootstrap** (5,000 resamples, seed 20261017). Absolute counts: **8,669,407 / 827,837,698**.

**Summed trait-accession totals** (repeats sample-size fields across traits) are reported as a sensitivity: **181,309,393 / 12,671,444,011**.

**Trend (H2):** annual **accession-level** inclusion shares 2010–2025; Theil–Sen slope in percentage points per year with `biotech.stats.block_bootstrap_slope`. Paper-level annual trends are exploratory sensitivities.

## Results

- **Accession inclusion (pre-registered A):** **7.046%** of trait accessions report Hispanic/Latin American ancestry (95% CI **[6.934, 7.159]**, n = 199,020).
- **Primary participant share:** **1.047%** (95% paper-cluster bootstrap **[0.775, 1.366]**, n = 7,199 papers; de-duplicated as above).
- **Publication inclusion:** **10.696%** of papers report Hispanic/Latin American ancestry on at least one accession (95% CI **[10.003, 11.431]**, n = 7,199).
- **Trend (pre-registered H2):** accession-level Theil–Sen slope **+0.176** percentage points per year (95% CI **[-0.1266, 0.4720]**, n = 16 years) — interval **includes** zero, so H2 is **not falsified** on the pre-registered estimand (`decision.h2_trend_detectable_study_share`: false).

Exploratory paper-level inclusion rose through about 2015 and then flattened: paper-level slope **+0.5497** pp/yr (95% CI **[0.0067, 0.8368]**) over 2010–2025 excludes zero, but the same statistic **includes** zero when 2025 is dropped (**+0.5167** pp/yr, CI **[-0.1064, 0.8658]**) and is strongly positive only through 2020 (**+0.8658** pp/yr, CI **[0.4890, 1.7599]**).

Trait-accession deposition volume rose sharply after 2020 (e.g. **62,307** accessions with publication year 2025 vs **254** papers that year), so accession-heavy years reflect catalog ingest practice as well as field change.

## Sensitivity & triangulation

- **Summed trait-accession participant share:** **1.431%** bootstrap **[0.222, 3.280]** (sums **181,309,393 / 12,671,444,011**); dominated by PubMed **39024449** (VA Million Veteran Program; **80.2%** of the latam numerator when fields are summed across traits).
- **Leave-one-paper-out (exclude PMID 39024449):** **0.336%** bootstrap **[0.193, 0.618]** (`holds: true` — share drops below the primary estimate).
- **Multi-label-inclusive upper bound** (assign full count when any label is latam): **2.446%** (`holds: true` — exceeds conservative primary share).
- **Paper-level inclusion trend 2010–2025 (exploratory):** **+0.5497** pp/yr **[0.0067, 0.8368]** (`holds: true` — CI excludes zero).
- **Paper-level trend excluding 2025:** **+0.5167** pp/yr **[-0.1064, 0.8658]** (`holds: false`).
- **Paper-level trend 2010–2020:** **+0.8658** pp/yr **[0.4890, 1.7599]** (`holds: true`).
- **Large papers (>1,000 attributed participants):** paper inclusion **11.161%** Wilson **[10.403, 11.967]**; summed participant **1.431%** bootstrap **[0.220, 3.347]**; n_papers = 6,236 (`holds: true`).
- **Discovery vs replication (non-empty fields only):** replication accession inclusion **22.412%** **[21.860, 22.973]** exceeds discovery **5.633%** **[5.533, 5.735]**; **89.17%** of accessions have empty `replicationSampleAncestry` (`holds: true`).
- **gnomAD triangulation (primary participant share):** GWAS **1.047%** **[0.775, 1.366]** vs median gnomAD AMR **3.060%** (range **2.931%** to **4.033%**) — gnomAD lies above the GWAS upper bound, so the pre-registered directional rule **holds** (`holds: true`). Reference variant ratio **3.294%** gives the same conclusion (`holds: true`).
- **associationCount > 0:** accession inclusion **9.240%** Wilson **[9.029, 9.455]**; summed participant **1.840%** bootstrap **[1.748, 1.937]**; n = 71,070 (`holds: false` — interval does not bracket the primary de-duplicated share).

## Limitations

- Measures **published GWAS deposited in the Catalog**, not all genotyping in Latin America.
- Summing sample-size fields across **199,020** trait accessions repeats cohort sizes; PubMed **39024449** alone contributes **80.2%** of the summed latam numerator (see `data.participant_leverage`).
- Multi-ancestry strings with one count cannot split participants across labels; latam numerator uses single-label rows only (multi-label upper bound **2.446%**).
- gnomAD **AMR** is admixed-American reference sampling, not a national Latin American census; triangulation compares different estimands (Catalog attribution vs variant allele-number composition).

## Related work

- Morales et al. ([10.1186/s13059-018-1396-2](https://doi.org/10.1186/s13059-018-1396-2)) standardized ancestry reporting for the Catalog — our parser targets the same semi-structured strings and quantifies adherence to Hispanic/Latin American labels.
- Cerezo et al. ([10.1093/nar/gkae1070](https://doi.org/10.1093/nar/gkae1070)) describe Catalog diversity goals; this brief measures one axis (Hispanic/Latin American labels) on **199,020** accessions and extends their framing with participant attribution.
- Sollis et al. ([10.1093/nar/gkac1010](https://doi.org/10.1093/nar/gkac1010)) document deposition mechanics; our paper-level aggregation reflects how multiple trait rows per PMID enter the knowledgebase.
- Adhikari et al. ([10.1038/ncomms10815](https://doi.org/10.1038/ncomms10815)) show the field can recruit admixed Latin American cohorts; catalog-level shares remain modest on both inclusion and de-duplicated participant metrics.

## What would change our mind

- A Catalog-wide structured ancestry ontology (per-label counts on all multi-ancestry entries) would narrow the gap between **1.047%** and the **2.446%** multi-label upper bound.
- If independent surveys of ongoing biobanks (outside the Catalog) showed much higher Latin American enrollment, record bias would be the main explanation for our low participant shares.
- A pre-registered accession-level Theil–Sen slope whose bootstrap CI excluded zero over a stable deposition window would falsify H2; the current accession-level CI **[-0.1266, 0.4720]** does not.

## Next steps

Link Catalog accessions to Europe PMC geography where possible; repeat annually with frozen API snapshots; compare against country-specific biobank registries where metadata exist.

## Revision notes

- **H2** is now evaluated on the pre-registered **accession-level** annual inclusion series (slope **+0.176** pp/yr, CI includes zero); paper-level trends are labeled exploratory with 2010–2024 and 2010–2020 window checks.
- **Primary participant estimand** is **one accession per paper** (**1.047%**); summed trait totals (**1.431%**) moved to sensitivity with **leave-one-paper-out** for PMID **39024449** and a **2.446%** multi-label upper bound.
- **gnomAD triangulation** figure error bars fixed (asymmetric lower/upper per bar; gnomAD min–max shown); triangulation applied to the primary participant interval; reference-variant **3.294%** sensitivity added.
- Replaced the GTEx eQTL citation with Sollis et al. on Catalog deposition; confidence **0.59** after leverage and estimand changes.
