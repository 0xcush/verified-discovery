# Where is pathogen genome sequencing for Latin American diseases actually submitted from?

**Status:** completed · **Confidence:** 0.58 · **Runtime:** 53.4 s

## Question

For *Trypanosoma cruzi*, *Leishmania*, dengue virus and *Mycobacterium tuberculosis*, how many sequencing **runs have been submitted** to the public archive from each Latin American country, how has that changed over time, and how does it compare with disease burden?

## Why it matters for Latin America

Regional strain representation in open archives depends on who deposits data. Deposit geography is the only scalable proxy for participation in global reference datasets, yet it is often read as if it measured bench capacity. For Chagas, leishmaniasis, dengue and TB — all with high burden in parts of the region — misreading submission gaps as absence of science distorts surveillance planning and training investments.

## Pre-registered hypothesis

We pre-registered (`prereg.json`) that country-level **submitted** ENA `read_run` counts would **not** track burden tightly: for each pathogen, a country-bootstrap Spearman correlation between log1p(submissions) and log1p(burden) across the 26 countries should have a 95% upper bound below 0.9. A secondary hypothesis tested whether LATAM-wide annual submissions rose from 2010–2014 to 2020–2024 (Theil–Sen slope with year-block bootstrap on `first_public`, with `collection_date` as a pre-registered sensitivity).

## Data

- **ENA Portal API** (`read_run`, `country="…"` for 26 countries, `tax_tree` primary): taxids 5693 (*T. cruzi*), 5658 (*Leishmania*), 12637 (dengue virus), 1773 (*M. tuberculosis*). Retrieved 2026-10-17; 24,764 LATAM `read_run` records summed across pathogens in the primary pull.
- **WHO GHO**: incident TB cases (`TB_e_inc_num`, primary for MTB correlations), TB incidence per 100,000 (`MDG_0000000020`, triangulation), and reported leishmaniasis cases (`NTD_LEISHCNUM` + `NTD_LEISHVNUM`), anchor year 2019 with 2015–2024 fallback.
- **ClinicalTrials.gov**: interventional trial counts by country using structured `AREA[LocationCountry]` filters for Chagas/*T. cruzi* and dengue (no country-level Chagas/dengue burden series in GHO OData here).
- **NCBI SRA** (triangulation only): *T. cruzi* `txid5693[Organism]` with homonym-excluded country terms for Brazil, Argentina and Chile.

## Method

Per country and pathogen we counted **archive submissions** (not sequencing performed). For MTB, burden is **incident cases** so cumulative deposit counts are compared to a case denominator, not a per-capita rate alone. Spearman correlations use all countries with finite burden, keeping zeros as log1p(0). Uncertainty: country-bootstrap Spearman (4,000 draws, seed 20261017); LATAM total uncertainty resamples countries; annual trends use year-block bootstrap. Annual LATAM totals used an OR of all 26 `country=` clauses. Pre-registered sensitivities: `tax_eq` vs `tax_tree`, `collection_date` vs `first_public`, dropping the dominant `center_name` in the top-submitting country for the lead pathogen via an ENA filter whose count drops, and NCBI ordering for *T. cruzi*.

## Results

**Headline:** Submitted archive volume is dominated by tuberculosis. For **M. tuberculosis** (lead pathogen by LATAM total), the Spearman correlation between log1p(submitted `read_run`s) and log1p(WHO **incident TB cases**, 2019 anchor) across 26 countries is **0.5602** (95% country-bootstrap CI **[0.1813, 0.8123]**, n = 26). The same submission vector against **incidence per 100,000** gives ρ **0.1791** (CI **[-0.2371, 0.5488]**; stored as `correlations_mtb_incidence_rate`) — rate-based burden mis-ranks large-population depositors. The LATAM-wide **submitted** total is **21,246** `read_run`s (95% country-bootstrap sum **[3716.8, 46536.1]**); Peru accounts for **9,354** deposits in the country table.

For *T. cruzi*, Brazil has **316** submitted `read_run`s under `tax_tree` versus **232** under `tax_eq` (observed range **[232, 316]** in `key_findings`). LATAM totals (tax_tree): *T. cruzi* **935**, *Leishmania* **1,050**, dengue virus **1,533**, *M. tuberculosis* **21,246**. *Leishmania* `tax_eq` sums to **0** archive records (genus taxid 5658); only `tax_tree` captures deposits.

Burden tracking against the pre-registered 0.9 upper bound: weak for **4** of **4** pathogens under the revised all-country Spearman estimates (*T. cruzi* **0.3182**, n = 26; *Leishmania* **0.6443**, n = 18; dengue **0.5432**, n = 26; *M. tuberculosis* **0.5602**, n = 26 — CIs in `result.json`). For MTB, dengue and leishmaniasis the bootstrap interval also **excludes 0** (`decision.spearman_ci_excludes_zero`); trial-proxy pathogens are reported separately in `decision.weak_tracking_trial_proxy_pathogens`.

**Time:** Under `first_public`, LATAM window sums (2020–2024 minus 2010–2014) rose for all four taxa; *M. tuberculosis* delta is **+11,080** (17 → 11,097). Under **`collection_date`**, the same MTB window **falls** by **388** (3,751 → 3,363). No pathogen meets the stricter H2 rule requiring positive `collection_date` Theil–Sen slopes with year-block CIs excluding zero (`decision.h2_trend_pathogens` is empty; `h2_first_public_only` lists *T. cruzi*, *Leishmania* and *M. tuberculosis*).

## Sensitivity & triangulation

`tax_eq` versus `tax_tree` for MTB left Spearman ρ at **0.5602** (tax_eq ρ **0.5303**, Δρ **0.0299**); holds. Dominant submitter exclusion removed **University College London** from Peru via ENA (`center_name!="…"`): Peru **9,354 → 7,457**, LATAM total **21,246 → 19,349**; ρ unchanged at **0.5602** — holds for the 0.9 rule but does not remove association with case burden. NCBI SRA triangulation agrees Brazil exceeds Chile for *T. cruzi* (ENA **316** vs **10**; homonym-excluded SRA **383** vs **10**).

`collection_date` versus `first_public` window signs **did not hold** (**2** of **4** pathogens); MTB and *T. cruzi* flip sign, so release-date trends are not interchangeable with collection-year trends.

## Limitations

- Counts are **submitted records** with sample `country` metadata, not sequencing throughput or local capacity; zero deposits are not evidence of zero work.
- Chagas and dengue burden use trial-registration proxies; WHO country DALYs for those diseases are not exposed in the GHO OData pulls used here.
- Center metadata uses inconsistent `center_name` strings; exclusion uses count-validated labels, not semicolon-joined literals from a capped search slice.
- Burden year anchoring (2019) may not align with submission years.

## Related work

Calero-Cáceres & Balcázar (2024, DOI [10.1016/s2666-5247(24)00159-9](https://doi.org/10.1016/s2666-5247(24)00159-9)) review genomic surveillance policy in Latin America; this brief adds deposit-versus-burden counts for four endemic pathogens. Leite et al. (2022, DOI [10.1371/journal.pone.0252526](https://doi.org/10.1371/journal.pone.0252526)) describe a regional COVID genomics network — a contrast with endemic-pathogen deposit totals here. Other cited papers are background on WGS surveillance methods or global bacterial genotyping, not direct comparators for LATAM deposit geography (see per-paper `relevance` in `result.json`).

## What would change our mind

Country-level WHO morbidity series for Chagas and dengue showing tight positive coupling with deposits (CI excluding 0.5) would challenge the trial-proxy correlations. Institution-normalised rates that remove Peru’s foreign-center deposits and collapse MTB ρ toward zero would imply the case-based association is driven by a few exporters. Homonym-excluded NCBI counts inverting Brazil vs Chile would undermine ENA geography for *T. cruzi*.

## Next steps

Link every LATAM `read_run` to submitting centre and study accession, add IHME/PAHO burden where GHO is silent, and separate **sample country** from **sequencing centre country** when ENA fields allow.

## Revision notes

- **MTB burden join:** Headline Spearman now uses WHO `TB_e_inc_num` (incident cases); incidence per 100,000 retained in `correlations_mtb_incidence_rate`.
- **Trials geography:** Chagas and dengue denominators use `AREA[LocationCountry]` via `Trials.by_country`, not `query.locn`.
- **Spearman cohort:** All 26 countries with finite burden, zeros kept as log1p(0).
- **Dominant center:** ENA filter excluding modal `center_name` in Peru (University College London, n = 1,897) drops Peru total to 7,457; prior semicolon label matched zero records.
- **Time narrative:** Published MTB `collection_date` window delta **-388**; H2 trend claim restricted to pathogens passing `collection_date` slope CIs (none).
- **Uncertainty display:** Removed misleading Poisson intervals on census counts; NCBI bars are point counts; LATAM MTB total uses country-bootstrap sum.
- **Replication:** `analysis.py` still copies `prereg.json` into `--out` when missing (`replication.json` ok).
