# Do visceral-leishmaniasis trial sites reach the countries that report the cases?

**Status:** inconclusive · **Confidence:** 0.58

## Question

Across the 26 Latin American and Caribbean countries, does the share of WHO-reported visceral leishmaniasis (VL) cases in countries with no deduplicated interventional ClinicalTrials.gov NCT (start 2015–2025) exceed the share of population in those same countries?

## Why it matters for Latin America

VL burden in the region is concentrated in Brazil and a handful of neighbours, while interventional trials are often run where sponsors already have site networks. If case-weighted burden sits in countries with no registered site, trial evidence may not match where patients are treated.

## Pre-registered hypothesis

The case share in no-trial countries exceeds the population share (positive Δ). **Decision rule:** 95% country-bootstrap interval for Δ excludes 0 (5000 draws, seed 20261017). **Result:** not met — the pre-registered Δ contrast is **non-identified** because every included country lacks a registered site (case and population shares in no-trial countries are both 100%); status is **inconclusive** for this confirmatory test.

## Data

- **ClinicalTrials.gov API v2:** interventional studies with `StartDate` 2015-01-01 to 2025-10-17 and `query.cond` in {Visceral Leishmaniasis, Leishmaniasis, Visceral}; **11** deduplicated NCT IDs (4 patient VL treatment, 5 healthy-volunteer/bioequivalence, 1 vector-control, 1 other).
- **WHO GHO:** reported VL cases (`NTD_LEISHVNUM`, anchor year **2019** with null anchor values falling through to the latest non-missing year in 2015–2024) and population (`ORALHEALTH_DENOMINATOR_TTLPOP`, thousands, mode year **2020** for included countries) by ISO3.
- **Europe PMC:** MEDLINE hits for `"visceral leishmaniasis"` with per-country `AFF` field; **4915** is the **sum of 26 overlapping country queries** (Brazil English AFF **3631**; Portuguese `Brasil` token **848**; **13** `New Mexico` homonym hits).

Thirteen of 26 countries had both case and population observations. Thirteen countries lacked VL case rows in GHO (including Puerto Rico, which also lacks population); none of those exclusions removed a country that had a numeric case count.

## Method

Countries enter the analysis only with finite WHO case and population values. A country is marked as hosting a trial if any deduplicated NCT lists that country name in structured location fields matching `LATAM_COUNTRIES`. The pre-registered estimand is Δ = (cases in no-trial countries / all included cases) − (population in no-trial countries / all included population), in percentage points, with country-cluster bootstrap uncertainty. When trial exposure is zero everywhere, Δ is tautological and the bootstrap has no variance; the informative outputs are the registry census and the share of cases in no-trial countries (100% here).

## Results

- **0** of **11** deduplicated VL interventional NCTs list a Latin American site (patient subset: **0** of **4** with a LATAM site). Sites are India, Bangladesh, eastern Africa, China, the United States, France and the United Kingdom only.
- **Brazil** carries **97.529%** of included cases (**2526** of **2590**, anchor year **2019**).
- **100%** of included cases (**2590** of **2590**) sit in countries with zero registered VL trial sites in this window; the pre-registered Δ vs population share is not estimable (`primary_estimand.saturated` = true).

![Reported VL cases by country](figures/cases_by_country.png)

![Europe PMC literature hits by country](figures/pubs_vs_trials.png)

Romero & Boelaert (2010) documented scarce drug-trial evidence for VL therapy in the Americas through November 2008; the **2015–2025** ClinicalTrials.gov census adds that **0** in-window visceral-leishmaniasis interventional registrations list a Latin American location (several Brazilian treatment trials started before 2015, e.g. NCT01310738 in 2011).

## Sensitivity & triangulation

| Analysis | Result | Holds |
|----------|--------|-------|
| Cutaneous leishmaniasis analogue | Δ = −18.0175 pp (n = 18; bootstrap −42.5419 to 6.1693, **includes 0**) | false |
| Sum NTD_LEISHVNUM 2015–2024 | not estimable for Δ (no LATAM sites); Brazil **95.4640%** of **25419** summed cases | false |
| Leave-Brazil-out | not estimable for sign test (both Δ = 0.0 pp); sign unchanged | true |
| Industry lead sponsor only | not estimable | false |
| Fractional multi-country NCT split | not estimable | false |
| Europe PMC vs NCT Spearman | not estimable (ρ undefined) | false |

The cutaneous analogue shows a non-degenerate country bootstrap when trial sites exist, but its 95% interval includes zero, so the placement gap sign is unresolved. VL-only rows are not estimable for Δ because exposure does not vary.

## Limitations

- Registry counts miss trials registered only on ReBEC/RPCEC or started before 2015 (e.g. major Brazilian LVBrasil work).
- WHO case reporting is missing for 13 countries; those are dropped, not imputed.
- GHO `WHS9_86` population was empty; oral-health denominator population (thousands) was used instead.
- Affiliation-string literature counts bias toward English-language bibliographies and overlap across queries.
- Single-year case snapshot (2019) vs 2020 population; Brazil’s WHO count was **4098** in 2017 and **1245** in 2024; summing 2015–2024 yields **24266** of **25419** cases in Brazil (**95.464%**).

## Related work

- Lindoso et al., *PLOS Neglected Tropical Diseases* (2014), [10.1371/journal.pntd.0003136](https://doi.org/10.1371/journal.pntd.0003136) — HIV–VL coinfection in Latin America (clinical burden, not registry geography).
- Sierra Romero & Boelaert, *PLOS Neglected Tropical Diseases* (2010), [10.1371/journal.pntd.0000584](https://doi.org/10.1371/journal.pntd.0000584) — systematic review through 2008 on thin VL trial evidence in the Americas.
- Dantas-Torres & Brandão-Filho, *Revista do Instituto de Medicina Tropical de São Paulo* (2006), [10.1590/s0036-46652006000300007](https://doi.org/10.1590/s0036-46652006000300007) — Brazilian VL epidemiology explaining burden concentration.
- Ready, *Clinical Epidemiology* (2014), [10.2147/clep.s44267](https://doi.org/10.2147/clep.s44267) — global VL epidemiology background.
- Lainson & Rangel, *Memórias do Instituto Oswaldo Cruz* (2005), [10.1590/s0074-02762005000800001](https://doi.org/10.1590/s0074-02762005000800001) — sandfly eco-epidemiology, not trial placement.

## What would change our mind

A non-zero count of VL interventional NCTs with structured Latin American `LocationCountry` entries in the same window, or trials located via ReBEC/RPCEC that ClinicalTrials.gov omits, would re-open the Δ contrast.

## Next steps

Link ClinicalTrials.gov pulls to ReBEC/RPCEC via ICTRP exports, extend the start-date window with explicit pre-registration, and repeat the estimand on site counts rather than trial presence alone.

## Revision notes

- Replaced key finding 3 numeric Δ with **100%** case share in no-trial countries; stored saturated estimand metadata in `primary_estimand`.
- Fixed WHO anchor-year rule to skip null `NumericValue` at 2019 (Belize enters cutaneous analogue, n = 18).
- Added `brazil_cases_2017`, `brazil_cases_2024`, and `brazil_share_multi_year_burden_pct` to `result.json`; cutaneous Δ and bootstrap bounds in `cutaneous_analogue`.
- Leave-Brazil-out **holds: true** when sign is unchanged under vacuous exposure; cutaneous and VL-only rows labelled not estimable where appropriate.
- Figures: symlog + non-Brazil panel for cases; Mexico homonym annotation on literature chart; corrected Dantas-Torres journal name; narrowed Romero & Boelaert to pre-2009 evidence.
