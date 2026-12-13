# Latin America holds 3.99% of interventional trial registrations against 8.15% of world population — early-phase gaps persist when site share is counted

**Slug:** `latam-trial-share` · status **completed** · confidence **0.68**

## Question

Among interventional trials registered on ClinicalTrials.gov with a start date in 2015–2025, what fraction list at least one site in a Latin American or Caribbean country, broken down by phase and lead-sponsor class, and how does that fraction compare with the region's share of world population?

## Why it matters for Latin America

Where a trial opens sites decides whose biology a drug is tested in, which clinicians acquire trial experience, and which patients get access to a therapy years before approval. A single regional percentage is easy to quote and easy to misread: multi-country registrations can list the region on long country rosters while contributing few sites or participants, and an aggregate inclusion rate can hide whether the gap is in early-phase science or in late-phase recruitment. The per-phase and per-sponsor decomposition, together with a site-share estimand added after review, is what separates “listed on the protocol” from “carrying a meaningful share of sites.”

## Pre-registered hypothesis

Written before any analysis code (`prereg.json`, SHA-256 stamped in `result.json.capsule`):

- **H1 (primary):** the Latin American share of interventional registrations started 2015–2025 is **below** the region's share of world population (World Bank 2022). Decision rule: point estimate below the benchmark and the 95% Wilson interval excluding it.
- **H2:** the share is **higher in Phase 3 than in Phase 1**. Decision rule: Newcombe 95% interval for the difference excludes 0 and is positive.
- **H3:** the share **differs** between industry-led and non-industry-led registrations. Decision rule: Newcombe interval excludes 0.

All three pre-registered decision rules were met on the **trial-inclusion** estimand (distinct NCT IDs with at least one listed regional country, over registrations in the window).

**Post-registration exploratory work** (not in `prereg.json`, labelled exploratory in `result.json`): registry-wide **site share** and **country-slot share**; k-country list-length bins; an independent-slot list-length null; Puerto Rico-only exclusion; single-country phase contrasts; and a check of whether industry Phase 3 **site share** reaches three times the population benchmark. The Theil–Sen trend over start years is also exploratory. `prereg.json` asked for `OverallStatus` among retrieved fields; `analysis.py` pulls only `NCTId`, `Phase`, `LocationCountry`, `LeadSponsorClass`, and `StartDate`, so status was not used.

## Data

- **ClinicalTrials.gov API v2** (`https://clinicaltrials.gov/api/v2`, accessed 2026-10-16). Base filter `AREA[StudyType]INTERVENTIONAL AND AREA[StartDate]RANGE[2015-01-01,2025-12-31]`: **278,412** registrations, the denominator for everything below. The numerator came from the same filter plus `AREA[LocationCountry](…26 country names…)` with exact re-match on returned country strings: **11,097** distinct NCT IDs (**0** dropped as loose matches).
- **20,664** registrations (**7.42%**) list **no** country on any site row; they sit only in denominators. Among the **257,748** with at least one listed country, regional inclusion is **4.31%** (95% Wilson 4.23–4.38), still below the population benchmark.
- **World Bank Indicators API** `SP.POP.TOTL` for 2022: **651,231,350** people in the 26 `bio.regions` countries against **7,988,550,201** worldwide (**8.152%**). Zero mapping failures.
- **Europe PMC** REST: **127,630** publications typed `Clinical Trial` with first publication date 2015–2025 (triangulation estimand below).
- **OpenAlex**: 5 of 5 related-work DOIs verified.

Puerto Rico is in the 26-country list (`bio.regions`) and contributes **1,323** registrations; **812** list Puerto Rico and no other regional country.

## Method

**Trial inclusion (pre-registered):** proportion of distinct NCT IDs with at least one listed site in the 26-country set, over all interventional registrations with a start date in the window.

**Site share and country slots (exploratory):** each location row counts once toward site share; each distinct listed country counts once toward country-slot share. These can fall below the inclusion rate when trials list the region on multi-site, multi-country protocols.

Uncertainty: 95% Wilson intervals for shares, Newcombe (1998) method-10 for differences, and a **year-cluster bootstrap** (11 start-years, 2,000 draws, seed 20261016) for headline metrics and site shares. H1 was required to hold under both Wilson and year-cluster intervals.

Phase strata overlap (`PHASE1|PHASE2` counts in both). The independent-slot null assigns each distinct listed country regional status with probability 8.152%, independently — a list-length baseline, not a structural site-choice model.

## Results

**Headline (H1).** **11,097** of **278,412** registrations (**3.99%**; 95% Wilson **3.91–4.06**; 95% year-cluster **3.68–4.33**) list at least one regional site, against **8.15%** of world population. The region holds **0.489×** its population share (**17.04** registrations per million inhabitants vs **34.85** worldwide). Exploratory site share is **3.75%** of **1,610,050** listed sites (95% year-cluster **3.40–4.09**), also below **8.15%**.

**Phase (H2) — two estimands.** Trial-inclusion rates by phase (Figure 1, circles): Early Phase 1 **1.19%**, Phase 1 **2.02%** (95% CI **1.88–2.17**, n = **34,782**), Phase 2 **4.89%**, Phase 3 **15.05%** (95% CI **14.58–15.53**, n = **21,916**), Phase 4 **3.86%**, Not applicable **2.87%**. Phase 3 minus Phase 1 inclusion is **+13.03** percentage points (95% Newcombe **12.54–13.53**), a **7.45×** ratio: **H2 supported** on the pre-registered rule.

That **+13.03** pp gap is **not** mostly a site-share phenomenon. **Site shares** (Figure 1, squares) sit **below 8.15% in every phase stratum** — Phase 3 site share **5.27%** (95% year-cluster **4.60–5.91**, n = **772,211** sites). The exploratory list-length null attributes **+9.74** pp of the inclusion gap to longer country lists; the residual **+3.29** pp (95% year-cluster **+2.64–3.96**) remains. Among registrations listing exactly one country, Phase 3 inclusion **4.21%** (n = **14,264**) vs Phase 1 **1.19%** (n = **28,983**), difference **+3.01** pp (95% year-cluster **+2.50–3.62**). Non-industry Phase 3 inclusion is **5.50%** (95% year-cluster **4.55–6.55**, n = **11,537**), below the benchmark.

**Sponsor class (H3).** Industry-led registrations: **8.08%** regional (n = **58,527**); all non-industry classes pooled: **2.90%** (n = **219,885**); difference **+5.18** pp (95% Newcombe **4.95–5.42**); fold ratio **2.79** (95% year-cluster **2.32–3.32**): **H3 supported**. Industry inclusion **8.08%** is **compatible with** the **8.15%** population benchmark (Wilson interval spans the benchmark). The non-industry pool is dominated by class **OTHER** (**207,706** of **219,885** registrations in `tables.global_counts_2015_2025.sponsor`); NIH **7.92%**, Network **8.10%**, and FED **0.62%** are separate rows in `tables.share_by_sponsor_pct`, not a uniform “academic” stratum.

**Industry Phase 3 inclusion vs site share.** Among industry Phase 3 registrations, **25.67%** (2,664 of 10,379) list the region — an **inclusion** rate that is **3.15×** the population share arithmetically, but **not** three times the region's share of **sites** in that stratum: site share **6.19%** (95% year-cluster **5.52–6.84**, n = **619,463** sites) vs **24.46%** (3 × 8.15%); exploratory sensitivity **`holds: false`**. The independent-slot null predicts **31.84%** inclusion; observed minus null is **−6.17** pp (95% year-cluster **−7.61–−4.76**). Conditional on listing the region, those 2,664 trials list a median of **17** countries; only **152** are single-country.

**Within the region.** Brazil **5,780** registrations; Mexico **2,877**; Argentina **2,292**; Chile **1,499**; Puerto Rico **1,323**; Colombia **1,096**. The top six names appear in **94.14%** of the 11,097 regional registrations. Per-capita rates (Figure 3): Puerto Rico **410.9** per million, Chile **76.7**, Argentina **50.5** vs world **34.9**; Venezuela **1.2** and Nicaragua **1.5** are far lower. Country bars sum to **16,305** country mentions, not a partition of distinct registrations.

**Trend (exploratory).** Yearly inclusion falls from **4.73%** (2015) to **3.33%** (2025); Theil–Sen **−0.163** pp/year (95% CI **−0.219–−0.112**), Kendall τ = **−0.745**, p = **0.00076** (Figure 4). 2025 is incomplete.

## Sensitivity & triangulation

**Pre-registered checks (all `holds: true`):**

| Check | Result |
|---|---|
| Window 2020–2025 only | **3.66%** (95% CI **3.57–3.75**), n = **171,132** |
| Phased only (drop “Not applicable”) | **5.68%** (95% CI **5.55–5.82**), n = **110,024** |
| Drop Brazil-only / Brazil+Mexico-only regional listings | **3.99%** → **2.49%** → **1.93%** |
| Year-cluster bootstrap | **3.68–4.33%**, still excludes **8.15%** |
| Industry vs non-industry (H3) | **8.08%** vs **2.90%**, **+5.18** pp |
| Europe PMC direction check | Affiliation-string share **4.98%** (95% CI **4.87–5.10**); ratio **1.25×** registry inclusion **3.99%**; same direction, within factor of two |

**Exploratory checks:** Puerto Rico-only exclusion (**3.69%**); site-share and list-length null results as above; industry Phase 3 site share vs 3× population **`holds: false`**; null-adjusted phase gap **`holds: true`**.

Europe PMC measures the share of clinical-trial **publications** whose **affiliation** field matches a regional country string (including false positives such as “New Mexico”). It is **not** a second estimate of registry site inclusion. The pre-registered rule is direction and within-factor-of-two agreement with **3.99%**, not a joint “4–5% of the world total” claim.

## Limitations

1. **Registrations are not a census of conducted trials.** ClinicalTrials.gov misses trials registered only in ReBEC (Brazil), RPCEC (Cuba), REPEC (Peru), or other national registries; registries elsewhere miss non-regional trials. Those gaps push the share in **opposite directions**, so the **sign of net coverage bias is unidentified**. The **3.99% inclusion rate is not a lower bound** on regional trial activity.
2. **Listing a site is not enrolment.** Site share counts location rows; participant geography is unavailable.
3. **Population share is a crude benchmark** — burden, capacity, and regulation shift legitimate siting; below-benchmark on this registry is under-listing relative to people, not proof of inequity.
4. **List-length null** is a baseline for inclusion rates, not a generative model; k-country bins were set after review.
5. **Phase overlap** and the large “Not applicable” stratum (~60% of interventional registrations) mix non-drug interventional studies.
6. **Wilson/Newcombe intervals** treat registrations as independent; year-cluster intervals resample only 11 years and not sponsors.
7. **String-based country matching**; Puerto Rico counted as regional; French Guiana and much of the non-Hispanic Caribbean are outside the list.
8. **Europe PMC** affiliation matching is loose by design for the direction check only.

## Related work

- Hoekman et al. (2012), [10.1371/journal.pone.0045984](https://doi.org/10.1371/journal.pone.0045984) — among trials matched to publications, **authorship coverage** of enrolment countries (e.g. **39.9%** industry vs **90.4%** government); not a Phase 1 vs Phase 3 **inclusion** gradient on ClinicalTrials.gov.
- Paredes et al. (2026), [10.1200/go-25-00411](https://doi.org/10.1200/go-25-00411) — **8.8%** of sites in **172** oncology Phase III trials that already list the region; site share inside a pre-selected oncology set, not a registry-wide phase contrast.
- Nardo, Xavier & Franke (2024), [10.36401/jipo-23-42](https://doi.org/10.36401/jipo-23-42) — commentary on scarce early-phase capacity; our Phase 1 inclusion rate (**2.02%**) is computed here from ClinicalTrials.gov.
- Panda & Jalali (2018), [10.1001/jamaoncol.2017.5856](https://doi.org/10.1001/jamaoncol.2017.5856) — HIC–LMIC **investigator cooperation** in cancer trials; does not report the industry vs non-industry **inclusion** split in this brief.
- Payedimarri et al. (2025), [10.1186/s12992-025-01167-8](https://doi.org/10.1186/s12992-025-01167-8) — **authorship** patterns in industry oncology trials with middle-income country involvement; not a site-inclusion rate.

## What would change our mind

- **WHO ICTRP or national-registry merges** that lift the regional share above ~8% would reframe the headline as registration artefact; we expect the largest effect in non-industry, non-phased strata.
- **Enrolment-weighted geography** showing regional sites contributing far fewer participants than their list presence would down-weight high inclusion on multi-country Phase 3 protocols.
- **Burden-weighted denominators** near ~4% would narrow the equity gap against population share.
- **Rising Phase 1 inclusion after 2022** in a later window would weaken a “recruitment site, not research partner” reading.

## Next steps

1. ReBEC / ICTRP export to bound unsigned registry bias.
2. Enrolment-weighted analysis from results postings where available.
3. Condition-level shares vs WHO GHO burden for regional NTDs.
4. Sponsor-country of lead for Phase 3 trials that list the region.

## Revision notes

- Aligned **confidence (0.68)**, limitations (no lower bound; **REPEC** spelling; unidentified net registry bias), and Results with `result.json` after peer review — especially **inclusion vs site share**, list-length null (**+9.74** / **+3.29** pp), industry Phase 3 site share (**6.19%**, sensitivity **`holds: false`**), and sponsor fold **2.79** (not “three times”).
- Disclosed **post-registration exploratory** estimands; noted **`OverallStatus`** not retrieved; added **7.42%** no-country denominator share.
- Updated **related work** to match `related_work.relevance` estimands; toned Europe PMC to the pre-registered direction check.
- Figure tweaks: Figure 1 dual-estimand legend and x-axis label; Figure 2 industry annotation offset from the population reference line.
- `result.json.question` now states **start date** filter; `tables.geography_missing` stores no-country counts.

---

*Reproduce:* `.venv/bin/python briefs/latam-trial-share/analysis.py --out briefs/latam-trial-share` from the repo root. API responses are cached under `data/cache/`; bootstrap seed **20261016**.
