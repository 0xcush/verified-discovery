# Do industry trials with a Latin American site post results less often?

**Status:** completed · **Confidence:** 0.52

## Question
Among interventional ClinicalTrials.gov registrations with primary completion from 2015-01-01 through 2023-10-17 and overall status completed, is the proportion with a results first-post date lower for trials that list at least one Latin American LocationCountry than for trials that list none, within lead-sponsor class INDUSTRY?

## Why it matters for Latin America
A posted result is what turns a registration into usable evidence for the next trial design or regulatory filing. Latin American sites often appear on multi-country industry protocols, so geography may not match reporting duty. Holding sponsor class to industry separates a site geography effect from academic versus commercial registration mix.

## Pre-registered hypothesis
Among industry-led interventional registrations with primary completion 2015-01-01 through 2023-10-17 and status completed, the proportion with a results first-post date is **lower** for trials listing at least one Latin American `LocationCountry` than for trials listing none (Newcombe 95% risk difference entirely below zero).

## Data
ClinicalTrials.gov API v2 (`bio.trials.Trials`): interventional, completed, primary completion in the stated window. Posted = `ResultsFirstPostDate` present. Latin American arm = OR over 26 `LocationCountry` names in `LATAM_COUNTRIES`; complement = same stratum minus that arm (non-negative asserted). Denominator is registrations, not patients.

## Method
Cell counts from `filter.advanced` queries. Wilson 95% intervals for arm-specific proportions; Newcombe hybrid score interval for the risk difference. **Confirmatory decision:** interval entirely below zero supports the pre-registered hypothesis; entirely above zero falsifies it. In sensitivity rows, `holds` means that stratum's Newcombe interval lies entirely below zero (under-posting), not that the pre-registered industry hypothesis is met.

## Results
- **Primary (confirmatory, industry):** Latin American-site posting 81.16% (Wilson [79.53, 82.69] 95%, n=2341) vs no-site 42.16% (Wilson [41.59, 42.73] 95%, n=28804). Risk difference 39.0 percentage points ([37.27, 40.64] 95%; n=31145). Pre-registered hypothesis not met; falsified. This is a **mixture contrast**, not a pure geographic site effect: most Latin American-site industry protocols list multiple countries (fig1).

- **Exploratory decomposition:** Posted 122/396 (30.81%) vs single-country no-LATAM-site 7574/21822 (34.71%); RD -3.9 pp, [-8.29, 0.86] 95% (unmatched mixture complement would be 42.16%).

## Sensitivity & triangulation

On the **pre-registered industry estimand**, the under-posting hypothesis is **falsified** (Newcombe interval entirely above zero). Pre-registered industry sensitivities (Phase 3 and 2015–2019 window) also exclude below-zero (`holds: false`). Exploratory matched single-country controls do **not** show under-posting (interval includes zero). **LeadSponsorClass Other** (−10.62 pp, `holds: true`) under-posts in the largest non-industry stratum. Tiny arms (Individual n=6, Federal n=10) are not estimative.

- LeadSponsorClass NIH: RD 28.37 pp, [21.49, 31.5] 95%, Latin American arm n=69 posted 68, complement n=1016 posted 713 `holds`: False.
- LeadSponsorClass Federal: RD 24.0 pp, [-6.54, 32.67] 95%, Latin American arm n=10 posted 9, complement n=1156 posted 763 `holds`: False.
- LeadSponsorClass Other government: RD 5.55 pp, [1.89, 11.15] 95%, Latin American arm n=155 posted 14, complement n=2587 posted 90 `holds`: False.
- LeadSponsorClass Individual: RD -39.33 pp, [-49.71, 0.85] 95%, Latin American arm n=6 posted 0, complement n=89 posted 35 `holds`: False.
- LeadSponsorClass Network: RD 36.26 pp, [24.57, 45.88] 95%, Latin American arm n=75 posted 54, complement n=624 posted 223 `holds`: False.
- LeadSponsorClass Ambiguous: Not estimable: n_lat=0, n_comp=1 (zero_denominator_arm). `holds`: False.
- LeadSponsorClass Other: RD -10.62 pp, [-11.62, -9.5] 95%, Latin American arm n=2744 posted 223, complement n=86562 posted 16224 `holds`: True.
- LeadSponsorClass Unknown: Not estimable: n_lat=0, n_comp=16 (zero_denominator_arm). `holds`: False.
- Industry Phase 3: RD 23.37 pp, [21.3, 25.27] 95%, n_lat=1339, n_comp=4535. AREA[Phase]PHASE3 includes dual-phase labels (e.g. PHASE2/PHASE3) in ClinicalTrials.gov. `holds`: False.
- Industry, primary completion 2015–2019: RD 37.04 pp, [34.79, 39.12] 95%, n_lat=1345, n_comp=16379 `holds`: False.
- Exploratory: single-country LATAM-site vs matched control: Posted 122/396 (30.81%) vs single-country no-LATAM-site 7574/21822 (34.71%); RD -3.9 pp, [-8.29, 0.86] 95% (unmatched mixture complement would be 42.16%). `holds`: False.
- Exploratory: multi-country LATAM-site vs matched control: Posted 1778/1945 (91.41%) (83.1% of LATAM-site arm) vs multi-country no-LATAM-site 4039/5987 (67.46%); RD 23.95 pp, [22.18, 25.62] 95% `holds`: False.
- Exploratory: Brazil-only single-country vs matched control: Posted 33/133 (24.81%) vs single-country no-LATAM-site; RD -9.9 pp, [-16.49, -1.89] 95% (country-specific; not multiplicity-adjusted). `holds`: True.
- Exploratory: US-listed among industry LATAM-site trials: 1670/2341 (71.3%) also list United States as a LocationCountry; posting is concentrated in multi-country/US-linked protocols rather than single-country Latin American-only registrations. `holds`: False.
- Triangulation (Chagas + Leishmaniasis, industry): Chagas+Leish industry (deduped NCTs) n_lat=5, n_comp=3: registry posting gap -13.33 pp; Europe PMC bare-NCT hit-rate gap 66.67 pp (n_lat=5, n_comp=3, positive control NCT02625974 verified). EXT_ID linkage returned 0 for all panel ids (non-indexing field). Panel vs primary sign agreement: False; literature vs primary: True. n=8 panel is not estimative for sign triangulation. `holds`: False.

## Limitations
- The pre-registered industry under-posting hypothesis is falsified on the any-LATAM-site mixture; matched single-country controls do not show under-posting (exploratory interval includes zero).
- Counts are registrations on ClinicalTrials.gov, not trials run solely in Latin America; multi-country protocols are 83.1% of the industry LATAM-site arm (1945/2341), and 71.3% of that arm also list a United States site (1670/2341).
- The 42.16% no-LATAM-site industry complement pools phase 1 and non-FDA-applicable registrations; published legal-compliance cohorts (DeVito et al. 2020) focus on applicable trials and report higher posting than this denominator.
- Results-first-post date is a registry field, not a verified publication or regulatory submission.
- National registries (ReBEC, RPCEC) are not included; locally sponsored trials may be missing.
- Triangulation covers only 48 Chagas/Leishmaniasis registrations in the window.
- Europe PMC bare-NCT search captures incidental registry mentions, not structured trial-result linkage.
- Protocol-size and country-specific decompositions are exploratory and not multiplicity-adjusted.
- Most sensitivity analyses (13 of 15) did not hold the below-zero under-posting rule; status remains completed because the pre-registered industry hypothesis was falsified, not supported.

## Related work
- Andrew Prayle et al. (2012). Compliance with mandatory reporting of clinical trial results on ClinicalTrials.gov: cross sectional study https://doi.org/10.1136/bmj.d7373. Cross-sectional mandatory-reporting compliance on ClinicalTrials.gov (low era-wide posting in 2012); benchmark context, not a Latin American LocationCountry contrast.
- Nicholas DeVito et al. (2020). Compliance with legal requirement to report clinical trial results on ClinicalTrials.gov: a cohort study https://doi.org/10.1016/s0140-6736(19)33220-9. Legal-requirement cohort: applicable trials posted at much higher rates than our pooled 42% no-LATAM-site industry complement, which mixes phase 1 and non-applicable registrations.
- Isaretta L. Riley et al. (2017). Factors associated with reporting results for pulmonary clinical trials in ClinicalTrials.gov https://doi.org/10.1177/1740774517740352. Pulmonary-trial predictors of results reporting (funding, phase, design); no geographic LocationCountry contrast.

## Revision notes
- Removed unmatched single-/multi-country contrasts from key_findings; matched complements only in exploratory sensitivities.
- Europe PMC triangulation uses bare NCT queries with a positive control; EXT_ID documented as non-indexing for registry ids.
- Fig1 shows mixture vs matched protocol-size rates; fig2 adds matched strata; related-work relevance tailored per paper; holds coding documented in brief.

## What would change our mind
A pre-registered matched design (single-country Latin American-site vs single-country no-site, or multi-country vs multi-country) with a below-zero interval on posting risk difference; or evidence that reporting duty tracks Latin American site geography rather than US/multi-country protocol footprint.

## Next steps
Decompose by phase and therapeutic area with adequate cell sizes; compare against national registry posting (ReBEC, RPCEC) where ClinicalTrials.gov is not the legal results repository.
