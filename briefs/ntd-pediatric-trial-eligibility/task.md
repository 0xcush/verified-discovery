# Are drug trials for Chagas, leishmaniasis and dengue less open to children than malaria drug trials?

**Slug:** `ntd-pediatric-trial-eligibility`

## Question
Among deduplicated phase 2 and phase 3 interventional ClinicalTrials.gov registrations with a start date in 2010-2025, at least one DRUG intervention, no BIOLOGICAL intervention, and a parseable minimum age, is the phase-weighted proportion with minimum age under 18 years lower for the pooled set Chagas disease, leishmaniasis and dengue than for malaria, with a year-cluster bootstrap 95% interval on that risk difference lying entirely below zero?

## Why it matters
Children carry a large share of Chagas, leishmaniasis and dengue burden in Latin America, and a registration that excludes them cannot support a pediatric label. Malaria drug trials are the comparator with an established pediatric development record, so the age gap is measured against another infectious-disease pipeline.

## Suggested data & approach
Use bio.trials.Trials.studies with query.cond on the pre-registered strings Chagas Disease, Leishmaniasis, Dengue and Malaria, fields NCTId, Phase, StartDate, OverallStatus, LeadSponsorClass, LocationCountry, MinimumAge and InterventionType, and filter.advanced AREA[StudyType]INTERVENTIONAL AND AREA[StartDate]RANGE[2010-01-01,2025-10-17]. Confirm each paged total against Trials.count. Deduplicate on NCTId. Keep a trial when it has a DRUG intervention and no BIOLOGICAL intervention, and when Phase contains Phase 2 or Phase 3 (a dual-phase trial is Phase 3). Parse MinimumAge to years; the numerator is minimum age under 18. The primary denominator is parseable ages only, and the missing-age count is reported beside it. The estimand is the phase-weighted risk difference, with malaria phase-2 and phase-3 sample sizes as weights, and the interval is a year-cluster bootstrap of NCT ids via stats.bootstrap_ci (seed 20261017). Record-bias control is that phase weighting plus the drug-only rule, so a vaccine-heavy phase mix cannot produce the gap. Sensitivity, each held only if its interval excludes zero: treat missing ages as age 18 or older; dengue alone; Phase 3 only; trials with a LATAM site defined by Trials.country_filter on bio.trials.LATAM_COUNTRIES (AREA[LocationCountry], never query.locn). Triangulation: EuropePMC.search_meta hit-count ratio of (disease) AND (pediatric OR child) AND SRC:MED AND FIRST_PDATE:[2010 TO 2025] over the disease total, NTD minus malaria, scored holds only on the same sign as the trial estimate.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
