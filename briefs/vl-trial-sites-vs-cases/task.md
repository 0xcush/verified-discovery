# Do visceral-leishmaniasis trial sites reach the countries that report the cases?

**Slug:** `vl-trial-sites-vs-cases`

## Question
Across the 26 Latin American and Caribbean countries, does the share of WHO-reported visceral leishmaniasis cases in countries with no deduplicated interventional trial NCT started in 2015-2025 exceed the share of population in those same countries, with a country-bootstrap 95% interval on the difference excluding zero?

## Why it matters
Visceral leishmaniasis cases in the region concentrate in a few countries, so a trial map that follows population will miss the burden. The share of reported cases sitting in countries with no registered site is the placement gap a programme can act on.

## Suggested data & approach
Page bio.trials.Trials.studies for interventional studies with start date 2015-01-01 to 2025-10-17 and query.cond in the pre-registered pair Visceral Leishmaniasis and Leishmaniasis, Visceral; fields NCTId, StartDate, Phase, LeadSponsorClass, LocationCountry, OverallStatus. Dedupe on NCTId. Assign a country only when LocationCountry equals a name in bio.trials.LATAM_COUNTRIES. Burden: bio.who.GHO.data on NTD_LEISHVNUM after asserting the code is in GHO.codes(), SpatialDim each bio.regions.ISO3, anchor year 2019, otherwise the latest non-missing year in 2015-2024. A missing observation is dropped from both shares and counted; it is not entered as zero. Population: resolve one population indicator with GHO.indicators, assert it in GHO.codes(), and apply the same year rule. Primary estimand: share of included reported cases in countries with zero deduped NCTs, minus the share of included population in those countries; 95% interval by resampling the included countries, 5000 draws, seed fixed. Decision: the interval excludes zero. Record-bias control: population share is the null that large countries have more trials and more cases, and a multi-country NCT is deduped but still marks every Latin American country it lists. Triangulation: EuropePMC.count for visceral leishmaniasis per country using an affiliation field that EuropePMC.fields() lists, then Spearman correlation of those publication counts with NCT counts, country bootstrap. Sensitivity: cutaneous cases via NTD_LEISHCNUM and query.cond Cutaneous Leishmaniasis; leave-Brazil-out scenario width, with holds false if the sign changes; industry lead sponsor only; splitting each multi-country NCT equally across its Latin American countries. Country filters stay on the structured LocationCountry field.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
