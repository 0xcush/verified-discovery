# Do industry trials with a Latin American site post results less often?

**Slug:** `latam-results-posting-gap`

## Question
Among interventional ClinicalTrials.gov registrations with primary completion from 2015-01-01 through 2023-10-17 and overall status completed, is the proportion with a results first-post date lower for trials that list at least one Latin American LocationCountry than for trials that list none, within lead-sponsor class INDUSTRY, by a Newcombe risk difference whose 95% interval lies entirely below zero?

## Why it matters
A result posting is what makes a registration usable by the next group, and Latin American sites often sit inside multi-country studies whose reporting duty depends on the sponsor. Holding sponsor class fixed separates a geographic gap from a mix of academic and industrial registrations.

## Suggested data & approach
Use bio.trials.Trials.count. Compose one filter.advanced as AREA[StudyType]INTERVENTIONAL AND AREA[PrimaryCompletionDate]RANGE[2015-01-01,2023-10-17] AND AREA[OverallStatus]COMPLETED, and add AREA[LeadSponsorClass]INDUSTRY for the primary stratum. Define a posted trial by AREA[ResultsFirstPostDate]NOT MISSING. Build the Latin American arm as a single OR of AREA[LocationCountry] over every name in bio.trials.LATAM_COUNTRIES so each NCT is counted once; the complement is the same filter without that OR, minus the Latin American count. Assert the complement is non-negative in every cell. Confirm each AREA token with a count before trusting a zero, because this API returns HTTP 400 on a bad parameter. Primary estimand: industry Latin American posting proportion minus industry complement proportion, Newcombe 95% interval, n equal to the two totalCount denominators. The hypothesis is met only if that interval lies entirely below zero; an interval entirely above zero falsifies it and stays the reported result. Record-bias control: the denominator is completed registrations with at least two years of lag, and sponsor class is fixed so academic and industry studies are not pooled. Triangulation: page Trials.studies for query.cond Chagas Disease and for Leishmaniasis in the same completion window, fields NCTId, LocationCountry, LeadSponsorClass, ResultsFirstPostDate, dedupe NCT ids, and EuropePMC.count each NCT using a field token that EuropePMC.fields() lists; compare the sign of the industry posting gap with the sign of the Latin American minus complement fraction that has an Europe PMC hit. Sensitivity: the non-industry sponsor classes as their own stratum, not pooled into the primary; AREA[Phase]PHASE3; primary-completion window 2015-01-01 to 2019-12-31. holds is true only when the pre-registered industry interval lies entirely below zero.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
