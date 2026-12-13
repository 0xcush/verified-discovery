# Lionfish invasion front through the Caribbean and the Brazilian coast

**Slug:** `lionfish-caribbean-invasion`

## Question
Based on GBIF records of Pterois volitans and P. miles, in what year did lionfish first appear in each Caribbean/Atlantic LATAM country, and has the southern front (minimum latitude of records) advanced at a constant rate or accelerated since 2008?

## Why it matters
Lionfish are decimating reef fish; the 2020s expansion into Brazil is a live management question. An open, reproducible front-tracking method can be re-run as data arrive.

## Suggested data & approach
taxonKeys for both species + genus Pterois; search_all with hasCoordinate=true (~<100k); per-year min latitude / southernmost record with jackknife over records; first year per country; piecewise linear fit vs linear (AIC). Effort control: all Actinopterygii marine records per country-year as denominator. Sensitivity: exclude records flagged with coordinate issues; exclude aquarium/captive (occurrenceStatus, establishmentMeans).

## Countries in scope
MX, BZ, HN, CU, DO, PR, JM, CO, VE, TT, BR

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
