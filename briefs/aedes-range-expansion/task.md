# Are Aedes vectors climbing in elevation and latitude?

**Slug:** `aedes-range-expansion`

## Question
Have the upper elevation (95th percentile) and latitudinal extremes of Aedes aegypti and Aedes albopictus GBIF records in LATAM shifted between 1990-2009 and 2010-2025, after controlling for the shift in sampling of all mosquitoes (Culicidae)?

## Why it matters
Dengue, Zika and chikungunya risk is moving into highland cities (Bogotá, Quito, Mexico City suburbs). Open-data evidence of vector expansion complements PAHO surveillance.

## Suggested data & approach
taxonKeys for both species and family Culicidae; search_all with hasCoordinate=true and elevation present, per species per period (partition by year if large); compare elevation quantiles with bootstrap CIs; null model: same quantiles for all Culicidae records to separate sampling expansion from true expansion. Sensitivity: use 90th vs 99th percentile; drop records without elevation and recompute with DEM-free latitude only.

## Countries in scope
CO, EC, PE, BO, MX, GT, BR, AR

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
