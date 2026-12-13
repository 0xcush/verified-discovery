# Where are Latin America's biodiversity data deserts?

**Slug:** `sampling-gaps-latam`

## Question
Which LATAM countries and first-level subdivisions have the lowest georeferenced occurrence density (records/km², and records per km² since 2015), and is the gap between the best- and worst-covered countries closing or widening since 2000?

## Why it matters
The Wallacean shortfall (unknown distributions) is the binding constraint on conservation planning in the region. Knowing where data is thinnest tells funders and networks where to send effort.

## Suggested data & approach
GBIF facet by country (all 26 ISO2 codes in lib/latam/regions.py) with hasCoordinate=true; facet by year per country for 2000-2025; facet stateProvince for BR, MX, CO, PE, AR (top 100). Normalise by AREA_KM2. Compute Gini of per-km² density across countries per 5-year window with bootstrap CI over countries. Sensitivity: exclude iNaturalist dataset (datasetKey 50c9509d-22c7-4a22-a47d-8c48425ef4a7) and restrict to basisOfRecord=PRESERVED_SPECIMEN.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
