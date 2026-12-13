# Spread of the giant African snail across Latin America

**Slug:** `giant-african-snail-spread`

## Question
When was Lissachatina (Achatina) fulica first recorded in each LATAM country according to GBIF, and what is the implied regional spread rate (km/yr) of the invasion front since its first regional record?

## Why it matters
L. fulica is among the worst invasive species worldwide, a crop pest and vector of Angiostrongylus (rat lungworm). A data-driven timeline of its spread is directly useful to agricultural and health agencies.

## Suggested data & approach
taxon_key('Lissachatina fulica') and synonyms (Achatina fulica); facet year per country; search_all with hasCoordinate=true (partition by year if >100k); first-record year per country (with second-record check to flag singletons/misidentifications), convex-hull area and max distance from first centroid per year → regression slope with bootstrap CI. Effort control: compare to all Gastropoda records per country-year. Sensitivity: require ≥3 records in a year to count as 'established'; exclude iNaturalist.

## Countries in scope
BR, CO, VE, EC, PE, AR, PY, CU, DO, MX, GT, CR, PA

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
