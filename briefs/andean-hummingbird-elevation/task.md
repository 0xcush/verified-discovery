# Upslope shift of Andean hummingbirds

**Slug:** `andean-hummingbird-elevation`

## Question
Do Trochilidae occurrence records in the tropical Andes (CO, EC, PE, BO) show a higher median elevation in 2015-2025 than in 1980-2004, beyond what the change in overall bird sampling elevation explains?

## Why it matters
Upslope range shifts are a predicted climate fingerprint, with mountaintop extinction risk. Hummingbirds are well-recorded by birders and specimens across both eras.

## Suggested data & approach
facet/search Trochilidae with hasCoordinate=true and elevation, per country per period (partition by year); compute per-species median elevation shift for species with ≥30 records in both periods; compare with Aves-wide shift as null; paired test across species with bootstrap CI. Sensitivity: use stateProvince-level stratification; exclude iNaturalist; use 2010-2025 window.

## Countries in scope
CO, EC, PE, BO

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
