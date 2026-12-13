# How much of the region's recent biodiversity record is citizen science?

**Slug:** `citizen-science-share`

## Question
For each LATAM country, what share of occurrence records since 2015 comes from iNaturalist (datasetKey 50c9509d-22c7-4a22-a47d-8c48425ef4a7) versus preserved specimens and other sources, and which taxonomic classes are over- or under-represented in citizen-science data relative to specimens?

## Why it matters
Citizen science now dominates new data in many countries; its taxonomic skew (birds, butterflies) shapes what science can be done. Quantifying the skew per country is a prerequisite for correcting it.

## Suggested data & approach
facet country with datasetKey=iNat and without; facet classKey (or kingdomKey+classKey) for iNat vs basisOfRecord=PRESERVED_SPECIMEN per year 2015-2025. Compute representation ratios with log2 fold-change and binomial CIs. Sensitivity: 2019-2025 only; exclude Aves.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
