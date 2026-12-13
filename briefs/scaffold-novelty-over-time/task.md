# Is neglected-disease chemistry exploring new scaffolds or recycling old ones?

**Slug:** `scaffold-novelty-over-time`

## Question
Across 2005-2025, has the rate at which antiparasitic bioactivity papers introduce previously unseen Bemis-Murcko scaffolds risen, fallen or stayed flat, relative to the same measure in a commercially-developed comparator target class?

## Why it matters
Scaffold novelty is a measure of whether a field is exploring or converging. If neglected-disease chemistry is recycling scaffolds while comparator fields explore, that points at screening-library access rather than scientific interest as the binding constraint.

## Suggested data & approach
ChEMBL.activities with document year for the organism and the comparator. biotech.chem.scaffold per compound; per year compute the fraction of scaffolds not seen in any earlier year (a cumulative-novelty curve). Record-bias control: novelty falls mechanically as the cumulative set grows, so the comparator curve is essential and the primary statistic is the DIFFERENCE between curves, not either curve alone. Theil-Sen on the difference with a year-block bootstrap (biotech.stats.block_bootstrap_slope). Sensitivity: generic vs non-generic scaffolds; exclude the single largest contributing document per year.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
