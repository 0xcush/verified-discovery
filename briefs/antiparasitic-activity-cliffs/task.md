# How predictable is antiparasitic potency from structure?

**Slug:** `antiparasitic-activity-cliffs`

## Question
Within antiparasitic bioactivity series against Trypanosoma cruzi, what fraction of highly similar compound pairs (Tanimoto >= 0.8) differ in potency by at least one log unit, and is that activity-cliff rate higher than in a comparator target class with commercial medicinal chemistry behind it?

## Why it matters
The activity-cliff rate bounds how well any structure-based model, machine-learned or not, can predict potency in a series. A high rate in neglected-disease chemistry means ligand-based virtual screening will underperform there, which changes what methods a group should invest in.

## Suggested data & approach
ChEMBL.activities for the organism with pchembl values; group by assay to keep potencies comparable (state the rule). biotech.chem.fingerprint + activity_cliffs over pairs within the same assay. Comparator class named in prereg. Cliff rate with a bootstrap CI clustered by assay. Record the SALI-style landscape index. Sensitivity: Tanimoto 0.7 vs 0.85; Morgan radius 2 vs 3 (the docstring warns diversity is fingerprint-sensitive, so show it); exclude PAINS-flagged compounds.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
