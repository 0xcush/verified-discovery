# Which already-approved drugs have reported antiparasitic activity?

**Slug:** `approved-drug-repurposing-ntd`

## Question
Which ChEMBL molecules with max_phase 4 (approved) have reported activity at pChEMBL >= 6 against Trypanosoma cruzi or Leishmania targets or whole-cell assays, what are their potencies, and how many are already in registered clinical trials for those diseases?

## Why it matters
Repurposing an approved drug skips years of safety work, and Latin American health systems can procure existing medicines far faster than new chemical entities. A verified, potency-ranked list with trial status is immediately useful.

## Suggested data & approach
ChEMBL.activities(target_organism in {Trypanosoma cruzi, Leishmania ...}, pchembl_value__gte=6) joined to ChEMBL.molecules(max_phase=4) on molecule_chembl_id. Report potency distribution per drug (median pChEMBL, n assays, n documents). Cross-check each candidate against ClinicalTrials.gov via Trials.count(query_cond=disease, query_intr=drug_name) to mark those already being tested. Exclude promiscuous compounds (ChEMBL.promiscuity) and say how many that removes. Triangulate top candidates against Europe PMC. Sensitivity: pchembl >= 7; functional/whole-cell assays only.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
