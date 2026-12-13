# Do two independently curated bioactivity databases agree on which compounds are active?

**Slug:** `pubchem-chembl-activity-concordance`

## Question
For compounds tested against the same protein targets in both ChEMBL and PubChem BioAssay, how often do the two sources agree on whether a compound is active, and does disagreement concentrate in particular assay types, potency ranges or compound classes?

## Why it matters
Every bioactivity claim this project makes rests on ChEMBL, which holds what was published and carries almost no negative results. PubChem does carry Inactive outcomes. Measuring where the two disagree puts a number on how much a single-source bioactivity claim should be trusted — and that number applies to the other briefs in this repository.

## Suggested data & approach
bio.pubchem.PubChem.aids_for_accession and assay_summary against bio.chembl.ChEMBL activities for a shared target panel. Resolve compounds across the two by InChIKey via biotech.chem where possible and report the mapping failure count — identifier mapping is the main threat to this comparison and must be a number, not a caveat. Primary metric: concordance on an active/inactive call with a bootstrap interval resampling **assays**, because one qHTS campaign contributes thousands of PubChem rows for a single compound and row-level intervals would be fake precision. Compare against a baseline of chance agreement given each source's base rate, not against zero. Sensitivity: the activity threshold, assay type, confidence_score (remembering that a whole-organism phenotypic assay is legitimately 1), and restricting to compounds tested in both. A missing row is still not a negative result in either source.

## Countries in scope
all LATAM

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
