# Is published antiparasitic chemistry drug-like, or is it assay-artefact chemistry?

**Slug:** `ntd-chemical-space-quality`

## Question
Comparing compounds with reported activity (pChEMBL >= 6) against Trypanosoma cruzi or Leishmania with approved drugs (ChEMBL max_phase 4), what fraction of each carries PAINS substructure alerts, and how do their physicochemical property distributions and scaffold diversity differ?

## Why it matters
If neglected-disease hit lists are enriched in promiscuity-prone chemotypes, the apparent size of the pipeline overstates what is actually followable. This is directly actionable: it tells a screening group what fraction of the published starting points to discount.

## Suggested data & approach
ChEMBL.activities(target_organism=..., pchembl_value__gte=6) -> molecule_chembl_ids -> ChEMBL.molecule() for canonical SMILES. biotech.chem.standardize (report parse failures), descriptors, lipinski_violations, pains_flags, scaffold + scaffold_clusters, diversity. Comparator: a random sample of max_phase=4 molecules, sample size fixed in prereg. Proportions with Wilson CIs; property distributions compared with Cliff's delta (biotech.stats.cliffs_delta), not just means. Cluster the bootstrap by ChEMBL document id, because compounds from one paper are not independent. Sensitivity: pchembl >= 7; functional/whole-cell assays only; exclude compounds flagged promiscuous by ChEMBL.promiscuity.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
