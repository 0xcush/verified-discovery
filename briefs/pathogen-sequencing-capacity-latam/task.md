# Where is pathogen genome sequencing for Latin American diseases actually submitted from?

**Slug:** `pathogen-sequencing-capacity-latam`

## Question
For Trypanosoma cruzi, Leishmania, dengue virus and Mycobacterium tuberculosis, how many sequencing runs have been submitted to the public archive from each Latin American country, how has that changed over time, and how does it compare with the burden of disease in those countries?

## Why it matters
Genomic surveillance capacity decides how fast an outbreak is characterised and whether regional strains are represented in the reference data everyone else uses. Submission counts by country are the only openly measurable proxy, and nobody has put them next to burden for these diseases in this region.

## Suggested data & approach
bio.ena.ENA.count_by_country on result='read_run' with taxon clauses, for each pathogen; WHO GHO or ClinicalTrials.gov for the burden comparison. **Use ENA, not NCBI, as the primary source**: NCBI country attribution is free-text and country names are species names — Assembly returns Chile 1110 against Brazil 157 because of chilli peppers. Report tax_tree versus tax_eq explicitly; for Brazil and T. cruzi they differ 316 to 232. Primary metric: submissions per unit burden by country, with intervals, and the rank correlation between submissions and burden. The denominator is records SUBMITTED to a public archive, not sequencing performed — state it in the headline, not only the limitations. Sensitivity: tax_tree vs tax_eq, collection date versus submission date, excluding the single largest submitting institution, and NCBI as a caveated triangulation with the homonym-excluded count reported alongside.

## Countries in scope
all LATAM

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
