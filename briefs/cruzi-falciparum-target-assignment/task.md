# Is Chagas assay evidence less often assigned to a protein than malaria assay evidence?

**Slug:** `cruzi-falciparum-target-assignment`

## Question
Among ChEMBL assays with assay_organism Trypanosoma cruzi, is the proportion with confidence_score >= 8 lower than among assays with assay_organism Plasmodium falciparum, with a document-clustered bootstrap 95% interval on the difference lying entirely below zero?

## Why it matters
Whether a Chagas potency number refers to a named protein decides if it can support target-based chemistry, and whole-organism screens are a large part of that literature. Plasmodium falciparum is the parasite comparator that already has a target-based medicinal-chemistry record, so the gap is not just parasite versus human pharmacology.

## Suggested data & approach
Page ChEMBL assays (ChEMBL._page on assay, or count plus a verified page) with assay_organism set to Trypanosoma cruzi and to Plasmodium falciparum. Assert assay_organism on the returned rows before any proportion, because an unrecognised filter returns the unfiltered assay table with HTTP 200. Keep every confidence_score in the denominator; scores 0 and 1 stay as the phenotypic-assay code, and confidence_score >= 8 is only the numerator. Primary unit is the assay. Interval from stats.bootstrap_ci clustering on document_chembl_id, seed 20261017. If the falciparum total_count exceeds 20000, compute the clustered interval on a document-stratified sample of 8000 and the Wilson interval from filtered counts only after a 200-row assertion that both organism and confidence_score match the filter. Record-bias control is the assay unit, so one screening paper cannot dominate, plus the pre-registered malaria comparator. Sensitivity, held only if the interval excludes zero: numerator confidence_score >= 9; drop the single largest document_chembl_id; Leishmania infantum as the case organism; assay_type B only. Triangulation: EuropePMC.search_meta fraction for (Trypanosoma cruzi) AND (phenotypic OR whole-cell OR whole cell) AND SRC:MED over all Trypanosoma cruzi SRC:MED hits, minus the same fraction for Plasmodium falciparum, held only when the sign matches the ChEMBL assay difference.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
