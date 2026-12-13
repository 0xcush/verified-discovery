# Do same-paper parasite enzyme series clear a one-log margin over the human homologue?

**Slug:** `parasite-human-selectivity`

## Question
For ChEMBL molecule-document pairs with an IC50 pChEMBL on both a pre-registered parasite enzyme and its named human homologue at confidence_score >= 8, is the median parasite-minus-human pChEMBL below 1.0 with a document-clustered 95% interval lying entirely below 1.0?

## Why it matters
A parasite-enzyme series is useful to a medicinal chemist only when it is more potent on the parasite protein than on the human homologue, and one log is the usual margin. ChEMBL can support that claim only for compounds both proteins were measured on in the same paper.

## Suggested data & approach
Resolve accessions with UniProt.search and ChEMBL.targets_by_accession before any potency pull, and report every accession that fails to map. Pre-registered pairs: Trypanosoma cruzi cruzipain versus human cathepsin L; T. cruzi sterol 14-alpha demethylase CYP51 versus human CYP51A1; a Leishmania trypanothione reductase versus human glutathione reductase. Pull ChEMBL.activities_with_assay for each mapped target with standard_type IC50, assay_type B, pchembl required, and confidence_score >= 8, and report how many rows the confidence cut removes. Keep a row only when the same molecule_chembl_id and the same document_chembl_id have an IC50 on both proteins; collapse replicates to the median pChEMBL per molecule per document per protein. A pair with fewer than 15 molecule-document units is not estimable and is not folded into another pair. Primary estimand per pair: median of parasite pChEMBL minus human pChEMBL, 95% bootstrap resampling document_chembl_id, 4000 draws, seed fixed. The pair meets the rule only if the interval lies entirely below 1.0; an interval entirely above 1.0 falsifies that pair and is reported as such. Record-bias control: the denominator is compounds measured on both proteins in one document, Ki is a separate estimand, and the three enzymes are not averaged. Triangulation: map molecules to PubChem CIDs, confirm them with biotech.screening.verify_cid and PubChem.compound_properties, and for a document-stratified sample of at most 25 CIDs per estimable pair read full PubChem.assay_summary with no max_records, restricted to AIDs from PubChem.aids_for_accession on the two UniProt accessions; report the fraction active on the parasite accession and inactive on the human accession, with the interval resampling AIDs. Sensitivity: bootstrap clustered on molecule_chembl_id; drop document CHEMBL1201862; drop molecules with ChEMBL.promiscuity_panel status measured or zero and target count at least 10 at pchembl >= 6, leaving unknown_to_chembl out of that count; repeat the median on Ki when both sides have Ki. Name the human and parasite proteins directly; trypanosomatid orthologue calls are outside this design.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
