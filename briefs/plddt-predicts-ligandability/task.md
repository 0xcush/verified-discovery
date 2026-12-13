# Does AlphaFold confidence predict whether a protein has ever been drugged?

**Slug:** `plddt-predicts-ligandability`

## Question
Across the reviewed proteomes of Trypanosoma cruzi and Leishmania infantum, does a protein's mean AlphaFold pLDDT and its confident fraction (pLDDT >= 70) predict whether ChEMBL holds any bioactivity record against it, after controlling for how long the protein has been annotated and how well studied it is?

## Why it matters
Structure prediction is the single most cited AI-in-biology success, and the implicit promise is that it opens targets to drug discovery. Whether model confidence actually carries information about druggability is testable and, as far as this system can tell, rarely tested on neglected-disease proteomes.

## Suggested data & approach
UniProt.proteome() for both organisms (reviewed only; report the count). biotech.struct.fetch_alphafold + plddt/confident_fraction per accession (cache absorbs repeats; partition and state any cap). Label = ChEMBL has >=1 activity for a target whose component maps to that accession (ChEMBL.targets_for_organism + target component accessions; REPORT mapping failures). Confounder control: UniProt annotation score and the number of Europe PMC hits for the protein name are proxies for study effort — include both, and report the pLDDT effect with and without them. Logistic regression plus a rank test; AUC with a bootstrap CI over proteins. Sensitivity: threshold 70 vs 90; exclude proteins with no PDB structure; Leishmania only. This is a prediction question, so hold out a random 30% and report test-set performance, never training-set.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
