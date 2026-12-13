# Do cavities found on AlphaFold models agree with cavities on the experimental structure?

**Slug:** `predicted-vs-experimental-pockets`

## Question
For proteins that have both an AlphaFold model and an experimental PDB structure, how well do the number, volume and location of geometric cavities agree between the two, and does agreement depend on the pLDDT of the cavity lining?

## Why it matters
Structure-based work across Latin America leans on AlphaFold because experimental structures are scarce — 71% of reviewed proteins in an earlier brief here were newly covered by prediction alone. Whether predicted models support pocket-level conclusions is therefore the load-bearing methodological question for that whole approach, and it is answerable.

## Suggested data & approach
Select UniProt accessions with both an AlphaFold model and a PDB entry (PDB.search_uniprot). Run struct.pockets on each pair. Match cavities between the two structures by centroid distance after superposition, or, if superposition is not available, compare distributions and lining-residue sets by Jaccard overlap — state which was used. Primary metric: centroid distance for the top cavity, and agreement in lining residues; stratify by lining pLDDT. The published ground truth for the detector is 0.60 A from bound indinavir in 1HSG, so report that as a positive control. Sensitivity: min_psp varied as docs/METHODS.md 3d requires, plddt_min gating on/off, and resolution of the experimental structure. A cavity is geometry, not druggability — say so.

## Countries in scope
all LATAM

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
