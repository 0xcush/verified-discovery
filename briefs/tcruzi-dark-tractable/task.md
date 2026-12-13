# Which Trypanosoma cruzi proteins are structurally ready but chemically untouched?

**Slug:** `tcruzi-dark-tractable`

## Question
Across the reviewed Trypanosoma cruzi proteome, what fraction of proteins have an experimental PDB structure, a confident AlphaFold model (mean pLDDT >= 70), and any ChEMBL bioactivity, and which proteins are structurally well covered yet have no reported ligand at all?

## Why it matters
A target that already has a confident structure but no chemistry is the cheapest possible starting point for a screening campaign. Naming that set is directly actionable for medicinal chemists working on Chagas disease.

## Suggested data & approach
UniProt.search('organism_id:5693 AND reviewed:true', fields=['accession','protein_name','gene_names','xref_pdb']) for the reviewed proteome; AlphaFold.prediction() per accession for model presence and global pLDDT (partition and cache; scope down to the reviewed set, and say so). PDB.search_uniprot() or the UniProt PDB cross-reference for experimental coverage. ChEMBL.targets_for_organism('Trypanosoma cruzi') plus activity counts per target to mark chemically touched proteins; resolve UniProt<->ChEMBL via target component accessions and REPORT the mapping failure count. Proportions with Wilson CIs. Sensitivity: pLDDT threshold 70 vs 90; include unreviewed proteome as a second pass if time allows.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
