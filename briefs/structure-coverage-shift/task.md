# How much did predicted structure change target tractability for neglected pathogens?

**Slug:** `structure-coverage-shift`

## Question
For the reviewed proteomes of Trypanosoma cruzi, Leishmania infantum and Schistosoma mansoni, what fraction of proteins had an experimental structure before AlphaFold, and what fraction now has either an experimental structure or a confident predicted model, and how is that gain distributed across protein families?

## Why it matters
This quantifies the most-claimed benefit of AI in biology for exactly the diseases with the least commercial structural-biology investment. The family-level breakdown says which kinds of target the gain actually reached.

## Suggested data & approach
UniProt.proteome() per organism with the PDB cross-reference field for experimental coverage. biotech.struct.fetch_alphafold + confident_fraction for predicted coverage (partition; state any cap and sample randomly if capped, never by convenience). Family breakdown from UniProt family annotation. Proportions with Wilson CIs; family-level comparison with BH-FDR across families. Record-bias control: experimental coverage is itself biased toward studied targets, so report the gain separately for proteins with and without any Europe PMC mention. Sensitivity: pLDDT 70 vs 90; include unreviewed proteome.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
