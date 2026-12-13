# Do protein language model embeddings beat sequence identity at grouping drug targets?

**Slug:** `esm-embeddings-vs-identity`

## Question
For ChEMBL target proteins of Trypanosoma cruzi and Leishmania, do ESM-2 embedding distances recover shared target family membership better than pairwise sequence identity, measured as area under the ROC curve for the same-family-versus-different-family decision?

## Why it matters
Embeddings are now routinely used to transfer annotation and prioritise targets, usually on the assumption that they capture more than sequence similarity. Testing that on a neglected-disease proteome, where annotation is sparse, says whether the assumption transfers to the setting where it would matter most.

## Suggested data & approach
Collect target sequences via UniProt for ChEMBL targets of both organisms with a defined protein family (ChEMBL target classification or UniProt family annotation; report how many lack a family and are excluded). biotech.embed.embed() with esm2_t12_35M, then similarity_matrix. Baseline: pairwise sequence identity from a simple global alignment (biotite) or k-mer identity if alignment is too slow — state which and why. Compute ROC AUC for both on the same pair set, with a bootstrap CI resampling PROTEINS not pairs (pairs are not independent). Sensitivity: 35M vs 150M model; exclude families with fewer than 4 members. Report the truncation count from embed() since long proteins are truncated at 1022 residues.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
