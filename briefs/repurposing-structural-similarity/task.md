# Can approved-drug repurposing candidates for Chagas be ranked by target similarity?

**Slug:** `repurposing-structural-similarity`

## Question
Among approved drugs (ChEMBL max_phase 4) with no reported anti-Trypanosoma cruzi activity, which have human targets whose ESM-2 embedding neighbours include T. cruzi proteins that ChEMBL shows are druggable, and does that ranking recover the drugs already known to have antiparasitic activity when they are held out?

## Why it matters
This is a concrete, testable repurposing hypothesis generator, and it is evaluated honestly: the method must rediscover known actives it was not shown before any novel prediction is worth reporting.

## Suggested data & approach
Build the T. cruzi druggable set from ChEMBL activities. Embed human targets of approved drugs and T. cruzi proteins with biotech.embed. Rank drugs by the embedding similarity between their human target and the nearest druggable parasite protein. EVALUATION IS THE POINT: hold out the drugs that ChEMBL already shows active against T. cruzi, and report enrichment (ROC AUC and top-k precision) for recovering them, with a bootstrap CI over held-out drugs and a random-ranking null. Only report novel candidates if the held-out recovery beats the null. Sensitivity: 35M vs 150M embeddings; exclude promiscuous drugs; restrict to single-target drugs. State plainly that embedding similarity is not evidence of binding.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
