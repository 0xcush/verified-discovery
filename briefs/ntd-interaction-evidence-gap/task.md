# How much of the protein-interaction evidence for neglected-disease pathogens is literature co-mention rather than experiment?

**Slug:** `ntd-interaction-evidence-gap`

## Question
Across matched protein sets in Trypanosoma cruzi, Leishmania, Trypanosoma brucei and Homo sapiens, what fraction of STRING interaction partners are supported by curated experimental or database evidence rather than text-mining, and how large is the gap between the neglected-disease organisms and the well-studied reference?

## Why it matters
Network-based target prioritisation is being applied to Chagas and leishmaniasis proteins using a confidence score that, for those organisms, is mostly a record of what has been mentioned together in papers. If the curated evidence base is nearly empty, every network-derived claim about these parasites inherits literature bias — and the size of that gap is itself a measurement of where experiments have and have not been done.

## Suggested data & approach
bio.string_db.STRING.interaction_partners for matched protein panels per organism; biotech.stats for intervals. Primary metric: the DIFFERENCE between organisms in the fraction of partners clearing a curated-only (escore+dscore) score of 0.4, with a bootstrap interval resampling PROTEINS, not edges. A hand check found 200 of 200 for human TP53 against 7 of 87 for T. cruzi cruzipain — treat that as a hypothesis to test on a proper panel, not as the result. Decision rule: 95% CI of the difference excludes 0. Watch three traps: a comma-joined identifier list returns an empty network with no error, a single identifier is padded with ~10 partners unless add_nodes=0, and species 5693 resolves to reference strain 353153. Sensitivity: curated threshold, the channel set, panel selection, and whether the gap survives matching proteins on length and Europe PMC mention count — the last is the real test, since a pure literature-effort explanation would predict the gap disappears once effort is matched.

## Countries in scope
all LATAM

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
