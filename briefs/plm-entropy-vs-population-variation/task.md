# Does protein language model entropy predict where human missense variation actually sits?

**Slug:** `plm-entropy-vs-population-variation`

## Question
Across a panel of pharmacogenes, does per-position ESM entropy predict which residues carry observed missense variation in gnomAD, and does it beat simple baselines such as relative solvent accessibility and position within the sequence?

## Why it matters
Zero-shot variant effect prediction is being applied to populations it was never evaluated on, and pharmacogenes drive dosing decisions for drugs used throughout Latin America. Whether model uncertainty tracks real population variation — and whether it beats a trivial baseline — decides if these scores belong anywhere near a clinical pipeline.

## Suggested data & approach
plm.position_entropy over the pharmacogene panel already warmed into the cache by orchestrator/warm.py. GnomAD.missense_table for observed variation per position. Predict 'this position carries observed missense variation' from entropy; compare against ml.baselines including constant, plus accessibility from biotech.struct and a positional baseline. Primary metric: AUC difference versus the best baseline with a PAIRED bootstrap interval (ml.compare), clustered by gene so one large gene cannot dominate. Report the PLM rejection rate, as plm requires. Sensitivity: allele-frequency threshold for calling a position variable, per-gene leave-one-out, and allele number — an earlier brief here found a median allele-number ratio of 24.88x between ancestry groups, so depth is a confounder and must be matched or reported.

## Countries in scope
all LATAM

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
