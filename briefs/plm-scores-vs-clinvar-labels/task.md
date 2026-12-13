# Do zero-shot protein language model scores separate curated clinical labels?

**Slug:** `plm-scores-vs-clinvar-labels`

## Question
On human pharmacogenes and cancer-predisposition genes, does a small ESM-2 model's zero-shot masked-marginal variant score separate ClinVar pathogenic from benign missense variants at two-star-or-better review status — and how does that separation compare with a trivial baseline that uses no model at all, such as the variant's gnomAD allele frequency or its BLOSUM substitution score?

## Why it matters
This repository scores protein variants zero-shot with biotech.plm and has never checked those scores against any external label, which makes every variant-effect claim here unfalsifiable; plm-variant-ancestry-bias reported exactly that as its capability gap. ClinVar is now reachable through bio.clinvar. The comparison matters beyond this repository because zero-shot variant scores are being proposed for pharmacogenomic interpretation in populations they were never evaluated on, and a score that cannot beat allele frequency on well-curated genes has no business near a dosing decision anywhere.

## Suggested data & approach
Use `from bio.clinvar import ClinVar, check_wildtype` for labels (labels_for_plm returns rows ready for plm.score_variants), `from biotech import plm` for scores, `from bio.genomics import GnomAD` for the frequency baseline, and `ml.compare` for the paired bootstrap on any metric difference. Read the clinvar module docstring completely first — it documents why protein_change must never be read directly, why review status is the whole game, and the exact fraction of records whose protein-level change is recoverable.

docs/METHODS.md section 3b is binding here and this brief lives or dies by it: a realistic split, a constant baseline, and a PAIRED interval for every claim that A beats B. The trivial baselines are the point, not a formality — report AUC for the model, for allele frequency, for BLOSUM62, and for the constant predictor, each with its interval, and the paired differences against the model.

Pre-register the gene panel, the star threshold, the metric, and the decision rule before pulling any score. Four traps to handle explicitly. Records are clustered by protein change (several ClinVar records describe one substitution), so cluster on the protein_change_key the client returns. plm refuses any variant whose asserted wild-type residue is not the residue present, and that rejection rate is a number you must report. The available checkpoint is small (35M-150M on this machine; 650M is refused and that refusal is correct), so the absolute performance is far below published figures and the brief must say so rather than implying the method was tested. And ClinVar is clinically ascertained, not an unbiased sample — it is dense on sequenced genes and sequenced populations — so it cannot be used to make an ancestry-fairness claim without laundering its own bias into the result; say what it can and cannot support. Public aggregate records only: no patient-level data of any kind.

## Countries in scope
all LATAM

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
