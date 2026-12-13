# Do pharmacogenomic dosing guidelines transfer to admixed American populations?

**Slug:** `pharmacogene-ancestry-divergence`

## Question
For a pre-registered panel of clinically actionable pharmacogenes, how far do gnomAD allele frequencies in the admixed American sample set diverge from the non-Finnish European set for variants with dosing guidance, and for how many variants does the divergence exceed the threshold at which population-specific guidance is usually recommended?

## Why it matters
Dosing guidance for drugs such as clopidogrel, warfarin, fluoropyrimidines and thiopurines is largely calibrated on European-ancestry data. Where allele frequencies diverge sharply, the same guideline produces different error rates in Latin American patients. This is measurable today with open data.

## Suggested data & approach
GnomAD.gene_variants(symbol) for a panel named in prereg.json (e.g. CYP2C19, CYP2D6, DPYD, TPMT, NUDT15, VKORC1, SLCO1B1, G6PD); extract per-population AC/AN for 'amr' and 'nfe'. Frequency differences with exact binomial/Wilson CIs on each arm and a CI on the difference; Benjamini-Hochberg across variants. Be explicit that gnomAD 'amr' is an admixed-American sample set, NOT a national population, and that CYP2D6 is poorly captured by short-read callsets (state this as a limitation, and consider excluding it in sensitivity). Triangulate the representation claim against GWAS Catalog ancestry fields. Sensitivity: restrict to variants with AN above a coverage floor; exclude CYP2D6.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
