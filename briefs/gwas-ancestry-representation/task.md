# Is Latin American ancestry still missing from GWAS?

**Slug:** `gwas-ancestry-representation`

## Question
What share of GWAS Catalog studies report any Hispanic or Latin American ancestry sample, what share of total participants do those samples represent, and has either share changed across 2010-2025?

## Why it matters
Polygenic scores and variant interpretation transfer poorly across ancestries, so representation in discovery cohorts bounds how well precision medicine can work in the region. A current, reproducible number is a prerequisite for arguing about cohort investment.

## Suggested data & approach
GWASCatalog.studies() paged with ancestry information; classify ancestry strings against a pre-registered keyword list (Hispanic, Latin American, admixed American, and named countries), reporting how many strings fail to classify. Share of studies and share of participants by year; Theil-Sen trend with year-block bootstrap. Record-bias control: the Catalog curates published GWAS, so this measures the published literature, not all research. Triangulate against gnomAD sample composition. Sensitivity: studies with >1000 participants only; initial vs replication samples separately.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
