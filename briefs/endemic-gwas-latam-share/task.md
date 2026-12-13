# Are endemic-infection GWAS enriched for Hispanic or Latin American participants relative to year-matched diabetes studies?

**Slug:** `endemic-gwas-latam-share`

## Question
In GWAS Catalog studies published 2010-2025, does the discovery-participant share labelled Hispanic or Latin American for tuberculosis, dengue, Chagas disease, leishmaniasis and leprosy differ from the share in type 2 diabetes studies matched to the same publication-year distribution, with a study-resampled 95% interval on the difference excluding zero?

## Why it matters
A regional genetics lab can transfer a locus only if the discovery sample included people who resemble its patients, and endemic infections are the traits where that inclusion should be most visible. Year-matched type 2 diabetes studies separate that disease-specific choice from the catalog-wide under-representation already measured.

## Suggested data & approach
Use bio.genomics.GWASCatalog.studies with reportedTrait, one query each for tuberculosis, dengue, Chagas disease, leishmaniasis, leprosy, and type 2 diabetes. Keep publication years 2010-2025 and one row per PMID. Parse discoverySampleAncestry with the leading participant count; the primary latam label is only the controlled token Hispanic or Latin American. Match type 2 diabetes studies to the endemic publication-year multiset without replacement, seed fixed; if a year has too few diabetes studies, take all of them and record the shortfall. If endemic PMIDs are fewer than 20, status is inconclusive and the counts are still reported. Primary estimand: endemic discovery-participant share minus matched-diabetes discovery-participant share, 95% interval by resampling studies, 5000 draws, seed fixed. Decision: the interval excludes zero. Record-bias control: year matching removes the catalog-wide time trend, the denominator is a sum of reported sample-size fields, and the resampled unit is the study. Triangulation: resolve each included PMID to a DOI with EuropePMC.search_meta using a PMID field token that EuropePMC.fields() lists, then latam.openalex.work_by_doi, and compute the fraction of studies with at least one authorship institution whose country_code is in bio.regions.ISO2; the authorship-share difference uses the same study bootstrap. Report gnomAD.missense_table amr composition on one pre-registered gene from exome rows alone as a different estimand, and state that amr means admixed American. Sensitivity: add catalog labels that name a bio.regions country, plus Brazilian, Mexican, admixed American and Native American, while leaving African American in the complement; restrict to studies whose discovery count exceeds 1000; repeat the contrast with tuberculosis removed. holds is true only when the pre-registered interval excludes zero.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
