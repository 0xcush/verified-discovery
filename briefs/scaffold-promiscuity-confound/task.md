# Is apparent scaffold potency explained by compound promiscuity?

**Slug:** `scaffold-promiscuity-confound`

## Question
Among scaffolds that look potent against Trypanosoma cruzi or Leishmania, what share of their apparent advantage disappears once promiscuous compounds and PAINS-flagged structures are removed, and does the ranking of the top scaffolds survive?

## Why it matters
Scaffold shortlists drive which compounds a resource-limited laboratory actually orders. If the ranking is driven by frequent hitters, the shortlist is worse than no shortlist. An earlier brief here measured PAINS at 7.17% of actives versus 5.56% of approved drugs.

## Suggested data & approach
ChEMBL activities for parasite targets (warmed into cache already), Murcko scaffolds via biotech.chem, PAINS and Brenk alerts, and ChEMBL.promiscuity per molecule. Primary metric: change in median scaffold pChEMBL and in Spearman rank correlation of the scaffold ranking before and after filtering, each with a bootstrap interval resampling SCAFFOLDS not rows. Decision rule: the rank correlation interval excludes 0.9. Sensitivity: promiscuity threshold, alert set, assay confidence_score — and note that whole-organism phenotypic assays are legitimately confidence_score 1, so filtering on >=8 would delete the dataset.

## Countries in scope
all LATAM

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
