# How much of the antiparasitic hit literature is assay artefact?

**Slug:** `antiparasitic-frequent-hitters`

## Question
Among compounds reported active at pChEMBL >= 6 against Trypanosoma cruzi or Leishmania, what fraction are promiscuous (active at that threshold against at least 10 unrelated targets across organisms), and is that fraction higher than for a pre-registered comparator target class?

## Why it matters
Promiscuous compounds, aggregators and redox-cyclers inflate hit lists and waste follow-up effort. Quantifying the promiscuity rate in the neglected-disease literature tells screeners how much of the published hit space to discount.

## Suggested data & approach
ChEMBL.activities(target_organism=..., pchembl_value__gte=6) to get the actives; ChEMBL.promiscuity(molecule) for each (cache absorbs repeats; partition and cap the set size, stating the cap). Define 'unrelated' by distinct target_chembl_id and distinct target organism/family, defined in prereg.json. Compare against a comparator class. Proportions with Wilson CIs; bootstrap by document to respect clustering. Sensitivity: threshold 5 vs 10 unrelated targets; restrict to assay_type='F' (functional/whole-cell) vs 'B' (binding).

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
