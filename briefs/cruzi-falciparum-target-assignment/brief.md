# Is Chagas assay evidence less often assigned to a protein than malaria assay evidence?

**Status:** completed · **Confidence:** 0.84 · **Runtime:** see `result.json`

## Question

Among ChEMBL assays with `assay_organism` *Trypanosoma cruzi*, is the proportion with `confidence_score` ≥ 8 lower than among assays with `assay_organism` *Plasmodium falciparum*, with a document-clustered bootstrap 95% interval on the difference lying entirely below zero?

## Why it matters for Latin America

Chagas disease is endemic across much of Latin America, and potency numbers that cannot be tied to a named protein are hard to reuse for target-based medicinal chemistry. *Plasmodium falciparum* is the usual parasite comparator with a long target-based antimalarial record. If Chagas assays were systematically less often assigned to proteins in the public archive, regional groups interpreting ChEMBL would need to treat much of the Chagas literature as whole-organism phenotypic evidence by default.

## Pre-registered hypothesis

We pre-registered that the assay-level share with `confidence_score` ≥ 8 would be **lower** for *T. cruzi* than for *P. falciparum* (negative cruzi − falciparum difference). The decision rule required a document-clustered bootstrap 95% interval (cluster = `document_chembl_id`, seed 20261017) to lie **entirely below zero**.

## Data

- **ChEMBL** (release 36 via REST): all assays with `assay_organism` = *Trypanosoma cruzi* (n = 4,384) and *Plasmodium falciparum* (n = 10,717). Every returned row was checked for matching `assay_organism`; the first 200 rows per organism also had non-null `confidence_score`. *Leishmania infantum* (n = 843) was pulled only for a sensitivity analysis.
- **Europe PMC**: MEDLINE-sourced hit counts for phenotypic/whole-cell keyword fractions (triangulation).

## Method

The unit of analysis is the **assay**. Each assay contributes to the denominator regardless of `confidence_score` (scores 0–1 remain as phenotypic-assay codes). The numerator uses `confidence_score` ≥ 8 (direct or homologous single-protein assignment in ChEMBL curation). Marginal proportions use Wilson 95% intervals. The headline contrast is the difference in proportions (cruzi − falciparum) with a **document-clustered** bootstrap (2,000 resamples, seed 20261017) so one deposition cannot dominate via thousands of activity rows. *P. falciparum* total assay count (10,717) was below the pre-registered 20,000 subsample trigger, so all assays were analysed.

## Results

The pre-registered hypothesis is **not supported**. *T. cruzi* assays are **more** often high-confidence target assignments than *P. falciparum* assays:

| Organism | Share ≥ 8 | Wilson 95% CI | n assays |
|----------|-----------|---------------|----------|
| *T. cruzi* | 16.56% | [15.49%, 17.69%] | 4,384 |
| *P. falciparum* | 7.60% | [7.12%, 8.12%] | 10,717 |

The cruzi − falciparum difference is **+0.0896** (proportion points +8.96 pp), with document-clustered bootstrap 95% CI **[+0.0559, +0.1269]** — entirely **above** zero, so the interval does **not** lie below zero (`decision_rule_met=False`).

![Proportions](figures/fig1_proportions.png)

The confidence-score histogram shows *P. falciparum* mass at low scores (phenotypic/organism-level assays), while *T. cruzi* has a larger tail at 8–9.

![Histogram](figures/fig2_confidence_histogram.png)

## Sensitivity & triangulation

| Analysis | Difference (95% CI) | `holds` (CI excludes 0)? |
|----------|---------------------|--------------------------|
| Primary (≥ 8) | +0.0896 [+0.0559, +0.1269] | yes |
| Threshold ≥ 9 | +0.0912 [+0.0612, +0.1237] | yes |
| Drop largest document (`CHEMBL1255382`, 89 assays) | +0.0889 [+0.0580, +0.1272] | yes |
| *L. infantum* vs falciparum | −0.0108 [−0.0546, +0.0409] | no |
| Binding (`assay_type` B) only | +0.2693 [+0.1805, +0.3502] | yes |

![Sensitivity forest](figures/fig3_sensitivity_forest.png)

**Europe PMC triangulation:** phenotypic/whole-cell keyword share among MEDLINE hits is 22.30% for *T. cruzi* (9,373/42,026) vs 23.46% for *P. falciparum* (21,292/90,766), a **−0.0116** fraction difference (95% CI [−0.0183, −0.0048]). The sign is **opposite** to the positive ChEMBL assignment gap, so this sensitivity does **not** hold (`holds: false`).

## Limitations

ChEMBL records published assays only; low `confidence_score` means ChEMBL did not assign a molecular target, not that no target exists experimentally. Intervals cluster on `document_chembl_id` but still count assays, not independent biological programmes. Europe PMC keyword triangulation is English-biased and coarse. Related-work and regional journal coverage may understate Latin American phenotypic screening that never reached ChEMBL.

## Related work

The result **conflicts** with the naive expectation that Chagas phenotypic screening would dominate ChEMBL more than malaria: ChEMBL’s own confidence documentation ([Gaulton et al., 2017](https://doi.org/10.1093/nar/gkw1074)) defines low scores for whole-organism assays; Winzeler ([2012](https://doi.org/10.1016/j.chembiol.2012.01.004)) describes phenotypic antimalarial campaigns that often remain pre-target; Silva & Soeiro ([2018](https://doi.org/10.1080/17460441.2018.1417380)) review phenotypic Chagas discovery — yet the archived *T. cruzi* assays in ChEMBL are **more** target-annotated at ≥ 8 than *P. falciparum*’s, likely reflecting what curators deposited rather than field practice alone.

## What would change our mind

A repeat on a future ChEMBL release if assay curation rules change; restricting to functional (`assay_type` F) whole-organism rows only; or an activity-level analysis weighted by measurement count might shift the balance if phenotypic screens contribute few assays but many activity rows.

## Next steps

For target-based Chagas chemistry, filter on `confidence_score` and read `assay_type`, but do **not** assume ChEMBL’s Chagas layer is less protein-resolved than malaria’s — the opposite holds in the current snapshot. Pair ChEMBL with primary literature or phenotypic deposit metadata when scoring regional tractability.
