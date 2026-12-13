# Which already-approved drugs have reported antiparasitic activity, and how many are in disease-specific trials?

**Status:** completed · **Confidence:** 0.72

## Question

Which already-approved drugs have reported antiparasitic activity, and how many are in disease-specific trials?

## Why it matters for Latin America

Repurposing an already-approved medicine can skip years of safety pharmacology and formulation work. Latin American health systems already procure many of these molecules for other indications; a potency-ranked list with trial-registration status is actionable for national formulary and clinical-research prioritisation.

## Pre-registered hypothesis

Among ChEMBL max_phase 4 (approved) parent compounds with at least one reported activity at pChEMBL >= 6 against Trypanosoma cruzi or Leishmania target organisms, fewer than half are registered in ClinicalTrials.gov interventional studies for Chagas disease or leishmaniasis.

**Decision rule:** Support the hypothesis when the two-sided Wilson 95% interval for the trial-registration proportion lies entirely below 0.5; falsify when it lies entirely above 0.5; otherwise inconclusive on the gap.

## Data

ChEMBL release `ChEMBL_37` (2026-05-01), activities with non-null pChEMBL ≥ 6.0, filtered to `target_organism` strings resolved from target search for *Trypanosoma cruzi* and *Leishmania* (26 strings, 8036 unique activity rows). Approval is `max_phase` 4 on the parent compound. Promiscuity exclusion: > 10 distinct targets at pChEMBL ≥ 6.0 (23 removed). ClinicalTrials.gov interventional registrations with condition queries Chagas Disease or Leishmaniasis and intervention query equal to the ChEMBL preferred name.

## Method

Per parent compound we computed median pChEMBL, assay and document counts, and screened promiscuity before the trial check. The primary estimand is the fraction of screened candidates with ≥1 matching trial registration; uncertainty is a Wilson 95% interval tested against the pre-registered null of 0.5. Median potency across candidates uses a cluster bootstrap resampling parent compounds (4000 draws, seed 20261017).

## Results

After promiscuity screening, **21.0** approved parent compounds have potent antiparasitic activity in ChEMBL (n = 21). Their median per-drug median pChEMBL is **6.70** (95% CI [6.3500, 7.0300] 95%, cluster bootstrap n = 21).

Only **23.81%** of these candidates have a matching interventional trial registration for Chagas disease or leishmaniasis (k = 5, n = 21; Wilson 95% CI [0.1063, 0.4509] 95%). The pre-registered decision rule: interval entirely below 0.5 supports the gap hypothesis; entirely above 0.5 falsifies it.

### Top candidates by median antiparasitic pChEMBL

| Drug (ChEMBL pref_name) | Median pChEMBL | Activities | Documents | Registered trial |
|-------------------------|----------------|------------|-----------|------------------|
| PAROMOMYCIN | 8.23 | 2 | 1 | yes |
| ZOLEDRONIC ACID ANHYDROUS | 7.96 | 3 | 3 | no |
| DELAMANID | 7.94 | 4 | 3 | no |
| BIFONAZOLE | 7.61 | 2 | 2 | no |
| RISEDRONIC ACID | 7.57 | 7 | 6 | no |
| TIOCONAZOLE | 7.19 | 1 | 1 | no |
| ALENDRONIC ACID | 7.03 | 2 | 2 | no |
| VORICONAZOLE | 7.01 | 1 | 1 | yes |
| AURANOFIN | 6.96 | 1 | 1 | no |
| PAMIDRONIC ACID | 6.72 | 1 | 1 | no |

## Sensitivity & triangulation

- **Potency threshold pChEMBL >= 7 instead of >= 6:** k=5/11 registered; Wilson 95% CI [0.2127, 0.7199] on proportion (does not hold vs pre-registered comparison).
- **Functional assays only (assay_type F):** k=5/16 registered; Wilson 95% CI [0.1416, 0.5560] on proportion (does not hold vs pre-registered comparison).
- **Europe PMC publication counts for top five candidates by median pChEMBL:** 4/5 top candidates have ≥1 MED-indexed paper mentioning the drug with trypanosoma or leishmania; median count 40 (holds vs pre-registered comparison).

## Limitations

- ChEMBL records published bioactivity only; absence of activity is not evidence of inactivity.
- Promiscuity screen removed 23 compounds above 10 targets at pChEMBL ≥ 6.0; uncached promiscuity calls may miss rare frequent hitters.
- Trial matching uses ChEMBL preferred names against ClinicalTrials.gov intervention free text; salts, brands and spelling variants are missed.
- Target-organism filters include molecular targets and phenotypic formats; confidence_score was not used because whole-organism assays legitimately score 1.
- Activity pull used 26 organism strings; assays annotated only at assay_organism without a matching target_organism are excluded.

## Related work

- Anti-trypanosomatid drug discovery: an ongoing challenge and a continuing need ([10.1038/nrmicro.2016.193](https://doi.org/10.1038/nrmicro.2016.193)): Reviews anti-trypanosomatid chemistry and the clinical translation gap repurposing could shorten.
- Drug repurposing and human parasitic protozoan diseases ([10.1016/j.ijpddr.2014.02.002](https://doi.org/10.1016/j.ijpddr.2014.02.002)): Frames repurposing approved medicines for protozoan NTDs, the same opportunity this brief quantifies in ChEMBL.
- Antiprotozoal Activity Profiling of Approved Drugs: A Starting Point toward Drug Repositioning ([10.1371/journal.pone.0135556](https://doi.org/10.1371/journal.pone.0135556)): Screens approved drugs for antiprotozoal activity, directly parallel to the ChEMBL potency filter used here.
- Novel chemical starting points for drug discovery in leishmaniasis and Chagas disease ([10.1016/j.ijpddr.2019.05.002](https://doi.org/10.1016/j.ijpddr.2019.05.002)): Reports phenotypic antiparasitic starting points, the assay layer this brief mines in ChEMBL.

## What would change our mind

A Wilson interval entirely above 0.5 for the trial-registration proportion would falsify the stated gap. A curated WHO ICTRP ingredient list that registers most of these drugs for Chagas or leishmaniasis would overturn the ClinicalTrials.gov triangulation. Expanding to whole-organism `assay_organism` filters without target assignment would change the denominator.

## Next steps

Map each candidate to WHO Essential Medicines List status by country, add PubChem assay triangulation for the top decile, and link mechanisms to human safety targets.
