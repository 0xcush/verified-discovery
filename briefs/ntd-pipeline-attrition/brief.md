# How far do antiparasitic compounds actually get?

**Confidence:** 0.36

## Question

For parent compounds with at least one reported ChEMBL activity at pchembl 6 or higher against Trypanosoma cruzi or Leishmania spp., what share ever reached a clinical phase, and how does that share compare with compounds active against Human immunodeficiency virus 1?

## Why it matters for Latin America

Chagas disease and the leishmaniases are endemic across Latin America, and both still depend on a very small set of medicines. The usual account is that antiparasitic chemistry is published and then stalls before development. A phase distribution, set against a commercially developed infection, separates a shortage of potent published compounds from a shortage of compounds that anyone took into the clinic. This brief is not a country-level rate. The countries listed are the Latin American endemic setting the question is asked for.

## Pre-registered hypothesis

Among distinct parent compounds with at least one potent reported activity (pchembl_value >= 6) against a Trypanosoma cruzi or Leishmania spp. target in ChEMBL, the proportion that has ever entered clinical development (ChEMBL max_phase >= 1) is LOWER than the corresponding proportion for compounds with potent reported activity against Human immunodeficiency virus 1 targets, a commercially-developed infectious-disease target class. The hypothesis is falsified if the 95% CI of the difference (NTD minus HIV-1) includes or lies above 0.

The comparator, named before the pull, is Human immunodeficiency virus 1. It is an infectious-disease class with a long commercial development history, and its ChEMBL assays mix cell-based and molecular-target formats, which is closer to the antiparasitic corpus than a human kinase or GPCR class would be. The primary number is the difference in clinical-entry proportion, NTD minus HIV-1, in percentage points. Clinical entry means ChEMBL max_phase of at least 1 for any indication. The null is no difference. The rule supports the hypothesis only when the document-cluster bootstrap interval lies entirely below zero and the one-sided document-permutation probability is below 0.05. An interval entirely above zero falsifies it. An interval that includes zero is inconclusive. The last sentence of the hypothesis says an interval that includes zero falsifies the claim; where that sentence and the decision rule disagree, this analysis follows the decision rule. A second, descriptive quantity is the share of clinical-stage compounds with a ChEMBL indication for Chagas disease, American trypanosomiasis or leishmaniasis, versus HIV or AIDS for the comparator.

## Data

ChEMBL release `ChEMBL_37` (release date 2026-05-01), REST base `https://www.ebi.ac.uk/chembl/api/data`. Activities were filtered to a non-null pchembl value of at least 6. No target confidence_score cutoff was applied: whole-organism antiparasitic assays are phenotypic and are legitimately unscored for a molecular target. Compounds are parent molecules (`parent_molecule_chembl_id`, or the molecule id when no parent is recorded). Clinical phase comes from every ChEMBL molecule with max_phase 0.5, 1, 2, 3 or 4; a parent absent from that list is treated as preclinical. The phase value was also copied onto the parent id in the molecule hierarchy, so a salt that carries the phase still marks the parent.

Organism strings came from ChEMBL target search, keeping names that start with Trypanosoma cruzi, Leishmania, or Human immunodeficiency virus 1. Search hits for other organisms were dropped and counted. Activity rows were then pulled by `target_organism` for every retained string.

| Group | Organism | Activity rows | Targets resolved |
| --- | --- | --- | --- |
| NTD | Trypanosoma cruzi | 4931 | 20 |
| NTD | Leishmania | 1 | 2 |
| NTD | Leishmania aethiopica | 7 | 1 |
| NTD | Leishmania amazonensis | 237 | 3 |
| NTD | Leishmania aristidesi | 0 | 1 |
| NTD | Leishmania braziliensis | 46 | 1 |
| NTD | Leishmania chagasi | 12 | 1 |
| NTD | Leishmania donovani | 1461 | 6 |
| NTD | Leishmania donovani (strain BPK282A1) | 0 | 4 |
| NTD | Leishmania donovani donovani | 0 | 2 |
| NTD | Leishmania enriettii | 0 | 1 |
| NTD | Leishmania garnhami | 0 | 1 |
| NTD | Leishmania guyanensis | 1 | 1 |
| NTD | Leishmania infantum | 543 | 5 |
| NTD | Leishmania major | 472 | 15 |
| NTD | Leishmania martiniquensis | 8 | 1 |
| NTD | Leishmania mexicana | 238 | 6 |
| NTD | Leishmania mexicana mexicana | 0 | 1 |
| NTD | Leishmania mexicana venezuelensis | 0 | 1 |
| NTD | Leishmania orientalis | 21 | 1 |
| NTD | Leishmania panamensis | 5 | 1 |
| NTD | Leishmania peruviana | 3 | 1 |
| NTD | Leishmania pifanoi | 3 | 1 |
| NTD | Leishmania sp. | 1 | 1 |
| NTD | Leishmania tarentolae | 5 | 1 |
| NTD | Leishmania tropica | 41 | 1 |
| HIV-1 | Human immunodeficiency virus 1 | 46536 | 24 |
| HIV-1 | Human immunodeficiency virus type 1 (RF/HAT ISOLATE) | 14 | 1 |
| HIV-1 | Human immunodeficiency virus type 1 group M subtype A (isolate U455)(HIV-1) | 0 | 1 |
| HIV-1 | Human immunodeficiency virus type 1 group M subtype B (isolate BH10)(HIV-1) | 0 | 1 |
| HIV-1 | Human immunodeficiency virus type 1 group M subtype B (isolate HXB2)(HIV-1) | 278 | 1 |
| HIV-1 | Human immunodeficiency virus type 1 group M subtype B (isolateARV2/SF2) (HIV-1) | 20 | 1 |
| HIV-1 | Human immunodeficiency virus type 1 group M subtype B (isolateBRU/LAI) (HIV-1) | 36 | 1 |

The NTD set has 5076 parent compounds from 8036 activity rows and 526 primary documents. The HIV-1 set has 19338 parent compounds from 46884 activity rows and 1621 primary documents. 10 compounds sit in both sets. 0 NTD compounds and 0 HIV-1 compounds had no document id and share a single missing-document cluster within their set.

Phase lookup covered 16809 molecule or parent ids. The complement spot check contradicted the preclinical assignment for 0 of 20 sampled compounds that were absent from the phase map. Known medicines: benznidazole is in the NTD compound set; nifurtimox is in the NTD compound set; miltefosine is in the NTD compound set.

Assay types on the NTD compounds: 4352 functional only, 629 binding only, 95 both, 0 neither. HIV-1 compounds: 8628 functional only, 7862 binding only, 2848 both, 0 neither.

Confidence scores describe target assignment, not assay quality. Among joined NTD assays, 1163 of 1335 scored 1 or below and 158 scored 9. Among joined HIV-1 assays, 2766 of 4000 scored 1 or below and 923 scored 9. Sampled flag for HIV-1 assays: true. Sampled flag for NTD assays: false.

ClinicalTrials.gov API v2 supplied the triangulation: interventional registrations with condition queries Chagas Disease, Leishmaniasis and HIV Infections. OpenAlex supplied the related-work list. 6 of 6 DOIs verified, with 0 unchecked.

## Method

Each parent compound is assigned to one cluster, the document with the earliest document year, ties broken by document id. The clinical-entry proportion is the number of compounds with max_phase of at least 1 divided by the number of compounds. The primary interval resamples documents with replacement, independently in each set, 10000 times at seed 0, and takes the 2.5 and 97.5 percentiles of the difference in proportions. If that percentile interval missed the point estimate, it was widened just enough to include the estimate. That widening was applied to the primary difference in 0 interval. The permutation test reassigns document-level (clinical count, size) pairs between the two sets, keeping the number of documents per set fixed, 10000 times, and reports a one-sided probability for a difference at least as low as observed, with the (hits + 1) / (permutations + 1) correction. The same permutations also yield a one-sided probability for a difference at least as high as observed. That upper-tail probability is descriptive and does not enter the decision rule. Marginal phase shares use the same document bootstrap. Wilson intervals are stored beside them and are used only when the bootstrap distribution is a point mass. Wilson intervals treat compounds as independent, so they are not the decision interval.

The phase buckets follow the pre-registration: preclinical (no phase or phase 0), 0.5 through phase 1, phase 2, phase 3, and phase 4. The primary numerator is still max_phase of at least 1, so a phase of 0.5 alone is not clinical entry. There are 0 such NTD compounds and 0 HIV-1 compounds.

Sensitivity analyses on the clinical-entry difference are scored only by whether the interval lies entirely below zero: potency cutoff 7; binding assays only; functional assays only; removal of frequent hitters (more than 10 distinct targets at pchembl 6, screened on the first 120 clinical-stage compounds in ChEMBL-id order in each set); dropping the document that contributes the most distinct compounds in each set. An interval entirely above zero fails that support check. The trial check holds only when the count of distinct drug or biological intervention names for Chagas disease plus leishmaniasis is under half the HIV count (ratio below 0.5). Two further checks are reported and do not enter the decision rule: a year-block bootstrap that resamples the calendar year of the primary document, and a cut that removes every compound with max_phase of 4 or higher.

## Results

The pre-registered hypothesis is falsified: the interval lies entirely above zero, so the NTD clinical-entry proportion is higher than the HIV-1 proportion.

The primary difference, NTD minus HIV-1, is 0.70 percentage points (interval 0.17 to 1.41). The NTD clinical-entry share is 1.42% (72/5076 compounds). The HIV-1 share is 0.72% (139/19338). The one-sided permutation probability for a difference at least as low as observed is 0.9996. The one-sided permutation probability for a difference at least as high as observed is 0.0005; it is descriptive and is not part of the decision rule. The ratio of the two proportions is 1.973.

| Bucket | NTD n | NTD % | NTD interval | HIV-1 n | HIV-1 % | HIV-1 interval |
| --- | --- | --- | --- | --- | --- | --- |
| 0 preclinical | 5004 | 98.58 | 97.89 to 99.09 | 19199 | 99.28 | 99.12 to 99.42 |
| 0.5-1 | 2 | 0.04 | 0.00 to 0.11 | 10 | 0.05 | 0.02 to 0.09 |
| 2 | 18 | 0.35 | 0.20 to 0.57 | 48 | 0.25 | 0.18 to 0.33 |
| 3 | 8 | 0.16 | 0.04 to 0.30 | 17 | 0.09 | 0.05 to 0.13 |
| 4 approved | 44 | 0.87 | 0.49 to 1.39 | 64 | 0.33 | 0.24 to 0.44 |

Intervals in the table are the reported 95% intervals on the percent of compounds in that bucket.

Among clinical-stage NTD compounds, 20.83% (15/72, interval 12.35 to 31.48) have a Chagas, American trypanosomiasis or leishmaniasis indication. Among clinical-stage HIV-1 compounds, 57.55% (80/139, interval 48.15 to 67.23) have an HIV or AIDS indication. As a share of every potent compound, the on-disease clinical yield is 0.30% for the NTD set and 0.41% for HIV-1. Indication rows that mentioned only African trypanosomiasis were not counted as on-disease; 20 indication molecule ids were in that excluded class. This secondary contrast was pre-registered as a description and was not given a decision rule.

![Phase distribution](figures/fig1_phase_distribution.png)

![Difference across analyses](figures/fig2_difference_forest.png)

![On-disease clinical compounds](figures/fig3_on_disease.png)

![Trial-name triangulation](figures/fig4_trials_triangulation.png)

## Sensitivity & triangulation

- **S1 potency threshold: pchembl >= 7.** NTD 1.79% (33/1845) versus HIV-1 0.81% (109/13536); difference 0.98 percentage points (interval 0.15 to 2.28). The interval lies entirely above zero, so this check did not hold.
- **S2 assay mix: binding assays only (assay_type B).** NTD 1.93% (14/724) versus HIV-1 0.73% (78/10710); difference 1.21 percentage points (interval 0.15 to 2.52). The interval lies entirely above zero, so this check did not hold.
- **S2 assay mix: functional assays only (assay_type F).** NTD 1.35% (60/4447) versus HIV-1 0.99% (114/11476); difference 0.36 percentage points (interval -0.24 to 1.18). The interval includes zero, so this check did not hold.
- **S3 promiscuity: frequent hitters removed.** Screened 72 of 72 clinical NTD compounds and 120 of 139 clinical HIV-1 compounds; flagged 36 and 40 with more than 10 targets; truncated lookups left unresolved 0 and 0. Flagged compounds were removed from the numerator and the denominator. Unresolved compounds were kept. NTD 0.71% (36/5040) versus HIV-1 0.51% (99/19298); difference 0.20 percentage points (interval -0.12 to 0.60). The interval includes zero, so this check did not hold.
- **S4 dominant-document exclusion.** Document CHEMBL1862790 has activity rows for 611 NTD compounds; dropping those rows removes 489 NTD compounds that have no remaining row and leaves 4587 (72 clinical). Document CHEMBL5725834 has activity rows for 302 HIV-1 compounds; dropping those rows removes 302 HIV-1 compounds and leaves 19036 (139 clinical). NTD 1.57% (72/4587) versus HIV-1 0.73% (139/19036); difference 0.84 percentage points (interval 0.26 to 1.53). The interval lies entirely above zero, so this check did not hold.
- **S5 triangulation against ClinicalTrials.gov.** Chagas disease plus leishmaniasis: 194 distinct drug or biological intervention names across 220 interventional registrations; HIV infection: 4854 names across 8215 registrations; ratio 0.040. The NTD name count is under the ratio cutoff of 0.5.
- **Additional: year-block bootstrap of the primary difference.** Resampled 31 NTD publication years and 39 HIV-1 publication years. 1499 NTD compounds had no document year and 1 HIV-1 compound had no document year. Each of those groups is one cluster in its set. The point estimate matches the primary contrast; only the resampling unit changes. NTD 1.42% (72/5076) versus HIV-1 0.72% (139/19338); difference 0.70 percentage points (interval 0.27 to 1.43). The interval lies entirely above zero, so this check did not hold.
- **Additional: compounds with max_phase 4 removed.** Removed 44 NTD compounds and 64 HIV-1 compounds with max_phase of 4 or higher, then recomputed clinical entry on the compounds that remain. This cut is not part of the pre-registered decision rule. NTD 0.56% (28/5032) versus HIV-1 0.39% (75/19274); difference 0.17 percentage points (interval -0.07 to 0.45). The interval includes zero, so this check did not hold.
Checks that did not hold are marked in the sentences above and are not treated as support.

Of 5 pre-registered ChEMBL difference checks, 0 have an interval entirely below zero, 3 lie entirely above zero, and 2 include zero. Of 2 additional checks, 0 lie entirely below zero, 1 lies entirely above zero, and 1 includes zero. An interval entirely below zero is the only result counted as support for the pre-registered hypothesis.

The largest primary-document cluster in the NTD set is CHEMBL1862790 with 489 compounds (9.63% of the NTD set). The largest primary-document cluster in the HIV-1 set is CHEMBL5725834 with 302 compounds (1.56% of the HIV-1 set). A primary-document cluster counts compounds assigned to that document. A document can also contribute rows for compounds whose earliest document is a different one, which is why the dominant-document exclusion names a larger row count than the number of compounds it removes.

## Limitations

- ChEMBL max_phase is the highest phase a compound reached for any indication, not for Chagas disease or leishmaniasis. The NTD clinical-entry proportion is an upper bound on disease-specific progress, and the primary comparison is biased toward no difference. The indication-matched secondary quantity is the check on that bias.
- Counts are counts of curated ChEMBL records. The database holds published activity, so negative results are largely missing, and the NTD and HIV-1 corpora were built by different communities. This is not a causal estimate of development funding.
- Compounds were not filtered on target confidence_score. A score of 1 means the assay was never assigned to a molecular target, which is the correct code for a whole-organism phenotypic screen, not a mark of bad data. Applying a score of at least 8 would have deleted that phenotypic corpus.
- The complement assumption (absence from the clinical-phase molecule list means preclinical) was spot-checked on 20 compounds and contradicted for 0. Phase was copied from salts onto parent ids, but a clinical compound whose phase lives on an unlinked id would still be counted as preclinical.
- The frequent-hitter screen covered at most 120 clinical-stage compounds per set, in ChEMBL-id order, and removed flagged compounds from both the numerator and the denominator. Preclinical frequent hitters stayed in the denominator. Truncated target lists were not treated as clean.
- 10 parent compounds are in both sets and are counted in both proportions, so the sets are not independent. The document bootstrap resamples the sets separately and does not model that overlap.
- ClinicalTrials.gov intervention names are free text. Distinct-name counts over-count one drug written two ways and miss trials that exist only in ReBEC or WHO ICTRP. Registration counts are counts of registrations.
- A phenotypic screen of an existing drug library marks approved medicines as NTD-active and inflates max_phase. That is a property of the published corpus, not evidence that those medicines were developed for the parasite.
- Support for a lower NTD clinical-entry rate did not hold in any pre-registered ChEMBL difference check. The sensitivity section counts how many of those intervals lie above zero and how many include zero.
- After compounds at max_phase 4 are removed, the difference in clinical-entry proportion has an interval that includes zero. The falsifying primary result is then not evidence that non-approved compounds active on these parasites reach the clinic more often than non-approved HIV-1 compounds.
- 1499 NTD compounds and 1 HIV-1 compound have no document year, so the year-block bootstrap places each of those groups in a single cluster.

## Related work

- Jean‐Robert Ioset, Chatelain (2011). Drug discovery and development for neglected diseases: the DNDi model. DOI `10.2147/dddt.s16381`. Describes the DNDi product-development partnership, built because commercial development does not follow neglected-disease chemistry.
- Irene Roquero, Juan Cantizani, Ignacio Cotillo, M. Pilar Manzano (2019). Novel chemical starting points for drug discovery in leishmaniasis and Chagas disease. DOI `10.1016/j.ijpddr.2019.05.002`. Reports phenotypic-screen starting points for leishmaniasis and Chagas disease, the kind of chemistry this ChEMBL cohort counts.
- Manu De Rycker, Beatriz Baragaña, Suzanne Duce, Ian Hugh Gilbert (2018). Challenges and recent progress in drug discovery for tropical diseases. DOI `10.1038/s41586-018-0327-4`. Reviews why tropical-disease drug discovery stalls between a chemical starting point and a medicine, the claim tested here.
- Bernard Pécoul (2004). New Drugs for Neglected Diseases: From Pipeline to Patients. DOI `10.1371/journal.pmed.0010006`. States the neglected-disease pipeline gap from discovery through to patients, which this brief measures against an HIV-1 comparator.
- Mark C. Field, David Horn, Alan H. Fairlamb, Michael A. J. Ferguson (2017). Anti-trypanosomatid drug discovery: an ongoing challenge and a continuing need. DOI `10.1038/nrmicro.2016.193`. Argues that anti-trypanosomatid chemistry exists and that clinical translation remains the scarce step.
- Jadel Muller Kratz, Karolina Ribeiro Gonçalves, Lavínia Maria Dal’Mas Romera, Carolina Borsoi Moraes (2022). The translational challenge in Chagas disease drug development. DOI `10.1590/0074-02760200501`. A Latin American account of the translational bottleneck specific to Chagas disease drug development.

The papers argue that clinical translation is the scarce step. On the pre-registered any-indication endpoint this comparison conflicts with a simple reading of that claim, because the NTD clinical-entry proportion is not lower. The indication-matched secondary quantity is the relevant description of development for the disease itself.

## What would change our mind

An interval for the primary difference that included zero, or a lower-tail permutation probability at or above 0.05 when the interval lies below zero, would withdraw support for the pre-registered hypothesis. The approved-compound cut already has an interval that includes zero, so records at max_phase 4 carry the falsifying difference. That withdraws a reading of the primary difference as progress of antiparasitic series. The pre-registered decision remains the document-level comparison. A year-block interval that included zero would mean the document-level falsification does not survive treating a publication year as the dependent unit. A disease-specific phase, recorded for every compound rather than only those with a drug_indication row, that showed the on-disease clinical yield of the NTD set matching HIV-1 would also withdraw the development-bottleneck reading. The trial-name count is a registry census with free-text names; a curated ingredient list from WHO ICTRP that reversed the gap would withdraw the triangulation, not automatically the ChEMBL comparison.

## Next steps

Separate repurposing-library screens from de novo antiparasitic series, using approval year against the first antiparasitic document year. Repeat the same pre-registered contrast for Plasmodium once that corpus is pulled in full. Add ReBEC and WHO ICTRP when a public API exists, and collapse trial intervention strings to ingredients before counting them.

## Revision notes

A clean re-run wrote the result and then exited, because validation looks for the pre-registration beside the output file and a fresh output directory does not contain it. The script now copies the existing pre-registration into the output directory before validation. That file was not edited, and this revision does not add a pre-registration after the fact. The decision interval is still the document-cluster bootstrap. The lower-tail permutation probability is unchanged in definition; the upper tail is reported beside it so a probability near one is not read as evidence of no difference. The dominant-document note now separates compounds that have a row in the dropped document from compounds removed when those rows are dropped. Two checks that are not in the decision rule were added: a year-block bootstrap, and a cut that removes compounds at max_phase 4. Wilson intervals remain a fallback only when a document bootstrap has no width.
