# Is neglected-disease chemistry exploring new scaffolds or recycling old ones?

## Question

Across 2005-2025, has the rate at which antiparasitic bioactivity papers introduce previously unseen
Bemis-Murcko scaffolds risen, fallen or stayed flat, relative to the same measure in a
commercially-developed comparator target class?

## Why it matters for Latin America

*Trypanosoma cruzi* causes Chagas disease, endemic across seventeen Latin American countries, with two
drugs in use and both from the 1970s. Scaffold novelty is a measure of whether a field is still exploring
chemical space or converging on a narrow set of chemotypes. If neglected-disease chemistry were recycling
scaffolds while commercially-developed fields explored new ones, that would point at screening-library
access — what compounds regional groups can physically obtain and test — rather than scientific interest
as the binding constraint. The direction of that comparison changes what a funder should buy: compound
collections and screening access, or more projects.

The series below is dated ChEMBL documents for one organism and three kinases. It is the paper-and-patent
record that carries a document year, and the 2016 comparator year is mostly patents. It is not a census of
compounds screened against *T. cruzi*.

## Pre-registered hypothesis

Pre-registered in `prereg.json` before any analysis code was written (SHA-256 stamped in
`result.json.capsule.prereg_sha256`): the per-year scaffold novelty rate of *T. cruzi* antiparasitic
papers has **declined relative to** a comparator arm of three human protein kinases (CDK2 CHEMBL301,
ABL1 CHEMBL1862, PIM1 CHEMBL2147). The pre-registered statistic is the Theil-Sen slope of
`D(t) = novelty_antiparasitic(t) - novelty_comparator(t)`, and the decision rule is a 95% year-block
bootstrap interval on that slope. A negative interval that excludes zero would have supported the
directional hypothesis. An interval that excludes zero on the positive side is divergence in the other
direction. An interval that contains zero is no detectable divergence.

**The pre-registered directional hypothesis (decline relative to the comparator) was falsified** on the
dated-document series: the full-window gap slope is positive and its interval excludes zero. **Status is
inconclusive for the paper-focused question** because the PUBLICATION-only gap slope has a 95% interval
that includes zero. The slope is the pre-registered decision-rule number. It is a linear summary of a
level shift between 2005-2016 and 2017-2025, not a constant rate inside either window. The early/late cut
was chosen after seeing a comparator scaffold flood in 2016. A future replication should pre-register mean
`D(2017-2025)` minus mean `D(2005-2016)` on `doc_type = PUBLICATION`, with a 95% interval from
resampling years inside each window, as the confirmatory level-shift test.

## Data

ChEMBL REST activity endpoint, restricted to rows carrying a `pchembl_value` so that IC50, Ki and EC50 sit
on a comparable -log10(M) scale, partitioned into one query per document year 2005-2025 plus a single
pre-2005 burn-in query that seeds each arm's prior scaffold set. The antiparasitic arm is
`target_organism=Trypanosoma cruzi`. The comparator arm is `target_chembl_id__in` over CDK2, ABL1 and PIM1.
`assay_type` is not restricted inside an arm.

The primary series uses 11048 dated antiparasitic activity rows and 16630 dated comparator rows
(27678 in total), covering 7399 and 9542 distinct molecules and 3242 and 3786 distinct Bemis-Murcko
scaffolds. RDKit failed to parse 0 SMILES in either arm. 70 antiparasitic molecules are acyclic and have
no Murcko scaffold (0 in the comparator arm); they are left out of scaffold counts. Summing the annual
scaffold denominators gives 3551 antiparasitic and 4598 comparator scaffold-year observations. Those sums
are not the sample size of any interval below.

Of 44789 pChEMBL-valued *T. cruzi* activity rows, 33737 have no document year. Of 17823 pChEMBL-valued
comparator kinase rows, 1186 have no document year. The activity payload has no deposition timestamp, so
those deposited screening sets stay off the year axis. Every rate below is a rate among dated documents
(24.68% of the antiparasitic pChEMBL record on the year axis against 93.35% of the comparator record;
see `provenance.dated_share_of_pchembl_rows`).

The original activity field projection returned a null `target_chembl_id` on 8166 comparator rows, in
blocks of whole pages, including every row in several years. A second pull of the same comparator query,
with `assay_chembl_id` added to the field list, returned 0 null targets. The molecule-year sets match:
10987 of 10987 primary comparator molecule-years are in the re-fetch. Kinase attribution and assay
confidence use the re-fetch. The primary novelty curves stay on the original rows.

On that re-fetch, 1363 of 1363 comparator assay ids joined. Of 16637 activity rows, 6862 have
`confidence_score` 9 and 9775 have `confidence_score` 8 (share at 9: 0.4125). Score 9 is a direct
single-protein assignment and score 8 a homologous one. The pre-registered data plan described the three
kinases as confidence 9; the assays are mixed. The primary series was not re-filtered on the score.
16582 of the repaired comparator rows are assay type B. The *T. cruzi* arm is whole-organism phenotypic
data. `confidence_score` is a target-assignment score, and it was not used to drop those rows.

Document records for the 1412 documents in either arm resolve to 1314 PUBLICATION, 88 PATENT and 10
DATASET. Triangulation counts come from Europe PMC (`SRC:MED`). Related work comes from OpenAlex.

## Method

For each arm *a* and year *t*, novelty is the share of that year's distinct scaffolds that appear in no
earlier year of the same arm, including the pre-2005 burn-in in the prior. The pre-registered primary
statistic is the Theil-Sen slope of the gap `D(t)`, over 21 annual points, with a year-block bootstrap
(10000 resamples, seed 20261016). Means of annual rates use the same seed and resample years, so their
`n` is the number of years.

Within-year bands on the novelty curves resample documents, with the prior scaffold set held fixed
(1000 resamples). They are descriptive only: a distinct-scaffold novelty rate does not support a valid
percentile bootstrap on the cumulative statistic, so the bands show document-cluster uncertainty with the
prior held fixed. Scaffolds that share a paper are one cluster.

The pre-registered slope uses `biotech.stats.block_bootstrap_slope`, which resamples years independently.
Lag-1 autocorrelation of the 21 annual gaps is 0.4704. A circular moving-block Theil-Sen bootstrap
(10000 resamples, seed 20261016) gives 95% intervals [0.1509, 2.3694] at block length 3 (excludes zero),
[-0.0523, 2.3702] at length 4 (includes zero), and [-0.1835, 2.437] at length 5 (includes zero).

The post-hoc window cut, fixed after the series was inspected, puts 2005-2016 in the early window
(12 years, including the flood year) and 2017-2025 in the late window (9 years). The late-minus-early
contrast resamples years inside each window.

## Results

The pre-registered Theil-Sen slope of `D(t)` is 1.0703 percentage points per year (95% CI [0.1879, 2.1001],
n = 21). The year-resample interval excludes zero on the dated-document series (patents included). On
PUBLICATION documents only, the same slope is 0.7827 pp/yr (95% CI [-0.1816, 1.5826], n = 21); that
interval includes zero, which is why **status is inconclusive** for the paper-focused wording of the
question.

The paper-only late-minus-early level contrast is 9.0891 percentage points (95% CI [-0.8903, 19.3679],
n = 21 years resampled within windows). The all-document post-hoc contrast is 18.4061 percentage points
(95% CI [10.1117, 27.2544]). The late-window mean gap is 19.8249 percentage points (95% CI [12.8447,
27.8549], n = 9 years). The early-window mean gap is 1.4188 percentage points (95% CI [-2.3056, 5.7957],
n = 12 years); that interval includes zero. The full-window mean gap is 9.3071 percentage points (95% CI
[4.0431, 15.2854], n = 21 years).

Inside
2005-2016 the gap slope is -0.2550 pp/yr (95% CI [-2.2176, 0.9360], n = 12). Inside 2017-2025 it is
-0.9884 pp/yr (95% CI [-5.3378, 4.6202], n = 9). Both intervals include zero, and both point estimates are
negative. The positive full-window slope does not persist inside either window. Leave-one-year-out slopes,
which drop a year from the fit and leave its scaffolds in the prior, stay positive: the minimum is 0.7873
pp/yr when 2025 is omitted, and the maximum is 1.2619 pp/yr when 2005 is omitted.

The antiparasitic arm is flat across the full window. Mean annual novelty is 84.6905 on the 0-100 scale
(95% CI [82.2403, 86.9685], n = 21 years). The slope is -0.1657 pp/yr (95% CI [-0.734, 0.258]). The
early-window mean is 86.7683 (95% CI [83.8129, 89.3387], n = 12) and the late-window mean is 81.92
(95% CI [78.5125, 85.1465], n = 9).

The comparator full-window mean is 75.3834 (95% CI [69.0022, 81.2012], n = 21). The early-window mean is
85.3496 (95% CI [82.0058, 88.4726], n = 12) and the late-window mean is 62.0951 (95% CI [54.6755, 68.8754],
n = 9). The full-window comparator slope is -1.1287 pp/yr (95% CI [-2.105, -0.1167]). That interval
excludes zero. It is the step from the early level to the late level. Inside 2005-2016 the comparator
novelty slope is 1.0334 pp/yr (95% CI [0.2300, 1.9870]), and that interval excludes zero. Inside
2017-2025 the comparator slope is 1.4514 pp/yr (95% CI [-2.9395, 6.5785]), and that interval includes
zero. The antiparasitic within-window slopes are 0.5946 pp/yr (95% CI [-0.3092, 1.6833]) and 0.6252
pp/yr (95% CI [-0.8225, 2.7338]); both include zero.

So the dated comparator record sits lower after 2016, while the dated *T. cruzi* record stays near 85
on the 0-100 scale. The full-window lines do not describe the path inside either window.

The comparator denominator makes the step concrete:

| Year | *T. cruzi* scaffolds | *T. cruzi* novelty | Kinase scaffolds | Kinase new | Kinase molecules | Kinase novelty | Gap (pp) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2015 | 176 | 92.0455 | 233 | 210 | 640 | 90.1288 | 1.9167 |
| 2016 | 196 | 88.2653 | 849 | 766 | 2388 | 90.2238 | -1.9585 |
| 2017 | 262 | 85.1145 | 289 | 180 | 423 | 62.2837 | 22.8308 |
| 2018 | 253 | 80.2372 | 141 | 62 | 363 | 43.9716 | 36.2655 |

In 2016 the comparator contributes 849 scaffolds from 2388 molecules in 52 documents, against 233
scaffolds in 2015. The gap in 2016 itself is -1.9585 percentage points: that year's scaffolds were mostly
new to the arm (766 of 849; 83 had been seen before 2016). In 2017, of 289 scaffolds, 180 were new, 7
were first seen in 2016, and 102 were first seen before 2016 (novelty 62.2837). In 2018, of 141 scaffolds,
62 were new, 52 were first seen in 2016, 25 were first seen before 2016, and 2 were first seen in 2017
(novelty 43.9716). In 2025 the comparator novelty is 45.7143 on 35 scaffolds from 41 molecules (16 of them
new), and the gap is 41.7857 percentage points. The late-window mean therefore rests in part on small
denominators; the year-resample interval is the uncertainty attached to it.

Of the 2388 comparator molecules in 2016, 2173 appear in a patent, 233 appear in a publication, and 2155
are patent-only. Patent documents contribute 730 scaffolds and publications 130 (a scaffold can sit in
both). The largest document, CHEMBL3886836, is a patent with 429 of 2388 molecules (share 0.1796). The
*T. cruzi* arm in 2016 is 444 molecules in publications and 4 in patents, with 0 patent-only molecules.
On the re-fetch, 2016 comparator molecules split as 1792 PIM1, 500 ABL1 and 118 CDK2 (a molecule can hit
more than one target), with 680, 135 and 52 scaffolds respectively.

Removing 2016 from both arms, so those scaffolds are neither in that year's rate nor in the later prior,
leaves a gap slope of 0.8897 pp/yr (95% CI [0.1509, 1.8166], n = 20 years). The interval still excludes
zero. Dropping the single largest document in each arm-year, which removes only 429 of the 2388 molecules
in the flood year, leaves 1.1446 pp/yr (95% CI [0.4657, 2.2708]). Restricting both arms to `doc_type = PUBLICATION` leaves a slope of 0.7827 pp/yr (95% CI [-0.1816, 1.5826],
n = 21). That interval includes zero.

Restricting the comparator to assay `confidence_score` 9 on the repaired pull (6862 of 16637 rows;
antiparasitic arm unchanged) leaves a gap slope of 0.9267 pp/yr (95% CI [0.3218, 1.8594], n = 21) and a
late-minus-early level shift of 13.796 percentage points (95% CI [6.2179, 22.897]). In 2016 the repaired
pull has 5111 rows at score 8 and 282 at score 9 (all Homo sapiens). The 2016 patent flood is therefore
not only homologous-assignment noise; score-9 novelty in 2016 is 89.2308% on 130 scaffolds against 90.2238%
on 849 scaffolds in the pooled primary arm.

Split by kinase, using the repaired target ids, the gap slope is 1.1862 pp/yr against CDK2 alone
(95% CI [0.4845, 2.1267], n = 21; 3042 activity rows, 2267 molecules), 0.7289 pp/yr against ABL1 alone
(95% CI [-0.3989, 1.9096], n = 21; 6077 rows, 2911 molecules), and 1.2431 pp/yr against PIM1 alone
(95% CI [0.0249, 3.4068], n = 20; 7518 rows, 4484 molecules). The CDK2 and PIM1 intervals exclude zero.
The ABL1 interval includes zero. PIM1 carries 1792 of the 2016 comparator molecules.

## Sensitivity & triangulation

Pre-registered sensitivities use **interval exclusion of zero** with the same sign as the primary slope.
Two of four hold: drop-largest-document and rarefied. Generic scaffolds do not (0.5662 pp/yr, 95% CI
[-0.5718, 1.3148]). Europe PMC triangulation does not: Spearman rho = 0.3746 has a year-resample 95% CI
[-0.0683, 0.7057] that includes zero. No second source estimates scaffold novelty.

| Variant | Slope (pp/yr) | 95% CI | Interval excludes zero |
|---|---:|---|---|
| Primary (atom-typed Murcko) | 1.0703 | [0.1879, 2.1001] | yes |
| Generic carbon-skeleton scaffolds | 0.5662 | [-0.5718, 1.3148] | no |
| Drop largest document per arm-year | 1.1446 | [0.4657, 2.2708] | yes |
| Rarefied to equal molecule counts (25 repeats) | 0.9295 | [0.2277, 1.9330] | yes |

The generic-scaffold interval includes zero. Dropping one document per arm-year (22 antiparasitic and 22
comparator arm-years) and rarefying to equal molecule counts both keep an interval that excludes zero.
Neither of those two removes the 2016 patent block as a class.

Europe PMC is a volume check only (rho = 0.3746, p = 0.09432, 95% CI [-0.0683, 0.7057], n = 21 years).

Post-hoc checks, which were not in `prereg.json`:

- The late-minus-early mean gap interval excludes zero (18.4061, CI [10.1117, 27.2544]). The cut was
  chosen after seeing 2016.
- The positive full-window slope does not persist inside 2005-2016 or inside 2017-2025. Both within-window
  gap slopes are negative and both intervals include zero.
- Dropping 2016 from the history leaves an interval that excludes zero (0.8897, CI [0.1509, 1.8166]).
- Publications only: slope interval includes zero (0.7827, CI [-0.1816, 1.5826]); paper-only late-minus-early
  9.0891 pp (CI [-0.8903, 19.3679]) also includes zero.
- Comparator confidence_score 9 only: slope 0.9267 (CI [0.3218, 1.8594]); late-minus-early 13.796 pp
  (CI [6.2179, 22.897]).
- CDK2-only and PIM1-only intervals exclude zero. The ABL1-only interval does not.
- Every leave-one-year-out slope is positive. That check leaves the omitted year's scaffolds in the prior.

## Limitations

- 33737 of 44789 pChEMBL *T. cruzi* rows have no document year and no deposition timestamp in the activity
  payload. The rates describe dated documents. They do not describe the deposited screening sets, which
  hold a large share of the rows.
- The primary series includes patents. In 2016 the comparator arm is 2155 patent-only molecules out of
  2388. The publication-only slope interval includes zero.
- The early/late cut was chosen after inspecting the series. The level-shift interval is descriptive.
  The pre-registered object remains the full-window slope.
- Novelty is relative to the prior content of the same ChEMBL arm. A scaffold known from another disease
  area counts as new here.
- The comparator is three kinases. ABL1 alone does not yield an interval that excludes zero. Kinase
  programmes are one corner of commercial medicinal chemistry.
- 9775 of 16637 repaired comparator rows have assay `confidence_score` 8 and 6862 have score 9. The
  primary series was not restricted to score 9. The *T. cruzi* arm is whole-organism phenotypic data, and
  `confidence_score` was not applied to it.
- Assay format differs between a whole-cell antiparasitic screen and a kinase binding assay (16582 of
  16637 repaired comparator rows are type B). `assay_type` is pooled inside each arm. pChEMBL puts
  potencies on one scale and does not make the readouts the same measurement.
- Bemis-Murcko strips side chains, so one scaffold can group compounds with unrelated pharmacology.
- With 21 annual points, a block-bootstrap interval on a Theil-Sen slope is noisy. The within-year bands
  hold the prior scaffold set fixed, so they do not carry uncertainty about what was already known.
  The 2025 comparator rate is 16 new scaffolds out of 35.
- The original field projection nulled `target_chembl_id` on 8166 comparator rows. Attribution uses the
  re-fetch, which matches the primary molecule-year set (10987 of 10987).
- No identifier cross-mapping was attempted. Parse failures are 0 in both arms.
- Europe PMC does not check scaffold novelty.

## Related work

- Zdrazil et al. 2023, *The ChEMBL Database in 2023: a drug discovery platform spanning multiple
  bioactivity data types and time periods* —
  [10.1093/nar/gkad1004](https://doi.org/10.1093/nar/gkad1004). Describes the deposition model this
  analysis uses: journal articles and patents carry a document year, and many screening deposits do not.
- Van Voorhis et al. 2016, *Open Source Drug Discovery with the Malaria Box Compound Collection for
  Neglected Diseases and Beyond* —
  [10.1371/journal.ppat.1005763](https://doi.org/10.1371/journal.ppat.1005763). Reports open-library
  screening against neglected-disease pathogens, the library-access route in the motivating hypothesis.
  It is not a scaffold-novelty time series.
- Lenselink et al. 2017, *Beyond the hype: deep neural networks outperform established methods using a
  ChEMBL bioactivity benchmark set* —
  [10.1186/s13321-017-0232-0](https://doi.org/10.1186/s13321-017-0232-0). A neural-net versus classical
  QSAR benchmark on a ChEMBL set. Cited because those benchmarks are where temporal and scaffold leakage
  matter. It is not a method for a per-year novelty rate, and it does not justify the time axis.
- Cheuka et al. 2016, *The Role of Natural Products in Drug Discovery and Development against Neglected
  Tropical Diseases* —
  [10.3390/molecules22010058](https://doi.org/10.3390/molecules22010058). Reviews natural-product starting
  points against neglected tropical diseases, context for chemotypes that are new inside a ChEMBL arm.
- Moraes et al. 2014, *Nitroheterocyclic compounds are more efficacious than CYP51 inhibitors against
  Trypanosoma cruzi* —
  [10.1038/srep04703](https://doi.org/10.1038/srep04703). One phenotypic *T. cruzi* paper. The dated arm
  has on the order of 10 to 42 documents a year; this paper is not the bulk of it.
- Williams et al. 2015, *Cheaper faster drug development validated by the repositioning of drugs against
  neglected tropical diseases* —
  [10.1098/rsif.2014.1289](https://doi.org/10.1098/rsif.2014.1289). Argues for repositioning as a cheaper
  path than de novo discovery, the alternative to the novel-scaffold exploration measured here.

## What would change our mind

- A pre-registered late-minus-early contrast whose year-resample interval included zero.
- A publication-only analysis whose interval excluded zero in the other direction, or a patent-excluded
  level contrast that sat near the early-window gap. The publication-only slope interval already includes
  zero, which is why the paper-only claim is weaker than the dated-document claim.
- A comparator drawn from several target families, rather than CDK2, ABL1 and PIM1, with a flat gap.
  ABL1 alone already has an interval that includes zero.
- A deposition year for the 33737 undated *T. cruzi* rows. Those deposits are large enough to move the
  antiparasitic rate if they could be placed on the axis.
- Evidence that high antiparasitic novelty is a string of one-off series that are never followed up.
  That would keep the rate and change what it means.

## Next steps

- Pre-register the late-minus-early contrast, separately for all dated documents and for
  `doc_type = PUBLICATION`, and treat that interval as the confirmatory test of the level shift.
- Measure follow-up depth: how many scaffolds introduced in year *t* reappear in a later year of the same
  arm.
- Repeat the publication-only series for *Leishmania* and *Plasmodium*, and for a non-kinase comparator.
- The screening-library explanation needs a compound-collection catalogue. That API is not available here.

## Revision notes

Second revision after `review.json` and `review2.json`. `prereg.json` unchanged.

- `key_findings[0]` is now the pre-registered full-window slope; the PUBLICATION-only late-minus-early
  contrast (9.0891 pp, 95% CI [-0.8903, 19.3679]) is `key_findings[1]`.
- `status` set to **inconclusive** because the paper-only slope interval includes zero.
- Comparator undated counts (1186 of 17823) stored beside 33737 of 44789 for *T. cruzi*.
- Circular moving-block slope intervals (block lengths 3, 4, 5) and lag-1 gap autocorrelation 0.4704 in
  `provenance`.
- `confidence_score` 9 comparator sensitivity (slope and late-minus-early intervals) and 2016 row split
  (5111 score-8 vs 282 score-9 rows).
- Pre-registered sensitivity `holds` flags use interval exclusion; generic and Europe PMC now `holds: false`.
- Fixed `provenance.assay_filters` f-string for null target counts.
- Within-year curve bands described as descriptive only (no valid bootstrap on distinct-scaffold rates).

---

Confidence: 0.35. Pre-registered dated-document slope and post-hoc all-document level shift intervals
exclude zero; publication-only slope and paper-only level-shift intervals include zero; moving-block
length 4 and 5 put zero inside the slope interval; comparator is three kinases with mixed confidence;
undated deposits dominate the antiparasitic record; no external novelty series (`provenance.confidence_rule`).
