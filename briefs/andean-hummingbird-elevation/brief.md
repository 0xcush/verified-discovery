# Hummingbird elevations in four Andean countries: the effort denominator moves seven times more than the signal

**Slug:** `andean-hummingbird-elevation` · **Status:** inconclusive · **Confidence:** 0.42 · **Countries:** CO, EC, PE, BO (in practice Colombia)

## Question

Do Trochilidae occurrence records in four Andean countries (CO, EC, PE, BO) show a higher median elevation in
2015–2025 than in 1980–2004, beyond what the change in overall bird sampling elevation explains?

The scope word "Andean" is used for the countries, not for the taxa or the terrain: the pre-registered species
pool is all Trochilidae recorded in those countries, which includes lowland and foothill hermits as well as
montane specialists. The revision reports a montane-only pool separately (below) rather than implying the
original pool was montane.

## Why it matters for Latin America

Upslope range shifts are one of the clearest predicted fingerprints of warming, and in the tropical Andes they
carry mountaintop extinction risk for a hyperdiverse, largely endemic hummingbird fauna that pollinates much of
the montane flora. The region has no standardised long-term bird monitoring network, so if an upslope signal
could be read off aggregated occurrence records it would be extremely cheap continental-scale evidence. The
result below is mostly a warning about how hard that is: the honest answer here is that this particular GBIF
slice cannot settle the question, and the reason is quantitative and reusable.

## Pre-registered hypothesis

`prereg.json` (SHA-256 stamped into `result.json.capsule.prereg_sha256`) states: hummingbird records shifted
upslope *by more than* all non-hummingbird bird records under identical filters. The primary metric was

> **T** = median over species of (median elevation 2015–2025 − median elevation 1980–2004) − (background median
> elevation 2015–2025 − background median elevation 1980–2004), in metres,

with species = GBIF `speciesKey` within Trochilidae having ≥ 30 elevation-bearing records in **both** periods,
and background = all Aves records minus Trochilidae records under identical filters. Decision rule: the 95%
percentile CI of T from a two-level bootstrap (10,000 replicates, seed 20261016) excludes 0.

The pre-registration is unchanged and was not backfilled. Everything introduced after the data were seen —
the exchangeability diagnostic, the elevation-band matching, the montane species pool, the relaxed-threshold
country estimator — is labelled post hoc wherever it appears, and none of it is used to declare the hypothesis
supported.

## Data (with dataset DOIs)

GBIF occurrence **aggregates only** (`occurrence/search` with `limit=0`), no downloads API, no record paging.
Base filter: `country in {CO, EC, PE, BO}`, `hasCoordinate=true`, `hasGeospatialIssue=false`,
`elevation` in [1, 5600] m (`elevation=0` excluded as a placeholder artefact), `year` in 1980–2004 or 2015–2025;
`taxonKey=5289` (Trochilidae) or `taxonKey=212` (Aves). Elevation distributions were obtained as **cumulative
counts**: for X on a 100 m grid, `facet('speciesKey', elevation='1,X', …)` for hummingbirds and
`count(elevation='1,X', …)` for all birds; the curve at X = 5600 is asserted equal to `count(elevation='1,5600')`.
Medians and quartiles are read off the cumulative curve by linear interpolation inside the containing 100 m bin.

- Hummingbird records carrying an elevation: **3,900** of **78,145** in 1980–2004 (**4.99%**) and **40,049** of
  **3,392,133** in 2015–2025 (**1.18%**), i.e. **43,949** elevation-bearing records in total. Both denominators
  are stored in `data.provenance` (`trochilidae_all_records_old`, `trochilidae_all_records_new`).
- Background (non-hummingbird birds with an elevation): **1,199,498** records across the two periods.
- Records entering the primary estimate (the 38 qualifying species, both periods): **28,344**.

Top contributing datasets (all Colombian; GBIF data-use norms):
[10.15472/7raaek](https://doi.org/10.15472/7raaek) (2,812 records),
[10.15472/givtjv](https://doi.org/10.15472/givtjv) (2,342),
[10.15472/2200ee](https://doi.org/10.15472/2200ee) (2,286),
[10.15472/2kn7xi](https://doi.org/10.15472/2kn7xi) (1,396),
[10.15472/k9p5ee](https://doi.org/10.15472/k9p5ee) (1,238),
[10.15472/mmgvtt](https://doi.org/10.15472/mmgvtt) (1,203),
[10.15472/5rp8fn](https://doi.org/10.15472/5rp8fn) (1,042),
[10.15472/dslemn](https://doi.org/10.15472/dslemn) (970).

## Method

Per species and period, the elevation median comes from the interpolated cumulative count curve. Uncertainty
uses a **two-level bootstrap**: species are resampled with replacement, and within each species × period the
binned elevation counts are resampled multinomially, so a median built from 30 records is not treated as exact.
The background median is multinomially resampled the same way. T is the bootstrap distribution of
median(per-species shift) − background shift. Pre-registered secondary: Wilcoxon signed-rank of (per-species
shift − background shift) against 0. Exploratory per-species tests use a two-sided bootstrap-under-null of each
species' own shift against 0, with Benjamini–Hochberg FDR control across all 38 tested species.

Three post-hoc estimators were added to repair specific defects, each reusing the cached counts:

1. **Elevation matching** — restrict both hummingbirds and the background to 1000–3500 m.
2. **Taxonomic matching** — restrict the species pool to species whose pooled-period (1980–2004 plus
   2015–2025) median reported elevation is at least 1000 m. Pooling both eras avoids selecting only on the
   baseline period, but membership is still record-weighted and recent-heavy when n_new ≫ n_old, so it is a
   sensitivity definition rather than an independent montane trait.
3. **Geographic estimability** — repeat the country stratification with the matched estimator and the
   inclusion threshold lowered to 10 records per period, so that Ecuador, Peru and Bolivia can produce an
   interval rather than silently disappearing.

## Results

**The pre-registered decision rule is met and is not interpretable.** T = **+1029.1 m**, 95% CI
**[954.3, 1118.5]**, n = 38 species; bootstrap p < 0.001 and Wilcoxon p < 0.001. No one should believe that
Andean hummingbirds moved a kilometre uphill in three decades, and the reason the number is absurd is visible in
its two components:

| component | 1980–2004 | 2015–2025 | shift (95% CI) |
|---|---|---|---|
| hummingbird species-level median (≥30 rec./period pool) | — | — | **+123.7 m** [48.5, 213.2] |
| hummingbird records, ≥30-species subset (record-weighted median) | 2168.2 m | 2290.5 m | — |
| all elevation-bearing Trochilidae records (record-weighted median) | 1968.1 m | 1794.8 m | **−173.3 m** |
| all other birds, record-weighted median (the effort denominator) | 1391.2 m | 485.8 m | **−905.4 m** [−953.0, 1645.9] |

The denominator's own median **fell by 905 m** while the equal-weight species median rose by 124 m: the ratio of
background movement to that species median is **7.32**, and the two have opposite signs. **All elevation-bearing
hummingbird records** (not only the ≥30-species subset) have a record-weighted median that **fell by 173.3 m**
(1968.1 m → 1794.8 m; Figure 1, teal curves). Figure 1 shows why the effort denominator breaks. Elevation-bearing
**Aves** in 1980–2004 were already **86.39%** `HUMAN_OBSERVATION` and only **8.50%** `PRESERVED_SPECIMEN`; in
2015–2025 **machine observations** are **18.88%** of elevation-bearing Aves records, concentrated below 500 m.
Hummingbird elevation records do flip toward human observation (75% → 91% specimens-to-human), but the grey
background curves are not “mostly specimen-era Andean collecting”. After 2010, elevation-reporting records expand
into the lowlands, so the all-bird curve slides left by a kilometre. Hummingbirds are montane-skewed and cannot
follow that expansion, so subtracting the background imports compositional drift into T. This is a **failure of
exchangeability** (`background_exchangeable = false`, `background_to_signal_ratio = 7.32`), and the brief stays
`inconclusive`. The background interval is a **country-block bootstrap** on the 250 m country grid (four clusters,
not record-level multinomial resampling), and is wide by design.

At the **species level** within the ≥30 pool, the equal-weight median shift is **+123.7 m** [48.5, 213.2]:
**29 of 38** species rose, but this is not the shift of all hummingbird records. **24 of 38** species pass the exploratory BH-FDR q < 0.05 test on their own shift (open grey markers in
Figure 2 are the 14 that do not; bootstrap CIs and permutation p-values can disagree, e.g. *Amazilia tzacatl*). The extremes are
*Ocreatus underwoodii* at **+449.6 m** [359.3, 532.9] and *Eutoxeres aquila* at **−364.1 m** [−611.9, −106.5]
(Figure 2). This per-species spread is itself an argument against reading any single pooled number as a climate
fingerprint.

**Post-hoc repairs, and why they do not rescue the hypothesis.** Matching on elevation (both groups restricted
to 1000–3500 m) gives a well-behaved denominator — the background shift becomes **+75.9 m**, a ratio of 0.43 to
the signal — and an excess shift of **T = +101.1 m** [19.3, 157.5] on 26 species and 17,647 records
(Wilcoxon p = 0.014). Dropping the 9 lowland/foothill species from the pool as well leaves **+96.1 m**
[13.4, 158.0] on 25 montane species and 17,412 records (Wilcoxon p = 0.0203), so the lowland taxa were not
driving it. **But this estimate is fragile in the ways that matter**: holding evidence class constant (`PRESERVED_SPECIMEN`
only, same band and montane pool) flips the sign to **−59.5 m** [−123.0, 72.4] on 13 species. **Lowering the
inclusion threshold** from 30 to 10 records per period shrinks pooled band-matched T from **+101.1 m** to
**+34.5 m** [−41.0, 101.9] (53 species). Colombia alone, same 1000–3500 m band at the **pre-registered
threshold 30**, gives **T = +92.0 m** [−3.1, 162.6] (19 species, 16,070 records; species shift +187.5 m,
background +95.5 m) — not centred on zero. The **+3.2 m** [−92.0, 77.9] cell uses threshold **10** and 46
species; geography does not explain the collapse toward zero, threshold relaxation does.

## Sensitivity & triangulation

All six pre-registered sensitivity analyses were run, plus four post-hoc repairs (Figure 3). GBIF has no second
independent source for the same quantity (a national bird-atlas resurvey would be the triangulation this brief
needs and none exists openly for these countries), so the cross-check here is internal: the same estimator under
denominators and species pools that fail in different directions, plus the comparison with published resurveys
in Related work. Confidence is capped accordingly.

| variant | T (95% CI) | n species | holds |
|---|---|---|---|
| Primary (median, ≥ 30 rec./period) | +1029.1 [954.3, 1118.5] | 38 | — |
| Specimens only (`PRESERVED_SPECIMEN`) | +358.2 [200.9, 457.5] | 18 | yes |
| Dominant elevation-bearing dataset removed (10.15472/7raaek; iNat RG is a no-op with elevation) | +1058.3 [985.3, 1161.2] | 38 | yes |
| Recent window 2010–2025 | +977.9 [902.2, 1066.5] | 38 | yes |
| Country stratification, as pre-registered | CO +1117.6 [913.9, 1187.0] only | 25 | **no** |
| Country stratification, matched + threshold 10 | CO +3.2 [−92.0, 77.9]; EC +305.8 [104.1, 410.5] | 46; 1 | **no** |
| Country stratification, matched + threshold 30 (CO only) | CO +92.0 [−3.1, 162.6] | 19 | — |
| Band-matched, threshold 10 (pooled) | +34.5 [−41.0, 101.9] | 53 | — |
| Threshold ≥ 15 rec./period | +992.9 [891.1, 1065.9] | 64 | yes |
| Quartiles instead of median | Q25 +189.0 [106.9, 282.1]; Q75 +583.6 [440.3, 638.6] | 38 | yes |
| Exchangeability diagnostic | ratio 7.32, opposite signs | — | **no** |
| *Band-matched 1000–3500 m (post hoc)* | +101.1 [19.3, 157.5] | 26 | yes |
| *Band-matched, specimens only (post hoc)* | −59.5 [−124.1, 75.5] | 13 | **no** |
| *Band-matched, montane pool (post hoc)* | +96.1 [13.4, 158.0] | 25 | yes |
| *Band-matched, montane pool, specimens only (post hoc)* | −59.5 [−123.0, 72.4] | 13 | **no** |

Four points matter more than the rest.

(i) The apparent robustness of the big positive T across datasets, windows and thresholds is **not reassuring**,
because every one of those variants shares the same broken denominator.

(ii) The **country stratification fails under both the pre-registered and the revised estimator**. As
pre-registered, only Colombia has species reaching 30 elevation-bearing records in both periods (its own
background fell by 955.4 m, the same artefact). With the matched estimator and a threshold of 10, Colombia gives +3.2 m [−92.0, 77.9]; at threshold 30 the same
band in Colombia alone gives +92.0 m [−3.1, 162.6]. Ecuador contributes a single species at threshold 10;
Peru and Bolivia remain unestimable.
There is no geographic replication in this dataset, and Figure 4 now shows the empty countries explicitly.

(iii) The **evidence class, not the elevation band, is the binding confound.** Within the matched band the
specimen background rose **+212.5 m** [187.4, 237.1], *more* than the montane hummingbird species' **+153.0 m**,
which is what flips the sign.

(iv) The quartile check is **not** monotonic in T: Q25 excess **+189.0 m**, median **+1029.1 m**, Q75 **+583.6 m**
(the median exceeds Q75 because the −905 m background shift dominates the estimator, not because the hummingbird
distribution translates rigidly upslope).

## Limitations

1. **Elevation coverage is tiny and era-dependent.** GBIF reports only the elevation a publisher supplied:
   4.99% of 1980–2004 and 1.18% of 2015–2025 hummingbird records here. Species-level curves from
   `facet=speciesKey` sum to 3,640 of 3,900 old records (gap **260**, 6.7%) and 39,619 of 40,049 recent records
   (gap **430**); those records never enter a species curve. The analysed sample is a small, non-random slice;
   absence of records at an elevation is not absence of the species, and nothing here is a range limit.
2. **The species pool is not a montane pool.** 9 of the 38 qualifying species are lowland or foothill taxa
   (pooled median below 1000 m). The montane-pool estimator addresses this, but its criterion is analyst-chosen
   and derived from the same reported elevations rather than from an independent trait or range database.
3. **The evidence-class mix flips between eras** (1980–2004: 75% `PRESERVED_SPECIMEN`; 2015–2025: 91%
   `HUMAN_OBSERVATION`). The background and the specimens-only variants are designed to absorb this, and the
   headline finding is precisely that the background fails to.
4. **The sample is effectively Colombian.** All eight top datasets are Colombian regional monitoring projects;
   even at the relaxed threshold only 2 of 4 countries are estimable and one of those rests on a single species.
5. **Publisher-reported elevations mix GPS/altimeter readings, map lookups and whole-locality estimates.**
   `elevationAccuracy` and `coordinateUncertaintyInMeters` cannot be filtered with a count/facet-only approach
   (paging the 43,949 records would have meant roughly 300 MB of cached payload), so measurement error is
   unquantified and partly explains the wide per-species CIs.
6. **Seasonal altitudinal movement is not separable.** Andean hummingbirds move up and down within the year, so
   a change in the seasonal timing of observer effort can mimic a directional shift; the design pools years.
7. **Medians are not range limits**, and GBIF-backbone taxonomy is not reconciled across four decades of splits
   and lumps.

**Calibration.** Confidence is computed, not asserted: 0.62 − 0.04 × (number of failed sensitivity or diagnostic
checks) when the pre-registered null fails the exchangeability test, 0.72 − 0.04 × that count when it passes.
With 5 failed checks this gives **0.42** (`data.provenance.confidence_rule`). The number applies to the brief's
claim set as a whole. Split by claim class, the methodological headline — that this GBIF slice's effort
denominator is not exchangeable with a montane clade, so the pre-registered T cannot be read as an upslope
shift — would survive expert review with high probability; any positive upslope effect size in this brief would
not, and should be treated as unresolved rather than small-and-positive.

## Related work

All six DOIs were verified against OpenAlex at run time (6/6; `data.provenance.citations_verified`).

- Forero-Medina et al. 2011, *Elevational Ranges of Birds on a Tropical Montane Gradient Lag behind Warming
  Temperatures* — [10.1371/journal.pone.0028535](https://doi.org/10.1371/journal.pone.0028535). A Peruvian Andes
  resurvey finding upslope shifts that **lag** the warming expectation. Our inconclusive GBIF contrast does not
  confirm or refute a comparable magnitude; matched estimates are directionally similar but fail evidence-class
  and threshold controls.
- Buermann et al. 2010, *Projected changes in elevational distribution and flight performance of montane
  Neotropical hummingbirds* — [10.1111/j.1365-2486.2010.02330.x](https://doi.org/10.1111/j.1365-2486.2010.02330.x).
  Predicts exactly the displacement we tried to detect; we neither confirm nor refute it, and we quantify why
  aggregator data as currently constituted cannot.
- Freeman & Class Freeman 2014, *Rapid upslope shifts in New Guinean birds* —
  [10.1073/pnas.1318190111](https://doi.org/10.1073/pnas.1318190111). Benchmark magnitudes from standardised
  resurveys; our matched estimate sits at the low end of that range but with a far weaker design.
- Freeman et al. 2021, *Ecological Correlates of Elevational Range Shifts in Tropical Birds* —
  [10.3389/fevo.2021.621749](https://doi.org/10.3389/fevo.2021.621749). Shift magnitude varies strongly among
  species, which our per-species spread (−364.1 m to +449.6 m) reproduces and which argues against pooled
  single-number claims.
- Zuluaga et al. 2023, *Citizen science data reveal altitudinal movement and seasonal ecosystem use by
  hummingbirds in the Andes* — [10.1111/ecog.06735](https://doi.org/10.1111/ecog.06735). Documents the
  within-year altitudinal movement that our year-pooled design cannot separate from a directional shift.
- Boyd et al. 2021, *Sampling biases shape our view of the natural world* —
  [10.1111/ecog.05926](https://doi.org/10.1111/ecog.05926). The methodological basis for a background-taxon
  design; our result **extends** it with a concrete failure mode — a background taxon whose elevational niche is
  broader than the focal clade's imports its own compositional drift into the corrected estimate.

## What would change our mind

- **An exchangeable denominator that also survives an evidence-class control.** A background restricted to
  montane-specialist non-hummingbird birds, or matched to each species' own elevational band and admin-1 unit,
  with a background-to-signal ratio below ~0.5. If such a denominator reproduced roughly +100 m with a CI
  excluding 0 *and* held under `PRESERVED_SPECIMEN`-only, we would call the upslope shift supported.
- **Record-level elevation with accuracy filters**, or elevations derived from a DEM at the record coordinates
  rather than from publisher text. A DEM-based elevation would decouple elevation availability from publisher
  practice and remove the 1.18%-coverage selection problem entirely; it is the single highest-value fix and was
  out of scope here (no raster data or elevation library in the environment).
- **Geographic replication.** Ecuador, Peru or Bolivia reaching a usable sample and agreeing in sign with
  Colombia — noting that Colombia's own matched estimate is currently centred on zero.
- **A seasonality control** showing the shift survives restriction to a fixed set of months.

## Next steps

1. Re-run with DEM-derived elevations for all 3,392,133 georeferenced hummingbird records, which removes the
   elevation-reporting selection and makes the four countries individually testable.
2. Build the montane-specialist background (or an elevation-band-matched, admin-1-matched denominator) and
   publish the background-to-signal ratio as a routine acceptance gate for any elevation-shift brief.
3. Restrict to a fixed month window and to `PRESERVED_SPECIMEN` plus structured survey datasets to test the
   seasonality and evidence-class explanations head-on.

---

### Revision notes (round 1, after two adversarial reviews)

Both reviewers scored 7 and asked for revision. What changed:

1. **Matched denominator promoted from aside to analysis** (R1 major). The elevation-matched (1000–3500 m)
   estimator, and a new montane-pool variant, are now reported as the brief's best available estimates and are
   carried through the country stratification. They remain labelled post hoc; the pre-registration was not
   edited or backfilled. The conclusion is unchanged and, if anything, weaker: +96.1 m [13.4, 158.0] under the
   matched estimator, but −59.5 m [−123.0, 72.4] once the evidence class is held constant.
2. **Regional claim narrowed** (R1 major). Title, question and `result.json.question` now say "four Andean
   countries … in practice Colombia". A revised country estimator (matched, threshold 10) was added so that
   Ecuador, Peru and Bolivia can contribute an interval instead of being absent; 2 of 4 countries become
   estimable, and Colombia's own matched estimate is +3 m [−92.0, 77.9].
3. **Figure 4 rebuilt** (both reviewers, major). Every country now has a row inside the plot bounds, untestable
   cells carry an explicit in-plot note, and the title states that only 1 of 4 countries is testable as
   pre-registered. The previous annotation was drawn at y = −0.75 with no matching `ylim` and was clipped.
4. **Montane vs lowland species pool made explicit** (R2 major). A montane pool (pooled-period median ≥ 1000 m)
   was defined, the 9 lowland/foothill species are named in `data.provenance.montane_pool`, marked in Figure 2
   and discussed as a named confound; the montane-only estimate is reported.
5. **Figure 2 recoloured** (R2 minor). Points are now coloured by the sign of the shift against 0 m, which is
   the comparison that is informative, instead of against a background line that every species trivially
   exceeded.
6. **Missing denominator stored** (R2 minor). The 1980–2004 all-Trochilidae total (78,145) is now a key finding
   and sits in `data.provenance.trochilidae_all_records_old`, so the 4.99% coverage figure is checkable from
   `result.json` alone. The earlier prose rounded it to 5.0%.
7. **Confidence made monotone in the evidence** (both reviewers, minor). It is now
   0.62 − 0.04 × failed checks (0.72 base if the null passes exchangeability), giving 0.42 instead of a flat
   0.6, and the Limitations section splits confidence by claim class.
8. **Fragility stated up front** (R2 minor). The specimens-only sign flip is now in the same paragraph as the
   matched estimate it undercuts, not two paragraphs later.
9. **`capability_gaps` added** (R2 minor): no DEM/raster elevation tool, no bird trait/range database for an
   independent montane definition, no gridded climate series for a warming-velocity comparison.

### Revision notes (round 2, after adversarial re-review)

Addressing the second review pass (score 6–7, revise):

1. **Figure 1** now plots **all elevation-bearing Trochilidae** (teal) beside the ≥30-species subset (blue) and the
   background (grey), with record counts on each curve.
2. **Results** separate species-median shift (+123.7 m), subset record-weighted medians (2168→2290 m), and
   **all-record** medians (1968.1→1794.8 m, −173.3 m).
3. **Colombia band-matched** at threshold **30**: T = **+92.0 m** [−3.1, 162.6] (19 species), distinct from the
   threshold-10 montane cell (+3.2 m). Pooled band-matched T at threshold 10 = **+34.5 m**.
4. **Background narrative** uses basis-of-record facets for hummingbirds and all Aves; machine observations in the
   recent Aves slice are reported.
5. **Background uncertainty** is a four-country block bootstrap (wide CI [−953.0, 1645.9]), not record-level
   multinomial pseudo-replication.
6. **Figure 2** greys species with BH-FDR q ≥ 0.05; lowland note moved below the axes.
7. **Quartile** prose drops the false monotonic claim; **montane-pool** method drops the false time-symmetry claim.
8. **iNaturalist** research-grade (10.15468/ab3s5x) documented as contributing **0** elevation-bearing records;
   leave-one-out uses Medellín dataset 10.15472/7raaek instead.
9. **`countries_estimable_preregistered`**: only **CO** at threshold 30; scope countries unchanged.

Reproduce with:
`.venv/bin/python briefs/andean-hummingbird-elevation/analysis.py --out briefs/andean-hummingbird-elevation`
(Python 3.12.3; ~19 s against the cache, 1,822 cached GBIF requests, 0 live calls).
