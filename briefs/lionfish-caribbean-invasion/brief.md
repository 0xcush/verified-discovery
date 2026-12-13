# The lionfish southern front is a step, not a ramp — and we cannot show it is moving

**Slug:** `lionfish-caribbean-invasion` · **Status:** `inconclusive` · **Confidence:** 0.5 · **Revision 1**

## Question

Using GBIF records of *Pterois volitans* / *P. miles*, in what year did lionfish first appear in each
Caribbean/Atlantic Latin American country, and has the southern invasion front — the annual southernmost
latitude of records — advanced at a constant rate or accelerated since 2008?

## Why it matters for Latin America

Lionfish are a generalist mesopredator with no Atlantic predators, and their arrival on a reef is followed by
large reductions in native recruit fish. The 2020s expansion into Brazil is a live management question: the
Brazilian response (removal campaigns, reporting networks) is being sized against an assumed rate of southward
spread. Whether that rate is constant, accelerating, or in fact a series of long-distance jumps changes which
response is appropriate — a constant front justifies a moving removal line, a jump process justifies
surveillance at distant stepping-stone sites such as Fernando de Noronha and the Amazon shelf. An open,
reproducible front-tracking method can be re-run as records arrive.

## Pre-registered hypothesis

From `prereg.json` (SHA-256 `c9fbcbb1c49361c7db7b96d2a863b5d6c228c01b62c2d7873a45706ca720f2e0`):

> The southern front has advanced southward between 2008 and 2025 faster than reef-fish sampling effort alone
> would produce, **and** the advance is not at a constant rate: a piecewise-linear trend with one breakpoint
> fits better than a single linear trend, with a steeper southward rate after the breakpoint.

Primary metric: Theil–Sen slope of the annual southernmost latitude (° lat/yr), plus
ΔAIC = AIC(linear) − AIC(piecewise). Decision rules: **(a)** advance accepted only if the bootstrap CI of the
slope excludes 0 *and* the slope is below the 2.5th percentile of the reef-fish effort null; **(b)**
acceleration accepted only if ΔAIC ≥ 2, the post-break slope is more negative, and the bootstrap CI of the
slope difference excludes 0.

## Data

GBIF occurrence API (snapshot retrieved 2026-10-16), all calls cached under `data/cache/`.

**Numerator.** `taxonKey=2334432` (genus *Pterois*, hierarchical, so it includes *P. volitans* 2334438 and
*P. miles* 2334433), `hasCoordinate=true`, `hasGeospatialIssue=false`, `occurrenceStatus=PRESENT`, inside a
polygon covering the Gulf of Mexico, Caribbean and western South Atlantic and excluding the eastern Pacific
(WKT in `result.json.data.provenance.study_polygon_wkt`). This returns **6,653** records with both a year and
coordinates, of which **6,251** fall in the 2008–2025 analysis window, from **80** datasets.

One filter matters more than all the others: **21,307 of the 28,404 *Pterois* records in this polygon are
`occurrenceStatus=ABSENT`** — survey zeros published by reef-monitoring programmes, which record that lionfish
were looked for and not found. Treating them as occurrences, as a naive `taxonKey` pull would, inverts the
entire geography of the invasion. They are excluded.

**Denominator / effort, two versions.** Four strictly marine reef-fish families that the same divers and
collectors record — Pomacentridae (4499), Chaetodontidae (8517), Acanthuridae (4233), Labridae (8535) — same
polygon, same flags, `occurrenceStatus=PRESENT`, faceted by year within each 1° latitude band:

1. **Full surface** (as pre-registered): **527,439** records in the band-by-year matrix.
2. **Dataset-disjoint surface** (new in this revision): the **39** datasets that publish ≥ 5 *Pterois* records
   each — together **98.9%** of the numerator — are subtracted band by band and year by year, leaving
   **177,417** records (33.6% of the full surface). This denominator shares essentially no data source with
   the numerator it controls.

Top contributing datasets to the numerator (full list with DOIs in `result.json.data.datasets`):
iNaturalist Research-grade Observations ([10.15468/ab3s5x](https://doi.org/10.15468/ab3s5x), 2,261 records),
USGS Nonindigenous Aquatic Species database ([10.15468/ijccz9](https://doi.org/10.15468/ijccz9), 677),
Pez León en Venezuela ([10.15468/bi3ixg](https://doi.org/10.15468/bi3ixg), 482),
Diversity of the Indo-Pacific ([10.15468/jaed1i](https://doi.org/10.15468/jaed1i), 419),
USVI Territorial Coral Reef Monitoring Program ([10.15468/dec2m2](https://doi.org/10.15468/dec2m2), 349),
CROMIS ([10.15468/63ju7z](https://doi.org/10.15468/63ju7z), 327),
BioObs ([10.15468/ldch7a](https://doi.org/10.15468/ldch7a), 287),
CERMES Barbados Lionfish Derby Data ([10.15468/mka0hi](https://doi.org/10.15468/mka0hi), 271).

## Method

1. Annual southernmost latitude of *Pterois* records, 2008–2025 (2026 excluded: incomplete snapshot year).
2. Trend: Theil–Sen slope, with a 2,000-draw bootstrap resampling **years** with replacement.
3. Acceleration: continuous one-breakpoint hinge model, breakpoint grid-searched over 2012–2021 with ≥ 4 years
   per segment, compared to a linear fit by Gaussian AIC (k = 5 vs 3).
4. Effort null (level): for each year, the observed *n*ᵧ records are re-drawn from that year's reef-fish
   latitude-band distribution and the southernmost band recomputed; 2,000 draws, seed 20261016, run on both
   effort surfaces. Observed latitudes are discretised to the same 1° grid for the comparison.
5. **Effort-adjusted rate test** (new, replaces the degenerate null-slope comparison): the Theil–Sen trend in
   the *share of reef-fish effort lying south of that year's lionfish front*. This statistic has no dependence
   on where the study polygon is cut off in the south, which was the defect of the pre-registered null.
6. Six pre-registered sensitivity analyses plus eight unplanned checks, including the dataset-disjoint
   rebuild, a leave-one-out on the level claim, and the spatial-continuity and method-composition audits of the
   denominator.
7. First-detection year per focal country, annotated with reef-fish records in that country in the five
   preceding years (descriptive only — no test, hence no FDR correction).

## Results

**The acceleration hypothesis is rejected.** ΔAIC = **1.70** in favour of the piecewise model, below the
pre-registered threshold of 2. More tellingly, the fitted shape is the opposite of acceleration: the best
breakpoint is **2014**, with a pre-break slope of **−4.11 °/yr** and a post-break slope of **+0.92 °/yr**, i.e.
a step down to Brazil in 2014 followed by no further southward movement. The slope difference is
**+5.03 °/yr** with a 95% bootstrap CI of **[−2.95, +9.80]**, which includes 0 — the series does not even
support a well-determined *deceleration*. Decision rule (b): **not met**.

**We do not claim a southward trend.** The Theil–Sen slope is **−0.44 ° lat/yr**, 95% CI
**[−1.256, −0.014]** over n = 18 annual values, but every robustness check we can run weakens it: the interval
only just excludes zero, only **2 of the 5** pre-registered sensitivity analyses reproduce a negative interval,
dropping the single largest dataset flips the sign to **+0.129 °/yr**, and the effort-adjusted rate test gives
**−0.226 percentage points per year** with a 95% CI of **[−1.104, +1.358]** — zero well inside. Decision rule
(a) is therefore reported as **not met** (see the deviation note below), and the rate question as
`inconclusive`. This is a change from the pre-revision version, which still described a "real but fragile"
southward trend.

**Where the front sits is still not explained by where people looked — with two caveats.** This result is
**exploratory and post-hoc**: it is not a pre-registered metric, and it was promoted after the pre-registered
rate tests came back weak. On the dataset-disjoint effort surface — datasets that publish no lionfish records
at all — a median of **2,188 reef-fish records per year** (95% CI **[1,346, 4,571]**) come from latitudes
*south* of that year's southernmost lionfish record; on the full surface the figure is **2,275** records
(95% CI **[1,402, 4,574]**), a median of **9.4%** of annual reef-fish records. Equivalently, the observed front
is north of the 97.5th percentile of the effort null in **17 of 18 years** on the dataset-disjoint surface
(Wilson 95% CI **[0.742, 0.990]**) and **18 of 18** on the full one, with a median latitude gap of **34.87°**
(95% CI **[25.08, 36.76]**) that is identical on both surfaces.

The caveats are the two things reviewers pushed on. First, the southern reach of the effort surface is **not a
continuous observation front**: south of 20°S a median of only **5 of 15** 1° bands carry any reef-fish record
in a given year (range **0–8**), and the records come from a few long-running standardised Brazilian reef
visual-census series. Second, the independent surface **runs out** in the last two years — **8** records south
of the front in 2024 and **0** in 2025, because those series publish to GBIF with a multi-year lag — which is
exactly why the count is 17/18 and not 18/18. The level claim is supported for **2008–2023** and is
uninformative for 2024–2025 on independent data.

**First detections.** Brazil's first georeferenced GBIF record is **2014** — matching the published first
Brazilian record — and Brazil still contributes only **11** records to the entire polygon. The Caribbean
first-detection years cluster tightly in 2009–2010 (MX 2009, HN 2010, CU 2009, DO 2009, PR 2010, JM 2009,
VE 2009), consistent with the documented 2008–2009 arrival wave; Trinidad and Tobago is late (2015), which
given its thin reef-fish record count is more plausibly a reporting lag than a late arrival. Two country
first-records are **not usable**: Colombia 2000 and Belize 2004, both single iNaturalist observations that
predate the species' documented arrival in the southern Caribbean by 4–8 years and are almost certainly
date-entry or retrospective-upload errors.

In the 13 years when the front sits on the Caribbean mainland it ranges only from **+4.1° to +10.4°N**
(`result.json.front_records` lists every year's southernmost record); 2008 is an outlier at **+24.8°** on just
**2** records. The excursions are Brazil 2014–2015 (Cabo Frio, −23.0°, preserved specimens), Fernando de
Noronha 2020 (−3.8°), the Amapá/Amazon shelf 2021 (+4.1°), French Guiana 2023–2024 (+6.0° and +5.3°) and
Pernambuco 2025 (−8.2°).

### Figures

| File | What it shows |
|---|---|
| `figures/front_vs_null.png` | Observed southern front vs. both effort nulls and the piecewise fit |
| `figures/records_map.png` | All records 2008–2025 coloured by year, 25 southernmost circled |
| `figures/first_detection.png` | First detection year per country (all 11), flagged pre-2008 points circled |
| `figures/sensitivity_slopes.png` | Front-advance slope and CI under every sensitivity analysis |

## Sensitivity & triangulation

| Analysis | Slope (° lat/yr) | 95% CI | Holds |
|---|---|---|---|
| Species-strict (*P. volitans* + *P. miles* only) | −0.385 | [−1.256, −0.021] | yes |
| Drop largest dataset (iNaturalist, 2,261 records) | +0.129 | [−0.259, +0.919] | **no** |
| Drop the southernmost record each year | −0.247 | [−1.229, −0.001] | yes |
| 5th-percentile latitude instead of the minimum | −0.001 | [−0.215, +0.147] | **no** |
| Window 2010–2025 | −0.254 | [−0.814, +0.176] | **no** |

The acceleration conclusion is stable: ΔAIC stays below 2 in three of the five re-fits (+1.7, +2.1, −1.1,
+2.3, −1.1), and in all five — including the two that cross the threshold — the post-break slope is *positive*
(between +0.09 and +1.82 °/yr, serialized per sensitivity entry as `piecewise`), i.e. a step followed by no
further southward movement rather than acceleration.
The evidence-class check shows the front is not carried by a single record type (13 annual southernmost records
are human observations, 3 preserved specimens, 2 material samples), and the two Brazilian front years rest on
preserved specimens, the strongest class.

Unplanned checks, reported here as deviations (full text in `result.json.sensitivity`):

- **Denominator independence** (holds). Removing the 39 datasets that supply 98.9% of the numerator leaves
  177,417 of 527,439 reef-fish records and leaves the level claim where it was: 17/18 years north of the null,
  median gap 34.87° versus 34.87° on the full surface. The southern effort is specifically *not* an iNaturalist
  artefact, contrary to one review: of the **22,501** reef-fish records south of 20°S, **641 (2.8%)** are
  iNaturalist, and the bulk are ReefSYN standardised Brazilian reef visual censuses.
- **Method composition** (holds). The denominator is **96.7%** human observation overall and **95.7%** south of
  20°S, against 13/18 human observations among the annual front records, so a `basisOfRecord`-matched
  denominator would be near-identical to the one used.
- **Effort-null degeneracy** (fails). Reef-fish effort reaches the polygon's southern edge in most years, so
  the null southernmost record is pinned near the boundary and the null slope distribution collapses
  (sd = 0.0000 °/yr on both surfaces). The pre-registered Monte-Carlo p-value (p = 0.0000 of 2,000 draws) only
  re-tests whether the observed slope is negative and is **not** an effort control on the *rate*; it is
  replaced by the effort-share trend above.
- **Level leave-one-out** (holds). Dropping the largest numerator dataset leaves the front north of the null in
  16/17 years (2008 loses all its records), median gap 36.14°, 2,107 effort records per year south of the
  front. The level claim does not depend on the dataset whose removal flips the trend's sign.
- **Recent-year coverage of the independent surface** (fails) and **spatial continuity** (holds, with the
  clustering caveat) — both described in Results.
- **Early-record data quality** (fails). Three records in focal countries predate 2008 (CO 2000, BZ 2004 ×2).

**Triangulation.** The GBIF-only Caribbean first-detection years (2009–2010) reproduce the published vetted
sighting chronology (Schofield 2010), and the Brazilian first record (2014) reproduces Ferreira et al. 2015 —
two independent checks that the pipeline recovers known arrival dates. No second source exists for the annual
southernmost-latitude series itself, which is one reason confidence is capped at 0.5.

## Limitations

1. GBIF records where people looked. The reef-fish null controls for the latitudinal distribution of diver and
   collector effort but cannot control for *targeted lionfish surveillance*, which rose sharply in Brazil after
   2020 and inflates southern detections independently of the true front.
2. The southernmost latitude is an extreme-value statistic resting on very few southern records (Brazil: 11 in
   the whole polygon), so one record moves it by tens of degrees. Hence the drop-the-minimum and 5th-percentile
   variants.
3. Absence of records is not absence of the species; the pre-2014 lack of Brazilian records is consistent with
   both true absence and undetected low-density presence.
4. First-detection years are descriptive and strongly confounded by national effort and GBIF publication lag;
   they are not arrival dates, and two are demonstrably wrong.
5. Genus-level determinations are treated as the invasive *volitans*/*miles* complex; the species-strict
   analysis bounds that choice.
6. With 18 annual values and a front statistic that is effectively binary (southern Caribbean in most years,
   Brazil in four), the design has low power to separate a constant-rate advance from a step. A non-significant
   acceleration test is not evidence that the front is constant.
7. The level claim is exploratory and post-hoc, and its two components (records south of the front, years north
   of the null) are not independent of each other.
8. Southern effort is clustered at a handful of monitoring sites, and the independent surface has no usable
   southern coverage in 2024–2025 (see Results).
9. The dataset-disjoint surface removes the 39 datasets with ≥ 5 *Pterois* records (98.9% of the numerator),
   not all 80 contributing datasets: GBIF rejects a filter listing that many dataset keys. The residual overlap
   is under 1.5% of numerator records.

**Deviation from pre-registration.** Rule (a) is *formally* met under the letter of the pre-registration
(bootstrap CI negative, Monte-Carlo p < 0.05), which would give `completed`. We report it as **not met** and the
brief as `inconclusive`, because the p-value in rule (a) is degenerate, its non-degenerate replacement does not
exclude 0, and 3 of 5 sensitivity analyses fail. The level claim promoted to `key_findings` is flagged
`exploratory: true` in `result.json` and labelled post-hoc here.

## Related work

- Schofield 2010, *Aquatic Invasions*, [10.3391/ai.2010.5.s1.024](https://doi.org/10.3391/ai.2010.5.s1.024) —
  the canonical spread chronology from vetted sighting databases. Our GBIF-only Caribbean first-detection years
  (2009–2010) **agree** with it, which is the main external validation of the pipeline; the Colombia 2000 and
  Belize 2004 records **conflict** with it and we treat them as errors on that basis.
- Luiz et al. 2013, *MEPS*, [10.3354/meps10383](https://doi.org/10.3354/meps10383) — argued the Amazon–Orinoco
  plume and the North Brazil Current would impede southward spread. Our result is **consistent** with a
  biological (rather than observational) barrier — the front sits ~35° north of the effort null's reach and did
  not creep south between 2015 and 2025 — but with no measurable trend we cannot distinguish a barrier from a
  front that is simply not moving on this record base.
- Ferreira et al. 2015, *PLoS ONE*, [10.1371/journal.pone.0123002](https://doi.org/10.1371/journal.pone.0123002)
  — first Brazilian record. GBIF **reproduces** 2014 as the Brazilian first-detection year.
- Soares et al. 2021, *Biological Invasions*,
  [10.1007/s10530-021-02575-8](https://doi.org/10.1007/s10530-021-02575-8) — the 2020–2021 pulse of Brazilian
  occurrences establishing the invasion pathway. We **see** that pulse (Fernando de Noronha 2020, Amapá 2021)
  but it does not register as an acceleration of the front, because the front had already stepped to −23° in
  2014.
- Pinheiro et al. 2023, *Scientific Reports*,
  [10.1038/s41598-023-40407-y](https://doi.org/10.1038/s41598-023-40407-y) — genetic evidence for a rapid
  stepping-stone bioinvasion process in the SW Atlantic. Our step-not-ramp front shape is the occurrence-data
  signature one would **expect** from stepping-stone colonisation.
- Ferreira et al. 2023, *J. Environmental Management*,
  [10.1016/j.jenvman.2023.117954](https://doi.org/10.1016/j.jenvman.2023.117954) — research and management
  integration at the Brazilian invasion front; the basis for our caveat that part of the post-2020 southern
  signal is a surveillance response.

All six DOIs were verified against OpenAlex at run time (6/6 verified; see
`result.json.data.provenance.citations`).

## What would change our mind

- **Acceleration would become supportable** if 3–5 more years of Brazilian records appeared at progressively
  southern latitudes, pushing ΔAIC above 2 with a post-break slope more negative than the pre-break slope and a
  slope-difference CI excluding 0. The pre-registered test is already written to detect exactly that.
- **A southward trend would become claimable** if the effort-adjusted slope (share of reef-fish effort south of
  the front) turned negative with an interval excluding 0, *and* the sign survived dropping the largest
  dataset. Both currently fail.
- **The effort explanation would come back** if the reef-fish null were replaced by one restricted to *targeted
  lionfish search effort* (removal derbies, reporting apps) and the observed southern limit then fell inside
  the null band. Our null deliberately uses untargeted reef-fish observation, which is the conservative choice
  for the *level* claim but the wrong one for ruling out surveillance-driven detection.
- **The level claim would weaken** if the Brazilian visual-census series turned out to be concentrated in
  habitats lionfish do not use (they are reef transects, which is why we accept them), or if their 2024–2025
  backlog, once published, showed southern lionfish records that are simply not in GBIF yet.
- **The 2014 step would need re-reading** if the two Cabo Frio preserved specimens turned out to be
  aquarium-release individuals rather than an established population, which occurrence data alone cannot
  distinguish.

## Next steps

1. Repeat the front analysis on a *targeted-effort* denominator (lionfish derby and reporting-network datasets
   are separately identifiable in GBIF, e.g. CERMES Barbados) to separate invasion front from surveillance front.
2. Replace the extreme-value front statistic with an occupancy model over 1° coastal cells, which uses the
   ABSENT records — 21,307 of them, currently discarded — as genuine non-detections. That is the single largest
   available gain in power here and would turn this from an inconclusive trend into a detection-corrected
   range-limit estimate.
3. Flag the Colombia 2000 and Belize 2004 records to the publishing dataset for curation.
4. Re-run annually; the analysis is deterministic and fully cached, so a re-run costs one command.

## Revision notes

Changes made in response to the two reviews (`review.json`, `review2.json`):

1. **Effort denominator independence (both reviewers, major).** Built a second, dataset-disjoint effort surface
   that subtracts the 39 datasets supplying 98.9% of the numerator, and re-ran the level claim on it: 17/18
   years, median gap 34.87° — materially unchanged. The specific mechanism one review proposed (southern effort
   dominated by the same iNaturalist dataset as the numerator) does not hold: iNaturalist is 641 of 22,501
   reef-fish records south of 20°S (2.8%); the southern effort is ReefSYN standardised Brazilian reef visual
   censuses. Reported as a sensitivity entry with the numbers, not as an assertion.
2. **Effort control invalid for the rate claim (reviewer 1, major).** Replaced the degenerate null-slope
   comparison with a boundary-free effort-adjusted rate test (trend in the share of reef-fish effort south of
   the front): −0.226 pp/yr, 95% CI [−1.104, +1.358]. It does not exclude 0, so rule (a) is now reported as
   **not met**.
3. **Fragile trend (reviewer 1, major).** The directional trend claim is withdrawn: `key_findings` now states
   that no robust southward trend is established, listing the sign flip under leave-one-out, 2/5 sensitivities
   holding, and the effort-adjusted test. Confidence lowered from 0.6 to 0.5, and the headline no longer leads
   with the trend.
4. **Level claim under leave-one-out (reviewer 1, major).** Added: dropping the largest numerator dataset leaves
   16/17 years north of the null (median gap 36.14°). Also added the finding that the independent surface loses
   southern coverage in 2024–2025, so the level claim is now explicitly scoped to 2008–2023.
5. **Overstated "effort reaches 27°S every single year" (reviewer 2, major).** Removed. Southern coverage is now
   quantified as a median of 5 of 15 occupied 1° bands per year (range 0–8) and described as clustered
   monitoring sites, and the level claim is quantified primarily as *records south of the front* (median 2,188
   per year), which does not depend on the polygon's southern boundary.
6. **Post-hoc status of the level claim (both reviewers, minor).** Marked `exploratory: true` in `result.json`
   and labelled post-hoc in Results, Limitations and the deviation note.
7. **Figure clipping (both reviewers, minor).** `figures/first_detection.png` now spans all 11 focal countries;
   the two pre-2008 records are circled and annotated as flagged date errors, and the 2008 window start is
   drawn.
8. **Unserialized narrative numbers (reviewer 1, minor).** Added `front_records` (per-year southernmost record
   with coordinates, country and basisOfRecord), `southern_caribbean_front_lat_range`, `effort_surfaces` (all
   denominator diagnostics), and per-year effort-south counts in `front_series`. The exact Monte-Carlo p-value
   is serialized in `decision_rules.detail` rather than quoted as "p < 0.0005".
9. **Citation fidelity (reviewer 2, minor).** Pinheiro et al. 2023 title corrected to "…stepping-stone
   **bio**invasion process", matching the OpenAlex-verified string.

Unchanged: the acceleration test and its numbers (ΔAIC 1.703, breakpoint 2014, slope difference +5.03 °/yr,
CI [−2.95, +9.80]), the ABSENT-record exclusion, and the first-detection series.
