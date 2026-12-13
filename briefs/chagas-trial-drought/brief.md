# Is the Chagas disease trial pipeline proportionate to its burden?

**Slug:** `chagas-trial-drought` · status **completed** · confidence **0.72**

## Question

How many interventional trials registered on ClinicalTrials.gov target Chagas disease compared with
diseases of similar global DALY burden, per unit of burden, and has the Chagas registration rate risen,
fallen or stayed flat across 2005–2025?

## Why it matters for Latin America

Chagas disease (*Trypanosoma cruzi*) infects an estimated 6–7 million people, overwhelmingly in Latin
America, and is still treated with benznidazole and nifurtimox, two compounds from the 1970s with
substantial tolerability problems. "Neglected" is asserted constantly and measured rarely. A burden-denominated
registration count turns the assertion into a number a funder or a ministry can compare against other
diseases, and it localises where the shortfall actually sits: in the published literature, in the trial
pipeline, or in which countries host the trials. Of the 50 Chagas interventional registrations with a
start date in 2008–2025, Brazil hosts 22, Argentina 15, Colombia 8, Bolivia 7, **Mexico 1 and Paraguay 0** —
a distribution that does not track where the infection is.

## Pre-registered hypothesis

Written to `prereg.json` before any analysis code (SHA-256 stamped in `result.json.capsule`):

> **H1a** Chagas attracts fewer interventional registrations per unit of global burden than a burden-matched
> comparator set. **Decision rule:** supported only if the 95% CI of the pooled rate ratio lies entirely
> below 1 **and** a cluster bootstrap resampling the comparator *diseases* also excludes 1.
>
> **H1b** Annual Chagas registrations have not increased over 2008–2025. **Decision rule:** supported if the
> 95% block-bootstrap CI of the Theil–Sen slope includes 0 or lies below it.

**Outcome: H1a not met, H1b met.** The pooled test is decisive (rate ratio 0.171, 95% CI [0.127, 0.226]),
but the disease-level cluster test is not (ratio to the median comparator 0.442, 95% CI [0.109, **1.015**]).
The conjunction fails, and this brief reports it as a failure rather than quietly dropping the second
condition. What the failure means is interesting in itself and is discussed under Results.

## Data

| Source | What was pulled | Records |
|---|---|---|
| ClinicalTrials.gov API v2 | interventional registrations, start date 2008–2025, for 19 condition terms | 10,249 |
| ClinicalTrials.gov API v2 | Chagas registrations by start year, 2005–2025 | 53 |
| ClinicalTrials.gov API v2 | all interventional registrations by start year, 2005–2025 (effort denominator) | 406,772 |
| ClinicalTrials.gov API v2 | Chagas registrations by country (AR, BO, BR, CO, MX, PY) | 53 country-trial pairs |
| WHO GHO, indicator `GHE_DALYNUM` | global DALYs by cause, both sexes, all ages, 2012 (primary) and 2000 (sensitivity) | 158 causes |
| Europe PMC REST | MEDLINE publication counts 2008–2025 for the same 19 causes | 1,276,440 |
| OpenAlex | related-work discovery and DOI verification | 26 DOIs, 26 verified |

Every response is cached under `data/cache/`, so a re-run replays identical inputs.

## Method

**Burden-matched comparator set.** Chagas disease carries 527,660 global DALYs in the WHO GHE 2012
estimates. The pre-registered rule selects every GHE cause whose 2012 global DALYs fall in
[175,887, 1,582,980] — within a factor of three of Chagas — excluding aggregate categories, residual
"Other …" categories, and injuries. The rule is re-applied to the WHO data at run time and the selection
is asserted against the list written into the prereg; they match. It yields **18 comparators**: multiple
sclerosis, infertility, acute hepatitis C, glaucoma, diphtheria, macular degeneration, urolithiasis, cleft
lip and cleft palate, vitamin A deficiency, gonorrhoea, dengue, leprosy, trachoma, chlamydia,
onchocerciasis, trichuriasis, African trypanosomiasis, ascariasis. Matching on burden rather than on a
hand-picked "similar disease" list is what stops the comparison being chosen to produce the answer.

**Primary metric.** Interventional registrations with a study start date in 2008–2025, per 100,000 global
DALYs. The headline is the rate ratio of Chagas to the pooled comparators, with an exact conditional-binomial
(Poisson) interval. Because the comparator set is itself a sample of diseases, a second interval is computed
by bootstrapping the 18 comparator diseases with replacement and comparing Chagas to the resampled median.

**Null / effort control.** Cross-sectionally, the null is that registrations are Poisson with mean
proportional to DALYs, so the rate ratio is 1. Temporally, the control is the platform's own growth: Chagas
counts are also expressed per 100,000 interventional registrations with the same start year, which rose from
11,900 in 2008 to 30,950 in 2025.

**Trend.** Theil–Sen slope on annual counts, with a 95% moving-block bootstrap (block length 3, 4,000 draws,
seed 20261016) to respect year-to-year autocorrelation. Primary window 2008–2025; 2005–2025 as a sensitivity,
because registration practice was still settling after the 2005 ICMJE requirement.

## Results

**Against the pooled comparator set, Chagas receives about one sixth of the expected registration intensity.**
Chagas: 9.48 registrations per 100,000 DALYs (50 registrations). Pooled comparators: 55.36 per 100,000 DALYs
(10,199 registrations). Rate ratio **0.171, 95% CI [0.127, 0.226]**, n = 10,249.

**But Chagas is not an outlier among burden-matched diseases, because several of them are just as neglected.**
It ranks 7th from the bottom of 19 causes. Six comparators have a *lower* trials-per-DALY rate: ascariasis
(0.59), African trypanosomiasis (1.82), trichuriasis (3.91), onchocerciasis (4.68), chlamydia (9.30) and
trachoma (9.37). Against the median burden-matched disease the ratio is 0.442, 95% CI [0.109, 1.015] — the
interval touches 1, so the pre-registered cluster-level test fails.

The reason is visible in Figure 1 and is the more useful finding, though it is **exploratory** and was not
pre-registered: at essentially identical global burden, trial intensity spans a factor of **336** (multiple
sclerosis 198.5 per 100,000 DALYs; ascariasis 0.59). The burden-matched set is not one population but two —
commercially addressable chronic conditions of high-income populations at the top, poverty-associated
infections at the bottom — and burden does not predict which mode a disease lands in. Chagas sits in the
lower mode. The honest headline is therefore not "Chagas is uniquely abandoned" but "Chagas belongs to a
class of diseases whose pipelines are an order of magnitude thinner than equally burdensome diseases that
have a market."

**No detectable growth over 2008–2025.** 50 registrations over 18 years, median 3 per year. Theil–Sen slope
**−0.000 trials/year, 95% CI [−0.200, +0.200]** (Figure 2). The effort-controlled series behaves the same
way: the Chagas share was 8.4 per 100,000 interventional registrations in 2008 and 9.7 in 2025, peaking at
39.9 in 2012, with a Theil–Sen slope of −0.896 [−1.454, +1.419] per 100,000 per year — an interval spanning
zero (Figure 3). H1b is met, but see the power caveat below: this series cannot distinguish "flat" from a
drift of up to a factor of two in either direction.

## Sensitivity & triangulation

| Check | Result | Holds |
|---|---|---|
| Leave-one-comparator-out jackknife (18 refits) | rate ratio stays in [0.159, 0.207]; most influential comparator is multiple sclerosis (RR rises to 0.207 when dropped) | yes |
| Alternative denominator: WHO GHE year-2000 DALYs | rate ratio 0.194 [0.144, 0.256] vs 0.171 primary | yes |
| Alternative trend window: 2005–2025 | slope −0.000 [−0.167, +0.167]; same decision as primary | yes |
| Effort-controlled trend (share of all registrations) | slope −0.896 [−1.454, +1.419]; same decision as raw counts | yes |
| **Triangulation — Europe PMC, independent source** | Chagas ranks 7/19 on trials per DALY but 12/19 on publications per DALY (29,545 MEDLINE records, 5,599 per 100,000 DALYs). On the burden-free ratio of trials to papers it ranks 3/19 at 1.69 trials per 1,000 papers | yes |

The triangulation is the load-bearing one. Europe PMC is produced independently of ClinicalTrials.gov and
does not depend on the WHO denominator at all in its ratio form. Chagas has a mid-pack literature relative to
its burden but one of the lowest conversions of literature into registered trials in the set. That is the
signature of a pipeline bottleneck — science exists, trials do not follow — rather than of a disease nobody
studies. It also makes the result robust to the main worry about the burden denominator, since the
trials-per-paper ranking uses no DALYs.

## Limitations

1. **A trial count is a count of registrations.** ClinicalTrials.gov under-records studies run entirely
   outside the US/ICMJE orbit; Latin American academic trials are disproportionately registered on ReBEC,
   RPCEC or other national registries not in this denominator. The Chagas count is a floor, and some of the
   measured gap is registry choice rather than pipeline size. This is the single biggest threat to the headline.
2. **Burden denominator is dated.** WHO GHO exposes `GHE_DALYNUM` only for 2000 and 2012. Later GBD rounds
   revised Chagas DALYs downward, which would raise the Chagas rate. The 2000↔2012 swap does not change the
   direction, but GBD 2021 was not tested.
3. **No uncertainty on burden.** WHO GHO publishes no interval for this indicator, so every CI here reflects
   only sampling noise in registration counts. The true intervals are wider than reported.
4. **Condition-term mapping is lossy.** GHE "Acute hepatitis C" was mapped to the ClinicalTrials.gov term
   "Hepatitis C", which is dominated by chronic infection and so inflates that comparator. More seriously,
   "Diphtheria" returns 197 registrations (88.2 per 100,000 DALYs) that are almost entirely combination
   DTP/DTaP vaccine trials rather than diphtheria-specific studies. Both inflate the pooled comparator rate
   and make the headline rate ratio slightly more extreme than it should be; the jackknife bounds the effect
   of any single comparator at RR ≤ 0.207. All 19 terms returned non-zero counts, so there were no outright
   mapping failures.
5. **Low power on the trend.** 50 registrations over 18 years, median 3 per year. The slope interval
   [−0.200, +0.200] is consistent with roughly a twofold change in either direction across the window.
   "No detectable growth" is the correct reading; "proven flat" is not.
6. **Start-date artefacts.** Start year is sometimes estimated and is revised post hoc, and recent years carry
   registration lag, so 2024–2025 are provisional.
7. **Matched on burden only.** The comparator set is not matched on market size, high-income prevalence or
   biological tractability — the very factors that most plausibly drive trial counts. This analysis measures
   the gap; it does not identify its cause.

### Deviations from the pre-registration

- The prereg prose says "17 comparators" while the list it enumerates contains 18, which is what the
  selection rule returns and what the analysis uses. The list, not the miscount, was followed.
- Europe PMC terms are the ClinicalTrials.gov condition terms rewritten into Europe PMC query syntax
  (quoted phrases, OR, a species synonym where the common name is ambiguous); they are listed verbatim in
  `analysis.py`.
- The OpenAlex `from_year` filter path returned an API error, so related work was retrieved unfiltered and
  restricted to 2010+ in Python.
- The two-mode / 336-fold-spread observation is exploratory and is labelled as such above.
- As disclosed in the prereg itself, unwindowed interventional counts for dengue and multiple sclerosis were
  seen during an API feasibility check before the prereg was written.

## Related work

All DOIs verified against OpenAlex (26/26 verified).

- Morillo et al. (2015), *Randomized Trial of Benznidazole for Chronic Chagas' Cardiomyopathy* —
  [10.1056/nejmoa1507574](https://doi.org/10.1056/nejmoa1507574). BENEFIT, the largest Chagas trial of the
  period; its neutral result on clinical outcomes is part of why the pipeline looks the way it does.
- Torrico et al. (2018), *Treatment of adult chronic indeterminate Chagas disease with benznidazole and three
  E1224 dosing regimens* — [10.1016/s1473-3099(17)30538-8](https://doi.org/10.1016/s1473-3099\(17\)30538-8).
  One of the very few new-chemical-entity trials in the window counted here.
- Romanha et al. / Chatelain and colleagues on drug discovery for Chagas —
  [10.1590/s0074-02762010000200022](https://doi.org/10.1590/s0074-02762010000200022),
  [10.1177/1087057114550585](https://doi.org/10.1177/1087057114550585),
  [10.1017/s0031182017001469](https://doi.org/10.1017/s0031182017001469). These argue the bottleneck is
  translational — screening cascades and biomarkers, not an absence of chemistry — which is what the
  trials-per-publication ranking here independently shows.
- Rial et al. (2018), *Clinical and pharmacological profile of benznidazole* —
  [10.1080/17512433.2018.1509704](https://doi.org/10.1080/17512433.2018.1509704). Context on why the
  1970s drugs remain the standard of care.

Our result **extends** this literature by quantifying the gap against a burden-matched denominator rather
than asserting it, and **qualifies** the common framing: relative to equally burdensome diseases *in general*
Chagas is not exceptional, because several other neglected infections are worse off; relative to equally
burdensome diseases *with a commercial market* it is roughly six times under-registered.

## What would change our mind

- **Registry coverage.** If ReBEC, RPCEC and other Latin American national registries contain a substantial
  number of Chagas interventional studies absent from ClinicalTrials.gov, the rate ratio moves toward 1 and
  the headline weakens. This is the first thing a critic should check, and the first thing we would do next.
- **A modern burden denominator.** GBD 2021 Chagas DALYs materially below the WHO GHE 2012 figure of 527,660
  would raise the Chagas rate proportionally; a 50% downward revision would move the rate ratio from 0.171 to
  roughly 0.34, still below 1 but no longer a sixfold gap.
- **Comparator cleaning.** If diphtheria and acute hepatitis C are excluded as mapping artefacts, the pooled
  comparator rate falls; the jackknife says the rate ratio stays below 0.21 when any single comparator is
  dropped, but a simultaneous drop of both was not tested.
- **The trend.** Three or four more years of data, or four or more registrations per year sustained, would
  push the slope interval above zero and falsify H1b.

## Next steps

1. Repeat the count against ReBEC and the WHO ICTRP export to bound the registry-coverage limitation, which
   is the dominant uncertainty. ICTRP has no public API, so this needs a manual data drop.
2. Re-run with GBD 2021 DALYs as the denominator and report both.
3. Drill into sponsor class and phase: the policy question is not only how many Chagas trials exist but how
   many are industry-sponsored interventional drug trials rather than academic observational follow-ups.
4. Explain the Mexico anomaly — 1 registration against a large endemic burden — which is a country-level
   research-capacity question rather than a pipeline question.

---

*Figures:* `figures/trials_per_daly.png`, `figures/chagas_trend.png`, `figures/chagas_share.png`,
`figures/triangulation.png`. *Reproduce with*
`.venv/bin/python briefs/chagas-trial-drought/analysis.py --out briefs/chagas-trial-drought`.
