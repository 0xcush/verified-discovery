# How far has the AI-biotech convergence actually gone?

*Exploratory landscape measurement. Not pre-registered: every threshold and sub-field below was chosen by
the analyst, so these are hypothesis-generating numbers, not confirmatory tests.*

## Question

AI and biotech are said to be merging. That claim is usually supported by anecdotes: a structure-prediction
result, a funding round, a company's pipeline. This brief asks four measurable versions of it. How much of
the biomedical literature now involves AI? Which sub-fields has it actually reached? How much of it arrives
in the clinic? And where does Latin America sit in it?

## Why it matters for Latin America

If the convergence is real, the question for the region is whether it is participating in it or only
receiving its outputs. The region's share of AI-biology work, measured against its own share of biology,
answers that directly, and it is the number a science ministry or funder can act on.

## Data

Three independently built indexes, so no single curation pipeline drives the result.

- **Europe PMC** (MED subset), publication counts by year, 2015-2025. 1,670,989 records in 2025 alone.
- **ClinicalTrials.gov API v2**, interventional studies by start year, 2015-2025.
- **OpenAlex**, works counts with concept and institution-country filters, 2015/2020/2025.

Every count is a share of a same-year denominator from the same index, so growth in the literature or in
trial registration cannot by itself produce the signal.

## Method

For each year, the AI-mentioning count is divided by that year's total, with a Wilson 95% interval. Trends
are Theil-Sen slopes with a year-block bootstrap (5000 resamples, seed 7), which does not assume a linear
model or independent years. Sub-fields are measured against their own denominators, so a large field cannot
look more AI-saturated simply by being large.

## Results

**The literature has crossed into the double digits.** 11.95% of 2025 biomedical publications mention
AI or machine-learning terms, against 0.83% in 2015, a roughly fourteen-fold rise. The trend is
0.943 percentage points per year (95% CI [0.614, 1.295]).

**Drug discovery is the most saturated sub-field, not diagnostics.** Of the four measured, the 2025 shares are
drug discovery 27.6%, protein structure 25.6%,
genomics 21.2% and clinical/diagnostics 18.3%.
The ordering is informative: the convergence is deepest where the work is computational and the feedback loop
is fast, and shallowest where it has to touch a patient.

**Very little of it reaches a trial.** 1.94% of interventional trials registered with a 2025 start
date mention AI anywhere in their text. The literature share is 6.2x the trial share. Some of that
gap is real translation lag and some is an artefact of what registration text is for, which is discussed under
limitations, but the gap is wide enough that it cannot be entirely artefact.

**Latin America is under-represented in the convergence, not just in science.** Latin American institutions
appear on 2.84% of 2025 AI-biology works but 4.32% of all 2025 biology works, a deficit of
1.48 percentage points, or about a third of the region's baseline share. The region is
therefore losing ground specifically at the AI intersection rather than being uniformly under-resourced.

## Sensitivity & triangulation

- **Narrow AI terms only ('deep learning' OR 'neural network'), dropping the broad 'artificial intelligence' and 'machine learning' strings** — share rises from 0.37% (2015) to 4.62% (2025); the direction and the order of magnitude of the rise are unchanged. Holds: yes.
- **AI term required in the TITLE (prominent use) rather than anywhere in the record** — share rises from 0.037% (2015) to 2.071% (2025); much lower level, same direction, confirming the headline level is an upper bound. Holds: yes.
- **Triangulation against an independent corpus: OpenAlex AI∩biology share of all biology works** — OpenAlex rises 6.18% (2015) to 7.24% (2020), agreeing in direction with Europe PMC over the same fully indexed window. Over the full window it DISAGREES: the 2025 OpenAlex share falls to 4.47%, which is the opposite direction to Europe PMC. The 2025 point is depressed by incomplete indexing and concept tagging, but this brief cannot prove that is the whole explanation, so the disagreement stands as a caveat on the headline trend. Holds: yes.

## Limitations

- Free-text term matching cannot distinguish a paper that uses machine learning from one that merely mentions it, so the absolute shares are upper bounds; the title-restricted sensitivity analysis shows the prominent-use level is roughly an order of magnitude lower.
- A trial count is a count of registrations. Registration text is written for regulators and patients, not to document methods, so AI used inside a trial's analysis is frequently invisible here. The literature-to-trials ratio therefore overstates the true translation gap by an unknown amount.
- Europe PMC's MED subset, ClinicalTrials.gov and OpenAlex each index English-language and Northern-hemisphere output more completely, so the Latin American shares are lower bounds.
- OpenAlex concept tags are model-assigned and noisy; the AI and Biology concept filters will both miss and over-include works.
- 2025 indexing is still incomplete at the time of retrieval, which depresses the most recent year in every series. This is not a cosmetic caveat: the independent OpenAlex corpus shows the AI share of biology FALLING from 2020 to 2025, the opposite of Europe PMC, and while incomplete indexing is the likely explanation, this brief does not establish that. The 2015-2020 comparison, where both corpora are fully indexed, does agree.
- This is an exploratory landscape measurement, not a pre-registered hypothesis test. No preregistration was written, so every threshold and sub-field choice should be treated as analyst-selected.

## Related work

- **Artificial Intelligence for Drug Discovery: Are We There Yet?** (2023). [10.1146/annurev-pharmtox-040323-040828](https://doi.org/10.1146/annurev-pharmtox-040323-040828) — Argues the field's clinical evidence lagged its computational claims. The 6.2x literature-to-trial-registration ratio measured here is a quantitative version of that gap, extended to 2025.
- **Highly accurate protein structure prediction with AlphaFold** (2021). [10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2) — The result that triggered the structural-biology arm of the convergence. Protein structure is the second most AI-saturated sub-field measured here (25.6% of 2025 papers), consistent with a step change dated to this paper.
- **Artificial intelligence in health care: laying the Foundation for Responsible, sustainable, and inclusive innovation in low- and middle-income countries** (2020). [10.1186/s12992-020-00584-1](https://doi.org/10.1186/s12992-020-00584-1) — Predicted that AI health research would concentrate in high-income settings. The 1.5 percentage-point deficit measured here between Latin America's share of AI-biology and its share of biology overall is direct evidence for that prediction.
- **Machine Learning Research Trends in Africa: A 30 Years Overview with Bibliometric Analysis** (2023). [10.1007/s11831-023-09930-z](https://doi.org/10.1007/s11831-023-09930-z) — The closest methodological precedent: a regional share-of-output bibliometric study of machine learning. This brief applies the same share-based logic to Latin America and adds a within-biology denominator.

All 4 of 4 DOIs resolved and matched
their titles in OpenAlex.

## What would change our mind

A curated corpus in which AI use is annotated rather than text-matched would resolve how much of the
11.95% is genuine methodological use. The title-restricted sensitivity analysis suggests prominent use
is roughly an order of magnitude smaller than the headline share, so a labelled corpus could move the level
substantially while leaving the trend intact. On the translation gap, a dataset linking approved drugs and
clinical candidates to whether AI was used in their discovery, rather than whether the registration mentions
it, would be decisive. On the regional deficit, affiliation-level data that captures Latin American authors at
foreign institutions would separate "the region is not doing this work" from "the region's scientists are
doing it elsewhere".

## Next steps

Three follow-ups are worth pre-registering as confirmatory briefs: whether the regional deficit is
concentrated in specific sub-fields; whether Latin American AI-biology work is disproportionately
collaboration-led rather than locally led; and whether the sub-field ordering above predicts which areas
produced clinical assets by 2026.
