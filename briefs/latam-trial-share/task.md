# What share of the world's clinical trials actually run in Latin America?

**Slug:** `latam-trial-share`

## Question
Among interventional trials registered 2015-2025, what fraction list at least one site in a Latin American country, broken down by phase and sponsor class, and how does that fraction compare with the region's share of world population?

## Why it matters
Trial siting determines whose biology drugs are tested on and which populations get early access. A per-phase, per-sponsor breakdown shows whether the region is used mainly for late-phase recruitment rather than early-phase science.

## Suggested data & approach
Trials.by_country(LATAM_COUNTRIES, query_term/filters for interventional studies 2015-2025) plus a global denominator from Trials.count on the same filters. Note that multi-country trials count once per country, so report both a per-country tally and a de-duplicated set of NCT IDs (studies(fields=['NCTId','LocationCountry','Phase','LeadSponsorClass','StartDate'])). Proportions with Wilson CIs; compare against the region's ~8.3% share of world population (cite the source). Sensitivity: 2020-2025 only; industry vs non-industry sponsors separately.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
