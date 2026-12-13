# Is the Chagas disease trial pipeline proportionate to its burden?

**Slug:** `chagas-trial-drought`

## Question
How many interventional trials registered on ClinicalTrials.gov target Chagas disease compared with diseases of similar global DALY burden, per unit of burden, and has the Chagas registration rate risen, fallen or stayed flat across 2005-2025?

## Why it matters
Chagas affects roughly 6-7 million people, almost all in Latin America, and is treated with two drugs from the 1970s. Quantifying the pipeline gap against a burden denominator turns a widely repeated qualitative claim into a number funders can act on.

## Suggested data & approach
Trials.count(query_cond=...) for Chagas and a pre-registered comparator set of diseases with comparable DALYs (take burden from WHO GHO or a cited GBD figure in the brief; cite the source). Trials per 100k DALYs with Wilson/Poisson CIs. Registration-rate trend: studies(fields incl. StartDate) bucketed by year, Theil-Sen slope with year-block bootstrap. Record-bias control: registration practice changed in 2005, so run the trend on 2008-2025 as the primary window and 2005-2025 as sensitivity. Triangulate the pipeline claim against Europe PMC publication counts for the same diseases.

## Countries in scope
AR, BO, BR, CO, MX, PY

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
