# Does gnomAD's exome/genome split change a pharmacogenomic ancestry contrast?

**Slug:** `gnomad-call-set-confound`

## Question
Across the CPIC pharmacogenes, how much of a per-ancestry allele-frequency contrast between the admixed American (amr) and non-Finnish European (nfe) groups depends on which gnomAD v4 call set a variant's counts came from — and does any published-style conclusion flip when the exome and genome rows are analysed separately rather than pooled?

## Why it matters
Two briefs in this repository compare allele frequencies across gnomAD ancestry groups, and both take the contrast WITHIN a variant, where the two groups share a call set and the question does not arise. Any brief that aggregates ACROSS variants is pooling two denominators, and the difference is large: measured on CYP2C9 on 2026-10-17, 821 of 869 canonical missense rows come from the exome call set at a median allele number of 1,461,604 and 48 from the genome call set at 152,156 — a 9.6-fold difference in sample size inside one gene. The group SET differs too: the genome call set carries 10 ancestry groups including `ami` (Amish) and the exome call set 9, so summing counts over the documented groups comes up short on exactly the genome rows. Whether that matters for a pharmacogenomic claim about Latin American populations is unknown, and it is cheap to find out.

## Suggested data & approach
Use `from bio.genomics import GnomAD, ANCESTRY, ANCESTRY_BY_CALL_SET`. `missense_table` returns `(rows, meta)` and the meta now carries `n_exome`, `n_genome`, `an_median_exome`, `an_median_genome` and `an_median_ratio`; every row carries `source`. Read the module docstring first.

Pre-register: (a) the gene panel — the CPIC pharmacogenes, each named; (b) the primary estimand as the DIFFERENCE between the amr-vs-nfe contrast computed on pooled rows and the same contrast computed within each call set, not either contrast on its own; (c) the decision rule, e.g. the 95% clustered-bootstrap interval of that difference excludes zero; (d) the sensitivity analyses, which must include dropping `ami` and keeping it.

Four things decide whether this is any good. First, cluster on the variant: several rows can describe one protein change and the two ancestry groups on one row are not independent observations — pass the per-row key to `stats.bootstrap_ci(..., cluster=...)`. Second, an allele number of zero means the group was not called, and `af` is None rather than 0.0; a None is not a frequency of zero and must not be averaged as one. Third, report the identifier-mapping losses `missense_table` gives you — `n_unparsed_hgvsp` and `n_dropped_non_canonical` — because protein coordinates are only valid for the transcript the variant was annotated against. Fourth, this is a question about a DATA ARTEFACT, not about ancestry: gnomAD's `amr` label is an admixed-American sample set and is not a Latin American population, and nothing here can support a claim about any population's pharmacogenomic risk. Say so explicitly, and keep the conclusion methodological.

Triangulate against a second gene set outside pharmacogenetics (any panel where the exome/genome mix differs) and report whether the effect size is similar. Public aggregate records only.

## Countries in scope
all LATAM

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
