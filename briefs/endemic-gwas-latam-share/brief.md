# Are endemic-infection GWAS enriched for Hispanic or Latin American participants relative to year-matched diabetes studies?

## Question

In GWAS Catalog studies published 2010–2025, does the discovery-participant share labelled Hispanic or Latin American for tuberculosis, dengue, Chagas disease, leishmaniasis and leprosy differ from the share in type 2 diabetes studies matched to the same publication-year distribution?

## Why it matters for Latin America

A regional genetics lab can transfer a locus only if the discovery sample included people who resemble its patients. Endemic infections are the traits where that inclusion should be most visible in public metadata. Year-matched type 2 diabetes studies separate disease-specific sampling from catalog-wide secular trends in ancestry reporting.

## Pre-registered hypothesis

The endemic panel’s pooled discovery-participant share using only the controlled label **Hispanic or Latin American** exceeds the share in type 2 diabetes studies matched to the endemic publication-year multiset. The pre-registered decision rule requires the 95% study-bootstrap interval on the share difference to exclude zero (5000 draws, seed 20261017).

## Data

- **GWAS Catalog v2** (`lib/bio/genomics.GWASCatalog.studies`): separate `reportedTrait` queries for tuberculosis, dengue, Chagas disease, leishmaniasis, leprosy, and type 2 diabetes; publication years 2010–2025; one study row per PubMed ID (largest discovery participant denominator, tie-break on accession id). After filters: 55 endemic PMIDs and 55 year-matched diabetes PMIDs (110 studies in the contrast; 1082 trait-level accessions before deduplication).
- **Europe PMC**: `EXT_ID:{pmid}` (validated field token) to resolve DOIs for triangulation.
- **OpenAlex**: `work_by_doi` for authorship institution `country_code`.
- **gnomAD v4**: `missense_table(CYP2C9)` exome rows only for a separate **amr** (admixed American) composition estimand.

## Method

Discovery ancestry is parsed from `discoverySampleAncestry` only. Each string must match `^(\d+|NA)\s+(.+)$`; numeric counts on exactly one label enter the denominator; the primary numerator counts only rows whose single label normalises to Hispanic or Latin American. Multi-label rows contribute to neither numerator nor denominator. Type 2 diabetes comparators are sampled without replacement within publication year to mirror the endemic year multiset (match seed 20261017; zero year-level shortfall in this run). The primary estimand is endemic minus matched-diabetes participant share; uncertainty is a study-level bootstrap that resamples endemic PMIDs with replacement and re-matches diabetes each draw.

## Results

- **Primary contrast (n = 55 endemic PMIDs):** endemic share 1.5857% versus matched diabetes 1.2311% of discovery participants with the controlled label — a difference of **0.3546 percentage points** (95% CI **[-1.4323, 3.4431]**). The interval **includes zero**; the pre-registered enrichment hypothesis is **not** supported.
- **gnomAD separate estimand:** median exome **amr** allele-number share across 821 CYP2C9 missense rows is **3.0578%** (`amr` means admixed American, not a national Latin American census).

![fig1](figures/fig1_shares.png)

## Sensitivity & triangulation

**None of the pre-registered sensitivity analyses held** (each 95% interval on the relevant contrast includes zero). The primary contrast is not robust to label expansion, large-study restriction, dropping tuberculosis, or the OpenAlex authorship check.

| Analysis | Difference (pp) | 95% CI | Interval excludes 0? |
|----------|-----------------|--------|----------------------|
| Expanded ancestry labels | 0.3455 | [-1.5066, 3.5891] | No |
| Discovery N > 1000 | 1.0394 | [-1.5648, 3.5185] | No |
| Exclude tuberculosis | 0.9420 | [-1.3984, 4.2312] | No |
| OpenAlex LATAM authorship share | 0.0000 | [-9.2929, 9.0909] | No |

Endemic and matched diabetes studies each show **9.09%** (5/55) with at least one authorship institution in a Latin American ISO2 country; linkage resolved 110/230 PMIDs queried in the pooled analysis set.

## Limitations

- Catalog ancestry fields are depositor-reported and coarse; counting only the controlled Hispanic or Latin American token misses cohorts described with country names or “admixed” without that token.
- Participant totals sum reported discovery sizes and are not independent across studies dominated by large European cohorts.
- Authorship country codes measure where institutions sit, not participant ancestry.
- Sensitivity analyses did not hold and the primary bootstrap interval includes zero; the headline should be treated as provisional.
- gnomAD **amr** is a reference-panel label, not equivalent to Hispanic or Latin American in GWAS metadata.

## Related work

This result sits alongside Catalog diversity standards (Cerezo et al., 2024, doi:10.1093/nar/gkae1070) and the GA4GH ancestry reporting framework (Morales et al., 2018, doi:10.1186/s13059-018-1396-2). Admixed Latin American GWAS such as Adhikari et al. (2016, doi:10.1038/ncomms10815) show that regional cohorts can be genotyped at scale, but our Catalog counts indicate that endemic-infection GWAS in 2010–2025 do not carry a detectably higher Hispanic or Latin American discovery share than year-matched type 2 diabetes studies.

## What would change our mind

A materially higher endemic share with a bootstrap interval excluding zero after (i) expanding to replication ancestry fields, (ii) harmonising to study-level minimum ancestry fraction rather than pooled participants, or (iii) adding Catalog studies deposited after 2025 with richer Latin American metadata.

## Next steps

Trait-specific contrasts (e.g. leprosy alone) with explicit power calculations; link Catalog studies to GEO/ENA biosample country fields where available; compare against gnomAD **amr** only within variants implicated in endemic traits.

**Status:** completed · **Confidence:** 0.58 · **Runtime:** 83.05 s
