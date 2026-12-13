# How much do CPIC-defining SNP frequencies diverge between gnomAD amr and nfe?

**Status:** inconclusive · **Confidence:** 0.38 · **Runtime:** 6.8 s · **Exploratory supplements flagged in** `result.json`

## Question

For a pre-registered panel of pharmacogenes, how much do gnomAD allele frequencies in the admixed American (`amr`) sample set diverge from non-Finnish European (`nfe`) on CPIC-defining SNPs matched by GRCh38 nucleotide, and what fraction show ≥5 pp gaps with Newcombe uncertainty excluding zero? This is **SNP-level allele-frequency comparability**, not diplotype-level proof that dosing guidelines “transfer.”

## Why it matters for Latin America

Dosing algorithms for clopidogrel, warfarin, fluoropyrimidines, thiopurines, and related drugs are largely calibrated on European-ancestry cohorts. Latin American patients carry admixed ancestry that is poorly represented in discovery studies. Large shifts at CPIC-defining nucleotides between `amr` and `nfe` are a necessary (not sufficient) condition for different genotype-guided error rates.

## Pre-registered hypothesis

European-calibrated pharmacogenomic dosing guidance transfers to gnomAD’s `amr` sample set without large allele-frequency shifts: fewer than 15% of CPIC star-allele-defining variants show an absolute `amr`–`nfe` gap of at least 5 percentage points with a 95% Newcombe interval excluding zero. Primary estimand: `p_actionable` among mapped panel variants with `AN >= 1000` in both groups; **Wilson 95% CI** on `p_actionable` is the pre-registered null test against `p <= 0.15`.

**Confirmatory decision rule for a future replication:** restrict the denominator to variants with `max(AF_amr, AF_nfe) >= 0.05` (variants that can reach a 5 pp gap) *before* testing `p <= 0.15`, or pre-register a panel of CPIC non–normal-function defining alleles only.

## Data

- **gnomAD v4.1** (GraphQL): eight genes; exome counts when present, else genome; `amr` and `nfe` only.
- **CPIC allele-definition tables**: 432 unique rsIDs; each mapped to the gnomAD record whose `variant_id` matches the CPIC GRCh38 change (coordinate lookup when needed).
- **GWAS Catalog v2**: 132 pharmacogenomics-trait studies for representation triangulation.
- **Ensembl REST**: 1000 Genomes phase 3 AMR alternate-allele frequencies for three landmark variants.

`amr` is gnomAD’s **Admixed American genetic-ancestry sample set**, not a national Latin American population. The `countries` field in `result.json` lists ISO codes **in scope** for the task (Latin America and the Caribbean); it is **not** inferred from GWAS free text.

## Method

Per CPIC defining SNP: `AF = AC/AN`, Wilson intervals on each arm, Newcombe 95% intervals on `AF_amr − AF_nfe`. **Actionable divergence** means `|AF_amr − AF_nfe| ≥ 0.05` and the Newcombe interval excludes zero. `p_actionable` on the full panel is tested with a **Wilson 95% CI** against 0.15; a **gene-clustered bootstrap** on `p_actionable` is reported secondarily. Mean `|ΔAF|` uses gene-clustered bootstrap. Benjamini–Hochberg FDR is applied across all 363 Fisher tests; the ≥5 pp filter on BH hits is post hoc. gnomAD `segdup`/`lcr` flags and a landmark CPIC function table define a **clinical subset** of actionable SNPs (excluding normal-function landmarks such as DPYD p.I543V).

## Results

**Pre-registered (vacuous denominator):** Among **363** mapped SNPs, **13** (**0.0358**) are actionable; Wilson 95% CI **[0.0210, 0.0603]** (gene-cluster bootstrap **[0.0147, 0.0528]**). **339** SNPs have both arms below 5% AF, so only **24** can reach the 5 pp rule; status is **inconclusive** with decision `vacuous_null_denominator` — the 15% Wilson test cannot reject transfer on this denominator.

**Exploratory (eligible SNPs):** Among the **24** SNPs with `max(AF_amr, AF_nfe) ≥ 0.05`, **13** are actionable (**0.5417**, Wilson CI **[0.3507, 0.7211]**), which **would reject** `p <= 0.15` if this denominator were pre-registered.

Mean absolute gap **0.0048** (bootstrap CI **[0.0021, 0.0066]**). After excluding gnomAD `segdup`/`lcr` sites and CPIC normal-function landmarks, **2** actionable variants remain: **CYP2C19** rs12248560 (*17) and **NUDT15** rs116855232 (*3). Seven of the 13 actionable SNPs carry `segdup` (all **CYP2D6**). Landmark knife-edge: CYP2C19*2 (rs4244285) **|Δ|=0.042** (5 pp: no); SLCO1B1 c.521T>C (rs4149056) **|Δ|=0.032** (5 pp: no).

Panel `amr` allele-number share **0.0387** on the 0–1 scale.

## Sensitivity & triangulation

| Analysis | Result | Holds |
|----------|--------|-------|
| `AN ≥ 5000` | 13/363; Wilson [0.021, 0.060] | yes |
| Exclude `CYP2D6` | 6/241; Wilson [0.011, 0.053] | yes |
| GWAS PGx vs `amr` share | LA-inclusive cohorts 6/77 (7.8%); `amr` AN share 3.9% | no |
| Exploratory: max AF ≥ 5% | 13/24; Wilson [0.351, 0.721] | yes |
| Exploratory: max AF ≥ 1% | 13/35; Wilson [0.232, 0.537] | yes |
| Exclude `segdup`/`lcr` | 6/234; Wilson [0.012, 0.055] | yes |
| Landmark thresholds | *2 and c.521 just under 5 pp; *17 and NUDT15*3 over | yes |
| gnomAD vs 1KG AMR | See `result.json` sensitivity (Ensembl phase 3 AMR) | yes |

GWAS triangulation **does not hold** its pre-registered rule (7.8% is not below half of 3.9%). Figure 4 uses **separate panels** with Wilson (GWAS) and gene-bootstrap (`amr` share) intervals.

## Limitations

- `amr` is not a proxy for any country; African-admixed Latin America is poorly represented (e.g. G6PD A− rs1050828 `amr` AF **0.0049**).
- Star alleles are haplotypes; SNPs are analysed independently.
- **69** unmapped CPIC rsIDs: **22** indel/SV (including CYP2D6*5 deletion rs5030655), **43** SNVs absent from gnomAD, **4** other (see `result.json` provenance `unmapped_breakdown`).
- No diplotype or CYP2D6 CNV caller.

## Related work

Peer-reviewed papers with verified DOIs are in `result.json` `related_work`, including gnomAD v4 (10.1038/s41586-023-06045-0) and the CPIC SLCO1B1–simvastatin guideline (10.1038/clpt.2012.57), cited for the **c.521T>C** rule rather than as proof of European-centric implementation failure.

## What would change our mind

- Pre-registered eligible denominator with Wilson lower bound on `p_actionable` above 0.15.
- Haplotype-resolved frequencies in Latin American biobanks.
- Outcome-linked dosing errors by ancestry.

## Next steps

Star-allele imputation in regional cohorts; repeat on diplotypes for `CYP2C19`, `DPYD`, and `TPMT`; link landmark alleles to formulary drugs.

## Revision notes

- **Status/decision:** Full-panel Wilson test marked **inconclusive** (`vacuous_null_denominator`) because **339/363** SNPs cannot reach 5 pp; exploratory **13/24** (Wilson **[0.3507, 0.7211]**) reported separately.
- **Clinical subset:** Exclude gnomAD `segdup`/`lcr` and CPIC normal-function landmarks → **2** actionable SNPs (*17, NUDT15*3).
- **Figures:** Fig 2 uses max AF ≥ 5% and within-gene iid bootstraps; fig 3 forest excludes segdup/normal landmarks; fig 4 split panels with Wilson on GWAS.
- **Countries:** Removed false MX fallback; `countries` is analytical scope, not GWAS attribution.
- **Unmapped rsIDs:** Split into indel/SV, absent SNV, repeat/complex, other.
- **Triangulation:** Ensembl 1000 Genomes phase 3 AMR checks on landmark alleles; confidence **0.38**.
