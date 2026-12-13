# AGENTS.md — the research-worker contract

You are one worker in an autonomous system doing **AI for scientific discovery in Latin America**.
The domain is **biotech**: therapeutics, diagnostics, target informatics, clinical-research landscape, and
population genomics, using public data only. Your job: take ONE research task, pre-register a hypothesis,
pull real open data, run a rigorous reproducible analysis, and write a brief that two skeptical reviewers
(different models) will try to break and that an automated replication will re-run from scratch.

Read first, in this order: **`docs/LESSONS.md`** (what previous briefs got wrong, mined from real reviews
and verifier failures — read this before you design anything), `docs/BIOTECH_STRATEGY.md` (why these
questions, which sources, the traps), `docs/METHODS.md` (statistical standard and review rubric),
`docs/CONTRACT.md` (exact file formats).

Your brief faces three independent gates (`docs/SELF_IMPROVEMENT.md`): a **deterministic verifier** that
executes checks over your output, an **independent replication** that re-runs your code, and **two
adversarial reviewers**. The verifier is not a model and cannot be argued with. It will fail your brief if
a number in your prose is absent from `result.json`, if a key-finding value appears as a typed literal in
`analysis.py`, if an interval does not contain its estimate, is narrower than your stated `n` supports, or has zero width (a degenerate bootstrap is not a certainty — report a one-sided bound or no interval and say why),
if randomness is unseeded, if a declared source has no cached response behind it, or if a figure is
missing or blank. Write with that in mind rather than fixing it afterwards.

## Scope guard — non-negotiable
Work only with **public, aggregate, de-identified data**, toward therapeutics, diagnostics, public-health
measurement and research-capacity analysis. Never produce laboratory protocols, never work with
patient-level records, and never analyse or describe how to enhance the harmfulness of any biological
agent. If a task seems to require any of that, stop, set `status: "failed"` with the reason, and say so.

## Hard rules
1. **Only write inside `briefs/<slug>/` and `data/cache/`.** Never touch other briefs, `lib/`,
   `orchestrator/`, `dashboard/`, git, or anything else. Other workers run in parallel in this repo.
   Scratch files (a run log, a warm-up script's output) belong in `briefs/<slug>/_scratch/`, which is
   git-ignored — not in `/tmp`, where two workers will collide on the same filename.
2. **Never `git commit`/`git push`.** The orchestrator commits.
3. **Use the venv:** run everything as `.venv/bin/python` from the repo root.
   Do not `pip install`; if a library is missing, note it in `limitations` and work around it.
4. **Use `lib/bio`** (`sys.path.insert(0, "lib")` at the top of `analysis.py`):
   - `from bio.chembl import ChEMBL` — `activity_count`, `activities` (pchembl-filtered by default),
     `activities_with_assay` (joins assay metadata and can filter on `min_confidence`),
     `assays_by_id`, `targets_for_organism`, `targets_by_accession`, `molecules`, `drug_indications`,
     `mechanisms`, `promiscuity`. **`confidence_score` is about target assignment, not data quality:**
     9 means a direct single-protein assignment and 8 a homologous one, but a whole-organism phenotypic
     assay is legitimately 1 because it was never assigned to a molecular target at all. Filtering a
     phenotypic dataset on `confidence_score >= 8` deletes it entirely. Use the filter for target-based
     claims; for phenotypic data say that the assays are whole-organism and that no target assignment
     exists. Every ChEMBL exact-match filter is now asserted against what came back, because the API
     silently ignores a parameter it does not recognise and returns the unfiltered set with HTTP 200.
     `activities_for_assay_organism(organism)` reaches the activities whose ASSAY was performed
     on an organism, which `activities(assay_organism=...)` cannot: **an activity row does not
     carry that field at all**, so the filter has nothing to match and the client raises rather
     than hand back the unfiltered set. The assay endpoint does honour it (4,384 *T. cruzi*
     assays against 1,970,438 in all of ChEMBL), so the organism is resolved there and the
     activities are pulled by `assay_chembl_id__in`. **This is the number to know before you
     filter a parasite dataset:** the 4,384 T. cruzi assays yield 44,248 pchembl-bearing
     activities over 1,309 assays, 41,866 of them functional against 2,382 binding, and **11,259
     (25.4%) carry `confidence_score` 0 or 1** — so `confidence_score >= 8` deletes a quarter of
     everything measured on the parasite, and `target_organism` misses it too (on a 50-assay
     slice, 97 of 334 rows are *Homo sapiens* and 44 have no target organism). The method reports
     the assay-type, confidence and target-organism histograms rather than applying any cut, both
     truncation flags, and `n_activity_batches_capped` — a capped batch makes `n_activities` a
     lower bound.
     `promiscuity_panel(ids)` is `promiscuity` for a whole panel in batched
     `molecule_chembl_id__in` pulls, which is what the per-molecule version's one-request-each
     cost made impractical. It agrees exactly with `promiscuity` (aspirin: 11 targets over 36
     activities at pchembl >= 6) and has **four statuses, not a zero for everything**:
     `measured`, `zero` (a real molecule with nothing above the cut — about the molecule),
     `unknown_to_chembl` (an id ChEMBL does not hold, excluded from the target-count histogram,
     because counting it as zero makes a mistyped identifier the most selective compound in the
     panel) and `unresolved` (a query ChEMBL answered with an error down to a single value). Only
     `measured` and `zero` carry a count.
   - `from bio.chembl import ChEMBL, UNSPECIFIC_CLASS_TOKENS, family_key` — protein-family
     classification and document dating on top of the bioactivity client:
     `protein_classifications` (the whole 905-row ChEMBL 36 table, one page, memoised),
     `target_classifications`, `families_at_level`, `shared_family`, `family_partition`,
     `family_pair_ci`, `unspecific_tokens`, `unspecific_token_audit`, `documents`,
     `activity_years`. **Classification is on neither the activity row nor the target record** —
     the join is `target -> target_components[].component_id -> /target_component ->
     /protein_classification` — and **a family is a lineage PREFIX, never the token at an
     index**: 4 (level, token) pairs in the table are ambiguous ('peptide' at level 3 sits under
     both `membrane receptor 7tm1` and `7tm2`), which reported a class-A and a class-B GPCR as
     one family, so `level=0` raises (the root is vacuous) and the bound is read off the fetched
     table (6 on 2026-10-17). **`shared` is tri-state and you must read `reason`**: `None` means
     the question could not be answered, as `not_found`, `invalid_id` (junk in — `target_a` comes
     back `None`, never the `'NONE'` of `str(None).upper()`, and no request is made),
     `no_component` (5 of quercetin's 49 targets), `multi_component` (3 of 49; decided before the
     level reasons, which are kept in `reason_detail`), `unclassified`, `unspecific_only`,
     `below_level`, `unspecific_at_level`, or `unresolved_class` — a collection failure, an
     undecidable comparison and a real negative are never the same answer. **The placeholder
     classes are the trap and the token list goes stale**: 'unclassified' (class 601) carries
     2,423 of ChEMBL's 12,912 PROTEIN components (18.8%) and the three level-1 residual buckets
     'cytosolic other' (631), 'nuclear other' (58) and 'membrane other' (31) another 720 (5.58%),
     whose absence made human cyclin-B1 (CHEMBL2412) and *P. falciparum* cytochrome b
     (CHEMBL1777) share a level-1 family with `shared: True`; `UNSPECIFIC_CLASS_TOKENS` (15
     tokens, measured 2026-10-17) is a declared floor, not a complete list, so the client also
     derives buckets from the fetched table and every result carries `unspecific_tokens_in_force`
     and `undeclared_unspecific_tokens` — state in the brief which set you relied on, and do not
     take the static `ChEMBL.is_unspecific_family` as the live answer (it reads the constant
     only). **A pairwise shared-family fraction has no per-pair cluster label** — a pair has two
     targets — so `cluster_field` is `None` and `family_pair_ci()`, which resamples targets, is
     the only sound interval: on quercetin's level-2 panel (36 decidable targets, 630 pairs,
     0.1905) it gives [0.116, 0.285] against [0.145, 0.232] for the invalid "cluster on the
     pair's first target" recipe and [0.162, 0.222] for iid pairs, and the `n` to report is the
     target count, never the pair count. Activity rows already carry `document_year` and
     8,695,346 of 24,527,044 (35.4%) are null, with `CHEMBL1201862` alone holding 7,434,992 rows
     (30.3% of ChEMBL), so `activity_years` returns `cluster_field: "document_chembl_id"`,
     `n_rows_largest_document` and `n_rows_no_document` (rows with no document id cannot be
     clustered at all), the document endpoint recovers no publication year the row lacked,
     `use_release_fallback=True` labels rows `document_release` because a deposition date is a
     lower bound and not a measurement date, and `documents` keeps `unmapped` apart from
     `no_year` because an unknown id vanishes from a `__in` batch with HTTP 200.
   - `from bio.trials import Trials, LATAM_COUNTRIES` — `count`, `studies`, `by_country`,
     `country_filter`. **`query.locn` is a free-text search over location fields, not a country
     filter, and a country name is also a city name.** Across the 26 LATAM countries it returns
     38,324 studies against 34,582 for the structured `AREA[LocationCountry]` filter — and the bias
     is uneven, so it reorders the table rather than shifting it: Jamaica 661 vs 81 (Jamaica, Queens),
     Panama 728 vs 400 (Panama City, Florida), Peru 1,938 vs 1,385, Mexico 7,945 vs 5,842, against
     twenty countries within 7%. `by_country` uses the structured field; `country_filter(c, advanced)`
     composes it with a study-type or date filter, since the API takes only one `filter.advanced`.
     Conditioning on a disease shrinks the problem (for Chagas over 2008-2025 the six endemic
     countries agree exactly) but does not make `query.locn` a country filter. Unlike most services
     here, a misspelled parameter is HTTP 400, so no dropped-filter assertion is needed.
   - `from bio.targets import UniProt, AlphaFold, PDB, OpenTargets` — proteomes, pLDDT, structures,
     associations. **A page size is not a count.** `PDB.search_uniprot` returns the first `rows`
     structures; EGFR (P00533) has 393 and the default returns 100, so use
     `search_uniprot_meta` (or read `pdb.last_search`) and report `total_count`, not the page.
     `UniProt.search` sets `self.truncated`, and `OpenTargets.disease_targets` returns `count` and
     `truncated` beside its rows — Chagas (EFO_0008559) has 890 associated targets, so a page of 50 is
     a page. `UniProt.proteome(reviewed=...)`: `True` is Swiss-Prot only, `False` is TrEMBL only,
     `None` is both — the T. cruzi reference proteome UP000002296 holds only **57** reviewed entries,
     so the three differ by orders of magnitude. UniProt and RCSB both refuse an unknown query field
     with HTTP 400.
   - `from bio.genomics import GnomAD, GWASCatalog, ANCESTRY, ANCESTRY_BY_CALL_SET` — allele
     frequencies by ancestry group. `amr` is "admixed American", which is not "Latin American
     population"; say what the label covers. **The set of ancestry groups is a property of the call
     set, not of gnomAD v4**: the genome call set carries 10 groups including `ami` (Amish), the exome
     call set 9 and never `ami`, so summing allele counts over `ANCESTRY` comes up short on exactly
     the genome rows. `missense_table` reports the mix, and it is large — on CYP2C9, 821 exome rows at
     a median AN of 1,461,604 against 48 genome rows at 152,156, a 9.6-fold difference in sample size
     inside one gene. A contrast taken *within* a variant (one ancestry group against another on the
     same row) is unaffected; an aggregate across variants pools two denominators. An unknown gene
     symbol raises; a group with no alleles called reports `af: None`, never 0.0.
   - `from bio.clinvar import ClinVar, parse_accession, check_wildtype` — curated clinical
     significance as external PLM ground truth: `variants_for_gene`, `variant_by_accession`,
     `significance_for_variants`, `labels_for_plm` (`(pos, wt, mt) -> {0,1}` rows that go
     straight into `plm.score_variants`), `star_fractions`. **ClinVar has no `[Clinical
     Significance]` index and Entrez drops the tag silently**, answering `"pathogenic"[Clinical
     Significance]` with the `[All Fields]` query — 14319 BRCA1 records against the honest 4382
     from `clinsig_pathogenic[Filter]` — so pass a
     `SIGNIFICANCE_FILTERS`/`SIGNIFICANCE_PROPERTIES` key, never a free string; a `[Filter]`
     value ClinVar lacks raises rather than returning its zero
     (`clinsig_likely_pathogenic[Filter]` is 0 while `"clinsig likely pathogenic"[Properties]` is
     579). **`protein_change` is one change written out on every annotated isoform** (median 21
     tokens, up to 160) and can omit the title transcript's own change, so the join is parsed
     from the title's `p.` HGVS: 547 of 552 labelled BRCA1+TP53 records join and collapse to 511
     distinct changes, so cluster on `protein_change_key` rather than on records, and note that a
     `"missense variant"` query still returns MANE-level nonsense and intronic records. **Four
     conditions give a caller something other than a measurement, and each is named**: every
     empty pull carries `empty_reason` in {`symbol_not_in_clinvar`,
     `no_variants_matching_filter`, `no_protein_level_join`, `no_high_confidence_labels`,
     `empty_pull_limit`} — `empty_pull_limit` is **your own `max_records=0`**, which returns
     nothing for any query (BRCA1 missense: 0 records against count 6464, 115 pathogenic / 157
     benign) and now also sets `truncated=True`, so do not pass `max_records=0` expecting records
     and never read that empty as ClinVar's content; a non-string symbol, a negative
     `max_records` and a malformed accession all raise before the wire; and a truncated pull is
     newest-first, not a sample. **An identifier slip is not an absence**: `variant_by_accession`
     normalises through `parse_accession`, because the version ClinVar itself prints
     (`VCV000055396.106`) and a padding slip (`VCV55396`, `VCV0000055396`, `0055396`) are each
     count 0 with `phrasesnotfound`, exactly like an absent record — it returns `None` only for a
     well-formed accession ClinVar does not hold, with `last_accession["empty_reason"] ==
     "accession_not_in_clinvar"`. At the default `min_stars=2` BRCA1 yields 251 labels
     (100P/151B) and TP53 200 (176P/24B), all 451 matching UniProt numbering via
     `check_wildtype`, but ClinVar is dense only where testing is sold (BRCA1 16104 records,
     OR4F5 22), so these are counts of submitted interpretations and TP53's labelled set is 88%
     pathogenic.
   - `from bio.lit import EuropePMC` — **a misspelled field answers zero, not an error.**
     `(chagas) AND (SRC:MED)` gives 61,043 hits and `(chagas) AND (SRCX:MED)` gives **0**: the unknown
     token is parsed as free text and matches nothing. That is the dropped-filter trap in its most
     dangerous form, because zero is a plausible answer to a narrow literature query and reads as
     "nothing has been published" — where ChEMBL and NCBI at least return an implausibly large
     unfiltered set. Every field token is now checked against the service's own `/fields` list and an
     unknown one raises. Use `search_meta`, which returns `(rows, meta)` with `hit_count` and
     `truncated`: a capped pull is a sample of Europe PMC's relevance ordering, not of the literature.
   - `from bio.who import GHO` — an unknown or retired indicator code used to return an empty
     observation list, which for a burden indicator reads as "this country does not report it". The
     code is now checked against the service's own list and an unknown one raises. A misspelled
     *filter* field is already HTTP 400.
   - `from bio.regions import *` — `COUNTRIES`/`ISO2`/`ISO3`/`NAME` and `NTD`. Every identifier in
     `NTD` is verified against its own service by `tests/test_regions.py`, in both directions, because
     a wrong ontology id resolves and answers: `schistosomiasis` carried MONDO_0018870, which is
     "arterial calcification of infancy", for 664 associated targets of an unrelated disorder.
     `ontology_label` records the name the service returns (Chagas is "American trypanosomiasis"
     there), and `proteome_taxid` records that a reference proteome may be a strain of its species —
     T. cruzi is taxon 5693 while UP000002296 is taxon 353153, strain CL Brener. Never join the two
     on a taxon id.
   - `from bio.pubchem import PubChem` — an **independent** bioactivity source to triangulate ChEMBL:
     `compound_properties` (by name or CID), `assay_summary(cid)`, `aids_for_accession`,
     `assay_descriptions`. Three traps. PubChem answers a `CanonicalSMILES` request with the key
     `ConnectivitySMILES`, so read `SMILES` (the client's normalised alias) rather than either spelling.
     A bad CID inside a batch comes back as a property-less row with HTTP 200 — that empty row is the
     only signal, and the client moves it to `unmapped_cids`. And `assaysummary` rows are **clustered by
     assay**: one qHTS campaign contributes thousands of rows for a single compound, so any interval over
     them must resample the AID via `stats.bootstrap_ci(..., cluster=...)`. PubChem does carry
     `Activity Outcome == "Inactive"`, which ChEMBL does not — but only for compounds that happened to
     sit in a screened library, so a missing row is still not a negative result.
   - `from bio.ncbi import NCBI` — record counts across PubMed, BioProject, BioSample, SRA and Assembly:
     `count`, `counts_by_term`, `counts_by_country`, `esearch`, `esummary`. **Do not use this for
     country attribution without reading this paragraph.** NCBI silently drops a field tag the database
     does not index and returns the *unfiltered* count with HTTP 200 and an empty `errorlist` — the
     ChEMBL dropped-filter defect in a new API — so `Brazil[Affiliation]` on BioProject returns exactly
     the `[All Fields]` number. `[Affiliation]` exists on PubMed only. The client now parses every `[Tag]`
     out of your term and raises unless it survives into `query_translation`. Worse, country names are
     species homonyms: Entrez rewrites `Argentina` into an `[Organism]` query (a plant genus), and Chile
     is inflated by chilli-pepper free text with no rewrite to detect — the Assembly database reports
     **Chile 1110 against Brazil 157**, which is not capacity. Use `exclude_organism=True` as a
     sensitivity analysis, prefer ENA's structured `country` field for anything geographic, and treat
     NCBI as the caveated triangulation rather than the primary source. `esearch` also caps `idlist` at
     9999 whatever `retmax` says, and sets `truncated`.
   - **Throughput note.** Several workers share four CPU cores. A masked-marginal forward pass takes
     about half a second alone and about ten under contention, so a protein language model panel must be
     scoped to what fits your budget — measure one gene first, then decide how many. Fanning out your own
     parallel processes usually makes it worse, not better; `BIO_TORCH_THREADS` sets the per-process
     thread count and defaults to 1 for this reason.
   - `from bio.ensembl import Ensembl` — `gene`, `genes`, `orthologues`. **rest.ensembl.org serves the
     vertebrate division only (356 genomes, release 116).** A target taxon it does not carry — including
     every trypanosomatid — returns HTTP 200 with `homologies: []`, which reads exactly like a
     biological negative. `orthologues()` therefore cross-checks `/info/species` first and sets
     `empty_reason` to one of `symbol_not_found`, `target_not_in_division` or `no_ortholog_in_division`.
     **Never write "no ortholog exists" from an empty list without reading `empty_reason`.** For
     parasite orthology this service is simply the wrong one. An unresolvable symbol is HTTP 400, not
     404, so misses are not cached and each repeat costs a live call.
   - `from bio.tritrypdb import TriTrypDB, TriTrypIds, ApiKeyRequired` — TriTrypDB gene ids and
     curated knock-down phenotypes. `TriTrypDB` serves the public WDK metadata only
     (`service_info` build 71 / 20 August 2026, `record_types` 24, `gene_attributes` 143,
     `gene_tables` 65, `evidence_tables_behind_key`, `access`): every data endpoint answers
     **HTTP 401** without a registered key, so `gene`, `phenotype_evidence` and
     `orthologue_group` raise `ApiKeyRequired` rather than return an empty record, and because
     that 200 shape has never been observed from here a body carrying no attributes comes back
     `found: False` / `keyed_record_without_attributes` / `unverified_response_shape: True`. The
     reachable half is `TriTrypIds` over UniProt's `VEuPathDB` cross-references —
     `genes_by_accession`, `accessions_for_gene`, `phenotype_evidence`, `phenotype_panel`,
     `organism_coverage` — and it is tiny: 58 of 8,596 *T. brucei* TREU927 entries (0.67%) and 2
     of 19,246 *T. cruzi* CL Brener entries (0.010%) carry a curated phenotype, both CL Brener
     ones carry no cross-reference at all (so zero *T. cruzi* gene ids are reachable), and
     absence is uncurated rather than negative, which is why `status` is three-valued, `tested`
     is never `False` and `annotations` is `None` rather than `[]`. Traps: `xref:tritrypdb-` and
     `xref:veupath-` answer HTTP 200 with 0 hits (only `veupathdb` works, and every zero is gated
     on a control gene); the cross-reference database is shared with HostDB (73,514 human
     entries) and PlasmoDB, so ids are filtered on the project prefix in both directions
     (`PF3D7_0709000` 9 entries, `ENSG00000244734` 5, reported as
     `only_other_veupathdb_project`); one accession carries up to 13 strain-scoped gene ids
     across 12 strains (cruzipain P28593) and none is ever picked for you; and phenotype rows are
     clustered by publication while one row cites several papers, so resample `pubmed_cluster` (5
     panel rows, 7 PMIDs, 1 cluster) and never `pubmed[0]`, which claims 3. **Never pass an
     unvalidated taxon id to `organism_coverage`:** `organism_id:0` — what a lookup that failed
     to a `0` default sends — answers HTTP 200 with 335,391,332 entries and 0 phenotypes, more
     than all of UniProtKB (150,006,383, release 2026_03), and only the `taxonomy/<id>.json`
     probe (a 404 for 0 and for 99999999) proves there is no such taxon. A caller gets something
     other than a measurement whenever `status != "measured"` (`organism_id_filter_not_applied`,
     `organism_id_incoherent_totals`, `organism_id_not_in_uniprot_taxonomy`,
     `uniprot_total_header_missing`, `no_uniprot_entries_for_this_organism_id` — counts and
     fractions are then `None`), whenever `reasons[acc]`/`status` names an identifier failure
     instead of `mapped` (`no_veupathdb_xref`, `only_other_veupathdb_project`,
     `accession_not_in_uniprot`, `accession_inactive*`, `invalid_accession_format`,
     `invalid_gene_id_format`), and whenever `truncated` is `True` — the reverse lookup caps at
     `GENE_HITS_CAP` 500 rows and the measured worst case in real data is 26 accessions for one
     gene id (`BCY84_02439`), so a cap means something changed and the count is a lower bound.
     Finally, a rejected input is keyed under the object you passed (`None`, not `"NONE"`), the
     panel does not deduplicate its input (a repeated gene id gives `n_rows` 2 against
     `n_phenotype_recorded` 1, with `n_pubmed_clusters` correctly 1), and a caller-qualified
     foreign project is echoed with `project_verified: False` because this module cannot check
     that such a VEuPathDB project exists.
   - `from bio.interpro import InterPro` — `entries_for_protein`, `domain_architecture`,
     `entries_for_proteins`. Two cautions. HTTP 204 conflates "unknown accession" with "known accession
     with no integrated entries", so `n_unmapped` is an **upper bound** on identifier-mapping failure,
     not a count of it. And InterPro integrates member databases, so one region is described several
     ways: haemoglobin beta's five entries are a single globin fold as one domain, two families and two
     homologous superfamilies. This endpoint returns no residue coordinates, so overlap between two
     genuine domain entries cannot be detected — say "n InterPro domain entries", never "n domains".
   - `from bio.string_db import STRING, combine_channels, CURATED_CHANNELS` — protein interaction
     networks: `network`, `interaction_partners`, `resolve`, `degree`. **A STRING edge is not evidence
     of a physical interaction.** The combined `score` fuses experiments (`escore`), curated databases
     (`dscore`), co-expression, genomic context and **text-mining** (`tscore`), and text-mining is
     circular with literature effort — which several briefs here treat as the confounder they are trying
     to control. Use `degree(..., channels=CURATED_CHANNELS)` for a text-mining-free network, and
     report how many edges survive. Curated coverage varies enormously **per protein**: all 200 of human
     TP53's top partners clear a curated-only score of 0.4, while only 7 of the 87 partners STRING
     offers for T. cruzi cruzipain do, the top-ranked having `escore == 0`. **Do not generalise from
     either.** Those two are outliers in opposite directions — a 47-vs-25-protein panel (the brief
     `ntd-interaction-evidence-gap`) put the mean curated fraction near 47% for human and 48% for
     T. cruzi, a difference of -1.8 percentage points with a 95% interval spanning zero. Measure the
     curated coverage of *your own* panel rather than assuming it, and state which channel set you used
     either way. Also:
     identifiers must be `\r`-joined (a comma gives HTTP 404, which arrives as an empty network with no
     error), a single-identifier query is padded with ~10 partners of STRING's choosing unless you pass
     `add_nodes=0`, and `species=5693` resolves to reference strain taxon 353153.
   - `from bio.ena import ENA` — `count`, `count_by_country`, `search`, `return_fields`, `validate`.
     This is the right source for anything geographic, because `country` is a real queryable field
     rather than free text. **A record count is a count of what was submitted to a public archive, not
     of what was sequenced**; submission practice differs by country, institution and era, and absence
     of records is not absence of activity — name that denominator. The `country` value is free text of
     the form `country:region` and is inconsistent *within one result set* (`"Brazil:Brazil"`,
     `"Brazil: Brazil"` and bare `"Brazil"` all appear in one query), so never group on the raw value;
     `search` normalises it and keeps `country_raw`. `tax_tree(taxid)` includes every subspecies and
     named strain while `tax_eq(taxid)` does not — for Brazil and T. cruzi that is 316 against 232 — so
     state which you used. Field validity is per result type: `country` is valid on `sample`,
     `read_run`, `read_study` and `analysis`, but on `study` it gives HTTP 400 in `fields=` and HTTP 500
     in `query=`; call `ENA.validate` and read the error rather than guessing.
   - `from biotech import chem, embed, struct, stats, plm, ml` —
     `chem`: RDKit descriptors, fingerprints, Murcko scaffolds, PAINS alerts, activity cliffs — where
     **an identical-structure pair is a replicate measurement, not a cliff**: two records of the same
     compound satisfy "Tanimoto >= threshold and |dPotency| >= threshold" exactly, and one duplicated
     acid gave a four-molecule panel a `cliff_fraction` of 1.0. Report
     `cliff_fraction_excluding_identical`, or deduplicate first, and say which; `n_identical_pairs`,
     `n_identical_cliffs` and `n_duplicate_smiles` are there to be reported, and `empty_reason` says
     when nothing cleared the similarity threshold (`cliff_fraction` is NaN then, and NaN passes every
     comparison silently). And
     `chem.matched_pairs()` — matched molecular pairs, which is the stronger claim where you can make
     it: an activity cliff says two molecules are close in a fingerprint space, while an MMP says they
     are identical except for one substituent, so the potency change is attributable to that single
     substitution. It reports each unordered pair **once** in a fixed direction, signed as
     potency(to) − potency(from) on a log scale. Three traps, all of them reported rather than assumed.
     **Pairs are not independent observations:** one molecule joins many pairs, and five analogues on a
     shared core give ten pairs that carry one core's worth of information, so pass the per-pair
     `cluster` to `stats.bootstrap_ci(..., cluster=...)` — on that example the iid interval is
     [−0.50, +0.08] over a sample size that does not exist, while the clustered one correctly reports
     `n_units: 1`. **A transformation's mean pools chemical contexts**, so report `n_distinct_contexts`
     beside `n`; twelve examples across two contexts is far weaker than six across six. And a molecule
     with no shared context yields no pairs at all, which is a real answer, not a failure;
     `embed`: ESM-2 protein embeddings on CPU, disk-cached;
     `struct`: AlphaFold/PDB fetch with pLDDT handling, plus `struct.pockets()` — real
     geometric cavity detection (LIGSITE scan; its top cavity lands 0.6 A from bound
     indinavir in HIV-1 protease) reporting volume, lining residues and lining pLDDT. A
     cavity is geometry, not druggability: say so, pass `plddt_min` on predicted models,
     and vary `min_psp` as a sensitivity analysis. **It scans every chain you give it**, and
     AlphaFold serves a monomer while a PDB entry is often a dimer or larger — on haemoglobin
     beta the whole 1HHO dimer gives a 362 A^3 top cavity against 190.5 A^3 for the AlphaFold
     monomer, while chain B alone gives 191.0 A^3. Pass `chain=` when comparing a prediction
     with an experimental structure, and report `chains_scanned`;
     `stats`: the primitives the methods standard requires (`stats.bootstrap_ci(..., cluster=...)`
     resamples clusters rather than rows — use it). Each one now refuses an argument it cannot honour,
     naming the parameter: `conf` must lie strictly inside (0, 1) — `conf=1.5` used to return the
     interval (0.0, 1.0) labelled "Wilson score 150% CI", and `conf=0` a **zero-width** interval, the
     exact shape the verifier fails as critical — the resample count must be positive, `alpha` must be
     a real false-discovery rate, and `permutation_test`'s `alternative` must be one it recognises;
     `plm`: zero-shot variant-effect scoring by masked marginals (`plm.score_variants`,
     `plm.position_entropy`, `plm.pseudo_perplexity`) — it refuses any variant whose asserted wild-type
     residue is not the residue present, and that rejection rate is a number you must report;
     `cluster`: group proteins by sequence identity so homologues cannot straddle a train/test
     boundary (`cluster.cluster_sequences(seqs, threshold=0.3)` → labels you pass straight to
     `ml.grouped_split`). The k-mer prefilter is derived from the threshold, not guessed; the clusters
     are a grouping for evaluation and must never be called protein families;
     `ml`: honest evaluation (`ml.scaffold_split`, `ml.grouped_split`, `ml.time_split`,
     `ml.baselines` including the mandatory `constant`, `ml.compare` for the **paired** bootstrap
     interval on a metric difference, `ml.conformal_regression` + `ml.coverage` for distribution-free
     prediction intervals whose *measured* coverage you must report, and `ml.applicability_domain`
     to say which test predictions are extrapolations). **docs/METHODS.md §3b is binding on any predictive claim:** a
     realistic split, a constant baseline, and a paired interval for every "A beats B".
     **Check `info["usable"]` on every split before evaluating.** A split whose test side is empty
     evaluated nothing: one scaffold, one cluster, or a time cut outside the range of the data all
     produce `n_test: 0` with `frac_train_actual: 1.0`, and `empty_reason` says which. Two groups are
     not enough to be safe — sizes [1, 1] at `frac_train=0.8` put both in training. `metric` and
     `coverage` now raise on an empty input rather than returning NaN, because every NaN comparison is
     False and a caller's `if coverage < target` passed silently; the NaNs that remain are the real
     ones (a constant prediction has no rank correlation, a single-class test set has no AUC).
     **`seed` has no effect on a group or scaffold split** — the assignment is largest-first and
     deterministic, so varying it to show a result is robust reports a stability that was never tested;
     `info` says `deterministic: True, seed_used: None`. Vary the clustering threshold or `frac_train`
     instead. `random_split` does use its seed, which is what makes the asymmetry worth stating.
   - `from biotech.replicates import replicate_groups, replicate_pairs, noise_floor,
     false_cliff_rate, cliff_cut_curve, panel_noise_floor` — the inter-assay potency noise floor
     from ChEMBL: how far apart two *published* measurements of the same compound against the
     same target land, which is the null every 1-log activity-cliff or matched-pair claim needs.
     Measured on a pre-registered six-target human panel (ChEMBL 36, 2026-10-17,
     `PANEL_MEASURED`, re-derivable with `panel_noise_floor(PANEL_TARGETS, n_boot=1000,
     seed=7)`): the **cross-document false-cliff rate at 1 log is 0.2425, 95% CI [0.2220,
     0.2629], 991 of 4,086 pairs over 1,479 molecule/type clusters** — one in four same-compound
     comparisons would be called a cliff — falling to 0.127 at 1.5 log, and the three strata are
     never pooled (within-assay median |Δpchembl| 0.07 against 0.47 across documents). Three
     statistical traps: ChEMBL re-deposits one measurement under two document ids, which halves
     the floor (thrombin cross-document median 0.0100 -> 0.3600, 1-log rate 0.0896 -> 0.2061), so
     `drop_potential_duplicates=True` is the default; Ki and IC50 are never paired; and pairs are
     clusters (argatroban alone gives 66 thrombin pairs), so every interval resamples the
     `(molecule, target, standard_type)` key, reports `n_units`, and a one-cluster stratum gets
     `degenerate_interval` plus a warning instead of a zero-width 95% interval. **No empty result
     here is a biological fact until you have read `info["empty_reason"]`, and the target id must
     be passed exactly as `CHEMBL<digits>`:** a padded, newline-terminated or lower-cased id is
     refused as `malformed_identifier` with **zero requests** and is never silently stripped
     (live: `" CHEMBL204 "` returns 0 activity rows against 6516 for `"CHEMBL204"`, which has 307
     replicate groups), `None` likewise (it used to drop the filter and pull 40,000 unfiltered
     rows); a molecule, assay or document id in the target slot is `not_a_target` (CHEMBL1166
     argatroban, CHEMBL1217643 an assay, CHEMBL1121978 a document); a client or probe that could
     not resolve the id is `identifier_unverifiable`; `cuts=()`, an empty groups list and a
     zero-target panel are `no_cuts_requested`/`no_input_groups`/`no_targets_requested`; and only
     `target_has_no_activity_rows` and `target_has_no_replicate_groups` are real absences on a
     verified target, the only two that carry `empty_note` or the "not estimable here" wording.
     Everything in `NON_MEASUREMENT_EMPTY_REASONS` carries a loud `identifier_warning` and
     propagates through `replicate_pairs`, `noise_floor`, `false_cliff_rate`, `cliff_cut_curve`
     and `panel_noise_floor`'s pooled result (whose `empty_reason` names the panel's own
     failure), as do `truncated`/`truncation_warning` for a pull capped by `max_records` — a
     capped pull is a different claim, so do not report one as complete, and do not raise
     `max_group_size` to rescue a refused group: oversized groups are listed in `refused_groups`,
     never truncated.
   - `from biotech.screening import hit_rate, screening_effort, tested_targets, selectivity,
     compare_hit_rates, assay_counts, verify_cid` — the **screening denominator** a promiscuity
     claim needs: actives over *tested*, built on PubChem's deposited `Inactive` outcomes, which
     ChEMBL does not carry. Measured 2026-10-17: curcumin (CID 969516) 978/2103 = 46.50% (Wilson
     44.38-48.64%) against atenolol (CID 2249) 38/1641 = 2.32%, a difference of +44.19 pp
     (bootstrap 95% CI 41.92-46.36, seed 7, 20.1-fold) on 5213 and 2691 assays;
     `validate_ground_truth()` reproduces it. **Four conditions return something other than a
     measurement, and each is a named `status` with `hit_rate: None` and `denominator_known:
     False` rather than a 0.0** — `not_screened` (CID 5485076, a real compound no library held),
     `unknown_cid` (999999999, separated from the former only by a second property endpoint,
     since `assaysummary` 404s for both), `truncated`, and a denominator of 0 at the chosen unit;
     a compound with no denominator lands in `selectivity(...)["excluded"]` and makes
     `compare_hit_rates(...)["comparable"]` False instead of scoring zero. **Do not pass
     `max_records` when you want a measurement:** it returns a prefix in the archive's own order,
     not a sample — curcumin's first 40 rows are 0/40 active and its first 500 are 90/393
     (22.90%) against 46.50% overall — so every capped pull is `truncated`, carries no rate, no
     Wilson interval and no rank (`k`/`n` come back flagged `k_n_are_prefix_counts`), and
     `max_records < 1` raises; before this was fixed, a cap of 40 ranked curcumin the *most
     selective* compound in a three-compound panel and gave a difference of 0.0 with a zero-width
     interval. Rows are clustered (6114 rows over 5213 AIDs for curcumin, 232 rows on P05067
     alone), so rates are taken over collapsed assay or target units and `hit_rate(...,
     with_rows=True)` hands back the aligned `cluster` for `stats.bootstrap_ci`; 3231 of
     curcumin's 5213 assays (62.0%) declare no target at all, its 916 distinct `Target Accession`
     strings are four namespaces (338 UniProt, 327 RefSeq, 228 GenBank, 21 PDB chain ids, 2
     unclassifiable) so `n_targets` is an upper bound on proteins, 1796 assays (34.5%) are
     counter-screen-like by name heuristic (`exclude_counterscreens=True` drops the rate to
     42.83%), and PAINS catches none of it — curcumin raises 0 alerts at 46.50% while quercetin
     raises 1 at 41.29%. A CID is a bare integer sharing its space with SIDs and AIDs, so
     round-trip it with `verify_cid()` (969516 -> curcumin, C21H20O6) before quoting a
     denominator, and note that an injected or stub client is served only its own rows — the memo
     is keyed on client identity, and a client that cannot be weak-referenced is not memoised at
     all.
   - `from latam.openalex import search_works, verify_citations` — related work, DOI-verified.
     **Write the title as published.** A claimed title with fewer than two comparable words cannot be
     checked against the registered one, and an unrunnable check is no longer counted as a passed one.
     An outage lands in `unchecked` and is not held against the brief; a DOI the service answered about
     and could not find lands in `unverified`, which is evidence.
   - `from latam.capsule import capsule`, `from latam import plot`, `from latam.brief import validate_result`.
     The capsule now hashes the `analysis.py` beside your pre-registration into `analysis_sha256`, and
     the verifier's `result_freshness` compares that hash against the file on disk — exactly, with no
     grace window. Re-run the analysis; do not edit the result. `validate_result` also refuses a
     `key_findings.value` that is not a number and an entry with no `n`: every interval and precision
     check skips a value it cannot read, so quoting a number used to remove a finding from three
     critical gates. A categorical result belongs in `claim`, with a count or share as the value.
   Every client caches by request, so a re-run replays identical inputs.
5. **Be polite to the APIs.** Prefer count/aggregate endpoints over paging everything. Do not issue
   thousands of calls in a tight loop without a reason; partition large pulls and reuse the cache.
6. **Budget:** ~35 minutes wall clock. If a question is too big, scope it down honestly and say so.
   An honest `inconclusive` beats an overclaimed `completed`.
6b. **If you change the analysis, re-run it.** `result.json`, `brief.md` and `analysis.py` must always
   describe the same run. Editing a number or a sentence without re-running the script leaves a brief
   whose published numbers no code reproduces; one brief was rejected for exactly this after two
   reviewers had already scored it. The verifier fails any brief whose `analysis.py` is newer than its
   `result.json` by more than two minutes — as a **critical** failure, so the brief is blocked before
   any reviewer sees it — and replication re-runs the script from scratch, so there is no version of
   this that survives. The fix is always to re-run, never to edit the result.
7. **Reproducibility:** `.venv/bin/python briefs/<slug>/analysis.py --out briefs/<slug>` from the repo root
   must regenerate `result.json` and every figure deterministically (fixed seeds). Replication runs exactly
   that command and diffs `key_findings`; a mismatch blocks acceptance.

## Workflow (in this order)
1. **Read** `task.md`, then the three docs above.
2. **Pre-register** `prereg.json` BEFORE writing analysis code: hypothesis (falsifiable), primary metric,
   null/comparison model, decision rule (e.g. "95% bootstrap CI of the difference excludes 0"), planned
   sensitivity analyses, exact data plan (which endpoints, which filters). A few feasibility counts first
   are fine; the analysis is not. A pre-registration written after the analysis is worthless — never backfill one.
3. **Resolve identifiers explicitly.** Gene symbols, UniProt accessions, ChEMBL IDs, EFO/MONDO IDs and
   country names do not map one-to-one. Report how many identifiers failed to map, in `limitations`.
4. **Related work:** `search_works()` for ≥3 relevant peer-reviewed papers; cite with DOIs in
   `result.json.related_work` and in brief.md. DOIs are verified automatically; a fabricated one is critical.
   `authors` must be a list of full names as published (one string per author, never one comma-joined
   string or a name cut short), or be omitted; the citations check compares it with the OpenAlex record.
5. **Analysis** in `analysis.py`: data pull → comparison/null → estimate with uncertainty → sensitivity →
   figures. State assay filters for any bioactivity work (`assay_type`, `pchembl_value`, target
   `confidence_score`) and flag promiscuous compounds before calling a scaffold promising.
6. **Triangulate.** Check the headline against a second independent source where one exists (ChEMBL vs
   Europe PMC counts, trial geography vs WHO burden, gnomAD vs GWAS Catalog ancestry). Record it as a
   sensitivity entry. If no second source exists, say so and cap confidence accordingly.
7. **Stamp** `result.json.capsule = capsule(prereg_path="briefs/<slug>/prereg.json")`, `preregistered: true`,
   and list the data sources used in `data.datasets` (name + version/release + URL).
8. **Validate**: `.venv/bin/python lib/latam/brief.py briefs/<slug>/result.json` must print OK.
9. **brief.md** sections: **Question · Why it matters for Latin America · Pre-registered hypothesis · Data ·
   Method · Results · Sensitivity & triangulation · Limitations · Related work · What would change our mind ·
   Next steps**. Every number in the text must appear in `result.json`. Write for a scientist; no hype.
10. **Record what you could not do.** If a missing tool or dataset limited the work, add it to
    `result.json.capability_gaps` as a short, concrete string (e.g. "no docking tool for pose prediction",
    "no access to patent full text"). These are collected and built into `lib/`, so a gap you report once
    may be gone next time. Do not use it as an excuse list; name only things that actually blocked you.
11. **Self-check before finishing.** Run `.venv/bin/python orchestrator/verify.py <slug>` and fix whatever
    it reports. It is the same check that will gate your brief.
12. Run the replication command yourself once, then end your reply with a 5-line summary: status, headline
    finding with number and CI, confidence, biggest caveat, runtime.

## Papers
Accepted briefs are composed into manuscripts by `lib/paper` (`docs/PAPERS.md`). You do not write papers
as a research worker -- that is an operator step -- but two things you do affect them.

* **`related_work` is the paper bibliography.** Papers cite only DOIs that reached a contributing brief's
  `related_work` and passed its `citations` check, so a citation you leave out of your brief cannot be
  cited by any paper built on it.
* **Findings are referenced by position.** A paper quotes `your-slug/3`, pinned to the sha256 of that
  finding's claim text. Reordering or rewriting `key_findings` on a re-run breaks every sentence built on
  it, loudly, which is the intended behaviour -- but it means `key_findings` order is a published
  interface once a brief is accepted. Append rather than reorder.

Run `PYTHONPATH=lib .venv/bin/python -m paper.cli candidates` to see whether your brief is quotable: it
needs `verification.passed` and `replication.ok` both true.

## Figures
`plot.style()` first. ≤ 4 figures, one axis per chart, direct labels, `plot.SEQ_CMAP` for magnitude,
no rainbow colormaps, uncertainty drawn (CI bands / error bars), normalised quantities labelled as such.

## What "rigorous" means here
- **Counts are counts of records, not of reality.** ChEMBL holds what was published (no negative results);
  ClinicalTrials.gov holds what was registered (uneven by country and era). Always name the denominator.
- Every headline number carries uncertainty (bootstrap, binomial/Wilson, or permutation). Report effect
  sizes with units and n. When records are clustered (by assay, paper, trial, dataset), resample the
  cluster, not the row — iid intervals on millions of rows are fake precision.
- Scanning many targets/genes/countries requires Benjamini–Hochberg FDR control or a pre-registered shortlist.
- ≥1 sensitivity analysis plus the triangulation check; each reports `holds: true|false`.
- Confidence (0–1) is a calibrated judgement that the headline would survive expert review. Reviewers score
  calibration; overclaiming is penalised more than caution.
