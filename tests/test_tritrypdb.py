#!/usr/bin/env python
"""Tests for lib/bio/tritrypdb.py.

Run: .venv/bin/python tests/test_tritrypdb.py. Every check is also a module-level `test_` function, so
pytest would collect them, but pytest is not installed in this venv and that claim is unverified here.

Every number asserted here was measured live on 2026-10-17 and is now served from
`bio.http.Cached`, so a re-run is offline and free. The checks are organised around the traps in the
module docstring, because those are the assertions that protect a future brief:

  * the TriTrypDB data service answers an unkeyed request with HTTP 401, and the client must refuse
    loudly instead of handing back an empty gene record;
  * UniProt's `xref:tritrypdb-...` spelling returns HTTP 200 with zero hits, which reads exactly like
    "this parasite gene has no protein entry";
  * the `VEuPathDB` cross-reference is shared with HostDB and PlasmoDB, so an unfiltered read turns a
    human Ensembl gene id into a "parasite gene id";
  * an absent phenotype is uncurated, not negative, and the return shape must make that unsayable;
  * ``organism_id:0`` — what a lookup that failed to a 0 default sends — answers HTTP 200 with
    335,391,332 entries and 0 phenotypes, more than all of UniProtKB, so a nonexistent taxon could
    be published as a measured organism with a zero phenotype fraction;
  * a pull capped at `GENE_HITS_CAP` is a lower bound, and every method that re-publishes the count
    has to say so;
  * one identifier parser for both halves of the module: ``gene(None)`` must not build a request for
    the literal gene id ``"None"``, and a rejected accession must be keyed by what the caller passed.

Two assertions were replaced because they could not fail: ``isinstance(n_other_project_gene_id_matches,
int)`` in `test_provenance` and ``>= 9`` on the same cumulative counter in
`test_reverse_other_project_reason`. Both are now exact deltas over one lookup (5 for HostDB's
ENSG00000244734, 9 for PlasmoDB's PF3D7_0709000) on a counter whose start value is asserted to be 0.
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.tritrypdb import (TriTrypDB, TriTrypIds, ApiKeyRequired, strain_prefix, split_xref_id,
                           pubmed_clusters, inactive_detail, parse_gene_id,
                           PHENOTYPE_TABLES, ORTHOLOGY_TABLES, XREF_DB, XREF_CONTROL_GENE,
                           COVERAGE_CONTROL_ORGANISM, VERIFIED_STRAIN_PREFIXES, GENE_HITS_CAP,
                           UNIPROTKB_TOTAL_MEASURED, MAX_ACCESSIONS_PER_GENE_ID_MEASURED, TAXON_CONTROL)
from biotech import stats

# ---- ground truth, all verified live against the public services --------------------------------
BUILD = "71"                          # TriTrypDB WDK buildNumber, releaseDate 20 August 2026
N_RECORD_TYPES = 24
N_GENE_ATTRIBUTES = 143
N_GENE_TABLES = 65

TB_GENE = "Tb927.10.6940"             # T. brucei TREU927, cross-referenced from Q38AR6
TB_GENE_ACC = "Q38AR6"
TB_PHENO_GENE = "Tb927.10.9410"       # Q38A34: curated RNAi disruption phenotype, PMID 21723329
TB_PHENO_PMID = "21723329"
TB_PANEL = ["Tb927.4.5180", "Tb927.11.2880", "Tb927.6.4820", "Tb927.11.14840", "Tb927.11.8220"]
SHARED_PMID = "19043568"              # backs a phenotype annotation on all five panel genes
# The five panel rows' sorted first PMIDs: three different papers for one experiment, which is why
# `[r["pubmed"][0] for r in rows]` was a 3x-too-narrow interval and `pubmed_cluster` exists.
PANEL_FIRST_PMIDS = ["17940067", "18545648", "18545648", "18545648", "16436376"]
PANEL_CLUSTER = "16436376"            # lowest PMID of the single connected component
MULTI_ID_ACC = "Q57X81"               # 2 gene ids: Tb11.v5.0150 (old assembly) + Tb927.7.4650
MULTI_ID_ACC2 = "Q57ZI5"              # 2 gene ids: Tb11.v5.0184 + Tb927.7.5040
DEMERGED_ACC = "P02023"               # inactive: DEMERGED -> P68872 / P68873 / P68871
MERGED_ACC = "A4GX73"                 # inactive: MERGED -> P68871 alone (a live one-successor case)
PLASMO_GENE = "PF3D7_0709000"         # cross-referenced, but PlasmoDB's: 9 entries
HOSTDB_GENE = "ENSG00000244734"       # cross-referenced, but HostDB's: 5 entries
QUERY_FRAGMENT = "Tb927.10.6940 OR organism_id:9606"   # must never be truncated to "9606"
NO_SUCH_TAXON = 99999999              # not in UniProt's taxonomy: a 404 on taxonomy/<id>.json
MISSING_GENE = "Tb927.99.99999"       # well-formed, not cross-referenced
CRUZIPAIN = "P28593"                  # species-level T. cruzi entry: 13 gene ids, 12 strain prefixes
TCRUZI_PHENO_ACC = "Q4D9P2"           # one of the only 2 CL Brener phenotypes; has NO VEuPathDB xref
HBB = "P68871"                        # human: carries HostDB:ENSG00000244734, not a parasite gene
NO_SUCH_ACC = "A0A000A0A0"            # well-formed, does not exist -> HTTP 404 on direct fetch
MALFORMED_ACC = "NOTANACC"            # UniProt answers HTTP 400 and would abort a whole batch

TB_927 = 185431                       # organism_id: 8,596 entries / 119 reviewed / 7,174 xref / 58 pheno
TC_CLB = 353153                       # organism_id: 19,246 entries / 58 reviewed / 1,140 xref / 2 pheno
# `organism_id:0` — what a lookup that failed to a 0 default sends — answers HTTP 200 with the whole
# archive, which is more than all of UniProtKB (150,006,383 for query `*`), so the filter was dropped.
UNFILTERED_TOTAL = 335391332

_checks = []


def check(name):
    def deco(fn):
        _checks.append((name, fn))
        return fn
    return deco


_T = TriTrypDB()
_I = TriTrypIds()


# ------------------------------------------------- TriTrypDB: the public metadata that does work
@check("TriTrypDB service root is public and names build 71 / 20 August 2026")
def test_service_info():
    info = _T.service_info()
    assert info["project_id"] == "TriTrypDB", info
    assert info["build_number"] == BUILD, info
    assert "August 2026" in (info["release_date"] or ""), info
    assert info["base"].endswith("/tritrypdb/service"), info


@check("record types, 143 gene attributes and 65 gene tables are readable without a key")
def test_metadata_catalogue():
    rts = _T.record_types()
    assert len(rts) == N_RECORD_TYPES and "gene" in rts and "organism" in rts, rts
    attrs = _T.gene_attributes()
    assert len(attrs) == N_GENE_ATTRIBUTES, len(attrs)
    for a in ("primary_key", "product", "organism", "strain", "ncbi_tax_id", "orthomcl_name"):
        assert a in attrs, a
    tables = _T.gene_tables()
    assert len(tables) == N_GENE_TABLES, len(tables)
    assert tables["PhenotypeScore"] == "Phenotype Scores", tables.get("PhenotypeScore")
    assert "OrthologsLite" in tables and "Orthologs" in tables, sorted(tables)[:5]


@check("the phenotype and orthology tables exist on the record type, so the 401 is access not absence")
def test_evidence_tables_behind_key():
    ev = _T.evidence_tables_behind_key()
    assert ev["n_tables_total"] == N_GENE_TABLES, ev["n_tables_total"]
    # every table this module claims is behind the key must really be in the live catalogue
    assert set(ev["phenotype"]) == set(PHENOTYPE_TABLES), (sorted(ev["phenotype"]), PHENOTYPE_TABLES)
    assert set(ev["orthology"]) == set(ORTHOLOGY_TABLES), sorted(ev["orthology"])


# ------------------------------------------------- TRAP: keyed is not absent
@check("TRAP keyed-not-absent: access() measures HTTP 401 on the gene records POST")
def test_access_probe():
    a = _T.access()
    assert a["metadata_public"] is True, a
    assert a["http_status"] == 401, a
    assert a["data_requires_api_key"] is True, a
    assert "API Key" in a["message"], a
    assert a["probe_url"].endswith("record-types/gene/records") and a["method"] == "POST", a
    assert a["api_key_configured"] is False, a          # no key on this machine
    # the measurement is cached to disk, so a replication replays it offline
    assert _T.access()["from_cache"] is True, _T.access()


@check("TRAP keyed-not-absent: gene/phenotype/orthologue raise ApiKeyRequired, never an empty record")
def test_keyed_methods_refuse():
    for fn in (_T.gene, _T.phenotype_evidence, _T.orthologue_group):
        raised = None
        try:
            fn(TB_GENE)
        except ApiKeyRequired as e:
            raised = e
        assert raised is not None, f"{fn.__name__} returned a value without a key"
        assert raised.probe["http_status"] == 401, raised.probe
        assert "not" in str(raised) and "absent" in str(raised), str(raised)


# ------------------------------------------------- TRAP: the xref database name fails silently
@check("TRAP silent-zero: xref:tritrypdb-/veupath- return HTTP 200 with 0 hits; only veupathdb works")
def test_xref_db_name_silent_zero():
    def total(query):
        _I.u.c.request("uniprotkb/search", {"query": query, "size": 0, "format": "json"},
                       need_headers=True)
        h = {k.lower(): v for k, v in (_I.u.c.last_headers or {}).items()}
        return int(h["x-total-results"])
    assert total(f"xref:{XREF_DB}-{XREF_CONTROL_GENE}") == 1, "control gene must resolve"
    # The obvious spellings are not errors. They are zeroes, which is why the control query exists.
    assert total(f"xref:tritrypdb-{XREF_CONTROL_GENE}") == 0
    assert total(f"xref:veupath-{XREF_CONTROL_GENE}") == 0
    assert total(f"database:veupathdb AND organism_id:{TB_927}") == 7174
    assert total(f"database:tritrypdb AND organism_id:{TB_927}") == 0


@check("TRAP silent-zero: an empty mapping is only reported after the control query passes")
def test_control_guards_absence():
    r = _I.accessions_for_gene(MISSING_GENE)
    assert r["found"] is False and r["reason"] == "gene_id_not_cross_referenced", r
    assert r["accessions"] == [] and r["strain_prefix"] == "Tb927", r
    assert _I._control is True, "the control must have been exercised before absence was reported"
    # If the control itself were failing, absence must raise rather than be reported.
    probe = TriTrypIds()
    probe._control = False
    try:
        probe.accessions_for_gene(MISSING_GENE)
        raise AssertionError("a broken xref query form must not be reported as an absent gene")
    except RuntimeError as e:
        assert "control failed" in str(e), str(e)


# ------------------------------------------------- TRAP: dropped parameter
@check("TRAP dropped-parameter: UniProt ignores an unknown parameter and returns the unfiltered total")
def test_unknown_parameter_is_ignored():
    def total(params):
        _I.u.c.request("uniprotkb/search", params, need_headers=True)
        h = {k.lower(): v for k, v in (_I.u.c.last_headers or {}).items()}
        return int(h["x-total-results"])
    clean = total({"query": f"organism_id:{TB_927}", "size": 0, "format": "json"})
    noisy = total({"query": f"organism_id:{TB_927}", "size": 0, "format": "json",
                   "nonsense_param": "zzz"})
    assert clean == 8596, clean
    assert noisy == clean, (clean, noisy)       # silently dropped, HTTP 200 — hence the post-checks
    # so the client checks the gene id it asked for against the ids that came back
    before = _I.n_discarded_not_matching
    assert _I.accessions_for_gene(TB_GENE)["accessions"] == [TB_GENE_ACC], TB_GENE
    # a clean lookup discards nothing: the counter is the dropped-parameter alarm, so it must not
    # tick on an exact match (it used to count 9 wrong-project exact matches as near misses)
    assert _I.n_discarded_not_matching == before, (before, _I.n_discarded_not_matching)


# ------------------------------------------------- TRAP: strain scoping and 1:many mapping
@check("TRAP strain-scope: strain_prefix parses every observed id family; CL Brener and 927 are named")
def test_strain_prefix():
    assert strain_prefix("TcCLB.506885.70") == "TcCLB"
    assert strain_prefix("TriTrypDB:Tb927.10.6940") == "Tb927"
    assert strain_prefix("BCY84_10688") == "BCY84"
    assert strain_prefix("C4B63_14g241") == "C4B63"
    assert strain_prefix("TCSYLVIO_003477") == "TCSYLVIO"
    assert split_xref_id("TriTrypDB:Tb927.10.6940") == ("TriTrypDB", "Tb927.10.6940")
    assert split_xref_id("Tb927.10.6940") == (None, "Tb927.10.6940")
    # the strain attributed to the Tb927 prefix must be the strain UniProt reports for an entry
    # carrying that prefix, not a label this module decided on its own
    entry = _I.accessions_for_gene(TB_GENE)["entries"][0]
    assert (entry["organism"]["scientificName"] == VERIFIED_STRAIN_PREFIXES["Tb927"]
            and entry["organism"]["taxonId"] == TB_927), entry["organism"]


@check("TRAP 1:many: cruzipain P28593 maps to 13 gene ids across 12 strains; the list is not collapsed")
def test_species_level_multiplicity():
    m = _I.genes_by_accession([CRUZIPAIN, TB_GENE_ACC])
    ids = m["by_accession"][CRUZIPAIN]
    assert len(ids) == 13, len(ids)
    assert len({x["strain_prefix"] for x in ids}) == 12, sorted({x["strain_prefix"] for x in ids})
    assert m["max_gene_ids_per_accession"] == 13 and m["n_multi_mapped"] == 2, m
    # the T. brucei accession is the mild case: 2 gene ids, one strain
    tb = m["by_accession"][TB_GENE_ACC]
    assert len(tb) == 2 and {x["strain_prefix"] for x in tb} == {"Tb927"}, tb
    assert tb[0]["strain"] == VERIFIED_STRAIN_PREFIXES["Tb927"], tb[0]


@check("organism_coverage reports the measured denominators and separates 5693 from 353153")
def test_organism_coverage():
    tb = _I.organism_coverage(TB_927)
    assert (tb["n_entries"], tb["n_reviewed"], tb["n_with_veupathdb_xref"],
            tb["n_with_disruption_phenotype"]) == (8596, 119, 7174, 58), tb
    tc = _I.organism_coverage(TC_CLB)
    assert (tc["n_entries"], tc["n_with_veupathdb_xref"],
            tc["n_with_disruption_phenotype"]) == (19246, 1140, 2), tc
    # 0.67% vs 0.010% curated: the reason absence cannot be read as non-essentiality
    assert tb["frac_with_phenotype"] < 0.01 and tc["frac_with_phenotype"] < 0.001, (tb, tc)
    # organism_id is exact, so the species-level T. cruzi entries are a different population
    sp = _I.organism_coverage(5693)
    assert sp["n_entries"] == 2263 and sp["n_with_disruption_phenotype"] == 0, sp


# ------------------------------------------------- TRAP: mapping loss, three ways
@check("TRAP mapping-loss: a miss is split into no-xref / other-project / not-in-UniProt / malformed")
def test_mapping_failure_reasons():
    m = _I.genes_by_accession([TB_GENE_ACC, HBB, NO_SUCH_ACC, MALFORMED_ACC, TCRUZI_PHENO_ACC])
    assert m["reasons"][TB_GENE_ACC] == "mapped", m["reasons"]
    assert m["reasons"][HBB] == "only_other_veupathdb_project", m["reasons"]
    assert m["reasons"][NO_SUCH_ACC] == "accession_not_in_uniprot", m["reasons"]
    assert m["reasons"][MALFORMED_ACC] == "invalid_accession_format", m["reasons"]
    assert m["reasons"][TCRUZI_PHENO_ACC] == "no_veupathdb_xref", m["reasons"]
    assert m["n_requested"] == 5 and m["n_invalid_format"] == 1 and m["n_unmapped"] == 4, m
    assert m["project"] == "TriTrypDB", m
    # HTTP 404 cannot be cached by the shared layer, so the absent verdict is recorded on disk and a
    # re-run (or a replication) needs no live call for it.
    assert NO_SUCH_ACC in _I._absent(), sorted(_I._absent())


@check("TRAP project-mixing: HostDB's human gene id is never returned as a parasite gene id")
def test_project_filter():
    m = _I.genes_by_accession([HBB])
    assert m["by_accession"][HBB] == [], m["by_accession"]
    other = m["other_project_by_accession"][HBB]
    assert len(other) == 1 and other[0]["project"] == "HostDB", other
    assert other[0]["gene_id"] == "ENSG00000244734", other
    assert m["n_other_project_xrefs"] == 1, m


# ------------------------------------------------- TRAP: never tested is not not-essential
@check("TRAP never-tested: a curated phenotype is status/tested/annotations with its PubMed source")
def test_phenotype_recorded():
    p = _I.phenotype_evidence(gene_id=TB_PHENO_GENE)
    assert p["status"] == "phenotype_recorded" and p["tested"] is True, p
    assert p["n_annotations"] == 1 and len(p["annotations"]) == 1, p
    a = p["annotations"][0]
    assert TB_PHENO_PMID in a["pubmed"], a
    assert "RNAi" in a["text"], a["text"][:80]
    assert "not the TriTrypDB" in a["source"], a["source"]


@check("TRAP never-tested: an uncurated gene is 'no_phenotype_curated', tested None, annotations None")
def test_phenotype_absent_is_unknown():
    p = _I.phenotype_evidence(gene_id=TB_GENE)
    assert p["status"] == "no_phenotype_curated", p
    assert p["tested"] is None, p                                    # never False
    assert p["annotations"] is None and p["n_annotations"] is None, p
    assert "not negative" in p["interpretation"], p
    # a caller who skips `status` and counts annotations must crash, not read zero as evidence
    try:
        len(p["annotations"])
        raise AssertionError("annotations must be None, not [], for an uncurated gene")
    except TypeError:
        pass
    # and there is no field a caller could read as an essentiality verdict
    assert not any("essential" in k for k in p), sorted(p)


@check("TRAP never-tested: an unmapped gene id is an identifier failure, not a phenotype statement")
def test_phenotype_unmapped_gene():
    p = _I.phenotype_evidence(gene_id=MISSING_GENE)
    assert p["status"] == "gene_id_not_cross_referenced", p
    assert p["tested"] is None and p["annotations"] is None, p
    assert "identifier mapping failed" in p["interpretation"], p


@check("the 2 T. cruzi CL Brener phenotypes carry no gene id: reachable only by accession")
def test_tcruzi_phenotype_has_no_gene_id():
    p = _I.phenotype_evidence(accession=TCRUZI_PHENO_ACC)
    assert p["status"] == "phenotype_recorded" and p["tested"] is True, p
    assert p["gene_id"] is None, p["gene_id"]           # no VEuPathDB cross-reference exists
    assert p["accessions"] == [TCRUZI_PHENO_ACC], p
    assert "32151656" in p["annotations"][0]["pubmed"], p["annotations"][0]
    # and the reverse direction agrees: that CL Brener gene id is cross-referenced to nothing
    back = _I.accessions_for_gene("TcCLB.509429.60")
    assert back["found"] is False and back["reason"] == "gene_id_not_cross_referenced", back
    assert back["accessions"] == [] and back["strain_prefix"] == "TcCLB", back


# ------------------------------------------------- TRAP: rows are clustered by publication
@check("TRAP clustering: panel rows name pubmed_cluster; one paper backs all 5 panel rows")
def test_panel_clustering():
    panel = _I.phenotype_panel(gene_ids=TB_PANEL + [TB_GENE, MISSING_GENE])
    assert panel["cluster_field"] == "pubmed_cluster", panel["cluster_field"]
    assert panel["n_requested"] == 7, panel
    assert panel["n_phenotype_recorded"] == 5, panel
    assert panel["n_no_phenotype_curated"] == 1 and panel["n_not_cross_referenced"] == 1, panel
    assert panel["n_rows"] == 5 and panel["n_distinct_genes_with_phenotype"] == 5, panel
    assert all(r["pubmed"] for r in panel["rows"]), panel["rows"]
    shared = [r for r in panel["rows"] if SHARED_PMID in r["pubmed"]]
    assert len(shared) == 5, [r["pubmed"] for r in panel["rows"]]   # 5 rows, 1 publication
    # A cluster count can never exceed the row count: 5 rows cite 7 PMIDs, and that 7 is a citation
    # count, reported under a name that cannot be mistaken for the cluster.
    assert panel["n_distinct_pmids_cited"] == 7, panel["n_distinct_pmids_cited"]
    assert panel["n_pubmed_clusters"] == 1, panel["n_pubmed_clusters"]
    assert panel["n_pubmed_clusters"] <= panel["n_rows"], panel
    assert "n_distinct_pubmed" not in panel, "the cluster-count-that-exceeds-n_rows field is gone"
    assert panel["truncated"] is False and panel["n_truncated_lookups"] == 0, panel
    # The panel does not deduplicate its input, which the docstring states and these two cases
    # measure: a repeated gene id doubles n_rows against one recorded gene, and the two
    # alternate-assembly ids of Q57X81 count as two genes for one experiment. The cluster count is
    # 1 in both, which is why that is the number an interval is allowed to use.
    dup = _I.phenotype_panel(gene_ids=[TB_PHENO_GENE, TB_PHENO_GENE])
    assert (dup["n_rows"], dup["n_phenotype_recorded"], dup["n_pubmed_clusters"]) == (2, 1, 1), dup
    alt = _I.phenotype_panel(gene_ids=["Tb11.v5.0150", "Tb927.7.4650"])
    assert (alt["n_rows"], alt["n_distinct_genes_with_phenotype"],
            alt["n_pubmed_clusters"]) == (2, 2, 1), alt


@check("TRAP clustering: the documented cluster recipe gives n_units 1, not the 3 of pubmed[0]")
def test_panel_cluster_recipe_is_the_right_unit():
    panel = _I.phenotype_panel(gene_ids=TB_PANEL)
    rows = panel["rows"]
    assert [r["pubmed"][0] for r in rows] == PANEL_FIRST_PMIDS, [r["pubmed"] for r in rows]
    # the old recipe: three "independent units" for one experiment
    naive = stats.bootstrap_ci([1.0] * len(rows), lambda v: sum(v) / len(v),
                               cluster=[r["pubmed"][0] for r in rows])
    assert naive["n_units"] == 3, naive
    # the documented one, run exactly as the docstring writes it
    assert all(r["pubmed_cluster"] == PANEL_CLUSTER for r in rows), [r["pubmed_cluster"] for r in rows]
    ci = stats.bootstrap_ci([0.6] * len(rows), lambda v: sum(v) / len(v),
                            cluster=[r["pubmed_cluster"] for r in rows])
    assert ci["n_units"] == 1 and ci["n_clusters"] == 1, ci
    assert (round(ci["ci"][0], 6), round(ci["ci"][1], 6)) == (0.6, 0.6), ci["ci"]
    # and the labelling itself: shared PMIDs merge, an uncited row is alone, label = lowest PMID
    assert pubmed_clusters([{"pubmed": []}, {"pubmed": ["5"]}, {"pubmed": ["5", "2"]},
                            {"pubmed": ["9"]}]) == ["unpublished:0", "2", "2", "9"]
    assert pubmed_clusters([]) == []


# ------------------------------------------------- caching / provenance
@check("a second identical request is served from the on-disk cache (cache_hits rises)")
def test_cache_hits():
    before_t, before_u = _T.c.cache_hits, _I.u.c.cache_hits
    _T.service_info()
    _I.accessions_for_gene(TB_GENE)
    assert _T.c.cache_hits > before_t, (before_t, _T.c.cache_hits)
    assert _I.u.c.cache_hits > before_u, (before_u, _I.u.c.cache_hits)


@check("provenance() carries the TriTrypDB build, the access measurement and the xref project")
def test_provenance():
    p = _T.provenance()
    assert p["base"] == "https://tritrypdb.org/tritrypdb/service", p["base"]
    assert p["build_number"] == BUILD and "August 2026" in p["release_date"], p
    assert p["data_access"]["http_status"] == 401 and p["data_access"]["data_requires_api_key"], p
    q = _I.provenance()
    assert q["base"] == "https://rest.uniprot.org", q["base"]
    assert q["xref_database"] == "veupathdb" and q["xref_project"] == "TriTrypDB", q
    assert q["xref_control_gene"] == XREF_CONTROL_GENE and q["n_urls"] > 0, q
    # the source string must name both what this is (UniProt comments) and what it is not (the keyed
    # TriTrypDB tables), because that is the sentence a brief will quote
    assert "DISRUPTION PHENOTYPE" in q["phenotype_source"], q["phenotype_source"]
    assert "PhenotypeScore" in q["phenotype_source"], q["phenotype_source"]
    # The wrong-project exact-match counter, measured as a delta rather than type-checked: an
    # `isinstance(..., int)` here could not fail on a logic error, and the number it is meant to
    # protect is "9 PlasmoDB entries were exact matches in the wrong project, not near misses".
    # HostDB's ENSG00000244734 carries 5 such entries (measured), so one lookup must move it by 5.
    before = q["n_other_project_gene_id_matches"]
    assert _I.accessions_for_gene(HOSTDB_GENE)["reason"] == "only_other_veupathdb_project"
    after = _I.provenance()["n_other_project_gene_id_matches"]
    assert after - before == 5, (before, after)


@check("TRAP 1:many: an accession with several gene ids reports them all and picks none")
def test_accession_never_picks_a_gene_id():
    p = _I.phenotype_evidence(accession=MULTI_ID_ACC)
    assert p["status"] == "phenotype_recorded" and p["tested"] is True, p
    # the old behaviour returned "Tb11.v5.0150", the alphabetically first and the obsolete assembly's
    assert p["gene_id"] is None and p["gene_id_ambiguous"] is True, p["gene_id"]
    assert p["gene_ids"] == ["Tb11.v5.0150", "Tb927.7.4650"], p["gene_ids"]
    assert p["n_gene_ids"] == 2 and p["strain_prefixes"] == ["Tb11", "Tb927"], p
    assert "none was picked" in p["interpretation"], p["interpretation"]
    p2 = _I.phenotype_evidence(accession=MULTI_ID_ACC2)
    assert p2["gene_id"] is None and p2["gene_ids"] == ["Tb11.v5.0184", "Tb927.7.5040"], p2["gene_ids"]
    # cruzipain: 13 ids, 12 strains, no phenotype — and still not one chosen
    c = _I.phenotype_evidence(accession=CRUZIPAIN)
    assert c["status"] == "no_phenotype_curated" and c["gene_id"] is None, c
    assert c["n_gene_ids"] == 13 and len(c["strain_prefixes"]) == 12, c
    # a single-id accession is not ambiguous, and the gene_id path still names the id asked for
    g = _I.phenotype_evidence(gene_id=TB_PHENO_GENE)
    assert g["gene_id"] == TB_PHENO_GENE and g["gene_id_ambiguous"] is False, g
    # a panel built on an ambiguous accession must not publish a gene id it had to invent
    panel = _I.phenotype_panel(accessions=[MULTI_ID_ACC])
    assert panel["n_rows"] == 1 and panel["n_distinct_genes_with_phenotype"] == 0, panel
    assert panel["n_rows_without_gene_id"] == 1, panel
    assert panel["rows"][0]["requested"] == MULTI_ID_ACC, panel["rows"][0]
    assert panel["rows"][0]["gene_ids"] == ["Tb11.v5.0150", "Tb927.7.4650"], panel["rows"][0]


@check("TRAP dead-accession: a DEMERGED accession is an inactive entry, not a missing cross-reference")
def test_inactive_accession():
    m = _I.genes_by_accession([DEMERGED_ACC])
    assert m["reasons"][DEMERGED_ACC] == "accession_inactive_demerged", m["reasons"]
    d = m["inactive_by_accession"][DEMERGED_ACC]
    assert d["entry_type"] == "Inactive" and d["reason_type"] == "DEMERGED", d
    assert d["merge_demerge_to"] == ["P68872", "P68873", "P68871"], d
    assert m["n_inactive"] == 1 and m["by_accession"][DEMERGED_ACC] == [], m
    # several successors are never collapsed to one
    assert m["resolved_to"] == {}, m["resolved_to"]
    # the phenotype path must not describe a dead accession as an uncurated gene
    p = _I.phenotype_evidence(accession=DEMERGED_ACC)
    assert p["status"] == "accession_inactive_demerged" and p["gene_id"] is None, p
    assert p["annotations"] is None and p["tested"] is None, p
    assert "P68871" in p["interpretation"], p["interpretation"]
    # a live entry is not inactive; a single-successor merge is the one case that fills resolved_to
    assert inactive_detail(_I.u.c.get(f"uniprotkb/{HBB}.json")) is None
    merged = inactive_detail({"entryType": "Inactive",
                              "inactiveReason": {"inactiveReasonType": "MERGED",
                                                 "mergeDemergeTo": ["P68871"]}})
    assert merged["reason"] == "accession_inactive_merged" and merged["merge_demerge_to"] == ["P68871"]
    assert inactive_detail({"entryType": "Inactive",
                            "inactiveReason": {"inactiveReasonType": "DELETED"}})["reason"] == \
        "accession_inactive"
    # A live single-successor MERGED accession, which the previous pass could only stub: A4GX73 is a
    # secondary accession of P68871 and the search serves it as an Inactive MERGED stub with exactly
    # one successor, while `uniprotkb/A4GX73.json` serves P68871's live entry instead.
    live = _I.genes_by_accession([MERGED_ACC])
    assert live["reasons"][MERGED_ACC] == "accession_inactive_merged", live["reasons"]
    assert live["resolved_to"] == {MERGED_ACC: HBB}, live["resolved_to"]
    d_live = live["inactive_by_accession"][MERGED_ACC]
    assert d_live["reason_type"] == "MERGED" and d_live["merge_demerge_to"] == [HBB], d_live
    assert live["by_accession"][MERGED_ACC] == [] and live["n_inactive"] == 1, live
    direct = _I.u.c.get(f"uniprotkb/{MERGED_ACC}.json") or {}
    assert direct["primaryAccession"] == HBB, direct.get("primaryAccession")
    assert inactive_detail(direct) is None, "the direct fetch follows the merge and looks alive"
    # the same branch on a stub, so the two routes are both pinned
    probe = TriTrypIds()
    probe.u.search = lambda *a, **k: [{"primaryAccession": "P99999", "entryType": "Inactive",
                                       "inactiveReason": {"inactiveReasonType": "MERGED",
                                                          "mergeDemergeTo": ["P68871"]}}]
    mm = probe.genes_by_accession(["P99999"])
    assert mm["reasons"]["P99999"] == "accession_inactive_merged", mm["reasons"]
    assert mm["resolved_to"] == {"P99999": "P68871"}, mm["resolved_to"]
    assert mm["n_inactive"] == 1 and mm["n_gene_ids"] == 0, mm


@check("TRAP project-mixing, reverse: a PlasmoDB/HostDB gene id is 'other project', not 'not found'")
def test_reverse_other_project_reason():
    before = _I.n_discarded_not_matching
    r = _I.accessions_for_gene(PLASMO_GENE)
    assert r["found"] is False and r["reason"] == "only_other_veupathdb_project", r
    assert r["projects_found"] == ["PlasmoDB"], r
    assert len(r["other_project_entries"]) == 9, len(r["other_project_entries"])
    # those 9 are exact matches in the wrong project, so they must not inflate the near-miss counter
    assert _I.n_discarded_not_matching == before, (before, _I.n_discarded_not_matching)
    # and they must be counted, exactly: `>= 9` on a cumulative counter passes whatever this lookup
    # did, because earlier checks have already moved it. The delta over this one call is the number.
    probe = TriTrypIds()
    assert probe.n_other_project_gene_id_matches == 0, probe.n_other_project_gene_id_matches
    assert probe.accessions_for_gene(PLASMO_GENE)["reason"] == "only_other_veupathdb_project"
    assert probe.n_other_project_gene_id_matches == 9, probe.n_other_project_gene_id_matches
    h = _I.accessions_for_gene(HOSTDB_GENE)
    assert h["reason"] == "only_other_veupathdb_project" and h["projects_found"] == ["HostDB"], h
    assert len(h["other_project_entries"]) == 5, len(h["other_project_entries"])
    # a project-qualified foreign id is rejected before any query is sent
    q = _I.accessions_for_gene("PlasmoDB:" + PLASMO_GENE)
    assert q["reason"] == "only_other_veupathdb_project" and q["gene_id"] == PLASMO_GENE, q
    assert q["projects_found"] == ["PlasmoDB"], q
    # and the phenotype path inherits the distinction instead of calling it a gene with no evidence
    p = _I.phenotype_evidence(gene_id=PLASMO_GENE)
    assert p["status"] == "only_other_veupathdb_project" and p["annotations"] is None, p


@check("a gene id is never truncated at a colon; None and a query fragment are format errors")
def test_gene_id_is_not_truncated():
    r = _I.accessions_for_gene(QUERY_FRAGMENT)
    # used to answer {'gene_id': '9606', 'reason': 'gene_id_not_cross_referenced'} — a verdict about
    # an identifier the caller never asked about
    assert r["reason"] == "invalid_gene_id_format", r
    assert r["gene_id"] == QUERY_FRAGMENT and r["found"] is False, r
    assert r["strain_prefix"] is None, r
    n = _I.accessions_for_gene(None)
    assert n["reason"] == "invalid_gene_id_format" and n["gene_id"] is None, n
    assert _I.accessions_for_gene("")["reason"] == "invalid_gene_id_format"
    # this project's own prefix is still accepted and resolves to the same entry as the bare id
    ok = _I.accessions_for_gene("TriTrypDB:" + TB_GENE)
    assert ok["found"] is True and ok["gene_id"] == TB_GENE, ok
    assert ok["accessions"] == [TB_GENE_ACC] and ok["projects_found"] == ["TriTrypDB"], ok


@check("organism_coverage has a not-found signal: a mistyped taxon id is not an organism with no data")
def test_organism_coverage_not_found():
    bogus = _I.organism_coverage(NO_SUCH_TAXON)
    assert bogus["found"] is False, bogus
    assert bogus["status"] == "organism_id_not_in_uniprot_taxonomy", bogus
    assert bogus["n_entries"] == 0 and bogus["frac_with_phenotype"] is None, bogus
    # The 404 is cached by bio.http.Cached as a marked negative entry, so a replication needs no live
    # call, and the module keeps no record of its own: the one it kept had no control query, no expiry,
    # a shared file and an unlocked read-modify-write, so two processes probing at once lost each
    # other's entries and one bad response poisoned a taxon permanently.
    assert not hasattr(_I, "_absent_taxon"), "the on-disk absent-taxon record should be gone"
    import json as _json
    from pathlib import Path as _P
    negs = []
    for f in (_P(REPO) / "data" / "cache" / "uniprot").glob("*.json"):
        try:
            d = _json.loads(f.read_text())
        except Exception:
            continue
        if d.get("negative") and f"taxonomy/{NO_SUCH_TAXON}.json" in (d.get("url") or ""):
            negs.append(d["negative"])
    assert negs == [{"status": 404}], negs
    real = _I.organism_coverage(TB_927)
    assert real["found"] is True and real["status"] == "measured", real
    # a zero is only reported after the control organism still returns its entries
    probe = TriTrypIds()
    probe._coverage_control = False
    try:
        probe.organism_coverage(NO_SUCH_TAXON)
        raise AssertionError("a broken organism_id query form must not be reported as an empty taxon")
    except RuntimeError as e:
        assert "Refusing to report absence" in str(e) and str(COVERAGE_CONTROL_ORGANISM) in str(e), e


@check("TRAP keyed-not-absent: $VEUPATHDB_API_KEY really authenticates, and a refused key still raises")
def test_env_api_key():
    import os
    os.environ["VEUPATHDB_API_KEY"] = "ENV-KEY-XYZ"
    try:
        t = TriTrypDB()
        # the key used to reach self.api_key only, so _require_key() passed and the POST went out
        # unauthenticated and surfaced as a bare RuntimeError
        assert t.api_key == "ENV-KEY-XYZ", t.api_key
        assert t.c.headers.get("Auth-Key") == "ENV-KEY-XYZ", t.c.headers
        assert t._require_key() is None                      # configured: no refusal
    finally:
        del os.environ["VEUPATHDB_API_KEY"]
    assert TriTrypDB().c.headers.get("Auth-Key") is None, "no key configured, no header"
    # a key the service rejects is still 'keyed, not absent': ApiKeyRequired, not a bare RuntimeError
    keyed = TriTrypDB(api_key="BAD-KEY")
    keyed.c.post = lambda *a, **k: (_ for _ in ()).throw(RuntimeError(
        f"POST {keyed.c.base}/record-types/gene/records -> HTTP 401: "
        "Valid API Key required for this endpoint."))
    raised = None
    try:
        keyed.gene(TB_GENE)
    except ApiKeyRequired as e:
        raised = e
    assert raised is not None and raised.probe["http_status"] == 401, raised
    assert raised.probe["api_key_configured"] is True, raised.probe
    assert "API Key" in raised.probe["message"], raised.probe
    # any other status is still the caller's problem, unchanged
    keyed.c.post = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("POST x -> HTTP 500: boom"))
    try:
        keyed.gene(TB_GENE)
        raise AssertionError("a 500 must not be reported as a missing key")
    except ApiKeyRequired:
        raise AssertionError("a 500 must not be reported as a missing key")
    except RuntimeError as e:
        assert "500" in str(e), e


# ------------------------------------------------- TRAP: a nonexistent taxon is not an empty one
@check("TRAP taxon-0: organism_id:0 is a dropped filter, not an organism with a 0 phenotype fraction")
def test_organism_coverage_zero_is_refused():
    # The live inputs behind the defect, re-measured here rather than assumed: UniProt answers
    # organism_id:0 with the whole archive and every sub-count with 0, which is what made
    # `found: True / status: measured / frac_with_phenotype: 0.0` possible.
    assert _I._total("organism_id:0") == UNFILTERED_TOTAL, _I._total("organism_id:0")
    assert _I._total("organism_id:0 AND reviewed:true") == 0
    assert _I._total("organism_id:0 AND cc_disruption_phenotype:*") == 0
    assert _I._uniprotkb_total() == UNIPROTKB_TOTAL_MEASURED, _I._uniprotkb_total()
    # the count is larger than the whole database, which is the proof the filter was not applied
    assert UNFILTERED_TOTAL > UNIPROTKB_TOTAL_MEASURED, (UNFILTERED_TOTAL, UNIPROTKB_TOTAL_MEASURED)
    for bad_taxon in (0, "00"):
        cov = _I.organism_coverage(bad_taxon)
        assert cov["found"] is False, cov
        assert cov["status"] == "organism_id_filter_not_applied", cov["status"]
        assert cov["organism_filter_applied"] is False, cov
        for k in ("n_entries", "n_reviewed", "n_with_veupathdb_xref",
                  "n_with_disruption_phenotype", "frac_with_phenotype", "frac_with_xref",
                  "taxon_scientific_name"):
            assert cov[k] is None, (k, cov[k])
        assert cov["n_entries_unfiltered"] == UNFILTERED_TOTAL, cov
        assert "was not applied" in cov["interpretation"], cov["interpretation"]
        # a brief that skips `status` and does arithmetic must crash, not publish a zero
        try:
            round(100 * cov["frac_with_phenotype"], 2)
            raise AssertionError("frac_with_phenotype must be None, not 0.0, for a dropped filter")
        except TypeError:
            pass
    # And the taxonomy probe is NOT what decided it: organism_id:0 fails the dropped-filter test
    # first, so the probe is not even issued. The guards must not depend on it -- the probe used to
    # run unconditionally, which meant a client that cannot resolve anything took the control-probe
    # failure path before the filter failure it was actually demonstrating.
    assert cov["status"] == "organism_id_filter_not_applied", cov["status"]
    assert cov.get("taxon_scientific_name") is None, cov.get("taxon_scientific_name")


@check("TRAP taxon-0: the filter and coherence guards fire independently of the taxonomy probe")
def test_organism_coverage_guards():
    # A taxon that *does* exist, with the organism filter silently dropped: the taxonomy probe
    # cannot catch this one, so the count-vs-database guard has to.
    probe = TriTrypIds()
    probe._db_total = UNIPROTKB_TOTAL_MEASURED
    probe._total = lambda q: UNFILTERED_TOTAL if q == f"organism_id:{TB_927}" else 0
    cov = probe.organism_coverage(TB_927)
    assert cov["status"] == "organism_id_filter_not_applied" and cov["found"] is False, cov
    # The name survives a dropped filter, because the taxon's identity is the one thing here that
    # does not depend on the filter having worked.
    assert cov["taxon_scientific_name"] == VERIFIED_STRAIN_PREFIXES["Tb927"], cov
    assert cov["n_entries"] is None and cov["n_entries_unfiltered"] == UNFILTERED_TOTAL, cov
    # a sub-count larger than n_entries is impossible for a filtered subset
    probe2 = TriTrypIds()
    probe2._db_total = UNIPROTKB_TOTAL_MEASURED
    probe2._total = lambda q: 10 if q == f"organism_id:{TB_927}" else 99
    cov2 = probe2.organism_coverage(TB_927)
    assert cov2["status"] == "organism_id_incoherent_totals" and cov2["found"] is False, cov2
    assert cov2["n_entries"] is None and cov2["frac_with_phenotype"] is None, cov2
    assert "cannot do" in cov2["interpretation"], cov2["interpretation"]
    # and a taxon that is absent from the taxonomy while its filter works is the other status
    probe3 = TriTrypIds()
    probe3._db_total = UNIPROTKB_TOTAL_MEASURED
    probe3._total = lambda q: 7
    # A real 404 for this taxon while the endpoint still works: the control taxon must resolve, or
    # an endpoint that resolves nothing would be allowed to prove that this taxon does not exist.
    probe3.u.c.get = lambda path, *a, **k: (
        {"scientificName": VERIFIED_STRAIN_PREFIXES["Tb927"]} if f"taxonomy/{TAXON_CONTROL}" in path
        else None)
    cov3 = probe3.organism_coverage(NO_SUCH_TAXON)
    assert cov3["status"] == "organism_id_not_in_uniprot_taxonomy" and cov3["found"] is False, cov3
    assert cov3["organism_filter_applied"] is True and cov3["n_entries"] == 7, cov3
    assert cov3["frac_with_phenotype"] is None, cov3          # not a measurement, so no fraction
    # The coherence guard had the SAME fails-open shape as filter_applied, one line below it, and was
    # left there when that one was fixed: with every sub-count missing its header `subs` is empty,
    # `and subs` is falsy, and the guard evaluates to "coherent". Found by grepping for the pattern,
    # not by reading. A missing sub-count is also not a sub-count of zero -- the fractions were
    # None/int, which raised a TypeError from inside the function instead of using its vocabulary.
    probe_subs = TriTrypIds()
    probe_subs._db_total = UNIPROTKB_TOTAL_MEASURED
    probe_subs._total = lambda q: 8596 if q == f"organism_id:{TB_927}" else None
    cov_subs = probe_subs.organism_coverage(TB_927)
    assert cov_subs["status"] == "uniprot_total_header_missing", cov_subs["status"]
    assert cov_subs["found"] is False, cov_subs
    assert cov_subs["frac_with_phenotype"] is None and cov_subs["n_reviewed"] is None, cov_subs
    assert "not a sub-count of zero" in cov_subs["interpretation"], cov_subs["interpretation"]
    # One missing sub-count is enough: the guard set is symmetric between n_entries and its parts.
    probe_one = TriTrypIds()
    probe_one._db_total = UNIPROTKB_TOTAL_MEASURED
    probe_one._total = lambda q: (8596 if q == f"organism_id:{TB_927}"
                                  else (None if "disruption" in q else 100))
    assert probe_one.organism_coverage(TB_927)["status"] == "uniprot_total_header_missing"
    # And a genuinely incoherent set still reports incoherence, so the new branch did not swallow it.
    probe_inc = TriTrypIds()
    probe_inc._db_total = UNIPROTKB_TOTAL_MEASURED
    probe_inc._total = lambda q: 10 if q == f"organism_id:{TB_927}" else 99
    assert probe_inc.organism_coverage(TB_927)["status"] == "organism_id_incoherent_totals"

    # an uncountable answer (no x-total-results header) is not an organism with no entries
    probe4 = TriTrypIds()
    probe4._db_total = UNIPROTKB_TOTAL_MEASURED
    # None for the organism asked about, a real total for the control query, so the control passes
    # and the uncountable answer is what gets reported
    probe4._total = lambda q: None if str(TC_CLB) in q else 8596
    cov4 = probe4.organism_coverage(TC_CLB)
    assert cov4["status"] == "uniprot_total_header_missing" and cov4["found"] is False, cov4
    assert cov4["n_entries"] is None and cov4["frac_with_xref"] is None, cov4


@check("organism_coverage names the taxon it measured, checked against UniProt's taxonomy endpoint")
def test_organism_coverage_taxon_name():
    for oid in (TB_927, TC_CLB, 5693, 5661):
        cov = _I.organism_coverage(oid)
        live = _I.u.c.get(f"taxonomy/{oid}.json") or {}
        assert cov["status"] == "measured" and cov["found"] is True, cov
        # the expectation comes from the live service, not from a literal in this file
        assert cov["taxon_scientific_name"] == live["scientificName"], (cov, live.get("rank"))
        assert cov["taxon_scientific_name"], cov          # filled on a measured row, not just absent
        assert cov["taxon_rank"] == live["rank"], (cov["taxon_rank"], live["rank"])
        assert cov["organism_filter_applied"] is True, cov
        assert cov["n_reviewed"] is None or cov["n_reviewed"] <= cov["n_entries"], cov
        assert cov["n_with_disruption_phenotype"] <= cov["n_entries"], cov
    # the strain this module attributes to the Tb927 prefix is the name the taxonomy endpoint serves
    assert _I.organism_coverage(TB_927)["taxon_scientific_name"] == VERIFIED_STRAIN_PREFIXES["Tb927"]
    # 5661 is a species, and it is L. donovani rather than the genus the old docstring implied
    tc = _I.organism_coverage(5661)
    assert tc["taxon_rank"] == "species" and "donovani" in tc["taxon_scientific_name"], tc
    assert (tc["n_entries"], tc["n_reviewed"], tc["n_with_veupathdb_xref"],
            tc["n_with_disruption_phenotype"]) == (8887, 41, 8825, 4), tc


# ------------------------------------------------- TRAP: one identifier parser for both halves
@check("TRAP identifier: TriTrypDB.gene() parses its id like TriTrypIds and never requests 'None'")
def test_keyed_gene_id_parsing():
    posted = []
    keyed = TriTrypDB(api_key="TEST-KEY")
    keyed.c.post = lambda path, body=None, **k: (posted.append(body), {"attributes": {"x": 1}})[1]
    # gene(None) used to build a records POST for the literal gene id "None" and, against a 200,
    # return {'found': True, 'gene_id': 'None', 'strain_prefix': 'None'}
    g = keyed.gene(None)
    assert g["found"] is False and g["reason"] == "invalid_gene_id_format", g
    assert g["gene_id"] is None, g["gene_id"]              # reported as passed, not as "None"
    assert posted == [], posted                            # and no request was built for it
    frag = keyed.gene(QUERY_FRAGMENT)
    assert frag["reason"] == "invalid_gene_id_format" and frag["gene_id"] == QUERY_FRAGMENT, frag
    # a foreign project is a project answer, not a format error: the WDK body carries project_id
    foreign = keyed.gene("PlasmoDB:" + PLASMO_GENE)
    assert foreign["reason"] == "only_other_veupathdb_project", foreign
    assert foreign["gene_id"] == PLASMO_GENE and foreign["project_asked"] == "PlasmoDB", foreign
    assert foreign["project"] == "TriTrypDB", foreign
    assert posted == [], posted
    # this project's own qualified form was rejected as malformed; it must resolve to the bare id
    ok = keyed.gene("TriTrypDB:" + TB_GENE)
    assert ok["found"] is True and ok["gene_id"] == TB_GENE, ok
    assert ok["strain_prefix"] == "Tb927", ok
    assert len(posted) == 1 and posted[0]["primaryKey"][0]["value"] == TB_GENE, posted
    # the 200 shape of this route has never been seen from here, so a body with no attributes must
    # not read as a gene record that exists and says nothing
    keyed.c.post = lambda path, body=None, **k: {"attributes": {}}
    empty = keyed.gene(TB_GENE)
    assert empty["found"] is False, empty
    assert empty["reason"] == "keyed_record_without_attributes", empty
    assert empty["unverified_response_shape"] is True, empty
    # the shared parser is the same one TriTrypIds uses, with the same answers
    assert parse_gene_id(None) == (None, "invalid_gene_id_format")
    assert parse_gene_id("TriTrypDB:" + TB_GENE) == (TB_GENE, None)
    assert parse_gene_id("PlasmoDB:" + PLASMO_GENE) == (PLASMO_GENE, "only_other_veupathdb_project")
    assert parse_gene_id(QUERY_FRAGMENT) == (QUERY_FRAGMENT, "invalid_gene_id_format")
    assert _I._parse_gene_id("TriTrypDB:" + TB_GENE) == (TB_GENE, None)


@check("TRAP identifier: a rejected accession is keyed by what the caller passed, not by 'NONE'")
def test_accession_failure_keyed_as_passed():
    m = _I.genes_by_accession([None, "", TB_GENE_ACC])
    assert "NONE" not in m["reasons"], sorted(str(k) for k in m["reasons"])
    assert m["reasons"][None] == "invalid_accession_format", m["reasons"]
    assert m["reasons"][""] == "invalid_accession_format", m["reasons"]
    assert m["reasons"][TB_GENE_ACC] == "mapped", m["reasons"]
    # an empty string used to be dropped from the batch silently, so it appeared in no count at all
    assert m["n_requested"] == 3 and m["n_invalid_format"] == 2, m
    assert m["by_accession"][None] == [] and m["by_accession"][""] == [], m["by_accession"]
    assert sum(1 for v in m["reasons"].values() if v == "invalid_accession_format") == 2, m["reasons"]
    # both rejects are unmapped, and `unmapped` must survive a key that is not a string
    assert m["n_unmapped"] == 2 and None in m["unmapped"] and "" in m["unmapped"], m["unmapped"]
    # a lowercase accession is still normalised to the accession it is
    assert _I.genes_by_accession([TB_GENE_ACC.lower()])["reasons"][TB_GENE_ACC] == "mapped"


# ------------------------------------------------- TRAP: a capped pull is not a count
@check("TRAP truncation: a capped reverse lookup is flagged in every method that carries the number")
def test_truncation_is_carried():
    rows = [{"primaryAccession": f"P{i:05d}", "entryType": "UniProtKB reviewed (Swiss-Prot)",
             "uniProtKBCrossReferences": [{"database": "VEuPathDB", "id": f"TriTrypDB:{TB_GENE}"}]}
            for i in range(500)]
    probe = TriTrypIds()

    def capped_search(*a, **k):
        probe.u.truncated = True
        return rows
    probe.u.search = capped_search
    probe.u.c.get = lambda path, *a, **k: {"primaryAccession": "P00000"}   # no comments -> no anns
    r = probe.accessions_for_gene(TB_GENE)
    assert r["found"] is True and r["n_accessions"] == 500, r["n_accessions"]
    assert r["truncated"] is True, r                      # used to be absent from the result entirely
    assert r["n_accessions_is_lower_bound"] is True and r["row_cap"] == GENE_HITS_CAP, r
    assert probe.n_truncated_lookups == 1, probe.n_truncated_lookups
    # the three sibling methods that re-publish that count must carry the flag too
    p = probe.phenotype_evidence(gene_id=TB_GENE)
    assert p["truncated"] is True, p
    panel = probe.phenotype_panel(gene_ids=[TB_GENE])
    assert panel["truncated"] is True and panel["n_truncated_lookups"] == 1, panel
    # three lookups were capped (the reverse lookup, the phenotype call and the panel call), and the
    # provenance number is that exact count, not "at least"
    assert probe.provenance()["n_truncated_lookups"] == 3, probe.provenance()
    # and the batch direction: a block that hits its cap means the batch is incomplete
    batch = TriTrypIds()

    def capped_batch(*a, **k):
        batch.u.truncated = True
        return []
    batch.u.search = capped_batch
    b = batch.genes_by_accession([NO_SUCH_ACC])
    assert b["truncated"] is True and b["n_truncated_blocks"] == 1, b
    # real data is nowhere near the cap, and the module's documented worst case is live-checked:
    # BCY84_02439 is the most-shared gene id on species-level T. cruzi entries
    worst = _I.accessions_for_gene("BCY84_02439")
    assert worst["n_accessions"] == MAX_ACCESSIONS_PER_GENE_ID_MEASURED == 26, worst["n_accessions"]
    assert worst["truncated"] is False and worst["n_accessions_is_lower_bound"] is False, worst
    assert worst["n_accessions"] < GENE_HITS_CAP, worst
    clean = _I.phenotype_evidence(gene_id=TB_PHENO_GENE)
    assert clean["truncated"] is False, clean
    assert _I.phenotype_panel(gene_ids=[TB_PHENO_GENE])["truncated"] is False


@check("TRAP identifier: a lowercase gene id keeps its strain attribution and its asked-for spelling")
def test_canonical_gene_id_casing():
    lo = _I.accessions_for_gene(TB_GENE.lower())
    assert lo["found"] is True and lo["accessions"] == [TB_GENE_ACC], lo
    # used to answer gene_id 'tb927.10.6940' / strain_prefix 'tb927', for which no strain is attributed
    assert lo["gene_id"] == TB_GENE and lo["strain_prefix"] == "Tb927", lo
    assert lo["gene_id_as_asked"] == TB_GENE.lower(), lo
    assert VERIFIED_STRAIN_PREFIXES.get(lo["strain_prefix"]), lo["strain_prefix"]
    # the canonical spelling is the one the live cross-reference carries, not a guess about casing
    xr = [x["id"] for x in lo["entries"][0]["uniProtKBCrossReferences"]
          if x["database"] == "VEuPathDB"]
    assert f"TriTrypDB:{lo['gene_id']}" in xr, (xr, lo["gene_id"])
    assert _I.phenotype_evidence(gene_id=TB_PHENO_GENE.lower())["gene_id"] == TB_PHENO_GENE
    # a caller-qualified foreign project is echoed, never confirmed; a live one is confirmed
    typo = _I.accessions_for_gene("TriTryDB:" + TB_GENE)
    assert typo["reason"] == "only_other_veupathdb_project", typo
    assert typo["projects_found"] == ["TriTryDB"] and typo["project_verified"] is False, typo
    live = _I.accessions_for_gene(PLASMO_GENE)
    assert live["projects_found"] == ["PlasmoDB"] and live["project_verified"] is True, live
    assert _I.accessions_for_gene(TB_GENE)["project_verified"] is True


def main():
    passed, failed = 0, []
    for name, fn in _checks:
        try:
            fn()
            print(f"  PASS  {name}")
            passed += 1
        except Exception as e:
            print(f"  FAIL  {name}\n          {type(e).__name__}: {e}")
            failed.append(name)
    print(f"\n{passed}/{len(_checks)} passed")
    if failed:
        print("failed: " + ", ".join(failed))
    return 1 if failed else 0


# pytest compatibility: every check is already a module-level test_ function.
if __name__ == "__main__":
    sys.exit(main())
