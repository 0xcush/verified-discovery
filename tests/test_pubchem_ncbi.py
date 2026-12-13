#!/usr/bin/env python
"""Tests for lib/bio/pubchem.py and lib/bio/ncbi.py.
Run: .venv/bin/python tests/test_pubchem_ncbi.py  (pytest-compatible too).

Real identifiers and real ground truth throughout — aspirin's formula, haemoglobin beta's assay list,
AID 1030's title — because the failures that matter here only appear on live database content. The
counts these clients return grow as records are deposited, so every count assertion is a lower bound
plus a sanity ceiling, never an equality: `Brazil[All Fields]` in BioProject was 2813 on 2026-10-17 and
will only rise. Assertions on *structure* and on *silent-failure detection* are exact.
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.pubchem import PubChem, SMILES_KEYS
from bio.ncbi import NCBI, LATAM_COUNTRIES, ESEARCH_ID_CAP, ORGANISM_HOMONYMS

ASPIRIN_CID = 2244
IBUPROFEN_CID = 3672
BENZNIDAZOLE_CID = 31593          # the Chagas front-line drug: the domain-relevant case
HBB_ACC = "P68871"                # haemoglobin beta
ABSENT_ACC = "Q7Z9Q9"             # well-formed UniProt-shaped accession with no PubChem assays
BAD_CID = 999999999
ALDH_AID = 1030

_checks = []


def check(name):
    def deco(fn):
        _checks.append((name, fn))
        return fn
    return deco


# ---------------------------------------------------------------- PubChem properties
@check("pubchem: aspirin CID 2244 has molecular formula C9H8O4")
def test_aspirin_formula():
    p = PubChem()
    recs = p.compound_properties(cids=[ASPIRIN_CID])
    assert len(recs) == 1, recs
    r = recs[0]
    assert r["CID"] == ASPIRIN_CID and r["_query_cid"] == ASPIRIN_CID
    assert r["MolecularFormula"] == "C9H8O4", r["MolecularFormula"]
    # MolecularWeight comes back as a JSON *string*; a caller doing arithmetic must cast.
    assert isinstance(r["MolecularWeight"], str), type(r["MolecularWeight"])
    assert abs(float(r["MolecularWeight"]) - 180.16) < 0.05
    assert p.unmapped_cids == [] and p.unmapped_names == []


@check("pubchem: benznidazole resolves BY NAME and its SMILES is found under either key spelling")
def test_benznidazole_by_name():
    """The domain case. PubChem answers a `CanonicalSMILES` request with the key
    `ConnectivitySMILES`, so a caller that indexes one spelling gets a KeyError on live data."""
    p = PubChem()
    recs = p.compound_properties(names=["benznidazole"],
                                 props=("MolecularFormula", "CanonicalSMILES", "XLogP"))
    assert len(recs) == 1, recs
    r = recs[0]
    assert r["_query_name"] == "benznidazole"
    assert r["CID"] == BENZNIDAZOLE_CID, r["CID"]
    assert r["MolecularFormula"] == "C12H12N4O3", r["MolecularFormula"]
    # The requested key is NOT the key that comes back; the alias is what callers must use.
    present = [k for k in SMILES_KEYS if r.get(k)]
    assert present, f"no SMILES under any known spelling: {sorted(r)}"
    assert "ConnectivitySMILES" in present, (
        "the API is documented here as answering CanonicalSMILES with ConnectivitySMILES; if that "
        f"changed, the alias logic needs revisiting (got {present})")
    assert r["SMILES"] == r[present[0]]
    assert "N+](=O)[O-]" in r["SMILES"], r["SMILES"]   # the nitroimidazole that makes it a prodrug
    assert p.unmapped_names == []


@check("pubchem: an unresolvable name and a nonexistent CID are REPORTED, not silently dropped")
def test_unmapped_reporting():
    """A bad CID in a batch returns `{"CID": 999999999}` with HTTP 200 and no properties — the only
    signal that the identifier is wrong. A bad name 404s."""
    p = PubChem()
    recs = p.compound_properties(cids=[ASPIRIN_CID, BAD_CID, IBUPROFEN_CID],
                                 names=["benznidazole", "notacompoundzzqq"])
    assert p.unmapped_cids == [BAD_CID], p.unmapped_cids
    assert p.unmapped_names == ["notacompoundzzqq"], p.unmapped_names
    got = {r["CID"] for r in recs}
    assert got == {ASPIRIN_CID, IBUPROFEN_CID, BENZNIDAZOLE_CID}, got
    assert BAD_CID not in got, "a property-less row must never flow on as data"


# ---------------------------------------------------------------- PubChem assay summary
@check("pubchem: assaysummary rows are zipped to the Columns header, not to positions")
def test_assay_summary_zip():
    """Proves the Columns/Row zip is correct rather than merely non-empty: every dict's keys must be
    exactly the declared header, and a known cell must land under its own column name."""
    p = PubChem()
    rows = p.assay_summary(ASPIRIN_CID)
    assert len(rows) > 5000, len(rows)          # 6194 on 2026-10-17, grows with deposition
    header = ["AID", "Panel Member ID", "SID", "CID", "Activity Outcome", "Target Accession",
              "Target GeneID", "Activity Value [uM]", "Activity Name", "Assay Name", "Assay Type",
              "PubMed ID", "RNAi"]
    for r in rows[:50]:
        assert list(r.keys()) == header, (list(r.keys()), header)
    # Positional ground truth: the CID column must hold the compound we asked for, in EVERY row.
    assert {r["CID"] for r in rows} == {str(ASPIRIN_CID)}, "the CID column is not the CID column"
    first = rows[0]
    assert first["AID"] == "1" and first["SID"] == "87798", first
    assert first["Activity Outcome"] == "Inactive", first
    assert "NCI human tumor cell line" in first["Assay Name"], first["Assay Name"]
    assert first["Assay Type"] == "Confirmatory", first
    assert first["Panel Member ID"] is None, "an empty cell must become None, not ''"
    outcomes = {r["Activity Outcome"] for r in rows}
    assert "Inactive" in outcomes, outcomes   # PubChem carries negatives; ChEMBL does not


@check("pubchem: assay_summary caps at max_records and says so via `truncated`")
def test_assay_summary_truncation():
    p = PubChem()
    rows = p.assay_summary(ASPIRIN_CID, max_records=10)
    assert len(rows) == 10 and p.truncated is True
    p.assay_summary(ASPIRIN_CID, max_records=100_000)
    assert p.truncated is False
    # benznidazole, the domain case, is also heavily screened
    bz = p.assay_summary(BENZNIDAZOLE_CID)
    assert len(bz) > 3000, len(bz)
    assert {r["CID"] for r in bz} == {str(BENZNIDAZOLE_CID)}
    assert p.assay_summary(BAD_CID) == [], "no bioactivity must be an empty list, not None"


# ---------------------------------------------------------------- PubChem assays by target
@check("pubchem: aids_for_accession(P68871) returns ints including the verified AID 910")
def test_aids_for_accession():
    p = PubChem()
    aids = p.aids_for_accession(HBB_ACC)
    assert isinstance(aids, list) and aids, aids
    assert all(isinstance(a, int) for a in aids), [type(a) for a in aids[:5]]
    assert 910 in aids, aids[:20]
    assert len(aids) >= 69, len(aids)
    assert aids == sorted(set(aids)), "must be sorted and de-duplicated"
    assert p.aids_for_accession(HBB_ACC.lower()) == aids, "accession must be case-insensitive"


@check("pubchem: a nonexistent accession returns [] and does not raise")
def test_aids_absent_accession():
    p = PubChem()
    assert p.aids_for_accession(ABSENT_ACC) == []
    assert p.aids_for_accession("") == []
    # Trap worth a test of its own: a placeholder-looking accession can be REAL. P99999 is human
    # cytochrome c, so a test that used it as the negative control would have failed for the wrong reason.
    assert p.aids_for_accession("P99999"), "P99999 is human cytochrome c and does have assays"


@check("pubchem: AID 1030's description names the ALDH1A1 qHTS assay and its depositor")
def test_assay_description():
    p = PubChem()
    recs = p.assay_descriptions([ALDH_AID])
    assert len(recs) == 1, recs
    r = recs[0]
    assert r["aid"] == ALDH_AID
    assert "Aldehyde Dehydrogenas" in r["name"], r["name"]
    assert r["source_db"] == "NCGC" and r["source_id"] == "ALDH101", r
    # description/comment arrive as LISTS of paragraphs, joined here into one string.
    assert isinstance(r["description"], str) and "ALDH1A1" in r["description"], r["description"][:200]
    assert isinstance(r["comment"], str) and "qHTS" in r["comment"]
    # The target block carries an NCBI protein accession, not the UniProt one a caller searched by.
    assert r["target_accessions"] == ["AAP35567.1"], r["target_accessions"]
    assert p.failed_aids == []


@check("pubchem: assay_descriptions batches, keeps order-independent coverage and caps honestly")
def test_assay_descriptions_batching():
    p = PubChem()
    aids = p.aids_for_accession(HBB_ACC)[:12]
    recs = p.assay_descriptions(aids, chunk=5)
    assert {r["aid"] for r in recs} == set(aids), ({r["aid"] for r in recs}, set(aids))
    assert p.failed_aids == [] and p.truncated is False
    capped = p.assay_descriptions(aids, max_records=3, chunk=5)
    assert len(capped) == 3 and p.truncated is True
    assert p.assay_descriptions([]) == []
    assert p.assay_descriptions(["not-an-aid"]) == []
    hbb = [r for r in recs if r["aid"] == 910][0]
    assert "Hemoglobin Beta Chain" in hbb["name"], hbb["name"]


@check("pubchem: provenance reports real calls and the client is cache-backed")
def test_pubchem_provenance():
    p = PubChem()
    p.compound_properties(cids=[ASPIRIN_CID])
    before = p.c.cache_hits
    p.compound_properties(cids=[ASPIRIN_CID])
    assert p.c.cache_hits == before + 1, "an identical request must be served from disk cache"
    prov = p.provenance()
    assert prov["base"].endswith("/rest/pug")
    assert prov["n_calls_live"] + prov["n_calls_cached"] == prov["n_urls"] > 0
    assert prov["last_retrieved"], "a brief needs the retrieval timestamp"
    assert p.c.sleep >= 0.25, "PubChem throttles above 5 req/s; the floor must hold"
    assert PubChem(sleep=0.0).c.sleep >= 0.25, "a caller must not be able to undercut the floor"


# ---------------------------------------------------------------- NCBI counts
@check("ncbi: count('bioproject', Brazil) is a positive int and the repeat is cache-served")
def test_ncbi_count_and_cache():
    n = NCBI()
    term = n.country_term("Brazil")
    assert term == '"Brazil"[All Fields]', term
    c1 = n.count("bioproject", term)
    assert isinstance(c1, int) and not isinstance(c1, bool), type(c1)
    assert c1 > 1000, c1               # 2813 on 2026-10-17; monotone in time, so a lower bound
    assert c1 < 10_000_000, c1
    before = n.c.cache_hits
    c2 = n.count("bioproject", term)
    assert c2 == c1
    assert n.c.cache_hits == before + 1, (
        f"the same count must be replayed from cache, not re-fetched (hits {before} -> {n.c.cache_hits})")
    assert n.last["query_translation"] == '"Brazil"[All Fields]', n.last["query_translation"]
    assert n.last["phrases_not_found"] == [] and n.last["fields_not_found"] == []


@check("ncbi: a dropped field tag RAISES instead of returning the wider query's count")
def test_ncbi_dropped_field_raises():
    """The headline silent failure. BioProject has no Affiliation index: Entrez answers HTTP 200 with
    `count=2813` — identical to `Brazil[All Fields]` — an empty `fieldsnotfound`, and a
    `querytranslation` of `"Brazil"[All Fields]`. The number looks fine and answers a different
    question. PubMed, which does have the index, must still work."""
    n = NCBI()
    plain = n.count("bioproject", n.country_term("Brazil"))
    try:
        n.count("bioproject", n.country_term("Brazil", field="Affiliation"))
        raise AssertionError("a silently dropped field tag must raise, not return a plausible number")
    except RuntimeError as e:
        assert "affiliation" in str(e).lower() and "silently drops" in str(e), str(e)
    # Same query, opted out of the check: the count is the UNTAGGED one, which is the whole point.
    loose = n.count("bioproject", n.country_term("Brazil", field="Affiliation"), assert_fields=False)
    assert loose == plain, (loose, plain)
    # PubMed supports [Affiliation], so the tag survives translation and the call goes through.
    pm = n.count("pubmed", n.country_term("Brazil", field="Affiliation"))
    assert pm > 100_000, pm
    assert "[affiliation]" in n.last["query_translation"].lower(), n.last["query_translation"]


@check("ncbi: an invalid db returns HTTP 200 with an in-payload ERROR, which must raise")
def test_ncbi_bad_db():
    n = NCBI()
    try:
        n.count("notadb", '"Brazil"[All Fields]')
        raise AssertionError("an invalid db name must raise")
    except RuntimeError as e:
        assert "Invalid db name" in str(e), str(e)


@check("ncbi: counts_by_term and counts_by_country cover every country and order sanely")
def test_ncbi_counts_by():
    n = NCBI()
    by = n.counts_by_term("bioproject", ['"Brazil"[All Fields]', '"Uruguay"[All Fields]'])
    assert set(by) == {'"Brazil"[All Fields]', '"Uruguay"[All Fields]'}
    assert all(isinstance(v, int) for v in by.values())
    assert by['"Brazil"[All Fields]'] > by['"Uruguay"[All Fields]'], by
    sub = n.counts_by_country("assembly", countries=["Brazil", "Costa Rica", "Dominican Republic"])
    assert set(sub) == {"Brazil", "Costa Rica", "Dominican Republic"}
    assert all(isinstance(v, int) and v >= 0 for v in sub.values()), sub
    # multi-word names must be quoted as a phrase, or they become two ANDed words
    assert n.country_term("Costa Rica") == '"Costa Rica"[All Fields]'
    assert n.country_term("Brazil", extra='"chagas disease"[MeSH Terms]') == \
        '("Brazil"[All Fields]) AND ("chagas disease"[MeSH Terms])'
    assert len(LATAM_COUNTRIES) == 26 and "Brazil" in LATAM_COUNTRIES


@check("ncbi: the Argentina organism homonym is real and exclude_organism quantifies it")
def test_ncbi_organism_homonym():
    """Argentina is also a plant genus, so a country count is contaminated by taxonomy. The size of the
    contamination is a number a brief must be able to report, not a caveat to hand-wave."""
    assert "Argentina" in ORGANISM_HOMONYMS and "Chile" in ORGANISM_HOMONYMS
    n = NCBI()
    plain = n.count("bioproject", n.country_term("Argentina"))
    excl = n.count("bioproject", n.country_term("Argentina", exclude_organism=True))
    assert plain > excl > 0, (plain, excl)
    assert plain - excl >= 5, f"the [Organism] overlap should be real and measurable: {plain - excl}"
    org = n.count("bioproject", '"Argentina"[Organism]')
    assert org >= plain - excl, (org, plain, excl)
    # Quoting suppresses Entrez's own expansion of the bare term, which is itself a difference.
    bare = n.count("bioproject", "Argentina[All Fields]")
    assert "[Organism]" in n.last["query_translation"], n.last["query_translation"]
    assert bare >= plain, (bare, plain)


# ---------------------------------------------------------------- NCBI ids & summaries
@check("ncbi: esearch respects retmax, flags server-side truncation, and ids are usable")
def test_ncbi_esearch():
    n = NCBI()
    ids = n.esearch("bioproject", n.country_term("Brazil"), retmax=5)
    assert len(ids) == 5 and all(isinstance(i, str) and i.isdigit() for i in ids), ids
    assert n.truncated is True, "5 of thousands is truncated and must say so"
    # The documented-elsewhere-but-unenforced reality: esearch never returns more than 9999 ids.
    big = n.esearch("pubmed", "cancer", retmax=100_000)
    assert len(big) <= ESEARCH_ID_CAP, len(big)
    assert len(big) >= 9000, f"expected the server cap near {ESEARCH_ID_CAP}, got {len(big)}"
    assert n.truncated is True
    assert n.last["count"] > len(big)
    assert n.search("bioproject", n.country_term("Brazil"), retmax=0)["ids"] == []


@check("ncbi: esummary returns one dict per uid and surfaces an unretrievable record")
def test_ncbi_esummary():
    n = NCBI()
    ids = n.esearch("bioproject", n.country_term("Brazil"), retmax=5)
    recs = n.esummary("bioproject", ids)
    assert len(recs) == 5, len(recs)
    assert {r["uid"] for r in recs} == set(ids)
    assert all(r.get("project_acc", "").startswith("PRJ") for r in recs), [r.get("project_acc") for r in recs]
    assert n.missing_uids == []
    # A nonexistent uid is reported INSIDE a 200 payload; it must stay visible, not vanish.
    bad = n.esummary("bioproject", [str(BAD_CID)])
    assert len(bad) == 1 and bad[0].get("error"), bad
    assert "cannot get document summary" in bad[0]["error"]
    assert n.esummary("bioproject", []) == []


@check("ncbi: a zero-hit term reports the unfound phrase instead of looking like a real zero")
def test_ncbi_zero_hits():
    n = NCBI()
    r = n.search("pubmed", "zzqqxxnotarealthing[All Fields]", retmax=1)
    assert r["count"] == 0 and r["ids"] == []
    assert "zzqqxxnotarealthing" in r["phrases_not_found"], r
    assert any("No items found" in m for m in r["messages"]), r["messages"]


@check("ncbi: the politeness floor and provenance hold")
def test_ncbi_provenance():
    n = NCBI()
    assert n.c.sleep >= 0.4 and NCBI(sleep=0.0).c.sleep >= 0.4, "NCBI allows 3 req/s without a key"
    n.count("bioproject", n.country_term("Peru"))
    prov = n.provenance()
    assert "eutils.ncbi.nlm.nih.gov" in prov["base"]
    assert prov["n_urls"] > 0 and prov["last_retrieved"]
    assert any("esearch.fcgi" in u for u in prov["sample_urls"]), prov["sample_urls"]


@check("ncbi: a count that could not be read is not a count of zero")
def test_ncbi_count_is_not_fabricated():
    """`int(res.get("count", 0))` made a missing count a count of zero.

    esearch always returns one beside the idlist, so its absence means the payload is not an esearch
    result -- and this client's whole point is that NCBI answers a dropped field tag with HTTP 200, so
    a zero invented here is indistinguishable from a real absence of records.
    """
    n = NCBI()
    assert n.count("pubmed", "Trypanosoma cruzi[Title]") > 1000
    for name, body in (("no count", {"esearchresult": {"idlist": []}}),
                       ("a null count", {"esearchresult": {"count": None, "idlist": []}}),
                       ("a non-numeric count", {"esearchresult": {"count": "many", "idlist": []}})):
        probe = NCBI()
        probe.c.get = lambda *a, **k: body
        raised = None
        try:
            probe.search("pubmed", "x", assert_fields=False)
        except RuntimeError as e:
            raised = str(e)
        assert raised and "not a count of zero" in raised, (name, raised)
    # A real zero still comes through as zero. (`search` returns the record; `esearch` returns the
    # id list alone, which is why the count is read off the former.)
    probe = NCBI()
    probe.c.get = lambda *a, **k: {"esearchresult": {"count": "0", "idlist": [],
                                                     "querytranslation": "x"}}
    assert probe.search("pubmed", "x", assert_fields=False)["count"] == 0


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
