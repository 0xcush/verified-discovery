#!/usr/bin/env python
"""Tests for lib/bio/ensembl.py and lib/bio/interpro.py.

Run: .venv/bin/python tests/test_ensembl_interpro.py   (pytest-compatible too).

These hit the live APIs with real identifiers — BRCA2, TPMT, haemoglobin beta, p53 — because the
failures that matter here only appear on real database content: an option name Ensembl silently drops,
a taxon id outside the vertebrate division that answers 200 with an empty list, cursor paging that
cannot be driven by an offset. Every call is disk-cached by `bio.http.Cached`, so a re-run is cheap.
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.ensembl import Ensembl, SUPPORTED_DIVISIONS
from bio.interpro import InterPro, ENTRY_TYPES

# ---- ground truth, all verified live against the public APIs -------------------------------------
BRCA2_ENSG = "ENSG00000139618"        # Ensembl 116, GRCh38, chromosome 13, strand +1
TPMT_ENSG = "ENSG00000137364"         # thiopurine S-methyltransferase, the pharmacogenomics gene
MOUSE_TPMT_ENSG = "ENSMUSG00000021376"
TCRUZI_TAXON = 5693                   # Trypanosoma cruzi: a valid NCBI taxon, NOT in EnsemblVertebrates
MOUSE_TAXON = 10090
HBB = "P68871"                        # haemoglobin beta; 5 InterPro entries
HBB_N_ENTRIES = 5
GLOBIN_DOMAIN = "IPR000971"           # Globin, type=domain
HBB_FAMILY = "IPR002337"              # Hemoglobin, beta-type, type=family
TP53 = "P04637"                       # 9 InterPro entries: enough to force several small pages
NONSENSE_SYMBOL = "NOTAREALGENE123"
NONSENSE_ACC = "NOTANACC"

_checks = []


def check(name):
    def deco(fn):
        _checks.append((name, fn))
        return fn
    return deco


_ENS = Ensembl()
_IPR = InterPro()


# ---------------------------------------------------------------- Ensembl: gene lookup
@check("Ensembl gene('BRCA2') returns the exact Ensembl gene id ENSG00000139618")
def test_gene_brca2():
    rec = _ENS.gene("BRCA2")
    assert rec is not None, "BRCA2 must resolve"
    assert rec["id"] == BRCA2_ENSG, rec.get("id")
    assert rec["display_name"] == "BRCA2", rec.get("display_name")
    assert rec["biotype"] == "protein_coding", rec.get("biotype")
    assert rec["seq_region_name"] == "13" and rec["strand"] == 1, (rec.get("seq_region_name"), rec.get("strand"))
    assert rec["start"] < rec["end"]


@check("Ensembl gene() on a nonsense symbol returns None without raising (HTTP 400, not 404)")
def test_gene_nonsense():
    # Ensembl answers an unresolvable symbol with 400 {"error":"No valid lookup found for symbol ..."}.
    # Cached raises on 400, so the client must catch exactly that status and hand back None.
    assert _ENS.gene(NONSENSE_SYMBOL) is None


@check("Ensembl genes() batches via POST and reports the unmapped-symbol count")
def test_genes_batch():
    r = _ENS.genes(["BRCA2", "TPMT", NONSENSE_SYMBOL])
    assert r["n_requested"] == 3, r
    assert r["genes"]["BRCA2"]["id"] == BRCA2_ENSG
    assert r["genes"]["TPMT"]["id"] == TPMT_ENSG
    # The POST omits symbols it cannot resolve rather than erroring; they must come back as a count.
    assert r["n_unmapped"] == 1 and r["unmapped"] == [NONSENSE_SYMBOL], r
    assert len(r["genes"]) == 2


# ---------------------------------------------------------------- Ensembl: the `;` option trap
@check("Ensembl client builds ';'-joined options with content-type=application/json and no stray '&'")
def test_option_joining():
    url = Ensembl._opts("homology/symbol/homo_sapiens/TPMT",
                        format="condensed", target_species="mus_musculus")
    assert url == ("homology/symbol/homo_sapiens/TPMT?content-type=application/json"
                   ";format=condensed;target_species=mus_musculus"), url
    # and the URL actually requested (what Cached handed to requests) must have the same shape
    _ENS.orthologues("TPMT", target_species="mus_musculus")
    live = _ENS.last_url
    assert live.startswith("https://rest.ensembl.org/homology/symbol/homo_sapiens/TPMT?"), live
    assert "content-type=application/json" in live, live
    assert ";format=condensed" in live and ";target_species=mus_musculus" in live, live
    qs = live.split("?", 1)[1]
    assert "&" not in qs, f"Cached._url joins params with '&'; options must be built into the path: {live}"
    assert live.count("?") == 1, live


@check("Ensembl SILENTLY IGNORES a misspelled option and returns the unfiltered Compara set")
def test_misspelled_option_is_ignored():
    # The failure mode the asserted filters exist for. `target_speces` (typo) is dropped without
    # complaint: HTTP 200, homologies across the whole division, indistinguishable from a filtered call.
    bad = _ENS._request(Ensembl._opts("homology/symbol/homo_sapiens/TPMT",
                                      format="condensed", target_speces="mus_musculus"))
    homs = [h for rec in bad["data"] for h in rec.get("homologies", [])]
    species = {h["species"] for h in homs}
    assert len(species) > 50, f"expected the unfiltered set, got {len(species)} species"
    assert "mus_musculus" in species
    # ...while the correctly spelled option really does filter.
    good = _ENS.orthologues("TPMT", target_species="mus_musculus")
    assert {h["species"] for h in good["homologies"]} == {"mus_musculus"}, good["homologies"]


# ---------------------------------------------------------------- Ensembl: orthologues
@check("the orthologue target-filter guard RAISES on a real unfiltered response")
def test_orthologue_filter_guard_fires():
    # The previous test shows the API can hand back the unfiltered set; this one shows the client
    # refuses it instead of reporting 209 species' homologies as mouse orthologues. The unfiltered body
    # is the genuine cached response for the misspelled option, injected where a filtered one was asked
    # for — which is exactly the shape a dropped filter produces.
    unfiltered = _ENS._request(Ensembl._opts("homology/symbol/homo_sapiens/TPMT",
                                             format="condensed", target_speces="mus_musculus"))
    real = _ENS._request
    _ENS._request = lambda *a, **k: unfiltered
    try:
        _ENS.orthologues("TPMT", target_species="mus_musculus")
    except RuntimeError as e:
        assert "filter did not hold" in str(e), str(e)
    else:
        raise AssertionError("a dropped target filter must raise, not be returned as data")
    finally:
        _ENS._request = real
    # and the guard does not fire on the genuinely filtered call
    assert _ENS.orthologues("TPMT", target_species="mus_musculus")["n_homologies"] >= 1


@check("InterPro._assert_filter raises on a mismatch and passes on a match")
def test_interpro_assert_filter():
    ok = [{"type": "domain"}, {"type": "domain"}]
    InterPro._assert_filter(ok, "type", "domain", "test")           # must not raise
    mixed = [{"type": "domain"}, {"type": "family"}, {"type": None}]
    try:
        InterPro._assert_filter(mixed, "type", "domain", "test")
    except RuntimeError as e:
        assert "did not hold" in str(e) and "family" in str(e), str(e)
    else:
        raise AssertionError("a dropped type= filter must raise, not be returned as data")


@check("orthologues('TPMT', target_species='mus_musculus') returns an ortholog_* homology")
def test_orthologues_mouse():
    r = _ENS.orthologues("TPMT", target_species="mus_musculus")
    assert r["gene_id"] == TPMT_ENSG, r["gene_id"]
    assert r["n_homologies"] >= 1 and r["n_homologies"] == len(r["homologies"])
    assert r["target_in_division"] is True and r["matched_species"] == "mus_musculus", r
    assert r["empty_reason"] is None, r
    orths = [h for h in r["homologies"] if str(h.get("type", "")).startswith("ortholog")]
    assert orths, [h.get("type") for h in r["homologies"]]
    assert MOUSE_TPMT_ENSG in {h["id"] for h in orths}, orths
    assert orths[0]["method_link_type"] == "ENSEMBL_ORTHOLOGUES", orths[0]
    # the type string is kept verbatim; an ortholog and a paralog are not interchangeable
    assert any(h["type"] == "ortholog_one2one" for h in orths), orths


@check("orthologues(target_taxon=10090) filters by taxon and is asserted against the response")
def test_orthologues_by_taxon():
    r = _ENS.orthologues("TPMT", target_taxon=MOUSE_TAXON)
    assert r["target_in_division"] is True and r["matched_species"] == "mus_musculus", r
    assert r["n_homologies"] >= 1
    assert {h["species"] for h in r["homologies"]} == {"mus_musculus"}, r["homologies"]


@check("orthologues(target_taxon=5693) flags the T. cruzi EMPTY case as a division gap, not 'no ortholog'")
def test_orthologues_tcruzi_division_gap():
    # The test that stops a future brief publishing "T. cruzi has no human ortholog".
    # rest.ensembl.org serves EnsemblVertebrates only; taxon 5693 is a valid NCBI taxon with no genome
    # there, and Ensembl answers HTTP 200 with "homologies": [] — which reads exactly like a negative
    # result and is not one.
    r = _ENS.orthologues("TPMT", target_taxon=TCRUZI_TAXON)
    assert r["homologies"] == [] and r["n_homologies"] == 0, r
    # assert the FLAG, not just the emptiness:
    assert r["target_in_division"] is False, r
    assert r["empty_reason"] == "target_not_in_division", r["empty_reason"]
    assert r["empty_reason"] != "no_ortholog_in_division", "must never be reported as a real negative"
    assert r["supported_divisions"] == SUPPORTED_DIVISIONS
    note = r["note"].lower()
    assert "not" in note and "division" in note, r["note"]
    assert "not evidence" in note or "coverage gap" in note, r["note"]
    # and the division really does lack it, independent of the homology call
    assert _ENS.in_division(target_taxon=TCRUZI_TAXON) == (False, None)
    assert _ENS.in_division(target_taxon=MOUSE_TAXON)[0] is True


@check("an out-of-division species NAME fails loudly, and is still reported as a division gap")
def test_orthologues_tcruzi_by_name():
    # Asymmetry worth a test: the name raises HTTP 400 ("Can not find internal name for species"),
    # the taxon id returns 200 + []. Both must land on the same honest verdict.
    r = _ENS.orthologues("TPMT", target_species="trypanosoma_cruzi")
    assert r["n_homologies"] == 0
    assert r["target_in_division"] is False and r["empty_reason"] == "target_not_in_division", r


@check("Ensembl division metadata is self-checking (356 vertebrate genomes, one division)")
def test_species_division():
    sp = _ENS.species()
    assert len(sp) > 300, len(sp)
    assert {s["division"] for s in sp} == set(SUPPORTED_DIVISIONS), {s["division"] for s in sp}
    assert isinstance(_ENS.release(), int) and _ENS.release() >= 110, _ENS.release()


# ---------------------------------------------------------------- InterPro
@check("entries_for_protein('P68871') returns IPR entries including the globin family")
def test_interpro_hbb():
    ents = _IPR.entries_for_protein(HBB)
    assert len(ents) == HBB_N_ENTRIES, [e["accession"] for e in ents]
    assert _IPR.last_count == HBB_N_ENTRIES, _IPR.last_count
    accs = {e["accession"] for e in ents}
    assert all(a.startswith("IPR") for a in accs), accs
    assert GLOBIN_DOMAIN in accs and HBB_FAMILY in accs, accs
    by_acc = {e["accession"]: e for e in ents}
    assert by_acc[GLOBIN_DOMAIN]["type"] == "domain", by_acc[GLOBIN_DOMAIN]
    # the globin FAMILY, specifically: type is kept and must not be collapsed into "domain"
    fams = [e for e in ents if e["type"] == "family"]
    assert HBB_FAMILY in {e["accession"] for e in fams}, fams
    assert "globin" in by_acc[GLOBIN_DOMAIN]["name"].lower()
    assert all(e["source_database"] == "interpro" for e in ents), ents
    assert all(e["type"] in ENTRY_TYPES for e in ents), {e["type"] for e in ents}
    # documented ordering: superfamilies, then families, then domains
    order = [ENTRY_TYPES.index(e["type"]) for e in ents]
    assert order == sorted(order), [(e["type"], e["accession"]) for e in ents]
    assert _IPR.truncated is False


@check("domain_architecture keeps only type=domain, and the sent type= filter is asserted")
def test_domain_architecture():
    doms = _IPR.domain_architecture(HBB)
    assert doms, doms
    assert all(d["type"] == "domain" for d in doms), doms
    assert GLOBIN_DOMAIN in {d["accession"] for d in doms}, doms
    # the two homologous_superfamily entries describing the same globin fold are excluded on purpose
    assert HBB_FAMILY not in {d["accession"] for d in doms}
    assert len(doms) < HBB_N_ENTRIES, "families/superfamilies must not be counted as domains"
    assert [d["accession"] for d in doms] == sorted(d["accession"] for d in doms)


@check("InterPro silently ignores an unrecognised parameter (why every filter is asserted)")
def test_interpro_ignores_unknown_param():
    body = _IPR.c.request(f"entry/InterPro/protein/uniprot/{HBB}/?nonsense_param=zzz&page_size=20", None)
    assert body["count"] == HBB_N_ENTRIES, body["count"]
    assert len(body["results"]) == HBB_N_ENTRIES, "unknown params return the UNFILTERED set with HTTP 200"


@check("InterPro cursor paging advances past page 1 with no duplicated accession")
def test_interpro_cursor_paging():
    # There is no offset parameter: paging is driven only by the `next` URL's opaque cursor.
    small = _IPR.entries_for_protein(TP53, page_size=3)
    assert _IPR.last_count == 9, _IPR.last_count
    assert len(small) == 9, [e["accession"] for e in small]
    assert len(small) > 3, "must have collected more than one page's worth"
    assert _IPR.last_pages >= 3, _IPR.last_pages
    accs = [e["accession"] for e in small]
    assert len(accs) == len(set(accs)), f"duplicate accession across pages: {accs}"
    # same entries however the pages are cut
    big = _IPR.entries_for_protein(TP53, page_size=100)
    assert {e["accession"] for e in big} == set(accs), (sorted(accs), sorted(e["accession"] for e in big))
    assert _IPR.last_pages == 1, _IPR.last_pages


@check("InterPro max_records caps and sets truncated rather than silently returning partial data")
def test_interpro_truncation():
    capped = _IPR.entries_for_protein(TP53, max_records=4, page_size=2)
    assert len(capped) == 4, capped
    assert _IPR.truncated is True, "a capped pull must announce itself"
    full = _IPR.entries_for_protein(TP53, page_size=100)
    assert len(full) == 9 and _IPR.truncated is False


@check("entries_for_proteins reports unmapped accessions as a count, never dropping them")
def test_interpro_batch_unmapped():
    r = _IPR.entries_for_proteins([HBB, TP53, NONSENSE_ACC, HBB])
    assert r["n_requested"] == 3, r["n_requested"]          # the duplicate is collapsed
    assert r["n_entries"] == HBB_N_ENTRIES + 9, r["n_entries"]
    # InterPro answers both "unknown accession" and "no entries" with HTTP 204, so this is an upper bound
    assert r["n_unmapped"] == 1 and r["unmapped"] == [NONSENSE_ACC], r
    assert r["by_accession"][NONSENSE_ACC] == [], r["by_accession"][NONSENSE_ACC]
    assert r["truncated"] == [], r["truncated"]


# ---------------------------------------------------------------- caching / provenance
@check("a second identical request is served from the on-disk cache (cache_hits rises)")
def test_cache_hits():
    before_e, before_i = _ENS.c.cache_hits, _IPR.c.cache_hits
    _ENS.gene("BRCA2")
    _IPR.entries_for_protein(HBB)
    assert _ENS.c.cache_hits > before_e, (before_e, _ENS.c.cache_hits)
    assert _IPR.c.cache_hits > before_i, (before_i, _IPR.c.cache_hits)


@check("provenance() delegates to Cached and reports real URLs")
def test_provenance():
    for client, base in ((_ENS, "https://rest.ensembl.org"), (_IPR, "https://www.ebi.ac.uk/interpro/api")):
        p = client.provenance()
        assert p["base"] == base, p
        assert p["n_urls"] > 0 and p["sample_urls"], p
        assert p["last_retrieved"], p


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


# pytest compatibility: expose each check as a module-level test_ function (already named test_*).
if __name__ == "__main__":
    sys.exit(main())
