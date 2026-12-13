#!/usr/bin/env python
"""Tests for lib/bio/string_db.py and lib/bio/ena.py.

Run: .venv/bin/python tests/test_string_ena.py   (pytest-compatible too)

These hit the real STRING and ENA Portal APIs with real identifiers, because the failures that matter
here only appear on real database content: STRING silently 404s a comma-joined identifier list and
pads a single-gene query with ten partners of its own; ENA stores `country` as the free text
"Brazil:Brazil" and answers HTTP 500 for a field that is valid on another result type. Every response
is disk-cached by request, so a second run is served from cache.

Ground truths asserted here were verified live on 2026-10-17. Archive counts only grow, so count
assertions are written as lower bounds.
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.string_db import STRING, CHANNELS, CURATED_CHANNELS, combine_channels
from bio.ena import ENA
from bio.trials import LATAM_COUNTRIES

# A real, well-characterised human panel: p53 and its canonical regulators/effectors. Chosen because
# these pairs have genuine curated experimental evidence AND heavy text-mining evidence, so the
# channel filter has something to bite on.
P53_PANEL = ["TP53", "MDM2", "ATM", "CHEK2", "CDKN1A", "BAX", "EP300", "SIRT1", "BRCA1", "RB1"]
NONSENSE_GENE = "NOTAREALGENE123"

T_CRUZI_TAXID = 5693            # Trypanosoma cruzi; the Chagas pathogen in bio.regions.NTD
# Verified live 2026-10-17: ENA read_run records with country="Brazil".
N_BRAZIL_TCRUZI_TAX_TREE = 316      # tax_tree(5693): T. cruzi and every subspecies/strain below it
N_BRAZIL_TCRUZI_TAX_EQ = 232        # tax_eq(5693):   T. cruzi exactly

_checks = []


def check(name):
    def deco(fn):
        _checks.append((name, fn))
        return fn
    return deco


# ---------------------------------------------------------------- STRING
@check("STRING.network(['TP53']) returns edges carrying every evidence subscore")
def test_string_network_subscores():
    s = STRING(sleep=0.2)
    net = s.network(["TP53"])
    assert isinstance(net, list) and len(net) > 0, f"expected a non-empty edge list, got {net!r}"
    for e in net:
        for k in ("score", "escore", "tscore", "dscore"):
            assert k in e, f"edge missing {k}: {sorted(e)}"
            assert 0.0 <= float(e[k]) <= 1.0, f"{k}={e[k]} outside 0-1"
        for k in CHANNELS:
            assert k in e, f"edge missing channel {k}: {sorted(e)}"
        assert e["preferredName_A"] and e["preferredName_B"]
    nodes = {e["preferredName_A"] for e in net} | {e["preferredName_B"] for e in net}
    assert "TP53" in nodes, nodes
    # A single identifier is padded by STRING with ~10 partners of its own choosing, so the network is
    # a neighbourhood and NOT "the edges among TP53". add_nodes=0 proves the padding is real.
    assert s.network(["TP53"], add_nodes=0) == [], "add_nodes=0 on one identifier must give no edges"
    assert len(nodes) > 1, "the padded single-gene network should contain STRING-added partners"


@check("STRING joins identifiers with a carriage return; a comma gets no network at all")
def test_string_identifier_joining():
    # STRING's API answers HTTP 404 to a comma-joined `identifiers` list, which this repo's HTTP layer
    # turns into None -> an empty network. A caller who used a comma would silently analyse nothing.
    assert STRING._ids(["TP53", "MDM2"]) == "TP53\rMDM2"
    assert STRING._ids("TP53") == "TP53"
    assert "," not in STRING._ids(["TP53", "MDM2", "ATM"])
    try:
        STRING._ids([])
        raise AssertionError("an empty identifier list must raise, not query the whole proteome")
    except ValueError:
        pass
    s = STRING(sleep=0.2)
    net = s.network(["TP53", "MDM2", "ATM"], add_nodes=0)
    names = {e["preferredName_A"] for e in net} | {e["preferredName_B"] for e in net}
    assert len(net) > 0 and names <= {"TP53", "MDM2", "ATM"}, (len(net), names)


@check("combine_channels over all 7 channels reproduces STRING's reported combined score")
def test_string_combine_formula():
    # If the noisy-OR-with-prior recombination did not reproduce the API's own `score`, the
    # curated-only score would not be comparable to it and the channel filter would be meaningless.
    s = STRING(sleep=0.2)
    net = s.network(P53_PANEL, add_nodes=0)
    assert len(net) > 10, len(net)
    worst = max(abs(combine_channels(e, CHANNELS) - float(e["score"])) for e in net)
    assert worst < 0.01, f"recombined score deviates from STRING's by {worst:.4f}"
    # A channel subset is a noisy-OR over fewer terms, so it can only ever be lower.
    for e in net:
        assert combine_channels(e, CURATED_CHANNELS) <= combine_channels(e, CHANNELS) + 1e-9
        assert combine_channels(e, None) == float(e["score"])


@check("curated-only degree <= combined-score degree on the same node set (the point of the filter)")
def test_string_degree_channel_inequality():
    s = STRING(sleep=0.2)
    curated = s.degree(P53_PANEL, channels=CURATED_CHANNELS, min_score=0.4)
    combined = s.degree(P53_PANEL, channels=None, min_score=0.4)
    assert set(curated) == set(combined) and len(curated) > 1, (sorted(curated), sorted(combined))
    for node in curated:
        assert curated[node] <= combined[node], (
            f"{node}: curated-only degree {curated[node]} exceeds combined degree {combined[node]}; "
            "excluding evidence channels can only remove edges")
    # And it must actually bite: text-mining and co-expression carry real edges in this panel.
    assert sum(curated.values()) < sum(combined.values()), (
        "dropping text-mining/co-expression changed nothing, so the filter is not being applied")
    assert all(isinstance(v, int) and v >= 0 for v in curated.values())
    # The inequality must hold at every threshold, including below the API's own default 400 cutoff
    # on the combined score (which degree() pushes down so no qualifying edge is lost).
    prev = None
    for ms in (0.15, 0.4, 0.7, 0.9):
        cur, comb = s.degree(P53_PANEL, min_score=ms), s.degree(P53_PANEL, channels=None, min_score=ms)
        assert all(cur[n] <= comb[n] for n in cur), (ms, cur, comb)
        total = sum(cur.values())
        assert prev is None or total <= prev, f"degree must fall as min_score rises: {ms} gave {total} > {prev}"
        prev = total


@check("STRING.resolve counts a nonsense identifier as unresolved and does not raise")
def test_string_resolve_unresolved():
    s = STRING(sleep=0.2)
    r = s.resolve(["TP53", "MDM2", NONSENSE_GENE])
    assert r["mapping"]["TP53"].endswith("ENSP00000269305"), r["mapping"]
    assert "MDM2" in r["mapping"]
    assert NONSENSE_GENE not in r["mapping"]
    assert r["unresolved"] == [NONSENSE_GENE], r["unresolved"]
    assert r["n_input"] == 3 and r["n_resolved"] == 2 and r["n_unresolved"] == 1
    assert abs(r["unresolved_fraction"] - 1 / 3) < 1e-9
    # STRING answers HTTP 404 when it can map NOTHING; that must be a count, not an exception.
    allbad = s.resolve([NONSENSE_GENE, "ZZQQXX999"])
    assert allbad["n_resolved"] == 0 and allbad["n_unresolved"] == 2
    assert allbad["unresolved_fraction"] == 1.0 and allbad["mapping"] == {}


@check("STRING required_score post-condition holds and interaction_partners respects its cap")
def test_string_filters_asserted():
    s = STRING(sleep=0.2)
    hi = s.network(["TP53"], required_score=900)
    assert len(hi) > 0 and min(float(e["score"]) for e in hi) >= 0.9, (
        "required_score is on STRING's 0-1000 scale while `score` is 0-1")
    assert len(hi) < len(s.network(["TP53"])), "a 900 cutoff must remove edges the default 400 keeps"
    ip = s.interaction_partners("TP53", limit=5)
    assert len(ip) == 5 and s.truncated is True, (len(ip), s.truncated)
    assert all("TP53" in (e["preferredName_A"], e["preferredName_B"]) for e in ip), \
        "interaction_partners must never pad with edges that do not touch the query protein"
    assert s.last_taxon == 9606, s.last_taxon


@check("STRING curated evidence is far thinner for a NTD pathogen than for human (project-critical)")
def test_string_curated_coverage_by_species():
    # Measured 2026-10-17: 200/200 of human TP53's top partners clear a curated-only score of 0.4;
    # only 7 of the 87 partners STRING offers for T. cruzi cruzipain do, the rest being text-mining.
    # Every NTD brief in this project works on exactly such an organism, so this asymmetry decides
    # whether a STRING-derived network means anything there.
    s = STRING(sleep=0.2)

    def curated_fraction(gene, species):
        ip = s.interaction_partners(gene, species=species, limit=200)
        assert len(ip) > 10, (gene, species, len(ip))
        good = [e for e in ip if combine_channels(e, CURATED_CHANNELS) >= 0.4]
        return len(good) / len(ip)

    human = curated_fraction("TP53", 9606)
    cruzi = curated_fraction("CRUZIPAIN", T_CRUZI_TAXID)
    assert human > 0.9, human
    assert cruzi < 0.5, cruzi
    assert cruzi < human, (cruzi, human)
    # STRING answers a species request with its own reference strain, so the taxon differs by design.
    assert s.last_taxon == 353153, s.last_taxon
    # Non-model-organism identifier mapping fails often; the count is what must be reported.
    r = s.resolve(["CRUZIPAIN", "TcCRT", NONSENSE_GENE], species=T_CRUZI_TAXID)
    assert r["n_unresolved"] >= 2 and r["resolved_taxa"] == {"353153": 1}, r


@check("STRING provenance records the calls and a repeat call is served from cache")
def test_string_cache_and_provenance():
    s = STRING(sleep=0.2)
    s.network(["TP53", "MDM2"], add_nodes=0)
    before = s.c.cache_hits
    s.network(["TP53", "MDM2"], add_nodes=0)
    assert s.c.cache_hits == before + 1, (before, s.c.cache_hits)
    p = s.provenance()
    assert p["base"].endswith("string-db.org/api") and p["n_urls"] >= 2, p


# ---------------------------------------------------------------- ENA
@check("ENA.normalise_country strips the free-text ':region' suffix and the stray whitespace")
def test_ena_normalise_country():
    # Both of these are real values seen in one ENA sample result set for Brazil.
    assert ENA.normalise_country("Brazil:Brazil") == "Brazil"
    assert ENA.normalise_country("Brazil: Brazil") == "Brazil"
    assert ENA.normalise_country("Brazil") == "Brazil"
    assert ENA.normalise_country("  Brazil : Sao Paulo ") == "Brazil"
    assert ENA.normalise_country("Peru:Loreto, Iquitos") == "Peru"
    # A missing country is common and must stay distinguishable, not become "".
    assert ENA.normalise_country("") is None
    assert ENA.normalise_country(None) is None
    assert ENA.normalise_country(":Amazonas") is None


@check("ENA.count on Brazil + T. cruzi read runs matches the verified ground truth")
def test_ena_count_ground_truth():
    e = ENA()
    n_tree = e.count("read_run", f'country="Brazil" AND tax_tree({T_CRUZI_TAXID})')
    assert isinstance(n_tree, int), type(n_tree)        # /count returns a JSON *string*
    # Verified 316 on 2026-10-17. The archive only grows, so assert a lower bound.
    assert n_tree >= N_BRAZIL_TCRUZI_TAX_TREE, f"{n_tree} < verified {N_BRAZIL_TCRUZI_TAX_TREE}"
    n_eq = e.count("read_run", f'country="Brazil" AND tax_eq({T_CRUZI_TAXID})')
    assert n_eq >= N_BRAZIL_TCRUZI_TAX_EQ, f"{n_eq} < verified {N_BRAZIL_TCRUZI_TAX_EQ}"
    # tax_tree includes the subspecies/strains below the taxon; tax_eq does not. A brief that says
    # "T. cruzi" but queries tax_tree is counting strains too.
    assert n_eq < n_tree, f"tax_eq ({n_eq}) must be a strict subset of tax_tree ({n_tree}) here"
    assert ENA.taxon_clause(5693) == "tax_tree(5693)"
    assert ENA.taxon_clause(5693, tax_exact=True) == "tax_eq(5693)"


@check("ENA.count_by_country returns int counts over the project's LATAM list, Brazil positive")
def test_ena_count_by_country():
    e = ENA()
    subset = [c for c in ["Brazil", "Argentina", "Colombia", "Mexico", "Belize"] if c in LATAM_COUNTRIES]
    assert len(subset) == 5, "these must come from the project's own LATAM_COUNTRIES list"
    got = e.count_by_country("read_run", countries=subset, taxon=T_CRUZI_TAXID)
    assert set(got) == set(subset), got
    assert all(isinstance(v, int) and v >= 0 for v in got.values()), got
    assert got["Brazil"] > 0, got
    assert got["Brazil"] >= N_BRAZIL_TCRUZI_TAX_TREE, got
    # A zero is a real answer (no submissions), not a failure, and must not be dropped from the dict.
    assert "Belize" in got
    # The default country list is the project's, imported rather than retyped.
    import bio.ena as ena_mod
    assert ena_mod.LATAM_COUNTRIES is LATAM_COUNTRIES and len(LATAM_COUNTRIES) == 26


@check("ENA.search normalises country, keeps the raw value, and flags truncation")
def test_ena_search_normalises():
    e = ENA()
    rows = e.search("sample", 'country="Brazil"',
                    ["accession", "country", "collection_date", "scientific_name"], limit=5)
    assert len(rows) == 5 and e.truncated is True, (len(rows), e.truncated)
    for r in rows:
        assert r["country"] == "Brazil", r
        assert "country_raw" in r, r
        assert ENA.normalise_country(r["country_raw"]) == "Brazil", r
    assert any(":" in (r["country_raw"] or "") for r in rows), \
        "the raw field really does carry the 'country:region' form; the test is only meaningful if so"
    # An empty result set is data, not an error.
    empty = e.search("read_run", f'country="Belize" AND tax_eq({T_CRUZI_TAXID})', ["run_accession"], limit=10)
    assert empty == [] and e.truncated is False, empty


@check("asking for field 'country' on result=study raises OUR clear error, not an HTTP 500")
def test_ena_field_validation():
    e = ENA()
    # The Portal API answers HTTP 500 {"message":"Unknown search field:country"} here, which the
    # retrying HTTP layer would turn into five attempts and then an error naming neither the field
    # nor the fix. Validation against /returnFields must catch it first.
    for call in (lambda: e.count("study", 'country="Brazil"'),
                 lambda: e.search("study", 'country="Brazil"', ["study_accession", "country"], limit=2)):
        try:
            call()
            raise AssertionError("expected a ValueError naming the invalid field")
        except ValueError as ex:
            msg = str(ex)
            assert "country" in msg and "study" in msg, msg
            assert "sample" in msg, f"the error should point at a result type that does have it: {msg}"
    assert "country" not in e.return_fields("study")
    assert "country" in e.return_fields("sample") and "country" in e.return_fields("read_run")
    # An unknown result type is caught too, rather than surfacing the API's 400.
    try:
        e.count("zzznotaresult", 'country="Brazil"')
        raise AssertionError("expected a ValueError on an unknown result type")
    except ValueError as ex:
        assert "zzznotaresult" in str(ex), str(ex)
    # `accession` is accepted by /search on every result type but is listed by NO /returnFields
    # response, so strict validation against that listing alone would reject a working field.
    assert "accession" not in e.return_fields("sample")
    assert e.validate("sample", query='country="Brazil"', fields=["accession"]) is True


@check("ENA query_fields parses filter fields and ignores quoted values and taxon functions")
def test_ena_query_fields():
    assert ENA.query_fields('country="Brazil" AND tax_tree(5693)') == ["country"]
    assert ENA.query_fields('collection_date>=2020-01-01 AND country="Peru"') == ["collection_date", "country"]
    # A quoted value containing '=' or a field name must not be mistaken for a filter field.
    assert ENA.query_fields('description="country=Brazil" AND country="Chile"') == ["description", "country"]
    assert ENA.query_fields("tax_eq(5693)") == []
    assert ENA.query_fields("") == [] and ENA.query_fields(None) == []


@check("ENA provenance records the calls and a repeat call is served from cache")
def test_ena_cache_and_provenance():
    e = ENA()
    q = f'country="Argentina" AND tax_tree({T_CRUZI_TAXID})'
    e.count("read_run", q)
    before = e.c.cache_hits
    e.count("read_run", q)
    assert e.c.cache_hits == before + 1, (before, e.c.cache_hits)
    p = e.provenance()
    assert p["base"].endswith("ena/portal/api") and p["n_urls"] >= 2, p
    assert p["last_retrieved"] is not None, p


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


# pytest compatibility: each check is already a module-level test_ function.
if __name__ == "__main__":
    sys.exit(main())
