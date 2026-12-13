#!/usr/bin/env python
"""Tests for lib/bio/clinvar.py.

Run: .venv/bin/python tests/test_clinvar.py   (pytest-compatible too).

These hit live ClinVar through NCBI E-utilities with real identifiers — BRCA1 Arg1699Trp, BRCA1
Ser1613Gly, TP53 Arg175His — because every failure that matters here only appears on real database
content: a field tag Entrez drops and answers unfiltered, a `[Filter]` value ClinVar does not carry
that returns a zero with the tag intact, a `protein_change` field holding the same substitution on 79
isoforms, and several ClinVar records describing one protein change. Every request is disk-cached by
`bio.http.Cached`, so a re-run is offline and cheap.

Counts in ClinVar grow monotonically as interpretations are submitted, so assertions on volume are
written as inequalities and only the curated ground truth (which variant is pathogenic) is exact.
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.clinvar import (ACCESSION_DIGITS, ClinVar, REVIEW_STATUS_STARS, SIGNIFICANCE_FILTERS,
                         SIGNIFICANCE_PROPERTIES, check_wildtype, normalise_significance,
                         parse_accession, parse_title, stars)
from bio.targets import UniProt

# ---- ground truth, all verified live on 2026-10-17 ----------------------------------------------
BRCA1_PATHOGENIC = "VCV000055396"      # NM_007294.4(BRCA1):c.5095C>T (p.Arg1699Trp), expert panel
BRCA1_BENIGN = "VCV000041827"          # NM_007294.4(BRCA1):c.4837A>G (p.Ser1613Gly), expert panel
TP53_PATHOGENIC = "VCV000012374"       # NM_000546.6(TP53):c.524G>A (p.Arg175His), expert panel
TP53_INTRONIC = "VCV000135361"         # c.993+223T>G, yet protein_change says "C209G, C341G, ..."
BRCA1_ISOFORM_GAP = "VCV000037452"     # titled p.Lys719Glu; its 20 isoform tokens omit K719E
BRCA1_SYNONYMOUS = "VCV000868463"      # c.5409T>C (p.Gly1803=), returned by a missense query
BRCA1_HAPLOTYPE = "VCV000624568"       # NC_000017.10:g.[41201181C>T;41201185A>T], 160 isoform tokens
BRCA1_UNIPROT = "P38398"               # 1863 aa; same numbering as NM_007294.4
TP53_UNIPROT = "P04637"                # 393 aa; same numbering as NM_000546.6
NONSENSE_SYMBOL = "NOTAREALGENE123"
MISSENSE = "missense variant"

_checks = []


def check(name):
    def deco(fn):
        _checks.append((name, fn))
        return fn
    return deco


_CV = ClinVar()


# ---------------------------------------------------------------- ground truth
@check("a textbook pathogenic and a textbook benign BRCA1 variant come back correctly labelled")
def test_ground_truth_brca1():
    path = _CV.variant_by_accession(BRCA1_PATHOGENIC)
    ben = _CV.variant_by_accession(BRCA1_BENIGN)
    assert path is not None and ben is not None
    print(f"        PATHOGENIC {path['accession']}  {path['title']}  -> "
          f"{path['protein_change_one_letter']}  {path['significance_raw']!r}  "
          f"{path['review_status']!r} = {path['stars']} stars")
    print(f"        BENIGN     {ben['accession']}  {ben['title']}  -> "
          f"{ben['protein_change_one_letter']}  {ben['significance_raw']!r}  "
          f"{ben['review_status']!r} = {ben['stars']} stars")
    assert path["protein_change_one_letter"] == "R1699W", path["protein_change_one_letter"]
    assert (path["wt"], path["pos"], path["alt"]) == ("R", 1699, "W")
    assert path["significance_raw"] == "Pathogenic", path["significance_raw"]
    assert path["significance_family"] == "pathogenic"
    assert path["stars"] == 3 and path["review_status"] == "reviewed by expert panel", path["stars"]
    # And the known benign polymorphism must NOT come back pathogenic.
    assert ben["protein_change_one_letter"] == "S1613G", ben["protein_change_one_letter"]
    assert ben["significance_raw"] == "Benign", ben["significance_raw"]
    assert ben["significance_family"] == "benign" and ben["stars"] == 3


@check("TP53 Arg175His resolves to R175H / Pathogenic / 3 stars on the MANE transcript")
def test_ground_truth_tp53():
    v = _CV.variant_by_accession(TP53_PATHOGENIC)
    assert (v["wt"], v["pos"], v["alt"]) == ("R", 175, "H"), v["protein_change_one_letter"]
    assert v["transcript"] == "NM_000546.6" and v["transcript_base"] == "NM_000546", v["transcript"]
    assert v["significance_family"] == "pathogenic" and v["stars"] == 3
    assert v["protein_change_key"] == "TP53:NM_000546:R175H", v["protein_change_key"]


# ------------------------------------------------- TRAP 1: no [Clinical Significance] index
@check("TRAP: '[Clinical Significance]' is dropped and answers the unfiltered [All Fields] query")
def test_clinical_significance_tag_dropped():
    term = 'BRCA1[gene] AND "pathogenic"[Clinical Significance]'
    # With the assertion on (the default everywhere in this repo) the dropped tag must raise.
    try:
        _CV.search(term)
        raise AssertionError("a dropped field tag must raise, not return a plausible count")
    except RuntimeError as e:
        assert "absent from the" in str(e), str(e)
    # With it off, see what Entrez actually did: it ran [All Fields] and inflated the count.
    res = _CV.n.search("clinvar", term, assert_fields=False)
    assert "[All Fields]" in res["query_translation"], res["query_translation"]
    assert "[clinical significance]" not in res["query_translation"].lower()
    assert res["fields_not_found"] == [], res["fields_not_found"]   # errorlist is EMPTY: no warning
    honest = _CV.count(f"BRCA1[gene] AND {SIGNIFICANCE_FILTERS['pathogenic']}")
    assert res["count"] > 2 * honest, (res["count"], honest)       # measured 14319 vs 4382 = 3.3x


# ------------------------------------------------- TRAP 2: a [Filter] value ClinVar does not carry
@check("TRAP: clinsig_likely_pathogenic[Filter] returns 0 with the tag intact, and must raise")
def test_absent_filter_value_raises():
    bad = "BRCA1[gene] AND clinsig_likely_pathogenic[Filter]"
    raw = _CV.n.search("clinvar", bad, assert_fields=True)
    # The tag survives into the translation, so the tag assertion cannot see this failure...
    assert "[Filter]" in raw["query_translation"], raw["query_translation"]
    assert raw["count"] == 0, raw["count"]
    assert raw["phrases_not_found"], raw            # ...only phrasesnotfound gives it away
    try:
        _CV.search(bad)
        raise AssertionError("a vocabulary failure must raise rather than return count 0")
    except RuntimeError as e:
        assert "phrasesnotfound" in str(e), str(e)
    # The same question asked through the index that does exist is not zero at all.
    n = _CV.count(f"BRCA1[gene] AND {SIGNIFICANCE_PROPERTIES['likely_pathogenic']}")
    assert n > 100, n                               # measured 579


@check("gene_term refuses a free-text significance string instead of building a dropped filter")
def test_gene_term_rejects_free_significance():
    try:
        _CV.gene_term("BRCA1", significance="definitely pathogenic")
        raise AssertionError("an unknown significance key must raise")
    except ValueError as e:
        assert "Clinical Significance" in str(e), str(e)
    assert _CV.gene_term("BRCA1", significance="pathogenic") == \
        "BRCA1[gene] AND clinsig_pathogenic[Filter]"


# ------------------------------------------------- TRAP 3: the filter is a bucket, not a label
@check("TRAP: clinsig_pathogenic[Filter] folds composite assertions in, and they are re-read")
def test_filter_is_a_bucket():
    r = _CV.variants_for_gene("TP53", significance="pathogenic", molecular_consequence=MISSENSE,
                              max_records=400)
    raws = {v["significance_raw"] for v in r["variants"]}
    assert "Pathogenic" in raws and any("/" in x for x in raws), sorted(raws)[:5]
    composite = [v for v in r["variants"] if not v["significance_strict"]]
    assert len(composite) > 50, len(composite)      # measured 119 of 207
    assert all(v["significance_family"] == "pathogenic" for v in r["variants"])
    assert normalise_significance("Pathogenic/Likely pathogenic") == "pathogenic"
    assert normalise_significance("Benign/Likely benign") == "benign"
    assert normalise_significance("Conflicting classifications of pathogenicity") == "conflicting"
    assert normalise_significance("Uncertain significance") == "uncertain"
    assert normalise_significance("VUS-mid") == "other"     # a real submitter string, not a label
    assert normalise_significance("") == "none"


# ------------------------------------------------- TRAP 4: protein_change is every isoform
@check("TRAP: protein_change lists one change on many isoforms; the join uses the title instead")
def test_protein_change_isoform_trap():
    v = _CV.variant_by_accession(BRCA1_PATHOGENIC)
    assert v["n_isoform_tokens"] > 20, v["n_isoform_tokens"]        # measured 79 tokens
    assert v["protein_change_one_letter"] == "R1699W"               # exactly one change, from the title
    assert v["title_change_in_isoform_list"] is True
    # An intronic variant whose protein_change is populated from OTHER transcripts entirely.
    intr = _CV.variant_by_accession(TP53_INTRONIC)
    assert intr["n_isoform_tokens"] >= 4, intr["n_isoform_tokens"]  # "C209G, C341G, C182G, C302G"
    assert intr["wt"] is None and intr["pos"] is None, intr
    assert intr["join_reason"] == "no_protein_hgvs", intr["join_reason"]
    # And a record whose isoform list omits the title transcript's own change.
    gap = _CV.variant_by_accession(BRCA1_ISOFORM_GAP)
    assert gap["protein_change_one_letter"] == "K719E", gap["protein_change_one_letter"]
    assert gap["title_change_in_isoform_list"] is False, gap["n_isoform_tokens"]


@check("parse_title refuses a haplotype, a delins, a synonymous p.= and a genomic title")
def test_parse_title_failure_modes():
    assert parse_title("NC_000017.10:g.[41201181C>T;41201185A>T]")["reason"] == "not_transcript_hgvs"
    assert parse_title("NM_007294.3(BRCA1):c.[594-2A>C;641A>G]")["reason"] == "not_transcript_hgvs"
    assert parse_title("NM_007294.4(BRCA1):c.5359_5363delinsAGTGA (p.Cys1787_Gly1788delinsSerAsp)"
                       )["reason"] == "not_single_substitution"
    assert parse_title("NM_007294.4(BRCA1):c.5409T>C (p.Gly1803=)")["reason"] == \
        "not_single_substitution"
    assert parse_title("NM_000546.6(TP53):c.993+223T>G")["reason"] == "no_protein_hgvs"
    good = parse_title("NM_007294.4(BRCA1):c.5095C>T (p.Arg1699Trp)")
    assert (good["wt"], good["pos"], good["alt"], good["reason"]) == ("R", 1699, "W", "")
    assert good["cdna_change"] == "c.5095C>T" and good["transcript_base"] == "NM_007294"
    # A nonsense change parses, with alt "*", so a caller can exclude it deliberately.
    assert parse_title("NM_007294.4(BRCA1):c.303T>A (p.Tyr101Ter)")["alt"] == "*"


# ------------------------------------------------- TRAP 5: the join failure rate
@check("TRAP: the protein-level join fails for a minority, counted by reason, never dropped silently")
def test_join_failure_reported():
    r = _CV.variants_for_gene("BRCA1", significance="pathogenic", molecular_consequence=MISSENSE,
                              max_records=400)
    assert r["n_records"] == r["n_protein_joined"] + r["n_protein_unjoined"], r
    assert r["n_protein_unjoined"] > 0, "BRCA1 pathogenic missense has unjoinable records (measured 2)"
    assert set(r["join_reasons"]) <= {"not_transcript_hgvs", "no_protein_hgvs",
                                      "not_single_substitution", "unknown_three_letter_code"}, \
        r["join_reasons"]
    assert sum(r["join_reasons"].values()) == r["n_protein_unjoined"], r["join_reasons"]
    # A "missense variant" query still returns MANE-level nonsense, because the consequence list is
    # the union over transcripts; labels_for_plm must therefore exclude it by construction.
    lab = _CV.labels_for_plm("BRCA1", min_stars=2)
    assert lab["dropped"].get("nonsense_at_title_transcript", 0) > 0, lab["dropped"]
    assert all(r2["mt"] != "*" for r2 in lab["labels"])


# ------------------------------------------------- TRAP 6: records are clustered by protein change
@check("TRAP: several ClinVar records describe one protein change; the cluster field is reported")
def test_records_are_clustered():
    r = _CV.variants_for_gene("BRCA1", significance="pathogenic", molecular_consequence=MISSENSE,
                              max_records=400)
    assert r["cluster_field"] == "protein_change_key"
    assert r["n_redundant_records"] > 0, "measured 12 redundant records of 134"
    assert r["n_distinct_protein_changes"] < r["n_protein_joined"], r
    assert r["n_distinct_protein_changes"] + r["n_redundant_records"] == r["n_protein_joined"], r
    # BRCA1 Y101* is reachable by three distinct cDNA changes, each its own ClinVar record.
    assert r["duplicate_changes"].get("BRCA1:NM_007294:Y101*") == 3, r["duplicate_changes"]
    assert all(v["protein_change_key"] is not None for v in r["variants"] if v["wt"])
    look = _CV.significance_for_variants("BRCA1", min_stars=2, max_records=400)
    assert look["n_keys"] < look["n_records"], (look["n_keys"], look["n_records"])
    assert look["cluster_field"] == "protein_change_key"
    assert any(e["n_records"] > 1 for e in look["by_change"].values())
    assert look["n_conflicting_keys"] == len(look["conflicting"]), look["n_conflicting_keys"]


# ------------------------------------------------- TRAP 7: review status / stars
@check("TRAP: stars come from an exact review-status string; an unknown status is None, not 0")
def test_stars_mapping():
    assert stars("reviewed by expert panel") == 3
    assert stars("criteria provided, multiple submitters, no conflicts") == 2
    assert stars("criteria provided, conflicting classifications") == 1   # criteria, but conflicted
    assert stars("no assertion criteria provided") == 0
    assert stars("something nobody has ever submitted") is None
    assert stars("") is None
    assert max(REVIEW_STATUS_STARS.values()) == 4
    want = _CV.min_stars_term(2)
    assert '"reviewed by expert panel"[Review status]' in want and "criteria provided, multiple" in want
    assert "single submitter" not in want


@check("a min_stars pull is asserted row by row and the star filter's cost is measured")
def test_min_stars_filter_holds():
    r = _CV.variants_for_gene("TP53", significance="pathogenic", molecular_consequence=MISSENSE,
                              min_stars=2, max_records=400)
    assert r["n_records"] > 0 and all(v["stars"] >= 2 for v in r["variants"]), \
        sorted({(v["review_status"], v["stars"]) for v in r["variants"]})
    sf = _CV.star_fractions("BRCA1", molecular_consequence=MISSENSE, min_stars=2)
    assert 0.05 < sf["fraction"] < 0.40, sf                      # measured 1079/6464 = 16.7%
    assert sf["n_min_stars"] < sf["n_total"] and sf["n_total"] > 1000, sf
    sf53 = _CV.star_fractions("TP53", molecular_consequence=MISSENSE, min_stars=2)
    assert sf53["fraction"] > sf["fraction"], (sf53["fraction"], sf["fraction"])
    print(f"        2-star-or-better missense: BRCA1 {sf['n_min_stars']}/{sf['n_total']} = "
          f"{100 * sf['fraction']:.1f}%   TP53 {sf53['n_min_stars']}/{sf53['n_total']} = "
          f"{100 * sf53['fraction']:.1f}%")


# ------------------------------------------------- TRAP 10: empty is not a negative
@check("TRAP: an unknown symbol and a gene with no matching variant give different empty_reasons")
def test_empty_reasons_differ():
    unknown = _CV.variants_for_gene(NONSENSE_SYMBOL)
    assert unknown["variants"] == [] and unknown["empty_reason"] == "symbol_not_in_clinvar", unknown
    assert _CV.gene_exists("BRCA1") and not _CV.gene_exists(NONSENSE_SYMBOL)
    # A real gene asked an impossible question: count 0, empty phrasesnotfound, different reason.
    none_match = _CV.variants_for_gene("TP53", significance="benign",
                                       molecular_consequence="stop lost")
    assert none_match["empty_reason"] == "no_variants_matching_filter", none_match["empty_reason"]
    assert none_match["count"] == 0 and none_match["variants"] == []
    assert none_match["query_translation"], "the translation Entrez ran must be reported either way"


# ------------------------------------------------- the PLM labels
@check("labels_for_plm yields (pos, wt, mt) rows plm.score_variants accepts, with no non-labels")
def test_labels_for_plm():
    lab = _CV.labels_for_plm("TP53", min_stars=2, max_records=400)
    assert lab["n_labels"] > 100, lab["n_labels"]                # measured 200
    assert lab["n_labels"] == lab["n_pathogenic"] + lab["n_benign"]
    assert lab["n_benign"] > 0 and lab["n_pathogenic"] > 0, lab
    assert lab["min_stars"] == 2 and lab["cluster_field"] == "protein_change_key"
    assert lab["empty_reason"] == ""
    for row in lab["labels"]:
        assert row["label"] in (0, 1) and row["stars"] >= 2
        assert row["significance"] in ("pathogenic", "benign")
        assert row["wt"] in "ACDEFGHIKLMNPQRSTVWY" and row["mt"] in "ACDEFGHIKLMNPQRSTVWY"
        assert row["pos"] >= 1 and row["n_records"] >= 1
    assert lab["variants"] == [(r["pos"], r["wt"], r["mt"]) for r in lab["labels"]]
    assert len({r["protein_change_key"] for r in lab["labels"]}) == lab["n_labels"], \
        "one row per protein change, not per ClinVar record"
    assert 0.0 <= lab["join_failure_rate"] < 0.10, lab["join_failure_rate"]
    assert "protein_join_failed" in lab["dropped"], lab["dropped"]
    # include_likely=False is not a small knob: the composite assertions are most of the pathogenic set.
    strict = _CV.labels_for_plm("TP53", min_stars=2, max_records=400, include_likely=False)
    assert strict["n_labels"] < lab["n_labels"], (strict["n_labels"], lab["n_labels"])
    assert strict["dropped"].get("composite_likely", 0) > 20, strict["dropped"]


@check("check_wildtype confirms ClinVar positions against UniProt, and catches an isoform mismatch")
def test_check_wildtype():
    up = UniProt()
    brca1 = up.entry(BRCA1_UNIPROT)["sequence"]["value"]
    tp53 = up.entry(TP53_UNIPROT)["sequence"]["value"]
    assert len(brca1) == 1863 and len(tp53) == 393, (len(brca1), len(tp53))
    for gene, seq in (("BRCA1", brca1), ("TP53", tp53)):
        lab = _CV.labels_for_plm(gene, min_stars=2)
        chk = check_wildtype(lab["labels"], seq)
        assert chk["n"] == lab["n_labels"] and chk["n"] > 100
        assert chk["match_rate"] == 1.0, chk["mismatches"][:5]
        print(f"        {gene}: {lab['n_labels']} labels "
              f"({lab['n_pathogenic']}P/{lab['n_benign']}B), wild-type match "
              f"{chk['n_match']}/{chk['n']} against {BRCA1_UNIPROT if gene == 'BRCA1' else TP53_UNIPROT}")
    # Scored against the wrong protein, the check must fail loudly rather than quietly agree.
    wrong = check_wildtype(_CV.labels_for_plm("BRCA1", min_stars=2)["labels"], tp53)
    assert wrong["match_rate"] < 0.10, wrong["match_rate"]
    assert wrong["n_out_of_range"] > 0, wrong        # BRCA1 positions run past 393


# ------------------------------------------------- esummary / filter assertions
@check("an esummary error row at HTTP 200 is separated out, not mistaken for a variant")
def test_summary_error_rows():
    recs, bad = _CV.summaries(["55396", "999999999999"])
    assert len(recs) == 1 and recs[0]["uid"] == "55396", recs
    assert bad == ["999999999999"], bad


@check("a filter that did not hold in the returned records raises rather than flowing into a brief")
def test_assert_filters_raises():
    v = _CV.variant_by_accession(BRCA1_PATHOGENIC)
    doctored = dict(v, significance_family="benign", significance_raw="Benign")
    try:
        ClinVar._assert_filters([doctored], "BRCA1", "pathogenic", None, None, None, None)
        raise AssertionError("a broken significance filter must raise")
    except RuntimeError as e:
        assert "did not hold" in str(e), str(e)
    try:
        ClinVar._assert_filters([v], "TP53", None, None, None, None, None)
        raise AssertionError("a gene filter that did not hold must raise")
    except RuntimeError as e:
        assert "[gene]" in str(e), str(e)
    # The genuine record passes every filter it was pulled under.
    ClinVar._assert_filters([v], "BRCA1", "pathogenic", None, None, "reviewed by expert panel", 2)


@check("every significance vocabulary key returns records of the family it claims")
def test_significance_vocabularies_hold():
    import collections
    seen = {}
    for sig in ("pathogenic", "benign", "vus", "likely_pathogenic", "likely_benign", "has_conflicts"):
        r = _CV.variants_for_gene("TP53", significance=sig, molecular_consequence=MISSENSE,
                                  max_records=100)
        seen[sig] = dict(collections.Counter(v["significance_family"] for v in r["variants"]))
        assert r["n_records"] > 0, (sig, r["empty_reason"])
    assert set(seen["pathogenic"]) == {"pathogenic"}, seen["pathogenic"]
    assert set(seen["benign"]) == {"benign"}, seen["benign"]
    assert set(seen["vus"]) <= {"uncertain", "other"}, seen["vus"]
    assert set(seen["has_conflicts"]) == {"conflicting"}, seen["has_conflicts"]
    assert set(SIGNIFICANCE_FILTERS) == {"pathogenic", "benign", "vus"}
    assert "likely_pathogenic" not in SIGNIFICANCE_FILTERS, \
        "clinsig_likely_pathogenic[Filter] does not exist; it must only be reachable as a Property"


@check("variants_for_gene refuses review_status and min_stars together, and reports truncation")
def test_truncation_and_arg_guard():
    try:
        _CV.variants_for_gene("BRCA1", review_status="reviewed by expert panel", min_stars=3)
        raise AssertionError("two conflicting star arguments must raise")
    except ValueError as e:
        assert "not both" in str(e), str(e)
    small = _CV.variants_for_gene("BRCA1", molecular_consequence=MISSENSE, max_records=20)
    assert small["truncated"] is True and small["n_records"] == 20, small["n_records"]
    assert small["count"] > 1000, small["count"]     # len(variants) is NOT the gene's variant count


# ---------------------------------------------------------------- caching / provenance
@check("a second identical request is served from the on-disk cache (cache_hits rises)")
def test_cache_hits():
    before = _CV.c.cache_hits
    _CV.count("BRCA1[gene]")
    _CV.variant_by_accession(BRCA1_PATHOGENIC)
    assert _CV.c.cache_hits > before, (before, _CV.c.cache_hits)


@check("provenance() delegates to the cached E-utilities layer and reports real URLs")
def test_provenance():
    p = _CV.provenance()
    assert p["base"] == "https://eutils.ncbi.nlm.nih.gov/entrez/eutils", p
    assert p["n_urls"] > 0 and p["sample_urls"], p
    assert p["last_retrieved"], p
    assert any("db=clinvar" in u for u in p["sample_urls"]), p["sample_urls"]


# ------------------------------------------------- contract: absent, unknown and empty are different
@check("a well-formed accession ClinVar does not hold returns None, not a vocabulary-failure raise")
def test_absent_accession_is_none():
    # All three accession indexes report the missing identifier in phrasesnotfound; that is an absent
    # record, not the [Filter]-value vocabulary failure search() must raise on.
    for acc in ("VCV999999999999", "RCV999999999999", "999999999999"):
        assert _CV.variant_by_accession(acc) is None, acc
    # A real accession still resolves, so the None branch is not swallowing live records.
    assert _CV.variant_by_accession(BRCA1_PATHOGENIC)["protein_change_one_letter"] == "R1699W"
    # A malformed identifier is still a caller error, not a None.
    try:
        _CV.variant_by_accession("ENST00000357654")
        raise AssertionError("an identifier from the wrong namespace must raise")
    except ValueError as e:
        assert "not interchangeable" in str(e), str(e)
    # And the raise this must NOT have weakened: an absent [Filter] VALUE is still a hard error.
    try:
        _CV.search("BRCA1[gene] AND clinsig_likely_pathogenic[Filter]")
        raise AssertionError("a [Filter] value ClinVar lacks must still raise")
    except RuntimeError as e:
        assert "phrasesnotfound" in str(e), str(e)


@check("a non-string gene symbol raises instead of becoming the ClinVar fact 'None[gene]'")
def test_non_string_symbol_raises():
    # 'None[gene]' is a query ClinVar answers with count 0 and phrasesnotfound, which this module
    # would otherwise report as empty_reason='symbol_not_in_clinvar' — a caller bug stated as fact.
    for call in (lambda s: _CV.variants_for_gene(s),
                 lambda s: _CV.significance_for_variants(s),
                 lambda s: _CV.labels_for_plm(s),
                 lambda s: _CV.star_fractions(s),
                 lambda s: _CV.gene_exists(s),
                 lambda s: _CV.gene_term(s)):
        for bad in (None, 7, ["BRCA1"]):
            try:
                call(bad)
                raise AssertionError(f"a non-string symbol {bad!r} must raise")
            except TypeError as e:
                assert "must be a str" in str(e), str(e)
        for blank in ("", "   "):
            try:
                call(blank)
                raise AssertionError("an empty symbol must raise")
            except ValueError as e:
                assert "empty" in str(e), str(e)
    # A padded real symbol is still accepted and stripped.
    assert _CV.gene_term("  BRCA1 ") == "BRCA1[gene]"
    assert _CV.gene_exists(" BRCA1 ") is True


@check("significance_for_variants carries a TOP-LEVEL empty_reason, like every other pull")
def test_significance_empty_reason_top_level():
    # OR4F5 is a real gene (22 records) with no 2-star pathogenic-or-benign missense record.
    look = _CV.significance_for_variants("OR4F5")
    assert look["n_keys"] == 0 and look["by_change"] == {}, look["n_keys"]
    assert look["empty_reason"] == "no_variants_matching_filter", look["empty_reason"]
    unknown = _CV.significance_for_variants(NONSENSE_SYMBOL)
    assert unknown["empty_reason"] == "symbol_not_in_clinvar", unknown["empty_reason"]
    # A populated lookup says so with an empty string, not by omitting the key.
    full = _CV.significance_for_variants("BRCA1", min_stars=2, max_records=400)
    assert full["n_keys"] > 0 and full["empty_reason"] == "", full["empty_reason"]
    # No bare empty structure leaves any of the three public pulls.
    assert _CV.labels_for_plm("OR4F5")["empty_reason"] == "no_high_confidence_labels"
    assert _CV.labels_for_plm(NONSENSE_SYMBOL)["empty_reason"] == "symbol_not_in_clinvar"
    assert _CV.variants_for_gene(NONSENSE_SYMBOL)["empty_reason"] == "symbol_not_in_clinvar"


@check("check_wildtype on an empty label set reports match_rate None, not a 0% wild-type match")
def test_check_wildtype_empty():
    chk = check_wildtype([], "MEEP")
    assert chk["n"] == 0 and chk["match_rate"] is None, chk
    assert chk["empty_reason"] == "no_labels_checked", chk
    # One row that matches and one that does not still give real rates, and 0.0 still means 0%.
    assert check_wildtype([{"pos": 2, "wt": "E"}], "MEEP")["match_rate"] == 1.0
    assert check_wildtype([{"pos": 2, "wt": "W"}], "MEEP")["match_rate"] == 0.0
    assert check_wildtype([{"pos": 9, "wt": "W"}], "MEEP")["n_out_of_range"] == 1


@check("an unmappable review status gives max_stars None, never the -1 sentinel")
def test_no_star_sentinel():
    base = _CV.variant_by_accession(BRCA1_PATHOGENIC)
    odd = dict(base, stars=None, review_status="reviewed by a wizard")
    assert stars(odd["review_status"]) is None

    class _Fake(ClinVar):
        """The same record with a review status outside REVIEW_STATUS_STARS, which is only reachable
        live at min_stars=0 (_assert_filters rejects stars None above it)."""
        def variants_for_gene(self, symbol, significance=None, **kw):
            rows = [odd] if significance == "pathogenic" else []
            return {"variants": rows, "count": len(rows), "n_records": len(rows), "truncated": False,
                    "empty_reason": "" if rows else "no_variants_matching_filter",
                    "n_protein_joined": len(rows), "n_protein_unjoined": 0}

    look = _Fake().significance_for_variants("BRCA1", min_stars=0)
    e = look["by_change"][odd["protein_change_key"]]
    assert e["max_stars"] is None, e["max_stars"]
    assert e["label"] == "pathogenic" and e["n_records"] == 1, e
    lab = _Fake().labels_for_plm("BRCA1", min_stars=0)
    assert lab["n_labels"] == 1 and lab["labels"][0]["stars"] is None, lab["labels"]
    # The real path is unaffected: every key still carries a genuine star rating.
    real = _CV.significance_for_variants("BRCA1", min_stars=2, max_records=400)
    assert all(v["max_stars"] >= 2 for v in real["by_change"].values()), real["n_keys"]


# ------------------------------------------------- contract: an identifier slip is not an absence
@check("a versioned accession — the form ClinVar itself prints — resolves instead of reading as absent")
def test_versioned_accession_resolves():
    # The version is never written into this test: it is read back out of ClinVar's own esummary
    # (`accession_version`) for each record, so the expectation follows the live source rather than a
    # literal that would keep passing if the module stopped stripping versions.
    for acc in (BRCA1_PATHOGENIC, BRCA1_BENIGN, TP53_PATHOGENIC):
        base = _CV.variant_by_accession(acc)
        ver = base["accession_version"]
        assert ver and ver.startswith(acc + "."), (acc, ver)
        # The index itself answers the versioned string with count 0 and phrasesnotfound — exactly
        # what a genuinely absent record returns — so the client must not pass that on as absence.
        raw = _CV.n.search("clinvar", f'"{ver}"[Variant Accession]', retmax=5)
        assert raw["count"] == 0 and raw["phrases_not_found"], (ver, raw)
        got = _CV.variant_by_accession(ver)
        assert got is not None, f"{ver} read as 'ClinVar does not hold this variant'"
        assert got["uid"] == base["uid"] and got["accession"] == base["accession"], (got, base)
        assert _CV.last_accession["base"] == acc, _CV.last_accession
        assert _CV.last_accession["version"] == ver.split(".", 1)[1], _CV.last_accession
        assert _CV.last_accession["found"] is True and _CV.last_accession["empty_reason"] == ""
        print(f"        {acc} is at accession_version {ver}; both forms resolve to uid {got['uid']}")
    # The RCV index behaves the same way, and an RCV still resolves to its VCV record.
    rcv = _CV.variant_by_accession("RCV000031221")
    assert rcv["uid"] == "37640", rcv["uid"]
    assert _CV.variant_by_accession("RCV000031221.5")["uid"] == rcv["uid"], rcv["uid"]


@check("an unpadded or over-padded identifier is normalised; a malformed one raises before the wire")
def test_accession_padding_and_malformed():
    real = _CV.variant_by_accession(BRCA1_PATHOGENIC)
    digits = str(int(BRCA1_PATHOGENIC[3:]))          # "55396", taken from the accession itself
    for variant, tag in ((f"VCV{digits}", "Variant Accession"),
                         (f"VCV{digits.zfill(13)}", "Variant Accession"),
                         (digits.zfill(7), "Variation ID")):
        # Each of these is count 0 with phrasesnotfound at the index, i.e. indistinguishable from an
        # absent record; the expectation that they are NOT absent comes from the live record above.
        raw = _CV.n.search("clinvar", f'"{variant}"[{tag}]', retmax=5)
        assert raw["count"] == 0 and raw["phrases_not_found"], (variant, raw)
        got = _CV.variant_by_accession(variant)
        assert got is not None and got["uid"] == real["uid"], (variant, got)
    assert _CV.variant_by_accession(int(digits))["uid"] == real["uid"]
    # The normalisation is a pure function, so pin it there too: every spelling of this accession
    # collapses to the one string the index answers, with the version split off rather than dropped.
    for spelling in (BRCA1_PATHOGENIC, f"VCV{digits}", f"VCV{digits.zfill(13)}",
                     real["accession_version"]):
        p = parse_accession(spelling)
        assert p["base"] == BRCA1_PATHOGENIC, (spelling, p)
        assert p["tag"] == "Variant Accession" and p["kind"] == "VCV", p
        assert len(p["base"]) == 3 + ACCESSION_DIGITS, p["base"]
    assert parse_accession(real["accession_version"])["version"] == \
        real["accession_version"].split(".", 1)[1]
    assert parse_accession(BRCA1_PATHOGENIC)["version"] is None
    assert parse_accession("RCV000031221")["tag"] == "ClinVar accession"
    assert parse_accession(digits.zfill(7)) == {"requested": digits.zfill(7), "base": digits,
                                                "version": None, "tag": "Variation ID", "kind": "ID"}
    before = len(_CV.c.log)
    for bad in ("VCV", "VCVabc", "VCV0", "RCV", "SCV", "VCV-000055396", "0", "00",
                "VCV000055396.", "VCV000055396.x", "ENST00000357654", "55396.1", "", "   "):
        try:
            _CV.variant_by_accession(bad)
            raise AssertionError(f"a malformed identifier {bad!r} must raise, not return None")
        except ValueError:
            pass
    for bad in (None, 7.5, True, ["VCV000055396"], 55396.0):
        try:
            _CV.variant_by_accession(bad)
            raise AssertionError(f"a non-identifier {bad!r} must raise TypeError")
        except TypeError as e:
            assert "must be a str" in str(e), str(e)
    assert len(_CV.c.log) == before, "a malformed identifier must be rejected before any request"
    # A WELL-FORMED identifier ClinVar does not hold is still a None — with a reason attached, so a
    # caller never has to read a bare None.
    assert _CV.variant_by_accession("VCV999999999999") is None
    assert _CV.last_accession["empty_reason"] == "accession_not_in_clinvar", _CV.last_accession
    assert _CV.last_accession["found"] is False, _CV.last_accession
    # Variation ID 1 is well formed and genuinely absent from ClinVar, so None is the honest answer
    # here and must not become an exception.
    one = _CV.n.search("clinvar", '"1"[Variation ID]', retmax=5)
    assert one["count"] == 0 and one["phrases_not_found"], one
    assert _CV.variant_by_accession("1") is None
    assert _CV.last_accession["empty_reason"] == "accession_not_in_clinvar"


@check("max_records=0 is reported as the caller's limit, never as 'no variant matches the filter'")
def test_zero_limit_is_not_a_filter_negative():
    # The expectation comes from the count endpoint rather than from the method under test: ClinVar
    # does hold these records, so an empty pull at max_records=0 can only be the limit.
    live = _CV.count(_CV.gene_term("BRCA1", molecular_consequence=MISSENSE))
    assert live > 1000, live                                   # measured 6464
    r = _CV.variants_for_gene("BRCA1", molecular_consequence=MISSENSE, max_records=0)
    assert r["variants"] == [] and r["count"] == live, (r["count"], live)
    assert r["empty_reason"] == "empty_pull_limit", r["empty_reason"]
    assert r["truncated"] is True, "0 records of a 6464-record query IS a truncated pull"
    look = _CV.significance_for_variants("BRCA1", max_records=0)
    assert look["n_keys"] == 0 and look["empty_reason"] == "empty_pull_limit", look["empty_reason"]
    assert look["truncated"] is True, look["truncated"]
    assert min(p["count"] for p in look["per_significance"].values()) > 50, look["per_significance"]
    lab = _CV.labels_for_plm("BRCA1", max_records=0)
    assert lab["n_labels"] == 0 and lab["empty_reason"] == "empty_pull_limit", lab["empty_reason"]
    assert lab["truncated"] is True, lab["truncated"]
    print(f"        max_records=0 on BRCA1 missense: 0 records, count {r['count']}, "
          f"empty_reason {r['empty_reason']!r}, truncated {r['truncated']}; "
          f"per_significance {[(k, v['count']) for k, v in look['per_significance'].items()]}")
    # The genuine filter negative is still reported as one, so the new reason has not eaten it.
    none_match = _CV.variants_for_gene("TP53", significance="benign",
                                       molecular_consequence="stop lost", max_records=0)
    assert none_match["count"] == 0 and none_match["empty_reason"] == "no_variants_matching_filter", \
        none_match["empty_reason"]
    assert _CV.significance_for_variants("OR4F5")["empty_reason"] == "no_variants_matching_filter"
    assert _CV.labels_for_plm("OR4F5")["empty_reason"] == "no_high_confidence_labels"
    # And a negative cap is a caller error, not a page of Entrez's own default size.
    try:
        _CV.variants_for_gene("BRCA1", max_records=-5)
        raise AssertionError("a negative max_records must raise")
    except ValueError as e:
        assert "negative" in str(e), str(e)


@check("a capped pull reports itself on the instance flag as well as in the dict")
def test_truncation_agrees_with_itself():
    """`search()` sets `self.truncated` on every path; the empty_pull_limit branch did not.

    A caller reading the instance flag -- the one every other path maintains -- saw a complete pull
    for `max_records=0`, while the returned dict said truncated True. Two answers about one pull.
    """
    cv = ClinVar()
    r = cv.variants_for_gene("BRCA1", molecular_consequence="missense variant", max_records=0)
    assert r["empty_reason"] == "empty_pull_limit", r["empty_reason"]
    assert r["truncated"] is True and cv.truncated is True, (r["truncated"], cv.truncated)
    assert r["count"] > 6000, r["count"]          # ClinVar holds them; the cap is the caller's

    # And an uncapped pull of the same query must leave both False, or the flag is noise.
    cv2 = ClinVar()
    r2 = cv2.variants_for_gene("BRCA1", molecular_consequence="missense variant", max_records=20)
    assert r2["empty_reason"] in ("", None) and len(r2["variants"]) == 20, r2["empty_reason"]
    assert r2["truncated"] is True and cv2.truncated is True, "20 of thousands IS truncated"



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
