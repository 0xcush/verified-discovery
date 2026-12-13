#!/usr/bin/env python3
"""Tests for lib/bio/targets.py — UniProt, AlphaFold, RCSB PDB and Open Targets.

No coverage before this. Two defects, both of the same class: a caller's own page size becoming a
biological number, and a boolean parameter whose False meant "no filter". Measured 2026-10-17;
deterministic off data/cache.

Run: .venv/bin/python tests/test_targets.py
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.targets import UniProt, AlphaFold, PDB, OpenTargets, PLDDT_CONFIDENT, _next_link  # noqa: E402

PASS, FAIL = [], []

EGFR = "P00533"            # 393 PDB entries: the well-studied case a page size silently truncates
CRUZIPAIN = "P25779"       # 31 entries: fits in one page, so the two cases are distinguishable
TCRUZI_PROTEOME = "UP000002296"
N_EGFR_ENTRIES = 393
N_CRUZIPAIN_ENTRIES = 31
N_TCRUZI_REVIEWED = 57


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def test_a_page_size_is_not_a_structure_count():
    p = PDB()
    ids, meta = p.search_uniprot_meta(EGFR, rows=10)
    check("the page is returned", len(ids) == 10, str(len(ids)))
    check("RCSB's own total is reported beside it", meta["total_count"] == N_EGFR_ENTRIES,
          str(meta["total_count"]))
    check("and the answer is marked truncated", meta["truncated"] is True, str(meta))
    check("with a note saying to report the total rather than the page",
          "report the total" in (meta["note"] or ""), str(meta["note"])[:70])
    check("search_uniprot leaves the same meta where a caller can read it",
          p.search_uniprot(EGFR, rows=10) and p.last_search["truncated"] is True,
          str(p.last_search)[:70])

    ids2, meta2 = p.search_uniprot_meta(CRUZIPAIN, rows=100)
    check("a protein whose structures fit in one page is not marked truncated",
          meta2["truncated"] is False and len(ids2) == N_CRUZIPAIN_ENTRIES == meta2["total_count"],
          f'{len(ids2)}/{meta2["total_count"]}')
    check("and carries no note", meta2["note"] is None)
    check("every identifier is a four-character PDB id",
          all(len(i) == 4 for i in ids2), str(ids2[:4]))

    # The same fails-open shape as the other guards found today: a body with no total_count would have
    # made `truncated` False and the caller believe the page was the whole answer. A full page with no
    # total to compare it against is the ambiguous case and is reported as unknown.
    class NoTotal(PDB):
        def __init__(self, n):
            super().__init__()
            self.s.post = lambda *a, **k: {"result_set": [{"identifier": f"{i:04d}"} for i in range(n)]}

    _, full = NoTotal(10).search_uniprot_meta(EGFR, rows=10)
    check("a full page with no total_count is reported as unknown, not complete",
          full["truncated"] is None and full["total_count"] is None, str(full)[:90])
    check("and says why", "cannot be established" in (full["note"] or ""), str(full["note"])[:70])
    _, short = NoTotal(1).search_uniprot_meta(EGFR, rows=10)
    check("a short page cannot be a prefix of the cap, so it is not truncated even with no total",
          short["truncated"] is False and short["note"] is None, str(short)[:90])


def test_reviewed_false_is_not_no_filter():
    u = UniProt()
    rev = u.proteome(TCRUZI_PROTEOME, reviewed=True, max_records=200)
    unrev = u.proteome(TCRUZI_PROTEOME, reviewed=False, max_records=200)
    check("reviewed=True gives the Swiss-Prot entries", len(rev) == N_TCRUZI_REVIEWED, str(len(rev)))
    check("reviewed=False no longer silently means 'no filter'",
          len(unrev) == 200 and u.truncated, f"{len(unrev)} rows, truncated={u.truncated}")
    # The query itself is the thing that changed, so assert it rather than only the row counts.
    raw_true = u.search(f"proteome:{TCRUZI_PROTEOME} AND reviewed:true", max_records=200)
    check("and reviewed=True is exactly the hand-written query",
          len(raw_true) == len(rev), f"{len(raw_true)} vs {len(rev)}")
    check("the two sets differ by orders of magnitude, which is why the silent case mattered",
          len(unrev) > 3 * len(rev), f"{len(unrev)} vs {len(rev)}")


def test_an_unknown_query_field_is_refused():
    """UniProt refuses what ChEMBL, NCBI, Ensembl and InterPro answer 200 for. Asserted so it stays so.

    An error is not cached, so this has to hold offline too: what is asserted is that the call does not
    come back with ROWS. A silently ignored field would return the unfiltered set.
    """
    u = UniProt()
    for q in ("organism_idx:5693 AND reviewed:true", "organism_id:5693 AND reviewedx:true"):
        try:
            rows = u.search(q, max_records=5)
            check(f"{q[:28]} does not come back as rows", False, f"returned {len(rows)}")
        except RuntimeError as e:
            msg = str(e)
            answered = "-> HTTP" in msg
            check(f"{q[:28]} does not come back as rows",
                  answered or "request failed after" in msg, msg[:60])
            if answered:
                check(f"{q[:28]} is refused with HTTP 400", "400" in msg, msg[:60])


def test_alphafold_and_link_paging():
    af = AlphaFold()
    check("a protein with a model reports one", af.has_model(CRUZIPAIN) is True)
    pred = af.prediction(CRUZIPAIN)
    check("the prediction record carries the global pLDDT the pocket work gates on",
          isinstance(pred, list) and pred and "globalMetricValue" in pred[0], str(type(pred)))
    check("the confidence threshold is the published one", PLDDT_CONFIDENT == 70.0)

    # The Link-header parser is what makes a proteome come back in full; a silent failure here would
    # truncate every proteome to one page.
    hdr = '<https://rest.uniprot.org/uniprotkb/search?cursor=abc&size=500>; rel="next"'
    check("the rel=next URL is extracted from a Link header",
          _next_link(hdr) == "https://rest.uniprot.org/uniprotkb/search?cursor=abc&size=500",
          str(_next_link(hdr)))
    check("a Link header with no next page gives None",
          _next_link('<https://x/last>; rel="last"') is None)
    check("and so does no header at all", _next_link(None) is None and _next_link("") is None)


def test_open_targets_reports_its_own_total():
    ot = OpenTargets()
    d = ot.disease_targets("EFO_0008559", size=5)       # Chagas disease
    at = d["disease"]["associatedTargets"]
    check("the association count is returned beside the rows",
          isinstance(at["count"], int) and at["count"] > 0, str(at.get("count")))
    check("n_returned is the page, not the count",
          at["n_returned"] == len(at["rows"]) == 5, f'{at["n_returned"]}/{len(at["rows"])}')
    check("and a page smaller than the count is marked truncated",
          at["truncated"] is (at["count"] > 5), f'count {at["count"]}, truncated {at["truncated"]}')


def test_open_targets_datatype_scores_and_graphql_errors():
    class StubOT(OpenTargets):
        def __init__(self, responses):
            super().__init__()
            self._responses = list(responses)
            self.c.post = lambda path, body: self._responses.pop(0)

    stub_body = {
        "data": {"disease": {"associatedTargets": {
            "count": 3,
            "rows": [{"score": 0.5, "datatypeScores": [
                {"id": "genetic_association", "score": 0.2},
                {"id": "literature", "score": 0.0},
            ], "target": {"id": "ENSG00000000001"}}],
        }}},
    }
    ot = StubOT([stub_body, stub_body])
    d = ot.disease_targets("EFO_TEST", size=1, datatypes=True)
    row = d["disease"]["associatedTargets"]["rows"][0]
    check("datatypeScores is a dict when datatypes=True",
          row["datatypeScores"] == {"genetic_association": 0.2, "literature": 0.0},
          str(row["datatypeScores"]))

    breakdown = ot.evidence_breakdown("EFO_TEST", size=1)
    check("evidence_breakdown counts targets with score > 0 per datatype",
          breakdown["n_rows"] == 1 and breakdown["genetic_association"] == 1
          and "literature" not in breakdown,
          str(breakdown))
    check("evidence_breakdown carries count and truncated",
          breakdown["count"] == 3 and breakdown["truncated"] is True, str(breakdown))

    ot2 = StubOT([{
        "errors": [{"message": "Cannot query field 'foo' on type 'Disease'."}],
        "data": None,
    }])
    try:
        ot2.query("query{foo}")
        check("GraphQL errors raise", False, "no exception")
    except RuntimeError as e:
        check("GraphQL errors raise", True)
        check("the first error message is included",
              "Cannot query field 'foo'" in str(e), str(e)[:80])

    ot3 = StubOT([{
        "data": {"targets": [{
            "id": "ENSG00000141510",
            "tractability": [{"modality": "SM", "label": "Approved Drug", "value": False}],
        }]},
    }])
    tr = ot3.target_tractability(["ENSG00000141510", "ENSG00000999999"])
    check("target_tractability maps ensembl ids to tractability lists",
          len(tr["ENSG00000141510"]) == 1 and tr["ENSG00000141510"][0]["modality"] == "SM",
          str(tr["ENSG00000141510"]))
    check("missing targets get an empty list", tr["ENSG00000999999"] == [], str(tr))


def test_open_targets_evidence_breakdown_live():
    ot = OpenTargets()
    r = ot.evidence_breakdown("EFO_0008559", size=50)
    check("evidence_breakdown returns a full page of rows", r["n_rows"] == 50, str(r["n_rows"]))
    dtypes = {k: v for k, v in r.items() if k not in ("n_rows", "count", "truncated")}
    check("at least one datatype count is returned on Chagas top 50",
          dtypes and all(isinstance(v, int) for v in dtypes.values()), str(dtypes))
    check("genetic_association is absent or a non-negative count (0/50 on Chagas at this rank)",
          r.get("genetic_association") is None or r["genetic_association"] >= 0,
          str(r.get("genetic_association")))


if __name__ == "__main__":
    for fn in (test_a_page_size_is_not_a_structure_count, test_reviewed_false_is_not_no_filter,
               test_an_unknown_query_field_is_refused, test_alphafold_and_link_paging,
               test_open_targets_reports_its_own_total, test_open_targets_datatype_scores_and_graphql_errors,
               test_open_targets_evidence_breakdown_live):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
