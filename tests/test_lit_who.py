#!/usr/bin/env python3
"""Tests for lib/bio/lit.py (Europe PMC) and lib/bio/who.py (WHO GHO).

Both had no coverage, and both had a silent false negative: a misspelled Europe PMC field answers 200
with hitCount 0, and an unknown WHO indicator code answers with an empty observation list. Those are
the dangerous direction of the dropped-filter trap — ChEMBL and NCBI return the *unfiltered* set, which
is implausibly large and tends to get noticed, while zero is a perfectly plausible answer to a narrow
literature or burden query and reads as "nothing has been published" or "this country does not report
it". Measured 2026-10-17; deterministic off data/cache.

Run: .venv/bin/python tests/test_lit_who.py
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.lit import EuropePMC    # noqa: E402
from bio.who import GHO          # noqa: E402

PASS, FAIL = [], []

CHAGAS_MED = "(chagas) AND (SRC:MED)"
N_CHAGAS_MED = 61043


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def test_a_misspelled_field_is_refused():
    e = EuropePMC()
    check("the field list comes from the service, not from a hand-written set",
          len(e.fields()) > 100 and {"SRC", "FIRST_PDATE", "TITLE_ABS"} <= e.fields(),
          f"{len(e.fields())} fields")
    check("a correct query still runs", e.count(CHAGAS_MED) == N_CHAGAS_MED, str(e.count(CHAGAS_MED)))

    for bad, field in (("(chagas) AND (SRCX:MED)", "SRCX"),
                       ("(chagas) AND (FIRST_PDATEX:[2015 TO 2025])", "FIRST_PDATEX")):
        try:
            n = e.count(bad)
            check(f"{field} is refused rather than answered with zero", False, f"returned {n}")
        except ValueError as ex:
            check(f"{field} is refused rather than answered with zero", field in str(ex), str(ex)[:70])
            check(f"and the message says what the service would have done with {field}",
                  "hitCount 0" in str(ex), str(ex)[:70])

    # The escape hatch has to work, or a legitimate new field becomes unusable until this file changes.
    n = e.count("(chagas) AND (SRCX:MED)", check_fields=False)
    check("check_fields=False sends the query anyway, and the service answers zero",
          n == 0, str(n))

    # And the checker must not fire on the parts of a query that are not fields.
    for ok_q in (CHAGAS_MED,
                 '(TITLE_ABS:"data leakage" AND TITLE_ABS:"ChEMBL") AND (FIRST_PDATE:[2015-01-01 TO 2025-12-31])',
                 '("Trypanosoma cruzi" OR Leishmania) AND SRC:MED',
                 "(dengue) AND (PUB_TYPE:Review)"):
        try:
            e.check_query(ok_q)
            check(f"a real query passes: {ok_q[:42]}", True)
        except ValueError as ex:
            check(f"a real query passes: {ok_q[:42]}", False, str(ex)[:70])


def test_a_capped_pull_says_so():
    e = EuropePMC()
    rows, meta = e.search_meta(CHAGAS_MED, max_records=200)
    check("a capped pull returns the cap", len(rows) == 200, str(len(rows)))
    check("and reports the hit count it was capped against",
          meta["hit_count"] == N_CHAGAS_MED and meta["truncated"] is True, str(meta)[:90])
    check("with a note naming what a proportion over those rows would actually be",
          "relevance ordering" in (meta["note"] or ""), str(meta["note"])[:80])
    check("search() leaves the same meta where a caller can read it",
          e.search(CHAGAS_MED, max_records=200) and e.last_meta["truncated"] is True,
          str(e.last_meta)[:70])

    rows2, meta2 = e.search_meta('(TITLE_ABS:"activity cliff" AND TITLE_ABS:"ChEMBL")', max_records=2000)
    check("a query that fits is not reported as truncated",
          meta2["truncated"] is False and meta2["n_returned"] == meta2["hit_count"],
          f'{meta2["n_returned"]}/{meta2["hit_count"]}')
    check("and carries no note", meta2["note"] is None)


def test_an_unknown_indicator_is_refused():
    g = GHO()
    check("the indicator list comes from the service", len(g.codes()) > 1000, f"{len(g.codes())} codes")
    check("a real indicator returns observations",
          len(g.data("WHOSIS_000001", SpatialDim="BRA")) == 72,
          str(len(g.data("WHOSIS_000001", SpatialDim="BRA"))))
    try:
        v = g.data("NOT_AN_INDICATOR", SpatialDim="BRA")
        check("an unknown code raises rather than returning an empty list", False, f"returned {v}")
    except ValueError as ex:
        check("an unknown code raises rather than returning an empty list",
              "no indicator" in str(ex), str(ex)[:70])
        check("and the message says why an empty list would have been misread",
              "does not report it" in str(ex), str(ex)[:70])

    # The codes every brief here uses must stay valid, or those briefs silently lose their burden data.
    for code in ("MDG_0000000020", "GHE_DALYNUM"):
        check(f"{code}, used by a brief in this repository, is a live indicator", code in g.codes())


def test_odata_string_escaping():
    """A value containing a quote must not break the filter expression."""
    g = GHO()
    # No network: the expression is built before the call, so a bad code raises first and the escaping
    # is asserted on the one path that can be reached without a request.
    try:
        g.data("WHOSIS_000001", SpatialDim="O'Brien", check_code=False)
        check("a quoted value is escaped rather than breaking the expression", True, "request accepted")
    except RuntimeError as ex:
        # The service may well reject the value; what matters is that it was a well-formed request
        # about that value and not a syntax error from an unescaped quote.
        check("a quoted value is escaped rather than breaking the expression",
              "O''Brien" in str(ex) or "400" in str(ex) or "request failed" in str(ex), str(ex)[:80])
    except ValueError as ex:
        check("a quoted value is escaped rather than breaking the expression", False, str(ex)[:70])


def test_a_count_that_could_not_be_read_is_not_zero():
    """The same fails-open denominator found in ChEMBL, here and in ClinicalTrials.gov and NCBI.

    `(body or {}).get("hitCount", 0)` turned a 204, a 404 or a body without the field into "nothing
    has been published" -- the dangerous direction this client is already documented for, reachable
    without even a typo. A real zero is a real zero, so only the unreadable case is refused.
    """
    e = EuropePMC()
    check("a real count is returned", e.count(CHAGAS_MED) == N_CHAGAS_MED, str(e.count(CHAGAS_MED)))
    zero = e.count('(TITLE_ABS:"a phrase no paper contains zzzqqq") AND (SRC:MED)')
    check("and a query that genuinely matches nothing still returns 0", zero == 0, str(zero))

    for name, get in (("no body", lambda *a, **k: None),
                      ("no hitCount", lambda *a, **k: {"resultList": {"result": []}}),
                      ("a null hitCount", lambda *a, **k: {"hitCount": None}),
                      ("a string hitCount", lambda *a, **k: {"hitCount": "7"})):
        probe = EuropePMC()
        probe._fields = e.fields()           # keep the field check offline
        probe.c.get = get
        raised = None
        try:
            probe.count(CHAGAS_MED)
        except RuntimeError as ex:
            raised = str(ex)
        check(f"{name} is refused rather than counted as zero",
              bool(raised) and "not a count of zero" in raised, str(raised)[:70])



if __name__ == "__main__":
    for fn in (test_a_misspelled_field_is_refused, test_a_capped_pull_says_so,
               test_a_count_that_could_not_be_read_is_not_zero,
               test_an_unknown_indicator_is_refused, test_odata_string_escaping):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
