#!/usr/bin/env python3
"""Tests for lib/bio/trials.py — ClinicalTrials.gov, the source behind every trial-geography claim here.

Deterministic off data/cache (re-run with HTTP_PROXY pointed at a dead port and it still passes).
The measurements below are from 2026-10-17 against a registry of 607,349 studies.

Run: .venv/bin/python tests/test_trials.py
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.trials import Trials, LATAM_COUNTRIES  # noqa: E402

PASS, FAIL = [], []

# query.locn is a free-text search over location fields, so a country name that is also a city name
# inflates its count. Measured; the structured AREA[LocationCountry] figure is the second number.
HOMONYMS = {"Jamaica": (661, 81), "Panama": (728, 400), "Peru": (1938, 1385), "Mexico": (7945, 5842),
            "El Salvador": (173, 79)}
EXACT = {"Belize": 22, "Nicaragua": 23, "Costa Rica": 264, "Haiti": 78, "Venezuela": 202}


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def test_a_country_name_is_also_a_city_name():
    t = Trials()
    for c, (free, struct) in HOMONYMS.items():
        got_free = t.count(query_locn=c)
        got_struct = t.count(filter_advanced=t.country_filter(c))
        check(f"{c}: free text {free} vs structured {struct}",
              (got_free, got_struct) == (free, struct), f"got {got_free}/{got_struct}")
    check("Jamaica is inflated more than eightfold by Jamaica, Queens and Jamaica Plain",
          HOMONYMS["Jamaica"][0] / HOMONYMS["Jamaica"][1] > 8)

    # Most countries are unambiguous, which is what makes the uneven ones dangerous: the bias reorders
    # the table instead of shifting it.
    for c, n in EXACT.items():
        got_free = t.count(query_locn=c)
        got_struct = t.count(filter_advanced=t.country_filter(c))
        check(f"{c} is unambiguous at {n}", got_free == got_struct == n, f"{got_free}/{got_struct}")


def test_by_country_uses_the_structured_field():
    t = Trials()
    small = ["Jamaica", "Panama", "Belize"]
    struct = t.by_country(small)
    free = t.by_country(small, free_text=True)
    check("by_country filters on the country field by default",
          struct == {"Jamaica": 81, "Panama": 400, "Belize": 22}, str(struct))
    check("and free_text=True reproduces what it used to return, for a brief that published those",
          free == {"Jamaica": 661, "Panama": 728, "Belize": 22}, str(free))
    check("the two differ exactly where the country name is ambiguous",
          [c for c in small if struct[c] != free[c]] == ["Jamaica", "Panama"],
          str([c for c in small if struct[c] != free[c]]))

    check("country_filter composes with a filter the caller already has",
          t.country_filter("Brazil", "AREA[StudyType]INTERVENTIONAL")
          == "AREA[LocationCountry]Brazil AND AREA[StudyType]INTERVENTIONAL",
          t.country_filter("Brazil", "AREA[StudyType]INTERVENTIONAL"))
    composed = t.by_country(["Brazil"], filter_advanced="AREA[StudyType]INTERVENTIONAL")
    check("and a composed query is narrower than the country alone",
          0 < composed["Brazil"] < t.count(filter_advanced=t.country_filter("Brazil")),
          f'{composed["Brazil"]} vs {t.count(filter_advanced=t.country_filter("Brazil"))}')


def test_conditioning_shrinks_the_problem():
    """For Chagas over 2008-2025 the six endemic countries agree exactly, which is why the accepted
    brief chagas-trial-drought is unaffected by the free-text bias and needed no correction."""
    t = Trials()
    fw = "AREA[StudyType]INTERVENTIONAL AND AREA[StartDate]RANGE[2008-01-01,2025-12-31]"
    want = {"Argentina": 15, "Bolivia": 7, "Brazil": 22, "Colombia": 8, "Mexico": 1, "Paraguay": 0}
    for c, n in want.items():
        free = t.count(query_cond="Chagas Disease", query_locn=c, filter_advanced=fw)
        struct = t.count(query_cond="Chagas Disease", filter_advanced=t.country_filter(c, fw))
        check(f"Chagas in {c}: {n} either way", free == struct == n, f"{free}/{struct}")


def test_a_misspelled_parameter_is_refused():
    """The opposite of the rule elsewhere in this repository, and worth asserting so it stays true.

    An error response is not cached -- it raises -- so this check cannot be served from data/cache and
    has to hold offline too. What it asserts is therefore the thing that matters either way: the call
    does not come back with a NUMBER. A silently ignored parameter would return the unfiltered 607,349,
    and that is the failure being guarded against; the HTTP status is asserted only when the message
    carries one, which is when the service actually answered.
    """
    t = Trials()
    for bad in ("query_locnx", "query_cnd"):
        try:
            n = t.count(**{bad: "Brazil"})
            check(f"{bad} does not come back as an unfiltered count", False, f"returned {n}")
        except RuntimeError as e:
            msg = str(e)
            answered = "-> HTTP" in msg        # the service replied; otherwise it was unreachable
            check(f"{bad} does not come back as an unfiltered count",
                  answered or "request failed after" in msg, msg[:70])
            if answered:
                check(f"{bad} is refused with HTTP 400, naming the parameter", "400" in msg, msg[:70])


def test_param_names():
    check("python-friendly keys map to the API's dotted names",
          Trials._norm({"query_cond": "x", "filter_overallStatus": "y", "pageSize": 1})
          == {"query.cond": "x", "filter.overallStatus": "y", "pageSize": 1},
          str(Trials._norm({"query_cond": "x", "filter_overallStatus": "y", "pageSize": 1})))
    check("only the first underscore is replaced, so filter_advanced survives intact",
          Trials._norm({"filter_advanced": "AREA[StudyType]INTERVENTIONAL"})
          == {"filter.advanced": "AREA[StudyType]INTERVENTIONAL"})
    check("the LATAM panel covers 26 countries and territories", len(LATAM_COUNTRIES) == 26,
          str(len(LATAM_COUNTRIES)))


def test_a_count_that_could_not_be_read_is_not_zero():
    """`(body or {}).get("totalCount", 0)` meant "no trials are registered for this"."""
    tr = Trials()
    check("a real count is returned", tr.count(query_cond="Chagas Disease") > 0)
    check("and a condition that matches nothing still returns 0",
          tr.count(query_cond="zzzqqq no such condition") == 0)
    for name, get in (("no body", lambda *a, **k: None),
                      ("no totalCount", lambda *a, **k: {"studies": []}),
                      ("a null totalCount", lambda *a, **k: {"totalCount": None}),
                      ("a string totalCount", lambda *a, **k: {"totalCount": "7"})):
        probe = Trials()
        probe.c.get = get
        raised = None
        try:
            probe.count(query_cond="Chagas Disease")
        except RuntimeError as ex:
            raised = str(ex)
        check(f"{name} is refused rather than counted as zero",
              bool(raised) and "not a count of zero" in raised, str(raised)[:70])



if __name__ == "__main__":
    for fn in (test_a_country_name_is_also_a_city_name, test_by_country_uses_the_structured_field,
               test_a_count_that_could_not_be_read_is_not_zero,
               test_conditioning_shrinks_the_problem, test_a_misspelled_parameter_is_refused,
               test_param_names):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
