#!/usr/bin/env python3
"""Tests for lib/latam/openalex.py — DOI verification, which is what stands between a brief and a
fabricated citation.

`verify.check_citations` is a major gate built entirely on `verify_citations`, and this module had no
coverage. Two properties asserted below were broken: a claimed title with no comparable words made the
title check unrunnable and an unrunnable check was counted as a passed one, so a real DOI (trivial to
find) carried whatever title was written beside it; and a 404 was not cached, so every unresolved DOI
was re-queried live on every re-run against a daily budget shared by one IP address.

Run: .venv/bin/python tests/test_openalex.py   (no network: every case scripts its responses)
"""
import json
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from latam import openalex as OA                             # noqa: E402

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


class Resp:
    def __init__(self, status, body=None):
        self.status_code, self._body = status, body

    def json(self):
        return self._body


def work(title, year=2024):
    return {"id": "W1", "doi": "https://doi.org/10.1/x", "title": title, "publication_year": year,
            "authorships": [{"author": {"display_name": "A Name"}}], "cited_by_count": 3,
            "primary_location": {"source": {"display_name": "A Journal"}}}


def scripted(tmp, responses):
    """Point the module's cache at a temporary directory and script `requests.get`."""
    OA._cache = Path(tmp)
    OA._cache.mkdir(parents=True, exist_ok=True)
    seen = []

    def fake_get(url, headers=None, timeout=None):
        seen.append(url)
        if not responses:
            raise AssertionError(f"an unscripted live call was made: {url}")
        return responses.pop(0)

    OA.requests = type("R", (), {"get": staticmethod(fake_get), "RequestException": Exception})
    OA.time = type("T", (), {"sleep": staticmethod(lambda s: None)})
    return seen


def test_norm_doi():
    for raw, want in (("https://doi.org/10.1000/ABC", "10.1000/abc"),
                      ("http://dx.doi.org/10.1/X", "10.1/x"),
                      ("doi: 10.1/x", "10.1/x"),
                      ("  10.1/X  ", "10.1/x"),
                      ("", None), (None, None)):
        check(f"norm_doi({raw!r})", OA.norm_doi(raw) == want, str(OA.norm_doi(raw)))


def test_title_check_must_be_runnable():
    """A check that cannot run is not a check that passed."""
    real_req, real_time = OA.requests, OA.time
    try:
        with tempfile.TemporaryDirectory() as tmp:
            scripted(tmp, [Resp(200, work("Genomic surveillance of Trypanosoma cruzi in Latin America"))])
            r = OA.verify_citations([{"doi": "10.1/x",
                                      "title": "Genomic surveillance of Trypanosoma cruzi in Latin America"}])
            check("a matching title verifies", r["n_verified"] == 1 and not r["unverified"], str(r)[:90])

        with tempfile.TemporaryDirectory() as tmp:
            scripted(tmp, [Resp(200, work("Genomic surveillance of Trypanosoma cruzi in Latin America"))])
            r = OA.verify_citations([{"doi": "10.1/x", "title": "A B C"}])
            check("a claimed title with no comparable words is NOT verified",
                  r["n_verified"] == 0 and len(r["unverified"]) == 1, str(r)[:90])
            check("and the reason says the check could not run, not that the DOI is wrong",
                  "comparable words" in r["unverified"][0]["reason"], r["unverified"][0]["reason"][:70])

        with tempfile.TemporaryDirectory() as tmp:
            scripted(tmp, [Resp(200, work("Genomic surveillance of Trypanosoma cruzi in Latin America"))])
            r = OA.verify_citations([{"doi": "10.1/x", "title": ""}])
            check("an empty claimed title is not verified either", r["n_verified"] == 0, str(r)[:80])

        with tempfile.TemporaryDirectory() as tmp:
            scripted(tmp, [Resp(200, work("Protein language models for variant effect prediction"))])
            r = OA.verify_citations([{"doi": "10.1/x",
                                      "title": "Dengue serotype distribution in Brazilian states"}])
            check("a title that does not overlap the registered one fails",
                  r["n_verified"] == 0 and "title mismatch" in r["unverified"][0]["reason"],
                  str(r["unverified"])[:90])

        # The threshold is a loose overlap on purpose: subtitles, casing and punctuation differ between
        # what a worker writes and what OpenAlex registers.
        with tempfile.TemporaryDirectory() as tmp:
            scripted(tmp, [Resp(200, work("Genomic surveillance of Trypanosoma cruzi in Latin America: "
                                          "a systematic review and meta-analysis"))])
            r = OA.verify_citations([{"doi": "10.1/x",
                                      "title": "Genomic surveillance of Trypanosoma cruzi in Latin America"}])
            check("a registered title with an extra subtitle still verifies", r["n_verified"] == 1, str(r)[:80])
    finally:
        OA.requests, OA.time = real_req, real_time


def test_outage_is_not_evidence():
    """"We could not check" and "the DOI does not exist" must never collapse into one answer."""
    real_req, real_time = OA.requests, OA.time
    try:
        with tempfile.TemporaryDirectory() as tmp:
            # Four 429s exhausts the retry loop and raises OpenAlexUnavailable.
            scripted(tmp, [Resp(429), Resp(429), Resp(429), Resp(429)])
            r = OA.verify_citations([{"doi": "10.1/x", "title": "Some real paper about dengue"}])
            check("an exhausted request budget puts the citation in `unchecked`",
                  r["n_unchecked"] == 1 and not r["unverified"], str(r)[:100])
            check("and does not count as verified either", r["n_verified"] == 0)

        with tempfile.TemporaryDirectory() as tmp:
            scripted(tmp, [Resp(404)])
            r = OA.verify_citations([{"doi": "10.1/missing", "title": "A paper that does not exist"}])
            check("a 404 is reported as not found in OpenAlex, which is evidence",
                  len(r["unverified"]) == 1 and "not found" in r["unverified"][0]["reason"],
                  str(r["unverified"])[:80])
    finally:
        OA.requests, OA.time = real_req, real_time


def test_misses_and_corruption_are_cached_properly():
    real_req, real_time = OA.requests, OA.time
    try:
        with tempfile.TemporaryDirectory() as tmp:
            seen = scripted(tmp, [Resp(404)])
            check("a 404 returns None", OA.work_by_doi("10.1/missing") is None)
            check("and the second lookup is served from the cache, making no live call",
                  OA.work_by_doi("10.1/missing") is None and len(seen) == 1, f"{len(seen)} live calls")
            entry = json.loads(next(Path(tmp).glob("*.json")).read_text())
            check("the entry is marked negative with its status, so an indexing lag can be purged",
                  entry["negative"] == {"status": 404} and entry["body"] is None, str(entry)[:80])

        with tempfile.TemporaryDirectory() as tmp:
            seen = scripted(tmp, [Resp(200, work("First")), Resp(200, work("Second"))])
            OA.work_by_doi("10.1/x")
            f = next(Path(tmp).glob("*.json"))
            f.write_text('{"url": "x", "body": {"title": "Fir')          # truncated, as a kill leaves it
            w = OA.work_by_doi("10.1/x")
            check("a truncated cache entry is re-fetched rather than raising",
                  w and w["title"] == "Second", str(w)[:60])
            check("and no .tmp file is left behind, because entries are written atomically",
                  not list(Path(tmp).glob("*.tmp")))
    finally:
        OA.requests, OA.time = real_req, real_time


if __name__ == "__main__":
    for fn in (test_norm_doi, test_title_check_must_be_runnable, test_outage_is_not_evidence,
               test_misses_and_corruption_are_cached_properly):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
