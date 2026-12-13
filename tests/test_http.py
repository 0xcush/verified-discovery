#!/usr/bin/env python3
"""Tests for lib/bio/http.py — the cache every one of the eighteen source clients sits on.

This file had no coverage. A defect here is a defect in every client at once, and two of the three
properties asserted below were broken: a cached miss was not cached at all, so a replication run made
live calls where AGENTS.md promises it replays identical inputs; and a truncated cache entry, which a
non-atomic write on an OOM-prone box can leave behind, would have broken one request permanently for
every brief that makes it.

Run: .venv/bin/python tests/test_http.py   (no network: every case is served from a temporary cache)
"""
import json
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio import http as H                                   # noqa: E402

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


class Resp:
    def __init__(self, status, body=None, text="", headers=None):
        self.status_code, self._body, self.text = status, body, text or json.dumps(body)
        self.headers = headers or {}

    def json(self):
        return self._body


def client(tmp, responses):
    """A Cached pointed at a temporary cache directory, with requests.get replaced by a script.

    `responses` is a list consumed one per LIVE call, so a test can assert that the second call never
    reached the network by giving it only one entry.
    """
    # These tests script the network themselves, so the runner's BIO_OFFLINE must not apply to them;
    # test_offline_mode_replays_or_refuses sets it explicitly where it is the thing under test.
    import os
    os.environ.pop("BIO_OFFLINE", None)
    # http.py does `from . import CACHE`, so the name it reads lives in ITS module namespace.
    H.CACHE = Path(tmp)
    c = H.Cached("t", "https://example.invalid", sleep=0)
    seen = []

    def fake_get(url, headers=None, timeout=None):
        seen.append(url)
        if not responses:
            raise AssertionError(f"a live call was made that the test did not script: {url}")
        return responses.pop(0)

    H.requests = type("R", (), {"get": staticmethod(fake_get), "post": staticmethod(fake_get),
                                "RequestException": Exception})
    return c, seen


def test_a_miss_is_cached():
    """404 and 204 are data. Uncached, every re-run — including the replication gate — re-fetched them."""
    real = H.requests
    try:
        with tempfile.TemporaryDirectory() as tmp:
            c, seen = client(tmp, [Resp(404)])
            check("a 404 returns None rather than raising", c.get("thing/X") is None)
            # Only one scripted response: a second live call would raise inside fake_get.
            check("and the second identical lookup is served from the cache, making no live call",
                  c.get("thing/X") is None and len(seen) == 1, f"{len(seen)} live calls")
            check("the miss is counted as a negative, which is a brief's mapping-failure denominator",
                  c.provenance()["n_negative"] == 2, str(c.provenance()["n_negative"]))
            entry = json.loads(next(Path(tmp).glob("t/*.json")).read_text())
            check("the cached entry is marked negative with its status, so it can be found and purged",
                  entry["negative"] == {"status": 404} and entry["body"] is None, str(entry)[:90])

        with tempfile.TemporaryDirectory() as tmp:
            c, seen = client(tmp, [Resp(204)])
            check("204 is cached the same way, since that is how RCSB reports an empty result set",
                  c.get("empty") is None and c.get("empty") is None and len(seen) == 1,
                  f"{len(seen)} live calls")
    finally:
        H.requests = real


def test_a_truncated_entry_is_a_miss():
    """A non-atomic write plus a kill leaves half a file; an unhandled decode error breaks it forever."""
    real = H.requests
    try:
        with tempfile.TemporaryDirectory() as tmp:
            c, seen = client(tmp, [Resp(200, {"v": 1}), Resp(200, {"v": 2})])
            check("the first call is live and returns the body", c.get("x") == {"v": 1})
            f = next(Path(tmp).glob("t/*.json"))
            f.write_text('{"url": "x", "body": {"v": 1}')          # truncated, as a kill would leave it
            check("a truncated entry is treated as a miss and re-fetched, not raised",
                  c.get("x") == {"v": 2}, "second scripted response")
            check("and the re-fetch overwrites it with a readable entry",
                  json.loads(f.read_text())["body"] == {"v": 2})
            check("the corruption is counted rather than hidden",
                  c.provenance()["n_corrupt_cache_entries"] == 1,
                  str(c.provenance()["n_corrupt_cache_entries"]))

        with tempfile.TemporaryDirectory() as tmp:
            c, seen = client(tmp, [Resp(200, {"v": 1})])
            c.get("y")
            f = next(Path(tmp).glob("t/*.json"))
            check("an entry is written atomically, leaving no .tmp file behind",
                  not list(Path(tmp).glob("t/*.tmp")) and f.exists())
    finally:
        H.requests = real


def test_raw_and_json_do_not_share_an_entry():
    """One URL fetched as text and as JSON shared a cache key, so the second caller got the first's type."""
    real = H.requests
    try:
        with tempfile.TemporaryDirectory() as tmp:
            c, seen = client(tmp, [Resp(200, {"v": 1}, text='{"v": 1}'),
                                   Resp(200, {"v": 1}, text='{"v": 1}')])
            as_json = c.request("z")
            as_text = c.request("z", raw=True)
            check("the JSON request returns a dict", isinstance(as_json, dict), type(as_json).__name__)
            check("and the raw request returns text, not the JSON entry",
                  isinstance(as_text, str), type(as_text).__name__)
            check("because they are separate cache entries", len(list(Path(tmp).glob("t/*.json"))) == 2,
                  str(len(list(Path(tmp).glob("t/*.json")))))
            # The key format for a JSON request is unchanged, so no existing cache entry is orphaned:
            # every one of the 13,978 entries in data/cache was written by a raw=False request.
            k_json = c._key("GET", "https://example.invalid/z", None)
            k_old = __import__("hashlib").sha1("GET https://example.invalid/z ".encode()).hexdigest()
            check("and a JSON request's key is byte-identical to the pre-change format",
                  k_json == k_old, f"{k_json[:12]} vs {k_old[:12]}")
    finally:
        H.requests = real


def test_url_building():
    real = H.requests
    try:
        with tempfile.TemporaryDirectory() as tmp:
            c, _ = client(tmp, [])
            check("params are sorted, so one query always gives one cache key",
                  c._url("p", {"b": 2, "a": 1}) == "https://example.invalid/p?a=1&b=2", c._url("p", {"b": 2, "a": 1}))
            check("a list parameter repeats the key rather than joining it",
                  c._url("p", {"k": [1, 2]}) == "https://example.invalid/p?k=1&k=2", c._url("p", {"k": [1, 2]}))
            check("booleans are lowercased for the wire",
                  c._url("p", {"f": True}) == "https://example.invalid/p?f=true", c._url("p", {"f": True}))
            check("a None parameter is dropped", c._url("p", {"a": 1, "b": None}).endswith("?a=1"))
            check("an absolute path overrides the base",
                  c._url("https://other.invalid/q", None) == "https://other.invalid/q")
            check("an existing query string is extended with & rather than ?",
                  c._url("p?x=1", {"a": 2}) == "https://example.invalid/p?x=1&a=2", c._url("p?x=1", {"a": 2}))
    finally:
        H.requests = real


def test_offline_mode_replays_or_refuses():
    """BIO_OFFLINE=1: a cached request replays, an uncached one raises before any live call."""
    import os
    from bio import offline as O
    real, before = H.requests, os.environ.get(O.ENV)
    try:
        with tempfile.TemporaryDirectory() as tmp:
            c, seen = client(tmp, [Resp(200, {"v": 1})])
            os.environ.pop(O.ENV, None)
            check("with the flag unset a miss goes live and is cached", c.get("x") == {"v": 1} and len(seen) == 1)
            os.environ[O.ENV] = "1"
            check("with the flag set the cached request replays", c.get("x") == {"v": 1} and len(seen) == 1)
            try:
                c.get("never-fetched")
                raised = False
            except O.OfflineCacheMiss:
                raised = True
            check("an uncached request raises OfflineCacheMiss", raised)
            check("and makes no live call, not even one attempt", len(seen) == 1, f"{len(seen)} live calls")
            check("OfflineCacheMiss is not a RuntimeError, so a per-lookup `except RuntimeError` cannot swallow it",
                  not issubclass(O.OfflineCacheMiss, RuntimeError))
            for v, want in (("true", True), ("on", True), ("0", False), ("", False), ("no", False)):
                os.environ[O.ENV] = v
                check(f"BIO_OFFLINE={v!r} reads as {want}", O.offline() is want)
    finally:
        H.requests = real
        if before is None:
            os.environ.pop(O.ENV, None)
        else:
            os.environ[O.ENV] = before


if __name__ == "__main__":
    for fn in (test_a_miss_is_cached, test_a_truncated_entry_is_a_miss,
               test_raw_and_json_do_not_share_an_entry, test_url_building,
               test_offline_mode_replays_or_refuses):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
