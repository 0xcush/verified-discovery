"""Thin, cached GBIF REST client.

Rules of thumb for robust, reproducible work:
  * Prefer `count()` and `facet()` (server-side aggregation) over paging records.
  * `search_all()` pages at 300/page and is hard-capped by GBIF at offset 100 000.
    Partition by year/country/taxon if a query exceeds that.
  * Every call is cached on disk under data/cache/gbif keyed by the full URL, so a
    re-run of an analysis reproduces exactly the same inputs.
"""
import hashlib, json, time, urllib.parse
from datetime import datetime, timezone
import requests
from . import CACHE
from bio.offline import refuse_live

BASE = "https://api.gbif.org/v1"
UA = {"User-Agent": "latam-autonomous-discovery/0.1 (research; contact via repo)"}


class GBIF:
    def __init__(self, cache_dir=None, sleep=0.05, max_retries=5):
        self.cache = (cache_dir or CACHE / "gbif")
        self.cache.mkdir(parents=True, exist_ok=True)
        self.sleep, self.max_retries = sleep, max_retries
        self.calls, self.cache_hits = 0, 0
        self.log = []  # provenance: (url, retrieved_at)

    # ---- low level -------------------------------------------------------
    def _url(self, path, params):
        items = []
        for k, v in sorted(params.items()):
            if v is None:
                continue
            if isinstance(v, (list, tuple)):
                items += [(k, str(x)) for x in v]
            else:
                items.append((k, str(v).lower() if isinstance(v, bool) else str(v)))
        return f"{BASE}/{path}?{urllib.parse.urlencode(items)}"

    def get(self, path, **params):
        url = self._url(path, params)
        key = hashlib.sha1(url.encode()).hexdigest()
        f = self.cache / f"{key}.json"
        if f.exists():
            self.cache_hits += 1
            d = json.loads(f.read_text())
            self.log.append((url, d.get("_retrieved_at")))
            return d["body"]
        refuse_live(url)
        for attempt in range(self.max_retries):
            try:
                r = requests.get(url, headers=UA, timeout=90)
                if r.status_code == 200:
                    body = r.json()
                    ts = datetime.now(timezone.utc).isoformat()
                    f.write_text(json.dumps({"url": url, "_retrieved_at": ts, "body": body}))
                    self.calls += 1
                    self.log.append((url, ts))
                    time.sleep(self.sleep)
                    return body
                if r.status_code in (429, 500, 502, 503, 504):
                    time.sleep(2 ** attempt)
                    continue
                raise RuntimeError(f"GBIF HTTP {r.status_code} for {url}: {r.text[:300]}")
            except requests.RequestException:
                time.sleep(2 ** attempt)
            except RuntimeError:
                raise
        raise RuntimeError(f"GBIF request failed after retries: {url}")

    # ---- occurrence helpers -----------------------------------------------
    def count(self, **params):
        """Record count for any occurrence/search filter (uses limit=0, so every filter works)."""
        return int(self.get("occurrence/search", limit=0, **params)["count"])

    def facet(self, facet, facet_limit=1000, **params):
        """Server-side aggregation. Returns {value: count}. Facets: year, month, country, stateProvince,
        gadmGid (e.g. BRA.25_1 = admin-1 unit), taxonKey, speciesKey, classKey, basisOfRecord, datasetKey,
        iucnRedListCategory, elevation (needs facet ranges), etc. Filters: any occurrence/search param,
        incl. gadmGid, iucnRedListCategory, elevation="500,1000", year="2000,2010" ranges."""
        body = self.get("occurrence/search", limit=0, facet=facet, facetLimit=facet_limit, **params)
        for fc in body.get("facets", []):
            if fc["field"].lower().replace("_", "") == facet.lower().replace("_", ""):
                return {c["name"]: c["count"] for c in fc["counts"]}
        return {}

    def search(self, limit=300, offset=0, **params):
        return self.get("occurrence/search", limit=limit, offset=offset, **params)

    def search_all(self, max_records=100_000, **params):
        """Page through results (<=100k). Raises if the query is larger than max_records."""
        n = self.count(**{k: v for k, v in params.items() if k not in ("fields",)})
        if n > max_records:
            raise ValueError(f"query has {n} records > cap {max_records}; partition it (year/country/taxon)")
        out, offset = [], 0
        while offset < n and offset < 100_000:
            page = self.search(limit=300, offset=offset, **params)
            out += page.get("results", [])
            if page.get("endOfRecords"):
                break
            offset += 300
        return out

    # ---- taxonomy ---------------------------------------------------------
    def match(self, name, **kw):
        """Backbone match. Returns dict with usageKey, scientificName, rank, matchType, confidence."""
        return self.get("species/match", name=name, **kw)

    def taxon_key(self, name, min_confidence=90):
        m = self.match(name)
        if m.get("matchType") in ("EXACT", "FUZZY", "HIGHERRANK") and m.get("confidence", 0) >= min_confidence \
                and m.get("matchType") != "HIGHERRANK":
            return m["usageKey"]
        raise LookupError(f"no confident backbone match for {name!r}: {m}")

    def species(self, key):
        return self.get(f"species/{key}")

    # ---- provenance -------------------------------------------------------
    def provenance(self):
        return {"api": BASE, "n_calls_live": self.calls, "n_calls_cached": self.cache_hits,
                "n_urls": len(self.log), "first_retrieved": min((t for _, t in self.log if t), default=None),
                "last_retrieved": max((t for _, t in self.log if t), default=None),
                "sample_urls": [u for u, _ in self.log[:5]]}

    # ---- datasets (for data citation) --------------------------------------
    def dataset(self, key):
        """Dataset metadata: title, doi, publishingOrganizationKey, license."""
        d = self.get(f"dataset/{key}")
        return {"key": key, "title": d.get("title"), "doi": d.get("doi"), "license": d.get("license"),
                "publisher": d.get("publishingOrganizationTitle")}

    def top_datasets(self, n=8, **params):
        """Top-n contributing datasets for a filter, with DOIs — cite these in the brief."""
        fc = self.facet("datasetKey", facet_limit=n, **params)
        out = []
        for key, cnt in fc.items():
            try:
                d = self.dataset(key)
            except Exception:
                d = {"key": key, "title": None, "doi": None}
            d["n_records"] = cnt
            out.append(d)
        return out
