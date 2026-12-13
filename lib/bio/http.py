"""Cached, polite HTTP client shared by every biotech source client."""
import hashlib, json, os, time, urllib.parse
from datetime import datetime, timezone
import requests
from . import CACHE
from .offline import refuse_live

# Several of these services ask callers to identify themselves. Set BIO_CONTACT to an address you
# read; without it the client still says what it is, just without a mailto.
CONTACT = os.environ.get("BIO_CONTACT", "").strip()
UA = {"User-Agent": "latam-biotech/0.1 (research" + (f"; mailto:{CONTACT})" if CONTACT else ")")}
RETRY_STATUS = (429, 500, 502, 503, 504)


class Cached:
    """GET/POST with on-disk caching, retries and provenance logging.

    `source` names the cache subdirectory. `sleep` is the politeness delay after a live call.
    Every call is recorded in `.log` as (url, retrieved_at) for the brief's provenance block.
    """

    def __init__(self, source, base, sleep=0.1, max_retries=5, timeout=90, headers=None):
        self.base, self.sleep, self.max_retries, self.timeout = base.rstrip("/"), sleep, max_retries, timeout
        self.headers = {**UA, **(headers or {})}
        self.dir = CACHE / source
        self.dir.mkdir(parents=True, exist_ok=True)
        self.calls = self.cache_hits = self.negatives = self.corrupt = 0
        self.log = []
        self.last_headers = {}      # response headers of the most recent request (cached or live)

    def _key(self, method, url, body, raw=False):
        """Cache key. `raw` is appended only when true, so every entry written before this existed
        stays valid — all of them were JSON requests. Without it, the same URL fetched once as text and
        once as JSON shared one entry and the second caller was handed the first one's type."""
        base = f"{method} {url} {json.dumps(body, sort_keys=True) if body else ''}"
        return hashlib.sha1((base + (" raw" if raw else "")).encode()).hexdigest()

    def _read_entry(self, f):
        """A cache entry, or None if it cannot be read.

        `write_text` is not atomic, so a process killed mid-write leaves a truncated file, and an
        unhandled JSONDecodeError here would break that one request permanently for every brief that
        makes it. This box has been OOM-killed more than once; 13,978 entries were intact when this was
        written, which is a reason to keep it that way and not a reason to assume it.
        """
        try:
            return json.loads(f.read_text())
        except (json.JSONDecodeError, OSError, UnicodeDecodeError):
            self.corrupt += 1
            return None

    def _write_entry(self, f, doc):
        """Atomically, so an interrupted write cannot leave a half-entry behind."""
        tmp = f.with_suffix(".tmp")
        tmp.write_text(json.dumps(doc))
        tmp.replace(f)

    def _url(self, path, params):
        if path.startswith("http"):
            url = path
        else:
            url = f"{self.base}/{path.lstrip('/')}"
        if params:
            items = []
            for k, v in sorted(params.items()):
                if v is None:
                    continue
                if isinstance(v, (list, tuple)):
                    items += [(k, str(x)) for x in v]
                else:
                    items.append((k, str(v).lower() if isinstance(v, bool) else str(v)))
            url += ("&" if "?" in url else "?") + urllib.parse.urlencode(items)
        return url

    def request(self, path, params=None, method="GET", body=None, raw=False, need_headers=False):
        """`need_headers=True` treats a cache entry written before headers were kept as a miss, so a
        caller that pages via the Link header is never silently handed a headerless first page."""
        url = self._url(path, params)
        f = self.dir / f"{self._key(method, url, body, raw)}.json"
        d = self._read_entry(f) if f.exists() else None
        if d is not None and not (need_headers and "headers" not in d):
            self.cache_hits += 1
            self.negatives += int(bool(d.get("negative")))
            self.log.append((url, d.get("_retrieved_at")))
            self.last_headers = d.get("headers") or {}
            return d["body"]
        refuse_live(url)
        last = None
        for attempt in range(self.max_retries):
            try:
                r = (requests.get(url, headers=self.headers, timeout=self.timeout) if method == "GET"
                     else requests.post(url, headers={**self.headers, "Content-Type": "application/json"},
                                        json=body, timeout=self.timeout))
                if r.status_code == 200:
                    payload = r.text if raw else r.json()
                    ts = datetime.now(timezone.utc).isoformat(timespec="seconds")
                    # Keep only the headers paging needs; response headers otherwise carry no provenance value.
                    keep = {k: v for k, v in r.headers.items() if k.lower() in ("link", "x-total-results")}
                    self.last_headers = keep
                    self._write_entry(f, {"url": url, "method": method, "_retrieved_at": ts,
                                          "headers": keep, "body": payload})
                    self.calls += 1
                    self.log.append((url, ts))
                    time.sleep(self.sleep)
                    return payload
                if r.status_code in (204, 404):
                    # 204 is how RCSB reports an empty result set. Treating it as an error made every
                    # caller wrap the call in try/except; an empty result is data, not a failure.
                    #
                    # And because it is data, it is cached. Uncached, a brief that looked up five
                    # hundred accessions and missed on three hundred of them made three hundred live
                    # calls again on every re-run — including the replication run, which is supposed to
                    # replay identical inputs and is one of the three gates. The entry is marked
                    # `negative` with its status so these are identifiable and can be purged if a
                    # service's 404 turns out to have been a misconfiguration, and `provenance()`
                    # reports how many of a brief's lookups were cached misses.
                    ts = datetime.now(timezone.utc).isoformat(timespec="seconds")
                    self.last_headers = {}
                    self._write_entry(f, {"url": url, "method": method, "_retrieved_at": ts,
                                          "headers": {}, "body": None,
                                          "negative": {"status": r.status_code}})
                    self.calls += 1
                    self.negatives += 1
                    self.log.append((url, ts))
                    time.sleep(self.sleep)
                    return None
                if r.status_code in RETRY_STATUS:
                    time.sleep(2 ** attempt)
                    last = f"HTTP {r.status_code}"
                    continue
                raise RuntimeError(f"{method} {url} -> HTTP {r.status_code}: {r.text[:300]}")
            except requests.RequestException as e:
                last = str(e)
                time.sleep(2 ** attempt)
        raise RuntimeError(f"request failed after {self.max_retries} retries ({last}): {url}")

    def get(self, path, **params):
        return self.request(path, params)

    def post(self, path, body):
        return self.request(path, method="POST", body=body)

    def provenance(self):
        return {"base": self.base, "n_calls_live": self.calls, "n_calls_cached": self.cache_hits,
                "n_urls": len(self.log),
                # A lookup that found nothing is a number a brief must report: it is the denominator of
                # its own identifier-mapping failure rate.
                "n_negative": self.negatives, "n_corrupt_cache_entries": self.corrupt,
                "first_retrieved": min((t for _, t in self.log if t), default=None),
                "last_retrieved": max((t for _, t in self.log if t), default=None),
                "sample_urls": [u for u, _ in self.log[:5]]}
