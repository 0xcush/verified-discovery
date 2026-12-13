"""OpenAlex helpers: find related work and verify DOIs. Polite pool via mailto param; cached like GBIF.

Anonymous requests share one small daily budget per IP address. Set `OPENALEX_API_KEY` in the environment
to get the larger per-key budget. When the service is unavailable or over budget, `_get` raises
`OpenAlexUnavailable` rather than returning None, because "the DOI does not exist" and "we could not
check" must never collapse into the same answer: the first is a fabricated citation and the second is an
outage, and accusing a worker of the first on the evidence of the second is worse than not checking.
"""
import hashlib, json, os, re, time, urllib.parse
from datetime import datetime, timezone
import requests
from . import CACHE
from bio.offline import refuse_live

BASE = "https://api.openalex.org"
# OpenAlex's polite pool keys on a mailto. Set BIO_CONTACT to use it; without it requests go to the
# common pool, which has a smaller budget.
MAILTO = os.environ.get("BIO_CONTACT", "").strip()
UA = {"User-Agent": "latam-discovery/0.2" + (f" (mailto:{MAILTO})" if MAILTO else "")}
_cache = CACHE / "openalex"; _cache.mkdir(parents=True, exist_ok=True)
OVER_BUDGET = (403, 429)


class OpenAlexUnavailable(RuntimeError):
    """The service could not be reached or the request budget is exhausted. Not evidence about the DOI."""


def _get(path, **params):
    if MAILTO:
        params["mailto"] = MAILTO
    key = os.environ.get("OPENALEX_API_KEY")
    if key:
        params["api_key"] = key
    # The key must not become part of the cache identity, or rotating it would orphan every cached file.
    # Nor may the contact address, or setting BIO_CONTACT would orphan the cache the same way.
    cache_params = {k: v for k, v in params.items() if k not in ("api_key", "mailto")}
    url = f"{BASE}/{path}?{urllib.parse.urlencode(sorted(params.items()))}"
    cache_url = f"{BASE}/{path}?{urllib.parse.urlencode(sorted(cache_params.items()))}"
    f = _cache / (hashlib.sha1(cache_url.encode()).hexdigest() + ".json")
    if f.exists():
        try:
            return json.loads(f.read_text())["body"]
        except (json.JSONDecodeError, KeyError, OSError, UnicodeDecodeError):
            # A truncated entry -- write_text is not atomic and this box has been OOM-killed -- would
            # otherwise raise here forever for this one DOI. Treat it as a miss and overwrite it.
            pass
    refuse_live(cache_url)
    last = None
    for attempt in range(4):
        try:
            r = requests.get(url, headers=UA, timeout=60)
            if r.status_code == 200:
                body = r.json()
                _write(f, {"url": cache_url, "_retrieved_at": datetime.now(timezone.utc).isoformat(),
                           "body": body})
                time.sleep(0.1)
                return body
            if r.status_code == 404:
                # Cached, like any other answer. A brief's DOIs are re-checked by the replication run,
                # which is supposed to replay identical inputs; leaving a miss uncached meant every
                # unresolved DOI was re-queried live on every re-run, against a daily budget shared by
                # one IP address. The entry is marked `negative` so a 404 that later turns out to have
                # been an indexing lag can be found and purged.
                _write(f, {"url": cache_url, "_retrieved_at": datetime.now(timezone.utc).isoformat(),
                           "body": None, "negative": {"status": 404}})
                time.sleep(0.1)
                return None
            last = f"HTTP {r.status_code}"
            if r.status_code in OVER_BUDGET and attempt == 3:
                break
            time.sleep(2 ** attempt)
        except requests.RequestException as e:
            last = str(e)[:120]
            time.sleep(2 ** attempt)
    raise OpenAlexUnavailable(f"OpenAlex request failed ({last}); set OPENALEX_API_KEY for a larger "
                              f"request budget: {cache_url}")


def _write(f, doc):
    """Atomically, so an interrupted write cannot leave half an entry behind."""
    tmp = f.with_suffix(".tmp")
    tmp.write_text(json.dumps(doc))
    tmp.replace(f)


def norm_doi(doi):
    if not doi:
        return None
    d = doi.strip().lower()
    d = re.sub(r"^(https?://)?(dx\.)?doi\.org/", "", d)
    d = re.sub(r"^doi:\s*", "", d)
    return d or None


def work_by_doi(doi):
    d = norm_doi(doi)
    if not d:
        return None
    w = _get(f"works/https://doi.org/{urllib.parse.quote(d, safe='')}")
    return w


def search_works(query, per_page=10, from_year=None, concepts=None):
    """Full-text relevance search. Returns list of {doi, title, year, authors, cited_by, venue, abstract?}."""
    filt = []
    if from_year:
        # `from_publication_year` was retired and now returns HTTP 400; a worker hit it and had to filter
        # client-side. `publication_year:>N-1` is the supported inclusive-from form.
        filt.append(f"publication_year:>{int(from_year) - 1}")
    body = _get("works", search=query, **{"per-page": per_page}, filter=",".join(filt) if filt else None, select="id,doi,title,publication_year,authorships,cited_by_count,primary_location,abstract_inverted_index") if filt else \
        _get("works", search=query, **{"per-page": per_page}, select="id,doi,title,publication_year,authorships,cited_by_count,primary_location,abstract_inverted_index")
    out = []
    for w in (body or {}).get("results", []):
        out.append(summarize(w))
    return out


def summarize(w):
    inv = w.get("abstract_inverted_index")
    abstract = None
    if inv:
        pos = sorted((p, t) for t, ps in inv.items() for p in ps)
        abstract = " ".join(t for _, t in pos)[:600]
    return {"doi": norm_doi(w.get("doi")), "title": w.get("title"), "year": w.get("publication_year"),
            # An authorship with no display_name used to come out as None, and a worker copies this list
            # verbatim into related_work, where verify.py's citations check rejects a None author at
            # major. Fall back to the name as printed, and drop an authorship that has neither.
            "authors": [n for n in ((a.get("author") or {}).get("display_name") or a.get("raw_author_name")
                                    for a in (w.get("authorships") or [])[:4]) if n],
            "cited_by": w.get("cited_by_count"), "venue": ((w.get("primary_location") or {}).get("source") or {}).get("display_name"),
            "openalex": w.get("id"), "abstract": abstract}


def verify_citations(items):
    """items: list of {doi, title}. Returns {n, n_verified, unverified:[...], verified:[{doi,title_openalex,year}]}"""
    res = {"n": len(items), "n_verified": 0, "unverified": [], "verified": [], "unchecked": []}
    for it in items:
        doi = norm_doi(it.get("doi"))
        try:
            w = work_by_doi(doi) if doi else None
        except OpenAlexUnavailable as e:
            # An outage is not evidence that the DOI is fake. Record it separately and let the caller
            # report "could not check" instead of "fabricated".
            res["unchecked"].append({"doi": doi, "reason": f"could not be checked: {e}"})
            continue
        if w:
            s = summarize(w)
            # Title sanity: at least a loose overlap between claimed and registered title.
            #
            # `not a` used to mean "verified". A claimed title with no comparable words made the title
            # check unrunnable, and an unrunnable check was being counted as a passed one — so a real
            # DOI, which is trivial to find, carried whatever title was written beside it. A check that
            # cannot run is not a check that passed. Measured over the 137 related_work entries in this
            # repository, every one has at least two comparable words, so refusing this fails nothing
            # that exists.
            a = set(re.findall(r"[a-z]{4,}", (it.get("title") or "").lower()))
            b = set(re.findall(r"[a-z]{4,}", (s["title"] or "").lower()))
            if len(a) < 2:
                res["unverified"].append({
                    "doi": doi,
                    "reason": (f"the claimed title has fewer than two comparable words, so it cannot be "
                               f"checked against the registered title '{s['title']}'; write the title "
                               f"as published")})
                continue
            ok = len(a & b) / max(1, len(a)) >= 0.3
            if ok:
                res["n_verified"] += 1
                res["verified"].append({"doi": doi, "title": s["title"], "year": s["year"]})
                continue
            res["unverified"].append({"doi": doi, "reason": f"title mismatch: registered '{s['title']}'"})
        else:
            res["unverified"].append({"doi": doi, "reason": "DOI not found in OpenAlex"})
    res["n_unchecked"] = len(res["unchecked"])
    return res
