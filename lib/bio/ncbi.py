"""NCBI E-utilities client: record counts and summaries across Entrez databases.

Why this exists: `count(db, term)` is the primitive that makes research- and sequencing-capacity
questions measurable. "How many BioProjects, BioSamples, SRA runs, genome assemblies or papers mention
Colombia?" is one call per country, and the cross-database pattern (projects registered vs samples
deposited vs runs released) is a crude but real proxy for where genomic capacity sits in Latin America.

**What a count is.** `count(db, term)` returns the number of Entrez RECORDS whose indexed text matches
a query. It is not a count of research activity, of sequencing capacity, or of anything in the world.
Three distinct biases, all of which a brief using these numbers must name:

  1. **`Brazil[All Fields]` matches free text anywhere in the record** — author affiliation, sample
     attributes, project title, submitter address, an isolate's collection country, or a sentence
     mentioning Brazil in passing. It over-counts work *about* a country as work *from* it, and it
     cannot separate the two. There is no reliable country field in BioProject.
  2. **Entrez silently rewrites the query.** `Argentina[All Fields]` in BioProject is translated to
     `"Argentina"[Organism] OR "Argentina"[Organism] OR Argentina[All Fields]`, because *Argentina* is
     also a plant genus (silverweed): 25 of the 639 matches are organism hits, not country hits.
     `Chile` likewise collides with chilli pepper text — in db=assembly `"Chile"[All Fields]` returns
     1110 records against Brazil's 157, which is not a fact about Chilean genomics. **Quoting the term
     suppresses Entrez's expansion**: `"Argentina"[All Fields]` is 632 where bare `Argentina[All Fields]`
     is 639, so `country_term()` quotes by default. `ORGANISM_HOMONYMS` lists the collisions seen, every
     result carries the `querytranslation` Entrez actually ran, and `exclude_organism=True` on
     `country_term()` gives the sensitivity analysis.
  3. **Deposition is not discovery.** A consortium sequencing Brazilian samples from Boston deposits
     under its own address; coverage also grows with database era, so a count is not comparable across
     time without a date filter.

Silent-failure modes this client refuses to pass on, all observed live on 2026-10-17:

  * **An unrecognised field tag is dropped, not reported.** `esearch?db=bioproject&term=Brazil[Affiliation]`
    returns HTTP 200, `count=2813` and `errorlist.fieldsnotfound=[]` — the same number as
    `Brazil[All Fields]`, because BioProject has no Affiliation index and Entrez quietly ran the
    untagged query. This is the ChEMBL dropped-filter failure in a different database, and it is
    checked: every `[Tag]` in the submitted term must survive into `querytranslation` or `search()`
    raises.
  * **A bad `db` returns HTTP 200** with `{"esearchresult":{"ERROR":"Invalid db name specified: notadb"}}`.
  * **`count` is a JSON string**, not a number ("2813"), so it is cast here.
  * **`esearch` caps `idlist` at 9999** whatever `retmax` says: `db=pubmed&term=cancer&retmax=100000`
    reports `count=5723207` and returns 9999 ids. `truncated` records that.
  * **`esummary` reports a missing record inside the payload**: `{"999999999": {"error": "cannot get
    document summary"}}` with HTTP 200, not an HTTP error.

Politeness: 3 requests/second without an API key, so `sleep` is floored at 0.4 s.
"""
from .http import Cached
# The canonical country-name list already lives in bio.trials; do not maintain a second copy.
from .trials import LATAM_COUNTRIES

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

LATAM = LATAM_COUNTRIES          # re-exported so a caller can `from bio.ncbi import LATAM`

# Entrez expands these country names into organism queries as well as text, so the plain count mixes
# country mentions with taxonomy. Confirmed by inspecting `querytranslation` for all 26 LATAM_COUNTRIES
# against db=bioproject: only Argentina is rewritten, but Chile's count is inflated by chilli-pepper
# free text without any rewrite, which no post-condition can detect.
ORGANISM_HOMONYMS = {
    "Argentina": "Argentina is also a plant genus (silverweed); for the bare term Entrez adds "
                 "\"Argentina\"[Organism] to the query (639 BioProject hits, of which 25 are organism "
                 "matches). Quoting suppresses the expansion (632) but not the free-text overlap: "
                 "excluding [Organism] leaves 614.",
    "Chile": "\"chile\"/\"chili\" appears as free text for Capsicum peppers, inflating [All Fields] "
             "counts without any query rewrite, so it cannot be detected or excluded by field.",
}

# esearch returns at most this many ids per call regardless of retmax (observed, not documented here).
ESEARCH_ID_CAP = 9999
# NCBI recommends POSTing above ~200 ids; this client stays inside GET by chunking.
ESUMMARY_CHUNK = 200


class NCBI:
    """E-utilities wrapper. Takes no required arguments; every response is disk-cached by request."""

    truncated = False        # True when the last esearch hit ESEARCH_ID_CAP or the caller's retmax

    def __init__(self, sleep=0.4):
        # NCBI allows 3 req/s without an API key; do not let a caller go faster.
        self.c = Cached("ncbi_eutils", BASE, sleep=max(float(sleep), 0.4))
        self.last = {}            # the full parsed esearchresult of the most recent search()
        self.missing_uids = []    # uids the last esummary() could not return a record for

    # ---- primitive ---------------------------------------------------------
    def search(self, db, term, retmax=0, assert_fields=True, **params):
        """One esearch call, parsed and checked. Returns a dict with:

        `count` (int), `ids` (list of str, length <= retmax and <= ESEARCH_ID_CAP), `term` (what was
        sent), `query_translation` (what Entrez actually ran — **report this, not `term`**),
        `phrases_not_found`, `fields_not_found`, `messages`, `truncated`, `db`.

        Raises on an Entrez in-payload `ERROR` (a bad `db` gives HTTP 200), and — unless
        `assert_fields=False` — when a `[Tag]` present in `term` did not survive into
        `query_translation`, which is how Entrez signals "I do not have that index" without saying so.
        """
        body = self.c.get("esearch.fcgi", db=db, term=term, retmode="json",
                          retmax=int(retmax), **params)
        res = ((body or {}).get("esearchresult")) or {}
        if not res:
            raise RuntimeError(f"NCBI esearch(db={db!r}) returned no esearchresult: {str(body)[:200]}")
        if res.get("ERROR"):
            # HTTP 200 with an error inside the payload, e.g. an invalid db name.
            raise RuntimeError(f"NCBI esearch(db={db!r}, term={term!r}) -> ERROR: {res['ERROR']}")
        qt = res.get("querytranslation") or ""
        if assert_fields:
            self._assert_fields(term, qt, db)
        ids = list(res.get("idlist") or [])
        # `int(res.get("count", 0))` made a missing count a count of zero. esearch always returns one
        # alongside the idlist, so its absence means the payload is not an esearch result -- and this
        # client's whole point is that NCBI answers a dropped field tag with HTTP 200, so a zero
        # invented here is indistinguishable from a real absence of records.
        _c = res.get("count")
        if _c is None or not str(_c).strip().lstrip("-").isdigit():
            raise RuntimeError(
                f"NCBI esearch(db={db!r}, term={term!r}) returned no readable count ({_c!r}): that is "
                f"a request that could not be counted, not a count of zero")
        count = int(_c)
        self.truncated = bool(retmax) and (len(ids) >= ESEARCH_ID_CAP or
                                           (count > len(ids) and len(ids) >= int(retmax)))
        err = res.get("errorlist") or {}
        warn = res.get("warninglist") or {}
        out = {"db": db, "term": term, "count": count, "ids": ids,
               "query_translation": qt,
               "phrases_not_found": list(err.get("phrasesnotfound") or []) +
                                    list(warn.get("quotedphrasesnotfound") or []),
               "fields_not_found": list(err.get("fieldsnotfound") or []),
               "messages": list(warn.get("outputmessages") or []),
               "truncated": self.truncated}
        self.last = out
        return out

    @staticmethod
    def _assert_fields(term, query_translation, db):
        """Fail loudly when a field tag we sent is absent from the query Entrez ran.

        `db=bioproject&term=Brazil[Affiliation]` returns HTTP 200 with `count=2813`, an empty
        `fieldsnotfound`, and `querytranslation="Brazil[All Fields]"` — Entrez dropped the index it does
        not have and answered the broader query instead. The number looks fine and means something
        else, exactly the failure that cost this project a wrong result through ChEMBL. A dropped tag
        therefore raises rather than flowing into an analysis.
        """
        import re
        tags = {t.strip().lower() for t in re.findall(r"\[([^\[\]]+)\]", term or "")}
        if not tags:
            return
        have = (query_translation or "").lower()
        missing = sorted(t for t in tags if f"[{t}]" not in have)
        if missing:
            raise RuntimeError(
                f"NCBI esearch(db={db!r}, term={term!r}): field tag(s) {missing} are absent from the "
                f"query Entrez actually ran ({query_translation!r}). Entrez silently drops an index a "
                f"database does not have and answers the untagged query, so this count is NOT the one "
                f"you asked for. Use a tag the db supports, or pass assert_fields=False and report "
                f"query_translation in the brief.")

    # ---- counts ------------------------------------------------------------
    def count(self, db, term, **params):
        """Number of Entrez RECORDS in `db` whose indexed text matches `term`.

        A count of records, not of reality. `Brazil[All Fields]` matches author affiliations, sample
        attributes and incidental free text, so it over-counts work about a country as work from it;
        see the module docstring for the three biases and for the query-rewrite trap. The query Entrez
        actually ran is available afterwards as `self.last["query_translation"]`.

        Ground truth: `count("bioproject", "Brazil[All Fields]")` was 2813 on 2026-10-17. These numbers
        grow monotonically as records are deposited, so a brief must cite the retrieval date (it is in
        `provenance()`).
        """
        return self.search(db, term, retmax=0, **params)["count"]

    def counts_by_term(self, db, terms, **params):
        """`{term: count}` for a list of terms, in input order. One request per term."""
        return {t: self.count(db, t, **params) for t in terms}

    def counts_by_country(self, db, countries=None, extra=None, exclude_organism=False, **params):
        """`{country: count}` over `LATAM_COUNTRIES` (or a given subset).

        `extra` is ANDed into every query, e.g. `extra='"2020"[Publication Date] : "2025"[Publication Date]'`
        for PubMed or a disease term. Counts are not comparable across countries without care: the
        denominator is database coverage, which is itself unequal, and `ORGANISM_HOMONYMS` names the
        country strings whose text match is contaminated. Run it both ways with
        `exclude_organism=True/False` as the sensitivity analysis.
        """
        return {c: self.count(db, self.country_term(c, extra=extra,
                                                    exclude_organism=exclude_organism), **params)
                for c in (countries or LATAM_COUNTRIES)}

    # ---- identifiers -------------------------------------------------------
    def esearch(self, db, term, retmax=100, **params):
        """Entrez UIDs (list of str) matching `term`, at most `retmax` of them.

        `retmax` above `ESEARCH_ID_CAP` (9999) is honoured by the server only up to that cap, whatever
        the total count says, so `self.truncated` is set whenever fewer ids came back than matched.
        """
        return self.search(db, term, retmax=int(retmax), **params)["ids"]

    def esummary(self, db, ids, chunk=ESUMMARY_CHUNK, **params):
        """Document summaries for a list of Entrez UIDs. Returns a list of dicts in request order.

        A UID that does not exist comes back as `{"uid": ..., "error": "cannot get document summary"}`
        with HTTP 200; those records are returned as-is (they carry an `error` key) rather than dropped,
        so a caller can count them. Requested-but-absent UIDs are listed in `self.missing_uids`.
        """
        uids = [str(i).strip() for i in ids if str(i).strip()]
        out, seen = [], set()
        step = max(1, min(int(chunk), ESUMMARY_CHUNK))
        for i in range(0, len(uids), step):
            batch = uids[i:i + step]
            body = self.c.get("esummary.fcgi", db=db, id=",".join(batch), retmode="json", **params)
            result = ((body or {}).get("result")) or {}
            got = [u for u in (result.get("uids") or [])]
            extra = sorted(set(got) - set(batch))
            if extra:
                raise RuntimeError(
                    f"NCBI esummary(db={db!r}): {len(extra)} returned uids were not requested "
                    f"(e.g. {extra[:5]}); treat this as a filter failure, not as data.")
            for u in got:
                rec = result.get(u)
                if isinstance(rec, dict):
                    seen.add(u)
                    out.append(rec)
        self.missing_uids = [u for u in uids if u not in seen]
        return out

    # ---- query building ----------------------------------------------------
    @staticmethod
    def country_term(country, field="All Fields", extra=None, exclude_organism=False):
        """Build an E-utilities query string for a country.

        Default: `"Brazil"[All Fields]` — multi-word names are quoted, which is required for
        `"Costa Rica"` and `"Dominican Republic"` to be treated as a phrase rather than two ANDed words.

        `field` lets a caller use an index the database actually has (PubMed supports `Affiliation`;
        BioProject does not, and `search()` will raise rather than let Entrez silently widen the query).
        `extra` is ANDed on. `exclude_organism=True` appends `NOT "<country>"[Organism]`, which is the
        sensitivity analysis for the names in `ORGANISM_HOMONYMS` — it is **off by default** because
        silently rewriting a caller's query is how counts stop meaning what the brief says they mean.
        """
        name = str(country).strip()
        q = f'"{name}"[{field}]'
        if exclude_organism:
            q = f'{q} NOT "{name}"[Organism]'
        if extra:
            q = f"({q}) AND ({extra})"
        return q

    def provenance(self):
        return self.c.provenance()
