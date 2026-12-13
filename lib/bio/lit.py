"""Europe PMC literature search (complements OpenAlex, which stays the citation-verification source).

Two traps, both measured on 2026-10-17.

**A misspelled field name returns zero, not an error.** `(chagas) AND (SRC:MED)` gives 61,043 hits;
`(chagas) AND (SRCX:MED)` gives **0**, and `(chagas) AND (FIRST_PDATEX:[2015 TO 2025])` gives 0 as
well. Europe PMC parses the unknown token as free text, finds nothing matching it, and answers 200
with a hit count of zero. That is the dropped-filter trap in its most dangerous form: ChEMBL and NCBI
return the *unfiltered* set, which is implausibly large and tends to get noticed, while a zero is a
perfectly plausible answer to a narrow literature query and reads as "nothing has been published".
Every field token in a query is therefore checked against the service's own `/fields` list before the
query is sent, and an unknown one raises.

**A capped pull reports nothing about the cap.** `search(..., max_records=200)` on a query with 61,043
hits returned 200 rows and no indication that it had stopped. Any proportion computed over those rows
is a proportion over Europe PMC's relevance ordering, not over the literature. Use `search_meta`,
which returns `(rows, meta)` with `hit_count`, `n_returned` and `truncated`; `search` keeps returning
the rows alone and leaves the same dict in `last_meta`.
"""
import re

from .http import Cached

# A query token that looks like a field: upper case, three or more characters, followed by a colon.
# `[2015 TO 2025]` and quoted phrases are left alone.
_FIELD_TOKEN = re.compile(r"\b([A-Z][A-Z0-9_]{2,})\s*:")


class EuropePMC:
    def __init__(self, sleep=0.1):
        self.c = Cached("europepmc", "https://www.ebi.ac.uk/europepmc/webservices/rest", sleep=sleep)
        self._fields = None
        self.last_meta = {}

    def fields(self):
        """Every searchable field name, from the service's own list. Cached like any other call."""
        if self._fields is None:
            body = self.c.get("fields", format="json") or {}
            terms = ((body.get("searchTermList") or {}).get("searchTerms") or [])
            self._fields = {t.get("term") for t in terms if t.get("term")}
        return self._fields

    def check_query(self, query):
        """Raise if a field token in `query` is not a field Europe PMC knows.

        A typo here does not fail loudly on its own: the service answers 200 with hitCount 0, which is
        indistinguishable from a real absence of literature. Returns the field tokens it validated.
        """
        known = self.fields()
        used = set(_FIELD_TOKEN.findall(query or ""))
        bad = sorted(t for t in used if t not in known)
        if bad:
            hints = {}
            for b in bad:
                near = sorted(k for k in known if k.startswith(b[:4]) or b.startswith(k[:4]))[:4]
                hints[b] = near
            raise ValueError(
                f"Europe PMC does not have the field(s) {bad}. The service would answer HTTP 200 with "
                f"hitCount 0 for this query, which reads as 'nothing has been published' rather than as "
                f"a typo. Closest known fields: {hints}. Pass check_fields=False to send it anyway.")
        return sorted(used)

    def search_meta(self, query, page_size=100, max_records=2000, check_fields=True, **params):
        """``(rows, meta)``. `meta` carries `hit_count`, `n_returned`, `truncated` and `query`.

        Query syntax e.g. '(chagas) AND (SRC:MED) AND (FIRST_PDATE:[2015 TO 2025])'.

        **Read `truncated`.** A proportion computed over a capped pull is a proportion over Europe PMC's
        relevance ordering of the first `max_records` hits, not over the literature; measured, a query
        with 61,043 hits returned its first 200 with no signal that it had stopped.
        """
        if check_fields:
            self.check_query(query)
        out, cursor, hits = [], "*", None
        while len(out) < max_records:
            body = self.c.get("search", query=query, format="json", pageSize=min(page_size, 1000),
                              cursorMark=cursor, **params)
            if not body:
                break
            if hits is None:
                hits = body.get("hitCount")
            res = body.get("resultList", {}).get("result", [])
            out += res
            nxt = body.get("nextCursorMark")
            if not res or not nxt or nxt == cursor:
                break
            cursor = nxt
        meta = {"query": query, "hit_count": hits, "n_returned": len(out),
                "max_records": max_records,
                "truncated": bool(hits is not None and len(out) < hits),
                "note": (f"{len(out)} of {hits} hits were pulled; any proportion over these rows is a "
                         f"proportion over Europe PMC's relevance ordering, not over the literature"
                         if hits is not None and len(out) < hits else None)}
        self.last_meta = meta
        return out, meta

    def search(self, query, page_size=100, max_records=2000, check_fields=True, **params):
        """The rows only. The same meta is left in `last_meta`; read `last_meta["truncated"]`."""
        rows, _ = self.search_meta(query, page_size=page_size, max_records=max_records,
                                   check_fields=check_fields, **params)
        return rows

    def count(self, query, check_fields=True, **params):
        if check_fields:
            self.check_query(query)
        body = self.c.get("search", query=query, format="json", pageSize=1, **params)
        # `(body or {}).get("hitCount", 0)` turned a 204, a 404 or a body without the field into
        # "nothing has been published" -- the dangerous direction this client is already documented
        # for, now reachable without even a typo. A real zero is a real zero: Europe PMC answers a
        # query that matches nothing with `hitCount: 0`.
        n = (body or {}).get("hitCount") if isinstance(body, dict) else None
        if not isinstance(n, int):
            raise RuntimeError(
                f"Europe PMC returned no readable hitCount ({n!r}) for query={query!r}: that is a "
                f"request that could not be counted, not a count of zero")
        self.last_meta = {"query": query, "hit_count": n, "n_returned": 0, "truncated": False}
        return n

    def provenance(self):
        return self.c.provenance()
