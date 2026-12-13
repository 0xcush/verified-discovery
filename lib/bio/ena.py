"""ENA Portal API client (European Nucleotide Archive, https://www.ebi.ac.uk/ena/portal/api).

**What an ENA count is a count of.** Every number this client returns is a count of *records that
were submitted to a public sequence archive*, not a count of sequencing that happened. Submission
practice differs enormously by country, by institution and by era: a national laboratory with a
bioinformatics core and a journal-mandated deposit policy submits; a surveillance programme that
sequenced the same number of isolates and reported them only in a national bulletin does not. Much
of the Latin American record is also dominated by a handful of large consortium projects (SARS-CoV-2
genomic surveillance above all), so a country total can move by five figures because one project
deposited. **Absence of records is not absence of sequencing activity**, and a record count divided
by population or by disease burden measures *archive participation*, not capacity. A brief using
these numbers must name that denominator explicitly, and should prefer within-country change over
time (where submission practice is at least partly held constant) over cross-country level
comparisons. Records are also submitter-attributed: `country` describes where the *sample* was
collected, which is not where it was sequenced or analysed, so these counts cannot by themselves
separate local sequencing capacity from sample export.

Traps verified live against the API on 2026-10-17:

1. **`country` is free text of the form ``country:region``, and it is messy.** Real values include
   ``"Brazil:Brazil"`` and ``"Brazil: Brazil"`` in the same result set. :meth:`normalise_country`
   takes the part before the first colon and strips whitespace; :meth:`search` adds the normalised
   value as `country` and keeps the submitted string as `country_raw`. Never group on the raw value.
2. **``tax_tree(<taxid>)`` is the whole subtree, ``tax_eq(<taxid>)`` is that taxon alone.** For
   *Trypanosoma cruzi* (5693) from Brazil, `read_run` records are 316 under `tax_tree` and 232 under
   `tax_eq` — the 84 difference is subspecies and strain records (T. cruzi marinkellei, Dm28c, ...).
   A brief that says "T. cruzi" and queries `tax_tree` is counting every strain beneath it, which may
   be what you want; say which you used.
3. **A field is valid only for some result types, and the failure is an HTTP 500.** `country` is not
   a field on ``result=study`` and the API answers ``HTTP 500 {"message":"Unknown search field:country"}``
   — which the shared HTTP layer, reasonably, treats as a transient server error and retries five
   times before raising something uninformative. This client validates every field named in `query`
   and in `fields` against ``/returnFields`` for that result type first and raises a clear error
   naming the field, the result type and a suggested alternative. For geography, use `sample`,
   `read_run`, `read_study` or `analysis`.
4. **An unrecognised URL parameter is ignored and the unfiltered set comes back with HTTP 200.**
   ``count?result=sample&query=country="Brazil"&zzzbogus=x`` returns the same 227,711 as without the
   bogus parameter — so a mistyped filter name looks like a successful query over the whole archive
   (55.8 million samples). Any `country` filter sent is therefore asserted against the values that
   came back.
5. ``/count`` returns the number as a **JSON string** (``{"count":"316"}``); it is cast here.

All 26 names in the project's `LATAM_COUNTRIES` list resolve in ENA's `country` vocabulary with
positive sample counts, so no country-name remapping is needed for this region (checked 2026-10-17).
"""
import re
from .http import Cached
from .trials import LATAM_COUNTRIES

BASE = "https://www.ebi.ac.uk/ena/portal/api"

# Result types the Portal API serves (from its own 400 message on an invalid result).
RESULTS = ("analysis", "assembly", "coding", "noncoding", "sequence", "read_experiment", "read_run",
           "sample", "analysis_study", "read_study", "study", "taxon", "tls_set", "tsa_set", "wgs_set")
# Result types that carry the sample-geography fields, i.e. the ones usable for regional questions.
GEO_RESULTS = ("sample", "read_run", "read_study", "analysis", "read_experiment")
# Query functions rather than fields; they are not listed by /returnFields so they bypass validation.
QUERY_FUNCTIONS = ("tax_tree", "tax_eq", "tax_name", "geo_box", "geo_circle")
# Fields the API accepts but /returnFields does NOT list. `accession` is a generic alias for whichever
# accession the result type is keyed on (SRR... for read_run, SAMN... for sample, PRJDB... for study,
# ERZ... for analysis) and works on every result type tested, yet appears in no returnFields listing.
# Validating strictly against /returnFields therefore rejects a field that works; these are allowed.
IMPLICIT_FIELDS = ("accession",)


class ENA:
    """ENA Portal API client. Responses are disk-cached by request, so a re-run replays them.

    `truncated` is True when the most recent :meth:`search` returned exactly as many rows as the cap
    allowed, i.e. there may be more. Read the module docstring before putting any of these numbers in
    a brief: they count archive submissions, not sequencing.
    """

    truncated = False

    def __init__(self, sleep=0.2):
        self.c = Cached("ena", BASE, sleep=sleep)
        self._fields = {}

    # ---- country normalisation -------------------------------------------
    @staticmethod
    def normalise_country(value):
        """ENA `country` is free text ``country:region``; return the country part, stripped.

        ``"Brazil:Brazil"``, ``"Brazil: Brazil"`` and ``"Brazil"`` all give ``"Brazil"``. Returns None
        for a missing or empty value, which is itself common and must be counted, not dropped.
        """
        if value is None:
            return None
        head = str(value).split(":", 1)[0].strip()
        return head or None

    # ---- field validation -------------------------------------------------
    def return_fields(self, result):
        """The valid field names for a result type, from ``/returnFields`` (cached in-process).

        **The listing is incomplete**: `accession` is accepted by `/search` on every result type tested
        and returns that type's own accession, but appears in no `/returnFields` response. See
        `IMPLICIT_FIELDS`. Raises on an unknown result type rather than letting the API's 400 surface.
        """
        if result not in RESULTS:
            raise ValueError(f"ENA: unknown result type {result!r}. Valid: {', '.join(RESULTS)}")
        if result not in self._fields:
            body = self.c.get("returnFields", result=result, format="json") or []
            self._fields[result] = [f.get("columnId") for f in body if f.get("columnId")]
        return list(self._fields[result])

    @staticmethod
    def query_fields(query):
        """Field names a Portal query string filters on, e.g. ``country="Brazil" AND tax_tree(5693)``
        -> ``["country"]``. Quoted values are stripped first so a value containing ``=`` or a field
        name cannot be mistaken for a field, and `QUERY_FUNCTIONS` are excluded."""
        if not query:
            return []
        stripped = re.sub(r'"[^"]*"', '""', str(query))
        names = re.findall(r"([A-Za-z_][A-Za-z0-9_]*)\s*(?:!=|>=|<=|=|>|<)", stripped)
        out = []
        for n in names:
            if n.lower() in QUERY_FUNCTIONS or n.lower() in out:
                continue
            out.append(n.lower())
        return out

    def validate(self, result, query=None, fields=None):
        """Check every field named in `query` and `fields` exists for `result`; raise clearly if not.

        This exists because the API's answer to a field that is valid elsewhere but not here is an
        HTTP 500 (`country` on ``result=study``), which the retrying HTTP layer turns into a
        five-attempt stall and then an error that names neither the field nor the fix.
        """
        valid = set(self.return_fields(result)) | set(IMPLICIT_FIELDS)
        named = list(self.query_fields(query)) + [f.strip() for f in (fields or []) if f.strip()]
        bad = [f for f in dict.fromkeys(named) if f not in valid]
        if bad:
            alt = [r for r in GEO_RESULTS
                   if r != result and all(f in set(self.return_fields(r)) for f in bad)]
            hint = (f" Field(s) {bad} are valid on result={alt[0]!r}" + (f" (also {alt[1:]})" if len(alt) > 1 else "")
                    + ", so query that result type instead.") if alt else ""
            raise ValueError(
                f"ENA: field(s) {bad} are not valid for result={result!r} "
                f"({len(valid)} valid fields, e.g. {sorted(valid)[:6]}). The Portal API answers an "
                f"HTTP 500 'Unknown search field' for this, not a useful error, so it is caught here."
                + hint)
        return True

    # ---- counts -----------------------------------------------------------
    def count(self, result, query):
        """Number of `result` records matching `query`. ``/count`` returns a string; it is cast here.

        This is a count of records submitted to the archive, not of sequencing performed — see the
        module docstring and name that denominator in the brief.
        """
        self.validate(result, query=query)
        body = self.c.get("count", result=result, query=query, format="json")
        if not body or "count" not in body:
            raise RuntimeError(f"ENA count returned no count for result={result!r} query={query!r}: {body!r}")
        return int(body["count"])

    @staticmethod
    def taxon_clause(taxon, tax_exact=False):
        """``tax_eq(<taxid>)`` for the exact taxon, ``tax_tree(<taxid>)`` for the whole subtree.

        The difference is not cosmetic: Brazil + *T. cruzi* `read_run` is 232 with `tax_eq` and 316
        with `tax_tree`, the extra records being subspecies and named strains.
        """
        return f"{'tax_eq' if tax_exact else 'tax_tree'}({int(taxon)})"

    def count_by_country(self, result="read_run", countries=None, taxon=None, tax_exact=False,
                         extra=None, verify=True):
        """Record counts per country — the primitive that makes regional archive participation
        measurable.

        Defaults to the project's `LATAM_COUNTRIES` (imported from `bio.trials`, not retyped).
        `taxon` adds a taxonomic restriction via :meth:`taxon_clause` (`tax_exact=True` for that taxon
        only, default False for the whole subtree). `extra` is appended verbatim as a further
        ``AND``-ed clause, e.g. ``'first_public>=2020-01-01'``.

        `verify=True` (default) also fetches one matching record per non-empty country and asserts its
        normalised `country` equals the country asked for. The API ignores an unrecognised parameter
        and returns the *unfiltered* archive with HTTP 200 — 55.8 million samples look just like a
        successful query — so the filter is checked rather than trusted. Verification is skipped for a
        result type that has no `country` field.

        Returns ``{country: int}``. Counts do not overlap across countries (one record carries one
        `country` value), but a country's records may be dominated by one submitted project; see the
        module docstring.
        """
        countries = list(countries or LATAM_COUNTRIES)
        clauses_tail = ([self.taxon_clause(taxon, tax_exact)] if taxon is not None else []) + \
                       ([str(extra)] if extra else [])
        can_verify = verify and "country" in self.return_fields(result)
        out = {}
        for c in countries:
            query = " AND ".join([f'country="{c}"'] + clauses_tail)
            n = self.count(result, query)
            if can_verify and n > 0:
                rows = self.search(result, query, ["country"], limit=1, normalise=True)
                self.truncated = False      # the one-row probe is not a truncated pull of this method
                got = [r.get("country") for r in rows]
                if got and got[0] != c:
                    raise RuntimeError(
                        f"ENA filter country={c!r} did not hold for result={result!r}: a matching "
                        f"record reports country={got[0]!r} (raw {rows[0].get('country_raw')!r}). The "
                        "Portal API drops unrecognised parameters silently, so treat this as a filter "
                        "failure, not as data.")
            out[c] = n
        return out

    # ---- search -----------------------------------------------------------
    def search(self, result, query, fields, limit=1000, offset=0, normalise=True):
        """Rows matching `query`, as a list of dicts over `fields`.

        With `normalise=True` (default) a returned `country` is replaced by
        :meth:`normalise_country` of it and the submitted string is kept as `country_raw`, because the
        raw field is free text of the form ``country:region`` and grouping on it splits ``"Brazil"``
        across at least ``"Brazil:Brazil"`` and ``"Brazil: Brazil"``.

        `limit` caps the rows the API returns (``limit=0`` means no limit at the API — use it
        deliberately). `truncated` is set when exactly `limit` rows came back, so a capped pull is
        never reported as a complete one. An empty result is ``[]``, not an error.

        A `country="X"` clause in `query` is asserted against the normalised values returned, for the
        same reason as in :meth:`count_by_country`.
        """
        fields = [f.strip() for f in ([fields] if isinstance(fields, str) else list(fields)) if str(f).strip()]
        self.validate(result, query=query, fields=fields)
        body = self.c.get("search", result=result, query=query, fields=",".join(fields),
                          limit=limit, offset=offset or None, format="json")
        rows = body or []
        self.truncated = bool(limit) and len(rows) >= limit
        if normalise and "country" in fields:
            for r in rows:
                r["country_raw"] = r.get("country")
                r["country"] = self.normalise_country(r.get("country"))
            # Only assert when the query pins exactly one country; `country="A" OR country="B"` is a
            # legitimate query whose rows may hold either value.
            wanted = {m.strip() for m in re.findall(r'country\s*=\s*"([^"]*)"', str(query))}
            if len(wanted) == 1:
                want = wanted.pop()
                bad = [r.get("country_raw") for r in rows if r.get("country") != want]
                if bad:
                    raise RuntimeError(
                        f"ENA filter country={want!r} did not hold in search(): {len(bad)} of "
                        f"{len(rows)} rows report a different country (e.g. {bad[:3]}). The Portal API "
                        "drops unrecognised parameters silently; treat this as a filter failure.")
        return rows

    def provenance(self):
        return self.c.provenance()
