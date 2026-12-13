"""ClinicalTrials.gov API v2 client.

Trap: a study count is a count of *registrations*, not of trials conducted. Registration practice differs
by country, sponsor type and era (the ICMJE requirement took effect in 2005), so trends before ~2008 and
cross-country comparisons need that caveat stated.

Second trap, measured on 2026-10-17 against a registry of 607,349 studies: **`query.locn` is a free-text
search over location fields, and a country name is also a city name.** For the 26 Latin American and
Caribbean countries, `query.locn` returns 38,324 studies against 34,582 for the structured
`AREA[LocationCountry]` filter — 11% overall, but the bias is wildly uneven and therefore reorders the
table rather than shifting it:

    Jamaica       661 vs    81   8.16x   (Jamaica, Queens; Jamaica Plain, Boston)
    Guyana          7 vs     3   2.33x
    El Salvador   173 vs    79   2.19x
    Panama        728 vs   400   1.82x   (Panama City, Florida)
    Peru        1,938 vs 1,385   1.40x   (Peru, Indiana; Peru, Illinois)
    Mexico      7,945 vs 5,842   1.36x   (Mexico, Missouri; New Mexico)
    ... the remaining 20 countries within 7%, most of them exact

Use `by_country`, which filters on `AREA[LocationCountry]`. `query.locn` is still the right tool for a
city or an institution, and conditioning on a disease shrinks the problem — for Chagas Disease over
2008-2025 the six endemic countries return identical counts either way — but it is not a country filter
and must not be used as one.

One thing this API does right, and it is worth knowing because the opposite is the rule elsewhere here:
**a misspelled parameter is refused.** `query.locnx=Brazil` returns HTTP 400 naming the parameter, where
ChEMBL, NCBI, Ensembl and InterPro all answer 200 with the unfiltered set. No dropped-filter assertion is
needed against this service.
"""
from .http import Cached

BASE = "https://clinicaltrials.gov/api/v2"
# Country names as ClinicalTrials.gov writes them, for Latin America & the Caribbean.
LATAM_COUNTRIES = ["Mexico", "Guatemala", "Belize", "Honduras", "El Salvador", "Nicaragua", "Costa Rica",
                   "Panama", "Cuba", "Dominican Republic", "Haiti", "Jamaica", "Puerto Rico",
                   "Trinidad and Tobago", "Colombia", "Venezuela", "Guyana", "Suriname", "Ecuador",
                   "Peru", "Bolivia", "Brazil", "Paraguay", "Uruguay", "Argentina", "Chile"]


class Trials:
    def __init__(self, sleep=0.15):
        self.c = Cached("clinicaltrials", BASE, sleep=sleep)

    def count(self, **q):
        """Total studies matching a query. Params use the API's dotted names, e.g.
        query_cond='Chagas Disease', query_locn='Brazil', filter_overallStatus='COMPLETED'."""
        body = self.c.get("studies", pageSize=1, countTotal=True, **self._norm(q))
        # `(body or {}).get("totalCount", 0)` turned a request that could not be counted into "no
        # trials are registered for this". A real zero is a real zero -- the registry answers a query
        # that matches nothing with `totalCount: 0` -- so only the unreadable case is refused.
        n = body.get("totalCount") if isinstance(body, dict) else None
        if not isinstance(n, int):
            raise RuntimeError(
                f"ClinicalTrials.gov returned no readable totalCount ({n!r}) for {q!r}: that is a "
                f"request that could not be counted, not a count of zero")
        return n

    @staticmethod
    def _norm(q):
        """Allow python-friendly keys (query_cond) for the API's dotted names (query.cond)."""
        return {k.replace("_", ".", 1) if k.startswith(("query_", "filter_", "postFilter_")) else k: v
                for k, v in q.items()}

    def studies(self, max_records=5000, fields=None, **q):
        """Page through studies. `fields` limits the payload, e.g.
        ['NCTId','BriefTitle','OverallStatus','Phase','LocationCountry','LeadSponsorClass','StartDate']."""
        out, token = [], None
        q = self._norm(q)
        while len(out) < max_records:
            params = dict(q, pageSize=min(1000, max_records - len(out)))
            if fields:
                params["fields"] = "|".join(fields)
            if token:
                params["pageToken"] = token
            body = self.c.get("studies", **params)
            if not body:
                break
            out += body.get("studies", [])
            token = body.get("nextPageToken")
            if not token:
                break
        return out

    @staticmethod
    def country_filter(country, advanced=None):
        """``AREA[LocationCountry]<country>``, ANDed with any advanced filter the caller already has.

        The API takes one `filter.advanced` expression, so a caller that is already filtering on study
        type or start date has to compose rather than pass both.
        """
        expr = f"AREA[LocationCountry]{country}"
        return f"{expr} AND {advanced}" if advanced else expr

    def by_country(self, countries=None, free_text=False, **q):
        """Study counts per country for a query, on the structured country field.

        Counts overlap: a multi-country trial counts once per country, so they do not sum to a total.

        `free_text=True` reverts to `query.locn`, which is what this method used to do and which
        inflates Jamaica 8.2-fold and Mexico 1.4-fold — see the module docstring. It is kept because a
        brief that has already published free-text counts needs to be able to reproduce them, and
        because reporting both is the honest sensitivity analysis when a country is ambiguous.
        """
        adv = q.pop("filter_advanced", None)
        out = {}
        for c in (countries or LATAM_COUNTRIES):
            if free_text:
                out[c] = self.count(query_locn=c, **(dict(q, filter_advanced=adv) if adv else q))
            else:
                out[c] = self.count(filter_advanced=self.country_filter(c, adv), **q)
        return out

    def provenance(self):
        return self.c.provenance()
