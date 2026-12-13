"""WHO Global Health Observatory (OData) — burden and health-system indicators for triangulation.

Trap, measured on 2026-10-17: **an unknown indicator code returns an empty observation list, not an
error.** `data("WHOSIS_000001", SpatialDim="BRA")` gives 72 observations and
`data("NOT_AN_INDICATOR", SpatialDim="BRA")` gives 0 — the URL path simply 404s and the client maps a
404 to None, which becomes `[]`. For a burden indicator that a country may genuinely not report, zero
observations is a plausible answer, so a mistyped or retired code reads as an absence of data about
that country. `data()` therefore checks the code against the service's own indicator list first.

A misspelled *filter* field is refused — `SpatialDimX eq 'BRA'` is HTTP 400 — so only the code needs
guarding.
""" 
from .http import Cached


class GHO:
    def __init__(self, sleep=0.1):
        self.c = Cached("who_gho", "https://ghoapi.azureedge.net/api", sleep=sleep)
        self._codes = None

    def indicators(self, contains=None):
        body = self.c.get("Indicator")
        vals = (body or {}).get("value", [])
        if contains:
            c = contains.lower()
            vals = [v for v in vals if c in (v.get("IndicatorName") or "").lower()]
        return vals

    def codes(self):
        """Every indicator code the service publishes. One cached call, reused by every lookup."""
        if self._codes is None:
            self._codes = {v.get("IndicatorCode") for v in self.indicators() if v.get("IndicatorCode")}
        return self._codes

    def data(self, indicator_code, check_code=True, **filters):
        """Observations for an indicator; filters like SpatialDim='BRA', TimeDim=2020.

        An unknown code raises rather than returning an empty list, because zero observations is a
        plausible answer for a real indicator a country does not report, and the two must not look the
        same. Pass `check_code=False` to skip the lookup.
        """
        if check_code and indicator_code not in self.codes():
            near = sorted(c for c in self.codes()
                          if c.startswith(str(indicator_code)[:6]))[:5]
            raise ValueError(
                f"WHO GHO has no indicator {indicator_code!r}. It would return an empty observation "
                f"list, which reads as 'this country does not report it' rather than as a wrong code. "
                f"Codes starting the same way: {near}")
        # A string value is quoted for OData with doubled single quotes, which is how OData escapes them.
        def lit(v):
            return "'" + str(v).replace("'", "''") + "'" if isinstance(v, str) else str(v)

        q = " and ".join(f"{k} eq {lit(v)}" for k, v in filters.items())
        params = {"$filter": q} if q else {}
        body = self.c.get(indicator_code, **params)
        return (body or {}).get("value", [])

    def provenance(self):
        return self.c.provenance()
