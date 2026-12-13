"""Ensembl REST: gene lookup by symbol and comparative-genomics orthologues.

Why this client exists, and the three things a caller gets wrong without it:

1. **Options are joined with `;`, and an option name Ensembl does not recognise is silently ignored.**
   Ensembl REST documents the response format and every extra option as one semicolon-delimited query
   string, e.g. ``?content-type=application/json;format=condensed;target_species=mus_musculus``.
   `bio.http.Cached._url` builds query strings with `urlencode`, which joins with `&`, so handing these
   to it as `params` does not produce the documented URL. This module builds the option string into the
   **path** (`_opts()`) and passes no params at all; `Ensembl.last_url` exposes the exact URL requested
   so a test can assert the form.

   Measured honestly: `&` happens to work too — ``...?content-type=application/json&format=condensed&
   target_species=mus_musculus`` returned the same single mouse orthologue. The separator is therefore
   not the dangerous part. **The dangerous part is the option name.** A misspelled
   ``target_speces=mus_musculus`` is dropped without complaint and the request returns HTTP 200 with
   homologies in **209 species** — the entire unfiltered Compara set, indistinguishable from a
   successful filtered call unless you check. `orthologues()` therefore asserts the target filter
   against the species actually present in the response and raises if it did not hold.

2. **`rest.ensembl.org` serves the vertebrate division only.** `/info/species` returns 356 genomes, all
   of division ``EnsemblVertebrates``. A homology query against a non-vertebrate taxon does **not**
   error: ``/homology/symbol/homo_sapiens/TPMT?...;target_taxon=5693`` (*Trypanosoma cruzi*, the Chagas
   disease parasite) returns HTTP 200 with ``{"data":[{"id":"ENSG00000137364","homologies":[]}]}``.
   An empty list there means "this division holds no genome for that taxon", **not** "no ortholog
   exists". A brief that concluded "TPMT has no T. cruzi ortholog" from that would be wrong: protist and
   parasite comparative data lives in Ensembl Protists/Ensembl Genomes (``rest.ensembl.org`` is not it).
   `orthologues()` therefore never returns a bare list. It returns a dict carrying `homologies` plus
   `target_in_division` and `empty_reason`, so the caller must decide between the two cases explicitly.
   Note the asymmetry: a *name* outside the division fails loudly (``target_species=trypanosoma_cruzi``
   -> HTTP 400 "Can not find internal name for species"), and a taxon id NCBI has never heard of also
   fails loudly (``target_taxon=99999999`` -> HTTP 400 "Could not find a NCBITaxon with dbID"), but a
   **valid NCBI taxon id for a genome outside the division fails silently** with 200 and `[]`. That is
   the single case that reads as a biological negative and is not one.

3. **A symbol that does not resolve is HTTP 400, not 404.** `gene("NOTAREALGENE123")` gets
   ``400 {"error":"No valid lookup found for symbol ..."}``. `Cached` raises on 400, so `gene()` catches
   that one status and returns None; a 400 is not cached, so repeated misses cost a live call each.

Rate limiting: Ensembl advertises 55,000 requests/hour via `X-RateLimit-*` and answers an overrun with
HTTP 429 + `Retry-After`. `Cached` already retries 429/500/502/503/504 with exponential backoff; the
transient 503s this endpoint emits under load are absorbed the same way. `sleep` defaults to 0.2 s.
"""
import urllib.parse

from .http import Cached

BASE = "https://rest.ensembl.org"
# Every genome served by rest.ensembl.org is in this division (verified: /info/species -> 356 genomes,
# one distinct division). Non-vertebrates require Ensembl Genomes, a different REST service.
SUPPORTED_DIVISIONS = ("EnsemblVertebrates",)
JSON = "content-type=application/json"


class Ensembl:
    """Gene lookup and orthologue retrieval against the Ensembl vertebrate REST division."""

    def __init__(self, sleep=0.2):
        self.c = Cached("ensembl", BASE, sleep=sleep)
        self.last_url = None        # exact URL of the most recent request built by this client
        self._species_cache = None

    # ---- URL construction (trap 1) ---------------------------------------
    @staticmethod
    def _opts(path, **opts):
        """Append `content-type=application/json` plus `opts` to `path`, joined with `;`.

        Built into the path on purpose: handing these to `Cached` as `params` would join them with `&`.
        `None` values are dropped. Returns e.g.
        ``lookup/symbol/homo_sapiens/BRCA2?content-type=application/json;format=condensed``.
        """
        extra = [f"{k}={urllib.parse.quote(str(v), safe='')}" for k, v in opts.items() if v is not None]
        return f"{path.lstrip('/')}?" + ";".join([JSON] + extra)

    def _request(self, path, method="GET", body=None, allow_400=False):
        self.last_url = self.c._url(path, None)
        try:
            return self.c.request(path, None, method=method, body=body)
        except RuntimeError as e:
            # Ensembl reports an unresolvable identifier with HTTP 400, not 404; Cached raises on it.
            if allow_400 and "-> HTTP 400" in str(e):
                return None
            raise

    # ---- species / division metadata -------------------------------------
    def species(self):
        """All genomes this REST service serves: list of dicts with name, taxon_id, division, aliases."""
        if self._species_cache is None:
            body = self._request(self._opts("info/species")) or {}
            recs = body.get("species", [])
            bad = sorted({r.get("division") for r in recs} - set(SUPPORTED_DIVISIONS))
            if bad:
                raise RuntimeError(
                    f"rest.ensembl.org returned divisions {bad} not in SUPPORTED_DIVISIONS "
                    f"{SUPPORTED_DIVISIONS}; the division note in orthologues() is now wrong and must "
                    "be updated rather than silently reported to a caller.")
            self._species_cache = recs
        return self._species_cache

    def in_division(self, target_species=None, target_taxon=None):
        """Is this target genome served here? Returns (bool, matched_species_name_or_None).

        Checks `name`, `display_name`, `taxon_id` and the alias list, which is where Ensembl puts
        common names and the taxon id as a string.
        """
        recs = self.species()
        if target_taxon is not None:
            t = str(target_taxon).strip()
            for r in recs:
                if str(r.get("taxon_id")) == t:
                    return True, r.get("name")
            return False, None
        if target_species is not None:
            s = str(target_species).strip().lower().replace(" ", "_")
            for r in recs:
                keys = {str(r.get("name", "")).lower(), str(r.get("display_name", "")).lower(),
                        str(r.get("common_name") or "").lower()}
                keys |= {str(a).lower().replace(" ", "_") for a in (r.get("aliases") or [])}
                if s in keys:
                    return True, r.get("name")
            return False, None
        return True, None       # no target restriction: the whole division is in scope

    def release(self):
        """Ensembl release number of the served genomes (for `data.datasets` version strings)."""
        rels = {r.get("release") for r in self.species() if r.get("release") is not None}
        return sorted(rels)[-1] if rels else None

    # ---- gene lookup -----------------------------------------------------
    def gene(self, symbol, species="homo_sapiens"):
        """Gene record for a symbol, or None if the symbol does not resolve.

        Ground truth: ``gene("BRCA2")["id"] == "ENSG00000139618"``. Keys include id, display_name,
        description, biotype, seq_region_name, start, end, strand, assembly_name.
        """
        path = self._opts(f"lookup/symbol/{urllib.parse.quote(species)}/{urllib.parse.quote(str(symbol))}")
        rec = self._request(path, allow_400=True)
        if not rec or not rec.get("id"):
            return None
        return rec

    def genes(self, symbols, species="homo_sapiens", batch=200):
        """Batch symbol lookup via POST `/lookup/symbol/<species>`.

        Returns ``{"genes": {symbol: record}, "unmapped": [symbol, ...], "n_unmapped": int,
        "n_requested": int}``. Identifier mapping is lossy and this project requires the failure count
        to be reported, so unmapped symbols are returned as data, never dropped.

        Ensembl answers the POST with a dict keyed by the symbols it resolved and simply omits the rest;
        it does not error on a batch containing a bad symbol. The POST is also the endpoint that emits
        transient HTTP 500s under load (retried by `Cached`).
        """
        syms = [str(s).strip() for s in symbols if str(s).strip()]
        out = {}
        path = self._opts(f"lookup/symbol/{urllib.parse.quote(species)}")
        for i in range(0, len(syms), max(1, batch)):
            chunk = syms[i:i + max(1, batch)]
            body = self._request(path, method="POST", body={"symbols": chunk}) or {}
            for sym, rec in body.items():
                if isinstance(rec, dict) and rec.get("id"):
                    out[sym] = rec
        # Post-condition: the species filter is in the path, so every record must carry it back.
        wrong = sorted({r.get("species") for s, r in out.items()
                        if str(r.get("species", "")).lower() != species.lower()})
        if wrong:
            raise RuntimeError(f"Ensembl genes(species={species!r}) returned records for {wrong}; "
                               "the species path segment did not constrain the result.")
        unmapped = [s for s in syms if s not in out]
        return {"genes": out, "unmapped": unmapped, "n_unmapped": len(unmapped), "n_requested": len(syms)}

    # ---- orthologues (trap 2) --------------------------------------------
    def orthologues(self, symbol, target_species=None, target_taxon=None, species="homo_sapiens",
                    condensed=True):
        """Orthologues of `symbol` from Ensembl Compara, as a **structured** result, never a bare list.

        Returns::

            {"symbol", "species", "gene_id", "homologies": [...], "n_homologies": int,
             "target_species", "target_taxon", "target_in_division": True|False|None,
             "matched_species": str|None, "division": "EnsemblVertebrates",
             "supported_divisions": (...), "empty_reason": None|str, "note": str}

        `empty_reason` is the point of this method. It is one of:

        * ``None`` — homologies were returned.
        * ``"symbol_not_found"`` — the query symbol did not resolve in `species`.
        * ``"target_not_in_division"`` — **the answer is "unknown", not "no ortholog".** The target
          genome is not served by `rest.ensembl.org`, which carries only ``EnsemblVertebrates``.
          Verified: ``target_taxon=5693`` (*Trypanosoma cruzi*) returns HTTP 200 with
          ``"homologies": []``, because there is no T. cruzi genome in this division at all — not
          because human TPMT lacks a trypanosomatid homologue. Protist, fungal, plant and bacterial
          comparative data is in Ensembl Genomes / Ensembl Protists, a separate REST service. A caller
          must not report absence of orthology from this reason; a brief doing so would be publishing a
          coverage gap as a biological finding.
        * ``"no_ortholog_in_division"`` — the target genome *is* served and Compara still found nothing,
          which is a real (if method-dependent) negative result for the Compara pipeline.

        Note the asymmetry a caller would otherwise hit: an out-of-division *species name* raises
        (HTTP 400, "Can not find internal name for species 'trypanosoma_cruzi'"), while an
        out-of-division *taxon id* returns 200 and an empty list.

        `condensed=True` uses ``format=condensed``, which returns ids and homology types without
        alignments — far smaller, and all that is needed to count orthologues. Each homology carries
        ``type`` (e.g. ``ortholog_one2one``, ``ortholog_one2many``, ``within_species_paralog``),
        ``species``, ``id`` (target gene), ``protein_id``, ``method_link_type`` and ``taxonomy_level``.
        `type` is kept verbatim: a one-to-one orthologue and a paralogue are not interchangeable.
        """
        in_div, matched = self.in_division(target_species, target_taxon)
        res = {"symbol": symbol, "species": species, "gene_id": None, "homologies": [],
               "n_homologies": 0, "target_species": target_species, "target_taxon": target_taxon,
               "target_in_division": None if (target_species is None and target_taxon is None) else in_div,
               "matched_species": matched, "division": SUPPORTED_DIVISIONS[0],
               "supported_divisions": SUPPORTED_DIVISIONS, "empty_reason": None, "note": ""}

        path = self._opts(f"homology/symbol/{urllib.parse.quote(species)}/{urllib.parse.quote(str(symbol))}",
                          format="condensed" if condensed else None,
                          target_species=target_species, target_taxon=target_taxon)
        body = self._request(path, allow_400=True)
        if body is None:
            # Either the symbol did not resolve or the target name is unknown to this division; both are
            # HTTP 400. in_division() tells the two apart without a second guess.
            res["empty_reason"] = "target_not_in_division" if (not in_div) else "symbol_not_found"
            res["note"] = (f"Ensembl rejected the query (HTTP 400). "
                           + (f"{target_species!r} is not a genome in {SUPPORTED_DIVISIONS[0]}, so orthology "
                              "to it cannot be assessed here — this is NOT evidence of no ortholog."
                              if not in_div else
                              f"symbol {symbol!r} did not resolve in {species}."))
            return res

        data = (body or {}).get("data") or []
        if not data:
            res["empty_reason"] = "symbol_not_found"
            res["note"] = f"no homology record for symbol {symbol!r} in {species}."
            return res
        res["gene_id"] = data[0].get("id")
        homs = [h for rec in data for h in (rec.get("homologies") or [])]
        res["homologies"], res["n_homologies"] = homs, len(homs)

        # Post-condition on the target filter. Ensembl honours these, but an API that ignores an
        # unrecognised option returns the UNFILTERED set with HTTP 200, which has already cost this
        # project a wrong result, so the filter is asserted against what came back rather than assumed.
        if homs and (target_species or target_taxon):
            want = (str(target_species).lower().replace(" ", "_") if target_species
                    else str(matched or "").lower())
            if want:
                bad = sorted({h.get("species") for h in homs
                              if str(h.get("species", "")).lower() != want})
                if bad:
                    raise RuntimeError(
                        f"Ensembl orthologues() target filter did not hold: asked for {want!r}, got "
                        f"homologies in {bad[:5]}. Ensembl drops an option it does not recognise (and "
                        "`&`-joined options are silently not parsed), so treat this as a filter failure, "
                        "not as data.")

        if homs:
            res["note"] = (f"{len(homs)} homologies in {SUPPORTED_DIVISIONS[0]} "
                           f"(types: {sorted({h.get('type') for h in homs})}).")
        elif target_species is None and target_taxon is None:
            res["empty_reason"] = "no_ortholog_in_division"
            res["note"] = f"Compara returned no homologies for {symbol!r} across {SUPPORTED_DIVISIONS[0]}."
        elif not in_div:
            res["empty_reason"] = "target_not_in_division"
            res["note"] = (
                f"EMPTY BUT UNINFORMATIVE: target "
                f"{target_species or ('taxon ' + str(target_taxon))} is not a genome in "
                f"{SUPPORTED_DIVISIONS[0]}, the only division rest.ensembl.org serves. Ensembl returns "
                "HTTP 200 with an empty homology list for an out-of-division taxon id, so this is a "
                "coverage gap, NOT evidence that no ortholog exists. Query Ensembl Genomes/Protists, "
                "OrthoDB or TriTrypDB for non-vertebrate targets.")
        else:
            res["empty_reason"] = "no_ortholog_in_division"
            res["note"] = (f"target {matched or target_species or target_taxon} IS served in "
                           f"{SUPPORTED_DIVISIONS[0]} and Compara found no orthologue for {symbol!r}; "
                           "this is a genuine Compara negative, subject to that pipeline's method.")
        return res

    def provenance(self):
        return self.c.provenance()
