"""STRING protein-protein association network client (https://string-db.org).

**A STRING edge is an *association*, not a measured physical interaction.** The headline `score` is a
combined confidence built from seven evidence channels, and they are not interchangeable:

  ``nscore``  neighbourhood  — conserved gene neighbourhood in prokaryotic genomes (transferred)
  ``fscore``  fusion         — gene-fusion events in other genomes (transferred)
  ``pscore``  co-occurrence  — phylogenetic co-occurrence of the two genes across species (transferred)
  ``ascore``  co-expression  — correlated mRNA abundance; correlation, not mechanism
  ``escore``  experiments    — curated experimental interaction evidence (IMEx/BioGRID etc.)
  ``dscore``  databases      — curated pathway/complex membership (KEGG, Reactome, ...)
  ``tscore``  text-mining    — co-mention statistics over abstracts and full text

Only ``escore`` and ``dscore`` are backed by curated evidence that someone asserted the association.
``tscore`` is **text-mining and is therefore circular with literature effort**: a pair of
much-studied proteins co-occurs in many abstracts, so its text-mining score is high because the
proteins are popular, not because the association is better supported. This matters a great deal in
this project, where several briefs use literature volume (Europe PMC hit counts, ChEMBL record
counts) as the *confounder* they are trying to adjust for. Using the combined `score` as a
"biological" network while also conditioning on literature effort double-counts the same signal and
will make a reviewer reject the brief. Use :meth:`degree` with ``channels=("escore", "dscore")`` to
get a text-mining-free network, and say in the brief which channels you kept.

Three further traps, all verified live against the API on 2026-10-17:

1. **Multiple identifiers must be joined with a carriage return (``%0d``), not a comma.** A
   comma-joined ``identifiers`` list is answered with HTTP 404 (this wrapper's HTTP layer turns that
   into ``None``), so a caller that "just used a comma" silently gets no network at all. This client
   always joins with ``\\r``.
2. **With a single identifier STRING pads the network with ~10 inferred partners.** ``network(["TP53"])``
   returns 21 edges over 11 nodes, most of which do not touch TP53; ``add_nodes=0`` on the same call
   returns ``[]``. The padded partners are STRING's own high-confidence picks, which are themselves
   biased toward well-studied proteins. :meth:`degree` therefore defaults to ``add_nodes=0`` so a
   degree is a degree *within the node set you asked about*, while :meth:`network` leaves STRING's
   default in place.
3. **An unrecognised URL parameter is ignored and the unfiltered set comes back with HTTP 200** — the
   same failure mode that has already produced a wrong result in this repo from ChEMBL. Every filter
   this client sends (``required_score``, ``limit``) is asserted against what came back.

Identifier resolution is lossy and the loss is silent: ``get_string_ids`` simply omits an identifier
it cannot map (and answers 404 when it can map none of them). :meth:`resolve` reports the
unmapped ones as an explicit count, because this project requires identifier-mapping failures to be
reported rather than dropped.

Species note: STRING resolves a species request to its own reference strain. ``species=5693``
(*Trypanosoma cruzi*) comes back with STRING ids under taxon ``353153`` (strain CL Brener). That is
STRING's mapping, not an error, so it is reported in ``resolved_taxa`` / ``last_taxon`` rather than
raised on.

**The curated channels are far thinner for a neglected-disease pathogen than for human, and this is
the single most important thing to know before using STRING in this project.** Measured 2026-10-17:
of the top 200 STRING partners of human TP53, all 200 clear a curated-only (escore+dscore)
confidence of 0.4; of the 87 partners STRING offers for *T. cruzi* cruzipain, only 7 do, and the
top-ranked ones have ``escore == 0`` with the combined score consisting almost entirely of
text-mining. So for *T. cruzi*, *Leishmania* and the other NTD pathogens this project works on, the
STRING network as delivered is mostly a map of what has been written about together, and a
text-mining-free network is nearly empty. Neither is a free lunch: using the combined score imports
literature bias into a measurement, while excluding text-mining leaves too few edges to analyse.
Report which you did, report how many edges survived, and do not describe a text-mining-driven
network as a protein interaction network.
"""
from .http import Cached

BASE = "https://string-db.org/api"
# STRING asks API callers to identify themselves; see https://string-db.org/help/api/
CALLER_IDENTITY = "latam-autonomous-biotech"
# The seven evidence channels, in STRING's own order.
CHANNELS = ("nscore", "fscore", "pscore", "ascore", "escore", "dscore", "tscore")
# Channels backed by curated evidence rather than correlation, transfer or co-mention.
CURATED_CHANNELS = ("escore", "dscore")
# STRING's random-expectation prior, removed before channels are combined and added back after.
# https://string-db.org/help/faq/#how-are-the-scores-computed
PRIOR = 0.041


def combine_channels(edge, channels=CURATED_CHANNELS):
    """Recombine a subset of evidence channels into a confidence score, by STRING's own formula.

    STRING corrects each channel for the random expectation `PRIOR`, combines the corrected
    probabilities as a noisy-OR, then adds the prior back. Restricting the channel set can therefore
    only ever *lower* the score relative to the full combination, which is why a curated-only network
    is a subset of the combined one.

    `channels=None` returns the API's reported combined `score` unchanged.
    """
    if channels is None:
        return float(edge.get("score") or 0.0)
    prod = 1.0
    for ch in channels:
        s = float(edge.get(ch) or 0.0)
        s_corrected = max(0.0, (s - PRIOR) / (1.0 - PRIOR))
        prod *= (1.0 - s_corrected)
    return (1.0 - prod) * (1.0 - PRIOR) + PRIOR


class STRING:
    """STRING API client. All responses are disk-cached by request, so a re-run replays them.

    `truncated` is True when the most recent call hit a caller-supplied cap, so a capped result and a
    complete one are never confused.
    """

    truncated = False
    last_taxon = None          # ncbiTaxonId actually present in the last network/partners response

    def __init__(self, sleep=1.0):
        # STRING asks for no more than ~1 request/second from the REST API; the default honours that.
        self.c = Cached("string_db", BASE, sleep=sleep)

    # ---- helpers ----------------------------------------------------------
    @staticmethod
    def _ids(identifiers):
        """Join identifiers the way STRING requires: carriage return, NOT comma (a comma 404s)."""
        if isinstance(identifiers, str):
            identifiers = [identifiers]
        ids = [str(i).strip() for i in identifiers if str(i).strip()]
        if not ids:
            raise ValueError("STRING: no identifiers given")
        return "\r".join(ids)

    def _assert_required_score(self, edges, required_score, where):
        """Post-condition for `required_score`.

        STRING ignores a parameter it does not recognise and answers HTTP 200 with the *unfiltered*
        network, so a threshold that was silently dropped looks exactly like a threshold that was
        applied. `required_score` is on STRING's 0-1000 integer scale while the returned `score` is on
        0-1, which is itself an easy place to be off by 1000x.
        """
        if required_score is None or not edges:
            return
        thr = float(required_score) / 1000.0
        bad = [e.get("score") for e in edges if float(e.get("score") or 0.0) + 1e-9 < thr]
        if bad:
            raise RuntimeError(
                f"STRING filter required_score={required_score} did not hold in {where}: "
                f"{len(bad)} of {len(edges)} edges score below {thr} (e.g. {bad[:3]}). STRING drops "
                "unrecognised parameters silently, so treat this as a filter failure, not as data.")

    def _record_taxon(self, edges, species, where):
        """Record which taxon the edges actually carry, and fail if a response mixes taxa.

        STRING maps a species request onto its reference strain (5693 -> 353153 for T. cruzi), so a
        differing taxon is normal and is reported, not raised on. Edges from *several* taxa in one
        response would mean the species filter was ignored, which is a filter failure.
        """
        taxa = {str(e.get("ncbiTaxonId")) for e in edges if e.get("ncbiTaxonId") is not None}
        if len(taxa) > 1:
            raise RuntimeError(
                f"STRING species={species} did not hold in {where}: response mixes taxa {sorted(taxa)}. "
                "STRING drops unrecognised parameters silently; treat this as a filter failure.")
        self.last_taxon = int(taxa.pop()) if taxa else None
        return self.last_taxon

    # ---- network ----------------------------------------------------------
    def network(self, identifiers, species=9606, required_score=None, add_nodes=None,
                network_type=None):
        """Edges of the STRING network over `identifiers`, with every evidence subscore kept.

        Returns a list of edge dicts: `stringId_A/B`, `preferredName_A/B`, `ncbiTaxonId`, the combined
        `score` (0-1) and all seven channel subscores (see the module docstring — `tscore` is
        text-mining and circular with literature effort).

        `required_score` is STRING's **0-1000 integer** cutoff on the combined score (default 400 at
        the API). `add_nodes` left as None keeps STRING's default behaviour, which pads a
        single-identifier query with ~10 of STRING's own high-confidence partners — so
        `network(["TP53"])` is a neighbourhood, not "the edges among TP53". Pass `add_nodes=0` for
        only the edges among the identifiers you supplied. `network_type` may be "functional"
        (default) or "physical" for the physical-subnetwork variant.

        An empty network comes back as `[]`, not as an error.
        """
        body = self.c.get("json/network", identifiers=self._ids(identifiers), species=species,
                          required_score=required_score, add_nodes=add_nodes,
                          network_type=network_type, caller_identity=CALLER_IDENTITY)
        edges = body or []
        self._assert_required_score(edges, required_score, "network()")
        self._record_taxon(edges, species, "network()")
        self.truncated = False
        return edges

    def interaction_partners(self, identifier, species=9606, limit=50, required_score=None):
        """The `limit` highest-confidence partners of `identifier`, as edge dicts with all subscores.

        Unlike :meth:`network` this never pads: every edge has `identifier` as one endpoint. Because
        STRING returns partners ranked by the *combined* score, a caller who intends a curated-only
        analysis should ask for more partners than needed and re-rank with
        :func:`combine_channels`, since the top-50 by combined score is not the top-50 by `escore`.

        `truncated` is set when exactly `limit` partners came back, i.e. there may be more.
        """
        body = self.c.get("json/interaction_partners", identifiers=self._ids(identifier),
                          species=species, limit=limit, required_score=required_score,
                          caller_identity=CALLER_IDENTITY)
        edges = body or []
        if limit is not None and len(edges) > limit:
            raise RuntimeError(
                f"STRING filter limit={limit} did not hold in interaction_partners(): got "
                f"{len(edges)} edges. STRING drops unrecognised parameters silently; treat this as a "
                "filter failure, not as data.")
        self._assert_required_score(edges, required_score, "interaction_partners()")
        self._record_taxon(edges, species, "interaction_partners()")
        self.truncated = limit is not None and len(edges) == limit
        return edges

    # ---- identifier resolution -------------------------------------------
    def resolve(self, identifiers, species=9606, batch=100):
        """Map input identifiers onto STRING ids, reporting the failures as a count.

        STRING's `get_string_ids` **omits** an identifier it cannot map and answers HTTP 404 when it
        can map none of them, so mapping loss is invisible unless you count it. That count is a number
        this project requires every brief to report in `limitations`.

        Returns a dict::

            {"mapping":      {input identifier: STRING id},
             "preferred":    {input identifier: STRING preferred name},
             "records":      {input identifier: full STRING record},
             "unresolved":   [input identifiers with no STRING id],
             "n_input":      int,   "n_resolved": int,   "n_unresolved": int,
             "unresolved_fraction": float,
             "resolved_taxa": {taxon id: n identifiers}}   # STRING may answer with a strain taxon

        Ambiguous input is resolved by STRING to one best hit per query item; `records` keeps the
        annotation so a caller can check the hit is the protein they meant.
        """
        if isinstance(identifiers, str):
            identifiers = [identifiers]
        wanted = [str(i).strip() for i in identifiers if str(i).strip()]
        mapping, preferred, records, taxa = {}, {}, {}, {}
        for i in range(0, len(wanted), max(1, batch)):
            chunk = wanted[i:i + max(1, batch)]
            body = self.c.get("json/get_string_ids", identifiers=self._ids(chunk), species=species,
                              caller_identity=CALLER_IDENTITY)
            for rec in (body or []):
                # queryIndex is the position within THIS chunk's identifier list.
                qi = rec.get("queryIndex")
                key = rec.get("queryItem")
                if key is None and isinstance(qi, int) and 0 <= qi < len(chunk):
                    key = chunk[qi]
                if key is None or key in mapping:
                    continue
                mapping[key] = rec.get("stringId")
                preferred[key] = rec.get("preferredName")
                records[key] = rec
                t = str(rec.get("ncbiTaxonId"))
                taxa[t] = taxa.get(t, 0) + 1
        unresolved = [w for w in wanted if w not in mapping]
        return {"mapping": mapping, "preferred": preferred, "records": records,
                "unresolved": unresolved, "n_input": len(wanted), "n_resolved": len(mapping),
                "n_unresolved": len(unresolved),
                "unresolved_fraction": (len(unresolved) / len(wanted)) if wanted else 0.0,
                "resolved_taxa": taxa}

    # ---- degree -----------------------------------------------------------
    def degree(self, identifiers, species=9606, channels=CURATED_CHANNELS, min_score=0.4,
               add_nodes=0, by_preferred_name=True):
        """Node -> degree, counting an edge only if the *named evidence channels* clear `min_score`.

        **Why this option exists.** The default STRING `score` folds text-mining (`tscore`) into the
        confidence, and text-mining co-mention counts rise with how much a protein has been studied.
        Any brief that treats network degree as a biological property while separately adjusting for
        literature effort is then regressing a variable on a transform of itself. Passing
        ``channels=("escore", "dscore")`` — the default here — keeps only curated experimental and
        database evidence, giving a degree that is not a function of publication volume. Pass
        ``channels=None`` to use the API's combined score instead, and report which you used.

        Because :func:`combine_channels` is a noisy-OR over channels, a channel subset can only lower
        an edge's score, so the curated-only degree of a node is always <= its combined-score degree
        at the same `min_score`. That inequality is the point of the filter.

        `add_nodes` defaults to 0 so the degrees are counted *within the node set you asked about*:
        STRING otherwise pads a single-identifier query with ~10 partners of its own choosing, which
        are themselves biased toward well-studied proteins. A degree here is a degree in a
        STRING-derived association subnetwork, not a count of measured interactions, and it is bounded
        by the query set — it is not the protein's global STRING degree (use
        :meth:`interaction_partners` with a large `limit` for that).

        Returns a dict with a 0 entry for every node present in the network, so a node with no
        surviving edge is reported as degree 0 rather than missing.

        The API's own default cutoff (`required_score=400`) applies to the **combined** score, so a
        `min_score` below 0.4 would otherwise silently miss edges whose curated score clears
        `min_score` while their combined score does not. `required_score` is therefore pushed down to
        `min_score`; because a channel subset can only lower a score, no qualifying edge is lost.
        """
        edges = self.network(identifiers, species=species, add_nodes=add_nodes,
                             required_score=int(round(float(min_score) * 1000)))
        key_a, key_b = ("preferredName_A", "preferredName_B") if by_preferred_name else ("stringId_A", "stringId_B")
        neighbours = {}
        for e in edges:
            a, b = e.get(key_a), e.get(key_b)
            if a is None or b is None:
                continue
            neighbours.setdefault(a, set())
            neighbours.setdefault(b, set())
        for e in edges:
            a, b = e.get(key_a), e.get(key_b)
            if a is None or b is None or a == b:
                continue
            if combine_channels(e, channels) >= min_score:
                neighbours[a].add(b)
                neighbours[b].add(a)
        return {n: len(v) for n, v in neighbours.items()}

    def provenance(self):
        return self.c.provenance()
