"""Protein target informatics: UniProt, AlphaFold, RCSB PDB, Open Targets.

Traps: identifier mapping is lossy (report failures); AlphaFold pLDDT < 70 means low confidence and such
regions must not be treated as druggable pockets.

A caller's own page size must never become a biological number. `PDB.search_uniprot` returned the first
`rows` structures and dropped RCSB's `total_count`: measured on 2026-10-17, EGFR (P00533) has **393**
experimental entries and the default call returned 100 of them with nothing to say so, so "how many
structures exist for this target" silently became "100" for every well-studied protein. It now reports
the total and whether the answer was truncated. `UniProt.search` already did this through
`self.truncated`, and `OpenTargets.disease_targets` carries the association `count` beside its rows.

UniProt and RCSB both refuse an unknown query field with HTTP 400 — `organism_idx:5693` and
`reviewedx:true` are both refused — so no dropped-filter assertion is needed against them. That is not
true of ChEMBL, NCBI, Ensembl or InterPro.
"""
import re

from .http import Cached

PLDDT_CONFIDENT = 70.0
_LINK_NEXT = re.compile(r'<([^>]+)>\s*;\s*rel="next"')


def _next_link(link_header):
    """Extract the rel="next" URL from an RFC 5988 Link header, or None."""
    if not link_header:
        return None
    m = _LINK_NEXT.search(link_header)
    return m.group(1) if m else None


class UniProt:
    def __init__(self, sleep=0.1):
        self.c = Cached("uniprot", "https://rest.uniprot.org", sleep=sleep)
        self.truncated = False      # True if the last search() hit max_records

    def search(self, query, size=500, max_records=10_000, fields=None):
        """Lucene-style query, e.g. 'organism_id:5693 AND reviewed:true'.

        Follows UniProt cursor paging via the `Link: <...>; rel="next"` response header, so a proteome
        larger than one page is returned in full up to `max_records`. `self.truncated` reports whether the
        cap was hit, because a silently truncated proteome is the kind of thing that invalidates a brief.
        """
        out, url, params = [], "uniprotkb/search", {"query": query, "size": min(size, 500), "format": "json"}
        if fields:
            params["fields"] = ",".join(fields)
        while True:
            body = self.c.request(url, params, need_headers=True)
            params = None                     # the next-page URL already carries every parameter
            if not body:
                break
            out += body.get("results", [])
            nxt = _next_link(self.c.last_headers.get("Link") or self.c.last_headers.get("link"))
            if not nxt or len(out) >= max_records:
                break
            url = nxt
        self.truncated = len(out) >= max_records
        return out[:max_records]

    def proteome(self, proteome_id, reviewed=None, max_records=20_000, fields=None):
        """A proteome's entries. `reviewed=True` keeps Swiss-Prot only, `False` keeps TrEMBL only,
        `None` (the default) keeps both.

        `reviewed=False` used to mean the same as `None`, because the filter was built with
        `if reviewed`. Asking for the unreviewed entries and silently receiving all of them is the kind
        of answer a brief cannot detect, and for a trypanosomatid the two sets are nothing alike: the
        T. cruzi reference proteome UP000002296 holds **57** reviewed entries against a proteome of
        thousands, so `reviewed=False` and `None` differ by orders of magnitude.
        """
        q = f"proteome:{proteome_id}"
        if reviewed is True:
            q += " AND reviewed:true"
        elif reviewed is False:
            q += " AND reviewed:false"
        return self.search(q, max_records=max_records, fields=fields)

    def entry(self, accession):
        return self.c.get(f"uniprotkb/{accession}.json")

    def provenance(self):
        return self.c.provenance()


class AlphaFold:
    def __init__(self, sleep=0.1):
        self.c = Cached("alphafold", "https://alphafold.ebi.ac.uk/api", sleep=sleep)

    def prediction(self, uniprot_acc):
        """Returns list of model records (or None if no model). Each has cif/pdb URLs and global metrics."""
        return self.c.get(f"prediction/{uniprot_acc}")

    def has_model(self, uniprot_acc):
        return bool(self.prediction(uniprot_acc))

    def provenance(self):
        return self.c.provenance()


class PDB:
    def __init__(self, sleep=0.1):
        self.c = Cached("pdb", "https://data.rcsb.org/rest/v1", sleep=sleep)
        self.s = Cached("pdb_search", "https://search.rcsb.org/rcsbsearch/v2", sleep=sleep)
        self.last_search = {}

    def entry(self, pdb_id):
        return self.c.get(f"core/entry/{pdb_id}")

    def search_uniprot(self, uniprot_acc, rows=100):
        """Experimental structures linked to a UniProt accession. Returns a list of PDB IDs.

        `self.last_search` carries `{accession, n_returned, total_count, truncated}` for the most recent
        call, and `search_uniprot_meta` returns the pair directly. **Read the total before counting
        structures**: EGFR (P00533) has 393 entries and the default `rows=100` returns 100 of them.
        """
        ids, _ = self.search_uniprot_meta(uniprot_acc, rows=rows)
        return ids

    def search_uniprot_meta(self, uniprot_acc, rows=100):
        """``(pdb_ids, meta)`` — the same query, with RCSB's own total beside the page."""
        query = {"query": {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": uniprot_acc}},
            "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": rows}}}
        body = self.s.post("query", query)
        # RCSB answers an empty search with HTTP 204 and no body; that is zero structures, not an error.
        ids = [r["identifier"] for r in (body or {}).get("result_set", [])]
        total = (body or {}).get("total_count")
        # `bool(total is not None and len(ids) < total)` would have been the same fails-open shape as
        # the others found today: a body without total_count makes `truncated` False and the caller
        # believes the page is the whole answer. A page exactly as long as `rows` and no total to
        # compare it against is the ambiguous case, and it is reported as unknown rather than complete.
        if total is None:
            truncated = None if len(ids) >= rows else False
        else:
            truncated = len(ids) < total
        meta = {"accession": uniprot_acc, "n_returned": len(ids), "total_count": total, "rows": rows,
                "truncated": truncated,
                "note": (f"{len(ids)} of {total} entries returned; raise `rows` or report the total "
                         f"rather than the page" if truncated is True else
                         (f"RCSB returned no total_count and the page is full at {len(ids)} rows, so "
                          f"whether more entries exist cannot be established from this response"
                          if truncated is None else None))}
        self.last_search = meta
        return ids, meta

    def provenance(self):
        return {**self.c.provenance(), "search": self.s.provenance()}


class OpenTargets:
    """GraphQL target-disease association evidence."""

    def __init__(self, sleep=0.15):
        self.c = Cached("opentargets", "https://api.platform.opentargets.org/api/v4", sleep=sleep)

    def query(self, gql, variables=None):
        body = self.c.post("graphql", {"query": gql, "variables": variables or {}})
        errs = (body or {}).get("errors") or []
        if errs:
            first = errs[0]
            msg = first.get("message") if isinstance(first, dict) else str(first)
            raise RuntimeError(f"Open Targets GraphQL error: {msg}")
        return (body or {}).get("data")

    @staticmethod
    def _datatype_scores_dict(row):
        """Normalise GraphQL ``datatypeScores`` list to ``{datatype_id: score}``."""
        raw = row.get("datatypeScores")
        if raw is None:
            return row
        if isinstance(raw, dict):
            return row
        row["datatypeScores"] = {s["id"]: s["score"] for s in raw if s.get("id") is not None}
        return row

    def disease_targets(self, efo_id, size=50, datatypes=False):
        """Targets associated with a disease. The returned dict carries Open Targets' own `count`
        beside the rows, plus `truncated`, because a page of 50 out of several thousand associations
        is a page and not an answer about the disease.

        With ``datatypes=True``, each row's ``datatypeScores`` is a dict ``{datatype_id: score}``
        (genetic_association, literature, animal_model, …).
        """
        dt = " datatypeScores{id score}" if datatypes else ""
        gql = (f"""query($id:String!,$size:Int!){{disease(efoId:$id){{id name
          associatedTargets(page:{{index:0,size:$size}}){{count rows{{score{dt}
            target{{id approvedSymbol biotype}}}}}}}}}}""")
        d = self.query(gql, {"id": efo_id, "size": size})
        at = ((d or {}).get("disease") or {}).get("associatedTargets") or {}
        rows, count = at.get("rows") or [], at.get("count")
        if datatypes:
            at["rows"] = [self._datatype_scores_dict(dict(r)) for r in rows]
            rows = at["rows"]
        at["n_returned"] = len(rows)
        at["truncated"] = bool(count is not None and len(rows) < count)
        return d

    def target_tractability(self, ensembl_ids, batch=50):
        """Tractability assessments per Ensembl gene id, batched over ``targets(ensemblIds:)``."""
        gql = """query($ids:[String!]!){targets(ensemblIds:$ids){id tractability{modality label value}}}"""
        ids = list(dict.fromkeys(ensembl_ids))
        out = {eid: [] for eid in ids}
        for i in range(0, len(ids), max(1, batch)):
            chunk = ids[i:i + max(1, batch)]
            data = self.query(gql, {"ids": chunk}) or {}
            for t in data.get("targets") or []:
                tid = t.get("id")
                if tid in out:
                    out[tid] = t.get("tractability") or []
        return out

    def evidence_breakdown(self, efo_id, size=50):
        """Per-datatype counts of associated targets with score > 0 on the requested page.

        Returns ``n_rows``, Open Targets' association ``count``, ``truncated``, and one integer
        field per datatype id (e.g. ``genetic_association``).
        """
        d = self.disease_targets(efo_id, size=size, datatypes=True)
        at = ((d or {}).get("disease") or {}).get("associatedTargets") or {}
        rows = at.get("rows") or []
        counts = {}
        for row in rows:
            for dt_id, score in (row.get("datatypeScores") or {}).items():
                if score is not None and score > 0:
                    counts[dt_id] = counts.get(dt_id, 0) + 1
        return {
            "n_rows": len(rows),
            "count": at.get("count"),
            "truncated": at.get("truncated"),
            **counts,
        }

    def provenance(self):
        return self.c.provenance()
