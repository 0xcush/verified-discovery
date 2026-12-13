"""InterPro: protein family / domain / site annotations for a UniProt accession.

Base: ``https://www.ebi.ac.uk/interpro/api``. No key needed.

What a caller gets wrong without this module:

1. **Entry `type` is load-bearing and must not be collapsed.** InterPro entries come in types
   ``family``, ``domain``, ``homologous_superfamily``, ``repeat``, ``site``, ``conserved_site``,
   ``binding_site``, ``active_site``, ``ptm`` and ``unknown``. A *family* is a claim about the whole
   protein's evolutionary group; a *domain* is a claim about a region of it; a *homologous superfamily*
   is a structure-based grouping. Counting them together produces a "number of domains" that is not a
   number of domains. Every method here keeps `type` verbatim and none of them aggregates across types.

2. **Double counting.** InterPro *integrates* member databases (Pfam, PANTHER, CDD, PRINTS, PROSITE,
   SUPERFAMILY, CATH-Gene3D...), and several integrated entries can describe the same stretch of
   sequence at different levels of generality. Haemoglobin beta (P68871) carries five InterPro entries:
   ``IPR000971`` Globin (domain), ``IPR002337`` Hemoglobin beta-type (family), ``IPR009050``
   Globin-like superfamily, ``IPR012292`` Globin/Protoglobin (homologous_superfamily) and ``IPR050056``
   Hemoglobin and related oxygen transporters (family). That is **one** globin fold described five
   ways, not five distinct structural modules. Never report an entry count as a count of domains,
   folds or functional modules without saying which type you counted and that overlap is possible.

3. **Paging is cursor-based, not offset-based.** The response is
   ``{"count": N, "next": "<url with ?cursor=...>", "previous": ..., "results": [...]}``. There is no
   `page`/`offset` parameter to drive; you must follow the `next` URL until it is null. `count` is the
   total for the query, so a caller can check completeness against it — `entries_for_protein` does.

4. **HTTP 204 means "nothing", and conflates two different nothings.** A UniProt accession with no
   integrated InterPro entries and an accession InterPro has never heard of both answer 204 with an
   empty body (`Cached` turns that into None). So an "unmapped" count from this API is an **upper
   bound** on identifier-mapping failures: it includes genuinely un-annotated proteins. Reported as
   `n_unmapped` with that caveat in the docstring rather than presented as a mapping-failure count.

5. **An unrecognised query parameter is silently ignored.** ``?nonsense_param=zzz`` returns the full
   unfiltered set (count 5 for P68871) with HTTP 200 — the same failure mode that has already produced
   a wrong result in this repo from ChEMBL. The ``type=`` filter *is* honoured (``type=domain`` on
   P68871 returns count 1), but a misspelling of it would not be, so every filter sent here is
   asserted against what came back.
"""
from .http import Cached

BASE = "https://www.ebi.ac.uk/interpro/api"

# InterPro entry types, most-general to most-specific. `domain_architecture()` and any ordering in this
# module use this, so the output order is documented rather than whatever the cursor happened to yield.
ENTRY_TYPES = ("homologous_superfamily", "family", "domain", "repeat", "conserved_site",
               "binding_site", "active_site", "site", "ptm", "unknown")


class InterPro:
    """InterPro entries for UniProt accessions, with cursor paging and asserted filters."""

    def __init__(self, sleep=0.1):
        self.c = Cached("interpro", BASE, sleep=sleep)
        self.truncated = False      # True when the last pull hit max_records
        self.last_count = None      # `count` reported by the API for the last query
        self.last_pages = 0         # cursor pages fetched by the last pull

    @staticmethod
    def _assert_filter(records, field, wanted, where):
        """Fail loudly when an exact-match filter did not hold.

        The InterPro API **silently ignores a parameter it does not recognise** and returns the
        unfiltered set with HTTP 200 (verified: ``?nonsense_param=zzz`` on P68871 still returns all 5
        entries). A filter that was dropped is therefore invisible unless the result is checked, so it
        is checked, and a mismatch raises rather than flowing into an analysis as if it were data.
        """
        want = str(wanted).strip().lower()
        bad = [r.get(field) for r in records if str(r.get(field) or "").strip().lower() != want]
        if bad:
            raise RuntimeError(
                f"InterPro filter {field}={wanted!r} did not hold in {where}: {len(bad)} of "
                f"{len(records)} records have a different {field} (e.g. {bad[:3]}). The endpoint drops "
                "unrecognised parameters silently, so treat this as a filter failure, not as data.")

    def _page(self, path, max_records, page_size=100):
        """Follow InterPro cursor paging from `path` until `next` is null or `max_records` is reached.

        `path` may already carry a query string; `page_size` is appended with the right separator.
        Sets `self.truncated`, `self.last_count` and `self.last_pages`. Deduplicates by entry
        accession: a cursor restart or an overlapping page must not inflate a count that ends up in a
        brief.
        """
        sep = "&" if "?" in path else "?"
        url = f"{path}{sep}page_size={min(int(page_size), 200)}"
        out, seen, pages, self.truncated, self.last_count = [], set(), 0, False, None
        while url and len(out) < max_records:
            body = self.c.request(url, None)
            if not body:                    # HTTP 204 => no entries for this query
                break
            pages += 1
            if self.last_count is None:
                self.last_count = body.get("count")
            for rec in body.get("results", []):
                meta = rec.get("metadata") or {}
                acc = meta.get("accession")
                if not acc or acc in seen:
                    continue
                seen.add(acc)
                out.append({"accession": acc, "name": meta.get("name"), "type": meta.get("type"),
                            "source_database": meta.get("source_database"),
                            "member_databases": sorted((meta.get("member_databases") or {}).keys()),
                            "integrated": meta.get("integrated")})
            url = body.get("next")
        self.truncated = bool(url) and len(out) >= max_records
        self.last_pages = pages
        return out[:max_records]

    def entries_for_protein(self, accession, max_records=200, entry_type=None, page_size=100):
        """InterPro entries annotating one UniProt accession.

        Returns a list of dicts with `accession`, `name`, `type`, `source_database`,
        `member_databases` and `integrated`, ordered by `ENTRY_TYPES` then accession so the output is
        deterministic regardless of the order the cursor walked.

        `entry_type` (optional) sends the server-side ``type=`` filter and asserts it held. An empty
        list means "no InterPro entry **or** an accession InterPro does not know" — the API answers both
        with HTTP 204 (see module docstring §4). `self.truncated` reports whether `max_records` capped
        the pull; `self.last_count` is the total the API claimed for the query.

        Ground truth: ``entries_for_protein("P68871")`` (haemoglobin beta) returns 5 entries including
        ``IPR000971`` (Globin, domain) and ``IPR002337`` (Hemoglobin, beta-type, family).
        """
        acc = str(accession).strip().upper()
        path = f"entry/InterPro/protein/uniprot/{acc}/"
        if entry_type:
            path += f"?type={str(entry_type).strip().lower()}"
        recs = self._page(path, max_records=max_records, page_size=page_size)
        if entry_type and recs:
            self._assert_filter(recs, "type", entry_type,
                                f"entries_for_protein({acc}, type={entry_type})")
        # Everything under /entry/InterPro/ must be an InterPro entry, not a raw member-database hit.
        if recs:
            self._assert_filter(recs, "source_database", "interpro",
                                f"entries_for_protein({acc})")
        order = {t: i for i, t in enumerate(ENTRY_TYPES)}
        return sorted(recs, key=lambda r: (order.get(r["type"], len(order)), r["accession"]))

    def domain_architecture(self, accession, max_records=200):
        """The ``type == "domain"`` entries for one accession, ordered by InterPro accession.

        **This is not a count of structural modules.** InterPro integrates member databases, so two
        entries can describe the same region of the same protein at different levels of generality: for
        P68871, ``IPR000971`` (Globin, domain), ``IPR009050`` (Globin-like superfamily) and
        ``IPR012292`` (Globin/Protoglobin, homologous_superfamily) are three descriptions of one globin
        fold. Restricting to `type == "domain"` removes the superfamily duplicates but **cannot** remove
        overlap between two genuine domain entries, because this endpoint returns entries, not residue
        ranges — it carries no start/end coordinates to check overlap with. So:

        * report this as "n InterPro domain entries", never as "n domains";
        * if a claim depends on domains being distinct regions, you need the per-protein entry
          *locations* (a different InterPro endpoint) and must check the ranges yourself;
        * families and superfamilies are deliberately excluded here, and excluding them is a choice a
          brief should state, not hide.

        Ordered by accession, which is stable and arbitrary — it is **not** N-to-C sequence order. This
        endpoint gives no coordinates, so sequence order is not available from it.
        """
        entries = self.entries_for_protein(accession, max_records=max_records, entry_type="domain")
        return sorted(entries, key=lambda r: r["accession"])

    def entries_for_proteins(self, accessions, max_records=200, entry_type=None):
        """InterPro entries for several accessions.

        Returns ``{"by_accession": {acc: [entry, ...]}, "unmapped": [acc, ...], "n_unmapped": int,
        "n_requested": int, "n_entries": int, "truncated": [acc, ...]}``.

        `unmapped` lists accessions that came back with nothing. As the module docstring says, InterPro
        answers "unknown accession" and "known accession, no integrated entry" identically with HTTP
        204, so `n_unmapped` is an **upper bound** on identifier-mapping failure and must be described
        that way in a brief. Accessions are not dropped silently either way.

        `truncated` names the accessions whose pull hit `max_records`, so a capped result is never
        reported as a complete one.
        """
        accs, by, trunc = [], {}, []
        for a in accessions:
            a = str(a).strip().upper()
            if a and a not in accs:
                accs.append(a)
        for a in accs:
            by[a] = self.entries_for_protein(a, max_records=max_records, entry_type=entry_type)
            if self.truncated:
                trunc.append(a)
        unmapped = [a for a in accs if not by[a]]
        return {"by_accession": by, "unmapped": unmapped, "n_unmapped": len(unmapped),
                "n_requested": len(accs), "n_entries": sum(len(v) for v in by.values()),
                "truncated": trunc}

    def provenance(self):
        return self.c.provenance()
