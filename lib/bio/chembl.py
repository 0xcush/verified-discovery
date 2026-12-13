"""ChEMBL client for bioactivity, targets and drugs.

Traps this wrapper helps with (see docs/BIOTECH_STRATEGY.md §4):
  * `activities()` defaults to pchembl_value present, which normalises IC50/Ki/EC50 onto -log10(M).
  * `assay_type` and target `confidence_score` are exposed so a worker can filter to comparable assays.
  * `promiscuity()` counts distinct targets a compound is active against, to flag frequent hitters.

Protein classification (`protein_classifications`, `target_classifications`, `families_at_level`,
`shared_family`, `family_partition`, `family_pair_ci`) — probed live 2026-10-17, ChEMBL 36 via the
REST API:

  * **Classification is not on the activity row, nor on the target record.** The join is
    ``target -> target_components[].component_id -> /target_component/{id}.protein_classifications[]
    -> /protein_classification/{id}``. The `target_components` embedded in a `/target` record carry
    `accession` and `component_id` but **no** `protein_classifications` key at all, which is why a
    frequent-hitter analysis fell back to string-matching `pref_name`.
  * **The whole classification table is 905 rows** (`total_count` 905, one page at `limit=1000`), so
    `protein_classifications()` pulls it once and memoises it. Level histogram of the table: level 0
    has 1 row (the root, `protein_class_id` 0, "Protein class"), level 1 has 15, level 2 has 40,
    level 3 has 122, level 4 has 277, level 5 has 350, level 6 has 100.
  * **`protein_class_desc` *is* the lineage**, double-space joined: class 160 is
    ``'enzyme  kinase  protein kinase  tk  vegfr'`` at `class_level` 5, and walking `parent_id`
    (160 -> 1285 -> 1100 -> 6 -> 1 -> 0) yields exactly those tokens. Verified across all 905 rows:
    for every row with `class_level >= 1` the token count equals `class_level`, and no two rows share
    a `protein_class_desc`. So the lineage needs no parent walk, and level *i* means token *i-1*.
  * **Depth is not uniform, so "share a family" is meaningless without a level.** On quercetin's
    (CHEMBL50) 49-target panel at pChEMBL >= 6 — a real frequent-hitter panel — the 47 **distinct**
    components are classified to level 1 (5 components), 2 (15), 3 (2), 4 (2), 5 (22) and 6 (1),
    which sums to 47. Five of 47 have no level-3 family at all, so a level-3 comparison is
    *undecidable* for them, not negative. `component_level_histogram` and
    `n_components_unclassified` count **distinct `component_id`s**, the same denominator as
    `n_components`: components 699, 1946 and 2389 each belong to two of the 49 targets, so counting
    once per owning target instead summed to 50 and reported 24 rather than 22 components at
    level 5 — two numbers with different denominators in one dict.
  * **One target is not one family, twice over.** Of that same 49-target panel, 41 targets have one
    component, 5 have none (target types NON-MOLECULAR, UNCHECKED, NO TARGET, ORGANISM, CELL-LINE) and
    3 are multi-component (casein kinase 2 appears as a PROTEIN COMPLEX with 2, a PROTEIN COMPLEX
    GROUP with 3 and a PROTEIN FAMILY with 4 components) — 8 of 49 targets have no single family.
    Separately, 20 of a 1000-component sample carry **two** classifications in different lineages
    (Na/K-ATPase P05023 is both ``transporter  ntpase  p-type atpase  na k atpase`` and
    ``enzyme  hydrolase``). Every return here is therefore a *list* of lineages per target.
  * **'Unclassified' is a real node and must never count as a match.** `protein_class_id` 601 is
    "Unclassified protein", `class_level` 1, `protein_class_desc` ``'unclassified'``, and
    **2,423 of ChEMBL's 12,912 PROTEIN components (18.8%)** are assigned to it — or 2,497 of all
    12,986 target components (19.2%) with no `component_type` restriction. (Re-measured 2026-10-17;
    this was previously quoted as 2,497 of 12,912 = 19.3%, which divides an all-component numerator
    by a PROTEIN denominator. The filter is not being dropped: class 999999 returns 0 and
    class 160 + PROTEIN returns 7.) Two targets that are both unclassified do not share a family;
    `shared_family` returns `shared: None` with `reason: "unspecific_only"`, never `True`. Note that
    the first 1,000 components by `component_id` contain **zero** 601 assignments, so a prefix sample
    understates this badly.
  * **The placeholders are not only 'unclassified', and a hand-maintained list of them goes stale.**
    Across the table's 876 distinct lineage tokens, 'other' appears in 81 rows (``ion channel  other``,
    ``enzyme  kinase  protein kinase  other``), 'misc' in 22 (all under ``ion channel  other``) and
    'other-unique' in 1. Adding those three stopped CFTR (``ion channel  other  chloride  cftr``) and
    Annexin A1 (``ion channel  other  annexin``) from sharing a level-2 family 'other' — and left the
    same defect live one level up: the three **level-1** residual buckets ``cytosolic other``
    (class 8, **631** of 12,912 PROTEIN components), ``nuclear other`` (class 5, **58**) and
    ``membrane other`` (class 7, **31**) — **720 components, 5.58%**, nine times the exposure of
    'other-unique' (1 component) — were still missing, so human cyclin-B1 (CHEMBL2412) and
    *Plasmodium falciparum* cytochrome b (CHEMBL1777) came back ``shared: True`` at level 1 on the
    family ``cytosolic other``. All five of those (plus ``camk-unique`` and ``ste-unique``, 1
    component each) are now declared, measured 2026-10-17. **The constant is a declared floor, not a
    completeness claim**: `protein_classifications()` also derives residual buckets from the live
    table (a placeholder word new relative to the parent's `pref_name`; a placeholder word in the
    token itself; ChEMBL's trailing-hyphen clan spelling), the instance methods decide with the union,
    and `unspecific_token_audit()` names any token the table justifies that the constant lacks (``[]``
    on 2026-10-17, ``['camk-unique', 'cytosolic other', 'membrane other', 'nuclear other',
    'ste-unique']`` before the fix). `target_classifications` and `family_partition` return both
    `unspecific_tokens_in_force` and `undeclared_unspecific_tokens`, and a brief should state which
    set it used. `ChEMBL.is_unspecific_family` is the static, constant-only test and can be stale.
  * **A family is a lineage PREFIX, never the token at an index.** 4 (level, token) pairs in the
    905-row table are ambiguous: 'peptide' at level 3 sits under both ``membrane receptor  7tm1``
    (class A GPCRs) and ``membrane receptor  7tm2`` (class B), 'smallmol' under 7tm1 and 7tm3,
    'taste receptor' under 7tm3 and 7tmtas2r, and 'reg' at level 6 under four protease clans
    (aspartic a22a, cysteine c2, metallo m14b, serine s29). Comparing bare tokens reported the
    complement C3a receptor (CHEMBL3308978) and *Drosophila* Methuselah (CHEMBL3309000) as one
    level-3 family while separating them correctly at level 2 — a promiscuous compound made to look
    selective. `families_at_level` therefore returns ``family_key(lineage, level)``, the prefix in
    ChEMBL's own double-space spelling; every prefix is itself a row of the table (0 of 905 rows have
    a prefix that is not some row's `protein_class_desc`).
  * **A pairwise shared-family fraction has no cluster label.** n decidable targets give n(n-1)/2
    pairs and each pair has two targets, so nothing can be passed as one cluster label per pair:
    `family_partition` reports `cluster_field: None` and `family_pair_ci()` resamples the targets and
    recomputes every pair inside each resample. On quercetin's level-2 panel (36 decidable targets,
    630 pairs, fraction 0.1905) that gives **[0.116, 0.285]** (seed 0, n_boot 2000, measured
    2026-10-17), against [0.145, 0.232] for the invalid "cluster on the pair's first target" recipe
    and [0.162, 0.222] for iid pairs — the invalid recipe is about half the width and excludes the
    upper bound.
  * Level 0 is the shared root of everything, so `level=0` is rejected rather than answered `True`.
    The upper bound is read off the fetched table (`_level_bound`), not only from `MAX_CLASS_LEVEL`,
    so a level-7 class added by a future release does not make a correct caller look wrong.
    `shared_family` and `family_partition` fetch the table **before** validating the level, so the
    bound is the live one on the very first call of a fresh client; `families_at_level` still never
    fetches, so the bound there is `MAX_CLASS_LEVEL` (6) until something else has pulled the table.

Document years (`documents`, `activity_years`) — probed live 2026-10-17:

  * **Activity rows already carry `document_year`** (and `document_journal`), so the gap is not a
    missing field but a null one: **8,695,346 of 24,527,044 activity rows (35.4%) have
    `document_year` null**. For *T. cruzi* (`target_organism`) it is 36,370 of 146,725 (24.8%); for
    the whole-organism target CHEMBL368 it is 5,802 of 101,929 (5.7%).
  * **The document endpoint recovers no publication year that the activity row did not have.**
    `document.year` is null for exactly the documents those rows point at: 189 of 465 `DATASET`
    documents (40.6%) have no year, against 0 of 93,488 `PUBLICATION` and 0 of 7,145 `PATENT`.
    What the document record *does* add is `chembl_release.creation_date` — a **deposition release
    date, not a measurement date and not a publication year**. All 8 undated *T. cruzi* source
    documents have one (GSK Tres Cantos and "Antiprotozoal Activity Profiling of Approved Drugs" both
    2016-02-01, DNDi fenarimol 2014-07-03, Malaria Box and WHO-TDR NTD Screening both 2013-01-23).
    `activity_years(..., use_release_fallback=True)` will use it and labels every such row
    `year_source: "document_release"`; it is off by default because a release date is a lower bound on
    when the screen was run and two unrelated deposits can share one release day.
  * **Undated rows are clustered in a handful of documents, and one document dominates ChEMBL.**
    `CHEMBL1201862` ("PubChem BioAssay data set", doc_type DATASET, year null, release 2011-01-20)
    carries **7,434,992 activity rows — 30.3% of all of ChEMBL and 85.5% of all undated rows**. The
    36,370 undated *T. cruzi* rows come from just **12 distinct documents**, 30,595 of them (84.1%)
    from `CHEMBL1201862`. So an interval over year-dated activities must resample the document:
    pass `cluster=[a["document_chembl_id"] for a in rows]` to
    `stats.bootstrap_ci(..., cluster=...)`. `activity_years` returns `cluster_field`,
    `n_documents` and `n_rows_largest_document` so that cannot be done silently.
  * **Unknown document ids vanish from a `__in` batch with HTTP 200.** Asking for
    ``CHEMBL1148466,CHEMBL1909046,CHEMBL3885882`` returns `total_count` 2 and no error, so `documents`
    diffs requested against returned and reports `unmapped` separately from `no_year`: "we could not
    look it up" and "it has no year" are different answers.
  * **`nonsense_param=zzz` returns the unfiltered set with HTTP 200** on `/target_component`
    (12,986 rows) and on `/document` (101,100 rows), exactly as on `/target`. Every exact-match
    filter below goes through `_assert_filter`, and every `__in` batch asserts that what came back is
    a subset of what was asked for.
  * **The reported HTTP 500 on numeric-range count filters did not reproduce.** 16 probes on
    2026-10-17 — `pchembl_value__gte` with and without a large `target_chembl_id`,
    `confidence_score__gte` on `/assay` alone and with `assay_organism`, `standard_value__gte/__lte`
    (6,986,124 rows, 3.9 s), `year__gte`/`year__isnull` on `/document`, `offset=1000000`, and 200-value
    `component_id__in` and `document_chembl_id__in` batches — all returned HTTP 200. The `__in`
    overflow 500 documented on `targets_by_accession` is real; the numeric-range 500 is not currently
    observable, so do not design around it, and the adaptive halving here covers it if it returns.
"""
import random
from collections import Counter
import re

from .http import Cached

BASE = "https://www.ebi.ac.uk/chembl/api/data"
# ChEMBL target confidence_score: 9 = direct single protein, 8 = homologous single protein, <5 = unreliable.
GOOD_CONFIDENCE = 8

# ---- protein classification constants (all measured live; see module docstring) --------------------
PROTEIN_CLASS_ROOT_ID = 0            # 'Protein class', class_level 0 — shared by every classified protein
UNCLASSIFIED_CLASS_ID = 601          # 'Unclassified protein', class_level 1, desc 'unclassified'
MAX_CLASS_LEVEL = 6                  # deepest class_level in the table on 2026-10-17; re-checked live
LINEAGE_SEP = "  "                   # ChEMBL joins protein_class_desc tokens with two spaces
# Lineage tokens that name the absence of an assignment rather than a family. Two targets that meet
# only on one of these do NOT share a family. This constant is the DECLARED floor; it is not a
# completeness claim, because a ChEMBL release can add a residual bucket at any time. The live set a
# caller should trust is `ChEMBL.unspecific_tokens()`, which unions this with the buckets derived from
# the fetched table (see `_derive_unspecific_tokens`), and `ChEMBL.unspecific_token_audit()` names any
# token the table justifies that this constant is missing.
#
# Measured 2026-10-17 on ChEMBL 36 (905-row table, 876 distinct tokens), PROTEIN-component exposure
# from `/target_component?component_type=PROTEIN&protein_classifications__protein_classification_id=`
# against a PROTEIN denominator of 12,912:
#   'unclassified'   class 601 + 90   2,423 components (18.8%)
#   'cytosolic other' class 8           631            \
#   'nuclear other'   class 5            58             > 720 components, 5.58% — added 2026-10-17
#   'membrane other'  class 7            31            /
#   'other'          81 rows (class 158 -> 3, class 670 -> 3, ...)
#   'misc'           22 rows, all under 'ion channel  other' (class 763 -> 0)
#   'other-unique'   class 440            1
#   'camk-unique'    class 1715           1   — added 2026-10-17
#   'ste-unique'     class 1714           1   — added 2026-10-17
#   'unknown', 'u-', 'i-', 'm-', 'pkc-unclassified', 'cdk-unclassified' — clan/subfamily placeholders
# The first version of this set held only 'unclassified', 'unknown', 'u-', 'i-', 'm-' and the two
# kinase '-unclassified' tokens, which made CFTR ('ion channel  other  chloride  cftr') and Annexin A1
# ('ion channel  other  annexin') share a level-2 "family" called 'other'. The second version added
# 'other', 'misc' and 'other-unique' but still missed the three level-1 'X other' buckets, which made
# human cyclin-B1 (CHEMBL2412) and *Plasmodium falciparum* cytochrome b (CHEMBL1777) share the level-1
# family 'cytosolic other' with `shared: True` — 720 components' worth of exposure against the 1
# component behind 'other-unique'. That is why the derivation below exists: a hand-maintained literal
# is not a defensible floor on its own.
UNSPECIFIC_CLASS_TOKENS = frozenset({
    "unclassified", "unknown", "u-", "i-", "m-", "pkc-unclassified", "cdk-unclassified",
    "other", "misc", "other-unique",
    "cytosolic other", "nuclear other", "membrane other", "camk-unique", "ste-unique"})
# Words that name a residual bucket rather than a family, used to derive catch-all tokens from the
# live table. Both derivation rules below are word-level and whole-word, which is what the earlier
# `startswith('other')` test pattern got wrong: it matched 'other-unique' but not 'cytosolic other'.
_PLACEHOLDER_WORDS = frozenset({
    "other", "others", "unclassified", "unknown", "unique", "misc", "miscellaneous",
    "unspecified", "unassigned", "undefined", "uncharacterized", "uncharacterised"})
# Nouns that describe the shape of a classification node rather than its identity; stripped before
# asking whether a class name adds anything specific to its parent's.
_STRUCTURAL_WORDS = frozenset({
    "protein", "proteins", "class", "classes", "group", "groups", "family", "families",
    "subfamily", "subfamilies", "superfamily", "superfamilies", "clan", "clans", "type",
    "types", "domain", "domains", "and", "of", "the"})
# The deposited catch-all document: 7,434,992 activity rows, 30.3% of ChEMBL, doc_type DATASET, no year.
DEPOSITED_CATCHALL_DOC = "CHEMBL1201862"
_CHEMBL_ID_RE = re.compile(r"^CHEMBL\d+$")


def family_key(lineage, level):
    """The lineage PREFIX from the root down to `level`, in ChEMBL's own `protein_class_desc` spelling.

    This, and not `lineage[level - 1]`, is the only sound key for "same family". 4 (level, token)
    pairs in the 905-row table are ambiguous: 'peptide' at level 3 sits under both
    ``membrane receptor  7tm1`` (class A GPCRs) and ``membrane receptor  7tm2`` (class B), 'smallmol'
    under 7tm1 and 7tm3, 'taste receptor' under 7tm3 and 7tmtas2r, and 'reg' at level 6 under four
    protease clans (``enzyme  protease  aspartic  ad  a22a``, ``...  cysteine  ca  c2``,
    ``...  metallo  mc  m14b``, ``...  serine  pas  s29``). Every prefix is itself a row of the table
    (0 of 905 rows have a prefix that is not some row's `protein_class_desc`), so the key is a real
    class name rather than a synthetic string; the token at the level is ``key.split("  ")[-1]``.
    """
    return LINEAGE_SEP.join(lineage[:int(level)])


def _words(text):
    """Lower-cased alphanumeric words of a free-text class name, for the placeholder derivation."""
    return {w for w in re.split(r"[^0-9a-z]+", str(text or "").lower()) if w}


def _clean_ids(values):
    """Split caller input into well-formed ChEMBL ids and junk, in order, without repeats.

    `None`, `''`, `'  '`, `0` and `{'x': 1}` are not identifiers ChEMBL failed to find; they are
    identifiers the caller never had. Upper-casing them into ``'NONE'``, ``'0'`` or ``"{'X': 1}"`` and
    reporting them as `unmapped` would read as "ChEMBL does not know this target", so they are
    returned separately as `invalid`, each the repr of what was passed.
    """
    ids, invalid, seen = [], [], set()
    for v in values:
        s = v.strip().upper() if isinstance(v, str) else ""
        if not _CHEMBL_ID_RE.match(s):
            invalid.append(repr(v))
        elif s not in seen:
            seen.add(s)
            ids.append(s)
    return ids, invalid


class ChEMBL:
    truncated = False      # True when the LAST _page() call hit max_records -- see page_log

    def __init__(self, sleep=0.1):
        self.c = Cached("chembl", BASE, sleep=sleep)
        # One record per paged pull. `self.truncated` describes only the most recent one, which is not
        # what a caller of a composite method is asking about: `activities_with_assay` pulls the
        # activities (possibly capped) and then the assays (almost never capped), so the flag was
        # overwritten with False before the caller could read it, and the capped activity pull became
        # invisible. Measured: activities(target_organism='Trypanosoma cruzi', max_records=50) leaves
        # truncated True, while the same arguments through activities_with_assay leave it False.
        self.page_log = []

    def reset_truncation(self):
        """Forget the pull history. Call it before a block of pulls you want to ask a question about."""
        self.page_log = []
        self.truncated = False

    def truncation_report(self):
        """What was capped since the last reset: `{any, n_pulls, capped:[{path, n, max_records}]}`.

        A capped pull and a complete one are different claims, and the difference cannot be recovered
        afterwards from the rows: report this beside any count derived from a pull with a `max_records`.
        """
        capped = [p for p in self.page_log if p["truncated"]]
        return {"any": bool(capped), "n_pulls": len(self.page_log), "capped": capped,
                "note": (f"{len(capped)} of {len(self.page_log)} pulls hit their max_records, so any "
                         f"count over them is a count of what was asked for, not of what exists"
                         if capped else None)}

    def _page(self, path, key, limit=1000, max_records=100_000, **params):
        """Page through a ChEMBL list endpoint, returning at most `max_records` records.

        The result is truncated to `max_records` rather than overshooting to the end of the last page:
        a caller asking for 60 rows was previously handed 1000, which silently makes the `n` reported in
        a brief wrong. `truncated` records whether the cap was reached, because a capped pull and a
        complete one are different claims.
        """
        out, offset = [], 0
        while offset < max_records:
            body = self.c.get(f"{path}.json", limit=min(limit, 1000, max_records - offset),
                              offset=offset, **params)
            if not body:
                break
            recs = body.get(key, [])
            out += recs
            meta = body.get("page_meta", {})
            if not recs or not meta.get("next"):
                break
            offset += len(recs)
        self.truncated = len(out) >= max_records
        self.page_log.append({"path": path, "n": min(len(out), max_records),
                              "max_records": max_records, "truncated": self.truncated})
        return out[:max_records]

    @staticmethod
    def _assert_filter(records, field, wanted, where):
        """Fail loudly when an exact-match filter did not hold.

        The ChEMBL REST API **silently ignores a parameter it does not recognise** and returns the
        unfiltered set with HTTP 200. That is how `targets_for_organism` came to return all 18,552
        targets instead of one organism's 20, undetected, until a worker noticed. Any exact-match filter
        worth relying on is therefore checked against what came back, and a mismatch raises rather than
        flowing into an analysis as if it were data.
        """
        want = str(wanted).strip().lower()
        bad = [r.get(field) for r in records if (r.get(field) or "").strip().lower() != want]
        if bad:
            raise RuntimeError(
                f"ChEMBL filter {field}={wanted!r} did not hold in {where}: {len(bad)} of "
                f"{len(records)} records have a different {field} (e.g. {bad[:3]}). The endpoint drops "
                "unrecognised filters silently, so treat this as a filter failure, not as data.")

    def count(self, path, **params):
        """``page_meta.total_count`` for a query. Raises if it could not be read.

        `(body or {}).get("page_meta", {}).get("total_count", 0)` turned "no answer" into **zero** --
        a count a brief publishes as a denominator, manufactured out of a 204, a 404 or a body without
        the field. A genuine zero is a real zero: ChEMBL answers an absent target with
        `page_meta: {"total_count": 0}`, measured, so refusing the unreadable case costs nothing and
        a fabricated denominator is the kind of number nothing downstream can catch.
        """
        body = self.c.get(f"{path}.json", limit=1, **params)
        if not isinstance(body, dict):
            raise RuntimeError(
                f"ChEMBL count on /{path} returned no body ({type(body).__name__}) for {params!r}: "
                f"that is a request that could not be counted, not a count of zero")
        n = (body.get("page_meta") or {}).get("total_count")
        if not isinstance(n, int):
            raise RuntimeError(
                f"ChEMBL count on /{path} returned a body with no page_meta.total_count "
                f"({n!r}) for {params!r}: nothing was counted, which is not a count of zero")
        return n

    # ---- targets ----------------------------------------------------------
    def target_search(self, q, **params):
        body = self.c.get("target/search.json", q=q, limit=100, **params)
        return (body or {}).get("targets", [])

    def targets_for_organism(self, organism, **params):
        """All ChEMBL targets for an organism string, e.g. 'Trypanosoma cruzi'.

        The filter is `organism=`, not `target_organism=`. The ChEMBL target endpoint **silently ignores**
        a parameter it does not recognise, so the earlier `target_organism=` returned the entire
        18,552-target list with no error, and a worker reported it. The post-condition below exists
        because that failure mode is invisible: any record whose organism does not match is a sign the
        filter was dropped again, and raising is better than returning a 900x too large target set.
        """
        recs = self._page("target", "targets", organism=organism, **params)
        if recs:
            self._assert_filter(recs, "organism", organism, "targets_for_organism()")
        return recs

    def targets_by_accession(self, accessions, batch=8, **params):
        """Reverse-map UniProt accessions to ChEMBL targets, batched with adaptive splitting.

        Returns ``(by_accession, unresolved)`` where `by_accession` maps each accession to the list of
        target records whose components include it, and `unresolved` lists accessions the endpoint could
        not be asked about at all (see below). One accession at a time costs tens of seconds, which a
        worker reported as a gap after hand-rolling this.

        **ChEMBL returns HTTP 500 on a `__in` filter with too many values**, and the size that trips it
        varies with the accessions involved — a batch of 20 killed a research run outright. A failing
        batch is therefore halved and retried down to single accessions, and only an accession that
        still fails alone is reported as unresolved. A query that cannot be made is not the same as a
        query that returned nothing, so the two are kept apart: `unresolved` is a data-collection
        failure the brief must report, while an accession present in `by_accession` with an empty list
        genuinely has no ChEMBL target.

        A target may carry several components (protein complexes), so one target can appear under more
        than one accession. That is the data, not a bug: a complex is not evidence that each subunit was
        assayed individually, so count targets per accession, never accessions per target.
        """
        accs = [str(a).strip().upper() for a in accessions if a]
        by, seen, unresolved = {}, set(), []

        def fetch(chunk):
            if not chunk:
                return
            try:
                recs = self._page("target", "targets", max_records=max(1000, len(chunk) * 50),
                                  target_components__accession__in=",".join(chunk), **params)
            except RuntimeError:
                if len(chunk) == 1:
                    unresolved.append(chunk[0])
                    return
                mid = len(chunk) // 2
                fetch(chunk[:mid])
                fetch(chunk[mid:])
                return
            for a in chunk:
                by.setdefault(a, [])
            for rec in recs:
                for comp in rec.get("target_components") or []:
                    a = (comp.get("accession") or "").strip().upper()
                    if a in by:
                        k = (a, rec.get("target_chembl_id"))
                        if k not in seen:
                            seen.add(k)
                            by[a].append(rec)

        for i in range(0, len(accs), max(1, batch)):
            fetch(accs[i:i + max(1, batch)])
        for a in accs:
            by.setdefault(a, [])
        return by, unresolved

    def target(self, chembl_id):
        return self.c.get(f"target/{chembl_id}.json")

    # ---- activities -------------------------------------------------------
    def activities(self, max_records=100_000, require_pchembl=True, **params):
        """Bioactivity records. By default only rows with a pchembl_value (comparable potency).

        Useful params: target_chembl_id, assay_chembl_id, molecule_chembl_id,
        assay_type ('B' binding, 'F' functional, 'A' ADME), target_organism,
        standard_type ('IC50','Ki','EC50'), pchembl_value__gte.
        """
        if require_pchembl:
            params.setdefault("pchembl_value__isnull", "false")
        recs = self._page("activity", "activities", max_records=max_records, **params)
        # Exact-match filters only: __gte/__in/__isnull and the like are not checkable this way.
        for field in ("target_organism", "assay_organism", "target_chembl_id", "assay_chembl_id",
                      "molecule_chembl_id", "assay_type", "standard_type"):
            if field in params and recs:
                self._assert_filter(recs, field, params[field], "activities()")
        return recs

    def assays_by_id(self, assay_ids, batch=50, **params):
        """Assay records for a list of ChEMBL assay IDs, batched. Returns ``{assay_chembl_id: record}``.

        `confidence_score` — the thing METHODS.md asks every bioactivity brief to filter on — lives on
        the assay record, not the activity record, and fetching assays one at a time is prohibitively
        slow. A worker reported that as a gap after having to skip the filter entirely.
        """
        ids = [str(a).strip().upper() for a in assay_ids if a]
        out = {}
        for i in range(0, len(ids), max(1, batch)):
            chunk = ids[i:i + max(1, batch)]
            for rec in self._page("assay", "assays", assay_chembl_id__in=",".join(chunk),
                                  max_records=len(chunk) * 2, **params):
                if rec.get("assay_chembl_id"):
                    out[rec["assay_chembl_id"]] = rec
        return out

    def activities_with_assay(self, assay_fields=("confidence_score", "assay_type", "assay_organism",
                                                  "bao_label", "assay_category"),
                              min_confidence=None, max_records=100_000, require_pchembl=True, **params):
        """Activities joined to their assay metadata, optionally filtered on assay confidence.

        Returns ``(records, info)``. Each record is the activity dict with the requested assay fields
        merged in under their own names. `info` reports `n_activities`, `n_assays`, `n_unjoined` (the
        activities whose assay record could not be fetched — report this), `truncated` for the activity
        pull itself, and, when `min_confidence` is set, `n_dropped_low_confidence`.

        **`info["truncated"]`, not `self.truncated`.** The assay pull that follows the activity pull
        overwrites the client-level flag, so a capped activity pull used to leave `self.truncated`
        False by the time this method returned. `truncation_report()` gives the whole history.

        ChEMBL's `confidence_score` runs 0-9 and describes how confidently the assay is assigned to a
        molecular target: 9 is a direct single-protein assignment, 8 a homologous one, and anything
        below about 7 should not be treated as evidence about a named target. Choosing the cut-off is
        the brief's job; dropping the question is not.
        """
        acts = self.activities(max_records=max_records, require_pchembl=require_pchembl, **params)
        # Read before the assay pull overwrites it. This is the whole point of page_log.
        acts_truncated = self.truncated
        ids = sorted({a.get("assay_chembl_id") for a in acts if a.get("assay_chembl_id")})
        assays = self.assays_by_id(ids)
        out, unjoined, dropped = [], 0, 0
        for a in acts:
            rec = assays.get(a.get("assay_chembl_id"))
            if rec is None:
                unjoined += 1
                continue
            merged = dict(a)
            for f in assay_fields:
                merged[f] = rec.get(f)
            if min_confidence is not None:
                cs = merged.get("confidence_score")
                if cs is None or float(cs) < float(min_confidence):
                    dropped += 1
                    continue
            out.append(merged)
        info = {"n_activities": len(acts), "n_assays": len(assays), "n_unjoined": unjoined,
                "n_kept": len(out), "min_confidence": min_confidence,
                "n_dropped_low_confidence": dropped,
                "truncated": acts_truncated, "max_records": max_records,
                "note": ("confidence_score 0-9 describes how confidently the assay is assigned to a "
                         "molecular target; 9 is direct single-protein, 8 homologous, below ~7 is not "
                         "evidence about a named target")
                        + (f". The activity pull hit max_records={max_records}, so these rows are the "
                           f"first {len(acts)} ChEMBL returned and not the whole set -- report that "
                           f"beside any count derived from them" if acts_truncated else "")}
        return out, info

    def activities_for_assay_organism(self, assay_organism, max_assays=1500, batch=50,
                                      require_pchembl=True, assay_params=None, **params):
        """Activities whose ASSAY was performed on an organism, by joining through ``/assay``.

        Returns ``(records, info)``. This exists because **the activity endpoint silently ignores
        `assay_organism`** -- `activities(assay_organism="Trypanosoma cruzi")` comes back with the
        unfiltered set and `_assert_filter` raises on it -- and the reason it ignores it is that
        **activity rows do not carry the field at all**: every row pulled here has
        `assay_organism: None`. The assay endpoint does honour it (4,384 T. cruzi assays against
        1,970,438 in all of ChEMBL, measured 2026-10-17), so the organism is resolved there and the
        activities are pulled by `assay_chembl_id__in` in batches.

        It was a reported capability gap: a brief could not add phenotypic T. cruzi assays as a second
        label source because those assays were never assigned to a T. cruzi molecular target, so
        filtering activities on `target_organism` misses them.

        **`assay_organism` is not `target_organism`, and that is the whole point.** On the first 50
        T. cruzi assays (334 pchembl-bearing rows over 28 assays that have any), `target_organism` is
        T. cruzi on 190 rows, *Homo sapiens* on 97 and absent on 44. A whole-organism phenotypic screen
        legitimately carries no target assignment and `confidence_score` 1 (AGENTS.md says why), so
        `info` reports the assay-type and confidence histograms rather than filtering on them: that cut
        is the brief's to choose and to justify.

        `info` carries `n_assays_matched`, `n_assays_queried`, `n_assays_with_activity`,
        `n_activities`, `assay_truncated`, `truncated` and the two histograms. A capped assay pull is a
        different claim from a complete one, so both flags are reported rather than a rate over a
        prefix being passed off as a rate over the organism.
        """
        ap = dict(assay_params or {})
        n_matched = self.count("assay", assay_organism=assay_organism, **ap)
        assays = self._page("assay", "assays", max_records=max_assays,
                            assay_organism=assay_organism, **ap)
        assay_truncated = self.truncated
        if assays:
            self._assert_filter(assays, "assay_organism", assay_organism,
                                "activities_for_assay_organism()")
        meta = {a["assay_chembl_id"]: a for a in assays if a.get("assay_chembl_id")}
        ids = sorted(meta)
        out, n_batches, n_capped = [], 0, 0
        for i in range(0, len(ids), batch):
            chunk = ids[i:i + batch]
            # Generous per batch: one capped batch silently drops rows, and the whole point of this
            # method is a complete view of what was measured on the organism. Measured on the 4,384
            # T. cruzi assays, the largest batch of 50 carries a few thousand rows.
            recs = self.activities(max_records=max(5000, len(chunk) * 1000),
                                   require_pchembl=require_pchembl,
                                   assay_chembl_id__in=",".join(chunk), **params)
            n_batches += 1
            n_capped += int(self.truncated)
            out += recs
        act_truncated = n_capped > 0
        # The assay record is the only place the organism lives, so it is merged onto every row rather
        # than left for the caller to join a second time.
        for r in out:
            a = meta.get(r.get("assay_chembl_id")) or {}
            r["assay_organism"] = a.get("assay_organism")
            r["assay_type"] = a.get("assay_type")
            r["confidence_score"] = a.get("confidence_score")
        types = Counter(r.get("assay_type") for r in out)
        confs = Counter(r.get("confidence_score") for r in out)
        tgt = Counter(r.get("target_organism") for r in out)
        info = {"assay_organism": assay_organism,
                "n_assays_matched": n_matched, "n_assays_queried": len(ids),
                "n_assays_with_activity": len({r.get("assay_chembl_id") for r in out}),
                "n_activities": len(out),
                "assay_truncated": assay_truncated, "truncated": act_truncated,
                "n_activity_batches": n_batches, "n_activity_batches_capped": n_capped,
                "max_assays": max_assays,
                "assay_type_histogram": dict(types.most_common()),
                "confidence_score_histogram": {str(k): v for k, v in confs.most_common()},
                "target_organism_histogram": {str(k): v for k, v in tgt.most_common(8)},
                "note": ("assay_organism is the organism the assay was performed on, which is not "
                         "target_organism: a whole-organism phenotypic screen carries no target "
                         "assignment and confidence_score 1, so filtering activities on "
                         "target_organism misses it. The histograms are reported rather than applied; "
                         "choosing the cut is the brief's job")}
        if n_capped:
            info["truncation_warning"] = (
                f"{n_capped} of {n_batches} activity batches hit their record cap, so rows were "
                f"dropped from those batches and n_activities is a lower bound. Lower `batch` so each "
                f"pull is smaller, and report this")
        if assay_truncated:
            info["assay_truncation_warning"] = (
                f"the assay pull hit max_assays={max_assays} against {n_matched} matching assays, so "
                f"these activities come from the first {len(ids)} assays ChEMBL returned and not from "
                f"the organism's assays. Raise max_assays or report the fraction")
        return out, info

    def activity_count(self, require_pchembl=True, **params):
        if require_pchembl:
            params.setdefault("pchembl_value__isnull", "false")
        return self.count("activity", **params)

    # ---- molecules & drugs -------------------------------------------------
    def molecule(self, chembl_id):
        return self.c.get(f"molecule/{chembl_id}.json")

    def molecules(self, max_records=50_000, **params):
        """e.g. max_phase=4 for approved drugs; molecule_properties fields come embedded."""
        return self._page("molecule", "molecules", max_records=max_records, **params)

    def drug_indications(self, max_records=50_000, **params):
        """Approved/investigational indications; filter by efo_term or molecule_chembl_id."""
        return self._page("drug_indication", "drug_indications", max_records=max_records, **params)

    def mechanisms(self, max_records=50_000, **params):
        return self._page("mechanism", "mechanisms", max_records=max_records, **params)

    # ---- quality helpers ----------------------------------------------------
    def promiscuity(self, molecule_chembl_id, pchembl_min=6.0):
        """Distinct targets this molecule is active against at >= pchembl_min.
        A high count (say > 10 unrelated targets) is the signature of a frequent hitter."""
        acts = self.activities(molecule_chembl_id=molecule_chembl_id, pchembl_value__gte=pchembl_min,
                               max_records=5000)
        targets = {a.get("target_chembl_id") for a in acts if a.get("target_chembl_id")}
        return {"molecule": molecule_chembl_id, "n_targets": len(targets), "n_activities": len(acts),
                "targets": sorted(targets)}

    def _resolve_molecules(self, ids, batch=25):
        """``(set of ids ChEMBL holds, list it does not)`` for a batch of molecule ids."""
        recs, failed = self._batched_in("molecule", "molecules", "molecule_chembl_id", ids, batch,
                                        max_per_value=4)
        found = {r.get("molecule_chembl_id") for r in recs if r.get("molecule_chembl_id")}
        return found, [m for m in ids if m not in found and m not in failed]

    def promiscuity_panel(self, molecule_chembl_ids, pchembl_min=6.0, batch=25, max_per_value=4000):
        """`promiscuity` for a whole panel in batched `molecule_chembl_id__in` pulls.

        Returns ``(per_molecule, info)``. `per_molecule` maps each id to
        ``{"n_targets", "n_activities", "targets", "status"}``; `info` carries `n_requested`,
        `n_measured`, `n_unresolved`, `n_zero`, the target-count histogram and `unresolved`.

        Built from a reported gap -- "no aggregate promiscuity endpoint: the target-count cut uses a
        200-molecule subsample" -- because ChEMBL has no bulk promiscuity endpoint and one request per
        molecule is what forced the subsample. Batching through `molecule_chembl_id__in` turns a
        200-molecule subsample into the panel.

        **Four statuses, because they are four different answers.** `measured` is a molecule whose
        query ran; `zero` is a molecule whose query ran and found no activity at or above the cut,
        which is a real answer about the molecule *as ChEMBL records it*; `unknown_to_chembl` is an id
        ChEMBL does not hold at all, resolved against `/molecule` in one batched lookup over the zero
        set (before that check, `CHEMBL999999999` came back as a perfectly selective compound);
        `unresolved` is a molecule whose query could not be made -- ChEMBL answers an over-long `__in` list with HTTP 500, and
        `_batched_in` halves a failing chunk down to a single value, so only a molecule that fails
        alone is unresolved. A molecule in `unresolved` has no promiscuity count and must not be
        pooled with the zeroes: "we could not ask" and "nothing above the cut" are the distinction
        this whole module is organised around.

        The returned rows are asserted to belong to the panel. An `__in` filter cannot be checked with
        `_assert_filter` -- the rows legitimately differ in that field -- so membership is the check:
        if ChEMBL dropped the parameter it would hand back arbitrary rows from the unfiltered activity
        set, and a row whose molecule is not in the panel catches exactly that.

        A count is a count of published records. A molecule with one target in ChEMBL was not
        necessarily tested against a second; `biotech.screening.hit_rate` gives the denominator
        ChEMBL cannot, from PubChem's deposited inactive outcomes.
        """
        ids = []
        seen = set()
        for m in molecule_chembl_ids:
            k = str(m).strip()
            if k and k not in seen:
                seen.add(k)
                ids.append(k)
        if not ids:
            return {}, {"n_requested": 0, "n_measured": 0, "n_unresolved": 0, "n_zero": 0,
                        "unresolved": [], "pchembl_min": pchembl_min,
                        "empty_reason": "no_molecules_requested",
                        "note": "no molecule ids were given, so this describes the call"}
        rows, unresolved = self._batched_in(
            "activity", "activities", "molecule_chembl_id", ids, batch,
            max_per_value=max_per_value, pchembl_value__gte=pchembl_min,
            pchembl_value__isnull="false")
        wanted = set(ids)
        stray = [r.get("molecule_chembl_id") for r in rows if r.get("molecule_chembl_id") not in wanted]
        if stray:
            raise RuntimeError(
                f"ChEMBL returned {len(stray)} activity row(s) for molecules outside the panel "
                f"(e.g. {stray[:3]}), so molecule_chembl_id__in was not applied and these rows are "
                f"from the unfiltered activity set, not from this panel")
        per = {}
        for m in ids:
            if m in unresolved:
                per[m] = {"n_targets": None, "n_activities": None, "targets": None,
                          "status": "unresolved"}
                continue
            mine = [r for r in rows if r.get("molecule_chembl_id") == m]
            tg = sorted({r.get("target_chembl_id") for r in mine if r.get("target_chembl_id")})
            per[m] = {"n_targets": len(tg), "n_activities": len(mine), "targets": tg,
                      "status": "measured" if mine else "zero"}

        # A molecule with no rows is ambiguous between "nothing above the cut" and "not a molecule".
        # Before this, CHEMBL999999999 came back `zero` with n_targets 0 -- a nonexistent id reading as
        # a perfectly selective compound, which is the identifier-versus-absence distinction this
        # module is organised around, in a method I had just written. The zero set is resolved against
        # /molecule in one batched lookup, so the happy path costs nothing.
        zeros = [m for m, v in per.items() if v["status"] == "zero"]
        if zeros:
            found, unknown = self._resolve_molecules(zeros, batch)
            for m in zeros:
                if m not in found:
                    per[m] = {"n_targets": None, "n_activities": None, "targets": None,
                              "status": "unknown_to_chembl"}
        counts = Counter(v["n_targets"] for v in per.values() if v["n_targets"] is not None)
        unknown_ids = sorted(m for m, v in per.items() if v["status"] == "unknown_to_chembl")
        info = {"n_requested": len(ids),
                "n_measured": sum(1 for v in per.values() if v["status"] == "measured"),
                "n_zero": sum(1 for v in per.values() if v["status"] == "zero"),
                "n_unknown_to_chembl": len(unknown_ids), "unknown_to_chembl": unknown_ids,
                "n_unresolved": len(unresolved), "unresolved": sorted(unresolved),
                "n_activities": len(rows), "pchembl_min": pchembl_min, "batch": batch,
                "target_count_histogram": {str(k): v for k, v in sorted(counts.items())},
                "empty_reason": None,
                "note": ("n_targets counts distinct ChEMBL target ids at or above the cut, which is a "
                         "count of published records: a molecule with one target was not necessarily "
                         "tested against a second. `unresolved` and `unknown_to_chembl` molecules "
                         "have no count and must not be pooled with the zeroes")}
        if unknown_ids:
            info["unknown_warning"] = (
                f"{len(unknown_ids)} of {len(ids)} ids are not molecules ChEMBL holds "
                f"({unknown_ids[:4]}): they carry no promiscuity count, and counting them as zero "
                f"would make a mistyped identifier the most selective compound in the panel")
        if unresolved:
            info["unresolved_warning"] = (
                f"{len(unresolved)} of {len(ids)} molecules could not be queried (ChEMBL answered "
                f"their __in chunk with an error down to a single value): they carry no promiscuity "
                f"count, and counting them as zero would turn a failed query into a selective molecule")
        return per, info

    # ---- protein classification --------------------------------------------
    def _batched_in(self, path, key, field, values, batch, max_per_value=4, **params):
        """Fetch `path` filtered by ``{field}__in``, halving a batch that raises until it succeeds.

        Returns ``(records, unresolved)``. ChEMBL answers an over-long `__in` list with HTTP 500 (the
        failure `targets_by_accession` already defends against), and the size that trips it varies with
        the values, so a failing chunk is halved down to a single value and only a value that fails
        alone is reported as unresolved. A query that could not be made is not a query that returned
        nothing, which is why the two are kept apart here as they are there.

        An `__in` filter cannot be checked with `_assert_filter` (the records legitimately differ in
        that field), so the subset assertion lives in the callers: if ChEMBL dropped the parameter it
        would hand back arbitrary rows from the unfiltered 12,986-component or 101,100-document set,
        and a membership check catches exactly that.
        """
        vals, out, unresolved = [str(v).strip() for v in values if str(v).strip()], [], []
        seen = set()
        vals = [v for v in vals if not (v in seen or seen.add(v))]

        def fetch(chunk):
            if not chunk:
                return
            try:
                recs = self._page(path, key, max_records=max(1000, len(chunk) * max_per_value),
                                  **{f"{field}__in": ",".join(chunk)}, **params)
            except RuntimeError:
                if len(chunk) == 1:
                    unresolved.append(chunk[0])
                    return
                mid = len(chunk) // 2
                fetch(chunk[:mid])
                fetch(chunk[mid:])
                return
            out.extend(recs)

        step = max(1, int(batch))
        for i in range(0, len(vals), step):
            fetch(vals[i:i + step])
        return out, unresolved

    def protein_classifications(self, max_records=5000, refresh=False):
        """The whole ChEMBL protein-classification table, keyed by `protein_class_id`.

        Returns ``{class_id: {"protein_class_id", "class_level", "pref_name", "short_name",
        "parent_id", "protein_class_desc", "lineage"}}`` where `lineage` is the double-space-separated
        `protein_class_desc` split into one token per level, so ``lineage[level - 1]`` is the family at
        that level. The root (`protein_class_id` 0, `class_level` 0) gets ``lineage == []``.

        The table is 905 rows in ChEMBL 36 — one page — and is memoised on the instance, so calling
        this per target costs nothing after the first call. Verified on all 905 rows: token count
        equals `class_level` for every row with `class_level >= 1`, and `protein_class_desc` is unique,
        so the lineage is read off the record rather than reconstructed by walking `parent_id`.
        """
        cached = getattr(self, "_pc_table", None)
        if cached is not None and not refresh:
            return cached
        recs = self._page("protein_classification", "protein_classifications", max_records=max_records)
        table = {}
        for r in recs:
            cid = r.get("protein_class_id")
            if cid is None:
                continue
            lvl = int(r.get("class_level") or 0)
            toks = [t.strip() for t in (r.get("protein_class_desc") or "").split("  ") if t.strip()]
            lineage = [] if lvl == 0 else toks
            if lvl >= 1 and len(lineage) != lvl:
                raise RuntimeError(
                    f"ChEMBL protein_class_id {cid}: class_level {lvl} but protein_class_desc splits "
                    f"into {len(lineage)} tokens ({lineage!r}). The lineage-from-desc invariant that "
                    "held for all 905 rows on 2026-10-17 has broken; do not read levels off desc.")
            table[int(cid)] = {"protein_class_id": int(cid), "class_level": lvl,
                               "pref_name": r.get("pref_name"), "short_name": r.get("short_name"),
                               "parent_id": r.get("parent_id"),
                               "protein_class_desc": r.get("protein_class_desc"),
                               "lineage": lineage}
        self._pc_table = table
        self._pc_max_level = max((r["class_level"] for r in table.values()), default=0)
        self._pc_derived_unspecific = self._derive_unspecific_tokens(table)
        return table

    @staticmethod
    def _derive_unspecific_tokens(table):
        """Residual-bucket lineage tokens read off the live table, so a new release cannot slip one in.

        Two independent signals, both from the fetched rows, unioned:

        * **`pref_name`, parent-relative.** A class whose own `pref_name` introduces a placeholder
          word its parent's `pref_name` does not have is a residual bucket: class 8 'Other cytosolic
          protein' under the root 'Protein class', class 1715 'CAMK protein kinase unique family'
          under 'CAMK protein kinase group', class 763 'Miscellaneous ion channel'. The
          parent-relative part is what keeps real families out: class 251 'Other protein kinase AUR
          family' inherits 'Other' from its parent 'Other protein kinase group' and adds only 'AUR',
          so AUR stays a family. This rule flags 14 of the 15 declared tokens on 2026-10-17 (every
          one except 'u-', whose parent class 1084 is already called 'Protease unclassified').
        * **`protein_class_desc`, word-level.** A token one of whose own whole words is a placeholder
          word, or which ends in ``-`` (ChEMBL's spelling for a MEROPS clan placeholder: 'u-', 'i-',
          'm-'). This rule flags all 15 on 2026-10-17.

        Measured 2026-10-17 on the 905-row ChEMBL 36 table: the union is exactly the 15 tokens of
        `UNSPECIFIC_CLASS_TOKENS` and neither rule adds a sixteenth, so this is not currently loosening
        anything. It is the drift guard: if ChEMBL 37 adds 'lysosomal other', a caller gets
        `shared: None` with reason `unspecific_at_level` rather than a false `True`, and
        `unspecific_token_audit()["undeclared"]` names the token instead of the client going quiet
        about it. The error is deliberately one-directional — a genuine family whose token
        happens to carry a placeholder word would be reported undecidable, which is an honest refusal,
        never a fabricated match.
        """
        derived = set()
        for rec in table.values():
            lineage = rec.get("lineage") or []
            if not lineage:
                continue
            tok = lineage[-1]
            parent = table.get(rec.get("parent_id")) or {}
            inherited = _words(parent.get("pref_name")) | _words(parent.get("short_name"))
            new_words = _words(rec.get("pref_name")) - inherited - (_STRUCTURAL_WORDS
                                                                    - _PLACEHOLDER_WORDS)
            # Normalised the way `_unspecific` looks tokens up, so a release that changed the casing
            # of a bucket could not slip past the membership test.
            if new_words & _PLACEHOLDER_WORDS:
                derived.add(tok.strip().lower())
            for t in lineage:
                if (_words(t) & _PLACEHOLDER_WORDS) or t.strip().endswith("-"):
                    derived.add(t.strip().lower())
        return frozenset(derived)

    def unspecific_tokens(self):
        """The placeholder tokens in force for this client: the declared constant plus the derived set.

        Never triggers a fetch, for the same reason `_level_bound` does not: `families_at_level` must
        keep working on a hand-built record with no network. Before the table has been fetched this is
        exactly `UNSPECIFIC_CLASS_TOKENS`, which is the 2026-10-17 measurement and may be stale against
        a newer release; after any call that fetches it (`protein_classifications`,
        `target_classifications`, `shared_family`, `family_partition`) it is the live union.
        """
        return frozenset(UNSPECIFIC_CLASS_TOKENS) | frozenset(
            getattr(self, "_pc_derived_unspecific", frozenset()))

    def unspecific_token_audit(self):
        """Declared vs. table-derived placeholder tokens — the drift report. Fetches the table.

        Returns ``{"declared", "derived", "undeclared", "n_undeclared", "declared_not_derived",
        "note"}``, all sorted lists. `undeclared` is the tokens the live table justifies as residual
        buckets that `UNSPECIFIC_CLASS_TOKENS` does not list: it was ``['camk-unique',
        'cytosolic other', 'membrane other', 'nuclear other', 'ste-unique']`` before those five were
        added and is ``[]`` on 2026-10-17. A non-empty `undeclared` is not a failure — the client
        already treats those tokens as unspecific — it is the signal that the constant and its measured
        docstring numbers need re-measuring. `declared_not_derived` is the opposite drift: a token
        kept in the constant that the current table no longer justifies.
        """
        self.protein_classifications()
        derived = frozenset(getattr(self, "_pc_derived_unspecific", frozenset()))
        return {"declared": sorted(UNSPECIFIC_CLASS_TOKENS), "derived": sorted(derived),
                "undeclared": sorted(derived - UNSPECIFIC_CLASS_TOKENS),
                "n_undeclared": len(derived - UNSPECIFIC_CLASS_TOKENS),
                "declared_not_derived": sorted(frozenset(UNSPECIFIC_CLASS_TOKENS) - derived),
                "note": ("'undeclared' tokens are already treated as unspecific by this client; they "
                         "mean UNSPECIFIC_CLASS_TOKENS and its measured docstring numbers are stale "
                         "against the fetched release, not that a result is wrong")}

    def _unspecific(self, token):
        """Instance-level placeholder test: the declared constant unioned with the derived set."""
        return str(token or "").strip().lower() in self.unspecific_tokens()

    def _level_bound(self):
        """The deepest level a caller may ask for: the fetched table's own max, not just a constant.

        `MAX_CLASS_LEVEL` is what the table held on 2026-10-17. If ChEMBL adds a level-7 class then a
        caller asking for level 7 is right and the constant is stale, so the bound is read off the
        memoised table whenever `protein_classifications()` has been called, and falls back to the
        constant otherwise. This never triggers a fetch, so `families_at_level` still works on a
        hand-built record with no network.
        """
        return max(int(getattr(self, "_pc_max_level", 0) or 0), MAX_CLASS_LEVEL)

    @staticmethod
    def is_unspecific_family(token):
        """True when a lineage token is in the DECLARED placeholder set `UNSPECIFIC_CLASS_TOKENS`.

        This is the static, offline test against the constant, kept because it needs no client. It is
        **not** the set this module decides with: the instance methods use `unspecific_tokens()`, the
        declared constant unioned with what the fetched table itself declares residual, so a bucket a
        future release adds cannot read as a shared family. Use `ChEMBL().unspecific_tokens()` or
        `unspecific_token_audit()` when the answer must reflect the live release; this function can
        only be as current as the last time the constant was measured.

        The 15 declared tokens, measured 2026-10-17 on ChEMBL 36 with PROTEIN-component exposure out
        of 12,912: 'unclassified' (class 601, 2,423 components, 18.8%; 2,497 of all 12,986 target
        components, 19.2%); the three level-1 residual buckets 'cytosolic other' (class 8, 631),
        'nuclear other' (class 5, 58) and 'membrane other' (class 7, 31) — 720 components, 5.58%;
        'other' (81 rows) and 'misc' (22 rows, all under 'ion channel  other'); the single-row
        'other-unique' (class 440), 'camk-unique' (1715) and 'ste-unique' (1714), 1 component each;
        and 'unknown', 'u-', 'i-', 'm-', 'pkc-unclassified', 'cdk-unclassified'. Treating any of
        these as a family match is the defect most likely to silently inflate a frequent-hitter
        "shared family" rate: with the three 'X other' buckets missing, human cyclin-B1 (CHEMBL2412)
        and *Plasmodium falciparum* cytochrome b (CHEMBL1777) came back `shared: True` at level 1.
        """
        return str(token or "").strip().lower() in UNSPECIFIC_CLASS_TOKENS

    def target_classifications(self, target_chembl_ids, batch=40, component_batch=80):
        """Protein-family assignment for a list of ChEMBL target ids, via their components.

        Returns a dict with:

        * ``by_target[tid]`` — ``{"target_chembl_id", "target_type", "pref_name", "organism",
          "n_components", "components": [{"component_id", "accession", "class_ids",
          "lineages": [[token, ...], ...], "unknown_class_ids", "max_level"}], "class_ids",
          "lineages", "unresolved_class_ids", "max_level", "single_component", "classified",
          "all_unspecific"}``. `lineages` is a **list**: a
          multi-component target has one per component, and 20 of 1,000 sampled components carry two
          classifications in different lineages on their own.
        * ``unmapped`` / ``n_unmapped`` — well-formed target ids ChEMBL did not return at all.
        * ``invalid`` / ``n_invalid`` — inputs that are not ChEMBL identifiers at all (`None`, `''`,
          `0`, a dict). They are reported as the repr of what was passed and never as `unmapped`,
          because "you passed junk" and "ChEMBL does not know this target" are different answers.
        * ``unresolved`` — target ids whose batch kept failing (a collection failure, not a negative).
        * ``n_multi_component``, ``n_no_component``, ``n_single_component`` — a target with 0 or >1
          components **has no single family**, and on quercetin's 49-target panel that is 8 of 49
          (5 with no component, 3 multi-component). A client that returned one family per target would
          be lying about those.
        * ``unspecific_tokens_in_force`` / ``undeclared_unspecific_tokens`` — the placeholder set this
          call decided with (declared constant ∪ derived from the fetched table) and the tokens the
          table justifies that `UNSPECIFIC_CLASS_TOKENS` does not list (``[]`` on 2026-10-17). The
          second is a staleness signal, not an error: those tokens are already treated as unspecific.
        * ``n_unspecific_only`` — targets classified, but only to a placeholder token such as
          'unclassified', 'cytosolic other' or 'other'. ``n_no_classification`` — targets with no lineage at all (which
          includes every component-less target). ``n_unresolved_class`` — targets whose components
          carry `protein_classification_id`s that are **not in the fetched table**, so the lineage
          could not be looked up; `unknown_class_ids` lists them. ``n_unclassified`` is the sum of
          the three: targets with no usable family assignment. They are kept apart because "no
          component", "not classified", "classified as Unclassified" and "I could not resolve this
          class id" are four different facts, and only the last is a collection failure. (It is 0
          against the complete 905-row table; it exists so a future gap cannot read as a negative.)
        * ``level_histogram`` — ``{level: n_targets whose deepest lineage reaches it}``; on the
          quercetin panel the component depths run 1,2,3,4,5,6 with 5 of 47 components stopping at
          level 1, which is why every comparison has to name a level.
        * ``n_components``, ``n_components_unclassified``, ``component_level_histogram``,
          ``n_components_unknown_class`` — all four over **distinct `component_id`s**, so the
          histogram sums to `n_components` exactly. One component can belong to several targets
          (components 699, 1946 and 2389 each belong to two of quercetin's 49 targets), and counting
          once per owning target made the histogram sum to 50 against `n_components` 47 and inflated
          the level-5 count from 22 to 24 — two numbers with different denominators in one dict.

        No exact-match filter is used here (both pulls are `__in` batches), so the defense is a subset
        assertion: a dropped `__in` would return arbitrary rows out of 12,986 components, and that is
        checked rather than trusted.
        """
        ids, invalid = _clean_ids(target_chembl_ids)
        seen = set(ids)
        trecs, unresolved = self._batched_in("target", "targets", "target_chembl_id", ids, batch,
                                             max_per_value=2)
        by_id = {}
        for r in trecs:
            tid = r.get("target_chembl_id")
            if tid is None:
                continue
            if tid not in seen:
                raise RuntimeError(
                    f"ChEMBL target_chembl_id__in returned {tid}, which was not requested. The "
                    "endpoint drops unrecognised filters silently and answers 200 with the unfiltered "
                    "set, so treat this as a filter failure, not as data.")
            by_id[tid] = r

        comp_ids, comp_owner = [], {}
        for tid, r in by_id.items():
            for c in (r.get("target_components") or []):
                cid = c.get("component_id")
                if cid is None:
                    continue
                comp_owner.setdefault(int(cid), []).append(tid)
                comp_ids.append(int(cid))
        comp_ids = sorted(set(comp_ids))
        crecs, comp_unresolved = self._batched_in(
            "target_component", "target_components", "component_id",
            [str(c) for c in comp_ids], component_batch, max_per_value=2,
            only="component_id,accession,protein_classifications")
        wanted_comps = set(comp_ids)
        comps = {}
        for r in crecs:
            cid = r.get("component_id")
            if cid is None:
                continue
            if int(cid) not in wanted_comps:
                raise RuntimeError(
                    f"ChEMBL component_id__in returned component {cid}, which was not requested. "
                    "The endpoint returns the unfiltered 12,986-component set when it drops a "
                    "parameter, so treat this as a filter failure, not as data.")
            comps[int(cid)] = r

        table = self.protein_classifications()
        out, lvl_hist, comp_lvl_hist = {}, {}, {}
        # keyed by component_id so the component counters share n_components' denominator
        comp_depth, comp_unspecific, comp_unknown = {}, set(), set()
        n_multi = n_none = n_single = 0
        n_unspecific_only = n_no_classification = n_unresolved_class = 0
        for tid in ids:
            rec = by_id.get(tid)
            if rec is None:
                continue
            comp_out = []
            for c in (rec.get("target_components") or []):
                cid = c.get("component_id")
                cr = comps.get(int(cid)) if cid is not None else None
                class_ids = [int(p["protein_classification_id"])
                             for p in ((cr or {}).get("protein_classifications") or [])
                             if p.get("protein_classification_id") is not None]
                lineages = [table[i]["lineage"] for i in class_ids if i in table]
                unknown = [i for i in class_ids if i not in table]
                cmax = max((len(l) for l in lineages), default=0)
                if cid is not None:
                    comp_depth[int(cid)] = cmax
                    if lineages and all(self._unspecific(l[0]) and len(l) == 1
                                        for l in lineages):
                        comp_unspecific.add(int(cid))
                    if unknown:
                        comp_unknown.add(int(cid))
                comp_out.append({"component_id": int(cid) if cid is not None else None,
                                 "accession": (cr or c).get("accession"),
                                 "class_ids": class_ids, "lineages": lineages,
                                 "unknown_class_ids": unknown, "max_level": cmax})
            n_comp = len(comp_out)
            if n_comp == 0:
                n_none += 1
            elif n_comp == 1:
                n_single += 1
            else:
                n_multi += 1
            lineages = [l for c in comp_out for l in c["lineages"]]
            class_ids = sorted({i for c in comp_out for i in c["class_ids"]})
            unresolved_cls = sorted({i for c in comp_out for i in c["unknown_class_ids"]})
            tmax = max((len(l) for l in lineages), default=0)
            lvl_hist[tmax] = lvl_hist.get(tmax, 0) + 1
            all_unspecific = bool(lineages) and all(
                all(self._unspecific(tok) for tok in l) for l in lineages)
            if all_unspecific:
                n_unspecific_only += 1
            elif not lineages and unresolved_cls:
                n_unresolved_class += 1
            elif not lineages:
                n_no_classification += 1
            out[tid] = {"target_chembl_id": tid, "target_type": rec.get("target_type"),
                        "pref_name": rec.get("pref_name"), "organism": rec.get("organism"),
                        "n_components": n_comp, "components": comp_out,
                        "class_ids": class_ids, "lineages": lineages,
                        "unresolved_class_ids": unresolved_cls, "max_level": tmax,
                        "single_component": n_comp == 1, "classified": bool(lineages),
                        "all_unspecific": all_unspecific}
        for cmax in comp_depth.values():
            comp_lvl_hist[cmax] = comp_lvl_hist.get(cmax, 0) + 1
        unmapped = [t for t in ids if t not in out and t not in unresolved]
        return {"by_target": out, "n_requested": len(ids),
                "unmapped": unmapped, "n_unmapped": len(unmapped),
                "invalid": invalid, "n_invalid": len(invalid),
                "unresolved": sorted(set(unresolved)), "n_unresolved": len(set(unresolved)),
                "component_unresolved": sorted(set(comp_unresolved)),
                "n_multi_component": n_multi, "n_no_component": n_none,
                "n_single_component": n_single,
                "n_unspecific_only": n_unspecific_only,
                "n_no_classification": n_no_classification,
                "n_unresolved_class": n_unresolved_class,
                "unknown_class_ids": sorted({i for r in out.values()
                                             for i in r["unresolved_class_ids"]}),
                "n_unclassified": n_unspecific_only + n_no_classification + n_unresolved_class,
                "n_components": len(comp_ids),
                "n_components_unclassified": len(comp_unspecific),
                "n_components_unknown_class": len(comp_unknown),
                "level_histogram": dict(sorted(lvl_hist.items())),
                "component_level_histogram": dict(sorted(comp_lvl_hist.items())),
                "unspecific_tokens_in_force": sorted(self.unspecific_tokens()),
                "undeclared_unspecific_tokens": sorted(
                    frozenset(getattr(self, "_pc_derived_unspecific", frozenset()))
                    - frozenset(UNSPECIFIC_CLASS_TOKENS)),
                "note": ("a target with 0 or >1 components has no single protein family; "
                         "'unclassified' (protein_class_id 601) and the catch-all buckets "
                         "'cytosolic other', 'nuclear other', 'membrane other', 'other' and 'misc' "
                         "are not family matches; the component counters are over distinct "
                         "component_ids, so component_level_histogram sums to n_components. "
                         "undeclared_unspecific_tokens is non-empty only when the fetched release "
                         "has residual buckets UNSPECIFIC_CLASS_TOKENS does not list; they are "
                         "already treated as unspecific, but the constant needs re-measuring")}

    def families_at_level(self, target_record, level):
        """The families one `by_target` record occupies at `level`, as lineage PREFIXES.

        `target_record` is a value from ``target_classifications()["by_target"]`` (or any dict with a
        `lineages` list). Returns a sorted list of ``family_key(lineage, level)`` strings — the whole
        lineage from the root down to `level` in ChEMBL's own double-space spelling, e.g.
        ``'enzyme  kinase  protein kinase'`` — because **the bare token at an index is not a family**:
        'peptide' at level 3 belongs to both ``membrane receptor  7tm1`` and
        ``membrane receptor  7tm2``, so comparing tokens called a class-A and a class-B GPCR one
        family. The token alone is ``key.split("  ")[-1]`` if a label is wanted for a figure.

        A lineage shallower than `level` contributes nothing — that is an undecidable comparison, not
        a mismatch — and a prefix whose token *at this level* is unspecific contributes nothing either
        (a deeper prefix below a placeholder still counts: CFTR drops out at level 2,
        'ion channel  other', but keeps 'ion channel  other  chloride' at level 3). "Unspecific" means
        `unspecific_tokens()`, i.e. `UNSPECIFIC_CLASS_TOKENS` unioned with the buckets derived from the
        fetched table — so at level 1 ``cytosolic other``, ``nuclear other`` and ``membrane other``
        (720 of 12,912 PROTEIN components) drop out, which is why cyclin-B1 and *P. falciparum*
        cytochrome b no longer share a level-1 family. This method **never fetches**, so on a client
        that has not pulled the table the set is the declared constant alone.
        """
        lvl = int(level)
        bound = self._level_bound()
        if lvl < 1 or lvl > bound:
            raise ValueError(
                f"level must be 1..{bound}; level 0 is the shared root 'Protein class' that "
                "every classified protein occupies, so a level-0 'shared family' is always true and "
                "means nothing.")
        keys = {family_key(l, lvl) for l in (target_record.get("lineages") or []) if len(l) >= lvl}
        return sorted(k for k in keys
                      if not self._unspecific(k.split(LINEAGE_SEP)[-1]))

    def shared_family(self, target_a, target_b, level=3, classifications=None):
        """Do two ChEMBL targets share a protein family at `level` of the classification hierarchy?

        Returns ``{"target_a", "target_b", "level", "shared", "reason", "families_a", "families_b",
        "shared_families"}``. **`shared` is tri-state**: `True`, `False`, or `None` when the question
        cannot be answered for this pair — which is the whole point. `reason` is one of:

        * ``shared_family`` / ``no_shared_family`` — decided.
        * ``not_found`` — a target id ChEMBL did not return.
        * ``no_component`` — a target with no protein component (ORGANISM, CELL-LINE, NO TARGET,
          UNCHECKED, NON-MOLECULAR); it has no family, and 5 of quercetin's 49 targets are like this.
        * ``multi_component`` — a target with several components, so it has several families; the
          `families_*` lists are still returned and a caller may decide what overlap means, but this
          client will not pretend there is one family. 3 of quercetin's 49 targets are like this.
          `multi_component_targets` names the side(s) responsible, and this reason is checked **before**
          the level-reach branch below: casein kinase 2 (CHEMBL3832943, 4 components) against VEGFR2
          at level 4 used to answer `unspecific_at_level` and at level 6 `below_level`, both less
          specific than the data supports. Where the level answer also applies it is kept in
          `reason_detail`.
        * ``unclassified`` — no classification at all on either side.
        * ``unspecific_only`` — the only assignment is a placeholder such as 'unclassified'
          (protein_class_id 601, 18.8% of ChEMBL's PROTEIN components) or the catch-all 'other'.
          **Two unclassified targets do not share a family.**
        * ``below_level`` — at least one target is classified, but not as deep as `level` (5 of
          quercetin's 47 components stop at level 1).
        * ``unspecific_at_level`` — both targets reach `level`, but the family there is a placeholder
          ('other', 'misc', 'unclassified'). CFTR (``ion channel  other  chloride  cftr``) and
          Annexin A1 (``ion channel  other  annexin``) are this at level 2 and decidable at level 3;
          reporting them as `below_level` would claim they are not classified that deep, which is
          false.
        * ``unresolved_class`` — a component carries a `protein_classification_id` absent from the
          fetched table, so the lineage could not be looked up. A collection failure, not a negative.
        * ``invalid_id`` — an input that is not a ChEMBL identifier; no request is made. `invalid`
          lists the repr of what was passed and the corresponding `target_a`/`target_b` is `None`,
          not the ``'NONE'`` that ``str(None).strip().upper()`` produces: echoing that back would
          present the caller's own mistake as an identifier ChEMBL was asked about.

        `families_a`, `families_b` and `shared_families` are lineage **prefixes**
        (``'enzyme  kinase  protein kinase'``), not bare tokens — see `families_at_level`.

        `level` must be 1..6 (the fetched table's own depth); `level=0` raises, because every
        classified protein sits under the single root and a level-0 match is vacuous. Pass
        `classifications` (a `target_classifications()` result) to decide many pairs without
        refetching.
        """
        # Each side is cleaned on its own so the result can echo the id that WAS an id and `None` for
        # the one that never was: str(None).strip().upper() is 'NONE', and putting that in `target_a`
        # presented the caller's own mistake as a ChEMBL identifier.
        ids_a, inv_a = _clean_ids([target_a])
        ids_b, inv_b = _clean_ids([target_b])
        a = ids_a[0] if ids_a else None
        b = ids_b[0] if ids_b else None
        lvl = int(level)
        # The bound must come from the fetched table, so fetch it before validating (the call is
        # memoised and this method goes to the network anyway). Validating first meant the first
        # shared_family(level=7) on a fresh client was rejected against the stale MAX_CLASS_LEVEL
        # constant even where the live table had a level-7 class, and only a later call succeeded.
        self.protein_classifications()
        bound = self._level_bound()
        if lvl < 1 or lvl > bound:
            raise ValueError(f"level must be 1..{bound}; level 0 is the shared root and is vacuous")
        res = {"target_a": a, "target_b": b, "level": lvl, "shared": None, "reason": None,
               "families_a": [], "families_b": [], "shared_families": []}
        invalid = inv_a + inv_b
        if invalid:
            res["reason"], res["invalid"] = "invalid_id", invalid
            return res
        cl = classifications or self.target_classifications([a, b])
        ra, rb = cl["by_target"].get(a), cl["by_target"].get(b)
        if ra is None or rb is None:
            res["reason"] = "not_found"
            return res
        if ra["n_components"] == 0 or rb["n_components"] == 0:
            res["reason"] = "no_component"
            return res
        if any(not r["classified"] and r.get("unresolved_class_ids") for r in (ra, rb)):
            res["reason"] = "unresolved_class"
            res["unresolved_class_ids"] = sorted(set(ra.get("unresolved_class_ids") or []) |
                                                 set(rb.get("unresolved_class_ids") or []))
            return res
        if not ra["classified"] or not rb["classified"]:
            res["reason"] = "unclassified"
            return res
        fa, fb = self.families_at_level(ra, lvl), self.families_at_level(rb, lvl)
        res["families_a"], res["families_b"] = fa, fb
        res["shared_families"] = sorted(set(fa) & set(fb))
        if ra["all_unspecific"] or rb["all_unspecific"]:
            res["reason"] = "unspecific_only"
            return res
        # multi_component is checked BEFORE the level-reach branch: a target with several components
        # has several families whatever the level, and reporting a 4-component PROTEIN FAMILY as
        # 'below_level' named a less specific fact than the data supports. The level-reach answer is
        # not thrown away — it is kept in `reason_detail`, because both are true.
        if ra["n_components"] > 1 or rb["n_components"] > 1:
            res["reason"] = "multi_component"
            res["multi_component_targets"] = [t for t, r in ((a, ra), (b, rb))
                                              if r["n_components"] > 1]
            if not fa or not fb:
                reaches = [any(len(l) >= lvl for l in (r.get("lineages") or [])) for r in (ra, rb)]
                res["reason_detail"] = "unspecific_at_level" if all(reaches) else "below_level"
            return res
        if not fa or not fb:
            reaches = [any(len(l) >= lvl for l in (r.get("lineages") or [])) for r in (ra, rb)]
            res["reason"] = "unspecific_at_level" if all(reaches) else "below_level"
            return res
        res["shared"] = bool(res["shared_families"])
        res["reason"] = "shared_family" if res["shared"] else "no_shared_family"
        return res

    def family_partition(self, target_chembl_ids, level=3, classifications=None):
        """Group a target panel into protein families at one level — the frequent-hitter question.

        Returns ``{"level", "groups": {family_key: [target_chembl_id, ...]}, "n_families",
        "n_decidable", "decidable": [...], "undecidable": {tid: reason}, "n_undecidable",
        "reason_counts", "n_pairs_decidable", "n_pairs_shared", "frac_pairs_shared", "invalid",
        "cluster_field", "resampling_unit", "n_resampling_units", "pair_ci_method",
        "unspecific_tokens_in_force", "undeclared_unspecific_tokens"}``. A group key is
        the lineage **prefix** (``'enzyme  kinase  protein kinase'``), not the bare token: keying on
        the token merged ``membrane receptor  7tm1  peptide`` with
        ``membrane receptor  7tm2  peptide`` into one level-3 "family", which makes a promiscuous
        compound look selective.

        "Does this compound hit unrelated targets?" becomes: how many families does its target panel
        occupy at a named level, over how many targets the question could be asked at all. A
        multi-component target joins every family of its components and is **also** listed in
        `undecidable` with reason `multi_component`, so it is never counted as one family silently.
        `undecidable` reasons are the `shared_family` reasons, with the same precedence:
        `multi_component` is decided before the level-reach reasons, because a target with several
        components has several families at every level. `no_component`, `unspecific_only`,
        `below_level` and `unspecific_at_level` targets are excluded from `groups` entirely rather
        than pooled into a spurious "unclassified family" that would make unrelated targets look
        related. `unspecific_at_level` is kept distinct from `below_level`: a target whose only family
        at this level is 'other' *is* classified deeper, and saying otherwise is a false claim.

        `unspecific_tokens_in_force` is the placeholder set this call actually used — the declared
        `UNSPECIFIC_CLASS_TOKENS` unioned with what the fetched table itself declares residual — and
        `undeclared_unspecific_tokens` is non-empty when the release has buckets the constant does not
        list. **A brief must report which set it relied on**, because the set is what decides whether
        a frequent-hitter fraction is a measurement or an artefact of three catch-all classes.

        **`frac_pairs_shared` cannot be clustered, and `cluster_field` is `None` for that reason.**
        The pairs are not independent — n decidable targets give n(n-1)/2 of them, carrying n
        targets' worth of information — but each pair has *two* targets while
        ``stats.bootstrap_ci(..., cluster=...)`` takes **one** label per row, so no single-unit
        clustering of the pair list exists. Clustering on "the pair's first target" is not a
        resampling scheme and measurably understates the interval: on quercetin's level-2 panel
        (36 decidable targets, 630 pairs, `frac_pairs_shared` 0.1905) it gives [0.145, 0.232] against
        [0.116, 0.285] from `family_pair_ci(..., seed=0, n_boot=2000)`, roughly half the width and
        excluding the upper bound, while iid over pairs gives [0.162, 0.222]. The independent unit is
        the **target** (`resampling_unit`): resample the `decidable` targets with replacement and
        recompute every pair inside each resample, which is what `family_pair_ci()` does. Do not hand
        this fraction to `bootstrap_ci` as rows under any cluster label.
        """
        lvl = int(level)
        self.protein_classifications()   # so the bound and the placeholder set are the live ones
        bound = self._level_bound()
        if lvl < 1 or lvl > bound:
            raise ValueError(f"level must be 1..{bound}; level 0 is the shared root and is vacuous")
        ids, invalid = _clean_ids(target_chembl_ids)
        cl = classifications or self.target_classifications(ids)
        groups, undecidable, decidable = {}, {}, []
        for tid in ids:
            rec = cl["by_target"].get(tid)
            if rec is None:
                undecidable[tid] = "not_found"
                continue
            if rec["n_components"] == 0:
                undecidable[tid] = "no_component"
                continue
            if not rec["classified"]:
                undecidable[tid] = ("unresolved_class" if rec.get("unresolved_class_ids")
                                    else "unclassified")
                continue
            if rec["all_unspecific"]:
                undecidable[tid] = "unspecific_only"
                continue
            fams = self.families_at_level(rec, lvl)
            for f in fams:
                groups.setdefault(f, []).append(tid)
            # multi_component first, for the same reason as in shared_family: a target with several
            # components has several families whatever the level, so 'below_level' understated it.
            if rec["n_components"] > 1:
                undecidable[tid] = "multi_component"
            elif not fams:
                undecidable[tid] = ("unspecific_at_level"
                                    if any(len(l) >= lvl for l in (rec.get("lineages") or []))
                                    else "below_level")
            else:
                decidable.append(tid)
        n_pairs = n_shared = 0
        for i, a in enumerate(decidable):
            fa = set(self.families_at_level(cl["by_target"][a], lvl))
            for b in decidable[i + 1:]:
                n_pairs += 1
                if fa & set(self.families_at_level(cl["by_target"][b], lvl)):
                    n_shared += 1
        reason_counts = {}
        for r in undecidable.values():
            reason_counts[r] = reason_counts.get(r, 0) + 1
        return {"level": lvl, "groups": {k: sorted(v) for k, v in sorted(groups.items())},
                "n_families": len(groups), "n_requested": len(ids),
                "decidable": decidable, "n_decidable": len(decidable),
                "undecidable": undecidable, "n_undecidable": len(undecidable),
                "reason_counts": dict(sorted(reason_counts.items())),
                "invalid": invalid, "n_invalid": len(invalid),
                "n_pairs_decidable": n_pairs, "n_pairs_shared": n_shared,
                "frac_pairs_shared": (n_shared / n_pairs) if n_pairs else None,
                "cluster_field": None,
                "resampling_unit": "target_chembl_id",
                "n_resampling_units": len(decidable),
                "pair_ci_method": "ChEMBL.family_pair_ci",
                "unspecific_tokens_in_force": sorted(self.unspecific_tokens()),
                "undeclared_unspecific_tokens": sorted(
                    frozenset(getattr(self, "_pc_derived_unspecific", frozenset()))
                    - frozenset(UNSPECIFIC_CLASS_TOKENS)),
                "note": ("target pairs are not independent: n single-component targets give "
                         "n(n-1)/2 pairs carrying n targets' worth of information. There is no "
                         "per-pair cluster label (a pair has two targets), so cluster_field is None: "
                         "use family_pair_ci(), which resamples targets and recomputes the pairs")}

    def family_pair_ci(self, target_chembl_ids, level=3, classifications=None, n_boot=2000,
                       seed=0, alpha=0.05, partition=None):
        """Bootstrap interval for `family_partition`'s `frac_pairs_shared`, resampling TARGETS.

        Returns ``{"level", "estimate", "ci", "alpha", "n_units", "n_pairs", "n_boot", "seed",
        "unit", "n_degenerate_resamples", "method"}``, with `ci` a percentile interval.

        This exists because the pairwise fraction has no row-level cluster label: a pair has two
        targets, so there is nothing to pass as `cluster=` to `stats.bootstrap_ci`, and clustering on
        one of a pair's two targets is not a resampling scheme. The independent unit is the target,
        so each of `n_boot` resamples draws `n_units` targets with replacement and recomputes the
        shared-family fraction over all pairs **of distinct drawn targets** — a target drawn twice
        would otherwise pair with its own copy and share a family by construction, biasing the
        fraction upward — on quercetin's level-2 panel, keeping self-pairs moves the interval from
        [0.116, 0.285] to [0.141, 0.306] (seed 0, n_boot 2000, measured 2026-10-17). Resamples that
        leave fewer than two distinct targets yield no pairs and are skipped, counted in
        `n_degenerate_resamples`; a panel with one decidable target gives `ci: None`, which is the
        honest answer rather than a point.

        Seeded (`seed=0` by default) so a re-run reproduces the interval exactly, as the
        reproducibility rule requires. `n_units` is the number of *targets*, which is the `n` a brief
        should report next to this interval — never the pair count.
        """
        p = partition or self.family_partition(target_chembl_ids, level=level,
                                               classifications=classifications)
        cl = classifications or self.target_classifications(p["decidable"])
        units = list(p["decidable"])
        fams = {t: set(self.families_at_level(cl["by_target"][t], p["level"])) for t in units}

        def frac(sample):
            n_pairs = n_shared = 0
            for i, a in enumerate(sample):
                for b in sample[i + 1:]:
                    if a == b:
                        continue
                    n_pairs += 1
                    if fams[a] & fams[b]:
                        n_shared += 1
            return (n_shared / n_pairs) if n_pairs else None

        rng = random.Random(seed)
        boots, degenerate = [], 0
        if len(units) >= 2:
            for _ in range(int(n_boot)):
                f = frac([units[rng.randrange(len(units))] for _ in units])
                if f is None:
                    degenerate += 1
                else:
                    boots.append(f)
        boots.sort()
        lo = hi = None
        if boots:
            lo = boots[int((alpha / 2) * (len(boots) - 1))]
            hi = boots[int((1 - alpha / 2) * (len(boots) - 1))]
        return {"level": p["level"], "estimate": p["frac_pairs_shared"],
                "ci": [lo, hi] if boots else None, "alpha": alpha,
                "n_units": len(units), "n_pairs": p["n_pairs_decidable"],
                "n_boot": int(n_boot), "n_degenerate_resamples": degenerate, "seed": seed,
                "unit": "target_chembl_id",
                "method": ("percentile bootstrap over targets (the independent unit), recomputing "
                           "all pairs of distinct drawn targets in each resample; pairs are not "
                           "resampled and self-pairs are excluded")}

    # ---- documents & dating -------------------------------------------------
    def documents(self, document_chembl_ids, batch=50,
                  only="document_chembl_id,year,doc_type,src_id,journal,title,chembl_release"):
        """Document records for a list of ChEMBL document ids, batched. The year axis for activities.

        Returns ``{"by_document": {did: {"document_chembl_id", "year", "doc_type", "src_id",
        "journal", "title", "release", "release_date", "release_year"}}, "unmapped", "n_unmapped",
        "invalid", "n_invalid", "unresolved", "n_requested", "n_no_year", "no_year",
        "n_no_year_recoverable_release", "year_histogram", "doc_type_counts",
        "n_by_doc_type_no_year"}``. `invalid` holds inputs that are not ChEMBL identifiers at all
        (`None`, `0`, a dict), which must not be reported as ids ChEMBL could not find.

        **`year` is a publication year, not a measurement date**, and for a deposited screening set it
        is routinely absent: 189 of 465 `DATASET` documents (40.6%) have no year, against 0 of 93,488
        `PUBLICATION` and 0 of 7,145 `PATENT`. `release_year` is derived from
        `chembl_release.creation_date` and is a **deposition release date** — when ChEMBL published the
        deposit, a lower bound on when the work was done, and shared by every deposit in that release
        (GSK Tres Cantos and "Antiprotozoal Activity Profiling of Approved Drugs" both read
        2016-02-01). It is reported separately and never written into `year`.

        `unmapped` and `no_year` are deliberately different lists. A document id ChEMBL does not know
        **silently disappears from a `__in` batch with HTTP 200** (asking for three ids, one of them
        bogus, returns `total_count` 2 and no error), so "we could not look it up" must not be
        reported as "it has no year".
        """
        ids, invalid = _clean_ids(document_chembl_ids)
        seen = set(ids)
        recs, unresolved = self._batched_in("document", "documents", "document_chembl_id", ids,
                                            batch, max_per_value=2, only=only)
        by, yhist, dtypes, dt_no_year = {}, {}, {}, {}
        for r in recs:
            did = r.get("document_chembl_id")
            if did is None:
                continue
            if did not in seen:
                raise RuntimeError(
                    f"ChEMBL document_chembl_id__in returned {did}, which was not requested. The "
                    "endpoint answers an unrecognised filter with the unfiltered 101,100-document "
                    "set and HTTP 200, so treat this as a filter failure, not as data.")
            rel = r.get("chembl_release") or {}
            rdate = rel.get("creation_date")
            ryear = int(str(rdate)[:4]) if rdate and str(rdate)[:4].isdigit() else None
            year = r.get("year")
            by[did] = {"document_chembl_id": did, "year": int(year) if year is not None else None,
                       "doc_type": r.get("doc_type"), "src_id": r.get("src_id"),
                       "journal": r.get("journal"), "title": r.get("title"),
                       "release": rel.get("chembl_release"), "release_date": rdate,
                       "release_year": ryear}
            dt = r.get("doc_type")
            dtypes[dt] = dtypes.get(dt, 0) + 1
            if year is None:
                dt_no_year[dt] = dt_no_year.get(dt, 0) + 1
            else:
                yhist[int(year)] = yhist.get(int(year), 0) + 1
        no_year = sorted(d for d, v in by.items() if v["year"] is None)
        unmapped = [d for d in ids if d not in by and d not in unresolved]
        return {"by_document": by, "n_requested": len(ids),
                "unmapped": unmapped, "n_unmapped": len(unmapped),
                "invalid": invalid, "n_invalid": len(invalid),
                "unresolved": sorted(set(unresolved)), "n_unresolved": len(set(unresolved)),
                "no_year": no_year, "n_no_year": len(no_year),
                "n_no_year_recoverable_release": sum(
                    1 for d in no_year if by[d]["release_year"] is not None),
                "year_histogram": dict(sorted(yhist.items())),
                "doc_type_counts": dict(sorted(dtypes.items(), key=lambda x: str(x[0]))),
                "n_by_doc_type_no_year": dict(sorted(dt_no_year.items(), key=lambda x: str(x[0]))),
                "note": ("year is a publication year, not a measurement date; release_year comes from "
                         "chembl_release.creation_date and is a deposition release date, a lower "
                         "bound shared by every deposit in that release")}

    def activity_years(self, activities, use_release_fallback=False, batch=50):
        """Place activity rows on a year axis through their source documents.

        Returns ``(records, info)``. Each record is a copy of the activity with ``year`` (int or None)
        and ``year_source`` added, where `year_source` is one of:

        * ``activity_row`` — the activity's own non-null `document_year`. **ChEMBL activity rows
          already carry this field**, so the document lookup is a fallback, not the primary path.
        * ``document`` — the document's `year` where the activity row's was null. Measured on real
          data this recovers **nothing**: the documents those rows point at are precisely the ones
          with `year: null`, so expect `n_recovered_from_document == 0` and treat a non-zero value as
          news rather than as the normal case.
        * ``document_release`` — only with ``use_release_fallback=True``: the year of
          `chembl_release.creation_date`. A deposition release year, not a publication or measurement
          year. All 8 undated *T. cruzi* source documents have one.
        * ``none`` — still undated. These rows cannot go on a year axis and must be reported, not
          dropped silently.

        `info` carries ``n_activities, n_dated, n_undated, frac_undated, n_documents,
        n_documents_no_year, n_documents_unmapped, n_recovered_from_document,
        n_recovered_from_release, largest_document, n_rows_largest_document,
        frac_rows_largest_document, n_rows_no_document, n_documents_dated, year_range,
        cluster_field``.

        **Clustering, which decides whether any interval over these rows is real.** Activities are
        clustered by document, hard: `CHEMBL1201862` ("PubChem BioAssay data set", DATASET, no year)
        alone carries 7,434,992 of ChEMBL's 24,527,044 activity rows (30.3%), and the 36,370 undated
        *T. cruzi* rows come from **12 distinct documents** with 30,595 (84.1%) in that one document.
        So `cluster_field` is ``"document_chembl_id"``: pass
        ``cluster=[r["document_chembl_id"] for r in records]`` to
        ``stats.bootstrap_ci(..., cluster=...)``. An iid interval over tens of thousands of rows that
        carry a dozen documents' worth of information is fake precision, and this is the population
        where that happens.

        Rows with **no** `document_chembl_id` cannot be clustered at all; they are counted in
        `n_rows_no_document` and excluded from `n_documents`, `largest_document` and
        `n_rows_largest_document`, which otherwise reported the missing id as the modal "document"
        and so answered `largest_document: None` with `n_rows_largest_document: 0` — losing the
        clustering warning on exactly the pulls that need it. `frac_rows_largest_document` keeps all
        rows in its denominator, so it is the share of the whole pull.
        """
        acts = list(activities)
        need = sorted({a.get("document_chembl_id") for a in acts
                       if a.get("document_chembl_id") and a.get("document_year") in (None, "")})
        docs = self.documents(need, batch=batch) if need else {
            "by_document": {}, "unmapped": [], "n_unmapped": 0, "n_no_year": 0, "no_year": []}
        out, per_doc = [], {}
        n_doc = n_rel = n_no_doc = 0
        for a in acts:
            rec = dict(a)
            did = a.get("document_chembl_id")
            if did:
                per_doc[did] = per_doc.get(did, 0) + 1
            else:
                n_no_doc += 1
            y = a.get("document_year")
            if y not in (None, ""):
                rec["year"], rec["year_source"] = int(y), "activity_row"
            else:
                d = docs["by_document"].get(did) if did else None
                if d and d.get("year") is not None:
                    rec["year"], rec["year_source"] = int(d["year"]), "document"
                    n_doc += 1
                elif use_release_fallback and d and d.get("release_year") is not None:
                    rec["year"], rec["year_source"] = int(d["release_year"]), "document_release"
                    n_rel += 1
                else:
                    rec["year"], rec["year_source"] = None, "none"
            out.append(rec)
        dated = [r for r in out if r["year"] is not None]
        years = [r["year"] for r in dated]
        largest = max(per_doc.items(), key=lambda kv: kv[1])[0] if per_doc else None
        info = {"n_activities": len(out), "n_dated": len(dated), "n_undated": len(out) - len(dated),
                "frac_undated": ((len(out) - len(dated)) / len(out)) if out else None,
                "n_documents": len(per_doc),
                "n_documents_looked_up": len(need),
                "n_documents_no_year": docs.get("n_no_year", 0),
                "n_documents_unmapped": docs.get("n_unmapped", 0),
                "n_recovered_from_document": n_doc, "n_recovered_from_release": n_rel,
                "use_release_fallback": bool(use_release_fallback),
                "largest_document": largest,
                "n_rows_largest_document": per_doc.get(largest, 0) if largest else 0,
                "frac_rows_largest_document": (per_doc.get(largest, 0) / len(out)) if out and largest else None,
                "n_rows_no_document": n_no_doc,
                "n_documents_dated": len({r.get("document_chembl_id") for r in dated if r.get("document_chembl_id")}),
                "year_range": [min(years), max(years)] if years else None,
                "cluster_field": "document_chembl_id",
                "note": ("activity rows are clustered by document (CHEMBL1201862 alone holds 30.3% of "
                         "all ChEMBL activities); pass cluster=document_chembl_id to "
                         "stats.bootstrap_ci. A document year is a publication year, not a "
                         "measurement date, and release_year is a deposition release year. Rows with "
                         "no document_chembl_id (n_rows_no_document) have no cluster at all")}
        return out, info

    def provenance(self):
        return self.c.provenance()
