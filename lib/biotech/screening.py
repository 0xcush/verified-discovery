"""Screening denominators: how many assays and targets a compound was **tested** against.

The confound this module exists to remove: ChEMBL holds *published* activity, and publication is
overwhelmingly of positive results, so "this compound is active against 12 targets" arrives with no
denominator. A compound screened against a thousand targets that hits twelve is selective; a compound
tested against twelve that hits twelve is a frequent hitter. The raw numerator cannot tell them apart,
so every promiscuity claim built on it is confounded with screening effort.

PubChem is the way in because it deposits **Inactive** outcomes, which ChEMBL does not carry. This
module is a thin analysis layer over `bio.pubchem.PubChem` — it issues no HTTP of its own, so every
request is disk-cached by `bio.http.Cached` and a replication replays identical inputs.

Everything below was measured live on 2026-10-17 against curcumin (CID 969516), the canonical frequent
hitter, and atenolol (CID 2249), the textbook cardioselective beta-1 blocker.

**Ground truth (`validate_ground_truth()` reproduces it).** Assay-level hit rate, outcome-determinate
assays only: curcumin **978/2103 = 46.50%** (Wilson 95% CI 44.38-48.64%) against atenolol
**38/1641 = 2.32%** (1.69-3.16%), a difference of **44.19 percentage points** (bootstrap 95% CI
41.92-46.36, 2000 resamples, seed 7), a 20.1-fold ratio, on comparable effort — 5213 and 2691 assays
respectively. The direction is the expected one and the intervals are nowhere near each other. At
target level the same pair is 320/766 = 41.78% against 10/697 = 1.43%.

Traps, each with the number that revealed it:

1. **A misspelt `aids_type` is silently ignored and returns the unfiltered set.** The ChEMBL defect in
   PubChem's clothing. `compound/cid/969516/aids/JSON?aids_type=active` returns 978 AIDs;
   `?aids_typ=active` — one letter short — returns HTTP 200 and **5213**, every assay the compound
   appears in, a 5.3x inflation that reads like a plausible answer. (A bad *value* is caught:
   `aids_type=zzznonsense` and even `aids_type=ACTIVE` give HTTP 400; it is the parameter *name* that
   is droppable.) `assay_counts()` therefore sends only the three literal values PubChem accepts and
   cross-checks its result against the row table, which is derived from a different endpoint.

2. **A hit rate of 0/0 is unknown, not zero.** `compound/cid/5485076/assaysummary/JSON` is HTTP 404
   "No assay data found" for a *real* compound (C35H25N6Na3O14S3) that no screening library held, and
   `compound/cid/999999999/assaysummary/JSON` is HTTP 404 for a CID that does not exist. `Cached` turns
   both into `None`, so from this endpoint alone "never screened" and "no such compound" are the same
   empty list — the InterPro-204 conflation again. Resolved by a second, different endpoint: a
   property request returns a property-less row `{"CID": 999999999}` with HTTP 200 for a bad CID but a
   real formula for 5485076. So `status` is one of `screened`, `not_screened` or `unknown_cid`, every
   hit rate is `None` rather than `0.0` whenever the denominator is 0, and `hit_rate` carries
   `denominator_known: False`. A brief that treats "never screened" as "never active" inverts the
   finding, and this is the field that stops it.

3. **Rows are clustered by assay, and more heavily by target.** For curcumin, 6114 rows over 5213
   distinct AIDs (one AID contributes up to 22 rows: panel members and multiple SIDs of the same
   compound; atenolol's worst AID carries 40), and one target accession — P05067, amyloid beta A4 —
   carries **232** rows on its own, 170 under the GeneID key this module prefers. Any interval over raw
   rows must resample the cluster: the field is `aid`, i.e.
   `stats.bootstrap_ci(rows, fn, cluster=[r["aid"] for r in rows])`, which `hit_rate(..., with_rows=True)`
   hands you pre-aligned as `cluster`. The headline estimand avoids the problem instead of correcting
   it: rows are collapsed to one record per AID (or per target) *before* the proportion is taken, so
   the Wilson interval is over assay units, not rows. Both are reported, and they differ: curcumin's
   row-level active fraction is 0.4382 (AID-clustered bootstrap CI 0.4151-0.4616, 2103 clusters)
   against 0.4650 at assay level.

4. **`Target Accession` is four namespaces in one column, so distinct accessions over-count proteins.**
   Curcumin's 916 distinct accession strings are 338 UniProt (`P49761`), 327 RefSeq (`NP_003983`), 228
   GenBank (`AAI32976`), 21 **PDB chain ids** (`1DE9_A`) and 2 unclassifiable (`578162`, `B45705`).
   Nothing here maps between them, and 66 of the 644 `Target GeneID`s that co-occur with an accession
   resolve to more than one accession string (GeneID 1198 is both `P49761` and `NP_003983`). So a
   distinct-accession count is an **upper bound** on distinct proteins. `tested_targets` keys on `Target GeneID` when present and
   falls back to the accession, reports `n_by_namespace`, and labels its own count as an upper bound.

5. **Most assays have no target at all, which is the real coverage of this denominator.** 3231 of
   curcumin's 5213 AIDs (62.0%) and 1329 of atenolol's 2691 (49.4%) carry neither an accession nor a
   GeneID — cell-based, phenotypic and panel assays. A target-level hit rate is therefore computed over
   roughly a third of the screening record, and `n_assays_without_target` is reported so that is stated
   rather than hidden. Measured target-level rates: curcumin 320/766 = 41.78%, atenolol 10/697 = 1.43%.

6. **A qHTS campaign is not a clean target panel.** 1796 of curcumin's 5213 assays (34.5%) and 487 of
   atenolol's 2691 (18.1%) have names matching counter-screen, cytotoxicity, viability,
   luciferase/reporter, aggregation or redox patterns (`COUNTERSCREEN_PATTERN`, matched on the
   depositor's `Assay Name`, which is free text — so this is a heuristic, and its count is reported,
   not quietly applied). Excluding them drops curcumin's determinate denominator from 2103 to 1436 and
   its hit rate from 46.50% to 42.83% (615/1436), and atenolol's from 1641 to 1218 and its rate from
   2.32% up to 3.12% (38/1218) — so the 20-fold contrast is not an artefact of counter-screens;
   `exclude_counterscreens=True` runs it as a sensitivity.

7. **PubChem's own active/inactive assay counts double-count the assays with both outcomes.** For
   curcumin the endpoint reports 978 active and 1171 inactive AIDs, summing to 2149, while the row
   table finds 2103 determinate assays: **46** AIDs hold both an Active and an Inactive row for the same
   compound (different SIDs or panel members). The row table resolves those to active (any Active row
   makes the assay a hit) and says so; the endpoint counts them twice.

8. **"Inactive" still is not a negative result in general, and "no row" never is.** An Inactive row
   exists only because the compound sat in a library somebody screened; 2897 of curcumin's 6114 rows
   are `Unspecified` and 629 `Inconclusive`, and those are excluded from every denominator here and
   reported as `n_assays_indeterminate`. Absence of a row means nobody looked.

9. **PAINS substructure filters do not catch frequent hitters.** Measured: curcumin, the textbook
   promiscuous compound at a 46.50% hit rate, raises **0** RDKit PAINS alerts, while quercetin raises 1
   (`catechol_A(92)`) at a similar measured rate of 41.29% (811/1964). A measured hit rate and a PAINS
   alert are different
   evidence and neither substitutes for the other; read them side by side (`selectivity(..., pains=True)`
   returns both per compound) and never call a compound clean because it has no alert.

10. **A CID is a bare integer, so the wrong kind of id returns a confident answer about the wrong
   molecule.** PubChem's CIDs, SIDs and AIDs share one numeric space with no check digit, so an SID
   pasted where a CID belongs (`hit_rate(1234)`) resolves to a real, unrelated compound and returns a
   perfectly well-formed hit rate. No post-condition can catch that, because both identifiers exist.
   `verify_cid()` round-trips a CID to its formula, title and SMILES (CID 969516 -> curcumin,
   C21H20O6) so a caller can confirm the molecule before quoting its denominator, and
   `selectivity(..., pains=True)` returns each `smiles` for the same reason. A number that returns
   data is not a number that is right.

11. **A caller's own record cap must never become a biological negative, and a short cap is as
   dangerous as an empty one.** `max_records` below 1 returns an empty row set, which looks exactly
   like "no bioactivity deposited" — the one claim this module exists to make safely — so it raises.
   But `assaysummary` returns rows in the archive's own order, not in a random one, so a *short* cap
   returns a **prefix**, and a prefix is not a sample: measured on curcumin 2026-10-17, the first 40
   rows are **0/40 active**, the first 100 are **18/92 (19.57%)** and the first 500 **90/393
   (22.90%)**, against the full record's **978/2103 (46.50%)**. Before the second repair pass,
   `hit_rate(969516, max_records=40)` therefore returned `0.0` with a Wilson 95% CI of
   (0.0, 0.0876) — an interval excluding the truth — `selectivity` ranked curcumin the *most
   selective* compound in a three-compound panel, and `compare_hit_rates` returned a difference of
   0.0 with a zero-width interval, none of them carrying a truncation field. So **any** truncated
   pull, empty or short, now gets `status: "truncated"`, a `reason` naming the cap, and
   `hit_rate: None` with `denominator_known: False` and `wilson: None`, which routes it into
   `selectivity(...)["excluded"]` and makes `compare_hit_rates(...)["comparable"]` False. The counts
   `k` and `n` are still returned, labelled as prefix counts, because a caller needs to see what the
   cap cost. **Do not pass `max_records` for a measurement**; it exists to bound a pull, and a bounded
   pull has no denominator.

12. **Two clients are not interchangeable, and value equality is not identity.** The per-process memo
   is keyed on the client, because an injected, offline or restricted client must be served its own
   rows, never rows another client fetched earlier in the process. Keying on the client *object*
   leaked across clients that compare equal (a frozen dataclass, a NamedTuple, any stub with
   `__eq__`): two stubs returning 3 and 7 rows both returned 3. The key is therefore a token minted
   per client **identity**, and the client is held by a `weakref` whose callback evicts that client's
   rows, so the memo cannot retain a per-call client and its row table for the life of the process
   (curcumin alone is 6114 dicts). A client that cannot be weak-referenced is simply not memoised,
   which costs a re-parse and retains nothing. The memo holds at most `_MEMO_MAX_ENTRIES` tables.

Not available from this source, and so not offered here: a true "number of distinct proteins tested",
because of trap 4; and any claim that an unscreened compound is inactive, because of trap 2.
"""
from __future__ import annotations

import itertools
import re
import weakref
from collections import Counter, defaultdict

import numpy as np

from bio.pubchem import PubChem

from . import stats

# PubChem's `Activity Outcome` vocabulary, as observed: Active, Inactive, Inconclusive, Unspecified,
# plus Probe (a flagged active). Only the first two and Probe carry a direction; everything else is
# indeterminate and is excluded from every denominator rather than counted as a negative.
ACTIVE_OUTCOMES = ("active", "probe")
INACTIVE_OUTCOMES = ("inactive",)

STATUS_SCREENED = "screened"
STATUS_NOT_SCREENED = "not_screened"
STATUS_UNKNOWN_CID = "unknown_cid"
# A fourth case, and the only one that is the caller's own doing: the pull was cut short, so the row
# set is a prefix of the record chosen by the request. An empty prefix says nothing about the
# compound and a short one says nothing either — curcumin's first 40 rows are 0/40 active against
# 978/2103 overall — so neither may carry a denominator. Never collapse this into `not_screened` and
# never collapse it into `screened`.
STATUS_TRUNCATED = "truncated"

# Free-text name patterns for assays that are not target panels: counter-screens, cytotoxicity and
# viability readouts, reporter/luminescence interference, aggregation and redox artefact screens, and
# cell-line growth panels. This is a heuristic over the depositor's `Assay Name`; its count is always
# reported so a caller can judge it, and excluding these is a sensitivity analysis, not the default.
COUNTERSCREEN_PATTERN = re.compile(
    r"counter.?screen|cytotox|viability|cell\s*(death|killing)|luciferase|luminescen|firefly|"
    r"autofluorescen|fluorescen.{0,20}(interferen|artifact|artefact)|thiol|aggregat|redox|"
    r"reporter|growth inhibition|antiproliferat", re.I)

# `Target Accession` namespaces, measured on curcumin 2026-10-17: 338 UniProt, 327 RefSeq protein,
# 228 GenBank, 21 PDB chain ids, 2 unclassifiable, 0 RefSeq nucleotide (916 distinct strings in all).
# Nothing in PubChem maps between them (trap 4).
_NS_PATTERNS = (
    ("pdb_chain", re.compile(r"^[0-9][A-Za-z0-9]{3}_[A-Za-z0-9]+$")),
    ("refseq_protein", re.compile(r"^[A-Z]P_\d+(\.\d+)?$")),
    ("refseq_nucleotide", re.compile(r"^[A-Z][MRC]_\d+(\.\d+)?$")),
    ("uniprot", re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]"
                           r"([A-Z][A-Z0-9]{2}[0-9])?)(\.\d+)?$")),
    ("genbank", re.compile(r"^[A-Z]{3}\d{5}(\.\d+)?$|^[A-Z]{3}\d{5,7}(\.\d+)?$")),
)

# Per-process memo of parsed row tables, keyed `(cid, max_records, client_token)`. Bounded, because
# one curcumin table is 6114 dicts and a worker that pulls many compounds would otherwise keep every
# one of them for the life of the process. Oldest entry out first.
_MEMO_MAX_ENTRIES = 128
_TABLE_CACHE: dict = {}
# `id(client) -> (token, weakref)`. The token identifies the client *object*, not its value, and the
# weakref's callback drops that client's tables when it is collected, so neither the client nor its
# rows are retained and an `id()` cannot be recycled onto a later client while its token is live.
_CLIENT_SLOTS: dict = {}
_CLIENT_TOKENS = itertools.count(1)
_DEFAULT_CLIENT = None


def classify_accession(acc):
    """Namespace of a PubChem `Target Accession` string: one of `uniprot`, `refseq_protein`,
    `refseq_nucleotide`, `genbank`, `pdb_chain` or `other`.

    PubChem mixes all of these in one column (trap 4). `1DE9_A` is a PDB chain, not a protein
    accession, and `578162` is neither. Returns `None` for an empty value.
    """
    if acc in (None, ""):
        return None
    a = str(acc).strip()
    for name, pat in _NS_PATTERNS:
        if pat.match(a):
            return name
    return "other"


def is_counterscreen_like(assay_name):
    """True when the depositor's assay name matches `COUNTERSCREEN_PATTERN` (trap 6).

    A name-text heuristic, not a curated flag: PubChem exposes no "this is a counter-screen" field, so
    this is the best available and its count must be reported beside any rate it changes.
    """
    return bool(assay_name) and bool(COUNTERSCREEN_PATTERN.search(str(assay_name)))


def _client(client=None):
    """The caller's client, or one process-wide default.

    The default is shared rather than built per call so that `hit_rate(cid)` and
    `screening_effort(cid)` with no client still hit the same memo entry (see `_memo_key`).
    """
    global _DEFAULT_CLIENT
    if client is not None:
        return client
    if _DEFAULT_CLIENT is None:
        _DEFAULT_CLIENT = PubChem()
    return _DEFAULT_CLIENT


def _drop_client(token, slot_id):
    """Forget one client: its slot and every row table memoised under its token."""
    slot = _CLIENT_SLOTS.get(slot_id)
    if slot is not None and slot[0] == token:
        del _CLIENT_SLOTS[slot_id]
    for k in [k for k in _TABLE_CACHE if k[2] == token]:
        del _TABLE_CACHE[k]


def _client_token(pc):
    """A token identifying this client **object**, or `None` when it cannot be tracked.

    Two clients are not interchangeable — an offline client, a stub, a client with a different cache
    root or a restricted one must return its own rows, not rows some other client fetched earlier in
    the same process (trap 12). Keying the memo on `(cid, max_records)` alone made an injected client
    silently unobserved; keying it on the client *object* then leaked between clients that compare
    equal, because a dict key is looked up by `__eq__`, so two stubs returning 3 and 7 rows shared
    one entry and the second was served the first's rows.

    So the key is a token minted per `id()`, with the client held by a `weakref` that (a) proves the
    `id()` still belongs to this object before reusing its token and (b) evicts this client's tables
    when it is collected, which is what keeps a per-call client and its 6114 rows from being retained
    for the life of the process. A client that cannot be weak-referenced returns `None`: it is not
    memoised at all, because a token for it could neither be verified nor evicted, and a re-parse is
    cheaper than a wrong answer or an unbounded leak.
    """
    slot = _CLIENT_SLOTS.get(id(pc))
    if slot is not None:
        token, ref = slot
        if ref() is pc:
            return token
        _drop_client(token, id(pc))     # that address now holds a different object
    try:
        weakref.ref(pc)
    except TypeError:
        return None
    token = next(_CLIENT_TOKENS)
    _CLIENT_SLOTS[id(pc)] = (
        token, weakref.ref(pc, lambda _r, t=token, i=id(pc): _drop_client(t, i)))
    return token


def _memo_key(cid, max_records, pc):
    """Memo key for one pull: the CID, the record cap and the client's identity token.

    `None` when the client cannot be tracked, which means "do not memoise this" (see `_client_token`).
    """
    token = _client_token(pc)
    return None if token is None else (int(cid), int(max_records), token)


def _memo_store(key, out):
    """Memoise one table under `key`, evicting the oldest entries past `_MEMO_MAX_ENTRIES`."""
    _TABLE_CACHE[key] = out
    while len(_TABLE_CACHE) > _MEMO_MAX_ENTRIES:
        del _TABLE_CACHE[next(iter(_TABLE_CACHE))]
    return out


def _truncated_reason(n_rows, max_records):
    """Why a truncated row set carries no denominator — the text a brief would otherwise have to guess.

    Measured on curcumin (CID 969516) 2026-10-17: the first 40 deposited rows are 0/40 active, the
    first 100 are 18/92 (19.57%) and the first 500 are 90/393 (22.90%), against 978/2103 (46.50%) for
    the full record. The prefix is biased low and monotonically so, which is what makes it a prefix
    rather than a sample.
    """
    if n_rows:
        return (f"the pull was TRUNCATED at max_records={max_records}: {n_rows} rows came back and "
                "more exist, so these rows are a PREFIX of the deposited record chosen by the "
                "request, not the compound's screening record. PubChem returns rows in the archive's "
                "order, so a prefix is not a random sample — curcumin's first 40 rows are 0/40 "
                "active where its full record is 978/2103 = 46.5% — and no hit rate, denominator or "
                "ranking may be taken from it. Raise max_records and re-run. This is NOT evidence "
                "about the compound.")
    return ("the record pull was truncated before any row was returned, so this says nothing about "
            "the compound: raise max_records and re-run. This is NOT evidence that the compound was "
            "never screened.")


def _max_records(max_records):
    """Validate the caller's record cap, which must be an integer >= 1.

    A cap below 1 returns an empty row set that is indistinguishable from "PubChem has no deposited
    bioactivity for this compound", and this module's whole purpose is that distinction (trap 2). A
    record limit is a property of the request and must never be able to manufacture a biological
    negative, so it is rejected here rather than reported as one.
    """
    try:
        n = int(max_records)
    except (TypeError, ValueError):
        raise ValueError(f"max_records must be an integer >= 1, got {max_records!r}") from None
    if n < 1:
        raise ValueError(
            f"max_records must be >= 1, got {n}: a cap of {n} returns no rows, which cannot be told "
            "apart from 'this compound was never in a screened library'. A record limit is a "
            "property of the request, never a fact about the compound.")
    return n


def _check_conf(conf):
    """Validate a confidence level before it reaches `biotech.stats`.

    `stats.wilson_ci` does not check its own `conf`: `conf=1.5` returns a `"Wilson score 150% CI"`
    over `(0.0, 1.0)` — a label no reviewer would accept and an interval covering the whole support,
    because `norm.ppf(1.25)` is NaN and the `max`/`min` clamps turn NaN into the bounds. Rejected here
    so a typo cannot reach a brief as a full-support interval.
    """
    try:
        c = float(conf)
    except (TypeError, ValueError):
        raise ValueError(f"conf must be a number in (0, 1), got {conf!r}") from None
    if not 0.0 < c < 1.0:
        raise ValueError(f"conf must be a confidence level in (0, 1) — 0.95 for a 95% interval — "
                         f"got {conf!r}")
    return c


def _int(v):
    try:
        return int(str(v).strip())
    except (TypeError, ValueError):
        return None


def _float(v):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return None


def assay_table(cid, client=None, max_records=50_000, use_memo=True):
    """Normalised screening rows for one CID, with an explicit status.

    Returns ``{"cid", "status", "reason", "rows", "n_rows", "truncated"}``. Each row is a dict with
    `aid`, `sid`, `outcome` (lower-cased), `direction` (`active` / `inactive` / `indeterminate`),
    `accession`, `accession_namespace`, `gene_id`, `target_key`, `activity_name`,
    `activity_value_um`, `assay_name`, `assay_type`, `pubmed_id`, `counterscreen_like`.

    `status` distinguishes the three cases PubChem's 404 conflates (trap 2), plus the one the caller
    creates:

    * `screened` — rows came back.
    * `not_screened` — no bioactivity deposited, but the CID resolves to a real compound. Verified by
      a *second* endpoint: a property request returns a formula. CID 5485076 is this case.
    * `unknown_cid` — the property request came back as a property-less row, PubChem's only signal
      that a CID does not exist. CID 999999999 is this case.
    * `truncated` — the pull was cut short, so the row set is the *request's* doing: a **prefix** of
      the deposited record, in the archive's order, not a sample of it. This is the status whenever
      the client reports truncation, whether the prefix is empty or 6113 rows long, because a short
      prefix is as misleading as an empty one: curcumin's first 40 rows are 0/40 active against
      978/2103 for the whole record (trap 11). `max_records < 1` is rejected outright.

    A CID is a bare integer and nothing here can tell it is the molecule you meant (trap 10) — use
    `verify_cid()` to round-trip it to a formula and SMILES before quoting its denominator.

    `target_key` is `Target GeneID` when present and the accession otherwise, because 66 of curcumin's
    644 GeneIDs map to several accession strings (trap 4).

    Memoised per process on `(cid, max_records, client identity)`, bounded to `_MEMO_MAX_ENTRIES`
    tables, so the public functions share one pull. The client is part of the key by *identity*, not
    by value: a caller's own client must never be served rows a different client fetched, including a
    stub that compares equal to another stub (trap 12). A client that cannot be weak-referenced is
    not memoised. The underlying HTTP is disk-cached regardless.
    """
    cid = int(cid)
    max_records = _max_records(max_records)
    pc = _client(client)
    key = _memo_key(cid, max_records, pc)
    memo = bool(use_memo) and key is not None
    if memo and key in _TABLE_CACHE:
        return _TABLE_CACHE[key]
    raw = pc.assay_summary(cid, max_records=max_records)
    # `bool(getattr(pc, "truncated", False))` FAILED OPEN: a client that caps its own pull and does
    # not expose a `truncated` attribute read as a complete screening record, so every rate taken over
    # its prefix was published as a rate over the deposit. A missing oracle is not a negative answer --
    # it is no answer -- so the three cases are kept apart and an unknowable one is reported, not
    # assumed. (The shipped bio.pubchem.PubChem always exposes it, so this is about injected clients
    # and stubs, which is exactly what a brief's own cached wrapper is.)
    _t = getattr(pc, "truncated", None)
    truncated = bool(_t)
    # Only when truncation is actually POSSIBLE. Fewer rows than the cap cannot be a prefix of it, so
    # a client with no oracle is still usable for every pull that came back short -- which is most of
    # them, and keeps an injected client (what a brief's own cached wrapper is) working.
    truncated_unknown = (_t is None and max_records is not None and len(raw or []) >= max_records)
    if truncated_unknown and raw:
        # Rows came back from a client that cannot say whether it capped them. Reporting a rate here
        # would be reporting a rate over an unknown denominator.
        out = {"cid": cid, "status": STATUS_TRUNCATED, "truncated": True, "truncation_unknown": True,
               # `rows: []` like the other refusal paths: a caller that reads rows gets nothing to
               # compute a rate from, rather than a prefix it would compute one over.
               "rows": [], "n_rows": 0, "n_rows_withheld": len(raw), "max_records": max_records,
               "reason": (f"{type(pc).__name__} exposes no `truncated` attribute, so whether these "
                          f"{len(raw)} rows are the whole deposited record or a prefix of it under "
                          f"max_records={max_records} cannot be established. A rate over them would be "
                          f"a rate over an unknown denominator. Use a client that reports truncation, "
                          f"or drop max_records.")}
        if memo:
            _TABLE_CACHE[key] = out
        return out
    if not raw:
        if truncated:
            # The caller's own limit, not a fact about the compound. Reporting this as
            # `not_screened` would publish a biological negative manufactured by the request.
            out = {"cid": cid, "status": STATUS_TRUNCATED,
                   "reason": _truncated_reason(0, max_records),
                   "rows": [], "n_rows": 0, "truncated": True}
            return _memo_store(key, out) if memo else out
        # HTTP 404 from assaysummary means "no deposited bioactivity" OR "no such CID"; a property
        # request on a different endpoint is what separates them.
        pc.compound_properties(cids=[cid], props=("MolecularFormula",))
        unknown = cid in [_int(c) for c in pc.unmapped_cids]
        out = {"cid": cid,
               "status": STATUS_UNKNOWN_CID if unknown else STATUS_NOT_SCREENED,
               "reason": ("PubChem has no compound record for this CID (property request returned a "
                          "property-less row)" if unknown else
                          "the compound exists but no bioactivity is deposited: it was never in a "
                          "screened library, so its screening denominator is 0 and any hit rate is "
                          "unknown, not zero"),
               "rows": [], "n_rows": 0, "truncated": False}
        return _memo_store(key, out) if memo else out
    rows = []
    for r in raw:
        outcome = (r.get("Activity Outcome") or "").strip().lower() or None
        acc = r.get("Target Accession")
        gene = r.get("Target GeneID")
        direction = ("active" if outcome in ACTIVE_OUTCOMES else
                     "inactive" if outcome in INACTIVE_OUTCOMES else "indeterminate")
        rows.append({
            "aid": _int(r.get("AID")),
            "sid": _int(r.get("SID")),
            "outcome": outcome,
            "direction": direction,
            "accession": acc,
            "accession_namespace": classify_accession(acc),
            "gene_id": str(gene).strip() if gene else None,
            "target_key": (str(gene).strip() if gene else (str(acc).strip() if acc else None)),
            "activity_name": r.get("Activity Name"),
            "activity_value_um": _float(r.get("Activity Value [uM]")),
            "assay_name": r.get("Assay Name"),
            "assay_type": r.get("Assay Type"),
            "pubmed_id": _int(r.get("PubMed ID")),
            "counterscreen_like": is_counterscreen_like(r.get("Assay Name")),
        })
    # A short pull is a prefix, not a measurement: it gets the truncated status too, so that every
    # function downstream of this one sees the request's limit rather than a biological record.
    out = {"cid": cid,
           "status": STATUS_TRUNCATED if truncated else STATUS_SCREENED,
           "reason": _truncated_reason(len(rows), max_records) if truncated else None,
           "rows": rows, "n_rows": len(rows), "truncated": truncated}
    return _memo_store(key, out) if memo else out


def _units(rows, unit):
    """Collapse rows to one record per analysis unit, resolving mixed outcomes.

    `unit="assay"` groups on `aid`; `unit="target"` groups on `target_key` and drops rows with no
    target. A unit is `active` if **any** of its rows is Active (46 of curcumin's AIDs hold both an
    Active and an Inactive row — trap 7), `inactive` if it has an Inactive row and no Active one, and
    `indeterminate` otherwise. Collapsing before taking the proportion is what makes a Wilson interval
    legitimate here: the units are assays or targets, not correlated rows (trap 3).
    """
    if unit not in ("assay", "target"):
        raise ValueError(f"unit must be 'assay' or 'target', got {unit!r}")
    field = "aid" if unit == "assay" else "target_key"
    groups = defaultdict(list)
    for r in rows:
        k = r.get(field)
        if k is None:
            continue
        groups[k].append(r)
    out = {}
    for k, rs in groups.items():
        dirs = {r["direction"] for r in rs}
        direction = ("active" if "active" in dirs else
                     "inactive" if "inactive" in dirs else "indeterminate")
        out[k] = {"key": k, "direction": direction, "n_rows": len(rs),
                  "aids": sorted({r["aid"] for r in rs if r["aid"] is not None}),
                  "mixed": "active" in dirs and "inactive" in dirs,
                  "counterscreen_like": all(r["counterscreen_like"] for r in rs),
                  "name": rs[0].get("assay_name") if unit == "assay" else None,
                  "accessions": sorted({r["accession"] for r in rs if r.get("accession")}),
                  "namespaces": sorted({r["accession_namespace"] for r in rs
                                        if r.get("accession_namespace")})}
    return out


def screening_effort(cid, client=None, max_records=50_000):
    """How hard this compound was screened — the confounder itself, reported as a number.

    Returns ``{"cid", "status", "reason", "n_rows", "n_assays", "n_assays_active",
    "n_assays_inactive", "n_assays_determinate", "n_assays_indeterminate", "n_assays_mixed",
    "n_assays_without_target", "frac_assays_without_target", "n_assays_counterscreen_like",
    "n_distinct_target_keys", "n_distinct_accessions", "n_by_namespace", "outcomes",
    "n_rows_per_assay_max", "n_rows_per_target_max", "cluster_field", "truncated",
    "denominator_known"}``.

    Effort is not a nuisance to divide out and forget: it is the quantity a brief must report beside
    any hit rate, because the two correlate and a high hit rate on 30 assays is not the same claim as
    the same rate on 2000. `n_distinct_accessions` is an **upper bound** on proteins (trap 4) and
    `n_assays_without_target` says how much of the record a target-level denominator cannot see (trap
    5: 3231 of 5213, or 62.0%, for curcumin). Measured: curcumin 5213 assays, 2103 determinate, 3110
    indeterminate, 1024 target keys, 916 accession strings; atenolol 2691 assays, 1641 determinate,
    872 target keys, 805 accession strings.
    """
    t = assay_table(cid, client=client, max_records=max_records)
    rows = t["rows"]
    assays = _units(rows, "assay")
    targets = _units(rows, "target")
    dirs = Counter(u["direction"] for u in assays.values())
    per_assay = Counter(r["aid"] for r in rows if r["aid"] is not None)
    per_target = Counter(r["target_key"] for r in rows if r["target_key"])
    accs = {r["accession"] for r in rows if r.get("accession")}
    by_aid = _assay_rows(rows)
    without_target = len([a for a, rs in by_aid.items()
                          if not any(r.get("target_key") for r in rs)])
    n_assays = len(assays)
    return {
        "cid": int(cid), "status": t["status"], "reason": t["reason"],
        "n_rows": t["n_rows"], "n_assays": n_assays,
        "n_assays_active": dirs.get("active", 0),
        "n_assays_inactive": dirs.get("inactive", 0),
        "n_assays_determinate": dirs.get("active", 0) + dirs.get("inactive", 0),
        "n_assays_indeterminate": dirs.get("indeterminate", 0),
        "n_assays_mixed": sum(1 for u in assays.values() if u["mixed"]),
        "n_assays_without_target": without_target,
        "frac_assays_without_target": (without_target / n_assays) if n_assays else None,
        "n_assays_counterscreen_like": sum(1 for u in assays.values() if u["counterscreen_like"]),
        "n_distinct_target_keys": len(targets),
        "n_distinct_accessions": len(accs),
        "n_by_namespace": dict(Counter(classify_accession(a) for a in accs)),
        "outcomes": dict(Counter(r["outcome"] for r in rows)),
        "n_rows_per_assay_max": max(per_assay.values()) if per_assay else 0,
        "n_rows_per_target_max": max(per_target.values()) if per_target else 0,
        "cluster_field": "aid",
        "truncated": t["truncated"],
        # A truncated pull has no denominator: every count above is over a prefix of the record that
        # the caller's own `max_records` chose (trap 11).
        "denominator_known": ((dirs.get("active", 0) + dirs.get("inactive", 0)) > 0
                              and not t["truncated"]),
        "note": ("n_distinct_accessions is an upper bound on distinct proteins: PubChem mixes UniProt, "
                 "RefSeq, GenBank and PDB-chain identifiers in one column and maps between none of "
                 "them. Counts are counts of deposited screening records, not of experiments done."
                 + (" EVERY COUNT HERE IS OVER A TRUNCATED PREFIX chosen by max_records, not over "
                    "the compound's record: " + (t["reason"] or "") if t["truncated"] else "")),
    }


def _assay_rows(rows):
    by = defaultdict(list)
    for r in rows:
        if r.get("aid") is not None:
            by[r["aid"]].append(r)
    return by


def tested_targets(cid, client=None, max_records=50_000, determinate_only=False):
    """The distinct protein targets this compound was assayed against **at all**, active or inactive.

    Returns ``{"cid", "status", "reason", "truncated", "targets", "n_targets", "n_targets_active",
    "n_targets_inactive", "n_targets_indeterminate", "n_rows_with_target", "n_rows_without_target",
    "n_assays_without_target", "n_by_namespace", "n_geneid_keys", "n_accession_only_keys",
    "upper_bound_note"}``, where each target is ``{"target_key", "key_type", "accessions",
    "namespaces", "direction", "n_assays", "n_rows", "aids"}``.

    This is the denominator a promiscuity claim needs: not the targets hit, the targets *looked at*.
    Keyed on `Target GeneID` where PubChem supplies one and on the accession string otherwise, so
    `n_targets` is an **upper bound** on distinct proteins (trap 4), and it sees only the assays that
    declare a target — 62.0% of curcumin's assays declare none (trap 5).

    `determinate_only=True` keeps targets with an Active or Inactive outcome and drops the
    Unspecified/Inconclusive ones, which is the denominator `hit_rate(unit="target")` uses.
    """
    t = assay_table(cid, client=client, max_records=max_records)
    rows = t["rows"]
    units = _units(rows, "target")
    by_aid = _assay_rows(rows)
    out = []
    for k, u in sorted(units.items()):
        out.append({"target_key": k, "key_type": "gene_id" if str(k).isdigit() else "accession",
                    "accessions": u["accessions"], "namespaces": u["namespaces"],
                    "direction": u["direction"], "n_assays": len(u["aids"]),
                    "n_rows": u["n_rows"], "aids": u["aids"]})
    if determinate_only:
        out = [x for x in out if x["direction"] in ("active", "inactive")]
    dirs = Counter(x["direction"] for x in out)
    accs = {a for x in out for a in x["accessions"]}
    return {
        "cid": int(cid), "status": t["status"], "reason": t["reason"],
        # True when the pull was capped: `n_targets` is then the targets inside a prefix of the
        # record, which is a lower bound on the targets tested and not a denominator (trap 11).
        "truncated": t["truncated"],
        "targets": out, "n_targets": len(out),
        "n_targets_active": dirs.get("active", 0),
        "n_targets_inactive": dirs.get("inactive", 0),
        "n_targets_indeterminate": dirs.get("indeterminate", 0),
        "n_rows_with_target": sum(1 for r in rows if r.get("target_key")),
        "n_rows_without_target": sum(1 for r in rows if not r.get("target_key")),
        "n_assays_without_target": len([a for a, rs in by_aid.items()
                                        if not any(r.get("target_key") for r in rs)]),
        "n_by_namespace": dict(Counter(classify_accession(a) for a in accs)),
        "n_geneid_keys": sum(1 for x in out if x["key_type"] == "gene_id"),
        "n_accession_only_keys": sum(1 for x in out if x["key_type"] == "accession"),
        "upper_bound_note": ("n_targets counts distinct GeneID-or-accession keys; PubChem mixes four "
                            "identifier namespaces in Target Accession and 66 of curcumin's 644 "
                            "GeneIDs map to more than one accession string, so this is an upper bound "
                            "on distinct proteins, never an exact count."),
    }


def hit_rate(cid, unit="assay", client=None, max_records=50_000, exclude_counterscreens=False,
             n_boot=2000, seed=7, conf=0.95, with_rows=False):
    """Actives over **tested**, with its denominator and an interval over the right unit.

    `unit="assay"` is actives over outcome-determinate assays; `unit="target"` is active targets over
    determinate targets. Rows are collapsed to units before the proportion is taken (trap 3), so the
    Wilson interval is over assays or targets rather than correlated rows.

    Returns ``{"cid", "unit", "status", "denominator_known", "hit_rate", "k", "n", "wilson",
    "rows_bootstrap", "cluster_field", "n_indeterminate", "n_excluded_counterscreens",
    "n_assays_without_target", "truncated", "k_n_are_prefix_counts", "reason", "interpretation"}``.

    **`hit_rate` is `None`, never `0.0`, when `n == 0`** (trap 2), with `denominator_known: False` and
    a `reason` naming which of the three cases applies. A compound absent from every screening library
    has an unknown hit rate, and treating that as zero inverts a promiscuity finding.

    **It is also `None` whenever the pull was truncated, however many rows came back** (trap 11).
    `max_records` returns a prefix in the archive's order, and a prefix is not a sample: with
    `max_records=40` curcumin's rows are 0/40 active, which this used to publish as `0.0` with a
    Wilson 95% CI of (0.0, 0.0876) against a true 978/2103 = 46.50%. `k` and `n` are still returned
    with `k_n_are_prefix_counts: True` so a caller can see what the cap cost. Do not pass
    `max_records` when you want a measurement.

    `rows_bootstrap` is the row-level active fraction with a bootstrap that resamples the **AID**
    (`stats.bootstrap_ci(..., cluster=...)`), reported beside the unit-level estimate because they are
    different estimands and differ in practice: curcumin 0.4382 at row level (CI 0.4151-0.4616 over
    2103 AID clusters) against 0.4650 at assay level. `with_rows=True` adds the determinate `rows` and an aligned `cluster` list so a caller can
    run its own statistic on the correct cluster without rebuilding it.

    `exclude_counterscreens=True` drops assays whose name matches `COUNTERSCREEN_PATTERN` (trap 6):
    measured, curcumin 46.50% -> 42.83% (615/1436) and atenolol 2.32% -> 3.12% (38/1218).

    Measured: curcumin (CID 969516) 978/2103 = 0.4650, atenolol (CID 2249) 38/1641 = 0.0232.
    """
    conf = _check_conf(conf)
    t = assay_table(cid, client=client, max_records=max_records)
    rows = list(t["rows"])
    n_excluded = 0
    if exclude_counterscreens and rows:
        keep = [r for r in rows if not r["counterscreen_like"]]
        n_excluded = len({r["aid"] for r in rows}) - len({r["aid"] for r in keep})
        rows = keep
    units = _units(rows, unit)
    det = [u for u in units.values() if u["direction"] in ("active", "inactive")]
    k = sum(1 for u in det if u["direction"] == "active")
    n = len(det)
    by_aid = _assay_rows(rows)
    det_rows = [r for r in rows if r["direction"] in ("active", "inactive")
                and (unit == "assay" or r.get("target_key"))]
    # A truncated pull is a prefix of the record chosen by the request, so it has no denominator at
    # all: 0/40 of curcumin's first 40 rows is not a hit rate of 0 any more than 0/0 is (trap 11).
    usable = n > 0 and not t["truncated"]
    res = {
        "cid": int(cid), "unit": unit, "status": t["status"],
        "denominator_known": usable,
        "hit_rate": (k / n) if usable else None,
        "k": k, "n": n,
        "wilson": stats.wilson_ci(k, n, conf=conf) if usable else None,
        "rows_bootstrap": None,
        "cluster_field": "aid",
        "n_units_total": len(units),
        "n_indeterminate": sum(1 for u in units.values() if u["direction"] == "indeterminate"),
        "n_excluded_counterscreens": n_excluded,
        "n_assays_without_target": len([a for a, rs in by_aid.items()
                                        if not any(r.get("target_key") for r in rs)]),
        "n_mixed_units": sum(1 for u in det if u["mixed"]),
        "exclude_counterscreens": bool(exclude_counterscreens),
        "truncated": t["truncated"],
        # k and n describe a prefix, not the compound, whenever the pull was capped. They are still
        # returned so a caller can see what the cap cost, but they are not a numerator over a
        # denominator and `hit_rate` is None.
        "k_n_are_prefix_counts": bool(t["truncated"]),
    }
    if not usable:
        res["reason"] = (t["reason"] or
                         "the compound has deposited rows but none with an Active or Inactive "
                         "outcome at this unit, so the denominator is 0")
        if t["truncated"]:
            res["interpretation"] = (
                f"hit rate UNKNOWN because the pull was TRUNCATED at max_records={max_records}: "
                f"k={k} and n={n} are counts over a PREFIX of the deposited record, chosen by the "
                f"request, and a prefix is not a sample — curcumin's first 40 rows are 0/40 active "
                f"where its full record is 978/2103 = 46.5%. Do not report this compound as "
                f"inactive, as selective, or as unscreened; raise max_records and re-run.")
        else:
            res["interpretation"] = ("hit rate UNKNOWN: a denominator of 0 is not a hit rate of 0. "
                                     "Do not report this compound as inactive or as selective.")
        if with_rows:
            res["rows"] = det_rows
            res["cluster"] = [r["aid"] for r in det_rows]
        return res
    res["reason"] = None
    res["interpretation"] = (f"{k} of {n} outcome-determinate {unit}s. Report beside the screening "
                             f"effort ({len(units)} {unit}s with any outcome): a hit rate on few "
                             f"assays is a weak claim however extreme it looks.")
    if det_rows and int(n_boot) > 0:
        res["rows_bootstrap"] = stats.bootstrap_ci(
            det_rows, lambda rs: sum(1 for r in rs if r["direction"] == "active") / len(rs),
            n_boot=n_boot, seed=seed, conf=conf, cluster=[r["aid"] for r in det_rows])
        res["rows_bootstrap"]["cluster_field"] = "aid"
        res["rows_bootstrap"]["note"] = ("row-level active fraction, clusters resampled by AID; a "
                                         "different estimand from the unit-level hit rate above")
    if with_rows:
        res["rows"] = det_rows
        res["cluster"] = [r["aid"] for r in det_rows]
    return res


def compare_hit_rates(cid_a, cid_b, unit="assay", client=None, max_records=50_000,
                      exclude_counterscreens=False, n_boot=2000, seed=7, conf=0.95):
    """Difference in hit rate between two compounds, each with its own denominator.

    Returns ``{"cid_a", "cid_b", "unit", "hit_rate_a", "hit_rate_b", "difference", "ci", "fold",
    "k_a", "n_a", "k_b", "n_b", "method", "seed", "excludes_zero", "comparable", "truncated",
    "truncated_a", "truncated_b"}``.

    The interval resamples each compound's assay (or target) units independently with replacement —
    the units are the collapsed assays, so this is the honest unit, and `seed` fixes it. `difference`
    is a - b in proportion units; `fold` is a / b and is `None` when b is 0.

    `comparable` is False when either denominator is unknown, and the difference is then `None`: a
    compound that was never screened cannot be compared to one that was (trap 2), and neither can a
    compound whose pull was truncated — `truncated_a` / `truncated_b` / `truncated` say which side
    (trap 11). With `max_records=40` this call used to return `difference: 0.0` with a zero-width
    interval `(0.0, 0.0)` between two compounds whose measured rates differ by 44 percentage points.

    Measured: curcumin minus atenolol = +0.4419 (95% CI 0.4192-0.4636), fold 20.1x, 2000 resamples,
    seed 7.
    """
    conf = _check_conf(conf)
    a = hit_rate(cid_a, unit=unit, client=client, max_records=max_records,
                 exclude_counterscreens=exclude_counterscreens, n_boot=0, seed=seed, conf=conf)
    b = hit_rate(cid_b, unit=unit, client=client, max_records=max_records,
                 exclude_counterscreens=exclude_counterscreens, n_boot=0, seed=seed, conf=conf)
    out = {"cid_a": int(cid_a), "cid_b": int(cid_b), "unit": unit,
           "hit_rate_a": a["hit_rate"], "hit_rate_b": b["hit_rate"],
           "k_a": a["k"], "n_a": a["n"], "k_b": b["k"], "n_b": b["n"],
           "status_a": a["status"], "status_b": b["status"],
           "truncated_a": a["truncated"], "truncated_b": b["truncated"],
           "truncated": bool(a["truncated"] or b["truncated"]),
           "method": f"percentile bootstrap over {unit} units, {n_boot} resamples, independent per compound",
           "seed": seed, "conf": conf}
    if not (a["denominator_known"] and b["denominator_known"]):
        out.update({"comparable": False, "difference": None, "ci": None, "fold": None,
                    "reason": a.get("reason") or b.get("reason"),
                    "excludes_zero": None})
        return out
    rng = np.random.default_rng(seed)
    va = np.zeros(a["n"]); va[:a["k"]] = 1.0
    vb = np.zeros(b["n"]); vb[:b["k"]] = 1.0
    diffs = []
    for _ in range(int(n_boot)):
        pa = va[rng.integers(0, a["n"], a["n"])].mean()
        pb = vb[rng.integers(0, b["n"], b["n"])].mean()
        diffs.append(pa - pb)
    lo, hi = (float(np.percentile(diffs, (1 - conf) / 2 * 100)),
              float(np.percentile(diffs, (1 + conf) / 2 * 100)))
    d = a["hit_rate"] - b["hit_rate"]
    out.update({"comparable": True, "difference": d, "ci": (lo, hi),
                "fold": (a["hit_rate"] / b["hit_rate"]) if b["hit_rate"] else None,
                "excludes_zero": bool(lo > 0 or hi < 0), "n_valid": len(diffs), "reason": None})
    return out


def selectivity(cids, unit="assay", client=None, max_records=50_000, exclude_counterscreens=False,
                n_boot=2000, seed=7, conf=0.95, pains=False):
    """Panel comparison in which **every molecule carries its own denominator**.

    Returns ``{"unit", "compounds", "n_compounds", "n_with_denominator", "n_truncated", "excluded",
    "effort_correlation", "most_promiscuous", "most_selective", "pains_error", "note"}``. Each entry
    in `compounds` holds `cid`, `status`, `hit_rate` (possibly `None`), `k`, `n`, `wilson`,
    `truncated`, `n_assays`, `n_assays_determinate`, `n_distinct_target_keys`,
    `n_assays_without_target`, `n_assays_counterscreen_like` and, with `pains=True`, `pains_alerts` /
    `n_pains_alerts` / `smiles`.

    **A truncated compound carries no rate and no rank** (trap 11): it goes to `excluded` with
    `truncated: True`, and `n_truncated` counts them. With `max_records=40` this function used to
    return `most_selective: 969516` — curcumin, the module's own frequent-hitter reference, ranked
    most selective in a three-compound panel because all three prefixes read 0.0 — with no
    truncation field anywhere in the result.

    `effort_correlation` is Spearman rho between log10 screening effort (determinate assays) and the
    hit rate across the compounds that have a denominator, because **effort is the confounder**: a
    brief should print the rate and the effort side by side and look at this number before calling
    anything promiscuous. It is `None` below three compounds, and with a handful of compounds it is
    noisy — it is a diagnostic, not a result.

    Compounds with no denominator are moved to `excluded` with their reason rather than entering the
    comparison at a hit rate of zero (trap 2). PAINS alerts come from `biotech.chem.pains_flags` on
    PubChem's SMILES; they are *not* a substitute for a measured rate — curcumin, at 46.50%, raises
    none (trap 9) — and `pains_error` records RDKit being unavailable rather than silently dropping
    the column.
    """
    conf = _check_conf(conf)
    pc = _client(client)
    cids = [int(c) for c in cids]
    comps, excluded = [], []
    for cid in cids:
        hr = hit_rate(cid, unit=unit, client=pc, max_records=max_records,
                      exclude_counterscreens=exclude_counterscreens, n_boot=n_boot, seed=seed,
                      conf=conf)
        eff = screening_effort(cid, client=pc, max_records=max_records)
        rec = {"cid": cid, "status": hr["status"], "hit_rate": hr["hit_rate"], "k": hr["k"],
               "n": hr["n"], "wilson": hr["wilson"], "denominator_known": hr["denominator_known"],
               "truncated": hr["truncated"], "k_n_are_prefix_counts": hr["k_n_are_prefix_counts"],
               "rows_bootstrap": hr["rows_bootstrap"], "reason": hr["reason"],
               "n_assays": eff["n_assays"], "n_assays_determinate": eff["n_assays_determinate"],
               "n_assays_indeterminate": eff["n_assays_indeterminate"],
               "n_distinct_target_keys": eff["n_distinct_target_keys"],
               "n_distinct_accessions": eff["n_distinct_accessions"],
               "n_assays_without_target": eff["n_assays_without_target"],
               "n_assays_counterscreen_like": eff["n_assays_counterscreen_like"]}
        comps.append(rec)
        if not hr["denominator_known"]:
            excluded.append({"cid": cid, "status": hr["status"], "reason": hr["reason"],
                             "truncated": hr["truncated"]})

    pains_error = None
    if pains:
        try:
            from . import chem
            recs = pc.compound_properties(cids=cids, props=("MolecularFormula", "CanonicalSMILES"))
            smi = {}
            for r in recs:
                c = _int(r.get("_query_cid") or r.get("CID"))
                if c is not None and r.get("SMILES"):
                    smi[c] = r["SMILES"]
            for rec in comps:
                s = smi.get(rec["cid"])
                rec["smiles"] = s
                if not s:
                    rec["pains_alerts"], rec["n_pains_alerts"] = None, None
                    continue
                f = chem.pains_flags(s)
                rec["pains_alerts"] = f.get("alerts") if f.get("ok") else None
                rec["n_pains_alerts"] = f.get("n_alerts") if f.get("ok") else None
        except ImportError as e:            # RDKit absent: say so, do not drop the column silently
            pains_error = f"PAINS unavailable: {e}"

    usable = [c for c in comps if c["denominator_known"]]
    corr = None
    if len(usable) >= 3:
        from scipy.stats import spearmanr
        x = [float(np.log10(max(c["n_assays_determinate"], 1))) for c in usable]
        y = [c["hit_rate"] for c in usable]
        r = spearmanr(x, y)
        corr = {"rho": float(r.statistic), "p_value": float(r.pvalue), "n": len(usable),
                "x": "log10(n determinate assays)", "y": f"hit rate per {unit}",
                "note": ("effort vs hit rate: a positive rho means the compounds called promiscuous "
                         "are also the ones screened hardest, which is the confound this module "
                         "exists to expose. Noisy below ~10 compounds.")}
    ranked = sorted(usable, key=lambda c: c["hit_rate"])
    n_truncated = sum(1 for c in comps if c["truncated"])
    note = ("Each hit rate has its own denominator; none is comparable to a count of actives "
            "taken from ChEMBL, which carries no negatives. Compounds in `excluded` have an "
            "unknown hit rate, not a zero one.")
    if n_truncated:
        note += (f" TRUNCATED: {n_truncated} of {len(comps)} compounds hit the caller's "
                 f"max_records={max_records} cap, so each of those pulls was truncated and its rows "
                 "are a prefix of the deposited record chosen by the request. They carry no hit "
                 "rate, enter no ranking and are in "
                 "`excluded`; the ranking below, if any, is over the rest. Re-run without "
                 "max_records.")
    return {
        "unit": unit, "compounds": comps, "n_compounds": len(comps),
        "n_with_denominator": len(usable), "n_truncated": n_truncated, "excluded": excluded,
        "effort_correlation": corr,
        # A ranking needs something to rank. With one usable compound both ends of the "ranking"
        # were that compound, so `selectivity` reported it as simultaneously the most promiscuous and
        # the most selective in the panel -- which is how the truncation path used to produce an
        # inverted-looking result, and would still read as a comparison to anyone who did not check
        # n_with_denominator. Two is the minimum for a comparison; below that the fields say nothing.
        "most_promiscuous": ranked[-1]["cid"] if len(ranked) >= 2 else None,
        "most_selective": ranked[0]["cid"] if len(ranked) >= 2 else None,
        "n_ranked": len(ranked),
        "ranking_note": (None if len(ranked) >= 2 else
                         (f"{len(ranked)} compound(s) had a denominator, so there is no ranking: "
                          f"most_promiscuous and most_selective are None. A single compound is not a "
                          f"comparison, and the one rate it does have is in `compounds`")),
        "pains_error": pains_error,
        "note": note,
    }


def assay_counts(cid, client=None):
    """PubChem's own per-CID AID counts — the independent cross-check on the row table.

    Returns ``{"cid", "n_active", "n_inactive", "n_all", "n_overlap_implied", "status"}`` from
    ``compound/cid/<cid>/aids/JSON?aids_type=...``, a different endpoint from `assaysummary`.

    Only the three literal values PubChem accepts (`active`, `inactive`, `all`) are ever sent, because
    **the parameter name is droppable**: `aids_typ=active` returns HTTP 200 and all 5213 of curcumin's
    AIDs instead of 978 (trap 1). The client asserts the active and inactive counts do not exceed the
    total, which is the one post-condition the response supports.

    `n_overlap_implied` is `n_active + n_inactive - n_determinate_from_rows` — 46 for curcumin, the
    assays holding both an Active and an Inactive row for the same compound. PubChem counts those in
    both lists, so summing the two endpoint numbers double-counts them (trap 7).

    Two post-conditions are asserted against the row table, which comes from a different endpoint and
    so is genuinely independent: the active list cannot exceed the determinate assays, and the two
    lists together cannot fall short of them. A dropped `aids_type` breaks the first — atenolol's
    unfiltered 2691 against 1641 determinate assays — and raises instead of flowing into a brief.
    """
    pc = _client(client)
    cid = int(cid)
    table = assay_table(cid, client=pc)
    det = sum(1 for u in _units(table["rows"], "assay").values()
              if u["direction"] in ("active", "inactive"))
    got = {}
    for t in ("active", "inactive", "all"):
        body = pc.c.get(f"compound/cid/{cid}/aids/JSON", aids_type=t)
        info = ((body or {}).get("InformationList") or {}).get("Information") or []
        aids = (info[0].get("AID") or []) if info else []
        if info and _int(info[0].get("CID")) not in (None, cid):
            raise RuntimeError(f"PubChem assay_counts({cid}): response carries CID "
                               f"{info[0].get('CID')}; treat as a filter failure, not data.")
        got[t] = len(aids)
    bad = (got["active"] > got["all"] or got["inactive"] > got["all"] or
           (det and not table["truncated"] and
            (got["active"] > det or got["active"] + got["inactive"] < det)))
    if bad:
        raise RuntimeError(
            f"PubChem assay_counts({cid}): the aids_type filter did not hold — active={got['active']}, "
            f"inactive={got['inactive']}, all={got['all']} against {det} outcome-determinate assays in "
            "the row table. PubChem silently ignores an unrecognised parameter NAME and returns the "
            "unfiltered set, so treat this as a filter failure, not as data.")
    return {"cid": cid, "n_active": got["active"], "n_inactive": got["inactive"],
            "n_all": got["all"], "n_determinate_from_rows": det,
            "n_overlap_implied": got["active"] + got["inactive"] - det if det else None,
            "status": table["status"],
            "note": ("a different endpoint from assaysummary, so this is a real cross-check; "
                     "active + inactive double-counts assays with both outcomes")}


def verify_cid(cid, client=None, props=("MolecularFormula", "CanonicalSMILES", "Title")):
    """Round-trip a CID to the molecule it actually names, before its denominator is quoted.

    Returns ``{"cid", "exists", "formula", "smiles", "title", "props", "note"}``. `exists` is False
    exactly when PubChem answers the property request with a property-less row, its only signal for a
    CID that does not exist (999999999).

    PubChem's CIDs, SIDs and AIDs share one unchecked numeric space (trap 10), so an SID passed where
    a CID belongs resolves to a real but unrelated compound and every function in this module then
    returns a well-formed hit rate about the wrong molecule. Nothing can detect that from the
    bioactivity rows alone, because both identifiers exist; reading the formula back is the defence.
    Measured: CID 969516 is curcumin, C21H20O6; CID 2249 is atenolol, C14H22N2O3.
    """
    pc = _client(client)
    cid = int(cid)
    recs = pc.compound_properties(cids=[cid], props=tuple(props))
    unknown = cid in [_int(c) for c in pc.unmapped_cids]
    rec = next((r for r in recs if _int(r.get("_query_cid") or r.get("CID")) == cid), None)
    return {"cid": cid, "exists": bool(rec) and not unknown,
            "formula": (rec or {}).get("MolecularFormula"),
            "smiles": (rec or {}).get("SMILES"),
            "title": (rec or {}).get("Title"),
            "props": rec,
            "note": ("a CID that returns a compound is not a CID that is right: SIDs and AIDs share "
                     "this numeric space, so check the formula against the molecule you meant.")}


# Ground truth: the canonical frequent hitter against the textbook selective drug.
CURCUMIN_CID = 969516     # the frequent-hitter reference: PAINS-free by substructure, 46.50% hit rate
ATENOLOL_CID = 2249       # cardioselective beta-1 blocker, screened 2691 times, 2.32% hit rate
NEVER_SCREENED_CID = 5485076   # a real compound with no deposited bioactivity: denominator 0
UNKNOWN_CID = 999999999        # not a compound at all


def validate_ground_truth(client=None, n_boot=2000, seed=7, verbose=True):
    """Reproduce the headline: a promiscuous and a selective compound, each with its denominator.

    Prints both hit rates with their numerators and denominators and returns the comparison dict.
    Expected (measured 2026-10-17): curcumin 978/2103 = 46.50% against atenolol 38/1641 = 2.32%, a
    difference of +44.19 percentage points (95% CI 41.92-46.36) whose bootstrap interval excludes
    zero, a 20.1-fold ratio.
    """
    pc = _client(client)
    cmp_ = compare_hit_rates(CURCUMIN_CID, ATENOLOL_CID, client=pc, n_boot=n_boot, seed=seed)
    if verbose:
        for cid, label in ((CURCUMIN_CID, "curcumin (promiscuity)"), (ATENOLOL_CID, "atenolol (selectivity)")):
            hr = hit_rate(cid, client=pc, n_boot=0)
            eff = screening_effort(cid, client=pc)
            lo, hi = hr["wilson"]["ci"]
            print(f"  CID {cid:<8} {label:<26} {hr['k']:>5}/{hr['n']:<6} = {hr['hit_rate']*100:6.2f}% "
                  f"[{lo*100:.2f}, {hi*100:.2f}]  effort: {eff['n_assays']} assays, "
                  f"{eff['n_distinct_target_keys']} target keys, "
                  f"{eff['n_assays_without_target']} assays with no target")
        lo, hi = cmp_["ci"]
        print(f"  difference {cmp_['difference']*100:.2f} pp, 95% CI [{lo*100:.2f}, {hi*100:.2f}], "
              f"fold {cmp_['fold']:.1f}x, excludes zero: {cmp_['excludes_zero']}")
    return cmp_


def provenance(client=None):
    """Request provenance of the PubChem client used (delegates to `bio.http.Cached`)."""
    return _client(client).provenance()
