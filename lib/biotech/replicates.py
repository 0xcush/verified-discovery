"""Inter-assay potency noise floor: how far apart two measurements of the SAME compound against the
SAME target land, for purely experimental reasons.

Why this module exists. Every activity-cliff and matched-molecular-pair claim in this repository cuts at
some potency difference -- almost always 1 log unit -- and then attributes that difference to chemistry.
That inference needs a null: the distribution of |Delta pchembl| between two measurements that are
*chemically identical*, i.e. the same molecule and the same target measured twice. ChEMBL contains that
null, because a well-studied target accumulates the same reference compounds across decades of
independent papers. This module extracts it and turns it into a **false-cliff rate**: the fraction of
same-compound replicate pairs that would clear a cut of X log units by experimental spread alone.

Built on ``bio.chembl.ChEMBL`` (so every request is disk-cached by ``bio.http.Cached`` and a replication
replays identical inputs) and ``biotech.stats``.

----------------------------------------------------------------------------------------------------
THE TRAPS, with the numbers that revealed them. All measured on ChEMBL 36 via the live REST API.
----------------------------------------------------------------------------------------------------

1. **ChEMBL re-deposits the same measurement under different document ids, and that halves the
   apparent noise floor.** This is the big one, and it biases *towards* making cliff claims look safe.
   On thrombin (CHEMBL204), unfiltered, there are 1150 cross-document pairs of the same (parent
   molecule, standard_type). **49.7% of them have a |Delta pchembl| of exactly 0** and 46.3% carry a
   byte-identical ``standard_value``: they are one measurement entered twice, not two laboratories
   agreeing. ChEMBL's own row-level ``potential_duplicate`` flag removes 791 of those 1150 pairs, and
   doing so moves the cross-document median |Delta pchembl| from **0.0100 to 0.3600 log units**, the
   90th percentile from 0.921 to 1.710, the exact-tie fraction from 46.3% to 8.6%, and the fraction
   clearing a 1-log cut from **0.0896 to 0.2061**. On the whole six-target panel the effect is the same
   size: 13,353 cross-document pairs with a median |Delta| of 0.0000 and 52.9% ties become 4,086 pairs
   with a median of 0.4700 and 4.3% ties, and the 1-log false-cliff rate moves from **0.0887 to 0.2425**
   -- a factor of **2.73**, in the direction that flatters the analyst.
   ``drop_potential_duplicates=True`` is therefore the default. The flag is not perfect: 9.2% of the
   surviving thrombin cross-document pairs still have |Delta| exactly 0, so ``exclude_exact_ties`` is
   available for that residue, and both counts are always reported.

2. **Same-document is not two laboratories.** A single paper that assays one compound in three protocols
   produces three rows with three ``assay_chembl_id`` values and one ``document_chembl_id``. That is one
   laboratory, one compound batch, one week. Strata are kept separate and never pooled:
   ``within_assay`` (replication inside one assay record), ``cross_assay_same_document`` (one paper,
   several protocols) and ``cross_document`` (the inter-laboratory quantity a cliff brief needs). On
   thrombin, with duplicate-flagged rows dropped, the three strata are genuinely different distributions
   -- see ``noise_floor``'s output, and report the stratum you used.

3. **Mixing standard_type is not replication.** Ki, IC50, EC50, Kd and AC50 are different measurements
   of different things; a Ki and an IC50 for one compound differ by the assay's substrate concentration,
   not by noise. Thrombin's pchembl rows are 4003 Ki, 2432 IC50, 49 Kd, 16 EC50, 16 AC50. The group key
   is ``(molecule, target, standard_type)`` and this module **cannot** be made to pair across types.

4. **Censored values are not measurements, and ChEMBL hides this behind pchembl_value.** Thrombin has
   14159 activities of which 3091 are ``standard_relation='>'`` and 309 are ``'<'`` -- 24% censored.
   Every one of them has a null ``pchembl_value``, so the repository's default
   ``pchembl_value__isnull=false`` already removes them (measured: ``pchembl`` AND ``relation='>'`` = 0
   rows, on thrombin and on hERG). That is a fact about ChEMBL, not a guarantee, so every retained row
   is asserted to carry ``standard_relation == '='`` and anything else is counted and dropped.

5. **The ``standard_relation='='`` filter is indistinguishable from a dropped filter by count.** The
   activity endpoint ignores a parameter it does not recognise and returns the unfiltered set with HTTP
   200 -- the house trap. ``?standard_relaton==`` (typo) returns thrombin's full 6516 pchembl rows;
   ``?standard_relation==`` returns 6516 too, because all pchembl rows are '=' anyway. The counts match,
   so a count comparison proves nothing and only a row-level assertion does. Likewise
   ``?potental_duplicate=0`` (typo) returns 6516 while ``?potential_duplicate=0`` returns 6122. This
   module filters both of these **client-side on the returned rows** rather than trusting the server.

6. **Salts are not different compounds.** 685 of thrombin's 6516 pchembl rows have
   ``molecule_chembl_id != parent_molecule_chembl_id``; 5596 distinct molecule ids collapse to 5529
   parents. Grouping on ``molecule_chembl_id`` splits a hydrochloride from its free base and throws away
   real replicate pairs. ``group_on`` defaults to ``parent_molecule_chembl_id`` and the choice is
   recorded in the output.

7. **Variant assays are a different protein.** ``assay_variant_mutation`` is populated on 13 of hERG's
   14263 pchembl rows. A mutant and the wild type are not replicates. Dropped by default
   (``drop_variant_assays=True``), with the count reported -- it is small, but it is not zero.

8. **Pairs are clusters, and they grow quadratically.** One molecule with n measurements contributes
   n(n-1)/2 pairs that share n measurements' worth of information; argatroban alone gives 66 thrombin
   pairs. **Resample the molecule, never the pair.** Every interval in this module passes the per-pair
   ``cluster`` key -- the ``group_key`` field, which is ``(molecule, target, standard_type)`` -- to
   ``stats.bootstrap_ci(..., cluster=...)``, and reports ``n_units`` beside ``n``. A caller doing its own
   interval over ``pairs_result["pairs"]`` must pass ``[p["cluster"] for p in pairs]``. Group size is
   capped at ``max_group_size`` and oversized groups are **refused and listed**, not silently truncated,
   because truncating a group changes which pairs exist.

9. **An unknown identifier is not a biological negative, and neither is a padded one.** A target id
   with a typo, a *molecule* id pasted into the target slot, and a copy-pasted id carrying surrounding
   whitespace all return zero activity rows with HTTP 200 -- the activity filter is an exact,
   case-sensitive string match -- which produces zero groups, zero pairs and a false-cliff rate reading
   "not estimable here" exactly as a genuinely replicate-free target does. Measured 2026-10-17:
   ``target_chembl_id="CHEMBL204"`` returns 6516 pchembl rows, while ``"  CHEMBL204  "``, the same id
   with a trailing newline or tab, and ``"chembl204"`` each return 0. The identifier is therefore
   **shape-checked before any pull is issued**: anything that is not exactly ``CHEMBL<digits>`` is
   ``malformed_identifier``, costs **zero requests** (measured: provenance ``n_urls`` unchanged), and
   the warning names the repaired spelling. Nothing is silently stripped or upper-cased -- normalising
   the identifier behind the caller's back is exactly how a padded *real* target came back as a clean
   biological negative whose ``identifier_check`` reassuringly read ``pref_name: 'Prothrombin'``.
   An empty result for a well-formed id is then classified by resolving **that same string**:
   ``unknown_to_chembl`` (none of ``/target``, ``/molecule``, ``/assay`` or ``/document`` knows it),
   ``not_a_target`` (resolves, but as a molecule, an assay or a document -- ``CHEMBL1166`` is
   argatroban, ``CHEMBL1217643`` is the assay "Inhibition of human hERG", ``CHEMBL1121978`` is the
   document "Ultra-short-acting beta-adrenergic receptor blocking agents."),
   ``identifier_unverifiable`` (the client has no ``.target``/``.molecule`` to resolve with, or a
   probe raised, so the module says the lookup was never checked instead of asserting either that the
   id was a target or that ChEMBL has never heard of it),
   ``target_has_no_activity_rows`` and ``target_has_no_replicate_groups`` (both real, *verified*
   targets: ``CHEMBL3217`` has 5 pchembl rows and no compound measured twice). Every reason in
   ``NON_MEASUREMENT_EMPTY_REASONS`` carries a loud ``identifier_warning`` and propagates through
   ``replicate_pairs``, ``noise_floor``, ``false_cliff_rate``, ``cliff_cut_curve`` and
   ``panel_noise_floor``'s pooled result, so the "not estimable" wording can never be published for a
   lookup that simply missed. An empty *input* (no groups, no cuts, no targets) gets its own reason
   rather than a biological-sounding one. See ``EMPTY_REASONS``.

   And a third family, ``METHOD_EMPTY_REASONS``: ``filters_removed_every_row``,
   ``all_groups_refused_as_oversized`` and ``all_pairs_excluded_as_exact_ties`` describe the CALLER'S
   OWN options, not the archive. `min_confidence=10`, `require_units="uM"` or
   `standard_types=("XC50",)` on CHEMBL204 each pull 6,516 rows and keep none; the reason used to be
   chosen from ``n_rows_pulled`` alone, never from ``n_rows_kept``, so there was no reason value for
   "the filters removed everything" and the result carried ``target_has_no_replicate_groups`` with the
   sentence "a real absence of replication in ChEMBL's records". These three now carry ``filter_note``
   instead of ``empty_note``, suppress the "not estimable here" wording, propagate through every
   sibling (``noise_floor`` used to collapse them to ``no_pairs_in_stratum`` while its siblings kept
   them), and reach ``panel_noise_floor``'s pooled reason, which had been derived from identifier
   failures only.

10. **This is a floor, not a correction.** It measures the spread of what was published about the same
   compound: it folds in real biological differences between assay formats, substrate concentrations and
   enzyme batches, as well as transcription error. It is the right null for "is this 1-log difference
   chemistry?" and it is *not* an error bar you may subtract from a measurement.

----------------------------------------------------------------------------------------------------
HEADLINE, measured 2026-10-17 on ChEMBL 36 (``PANEL_MEASURED``; re-derive with ``panel_noise_floor()``)
----------------------------------------------------------------------------------------------------
Panel: six well-populated human targets chosen before measuring anything -- thrombin (CHEMBL204),
coagulation factor X (CHEMBL244), VEGFR2 (CHEMBL279), mu opioid receptor (CHEMBL233), dopamine D2
(CHEMBL217) and hERG (CHEMBL240) -- 69,340 pchembl-bearing rows, 5,875 replicate groups, duplicate-
flagged rows dropped, grouped on parent molecule and stratified by standard_type.

**Cross-document (the inter-laboratory floor), 4,086 pairs over 1,479 molecule/type clusters:**
median |Delta pchembl| **0.47** log units (95% CI [0.44, 0.50]), p75 0.97 [0.92, 1.01], p90 1.685
[1.56, 1.79], p95 2.2575 [2.07, 2.41], mean 0.70. Every interval here, and every interval in
``PANEL_MEASURED``, comes from the single run named in ``PANEL_MEASURED["command"]`` (n_boot=1000,
seed=7) -- a published interval whose documented command does not regenerate it is a defect.

**False-cliff rate at the usual 1-log cut: 0.2425 (95% CI [0.2220, 0.2629]), 991 of 4,086 pairs.**
Roughly **one in four same-compound comparisons would be called an activity cliff by a 1-log rule**.
It falls to 0.127 at 1.5 log and 0.068 at 2 log, and rises to 0.485 at 0.5 log. Per target the rate
runs 0.158 (factor X) to 0.297 (hERG), so no single target should be quoted as the floor.

The strata are clearly ordered, which is why they are never pooled: false-cliff rate 0.106
[0.091, 0.123] within one assay record, 0.221 [0.197, 0.249] across assays inside one document,
0.2425 across documents. Within-assay median |Delta| is 0.07 log units against 0.47 across documents --
replication inside one laboratory is nearly seven times tighter than between laboratories.
"""
from __future__ import annotations

import math
import re
from collections import Counter, defaultdict

import numpy as np

from bio.chembl import ChEMBL

from . import stats

__all__ = ["ReplicateError", "STRATA", "POTENCY_TYPES", "EMPTY_REASONS", "IDENTIFIER_EMPTY_REASONS",
           "NON_MEASUREMENT_EMPTY_REASONS", "EMPTY_INPUT_REASONS", "METHOD_EMPTY_REASONS",
           "PANEL_TARGETS", "PANEL_MEASURED",
           "replicate_groups", "replicate_pairs", "noise_floor", "false_cliff_rate",
           "cliff_cut_curve", "panel_noise_floor"]


class ReplicateError(RuntimeError):
    """Raised when a filter this module relies on did not hold on the returned rows."""


# The three replication strata, weakest-to-strongest claim about independence. Never pooled.
STRATA = ("within_assay", "cross_assay_same_document", "cross_document")

# standard_type values that are -log10(molar) potencies and therefore carry a pchembl_value. Pairing
# across any two of these is not replication (module docstring §3).
POTENCY_TYPES = ("Ki", "IC50", "EC50", "Kd", "AC50", "XC50", "Potency")

# Why a result came back empty. Five of these are identifier conditions and are NOT biological facts
# (module docstring §9), three say the INPUT was empty, and the remaining five are real absences of a
# comparison. Always read this before writing "no replicates exist for this target" -- the Ensembl
# `empty_reason` pattern, applied to identifiers.
EMPTY_REASONS = (
    # -- the lookup missed, or was never checkable: nothing here is a measurement -----------------
    "malformed_identifier",            # not of the form CHEMBL<digits> at all (whitespace included)
    "unknown_to_chembl",               # well-formed, but /target, /molecule, /assay and /document miss
    "not_a_target",                    # resolves, but as a molecule/assay/document -- wrong slot
    "identifier_unverifiable",         # the client, or a probe, could not resolve it: nothing is proven
    "unresolved_identifiers_in_panel",  # a panel whose pooled result got nothing from failed lookups
    # -- the caller handed in nothing to measure --------------------------------------------------
    "no_input_groups",                 # an empty groups list with no pull behind it
    "no_targets_requested",            # panel_noise_floor({}) -- zero targets
    "no_cuts_requested",               # cliff_cut_curve(..., cuts=()) -- pairs may well exist
    # -- real absences, on a verified target ------------------------------------------------------
    "target_has_no_activity_rows",     # a real target with no pchembl-bearing rows at all
    "target_has_no_replicate_groups",  # a real target whose compounds were each measured once
    "all_groups_refused_as_oversized",  # every group was larger than max_group_size
    "all_pairs_excluded_as_exact_ties",  # exclude_exact_ties=True removed every pair there was
    "no_pairs_in_stratum",             # pairs exist, but none of this kind
    "filters_removed_every_row",       # rows were pulled; this module's own options discarded them all
)
# Reasons that describe a METHODOLOGICAL choice rather than the archive's content. Like
# NON_MEASUREMENT_EMPTY_REASONS these must never carry the "absence of replication in ChEMBL's records"
# wording or the "not estimable here" phrasing downstream: `min_confidence=10`, `require_units="uM"`
# or `standard_types=("XC50",)` on CHEMBL204 each pull 6,516 rows, keep none, and used to be reported
# as `target_has_no_replicate_groups` with a sentence asserting a real absence of replication. A filter
# condition reading as a scientific fact is the same defect as an identifier slip reading as one, and
# AGENTS.md actively tells bioactivity workers to set `min_confidence`.
METHOD_EMPTY_REASONS = ("filters_removed_every_row", "all_groups_refused_as_oversized",
                        "all_pairs_excluded_as_exact_ties")
# The subset that means "the lookup missed": the empty result says nothing about biology.
IDENTIFIER_EMPTY_REASONS = ("malformed_identifier", "unknown_to_chembl", "not_a_target")
# ...plus the two that mean "the lookup was never verified, or failed across a whole panel". Everything
# in here carries an `identifier_warning` and suppresses the "not estimable" wording downstream. A
# caller deciding whether an empty result may be published should test against THIS tuple.
NON_MEASUREMENT_EMPTY_REASONS = IDENTIFIER_EMPTY_REASONS + ("identifier_unverifiable",
                                                            "unresolved_identifiers_in_panel")
# The reasons that describe the caller's input rather than any target.
EMPTY_INPUT_REASONS = ("no_input_groups", "no_targets_requested", "no_cuts_requested")

# `\A...\Z`, not `^...$`: in Python `$` also matches just before a trailing newline, so
# `"CHEMBL204\n"` passed a `^CHEMBL\d+$` shape check, was pulled (0 rows, the filter being an exact
# string match), missed on /target and was reported as `unknown_to_chembl` -- a padded real target
# labelled as an id ChEMBL has never heard of. Measured 2026-10-17.
_CHEMBL_ID = re.compile(r"\ACHEMBL\d+\Z")

# A human panel of well-populated targets, chosen before measuring anything, for the headline. Counts
# are pchembl-bearing activity rows at the time of writing (ChEMBL 36).
PANEL_TARGETS = {
    "CHEMBL204": "Prothrombin (thrombin)",       # 6516 rows
    "CHEMBL244": "Coagulation factor X",         # 7525
    "CHEMBL279": "VEGFR2 / KDR",                 # 14484
    "CHEMBL233": "mu opioid receptor",           # 11474
    "CHEMBL217": "Dopamine D2 receptor",         # 15078
    "CHEMBL240": "hERG / KCNH2",                 # 14263
}

# Filled in by the test/validation run of `panel_noise_floor(PANEL_TARGETS)`; see tests/test_replicates.py.
# Stored so a brief can cite the noise floor without re-running the panel, and so a future ChEMBL release
# that moves these numbers shows up as a test failure rather than as silence.
PANEL_MEASURED = {
    "chembl_release_note": "measured 2026-10-17 against the live ChEMBL REST API (release 36)",
    # Every number below, intervals included, comes from this one command. An earlier version of this
    # constant pooled two runs -- the quantile intervals from n_boot=600 and the false-cliff-rate
    # intervals from n_boot=1000 -- so the stored command regenerated the point estimates but not the
    # intervals. test_panel_command_regenerates_stored_ci now re-runs it and compares exactly.
    "command": "panel_noise_floor(PANEL_TARGETS, n_boot=1000, seed=7)",
    "n_boot": 1000,
    "n_targets": 6,
    "n_rows_pulled": 69340,
    "n_groups": 5875,
    "group_on": "parent_molecule_chembl_id",
    "drop_potential_duplicates": True,
    "max_group_size": 12,
    "seed": 7,
    # The inter-laboratory floor. This is the stratum a cliff or matched-pair brief needs.
    "cross_document": {
        "n_pairs": 4086, "n_molecules": 1479,
        "mean_abs_delta": 0.6987, "median_abs_delta": 0.47, "median_ci": (0.44, 0.50),
        "p75_abs_delta": 0.97, "p75_ci": (0.92, 1.01),
        "p90_abs_delta": 1.685, "p90_ci": (1.56, 1.79),
        "p95_abs_delta": 2.2575, "p95_ci": (2.0719, 2.4100),
        "false_cliff_rate_at_1_log": 0.2425,
        "false_cliff_rate_at_1_log_ci": (0.2220, 0.2629),
        "false_cliff_rate_k": 991,
        "exact_tie_fraction": 0.0428,
    },
    "cross_assay_same_document": {
        "n_pairs": 7572, "n_molecules": 3367, "median_abs_delta": 0.27,
        "false_cliff_rate_at_1_log": 0.2211, "false_cliff_rate_at_1_log_ci": (0.1967, 0.2492),
    },
    "within_assay": {
        "n_pairs": 2241, "n_molecules": 1516, "median_abs_delta": 0.07,
        "false_cliff_rate_at_1_log": 0.1062, "false_cliff_rate_at_1_log_ci": (0.0905, 0.1230),
    },
    # How the floor falls as the cut rises; cross_document stratum.
    "cut_curve": {"0.5": 0.4848, "1.0": 0.2425, "1.5": 0.1273, "2.0": 0.0678},
    # Per-target cross-document false-cliff rate at 1 log, ascending: factor X ... hERG.
    "per_target_rate_at_1_log": [0.1582, 0.2061, 0.2297, 0.2460, 0.2599, 0.2971],
    # What the same pull looks like WITHOUT the duplicate filter (docstring trap 1), for contrast only.
    # Point estimates only (no intervals), and from a different pull than "command" above:
    #   panel_noise_floor(PANEL_TARGETS, seed=7, drop_potential_duplicates=False)
    "cross_document_without_duplicate_filter": {
        "n_pairs": 13353, "median_abs_delta": 0.0, "exact_tie_fraction": 0.5285,
        "false_cliff_rate_at_1_log": 0.0887,
    },
    "note": ("a floor on the false-positive side of a cliff call, measured on published records; it "
             "folds real assay-format differences in with transcription error and must not be "
             "subtracted from any single measurement. tests/test_replicates.py re-derives these "
             "figures live and asserts them against tolerances, so a ChEMBL release that moves them "
             "fails the test rather than passing silently."),
}


# --------------------------------------------------------------------------------------------------
# pull + group
# --------------------------------------------------------------------------------------------------
def _f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _id_shape(target_chembl_id):
    """``(raw_string, is_well_formed)`` for whatever the caller passed as a target id.

    The raw string is what the activity filter will be given, verbatim: no strip, no upper. ``None``
    and a non-string become ``""``/``str(...)`` so the shape check can refuse them *before* a pull.
    """
    raw = "" if target_chembl_id is None else str(target_chembl_id)
    return raw, bool(_CHEMBL_ID.match(raw))


def _classify_empty(chembl, target_chembl_id, n_rows):
    """Why did this target produce no replicate groups? Returns ``(empty_reason, detail)``.

    Only called when there are no groups, so the happy path costs no extra request. An unknown,
    wrong-slot or merely padded identifier is indistinguishable from a real absence by row count alone
    (module docstring §9), so the identifier is resolved against ``/target`` and, failing that,
    ``/molecule``, ``/assay`` and ``/document``.

    **The string resolved here is byte-identical to the one the activity pull queried** --
    ``detail["identifier"]`` is the raw value, never stripped or upper-cased. An earlier version
    resolved ``target_chembl_id.strip()``, so ``"  CHEMBL204  "`` (0 activity rows) was verified as
    Prothrombin and reported as a real absence of replication; ``detail["identifier_as_queried"]``
    records the repr so that can be seen rather than inferred.

    A client with no ``.target``/``.molecule`` (a test double) returns ``identifier_unverifiable``
    with ``identifier_verified: False`` rather than claiming the id resolved. ``unknown_to_chembl``
    requires all four probes to have **completed**: if the ``/assay`` or ``/document`` probe raises or
    is unavailable, the reason is ``identifier_unverifiable`` with ``detail["probe_errors"]``, because
    "ChEMBL has never heard of this id" is a lookup fact and a failed probe is infrastructure.
    """
    raw, well_formed = _id_shape(target_chembl_id)
    detail = {"identifier": raw, "identifier_as_queried": repr(target_chembl_id),
              "identifier_verified": False, "resolved_as": None}
    if not well_formed:
        # No request is issued, and none was issued for the pull either: there is nothing to resolve.
        detail["identifier_verified"] = True
        return "malformed_identifier", detail
    if not (hasattr(chembl, "target") and hasattr(chembl, "molecule")):
        detail["unverifiable_reason"] = (
            f"{type(chembl).__name__} has no .target/.molecule, so this module could not check whether "
            f"{raw} is a ChEMBL target at all")
        return "identifier_unverifiable", detail
    detail["identifier_verified"] = True
    rec = chembl.target(raw)
    if rec:
        detail["resolved_as"] = "target"
        detail["target_type"] = rec.get("target_type")
        detail["pref_name"] = rec.get("pref_name")
        return ("target_has_no_activity_rows" if not n_rows else "target_has_no_replicate_groups"), detail
    mol = chembl.molecule(raw)
    if mol:
        detail["resolved_as"] = "molecule"
        detail["pref_name"] = mol.get("pref_name")
        return "not_a_target", detail
    # A pasted assay or document id is the other half of the "wrong slot" error, and both are
    # well-formed CHEMBL<digits> (measured 2026-10-17: CHEMBL1217643 is an assay, CHEMBL1121978 a
    # document). Probed only once both /target and /molecule have missed, so a real target costs
    # nothing extra.
    probes = (("assay", "assays_by_id", "description",
               lambda: (chembl.assays_by_id([raw]) or {}).get(raw)),
              ("document", "documents", "title",
               lambda: ((chembl.documents([raw]) or {}).get("by_document") or {}).get(raw)))
    errors = {}
    for kind, method, name_field, probe in probes:
        if not hasattr(chembl, method):
            errors[kind] = f"this client has no .{method}"
            continue
        try:
            rec = probe()
        except Exception as e:                       # pragma: no cover - transport failure
            errors[kind] = f"{type(e).__name__}: {e}"
            continue
        if rec:
            detail["resolved_as"] = kind
            detail["pref_name"] = rec.get(name_field)
            return "not_a_target", detail
    if errors:
        # A probe that failed is not a probe that missed: "ChEMBL has never heard of this id" would be
        # an infrastructure condition published as a lookup fact.
        detail["probe_errors"] = errors
        detail["identifier_verified"] = False
        detail["unverifiable_reason"] = (
            f"{raw} is not a target or a molecule, and the assay/document probes did not complete ("
            + "; ".join(f"{k}: {v}" for k, v in errors.items()) + "), so 'unknown to ChEMBL' cannot "
            "be asserted")
        return "identifier_unverifiable", detail
    return "unknown_to_chembl", detail


def _identifier_warning(reason, detail):
    """The loud text for the empty_reasons in ``NON_MEASUREMENT_EMPTY_REASONS``. None for the others."""
    if reason not in NON_MEASUREMENT_EMPTY_REASONS:
        return None
    tid = detail.get("identifier")
    if reason == "malformed_identifier":
        # An empty string here is usually None or a missing key upstream, so show what was passed.
        shown = repr(tid) if str(tid) else detail.get("identifier_as_queried", "''")
        what = f"{shown} is not a ChEMBL identifier (expected CHEMBL<digits>)"
        repaired = str(tid).strip().upper()
        if _CHEMBL_ID.match(repaired):
            bits = []
            if str(tid).strip() != str(tid):
                bits.append("surrounding whitespace")
            if str(tid).strip() != repaired:
                bits.append("the wrong case")
            what += (f"; it is {repaired!r} with " + " and ".join(bits)
                     + ". The activity filter is an exact, case-sensitive string match, so the "
                       f"unrepaired form matches 0 rows -- pass {repaired!r}. It was NOT repaired for "
                       "you, because silently normalising it would hide this")
    elif reason == "not_a_target":
        name = detail.get("pref_name") or f"a {detail.get('resolved_as')}"
        what = (f"{tid} resolves to a ChEMBL {detail.get('resolved_as')} ({name}), not to a target; a "
                "molecule, assay or document id in the target slot returns zero activity rows")
    elif reason == "identifier_unverifiable":
        what = detail.get("unverifiable_reason") or (
            f"{tid} could not be resolved: this client cannot look identifiers up")
        return (f"IDENTIFIER NOT VERIFIED: {what}. The empty result below is therefore not "
                "distinguishable from a lookup failure, and must not be reported as 'this target has "
                "no replicate measurements'.")
    elif reason == "unresolved_identifiers_in_panel":
        return (f"IDENTIFIER DID NOT RESOLVE for {detail.get('panel_detail') or 'this panel'}. Those "
                "targets contributed no pairs at all, which is a lookup failure and not a measurement: "
                "the pooled numbers cover only the targets that did resolve, and must not be reported "
                "as 'these targets have no replicate measurements'.")
    else:
        what = (f"{tid} is not known to ChEMBL as a target, a molecule, an assay or a document")
    return (f"IDENTIFIER DID NOT RESOLVE: {what}. The empty result below is a lookup failure, not a "
            "measurement: it must not be reported as 'this target has no replicate measurements'.")


def replicate_groups(target_chembl_id, chembl=None, standard_types=POTENCY_TYPES,
                     group_on="parent_molecule_chembl_id", drop_potential_duplicates=True,
                     drop_variant_assays=True, require_units="nM", min_confidence=None,
                     max_records=40_000):
    """Replicate groups for one target: every (molecule, target, standard_type) measured more than once.

    Returns a dict::

        {"target_chembl_id": ..., "groups": [...], "info": {...}}

    where each group is::

        {"group_key": (molecule, target, standard_type), "molecule": ..., "target_chembl_id": ...,
         "standard_type": ..., "n": int, "n_assays": int, "n_documents": int,
         "pchembl_min": float, "pchembl_max": float, "range": float, "sd": float|None,
         "measurements": [{"pchembl", "assay_chembl_id", "document_chembl_id", "document_year",
                           "standard_value", "standard_units", "src_id", "activity_id",
                           "molecule_chembl_id", "potential_duplicate"}, ...]}

    ``sd`` is the sample standard deviation (ddof=1), so it is None for n == 1 -- but n == 1 groups are
    not returned: a group here always has n >= 2.

    Filtering, all of it client-side on the returned rows because the endpoint drops unrecognised
    parameters silently (module docstring §5):

    * ``standard_relation == '='`` is **asserted**, not requested. A row with any other relation is a
      censored value, counted in ``info["n_dropped_censored"]`` and dropped.
    * ``pchembl_value`` must parse to a finite float (``require_pchembl=True`` upstream).
    * ``drop_potential_duplicates`` removes rows ChEMBL flags as re-deposits of another row. **Leave
      this on.** With it off, half of all cross-document pairs on thrombin are exact ties and the noise
      floor comes out 2.6x too small (docstring §1). The dropped count is reported either way.
    * ``drop_variant_assays`` removes rows with a non-null ``assay_variant_mutation``.
    * ``require_units`` (default ``"nM"``) drops rows whose ``standard_units`` differ, so a group is
      never built from two different unit conventions. Pass None to keep everything and inspect
      ``info["units"]`` yourself.
    * ``min_confidence``, if set, joins assay metadata via ``ChEMBL.activities_with_assay`` and keeps
      only assays whose target-assignment ``confidence_score`` is at least that. This costs extra API
      calls; it is off by default because every row here is already filtered to one named target, and
      because ``confidence_score`` describes target assignment rather than measurement quality.

    ``info`` carries ``n_rows_pulled``, every drop count, ``truncated`` (True when ``max_records`` capped
    the pull -- a capped pull is a different claim and must not be reported as a complete one, and the
    flag is carried through ``replicate_pairs``, ``noise_floor`` and ``false_cliff_rate``),
    ``n_groups``, ``n_measurements_in_groups``, ``n_assays_spanning_documents`` (see below), the
    ``standard_type`` histogram, and ``empty_reason``.

    ``empty_reason`` is None whenever a group was found and one of ``EMPTY_REASONS`` otherwise. **Read
    it before writing that a target has no replicates** (docstring §9): everything in
    ``NON_MEASUREMENT_EMPTY_REASONS`` means the lookup missed or was never checkable, and comes with a
    loud ``info["identifier_warning"]`` plus an ``info["identifier_check"]`` record of what the
    identifier resolved to; ``target_has_no_activity_rows`` and ``target_has_no_replicate_groups`` are
    the two real absences, and only they get ``info["empty_note"]``.
    Measured 2026-10-17: ``CHEMBL1166`` (argatroban, a molecule id in the target slot) ->
    ``not_a_target``; ``CHEMBL1217643`` (an assay id) and ``CHEMBL1121978`` (a document id) ->
    ``not_a_target``; ``CHEMBL99999999`` -> ``unknown_to_chembl``; ``"  CHEMBL204  "``, ``"chembl204"``
    and ``None`` -> ``malformed_identifier``; ``CHEMBL3217`` (a real target, 5 pchembl rows, nothing
    measured twice) -> ``target_has_no_replicate_groups``. The identifier is resolved only when the
    result is empty, so a target with groups costs no extra request.

    **The id is shape-checked before the pull.** An identifier that is not exactly ``CHEMBL<digits>``
    -- padded, lower-cased, ``None``, or a molecule name -- issues **no request at all** and returns
    ``malformed_identifier``. It is never stripped or upper-cased on the caller's behalf: the activity
    filter is an exact string match, so a padded real target returns 0 rows, and normalising it before
    resolving it is what once made ``"  CHEMBL204  "`` (6516 rows unpadded) report a verified
    "Prothrombin" with no replicates. Before this check, ``replicate_groups(None)`` dropped the filter
    entirely and pulled up to ``max_records`` unfiltered activity rows (~40 requests at the default)
    before the client's own filter assertion raised.

    ``n_assays_spanning_documents`` is a measured invariant, not an assumption: this module treats
    "different document" as implying "different assay", and on thrombin 0 of the 606 retained assays
    span more than one document. It is reported per target so a caller can see if that ever stops being
    true.
    """
    c = chembl or ChEMBL()
    # Shape-check BEFORE the pull. `bio.http` drops a None parameter from the query string, so
    # target_chembl_id=None used to become an unfiltered activity pull (measured: one page of 1000 rows
    # carried 1000 foreign target ids) that only raised inside the client afterwards; and a padded or
    # mis-cased id matches 0 rows, which is a lookup failure dressed as a biological negative.
    _raw_id, _well_formed = _id_shape(target_chembl_id)
    if _well_formed:
        acts = c.activities(target_chembl_id=target_chembl_id, max_records=max_records,
                            require_pchembl=True)
        truncated = bool(c.truncated)
    else:
        acts, truncated = [], False
    n_pulled = len(acts)
    if min_confidence is not None and acts:
        ids = sorted({a.get("assay_chembl_id") for a in acts if a.get("assay_chembl_id")})
        assays = c.assays_by_id(ids)
        kept, dropped_conf, unjoined = [], 0, 0
        for a in acts:
            rec = assays.get(a.get("assay_chembl_id"))
            if rec is None:
                unjoined += 1
                continue
            cs = rec.get("confidence_score")
            if cs is None or float(cs) < float(min_confidence):
                dropped_conf += 1
                continue
            a = dict(a, confidence_score=cs)
            kept.append(a)
        acts, n_dropped_conf, n_unjoined = kept, dropped_conf, unjoined
    else:
        n_dropped_conf, n_unjoined = 0, 0

    wanted_types = None if standard_types is None else {str(t) for t in standard_types}
    if group_on not in ("parent_molecule_chembl_id", "molecule_chembl_id"):
        raise ValueError("group_on must be 'parent_molecule_chembl_id' or 'molecule_chembl_id'")

    n_censored = n_flagged = n_variant = n_bad_units = n_wrong_type = n_no_value = n_salt_collapsed = 0
    units_seen, types_seen, rows = Counter(), Counter(), []
    for a in acts:
        rel = (a.get("standard_relation") or "").strip()
        if rel != "=":
            # Not a measurement of a value. ChEMBL nulls pchembl_value for these, so this count should
            # be 0; it is checked rather than assumed (docstring §4).
            n_censored += 1
            continue
        st = (a.get("standard_type") or "").strip()
        types_seen[st] += 1
        if wanted_types is not None and st not in wanted_types:
            n_wrong_type += 1
            continue
        if drop_potential_duplicates and int(a.get("potential_duplicate") or 0):
            n_flagged += 1
            continue
        if drop_variant_assays and (a.get("assay_variant_mutation") or a.get("assay_variant_accession")):
            n_variant += 1
            continue
        units = (a.get("standard_units") or "").strip()
        units_seen[units] += 1
        if require_units is not None and units != require_units:
            n_bad_units += 1
            continue
        p = _f(a.get("pchembl_value"))
        if p is None:
            n_no_value += 1
            continue
        mol = a.get(group_on)
        if not mol or not a.get("assay_chembl_id") or not a.get("document_chembl_id"):
            n_no_value += 1
            continue
        if group_on == "parent_molecule_chembl_id" and mol != a.get("molecule_chembl_id"):
            n_salt_collapsed += 1
        rows.append({"pchembl": p, "assay_chembl_id": a["assay_chembl_id"],
                     "document_chembl_id": a["document_chembl_id"],
                     "document_year": a.get("document_year"),
                     "standard_value": a.get("standard_value"), "standard_units": units,
                     "src_id": a.get("src_id"), "activity_id": a.get("activity_id"),
                     "molecule_chembl_id": a.get("molecule_chembl_id"),
                     "potential_duplicate": int(a.get("potential_duplicate") or 0),
                     "_mol": mol, "_type": st})

    # measured invariant: does any assay record span more than one document?
    a2d = defaultdict(set)
    for r in rows:
        a2d[r["assay_chembl_id"]].add(r["document_chembl_id"])
    n_span = sum(1 for v in a2d.values() if len(v) > 1)

    buckets = defaultdict(list)
    for r in rows:
        buckets[(r["_mol"], target_chembl_id, r["_type"])].append(r)

    groups = []
    for key, ms in sorted(buckets.items()):
        if len(ms) < 2:
            continue
        ms = sorted(ms, key=lambda r: (r["document_chembl_id"], r["assay_chembl_id"],
                                       r["activity_id"] or 0))
        vals = [m["pchembl"] for m in ms]
        groups.append({
            "group_key": key, "molecule": key[0], "target_chembl_id": key[1], "standard_type": key[2],
            "n": len(ms),
            "n_assays": len({m["assay_chembl_id"] for m in ms}),
            "n_documents": len({m["document_chembl_id"] for m in ms}),
            "pchembl_min": min(vals), "pchembl_max": max(vals),
            "range": max(vals) - min(vals),
            "sd": float(np.std(vals, ddof=1)) if len(vals) > 1 else None,
            "measurements": [{k: v for k, v in m.items() if not k.startswith("_")} for m in ms],
        })

    info = {
        "target_chembl_id": target_chembl_id,
        "identifier_as_queried": _raw_id, "identifier_well_formed": _well_formed,
        "activity_pull_issued": bool(_well_formed),
        "n_rows_pulled": n_pulled, "n_rows_kept": len(rows), "truncated": truncated,
        "n_dropped_censored": n_censored, "n_dropped_potential_duplicate": n_flagged,
        "n_dropped_variant_assay": n_variant, "n_dropped_units": n_bad_units,
        "n_dropped_other_standard_type": n_wrong_type, "n_dropped_unparseable": n_no_value,
        "n_dropped_low_confidence": n_dropped_conf, "n_unjoined_assays": n_unjoined,
        "n_salt_rows_collapsed_to_parent": n_salt_collapsed,
        "group_on": group_on, "drop_potential_duplicates": bool(drop_potential_duplicates),
        "drop_variant_assays": bool(drop_variant_assays), "require_units": require_units,
        "min_confidence": min_confidence,
        "standard_type_histogram": dict(types_seen.most_common()),
        "units_histogram": dict(units_seen.most_common()),
        "n_distinct_molecules": len({r["_mol"] for r in rows}),
        "n_assays": len(a2d), "n_documents": len({r["document_chembl_id"] for r in rows}),
        "n_assays_spanning_documents": n_span,
        "n_groups": len(groups),
        "n_measurements_in_groups": sum(g["n"] for g in groups),
        "n_groups_cross_document": sum(1 for g in groups if g["n_documents"] > 1),
        "note": ("counts are counts of published records, not of experiments performed; a compound with "
                 "one measurement is not a compound measured once"),
    }
    if groups:
        info["empty_reason"] = None
    elif n_pulled and not rows:
        # Rows existed and this module's own options discarded all of them. The identifier is not in
        # question -- the pull returned records for it -- so no probe is issued and no biological
        # sentence is written. The reason is chosen from n_rows_kept, which the earlier version never
        # consulted: it read n_rows_pulled only, so there was no reason value for this case at all.
        dropped = {k: v for k, v in info.items()
                   if k.startswith("n_dropped") and v} or {"n_dropped": n_pulled}
        info["empty_reason"] = "filters_removed_every_row"
        info["filter_note"] = (
            f"{n_pulled} pchembl rows were pulled for {target_chembl_id} and none survived this "
            f"module's own filters ({dropped}; require_units={require_units!r}, "
            f"min_confidence={min_confidence!r}, standard_types={tuple(standard_types)!r}, "
            f"drop_potential_duplicates={bool(drop_potential_duplicates)}, "
            f"drop_variant_assays={bool(drop_variant_assays)}). That is a property of these options, "
            f"not of the archive: relax them or report the filter, and do not read this as an absence "
            f"of replication.")
        info["identifier_warning"] = info["filter_note"]
    else:
        # No groups is ambiguous between a real target with no repeated measurements and a lookup that
        # missed entirely (docstring §9). Resolve the identifier and say which.
        reason, detail = _classify_empty(c, target_chembl_id, n_pulled)
        info["empty_reason"] = reason
        info["identifier_check"] = detail
        warn = _identifier_warning(reason, detail)
        if warn:
            info["identifier_warning"] = warn
        else:
            # Only reachable with resolved_as == 'target', i.e. an identifier this module checked
            # itself. The sentence asserts that the lookup worked, so it is gated on the check having
            # actually happened rather than on "no warning was produced".
            assert detail.get("identifier_verified") and detail.get("resolved_as") == "target", detail
            info["empty_note"] = (
                f"{target_chembl_id} resolved as a target ({detail.get('pref_name')}, "
                f"{detail.get('target_type')}) but yielded no replicate group: "
                f"{n_pulled} pchembl rows pulled, {len(rows)} retained, no (parent molecule, target, "
                "standard_type) measured more than once. That is a real absence of replication in "
                "ChEMBL's records, not an absence of experiments")
    if n_censored:
        # Loud, because it means pchembl_value stopped implying standard_relation '=' and every
        # downstream |Delta| would then include a censored bound.
        info["censoring_warning"] = (
            f"{n_censored} pchembl-bearing rows had standard_relation != '='; they were dropped, but "
            "this contradicts the measured ChEMBL behaviour documented in this module and the "
            "assumption should be re-checked")
    return {"target_chembl_id": target_chembl_id, "groups": groups, "info": info}


# --------------------------------------------------------------------------------------------------
# pairs
# --------------------------------------------------------------------------------------------------
def replicate_pairs(groups_result, max_group_size=12, max_pairs=500_000, exclude_exact_ties=False):
    """All within-group measurement pairs, each labelled with its replication stratum.

    Returns ``{"pairs": [...], "info": {...}}``. Each pair::

        {"cluster": group_key, "molecule": ..., "target_chembl_id": ..., "standard_type": ...,
         "stratum": one of STRATA, "abs_delta": float, "delta": float,
         "pchembl_a": float, "pchembl_b": float, "assay_a", "assay_b", "document_a", "document_b",
         "year_a", "year_b", "exact_value_tie": bool}

    ``delta`` is b - a with the pair ordered by (document, assay, activity_id), so it is a fixed,
    reproducible direction and not a potency claim; use ``abs_delta`` for a noise floor.

    **``cluster`` is the field to pass to ``stats.bootstrap_ci(..., cluster=...)``** -- it is the
    ``(molecule, target, standard_type)`` group key. Pairs within a group share measurements and are not
    independent (docstring §8). An iid interval over these pairs is fake precision.

    Pairs grow as n(n-1)/2, so groups larger than ``max_group_size`` are **refused**: they are listed in
    ``info["refused_groups"]`` with their size and contribute no pairs. Truncating such a group would
    change which pairs exist, which is worse than excluding it; excluding it is reported. If the total
    would exceed ``max_pairs``, ``ReplicateError`` is raised rather than a partial set returned.

    ``info`` carries the pull's provenance forward from ``groups_result["info"]``: ``target_chembl_id``,
    ``n_rows_pulled``, ``truncated`` (with a loud ``truncation_warning``), ``identifier_warning`` and
    ``empty_reason``. A capped pull and an unresolved identifier both change what every number
    downstream means, so neither stops here.

    ``exclude_exact_ties`` additionally drops pairs whose two ``standard_value`` strings are identical.
    Those are residual re-deposits that ChEMBL's ``potential_duplicate`` flag missed (dabigatran's
    thrombin IC50 of 1.23 nM appears twice in one assay record, unflagged). Off by default because a
    genuine redetermination can legitimately land on the same rounded value; the count is always
    reported as ``n_exact_value_ties``.
    """
    if isinstance(groups_result, dict):
        if "groups" not in groups_result:
            raise ValueError(
                "replicate_pairs expects the result of replicate_groups (a dict with a 'groups' key); "
                f"got a dict with keys {sorted(groups_result)}."
                + (" That looks like a replicate_pairs result -- it is already pairs."
                   if "pairs" in groups_result else ""))
        groups, src = groups_result["groups"], dict(groups_result.get("info") or {})
    else:
        groups, src = list(groups_result), {}
    refused = [{"group_key": g["group_key"], "n": g["n"],
                "n_pairs_would_be": g["n"] * (g["n"] - 1) // 2}
               for g in groups if g["n"] > int(max_group_size)]
    usable = [g for g in groups if g["n"] <= int(max_group_size)]
    planned = sum(g["n"] * (g["n"] - 1) // 2 for g in usable)
    if planned > int(max_pairs):
        raise ReplicateError(
            f"{planned} pairs exceeds max_pairs={max_pairs}; refusing rather than returning a partial "
            "set. Lower max_group_size, restrict standard_types, or raise max_pairs deliberately.")

    pairs, n_ties, strata = [], 0, Counter()
    for g in usable:
        ms = g["measurements"]
        for i in range(len(ms)):
            for j in range(i + 1, len(ms)):
                a, b = ms[i], ms[j]
                if a["assay_chembl_id"] == b["assay_chembl_id"]:
                    stratum = "within_assay"
                elif a["document_chembl_id"] == b["document_chembl_id"]:
                    stratum = "cross_assay_same_document"
                else:
                    stratum = "cross_document"
                tie = (a["standard_value"] is not None
                       and str(a["standard_value"]) == str(b["standard_value"]))
                n_ties += bool(tie)
                if exclude_exact_ties and tie:
                    continue
                d = b["pchembl"] - a["pchembl"]
                strata[stratum] += 1
                pairs.append({
                    "cluster": g["group_key"], "molecule": g["molecule"],
                    "target_chembl_id": g["target_chembl_id"], "standard_type": g["standard_type"],
                    "stratum": stratum, "delta": d, "abs_delta": abs(d),
                    "pchembl_a": a["pchembl"], "pchembl_b": b["pchembl"],
                    "assay_a": a["assay_chembl_id"], "assay_b": b["assay_chembl_id"],
                    "document_a": a["document_chembl_id"], "document_b": b["document_chembl_id"],
                    "year_a": a.get("document_year"), "year_b": b.get("document_year"),
                    "exact_value_tie": bool(tie),
                })
    info = {
        "n_pairs": len(pairs), "n_groups_used": len(usable), "n_groups_refused": len(refused),
        "refused_groups": refused, "max_group_size": int(max_group_size),
        "n_pairs_refused": sum(r["n_pairs_would_be"] for r in refused),
        "n_exact_value_ties": n_ties, "exclude_exact_ties": bool(exclude_exact_ties),
        "strata_counts": {s: strata.get(s, 0) for s in STRATA},
        "n_molecules": len({p["cluster"] for p in pairs}),
        "cluster_field": "cluster",
        "cluster_note": ("pairs within one (molecule, target, standard_type) group share measurements; "
                         "pass [p['cluster'] for p in pairs] to stats.bootstrap_ci(cluster=...)"),
    }
    # Carry the pull's provenance forward. `truncated` used to stop here, so a caller asking for the
    # noise floor of a capped pull got a number with nothing saying it was capped.
    info["target_chembl_id"] = src.get("target_chembl_id")
    info["n_rows_pulled"] = src.get("n_rows_pulled")
    info["truncated"] = bool(src.get("truncated"))
    if info["truncated"]:
        info["truncation_warning"] = (
            f"the underlying pull for {src.get('target_chembl_id')} hit max_records "
            f"({src.get('n_rows_pulled')} rows) and is truncated; every count and rate downstream "
            "describes that capped subset, not the target's record, and must not be reported as a "
            "complete pull")
    if src.get("identifier_warning"):
        info["identifier_warning"] = src["identifier_warning"]
    if pairs:
        info["empty_reason"] = None
    elif src.get("empty_reason"):
        info["empty_reason"] = src["empty_reason"]
    elif refused and not any(g["n"] <= int(max_group_size) for g in groups):
        info["empty_reason"] = "all_groups_refused_as_oversized"
    elif exclude_exact_ties and n_ties:
        info["empty_reason"] = "all_pairs_excluded_as_exact_ties"
    elif not groups:
        # A bare empty list (or a hand-built result) with no pull behind it. "This target has no
        # replicate groups" would be a verdict about a target that was never queried.
        info["empty_reason"] = "no_input_groups"
        info["empty_note"] = ("replicate_pairs was given 0 groups and no pull provenance, so there is "
                              "nothing to pair: this describes the input, not any target")
    else:
        info["empty_reason"] = "target_has_no_replicate_groups"
    return {"pairs": pairs, "info": info}


def _pairs_info(pairs_result):
    """The info dict of a pairs result, or {} for a bare list of pairs. Never raises KeyError."""
    return dict((pairs_result.get("info") or {})) if isinstance(pairs_result, dict) else {}


def _carry_forward(info):
    """The fields of a pairs ``info`` that change what a downstream number means: truncation and a
    failed identifier lookup. Returned as a dict to merge into the result."""
    out = {}
    if info.get("truncated"):
        out["truncated"] = True
        out["truncation_warning"] = info.get("truncation_warning") or (
            "the underlying pull was truncated by max_records; this rate describes a capped subset")
    if info.get("identifier_warning"):
        out["identifier_warning"] = info["identifier_warning"]
    return out


def _degenerate_note(n_units, n_pairs, what):
    """The loud fields for a zero-width interval. A bootstrap over one cluster resamples that cluster
    every time, so every replicate is identical and the 95% interval collapses onto the estimate. That
    is not precision: this repository's verifier fails a BRIEF that publishes a zero-width 95% interval
    as a critical fake-precision failure, so the library says so here rather than handing one over
    silently. ``stats.wilson_ci`` on the same k/n is the honest fallback for a proportion."""
    why = ("the clustered bootstrap has nothing to resample" if n_units < 2 else
           "the statistic took the same value in every resample")
    return {
        "degenerate_interval": True,
        "degenerate_interval_warning": (
            f"ZERO-WIDTH 95% INTERVAL on {what}: {n_pairs} pair(s) over {n_units} resampling "
            f"cluster(s), so {why} and the interval collapsed onto the estimate. DO NOT PUBLISH this "
            "as an interval -- the verifier fails a zero-width 95% interval as fake precision. Report "
            "the n instead, or widen the stratum/panel until there are enough independent clusters "
            "(>= ~10) to resample."),
    }


def _stratum_pairs(pairs_result, stratum):
    if isinstance(pairs_result, dict):
        if "pairs" not in pairs_result:
            raise ValueError(
                "expected the result of replicate_pairs (a dict with a 'pairs' key); got a dict with "
                f"keys {sorted(pairs_result)}."
                + (" That looks like a replicate_groups result -- pass it through replicate_pairs first."
                   if "groups" in pairs_result else ""))
        pairs = pairs_result["pairs"]
    else:
        pairs = list(pairs_result)
    if stratum in (None, "all"):
        return pairs
    if stratum not in STRATA:
        raise ValueError(f"stratum must be one of {STRATA} or 'all', got {stratum!r}")
    return [p for p in pairs if p["stratum"] == stratum]


# --------------------------------------------------------------------------------------------------
# the noise floor itself
# --------------------------------------------------------------------------------------------------
def noise_floor(pairs_result, quantiles=(0.5, 0.75, 0.9, 0.95), n_boot=2000, seed=7, conf=0.95,
                strata=STRATA):
    """Quantiles of |Delta pchembl| between replicate measurements, **per stratum**, with
    molecule-clustered bootstrap intervals.

    Returns ``{"by_stratum": {stratum: {...}}, "info": {...}}``. Each stratum entry carries ``n_pairs``,
    ``n_molecules``, ``mean_abs_delta``, ``sd_abs_delta``, ``quantiles`` (a dict keyed by the quantile,
    each value a ``stats.bootstrap_ci`` dict with ``estimate``, ``ci``, ``n``, ``n_units``, ``method``,
    ``seed``) and ``exact_tie_fraction``.

    The strata are reported separately and **must not be pooled**: ``within_assay`` is replication
    inside one assay record, ``cross_assay_same_document`` is one laboratory using several protocols, and
    ``cross_document`` is the inter-laboratory quantity. Only the last one is a null for "two different
    laboratories disagree by this much". A stratum with no pairs comes back with
    ``"empty_reason": "no_pairs_in_stratum"`` and NaN estimates -- which means this target/filter
    combination produced no such comparison, **not** that replicates agree perfectly. If the identifier
    never resolved or could not be verified, the stratum's ``empty_reason`` is that failure instead (one
    of ``NON_MEASUREMENT_EMPTY_REASONS``), its ``note`` says so and ``identifier_warning`` comes with
    it; an empty input likewise keeps its ``EMPTY_INPUT_REASONS`` reason. A stratum whose clustered
    interval is zero-width also carries ``degenerate_interval`` and its warning, and ``truncated`` is
    carried forward from the pull.

    The interval resamples the ``(molecule, target, standard_type)`` cluster, so ``n_units`` is a count
    of molecules and will be far below ``n_pairs``. That gap is the point.
    """
    src = _pairs_info(pairs_result)
    carry = _carry_forward(src)
    # METHOD_EMPTY_REASONS is carried too. Without it an upstream `all_groups_refused_as_oversized`
    # (307 refused groups on thrombin at max_group_size=1) was collapsed to `no_pairs_in_stratum`
    # here, while false_cliff_rate and cliff_cut_curve on the SAME pairs result preserved it -- so a
    # caller reading noise_floor alone could not see that anything had been refused.
    upstream = (src.get("empty_reason")
                if src.get("empty_reason") in (NON_MEASUREMENT_EMPTY_REASONS + EMPTY_INPUT_REASONS
                                               + METHOD_EMPTY_REASONS)
                else None)
    out = {}
    for s in strata:
        ps = _stratum_pairs(pairs_result, s)
        if not ps:
            reason = upstream or "no_pairs_in_stratum"
            note = ("no pairs of this kind exist for this target/filter; not a statement "
                    "that replicates agree")
            if reason in NON_MEASUREMENT_EMPTY_REASONS:
                note = (f"no pairs, because the identifier never resolved or was never verified "
                        f"({reason}); this says nothing about any target -- see identifier_warning")
            elif reason in EMPTY_INPUT_REASONS:
                note = (f"no pairs, because the input was empty ({reason}); this describes the input, "
                        "not any target")
            elif reason in METHOD_EMPTY_REASONS:
                note = (f"no pairs survived this module's own options ({reason}); this describes the "
                        "filters, the group-size cap or the tie exclusion, not any target")
            out[s] = {"stratum": s, "n_pairs": 0, "n_molecules": 0,
                      "empty_reason": reason,
                      "mean_abs_delta": float("nan"), "sd_abs_delta": float("nan"), "quantiles": {},
                      "exact_tie_fraction": float("nan"),
                      "note": note}
            out[s].update(carry)
            continue
        d = [p["abs_delta"] for p in ps]
        cl = [p["cluster"] for p in ps]
        qs = {}
        for q in quantiles:
            qs[str(q)] = stats.bootstrap_ci(d, (lambda qq: (lambda xs: float(np.quantile(xs, qq))))(q),
                                            n_boot=n_boot, seed=seed, conf=conf, cluster=cl)
        out[s] = {
            "stratum": s, "n_pairs": len(ps), "n_molecules": len(set(cl)),
            "mean_abs_delta": float(np.mean(d)), "sd_abs_delta": float(np.std(d, ddof=1)) if len(d) > 1 else None,
            "median_abs_delta": float(np.median(d)),
            "quantiles": qs,
            "exact_tie_fraction": float(sum(p["exact_value_tie"] for p in ps) / len(ps)),
            "unit": "log10 potency units (pchembl)",
            "empty_reason": None,
        }
        out[s].update(carry)
        degenerate = sorted(q for q, b in qs.items()
                            if b.get("ci") and b["ci"][1] - b["ci"][0] <= 0)
        if degenerate:
            out[s].update(_degenerate_note(len(set(cl)), len(ps), f"quantiles {', '.join(degenerate)}"))
    info = dict(_pairs_info(pairs_result))
    info.update({"quantiles_requested": list(quantiles), "n_boot": n_boot, "seed": seed, "conf": conf,
                 "clustered_on": "(molecule, target_chembl_id, standard_type)"})
    return {"by_stratum": out, "info": info}


def false_cliff_rate(pairs_result, cut=1.0, stratum="cross_document", n_boot=2000, seed=7, conf=0.95):
    """**The number a cliff brief needs.** Fraction of same-compound replicate pairs whose
    |Delta pchembl| reaches ``cut`` log units -- i.e. pairs that would be called an activity cliff by a
    ``cut``-log rule if the two measurements had come from two different molecules.

    Returns the ``stats.bootstrap_ci`` dict for that proportion, resampled by molecule, plus
    ``n_pairs``, ``n_molecules``, ``k`` (pairs clearing the cut), ``cut``, ``stratum``, a
    ``wilson_ci_for_contrast`` and an ``interpretation`` string.

    ``wilson_ci_for_contrast`` is the iid binomial interval on the same k/n. It is included **only** to
    show how much narrower an interval that ignores clustering is; it is not the interval to report, and
    the field name says so.

    Two fields exist to stop a wrong number being published. ``empty_reason`` is None for a real
    estimate and otherwise one of ``EMPTY_REASONS``; when it is an identifier failure, an unverifiable
    identifier or an empty input, the ``interpretation`` says which instead of "not estimable here" --
    that wording is reserved for a *verified* target with no pairs of this kind -- and
    ``identifier_warning`` is carried through from the pull. ``degenerate_interval`` appears (with a loud
    ``degenerate_interval_warning``) when the clustered interval comes back **zero-width** -- one
    cluster has nothing to resample, so a single molecule measured twice gives estimate 1.0 and
    ci (1.0, 1.0). That is fake precision, not certainty; the verifier fails a brief that publishes it.
    ``truncated``/``truncation_warning`` likewise appear when the underlying pull was capped.

    Read the result as: a cliff rule at ``cut`` log units misclassifies this fraction of chemically
    identical comparisons. A matched-pair or cliff claim whose effect is near the cut is not
    distinguishable from this floor. It is a floor on the *false-positive* side of a cliff call and says
    nothing about how many real cliffs a cut misses.
    """
    ps = _stratum_pairs(pairs_result, stratum)
    src = _pairs_info(pairs_result)
    carry = _carry_forward(src)
    cut = float(cut)
    if not ps:
        reason = src.get("empty_reason") or "no_pairs_in_stratum"
        if reason in IDENTIFIER_EMPTY_REASONS or reason == "unresolved_identifiers_in_panel":
            # The identifier never resolved, so there is nothing to be estimable or not estimable.
            interp = ("the identifier did not resolve, so no replicate pairs could exist: this is a "
                      f"lookup failure ({reason}), not a false-cliff rate of zero and not a finding "
                      "about any target. See identifier_warning")
        elif reason == "identifier_unverifiable":
            interp = ("the identifier could not be verified by this client, so an empty result is not "
                      f"distinguishable from a lookup failure ({reason}): it is not a false-cliff rate "
                      "of zero and not a finding about any target. See identifier_warning")
        elif reason in EMPTY_INPUT_REASONS:
            interp = (f"the input contained nothing to measure ({reason}): no groups, no targets or no "
                      "cuts were supplied, so this describes the call and not any target")
        elif reason in METHOD_EMPTY_REASONS:
            # A filter, a group-size cap or a tie exclusion emptied the result. "Not estimable here"
            # is reserved for a verified target that genuinely has no pairs of this kind; saying it
            # about the caller's own options publishes a methodological choice as a property of the
            # archive. See the METHOD_EMPTY_REASONS comment.
            interp = (f"no pairs survived this module's own options ({reason}): that is a property of "
                      "the filters, the group-size cap or the tie exclusion, not of the target or of "
                      "ChEMBL's records. Relax them or report them; it is not a false-cliff rate of "
                      "zero and not an absence of replication. See identifier_warning or filter_note")
        else:
            interp = ("no replicate pairs of this kind; the false-cliff rate is not "
                      "estimable here, which is not the same as it being zero")
        out = {"estimate": float("nan"), "ci": (float("nan"), float("nan")), "n_pairs": 0,
               "n_molecules": 0, "k": 0, "cut": cut, "stratum": stratum,
               "empty_reason": reason, "interpretation": interp}
        out.update(carry)
        return out
    flags = [1.0 if p["abs_delta"] >= cut else 0.0 for p in ps]
    cl = [p["cluster"] for p in ps]
    boot = stats.bootstrap_ci(flags, lambda xs: float(np.mean(xs)), n_boot=n_boot, seed=seed,
                              conf=conf, cluster=cl)
    k = int(sum(flags))
    boot.update({
        "k": k, "n_pairs": len(ps), "n_molecules": len(set(cl)), "cut": cut, "stratum": stratum,
        "unit": "fraction of replicate pairs",
        "wilson_ci_for_contrast": stats.wilson_ci(k, len(ps), conf=conf)["ci"],
        "interpretation": (
            f"{boot['estimate']:.1%} of {len(ps)} same-compound {stratum} replicate pairs across "
            f"{len(set(cl))} molecule/type groups differ by >= {cut} log units for experimental "
            f"reasons alone; a {cut}-log cliff rule would call that fraction of chemically identical "
            "comparisons a cliff"),
        "wilson_note": ("the Wilson interval is iid over pairs and therefore too narrow; it is reported "
                        "only as a contrast with the molecule-clustered bootstrap interval in 'ci'"),
        "empty_reason": None,
    })
    boot.update(carry)
    if boot.get("ci") and boot["ci"][1] - boot["ci"][0] <= 0:
        boot.update(_degenerate_note(boot.get("n_units") or len(set(cl)), len(ps),
                                     f"the false-cliff rate at cut {cut}"))
    return boot


def cliff_cut_curve(pairs_result, cuts=(0.5, 1.0, 1.5, 2.0), stratum="cross_document",
                    n_boot=2000, seed=7, conf=0.95):
    """``false_cliff_rate`` at several cuts, so a brief can show how the floor falls as the cut rises.

    Returns ``{"stratum": ..., "curve": [ {cut, estimate, ci, k, n_pairs, n_molecules}, ... ]}``,
    monotone non-increasing in ``cut`` by construction (asserted).

    ``cuts`` need not be sorted: the curve is returned in ascending ``cut`` order and the monotonicity
    invariant is checked in that order, so ``cuts=(2.0, 0.5)`` is a legitimate argument and not a
    data-integrity violation. The check exists to catch a broken rate, so it must never fire merely
    because the caller listed its cuts in another order.

    ``truncated``, ``truncation_warning``, ``identifier_warning``, ``empty_reason`` and
    ``degenerate_interval`` are carried up from the underlying ``false_cliff_rate`` calls: a capped pull
    or an unresolved identifier changes every point on the curve.

    An empty ``cuts`` is a question about the call, not about the data: the curve is empty with
    ``empty_reason: "no_cuts_requested"`` and ``n_pairs_in_stratum`` saying how many pairs were there to
    cut. It must not read as ``no_pairs_in_stratum`` -- measured 2026-10-17, that mislabelled thrombin's
    359 real cross-document pairs (684 in all three strata) as absent.
    """
    wanted = sorted(float(c) for c in cuts)
    curve = []
    for cut in wanted:
        r = false_cliff_rate(pairs_result, cut=cut, stratum=stratum, n_boot=n_boot, seed=seed, conf=conf)
        row = {"cut": float(cut), "estimate": r["estimate"], "ci": r.get("ci"),
               "k": r.get("k"), "n_pairs": r.get("n_pairs"),
               "n_molecules": r.get("n_molecules")}
        if r.get("degenerate_interval"):
            row["degenerate_interval"] = True
        curve.append(row)
    est = [c["estimate"] for c in curve if c["estimate"] == c["estimate"]]
    if est != sorted(est, reverse=True):
        raise ReplicateError(
            "false-cliff rate must not rise with the cut (cuts in ascending order "
            f"{[c['cut'] for c in curve]}): {est}")
    # Why the curve is empty, if it is: no cuts asked for, or no pairs to cut. Deriving this from the
    # estimates alone reported 'no_pairs_in_stratum' for cuts=() on thrombin's 359 real cross-document
    # pairs -- the caller's own empty argument dressed as a statement about the data.
    src = _pairs_info(pairs_result)
    n_in_stratum = len(_stratum_pairs(pairs_result, stratum))
    if curve and est:
        reason = None
    elif not wanted:
        reason = "no_cuts_requested"
    else:
        reason = src.get("empty_reason") or "no_pairs_in_stratum"
    out = {"stratum": stratum, "curve": curve, "n_boot": n_boot, "seed": seed,
           "cuts_requested": wanted, "n_cuts": len(wanted), "n_pairs_in_stratum": n_in_stratum,
           "empty_reason": reason,
           "n_degenerate_intervals": sum(1 for c in curve if c.get("degenerate_interval"))}
    if reason == "no_cuts_requested":
        out["empty_note"] = (
            f"cuts was empty, so no rate was computed; {n_in_stratum} {stratum} pair(s) were available. "
            "This describes the call, not the data")
    out.update(_carry_forward(src))
    return out


def panel_noise_floor(targets=PANEL_TARGETS, chembl=None, cut=1.0, max_group_size=12,
                      n_boot=2000, seed=7, **group_kwargs):
    """Pool several targets into one noise-floor estimate, clustering on molecule-within-target.

    ``targets`` is an iterable of target ChEMBL ids (a dict's keys work, and the values are kept as
    labels). Returns ``{"per_target": {...}, "pooled": {...}, "info": {...}}``; ``pooled`` holds the
    ``noise_floor`` and ``false_cliff_rate`` over every target's pairs at once.

    Two targets are not a panel (``docs/LESSONS.md``: "two proteins chosen by hand are a hypothesis, not
    a result"), and one famous target is not a noise floor -- a target whose literature is dominated by
    one consortium will look tighter than one spread over forty laboratories. Pooling across targets
    keeps the ``cluster`` key as ``(molecule, target, standard_type)``, so a compound measured against
    two targets contributes two independent clusters, which is correct: they are different experiments.
    ``per_target`` keeps each target's own rate so a caller can see the spread between them rather than
    only the pooled number.

    ``info["truncated_targets"]`` lists any target whose pull was capped and ``info["truncated"]`` is the
    flag; both are also carried into the pooled result, so the pooled rate itself says it came from a
    capped pull. ``info["unresolved_identifiers"]`` maps any target id that did not resolve to its
    ``empty_reason`` -- a target that contributed nothing because the lookup missed must not be counted
    as a target with no replicates.

    The **pooled** ``empty_reason`` says why the panel is empty, which is the thing a brief reads:
    the single failure reason when every target failed the same way (``panel_noise_floor({"CHEMBL1166":
    ...})`` -> ``not_a_target``), ``unresolved_identifiers_in_panel`` when the failures are mixed,
    ``no_targets_requested`` for ``panel_noise_floor({})``, and ``target_has_no_replicate_groups``
    only when every identifier resolved to a real target. It used to be the last of those
    unconditionally, so a panel of pure lookup failures published the "not estimable here" wording.
    """
    c = chembl or ChEMBL()
    labels = dict(targets) if isinstance(targets, dict) else {t: None for t in targets}
    per, all_pairs, trunc, bad_ids = {}, [], [], {}
    for tid in labels:
        gr = replicate_groups(tid, chembl=c, **group_kwargs)
        pr = replicate_pairs(gr, max_group_size=max_group_size)
        if gr["info"]["truncated"]:
            trunc.append(tid)
        if gr["info"].get("identifier_warning"):
            bad_ids[tid] = gr["info"]["empty_reason"]
        fcr = false_cliff_rate(pr, cut=cut, n_boot=n_boot, seed=seed)
        per[tid] = {"label": labels[tid], "groups_info": gr["info"], "pairs_info": pr["info"],
                    "false_cliff_rate": fcr,
                    "n_cross_document_pairs": pr["info"]["strata_counts"]["cross_document"]}
        all_pairs += pr["pairs"]
    # The pooled empty_reason must say WHY the panel is empty. It used to be hard-coded to
    # "target_has_no_replicate_groups" regardless of bad_ids, so a panel of nothing but unresolvable
    # identifiers published "the false-cliff rate is not estimable here" -- the wording the
    # single-target path reserves for a verified target.
    panel_detail = ", ".join(f"{t} ({r})" for t, r in bad_ids.items())
    if all_pairs:
        pooled_reason = None
    elif not labels:
        pooled_reason = "no_targets_requested"
    elif bad_ids:
        distinct = set(bad_ids.values())
        # One failure mode shared by every target keeps its own precise reason; anything mixed, or a
        # panel only partly unresolved, gets the panel-level one.
        pooled_reason = (distinct.pop() if len(distinct) == 1 and len(bad_ids) == len(labels)
                         else "unresolved_identifiers_in_panel")
    else:
        # The per-target PAIRS reasons, not only the identifier failures. `bad_ids` is built from
        # `identifier_warning`, so a panel whose every target was refused methodologically -- a
        # group-size cap, a filter, a tie exclusion -- fell through to the biological wording:
        # `panel_noise_floor({"CHEMBL204": "thrombin"}, max_group_size=1)` reported
        # `target_has_no_replicate_groups` and "not estimable here" while every per-target result said
        # `all_groups_refused_as_oversized` with 307 groups refused. This is the identifier case one
        # branch further out, and the same rule applies: the panel reports what actually happened.
        method = {t: (p["pairs_info"] or {}).get("empty_reason") for t, p in per.items()
                  if (p["pairs_info"] or {}).get("empty_reason") in METHOD_EMPTY_REASONS}
        if method and len(method) == len(labels):
            distinct_m = set(method.values())
            pooled_reason = (distinct_m.pop() if len(distinct_m) == 1
                             else "filters_removed_every_row")
            pooled_method_detail = ", ".join(f"{t} ({r})" for t, r in method.items())
        else:
            pooled_reason = "target_has_no_replicate_groups"
            pooled_method_detail = None
    pooled_info = {"n_pairs": len(all_pairs),
                   "n_molecules": len({p["cluster"] for p in all_pairs}),
                   "strata_counts": {s: sum(1 for p in all_pairs if p["stratum"] == s)
                                     for s in STRATA},
                   "cluster_field": "cluster", "truncated": bool(trunc),
                   "n_targets": len(labels), "n_targets_unresolved": len(bad_ids),
                   "empty_reason": pooled_reason}
    if pooled_reason in METHOD_EMPTY_REASONS:
        pooled_info["filter_note"] = (
            f"every one of the {len(labels)} panel targets was emptied by this module's own options "
            f"({locals().get('pooled_method_detail') or pooled_reason}); that is a property of the "
            f"filters, the group-size cap or the tie exclusion, not of the panel. Relax them or report "
            f"them, and do not read this as an absence of replication")
        pooled_info["identifier_warning"] = pooled_info["filter_note"]
    if trunc:
        pooled_info["truncation_warning"] = (
            f"{len(trunc)} of {len(labels)} targets hit max_records and were pulled truncated "
            f"({', '.join(trunc)}); the pooled rates below describe a capped subset of the panel")
    if bad_ids:
        pooled_info["identifier_warning"] = _identifier_warning(
            "unresolved_identifiers_in_panel",
            {"panel_detail": f"{len(bad_ids)} of {len(labels)} panel targets ({panel_detail})"})
    elif not labels:
        pooled_info["empty_note"] = (
            "panel_noise_floor was given 0 targets, so the pooled result describes the call and not "
            "any target")
    pooled_pr = {"pairs": all_pairs, "info": pooled_info}
    pooled = {"noise_floor": noise_floor(pooled_pr, n_boot=n_boot, seed=seed),
              "false_cliff_rate": false_cliff_rate(pooled_pr, cut=cut, n_boot=n_boot, seed=seed),
              "cut_curve": cliff_cut_curve(pooled_pr, n_boot=n_boot, seed=seed)}
    info = {"n_targets": len(labels), "targets": list(labels), "cut": float(cut),
            "truncated_targets": trunc, "truncated": bool(trunc),
            "unresolved_identifiers": bad_ids, "seed": seed, "n_boot": n_boot,
            "max_group_size": max_group_size,
            "clustered_on": "(molecule, target_chembl_id, standard_type)",
            "per_target_spread": sorted(
                (per[t]["false_cliff_rate"].get("estimate") for t in per),
                key=lambda v: (v != v, v)),
            "provenance": c.provenance()}
    return {"per_target": per, "pooled": pooled, "info": info}
