#!/usr/bin/env python
"""Tests for lib/biotech/replicates.py -- the inter-assay potency noise floor.

Run: .venv/bin/python tests/test_replicates.py   (pytest-compatible too).

Two kinds of test here, deliberately mixed:

* **Live ChEMBL, real identifiers.** Thrombin (CHEMBL204) and three named anticoagulants whose
  replicate measurements I checked by hand: argatroban, dabigatran and melagatran. Every call is
  disk-cached by `bio.http.Cached`, so a re-run is offline and free. The traps this module exists for
  only appear on real database content -- ChEMBL re-depositing one measurement under two document ids,
  salts splitting a compound in two, a filter the endpoint silently drops.
* **A stub ChEMBL** (`FakeChEMBL`) for the rows ChEMBL does not currently serve for these targets:
  a censored `standard_relation='>'` row that still carries a pchembl_value, a mutant-variant row,
  a non-nM row. Those paths must be tested, and waiting for ChEMBL to produce one is not a test.

Row counts in ChEMBL grow with each release, so count assertions are lower bounds with the measured
2026-10-17 (release 36) value in the comment. The trap assertions are on *directions and ratios*, which
is what actually protects a future brief.
"""
import math
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

import numpy as np

from bio.chembl import ChEMBL
from biotech import replicates as R
from biotech.replicates import STRATA, ReplicateError

# ---- ground truth, verified by hand against the live API on 2026-10-17 (ChEMBL 36) ---------------
THROMBIN = "CHEMBL204"                 # Prothrombin; 6516 pchembl-bearing activity rows
THROMBIN_ROWS = 6516
ARGATROBAN = "CHEMBL1166"              # thrombin IC50: n=12, 12 assays, 10 documents, pchembl 5.80-8.41
DABIGATRAN = "CHEMBL48361"             # thrombin IC50: n=10,  9 assays,  9 documents, pchembl 7.40-8.91
MELAGATRAN = "CHEMBL266349"            # thrombin IC50: n=7,   7 assays,  5 documents, pchembl 5.33-8.40
ARGATROBAN_RANGE = 2.61
DABIGATRAN_RANGE = 1.51
# A stub target id for the FakeChEMBL rows. It must be a well-formed CHEMBL<digits>, because the module
# shape-checks the identifier BEFORE pulling: the old stub "T" is now (correctly) malformed_identifier,
# and a double whose target id is not an identifier tests the refusal path, not the filtering path.
STUB = "CHEMBL1"

_checks = []


def check(name):
    def deco(fn):
        _checks.append((name, fn))
        return fn
    return deco


_C = ChEMBL()
_GROUPS = R.replicate_groups(THROMBIN, chembl=_C)
_PAIRS = R.replicate_pairs(_GROUPS)


# ------------------------------------------------------------------ the pull and its bookkeeping
@check("replicate_groups(CHEMBL204) pulls the real target and reports every drop count")
def test_groups_info():
    i = _GROUPS["info"]
    assert i["target_chembl_id"] == THROMBIN
    assert i["n_rows_pulled"] >= THROMBIN_ROWS, i["n_rows_pulled"]      # 6516 on 2026-10-17
    assert i["truncated"] is False, "a capped pull must not be reported as a complete one"
    assert i["n_groups"] >= 250, i["n_groups"]                          # 307
    assert i["n_measurements_in_groups"] >= 2 * i["n_groups"], i        # a group always has n >= 2
    assert i["n_groups_cross_document"] >= 100, i["n_groups_cross_document"]   # 149
    # every drop count is present and non-negative, so none of the filtering is invisible
    for k in ("n_dropped_censored", "n_dropped_potential_duplicate", "n_dropped_variant_assay",
              "n_dropped_units", "n_dropped_other_standard_type", "n_dropped_unparseable",
              "n_salt_rows_collapsed_to_parent"):
        assert isinstance(i[k], int) and i[k] >= 0, (k, i.get(k))
    assert i["units_histogram"] == {"nM": i["n_rows_kept"]}, i["units_histogram"]
    assert set(i["standard_type_histogram"]) >= {"Ki", "IC50"}, i["standard_type_histogram"]
    assert i["standard_type_histogram"]["Ki"] >= 4000, i["standard_type_histogram"]       # 4003
    assert i["standard_type_histogram"]["IC50"] >= 2400, i["standard_type_histogram"]     # 2432
    assert "records, not of experiments" in i["note"]


@check("every group has n>=2, a real sd, and n_assays/n_documents that bound n")
def test_group_shape():
    for g in _GROUPS["groups"]:
        assert g["n"] >= 2, g
        assert len(g["measurements"]) == g["n"], g["group_key"]
        assert 1 <= g["n_assays"] <= g["n"], g
        assert 1 <= g["n_documents"] <= g["n_assays"], g   # documents never exceed assays (see below)
        assert g["pchembl_min"] <= g["pchembl_max"]
        assert abs(g["range"] - (g["pchembl_max"] - g["pchembl_min"])) < 1e-9
        assert g["sd"] is not None and g["sd"] >= 0, g
        assert g["group_key"] == (g["molecule"], g["target_chembl_id"], g["standard_type"])


@check("'different document implies different assay' is MEASURED per target, not assumed")
def test_assay_document_invariant():
    # The stratum logic treats cross_document as a subset of cross_assay. That holds because no ChEMBL
    # assay record spans two documents -- 0 of 606 retained thrombin assays. Measured, not assumed, so
    # a release that breaks it breaks this test instead of silently mislabelling a stratum.
    assert _GROUPS["info"]["n_assays_spanning_documents"] == 0, _GROUPS["info"]
    for p in _PAIRS["pairs"]:
        if p["document_a"] != p["document_b"]:
            assert p["assay_a"] != p["assay_b"], p
            assert p["stratum"] == "cross_document", p


# ------------------------------------------------------------------ TRAP 1: re-deposited duplicates
@check("TRAP: ChEMBL re-deposits one measurement under two documents; the flag filter halves the floor")
def test_potential_duplicate_trap():
    # The single most important assertion in this file. Without the potential_duplicate filter, half of
    # all cross-document "replicate" pairs are the SAME measurement entered twice, the median
    # |delta pchembl| collapses to 0.01 log units, and the false-cliff rate comes out ~2.3x too small --
    # in the direction that makes every cliff claim look safer than it is.
    kept = R.replicate_pairs(R.replicate_groups(THROMBIN, chembl=_C, drop_potential_duplicates=False),
                             max_group_size=20)
    dropped = R.replicate_pairs(R.replicate_groups(THROMBIN, chembl=_C, drop_potential_duplicates=True),
                                max_group_size=20)

    def xdoc(pr):
        return [p for p in pr["pairs"] if p["stratum"] == "cross_document"]

    a, b = xdoc(kept), xdoc(dropped)
    tie_a = sum(p["exact_value_tie"] for p in a) / len(a)
    tie_b = sum(p["exact_value_tie"] for p in b) / len(b)
    med_a = float(np.median([p["abs_delta"] for p in a]))
    med_b = float(np.median([p["abs_delta"] for p in b]))
    fcr_a = float(np.mean([p["abs_delta"] >= 1.0 for p in a]))
    fcr_b = float(np.mean([p["abs_delta"] >= 1.0 for p in b]))
    # measured 2026-10-17: ties 46.3% -> 8.6%; median 0.0100 -> 0.3600; FCR@1 8.96% -> 20.61%
    assert tie_a > 0.35, tie_a
    assert tie_b < 0.20, tie_b
    assert med_a < 0.10, med_a
    assert med_b > 0.25, med_b
    assert med_b > 5 * med_a, (med_a, med_b)
    assert fcr_b > 1.8 * fcr_a, (fcr_a, fcr_b)
    assert len(a) > 2 * len(b), (len(a), len(b))      # 1150 vs 359: most of the surplus is duplicates
    assert dropped["info"]["n_pairs"] < kept["info"]["n_pairs"]
    assert R.replicate_groups(THROMBIN, chembl=_C)["info"]["drop_potential_duplicates"] is True, \
        "the duplicate filter must be ON by default"


# ------------------------------------------------------------------ TRAP 2: the silent filter drop
@check("TRAP: the activity endpoint silently ignores a misspelled filter and returns the unfiltered set")
def test_endpoint_drops_unknown_filter():
    # The house trap, confirmed on this endpoint. `potental_duplicate` (typo) returns thrombin's full
    # 6516 pchembl rows; the correctly spelled filter returns 6122. So a count tells you nothing about
    # whether your filter applied, and `standard_relation='='` is even worse: it returns the SAME count
    # as no filter at all, because every pchembl row is '=' anyway. This module therefore filters on the
    # returned rows, client-side, and never trusts a server-side count.
    base = _C.activity_count(target_chembl_id=THROMBIN)
    typo = _C.activity_count(target_chembl_id=THROMBIN, potental_duplicate=0)
    real = _C.activity_count(target_chembl_id=THROMBIN, potential_duplicate=0)
    assert typo == base, (typo, base)              # 6516 == 6516: the typo was dropped, HTTP 200
    assert real < base, (real, base)               # 6122 < 6516: the real filter bites
    rel_typo = _C.activity_count(target_chembl_id=THROMBIN, standard_relaton="=")
    rel_real = _C.activity_count(target_chembl_id=THROMBIN, standard_relation="=")
    assert rel_typo == base and rel_real == base, (rel_typo, rel_real, base)
    # ...and that equality is why the module asserts the relation on every row instead:
    assert all(m["pchembl"] == m["pchembl"] for g in _GROUPS["groups"] for m in g["measurements"])


# ------------------------------------------------------------------ TRAP 3: censored values
@check("TRAP: censored '>'/'<' rows exist in bulk but carry no pchembl_value, and are counted anyway")
def test_censoring():
    n_all = _C.activity_count(target_chembl_id=THROMBIN, require_pchembl=False)
    n_gt = _C.activity_count(target_chembl_id=THROMBIN, require_pchembl=False, standard_relation=">")
    n_gt_p = _C.activity_count(target_chembl_id=THROMBIN, standard_relation=">")
    assert n_all > n_gt > 1000, (n_all, n_gt)       # 14159 total, 3091 '>' -- censoring is ~24%, not rare
    assert n_gt_p == 0, n_gt_p                      # ...and none of them has a pchembl_value
    assert _GROUPS["info"]["n_dropped_censored"] == 0, _GROUPS["info"]["n_dropped_censored"]
    assert "censoring_warning" not in _GROUPS["info"]
    # and if ChEMBL ever starts giving a pchembl to a censored row, the module drops it AND says so:
    fake = FakeChEMBL([
        _row(1, "M1", 7.0, "A1", "D1"), _row(2, "M1", 8.0, "A2", "D2"),
        dict(_row(3, "M1", 9.0, "A3", "D3"), standard_relation=">"),
    ])
    gr = R.replicate_groups(STUB, chembl=fake)
    assert gr["info"]["n_dropped_censored"] == 1, gr["info"]
    assert "censoring_warning" in gr["info"], gr["info"]
    assert gr["groups"][0]["n"] == 2, gr["groups"][0]
    assert all(m["pchembl"] < 9.0 for m in gr["groups"][0]["measurements"])


# ------------------------------------------------------------------ TRAP 4: salts
@check("TRAP: grouping on molecule_chembl_id instead of the parent loses a third of replicate groups")
def test_salt_parent_trap():
    parent = R.replicate_groups(THROMBIN, chembl=_C, group_on="parent_molecule_chembl_id")["info"]
    child = R.replicate_groups(THROMBIN, chembl=_C, group_on="molecule_chembl_id")["info"]
    assert parent["n_salt_rows_collapsed_to_parent"] > 500, parent   # 666 salt rows on thrombin
    assert child["n_salt_rows_collapsed_to_parent"] == 0, child
    # measured: 307 vs 256 groups, 721 vs 604 measurements, 149 vs 98 cross-document groups
    assert parent["n_groups"] > child["n_groups"], (parent["n_groups"], child["n_groups"])
    assert parent["n_measurements_in_groups"] > child["n_measurements_in_groups"]
    assert parent["n_groups_cross_document"] >= 1.3 * child["n_groups_cross_document"], \
        (parent["n_groups_cross_document"], child["n_groups_cross_document"])
    assert parent["group_on"] == "parent_molecule_chembl_id", "the parent must be the default"


# ------------------------------------------------------------------ TRAP 5: standard_type
@check("TRAP: Ki and IC50 are never paired, and the strata partition the pairs exactly")
def test_type_stratification_and_strata_partition():
    for g in _GROUPS["groups"]:
        assert g["standard_type"] in R.POTENCY_TYPES, g["standard_type"]
    types = {g["standard_type"] for g in _GROUPS["groups"]}
    assert {"Ki", "IC50"} <= types, types          # both present, so the risk of pooling is real
    i = _PAIRS["info"]
    assert sum(i["strata_counts"].values()) == i["n_pairs"], i["strata_counts"]
    assert set(i["strata_counts"]) == set(STRATA)
    assert all(v > 0 for v in i["strata_counts"].values()), i["strata_counts"]
    for p in _PAIRS["pairs"]:
        assert p["stratum"] in STRATA
        assert abs(abs(p["delta"]) - p["abs_delta"]) < 1e-12
        if p["stratum"] == "within_assay":
            assert p["assay_a"] == p["assay_b"] and p["document_a"] == p["document_b"], p
        elif p["stratum"] == "cross_assay_same_document":
            assert p["assay_a"] != p["assay_b"] and p["document_a"] == p["document_b"], p
        else:
            assert p["document_a"] != p["document_b"], p


# ------------------------------------------------------------------ TRAP 6: clusters, not pairs
@check("TRAP: the interval resamples the molecule, and is much wider than the iid Wilson interval")
def test_clustering():
    f = R.false_cliff_rate(_PAIRS, cut=1.0, n_boot=600, seed=7)
    assert f["n_pairs"] > f["n_molecules"], (f["n_pairs"], f["n_molecules"])
    assert f["n_units"] == f["n_molecules"], (f["n_units"], f["n_molecules"])
    assert "resampled by cluster" in f["method"], f["method"]
    lo, hi = f["ci"]
    wlo, whi = f["wilson_ci_for_contrast"]
    assert lo <= f["estimate"] <= hi, f            # the lesson: an estimate outside its own interval
    assert (hi - lo) > 1.5 * (whi - wlo), (f["ci"], f["wilson_ci_for_contrast"])
    assert "too narrow" in f["wilson_note"]
    assert f["seed"] == 7 and "bootstrap" in f["method"]
    # determinism: same seed, same answer
    assert R.false_cliff_rate(_PAIRS, cut=1.0, n_boot=600, seed=7)["ci"] == f["ci"]
    # and the cluster field the docstring names really is usable with stats.bootstrap_ci
    from biotech import stats
    xs = [p["abs_delta"] for p in _PAIRS["pairs"]]
    cl = [p["cluster"] for p in _PAIRS["pairs"]]
    b = stats.bootstrap_ci(xs, lambda v: float(np.median(v)), n_boot=200, seed=7, cluster=cl)
    assert b["n_clusters"] == len({*cl}) and b["n"] == len(xs), b


# ------------------------------------------------------------------ TRAP 7: quadratic growth, capped
@check("TRAP: oversized groups are refused and listed, never silently truncated; max_pairs raises")
def test_caps():
    small = R.replicate_pairs(_GROUPS, max_group_size=3)
    i = small["info"]
    assert i["n_groups_refused"] > 0, i
    assert i["n_pairs_refused"] > 0, i
    refused_keys = {tuple(r["group_key"]) for r in i["refused_groups"]}
    assert all(r["n"] > 3 for r in i["refused_groups"])
    assert all(r["n_pairs_would_be"] == r["n"] * (r["n"] - 1) // 2 for r in i["refused_groups"])
    assert not refused_keys & {tuple(p["cluster"]) for p in small["pairs"]}, \
        "a refused group must contribute no pairs at all"
    assert small["info"]["n_pairs"] < _PAIRS["info"]["n_pairs"]
    try:
        R.replicate_pairs(_GROUPS, max_pairs=10)
    except ReplicateError as e:
        assert "refusing rather than returning a partial set" in str(e), str(e)
    else:
        raise AssertionError("exceeding max_pairs must raise, not return a partial set")


# ------------------------------------------------------------------ an empty stratum is not a zero
@check("an empty stratum reports empty_reason and NaN, never a silent 0 that reads like agreement")
def test_empty_stratum_is_not_a_negative():
    # Two measurements of one compound inside ONE assay: there is no cross-document comparison to make.
    # A bare 0.0 false-cliff rate here would read as "laboratories never disagree", which is the exact
    # failure mode docs/LESSONS.md calls out for Ensembl's empty homology list.
    fake = FakeChEMBL([_row(1, "M1", 7.0, "A1", "D1"), _row(2, "M1", 7.9, "A1", "D1")])
    pr = R.replicate_pairs(R.replicate_groups(STUB, chembl=fake))
    assert pr["info"]["strata_counts"] == {"within_assay": 1, "cross_assay_same_document": 0,
                                           "cross_document": 0}, pr["info"]["strata_counts"]
    nf = R.noise_floor(pr, n_boot=50)
    xd = nf["by_stratum"]["cross_document"]
    assert xd["n_pairs"] == 0 and xd["empty_reason"] == "no_pairs_in_stratum", xd
    assert math.isnan(xd["mean_abs_delta"]) and xd["quantiles"] == {}, xd
    assert "not a statement" in xd["note"]
    f = R.false_cliff_rate(pr, cut=1.0, stratum="cross_document")
    assert f["empty_reason"] == "no_pairs_in_stratum" and math.isnan(f["estimate"]), f
    assert "not the same as it being zero" in f["interpretation"]
    # the within_assay stratum, meanwhile, is real and populated
    assert nf["by_stratum"]["within_assay"]["n_pairs"] == 1


@check("variant-assay rows and non-nM rows are dropped and counted, not quietly mixed in")
def test_variant_and_unit_filters():
    rows = [_row(1, "M1", 7.0, "A1", "D1"), _row(2, "M1", 8.0, "A2", "D2"),
            dict(_row(3, "M1", 9.0, "A3", "D3"), assay_variant_mutation="Y220C",
                 assay_variant_accession="P04637"),
            dict(_row(4, "M1", 6.0, "A4", "D4"), standard_units="ug.mL-1")]
    gr = R.replicate_groups(STUB, chembl=FakeChEMBL(rows))
    assert gr["info"]["n_dropped_variant_assay"] == 1, gr["info"]
    assert gr["info"]["n_dropped_units"] == 1, gr["info"]
    assert gr["groups"][0]["n"] == 2, gr["groups"][0]
    # keeping them is possible, but then it is in the info, not hidden
    gr2 = R.replicate_groups(STUB, chembl=FakeChEMBL(rows), drop_variant_assays=False,
                             require_units=None)
    assert gr2["groups"][0]["n"] == 4, gr2["groups"][0]
    assert gr2["info"]["n_dropped_variant_assay"] == 0 and gr2["info"]["n_dropped_units"] == 0
    assert gr2["info"]["units_histogram"] == {"nM": 3, "ug.mL-1": 1}, gr2["info"]["units_histogram"]


# ------------------------------------------------------------------ hand-verified ground truth
@check("HAND CHECK: argatroban/dabigatran/melagatran thrombin IC50 replicates are real and span >1 log")
def test_hand_verified_groups():
    by = {(g["molecule"], g["standard_type"]): g for g in _GROUPS["groups"]}
    arg = by[(ARGATROBAN, "IC50")]
    dab = by[(DABIGATRAN, "IC50")]
    mel = by[(MELAGATRAN, "IC50")]
    assert arg["n"] >= 12 and arg["n_assays"] >= 12 and arg["n_documents"] >= 10, arg
    assert abs(arg["pchembl_min"] - 5.80) < 1e-9 and abs(arg["pchembl_max"] - 8.41) < 1e-9, arg
    assert abs(arg["range"] - ARGATROBAN_RANGE) < 1e-9, arg["range"]
    assert dab["n"] >= 10 and dab["n_documents"] >= 9, dab
    assert abs(dab["range"] - DABIGATRAN_RANGE) < 1e-9, dab["range"]
    assert mel["n"] >= 7 and mel["n_documents"] >= 5 and mel["range"] > 3.0, mel
    for g in (arg, dab, mel):
        # the grouped rows really are one compound against one target, in different assays/documents
        assert len({m["assay_chembl_id"] for m in g["measurements"]}) == g["n_assays"]
        assert g["target_chembl_id"] == THROMBIN
        assert all(m["standard_units"] == "nM" for m in g["measurements"])
        assert all(m["potential_duplicate"] == 0 for m in g["measurements"])
        assert g["range"] > 1.0, (g["molecule"], g["range"])   # each spans more than a "cliff"
    # printed so a reader can check them against ChEMBL by eye
    for g in (arg, dab, mel):
        print(f"      {g['molecule']:12s} {g['standard_type']:5s} n={g['n']:2d} assays={g['n_assays']:2d} "
              f"docs={g['n_documents']:2d} pchembl {g['pchembl_min']:.2f}-{g['pchembl_max']:.2f} "
              f"(range {g['range']:.2f}, sd {g['sd']:.3f})")


# ------------------------------------------------------------------ the headline
@check("noise_floor reports the three strata separately with clustered quantile intervals")
def test_noise_floor():
    nf = R.noise_floor(_PAIRS, n_boot=600, seed=7)
    assert set(nf["by_stratum"]) == set(STRATA)
    xd = nf["by_stratum"]["cross_document"]
    assert xd["n_pairs"] >= 300, xd["n_pairs"]                 # 359
    assert xd["n_molecules"] >= 100, xd["n_molecules"]          # 149
    assert 0.2 < xd["median_abs_delta"] < 0.8, xd["median_abs_delta"]   # 0.36 log units
    assert xd["unit"] == "log10 potency units (pchembl)"
    for q in ("0.5", "0.75", "0.9", "0.95"):
        b = xd["quantiles"][q]
        assert b["ci"][0] <= b["estimate"] <= b["ci"][1], (q, b)
        assert b["n_units"] == xd["n_molecules"], (q, b["n_units"])
    ests = [xd["quantiles"][q]["estimate"] for q in ("0.5", "0.75", "0.9", "0.95")]
    assert ests == sorted(ests), ests                          # quantiles must be monotone
    assert nf["info"]["clustered_on"] == "(molecule, target_chembl_id, standard_type)"
    assert nf["info"]["seed"] == 7
    # the strata are genuinely different objects, so pooling them would be wrong
    assert nf["by_stratum"]["within_assay"]["n_pairs"] != xd["n_pairs"]


@check("THE HEADLINE: a 1-log cliff cut on thrombin is cleared by ~1 in 5 pairs of the SAME compound")
def test_false_cliff_rate_headline():
    f = R.false_cliff_rate(_PAIRS, cut=1.0, stratum="cross_document", n_boot=1000, seed=7)
    assert f["cut"] == 1.0 and f["stratum"] == "cross_document"
    assert f["k"] >= 50 and f["n_pairs"] >= 300, (f["k"], f["n_pairs"])   # 74 of 359
    assert 0.10 < f["estimate"] < 0.35, f["estimate"]                     # 0.206 on 2026-10-17
    assert f["ci"][0] > 0.0, f["ci"]      # the floor is not zero, with a clustered interval excluding 0
    assert "same-compound" in f["interpretation"] and "1.0 log units" in f["interpretation"]
    print(f"      thrombin cross-document false-cliff rate at 1 log: {f['estimate']:.4f} "
          f"95% CI [{f['ci'][0]:.4f}, {f['ci'][1]:.4f}] (k={f['k']}/{f['n_pairs']} pairs, "
          f"{f['n_molecules']} molecule/type clusters)")


@check("cliff_cut_curve is monotone non-increasing and a 2-log cut still has a non-zero floor")
def test_cut_curve():
    c = R.cliff_cut_curve(_PAIRS, cuts=(0.5, 1.0, 1.5, 2.0), n_boot=400, seed=7)
    est = [row["estimate"] for row in c["curve"]]
    assert est == sorted(est, reverse=True), est
    assert est[0] > est[-1], est
    assert c["curve"][0]["cut"] == 0.5 and c["curve"][-1]["cut"] == 2.0
    assert c["curve"][-1]["estimate"] > 0.0, "even a 2-log cut is cleared by some replicate pairs"
    for row in c["curve"]:
        assert row["ci"][0] <= row["estimate"] <= row["ci"][1], row
    print("      cut curve: " + "  ".join(f"{r['cut']}->{r['estimate']:.3f}" for r in c["curve"]))


@check("the stored PANEL_MEASURED headline is self-consistent and names its caveats")
def test_panel_constants():
    p = R.PANEL_MEASURED
    assert p["n_targets"] == len(R.PANEL_TARGETS) == 6, R.PANEL_TARGETS
    assert all(t.startswith("CHEMBL") for t in R.PANEL_TARGETS)
    assert p["drop_potential_duplicates"] is True and p["group_on"] == "parent_molecule_chembl_id"
    xd = p["cross_document"]
    lo, hi = xd["false_cliff_rate_at_1_log_ci"]
    assert lo < xd["false_cliff_rate_at_1_log"] < hi, xd
    assert xd["median_abs_delta"] < xd["p75_abs_delta"] < xd["p90_abs_delta"] < xd["p95_abs_delta"], xd
    for q in ("median", "p75", "p90", "p95"):
        clo, chi = xd[f"{q}_ci"]
        assert clo <= xd[f"{q}_abs_delta"] <= chi, (q, xd)
    assert xd["n_pairs"] > xd["n_molecules"], xd
    assert abs(xd["false_cliff_rate_at_1_log"] - xd["false_cliff_rate_k"] / xd["n_pairs"]) < 5e-4, xd
    # the strata are ordered: one assay tighter than one paper tighter than two papers
    assert (p["within_assay"]["median_abs_delta"] < p["cross_assay_same_document"]["median_abs_delta"]
            < xd["median_abs_delta"]), p
    assert (p["within_assay"]["false_cliff_rate_at_1_log"]
            < xd["false_cliff_rate_at_1_log"]), p
    # the cut curve falls, and the no-duplicate-filter contrast is the trap, not the answer
    cuts = [p["cut_curve"][k] for k in ("0.5", "1.0", "1.5", "2.0")]
    assert cuts == sorted(cuts, reverse=True), cuts
    nod = p["cross_document_without_duplicate_filter"]
    assert nod["false_cliff_rate_at_1_log"] < 0.5 * xd["false_cliff_rate_at_1_log"], nod
    assert nod["n_pairs"] > 3 * xd["n_pairs"] and nod["exact_tie_fraction"] > 0.5, nod
    assert "must not be" in p["note"] and "subtracted" in p["note"]
    assert len(p["per_target_rate_at_1_log"]) == 6
    assert p["per_target_rate_at_1_log"] == sorted(p["per_target_rate_at_1_log"])
    assert min(p["per_target_rate_at_1_log"]) < xd["false_cliff_rate_at_1_log"] \
        < max(p["per_target_rate_at_1_log"]), "the pooled rate must sit inside the per-target spread"


@check("the PANEL_MEASURED cross-laboratory floor re-derives from the live panel, within tolerance")
def test_panel_rederives():
    # Runs the full 6-target panel off the disk cache. This is the test that turns PANEL_MEASURED from
    # documentation into a measurement: a ChEMBL release that moves the floor fails here instead of
    # leaving a stale number for a brief to cite.
    pairs = []
    rows = groups = 0
    for tid in R.PANEL_TARGETS:
        gr = R.replicate_groups(tid, chembl=_C)
        assert gr["info"]["truncated"] is False, tid
        rows += gr["info"]["n_rows_pulled"]
        groups += gr["info"]["n_groups"]
        pairs += R.replicate_pairs(gr, max_group_size=R.PANEL_MEASURED["max_group_size"])["pairs"]
    pooled = {"pairs": pairs, "info": {}}
    stored = R.PANEL_MEASURED
    assert rows >= stored["n_rows_pulled"], (rows, stored["n_rows_pulled"])      # 69340
    assert groups >= 0.9 * stored["n_groups"], (groups, stored["n_groups"])      # 5875
    nf = R.noise_floor(pooled, quantiles=(0.5, 0.9), n_boot=300, seed=7)
    xd = nf["by_stratum"]["cross_document"]
    sx = stored["cross_document"]
    assert xd["n_pairs"] >= 0.9 * sx["n_pairs"], (xd["n_pairs"], sx["n_pairs"])
    assert abs(xd["median_abs_delta"] - sx["median_abs_delta"]) < 0.10, \
        (xd["median_abs_delta"], sx["median_abs_delta"])
    f = R.false_cliff_rate(pooled, cut=1.0, n_boot=600, seed=7)
    assert abs(f["estimate"] - sx["false_cliff_rate_at_1_log"]) < 0.03, \
        (f["estimate"], sx["false_cliff_rate_at_1_log"])
    assert f["ci"][0] > 0.15 and f["ci"][1] < 0.35, f["ci"]
    print(f"      PANEL cross-laboratory noise floor: median |d pchembl| {xd['median_abs_delta']:.4f} "
          f"log units over {xd['n_pairs']} pairs / {xd['n_molecules']} clusters; false-cliff rate at "
          f"1 log = {f['estimate']:.4f} 95% CI [{f['ci'][0]:.4f}, {f['ci'][1]:.4f}]")


# ------------------------------------------------------------------ an unknown id is not a negative
@check("DEFECT: an unknown, malformed or molecule identifier gets an empty_reason, never a clean zero")
def test_unknown_identifier_is_not_a_negative():
    # The failure this repository cares most about. All three of these used to return
    # {"groups": [], "info": {... "n_rows_pulled": 0 ...}} with no reason, no warning and no exception,
    # which is structurally identical to a real target with no replicates -- and false_cliff_rate then
    # printed "the false-cliff rate is not estimable here" for a typo. Now each says which it is.
    cases = {
        "CHEMBL99999999": "unknown_to_chembl",       # well-formed, resolves to nothing
        "not a chembl id at all": "malformed_identifier",   # refused before any call: see the spy test
        "CHEMBL1166": "not_a_target",                # argatroban: a MOLECULE id in the target slot
    }
    for tid, expected in cases.items():
        gr = R.replicate_groups(tid, chembl=_C)
        i = gr["info"]
        assert gr["groups"] == [], tid
        assert i["empty_reason"] == expected, (tid, i.get("empty_reason"))
        assert expected in R.EMPTY_REASONS and expected in R.IDENTIFIER_EMPTY_REASONS
        assert "IDENTIFIER DID NOT RESOLVE" in i["identifier_warning"], i
        assert "not a measurement" in i["identifier_warning"], i
        # ...and the reason survives every downstream step, because that is where a brief reads it
        pr = R.replicate_pairs(gr)
        assert pr["info"]["empty_reason"] == expected, pr["info"]
        assert "IDENTIFIER DID NOT RESOLVE" in pr["info"]["identifier_warning"]
        f = R.false_cliff_rate(pr, cut=1.0)
        assert f["empty_reason"] == expected, f
        assert math.isnan(f["estimate"])
        assert "lookup failure" in f["interpretation"], f["interpretation"]
        assert "not estimable here" not in f["interpretation"], \
            "a typo'd identifier must not be described as a target whose rate is not estimable"
        assert "IDENTIFIER DID NOT RESOLVE" in f["identifier_warning"]
        nf = R.noise_floor(pr, n_boot=20)
        assert nf["by_stratum"]["cross_document"]["empty_reason"] == expected, nf["by_stratum"]
    # a real target id in the wrong case is the same failure: measured 2026-10-17, the activity filter
    # is case-sensitive -- target_chembl_id='CHEMBL204' returns 6516 rows and 'chembl204' returns 0.
    assert _C.activity_count(target_chembl_id=THROMBIN.lower()) == 0, "the filter is case-sensitive"
    low = R.replicate_groups(THROMBIN.lower(), chembl=_C)["info"]
    assert low["empty_reason"] == "malformed_identifier", low.get("empty_reason")
    assert "case-sensitive" in low["identifier_warning"], low["identifier_warning"]
    # argatroban resolved as a molecule, and the warning names it, so the typo is obvious
    arg = R.replicate_groups(ARGATROBAN, chembl=_C)["info"]
    assert arg["identifier_check"]["resolved_as"] == "molecule", arg["identifier_check"]
    assert "ARGATROBAN" in arg["identifier_warning"], arg["identifier_warning"]


@check("DEFECT: a REAL target with no repeated measurements is distinguished from a failed lookup")
def test_real_target_without_replicates():
    # CHEMBL3217 (V-type proton ATPase subunit B): a genuine single-protein target with 5 pchembl rows
    # and no compound measured twice. Measured 2026-10-17. This is the case that must NOT look like a
    # lookup failure -- and the only one of the four for which "not estimable" is the right wording.
    gr = R.replicate_groups("CHEMBL3217", chembl=_C)
    i = gr["info"]
    assert gr["groups"] == [] and i["n_rows_pulled"] == 5, (i["n_rows_pulled"], len(gr["groups"]))
    assert i["empty_reason"] == "target_has_no_replicate_groups", i.get("empty_reason")
    assert "identifier_warning" not in i, i.get("identifier_warning")
    assert i["identifier_check"]["resolved_as"] == "target", i["identifier_check"]
    assert i["identifier_check"]["target_type"] == "SINGLE PROTEIN", i["identifier_check"]
    assert "not an absence of experiments" in i["empty_note"], i["empty_note"]
    # the sentence asserts that the lookup worked, so it must carry what the lookup returned
    assert str(i["identifier_check"]["pref_name"]) in i["empty_note"], i["empty_note"]
    f = R.false_cliff_rate(R.replicate_pairs(gr), cut=1.0)
    assert f["empty_reason"] == "target_has_no_replicate_groups", f
    assert "not the same as it being zero" in f["interpretation"]
    # a target that resolves but has no rows at all is its own reason, and only then does the
    # "resolved as a target" sentence appear
    nothing = R.replicate_groups("CHEMBL9999", chembl=FakeChEMBL([], targets={"CHEMBL9999": "X"}))
    assert nothing["info"]["empty_reason"] == "target_has_no_activity_rows", nothing["info"]
    assert "X" in nothing["info"]["empty_note"], nothing["info"]["empty_note"]
    # DEFECT (residual): a client that cannot resolve identifiers used to get the SAME empty_reason and
    # the sentence "CHEMBL9999 resolved as a target but yielded no replicate group ... That is a real
    # absence of replication in ChEMBL's records" -- a claim the module had no way to check, because
    # this double has no .target/.molecule at all.
    blind = R.replicate_groups("CHEMBL9999", chembl=FakeChEMBL([]))
    bi = blind["info"]
    assert bi["identifier_check"]["identifier_verified"] is False, bi
    assert bi["empty_reason"] == "identifier_unverifiable", bi.get("empty_reason")
    assert bi["empty_reason"] in R.NON_MEASUREMENT_EMPTY_REASONS
    assert "empty_note" not in bi, bi.get("empty_note")
    assert "IDENTIFIER NOT VERIFIED" in bi["identifier_warning"], bi
    assert "could not check" in bi["identifier_warning"], bi["identifier_warning"]
    bf = R.false_cliff_rate(R.replicate_pairs(blind), cut=1.0)
    assert bf["empty_reason"] == "identifier_unverifiable", bf
    assert "not estimable here" not in bf["interpretation"], bf["interpretation"]
    assert "could not be verified" in bf["interpretation"], bf["interpretation"]
    assert "IDENTIFIER NOT VERIFIED" in bf["identifier_warning"], bf
    # a found target costs no identifier request at all
    assert _GROUPS["info"]["empty_reason"] is None and "identifier_check" not in _GROUPS["info"]


# ------------------------------------------------------------------ zero-width interval
@check("DEFECT: a one-cluster stratum flags its zero-width interval instead of handing it over")
def test_degenerate_interval_is_flagged():
    # One molecule, two documents, 4 log units apart: k=1, n=1, one cluster. The clustered bootstrap
    # resamples that single cluster every time, so the 95% interval collapses to (1.0, 1.0). This
    # repository's verifier fails a brief that publishes a zero-width 95% interval as a CRITICAL
    # fake-precision failure, so the library must not hand one back silently.
    fake = FakeChEMBL([_row(1, "M1", 4.0, "A1", "D1"), _row(2, "M1", 8.0, "A2", "D2")])
    pr = R.replicate_pairs(R.replicate_groups(THROMBIN, chembl=fake))
    f = R.false_cliff_rate(pr, cut=1.0, n_boot=200, seed=7)
    assert f["estimate"] == 1.0 and f["ci"] == (1.0, 1.0) and f["n_units"] == 1, f
    assert f["degenerate_interval"] is True, f
    w = f["degenerate_interval_warning"]
    assert "ZERO-WIDTH 95% INTERVAL" in w and "DO NOT PUBLISH" in w and "fake precision" in w, w
    assert "1 resampling cluster(s)" in w, w
    # the honest fallback is the iid Wilson interval on the same k/n, which does span
    wlo, whi = f["wilson_ci_for_contrast"]
    assert whi - wlo > 0.5, f["wilson_ci_for_contrast"]      # (0.2065, 1.0)
    # the same guard fires on a zero-width quantile interval
    xd = R.noise_floor(pr, n_boot=200, seed=7)["by_stratum"]["cross_document"]
    assert xd["degenerate_interval"] is True, xd
    assert all(q["ci"][1] - q["ci"][0] == 0 for q in xd["quantiles"].values()), xd["quantiles"]
    # and a real stratum with many clusters is NOT flagged
    assert "degenerate_interval" not in R.false_cliff_rate(_PAIRS, cut=1.0, n_boot=200, seed=7)


# ------------------------------------------------------------------ truncation, all the way down
@check("DEFECT: a truncated pull stays visible in pairs, noise_floor, false_cliff_rate and the curve")
def test_truncation_propagates():
    # `truncated` used to stop at replicate_groups: replicate_pairs built a fresh info dict, so a capped
    # pull produced a false-cliff rate with nothing anywhere saying the pull was capped -- against this
    # module's own docstring ("a capped pull is a different claim").
    rows = [_row(1, "M1", 7.0, "A1", "D1"), _row(2, "M1", 8.2, "A2", "D2"),
            _row(3, "M2", 6.0, "A1", "D1"), _row(4, "M2", 6.1, "A2", "D2")]
    gr = R.replicate_groups(THROMBIN, chembl=FakeChEMBL(rows, truncated=True))
    assert gr["info"]["truncated"] is True
    pr = R.replicate_pairs(gr)
    assert pr["info"]["truncated"] is True, pr["info"]
    assert "truncated" in pr["info"]["truncation_warning"], pr["info"]["truncation_warning"]
    assert pr["info"]["n_rows_pulled"] == 4 and pr["info"]["target_chembl_id"] == THROMBIN, pr["info"]
    f = R.false_cliff_rate(pr, cut=1.0, n_boot=100, seed=7)
    assert f["truncated"] is True and "capped" in f["truncation_warning"], f
    nf = R.noise_floor(pr, n_boot=100, seed=7)
    assert nf["info"]["truncated"] is True
    assert nf["by_stratum"]["cross_document"]["truncated"] is True, nf["by_stratum"]["cross_document"]
    cc = R.cliff_cut_curve(pr, cuts=(0.5, 1.0), n_boot=100, seed=7)
    assert cc["truncated"] is True and "capped" in cc["truncation_warning"], cc
    # a complete pull carries no such flag anywhere
    assert _PAIRS["info"]["truncated"] is False
    assert "truncation_warning" not in _PAIRS["info"]
    assert "truncated" not in R.false_cliff_rate(_PAIRS, cut=1.0, n_boot=100, seed=7)


# ------------------------------------------------------------------ the cut curve's own invariant
@check("DEFECT: unsorted cuts are sorted, not reported as a data-integrity violation")
def test_cut_curve_accepts_unsorted_cuts():
    # cliff_cut_curve(cuts=(2.0, 0.5)) used to raise ReplicateError "false-cliff rate must not rise with
    # the cut", blaming the data for the caller's argument order.
    c = R.cliff_cut_curve(_PAIRS, cuts=(2.0, 0.5), n_boot=200, seed=7)
    assert [row["cut"] for row in c["curve"]] == [0.5, 2.0], c["curve"]
    est = [row["estimate"] for row in c["curve"]]
    assert est == sorted(est, reverse=True), est
    # identical to the same cuts given in order, because order is not information
    ordered = R.cliff_cut_curve(_PAIRS, cuts=(0.5, 2.0), n_boot=200, seed=7)
    assert [r["estimate"] for r in ordered["curve"]] == est, (ordered["curve"], c["curve"])
    assert [r["ci"] for r in ordered["curve"]] == [r["ci"] for r in c["curve"]]
    assert c["n_degenerate_intervals"] == 0 and c["empty_reason"] is None, c
    # the invariant itself is NOT weakened: a rate that really rises with the cut still raises, and the
    # message now says the cuts were compared in ascending order rather than blaming the data outright
    real = R.false_cliff_rate
    R.false_cliff_rate = lambda pr, cut=1.0, **kw: {"estimate": float(cut), "ci": (0.0, 1.0), "k": 1,
                                                    "n_pairs": 1, "n_molecules": 1}
    try:
        R.cliff_cut_curve(_PAIRS, cuts=(1.0, 0.5), n_boot=10)
    except ReplicateError as e:
        assert "must not rise with the cut" in str(e) and "ascending order" in str(e), str(e)
    else:
        raise AssertionError("a false-cliff rate that rises with the cut must still raise")
    finally:
        R.false_cliff_rate = real


# ------------------------------------------------------------------ misuse gets a message, not KeyError
@check("DEFECT: passing the wrong result object raises a named ValueError, not a bare KeyError")
def test_misuse_messages():
    try:
        R.replicate_pairs(_PAIRS)                     # pairs where groups belong
    except ValueError as e:
        assert "expects the result of replicate_groups" in str(e), str(e)
        assert "already pairs" in str(e), str(e)
    else:
        raise AssertionError("replicate_pairs(pairs_result) must raise ValueError, not KeyError")
    for fn in (lambda x: R.noise_floor(x, n_boot=10), R.false_cliff_rate,
               lambda x: R.cliff_cut_curve(x, cuts=(1.0,), n_boot=10)):
        try:
            fn(_GROUPS)                               # groups where pairs belong
        except ValueError as e:
            assert "expected the result of replicate_pairs" in str(e), str(e)
            assert "replicate_pairs first" in str(e), str(e)
        else:
            raise AssertionError("a groups result where pairs belong must raise ValueError")
    # an info-less pairs result is legitimate input (panel_noise_floor builds one), not a KeyError
    nf = R.noise_floor({"pairs": []}, n_boot=10)
    assert nf["by_stratum"]["cross_document"]["empty_reason"] == "no_pairs_in_stratum", nf
    assert R.false_cliff_rate({"pairs": []})["empty_reason"] == "no_pairs_in_stratum"
    assert R.noise_floor(_PAIRS["pairs"], n_boot=10)["by_stratum"]["cross_document"]["n_pairs"] > 0


# ------------------------------------------------------------------ panel_noise_floor itself
@check("panel_noise_floor pools targets, keeps per-target rates, and reports truncation and bad ids")
def test_panel_noise_floor():
    # The function PANEL_MEASURED["command"] names, which had no test at all. Driven first on a stub so
    # the pooling, the cluster key and the flags are checked without six live pulls.
    rows = [_row(1, "M1", 7.0, "A1", "D1"), _row(2, "M1", 8.3, "A2", "D2"),
            _row(3, "M2", 6.0, "A1", "D1"), _row(4, "M2", 6.2, "A2", "D2"),
            _row(5, "M3", 5.0, "A3", "D3"), _row(6, "M3", 5.1, "A3", "D3")]
    res = R.panel_noise_floor({"CHEMBL1": "t1", "CHEMBL2": "t2"}, chembl=FakeChEMBL(rows),
                              n_boot=50, seed=7)
    assert sorted(res["per_target"]) == ["CHEMBL1", "CHEMBL2"], res["per_target"].keys()
    assert res["per_target"]["CHEMBL1"]["label"] == "t1"
    xd = res["pooled"]["noise_floor"]["by_stratum"]["cross_document"]
    # two targets x two cross-document molecules: the same molecule against two targets is two
    # clusters, not one, because they are different experiments
    assert xd["n_pairs"] == 4 and xd["n_molecules"] == 4, xd
    assert res["pooled"]["false_cliff_rate"]["n_molecules"] == 4
    assert res["info"]["truncated"] is False and res["info"]["truncated_targets"] == []
    assert res["info"]["unresolved_identifiers"] == {}
    assert len(res["info"]["per_target_spread"]) == 2
    assert res["pooled"]["cut_curve"]["curve"][0]["cut"] == 0.5
    # a truncated member target, and an identifier that does not resolve, both surface in the pooled
    # result rather than quietly shrinking the panel
    t = R.panel_noise_floor({"CHEMBL1": None}, chembl=FakeChEMBL(rows, truncated=True), n_boot=50)
    assert t["info"]["truncated_targets"] == ["CHEMBL1"] and t["info"]["truncated"] is True
    assert t["pooled"]["false_cliff_rate"]["truncated"] is True, t["pooled"]["false_cliff_rate"]
    bad = R.panel_noise_floor({"CHEMBL1166": "argatroban (a molecule)"}, chembl=_C, n_boot=50)
    assert bad["info"]["unresolved_identifiers"] == {"CHEMBL1166": "not_a_target"}, bad["info"]
    assert "IDENTIFIER DID NOT RESOLVE" in bad["pooled"]["false_cliff_rate"]["identifier_warning"]
    # ...and the pooled verdict itself, not only the warning beside it: see
    # test_panel_empty_reasons_are_not_biological, which this check used to leave untested.
    assert bad["pooled"]["false_cliff_rate"]["empty_reason"] == "not_a_target", \
        bad["pooled"]["false_cliff_rate"]["empty_reason"]
    # and once live, on one real target, it reproduces that target's own rate off the cache
    live = R.panel_noise_floor({THROMBIN: "thrombin"}, chembl=_C, n_boot=200, seed=7)
    pooled = live["pooled"]["false_cliff_rate"]["estimate"]
    assert abs(pooled - live["per_target"][THROMBIN]["false_cliff_rate"]["estimate"]) < 1e-12
    assert 0.10 < pooled < 0.35, pooled                      # 0.2061 on 2026-10-17
    assert live["info"]["provenance"]["base"].endswith("/chembl/api/data"), live["info"]["provenance"]


@check("min_confidence joins assay metadata and drops low-confidence rows; exclude_exact_ties bites")
def test_min_confidence_and_exclude_ties():
    # Both are documented options with no coverage. Measured on thrombin 2026-10-17:
    # min_confidence=9 -> 147 groups, 3819 rows dropped, 0 assays unjoined.
    conf = R.replicate_groups(THROMBIN, chembl=_C, min_confidence=9)["info"]
    assert conf["min_confidence"] == 9
    assert conf["n_dropped_low_confidence"] > 3000, conf["n_dropped_low_confidence"]    # 3819
    assert conf["n_unjoined_assays"] == 0, conf["n_unjoined_assays"]
    assert 0 < conf["n_groups"] < _GROUPS["info"]["n_groups"], (conf["n_groups"],)      # 147 vs 307
    assert conf["n_rows_kept"] < _GROUPS["info"]["n_rows_kept"]
    assert _GROUPS["info"]["min_confidence"] is None, "confidence filtering must be off by default"
    # exclude_exact_ties removes the residual re-deposits potential_duplicate missed, which RAISES the
    # floor: 684 -> 614 pairs and the cross-document rate 0.2061 -> 0.2256 on 2026-10-17.
    tied = R.replicate_pairs(_GROUPS, exclude_exact_ties=True)
    assert tied["info"]["exclude_exact_ties"] is True
    assert tied["info"]["n_exact_value_ties"] == _PAIRS["info"]["n_exact_value_ties"], \
        "the tie count is reported either way"
    assert tied["info"]["n_pairs"] == _PAIRS["info"]["n_pairs"] - tied["info"]["n_exact_value_ties"]
    assert not any(p["exact_value_tie"] for p in tied["pairs"])
    a = R.false_cliff_rate(_PAIRS, cut=1.0, n_boot=300, seed=7)["estimate"]
    b = R.false_cliff_rate(tied, cut=1.0, n_boot=300, seed=7)["estimate"]
    assert b > a, (a, b)      # dropping residual duplicates can only raise the floor


@check("DEFECT: PANEL_MEASURED['command'] regenerates the stored INTERVALS, not just the estimates")
def test_panel_command_regenerates_stored_ci():
    # The stored constant used to pool two runs: quantile intervals from n_boot=600 and false-cliff-rate
    # intervals from n_boot=1000, under a command that said 600. Every point estimate reproduced, so
    # nothing was fabricated -- but a published interval whose documented command does not regenerate it
    # is a defect by this repository's standard, and no test compared a stored CI at all.
    p = R.PANEL_MEASURED
    assert f"n_boot={p['n_boot']}" in p["command"], (p["command"], p["n_boot"])
    assert f"seed={p['seed']}" in p["command"], (p["command"], p["seed"])
    pooled = {"pairs": _panel_pairs(), "info": {}}
    sx = p["cross_document"]
    f = R.false_cliff_rate(pooled, cut=1.0, n_boot=p["n_boot"], seed=p["seed"])
    assert f["n_pairs"] == sx["n_pairs"] and f["k"] == sx["false_cliff_rate_k"], (f["n_pairs"], f["k"])
    for stored, got in zip(sx["false_cliff_rate_at_1_log_ci"], f["ci"]):
        assert abs(stored - got) < 1e-4, (sx["false_cliff_rate_at_1_log_ci"], f["ci"])
    nf = R.noise_floor(pooled, quantiles=(0.5, 0.75, 0.9, 0.95), n_boot=p["n_boot"], seed=p["seed"],
                       strata=("cross_document",))["by_stratum"]["cross_document"]
    for q, key in (("0.5", "median"), ("0.75", "p75"), ("0.9", "p90"), ("0.95", "p95")):
        b = nf["quantiles"][q]
        assert abs(b["estimate"] - sx[f"{key}_abs_delta"]) < 1e-4, (key, b["estimate"])
        for stored, got in zip(sx[f"{key}_ci"], b["ci"]):
            assert abs(stored - got) < 1e-4, (key, sx[f"{key}_ci"], b["ci"])
    print(f"      PANEL_MEASURED regenerated from its own command: false-cliff rate {f['estimate']:.4f} "
          f"95% CI [{f['ci'][0]:.4f}, {f['ci'][1]:.4f}], p95 {nf['quantiles']['0.95']['estimate']:.4f} "
          f"[{nf['quantiles']['0.95']['ci'][0]:.4f}, {nf['quantiles']['0.95']['ci'][1]:.4f}]")


_PANEL_PAIRS = []


def _panel_pairs():
    """The pooled panel pairs, in the order `panel_noise_floor` builds them, memoised for the two tests
    that need them. Order matters: the bootstrap is seeded, so a different order is a different CI."""
    if not _PANEL_PAIRS:
        for tid in R.PANEL_TARGETS:
            gr = R.replicate_groups(tid, chembl=_C)
            _PANEL_PAIRS.extend(
                R.replicate_pairs(gr, max_group_size=R.PANEL_MEASURED["max_group_size"])["pairs"])
    return _PANEL_PAIRS


# ---------------------------------------------- RESIDUAL DEFECTS: the identifier, at the root ------
@check("RESIDUAL: a whitespace-padded or mis-cased REAL target id is a lookup failure, not a negative")
def test_padded_identifier_is_not_a_negative():
    # The highest-severity residual. `_classify_empty` used to resolve target_chembl_id.strip(), so it
    # verified a DIFFERENT string than the activity pull queried: replicate_groups("  CHEMBL204  ")
    # returned 0 rows, 0 groups, empty_reason 'target_has_no_activity_rows', NO identifier_warning, the
    # sentence "That is a real absence of replication in ChEMBL's records" and an identifier_check
    # reading pref_name 'Prothrombin', SINGLE PROTEIN -- for a target with 6516 rows and 307 groups.
    # The expectation below is taken from the live source, not from the module: ChEMBL itself is asked
    # what each spelling returns.
    assert _C.activity_count(target_chembl_id=THROMBIN) >= THROMBIN_ROWS                  # 6516
    for spelling in ("  CHEMBL204  ", "CHEMBL204\n", "CHEMBL204\t", " chembl204 ", "chembl204"):
        assert _C.activity_count(target_chembl_id=spelling) == 0, (spelling, "live row count")
        gr = R.replicate_groups(spelling, chembl=_C)
        i = gr["info"]
        assert gr["groups"] == [], spelling
        assert i["empty_reason"] == "malformed_identifier", (spelling, i.get("empty_reason"))
        assert i["identifier_well_formed"] is False and i["activity_pull_issued"] is False, i
        # the identifier recorded is the one that was QUERIED, not a repaired one
        assert i["identifier_check"]["identifier"] == spelling, i["identifier_check"]
        assert i["identifier_check"]["resolved_as"] is None, i["identifier_check"]
        assert "pref_name" not in i["identifier_check"], i["identifier_check"]
        assert "empty_note" not in i, i.get("empty_note")
        w = i["identifier_warning"]
        assert "IDENTIFIER DID NOT RESOLVE" in w and "'CHEMBL204'" in w, w
        assert "NOT repaired for you" in w, w
        f = R.false_cliff_rate(R.replicate_pairs(gr), cut=1.0)
        assert f["empty_reason"] == "malformed_identifier", f
        assert "not estimable here" not in f["interpretation"], f["interpretation"]
        assert "lookup failure" in f["interpretation"], f["interpretation"]
    # ...while the unpadded spelling of the same id is the real, populated target: the padding is the
    # whole difference between "no replication in ChEMBL" and 307 replicate groups.
    assert _GROUPS["info"]["n_groups"] >= 250, _GROUPS["info"]["n_groups"]
    assert R.replicate_groups("  CHEMBL204  ".strip(), chembl=_C)["info"]["n_groups"] \
        == _GROUPS["info"]["n_groups"]


@check("RESIDUAL: a malformed id issues NO request; resolution order costs nothing on the happy path")
def test_identifier_resolution_costs_exactly_what_it_claims():
    # replicate_groups(None) used to drop the filter (bio.http omits a None parameter), pull up to
    # max_records UNFILTERED activity rows -- measured: one page of 1000 rows, 1000 of them carrying a
    # foreign target_chembl_id, ~40 requests at the default cap -- and only then raise inside the
    # client. The spy counts every call the module makes, so "no request is even issued" is measured
    # rather than asserted in a comment.
    for tid in (None, "", "not a chembl id at all", 204, "  CHEMBL204  ", "chembl204"):
        spy = SpyChEMBL(_C)
        i = R.replicate_groups(tid, chembl=spy)["info"]
        assert i["empty_reason"] == "malformed_identifier", (tid, i.get("empty_reason"))
        assert spy.calls == {}, (tid, spy.calls)      # no activities(), no target(), nothing
        assert i["n_rows_pulled"] == 0 and i["activity_pull_issued"] is False, (tid, i)
    # the happy path resolves nothing: one activities() call and no identifier lookup at all
    spy = SpyChEMBL(_C)
    assert R.replicate_groups(THROMBIN, chembl=spy)["info"]["empty_reason"] is None
    assert spy.calls == {"activities": 1}, spy.calls
    # a real target with no replicates stops at /target; a molecule id goes on to /molecule and stops
    spy = SpyChEMBL(_C)
    assert R.replicate_groups("CHEMBL3217", chembl=spy)["info"]["empty_reason"] \
        == "target_has_no_replicate_groups"
    assert spy.calls == {"activities": 1, "target": 1}, spy.calls
    spy = SpyChEMBL(_C)
    assert R.replicate_groups(ARGATROBAN, chembl=spy)["info"]["empty_reason"] == "not_a_target"
    assert spy.calls == {"activities": 1, "target": 1, "molecule": 1}, spy.calls


@check("RESIDUAL: an assay id and a document id in the target slot resolve as such, not as 'unknown'")
def test_assay_and_document_ids_in_the_target_slot():
    # The not_a_target comment claimed to cover "a molecule/assay/document -- wrong slot", but only
    # /target and /molecule were probed, so a real assay id and a real document id both came back
    # 'unknown_to_chembl' -- loud, but mislabelled. The expectation comes from the live source: these
    # two ids are fetched from /assay and /document directly, independently of the module.
    assay_id, doc_id = "CHEMBL1217643", "CHEMBL1121978"
    assay_rec = _C.assays_by_id([assay_id]).get(assay_id)
    doc_rec = _C.documents([doc_id])["by_document"].get(doc_id)
    assert assay_rec and assay_rec.get("description"), assay_rec        # 'Inhibition of human hERG'
    assert doc_rec and doc_rec.get("title"), doc_rec
    assert _C.target(assay_id) is None and _C.molecule(assay_id) is None, "it is not a target/molecule"
    for tid, kind, name in ((assay_id, "assay", assay_rec["description"]),
                            (doc_id, "document", doc_rec["title"])):
        spy = SpyChEMBL(_C)
        i = R.replicate_groups(tid, chembl=spy)["info"]
        assert i["empty_reason"] == "not_a_target", (tid, i.get("empty_reason"))
        assert i["identifier_check"]["resolved_as"] == kind, i["identifier_check"]
        assert i["identifier_check"]["pref_name"] == name, i["identifier_check"]
        assert kind in i["identifier_warning"], i["identifier_warning"]
        assert "empty_note" not in i, i.get("empty_note")
        assert spy.calls.get("assays_by_id") == 1, spy.calls
        assert spy.calls.get("documents", 0) == (1 if kind == "document" else 0), spy.calls
    # a well-formed id that is none of the four is still 'unknown_to_chembl', and says all four missed
    spy = SpyChEMBL(_C)
    i = R.replicate_groups("CHEMBL99999999", chembl=spy)["info"]
    assert i["empty_reason"] == "unknown_to_chembl", i.get("empty_reason")
    assert "not known to ChEMBL as a target, a molecule, an assay or a document" \
        in i["identifier_warning"], i["identifier_warning"]
    assert spy.calls == {"activities": 1, "target": 1, "molecule": 1,
                         "assays_by_id": 1, "documents": 1}, spy.calls

    # ...and a probe that could not RUN is not a probe that missed: "ChEMBL has never heard of this
    # id" is a lookup fact, so a failed probe downgrades it to identifier_unverifiable rather than
    # letting an infrastructure condition be published as one.
    class BrokenProbes(SpyChEMBL):
        def assays_by_id(self, ids, **kw):
            raise RuntimeError("HTTP 500 from /assay")

    i = R.replicate_groups("CHEMBL99999999", chembl=BrokenProbes(_C))["info"]
    assert i["empty_reason"] == "identifier_unverifiable", i.get("empty_reason")
    assert "HTTP 500 from /assay" in i["identifier_check"]["probe_errors"]["assay"], \
        i["identifier_check"]
    assert i["identifier_check"]["identifier_verified"] is False, i["identifier_check"]
    assert "IDENTIFIER NOT VERIFIED" in i["identifier_warning"], i["identifier_warning"]
    assert "empty_note" not in i, i.get("empty_note")


@check("RESIDUAL: cliff_cut_curve(cuts=()) describes the CALL, not an absence of pairs")
def test_cut_curve_with_no_cuts():
    # `empty_reason: None if est else ...` made an empty curve mean "no_pairs_in_stratum" even when the
    # pairs were there and the caller had simply asked for no cuts. Counted here independently of the
    # module's own bookkeeping.
    n_xdoc = sum(1 for p in _PAIRS["pairs"] if p["stratum"] == "cross_document")
    assert n_xdoc >= 300, n_xdoc                                   # 359 on 2026-10-17
    c = R.cliff_cut_curve(_PAIRS, cuts=(), n_boot=10)
    assert c["curve"] == [] and c["n_cuts"] == 0 and c["cuts_requested"] == [], c
    assert c["empty_reason"] == "no_cuts_requested", c["empty_reason"]
    assert c["empty_reason"] in R.EMPTY_INPUT_REASONS
    assert c["n_pairs_in_stratum"] == n_xdoc, (c["n_pairs_in_stratum"], n_xdoc)
    assert "describes the call" in c["empty_note"], c
    # a genuinely empty stratum still reports no_pairs_in_stratum, with 0 pairs behind it
    one = R.replicate_pairs(R.replicate_groups(
        STUB, chembl=FakeChEMBL([_row(1, "M1", 7.0, "A1", "D1"), _row(2, "M1", 7.9, "A1", "D1")])))
    c2 = R.cliff_cut_curve(one, cuts=(1.0,), n_boot=10)
    assert c2["empty_reason"] == "no_pairs_in_stratum" and c2["n_pairs_in_stratum"] == 0, c2
    assert "empty_note" not in c2, c2.get("empty_note")
    # and a populated curve is still reason-free
    assert R.cliff_cut_curve(_PAIRS, cuts=(1.0,), n_boot=10)["empty_reason"] is None


@check("RESIDUAL: an all-unresolvable panel, and an empty panel, are not 'no replicate groups'")
def test_panel_empty_reasons_are_not_biological():
    # panel_noise_floor hard-coded pooled empty_reason='target_has_no_replicate_groups' whenever
    # all_pairs was empty, regardless of bad_ids, so a panel of nothing but a molecule id published
    # "the false-cliff rate is not estimable here, which is not the same as it being zero" -- the exact
    # wording the single-target path reserves for a verified target.
    bad = R.panel_noise_floor({"CHEMBL1166": "argatroban"}, chembl=_C, n_boot=50)
    fcr = bad["pooled"]["false_cliff_rate"]
    assert bad["info"]["unresolved_identifiers"] == {"CHEMBL1166": "not_a_target"}, bad["info"]
    assert fcr["empty_reason"] == "not_a_target", fcr["empty_reason"]
    assert "not estimable here" not in fcr["interpretation"], fcr["interpretation"]
    assert "lookup failure" in fcr["interpretation"], fcr["interpretation"]
    assert bad["pooled"]["noise_floor"]["by_stratum"]["cross_document"]["empty_reason"] \
        == "not_a_target", bad["pooled"]["noise_floor"]["by_stratum"]["cross_document"]
    assert "identifier" in bad["pooled"]["noise_floor"]["by_stratum"]["cross_document"]["note"]
    assert bad["pooled"]["cut_curve"]["empty_reason"] == "not_a_target", bad["pooled"]["cut_curve"]
    # two different failures cannot be labelled with one of them
    two = R.panel_noise_floor({"CHEMBL1166": None, "CHEMBL99999999": None}, chembl=_C, n_boot=10)
    assert two["pooled"]["false_cliff_rate"]["empty_reason"] == "unresolved_identifiers_in_panel", \
        two["pooled"]["false_cliff_rate"]["empty_reason"]
    assert two["info"]["unresolved_identifiers"] == {"CHEMBL1166": "not_a_target",
                                                     "CHEMBL99999999": "unknown_to_chembl"}
    # a panel with zero targets describes the call, not any target
    none = R.panel_noise_floor({}, chembl=_C, n_boot=10)
    nf = none["pooled"]["false_cliff_rate"]
    assert none["info"]["n_targets"] == 0 and none["info"]["unresolved_identifiers"] == {}
    assert nf["empty_reason"] == "no_targets_requested", nf["empty_reason"]
    assert "nothing to measure" in nf["interpretation"], nf["interpretation"]
    # ...and a bare empty groups list is an empty INPUT, not a verdict on a target
    e = R.replicate_pairs([])["info"]
    assert e["empty_reason"] == "no_input_groups", e["empty_reason"]
    assert "describes the input" in e["empty_note"], e
    assert R.false_cliff_rate(R.replicate_pairs([]))["empty_reason"] == "no_input_groups"
    # a partly-failed panel still pools the targets that DID resolve, and says which did not
    mixed = R.panel_noise_floor({THROMBIN: "thrombin", "CHEMBL1166": "argatroban"}, chembl=_C,
                                n_boot=50, seed=7)
    mf = mixed["pooled"]["false_cliff_rate"]
    assert mf["empty_reason"] is None and mf["n_pairs"] > 0, mf
    assert mixed["info"]["unresolved_identifiers"] == {"CHEMBL1166": "not_a_target"}
    assert "1 of 2 panel targets" in mf["identifier_warning"], mf["identifier_warning"]


@check("RESIDUAL: the empty_reason vocabulary partitions exactly as the module's comment claims")
def test_empty_reason_vocabulary():
    # The comment said "Four of these are identifier failures" over a tuple of three, and
    # cross-referenced "module docstring §10" when the identifier trap is §9. A prose count no probe
    # reproduces is the class the verifier fails briefs for, so the counts are asserted here.
    assert len(R.EMPTY_REASONS) == len(set(R.EMPTY_REASONS)) == 14, R.EMPTY_REASONS
    assert len(R.IDENTIFIER_EMPTY_REASONS) == 3, R.IDENTIFIER_EMPTY_REASONS
    assert len(R.NON_MEASUREMENT_EMPTY_REASONS) == 5, R.NON_MEASUREMENT_EMPTY_REASONS
    assert len(R.EMPTY_INPUT_REASONS) == 3, R.EMPTY_INPUT_REASONS
    assert len(R.METHOD_EMPTY_REASONS) == 3, R.METHOD_EMPTY_REASONS
    assert set(R.IDENTIFIER_EMPTY_REASONS) < set(R.NON_MEASUREMENT_EMPTY_REASONS)
    groups = (R.NON_MEASUREMENT_EMPTY_REASONS, R.EMPTY_INPUT_REASONS, R.METHOD_EMPTY_REASONS)
    for group in groups:
        assert set(group) <= set(R.EMPTY_REASONS), group
    # The three families must not overlap, or a reason would be two kinds of answer at once.
    for i, a in enumerate(groups):
        for b in groups[i + 1:]:
            assert not set(a) & set(b), (a, b)
    real = set(R.EMPTY_REASONS) - set().union(*(set(g) for g in groups))
    # Three, not five: `all_groups_refused_as_oversized` and `all_pairs_excluded_as_exact_ties` used
    # to be counted here, among "the ones that really are absences on a verified target". They are
    # not -- they describe the caller's group-size cap and tie exclusion -- and counting them as
    # absences is what let the group-size cap publish the "not estimable here" wording. They are now
    # in METHOD_EMPTY_REASONS with `filters_removed_every_row`.
    assert real == {"target_has_no_activity_rows", "target_has_no_replicate_groups",
                    "no_pairs_in_stratum"}, sorted(real)
    # the docstring cross-reference the comment points at: the identifier trap is §9, and §10 is
    # "this is a floor, not a correction" -- the comment used to send a reader to §10.
    assert "9. **An unknown identifier is not a biological negative" in R.__doc__
    assert "10. **This is a floor, not a correction.**" in R.__doc__
    src = (REPO / "lib" / "biotech" / "replicates.py").read_text()
    comment = src.split("EMPTY_REASONS = (")[0].split("# Why a result came back empty")[1]
    assert "§9" in comment and "§10" not in comment, comment
    for fn in (R.replicate_groups, R._classify_empty):
        assert "§9" in fn.__doc__, fn.__name__


@check("RESIDUAL: a filter that empties the result is not an absence of replication")
def test_filters_are_not_biology():
    """`min_confidence`, `require_units` and `standard_types` are options AGENTS.md tells workers to set.

    Each of these pulls 6,516 rows for thrombin and keeps none. The reason used to be chosen from
    `n_rows_pulled` only -- never from `n_rows_kept` -- so there was no reason value for "the filters
    removed everything", and the result carried `target_has_no_replicate_groups` with the sentence
    "a real absence of replication in ChEMBL's records", then "not estimable here" downstream.
    """
    for kwargs in ({"min_confidence": 10}, {"require_units": "uM"},
                   {"standard_types": ("XC50",)}):
        g = R.replicate_groups("CHEMBL204", chembl=_C, **kwargs)
        i = g["info"]
        assert i["n_rows_pulled"] > 6000 and i["n_rows_kept"] == 0, (kwargs, i["n_rows_pulled"],
                                                                     i["n_rows_kept"])
        assert i["empty_reason"] == "filters_removed_every_row", (kwargs, i["empty_reason"])
        # No biological sentence, and no identifier probe: the pull returned records for this id.
        assert "empty_note" not in i, (kwargs, i.get("empty_note"))
        assert "identifier_check" not in i, kwargs
        assert "own filters" in i["filter_note"] and "not of the archive" in i["filter_note"], \
            i["filter_note"]
        assert i["identifier_warning"] == i["filter_note"], kwargs

        fcr = R.false_cliff_rate(R.replicate_pairs(g))
        assert fcr["empty_reason"] == "filters_removed_every_row", fcr["empty_reason"]
        assert "not estimable here" not in fcr["interpretation"], fcr["interpretation"]
        assert "property of the filters" in fcr["interpretation"], fcr["interpretation"]

    # And the unfiltered call on the same target still finds its groups, so the filters are the cause.
    clean = R.replicate_groups("CHEMBL204", chembl=_C)
    assert clean["info"]["empty_reason"] is None and clean["info"]["n_groups"] > 300, clean["info"]


@check("RESIDUAL: a group-size cap is carried by every sibling, and by a whole panel")
def test_method_refusals_propagate():
    g = R.replicate_groups("CHEMBL204", chembl=_C)
    p = R.replicate_pairs(g, max_group_size=1)
    assert p["info"]["empty_reason"] == "all_groups_refused_as_oversized", p["info"]["empty_reason"]

    # noise_floor used to collapse this to `no_pairs_in_stratum`, while false_cliff_rate and
    # cliff_cut_curve on the SAME pairs result preserved it -- so a caller reading noise_floor alone
    # could not see that 307 groups had been refused.
    nf = R.noise_floor(p)
    for s_, v in nf["by_stratum"].items():
        assert v["empty_reason"] == "all_groups_refused_as_oversized", (s_, v["empty_reason"])
        assert "own options" in v["note"] and "not any target" in v["note"], (s_, v["note"])
    fcr = R.false_cliff_rate(p)
    assert fcr["empty_reason"] == "all_groups_refused_as_oversized", fcr["empty_reason"]

    # One branch further out: a panel every target of which was refused methodologically reported
    # `target_has_no_replicate_groups` and "not estimable here", because the pooled reason was derived
    # from identifier failures only.
    pn = R.panel_noise_floor({"CHEMBL204": "thrombin"}, chembl=_C, max_group_size=1, n_boot=50)
    pooled_fcr = pn["pooled"]["false_cliff_rate"]
    assert pooled_fcr["empty_reason"] == "all_groups_refused_as_oversized", pooled_fcr["empty_reason"]
    assert "not estimable here" not in pooled_fcr["interpretation"], pooled_fcr["interpretation"]
    assert (pn["per_target"]["CHEMBL204"]["pairs_info"]["empty_reason"]
            == "all_groups_refused_as_oversized")
    assert pn["per_target"]["CHEMBL204"]["pairs_info"]["n_groups_refused"] > 300, \
        pn["per_target"]["CHEMBL204"]["pairs_info"].get("n_groups_refused")


@check("caching: a second identical pull is served from disk, and provenance reports real URLs")
def test_cache_and_provenance():
    before = _C.c.cache_hits
    R.replicate_groups(THROMBIN, chembl=_C)
    assert _C.c.cache_hits > before, (before, _C.c.cache_hits)
    pv = _C.provenance()
    assert pv["base"] == "https://www.ebi.ac.uk/chembl/api/data", pv
    assert pv["n_urls"] > 0 and pv["sample_urls"], pv
    assert pv["last_retrieved"], pv


# ---- test doubles --------------------------------------------------------------------------------
def _row(aid, mol, pchembl, assay, doc, stype="IC50", parent=None):
    """One ChEMBL activity row, with the fields replicate_groups reads. Shape copied from a real row."""
    return {"activity_id": aid, "molecule_chembl_id": mol,
            "parent_molecule_chembl_id": parent or mol, "pchembl_value": f"{pchembl:.2f}",
            "standard_relation": "=", "standard_type": stype, "standard_units": "nM",
            "standard_value": f"{10 ** (9 - pchembl):.4f}", "assay_chembl_id": assay,
            "document_chembl_id": doc, "document_year": 2020, "src_id": 1,
            "potential_duplicate": 0, "assay_variant_mutation": None, "assay_variant_accession": None}


class FakeChEMBL:
    """Minimal stand-in for `bio.chembl.ChEMBL`, for rows the live API does not currently serve.

    Only `activities`, `truncated` and `assays_by_id` are needed. It exists so the censored-row,
    variant-assay and non-nM paths are tested now rather than whenever ChEMBL happens to produce one.

    `targets`/`molecules` are optional {chembl_id: pref_name} maps for the identifier-resolution path.
    A double that defines neither is a client that cannot resolve identifiers, which the module reports
    as `identifier_verified: False` instead of guessing -- so those methods only exist when asked for.
    """

    def __init__(self, rows, truncated=False, targets=None, molecules=None):
        self.rows, self.truncated = rows, truncated
        if targets is not None or molecules is not None:
            self._targets, self._molecules = dict(targets or {}), dict(molecules or {})
            self.target = self._target
            self.molecule = self._molecule

    def activities(self, **kwargs):
        return [dict(r) for r in self.rows]

    def _target(self, chembl_id):
        if chembl_id not in self._targets:
            return None
        return {"target_chembl_id": chembl_id, "target_type": "SINGLE PROTEIN",
                "pref_name": self._targets[chembl_id]}

    def _molecule(self, chembl_id):
        if chembl_id not in self._molecules:
            return None
        return {"molecule_chembl_id": chembl_id, "pref_name": self._molecules[chembl_id]}

    def assays_by_id(self, ids, **kwargs):
        return {i: {"confidence_score": 9} for i in ids}

    def provenance(self):
        return {"base": "fake", "n_calls_live": 0}


class SpyChEMBL:
    """Delegates every call to the real client and counts which ones the module made.

    `bio.http.Cached` returns None on HTTP 404 *without* logging it, so provenance counters cannot
    prove that no identifier lookup was attempted. Counting at the client boundary can: a malformed
    identifier must produce `calls == {}`, and a found target must cost exactly one `activities()`.
    """

    def __init__(self, inner):
        self.inner, self.calls = inner, {}

    def _bump(self, name):
        self.calls[name] = self.calls.get(name, 0) + 1

    @property
    def truncated(self):
        return self.inner.truncated

    def activities(self, **kw):
        self._bump("activities")
        return self.inner.activities(**kw)

    def target(self, chembl_id):
        self._bump("target")
        return self.inner.target(chembl_id)

    def molecule(self, chembl_id):
        self._bump("molecule")
        return self.inner.molecule(chembl_id)

    def assays_by_id(self, ids, **kw):
        self._bump("assays_by_id")
        return self.inner.assays_by_id(ids, **kw)

    def documents(self, ids, **kw):
        self._bump("documents")
        return self.inner.documents(ids, **kw)

    def provenance(self):
        return self.inner.provenance()


def main():
    passed, failed = 0, []
    for name, fn in _checks:
        try:
            fn()
            print(f"  PASS  {name}")
            passed += 1
        except Exception as e:
            print(f"  FAIL  {name}\n          {type(e).__name__}: {e}")
            failed.append(name)
    print(f"\n{passed}/{len(_checks)} passed")
    if failed:
        print("failed: " + ", ".join(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
