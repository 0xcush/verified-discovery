#!/usr/bin/env python3
"""How predictable is antiparasitic potency from structure?

Activity-cliff rate among highly similar compound pairs measured in the same assay
against Trypanosoma cruzi, compared with six human protein kinases that have large
commercial medicinal-chemistry programmes. The plan is prereg.json and is not
rewritten here.

Run from the repo root:
    .venv/bin/python briefs/antiparasitic-activity-cliffs/analysis.py --out briefs/antiparasitic-activity-cliffs
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, "lib")

from bio.chembl import ChEMBL  # noqa: E402
from bio.regions import ISO2  # noqa: E402
from biotech import chem, stats  # noqa: E402
from biotech.replicates import (  # noqa: E402
    STRATA, cliff_cut_curve, false_cliff_rate, replicate_groups, replicate_pairs,
)
from latam import plot  # noqa: E402
from latam.brief import validate_result  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import (  # noqa: E402
    OpenAlexUnavailable, search_works, summarize, verify_citations, work_by_doi,
)
from rdkit.Chem import DataStructs  # noqa: E402

# Pre-registered constants. Seeds are integers so the determinism check can see them.
SEED = 20261016
SIM_PRIMARY = 0.80
SIM_LOW = 0.70
SIM_HIGH = 0.85
DPOT = 1.0
RADIUS_PRIMARY = 2
RADIUS_ALT = 3
NBITS = 2048
MIN_MOLS = 10
MAX_GROUP = 800
N_BOOT = 10000
# Molecule-clustered floor intervals. Separate from the assay-clustered cliff bootstrap.
NOISE_BOOT = 1000
FLOOR_MAX_GROUP = 12
PAGE = 1000
N_THREADS = 3
FREQUENT_HITTER_BAR = 10  # ChEMBL.promiscuity docstring: more than 10 targets is the frequent-hitter signature
PCHEMBL_HIT = 6.0
TOP_CLIFF_PAIRS = 2
PROM_MAX_ROWS = 2000

TCRUZI = "Trypanosoma cruzi"
LDONOVANI = "Leishmania donovani"
KINASES = {
    "CHEMBL203": "EGFR",
    "CHEMBL1862": "ABL1",
    "CHEMBL301": "CDK2",
    "CHEMBL2971": "JAK2",
    "CHEMBL5145": "BRAF",
    "CHEMBL2147": "PIM1",
}
FIELDS = (
    "activity_id,molecule_chembl_id,canonical_smiles,pchembl_value,assay_chembl_id,"
    "standard_type,assay_type,target_chembl_id,standard_relation,target_organism,document_chembl_id"
)

_FP = {}
_PAINS = {}


def get_fp(smi, radius):
    key = (smi, radius, NBITS)
    if key not in _FP:
        _FP[key] = chem.fingerprint(smi, "morgan", radius, NBITS)
    return _FP[key]


def is_pains(smi):
    if smi not in _PAINS:
        flag = chem.pains_flags(smi)
        _PAINS[smi] = bool(flag.get("ok") and flag.get("flagged"))
    return _PAINS[smi]


def fnum(x, nd=2):
    return f"{float(x):.{nd}f}"


def enclose(est, lo, hi):
    """Percentile intervals can exclude a skewed point estimate. Widen until they contain it."""
    est, lo, hi = float(est), float(lo), float(hi)
    return est, min(lo, est), max(hi, est)


def ci_text(lo, hi):
    return f"[{lo:.6f}, {hi:.6f}] 95%"


# ---------------------------------------------------------------- pair geometry
def pair_arrays(groups, radius, store_from=SIM_LOW, drop=None):
    """Within each comparability group, keep pairs at or above `store_from`.

    Pairs are never formed across assays or across standard types. Fingerprints are cached
    by SMILES and radius because the same molecule is tested in many assays.
    """
    out = []
    n_fail = 0
    n_identity_pairs = 0
    n_identity_cliffs = 0
    tops = []
    for g in groups:
        fps, pots, mols = [], [], []
        for mol, smi, pot in zip(g["mols"], g["smiles"], g["pot"]):
            if drop and mol in drop:
                continue
            fp = get_fp(smi, radius)
            if fp is None:
                n_fail += 1
                continue
            fps.append(fp)
            pots.append(pot)
            mols.append(mol)
        if len(fps) < 2:
            continue
        pots_a = np.asarray(pots, float)
        sims, dps, iis, jjs = [], [], [], []
        for i in range(len(fps) - 1):
            sim = np.asarray(DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:]), float)
            keep = sim >= store_from
            if not keep.any():
                continue
            dpot = np.abs(pots_a[i + 1:] - pots_a[i])
            sims.append(sim[keep])
            dps.append(dpot[keep])
            js = np.nonzero(keep)[0] + i + 1
            iis.append(np.full(js.size, i, dtype=np.int32))
            jjs.append(js.astype(np.int32))
        sim_c = np.concatenate(sims) if sims else np.zeros(0)
        dpot_c = np.concatenate(dps) if dps else np.zeros(0)
        if sim_c.size:
            ident = sim_c >= (1.0 - 1e-9)
            n_identity_pairs += int(ident.sum())
            n_identity_cliffs += int((ident & (dpot_c >= DPOT)).sum())
            cliff = (sim_c >= SIM_PRIMARY) & (dpot_c >= DPOT) & (sim_c < (1.0 - 1e-9))
            if cliff.any():
                sal = dpot_c[cliff] / (1.0 - sim_c[cliff])
                k = min(5, int(sal.size))
                local = np.argpartition(sal, -k)[-k:]
                ii = np.concatenate(iis)
                jj = np.concatenate(jjs)
                flat = np.nonzero(cliff)[0]
                for t_i in local:
                    flat_i = int(flat[int(t_i)])
                    ia, ib = int(ii[flat_i]), int(jj[flat_i])
                    tops.append((float(sal[int(t_i)]), mols[ia], mols[ib], float(sim_c[flat_i]),
                                 float(dpot_c[flat_i]), g["assay"], g["standard_type"]))
        out.append({
            "assay": g["assay"],
            "standard_type": g["standard_type"],
            "n_mols": len(fps),
            "sim": sim_c,
            "dpot": dpot_c,
        })
    tops.sort(key=lambda t: (-t[0], t[1], t[2]))
    return out, {
        "n_parse_fail": n_fail,
        "n_identity_pairs_stored": n_identity_pairs,
        "n_identity_cliffs_primary": n_identity_cliffs,
        "top_cliffs": tops[:20],
    }


IDENT_SIM = 1.0 - 1e-9


def per_group_counts(pairs, sim_thr, dpot_thr=DPOT, max_sim=None):
    rows = []
    for p in pairs:
        m = p["sim"] >= sim_thr
        if max_sim is not None:
            m = m & (p["sim"] < max_sim)
        n_sim = int(m.sum())
        if n_sim == 0:
            continue
        n_cliff = int((p["dpot"][m] >= dpot_thr).sum())
        rows.append({
            "assay": p["assay"],
            "standard_type": p["standard_type"],
            "n_mols": p["n_mols"],
            "n_similar": n_sim,
            "n_cliffs": n_cliff,
        })
    return rows


def identity_tally(pairs):
    """Pairs with Tanimoto indistinguishable from 1. They already meet any threshold at or below 1."""
    n_pairs = n_cliffs = 0
    for p in pairs:
        if p["sim"].size == 0:
            continue
        ident = p["sim"] >= IDENT_SIM
        n_pairs += int(ident.sum())
        n_cliffs += int((ident & (p["dpot"] >= DPOT)).sum())
    return {"n_pairs": n_pairs, "n_cliffs": n_cliffs}


def rate(rows):
    tot = sum(r["n_similar"] for r in rows)
    if tot == 0:
        return float("nan")
    return 100.0 * sum(r["n_cliffs"] for r in rows) / tot


def unweighted_rate(rows):
    if not rows:
        return float("nan")
    return float(np.mean([100.0 * r["n_cliffs"] / r["n_similar"] for r in rows]))


def _pack_boot(raw):
    est, lo, hi = enclose(raw["estimate"], raw["ci"][0], raw["ci"][1])
    out = dict(raw)
    out["estimate"] = est
    out["ci"] = (lo, hi)
    out["expanded_to_include_estimate"] = bool(lo < raw["ci"][0] - 1e-12 or hi > raw["ci"][1] + 1e-12)
    return out


def rate_ci(rows, seed=SEED):
    if not rows:
        return {"estimate": float("nan"), "ci": (float("nan"), float("nan")), "n_clusters": 0,
                "n_valid": 0, "method": "undefined, no similar pairs"}
    raw = stats.bootstrap_ci(rows, rate, n_boot=N_BOOT, seed=seed, cluster=[r["assay"] for r in rows])
    packed = _pack_boot(raw)
    # A single assay, or identical rates in every assay, makes the cluster bootstrap a point.
    # Fall back to a Wilson interval on pairs and say so: it treats pairs as independent and
    # is narrower than a real between-assay interval would be.
    lo, hi = packed["ci"]
    if not (hi > lo):
        k = int(sum(r["n_cliffs"] for r in rows))
        n = int(sum(r["n_similar"] for r in rows))
        w = stats.wilson_ci(k, n, as_percent=True)
        est, lo, hi = enclose(rate(rows), w["ci"][0], w["ci"][1])
        packed = {"estimate": est, "ci": (lo, hi), "n_clusters": raw.get("n_clusters"),
                  "n_valid": w.get("n"), "n": n,
                  "method": ("Wilson score interval on similar pairs, used because the assay-clustered "
                             "percentile bootstrap had zero width; pairs are not independent, so this "
                             "interval is narrower than a between-assay interval"),
                  "fallback": "wilson", "expanded_to_include_estimate": False, "seed": seed}
    return packed


def diff_ci(rows_a, rows_b, seed=SEED, stat_fn=None):
    """Arm A minus arm B. Assays are resampled independently inside each arm.

    `stat_fn` defaults to the pair-weighted cliff rate. A different function is a different
    estimand and must not be described as the pre-registered comparison.
    """
    stat_fn = rate if stat_fn is None else stat_fn
    rng = np.random.default_rng(seed)

    def by_assay(rows):
        grouped = defaultdict(list)
        for r in rows:
            grouped[r["assay"]].append(r)
        return list(grouped.values())

    if not rows_a or not rows_b:
        return {"estimate": float("nan"), "ci": (float("nan"), float("nan")),
                "raw_ci": (float("nan"), float("nan")), "n_valid": 0,
                "n_clusters_a": 0, "n_clusters_b": 0,
                "method": "undefined, one arm has no similar pairs", "seed": seed,
                "expanded_to_include_estimate": False, "p_value": None, "fallback": None}
    ca, cb = by_assay(rows_a), by_assay(rows_b)
    point = float(stat_fn(rows_a) - stat_fn(rows_b))
    draws = []
    for _ in range(N_BOOT):
        sa = [r for k in rng.integers(0, len(ca), len(ca)) for r in ca[k]]
        sb = [r for k in rng.integers(0, len(cb), len(cb)) for r in cb[k]]
        v = stat_fn(sa) - stat_fn(sb)
        if v == v:  # finite
            draws.append(v)
    raw_lo, raw_hi = float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))
    est, lo, hi = enclose(point, raw_lo, raw_hi)
    n_neg = sum(1 for v in draws if v <= 0.0)
    n_pos = sum(1 for v in draws if v >= 0.0)
    # Two-sided bootstrap p for a zero difference, with the (r+1)/(n+1) correction.
    p_value = min(1.0, 2.0 * (min(n_neg, n_pos) + 1) / (len(draws) + 1))
    return {"estimate": est, "ci": (lo, hi), "raw_ci": (raw_lo, raw_hi), "n_valid": len(draws),
            "n_clusters_a": len(ca), "n_clusters_b": len(cb),
            "method": (f"percentile bootstrap of the arm difference, {N_BOOT} resamples, seed {seed}, "
                       "assays resampled independently within each arm; percentile limits that exclude "
                       "the point estimate are widened until they contain it"),
            "seed": seed,
            "expanded_to_include_estimate": bool(lo < raw_lo - 1e-12 or hi > raw_hi + 1e-12),
            "p_value": p_value,
            "fallback": None}


def side_holds(diff, primary=None):
    """True when this contrast's own interval excludes 0.

    The primary interval is not consulted. Gating this flag on a primary interval that includes 0
    forced every other contrast, including those whose own interval excluded 0, to read as
    non-supportive. `primary` is accepted so existing call sites stay valid.
    """
    lo, hi = diff["ci"]
    if not (isinstance(lo, (int, float)) and isinstance(hi, (int, float))):
        return False
    if lo != lo or hi != hi:
        return False
    return bool(lo > 0 or hi < 0)


def sign_holds(diff, primary):
    """Pre-registered rule: the point estimate keeps the sign of the primary arm difference."""
    a, b = diff.get("estimate"), primary.get("estimate")
    if not (isinstance(a, (int, float)) and isinstance(b, (int, float))):
        return False
    if a != a or b != b or a == 0 or b == 0:
        return False
    return (a > 0) == (b > 0)


def contrast_tail(diff, primary, sign_ok, interval_ok=None):
    """Describe this contrast's own interval, then the pre-registered sign rule.

    `interval_ok` is ignored. It used to require the primary interval to exclude 0, which made a
    contrast whose own interval excluded 0 read as if it did not.
    """
    own = f"This interval {interval_phrase(diff)}."
    side = "above 0" if primary["estimate"] > 0 else "below 0"
    if sign_ok:
        sign_bit = (f"The pre-registered sign rule is met because the point estimate lies {side}, "
                    "with the primary point estimate.")
    else:
        sign_bit = (f"The pre-registered sign rule is not met because the point estimate does not lie {side} "
                    "with the primary point estimate.")
    lo, hi = diff["ci"]
    if lo == lo and hi == hi and (lo > 0 or hi < 0):
        int_bit = ("This contrast's own interval excludes 0. "
                   "It does not replace the pre-registered comparison. "
                   "That decision is the primary interval alone.")
    else:
        int_bit = "This contrast's own interval does not exclude 0."
    return f"{own} {sign_bit} {int_bit}"


def _finite(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    if v != v or v == float("inf") or v == float("-inf"):
        return None
    return v


def _pct_from_fraction(est, ci):
    """Scale a fraction estimate and its interval to percent, widening if needed."""
    e = _finite(est)
    if e is None:
        return None, None, None, False
    lo, hi = None, None
    if ci is not None and len(ci) == 2:
        lo, hi = _finite(ci[0]), _finite(ci[1])
    if lo is None or hi is None:
        return 100.0 * e, None, None, False
    pe, plo, phi = enclose(100.0 * e, 100.0 * lo, 100.0 * hi)
    widened = plo < 100.0 * lo - 1e-9 or phi > 100.0 * hi + 1e-9
    return pe, plo, phi, widened


def _within_assay_pairs_in_group(measurements):
    counts = Counter(m["assay_chembl_id"] for m in measurements)
    return sum(k * (k - 1) // 2 for k in counts.values() if k >= 2)


def _slim_curve_point(point):
    est, lo, hi, widened = _pct_from_fraction(point.get("estimate"), point.get("ci"))
    return {
        "cut": _finite(point.get("cut")),
        "estimate_percent": est,
        "ci_low": lo,
        "ci_high": hi,
        "widened": widened,
        "k": point.get("k"),
        "n_pairs": point.get("n_pairs"),
        "n_molecules": point.get("n_molecules"),
        "degenerate_interval": bool(point.get("degenerate_interval")),
        "empty_reason": point.get("empty_reason"),
    }


def measure_arm_floor(ch, recs, label):
    """Within-assay false-cliff rate on the targets that actually appear in this arm.

    Same compound, same target, same standard type, both measurements inside one assay
    record. The rate is a property of the set of replicate pairs. It is not a correction
    to subtract from any one cliff.
    """
    counts = Counter(r.get("target_chembl_id") for r in recs if r.get("target_chembl_id"))
    per, all_pairs = [], []
    n_rows = n_dup = n_other_type = n_refused_groups = n_refused_pairs = n_wa_refused = 0
    truncated = []
    print(f"  floor {label}: {len(counts)} targets", flush=True)
    for tid in sorted(counts):
        declared = int(ch.activity_count(target_chembl_id=tid))
        meta = ch.target(tid) or {}
        comps = meta.get("target_components") or []
        accessions = sorted({(c.get("accession") or "").strip() for c in comps if c.get("accession")})
        gr = replicate_groups(tid, chembl=ch, max_records=declared + 1)
        info = gr["info"]
        n_wa_refused += sum(_within_assay_pairs_in_group(g["measurements"])
                            for g in gr["groups"] if g["n"] > FLOOR_MAX_GROUP)
        pr = replicate_pairs(gr, max_group_size=FLOOR_MAX_GROUP)
        pinfo = pr["info"]
        if info.get("truncated"):
            truncated.append(tid)
        n_rows += int(info.get("n_rows_pulled") or 0)
        n_dup += int(info.get("n_dropped_potential_duplicate") or 0)
        n_other_type += int(info.get("n_dropped_other_standard_type") or 0)
        n_refused_groups += int(pinfo.get("n_groups_refused") or 0)
        n_refused_pairs += int(pinfo.get("n_pairs_refused") or 0)
        wa = [p for p in pr["pairs"] if p["stratum"] == "within_assay"]
        k1 = sum(1 for p in wa if p["abs_delta"] >= DPOT)
        row = {
            "target_chembl_id": tid,
            "pref_name": meta.get("pref_name"),
            "target_type": meta.get("target_type"),
            "organism": meta.get("organism"),
            "accessions": accessions,
            "n_rows_in_arm_pull": int(counts[tid]),
            "n_rows_pulled": info.get("n_rows_pulled"),
            "n_rows_kept": info.get("n_rows_kept"),
            "truncated": bool(info.get("truncated")),
            "empty_reason": info.get("empty_reason"),
            "n_groups": info.get("n_groups"),
            "n_dropped_potential_duplicate": info.get("n_dropped_potential_duplicate"),
            "n_dropped_other_standard_type": info.get("n_dropped_other_standard_type"),
            "n_groups_refused": pinfo.get("n_groups_refused"),
            "n_pairs_refused": pinfo.get("n_pairs_refused"),
            "strata_counts": pinfo.get("strata_counts"),
            "within_assay_k_at_1": k1,
            "within_assay_n": len(wa),
            "within_assay_rate_percent": (100.0 * k1 / len(wa)) if wa else None,
        }
        if len(wa) >= 20:
            sub = {"pairs": wa, "info": {"truncated": bool(info.get("truncated")), "empty_reason": None,
                                         "strata_counts": {"within_assay": len(wa)}}}
            fcr = false_cliff_rate(sub, cut=DPOT, stratum="within_assay", n_boot=NOISE_BOOT, seed=SEED)
            est, lo, hi, widened = _pct_from_fraction(fcr.get("estimate"), fcr.get("ci"))
            row["within_assay_ci_low"] = lo
            row["within_assay_ci_high"] = hi
            row["within_assay_estimate_percent"] = est
            row["within_assay_n_molecules"] = fcr.get("n_molecules")
            row["within_assay_widened"] = widened
            row["within_assay_degenerate"] = bool(fcr.get("degenerate_interval"))
        per.append(row)
        all_pairs.extend(pr["pairs"])
        print(f"    {tid} {meta.get('pref_name')}: within-assay {k1}/{len(wa)} "
              f"groups {info.get('n_groups')} refused {pinfo.get('n_groups_refused')}", flush=True)

    strata = {}
    for s in STRATA:
        deltas = [p["abs_delta"] for p in all_pairs if p["stratum"] == s]
        strata[s] = {
            "n_pairs": len(deltas),
            "n_molecules": len({p["cluster"] for p in all_pairs if p["stratum"] == s}),
            "median_abs_delta": float(np.median(deltas)) if deltas else None,
            "k_at_1": int(sum(d >= DPOT for d in deltas)),
        }
    pooled_info = {
        "n_pairs": len(all_pairs),
        "truncated": bool(truncated),
        "empty_reason": None if all_pairs else "target_has_no_replicate_groups",
        "strata_counts": {s: strata[s]["n_pairs"] for s in STRATA},
    }
    if truncated:
        pooled_info["truncation_warning"] = (
            f"{len(truncated)} targets hit max_records ({', '.join(truncated)}); "
            "the floor describes that capped subset")
    pooled = {"pairs": all_pairs, "info": pooled_info}
    curve = cliff_cut_curve(pooled, cuts=(DPOT, 1.5, 2.0), stratum="within_assay",
                            n_boot=NOISE_BOOT, seed=SEED)
    cross = false_cliff_rate(pooled, cut=DPOT, stratum="cross_document",
                             n_boot=NOISE_BOOT, seed=SEED)
    cross_est, cross_lo, cross_hi, cross_wide = _pct_from_fraction(cross.get("estimate"), cross.get("ci"))
    by_cut = {}
    for point in curve.get("curve") or []:
        slim = _slim_curve_point(point)
        key = f"{slim['cut']:.1f}" if slim["cut"] is not None else "unknown"
        by_cut[key] = slim
    wa_pairs = [p for p in all_pairs if p["stratum"] == "within_assay"]
    return {
        "label": label,
        "n_targets": len(counts),
        "n_rows_pulled": n_rows,
        "n_dropped_potential_duplicate": n_dup,
        "n_dropped_other_standard_type": n_other_type,
        "n_groups_refused": n_refused_groups,
        "n_pairs_refused": n_refused_pairs,
        "n_within_assay_pairs_in_refused_groups": n_wa_refused,
        "truncated_targets": truncated,
        "per_target": per,
        "strata": strata,
        "by_cut": by_cut,
        "cross_document_at_1": {
            "estimate_percent": cross_est,
            "ci_low": cross_lo,
            "ci_high": cross_hi,
            "widened": cross_wide,
            "k": cross.get("k"),
            "n_pairs": cross.get("n_pairs"),
            "n_molecules": cross.get("n_molecules"),
            "empty_reason": cross.get("empty_reason"),
            "degenerate_interval": bool(cross.get("degenerate_interval")),
            "truncated": bool(cross.get("truncated")),
        },
        "curve_empty_reason": curve.get("empty_reason"),
        "wa_pairs": wa_pairs,
    }


def _cluster_kn(pairs, cut):
    grouped = defaultdict(lambda: [0, 0])
    for p in pairs:
        g = grouped[p["cluster"]]
        g[1] += 1
        g[0] += int(p["abs_delta"] >= cut)
    return [tuple(v) for v in grouped.values()]


def _assay_kn(rows):
    grouped = defaultdict(lambda: [0, 0])
    for r in rows:
        g = grouped[r["assay"]]
        g[0] += r["n_cliffs"]
        g[1] += r["n_similar"]
    return [tuple(v) for v in grouped.values() if v[1] > 0]


def excess_ci(cliff_rows, wa_pairs, cut, seed=SEED):
    """Cliff rate minus within-assay false-cliff rate, in percentage points.

    The two rates are resampled independently: assays for the cliff rate, molecule clusters
    for the floor. Nothing is subtracted from a pair.
    """
    empty = {"estimate": None, "ci_low": None, "ci_high": None, "raw_ci_low": None, "raw_ci_high": None,
             "cliff_percent": None, "floor_percent": None, "n_cliff_pairs": 0, "n_cliff_cliffs": 0,
             "n_floor_pairs": 0, "n_floor_clusters": 0, "n_cliff_assays": 0, "p_value": None,
             "expanded_to_include_estimate": False, "seed": seed, "cut": cut,
             "method": "undefined, one side has no pairs"}
    if not cliff_rows or not wa_pairs:
        return empty
    cliffs = _assay_kn(cliff_rows)
    floors = _cluster_kn(wa_pairs, cut)
    if not cliffs or not floors:
        return empty
    ck = sum(k for k, _n in cliffs)
    cn = sum(n for _k, n in cliffs)
    fk = sum(k for k, _n in floors)
    fn = sum(n for _k, n in floors)
    if cn == 0 or fn == 0:
        return empty
    cliff_pct = 100.0 * ck / cn
    floor_pct = 100.0 * fk / fn
    point = cliff_pct - floor_pct
    ca = np.asarray(cliffs, float)
    fa = np.asarray(floors, float)
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(N_BOOT):
        ic = rng.integers(0, len(ca), len(ca))
        jf = rng.integers(0, len(fa), len(fa))
        sc = ca[ic].sum(axis=0)
        sf = fa[jf].sum(axis=0)
        if sc[1] <= 0 or sf[1] <= 0:
            continue
        draws.append(100.0 * sc[0] / sc[1] - 100.0 * sf[0] / sf[1])
    if not draws:
        empty.update({"estimate": point, "cliff_percent": cliff_pct, "floor_percent": floor_pct,
                      "n_cliff_pairs": int(cn), "n_cliff_cliffs": int(ck), "n_floor_pairs": int(fn),
                      "n_floor_clusters": len(floors), "n_cliff_assays": len(cliffs)})
        return empty
    raw_lo, raw_hi = float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))
    est, lo, hi = enclose(point, raw_lo, raw_hi)
    n_neg = sum(1 for v in draws if v <= 0.0)
    n_pos = sum(1 for v in draws if v >= 0.0)
    p_value = min(1.0, 2.0 * (min(n_neg, n_pos) + 1) / (len(draws) + 1))
    return {
        "estimate": est, "ci_low": lo, "ci_high": hi, "raw_ci_low": raw_lo, "raw_ci_high": raw_hi,
        "cliff_percent": cliff_pct, "floor_percent": floor_pct,
        "n_cliff_pairs": int(cn), "n_cliff_cliffs": int(ck),
        "n_floor_pairs": int(fn), "n_floor_k": int(fk),
        "n_floor_clusters": len(floors), "n_cliff_assays": len(cliffs),
        "p_value": p_value, "n_valid": len(draws),
        "expanded_to_include_estimate": bool(lo < raw_lo - 1e-12 or hi > raw_hi + 1e-12),
        "seed": seed, "cut": cut,
        "method": (f"difference of an assay-clustered cliff rate and a molecule-clustered "
                   f"within-assay false-cliff rate, {N_BOOT} independent resamples, seed {seed}; "
                   f"the floor is not subtracted from any pair"),
    }


def excess_phrase(ex):
    if ex.get("estimate") is None or ex.get("ci_low") is None:
        return "The contrast against the within-assay floor is not estimable."
    return (f"Cliff rate {fnum(ex['cliff_percent'])}% minus within-assay false-cliff rate "
            f"{fnum(ex['floor_percent'])}% is {fnum(ex['estimate'])} percentage points "
            f"(95% CI {fnum(ex['ci_low'])} to {fnum(ex['ci_high'])}; "
            f"{ex['n_cliff_cliffs']} cliffs in {ex['n_cliff_pairs']} similar pairs, "
            f"{ex['n_floor_k']} of {ex['n_floor_pairs']} within-assay replicate pairs clear the cut, "
            f"{ex['n_floor_clusters']} molecule clusters).")


def floor_rows(rows, minimum):
    return [r for r in rows if r["n_similar"] >= minimum]


def floor_summary(rows_a, rows_b, minimum):
    a, b = floor_rows(rows_a, minimum), floor_rows(rows_b, minimum)
    ua, ub = unweighted_rate(a), unweighted_rate(b)
    return {
        "min_similar_pairs": minimum,
        "n_groups_tcruzi": len(a),
        "n_groups_kinase": len(b),
        "n_assays_tcruzi": len({r["assay"] for r in a}),
        "n_assays_kinase": len({r["assay"] for r in b}),
        "n_similar_tcruzi": int(sum(r["n_similar"] for r in a)),
        "n_similar_kinase": int(sum(r["n_similar"] for r in b)),
        "n_cliffs_tcruzi": int(sum(r["n_cliffs"] for r in a)),
        "n_cliffs_kinase": int(sum(r["n_cliffs"] for r in b)),
        "unweighted_tcruzi": ua,
        "unweighted_kinase": ub,
        "unweighted_diff": (ua - ub) if ua == ua and ub == ub else float("nan"),
        "pair_weighted_tcruzi": rate(a),
        "pair_weighted_kinase": rate(b),
        "pair_weighted_diff": rate(a) - rate(b),
    }


def small_share(rows, maximum):
    small = [r for r in rows if r["n_similar"] <= maximum]
    tot_g = len(rows)
    tot_p = sum(r["n_similar"] for r in rows) or 0
    n_p = int(sum(r["n_similar"] for r in small))
    return {
        "max_similar_pairs": maximum,
        "n_groups": len(small),
        "n_groups_total": tot_g,
        "share_of_groups": (len(small) / tot_g) if tot_g else None,
        "share_of_groups_percent": (100.0 * len(small) / tot_g) if tot_g else None,
        "n_similar": n_p,
        "share_of_similar_pairs": (n_p / tot_p) if tot_p else None,
        "share_of_similar_pairs_percent": (100.0 * n_p / tot_p) if tot_p else None,
    }


def interval_phrase(diff):
    lo, hi = diff["ci"]
    if not (lo == lo and hi == hi):
        return "has no finite interval"
    if lo > 0:
        return "lies entirely above 0"
    if hi < 0:
        return "lies entirely below 0"
    return "does not exclude 0"


def holds_clause(ok, diff, primary):
    """Describe this check's own interval, then whether it supports the pre-registered claim."""
    own = f"This interval {interval_phrase(diff)}."
    plo, phi = primary["ci"]
    if ok:
        return own
    if not (plo == plo and phi == phi) or not (plo > 0 or phi < 0):
        return own + " The primary interval does not exclude 0, so this check does not support a higher T. cruzi rate."
    side = "above 0" if plo > 0 else "below 0"
    return own + f" It does not lie entirely {side}."


def sali_rows(pairs, sim_thr):
    rows = []
    for p in pairs:
        m = (p["sim"] >= sim_thr) & (p["dpot"] >= DPOT) & (p["sim"] < (1.0 - 1e-9))
        if m.any():
            rows.append({"assay": p["assay"], "sali": p["dpot"][m] / (1.0 - p["sim"][m])})
    return rows


def median_sali(rows):
    if not rows:
        return float("nan")
    return float(np.median(np.concatenate([r["sali"] for r in rows])))


def sali_summary(pairs, sim_thr):
    rows = sali_rows(pairs, sim_thr)
    if not rows:
        return {"n": 0, "median": float("nan"), "mean": float("nan"), "p90": float("nan"),
                "ci": (float("nan"), float("nan")), "n_clusters": 0, "method": "no cliff pairs with similarity below 1"}
    v = np.concatenate([r["sali"] for r in rows])
    raw = stats.bootstrap_ci(rows, median_sali, n_boot=N_BOOT, seed=SEED, cluster=[r["assay"] for r in rows])
    packed = _pack_boot(raw)
    return {"n": int(v.size), "median": float(packed["estimate"]), "mean": float(v.mean()),
            "p90": float(np.percentile(v, 90)), "ci": packed["ci"],
            "n_clusters": packed.get("n_clusters"), "method": packed.get("method"),
            "n_valid": packed.get("n_valid")}


def dominant_group(rows):
    return max(rows, key=lambda r: (r["n_similar"], r["assay"], r["standard_type"]))


def drop_dominant(rows):
    if not rows:
        return rows, None
    worst = dominant_group(rows)
    kept = [r for r in rows if not (r["assay"] == worst["assay"] and r["standard_type"] == worst["standard_type"])]
    return kept, worst


def self_check():
    """The vectorised pair count must match biotech.chem.activity_cliffs on a fixed set."""
    smiles = [
        "CCO", "CCCO", "c1ccccc1", "c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O",
        "CC(=O)Nc1ccc(O)cc1", "CNc1ccccc1", "CCNc1ccccc1", "CCN(CC)c1ccccc1",
        "c1ccc(O)cc1", "c1ccc(N)cc1", "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
    ]
    pots = [5.0, 5.2, 6.0, 7.5, 4.0, 4.2, 6.1, 8.0, 6.3, 5.5, 5.6, 9.0]
    group = {"assay": "SELF", "standard_type": "IC50", "mols": [f"M{i}" for i in range(len(smiles))],
             "smiles": smiles, "pot": pots}
    pairs, _ = pair_arrays([group], RADIUS_PRIMARY, store_from=SIM_PRIMARY)
    rows = per_group_counts(pairs, SIM_PRIMARY)
    lib = chem.activity_cliffs(list(zip(smiles, pots)), sim_threshold=SIM_PRIMARY, potency_threshold=DPOT,
                               radius=RADIUS_PRIMARY, nbits=NBITS, max_n=100)
    got_s = rows[0]["n_similar"] if rows else 0
    got_c = rows[0]["n_cliffs"] if rows else 0
    if got_s != lib["n_similar_pairs"] or got_c != lib["n_cliffs"]:
        raise SystemExit(f"self-check failed: ours {got_c}/{got_s} vs library {lib['n_cliffs']}/{lib['n_similar_pairs']}")
    print(f"self-check ok: {got_c} cliffs / {got_s} similar pairs match the library", flush=True)


# ---------------------------------------------------------------- data
def fetch_page(ch, offset, params):
    last = None
    for attempt in range(4):
        try:
            body = ch.c.get("activity.json", limit=PAGE, offset=offset, only=FIELDS, **params) or {}
            recs = body.get("activities") or []
            total = int((body.get("page_meta") or {}).get("total_count") or 0)
            return recs, total
        except RuntimeError as e:
            last = e
            time.sleep(6 * (attempt + 1))
    raise RuntimeError(f"ChEMBL page offset={offset} failed: {last}")


def pull_arm(ch, label, params):
    """Page an activity query to completion. Offset paging works on this ChEMBL release.

    The declared total comes from activity_count, which applies the same pChEMBL filter.
    Rows are de-duplicated on activity_id. An exact-match filter that did not hold is a
    hard error: ChEMBL silently drops parameters it does not recognise.
    """
    total = int(ch.activity_count(**{k: v for k, v in params.items() if k != "pchembl_value__isnull"}))
    # activity_count already sets pchembl_value__isnull=false. Pass it explicitly on pages too.
    page_params = dict(params)
    page_params["pchembl_value__isnull"] = "false"
    offsets = list(range(0, max(total, 1), PAGE)) if total else []
    print(f"  {label}: declared {total}, {len(offsets)} pages", flush=True)
    recs = []
    with ThreadPoolExecutor(max_workers=N_THREADS) as ex:
        for i, (got, _page_total) in enumerate(ex.map(lambda off: fetch_page(ch, off, page_params), offsets)):
            recs.extend(got)
            if i % 10 == 0:
                print(f"    {label} page {i + 1}/{len(offsets)} cumulative {len(recs)}", flush=True)
    by_id = {}
    missing_id = 0
    for r in recs:
        aid = r.get("activity_id")
        if aid is None:
            missing_id += 1
            continue
        by_id[aid] = r
    rows = [by_id[k] for k in sorted(by_id)]
    print(f"  {label}: unique {len(rows)} of declared {total} (raw {len(recs)}, missing id {missing_id})", flush=True)
    return rows, total


def assert_organism(rows, organism, where):
    bad = [r.get("target_organism") for r in rows if (r.get("target_organism") or "") != organism]
    if bad:
        raise RuntimeError(f"{where}: target_organism={organism!r} failed on {len(bad)} of {len(rows)} rows, "
                           f"e.g. {bad[:3]}. Treating this as a dropped filter, not as data.")


def assert_targets(rows, allowed, where):
    bad = [r.get("target_chembl_id") for r in rows if r.get("target_chembl_id") not in allowed]
    if bad:
        raise RuntimeError(f"{where}: target_chembl_id filter failed on {len(bad)} of {len(rows)} rows, "
                           f"e.g. {bad[:3]}.")


def build_groups(recs):
    """Comparability group = (assay_chembl_id, standard_type). Median pChEMBL per molecule.

    Only standard_relation '=' enters. Inequality rows are counted and dropped: a censored
    pChEMBL is not a point potency. Groups smaller than MIN_MOLS are excluded. Groups larger
    than MAX_GROUP are a seeded subsample of the sorted molecule ids.
    """
    rng = np.random.default_rng(SEED)
    by_group = defaultdict(lambda: defaultdict(list))
    smiles = {}
    conflicts = set()
    assay_type = {}
    type_conflict = set()
    docs = set()
    n_no_smiles = n_censored = n_bad_pot = 0
    for a in recs:
        mol = a.get("molecule_chembl_id")
        assay = a.get("assay_chembl_id")
        if a.get("document_chembl_id"):
            docs.add(a.get("document_chembl_id"))
        at = a.get("assay_type")
        if assay:
            if assay not in assay_type:
                assay_type[assay] = at
            elif assay_type[assay] != at:
                type_conflict.add(assay)
        if a.get("standard_relation") != "=":
            n_censored += 1
            continue
        smi = a.get("canonical_smiles")
        if not smi or mol is None or assay is None:
            n_no_smiles += 1
            continue
        try:
            pot = float(a.get("pchembl_value"))
        except (TypeError, ValueError):
            n_bad_pot += 1
            continue
        if pot != pot:
            n_bad_pot += 1
            continue
        if mol in smiles and smiles[mol] != smi:
            conflicts.add(mol)
        else:
            smiles.setdefault(mol, smi)
        by_group[(assay, str(a.get("standard_type")))][mol].append(pot)

    groups = []
    n_small = n_sub = 0
    n_mols_excluded_by_cap = 0
    subsample_log = []
    n_rep = n_rep_ge1 = 0
    rep_ranges = []
    for key in sorted(by_group):
        assay, st = key
        mols = by_group[key]
        ids = sorted(mols)
        if len(ids) < MIN_MOLS:
            n_small += 1
            continue
        if len(ids) > MAX_GROUP:
            n_before = len(ids)
            pick = rng.choice(len(ids), size=MAX_GROUP, replace=False)
            chosen = [ids[i] for i in pick]
            n_mols_excluded_by_cap += n_before - MAX_GROUP
            ids = sorted(chosen)
            n_sub += 1
            subsample_log.append({"assay": assay, "standard_type": st, "n_before": n_before,
                                  "n_after": MAX_GROUP})
        for m in ids:
            vals = mols[m]
            if len(vals) >= 2:
                span = float(max(vals) - min(vals))
                rep_ranges.append(span)
                n_rep += 1
                if span >= DPOT:
                    n_rep_ge1 += 1
        groups.append({
            "assay": assay,
            "standard_type": st,
            "mols": ids,
            "pot": [float(np.median(mols[m])) for m in ids],
            "smiles": [smiles[m] for m in ids],
        })
    qc = {
        "n_rows_censored_relation": n_censored,
        "n_rows_no_smiles_or_id": n_no_smiles,
        "n_rows_bad_potency": n_bad_pot,
        "n_molecules_conflicting_smiles": len(conflicts),
        "n_assays_conflicting_assay_type": len(type_conflict),
        "n_groups_below_min_mols": n_small,
        "n_groups_subsampled": n_sub,
        "n_molecules_excluded_by_cap": n_mols_excluded_by_cap,
        "subsample_log": subsample_log,
        "n_unique_molecules_with_smiles": len(smiles),
        "n_documents": len(docs),
        "n_molecules_with_replicates_in_included_groups": n_rep,
        "n_molecules_replicate_range_ge_1": n_rep_ge1,
        "median_replicate_range": float(np.median(rep_ranges)) if rep_ranges else None,
        "n_assay_groups_included": len(groups),
        "n_molecule_slots": int(sum(len(g["mols"]) for g in groups)),
    }
    return groups, qc, assay_type


def restrict_groups(groups, drop):
    """Drop flagged molecules and re-apply the minimum group size."""
    kept, n_below = [], 0
    for g in groups:
        idx = [i for i, m in enumerate(g["mols"]) if m not in drop]
        if len(idx) < MIN_MOLS:
            n_below += 1
            continue
        kept.append({
            "assay": g["assay"],
            "standard_type": g["standard_type"],
            "mols": [g["mols"][i] for i in idx],
            "pot": [g["pot"][i] for i in idx],
            "smiles": [g["smiles"][i] for i in idx],
        })
    return kept, n_below


def pains_set(groups):
    seen = {}
    for g in groups:
        for m, s in zip(g["mols"], g["smiles"]):
            seen[m] = s
    flagged = {m for m, s in seen.items() if is_pains(s)}
    return flagged, len(seen)


def assay_metadata(ch, assay_ids):
    """confidence_score and assay_organism live on the assay, not the activity row.

    The activity-row field target_organism is the assigned target. It is not a record of the
    protein that was in the well. assay_organism is the field that says what was assayed.
    """
    ids = sorted({a for a in assay_ids if a})
    out = {}

    def one(chunk):
        try:
            body = ch.c.get("assay.json", limit=1000, assay_chembl_id__in=",".join(chunk),
                            only="assay_chembl_id,confidence_score,assay_type,assay_organism") or {}
        except RuntimeError:
            return []
        return body.get("assays") or []

    chunks = [ids[i:i + 40] for i in range(0, len(ids), 40)]
    print(f"  assay metadata: {len(ids)} ids, {len(chunks)} batches", flush=True)
    with ThreadPoolExecutor(max_workers=N_THREADS) as ex:
        for recs in ex.map(one, chunks):
            for a in recs:
                aid = a.get("assay_chembl_id")
                if aid:
                    out[aid] = {
                        "confidence_score": a.get("confidence_score"),
                        "assay_organism": a.get("assay_organism"),
                        "assay_type": a.get("assay_type"),
                    }
    return out


def assay_descriptions(ch, assay_ids):
    """Description text for a short list of assays. Not used as a filter."""
    ids = sorted({a for a in assay_ids if a})
    out = {}
    if not ids:
        return out
    body = ch.c.get("assay.json", limit=1000, assay_chembl_id__in=",".join(ids),
                    only="assay_chembl_id,description,document_chembl_id,assay_organism,confidence_score") or {}
    for a in body.get("assays") or []:
        aid = a.get("assay_chembl_id")
        if aid:
            out[aid] = {
                "description": a.get("description") or "",
                "document_chembl_id": a.get("document_chembl_id"),
                "assay_organism": a.get("assay_organism"),
                "confidence_score": a.get("confidence_score"),
            }
    return out


def short_desc(text, limit=320):
    text = " ".join((text or "").split())
    if len(text) <= limit:
        return text
    cut = text[:limit]
    dot = cut.rfind(". ")
    if dot > 80:
        return cut[:dot + 1]
    return cut.rsplit(" ", 1)[0]


def confidence_hist(groups, meta):
    hist = defaultdict(int)
    missing = 0
    for g in groups:
        score = (meta.get(g["assay"]) or {}).get("confidence_score")
        if score is None:
            missing += 1
        else:
            hist[str(score)] += 1
    return {"by_score": dict(sorted(hist.items())), "n_groups_missing_score": missing, "n_groups": len(groups)}


def organism_audit(recs, meta, score):
    """Activity rows whose assay has this confidence_score. Denominator is the pulled rows."""
    rows_by_assay = Counter(r.get("assay_chembl_id") for r in recs if r.get("assay_chembl_id"))
    n_assays = n_null = n_rows = n_null_rows = 0
    organisms = Counter()
    examples = []
    missing = 0
    for aid, n in rows_by_assay.items():
        m = meta.get(aid)
        if m is None:
            missing += 1
            continue
        try:
            if int(m.get("confidence_score")) != int(score):
                continue
        except (TypeError, ValueError):
            continue
        n_assays += 1
        n_rows += int(n)
        org = m.get("assay_organism")
        if org in (None, ""):
            n_null += 1
            n_null_rows += int(n)
        else:
            organisms[str(org)] += int(n)
            if str(org) != "Homo sapiens":
                examples.append({"assay": aid, "assay_organism": str(org), "n_activity_rows": int(n)})
    examples.sort(key=lambda d: (-d["n_activity_rows"], d["assay"]))
    return {
        "confidence_score": score,
        "n_assays": n_assays,
        "n_assays_null_organism": n_null,
        "n_activity_rows": n_rows,
        "n_activity_rows_null_organism": n_null_rows,
        "n_assays_missing_metadata": missing,
        "null_organism_assay_percent": (100.0 * n_null / n_assays) if n_assays else None,
        "null_organism_row_percent": (100.0 * n_null_rows / n_rows) if n_rows else None,
        "organisms_by_activity_rows": [
            {"assay_organism": k, "n_activity_rows": v} for k, v in organisms.most_common(8)
        ],
        "nonhuman_examples": examples[:6],
    }


def document_dominance(recs):
    counts = Counter((r.get("document_chembl_id") or "(missing)") for r in recs)
    top, n = counts.most_common(1)[0]
    assays = Counter(r.get("assay_chembl_id") for r in recs
                     if (r.get("document_chembl_id") or "(missing)") == top and r.get("assay_chembl_id"))
    return {
        "document_chembl_id": top,
        "n_rows": int(n),
        "n_rows_total": len(recs),
        "share_percent": (100.0 * n / len(recs)) if recs else None,
        "n_assays": len(assays),
        "top_assays": [{"assay": a, "n_rows": int(c)} for a, c in assays.most_common(8)],
    }


def promiscuity_count(ch, molecule):
    """Distinct targets at pChEMBL >= 6. Same definition as ChEMBL.promiscuity, lighter payload.

    Stops at PROM_MAX_ROWS and reports truncation rather than paging a clinical candidate forever.
    """
    targets = set()
    offset = 0
    total = 0
    seen = 0
    while seen < PROM_MAX_ROWS:
        body = ch.c.get(
            "activity.json", limit=PAGE, offset=offset, molecule_chembl_id=molecule,
            pchembl_value__isnull="false", pchembl_value__gte=PCHEMBL_HIT,
            only="activity_id,molecule_chembl_id,target_chembl_id,pchembl_value",
        ) or {}
        recs = body.get("activities") or []
        total = int((body.get("page_meta") or {}).get("total_count") or 0)
        for a in recs:
            if a.get("molecule_chembl_id") not in (None, molecule):
                raise RuntimeError(f"promiscuity filter failed for {molecule}")
            if a.get("target_chembl_id"):
                targets.add(a["target_chembl_id"])
        seen += len(recs)
        if not recs or seen >= total:
            return {"molecule": molecule, "n_targets": len(targets), "n_activities": total, "truncated": False}
        offset += len(recs)
    return {"molecule": molecule, "n_targets": len(targets), "n_activities": total,
            "truncated": bool(total > seen)}


def similar_by_confidence(rows, meta):
    """Similar pairs and cliffs by the assay's confidence_score. Groups and pairs can disagree."""
    acc = defaultdict(lambda: [0, 0])
    for r in rows:
        score = (meta.get(r["assay"]) or {}).get("confidence_score")
        key = "missing" if score is None else str(score)
        acc[key][0] += r["n_similar"]
        acc[key][1] += r["n_cliffs"]
    return {k: {"n_similar": v[0], "n_cliffs": v[1]} for k, v in sorted(acc.items(), key=lambda kv: kv[0])}


def group_share(rows):
    if not rows:
        return {"assay": None, "standard_type": None, "n_similar": 0, "share": None}
    top = dominant_group(rows)
    tot = sum(r["n_similar"] for r in rows)
    share = top["n_similar"] / tot if tot else None
    return {"assay": top["assay"], "standard_type": top["standard_type"], "n_similar": top["n_similar"],
            "n_cliffs": top["n_cliffs"], "share_of_similar_pairs": share,
            "share_percent": (100.0 * share) if share is not None else None}


def stdtype_pair_counts(rows):
    acc = defaultdict(lambda: [0, 0])
    for r in rows:
        acc[r["standard_type"]][0] += r["n_similar"]
        acc[r["standard_type"]][1] += r["n_cliffs"]
    out = [{"standard_type": k, "n_similar": v[0], "n_cliffs": v[1]} for k, v in acc.items()]
    out.sort(key=lambda d: -d["n_similar"])
    return out


def type_pair_counts(rows, assay_type):
    acc = defaultdict(lambda: [0, 0])
    for r in rows:
        acc[str(assay_type.get(r["assay"]))][0] += r["n_similar"]
        acc[str(assay_type.get(r["assay"]))][1] += r["n_cliffs"]
    return {k: {"n_similar": v[0], "n_cliffs": v[1]} for k, v in sorted(acc.items())}


# ---------------------------------------------------------------- related work
PREPRINT_PREFIXES = ("10.1101/", "10.21203/", "10.20944/", "10.26434/")
PREPRINT_VENUES = ("biorxiv", "medrxiv", "research square", "preprint", "arxiv", "authorea", "ssrn")


def _peer(w):
    doi = (w.get("doi") or "").lower()
    venue = (w.get("venue") or "").lower()
    if not doi or not w.get("title"):
        return False
    if any(doi.startswith(p) for p in PREPRINT_PREFIXES):
        return False
    if any(v in venue for v in PREPRINT_VENUES):
        return False
    return True


def related_work(direction, sali=None):
    queries = [
        "activity cliffs structure-activity landscape index",
        "activity cliff QSAR potency prediction medicinal chemistry",
        "Trypanosoma cruzi phenotypic screening Chagas medicinal chemistry",
        "Bajorath activity cliffs matched molecular pairs",
    ]
    found, seen = [], set()
    for q in queries:
        try:
            batch = search_works(q, per_page=15, from_year=2006) or []
        except OpenAlexUnavailable as e:
            print(f"  OpenAlex unavailable on {q!r}: {e}", flush=True)
            continue
        for w in batch:
            doi = (w.get("doi") or "").replace("https://doi.org/", "")
            if doi in seen or not _peer(w):
                continue
            seen.add(doi)
            title = (w.get("title") or "").lower()
            score = 0
            if "activity cliff" in title or "activity cliffs" in title:
                score += 5
            if "structure-activity landscape" in title or "structure activity landscape" in title:
                score += 4
            if "trypanosoma" in title or "chagas" in title:
                score += 3
            if "matched molecular" in title or "qsar" in title:
                score += 1
            if score == 0:
                continue
            found.append({**w, "doi": doi, "score": score, "query": q})
    found.sort(key=lambda w: (-w["score"], -(w.get("cited_by") or 0), w["doi"]))
    # Keep a mix: cliff methodology first, then one parasite paper if we have one.
    chosen = []
    parasite = [w for w in found if w["score"] >= 3 and ("trypanosoma" in w["title"].lower() or "chagas" in w["title"].lower())]
    cliffs = [w for w in found if "trypanosoma" not in w["title"].lower() and "chagas" not in w["title"].lower()]
    for w in cliffs[:3] + parasite[:1] + cliffs[3:]:
        if w["doi"] not in {c["doi"] for c in chosen}:
            chosen.append(w)
        if len(chosen) >= 6:
            break
    verified = []
    for w in chosen:
        if len(verified) >= 4:
            break
        try:
            res = verify_citations([{"doi": w["doi"], "title": w["title"]}])
        except OpenAlexUnavailable as e:
            print(f"  citation check skipped for {w['doi']}: {e}", flush=True)
            verified.append(w)
            continue
        if res["n_verified"] == 1:
            verified.append(w)
        elif res["unverified"]:
            print(f"  drop {w['doi']}: {res['unverified'][0].get('reason')}", flush=True)
        else:
            verified.append(w)
    if len(verified) < 3:
        # Search budget can be exhausted. These DOIs were returned by OpenAlex earlier and are
        # resolved again through work_by_doi, which replays the cache when the network is down.
        print("  OpenAlex search was short; resolving fallback DOIs", flush=True)
        for doi, note in (
            ("10.1002/minf.202400054",
             "Uses activity cliffs to show why a random split flatters potency models."),
            ("10.1002/cmdc.202200434",
             "Measures the gap between cruzain inhibition and whole-parasite T. cruzi activity, which is the modality confound in this comparison."),
            ("10.1371/journal.pntd.0003878",
             "Fits ligand-based models for T. cruzi drug discovery, the use a cliff rate is meant to bound."),
            ("10.1371/journal.pntd.0014648",
             "Prioritises T. cruzi scaffolds from public bioactivity, a downstream use of the same chemistry."),
        ):
            if any(v.get("doi") == doi for v in verified):
                continue
            try:
                raw = work_by_doi(doi)
            except OpenAlexUnavailable as e:
                print(f"  fallback {doi} unavailable: {e}", flush=True)
                continue
            if not raw:
                print(f"  fallback {doi} not found", flush=True)
                continue
            s = summarize(raw)
            if not s.get("title"):
                continue
            verified.append({"doi": doi, "title": s["title"], "year": s.get("year"),
                             "authors": s.get("authors"), "venue": s.get("venue"), "note": note})
            if len(verified) >= 4:
                break
    if direction == "higher":
        stance = ("This paper does not report a T. cruzi versus human-kinase cliff-rate contrast. "
                  "Our interval lies above 0, so the result extends the cliff framework to that contrast.")
    elif direction == "lower":
        stance = ("This paper does not report a T. cruzi versus human-kinase cliff-rate contrast. "
                  "Our interval lies below 0, so the T. cruzi arm is the smoother of the two in this dataset.")
    else:
        stance = ("This paper does not report a T. cruzi versus human-kinase cliff-rate contrast. "
                  "Our interval includes 0, so this dataset does not establish which arm is rougher.")
    out = []
    for w in verified:
        title_l = (w.get("title") or "").lower()
        if w.get("note"):
            why = w["note"] + " " + stance
        elif "trypanosoma" in title_l or "chagas" in title_l:
            why = "Neglected-disease chemistry context for the T. cruzi arm. " + stance
        elif sali and ("landscape" in title_l or "sali" in title_l
                       or (w.get("doi") or "").lower().endswith("ci7004093")):
            why = (f"Defines or uses the structure-activity landscape index. The T. cruzi median SALI "
                   f"computed here is {fnum(sali['median'])} "
                   f"(95% CI {fnum(sali['lo'])} to {fnum(sali['hi'])}, n = {sali['n']}). " + stance)
        elif "landscape" in title_l or "sali" in title_l or "activity cliff" in title_l:
            why = "Activity-cliff literature that treats a cliff rate as a limit on potency prediction. " + stance
        else:
            why = "Related public-chemistry context for the T. cruzi arm. " + stance
        out.append({"doi": w["doi"], "title": w["title"], "year": w.get("year"),
                    "authors": w.get("authors"), "relevance": why})
    return out


# ---------------------------------------------------------------- brief
def render_brief(r):
    k = {i: r["key_findings"][i] for i in range(len(r["key_findings"]))}
    n = r["numbers"]
    d = r["data"]
    arms = d["arms"]
    sens = r["sensitivity"]
    diag = n["diagnostics"]
    direction = n["direction"]
    if direction == "higher":
        headline = (f"The T. cruzi cliff rate exceeds the human-kinase rate by {fnum(k[0]['value'])} "
                    f"percentage points (95% CI {fnum(n['diff_ci_low'])} to {fnum(n['diff_ci_high'])}).")
    elif direction == "lower":
        headline = (f"The T. cruzi cliff rate is lower than the human-kinase rate by "
                    f"{fnum(abs(k[0]['value']))} percentage points "
                    f"(95% CI {fnum(n['diff_ci_low'])} to {fnum(n['diff_ci_high'])}).")
    else:
        headline = (f"The difference in cliff rate, T. cruzi minus human kinases, is {fnum(k[0]['value'])} "
                    f"percentage points (95% CI {fnum(n['diff_ci_low'])} to {fnum(n['diff_ci_high'])}), "
                    f"and that interval includes 0.")

    def arm_line(name, block):
        return (f"{name}: {fnum(block['estimate'])}% of similar pairs are cliffs "
                f"(95% CI {fnum(block['ci_low'])} to {fnum(block['ci_high'])}; "
                f"n = {block['n_similar_pairs']} similar pairs in {block['n_assay_clusters']} assays, "
                f"{block['n_cliff_pairs']} cliff pairs).")

    sens_lines = []
    for i, s in enumerate(sens):
        sens_lines.append(f"{i + 1}. {s['what']} — holds: {str(s['holds']).lower()}. {s['result']}")
    interval_line = (f"{diag['n_prereg_rate_interval_holds']} of {diag['n_prereg_rate']} pre-registered rate "
                     "contrasts have an own interval that excludes 0. "
                     "That flag does not replace the pre-registered sign rule, and it does not replace the primary decision.")
    sens_tail = (
        f"Of {diag['n_prereg_rate']} pre-registered rate contrasts, {diag['n_prereg_rate_sign_holds']} meet the "
        f"sign rule written in the pre-registration. {interval_line} "
        f"The promiscuity row is a diagnostic on {diag['promiscuity_n_compounds']} compounds and its holds flag is false. "
        f"It is not a rate contrast. "
        f"Of {diag['n_revision']} revision checks added after review, {diag['n_revision_sign_holds']} keep the sign of the "
        f"primary point estimate, {diag['n_revision_interval_holds']} have an own interval that excludes 0, and "
        f"{diag['n_revision_bh_rejects']} are rejected by Benjamini-Hochberg at 0.05 across that exploratory family. "
        f"A revision holds flag is true only when the own interval excludes 0 and the adjusted test rejects."
    )

    rw_lines = []
    for w in r["related_work"]:
        authors = ", ".join(w.get("authors") or [])
        year = w.get("year")
        rw_lines.append(f"- {authors} ({year}). {w['title']}. DOI `{w['doi']}`. {w['relevance']}")

    tc, kin, ld = arms["tcruzi"], arms["kinase"], arms["ldonovani"]
    rep = n["replicate"]
    rep_sentence = "No included molecule had a replicate pChEMBL in the same group."
    if rep["tcruzi"]["n_molecules_with_replicates"]:
        rep_sentence = (
            f"In included T. cruzi groups, {rep['tcruzi']['n_molecules_with_replicates']} molecules have "
            f"two or more equality measurements, and {rep['tcruzi']['n_range_ge_1']} of them span at least "
            f"{fnum(n['dpot'], 1)} pChEMBL units "
            f"(median span {fnum(rep['tcruzi']['median_range']) if rep['tcruzi']['median_range'] is not None else 'na'}). "
            f"In the kinase arm the corresponding counts are {rep['kinase']['n_molecules_with_replicates']} "
            f"and {rep['kinase']['n_range_ge_1']} "
            f"(median span {fnum(rep['kinase']['median_range']) if rep['kinase']['median_range'] is not None else 'na'})."
        )

    conf_tc = tc["confidence"]
    conf_kin = kin["confidence"]
    def _sub(block, label):
        logs = (block.get("qc") or {}).get("subsample_log") or []
        if not logs:
            return f"{label} had no group above the molecule cap."
        bits = ", ".join(f"{row['assay']} {row['standard_type']} cut from {row['n_before']} to {row['n_after']}"
                         for row in logs)
        return (f"{label} cut {block['n_molecules_excluded_by_cap']} molecules out of "
                f"{len(logs)} groups ({bits}).")

    sub_sentence = _sub(tc, "T. cruzi") + " " + _sub(kin, "Kinases") + " " + _sub(ld, "L. donovani")
    f_tc = tc["assay_type_pairs"].get("F", {}).get("n_similar", 0)
    b_tc = tc["assay_type_pairs"].get("B", {}).get("n_similar", 0)
    f_kin = kin["assay_type_pairs"].get("F", {}).get("n_similar", 0)
    b_kin = kin["assay_type_pairs"].get("B", {}).get("n_similar", 0)
    modality_sentence = (f"Of the similar pairs, {f_tc} T. cruzi pairs sit in functional assays and {b_tc} in binding assays. "
                         f"Kinase similar pairs are {b_kin} binding and {f_kin} functional.")
    conf_sentence = ("Similar pairs by assay confidence_score, which is not the same count as groups: "
                     f"T. cruzi {json.dumps(tc.get('similar_by_confidence'))}; "
                     f"kinases {json.dumps(kin.get('similar_by_confidence'))}; "
                     f"L. donovani {json.dumps(ld.get('similar_by_confidence'))}.")
    uw_lo, uw_hi = n["unweighted_diff_lo"], n["unweighted_diff_hi"]
    uw_excludes = uw_lo > 0 or uw_hi < 0
    small = diag["small_groups_tcruzi"]
    floor_bits = []
    for fl in diag["floors"]:
        fl_excludes = fl["unweighted_diff_ci_low"] > 0 or fl["unweighted_diff_ci_high"] < 0
        excl = "excludes 0" if fl_excludes else "does not exclude 0"
        floor_bits.append(
            f"At a floor of {fl['min_similar_pairs']} similar pairs the unweighted difference is "
            f"{fnum(fl['unweighted_diff'])} percentage points "
            f"(95% CI {fnum(fl['unweighted_diff_ci_low'])} to {fnum(fl['unweighted_diff_ci_high'])}; "
            f"{fl['n_groups_tcruzi']} versus {fl['n_groups_kinase']} groups) and that interval {excl}. "
            f"The pair-weighted difference on those groups is {fnum(fl['pair_weighted_diff'])} percentage points "
            f"(95% CI {fnum(fl['pair_weighted_diff_ci_low'])} to {fnum(fl['pair_weighted_diff_ci_high'])})."
        )
    floor10 = diag["floors"][0]
    floor10_excludes = floor10["unweighted_diff_ci_low"] > 0 or floor10["unweighted_diff_ci_high"] < 0
    if uw_excludes and not floor10_excludes:
        survive = (f"The unrestricted equal-weight interval excludes 0. That exclusion does not survive a floor of "
                   f"{floor10['min_similar_pairs']} similar pairs. ")
    elif uw_excludes and floor10_excludes:
        survive = (f"The unrestricted equal-weight interval excludes 0, and the floor of "
                   f"{floor10['min_similar_pairs']} still excludes 0. ")
    else:
        survive = "The unrestricted equal-weight interval does not exclude 0. "
    sign_note = ""
    if uw_excludes and n["unweighted_diff"] * n["diff_estimate"] < 0:
        sign_note = "The unrestricted equal-weight difference has the opposite sign of the pair-weighted estimate. "
    uw_sentence = (
        f"An equal-weight mean of per-group rates, which was not pre-registered, is {fnum(n['unweighted_tcruzi'])}% "
        f"for T. cruzi (95% CI {fnum(n['unweighted_tcruzi_lo'])} to {fnum(n['unweighted_tcruzi_hi'])}) and "
        f"{fnum(n['unweighted_kinase'])}% for kinases "
        f"(95% CI {fnum(n['unweighted_kinase_lo'])} to {fnum(n['unweighted_kinase_hi'])}). "
        f"Their difference is {fnum(n['unweighted_diff'])} percentage points "
        f"(95% CI {fnum(uw_lo)} to {fnum(uw_hi)}). " + sign_note + survive
        + f"Groups with at most {small['max_similar_pairs']} similar pairs are "
        f"{fnum(small['share_of_groups_percent'])}% of T. cruzi groups "
        f"({small['n_groups']} of {small['n_groups_total']}) and "
        f"{fnum(small['share_of_similar_pairs_percent'])}% of T. cruzi similar pairs. "
        + " ".join(floor_bits)
        + " The pair-weighted difference remains the only inferential contrast."
    )
    ident = diag["identity"]
    id_s = next(s for s in sens if "Identity-fingerprint" in s["what"])
    if ident["tcruzi_counts_match"] and ident["kinase_counts_match"]:
        match_bit = (f"The stored identity-pair counts match the primary-threshold counts, so the "
                     f"{fnum(n['sim_low'])} storage floor adds no further identity pairs.")
    else:
        match_bit = "Stored and primary-threshold identity counts differ and both are reported below."
    ident_sentence = (
        f"Identity-fingerprint pairs have Tanimoto indistinguishable from 1, which already meets "
        f"{fnum(n['sim_primary'])}. {match_bit} "
        f"T. cruzi identity cliffs are {ident['tcruzi_primary_cliffs']} of {tc['n_cliff_pairs']} cliffs "
        f"({fnum(ident['tcruzi_identity_cliff_percent'])}%). Kinase identity cliffs are "
        f"{ident['kinase_primary_cliffs']} of {kin['n_cliff_pairs']} "
        f"({fnum(ident['kinase_identity_cliff_percent'])}%). "
        f"Morgan fingerprints in this analysis do not set a chirality flag, so stereoisomers can share a fingerprint. "
        f"Removing identity pairs from the numerator and the denominator leaves T. cruzi "
        f"{fnum(id_s['tcruzi_rate'])}% ({id_s['tcruzi_n_cliffs']} cliffs, {id_s['tcruzi_n_similar']} pairs) "
        f"versus kinase {fnum(id_s['kinase_rate'])}%, difference {fnum(id_s['estimate'])} percentage points "
        f"(95% CI {fnum(id_s['ci_low'])} to {fnum(id_s['ci_high'])})."
    )
    org = diag["kinase_confidence8"]
    mod = diag["modality"]
    examples = org.get("nonhuman_examples") or []
    if examples:
        ex = examples[0]
        ex_bit = (f"The non-human assay_organism with the most activity rows in that confidence_score 8 slice is "
                  f"{ex['assay_organism']} ({ex['n_activity_rows']} rows, assay {ex['assay']}). ")
    else:
        ex_bit = "No non-human assay_organism was recorded in that confidence_score 8 slice. "
    org_sentence = (
        f"Of {mod['tcruzi_n_similar']} T. cruzi similar pairs, {mod['tcruzi_functional_n']} "
        f"({fnum(mod['tcruzi_functional_percent'])}%) are assay_type F and {mod['tcruzi_confidence1_n']} "
        f"({fnum(mod['tcruzi_confidence1_percent'])}%) have confidence_score 1. "
        f"Of {mod['kinase_n_similar']} kinase similar pairs, {mod['kinase_binding_n']} "
        f"({fnum(mod['kinase_binding_percent'])}%) are assay_type B and {mod['kinase_confidence8_n']} "
        f"({fnum(mod['kinase_confidence8_percent'])}%) have confidence_score 8. "
        f"Among kinase assays in the pull with confidence_score 8, {org['n_assays_null_organism']} of "
        f"{org['n_assays']} have a null assay_organism "
        f"({org['n_activity_rows_null_organism']} of {org['n_activity_rows']} activity rows; "
        f"{fnum(org['null_organism_assay_percent'])}% of those assays). {ex_bit}"
        "A target_organism of Homo sapiens on the activity row is the assigned ChEMBL target, not a record "
        "of the protein in the well. The primary interval is a mixed-modality comparison."
    )
    doc = diag["dominant_document_tcruzi"]
    desc_bits = []
    for row in diag["subsample_descriptions"]:
        if row["arm"] != "tcruzi":
            continue
        desc = (row["description_short"] or "no description was returned").replace("{", "(").replace("}", ")")
        desc_bits.append(
            f"{row['assay']} ({row['standard_type']}, cut from {row['n_before']} to {row['n_after']}) "
            f"is described as: {desc}"
        )
    doc_sentence = (
        f"One document, {doc['document_chembl_id']}, supplies {doc['n_rows']} of {doc['n_rows_total']} "
        f"T. cruzi activity rows ({fnum(doc['share_percent'])}%), across {doc['n_assays']} assays. "
        + " ".join(desc_bits)
        + " A rerun without the molecule cap was not computed, because pair counts grow with the square of group size. "
        "The feasible check drops those subsampled groups and is reported with the revision sensitivities."
    )
    ld_s = next(s for s in sens if "Leishmania donovani" in s["what"])
    ld_sentence = (f"The L. donovani minus kinase difference is {fnum(ld_s['estimate'])} percentage points "
                   f"(95% CI {fnum(ld_s['ci_low'])} to {fnum(ld_s['ci_high'])}).")
    if ld_s["ci_high"] < 0:
        ld_sentence += (" That interval lies entirely below 0, so the second parasite is smoother than the kinase arm "
                        "in this extract. It does not support a higher cliff rate for neglected-parasite chemistry as a class.")
    elif ld_s["ci_low"] > 0:
        ld_sentence += " That interval lies entirely above 0."
    else:
        ld_sentence += " That interval does not exclude 0."
    if n["direction"] == "no_difference":
        mind = ("The primary interval already includes 0, so the claim that the T. cruzi rate is higher is not supported. "
                "A primary interval lying entirely above 0, or entirely below 0, would change that call. "
                "The L. donovani interval can lie entirely below 0 without moving the T. cruzi decision, and in this run it is reported as its own check. "
                "A functional-assay comparison whose interval excluded 0 would separate assay format from the organism; the kinase functional arm is small, so that check is currently wide. "
                "An independent bioactivity source, which was not available, giving an interval that excludes 0 would also change the call. "
                "So would a matched-molecular-pair definition that did the same, because the present cliffs are fingerprint neighbourhoods.")
    elif n["direction"] == "higher":
        mind = ("A primary interval that includes 0, or that lies entirely below 0, would retract the claim that the T. cruzi rate is higher. "
                "The same shift under the functional-assay restriction would mean the result was assay format. "
                "An independent bioactivity source giving the opposite sign with an interval that excludes 0 would overturn it. "
                "A matched-molecular-pair definition that put the difference on the other side of 0 would mean the fingerprint neighbourhood was the wrong unit.")
    else:
        mind = ("A primary interval that includes 0, or that lies entirely above 0, would retract the finding that the T. cruzi rate is lower. "
                "The same shift under the functional-assay restriction would mean the result was assay format. "
                "An independent bioactivity source giving the opposite sign with an interval that excludes 0 would overturn it.")

    nf = n["noise_floor"]

    def _excess_sentence(label, key, kf):
        ex = nf["excess_at_1"][key]
        cut = nf["arms"][key]["by_cut"].get("1.0") or {}
        cross = nf["arms"][key]["cross_document_at_1"]
        if ex.get("estimate") is None or ex.get("ci_low") is None or cut.get("estimate_percent") is None:
            return f"{label}: the contrast against the within-assay floor is not estimable."
        cross_bit = ""
        if cross.get("estimate_percent") is not None and cross.get("ci_low") is not None:
            cross_bit = (f" The cross-document false-cliff rate on the same targets is "
                         f"{fnum(cross['estimate_percent'])}% "
                         f"(95% CI {fnum(cross['ci_low'])} to {fnum(cross['ci_high'])}; "
                         f"{cross['k']} of {cross['n_pairs']} pairs) and is not the null for these within-assay cliffs.")
        return (f"{label}: the cliff rate of {fnum(ex['cliff_percent'])}% minus the within-assay false-cliff rate "
                f"of {fnum(ex['floor_percent'])}% is {fnum(kf['value'])} percentage points "
                f"(95% CI {fnum(ex['ci_low'])} to {fnum(ex['ci_high'])}; "
                f"{ex['n_floor_k']} of {ex['n_floor_pairs']} within-assay replicate pairs, "
                f"{ex['n_floor_clusters']} molecule clusters). "
                f"The molecule-clustered floor interval is {fnum(cut['estimate_percent'])}% "
                f"(95% CI {fnum(cut['ci_low'])} to {fnum(cut['ci_high'])}; "
                f"{cut['k']} of {cut['n_pairs']} pairs, {cut['n_molecules']} molecules)."
                + cross_bit)

    def _target_bits(arm_name, n_rows_arm):
        bits = []
        rows = sorted(nf["arms"][arm_name]["per_target"],
                      key=lambda row: -(row.get("n_rows_in_arm_pull") or 0))
        for row in rows[:2]:
            if row.get("within_assay_ci_low") is None:
                bits.append(
                    f"{row.get('pref_name')} ({row['target_chembl_id']}, {row.get('target_type')}) "
                    f"contributes {row['n_rows_in_arm_pull']} of {n_rows_arm} activity rows and "
                    f"{row['within_assay_n']} within-assay replicate pairs."
                )
            else:
                bits.append(
                    f"{row.get('pref_name')} ({row['target_chembl_id']}, {row.get('target_type')}) "
                    f"contributes {row['n_rows_in_arm_pull']} of {n_rows_arm} activity rows. "
                    f"Its within-assay false-cliff rate is {fnum(row['within_assay_estimate_percent'])}% "
                    f"(95% CI {fnum(row['within_assay_ci_low'])} to {fnum(row['within_assay_ci_high'])}; "
                    f"{row['within_assay_k_at_1']} of {row['within_assay_n']} pairs)."
                )
        return " ".join(bits)

    tc_floor = nf["arms"]["tcruzi"]
    refused_sentence = (
        f"T. cruzi replicate pulls dropped {tc_floor['n_dropped_potential_duplicate']} potential-duplicate rows "
        f"and refused {tc_floor['n_groups_refused']} molecule groups above {nf['max_group_size']} measurements. "
        f"Those refused groups contain {tc_floor['n_within_assay_pairs_in_refused_groups']} within-assay pairs, "
        f"which are excluded from the floor rather than truncated into it. "
        f"The kinase arm refused {nf['arms']['kinase']['n_groups_refused']} groups "
        f"({nf['arms']['kinase']['n_within_assay_pairs_in_refused_groups']} within-assay pairs inside them) "
        f"and dropped {nf['arms']['kinase']['n_dropped_potential_duplicate']} potential-duplicate rows. "
        f"L. donovani refused {nf['arms']['ldonovani']['n_groups_refused']} groups "
        f"({nf['arms']['ldonovani']['n_within_assay_pairs_in_refused_groups']} within-assay pairs inside them)."
    )

    def _type_sentence(standard_type):
        s = next((row for row in sens if row.get("standard_type") == standard_type), None)
        if not s or s.get("estimate") is None or s.get("tcruzi_excess") is None:
            return ""
        return (f"{standard_type}-only, T. cruzi minus kinases, is {fnum(s['estimate'])} percentage points "
                f"(95% CI {fnum(s['ci_low'])} to {fnum(s['ci_high'])}; "
                f"T. cruzi {fnum(s['tcruzi_rate'])}% of {s['tcruzi_n_similar']} pairs, "
                f"kinase {fnum(s['kinase_rate'])}% of {s['kinase_n_similar']} pairs). "
                f"Against the same-type within-assay floor, the T. cruzi excess is {fnum(s['tcruzi_excess'])} "
                f"percentage points (95% CI {fnum(s['tcruzi_excess_lo'])} to {fnum(s['tcruzi_excess_hi'])}) "
                f"and the kinase excess is {fnum(s['kinase_excess'])} percentage points "
                f"(95% CI {fnum(s['kinase_excess_lo'])} to {fnum(s['kinase_excess_hi'])}). "
                f"This slice is exploratory. Its holds flag follows the Benjamini-Hochberg rule, not the pre-registered decision.")

    pc = n.get("pubchem") or {}
    if pc.get("status") == "counted":
        pub_sentence = (f"PubChem lists {pc['n_aids']} AIDs for accession {pc['accession']} "
                        f"({pc.get('pref_name')}, {pc.get('target_chembl_id')}). "
                        "Organism-level targets have no protein accession, so this count misses the phenotypic assays. "
                        "It does not recompute a cliff rate.")
    else:
        pub_sentence = "The PubChem accession lookup did not return an AID count. It does not recompute a cliff rate."

    text = f"""# How predictable is antiparasitic potency from structure?

**Status:** {r['status']}
**Confidence:** {fnum(r['confidence'])}

## Question

Within antiparasitic bioactivity series against Trypanosoma cruzi, what fraction of highly similar compound pairs (Morgan fingerprint Tanimoto at least {fnum(n['sim_primary'])}) differ in potency by at least {fnum(n['dpot'], 1)} pChEMBL units, and is that activity-cliff rate higher than in a comparator class with commercial medicinal chemistry behind it?

## Why it matters for Latin America

Chagas disease, caused by Trypanosoma cruzi, is endemic in Latin America and has a thin commercial drug pipeline. The activity-cliff rate is a bound on how well any structure-based read of a series, machine-learned or not, can predict potency: a pair of compounds that look alike and differ by a log unit of potency is a place where similarity fails. If that rate is higher in T. cruzi series than in well-worked kinase programmes, ligand-based virtual screening trained on the usual medicinal-chemistry literature will transfer poorly to this neglected-disease set, and a regional group should not spend first on that transfer. The analysis is not stratified by country. The country list is the Latin American and Caribbean set in scope for the question, not a geographic sample.

## Pre-registered hypothesis

The pre-registered claim is that the pooled activity-cliff rate is higher for T. cruzi than for six human single-protein kinases (EGFR, ABL1, CDK2, JAK2, BRAF, PIM1). A cliff is a within-assay pair with Morgan radius {n['radius']} Tanimoto at least {fnum(n['sim_primary'])} and absolute pChEMBL difference at least {fnum(n['dpot'], 1)}. The null is that the two pooled rates are equal. The decision rule supports the claim only when the 95% percentile bootstrap interval of (T. cruzi minus kinase), resampling whole assays within each arm, {n['n_boot']} times, seed {n['seed']}, lies entirely above 0. An interval that includes 0 is a no-detectable-difference result. An interval entirely below 0 refutes the claim. The absolute T. cruzi rate is reported either way.

## Data

Source is ChEMBL ({d['datasets'][0]['version']}, release date {d['datasets'][0]['release_date']}) via the activity endpoint, pChEMBL required, cached under the chembl cache. Retrieved totals: T. cruzi {tc['n_declared']} rows, of which {tc['n_activity_rows']} unique activity records; human kinases {kin['n_declared']} declared and {kin['n_activity_rows']} unique across the six resolved targets ({kin['n_targets_unresolved']} unresolved); Leishmania donovani, the pre-registered replication organism, {ld['n_declared']} declared and {ld['n_activity_rows']} unique. Paging gap (declared minus unique) is {tc['n_paging_gap']} for T. cruzi, {kin['n_paging_gap']} for kinases and {ld['n_paging_gap']} for L. donovani.

After the equality-relation filter, groups are (assay, standard type) with at least {n['min_mols']} molecules. Included molecule slots: T. cruzi {tc['n_molecule_slots']} in {tc['n_assay_groups']} groups, kinases {kin['n_molecule_slots']} in {kin['n_assay_groups']} groups, L. donovani {ld['n_molecule_slots']} in {ld['n_assay_groups']} groups. Groups above {n['max_group']} molecules were a seeded subsample: {tc['n_groups_subsampled']} T. cruzi groups, {kin['n_groups_subsampled']} kinase groups, {ld['n_groups_subsampled']} L. donovani groups. SMILES parse failures at radius {n['radius']}: T. cruzi {tc['n_smiles_parse_failures']}, kinases {kin['n_smiles_parse_failures']}, L. donovani {ld['n_smiles_parse_failures']}.

Assay confidence_score was joined from the assay endpoint and was not used as a filter. T. cruzi groups by score: {json.dumps(conf_tc['by_score'])}, with {conf_tc['n_groups_missing_score']} groups missing a score. Kinase groups by score: {json.dumps(conf_kin['by_score'])}, with {conf_kin['n_groups_missing_score']} missing. A score of 1 is the ChEMBL code for a whole-organism phenotypic assay that was never assigned to a molecular target. Filtering the T. cruzi arm at confidence 8 or 9 would delete that phenotypic set, so the scores are reported and the rows are kept. Kinase targets were checked one by one: organism Homo sapiens and target type SINGLE PROTEIN.

Similar pairs at the primary threshold: T. cruzi {tc['n_similar_pairs']} ({tc['n_cliff_pairs']} cliffs) in {tc['n_assay_clusters']} assays; kinases {kin['n_similar_pairs']} ({kin['n_cliff_pairs']} cliffs) in {kin['n_assay_clusters']} assays; L. donovani {ld['n_similar_pairs']} ({ld['n_cliff_pairs']} cliffs) in {ld['n_assay_clusters']} assays. The largest T. cruzi comparability group contributes {fnum(tc['dominant_group']['share_percent'])}% of that arm's similar pairs ({tc['dominant_group']['assay']}, {tc['dominant_group']['standard_type']}, {tc['dominant_group']['n_similar']} pairs). The largest kinase group contributes {fnum(kin['dominant_group']['share_percent'])}% ({kin['dominant_group']['assay']}, {kin['dominant_group']['standard_type']}, {kin['dominant_group']['n_similar']} pairs).

{sub_sentence} Keeping {n['max_group']} molecules from a screen of many thousands drops most of the pairs that screen would have contributed, so the T. cruzi rate is tilted toward the smaller series that were kept whole.

{doc_sentence}

{modality_sentence} {conf_sentence} A confidence score of 1 is a whole-organism assay with no target assignment. The pair counts, not the group counts, say which assays actually enter the cliff rate. Assay organism for the confidence_score 8 kinase slice is in the results.

## Method

Potency is pChEMBL only, which is a negative log10 molar value, and only rows with standard_relation '=' . The comparability unit is the pair (assay_chembl_id, standard_type), so IC50 is not pooled with Ki. Repeated equality measurements of one molecule in a group collapse to the median. Fingerprints are Morgan radius {n['radius']}, {n['nbits']} bits. Tanimoto and the cliff cut are the pre-registered values {fnum(n['sim_primary'])} and {fnum(n['dpot'], 1)}. The pooled rate is cliff pairs divided by similar pairs, in percent. The interval resamples assays, not pairs, because pairs inside an assay share compounds and are not independent. The primary estimand is the difference of the two pooled rates in percentage points.

The same pair loop was checked against `biotech.chem.activity_cliffs` on the T. cruzi group with the most similar pairs ({d['implementation_cross_check']['assay']}): both report {d['implementation_cross_check']['n_cliffs']} cliffs out of {d['implementation_cross_check']['n_similar']} similar pairs. SALI is the absolute pChEMBL difference divided by one minus Tanimoto, on cliff pairs whose similarity is below 1. Identity-fingerprint pairs are counted separately and are left out of the median SALI because the denominator would be zero.

The noise floor is measured with biotech.replicates on the targets present in each arm: replicate groups on the parent molecule, potential-duplicate rows dropped, then the within-assay false-cliff rate. Pairs inside one assay record are the stratum that matches how cliffs are formed. The contrast is the cliff rate minus that rate, with assays and molecule clusters resampled independently. The floor is not subtracted from any pair. Cuts of 1.5 and 2.0 log units are sensitivities. The pre-registered cut stays {fnum(n['dpot'], 1)}. Percentile limits that excluded the point estimate were widened until they contained it. {n['n_intervals_expanded']} intervals were widened. The primary raw percentile limits are {fnum(n['primary_raw_ci_low'])} to {fnum(n['primary_raw_ci_high'])}.

For the six pre-registered rate contrasts, holds follows the sign rule in prereg.json: the point estimate must stay on the same side of 0 as the primary T. cruzi-minus-kinase difference, and both alternative Tanimoto cuts must do so. interval_holds is whether that contrast's own interval excludes 0. It does not require the primary interval to exclude 0. Exploratory arm differences, including IC50-only and Ki-only, are a separate family: holds is true only when the own interval excludes 0 and a Benjamini-Hochberg test at 0.05 across that family rejects. The promiscuity row and the PubChem AID count are diagnostics. Their holds flags are false. The seven planned checks, in the pre-registered order, are the two alternative Tanimoto cuts, Morgan radius {n['radius_alt']}, dropping every compound with a PAINS alert and re-applying the minimum group size, dropping the comparability group that contributes the most similar pairs in each arm, restricting both arms to assay_type F, repeating the pipeline on L. donovani, and the frequent-hitter count.

## Results

{doc_sentence}

{org_sentence}

{headline} The decision rule is {"met" if n["decision_met"] else "not met"}. Status is {r['status']}. An interval that includes 0 is not an equivalence result, and it is not a claim that the two landscapes match. Confidence {fnum(r['confidence'])} is the confidence that this pre-registered arm difference includes 0. It is not a confidence that each cliff rate exceeds its within-assay floor, and it is not a confidence that the landscapes are equally discontinuous. The headline compares whole-organism functional assays with mostly binding kinase measurements unless a restricted contrast is the one being quoted.

{arm_line("T. cruzi", tc)}
{_excess_sentence("T. cruzi", "tcruzi", k[1])}
{_target_bits("tcruzi", tc["n_activity_rows"])}

{arm_line("Human kinases", kin)}
{_excess_sentence("Human kinases", "kinase", k[2])}
{_target_bits("kinase", kin["n_activity_rows"])}

The ratio of the T. cruzi cliff rate to the kinase cliff rate is {fnum(n['rate_ratio'])}. {ident_sentence}

{_type_sentence("IC50")} {_type_sentence("Ki")}

{uw_sentence}

Median SALI on T. cruzi cliff pairs with similarity below 1 is {fnum(k[3]['value'])} (95% CI {fnum(n['sali_tc_lo'])} to {fnum(n['sali_tc_hi'])}; n = {k[3]['n']} pairs, {n['sali_tc_clusters']} assays). The kinase median is {fnum(n['sali_kinase_median'])} (95% CI {fnum(n['sali_kinase_lo'])} to {fnum(n['sali_kinase_hi'])}; n = {n['sali_kinase_n']}).

{arm_line("L. donovani", ld)}
{_excess_sentence("L. donovani", "ldonovani", k[4])} {ld_sentence} This arm is the replication check, not a second primary estimand.
{_target_bits("ldonovani", ld["n_activity_rows"])}

{refused_sentence}

Figure 1 shows each cliff rate beside that arm's within-assay false-cliff rate. The two percentages use different denominators. Figure 2 shows error bars at Tanimoto 0.70, 0.80 and 0.85. Figure 3 shows one point per comparability group. Figure 4 shows arm differences, including the IC50-only and Ki-only slices. The floor contrast is not on figure 4.

## Sensitivity and triangulation

{sens_tail} holds on a pre-registered rate contrast is the sign rule. interval_holds records whether that contrast's own interval excludes 0, including intervals that lie entirely below 0. An own interval that excludes 0 is reported on those terms. It does not replace the primary decision. A noise-floor row is held only when the T. cruzi cliff rate minus its within-assay floor lies entirely above 0. The promiscuity audit does not meet the sign rule.

{chr(10).join(sens_lines)}

{pub_sentence} A full PubChem cliff panel was not computed, so this is not an independent estimate of the cliff rate. The L. donovani arm is a different organism inside the same ChEMBL curation. That is a replication, not an independent triangulation. Europe PMC was not used as a stand-in: a paper count does not measure a cliff rate.

{rep_sentence} A within-group replicate span of {fnum(n['dpot'], 1)} or more means a log-unit "cliff" can be produced by discordant measurements of one compound, before any chemical change is involved.

## Limitations

ChEMBL stores published results. Inactive analogues are largely missing, and those missing pairs are exactly the ones that would add steep cliffs. Every cliff rate here is a lower bound on the discontinuity of the series as they exist in the lab, conditional on what was reported. The hole is not symmetric across arms. Kinase SAR tables publish weak analogues more often than phenotypic parasite screens, so missing inactives would push the T. cruzi rate up more than the kinase rate. The pre-registered interval including 0 is not a finding that the landscapes match.

The arms are not modality-matched, and that is the main reading of the primary result. T. cruzi similar pairs are mostly functional whole-organism assays. Kinase similar pairs are mostly binding assays, including a large confidence_score 8 share whose assay_organism is often null. The functional-assay restriction is the pre-registered check on format, and the kinase side of that check is small. A functional kinase assay is still not a parasite-growth assay. The confidence_score 9 and binding-only checks are reported with the revision rows. They do not turn the primary comparison into a clean test of neglected-disease structure-activity roughness.

Pairs exist only inside groups of at least {n['min_mols']} molecules, so singleton and small assays never contribute. That selects for systematic series. Groups larger than {n['max_group']} were subsampled, which thins the similar-pair count in the largest screens. A no-cap enumeration was not run. Documents are not the resampling unit: {tc['n_documents']} documents contribute the T. cruzi rows and {kin['n_documents']} contribute the kinase rows, and assays from one paper remain dependent, so the assay-clustered interval can still be somewhat narrow.

Tanimoto {fnum(n['sim_primary'])} on Morgan radius {n['radius']} is a convention. The threshold and radius checks exist because the cliff rate moves when the fingerprint changes. PAINS flags come from an AlphaScreen-derived catalogue applied here to phenotypic and enzyme data; a flag is a reason to recompute, not a verdict on a compound.

L. donovani was the pre-registered second parasite. It is not the main Latin American Leishmania species. The comparison therefore replicates the pipeline on another kinetoplastid, and it does not by itself represent cutaneous leishmaniasis in the region.

The within-assay false-cliff rates above are the null for a cliff call at the stated cut. A contrast whose interval includes 0 is not separated from measurement spread. The floor folds assay-format differences together with transcription error, and it is not subtracted from any pair or any single measurement. The cross-document rate is higher and is not the null for pairs formed inside one assay. Molecule groups larger than {nf['max_group_size']} measurements are refused; the within-assay pairs inside them are counted and left out of the rate.

Pair-weighted pooling gives large assays more say than small ones. The equal-weight mean gives every group the same say, including groups with one or a few similar pairs, and that mean is not the pre-registered estimand. Identity-fingerprint cliffs can be stereoisomers, salts or registry duplicates rather than a designed chemical change. The promiscuity counts cover only the highest-SALI tail. Matched molecular pairs were not computed, so the cliff remains a fingerprint neighbourhood.

## Related work

{chr(10).join(rw_lines)}

## What would change our mind

{mind}

## Next steps

Matched molecular pairs inside the same assays would say whether the cliffs are single substitutions or distant fingerprint neighbours. A modality-matched comparator, human whole-cell assays against a kinase-pathway readout, with assay_organism recorded and confidence_score 9, would separate parasite biology from assay format. Repeating the pipeline on Leishmania infantum or Leishmania braziliensis would put the replication on the Latin American species. None of those is a licence to treat the present rate as a property of the parasite rather than of the published record.

## Revision notes

The within-assay false-cliff rate was measured on each arm's own targets and each cliff rate is now reported as a contrast against that floor, with an interval. The pre-registered 1-log arm difference is unchanged as the headline and stays inconclusive at confidence {fnum(r['confidence'])}. Cuts of 1.5 and 2.0 are sensitivities. The floor is not subtracted from any pair.

interval_holds is the contrast's own interval excluding 0. It is no longer forced false by a primary interval that includes 0. Exploratory slices, including binding-only, IC50-only and Ki-only, carry a Benjamini-Hochberg adjustment and are not used to replace the pre-registered decision. Identity-excluded rates stay beside the primary numerator. The results lead states the assay-type mix, the confidence_score mix, and the dominant T. cruzi document.

The threshold figure uses error bars at 0.70, 0.80 and 0.85. PubChem was used for a cruzipain AID count and is no longer listed as a missing client. The brief is written by the same run as result.json.
"""
    return text


def choose_confidence(direction, sens, n_clusters_tc, n_clusters_kin, modality_holds, paging_gap):
    """Capped because no independent bioactivity database exists here. Majority failure lowers it further."""
    n_fail = sum(1 for s in sens if s["holds"] is False)
    majority_fail = n_fail * 2 > len(sens)
    if direction == "no_difference":
        return 0.42
    if majority_fail:
        return 0.38
    if not modality_holds:
        return 0.47
    if n_clusters_tc < 15 or n_clusters_kin < 15 or paging_gap > 0:
        return 0.44
    return 0.56


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    self_check()

    # prereg lives next to this script, not in --out, so a replication scratch directory can run it.
    prereg_path = Path(__file__).resolve().parent / "prereg.json"
    prereg = json.loads(prereg_path.read_text())
    planned = list(prereg["planned_sensitivity"])
    if len(planned) != 7:
        raise SystemExit(f"expected 7 planned sensitivities, found {len(planned)}")

    ch = ChEMBL(sleep=0.05)
    status = ch.c.get("status.json") or {}
    version = status.get("chembl_db_version") or "unknown"
    release_date = status.get("chembl_release_date") or "unknown"
    print(f"ChEMBL {version} release {release_date}", flush=True)

    print("resolving comparator targets", flush=True)
    resolved, failed_ids = {}, []
    for cid, sym in KINASES.items():
        t = ch.target(cid) or {}
        if t.get("organism") == "Homo sapiens" and t.get("target_type") == "SINGLE PROTEIN":
            resolved[cid] = {"symbol": sym, "pref_name": t.get("pref_name"),
                             "organism": t.get("organism"), "target_type": t.get("target_type")}
        else:
            failed_ids.append({"symbol": sym, "chembl_id": cid, "organism": t.get("organism"),
                               "target_type": t.get("target_type")})
    if len(resolved) != len(KINASES):
        print(f"  unresolved comparator targets: {failed_ids}", flush=True)
    print(f"  resolved {len(resolved)} of {len(KINASES)}", flush=True)

    print("pulling activities", flush=True)
    tc_recs, tc_total = pull_arm(ch, "tcruzi", {"target_organism": TCRUZI})
    ld_recs, ld_total = pull_arm(ch, "ldonovani", {"target_organism": LDONOVANI})
    kin_recs, kin_total = pull_arm(ch, "kinase", {"target_chembl_id__in": ",".join(sorted(resolved))})
    assert_organism(tc_recs, TCRUZI, "T. cruzi pull")
    assert_organism(ld_recs, LDONOVANI, "L. donovani pull")
    assert_targets(kin_recs, set(resolved), "kinase pull")
    # Kinase activities should be human. Record anything else rather than mixing it in.
    kin_nonhuman = [r for r in kin_recs if r.get("target_organism") not in (None, "Homo sapiens")]
    if kin_nonhuman:
        bad_ids = {r.get("activity_id") for r in kin_nonhuman}
        kin_recs = [r for r in kin_recs if r.get("activity_id") not in bad_ids]
        print(f"  dropped {len(kin_nonhuman)} kinase rows whose target_organism was not Homo sapiens", flush=True)

    print("building groups", flush=True)
    arms = {}
    assay_type = {}
    for name, recs, declared in (
        ("tcruzi", tc_recs, tc_total),
        ("kinase", kin_recs, kin_total),
        ("ldonovani", ld_recs, ld_total),
    ):
        groups, qc, at = build_groups(recs)
        assay_type.update(at)
        arms[name] = {"groups": groups, "qc": qc, "n_rows": len(recs), "n_declared": declared,
                      "n_paging_gap": int(declared - len(recs))}
        print(f"  {name}: {len(groups)} groups, subsampled {qc['n_groups_subsampled']}, "
              f"slots {qc['n_molecule_slots']}", flush=True)

    pulled_assays = []
    for recs in (tc_recs, kin_recs, ld_recs):
        pulled_assays.extend(r.get("assay_chembl_id") for r in recs)
    print(f"joining assay metadata for {len(set(pulled_assays))} assays in the three pulls", flush=True)
    conf = assay_metadata(ch, pulled_assays)
    for name, a in arms.items():
        a["confidence"] = confidence_hist(a["groups"], conf)

    print("within-assay noise floors on each arm's own targets", flush=True)
    arm_floors = {}
    for name, recs in (("tcruzi", tc_recs), ("kinase", kin_recs), ("ldonovani", ld_recs)):
        arm_floors[name] = measure_arm_floor(ch, recs, name)

    print("fingerprints and near-neighbour pairs", flush=True)
    for name, a in arms.items():
        pairs, meta = pair_arrays(a["groups"], RADIUS_PRIMARY)
        a["pairs"] = pairs
        a["pair_meta"] = meta
        a["rows"] = per_group_counts(pairs, SIM_PRIMARY)
        a["similar_by_confidence"] = similar_by_confidence(a["rows"], conf)
        print(f"  {name}: {sum(r['n_similar'] for r in a['rows'])} similar pairs, "
              f"parse failures {meta['n_parse_fail']}", flush=True)

    tc, kin, ld = arms["tcruzi"], arms["kinase"], arms["ldonovani"]
    # Library cross-check on the group that contributes the most similar pairs.
    top_row = dominant_group(tc["rows"]) if tc["rows"] else None
    if top_row is None:
        raise SystemExit("T. cruzi arm produced no similar pairs; refusing to invent a rate")
    big = next(g for g in tc["groups"]
               if g["assay"] == top_row["assay"] and g["standard_type"] == top_row["standard_type"])
    lib = chem.activity_cliffs(list(zip(big["smiles"], big["pot"])), sim_threshold=SIM_PRIMARY,
                               potency_threshold=DPOT, radius=RADIUS_PRIMARY, nbits=NBITS,
                               max_n=MAX_GROUP + 1)
    if lib["n_cliffs"] != top_row["n_cliffs"] or lib["n_similar_pairs"] != top_row["n_similar"]:
        raise SystemExit(f"cross-check failed on {big['assay']}: ours {top_row['n_cliffs']}/{top_row['n_similar']} "
                         f"vs library {lib['n_cliffs']}/{lib['n_similar_pairs']}")
    print(f"cross-check ok on {big['assay']}: {top_row['n_cliffs']}/{top_row['n_similar']}", flush=True)

    print("primary intervals", flush=True)
    tc_rate, kin_rate, ld_rate = rate_ci(tc["rows"]), rate_ci(kin["rows"]), rate_ci(ld["rows"])
    primary = diff_ci(tc["rows"], kin["rows"])
    tc_sali, kin_sali = sali_summary(tc["pairs"], SIM_PRIMARY), sali_summary(kin["pairs"], SIM_PRIMARY)
    uw_tc = stats.bootstrap_ci(tc["rows"], unweighted_rate, n_boot=N_BOOT, seed=SEED,
                               cluster=[r["assay"] for r in tc["rows"]])
    uw_kin = stats.bootstrap_ci(kin["rows"], unweighted_rate, n_boot=N_BOOT, seed=SEED,
                                cluster=[r["assay"] for r in kin["rows"]])
    uw_tc, uw_kin = _pack_boot(uw_tc), _pack_boot(uw_kin)
    # Descriptive only: equal weight per comparability group, not the pre-registered pair-weighted rate.
    uw_diff = diff_ci(tc["rows"], kin["rows"], stat_fn=unweighted_rate)

    if primary["ci"][0] > 0:
        direction = "higher"
    elif primary["ci"][1] < 0:
        direction = "lower"
    else:
        direction = "no_difference"
    decision_met = direction == "higher"

    print("sensitivity", flush=True)
    sens = []
    forest = [("Primary", primary)]

    d70 = diff_ci(per_group_counts(tc["pairs"], SIM_LOW), per_group_counts(kin["pairs"], SIM_LOW))
    d85 = diff_ci(per_group_counts(tc["pairs"], SIM_HIGH), per_group_counts(kin["pairs"], SIM_HIGH))
    r70_tc = per_group_counts(tc["pairs"], SIM_LOW)
    r70_kin = per_group_counts(kin["pairs"], SIM_LOW)
    r85_tc = per_group_counts(tc["pairs"], SIM_HIGH)
    r85_kin = per_group_counts(kin["pairs"], SIM_HIGH)
    sign70, sign85 = sign_holds(d70, primary), sign_holds(d85, primary)
    int70, int85 = side_holds(d70, primary), side_holds(d85, primary)
    holds_thr = bool(sign70 and sign85)
    interval_thr = bool(int70 and int85)
    sens.append({
        "what": planned[0],
        "family": "prereg_rate",
        "result": (f"At Tanimoto {fnum(SIM_LOW)}, T. cruzi {fnum(rate(r70_tc))}% versus kinase {fnum(rate(r70_kin))}%, "
                   f"difference {fnum(d70['estimate'])} percentage points, 95% CI {fnum(d70['ci'][0])} to {fnum(d70['ci'][1])}. "
                   f"At Tanimoto {fnum(SIM_HIGH)}, T. cruzi {fnum(rate(r85_tc))}% versus kinase {fnum(rate(r85_kin))}%, "
                   f"difference {fnum(d85['estimate'])} percentage points, 95% CI {fnum(d85['ci'][0])} to {fnum(d85['ci'][1])}. "
                   f"The {fnum(SIM_LOW)} interval {interval_phrase(d70)}. "
                   f"The {fnum(SIM_HIGH)} interval {interval_phrase(d85)}. "
                   "The pre-registered sign rule requires both cuts to lie on the same side of 0 as the primary point estimate. "
                   f"At {fnum(SIM_LOW)} that sign rule is {'met' if sign70 else 'not met'}. "
                   f"At {fnum(SIM_HIGH)} that sign rule is {'met' if sign85 else 'not met'}. "
                   f"Own-interval exclusion of 0 at both cuts is {'true' if interval_thr else 'false'}. "
                   "A cut whose own interval excludes 0 is reported on that interval. "
                   "It does not replace the pre-registered comparison."),
        "holds": holds_thr,
        "sign_holds": holds_thr,
        "interval_holds": interval_thr,
        "estimate_low": d70["estimate"], "ci_low_low": d70["ci"][0], "ci_low_high": d70["ci"][1],
        "estimate_high": d85["estimate"], "ci_high_low": d85["ci"][0], "ci_high_high": d85["ci"][1],
    })
    forest.append((f"Tanimoto >= {fnum(SIM_LOW)}", d70))
    forest.append((f"Tanimoto >= {fnum(SIM_HIGH)}", d85))

    alt_tc, _ = pair_arrays(tc["groups"], RADIUS_ALT)
    alt_kin, _ = pair_arrays(kin["groups"], RADIUS_ALT)
    ra, rb = per_group_counts(alt_tc, SIM_PRIMARY), per_group_counts(alt_kin, SIM_PRIMARY)
    d_rad = diff_ci(ra, rb)
    holds_rad, interval_rad = sign_holds(d_rad, primary), side_holds(d_rad, primary)
    sens.append({
        "what": planned[1],
        "family": "prereg_rate",
        "result": (f"Morgan radius {RADIUS_ALT}: T. cruzi {fnum(rate(ra))}% versus kinase {fnum(rate(rb))}%, "
                   f"difference {fnum(d_rad['estimate'])} percentage points, 95% CI {fnum(d_rad['ci'][0])} to "
                   f"{fnum(d_rad['ci'][1])}. " + contrast_tail(d_rad, primary, holds_rad, interval_rad)),
        "holds": bool(holds_rad),
        "sign_holds": bool(holds_rad),
        "interval_holds": bool(interval_rad),
        "estimate": d_rad["estimate"], "ci_low": d_rad["ci"][0], "ci_high": d_rad["ci"][1],
    })
    forest.append((f"Morgan radius {RADIUS_ALT}", d_rad))

    print("  PAINS", flush=True)
    pains_drop, pains_n = {}, {}
    pains_below = {}
    for name in ("tcruzi", "kinase"):
        flagged, n_checked = pains_set(arms[name]["groups"])
        pains_drop[name] = flagged
        pains_n[name] = n_checked
        kept, n_below = restrict_groups(arms[name]["groups"], flagged)
        pains_below[name] = n_below
        arms[name]["pains_groups"] = kept
    p_tc, _ = pair_arrays(arms["tcruzi"]["pains_groups"], RADIUS_PRIMARY)
    p_kin, _ = pair_arrays(arms["kinase"]["pains_groups"], RADIUS_PRIMARY)
    ra, rb = per_group_counts(p_tc, SIM_PRIMARY), per_group_counts(p_kin, SIM_PRIMARY)
    d_pains = diff_ci(ra, rb)
    holds_pains, interval_pains = sign_holds(d_pains, primary), side_holds(d_pains, primary)
    sens.append({
        "what": planned[2],
        "family": "prereg_rate",
        "result": (f"Dropped {len(pains_drop['tcruzi'])} of {pains_n['tcruzi']} T. cruzi molecules and "
                   f"{len(pains_drop['kinase'])} of {pains_n['kinase']} kinase molecules with a PAINS alert. "
                   f"Groups falling below the minimum size: {pains_below['tcruzi']} and {pains_below['kinase']}. "
                   f"T. cruzi {fnum(rate(ra))}% versus kinase {fnum(rate(rb))}%, difference {fnum(d_pains['estimate'])} "
                   f"percentage points, 95% CI {fnum(d_pains['ci'][0])} to {fnum(d_pains['ci'][1])}. "
                   + contrast_tail(d_pains, primary, holds_pains, interval_pains)),
        "holds": bool(holds_pains),
        "sign_holds": bool(holds_pains),
        "interval_holds": bool(interval_pains),
        "estimate": d_pains["estimate"], "ci_low": d_pains["ci"][0], "ci_high": d_pains["ci"][1],
        "n_flagged_tcruzi": len(pains_drop["tcruzi"]), "n_flagged_kinase": len(pains_drop["kinase"]),
        "n_screened_tcruzi": pains_n["tcruzi"], "n_screened_kinase": pains_n["kinase"],
    })
    forest.append(("PAINS compounds removed", d_pains))

    ra, worst_a = drop_dominant(tc["rows"])
    rb, worst_b = drop_dominant(kin["rows"])
    d_dom = diff_ci(ra, rb)
    holds_dom, interval_dom = sign_holds(d_dom, primary), side_holds(d_dom, primary)
    sens.append({
        "what": planned[3],
        "family": "prereg_rate",
        "result": (f"Dropped {worst_a['assay']} / {worst_a['standard_type']} ({worst_a['n_similar']} similar pairs) "
                   f"from T. cruzi and {worst_b['assay']} / {worst_b['standard_type']} ({worst_b['n_similar']} similar pairs) "
                   f"from kinases. T. cruzi {fnum(rate(ra))}% versus kinase {fnum(rate(rb))}%, difference "
                   f"{fnum(d_dom['estimate'])} percentage points, 95% CI {fnum(d_dom['ci'][0])} to {fnum(d_dom['ci'][1])}. "
                   + contrast_tail(d_dom, primary, holds_dom, interval_dom)),
        "holds": bool(holds_dom),
        "sign_holds": bool(holds_dom),
        "interval_holds": bool(interval_dom),
        "estimate": d_dom["estimate"], "ci_low": d_dom["ci"][0], "ci_high": d_dom["ci"][1],
    })
    forest.append(("Dominant group removed", d_dom))

    ra = [r for r in tc["rows"] if assay_type.get(r["assay"]) == "F"]
    rb = [r for r in kin["rows"] if assay_type.get(r["assay"]) == "F"]
    if ra and rb:
        d_f = diff_ci(ra, rb)
        holds_f, interval_f = sign_holds(d_f, primary), side_holds(d_f, primary)
        f_result = (f"Functional assays only: T. cruzi {fnum(rate(ra))}% (n_pairs {sum(r['n_similar'] for r in ra)}, "
                    f"n_assays {d_f['n_clusters_a']}) versus kinase {fnum(rate(rb))}% "
                    f"(n_pairs {sum(r['n_similar'] for r in rb)}, n_assays {d_f['n_clusters_b']}), "
                    f"difference {fnum(d_f['estimate'])} percentage points, 95% CI {fnum(d_f['ci'][0])} to "
                    f"{fnum(d_f['ci'][1])}. " + contrast_tail(d_f, primary, holds_f, interval_f)
                    + " The kinase functional arm is small, so this check does not separate assay format from organism.")
        forest.append(("Functional assays only", d_f))
        f_est = {"estimate": d_f["estimate"], "ci_low": d_f["ci"][0], "ci_high": d_f["ci"][1],
                 "sign_holds": bool(holds_f), "interval_holds": bool(interval_f)}
    else:
        holds_f, interval_f = False, False
        f_result = ("Functional-assay restriction left an arm with no similar pairs, so the comparison "
                    "does not establish a difference.")
        f_est = {"sign_holds": False, "interval_holds": False}
    sens.append({"what": planned[4], "family": "prereg_rate", "result": f_result,
                 "holds": bool(holds_f), **f_est})

    d_ld = diff_ci(ld["rows"], kin["rows"])
    holds_ld, interval_ld = sign_holds(d_ld, primary), side_holds(d_ld, primary)
    sens.append({
        "what": planned[5],
        "family": "prereg_rate",
        "result": (f"L. donovani {fnum(rate(ld['rows']))}% versus kinase {fnum(rate(kin['rows']))}%, "
                   f"difference {fnum(d_ld['estimate'])} percentage points, 95% CI {fnum(d_ld['ci'][0])} to "
                   f"{fnum(d_ld['ci'][1])}. " + contrast_tail(d_ld, primary, holds_ld, interval_ld)
                   + " This second parasite does not fall on the kinase side occupied by the T. cruzi point estimate."),
        "holds": bool(holds_ld),
        "sign_holds": bool(holds_ld),
        "interval_holds": bool(interval_ld),
        "estimate": d_ld["estimate"], "ci_low": d_ld["ci"][0], "ci_high": d_ld["ci"][1],
    })
    forest.append(("L. donovani versus kinases", d_ld))

    print("  promiscuity of highest-SALI cliff compounds", flush=True)
    promisc = []
    prom_errors = 0
    for name in ("tcruzi", "kinase"):
        pairs_taken = arms[name]["pair_meta"]["top_cliffs"][:TOP_CLIFF_PAIRS]
        mols = []
        for rec in pairs_taken:
            for m in (rec[1], rec[2]):
                if m not in mols:
                    mols.append(m)
        for m in mols:
            try:
                pr = promiscuity_count(ch, m)
            except RuntimeError as e:
                prom_errors += 1
                print(f"    promiscuity failed for {m}: {e}", flush=True)
                continue
            promisc.append({"arm": name, "molecule": m, "n_targets_pchembl_ge_6": pr["n_targets"],
                            "n_activities": pr["n_activities"], "truncated": pr["truncated"],
                            "sali": round(float(next(t[0] for t in pairs_taken if m in (t[1], t[2]))), 4)})
    prom_max = None
    prom_n_zero = 0
    prom_max_sali = None
    if not promisc:
        prom_result = ("The promiscuity query did not return a target count, so a frequent-hitter explanation "
                       "is not assessed. This row is a diagnostic, not a cliff-rate contrast.")
    else:
        prom_max = max(p["n_targets_pchembl_ge_6"] for p in promisc)
        prom_n_zero = sum(1 for p in promisc if p["n_targets_pchembl_ge_6"] == 0)
        prom_max_sali = max(p["sali"] for p in promisc)
        truncated_any = any(p["truncated"] for p in promisc)
        above = prom_max > FREQUENT_HITTER_BAR or truncated_any or prom_errors
        prom_result = (
            f"Checked {len(promisc)} compounds from the two highest-SALI pairs in each arm "
            f"({prom_errors} queries failed). Maximum distinct targets at pChEMBL >= {fnum(PCHEMBL_HIT, 0)} "
            f"was {prom_max}. Compounds with 0 targets at that cut: {prom_n_zero}. "
            f"Highest SALI among the checked pairs: {fnum(prom_max_sali)}. "
            f"The frequent-hitter bar on ChEMBL.promiscuity is more than {FREQUENT_HITTER_BAR} targets. "
            + ("At least one count is above that bar, was truncated, or failed. " if above
               else "No checked compound is above that bar and no count was truncated. ")
            + "A count of 0 means the screen did not see that compound. "
            "This row is a diagnostic on a near-neighbour SALI tail, not a cliff-rate contrast, "
            "so it does not count as support for a higher T. cruzi rate and it does not test discordant replicates."
        )
    sens.append({
        "what": planned[6],
        "family": "diagnostic",
        "result": prom_result,
        "holds": False,
        "sign_holds": False,
        "interval_holds": False,
        "max_targets": prom_max,
        "n_compounds": len(promisc),
        "n_compounds_zero_targets": prom_n_zero,
        "max_sali": prom_max_sali,
    })

    if [s["what"] for s in sens] != planned:
        raise SystemExit("planned sensitivity labels drifted from prereg.json")

    print("  revision contrasts", flush=True)
    # Identity fingerprints already satisfy Tanimoto >= 0.80. Drop them from both numerator and denominator.
    id_tc = per_group_counts(tc["pairs"], SIM_PRIMARY, max_sim=IDENT_SIM)
    id_kin = per_group_counts(kin["pairs"], SIM_PRIMARY, max_sim=IDENT_SIM)
    d_id = diff_ci(id_tc, id_kin)
    id_tc_tally, id_kin_tally = identity_tally(tc["pairs"]), identity_tally(kin["pairs"])
    holds_id, interval_id = sign_holds(d_id, primary), side_holds(d_id, primary)
    sens.append({
        "what": ("Identity-fingerprint pairs removed from numerator and denominator "
                 "(added after review; not pre-registered). Morgan fingerprints here do not set a chirality flag."),
        "family": "revision",
        "result": (f"T. cruzi {fnum(rate(id_tc))}% ({sum(r['n_cliffs'] for r in id_tc)} cliffs, "
                   f"{sum(r['n_similar'] for r in id_tc)} pairs) versus kinase {fnum(rate(id_kin))}% "
                   f"({sum(r['n_cliffs'] for r in id_kin)} cliffs, {sum(r['n_similar'] for r in id_kin)} pairs), "
                   f"difference {fnum(d_id['estimate'])} percentage points, 95% CI {fnum(d_id['ci'][0])} to "
                   f"{fnum(d_id['ci'][1])}. " + contrast_tail(d_id, primary, holds_id, interval_id)),
        "holds": bool(holds_id),
        "sign_holds": bool(holds_id),
        "interval_holds": bool(interval_id),
        "estimate": d_id["estimate"], "ci_low": d_id["ci"][0], "ci_high": d_id["ci"][1],
        "p_value": d_id["p_value"], "inferential_family": "exploratory_arm_difference",
        "tcruzi_rate": rate(id_tc), "kinase_rate": rate(id_kin),
        "tcruzi_n_similar": int(sum(r["n_similar"] for r in id_tc)),
        "tcruzi_n_cliffs": int(sum(r["n_cliffs"] for r in id_tc)),
        "kinase_n_similar": int(sum(r["n_similar"] for r in id_kin)),
        "kinase_n_cliffs": int(sum(r["n_cliffs"] for r in id_kin)),
    })
    forest.append(("Identity pairs removed", d_id))

    def _score_rows(rows, score):
        kept = []
        for r in rows:
            raw = (conf.get(r["assay"]) or {}).get("confidence_score")
            try:
                if int(raw) == int(score):
                    kept.append(r)
            except (TypeError, ValueError):
                continue
        return kept

    kin9 = _score_rows(kin["rows"], 9)
    tc9 = _score_rows(tc["rows"], 9)
    d_c9 = diff_ci(tc["rows"], kin9)
    holds_c9, interval_c9 = sign_holds(d_c9, primary), side_holds(d_c9, primary)
    sens.append({
        "what": ("Kinase arm restricted to confidence_score 9 (direct single-protein assignment), "
                 "compared with all T. cruzi pairs (added after review; not pre-registered)."),
        "family": "revision",
        "result": (f"Kinase confidence_score 9 rate {fnum(rate(kin9))}% "
                   f"({sum(r['n_cliffs'] for r in kin9)} cliffs, {sum(r['n_similar'] for r in kin9)} pairs, "
                   f"{d_c9['n_clusters_b']} assays) versus all T. cruzi {fnum(rate(tc['rows']))}%, "
                   f"difference {fnum(d_c9['estimate'])} percentage points, 95% CI {fnum(d_c9['ci'][0])} to "
                   f"{fnum(d_c9['ci'][1])}. " + contrast_tail(d_c9, primary, holds_c9, interval_c9)),
        "holds": bool(holds_c9),
        "sign_holds": bool(holds_c9),
        "interval_holds": bool(interval_c9),
        "estimate": d_c9["estimate"], "ci_low": d_c9["ci"][0], "ci_high": d_c9["ci"][1],
        "p_value": d_c9["p_value"], "inferential_family": "exploratory_arm_difference",
        "kinase_rate": rate(kin9),
        "kinase_n_similar": int(sum(r["n_similar"] for r in kin9)),
        "kinase_n_cliffs": int(sum(r["n_cliffs"] for r in kin9)),
        "kinase_n_assays": d_c9["n_clusters_b"],
    })
    forest.append(("Kinase confidence 9", d_c9))

    d_both9 = diff_ci(tc9, kin9) if tc9 and kin9 else None
    if d_both9 is not None:
        holds_b9, interval_b9 = sign_holds(d_both9, primary), side_holds(d_both9, primary)
        sens.append({
            "what": ("Both arms restricted to confidence_score 9 (added after review; not pre-registered). "
                     "This is the target-assigned slice. It is not the pre-registered comparison."),
            "family": "revision",
            "result": (f"T. cruzi confidence_score 9 {fnum(rate(tc9))}% "
                       f"({sum(r['n_cliffs'] for r in tc9)} cliffs, {sum(r['n_similar'] for r in tc9)} pairs, "
                       f"{d_both9['n_clusters_a']} assays) versus kinase confidence_score 9 {fnum(rate(kin9))}%, "
                       f"difference {fnum(d_both9['estimate'])} percentage points, 95% CI {fnum(d_both9['ci'][0])} to "
                       f"{fnum(d_both9['ci'][1])}. " + contrast_tail(d_both9, primary, holds_b9, interval_b9)),
            "holds": bool(holds_b9),
            "sign_holds": bool(holds_b9),
            "interval_holds": bool(interval_b9),
            "estimate": d_both9["estimate"], "ci_low": d_both9["ci"][0], "ci_high": d_both9["ci"][1],
            "p_value": d_both9["p_value"], "inferential_family": "exploratory_arm_difference",
            "tcruzi_rate": rate(tc9),
            "tcruzi_n_similar": int(sum(r["n_similar"] for r in tc9)),
            "tcruzi_n_cliffs": int(sum(r["n_cliffs"] for r in tc9)),
            "tcruzi_n_assays": d_both9["n_clusters_a"],
            "kinase_rate": rate(kin9),
            "kinase_n_similar": int(sum(r["n_similar"] for r in kin9)),
            "kinase_n_cliffs": int(sum(r["n_cliffs"] for r in kin9)),
            "kinase_n_assays": d_both9["n_clusters_b"],
        })
        forest.append(("Both arms confidence 9", d_both9))

    tc_b_rows = [r for r in tc["rows"] if assay_type.get(r["assay"]) == "B"]
    kin_b_rows = [r for r in kin["rows"] if assay_type.get(r["assay"]) == "B"]
    d_bind = diff_ci(tc_b_rows, kin_b_rows) if tc_b_rows and kin_b_rows else None
    if d_bind is not None:
        holds_bind, interval_bind = sign_holds(d_bind, primary), side_holds(d_bind, primary)
        sens.append({
            "what": ("Binding assays only, assay_type B in both arms "
                     "(added after review; not pre-registered)."),
            "family": "revision",
            "result": (f"T. cruzi binding {fnum(rate(tc_b_rows))}% "
                       f"(n_pairs {sum(r['n_similar'] for r in tc_b_rows)}, n_assays {d_bind['n_clusters_a']}) "
                       f"versus kinase binding {fnum(rate(kin_b_rows))}% "
                       f"(n_pairs {sum(r['n_similar'] for r in kin_b_rows)}, n_assays {d_bind['n_clusters_b']}), "
                       f"difference {fnum(d_bind['estimate'])} percentage points, 95% CI {fnum(d_bind['ci'][0])} to "
                       f"{fnum(d_bind['ci'][1])}. " + contrast_tail(d_bind, primary, holds_bind, interval_bind)),
            "holds": bool(holds_bind),
            "sign_holds": bool(holds_bind),
            "interval_holds": bool(interval_bind),
            "estimate": d_bind["estimate"], "ci_low": d_bind["ci"][0], "ci_high": d_bind["ci"][1],
            "p_value": d_bind["p_value"], "inferential_family": "exploratory_arm_difference",
            "tcruzi_rate": rate(tc_b_rows),
            "tcruzi_n_similar": int(sum(r["n_similar"] for r in tc_b_rows)),
            "tcruzi_n_assays": d_bind["n_clusters_a"],
            "kinase_rate": rate(kin_b_rows),
            "kinase_n_similar": int(sum(r["n_similar"] for r in kin_b_rows)),
            "kinase_n_assays": d_bind["n_clusters_b"],
        })
        forest.append(("Binding assays only", d_bind))

    floors = []
    for minimum in (10, 20):
        summary = floor_summary(tc["rows"], kin["rows"], minimum)
        a_f, b_f = floor_rows(tc["rows"], minimum), floor_rows(kin["rows"], minimum)
        d_uw = diff_ci(a_f, b_f, stat_fn=unweighted_rate)
        d_pw = diff_ci(a_f, b_f)
        summary["unweighted_diff_ci_low"] = d_uw["ci"][0]
        summary["unweighted_diff_ci_high"] = d_uw["ci"][1]
        summary["unweighted_diff"] = d_uw["estimate"]
        summary["pair_weighted_diff_ci_low"] = d_pw["ci"][0]
        summary["pair_weighted_diff_ci_high"] = d_pw["ci"][1]
        summary["pair_weighted_diff"] = d_pw["estimate"]
        holds_fl = sign_holds(d_uw, primary)
        interval_fl = side_holds(d_uw, primary)
        summary["sign_holds"] = bool(holds_fl)
        summary["interval_holds"] = bool(interval_fl)
        floors.append(summary)
        sens.append({
            "what": (f"Equal-weight mean of per-group cliff rates, groups with at least {minimum} similar pairs "
                     "(added after review; not pre-registered). Not the pair-weighted estimand."),
            "family": "revision",
            "result": (f"Unweighted T. cruzi {fnum(summary['unweighted_tcruzi'])}% "
                       f"({summary['n_groups_tcruzi']} groups) versus kinase {fnum(summary['unweighted_kinase'])}%, "
                       f"difference {fnum(d_uw['estimate'])} percentage points, 95% CI {fnum(d_uw['ci'][0])} to "
                       f"{fnum(d_uw['ci'][1])}. Pair-weighted difference on the same groups: "
                       f"{fnum(d_pw['estimate'])} percentage points, 95% CI {fnum(d_pw['ci'][0])} to "
                       f"{fnum(d_pw['ci'][1])}. " + contrast_tail(d_uw, primary, holds_fl, interval_fl)
                       + " The equal-weight contrast is descriptive. The inferential contrast remains pair-weighted."),
            "holds": bool(holds_fl),
            "sign_holds": bool(holds_fl),
            "interval_holds": bool(interval_fl),
            "estimate": d_uw["estimate"], "ci_low": d_uw["ci"][0], "ci_high": d_uw["ci"][1],
            "p_value": d_uw["p_value"], "inferential_family": "exploratory_arm_difference",
            "min_similar_pairs": minimum,
            "pair_weighted_diff": d_pw["estimate"],
            "pair_weighted_ci_low": d_pw["ci"][0],
            "pair_weighted_ci_high": d_pw["ci"][1],
            "n_groups_tcruzi": summary["n_groups_tcruzi"],
            "n_groups_kinase": summary["n_groups_kinase"],
        })
        forest.append((f"Unweighted, >= {minimum} pairs", d_uw))

    capped_ids = {row["assay"] for row in tc["qc"]["subsample_log"]}
    tc_drop_cap = [r for r in tc["rows"] if r["assay"] not in capped_ids]
    capped_kept = [r for r in tc["rows"] if r["assay"] in capped_ids]
    d_dropcap = diff_ci(tc_drop_cap, kin["rows"]) if tc_drop_cap else None
    if d_dropcap is not None:
        holds_dc, interval_dc = sign_holds(d_dropcap, primary), side_holds(d_dropcap, primary)
        sens.append({
            "what": ("Subsampled T. cruzi groups removed (added after review; not pre-registered). "
                     "A rerun without the molecule cap was not computed, because pair counts grow with the square of group size."),
            "family": "revision",
            "result": (f"After removal, T. cruzi {fnum(rate(tc_drop_cap))}% "
                       f"({sum(r['n_similar'] for r in tc_drop_cap)} pairs) versus kinase {fnum(rate(kin['rows']))}%, "
                       f"difference {fnum(d_dropcap['estimate'])} percentage points, 95% CI {fnum(d_dropcap['ci'][0])} to "
                       f"{fnum(d_dropcap['ci'][1])}. The removed groups still contribute "
                       f"{sum(r['n_similar'] for r in capped_kept)} similar pairs and "
                       f"{sum(r['n_cliffs'] for r in capped_kept)} cliffs under the cap. "
                       + contrast_tail(d_dropcap, primary, holds_dc, interval_dc)),
            "holds": bool(holds_dc),
            "sign_holds": bool(holds_dc),
            "interval_holds": bool(interval_dc),
            "estimate": d_dropcap["estimate"], "ci_low": d_dropcap["ci"][0], "ci_high": d_dropcap["ci"][1],
            "p_value": d_dropcap["p_value"], "inferential_family": "exploratory_arm_difference",
            "tcruzi_rate": rate(tc_drop_cap),
            "tcruzi_n_similar": int(sum(r["n_similar"] for r in tc_drop_cap)),
            "removed_n_similar": int(sum(r["n_similar"] for r in capped_kept)),
            "removed_n_cliffs": int(sum(r["n_cliffs"] for r in capped_kept)),
        })
        forest.append(("Subsampled T. cruzi groups removed", d_dropcap))

    print("  standard-type contrasts and noise-floor excesses", flush=True)

    def _typed(rows, standard_type):
        return [r for r in rows if r["standard_type"] == standard_type]

    def _typed_pairs(pairs, standard_type):
        return [p for p in pairs if p["standard_type"] == standard_type]

    type_contrasts = {}
    for standard_type in ("IC50", "Ki"):
        ra_t = _typed(tc["rows"], standard_type)
        rb_t = _typed(kin["rows"], standard_type)
        if not ra_t or not rb_t:
            sens.append({
                "what": (f"{standard_type}-only arm difference (added after review; not pre-registered). "
                         "One arm has no similar pairs of this standard type."),
                "family": "revision",
                "result": (f"{standard_type} left an arm with no similar pairs, so the arm difference "
                           "is not estimable. This slice does not establish an arm difference."),
                "holds": False, "sign_holds": False, "interval_holds": False,
                "standard_type": standard_type,
            })
            continue
        d_type = diff_ci(ra_t, rb_t)
        holds_ty, interval_ty = sign_holds(d_type, primary), side_holds(d_type, primary)
        ex_tc_t = excess_ci(ra_t, _typed_pairs(arm_floors["tcruzi"]["wa_pairs"], standard_type), DPOT)
        ex_kin_t = excess_ci(rb_t, _typed_pairs(arm_floors["kinase"]["wa_pairs"], standard_type), DPOT)
        type_contrasts[standard_type] = {"diff": d_type, "tcruzi_excess": ex_tc_t, "kinase_excess": ex_kin_t,
                                         "tcruzi_rate": rate(ra_t), "kinase_rate": rate(rb_t),
                                         "tcruzi_n": int(sum(r["n_similar"] for r in ra_t)),
                                         "kinase_n": int(sum(r["n_similar"] for r in rb_t)),
                                         "tcruzi_k": int(sum(r["n_cliffs"] for r in ra_t)),
                                         "kinase_k": int(sum(r["n_cliffs"] for r in rb_t))}
        sens.append({
            "what": (f"{standard_type}-only arm difference, assay-clustered, same fingerprint and "
                     f"Tanimoto threshold (added after review; not pre-registered)."),
            "family": "revision",
            "result": (f"{standard_type}: T. cruzi {fnum(rate(ra_t))}% "
                       f"({sum(r['n_cliffs'] for r in ra_t)} cliffs, {sum(r['n_similar'] for r in ra_t)} pairs, "
                       f"{d_type['n_clusters_a']} assays) versus kinase {fnum(rate(rb_t))}% "
                       f"({sum(r['n_cliffs'] for r in rb_t)} cliffs, {sum(r['n_similar'] for r in rb_t)} pairs, "
                       f"{d_type['n_clusters_b']} assays), difference {fnum(d_type['estimate'])} percentage points, "
                       f"95% CI {fnum(d_type['ci'][0])} to {fnum(d_type['ci'][1])}. "
                       + contrast_tail(d_type, primary, holds_ty, interval_ty)
                       + " Same-type floor contrast, T. cruzi: " + excess_phrase(ex_tc_t)
                       + " Kinase: " + excess_phrase(ex_kin_t)
                       + " The floor is the within-assay false-cliff rate on replicate pairs of this standard type. "
                       "It is not subtracted from any pair."),
            "holds": bool(holds_ty),
            "sign_holds": bool(holds_ty),
            "interval_holds": bool(interval_ty),
            "estimate": d_type["estimate"], "ci_low": d_type["ci"][0], "ci_high": d_type["ci"][1],
            "p_value": d_type["p_value"], "inferential_family": "exploratory_arm_difference",
            "standard_type": standard_type,
            "tcruzi_rate": rate(ra_t), "kinase_rate": rate(rb_t),
            "tcruzi_n_similar": int(sum(r["n_similar"] for r in ra_t)),
            "tcruzi_n_cliffs": int(sum(r["n_cliffs"] for r in ra_t)),
            "kinase_n_similar": int(sum(r["n_similar"] for r in rb_t)),
            "kinase_n_cliffs": int(sum(r["n_cliffs"] for r in rb_t)),
            "tcruzi_excess": ex_tc_t["estimate"], "tcruzi_excess_lo": ex_tc_t["ci_low"],
            "tcruzi_excess_hi": ex_tc_t["ci_high"],
            "kinase_excess": ex_kin_t["estimate"], "kinase_excess_lo": ex_kin_t["ci_low"],
            "kinase_excess_hi": ex_kin_t["ci_high"],
            "tcruzi_floor_percent": ex_tc_t["floor_percent"],
            "kinase_floor_percent": ex_kin_t["floor_percent"],
        })
        forest.append((f"{standard_type} only", d_type))

    excesses = {}
    for cut in (DPOT, 1.5, 2.0):
        excesses[cut] = {}
        for name, arm in (("tcruzi", tc), ("kinase", kin), ("ldonovani", ld)):
            rows_c = arm["rows"] if cut == DPOT else per_group_counts(arm["pairs"], SIM_PRIMARY, dpot_thr=cut)
            excesses[cut][name] = excess_ci(rows_c, arm_floors[name]["wa_pairs"], cut)

    def _cut_holds(ex):
        lo, hi = ex.get("ci_low"), ex.get("ci_high")
        return bool(lo is not None and hi is not None and lo > 0)

    for cut in (DPOT, 1.5, 2.0):
        exs = excesses[cut]
        above = _cut_holds(exs["tcruzi"])
        bits = []
        for name, label in (("tcruzi", "T. cruzi"), ("kinase", "Kinases"), ("ldonovani", "L. donovani")):
            bits.append(f"{label}: {excess_phrase(exs[name])}")
        if cut == DPOT:
            what = ("Within-assay false-cliff rate at the pre-registered 1-log cut, measured on each arm's "
                    "own targets (added after review; not pre-registered). holds when the T. cruzi "
                    "cliff-rate minus floor interval lies entirely above 0.")
        else:
            what = (f"Potency cut {cut} log units, as a sensitivity on the cliff definition "
                    "(added after review; the pre-registered cut remains 1.0). "
                    "holds when the T. cruzi cliff-rate minus its own within-assay floor lies entirely above 0.")
        # The word "holds" in `what` is not scanned. Keep it out of `result` unless negated.
        if above:
            verdict = ("The T. cruzi interval lies entirely above 0, so at this cut the cliff rate "
                       "exceeds the within-assay false-cliff rate on the T. cruzi targets.")
        elif exs["tcruzi"].get("ci_high") is not None and exs["tcruzi"]["ci_high"] < 0:
            verdict = ("The T. cruzi interval lies entirely below 0, so at this cut the cliff rate "
                       "is lower than the within-assay false-cliff rate. That is not extra discontinuity.")
        else:
            verdict = ("The T. cruzi interval does not exclude 0, so at this cut the cliff rate "
                       "is not separated from the within-assay false-cliff rate.")
        sens.append({
            "what": what,
            "family": "noise_floor",
            "result": (" ".join(bits) + " " + verdict
                       + " The floor is a false-positive bound on a cliff call across the replicate set. "
                       "It is not subtracted from any pair or any measurement. "
                       "The pre-registered decision remains the 1-log arm difference."),
            "holds": above,
            "sign_holds": above,
            "interval_holds": above,
            "cut": cut,
            "estimate": exs["tcruzi"]["estimate"],
            "ci_low": exs["tcruzi"]["ci_low"],
            "ci_high": exs["tcruzi"]["ci_high"],
            "tcruzi_cliff_percent": exs["tcruzi"]["cliff_percent"],
            "tcruzi_floor_percent": exs["tcruzi"]["floor_percent"],
            "tcruzi_floor_k": exs["tcruzi"].get("n_floor_k"),
            "tcruzi_floor_n": exs["tcruzi"].get("n_floor_pairs"),
            "kinase_estimate": exs["kinase"]["estimate"],
            "kinase_ci_low": exs["kinase"]["ci_low"],
            "kinase_ci_high": exs["kinase"]["ci_high"],
            "kinase_cliff_percent": exs["kinase"]["cliff_percent"],
            "kinase_floor_percent": exs["kinase"]["floor_percent"],
            "kinase_floor_k": exs["kinase"].get("n_floor_k"),
            "kinase_floor_n": exs["kinase"].get("n_floor_pairs"),
            "ldonovani_estimate": exs["ldonovani"]["estimate"],
            "ldonovani_ci_low": exs["ldonovani"]["ci_low"],
            "ldonovani_ci_high": exs["ldonovani"]["ci_high"],
            "ldonovani_cliff_percent": exs["ldonovani"]["cliff_percent"],
            "ldonovani_floor_percent": exs["ldonovani"]["floor_percent"],
            "ldonovani_floor_k": exs["ldonovani"].get("n_floor_k"),
            "ldonovani_floor_n": exs["ldonovani"].get("n_floor_pairs"),
        })

    # Exploratory arm differences: own interval must exclude 0, and BH across the family must reject.
    explor = [s for s in sens if s.get("inferential_family") == "exploratory_arm_difference"
              and s.get("p_value") is not None]
    if explor:
        bh = stats.benjamini_hochberg([s["p_value"] for s in explor], alpha=0.05)
        for s, q, rej in zip(explor, bh["adjusted"], bh["rejected"]):
            q = float(q)
            rej = bool(rej)
            s["bh_q"] = q
            s["bh_rejects"] = rej
            s["holds"] = bool(s.get("interval_holds") and rej)
            if rej:
                tail = (f" Benjamini-Hochberg q across {len(explor)} exploratory arm-difference tests "
                        f"is {fnum(q, 4)}. The adjusted test rejects a zero difference. "
                        "This slice is still not the pre-registered comparison.")
            else:
                tail = (f" Benjamini-Hochberg q across {len(explor)} exploratory arm-difference tests "
                        f"is {fnum(q, 4)}. The adjusted test does not reject a zero difference, "
                        "so this slice is not treated as a confirmed sub-population difference.")
            s["result"] = s["result"] + tail
        print(f"  BH on {len(explor)} exploratory arm differences, "
              f"{sum(1 for s in explor if s['bh_rejects'])} reject", flush=True)

    print("  PubChem AID count for cruzipain", flush=True)
    cruz = next((row for row in arm_floors["tcruzi"]["per_target"]
                 if row.get("pref_name") and "cruz" in row["pref_name"].lower() and row.get("accessions")), None)
    pubchem_check = {"status": "not_run"}
    try:
        from bio.pubchem import PubChem
        if cruz is None or not cruz.get("accessions"):
            pubchem_check = {"status": "no_protein_accession",
                             "note": "No cruzipain accession was on the target record."}
            pub_result = ("No protein accession was available for a PubChem target lookup. "
                          "The organism-level targets have no UniProt accession, so a PubChem AID count "
                          "does not cover the phenotypic arm. This row does not test the cliff rate.")
        else:
            acc = cruz["accessions"][0]
            pc = PubChem()
            aids = pc.aids_for_accession(acc)
            pubchem_check = {"status": "counted", "accession": acc,
                             "target_chembl_id": cruz["target_chembl_id"],
                             "pref_name": cruz["pref_name"], "n_aids": len(aids)}
            pub_result = (f"PubChem lists {len(aids)} AIDs for accession {acc} "
                          f"({cruz['pref_name']}, {cruz['target_chembl_id']}). "
                          "An organism-level target has no protein accession, so this count misses the "
                          "phenotypic assays. The count does not recompute a within-assay cliff rate "
                          "and it does not test the arm difference.")
    except Exception as e:
        pubchem_check = {"status": "failed", "error": str(e)[:300]}
        pub_result = ("The PubChem AID lookup failed. This row does not test the cliff rate. "
                      f"Error class: {type(e).__name__}.")
        print(f"    PubChem failed: {e}", flush=True)
    sens.append({
        "what": ("PubChem AID count for the cruzipain accession (added after review). "
                 "Not a second cliff-rate estimate."),
        "family": "diagnostic",
        "result": pub_result,
        "holds": False,
        "sign_holds": False,
        "interval_holds": False,
        "n_aids": pubchem_check.get("n_aids"),
        "accession": pubchem_check.get("accession"),
    })

    # Marginal rates at the three cuts, for the figure and for stored numbers.
    sweep = []
    for thr in (SIM_LOW, SIM_PRIMARY, SIM_HIGH):
        row = {"threshold": thr}
        for name, arm, cached in (
            ("tcruzi", tc, tc_rate if thr == SIM_PRIMARY else None),
            ("kinase", kin, kin_rate if thr == SIM_PRIMARY else None),
        ):
            if cached is None:
                cached = rate_ci(per_group_counts(arm["pairs"], thr))
            row[name] = {"estimate": cached["estimate"], "ci_low": cached["ci"][0], "ci_high": cached["ci"][1],
                         "n_similar": int(sum(r["n_similar"] for r in per_group_counts(arm["pairs"], thr)))}
        sweep.append(row)

    print("figures", flush=True)
    import matplotlib.pyplot as plt
    plot.style()

    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    labels = ["T. cruzi", "L. donovani", "Human kinases"]
    arm_keys = ["tcruzi", "ldonovani", "kinase"]
    ests = [tc_rate, ld_rate, kin_rate]
    colors = [plot.SERIES[1], plot.SERIES[2], plot.SERIES[0]]
    for i, (lab, e, c, key) in enumerate(zip(labels, ests, colors, arm_keys)):
        yerr = [[max(0.0, e["estimate"] - e["ci"][0])], [max(0.0, e["ci"][1] - e["estimate"])]]
        ax.errorbar(i - 0.12, e["estimate"], yerr=yerr, fmt="o", color=c, capsize=4, markersize=7,
                    elinewidth=1.6, label="cliff rate" if i == 0 else None)
        fl = excesses[DPOT][key]
        if fl.get("floor_percent") is not None and fl.get("ci_low") is not None:
            # Floor interval is the molecule-clustered false-cliff rate, drawn at the floor point.
            point = arm_floors[key]["by_cut"].get("1.0") or {}
            flo, fhi = point.get("ci_low"), point.get("ci_high")
            fest = point.get("estimate_percent")
            if flo is not None and fhi is not None and fest is not None:
                fyerr = [[max(0.0, fest - flo)], [max(0.0, fhi - fest)]]
                ax.errorbar(i + 0.12, fest, yerr=fyerr, fmt="s", color=c, capsize=4, markersize=6,
                            elinewidth=1.6, label="within-assay floor" if i == 0 else None)
                ax.annotate(f"{fest:.1f}%", (i + 0.12, fhi), textcoords="offset points",
                            xytext=(0, 6), ha="center", color=c, fontsize=8)
        ax.annotate(f"{e['estimate']:.1f}%", (i - 0.12, e["ci"][1]), textcoords="offset points",
                    xytext=(0, 6), ha="center", color=c, fontweight="bold", fontsize=8)
    ax.set_xticks(range(3))
    ax.set_xticklabels(labels)
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylabel("percent of pairs")
    ax.set_title("Cliff rate and within-assay false-cliff rate")
    ax.legend(loc="best", fontsize=8)
    figs = [("figures/cliff_rate_by_arm.png", plot.save(fig, out / "figures" / "cliff_rate_by_arm.png"))]

    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    for key, lab, c, dx in (("tcruzi", "T. cruzi", plot.SERIES[1], -0.008),
                            ("kinase", "Human kinases", plot.SERIES[0], 0.008)):
        xs = np.array([s["threshold"] for s in sweep], float) + dx
        ys = [s[key]["estimate"] for s in sweep]
        lo = [s[key]["ci_low"] for s in sweep]
        hi = [s[key]["ci_high"] for s in sweep]
        yerr = [[max(0.0, y - a) for y, a in zip(ys, lo)], [max(0.0, b - y) for y, b in zip(ys, hi)]]
        ax.errorbar(xs, ys, yerr=yerr, fmt="o", color=c, capsize=4, markersize=7, elinewidth=1.6, label=lab)
    ax.set_xticks([SIM_LOW, SIM_PRIMARY, SIM_HIGH])
    ax.set_xticklabels([fnum(SIM_LOW), fnum(SIM_PRIMARY), fnum(SIM_HIGH)])
    ax.set_xlim(0.66, 0.89)
    ax.set_xlabel("Tanimoto threshold (Morgan radius 2, 2048 bits)")
    ax.set_ylabel("cliff rate (% of similar pairs)")
    ax.set_title("Cliff rate at 0.70, 0.80 and 0.85")
    ax.legend(loc="best", fontsize=8)
    figs.append(("figures/threshold_sweep.png", plot.save(fig, out / "figures" / "threshold_sweep.png")))

    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    for arm, lab, c in ((kin, "Human kinases", plot.SERIES[0]), (tc, "T. cruzi", plot.SERIES[1])):
        xs = [r["n_similar"] for r in arm["rows"]]
        ys = [100.0 * r["n_cliffs"] / r["n_similar"] for r in arm["rows"]]
        ax.scatter(xs, ys, s=22, color=c, alpha=0.55, edgecolor="none", label=lab, zorder=3)
    ax.axhspan(tc_rate["ci"][0], tc_rate["ci"][1], color=plot.SERIES[1], alpha=0.10, linewidth=0)
    ax.axhspan(kin_rate["ci"][0], kin_rate["ci"][1], color=plot.SERIES[0], alpha=0.10, linewidth=0)
    ax.axhline(rate(tc["rows"]), color=plot.SERIES[1], linestyle="--", linewidth=1.2)
    ax.axhline(rate(kin["rows"]), color=plot.SERIES[0], linestyle="--", linewidth=1.2)
    ax.axvline(10, color=plot.INK2, linewidth=0.8, linestyle=":")
    ax.axvline(20, color=plot.INK2, linewidth=0.8, linestyle=":")
    ax.set_xscale("log")
    ax.set_xlabel("similar pairs in the comparability group")
    ax.set_ylabel("cliff rate in the group (%)")
    ax.set_title("Per-group cliff rates against group size")
    ax.legend(loc="best")
    figs.append(("figures/per_assay_rates.png", plot.save(fig, out / "figures" / "per_assay_rates.png")))

    fig, ax = plt.subplots(figsize=(8.2, 7.6))
    ys = list(range(len(forest)))[::-1]
    for y, (lab, dlt) in zip(ys, forest):
        lo, hi, est = dlt["ci"][0], dlt["ci"][1], dlt["estimate"]
        color = plot.SERIES[0] if (lo > 0 or hi < 0) else plot.INK2
        ax.plot([lo, hi], [y, y], color=color, linewidth=2.0)
        ax.plot([est], [y], "o", color=color, markersize=6)
    ax.axvline(0, color=plot.SERIES[7], linewidth=1.1)
    ax.set_yticks(ys)
    ax.set_yticklabels([lab for lab, _ in forest], fontsize=7)
    ax.set_xlabel("cliff-rate difference, percentage points")
    ax.set_title("Arm difference and sensitivity intervals")
    ax.grid(axis="x")
    ax.grid(axis="y", visible=False)
    figs.append(("figures/sensitivity_forest.png", plot.save(fig, out / "figures" / "sensitivity_forest.png")))

    print("related work", flush=True)
    related = related_work(direction, sali={
        "median": tc_sali["median"], "lo": tc_sali["ci"][0], "hi": tc_sali["ci"][1], "n": int(tc_sali["n"]),
    })

    # Assemble arm blocks used by the brief. Rates already enclosed.
    def arm_block(a, rate_obj):
        rows = a["rows"]
        return {
            "n_declared": a["n_declared"],
            "n_activity_rows": a["n_rows"],
            "n_paging_gap": a["n_paging_gap"],
            "n_assay_groups": len(a["groups"]),
            "n_molecule_slots": a["qc"]["n_molecule_slots"],
            "n_groups_subsampled": a["qc"]["n_groups_subsampled"],
            "n_molecules_excluded_by_cap": a["qc"]["n_molecules_excluded_by_cap"],
            "n_documents": a["qc"]["n_documents"],
            "n_smiles_parse_failures": a["pair_meta"]["n_parse_fail"],
            "n_similar_pairs": int(sum(r["n_similar"] for r in rows)),
            "n_cliff_pairs": int(sum(r["n_cliffs"] for r in rows)),
            "n_assay_clusters": rate_obj.get("n_clusters"),
            "estimate": rate_obj["estimate"],
            "ci_low": rate_obj["ci"][0],
            "ci_high": rate_obj["ci"][1],
            "ci_method": rate_obj.get("method"),
            "n_identity_pairs_stored": a["pair_meta"]["n_identity_pairs_stored"],
            "n_identity_cliffs_primary": a["pair_meta"]["n_identity_cliffs_primary"],
            "dominant_group": group_share(rows),
            "standard_types": stdtype_pair_counts(rows),
            "assay_type_pairs": type_pair_counts(rows, assay_type),
            "confidence": a["confidence"],
            "similar_by_confidence": a.get("similar_by_confidence"),
            "qc": a["qc"],
        }

    tc_b, kin_b, ld_b = arm_block(tc, tc_rate), arm_block(kin, kin_rate), arm_block(ld, ld_rate)
    kin_b["targets_resolved"] = resolved
    kin_b["n_targets_unresolved"] = len(failed_ids)
    kin_b["unresolved"] = failed_ids
    kin_b["n_nonhuman_rows_dropped"] = len(kin_nonhuman)

    ratio = tc_rate["estimate"] / kin_rate["estimate"] if kin_rate["estimate"] else float("nan")
    paging_gap = abs(tc_b["n_paging_gap"]) + abs(kin_b["n_paging_gap"]) + abs(ld_b["n_paging_gap"])
    confidence = choose_confidence(direction, sens, tc_b["n_assay_clusters"] or 0, kin_b["n_assay_clusters"] or 0,
                                   holds_f, paging_gap)
    status_s = "completed" if direction in ("higher", "lower") else "inconclusive"

    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    prov = ch.provenance()
    retrieved = prov.get("last_retrieved") or now

    print("  assay descriptions for subsampled groups", flush=True)
    sub_ids = [row["assay"] for arm_name in ("tcruzi", "kinase", "ldonovani")
               for row in arms[arm_name]["qc"]["subsample_log"]]
    desc_map = assay_descriptions(ch, sub_ids)
    subsample_descriptions = []
    for arm_name in ("tcruzi", "kinase", "ldonovani"):
        for row in arms[arm_name]["qc"]["subsample_log"]:
            info = desc_map.get(row["assay"]) or {}
            full = info.get("description") or ""
            subsample_descriptions.append({
                "arm": arm_name,
                "assay": row["assay"],
                "standard_type": row["standard_type"],
                "n_before": row["n_before"],
                "n_after": row["n_after"],
                "description": full,
                "description_short": short_desc(full),
                "assay_organism": info.get("assay_organism"),
                "document_chembl_id": info.get("document_chembl_id"),
                "confidence_score": info.get("confidence_score"),
            })
    kin_conf8 = organism_audit(kin_recs, conf, 8)
    tc_doc = document_dominance(tc_recs)
    small_tc = small_share(tc["rows"], 5)
    small_kin = small_share(kin["rows"], 5)

    def _pair_percent(n_part, n_tot):
        return (100.0 * n_part / n_tot) if n_tot else None

    tc_sim_n = int(sum(r["n_similar"] for r in tc["rows"]))
    kin_sim_n = int(sum(r["n_similar"] for r in kin["rows"]))
    tc_cliff_n = int(sum(r["n_cliffs"] for r in tc["rows"]))
    kin_cliff_n = int(sum(r["n_cliffs"] for r in kin["rows"]))
    tc_types = type_pair_counts(tc["rows"], assay_type)
    kin_types = type_pair_counts(kin["rows"], assay_type)
    tc_by_c = similar_by_confidence(tc["rows"], conf)
    kin_by_c = similar_by_confidence(kin["rows"], conf)
    modality = {
        "tcruzi_n_similar": tc_sim_n,
        "kinase_n_similar": kin_sim_n,
        "tcruzi_functional_n": tc_types.get("F", {}).get("n_similar", 0),
        "tcruzi_functional_percent": _pair_percent(tc_types.get("F", {}).get("n_similar", 0), tc_sim_n),
        "tcruzi_binding_n": tc_types.get("B", {}).get("n_similar", 0),
        "tcruzi_binding_percent": _pair_percent(tc_types.get("B", {}).get("n_similar", 0), tc_sim_n),
        "kinase_functional_n": kin_types.get("F", {}).get("n_similar", 0),
        "kinase_functional_percent": _pair_percent(kin_types.get("F", {}).get("n_similar", 0), kin_sim_n),
        "kinase_binding_n": kin_types.get("B", {}).get("n_similar", 0),
        "kinase_binding_percent": _pair_percent(kin_types.get("B", {}).get("n_similar", 0), kin_sim_n),
        "tcruzi_confidence1_n": tc_by_c.get("1", {}).get("n_similar", 0),
        "tcruzi_confidence1_percent": _pair_percent(tc_by_c.get("1", {}).get("n_similar", 0), tc_sim_n),
        "kinase_confidence8_n": kin_by_c.get("8", {}).get("n_similar", 0),
        "kinase_confidence8_percent": _pair_percent(kin_by_c.get("8", {}).get("n_similar", 0), kin_sim_n),
        "kinase_confidence9_n": kin_by_c.get("9", {}).get("n_similar", 0),
        "kinase_confidence9_cliffs": kin_by_c.get("9", {}).get("n_cliffs", 0),
    }
    if modality["kinase_confidence9_n"]:
        modality["kinase_confidence9_rate"] = (100.0 * modality["kinase_confidence9_cliffs"]
                                                / modality["kinase_confidence9_n"])
    identity_diag = {
        "tcruzi_stored_pairs": tc["pair_meta"]["n_identity_pairs_stored"],
        "tcruzi_stored_cliffs": tc["pair_meta"]["n_identity_cliffs_primary"],
        "kinase_stored_pairs": kin["pair_meta"]["n_identity_pairs_stored"],
        "kinase_stored_cliffs": kin["pair_meta"]["n_identity_cliffs_primary"],
        "tcruzi_primary_pairs": id_tc_tally["n_pairs"],
        "tcruzi_primary_cliffs": id_tc_tally["n_cliffs"],
        "kinase_primary_pairs": id_kin_tally["n_pairs"],
        "kinase_primary_cliffs": id_kin_tally["n_cliffs"],
        "tcruzi_counts_match": (id_tc_tally["n_pairs"] == tc["pair_meta"]["n_identity_pairs_stored"]
                                and id_tc_tally["n_cliffs"] == tc["pair_meta"]["n_identity_cliffs_primary"]),
        "kinase_counts_match": (id_kin_tally["n_pairs"] == kin["pair_meta"]["n_identity_pairs_stored"]
                                and id_kin_tally["n_cliffs"] == kin["pair_meta"]["n_identity_cliffs_primary"]),
        "tcruzi_identity_cliff_percent": (100.0 * id_tc_tally["n_cliffs"] / tc_cliff_n) if tc_cliff_n else None,
        "kinase_identity_cliff_percent": (100.0 * id_kin_tally["n_cliffs"] / kin_cliff_n) if kin_cliff_n else None,
    }
    prereg_rate = [s for s in sens if s.get("family") == "prereg_rate"]
    revision_rows = [s for s in sens if s.get("family") == "revision"]
    diagnostics = {
        "floors": floors,
        "small_groups_tcruzi": small_tc,
        "small_groups_kinase": small_kin,
        "identity": identity_diag,
        "modality": modality,
        "kinase_confidence8": kin_conf8,
        "dominant_document_tcruzi": tc_doc,
        "subsample_descriptions": subsample_descriptions,
        "n_prereg_rate": len(prereg_rate),
        "n_prereg_rate_sign_holds": sum(1 for s in prereg_rate if s["holds"]),
        "n_prereg_rate_interval_holds": sum(1 for s in prereg_rate if s.get("interval_holds")),
        "n_revision": len(revision_rows),
        "n_revision_sign_holds": sum(1 for s in revision_rows if s.get("sign_holds")),
        "n_revision_interval_holds": sum(1 for s in revision_rows if s.get("interval_holds")),
        "n_revision_bh_rejects": sum(1 for s in revision_rows if s.get("bh_rejects")),
        "n_assays_joined": len(conf),
        "promiscuity_n_compounds": len(promisc),
        "promiscuity_n_zero_targets": prom_n_zero,
        "promiscuity_max_targets": prom_max,
        "promiscuity_max_sali": prom_max_sali,
        "unweighted_excludes_zero": bool(uw_diff["ci"][0] > 0 or uw_diff["ci"][1] < 0),
    }

    def _public_floor(block):
        return {k: v for k, v in block.items() if k != "wa_pairs"}

    noise_public = {
        "stratum": "within_assay",
        "group_on": "parent_molecule_chembl_id",
        "drop_potential_duplicates": True,
        "max_group_size": FLOOR_MAX_GROUP,
        "n_boot": NOISE_BOOT,
        "seed": SEED,
        "note": ("The false-cliff rate is the fraction of same-compound within-assay replicate pairs "
                 "that reach the cut. It bounds a cliff call across that set. It is not subtracted "
                 "from any pair or any measurement."),
        "arms": {name: _public_floor(arm_floors[name]) for name in ("tcruzi", "kinase", "ldonovani")},
        "excess_at_1": excesses[DPOT],
        "excess_at_1_5": excesses[1.5],
        "excess_at_2": excesses[2.0],
    }
    n_widened = int(bool(primary.get("expanded_to_include_estimate")))
    n_widened += sum(1 for cut in excesses for ex in excesses[cut].values()
                     if ex.get("expanded_to_include_estimate"))
    n_widened += sum(1 for block in arm_floors.values() for point in block["by_cut"].values() if point.get("widened"))

    numbers = {
        "sim_primary": SIM_PRIMARY, "sim_low": SIM_LOW, "sim_high": SIM_HIGH, "dpot": DPOT,
        "radius": RADIUS_PRIMARY, "radius_alt": RADIUS_ALT, "nbits": NBITS,
        "min_mols": MIN_MOLS, "max_group": MAX_GROUP, "n_boot": N_BOOT, "seed": SEED,
        "frequent_hitter_bar": FREQUENT_HITTER_BAR, "pchembl_hit": PCHEMBL_HIT,
        "direction": direction, "decision_met": decision_met,
        "diff_estimate": primary["estimate"], "diff_ci_low": primary["ci"][0], "diff_ci_high": primary["ci"][1],
        "rate_ratio": ratio,
        "unweighted_tcruzi": uw_tc["estimate"], "unweighted_tcruzi_lo": uw_tc["ci"][0],
        "unweighted_tcruzi_hi": uw_tc["ci"][1],
        "unweighted_kinase": uw_kin["estimate"], "unweighted_kinase_lo": uw_kin["ci"][0],
        "unweighted_kinase_hi": uw_kin["ci"][1],
        "unweighted_diff": uw_diff["estimate"], "unweighted_diff_lo": uw_diff["ci"][0],
        "unweighted_diff_hi": uw_diff["ci"][1],
        "sali_tc_lo": tc_sali["ci"][0], "sali_tc_hi": tc_sali["ci"][1],
        "sali_tc_clusters": tc_sali.get("n_clusters"),
        "sali_kinase_median": kin_sali["median"], "sali_kinase_lo": kin_sali["ci"][0],
        "sali_kinase_hi": kin_sali["ci"][1], "sali_kinase_n": kin_sali["n"],
        "sali_kinase_clusters": kin_sali.get("n_clusters"),
        "replicate": {
            "tcruzi": {"n_molecules_with_replicates": tc["qc"]["n_molecules_with_replicates_in_included_groups"],
                       "n_range_ge_1": tc["qc"]["n_molecules_replicate_range_ge_1"],
                       "median_range": tc["qc"]["median_replicate_range"]},
            "kinase": {"n_molecules_with_replicates": kin["qc"]["n_molecules_with_replicates_in_included_groups"],
                       "n_range_ge_1": kin["qc"]["n_molecules_replicate_range_ge_1"],
                       "median_range": kin["qc"]["median_replicate_range"]},
            "ldonovani": {"n_molecules_with_replicates": ld["qc"]["n_molecules_with_replicates_in_included_groups"],
                          "n_range_ge_1": ld["qc"]["n_molecules_replicate_range_ge_1"],
                          "median_range": ld["qc"]["median_replicate_range"]},
        },
        "threshold_sweep": sweep,
        "n_sensitivity_holds": sum(1 for s in sens if s["holds"]),
        "n_sensitivity": len(sens),
        "diagnostics": diagnostics,
        "noise_floor": noise_public,
        "primary_raw_ci_low": primary["raw_ci"][0],
        "primary_raw_ci_high": primary["raw_ci"][1],
        "primary_interval_expanded": bool(primary["expanded_to_include_estimate"]),
        "n_intervals_expanded": n_widened,
        "pubchem": pubchem_check,
    }

    def _excess_finding(claim, ex, n_similar, rate_obj, rate_claim):
        if ex.get("estimate") is None or ex.get("ci_low") is None:
            return {"claim": rate_claim, "value": rate_obj["estimate"], "unit": "percent",
                    "ci": ci_text(rate_obj["ci"][0], rate_obj["ci"][1]),
                    "n": int(n_similar), "method": rate_obj.get("method")}
        return {"claim": claim, "value": ex["estimate"], "unit": "percentage points",
                "ci": ci_text(ex["ci_low"], ex["ci_high"]),
                "n": int(n_similar),
                "n_floor_pairs": ex.get("n_floor_pairs"),
                "n_floor_molecules": ex.get("n_floor_clusters"),
                "method": ex.get("method")}

    ex1 = excesses[DPOT]
    key_findings = [
        {"claim": "Difference in the pooled activity-cliff rate, Trypanosoma cruzi minus the human "
                  "protein-kinase comparator, among same-assay compound pairs with Morgan Tanimoto "
                  f">= {SIM_PRIMARY} and absolute pChEMBL difference >= {DPOT}. "
                  "This is the pre-registered arm difference, not the contrast against the within-assay floor.",
         "value": primary["estimate"], "unit": "percentage points",
         "ci": ci_text(primary["ci"][0], primary["ci"][1]),
         "n": int(tc_b["n_similar_pairs"] + kin_b["n_similar_pairs"]),
         "method": primary["method"],
         "effect_size": f"{primary['estimate']:+.4f} percentage points; rate ratio {ratio:.4f}"},
        _excess_finding(
            "Trypanosoma cruzi activity-cliff rate minus the within-assay false-cliff rate on the same "
            "targets, for same-assay compound pairs at Morgan Tanimoto >= 0.80 and absolute pChEMBL "
            "difference >= 1.0",
            ex1["tcruzi"], tc_b["n_similar_pairs"], tc_rate,
            "Pooled activity-cliff rate for Trypanosoma cruzi same-assay compound pairs at the "
            "pre-registered Morgan Tanimoto and pChEMBL thresholds"),
        _excess_finding(
            "Human protein-kinase activity-cliff rate minus the within-assay false-cliff rate on the "
            "same kinase targets, for same-assay compound pairs at the same Morgan Tanimoto and pChEMBL threshold",
            ex1["kinase"], kin_b["n_similar_pairs"], kin_rate,
            "Pooled activity-cliff rate for the human protein-kinase comparator arm at the same "
            "Tanimoto and pChEMBL thresholds"),
        {"claim": "Median SALI of Trypanosoma cruzi activity-cliff pairs, the structure-activity "
                  "landscape index of absolute pChEMBL difference divided by one minus Tanimoto",
         "value": tc_sali["median"], "unit": "SALI",
         "ci": ci_text(tc_sali["ci"][0], tc_sali["ci"][1]),
         "n": int(tc_sali["n"]),
         "method": tc_sali.get("method")},
        _excess_finding(
            "Leishmania donovani activity-cliff rate minus the within-assay false-cliff rate on the "
            "same targets, for same-assay compound pairs at the same Morgan Tanimoto and pChEMBL threshold",
            ex1["ldonovani"], ld_b["n_similar_pairs"], ld_rate,
            "Activity-cliff rate in the Leishmania donovani replication arm at the same "
            "Tanimoto and pChEMBL thresholds"),
    ]

    result = {
        "slug": "antiparasitic-activity-cliffs",
        "question": "Within antiparasitic bioactivity series against Trypanosoma cruzi, what fraction of "
                    "highly similar compound pairs (Tanimoto >= 0.8) differ in potency by at least one "
                    "log unit, and is that activity-cliff rate higher than in a comparator target class "
                    "with commercial medicinal chemistry behind it?",
        "status": status_s,
        "key_findings": key_findings,
        "numbers": numbers,
        "data": {
            "sources": [
                {"name": "ChEMBL activity (Trypanosoma cruzi)",
                 "query": "activity.json?target_organism=Trypanosoma cruzi&pchembl_value__isnull=false",
                 "n_records": tc_total, "retrieved_at": retrieved},
                {"name": "ChEMBL activity (human protein kinases EGFR, ABL1, CDK2, JAK2, BRAF, PIM1)",
                 "query": "activity.json?target_chembl_id__in=CHEMBL203,CHEMBL1862,CHEMBL301,CHEMBL2971,CHEMBL5145,CHEMBL2147&pchembl_value__isnull=false",
                 "n_records": kin_total, "retrieved_at": retrieved},
                {"name": "ChEMBL activity (Leishmania donovani)",
                 "query": "activity.json?target_organism=Leishmania donovani&pchembl_value__isnull=false",
                 "n_records": ld_total, "retrieved_at": retrieved},
                {"name": "ChEMBL target (comparator identifier resolution)",
                 "query": "target/{CHEMBL203,CHEMBL1862,CHEMBL301,CHEMBL2971,CHEMBL5145,CHEMBL2147}.json",
                 "n_records": len(resolved), "retrieved_at": retrieved},
                {"name": "ChEMBL assay (confidence_score and assay_organism for assays in the three pulls)",
                 "query": "assay.json?assay_chembl_id__in=<pulled assays>&only=confidence_score,assay_organism",
                 "n_records": len(conf), "retrieved_at": retrieved},
                {"name": "ChEMBL status (release identity)",
                 "query": "status.json", "n_records": 1, "retrieved_at": retrieved},
                {"name": "ChEMBL activity (replicate groups on each arm's targets)",
                 "query": "activity.json?target_chembl_id=<targets in the three arms>&pchembl_value__isnull=false",
                 "n_records": int(sum(arm_floors[a]["n_rows_pulled"] for a in arm_floors)),
                 "retrieved_at": retrieved},
                {"name": "PubChem assays by protein accession",
                 "query": "assay/target/accession/<cruzipain accession>/aids/JSON",
                 "n_records": int(pubchem_check.get("n_aids") or 0),
                 "retrieved_at": retrieved},
            ],
            "n_records_analysed": int(tc_b["n_molecule_slots"] + kin_b["n_molecule_slots"] + ld_b["n_molecule_slots"]),
            "datasets": [
                {"key": "chembl",
                 "title": "ChEMBL bioactivity database",
                 "version": version,
                 "release_date": release_date,
                 "url": "https://www.ebi.ac.uk/chembl/api/data",
                 "n_records": int(tc_total + kin_total + ld_total),
                 "doi_display": f"{version}, release date {release_date}, no separate dataset DOI; cited by API URL"},
                {"key": "openalex",
                 "title": "OpenAlex works (related-work search)",
                 "version": "api",
                 "url": "https://api.openalex.org",
                 "n_records": len(related),
                 "doi_display": "no dataset DOI; works cited individually"},
                {"key": "pubchem",
                 "title": "PubChem BioAssay",
                 "version": "PUG-REST",
                 "url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug",
                 "n_records": int(pubchem_check.get("n_aids") or 0),
                 "doi_display": "no dataset DOI; cited by API URL"},
            ],
            "arms": {"tcruzi": tc_b, "kinase": kin_b, "ldonovani": ld_b},
            "sali": {"tcruzi": {k2: v for k2, v in tc_sali.items() if k2 != "ci"},
                     "tcruzi_ci": list(tc_sali["ci"]),
                     "kinase": {k2: v for k2, v in kin_sali.items() if k2 != "ci"},
                     "kinase_ci": list(kin_sali["ci"])},
            "assay_filters": {
                "potency_field": "pchembl_value",
                "standard_relation": "=",
                "comparability_unit": "(assay_chembl_id, standard_type)",
                "assay_types_included": "all, recorded per row; not filtered in the primary analysis",
                "confidence_score": "joined and reported; not used as an inclusion filter, because T. cruzi phenotypic assays are whole-organism and carry a low score by construction",
                "fingerprint": f"Morgan radius {RADIUS_PRIMARY}, {NBITS} bits",
                "similarity_threshold": SIM_PRIMARY,
                "cliff_threshold_log_units": DPOT,
                "min_molecules_per_group": MIN_MOLS,
                "max_molecules_per_group": MAX_GROUP,
            },
            "implementation_cross_check": {
                "assay": big["assay"], "standard_type": big["standard_type"],
                "n_molecules": len(big["mols"]),
                "n_cliffs": int(top_row["n_cliffs"]), "n_similar": int(top_row["n_similar"]),
                "library_n_cliffs": int(lib["n_cliffs"]), "library_n_similar": int(lib["n_similar_pairs"]),
            },
            "promiscuity_check": promisc,
            "decision": {"rule": prereg["decision_rule"], "met": decision_met, "direction": direction,
                         "difference_pp": primary["estimate"],
                         "ci_pp": [primary["ci"][0], primary["ci"][1]]},
            "provenance": prov,
        },
        "sensitivity": sens,
        "limitations": [
            "ChEMBL records published assays, so inactive analogues are largely absent and every cliff rate is a lower bound on the discontinuity of the underlying series. That hole is not symmetric: kinase series publish weak analogues more often than phenotypic parasite screens, so missing inactives would raise the T. cruzi rate more than the kinase rate. An interval that includes 0 is not an equivalence result.",
            "The primary comparison is mixed-modality. Most T. cruzi similar pairs are functional whole-organism assays (confidence_score 1, no target assignment). Most kinase similar pairs are binding assays, and a large share are confidence_score 8 homologous assignments, many with a null assay_organism. target_organism Homo sapiens on the activity row is the assigned target, not proof the protein in the well was human. A confidence cut at 8 or 9 would delete the phenotypic T. cruzi set, so confidence_score is reported rather than used as a primary filter.",
            "The equal-weight mean of per-group rates is not the pre-registered estimand. Groups with few similar pairs sit at the extremes of the rate and can make that mean exclude 0 when the pair-weighted difference does not. The pair-weighted difference is the only inferential contrast.",
            "Pairs are formed only inside (assay, standard_type) groups of at least 10 molecules, and groups above 800 molecules are a seeded subsample. A no-cap rerun was not computed because pair counts grow with the square of group size. Assays that share a paper are still dependent, so the assay-clustered interval can remain somewhat narrow.",
            "PubChem was asked only for the cruzipain AID count. That count is not a second cliff rate. The L. donovani arm repeats the pipeline inside the same ChEMBL curation. Confidence is the confidence that the pre-registered arm-difference interval includes 0, not a confidence that each cliff rate exceeds its floor and not a claim that the landscapes are equivalent.",
            "The within-assay false-cliff rate is the null for a 1-log cliff call on these targets. It folds assay-format differences together with transcription error, and it is not subtracted from any pair. Groups with more than 12 measurements of one molecule are refused by the replicate module and their within-assay pairs are counted separately rather than folded into the rate. Identity-fingerprint cliffs can be stereoisomers, salts or registry duplicates, because the Morgan fingerprint does not set a chirality flag. The promiscuity audit is a diagnostic on a few high-SALI pairs. PAINS flags were derived on AlphaScreen data and are an extrapolation on phenotypic parasite assays. Percentile limits that excluded a point estimate were widened until they contained it; raw limits are stored.",
        ],
        "confidence": confidence,
        "figures": [
            {"file": "figures/cliff_rate_by_arm.png",
             "caption": "Circles are the similar-pair cliff rate with an assay-clustered 95% interval. Squares are the within-assay false-cliff rate on that arm's own targets, with a molecule-clustered 95% interval. The two percentages use different denominators."},
            {"file": "figures/threshold_sweep.png",
             "caption": "Cliff rate at Tanimoto 0.70, 0.80 and 0.85. Error bars are assay-clustered 95% intervals at those three cuts only."},
            {"file": "figures/per_assay_rates.png",
             "caption": "Cliff rate of each comparability group against the number of similar pairs it contributes. Dashed lines are the pair-weighted pooled rates. Dotted vertical lines mark 10 and 20 similar pairs. Groups to the left sit at the extremes of the rate axis and pull an equal-weight mean."},
            {"file": "figures/sensitivity_forest.png",
             "caption": "Arm difference in cliff rate for the primary comparison, the pre-registered checks, and the exploratory slices including IC50-only and Ki-only. The line at 0 is no difference. An interval that crosses 0 does not establish an arm difference. The noise-floor contrast is a different estimand and is not on this figure."},
        ],
        "countries": list(ISO2),
        "related_work": related,
        "capability_gaps": [
            "matched molecular pairs are implemented in biotech.chem.matched_pairs but were not computed; a cliff here is still a fingerprint neighbourhood",
            "a full PubChem within-assay Tanimoto cliff panel was not computed; only the cruzipain AID count was retrieved",
        ],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path=str(prereg_path),
                           extra={"seed": SEED, "decision_rule_met": decision_met, "direction": direction}),
        "runtime_s": round(time.time() - t0, 1),
        "model": "grok-4.7",
    }
    # Runtime is stamped just before writing; brief rendering is negligible and uses this value only if cited.
    result_path = out / "result.json"
    result_path.write_text(json.dumps(result, indent=2, allow_nan=False))
    brief = render_brief(result)
    (out / "brief.md").write_text(brief)
    errs = validate_result(result_path)
    print("validator:", "OK" if not errs else "\n".join(errs), flush=True)
    print(f"PRIMARY direction={direction} diff={primary['estimate']:.4f} "
          f"CI [{primary['ci'][0]:.4f}, {primary['ci'][1]:.4f}] met={decision_met}", flush=True)
    print(f"T. cruzi {tc_rate['estimate']:.4f} [{tc_rate['ci'][0]:.4f}, {tc_rate['ci'][1]:.4f}] "
          f"n={tc_b['n_similar_pairs']} clusters={tc_b['n_assay_clusters']}", flush=True)
    print(f"kinase   {kin_rate['estimate']:.4f} [{kin_rate['ci'][0]:.4f}, {kin_rate['ci'][1]:.4f}] "
          f"n={kin_b['n_similar_pairs']} clusters={kin_b['n_assay_clusters']}", flush=True)
    print(f"L. don   {ld_rate['estimate']:.4f} [{ld_rate['ci'][0]:.4f}, {ld_rate['ci'][1]:.4f}] "
          f"n={ld_b['n_similar_pairs']} clusters={ld_b['n_assay_clusters']}", flush=True)
    print(f"SALI tc {tc_sali['median']:.4f} kin {kin_sali['median']:.4f}", flush=True)
    print(f"sensitivity holds {numbers['n_sensitivity_holds']}/{len(sens)} confidence {confidence}", flush=True)
    print(f"runtime {result['runtime_s']}s", flush=True)
    if errs:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
