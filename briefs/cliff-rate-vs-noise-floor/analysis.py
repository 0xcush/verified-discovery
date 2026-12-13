#!/usr/bin/env python3
"""Within-assay activity-cliff rate against the same-assay measurement floor.

The primary contrast is analogue cliff rate minus same-compound false-cliff rate,
both formed inside one assay, on Trypanosoma cruzi functional assays. Identical
fingerprints are counted and left out of the cliff rate. The floor is not
subtracted from any pair.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, "lib")

from bio.chembl import ChEMBL  # noqa: E402
from bio.pubchem import PubChem  # noqa: E402
from biotech import chem, stats  # noqa: E402
from biotech.chem import activity_cliffs  # noqa: E402
from biotech.replicates import (  # noqa: E402
    PANEL_MEASURED,
    POTENCY_TYPES,
    STRATA,
    false_cliff_rate,
    replicate_groups,
    replicate_pairs,
)
from latam import plot  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import search_works  # noqa: E402

SEED = 7
N_BOOT = 800
MAX_MOLS = 350
SIM_THRESHOLD = 0.8
PRIMARY_CUT = 1.0
CUTS = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0)
MIN_FLOOR_CLUSTERS = 10
MAX_GROUP_SIZE = 12
MAX_PUBCHEM = 6
FP_RADIUS = 2
FP_BITS = 2048

HUMAN_TARGETS = {
    "CHEMBL204": "Prothrombin (thrombin)",
    "CHEMBL244": "Coagulation factor X",
    "CHEMBL279": "VEGFR2 / KDR",
    "CHEMBL233": "mu opioid receptor",
    "CHEMBL217": "Dopamine D2 receptor",
    "CHEMBL240": "hERG / KCNH2",
}
PHEN_TYPES = ("IC50", "EC50")
KEEP_FIELDS = (
    "activity_id", "assay_chembl_id", "document_chembl_id", "document_year",
    "molecule_chembl_id", "parent_molecule_chembl_id", "canonical_smiles",
    "pchembl_value", "potential_duplicate", "standard_type", "standard_relation",
    "standard_units", "standard_value", "src_id", "assay_variant_mutation",
    "assay_variant_accession", "target_chembl_id", "target_organism",
    "molecule_pref_name", "confidence_score", "assay_type", "data_validity_comment",
)


def _f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def slim(rows):
    out = []
    for a in rows:
        out.append({k: a.get(k) for k in KEEP_FIELDS})
    return out


def filter_rows(rows, standard_types, drop_duplicates, min_confidence=None):
    """Client-side filters mirrored from biotech.replicates.replicate_groups."""
    wanted = set(standard_types)
    info = Counter()
    kept = []
    for a in rows:
        info["n_in"] += 1
        if (a.get("standard_relation") or "").strip() != "=":
            info["n_dropped_censored"] += 1
            continue
        st = (a.get("standard_type") or "").strip()
        if st not in wanted:
            info["n_dropped_other_standard_type"] += 1
            continue
        flagged = int(a.get("potential_duplicate") or 0)
        if flagged:
            info["n_flagged_potential_duplicate"] += 1
        if drop_duplicates and flagged:
            info["n_dropped_potential_duplicate"] += 1
            continue
        if a.get("assay_variant_mutation") or a.get("assay_variant_accession"):
            info["n_dropped_variant_assay"] += 1
            continue
        units = (a.get("standard_units") or "").strip()
        if units != "nM":
            info["n_dropped_units"] += 1
            continue
        if min_confidence is not None:
            cs = a.get("confidence_score")
            if cs is None or float(cs) < float(min_confidence):
                info["n_dropped_low_confidence"] += 1
                continue
        p = _f(a.get("pchembl_value"))
        if p is None:
            info["n_dropped_unparseable"] += 1
            continue
        parent = a.get("parent_molecule_chembl_id")
        if not parent or not a.get("assay_chembl_id") or not a.get("document_chembl_id"):
            info["n_dropped_unparseable"] += 1
            continue
        if not a.get("target_chembl_id"):
            info["n_no_target"] += 1
        if a.get("data_validity_comment"):
            info["n_with_data_validity_comment"] += 1
        rec = dict(a)
        rec["pchembl"] = p
        rec["standard_type"] = st
        rec["standard_units"] = units
        rec["_parent"] = parent
        kept.append(rec)
    info["n_kept"] = len(kept)
    return kept, dict(info)


def build_groups(rows, label):
    """Replicate groups shaped for replicate_pairs. Target id comes from the row."""
    buckets = defaultdict(list)
    for r in rows:
        tid = r.get("target_chembl_id")
        if not tid:
            continue
        buckets[(r["_parent"], tid, r["standard_type"])].append(r)
    groups = []
    for key, ms in sorted(buckets.items(), key=lambda kv: (str(kv[0][0]), str(kv[0][1]), kv[0][2])):
        if len(ms) < 2:
            continue
        ms = sorted(ms, key=lambda r: (str(r.get("document_chembl_id")), str(r.get("assay_chembl_id")),
                                       r.get("activity_id") or 0))
        vals = [m["pchembl"] for m in ms]
        groups.append({
            "group_key": key,
            "molecule": key[0],
            "target_chembl_id": key[1],
            "standard_type": key[2],
            "n": len(ms),
            "n_assays": len({m["assay_chembl_id"] for m in ms}),
            "n_documents": len({m["document_chembl_id"] for m in ms}),
            "pchembl_min": min(vals),
            "pchembl_max": max(vals),
            "range": max(vals) - min(vals),
            "sd": float(np.std(vals, ddof=1)) if len(vals) > 1 else None,
            "measurements": [{
                "pchembl": m["pchembl"],
                "assay_chembl_id": m["assay_chembl_id"],
                "document_chembl_id": m["document_chembl_id"],
                "document_year": m.get("document_year"),
                "standard_value": m.get("standard_value"),
                "standard_units": m.get("standard_units"),
                "src_id": m.get("src_id"),
                "activity_id": m.get("activity_id"),
                "molecule_chembl_id": m.get("molecule_chembl_id"),
                "potential_duplicate": int(m.get("potential_duplicate") or 0),
            } for m in ms],
        })
    return {
        "target_chembl_id": label,
        "groups": groups,
        "info": {
            "target_chembl_id": label,
            "n_rows_pulled": len(rows),
            "truncated": False,
            "empty_reason": None if groups else "target_has_no_replicate_groups",
            "n_groups": len(groups),
        },
    }


def _fp(smiles, cache):
    if smiles in cache:
        return cache[smiles]
    fp = chem.fingerprint(smiles, "morgan", FP_RADIUS, FP_BITS) if smiles else None
    cache[smiles] = fp
    return fp


def assay_molecule_table(rows):
    """One median potency and one SMILES per parent inside an assay and standard type."""
    buckets = defaultdict(list)
    for r in rows:
        buckets[(r["assay_chembl_id"], r["standard_type"])].append(r)
    tables = []
    for (assay, stype), ms in buckets.items():
        by_parent = defaultdict(list)
        for m in ms:
            by_parent[m["_parent"]].append(m)
        mols = []
        n_salt_smiles = 0
        for parent, group in by_parent.items():
            pots = [g["pchembl"] for g in group]
            own = [g.get("canonical_smiles") for g in group
                   if g.get("molecule_chembl_id") == parent and g.get("canonical_smiles")]
            any_s = [g.get("canonical_smiles") for g in group if g.get("canonical_smiles")]
            if own:
                smiles = Counter(own).most_common(1)[0][0]
            elif any_s:
                smiles = Counter(any_s).most_common(1)[0][0]
                n_salt_smiles += 1
            else:
                smiles = None
            names = [g.get("molecule_pref_name") for g in group if g.get("molecule_pref_name")]
            mols.append({
                "parent": parent,
                "pchembl": float(np.median(pots)),
                "smiles": smiles,
                "pref_name": names[0] if names else None,
                "n_rows": len(group),
            })
        tables.append({
            "assay": assay,
            "standard_type": stype,
            "molecules": mols,
            "n_salt_smiles": n_salt_smiles,
        })
    return tables


def similar_pairs_for_tables(tables, cache, subsample=False, rng=None):
    """Morgan pairs inside each assay group. Identical fingerprints are flagged, not dropped here."""
    from rdkit import DataStructs

    pairs = []
    oversized = []
    n_failed = 0
    n_salt = 0
    n_groups_used = 0
    n_parents_used = 0
    for table in tables:
        mols = list(table["molecules"])
        n_salt += table["n_salt_smiles"]
        if len(mols) < 2:
            continue
        if len(mols) > MAX_MOLS:
            oversized.append({
                "assay": table["assay"],
                "standard_type": table["standard_type"],
                "n_parents": len(mols),
                "n_rows": int(sum(m["n_rows"] for m in mols)),
            })
            if not subsample:
                continue
            idx = rng.choice(len(mols), size=MAX_MOLS, replace=False)
            idx = sorted(int(i) for i in idx)
            mols = [mols[i] for i in idx]
        fps, pots, parents, smis = [], [], [], []
        for m in mols:
            fp = _fp(m["smiles"], cache)
            if fp is None:
                n_failed += 1
                continue
            fps.append(fp)
            pots.append(m["pchembl"])
            parents.append(m["parent"])
            smis.append(m["smiles"])
        n = len(fps)
        if n < 2:
            continue
        n_groups_used += 1
        n_parents_used += n
        seen = Counter(smis)
        n_dup_smiles = sum(c - 1 for c in seen.values() if c > 1)
        for i in range(n):
            sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
            for off, sim in enumerate(sims):
                if sim < SIM_THRESHOLD:
                    continue
                j = i + 1 + off
                identical = sim >= 1.0
                a, b = parents[i], parents[j]
                cluster = a if str(a) <= str(b) else b
                pairs.append({
                    "delta": abs(pots[i] - pots[j]),
                    "identical": bool(identical),
                    "same_smiles": smis[i] == smis[j],
                    "cluster": str(cluster),
                    "assay": table["assay"],
                    "standard_type": table["standard_type"],
                    "n_dup_smiles_in_group": n_dup_smiles,
                })
    return {
        "pairs": pairs,
        "oversized": oversized,
        "n_failed_smiles": n_failed,
        "n_salt_smiles": n_salt,
        "n_groups_used": n_groups_used,
        "n_parents_used": n_parents_used,
    }


def _cluster_kn(flags, clusters):
    kn = defaultdict(lambda: [0, 0])
    for flag, cl in zip(flags, clusters):
        kn[cl][0] += int(flag)
        kn[cl][1] += 1
    return kn


def boot_proportion(kn, n_boot=N_BOOT):
    keys = list(kn)
    data = [(kn[k][0], kn[k][1]) for k in keys]
    def stat(sample):
        trials = sum(t[1] for t in sample)
        if trials == 0:
            return float("nan")
        return sum(t[0] for t in sample) / trials
    boot = stats.bootstrap_ci(data, stat, n_boot=n_boot, seed=SEED, cluster=keys)
    return boot


def boot_contrast(cliff_kn, noise_kn, ratio=False, n_boot=N_BOOT):
    data, clusters = [], []
    for i, (cl, kn) in enumerate(cliff_kn.items()):
        data.append(("c", kn[0], kn[1]))
        clusters.append(("c", i, cl))
    for i, (cl, kn) in enumerate(noise_kn.items()):
        data.append(("n", kn[0], kn[1]))
        clusters.append(("n", i, cl))
    def stat(sample):
        ck = cn = nk = nn = 0
        for kind, k, n in sample:
            if kind == "c":
                ck += k
                cn += n
            else:
                nk += k
                nn += n
        if cn == 0 or nn == 0:
            return float("nan")
        cliff = ck / cn
        floor = nk / nn
        if ratio:
            if cliff == 0:
                return float("nan")
            return floor / cliff
        return cliff - floor
    return stats.bootstrap_ci(data, stat, n_boot=n_boot, seed=SEED, cluster=clusters)


def boot_median(groups, n_boot=N_BOOT):
    """groups: list of (cluster, list of deltas)."""
    data = [g[1] for g in groups]
    clusters = [g[0] for g in groups]
    def stat(sample):
        vals = [x for g in sample for x in g]
        if not vals:
            return float("nan")
        return float(np.median(vals))
    return stats.bootstrap_ci(data, stat, n_boot=n_boot, seed=SEED, cluster=clusters)


def _zero_width(boot):
    if not boot or "ci" not in boot:
        return True
    lo, hi = boot["ci"]
    if not (math.isfinite(float(lo)) and math.isfinite(float(hi))):
        return True
    return float(hi) - float(lo) <= 1e-12


def pair_wilson(k, n):
    """Binomial Wilson interval on pairs. Not a cluster bootstrap."""
    n = int(n)
    k = int(k)
    if n <= 0:
        return None
    w = stats.wilson_ci(k, n, conf=0.95)
    lo, hi = float(w["ci"][0]), float(w["ci"][1])
    return {
        "k": k,
        "n": n,
        "estimate": k / n,
        "ci": [lo, hi],
        "ci_text": f"[{lo:.4f}, {hi:.4f}] 95%",
        "method": "Wilson score interval on pairs",
    }


def _not_estimable_contrast(reason, estimate, n_units, n):
    est = None
    if estimate is not None and math.isfinite(float(estimate)):
        est = float(estimate)
    return {
        "estimate": est,
        "ci": None,
        "ci_text": None,
        "n": int(n or 0),
        "n_units": int(n_units or 0),
        "n_valid": 0,
        "width": None,
        "degenerate": True,
        "bootstrap_degenerate": True,
        "not_estimable": True,
        "contains_estimate": False,
        "excludes_zero": False,
        "method": reason,
        "reason": reason,
        "seed": SEED,
        "n_boot": N_BOOT,
    }


def _shifted_contrast(cliff_pack, floor_pack, raw_c):
    """Cliff interval minus a floor that the cluster bootstrap cannot move.

    The floor estimate is zero and every resample stays there, so a joint percentile
    interval copies the cliff interval and drops the floor's uncertainty. The lower
    bound subtracts the floor's one-sided Wilson upper (already on ``floor_pack``).
    """
    lo = float(cliff_pack["ci"][0]) - float(floor_pack["ci"][1])
    hi = float(cliff_pack["ci"][1]) - float(floor_pack["ci"][0])
    est = float(cliff_pack["estimate"]) - float(floor_pack["estimate"])
    width = hi - lo
    return {
        "estimate": est,
        "ci": [lo, hi],
        "ci_text": f"[{lo:.4f}, {hi:.4f}] 95%",
        "n": int(raw_c.get("n") or 0),
        "n_units": int(cliff_pack["n_units"]) + int(floor_pack["n_units"]),
        "n_valid": int(cliff_pack.get("n_valid") or 0),
        "width": width,
        "degenerate": bool(width <= 0 or not math.isfinite(width)),
        "bootstrap_degenerate": False,
        "not_estimable": False,
        "contains_estimate": bool(math.isfinite(lo) and math.isfinite(hi) and lo - 1e-9 <= est <= hi + 1e-9),
        "excludes_zero": bool(math.isfinite(lo) and math.isfinite(hi) and (lo > 0 or hi < 0)),
        "method": (
            "cliff cluster-bootstrap interval shifted by the floor Wilson upper bound, "
            "because the floor cluster bootstrap has zero width"
        ),
        "seed": SEED,
        "n_boot": N_BOOT,
    }


def pack_boot(boot):
    lo, hi = boot["ci"]
    lo, hi = float(lo), float(hi)
    est = float(boot["estimate"])
    n_units = int(boot.get("n_units") or boot.get("n") or 0)
    width = hi - lo
    method = boot.get("method")
    bootstrap_degenerate = False
    # A percentile interval of zero width is not a 95% interval. It happens when every
    # cluster is 0, so resampling cannot move the rate. Replace it with a one-sided
    # Wilson upper bound on the cluster count and say so.
    if est == 0.0 and width <= 0 and n_units > 0:
        hi = float(stats.wilson_ci(0, n_units, conf=0.95)["ci"][1])
        lo = 0.0
        width = hi - lo
        bootstrap_degenerate = True
        method = ("one-sided Wilson upper bound on molecule clusters, because every pair is below "
                  "the cut and the cluster percentile bootstrap has zero width")
    return {
        "estimate": est,
        "ci": [lo, hi],
        "ci_text": f"[{lo:.4f}, {hi:.4f}] 95%",
        "n": int(boot.get("n") or 0),
        "n_units": n_units,
        "n_valid": int(boot.get("n_valid") or 0),
        "width": width,
        "degenerate": bool(width <= 0 or not math.isfinite(width)),
        "bootstrap_degenerate": bootstrap_degenerate,
        "contains_estimate": bool(math.isfinite(lo) and math.isfinite(hi) and lo - 1e-9 <= est <= hi + 1e-9),
        "excludes_zero": bool(math.isfinite(lo) and math.isfinite(hi) and (lo > 0 or hi < 0)),
        "method": method,
        "seed": SEED,
        "n_boot": N_BOOT,
    }


def stratum_packs(pairs):
    out = {}
    for stratum in STRATA:
        ps = [p for p in pairs if p["stratum"] == stratum]
        if not ps:
            out[stratum] = {"n_pairs": 0, "n_units": 0, "empty_reason": "no_pairs_in_stratum"}
            continue
        flags = [1.0 if p["abs_delta"] >= PRIMARY_CUT else 0.0 for p in ps]
        clusters = [p["cluster"] for p in ps]
        kn = _cluster_kn(flags, clusters)
        rate = pack_boot(boot_proportion(kn))
        grouped = defaultdict(list)
        for p in ps:
            grouped[p["cluster"]].append(p["abs_delta"])
        med = pack_boot(boot_median(list(grouped.items())))
        out[stratum] = {
            "n_pairs": len(ps),
            "n_units": len(kn),
            "k": int(sum(flags)),
            "rate": rate,
            "median_abs_delta": med,
            "exact_tie_fraction": float(sum(1 for p in ps if p["exact_value_tie"]) / len(ps)),
        }
    return out


def _rate_pack(flags, clusters):
    if not clusters:
        return None
    kn = _cluster_kn(flags, clusters)
    if not kn:
        return None
    pack = pack_boot(boot_proportion(kn))
    pack["k"] = int(sum(flags))
    pack["n_pairs"] = int(len(flags))
    return pack


def floor_assay_overlap(sim, within, oversized, cut=PRIMARY_CUT):
    """Cliff pairs that sit in assays which also supply a within-assay replicate.

    The primary contrast pools every included assay. This object is the overlap,
    the cliff rate on that overlap, and leave-one-out floors for the assay and
    the molecule cluster that hold the most one-log replicate pairs.
    """
    floor_assays = sorted({p["assay_a"] for p in within})
    floor_set = set(floor_assays)
    struct = [p for p in sim["pairs"] if not p["identical"]]
    in_floor = [p for p in struct if p["assay"] in floor_set]
    k_all = int(sum(1 for p in struct if p["delta"] >= cut))
    k_in = int(sum(1 for p in in_floor if p["delta"] >= cut))
    hits = [p for p in within if p["abs_delta"] >= cut]
    by_assay = Counter(p["assay_a"] for p in hits)
    by_cluster = Counter(str(p["cluster"]) for p in hits)
    top_assay, top_assay_k = (by_assay.most_common(1)[0] if by_assay else (None, 0))
    top_cl, top_cl_k = (by_cluster.most_common(1)[0] if by_cluster else (None, 0))
    dom = {"molecule": None, "target_chembl_id": None, "standard_type": None, "n_pairs": 0}
    if top_cl is not None:
        for p in within:
            if str(p["cluster"]) == top_cl:
                dom = {
                    "molecule": p["molecule"],
                    "target_chembl_id": p["target_chembl_id"],
                    "standard_type": p["standard_type"],
                    "n_pairs": dom["n_pairs"] + 1,
                }
    restricted_cliff = _rate_pack(
        [1.0 if p["delta"] >= cut else 0.0 for p in in_floor],
        [p["cluster"] for p in in_floor],
    )
    noise_flags = [1.0 if p["abs_delta"] >= cut else 0.0 for p in within]
    noise_clusters = [p["cluster"] for p in within]
    noise_kn = _cluster_kn(noise_flags, noise_clusters) if within else {}
    restricted_contrast = None
    if restricted_cliff and noise_kn:
        cliff_kn = _cluster_kn(
            [1.0 if p["delta"] >= cut else 0.0 for p in in_floor],
            [p["cluster"] for p in in_floor],
        )
        raw = boot_contrast(cliff_kn, noise_kn, ratio=False)
        if not _zero_width(raw):
            restricted_contrast = pack_boot(raw)
        else:
            restricted_contrast = _not_estimable_contrast(
                "not estimable: the overlap-restricted contrast bootstrap has zero width",
                float(restricted_cliff["estimate"]) - (sum(noise_flags) / len(within) if within else 0.0),
                int(raw.get("n_units") or 0), int(raw.get("n") or 0),
            )
    assay_floor = _rate_pack(noise_flags, [p["assay_a"] for p in within])

    def _leave(kept, label_id):
        flags = [1.0 if p["abs_delta"] >= cut else 0.0 for p in kept]
        clusters = [p["cluster"] for p in kept]
        rate = _rate_pack(flags, clusters)
        return {
            "dropped": label_id,
            "n_pairs_remaining": len(kept),
            "k_remaining": int(sum(flags)),
            "n_clusters_remaining": len(set(clusters)),
            "rate": rate,
        }

    leave_assay = _leave(
        [p for p in within if p["assay_a"] != top_assay], top_assay,
    ) if top_assay else None
    leave_mol = _leave(
        [p for p in within if str(p["cluster"]) != top_cl], dom["molecule"],
    ) if top_cl else None
    over_keys = {(o["assay"], o["standard_type"]): int(o["n_parents"]) for o in oversized}
    over_counts = Counter()
    for p in within:
        key = (p["assay_a"], p["standard_type"])
        if key in over_keys:
            over_counts[key] += 1
    largest_over = None
    if over_counts:
        key, n_pairs = over_counts.most_common(1)[0]
        largest_over = {
            "assay": key[0],
            "standard_type": key[1],
            "n_floor_pairs": int(n_pairs),
            "n_parents": over_keys[key],
        }
    return {
        "n_floor_assays": len(floor_assays),
        "floor_assay_ids": floor_assays,
        "n_structural_similar": len(struct),
        "k_cliffs": k_all,
        "n_structural_in_floor_assays": len(in_floor),
        "k_cliffs_in_floor_assays": k_in,
        "n_cliffs_outside_floor_assays": k_all - k_in,
        "n_false_cliffs": len(hits),
        "n_floor_pairs": len(within),
        "dominant_false_cliff_assay": top_assay,
        "k_false_cliffs_in_dominant_assay": int(top_assay_k),
        "dominant_molecule": dom["molecule"],
        "dominant_target": dom["target_chembl_id"],
        "dominant_standard_type": dom["standard_type"],
        "k_false_cliffs_in_dominant_cluster": int(top_cl_k),
        "n_pairs_in_dominant_cluster": int(dom["n_pairs"]),
        "restricted_cliff": restricted_cliff,
        "restricted_contrast": restricted_contrast,
        "assay_clustered_floor": assay_floor,
        "leave_one_assay": leave_assay,
        "leave_one_molecule": leave_mol,
        "n_floor_pairs_in_oversized_cliff_assays": int(sum(over_counts.values())),
        "largest_oversized_floor_assay": largest_over,
    }


def cross_document_pool(paired, census):
    """Included cross-document pairs plus enumerated pairs the size cap refused.

    Groups above 800 measurements are counted as not enumerated and are absent
    from the pooled rate.
    """
    ps = [p for p in paired["pairs"] if p["stratum"] == "cross_document"]
    included_kn = _cluster_kn(
        [1.0 if p["abs_delta"] >= PRIMARY_CUT else 0.0 for p in ps],
        [str(p["cluster"]) for p in ps],
    ) if ps else {}
    refused_kn = {}
    n_not_enum = 0
    for g in census["groups"]:
        if not g.get("cross_document_enumerated"):
            n_not_enum += 1
            continue
        n = int(g.get("n_cross_document") or 0)
        if n <= 0:
            continue
        key = f"refused|{g['molecule']}|{g['target_chembl_id']}|{g['standard_type']}"
        refused_kn[key] = [int(g.get("k_cross_document") or 0), n]
    merged = dict(included_kn)
    merged.update(refused_kn)

    def summarize(kn):
        if not kn:
            return None
        k = int(sum(v[0] for v in kn.values()))
        n = int(sum(v[1] for v in kn.values()))
        pack = pack_boot(boot_proportion(kn))
        pack["k"] = k
        pack["n_pairs"] = n
        return pack

    return {
        "included": summarize(included_kn),
        "refused_enumerated": summarize(refused_kn),
        "pooled": summarize(merged),
        "n_refused_groups_not_enumerated": n_not_enum,
    }


def cliff_side(sim, cut, cluster_field):
    struct = [p for p in sim["pairs"] if not p["identical"]]
    ident = [p for p in sim["pairs"] if p["identical"]]
    flags = [1.0 if p["delta"] >= cut else 0.0 for p in struct]
    clusters = [p[cluster_field] for p in struct]
    kn = _cluster_kn(flags, clusters) if struct else {}
    return {
        "n_similar": len(sim["pairs"]),
        "n_identical_pairs": len(ident),
        "n_identical_cliffs": int(sum(1 for p in ident if p["delta"] >= cut)),
        "n_same_smiles_identical": int(sum(1 for p in ident if p["same_smiles"])),
        "n_structural_similar": len(struct),
        "k": int(sum(flags)) if flags else 0,
        "kn": kn,
        "n_units": len(kn),
    }


def refused_census(groups_obj, name_by_parent):
    """Count pairs the size cap refused, split by stratum. Within-assay pairs are exact.

    Cross-document pairs are enumerated only for groups of at most 800 measurements.
    Larger groups keep the combinatorial pair count and a null hit count.
    """
    rows_out = []
    totals = Counter()
    for g in groups_obj["groups"]:
        if g["n"] <= MAX_GROUP_SIZE:
            continue
        ms = g["measurements"]
        by_assay = defaultdict(list)
        for m in ms:
            by_assay[m["assay_chembl_id"]].append(m["pchembl"])
        n_within = k_within = 0
        for vals in by_assay.values():
            for i in range(len(vals)):
                for j in range(i + 1, len(vals)):
                    n_within += 1
                    if abs(vals[i] - vals[j]) >= PRIMARY_CUT:
                        k_within += 1
        n_cross = k_cross = n_same_doc = k_same_doc = 0
        enumerated = g["n"] <= 800
        if enumerated:
            for i in range(len(ms)):
                for j in range(i + 1, len(ms)):
                    a, b = ms[i], ms[j]
                    if a["assay_chembl_id"] == b["assay_chembl_id"]:
                        continue
                    hit = abs(b["pchembl"] - a["pchembl"]) >= PRIMARY_CUT
                    if a["document_chembl_id"] == b["document_chembl_id"]:
                        n_same_doc += 1
                        k_same_doc += int(hit)
                    else:
                        n_cross += 1
                        k_cross += int(hit)
        else:
            n_cross = None
            k_cross = None
        rec = {
            "molecule": g["molecule"],
            "pref_name": name_by_parent.get(g["molecule"]),
            "target_chembl_id": g["target_chembl_id"],
            "standard_type": g["standard_type"],
            "n_measurements": g["n"],
            "n_pairs_would_be": g["n"] * (g["n"] - 1) // 2,
            "n_within_assay": n_within,
            "k_within_assay": k_within,
            "n_cross_document": n_cross,
            "k_cross_document": k_cross,
            "n_cross_assay_same_document": n_same_doc if enumerated else None,
            "k_cross_assay_same_document": k_same_doc if enumerated else None,
            "cross_document_enumerated": enumerated,
        }
        rows_out.append(rec)
        totals["n_groups"] += 1
        totals["n_pairs_would_be"] += rec["n_pairs_would_be"]
        totals["n_within_assay"] += n_within
        totals["k_within_assay"] += k_within
        if enumerated:
            totals["n_cross_document"] += n_cross
            totals["k_cross_document"] += k_cross
            totals["n_groups_cross_enumerated"] += 1
    rows_out.sort(key=lambda r: -r["n_pairs_would_be"])
    return {"groups": rows_out, "totals": dict(totals)}


def subsample_refused_floor(groups_obj):
    """Seeded draw of MAX_GROUP_SIZE measurements from each refused group, then the floor.

    This does not replace the primary floor. It asks what the cross-document rate does
    once the reference-compound groups are allowed in as a fixed-size subsample.
    """
    rng = np.random.default_rng(SEED + 17)
    rebuilt = []
    n_sub = 0
    for g in groups_obj["groups"]:
        if g["n"] <= MAX_GROUP_SIZE:
            rebuilt.append(g)
            continue
        idx = sorted(int(i) for i in rng.choice(g["n"], size=MAX_GROUP_SIZE, replace=False))
        ng = dict(g)
        ng["measurements"] = [g["measurements"][i] for i in idx]
        ng["n"] = MAX_GROUP_SIZE
        vals = [m["pchembl"] for m in ng["measurements"]]
        ng["pchembl_min"] = min(vals)
        ng["pchembl_max"] = max(vals)
        ng["range"] = max(vals) - min(vals)
        rebuilt.append(ng)
        n_sub += 1
    if n_sub == 0:
        return {"n_groups_subsampled": 0, "empty_reason": "no_refused_groups"}
    paired = replicate_pairs({"groups": rebuilt, "info": groups_obj.get("info") or {}},
                             max_group_size=MAX_GROUP_SIZE)
    strata = stratum_packs(paired["pairs"])
    return {
        "n_groups_subsampled": n_sub,
        "seed": SEED + 17,
        "draw_size": MAX_GROUP_SIZE,
        "n_pairs": paired["info"]["n_pairs"],
        "strata_counts": paired["info"]["strata_counts"],
        "within_assay": (strata.get("within_assay") or {}).get("rate"),
        "cross_document": (strata.get("cross_document") or {}).get("rate"),
        "note": ("Each refused group contributes a seeded sample of measurements, not its full pair set. "
                 "The primary floor still excludes those groups."),
    }


def analyse_arm(name, rows, standard_types, drop_duplicates, min_confidence, cache,
                subsample=False, cluster_field="cluster", with_overlap=False):
    kept, finfo = filter_rows(rows, standard_types, drop_duplicates, min_confidence)
    groups = build_groups(kept, name)
    paired = replicate_pairs(groups, max_group_size=MAX_GROUP_SIZE)
    strata = stratum_packs(paired["pairs"])
    within = [p for p in paired["pairs"] if p["stratum"] == "within_assay"]
    if cluster_field == "assay":
        noise_clusters = [p["assay_a"] for p in within]
    else:
        noise_clusters = [p["cluster"] for p in within]
    noise_flags = [1.0 if p["abs_delta"] >= PRIMARY_CUT else 0.0 for p in within]
    noise_kn = _cluster_kn(noise_flags, noise_clusters) if within else {}

    rng = np.random.default_rng(SEED) if subsample else None
    tables = assay_molecule_table(kept)
    sim = similar_pairs_for_tables(tables, cache, subsample=subsample, rng=rng)
    side = cliff_side(sim, PRIMARY_CUT, "assay" if cluster_field == "assay" else "cluster")

    cliff_raw = boot_proportion(side["kn"]) if side["kn"] else None
    floor_raw = boot_proportion(noise_kn) if noise_kn else None
    cliff = pack_boot(cliff_raw) if cliff_raw else None
    floor = pack_boot(floor_raw) if floor_raw else None
    contrast = None
    ratio = None
    if side["kn"] and noise_kn:
        raw_c = boot_contrast(side["kn"], noise_kn, ratio=False)
        cliff_stuck = _zero_width(cliff_raw)
        floor_stuck = _zero_width(floor_raw)
        if cliff_stuck and floor_stuck:
            contrast = _not_estimable_contrast(
                "not estimable: cliff side and floor side both have a zero-width cluster bootstrap, "
                "so no contrast interval is reported",
                float(cliff["estimate"]) - float(floor["estimate"]),
                int(raw_c.get("n_units") or 0), int(raw_c.get("n") or 0),
            )
        elif cliff_stuck:
            contrast = _not_estimable_contrast(
                "not estimable: the cliff-side cluster bootstrap has zero width, so the contrast "
                "is not given a Wilson interval on the pooled cluster count",
                float(cliff["estimate"]) - float(floor["estimate"]),
                int(raw_c.get("n_units") or 0), int(raw_c.get("n") or 0),
            )
        elif floor_stuck:
            contrast = _shifted_contrast(cliff, floor, raw_c)
        else:
            contrast = pack_boot(raw_c)
        raw_r = boot_contrast(side["kn"], noise_kn, ratio=True)
        if not _zero_width(raw_r):
            ratio = pack_boot(raw_r)

    curve = []
    for cut in CUTS:
        cside = cliff_side(sim, cut, "assay" if cluster_field == "assay" else "cluster")
        nflags = [1.0 if p["abs_delta"] >= cut else 0.0 for p in within]
        nkn = _cluster_kn(nflags, noise_clusters) if within else {}
        craw = pack_boot(boot_proportion(cside["kn"])) if cside["kn"] else None
        fraw = pack_boot(boot_proportion(nkn)) if nkn else None
        nonoverlap = False
        if craw and fraw and not craw["degenerate"] and not fraw["degenerate"]:
            nonoverlap = craw["ci"][0] > fraw["ci"][1]
        curve.append({
            "cut": cut,
            "cliff": craw,
            "floor": fraw,
            "nonoverlap_cliff_above_floor": nonoverlap,
            "n_structural_similar": cside["n_structural_similar"],
            "k_cliffs": cside["k"],
            "n_identical_cliffs": cside["n_identical_cliffs"],
        })
    first = next((row["cut"] for row in curve if row["nonoverlap_cliff_above_floor"]), None)
    n_clear = sum(1 for row in curve if row["nonoverlap_cliff_above_floor"])

    # Point estimate must match the audited helper. Interval here is the aggregated cluster bootstrap.
    lib = None
    if paired["pairs"]:
        lib = false_cliff_rate(paired, cut=PRIMARY_CUT, stratum="within_assay", n_boot=40, seed=SEED)
        if floor is not None and lib.get("empty_reason") is None and math.isfinite(lib.get("estimate", float("nan"))):
            if abs(float(lib["estimate"]) - floor["estimate"]) > 1e-9:
                raise RuntimeError(
                    f"{name}: floor point {floor['estimate']} != false_cliff_rate {lib['estimate']}")

    estimable = (
        floor is not None and cliff is not None and contrast is not None
        and len(noise_kn) >= MIN_FLOOR_CLUSTERS
        and not floor["degenerate"] and not cliff["degenerate"] and not contrast["degenerate"]
        and not contrast.get("not_estimable")
        and floor["contains_estimate"] and cliff["contains_estimate"] and contrast["contains_estimate"]
    )
    names = {}
    for r in kept:
        parent = r["_parent"]
        if parent not in names and r.get("molecule_pref_name"):
            names[parent] = r["molecule_pref_name"]
    targets = Counter((r.get("target_chembl_id") or "NONE") for r in kept)
    census = refused_census(groups, names)
    overlap = floor_assay_overlap(sim, within, sim["oversized"]) if with_overlap else None
    return _arm_body(
        name, finfo, kept, groups, paired, strata, side, floor, cliff, contrast, ratio, curve,
        first, n_clear, sim, lib, estimable, noise_kn, len(within),
        target_counts=targets.most_common(8),
        census=census,
        refused_subsample=subsample_refused_floor(groups),
        cliff_pair_wilson=pair_wilson(side["k"], side["n_structural_similar"]),
        floor_pair_wilson=pair_wilson(int(sum(noise_flags)), len(within)),
        floor_overlap=overlap,
        cross_document_pool=cross_document_pool(paired, census),
    )


def _arm_body(name, finfo, kept, groups, paired, strata, side, floor, cliff, contrast, ratio,
              curve, first, n_clear, sim, lib, estimable, noise_kn, n_within,
              target_counts, census, refused_subsample, cliff_pair_wilson, floor_pair_wilson,
              floor_overlap, cross_document_pool):
    n_potency_rows = sum(1 for r in kept if r["standard_type"] == "Potency")
    n_potency_rows_capped = sum(
        int(o.get("n_rows") or 0) for o in sim["oversized"] if o.get("standard_type") == "Potency"
    )
    return {
        "name": name,
        "filter": finfo,
        "n_rows_kept": len(kept),
        "n_replicate_groups": groups["info"]["n_groups"],
        "n_groups_refused": paired["info"]["n_groups_refused"],
        "n_pairs_refused": paired["info"]["n_pairs_refused"],
        "refused_largest": sorted(paired["info"]["refused_groups"], key=lambda g: -g["n"])[:8],
        "strata_counts": paired["info"]["strata_counts"],
        "strata": strata,
        "n_similar_pairs": side["n_similar"],
        "n_identical_pairs": side["n_identical_pairs"],
        "n_identical_cliffs": side["n_identical_cliffs"],
        "n_same_smiles_identical": side["n_same_smiles_identical"],
        "n_structural_similar": side["n_structural_similar"],
        "k_cliffs": side["k"],
        "n_cliff_clusters": side["n_units"],
        "n_floor_clusters": len(noise_kn),
        "n_floor_pairs": n_within,
        "cliff": cliff,
        "floor": floor,
        "contrast": contrast,
        "attributable_ratio": ratio if ratio and not ratio["degenerate"] and ratio["contains_estimate"] else None,
        "curve": curve,
        "first_cut_nonoverlap": first,
        "n_cuts_nonoverlap": n_clear,
        "oversized": sim["oversized"],
        "n_oversized_groups": len(sim["oversized"]),
        "n_failed_smiles": sim["n_failed_smiles"],
        "n_salt_smiles": sim["n_salt_smiles"],
        "n_cliff_groups": sim["n_groups_used"],
        "n_cliff_parents": sim["n_parents_used"],
        "library_floor_estimate": None if not lib else lib.get("estimate"),
        "library_floor_empty_reason": None if not lib else lib.get("empty_reason"),
        "estimable": estimable,
        "kept_for_names": kept,
        "cliff_kn": side["kn"],
        "noise_kn": noise_kn,
        "target_counts": [{"target_chembl_id": t, "n_rows": int(n)} for t, n in target_counts],
        "n_rows_no_target": int(finfo.get("n_no_target") or 0),
        "refused_census": census,
        "refused_subsample": refused_subsample,
        "cliff_pair_wilson": cliff_pair_wilson,
        "floor_pair_wilson": floor_pair_wilson,
        "n_potency_rows": int(n_potency_rows),
        "n_potency_rows_above_parent_cap": int(n_potency_rows_capped),
        "cuts_nonoverlap": [row["cut"] for row in curve if row["nonoverlap_cliff_above_floor"]],
        "cuts_overlap": [row["cut"] for row in curve if not row["nonoverlap_cliff_above_floor"]],
        "floor_overlap": floor_overlap,
        "cross_document_pool": cross_document_pool,
        "floor_wilson_cuts": [row["cut"] for row in curve
                              if row.get("floor") and row["floor"].get("bootstrap_degenerate")],
    }


def boot_arm_difference(arm_a, arm_b):
    """Cluster bootstrap of contrast(A) - contrast(B). The arms do not share assays."""
    data, clusters = [], []
    for tag, kn in (
        ("ac", arm_a["cliff_kn"]), ("an", arm_a["noise_kn"]),
        ("bc", arm_b["cliff_kn"]), ("bn", arm_b["noise_kn"]),
    ):
        for i, (_cl, knv) in enumerate(kn.items()):
            data.append((tag, knv[0], knv[1]))
            clusters.append((tag, i))
    def stat(sample):
        acc = {t: [0, 0] for t in ("ac", "an", "bc", "bn")}
        for tag, k, n in sample:
            acc[tag][0] += k
            acc[tag][1] += n
        if any(acc[t][1] == 0 for t in acc):
            return float("nan")
        contrast_a = acc["ac"][0] / acc["ac"][1] - acc["an"][0] / acc["an"][1]
        contrast_b = acc["bc"][0] / acc["bc"][1] - acc["bn"][0] / acc["bn"][1]
        return contrast_a - contrast_b
    if not data:
        return None
    return pack_boot(stats.bootstrap_ci(data, stat, n_boot=N_BOOT, seed=SEED, cluster=clusters))


def excludes(pack):
    return bool(pack and pack.get("excludes_zero") and not pack.get("degenerate"))


def conservative_difference(ci_a, ci_b):
    lo = ci_a[0] - ci_b[1]
    hi = ci_a[1] - ci_b[0]
    return [lo, hi], bool(lo > 0 or hi < 0)


def crosscheck_activity_cliffs(sim):
    """Compare our pair loop with chem.activity_cliffs on the largest included assay group."""
    by = defaultdict(list)
    # Reconstruct molecules from pairs is not possible; the check is done by the caller
    # on a prepared (smiles, potency) list stored alongside. This placeholder is replaced below.
    return by


def largest_group_check(rows, cache, assay_id=None):
    kept, _ = filter_rows(rows, PHEN_TYPES, True, None)
    tables = assay_molecule_table(kept)
    eligible = [t for t in tables if 2 <= len(t["molecules"]) <= MAX_MOLS]
    if assay_id:
        matched = [t for t in tables if t["assay"] == assay_id]
        if not matched:
            return {"empty_reason": "assay_absent_from_filtered_rows", "assay": assay_id}
        table = max(matched, key=lambda t: len(t["molecules"]))
        if len(table["molecules"]) > MAX_MOLS:
            return {
                "empty_reason": "assay_above_parent_cap",
                "assay": assay_id,
                "n_parents": len(table["molecules"]),
            }
        if len(table["molecules"]) < 2:
            return {"empty_reason": "too_few_molecules", "assay": assay_id}
    elif not eligible:
        return {"empty_reason": "no_assay_group_inside_cap"}
    else:
        table = max(eligible, key=lambda t: len(t["molecules"]))
    payload = []
    for m in table["molecules"]:
        if _fp(m["smiles"], cache) is None:
            continue
        payload.append((m["smiles"], m["pchembl"]))
    if len(payload) < 2:
        return {"empty_reason": "too_few_usable_molecules", "assay": table["assay"]}
    lib = activity_cliffs(payload, sim_threshold=SIM_THRESHOLD, potency_threshold=PRIMARY_CUT,
                          kind="morgan", radius=FP_RADIUS, nbits=FP_BITS, max_n=MAX_MOLS)
    mine = similar_pairs_for_tables([{
        "assay": table["assay"], "standard_type": table["standard_type"],
        "molecules": [m for m in table["molecules"] if m["smiles"]],
        "n_salt_smiles": 0,
    }], cache, subsample=False)
    return {
        "assay": table["assay"],
        "standard_type": table["standard_type"],
        "n_molecules": len(payload),
        "library_n_cliffs_excluding_identical": lib.get("n_cliffs_excluding_identical"),
        "library_n_identical_cliffs": lib.get("n_identical_cliffs"),
        "library_n_similar": lib.get("n_similar_pairs"),
        "library_empty_reason": lib.get("empty_reason"),
        "ours_n_structural_cliffs": int(sum(1 for p in mine["pairs"] if (not p["identical"]) and p["delta"] >= PRIMARY_CUT)),
        "ours_n_identical_cliffs": int(sum(1 for p in mine["pairs"] if p["identical"] and p["delta"] >= PRIMARY_CUT)),
        "ours_n_similar": len(mine["pairs"]),
        "agrees": (
            lib.get("n_cliffs_excluding_identical") == int(sum(1 for p in mine["pairs"] if (not p["identical"]) and p["delta"] >= PRIMARY_CUT))
            and lib.get("n_similar_pairs") == len(mine["pairs"])
            and lib.get("n_identical_cliffs") == int(sum(1 for p in mine["pairs"] if p["identical"] and p["delta"] >= PRIMARY_CUT))
        ),
    }


def validate_against_module(chembl, human_rows_by_target):
    """The hand-built groups must match replicate_groups on thrombin before any floor is published."""
    tid = "CHEMBL204"
    mod = replicate_groups(tid, chembl=chembl, standard_types=POTENCY_TYPES,
                           drop_potential_duplicates=True, max_records=40000)
    rows = human_rows_by_target[tid]
    kept, _ = filter_rows(rows, POTENCY_TYPES, True, None)
    mine = build_groups(kept, tid)
    mp = replicate_pairs(mod, max_group_size=MAX_GROUP_SIZE)
    op = replicate_pairs(mine, max_group_size=MAX_GROUP_SIZE)
    report = {
        "target": tid,
        "module_groups": mod["info"]["n_groups"],
        "ours_groups": mine["info"]["n_groups"],
        "module_strata": mp["info"]["strata_counts"],
        "ours_strata": op["info"]["strata_counts"],
        "module_truncated": bool(mod["info"].get("truncated")),
        "module_rows_pulled": mod["info"]["n_rows_pulled"],
        "ours_rows_kept": len(kept),
        "module_rows_kept": mod["info"]["n_rows_kept"],
    }
    report["matches"] = (
        report["module_groups"] == report["ours_groups"]
        and report["module_strata"] == report["ours_strata"]
        and report["module_rows_kept"] == report["ours_rows_kept"]
    )
    if not report["matches"]:
        raise RuntimeError(f"replicate group builder disagrees with the module on {tid}: {report}")
    return report


def pubchem_spread(names):
    pc = PubChem()
    resolved = []
    for name in names:
        if len(resolved) >= MAX_PUBCHEM:
            break
        try:
            recs = pc.compound_properties(names=[name], props=("MolecularFormula", "CanonicalSMILES", "Title"))
        except Exception as exc:
            resolved.append({"name": name, "error": str(exc)})
            continue
        if not recs:
            continue
        cid = recs[0].get("CID")
        if cid is None:
            continue
        try:
            rows = pc.assay_summary(int(cid))
        except Exception as exc:
            resolved.append({"name": name, "cid": int(cid), "error": str(exc)})
            continue
        resolved.append({
            "name": name,
            "cid": int(cid),
            "title": recs[0].get("Title"),
            "formula": recs[0].get("MolecularFormula"),
            "n_rows": len(rows),
            "truncated": bool(pc.truncated),
            "rows": rows,
        })
    # Cross-AID and within-AID pairs on a p-scale derived from Activity Value [uM].
    cross_flags, cross_cl = [], []
    within_flags, within_cl = [], []
    used = []
    for rec in resolved:
        rows = rec.get("rows") or []
        if rec.get("truncated") or not rows:
            continue
        by_aid = defaultdict(list)
        for row in rows:
            name = (row.get("Activity Name") or "")
            low = name.lower()
            if "ic50" not in low and "ec50" not in low:
                continue
            val = _f(row.get("Activity Value [uM]"))
            if val is None or val <= 0:
                continue
            aid = row.get("AID")
            if aid is None:
                continue
            by_aid[aid].append(6.0 - math.log10(val))
        cid = rec["cid"]
        aid_median = []
        n_within = k_within = 0
        for aid, vals in by_aid.items():
            if len(vals) >= 2:
                for i in range(len(vals)):
                    for j in range(i + 1, len(vals)):
                        hit = 1.0 if abs(vals[i] - vals[j]) >= PRIMARY_CUT else 0.0
                        within_flags.append(hit)
                        within_cl.append(cid)
                        n_within += 1
                        k_within += int(hit)
            aid_median.append(float(np.median(vals)))
        n_cross = k_cross = 0
        for i in range(len(aid_median)):
            for j in range(i + 1, len(aid_median)):
                hit = 1.0 if abs(aid_median[i] - aid_median[j]) >= PRIMARY_CUT else 0.0
                cross_flags.append(hit)
                cross_cl.append(cid)
                n_cross += 1
                k_cross += int(hit)
        used.append({
            "name": rec["name"], "cid": cid, "title": rec.get("title"),
            "formula": rec.get("formula"), "n_rows": rec["n_rows"],
            "n_aids_with_potency": len(by_aid),
            "n_within_pairs": n_within, "k_within": k_within,
            "within_rate": (k_within / n_within) if n_within else None,
            "within_pair_wilson": pair_wilson(k_within, n_within),
            "n_cross_pairs": n_cross, "k_cross": k_cross,
            "cross_rate": (k_cross / n_cross) if n_cross else None,
            "cross_pair_wilson": pair_wilson(k_cross, n_cross),
        })
    def _rate(flags, clusters):
        if not flags:
            return None
        kn = _cluster_kn(flags, clusters)
        if len(kn) < 2:
            return {"estimate": float(sum(flags) / len(flags)), "n_pairs": len(flags),
                    "n_units": len(kn), "degenerate": True, "empty_reason": "fewer_than_two_clusters"}
        packed = pack_boot(boot_proportion(kn))
        packed["k"] = int(sum(flags))
        packed["n_pairs"] = len(flags)
        return packed
    return {
        "compounds": [{k: v for k, v in u.items()} for u in used],
        "n_names_attempted": len(names),
        "n_resolved_used": len(used),
        "unmapped_names": list(pc.unmapped_names),
        "cross_aid": _rate(cross_flags, cross_cl),
        "within_aid": _rate(within_flags, within_cl),
        "note": ("Activity Value [uM] converted as 6 - log10(uM), which is -log10(molar). "
                 "Pairs are inside one CID. Cross-AID uses one median per AID. "
                 "A capped summary was not used."),
    }


# Relevance is bound to a DOI and only restates what that abstract supports.
PREFERRED_WORKS = (
    (
        "10.1021/jm300131x",
        "The Experimental Uncertainty of Heterogeneous Public Ki Data",
        "Measures experimental uncertainty in heterogeneous public Ki compilations and treats that uncertainty as a ceiling on model accuracy. This brief uses a same-compound false-cliff rate as the null for a 1-log call. The paper is about pooled Ki values, not T. cruzi phenotypic assays.",
    ),
    (
        "10.1371/journal.pone.0061007",
        "Comparability of Mixed IC50 Data",
        "Analyses how public IC50 values compare once measurements from different assays are mixed. This brief forms analogue pairs inside one assay so that mixture is not the primary estimand.",
    ),
    (
        "10.1007/s10822-020-00315-z",
        "Advances in exploring activity cliffs",
        "Reviews activity cliffs as pairs of structurally similar compounds with a large potency difference, and how those pairs are explored in medicinal chemistry. The abstract does not report a same-compound noise floor.",
    ),
    (
        "10.48550/arxiv.2604.07560",
        "Predicting Activity Cliffs for Autonomous Medicinal Chemistry",
        "Describes a position-level matched-pair model for where a small structural change shifts potency, using SALI on ChEMBL targets. The abstract does not compare a cliff rate with a same-compound measurement floor.",
    ),
)


def related():
    found = {}
    for _doi, query, _rel in PREFERRED_WORKS:
        try:
            hits = search_works(query, per_page=5)
        except Exception:
            continue
        for h in hits:
            doi = (h.get("doi") or "").lower()
            if doi:
                found[doi] = h
    works = []
    for doi, _query, relevance in PREFERRED_WORKS:
        h = found.get(doi.lower())
        if not h or not h.get("title"):
            continue
        works.append({
            "doi": h["doi"],
            "title": h["title"],
            "year": h.get("year"),
            "authors": h.get("authors") or [],
            "relevance": relevance,
        })
    return works


def finding(claim, pack, unit, n, extra=None):
    item = {
        "claim": claim,
        "value": float(pack["estimate"]) if not isinstance(pack, (int, float)) else float(pack),
        "unit": unit,
        "n": int(n),
        "method": None if isinstance(pack, (int, float)) else pack.get("method"),
    }
    if not isinstance(pack, (int, float)) and pack.get("ci_text") and not pack.get("degenerate"):
        item["ci"] = pack["ci_text"]
    if extra:
        item.update(extra)
    return item


def sensitivity_entry(what, holds, result, numbers):
    # `result` is scanned for affirmative words when holds is false. Keep it descriptive.
    return {"what": what, "holds": bool(holds), "result": result, "numbers": numbers}


def write_brief(path, r):
    p = r["primary"]
    h = r["human"]
    lines = []
    a = lines.append
    a(f"# Activity cliffs and the measurement floor")
    a("")
    a(f"**Question.** {r['question']}")
    a("")
    a(f"**Status.** {r['status']}. Confidence {r['confidence']}.")
    a("")
    a("## Question")
    a("")
    a(r["question"])
    a("")
    a("## Why it matters for Latin America")
    a("")
    a("Chagas disease and leishmaniasis are concentrated in Latin America, and the compound lists a "
      "laboratory can actually order are short. A conventional activity cliff, Morgan Tanimoto at least "
      f"{r['parameters']['sim_threshold']} and an absolute pChEMBL gap of {r['parameters']['primary_cut']}, "
      "is often treated as a reason to make the more potent analogue. That gap sits near ordinary assay "
      "spread. If the cliff rate on whole-organism Trypanosoma cruzi screens does not clear the "
      "false-cliff rate of the same assays, a cliff shortlist is selecting measurement scatter.")
    a("")
    a("## Pre-registered hypothesis")
    a("")
    a(r["hypothesis"])
    a("")
    a(f"Decision rule: {r['decision_rule']}")
    a("")
    a("## Data")
    a("")
    a("Phenotypic rows are activities whose assay was run on the organism (`activities_for_assay_organism`), "
      "restricted to functional assays (`assay_type` F). The primary phenotypic standard types are IC50 and "
      "EC50. No `confidence_score` cut is applied there. The human arm is the six single-protein targets "
      "named in the pre-registration, with the potency types used by the published noise-floor panel. "
      "Rows are kept only when `standard_relation` is '=', units are nM, and, on the primary analysis, "
      "ChEMBL's `potential_duplicate` flag is off. Variant-mutation assays are dropped. "
      f"Parents are the grouping unit. Assay groups with more than {r['parameters']['max_mols']} parents "
      "are left out of the primary cliff rate and listed.")
    a("")
    tc = r["pulls"]["trypanosoma_cruzi"]
    ld = r["pulls"]["leishmania_donovani"]
    a(f"Trypanosoma cruzi functional assays matched {tc['n_assays_matched']} and this pull queried "
      f"{tc['n_assays_queried']}, returning {tc['n_activities']} pChEMBL activities "
      f"({tc['n_assays_with_activity']} assays with activity). "
      f"Activity batches capped: {tc['n_activity_batches_capped']} of {tc['n_activity_batches']}. "
      f"Assay pull truncated: {tc['assay_truncated']}.")
    a("")
    a(f"Leishmania donovani functional assays matched {ld['n_assays_matched']} and this pull queried "
      f"{ld['n_assays_queried']}, returning {ld['n_activities']} pChEMBL activities. "
      f"Activity batches capped: {ld['n_activity_batches_capped']} of {ld['n_activity_batches']}.")
    a("")
    a(f"Human-panel pChEMBL rows pulled: {r['pulls']['human_n_rows']}. "
      f"Targets with a truncated pull: {r['pulls']['human_n_truncated']}.")
    a("")
    a("Confidence and target-organism histograms for the phenotypic pulls are in `result.json`. "
      "A whole-organism assay is often unassigned (`confidence_score` 0 or 1). That is a property of "
      "the annotation, and the primary analysis does not delete those rows.")
    a("")
    a("## Method")
    a("")
    a("Inside each assay and standard type, each parent contributes one median pChEMBL. Analogue pairs "
      f"use Morgan fingerprints, radius {r['parameters']['fp_radius']}, {r['parameters']['fp_bits']} bits. "
      f"A pair is similar at Tanimoto >= {r['parameters']['sim_threshold']}. "
      "A pair with Tanimoto >= 1 is an identical fingerprint: it is counted in `n_identical_pairs` and "
      "`n_identical_cliffs` and removed from the cliff rate. The cliff rate is then the fraction of the "
      "remaining similar pairs whose absolute potency gap reaches the cut.")
    a("")
    a("The noise floor uses the same kept rows. Replicate groups are `(parent, target, standard type)` "
      f"with at least two measurements. Groups larger than {r['parameters']['max_group_size']} are refused "
      "and listed, not truncated. `replicate_pairs` labels each pair within-assay, cross-assay same document, "
      "or cross-document. The primary floor is the within-assay stratum, because the analogue pairs were "
      "formed inside one assay. The builder was checked against `replicate_groups` on thrombin before "
      "the rates were computed; the strata counts match. The within-assay point estimate was also checked "
      "against `false_cliff_rate`.")
    a("")
    a("Intervals resample clusters with `stats.bootstrap_ci` (seed "
      f"{r['parameters']['seed']}, {r['parameters']['n_boot']} resamples). "
      "Each cluster is stored as its pair-success count and its pair count, which is the same proportion "
      "as resampling the pairs and is the unit the interval uses. Analogue pairs are clustered on the "
      "lexicographically smaller parent. Replicate pairs are clustered on `(parent, target, standard type)`. "
      "The contrast interval resamples the union of those two cluster sets when both sides move. "
      "When a side's cluster bootstrap has zero width, that side is reported with a one-sided Wilson "
      "upper bound on its molecule clusters, and the contrast is not given a Wilson bound on the pooled "
      "cluster count. If only the floor is stuck at zero, the contrast lower bound is the cliff lower "
      "bound minus the floor's Wilson upper. If both sides are stuck at zero, the contrast is not estimated. "
      "The set-level rate ratio is the floor divided by the cliff rate. It describes two different pair sets. "
      "It is not subtracted from any pair, and a zero-width bootstrap of that ratio is not published as an interval.")
    a("")
    a("The cut sweep is 0.5, 1.0, 1.5, 2.0, 2.5 and 3.0. The reported cut is the smallest of these at which "
      "the cliff-rate interval lies entirely above the floor interval. The grid starts at 0.5, so a "
      "reported cut of 0.5 is the bottom of the grid. Non-overlap of the two marginal intervals is a "
      "stronger condition than a contrast interval that excludes zero. The primary decision stays on "
      "the 1.0 contrast.")
    a("")
    a("Distinct-item counts (how many scaffolds, how many assays) are reported as counts without a "
      "bootstrap interval. The rates above are proportions of pairs, which the cluster bootstrap can carry.")
    a("")
    a("## Results")
    a("")
    if not p.get("estimable"):
        a("The primary contrast was not estimated. "
          f"Within-assay replicate clusters: {p['n_floor_clusters']}. "
          f"Within-assay replicate pairs: {p['n_floor_pairs']}. "
          f"Structural similar pairs: {p['n_structural_similar']}. "
          "The pre-registered rule requires at least 10 within-assay molecule clusters and a non-degenerate interval.")
        a("")
    else:
        d = (r.get("decision") or {}).get("arm_difference")
        if d and d.get("ci_text"):
            a(f"Two decisions were pre-registered. The secondary comparison, Trypanosoma cruzi contrast "
              f"minus the human-panel contrast, is {d['estimate']:.4f} "
              f"(95% CI {d['ci_text']}, n = {d['n_units']} clusters). "
              f"That interval {'excludes' if d.get('excludes_zero') else 'includes'} zero. "
              f"Secondary decision met: {r['decision']['secondary_excludes_zero']}. "
              "The headline below is the primary within-assay contrast only. "
              "Figure 2 plots the arm difference beside the three arm contrasts.")
            a("")
        a(f"On Trypanosoma cruzi functional IC50 and EC50 rows, the within-assay contrast "
          f"(cliff rate excluding identical fingerprints, minus the within-assay false-cliff rate) "
          f"is {p['contrast']['estimate']:.4f} "
          f"(95% CI {p['contrast']['ci_text']}, n = {p['contrast']['n_units']} clusters). "
          f"The interval {'excludes' if p['contrast']['excludes_zero'] else 'includes'} zero. "
          f"Primary decision met: {r['decision']['primary_excludes_zero']}.")
        a("")
        a(f"The cliff rate is {p['cliff']['estimate']:.4f} "
          f"(95% CI {p['cliff']['ci_text']}; {p['k_cliffs']} of {p['n_structural_similar']} "
          f"structural similar pairs; {p['n_cliff_clusters']} molecule clusters). "
          f"The within-assay noise floor is {p['floor']['estimate']:.4f} "
          f"(95% CI {p['floor']['ci_text']}; {p['strata']['within_assay']['k']} of {p['n_floor_pairs']} "
          f"replicate pairs; {p['n_floor_clusters']} molecule clusters).")
        a("")
        ov = p.get("floor_overlap") or {}
        if ov:
            a(f"Those replicate pairs come from {ov['n_floor_assays']} assays. "
              f"Those assays contain {ov['k_cliffs_in_floor_assays']} of {ov['k_cliffs']} one-log cliffs "
              f"and {ov['n_structural_in_floor_assays']} of {ov['n_structural_similar']} structural similar pairs. "
              f"The other {ov['n_cliffs_outside_floor_assays']} cliffs sit in assays that contributed no "
              "within-assay replicate pair. The primary contrast therefore transports this floor onto the remaining cliff assays.")
            a("")
            rc = ov.get("restricted_contrast") or {}
            rcl = ov.get("restricted_cliff") or {}
            if rc.get("ci_text") and rcl.get("ci_text"):
                a(f"Restricted to the {ov['n_floor_assays']} overlap assays, the cliff rate is {rcl['estimate']:.4f} "
                  f"(95% CI {rcl['ci_text']}; {rcl.get('k')} of {rcl.get('n_pairs')} structural similar pairs; "
                  f"n = {rcl['n_units']} clusters). "
                  f"The overlap contrast, that cliff rate minus the same within-assay floor, is {rc['estimate']:.4f} "
                  f"(95% CI {rc['ci_text']}, n = {rc['n_units']} clusters). "
                  f"That interval {'excludes' if rc.get('excludes_zero') else 'includes'} zero. "
                  "This is the same-assay reading. It is not the pre-registered primary contrast.")
                a("")
            a(f"Of {ov['n_false_cliffs']} within-assay pairs at or above 1 log, "
              f"{ov['k_false_cliffs_in_dominant_assay']} are in assay {ov['dominant_false_cliff_assay']} "
              f"and {ov['k_false_cliffs_in_dominant_cluster']} are parent {ov['dominant_molecule']} "
              f"on {ov['dominant_target']} ({ov['dominant_standard_type']}, "
              f"{ov['n_pairs_in_dominant_cluster']} pairs in that molecule cluster).")
            a("")
            loa = ov.get("leave_one_assay") or {}
            lom = ov.get("leave_one_molecule") or {}
            if (loa.get("rate") or {}).get("ci_text"):
                a(f"Dropping {loa['dropped']} leaves a within-assay floor of {loa['rate']['estimate']:.4f} "
                  f"(95% CI {loa['rate']['ci_text']}; {loa['k_remaining']} of {loa['n_pairs_remaining']} pairs; "
                  f"n = {loa['rate']['n_units']} clusters).")
                a("")
            if (lom.get("rate") or {}).get("ci_text"):
                a(f"Dropping parent {lom['dropped']} leaves a within-assay floor of {lom['rate']['estimate']:.4f} "
                  f"(95% CI {lom['rate']['ci_text']}; {lom['k_remaining']} of {lom['n_pairs_remaining']} pairs; "
                  f"n = {lom['rate']['n_units']} clusters).")
                a("")
            af = ov.get("assay_clustered_floor") or {}
            if af.get("ci_text"):
                a(f"Clustering the same within-assay pairs by assay gives a floor of {af['estimate']:.4f} "
                  f"(95% CI {af['ci_text']}, n = {af['n_units']} assays).")
                a("")
            big = ov.get("largest_oversized_floor_assay") or {}
            if big:
                a(f"Assay {big['assay']} ({big['standard_type']}, {big['n_parents']} parents) is excluded from "
                  f"the cliff rate by the {r['parameters']['max_mols']}-parent cap and still contributes "
                  f"{big['n_floor_pairs']} of {ov['n_floor_pairs']} within-assay floor pairs. "
                  f"Floor pairs from all oversized cliff assays: {ov['n_floor_pairs_in_oversized_cliff_assays']}.")
                a("")
        if p.get("attributable_ratio"):
            a(f"The set-level rate ratio, within-assay floor divided by cliff rate, has 95% CI "
              f"{p['attributable_ratio']['ci_text']} around {p['attributable_ratio']['estimate']:.4f} "
              f"(n = {p['attributable_ratio']['n_units']} clusters). "
              "The interval is wide. The two rates are different pair sets. "
              "The ratio is not a share of cliffs removed from any pair.")
            a("")
        hr = h.get("attributable_ratio") if h else None
        if hr and hr.get("ci_text"):
            a(f"On the human panel the same descriptive ratio is {hr['estimate']:.4f} "
              f"(95% CI {hr['ci_text']}, n = {hr['n_units']} clusters). "
              "That comparison was not pre-registered and is not a decision.")
            a("")
        a(f"Identical-fingerprint pairs at the similarity threshold: {p['n_identical_pairs']}, "
          f"of which {p['n_identical_cliffs']} would have been called cliffs at the 1-log cut. "
          f"Same-SMILES pairs among those identical fingerprints: {p['n_same_smiles_identical']}. "
          "They are excluded from the cliff rate.")
        a("")
        med = p["strata"]["within_assay"].get("median_abs_delta")
        if med:
            a(f"Within-assay median absolute delta pChEMBL on the Trypanosoma cruzi replicate pairs is "
              f"{med['estimate']:.4f} (95% CI {med['ci_text']}, n = {med['n_units']} clusters).")
            a("")
        clear = ", ".join(str(c) for c in p.get("cuts_nonoverlap") or []) or "none"
        overlap = ", ".join(str(c) for c in p.get("cuts_overlap") or []) or "none"
        if p["first_cut_nonoverlap"] is None:
            a(f"At none of the {len(CUTS)} pre-registered cuts does the cliff-rate interval lie entirely "
              "above the noise-floor interval. "
              f"Cuts where the intervals overlap: {overlap}.")
        else:
            a(f"Marginal cliff-above-floor separation holds at cuts {clear} "
              f"({p['n_cuts_nonoverlap']} of {len(CUTS)}). "
              f"It is lost at {overlap}. "
              f"The smallest separating cut in this grid is {p['first_cut_nonoverlap']}, "
              "and 0.5 is the bottom of the pre-registered grid, not a shortlist threshold. "
              "The primary decision remains the 1.0 contrast interval.")
        a("")
    ld = r["leishmania"]
    if ld.get("estimable"):
        leish_shift = "Wilson" in ((ld.get("contrast") or {}).get("method") or "")
        a(f"On Leishmania donovani functional IC50 and EC50 rows the same within-assay contrast is "
          f"{ld['contrast']['estimate']:.4f} (95% CI {ld['contrast']['ci_text']}, "
          f"n = {ld['contrast']['n_units']} clusters). "
          f"Cliff rate {ld['cliff']['estimate']:.4f} (95% CI {ld['cliff']['ci_text']}). "
          f"Within-assay floor {ld['floor']['estimate']:.4f} (95% CI {ld['floor']['ci_text']}; "
          f"{ld['n_floor_pairs']} pairs, {ld['n_floor_clusters']} clusters).")
        if leish_shift:
            a("That L. donovani contrast interval is the cliff cluster-bootstrap interval shifted by the "
              "floor's one-sided Wilson upper bound. The floor cluster bootstrap has zero width, so Figure 2 "
              "draws a shifted bound for that arm.")
        a("")
    if h.get("estimable"):
        a(f"On the human single-protein panel the same contrast is {h['contrast']['estimate']:.4f} "
          f"(95% CI {h['contrast']['ci_text']}, n = {h['contrast']['n_units']} clusters). "
          f"Human cliff rate {h['cliff']['estimate']:.4f} (95% CI {h['cliff']['ci_text']}). "
          f"Human within-assay floor {h['floor']['estimate']:.4f} (95% CI {h['floor']['ci_text']}; "
          f"{h['n_floor_pairs']} pairs, {h['n_floor_clusters']} clusters).")
        a("")
        if r["decision"].get("arm_difference"):
            a("The arm-difference interval is the secondary decision stated at the start of Results "
              "and drawn as the fourth bar of Figure 2.")
            a("")
    ref = r["reference_panel"]
    a(f"The published six-target within-assay false-cliff rate, measured previously on this panel and "
      f"copied here from `PANEL_MEASURED` rather than re-used as our estimate, is "
      f"{ref['within_assay_rate']:.4f} "
      f"(95% CI [{ref['within_assay_ci'][0]:.4f}, {ref['within_assay_ci'][1]:.4f}] 95%). "
      f"The published cross-document rate is {ref['cross_document_rate']:.4f} "
      f"(95% CI [{ref['cross_document_ci'][0]:.4f}, {ref['cross_document_ci'][1]:.4f}] 95%). "
      "Our human-panel floor is recomputed on a fresh pull. The sensitivity entry scores agreement when "
      "the published point lies inside that recomputed interval.")
    a("")
    census = (p.get("refused_census") or {}).get("totals") or {}
    a(f"Kept IC50/EC50 rows with no target id: {p.get('n_rows_no_target')}. "
      "Those rows can enter analogue pairs and do not enter replicate groups, because a replicate group "
      "requires a target id.")
    a("")
    a(f"Oversized Trypanosoma cruzi assay groups excluded from the primary cliff rate: "
      f"{p['n_oversized_groups']}. Replicate groups refused for size: {p['n_groups_refused']} "
      f"({p['n_pairs_refused']} pairs not formed). "
      f"Of those refused pairs, {census.get('n_within_assay')} are within-assay "
      f"({census.get('k_within_assay')} reach 1 log) and "
      f"{census.get('n_cross_document')} enumerated pairs are cross-document "
      f"({census.get('k_cross_document')} reach 1 log). "
      "The primary within-assay floor does not include the refused groups. "
      "Figure 3's cross-document bars are the pairs the size cap kept.")
    a("")
    pool = p.get("cross_document_pool") or {}
    refused_pack = pool.get("refused_enumerated") or {}
    pooled_pack = pool.get("pooled") or {}
    groups = (p.get("refused_census") or {}).get("groups") or []
    if refused_pack.get("ci_text") and pooled_pack.get("ci_text"):
        top = groups[0] if groups else {}
        a(f"Enumerated refused cross-document pairs: {refused_pack.get('k')} of {refused_pack.get('n_pairs')} "
          f"at 1 log, rate {refused_pack['estimate']:.4f} "
          f"(95% CI {refused_pack['ci_text']}, n = {refused_pack['n_units']} clusters). "
          f"Included plus enumerated refused pairs: {pooled_pack.get('k')} of {pooled_pack.get('n_pairs')}, "
          f"rate {pooled_pack['estimate']:.4f} "
          f"(95% CI {pooled_pack['ci_text']}, n = {pooled_pack['n_units']} clusters). "
          f"The largest refused group is {top.get('pref_name') or top.get('molecule')} "
          f"({top.get('molecule')}) on {top.get('target_chembl_id')}, with "
          f"{top.get('n_cross_document')} enumerated cross-document pairs and "
          f"{top.get('k_cross_document')} at 1 log. "
          "The diamond in Figure 3 is that pooled rate. The within-assay bar is unchanged.")
        a("")
    chk = r.get("cliff_function_check") or {}
    for label, piece in (("largest included assay", chk.get("largest_included") or {}),
                         ("cliff-bearing assay", chk.get("named_cliff_assay") or {})):
        if not piece.get("assay"):
            continue
        a(f"On the {label} `{piece['assay']}` ({piece.get('standard_type')}, "
          f"{piece.get('n_molecules')} molecules) the pair loop and `activity_cliffs` "
          f"{'report the same similar-pair and cliff counts' if piece.get('agrees') else 'do not report the same counts'}: "
          f"library structural cliffs {piece.get('library_n_cliffs_excluding_identical')}, "
          f"ours {piece.get('ours_n_structural_cliffs')}, "
          f"library similar pairs {piece.get('library_n_similar')}, ours {piece.get('ours_n_similar')}.")
        a("")
    a("## Sensitivity & triangulation")
    a("")
    n_fail = sum(1 for s in r["sensitivity"] if s["holds"] is False)
    a(f"{n_fail} of {len(r['sensitivity'])} sensitivity analyses did not hold. "
      "A contrast entry holds only when its interval excludes zero. "
      "The published-floor entry holds when the published point lies inside the recomputed interval. "
      "The Potency entry does not hold when the parent cap removes most Potency rows, "
      "because that screen was not tested on its own. "
      "A failed entry is a difference that was not detected, a contrast that was not separated from zero, "
      "or an endpoint the cap did not test, as that entry's result states.")
    if n_fail * 2 > len(r["sensitivity"]):
        a("")
        a("A majority of the sensitivity analyses did not hold, and the headline should be treated as provisional.")
    a("")
    for s in r["sensitivity"]:
        a(f"- {s['what']}: {s['result']}")
    a("")
    a("## Limitations")
    a("")
    for lim in r["limitations"]:
        a(f"- {lim}")
    a("")
    a("## Related work")
    a("")
    a("Titles below are the strings returned by OpenAlex for the DOI.")
    a("")
    for w in r["related_work"]:
        authors = ", ".join((w.get("authors") or [])[:3])
        a(f"- {w['title']} ({w.get('year')}). {authors}. DOI `{w['doi']}`. {w['relevance']}")
    a("")
    a("## What would change our mind")
    a("")
    a("The primary 1-log contrast interval excludes zero on this release. It would stop being support "
      "for a 1-log shortlist if a later ChEMBL release, under the same duplicate filter, the same "
      "identical-fingerprint exclusion and the same organism-level assay join, moved that interval onto "
      "zero. The marginal intervals already overlap at 1.5, 2.0, 2.5 and 3.0, so a higher cut is not "
      "separated from the floor on this grid. The human-panel difference already includes zero, so a "
      "claim that these phenotypic screens differ from that panel is unsupported here. A deposited "
      "plate-level file that tightened the within-assay floor enough to push the 1-log contrast interval "
      "onto zero would reverse the primary call.")
    a("")
    a("## Next steps")
    a("")
    a("Repeat the contrast on Leishmania infantum and Leishmania braziliensis, which are the species "
      "behind most Latin American leishmaniasis. "
      "Where a series is large enough, replace the fingerprint cliff with a matched-pair transform and "
      "cluster on the chemical context. Do not subtract the floor from a single pair.")
    a("")
    a("## Revision notes")
    a("")
    a("This revision reports the overlap between cliff assays and the assays that supply the "
      "within-assay floor, the cliff rate and contrast restricted to that overlap, and leave-one-assay "
      "and leave-one-molecule floors. Results name the assay and the parent that hold most of the "
      "one-log replicate pairs, and the oversized assay that still contributes floor pairs. "
      "Figure 3 keeps the size-capped stratum bars and adds the T. cruzi cross-document rate after "
      "enumerated refused pairs are included. Figure 1 names cuts whose floor bar is a Wilson upper "
      "bound. Figure 2 names the L. donovani bar as a Wilson-shifted bound when the floor bootstrap "
      "has zero width. The published-floor sensitivity is scored as concordance when the published "
      "point lies inside the recomputed interval. The Potency sensitivity does not hold when the "
      "parent cap removes most Potency rows. The primary decision is still the pre-registered pooled contrast.")
    a("")
    path.write_text("\n".join(lines))


def json_safe(obj):
    if isinstance(obj, dict):
        return {str(k): json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_safe(v) for v in obj]
    if isinstance(obj, (np.floating,)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, (str, int, bool)) or obj is None:
        return obj
    return str(obj)


def pull_organism(chembl, organism):
    rows, info = chembl.activities_for_assay_organism(
        organism, max_assays=6000, batch=50, require_pchembl=True,
        assay_params={"assay_type": "F"},
    )
    summary = {k: info.get(k) for k in (
        "assay_organism", "n_assays_matched", "n_assays_queried", "n_assays_with_activity",
        "n_activities", "assay_truncated", "truncated", "n_activity_batches",
        "n_activity_batches_capped", "max_assays", "assay_type_histogram",
        "confidence_score_histogram", "target_organism_histogram", "note",
        "truncation_warning", "assay_truncation_warning",
    )}
    return slim(rows), summary


def main():
    t0 = time.perf_counter()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    figdir = out / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    here = Path(__file__).resolve().parent

    chembl = ChEMBL()
    print("pull T. cruzi", flush=True)
    tcruzi_rows, tcruzi_info = pull_organism(chembl, "Trypanosoma cruzi")
    print("pull L. donovani", tcruzi_info.get("n_activities"), flush=True)
    ldon_rows, ldon_info = pull_organism(chembl, "Leishmania donovani")
    print("pull human", ldon_info.get("n_activities"), flush=True)
    human_by = {}
    human_trunc = {}
    human_rows = []
    for tid in HUMAN_TARGETS:
        acts = chembl.activities(target_chembl_id=tid, max_records=40000, require_pchembl=True)
        human_trunc[tid] = bool(chembl.truncated)
        slimmed = slim(acts)
        human_by[tid] = slimmed
        human_rows.extend(slimmed)
        print(tid, len(slimmed), "trunc", human_trunc[tid], flush=True)

    module_check = validate_against_module(chembl, human_by)
    print("module check", module_check["matches"], flush=True)

    cache = {}
    print("arm tcruzi", flush=True)
    primary = analyse_arm("Trypanosoma cruzi", tcruzi_rows, PHEN_TYPES, True, None, cache,
                          with_overlap=True)
    print("arm human", flush=True)
    human = analyse_arm("human panel", human_rows, POTENCY_TYPES, True, None, cache)
    print("arm leishmania", flush=True)
    leish = analyse_arm("Leishmania donovani", ldon_rows, PHEN_TYPES, True, None, cache)
    print("sensitivity duplicate", flush=True)
    dup = analyse_arm("Trypanosoma cruzi duplicates kept", tcruzi_rows, PHEN_TYPES, False, None, cache)
    print("sensitivity potency", flush=True)
    pot = analyse_arm("Trypanosoma cruzi plus Potency", tcruzi_rows, PHEN_TYPES + ("Potency",), True, None, cache)
    print("sensitivity confidence", flush=True)
    conf_arm = analyse_arm("Trypanosoma cruzi confidence>=8", tcruzi_rows, PHEN_TYPES, True, 8, cache)
    print("sensitivity assay cluster", flush=True)
    assay_cl = analyse_arm("Trypanosoma cruzi assay clusters", tcruzi_rows, PHEN_TYPES, True, None, cache,
                           cluster_field="assay")
    print("sensitivity subsample", flush=True)
    sub = analyse_arm("Trypanosoma cruzi subsampled oversized", tcruzi_rows, PHEN_TYPES, True, None, cache,
                      subsample=True)
    print("cliff function check", flush=True)
    check = {
        "largest_included": largest_group_check(tcruzi_rows, cache, None),
        "named_cliff_assay": largest_group_check(tcruzi_rows, cache, "CHEMBL3110415"),
    }

    arm_diff = None
    if primary["estimable"] and human["estimable"]:
        arm_diff = boot_arm_difference(primary, human)
        if arm_diff and not arm_diff["contains_estimate"]:
            raise RuntimeError(f"arm-difference interval misses its estimate: {arm_diff}")

    print("pubchem", flush=True)
    name_counts = Counter()
    for row in primary["kept_for_names"]:
        if row.get("molecule_pref_name"):
            name_counts[row["molecule_pref_name"]] += 1
    # Prefer names that appear more than once: they are the ones likely to have replicates.
    candidate_names = [n for n, _c in name_counts.most_common(30) if n and len(n) > 3]
    pub = pubchem_spread(candidate_names[:12])

    print("literature", flush=True)
    works = related()

    # sensitivities
    sens = []

    def contrast_text(arm):
        if not arm.get("contrast") or not arm["estimable"]:
            return ("The contrast was not estimated "
                    f"(floor clusters {arm['n_floor_clusters']}, structural similar pairs {arm['n_structural_similar']}). "
                    "The interval does not exclude zero because there is no interval."), False, {}
        c = arm["contrast"]
        holds = bool(c["excludes_zero"])
        word = "excludes zero" if holds else "does not exclude zero"
        text = (f"Contrast {c['estimate']:.4f}, interval {c['ci_text']}, "
                f"n = {c['n_units']} clusters, floor clusters {arm['n_floor_clusters']}, "
                f"structural similar pairs {arm['n_structural_similar']}. The interval {word}.")
        return text, holds, {"estimate": c["estimate"], "ci": c["ci"], "n_units": c["n_units"]}

    text, holds, nums = contrast_text(dup)
    n_flagged = int(dup["filter"].get("n_flagged_potential_duplicate") or 0)
    text = (f"Rows carrying potential_duplicate among the phenotypic IC50 and EC50 rows: {n_flagged}. " + text)
    sens.append(sensitivity_entry("Duplicate deposition kept", holds, text, {**nums, "n_flagged_potential_duplicate": n_flagged}))
    text, holds, nums = contrast_text(pot)
    n_pot_rows = int(pot["n_potency_rows"])
    n_pot_capped = int(pot["n_potency_rows_above_parent_cap"])
    potency_untested = n_pot_rows > 0 and n_pot_capped * 2 > n_pot_rows
    if potency_untested:
        holds = False
    pot_extra = (
        f" Potency rows kept {n_pot_rows}. "
        f"The {MAX_MOLS}-parent cap removes {n_pot_capped} of {n_pot_rows} Potency rows. "
        f"Structural similar pairs {pot['n_structural_similar']} against {primary['n_structural_similar']} "
        f"on the IC50/EC50 arm. "
    )
    if potency_untested:
        pot_extra += (
            "Those capped rows are the Potency screen, so this entry does not test that endpoint "
            "on its own and does not hold."
        )
    else:
        pot_extra += "The parent cap still removes the largest Potency assay groups."
    sens.append(sensitivity_entry("Phenotypic Potency endpoint included", holds, text + pot_extra, {
        **nums,
        "n_potency_rows": pot["n_potency_rows"],
        "n_potency_rows_above_parent_cap": pot["n_potency_rows_above_parent_cap"],
        "n_structural_similar": pot["n_structural_similar"],
        "n_oversized_groups": pot["n_oversized_groups"],
        "largest_oversized": max(pot["oversized"], key=lambda o: o["n_parents"]) if pot["oversized"] else None,
    }))
    conf_text, conf_holds, conf_nums = contrast_text(conf_arm)
    top_targets = ", ".join(
        f"{t['target_chembl_id']} {t['n_rows']}" for t in conf_arm.get("target_counts") or []
    ) or "none"
    n_368 = next((t["n_rows"] for t in conf_arm.get("target_counts") or []
                  if t["target_chembl_id"] == "CHEMBL368"), 0)
    cw = conf_arm.get("cliff_pair_wilson") or {}
    fw = conf_arm.get("floor_pair_wilson") or {}
    if conf_arm.get("contrast") and conf_arm["contrast"].get("not_estimable"):
        conf_holds = False
        conf_text = (
            f"The contrast is not estimable. {conf_arm['contrast']['method']}. "
            f"Cliff pairs {conf_arm['k_cliffs']} of {conf_arm['n_structural_similar']}. "
            f"Cliff-side Wilson interval on those pairs {cw.get('ci_text')}. "
            f"Within-assay replicate pairs {conf_arm['n_floor_pairs']}, "
            f"floor-side Wilson interval on those pairs {fw.get('ci_text')}. "
        )
        conf_nums = {}
    conf_extra = (
        f"Rows kept {conf_arm['n_rows_kept']} against {primary['n_rows_kept']} on the unfiltered phenotypic arm. "
        f"Low-confidence rows dropped {conf_arm['filter'].get('n_dropped_low_confidence', 0)}. "
        f"Rows on CHEMBL368 inside this slice: {n_368}. "
        f"The confidence filter drops the unassigned whole-organism target rather than repeating the primary sample. "
        f"Leading targets by row count: {top_targets}."
    )
    sens.append(sensitivity_entry("Confidence score at least 8", conf_holds, conf_text + conf_extra, {
        **conf_nums,
        "n_rows_kept": conf_arm["n_rows_kept"],
        "n_dropped_low_confidence": conf_arm["filter"].get("n_dropped_low_confidence", 0),
        "n_rows_chembl368": n_368,
        "n_structural_similar": conf_arm["n_structural_similar"],
        "k_cliffs": conf_arm["k_cliffs"],
        "n_floor_pairs": conf_arm["n_floor_pairs"],
        "cliff_pair_wilson": cw.get("ci"),
        "floor_pair_wilson": fw.get("ci"),
        "target_counts": conf_arm.get("target_counts"),
        "not_estimable": True if conf_arm.get("contrast") and conf_arm["contrast"].get("not_estimable") else False,
    }))
    text, holds, nums = contrast_text(assay_cl)
    sens.append(sensitivity_entry("Assay-clustered bootstrap", holds, text, nums))
    text, holds, nums = contrast_text(leish)
    if leish.get("floor") and leish["floor"].get("bootstrap_degenerate") and leish.get("estimable"):
        text += (
            f" The within-assay floor is {leish['floor']['estimate']:.4f} on {leish['n_floor_pairs']} pairs "
            f"and its cluster bootstrap has zero width, so the published upper bound is {leish['floor']['ci'][1]:.4f}. "
            f"The contrast lower bound is the cliff lower bound minus that upper bound."
        )
    sens.append(sensitivity_entry("Leishmania donovani phenotypic arm", holds, text, nums))

    # PubChem is a convenience sample of named drugs. The decision is within-AID versus
    # the ChEMBL within-assay floor, which is the stratum of the primary estimand.
    within_pub = pub.get("within_aid")
    floor_pack = primary.get("floor")
    census_totals = (primary.get("refused_census") or {}).get("totals") or {}
    sub_floor = primary.get("refused_subsample") or {}
    per_cid = []
    for comp in pub.get("compounds") or []:
        per_cid.append(
            f"{comp.get('name')} CID {comp.get('cid')}: cross-AID {comp.get('k_cross')} of "
            f"{comp.get('n_cross_pairs')} pairs, within-AID {comp.get('k_within')} of {comp.get('n_within_pairs')}"
        )
    per_cid_text = "; ".join(per_cid) if per_cid else "no compound resolved"
    n_cross_total = sum(int(c.get("n_cross_pairs") or 0) for c in pub.get("compounds") or [])
    largest = max(pub.get("compounds") or [{"n_cross_pairs": 0}], key=lambda c: int(c.get("n_cross_pairs") or 0))
    if (within_pub and not within_pub.get("degenerate") and floor_pack and not floor_pack.get("degenerate")):
        diff_ci, sep = conservative_difference(within_pub["ci"], floor_pack["ci"])
        pub_text = (
            f"Within-AID 1-log rate {within_pub['estimate']:.4f}, interval {within_pub['ci_text']}, "
            f"n = {within_pub['n_units']} compound clusters, pairs {within_pub.get('n_pairs')}. "
            f"ChEMBL within-assay floor {floor_pack['estimate']:.4f}, interval {floor_pack['ci_text']}. "
            f"Unpaired difference interval [{diff_ci[0]:.4f}, {diff_ci[1]:.4f}] "
            f"{'excludes zero' if sep else 'does not exclude zero'}. "
            f"Per CID, {per_cid_text}. "
            f"Cross-AID pairs {n_cross_total}, of which {largest.get('name')} CID {largest.get('cid')} "
            f"contributes {largest.get('n_cross_pairs')}. "
            f"That cross-AID stratum is not the within-assay estimand. "
            f"Refused ChEMBL replicate groups contain {census_totals.get('n_within_assay')} within-assay pairs "
            f"({census_totals.get('k_within_assay')} at 1 log) and "
            f"{census_totals.get('n_cross_document')} enumerated cross-document pairs "
            f"({census_totals.get('k_cross_document')} at 1 log). "
            f"Six named drugs are a convenience sample, not a sample of the cliff pairs."
        )
        sub_cross = sub_floor.get("cross_document") or {}
        if sub_cross and not sub_cross.get("degenerate"):
            pub_text += (
                f" Seeded subsample of the refused groups gives a cross-document rate "
                f"{sub_cross['estimate']:.4f}, interval {sub_cross['ci_text']}, "
                f"n = {sub_cross['n_units']} clusters. That subsample is not the decision for this entry."
            )
        sens.append(sensitivity_entry("PubChem cross-AID potency spread", sep, pub_text, {
            "within_aid_estimate": within_pub["estimate"],
            "within_aid_ci": within_pub["ci"],
            "within_aid_n_pairs": within_pub.get("n_pairs"),
            "chembl_within_assay": floor_pack["estimate"],
            "difference_ci": diff_ci,
            "n_compounds": pub["n_resolved_used"],
            "n_cross_pairs": n_cross_total,
            "largest_cid": largest.get("cid"),
            "largest_cid_cross_pairs": largest.get("n_cross_pairs"),
            "refused_within_assay_pairs": census_totals.get("n_within_assay"),
            "refused_within_assay_at_cut": census_totals.get("k_within_assay"),
            "refused_cross_document_pairs": census_totals.get("n_cross_document"),
            "refused_cross_document_at_cut": census_totals.get("k_cross_document"),
            "subsample_cross_document": None if not sub_cross else sub_cross.get("estimate"),
            "subsample_cross_document_ci": None if not sub_cross else sub_cross.get("ci"),
        }))
    else:
        sens.append(sensitivity_entry(
            "PubChem cross-AID potency spread", False,
            "The PubChem within-AID rate or the ChEMBL within-assay floor has no non-degenerate interval, "
            "so a difference was not estimated and does not exclude zero. "
            f"Per CID, {per_cid_text}.",
            {"n_compounds": pub.get("n_resolved_used"), "n_cross_pairs": n_cross_total},
        ))

    # Human floor versus published point, using our CI shifted by the published rate.
    pub_rate = float(PANEL_MEASURED["within_assay"]["false_cliff_rate_at_1_log"])
    if human.get("floor") and not human["floor"]["degenerate"]:
        lo = human["floor"]["ci"][0] - pub_rate
        hi = human["floor"]["ci"][1] - pub_rate
        sep = lo > 0 or hi < 0
        inside = human["floor"]["ci"][0] <= pub_rate <= human["floor"]["ci"][1]
        sens.append(sensitivity_entry(
            "Human panel floor versus published six-target floor", inside,
            f"Our human within-assay floor {human['floor']['estimate']:.4f}, interval {human['floor']['ci_text']}. "
            f"Published within-assay rate {pub_rate:.4f}. "
            f"The published point {'lies inside' if inside else 'lies outside'} the recomputed interval. "
            f"Difference interval [{lo:.4f}, {hi:.4f}] "
            f"{'excludes zero' if sep else 'does not exclude zero'}. "
            "This entry is scored on whether the published point lies inside the recomputed interval.",
            {"our_estimate": human["floor"]["estimate"], "published": pub_rate,
             "difference_ci": [lo, hi], "published_inside_interval": inside,
             "difference_excludes_zero": sep},
        ))
    else:
        sens.append(sensitivity_entry(
            "Human panel floor versus published six-target floor", False,
            "Our human within-assay floor has no interval, so the difference from the published rate "
            "does not exclude zero.",
            {"published": pub_rate},
        ))

    if primary["n_oversized_groups"] == 0:
        sens.append(sensitivity_entry(
            "Seeded subsample of oversized assay groups", False,
            "Zero assay groups exceeded the parent cap, so no subsampled contrast exists and this check "
            "does not exclude zero on an alternate sample.",
            {"n_oversized_groups": 0},
        ))
    else:
        text, holds, nums = contrast_text(sub)
        text = (f"Oversized groups in the primary set: {primary['n_oversized_groups']}. " + text)
        sens.append(sensitivity_entry("Seeded subsample of oversized assay groups", holds, text, {
            **nums, "n_oversized_groups": primary["n_oversized_groups"],
        }))

    ov = primary.get("floor_overlap") or {}
    rc = ov.get("restricted_contrast")
    if rc and rc.get("ci") and not rc.get("not_estimable") and not rc.get("degenerate"):
        rc_holds = bool(rc.get("excludes_zero"))
        rc_word = "excludes zero" if rc_holds else "does not exclude zero"
        sens.append(sensitivity_entry(
            "Cliff rate on assays that supply within-assay replicates",
            rc_holds,
            f"Overlap assays {ov.get('n_floor_assays')}. "
            f"One-log cliffs inside those assays {ov.get('k_cliffs_in_floor_assays')} of {ov.get('k_cliffs')}. "
            f"Structural similar pairs inside those assays {ov.get('n_structural_in_floor_assays')} "
            f"of {ov.get('n_structural_similar')}. "
            f"Restricted contrast {rc['estimate']:.4f}, interval {rc['ci_text']}, "
            f"n = {rc['n_units']} clusters. The interval {rc_word}. "
            "The primary contrast still pools cliff assays that contributed no within-assay replicate pair.",
            {"estimate": rc["estimate"], "ci": rc["ci"], "n_units": rc["n_units"],
             "n_floor_assays": ov.get("n_floor_assays"),
             "k_cliffs_in_floor_assays": ov.get("k_cliffs_in_floor_assays"),
             "n_structural_in_floor_assays": ov.get("n_structural_in_floor_assays")},
        ))
    else:
        sens.append(sensitivity_entry(
            "Cliff rate on assays that supply within-assay replicates", False,
            "The overlap-restricted contrast was not estimated, so it does not exclude zero.",
            {"n_floor_assays": ov.get("n_floor_assays")},
        ))

    def _leave_entry(what, block, cliff_pack):
        rate = (block or {}).get("rate")
        if not rate or rate.get("degenerate") or not rate.get("ci") or not cliff_pack or not cliff_pack.get("ci"):
            sens.append(sensitivity_entry(
                what, False,
                "The leave-one-out floor was not estimated, so it does not exclude the cliff interval.",
                {},
            ))
            return
        below = float(rate["ci"][1]) < float(cliff_pack["ci"][0])
        sens.append(sensitivity_entry(
            what, below,
            f"Dropped {block.get('dropped')}. Remaining false cliffs {block.get('k_remaining')} of "
            f"{block.get('n_pairs_remaining')} pairs, {block.get('n_clusters_remaining')} clusters. "
            f"Floor {rate['estimate']:.4f}, interval {rate['ci_text']}, n = {rate['n_units']} clusters. "
            f"Cliff-rate interval {cliff_pack['ci_text']}. "
            f"The floor interval {'lies entirely below' if below else 'is not entirely below'} "
            "the cliff-rate interval.",
            {"estimate": rate["estimate"], "ci": rate["ci"], "n_units": rate["n_units"],
             "k_remaining": block.get("k_remaining"),
             "n_pairs_remaining": block.get("n_pairs_remaining"),
             "dropped": block.get("dropped"),
             "floor_below_cliff_interval": below},
        ))

    _leave_entry(
        "Leave-one-assay within-assay floor",
        ov.get("leave_one_assay"), primary.get("cliff"),
    )
    _leave_entry(
        "Leave-one-molecule-cluster within-assay floor",
        ov.get("leave_one_molecule"), primary.get("cliff"),
    )

    # Reference panel numbers copied from the library constant at runtime.
    reference_panel = {
        "within_assay_rate": float(PANEL_MEASURED["within_assay"]["false_cliff_rate_at_1_log"]),
        "within_assay_ci": [float(x) for x in PANEL_MEASURED["within_assay"]["false_cliff_rate_at_1_log_ci"]],
        "within_assay_n_pairs": int(PANEL_MEASURED["within_assay"]["n_pairs"]),
        "cross_document_rate": float(PANEL_MEASURED["cross_document"]["false_cliff_rate_at_1_log"]),
        "cross_document_ci": [float(x) for x in PANEL_MEASURED["cross_document"]["false_cliff_rate_at_1_log_ci"]],
        "cross_document_n_pairs": int(PANEL_MEASURED["cross_document"]["n_pairs"]),
        "note": "Copied from biotech.replicates.PANEL_MEASURED at runtime. Not this brief's estimate.",
    }

    primary_ok = bool(primary["estimable"])
    decision = {
        "primary_excludes_zero": bool(primary_ok and primary["contrast"]["excludes_zero"]),
        "secondary_excludes_zero": bool(arm_diff and arm_diff["excludes_zero"]),
        "arm_difference": arm_diff,
        "first_cut": primary["first_cut_nonoverlap"],
        "n_cuts_nonoverlap": primary["n_cuts_nonoverlap"],
    }

    truncated = bool(tcruzi_info.get("truncated") or tcruzi_info.get("assay_truncated")
                     or ldon_info.get("truncated") or any(human_trunc.values()))
    n_fail = sum(1 for s in sens if not s["holds"])
    # The primary contrast can exclude zero while the pre-registered human comparison does not,
    # separation fails above 1 log, and the attributable ratio is wide. Confidence stays at 0.50
    # in that case, below either reviewer's ceiling.
    confidence = 0.50
    if not primary_ok:
        confidence = 0.34
    elif not decision["primary_excludes_zero"]:
        confidence = 0.42
    if truncated:
        confidence = min(confidence, 0.4)
    if n_fail * 2 > len(sens):
        confidence = min(confidence, 0.46)
    checks_agree = all(c.get("agrees") for c in check.values() if isinstance(c, dict) and "agrees" in c)
    if not checks_agree:
        confidence = min(confidence, 0.4)
    ov_conf = primary.get("floor_overlap") or {}
    rc_conf = ov_conf.get("restricted_contrast") or {}
    if not (rc_conf.get("excludes_zero") and not rc_conf.get("degenerate")):
        confidence = min(confidence, 0.40)
    else:
        confidence = min(confidence, 0.46)
    loa_rate = ((ov_conf.get("leave_one_assay") or {}).get("rate") or {})
    cliff_pack = primary.get("cliff") or {}
    if loa_rate.get("ci") and cliff_pack.get("ci"):
        if float(loa_rate["ci"][1]) >= float(cliff_pack["ci"][0]):
            confidence = min(confidence, 0.38)

    status = "completed" if primary_ok else "inconclusive"

    def drop_heavy(arm):
        arm = dict(arm)
        arm.pop("kept_for_names", None)
        arm.pop("cliff_kn", None)
        arm.pop("noise_kn", None)
        return arm

    findings = []
    if primary_ok:
        findings.append(finding(
            "Trypanosoma cruzi within-assay contrast of the analogue cliff rate excluding identical fingerprints minus the same-compound false-cliff noise floor",
            primary["contrast"], "rate difference", primary["contrast"]["n_units"],
        ))
        findings.append(finding(
            "Trypanosoma cruzi within-assay analogue cliff rate excluding identical fingerprints at Tanimoto 0.8 and a 1 log cut",
            primary["cliff"], "fraction", primary["cliff"]["n_units"],
        ))
        findings.append(finding(
            "Trypanosoma cruzi within-assay same-compound false-cliff noise floor at a 1 log cut",
            primary["floor"], "fraction", primary["floor"]["n_units"],
        ))
        if primary.get("attributable_ratio"):
            findings.append(finding(
                "Trypanosoma cruzi set-level rate ratio of the within-assay noise floor to the analogue cliff rate",
                primary["attributable_ratio"], "ratio of rates", primary["attributable_ratio"]["n_units"],
            ))
        findings.append({
            "claim": "Identical-fingerprint cliffs excluded from the Trypanosoma cruzi within-assay cliff rate",
            "value": int(primary["n_identical_cliffs"]),
            "n": int(primary["n_identical_pairs"]) if primary["n_identical_pairs"] else int(primary["n_structural_similar"]),
            "unit": "pairs",
        })
        findings.append({
            "claim": "Number of pre-registered cuts at which the Trypanosoma cruzi cliff-rate interval lies entirely above the noise-floor interval",
            "value": int(primary["n_cuts_nonoverlap"]),
            "n": len(CUTS),
            "unit": "cuts",
        })
    else:
        findings.append({
            "claim": "Trypanosoma cruzi within-assay replicate molecule clusters available for the noise-floor contrast",
            "value": int(primary["n_floor_clusters"]),
            "n": int(primary["n_floor_pairs"]),
            "unit": "clusters",
        })
    if human.get("estimable"):
        findings.append(finding(
            "Human target panel within-assay contrast of the analogue cliff rate excluding identical fingerprints minus the noise floor",
            human["contrast"], "rate difference", human["contrast"]["n_units"],
        ))
    if arm_diff and not arm_diff["degenerate"]:
        findings.append(finding(
            "Difference between the Trypanosoma cruzi within-assay contrast and the human target-panel contrast",
            arm_diff, "rate difference", arm_diff["n_units"],
        ))
    ov_f = primary.get("floor_overlap") or {}
    rc_f = ov_f.get("restricted_contrast")
    if rc_f and rc_f.get("ci_text") and not rc_f.get("degenerate") and not rc_f.get("not_estimable"):
        findings.append(finding(
            "Trypanosoma cruzi within-assay contrast restricted to assays that also supply a same-compound replicate pair",
            rc_f, "rate difference", rc_f["n_units"],
        ))
    rcl = ov_f.get("restricted_cliff")
    if rcl and rcl.get("ci_text") and not rcl.get("degenerate"):
        findings.append(finding(
            "Trypanosoma cruzi analogue cliff rate on assays that supply a within-assay same-compound replicate",
            rcl, "fraction", rcl["n_units"],
        ))
    loa_f = (ov_f.get("leave_one_assay") or {}).get("rate")
    if loa_f and loa_f.get("ci_text") and not loa_f.get("degenerate"):
        findings.append(finding(
            "Trypanosoma cruzi within-assay false-cliff noise floor after dropping the assay that holds the most one-log replicate pairs",
            loa_f, "fraction", loa_f["n_units"],
        ))

    limitations = [
        "ChEMBL records what was published. A compound measured once contributes no replicate pair, and a missing measurement is not evidence that the compound is quiet.",
        "When the cluster bootstrap of a zero rate has zero width, that rate is reported with a one-sided Wilson upper bound on its molecule clusters. A contrast is not given that bound on the pooled cluster count. If the floor alone is stuck at zero, the contrast lower bound subtracts the floor's Wilson upper from the cliff lower bound. If both sides are stuck at zero, the contrast is not estimated.",
        "Rows with no target_chembl_id stay in the analogue-pair table and are skipped when replicate groups are built. The count is n_rows_no_target on each arm.",
        "Replicate groups above the size cap are absent from the primary floor. Almost all of the pairs those groups would have formed are cross-document. The within-assay pair count inside them is in refused_census.",
        "The floor is the false-positive rate of a cliff rule across a set of same-compound pairs. It folds assay-format differences in with transcription error. It was not subtracted from any pair or any molecule.",
        "The primary contrast pools cliff pairs from every included assay and replicate pairs from the assays that happen to contain a within-assay repeat. Most one-log cliffs sit outside that replicate-assay set, so the primary contrast transports the floor onto assays that did not supply it. The overlap-restricted contrast is the same-assay reading.",
        "The within-assay false-cliff count can concentrate in one assay and one parent. The leave-one-assay and leave-one-molecule floors are the check on that concentration.",
        "The cross-document bar in Figure 3 is the rate on pairs the size cap kept. The diamond is the cluster-bootstrap rate after enumerated refused pairs are added. Groups above 800 measurements are not in that diamond.",
        "Analogue pairs are formed inside one assay and compared with the within-assay floor. A conventional dataset-wide cliff, which mixes laboratories inside a single median potency, is a different estimand and is not the primary result.",
        f"Assay groups with more than {MAX_MOLS} parents are absent from the primary cliff rate. A seeded subsample of those groups is a sensitivity, not the primary.",
        f"Replicate groups larger than {MAX_GROUP_SIZE} measurements are refused. The floor does not include the most-replicated reference compounds.",
        "Identical Morgan fingerprints include true duplicate structures, stereoisomers the fingerprint cannot see, and bit collisions. All of those are removed from the cliff rate because this representation cannot attribute the potency gap to a structural change.",
        "The phenotypic arm keeps every confidence score. Many whole-organism assays are legitimately unassigned. Filtering at 8 is reported as a sensitivity because it deletes that annotation class.",
        "Target organism on an activity row is the assigned target's organism, which is often not the organism in the well. The assay-organism join is the phenotypic definition.",
        "PubChem uses up to 6 named compounds that happened to carry a pref_name and a resolvable CID. That is a convenience sample of reference drugs, not a sample of the cliff pairs. The sensitivity decision compares the within-AID rate with the ChEMBL within-assay floor. Cross-AID spread is a different stratum and does not decide the entry.",
        "Countries are not a factor in these assays. The Latin American link is the disease geography of T. cruzi and Leishmania, not the location of the screening laboratory.",
    ]
    if truncated:
        limitations.append(
            "At least one pull was truncated by a record or assay cap. Counts from that pull are a lower bound and a rate over them is a rate over a prefix of the archive's order."
        )
    if not checks_agree:
        limitations.append(
            "The pair loop and activity_cliffs did not report the same counts on every checked assay group. The cliff rate should be read with that disagreement in view."
        )

    gaps = [
        "No plate-level instrument file sits behind ChEMBL activity rows, so the within-assay floor is a floor on deposited rows.",
        "PubChem assay summaries do not name the depositing laboratory, so a cross-AID potency gap is not a pure inter-laboratory replicate.",
    ]

    # Release label from the live status document when the client can fetch it.
    release = None
    try:
        status_doc = chembl.c.get("status.json")
        release = (status_doc or {}).get("chembl_db_version") or (status_doc or {}).get("chembl_release_version")
    except Exception:
        release = None

    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    sources = [
        {"name": "ChEMBL", "query": "assay_organism=Trypanosoma cruzi, assay_type=F, pchembl activities",
         "n_records": int(tcruzi_info.get("n_activities") or 0), "retrieved_at": now},
        {"name": "ChEMBL", "query": "assay_organism=Leishmania donovani, assay_type=F, pchembl activities",
         "n_records": int(ldon_info.get("n_activities") or 0), "retrieved_at": now},
        {"name": "ChEMBL", "query": "activities for CHEMBL204, CHEMBL244, CHEMBL279, CHEMBL233, CHEMBL217, CHEMBL240",
         "n_records": int(sum(len(v) for v in human_by.values())), "retrieved_at": now},
        {"name": "PubChem", "query": "assay summary for up to 6 pref_names from the T. cruzi replicate set",
         "n_records": int(sum(c.get("n_rows") or 0 for c in pub.get("compounds") or [])), "retrieved_at": now},
    ]

    question = ("At Morgan Tanimoto >= 0.8 and an absolute pChEMBL gap of 1.0, what fraction of the "
                "within-assay cliff rate on whole-organism Trypanosoma cruzi assays is the same-compound "
                "measurement floor, and does that contrast differ from a pre-registered human target panel?")

    result = {
        "slug": "cliff-rate-vs-noise-floor",
        "question": question,
        "status": status,
        "key_findings": findings,
        "data": {
            "sources": sources,
            "n_records_analysed": int(primary["n_rows_kept"] + human["n_rows_kept"]),
            "datasets": [
                {"key": "chembl", "title": "ChEMBL", "version": release or "live REST",
                 "doi_display": release or "ChEMBL live REST",
                 "url": "https://www.ebi.ac.uk/chembl/",
                 "n_records": int(tcruzi_info.get("n_activities") or 0)},
                {"key": "pubchem", "title": "PubChem", "version": "PUG-REST",
                 "doi_display": "PubChem PUG-REST",
                 "url": "https://pubchem.ncbi.nlm.nih.gov/",
                 "n_records": sources[-1]["n_records"]},
            ],
            "provenance": {
                "chembl_db_version": release,
                "module_check": module_check,
                "drop_potential_duplicates": True,
                "phenotypic_standard_types": list(PHEN_TYPES),
                "human_standard_types": list(POTENCY_TYPES),
                "group_on": "parent_molecule_chembl_id",
                "units": "nM",
            },
        },
        "sensitivity": sens,
        "limitations": limitations,
        "confidence": confidence,
        "figures": [],
        "countries": ["all LATAM"],
        "related_work": works,
        "capability_gaps": gaps,
        "preregistered": True,
        "exploratory": False,
        "runtime_s": None,
        "model": "cursor-grok-4.6",
        "hypothesis": json.loads((here / "prereg.json").read_text())["hypothesis"],
        "decision_rule": json.loads((here / "prereg.json").read_text())["decision_rule"],
        "parameters": {
            "seed": SEED, "n_boot": N_BOOT, "max_mols": MAX_MOLS, "sim_threshold": SIM_THRESHOLD,
            "primary_cut": PRIMARY_CUT, "cuts": list(CUTS), "max_group_size": MAX_GROUP_SIZE,
            "fp_radius": FP_RADIUS, "fp_bits": FP_BITS, "min_floor_clusters": MIN_FLOOR_CLUSTERS,
            "max_pubchem": MAX_PUBCHEM,
        },
        "pulls": {
            "trypanosoma_cruzi": tcruzi_info,
            "leishmania_donovani": ldon_info,
            "human_n_rows": int(sum(len(v) for v in human_by.values())),
            "human_n_truncated": int(sum(1 for v in human_trunc.values() if v)),
            "human_truncated": human_trunc,
        },
        "primary": drop_heavy(primary),
        "human": drop_heavy(human),
        "leishmania": drop_heavy(leish),
        "reference_panel": reference_panel,
        "decision": decision,
        "pubchem": {k: v for k, v in pub.items() if k != "rows"},
        "cliff_function_check": check,
        "curve_note": "Marginal intervals on each cut. nonoverlap_cliff_above_floor is cliff_ci_low > floor_ci_high.",
    }
    # pubchem compounds should not retain raw rows; pubchem_spread already stored summaries only
    # in compounds. Good.

    # Figures
    plot.style()
    import matplotlib.pyplot as plt

    def _band(ax, cuts, packs, label, color):
        xs, ys, lo, hi = [], [], [], []
        for cut, pack in zip(cuts, packs):
            if not pack or pack.get("degenerate"):
                continue
            xs.append(cut)
            ys.append(pack["estimate"])
            lo.append(pack["estimate"] - pack["ci"][0])
            hi.append(pack["ci"][1] - pack["estimate"])
        if not xs:
            return
        ax.errorbar(xs, ys, yerr=[lo, hi], fmt="o-", color=color, label=label, capsize=3)

    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    _band(ax, [row["cut"] for row in primary["curve"]], [row["cliff"] for row in primary["curve"]],
          "Cliff rate, identical fingerprints removed", "#2a78d6")
    _band(ax, [row["cut"] for row in primary["curve"]], [row["floor"] for row in primary["curve"]],
          "Within-assay same-compound floor", "#eb6834")
    ax.set_xlabel("Absolute pChEMBL cut")
    ax.set_ylabel("Fraction of pairs")
    ax.set_title("T. cruzi cliffs and the within-assay floor")
    ax.set_ylim(0, 1)
    ax.legend()
    plot.save(fig, figdir / "fig1_tcruzi_cut_curve.png")

    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    labels, ests, yerr_lo, yerr_hi, colors = [], [], [], [], []
    palette = ["#2a78d6", "#1baf7a", "#eb6834", "#5c5c5c"]
    series = [("T. cruzi", primary.get("contrast")), ("L. donovani", leish.get("contrast")),
              ("Human panel", human.get("contrast")),
              ("T. cruzi minus human", arm_diff)]
    for lab, c in series:
        if not c or c.get("degenerate") or not c.get("ci"):
            continue
        labels.append(lab)
        ests.append(c["estimate"])
        yerr_lo.append(c["estimate"] - c["ci"][0])
        yerr_hi.append(c["ci"][1] - c["estimate"])
        colors.append(palette[len(labels) - 1])
    if labels:
        ax.bar(labels, ests, color=colors, yerr=[yerr_lo, yerr_hi], capsize=4)
    ax.axhline(0, color="#898781", linewidth=1)
    ax.set_ylabel("Cliff rate minus within-assay floor")
    ax.set_title("Contrast by arm")
    plot.save(fig, figdir / "fig2_contrast_by_arm.png")

    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    stratum_labels = ["within_assay", "cross_assay_same_document", "cross_document"]
    short = ["Within assay", "Same document", "Cross document\n(size cap kept)"]
    x = np.arange(len(short))
    width = 0.36
    for shift, arm, label, color in (
        (-width / 2, primary, "T. cruzi, cap kept", "#2a78d6"),
        (width / 2, human, "Human panel, cap kept", "#eb6834"),
    ):
        ys, lo, hi = [], [], []
        for s in stratum_labels:
            rate = (arm["strata"].get(s) or {}).get("rate")
            if not rate or rate.get("degenerate"):
                ys.append(np.nan)
                lo.append(0)
                hi.append(0)
                continue
            ys.append(rate["estimate"])
            lo.append(max(0.0, rate["estimate"] - rate["ci"][0]))
            hi.append(max(0.0, rate["ci"][1] - rate["estimate"]))
        ax.bar(x + shift, ys, width=width, color=color, label=label, yerr=[lo, hi], capsize=3)
    pooled = ((primary.get("cross_document_pool") or {}).get("pooled") or {})
    if pooled.get("ci") and not pooled.get("degenerate"):
        ax.errorbar(
            [2 - width / 2], [pooled["estimate"]],
            yerr=[[max(0.0, pooled["estimate"] - pooled["ci"][0])],
                  [max(0.0, pooled["ci"][1] - pooled["estimate"])]],
            fmt="D", color="#111111", capsize=3, markersize=6,
            label="T. cruzi cross document, enumerated refused pairs included",
        )
    ax.set_xticks(x)
    ax.set_xticklabels(short)
    ax.set_ylabel("False-cliff rate at 1 log")
    ax.set_title("Same-compound floor by stratum")
    ax.set_ylim(0, 1)
    ax.legend(fontsize=8)
    plot.save(fig, figdir / "fig3_floor_by_stratum.png")

    wilson_cuts = primary.get("floor_wilson_cuts") or []
    wilson_note = (
        f" At cuts {', '.join(str(c) for c in wilson_cuts)} the floor cluster bootstrap has zero width, "
        "so that bar is a one-sided Wilson upper bound on molecule clusters."
        if wilson_cuts else
        " Every bar is a cluster-bootstrap 95% interval."
    )
    leish_method = ((leish.get("contrast") or {}).get("method") or "")
    leish_note = (
        " The L. donovani bar is the cliff cluster-bootstrap interval shifted by a one-sided Wilson upper bound on the floor, because the floor cluster bootstrap has zero width."
        if "Wilson" in leish_method else
        " Each bar uses the contrast interval stored for that arm."
    )
    pool = (primary.get("cross_document_pool") or {})
    refused_pack = pool.get("refused_enumerated") or {}
    pooled_pack = pool.get("pooled") or {}
    fig3_note = (
        " Bars are the pairs the size cap kept. "
        f"The black diamond adds {refused_pack.get('n_pairs')} enumerated refused cross-document pairs "
        f"({refused_pack.get('k')} at 1 log) to the T. cruzi cross-document bar and resamples molecule clusters. "
        f"Pooled rate {pooled_pack.get('estimate')} on {pooled_pack.get('n_pairs')} pairs. "
        "The within-assay bar is the primary stratum and does not include those refused pairs."
        if refused_pack.get("n_pairs") else
        " Bars are cluster-bootstrap 95% intervals on the pairs the size cap kept."
    )
    result["figures"] = [
        {"file": "figures/fig1_tcruzi_cut_curve.png",
         "caption": "Trypanosoma cruzi functional IC50/EC50 assays. Fraction of within-assay pairs clearing each potency cut. Blue: analogue pairs with Morgan Tanimoto >= 0.8 after identical fingerprints are removed. Orange: same-compound pairs inside one assay." + wilson_note},
        {"file": "figures/fig2_contrast_by_arm.png",
         "caption": "Cliff rate minus within-assay same-compound false-cliff rate at a 1-log cut, plus the pre-registered difference of the T. cruzi contrast minus the human-panel contrast. Identical fingerprints are excluded from the cliff rate. A value above zero means analogue pairs clear the cut more often than replicate pairs, or, for the fourth bar, that the T. cruzi contrast exceeds the human contrast." + leish_note},
        {"file": "figures/fig3_floor_by_stratum.png",
         "caption": "Same-compound false-cliff rate at 1 log, by how the two measurements are related. Strata are not pooled." + fig3_note},
    ]

    result["runtime_s"] = round(time.perf_counter() - t0, 1)
    result["capsule"] = capsule(prereg_path=str(here / "prereg.json"), analysis_path=str(here / "analysis.py"))
    result = json_safe(result)
    (out / "result.json").write_text(json.dumps(result, indent=2))
    write_brief(out / "brief.md", result)
    print("wrote", out, "status", result["status"], "runtime", result["runtime_s"], flush=True)


if __name__ == "__main__":
    main()
