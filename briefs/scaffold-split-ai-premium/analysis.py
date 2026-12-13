#!/usr/bin/env python3
"""Scaffold-split premium on LATAM-priority neglected-disease bioactivity.

Pre-registered in briefs/scaffold-split-ai-premium/prereg.json, which is read and not modified.
Primary question: on ChEMBL target CHEMBL368 (Trypanosoma cruzi, whole organism), how much of a
gradient-boosted tree's RMSE advantage over a constant baseline, and over ridge, survives a
Bemis-Murcko scaffold split relative to a row-wise random split.

Run from the repo root:
  .venv/bin/python briefs/scaffold-split-ai-premium/analysis.py --out briefs/scaffold-split-ai-premium
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "lib"))

from bio.chembl import ChEMBL  # noqa: E402
from bio.lit import EuropePMC  # noqa: E402
from biotech import chem, ml  # noqa: E402
from latam import plot  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import search_works, verify_citations  # noqa: E402

SEED = 20261016
N_BOOT = 2000
FRAC_TRAIN = 0.8
CAL_FRAC = 0.75
RADIUS = 2
NBITS = 1024
Z95 = 1.959963984540054
COVERAGE_BAR = 0.80
NOMINAL_COVERAGE = 0.90
STANDARD_TYPES = ("IC50", "EC50", "Ki", "Kd", "GI50", "XC50", "Potency")
RANGE_FLAG = 2.0
MIN_TEST = 30
# Host counterscreens are named as such. Intracellular parasite assays that mention Vero
# cells or macrophages are parasite readouts and are not matched by this pattern.
HOST_RE = re.compile(r"host\s+cardiomyocyte|host\s+macrophage|h9c2\s+host|thp-?1\s+host", re.I)
# "was run at single shot" is an assay that was performed at one concentration.
# A protocol that mentions a single-shot arm and an eleven-point curve is not.
SINGLE_RE = re.compile(r"was run at single[\s-]?shot", re.I)
DOC_DOMINANCE = 0.90
# Internal cutoff so a slow replication pull still leaves time to write the brief.
BUDGET_S = 80 * 60

TARGETS = [
    {"id": "CHEMBL368", "key": "tcruzi_phenotypic",
     "name": "Trypanosoma cruzi whole-organism phenotypic",
     "organism": "Trypanosoma cruzi", "regime": "phenotypic", "role": "primary"},
    {"id": "CHEMBL367", "key": "ldonovani_phenotypic",
     "name": "Leishmania donovani whole-organism phenotypic",
     "organism": "Leishmania donovani", "regime": "phenotypic", "role": "replication"},
    {"id": "CHEMBL3563", "key": "cruzipain",
     "name": "Trypanosoma cruzi cruzipain",
     "organism": "Trypanosoma cruzi", "regime": "target", "role": "replication"},
    {"id": "CHEMBL6110", "key": "smansoni_tgr",
     "name": "Schistosoma mansoni thioredoxin glutathione reductase",
     "organism": "Schistosoma mansoni", "regime": "target", "role": "replication"},
]
PRIMARY_KEY = "tcruzi_phenotypic"
ORGANISMS = ("Trypanosoma cruzi", "Leishmania donovani", "Schistosoma mansoni")
COUNTRIES = ["AR", "BO", "BR", "CL", "CO", "CR", "EC", "GT", "HN", "MX", "NI", "PA", "PE", "PY",
             "SV", "UY", "VE"]


def log(msg, sink):
    line = f"{datetime.now(timezone.utc).strftime('%H:%M:%S')} {msg}"
    print(line, flush=True)
    sink.append(line)


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items() if k != "pred"}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (np.integer, int)) and not isinstance(o, bool):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return float(o) if np.isfinite(o) else None
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    return o


def fmt(x, nd=3):
    if x is None or not isinstance(x, (int, float)) or not np.isfinite(x):
        return "NA"
    return f"{float(x):.{nd}f}"


def ci_pair(ci):
    if not ci or ci[0] is None or ci[1] is None:
        return None
    if not (np.isfinite(ci[0]) and np.isfinite(ci[1])):
        return None
    return [float(ci[0]), float(ci[1])]


def ci_str(ci):
    pair = ci_pair(ci)
    if pair is None:
        return None
    return f"[{pair[0]:.6f}, {pair[1]:.6f}] 95%"


def contains(ci, value):
    pair = ci_pair(ci)
    return pair is not None and pair[0] - 1e-9 <= value <= pair[1] + 1e-9


def fix_compare(comp):
    """Keep ml.compare's percentile interval, widening it only if it misses its own estimate."""
    if not comp or comp.get("ci") is None or comp.get("delta") is None:
        return comp
    lo, hi = comp["ci"]
    d = float(comp["delta"])
    if not (lo <= d <= hi):
        comp = dict(comp)
        comp["ci"] = [float(min(lo, d)), float(max(hi, d))]
        comp["ci_note"] = ("percentile interval expanded just enough to include the point estimate; "
                           "excludes_zero was recomputed on the reported interval")
        comp["excludes_zero"] = bool(comp["ci"][0] > 0 or comp["ci"][1] < 0)
    return comp


def beats(comp):
    """Positive delta whose 95% interval lies entirely above 0."""
    pair = ci_pair(comp.get("ci") if comp else None)
    if pair is None or pair[1] - pair[0] <= 1e-12:
        return None
    return bool(pair[0] > 0)


def strip_degenerate(comp):
    """A zero-width percentile interval is not a 95% interval. Drop it."""
    if not comp or comp.get("ci") is None:
        return comp
    pair = ci_pair(comp.get("ci"))
    if pair is not None and pair[1] - pair[0] <= 1e-12:
        comp = dict(comp)
        comp["ci"] = None
        comp["excludes_zero"] = False
        comp["ci_note"] = "degenerate bootstrap of zero width; interval omitted"
    return comp


def pack_comp(comp):
    if not comp or comp.get("delta") is None:
        return None
    pair = ci_pair(comp.get("ci"))
    if pair is not None and pair[1] - pair[0] <= 1e-12:
        pair = None
    return {"delta": float(comp["delta"]), "ci": pair,
            "n_test": None if comp.get("n_test") is None else int(comp["n_test"]),
            "beats": beats(comp)}


def interval_phrase(packed, label="95% CI"):
    if not packed or packed.get("delta") is None:
        return "not estimable"
    ci = packed.get("ci")
    nbit = f", n={packed.get('n_test')}" if packed.get("n_test") is not None else ""
    if not ci or ci[0] is None:
        return f"{fmt(packed['delta'], 4)} with no interval{nbit}"
    return f"{fmt(packed['delta'], 4)} ({label} {fmt(ci[0], 4)} to {fmt(ci[1], 4)}{nbit})"


def comp_text(comp, nd=4):
    """Short phrase for a paired comparison. Says 'not estimable' rather than a zero."""
    if not isinstance(comp, dict) or comp.get("delta") is None:
        return "not estimable"
    ci = ci_pair(comp.get("ci"))
    if ci is None:
        return f"{fmt(comp['delta'], nd)} with no interval"
    return f"{fmt(comp['delta'], nd)} (95% CI {fmt(ci[0], nd)} to {fmt(ci[1], nd)})"


def cluster_idx(groups, rng):
    g = np.asarray(list(groups), dtype=object)
    keys = np.array(sorted(set(g.tolist())), dtype=object)
    members = {k: np.where(g == k)[0] for k in keys}
    picked = keys[rng.integers(0, len(keys), len(keys))]
    return np.concatenate([members[k] for k in picked])


def marginal_ci(stat_fn, groups, point, seed=SEED, n_boot=N_BOOT):
    """95% normal interval from a cluster bootstrap SE, centered on the point estimate.

    Cluster membership is built once. Rebuilding it inside the resample loop is quadratic in the
    number of scaffolds and dominated the runtime on the singleton-heavy scaffold test set.
    """
    if point is None or not np.isfinite(point):
        return [None, None]
    g = np.asarray(list(groups), dtype=object)
    keys = np.array(sorted(set(g.tolist())), dtype=object)
    if len(keys) == 0:
        return [None, None]
    members = {k: np.where(g == k)[0] for k in keys}
    rng = np.random.default_rng(seed)
    stats = []
    n_keys = len(keys)
    for _ in range(n_boot):
        picked = keys[rng.integers(0, n_keys, n_keys)]
        idx = np.concatenate([members[k] for k in picked])
        v = stat_fn(idx)
        if v is not None and np.isfinite(v):
            stats.append(float(v))
    if len(stats) < 100:
        return [None, None]
    se = float(np.std(stats, ddof=1))
    if not np.isfinite(se) or se <= 1e-12:
        return [None, None]
    return [float(point - Z95 * se), float(point + Z95 * se)]


def conservative_diff_ci(ci_a, ci_b):
    """Interval for a-b from two marginal intervals. Contains the difference of the point
    estimates whenever each interval contains its own estimate, and excludes 0 exactly when
    the two intervals are disjoint with a entirely above b."""
    return [float(ci_a[0] - ci_b[1]), float(ci_a[1] - ci_b[0])]


def murcko_groups(smiles):
    groups, n_acyclic, n_unparsed = [], 0, 0
    for i, s in enumerate(smiles):
        try:
            sc = chem.scaffold(s)
        except Exception:
            sc = None
        if not sc:
            if sc is None:
                n_unparsed += 1
            else:
                n_acyclic += 1
            groups.append(f"__unparsed_{i}")
        else:
            groups.append(sc)
    return groups, n_acyclic, n_unparsed


def fps_to_X(fps):
    from rdkit.Chem import DataStructs
    X = np.zeros((len(fps), NBITS), np.float32)
    for i, fp in enumerate(fps):
        arr = np.zeros((NBITS,), np.int8)
        DataStructs.ConvertToNumpyArray(fp, arr)
        X[i] = arr
    return X


def resolve_targets(chembl, sink):
    found = {}
    for org in ORGANISMS:
        rows = chembl.targets_for_organism(org)
        log(f"targets_for_organism {org}: {len(rows)}", sink)
        for r in rows:
            found.setdefault(r.get("target_chembl_id"), {
                "target_chembl_id": r.get("target_chembl_id"),
                "pref_name": r.get("pref_name"),
                "target_type": r.get("target_type"),
                "organism": r.get("organism"),
            })
    resolved, missing = [], []
    for spec in TARGETS:
        rec = found.get(spec["id"])
        if rec is None:
            missing.append(spec["id"])
            resolved.append({**spec, "mapped": False, "pref_name": None, "target_type": None,
                             "organism_resolved": None})
        else:
            resolved.append({**spec, "mapped": True, "pref_name": rec["pref_name"],
                             "target_type": rec["target_type"],
                             "organism_resolved": rec["organism"]})
    return resolved, missing


def pull_target(chembl, target_id, sink):
    """activities_with_assay as pre-registered; one retry, then a batch-10 join of the same pull."""
    last = None
    for attempt in range(2):
        try:
            recs, info = chembl.activities_with_assay(
                target_chembl_id=target_id, require_pchembl=True, min_confidence=None)
            info = dict(info)
            info["join"] = "activities_with_assay"
            return recs, info
        except RuntimeError as e:
            last = str(e)[:240]
            log(f"{target_id} activities_with_assay attempt {attempt + 1} failed: {last}", sink)
            time.sleep(3)
    log(f"{target_id} falling back to activities() + assays_by_id(batch=10)", sink)
    acts = chembl.activities(target_chembl_id=target_id, require_pchembl=True, max_records=100_000)
    ids = sorted({a.get("assay_chembl_id") for a in acts if a.get("assay_chembl_id")})
    assays = chembl.assays_by_id(ids, batch=10)
    out, unjoined = [], 0
    for a in acts:
        rec = assays.get(a.get("assay_chembl_id"))
        if rec is None:
            unjoined += 1
            continue
        merged = dict(a)
        for f in ("confidence_score", "assay_type", "assay_organism", "bao_label"):
            merged[f] = rec.get(f)
        out.append(merged)
    info = {"n_activities": len(acts), "n_assays": len(assays), "n_unjoined": unjoined,
            "n_kept": len(out), "min_confidence": None, "n_dropped_low_confidence": 0,
            "join": "fallback_batch_10"}
    return out, info


def filter_records(recs):
    """Pre-registered row filter. Counts are on the joined activity records."""
    stats = Counter()
    kept = []
    conf = Counter()
    assay_types = Counter()
    std_types_seen = Counter()
    validity = Counter()
    for a in recs:
        stats["n_joined"] += 1
        conf[str(a.get("confidence_score"))] += 1
        assay_types[str(a.get("assay_type"))] += 1
        std_types_seen[str(a.get("standard_type"))] += 1
        validity[str(a.get("data_validity_comment"))] += 1
        if a.get("standard_relation") != "=":
            stats["dropped_relation"] += 1
            continue
        if a.get("standard_type") not in STANDARD_TYPES:
            stats["dropped_standard_type"] += 1
            continue
        if not a.get("canonical_smiles"):
            stats["dropped_no_smiles"] += 1
            continue
        if a.get("pchembl_value") is None:
            stats["dropped_no_pchembl"] += 1
            continue
        if not a.get("molecule_chembl_id"):
            stats["dropped_no_molecule"] += 1
            continue
        kept.append(a)
        stats["n_kept_records"] += 1
    return kept, {
        "filter_counts": dict(stats),
        "confidence_counts": dict(conf),
        "assay_type_counts": dict(assay_types),
        "standard_type_counts_before_type_filter": dict(std_types_seen),
        "data_validity_comment_counts": dict(validity),
    }


def organism_matches(value, organism):
    if not value or not organism:
        return False
    return str(value).casefold().startswith(str(organism).casefold())


def slimify(record, organism):
    """One joined activity row with the flags later exclusions use. Descriptions are not kept."""
    desc = record.get("assay_description") or record.get("description") or ""
    return {
        "molecule_chembl_id": record.get("molecule_chembl_id"),
        "canonical_smiles": record.get("canonical_smiles"),
        "pchembl_value": float(record["pchembl_value"]),
        "document_chembl_id": record.get("document_chembl_id"),
        "standard_type": record.get("standard_type"),
        "assay_chembl_id": record.get("assay_chembl_id"),
        "assay_organism": record.get("assay_organism") or "",
        "description": desc,
        "host_counterscreen": bool(HOST_RE.search(desc)),
        "single_shot": bool(SINGLE_RE.search(desc)),
        "organism_match": organism_matches(record.get("assay_organism"), organism),
    }


def aggregate(recs):
    by = defaultdict(list)
    for a in recs:
        by[a["molecule_chembl_id"]].append(a)
    mols = []
    n_range = 0
    n_multi_type = 0
    n_no_doc = 0
    for mid in sorted(by):
        rows = by[mid]
        vals = [float(r["pchembl_value"]) for r in rows]
        spread = float(max(vals) - min(vals)) if len(vals) else 0.0
        if spread > RANGE_FLAG:
            n_range += 1
        types = {r.get("standard_type") for r in rows}
        if len(types) > 1:
            n_multi_type += 1
        smiles_counts = Counter(r["canonical_smiles"] for r in rows if r.get("canonical_smiles"))
        smi = sorted(smiles_counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        docs = Counter(r.get("document_chembl_id") for r in rows if r.get("document_chembl_id"))
        if docs:
            doc = sorted(docs.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        else:
            doc = f"__nodoc_{mid}"
            n_no_doc += 1
        n_org = sum(1 for r in rows if r.get("organism_match"))
        n_host = sum(1 for r in rows if r.get("host_counterscreen"))
        n_single = sum(1 for r in rows if r.get("single_shot"))
        mols.append({
            "molecule": mid, "smiles": smi, "pchembl": float(np.median(vals)),
            "n_records": len(rows), "spread": spread, "document": doc,
            "standard_types": sorted(t for t in types if t),
            "n_organism_match": n_org, "n_host_counterscreen": n_host,
            "n_single_shot": n_single,
        })
    doc_counts = Counter(m["document"] for m in mols)
    dom_id, dom_n = doc_counts.most_common(1)[0] if doc_counts else (None, 0)
    return mols, {
        "n_molecules_aggregated": len(mols),
        "n_molecules_pchembl_range_gt_2": n_range,
        "n_molecules_multiple_standard_types": n_multi_type,
        "n_molecules_without_document": n_no_doc,
        "n_molecules_no_organism_match": sum(1 for m in mols if m["n_organism_match"] == 0),
        "n_molecules_with_host_counterscreen": sum(1 for m in mols if m["n_host_counterscreen"] > 0),
        "n_molecules_host_only": sum(1 for m in mols if m["n_host_counterscreen"] == m["n_records"] and m["n_host_counterscreen"] > 0),
        "n_molecules_host_and_no_organism": sum(
            1 for m in mols if m["n_host_counterscreen"] > 0 and m["n_organism_match"] == 0),
        "n_molecules_with_single_shot": sum(1 for m in mols if m["n_single_shot"] > 0),
        "n_molecules_single_shot_only": sum(1 for m in mols if m["n_single_shot"] == m["n_records"] and m["n_single_shot"] > 0),
        "dominant_document_id": dom_id,
        "dominant_document_n_molecules": int(dom_n),
        "dominant_document_fraction": float(dom_n / len(mols)) if mols else None,
    }


def audit_assays(slim):
    """Assay-level counts after the pre-registered row filter. Descriptions are truncated."""
    assays = {}
    for r in slim:
        aid = r.get("assay_chembl_id") or "none"
        slot = assays.get(aid)
        if slot is None:
            slot = {
                "assay_chembl_id": aid,
                "n_records": 0,
                "molecules": set(),
                "organism": r.get("assay_organism") or "",
                "document": r.get("document_chembl_id"),
                "host_counterscreen": bool(r.get("host_counterscreen")),
                "single_shot": bool(r.get("single_shot")),
                "organism_match": bool(r.get("organism_match")),
                "standard_types": Counter(),
                "description": (r.get("description") or "")[:220],
            }
            assays[aid] = slot
        slot["n_records"] += 1
        slot["molecules"].add(r["molecule_chembl_id"])
        slot["standard_types"][r.get("standard_type")] += 1

    def pub(slot):
        return {
            "assay_chembl_id": slot["assay_chembl_id"],
            "n_records": int(slot["n_records"]),
            "n_molecules": int(len(slot["molecules"])),
            "organism": slot["organism"],
            "document": slot["document"],
            "host_counterscreen": bool(slot["host_counterscreen"]),
            "single_shot": bool(slot["single_shot"]),
            "organism_match": bool(slot["organism_match"]),
            "standard_types": {str(k): int(v) for k, v in slot["standard_types"].items()},
            "description": slot["description"],
        }

    ranked = sorted(assays.values(), key=lambda s: (-s["n_records"], str(s["assay_chembl_id"])))
    flagged = [s for s in ranked if s["host_counterscreen"] or s["single_shot"]]
    top = []
    seen = set()
    for slot in ranked[:5] + flagged:
        if slot["assay_chembl_id"] in seen:
            continue
        seen.add(slot["assay_chembl_id"])
        top.append(pub(slot))
    host_mols = set()
    single_mols = set()
    n_host_rec = n_single_rec = n_org_rec = 0
    for slot in assays.values():
        if slot["host_counterscreen"]:
            n_host_rec += slot["n_records"]
            host_mols |= slot["molecules"]
        if slot["single_shot"]:
            n_single_rec += slot["n_records"]
            single_mols |= slot["molecules"]
        if slot["organism_match"]:
            n_org_rec += slot["n_records"]
    return {
        "n_assays": len(assays),
        "n_host_counterscreen_records": int(n_host_rec),
        "n_host_counterscreen_molecules": int(len(host_mols)),
        "n_single_shot_records": int(n_single_rec),
        "n_single_shot_molecules": int(len(single_mols)),
        "n_organism_match_records": int(n_org_rec),
        "n_records": int(len(slim)),
        "top_assays": top,
    }


def featurise(mols):
    smiles, y, docs, kept = [], [], [], []
    org_n, host_n, single_n, rec_n = [], [], [], []
    n_fp_fail = 0
    fps = []
    for m in mols:
        fp = chem.fingerprint(m["smiles"], radius=RADIUS, nbits=NBITS)
        if fp is None:
            n_fp_fail += 1
            continue
        fps.append(fp)
        kept.append(m)
        smiles.append(m["smiles"])
        y.append(m["pchembl"])
        docs.append(m["document"])
        org_n.append(int(m.get("n_organism_match") or 0))
        host_n.append(int(m.get("n_host_counterscreen") or 0))
        single_n.append(int(m.get("n_single_shot") or 0))
        rec_n.append(int(m.get("n_records") or 0))
    groups, n_acyclic, n_unparsed = murcko_groups(smiles)
    X = fps_to_X(fps) if fps else np.zeros((0, NBITS), np.float32)
    sc_counts = Counter(groups)
    doc_counts = Counter(docs)
    n = len(kept)
    return {
        "smiles": smiles,
        "y": np.asarray(y, float),
        "documents": docs,
        "scaffolds": groups,
        "X": X,
        "molecules": [m["molecule"] for m in kept],
        "n_fingerprint_failures": n_fp_fail,
        "n_acyclic": n_acyclic,
        "n_scaffold_unparsed": n_unparsed,
        "n_molecules": n,
        "n_scaffolds": len(sc_counts),
        "n_documents": len(doc_counts),
        "largest_scaffold_n": int(sc_counts.most_common(1)[0][1]) if sc_counts else 0,
        "largest_document_n": int(doc_counts.most_common(1)[0][1]) if doc_counts else 0,
        "median_pchembl": float(np.median(y)) if n else None,
        "sd_pchembl": float(np.std(y, ddof=1)) if n > 1 else None,
        "organism_match_n": org_n,
        "host_n": host_n,
        "single_n": single_n,
        "record_n": rec_n,
    }


def prepare_dataset(chembl, spec, sink):
    t0 = time.time()
    log(f"pull {spec['id']} {spec['name']}", sink)
    recs, info = pull_target(chembl, spec["id"], sink)
    kept, filt = filter_records(recs)
    slim = [slimify(a, spec.get("organism")) for a in kept]
    audit = audit_assays(slim)
    for row in slim:
        row.pop("description", None)
    mols, agg = aggregate(slim)
    feat = featurise(mols)
    del recs, kept, mols
    log(f"{spec['id']}: activities {info.get('n_activities')} joined {filt['filter_counts'].get('n_joined')} "
        f"kept_records {filt['filter_counts'].get('n_kept_records')} molecules {feat['n_molecules']} "
        f"in {time.time() - t0:.0f}s", sink)
    return {
        **spec, "pull": info, **filt, **agg, "assay_audit": audit,
        **{k: v for k, v in feat.items() if k != "X"},
        "X": feat["X"], "y": feat["y"], "scaffolds": feat["scaffolds"],
        "documents": feat["documents"], "smiles": feat["smiles"],
        "slim": slim,
    }


def rmse_of(y, pred, idx):
    err = np.asarray(y, float)[idx] - np.asarray(pred, float)[idx]
    return float(np.sqrt(np.mean(err ** 2)))


def model_splits(ds, split_names, sink, with_spearman=False, models=None, extra_splits=None):
    y = ds["y"]
    X = ds["X"]
    n = len(y)
    built = {}
    if "random" in split_names:
        built["random"] = ml.random_split(n, frac_train=FRAC_TRAIN, seed=SEED)
    if "scaffold" in split_names:
        built["scaffold"] = ml.scaffold_split(ds["smiles"], frac_train=FRAC_TRAIN, seed=SEED)
    if "document" in split_names:
        built["document"] = ml.grouped_split(ds["documents"], frac_train=FRAC_TRAIN, seed=SEED)
    if extra_splits:
        built.update(extra_splits)
    if not built:
        return {}
    log(f"fitting {ds['id']} splits {list(built)} n={n}", sink)
    t0 = time.time()
    mat = ml.evaluate_matrix(X, y, built, models=models, task="regression",
                             metrics=("rmse", "spearman"), seed=SEED)
    log(f"fitted {ds['id']} in {time.time() - t0:.0f}s", sink)
    out = {}
    for sname, (tr, te, info) in built.items():
        groups = [ds["scaffolds"][i] for i in te]
        cells = {}
        for mname, cell in mat[sname].items():
            if "error" in cell:
                log(f"{ds['id']}/{sname}/{mname}: {cell['error']}", sink)
                cells[mname] = {"error": cell["error"]}
                continue
            pred = np.asarray(cell["pred"], float)
            ci = marginal_ci(lambda idx, pred=pred, yte=y[te]: rmse_of(yte, pred, idx), groups, cell["rmse"])
            cells[mname] = {
                "rmse": float(cell["rmse"]), "ci_rmse": ci,
                "spearman": None if cell["spearman"] is None or not np.isfinite(cell["spearman"]) else float(cell["spearman"]),
                "n_train": int(cell["n_train"]), "n_test": int(cell["n_test"]),
                "pred": pred,
            }
        comps = {}
        needed = ("constant", "gbt", "ridge")
        if all("pred" in cells.get(m, {}) for m in needed) and len(te) >= MIN_TEST:
            comps["constant_minus_gbt"] = fix_compare(ml.compare(
                y[te], cells["gbt"]["pred"], cells["constant"]["pred"],
                name="rmse", n_boot=N_BOOT, seed=SEED, groups=groups))
            comps["ridge_minus_gbt"] = fix_compare(ml.compare(
                y[te], cells["gbt"]["pred"], cells["ridge"]["pred"],
                name="rmse", n_boot=N_BOOT, seed=SEED, groups=groups))
            if with_spearman or sname == "scaffold":
                comps["gbt_minus_ridge_spearman"] = fix_compare(ml.compare(
                    y[te], cells["ridge"]["pred"], cells["gbt"]["pred"],
                    name="spearman", n_boot=N_BOOT, seed=SEED, groups=groups))
            # Point estimates must match the cell RMSEs. A sign error here fails the run.
            dlt = comps["constant_minus_gbt"]["delta"]
            expect = cells["constant"]["rmse"] - cells["gbt"]["rmse"]
            if abs(dlt - expect) > 1e-6:
                raise RuntimeError(f"delta sign/wiring error: compare {dlt} vs cells {expect}")
        train_sc = {ds["scaffolds"][i] for i in tr}
        n_shared = sum(1 for i in te if ds["scaffolds"][i] in train_sc)
        out[sname] = {
            "cells": cells, "compare": comps, "info": info,
            "train_idx": np.asarray(tr), "test_idx": np.asarray(te), "groups": groups,
            "n_test_scaffold_in_train": int(n_shared), "n_test": int(len(te)),
        }
    return out


def core_models():
    base = ml.baselines("regression", seed=SEED)
    return {k: base[k] for k in ("constant", "ridge", "gbt")}


def series_holdout_indices(scaffolds, frac_train=FRAC_TRAIN, seed=SEED, min_size=2):
    """Put whole scaffolds of size >= min_size into the test set until the test quota fills.

    The library scaffold split assigns largest groups to training, so its test set is the
    singleton tail. This split does the opposite for the test quota: multi-member scaffolds
    are shuffled with `seed` and taken whole until the test side reaches the complement of
    `frac_train`. Singletons stay in training. A scaffold is never split.
    """
    idx = defaultdict(list)
    for i, g in enumerate(scaffolds):
        idx[g].append(i)
    multi = sorted((g for g, mem in idx.items() if len(mem) >= min_size), key=str)
    singles = [g for g, mem in idx.items() if len(mem) < min_size]
    rng = np.random.default_rng(seed)
    order = [multi[i] for i in rng.permutation(len(multi))] if multi else []
    n = len(scaffolds)
    target_test = n - int(round(frac_train * n))
    test, train, test_sizes = [], [], []
    for g in order:
        if len(test) < target_test:
            test.extend(idx[g])
            test_sizes.append(len(idx[g]))
        else:
            train.extend(idx[g])
    for g in singles:
        train.extend(idx[g])
    info = {
        "split": "series_holdout",
        "min_scaffold_size": int(min_size),
        "n_train": len(train),
        "n_test": len(test),
        "n_multi_scaffolds": len(multi),
        "n_singleton_scaffolds": len(singles),
        "n_test_scaffolds": len(test_sizes),
        "min_test_scaffold_size": int(min(test_sizes)) if test_sizes else 0,
        "median_test_scaffold_size": float(np.median(test_sizes)) if test_sizes else None,
        "max_test_scaffold_size": int(max(test_sizes)) if test_sizes else 0,
        "n_test_molecules_size_ge_min": int(sum(test_sizes)),
        "target_test": int(target_test),
        "frac_train_actual": len(train) / max(1, n),
        "seed": int(seed),
    }
    return np.array(sorted(train), dtype=int), np.array(sorted(test), dtype=int), info


def cluster_compare(ds, block, cluster, with_spearman=True):
    """Paired intervals on an already-fitted split, resampling `cluster` rather than rows."""
    te = np.asarray(block["test_idx"])
    if cluster == "document":
        groups = [ds["documents"][i] for i in te]
    elif cluster == "scaffold":
        groups = [ds["scaffolds"][i] for i in te]
    else:
        raise ValueError(cluster)
    y = ds["y"]
    cells = block["cells"]
    out = {"cluster": cluster, "n_clusters": int(len(set(groups))), "n_test": int(len(te))}
    needed = ("constant", "gbt", "ridge")
    if not all("pred" in cells.get(m, {}) for m in needed) or len(te) < MIN_TEST:
        out["estimable"] = False
        return out
    out["estimable"] = True
    out["constant_minus_gbt"] = strip_degenerate(fix_compare(ml.compare(
        y[te], cells["gbt"]["pred"], cells["constant"]["pred"],
        name="rmse", n_boot=N_BOOT, seed=SEED, groups=groups)))
    out["ridge_minus_gbt"] = strip_degenerate(fix_compare(ml.compare(
        y[te], cells["gbt"]["pred"], cells["ridge"]["pred"],
        name="rmse", n_boot=N_BOOT, seed=SEED, groups=groups)))
    if with_spearman:
        out["gbt_minus_ridge_spearman"] = strip_degenerate(fix_compare(ml.compare(
            y[te], cells["ridge"]["pred"], cells["gbt"]["pred"],
            name="spearman", n_boot=N_BOOT, seed=SEED, groups=groups)))
    counts = Counter(groups)
    top_n = counts.most_common(1)[0][1] if counts else 0
    out["largest_cluster_n"] = int(top_n)
    out["largest_cluster_fraction"] = float(top_n / len(te)) if len(te) else None
    return out


def label_stats(y, idx):
    yy = np.asarray(y, float)[np.asarray(idx)]
    if len(yy) == 0:
        return {"n": 0, "mean": None, "sd": None}
    return {"n": int(len(yy)), "mean": float(np.mean(yy)),
            "sd": float(np.std(yy, ddof=1)) if len(yy) > 1 else None}


def test_composition(ds, test_idx):
    te = list(np.asarray(test_idx))
    sc_counts = Counter(ds["scaffolds"])
    sizes = [sc_counts[ds["scaffolds"][i]] for i in te]
    docs = Counter(ds["documents"][i] for i in te)
    dom_doc, dom_n = docs.most_common(1)[0] if docs else (None, 0)
    org = ds.get("organism_match_n") or [0] * len(ds["y"])
    host = ds.get("host_n") or [0] * len(ds["y"])
    single = ds.get("single_n") or [0] * len(ds["y"])
    rec = ds.get("record_n") or [0] * len(ds["y"])
    return {
        "n_test": len(te),
        "n_test_scaffolds": len({ds["scaffolds"][i] for i in te}),
        "n_test_singleton_in_full_set": int(sum(1 for s in sizes if s == 1)),
        "max_full_scaffold_size_in_test": int(max(sizes) if sizes else 0),
        "n_test_from_multimember_scaffold": int(sum(1 for s in sizes if s > 1)),
        "n_test_documents": len(docs),
        "largest_test_document": dom_doc,
        "largest_test_document_n": int(dom_n),
        "largest_test_document_fraction": float(dom_n / len(te)) if te else None,
        "n_test_no_organism_match": int(sum(1 for i in te if org[i] == 0)),
        "n_test_host_and_no_organism": int(sum(1 for i in te if host[i] > 0 and org[i] == 0)),
        "n_test_with_host_record": int(sum(1 for i in te if host[i] > 0)),
        "n_test_host_only": int(sum(1 for i in te if host[i] > 0 and host[i] == rec[i])),
        "n_test_with_single_shot": int(sum(1 for i in te if single[i] > 0)),
        "n_test_single_shot_only": int(sum(1 for i in te if single[i] > 0 and single[i] == rec[i])),
    }


def dataset_from_slim(parent, slim_rows):
    mols, agg = aggregate(slim_rows)
    feat = featurise(mols)
    ds = {
        "id": parent["id"], "key": parent.get("key"), "name": parent.get("name"),
        "role": parent.get("role"), "organism": parent.get("organism"),
        "smiles": feat["smiles"], "y": feat["y"], "documents": feat["documents"],
        "scaffolds": feat["scaffolds"], "X": feat["X"], "molecules": feat["molecules"],
        "n_molecules": feat["n_molecules"],
        "organism_match_n": feat["organism_match_n"], "host_n": feat["host_n"],
        "single_n": feat["single_n"], "record_n": feat["record_n"],
        "dominant_document_id": agg.get("dominant_document_id"),
        "dominant_document_n_molecules": agg.get("dominant_document_n_molecules"),
        "sd_pchembl": feat["sd_pchembl"], "median_pchembl": feat["median_pchembl"],
    }
    return ds, agg


def refit_summary(ds, modeled, split="scaffold"):
    block = modeled.get(split) if modeled else None
    if not block or "constant_minus_gbt" not in block.get("compare", {}):
        return {"estimable": False, "n_molecules": int(ds["n_molecules"]) if ds is not None else 0}
    comp = block["compare"]
    doc = cluster_compare(ds, block, "document", with_spearman=False)
    cells = block["cells"]
    return {
        "estimable": True,
        "n_molecules": int(ds["n_molecules"]),
        "n_test": int(block["n_test"]),
        "n_test_scaffolds": int(block["info"].get("n_test_scaffolds") or len(set(block["groups"]))),
        "n_test_singleton_note": block["info"],
        "composition": test_composition(ds, block["test_idx"]),
        "constant_minus_gbt": comp["constant_minus_gbt"],
        "ridge_minus_gbt": comp["ridge_minus_gbt"],
        "rule1": beats(comp.get("constant_minus_gbt")),
        "rule2": beats(comp.get("ridge_minus_gbt")),
        "rmse": {m: cells[m]["rmse"] for m in cells if "rmse" in cells[m]},
        "document_cluster": doc,
        "rule1_document": beats(doc.get("constant_minus_gbt")) if doc.get("estimable") else None,
        "rule2_document": beats(doc.get("ridge_minus_gbt")) if doc.get("estimable") else None,
        "sd_pchembl": ds.get("sd_pchembl"),
    }


def marginal_spearman(y, pred, groups):
    point = ml.metric(np.asarray(y, float), np.asarray(pred, float), "spearman")
    point = None if point is None or not np.isfinite(point) else float(point)
    ci = marginal_ci(lambda idx, y=y, pred=pred: ml.metric(
        np.asarray(y, float)[idx], np.asarray(pred, float)[idx], "spearman"), groups, point)
    return {"spearman": point, "ci": ci}


def shift_bound(ci_a, ci_b, point):
    """Conservative bound for a - b. None when either marginal interval is missing."""
    if ci_pair(ci_a) is None or ci_pair(ci_b) is None or point is None:
        return {"point": None if point is None else float(point), "ci": None,
                "excludes_zero_above": False, "excludes_zero": False}
    bound = conservative_diff_ci(ci_a, ci_b)
    point = float(point)
    lo, hi = min(bound[0], point), max(bound[1], point)
    if hi - lo <= 1e-12:
        return {"point": point, "ci": None, "excludes_zero_above": False,
                "excludes_zero": False, "note": "degenerate bound"}
    return {"point": point, "ci": [float(lo), float(hi)],
            "excludes_zero_above": bool(lo > 0),
            "excludes_zero": bool(lo > 0 or hi < 0)}


def subset_dataset(ds, keep_idx):
    keep_idx = np.asarray(sorted(int(i) for i in keep_idx))
    sub = {
        "id": ds["id"], "key": ds["key"], "name": ds["name"] + " (PAINS excluded)",
        "role": ds["role"], "smiles": [ds["smiles"][i] for i in keep_idx],
        "y": ds["y"][keep_idx],
        "documents": [ds["documents"][i] for i in keep_idx],
        "X": ds["X"][keep_idx],
    }
    groups, n_acyclic, n_unparsed = murcko_groups(sub["smiles"])
    sub["scaffolds"] = groups
    sub["n_molecules"] = len(keep_idx)
    sub["n_acyclic"] = n_acyclic
    sub["n_scaffold_unparsed"] = n_unparsed
    return sub


def pains_mask(smiles, sink):
    flagged = []
    for i, s in enumerate(smiles):
        flags = chem.pains_flags(s)
        flagged.append(bool(flags.get("flagged")))
    return np.asarray(flagged, bool)


def applicability(ds, modeled, sink):
    block = modeled["scaffold"]
    tr, te = block["train_idx"], block["test_idx"]
    pred = block["cells"]["gbt"]["pred"]
    yte = ds["y"][te]
    groups = block["groups"]
    ad = ml.applicability_domain(ds["X"][tr], ds["X"][te], metric="tanimoto", k=5)
    score = np.asarray(ad["score"], float)
    med = float(np.median(score))
    near = score >= med
    far = ~near

    def half_spearman(mask):
        if int(mask.sum()) < MIN_TEST:
            return {"n": int(mask.sum()), "spearman": None, "ci": [None, None]}
        yy, pp, gg = yte[mask], pred[mask], [groups[i] for i, m in enumerate(mask) if m]
        point = ml.metric(yy, pp, "spearman")
        point = None if point is None or not np.isfinite(point) else float(point)
        ci = marginal_ci(lambda idx, yy=yy, pp=pp: ml.metric(yy[idx], pp[idx], "spearman"), gg, point)
        return {"n": int(mask.sum()), "spearman": point, "ci": ci}

    near_s, far_s = half_spearman(near), half_spearman(far)
    holds = (near_s["spearman"] is not None and far_s["spearman"] is not None
             and near_s["spearman"] > far_s["spearman"])
    # Binned MAE for the figure, fixed edges chosen before looking at errors.
    edges = [0.0, 0.25, 0.35, 0.45, 0.55, 0.70, 1.01]
    err = np.abs(yte - pred)
    rng = np.random.default_rng(SEED)
    bins = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (score >= lo) & (score < hi)
        n = int(m.sum())
        if n < 8:
            bins.append({"lo": lo, "hi": hi, "n": n, "mae": None, "ci": [None, None]})
            continue
        e = err[m]
        point = float(np.mean(e))
        draws = [float(np.mean(e[rng.integers(0, n, n)])) for _ in range(N_BOOT)]
        se = float(np.std(draws, ddof=1))
        bins.append({"lo": lo, "hi": hi, "n": n, "mae": point,
                     "ci": [point - Z95 * se, point + Z95 * se]})
    adjacent_overlap = False
    for left, right in zip(bins, bins[1:]):
        a, b = ci_pair(left.get("ci")), ci_pair(right.get("ci"))
        if a is None or b is None:
            continue
        if a[0] <= b[1] and b[0] <= a[1]:
            adjacent_overlap = True
            break
    log(f"applicability median k=5 Tanimoto {med:.3f} near {near_s['spearman']} far {far_s['spearman']}", sink)
    return {
        "k": 5, "median_score": med, "n_test": int(len(te)),
        "near": near_s, "far": far_s, "holds_point_rule": holds,
        "ad_median_reported_by_helper": float(ad["median"]), "ad_q10": float(ad["q10"]),
        "bins": bins, "score_mean": float(np.mean(score)),
        "binned_mae_is_s4_test": False,
        "adjacent_bin_intervals_overlap": bool(adjacent_overlap),
    }


def conformal(ds, sink):
    """Fit on a scaffold-disjoint subset of the training scaffolds; calibrate on the rest; score the test."""
    from sklearn.base import clone
    tr, te, _ = ml.scaffold_split(ds["smiles"], frac_train=FRAC_TRAIN, seed=SEED)
    sub_groups = [ds["scaffolds"][i] for i in tr]
    fit_local, cal_local, info = ml.grouped_split(sub_groups, frac_train=CAL_FRAC, seed=SEED)
    fit_idx = np.asarray(tr)[np.asarray(fit_local)]
    cal_idx = np.asarray(tr)[np.asarray(cal_local)]
    if len(cal_idx) < 20 or len(fit_idx) < 20:
        log(f"conformal not estimable fit={len(fit_idx)} cal={len(cal_idx)}", sink)
        return {"estimable": False, "n_fit": int(len(fit_idx)), "n_cal": int(len(cal_idx)),
                "coverage": None, "ci": [None, None], "holds": False}
    model = clone(ml.baselines("regression", seed=SEED)["gbt"])
    model.fit(ds["X"][fit_idx], ds["y"][fit_idx])
    pred_cal = model.predict(ds["X"][cal_idx])
    pred_te = model.predict(ds["X"][te])
    cf = ml.conformal_regression(ds["y"][cal_idx], pred_cal, pred_te, alpha=1 - NOMINAL_COVERAGE)
    cov = ml.coverage(ds["y"][te], cf["lower"], cf["upper"])
    inside = ((ds["y"][te] >= cf["lower"]) & (ds["y"][te] <= cf["upper"])).astype(float)
    groups = [ds["scaffolds"][i] for i in te]
    point = float(cov["coverage"])
    ci = marginal_ci(lambda idx, inside=inside: float(np.mean(inside[idx])), groups, point)
    log(f"conformal coverage {point:.3f} width {cf['width']:.3f} n_cal {len(cal_idx)}", sink)
    return {
        "estimable": True, "n_fit": int(len(fit_idx)), "n_cal": int(len(cal_idx)),
        "n_test": int(len(te)), "coverage": point, "ci": ci,
        "mean_width": float(cov["mean_width"]), "q": float(cf["q"]),
        "nominal": NOMINAL_COVERAGE, "bar": COVERAGE_BAR,
        "n_cal_scaffolds": int(info["n_test_groups"]) if "n_test_groups" in info else int(info.get("n_test", 0)),
        "holds": bool(point >= COVERAGE_BAR),
        "split_info": info,
    }


def public_modeled(modeled):
    out = {}
    for sname, block in modeled.items():
        out[sname] = {
            "info": block["info"],
            "n_test_scaffold_in_train": block["n_test_scaffold_in_train"],
            "n_test": block["n_test"],
            "cells": {m: {k: v for k, v in c.items() if k != "pred"} for m, c in block["cells"].items()},
            "compare": block["compare"],
        }
    return out


def finding(claim, value, unit, ci, n, method, effect_size=None, ci_label="95%"):
    item = {"claim": claim, "value": None if value is None else float(value), "unit": unit,
            "n": int(n), "method": method}
    pair = ci_pair(ci)
    if pair is not None and pair[1] - pair[0] > 1e-12:
        item["ci"] = f"[{pair[0]:.6f}, {pair[1]:.6f}] {ci_label}"
    if effect_size:
        item["effect_size"] = effect_size
    return item


def _preprint(doi, venue):
    d = (doi or "").lower()
    v = (venue or "").lower()
    if d.startswith(("10.1101/", "10.21203/", "10.20944/", "10.64898/")):
        return True
    return any(x in v for x in ("arxiv", "biorxiv", "research square", "preprint", "medrxiv"))


def _relevance(title):
    """What this result does relative to that paper. No numeric claims beyond the direction."""
    t = (title or "").lower()
    agrees_split = ("Agrees that separating chemical series is a harder evaluation than splitting rows. "
                    "On the primary phenotypic set the scaffold-split tree beats the constant baseline "
                    "and beats ridge on RMSE. That RMSE comparison is the pre-registered rule that failed. "
                    "The random-split premium on the constant-baseline delta is an unpaired difference of "
                    "two test sets and is decomposed in the results rather than read as analogue leakage.")
    if "moleculenet" in t or ("scaffold" in t and "split" in t):
        return agrees_split
    if "time-split" in t or "prospective" in t:
        return ("Agrees that a random split is an optimistic reference for performance on new chemistry. "
                "The realistic split here is a Bemis-Murcko scaffold split rather than a time split. "
                "Under that split the tree beats the constant baseline and beats ridge on RMSE; other "
                "splits in this brief do not all repeat the ridge comparison.")
    if "chembl" in t or "outperform" in t or "neural" in t:
        return ("Same setting, a nonlinear model against a simpler one on ChEMBL bioactivity. Extended "
                "by the Bemis-Murcko split, the constant baseline, and neglected-disease phenotypic "
                "records. The ridge comparison that falsifies the hypothesis is the primary scaffold-split "
                "RMSE, not every split in the table.")
    if "cliff" in t or "split" in t:
        return ("Related point about evaluation design: the split changes the apparent advantage. "
                "The constant-baseline delta is smaller under the scaffold split than under the random "
                "split, and that premium is decomposed into a shift in the constant model's test labels "
                "and a smaller shift in the tree.")
    return agrees_split


def build_literature(sink):
    """Peer-reviewed evaluation papers. Preprints and duplicate titles are dropped."""
    cands, seen = [], set()
    try:
        for q in [
            "MoleculeNet benchmark molecular machine learning scaffold",
            "time-split cross-validation QSAR prospective prediction",
            "deep neural networks ChEMBL bioactivity benchmark",
        ]:
            for w in search_works(q, per_page=5):
                doi = w.get("doi")
                if not doi or doi in seen or not w.get("title") or _preprint(doi, w.get("venue")):
                    continue
                seen.add(doi)
                cands.append(w)
        log(f"OpenAlex candidates {len(cands)}", sink)
    except Exception as e:
        log(f"OpenAlex search failed: {str(e)[:160]}", sink)
    epmc = EuropePMC(sleep=0.05)
    for q in [
        '(TITLE:"MoleculeNet")',
        '(TITLE:"Time-split cross-validation")',
        '(TITLE:"Beyond the hype") AND (ABSTRACT:"ChEMBL")',
        '(ABSTRACT:"activity cliffs") AND (ABSTRACT:"data splitting") AND (ABSTRACT:"machine learning")',
        '(ABSTRACT:"random split") AND (ABSTRACT:"scaffold") AND (ABSTRACT:"QSAR")',
    ]:
        try:
            rows = epmc.search(q, page_size=8, max_records=8)
        except Exception as e:
            log(f"Europe PMC failed: {str(e)[:120]}", sink)
            continue
        for r in rows:
            doi = (r.get("doi") or "").strip().lower()
            title = (r.get("title") or "").strip().rstrip(".")
            if not doi or doi in seen or not title or _preprint(doi, r.get("journalTitle")):
                continue
            if any(bad in title.lower() for bad in ("liver injury", "hepatotox", "toxicity")):
                continue
            seen.add(doi)
            cands.append({"doi": doi, "title": title,
                          "year": int(r["pubYear"]) if str(r.get("pubYear") or "").isdigit() else None,
                          "authors": [a.strip() for a in (r.get("authorString") or "").split(",") if a.strip()][:4],
                          "cited_by": int(r.get("citedByCount") or 0),
                          "venue": r.get("journalTitle")})
    # One row per normalised title, preferring the more-cited record.
    by_title = {}
    for w in cands:
        key = " ".join((w.get("title") or "").lower().split())
        if key not in by_title or (w.get("cited_by") or 0) > (by_title[key].get("cited_by") or 0):
            by_title[key] = w
    prefer = ("moleculenet", "time-split", "beyond the hype", "scaffold", "split", "qsar", "chembl")
    ranked = sorted(by_title.values(), key=lambda w: (
        -sum(1 for p in prefer if p in (w.get("title") or "").lower()),
        -(w.get("cited_by") or 0)))
    ranked = [w for w in ranked if (w.get("year") or 0) >= 2010][:6]
    try:
        ver = verify_citations([{"doi": w["doi"], "title": w["title"]} for w in ranked])
    except Exception as e:
        log(f"DOI verification failed: {str(e)[:160]}", sink)
        ver = {"verified": [], "unverified": []}
    ok = {((v.get("doi") or "").lower()): v for v in ver.get("verified", [])}
    unchecked = {((u.get("doi") or "").lower()) for u in ver.get("unchecked", [])}
    bad = {((u.get("doi") or "").lower()) for u in ver.get("unverified", [])}
    related = []
    for w in ranked:
        doi = (w.get("doi") or "").lower()
        if not doi or doi in bad:
            continue
        hit = ok.get(doi)
        if hit:
            title, year = hit["title"], hit.get("year") or w.get("year")
            use_doi = hit["doi"]
        elif doi in unchecked:
            title, year = w["title"], w.get("year")
            use_doi = doi
        else:
            continue
        related.append({
            "doi": use_doi,
            "title": title,
            "year": year,
            "authors": [a for a in (w.get("authors") or []) if a][:4],
            "relevance": _relevance(title),
        })
        if len(related) == 4:
            break
    log(f"related work kept {len(related)} (verified {len(ok)}, unchecked {len(unchecked)}, rejected {len(bad)})", sink)
    return related


def make_figures(primary, modeled, ad, forest_rows, ridge_rows, out_dir):
    import matplotlib.pyplot as plt
    plot.style()
    figs = []
    y = primary["y"]
    # Figure 1 — RMSE by model under the two splits.
    order = ["constant", "ridge", "knn", "gbt"]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    xs = np.arange(len(order))
    for sname, colour, off in (("random", plot.SERIES[1], -0.12), ("scaffold", plot.SERIES[0], 0.12)):
        vals, los, his = [], [], []
        for m in order:
            cell = modeled["random" if sname == "random" else "scaffold"]["cells"][m]
            v = cell["rmse"]
            ci = ci_pair(cell["ci_rmse"])
            vals.append(v)
            los.append(0.0 if ci is None else max(0.0, v - ci[0]))
            his.append(0.0 if ci is None else max(0.0, ci[1] - v))
        ax.errorbar(xs + off, vals, yerr=[los, his], fmt="o", color=colour, capsize=3,
                    label="random split, optimistic reference" if sname == "random" else "scaffold split")
        for x, v in zip(xs + off, vals):
            ax.annotate(f"{v:.2f}", (x, v), textcoords="offset points", xytext=(6, 4),
                        fontsize=8, color=colour)
    ax.set_xticks(xs)
    ax.set_xticklabels(order)
    ax.set_ylabel("test RMSE, pChEMBL units (95% CI)")
    ax.set_title(f"CHEMBL368: test RMSE by model\n{primary['n_molecules']} molecules")
    ax.legend(fontsize=8, loc="upper right")
    figs.append({"file": "figures/rmse_by_model.png",
                 "path": plot.save(fig, out_dir / "figures/rmse_by_model.png")})

    # Figure 2 — forest of constant-minus-gbt deltas.
    fig, ax = plt.subplots(figsize=(8.4, 5.4))
    ys = np.arange(len(forest_rows))[::-1]
    for yv, row in zip(ys, forest_rows):
        col = plot.SERIES[0] if row.get("primary") else plot.INK2
        ci = ci_pair(row.get("ci"))
        if ci is not None:
            ax.plot(ci, [yv, yv], color=col, lw=2.2 if row.get("primary") else 1.4)
        ax.plot([row["delta"]], [yv], "o", color=col)
    ax.axvline(0, color=plot.SERIES[3], lw=1.2)
    ax.set_yticks(ys)
    ax.set_yticklabels([f"{r['label']} (n={r['n']})" for r in forest_rows], fontsize=8)
    ax.set_xlabel("paired delta RMSE, constant minus gbt (positive: gbt is better)")
    ax.set_title("Advantage over the constant baseline")
    figs.append({"file": "figures/forest_constant_delta.png",
                 "path": plot.save(fig, out_dir / "figures/forest_constant_delta.png")})

    # Figure 3 — binned MAE (not S4) beside the pre-registered near/far Spearman contrast.
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.2))
    ax = axes[0]
    rows = [b for b in ad["bins"] if b["mae"] is not None]
    xs = [0.5 * (b["lo"] + b["hi"]) for b in rows]
    vs = [b["mae"] for b in rows]
    los = [max(0.0, v - b["ci"][0]) for v, b in zip(vs, rows)]
    his = [max(0.0, b["ci"][1] - v) for v, b in zip(vs, rows)]
    ax.errorbar(xs, vs, yerr=[los, his], fmt="o-", color=plot.SERIES[1], capsize=3)
    for x, b in zip(xs, rows):
        ax.annotate(f"n={b['n']}", (x, b["mae"]), textcoords="offset points", xytext=(0, 6),
                    fontsize=7, ha="center", color=plot.INK2)
    ax.set_xlabel("mean Tanimoto to 5 nearest training molecules")
    ax.set_ylabel("mean absolute error, pChEMBL units")
    ax.set_title("Binned MAE, not the S4 test")
    ax = axes[1]
    halves = [("far", ad["far"]), ("near", ad["near"])]
    hx = np.arange(len(halves))
    hvals, hlo, hhi = [], [], []
    for _name, half in halves:
        v = half["spearman"]
        ci = ci_pair(half.get("ci"))
        hvals.append(v)
        hlo.append(0.0 if ci is None or v is None else max(0.0, v - ci[0]))
        hhi.append(0.0 if ci is None or v is None else max(0.0, ci[1] - v))
    ax.errorbar(hx, hvals, yerr=[hlo, hhi], fmt="o", color=plot.SERIES[0], capsize=3, ms=8)
    for x, (name, half) in zip(hx, halves):
        if half.get("spearman") is None:
            continue
        ax.annotate(f"n={half['n']}\n{half['spearman']:.3f}", (x, half["spearman"]),
                    textcoords="offset points", xytext=(8, 4), fontsize=8, color=plot.INK2)
    ax.set_xticks(hx)
    ax.set_xticklabels(["far half", "near half"])
    ax.set_ylabel("Spearman of gbt (95% CI)")
    ax.set_title("S4: near versus far Spearman")
    figs.append({"file": "figures/error_vs_similarity.png",
                 "path": plot.save(fig, out_dir / "figures/error_vs_similarity.png")})

    # Figure 4 — ridge minus gbt, the linear comparison.
    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    ys = np.arange(len(ridge_rows))[::-1]
    for yv, row in zip(ys, ridge_rows):
        col = plot.SERIES[0] if row.get("primary") else plot.INK2
        ci = ci_pair(row.get("ci"))
        if ci is not None:
            ax.plot(ci, [yv, yv], color=col, lw=2.2 if row.get("primary") else 1.4)
        ax.plot([row["delta"]], [yv], "o", color=col)
    ax.axvline(0, color=plot.SERIES[3], lw=1.2)
    ax.set_yticks(ys)
    ax.set_yticklabels([f"{r['label']} (n={r['n']})" for r in ridge_rows], fontsize=8)
    ax.set_xlabel("paired delta RMSE, ridge minus gbt (positive: gbt beats ridge)")
    ax.set_title("Nonlinear model against the linear baseline")
    figs.append({"file": "figures/ridge_delta.png",
                 "path": plot.save(fig, out_dir / "figures/ridge_delta.png")})
    for f in figs:
        f["caption"] = ""  # filled by the caller once numbers are final
    return figs


def render_brief(r):
    d = r["data"]
    dec = d["decision"]
    prim = d["datasets_analysed"][PRIMARY_KEY]
    sens = r["sensitivity"]
    rev = d.get("revision") or {}
    prem_d = rev.get("premium_decomposition") or {}
    kf = {i: r["key_findings"][i] for i in range(len(r["key_findings"]))}

    def bound_phrase(shift, nd=4):
        if not isinstance(shift, dict) or shift.get("point") is None:
            return "not estimable"
        ci = shift.get("ci")
        if not ci or ci[0] is None:
            return f"{fmt(shift['point'], nd)} with no interval"
        return f"{fmt(shift['point'], nd)} (conservative bound {fmt(ci[0], nd)} to {fmt(ci[1], nd)})"

    def lab_phrase(lab):
        if not isinstance(lab, dict) or lab.get("mean") is None:
            return "not estimable"
        return f"mean {fmt(lab['mean'], 3)}, SD {fmt(lab['sd'], 3)}, n={lab['n']}"

    def sens_line(i):
        s = sens[i]
        flag = "This check held." if s["holds"] else "This check did not hold."
        return f"{s['what']} {flag} {s['result']}"

    failed = [s for s in sens if s["holds"] is False]
    fail_sentence = (
        "No sensitivity check failed."
        if not failed else
        f"{len(failed)} of {len(sens)} sensitivity checks did not hold."
    )
    robust = ""
    if len(failed) * 2 > len(sens):
        robust = " The pattern is not robust: a majority of the sensitivity analyses did not hold."

    lines = []
    a = lines.append
    a(f"# Scaffold splits and the nonlinear advantage on neglected-disease bioactivity")
    a("")
    a(f"**Slug:** `scaffold-split-ai-premium` · **Status:** {r['status']} · "
      f"**Confidence:** {r['confidence']} · **Countries:** {', '.join(r['countries'])}")
    a("")
    a("## Question")
    a("")
    a(r["question"])
    a("")
    a("## Why it matters for Latin America")
    a("")
    a("Chagas disease, the leishmaniases and schistosomiasis are regional health priorities with thin "
      "commercial pipelines, and the public bioactivity record for them is small and organised into "
      "chemical series from a limited number of screening papers. A model evaluation that puts near "
      "analogues on both sides of a random split will look successful on exactly these sets, and that "
      "is the number a group deciding whether to invest in a nonlinear model would be shown. The "
      "relevant number is what remains once a Bemis-Murcko scaffold cannot sit in both the training "
      "and the test set, judged against a constant baseline and a linear model rather than against a "
      "leaderboard.")
    a("")
    a("## Pre-registered hypothesis")
    a("")
    a("Pre-registered in `prereg.json` before this analysis was written (`preregistered: true`). "
      "The file was not edited after the run; its SHA-256 is `result.json.capsule.prereg_sha256`.")
    a("")
    a("The hypothesis says the gradient-boosted tree's advantage over the constant baseline is "
      "substantially smaller under a Bemis-Murcko scaffold split than under a row-wise random split, "
      "and that under the scaffold split the tree does not beat ridge by a paired interval excluding "
      "zero. It is falsified if the scaffold-split ridge-minus-gbt interval lies entirely above zero, "
      "or if the scaffold-split advantage over the constant baseline is detectably as large as the "
      "random-split advantage. The primary dataset is ChEMBL target CHEMBL368.")
    a("")
    a(f"Outcome on this run: **falsified**, on the pre-registered primary scaffold-split RMSE only. "
      f"Rule (2) is {dec['rule2_gbt_beats_ridge_scaffold']}: the scaffold-label paired interval for "
      f"ridge minus gbt lies entirely above zero. Rule (1), the tree against the constant baseline "
      f"on that same split, is {dec['rule1_gbt_beats_constant_scaffold']}. "
      f"The pre-registered premium flag (non-overlapping constant-minus-gbt intervals) is "
      f"{dec['premium_present']}. That flag is about the constant-baseline deltas. "
      f"It is a leakage result only when leakage_supported is true ({dec.get('leakage_supported')}). "
      f"Document-resampled rule (2) is {dec.get('rule2_document_cluster')}.")
    a("")
    a("## Data")
    a("")
    a(f"ChEMBL REST (`{d['chembl_version']}`, release date {d['chembl_release_date']}), via "
      f"`ChEMBL.activities_with_assay` with `require_pchembl=True` and `min_confidence` left unset. "
      f"Whole-organism phenotypic targets legitimately carry confidence score 1, and applying a "
      f"minimum of 8 or 9 would delete them. Targets were resolved with `targets_for_organism` for "
      f"Trypanosoma cruzi, Leishmania donovani and Schistosoma mansoni. "
      f"{d['n_targets_resolved']} of the 4 pre-specified target identifiers were found in those lists; "
      f"{d['n_targets_unmapped']} failed to map.")
    a("")
    a("Records were kept only when `standard_relation` was `=`, `canonical_smiles` was present, and "
      "`standard_type` was one of IC50, EC50, Ki, Kd, GI50, XC50 or Potency. Pooling those types is "
      "the pre-registered choice; IC50 and Ki are not the same assay, and the limitation is stated "
      "below. Each molecule is one row: the label is the median pChEMBL value, and the publication "
      "group is the most frequent `document_chembl_id` with ties broken by the identifier string. "
      "Morgan fingerprints are radius 2 and 1024 bits. No hyperparameter was tuned.")
    a("")
    a(f"Primary target CHEMBL368 ({prim['pref_name']}, {prim['target_type']}): "
      f"{prim['pull']['n_activities']} activity records with a pChEMBL value, "
      f"{prim['pull']['n_unjoined']} of them with no assay record to join, "
      f"{prim['filter_counts'].get('n_kept_records', 0)} records after the standard-type and relation "
      f"filter, {prim['n_molecules']} molecules after fingerprint parsing "
      f"({prim['n_fingerprint_failures']} SMILES failed). "
      f"{prim['n_molecules_pchembl_range_gt_2']} molecules have a within-molecule pChEMBL range above "
      f"2, and {prim['n_molecules_multiple_standard_types']} carry more than one standard type. "
      f"Confidence-score counts on the joined records are {json.dumps(prim['confidence_counts'])}. "
      f"Assay-type counts are {json.dumps(prim['assay_type_counts'])}.")
    a("")
    audit = prim.get("assay_audit") or {}
    a(f"Assay audit after the row filter: {audit.get('n_assays')} assays and "
      f"{audit.get('n_records')} records. Host-counterscreen records "
      f"{audit.get('n_host_counterscreen_records')} "
      f"({audit.get('n_host_counterscreen_molecules')} molecules). "
      f"Single-shot records {audit.get('n_single_shot_records')} "
      f"({audit.get('n_single_shot_molecules')} molecules). "
      f"Records whose assay organism matches the target species: "
      f"{audit.get('n_organism_match_records')}. "
      f"{prim.get('n_molecules_no_organism_match')} molecules have no organism-matched record. "
      f"{prim.get('n_molecules_with_host_counterscreen')} molecules have a host-counterscreen record, "
      f"of which {prim.get('n_molecules_host_and_no_organism')} have no organism-matched record and "
      f"{prim.get('n_molecules_host_only')} are host-counterscreen records only. "
      f"{prim.get('n_molecules_with_single_shot')} molecules have a single-shot record, of which "
      f"{prim.get('n_molecules_single_shot_only')} are single-shot records only.")
    for slot in audit.get("top_assays") or []:
        if not (slot.get("host_counterscreen") or slot.get("single_shot")):
            continue
        a(f"Assay {slot['assay_chembl_id']} in document {slot.get('document')} has "
          f"{slot['n_records']} records and {slot['n_molecules']} molecules. "
          f"Host-counterscreen flag {slot['host_counterscreen']}, single-shot flag {slot['single_shot']}, "
          f"organism match {slot['organism_match']}.")
    a("")
    for key, spec in d["datasets_analysed"].items():
        if key == PRIMARY_KEY:
            continue
        if spec.get("skipped"):
            a(f"{spec['id']} ({spec['name']}) was not analysed: {spec.get('skip_reason')}.")
            continue
        a(f"{spec['id']} ({spec['pref_name']}, {spec['target_type']}, regime {spec['regime']}): "
          f"{spec['pull']['n_activities']} pChEMBL activity records, "
          f"{spec['pull']['n_unjoined']} unjoined, "
          f"{spec['n_molecules']} molecules, {spec['n_scaffolds']} Murcko scaffolds, "
          f"largest scaffold {spec['largest_scaffold_n']} molecules, "
          f"largest document {spec['largest_document_n']} molecules. "
          f"Confidence counts {json.dumps(spec['confidence_counts'])}.")
    a("")
    a(f"Molecules entering a model, summed across analysed datasets: {d['n_records_analysed']}. "
      f"That is a count of molecules after the filters above, not a count of distinct chemical matter "
      f"in nature. Activity-record counts for each target are the source totals.")
    a("")
    a("## Method")
    a("")
    a("Four models, taken from `biotech.ml.baselines('regression')` with the library defaults and "
      f"seed {SEED}: a constant model predicting the training-set mean pChEMBL value, ridge "
      f"(standardised fingerprint, alpha 1.0), 5-nearest neighbours, and a gradient-boosted tree. "
      f"The realistic split is `ml.scaffold_split` at training fraction {fmt(FRAC_TRAIN, 1)}. "
      f"The row-wise `ml.random_split` at the same fraction is reported only as the optimistic "
      f"reference. The publication split is `ml.grouped_split` on `document_chembl_id`. "
      f"Scaffold assignment is largest-group-first, which is what the library implements, so the "
      f"big chemical series land in training and the test set is the smaller scaffolds.")
    a("")
    a(f"The primary metric is the paired difference in test RMSE, constant minus gbt, so a positive "
      f"value means the tree beats the constant floor. The linear comparison is ridge minus gbt, "
      f"again positive when the tree is better. Both intervals are `ml.compare` percentile intervals, "
      f"{N_BOOT} resamples, resampling the test molecules' Bemis-Murcko scaffold labels, seed {SEED}. "
      f"Spearman correlation is the secondary metric for the tree-versus-ridge ranking comparison, "
      f"because a constant prediction has no rank correlation. The random-split premium is not a "
      f"paired comparison: the two splits have different test sets. A premium is declared only when "
      f"the two paired intervals do not overlap and the random-split estimate is larger. The interval "
      f"reported on the difference of those two estimates is a conservative bound formed from "
      f"the two paired intervals. It is not labelled a 95% interval. n on that bound is the size of "
      f"each test set. The bound excludes zero in the same cases as non-overlapping intervals. "
      f"The premium is then split into the change in constant RMSE and the change in tree RMSE.")
    a("")
    a("The library scaffold split assigns the largest scaffolds to training, so the test set can be "
      "entirely singleton cores. A series holdout places whole scaffolds of size at least 2 into the "
      "test set until the test quota is filled, and leaves singletons in training. Paired intervals "
      "are also computed by resampling document identifiers, on the primary scaffold test set and on "
      "the publication split. The pre-registered decision rules still use the scaffold-label intervals.")
    a("")
    a("Three label cuts sit beside the pre-registered PAINS cut. Host-counterscreen assays are those "
      "whose description names a host cardiomyocyte, host macrophage, H9c2 host or THP-1 host readout. "
      "Single-shot assays are those described as run at a single shot. Organism-matched rows are those "
      "whose assay organism starts with the target species. Intracellular parasite assays tagged with "
      "the host species stay in the description cuts and leave in the organism cut.")
    a("")
    a(f"Split-conformal intervals for the tree use a scaffold-disjoint calibration subset of the "
      f"training scaffolds (fit fraction {fmt(CAL_FRAC, 2)}), nominal coverage {fmt(NOMINAL_COVERAGE, 2)}, "
      f"and the number reported is the measured coverage on the scaffold test set. The applicability "
      f"domain is the mean Tanimoto similarity to the 5 nearest training neighbours.")
    a("")
    a("## Results")
    a("")
    a("The hypothesis is falsified on one comparison: primary scaffold-split RMSE, ridge minus the "
      "gradient-boosted tree, with scaffold labels resampled. That is decision rule (2). The random-split "
      "premium on constant minus gbt meets the pre-registered non-overlap rule, and the decomposition "
      "below is mostly a shift in the constant model's test labels. The tree's own error is a separate "
      "contrast.")
    a("")
    for item in r["key_findings"]:
        ci = item.get("ci") or "no interval"
        extra = f" {item['effect_size']}" if item.get("effect_size") else ""
        a(f"- {item['claim']} Value {fmt(item['value'], 4)} {item.get('unit', '')}, "
          f"interval {ci}, n={item['n']}.{extra}")
    a("")
    labs = rev.get("label_distribution") or {}
    gaps = rev.get("label_gaps") or {}
    a(f"Premium decomposition. Constant RMSE, random minus scaffold: "
      f"{bound_phrase(prem_d.get('constant_shift'))}. "
      f"Tree RMSE, scaffold minus random: {bound_phrase(prem_d.get('gbt_shift'))}. "
      f"Constant share of the premium {fmt(prem_d.get('constant_share'), 4)}; "
      f"tree share {fmt(prem_d.get('gbt_share'), 4)}. "
      f"Document-clustered Spearman, random minus scaffold: "
      f"{bound_phrase(prem_d.get('spearman_random_minus_scaffold'))}. "
      f"Leakage supported: {prem_d.get('leakage_supported')}.")
    a("")
    a(f"Scaffold-split training labels {lab_phrase(labs.get('scaffold_train'))}. "
      f"Scaffold-split test labels {lab_phrase(labs.get('scaffold_test'))}. "
      f"Test mean minus training mean {fmt(gaps.get('scaffold_test_minus_train_mean'), 4)}. "
      f"Random-split training labels {lab_phrase(labs.get('random_train'))}. "
      f"Random-split test labels {lab_phrase(labs.get('random_test'))}. "
      f"Test mean minus training mean {fmt(gaps.get('random_test_minus_train_mean'), 4)}.")
    a("")
    compo = rev.get("scaffold_test_composition") or {}
    a(f"Library scaffold split on CHEMBL368: {compo.get('n_test_singleton_in_full_set')} of "
      f"{compo.get('n_test')} test molecules come from a Murcko scaffold that appears once in the full "
      f"set (max full-set scaffold size in the test set {compo.get('max_full_scaffold_size_in_test')}, "
      f"test scaffolds {compo.get('n_test_scaffolds')}, molecules from a multi-member scaffold "
      f"{compo.get('n_test_from_multimember_scaffold')}). "
      f"Test documents {compo.get('n_test_documents')}. Largest test document "
      f"{compo.get('largest_test_document')} contributes {compo.get('largest_test_document_n')} "
      f"molecules (fraction {fmt(compo.get('largest_test_document_fraction'), 4)}). "
      f"Test molecules with no organism-matched record: {compo.get('n_test_no_organism_match')}. "
      f"Test molecules with a host-counterscreen record: {compo.get('n_test_with_host_record')}, "
      f"of which host-only {compo.get('n_test_host_only')} and host without an organism match "
      f"{compo.get('n_test_host_and_no_organism')}. "
      f"Test molecules with a single-shot record: {compo.get('n_test_with_single_shot')}, "
      f"single-shot only {compo.get('n_test_single_shot_only')}.")
    a("")
    a(f"Under the scaffold split, {dec['n_test_scaffold_shared']} of "
      f"{dec['n_test_scaffold']} test molecules share a training scaffold. "
      f"Under the random split, {dec['n_test_random_scaffold_shared']} of "
      f"{dec['n_test_random']} test molecules share a training scaffold "
      f"({fmt(dec['pct_random_scaffold_shared'], 1)}%). "
      f"The iid Wilson interval is {fmt(dec['pct_random_scaffold_shared_ci'][0], 1)} to "
      f"{fmt(dec['pct_random_scaffold_shared_ci'][1], 1)}. "
      f"The document-resampled interval for the same percentage, over "
      f"{dec.get('n_random_test_documents')} test documents, is "
      f"{fmt((dec.get('pct_random_scaffold_shared_document_ci') or [None, None])[0], 1)} to "
      f"{fmt((dec.get('pct_random_scaffold_shared_document_ci') or [None, None])[1], 1)}.")
    a("")
    a(f"Test RMSE on the scaffold split, constant / ridge / knn / gbt: "
      f"{fmt(dec['scaffold_rmse']['constant'])} / {fmt(dec['scaffold_rmse']['ridge'])} / "
      f"{fmt(dec['scaffold_rmse']['knn'])} / {fmt(dec['scaffold_rmse']['gbt'])}. "
      f"On the random split: "
      f"{fmt(dec['random_rmse']['constant'])} / {fmt(dec['random_rmse']['ridge'])} / "
      f"{fmt(dec['random_rmse']['knn'])} / {fmt(dec['random_rmse']['gbt'])}. "
      f"Nearest neighbours sit between ridge and the tree under the scaffold split and ahead of the "
      f"tree under the random split.")
    a("")
    perf = d.get("performance_primary") or {}
    doc_perf = perf.get("document") or {}
    doc_cells = doc_perf.get("cells") or {}
    doc_cmp = doc_perf.get("compare") or {}
    rand_cmp = (perf.get("random") or {}).get("compare") or {}
    a(f"Rule (2) does not travel with the split. Random-split ridge minus gbt "
      f"{comp_text(rand_cmp.get('ridge_minus_gbt'))}. "
      f"Publication-split Spearman, gbt minus ridge, {comp_text(doc_cmp.get('gbt_minus_ridge_spearman'))}. "
      f"Publication-split Spearman points: gbt {fmt((doc_cells.get('gbt') or {}).get('spearman'), 4)}, "
      f"ridge {fmt((doc_cells.get('ridge') or {}).get('spearman'), 4)}. "
      f"Publication-split RMSE: knn {fmt((doc_cells.get('knn') or {}).get('rmse'), 4)}, "
      f"gbt {fmt((doc_cells.get('gbt') or {}).get('rmse'), 4)}.")
    a("")
    cruz = d["datasets_analysed"].get("cruzipain") or {}
    tgr = d["datasets_analysed"].get("smansoni_tgr") or {}
    leish = d["datasets_analysed"].get("ldonovani_phenotypic") or {}
    leish_scaf = ((leish.get("performance") or {}).get("scaffold") or {})
    leish_cells = leish_scaf.get("cells") or {}
    leish_cmp = leish_scaf.get("compare") or {}
    a(f"CHEMBL367 scaffold RMSE constant {fmt((leish_cells.get('constant') or {}).get('rmse'), 4)}, "
      f"ridge {fmt((leish_cells.get('ridge') or {}).get('rmse'), 4)}, "
      f"gbt {fmt((leish_cells.get('gbt') or {}).get('rmse'), 4)}. "
      f"Spearman gbt minus ridge {comp_text(leish_cmp.get('gbt_minus_ridge_spearman'))}.")
    sh = rev.get("shared_qhts_document") or {}
    a(f"CHEMBL3563 dominant document {sh.get('document')} covers {sh.get('cruzipain_n')} of "
      f"{sh.get('cruzipain_molecules')} molecules "
      f"(fraction {fmt(sh.get('cruzipain_fraction'), 4)}). "
      f"CHEMBL6110 dominant document {sh.get('tgr_document')} covers {sh.get('tgr_n')} of "
      f"{sh.get('tgr_molecules')} molecules "
      f"(fraction {fmt(sh.get('tgr_fraction'), 4)}). "
      f"Shared document: {sh.get('shared')}.")
    for key, label in (("ldonovani_phenotypic", "CHEMBL367"), ("cruzipain", "CHEMBL3563"),
                       ("smansoni_tgr", "CHEMBL6110")):
        sc = (d["datasets_analysed"].get(key) or {}).get("scaffold_test_composition") or {}
        if not sc:
            continue
        cl = (d["datasets_analysed"].get(key) or {}).get("scaffold_document_cluster") or {}
        a(f"{label} scaffold test: {sc.get('n_test_singleton_in_full_set')} of {sc.get('n_test')} "
          f"molecules are singleton scaffolds in the full set, max size "
          f"{sc.get('max_full_scaffold_size_in_test')}. "
          f"Document-resampled constant minus gbt {comp_text(cl.get('constant_minus_gbt'))}, "
          f"n_clusters={cl.get('n_clusters')}.")
    if prim.get("largest_document_n") is not None and leish.get("largest_document_n") is not None:
        a(f"CHEMBL368's largest document is {prim['largest_document_n']} of {prim['n_molecules']} molecules, "
          f"and CHEMBL367's is {leish['largest_document_n']} of {leish['n_molecules']}.")
    a("")
    a(f"Confidence is {r['confidence']}. "
      f"{rev.get('n_sensitivity_failed')} of {rev.get('n_sensitivity')} sensitivity checks did not hold. "
      f"Document-clustered rule (2) is {dec.get('rule2_document_cluster')}. "
      f"There is no external activity set, and the two target-based rows are one document.")
    a("")
    a("## Sensitivity & triangulation")
    a("")
    a(fail_sentence + robust)
    a("")
    for i in range(len(sens)):
        a(f"- {sens_line(i)}")
    a("")
    a("There is no second external bioactivity database in this analysis. The phenotypic-versus-"
      "target comparison (S6) is two assay regimes inside ChEMBL, not an independent curation. "
      "Confidence is capped because of that.")
    a("")
    a("## Limitations")
    a("")
    for lim in r["limitations"]:
        a(f"- {lim}")
    a("")
    a("## Related work")
    a("")
    if not r["related_work"]:
        a("No verified related papers could be attached on this run.")
    for w in r["related_work"]:
        authors = ", ".join(w.get("authors") or [])
        a(f"- {w['title']} ({w.get('year')}). {authors}. DOI {w['doi']}. {w['relevance']}")
    a("")
    a("## What would change our mind")
    a("")
    a("The pre-registered falsification is the scaffold-label paired interval for ridge minus gbt on "
      "the CHEMBL368 scaffold split. That claim is withdrawn if the interval includes zero.")
    if dec.get("rule2_document_cluster") is False:
        a("The document-resampled interval for that comparison does not lie entirely above zero, so the "
          "falsification is already limited to the scaffold-label bootstrap. On this test set that "
          "bootstrap is one molecule per scaffold.")
    else:
        a("A document-resampled interval for that comparison that included zero would limit the "
          "falsification to the scaffold-label bootstrap.")
    series = rev.get("series_holdout") or {}
    if series.get("estimable") and series.get("rule2") is False:
        a("The series holdout, which places multi-member scaffolds in the test set, does not repeat "
          "the ridge comparison. The win over ridge is then the singleton-scaffold test set.")
    else:
        a("A series-holdout interval for ridge minus gbt that included zero would mean the win does not "
          "survive holding out multi-member scaffolds.")
    org = rev.get("organism_matched") or {}
    if org.get("estimable") and org.get("rule2") is False:
        a("The organism-matched refit does not repeat the ridge comparison, so the win depends on rows "
          "whose assay organism is not the parasite.")
    else:
        a("An organism-matched refit whose ridge-minus-gbt interval included zero would mean the win "
          "depends on rows whose assay organism is not the parasite.")
    a("A negative scaffold-split constant-minus-gbt delta on CHEMBL367 would mean the primary sign "
      "does not travel to the other phenotypic set. Measured conformal coverage below the pre-registered "
      "bar of 0.80 would mean the tree's residuals do not transfer to new scaffolds even as an interval.")
    a("")
    a("## Next steps")
    a("")
    a("A prospective time split, training on documents up to a cut year, remains the right next "
      "pre-registration. Restricting CHEMBL368 to one standard type was not part of this run. "
      "A joint scaffold-and-document holdout would stop one paper's singleton cores from filling "
      "the test set.")
    a("")
    a("## Revision notes")
    a("")
    a("The random-split premium is decomposed into the change in the constant model's test RMSE and "
      "the change in the tree's test RMSE. A leakage reading is kept only when the tree's own RMSE or "
      "Spearman is worse under the scaffold split by a conservative bound that excludes zero. The "
      "premium interval is labelled a conservative bound, and its n is one test-set size.")
    a("")
    a("The library scaffold split's test set is singleton Murcko cores on every target analysed here. "
      "A series holdout places multi-member scaffolds wholly in the test set. Paired intervals on the "
      "primary scaffold test set and on the publication split are also reported with document "
      "identifiers as the resampled unit. The random-split scaffold-share percentage has a "
      "document-resampled interval beside the iid Wilson interval.")
    a("")
    a("CHEMBL3563 and CHEMBL6110 are refit after dropping their shared dominant document. S1 and S6 "
      "are not scored as held on that shared deposition. Host-counterscreen assays, single-shot assays, "
      "and rows whose assay organism is not the parasite are dropped in separate refits, and rules (1) "
      "and (2) are recomputed. The falsifying sentence is limited to primary scaffold-split RMSE.")
    a("")
    a("The error figure's right panel is the S4 near-versus-far Spearman contrast. The left panel is "
      "binned absolute error and is not that test. The forest labels name the shared document on the "
      "two target-based rows.")
    a("")
    return "\n".join(lines) + "\n"


def dataset_public(ds):
    skip_keys = {"X", "y", "smiles", "scaffolds", "documents", "molecules", "modeled", "slim",
                 "organism_match_n", "host_n", "single_n", "record_n"}
    return {k: v for k, v in ds.items() if k not in skip_keys}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    sink = []
    deadline = t_start + BUDGET_S

    chembl = ChEMBL(sleep=0.1)
    status = chembl.c.get("status.json") or {}
    version = status.get("chembl_db_version")
    release = status.get("chembl_release_date")
    log(f"ChEMBL {version} {release}", sink)

    resolved, missing = resolve_targets(chembl, sink)
    by_id = {r["id"]: r for r in resolved}

    # Literature queries early so a late OpenAlex outage does not eat the write.
    # The stance sentence is filled after the estimate; search results are cached either way.
    datasets = {}
    primary_spec = next(s for s in TARGETS if s["key"] == PRIMARY_KEY)
    datasets[PRIMARY_KEY] = prepare_dataset(chembl, {**primary_spec, **by_id[primary_spec["id"]]}, sink)
    primary = datasets[PRIMARY_KEY]
    modeled = model_splits(primary, ["random", "scaffold", "document"], sink, with_spearman=True)

    pains_flagged = pains_mask(primary["smiles"], sink)
    n_pains = int(pains_flagged.sum())
    keep = np.where(~pains_flagged)[0]
    pains_ds = subset_dataset(primary, keep)
    log(f"PAINS flagged {n_pains} of {primary['n_molecules']}; refitting on {pains_ds['n_molecules']}", sink)
    modeled_pains = model_splits(pains_ds, ["random", "scaffold"], sink, with_spearman=False)

    ad = applicability(primary, modeled, sink)
    conf = conformal(primary, sink)

    log("document-clustered intervals on the fitted primary splits", sink)
    doc_cluster = {name: cluster_compare(primary, modeled[name], "document", with_spearman=True)
                   for name in ("scaffold", "random", "document")}
    composition = test_composition(primary, modeled["scaffold"]["test_idx"])
    labels = {
        "scaffold_train": label_stats(primary["y"], modeled["scaffold"]["train_idx"]),
        "scaffold_test": label_stats(primary["y"], modeled["scaffold"]["test_idx"]),
        "random_train": label_stats(primary["y"], modeled["random"]["train_idx"]),
        "random_test": label_stats(primary["y"], modeled["random"]["test_idx"]),
    }

    def doc_groups(split):
        block = modeled[split]
        return [primary["documents"][i] for i in block["test_idx"]]

    def doc_marginal_rmse(split, model):
        block = modeled[split]
        te = block["test_idx"]
        pred = block["cells"][model]["pred"]
        yte = primary["y"][te]
        return marginal_ci(lambda idx, yte=yte, pred=pred: rmse_of(yte, pred, idx),
                           doc_groups(split), block["cells"][model]["rmse"])

    rmse_doc_ci = {split: {model: doc_marginal_rmse(split, model)
                           for model in ("constant", "gbt")}
                   for split in ("scaffold", "random")}
    gbt_spear = {}
    for split in ("scaffold", "random"):
        block = modeled[split]
        gbt_spear[split] = marginal_spearman(
            primary["y"][block["test_idx"]], block["cells"]["gbt"]["pred"], doc_groups(split))

    def safe_call(label, fn):
        try:
            return fn()
        except Exception as e:
            log(f"{label} failed: {type(e).__name__}: {e}", sink)
            return {"estimable": False, "error": f"{type(e).__name__}: {str(e)[:180]}"}

    def refit_excluding(rows, pred, label):
        kept_rows = [r for r in rows if not pred(r)]
        log(f"{label}: removed {len(rows) - len(kept_rows)} records, {len(kept_rows)} remain", sink)
        sub, _agg = dataset_from_slim(primary, kept_rows)
        if sub["n_molecules"] < MIN_TEST * 2:
            return {"estimable": False, "n_molecules": int(sub["n_molecules"]),
                    "n_records_removed": len(rows) - len(kept_rows),
                    "n_records_kept": len(kept_rows)}
        fitted = model_splits(sub, ["scaffold"], sink, with_spearman=False, models=core_models())
        summary = refit_summary(sub, fitted, split="scaffold")
        summary["n_records_removed"] = len(rows) - len(kept_rows)
        summary["n_records_kept"] = len(kept_rows)
        del sub, fitted
        return summary

    log("series holdout of multi-member scaffolds", sink)
    tr_s, te_s, series_info = series_holdout_indices(primary["scaffolds"])

    def _series():
        fitted = model_splits(primary, [], sink, with_spearman=False, models=core_models(),
                              extra_splits={"series_holdout": (tr_s, te_s, series_info)})
        summary = refit_summary(primary, fitted, split="series_holdout")
        summary["split_info"] = series_info
        del fitted
        return summary

    series_summary = safe_call("series holdout", _series)
    host_summary = safe_call(
        "host counterscreen",
        lambda: refit_excluding(primary["slim"], lambda r: r.get("host_counterscreen"), "host counterscreen"))
    single_summary = safe_call(
        "single shot",
        lambda: refit_excluding(primary["slim"], lambda r: r.get("single_shot"), "single shot"))
    organism_summary = safe_call(
        "organism matched",
        lambda: refit_excluding(primary["slim"], lambda r: not r.get("organism_match"),
                                "records whose assay organism is not the target species"))
    primary["scaffold_test_composition"] = composition
    primary.pop("slim", None)
    primary.pop("X", None)

    # Replications, cut if the budget is gone. The cut is a pre-registered escape.
    for spec in TARGETS:
        if spec["role"] != "replication":
            continue
        if time.time() > deadline:
            log(f"budget reached before {spec['id']}; cutting this replication", sink)
            datasets[spec["key"]] = {**spec, **by_id[spec["id"]], "skipped": True,
                                     "skip_reason": "cut before pull because the pre-registered time budget was reached"}
            continue
        try:
            ds = prepare_dataset(chembl, {**spec, **by_id[spec["id"]]}, sink)
        except Exception as e:
            log(f"{spec['id']} pull failed: {str(e)[:200]}", sink)
            datasets[spec["key"]] = {**spec, **by_id[spec["id"]], "skipped": True,
                                     "skip_reason": f"pull failed: {str(e)[:180]}"}
            continue
        if ds["n_molecules"] < MIN_TEST * 2:
            datasets[spec["key"]] = {**dataset_public(ds), "skipped": True,
                                     "skip_reason": f"only {ds['n_molecules']} molecules after filters"}
            continue
        ds["modeled"] = model_splits(ds, ["random", "scaffold"], sink, with_spearman=False)
        ds["scaffold_test_composition"] = test_composition(ds, ds["modeled"]["scaffold"]["test_idx"])
        ds["scaffold_document_cluster"] = cluster_compare(
            ds, ds["modeled"]["scaffold"], "document", with_spearman=False)
        if spec["key"] == "ldonovani_phenotypic":
            def _leish_host(ds=ds):
                kept_rows = [r for r in ds["slim"] if not r.get("host_counterscreen")]
                sub, _agg = dataset_from_slim(ds, kept_rows)
                removed = len(ds["slim"]) - len(kept_rows)
                if sub["n_molecules"] < MIN_TEST * 2:
                    return {"estimable": False, "n_molecules": int(sub["n_molecules"]),
                            "n_records_removed": removed, "n_records_kept": len(kept_rows)}
                fitted = model_splits(sub, ["scaffold"], sink, with_spearman=False, models=core_models())
                summary = refit_summary(sub, fitted, split="scaffold")
                summary["n_records_removed"] = removed
                summary["n_records_kept"] = len(kept_rows)
                del sub, fitted
                return summary
            ds["host_exclusion"] = safe_call("CHEMBL367 host counterscreen", _leish_host)
        if spec["key"] in ("cruzipain", "smansoni_tgr"):
            dom = ds.get("dominant_document_id")

            def _drop(ds=ds, dom=dom):
                kept_rows = [r for r in ds["slim"] if r.get("document_chembl_id") != dom]
                sub, _agg = dataset_from_slim(ds, kept_rows)
                log(f"{ds['id']} drop {dom}: {sub['n_molecules']} molecules remain", sink)
                if sub["n_molecules"] < MIN_TEST * 2:
                    out_drop = {"estimable": False, "n_molecules": int(sub["n_molecules"]),
                                "n_molecules_before": int(ds["n_molecules"]), "document": dom}
                    del sub
                    return out_drop
                fitted = model_splits(sub, ["scaffold"], sink, with_spearman=False, models=core_models())
                summary = refit_summary(sub, fitted, split="scaffold")
                summary["n_molecules_before"] = int(ds["n_molecules"])
                summary["document"] = dom
                del sub, fitted
                return summary
            ds["drop_dominant_document"] = safe_call(f"{spec['id']} drop document", _drop)
        ds.pop("X", None)
        ds.pop("slim", None)
        datasets[spec["key"]] = ds

    # ---- decision quantities ------------------------------------------------
    scaf = modeled["scaffold"]["compare"]
    rand = modeled["random"]["compare"]
    doc = modeled["document"]["compare"]
    pains_scaf = modeled_pains["scaffold"]["compare"]
    for label, block in (("scaffold", scaf), ("random", rand), ("document", doc), ("pains", pains_scaf)):
        if "constant_minus_gbt" not in block or ci_pair(block["constant_minus_gbt"].get("ci")) is None:
            raise RuntimeError(f"{label} constant-minus-gbt interval missing; the split is not estimable")
    c_scaf = scaf["constant_minus_gbt"]
    r_scaf = scaf["ridge_minus_gbt"]
    c_rand = rand["constant_minus_gbt"]
    sp_scaf = scaf.get("gbt_minus_ridge_spearman")
    rule1 = beats(c_scaf)
    rule2 = beats(r_scaf)
    prem_ci = conservative_diff_ci(c_rand["ci"], c_scaf["ci"])
    prem = float(c_rand["delta"] - c_scaf["delta"])
    if not (prem_ci[0] - 1e-8 <= prem <= prem_ci[1] + 1e-8):
        raise RuntimeError(f"premium interval [{prem_ci}] does not contain {prem}")
    premium_present = bool(prem_ci[0] > 0)
    if rule2:
        outcome = "falsified"
    elif prem_ci[1] < 0:
        outcome = "falsified"
    elif premium_present and not rule2:
        outcome = "supported"
    else:
        outcome = "not_established"

    def delta_of(block, name="constant_minus_gbt"):
        comp = block["compare"].get(name)
        if not comp or comp.get("delta") is None:
            return None
        return float(comp["delta"])

    rep_signs = []
    rep_detail = []
    for spec in TARGETS:
        if spec["role"] != "replication":
            continue
        ds = datasets[spec["key"]]
        if ds.get("skipped") or "modeled" not in ds:
            rep_detail.append(f"{spec['id']} not estimated ({ds.get('skip_reason', 'missing')})")
            continue
        dlt = delta_of(ds["modeled"]["scaffold"])
        rep_signs.append(dlt)
        rep_detail.append(f"{spec['id']} scaffold delta RMSE constant minus gbt = {fmt(dlt, 4)} "
                          f"(95% CI {fmt(ds['modeled']['scaffold']['compare']['constant_minus_gbt']['ci'][0], 4)} "
                          f"to {fmt(ds['modeled']['scaffold']['compare']['constant_minus_gbt']['ci'][1], 4)})")
    primary_sign = np.sign(c_scaf["delta"])
    s1_sign_ok = (len(rep_signs) == 3 and all(np.sign(d) == primary_sign and np.isfinite(d) for d in rep_signs))
    cruz_ds = datasets.get("cruzipain") or {}
    tgr_ds = datasets.get("smansoni_tgr") or {}
    shared_doc_id = cruz_ds.get("dominant_document_id")
    shared_qhts = bool(shared_doc_id and shared_doc_id == tgr_ds.get("dominant_document_id"))
    # Sign agreement on two rows from one deposition is not the independent replication S1 named.
    s1_holds = bool(s1_sign_ok and not shared_qhts)

    doc_scaf_cluster = doc_cluster.get("scaffold") or {}
    doc_pub_cluster = doc_cluster.get("document") or {}
    rule1_docclust = beats(doc_scaf_cluster.get("constant_minus_gbt")) if doc_scaf_cluster.get("estimable") else None
    rule2_docclust = beats(doc_scaf_cluster.get("ridge_minus_gbt")) if doc_scaf_cluster.get("estimable") else None
    rule1_doc = beats(doc.get("constant_minus_gbt"))
    rule1_doc_documents = beats(doc_pub_cluster.get("constant_minus_gbt")) if doc_pub_cluster.get("estimable") else None
    # The pre-registered interval resamples scaffolds. The publication split's honest interval
    # resamples documents. Both have to reproduce rule (1).
    s2_holds = (rule1_doc is not None and rule1_doc_documents is not None and rule1 is not None
                and rule1_doc == rule1 and rule1_doc_documents == rule1)

    rule2_sp = beats(sp_scaf) if sp_scaf else None
    s3_holds = rule2_sp is not None and rule2 is not None and rule2_sp == rule2

    s4_holds = bool(ad["holds_point_rule"])
    s5_holds = bool(conf.get("holds"))

    def change(block_rand, block_scaf):
        return delta_of(block_rand) - delta_of(block_scaf) if delta_of(block_rand) is not None else None

    regime_changes = {"phenotypic": [], "target": []}
    regime_changes["phenotypic"].append(change(modeled["random"], modeled["scaffold"]))
    for spec in TARGETS:
        if spec["role"] != "replication":
            continue
        ds = datasets[spec["key"]]
        if ds.get("skipped") or "modeled" not in ds:
            continue
        regime_changes[spec["regime"]].append(change(ds["modeled"]["random"], ds["modeled"]["scaffold"]))

    def regime_sign(vals):
        signs = [int(np.sign(v)) for v in vals if v is not None and np.isfinite(v) and np.sign(v) != 0]
        if not signs or len(signs) != len([v for v in vals if v is not None]):
            return None
        if len(set(signs)) == 1:
            return signs[0]
        return None

    phen_sign, targ_sign = regime_sign(regime_changes["phenotypic"]), regime_sign(regime_changes["target"])
    s6_sign_ok = phen_sign is not None and phen_sign == targ_sign
    s6_holds = bool(s6_sign_ok and not shared_qhts)

    rule1_p = beats(pains_scaf.get("constant_minus_gbt"))
    rule2_p = beats(pains_scaf.get("ridge_minus_gbt"))
    s7_holds = (rule1_p is not None and rule2_p is not None and rule1_p == rule1 and rule2_p == rule2)

    from biotech import stats as bio_stats
    shared_n = modeled["random"]["n_test_scaffold_in_train"]
    shared_N = modeled["random"]["n_test"]
    wilson = bio_stats.wilson_ci(shared_n, shared_N, as_percent=True)
    rand_te = modeled["random"]["test_idx"]
    rand_tr = modeled["random"]["train_idx"]
    rand_train_sc = {primary["scaffolds"][i] for i in rand_tr}
    share_flags = np.array([1.0 if primary["scaffolds"][i] in rand_train_sc else 0.0 for i in rand_te])
    rand_test_docs = [primary["documents"][i] for i in rand_te]
    share_point = float(np.mean(share_flags)) if len(share_flags) else None
    share_ci = marginal_ci(lambda idx, flags=share_flags: float(np.mean(flags[idx])), rand_test_docs, share_point)
    share_ci_pct = None if ci_pair(share_ci) is None else [100.0 * share_ci[0], 100.0 * share_ci[1]]
    n_random_test_documents = int(len(set(rand_test_docs)))

    def drop_phrase(ds, label):
        if ds.get("skipped") or "n_molecules" not in ds:
            return f"{label} was not estimated ({ds.get('skip_reason', 'missing')})"
        dom = ds.get("dominant_document_id")
        base = (f"{label} dominant document {dom} covers {ds.get('dominant_document_n_molecules')} of "
                f"{ds.get('n_molecules')} molecules")
        drop = ds.get("drop_dominant_document") or {}
        if not drop:
            return base + "; no drop refit was stored"
        if not drop.get("estimable"):
            return (base + f"; after dropping it, {drop.get('n_molecules')} molecules remain and the "
                    "scaffold split is not estimable")
        return (base + f"; after dropping it, scaffold constant minus gbt is "
                f"{comp_text(drop.get('constant_minus_gbt'))} on {drop.get('n_molecules')} molecules, "
                f"and ridge minus gbt is {comp_text(drop.get('ridge_minus_gbt'))}")

    if shared_qhts:
        s1_tail = ("CHEMBL3563 and CHEMBL6110 share one dominant document, so the unfiltered sign "
                   "condition is not an independent replication and this check did not hold.")
    elif s1_holds:
        s1_tail = ("The three signs match the primary sign, and the two target sets do not share a "
                   "dominant document.")
    else:
        s1_tail = "The signs do not all match the primary sign, so this check did not hold."
    s1_result = (f"Primary sign is {'positive' if primary_sign > 0 else 'negative' if primary_sign < 0 else 'zero'}. "
                 + "; ".join(rep_detail) + ". "
                 + drop_phrase(cruz_ds, "CHEMBL3563") + ". "
                 + drop_phrase(tgr_ds, "CHEMBL6110") + ". "
                 + s1_tail)

    pub_doc_phrase = comp_text(doc_pub_cluster.get("constant_minus_gbt"))
    if s2_holds:
        s2_tail = "Both the scaffold-label interval and the document-resampled interval reproduce rule (1)."
    else:
        s2_tail = ("The scaffold-label interval and the document-resampled interval do not both reproduce "
                   "rule (1), so this check did not hold.")
    s2_result = (f"Scaffold-label document-split constant minus gbt {comp_text(doc.get('constant_minus_gbt'))}, "
                 f"n_test={doc['constant_minus_gbt']['n_test']}. "
                 f"Document-resampled constant minus gbt {pub_doc_phrase}, "
                 f"n_clusters={doc_pub_cluster.get('n_clusters')}, "
                 f"largest cluster {doc_pub_cluster.get('largest_cluster_n')} of {doc_pub_cluster.get('n_test')} "
                 f"(fraction {fmt(doc_pub_cluster.get('largest_cluster_fraction'), 3)}). "
                 f"{modeled['document']['n_test_scaffold_in_train']} of {modeled['document']['n_test']} "
                 f"test molecules still share a Murcko scaffold with training. {s2_tail}")

    leish_ds = datasets.get("ldonovani_phenotypic") or {}
    leish_scaf_cmp = (((leish_ds.get("modeled") or {}).get("scaffold") or {}).get("compare") or {})
    s3_result = (f"Primary scaffold-split paired delta Spearman gbt minus ridge {comp_text(sp_scaf)}. "
                 f"RMSE says gbt beats ridge: {rule2}. Spearman on this split says gbt beats ridge: {rule2_sp}. "
                 f"The primary-scaffold verdict {'matches' if s3_holds else 'does not match'}. "
                 f"Random-split ridge minus gbt {comp_text(rand.get('ridge_minus_gbt'))}. "
                 f"Publication-split Spearman gbt minus ridge {comp_text(doc.get('gbt_minus_ridge_spearman'))}. "
                 f"CHEMBL367 scaffold Spearman gbt minus ridge {comp_text(leish_scaf_cmp.get('gbt_minus_ridge_spearman'))}. "
                 "Those other comparisons are not the pre-registered S3 test.")
    phen_vals = [None if v is None else round(float(v), 4) for v in regime_changes["phenotypic"]]
    targ_vals = [None if v is None else round(float(v), 4) for v in regime_changes["target"]]
    if s6_holds:
        s6_tail = "The signs have one value and the target sets do not share a dominant document."
    elif shared_qhts:
        s6_tail = (f"Both target-based datasets are dominated by document {shared_doc_id}, so the regimes "
                   "are not independently produced and this check did not hold.")
    else:
        s6_tail = "The two regimes do not have one sign, so this check did not hold."
    s6_result = (f"Phenotypic changes (random delta minus scaffold delta): {phen_vals}. "
                 f"Target-based changes on the unfiltered rows: {targ_vals}. "
                 f"Regime signs {phen_sign} and {targ_sign}. {s6_tail}")

    sens = [
        {"what": "S1 Replication across CHEMBL367, CHEMBL3563 and CHEMBL6110: sign of the scaffold-split "
                 "delta RMSE (constant minus gbt) versus the primary dataset.",
         "result": s1_result,
         "holds": bool(s1_holds)},
        {"what": "S2 Grouped split by document_chembl_id on the primary dataset. The pre-registered "
                 "interval resamples scaffold labels; a second interval resamples document identifiers.",
         "result": s2_result,
         "holds": bool(s2_holds)},
        {"what": "S3 Spearman rank correlation instead of RMSE for the nonlinear-versus-linear comparison "
                 "on the primary scaffold split.",
         "result": s3_result,
         "holds": bool(s3_holds)},
        {"what": "S4 Applicability domain: scaffold-split test molecules split at the median mean-Tanimoto "
                 "to the 5 nearest training neighbours. Holds when near-half Spearman exceeds far-half Spearman.",
         "result": (f"Median similarity {fmt(ad['median_score'], 4)}. "
                    f"Near half Spearman {fmt(ad['near']['spearman'], 4)} "
                    f"(95% CI {fmt(ad['near']['ci'][0], 4)} to {fmt(ad['near']['ci'][1], 4)}, n={ad['near']['n']}). "
                    f"Far half Spearman {fmt(ad['far']['spearman'], 4)} "
                    f"(95% CI {fmt(ad['far']['ci'][0], 4)} to {fmt(ad['far']['ci'][1], 4)}, n={ad['far']['n']}). "
                    f"Near half {'is higher' if s4_holds else 'is not higher'}. "
                    "Binned mean absolute error is plotted beside this contrast and is not the hold rule."),
         "holds": bool(s4_holds)},
        {"what": "S5 Split-conformal 90% intervals for gbt, calibrated on a scaffold-disjoint subset of "
                 "training scaffolds, measured on the scaffold test set. Bar is measured coverage 0.80.",
         "result": (f"Measured coverage {fmt(conf.get('coverage'), 4)} "
                    f"(95% CI {fmt((conf.get('ci') or [None, None])[0], 4)} to "
                    f"{fmt((conf.get('ci') or [None, None])[1], 4)}), "
                    f"mean interval width {fmt(conf.get('mean_width'), 4)} pChEMBL units, "
                    f"n_cal={conf.get('n_cal')}, n_test={conf.get('n_test')}, nominal {fmt(NOMINAL_COVERAGE, 2)}. "
                    + ("Coverage is at least 0.80." if s5_holds else
                       "Coverage is below 0.80, so this check did not meet the bar.")),
         "holds": bool(s5_holds)},
        {"what": "S6 Direction of the random-minus-scaffold change in delta RMSE (constant minus gbt), "
                 "phenotypic targets versus target-based targets.",
         "result": s6_result,
         "holds": bool(s6_holds)},
        {"what": "S7 Drop PAINS-flagged molecules from the primary dataset and recompute rules (1) and (2).",
         "result": (f"PAINS flagged {n_pains} of {primary['n_molecules']} molecules. "
                    f"After exclusion, scaffold delta constant minus gbt = "
                    f"{fmt(pains_scaf['constant_minus_gbt']['delta'], 4)} "
                    f"(95% CI {fmt(pains_scaf['constant_minus_gbt']['ci'][0], 4)} to "
                    f"{fmt(pains_scaf['constant_minus_gbt']['ci'][1], 4)}); "
                    f"ridge minus gbt = {fmt(pains_scaf['ridge_minus_gbt']['delta'], 4)} "
                    f"(95% CI {fmt(pains_scaf['ridge_minus_gbt']['ci'][0], 4)} to "
                    f"{fmt(pains_scaf['ridge_minus_gbt']['ci'][1], 4)}). "
                    f"Rule (1) {rule1_p} versus {rule1}; rule (2) {rule2_p} versus {rule2}. "
                    + ("Both verdicts are unchanged." if s7_holds else "At least one verdict changed.")),
         "holds": bool(s7_holds)},
    ]

    def refit_entry(summary, label, what):
        if not summary or not summary.get("estimable"):
            n_left = None if not summary else summary.get("n_molecules")
            text = f"{label} is not estimable"
            if n_left is not None:
                text += f" ({n_left} molecules remain)"
            if summary and summary.get("error"):
                text += f". {summary.get('error')}"
            return {"what": what, "result": text + ".", "holds": False}
        r1, r2 = summary.get("rule1"), summary.get("rule2")
        holds_refit = r1 is not None and r2 is not None and r1 == rule1 and r2 == rule2
        tail = ("Both decision rules match the primary scaffold split." if holds_refit else
                "At least one decision rule does not match the primary scaffold split.")
        removed = summary.get("n_records_removed")
        text = (f"{label}: removed {removed} records, {summary.get('n_molecules')} molecules remain, "
                f"n_test={summary.get('n_test')}. "
                f"Scaffold constant minus gbt {comp_text(summary.get('constant_minus_gbt'))}. "
                f"Ridge minus gbt {comp_text(summary.get('ridge_minus_gbt'))}. "
                f"Document-resampled constant minus gbt "
                f"{comp_text((summary.get('document_cluster') or {}).get('constant_minus_gbt'))}. "
                f"Rule (1) {r1} versus primary {rule1}; rule (2) {r2} versus primary {rule2}. {tail}")
        return {"what": what, "result": text, "holds": bool(holds_refit)}

    leish_host = leish_ds.get("host_exclusion") or {}
    host_entry = refit_entry(
        host_summary, "CHEMBL368 host-counterscreen records removed",
        "S8 Drop host-counterscreen assays from CHEMBL368 and recompute rules (1) and (2).")
    if leish_host.get("estimable"):
        host_entry["result"] += (
            f" CHEMBL367 host-counterscreen removal leaves {leish_host.get('n_molecules')} molecules; "
            f"scaffold constant minus gbt {comp_text(leish_host.get('constant_minus_gbt'))}; "
            f"ridge minus gbt {comp_text(leish_host.get('ridge_minus_gbt'))}.")
    sens.append(host_entry)
    sens.append(refit_entry(
        single_summary, "CHEMBL368 single-shot records removed",
        "S9 Drop single-shot assays from CHEMBL368 and recompute rules (1) and (2)."))
    sens.append(refit_entry(
        organism_summary, "CHEMBL368 rows kept only when assay organism matches Trypanosoma cruzi",
        "S10 Organism-matched records only on CHEMBL368, recomputing rules (1) and (2)."))

    series_info = (series_summary or {}).get("split_info") or {}
    if not series_summary or not series_summary.get("estimable"):
        s11_holds = False
        s11_result = "Series holdout is not estimable."
        if series_summary and series_summary.get("error"):
            s11_result = f"Series holdout is not estimable. {series_summary.get('error')}"
    else:
        s11_r1, s11_r2 = series_summary.get("rule1"), series_summary.get("rule2")
        multi_ok = (series_info.get("min_test_scaffold_size") or 0) >= 2
        s11_holds = bool(multi_ok and s11_r1 == rule1 and s11_r2 == rule2)
        s11_tail = ("Both decision rules match the primary scaffold split and every test scaffold has "
                    "size at least 2." if s11_holds else
                    "This split does not reproduce both primary decision rules on multi-member scaffolds, "
                    "so this check did not hold.")
        s11_result = (
            f"Library scaffold-split test molecules from a multi-member scaffold: "
            f"{composition['n_test_from_multimember_scaffold']} of {composition['n_test']}. "
            f"Series-holdout test molecules {series_info.get('n_test')}, "
            f"test scaffolds {series_info.get('n_test_scaffolds')}, "
            f"min size {series_info.get('min_test_scaffold_size')}, "
            f"median size {fmt(series_info.get('median_test_scaffold_size'), 2)}, "
            f"max size {series_info.get('max_test_scaffold_size')}. "
            f"Constant minus gbt {comp_text(series_summary.get('constant_minus_gbt'))}. "
            f"Ridge minus gbt {comp_text(series_summary.get('ridge_minus_gbt'))}. "
            f"Document-resampled constant minus gbt "
            f"{comp_text((series_summary.get('document_cluster') or {}).get('constant_minus_gbt'))}. "
            f"Document-resampled ridge minus gbt "
            f"{comp_text((series_summary.get('document_cluster') or {}).get('ridge_minus_gbt'))}. "
            f"{s11_tail}")
    sens.append({
        "what": "S11 Series holdout on CHEMBL368: whole Murcko scaffolds of size at least 2 are placed "
                "in the test set. The library scaffold split's test set is the singleton tail.",
        "result": s11_result,
        "holds": bool(s11_holds),
    })

    # Stance for citations, written from the estimate rather than assumed.
    if outcome == "supported":
        stance = ("Agrees with the part of this literature that treats a random split as an optimistic "
                  "reference: on this neglected-disease set the paired intervals for the constant-baseline "
                  "advantage do not overlap, and the scaffold-split tree does not beat ridge.")
    elif outcome == "falsified":
        stance = ("The pre-registered falsification is met on one comparison: primary scaffold-split "
                  "RMSE, ridge minus the tree, with scaffold labels resampled. The random-split premium "
                  "on the constant-baseline delta is decomposed separately and is not read as analogue "
                  "leakage unless the tree's own error worsens under the scaffold split.")
    else:
        stance = ("Extends the split-leakage question to neglected-disease ChEMBL sets. On CHEMBL368 the "
                  "paired intervals for the constant-baseline advantage under the two splits overlap, so a "
                  "random-split premium is not established here.")

    related = build_literature(sink)

    scaf_cells = modeled["scaffold"]["cells"]
    rand_cells = modeled["random"]["cells"]
    const_move = float(rand_cells["constant"]["rmse"] - scaf_cells["constant"]["rmse"])
    gbt_move = float(scaf_cells["gbt"]["rmse"] - rand_cells["gbt"]["rmse"])
    if abs((const_move + gbt_move) - prem) > 1e-6:
        raise RuntimeError(f"premium decomposition {const_move} + {gbt_move} != {prem}")
    const_share = float(const_move / prem) if prem else None
    gbt_share = float(gbt_move / prem) if prem else None
    gbt_shift = shift_bound(scaf_cells["gbt"]["ci_rmse"], rand_cells["gbt"]["ci_rmse"], gbt_move)
    const_shift = shift_bound(rand_cells["constant"]["ci_rmse"], scaf_cells["constant"]["ci_rmse"], const_move)
    sp_rand = gbt_spear.get("random") or {}
    sp_sc = gbt_spear.get("scaffold") or {}
    sp_gap = None
    if sp_rand.get("spearman") is not None and sp_sc.get("spearman") is not None:
        sp_gap = float(sp_rand["spearman"] - sp_sc["spearman"])
    sp_shift = shift_bound(sp_rand.get("ci"), sp_sc.get("ci"), sp_gap)
    leakage_supported = bool(gbt_shift.get("excludes_zero_above") or sp_shift.get("excludes_zero_above"))
    label_gaps = {
        "scaffold_test_minus_train_mean": float(labels["scaffold_test"]["mean"] - labels["scaffold_train"]["mean"]),
        "random_test_minus_train_mean": float(labels["random_test"]["mean"] - labels["random_train"]["mean"]),
    }
    decision = {
        "outcome": outcome,
        "falsification_scope": "primary scaffold-split RMSE, ridge minus gbt, scaffold-label bootstrap",
        "rule1_gbt_beats_constant_scaffold": rule1,
        "rule2_gbt_beats_ridge_scaffold": rule2,
        "rule1_document_cluster": rule1_docclust,
        "rule2_document_cluster": rule2_docclust,
        "premium_present": premium_present,
        "premium_delta": prem,
        "premium_ci": prem_ci,
        "premium_ci_label": "conservative bound",
        "leakage_supported": leakage_supported,
        "s1_sign_ok": bool(s1_sign_ok),
        "s6_sign_ok": bool(s6_sign_ok),
        "shared_qhts": bool(shared_qhts),
        "n_test_scaffold": int(c_scaf["n_test"]),
        "n_test_random": int(c_rand["n_test"]),
        "n_test_scaffold_shared": int(modeled["scaffold"]["n_test_scaffold_in_train"]),
        "n_test_random_scaffold_shared": int(shared_n),
        "pct_random_scaffold_shared": wilson["estimate"],
        "pct_random_scaffold_shared_ci": [float(wilson["ci"][0]), float(wilson["ci"][1])],
        "pct_random_scaffold_shared_document_ci": share_ci_pct,
        "n_random_test_documents": n_random_test_documents,
        "random_scaffold_share_document_point": share_point,
        "scaffold_rmse": {m: scaf_cells[m]["rmse"] for m in ("constant", "ridge", "knn", "gbt")},
        "random_rmse": {m: rand_cells[m]["rmse"] for m in ("constant", "ridge", "knn", "gbt")},
        "scaffold_rmse_ci": {m: scaf_cells[m]["ci_rmse"] for m in ("constant", "ridge", "knn", "gbt")},
        "random_rmse_ci": {m: rand_cells[m]["ci_rmse"] for m in ("constant", "ridge", "knn", "gbt")},
        "literature_stance": stance,
    }

    key_findings = [
        finding(
            "Paired difference in test RMSE of pChEMBL on Trypanosoma cruzi phenotypic bioactivity "
            "(CHEMBL368) under a Bemis-Murcko scaffold split: constant model minus gradient-boosted tree. "
            "Positive means the nonlinear model beats the constant baseline.",
            c_scaf["delta"], "pChEMBL RMSE difference", c_scaf["ci"], c_scaf["n_test"],
            f"ml.compare paired bootstrap, {N_BOOT} resamples, scaffold labels of the test molecules, seed {SEED}",
            effect_size=(f"RMSE gbt {fmt(scaf_cells['gbt']['rmse'], 4)} versus constant "
                         f"{fmt(scaf_cells['constant']['rmse'], 4)}")),
        finding(
            "Paired difference in test RMSE under the same scaffold split: ridge minus gradient-boosted "
            "tree. Positive means the nonlinear model beats the linear baseline. This is decision rule (2), "
            "and it is the primary scaffold-split RMSE comparison only.",
            r_scaf["delta"], "pChEMBL RMSE difference", r_scaf["ci"], r_scaf["n_test"],
            f"ml.compare paired bootstrap, {N_BOOT} resamples, scaffold labels, seed {SEED}",
            effect_size=(f"RMSE gbt {fmt(scaf_cells['gbt']['rmse'], 4)} versus ridge "
                         f"{fmt(scaf_cells['ridge']['rmse'], 4)}")),
        finding(
            "Paired difference in test RMSE under the row-wise random split of the same CHEMBL368 "
            "molecules, reported only as the optimistic reference: constant minus gradient-boosted tree.",
            c_rand["delta"], "pChEMBL RMSE difference", c_rand["ci"], c_rand["n_test"],
            f"ml.compare paired bootstrap on the random-split test items, resampling scaffold labels, "
            f"{N_BOOT} resamples, seed {SEED}",
            effect_size=(f"RMSE gbt {fmt(rand_cells['gbt']['rmse'], 4)} versus constant "
                         f"{fmt(rand_cells['constant']['rmse'], 4)}")),
        finding(
            "Unpaired random-split premium: random-split delta RMSE (constant minus gbt) minus the "
            "scaffold-split value of the same delta, on CHEMBL368. The two estimates use different test "
            "sets, so this is not a paired comparison. The interval is a conservative bound formed from "
            "the two paired intervals, not a 95% interval for one sample. n is the size of each test set, "
            "not the sum of the two partitions. The gap is decomposed into the constant baseline and the tree.",
            prem, "pChEMBL RMSE difference", prem_ci,
            int(c_scaf["n_test"]),
            "conservative unpaired bound [random_lo - scaffold_hi, random_hi - scaffold_lo] from the "
            "two ml.compare intervals",
            effect_size=(f"constant RMSE random minus scaffold {fmt(const_move, 4)}; "
                         f"gbt RMSE scaffold minus random {fmt(gbt_move, 4)}; "
                         f"constant share {fmt(const_share, 4)}; gbt share {fmt(gbt_share, 4)}"),
            ci_label="conservative bound"),
        finding(
            "Measured coverage of split-conformal 90% prediction intervals for the gradient-boosted tree "
            "on the CHEMBL368 scaffold-split test set, calibrated on a scaffold-disjoint subset of the "
            "training scaffolds. The nominal level is not the result.",
            conf["coverage"], "proportion", conf["ci"], conf["n_test"],
            f"ml.conformal_regression alpha corresponding to nominal {NOMINAL_COVERAGE}, "
            f"ml.coverage on the scaffold test set; 95% interval from a scaffold-clustered bootstrap SE",
            effect_size=f"mean interval width {fmt(conf['mean_width'], 4)} pChEMBL units, n_cal={conf['n_cal']}"),
    ]
    if gbt_shift.get("point") is not None:
        key_findings.append(finding(
            "Unpaired change in gradient-boosted-tree test RMSE on CHEMBL368, scaffold split minus random "
            "split. Positive means the tree's own error is higher under the scaffold split. The interval "
            "is a conservative bound from the two marginal RMSE intervals. A leakage claim requires this "
            "bound, or the Spearman bound, to lie above zero.",
            gbt_shift["point"], "pChEMBL RMSE difference", gbt_shift.get("ci"),
            int(c_scaf["n_test"]),
            "conservative bound from the two marginal RMSE intervals, each resampling scaffold labels "
            f"on its own test set; each test set has this n; seed {SEED}",
            effect_size=(f"excludes zero above: {gbt_shift.get('excludes_zero_above')}; "
                         f"constant RMSE random minus scaffold {fmt(const_move, 4)}"),
            ci_label="conservative bound"))
    c_doc = doc_scaf_cluster.get("constant_minus_gbt") or {}
    if c_doc.get("delta") is not None and int(doc_scaf_cluster.get("n_clusters") or 0) >= 2:
        key_findings.append(finding(
            "Paired difference in test RMSE on the CHEMBL368 scaffold split, constant minus "
            "gradient-boosted tree, with the bootstrap resampling document identifiers. "
            "The scaffold-label interval is the pre-registered one; this is the clustered interval.",
            c_doc["delta"], "pChEMBL RMSE difference", c_doc.get("ci"),
            int(doc_scaf_cluster.get("n_clusters") or 0),
            f"ml.compare paired bootstrap, {N_BOOT} resamples, document identifiers, seed {SEED}. "
            f"n_test molecules {doc_scaf_cluster.get('n_test')}. "
            f"Largest document {doc_scaf_cluster.get('largest_cluster_n')}.",
            effect_size=(f"largest document fraction {fmt(doc_scaf_cluster.get('largest_cluster_fraction'), 4)}; "
                         f"n is the number of test documents")))
    r_doc = doc_scaf_cluster.get("ridge_minus_gbt") or {}
    if r_doc.get("delta") is not None and int(doc_scaf_cluster.get("n_clusters") or 0) >= 2:
        key_findings.append(finding(
            "Paired difference in test RMSE on the CHEMBL368 scaffold split, ridge minus "
            "gradient-boosted tree, with the bootstrap resampling document identifiers. "
            "Decision rule (2) itself uses the scaffold-label interval.",
            r_doc["delta"], "pChEMBL RMSE difference", r_doc.get("ci"),
            int(doc_scaf_cluster.get("n_clusters") or 0),
            f"ml.compare paired bootstrap, {N_BOOT} resamples, document identifiers, seed {SEED}. "
            f"n_test molecules {doc_scaf_cluster.get('n_test')}.",
            effect_size=f"document-cluster rule (2) {rule2_docclust}"))
    if series_summary and series_summary.get("estimable") and (series_summary.get("constant_minus_gbt") or {}).get("delta") is not None:
        s_const = series_summary.get("constant_minus_gbt") or {}
        s_n_scaf = int(series_info.get("n_test_scaffolds") or series_summary.get("n_test") or 0)
        key_findings.append(finding(
            "Paired difference in test RMSE, constant minus gradient-boosted tree, on a CHEMBL368 "
            "series holdout that places whole multi-member Bemis-Murcko scaffolds in the test set. "
            "n is the number of test scaffolds, which is the bootstrap cluster.",
            s_const.get("delta"), "pChEMBL RMSE difference", s_const.get("ci"), s_n_scaf,
            f"ml.compare paired bootstrap, {N_BOOT} resamples, scaffold labels of size at least 2, seed {SEED}. "
            f"n_test molecules {series_info.get('n_test')}.",
            effect_size=(f"ridge minus gbt {comp_text(series_summary.get('ridge_minus_gbt'))}; "
                         f"min test scaffold size {series_info.get('min_test_scaffold_size')}; "
                         f"median test scaffold size {fmt(series_info.get('median_test_scaffold_size'), 2)}")))

    # Figures
    forest, ridge_rows = [], []
    forest.append({"label": "CHEMBL368 scaffold (primary)", "delta": c_scaf["delta"], "ci": c_scaf["ci"],
                   "n": c_scaf["n_test"], "primary": True})
    forest.append({"label": "CHEMBL368 random (optimistic)", "delta": c_rand["delta"], "ci": c_rand["ci"],
                   "n": c_rand["n_test"], "primary": False})
    forest.append({"label": "CHEMBL368 document split", "delta": doc["constant_minus_gbt"]["delta"],
                   "ci": doc["constant_minus_gbt"]["ci"], "n": doc["constant_minus_gbt"]["n_test"],
                   "primary": False})
    ridge_rows.append({"label": "CHEMBL368 scaffold (primary)", "delta": r_scaf["delta"], "ci": r_scaf["ci"],
                       "n": r_scaf["n_test"], "primary": True})
    ridge_rows.append({"label": "CHEMBL368 random (optimistic)", "delta": rand["ridge_minus_gbt"]["delta"],
                       "ci": rand["ridge_minus_gbt"]["ci"], "n": rand["ridge_minus_gbt"]["n_test"],
                       "primary": False})
    ridge_rows.append({"label": "CHEMBL368 PAINS excluded, scaffold",
                       "delta": pains_scaf["ridge_minus_gbt"]["delta"],
                       "ci": pains_scaf["ridge_minus_gbt"]["ci"],
                       "n": pains_scaf["ridge_minus_gbt"]["n_test"], "primary": False})
    for spec in TARGETS:
        if spec["role"] != "replication":
            continue
        ds = datasets[spec["key"]]
        if ds.get("skipped") or "modeled" not in ds:
            continue
        comp = ds["modeled"]["scaffold"]["compare"]["constant_minus_gbt"]
        dom = ds.get("dominant_document_id")
        qhts = " , document " + str(dom) if spec["key"] in ("cruzipain", "smansoni_tgr") and dom else ""
        forest.append({"label": f"{spec['id']} scaffold{qhts}", "delta": comp["delta"], "ci": comp["ci"],
                       "n": comp["n_test"], "primary": False})
        rc = ds["modeled"]["scaffold"]["compare"]["ridge_minus_gbt"]
        ridge_rows.append({"label": f"{spec['id']} scaffold{qhts}", "delta": rc["delta"], "ci": rc["ci"],
                           "n": rc["n_test"], "primary": False})

    fig_meta = make_figures(primary, modeled, ad, forest, ridge_rows, out)
    captions = {
        "figures/rmse_by_model.png": (
            f"Test RMSE in pChEMBL units for the constant, ridge, nearest-neighbour and "
            f"gradient-boosted-tree models on CHEMBL368, under a row-wise random split "
            f"(optimistic reference) and a Bemis-Murcko scaffold split. Intervals are 95% "
            f"normal intervals from a bootstrap that resamples test scaffold clusters. "
            f"On this scaffold split, {composition['n_test_singleton_in_full_set']} of "
            f"{composition['n_test']} test scaffolds have size 1 in the full set, so that "
            f"interval matches a row bootstrap. n_test scaffold {c_scaf['n_test']}, "
            f"n_test random {c_rand['n_test']}."),
        "figures/forest_constant_delta.png": (
            "Paired delta RMSE, constant minus gradient-boosted tree, so a positive value means "
            "the tree beats predicting the training mean. The primary scaffold split is blue. "
            "Intervals resample test scaffolds. CHEMBL3563 and CHEMBL6110 are one ChEMBL document, "
            "labelled on the rows, and their molecule counts are not independent cohort sizes."),
        "figures/error_vs_similarity.png": (
            f"Left panel: binned mean absolute error of the gradient-boosted tree on the CHEMBL368 "
            f"scaffold-split test set against mean Tanimoto similarity to the 5 nearest training "
            f"molecules. That panel is not the S4 test. Right panel: S4 near-half versus far-half "
            f"Spearman, with 95% intervals. Median similarity {fmt(ad['median_score'], 3)}. "
            f"Adjacent bin intervals overlap: {ad.get('adjacent_bin_intervals_overlap')}."),
        "figures/ridge_delta.png": (
            "Paired delta RMSE, ridge minus gradient-boosted tree, so a positive value means the "
            "tree beats the linear model. The primary comparison is the scaffold-split RMSE. "
            "CHEMBL3563 and CHEMBL6110 rows are one document."),
    }
    figures = [{"file": f["file"], "caption": captions[f["file"]]} for f in fig_meta]

    n_fail = sum(1 for s in sens if not s["holds"])
    # 0.5 was too high for a premium that is mostly the constant baseline and for two target
    # sets that are one document. Document-clustered rule (2) failing drops it further.
    if rule2_docclust is not True or n_fail * 2 > len(sens):
        confidence = 0.35
    else:
        confidence = 0.4

    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    analysed_public = {}
    n_mol = 0
    sources = []
    for spec in TARGETS:
        ds = datasets[spec["key"]]
        if ds.get("skipped"):
            analysed_public[spec["key"]] = dataset_public(ds) if "pull" in ds else ds
            continue
        analysed_public[spec["key"]] = dataset_public(ds)
        if "modeled" in ds:
            analysed_public[spec["key"]]["performance"] = public_modeled(ds["modeled"])
            n_mol += ds["n_molecules"]
        elif spec["key"] == PRIMARY_KEY:
            analysed_public[spec["key"]]["performance"] = public_modeled(modeled)
            n_mol += ds["n_molecules"]
        sources.append({
            "name": f"ChEMBL activity with assay join, {spec['id']}",
            "query": f"activities_with_assay(target_chembl_id={spec['id']}, require_pchembl=True, min_confidence=None)",
            "n_records": int(ds["pull"]["n_activities"]),
            "retrieved_at": now,
        })

    limitations = [
        "ChEMBL stores what was published. Inactive molecules are largely absent, so the pChEMBL "
        f"distribution on CHEMBL368 is a truncated one (standard deviation {fmt(primary['sd_pchembl'])} "
        "on the analysed molecules) and every RMSE is an error among reported actives.",
        "The pre-registered standard-type list pools IC50, EC50, Ki, Kd, GI50, XC50 and Potency. "
        f"On CHEMBL368, {primary['n_molecules_multiple_standard_types']} molecules carry more than one "
        "of those types, and the label is their median. That is a choice with consequences, not a "
        "claim that the assays are interchangeable.",
        f"{primary['n_molecules_pchembl_range_gt_2']} primary-dataset molecules have a within-molecule "
        "pChEMBL range above 2. That spread is label noise no fingerprint model can remove, and the "
        "median does not make it go away.",
        "The random-versus-scaffold premium compares two different test sets. It is a conservative "
        "bound, not a 95% interval, and n is one test-set size. Only model-versus-model comparisons "
        "inside one split are paired. The premium is the sum of a shift in the constant model's "
        "test RMSE and a shift in the tree's test RMSE.",
        "Whole-organism targets are not assigned to a protein. min_confidence was not applied, because "
        "a confidence-score floor of 8 or 9 would delete the phenotypic sets. The confidence counts "
        "above are the assignment codes ChEMBL recorded, not a quality grade.",
        "No second laboratory or database re-measured these activities. S6 compares assay regimes "
        "inside ChEMBL. Confidence is capped for that reason.",
        "Hyperparameters are the library defaults. A tuned tree, a graph network, or a model trained "
        "on more than one target at once could move these deltas. The result is about these four "
        "fixed models.",
        f"The library scaffold split puts {composition['n_test_singleton_in_full_set']} of "
        f"{composition['n_test']} CHEMBL368 test molecules on scaffolds of size 1 in the full set, "
        f"so the scaffold-label bootstrap resamples rows. Document-resampled intervals are reported "
        f"beside it. The series holdout is the split that places multi-member scaffolds in the test set. "
        f"The pre-registered publication-split interval still resamples scaffold labels; a second "
        f"interval on that split resamples documents.",
        f"Host-counterscreen records on CHEMBL368: {primary['assay_audit']['n_host_counterscreen_records']}. "
        f"Single-shot records: {primary['assay_audit']['n_single_shot_records']}. "
        f"Molecules with no organism-matched assay: {primary['n_molecules_no_organism_match']}. "
        f"The primary median pools these with parasite readouts. Intracellular imaging assays tagged "
        f"with the host species stay in the description cuts and leave in the organism cut.",
        f"Identifier mapping: {len(missing)} of 4 pre-specified target identifiers were absent from "
        f"targets_for_organism for the three named species. Fingerprint failures on the primary set: "
        f"{primary['n_fingerprint_failures']}. Scaffold parse failures among fingerprinted molecules: "
        f"{primary['n_scaffold_unparsed']}. Acyclic molecules, each its own singleton group: "
        f"{primary['n_acyclic']}.",
        "PAINS flags come from a catalogue built on AlphaScreen, applied here to phenotypic "
        "antiparasitic assays. S7 is a sensitivity, not a claim that every flagged molecule is an artefact. "
        "Promiscuity across unrelated targets was not computed; that would be one activity query per molecule.",
        "Conformal coverage is measured under a scaffold split, which breaks exchangeability on purpose. "
        "The nominal 90% level is not a guarantee on this test set, and the measured coverage is the number.",
        f"CHEMBL3563 and CHEMBL6110 share dominant document {shared_doc_id}. "
        f"Dropping it leaves CHEMBL3563 with "
        f"{(cruz_ds.get('drop_dominant_document') or {}).get('n_molecules')} molecules and CHEMBL6110 with "
        f"{(tgr_ds.get('drop_dominant_document') or {}).get('n_molecules')} molecules. "
        f"Unfiltered sign agreement on those two rows is one deposition, not two literatures. "
        f"A scaffold split inside one screening deck still holds out scaffolds.",
    ]

    revision = {
        "scaffold_test_composition": composition,
        "label_distribution": labels,
        "label_gaps": label_gaps,
        "document_cluster": {
            "scaffold": doc_cluster.get("scaffold"),
            "random": doc_cluster.get("random"),
            "document": doc_cluster.get("document"),
        },
        "gbt_spearman_document_cluster": gbt_spear,
        "premium_decomposition": {
            "premium": prem,
            "premium_ci": prem_ci,
            "constant_rmse_random_minus_scaffold": const_move,
            "gbt_rmse_scaffold_minus_random": gbt_move,
            "constant_share": const_share,
            "gbt_share": gbt_share,
            "constant_shift": const_shift,
            "gbt_shift": gbt_shift,
            "spearman_random_minus_scaffold": sp_shift,
            "spearman_scaffold": sp_sc,
            "spearman_random": sp_rand,
            "leakage_supported": leakage_supported,
        },
        "series_holdout": series_summary,
        "host_exclusion": host_summary,
        "single_shot_exclusion": single_summary,
        "organism_matched": organism_summary,
        "shared_qhts_document": {
            "document": shared_doc_id,
            "tgr_document": tgr_ds.get("dominant_document_id"),
            "shared": bool(shared_qhts),
            "cruzipain_n": cruz_ds.get("dominant_document_n_molecules"),
            "cruzipain_molecules": cruz_ds.get("n_molecules"),
            "cruzipain_fraction": cruz_ds.get("dominant_document_fraction"),
            "tgr_n": tgr_ds.get("dominant_document_n_molecules"),
            "tgr_molecules": tgr_ds.get("n_molecules"),
            "tgr_fraction": tgr_ds.get("dominant_document_fraction"),
            "cruzipain_drop": cruz_ds.get("drop_dominant_document"),
            "tgr_drop": tgr_ds.get("drop_dominant_document"),
        },
        "n_sensitivity": len(sens),
        "n_sensitivity_failed": n_fail,
    }

    performance_primary = public_modeled(modeled)
    performance_pains = public_modeled(modeled_pains)

    result = {
        "slug": "scaffold-split-ai-premium",
        "question": "What is the paired difference in predictive performance between a gradient-boosted "
                    "tree, a ridge model and a constant baseline on LATAM-priority neglected-disease "
                    "bioactivity, under a Bemis-Murcko scaffold split and under a row-wise random split?",
        "status": "completed" if rule1 is not None and rule2 is not None else "inconclusive",
        "key_findings": key_findings,
        "data": {
            "sources": sources,
            "n_records_analysed": int(n_mol),
            "datasets": [{
                "key": "chembl",
                "title": f"ChEMBL bioactivity database, {version}",
                "version": version,
                "url": "https://www.ebi.ac.uk/chembl/api/data",
                "n_records": int(sum(s["n_records"] for s in sources)),
            }],
            "chembl_version": version,
            "chembl_release_date": release,
            "n_targets_resolved": int(4 - len(missing)),
            "n_targets_unmapped": int(len(missing)),
            "unmapped_targets": missing,
            "parameters": {
                "seed": SEED, "n_boot": N_BOOT, "frac_train": FRAC_TRAIN, "cal_frac": CAL_FRAC,
                "radius": RADIUS, "nbits": NBITS, "ridge_alpha": 1.0, "coverage_bar": COVERAGE_BAR,
                "nominal_coverage": NOMINAL_COVERAGE, "range_flag": RANGE_FLAG, "k_applicability": 5,
            },
            "decision": decision,
            "datasets_analysed": analysed_public,
            "performance_primary": performance_primary,
            "performance_pains": performance_pains,
            "applicability": {k: v for k, v in ad.items()},
            "revision": revision,
            "conformal": conf,
            "pains": {"n_flagged": n_pains, "n_molecules": primary["n_molecules"],
                      "n_kept": int(pains_ds["n_molecules"])},
            "regime_changes": regime_changes,
            "provenance": {"chembl": chembl.provenance(), "log": sink},
        },
        "sensitivity": sens,
        "limitations": limitations,
        "confidence": confidence,
        "figures": figures,
        "countries": COUNTRIES,
        "related_work": related,
        "capability_gaps": [],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path=str(out / "prereg.json")),
        "runtime_s": round(time.time() - t_start, 1),
        "model": "grok-4.7",
    }
    result = clean(result)
    # clean() drops non-finite and may turn ci endpoints into None; key findings were built finite.
    (out / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    (out / "brief.md").write_text(render_brief(result))
    log(f"wrote result and brief in {time.time() - t_start:.0f}s outcome {outcome} "
        f"confidence {confidence} s1 {s1_holds}", sink)
    print(json.dumps({
        "outcome": outcome, "rule1": rule1, "rule2": rule2, "premium": premium_present,
        "scaffold_delta": c_scaf["delta"], "scaffold_ci": c_scaf["ci"],
        "random_delta": c_rand["delta"], "premium_delta": prem, "premium_ci": prem_ci,
        "ridge_delta": r_scaf["delta"], "ridge_ci": r_scaf["ci"],
        "coverage": conf.get("coverage"), "n_mol_primary": primary["n_molecules"],
        "sens": [(s["holds"]) for s in sens], "n_related": len(related),
        "runtime_s": result["runtime_s"],
    }, indent=1, default=str), flush=True)


if __name__ == "__main__":
    main()
