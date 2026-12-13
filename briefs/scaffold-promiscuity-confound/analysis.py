#!/usr/bin/env python3
"""Does promiscuity and PAINS explain apparent scaffold potency against T. cruzi and Leishmania?

Pre-registered in briefs/scaffold-promiscuity-confound/prereg.json before this file existed.
Run from the repo root:

    .venv/bin/python briefs/scaffold-promiscuity-confound/analysis.py --out briefs/scaffold-promiscuity-confound
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
import urllib.parse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, "lib")

import numpy as np
from scipy.stats import spearmanr

from bio.chembl import ChEMBL
from biotech import chem, stats
from biotech.screening import hit_rate, verify_cid
from bio.pubchem import PubChem
from latam import plot
from latam.brief import validate_result
from latam.capsule import capsule
from latam.openalex import search_works

SEED = 7
N_BOOT = 2000
MIN_SIZE = 3
MIN_INTER = 8
TOP_K = 20
P_MIN = 6.0
PROM_PRIMARY = 5
BAR = 0.9
ATTEMPT_CAP = 24
MEASURED_CAP = 8
MIN_MEASURED = 5

ORGANISMS = [
    "Trypanosoma cruzi",
    "Leishmania donovani",
    "Leishmania infantum",
    "Leishmania major",
    "Leishmania amazonensis",
    "Leishmania braziliensis",
    "Leishmania mexicana",
]
LEISH = [o for o in ORGANISMS if o != "Trypanosoma cruzi"]
PRIMARY_TYPES = ("IC50", "EC50")
MAX_ASSAYS = 20000

# Sensitivity `what` strings. They match prereg.json exactly and must not be edited to fit a result.
S_PROM10 = "Promiscuity threshold 10 targets at pChEMBL >= 6"
S_PROM3 = "Promiscuity threshold 3 targets at pChEMBL >= 6"
S_BRENK = "Brenk alerts instead of PAINS, same promiscuity rule"
S_PAINS = "PAINS only, no promiscuity filter"
S_PROM = "Promiscuity only, no PAINS filter"
S_SIZE5 = "Minimum scaffold size 5 molecules"
S_CONF = "confidence_score >= 8 only"
S_TC = "Trypanosoma cruzi assays only"
S_LEISH = "Leishmania species assays only"
S_DOC = "Drop the single largest document"
S_KI = "Include Ki with IC50 and EC50"
S_GENERIC = "Generic Bemis-Murcko carbon skeleton instead of the atom-typed scaffold"
S_PUBCHEM = "PubChem assay hit-rate contrast of promiscuous versus single-target molecules"

_BRENK = None
_SCAF = {}
_PAINS = {}
_BRENK_FLAG = {}


def brenk_flagged(smiles):
    global _BRENK
    if smiles not in _BRENK_FLAG:
        from rdkit import Chem
        from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
        if _BRENK is None:
            params = FilterCatalogParams()
            params.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
            _BRENK = FilterCatalog(params)
        m = Chem.MolFromSmiles(smiles)
        if m is None:
            _BRENK_FLAG[smiles] = None
        else:
            _BRENK_FLAG[smiles] = bool(_BRENK.GetMatches(m))
    return _BRENK_FLAG[smiles]


def pains_flagged(smiles):
    if smiles not in _PAINS:
        hit = chem.pains_flags(smiles)
        _PAINS[smiles] = None if not hit.get("ok") else bool(hit.get("flagged"))
    return _PAINS[smiles]


def scaffold_of(smiles, generic):
    key = (smiles, bool(generic))
    if key not in _SCAF:
        _SCAF[key] = chem.scaffold(smiles, generic=bool(generic))
    return _SCAF[key]


def pull_rows(client):
    rows, per_org, infos = [], {}, {}
    for org in ORGANISMS:
        recs, info = client.activities_for_assay_organism(
            org, max_assays=MAX_ASSAYS, require_pchembl=True, pchembl_value__gte=P_MIN)
        if info.get("assay_truncated") or info.get("truncated") or info.get("n_activity_batches_capped"):
            raise RuntimeError(f"{org} activity pull is truncated: {info}")
        per_org[org] = int(info["n_activities"])
        infos[org] = {
            "n_assays_matched": int(info["n_assays_matched"]),
            "n_assays_queried": int(info["n_assays_queried"]),
            "n_assays_with_activity": int(info["n_assays_with_activity"]),
            "n_activities": int(info["n_activities"]),
            "assay_type_histogram": {str(k): int(v) for k, v in info["assay_type_histogram"].items()},
            "confidence_score_histogram": {str(k): int(v) for k, v in info["confidence_score_histogram"].items()},
        }
        for rec in recs:
            rows.append({
                "smiles": rec.get("canonical_smiles"),
                "mol": rec.get("molecule_chembl_id"),
                "pchembl": rec.get("pchembl_value"),
                "organism": org,
                "standard_type": rec.get("standard_type"),
                "confidence": rec.get("confidence_score"),
                "document": rec.get("document_chembl_id") or "no_document",
                "assay_type": rec.get("assay_type"),
                "target": rec.get("target_chembl_id"),
                "target_organism": rec.get("target_organism"),
            })
    return rows, per_org, infos


def usable_rows(rows, types, organism=None, drop_document=None, min_confidence=None):
    out, dropped = [], Counter()
    for r in rows:
        if r["standard_type"] not in types:
            dropped["other_standard_type"] += 1
            continue
        if organism == "tcruzi" and r["organism"] != "Trypanosoma cruzi":
            continue
        if organism == "leish" and r["organism"] not in LEISH:
            continue
        if drop_document is not None and r["document"] == drop_document:
            dropped["dropped_document"] += 1
            continue
        if min_confidence is not None:
            cs = r["confidence"]
            if cs is None or float(cs) < float(min_confidence):
                dropped["low_or_missing_confidence"] += 1
                continue
        if not r["smiles"] or not r["mol"]:
            dropped["no_smiles_or_id"] += 1
            continue
        try:
            p = float(r["pchembl"])
        except (TypeError, ValueError):
            dropped["bad_pchembl"] += 1
            continue
        if not math.isfinite(p):
            dropped["bad_pchembl"] += 1
            continue
        out.append({**r, "pchembl": p})
    return out, {k: int(v) for k, v in dropped.items()}


def molecules_from(rows, prom, generic):
    grouped = {}
    multi = 0
    for r in rows:
        g = grouped.get(r["smiles"])
        if g is None:
            g = {"smiles": r["smiles"], "mol": r["mol"], "p": [], "docs": Counter(),
                 "orgs": Counter(), "n_rows": 0}
            grouped[r["smiles"]] = g
        elif g["mol"] != r["mol"]:
            multi += 1
        g["p"].append(r["pchembl"])
        g["docs"][r["document"]] += 1
        g["orgs"][r["organism"]] += 1
        g["n_rows"] += 1
    mols, failed_parse = [], 0
    for g in grouped.values():
        pf = pains_flagged(g["smiles"])
        bf = brenk_flagged(g["smiles"])
        core = scaffold_of(g["smiles"], generic)
        if pf is None or bf is None or core is None:
            failed_parse += 1
            continue
        rec = prom.get(g["mol"]) or {"n_targets": None, "status": "missing"}
        g["median"] = float(np.median(g["p"]))
        g["pains"] = bool(pf)
        g["brenk"] = bool(bf)
        g["scaffold"] = core
        g["n_targets"] = rec.get("n_targets")
        g["prom_status"] = rec.get("status") or "missing"
        g["doc_mode"] = g["docs"].most_common(1)[0][0]
        mols.append(g)
    return mols, failed_parse, multi


def classify(mol, threshold, alert, use_prom):
    """Mutually exclusive bucket. Unclassified is not treated as selective."""
    alert_hit = False
    if alert == "pains":
        alert_hit = mol["pains"]
    elif alert == "brenk":
        alert_hit = mol["brenk"]
    if not use_prom:
        return ("alert" if alert_hit else "kept"), alert_hit, False, False
    measured = mol["prom_status"] == "measured" and mol["n_targets"] is not None
    if not measured:
        return "unclassified", alert_hit, False, True
    prom_hit = int(mol["n_targets"]) >= int(threshold)
    if alert_hit and prom_hit:
        return "both", True, True, False
    if alert_hit:
        return "alert", True, False, False
    if prom_hit:
        return "promiscuous", False, True, False
    return "kept", False, False, False


def build_scaffolds(mols, threshold, alert, use_prom, min_size):
    buckets = defaultdict(list)
    acyclic = 0
    for mol in mols:
        bucket, alert_hit, prom_hit, unclassified = classify(mol, threshold, alert, use_prom)
        mol["bucket"] = bucket
        mol["alert_hit"] = alert_hit
        mol["prom_hit"] = prom_hit
        mol["unclassified"] = unclassified
        mol["removed"] = bucket != "kept"
        if mol["scaffold"] == "":
            acyclic += 1
            continue
        buckets[mol["scaffold"]].append(mol)
    scaffolds = []
    for sid, members in buckets.items():
        members = sorted(members, key=lambda m: m["mol"])
        clean = [m for m in members if not m["removed"]]
        scaffolds.append({
            "id": sid,
            "n": len(members),
            "n_clean": len(clean),
            "score": float(np.median([m["median"] for m in members])),
            "score_clean": float(np.median([m["median"] for m in clean])) if clean else None,
            "members": members,
            "n_docs": len({m["doc_mode"] for m in members}),
        })
    scaffolds.sort(key=lambda s: (-s["n"], s["id"]))
    qual = [s for s in scaffolds if s["n"] >= min_size]
    inter = [s for s in qual if s["n_clean"] >= min_size and s["score_clean"] is not None]
    return scaffolds, qual, inter, acyclic


def advantage_share(scaffolds, k=TOP_K):
    if len(scaffolds) < k:
        raise ValueError("fewer scaffolds than the top-k shortlist")
    m0 = float(np.median([s["score"] for s in scaffolds]))
    top = sorted(scaffolds, key=lambda s: (-s["score"], s["id"]))[:k]
    adv, adv2 = [], []
    for s in top:
        adv.append(s["score"] - m0)
        if s["n_clean"] < 1 or s["score_clean"] is None:
            adv2.append(0.0)
        else:
            adv2.append(s["score_clean"] - m0)
    base = float(np.mean(adv))
    if base == 0.0:
        raise ValueError("top-k advantage is zero")
    return 1.0 - float(np.mean(adv2)) / base


def spearman_stat(pairs):
    if len(pairs) < MIN_INTER:
        raise ValueError("intersection below the pre-registered minimum")
    x = [p[0] for p in pairs]
    y = [p[1] for p in pairs]
    if len(set(x)) < 2 or len(set(y)) < 2:
        raise ValueError("constant ranking")
    res = spearmanr(x, y)
    rho = getattr(res, "statistic", None)
    if rho is None:
        rho = res.correlation
    rho = float(rho)
    if not math.isfinite(rho):
        raise ValueError("non-finite Spearman rho")
    return rho


def delta_stat(pairs):
    if len(pairs) < MIN_INTER:
        raise ValueError("intersection below the pre-registered minimum")
    return float(np.median([p[1] for p in pairs]) - np.median([p[0] for p in pairs]))


def ci_contains(est, lo, hi):
    return math.isfinite(est) and math.isfinite(lo) and math.isfinite(hi) and (lo - 1e-9) <= est <= (hi + 1e-9)


def ci_text(est, lo, hi):
    """Print the interval so ordinary rounding cannot push the estimate outside it."""
    lo_s, hi_s = f"{lo:.6f}", f"{hi:.6f}"
    if float(lo_s) > est:
        lo_s = f"{est:.6f}"
    if float(hi_s) < est:
        hi_s = f"{est:.6f}"
    if float(lo_s) > float(hi_s):
        return None
    if float(hi_s) - float(lo_s) <= 0:
        return None
    return f"[{lo_s}, {hi_s}] 95%"


def boot_or_none(data, fn):
    if len(data) < MIN_INTER:
        return None
    try:
        out = stats.bootstrap_ci(data, fn, n_boot=N_BOOT, seed=SEED, conf=0.95)
    except ValueError:
        return None
    lo, hi = out["ci"]
    if not ci_contains(out["estimate"], lo, hi):
        out["ci_invalid"] = True
        out["ci_text"] = None
        return out
    out["ci_invalid"] = False
    out["ci_text"] = ci_text(out["estimate"], lo, hi)
    return out


def summarise(mols, threshold, alert, use_prom, min_size):
    scaffolds, qual, inter, acyclic = build_scaffolds(mols, threshold, alert, use_prom, min_size)
    pairs = [(s["score"], s["score_clean"]) for s in inter]
    rho_boot = boot_or_none(pairs, spearman_stat) if len(pairs) >= MIN_INTER else None
    delta_boot = boot_or_none(pairs, delta_stat) if len(pairs) >= MIN_INTER else None
    share_boot = None
    share_point = None
    if len(qual) >= TOP_K:
        try:
            share_point = advantage_share(qual, TOP_K)
            share_boot = stats.bootstrap_ci(qual, advantage_share, n_boot=N_BOOT, seed=SEED, conf=0.95)
        except ValueError:
            share_boot = None
        if share_boot is not None:
            lo, hi = share_boot["ci"]
            share_boot["ci_invalid"] = not ci_contains(share_boot["estimate"], lo, hi)
            share_boot["ci_text"] = None if share_boot["ci_invalid"] else ci_text(share_boot["estimate"], lo, hi)
    top = sorted(qual, key=lambda s: (-s["score"], s["id"]))[:TOP_K]
    mols_q = [m for s in qual for m in s["members"]]
    bucket_counts = Counter(m["bucket"] for m in mols_q)
    below = False
    if rho_boot and rho_boot.get("ci_text"):
        lo, hi = rho_boot["ci"]
        below = hi < BAR
    return {
        "n_molecules": len(mols),
        "n_acyclic": acyclic,
        "n_scaffolds": len(scaffolds),
        "n_qualifying": len(qual),
        "n_intersection": len(inter),
        "n_lost": len(qual) - len(inter),
        "n_molecules_qualifying": len(mols_q),
        "bucket_counts": {k: int(v) for k, v in sorted(bucket_counts.items())},
        "top": top,
        "qual": qual,
        "inter": inter,
        "rho_boot": rho_boot,
        "delta_boot": delta_boot,
        "share_boot": share_boot,
        "share_point": share_point,
        "below": bool(below),
        "n_top_empty": int(sum(1 for s in top if s["n_clean"] < 1)),
        "n_top_below_min": int(sum(1 for s in top if s["n_clean"] < min_size)),
        "median_before_intersection": float(np.median([s["score"] for s in inter])) if inter else None,
        "median_after_intersection": float(np.median([s["score_clean"] for s in inter])) if inter else None,
    }


def rho_result_sentence(sc):
    boot = sc["rho_boot"]
    if boot is None or not boot.get("ci_text"):
        return (f"Spearman rho is not estimable. The intersection has {sc['n_intersection']} "
                f"scaffolds (minimum 8). Qualifying scaffolds: {sc['n_qualifying']}.")
    return (f"Spearman rho {boot['estimate']:.6f}, 95% CI {boot['ci_text']}, "
            f"n={sc['n_intersection']} scaffolds in the intersection "
            f"({boot['n_valid']} of {N_BOOT} resamples finite). "
            f"The interval lies entirely below 0.9: {str(bool(sc['below'])).lower()}. "
            f"Scaffolds lost below the size minimum: {sc['n_lost']}. "
            f"Top-20 emptied: {sc['n_top_empty']}. Top-20 below the size minimum: {sc['n_top_below_min']}.")


def finding_from_boot(claim, boot, unit, n, effect=None):
    if boot is None or not boot.get("ci_text"):
        return None
    item = {
        "claim": claim,
        "value": float(boot["estimate"]),
        "unit": unit,
        "ci": boot["ci_text"],
        "n": int(n),
        "method": boot["method"] + f"; seed {SEED}",
    }
    if effect is not None and isinstance(effect, float) and math.isfinite(effect):
        item["effect_size"] = float(effect)
    return item


def forest_rows(named):
    rows = []
    for label, sc in named:
        boot = sc.get("rho_boot")
        if not boot or not boot.get("ci_text"):
            continue
        lo, hi = boot["ci"]
        rows.append({"label": label, "rho": float(boot["estimate"]), "lo": float(lo), "hi": float(hi)})
    return rows


def make_figures(out_dir, primary, forest):
    plot.style()
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    paths = []

    import matplotlib.pyplot as plt

    inter = primary["inter"]
    top_ids = {s["id"] for s in primary["top"]}
    xb = [s["score"] for s in inter if s["id"] not in top_ids]
    yb = [s["score_clean"] for s in inter if s["id"] not in top_ids]
    xt = [s["score"] for s in inter if s["id"] in top_ids]
    yt = [s["score_clean"] for s in inter if s["id"] in top_ids]
    fig, ax = plt.subplots(figsize=(6.2, 5.6))
    ax.scatter(xb, yb, s=18, color="#2a78d6", label="Other intersection scaffolds", zorder=2)
    ax.scatter(xt, yt, s=28, color="#eb6834", label="Also in the unfiltered top 20", zorder=3)
    vals = xb + yb + xt + yt
    if vals:
        lo, hi = min(vals) - 0.15, max(vals) + 0.15
        ax.plot([lo, hi], [lo, hi], color="#898781", lw=1, zorder=1)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
    ax.set_xlabel("Scaffold median pChEMBL before the filter")
    ax.set_ylabel("Scaffold median pChEMBL after the filter")
    ax.set_title("Intersection scaffolds, before and after the filter")
    ax.legend(loc="upper left")
    p1 = fig_dir / "fig1_scaffold_before_after.png"
    plot.save(fig, p1)
    paths.append(("figures/fig1_scaffold_before_after.png",
                   "Each point is one Bemis-Murcko scaffold that still has at least 3 molecules after "
                   "PAINS-or-promiscuity removal. The diagonal is unchanged median pChEMBL. "
                   "Orange points are scaffolds that were in the unfiltered top 20 and remain in the intersection."))

    fig, ax = plt.subplots(figsize=(8.0, 6.4))
    if forest:
        ys = np.arange(len(forest))
        ax.errorbar([r["rho"] for r in forest], ys,
                    xerr=[[r["rho"] - r["lo"] for r in forest], [r["hi"] - r["rho"] for r in forest]],
                    fmt="o", color="#2a78d6", ecolor="#1c5cab", capsize=3)
        ax.axvline(BAR, color="#e34948", lw=1, label="pre-registered bar 0.9")
        ax.set_yticks(ys)
        ax.set_yticklabels([r["label"] for r in forest])
        ax.set_xlabel("Spearman rho of scaffold median pChEMBL")
        ax.set_title("Scaffold-resampled rank correlation")
        ax.legend(loc="lower right")
        ax.set_xlim(-0.05, 1.02)
    p2 = fig_dir / "fig2_spearman_intervals.png"
    plot.save(fig, p2)
    paths.append(("figures/fig2_spearman_intervals.png",
                   "Spearman rho of scaffold median pChEMBL before versus after each pre-registered "
                   "filter variant. Bars are percentile bootstrap 95% intervals resampling scaffolds, "
                   "2000 resamples, seed 7. The vertical line is the pre-registered bar of 0.9. "
                   "Scenarios whose intersection is below 8 scaffolds are omitted."))

    top = list(reversed(primary["top"]))
    fig, ax = plt.subplots(figsize=(7.2, 6.6))
    ypos = np.arange(len(top))
    before = [s["score"] for s in top]
    after = [s["score_clean"] if s["score_clean"] is not None else np.nan for s in top]
    ax.hlines(ypos, before, after, color="#c3c2b7", lw=1, zorder=1)
    ax.scatter(before, ypos, color="#2a78d6", s=28, label="Before filter", zorder=2)
    ax.scatter(after, ypos, color="#eb6834", s=28, label="After filter", zorder=2)
    ax.set_yticks(ypos)
    ax.set_yticklabels([f"rank {len(top) - i}" for i in range(len(top))])
    ax.set_xlabel("Scaffold median pChEMBL")
    ax.set_title("Top 20 scaffolds by unfiltered median pChEMBL")
    ax.legend(loc="lower right")
    p3 = fig_dir / "fig3_top20_medians.png"
    plot.save(fig, p3)
    paths.append(("figures/fig3_top20_medians.png",
                   "The 20 scaffolds with the highest unfiltered median pChEMBL among those with at least "
                   "3 molecules. After the filter, a scaffold with no remaining molecule has no orange point. "
                   "The headline uncertainty for this shortlist is the scaffold bootstrap of the advantage "
                   "share, not a per-scaffold bar."))
    return paths


def cids_for_smiles(pc, smiles):
    path = "compound/smiles/" + urllib.parse.quote(smiles, safe="") + "/cids/JSON"
    try:
        body = pc.c.get(path)
    except RuntimeError:
        return []
    if not isinstance(body, dict):
        return []
    cids = (body.get("IdentifierList") or {}).get("CID") or []
    out = []
    for c in cids:
        try:
            out.append(int(c))
        except (TypeError, ValueError):
            continue
    return out


def pubchem_contrast(primary):
    """Seeded sample. A molecule counts only when PubChem returns one CID and a real hit rate."""
    qual_mols = []
    seen = set()
    for s in primary["qual"]:
        for m in s["members"]:
            if m["mol"] in seen:
                continue
            seen.add(m["mol"])
            qual_mols.append(m)
    prom = [m for m in qual_mols if m["prom_status"] == "measured" and m["n_targets"] is not None
            and int(m["n_targets"]) >= PROM_PRIMARY]
    single = [m for m in qual_mols if m["prom_status"] == "measured" and m["n_targets"] == 1 and not m["pains"]]
    prom.sort(key=lambda m: m["mol"])
    single.sort(key=lambda m: m["mol"])
    rng = np.random.default_rng(SEED)
    info = {"n_promiscuous_candidates": len(prom), "n_single_target_candidates": len(single),
            "attempt_cap": ATTEMPT_CAP, "measured_cap": MEASURED_CAP,
            "n_cid_ambiguous": 0, "n_cid_unresolved": 0, "n_not_a_measurement": 0,
            "attempts": []}
    pc = PubChem()

    def take(cands, label):
        if not cands:
            return []
        order = rng.permutation(len(cands))
        got = []
        for idx in order[:ATTEMPT_CAP]:
            m = cands[int(idx)]
            if len(got) >= MEASURED_CAP:
                break
            cids = cids_for_smiles(pc, m["smiles"])
            if len(cids) != 1:
                info["n_cid_ambiguous" if len(cids) > 1 else "n_cid_unresolved"] += 1
                info["attempts"].append({"mol": m["mol"], "class": label, "n_cids": len(cids),
                                         "status": "cid_unresolved"})
                continue
            cid = cids[0]
            ident = verify_cid(cid, client=pc)
            if not ident.get("exists"):
                info["n_cid_unresolved"] += 1
                info["attempts"].append({"mol": m["mol"], "class": label, "cid": cid,
                                         "status": "cid_not_a_compound"})
                continue
            hr = hit_rate(cid, client=pc, n_boot=20, seed=SEED)
            if not hr.get("denominator_known") or hr.get("hit_rate") is None:
                info["n_not_a_measurement"] += 1
                info["attempts"].append({"mol": m["mol"], "class": label, "cid": cid,
                                         "status": hr.get("status"), "formula": ident.get("formula")})
                continue
            got.append({"mol": m["mol"], "cid": cid, "hit_rate": float(hr["hit_rate"]),
                        "k": int(hr["k"]), "n": int(hr["n"]), "formula": ident.get("formula"),
                        "title": ident.get("title"), "n_targets_chembl": int(m["n_targets"])})
        return got

    a = take(prom, "promiscuous")
    b = take(single, "single_target")
    info["promiscuous"] = a
    info["single_target"] = b
    info["pubchem_provenance"] = pc.provenance()
    if len(a) < MIN_MEASURED or len(b) < MIN_MEASURED:
        info["estimable"] = False
        info["holds"] = False
        info["result"] = (f"PubChem assay hit-rate contrast is not estimable: "
                          f"{len(a)} promiscuous and {len(b)} single-target molecules had a "
                          f"denominator, below the minimum of {MIN_MEASURED} per class. "
                          f"Candidates were {len(prom)} and {len(single)}. "
                          f"CID unresolved {info['n_cid_unresolved']}, ambiguous {info['n_cid_ambiguous']}, "
                          f"not a measurement {info['n_not_a_measurement']}.")
        return info
    rates_a = [r["hit_rate"] for r in a]
    rates_b = [r["hit_rate"] for r in b]
    # Resample molecules within each class. The unit is the molecule, which already collapses assays.
    point = float(np.mean(rates_a) - np.mean(rates_b))
    boot = []
    rng2 = np.random.default_rng(SEED)
    aa, bb = np.asarray(rates_a, float), np.asarray(rates_b, float)
    for _ in range(N_BOOT):
        boot.append(float(aa[rng2.integers(0, len(aa), len(aa))].mean()
                          - bb[rng2.integers(0, len(bb), len(bb))].mean()))
    lo, hi = float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))
    text = ci_text(point, lo, hi)
    # The pre-registered null is a difference of 0. holds only if the interval lies entirely above 0
    # (ChEMBL-promiscuous molecules also have the higher PubChem hit rate).
    holds = bool(text) and lo > 0.0
    na = [int(r["n"]) for r in a]
    nb = [int(r["n"]) for r in b]
    info.update({"estimable": True, "difference": point, "ci": [lo, hi], "ci_text": text,
                 "holds": holds, "mean_promiscuous": float(np.mean(rates_a)),
                 "mean_single": float(np.mean(rates_b)),
                 "n": int(len(a) + len(b)),
                 "median_denominator_promiscuous": float(np.median(na)),
                 "median_denominator_single": float(np.median(nb)),
                 "sum_denominator_promiscuous": int(sum(na)),
                 "sum_denominator_single": int(sum(nb))})
    info["result"] = (
        f"Mean PubChem assay hit rate, ChEMBL-promiscuous minus single-target: {point:.6f} "
        f"(promiscuous mean {info['mean_promiscuous']:.6f}, n={len(a)} molecules, "
        f"median assay denominator {info['median_denominator_promiscuous']:.1f}, "
        f"sum of denominators {info['sum_denominator_promiscuous']}; "
        f"single-target mean {info['mean_single']:.6f}, n={len(b)} molecules, "
        f"median assay denominator {info['median_denominator_single']:.1f}, "
        f"sum of denominators {info['sum_denominator_single']}). "
        f"95% CI {text}, resampling molecules within class, {N_BOOT} resamples, seed {SEED}. "
        f"The interval lies entirely above 0: {str(holds).lower()}. "
        f"This null is a difference of 0, which is not the Spearman bar. "
        f"An unweighted mean gives a molecule tested in one assay the same weight as one tested "
        f"in several hundred."
    )
    return info


def related():
    queries = [
        "pan assay interference compounds PAINS Baell Holloway",
        "frequent hitters promiscuity bioactivity screening",
        "Trypanosoma cruzi Leishmania high-throughput screening chemical scaffolds",
        "Bemis Murcko scaffold analysis medicinal chemistry",
    ]
    seen, works = set(), []
    for q in queries:
        try:
            hits = search_works(q, per_page=8)
        except Exception as exc:
            works.append({"_error": str(exc), "_query": q})
            continue
        for h in hits:
            doi = h.get("doi")
            title = h.get("title")
            if not doi or not title or doi in seen:
                continue
            seen.add(doi)
            works.append({
                "doi": doi,
                "title": title,
                "year": h.get("year"),
                "authors": [a for a in (h.get("authors") or []) if a][:6],
                "venue": h.get("venue"),
                "relevance": "",
            })
    # Relevance is assigned after we know which papers came back, using their titles, not a guessed citation.
    chosen = [w for w in works if w.get("doi")][:4]
    for w in chosen:
        title = (w.get("title") or "").lower()
        if "pain" in title or "interference" in title or "frequent" in title or "promiscu" in title:
            w["relevance"] = ("Addresses pan-assay interference or frequent-hitter behaviour, which is the "
                              "confound this brief quantifies on parasite scaffolds.")
        elif "trypanosoma" in title or "leishmania" in title or "chagas" in title or "kinetoplast" in title:
            w["relevance"] = ("Covers chemical screening against Trypanosoma or Leishmania, the organisms "
                              "whose published actives supply the scaffolds here.")
        else:
            w["relevance"] = ("Provides scaffold or screening-library context for reading a Bemis-Murcko "
                              "ranking of published antiparasitic actives.")
    return chosen, works


def render_brief(r):
    kf = r["key_findings"]
    c = r["cohort"]
    d = r["decision"]
    lines = []
    lines.append(f"# Scaffold potency and the promiscuity confound")
    lines.append("")
    lines.append(f"**Confidence: {r['confidence']}.** Status: {r['status']}.")
    lines.append("")
    lines.append("## Question")
    lines.append("")
    lines.append(r["question"])
    lines.append("")
    lines.append("## Why it matters for Latin America")
    lines.append("")
    lines.append("Chagas disease and the leishmaniases are concentrated in Latin America, and a scaffold "
                 "shortlist is often what a small chemistry group uses to decide which analogues to order. "
                 "This brief is not stratified by country. The scope sentinel is all LATAM because the "
                 "published chemistry, not a national cohort, is what the shortlist is drawn from. "
                 f"The analysis uses {c['n_activity_rows_primary']} IC50 or EC50 rows at pChEMBL >= 6 "
                 f"from assays performed on Trypanosoma cruzi or six Leishmania species.")
    lines.append("")
    lines.append("## Pre-registered hypothesis")
    lines.append("")
    lines.append(r["prereg_hypothesis"])
    lines.append("")
    lines.append(f"Decision rule: the scaffold-resampled 95% CI for Spearman rho lies entirely below "
                 f"{r['parameters']['rank_bar']}. Met: {str(d['met']).lower()}.")
    lines.append("")
    lines.append("## Data")
    lines.append("")
    lines.append(f"ChEMBL {c['chembl_version']} (release date {c['chembl_release_date']}), "
                 f"activities whose assay organism is one of seven pre-registered names, "
                 f"pChEMBL >= 6, no confidence_score filter on the primary set. "
                 f"Pulled activity rows: {c['n_activity_rows_all_types']}. "
                 f"Primary IC50/EC50 rows: {c['n_activity_rows_primary']}. "
                 f"Distinct canonical SMILES in the primary rows: {c['n_smiles_primary']}. "
                 f"Parse failures: {c['n_parse_failures']}. Acyclic molecules excluded from scaffolds: "
                 f"{c['n_acyclic']}. Qualifying scaffolds (at least 3 molecules): {c['n_qualifying']}, "
                 f"containing {c['n_molecules_qualifying']} molecules. "
                 f"Intersection after the filter: {c['n_intersection']}. "
                 f"Promiscuity panel: {c['promiscuity']['n_requested']} molecules, "
                 f"measured {c['promiscuity']['n_measured']}, zero {c['promiscuity']['n_zero']}, "
                 f"unknown to ChEMBL {c['promiscuity']['n_unknown_to_chembl']}, "
                 f"unresolved {c['promiscuity']['n_unresolved']}. "
                 f"Truncated promiscuity pages: {c['promiscuity']['n_truncated_pages']}. "
                 f"Confidence-score histogram on primary rows: {json.dumps(c['confidence_histogram'])}. "
                 f"Assay-type histogram on primary rows: {json.dumps(c['assay_type_histogram'])}. "
                 f"The largest document in the primary rows is {c['largest_document']} "
                 f"with {c['largest_document_rows']} rows.")
    lines.append("")
    lines.append("Whole-organism phenotypic assays are included. confidence_score 1 is a missing target "
                 "assignment, not a failed assay, and the primary analysis does not drop it. "
                 f"Rows with confidence_score >= 8: {c['n_rows_confidence_ge_8']}.")
    lines.append("")
    lines.append("## Method")
    lines.append("")
    lines.append("Molecule potency is the median pChEMBL of its IC50 and EC50 rows. "
                 "The scaffold score is the median of those molecule medians. "
                 "The filter removes a molecule if RDKit marks a PAINS alert, or if promiscuity_panel "
                 "reports at least 5 distinct ChEMBL targets at pChEMBL >= 6, or if that status is not "
                 "measured (zero, unresolved, unknown, or missing). An unmeasured status is unclassified, "
                 "not selective. Spearman rho uses only scaffolds with at least 3 molecules before and "
                 "after the filter. The change in median scaffold pChEMBL is the median of the filtered "
                 "scores minus the median of the unfiltered scores on that intersection. "
                 "The advantage of a top-20 scaffold is its unfiltered score minus the median score of "
                 "all qualifying scaffolds. After the filter, a scaffold with no remaining molecule has "
                 "advantage 0; otherwise the advantage uses the filtered score and the same baseline, "
                 "recomputed inside each bootstrap draw. "
                 f"Uncertainty is a percentile bootstrap with {r['parameters']['n_boot']} resamples, "
                 f"seed {r['parameters']['seed']}, resampling scaffolds rather than activity rows. "
                 "A count of distinct scaffolds is not given an interval. "
                 "The PubChem contrast resolves one CID from the canonical SMILES, checks it with "
                 "verify_cid, and keeps a molecule only when hit_rate reports a known denominator. "
                 f"Up to {r['parameters']['pubchem_attempt_cap']} molecules are attempted per class and "
                 f"at most {r['parameters']['pubchem_measured_cap']} measured rates are kept. "
                 "That cap was fixed in this script before the hit rates were read.")
    lines.append("")
    lines.append("## Results")
    lines.append("")
    if d.get("entirely_above_bar"):
        lines.append("The filter does not break the scaffold ranking. The Spearman interval lies entirely "
                     "above 0.9, so the pre-registered decision, which required the interval to lie entirely "
                     "below 0.9, is not met.")
    elif d["met"]:
        lines.append("The pre-registered decision is met: the Spearman interval lies entirely below 0.9.")
    else:
        lines.append("The pre-registered decision is not met: the Spearman interval does not lie entirely below 0.9, "
                     "and it also does not lie entirely above 0.9.")
    lines.append("")
    if d.get("share_ci_includes_zero"):
        lines.append("The top-20 advantage-share interval includes 0, so the potency gap of that shortlist "
                     "is not clearly smaller after the filter.")
        lines.append("")
    lines.append(f"{c['n_lost']} of {c['n_qualifying']} qualifying scaffolds fall below 3 molecules after the filter. "
                 f"Of the top 20, {c['n_top_empty']} have no remaining molecule and "
                 f"{c['n_top_below_min']} fall below 3 molecules.")
    lines.append("")
    for item in kf:
        lines.append(f"- {item['claim']}: {item['value']:.6f} {item.get('unit', '')} "
                     f"({item['ci']}, n={item['n']}).")
    lines.append("")
    lines.append(f"Bucket counts among molecules in qualifying scaffolds: {json.dumps(c['bucket_counts'])}.")
    lines.append("")
    lines.append("## Sensitivity & triangulation")
    lines.append("")
    lines.append("Each Spearman entry uses the hypothesis bar: the interval must lie entirely below 0.9. "
                 "An entry whose interval lies above 0.9 does not meet that bar. "
                 "The PubChem contrast uses a different null, a hit-rate difference of 0, and it meets "
                 "its bar only if that interval lies entirely above 0. "
                 "An entry that does not meet its bar is marked as such.")
    lines.append("")
    n_hold = sum(1 for s in r["sensitivity"] if s["holds"])
    lines.append(f"{n_hold} of {len(r['sensitivity'])} sensitivity entries meet their pre-registered bar. "
                 f"The others do not.")
    lines.append("")
    for s in r["sensitivity"]:
        mark = "meets the pre-registered bar" if s["holds"] else "does not meet the pre-registered bar"
        lines.append(f"- {s['what']}. {s['result']} This entry {mark}.")
    lines.append("")
    lines.append("## Limitations")
    lines.append("")
    for lim in r["limitations"]:
        lines.append(f"- {lim}")
    lines.append("")
    lines.append("## Related work")
    lines.append("")
    for w in r["related_work"]:
        authors = ", ".join(w.get("authors") or [])
        year = w.get("year")
        lines.append(f"- {authors} ({year}). {w['title']}. {w['relevance']}")
    lines.append("")
    lines.append("## What would change our mind")
    lines.append("")
    lines.append("A scaffold-resampled Spearman interval lying entirely above 0.9 would say the ranking "
                 "is preserved at the pre-registered bar. An advantage-share interval covering 0 would say "
                 "the top-20 potency gap is not clearly reduced. A PubChem hit-rate difference whose "
                 "interval covered 0, or sat entirely below 0, would say the ChEMBL target count is not "
                 "tracking deposited screening promiscuity in this sample. Collapsing targets to protein "
                 "families before the count of 5, if that flip moved the Spearman interval across 0.9, "
                 "would also change the decision.")
    lines.append("")
    lines.append("## Next steps")
    lines.append("")
    lines.append("Repeat the target count after collapsing ChEMBL protein-family lineages, and recompute "
                 "the top-20 shortlist on the molecules that remain, with the document of origin kept as "
                 "a blocking factor. A matched-pair analysis inside the scaffolds that lose the most "
                 "median pChEMBL would separate a single promiscuous analogue from a promiscuous series.")
    lines.append("")
    return "\n".join(lines)


def emit(out_dir, result):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    result["capsule"] = capsule(prereg_path=str(out_dir / "prereg.json"),
                                analysis_path=str(Path(__file__).resolve()))
    # Refresh the prose after the capsule exists so the brief does not depend on capsule numbers.
    text = render_brief(result)
    (out_dir / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    (out_dir / "brief.md").write_text(text)
    errs = validate_result(out_dir / "result.json")
    print("VALIDATE", "OK" if not errs else errs, flush=True)
    return errs


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)

    client = ChEMBL()
    status = client.c.get("status.json") or {}
    rows, per_org, infos = pull_rows(client)
    print("rows", len(rows), "elapsed", round(time.time() - t0, 1), flush=True)

    primary_rows, dropped_primary = usable_rows(rows, PRIMARY_TYPES)
    mol_ids = sorted({r["mol"] for r in rows if r.get("mol") and r.get("smiles")
                      and r.get("standard_type") in PRIMARY_TYPES + ("Ki",)})
    # Ki molecules must be in the panel because that sensitivity adds them. Other standard types stay out.
    n_log = len(client.page_log)
    prom, pinfo = client.promiscuity_panel(mol_ids, pchembl_min=P_MIN, batch=10, max_per_value=8000)
    trunc_pages = [p for p in client.page_log[n_log:] if p.get("truncated")]
    print("promiscuity", pinfo["n_measured"], "zero", pinfo["n_zero"],
          "unknown", pinfo["n_unknown_to_chembl"], "unresolved", pinfo["n_unresolved"],
          "trunc_pages", len(trunc_pages), "elapsed", round(time.time() - t0, 1), flush=True)

    def scenario(rowset, threshold, alert, use_prom, min_size, generic=False):
        mols, n_fail, n_multi = molecules_from(rowset, prom, generic)
        sc = summarise(mols, threshold, alert, use_prom, min_size)
        sc["n_parse_failures"] = n_fail
        sc["n_multi_id_smiles_events"] = n_multi
        return sc

    primary = scenario(primary_rows, PROM_PRIMARY, "pains", True, MIN_SIZE, False)
    print("primary rho", None if not primary["rho_boot"] else primary["rho_boot"]["estimate"],
          "below", primary["below"], "inter", primary["n_intersection"],
          "share", primary["share_point"], flush=True)

    ki_rows, _ = usable_rows(rows, PRIMARY_TYPES + ("Ki",))
    conf_rows, _ = usable_rows(rows, PRIMARY_TYPES, min_confidence=8)
    tc_rows, _ = usable_rows(rows, PRIMARY_TYPES, organism="tcruzi")
    le_rows, _ = usable_rows(rows, PRIMARY_TYPES, organism="leish")
    docs = Counter(r["document"] for r in primary_rows)
    largest_doc, largest_n = docs.most_common(1)[0]
    drop_rows, _ = usable_rows(rows, PRIMARY_TYPES, drop_document=largest_doc)

    scenarios = [
        (S_PROM10, scenario(primary_rows, 10, "pains", True, MIN_SIZE)),
        (S_PROM3, scenario(primary_rows, 3, "pains", True, MIN_SIZE)),
        (S_BRENK, scenario(primary_rows, PROM_PRIMARY, "brenk", True, MIN_SIZE)),
        (S_PAINS, scenario(primary_rows, PROM_PRIMARY, "pains", False, MIN_SIZE)),
        (S_PROM, scenario(primary_rows, PROM_PRIMARY, None, True, MIN_SIZE)),
        (S_SIZE5, scenario(primary_rows, PROM_PRIMARY, "pains", True, 5)),
        (S_CONF, scenario(conf_rows, PROM_PRIMARY, "pains", True, MIN_SIZE)),
        (S_TC, scenario(tc_rows, PROM_PRIMARY, "pains", True, MIN_SIZE)),
        (S_LEISH, scenario(le_rows, PROM_PRIMARY, "pains", True, MIN_SIZE)),
        (S_DOC, scenario(drop_rows, PROM_PRIMARY, "pains", True, MIN_SIZE)),
        (S_KI, scenario(ki_rows, PROM_PRIMARY, "pains", True, MIN_SIZE)),
        (S_GENERIC, scenario(primary_rows, PROM_PRIMARY, "pains", True, MIN_SIZE, generic=True)),
    ]

    conf_hist = Counter(str(r["confidence"]) for r in primary_rows)
    assay_hist = Counter(str(r["assay_type"]) for r in primary_rows)
    std_hist = Counter(str(r["standard_type"]) for r in rows)

    forest = forest_rows([("Primary", primary)] + [(n.split(",")[0][:42], sc) for n, sc in scenarios])
    figures = make_figures(out, primary, forest)

    rho_f = finding_from_boot(
        "Spearman rank correlation of scaffold median pChEMBL before versus after removing "
        "PAINS-flagged or promiscuous molecules, for Trypanosoma cruzi or Leishmania scaffolds "
        "that keep at least 3 molecules",
        primary["rho_boot"], "spearman rho", primary["n_intersection"])
    delta_f = finding_from_boot(
        "Change in median scaffold pChEMBL after the PAINS and promiscuity filter, on the same "
        "intersection of Trypanosoma cruzi or Leishmania scaffolds",
        primary["delta_boot"], "pChEMBL", primary["n_intersection"])
    share_f = finding_from_boot(
        "Share of the top-20 scaffold potency advantage that disappears after the PAINS and "
        "promiscuity filter, resampling qualifying Trypanosoma cruzi or Leishmania scaffolds",
        primary["share_boot"], "share of advantage", primary["n_qualifying"])
    findings = [f for f in (rho_f, delta_f, share_f) if f]

    decision_met = bool(primary["below"] and rho_f)
    entirely_above = bool(rho_f and primary["rho_boot"]["ci"][0] > BAR)
    share_includes_zero = False
    if primary["share_boot"] and primary["share_boot"].get("ci_text"):
        slo, shi = primary["share_boot"]["ci"]
        share_includes_zero = slo <= 0.0 <= shi
    status_s = "completed" if rho_f and delta_f and share_f else "inconclusive"

    sensitivity = []
    for name, sc in scenarios:
        sensitivity.append({"what": name, "result": rho_result_sentence(sc), "holds": bool(sc["below"])})

    # PubChem is appended after a checkpoint so a killed run still leaves a valid brief.
    prereg = json.loads((out / "prereg.json").read_text())
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    prov = client.provenance()

    def pack(pubchem_entry, pubchem_info, confidence, limitations):
        cohort = {
            "chembl_version": status.get("chembl_db_version"),
            "chembl_release_date": status.get("chembl_release_date"),
            "n_activity_rows_all_types": len(rows),
            "n_activity_rows_primary": len(primary_rows),
            "n_rows_confidence_ge_8": len(conf_rows),
            "n_smiles_primary": primary["n_molecules"],
            "n_parse_failures": primary["n_parse_failures"],
            "n_acyclic": primary["n_acyclic"],
            "n_scaffolds_any_size": primary["n_scaffolds"],
            "n_qualifying": primary["n_qualifying"],
            "n_intersection": primary["n_intersection"],
            "n_molecules_qualifying": primary["n_molecules_qualifying"],
            "n_lost": primary["n_lost"],
            "n_top_empty": primary["n_top_empty"],
            "n_top_below_min": primary["n_top_below_min"],
            "bucket_counts": primary["bucket_counts"],
            "per_organism_activity_rows_pchembl_ge_6": per_org,
            "assay_infos": infos,
            "confidence_histogram": {k: int(v) for k, v in conf_hist.items()},
            "assay_type_histogram": {k: int(v) for k, v in assay_hist.items()},
            "standard_type_histogram_all_pulled_rows": {k: int(v) for k, v in std_hist.items()},
            "dropped_primary": dropped_primary,
            "largest_document": largest_doc,
            "largest_document_rows": int(largest_n),
            "n_documents_primary": len(docs),
            "promiscuity": {
                "n_requested": int(pinfo["n_requested"]),
                "n_measured": int(pinfo["n_measured"]),
                "n_zero": int(pinfo["n_zero"]),
                "n_unknown_to_chembl": int(pinfo["n_unknown_to_chembl"]),
                "n_unresolved": int(pinfo["n_unresolved"]),
                "n_activities": int(pinfo.get("n_activities") or 0),
                "n_truncated_pages": len(trunc_pages),
                "pchembl_min": P_MIN,
            },
            "pubchem": {k: v for k, v in (pubchem_info or {}).items() if k != "attempts"},
            "top20": [{
                "rank": i + 1,
                "n": s["n"],
                "n_clean": s["n_clean"],
                "score_before": s["score"],
                "score_after": s["score_clean"],
                "n_docs": s["n_docs"],
            } for i, s in enumerate(sorted(primary["top"], key=lambda s: (-s["score"], s["id"])))],
        }
        result = {
            "slug": "scaffold-promiscuity-confound",
            "question": ("Among scaffolds that look potent against Trypanosoma cruzi or Leishmania, "
                         "what share of their apparent advantage disappears once promiscuous compounds "
                         "and PAINS-flagged structures are removed, and does the ranking of the top "
                         "scaffolds survive?"),
            "status": status_s,
            "key_findings": findings,
            "decision": {"rule": "Spearman 95% CI lies entirely below 0.9", "met": decision_met,
                         "entirely_above_bar": entirely_above,
                         "share_ci_includes_zero": share_includes_zero,
                         "bar": BAR,
                         "rho": None if not rho_f else rho_f["value"],
                         "ci": None if not rho_f else rho_f["ci"]},
            "data": {
                "sources": [
                    {"name": "ChEMBL assay and activity endpoints",
                     "query": "assay_organism in the seven pre-registered species; activities with pChEMBL >= 6 joined by assay_chembl_id",
                     "n_records": len(rows),
                     "retrieved_at": prov.get("last_retrieved") or now},
                    {"name": "ChEMBL activity endpoint, promiscuity panel",
                     "query": "molecule_chembl_id__in panel, pchembl_value >= 6",
                     "n_records": int(pinfo.get("n_activities") or 0),
                     "retrieved_at": prov.get("last_retrieved") or now},
                ],
                "n_records_analysed": int(primary["n_molecules_qualifying"]),
                "datasets": [
                    {"key": "chembl",
                     "title": "ChEMBL bioactivity database",
                     "url": "https://www.ebi.ac.uk/chembl/api/data",
                     "version": f"{status.get('chembl_db_version')} released {status.get('chembl_release_date')}",
                     "doi_display": None,
                     "n_records": len(rows)},
                    {"key": "rdkit-pains",
                     "title": "RDKit FilterCatalog PAINS",
                     "url": "https://www.rdkit.org",
                     "version": "FilterCatalogs.PAINS",
                     "doi_display": "10.1021/jm901137j",
                     "n_records": int(sum(1 for m in primary["qual"] for x in m["members"] if x["pains"]))},
                    {"key": "rdkit-brenk",
                     "title": "RDKit FilterCatalog BRENK",
                     "url": "https://www.rdkit.org",
                     "version": "FilterCatalogs.BRENK",
                     "doi_display": "10.1002/cmdc.200700139",
                     "n_records": int(sum(1 for m in primary["qual"] for x in m["members"] if x["brenk"]))},
                    {"key": "pubchem",
                     "title": "PubChem PUG-REST bioassay summary",
                     "url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug",
                     "version": "PUG-REST",
                     "doi_display": None,
                     "n_records": int((pubchem_info or {}).get("n") or 0)},
                ],
                "provenance": {"chembl": prov},
            },
            "sensitivity": sensitivity + [pubchem_entry],
            "limitations": limitations,
            "confidence": confidence,
            "figures": [{"file": f, "caption": cap} for f, cap in figures],
            "countries": ["all LATAM"],
            "related_work": [],
            "capability_gaps": [
                "ChEMBL promiscuity_panel counts published targets and has no tested-but-inactive denominator; PubChem supplies that only for compounds that were in a deposited library.",
                "lib.bio.pubchem has no SMILES-to-CID method, so CID resolution is one PUG-REST GET per molecule and was capped.",
                "Protein-family collapse of the promiscuity count was not run; related targets are counted separately.",
            ],
            "preregistered": True,
            "exploratory": False,
            "runtime_s": round(time.time() - t0, 1),
            "model": "cursor-composer",
            "parameters": {"rank_bar": BAR, "promiscuity_targets": PROM_PRIMARY, "pchembl_min": P_MIN,
                           "min_scaffold_size": MIN_SIZE, "top_k": TOP_K, "n_boot": N_BOOT, "seed": SEED,
                           "pubchem_attempt_cap": ATTEMPT_CAP, "pubchem_measured_cap": MEASURED_CAP,
                           "min_intersection": MIN_INTER},
            "cohort": cohort,
            "prereg_hypothesis": prereg["hypothesis"],
            "forest": forest,
        }
        if pubchem_info and pubchem_info.get("pubchem_provenance"):
            result["data"]["provenance"]["pubchem"] = pubchem_info["pubchem_provenance"]
            result["data"]["sources"].append({
                "name": "PubChem PUG-REST compound and assay summary",
                "query": "SMILES to CID, then assay hit rate for a seeded sample of promiscuous and single-target molecules",
                "n_records": int(pubchem_info.get("n") or len(pubchem_info.get("promiscuous") or [])
                                 + len(pubchem_info.get("single_target") or [])),
                "retrieved_at": (pubchem_info["pubchem_provenance"].get("last_retrieved") or now),
            })
        return result

    # Related work before the checkpoint so a killed run still cites papers.
    chosen, _all_works = related()
    limitations = [
        "ChEMBL stores published measurements. Rows below pChEMBL 6 were not pulled, so the potency distribution is truncated by the pre-registered floor and by the absence of negatives.",
        "A promiscuity count is a count of distinct ChEMBL targets with a published pChEMBL >= 6. It is not a count of targets the molecule was tested against and failed. Related targets in one family are not collapsed.",
        "Whole-organism phenotypic assays are kept in the primary set. Their confidence_score is often 1 because no molecular target was assigned. Filtering at confidence_score >= 8 is a sensitivity, and it answers a target-assigned question rather than the phenotypic one.",
        "Molecules inside a scaffold often share a document. The bootstrap resamples scaffolds, which respects that a scaffold is one shortlist entry, and it does not remove the fact that one paper can still create several scaffolds.",
        f"The single largest primary document is {largest_doc} with {int(largest_n)} IC50 or EC50 rows. Dropping it is a pre-registered sensitivity.",
        "PAINS alerts were derived from an AlphaScreen panel. Applying them to whole-cell Trypanosoma and Leishmania assays is an extrapolation. Brenk is the pre-registered alternative alert set.",
        "An unmeasured promiscuity status removes the molecule from every filter that uses the promiscuity rule. Those removals are unclassified, not evidence of promiscuity.",
        "Ki is excluded from the primary median because a Ki and an IC50 are different measurements. The pre-registered sensitivity puts Ki back in.",
        "The analysis is not country-specific. all LATAM is the scope sentinel, not a sample of national laboratories.",
        "The top-20 cutoff, the size minimum of 3, and the rank bar of 0.9 are pre-registered choices. A different shortlist length would be a different estimand.",
    ]
    if trunc_pages:
        limitations.append(
            f"{len(trunc_pages)} promiscuity activity pages hit their record cap, so some target counts are lower bounds. A lower bound already at or above the threshold still counts as promiscuous. A lower bound below the threshold can hide a promiscuous molecule.")
    limitations.append(
        "Spearman rho is computed only on scaffolds that still have at least 3 molecules after the filter. "
        "Scaffolds that shrink below that minimum leave the correlation, so a high rho does not by itself "
        "say the top of the shortlist was untouched. The advantage share is the estimand that keeps the "
        "original top 20, including scaffolds that empty.")

    pub_placeholder = {
        "what": S_PUBCHEM,
        "result": ("PubChem assay hit-rate contrast is not in this checkpoint. "
                   "The requests had not been run, so the difference is not estimable and the null of 0 is not tested."),
        "holds": False,
    }
    # Confidence is capped at 0.5 because the primary denominator is published actives.
    n_fail_local = sum(1 for s in sensitivity if not s["holds"]) + 1  # placeholder fails
    confidence = 0.34 if (not decision_met or n_fail_local * 2 > (len(sensitivity) + 1)) else 0.46
    result = pack(pub_placeholder, None, confidence, limitations)
    result["related_work"] = chosen
    if len(chosen) < 3:
        result["status"] = "inconclusive"
        limitations.append("Fewer than three OpenAlex works with a DOI were returned, so the brief cannot be completed on citations.")
        result["limitations"] = limitations
    emit(out, result)
    print("checkpoint written", round(time.time() - t0, 1), flush=True)

    pub = pubchem_contrast(primary)
    print("pubchem", pub.get("result", "")[:400], "elapsed", round(time.time() - t0, 1), flush=True)
    if pub.get("estimable"):
        limitations.append(
            f"In the PubChem sample the single-target class has median assay denominator "
            f"{pub['median_denominator_single']} and the promiscuous class "
            f"{pub['median_denominator_promiscuous']}. A hit rate of 1 on a denominator of 1 or 2 "
            f"is not a selectivity measurement. The unweighted mean gives those molecules the same "
            f"weight as a compound with hundreds of assays, so this contrast does not corroborate "
            f"the ChEMBL target counts.")
    pub_entry = {"what": S_PUBCHEM, "result": pub["result"], "holds": bool(pub["holds"])}
    n_fail = sum(1 for s in sensitivity if not s["holds"]) + (0 if pub_entry["holds"] else 1)
    n_sens = len(sensitivity) + 1
    if status_s != "completed":
        confidence = 0.3
    elif not decision_met:
        # The collapse rule is rejected, but there is still no inactive denominator in ChEMBL
        # and the PubChem sample is small, so confidence stays at or below 0.5.
        confidence = 0.42
    elif n_fail * 2 > n_sens:
        confidence = 0.34
    elif pub_entry["holds"]:
        confidence = 0.5
    else:
        confidence = 0.42
    result = pack(pub_entry, pub, confidence, limitations)
    result["related_work"] = chosen
    result["runtime_s"] = round(time.time() - t0, 1)
    if pub.get("pubchem_provenance"):
        # retrieved_at for the pubchem source is inside pack
        pass
    errs = emit(out, result)
    if errs:
        raise SystemExit(1)
    print("done", result["decision"], "confidence", confidence, "runtime", result["runtime_s"], flush=True)


if __name__ == "__main__":
    main()
