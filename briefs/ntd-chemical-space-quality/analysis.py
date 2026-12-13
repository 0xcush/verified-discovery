#!/usr/bin/env python3
"""Is published antiparasitic chemistry drug-like, or assay-artefact chemistry?

Pre-registered in briefs/ntd-chemical-space-quality/prereg.json. Revision after review:
the primary decision rule is unchanged; deposit exclusions, the descriptor permutation,
aromatic ring count, and the figure titles below were not in that plan and are labelled
as such. Run from the repo root:

    .venv/bin/python briefs/ntd-chemical-space-quality/analysis.py --out briefs/ntd-chemical-space-quality
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, "lib")

import numpy as np
from scipy.stats import rankdata

from bio.chembl import ChEMBL
from bio.lit import EuropePMC
from biotech import chem, stats
from latam import plot
from latam.brief import validate_result
from latam.capsule import capsule

SEED = 20261016
PCHEMBL_MIN = 6.0
PCHEMBL_STRICT = 7.0
PROMISCUITY_TARGETS = 10
PROMISCUITY_SUBSAMPLE = 200
POTENCY_BANDS = [(6.0, 7.0), (7.0, 8.0), (8.0, 9.0), (9.0, None)]
DIVERSITY_SUBSAMPLE = 1200
MW_LO, MW_HI = 150.0, 700.0
N_BOOT = 5000
N_BOOT_DELTA = 2000
N_PERM = 10000
CLIFFS_SMALL = 0.147          # pre-registered "small" Cliff's delta gate
SERIES_MIN = 10               # scaffold size counted as a series, not a singleton
GAP_RATIO_MIN = 2.0           # a dominant-tail cut requires at least a doubling between adjacent ranks
TCRUZI = "Trypanosoma cruzi"
LEISH = "Leishmania spp."
ORGANISMS = [TCRUZI, "Leishmania donovani", "Leishmania infantum", "Leishmania major",
             "Leishmania amazonensis", "Leishmania braziliensis", "Leishmania mexicana"]
DESCRIPTORS = [("mw", "molecular weight (Da)"), ("clogp", "cLogP"), ("tpsa", "TPSA (A^2)"),
               ("fraction_csp3", "fraction sp3 carbon"), ("qed", "QED"),
               ("aromatic_rings", "aromatic ring count")]
# Calibration after review: the primary interval includes 0 and the Brenk sign disagrees.
CONFIDENCE = 0.48

NTD, DRUG = "ntd_active", "approved_drug"


def pct(x):
    return 100.0 * float(x)


# A bootstrap row is one small integer so a resample can be counted in C: bit 1 = active, bit 0 = alert.
CODE = {(True, True): 3, (True, False): 2, (False, True): 1, (False, False): 0}


def _rates(codes):
    cnt = Counter(codes)
    n_ntd, n_drug = cnt[3] + cnt[2], cnt[1] + cnt[0]
    if not n_ntd or not n_drug:
        raise ZeroDivisionError("empty group in resample")
    return pct(cnt[3] / n_ntd), pct(cnt[1] / n_drug)


def diff_codes(codes):
    a, b = _rates(codes)
    return a - b


def ratio_codes(codes):
    a, b = _rates(codes)
    if b == 0:
        raise ZeroDivisionError("comparator rate is zero in resample")
    return a / b


def mean_pct(codes):
    if not codes:
        raise ZeroDivisionError("empty resample")
    return pct(sum(codes) / len(codes))


def flag_rate(mols, flag):
    if not mols:
        raise ZeroDivisionError("empty molecule set")
    return pct(sum(1 for m in mols if m[flag]) / len(mols))


def flag_count(mols, flag):
    return int(sum(1 for m in mols if m[flag]))


def delta_rows(rows):
    """Cliff's delta from (is_active, value) rows, via mid-ranks, so it can be bootstrapped."""
    a = [v for g, v in rows if g]
    b = [v for g, v in rows if not g]
    if not a or not b:
        raise ZeroDivisionError("empty group in resample")
    ranks = rankdata(np.concatenate([a, b]))
    u_a = float(ranks[:len(a)].sum()) - len(a) * (len(a) + 1) / 2
    return 2.0 * u_a / (len(a) * len(b)) - 1.0


def alert_rows(mols, flag):
    return [CODE[(m["group"] == NTD, bool(m[flag]))] for m in mols]


def boot_stat(mols, flag, stat_fn, n_boot=N_BOOT):
    rows = alert_rows(mols, flag)
    return stats.bootstrap_ci(rows, stat_fn, n_boot=n_boot, seed=SEED,
                              cluster=[m["cluster"] for m in mols])


def boot_diff(mols, flag, n_boot=N_BOOT):
    return boot_stat(mols, flag, diff_codes, n_boot=n_boot)


def boot_rate(mols, flag, n_boot=N_BOOT):
    rows = [1 if m[flag] else 0 for m in mols]
    return stats.bootstrap_ci(rows, mean_pct, n_boot=n_boot, seed=SEED,
                              cluster=[m["cluster"] for m in mols])


def where_interval(ci):
    if ci[0] > 0:
        return "lies entirely above 0"
    if ci[1] < 0:
        return "lies entirely below 0"
    return "includes 0"


def sign_phrase(a, b):
    prod = a * b
    if prod > 0:
        return "the same sign as"
    if prod < 0:
        return "the opposite sign from"
    return "not a same-sign contrast with"


def pp_sentence(boot):
    return (f"{boot['estimate']:.2f} pp (95% CI [{boot['ci'][0]:.2f}, {boot['ci'][1]:.2f}], "
            f"interval {where_interval(boot['ci'])})")


def holds_same_sign_as(boot, reference):
    """CI excludes 0 and sits on the same side as the reference estimate."""
    if boot["ci"][0] > 0:
        side = 1
    elif boot["ci"][1] < 0:
        side = -1
    else:
        side = 0
    ref = 1 if reference > 0 else (-1 if reference < 0 else 0)
    return bool(side != 0 and side == ref)


def both_exclude_and_share_sign(boot_a, boot_b):
    def side(boot):
        if boot["ci"][0] > 0:
            return 1
        if boot["ci"][1] < 0:
            return -1
        return 0
    sa, sb = side(boot_a), side(boot_b)
    return bool(sa != 0 and sa == sb)


def pack(est, ci, n, unit, method, claim, effect=None):
    kf = {"claim": claim, "value": round(float(est), 4), "unit": unit,
          "ci": f"[{round(float(ci[0]), 4)}, {round(float(ci[1]), 4)}] 95%",
          "n": int(n), "method": method}
    if effect is not None:
        kf["effect_size"] = effect
    return kf


def boot_method(boot, n_boot, what):
    n_valid = boot.get("n_valid")
    n_units = boot.get("n_clusters")
    extra = f", {n_valid} of {n_boot} resamples finite" if n_valid is not None else ""
    units = f", {n_units} blocks" if n_units is not None else ""
    return (f"{what}; percentile bootstrap, {n_boot} resamples, seed {SEED}{units}{extra}")


def make_catalog(name):
    from rdkit.Chem import FilterCatalog
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(getattr(FilterCatalog.FilterCatalogParams.FilterCatalogs, name))
    cat = FilterCatalog.FilterCatalog(params)
    return cat, int(cat.GetNumEntries())


def parent_clogp(smiles, n_fragments, clogp):
    """Crippen cLogP of the largest fragment. The primary descriptors keep every fragment."""
    if n_fragments <= 1:
        return float(clogp), False
    from rdkit import Chem
    from rdkit.Chem import Crippen
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return float(clogp), True
    try:
        frags = Chem.GetMolFrags(m, asMols=True, sanitizeFrags=True)
    except (ValueError, RuntimeError):
        return float(clogp), True
    if not frags:
        return float(clogp), True
    parent = max(frags, key=lambda mol: mol.GetNumHeavyAtoms())
    try:
        return float(Crippen.MolLogP(parent)), False
    except (ValueError, RuntimeError):
        return float(clogp), True


def short_assay(desc):
    """Assay name only. Procedure text that follows the name is not stored."""
    text = " ".join((desc or "").split())
    if not text:
        return ""
    head = text.split(". ")[0]
    for marker in (" cells were ", " seeded ", " flask", " per well", " DMEM", " Assay plates"):
        k = head.lower().find(marker.lower())
        if k > 20:
            head = head[:k].rstrip(" ,;:")
            break
    return head[:200]


def dominant_tail(size_by_cluster, min_ratio=GAP_RATIO_MIN):
    """Clusters on the large side of the single biggest multiplicative gap in the size ranking.

    Ties in the ratio keep the cut that drops fewer clusters. A gap smaller than `min_ratio`
    is not treated as a dominant tail.
    """
    ranked = sorted(size_by_cluster.items(), key=lambda kv: (-kv[1], kv[0]))
    info = {"min_ratio": float(min_ratio), "applied": False, "ranked_top": [
        {"cluster": cid, "n_molecules": int(n)} for cid, n in ranked[:8]]}
    if len(ranked) < 2:
        return [], info
    sizes = [n for _, n in ranked]
    best_i = max(range(len(sizes) - 1), key=lambda i: (sizes[i] / sizes[i + 1], -i))
    ratio = sizes[best_i] / sizes[best_i + 1]
    info.update({"ratio": float(ratio), "left_n": int(sizes[best_i]),
                 "right_n": int(sizes[best_i + 1]), "n_clusters_on_large_side": int(best_i + 1)})
    if ratio < min_ratio:
        return [], info
    large = [cid for cid, _ in ranked[:best_i + 1]]
    info["applied"] = True
    info["threshold_n"] = int(sizes[best_i])
    return large, info


def clustered_cliffs_p(values, clusters, active_mask, n_perm, seed):
    """Two-sided permutation of Cliff's delta that moves whole clusters, not rows.

    Each active document and each approved-drug molecule is one cluster. A permutation
    reassigns the active label to the same number of clusters. Ranks are computed once
    on the pooled values, which is valid because a label permutation does not change
    the multiset. p uses the (r+1)/(n_perm+1) correction.
    """
    values = np.asarray(values, dtype=float)
    active_mask = np.asarray(active_mask, dtype=bool)
    clusters = np.asarray(clusters)
    if not (len(values) == len(clusters) == len(active_mask)):
        raise ValueError("clustered permutation: length mismatch")
    uniq, inv = np.unique(clusters, return_inverse=True)
    counts = np.bincount(inv)
    active_n = np.bincount(inv, weights=active_mask.astype(float))
    if np.any((active_n > 0) & (active_n < counts)):
        raise RuntimeError("a cluster contains both groups; prefix the labels")
    is_act = active_n > 0
    n_act_cl = int(is_act.sum())
    n_tot = int(len(values))
    ranks = rankdata(values)
    rank_sum = np.bincount(inv, weights=ranks)

    def delta_from(pick):
        na = int(counts[pick].sum())
        nb = n_tot - na
        if na == 0 or nb == 0:
            raise ZeroDivisionError("empty group in permutation")
        ua = float(rank_sum[pick].sum()) - na * (na + 1) / 2.0
        return 2.0 * ua / (na * nb) - 1.0

    observed = delta_from(np.flatnonzero(is_act))
    rng = np.random.default_rng(seed)
    exceed = 0
    n_ok = 0
    for _ in range(n_perm):
        pick = rng.choice(len(uniq), n_act_cl, replace=False)
        try:
            draw = delta_from(pick)
        except ZeroDivisionError:
            continue
        n_ok += 1
        if abs(draw) >= abs(observed) - 1e-12:
            exceed += 1
    return {"estimate": float(observed), "p_value": float((exceed + 1) / (n_perm + 1)),
            "n_perm": int(n_perm), "n_valid": int(n_ok), "n_clusters": int(len(uniq)),
            "n_active_clusters": n_act_cl,
            "method": (f"document-clustered permutation of Cliff's delta, {n_perm} permutations, "
                       f"seed {seed}, (r+1)/(n+1) p-value")}


def align_scaffolds(mols):
    """Library scaffold grouping, plus one scaffold string per molecule in the same order."""
    smiles = [m["std_smiles"] for m in mols]
    sc = chem.scaffold_clusters(smiles)
    smi_to = {}
    for core, members in sc["clusters"].items():
        for smi in members:
            smi_to[smi] = core
    for smi in sc["acyclic"]:
        smi_to[smi] = ""
    aligned = []
    for smi in smiles:
        if smi not in smi_to:
            raise RuntimeError("scaffold map missed a standardised SMILES")
        aligned.append(smi_to[smi])
    ranked = sorted(sc["clusters"].items(), key=lambda kv: (-len(kv[1]), kv[0]))
    from rdkit import Chem
    benzene = Chem.MolToSmiles(Chem.MolFromSmiles("c1ccccc1"))
    top = [{"smiles": core, "n_molecules": int(len(members)),
            "name": "benzene" if core == benzene else None}
           for core, members in ranked[:3]]
    n_series = int(sum(1 for members in sc["clusters"].values() if len(members) >= SERIES_MIN))
    n_mols_series = int(sum(len(members) for members in sc["clusters"].values() if len(members) >= SERIES_MIN))
    n_with_scaffold = int(sum(len(members) for members in sc["clusters"].values()))
    return {"scaffold_clusters": sc, "aligned": aligned, "top": top, "n_series": n_series,
            "n_molecules_in_series": n_mols_series, "n_with_scaffold": n_with_scaffold,
            "benzene_smiles": benzene}


def singleton_diff(sample):
    def frac(tag):
        cnt = Counter(s for g, s in sample if g == tag and s)
        if not cnt:
            raise ZeroDivisionError("no scaffolds in resample")
        return sum(1 for v in cnt.values() if v == 1) / len(cnt)
    return pct(frac("A") - frac("D"))


def series_diff(sample):
    def frac(tag):
        sc = [s for g, s in sample if g == tag and s]
        if not sc:
            raise ZeroDivisionError("no scaffolds in resample")
        cnt = Counter(sc)
        return sum(1 for s in sc if cnt[s] >= SERIES_MIN) / len(sc)
    return pct(frac("A") - frac("D"))


def activities_for(c, org, lo):
    """pChEMBL >= lo for one organism. On HTTP 500 past a deep offset, disjoint potency bands are used."""
    try:
        return c.activities(target_organism=org, pchembl_value__gte=lo, max_records=20000)
    except RuntimeError:
        out = []
        for band_lo, band_hi in POTENCY_BANDS:
            if band_hi is not None and band_hi <= lo:
                continue
            kw = {} if band_hi is None else {"pchembl_value__lt": band_hi}
            out += c.activities(target_organism=org, pchembl_value__gte=max(band_lo, lo),
                                max_records=20000, **kw)
        return out


def pull_ntd(c, pchembl_min=PCHEMBL_MIN):
    rows, per_org = [], {}
    dropped = Counter()
    std_types = Counter()
    n_null_journal = 0
    for org in ORGANISMS:
        acts = activities_for(c, org, pchembl_min)
        per_org[org] = len(acts)
        for a in acts:
            std_types[a.get("standard_type") or "missing"] += 1
            if not a.get("document_journal"):
                n_null_journal += 1
            if not a.get("molecule_chembl_id"):
                dropped["no_molecule_id"] += 1
                continue
            if not a.get("canonical_smiles"):
                dropped["no_smiles"] += 1
                continue
            try:
                p = float(a.get("pchembl_value"))
            except (TypeError, ValueError):
                dropped["bad_pchembl"] += 1
                continue
            rows.append({"mol": a["molecule_chembl_id"], "smiles": a["canonical_smiles"], "pchembl": p,
                         "assay_type": a.get("assay_type"), "bao_label": a.get("bao_label"),
                         "doc": a.get("document_chembl_id") or "no_document",
                         "target": a.get("target_chembl_id"), "organism": org,
                         "target_name": a.get("target_pref_name"),
                         "standard_type": a.get("standard_type"),
                         "journal": a.get("document_journal"),
                         "year": a.get("document_year"),
                         "assay_description": a.get("assay_description") or ""})
    meta = {"dropped": {k: int(v) for k, v in dropped.items()},
            "n_dropped": int(sum(dropped.values())),
            "standard_type": {k: int(v) for k, v in std_types.items()},
            "n_null_journal": int(n_null_journal),
            "n_raw": int(sum(per_org.values()))}
    return rows, per_org, meta


def collapse(rows):
    """One record per molecule: max potency, lexicographically earliest document as the cluster label."""
    by_mol = defaultdict(list)
    for r in rows:
        by_mol[r["mol"]].append(r)
    out = {}
    for mol, rs in by_mol.items():
        orgs = {r["organism"] for r in rs}
        if orgs == {TCRUZI}:
            organism_group = TCRUZI
        elif TCRUZI not in orgs:
            organism_group = LEISH
        else:
            organism_group = "both"
        out[mol] = {
            "mol": mol,
            "smiles": sorted({r["smiles"] for r in rs})[0],
            "pchembl_max": max(r["pchembl"] for r in rs),
            "cluster": "doc:" + sorted({r["doc"] for r in rs})[0],
            "assay_types": {r["assay_type"] for r in rs if r["assay_type"]},
            "organism_group": organism_group,
            "n_rows": len(rs),
        }
    return out


def annotate(records, group, brenk_cat):
    """Descriptors and alerts. Salts are not stripped. Parse failures are returned, not dropped silently."""
    from rdkit import Chem
    ok, failed = [], []
    n_parent_failed = 0
    for rec in records:
        std = chem.standardize(rec["smiles"])
        if not std["ok"]:
            failed.append({"mol": rec["mol"], "reason": std["reason"]})
            continue
        d = chem.descriptors(std["smiles"])
        pa = chem.pains_flags(std["smiles"])
        if not d.get("ok") or not pa.get("ok"):
            failed.append({"mol": rec["mol"], "reason": d.get("reason") or pa.get("reason")})
            continue
        m = Chem.MolFromSmiles(std["smiles"])
        n_frag = int(std.get("n_fragments") or 1)
        parent, parent_failed = parent_clogp(std["smiles"], n_frag, d["clogp"])
        n_parent_failed += int(parent_failed)
        out = dict(rec)
        out.update({"group": group, "std_smiles": std["smiles"], "pains": bool(pa["flagged"]),
                    "n_pains": int(pa["n_alerts"]), "pains_names": pa["alerts"],
                    "brenk": bool(brenk_cat.HasMatch(m)),
                    "lipinski": int(chem.lipinski_violations(std["smiles"])["violations"]),
                    "n_fragments": n_frag, "clogp_parent": parent})
        out.update({k: d[k] for k, _ in DESCRIPTORS})
        out["heavy_atoms"] = d["heavy_atoms"]
        ok.append(out)
    return ok, failed, n_parent_failed


def modal_assays(rows):
    by_doc = defaultdict(list)
    for r in rows:
        by_doc[r["doc"]].append(r["assay_description"])
    out = {}
    for doc, descs in by_doc.items():
        label, n = sorted(Counter(descs).items(), key=lambda kv: (-kv[1], kv[0]))[0]
        out[doc] = {"label": short_assay(label), "n_rows_with_label": int(n), "n_rows": int(len(descs))}
    return out


def fetch_document(c, doc_id):
    if not doc_id or doc_id == "no_document":
        return {}
    try:
        body = c.c.get(f"document/{doc_id}.json") or {}
    except RuntimeError:
        return {}
    return {"document_chembl_id": doc_id,
            "title": body.get("title"),
            "doc_type": body.get("doc_type"),
            "journal": body.get("journal"),
            "year": body.get("year"),
            "doi": body.get("doi"),
            "authors": (body.get("authors") or "")[:160]}


def is_cruzain_qhts(label):
    text = (label or "").lower()
    return ("cruzain" in text) and ("qhts" in text or "promiscu" in text or "pubchem" in text)


def organism_arm(mols, group, drugs):
    subset = [m for m in mols if m["organism_group"] in (group, "both")]
    boot = boot_diff(subset + drugs, "pains")
    return {"n": int(len(subset)), "n_pains": flag_count(subset, "pains"),
            "rate": flag_rate(subset, "pains") if subset else float("nan"),
            "diff": boot["estimate"], "ci": list(boot["ci"]), "boot": boot}


def ci_clears(ci):
    return bool(ci[0] > 0 or ci[1] < 0)


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    out = Path(ap.parse_args().out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    retrieved = datetime.now(timezone.utc).isoformat(timespec="seconds")

    c = ChEMBL()
    epmc = EuropePMC()
    brenk_cat, n_brenk_entries = make_catalog("BRENK")
    _, n_pains_entries = make_catalog("PAINS")

    print("pulling activities", flush=True)
    ntd_rows, per_org, pull_meta = pull_ntd(c, PCHEMBL_MIN)
    n_act_records = pull_meta["n_raw"]
    ntd_recs = collapse(ntd_rows)
    print(f"annotating {len(ntd_recs)} actives", flush=True)
    ntd_mols, ntd_failed, ntd_parent_failed = annotate(list(ntd_recs.values()), NTD, brenk_cat)

    print("pulling approved drugs", flush=True)
    drugs_raw = c.molecules(max_phase=4, max_records=20000)
    drug_recs, n_drug_nostruct = [], 0
    for m in drugs_raw:
        smi = ((m.get("molecule_structures") or {}) or {}).get("canonical_smiles")
        if not smi:
            n_drug_nostruct += 1
            continue
        # Molecule ids and document ids share a CHEMBL prefix. Prefix the block label so a
        # numerical collision cannot glue an active paper to an unrelated drug.
        drug_recs.append({"mol": m["molecule_chembl_id"], "smiles": smi,
                          "cluster": "mol:" + m["molecule_chembl_id"],
                          "molecule_type": m.get("molecule_type")})
    print(f"annotating {len(drug_recs)} drugs", flush=True)
    drug_mols, drug_failed, drug_parent_failed = annotate(drug_recs, DRUG, brenk_cat)

    overlap = sorted({m["mol"] for m in ntd_mols} & {m["mol"] for m in drug_mols})
    all_mols = ntd_mols + drug_mols
    active_mask = [True] * len(ntd_mols) + [False] * len(drug_mols)
    cluster_labels = [m["cluster"] for m in all_mols]

    k_ntd = flag_count(ntd_mols, "pains")
    k_drug = flag_count(drug_mols, "pains")
    w_ntd = stats.wilson_ci(k_ntd, len(ntd_mols), as_percent=True)
    w_drug = stats.wilson_ci(k_drug, len(drug_mols), as_percent=True)
    k_brenk_ntd = flag_count(ntd_mols, "brenk")
    k_brenk_drug = flag_count(drug_mols, "brenk")
    w_brenk_ntd = stats.wilson_ci(k_brenk_ntd, len(ntd_mols), as_percent=True)
    w_brenk_drug = stats.wilson_ci(k_brenk_drug, len(drug_mols), as_percent=True)

    print("primary bootstrap", flush=True)
    primary = boot_diff(all_mols, "pains")
    rate_ntd = boot_rate(ntd_mols, "pains")
    rate_drug = boot_rate(drug_mols, "pains")
    rate_brenk_ntd = boot_rate(ntd_mols, "brenk")
    rate_brenk_drug = boot_rate(drug_mols, "brenk")
    n_clusters_ntd = len({m["cluster"] for m in ntd_mols})
    decision_met = bool(primary["ci"][0] > 0 and primary["ci"][1] > 0)
    ratio_boot = boot_stat(all_mols, "pains", ratio_codes)

    # ---- document concentration (post-hoc; the primary set still includes these clusters) ----
    size_by_cluster = Counter(m["cluster"] for m in ntd_mols)
    pains_by_cluster = Counter(m["cluster"] for m in ntd_mols if m["pains"])
    large_keys, gap_info = dominant_tail(size_by_cluster)
    assays = modal_assays(ntd_rows)
    cruzain_ids = sorted(doc for doc, info in assays.items() if is_cruzain_qhts(info["label"]))
    cruzain_keys = ["doc:" + doc for doc in cruzain_ids if ("doc:" + doc) in size_by_cluster]

    def cluster_row(key):
        doc = key[4:] if key.startswith("doc:") else key
        doc_rec = fetch_document(c, doc)
        assay = assays.get(doc, {})
        n = int(size_by_cluster[key])
        k = int(pains_by_cluster[key])
        return {"cluster": key, "document_chembl_id": doc, "n_molecules": n, "n_pains": k,
                "pains_percent": pct(k / n) if n else float("nan"),
                "modal_assay": assay.get("label"),
                "n_rows_in_document": assay.get("n_rows"),
                **doc_rec}

    print("labelling dominant clusters", flush=True)
    large_rows = [cluster_row(key) for key in large_keys]
    cruzain_rows = [cluster_row(key) for key in cruzain_keys]
    # Top of the ranking, so the gap the cut used is visible next to the next cluster.
    top_rows = [cluster_row(item["cluster"]) for item in gap_info["ranked_top"]]
    n_docs_fetched = len({row["document_chembl_id"] for row in top_rows + cruzain_rows})

    large_mols = [m for m in ntd_mols if m["cluster"] in set(large_keys)]
    outside_mols = [m for m in ntd_mols if m["cluster"] not in set(large_keys)]
    cruzain_set = set(cruzain_keys)
    without_cruzain = [m for m in ntd_mols if m["cluster"] not in cruzain_set]

    def group_counts(mols):
        return {name: int(sum(1 for m in mols if m["organism_group"] == name))
                for name in (TCRUZI, LEISH, "both")}

    # ---- descriptors: clustered interval + clustered permutation of Cliff's delta ----
    print("descriptors", flush=True)
    desc_results = []
    for key, label in DESCRIPTORS:
        a = [m[key] for m in ntd_mols]
        b = [m[key] for m in drug_mols]
        cd = stats.cliffs_delta(a, b)
        rows = [(True, m[key]) for m in ntd_mols] + [(False, m[key]) for m in drug_mols]
        assert abs(delta_rows(rows) - cd["estimate"]) < 1e-9, "rank identity for Cliff's delta broke"
        bci = stats.bootstrap_ci(rows, delta_rows, n_boot=N_BOOT_DELTA, seed=SEED, cluster=cluster_labels)
        perm = clustered_cliffs_p([m[key] for m in all_mols], cluster_labels, active_mask, N_PERM, SEED)
        assert abs(perm["estimate"] - cd["estimate"]) < 1e-6, "clustered permutation point estimate drifted"
        desc_results.append({"key": key, "label": label, "delta": cd["estimate"],
                             "magnitude": cd["magnitude"], "ci": bci["ci"], "boot": bci,
                             "median_ntd": float(np.median(a)), "median_drug": float(np.median(b)),
                             "p_value": perm["p_value"], "p_method": perm["method"],
                             "pre_registered_family": key != "aromatic_rings"})
    # The hypothesis named aromatic ring count and the plan named five other descriptors.
    # One Benjamini-Hochberg family covers all six, which is stricter than the written five.
    bh = stats.benjamini_hochberg([d["p_value"] for d in desc_results])
    for d, adj, rej in zip(desc_results, bh["adjusted"], bh["rejected"]):
        d["p_adjusted"] = float(adj)
        side_matches = ((d["delta"] > 0 and d["ci"][0] > 0) or (d["delta"] < 0 and d["ci"][1] < 0))
        d["called"] = bool(rej and abs(d["delta"]) >= CLIFFS_SMALL and side_matches)
        d["bh_rejected"] = bool(rej)

    # Parent-fragment cLogP. Primary cLogP above is the salted SMILES.
    parent_rows = [(True, m["clogp_parent"]) for m in ntd_mols] + [(False, m["clogp_parent"]) for m in drug_mols]
    parent_point = stats.cliffs_delta([m["clogp_parent"] for m in ntd_mols],
                                      [m["clogp_parent"] for m in drug_mols])
    parent_boot = stats.bootstrap_ci(parent_rows, delta_rows, n_boot=N_BOOT_DELTA, seed=SEED,
                                     cluster=cluster_labels)
    clogp_called = next(d for d in desc_results if d["key"] == "clogp")
    parent_holds = bool(holds_same_sign_as(parent_boot, clogp_called["delta"])
                        and abs(parent_point["estimate"]) >= CLIFFS_SMALL)

    # ---- scaffolds. Diversity rng calls stay in this order so the S3 subsample does not move. ----
    print("scaffolds", flush=True)
    sc_ntd = align_scaffolds(ntd_mols)
    sc_drug = align_scaffolds(drug_mols)
    sub_ntd_idx = rng.choice(len(ntd_mols), DIVERSITY_SUBSAMPLE, replace=False)
    sub_drug_idx = rng.choice(len(drug_mols), DIVERSITY_SUBSAMPLE, replace=False)
    div_ntd = chem.diversity([ntd_mols[i]["std_smiles"] for i in sub_ntd_idx])
    div_drug = chem.diversity([drug_mols[i]["std_smiles"] for i in sub_drug_idx])
    scaff_rows = ([("A", s) for s in sc_ntd["aligned"]] + [("D", s) for s in sc_drug["aligned"]])
    expected_sing = pct(sc_ntd["scaffold_clusters"]["singleton_fraction"]
                        - sc_drug["scaffold_clusters"]["singleton_fraction"])
    if abs(singleton_diff(scaff_rows) - expected_sing) > 1e-6:
        raise RuntimeError("singleton difference does not match the scaffold library")
    # Singleton-scaffold fraction counts distinct scaffolds; document-block bootstrap duplicates
    # molecules and biases the resampled statistic downward (METHODS 3e). Point estimate only.
    sing_point = singleton_diff(scaff_rows)
    series_boot = stats.bootstrap_ci(scaff_rows, series_diff, n_boot=N_BOOT_DELTA, seed=SEED,
                                     cluster=cluster_labels)

    # ---- sensitivity: S1-S5 and T1-T2 are the pre-registered checks ----
    print("sensitivities", flush=True)
    sens = []
    strict_rows = [r for r in ntd_rows if r["pchembl"] >= PCHEMBL_STRICT]
    strict_mols, strict_failed, _ = annotate(list(collapse(strict_rows).values()), NTD, brenk_cat)
    s1 = boot_diff(strict_mols + drug_mols, "pains")
    s1_rate = flag_rate(strict_mols, "pains")
    s1_holds = holds_same_sign_as(s1, primary["estimate"])
    sens.append({"what": (f"S1 potency threshold pChEMBL >= {PCHEMBL_STRICT:g} "
                          f"({len(strict_mols)} molecules). Pre-registered. Holds only if the difference "
                          "interval excludes 0 on the same side as the primary estimate."),
                 "result": (f"PAINS rate {s1_rate:.2f}% among the stricter actives; difference versus "
                            f"approved drugs {pp_sentence(s1)}."),
                 "holds": bool(s1_holds)})

    s2 = {}
    for at, name in (("F", "functional/whole-cell"), ("B", "binding")):
        subset = [m for m in ntd_mols if at in m["assay_types"]]
        b = boot_diff(subset + drug_mols, "pains")
        s2[at] = {"n": len(subset), "rate": flag_rate(subset, "pains"), "name": name, "boot": b,
                  "holds": holds_same_sign_as(b, primary["estimate"])}
    n_assay_both = int(sum(1 for m in ntd_mols if "F" in m["assay_types"] and "B" in m["assay_types"]))
    n_assay_neither = int(sum(1 for m in ntd_mols if "F" not in m["assay_types"] and "B" not in m["assay_types"]))
    s2_holds = bool(s2["F"]["holds"] and s2["B"]["holds"])
    sens.append({"what": ("S2 assay type, pre-registered: functional/whole-cell (assay_type F) and binding "
                          "(assay_type B), each required to exclude 0 on the same side as the primary. "
                          "Molecules with both assay types are in both arms."),
                 "result": (f"functional subset n={s2['F']['n']}, PAINS {s2['F']['rate']:.2f}%, difference "
                            f"{pp_sentence(s2['F']['boot'])}; binding subset n={s2['B']['n']}, PAINS "
                            f"{s2['B']['rate']:.2f}%, difference {pp_sentence(s2['B']['boot'])}. "
                            f"{n_assay_both} molecules carry both assay types and {n_assay_neither} carry neither, "
                            f"so the functional-only count is {s2['F']['n'] - n_assay_both} and the binding-only "
                            f"count is {s2['B']['n'] - n_assay_both}."),
                 "holds": s2_holds})

    pick = rng.choice(len(ntd_mols), min(PROMISCUITY_SUBSAMPLE, len(ntd_mols)), replace=False)
    sub = [ntd_mols[i] for i in pick]
    ids = [m["mol"] for m in sub]
    n_targets_per_mol, n_promisc_unresolved = {}, 0
    for mol in ids:
        try:
            n_targets_per_mol[mol] = int(c.promiscuity(mol, pchembl_min=PCHEMBL_MIN)["n_targets"])
        except RuntimeError:
            n_promisc_unresolved += 1
    promisc = [m for m in sub if n_targets_per_mol.get(m["mol"], 0) > PROMISCUITY_TARGETS]
    clean = [m for m in sub if m["mol"] in n_targets_per_mol
             and n_targets_per_mol[m["mol"]] <= PROMISCUITY_TARGETS]
    s3_rate_sub = flag_rate(sub, "pains")
    s3_rate_clean = flag_rate(clean, "pains") if clean else float("nan")
    s3_w = stats.wilson_ci(flag_count(clean, "pains"), len(clean), as_percent=True) if clean else None
    s3_k_clean = flag_count(clean, "pains") if clean else 0
    s3 = boot_diff(clean + drug_mols, "pains") if clean else None
    s3_holds = bool(clean) and bool(s3_rate_clean > w_drug["estimate"])
    s3_wilson = (f"Wilson interval on the remainder [{s3_w['ci'][0]:.2f}, {s3_w['ci'][1]:.2f}]"
                 if s3_w else "no Wilson interval")
    s3_diff_txt = pp_sentence(s3) if s3 else "not computed"
    sens.append({"what": (f"S3 promiscuity exclusion, pre-registered, on a seeded subsample of {len(sub)} actives: "
                          f"drop compounds active at pChEMBL >= {PCHEMBL_MIN:g} against more than "
                          f"{PROMISCUITY_TARGETS} distinct ChEMBL targets. The pre-registered rule compares "
                          "the point rate of the remainder with the approved-drug point rate. The clustered "
                          "difference interval is reported with it and does not define the flag."),
                 "result": (f"{len(promisc)} of {len(sub)} subsampled actives exceed the target-count cut; "
                            f"{n_promisc_unresolved} molecules were unresolved and are not in the remainder. "
                            f"Subsample PAINS rate {s3_rate_sub:.2f}% against {w_ntd['estimate']:.2f}% in the "
                            f"full active set of {len(ntd_mols)}. Remainder n={len(clean)}, PAINS "
                            f"{s3_rate_clean:.2f}% ({s3_wilson}), against the approved-drug point rate "
                            f"{w_drug['estimate']:.2f}%. Document-clustered difference {s3_diff_txt}. "
                            "A point rate above the drug rate is not an interval estimate of an excess."),
                 "holds": s3_holds})

    m_ntd = [m for m in ntd_mols if MW_LO <= m["mw"] <= MW_HI]
    m_drug = [m for m in drug_mols if MW_LO <= m["mw"] <= MW_HI]
    s4 = boot_diff(m_ntd + m_drug, "pains")
    s4_holds = holds_same_sign_as(s4, primary["estimate"])
    sens.append({"what": (f"S4 property-matched comparator, pre-registered: both sets restricted to "
                          f"{MW_LO:g}-{MW_HI:g} Da. Holds only if that difference interval excludes 0 "
                          "on the same side as the primary."),
                 "result": (f"{len(m_ntd)} actives and {len(m_drug)} approved drugs in range; difference "
                            f"{pp_sentence(s4)}."),
                 "holds": bool(s4_holds)})

    s5 = {}
    for grp in (TCRUZI, LEISH):
        s5[grp] = organism_arm(ntd_mols, grp, drug_mols)
    s5_holds = both_exclude_and_share_sign(s5[TCRUZI]["boot"], s5[LEISH]["boot"])
    n_both_org = int(sum(1 for m in ntd_mols if m["organism_group"] == "both"))
    exclusive = {}
    for grp in (TCRUZI, LEISH):
        only = [m for m in ntd_mols if m["organism_group"] == grp]
        exclusive[grp] = {"n": int(len(only)), "n_pains": flag_count(only, "pains"),
                          "rate": flag_rate(only, "pains")}
    sens.append({"what": ("S5 organism split, pre-registered: Trypanosoma cruzi and Leishmania spp. "
                          "Molecules active on both are counted in both arms. Holds only if both arms "
                          "exclude 0 and share a sign. A single arm above 0 does not pass this check."),
                 "result": ("; ".join(
                     f"{g}: n={v['n']} including dual-organism molecules, PAINS {v['rate']:.2f}%, "
                     f"difference {pp_sentence(v['boot'])}" for g, v in s5.items())
                     + f". Dual-organism molecules: {n_both_org}. Exclusive of that overlap, "
                     + "; ".join(f"{g} n={v['n']}, PAINS {v['rate']:.2f}% ({v['n_pains']}/{v['n']})"
                                 for g, v in exclusive.items())
                     + ". The exclusive counts are a disclosure, not a second decision rule."),
                 "holds": bool(s5_holds)})

    t1 = boot_diff(all_mols, "brenk")
    t1_ntd = flag_rate(ntd_mols, "brenk")
    t1_drug = flag_rate(drug_mols, "brenk")
    t1_holds = holds_same_sign_as(t1, primary["estimate"])
    sens.append({"what": ("T1 triangulation, pre-registered: Brenk unwanted-functionality catalogue "
                          "(RDKit FilterCatalogs.BRENK), an alert list built for neglected-disease "
                          "library design. Holds only if its difference interval excludes 0 and the "
                          "estimate has the same sign as the PAINS difference."),
                 "result": (f"Brenk alert rate {t1_ntd:.2f}% in antiparasitic actives versus {t1_drug:.2f}% "
                            f"in approved drugs, difference {pp_sentence(t1)}, "
                            f"{sign_phrase(t1['estimate'], primary['estimate'])} the PAINS difference of "
                            f"{primary['estimate']:.2f} pp."),
                 "holds": bool(t1_holds)})

    epmc_counts = {}
    for q, name in ((f'("{TCRUZI}") AND (SRC:MED)', TCRUZI), ("(Leishmania) AND (SRC:MED)", LEISH)):
        epmc_counts[name] = int(epmc.count(q))
    null_journal_docs = sorted({r["doc"] for r in ntd_rows if not r["journal"]})
    t2_holds = bool(min(epmc_counts.values()) > 1000 and n_clusters_ntd > 100)
    n_large = int(len(large_mols))
    large_rate = flag_rate(large_mols, "pains") if large_mols else float("nan")
    outside_rate = flag_rate(outside_mols, "pains") if outside_mols else float("nan")
    sens.append({"what": ("T2 triangulation, pre-registered: Europe PMC MEDLINE counts for both organism "
                          "groups and a ChEMBL document-cluster count above 100. This flag is literature "
                          "breadth. It is not a test of whether a few deposits dominate the molecules."),
                 "result": (f"Europe PMC indexes {epmc_counts[TCRUZI]} Trypanosoma cruzi and "
                            f"{epmc_counts[LEISH]} Leishmania MEDLINE records. The actives carry "
                            f"{n_clusters_ntd} document-cluster labels. {pull_meta['n_null_journal']} of "
                            f"{n_act_records} activity rows have a null journal, across "
                            f"{len(null_journal_docs)} document ids. "
                            + (f"The large side of the cluster-size gap contains {n_large} of "
                               f"{len(ntd_mols)} molecules with PAINS {large_rate:.2f}%, against "
                               f"{outside_rate:.2f}% in the remaining {len(outside_mols)}. "
                               if large_mols else "No dominant size gap was found. ")
                            + "Breadth of the literature is not balance across deposits."),
                 "holds": bool(t2_holds)})

    # ---- post-hoc exclusions. Not in prereg.json. They do not replace the primary rule. ----
    if outside_mols and large_mols:
        p1 = boot_diff(outside_mols + drug_mols, "pains")
        p1_holds = holds_same_sign_as(p1, primary["estimate"])
        p1_result = (f"Excluded {n_large} molecules in {len(large_keys)} document clusters "
                     f"(size gap ratio {gap_info['ratio']:.2f} between {gap_info['left_n']} and "
                     f"{gap_info['right_n']}). PAINS inside the excluded clusters {large_rate:.2f}% "
                     f"({flag_count(large_mols, 'pains')}/{n_large}); outside {outside_rate:.2f}% "
                     f"({flag_count(outside_mols, 'pains')}/{len(outside_mols)}). Difference versus "
                     f"approved drugs {pp_sentence(p1)}. Organism mix inside the excluded clusters: "
                     f"{group_counts(large_mols)}.")
    else:
        p1, p1_holds = None, False
        p1_result = "No cluster-size gap met the doubling rule, so no molecules were excluded."
    sens.append({"what": ("Post-hoc P1, not pre-registered: drop document clusters on the large side of "
                          "the single largest multiplicative gap in the cluster-size ranking, provided "
                          f"that gap is at least {GAP_RATIO_MIN:g}. Holds only if the remaining PAINS "
                          "difference excludes 0 on the same side as the primary estimate. A pass here "
                          "does not change the primary decision."),
                 "result": p1_result, "holds": bool(p1_holds)})

    if cruzain_keys and len(without_cruzain) < len(ntd_mols):
        p2 = boot_diff(without_cruzain + drug_mols, "pains")
        p2_holds = holds_same_sign_as(p2, primary["estimate"])
        p2_result = (f"Excluded {len(ntd_mols) - len(without_cruzain)} molecules in {len(cruzain_keys)} "
                     f"document cluster(s) whose modal assay name matches a cruzain qHTS. Difference "
                     f"versus approved drugs {pp_sentence(p2)}.")
    else:
        p2, p2_holds = None, False
        p2_result = "No document cluster had a modal assay name matching a cruzain promiscuity qHTS."
    sens.append({"what": ("Post-hoc P2, not pre-registered: drop only the document cluster whose modal "
                          "assay name is a cruzain promiscuity or qHTS screen. Separate from P1. Holds "
                          "only if the remaining difference excludes 0 on the same side as the primary."),
                 "result": p2_result, "holds": bool(p2_holds)})

    if outside_mols and large_mols:
        p3 = {grp: organism_arm(outside_mols, grp, drug_mols) for grp in (TCRUZI, LEISH)}
        p3_holds = both_exclude_and_share_sign(p3[TCRUZI]["boot"], p3[LEISH]["boot"])
        p3_result = ("; ".join(
            f"{g}: n={v['n']}, PAINS {v['rate']:.2f}%, difference {pp_sentence(v['boot'])}"
            for g, v in p3.items())
            + ". These arms are the organism split after P1. They were not pre-registered, and "
            "an arm whose interval includes 0 means the joint organism check still fails.")
    else:
        p3, p3_holds = {}, False
        p3_result = "Organism split after P1 was not run because P1 excluded nobody."
    sens.append({"what": ("Post-hoc P3, not pre-registered: S5's organism split after the P1 exclusion. "
                          "Holds only if both organism arms exclude 0 and share a sign. It asks whether "
                          "the S5 sign split remains after the dominant deposits are removed."),
                 "result": p3_result, "holds": bool(p3_holds)})

    sens.append({"what": ("Post-hoc P4, not pre-registered: Cliff's delta for cLogP recomputed on the "
                          "largest SMILES fragment. Primary descriptors keep salts and mixtures. Holds "
                          "only if the parent-fragment interval excludes 0, has the same sign as the "
                          f"primary cLogP delta, and |delta| >= {CLIFFS_SMALL}."),
                 "result": (f"Largest-fragment cLogP Cliff's delta {parent_point['estimate']:.4f} "
                            f"(95% CI [{parent_boot['ci'][0]:.4f}, {parent_boot['ci'][1]:.4f}], "
                            f"interval {where_interval(parent_boot['ci'])}), "
                            f"{sign_phrase(parent_point['estimate'], clogp_called['delta'])} the primary "
                            f"cLogP delta of {clogp_called['delta']:.4f}. "
                            f"Multi-component SMILES: {sum(1 for m in ntd_mols if m['n_fragments'] > 1)} "
                            f"actives and {sum(1 for m in drug_mols if m['n_fragments'] > 1)} drugs. "
                            f"Largest-fragment cLogP failed and fell back for "
                            f"{ntd_parent_failed + drug_parent_failed} molecules."),
                 "holds": bool(parent_holds)})

    # ---- figures ----
    print("figures", flush=True)
    import matplotlib.pyplot as plt
    plot.style()
    figures = []

    if decision_met:
        fig4_title = "Primary PAINS-rate interval lies above zero"
    elif primary["ci"][1] < 0:
        fig4_title = "Primary PAINS-rate interval lies below zero"
    else:
        fig4_title = "Primary PAINS-rate interval includes zero"

    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    labels = ["PAINS", "Brenk unwanted\nfunctionality"]
    series = [
        ("antiparasitic actives", [rate_ntd, rate_brenk_ntd], -0.18, plot.SERIES[0]),
        ("approved drugs", [rate_drug, rate_brenk_drug], 0.18, plot.SERIES[1]),
    ]
    x = np.arange(len(labels))
    for name, boots, off, col in series:
        vals = [b["estimate"] for b in boots]
        err = np.array([[v - b["ci"][0] for v, b in zip(vals, boots)],
                        [b["ci"][1] - v for v, b in zip(vals, boots)]])
        n = len(ntd_mols) if "active" in name else len(drug_mols)
        ax.bar(x + off, vals, 0.34, color=col, label=f"{name} (n={n})")
        ax.errorbar(x + off, vals, yerr=err, fmt="none", ecolor=plot.INK, capsize=3, lw=1.1)
        for xi, v in zip(x + off, vals):
            ax.annotate(f"{v:.1f}%", (xi, v), textcoords="offset points", xytext=(0, 6),
                        ha="center", fontsize=8, color=plot.INK)
    ymax = max(b["ci"][1] for _, boots, _, _ in series for b in boots)
    ax.set_ylim(0, ymax * 1.18)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("molecules with >=1 alert (%, document-block bootstrap 95% CI)")
    ax.set_title("Alert rates with document-block intervals\n"
                 f"PAINS difference {primary['estimate']:+.2f} pp "
                 f"(95% CI {primary['ci'][0]:.2f} to {primary['ci'][1]:.2f})")
    ax.legend(loc="upper left")
    figures.append(("fig1_alert_rates.png", plot.save(fig, out / "figures" / "fig1_alert_rates.png")))

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ys = np.arange(len(desc_results))[::-1]
    for y, d in zip(ys, desc_results):
        ax.plot([d["ci"][0], d["ci"][1]], [y, y], color=plot.SERIES[0], lw=2.4, solid_capstyle="round")
        ax.plot([d["delta"]], [y], "o", color=plot.INK, mfc=(plot.INK if d["called"] else "none"),
                markeredgecolor=plot.INK, zorder=3)
        ax.annotate(f"{d['delta']:+.3f}", (d["ci"][1], y), textcoords="offset points",
                    xytext=(6, -3), fontsize=8, color=plot.INK2)
    ax.axvline(0, color=plot.MUTED, lw=1, ls="--")
    ax.set_yticks(ys)
    ax.set_yticklabels([d["label"] + ("" if d["called"] else " (not called)") for d in desc_results])
    ax.set_xlabel("Cliff's delta, actives minus approved drugs (95% CI, document-block bootstrap)")
    ax.set_title("Property shift versus approved drugs")
    ax.grid(axis="x")
    ax.set_axisbelow(True)
    figures.append(("fig2_property_delta.png", plot.save(fig, out / "figures" / "fig2_property_delta.png")))

    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    ann_y = (0.62, 0.30)
    for i, (mols, name, col) in enumerate((
            (ntd_mols, "antiparasitic actives", plot.SERIES[0]),
            (drug_mols, "approved drugs", plot.SERIES[1]))):
        v = np.sort([m["clogp"] for m in mols])
        ax.step(v, np.arange(1, len(v) + 1) / len(v), where="post", color=col,
                label=f"{name} (n={len(v)})")
        med = float(np.median(v))
        ax.plot([med, med], [0, 1], color=col, lw=0.7, ls=":")
        ax.annotate(f"median {med:.2f}", (med, ann_y[i]), textcoords="offset points",
                    xytext=(5, 0), color=col, fontsize=9, va="center")
    ax.axhline(0.5, color=plot.MUTED, lw=0.8, ls=":")
    ax.set_xlim(-2, 10)
    ax.set_xlabel("cLogP (Crippen, fragments retained)")
    ax.set_ylabel("cumulative fraction of molecules")
    ax.set_title("Lipophilicity, actives versus approved drugs")
    ax.legend(loc="lower right")
    figures.append(("fig3_clogp_ecdf.png", plot.save(fig, out / "figures" / "fig3_clogp_ecdf.png")))

    entries = [("Primary, pChEMBL >= 6", primary, False),
               (f"S1, pChEMBL >= {PCHEMBL_STRICT:g}", s1, False),
               ("S2, functional assays", s2["F"]["boot"], False),
               ("S2, binding assays", s2["B"]["boot"], False),
               ("S3, non-promiscuous subsample", s3, False),
               ("S4, MW 150-700 Da", s4, False),
               ("S5, T. cruzi arm", s5[TCRUZI]["boot"], False),
               ("S5, Leishmania arm", s5[LEISH]["boot"], False)]
    if p1 is not None:
        entries.append(("Post-hoc, drop dominant clusters", p1, True))
    if p2 is not None:
        entries.append(("Post-hoc, drop cruzain qHTS", p2, True))
    if p3:
        entries.append(("Post-hoc, T. cruzi without dominant clusters", p3[TCRUZI]["boot"], True))
        entries.append(("Post-hoc, Leishmania without dominant clusters", p3[LEISH]["boot"], True))
    entries = [e for e in entries if e[1] is not None]
    fig, ax = plt.subplots(figsize=(8.0, 6.6))
    ys = np.arange(len(entries))[::-1]
    for y, (name, boot, post) in zip(ys, entries):
        col = plot.SERIES[1] if post else plot.SERIES[0]
        ax.plot([boot["ci"][0], boot["ci"][1]], [y, y], color=col, lw=2.4, solid_capstyle="round")
        ax.plot([boot["estimate"]], [y], "o", color=plot.INK, zorder=3, markersize=5)
        ax.annotate(f"{boot['estimate']:+.1f}", (boot["ci"][1], y), textcoords="offset points",
                    xytext=(6, -3), fontsize=8, color=plot.INK2)
    ax.axvline(0, color=plot.MUTED, lw=1, ls="--")
    ax.set_yticks(ys)
    ax.set_yticklabels([e[0] for e in entries])
    lo = min(e[1]["ci"][0] for e in entries)
    hi = max(e[1]["ci"][1] for e in entries)
    span = hi - lo if hi > lo else 1.0
    ax.set_xlim(lo - 0.08 * span, hi + 0.22 * span)
    ax.set_xlabel("PAINS-rate difference, actives minus approved drugs (percentage points, 95% CI)")
    ax.set_title(fig4_title)
    ax.grid(axis="x")
    ax.set_axisbelow(True)
    figures.append(("fig4_sensitivity.png", plot.save(fig, out / "figures" / "fig4_sensitivity.png")))

    # ---- result ----
    top_pains = Counter(n for m in ntd_mols if m["pains"] for n in m["pains_names"]).most_common(5)
    top_pains_drug = Counter(n for m in drug_mols if m["pains"] for n in m["pains_names"]).most_common(3)
    bao = Counter(r["bao_label"] for r in ntd_rows).most_common(4)
    assay_type_rows = Counter(r["assay_type"] for r in ntd_rows)
    n_multi_ntd = int(sum(1 for m in ntd_mols if m["n_fragments"] > 1))
    n_multi_drug = int(sum(1 for m in drug_mols if m["n_fragments"] > 1))
    n_called = int(sum(1 for d in desc_results if d["called"]))

    def diff_pack(boot, n, claim, n_boot=N_BOOT):
        return pack(boot["estimate"], boot["ci"], n, "percentage points",
                    boot_method(boot, n_boot, "document-block percentile bootstrap"), claim,
                    effect=None)

    key_findings = [
        pack(primary["estimate"], primary["ci"], len(all_mols), "percentage points",
             boot_method(primary, N_BOOT, "document-block percentile bootstrap of the PAINS-rate difference"),
             ("PAINS-alert rate difference, antiparasitic actives (pChEMBL >= 6 against Trypanosoma cruzi "
              "or Leishmania spp.) minus approved drugs (max_phase 4)"),
             effect=stats.cohens_h(w_ntd["estimate"] / 100, w_drug["estimate"] / 100)["estimate"]),
        pack(rate_ntd["estimate"], rate_ntd["ci"], len(ntd_mols), "percent",
             boot_method(rate_ntd, N_BOOT, "document-block percentile bootstrap of the active-set PAINS rate"),
             "Percentage of distinct antiparasitic active molecules carrying at least one PAINS alert"),
        pack(rate_drug["estimate"], rate_drug["ci"], len(drug_mols), "percent",
             boot_method(rate_drug, N_BOOT, "molecule-block percentile bootstrap of the approved-drug PAINS rate"),
             "Percentage of approved drugs (ChEMBL max_phase 4) carrying at least one PAINS alert"),
        pack(ratio_boot["estimate"], ratio_boot["ci"], len(all_mols), "ratio",
             boot_method(ratio_boot, N_BOOT, "document-block percentile bootstrap of the PAINS rate ratio"),
             "Ratio of the PAINS-alert rate in antiparasitic actives to the rate in approved drugs"),
        pack(t1["estimate"], t1["ci"], len(all_mols), "percentage points",
             boot_method(t1, N_BOOT, "document-block percentile bootstrap of the Brenk-rate difference"),
             ("Brenk unwanted-functionality alert-rate difference, antiparasitic actives minus approved "
              "drugs (triangulation T1)")),
    ]
    for d in desc_results:
        call = "called" if d["called"] else "not called"
        kf = pack(
            d["delta"], d["ci"], len(all_mols), "Cliff's delta",
            (f"Cliff's delta, document-block percentile bootstrap ({N_BOOT_DELTA} resamples, seed {SEED}); "
             f"document-clustered permutation p = {d['p_value']:.6g}, Benjamini-Hochberg adjusted p = "
             f"{d['p_adjusted']:.6g}; call requires BH rejection, |delta| >= {CLIFFS_SMALL}, and a "
             f"clustered interval excluding 0 on the same side ({call})"),
            (f"Property shift in {d['label']}, antiparasitic actives versus approved drugs "
             f"(median {d['median_ntd']:.4f} vs {d['median_drug']:.4f}); {call})"))
        kf["p_value"] = round(float(d["p_value"]), 8)
        kf["p_adjusted"] = round(float(d["p_adjusted"]), 8)
        key_findings.append(kf)
    if p1 is not None:
        key_findings.append(diff_pack(
            p1, len(outside_mols) + len(drug_mols),
            ("Post-hoc PAINS-alert rate difference after excluding document clusters on the large side "
             "of the cluster-size gap, antiparasitic actives minus approved drugs")))
    if p2 is not None:
        key_findings.append(diff_pack(
            p2, len(without_cruzain) + len(drug_mols),
            ("Post-hoc PAINS-alert rate difference after excluding the cruzain qHTS document cluster, "
             "antiparasitic actives minus approved drugs")))
    sing_ntd = pct(sc_ntd["scaffold_clusters"]["singleton_fraction"])
    sing_drug = pct(sc_drug["scaffold_clusters"]["singleton_fraction"])
    series_ntd = pct(sc_ntd["n_molecules_in_series"] / sc_ntd["n_with_scaffold"])
    series_drug = pct(sc_drug["n_molecules_in_series"] / sc_drug["n_with_scaffold"])
    n_scaffolds_total = int(sc_ntd["scaffold_clusters"]["n_clusters"]
                           + sc_drug["scaffold_clusters"]["n_clusters"])
    key_findings.append({
        "claim": ("Difference in the Bemis-Murcko singleton-scaffold fraction (fraction of distinct "
                  "scaffolds represented by exactly one molecule), antiparasitic actives minus "
                  "approved drugs"),
        "value": round(float(sing_point), 4),
        "unit": "percentage points",
        "n": n_scaffolds_total,
        "method": ("Point estimate on the full molecule sets. No interval: a document-block percentile "
                   "bootstrap resamples molecules with replacement and duplicates scaffolds, which "
                   "biases the singleton fraction sharply downward relative to the observed value "
                   "(METHODS section 3e). The actives singleton fraction is "
                   f"{sing_ntd:.4f}% over {sc_ntd['scaffold_clusters']['n_clusters']} scaffolds; "
                   f"approved drugs {sing_drug:.4f}% over "
                   f"{sc_drug['scaffold_clusters']['n_clusters']} scaffolds."),
    })
    key_findings.append(diff_pack(
        series_boot, int(sc_ntd["n_with_scaffold"] + sc_drug["n_with_scaffold"]),
        (f"Difference in the percentage of scaffold-bearing molecules that sit in a Bemis-Murcko "
         f"scaffold of size at least {SERIES_MIN}, antiparasitic actives minus approved drugs"),
        n_boot=N_BOOT_DELTA))
    key_findings.append(pack(
        parent_point["estimate"], parent_boot["ci"], len(all_mols), "Cliff's delta",
        boot_method(parent_boot, N_BOOT_DELTA,
                    "document-block percentile bootstrap of Cliff's delta on largest-fragment cLogP"),
        ("Post-hoc Cliff's delta for cLogP on the largest SMILES fragment, antiparasitic actives "
         "versus approved drugs")))

    def boot_record(boot):
        if boot is None:
            return None
        return {"estimate": float(boot["estimate"]), "ci": [float(boot["ci"][0]), float(boot["ci"][1])],
                "n_valid": int(boot.get("n_valid") or 0), "n_clusters": boot.get("n_clusters")}

    sources = [
        {"name": "ChEMBL activity endpoint (antiparasitic actives)",
         "query": ("activity.json?pchembl_value__isnull=false&pchembl_value__gte=6&target_organism="
                   + " | ".join(ORGANISMS)),
         "n_records": int(n_act_records), "retrieved_at": retrieved},
        {"name": "ChEMBL molecule endpoint (approved-drug comparator)",
         "query": "molecule.json?max_phase=4", "n_records": int(len(drugs_raw)),
         "retrieved_at": retrieved},
        {"name": "ChEMBL activity endpoint (promiscuity counts for sensitivity S3)",
         "query": (f"activity.json?molecule_chembl_id=<each of {len(ids)} subsampled actives>"
                   "&pchembl_value__gte=6"),
         "n_records": int(sum(n_targets_per_mol.values())), "retrieved_at": retrieved},
        {"name": "ChEMBL document endpoint (labels for the largest active-set clusters)",
         "query": "document/{document_chembl_id}.json",
         "n_records": int(n_docs_fetched), "retrieved_at": retrieved},
        {"name": "Europe PMC search (triangulation T2)",
         "query": '("Trypanosoma cruzi") AND (SRC:MED) ; (Leishmania) AND (SRC:MED)',
         "n_records": int(sum(epmc_counts.values())), "retrieved_at": retrieved},
    ]

    result = {
        "slug": "ntd-chemical-space-quality",
        "question": ("Comparing compounds with reported activity (pChEMBL >= 6) against Trypanosoma cruzi or "
                     "Leishmania with approved drugs (ChEMBL max_phase 4), what fraction of each carries PAINS "
                     "substructure alerts, and how do their physicochemical property distributions and scaffold "
                     "diversity differ?"),
        "status": "completed",
        "key_findings": key_findings,
        "data": {
            "sources": sources,
            "n_records_analysed": int(len(all_mols)),
            "datasets": [
                {"key": "chembl", "title": "ChEMBL bioactivity database, REST API",
                 "url": "https://www.ebi.ac.uk/chembl/api/data",
                 "version": "live REST release (queried 2026-10-16, re-read 2026-10-17)",
                 "n_records": int(n_act_records + len(drugs_raw))},
                {"key": "europepmc", "title": "Europe PMC RESTful search (MEDLINE subset)",
                 "url": "https://www.ebi.ac.uk/europepmc/webservices/rest",
                 "version": "live", "n_records": int(sum(epmc_counts.values()))},
                {"key": "rdkit-pains",
                 "title": "RDKit FilterCatalog PAINS (Baell and Holloway substructure filters)",
                 "doi": "10.1021/jm901137j", "url": "https://www.rdkit.org",
                 "version": "RDKit FilterCatalogs.PAINS", "n_records": int(n_pains_entries)},
                {"key": "rdkit-brenk",
                 "title": "RDKit FilterCatalog BRENK unwanted-functionality alerts",
                 "doi": "10.1002/cmdc.200700139", "url": "https://www.rdkit.org",
                 "version": "RDKit FilterCatalogs.BRENK", "n_records": int(n_brenk_entries)},
            ],
            "provenance": {
                "chembl": c.provenance(), "europepmc": epmc.provenance(), "seed": SEED,
                "assay_filters": {
                    "pchembl_value__isnull": "false", "pchembl_value__gte": PCHEMBL_MIN,
                    "target_organism": ORGANISMS,
                    "assay_types_present": {str(k): int(v) for k, v in assay_type_rows.items()},
                    "assay_format_bao_label_top": {str(k): int(v) for k, v in bao},
                    "standard_type_counts": pull_meta["standard_type"],
                    "note": ("confidence_score lives on the assay record. The assay-endpoint join was too "
                             "slow and returned HTTP 500 for one organism in the original run, so it was "
                             "not repeated. assay_type, standard_type and the BAO format label are reported "
                             "instead. Whole-organism phenotypic assays are not filtered on confidence_score, "
                             "because that score is a target-assignment flag and is low when no molecular "
                             "target was assigned. Deviation from pre-registered data-plan item 3.")},
                "processing": {
                    "salts_stripped": False,
                    "property_input": "RDKit-standardised SMILES with all fragments retained",
                    "n_multicomponent_actives": n_multi_ntd,
                    "n_multicomponent_drugs": n_multi_drug,
                    "n_parent_clogp_fallbacks": int(ntd_parent_failed + drug_parent_failed),
                    "n_rows_input": int(n_act_records),
                    "n_rows_used": int(len(ntd_rows)),
                    "n_rows_dropped_incomplete": int(pull_meta["n_dropped"]),
                    "drop_reasons": pull_meta["dropped"],
                    "n_null_journal_rows": int(pull_meta["n_null_journal"]),
                    "n_documents_with_null_journal": int(len(null_journal_docs)),
                    "assay_type_molecules": {
                        "F": int(s2["F"]["n"]), "B": int(s2["B"]["n"]),
                        "both_F_and_B": n_assay_both,
                        "F_only": int(s2["F"]["n"] - n_assay_both),
                        "B_only": int(s2["B"]["n"] - n_assay_both),
                        "neither": n_assay_neither},
                    "organism_molecules_inclusive": {
                        TCRUZI: int(s5[TCRUZI]["n"]), LEISH: int(s5[LEISH]["n"]),
                        "both_counted_in_each": n_both_org},
                    "organism_molecules_exclusive": {
                        TCRUZI: exclusive[TCRUZI], LEISH: exclusive[LEISH],
                        "both": n_both_org}},
                "identifier_resolution": {
                    "n_activity_records": int(n_act_records),
                    "n_distinct_molecules_before_parsing": int(len(ntd_recs)),
                    "n_rdkit_parse_failures_actives": int(len(ntd_failed)),
                    "n_approved_drugs_pulled": int(len(drugs_raw)),
                    "n_approved_drugs_without_structure": int(n_drug_nostruct),
                    "n_rdkit_parse_failures_drugs": int(len(drug_failed)),
                    "n_molecules_in_both_sets": int(len(overlap)),
                    "molecules_in_both_sets": overlap[:25],
                    "n_promiscuity_subsample_unresolved": int(n_promisc_unresolved),
                    "activities_per_organism_records": {k: int(v) for k, v in per_org.items()}},
                "alert_catalogues": {
                    "pains_entries": int(n_pains_entries), "brenk_entries": int(n_brenk_entries),
                    "pains_actives": int(k_ntd), "pains_drugs": int(k_drug),
                    "brenk_actives": int(k_brenk_ntd), "brenk_drugs": int(k_brenk_drug)},
                "wilson_independence_intervals": {
                    "note": ("Wilson intervals treat molecules as independent. They are stored so the "
                             "anti-conservative picture can be seen. The decision uses the document-block "
                             "difference interval."),
                    "pains_actives": {"estimate": w_ntd["estimate"], "ci": list(w_ntd["ci"])},
                    "pains_drugs": {"estimate": w_drug["estimate"], "ci": list(w_drug["ci"])},
                    "brenk_actives": {"estimate": w_brenk_ntd["estimate"], "ci": list(w_brenk_ntd["ci"])},
                    "brenk_drugs": {"estimate": w_brenk_drug["estimate"], "ci": list(w_brenk_drug["ci"])}},
                "top_pains_alerts_actives": [{"alert": a, "n_molecules": int(n)} for a, n in top_pains],
                "top_pains_alerts_drugs": [{"alert": a, "n_molecules": int(n)} for a, n in top_pains_drug],
                "decision_rule_met": decision_met,
                "n_document_clusters_actives": int(n_clusters_ntd),
                "descriptor_call": {
                    "family_size": len(desc_results),
                    "n_called": n_called,
                    "called_keys": [d["key"] for d in desc_results if d["called"]],
                    "small_threshold": CLIFFS_SMALL,
                    "rule": ("Benjamini-Hochberg at 0.05 on a document-clustered permutation of Cliff's "
                             "delta, AND |delta| >= 0.147, AND the document-block bootstrap interval "
                             "excludes 0 on the same side as the estimate. Aromatic ring count was added "
                             "because the hypothesis named it; the FDR family is six tests, not the five "
                             "written in the plan.")},
                "dominant_deposits": {
                    "rule": ("largest multiplicative gap in the document-cluster size ranking; applied "
                             "only if that ratio is at least 2"),
                    "gap": {k: v for k, v in gap_info.items() if k != "ranked_top"},
                    "clusters": large_rows,
                    "next_and_top": top_rows,
                    "n_molecules": n_large,
                    "n_pains": flag_count(large_mols, "pains") if large_mols else 0,
                    "pains_percent": None if not large_mols else large_rate,
                    "outside_n": int(len(outside_mols)),
                    "outside_n_pains": flag_count(outside_mols, "pains") if outside_mols else 0,
                    "outside_pains_percent": None if not outside_mols else outside_rate,
                    "organism_counts_inside": group_counts(large_mols) if large_mols else {},
                    "cruzain_qhts_clusters": cruzain_rows},
                "posthoc_intervals": {
                    "drop_dominant": boot_record(p1),
                    "drop_cruzain": boot_record(p2),
                    "organism_after_drop": {g: {"n": v["n"], "rate": v["rate"], "n_pains": v["n_pains"],
                                                "diff": v["diff"], "ci": v["ci"]}
                                            for g, v in p3.items()} if p3 else {}},
                "scaffold_counts": {
                    "actives_n_scaffolds": int(sc_ntd["scaffold_clusters"]["n_clusters"]),
                    "actives_largest_cluster": int(sc_ntd["scaffold_clusters"]["largest_cluster"]),
                    "actives_n_acyclic": int(sc_ntd["scaffold_clusters"]["n_acyclic"]),
                    "actives_singleton_percent": sing_ntd,
                    "actives_n_series_scaffolds": sc_ntd["n_series"],
                    "actives_n_molecules_in_series": sc_ntd["n_molecules_in_series"],
                    "actives_series_molecule_percent": series_ntd,
                    "actives_top_scaffolds": sc_ntd["top"],
                    "drugs_n_scaffolds": int(sc_drug["scaffold_clusters"]["n_clusters"]),
                    "drugs_largest_cluster": int(sc_drug["scaffold_clusters"]["largest_cluster"]),
                    "drugs_n_acyclic": int(sc_drug["scaffold_clusters"]["n_acyclic"]),
                    "drugs_singleton_percent": sing_drug,
                    "drugs_n_series_scaffolds": sc_drug["n_series"],
                    "drugs_n_molecules_in_series": sc_drug["n_molecules_in_series"],
                    "drugs_series_molecule_percent": series_drug,
                    "drugs_top_scaffolds": sc_drug["top"],
                    "singleton_difference_pp": float(sing_point),
                    "singleton_interval_note": (
                        "No interval: document-block bootstrap duplicates scaffolds and biases the "
                        "singleton fraction downward (METHODS section 3e)."),
                    "series_difference_pp": series_boot["estimate"],
                    "series_percentile_ci": [float(series_boot["ci"][0]), float(series_boot["ci"][1])],
                    "series_min_molecules": SERIES_MIN},
                "tanimoto_subsample_not_a_finding": {
                    "note": ("Mean pairwise Morgan Tanimoto distance on one seeded subsample. No interval "
                             "was computed, because a document-block bootstrap of an O(n^2) pairwise "
                             "statistic was outside the budget. Not a key finding."),
                    "n": DIVERSITY_SUBSAMPLE, "seed": SEED,
                    "actives_mean_distance": float(div_ntd["mean_distance"]),
                    "drugs_mean_distance": float(div_drug["mean_distance"]),
                    "difference": float(div_ntd["mean_distance"] - div_drug["mean_distance"])},
                "europepmc_counts": epmc_counts,
                "promiscuity": {"n_subsampled": int(len(sub)), "n_promiscuous": int(len(promisc)),
                                "n_non_promiscuous": int(len(clean)),
                                "n_unresolved": int(n_promisc_unresolved),
                                "subsample_pains_percent": round(float(s3_rate_sub), 4),
                                "remainder_pains_percent": round(float(s3_rate_clean), 4)
                                if clean else None,
                                "remainder_n_pains": int(s3_k_clean),
                                "remainder_wilson_ci": (list(s3_w["ci"]) if s3_w else None),
                                "full_set_pains_percent": w_ntd["estimate"],
                                "threshold_distinct_targets": PROMISCUITY_TARGETS,
                                "difference": boot_record(s3)},
                "s1": {"n": int(len(strict_mols)), "rate": s1_rate, "diff": boot_record(s1),
                       "n_parse_failures": int(len(strict_failed))},
                "parent_clogp": {"delta": parent_point["estimate"], "magnitude": parent_point["magnitude"],
                                 "ci": [float(parent_boot["ci"][0]), float(parent_boot["ci"][1])],
                                 "holds": bool(parent_holds)},
            },
        },
        "sensitivity": sens,
        "limitations": [
            ("ChEMBL records what was published. Negative results are largely absent, so the denominator is "
             "compounds someone reported as active and chose to publish, not compounds that are active. The "
             "PAINS rate is a property of a published hit list."),
            ("PAINS filters were derived from one AlphaScreen panel. Several approved drugs carry PAINS "
             f"substructures ({w_drug['estimate']:.2f}% of this comparator under a Wilson point estimate; "
             f"the document-block interval for the drug rate is "
             f"[{rate_drug['ci'][0]:.2f}, {rate_drug['ci'][1]:.2f}]). A PAINS flag is a reason to "
             "counter-screen, not a verdict that a compound is an artefact."),
            ("The comparator is approved drugs, which have survived attrition. cLogP and fraction sp3 "
             "differences describe published hits versus that survivor set. There is no published-active "
             "control from another disease area in this run, and S4 matches molecular weight only. The "
             "property shift is not evidence of assay interference."),
            ("The triangulation is not cross-source. T1 changes the alert catalogue and does not share the "
             "PAINS sign. T2 counts MEDLINE records and document labels; it does not confirm compound-level "
             "alert rates. No second compound database was scored."),
            (f"Deviation from data-plan item 3: confidence_score was not joined. {n_act_records} activity "
             "rows would have needed an assay-endpoint pull that previously returned HTTP 500 for one "
             "organism. assay_type counts are "
             + ", ".join(f"{k} {v}" for k, v in assay_type_rows.items())
             + ". These are mostly whole-organism assays, for which a high confidence_score was never assigned."),
            ("Deviation from the written descriptor rule: the plan's permutation tested an unclustered "
             "difference of means. This revision permutes Cliff's delta at document-cluster level, applies "
             f"Benjamini-Hochberg across {len(desc_results)} descriptors including aromatic ring count, and "
             f"calls a descriptor only when that test, |delta| >= {CLIFFS_SMALL}, and the document-block "
             "interval agree. Aromatic ring count was named in the hypothesis and was not in the five "
             "descriptors originally tested."),
            (f"P1, P2, P3 and P4 were added after review and are not in the pre-registration. "
             f"P1 drops {n_large} molecules. They do not replace the primary decision rule, which was "
             f"{'met' if decision_met else 'not met'}."),
            (f"{len(overlap)} molecules sit in both sets and were kept in both."),
            (f"Properties were computed on standardised SMILES with fragments retained "
             f"({n_multi_ntd} multi-component actives, {n_multi_drug} multi-component drugs). "
             "P4 recomputes cLogP on the largest fragment."),
            (f"{pull_meta['n_dropped']} activity rows lacked a molecule id, a SMILES or a numeric pChEMBL "
             "and were dropped before parsing. RDKit parse failures after that filter were "
             f"{len(ntd_failed)} actives and {len(drug_failed)} drugs. Those two counts are different events."),
            ("The seeded Tanimoto subsample has no interval and is not a finding. The "
             "singleton-scaffold fraction counts distinct scaffolds, so its difference is a point "
             "estimate only (METHODS section 3e). "
             + (f"The series-membership difference has a document-block interval "
                f"({N_BOOT_DELTA} resamples) that {where_interval(series_boot['ci'])}.")),
            ("cLogP is a Crippen estimate and QED is a composite trained on oral drugs. QED penalises "
             "non-oral chemistry."),
        ],
        "confidence": CONFIDENCE,
        "figures": [
            {"file": "figures/fig1_alert_rates.png",
             "caption": ("PAINS and Brenk alert rates for antiparasitic actives and approved drugs. "
                         "Error bars are document-block bootstrap 95% intervals for the actives and "
                         "molecule-block intervals for the drugs, not Wilson intervals. The title states "
                         "the PAINS difference and its document-block interval, which is the pre-registered "
                         "estimand. Wilson intervals are in provenance and are narrower because they treat "
                         "molecules as independent.")},
            {"file": "figures/fig2_property_delta.png",
             "caption": ("Cliff's delta for six descriptors, published hits versus approved drugs, with "
                         "document-block bootstrap 95% intervals. Filled points were called: Benjamini-Hochberg "
                         "on a document-clustered permutation, absolute delta at least the pre-registered "
                         "small threshold, and an interval excluding zero. Open points were not called. "
                         "Positive means the actives sit higher. This is a hit-versus-approved-drug "
                         "description, not an interference result.")},
            {"file": "figures/fig3_clogp_ecdf.png",
             "caption": ("Cumulative distribution of Crippen cLogP on salted SMILES, with the two medians "
                         "annotated at different heights so the labels do not sit on top of each other.")},
            {"file": "figures/fig4_sensitivity.png",
             "caption": (fig4_title + ". Each row is a PAINS-rate difference in percentage points with a "
                         "document-block bootstrap 95% interval. Blue rows are the primary contrast and "
                         "pre-registered arms S1, S2, S3, S4 and S5. S3 is a seeded subsample. Orange rows "
                         "are post-hoc deposit exclusions and were not pre-registered. Brenk is a different "
                         "estimand and is not on this axis. One organism arm lying above zero does not mean "
                         "the joint organism check passed.")},
        ],
        "countries": ["AR", "BO", "BR", "CO", "MX", "PY", "PE", "VE", "GT", "HN", "SV", "NI", "CR", "PA",
                      "EC", "CL", "UY"],
        "related_work": [
            {"doi": "10.1021/jm901137j",
             "title": ("New Substructure Filters for Removal of Pan Assay Interference Compounds (PAINS) from "
                       "Screening Libraries and for Their Exclusion in Bioassays"),
             "year": 2010, "authors": ["Jonathan B. Baell", "Georgina A. Holloway"],
             "relevance": ("Source of the PAINS filters used as the primary metric, and of the limits of "
                           "what an alert means.")},
            {"doi": "10.1002/cmdc.200700139",
             "title": "Lessons Learnt from Assembling Screening Libraries for Drug Discovery for Neglected Diseases",
             "year": 2007, "authors": ["Ruth Brenk", "Alessandro Schipani", "Daniel James"],
             "relevance": ("Source of the unwanted-functionality list used in T1. It is a library-design "
                           "paper, not a comparison of published T. cruzi or Leishmania hits with approved drugs.")},
            {"doi": "10.1021/acs.jmedchem.7b00154",
             "title": ("How Frequently Are Pan-Assay Interference Compounds Active? Large-Scale Analysis of "
                       "Screening Data Reveals Diverse Activity Profiles"),
             "year": 2017, "authors": ["Swarit Jasial", "Ye Hu", "Jurgen Bajorath"],
             "relevance": ("PAINS-flagged compounds are often genuinely active and are not uniformly "
                           "promiscuous. Cited for that meaning of an alert. The S3 subsample is not a "
                           "replication of this study.")},
            {"doi": "10.1021/acs.jcim.6b00465",
             "title": "Phantom PAINS: Problems with the Utility of Alerts for Pan-Assay Interference Compounds",
             "year": 2017, "authors": ["Stephen J. Capuzzi", "Eugene N. Muratov", "Alexander Tropsha"],
             "relevance": ("Argues that PAINS alerts are an unreliable proxy for pan-assay interference. "
                           "Cited for that objection. A null active-versus-drug gap is not treated as "
                           "confirmation of the paper.")},
            {"doi": "10.1038/nrmicro.2016.193",
             "title": "Anti-trypanosomatid drug discovery: an ongoing challenge and a continuing need",
             "year": 2017, "authors": ["Mark C. Field", "David Horn", "Alan H. Fairlamb"],
             "relevance": ("Review of the T. cruzi and Leishmania pipeline that motivates asking how much "
                           "of the published starting-point list is followable.")},
        ],
        "capability_gaps": [
            ("no bulk ChEMBL assay-metadata join: confidence_score lives on the assay record and the assay "
             "endpoint is too slow and unreliable to join across the activity set"),
            ("no aggregate promiscuity endpoint: the target-count cut uses a 200-molecule subsample"),
            "no second compound database client used to re-score the same molecules outside ChEMBL",
        ],
        "preregistered": True,
        "exploratory": False,
        "revision_notes": [
            "Figure 4's title is the primary interval decision. It no longer says an excess survived.",
            "Brenk was taken off the PAINS axis. S3 is on that axis with a difference interval.",
            "Catalogue n_records are FilterCatalog entry counts. Hit counts are stored separately.",
            "The Brenk sentence states the sign only when the product of the two estimates is positive.",
            "Descriptor p-values are a document-clustered permutation of Cliff's delta. A call also needs the clustered interval and the magnitude gate. QED is not called from an unclustered mean test.",
            "Aromatic ring count is computed. Property shifts are described as hits versus approved drugs.",
            "Dominant document clusters are named from the size-gap rule, with a separate cruzain qHTS exclusion and an organism split after the exclusion.",
            "Singleton-scaffold difference is a point estimate only (invalid document bootstrap for distinct scaffolds). Series-membership uses a document-block interval. Benzene is named on the largest scaffold.",
            "Figure 1 uses document-block intervals and prints the PAINS difference interval. Figure 3 offsets the two median labels.",
            "Dual-organism molecules, assay-type overlap, standard_type, dropped rows, null journals and salt handling are reported.",
            "Confidence is lower because the primary interval includes 0, Brenk disagrees in sign, and a few deposits carry a large share of the molecules.",
            "Singleton-scaffold difference: point estimate only; document-block bootstrap removed (METHODS 3e). Descriptor p_adjusted stored on key findings for prose provenance.",
        ],
        "capsule": capsule(prereg_path=str(out / "prereg.json")),
        "runtime_s": round(time.time() - t0, 1),
        "model": "grok-4.7",
    }
    # runtime_s is stale by a few milliseconds; stamp it at write time.
    result["runtime_s"] = round(time.time() - t0, 1)
    (out / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    errs = validate_result(out / "result.json")
    print("VALIDATOR:", "OK" if not errs else "\n".join(errs))
    print(f"actives n={len(ntd_mols)} clusters={n_clusters_ntd} PAINS={rate_ntd['estimate']:.2f}% "
          f"CI [{rate_ntd['ci'][0]:.2f}, {rate_ntd['ci'][1]:.2f}] | "
          f"drugs n={len(drug_mols)} PAINS={rate_drug['estimate']:.2f}% | "
          f"diff={primary['estimate']:.2f} pp CI [{primary['ci'][0]:.2f}, {primary['ci'][1]:.2f}] | "
          f"decision_met={decision_met}")
    print("catalog entries", n_pains_entries, n_brenk_entries)
    print("large clusters", [(row["document_chembl_id"], row["n_molecules"], round(row["pains_percent"], 2),
                              row.get("title")) for row in large_rows])
    print("cruzain", [(row["document_chembl_id"], row["n_molecules"], round(row["pains_percent"], 2),
                       row.get("modal_assay")) for row in cruzain_rows])
    print("called", [d["key"] for d in desc_results if d["called"]])
    print("sensitivity holds", [s["holds"] for s in sens])
    print("top scaffolds actives", sc_ntd["top"])
    print("top scaffolds drugs", sc_drug["top"])
    print(f"runtime {result['runtime_s']}s")


if __name__ == "__main__":
    main()
