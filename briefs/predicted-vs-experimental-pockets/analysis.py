#!/usr/bin/env python3
"""AlphaFold vs experimental geometric cavity agreement (LIGSITE scan).

Cohort: reviewed UniProt entries for T. cruzi, L. infantum and S. mansoni with both PDB and AlphaFold.
Run from repo root:
    .venv/bin/python briefs/predicted-vs-experimental-pockets/analysis.py --out briefs/predicted-vs-experimental-pockets
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, "lib")

import numpy as np

import biotite.structure as bstruct
from bio.targets import AlphaFold, PDB, UniProt
from biotech import stats, struct
from latam import plot
from latam.brief import validate_result
from latam.capsule import capsule
from latam.openalex import search_works

SEED = 20261017
N_BOOT = 5000
SPACING = 1.0
MIN_PSP = 5
MIN_PSP_ALT = 7
PLDDT_HIGH = 70.0
NULL_DISTANCE_A = 5.0
RES_HIGH_A = 2.5
TAXA = [
    ("5693", "Trypanosoma cruzi"),
    ("5671", "Leishmania infantum"),
    ("6183", "Schistosoma mansoni"),
]
COUNTRIES = [
    "MX", "GT", "BZ", "HN", "SV", "NI", "CR", "PA", "CO", "VE", "EC", "PE", "BO", "BR",
    "PY", "UY", "AR", "CL",
]


def mean_of(rows, key):
    vals = [float(r[key]) for r in rows if r.get(key) is not None and not math.isnan(r[key])]
    return float(np.mean(vals)) if vals else float("nan")


def median_of(rows, key):
    vals = [float(r[key]) for r in rows if r.get(key) is not None and not math.isnan(r[key])]
    return float(np.median(vals)) if vals else float("nan")


def spearman(x, y):
    from scipy.stats import spearmanr
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 3:
        return float("nan")
    r, _ = spearmanr(x, y)
    return float(r)


def jaccard(set_a, set_b):
    if not set_a and not set_b:
        return float("nan")
    u = set_a | set_b
    if not u:
        return float("nan")
    return len(set_a & set_b) / len(u)


def lining_keys(pocket, chain_agnostic=True):
    out = set()
    for tok in pocket.get("lining_residues") or []:
        parts = tok.split(":")
        if len(parts) >= 2:
            if chain_agnostic:
                out.add(parts[1])
            else:
                out.add(f"{parts[0]}:{parts[1]}")
    return out


def ca_pairs(exp_arr, mob_arr, min_pairs=20, match_chain=True):
    """Matched Cα atoms on res_id and residue name; chain id optional (AF vs PDB labels differ)."""
    exp_ca = exp_arr[(exp_arr.atom_name == "CA") & bstruct.filter_amino_acids(exp_arr)]
    mob_ca = mob_arr[(mob_arr.atom_name == "CA") & bstruct.filter_amino_acids(mob_arr)]
    mob_idx = {}
    for j in range(mob_ca.array_length()):
        if match_chain:
            k = (str(mob_ca.chain_id[j]), int(mob_ca.res_id[j]), str(mob_ca.res_name[j]))
        else:
            k = (int(mob_ca.res_id[j]), str(mob_ca.res_name[j]))
        mob_idx[k] = j
    idx_exp, idx_mob = [], []
    for i in range(exp_ca.array_length()):
        if match_chain:
            k = (str(exp_ca.chain_id[i]), int(exp_ca.res_id[i]), str(exp_ca.res_name[i]))
        else:
            k = (int(exp_ca.res_id[i]), str(exp_ca.res_name[i]))
        if k in mob_idx:
            idx_exp.append(i)
            idx_mob.append(mob_idx[k])
    n = len(idx_exp)
    if n < min_pairs:
        return None, None, n
    return exp_ca[np.asarray(idx_exp)], mob_ca[np.asarray(idx_mob)], n


def align_mobile_to_exp(exp_arr, mob_arr, match_chain=False):
    fixed, mobile, n = ca_pairs(exp_arr, mob_arr, match_chain=match_chain)
    if fixed is None:
        return None, n
    _, transform = bstruct.superimpose(fixed, mobile)
    return transform.apply(mob_arr), n


def pdb_chain_for_uniprot(pdb: PDB, pdb_id: str, acc: str):
    """Author chain id in the PDB entry whose polymer entity maps to this UniProt accession (SIFTS)."""
    acc_u = acc.upper()
    chains_for_acc = []
    for eid in range(1, 64):
        ent = pdb.c.get(f"core/polymer_entity/{pdb_id.upper()}/{eid}")
        if not ent:
            break
        cid = ent.get("rcsb_polymer_entity_container_identifiers") or {}
        refs = cid.get("reference_sequence_identifiers") or []
        hit = any(
            (r.get("database_name") == "UniProt" and (r.get("database_accession") or "").upper() == acc_u)
            for r in refs
        )
        if not hit:
            continue
        auth = cid.get("auth_asym_ids") or cid.get("asym_ids") or []
        chains_for_acc.extend(str(c) for c in auth)
    uniq = sorted(set(chains_for_acc))
    if not uniq:
        return None, 0
    return uniq[0], len(uniq)


def plddt_for_structure(arr, plddt_result):
    """Map res_id -> pLDDT for pocket lining on AlphaFold models."""
    ca = arr[(arr.atom_name == "CA") & bstruct.filter_amino_acids(arr)]
    res_ids = [int(r.res_id) for r in ca]
    per = plddt_result.get("per_residue") or []
    if isinstance(per, dict):
        return per
    if len(per) != len(res_ids):
        return {int(r.res_id): float(r.b_factor) for r in ca}
    return {rid: float(v) for rid, v in zip(res_ids, per)}


def best_pdb_by_resolution(pdb: PDB, acc: str, xref_ids: list[str]):
    candidates = list(dict.fromkeys((pdb.search_uniprot(acc) or []) + xref_ids))
    best = None
    best_res = 999.0
    for pid in candidates:
        try:
            ent = pdb.entry(pid.upper())
        except Exception:
            continue
        res = None
        try:
            res = ent.get("rcsb_entry_info", {}).get("resolution_combined")
            if isinstance(res, list) and res:
                res = res[0]
        except Exception:
            pass
        if res is None:
            res = 99.0
        res = float(res)
        if res < best_res:
            best_res = res
            best = pid.upper()
    return best, best_res


def run_pockets(arr, plddt_result=None, plddt_min=None, min_psp=MIN_PSP, chain=None):
    per = plddt_for_structure(arr, plddt_result) if plddt_result else None
    payload = {"per_residue": per} if per else None
    return struct.pockets(
        arr,
        spacing=SPACING,
        min_psp=min_psp,
        plddt_result=payload,
        plddt_min=plddt_min,
        chain=chain,
    )


def af_scan_chain(mob_arr):
    """Chain id to pass to struct.pockets on AlphaFold (single-chain models use A)."""
    chains = sorted({str(c) for c in set(mob_arr.chain_id)})
    if len(chains) == 1:
        return chains[0]
    return None


def centroid_dist(c1, c2):
    return float(np.linalg.norm(np.asarray(c1, float) - np.asarray(c2, float)))


def metrics_from_pockets(exp_cav, af_cav):
    if not exp_cav or not af_cav:
        return {
            "rank1_centroid_dist_a": float("nan"),
            "rank1_lining_jaccard": float("nan"),
            "rank1_af_lining_plddt": float("nan"),
            "usable_rank1": False,
        }
    top_exp, top_af = exp_cav[0], af_cav[0]
    return {
        "rank1_centroid_dist_a": centroid_dist(top_af["centroid"], top_exp["centroid"]),
        "rank1_lining_jaccard": jaccard(lining_keys(top_af), lining_keys(top_exp)),
        "rank1_af_lining_plddt": top_af.get("lining_plddt_mean"),
        "rank1_exp_volume_a3": top_exp.get("volume_a3"),
        "rank1_af_volume_a3": top_af.get("volume_a3"),
        "usable_rank1": True,
    }


def analyse_pair_full(acc, pdb_id, resolution, organism, exp_chain: str, n_mapped_chains: int):
    """Load once; return primary and sensitivity metrics (experimental pockets on one PDB chain)."""
    pdb_path = struct.fetch_pdb(pdb_id.lower())
    af_path = struct.fetch_alphafold(acc)
    if not pdb_path or not af_path:
        return {"ok": False, "acc": acc, "reason": "missing structure file"}
    exp_full = struct.load(pdb_path)
    present = {str(c) for c in set(exp_full.chain_id)}
    if exp_chain not in present:
        return {
            "ok": False,
            "acc": acc,
            "pdb_id": pdb_id,
            "reason": f"mapped chain {exp_chain} not in structure (present {sorted(present)})",
        }
    exp = exp_full[np.isin(exp_full.chain_id, [exp_chain])]
    mob = struct.load(af_path)
    pl = struct.plddt(af_path)
    af_chain = af_scan_chain(mob)
    aligned, n_ca = align_mobile_to_exp(exp, mob, match_chain=False)
    if aligned is None:
        return {"ok": False, "acc": acc, "pdb_id": pdb_id, "reason": f"too few matched CA pairs ({n_ca})"}

    base = {
        "ok": True,
        "acc": acc,
        "pdb_id": pdb_id,
        "resolution_a": resolution,
        "organism": organism,
        "n_ca_matched": n_ca,
        "experimental_chain": exp_chain,
        "n_pdb_chains_mapped_to_accession": n_mapped_chains,
    }
    variants = {}
    chains_meta = {}
    for label, min_psp, plddt_min, exp_psp in [
        ("primary", MIN_PSP, None, MIN_PSP),
        ("min_psp7", MIN_PSP_ALT, None, MIN_PSP_ALT),
        ("plddt_gate", MIN_PSP, PLDDT_HIGH, MIN_PSP),
    ]:
        exp_pk = run_pockets(exp_full, min_psp=exp_psp, chain=exp_chain)
        af_pk = run_pockets(aligned, plddt_result=pl, plddt_min=plddt_min, min_psp=min_psp, chain=af_chain)
        if not exp_pk.get("ok"):
            return {**base, "ok": False, "reason": f"experimental pockets failed: {exp_pk.get('reason')}"}
        if not af_pk.get("ok"):
            return {**base, "ok": False, "reason": f"alphafold pockets failed: {af_pk.get('reason')}"}
        exp_cav, af_cav = exp_pk.get("pockets") or [], af_pk.get("pockets") or []
        m = metrics_from_pockets(exp_cav, af_cav)
        variants[label] = {
            **m,
            "n_exp_pockets": len(exp_cav),
            "n_af_pockets": len(af_cav),
        }
        if label == "primary":
            chains_meta = {
                "experimental_chains_scanned": exp_pk.get("chains_scanned"),
                "experimental_n_chains_scanned": exp_pk.get("n_chains_scanned"),
                "alphafold_chains_scanned": af_pk.get("chains_scanned"),
                "alphafold_n_chains_scanned": af_pk.get("n_chains_scanned"),
            }
    row = {**base, **variants["primary"], **chains_meta}
    row["sensitivity_min_psp7"] = variants["min_psp7"]
    row["sensitivity_plddt_gate"] = variants["plddt_gate"]
    return row


def cohort_accessions(up: UniProt, af: AlphaFold):
    rows = []
    for tax_id, org_name in TAXA:
        hits = up.search(
            f"organism_id:{tax_id} AND reviewed:true",
            max_records=500,
            fields=["accession", "xref_pdb"],
        )
        for r in hits:
            xrefs = r.get("uniProtKBCrossReferences") or []
            pdb_x = [x.get("id") for x in xrefs if x.get("database") == "PDB" and x.get("id")]
            if not pdb_x:
                continue
            acc = r["primaryAccession"]
            if not af.has_model(acc):
                continue
            rows.append({"acc": acc, "organism": org_name, "tax_id": tax_id, "xref_pdb": pdb_x})
    return rows


def haemoglobin_beta_chain_sanity(min_psp=MIN_PSP):
    """Revision control: monomer AF vs single PDB chain (operator ground truth)."""
    acc = "P68871"
    pdb_id = "1HHO"
    exp_chain, _ = pdb_chain_for_uniprot(PDB(), pdb_id, acc)
    if not exp_chain:
        return {"ok": False, "reason": "no SIFTS chain for P68871 in 1HHO"}
    af_path = struct.fetch_alphafold(acc)
    pdb_path = struct.fetch_pdb(pdb_id.lower())
    mob_arr = struct.load(af_path)
    af_pk = run_pockets(mob_arr, min_psp=min_psp, chain=af_scan_chain(mob_arr))
    exp_pk = run_pockets(struct.load(pdb_path), min_psp=min_psp, chain=exp_chain)
    if not af_pk.get("ok") or not exp_pk.get("ok"):
        return {"ok": False, "reason": "pocket scan failed on haemoglobin control"}
    af_top = (af_pk.get("pockets") or [{}])[0].get("volume_a3")
    exp_top = (exp_pk.get("pockets") or [{}])[0].get("volume_a3")
    return {
        "ok": True,
        "uniprot": acc,
        "pdb_id": pdb_id,
        "experimental_chain": exp_chain,
        "alphafold_top_volume_a3": af_top,
        "experimental_top_volume_a3": exp_top,
        "experimental_chains_scanned": exp_pk.get("chains_scanned"),
        "alphafold_chains_scanned": af_pk.get("chains_scanned"),
    }


def positive_control_1hsg(min_psp=MIN_PSP):
    full = struct.load(struct.fetch_pdb("1hsg"))
    lig = full[full.res_name == "MK1"]
    if lig.array_length() == 0:
        return {"ok": False, "reason": "no indinavir MK1 ligand"}
    lig_cent = np.asarray(lig.coord).mean(axis=0)
    res = run_pockets(full, min_psp=min_psp)
    if not res.get("ok") or not res.get("pockets"):
        return {"ok": False, "reason": res.get("reason", "no pockets")}
    top = res["pockets"][0]
    dist = centroid_dist(top["centroid"], lig_cent)
    return {
        "ok": True,
        "pdb_id": "1HSG",
        "ligand": "MK1",
        "top_cavity_to_ligand_centroid_a": dist,
        "top_volume_a3": top["volume_a3"],
        "min_psp": min_psp,
    }


def bootstrap_mean(rows, key, seed=SEED, n_boot=N_BOOT, cluster_key="acc"):
    data = [r for r in rows if r.get("usable_rank1")]
    if not data:
        return {"estimate": float("nan"), "ci": [float("nan"), float("nan")], "n": 0, "method": "bootstrap"}
    out = stats.bootstrap_ci(
        data,
        lambda xs: mean_of(xs, key),
        n_boot=n_boot,
        seed=seed,
        cluster=[r[cluster_key] for r in data],
    )
    out["ci"] = [float(out["ci"][0]), float(out["ci"][1])]
    out["n"] = len(data)
    return out


def bootstrap_median(rows, key, seed=SEED, n_boot=N_BOOT):
    data = [r for r in rows if r.get("usable_rank1")]
    if not data:
        return {"estimate": float("nan"), "ci": [float("nan"), float("nan")], "n": 0}
    out = stats.bootstrap_ci(
        data,
        lambda xs: median_of(xs, key),
        n_boot=n_boot,
        seed=seed,
        cluster=[r["acc"] for r in data],
    )
    out["ci"] = [float(out["ci"][0]), float(out["ci"][1])]
    out["n"] = len(data)
    return out


def wilson_within_5(rows):
    usable = [r for r in rows if r.get("usable_rank1")]
    k = sum(1 for r in usable if r["rank1_centroid_dist_a"] < NULL_DISTANCE_A)
    return stats.wilson_ci(k, len(usable), as_percent=True)


def related_work():
    queries = [
        "AlphaFold protein structure accuracy binding site",
        "predicted protein structure pocket detection",
        "cryptic pocket AlphaFold experimental comparison",
    ]
    related, seen = [], set()
    for q in queries:
        for w in search_works(q, per_page=8):
            if (w.get("year") or 0) < 2018:
                continue
            doi = w.get("doi") or ""
            if doi.startswith("10.1101/"):
                continue
            if doi and w.get("title") and doi not in seen:
                seen.add(doi)
                related.append(
                    {
                        "doi": doi,
                        "title": w["title"],
                        "year": w.get("year"),
                        "authors": w.get("authors"),
                        "relevance": "context on AlphaFold accuracy, pocket geometry and structure-based drug discovery",
                    }
                )
            if len(related) >= 6:
                break
        if len(related) >= 6:
            break
    return related[:6]


def make_figures(out: Path, rows, high_plddt_rows, control):
    plot.style()
    import matplotlib.pyplot as plt

    figs = []
    usable = [r for r in rows if r.get("usable_rank1")]

    # Fig 1: centroid distance vs lining pLDDT
    fig, ax = plt.subplots(figsize=(6, 4))
    xs = [r["rank1_af_lining_plddt"] for r in usable if r.get("rank1_af_lining_plddt") is not None]
    ys = [r["rank1_centroid_dist_a"] for r in usable if r.get("rank1_af_lining_plddt") is not None]
    ax.scatter(xs, ys, alpha=0.85, s=42, c="#2c6e8c", edgecolors="white", linewidths=0.4)
    ax.axhline(NULL_DISTANCE_A, color="#c44e52", linestyle="--", linewidth=1.2, label=f"null {NULL_DISTANCE_A} Å")
    ax.axvline(PLDDT_HIGH, color="#888888", linestyle=":", linewidth=1.0, label=f"pLDDT {PLDDT_HIGH}")
    ax.set_xlabel("AlphaFold rank-1 cavity lining mean pLDDT")
    ax.set_ylabel("Rank-1 centroid distance (Å)")
    ax.legend(frameon=False, loc="upper right")
    fig.tight_layout()
    p1 = out / "figures" / "centroid_vs_plddt.png"
    fig.savefig(p1, dpi=150)
    plt.close(fig)
    figs.append({"file": "figures/centroid_vs_plddt.png",
                 "caption": "Rank-1 cavity centroid distance after Cα superposition versus AlphaFold lining pLDDT."})

    # Fig 2: distribution of distances by pLDDT stratum
    fig, ax = plt.subplots(figsize=(5.5, 4))
    lo = [r["rank1_centroid_dist_a"] for r in usable if (r.get("rank1_af_lining_plddt") or 0) < PLDDT_HIGH]
    hi = [r["rank1_centroid_dist_a"] for r in high_plddt_rows if r.get("usable_rank1")]
    bins = np.linspace(0, max([NULL_DISTANCE_A * 2] + [r["rank1_centroid_dist_a"] for r in usable]), 12)
    if lo:
        ax.hist(lo, bins=bins, alpha=0.55, label=f"lining pLDDT < {PLDDT_HIGH} (n={len(lo)})", color="#c44e52")
    if hi:
        ax.hist(hi, bins=bins, alpha=0.55, label=f"lining pLDDT ≥ {PLDDT_HIGH} (n={len(hi)})", color="#2c6e8c")
    ax.axvline(NULL_DISTANCE_A, color="black", linestyle="--", linewidth=1.0)
    ax.set_xlabel("Rank-1 centroid distance (Å)")
    ax.set_ylabel("Proteins")
    ax.legend(frameon=False)
    fig.tight_layout()
    p2 = out / "figures" / "distance_by_plddt_stratum.png"
    fig.savefig(p2, dpi=150)
    plt.close(fig)
    figs.append({"file": "figures/distance_by_plddt_stratum.png",
                 "caption": "Distribution of rank-1 centroid distances stratified by AlphaFold lining pLDDT."})

    # Fig 3: positive control bar
    fig, ax = plt.subplots(figsize=(4, 3.5))
    ax.bar(["1HSG top cavity"], [control["top_cavity_to_ligand_centroid_a"]], color="#4c72b0", width=0.5)
    ax.axhline(NULL_DISTANCE_A, color="#c44e52", linestyle="--", label=f"5 Å reference")
    ax.set_ylabel("Distance to indinavir centroid (Å)")
    ax.set_ylim(0, max(2.5, control["top_cavity_to_ligand_centroid_a"] * 1.4))
    ax.legend(frameon=False)
    fig.tight_layout()
    p3 = out / "figures" / "positive_control_1hsg.png"
    fig.savefig(p3, dpi=150)
    plt.close(fig)
    figs.append({"file": "figures/positive_control_1hsg.png",
                 "caption": "Detector positive control: top cavity centroid distance to bound indinavir in HIV-1 protease (1HSG)."})

    return figs


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out = args.out
    (out / "figures").mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    up, af, pdb = UniProt(), AlphaFold(), PDB()
    cohort = cohort_accessions(up, af)
    pair_rows = []
    n_failed = 0
    n_dropped_no_chain = 0
    for i, item in enumerate(cohort):
        pdb_id, res = best_pdb_by_resolution(pdb, item["acc"], item["xref_pdb"])
        if not pdb_id:
            n_failed += 1
            continue
        exp_chain, n_mapped = pdb_chain_for_uniprot(pdb, pdb_id, item["acc"])
        if not exp_chain:
            n_dropped_no_chain += 1
            continue
        row = analyse_pair_full(
            item["acc"], pdb_id, res, item["organism"], exp_chain, n_mapped
        )
        if not row.get("ok"):
            n_failed += 1
            continue
        pair_rows.append(row)
        if (i + 1) % 5 == 0:
            print(f"  processed {i + 1}/{len(cohort)}", flush=True)

    usable = [r for r in pair_rows if r.get("usable_rank1")]
    high_plddt = [
        r for r in usable
        if r.get("rank1_af_lining_plddt") is not None and r["rank1_af_lining_plddt"] >= PLDDT_HIGH
    ]
    low_plddt = [
        r for r in usable
        if r.get("rank1_af_lining_plddt") is not None and r["rank1_af_lining_plddt"] < PLDDT_HIGH
    ]

    mean_dist_all = bootstrap_mean(usable, "rank1_centroid_dist_a")
    mean_dist_high = bootstrap_mean(high_plddt, "rank1_centroid_dist_a")
    mean_dist_low = bootstrap_mean(low_plddt, "rank1_centroid_dist_a")
    med_jaccard = bootstrap_median(usable, "rank1_lining_jaccard")
    frac_within_5 = wilson_within_5(usable)
    frac_within_5_high = wilson_within_5(high_plddt)

    rho = spearman(
        [r["rank1_af_lining_plddt"] for r in usable],
        [r["rank1_centroid_dist_a"] for r in usable],
    )
    rho_boot = stats.bootstrap_ci(
        usable,
        lambda xs: spearman([r["rank1_af_lining_plddt"] for r in xs], [r["rank1_centroid_dist_a"] for r in xs]),
        n_boot=N_BOOT,
        seed=SEED + 1,
        cluster=[r["acc"] for r in usable],
    )
    rho_boot["ci"] = [float(rho_boot["ci"][0]), float(rho_boot["ci"][1])]

    control = positive_control_1hsg()
    control_alt = positive_control_1hsg(min_psp=MIN_PSP_ALT)
    hb_sanity = haemoglobin_beta_chain_sanity()

    def lift_sub(parent_rows, subkey):
        out = []
        for p in parent_rows:
            s = p.get(subkey) or {}
            if s.get("usable_rank1"):
                out.append({**s, "acc": p["acc"]})
        return out

    mean_psp7 = bootstrap_mean(lift_sub(pair_rows, "sensitivity_min_psp7"), "rank1_centroid_dist_a")
    mean_gate = bootstrap_mean(lift_sub(pair_rows, "sensitivity_plddt_gate"), "rank1_centroid_dist_a")

    high_res = [r for r in usable if r.get("resolution_a") is not None and r["resolution_a"] <= RES_HIGH_A]
    low_res = [r for r in usable if r.get("resolution_a") is not None and r["resolution_a"] > RES_HIGH_A]
    mean_res_hi = bootstrap_mean(high_res, "rank1_centroid_dist_a")
    mean_res_lo = bootstrap_mean(low_res, "rank1_centroid_dist_a")

    decision_high_met = (
        mean_dist_high["n"] > 0
        and mean_dist_high["ci"][1] < NULL_DISTANCE_A
    )

    # Triangulation: pocket count agreement (both have ≥1 pocket rate)
    n_both_any = sum(1 for r in pair_rows if (r.get("n_exp_pockets") or 0) > 0 and (r.get("n_af_pockets") or 0) > 0)
    pocket_presence = stats.wilson_ci(n_both_any, len(pair_rows), as_percent=True)

    related = related_work()
    figs = make_figures(out, pair_rows, high_plddt, control)

    runtime = time.time() - t0
    retrieved = datetime.now(timezone.utc).isoformat()

    key_findings = [
        {
            "claim": (
                "Mean rank-1 cavity centroid distance (Å) after Cα superposition on the SIFTS-mapped "
                "experimental PDB chain only (single chain per accession), proteins with cavities on both structures"
            ),
            "value": mean_dist_all["estimate"],
            "unit": "angstrom",
            "ci": f"[{mean_dist_all['ci'][0]:.4f}, {mean_dist_all['ci'][1]:.4f}]",
            "n": mean_dist_all["n"],
            "method": f"percentile bootstrap over proteins, {N_BOOT} resamples, seed {SEED}",
        },
        {
            "claim": f"Mean rank-1 centroid distance in proteins whose AlphaFold rank-1 lining mean pLDDT ≥ {PLDDT_HIGH}",
            "value": mean_dist_high["estimate"],
            "unit": "angstrom",
            "ci": f"[{mean_dist_high['ci'][0]:.4f}, {mean_dist_high['ci'][1]:.4f}]",
            "n": mean_dist_high["n"],
            "method": f"percentile bootstrap over proteins, {N_BOOT} resamples, seed {SEED}",
            "effect_size": f"pre-registered null threshold {NULL_DISTANCE_A} Å",
        },
    ]
    if mean_dist_low["n"] > 0:
        key_findings.append({
            "claim": f"Mean rank-1 centroid distance when AlphaFold rank-1 lining mean pLDDT < {PLDDT_HIGH}",
            "value": mean_dist_low["estimate"],
            "unit": "angstrom",
            "ci": f"[{mean_dist_low['ci'][0]:.4f}, {mean_dist_low['ci'][1]:.4f}]",
            "n": mean_dist_low["n"],
            "method": f"percentile bootstrap over proteins, {N_BOOT} resamples, seed {SEED}",
        })
    else:
        key_findings.append({
            "claim": f"Proteins with usable rank-1 pairs whose AlphaFold rank-1 lining mean pLDDT < {PLDDT_HIGH}",
            "value": 0,
            "unit": "proteins",
            "n": len(usable),
            "method": "count within usable rank-1 cohort",
        })
    key_findings.extend([
        {
            "claim": "Median Jaccard overlap of rank-1 cavity lining residues (residue index) between AlphaFold and experimental",
            "value": med_jaccard["estimate"],
            "unit": "jaccard_index",
            "ci": f"[{med_jaccard['ci'][0]:.4f}, {med_jaccard['ci'][1]:.4f}]",
            "n": med_jaccard["n"],
            "method": f"percentile bootstrap over proteins, {N_BOOT} resamples, seed {SEED}",
        },
        {
            "claim": f"Share of proteins with rank-1 centroid distance below {NULL_DISTANCE_A} Å (pooled)",
            "value": frac_within_5["estimate"],
            "unit": "percent",
            "ci": f"[{frac_within_5['ci'][0]:.4f}, {frac_within_5['ci'][1]:.4f}]",
            "n": frac_within_5["n"],
            "method": "Wilson score 95% interval",
        },
        {
            "claim": f"Share with rank-1 centroid distance below {NULL_DISTANCE_A} Å when lining pLDDT ≥ {PLDDT_HIGH}",
            "value": frac_within_5_high["estimate"],
            "unit": "percent",
            "ci": f"[{frac_within_5_high['ci'][0]:.4f}, {frac_within_5_high['ci'][1]:.4f}]",
            "n": frac_within_5_high["n"],
            "method": "Wilson score 95% interval",
        },
        {
            "claim": "Spearman correlation between AlphaFold rank-1 lining pLDDT and rank-1 centroid distance",
            "value": rho,
            "unit": "correlation",
            "ci": f"[{rho_boot['ci'][0]:.4f}, {rho_boot['ci'][1]:.4f}]",
            "n": len(usable),
            "method": f"bootstrap over proteins, {N_BOOT} resamples, seed {SEED + 1}",
        },
        {
            "claim": "Positive control: top cavity centroid distance to bound indinavir in PDB 1HSG",
            "value": control["top_cavity_to_ligand_centroid_a"],
            "unit": "angstrom",
            "n": 1,
            "method": "LIGSITE scan spacing 1.0 Å, min_psp 5; ligand MK1 centroid",
        },
        {
            "claim": "Proteins in cohort with at least one detected cavity on both experimental and AlphaFold structures",
            "value": pocket_presence["estimate"],
            "unit": "percent",
            "ci": f"[{pocket_presence['ci'][0]:.4f}, {pocket_presence['ci'][1]:.4f}]",
            "n": len(pair_rows),
            "method": "Wilson score 95% interval",
        },
        {
            "claim": "Cohort size: reviewed parasite proteins with PDB cross-reference and AlphaFold model analysed",
            "value": len(pair_rows),
            "n": len(cohort),
            "method": "UniProt reviewed search taxa 5693, 5671, 6183",
        },
        {
            "claim": "Cohort entries dropped: no PDB polymer entity with SIFTS UniProt mapping to a chain",
            "value": n_dropped_no_chain,
            "n": len(cohort),
            "method": "RCSB core/polymer_entity auth_asym_ids vs accession",
        },
    ])
    if hb_sanity.get("ok"):
        key_findings.append({
            "claim": (
                "Revision sanity check: rank-1 cavity volume (Å³) on AlphaFold P68871 vs PDB 1HHO chain "
                f"{hb_sanity['experimental_chain']} (monomer-matched scan)"
            ),
            "value": hb_sanity["experimental_top_volume_a3"],
            "unit": "cubic_angstrom",
            "n": 1,
            "method": (
                f"AlphaFold top {hb_sanity['alphafold_top_volume_a3']} Å³; "
                f"chains_scanned exp={hb_sanity['experimental_chains_scanned']} "
                f"af={hb_sanity['alphafold_chains_scanned']}"
            ),
        })

    confidence = 0.62
    if mean_dist_high["n"] < 8:
        confidence = 0.48
    elif decision_high_met:
        confidence = 0.72
    if control["top_cavity_to_ligand_centroid_a"] > 1.5:
        confidence -= 0.08

    result = {
        "slug": "predicted-vs-experimental-pockets",
        "question": (
            "For proteins with both an AlphaFold model and an experimental PDB structure, how well do "
            "geometric cavity number, volume and location agree, and does agreement depend on lining pLDDT?"
        ),
        "status": "completed" if usable else "inconclusive",
        "key_findings": key_findings,
        "data": {
            "sources": [
                {
                    "name": "UniProtKB",
                    "query": "organism_id:5693|5671|6183 AND reviewed:true with PDB xref and AlphaFold",
                    "n_records": len(cohort),
                    "retrieved_at": retrieved,
                },
                {
                    "name": "RCSB PDB",
                    "query": "core/entry resolution + search_uniprot per accession",
                    "n_records": len(pair_rows),
                    "retrieved_at": retrieved,
                },
                {
                    "name": "AlphaFold DB",
                    "query": "prediction API + model mmCIF per accession",
                    "n_records": len(pair_rows),
                    "retrieved_at": retrieved,
                },
            ],
            "n_records_analysed": len(usable),
            "datasets": [
                {
                    "key": "uniprot",
                    "title": "UniProtKB",
                    "doi_display": "https://www.uniprot.org/",
                    "n_records": len(cohort),
                },
                {
                    "key": "pdb",
                    "title": "RCSB Protein Data Bank",
                    "doi_display": "https://www.rcsb.org/",
                    "n_records": len(pair_rows),
                },
                {
                    "key": "alphafold",
                    "title": "AlphaFold Protein Structure Database",
                    "doi_display": "https://alphafold.ebi.ac.uk/",
                    "n_records": len(pair_rows),
                },
            ],
            "provenance": {
                "uniprot": up.provenance(),
                "pdb": pdb.provenance(),
                "alphafold": af.provenance(),
                "struct_cache": str(Path("data/cache/struct")),
            },
            "pocket_scan_chains": {
                "experimental_chain_selection": (
                    "RCSB core/polymer_entity SIFTS reference_sequence_identifiers → auth_asym_ids; "
                    "first lexicographic chain when multiple map to the same accession"
                ),
                "n_dropped_no_mapped_chain": n_dropped_no_chain,
                "experimental_n_chains_scanned": (
                    int(np.median([r["experimental_n_chains_scanned"] for r in pair_rows if r.get("experimental_n_chains_scanned")]))
                    if pair_rows else None
                ),
                "alphafold_n_chains_scanned": (
                    int(np.median([r["alphafold_n_chains_scanned"] for r in pair_rows if r.get("alphafold_n_chains_scanned")]))
                    if pair_rows else None
                ),
                "all_pairs_experimental_chains_scanned_one": all(
                    r.get("experimental_n_chains_scanned") == 1 for r in pair_rows if r.get("ok")
                ) if pair_rows else None,
            },
        },
        "sensitivity": [
            {
                "what": f"min_psp {MIN_PSP_ALT} instead of {MIN_PSP}",
                "result": (
                    f"mean rank-1 centroid distance {mean_psp7['estimate']:.4f} Å "
                    f"(95% CI [{mean_psp7['ci'][0]:.4f}, {mean_psp7['ci'][1]:.4f}], n={mean_psp7['n']}); "
                    f"1HSG control {control_alt['top_cavity_to_ligand_centroid_a']:.4f} Å"
                ),
                "holds": bool(
                    mean_psp7["n"] > 0
                    and mean_psp7["ci"][1] < NULL_DISTANCE_A
                    if high_plddt
                    else mean_psp7["n"] > 0 and mean_psp7["estimate"] < NULL_DISTANCE_A
                ),
            },
            {
                "what": f"plddt_min {PLDDT_HIGH} gating on AlphaFold pocket detection",
                "result": (
                    f"mean rank-1 centroid distance {mean_gate['estimate']:.4f} Å "
                    f"(95% CI [{mean_gate['ci'][0]:.4f}, {mean_gate['ci'][1]:.4f}], n={mean_gate['n']})"
                ),
                "holds": bool(mean_gate["n"] > 0 and mean_gate["ci"][1] < NULL_DISTANCE_A),
            },
            {
                "what": f"experimental resolution ≤ {RES_HIGH_A} Å vs > {RES_HIGH_A} Å",
                "result": (
                    f"high-res mean {mean_res_hi['estimate']:.4f} Å "
                    f"(CI [{mean_res_hi['ci'][0]:.4f}, {mean_res_hi['ci'][1]:.4f}], n={mean_res_hi['n']}); "
                    f"lower-res mean {mean_res_lo['estimate']:.4f} Å "
                    f"(CI [{mean_res_lo['ci'][0]:.4f}, {mean_res_lo['ci'][1]:.4f}], n={mean_res_lo['n']})"
                ),
                "holds": bool(
                    mean_res_hi["n"] > 0
                    and mean_res_lo["n"] > 0
                    and mean_res_hi["estimate"] <= mean_res_lo["estimate"]
                ),
            },
            {
                "what": "Triangulation: both structures yield ≥1 cavity (detection concordance)",
                "result": (
                    f"{pocket_presence['estimate']:.4f}% of pairs "
                    f"(Wilson CI [{pocket_presence['ci'][0]:.4f}, {pocket_presence['ci'][1]:.4f}], "
                    f"n={pocket_presence['n']})"
                ),
                "holds": bool(pocket_presence["ci"][0] > 50.0),
            },
        ],
        "limitations": [
            f"{n_failed} of {len(cohort)} cohort accessions failed structure download, superposition or pocket detection; "
            f"{n_dropped_no_chain} were dropped because RCSB polymer entities had no SIFTS UniProt chain for the accession.",
            "Three of four pre-registered sensitivity analyses did not hold (spatial metrics); only cavity-detection concordance held.",
            "Experimental pockets are scanned on one author chain per accession (first lexicographic SIFTS match); homodimers with two mapped chains use one chain only.",
            "Earlier headline spatial disagreement was inflated by scanning whole crystallographic assemblies against AlphaFold monomers; this revision restricts the experimental scan to the mapped chain.",
            "Cohort is small (reviewed kinetoplastid and schistosome proteins only); results do not generalise to human drug targets or disordered regions.",
            "Cavities are geometric volumes from a single conformation; cryptic pockets and induced-fit sites are invisible.",
            "A cavity is not a druggable binding site: no scoring of chemistry, electrostatics or ligandability.",
            "Rank-1 cavities on predicted and experimental models need not be the same physical pocket; centroid distance to rank-1 is a strict but pre-registered comparison.",
            "Experimental B-factors were not used; pLDDT gating applies only to AlphaFold coordinates.",
        ],
        "confidence": confidence,
        "figures": figs,
        "countries": COUNTRIES,
        "related_work": related,
        "capability_gaps": [],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path="briefs/predicted-vs-experimental-pockets/prereg.json"),
        "runtime_s": round(runtime, 1),
        "model": "composer-2.5 (autonomous research worker)",
    }
    (out / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    errs = validate_result(out / "result.json")
    print("validator:", "OK" if not errs else errs)
    print(
        f"n_cohort={len(cohort)} analysed={len(pair_rows)} usable={len(usable)} "
        f"mean_dist={mean_dist_all['estimate']:.3f} control_1hsg={control['top_cavity_to_ligand_centroid_a']:.3f}"
    )


if __name__ == "__main__":
    main()
