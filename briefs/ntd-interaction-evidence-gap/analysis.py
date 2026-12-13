#!/usr/bin/env python3
"""Curated vs text-mining STRING partner fractions: human vs NTD kinetoplastids.

Pre-registered in briefs/ntd-interaction-evidence-gap/prereg.json (written before this file).

Run: .venv/bin/python briefs/ntd-interaction-evidence-gap/analysis.py --out briefs/ntd-interaction-evidence-gap
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "lib"))

from bio.lit import EuropePMC  # noqa: E402
from bio.string_db import STRING, CHANNELS, CURATED_CHANNELS, combine_channels  # noqa: E402
from bio.targets import UniProt  # noqa: E402
from biotech import stats  # noqa: E402
from latam import plot  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import search_works, verify_citations  # noqa: E402

SEED = 20261017
N_BOOT = 2000
PANEL_N = 50
PANEL_N_SENS = 30
PARTNER_LIMIT = 200
PARTNER_LIMIT_SENS = 100
MIN_LEN = 100
CURATED_MIN = 0.4
CURATED_MIN_LO = 0.3
CURATED_MIN_HI = 0.5

SPECIES = [
    {"key": "human", "label": "Homo sapiens", "taxon": 9606, "string_species": 9606},
    {"key": "tcruzi", "label": "Trypanosoma cruzi", "taxon": 5693, "string_species": 5693},
    {"key": "linf", "label": "Leishmania infantum", "taxon": 5671, "string_species": 5671},
    {"key": "tbrucei", "label": "Trypanosoma brucei", "taxon": 5691, "string_species": 5691},
]

NTD_KEYS = ("tcruzi", "linf", "tbrucei")
NEW_WORLD_KEYS = ("tcruzi", "linf")
SPECIES_BOOT_SEED = {"human": SEED + 101, "tcruzi": SEED + 102, "linf": SEED + 103, "tbrucei": SEED + 104}


def wilson_pct(k, n):
    if n == 0:
        return {"estimate": float("nan"), "ci": [float("nan"), float("nan")], "n": 0}
    w = stats.wilson_ci(k, n)
    return {"estimate": 100 * w["estimate"], "ci": [100 * w["ci"][0], 100 * w["ci"][1]], "n": n}


def fetch_panel(uniprot, taxon: int, panel_n: int, rng: np.random.Generator):
    rows = uniprot.search(
        f"taxonomy_id:{taxon} AND reviewed:true",
        max_records=25_000,
        fields=["accession", "length", "protein_name", "gene_names", "organism_id"],
    )
    eligible = []
    for r in rows:
        acc = r.get("primaryAccession") or r.get("uniProtkbId") or r.get("accession")
        if not acc:
            continue
        ln = int(r.get("sequence", {}).get("length") or r.get("length") or 0)
        if ln < MIN_LEN:
            continue
        genes = r.get("gene_names") or r.get("genes") or []
        gene = genes[0] if isinstance(genes, list) and genes else None
        if isinstance(gene, dict):
            gene = gene.get("geneName", {}).get("value")
        rec = r.get("protein_name")
        org = r.get("organism") or {}
        taxon_id = org.get("taxonId") if isinstance(org, dict) else None
        if taxon_id is None:
            taxon_id = r.get("organism_id")
        if isinstance(taxon_id, dict):
            taxon_id = taxon_id.get("taxonId")
        eligible.append({
            "accession": acc, "length": ln, "gene": gene, "protein_name": rec,
            "source_taxon_id": taxon_id,
        })
    eligible.sort(key=lambda x: x["accession"])
    if len(eligible) <= panel_n:
        chosen = eligible
    else:
        idx = rng.choice(len(eligible), size=panel_n, replace=False)
        chosen = [eligible[i] for i in sorted(idx)]
    return chosen, len(rows), len(eligible)


def curated_fraction(edges, channels=CURATED_CHANNELS, thr=CURATED_MIN):
    if not edges:
        return float("nan"), 0, 0
    scores = [combine_channels(e, channels) for e in edges]
    n = len(scores)
    k = sum(1 for s in scores if s >= thr)
    return k / n, k, n


def tscore_fraction(edges, thr=0.4):
    if not edges:
        return float("nan")
    ts = [float(e.get("tscore") or 0.0) for e in edges]
    return sum(1 for t in ts if t >= thr) / len(ts)


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    mask = np.isfinite(x) & np.isfinite(y)
    if mask.sum() < 3:
        return float("nan")
    rho, _ = spearmanr(x[mask], y[mask])
    return float(rho)


def species_mean(rows, key="curated_frac"):
    vals = [r[key] for r in rows if np.isfinite(r.get(key, float("nan")))]
    return float(np.mean(vals)) if vals else float("nan")


def species_median(rows, key="curated_frac"):
    vals = [r[key] for r in rows if np.isfinite(r.get(key, float("nan")))]
    return float(np.median(vals)) if vals else float("nan")


def non_curated_dominant_channel(edges, thr=CURATED_MIN, channels=CURATED_CHANNELS):
    """Among partners failing curated cut, fraction whose highest channel is tscore."""
    if not edges:
        return float("nan"), 0
    t_dom = other_dom = 0
    for e in edges:
        if combine_channels(e, channels) >= thr:
            continue
        scores = {ch: float(e.get(ch) or 0.0) for ch in CHANNELS}
        top = max(scores, key=scores.get)
        if top == "tscore":
            t_dom += 1
        else:
            other_dom += 1
    n = t_dom + other_dom
    return (t_dom / n if n else float("nan")), n


def delta_human_ntd(species_rows: dict[str, list], ntd_keys=NTD_KEYS):
    h = species_mean(species_rows["human"])
    ntd = np.mean([species_mean(species_rows[k]) for k in ntd_keys])
    return h - ntd


def bootstrap_delta(
    species_rows: dict[str, list],
    seed: int,
    n_boot: int,
    key="curated_frac",
    ntd_keys=NTD_KEYS,
):
    panels = {
        sk: [r[key] for r in species_rows[sk] if np.isfinite(r.get(key, float("nan")))]
        for sk in species_rows
    }
    rng = np.random.default_rng(seed)

    def stat_fn(_dummy):
        out = {}
        for sk, vals in panels.items():
            if not vals:
                out[sk] = float("nan")
                continue
            draw = rng.choice(vals, size=len(vals), replace=True)
            out[sk] = float(np.mean(draw))
        return out["human"] - float(np.mean([out[k] for k in ntd_keys]))

    return stats.bootstrap_ci([0], stat_fn, n_boot=n_boot, seed=seed)


def joint_deciles(rows_all, n_quantile_bins=5):
    """Joint length × mention bins (default quintiles for more common support than deciles)."""
    lengths = np.array([r["length"] for r in rows_all], float)
    mentions = np.array([r["epmc_hits"] for r in rows_all], float)
    max_bin = n_quantile_bins - 1
    len_bins = np.minimum(
        max_bin,
        np.digitize(lengths, np.quantile(lengths, np.linspace(0, 1, n_quantile_bins + 1)[1:-1])),
    )
    ment_bins = np.minimum(
        max_bin,
        np.digitize(mentions, np.quantile(mentions, np.linspace(0, 1, n_quantile_bins + 1)[1:-1])),
    )
    for r, lb, mb in zip(rows_all, len_bins, ment_bins):
        r["len_bin"] = int(lb)
        r["ment_bin"] = int(mb)
        r["joint_bin"] = f"{lb}_{mb}"


def attach_joint_bins(species_rows: dict[str, list]):
    """Label length/mention deciles on pooled panel; mutates row dicts in place."""
    pooled = []
    for sk, rows in species_rows.items():
        for r in rows:
            if np.isfinite(r.get("curated_frac", float("nan"))):
                pooled.append(r)
    if not pooled:
        return pooled
    joint_deciles(pooled)
    return pooled


def contrast_bins(species_rows: dict[str, list]):
    """Bins with at least one human and one NTD protein (fixed labels)."""
    all_bins = set()
    for rows in species_rows.values():
        for r in rows:
            if "joint_bin" in r and np.isfinite(r.get("curated_frac", float("nan"))):
                all_bins.add(r["joint_bin"])
    out = []
    for b in sorted(all_bins):
        has_h = any(
            r.get("joint_bin") == b
            for r in species_rows["human"]
            if np.isfinite(r.get("curated_frac", float("nan")))
        )
        ntd_present = [
            nk for nk in NTD_KEYS
            if any(
                r.get("joint_bin") == b
                for r in species_rows[nk]
                if np.isfinite(r.get("curated_frac", float("nan")))
            )
        ]
        if has_h and ntd_present:
            out.append((b, ntd_present))
    return out


def matched_delta(species_rows: dict[str, list], seed: int, n_boot: int, min_per_species: int = 2):
    """Bin-weighted human minus mean of NTD species means within fixed joint bins."""
    attach_joint_bins(species_rows)
    contrasts = contrast_bins(species_rows)
    if not contrasts:
        return {
            "estimate": float("nan"),
            "ci": [float("nan"), float("nan")],
            "n_proteins_in_contrast": 0,
            "n_bins": 0,
            "n_bins_used": 0,
            "estimable": False,
            "ntd_species_in_bins": [],
            "per_bin": [],
            "ci_note": "no contrast bins",
        }

    def bin_counts(b):
        counts = {}
        for sk, rows in species_rows.items():
            counts[sk] = sum(
                1 for r in rows
                if r.get("joint_bin") == b and np.isfinite(r.get("curated_frac", float("nan")))
            )
        return counts

    per_bin = []
    usable = []
    for b, ntd_present in contrasts:
        counts = bin_counts(b)
        ok = counts.get("human", 0) >= min_per_species
        for nk in ntd_present:
            ok = ok and counts.get(nk, 0) >= min_per_species
        row = {"bin": b, "counts": counts, "usable": ok}
        per_bin.append(row)
        if ok:
            usable.append((b, ntd_present))

    contrast_bin_ids = [b for b, _ in contrasts]

    def proteins_in_contrast():
        accs = set()
        for sk in species_rows:
            for r in species_rows[sk]:
                if r.get("joint_bin") in contrast_bin_ids and np.isfinite(r.get("curated_frac", float("nan"))):
                    accs.add((sk, r["accession"]))
        return len(accs)

    def point_estimate(bin_list):
        deltas = []
        for b, _ in bin_list:
            by_sp = {sk: [] for sk in species_rows}
            for sk, rows in species_rows.items():
                for r in rows:
                    if r.get("joint_bin") == b and np.isfinite(r.get("curated_frac", float("nan"))):
                        by_sp[sk].append(r["curated_frac"])
            if not by_sp["human"]:
                continue
            h = float(np.mean(by_sp["human"]))
            ntd_means = [float(np.mean(by_sp[nk])) for nk in NTD_KEYS if by_sp[nk]]
            if not ntd_means:
                continue
            deltas.append(h - float(np.mean(ntd_means)))
        return float(np.mean(deltas)) if deltas else float("nan")

    est_all = point_estimate(contrasts)
    est = point_estimate(usable) if usable else float("nan")
    rng = np.random.default_rng(seed)

    def boot_once():
        deltas = []
        for b, _ in usable:
            by_sp = {}
            for sk, rows in species_rows.items():
                members = [
                    r for r in rows
                    if r.get("joint_bin") == b and np.isfinite(r.get("curated_frac", float("nan")))
                ]
                if not members:
                    by_sp[sk] = []
                    continue
                idx = rng.choice(len(members), size=len(members), replace=True)
                by_sp[sk] = [members[i]["curated_frac"] for i in idx]
            if not by_sp.get("human"):
                continue
            h = float(np.mean(by_sp["human"]))
            ntd_means = [float(np.mean(by_sp[nk])) for nk in NTD_KEYS if by_sp.get(nk)]
            if not ntd_means:
                continue
            deltas.append(h - float(np.mean(ntd_means)))
        return float(np.mean(deltas)) if deltas else float("nan")

    ntd_in = sorted({nk for _, nks in contrasts for nk in nks})
    estimable = len(usable) >= 3
    meta = {
        "n_proteins_in_contrast": proteins_in_contrast(),
        "n_bins": len(contrasts),
        "n_bins_used": len(usable),
        "estimable": estimable,
        "ntd_species_in_bins": ntd_in,
        "per_bin": per_bin,
        "estimate_all_bins": est_all,
    }
    if not estimable or not usable:
        return {
            "estimate": est_all,
            "ci": [None, None],
            "ci_note": (
                "interval omitted: bins need >=2 proteins per species present "
                f"(usable_bins={len(usable)}/{len(contrasts)})"
            ),
            **meta,
        }
    boots = [boot_once() for _ in range(n_boot)]
    boots = [b for b in boots if np.isfinite(b)]
    if not boots:
        return {
            "estimate": est,
            "ci": [None, None],
            "ci_note": "bootstrap produced no finite draws",
            **meta,
        }
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return {"estimate": est, "ci": [float(lo), float(hi)], "ci_note": None, **meta}


def fetch_partner_data(string, epmc, panel_by_species):
    """One STRING pull per protein; store full edge list for downstream metrics."""
    species_rows = {}
    meta = {
        "n_truncated": 0,
        "n_truncated_by_species": {},
        "n_zero_partners": 0,
        "string_taxa": {},
        "required_score": 0,
    }
    for sp in SPECIES:
        sk = sp["key"]
        meta["n_truncated_by_species"][sk] = 0
        rows = []
        for p in panel_by_species[sk]:
            acc = p["accession"]
            hits = epmc.count(f'"{acc}"')
            edges = string.interaction_partners(
                acc, species=sp["string_species"], limit=PARTNER_LIMIT, required_score=0,
            )
            truncated_here = bool(string.truncated)
            if truncated_here:
                meta["n_truncated"] += 1
                meta["n_truncated_by_species"][sk] += 1
            if string.last_taxon is not None:
                meta["string_taxa"][sk] = string.last_taxon
            if not edges:
                meta["n_zero_partners"] += 1
            rows.append({
                **p,
                "epmc_hits": int(hits),
                "edges": edges,
                "string_resolved_taxon": string.last_taxon,
                "partner_list_truncated": truncated_here,
            })
        species_rows[sk] = rows
    return species_rows, meta


def apply_metrics(species_rows, partner_limit=PARTNER_LIMIT, channels=CURATED_CHANNELS, thr=CURATED_MIN):
    """Derive curated_frac and related fields from cached edges (no extra API calls)."""
    out = {}
    for sk, rows in species_rows.items():
        built = []
        for r in rows:
            edges = (r.get("edges") or [])[:partner_limit]
            frac, k, n = curated_fraction(edges, channels=channels, thr=thr)
            built.append({
                **{k2: v2 for k2, v2 in r.items() if k2 != "edges"},
                "n_partners": n,
                "n_curated_partners": k,
                "curated_frac": frac,
                "tscore_frac": tscore_fraction(edges),
            })
        out[sk] = built
    return out


def subsample_panel(panel, n, rng):
    if len(panel) <= n:
        return panel
    idx = rng.choice(len(panel), size=n, replace=False)
    return [panel[i] for i in sorted(idx)]


def main():
    t0 = time.time()
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out_dir = args.out
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(SEED)
    uniprot = UniProt()
    string = STRING(sleep=1.0)
    epmc = EuropePMC()

    panel_by_species = {}
    panel_meta = {}
    for sp in SPECIES:
        panel, n_reviewed, n_eligible = fetch_panel(uniprot, sp["taxon"], PANEL_N, rng)
        panel_by_species[sp["key"]] = panel
        panel_meta[sp["key"]] = {
            "n_reviewed": n_reviewed,
            "n_eligible": n_eligible,
            "n_panel": len(panel),
            "uniprot_truncated": uniprot.truncated,
        }

    sampled_panels = {sp["key"]: list(panel_by_species[sp["key"]]) for sp in SPECIES}

    # STRING mapping
    mapping_meta = {}
    for sp in SPECIES:
        sk = sp["key"]
        accs = [p["accession"] for p in panel_by_species[sk]]
        res = string.resolve(accs, species=sp["string_species"])
        mapping_meta[sk] = res
        panel_by_species[sk] = [p for p in panel_by_species[sk] if p["accession"] in res["mapping"]]

    taxon_tab = {}
    for sp in SPECIES:
        sk = sp["key"]

        def _count_taxa(panel):
            out = {}
            for p in panel:
                tid = p.get("source_taxon_id") or "unknown"
                out[tid] = out.get(tid, 0) + 1
            return out

        taxon_tab[sk] = {
            "sampled_by_source_taxon": _count_taxa(sampled_panels[sk]),
            "mapped_by_source_taxon": _count_taxa(panel_by_species[sk]),
        }

    raw_rows, run_meta = fetch_partner_data(string, epmc, panel_by_species)
    species_rows = apply_metrics(raw_rows)

    min_combined = 1.0
    n_trunc_marginal_ge_04 = 0
    for sp in SPECIES:
        for r in raw_rows[sp["key"]]:
            edges = r.get("edges") or []
            for e in edges:
                sc = float(e.get("score") or 0.0)
                min_combined = min(min_combined, sc)
            if r.get("partner_list_truncated") and len(edges) >= PARTNER_LIMIT:
                last = edges[PARTNER_LIMIT - 1]
                if float(last.get("score") or 0.0) >= 0.4:
                    n_trunc_marginal_ge_04 += 1
    run_meta["min_combined_score"] = min_combined
    run_meta["n_truncated_marginal_combined_ge_0.4"] = n_trunc_marginal_ge_04

    primary_delta = delta_human_ntd(species_rows)
    boot_primary = bootstrap_delta(species_rows, SEED, N_BOOT)
    primary_ci = boot_primary["ci"]
    decision_met = primary_ci[0] > 0 and primary_ci[1] > 0

    per_species = {}
    for sp in SPECIES:
        sk = sp["key"]
        rows = species_rows[sk]
        fracs = [r["curated_frac"] for r in rows if np.isfinite(r["curated_frac"])]
        mean_f = float(np.mean(fracs)) if fracs else float("nan")
        partner_ns = [r["n_partners"] for r in rows if r["n_partners"]]
        edge_k = sum(r["n_curated_partners"] for r in rows)
        edge_n = sum(r["n_partners"] for r in rows)
        epmc_hits = [r["epmc_hits"] for r in rows]
        t_dom, n_nc = non_curated_dominant_channel(
            [e for r in raw_rows[sk] for e in (r.get("edges") or [])[:PARTNER_LIMIT]]
        )
        per_species[sk] = {
            "mean_curated_partner_fraction": mean_f,
            "median_curated_partner_fraction": species_median(rows),
            "edge_pooled_curated_fraction": (edge_k / edge_n) if edge_n else float("nan"),
            "median_n_partners": float(np.median(partner_ns)) if partner_ns else float("nan"),
            "median_epmc_hits": float(np.median(epmc_hits)) if epmc_hits else float("nan"),
            "n_epmc_zero": sum(1 for h in epmc_hits if h == 0),
            "fraction_non_curated_tscore_dominant": t_dom,
            "n_non_curated_edges": n_nc,
            "n_truncated_at_limit": run_meta["n_truncated_by_species"].get(sk, 0),
            "n_proteins": len(rows),
            "n_finite": len(fracs),
        }

    for sp in SPECIES:
        sk = sp["key"]
        vals = [r["curated_frac"] for r in species_rows[sk] if np.isfinite(r["curated_frac"])]

        if vals:
            b = stats.bootstrap_ci(
                vals, lambda v: float(np.mean(v)),
                n_boot=N_BOOT, seed=SPECIES_BOOT_SEED[sk],
            )
            per_species[sk]["mean_ci"] = list(b["ci"])
            per_species[sk]["mean_estimate"] = b["estimate"]
        else:
            per_species[sk]["mean_ci"] = [float("nan"), float("nan")]
            per_species[sk]["mean_estimate"] = float("nan")

    run_meta["tscore_dominant_non_curated_pct"] = {
        sk: 100 * per_species[sk]["fraction_non_curated_tscore_dominant"]
        for sk in per_species
    }
    run_meta["tscore_dominant_non_curated_pct_rounded"] = {
        sk: round(run_meta["tscore_dominant_non_curated_pct"][sk], 2) for sk in per_species
    }

    sensitivities = []

    def sens_row(what, result, holds):
        sensitivities.append({"what": what, "result": result, "holds": bool(holds)})

    for thr, label in [(CURATED_MIN_LO, "0.3"), (CURATED_MIN_HI, "0.5")]:
        sr = apply_metrics(raw_rows, thr=thr)
        d = delta_human_ntd(sr)
        b = bootstrap_delta(sr, SEED + int(thr * 100), N_BOOT)
        holds = b["ci"][0] > 0 and b["ci"][1] > 0
        sens_row(
            f"Curated threshold {label} (escore+dscore >= {label})",
            f"delta_curated={d:.4f}, 95% CI [{b['ci'][0]:.4f}, {b['ci'][1]:.4f}]",
            holds,
        )

    sr_esc = apply_metrics(raw_rows, channels=("escore",), thr=CURATED_MIN)
    d_esc = delta_human_ntd(sr_esc)
    b_esc = bootstrap_delta(sr_esc, SEED + 11, N_BOOT)
    esc_means = {sk: species_mean(sr_esc[sk]) for sk in ("human", "tcruzi", "linf", "tbrucei")}
    sens_row(
        "Channel set: escore only (experiments)",
        (
            f"delta_curated={d_esc:.4f}, 95% CI [{b_esc['ci'][0]:.4f}, {b_esc['ci'][1]:.4f}]; "
            f"human={esc_means['human']:.4f}, tcruzi={esc_means['tcruzi']:.4f}, "
            f"linf={esc_means['linf']:.4f}, tbrucei={esc_means['tbrucei']:.4f}"
        ),
        b_esc["ci"][0] > 0 and b_esc["ci"][1] > 0,
    )

    d_nw = delta_human_ntd(species_rows, ntd_keys=NEW_WORLD_KEYS)
    b_nw = bootstrap_delta(species_rows, SEED + 15, N_BOOT, ntd_keys=NEW_WORLD_KEYS)
    sens_row(
        "New World NTD only: human minus mean(T. cruzi, L. infantum)",
        f"delta_curated={d_nw:.4f}, 95% CI [{b_nw['ci'][0]:.4f}, {b_nw['ci'][1]:.4f}]",
        b_nw["ci"][0] > 0 and b_nw["ci"][1] > 0,
    )

    sr_pl = apply_metrics(raw_rows, partner_limit=PARTNER_LIMIT_SENS)
    d_pl = delta_human_ntd(sr_pl)
    b_pl = bootstrap_delta(sr_pl, SEED + 12, N_BOOT)
    holds_pl = (b_pl["ci"][0] > 0) == (primary_ci[0] > 0) and (b_pl["ci"][1] > 0) == (primary_ci[1] > 0)
    sens_row(
        f"Partner window PARTNER_LIMIT={PARTNER_LIMIT_SENS}",
        f"delta_curated={d_pl:.4f}, 95% CI [{b_pl['ci'][0]:.4f}, {b_pl['ci'][1]:.4f}]; primary CI excludes 0: {decision_met}",
        holds_pl,
    )

    small_accs = {}
    for sk in ("human", "tbrucei"):
        small_accs[sk] = {p["accession"] for p in subsample_panel(
            panel_by_species[sk], PANEL_N_SENS, np.random.default_rng(SEED + 77 + (1 if sk == "human" else 2))
        )}
    raw_small = {
        sk: ([r for r in raw_rows[sk] if r["accession"] in small_accs[sk]]
             if sk in small_accs else raw_rows[sk])
        for sk in raw_rows
    }
    sr_sm = apply_metrics(raw_small)
    b_sm = bootstrap_delta(sr_sm, SEED + 13, N_BOOT)
    d_sm = delta_human_ntd(sr_sm)
    sens_row(
        f"Panel cap n={PANEL_N_SENS} for human and T. brucei",
        f"delta_curated={d_sm:.4f}, 95% CI [{b_sm['ci'][0]:.4f}, {b_sm['ci'][1]:.4f}]",
        (b_sm["ci"][0] > 0) == (primary_ci[0] > 0) and (b_sm["ci"][1] > 0) == (primary_ci[1] > 0),
    )

    # 5 matched bins
    matched = matched_delta(species_rows, SEED + 14, N_BOOT)
    ci_lo, ci_hi = matched["ci"]
    if ci_lo is not None and ci_hi is not None and np.isfinite(ci_lo) and np.isfinite(ci_hi):
        matched_ci_str = f"95% CI [{ci_lo:.4f}, {ci_hi:.4f}]"
    else:
        matched_ci_str = f"95% CI omitted ({matched.get('ci_note', 'not estimable')})"
    matched_holds = (
        ci_lo is not None and ci_hi is not None
        and np.isfinite(ci_lo) and np.isfinite(ci_hi) and ci_lo > 0 and ci_hi > 0
    )
    sens_row(
        "Length and Europe PMC mention quintile matching (joint bins, min 2 proteins per species per bin)",
        (
            f"delta_curated_matched={matched['estimate']:.4f}, {matched_ci_str}, "
            f"n_bins={matched['n_bins']}, n_bins_used={matched['n_bins_used']}, "
            f"n_proteins_in_contrast={matched['n_proteins_in_contrast']}, estimable={matched['estimable']}"
        ),
        matched_holds,
    )

    # 6 triangulation Spearman
    rho_by = {}
    rho_pos = True
    for sp in SPECIES:
        sk = sp["key"]
        rows = species_rows[sk]
        xs = [r["epmc_hits"] for r in rows]
        ys = [r["tscore_frac"] for r in rows if np.isfinite(r.get("tscore_frac", float("nan")))]
        xs = xs[: len(ys)]
        rho = spearman(np.array(xs, float), np.array(ys, float))
        rho_by[sk] = rho
        if not (np.isfinite(rho) and rho > 0):
            rho_pos = False
    tri_holds = rho_pos and decision_met
    sens_row(
        "Triangulation: Europe PMC hits vs tscore partner fraction (Spearman rho by species)",
        "; ".join(f"{k} rho={rho_by[k]:.3f}" for k in rho_by) + f"; primary curated gap CI excludes 0: {decision_met}",
        tri_holds,
    )

    # Figures
    plot.style()
    import matplotlib.pyplot as plt

    # Fig 1: mean curated fraction by species with CI
    labels = [sp["label"] for sp in SPECIES]
    keys = [sp["key"] for sp in SPECIES]
    means = [per_species[k]["mean_estimate"] * 100 for k in keys]
    err_lo = [(per_species[k]["mean_estimate"] - per_species[k]["mean_ci"][0]) * 100 for k in keys]
    err_hi = [(per_species[k]["mean_ci"][1] - per_species[k]["mean_estimate"]) * 100 for k in keys]
    yerr = np.array([err_lo, err_hi])
    fig, ax = plt.subplots(figsize=(7, 4))
    x = np.arange(len(labels))
    colors = ["#2166ac" if k == "human" else "#b2182b" for k in keys]
    ax.bar(x, means, color=colors, alpha=0.85)
    ax.errorbar(x, means, yerr=yerr, fmt="none", color="black", capsize=4)
    ax.set_xticks(x)
    ax.set_xticklabels(["Human", "T. cruzi", "L. infantum", "T. brucei"], rotation=15, ha="right")
    ax.set_ylabel("Mean fraction of partners with\ncurated score ≥ 0.4 (%)")
    ax.set_ylim(0, max(100, max(means) * 1.2 + 5) if np.isfinite(max(means)) else 100)
    ax.set_title("STRING partners: curated (escore+dscore) support by species")
    fig.tight_layout()
    fig.savefig(fig_dir / "curated_fraction_by_species.png", dpi=150)
    plt.close(fig)

    # Fig 2: distribution per species (boxplot)
    fig, ax = plt.subplots(figsize=(7, 4))
    data = [[100 * r["curated_frac"] for r in species_rows[k] if np.isfinite(r["curated_frac"])] for k in keys]
    ax.boxplot(data, tick_labels=["Human", "T. cruzi", "L. inf.", "T. brucei"])
    ax.set_ylabel("Curated partner fraction (%)")
    ax.set_title("Per-protein curated partner fractions (panel)")
    fig.tight_layout()
    fig.savefig(fig_dir / "curated_fraction_distribution.png", dpi=150)
    plt.close(fig)

    # Fig 3: epmc vs tscore frac scatter by species
    fig, ax = plt.subplots(figsize=(6, 5))
    cmap = plot.SEQ_CMAP
    for i, sp in enumerate(SPECIES):
        sk = sp["key"]
        rows = species_rows[sk]
        ax.scatter(
            [r["epmc_hits"] for r in rows],
            [100 * r["tscore_frac"] for r in rows if np.isfinite(r["tscore_frac"])],
            alpha=0.7,
            label={"tcruzi": "T. cruzi", "tbrucei": "T. brucei", "linf": "L. infantum", "human": "Human"}[sk],
            color=cmap(i / max(1, len(SPECIES) - 1)),
            s=35,
        )
    ax.set_xlabel("Europe PMC hit count (quoted accession)")
    ax.set_ylabel("Partners with tscore ≥ 0.4 (%)")
    ax.set_xscale("symlog", linthresh=1)
    ax.legend(frameon=False, fontsize=8)
    ax.set_title("Literature mentions vs text-mining channel")
    fig.tight_layout()
    fig.savefig(fig_dir / "epmc_vs_tscore.png", dpi=150)
    plt.close(fig)

    # Related work
    works = search_works(
        "STRING database protein interaction text mining neglected tropical disease trypanosoma leishmania",
        per_page=10,
    )
    related = []
    _REL = {
        "10.1093/nar/gky1131": "Defines STRING channel scores including text-mining (baseline for our escore+dscore cut).",
        "10.1371/journal.pntd.0004533": (
            "Independent T. brucei complex map — experimental PPI layer we did not merge with STRING channels."
        ),
        "10.1186/s12859-018-2105-6": (
            "Leishmania PPI network from structure; complements STRING on a targeted gene set, not this Swiss-Prot panel."
        ),
        "10.1093/nar/gkr1053": "TDR Targets chemogenomics — target prioritisation context, not STRING channel decomposition.",
        "10.1590/0074-02760180506": (
            "Regional L. braziliensis PPI study; agrees that parasite networks can be built but does not test species-mean curated fractions."
        ),
    }
    for w in works[:6]:
        if w.get("doi"):
            doi = w["doi"]
            related.append({
                "doi": doi,
                "title": w.get("title") or "",
                "year": w.get("year"),
                "authors": w.get("authors"),
                "relevance": _REL.get(doi, "Pathogen PPI / network evidence in NTD research."),
            })
    related = related[:5]
    if len(related) < 3:
        related.extend([
            {"doi": "10.1093/nar/gky1131", "title": "The STRING database in 2019: user-friendly protein-protein association networks",
             "year": 2019, "relevance": _REL["10.1093/nar/gky1131"]},
            {"doi": "10.1371/journal.pntd.0004533", "title": "A Protein Complex Map of Trypanosoma brucei",
             "year": 2016, "relevance": _REL["10.1371/journal.pntd.0004533"]},
            {"doi": "10.1186/s12859-018-2105-6", "title": "Building protein-protein interaction networks for Leishmania species through protein structural information",
             "year": 2018, "relevance": _REL["10.1186/s12859-018-2105-6"]},
        ])
    for item in related:
        if item["doi"] in _REL:
            item["relevance"] = _REL[item["doi"]]
    verify_citations(related)

    n_proteins = sum(len(species_rows[sp["key"]]) for sp in SPECIES)
    n_partner_edges = sum(r["n_partners"] for sp in SPECIES for r in species_rows[sp["key"]])
    retrieved_at = datetime.now(timezone.utc).isoformat()

    human_mean = per_species["human"]["mean_estimate"]
    ntd_mean = float(np.mean([per_species[k]["mean_estimate"] for k in NTD_KEYS]))
    human_median = per_species["human"]["median_curated_partner_fraction"]
    ntd_median_mean = float(np.mean([per_species[k]["median_curated_partner_fraction"] for k in NTD_KEYS]))
    median_delta_pp = 100 * (human_median - ntd_median_mean)
    human_epmc_median = per_species["human"]["median_epmc_hits"]

    status = "completed" if np.isfinite(primary_delta) else "inconclusive"
    if not decision_met and status == "completed":
        status = "inconclusive"

    confidence = 0.75 if decision_met and matched_holds else (0.65 if decision_met else 0.45)

    kf = [{
        "claim": ("Difference in mean curated STRING partner fraction: human minus unweighted mean of "
                  "T. cruzi, L. infantum and T. brucei panels (escore+dscore ≥ 0.4)"),
        "value": 100 * primary_delta,
        "unit": "percentage points",
        "ci": [100 * primary_ci[0], 100 * primary_ci[1]],
        "n": n_proteins,
        "method": (f"Top {PARTNER_LIMIT} STRING partners per protein (required_score=0, ranked by combined "
                   f"score); percentile bootstrap over proteins (n_boot={N_BOOT}, seed {SEED}), resampling "
                   "within each species panel"),
        "effect_size": f"human {100 * human_mean:.2f}% vs NTD mean {100 * ntd_mean:.2f}%",
        "decision_rule_met": decision_met,
    }]
    for sp in SPECIES:
        sk = sp["key"]
        kf.append({
            "claim": f"Mean curated partner fraction — {sp['label']}",
            "value": 100 * per_species[sk]["mean_estimate"],
            "unit": "percent of partners",
            "ci": [100 * per_species[sk]["mean_ci"][0], 100 * per_species[sk]["mean_ci"][1]],
            "n": per_species[sk]["n_finite"],
            "method": f"Panel n={per_species[sk]['n_proteins']}; bootstrap over proteins",
        })

    limitations = [
        ("Panels are UniProt reviewed (Swiss-Prot) proteins, which over-represent proteins someone already "
         "studied; the human proteome panel is a seeded subsample of up to 50 eligible entries while "
         "L. infantum includes almost the entire reviewed proteome (46 proteins)."),
        (f"STRING mapping left {sum(mapping_meta[k]['n_unresolved'] for k in mapping_meta)} of "
         f"{sum(mapping_meta[k]['n_input'] for k in mapping_meta)} panel accessions unmapped; "
         f"{run_meta['n_zero_partners']} proteins returned zero partners at limit={PARTNER_LIMIT}; "
         f"{run_meta['n_truncated']} proteins hit the partner cap (required_score=0)."),
        (f"STRING still returns edges with combined score ≥ {run_meta['min_combined_score']:.3f} "
         f"(required_score=0 is not a zero floor). Among {run_meta['n_truncated']} proteins truncated at "
         f"{PARTNER_LIMIT} partners, {run_meta['n_truncated_marginal_combined_ge_0.4']} have the marginal "
         "partner at combined score ≥ 0.4, so the cap can hide curated neighbours for those proteins only."),
        ("Europe PMC accession queries undercount papers that cite gene names only, weakening the "
         "mention-matching sensitivity toward the null."),
        (f"Mapped parasite panels are reference-strain subsets: T. cruzi → STRING taxon "
         f"{run_meta['string_taxa'].get('tcruzi', 'unknown')} (CL Brener), T. brucei → "
         f"{run_meta['string_taxa'].get('tbrucei', 'unknown')} (TREU927); retention after mapping "
         f"was human {mapping_meta['human']['n_input'] - mapping_meta['human']['n_unresolved']}/"
         f"{mapping_meta['human']['n_input']}, T. cruzi "
         f"{mapping_meta['tcruzi']['n_input'] - mapping_meta['tcruzi']['n_unresolved']}/"
         f"{mapping_meta['tcruzi']['n_input']}, L. infantum "
         f"{mapping_meta['linf']['n_input'] - mapping_meta['linf']['n_unresolved']}/"
         f"{mapping_meta['linf']['n_input']}, T. brucei "
         f"{mapping_meta['tbrucei']['n_input'] - mapping_meta['tbrucei']['n_unresolved']}/"
         f"{mapping_meta['tbrucei']['n_input']}."),
        (f"Europe PMC mention bins collapse at zero for parasites (median 0 hits) versus human "
         f"(median {human_epmc_median:.0f} on the analyzed panel), so length×mention matching has limited "
         "common support; matched_delta reports per-bin counts and omits a bootstrap CI when bins are too sparse."),
        ("High escore on conserved parasite proteins (e.g. ribosomal neighbourhoods with zero accession-level "
         "Europe PMC hits) can inflate protein-mean curated fractions; medians and edge-pooled fractions are lower "
         "than means for several species — see per_species in result.json."),
    ]

    result = {
        "slug": "ntd-interaction-evidence-gap",
        "question": ("Across matched protein panels in Trypanosoma cruzi, Leishmania infantum, "
                     "Trypanosoma brucei and Homo sapiens, what fraction of STRING interaction partners "
                     "are supported by curated experimental or database evidence rather than text-mining, "
                     "and how large is the gap versus human?"),
        "status": status,
        "key_findings": kf,
        "data": {
            "sources": [
                {"name": "UniProtKB reviewed entries",
                 "query": "taxonomy_id:{9606,5693,5671,5691} AND reviewed:true; length>=100; panel sample",
                 "n_records": n_proteins, "retrieved_at": retrieved_at},
                {"name": "STRING interaction_partners",
                 "query": f"limit={PARTNER_LIMIT}, required_score=0, species taxon per organism",
                 "n_records": n_partner_edges, "retrieved_at": retrieved_at},
                {"name": "Europe PMC search hitCount",
                 "query": 'quoted UniProt accession per panel protein',
                 "n_records": n_proteins, "retrieved_at": retrieved_at},
            ],
            "n_records_analysed": n_partner_edges,
            "datasets": [
                {"key": "uniprotkb", "title": "UniProtKB (Swiss-Prot reviewed proteomes)",
                 "url": "https://rest.uniprot.org", "n_records": n_proteins},
                {"key": "string", "title": "STRING database REST API v12",
                 "url": "https://string-db.org/api", "n_records": n_partner_edges},
                {"key": "europepmc", "title": "Europe PMC REST search",
                 "url": "https://www.ebi.ac.uk/europepmc/webservices/rest", "n_records": n_proteins},
            ],
            "provenance": {
                "uniprot": uniprot.provenance(),
                "string": string.provenance(),
                "europepmc": epmc.provenance(),
            },
            "panel_meta": panel_meta,
            "uniprot_taxon_tabulation": taxon_tab,
            "median_contrast": {
                "human_median_curated_fraction_pct": 100 * human_median,
                "ntd_mean_of_species_medians_pct": 100 * ntd_median_mean,
                "delta_median_minus_ntd_medians_pp": median_delta_pp,
            },
            "mapping_meta": {k: {"n_input": mapping_meta[k]["n_input"], "n_unresolved": mapping_meta[k]["n_unresolved"],
                                 "resolved_taxa": mapping_meta[k]["resolved_taxa"],
                                 "retention_fraction": (
                                     (mapping_meta[k]["n_input"] - mapping_meta[k]["n_unresolved"])
                                     / mapping_meta[k]["n_input"]
                                     if mapping_meta[k]["n_input"] else float("nan")
                                 )} for k in mapping_meta},
            "run_meta": run_meta,
            "per_species": per_species,
            "matched_delta": matched,
            "spearman_epmc_tscore": rho_by,
        },
        "sensitivity": sensitivities,
        "limitations": limitations,
        "confidence": confidence,
        "figures": [
            {"file": "figures/curated_fraction_by_species.png",
             "caption": "Mean fraction of top STRING partners clearing curated-only score 0.4, with bootstrap 95% intervals."},
            {"file": "figures/curated_fraction_distribution.png",
             "caption": "Per-protein curated partner fractions in each species panel."},
            {"file": "figures/epmc_vs_tscore.png",
             "caption": "Europe PMC mention count versus text-mining (tscore) partner fraction by species."},
        ],
        "countries": ["AR", "BO", "BR", "CL", "CO", "CR", "CU", "DO", "EC", "GT", "HN", "HT", "MX",
                      "NI", "PA", "PE", "PY", "SV", "UY", "VE"],
        "related_work": related,
        "capability_gaps": [],
        "preregistered": True,
        "exploratory": False,
        "runtime_s": round(time.time() - t0, 1),
        "model": "composer-2.5 (autonomous research worker)",
    }
    result["capsule"] = capsule(prereg_path=str(out_dir / "prereg.json"))

    (out_dir / "result.json").write_text(json.dumps(result, indent=2))
    print(f"Wrote {out_dir / 'result.json'} status={status} runtime_s={result['runtime_s']}")


if __name__ == "__main__":
    main()
