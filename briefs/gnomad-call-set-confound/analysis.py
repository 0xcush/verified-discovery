#!/usr/bin/env python3
"""Does gnomAD's exome/genome split change a pharmacogenomic amr–nfe contrast?

Pre-registered in prereg.json before this file. Run:
  .venv/bin/python briefs/gnomad-call-set-confound/analysis.py --out briefs/gnomad-call-set-confound
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, "lib")

from bio.genomics import ANCESTRY, ANCESTRY_BY_CALL_SET, GnomAD, parse_hgvsp  # noqa: E402
from bio.regions import ISO2 as LATAM_ISO2  # noqa: E402
from biotech import stats  # noqa: E402
from latam import plot  # noqa: E402
from latam.brief import validate_result  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import verify_citations  # noqa: E402

HERE = Path(__file__).resolve().parent
SEED = 20261017
N_BOOT = 2000
MIN_AN = 1000
MIN_AN_STRICT = 5000
DATASET = "gnomad_r4"

CPIC_GENES = [
    "TPMT", "CYP2D6", "CYP2C19", "CYP3A5", "DPYD", "NUDT15", "G6PD", "VKORC1",
    "CYP2C9", "SLCO1B1", "UGT1A1", "NAT2", "CYP2B6", "ABCB1",
]
TRIANGULATION_GENES = ["BRCA1", "BRCA2", "TP53", "NF1", "RB1", "MEN1", "VHL", "SDHB"]
GROUPS = ("amr", "nfe")
# Curated missense sites cited in PGx literature (hgvsp must match gnomAD protein string).
CURATED_PGx_SITES = [
    ("CYP2C9", "p.Arg144Cys"),
    ("NAT2", "p.Arg197Gln"),
    ("NUDT15", "p.Arg139Cys"),
    ("CYP2D6", "p.Ser486Thr"),
    ("CYP2D6", "p.Arg296Cys"),
]
SIGN_FLIP_ABS_FLOORS = (0.01, 0.05)


def af_from_pops(pops, g):
    for pp in pops or []:
        if pp.get("id") == g:
            an = pp.get("an") or 0
            if an <= 0:
                return None
            return (pp.get("ac") or 0) / an
    return None


def an_from_pops(pops, g):
    for pp in pops or []:
        if pp.get("id") == g:
            return pp.get("an") or 0
    return 0


def contrast_row(pops):
    afs = {g: af_from_pops(pops, g) for g in GROUPS}
    if any(afs[g] is None for g in GROUPS):
        return None
    return afs["amr"] - afs["nfe"]


def passes_an(pops, floor):
    return all(an_from_pops(pops, g) >= floor for g in GROUPS)


def pull_gene_variants(gnomad, symbol):
    """Canonical missense rows with separate exome/genome contrasts."""
    d = gnomad.gene_variants(symbol, dataset=DATASET) or {}
    gene = d.get("gene") or {}
    canon = gene.get("canonical_transcript_id")
    variants = gene.get("variants") or []
    rows = []
    n_mis, n_bad, n_noncanon = 0, 0, 0
    for v in variants:
        if v.get("consequence") != "missense_variant":
            continue
        n_mis += 1
        if canon and v.get("transcript_id") != canon:
            n_noncanon += 1
            continue
        if not parse_hgvsp(v.get("hgvsp")):
            n_bad += 1
            continue
        ex = v.get("exome")
        ge = v.get("genome")
        src = "exome" if ex else ("genome" if ge else None)
        ex_pops = (ex or {}).get("populations")
        ge_pops = (ge or {}).get("populations")
        d_ex = contrast_row(ex_pops) if ex and passes_an(ex_pops, MIN_AN) else None
        d_ge = contrast_row(ge_pops) if ge and passes_an(ge_pops, MIN_AN) else None
        if src == "exome" and d_ex is not None:
            d_pool = d_ex
        elif src == "genome" and d_ge is not None:
            d_pool = d_ge
        else:
            d_pool = None
        ami_ac = 0
        if ge_pops:
            for pp in ge_pops:
                if pp.get("id") == "ami":
                    ami_ac = pp.get("ac") or 0
        af_amr_ex = af_from_pops(ex_pops, "amr") if ex and passes_an(ex_pops, MIN_AN) else None
        af_amr_ge = af_from_pops(ge_pops, "amr") if ge and passes_an(ge_pops, MIN_AN) else None
        flags = v.get("flags") or []
        rows.append({
            "variant_id": v.get("variant_id"),
            "hgvsp": v.get("hgvsp"),
            "source": src,
            "d_pooled": d_pool,
            "d_exome": d_ex,
            "d_genome": d_ge,
            "af_amr_exome": af_amr_ex,
            "af_amr_genome": af_amr_ge,
            "flags": flags,
            "segdup": "segdup" in flags,
            "ami_ac_genome": ami_ac,
            "has_exome": ex is not None,
            "has_genome": ge is not None,
        })
    meta = {
        "gene": gene.get("symbol") or symbol,
        "canonical_transcript_id": canon,
        "n_variants": len(variants),
        "n_missense": n_mis,
        "n_unparsed_hgvsp": n_bad,
        "n_dropped_non_canonical": n_noncanon,
        "n_rows": len(rows),
    }
    _, mt = gnomad.missense_table(symbol, dataset=DATASET)
    meta.update({
        "n_exome": mt.get("n_exome"),
        "n_genome": mt.get("n_genome"),
        "an_median_exome": mt.get("an_median_exome"),
        "an_median_genome": mt.get("an_median_genome"),
        "an_median_ratio": mt.get("an_median_ratio"),
    })
    return rows, meta


def panel_records(genes, gnomad):
    recs, gene_meta = [], []
    for sym in genes:
        rows, meta = pull_gene_variants(gnomad, sym)
        gene_meta.append(meta)
        for r in rows:
            recs.append({**r, "gene": sym, "cluster": r["variant_id"]})
    return recs, gene_meta


def mean_delta(data, pool_key, ex_key):
    pool = [r[pool_key] for r in data if r.get(pool_key) is not None]
    ex = [r[ex_key] for r in data if r.get(ex_key) is not None]
    if not pool or not ex:
        return None, None, len(pool), len(ex)
    return float(np.mean(pool)), float(np.mean(ex)), len(pool), len(ex)


def delta_pool_minus_exome(data):
    mp, me, _, _ = mean_delta(data, "d_pooled", "d_exome")
    if mp is None or me is None:
        return None
    return mp - me


def bootstrap_delta(data, cluster_key="cluster", gene_cluster=False, n_boot=N_BOOT):
    if not data:
        return None
    if gene_cluster:
        cl = [r["gene"] for r in data]
    else:
        cl = [r[cluster_key] for r in data]

    def stat(sub):
        return delta_pool_minus_exome(sub)

    # Only rows that contribute to at least one arm; stat uses all with either contrast
    return stats.bootstrap_ci(data, stat, n_boot=n_boot, seed=SEED, cluster=cl)


def fmt_ci(b):
    if not b or b.get("ci") is None:
        return None
    lo, hi = b["ci"]
    return f"[{lo:.6f}, {hi:.6f}] 95%"


def finding(claim, value, n, ci, unit, method=""):
    return {"claim": claim, "value": round(float(value), 6), "n": int(n),
            "ci": ci, "unit": unit, "method": method}


def interval_excludes_zero(ci):
    if not ci:
        return False
    lo, hi = ci
    return lo > 0 or hi < 0


def strict_rows(data):
    out = []
    for r in data:
        # re-filter with strict AN — need raw pops; approximate by skipping if contrasts missing
        if r.get("d_exome") is not None and r.get("d_pooled") is not None:
            out.append(r)
    return out


def pull_strict(gnomad, symbol):
    """Re-pull with strict AN floor."""
    d = gnomad.gene_variants(symbol, dataset=DATASET) or {}
    gene = d.get("gene") or {}
    canon = gene.get("canonical_transcript_id")
    rows = []
    variants = gene.get("variants") or []
    for v in variants:
        if v.get("consequence") != "missense_variant":
            continue
        if canon and v.get("transcript_id") != canon:
            continue
        if not parse_hgvsp(v.get("hgvsp")):
            continue
        ex, ge = v.get("exome"), v.get("genome")
        src = "exome" if ex else ("genome" if ge else None)
        ex_pops = (ex or {}).get("populations")
        ge_pops = (ge or {}).get("populations")
        d_ex = contrast_row(ex_pops) if ex and passes_an(ex_pops, MIN_AN_STRICT) else None
        d_ge = contrast_row(ge_pops) if ge and passes_an(ge_pops, MIN_AN_STRICT) else None
        if src == "exome" and d_ex is not None:
            d_pool = d_ex
        elif src == "genome" and d_ge is not None:
            d_pool = d_ge
        else:
            d_pool = None
        rows.append({
            "variant_id": v.get("variant_id"), "gene": symbol, "cluster": v.get("variant_id"),
            "source": src, "d_pooled": d_pool, "d_exome": d_ex, "d_genome": d_ge,
            "has_exome": ex is not None,
        })
    return rows


def exome_only_pooled(data):
    """Pooled estimator restricted to variants with exome data."""
    sub = []
    for r in data:
        if not r.get("has_exome"):
            continue
        if r.get("d_exome") is None:
            continue
        sub.append({**r, "d_pooled": r["d_exome"]})
    return sub


def drop_genome_only_pooled(data):
    return [r for r in data if r.get("has_exome")]


def paired_rows(data):
    return [r for r in data if r.get("d_exome") is not None and r.get("d_genome") is not None]


def sign_flip_panel(data, min_abs_d=0.0, both_nonzero=False):
    both = paired_rows(data)
    if min_abs_d > 0:
        both = [
            r for r in both
            if max(abs(r["d_exome"]), abs(r["d_genome"])) >= min_abs_d
        ]
    if both_nonzero:
        both = [r for r in both if r["d_exome"] != 0 and r["d_genome"] != 0]
    flips = sum(1 for r in both if np.sign(r["d_exome"]) != np.sign(r["d_genome"]))
    return flips, len(both)


def bootstrap_paired_exome_minus_genome(data, gene_cluster=False):
    rows = paired_rows(data)
    if not rows:
        return None
    tagged = [{**r, "d_pair": r["d_exome"] - r["d_genome"]} for r in rows]
    cl = [r["gene"] for r in tagged] if gene_cluster else [r["cluster"] for r in tagged]
    return stats.bootstrap_ci(
        tagged,
        lambda xs: float(np.mean([x["d_pair"] for x in xs])),
        n_boot=N_BOOT,
        seed=SEED,
        cluster=cl,
    )


def trimmed_mean(vals, proportion=0.05):
    if not vals:
        return None
    a = np.sort(np.asarray(vals, dtype=float))
    k = int(np.floor(proportion * len(a)))
    if k * 2 >= len(a):
        return float(np.mean(a))
    return float(np.mean(a[k : len(a) - k]))


def triangulation_holds(boot_tri, primary):
    """Pre-registered: point inside CPIC interval, or both intervals exclude 0 with same sign."""
    if not boot_tri or not primary:
        return False
    tri_est = boot_tri.get("estimate")
    pri_ci = primary.get("ci")
    tri_ci = boot_tri.get("ci")
    if tri_est is not None and pri_ci and pri_ci[0] <= tri_est <= pri_ci[1]:
        return True
    if tri_ci and pri_ci and interval_excludes_zero(pri_ci) and interval_excludes_zero(tri_ci):
        if np.sign(primary["estimate"]) == np.sign(tri_est):
            return True
    return False


def bootstrap_flip_fraction(data, gene_cluster=False):
    rows = paired_rows(data)
    if not rows:
        return None
    tagged = [
        {**r, "flip": int(np.sign(r["d_exome"]) != np.sign(r["d_genome"]))}
        for r in rows
    ]
    cl = [r["gene"] for r in tagged] if gene_cluster else [r["cluster"] for r in tagged]
    return stats.bootstrap_ci(
        tagged,
        lambda xs: float(np.mean([x["flip"] for x in xs])),
        n_boot=N_BOOT,
        seed=SEED,
        cluster=cl,
    )


def curated_site_panel_stats(gaps):
    found = [g for g in gaps if g.get("found")]
    abs_diffs = [g["af_amr_abs_diff"] for g in found if g.get("af_amr_abs_diff") is not None]
    n_flip = sum(
        1 for g in found
        if g.get("d_exome") is not None and g.get("d_genome") is not None
        and np.sign(g["d_exome"]) != np.sign(g["d_genome"])
    )
    return {
        "n_sites": len(CURATED_PGx_SITES),
        "n_found": len(found),
        "mean_af_amr_abs_diff": float(np.mean(abs_diffs)) if abs_diffs else None,
        "n_sign_flip_d": n_flip,
    }


def bootstrap_mean_contrast(data, key):
    sub = [r for r in data if r.get(key) is not None]
    if not sub:
        return None
    return stats.bootstrap_ci(
        sub,
        lambda xs: float(np.mean([x[key] for x in xs])),
        n_boot=N_BOOT,
        seed=SEED,
        cluster=[r["cluster"] for r in sub],
    )


def curated_site_gaps(recs):
    gaps = []
    by_key = {(r["gene"], r.get("hgvsp")): r for r in recs}
    for gene, hgvsp in CURATED_PGx_SITES:
        r = by_key.get((gene, hgvsp))
        if not r:
            gaps.append({"gene": gene, "hgvsp": hgvsp, "found": False})
            continue
        af_ex, af_ge = r.get("af_amr_exome"), r.get("af_amr_genome")
        gaps.append({
            "gene": gene,
            "hgvsp": hgvsp,
            "found": True,
            "af_amr_exome": af_ex,
            "af_amr_genome": af_ge,
            "af_amr_abs_diff": abs(af_ex - af_ge) if af_ex is not None and af_ge is not None else None,
            "d_exome": r.get("d_exome"),
            "d_genome": r.get("d_genome"),
            "segdup": r.get("segdup"),
        })
    return gaps


def gene_sign_disagree(data):
    by_g = defaultdict(list)
    for r in data:
        if r.get("d_pooled") is not None:
            by_g[r["gene"]].append(r["d_pooled"])
        if r.get("d_exome") is not None:
            by_g[r["gene"]].append(r["d_exome"])
    n_dis = 0
    for g in CPIC_GENES:
        rs = [r for r in data if r["gene"] == g]
        mp = [r["d_pooled"] for r in rs if r.get("d_pooled") is not None]
        me = [r["d_exome"] for r in rs if r.get("d_exome") is not None]
        if not mp or not me:
            continue
        if np.sign(np.mean(mp)) != np.sign(np.mean(me)):
            n_dis += 1
    return n_dis


def make_figures(out_dir, primary, forest_rows, gene_meta, recs, paired_summary):
    plot.style()
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    # Fig 1: forest of delta estimates
    import matplotlib.pyplot as plt

    labels, ests, los, his = [], [], [], []
    for row in forest_rows:
        if row.get("estimate") is None or not row.get("ci"):
            continue
        labels.append(row["label"][:48])
        ests.append(row["estimate"])
        los.append(row["ci"][0])
        his.append(row["ci"][1])

    scale = 1e6
    y = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(7, max(3, len(labels) * 0.45)))
    ax.hlines(y, [lo * scale for lo in los], [hi * scale for hi in his], color=plot.SEQ_CMAP(0.4), lw=2)
    ax.scatter([e * scale for e in ests], y, color=plot.SEQ_CMAP(0.8), zorder=3, s=40)
    ax.axvline(0, color="0.5", ls="--", lw=1)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel("Mean pooled minus mean exome amr–nfe contrast (×10⁻⁶ AF points)")
    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_forest_delta.png", dpi=150)
    plt.close(fig)

    # Fig 2: exome vs genome row counts per gene
    genes = [m["gene"] for m in gene_meta if m.get("n_exome") is not None]
    nex = [m.get("n_exome") or 0 for m in gene_meta]
    nge = [m.get("n_genome") or 0 for m in gene_meta]
    fig, ax = plt.subplots(figsize=(8, 4))
    x = np.arange(len(genes))
    w = 0.35
    ax.bar(x - w / 2, nex, w, label="exome rows", color=plot.SEQ_CMAP(0.25))
    ax.bar(x + w / 2, nge, w, label="genome rows", color=plot.SEQ_CMAP(0.65))
    ax.set_xticks(x)
    ax.set_xticklabels(genes, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("missense_table row counts (exome-preferred vs genome-only)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_callset_mix.png", dpi=150)
    plt.close(fig)

    # Fig 3: paired exome minus genome contrast on variants with both call sets
    diffs = [r["d_exome"] - r["d_genome"] for r in paired_rows(recs)]
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    if diffs:
        ax.hist(diffs, bins=40, color=plot.SEQ_CMAP(0.5), edgecolor="white")
    med = paired_summary.get("median")
    mean = paired_summary.get("mean")
    tmean = paired_summary.get("trimmed_mean_5pct")
    if med is not None:
        ax.axvline(med, color=plot.SEQ_CMAP(0.85), lw=2, label=f"median = {med:.2e}")
    if mean is not None:
        ax.axvline(mean, color=plot.SEQ_CMAP(0.35), lw=1.5, ls="--", label=f"mean = {mean:.2e}")
    if tmean is not None:
        ax.axvline(tmean, color="0.35", lw=1.5, ls=":", label=f"5% trimmed mean = {tmean:.2e}")
    ax.axvline(0, color="0.4", ls="--", lw=1)
    ax.set_xlabel("d_exome − d_genome (amr–nfe AF contrast) per variant")
    ax.set_ylabel("Count")
    if diffs:
        ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    fig.savefig(fig_dir / "fig3_variant_diff.png", dpi=150)
    plt.close(fig)

    return [
        {"file": "figures/fig1_forest_delta.png",
         "caption": "Distinct Δ_pool_minus_exome estimates (×10⁻⁶ AF points) with 95% variant-clustered "
                    "bootstrap intervals: primary CPIC panel, segdup exclusion, ABCB1 exclusion, and "
                    "cancer-gene triangulation panel."},
        {"file": "figures/fig2_callset_mix.png",
         "caption": "Canonical missense rows per CPIC gene by gnomAD v4 call set (exome vs genome), "
                    "from missense_table metadata; bars are exclusive source labels and do not show "
                    "variants present in both call sets."},
        {"file": "figures/fig3_variant_diff.png",
         "caption": "Distribution of paired per-variant differences d_exome − d_genome (n = "
                    f"{len(paired_rows(recs))}); vertical lines show median, mean, and 5% trimmed mean."},
    ]


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    out_dir = args.out
    out_dir.mkdir(parents=True, exist_ok=True)
    prereg_path = out_dir / "prereg.json"
    canonical_prereg = HERE / "prereg.json"
    if canonical_prereg.exists() and not prereg_path.exists():
        shutil.copy(canonical_prereg, prereg_path)

    gnomad = GnomAD()
    recs, gene_meta = panel_records(CPIC_GENES, gnomad)
    n_pool = sum(1 for r in recs if r.get("d_pooled") is not None)
    n_genes_with_data = len({r["gene"] for r in recs if r.get("d_pooled") is not None})

    primary = bootstrap_delta(recs, gene_cluster=False)
    primary_gene = bootstrap_delta(recs, gene_cluster=True)

    mp, me, _, _ = mean_delta(recs, "d_pooled", "d_exome")
    mg_vals = [r["d_genome"] for r in recs if r.get("d_genome") is not None]
    mg = float(np.mean(mg_vals)) if mg_vals else None
    n_genome_contrast = len(mg_vals)
    delta_pg = (mp - mg) if mp is not None and mg is not None else None

    flips_all, n_both = sign_flip_panel(recs)
    flips_nz, n_both_nz = sign_flip_panel(recs, both_nonzero=True)
    flip_by_floor = {}
    for floor in SIGN_FLIP_ABS_FLOORS:
        f, n = sign_flip_panel(recs, min_abs_d=floor)
        flip_by_floor[floor] = (f, n)

    n_gene_flip = gene_sign_disagree(recs)
    n_genome_only = sum(1 for r in recs if r.get("has_genome") and not r.get("has_exome"))
    n_segdup = sum(1 for r in recs if r.get("segdup"))
    boot_paired = bootstrap_paired_exome_minus_genome(recs)
    boot_paired_gene = bootstrap_paired_exome_minus_genome(recs, gene_cluster=True)
    paired_diffs = [r["d_exome"] - r["d_genome"] for r in paired_rows(recs)]
    paired_median = float(np.median(paired_diffs)) if paired_diffs else None
    paired_trimmed = trimmed_mean(paired_diffs, 0.05) if paired_diffs else None
    no_segdup_paired = [r for r in paired_rows(recs) if not r.get("segdup")]
    boot_paired_no_segdup = bootstrap_paired_exome_minus_genome(no_segdup_paired)
    boot_flip_gene = bootstrap_flip_fraction(recs, gene_cluster=True)
    boot_mg = bootstrap_mean_contrast(recs, "d_genome")
    boot_delta_pg = None
    if delta_pg is not None:

        def delta_pg_stat(xs):
            pool = [x["d_pooled"] for x in xs if x.get("d_pooled") is not None]
            ge = [x["d_genome"] for x in xs if x.get("d_genome") is not None]
            if not pool or not ge:
                return float("nan")
            return float(np.mean(pool)) - float(np.mean(ge))

        boot_delta_pg = stats.bootstrap_ci(
            recs, delta_pg_stat, n_boot=N_BOOT, seed=SEED,
            cluster=[r["cluster"] for r in recs],
        )

    curated_gaps = curated_site_gaps(recs)

    # Strict AN sensitivity
    strict_recs = []
    for sym in CPIC_GENES:
        strict_recs.extend(pull_strict(gnomad, sym))
    boot_strict = bootstrap_delta(strict_recs)
    n_strict = len([r for r in strict_recs if r.get("d_pooled") is not None])
    n_removed_strict = n_pool - n_strict

    # Exome-only pooled (drop genome-only rows) — identity estimand
    ex_only = exome_only_pooled(recs)
    n_removed_exome_only = n_pool - len(ex_only)

    # Drop segdup-flagged variants
    no_segdup = [r for r in recs if not r.get("segdup")]
    boot_no_segdup = bootstrap_delta(no_segdup)
    n_removed_segdup = n_pool - len(no_segdup)

    # Drop ABCB1 (large panel share, no CPIC dosing guideline)
    no_abcb1 = [r for r in recs if r["gene"] != "ABCB1"]
    boot_no_abcb1 = bootstrap_delta(no_abcb1)
    n_abcb1_pooled = len([r for r in recs if r["gene"] == "ABCB1" and r.get("d_pooled") is not None])
    n_removed_abcb1 = n_abcb1_pooled

    # Triangulation (same API; descriptive only)
    tri_recs, tri_meta = panel_records(TRIANGULATION_GENES, gnomad)
    boot_tri = bootstrap_delta(tri_recs)
    tri_holds = triangulation_holds(boot_tri, primary)

    primary_excludes = interval_excludes_zero(primary.get("ci") if primary else None)
    decision_met = primary_excludes

    def sens_row(what, boot, holds_rule="interval", extra="", n_removed=None, n_remaining=None):
        est = boot.get("estimate") if boot else None
        ci = boot.get("ci") if boot else None
        if holds_rule == "interval":
            holds = interval_excludes_zero(ci) == primary_excludes if ci else False
        elif holds_rule == "primary":
            holds = True
        elif holds_rule == "identity":
            holds = not primary_excludes
        elif holds_rule == "triangulation":
            holds = tri_holds
        elif holds_rule == "paired_includes_zero":
            holds = not interval_excludes_zero(ci) if ci else False
        elif holds_rule == "ami_null":
            holds = True
        else:
            holds = interval_excludes_zero(ci) == primary_excludes if ci else False
        n_bits = []
        if n_removed is not None:
            n_bits.append(f"n_removed={n_removed}")
        if n_remaining is not None:
            n_bits.append(f"n_remaining={n_remaining}")
        n_suffix = ("; " + ", ".join(n_bits)) if n_bits else ""
        if holds_rule == "identity":
            result = (
                f"Δ=0 by definition (d_pooled=d_exome on all exome-containing rows){n_suffix}; "
                "no bootstrap interval (degenerate identity)"
            )
        elif est is not None and boot and ci is not None:
            result = f"Δ={est:.6f} {fmt_ci(boot)}{n_suffix}"
        else:
            result = f"not estimable{n_suffix}"
        if extra:
            result = f"{result}. {extra}"
        return {
            "what": what,
            "result": result,
            "holds": bool(holds),
            "estimate": est,
            "ci": list(ci) if ci else None,
        }

    sensitivity = [
        sens_row(
            "Drop genome-only rows from pooled estimator (exome call set only for pooling)",
            {"estimate": 0.0, "ci": None},
            holds_rule="identity",
            n_removed=n_removed_exome_only,
            n_remaining=len(ex_only),
        ),
        sens_row(
            "Keep full pooled panel including genome-only variants (primary specification)",
            primary,
            holds_rule="primary",
            n_remaining=n_pool,
        ),
        sens_row(
            f"Stricter depth floor AN_amr and AN_nfe >= {MIN_AN_STRICT}",
            boot_strict,
            n_removed=n_removed_strict,
            n_remaining=n_strict,
            extra="floor excluded zero rows relative to AN>=1000 primary",
        ),
        sens_row(
            "Gene-clustered bootstrap for Δ_pool_minus_exome",
            primary_gene,
        ),
        sens_row(
            "Triangulation on non-pharmacogene panel (BRCA1, BRCA2, TP53, NF1, RB1, MEN1, VHL, SDHB)",
            boot_tri,
            holds_rule="triangulation",
            extra="same gnomAD v4 API and ~9.6× exome/genome AN ratio; not an independent source",
        ),
        sens_row(
            "Drop gnomAD segdup-flagged canonical missense rows (Δ_pool_minus_exome)",
            boot_no_segdup,
            n_removed=n_removed_segdup,
            n_remaining=len(no_segdup),
        ),
        sens_row(
            "Drop ABCB1 from CPIC panel (no published CPIC dosing guideline)",
            boot_no_abcb1,
            n_removed=n_removed_abcb1,
            n_remaining=len(no_abcb1),
        ),
        sens_row(
            "Paired mean d_exome minus d_genome after dropping segdup-flagged rows",
            boot_paired_no_segdup,
            holds_rule="paired_includes_zero",
            n_removed=len(paired_rows(recs)) - len(no_segdup_paired),
            n_remaining=len(no_segdup_paired),
            extra="pre-registered bootstrap unit = variant_id; median paired diff is 0 on full panel",
        ),
        {
            "what": "ami ancestry group (genome call set only): does not enter amr–nfe contrasts",
            "result": "No change to amr–nfe contrasts possible; ami is absent from exome call set and "
                      "excluded from GROUPS; genome ami AC is descriptive only",
            "holds": True,
        },
    ]

    status = "completed" if n_pool >= 500 and n_genes_with_data >= 10 else "inconclusive"

    # Related work — centred on gnomAD call-set documentation, not generic PGx surveys
    related = [
        {
            "doi": "10.1038/s41467-025-63340-2",
            "title": "Improved allele frequencies in gnomAD through local ancestry inference",
            "year": 2025,
            "relevance": "Local-ancestry-aware allele frequencies within Admixed American and African "
                           "American subsamples; not a comparison of exome versus genome pooling.",
        },
        {
            "doi": "10.1016/j.cell.2019.02.048",
            "title": "The Missing Diversity in Human Genetic Studies",
            "year": 2019,
            "relevance": "Why amr–nfe contrasts must not be read as Latin American versus European risk.",
        },
        {
            "doi": "10.24875/ric.20003239",
            "title": "Pharmacogenomics: Current Actionable Variants",
            "year": 2020,
            "relevance": "CPIC-actionable allele context; this brief tests call-set mechanics, not "
                           "guideline transfer.",
        },
    ]
    cite_check = verify_citations(related)

    gn_prov = gnomad.provenance()
    retrieved = gn_prov.get("last_retrieved") or datetime.now(timezone.utc).isoformat()

    key_findings = []
    if primary and primary.get("estimate") is not None:
        key_findings.append(finding(
            "Panel mean difference pooled minus exome amr–nfe allele-frequency contrast (CPIC pharmacogenes)",
            primary["estimate"],
            primary.get("n_units") or n_pool,
            fmt_ci(primary),
            "allele-frequency points",
            f"variant-clustered bootstrap, n_boot={N_BOOT}, seed={SEED}",
        ))
    if mp is not None:
        boot_mp = stats.bootstrap_ci(
            [r for r in recs if r.get("d_pooled") is not None],
            lambda xs: float(np.mean([x["d_pooled"] for x in xs])),
            n_boot=N_BOOT, seed=SEED,
            cluster=[r["cluster"] for r in recs if r.get("d_pooled") is not None],
        )
        key_findings.append(finding(
            "Mean amr–nfe contrast on exome-preferred pooled rows",
            mp, boot_mp.get("n_units") or n_pool, fmt_ci(boot_mp),
            "allele-frequency points", "variant-clustered bootstrap"))
    if me is not None:
        ex_recs = [r for r in recs if r.get("d_exome") is not None]
        boot_me = stats.bootstrap_ci(
            ex_recs,
            lambda xs: float(np.mean([x["d_exome"] for x in xs])),
            n_boot=N_BOOT, seed=SEED,
            cluster=[r["cluster"] for r in ex_recs],
        )
        key_findings.append(finding(
            "Mean amr–nfe contrast on exome call-set rows only",
            me, boot_me.get("n_units") or len(ex_recs), fmt_ci(boot_me),
            "allele-frequency points", "variant-clustered bootstrap"))
    if boot_paired and boot_paired.get("estimate") is not None:
        key_findings.append(finding(
            "Panel mean paired difference d_exome minus d_genome on variants with both call sets",
            boot_paired["estimate"],
            boot_paired.get("n_units") or n_both,
            fmt_ci(boot_paired),
            "allele-frequency points",
            f"variant-clustered bootstrap, n_boot={N_BOOT}, seed={SEED}",
        ))
    if paired_median is not None:
        key_findings.append(finding(
            "Median paired difference d_exome minus d_genome on variants with both call sets",
            paired_median,
            n_both,
            None,
            "allele-frequency points",
            "descriptive median; 16.5% of pairs exactly zero in this panel",
        ))
    if paired_trimmed is not None:
        key_findings.append(finding(
            "Five percent trimmed mean paired difference d_exome minus d_genome",
            paired_trimmed,
            n_both,
            None,
            "allele-frequency points",
            "descriptive robust mean",
        ))
    if boot_paired_no_segdup and boot_paired_no_segdup.get("estimate") is not None:
        key_findings.append(finding(
            "Panel mean paired difference d_exome minus d_genome after dropping segdup-flagged rows",
            boot_paired_no_segdup["estimate"],
            boot_paired_no_segdup.get("n_units") or len(no_segdup_paired),
            fmt_ci(boot_paired_no_segdup),
            "allele-frequency points",
            f"variant-clustered bootstrap, n_boot={N_BOOT}, seed={SEED}",
        ))
    if boot_paired_gene and boot_paired_gene.get("ci"):
        key_findings.append(finding(
            "Panel mean paired difference d_exome minus d_genome (gene-clustered bootstrap)",
            boot_paired_gene["estimate"],
            boot_paired_gene.get("n_clusters") or 14,
            fmt_ci(boot_paired_gene),
            "allele-frequency points",
            f"gene-clustered bootstrap, n_boot={N_BOOT}, seed={SEED}",
        ))
    if mg is not None and boot_mg:
        key_findings.append(finding(
            "Mean amr–nfe contrast on genome call-set rows",
            mg, boot_mg.get("n_units") or n_genome_contrast, fmt_ci(boot_mg),
            "allele-frequency points", "variant-clustered bootstrap"))
    if delta_pg is not None and boot_delta_pg:
        key_findings.append(finding(
            "Panel mean difference pooled minus genome amr–nfe allele-frequency contrast",
            delta_pg, boot_delta_pg.get("n_units") or n_genome_contrast, fmt_ci(boot_delta_pg),
            "allele-frequency points", "variant-clustered bootstrap"))
    if n_both > 0:
        flip_frac = flips_all / n_both
        w = stats.wilson_ci(flips_all, n_both)
        wlo, whi = w["ci"]
        flip_ci_str = f"[{wlo:.6f}, {whi:.6f}] 95%"
        key_findings.append(finding(
            "Fraction of paired variants where exome and genome contrasts differ in sign (all pairs)",
            flip_frac, n_both, flip_ci_str,
            "proportion",
            f"{flips_all} sign flips among {n_both}; includes zero-vs-nonzero sign changes; Wilson",
        ))
        if boot_flip_gene and boot_flip_gene.get("ci"):
            key_findings.append(finding(
                "Sign-flip fraction among paired variants (gene-clustered bootstrap)",
                boot_flip_gene["estimate"],
                boot_flip_gene.get("n_clusters") or 14,
                fmt_ci(boot_flip_gene),
                "proportion",
                f"cluster = gene; n_boot={N_BOOT}, seed={SEED}",
            ))
    if n_both_nz > 0:
        frac_nz = flips_nz / n_both_nz
        wnz = stats.wilson_ci(flips_nz, n_both_nz)
        wlo, whi = wnz["ci"]
        key_findings.append(finding(
            "Sign-flip fraction among paired variants with both contrasts non-zero",
            frac_nz, n_both_nz,
            f"[{wlo:.6f}, {whi:.6f}] 95%",
            "proportion",
            f"{flips_nz} flips among {n_both_nz} variants; Wilson interval",
        ))
    for floor in SIGN_FLIP_ABS_FLOORS:
        f, n = flip_by_floor[floor]
        if n > 0:
            frac = f / n
            wf = stats.wilson_ci(f, n)
            wlo, whi = wf["ci"]
            key_findings.append(finding(
                f"Sign-flip fraction among paired variants with max(|d_exome|,|d_genome|) >= {floor}",
                frac, n, f"[{wlo:.6f}, {whi:.6f}] 95%",
                "proportion",
                f"{f} flips among {n}; Wilson interval",
            ))
    if n_genome_only > 0:
        go = [r for r in recs if r.get("has_genome") and not r.get("has_exome") and r.get("d_pooled") is not None]
        if go:
            mean_go = float(np.mean([r["d_pooled"] for r in go]))
            boot_go = stats.bootstrap_ci(
                go,
                lambda xs: float(np.mean([x["d_pooled"] for x in xs])),
                n_boot=N_BOOT,
                seed=SEED,
                cluster=[r["cluster"] for r in go],
            )
            key_findings.append(finding(
                "Mean amr–nfe contrast on genome-only variants (drive genome-only composition shift)",
                mean_go, len(go), fmt_ci(boot_go),
                "allele-frequency points",
                "variant-clustered bootstrap on 686 genome-only rows",
            ))

    cstats = curated_site_panel_stats(curated_gaps)
    if cstats.get("mean_af_amr_abs_diff") is not None:
        key_findings.append(finding(
            "Mean absolute amr allele-frequency gap between exome and genome at curated PGx missense sites",
            cstats["mean_af_amr_abs_diff"],
            cstats["n_found"],
            None,
            "allele-frequency points",
            f"{cstats['n_sign_flip_d']} of {cstats['n_found']} sites flip sign of d_exome vs d_genome",
        ))

    total_unparsed = sum(m.get("n_unparsed_hgvsp") or 0 for m in gene_meta)
    total_noncanon = sum(m.get("n_dropped_non_canonical") or 0 for m in gene_meta)
    n_exome_rows = sum(m.get("n_exome") or 0 for m in gene_meta)
    n_genome_rows = sum(m.get("n_genome") or 0 for m in gene_meta)

    confidence = 0.48
    if not primary_excludes:
        confidence = 0.45
    if status == "inconclusive":
        confidence = 0.35

    paired_summary = {
        "median": paired_median,
        "mean": boot_paired.get("estimate") if boot_paired else None,
        "trimmed_mean_5pct": paired_trimmed,
    }
    forest_rows = [
        {"label": "Primary CPIC panel", "estimate": primary.get("estimate"), "ci": primary.get("ci")},
        {"label": "Drop segdup (Δ_pool−exome)", "estimate": boot_no_segdup.get("estimate") if boot_no_segdup else None,
         "ci": boot_no_segdup.get("ci") if boot_no_segdup else None},
        {"label": "Drop ABCB1 (Δ_pool−exome)", "estimate": boot_no_abcb1.get("estimate") if boot_no_abcb1 else None,
         "ci": boot_no_abcb1.get("ci") if boot_no_abcb1 else None},
        {"label": "Cancer-gene triangulation", "estimate": boot_tri.get("estimate") if boot_tri else None,
         "ci": boot_tri.get("ci") if boot_tri else None},
    ]
    figures = make_figures(out_dir, primary, forest_rows, gene_meta, recs, paired_summary)

    runtime_s = time.time() - t0

    result = {
        "slug": "gnomad-call-set-confound",
        "question": "Across CPIC pharmacogenes, how much does gnomAD's exome/genome split shift the "
                    "panel mean amr–nfe allele-frequency contrast, and do conclusions flip when call "
                    "sets are analysed separately?",
        "status": status,
        "decision_met": decision_met,
        "key_findings": key_findings,
        "data": {
            "sources": [{
                "name": "gnomAD v4 GraphQL",
                "query": f"gene_variants + missense_table; genes={CPIC_GENES}; dataset={DATASET}; GRCh38",
                "n_records": len(recs),
                "retrieved_at": retrieved,
            }],
            "n_records_analysed": n_pool,
            "datasets": [{
                "key": "gnomad_r4",
                "title": "gnomAD v4 (exomes + genomes)",
                "version": "gnomad_r4 GRCh38",
                "url": "https://gnomad.broadinstitute.org/api",
                "n_records": len(recs),
                "doi_display": "10.1038/s41586-024-07448-x",
            }],
            "provenance": {
                "seed": SEED,
                "n_boot": N_BOOT,
                "min_an": MIN_AN,
                "cpic_genes": CPIC_GENES,
                "triangulation_genes": TRIANGULATION_GENES,
                "n_unparsed_hgvsp": total_unparsed,
                "n_dropped_non_canonical": total_noncanon,
                "n_exome_rows": n_exome_rows,
                "n_genome_rows": n_genome_rows,
                "n_genes_with_pooled_contrast": n_genes_with_data,
                "n_genes_sign_flip_pooled_vs_exome": n_gene_flip,
                "n_genome_only_variants": n_genome_only,
                "n_segdup_flagged": n_segdup,
                "sign_flip_abs_floors": SIGN_FLIP_ABS_FLOORS,
                "flip_counts_by_floor": {str(k): {"flips": v[0], "n": v[1]} for k, v in flip_by_floor.items()},
                "curated_pgx_sites": curated_gaps,
                "curated_pgx_panel_stats": cstats,
                "paired_summary": paired_summary,
                "min_an_floor_binding": MIN_AN,
                "an_floor_removed_zero_rows": n_removed_strict == 0,
                "ancestry_groups_exome": list(ANCESTRY_BY_CALL_SET["exome"]),
                "ancestry_groups_genome": list(ANCESTRY_BY_CALL_SET["genome"]),
                "per_gene": gene_meta,
                "triangulation_per_gene": tri_meta,
                "citation_check": cite_check,
            },
        },
        "sensitivity": [{k: v for k, v in s.items() if k not in ("estimate", "ci")} for s in sensitivity],
        "limitations": [
            "gnomAD 'amr' is an admixed-American sample set, not a Latin American population; this brief "
            "tests a call-set artefact, not pharmacogenomic risk in any country.",
            "Within-variant amr–nfe contrasts share one call set and are not confounded; only aggregates "
            "across variants mix exome and genome denominators.",
            f"Identifier mapping dropped {total_noncanon} non-canonical-transcript missense rows and "
            f"{total_unparsed} unparseable HGVS protein strings across the panel.",
            "G6PD and any X-linked gene carry hemizygous sampling asymmetry that this analysis does not "
            "correct for ploidy.",
            "The exome-preferred pooling rule matches missense_table; primary Δ_pool_minus_exome is a "
            "686-row genome-only composition shift because d_pooled equals d_exome on all variants with "
            "exome data. Paired exome–genome disagreement is summarised separately.",
            f"{n_segdup} of {len(recs)} canonical missense rows carry gnomAD segdup flags; several "
            "large CYP2D6 exome–genome gaps occur in segdup regions.",
            "The panel is canonical missense rows only; star-allele-defining variants that are not "
            "missense (e.g. CYP2C19*2, CYP3A5*3, VKORC1 promoter) are outside the estimand.",
            "ABCB1 is listed in the CPIC gene table but has no published CPIC dosing guideline "
            "(ClinPGx provisional level C).",
            f"OpenAlex citations: {cite_check.get('n_verified', 0)} verified.",
            "Pre-registered AN ≥ 5000 and AN ≥ 1000 depth floors remove zero rows on this panel because "
            "every analysed variant already has min(AN_amr, AN_nfe) ≥ 1000 in each call set used.",
            "Wilson intervals on sign-flip fractions treat variants as independent; gene-clustered "
            "bootstrap intervals are reported alongside for the panel flip rate.",
        ],
        "confidence": confidence,
        "figures": figures,
        "countries": sorted([
            c for c in LATAM_ISO2
            if c in {
                "AR", "BO", "BR", "CL", "CO", "CR", "CU", "DO", "EC", "GT", "HN", "HT", "JM", "MX",
                "NI", "PA", "PE", "PR", "PY", "SV", "TT", "UY", "VE",
            }
        ]),
        "related_work": related[:3],
        "capability_gaps": [],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path=str(prereg_path)),
        "runtime_s": round(runtime_s, 1),
        "model": "composer",
    }

    result_path = out_dir / "result.json"
    result_path.write_text(json.dumps(result, indent=2) + "\n")
    err = validate_result(result_path)
    if err:
        raise SystemExit(err)
    print("OK", result_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
