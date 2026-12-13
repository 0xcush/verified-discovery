#!/usr/bin/env python3
"""Does an ESM-2 masked-marginal variant-effect score carry the same information about allele
frequency in gnomAD's Admixed American (amr) group as in the Non-Finnish European (nfe) group?

Design (pre-registered in prereg.json, written before this file):
  * 16 pharmacogenes / clinically actionable genes, fixed in advance, each short enough for ESM-2.
  * gnomAD v4 missense variants on the canonical transcript, with per-ancestry allele counts.
  * ESM-2 (35M) masked-marginal score, log p(mt) - log p(wt), against the UniProt canonical sequence.
    The library refuses any variant whose asserted wild-type residue is absent; that rate is reported.
  * The confounder is depth, not ancestry: nfe carries ~25x the allele number of amr in gnomAD v4, so
    an unmatched slope comparison measures frequency resolution. Every variant's allele counts are
    hypergeometrically downsampled to min(AN_amr, AN_nfe) so both groups share one detection floor.
  * Primary metric: slope_amr - slope_nfe of score on log10 depth-matched allele frequency, with a
    95% percentile bootstrap resampling whole genes and scoring both groups on the same resample
    (paired at the cluster level).

Everything random is seeded from SEED. Run:
    .venv/bin/python briefs/plm-variant-ancestry-bias/analysis.py --out briefs/plm-variant-ancestry-bias
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, "lib")

from bio.genomics import ANCESTRY, GnomAD                      # noqa: E402
from bio.targets import UniProt                                # noqa: E402
from biotech import plm, stats                                 # noqa: E402
from latam import plot                                         # noqa: E402
from latam.brief import validate_result                        # noqa: E402
from latam.capsule import capsule                              # noqa: E402

SEED = 20261016
N_BOOT = 1500           # clustered resamples for every slope interval
N_BOOT_RHO = 600        # the rank statistic costs ~8x a slope, so the secondary metric gets fewer
N_BOOT_FIG = 300
MODEL = "esm2_t12_35M_UR50D"
DATASET_V4 = "gnomad_r4"
DATASET_V3 = "gnomad_r3"
MAX_REJECT_RATE = 0.20          # pre-registered isoform-disagreement cut
MIN_GENE_VARIANTS = 10          # per-gene panel in figure 3 only; not a filter on the estimate

GENES = ["TPMT", "NUDT15", "VKORC1", "TTR", "SOD1", "VHL", "OTC", "SDHB",
         "HFE", "NAT2", "G6PD", "STK11", "SERPINA1", "CYP3A5", "CYP2C19", "CYP2C9"]
GROUPS = ("amr", "nfe", "afr")


# --------------------------------------------------------------------------- data


def ac_of(row, g):
    return (row["pop"].get(g) or {}).get("ac") or 0


def an_of(row, g):
    return (row["pop"].get(g) or {}).get("an") or 0


def pull(dataset, genes, sequences, score_cache=None, allowed_pos=None):
    """gnomAD missense variants for `genes`, scored by ESM-2 against the UniProt sequence.

    `allowed_pos` (gene -> set of positions) restricts scoring to positions already computed, which is
    how the v3 triangulation stays inside the compute budget; the number dropped is returned.
    """
    gn = GnomAD()
    recs, meta = [], {}
    for sym in genes:
        seq = sequences[sym]
        rows, m = gn.missense_table(sym, dataset=dataset)
        sel = [r for r in rows if any(ac_of(r, g) > 0 for g in GROUPS)]
        n_outside = 0
        if allowed_pos is not None:
            keep = [r for r in sel if r["pos"] in allowed_pos.get(sym, set())]
            n_outside = len(sel) - len(keep)
            sel = keep
        scored, rejected, _ = plm.score_variants(
            seq, [(r["pos"], r["wt"], r["mt"]) for r in sel], model=MODEL)
        smap = {(s["pos"], s["wt"], s["mt"]): s["score"] for s in scored}
        for r in sel:
            k = (r["pos"], r["wt"], r["mt"])
            if k not in smap:
                continue
            recs.append({"gene": sym, "variant_id": r["variant_id"], "pos": r["pos"],
                         "wt": r["wt"], "mt": r["mt"], "source": r["source"],
                         "score": smap[k],
                         "ac": {g: ac_of(r, g) for g in GROUPS},
                         "an": {g: an_of(r, g) for g in GROUPS}})
        meta[sym] = {"uniprot_len": len(seq), "n_variants_total": m["n_variants"],
                     "n_missense": m["n_missense"], "n_non_canonical_dropped": m["n_dropped_non_canonical"],
                     "n_unparsed_hgvsp": m["n_unparsed_hgvsp"], "n_selected": len(sel),
                     "n_scored": len(scored), "n_rejected_wt_mismatch": len(rejected),
                     "n_outside_scored_positions": n_outside,
                     "reject_rate": (len(rejected) / len(sel)) if sel else 0.0,
                     "canonical_transcript_id": m["canonical_transcript_id"]}
    return recs, meta


# --------------------------------------------------------------------------- estimation


def depth_match(recs, g, ref, rng):
    """Hypergeometrically thin both groups to a common allele number per variant."""
    out = []
    for r in recs:
        an_g, an_r = r["an"][g], r["an"][ref]
        n = min(an_g, an_r)
        if n <= 0:
            continue
        a_g, a_r = min(r["ac"][g], an_g), min(r["ac"][ref], an_r)
        d_g = a_g if an_g == n else int(rng.hypergeometric(a_g, an_g - a_g, n))
        d_r = a_r if an_r == n else int(rng.hypergeometric(a_r, an_r - a_r, n))
        out.append({**r, "n_match": n, "d_g": d_g, "d_ref": d_r})
    return out


def raw_pair(recs, g, ref):
    """The unmatched comparison: each group keeps its own allele number."""
    out = []
    for r in recs:
        if r["an"][g] <= 0 or r["an"][ref] <= 0:
            continue
        out.append({**r, "n_g": r["an"][g], "n_r": r["an"][ref],
                    "d_g": r["ac"][g], "d_r": r["ac"][ref]})
    return out


def _slope(x, y):
    """OLS slope of y on x, written out so the bootstrap can afford thousands of resamples."""
    if x.size < 5:
        return float("nan")
    xm = x.mean()
    vx = float(((x - xm) ** 2).sum())
    if vx <= 0:
        return float("nan")
    return float(((x - xm) * (y - y.mean())).sum() / vx)


def _corr(a, b):
    a = a - a.mean()
    b = b - b.mean()
    d = math.sqrt(float((a * a).sum()) * float((b * b).sum()))
    return float((a * b).sum() / d) if d > 0 else float("nan")


def _rho(x, y):
    from scipy.stats import rankdata
    if x.size < 5:
        return float("nan")
    return _corr(rankdata(x), rankdata(y))


class Panel:
    """Allele frequencies and ESM-2 scores as aligned arrays, indexed by row number.

    The bootstrap resamples row indices (grouped by gene), so every statistic is array arithmetic
    rather than a pass over dictionaries; that is what makes a 2000-resample clustered interval on
    six statistics affordable here.
    """

    def __init__(self, recs, matched=True):
        self.recs = recs
        self.genes = [r["gene"] for r in recs]
        self.idx = list(range(len(recs)))
        self.y = np.array([r["score"] for r in recs], float)
        if matched:
            cg = np.array([r["d_g"] for r in recs], float)
            cr = np.array([r["d_ref"] for r in recs], float)
            ng = nr = np.array([r["n_match"] for r in recs], float)
        else:
            cg = np.array([r["d_g"] for r in recs], float)
            cr = np.array([r["d_r"] for r in recs], float)
            ng = np.array([r["n_g"] for r in recs], float)
            nr = np.array([r["n_r"] for r in recs], float)
        self.cg, self.cr = cg, cr
        with np.errstate(divide="ignore", invalid="ignore"):
            self.xg = np.log10(np.where(cg > 0, cg / ng, np.nan))
            self.xr = np.log10(np.where(cr > 0, cr / nr, np.nan))

    def arrays(self, side, min_ac=1, idx=None, with_genes=False):
        i = self.idx if idx is None else idx
        i = np.asarray(i, int)
        c = self.cg if side == "g" else self.cr
        x = self.xg if side == "g" else self.xr
        keep = i[c[i] >= min_ac]
        if with_genes:
            return x[keep], self.y[keep], [self.genes[j] for j in keep]
        return x[keep], self.y[keep]

    def n_obs(self, side, min_ac=1):
        c = self.cg if side == "g" else self.cr
        return int((c >= min_ac).sum())

    def stat(self, kind, side, min_ac=1):
        fn = _slope if kind == "slope" else _rho

        def f(idx):
            if side == "delta":
                return (fn(*self.arrays("g", min_ac, idx)) - fn(*self.arrays("r", min_ac, idx)))
            return fn(*self.arrays(side, min_ac, idx))

        return f

    def boot(self, kind, side, min_ac=1, n_boot=N_BOOT):
        return stats.bootstrap_ci(self.idx, self.stat(kind, side, min_ac), n_boot=n_boot,
                                  seed=SEED, cluster=self.genes)



def fmt_ci(b, nd=4):
    return f"[{b['ci'][0]:.{nd}f}, {b['ci'][1]:.{nd}f}] 95%"


def exome_only(recs):
    return [r for r in recs if r.get("source") == "exome"]


def median_an(recs, g):
    if not recs:
        return float("nan")
    return float(np.median([r["an"][g] for r in recs]))


def boot_delta_gene_redraw(recs, g, ref, seed=SEED, n_boot=N_BOOT):
    """Gene-clustered bootstrap where each resample also redraws hypergeometric thinning."""
    genes = sorted({r["gene"] for r in recs})
    by_gene = {sym: [r for r in recs if r["gene"] == sym] for sym in genes}
    if not genes:
        return {"estimate": float("nan"), "ci": (float("nan"), float("nan")),
                "method": "percentile bootstrap, 0 resamples, resampled by cluster"}

    def delta_on_draw(rng):
        drawn = rng.choice(genes, size=len(genes), replace=True)
        pooled = []
        for sym in drawn:
            pooled.extend(by_gene[sym])
        matched = depth_match(pooled, g, ref, rng)
        p = Panel(matched)
        return p.stat("slope", "delta")(p.idx)

    point_rng = np.random.default_rng(seed)
    point = delta_on_draw(point_rng)
    boot_rng = np.random.default_rng(seed + 17)
    draws = [delta_on_draw(boot_rng) for _ in range(n_boot)]
    draws = [d for d in draws if math.isfinite(d)]
    if len(draws) < 10:
        ci = (float("nan"), float("nan"))
    else:
        lo, hi = np.percentile(draws, [2.5, 97.5])
        ci = (float(lo), float(hi))
    return {
        "estimate": float(point),
        "ci": ci,
        "method": f"percentile bootstrap, {n_boot} resamples, resampled by cluster, "
                  "hypergeometric thinning redrawn on every resample",
        "n_clusters": len(genes),
    }


# --------------------------------------------------------------------------- figures


def fig_binned(P, out):
    """Mean ESM-2 score against depth-matched allele frequency, by ancestry group."""
    plot.style()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    edges = np.array([-5.5, -4.5, -4.0, -3.5, -3.0, -2.5, -2.0, -1.0, 0.0])
    centres = (edges[:-1] + edges[1:]) / 2
    colours = {"amr": plot.SERIES[1], "nfe": plot.SERIES[0]}
    for side, label, group in (("g", "Admixed American (amr)", "amr"),
                               ("r", "Non-Finnish European (nfe)", "nfe")):
        xs, ys, gs = P.arrays(side, with_genes=True)
        mx, lo, hi, cx = [], [], [], []
        for i in range(len(edges) - 1):
            m = (xs >= edges[i]) & (xs < edges[i + 1])
            if m.sum() < 8:
                continue
            vals = ys[m].tolist()
            cl = [g for g, keep in zip(gs, m) if keep]
            b = stats.bootstrap_ci(vals, lambda d: float(np.mean(d)),
                                   n_boot=N_BOOT_FIG, seed=SEED, cluster=cl)
            cx.append(centres[i]); mx.append(b["estimate"]); lo.append(b["ci"][0]); hi.append(b["ci"][1])
        ax.errorbar(cx, mx, yerr=[np.array(mx) - np.array(lo), np.array(hi) - np.array(mx)],
                    fmt="o-", color=colours[group], capsize=3, label=label)
        if len(cx) > 1:
            ax.annotate(label, (cx[-1], mx[-1]), textcoords="offset points", xytext=(6, 4),
                        color=colours[group], fontsize=9, ha="left")
    ax.set_xlabel("log10 allele frequency, depth-matched to min(AN_amr, AN_nfe)")
    ax.set_ylabel("ESM-2 masked-marginal score (nats)")
    ax.set_title("Variant-effect score against depth-matched allele frequency")
    ax.margins(x=0.12)
    return plot.save(fig, out / "fig1_score_vs_af.png")


def fig_forest(entries, out):
    plot.style()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.4, 0.55 * len(entries) + 1.8))
    ys = np.arange(len(entries))[::-1]
    for y, (label, est, lo, hi) in zip(ys, entries):
        ax.plot([lo, hi], [y, y], color=plot.MUTED, lw=2)
        ax.plot([est], [y], "o", color=plot.SERIES[0])
    ax.axvline(0, color=plot.SERIES[1], lw=1.2, ls="--")
    ax.set_yticks(ys)
    ax.set_yticklabels([e[0] for e in entries], fontsize=9)
    ax.set_xlabel("slope difference (nats per decade of allele frequency)")
    ax.set_title("Slope difference and its 95% interval under every specification")
    ax.grid(axis="x")
    return plot.save(fig, out / "fig2_forest.png")


def fig_per_gene(per_gene, pooled, out):
    plot.style()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    names = [g for g, _, _, _, _ in per_gene]
    vals = [d for _, d, _, _, _ in per_gene]
    ns = [n for _, _, n, _, _ in per_gene]
    los = [lo for _, _, _, lo, _ in per_gene]
    his = [hi for _, _, _, _, hi in per_gene]
    order = np.argsort(vals)
    xs = np.arange(len(names))
    for i, o in enumerate(order):
        ax.plot([xs[i], xs[i]], [los[o], his[o]], color=plot.MUTED, lw=1.5, zorder=2)
    sc = ax.scatter(xs, [vals[i] for i in order], c=[ns[i] for i in order],
                    cmap=plot.SEQ_CMAP, s=70, zorder=3, edgecolor=plot.INK, linewidth=0.4)
    ax.axhspan(pooled["ci"][0], pooled["ci"][1], color=plot.SERIES[0], alpha=0.14, zorder=0)
    ax.axhline(pooled["estimate"], color=plot.SERIES[0], lw=1.6, zorder=1)
    ax.axhline(0, color=plot.SERIES[1], lw=1.1, ls="--", zorder=1)
    ax.annotate("pooled estimate and 95% interval", (len(names) - 1, pooled["estimate"]),
                textcoords="offset points", xytext=(-6, 8), ha="right",
                color=plot.SERIES[0], fontsize=9)
    ax.set_xticks(xs)
    ax.set_xticklabels([names[i] for i in order], rotation=45, ha="right", fontsize=9)
    ax.set_ylabel("slope difference amr - nfe (nats per decade)")
    ax.set_title("Per-gene slope difference, depth-matched")
    fig.colorbar(sc, ax=ax, label="amr variants in gene")
    return plot.save(fig, out / "fig3_per_gene.png")


def fig_depth(an_median, out):
    plot.style()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    labels = [k for k, _ in an_median]
    vals = [v for _, v in an_median]
    norm = np.array(vals) / max(vals)
    ax.bar(labels, vals, color=[plot.SEQ_CMAP(0.25 + 0.7 * n) for n in norm])
    for i, v in enumerate(vals):
        ax.annotate(f"{v:,.0f}", (i, v), textcoords="offset points", xytext=(0, 3),
                    ha="center", fontsize=8, color=plot.INK2)
    ax.set_ylabel("median allele number (AN) at analysed sites")
    ax.set_xlabel("gnomAD v4 genetic-ancestry group")
    ax.set_title("Reference depth by ancestry group: the asymmetry the analysis matches away")
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    return plot.save(fig, out / "fig4_depth.png")


# --------------------------------------------------------------------------- main


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "figures").mkdir(exist_ok=True)
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    retrieved = datetime.now(timezone.utc).isoformat(timespec="seconds")

    # ---- identifiers -------------------------------------------------------
    up = UniProt()
    sequences, accessions, unmapped, symbol_ambiguous = {}, {}, [], {}
    for sym in GENES:
        hits = up.search(f"gene_exact:{sym} AND organism_id:9606 AND reviewed:true",
                         size=10, max_records=10)
        if not hits:
            unmapped.append(sym)
            continue
        acc = hits[0]["primaryAccession"]
        if len(hits) > 1:
            symbol_ambiguous[sym] = {
                "n_reviewed_hits": len(hits),
                "accessions": [h["primaryAccession"] for h in hits],
                "chosen_accession": acc,
                "rule": "first hit in UniProt search order (gene_exact query)",
            }
        seq = up.entry(acc)["sequence"]["value"]
        if len(seq) > 1022:
            unmapped.append(f"{sym} (sequence {len(seq)} aa exceeds the ESM-2 limit)")
            continue
        sequences[sym], accessions[sym] = seq, acc
    genes = [g for g in GENES if g in sequences]

    # ---- pull + score ------------------------------------------------------
    recs, meta = pull(DATASET_V4, genes, sequences)
    n_submitted = sum(m["n_selected"] for m in meta.values())
    n_rejected = sum(m["n_rejected_wt_mismatch"] for m in meta.values())
    reject_rate = 100.0 * n_rejected / max(n_submitted, 1)
    dropped_genes = sorted(g for g, m in meta.items() if m["reject_rate"] > MAX_REJECT_RATE)
    kept = [g for g in genes if g not in dropped_genes]
    recs = [r for r in recs if r["gene"] in kept]
    n_noncanon = sum(m["n_non_canonical_dropped"] for m in meta.values())
    recs_exome = exome_only(recs)
    n_exome = len(recs_exome)
    n_genome = len(recs) - n_exome

    # ---- depth asymmetry (exome stratum, primary denominator) ------------
    an_median = []
    for g in ("amr", "nfe", "afr"):
        an_median.append((ANCESTRY.get(g, g) + f"\n({g})",
                          median_an(recs_exome, g)))
    med_amr_ex = median_an(recs_exome, "amr")
    med_nfe_ex = median_an(recs_exome, "nfe")
    an_ratio_ex = med_nfe_ex / med_amr_ex
    med_amr_pool = median_an(recs, "amr")
    med_nfe_pool = median_an(recs, "nfe")
    an_ratio_pool = med_nfe_pool / med_amr_pool

    # ---- primary (gnomAD v4 exome call-set rows only) ----------------------
    matched = depth_match(recs_exome, "amr", "nfe", rng)
    P = Panel(matched)
    primary = P.boot("slope", "delta")
    primary_redraw = boot_delta_gene_redraw(recs_exome, "amr", "nfe", seed=SEED)
    s_amr = P.boot("slope", "g")
    s_nfe = P.boot("slope", "r")
    rho_amr = P.boot("spearman", "g", n_boot=N_BOOT_RHO)
    rho_nfe = P.boot("spearman", "r", n_boot=N_BOOT_RHO)
    d_rho = P.boot("spearman", "delta", n_boot=N_BOOT_RHO)
    n_amr_obs = P.n_obs("g")
    n_nfe_obs = P.n_obs("r")
    n_genes = len({r["gene"] for r in matched})
    excl0 = not (primary["ci"][0] <= 0 <= primary["ci"][1])
    excl0_redraw = not (primary_redraw["ci"][0] <= 0 <= primary_redraw["ci"][1])

    # ---- sensitivity: downsampling draw ------------------------------------
    draw_rng = np.random.default_rng(SEED + 1)
    draws = []
    for _ in range(20):
        p = Panel(depth_match(recs_exome, "amr", "nfe", draw_rng))
        draws.append(p.stat("slope", "delta")(p.idx))
    draw_sd = float(np.std(draws, ddof=1))
    draw_lo, draw_hi = float(np.min(draws)), float(np.max(draws))

    # ---- sensitivity: genome-only stratum ----------------------------------
    matched_ge = depth_match([r for r in recs if r.get("source") == "genome"], "amr", "nfe",
                             np.random.default_rng(SEED + 4))
    P_ge = Panel(matched_ge) if matched_ge else None
    genome_delta = P_ge.boot("slope", "delta") if P_ge and P_ge.n_obs("g") >= 5 else None

    # ---- sensitivity: unmatched -------------------------------------------
    R = Panel(raw_pair(recs_exome, "amr", "nfe"), matched=False)
    unmatched = R.boot("slope", "delta")
    raw_amr = R.boot("slope", "g")
    raw_nfe = R.boot("slope", "r")

    # ---- sensitivity: singletons excluded ----------------------------------
    nosing = P.boot("slope", "delta", min_ac=2)

    # ---- sensitivity: variants observed in both ----------------------------
    both = [r for r in matched if r["d_g"] >= 1 and r["d_ref"] >= 1]
    B = Panel(both)
    paired = B.boot("slope", "delta")

    # ---- sensitivity: afr vs nfe -------------------------------------------
    rng_afr = np.random.default_rng(SEED + 2)
    A = Panel(depth_match(recs_exome, "afr", "nfe", rng_afr))
    afr_delta = A.boot("slope", "delta")

    # ---- triangulation: gnomAD v3.1.2 genomes ------------------------------
    allowed = {}
    for r in recs:
        allowed.setdefault(r["gene"], set()).add(r["pos"])
    recs3, meta3 = pull(DATASET_V3, kept, sequences, allowed_pos=allowed)
    n_v3_outside = sum(m["n_outside_scored_positions"] for m in meta3.values())
    n_v3_selected = sum(m["n_selected"] + m["n_outside_scored_positions"] for m in meta3.values())
    rng3 = np.random.default_rng(SEED + 3)
    matched3 = depth_match(recs3, "amr", "nfe", rng3)
    T = Panel(matched3)
    tri = T.boot("slope", "delta")
    tri_amr = T.boot("slope", "g")
    tri_nfe = T.boot("slope", "r")
    both3 = [r for r in matched3 if r["d_g"] >= 1 and r["d_ref"] >= 1]
    B3 = Panel(both3)
    tri_paired = B3.boot("slope", "delta") if both3 else {"estimate": float("nan"), "ci": (0, 0)}
    tri_disjoint_excl0 = not (tri["ci"][0] <= 0 <= tri["ci"][1])
    tri_paired_excl0 = not (tri_paired["ci"][0] <= 0 <= tri_paired["ci"][1])

    # ---- per-gene ----------------------------------------------------------
    per_gene = []
    for g in kept:
        sub = Panel([r for r in matched if r["gene"] == g])
        if sub.n_obs("g") < MIN_GENE_VARIANTS:
            continue
        v = sub.stat("slope", "delta")(sub.idx)
        if not math.isfinite(v):
            continue
        if sub.n_obs("g") >= 5:
            b = stats.bootstrap_ci(sub.idx, sub.stat("slope", "delta"),
                                   n_boot=N_BOOT_FIG, seed=SEED)
            lo, hi = b["ci"]
        else:
            lo, hi = float("nan"), float("nan")
        per_gene.append((g, float(v), sub.n_obs("g"), float(lo), float(hi)))
    n_gene_same_sign = sum(1 for _, v, _, _, _ in per_gene if np.sign(v) == np.sign(primary["estimate"]))

    # ---- figures -----------------------------------------------------------
    f1 = fig_binned(P, out / "figures")
    forest = [
        ("primary: v4 exome, depth-matched", primary["estimate"], *primary["ci"]),
        ("thinning redrawn in bootstrap", primary_redraw["estimate"], *primary_redraw["ci"]),
        ("no depth matching (raw AN)", unmatched["estimate"], *unmatched["ci"]),
        ("singletons excluded (AC>=2)", nosing["estimate"], *nosing["ci"]),
        ("paired variants (same set)", paired["estimate"], *paired["ci"]),
        ("afr minus nfe", afr_delta["estimate"], *afr_delta["ci"]),
        ("v3 disjoint variant sets", tri["estimate"], *tri["ci"]),
        ("v3 paired variants", tri_paired["estimate"], *tri_paired["ci"]),
    ]
    f2 = fig_forest(forest, out / "figures")
    f3 = fig_per_gene(per_gene, primary, out / "figures")
    f4 = fig_depth(an_median, out / "figures")

    # ---- result ------------------------------------------------------------
    prereg_sample_ok = n_amr_obs >= 200 and n_genes >= 10
    paired_excl0 = not (paired["ci"][0] <= 0 <= paired["ci"][1])
    if prereg_sample_ok and paired_excl0 and excl0_redraw:
        status = "completed"
        decision = "rejected: paired-variant and thinning-integrated bootstrap intervals exclude 0"
    elif excl0:
        decision = ("fixed-seed exome depth-matched interval excludes 0, but paired-variant and/or "
                    "thinning-integrated bootstrap intervals contain 0")
        status = "inconclusive"
    else:
        decision = "not rejected: fixed-seed depth-matched interval contains 0"
        status = "inconclusive" if prereg_sample_ok else "inconclusive"

    key_findings = [
        {"claim": "Depth-matched difference in the slope of the ESM-2 masked-marginal variant-effect "
                  "score on log10 allele frequency, Admixed American (amr) minus Non-Finnish European "
                  "(nfe); pre-registered metric on gnomAD v4 exome rows only "
                  f"({n_amr_obs} amr and {n_nfe_obs} nfe regression observations across {n_genes} genes)",
         "value": round(primary["estimate"], 5), "unit": "nats per decade of allele frequency",
         "ci": fmt_ci(primary), "n": n_genes,
         "method": primary["method"] + ", clusters are genes, both groups scored on the same resample "
                                       "so the difference is paired",
         "effect_size": f"{primary['estimate']:.4f} nats/decade against an nfe slope of {s_nfe['estimate']:.4f}; "
                        f"{len(recs)} variants scored ({n_exome} exome, {n_genome} genome)"},
        {"claim": "Slope of ESM-2 score on log10 depth-matched allele frequency within the Admixed "
                  "American (amr) ancestry group",
         "value": round(s_amr["estimate"], 5), "unit": "nats per decade of allele frequency",
         "ci": fmt_ci(s_amr), "n": n_amr_obs, "method": s_amr["method"]},
        {"claim": "Slope of ESM-2 score on log10 depth-matched allele frequency within the "
                  "Non-Finnish European (nfe) ancestry group",
         "value": round(s_nfe["estimate"], 5), "unit": "nats per decade of allele frequency",
         "ci": fmt_ci(s_nfe), "n": n_nfe_obs, "method": s_nfe["method"]},
        {"claim": "Difference in Spearman rank correlation between ESM-2 score and depth-matched "
                  "allele frequency, amr minus nfe (secondary metric)",
         "value": round(d_rho["estimate"], 5), "unit": "Spearman rho difference",
         "ci": fmt_ci(d_rho), "n": n_amr_obs, "method": d_rho["method"]},
        {"claim": "Slope difference amr minus nfe with no depth matching, i.e. each ancestry group at "
                  "its own gnomAD allele number; the naive comparison",
         "value": round(unmatched["estimate"], 5), "unit": "nats per decade of allele frequency",
         "ci": fmt_ci(unmatched), "n": n_amr_obs, "method": unmatched["method"]},
        {"claim": "Median allele-number ratio nfe:amr at analysed v4 exome missense sites, the sample-size "
                  "asymmetry the depth matching removes",
         "value": round(an_ratio_ex, 4), "unit": "ratio", "ci": None, "n": n_exome,
         "method": "median AN per ancestry group over exome rows only"},
        {"claim": "Rejection rate of plm.score_variants: variants whose asserted wild-type residue is "
                  "not the residue present in the UniProt canonical sequence",
         "value": round(reject_rate, 4), "unit": "percent",
         "ci": f"[{stats.wilson_ci(n_rejected, n_submitted, as_percent=True)['ci'][0]:.4f}, "
               f"{stats.wilson_ci(n_rejected, n_submitted, as_percent=True)['ci'][1]:.4f}] 95%",
         "n": n_submitted, "method": "Wilson score 95% interval on the rejection proportion"},
    ]

    sensitivity = [
        {"what": "No depth matching: the same slope difference computed on raw gnomAD allele "
                 "frequencies, each ancestry group at its own allele number",
         "result": f"delta = {unmatched['estimate']:.4f} nats/decade, 95% CI "
                   f"[{unmatched['ci'][0]:.4f}, {unmatched['ci'][1]:.4f}]; amr slope "
                   f"{raw_amr['estimate']:.4f}, nfe slope {raw_nfe['estimate']:.4f}. "
                   f"Depth-matched delta was {primary['estimate']:.4f}.",
         "holds": bool(excl0 == (not (unmatched["ci"][0] <= 0 <= unmatched["ci"][1])))},
        {"what": "Singletons excluded: both groups restricted to variants with at least 2 "
                 "depth-matched allele copies",
         "result": f"delta = {nosing['estimate']:.4f} nats/decade, 95% CI "
                   f"[{nosing['ci'][0]:.4f}, {nosing['ci'][1]:.4f}]",
         "holds": bool(excl0 == (not (nosing["ci"][0] <= 0 <= nosing["ci"][1])))},
        {"what": "Paired variant subset: only variants observed in both amr and nfe after depth "
                 "matching, so both slopes use exactly the same variants and the same ESM-2 scores",
         "result": f"delta = {paired['estimate']:.4f} nats/decade, 95% CI "
                   f"[{paired['ci'][0]:.4f}, {paired['ci'][1]:.4f}] on {len(both)} variants",
         "holds": bool(excl0 == (not (paired["ci"][0] <= 0 <= paired["ci"][1])))},
        {"what": "Second ancestry contrast: African/African-American (afr) minus nfe under the "
                 "identical depth-matching procedure, to test whether any difference is amr-specific",
         "result": f"delta = {afr_delta['estimate']:.4f} nats/decade, 95% CI "
                   f"[{afr_delta['ci'][0]:.4f}, {afr_delta['ci'][1]:.4f}]",
         "holds": bool(np.sign(afr_delta["estimate"]) == np.sign(primary["estimate"]))},
        {"what": "Triangulation against an independently produced callset: gnomAD v3.1.2 genomes "
                 "(different samples and pipeline from the v4 exomes), restricted to protein positions "
                 "already scored",
         "result": f"disjoint-set delta = {tri['estimate']:.4f} nats/decade, 95% CI "
                   f"[{tri['ci'][0]:.4f}, {tri['ci'][1]:.4f}] on {len(matched3)} depth-matched rows "
                   f"({T.n_obs('g')} amr / {T.n_obs('r')} nfe obs); paired-variant delta on {len(both3)} "
                   f"shared variants = {tri_paired['estimate']:.4f}, 95% CI "
                   f"[{tri_paired['ci'][0]:.4f}, {tri_paired['ci'][1]:.4f}].",
         "holds": bool(tri_paired_excl0 == paired_excl0)},
        {"what": "Stability of the hypergeometric downsampling draw: the exome primary delta recomputed "
                 "under 20 further seeded draws (exploratory, not in prereg.json)",
         "result": f"standard deviation {draw_sd:.5f} nats/decade across draws, range "
                   f"[{draw_lo:.4f}, {draw_hi:.4f}]",
         "holds": bool(draw_lo * draw_hi > 0)},
        {"what": "Genome-call-set stratum: v4 rows from the genome call set only (separate denominator "
                 "from exome rows)",
         "result": (f"delta = {genome_delta['estimate']:.4f}, 95% CI "
                    f"[{genome_delta['ci'][0]:.4f}, {genome_delta['ci'][1]:.4f}] "
                    f"({P_ge.n_obs('g')} amr / {P_ge.n_obs('r')} nfe obs)"
                    if genome_delta else "too few genome rows for a slope interval"),
         "holds": False},
    ]
    n_hold = sum(1 for s in sensitivity[:5] if s["holds"])

    related_work = [
        {"doi": "10.1101/2021.07.09.450648",
         "title": "Language models enable zero-shot prediction of the effects of mutations on protein function",
         "year": 2021, "relevance": "Defines the masked-marginal scoring method used here (ESM-1v); "
                                    "our model is 35M parameters, far smaller than the 650M reported there."},
        {"doi": "10.1038/s41588-023-01465-0",
         "title": "Genome-wide prediction of disease variant effects with a deep protein language model",
         "year": 2023, "relevance": "Applies protein language model scores genome-wide and calibrates them "
                                    "against clinical labels; the labels it relies on are ancestry-skewed."},
        {"doi": "10.1007/s00439-021-02411-y",
         "title": "Embeddings from protein language models predict conservation and variant effects",
         "year": 2021, "relevance": "Shows language-model representations track conservation, the mechanism "
                                    "by which the score should correlate with allele frequency."},
        {"doi": "10.1038/s41586-023-06045-0",
         "title": "A genomic mutational constraint map using variation in 76,156 human genomes",
         "year": 2023, "relevance": "The gnomAD genome resource and its genetic-ancestry group "
                                    "definitions, and the callset used here for triangulation."},
        {"doi": "10.1016/j.cell.2019.02.048",
         "title": "The Missing Diversity in Human Genetic Studies",
         "year": 2019, "relevance": "Documents the under-representation that motivates asking whether "
                                    "variant-effect scores behave equally outside European-ancestry data."},
        {"doi": "10.1038/538161a",
         "title": "Genomics is failing on diversity",
         "year": 2016, "relevance": "Quantifies the European skew of reference cohorts, the asymmetry "
                                    "this brief measures the downstream consequence of."},
        {"doi": "10.1126/science.aay5012",
         "title": "Insights into human genetic variation and population history from 929 diverse genomes",
         "year": 2020, "relevance": "Population-history context for how allele-frequency structure differs "
                                    "outside European reference panels; it does not measure a language-model "
                                    "score."},
    ]

    result = {
        "slug": "plm-variant-ancestry-bias",
        "question": "Is the slope of the ESM-2 masked-marginal variant-effect score on log10 allele "
                    "frequency the same in gnomAD's Admixed American ancestry group as in Non-Finnish "
                    "European, after handling the sample-size asymmetry?",
        "status": status,
        "key_findings": key_findings,
        "data": {
            "sources": [
                {"name": "gnomAD v4.1 exomes+genomes (GraphQL API)",
                 "query": f"gene_symbol in {kept}; missense variants on the canonical transcript; "
                          f"dataset={DATASET_V4}; GRCh38",
                 "n_records": len(recs), "retrieved_at": retrieved},
                {"name": "gnomAD v3.1.2 genomes (GraphQL API)",
                 "query": f"same genes; dataset={DATASET_V3}; restricted to protein positions already scored",
                 "n_records": len(recs3), "retrieved_at": retrieved},
                {"name": "UniProt reviewed human entries",
                 "query": "gene_exact:<symbol> AND organism_id:9606 AND reviewed:true, then entry sequence",
                 "n_records": len(sequences), "retrieved_at": retrieved},
            ],
            "n_records_analysed": len(matched),
            "datasets": [
                {"key": "gnomad_r4", "title": "gnomAD v4.1 (730,947 exomes + 76,215 genomes)",
                 "url": "https://gnomad.broadinstitute.org/api", "n_records": len(recs)},
                {"key": "gnomad_r3", "title": "gnomAD v3.1.2 (76,156 genomes)",
                 "url": "https://gnomad.broadinstitute.org/api", "n_records": len(recs3)},
                {"key": "uniprotkb", "title": "UniProtKB/Swiss-Prot reviewed human proteins",
                 "url": "https://rest.uniprot.org", "n_records": len(sequences)},
                {"key": "esm2_t12_35M_UR50D", "title": "ESM-2 35M protein language model (fair-esm), "
                                                       "masked-marginal scoring, run locally on CPU",
                 "url": "https://github.com/facebookresearch/esm", "n_records": len(recs)},
            ],
            "provenance": {
                "model": MODEL, "seed": SEED, "n_boot": N_BOOT,
                "genes_preregistered": GENES, "genes_analysed": kept,
                "genes_dropped_compute_budget": [],
                "genes_dropped_isoform_disagreement": dropped_genes,
                "unmapped_identifiers": unmapped,
                "symbol_resolution_ambiguous": symbol_ambiguous,
                "uniprot_accessions": accessions,
                "per_gene": meta,
                "decision_rule_outcome": decision,
                "primary_callset": "gnomAD v4 exome rows only",
                "n_exome_rows": n_exome,
                "n_genome_rows": n_genome,
                "median_an_amr_exome": med_amr_ex,
                "median_an_nfe_exome": med_nfe_ex,
                "median_an_amr_pooled": med_amr_pool,
                "median_an_nfe_pooled": med_nfe_pool,
            },
            "extra": {
                "n_genes_analysed": n_genes,
                "n_variants_scored_v4": len(recs),
                "n_variants_depth_matched": len(matched),
                "n_amr_observed_after_matching": n_amr_obs,
                "n_nfe_observed_after_matching": n_nfe_obs,
                "n_observed_in_both_groups": len(both),
                "paired_variant_delta": round(paired["estimate"], 5),
                "paired_variant_ci": fmt_ci(paired),
                "primary_redraw_delta": round(primary_redraw["estimate"], 5),
                "primary_redraw_ci": fmt_ci(primary_redraw),
                "an_ratio_nfe_over_amr_pooled": round(an_ratio_pool, 4),
                "n_variants_submitted_to_plm": n_submitted,
                "n_variants_rejected_wt_mismatch": n_rejected,
                "n_non_canonical_transcript_rows_dropped": n_noncanon,
                "median_an_amr": med_amr_ex, "median_an_nfe": med_nfe_ex,
                "an_ratio_nfe_over_amr": round(an_ratio_ex, 4),
                "spearman_amr": round(rho_amr["estimate"], 5),
                "spearman_amr_ci": fmt_ci(rho_amr),
                "spearman_nfe": round(rho_nfe["estimate"], 5),
                "spearman_nfe_ci": fmt_ci(rho_nfe),
                "raw_slope_amr": round(raw_amr["estimate"], 5), "raw_slope_amr_ci": fmt_ci(raw_amr),
                "raw_slope_nfe": round(raw_nfe["estimate"], 5), "raw_slope_nfe_ci": fmt_ci(raw_nfe),
                "attenuation_amr_matched_minus_raw": round(s_amr["estimate"] - raw_amr["estimate"], 5),
                "downsampling_draw_sd": round(draw_sd, 5),
                "downsampling_draw_min": round(draw_lo, 5),
                "downsampling_draw_max": round(draw_hi, 5),
                "n_genes_in_per_gene_panel": len(per_gene),
                "n_genes_same_sign_as_pooled": n_gene_same_sign,
                "v3_variants_selected": n_v3_selected,
                "v3_variants_outside_scored_positions": n_v3_outside,
                "v3_delta": round(tri["estimate"], 5), "v3_delta_ci": fmt_ci(tri),
                "v3_paired_delta": round(tri_paired["estimate"], 5),
                "v3_paired_ci": fmt_ci(tri_paired),
                "v3_n_matched": len(matched3),
                "v3_n_paired_variants": len(both3),
                "n_sensitivity_total": len(sensitivity), "n_sensitivity_hold": n_hold,
                "primary_ci_width": round(primary["ci"][1] - primary["ci"][0], 5),
            },
        },
        "sensitivity": sensitivity,
        "limitations": [
            "gnomAD's 'amr' label is an Admixed American sample set assembled from research cohorts, "
            "not a Latin American population and not any country; continental labels hide the "
            "continuum of Indigenous American, European and African ancestry across the region.",
            "The protein language model here is esm2_t12_35M_UR50D, 35M parameters. Published zero-shot "
            "variant-effect results come from models 20x larger and perform substantially better, so the "
            "absolute slopes are weak and only the amr-versus-nfe comparison should be read.",
            "Allele frequency is a noisy and indirect proxy for deleteriousness: it also reflects drift, "
            "admixture, bottlenecks and ascertainment, which differ by ancestry group for reasons that "
            "have nothing to do with the language model.",
            "The masked-marginal score is an uncalibrated likelihood ratio. Nothing here licenses "
            "converting it to a probability of pathogenicity or applying a threshold clinically.",
            f"The primary slope uses gnomAD v4 exome rows only; {n_genome} genome rows in the same pull "
            "carry smaller ancestry-specific allele numbers and are analysed separately. Mixing them "
            "pools two denominators.",
            "OTC and G6PD are X-linked: gnomAD allele numbers on those genes are not directly comparable "
            "to autosomal genes without a ploidy or sex adjustment.",
            "UniProt gene_exact:NAT2 returns three reviewed Swiss-Prot entries (P11245, Q9H2H9, Q6N069); "
            "the analysis kept P11245, the canonical NAT2 entry, and recorded the ambiguity in provenance.",
            "The shortlist is pharmacogenes and actionable genes short enough for the model's 1022-residue "
            "limit; it is not a random sample of the proteome, and genes under unusual selection "
            "(for example immune or drug-metabolising genes) may behave atypically.",
            "Counts are counts of records: gnomAD holds what was sequenced and passed its filters, and "
            "coverage differs between the exome and genome callsets and between ancestry groups.",
            "Hypergeometric downsampling equalises allele number but not the underlying demography; "
            "residual differences in cohort composition, relatedness and phenotype ascertainment remain.",
        ],
        "confidence": 0.35,
        "figures": [
            {"file": "figures/fig1_score_vs_af.png",
             "caption": "Mean ESM-2 masked-marginal score in bins of log10 depth-matched allele "
                        "frequency, for the Admixed American and Non-Finnish European ancestry groups, "
                        "with 95% bootstrap intervals. Both groups are thinned to a common allele number "
                        "per variant, so the frequency floor is identical."},
            {"file": "figures/fig2_forest.png",
             "caption": "Slope difference (amr minus nfe) and its 95% gene-clustered bootstrap interval "
                        "under the primary specification and every pre-registered sensitivity, including "
                        "the independently produced gnomAD v3.1.2 genome callset."},
            {"file": "figures/fig3_per_gene.png",
             "caption": "Per-gene slope difference, depth-matched, shaded with the pooled estimate and "
                        "its 95% interval; colour encodes how many amr variants the gene contributes."},
            {"file": "figures/fig4_depth.png",
             "caption": "Median allele number at analysed v4 exome missense sites by gnomAD genetic-ancestry "
                        "group (genome rows excluded from the primary estimand)."},
        ],
        "countries": ["all LATAM"],
        "related_work": related_work,
        "capability_gaps": [
            "no ESM-1v or ESM-2 650M checkpoint available locally, so the zero-shot scores come from a "
            "35M model whose absolute performance is far below the published method",
            "no local cache of ProteinGym or ClinVar labels, so the score could not be benchmarked "
            "against an external variant-effect ground truth alongside the allele-frequency readout",
            "no gnomAD per-sample or sub-continental ancestry breakdown through the public API, so "
            "'Admixed American' cannot be resolved to country-level or ancestry-proportion strata",
        ],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path=str(out / "prereg.json")),
        "runtime_s": round(time.time() - t0, 1),
        "model": "claude-opus-5-5",
    }

    (out / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    errs = validate_result(out / "result.json")
    print("VALIDATOR:", "OK" if not errs else "\n".join(errs))
    print(f"genes analysed {n_genes}; variants {len(matched)}; amr obs {n_amr_obs}; nfe obs {n_nfe_obs}")
    print(f"primary delta {primary['estimate']:.4f} {fmt_ci(primary)}  -> {decision}")
    print(f"amr slope {s_amr['estimate']:.4f} {fmt_ci(s_amr)}; nfe slope {s_nfe['estimate']:.4f} {fmt_ci(s_nfe)}")
    print(f"unmatched delta {unmatched['estimate']:.4f} {fmt_ci(unmatched)}")
    print(f"v3 delta {tri['estimate']:.4f} {fmt_ci(tri)}; sensitivity {n_hold}/{len(sensitivity)} hold")
    print(f"figures: {f1} {f2} {f3} {f4}")
    print(f"runtime {result['runtime_s']}s")


if __name__ == "__main__":
    main()
