#!/usr/bin/env python
"""Upslope shift of Andean hummingbirds? (briefs/andean-hummingbird-elevation)

Pre-registered in prereg.json. Run from the repo root:
    .venv/bin/python briefs/andean-hummingbird-elevation/analysis.py --out briefs/andean-hummingbird-elevation

Design
------
GBIF reports an `elevation` only for the minority of records whose publisher supplied one, and the
evidence-class mix of those records flips between eras (specimens -> human observations). So the
focal signal (Trochilidae) is always expressed *relative to* the elevation of all other bird records
under identical filters: the background is the elevation of bird sampling effort.

All elevation distributions are obtained server-side as cumulative counts
(`elevation="1,X"` for X on a 100 m grid), never by paging records. Medians/quartiles are read off
the cumulative curve by linear interpolation inside the containing bin.
"""
import argparse, json, sys, time
from pathlib import Path

import numpy as np

sys.path.insert(0, "lib")
from latam.gbif import GBIF
from latam import plot
from latam.openalex import search_works, verify_citations  # noqa: F401  (search_works used offline, see RELATED)
from latam.capsule import capsule
from latam.brief import validate_result

T0 = time.time()
SLUG = "andean-hummingbird-elevation"
COUNTRIES = ["CO", "EC", "PE", "BO"]
OLD, NEW = "1980,2004", "2015,2025"
NEW_ALT = "2010,2025"
EMAX = 5600
GRID = list(range(100, EMAX + 1, 100))          # 56 cumulative cut points, primary analysis
GRID_C = list(range(250, 5501, 250)) + [EMAX]   # 23 cut points, country-stratified sensitivity
THR = 30                                        # min records per species per period (pre-registered)
THR_RELAXED = 10                                # revision: lets EC/PE/BO contribute an interval at all
MONTANE_FLOOR = 1000                            # revision: pooled-period median elevation defining the montane pool
BAND = (1000, 3500)                             # revision: elevation-matched window for focal and background
SEED = 20261016
B_MAIN, B_SENS = 10_000, 4_000

BASE = dict(country=COUNTRIES, hasCoordinate=True, hasGeospatialIssue=False)

RELATED = [  # found with latam.openalex.search_works, verified against OpenAlex at run time
    {"doi": "10.1371/journal.pone.0028535",
     "title": "Elevational Ranges of Birds on a Tropical Montane Gradient Lag behind Warming Temperatures",
     "year": 2011,
     "relevance": "Peruvian Andes resurvey: bird elevational ranges shifted upslope but lagged the warming "
                  "expectation. Our GBIF slice cannot confirm or refute a comparable upslope shift once the "
                  "effort denominator and evidence-class controls fail; matched estimates are directionally "
                  "similar in magnitude but not robust here."},
    {"doi": "10.1111/j.1365-2486.2010.02330.x",
     "title": "Projected changes in elevational distribution and flight performance of montane Neotropical "
              "hummingbirds in response to climate change",
     "year": 2010,
     "relevance": "Predicts upslope displacement of Andean hummingbirds specifically; we test whether the "
                  "observational record already shows such a displacement once sampling effort is controlled."},
    {"doi": "10.1073/pnas.1318190111",
     "title": "Rapid upslope shifts in New Guinean birds illustrate strong distributional responses of tropical "
              "montane species to global warming",
     "year": 2014,
     "relevance": "Benchmark for the magnitude of tropical montane bird shifts (~100-200 m over decades) from "
                  "standardised resurveys; our effect size is compared against it."},
    {"doi": "10.3389/fevo.2021.621749",
     "title": "Ecological Correlates of Elevational Range Shifts in Tropical Birds",
     "year": 2021,
     "relevance": "Shows shift magnitude varies strongly among species/traits, which is why we analyse a paired "
                  "per-species distribution of shifts rather than a single pooled number."},
    {"doi": "10.1111/ecog.06735",
     "title": "Citizen science data reveal altitudinal movement and seasonal ecosystem use by hummingbirds in "
              "the Andes Mountains",
     "year": 2023,
     "relevance": "Documents seasonal altitudinal movement of Andean hummingbirds from participatory data: a "
                  "within-year source of elevational variance that our year-pooled design cannot separate from "
                  "a directional shift, and a key limitation."},
    {"doi": "10.1111/ecog.05926",
     "title": "Sampling biases shape our view of the natural world",
     "year": 2021,
     "relevance": "The methodological basis for our background-taxon design: aggregator occurrence data encode "
                  "observer behaviour, so era comparisons need an effort denominator."},
]


# --------------------------------------------------------------------------- quantiles from cumulative counts
def edges(grid):
    lo = np.array([0.0] + [float(x) for x in grid[:-1]])
    hi = np.array([float(x) for x in grid])
    return lo, hi


def q_from_cum(C, grid, q):
    """Quantile q of a distribution given cumulative counts C at the cut points `grid`.

    C: (..., K) non-decreasing cumulative counts; C[..., -1] = n. Linear interpolation inside the
    bin that contains q*n. Returns NaN where n == 0.
    """
    lo, hi = edges(grid)
    C = np.atleast_2d(np.asarray(C, dtype=float))
    n = C[:, -1]
    target = q * n
    i = np.clip((C < target[:, None]).sum(axis=1), 0, C.shape[1] - 1)
    rows = np.arange(C.shape[0])
    Cl = np.where(i == 0, 0.0, C[rows, np.maximum(i - 1, 0)])
    Cr = C[rows, i]
    d = Cr - Cl
    out = np.where(d > 0, lo[i] + (target - Cl) / np.where(d > 0, d, 1.0) * (hi[i] - lo[i]), lo[i])
    return np.where(n > 0, out, np.nan)


def q1(C, grid, q):
    return float(q_from_cum(C, grid, q)[0])


def bins_of(C):
    C = np.asarray(C, dtype=float)
    return np.diff(np.concatenate([[0.0], C]))


# --------------------------------------------------------------------------- GBIF fetch
def cum_species(g, grid, **filt):
    """{speciesKey: cumulative counts over grid} for Trochilidae-scoped filters."""
    out = {}
    for j, x in enumerate(grid):
        f = g.facet("speciesKey", facet_limit=400, elevation=f"1,{x}", **filt)
        for k, c in f.items():
            out.setdefault(k, np.zeros(len(grid)))[j] = c
    for k, v in out.items():                      # cumulative curves must be non-decreasing
        assert np.all(np.diff(v) >= -1e-9), f"non-monotone cumulative for species {k}"
        out[k] = np.maximum.accumulate(v)
    return out


def cum_total(g, grid, **filt):
    v = np.array([float(g.count(elevation=f"1,{x}", **filt)) for x in grid])
    assert np.all(np.diff(v) >= -1e-9), "non-monotone cumulative total"
    return v


def minus(a, b):
    """Cumulative a minus cumulative b (bin-wise, clipped at 0, re-accumulated)."""
    d = np.maximum(bins_of(a) - bins_of(b), 0.0)
    return np.cumsum(d)


# --------------------------------------------------------------------------- estimator
def restrict(C, grid, band):
    """Zero out the bins outside `band` and re-accumulate (no extra API calls needed)."""
    if not band:
        return np.asarray(C, dtype=float)
    lo, hi = band
    elo, ehi = edges(grid)
    return np.cumsum(bins_of(C) * ((elo >= lo) & (ehi <= hi)))


def montane_pool(sp_old, sp_new, grid, floor=MONTANE_FLOOR):
    """Species whose pooled (both periods) median reported elevation is at or above `floor`.

    Pooling both periods avoids selecting only on the baseline era (which would induce regression), but
    the pooled median is still record-weighted and recent-heavy when n_new >> n_old, so membership can
    depend on the shift under study; treat the pool as a sensitivity, not an independent trait definition.
    """
    out = set()
    for k, v in sp_old.items():
        if k not in sp_new:
            continue
        tot = np.asarray(v, dtype=float) + np.asarray(sp_new[k], dtype=float)
        if tot[-1] > 0 and q1(tot, grid, 0.5) >= floor:
            out.add(k)
    return out


def estimate(sp_old, sp_new, bg_old, bg_new, grid, thr=THR, q=0.5, B=B_MAIN, seed=SEED, band=None,
             keys_allow=None):
    """Excess shift T = median_species(delta_species) - delta_background, with a two-level bootstrap.

    Level 1: resample species with replacement. Level 2: within each species x period, resample the
    binned elevation counts multinomially, so a species median built from 30 records is not treated
    as exact. The background median is multinomially resampled the same way.

    `keys_allow` restricts the species pool (used for the montane-only pool); `band` restricts both
    the focal and the background records to a fixed elevation window so the two are comparable.
    """
    if band:
        sp_old = {k: restrict(v, grid, band) for k, v in sp_old.items()}
        sp_new = {k: restrict(v, grid, band) for k, v in sp_new.items()}
        bg_old, bg_new = restrict(bg_old, grid, band), restrict(bg_new, grid, band)
    keys = sorted(k for k in sp_old
                  if sp_old[k][-1] >= thr and k in sp_new and sp_new[k][-1] >= thr
                  and (keys_allow is None or k in keys_allow))
    if not keys:
        return None
    rng = np.random.default_rng(seed)
    per, boot_cols = [], []
    for k in keys:
        mo, mn = q1(sp_old[k], grid, q), q1(sp_new[k], grid, q)
        bo, bn = bins_of(sp_old[k]), bins_of(sp_new[k])
        no, nn = int(round(bo.sum())), int(round(bn.sum()))
        do = q_from_cum(np.cumsum(rng.multinomial(no, bo / bo.sum(), size=B), axis=1), grid, q)
        dn = q_from_cum(np.cumsum(rng.multinomial(nn, bn / bn.sum(), size=B), axis=1), grid, q)
        boot_cols.append(dn - do)
        per.append({"speciesKey": k, "n_old": no, "n_new": nn,
                    "elev_old_m": round(mo, 1), "elev_new_m": round(mn, 1),
                    "shift_m": round(mn - mo, 1),
                    "shift_ci": [round(float(np.percentile(dn - do, 2.5)), 1),
                                 round(float(np.percentile(dn - do, 97.5)), 1)]})
    D = np.column_stack(boot_cols)                                     # (B, n_species)
    bgo, bgn = bins_of(bg_old), bins_of(bg_new)
    nbo, nbn = int(round(bgo.sum())), int(round(bgn.sum()))
    bdo = q_from_cum(np.cumsum(rng.multinomial(nbo, bgo / bgo.sum(), size=B), axis=1), grid, q)
    bdn = q_from_cum(np.cumsum(rng.multinomial(nbn, bgn / bgn.sum(), size=B), axis=1), grid, q)
    bg_boot = bdn - bdo
    idx = rng.integers(0, len(keys), size=(B, len(keys)))
    sp_boot = np.median(D[np.arange(B)[:, None], idx], axis=1)
    T_boot = sp_boot - bg_boot

    shifts = np.array([p["shift_m"] for p in per])
    bg_point = q1(bg_new, grid, q) - q1(bg_old, grid, q)
    sp_point = float(np.median(shifts))

    # pre-registered secondary: Wilcoxon signed-rank of (species shift - background shift) vs 0
    try:
        from scipy.stats import wilcoxon
        w_p = float(wilcoxon(shifts - bg_point).pvalue)
    except Exception:
        w_p = None

    def ci(a):
        return [round(float(np.percentile(a, 2.5)), 1), round(float(np.percentile(a, 97.5)), 1)]

    return {
        "n_species": len(keys), "q": q, "thr": thr, "band": list(band) if band else None,
        "n_records": int(round(sum(p["n_old"] + p["n_new"] for p in per))),
        "species_shift_m": round(sp_point, 1), "species_shift_ci": ci(sp_boot),
        "background_shift_m": round(bg_point, 1), "background_shift_ci": ci(bg_boot),
        "background_elev_old_m": round(q1(bg_old, grid, q), 1),
        "background_elev_new_m": round(q1(bg_new, grid, q), 1),
        "background_n_old": nbo, "background_n_new": nbn,
        "T_m": round(sp_point - bg_point, 1), "T_ci": ci(T_boot),
        "p_boot_two_sided": round(2 * min((T_boot <= 0).mean(), (T_boot >= 0).mean()), 4),
        "wilcoxon_p": None if w_p is None else round(w_p, 4),
        "frac_species_up": round(float((shifts > bg_point).mean()), 3),
        "n_species_up": int((shifts > bg_point).sum()),
        "n_species_positive": int((shifts > 0).sum()),
        "pooled_elev_old_m": round(q1(np.sum([sp_old[k] for k in keys], axis=0), grid, q), 1),
        "pooled_elev_new_m": round(q1(np.sum([sp_new[k] for k in keys], axis=0), grid, q), 1),
        "per_species": per, "keys": keys,
        "_pooled_old": np.sum([sp_old[k] for k in keys], axis=0),
        "_pooled_new": np.sum([sp_new[k] for k in keys], axis=0),
        "_bg_old": bg_old, "_bg_new": bg_new, "_grid": grid,
        "_T_boot": T_boot,
    }


def fdr_per_species(res, sp_old, sp_new, grid, n_perm=2000, seed=SEED + 1):
    """Exploratory: per-species two-sided bootstrap-under-null test of the elevation shift, BH-FDR."""
    rng = np.random.default_rng(seed)
    pv = []
    for p in res["per_species"]:
        k = p["speciesKey"]
        bo, bn = bins_of(sp_old[k]), bins_of(sp_new[k])
        pooled = bo + bn
        pp = pooled / pooled.sum()
        a = q_from_cum(np.cumsum(rng.multinomial(p["n_old"], pp, size=n_perm), axis=1), grid, 0.5)
        b = q_from_cum(np.cumsum(rng.multinomial(p["n_new"], pp, size=n_perm), axis=1), grid, 0.5)
        null = b - a
        obs = abs(p["shift_m"])     # H0: no within-species change in the elevation of its own records
        pv.append((1.0 + (np.abs(null) >= obs).sum()) / (1.0 + n_perm))
    pv = np.array(pv)
    order = np.argsort(pv)
    m = len(pv)
    q = np.empty(m)
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        prev = min(prev, pv[order[rank]] * m / (rank + 1))
        q[order[rank]] = prev
    for p, raw, adj in zip(res["per_species"], pv, q):
        p["p_perm"] = round(float(raw), 4)
        p["q_bh"] = round(float(adj), 4)
    return int((q < 0.05).sum())


def bootstrap_background_from_curves(old_curves, new_curves, grid, B, seed):
    """Block bootstrap over pre-fetched country (or dataset) cumulative curves."""
    if not old_curves:
        return None
    old_curves = [np.asarray(c, dtype=float) for c in old_curves]
    new_curves = [np.asarray(c, dtype=float) for c in new_curves]
    rng = np.random.default_rng(seed)
    n = len(old_curves)
    shifts = []
    for _ in range(B):
        idx = rng.integers(0, n, size=n)
        co = np.sum([old_curves[i] for i in idx], axis=0)
        cn = np.sum([new_curves[i] for i in idx], axis=0)
        shifts.append(q1(cn, grid, 0.5) - q1(co, grid, 0.5))
    shifts = np.asarray(shifts, dtype=float)
    if not np.isfinite(shifts).any():
        return None
    return {
        "n_clusters": n,
        "shift_ci": [round(float(np.nanpercentile(shifts, 2.5)), 1),
                     round(float(np.nanpercentile(shifts, 97.5)), 1)],
    }


def basis_mix(g, filt):
    tot = float(g.count(elevation=f"1,{EMAX}", **filt))
    fc = g.facet("basisOfRecord", facet_limit=50, elevation=f"1,{EMAX}", **filt)
    return {k: {"n": int(v), "pct": round(100 * v / tot, 2) if tot else 0.0} for k, v in fc.items()}, tot


# --------------------------------------------------------------------------- figures
def figures(outdir, res, sens, country_rows, names, montane, tr_tot_old, tr_tot_new):
    plot.style()
    import matplotlib.pyplot as plt
    figs = []
    grid = res["_grid"]
    x = np.array([0.0] + [float(v) for v in grid])

    # Fig 1 - cumulative elevation distributions, hummingbirds vs all other birds, both eras
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.axvspan(1000, 3500, color=plot.SEQ[0], alpha=0.35, lw=0, zorder=0)
    ax.annotate("band-matched window\n1000-3500 m", (3500, 0.035), color=plot.INK2, fontsize=7.5,
                ha="right", xytext=(-5, 0), textcoords="offset points")
    n_all_o, n_all_n = int(tr_tot_old[-1]), int(tr_tot_new[-1])
    n_sub_o, n_sub_n = int(res["_pooled_old"][-1]), int(res["_pooled_new"][-1])
    curves = [
        (f"All Trochilidae w/ elevation 1980-2004 (n={n_all_o})", tr_tot_old, plot.SERIES[2], "--", 0.33, 1.6),
        (f"All Trochilidae w/ elevation 2015-2025 (n={n_all_n})", tr_tot_new, plot.SERIES[2], "-", 0.70, 1.6),
        (f">=30 rec./period species pool 1980-2004 (n={n_sub_o})", res["_pooled_old"], plot.SERIES[0], "--", 0.40, 2.4),
        (f">=30 rec./period species pool 2015-2025 (n={n_sub_n})", res["_pooled_new"], plot.SERIES[0], "-", 0.75, 2.4),
        ("All other birds 1980-2004", res["_bg_old"], plot.MUTED, "--", 0.57, 1.0),
        ("All other birds 2015-2025", res["_bg_new"], plot.MUTED, "-", 0.21, 1.0),
    ]
    for lbl, C, col, ls, ly, lw in curves:
        if C[-1] <= 0:
            continue
        y = np.concatenate([[0.0], np.asarray(C) / C[-1]])
        ax.plot(x, y, color=col, ls=ls, lw=lw, zorder=3, alpha=0.9 if lw < 2 else 1.0)
        ax.annotate(lbl, (x[np.searchsorted(y, ly)], ly), color=col, fontsize=7,
                    xytext=(7, -3), textcoords="offset points", zorder=4)
    ax.axhline(0.5, color=plot.BASE, lw=0.8)
    ax.set_xlabel("Reported elevation (m)"); ax.set_ylabel("Cumulative share of records")
    ax.set_xlim(0, 4600); ax.set_ylim(0, 1.02)
    ax.set_title("Elevation of records with a reported elevation, tropical Andes (CO/EC/PE/BO)")
    figs.append(plot.save(fig, outdir / "figures" / "fig1_cumulative_elevation.png"))

    # Fig 2 - per-species shift, bootstrap CIs, against the sampling-effort background
    per = sorted(res["per_species"], key=lambda p: p["shift_m"])
    fig, ax = plt.subplots(figsize=(7.2, 0.23 * len(per) + 1.6))
    ypos = np.arange(len(per))
    for i, p in enumerate(per):
        lo, hi = p["shift_ci"]
        sig = p.get("q_bh", 1.0) < 0.05
        col = plot.SERIES[0] if p["shift_m"] > 0 else plot.SERIES[1]
        if not sig:
            col = plot.MUTED
        ax.plot([lo, hi], [i, i], color=col, lw=1.2, alpha=0.65)
        ax.plot([p["shift_m"]], [i], "o", color=col, ms=3.5 if sig else 2.5,
                mfc="white" if not sig else col)
    ax.axvline(0, color=plot.INK, lw=1.4)
    ax.annotate("no change", (0, -0.6), color=plot.INK, fontsize=8,
                xytext=(6, 0), textcoords="offset points")
    ax.set_yticks(ypos)
    labels = [names.get(p["speciesKey"], p["speciesKey"])
              + ("" if p["speciesKey"] in montane else "  (lowland)") for p in per]
    ax.set_yticklabels(labels, fontsize=6.5, style="italic")
    for t, p in zip(ax.get_yticklabels(), per):   # lowland species are outside the montane pool
        if p["speciesKey"] not in montane:
            t.set_color(plot.MUTED)
    fig.text(0.02, 0.01,
             f"Grey markers: BH-FDR q >= 0.05 (shift not individually significant). "
             f"{len(per) - sum(1 for p in per if p['speciesKey'] in montane)} lowland species "
             f"(pooled median < {MONTANE_FLOOR} m) excluded from the montane-pool estimator.",
             color=plot.MUTED, fontsize=7, va="bottom")
    ax.set_xlabel("Shift in median reported elevation, 2015-2025 minus 1980-2004 (m)")
    ax.set_title(f"Per-species elevation shift ({len(per)} hummingbird species, 95% bootstrap CI)")
    ax.grid(axis="x"); ax.set_axisbelow(True)
    figs.append(plot.save(fig, outdir / "figures" / "fig2_species_shifts.png"))

    # Fig 3 - excess shift T under every pre-registered variant
    fig, ax = plt.subplots(figsize=(7.2, 0.42 * len(sens) + 1.6))
    for i, s in enumerate(sens[::-1]):
        lo, hi = s["T_ci"]
        col = plot.SERIES[0] if i == len(sens) - 1 else plot.INK2
        ax.plot([lo, hi], [i, i], color=col, lw=2)
        ax.plot([s["T_m"]], [i], "o", color=col)
        ax.annotate(f"{s['T_m']:+.0f} m [{lo:+.0f}, {hi:+.0f}]  n={s['n_species']} sp.",
                    (hi, i), color=col, fontsize=8, xytext=(8, -3), textcoords="offset points")
    ax.axvline(0, color=plot.INK, lw=1.2)
    ax.set_yticks(range(len(sens)))
    ax.set_yticklabels([s["label"] for s in sens[::-1]], fontsize=8)
    ax.set_xlabel("Excess shift T: hummingbird median shift minus all-bird background shift (m)")
    lim = max(abs(v) for s in sens for v in s["T_ci"])
    ax.set_xlim(-lim * 1.05, lim * 2.35)
    ax.set_title("Excess upslope shift under each pre-registered and post hoc variant")
    ax.grid(axis="x"); ax.set_axisbelow(True)
    figs.append(plot.save(fig, outdir / "figures" / "fig3_sensitivity.png"))

    # Fig 4 - country stratification: every country gets a row, including the untestable ones
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    rows = list(country_rows)
    lims = [abs(v) for r in rows for key in ("T_ci", "T_matched_ci") for v in r[key] if v is not None]
    lim = max(lims) * 2.0
    for i, r in enumerate(rows[::-1]):
        if r["T_m"] is not None:
            lo, hi = r["T_ci"]
            ax.plot([lo, hi], [i + 0.14, i + 0.14], color=plot.SERIES[0], lw=2)
            ax.plot([r["T_m"]], [i + 0.14], "o", color=plot.SERIES[0])
            ax.annotate(f"pre-registered {r['T_m']:+.0f} m ({r['n_species']} sp.)", (hi, i + 0.14),
                        color=plot.SERIES[0], fontsize=7.5, xytext=(8, -2), textcoords="offset points")
        else:
            ax.annotate("pre-registered estimator: not estimable "
                        f"(no species with {THR}+ records in both periods)",
                        (-lim * 0.95, i + 0.14), color=plot.MUTED, fontsize=7.5, va="center")
        if r["T_matched_m"] is not None:
            lo, hi = r["T_matched_ci"]
            ax.plot([lo, hi], [i - 0.14, i - 0.14], color=plot.INK2, lw=2, alpha=0.8)
            ax.plot([r["T_matched_m"]], [i - 0.14], "o", mfc="white", mec=plot.INK2, mew=1.4)
            ax.annotate(f"matched {r['T_matched_m']:+.0f} m ({r['n_species_matched']} sp.)",
                        (hi, i - 0.14), color=plot.INK2, fontsize=7.5, xytext=(8, -2),
                        textcoords="offset points")
        else:
            ax.annotate(f"matched estimator: not estimable (no montane species with {THR_RELAXED}+ records)",
                        (-lim * 0.95, i - 0.14), color=plot.MUTED, fontsize=7.5, va="center")
    ax.axvline(0, color=plot.INK, lw=1.2)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r["country"] for r in rows[::-1]])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlim(-lim, lim)
    ax.set_xlabel("Excess shift T within country (m), 250 m elevation grid")
    ax.set_title(f"Country-stratified excess shift: only {sum(1 for r in rows if r['T_m'] is not None)} "
                 f"of {len(rows)} countries is testable as pre-registered")
    ax.grid(axis="x"); ax.set_axisbelow(True)
    figs.append(plot.save(fig, outdir / "figures" / "fig4_by_country.png"))
    return figs


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)

    g = GBIF()
    troch = g.taxon_key("Trochilidae")
    aves = g.taxon_key("Aves")
    tr = dict(taxonKey=troch, **BASE)
    av = dict(taxonKey=aves, **BASE)

    # ---- primary pull
    sp_old = cum_species(g, GRID, year=OLD, **tr)
    sp_new = cum_species(g, GRID, year=NEW, **tr)
    tr_tot_old = cum_total(g, GRID, year=OLD, **tr)
    tr_tot_new = cum_total(g, GRID, year=NEW, **tr)
    av_old = cum_total(g, GRID, year=OLD, **av)
    av_new = cum_total(g, GRID, year=NEW, **av)
    assert tr_tot_old[-1] == g.count(elevation=f"1,{EMAX}", year=OLD, **tr)
    assert av_new[-1] == g.count(elevation=f"1,{EMAX}", year=NEW, **av)
    bg_old, bg_new = minus(av_old, tr_tot_old), minus(av_new, tr_tot_new)   # all birds except hummingbirds
    tr_all_old = int(g.count(year=OLD, **tr))    # same filters, no elevation condition = the denominator
    tr_all_new = int(g.count(year=NEW, **tr))

    res = estimate(sp_old, sp_new, bg_old, bg_new, GRID)
    bg_boot_ds = None
    troch_all_shift = round(q1(tr_tot_new, GRID, 0.5) - q1(tr_tot_old, GRID, 0.5), 1)
    troch_all_old_m = round(q1(tr_tot_old, GRID, 0.5), 1)
    troch_all_new_m = round(q1(tr_tot_new, GRID, 0.5), 1)
    facet_sum_old = sum(float(v[-1]) for v in sp_old.values())
    facet_sum_new = sum(float(v[-1]) for v in sp_new.values())
    facet_gap_old = int(round(tr_tot_old[-1] - facet_sum_old))
    facet_gap_new = int(round(tr_tot_new[-1] - facet_sum_new))
    basis_troch_old, n_troch_elev_old = basis_mix(g, dict(year=OLD, **tr))
    basis_troch_new, _ = basis_mix(g, dict(year=NEW, **tr))
    basis_bg_old, n_bg_old = basis_mix(g, dict(year=OLD, **av))
    basis_bg_new, _ = basis_mix(g, dict(year=NEW, **av))
    # subtract hummingbird counts bin-wise from background basis is not available; report Aves totals
    n_sig = fdr_per_species(res, sp_old, sp_new, GRID)

    names = {}
    for k in set(res["keys"]):
        try:
            names[k] = g.species(int(k)).get("canonicalName") or g.species(int(k)).get("scientificName")
        except Exception:
            names[k] = k
    for p in res["per_species"]:
        p["species"] = names.get(p["speciesKey"], p["speciesKey"])

    # ---- sensitivity 1: evidence class held constant (specimens only)
    ps = dict(basisOfRecord="PRESERVED_SPECIMEN")
    s_old = cum_species(g, GRID, year=OLD, **ps, **tr)
    s_new = cum_species(g, GRID, year=NEW, **ps, **tr)
    sb_old = minus(cum_total(g, GRID, year=OLD, **ps, **av), cum_total(g, GRID, year=OLD, **ps, **tr))
    sb_new = minus(cum_total(g, GRID, year=NEW, **ps, **av), cum_total(g, GRID, year=NEW, **ps, **tr))
    r_spec = estimate(s_old, s_new, sb_old, sb_new, GRID, B=B_SENS, seed=SEED + 2)

    # ---- sensitivity 2: drop the dominant dataset
    dataset_list = g.top_datasets(n=8, elevation=f"1,{EMAX}", year=NEW, **tr)
    dataset_list = sorted(dataset_list, key=lambda d: -d["n_records"])
    dom = dataset_list[0]
    dk = dict(datasetKey=dom["key"])
    d_old = cum_species(g, GRID, year=OLD, **dk, **tr)
    d_new = cum_species(g, GRID, year=NEW, **dk, **tr)
    x_old = {k: minus(v, d_old.get(k, np.zeros(len(GRID)))) for k, v in sp_old.items()}
    x_new = {k: minus(v, d_new.get(k, np.zeros(len(GRID)))) for k, v in sp_new.items()}
    xb_old = minus(bg_old, minus(cum_total(g, GRID, year=OLD, **dk, **av),
                                 cum_total(g, GRID, year=OLD, **dk, **tr)))
    xb_new = minus(bg_new, minus(cum_total(g, GRID, year=NEW, **dk, **av),
                                 cum_total(g, GRID, year=NEW, **dk, **tr)))
    r_nodom = estimate(x_old, x_new, xb_old, xb_new, GRID, B=B_SENS, seed=SEED + 3)

    # ---- sensitivity 3: alternative recent window
    w_new = cum_species(g, GRID, year=NEW_ALT, **tr)
    wb_new = minus(cum_total(g, GRID, year=NEW_ALT, **av), cum_total(g, GRID, year=NEW_ALT, **tr))
    r_win = estimate(sp_old, w_new, bg_old, wb_new, GRID, B=B_SENS, seed=SEED + 4)

    # ---- sensitivity 4: lower inclusion threshold
    r_thr = estimate(sp_old, sp_new, bg_old, bg_new, GRID, thr=15, B=B_SENS, seed=SEED + 5)

    # ---- sensitivity 5/6: quartiles instead of the median
    r_q25 = estimate(sp_old, sp_new, bg_old, bg_new, GRID, q=0.25, B=B_SENS, seed=SEED + 6)
    r_q75 = estimate(sp_old, sp_new, bg_old, bg_new, GRID, q=0.75, B=B_SENS, seed=SEED + 7)

    # ---- diagnostic-driven secondary analysis (NOT pre-registered; exploratory, see brief.md)
    # The pre-registered background turns out not to be exchangeable with a montane clade: its median
    # moves far more than the focal signal because elevation-bearing bird records spread into the
    # lowlands after 2010. Restricting both focal and background to a fixed Andean band puts them in the
    # same elevational universe, so what is left is redistribution *within* the Andes. Uses cached counts.
    r_band = estimate(sp_old, sp_new, bg_old, bg_new, GRID, B=B_MAIN, seed=SEED + 8, band=BAND)
    r_band_t10 = estimate(sp_old, sp_new, bg_old, bg_new, GRID, B=B_SENS, seed=SEED + 18, band=BAND,
                          thr=THR_RELAXED)
    r_band_spec = estimate(s_old, s_new, sb_old, sb_new, GRID, B=B_SENS, seed=SEED + 9, band=BAND)

    # ---- revision: montane species pool. The country filter does not restrict to a montane biome, so
    # the pre-registered pool mixes Andean specialists with lowland/foothill hermits. A species counts as
    # montane if its pooled (1980-2004 + 2015-2025) median reported elevation is >= MONTANE_FLOOR m; the
    # criterion is symmetric in time, so it cannot manufacture a direction of shift.
    montane = montane_pool(sp_old, sp_new, GRID)
    montane_spec = montane_pool(s_old, s_new, GRID)
    r_mont = estimate(sp_old, sp_new, bg_old, bg_new, GRID, B=B_MAIN, seed=SEED + 30, band=BAND,
                      keys_allow=montane)
    r_mont_spec = estimate(s_old, s_new, sb_old, sb_new, GRID, B=B_SENS, seed=SEED + 31, band=BAND,
                           keys_allow=montane_spec)
    lowland_dropped = sorted(names.get(p["speciesKey"], p["speciesKey"]) for p in res["per_species"]
                             if p["speciesKey"] not in montane)

    # ---- sensitivity 7: country stratification (coarser grid to stay inside the API budget)
    country_rows = []
    country_bg_old, country_bg_new = [], []
    for i, c in enumerate(COUNTRIES):
        ctr = dict(taxonKey=troch, country=c, hasCoordinate=True, hasGeospatialIssue=False)
        cav = dict(taxonKey=aves, country=c, hasCoordinate=True, hasGeospatialIssue=False)
        co = cum_species(g, GRID_C, year=OLD, **ctr)
        cn = cum_species(g, GRID_C, year=NEW, **ctr)
        cb_old = minus(cum_total(g, GRID_C, year=OLD, **cav), cum_total(g, GRID_C, year=OLD, **ctr))
        cb_new = minus(cum_total(g, GRID_C, year=NEW, **cav), cum_total(g, GRID_C, year=NEW, **ctr))
        country_bg_old.append(cb_old)
        country_bg_new.append(cb_new)
        r = estimate(co, cn, cb_old, cb_new, GRID_C, B=B_SENS, seed=SEED + 10 + i)
        # Revision: the pre-registered threshold leaves EC/PE/BO with no estimate at all. The relaxed,
        # band- and montane-matched variant gives them a (wide) interval so they can agree or disagree.
        rb = estimate(co, cn, cb_old, cb_new, GRID_C, thr=THR_RELAXED, B=B_SENS, seed=SEED + 20 + i,
                      band=BAND, keys_allow=montane_pool(co, cn, GRID_C))
        rb30 = estimate(co, cn, cb_old, cb_new, GRID_C, thr=THR, B=B_SENS, seed=SEED + 60 + i,
                        band=BAND)
        row = {"country": c,
               "T_m": r["T_m"] if r else None,
               "T_ci": r["T_ci"] if r else [None, None],
               "n_species": r["n_species"] if r else 0,
               "n_records": r["n_records"] if r else 0,
               "species_shift_m": r["species_shift_m"] if r else None,
               "background_shift_m": r["background_shift_m"] if r else None,
               "T_matched_m": rb["T_m"] if rb else None,
               "T_matched_ci": rb["T_ci"] if rb else [None, None],
               "n_species_matched": rb["n_species"] if rb else 0,
               "n_records_matched": rb["n_records"] if rb else 0,
               "T_matched_thr30_m": rb30["T_m"] if rb30 else None,
               "T_matched_thr30_ci": rb30["T_ci"] if rb30 else [None, None],
               "n_species_matched_thr30": rb30["n_species"] if rb30 else 0,
               "n_records_matched_thr30": rb30["n_records"] if rb30 else 0,
               "species_shift_matched_thr30": rb30["species_shift_m"] if rb30 else None,
               "background_shift_matched_thr30": rb30["background_shift_m"] if rb30 else None}
        country_rows.append(row)

    bg_boot_ds = bootstrap_background_from_curves(country_bg_old, country_bg_new, GRID_C, B=B_SENS,
                                                  seed=SEED + 50)
    if bg_boot_ds and np.isfinite(bg_boot_ds["shift_ci"][0]):
        res["background_shift_ci"] = bg_boot_ds["shift_ci"]

    # ---- decision rule
    lo, hi = res["T_ci"]
    ci_excludes_0 = (lo > 0) or (hi < 0)
    same_sign = lambda r: r is not None and np.sign(r["T_m"]) == np.sign(res["T_m"]) and r["T_m"] != 0
    holds_spec = bool(same_sign(r_spec) and (r_spec["T_ci"][0] > 0 or r_spec["T_ci"][1] < 0))
    holds_nodom = bool(same_sign(r_nodom) and (r_nodom["T_ci"][0] > 0 or r_nodom["T_ci"][1] < 0))
    holds_win = bool(same_sign(r_win) and (r_win["T_ci"][0] > 0 or r_win["T_ci"][1] < 0))
    holds_thr = bool(same_sign(r_thr) and (r_thr["T_ci"][0] > 0 or r_thr["T_ci"][1] < 0))
    ok_countries = sum(1 for r in country_rows if r["T_m"] is not None and np.sign(r["T_m"]) == np.sign(res["T_m"]))
    n_countries_tested = sum(1 for r in country_rows if r["T_m"] is not None)
    holds_country = bool(ok_countries >= 3)
    n_fail = sum(1 for h in (holds_spec, holds_nodom, holds_win, holds_country) if not h)

    # Revision: geographic replication of the matched (band + montane, relaxed threshold) estimator.
    matched_rows = [r for r in country_rows if r["T_matched_m"] is not None]
    n_countries_matched = len(matched_rows)
    n_countries_matched_up = sum(1 for r in matched_rows if r["T_matched_m"] > 0)
    n_countries_matched_excl0 = sum(1 for r in matched_rows
                                    if r["T_matched_ci"][0] > 0 or r["T_matched_ci"][1] < 0)
    holds_country_matched = bool(n_countries_matched >= 3 and n_countries_matched_up == n_countries_matched)

    # Exchangeability diagnostic for the pre-registered null model. If the background's own median moves
    # by more than the focal signal, the subtraction is measuring the background's compositional change,
    # not the focal group's shift, and the pre-registered decision rule is not interpretable.
    exch_ratio = round(abs(res["background_shift_m"]) / max(abs(res["species_shift_m"]), 1e-9), 2)
    background_exchangeable = bool(exch_ratio <= 1.0)
    status = "completed" if (ci_excludes_0 and n_fail < 2 and background_exchangeable) else "inconclusive"

    sens_rows = [
        {"label": "Primary (median, >=30 rec./period)", "T_m": res["T_m"], "T_ci": res["T_ci"],
         "n_species": res["n_species"]},
        {"label": "Specimens only (basisOfRecord)", "T_m": r_spec["T_m"], "T_ci": r_spec["T_ci"],
         "n_species": r_spec["n_species"]},
        {"label": f"Without {(dom['title'] or dom['key'])[:28]}", "T_m": r_nodom["T_m"],
         "T_ci": r_nodom["T_ci"], "n_species": r_nodom["n_species"]},
        {"label": "Recent window 2010-2025", "T_m": r_win["T_m"], "T_ci": r_win["T_ci"],
         "n_species": r_win["n_species"]},
        {"label": "Threshold >=15 rec./period", "T_m": r_thr["T_m"], "T_ci": r_thr["T_ci"],
         "n_species": r_thr["n_species"]},
        {"label": "25th percentile instead of median", "T_m": r_q25["T_m"], "T_ci": r_q25["T_ci"],
         "n_species": r_q25["n_species"]},
        {"label": "75th percentile instead of median", "T_m": r_q75["T_m"], "T_ci": r_q75["T_ci"],
         "n_species": r_q75["n_species"]},
        {"label": "Band-matched 1000-3500 m (post hoc)", "T_m": r_band["T_m"], "T_ci": r_band["T_ci"],
         "n_species": r_band["n_species"]},
        {"label": "Band-matched, specimens only (post hoc)", "T_m": r_band_spec["T_m"],
         "T_ci": r_band_spec["T_ci"], "n_species": r_band_spec["n_species"]},
        {"label": "Band-matched, montane pool only (post hoc)", "T_m": r_mont["T_m"],
         "T_ci": r_mont["T_ci"], "n_species": r_mont["n_species"]},
        {"label": "Band-matched, montane pool, specimens only (post hoc)", "T_m": r_mont_spec["T_m"],
         "T_ci": r_mont_spec["T_ci"], "n_species": r_mont_spec["n_species"]},
    ]
    inat_elev_old = inat_elev_new = None
    for drow in g.top_datasets(n=30, year=NEW, **tr):
        if (drow.get("doi") or "").startswith("10.15468/ab3s5x"):
            dk_inat = drow["key"]
            inat_elev_old = int(g.count(elevation=f"1,{EMAX}", year=OLD, datasetKey=dk_inat, **tr))
            inat_elev_new = int(g.count(elevation=f"1,{EMAX}", year=NEW, datasetKey=dk_inat, **tr))
            break

    figs = figures(out, res, sens_rows, country_rows, names, montane, tr_tot_old, tr_tot_new)

    cites = verify_citations([{"doi": w["doi"], "title": w["title"]} for w in RELATED])
    retrieved = g.provenance()["last_retrieved"]

    result = {
        "slug": SLUG,
        "question": "Do Trochilidae occurrence records in four Andean countries (CO, EC, PE, BO; in practice "
                    "overwhelmingly Colombia) show a higher median elevation in 2015-2025 than in 1980-2004, "
                    "beyond what the change in overall bird sampling elevation explains?",
        "status": status,
        "key_findings": [
            {"claim": "Headline: the question cannot be answered with the pre-registered effort control, "
                      "because the control itself moves 7x more than the signal. Median reported elevation of "
                      "all non-hummingbird bird records in CO/EC/PE/BO FELL between 1980-2004 and 2015-2025 "
                      "as elevation-bearing records spread into the lowlands",
             "value": res["background_shift_m"], "unit": "m",
             "ci": f"[{res['background_shift_ci'][0]}, {res['background_shift_ci'][1]}] 95%",
             "n": res["background_n_old"] + res["background_n_new"],
             "method": f"record-weighted median of the background, {res['background_elev_old_m']} m -> "
                       f"{res['background_elev_new_m']} m; 95% CI from a dataset-block bootstrap "
                       f"({bg_boot_ds['n_clusters'] if bg_boot_ds else 0} country clusters on the 250 m "
                       f"country grid, {B_SENS} reps, seed {SEED + 50}), not record-level multinomial "
                       f"resampling; ratio to the focal "
                       f"signal = {exch_ratio}, so the background is not exchangeable with a montane clade",
             "effect_size": f"{res['background_shift_m']} m vs a hummingbird shift of "
                            f"{res['species_shift_m']} m"},
            {"claim": "Raw shift in median reported elevation of Andean hummingbird records, median across "
                      "species (no effort control; this is what the hypothesis is about, uncorrected)",
             "value": res["species_shift_m"], "unit": "m",
             "ci": f"[{res['species_shift_ci'][0]}, {res['species_shift_ci'][1]}] 95%",
             "n": res["n_species"],
             "method": "paired per-species medians from server-side cumulative elevation counts; median of the "
                       "per-species shifts; two-level bootstrap (species resampled, within-species binned "
                       "counts resampled), 10000 reps, seed 20261016"},
            {"claim": "Pre-registered primary metric T (hummingbird species-level median shift minus the "
                      "all-bird background shift). Its 95% CI excludes 0, so the pre-registered decision rule "
                      "is mechanically met, but T is dominated by the background's compositional collapse and "
                      "is reported as NOT interpretable as an upslope shift",
             "value": res["T_m"], "unit": "m", "ci": f"[{lo}, {hi}] 95%",
             "n": res["n_species"],
             "method": "two-level bootstrap of median(per-species shift) - background shift, 10000 reps, "
                       "seed 20261016; rejected on the exchangeability diagnostic, not on its CI",
             "effect_size": f"{res['T_m']} m = {res['species_shift_m']} m focal minus "
                            f"{res['background_shift_m']} m background"},
            {"claim": "Exploratory (not pre-registered) band-matched excess shift: both hummingbirds and the "
                      "all-bird background restricted to 1000-3500 m, so both live in the same elevational "
                      "universe and the lowland expansion cannot drive the contrast",
             "value": r_band["T_m"], "unit": "m",
             "ci": f"[{r_band['T_ci'][0]}, {r_band['T_ci'][1]}] 95%",
             "n": r_band["n_species"],
             "method": f"same estimator restricted to the 1000-3500 m band ({r_band['n_records']} records); "
                       f"hummingbird band shift {r_band['species_shift_m']} m, background band shift "
                       f"{r_band['background_shift_m']} m; two-level bootstrap, 10000 reps, seed 20261024",
             "effect_size": f"{r_band['T_m']} m excess within the Andean band"},
            {"claim": "Exploratory band-matched excess shift with evidence class held constant "
                      "(PRESERVED_SPECIMEN only, 1000-3500 m): the variant with the fewest sampling confounds "
                      "and the fewest records. Its CI spans 0 and its sign is opposite to the band-matched "
                      "estimate above, so the band-matched upslope excess is not robust",
             "value": r_band_spec["T_m"], "unit": "m",
             "ci": f"[{r_band_spec['T_ci'][0]}, {r_band_spec['T_ci'][1]}] 95%",
             "n": r_band_spec["n_species"],
             "method": f"as above on specimens only ({r_band_spec['n_records']} records); hummingbird band "
                       f"shift {r_band_spec['species_shift_m']} m, background band shift "
                       f"{r_band_spec['background_shift_m']} m"},
            {"claim": "Exploratory (post hoc): excess shift of the montane hummingbird species pool only "
                      "(pooled-period median elevation at or above 1000 m) with elevation-matched background; "
                      "fragile to evidence class (specimens-only sign flip) and inclusion threshold",
             "value": r_mont["T_m"], "unit": "m",
             "ci": f"[{r_mont['T_ci'][0]}, {r_mont['T_ci'][1]}] 95%",
             "n": r_mont["n_species"],
             "method": f"same estimator on the {len(montane)} montane species of the pool, both focal and "
                       f"background restricted to 1000-3500 m ({r_mont['n_records']} records); species band "
                       f"shift {r_mont['species_shift_m']} m, background band shift "
                       f"{r_mont['background_shift_m']} m; specimens-only version of the same estimator gives "
                       f"{r_mont_spec['T_m']} m [{r_mont_spec['T_ci'][0]}, {r_mont_spec['T_ci'][1]}] on "
                       f"{r_mont_spec['n_species']} species",
             "effect_size": f"{r_mont['T_m']} m excess, montane pool only, "
                            f"{len(lowland_dropped)} lowland species dropped"},
            {"claim": "Hummingbird species whose own median record elevation rose at all between the two "
                      "periods (uncorrected direction count; a majority but far from unanimous)",
             "value": res["n_species_positive"], "unit": "species",
             "n": res["n_species"],
             "method": f"count of per-species shifts > 0 m out of {res['n_species']}; in the band-matched "
                       f"exploratory version {r_band['n_species_up']} of {r_band['n_species']} species rose "
                       f"by more than the band-matched background"},
            {"claim": "Hummingbird species with an individually significant change in the elevation of their "
                      "own records after BH-FDR correction across all tested species (exploratory)",
             "value": n_sig, "unit": "species", "n": res["n_species"],
             "method": "per-species two-sided bootstrap-under-null test (2000 reps, seed 20261017) of the "
                       "within-species shift against 0, Benjamini-Hochberg q<0.05 across all tested species"},
            {"claim": "Share of hummingbird records in these countries that carry any reported elevation "
                      "(2015-2025), i.e. the coverage the analysis rests on",
             "value": round(100 * tr_tot_new[-1] / tr_all_new, 2), "unit": "%",
             "n": tr_all_new,
             "method": f"count(elevation=1,{EMAX}) / count(all) under the same base filter: "
                       f"{int(tr_tot_new[-1])} of {tr_all_new} records"},
            {"claim": "Share of hummingbird records in these countries that carry any reported elevation "
                      "in the earlier period (1980-2004), the other denominator the analysis rests on",
             "value": round(100 * tr_tot_old[-1] / tr_all_old, 2), "unit": "%",
             "n": tr_all_old,
             "method": f"count(elevation=1,{EMAX}) / count(all) under the same base filter: "
                       f"{int(tr_tot_old[-1])} of {tr_all_old} records"},
        ],
        "data": {
            "sources": [
                {"name": "GBIF occurrence counts - Trochilidae, elevation CDF by species",
                 "query": f"taxonKey={troch} country={'/'.join(COUNTRIES)} hasCoordinate=true "
                          f"hasGeospatialIssue=false elevation=1,{EMAX} year={OLD} | {NEW}; "
                          f"facet=speciesKey over a 100 m cumulative grid",
                 "n_records": int(tr_tot_old[-1] + tr_tot_new[-1]), "retrieved_at": retrieved},
                {"name": "GBIF occurrence counts - all Aves (background effort denominator)",
                 "query": f"taxonKey={aves} same country/elevation/year filters; Trochilidae counts subtracted "
                          f"bin-wise to give non-hummingbird birds",
                 "n_records": int(res["background_n_old"] + res["background_n_new"]),
                 "retrieved_at": retrieved},
                {"name": "GBIF occurrence counts - PRESERVED_SPECIMEN subset (evidence-class sensitivity)",
                 "query": f"as above with basisOfRecord=PRESERVED_SPECIMEN, year={OLD} | {NEW}",
                 "n_records": int(round(sb_old[-1] + sb_new[-1] + s_sum(s_old) + s_sum(s_new))),
                 "retrieved_at": retrieved},
                {"name": f"GBIF occurrence counts - dominant dataset {dom['key']} (leave-one-out sensitivity)",
                 "query": f"as primary with datasetKey={dom['key']}",
                 "n_records": int(dom["n_records"]), "retrieved_at": retrieved},
            ],
            "n_records_analysed": res["n_records"],
            "datasets": [{"key": d["key"], "title": d["title"], "doi": d["doi"],
                          "n_records": d["n_records"]} for d in dataset_list],
            "provenance": {
                **g.provenance(),
                "elevation_grid_m": [GRID[0], GRID[-1], 100],
                "country_grid_m": [GRID_C[0], GRID_C[-1], 250],
                "elevation_zero_excluded": True,
                "trochilidae_elev_records_old": int(tr_tot_old[-1]),
                "trochilidae_elev_records_new": int(tr_tot_new[-1]),
                "trochilidae_all_records_old": tr_all_old,
                "trochilidae_all_records_new": tr_all_new,
                "dominant_dataset": {"key": dom["key"], "title": dom["title"], "doi": dom["doi"],
                                     "n_records": dom["n_records"]},
                "citations_verified": cites,
                "decision_rule_met": bool(ci_excludes_0),
                "background_exchangeable": background_exchangeable,
                "background_to_signal_ratio": exch_ratio,
                "n_countries_testable": n_countries_tested,
                "band_matched": {"band_m": list(BAND), **{k: r_band[k] for k in (
                    "n_species", "n_records", "species_shift_m", "species_shift_ci", "background_shift_m",
                    "background_shift_ci", "background_elev_old_m", "background_elev_new_m", "T_m", "T_ci",
                    "frac_species_up", "n_species_up", "wilcoxon_p", "p_boot_two_sided")}},
                "band_matched_specimens": {"band_m": list(BAND), **{k: r_band_spec[k] for k in (
                    "n_species", "n_records", "species_shift_m", "species_shift_ci", "background_shift_m",
                    "background_shift_ci", "T_m", "T_ci")}},
                "montane_pool": {
                    "floor_m": MONTANE_FLOOR, "band_m": list(BAND),
                    "n_species_montane_of_pool": sum(1 for p in res["per_species"]
                                                     if p["speciesKey"] in montane),
                    "n_species_lowland_dropped": len(lowland_dropped),
                    "lowland_species_dropped": lowland_dropped,
                    "matched": {k: r_mont[k] for k in (
                        "n_species", "n_records", "species_shift_m", "species_shift_ci",
                        "background_shift_m", "background_shift_ci", "T_m", "T_ci", "n_species_up",
                        "wilcoxon_p", "p_boot_two_sided")},
                    "matched_specimens": {k: r_mont_spec[k] for k in (
                        "n_species", "n_records", "species_shift_m", "species_shift_ci",
                        "background_shift_m", "background_shift_ci", "T_m", "T_ci")}},
                "country_matched": {"threshold": THR_RELAXED, "band_m": list(BAND),
                                    "n_countries_estimable": n_countries_matched,
                                    "n_countries_positive": n_countries_matched_up,
                                    "n_countries_ci_excludes_0": n_countries_matched_excl0},
                "per_species": res["per_species"],
                "by_country": country_rows,
                "wilcoxon_p_species_vs_background": res["wilcoxon_p"],
                "bootstrap_p_two_sided": res["p_boot_two_sided"],
                "pooled_record_weighted_median_old_m": res["pooled_elev_old_m"],
                "pooled_record_weighted_median_new_m": res["pooled_elev_new_m"],
                "trochilidae_all_record_median_old_m": troch_all_old_m,
                "trochilidae_all_record_median_new_m": troch_all_new_m,
                "trochilidae_all_record_median_shift_m": troch_all_shift,
                "species_facet_gap_old": facet_gap_old,
                "species_facet_gap_new": facet_gap_new,
                "basis_elevation_bearing": {
                    "trochilidae_1980_2004": basis_troch_old,
                    "trochilidae_2015_2025": basis_troch_new,
                    "aves_1980_2004": basis_bg_old,
                    "aves_2015_2025": basis_bg_new,
                    "n_trochilidae_elev_old": n_troch_elev_old,
                    "n_aves_elev_old": n_bg_old,
                },
                "background_bootstrap": {
                    "method": "country_block",
                    "n_clusters": bg_boot_ds["n_clusters"] if bg_boot_ds else 0,
                    "ci": res["background_shift_ci"],
                    "seed": SEED + 50,
                    "n_reps": B_SENS,
                },
                "band_matched_threshold10": {k: r_band_t10[k] for k in (
                    "T_m", "T_ci", "n_species", "n_records", "species_shift_m", "background_shift_m")},
                "inat_research_grade_elev_records": {"old": inat_elev_old, "new": inat_elev_new,
                                                   "doi": "10.15468/ab3s5x"},
                "countries_estimable_preregistered": [r["country"] for r in country_rows if r["T_m"] is not None],
            },
        },
        "sensitivity": [
            {"what": "Evidence class held constant: PRESERVED_SPECIMEN only (removes the specimen-to-"
                     "citizen-science compositional change, which is the main confound)",
             "result": f"T = {r_spec['T_m']} m [{r_spec['T_ci'][0]}, {r_spec['T_ci'][1]}] on "
                       f"{r_spec['n_species']} species ({r_spec['n_records']} records); "
                       f"background shift {r_spec['background_shift_m']} m",
             "holds": holds_spec},
            {"what": f"Dominant elevation-bearing dataset removed bin-wise: {dom['title']} "
                     f"({dom['n_records']} of {int(tr_tot_new[-1])} elevation-bearing hummingbird records "
                     f"in 2015-2025, {round(100 * dom['n_records'] / tr_tot_new[-1], 1)}%). "
                     f"Pre-registration named iNaturalist research-grade (10.15468/ab3s5x); with elevation "
                     f"required that dataset contributes {inat_elev_old or 0} records in 1980-2004 and "
                     f"{inat_elev_new or 0} in 2015-2025, so the planned subtraction is a no-op here",
             "result": f"T = {r_nodom['T_m']} m [{r_nodom['T_ci'][0]}, {r_nodom['T_ci'][1]}] on "
                       f"{r_nodom['n_species']} species",
             "holds": holds_nodom},
            {"what": "Alternative recent window 2010-2025 against the same 1980-2004 baseline",
             "result": f"T = {r_win['T_m']} m [{r_win['T_ci'][0]}, {r_win['T_ci'][1]}] on "
                       f"{r_win['n_species']} species",
             "holds": holds_win},
            {"what": "Country stratification as pre-registered: species x country cells, within-country "
                     "background, 250 m grid, >=30 records per period",
             "result": "; ".join(f"{r['country']} {r['T_m']:+.0f} m [{r['T_ci'][0]:+.0f}, {r['T_ci'][1]:+.0f}] "
                                 f"({r['n_species']} sp.)" for r in country_rows if r["T_m"] is not None)
                       + f" - only {n_countries_tested} of {len(COUNTRIES)} countries have any species "
                         f"reaching {THR} elevation-bearing records in both periods ("
                       + ", ".join(r["country"] for r in country_rows if r["T_m"] is None)
                       + " are untestable), so this check is underpowered and cannot support the pooled "
                         "estimate",
             "holds": holds_country},
            {"what": f"Country stratification, revised: matched estimator (montane pool, {BAND[0]}-{BAND[1]} m "
                     f"band, threshold lowered to {THR_RELAXED} records per period) so that EC/PE/BO can "
                     f"contribute an interval instead of being silently absent",
             "result": ("; ".join(f"{r['country']} {r['T_matched_m']:+.0f} m "
                                  f"[{r['T_matched_ci'][0]:+.0f}, {r['T_matched_ci'][1]:+.0f}] "
                                  f"({r['n_species_matched']} sp., threshold {THR_RELAXED})"
                                  for r in matched_rows) or "no country estimable")
                       + (f"; CO band-matched at pre-registered threshold {THR}: "
                          f"{next(r['T_matched_thr30_m'] for r in country_rows if r['country'] == 'CO'):+.0f} m "
                          f"[{next(r['T_matched_thr30_ci'] for r in country_rows if r['country'] == 'CO')[0]:+.0f}, "
                          f"{next(r['T_matched_thr30_ci'] for r in country_rows if r['country'] == 'CO')[1]:+.0f}] "
                          f"({next(r['n_species_matched_thr30'] for r in country_rows if r['country'] == 'CO')} sp.)"
                          if country_rows[0]["T_matched_thr30_m"] is not None else "")
                       + f" - pooled band-matched T falls from {r_band['T_m']} m (threshold {THR}) to "
                         f"{r_band_t10['T_m']} m (threshold {THR_RELAXED}). Geography does not explain the "
                         f"move toward zero; threshold relaxation does",
             "holds": holds_country_matched},
            {"what": "Inclusion threshold lowered from >=30 to >=15 records per species per period",
             "result": f"T = {r_thr['T_m']} m [{r_thr['T_ci'][0]}, {r_thr['T_ci'][1]}] on "
                       f"{r_thr['n_species']} species",
             "holds": holds_thr},
            {"what": "Whole-distribution check: 25th and 75th percentile of each species' elevation "
                     "distribution instead of the median",
             "result": f"Q25 T = {r_q25['T_m']} m [{r_q25['T_ci'][0]}, {r_q25['T_ci'][1]}]; "
                       f"median T = {res['T_m']} m; Q75 T = {r_q75['T_m']} m [{r_q75['T_ci'][0]}, "
                       f"{r_q75['T_ci'][1]}]. The median excess exceeds Q75 because the background median "
                       f"shift ({res['background_shift_m']} m) dominates the estimator, not because the "
                       f"hummingbird distribution translates rigidly upslope",
             "holds": bool(same_sign(r_q25) and same_sign(r_q75))},
            {"what": "Exchangeability diagnostic on the pre-registered null model: is the background's own "
                     "median shift smaller than the focal signal it is meant to correct?",
             "result": f"No. |background shift| / |hummingbird shift| = {exch_ratio} "
                       f"({res['background_shift_m']} m vs {res['species_shift_m']} m) and the two have "
                       f"opposite signs, so T measures the background's compositional change. The "
                       f"pre-registered decision rule is therefore reported as met but not interpretable, and "
                       f"the brief is downgraded to inconclusive",
             "holds": background_exchangeable},
            {"what": "Exploratory repair (not pre-registered): restrict both hummingbirds and the all-bird "
                     "background to the 1000-3500 m Andean band, removing the lowland expansion by "
                     "construction",
             "result": f"T = {r_band['T_m']} m [{r_band['T_ci'][0]}, {r_band['T_ci'][1]}] on "
                       f"{r_band['n_species']} species ({r_band['n_records']} records); hummingbird band "
                       f"shift {r_band['species_shift_m']} m vs background band shift "
                       f"{r_band['background_shift_m']} m (ratio "
                       f"{round(abs(r_band['background_shift_m']) / max(abs(r_band['species_shift_m']), 1e-9), 2)})",
             "holds": bool(r_band["T_ci"][0] > 0 or r_band["T_ci"][1] < 0)},
            {"what": "Exploratory repair with evidence class also held constant: 1000-3500 m band, "
                     "PRESERVED_SPECIMEN only",
             "result": f"T = {r_band_spec['T_m']} m [{r_band_spec['T_ci'][0]}, {r_band_spec['T_ci'][1]}] on "
                       f"{r_band_spec['n_species']} species ({r_band_spec['n_records']} records); hummingbird "
                       f"band shift {r_band_spec['species_shift_m']} m vs background "
                       f"{r_band_spec['background_shift_m']} m",
             "holds": bool(r_band_spec["T_ci"][0] > 0 or r_band_spec["T_ci"][1] < 0)},
            {"what": f"Taxonomic scope repair (revision): montane species pool only (pooled-period median "
                     f">= {MONTANE_FLOOR} m), {BAND[0]}-{BAND[1]} m band-matched background. Tests whether the "
                     f"{len(lowland_dropped)} lowland/foothill species in the pre-registered pool were "
                     f"driving the band-matched estimate",
             "result": f"T = {r_mont['T_m']} m [{r_mont['T_ci'][0]}, {r_mont['T_ci'][1]}] on "
                       f"{r_mont['n_species']} montane species ({r_mont['n_records']} records); species band "
                       f"shift {r_mont['species_shift_m']} m vs background {r_mont['background_shift_m']} m. "
                       f"Dropped as lowland: " + ", ".join(lowland_dropped),
             "holds": bool(r_mont["T_ci"][0] > 0 or r_mont["T_ci"][1] < 0)},
            {"what": "Taxonomic scope repair with evidence class also held constant: montane pool, "
                     "1000-3500 m band, PRESERVED_SPECIMEN only - the strictest variant in the brief",
             "result": f"T = {r_mont_spec['T_m']} m [{r_mont_spec['T_ci'][0]}, {r_mont_spec['T_ci'][1]}] on "
                       f"{r_mont_spec['n_species']} species ({r_mont_spec['n_records']} records); species "
                       f"band shift {r_mont_spec['species_shift_m']} m vs background "
                       f"{r_mont_spec['background_shift_m']} m",
             "holds": bool(r_mont_spec["T_ci"][0] > 0 or r_mont_spec["T_ci"][1] < 0)},
        ],
        "limitations": [
            "GBIF reports only the elevation a publisher supplied. It is present for "
            f"{round(100 * tr_tot_old[-1] / tr_all_old, 2)}% of 1980-2004 ({int(tr_tot_old[-1])} of "
            f"{tr_all_old}) and {round(100 * tr_tot_new[-1] / tr_all_new, 2)}% of 2015-2025 "
            f"({int(tr_tot_new[-1])} of {tr_all_new}) hummingbird "
            "records here, so the sample is a small, non-random slice of the data and not a map of the species' "
            "ranges. Absence of records at an elevation is not absence of the species.",
            "The pre-registered species pool is Trochilidae of four Andean countries, which is not the same "
            f"thing as Andean montane hummingbirds: {len(lowland_dropped)} of the "
            f"{res['n_species']} qualifying species are lowland or foothill taxa whose pooled median reported "
            f"elevation is below {MONTANE_FLOOR} m. The revision reports a montane-pool estimator alongside "
            "the pre-registered one, but the montane criterion is analyst-chosen and derived from the same "
            "reported elevations rather than from an independent trait or range database; a species whose "
            "records are elevation-biased could be misclassified by it.",
            "The evidence-class mix of elevation-bearing records flips between eras (1980-2004: 75% "
            "PRESERVED_SPECIMEN; 2015-2025: 91% HUMAN_OBSERVATION). The all-bird background and the "
            "specimens-only sensitivity are designed to absorb this, but no control can fully remove it: "
            "collectors and birders do not sample the same elevations for the same reasons.",
            "Elevations are publisher-reported, mixing GPS/altimeter readings, map lookups and whole-locality "
            "estimates; elevationAccuracy and coordinateUncertaintyInMeters cannot be filtered with the "
            "count/facet-only approach used here (record paging would have meant ~300 MB of cached payload), "
            "so measurement error is unquantified and is one reason the per-species CIs are wide.",
            "Andean hummingbirds move altitudinally within the year, so a change in the seasonal timing of "
            "observation effort can mimic a directional shift; the design pools years and cannot separate the two.",
            "Species-level medians are not range limits. A median can move because the species moved, because "
            "observers moved, or because its abundance structure within an unchanged range changed.",
            "Taxonomy is GBIF-backbone speciesKey; splits and lumps between the 1980s and today can move "
            "records between keys and are not reconciled.",
            "The elevation-bearing sample is overwhelmingly Colombian: all eight top contributing datasets are "
            f"Colombian regional monitoring projects, and Colombia is the only one of the {len(COUNTRIES)} "
            f"countries with any species reaching {THR} elevation-bearing records in both periods. Even after "
            f"lowering the threshold to {THR_RELAXED} records for the matched estimator, "
            f"{n_countries_matched} of {len(COUNTRIES)} countries are estimable. Every inference here is "
            "therefore about the Colombian Andes, and the brief should be read as a Colombian result that "
            "cannot be generalised to the tropical Andes as a whole.",
        ],
        "capability_gaps": [
            "no DEM/raster elevation tool to derive elevation from record coordinates independently of "
            "publisher-reported elevation (would remove the 1-5% elevation-coverage selection entirely)",
            "no bird trait/range database (e.g. AVONET or BirdLife range polygons) in lib/ to define a "
            "montane species pool from an independent source rather than from the occurrence data itself",
            "no gridded climate/isotherm series in lib/ to compare an observed elevational shift against the "
            "velocity a warming-tracking expectation would require",
        ],
        "confidence": 0.0,   # set below
        "figures": [
            {"file": "figures/fig1_cumulative_elevation.png",
             "caption": "Cumulative distribution of reported elevation in CO/EC/PE/BO. Teal: all elevation-bearing "
                        "Trochilidae records; blue: the >=30 records/period species subset used for the primary "
                        "estimator; grey: all other birds (the effort denominator). Dashed = 1980-2004, solid = "
                        "2015-2025. Record counts are labelled on each curve."},
            {"file": "figures/fig2_species_shifts.png",
             "caption": "Shift in median reported elevation per hummingbird species (2015-2025 minus "
                        "1980-2004) with 95% two-level bootstrap CIs, for species with >=30 elevation-bearing "
                        "records in both periods. Filled markers: BH-FDR q < 0.05 for an individual shift test; "
                        f"open grey markers: not individually significant. Italic grey labels: "
                        f"{len(lowland_dropped)} lowland species excluded from the montane-pool estimator."},
            {"file": "figures/fig3_sensitivity.png",
             "caption": "Effort-controlled excess shift T under every pre-registered variant and every post "
                        "hoc repair (median shift of hummingbird species minus the background shift), with "
                        "95% bootstrap CIs. The top four rows share the broken all-elevation denominator."},
            {"file": "figures/fig4_by_country.png",
             "caption": "Country-stratified excess shift, one row per country. Filled markers: the "
                        "pre-registered estimator (>=30 records per species per period); open markers: the "
                        "matched estimator (montane pool, 1000-3500 m band, >=10 records). Countries with no "
                        "estimable value carry an explicit in-plot note instead of being omitted."},
        ],
        "countries": COUNTRIES,
        "related_work": RELATED,
        "preregistered": True,
        "capsule": capsule(prereg_path=str(out / "prereg.json")),
        "runtime_s": None,
        "model": "claude-opus-5-5",
    }

    # Calibrated confidence, explicit and monotone in the evidence. What we are confident about is the
    # *negative* methodological headline (the effort denominator moves far more than the signal, so this
    # GBIF slice cannot test the hypothesis); that is a robust, easily-checked fact. We are not confident
    # about any upslope effect size, and every additional failed check lowers the number by a fixed step
    # whether or not the primary null was exchangeable.
    n_failed_checks = sum(1 for s in result["sensitivity"] if not s["holds"])
    base = 0.72 if background_exchangeable else 0.62
    conf = base - 0.04 * n_failed_checks
    result["confidence"] = round(max(0.2, min(0.8, conf)), 2)
    result["data"]["provenance"]["confidence_rule"] = (
        f"confidence = {base} - 0.04 x (number of failed sensitivity/diagnostic checks) = {base} - 0.04 x "
        f"{n_failed_checks}; base is 0.72 when the pre-registered null passes the exchangeability "
        f"diagnostic and 0.62 when it fails. Applies to the brief's overall claim set; the methodological "
        f"headline (the denominator is not exchangeable) is individually far better supported than any "
        f"upslope effect size, which remains unresolved.")
    result["data"]["provenance"]["n_failed_checks"] = n_failed_checks
    result["runtime_s"] = round(time.time() - T0, 1)

    (out / "result.json").write_text(json.dumps(result, indent=2, default=float))
    errs = validate_result(out / "result.json")
    print("VALIDATOR:", "OK" if not errs else "\n".join(errs))
    print(json.dumps({k: result[k] for k in ("status", "confidence", "runtime_s")}, indent=1))
    print("T =", res["T_m"], res["T_ci"], "| species shift", res["species_shift_m"],
          "| background", res["background_shift_m"], "| n_species", res["n_species"],
          "| exch_ratio", exch_ratio, "| band T", r_band["T_m"], r_band["T_ci"],
          "| band spp", r_band["n_species"], "| band-spec T", r_band_spec["T_m"], r_band_spec["T_ci"])
    for s in result["sensitivity"]:
        print("  holds" if s["holds"] else "  FAILS", "-", s["result"][:110])
    print("citations:", cites["n_verified"], "/", cites["n"], cites["unverified"])
    print("gbif calls:", g.calls, "cache hits:", g.cache_hits)
    return result


def s_sum(d):
    return float(sum(v[-1] for v in d.values()))


if __name__ == "__main__":
    main()
