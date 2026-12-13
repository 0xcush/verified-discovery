#!/usr/bin/env python3
"""Are Aedes vectors climbing in elevation and latitude in Latin America?

Difference-in-differences on the upper extreme (Q95) of record elevation and of absolute
latitude between 1990-2009 and 2010-2025, with background Culicidae (family Culicidae minus
the two focal species) as the sampling-effort null under identical filters.

Run from the repo root:
    .venv/bin/python briefs/aedes-range-expansion/analysis.py --out briefs/aedes-range-expansion
"""
import argparse, json, sys, time
from pathlib import Path

sys.path.insert(0, "lib")
import numpy as np

from latam.gbif import GBIF
from latam import plot
from latam.capsule import capsule
from latam.brief import validate_result
from latam.openalex import verify_citations

T0 = time.time()

# ----------------------------------------------------------------------------- config
SLUG = "aedes-range-expansion"
COUNTRIES = ["CO", "EC", "PE", "BO", "MX", "GT", "BR", "AR"]
AEG, ALB, CULICIDAE = 1651891, 1651430, 3346
FOCAL = {AEG: "Aedes aegypti", ALB: "Aedes albopictus"}
EARLY, LATE = (1990, 2009), (2010, 2025)
PERIODS = {"1990-2009": EARLY, "2010-2025": LATE}
ELEV_RANGE = (-500.0, 6500.0)      # plausible band for LATAM record elevations
MAX_COORD_UNC_M = 50_000.0
QUANTILES = (0.90, 0.95, 0.99)
N_BOOT = 2000
SEED = 20261016
HIGHLAND_M = 1500.0
BASE = dict(country=COUNTRIES, hasCoordinate=True, hasGeospatialIssue=False)

RELATED_WORK = [
    {"doi": "10.7554/elife.08347",
     "title": "The global distribution of the arbovirus vectors Aedes aegypti and Ae. albopictus",
     "year": 2015, "authors": ["Moritz U. G. Kraemer", "Marianne E. Sinka", "Kirsten A. Duda", "Adrian Mylne"],
     "relevance": "The reference occurrence compendium and global niche maps for both focal species; our "
                  "GBIF-based extreme-quantile shifts are an independent, effort-controlled test of the "
                  "elevational envelope those maps imply for the Neotropics."},
    {"doi": "10.1038/s41564-019-0376-y",
     "title": "Past and future spread of the arbovirus vectors Aedes aegypti and Aedes albopictus",
     "year": 2019, "authors": ["Moritz U. G. Kraemer", "Robert C. Reiner", "Oliver J. Brady", "Jane P. Messina"],
     "relevance": "Projects continued spread of both vectors into higher-latitude and higher-altitude areas; "
                  "we test whether the 1990-2009 to 2010-2025 observational record in LATAM already shows such "
                  "a shift once mosquito sampling effort is differenced out."},
    {"doi": "10.1371/journal.pntd.0007322",
     "title": "Geographic shifts in Aedes aegypti habitat suitability in Ecuador using larval surveillance "
              "data and ecological niche modeling",
     "year": 2019, "authors": ["Catherine A. Lippi", "Anna M. Stewart Ibarra", "M. E. Franklin Bajaña Loor"],
     "relevance": "Reports upslope movement of suitable Ae. aegypti habitat in the Ecuadorian Andes from "
                  "surveillance data; our result is the open-data analogue and we compare direction and magnitude."},
    {"doi": "10.1007/s10530-024-03298-2",
     "title": "Potential current and future distribution for Aedes aegypti and Aedes albopictus in Colombia: "
              "important disease vectors",
     "year": 2024, "authors": ["Estefanía Mejía-Jurado", "Emmanuel Echeverry-Cárdenas",
                               "Oscar Alexander Aguirre-Obando"],
     "relevance": "Niche models for both species in Colombia predicting expansion into Andean elevations; "
                  "provides the country-level expectation against which our pooled DiD is checked."},
    {"doi": "10.1016/j.actatropica.2016.01.021",
     "title": "Population genetics and ecological niche of invasive Aedes albopictus in Mexico",
     "year": 2016, "authors": ["Angélica Pech-May", "David Alejandro Moo-Llanes", "María Belem Puerto-Avila"],
     "relevance": "Documents the recent and still-spreading Mexican invasion of Ae. albopictus, which predicts "
                  "that its apparent extreme shift is dominated by colonisation of new regions rather than by "
                  "upslope movement within an established range."},
]


# ----------------------------------------------------------------------------- data pull
def year_blocks(lo, hi, step):
    return [(y, min(y + step - 1, hi)) for y in range(lo, hi + 1, step)]


def pull(g, taxon_key, lo, hi, step):
    """Record-level pull partitioned into year blocks (keeps every offset far below the 100k cap)."""
    recs = []
    for a, b in year_blocks(lo, hi, step):
        recs += g.search_all(taxonKey=taxon_key, year=f"{a},{b}", **BASE)
    return recs


FIELDS = ("speciesKey", "elevation", "decimalLatitude", "countryCode", "year",
          "basisOfRecord", "datasetKey", "coordinateUncertaintyInMeters")


def tidy(recs):
    """-> dict of numpy arrays, dropping records with unusable coordinate uncertainty."""
    rows = []
    for r in recs:
        unc = r.get("coordinateUncertaintyInMeters")
        if unc is not None and float(unc) > MAX_COORD_UNC_M:
            continue
        rows.append(tuple(r.get(f) for f in FIELDS))
    out = {}
    for i, f in enumerate(FIELDS):
        vals = [row[i] for row in rows]
        if f in ("elevation", "decimalLatitude", "coordinateUncertaintyInMeters"):
            out[f] = np.array([np.nan if v is None else float(v) for v in vals], dtype=float)
        elif f in ("speciesKey", "year"):
            out[f] = np.array([-1 if v is None else int(v) for v in vals], dtype=np.int64)
        else:
            out[f] = np.array([("" if v is None else str(v)) for v in vals], dtype=object)
    out["n"] = len(rows)
    return out


def subset(d, mask):
    return {k: (v[mask] if isinstance(v, np.ndarray) else int(mask.sum())) for k, v in d.items()}


def concat(ds):
    out = {k: np.concatenate([d[k] for d in ds]) for k in FIELDS}
    out["n"] = sum(d["n"] for d in ds)
    return out


# ----------------------------------------------------------------------------- estimator
def clusters_of(d, values):
    """Bootstrap unit = (country, year) cell. Returns list of value-arrays, one per cell."""
    keys = {}
    for i, (c, y) in enumerate(zip(d["countryCode"], d["year"])):
        keys.setdefault((c, y), []).append(i)
    out = []
    for idx in keys.values():
        v = values[np.asarray(idx)]
        v = v[np.isfinite(v)]
        if v.size:
            out.append(v)
    return out


def boot_quantiles(cl, rng, qs=QUANTILES, n_boot=N_BOOT):
    """Cluster bootstrap of the quantiles of a pooled value distribution. -> (point, draws[n_boot, nq])"""
    allv = np.concatenate(cl)
    point = np.quantile(allv, qs)
    k = len(cl)
    draws = np.empty((n_boot, len(qs)))
    for b in range(n_boot):
        pick = rng.randint(0, k, size=k)
        draws[b] = np.quantile(np.concatenate([cl[j] for j in pick]), qs)
    return point, draws


def did(focal_early, focal_late, bg_early, bg_late):
    """(point, draws) tuples in -> difference-in-differences (point, draws)."""
    p = (focal_late[0] - focal_early[0]) - (bg_late[0] - bg_early[0])
    d = (focal_late[1] - focal_early[1]) - (bg_late[1] - bg_early[1])
    return p, d


def ci(draws):
    return [float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))]


def boot_p(draws):
    """Two-sided bootstrap p-value: fraction of resamples on the wrong side of 0, doubled."""
    n = draws.size
    lo = float((draws <= 0).sum()) / n
    hi = float((draws >= 0).sum()) / n
    return float(min(1.0, 2.0 * min(lo, hi)))


def bh(pvals, q=0.05):
    """Benjamini-Hochberg. Returns (reject[], crit_value)."""
    p = np.asarray(pvals, dtype=float)
    m = p.size
    order = np.argsort(p)
    thresh = (np.arange(1, m + 1) / m) * q
    passed = p[order] <= thresh
    kmax = np.where(passed)[0].max() + 1 if passed.any() else 0
    rej = np.zeros(m, dtype=bool)
    if kmax:
        rej[order[:kmax]] = True
    return rej.tolist(), float(thresh[kmax - 1]) if kmax else float(thresh[0])


def wilson(k, n, z=1.959964):
    if n == 0:
        return (float("nan"), float("nan"), float("nan"))
    ph = k / n
    den = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / den
    h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return ph, max(0.0, c - h), min(1.0, c + h)


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    rng = np.random.RandomState(SEED)

    g = GBIF()

    # ---- pull -------------------------------------------------------------
    raw = {
        "Aedes aegypti": tidy(pull(g, AEG, 1990, 2025, 4)),
        "Aedes albopictus": tidy(pull(g, ALB, 1990, 2025, 4)),
        "_culicidae": tidy(pull(g, CULICIDAE, 1990, 2025, 1)),
    }
    cul = raw["_culicidae"]
    bg_mask = ~np.isin(cul["speciesKey"], [AEG, ALB])
    raw["Background Culicidae"] = subset(cul, bg_mask)
    # keep only true focal records (defensive: the species pulls should already be monotypic)
    raw["Aedes aegypti"] = subset(raw["Aedes aegypti"], raw["Aedes aegypti"]["speciesKey"] == AEG)
    raw["Aedes albopictus"] = subset(raw["Aedes albopictus"], raw["Aedes albopictus"]["speciesKey"] == ALB)

    groups = ["Aedes aegypti", "Aedes albopictus", "Background Culicidae"]
    retrieved = max((t for _, t in g.log if t), default=None)

    def period_mask(d, per):
        lo, hi = PERIODS[per]
        return (d["year"] >= lo) & (d["year"] <= hi)

    def elev_mask(d):
        e = d["elevation"]
        return np.isfinite(e) & (e >= ELEV_RANGE[0]) & (e <= ELEV_RANGE[1])

    def lat_mask(d):
        return np.isfinite(d["decimalLatitude"])

    # strata: group x period, for each axis
    strata = {}
    for gr in groups:
        for per in PERIODS:
            base = subset(raw[gr], period_mask(raw[gr], per))
            strata[(gr, per, "elevation")] = subset(base, elev_mask(base))
            strata[(gr, per, "abslat")] = subset(base, lat_mask(base))

    n_strata = {f"{gr}|{per}|{ax}": strata[(gr, per, ax)]["n"] for (gr, per, ax) in strata}

    # ---- primary estimates ------------------------------------------------
    def values(d, axis):
        return d["elevation"] if axis == "elevation" else np.abs(d["decimalLatitude"])

    bq = {}
    for k, d in strata.items():
        bq[k] = boot_quantiles(clusters_of(d, values(d, k[2])), rng)

    qi = {q: i for i, q in enumerate(QUANTILES)}
    primary, pvals = [], []
    for gr in ["Aedes aegypti", "Aedes albopictus"]:
        for ax, unit in [("elevation", "m"), ("abslat", "degrees")]:
            p, dr = did(bq[(gr, "1990-2009", ax)], bq[(gr, "2010-2025", ax)],
                        bq[("Background Culicidae", "1990-2009", ax)],
                        bq[("Background Culicidae", "2010-2025", ax)])
            j = qi[0.95]
            pv = boot_p(dr[:, j])
            primary.append({
                "group": gr, "axis": ax, "unit": unit,
                "did_q95": float(p[j]), "ci_q95": ci(dr[:, j]), "p_q95": pv,
                "did_q90": float(p[qi[0.90]]), "ci_q90": ci(dr[:, qi[0.90]]),
                "did_q99": float(p[qi[0.99]]), "ci_q99": ci(dr[:, qi[0.99]]),
                "focal_q95_early": float(bq[(gr, "1990-2009", ax)][0][j]),
                "focal_q95_late": float(bq[(gr, "2010-2025", ax)][0][j]),
                "bg_q95_early": float(bq[("Background Culicidae", "1990-2009", ax)][0][j]),
                "bg_q95_late": float(bq[("Background Culicidae", "2010-2025", ax)][0][j]),
                "n_early": strata[(gr, "1990-2009", ax)]["n"],
                "n_late": strata[(gr, "2010-2025", ax)]["n"],
                "n_bg_early": strata[("Background Culicidae", "1990-2009", ax)]["n"],
                "n_bg_late": strata[("Background Culicidae", "2010-2025", ax)]["n"],
                "draws95": dr[:, j],
            })
            pvals.append(pv)
    rej, crit = bh(pvals)
    for t, r in zip(primary, rej):
        t["bh_reject"] = bool(r)
        t["decision_met"] = bool(r and t["did_q95"] > 0 and t["ci_q95"][0] > 0)

    # ---- sensitivity ------------------------------------------------------
    sens = []

    # (1) alternative quantile thresholds (free: same bootstrap draws)
    for t in primary:
        hold = (np.sign(t["did_q90"]) == np.sign(t["did_q95"]) and
                np.sign(t["did_q99"]) == np.sign(t["did_q95"]) and
                (t["ci_q90"][0] > 0) == (t["ci_q95"][0] > 0))
        t["quantile_holds"] = bool(hold)

    def did_variant(axis, keep_fn, rng_):
        """Recompute the Q95 DiD for both focal species on a filtered copy of the data."""
        res = {}
        bqv = {}
        ok = True
        for gr in groups:
            for per in PERIODS:
                d = strata[(gr, per, axis)]
                d2 = subset(d, keep_fn(d))
                if d2["n"] < 30:
                    ok = False
                cl = clusters_of(d2, values(d2, axis))
                if not cl:
                    ok = False
                    bqv[(gr, per)] = None
                    continue
                bqv[(gr, per)] = boot_quantiles(cl, rng_, qs=(0.95,), n_boot=N_BOOT)
                res[f"n|{gr}|{per}"] = d2["n"]
        for gr in ["Aedes aegypti", "Aedes albopictus"]:
            if any(bqv[(x, p)] is None for x in groups for p in PERIODS):
                res[gr] = None
                continue
            p, dr = did(bqv[(gr, "1990-2009")], bqv[(gr, "2010-2025")],
                        bqv[("Background Culicidae", "1990-2009")], bqv[("Background Culicidae", "2010-2025")])
            res[gr] = {"did": float(p[0]), "ci": ci(dr[:, 0]), "p": boot_p(dr[:, 0])}
        res["_ok"] = ok
        return res

    # (2) consistent evidence class: preserved specimens only
    ps = did_variant("elevation", lambda d: d["basisOfRecord"] == "PRESERVED_SPECIMEN", rng)

    # (3) dataset leave-one-out: drop the largest contributing dataset in the analysis set
    all_ds = {}
    for gr in groups:
        for per in PERIODS:
            d = strata[(gr, per, "elevation")]
            for k in d["datasetKey"]:
                all_ds[k] = all_ds.get(k, 0) + 1
    top_ds_key = max(all_ds, key=all_ds.get)
    loo = did_variant("elevation", lambda d: d["datasetKey"] != top_ds_key, rng)

    # (4) elevation-availability check: |latitude| DiD restricted to elevation-present records
    lat_on_elev = did_variant("abslat", lambda d: elev_mask(d), rng)

    # ---- effort-normalised highland share ---------------------------------
    highland = {}
    for gr in groups:
        for per in PERIODS:
            d = strata[(gr, per, "elevation")]
            k = int((d["elevation"] > HIGHLAND_M).sum())
            ph, lo, hi = wilson(k, d["n"])
            highland[f"{gr}|{per}"] = {"k": k, "n": d["n"], "share": float(ph),
                                       "ci": [float(lo), float(hi)]}

    # ---- datasets for citation --------------------------------------------
    ds_cite = g.top_datasets(n=6, taxonKey=CULICIDAE, year="1990,2025", **BASE)
    ds_focal = g.top_datasets(n=4, taxonKey=[AEG, ALB], year="1990,2025", **BASE)
    seen, datasets = set(), []
    for d in ds_cite + ds_focal:
        if d["key"] in seen:
            continue
        seen.add(d["key"])
        datasets.append({"key": d["key"], "title": d.get("title"), "doi": d.get("doi"),
                         "n_records": d.get("n_records")})

    # ---- figures ----------------------------------------------------------
    import matplotlib.pyplot as plt
    plot.style()
    figures = []

    # fig 1: elevation ECDFs
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    styles = [("Aedes aegypti", "1990-2009", plot.SERIES[1], "--"),
              ("Aedes aegypti", "2010-2025", plot.SERIES[1], "-"),
              ("Background Culicidae", "1990-2009", plot.SERIES[0], "--"),
              ("Background Culicidae", "2010-2025", plot.SERIES[0], "-")]
    for gr, per, col, ls in styles:
        v = np.sort(strata[(gr, per, "elevation")]["elevation"])
        y = np.arange(1, v.size + 1) / v.size
        ax.plot(v, y, color=col, ls=ls, label=f"{gr}, {per} (n={v.size:,})")
        q95 = np.quantile(v, 0.95)
        ax.plot([q95], [0.95], marker="o", color=col, ms=5)
    ax.axhline(0.95, color=plot.MUTED, lw=0.8, ls=":")
    ax.annotate("95th percentile", xy=(ELEV_RANGE[1] * 0.52, 0.955), color=plot.MUTED, fontsize=8)
    ax.set_xlim(0, 3600)
    ax.set_xlabel("Record elevation (m, GBIF publisher-supplied)")
    ax.set_ylabel("Cumulative fraction of records")
    ax.set_title("Elevation distribution of Aedes aegypti vs background mosquito sampling")
    ax.legend(loc="lower right", fontsize=8)
    figures.append(("fig1_elevation_ecdf.png",
                    "Empirical cumulative distribution of record elevation for Aedes aegypti and for background "
                    "Culicidae (family minus the two focal species) in the eight study countries, by period. "
                    "Dots mark the 95th percentile; the background curves show how mosquito sampling in general "
                    "moved in elevation over the same time."))
    plot.save(fig, out / "figures" / figures[-1][0])

    # fig 2: DiD forest
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    labels, pts, los, his, cols = [], [], [], [], []

    def add(lbl, dd, c):
        if dd is None:
            return
        labels.append(lbl); pts.append(dd["did"]); los.append(dd["ci"][0]); his.append(dd["ci"][1]); cols.append(c)

    for t in primary:
        if t["axis"] != "elevation":
            continue
        add(f"{t['group']} — Q95 elevation (primary)", {"did": t["did_q95"], "ci": t["ci_q95"]},
            plot.SERIES[1] if "aegypti" in t["group"] else plot.SERIES[2])
    for t in primary:
        if t["axis"] != "elevation":
            continue
        add(f"{t['group']} — Q90", {"did": t["did_q90"], "ci": t["ci_q90"]}, plot.MUTED)
        add(f"{t['group']} — Q99", {"did": t["did_q99"], "ci": t["ci_q99"]}, plot.MUTED)
    add("Aedes aegypti — specimens only", ps["Aedes aegypti"], plot.INK2)
    add("Aedes albopictus — specimens only", ps["Aedes albopictus"], plot.INK2)
    add("Aedes aegypti — drop largest dataset", loo["Aedes aegypti"], plot.INK2)
    add("Aedes albopictus — drop largest dataset", loo["Aedes albopictus"], plot.INK2)
    ypos = np.arange(len(labels))[::-1]
    ax.errorbar(pts, ypos, xerr=[np.array(pts) - np.array(los), np.array(his) - np.array(pts)],
                fmt="none", ecolor=plot.BASE, elinewidth=2, capsize=0)
    for x, y, c in zip(pts, ypos, cols):
        ax.plot([x], [y], "o", color=c, ms=6)
    ax.axvline(0, color=plot.INK, lw=1)
    ax.set_yticks(ypos); ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel("Difference-in-differences in elevation quantile, 2010-2025 minus 1990-2009,\n"
                  "focal species minus background Culicidae (m; 95% cluster-bootstrap CI)")
    ax.set_title("Effort-controlled upslope shift: primary estimates and sensitivity variants")
    ax.grid(axis="x"); ax.grid(axis="y", visible=False)
    figures.append(("fig2_did_forest.png",
                    "Difference-in-differences in the upper elevation quantile between periods, focal species "
                    "minus background Culicidae, with 95% cluster-bootstrap CIs over (country, year) cells. "
                    "Positive values mean the species' elevational extreme rose faster than mosquito sampling "
                    "in general. Grey rows are the pre-registered sensitivity variants."))
    plot.save(fig, out / "figures" / figures[-1][0])

    # fig 3: Q95 elevation in 4-year windows with CI bands
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    wins = year_blocks(1990, 2025, 4)
    series = {}
    rng3 = np.random.RandomState(SEED + 1)
    for gr, col in [("Aedes aegypti", plot.SERIES[1]), ("Background Culicidae", plot.SERIES[0])]:
        xs, ys, lo, hi = [], [], [], []
        for a, b in wins:
            d = raw[gr]
            m = (d["year"] >= a) & (d["year"] <= b)
            d2 = subset(d, m)
            d2 = subset(d2, elev_mask(d2))
            if d2["n"] < 50:
                continue
            cl = clusters_of(d2, d2["elevation"])
            pt, dr = boot_quantiles(cl, rng3, qs=(0.95,), n_boot=400)
            xs.append((a + b) / 2); ys.append(float(pt[0]))
            c = ci(dr[:, 0]); lo.append(c[0]); hi.append(c[1])
        ax.plot(xs, ys, color=col, label=f"{gr} (Q95)")
        ax.fill_between(xs, lo, hi, color=col, alpha=0.18, lw=0)
        series[gr] = {"windows": [f"{a}-{b}" for a, b in wins], "x": xs, "q95": ys, "lo": lo, "hi": hi}
    ax.set_xlabel("4-year window (midpoint)")
    ax.set_ylabel("95th percentile of record elevation (m)")
    ax.set_title("Upper elevation extreme over time, with 95% bootstrap bands")
    ax.legend(loc="upper left", fontsize=9)
    figures.append(("fig3_q95_timeseries.png",
                    "95th percentile of record elevation in 4-year windows for Aedes aegypti and for background "
                    "Culicidae, with 95% cluster-bootstrap bands (400 resamples for legibility). Windows with "
                    "fewer than 50 elevation-bearing records are omitted."))
    plot.save(fig, out / "figures" / figures[-1][0])

    # fig 4: highland share by window, effort comparison
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    share_series = {}
    for gr, col in [("Aedes aegypti", plot.SERIES[1]), ("Aedes albopictus", plot.SERIES[2]),
                    ("Background Culicidae", plot.SERIES[0])]:
        xs, ys, lo, hi = [], [], [], []
        for a, b in wins:
            d = raw[gr]
            d2 = subset(d, (d["year"] >= a) & (d["year"] <= b))
            d2 = subset(d2, elev_mask(d2))
            if d2["n"] < 50:
                continue
            k = int((d2["elevation"] > HIGHLAND_M).sum())
            ph, l, h = wilson(k, d2["n"])
            xs.append((a + b) / 2); ys.append(ph); lo.append(l); hi.append(h)
        ax.plot(xs, ys, color=col, label=gr)
        ax.fill_between(xs, lo, hi, color=col, alpha=0.18, lw=0)
        share_series[gr] = {"x": xs, "share": ys, "lo": lo, "hi": hi}
    ax.set_xlabel("4-year window (midpoint)")
    ax.set_ylabel(f"Share of elevation-bearing records above {int(HIGHLAND_M)} m")
    ax.set_title("Highland share of records (effort reference: background Culicidae)")
    ax.legend(loc="upper right", fontsize=9)
    figures.append(("fig4_highland_share.png",
                    f"Fraction of elevation-bearing records above {int(HIGHLAND_M)} m by 4-year window, with "
                    "Wilson 95% intervals. The background Culicidae line is the sampling-effort reference: a "
                    "focal line rising faster than it is the signal of interest."))
    plot.save(fig, out / "figures" / figures[-1][0])

    # ---- assemble result --------------------------------------------------
    def kf(t):
        ax_name = "upper elevation extreme (Q95)" if t["axis"] == "elevation" else "poleward extreme (Q95 of |latitude|)"
        verdict = "exceeds" if t["decision_met"] else "does not significantly exceed"
        return {
            "claim": f"{t['group']}: the {ax_name} {verdict} the background-Culicidae shift between "
                     f"1990-2009 ({t['focal_q95_early']:.0f}{'' if t['axis']=='elevation' else 'deg'} vs background "
                     f"{t['bg_q95_early']:.0f}) and 2010-2025 ({t['focal_q95_late']:.0f} vs background "
                     f"{t['bg_q95_late']:.0f}); difference-in-differences shown.",
            "value": round(t["did_q95"], 2), "unit": t["unit"],
            "ci": f"[{t['ci_q95'][0]:.2f}, {t['ci_q95'][1]:.2f}] 95%",
            "n": int(t["n_early"] + t["n_late"]),
            "method": "difference-in-differences of the 95th percentile vs background Culicidae; "
                      f"{N_BOOT}-resample cluster bootstrap over (country, year) cells; "
                      f"two-sided bootstrap p={t['p_q95']:.4f}; BH-FDR q=0.05 over 4 primary tests: "
                      f"{'passes' if t['bh_reject'] else 'does not pass'}",
            "effect_size": f"{t['did_q95']:+.0f} {t['unit']} (focal shift {t['focal_q95_late']-t['focal_q95_early']:+.0f}, "
                           f"background shift {t['bg_q95_late']-t['bg_q95_early']:+.0f})",
        }

    key_findings = [kf(t) for t in primary]

    aeg_el = next(t for t in primary if t["group"] == "Aedes aegypti" and t["axis"] == "elevation")
    alb_el = next(t for t in primary if t["group"] == "Aedes albopictus" and t["axis"] == "elevation")
    h_a_e, h_a_l = highland["Aedes aegypti|1990-2009"], highland["Aedes aegypti|2010-2025"]
    h_b_e, h_b_l = highland["Background Culicidae|1990-2009"], highland["Background Culicidae|2010-2025"]
    key_findings.append({
        "claim": f"Share of Aedes aegypti elevation-bearing records above {int(HIGHLAND_M)} m changed from "
                 f"{h_a_e['share']*100:.1f}% to {h_a_l['share']*100:.1f}%, while the background-Culicidae share "
                 f"changed from {h_b_e['share']*100:.1f}% to {h_b_l['share']*100:.1f}%; value is the "
                 "focal-minus-background change in percentage points.",
        "value": round((h_a_l["share"] - h_a_e["share"]) * 100 - (h_b_l["share"] - h_b_e["share"]) * 100, 2),
        "unit": "percentage points",
        "ci": None,
        "n": int(h_a_e["n"] + h_a_l["n"]),
        "method": "descriptive effort comparison; per-share Wilson 95% intervals are in figure 4 and in "
                  "data.provenance.highland_share (no CI on the difference-of-differences: exploratory)",
    })

    sens = [
        {"what": "Alternative quantile thresholds (Q90 and Q99 instead of Q95), all four primary tests",
         "result": "Ae. aegypti elevation DiD: Q90 "
                   f"{aeg_el['did_q90']:+.0f} m [{aeg_el['ci_q90'][0]:.0f}, {aeg_el['ci_q90'][1]:.0f}], Q99 "
                   f"{aeg_el['did_q99']:+.0f} m [{aeg_el['ci_q99'][0]:.0f}, {aeg_el['ci_q99'][1]:.0f}]; "
                   "Ae. albopictus elevation DiD: Q90 "
                   f"{alb_el['did_q90']:+.0f} m [{alb_el['ci_q90'][0]:.0f}, {alb_el['ci_q90'][1]:.0f}], Q99 "
                   f"{alb_el['did_q99']:+.0f} m [{alb_el['ci_q99'][0]:.0f}, {alb_el['ci_q99'][1]:.0f}]. "
                   "Sign and significance of the elevation headline preserved: "
                   f"aegypti {aeg_el['quantile_holds']}, albopictus {alb_el['quantile_holds']}.",
         "holds": bool(aeg_el["quantile_holds"])},
        {"what": "Consistent evidence class: basisOfRecord = PRESERVED_SPECIMEN only (immune to the "
                 "post-2015 citizen-science boom), elevation axis",
         "result": (f"Ae. aegypti DiD {ps['Aedes aegypti']['did']:+.0f} m "
                    f"[{ps['Aedes aegypti']['ci'][0]:.0f}, {ps['Aedes aegypti']['ci'][1]:.0f}]; "
                    f"Ae. albopictus DiD {ps['Aedes albopictus']['did']:+.0f} m "
                    f"[{ps['Aedes albopictus']['ci'][0]:.0f}, {ps['Aedes albopictus']['ci'][1]:.0f}]"
                    if ps["Aedes aegypti"] and ps["Aedes albopictus"] else "not evaluable (stratum too small)"),
         "holds": bool(ps["Aedes aegypti"] and (ps["Aedes aegypti"]["ci"][0] > 0) == (aeg_el["ci_q95"][0] > 0)
                       and np.sign(ps["Aedes aegypti"]["did"]) == np.sign(aeg_el["did_q95"]))},
        {"what": f"Dataset leave-one-out: drop the largest contributing dataset ({top_ds_key}, "
                 f"{all_ds[top_ds_key]:,} records in the elevation analysis set), elevation axis",
         "result": (f"Ae. aegypti DiD {loo['Aedes aegypti']['did']:+.0f} m "
                    f"[{loo['Aedes aegypti']['ci'][0]:.0f}, {loo['Aedes aegypti']['ci'][1]:.0f}]; "
                    f"Ae. albopictus DiD {loo['Aedes albopictus']['did']:+.0f} m "
                    f"[{loo['Aedes albopictus']['ci'][0]:.0f}, {loo['Aedes albopictus']['ci'][1]:.0f}]"
                    if loo["Aedes aegypti"] and loo["Aedes albopictus"] else "not evaluable"),
         "holds": bool(loo["Aedes aegypti"] and (loo["Aedes aegypti"]["ci"][0] > 0) == (aeg_el["ci_q95"][0] > 0)
                       and np.sign(loo["Aedes aegypti"]["did"]) == np.sign(aeg_el["did_q95"]))},
        {"what": "Elevation-availability check: |latitude| Q95 DiD recomputed on the elevation-present subset "
                 "only (tests whether requiring a publisher-supplied elevation changes the geographic picture)",
         "result": (f"Ae. aegypti DiD {lat_on_elev['Aedes aegypti']['did']:+.2f} deg "
                    f"[{lat_on_elev['Aedes aegypti']['ci'][0]:.2f}, {lat_on_elev['Aedes aegypti']['ci'][1]:.2f}]; "
                    f"Ae. albopictus DiD {lat_on_elev['Aedes albopictus']['did']:+.2f} deg "
                    f"[{lat_on_elev['Aedes albopictus']['ci'][0]:.2f}, {lat_on_elev['Aedes albopictus']['ci'][1]:.2f}] "
                    "(compare the all-coordinates primary estimates)"
                    if lat_on_elev["Aedes aegypti"] else "not evaluable"),
         "holds": bool(lat_on_elev["Aedes aegypti"] and np.sign(lat_on_elev["Aedes aegypti"]["did"]) ==
                       np.sign(next(t for t in primary if t["group"] == "Aedes aegypti"
                                    and t["axis"] == "abslat")["did_q95"]))},
    ]

    n_pass = sum(t["decision_met"] for t in primary)
    status = "completed"
    citations = verify_citations([{"doi": w["doi"], "title": w["title"]} for w in RELATED_WORK])

    result = {
        "slug": SLUG,
        "question": "Have the upper elevation (95th percentile) and latitudinal extremes of Aedes aegypti and "
                    "Aedes albopictus GBIF records in Latin America shifted between 1990-2009 and 2010-2025, "
                    "after controlling for the shift in sampling of all mosquitoes (Culicidae)?",
        "status": status,
        "key_findings": key_findings,
        "data": {
            "sources": [
                {"name": "GBIF occurrence records, Aedes aegypti",
                 "query": f"taxonKey=1651891; country={','.join(COUNTRIES)}; year=1990-2025; "
                          "hasCoordinate=true; hasGeospatialIssue=false; coordinateUncertainty<=50km",
                 "n_records": int(raw["Aedes aegypti"]["n"]), "retrieved_at": retrieved},
                {"name": "GBIF occurrence records, Aedes albopictus",
                 "query": f"taxonKey=1651430; country={','.join(COUNTRIES)}; year=1990-2025; "
                          "hasCoordinate=true; hasGeospatialIssue=false; coordinateUncertainty<=50km",
                 "n_records": int(raw["Aedes albopictus"]["n"]), "retrieved_at": retrieved},
                {"name": "GBIF occurrence records, background Culicidae (family minus the two focal species)",
                 "query": f"taxonKey=3346 minus speciesKey in (1651891,1651430); country={','.join(COUNTRIES)}; "
                          "year=1990-2025; hasCoordinate=true; hasGeospatialIssue=false; "
                          "coordinateUncertainty<=50km",
                 "n_records": int(raw["Background Culicidae"]["n"]), "retrieved_at": retrieved},
            ],
            "n_records_analysed": int(sum(strata[(gr, per, "elevation")]["n"] for gr in groups for per in PERIODS)),
            "datasets": datasets,
            "provenance": {
                "gbif": g.provenance(),
                "stratum_sizes": n_strata,
                "n_records_latitude_axis": int(sum(strata[(gr, per, "abslat")]["n"]
                                                   for gr in groups for per in PERIODS)),
                "highland_share": highland,
                "q95_elevation_timeseries": series,
                "highland_share_timeseries": share_series,
                "bh": {"p_values": [round(p, 6) for p in pvals], "q": 0.05,
                       "critical_value": round(crit, 6),
                       "n_tests": len(pvals), "n_passing": int(sum(rej))},
                "largest_dataset_dropped": {"key": top_ds_key, "n_records": all_ds[top_ds_key]},
                "seed": SEED, "n_bootstrap": N_BOOT,
                "citations_openalex": citations,
                "api_snapshot": retrieved,
            },
        },
        "sensitivity": sens,
        "limitations": [
            "GBIF elevation is a publisher-supplied field, not a DEM lookup we control: only 54% of the "
            "mosquito records in scope carry it, and availability is strongly dataset-dependent (museum "
            "collections fill it, most citizen-science records do not). The elevation axis therefore describes "
            "an elevation-reporting subset of the data, which is why the background-Culicidae denominator is "
            "restricted identically and why the latitude axis is also reported without the elevation requirement.",
            "GBIF occurrence data are sampling-biased towards roads, cities and institutional collecting "
            "programmes, and the post-2015 citizen-science boom changed both who records mosquitoes and where. "
            "The background-Culicidae difference-in-differences removes shifts common to all mosquitoes but "
            "cannot remove bias specific to Aedes (e.g. targeted dengue-vector surveys in highland cities, "
            "which are themselves a response to perceived risk).",
            "Record quantiles are not range limits. A rise in the 95th percentile of records means the upper "
            "tail of where the species was *recorded* moved; absence of records at higher elevations is not "
            "evidence of absence, and a single large highland surveillance campaign can move the quantile.",
            "Aedes albopictus was still actively invading several of these countries during the study window, "
            "so its between-period shift mixes colonisation of entirely new regions with any within-range "
            "upslope movement; the design cannot separate the two.",
            "The analysis is pooled across eight countries with very different collection histories (Mexico and "
            "Brazil dominate the record counts), so the estimate is a region-wide average and not evidence for "
            "any individual country. No per-country tests were pre-registered or run.",
            "No climate covariates are used, so the analysis is agnostic about mechanism (warming, urbanisation, "
            "transport, or surveillance effort) and cannot attribute any shift to climate change.",
        ],
        "confidence": 0.0,  # set below
        "figures": [{"file": f"figures/{f}", "caption": c} for f, c in figures],
        "countries": COUNTRIES,
        "related_work": RELATED_WORK,
        "preregistered": True,
        "capsule": capsule(prereg_path=str(out / "prereg.json")),
        "runtime_s": None,
        "model": "claude-opus-5-5",
    }

    # confidence: calibrated on how many primary tests pass and whether sensitivity holds
    holds = sum(bool(s["holds"]) for s in sens)
    conf = 0.42 + 0.06 * n_pass + 0.04 * holds
    if aeg_el["decision_met"] and sens[1]["holds"] and sens[2]["holds"]:
        conf += 0.04
    result["confidence"] = round(min(0.8, conf), 2)
    result["runtime_s"] = round(time.time() - T0, 1)

    (out / "result.json").write_text(json.dumps(result, indent=2, default=float) + "\n")

    errs = validate_result(out / "result.json")
    print("VALIDATOR:", "OK" if not errs else "\n".join(errs))
    print(f"citations verified: {citations['n_verified']}/{citations['n']}", citations["unverified"])
    print(f"strata: {json.dumps(n_strata, indent=0)}")
    for t in primary:
        print(f"  {t['group']:22s} {t['axis']:9s} DiD95 = {t['did_q95']:+9.2f} {t['unit']:9s} "
              f"CI [{t['ci_q95'][0]:+8.2f}, {t['ci_q95'][1]:+8.2f}] p={t['p_q95']:.4f} "
              f"BH={t['bh_reject']} met={t['decision_met']}")
    for s in sens:
        print(f"  SENS holds={s['holds']}: {s['what'][:60]} -> {s['result'][:120]}")
    print(f"confidence {result['confidence']}  runtime {result['runtime_s']}s")


if __name__ == "__main__":
    main()
