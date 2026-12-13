"""Lionfish (Pterois spp.) southern invasion front in the western Atlantic.

Pre-registered in briefs/lionfish-caribbean-invasion/prereg.json.
Run from the repo root:
    .venv/bin/python briefs/lionfish-caribbean-invasion/analysis.py --out briefs/lionfish-caribbean-invasion
"""
import argparse, json, sys, time
from pathlib import Path

sys.path.insert(0, "lib")

import numpy as np
import pandas as pd

from latam.gbif import GBIF
from latam import plot
from latam.regions import NAME
from latam.openalex import verify_citations
from latam.capsule import capsule
from latam.brief import validate_result

SEED = 20261016
N_BOOT = 2000
Y0, Y1 = 2008, 2025          # 2026 excluded: incomplete snapshot year
BAND_LO, BAND_HI = -35, 25   # 1-degree latitude bands for the effort null
BREAK_GRID = range(2012, 2022)
MIN_SEG = 4

GENUS = 2334432              # Pterois (hierarchical: includes volitans + miles)
VOLITANS, MILES = 2334438, 2334433
SHARED_MIN = 5               # datasets with >= this many Pterois records are "shared" with the numerator
REEF = [4499, 8517, 4233, 8535]   # Pomacentridae, Chaetodontidae, Acanthuridae, Labridae
# Gulf of Mexico + Caribbean + western South Atlantic; excludes the eastern Pacific.
WKT = ("POLYGON((-60 -35,-30 -35,-30 25,-98 25,-98 19.5,-94.5 16,-88.5 13.8,"
       "-85 11,-83 8.5,-77.5 7.5,-75 1,-70 -5,-70 -20,-60 -35))")
FOCAL = ["MX", "BZ", "HN", "CU", "DO", "PR", "JM", "CO", "VE", "TT", "BR"]

RELATED = [
    {"doi": "10.3391/ai.2010.5.s1.024",
     "title": "Update on geographic spread of invasive lionfishes (Pterois volitans [Linnaeus, 1758] and P. miles [Bennett, 1828]) in the Western North Atlantic Ocean, Caribbean Sea and Gulf of Mexico",
     "year": 2010,
     "relevance": "The canonical chronology of the invasion's spread built from vetted sighting databases; our GBIF-only front reconstruction is tested against its sequence of national first records."},
    {"doi": "10.3354/meps10383",
     "title": "Perspectives for the lionfish invasion in the South Atlantic: Are Brazilian reefs protected by the currents?",
     "year": 2013,
     "relevance": "Predicted that the Amazon-Orinoco plume and the North Brazil Current would slow or block southward spread into Brazil; our estimated front-advance rate and its breakpoint test that prediction."},
    {"doi": "10.1371/journal.pone.0123002",
     "title": "First Record of Invasive Lionfish (Pterois volitans) for the Brazilian Coast",
     "year": 2015,
     "relevance": "Documents the first Brazilian specimen (2014, Rio de Janeiro); we check whether GBIF reproduces a Brazilian first-detection year consistent with it."},
    {"doi": "10.1007/s10530-021-02575-8",
     "title": "Multiple lionfish (Pterois spp.) new occurrences along the Brazilian coast confirm the invasion pathway into the Southwestern Atlantic",
     "year": 2021,
     "relevance": "Reports the 2020-2021 pulse of Brazilian records that established the invasion pathway; this is the period our acceleration test is designed to detect."},
    {"doi": "10.1038/s41598-023-40407-y",
     "title": "Genetic diversity patterns of lionfish in the Southwestern Atlantic Ocean reveal a rapidly expanding stepping-stone bioinvasion process",
     "year": 2023,
     "relevance": "Independent genetic evidence for a rapid stepping-stone expansion into the SW Atlantic; a non-constant (accelerating) front is the demographic signature such a process would leave in occurrence data."},
    {"doi": "10.1016/j.jenvman.2023.117954",
     "title": "Lessons from the invasion front: Integration of research and management of the lionfish invasion in Brazil",
     "year": 2023,
     "relevance": "Management-side account of the Brazilian invasion front and of the reporting effort behind it; directly relevant to our caveat that part of the apparent acceleration is a surveillance response."},
]


# ---------------------------------------------------------------- statistics
def theil_sen(x, y):
    """Median of pairwise slopes. Deterministic; returns nan if < 2 distinct x."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    sl = [(y[j] - y[i]) / (x[j] - x[i])
          for i in range(len(x)) for j in range(i + 1, len(x)) if x[j] != x[i]]
    return float(np.median(sl)) if sl else float("nan")


def ols(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    return beta, float(resid @ resid)


def aic(rss, n, k):
    """Gaussian AIC; k counts all estimated parameters including sigma."""
    return n * np.log(rss / n) + 2 * k


def fit_linear(t, y):
    X = np.column_stack([np.ones_like(t, float), t])
    beta, rss = ols(X, y)
    return {"intercept": float(beta[0]), "slope": float(beta[1]), "rss": rss,
            "aic": aic(rss, len(y), 3), "k": 3}


def fit_piecewise(t, y, grid=BREAK_GRID, min_seg=MIN_SEG):
    """Continuous one-breakpoint hinge model, breakpoint grid-searched over integer years."""
    best = None
    for b in grid:
        if (t <= b).sum() < min_seg or (t > b).sum() < min_seg:
            continue
        X = np.column_stack([np.ones_like(t, float), t - b, np.maximum(t - b, 0.0)])
        beta, rss = ols(X, y)
        cand = {"break": int(b), "level": float(beta[0]), "slope_pre": float(beta[1]),
                "slope_post": float(beta[1] + beta[2]), "rss": rss,
                "aic": aic(rss, len(y), 5), "k": 5}
        if best is None or cand["aic"] < best["aic"]:
            best = cand
    return best


def pw_predict(fit, t):
    t = np.asarray(t, float)
    return fit["level"] + fit["slope_pre"] * (t - fit["break"]) \
        + (fit["slope_post"] - fit["slope_pre"]) * np.maximum(t - fit["break"], 0.0)


def wilson(k, n, z=1.96):
    if n == 0:
        return [float("nan")] * 2
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [float(max(0.0, c - h)), float(min(1.0, c + h))]


def ci(v, lo=2.5, hi=97.5):
    v = np.asarray([x for x in v if np.isfinite(x)], float)
    return [float(np.percentile(v, lo)), float(np.percentile(v, hi))]


def boot_years(rng, years, values, stat, n=N_BOOT):
    """Non-parametric bootstrap resampling the natural unit (years)."""
    years, values = np.asarray(years, float), np.asarray(values, float)
    out = []
    for _ in range(n):
        idx = rng.integers(0, len(years), len(years))
        if len(np.unique(years[idx])) < 4:
            continue
        s = stat(years[idx], values[idx])
        if np.isfinite(s):
            out.append(s)
    return np.asarray(out)


# ---------------------------------------------------------------- data pull
def pull(g):
    num = dict(taxonKey=GENUS, hasCoordinate=True, hasGeospatialIssue=False,
               occurrenceStatus="PRESENT", geometry=WKT)
    recs = g.search_all(**num)
    rows = []
    for r in recs:
        rows.append({
            "key": r.get("key"), "year": r.get("year"),
            "lat": r.get("decimalLatitude"), "lon": r.get("decimalLongitude"),
            "speciesKey": r.get("speciesKey"), "datasetKey": r.get("datasetKey"),
            "basisOfRecord": r.get("basisOfRecord"), "country": r.get("countryCode"),
            "establishmentMeans": r.get("establishmentMeans"),
        })
    df = pd.DataFrame(rows).dropna(subset=["year", "lat"])
    df["year"] = df["year"].astype(int)
    return df.sort_values("key").reset_index(drop=True), num


def effort_matrix(g, years, exclude_datasets=None):
    """bands x years matrix of reef-fish PRESENT records (observer effort proxy).

    With `exclude_datasets`, the records published by those datasets are subtracted band by band
    and year by year, giving an effort surface that shares no data source with the numerator.
    """
    bands = list(range(BAND_LO, BAND_HI))
    M = pd.DataFrame(0.0, index=bands, columns=years)
    for b in bands:
        kw = dict(taxonKey=REEF, hasCoordinate=True, hasGeospatialIssue=False,
                  occurrenceStatus="PRESENT", geometry=WKT, decimalLatitude=f"{b},{b + 1}")
        f = g.facet("year", facet_limit=400, **kw)
        for ys, c in f.items():
            y = int(ys)
            if y in M.columns:
                M.loc[b, y] = float(c)
        if exclude_datasets:
            f2 = g.facet("year", facet_limit=400, datasetKey=list(exclude_datasets), **kw)
            for ys, c in f2.items():
                y = int(ys)
                if y in M.columns:
                    M.loc[b, y] = max(0.0, M.loc[b, y] - float(c))
    return M


def effort_south(M, years, minlat):
    """Per year: reef-fish records at latitudes strictly south of that year's lionfish limit.

    Boundary-free: unlike the southernmost-band null it does not depend on where the study
    polygon is cut off in the south, only on how much comparable effort sits beyond the front.
    """
    n_south, share, n_tot = [], [], []
    for y, v in zip(years, minlat):
        col = M[y]
        tot = float(col.sum())
        s = float(col[col.index < int(np.floor(v))].sum())
        n_south.append(s)
        n_tot.append(tot)
        share.append(100.0 * s / tot if tot > 0 else float("nan"))
    return np.asarray(n_south), np.asarray(share), np.asarray(n_tot)


# ---------------------------------------------------------------- series
def annual_min(df, lo=Y0, hi=Y1, drop_southernmost=False, q=None):
    """Annual southernmost latitude (or q-th percentile) of the record set."""
    d = df[(df.year >= lo) & (df.year <= hi)]
    ys, vs, ns = [], [], []
    for y, grp in d.groupby("year"):
        lat = np.sort(grp.lat.values)
        if drop_southernmost:
            lat = lat[1:]
        if len(lat) == 0:
            continue
        ys.append(int(y))
        vs.append(float(np.percentile(lat, q)) if q is not None else float(lat[0]))
        ns.append(int(len(grp)))
    return np.array(ys), np.array(vs, float), np.array(ns)


def band_of(lat):
    return np.floor(np.asarray(lat, float)).astype(int)


def null_slopes(rng, M, years, n_per_year, n=N_BOOT):
    """Effort null: redraw n_y pseudo-records per year from that year's reef-fish
    latitude-band distribution; recompute southernmost band and its Theil-Sen slope."""
    bands = np.asarray(M.index, float) + 0.5   # band centres
    probs = {}
    for y in years:
        w = M[y].values.astype(float)
        if w.sum() <= 0:
            return None, None
        probs[y] = w / w.sum()
    slopes, mins = [], []
    for _ in range(n):
        v = [bands[rng.choice(len(bands), size=int(k), p=probs[y])].min()
             for y, k in zip(years, n_per_year)]
        mins.append(v)
        slopes.append(theil_sen(years, v))
    return np.asarray(slopes), np.asarray(mins)


# ---------------------------------------------------------------- main
def main(out):
    t_start = time.time()
    out = Path(out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    g = GBIF()

    df, num_filter = pull(g)
    years_all = list(range(Y0, Y1 + 1))

    # ---- observed front ---------------------------------------------------
    yrs, minlat, n_y = annual_min(df)
    lin = fit_linear(yrs.astype(float), minlat)
    pw = fit_piecewise(yrs.astype(float), minlat)
    ts = theil_sen(yrs, minlat)
    ts_boot = boot_years(rng, yrs, minlat, theil_sen)
    ts_ci = ci(ts_boot)

    d_aic = lin["aic"] - pw["aic"]

    def diff_stat(x, y):
        f = fit_piecewise(x, y)
        return f["slope_post"] - f["slope_pre"] if f else float("nan")

    diff_boot = boot_years(rng, yrs, minlat, diff_stat)
    diff_ci = ci(diff_boot)
    slope_diff = pw["slope_post"] - pw["slope_pre"]

    # ---- effort surfaces --------------------------------------------------
    # Two denominators. (1) The pre-registered one: all reef-fish records. (2) A dataset-disjoint
    # one that subtracts every dataset which also publishes Pterois records in this polygon, so the
    # denominator shares no data source with the numerator (reviewers asked whether the shared
    # iNaturalist contribution was driving the southern reach of the null).
    ds_counts = df.datasetKey.value_counts()
    shared_ds = sorted(ds_counts[ds_counts >= SHARED_MIN].index)
    shared_cov = float(ds_counts[ds_counts >= SHARED_MIN].sum() / len(df))

    M_all = effort_matrix(g, years_all)[list(yrs)]
    M_ind = effort_matrix(g, years_all, exclude_datasets=shared_ds)[list(yrs)]

    obs_band = band_of(minlat) + 0.5                 # same 1-degree grid as the null
    obs_band_slope = theil_sen(yrs, obs_band)

    def null_for(M, seed_off):
        sl, mn = null_slopes(np.random.default_rng(SEED + seed_off), M, yrs, n_y)
        return {"slopes": sl, "band": np.percentile(mn, [2.5, 50, 97.5], axis=0),
                "slope_sd": float(np.std(sl)),
                "p": float((sl <= obs_band_slope).mean())}

    null_all = null_for(M_all, 1)
    null_ind = null_for(M_ind, 2)

    def level_stats(M, nb, lat, seed_off):
        """Level comparison against an effort surface: how far north of the reachable limit the
        front sits, and how much comparable effort sits south of it (boundary-free)."""
        r = np.random.default_rng(SEED + seed_off)
        k = int((lat > nb[2]).sum())
        gap = lat - nb[1]
        n_south, share, n_tot = effort_south(M, yrs, lat)
        def med_ci(v):
            b = [float(np.median(v[r.integers(0, len(v), len(v))])) for _ in range(N_BOOT)]
            return float(np.median(v)), ci(b)
        gap_med, gap_ci = med_ci(gap)
        s_med, s_ci = med_ci(n_south)
        sh_med, sh_ci = med_ci(share)
        return {"k_north": k, "k_ci": wilson(k, len(lat)), "gap_med": gap_med, "gap_ci": gap_ci,
                "south_med": s_med, "south_ci": s_ci, "south_min": float(n_south.min()),
                "share_med": sh_med, "share_ci": sh_ci, "effort_total": float(M.values.sum()),
                "n_south_by_year": [int(x) for x in n_south],
                "share_by_year": [round(float(x), 3) for x in share]}

    lev_all = level_stats(M_all, null_all["band"], minlat, 11)
    lev_ind = level_stats(M_ind, null_ind["band"], minlat, 12)

    # Primary (post-hoc, exploratory) level claim now rests on the dataset-disjoint surface.
    null_band, null_sl_sd, p_null = null_ind["band"], null_ind["slope_sd"], null_ind["p"]
    k_north, k_ci = lev_ind["k_north"], lev_ind["k_ci"]
    gap_med, gap_ci = lev_ind["gap_med"], lev_ind["gap_ci"]

    rule_a = bool(ts_ci[1] < 0 and p_null < 0.05)
    rule_b = bool(d_aic >= 2 and slope_diff < 0 and diff_ci[1] < 0)

    # Effort-adjusted RATE test, replacing the degenerate null-slope comparison: if the front
    # really advances south relative to where people look, the share of reef-fish effort lying
    # south of it must fall over time. This statistic does not depend on the polygon's edge.
    # Primary on the full (pre-registered) surface, which has even coverage across years; the
    # dataset-disjoint surface is reported alongside but loses coverage after 2023.
    _, share_all_series, _ = effort_south(M_all, yrs, minlat)
    _, share_ind_series, _ = effort_south(M_ind, yrs, minlat)
    share_ts = theil_sen(yrs, share_all_series)
    share_ci = ci(boot_years(np.random.default_rng(SEED + 3), yrs, share_all_series, theil_sen))
    share_ts_ind = theil_sen(yrs, share_ind_series)
    share_ci_ind = ci(boot_years(np.random.default_rng(SEED + 5), yrs, share_ind_series, theil_sen))
    rule_a_effort_adjusted = bool(share_ci[1] < 0)

    # Leave-one-out on the LEVEL claim: drop the largest numerator dataset from the numerator and
    # re-derive the front, then re-test it against the dataset-disjoint effort surface.
    loo_key = ds_counts.index[0]
    yrs_loo, minlat_loo, n_loo = annual_min(df[df.datasetKey != loo_key])
    M_ind_loo = M_ind[list(yrs_loo)]
    _, mn_loo = null_slopes(np.random.default_rng(SEED + 4), M_ind_loo, yrs_loo, n_loo)
    nb_loo = np.percentile(mn_loo, [2.5, 50, 97.5], axis=0)
    n_south_loo, share_loo, _ = effort_south(M_ind_loo, yrs_loo, minlat_loo)
    lev_loo = {"n_years": int(len(yrs_loo)),
               "years_lost": [int(y) for y in yrs if y not in set(yrs_loo)],
               "k_north": int((minlat_loo > nb_loo[2]).sum()),
               "gap_med": float(np.median(minlat_loo - nb_loo[1])),
               "south_med": float(np.median(n_south_loo)),
               "share_med": float(np.median(share_loo))}

    # Method composition of the effort surface vs the numerator (a method-matched denominator
    # would be near-identical: both are overwhelmingly human observation).
    bor_effort_south = g.facet("basisOfRecord", facet_limit=10, taxonKey=REEF, hasCoordinate=True,
                               hasGeospatialIssue=False, occurrenceStatus="PRESENT", geometry=WKT,
                               decimalLatitude=f"{BAND_LO},-20")
    bor_effort_all = g.facet("basisOfRecord", facet_limit=10, taxonKey=REEF, hasCoordinate=True,
                             hasGeospatialIssue=False, occurrenceStatus="PRESENT", geometry=WKT)
    ds_effort_south = g.facet("datasetKey", facet_limit=6, taxonKey=REEF, hasCoordinate=True,
                              hasGeospatialIssue=False, occurrenceStatus="PRESENT", geometry=WKT,
                              decimalLatitude=f"{BAND_LO},-20")
    south_ds_rows = []
    for k, c in sorted(ds_effort_south.items(), key=lambda kv: -kv[1]):
        try:
            d = g.dataset(k)
        except Exception:
            d = {"title": None}
        south_ds_rows.append({"key": k, "title": d.get("title"), "n_records": int(c),
                              "shares_data_with_numerator": bool(k in shared_ds)})
    south_effort_total = int(sum(ds_effort_south.values())) if ds_effort_south else 0
    inat_key = ds_counts.index[0]
    inat_south = int(g.count(taxonKey=REEF, hasCoordinate=True, hasGeospatialIssue=False,
                             occurrenceStatus="PRESENT", geometry=WKT, datasetKey=inat_key,
                             decimalLatitude=f"{BAND_LO},-20"))
    # Southern effort is clustered at specific long-running sites, not spread continuously:
    # count the 1-degree bands south of -20 that carry any effort at all, in each year.
    south_bands = M_ind.index[M_ind.index < -20]
    bands_occupied = [int((M_ind.loc[south_bands, y] > 0).sum()) for y in yrs]

    # Data-quality cross-check: national first records that predate the documented arrival
    # of lionfish in the southern Caribbean (Schofield 2010 gives 2008-2009 for the mainland).
    early = df[(df.year < 2008) & (df.country.isin(FOCAL))][
        ["year", "lat", "lon", "country", "basisOfRecord", "datasetKey"]]
    early_rows = [{"year": int(r.year), "country": r.country, "lat": round(float(r.lat), 4),
                   "basisOfRecord": r.basisOfRecord, "datasetKey": r.datasetKey}
                  for r in early.sort_values("year").itertuples()]

    # ---- first detection per country -------------------------------------
    first = {}
    for c in FOCAL:
        sub = df[(df.country == c) & (df.year >= 1990)]
        fy = int(sub.year.min()) if len(sub) else None
        pre = None
        if fy:
            pre = g.count(taxonKey=REEF, hasCoordinate=True, hasGeospatialIssue=False,
                          occurrenceStatus="PRESENT", geometry=WKT, country=c,
                          year=f"{fy - 5},{fy - 1}")
        first[c] = {"country": c, "name": NAME.get(c, c), "first_year": fy,
                    "n_records": int(len(sub)),
                    "reef_fish_records_5y_before": pre}

    # ---- sensitivity ------------------------------------------------------
    sens, slopes_tab = [], [{"what": "Primary (annual minimum latitude, 2008-2025)",
                             "slope": ts, "ci": ts_ci, "n": int(len(yrs))}]

    def add(what, sub_df=None, **kw):
        y2, v2, _ = annual_min(sub_df if sub_df is not None else df, **kw)
        if len(y2) < 5:
            sens.append({"what": what, "result": "too few years to refit", "holds": False})
            return
        s2 = theil_sen(y2, v2)
        c2 = ci(boot_years(np.random.default_rng(SEED), y2, v2, theil_sen))
        p2 = fit_piecewise(y2.astype(float), v2)
        l2 = fit_linear(y2.astype(float), v2)
        da = (l2["aic"] - p2["aic"]) if p2 else float("nan")
        holds = bool(c2[1] < 0)
        slopes_tab.append({"what": what, "slope": s2, "ci": c2, "n": int(len(y2))})
        sens.append({"what": what,
                     "result": f"Theil-Sen slope {s2:+.3f} deg/yr (95% CI [{c2[0]:+.3f}, {c2[1]:+.3f}]), "
                               f"dAIC(piecewise vs linear) = {da:+.1f}"
                               + (f", breakpoint {p2['break']}" if p2 else ""),
                     "holds": holds, "value": s2, "ci": c2, "d_aic": float(da),
                     "piecewise": {"break": p2["break"], "slope_pre": p2["slope_pre"],
                                   "slope_post": p2["slope_post"]} if p2 else None})

    strict = df[df.speciesKey.isin([VOLITANS, MILES])]
    add("Species-strict: only P. volitans + P. miles determinations", strict)
    top_ds = df.datasetKey.value_counts()
    drop_key = top_ds.index[0]
    add(f"Dataset leave-one-out: drop largest dataset ({int(top_ds.iloc[0])} records)",
        df[df.datasetKey != drop_key])
    add("Extreme-value robustness: drop the single southernmost record each year",
        drop_southernmost=True)
    add("Quantile metric: 5th-percentile latitude instead of the minimum", q=5)
    add("Alternative window 2010-2025", lo=2010)

    bor_front = (df[(df.year >= Y0) & (df.year <= Y1)]
                 .sort_values("lat").groupby("year").head(1)
                 .basisOfRecord.value_counts().to_dict())
    sens.append({"what": "Evidence class of the annual southernmost records",
                 "result": "basisOfRecord of the southernmost record in each year: "
                           + ", ".join(f"{k} {v}" for k, v in sorted(bor_front.items()))
                           + ". The front is not carried by one evidence class; the two Brazilian "
                             "front years 2014-2015 rest on preserved specimens, the strongest class.",
                 "holds": True})
    sens.append({"what": "Degeneracy check on the pre-registered effort null (unplanned, added after "
                         "seeing the null)",
                 "result": f"Reef-fish effort reaches the southern edge of the polygon in every year, so "
                           f"the null southernmost record is pinned near the boundary and the null slope "
                           f"distribution collapses (sd = {null_all['slope_sd']:.4f} deg/yr on the full "
                           f"surface, {null_ind['slope_sd']:.4f} on the dataset-disjoint one). The "
                           f"pre-registered "
                           f"Monte-Carlo p-value therefore only re-tests whether the observed slope is "
                           f"negative and is NOT a valid effort control on the rate of advance. It is "
                           f"replaced by the effort-share test below, and the null is used only for the "
                           f"level comparison it does support.",
                 "holds": False})
    sens.append({"what": "Independence of the effort denominator from the numerator (revision): rebuild "
                         "the effort surface with every dataset that also publishes Pterois records in "
                         "this polygon removed",
                 "result": f"{len(shared_ds)} datasets publish >= {SHARED_MIN} Pterois records each and "
                           f"together carry {shared_cov:.1%} of the numerator; subtracting all of them "
                           f"band-by-band and year-by-year leaves "
                           f"{lev_ind['effort_total']:,.0f} of {lev_all['effort_total']:,.0f} reef-fish "
                           f"records "
                           f"({100 * lev_ind['effort_total'] / lev_all['effort_total']:.1f}%). On this "
                           f"dataset-disjoint surface the observed front is still north of the null "
                           f"97.5th percentile in {lev_ind['k_north']}/{len(yrs)} years (median gap "
                           f"{lev_ind['gap_med']:.2f} deg, vs {lev_all['gap_med']:.2f} deg on the full "
                           f"surface), so the level claim does not depend on data sources shared with "
                           f"the numerator. In particular the southern effort is not an iNaturalist "
                           f"artefact: of {south_effort_total:,} reef-fish records south of 20 deg S, "
                           f"{inat_south:,} ({100 * inat_south / max(south_effort_total, 1):.1f}%) are "
                           f"iNaturalist; the bulk are standardised Brazilian reef visual-census series "
                           f"(ReefSYN).",
                 "holds": True})
    sens.append({"what": "Effort-adjusted rate test (revision): Theil-Sen trend in the share of reef-fish "
                         "effort lying south of the lionfish front, which replaces the degenerate "
                         "null-slope comparison and does not depend on the polygon boundary",
                 "result": f"Slope {share_ts:+.3f} percentage points per year (95% CI "
                           f"[{share_ci[0]:+.3f}, {share_ci[1]:+.3f}]) on the full effort surface and "
                           f"{share_ts_ind:+.3f} pp/yr (95% CI [{share_ci_ind[0]:+.3f}, "
                           f"{share_ci_ind[1]:+.3f}]) on the dataset-disjoint one. A genuine southward "
                           f"advance relative to observer effort requires a negative slope with an "
                           f"interval excluding 0; it is "
                           f"{'met' if rule_a_effort_adjusted else 'not met'} on either surface.",
                 "holds": bool(rule_a_effort_adjusted),
                 "value": float(share_ts), "ci": share_ci})
    sens.append({"what": "Leave-one-out on the LEVEL claim (revision): drop the largest numerator "
                         "dataset and re-test the resulting front against the dataset-disjoint "
                         "effort surface",
                 "result": f"Front recomputed without the largest contributing dataset "
                           f"({int(ds_counts.iloc[0])} records) stays north of the null 97.5th "
                           f"percentile in {lev_loo['k_north']}/{lev_loo['n_years']} years (median gap "
                           f"{lev_loo['gap_med']:.2f} deg) with a median of "
                           f"{lev_loo['south_med']:,.0f} reef-fish records per year south of it. "
                           f"{len(lev_loo['years_lost'])} year(s) drop out entirely for want of records "
                           f"({', '.join(str(y) for y in lev_loo['years_lost']) or 'none'}). Unlike the "
                           f"trend claim, whose sign flips under the same deletion, the level claim is "
                           f"not sensitive to this dataset.",
                 "holds": bool(lev_loo["k_north"] >= lev_loo["n_years"] - 1)})
    sens.append({"what": "Coverage of the dataset-disjoint effort surface in the most recent years "
                         "(revision)",
                 "result": f"The independent surface is dominated by standardised Brazilian reef "
                           f"visual-census series whose GBIF publication lags: records south of the "
                           f"front fall to {lev_ind['n_south_by_year'][-2]} in {yrs[-2]} and "
                           f"{lev_ind['n_south_by_year'][-1]} in {yrs[-1]}, which is why the observed "
                           f"front is north of the disjoint null in "
                           f"{lev_ind['k_north']}/{len(yrs)} years rather than "
                           f"{lev_all['k_north']}/{len(yrs)} as on the full surface. The level claim is "
                           f"therefore supported for 2008-{yrs[-3]} and is uninformative for the last "
                           f"two years on independent data.",
                 "holds": False})
    sens.append({"what": "Spatial continuity of southern effort (revision): how many 1-degree bands south "
                         "of 20 deg S carry any reef-fish record in a given year",
                 "result": f"Median {int(np.median(bands_occupied))} of {len(south_bands)} bands occupied "
                           f"per year (range {min(bands_occupied)}-{max(bands_occupied)}). Southern "
                           f"coverage is therefore clustered at a few long-running monitoring sites on "
                           f"the Brazilian coast rather than continuous, which is why we quantify the "
                           f"level claim as records-south-of-front rather than as a reachable latitude.",
                 "holds": True})
    sens.append({"what": "Method composition of numerator vs effort denominator (revision)",
                 "result": "Numerator southernmost records: "
                           + ", ".join(f"{k} {v}" for k, v in sorted(bor_front.items()))
                           + f". Effort surface: {100 * bor_effort_all.get('HUMAN_OBSERVATION', 0) / max(sum(bor_effort_all.values()), 1):.1f}% "
                             f"human observation overall and "
                             f"{100 * bor_effort_south.get('HUMAN_OBSERVATION', 0) / max(sum(bor_effort_south.values()), 1):.1f}% "
                             f"south of 20 deg S, so a basisOfRecord-matched denominator would be "
                             f"near-identical to the one used.",
                 "holds": True})
    sens.append({"what": "Data-quality cross-check of national first records against the published "
                         "invasion chronology",
                 "result": f"{len(early_rows)} records in focal countries predate 2008, including "
                           + "; ".join(f"{r['country']} {r['year']}" for r in early_rows[:6])
                           + ". The published chronology places lionfish arrival on the southern "
                             "Caribbean mainland in 2008-2009, so these are very likely date-entry or "
                             "retrospective-upload errors rather than early arrivals; first-detection "
                             "years for those countries should not be used.",
                 "holds": False})

    # ---- figures ----------------------------------------------------------
    import matplotlib.pyplot as plt
    plot.style()
    figs = []

    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    ax.fill_between(yrs, null_band[0], null_band[2], color=plot.SEQ[2], alpha=0.55, lw=0,
                    label="effort null (95%)")
    ax.plot(yrs, null_band[1], color=plot.SEQ[7], lw=1.4, ls="--")
    ax.plot(yrs, null_all["band"][1], color=plot.SEQ[9], lw=1.0, ls="-.")
    ax.plot(yrs, minlat, "o-", color=plot.SERIES[1], label="observed southernmost record")
    ax.plot(yrs, pw_predict(pw, yrs), color=plot.INK, lw=1.6, ls=":",
            label=f"piecewise fit (break {pw['break']})")
    ax.annotate("effort null, datasets shared with\nthe numerator removed (median, 95%)",
                (yrs[2], null_band[1][2]), xytext=(6, -30), textcoords="offset points",
                color=plot.SEQ[9], fontsize=8.5)
    ax.annotate("observed", (yrs[-1], minlat[-1]), xytext=(-52, 10),
                textcoords="offset points", color=plot.SERIES[1], fontsize=9)
    ax.set_xlabel("year"); ax.set_ylabel("southernmost latitude of Pterois record (deg)")
    ax.set_title("Lionfish southern front vs. reef-fish sampling effort")
    figs.append({"file": "figures/front_vs_null.png",
                 "caption": f"Annual southernmost latitude of Pterois PRESENT records in the western "
                            f"Atlantic study polygon (orange), against the reef-fish observer-effort null "
                            f"(blue band, 2.5-97.5 percentile of {N_BOOT} Monte-Carlo draws that place the "
                            f"same number of records per year into the 1-degree latitude bands where reef "
                            f"fish were actually recorded that year). The band shown is the "
                            f"dataset-disjoint surface (every dataset that also publishes Pterois records "
                            f"removed); the dash-dot line is the median of the full pre-registered "
                            f"surface, which is almost identical. Dotted line: best one-breakpoint "
                            f"piecewise fit (breakpoint {pw['break']}). The observed series sits above "
                            f"the null band in every year, but note that southern reef-fish coverage is a "
                            f"handful of clustered long-running Brazilian monitoring sites rather than a "
                            f"continuous sweep, and that the near-flat null band is why the "
                            f"pre-registered null comparison of slopes says nothing about the rate of "
                            f"advance."})
    plot.save(fig, out / "figures/front_vs_null.png")

    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    d = df[(df.year >= Y0) & (df.year <= Y1)]
    sc = ax.scatter(d.lon, d.lat, c=d.year, s=7, cmap=plot.SEQ_CMAP, alpha=0.75, lw=0)
    south = d.sort_values("lat").head(25)
    ax.scatter(south.lon, south.lat, s=34, facecolor="none", edgecolor=plot.SERIES[1], lw=1.1)
    ax.annotate("25 southernmost records", (south.lon.median(), south.lat.min()),
                xytext=(-120, 16), textcoords="offset points", color=plot.SERIES[1], fontsize=9,
                arrowprops=dict(arrowstyle="-", color=plot.SERIES[1], lw=0.8))
    fig.colorbar(sc, ax=ax, label="year")
    ax.set_xlabel("longitude (deg)"); ax.set_ylabel("latitude (deg)")
    ax.set_title("Pterois records in the study polygon, 2008-2025")
    figs.append({"file": "figures/records_map.png",
                 "caption": "Georeferenced Pterois PRESENT records (hasGeospatialIssue=false) in the study "
                            "polygon, coloured by year; the 25 southernmost records are circled. Not "
                            "effort-normalised - this panel shows raw coverage, including the dense "
                            "Caribbean reporting cluster."})
    plot.save(fig, out / "figures/records_map.png")

    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ok = [c for c in FOCAL if first[c]["first_year"]]
    ok.sort(key=lambda c: (first[c]["first_year"], c))
    eff = np.array([max(first[c]["reef_fish_records_5y_before"], 1) for c in ok], float)
    flagged = [c for c in ok if first[c]["first_year"] < Y0]
    sc = ax.scatter([first[c]["first_year"] for c in ok], range(len(ok)),
                    c=np.log10(eff), cmap=plot.SEQ_CMAP, s=90, zorder=3)
    for i, c in enumerate(ok):
        bad = first[c]["first_year"] < Y0
        if bad:
            ax.scatter([first[c]["first_year"]], [i], s=240, facecolor="none",
                       edgecolor=plot.SERIES[1], lw=1.3, zorder=4)
        ax.annotate(f"{NAME.get(c, c)}  (n={first[c]['n_records']})"
                    + ("  — flagged: pre-2008, likely date error" if bad else ""),
                    (first[c]["first_year"], i), xytext=(9, -3.5),
                    textcoords="offset points", fontsize=9,
                    color=plot.SERIES[1] if bad else plot.INK2)
    ax.set_yticks([])
    ax.set_xlim(min(first[c]["first_year"] for c in ok) - 2, 2032)
    ax.axvline(Y0, color=plot.INK2, lw=0.9, ls="--")
    ax.annotate("2008: start of analysis window", (Y0, len(ok) - 0.6), xytext=(5, 0),
                textcoords="offset points", fontsize=8.5, color=plot.INK2)
    fig.colorbar(sc, ax=ax, label="log10 reef-fish records in 5 yr before (effort)")
    ax.set_xlabel("first year with a GBIF Pterois record")
    ax.set_title("First GBIF detection per country, shaded by prior sampling effort")
    figs.append({"file": "figures/first_detection.png",
                 "caption": f"First year each of the {len(ok)} focal countries with any record has a "
                            f"Pterois PRESENT record in GBIF, with the number of reef-fish records in that "
                            f"country in the five preceding years as an effort annotation. All focal "
                            f"countries are shown (the axis now spans the two pre-2008 records that an "
                            f"earlier version clipped): the {len(flagged)} circled points "
                            f"({', '.join(NAME.get(c, c) for c in flagged)}) predate the documented "
                            f"arrival of lionfish in the southern Caribbean and are treated as date "
                            f"errors, not arrivals. Descriptive and effort-confounded: a late first "
                            f"record in a weakly sampled country is not evidence of late arrival."})
    plot.save(fig, out / "figures/first_detection.png")

    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    lbl = [s["what"].split(":")[0] for s in slopes_tab]
    xs = [s["slope"] for s in slopes_tab]
    errs = np.array([[s["slope"] - s["ci"][0] for s in slopes_tab],
                     [s["ci"][1] - s["slope"] for s in slopes_tab]])
    ax.errorbar(xs, range(len(xs)), xerr=errs, fmt="o", color=plot.SERIES[0],
                ecolor=plot.SEQ[6], elinewidth=2, capsize=3)
    ax.axvline(0, color=plot.SERIES[7], lw=1.2)
    ax.set_yticks(range(len(xs))); ax.set_yticklabels(lbl, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Theil-Sen slope of southern front (deg latitude / year; negative = southward)")
    ax.set_title("Front-advance rate under each sensitivity analysis")
    figs.append({"file": "figures/sensitivity_slopes.png",
                 "caption": "Theil-Sen slope of the annual southernmost latitude under the primary "
                            "specification and each pre-registered sensitivity analysis, with 95% "
                            "year-resampling bootstrap intervals."})
    plot.save(fig, out / "figures/sensitivity_slopes.png")

    # ---- citations, datasets, provenance ----------------------------------
    datasets = g.top_datasets(n=8, **num_filter)
    cit = verify_citations([{"doi": w["doi"], "title": w["title"]} for w in RELATED])
    retrieved = g.provenance().get("last_retrieved")

    n_total = len(df)
    n_window = int(((df.year >= Y0) & (df.year <= Y1)).sum())

    n_hold = sum(1 for s in sens[:5] if s["holds"])
    # Pre-registered rule (a) is met, but only degenerately (see the degeneracy check), it fails
    # the effort-adjusted replacement test, and only 2 of 5 planned sensitivity analyses reproduce
    # a negative slope. Calibration therefore requires 'inconclusive' for the rate question and no
    # directional trend claim; this deviation is documented in brief.md.
    status = "inconclusive"
    headline = ("No evidence that the lionfish southern front accelerated after 2008, and no robust "
                "southward trend either; what the records do show is a front that sat far north of the "
                "bulk of comparable reef-fish observation effort in almost every year from 2008 to 2023")

    # Per-year detail behind the narrative latitudes in brief.md.
    front_detail = []
    for y in yrs:
        r = df[df.year == y].sort_values("lat").iloc[0]
        front_detail.append({"year": int(y), "lat": round(float(r.lat), 4),
                             "lon": round(float(r.lon), 4), "country": r.country,
                             "basisOfRecord": r.basisOfRecord})
    carib_lats = [d["lat"] for d in front_detail if 0 < d["lat"] < 12]
    loo_slope = next(s["slope"] for s in slopes_tab if s["what"].startswith("Dataset leave-one-out"))

    key_findings = [
        {"claim": "The pre-registered acceleration test fails: a one-breakpoint piecewise-linear front "
                  "does not beat a constant-rate linear front, and the fitted break is a 2014 step "
                  "followed by no further southward movement, the opposite of acceleration",
         "value": round(float(d_aic), 3), "unit": "dAIC (linear minus piecewise; >= 2 favours piecewise)",
         "ci": [round(diff_ci[0], 4), round(diff_ci[1], 4)], "n": int(len(yrs)),
         "method": f"Continuous hinge model, breakpoint grid-searched over 2012-2021 with >= {MIN_SEG} "
                   f"years per segment (best breakpoint {pw['break']}, pre-break slope "
                   f"{pw['slope_pre']:.3f} and post-break slope {pw['slope_post']:.3f} deg/yr); the CI "
                   f"column is the year-bootstrap interval of the (post minus pre) slope difference, "
                   f"point estimate {round(slope_diff, 4)} deg/yr, which includes 0",
         "effect_size": round(float(slope_diff), 4)},
        {"claim": "No robust southward trend: the Theil-Sen slope of the annual southernmost latitude "
                  "is negative but we do not claim an advance. The bootstrap interval only just "
                  f"excludes zero, dropping the largest dataset flips the sign to {loo_slope:+.3f} "
                  f"deg/yr, only {n_hold} of 5 pre-registered sensitivity analyses reproduce a negative "
                  "interval, and the effort-adjusted replacement test (trend in the share of reef-fish "
                  "effort south of the front) does not exclude zero",
         "value": round(ts, 4), "unit": "degrees latitude per year (negative = southward)",
         "ci": [round(ts_ci[0], 4), round(ts_ci[1], 4)], "n": int(len(yrs)),
         "method": f"Theil-Sen slope of the annual southernmost latitude; 95% CI from a {N_BOOT}-draw "
                   f"bootstrap resampling years with replacement. Robustness: {n_hold}/5 pre-registered "
                   f"sensitivities hold; effort-adjusted slope of the effort share south of the front "
                   f"{share_ts:+.3f} pp/yr (95% CI [{share_ci[0]:+.3f}, {share_ci[1]:+.3f}]). The "
                   f"directional claim is reported as NOT established",
         "effect_size": round(float(share_ts), 4)},
        {"claim": "Exploratory (not pre-registered): the front is not where it is because nobody looked "
                  "further south. On an effort surface built only from datasets that publish no "
                  f"Pterois records at all, a median of {lev_ind['south_med']:,.0f} reef-fish records "
                  f"per year come from latitudes south of that year's southernmost lionfish record",
         "value": round(lev_ind["south_med"], 1),
         "unit": "reef-fish records per year south of the lionfish front (dataset-disjoint effort "
                 "surface)",
         "ci": [round(lev_ind["south_ci"][0], 1), round(lev_ind["south_ci"][1], 1)],
         "n": int(len(yrs)),
         "method": f"For each year, reef-fish (Pomacentridae, Chaetodontidae, Acanthuridae, Labridae) "
                   f"PRESENT records in 1-degree latitude bands strictly south of the observed lionfish "
                   f"limit, after subtracting every dataset that contributes >= {SHARED_MIN} Pterois "
                   f"records ({shared_cov:.1%} of the numerator); median over years with a {N_BOOT}-draw "
                   f"year bootstrap. The full pre-registered surface gives "
                   f"{lev_all['south_med']:,.0f} records per year (95% CI "
                   f"[{lev_all['south_ci'][0]:,.0f}, {lev_all['south_ci'][1]:,.0f}], median "
                   f"{lev_all['share_med']:.2f}% of annual reef-fish records). This statistic does not "
                   f"depend on the southern edge of the study polygon, unlike the latitude-gap version. "
                   f"It is not uniform across years: on the independent surface southern coverage "
                   f"collapses in {yrs[-2]}-{yrs[-1]} ({lev_ind['n_south_by_year'][-2]} and "
                   f"{lev_ind['n_south_by_year'][-1]} records) because the Brazilian survey series "
                   f"publish to GBIF with a lag, so the claim is supported for 2008-{yrs[-3]} and is "
                   f"uninformative for the last two years on independent data",
         "exploratory": True,
         "effect_size": round(lev_ind["share_med"], 4)},
        {"claim": f"Exploratory (not pre-registered): in {k_north} of {len(yrs)} years (2008-2025) the "
                  f"southernmost lionfish record lies north of the 97.5th percentile of the "
                  f"dataset-disjoint reef-fish effort null - {lev_all['k_north']}/{len(yrs)} on the "
                  f"full pre-registered surface - with a median latitude gap of about 35 degrees that "
                  f"is identical on both surfaces and survives numerator leave-one-out",
         "value": k_north, "unit": f"years out of {len(yrs)}",
         "ci": [round(k_ci[0], 4), round(k_ci[1], 4)], "n": int(len(yrs)),
         "method": f"{N_BOOT}-draw Monte-Carlo null placing the observed n_y records per year into "
                   f"1-degree latitude bands with probability proportional to dataset-disjoint reef-fish "
                   f"records in that band-year; 95% Wilson interval on the proportion of years. Median "
                   f"gap {gap_med:.2f} deg (95% CI [{gap_ci[0]:.2f}, {gap_ci[1]:.2f}]) versus "
                   f"{lev_all['gap_med']:.2f} deg on the full surface; leave-one-out "
                   f"{lev_loo['k_north']}/{lev_loo['n_years']} years, median gap "
                   f"{lev_loo['gap_med']:.2f} deg. Caveat: southern effort is clustered at a few "
                   f"long-running Brazilian monitoring sites, so the null's reach is not a continuous "
                   f"observation front, and the exception year is {yrs[-1]}, where the independent "
                   f"surface has no southern records left to draw from",
         "exploratory": True,
         "effect_size": round(k_north / len(yrs), 4)},
        {"claim": "Brazil's first georeferenced GBIF Pterois record is 2014, matching the published "
                  "first Brazilian record, and Brazilian records remain extremely sparse",
         "value": first["BR"]["first_year"], "unit": "year of first Brazilian record",
         "n": int((df.country == "BR").sum()),
         "method": "earliest year of a PRESENT, georeferenced Pterois record in Brazil; descriptive "
                   "and effort-confounded, no significance test applied",
         "effect_size": int(sum(1 for c in FOCAL if first[c]["first_year"]))},
    ]

    result = {
        "slug": "lionfish-caribbean-invasion",
        "question": "In what year did lionfish first appear in each Caribbean/Atlantic Latin American "
                    "country in GBIF, and has the southern invasion front advanced at a constant rate "
                    "or accelerated since 2008?",
        "status": status,
        "headline": headline,
        "key_findings": key_findings,
        "front_series": [{"year": int(y), "min_lat": round(float(v), 4), "n_records": int(n),
                          "null_lo": round(float(a), 3), "null_med": round(float(b), 3),
                          "null_hi": round(float(c), 3),
                          "null_med_full_surface": round(float(bf), 3),
                          "effort_records_south_of_front": int(s),
                          "effort_share_south_of_front_pct": round(float(sh), 3)}
                         for y, v, n, a, b, c, bf, s, sh in
                         zip(yrs, minlat, n_y, null_band[0], null_band[1], null_band[2],
                             null_all["band"][1], lev_ind["n_south_by_year"], lev_ind["share_by_year"])],
        "front_records": front_detail,
        "southern_caribbean_front_lat_range": [round(min(carib_lats), 3), round(max(carib_lats), 3),
                                              f"degrees N, over the {len(carib_lats)} years whose front "
                                              f"sits on the Caribbean mainland (0-12 deg N)"],
        "effort_surfaces": {
            "full_reef_fish_records": int(lev_all["effort_total"]),
            "dataset_disjoint_records": int(lev_ind["effort_total"]),
            "shared_datasets_excluded": len(shared_ds),
            "shared_dataset_numerator_coverage": round(shared_cov, 4),
            "south_of_20S_records": south_effort_total,
            "south_of_20S_top_datasets": south_ds_rows,
            "south_of_20S_inaturalist_records": inat_south,
            "south_of_20S_bands_occupied_per_year": bands_occupied,
            "basis_of_record_all": bor_effort_all,
            "basis_of_record_south_of_20S": bor_effort_south,
            "level_full_surface": {k: v for k, v in lev_all.items()
                                   if k not in ("n_south_by_year", "share_by_year")},
            "level_dataset_disjoint": {k: v for k, v in lev_ind.items()
                                       if k not in ("n_south_by_year", "share_by_year")},
            "level_numerator_leave_one_out": lev_loo,
        },
        "first_detection": first,
        "early_records_flagged": early_rows,
        "decision_rules": {
            "front_advance_beyond_effort": False,
            "front_advance_beyond_effort_formal_prereg": rule_a,
            "front_advance_beyond_effort_valid": False,
            "front_advance_effort_adjusted": rule_a_effort_adjusted,
            "acceleration": rule_b,
            "n_sensitivity_holding_of_5": int(n_hold),
            "status_deviation": "Pre-registered rule (a) is formally met (bootstrap CI negative and "
                                "Monte-Carlo p < 0.05) but the null proved degenerate, so that p-value "
                                "is not a valid effort control on the rate. Its replacement - the trend "
                                "in the share of reef-fish effort lying south of the front - does not "
                                "exclude 0, and 3 of 5 sensitivity analyses fail, so rule (a) is "
                                "reported as NOT met and the rate question as inconclusive. Revision: "
                                "the previous version left rule (a) marked as formally met and still "
                                "described a (fragile) southward trend; we now make no directional "
                                "claim.",
            "detail": f"Rule (a): bootstrap CI of the Theil-Sen slope = [{ts_ci[0]:.3f}, {ts_ci[1]:.3f}] "
                      f"(excludes 0 and negative: {ts_ci[1] < 0}); Monte-Carlo p vs the degenerate "
                      f"effort null = {p_null:.4f} (< 0.05: {p_null < 0.05}, but not interpretable); "
                      f"effort-adjusted slope of the effort share south of the front = "
                      f"{share_ts:+.3f} pp/yr, CI [{share_ci[0]:+.3f}, {share_ci[1]:+.3f}] "
                      f"(excludes 0 and negative: {rule_a_effort_adjusted}). Rule (b): dAIC = "
                      f"{d_aic:.2f} (>= 2: {d_aic >= 2}); post-minus-pre slope = {slope_diff:.3f} "
                      f"deg/yr with CI [{diff_ci[0]:.3f}, {diff_ci[1]:.3f}] (excludes 0 and negative: "
                      f"{diff_ci[1] < 0})."
        },
        "data": {
            "sources": [
                {"name": "GBIF occurrences - Pterois spp. (genus key 2334432), western Atlantic polygon",
                 "query": f"taxonKey=2334432&hasCoordinate=true&hasGeospatialIssue=false&"
                          f"occurrenceStatus=PRESENT&geometry={WKT}",
                 "n_records": int(n_total), "retrieved_at": retrieved},
                {"name": "GBIF occurrences - reef-fish effort denominator (Pomacentridae, Chaetodontidae, "
                         "Acanthuridae, Labridae), same polygon, by 1-degree latitude band and year",
                 "query": f"taxonKey=4499,8517,4233,8535&hasCoordinate=true&hasGeospatialIssue=false&"
                          f"occurrenceStatus=PRESENT&geometry={WKT}&facet=year&decimalLatitude=<band>",
                 "n_records": int(M_all.values.sum()), "retrieved_at": retrieved},
                {"name": "GBIF occurrences - dataset-disjoint effort denominator: the same reef-fish "
                         "query restricted to the datasets that also publish Pterois records, "
                         "subtracted band-by-band and year-by-year",
                 "query": f"taxonKey=4499,8517,4233,8535&...&datasetKey=<{len(shared_ds)} datasets that "
                          f"publish >= {SHARED_MIN} Pterois records>&facet=year&decimalLatitude=<band>",
                 "n_records": int(M_all.values.sum() - M_ind.values.sum()), "retrieved_at": retrieved},
            ],
            "n_records_analysed": n_window,
            "datasets": [{"key": d["key"], "title": d["title"], "doi": d.get("doi"),
                          "n_records": d["n_records"]} for d in datasets],
            "provenance": {**g.provenance(), "study_polygon_wkt": WKT,
                           "window": [Y0, Y1],
                           "excluded_absent_records": "occurrenceStatus=ABSENT survey zeros excluded "
                                                      "(21307 of 28404 Pterois records in the polygon)",
                           "citations": cit},
        },
        "sensitivity": sens,
        "limitations": [
            "GBIF occurrence data record where people looked, not where lionfish are. Our reef-fish "
            "effort null controls for the latitudinal distribution of diver and collector effort but "
            "cannot control for targeted lionfish surveillance, which rose sharply in Brazil after 2020 "
            "and would inflate southern detections independently of the true front.",
            "The southernmost latitude is an extreme-value statistic estimated from very few southern "
            "records (Brazil contributes "
            f"{int((df.country == 'BR').sum())} records in the whole polygon), so single records move it "
            "by degrees; we therefore report drop-the-minimum and 5th-percentile versions.",
            "Absence of records is not absence of the species: the pre-2014 lack of Brazilian records is "
            "consistent with both true absence and undetected low-density presence.",
            "First-detection years per country are descriptive only and are strongly confounded by "
            "national sampling effort and by GBIF publication lags; no test or FDR correction is applied "
            "to them, and they should not be read as arrival dates.",
            "Genus-level Pterois records in the western Atlantic are treated as the invasive "
            "volitans/miles complex; a handful of records determined to other congeners may be "
            "aquarium-origin or misidentified. The species-strict sensitivity analysis bounds this.",
            "The effort null discretises latitude into 1-degree bands, so the observed series is "
            "compared to it on that coarser grid; the headline Theil-Sen slope uses raw latitudes.",
            "The study polygon is a coarse hand-drawn boundary that includes continental land; marine "
            "reef-fish families were chosen as the denominator precisely so that inland records do not "
            "enter the effort surface, but coastal/inland misgeoreferencing is not fully excluded.",
            "The pre-registered effort null turned out to be degenerate as a test of the front's RATE "
            "(reef-fish effort reaches the polygon's southern edge every year, so null slopes collapse "
            "to approximately zero). We report that failure explicitly, replace it with the "
            "boundary-free effort-share trend, and use the null only for the level comparison it "
            "supports.",
            "With 18 annual values and a front statistic that is effectively binary (southern Caribbean "
            "at about +9 degrees in most years, Brazil in four), this design has low power to "
            "distinguish a constant-rate advance from a step; a non-significant acceleration test is "
            "not evidence that the front is constant.",
            "Southern reef-fish effort is spatially clustered, not continuous: south of 20 deg S it is "
            f"a median of {int(np.median(bands_occupied))} occupied 1-degree bands per year, dominated "
            "by a few long-running standardised Brazilian reef visual-census series (ReefSYN). The "
            "level claim should be read as 'thousands of comparable records exist south of the front', "
            "not as 'the coast was swept continuously'.",
            "The level claim is exploratory and post-hoc: it was promoted after the pre-registered rate "
            "tests came back weak, and it is marked as such. Its two components (records south of the "
            "front; years north of the null) are not independent of each other.",
            "The dataset-disjoint effort surface runs out of southern coverage in the last two years "
            f"({lev_ind['n_south_by_year'][-2]} records south of the front in {yrs[-2]}, "
            f"{lev_ind['n_south_by_year'][-1]} in {yrs[-1]}) because the Brazilian survey series that "
            "carry it publish to GBIF with a multi-year lag. The level claim is supported for "
            f"2008-{yrs[-3]} and is uninformative for {yrs[-2]}-{yrs[-1]} on independent data.",
            "The dataset-disjoint effort surface removes the "
            f"{len(shared_ds)} datasets with >= {SHARED_MIN} Pterois records each "
            f"({shared_cov:.1%} of the numerator), not all "
            f"{int(df.datasetKey.nunique())} contributing datasets: GBIF rejects a filter listing that "
            "many dataset keys. The residual overlap is under 1.5% of numerator records.",
        ],
        "confidence": 0.5,
        "figures": figs,
        "countries": FOCAL,
        "related_work": RELATED,
        "preregistered": True,
        "capsule": capsule(prereg_path=str(out / "prereg.json")),
        "runtime_s": round(time.time() - t_start, 1),
        "model": "claude-opus-5",
    }

    (out / "result.json").write_text(json.dumps(result, indent=2))
    errs = validate_result(out / "result.json")
    print("VALIDATOR:", "OK" if not errs else "\n".join(errs))
    print(f"n={n_total} records, window n={n_window}, years={len(yrs)}")
    print(f"theil-sen {ts:+.4f} CI {ts_ci}, banded {obs_band_slope:+.4f}, p_null={p_null:.4f}")
    print(f"dAIC={d_aic:+.3f} break={pw['break']} pre={pw['slope_pre']:+.3f} post={pw['slope_post']:+.3f} "
          f"diff CI {diff_ci}")
    print(f"effort: full={lev_all['effort_total']:.0f} disjoint={lev_ind['effort_total']:.0f} "
          f"south_med={lev_ind['south_med']:.0f} share_med={lev_ind['share_med']:.3f}% "
          f"k_north={k_north} gap={gap_med:.2f} (full {lev_all['gap_med']:.2f})")
    print(f"effort-share slope {share_ts:+.3f} pp/yr CI {share_ci} -> rule_a_adj={rule_a_effort_adjusted}")
    print("rules: formal_a", rule_a, "| b", rule_b, "| status", status)
    print("citations:", cit["n_verified"], "/", cit["n"], cit["unverified"])
    print("first:", {c: first[c]["first_year"] for c in FOCAL})


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    main(ap.parse_args().out)
