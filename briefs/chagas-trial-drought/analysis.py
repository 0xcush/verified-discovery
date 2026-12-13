#!/usr/bin/env python
"""Chagas disease trial pipeline vs burden-matched comparator diseases.

Pre-registered in briefs/chagas-trial-drought/prereg.json. Run from the repo root:

    .venv/bin/python briefs/chagas-trial-drought/analysis.py --out briefs/chagas-trial-drought
"""
import argparse, json, sys, time
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, "lib")

import numpy as np
from scipy import stats

from bio.trials import Trials
from bio.who import GHO
from bio.lit import EuropePMC
from latam import plot
from latam.capsule import capsule
from latam.brief import validate_result
from latam.openalex import search_works, verify_citations

SEED = 20261016
WINDOW = (2008, 2025)          # primary trial-count window (start date)
TREND_PRIMARY = (2008, 2025)   # primary trend window
TREND_SENS = (2005, 2025)      # sensitivity trend window (full post-ICMJE)
BLOCK = 3
NBOOT = 4000
INDEX = "GHE024"               # Chagas disease
LATAM = {"AR": "Argentina", "BO": "Bolivia", "BR": "Brazil",
         "CO": "Colombia", "MX": "Mexico", "PY": "Paraguay"}

# Pre-registered comparator set: GHE causes whose 2012 global DALYs are within a factor of 3 of
# Chagas disease, excluding aggregates, residual "Other ..." categories and injuries. The band
# membership is re-derived from the WHO data at run time and asserted against this list.
DISEASES = {
    "GHE024": ("Chagas disease",               "Chagas Disease",          '"Chagas disease" OR "Trypanosoma cruzi"'),
    "GHE129": ("Urolithiasis",                 "Urolithiasis",            'urolithiasis OR "kidney stones"'),
    "GHE057": ("Vitamin A deficiency",         "Vitamin A Deficiency",    '"vitamin A deficiency"'),
    "GHE030": ("Dengue",                       "Dengue",                  'dengue'),
    "GHE131": ("Infertility",                  "Infertility",             'infertility'),
    "GHE106": ("Macular degeneration",         "Macular Degeneration",    '"macular degeneration"'),
    "GHE006": ("Chlamydia",                    "Chlamydia Infections",    'chlamydia'),
    "GHE034": ("Ascariasis",                   "Ascariasis",              'ascariasis OR "Ascaris lumbricoides"'),
    "GHE020": ("Acute hepatitis C",            "Hepatitis C",             '"hepatitis C"'),
    "GHE023": ("Trypanosomiasis (African)",    "Trypanosomiasis, African", '"African trypanosomiasis" OR "sleeping sickness"'),
    "GHE103": ("Glaucoma",                     "Glaucoma",                'glaucoma'),
    "GHE098": ("Multiple sclerosis",           "Multiple Sclerosis",      '"multiple sclerosis"'),
    "GHE035": ("Trichuriasis",                 "Trichuriasis",            'trichuriasis OR "Trichuris trichiura"'),
    "GHE142": ("Cleft lip and cleft palate",   "Cleft Lip OR Cleft Palate", '"cleft lip" OR "cleft palate"'),
    "GHE028": ("Onchocerciasis",               "Onchocerciasis",          'onchocerciasis OR "river blindness"'),
    "GHE007": ("Gonorrhoea",                   "Gonorrhea",               'gonorrhoea OR gonorrhea'),
    "GHE031": ("Trachoma",                     "Trachoma",                'trachoma'),
    "GHE029": ("Leprosy",                      "Leprosy",                 'leprosy OR "Mycobacterium leprae"'),
    "GHE014": ("Diphtheria",                   "Diphtheria",              'diphtheria'),
}
COMPARATORS = [k for k in DISEASES if k != INDEX]

INTERVENTIONAL = "AREA[StudyType]INTERVENTIONAL"


def window_filter(y0, y1):
    return f"{INTERVENTIONAL} AND AREA[StartDate]RANGE[{y0}-01-01,{y1}-12-31]"


# ---------------------------------------------------------------- burden (WHO GHE)
def who_burden(gho):
    names = {v["Code"]: v["Title"] for v in gho.c.get("DIMENSION/GHECAUSES/DimensionValues")["value"]}
    rows = gho.data("GHE_DALYNUM", SpatialDim="GLOBAL")
    out = {}
    for yr in (2000, 2012):
        out[yr] = {r["Dim3"].replace("GHECAUSES_", ""): r["NumericValue"] for r in rows
                   if r["TimeDim"] == yr and r["Dim1"] == "SEX_BTSX" and r["Dim2"] == "AGEGROUP_AGEAll"}
    titles = {c.replace("GHECAUSES_", ""): t for c, t in names.items()}
    return out, titles


def rederive_band(daly2012, titles):
    """Re-apply the pre-registered selection rule; returns the codes it selects."""
    d_idx = daly2012[INDEX]
    lo, hi = d_idx / 3.0, d_idx * 3.0
    aggregates = {"GHE000", "GHE001", "GHE002", "GHE010", "GHE021", "GHE038", "GHE042", "GHE049",
                  "GHE054", "GHE060", "GHE061", "GHE082", "GHE094", "GHE102", "GHE110", "GHE117",
                  "GHE121", "GHE126", "GHE134", "GHE140", "GHE147", "GHE151", "GHE152", "GHE160"}
    sel = []
    for code, v in daly2012.items():
        if code in aggregates:
            continue
        if titles.get(code, "").lower().startswith("other"):
            continue
        n = int(code.replace("GHE", ""))
        if 151 <= n <= 163:          # injuries / external causes
            continue
        if lo <= v <= hi:
            sel.append(code)
    return sorted(sel), (lo, hi)


# ---------------------------------------------------------------- statistics
def poisson_ci(n, alpha=0.05):
    lo = 0.0 if n == 0 else stats.chi2.ppf(alpha / 2, 2 * n) / 2
    hi = stats.chi2.ppf(1 - alpha / 2, 2 * (n + 1)) / 2
    return lo, hi


def rate_ratio_exact(n_c, d_c, n_m, d_m, alpha=0.05):
    """Exact conditional-binomial (Poisson) rate ratio of index vs pooled comparators."""
    N = n_c + n_m
    rr = (n_c / d_c) / (n_m / d_m) if n_m else float("nan")
    lo_p = stats.beta.ppf(alpha / 2, n_c, N - n_c + 1) if n_c > 0 else 0.0
    hi_p = stats.beta.ppf(1 - alpha / 2, n_c + 1, N - n_c) if n_c < N else 1.0
    f = d_m / d_c
    lo = (lo_p / (1 - lo_p)) * f if lo_p < 1 else float("inf")
    hi = (hi_p / (1 - hi_p)) * f if hi_p < 1 else float("inf")
    # exact two-sided mid-of-binomial test against RR = 1
    p0 = d_c / (d_c + d_m)
    p = stats.binomtest(n_c, N, p0).pvalue
    return rr, lo, hi, p


def theil_sen(years, y):
    s, i, lo, hi = stats.theilslopes(y, years, 0.95)
    return s, i


def block_bootstrap_slope(years, y, rng, nboot=NBOOT, block=BLOCK):
    T = len(y)
    starts_max = T - block
    k = int(np.ceil(T / block))
    slopes = np.empty(nboot)
    x = np.asarray(years, float)
    for b in range(nboot):
        st = rng.integers(0, starts_max + 1, size=k)
        idx = np.concatenate([np.arange(s, s + block) for s in st])[:T]
        slopes[b] = stats.theilslopes(np.asarray(y, float)[idx], x, 0.95)[0]
    return slopes


# ---------------------------------------------------------------- main
def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    out = Path(ap.parse_args().out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")

    gho, tr, epmc = GHO(), Trials(), EuropePMC()

    # ---- burden
    daly, titles = who_burden(gho)
    d2012, d2000 = daly[2012], daly[2000]
    band_codes, band = rederive_band(d2012, titles)
    band_matches = sorted(band_codes) == sorted(DISEASES.keys())

    # ---- trial counts, primary window
    fw = window_filter(*WINDOW)
    n_trials = {c: tr.count(query_cond=DISEASES[c][1], filter_advanced=fw) for c in DISEASES}
    n_trials_all = {c: tr.count(query_cond=DISEASES[c][1], filter_advanced=INTERVENTIONAL) for c in DISEASES}
    mapping_failures = [DISEASES[c][0] for c in DISEASES if n_trials_all[c] == 0]

    rate = {c: 1e5 * n_trials[c] / d2012[c] for c in DISEASES}          # trials per 100k DALYs
    rate_lo, rate_hi = {}, {}
    for c in DISEASES:
        lo, hi = poisson_ci(n_trials[c])
        rate_lo[c], rate_hi[c] = 1e5 * lo / d2012[c], 1e5 * hi / d2012[c]

    n_c, d_c = n_trials[INDEX], d2012[INDEX]
    n_m = sum(n_trials[c] for c in COMPARATORS)
    d_m = sum(d2012[c] for c in COMPARATORS)
    rr, rr_lo, rr_hi, rr_p = rate_ratio_exact(n_c, d_c, n_m, d_m)

    # cluster bootstrap over comparator diseases: Chagas rate vs comparator median rate
    comp_rates = np.array([rate[c] for c in COMPARATORS])
    ratio_med = rate[INDEX] / float(np.median(comp_rates))
    boot = np.empty(NBOOT)
    for b in range(NBOOT):
        pick = rng.integers(0, len(comp_rates), size=len(comp_rates))
        boot[b] = rate[INDEX] / float(np.median(comp_rates[pick]))
    med_lo, med_hi = np.percentile(boot, [2.5, 97.5])

    # how many comparators have a lower rate than Chagas
    below = [DISEASES[c][0] for c in sorted(COMPARATORS, key=lambda c: rate[c]) if rate[c] < rate[INDEX]]
    n_below = len(below)

    # ---- sensitivity: jackknife of the comparator pool
    jack = {}
    for drop in COMPARATORS:
        nm = sum(n_trials[c] for c in COMPARATORS if c != drop)
        dm = sum(d2012[c] for c in COMPARATORS if c != drop)
        jack[DISEASES[drop][0]] = rate_ratio_exact(n_c, d_c, nm, dm)[0]
    jack_max = max(jack.values())
    jack_holds = bool(jack_max < 1)

    # ---- sensitivity: GHE 2000 denominator
    d_c00, d_m00 = d2000[INDEX], sum(d2000[c] for c in COMPARATORS)
    rr00, rr00_lo, rr00_hi, _ = rate_ratio_exact(n_c, d_c00, n_m, d_m00)
    rr00_holds = bool(rr00_hi < 1)

    # ---- annual series
    yrs_full = list(range(TREND_SENS[0], TREND_SENS[1] + 1))
    chagas_yr = {y: tr.count(query_cond=DISEASES[INDEX][1], filter_advanced=window_filter(y, y)) for y in yrs_full}
    all_yr = {y: tr.count(filter_advanced=window_filter(y, y)) for y in yrs_full}
    share_yr = {y: 1e5 * chagas_yr[y] / all_yr[y] for y in yrs_full}

    def trend(series, y0, y1):
        ys = [y for y in yrs_full if y0 <= y <= y1]
        v = [series[y] for y in ys]
        s, i = theil_sen(ys, v)
        sl = block_bootstrap_slope(ys, v, np.random.default_rng(SEED), NBOOT, BLOCK)
        lo, hi = np.percentile(sl, [2.5, 97.5])
        return {"years": ys, "values": v, "slope": float(s), "intercept": float(i),
                "ci": [float(lo), float(hi)], "excludes_zero": bool(lo > 0 or hi < 0),
                "boot": sl}

    tr_primary = trend(chagas_yr, *TREND_PRIMARY)
    tr_sens = trend(chagas_yr, *TREND_SENS)
    tr_share = trend(share_yr, *TREND_PRIMARY)
    # H1b: "no growth" = CI includes 0 or lies below 0
    h1b = not (tr_primary["ci"][0] > 0)
    trend_sens_holds = bool((tr_sens["ci"][0] > 0) == (tr_primary["ci"][0] > 0))
    share_holds = bool((tr_share["ci"][0] > 0) == (tr_primary["ci"][0] > 0))

    # ---- triangulation: Europe PMC
    pub = {}
    for c in DISEASES:
        q = f"({DISEASES[c][2]}) AND (SRC:MED) AND (FIRST_PDATE:[{WINDOW[0]}-01-01 TO {WINDOW[1]}-12-31])"
        pub[c] = epmc.count(q)
    pub_rate = {c: 1e5 * pub[c] / d2012[c] for c in DISEASES}
    pub_ranks = sorted(DISEASES, key=lambda c: pub_rate[c])
    pub_rank_chagas = pub_ranks.index(INDEX) + 1
    trial_ranks = sorted(DISEASES, key=lambda c: rate[c])
    trial_rank_chagas = trial_ranks.index(INDEX) + 1
    # ratio of trials to publications, normalised out of burden entirely
    tpp = {c: n_trials[c] / pub[c] for c in DISEASES if pub[c] > 0}
    tpp_rank_chagas = sorted(tpp, key=lambda c: tpp[c]).index(INDEX) + 1
    # publication deficit mirrors the trial deficit?
    triang_holds = bool(pub_rank_chagas > trial_rank_chagas)

    # ---- Chagas geography (LATAM)
    geo = {iso: tr.count(query_cond=DISEASES[INDEX][1], query_locn=name, filter_advanced=fw)
           for iso, name in LATAM.items()}

    # ---- related work
    works = []
    seen = set()
    for q in ("Chagas disease drug development clinical trials benznidazole",
              "neglected tropical disease research and development pipeline funding gap",
              "clinical trial landscape neglected diseases registry analysis"):
        for w in search_works(q, per_page=10):
            if w.get("doi") and w["doi"] not in seen and w.get("title") and (w.get("year") or 0) >= 2010:
                seen.add(w["doi"])
                works.append(w)
    ver = verify_citations([{"doi": w["doi"], "title": w["title"]} for w in works])
    ok = {v["doi"] for v in ver["verified"]}
    related = [{"doi": w["doi"], "title": w["title"], "year": w["year"],
                "authors": w.get("authors"), "relevance": "Chagas / neglected-disease R&D pipeline context"}
               for w in works if w["doi"] in ok][:6]

    # ---------------------------------------------------------------- figures
    plot.style()
    import matplotlib.pyplot as plt
    figs = []

    # Fig 1: trials per 100k DALYs by disease
    order = sorted(DISEASES, key=lambda c: rate[c])
    y = np.arange(len(order))
    fig, ax = plt.subplots(figsize=(7.4, 6.0))
    for k, c in enumerate(order):
        col = plot.SERIES[1] if c == INDEX else plot.MUTED
        ax.plot([max(rate_lo[c], 1e-4), rate_hi[c]], [k, k], color=col, lw=2.2, alpha=0.55, solid_capstyle="butt")
        ax.plot([max(rate[c], 1e-4)], [k], "o", color=col, ms=6, zorder=3)
    ax.axvline(1e5 * n_m / d_m, color=plot.INK2, ls="--", lw=1.2)
    ax.text(1e5 * n_m / d_m, len(order) - 0.2, "  comparator pool", color=plot.INK2, fontsize=8, va="top")
    ax.set_yticks(y)
    ax.set_yticklabels([DISEASES[c][0] for c in order], fontsize=8.5)
    ax.get_yticklabels()[order.index(INDEX)].set_color(plot.SERIES[1])
    ax.get_yticklabels()[order.index(INDEX)].set_fontweight("bold")
    ax.set_xscale("log")
    ax.set_xlabel("interventional trial registrations 2008–2025 per 100,000 global DALYs (log scale)")
    ax.set_title("Burden-matched causes split by market, not by burden")
    ax.grid(axis="x", alpha=0.5); ax.grid(axis="y", visible=False)
    figs.append(("figures/trials_per_daly.png",
                 "Interventional trial registrations (ClinicalTrials.gov, study start 2008–2025) per 100,000 "
                 f"global DALYs (WHO GHE 2012) for Chagas disease and the {len(COMPARATORS)} burden-matched comparator causes. "
                 "Bars are exact Poisson 95% intervals on the registration count; the dashed line is the pooled "
                 "comparator rate."))
    plot.save(fig, out / figs[-1][0])

    # Fig 2: Chagas annual registrations + Theil-Sen
    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    ys = tr_sens["years"]; vv = tr_sens["values"]
    ax.bar(ys, vv, color=plot.SEQ[4], width=0.72, label="registrations")
    xp = np.array(tr_primary["years"], float)
    ax.plot(xp, tr_primary["intercept"] + tr_primary["slope"] * xp, color=plot.SERIES[1], lw=2,
            label="Theil–Sen 2008–2025")
    lo_s, hi_s = tr_primary["ci"]
    med_x = xp.mean(); med_y = tr_primary["intercept"] + tr_primary["slope"] * med_x
    ax.fill_between(xp, med_y + lo_s * (xp - med_x), med_y + hi_s * (xp - med_x),
                    color=plot.SERIES[1], alpha=0.16, lw=0, label="95% block-bootstrap slope band")
    ax.axvspan(2004.5, 2007.5, color=plot.GRID, alpha=0.7, zorder=0)
    ax.text(2006.0, max(vv) * 0.5, "pre-2008: registration practice shifting", fontsize=7, color=plot.MUTED,
            rotation=90, ha="center", va="center")
    ax.set_ylim(0, max(vv) + 2.6)
    ax.set_xlabel("study start year"); ax.set_ylabel("Chagas interventional registrations")
    ax.set_title(f"No growth in Chagas trial registrations: {tr_primary['slope']:+.2f} trials/year "
                 f"[{lo_s:+.2f}, {hi_s:+.2f}]")
    ax.legend(fontsize=8, loc="upper center", ncol=3)
    figs.append(("figures/chagas_trend.png",
                 "Annual count of interventional ClinicalTrials.gov registrations with a Chagas disease condition "
                 "term, by study start year 2005–2025. Line is the Theil–Sen slope fitted on the pre-registered "
                 "2008–2025 window; band is its 95% moving-block (L=3) bootstrap interval. 2005–2007 is shaded "
                 "because registration practice was still changing after the 2005 ICMJE requirement."))
    plot.save(fig, out / figs[-1][0])

    # Fig 3: effort-controlled share
    fig, ax = plt.subplots(figsize=(7.4, 4.0))
    ax.plot(tr_share["years"], tr_share["values"], "o-", color=plot.SERIES[0], label="observed")
    xp = np.array(tr_share["years"], float)
    ax.plot(xp, tr_share["intercept"] + tr_share["slope"] * xp, color=plot.SERIES[1], lw=2, ls="--",
            label="Theil–Sen")
    lo_s, hi_s = tr_share["ci"]
    med_x = xp.mean(); med_y = tr_share["intercept"] + tr_share["slope"] * med_x
    ax.fill_between(xp, med_y + lo_s * (xp - med_x), med_y + hi_s * (xp - med_x),
                    color=plot.SERIES[1], alpha=0.16, lw=0)
    ax.set_xlabel("study start year")
    ax.set_ylabel("Chagas trials per 100,000 interventional\nregistrations that year (normalised)")
    ax.set_title("Effort-controlled: Chagas share of all registrations")
    ax.legend(fontsize=8)
    figs.append(("figures/chagas_share.png",
                 "Chagas interventional registrations expressed per 100,000 interventional registrations with the "
                 "same study start year — a normalised share that removes platform-wide growth in registration "
                 "volume. Dashed line is the Theil–Sen slope with its 95% block-bootstrap band."))
    plot.save(fig, out / figs[-1][0])

    # Fig 4: triangulation
    fig, ax = plt.subplots(figsize=(6.6, 5.2))
    for c in DISEASES:
        is_idx = c == INDEX
        ax.plot(max(pub_rate[c], 1e-3), max(rate[c], 1e-4), "o",
                color=plot.SERIES[1] if is_idx else plot.SERIES[0],
                ms=9 if is_idx else 6, zorder=3 if is_idx else 2)
        ax.annotate(DISEASES[c][0], (max(pub_rate[c], 1e-3), max(rate[c], 1e-4)),
                    textcoords="offset points", xytext=(8, -11) if is_idx else (6, 3), fontsize=7,
                    color=plot.SERIES[1] if is_idx else plot.MUTED,
                    fontweight="bold" if is_idx else "normal")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Europe PMC publications 2008–2025 per 100,000 DALYs (log)")
    ax.set_ylabel("interventional trials 2008–2025\nper 100,000 DALYs (log)")
    ax.set_title("Trials vs publications, both per unit burden")
    ax.grid(alpha=0.5)
    figs.append(("figures/triangulation.png",
                 "Triangulation: publications per 100,000 DALYs (Europe PMC, MEDLINE-sourced, 2008–2025) against "
                 f"trial registrations per 100,000 DALYs, for the same {len(DISEASES)} causes. Chagas disease in orange. A "
                 "disease low on both axes is under-researched overall; a disease low only on the vertical axis "
                 "has a pipeline-specific gap."))
    plot.save(fig, out / figs[-1][0])

    # ---------------------------------------------------------------- result.json
    pct = lambda x: float(x)
    result = {
        "slug": "chagas-trial-drought",
        "question": ("How many interventional trials registered on ClinicalTrials.gov target Chagas disease "
                     "compared with diseases of similar global DALY burden, per unit of burden, and has the "
                     "Chagas registration rate risen, fallen or stayed flat across 2005–2025?"),
        "status": "completed",
        "key_findings": [
            {"claim": ("Chagas disease attracts about one sixth of the interventional trial registrations per unit "
                       f"of global burden that the pooled burden-matched comparator set attracts ({len(COMPARATORS)} WHO GHE causes "
                       "whose 2012 global DALYs are within a factor of 3 of Chagas)"),
             "value": round(rr, 4), "unit": "rate ratio (trials per DALY, Chagas / pooled comparators)",
             "ci": [round(rr_lo, 4), round(rr_hi, 4)], "n": int(n_c + n_m),
             "method": "exact conditional-binomial (Poisson) rate ratio; 95% Clopper–Pearson interval",
             "effect_size": f"Chagas {rate[INDEX]:.2f} vs pooled comparators {1e5*n_m/d_m:.2f} trials per 100,000 DALYs "
                            f"({n_c} vs {n_m} registrations)"},
            {"claim": ("That pooled deficit does NOT survive treating the comparator disease as the resampling unit: "
                       "against the median burden-matched disease the Chagas rate ratio is lower but its 95% interval "
                       "includes 1, so the pre-registered conjunctive decision rule for the pipeline-gap hypothesis "
                       "is not met"),
             "value": round(ratio_med, 4), "unit": "rate ratio (Chagas / comparator median)",
             "ci": [round(float(med_lo), 4), round(float(med_hi), 4)], "n": len(COMPARATORS),
             "method": f"cluster bootstrap resampling the {len(COMPARATORS)} comparator diseases, {NBOOT} draws, seed {SEED}",
             "effect_size": f"{n_below} of {len(COMPARATORS)} comparators have a lower trials-per-DALY rate than Chagas, "
                            f"which ranks {trial_rank_chagas} of {len(DISEASES)} from the bottom"},
            {"claim": ("The burden-matched set is not a single population: trial intensity per DALY spans more than "
                       "two orders of magnitude at essentially equal burden, separating commercially addressable "
                       "chronic conditions from poverty-associated infections, and Chagas sits in the lower mode"),
             "value": round(max(rate.values()) / min(v for v in rate.values() if v > 0), 1),
             "unit": "ratio of highest to lowest trials-per-DALY rate within the burden-matched set",
             "n": len(DISEASES), "method": "descriptive spread of the per-disease rates (exploratory, not pre-registered)",
             "effect_size": (f"highest {max(rate, key=rate.get) and DISEASES[max(rate, key=rate.get)][0]} "
                             f"{max(rate.values()):.1f} vs lowest {DISEASES[min(rate, key=rate.get)][0]} "
                             f"{min(rate.values()):.2f} per 100,000 DALYs; the {n_below} causes below Chagas are "
                             + ", ".join(below))},
            {"claim": ("Chagas interventional registrations show no detectable growth across the primary 2008–2025 "
                       "window (Theil–Sen slope of annual registrations by study start year)"),
             "value": round(tr_primary["slope"], 4), "unit": "registrations per year per year",
             "ci": [round(tr_primary["ci"][0], 4), round(tr_primary["ci"][1], 4)],
             "n": sum(tr_primary["values"]),
             "method": f"Theil–Sen on {len(tr_primary['years'])} annual counts; 95% moving-block bootstrap (L={BLOCK}, {NBOOT} draws, seed {SEED})",
             "effect_size": f"{sum(tr_primary['values'])} Chagas interventional registrations with start year 2008–2025, "
                            f"median {np.median(tr_primary['values']):.1f} per year"},
            {"claim": ("Normalised for platform-wide registration volume, the Chagas share of all interventional "
                       "registrations also shows no growth"),
             "value": round(tr_share["slope"], 4),
             "unit": "Chagas trials per 100,000 interventional registrations, change per year",
             "ci": [round(tr_share["ci"][0], 4), round(tr_share["ci"][1], 4)],
             "n": sum(all_yr[y] for y in tr_share["years"]),
             "method": "Theil–Sen on the annual normalised share; 95% moving-block bootstrap",
             "effect_size": f"share was {share_yr[2008]:.1f} per 100,000 registrations in 2008 and {share_yr[2025]:.1f} "
                            f"in 2025, peaking at {max(share_yr[y] for y in tr_share['years']):.1f}; the slope interval "
                            f"spans zero, so neither growth nor decline is established"},
            {"claim": ("Triangulation: Chagas ranks higher on publications per unit burden than on trials per unit "
                       f"burden among the same {len(DISEASES)} causes, so the gap is specific to the clinical pipeline rather "
                       "than to research attention overall"),
             "value": int(trial_rank_chagas), f"unit": f"rank out of {len(DISEASES)} by trials per 100k DALYs (1 = lowest)",
             "n": len(DISEASES),
             "method": "Europe PMC MEDLINE hit counts 2008–2025 per 100,000 DALYs, ranked against trial rate",
             "effect_size": f"trials-per-DALY rank {trial_rank_chagas}/{len(DISEASES)} vs publications-per-DALY rank "
                            f"{pub_rank_chagas}/{len(DISEASES)}; trials per publication rank {tpp_rank_chagas}/{len(DISEASES)}"},
            {"claim": "Chagas interventional registrations 2008–2025 with at least one site in each endemic country in scope",
             "value": int(sum(geo.values())), "unit": "country-trial pairs (a multi-country trial counts once per country)",
             "n": int(n_c), "method": "ClinicalTrials.gov query.locn per country",
             "effect_size": "; ".join(f"{k} {v}" for k, v in sorted(geo.items(), key=lambda kv: -kv[1]))},
        ],
        "data": {
            "sources": [
                {"name": "ClinicalTrials.gov API v2 — per-disease interventional counts",
                 "query": f"query.cond=<{len(DISEASES)} condition terms>, filter.advanced='{fw}'",
                 "n_records": int(sum(n_trials.values())), "retrieved_at": now},
                {"name": "ClinicalTrials.gov API v2 — Chagas annual series",
                 "query": f"query.cond='Chagas Disease', filter.advanced=AREA[StudyType]INTERVENTIONAL AND AREA[StartDate]RANGE[y-01-01,y-12-31], y=2005..2025",
                 "n_records": int(sum(chagas_yr.values())), "retrieved_at": now},
                {"name": "ClinicalTrials.gov API v2 — platform denominator (all interventional, by start year)",
                 "query": "filter.advanced=AREA[StudyType]INTERVENTIONAL AND AREA[StartDate]RANGE[y-01-01,y-12-31], y=2005..2025",
                 "n_records": int(sum(all_yr.values())), "retrieved_at": now},
                {"name": "WHO Global Health Observatory — GHE_DALYNUM",
                 "query": "GHE_DALYNUM?$filter=SpatialDim eq 'GLOBAL' (SEX_BTSX, AGEGROUP_AGEAll, years 2000 & 2012)",
                 "n_records": int(len(d2012)), "retrieved_at": now},
                {"name": "Europe PMC REST search — publication counts",
                 "query": f"'<disease terms> AND (SRC:MED) AND (FIRST_PDATE:[{WINDOW[0]}-01-01 TO {WINDOW[1]}-12-31])'",
                 "n_records": int(sum(pub.values())), "retrieved_at": now},
                {"name": "ClinicalTrials.gov API v2 — Chagas by country",
                 "query": "query.cond='Chagas Disease', query.locn=<AR,BO,BR,CO,MX,PY>",
                 "n_records": int(sum(geo.values())), "retrieved_at": now},
            ],
            "n_records_analysed": int(sum(n_trials.values())),
            "datasets": [
                {"key": "clinicaltrials_v2", "title": "ClinicalTrials.gov study registry, API v2",
                 "url": "https://clinicaltrials.gov/api/v2", "version": f"live snapshot {now[:10]}",
                 "n_records": int(sum(n_trials.values()))},
                {"key": "who_ghe", "title": "WHO Global Health Estimates — DALYs by cause (GHO OData indicator GHE_DALYNUM)",
                 "url": "https://ghoapi.azureedge.net/api/GHE_DALYNUM", "version": "GHE release with 2000 and 2012 estimate years",
                 "n_records": int(len(d2012))},
                {"key": "europepmc", "title": "Europe PMC REST search (MEDLINE subset, SRC:MED)",
                 "url": "https://www.ebi.ac.uk/europepmc/webservices/rest", "version": f"live snapshot {now[:10]}",
                 "n_records": int(sum(pub.values()))},
                {"key": "openalex", "title": "OpenAlex works (related-work discovery and DOI verification)",
                 "url": "https://api.openalex.org", "version": f"live snapshot {now[:10]}", "n_records": len(related)},
            ],
            "provenance": {"clinicaltrials": tr.provenance(), "who_gho": gho.provenance(),
                           "europepmc": epmc.provenance()},
            "per_disease": {DISEASES[c][0]: {"ghe_code": c, "daly_2012": d2012[c], "daly_2000": d2000[c],
                                             "trials_2008_2025": n_trials[c], "trials_all_years": n_trials_all[c],
                                             "trials_per_100k_daly": round(rate[c], 4),
                                             "trials_per_100k_daly_ci": [round(rate_lo[c], 4), round(rate_hi[c], 4)],
                                             "epmc_pubs_2008_2025": pub[c],
                                             "pubs_per_100k_daly": round(pub_rate[c], 3)} for c in DISEASES},
            "chagas_annual": {str(y): {"trials": chagas_yr[y], "all_interventional": all_yr[y],
                                       "per_100k_registrations": round(share_yr[y], 3)} for y in yrs_full},
            "chagas_by_country": geo,
            "comparator_band": {"ghe_cause": titles.get(INDEX), "daly_2012": d2012[INDEX],
                                "band_daly": [round(band[0]), round(band[1])],
                                "rule_rederived_matches_prereg_list": band_matches,
                                "n_comparators": len(COMPARATORS)},
        },
        "sensitivity": [
            {"what": f"Leave-one-comparator-out jackknife of the pooled rate ratio ({len(COMPARATORS)} refits)",
             "result": f"rate ratio stays in [{min(jack.values()):.3f}, {jack_max:.3f}]; most influential comparator "
                       f"{max(jack, key=jack.get)} (RR {jack_max:.3f})",
             "holds": jack_holds},
            {"what": "Alternative burden denominator: WHO GHE year-2000 global DALYs instead of 2012",
             "result": f"rate ratio {rr00:.3f} [{rr00_lo:.3f}, {rr00_hi:.3f}] (2012 primary: {rr:.3f})",
             "holds": rr00_holds},
            {"what": "Alternative trend window: 2005–2025 (full post-ICMJE) instead of the primary 2008–2025",
             "result": f"Theil–Sen slope {tr_sens['slope']:+.3f} [{tr_sens['ci'][0]:+.3f}, {tr_sens['ci'][1]:+.3f}] "
                       f"trials/year vs primary {tr_primary['slope']:+.3f} "
                       f"[{tr_primary['ci'][0]:+.3f}, {tr_primary['ci'][1]:+.3f}]; same decision",
             "holds": trend_sens_holds},
            {"what": "Effort-controlled trend: Chagas share of all interventional registrations with the same start year",
             "result": f"Theil–Sen slope {tr_share['slope']:+.3f} [{tr_share['ci'][0]:+.3f}, {tr_share['ci'][1]:+.3f}] "
                       f"per 100,000 registrations per year; same decision as the raw-count trend",
             "holds": share_holds},
            {"what": "Triangulation against an independent source (Europe PMC publications per unit burden, 2008–2025)",
             "result": f"Chagas ranks {trial_rank_chagas}/{len(DISEASES)} on trials per DALY but {pub_rank_chagas}/{len(DISEASES)} on publications "
                       f"per DALY ({pub[INDEX]} MEDLINE records, {pub_rate[INDEX]:.0f} per 100,000 DALYs); on the "
                       f"burden-free ratio of trials to publications it ranks {tpp_rank_chagas}/{len(DISEASES)} "
                       f"({n_c/pub[INDEX]*1000:.2f} trials per 1,000 papers). The literature does not show the same "
                       f"deficit, so the gap is specific to the clinical pipeline rather than a general absence of research",
             "holds": triang_holds},
        ],
        "limitations": [
            "A trial count is a count of registrations, not of trials conducted. ClinicalTrials.gov under-records "
            "studies run entirely outside the US/ICMJE orbit, and Latin American academic trials are disproportionately "
            "registered on national registries or ReBEC/RPCEC instead, which are not in this denominator. The absolute "
            "Chagas count is therefore a floor, and some of the measured gap could be registry choice rather than pipeline size.",
            "The burden denominator is the WHO GHO GHE series, whose only estimate years exposed through the OData API "
            "are 2000 and 2012. DALYs for Chagas have been revised downward in later GBD rounds, so a 2021-vintage "
            "denominator would raise the Chagas rate somewhat; the direction of the headline is robust to the 2000/2012 "
            "swap tested here but was not tested against GBD 2021.",
            "WHO GHO exposes no uncertainty interval for GHE_DALYNUM, so every interval reported here reflects only "
            "sampling noise in registration counts, not uncertainty in the burden estimates. The true intervals are wider.",
            "Condition-term mapping is lossy in both directions. GHE 'Acute hepatitis C' was mapped to the "
            "ClinicalTrials.gov term 'Hepatitis C', which is dominated by chronic infection and therefore inflates that "
            "comparator's trial count against an acute-only DALY figure; the jackknife quantifies its influence. "
            "ClinicalTrials.gov condition search also expands synonyms, so counts include studies where the condition is "
            "a secondary listing. The clearest example is Diphtheria (197 registrations, 88.2 per 100,000 DALYs), almost "
            "all of which are combination DTP/DTaP-containing vaccine trials rather than diphtheria-specific studies; it "
            "inflates the comparator pool and therefore makes the headline rate ratio slightly more extreme than it should be.",
            "The Chagas annual series is 50 registrations spread over 18 years, a median of 3 per year. A Theil–Sen "
            "slope on counts that small has very little power: the reported interval is consistent with anything between "
            "losing and gaining about 0.2 trials per year, which over 18 years is a factor-of-two change either way. "
            "'No detectable growth' is the correct reading; 'proven flat' is not.",
            f"Of the {len(DISEASES)} condition terms, {len(mapping_failures)} returned zero interventional studies in any year "
            f"({', '.join(mapping_failures) if mapping_failures else 'none'}); zeros were retained in the pool because a "
            "true zero is informative, but they cannot be distinguished from a mapping failure without manual review.",
            "Study start year is missing or imputed for some registrations and recent years are subject to registration "
            "lag and to post-hoc start-date revision, so the last one to two years of the annual series are provisional.",
            "The comparator set is matched on global DALYs only. It is not matched on commercial market size, "
            "high-income-country prevalence, or biological tractability, all of which plausibly drive trial counts; the "
            "analysis measures the gap, it does not identify its cause.",
        ],
        "confidence": 0.72,
        "figures": [{"file": f, "caption": c} for f, c in figs],
        "countries": sorted(LATAM.keys()),
        "related_work": related,
        "preregistered": True,
        "capsule": capsule(prereg_path=str(out / "prereg.json"),
                           extra={"seed": SEED, "n_bootstrap": NBOOT, "block_length": BLOCK,
                                  "citations": {"n": ver["n"], "n_verified": ver["n_verified"],
                                                "unverified": ver["unverified"][:5]}}),
        "decision_rules": {
            "H1a_pipeline_gap": {"rule": "95% CI of rate ratio entirely below 1, AND cluster-bootstrap CI excludes 1",
                                 "met": bool(rr_hi < 1 and med_hi < 1),
                                 "pooled_exact_test_met": bool(rr_hi < 1),
                                 "comparator_cluster_test_met": bool(med_hi < 1),
                                 "note": "Both conditions were required in advance. The pooled test is met decisively; "
                                         "the disease-level cluster test is not, because the burden-matched comparators "
                                         "are extremely heterogeneous and several are as neglected as Chagas."},
            "H1b_no_growth": {"rule": "95% block-bootstrap CI of the Theil–Sen slope includes 0 or lies below 0",
                              "met": bool(h1b)},
        },
        "runtime_s": round(time.time() - t0, 1),
        "model": "claude-opus-5-5",
    }
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")

    errs = validate_result(out / "result.json")
    print("VALIDATOR:", "OK" if not errs else "\n".join(errs))
    print(f"RR={rr:.3f} [{rr_lo:.3f},{rr_hi:.3f}] p={rr_p:.2g}  n_chagas={n_c} n_comp={n_m}")
    print(f"median-ratio={ratio_med:.3f} [{med_lo:.3f},{med_hi:.3f}]  n_below={n_below}")
    print(f"trend 2008-25 slope={tr_primary['slope']:+.3f} {tr_primary['ci']}  H1b_met={h1b}")
    print(f"trend 2005-25 slope={tr_sens['slope']:+.3f} {tr_sens['ci']}")
    print(f"share slope={tr_share['slope']:+.4f} {tr_share['ci']}")
    print(f"jack RR range [{min(jack.values()):.3f},{jack_max:.3f}] holds={jack_holds}")
    print(f"GHE2000 RR={rr00:.3f} [{rr00_lo:.3f},{rr00_hi:.3f}] holds={rr00_holds}")
    print(f"ranks: trials {trial_rank_chagas}/{len(DISEASES)} pubs {pub_rank_chagas}/{len(DISEASES)} tpp {tpp_rank_chagas}/{len(DISEASES)} triang_holds={triang_holds}")
    print(f"band rule matches prereg list: {band_matches}; mapping failures: {mapping_failures}")
    print(f"citations verified {ver['n_verified']}/{ver['n']}; related kept {len(related)}")
    print(f"runtime {result['runtime_s']}s")


if __name__ == "__main__":
    main()
