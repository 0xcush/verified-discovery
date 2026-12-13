#!/usr/bin/env python3
"""Citizen-science share of recent Latin American GBIF occurrences.

Primary window: event years 2015–2024. Event year 2025 is a sensitivity because
the eBird Observation Dataset contributes no rows to that index year.

Pre-registered in briefs/citizen-science-share/prereg.json before this revised
estimator was run. The first submission had no prereg.json.

Run from the repo root:
  .venv/bin/python briefs/citizen-science-share/analysis.py --out briefs/citizen-science-share
"""

from __future__ import annotations

import argparse
import json
import math
import random
import shutil
import statistics
import sys
import time
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, "lib")

from latam import plot  # noqa: E402
from latam.brief import validate_result  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.gbif import GBIF  # noqa: E402
from latam.openalex import verify_citations  # noqa: E402
from latam.regions import COUNTRIES, ISO2  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

INAT_KEY = "50c9509d-22c7-4a22-a47d-8c48425ef4a7"
EBIRD_KEY = "4fa7b334-ce0d-4e88-aaae-2e0c138d049e"
AVES = 212
YEAR_PRIMARY = "2015,2024"
YEAR_FULL = "2015,2025"
YEAR_2019 = "2019,2024"
CLASS_MIN = 1000
LOG2_EFFECT = 1.0
BOOT_B = 5000
SEED_COUNTRY = 42
SEED_YEAR = 43
SEED_CLASS = 44
SEED_EQUAL = 45
SEED_MEDIAN = 46
Z95 = statistics.NormalDist().inv_cdf(0.975)
PREREG_SRC = Path("briefs/citizen-science-share/prereg.json")

# Names and keys are the focus_classes object in prereg.json. Only Aves is confirmatory.
FOCUS_CLASSES = {
    212: "Aves",
    216: "Insecta",
    220: "Magnoliopsida",
    196: "Liliopsida",
    359: "Mammalia",
    131: "Amphibia",
    11592253: "Squamata",
    367: "Arachnida",
    204: "Actinopterygii",
    225: "Gastropoda",
    186: "Agaricomycetes",
    7228684: "Polypodiopsida",
}

RELATED_WORK = [
    {
        "doi": "10.1038/s41598-017-09084-6",
        "title": "Taxonomic bias in biodiversity data and societal preferences",
        "year": 2017,
        "authors": ["Julien Troudet", "Philippe Grandcolas", "Amandine Blin", "Régine Vignes-Lebbe"],
        "relevance": (
            "Shows that GBIF and related public databases over-represent birds and other "
            "charismatic taxa relative to taxonomic richness, tracking societal preferences. "
            "Our class comparison is iNaturalist versus preserved specimens in Latin America, "
            "not versus richness, so it tests a different baseline for the same bias."
        ),
    },
    {
        "doi": "10.1093/biosci/biab093",
        "title": "Observing the Observers: How Participants Contribute Data to iNaturalist and Implications for Biodiversity Science",
        "year": 2021,
        "authors": ["Grace J. Di Cecco", "Vijay Barve", "Michael W. Belitz", "Brian J. Stucky"],
        "relevance": (
            "Documents that a minority of iNaturalist participants contribute most of the "
            "records and that taxonomic coverage is uneven. We measure that dataset's share "
            "of the regional GBIF index; facets do not identify observers, so we do not "
            "re-estimate their within-platform skew."
        ),
    },
    {
        "doi": "10.1111/ddi.13271",
        "title": "Analytical guidelines to increase the value of community science data: An example using eBird data to estimate species distributions",
        "year": 2021,
        "authors": ["Alison Johnston", "Wesley M. Hochachka", "Matthew Strimas-Mackey", "Viviana Ruiz-Gutiérrez"],
        "relevance": (
            "Treats eBird checklist structure as the sampling unit and warns that raw "
            "occurrence rows are not independent surveys. Our eBird figure is a share of "
            "GBIF rows, which their guidelines say will overstate independent effort."
        ),
    },
    {
        "doi": "10.1093/biosci/biw022",
        "title": "Spatial Gaps in Global Biodiversity Information and the Role of Citizen Science",
        "year": 2016,
        "authors": ["Tatsuya Amano", "James D. L. Lamming", "William J. Sutherland"],
        "relevance": (
            "Maps spatial gaps in GBIF, including much of Latin America, and asks whether "
            "citizen science fills them. We do not remeasure spatial coverage; we measure "
            "how much of the recent regional index is iNaturalist, eBird, or specimens."
        ),
    },
    {
        "doi": "10.1002/inc3.53",
        "title": "The implications of estimating rarity in Brazilian reptiles from GBIF data based on contributions from citizen science versus research institutions",
        "year": 2024,
        "authors": ["Lucas Rodriguez Forti", "Jandson Lucas Camelo da Silva", "Eveline de Almeida Ferreira", "Judit K. Szabo"],
        "relevance": (
            "Splits Brazilian reptile GBIF records into citizen science and research "
            "institutions and shows that rarity rankings change with the source. Our "
            "Squamata contrast is the regional iNaturalist-versus-specimen analogue, not a rarity estimate."
        ),
    },
]


def wilson(k: float, n: float, z: float = Z95) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion."""
    if n <= 0:
        raise ValueError("wilson n must be positive")
    phat = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (phat + z2 / (2.0 * n)) / denom
    half = z * math.sqrt(phat * (1.0 - phat) / n + z2 / (4.0 * n * n)) / denom
    return max(0.0, center - half), min(1.0, center + half)


def multinomial_diff_ci(k1: int, k2: int, n: int, z: float = Z95) -> tuple[float, float, float]:
    """CI for p1 - p2 when (k1, k2, n-k1-k2) are one multinomial, on the proportion scale."""
    if n <= 0:
        raise ValueError("n must be positive")
    p1, p2 = k1 / n, k2 / n
    diff = p1 - p2
    var = (p1 + p2 - diff * diff) / n
    se = math.sqrt(max(var, 0.0))
    return diff, diff - z * se, diff + z * se


def log2fc_ci(k1: int, n1: int, k2: int, n2: int, z: float = Z95) -> tuple[float, float, float]:
    """Katz log interval for log2(p1/p2)."""
    if min(k1, k2, n1 - k1, n2 - k2) <= 0:
        raise ValueError("log2fc_ci requires interior counts on both sides")
    p1, p2 = k1 / n1, k2 / n2
    est = math.log(p1 / p2) / math.log(2.0)
    se_ln = math.sqrt((1.0 - p1) / (n1 * p1) + (1.0 - p2) / (n2 * p2))
    se = se_ln / math.log(2.0)
    return est, est - z * se, est + z * se


def round_point(x: float, nd: int = 3) -> float:
    return float(f"{x:.{nd}f}")


def report_interval(x: float, lo: float, hi: float, nd_start: int = 3, nd_max: int = 8) -> tuple[float, list[float]]:
    """Round a point and interval so the printed interval contains the point and keeps a strict sign."""
    if lo > hi:
        raise ValueError(f"interval lower > upper: {lo} > {hi}")
    for nd in range(nd_start, nd_max + 1):
        value = float(f"{x:.{nd}f}")
        clo = min(float(f"{lo:.{nd}f}"), value)
        chi = max(float(f"{hi:.{nd}f}"), value)
        if lo > 0 and clo <= 0:
            continue
        if hi < 0 and chi >= 0:
            continue
        if clo < chi or nd == nd_max:
            return value, [clo, chi]
    return float(x), [float(lo), float(hi)]


def report_fc(est: float, lo: float, hi: float) -> tuple[float, list[float]]:
    """Round a log2 fold-change without flipping the twofold threshold or the sign of the interval."""
    if lo > hi:
        raise ValueError("fold-change interval reversed")
    for nd in range(3, 9):
        value = float(f"{est:.{nd}f}")
        clo = min(float(f"{lo:.{nd}f}"), value)
        chi = max(float(f"{hi:.{nd}f}"), value)
        if (lo > 0) != (clo > 0) or (hi < 0) != (chi < 0):
            continue
        if (est >= LOG2_EFFECT) != (value >= LOG2_EFFECT):
            continue
        if (est <= -LOG2_EFFECT) != (value <= -LOG2_EFFECT):
            continue
        if clo < chi or nd == 8:
            return value, [clo, chi]
    return float(est), [float(lo), float(hi)]


def percentile_limits(stats: list[float]) -> tuple[float, float]:
    """Pre-registered indexes: sorted[int((n-1)*0.025)] and sorted[int((n-1)*0.975)]."""
    n = len(stats)
    if n < 2:
        raise ValueError("need at least two bootstrap draws")
    ordered = sorted(stats)
    return ordered[int((n - 1) * 0.025)], ordered[int((n - 1) * 0.975)]


def cluster_bootstrap(rows: list[dict], stat_fn, b: int, seed: int) -> tuple[float, float, float]:
    """Resample clusters with replacement. Every draw must be finite. Returns point, lo, hi."""
    rng = random.Random(seed)
    n = len(rows)
    if n == 0:
        raise ValueError("no clusters")
    stats = []
    for _ in range(b):
        sample = [rows[rng.randrange(n)] for _ in range(n)]
        val = stat_fn(sample)
        if val is None or not math.isfinite(val):
            raise RuntimeError("share bootstrap produced a non-finite draw")
        stats.append(float(val))
    lo, hi = percentile_limits(stats)
    point = float(stat_fn(rows))
    if not math.isfinite(point):
        raise RuntimeError("share point estimate is not finite")
    return point, lo, hi


def diff_pp(rows: list[dict]) -> float:
    n = sum(r["n"] for r in rows)
    if n <= 0:
        raise RuntimeError("bootstrap sample has no records")
    ni = sum(r["n_inat"] for r in rows)
    npres = sum(r["n_preserved"] for r in rows)
    return 100.0 * (ni - npres) / n


def share_pp(field: str):
    def fn(rows: list[dict]) -> float:
        n = sum(r["n"] for r in rows)
        if n <= 0:
            raise RuntimeError("bootstrap sample has no records")
        return 100.0 * sum(r[field] for r in rows) / n

    return fn


def mean_annual_diff(rows: list[dict]) -> float:
    return statistics.fmean(100.0 * (r["n_inat"] - r["n_preserved"]) / r["n"] for r in rows)


def project_counts(rows: list[dict], n_key: str, i_key: str, p_key: str) -> list[dict]:
    out = []
    for r in rows:
        n = r[n_key]
        ni = r[i_key]
        npres = r[p_key]
        if n < 0 or ni < 0 or npres < 0 or ni > n or npres > n:
            raise RuntimeError(f"bad projected counts: {r}")
        out.append({"n": n, "n_inat": ni, "n_preserved": npres})
    if sum(r["n"] for r in out) <= 0:
        raise RuntimeError("projected corpus is empty")
    return out


def search_facet(gbif: GBIF, facet_name: str, facet_limit: int = 1000, allow_truncate: bool = False, **params) -> dict:
    body = gbif.get("occurrence/search", limit=0, facet=facet_name, facetLimit=facet_limit, **params)
    url, ts = gbif.log[-1]
    counts: dict[str, int] = {}
    for fc in body.get("facets") or []:
        field = str(fc.get("field", ""))
        if field.lower().replace("_", "") == facet_name.lower().replace("_", ""):
            counts = {str(c["name"]): int(c["count"]) for c in fc["counts"]}
            break
    truncated = len(counts) >= facet_limit
    if truncated and not allow_truncate:
        raise RuntimeError(f"facet {facet_name} hit facetLimit={facet_limit}")
    return {
        "count": int(body["count"]),
        "facets": counts,
        "url": url,
        "retrieved_at": ts,
        "truncated": truncated,
    }


def source(name: str, packed: dict) -> dict:
    return {
        "name": name,
        "query": packed["url"],
        "n_records": packed["count"],
        "retrieved_at": packed["retrieved_at"],
    }


def align_countries(facets: dict[str, int]) -> dict[str, int]:
    return {iso: int(facets.get(iso, 0)) for iso in ISO2}


def pull_country(gbif: GBIF, sources: list[dict], name: str, **params) -> tuple[int, dict[str, int]]:
    packed = search_facet(gbif, "country", 50, country=ISO2, **params)
    sources.append(source(name, packed))
    aligned = align_countries(packed["facets"])
    if sum(aligned.values()) != packed["count"]:
        raise RuntimeError(
            f"{name}: country facet sums to {sum(aligned.values())}, query count is {packed['count']}"
        )
    return packed["count"], aligned


def pull_facet(gbif: GBIF, sources: list[dict], facet_name: str, name: str, limit: int, allow_truncate: bool = False, **params) -> dict:
    packed = search_facet(
        gbif, facet_name, limit, allow_truncate=allow_truncate, country=ISO2, **params
    )
    sources.append(source(name, packed))
    return packed


def sum_facet_maps(maps: list[dict[str, int]]) -> dict[str, int]:
    out: dict[str, int] = defaultdict(int)
    for fac in maps:
        for key, val in fac.items():
            if key == "":
                continue
            out[key] += int(val)
    return dict(out)


def assert_same_map(a: dict[str, int], b: dict[str, int], label: str) -> None:
    keys = set(a) | set(b)
    bad = [(k, int(a.get(k, 0)), int(b.get(k, 0))) for k in sorted(keys) if int(a.get(k, 0)) != int(b.get(k, 0))]
    if bad:
        raise RuntimeError(f"{label} mismatch on {len(bad)} keys, first {bad[:6]}")


def direction_of(est: float, lo: float, hi: float) -> str:
    if lo > 0 and est >= LOG2_EFFECT:
        return "over_represented_in_inat"
    if hi < 0 and est <= -LOG2_EFFECT:
        return "under_represented_in_inat"
    if lo > 0:
        return "slightly_higher_in_inat"
    if hi < 0:
        return "slightly_higher_in_specimens"
    return "indistinguishable"


def class_table(
    inat_counts: dict[str, int],
    pres_counts: dict[str, int],
    names: dict[str, dict],
    exclude: set[str] | None = None,
    min_count: int = CLASS_MIN,
) -> dict:
    exclude = exclude or set()
    keys = (set(inat_counts) | set(pres_counts)) - exclude - {""}
    n1 = sum(int(inat_counts.get(k, 0)) for k in keys)
    n2 = sum(int(pres_counts.get(k, 0)) for k in keys)
    rows = []
    sparse = []
    for key in keys:
        k1 = int(inat_counts.get(key, 0))
        k2 = int(pres_counts.get(key, 0))
        meta = names.get(key, {})
        base = {
            "class_key": int(key) if str(key).isdigit() else key,
            "name": meta.get("scientificName") or f"classKey {key}",
            "taxonomic_status": meta.get("taxonomicStatus"),
            "n_inat": k1,
            "n_preserved": k2,
        }
        if k1 >= min_count and k2 >= min_count:
            est, lo, hi = log2fc_ci(k1, n1, k2, n2)
            value, ci = report_fc(est, lo, hi)
            rows.append({
                **base,
                "log2_fold_change": value,
                "ci_katz": ci,
                "raw_log2": est,
                "raw_katz": [lo, hi],
                "direction": direction_of(est, lo, hi),
                "p_inat": float(f"{(k1 / n1):.6f}"),
                "p_preserved": float(f"{(k2 / n2):.6f}"),
            })
        elif k1 >= min_count or k2 >= min_count:
            sparse.append(base)
    rows.sort(key=lambda r: (r["log2_fold_change"], r["name"]))
    sparse.sort(key=lambda r: -(r["n_inat"] + r["n_preserved"]))
    return {"n_inat_classified": n1, "n_preserved_classified": n2, "classes": rows, "sparse": sparse}


def lookup_classes(gbif: GBIF, keys: set[str]) -> dict[str, dict]:
    out = {}
    for key in sorted(keys, key=lambda k: int(k) if str(k).isdigit() else 10**18):
        if not str(key).isdigit():
            continue
        body = gbif.species(int(key))
        out[str(key)] = {
            "scientificName": body.get("scientificName"),
            "rank": body.get("rank"),
            "taxonomicStatus": body.get("taxonomicStatus"),
            "kingdom": body.get("kingdom"),
        }
    return out


def year_block_class_cis(year_inat: list[dict[str, int]], year_pres: list[dict[str, int]], class_keys: list[str]) -> dict:
    """Year-block bootstrap of log2 fold-change. Index formula uses the retained draws.

    When every draw is valid, retained = B and the indexes match the pre-registration.
    A class with fewer than 95% valid draws has no interval.
    """
    n_years = len(year_inat)
    if n_years != len(year_pres) or n_years == 0:
        raise RuntimeError("year class tables are misaligned")
    rng = random.Random(SEED_CLASS)
    buckets = {k: [] for k in class_keys}
    for _ in range(BOOT_B):
        idxs = [rng.randrange(n_years) for _ in range(n_years)]
        tot1: dict[str, int] = defaultdict(int)
        tot2: dict[str, int] = defaultdict(int)
        for i in idxs:
            for k, v in year_inat[i].items():
                tot1[k] += v
            for k, v in year_pres[i].items():
                tot2[k] += v
        n1 = sum(tot1.values())
        n2 = sum(tot2.values())
        for k in class_keys:
            k1 = tot1.get(k, 0)
            k2 = tot2.get(k, 0)
            if min(n1, n2, k1, k2, n1 - k1, n2 - k2) <= 0:
                continue
            buckets[k].append(math.log((k1 / n1) / (k2 / n2)) / math.log(2.0))
    out = {}
    threshold = int(0.95 * BOOT_B)
    for k in class_keys:
        stats = buckets[k]
        if len(stats) < threshold:
            out[k] = {"n_valid": len(stats), "lo": None, "hi": None}
            continue
        lo, hi = percentile_limits(stats)
        out[k] = {"n_valid": len(stats), "lo": lo, "hi": hi}
    return out


def attach_year_block(rows: list[dict], boot: dict) -> None:
    for row in rows:
        info = boot[str(row["class_key"])]
        row["n_boot_valid"] = info["n_valid"]
        if info["lo"] is None:
            row["ci_year_block"] = None
            row["year_block_twofold"] = False
            continue
        _value, ci = report_fc(row["raw_log2"], info["lo"], info["hi"])
        row["ci_year_block"] = ci
        est = row["raw_log2"]
        lo, hi = info["lo"], info["hi"]
        row["year_block_twofold"] = (est >= LOG2_EFFECT and lo > 0) or (est <= -LOG2_EFFECT and hi < 0)


def positive_rule(point: float, lo: float, hi: float) -> bool:
    return point > 0 and lo > 0


def pack_diff(point: float, lo: float, hi: float) -> dict:
    value, ci = report_interval(point, lo, hi)
    if positive_rule(point, lo, hi) and not (ci[0] > 0):
        raise RuntimeError(f"rounding hid a positive interval: {point, lo, hi} -> {value, ci}")
    return {"value": value, "ci": ci, "raw": [point, lo, hi], "excludes_zero_positive": positive_rule(point, lo, hi)}


def shares_from_counts(k: int, n: int) -> dict:
    lo, hi = wilson(k, n)
    value, ci = report_interval(100.0 * k / n, 100.0 * lo, 100.0 * hi)
    return {"k": k, "n": n, "percent": value, "ci": ci}


def fmt(x) -> str:
    return json.dumps(x, ensure_ascii=False)


def ci_txt(ci) -> str:
    if ci is None:
        return "undefined"
    return f"{fmt(ci[0])}–{fmt(ci[1])}"


def build_figures(out: Path, countries: list[dict], focus_rows: list[dict], years: list[dict], headline: dict, year_2025: dict) -> list[dict]:
    plot.style()
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    stale = fig_dir / "inat_share_exclude_aves.png"
    if stale.exists():
        stale.unlink()
    figures = []
    c_inat, c_pres, c_ebird, c_other = plot.SERIES[0], plot.SERIES[1], plot.SERIES[2], plot.BASE

    order = sorted(countries, key=lambda r: (r["inat_percent"], r["iso2"]))
    labels = [r["name"] for r in order]
    y = list(range(len(order)))
    inat = [r["inat_percent"] for r in order]
    pres = [r["preserved_percent"] for r in order]
    ebird = [r["ebird_percent"] for r in order]
    other = [r["other_percent"] for r in order]
    fig, ax = plt.subplots(figsize=(9.2, max(6.5, 0.32 * len(order) + 1.4)))
    ax.barh(y, inat, color=c_inat, label="iNaturalist", height=0.72)
    ax.barh(y, pres, left=inat, color=c_pres, label="Preserved specimen", height=0.72)
    left2 = [a + b for a, b in zip(inat, pres)]
    ax.barh(y, ebird, left=left2, color=c_ebird, label="eBird", height=0.72)
    left3 = [a + b for a, b in zip(left2, ebird)]
    ax.barh(y, other, left=left3, color=c_other, label="Other sources", height=0.72)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel("Share of GBIF occurrence records (%)")
    ax.set_xlim(0, 100)
    ax.set_title("Source of records by country, event years 2015–2024")
    ax.grid(axis="x")
    ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.02), fontsize=8, frameon=False)
    fig.tight_layout()
    plot.save(fig, fig_dir / "source_share_by_country.png")
    figures.append({
        "file": "figures/source_share_by_country.png",
        "caption": (
            "Share of 2015–2024 GBIF occurrences by country from iNaturalist, preserved specimens, "
            f"eBird, and remaining sources. Regional iNaturalist share {fmt(headline['inat_percent'])}%, "
            f"preserved specimens {fmt(headline['preserved_percent'])}%, eBird {fmt(headline['ebird_percent'])}%."
        ),
    })

    shown = sorted(
        [r for r in focus_rows if r.get("ci_year_block")],
        key=lambda r: (r["log2_fold_change"], r["name"]),
    )
    if not shown:
        raise RuntimeError("focus-class figure has no classes with a year-block interval")
    untested = [r for r in focus_rows if not r.get("ci_year_block")]
    fig, ax = plt.subplots(figsize=(8.8, max(5.2, 0.42 * len(shown) + 1.6)))
    ys = list(range(len(shown)))
    vals = [r["log2_fold_change"] for r in shown]
    los = [r["ci_year_block"][0] for r in shown]
    his = [r["ci_year_block"][1] for r in shown]
    xerr = [[v - lo for v, lo in zip(vals, los)], [hi - v for v, hi in zip(vals, his)]]
    colors = [plot.SERIES[0] if v >= 0 else plot.SERIES[1] for v in vals]
    ax.barh(ys, vals, xerr=xerr, color=colors, height=0.7, ecolor=plot.INK2, capsize=2, error_kw={"elinewidth": 0.8})
    ax.axvline(0, color=plot.INK, linewidth=0.9)
    ax.axvline(LOG2_EFFECT, color=plot.MUTED, linewidth=0.7, linestyle="--")
    ax.axvline(-LOG2_EFFECT, color=plot.MUTED, linewidth=0.7, linestyle="--")
    ax.set_yticks(ys)
    ax.set_yticklabels([r["name"] for r in shown], fontsize=8)
    ax.set_xlabel("log2 fold-change (iNaturalist share ÷ preserved-specimen share)")
    ax.set_title("Pre-registered classes, iNaturalist relative to specimens")
    ax.grid(axis="x")
    fig.tight_layout()
    plot.save(fig, fig_dir / "class_log2_fold_change.png")
    figures.append({
        "file": "figures/class_log2_fold_change.png",
        "caption": (
            f"log2 fold-change for {fmt(len(shown))} of the 12 classes named in prereg.json, event years 2015–2024. "
            "Error bars are year-block bootstrap 95% intervals (5000 resamples of years, seed 44). "
            "Dashed lines mark a twofold difference. Only Aves is a confirmatory claim. "
            + (
                "Not plotted because the fold-change is undefined: "
                + "; ".join(
                    f"{r['name']} (classKey {fmt(r['class_key'])}; n_inat {fmt(r['n_inat'])}, n_preserved {fmt(r['n_preserved'])})"
                    for r in untested
                )
                + "."
                if untested
                else ""
            )
        ),
    })

    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    xs = [r["year"] for r in years]
    all_diff = [r["diff_pp"] for r in years]
    non_diff = [r["diff_pp_non_aves"] for r in years]
    band_lo, band_hi = headline["diff_year_ci"]
    ax.axhspan(band_lo, band_hi, color=plot.SERIES[0], alpha=0.18, label="Year-block 95% CI of the pooled difference", zorder=0)
    ax.axhline(0, color=plot.INK, linewidth=0.8)
    ax.axhline(headline["diff_pp"], color=plot.SERIES[0], linewidth=1.2, label="Pooled record-weighted difference")
    ax.plot(xs, all_diff, "o", color=plot.SERIES[0], label="Annual difference, all records")
    ax.plot(xs, non_diff, "o", color=plot.SERIES[1], markerfacecolor="none", markeredgewidth=1.4, label="Annual difference, Aves excluded")
    ax.set_xticks(xs)
    ax.set_xlabel("Event year")
    ax.set_ylabel("iNaturalist share minus preserved-specimen share (percentage points)")
    ax.set_title("Annual gap between iNaturalist and specimens, 2015–2024")
    ax.grid(axis="y")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, fontsize=8, frameon=False)
    fig.tight_layout()
    plot.save(fig, fig_dir / "annual_inat_minus_preserved.png")
    figures.append({
        "file": "figures/annual_inat_minus_preserved.png",
        "caption": (
            "Each point is that event year's census difference in share, in percentage points. "
            f"The horizontal line is the record-weighted 2015–2024 difference ({fmt(headline['diff_pp'])} percentage points). "
            f"The band is its year-block bootstrap 95% interval ({fmt(band_lo)}–{fmt(band_hi)}), not a per-year confidence interval. "
            f"Event year {fmt(year_2025['year'])} is omitted: {fmt(year_2025['n'])} records, eBird count {fmt(year_2025['n_ebird'])}, "
            f"iNaturalist share {fmt(year_2025['inat_percent'])}%."
        ),
    })

    fig, ax = plt.subplots(figsize=(8.4, 4.8))
    s_inat = [r["inat_percent"] for r in years]
    s_pres = [r["preserved_percent"] for r in years]
    s_ebird = [r["ebird_percent"] for r in years]
    s_other = [r["other_percent"] for r in years]
    ax.stackplot(
        xs, s_inat, s_pres, s_ebird, s_other,
        colors=[c_inat, c_pres, c_ebird, c_other],
        labels=["iNaturalist", "Preserved specimen", "eBird", "Other sources"],
    )
    ax.set_ylim(0, 100)
    ax.set_xlabel("Event year")
    ax.set_ylabel("Share of GBIF occurrence records (%)")
    ax.set_title("Annual source mix, 2015–2024")
    ax.set_xticks(xs)
    ax.grid(axis="y")
    last = years[-1]
    acc = 0.0
    for key, lab in (
        ("inat_percent", "iNaturalist"),
        ("preserved_percent", "Preserved specimen"),
        ("ebird_percent", "eBird"),
        ("other_percent", "Other"),
    ):
        mid = acc + last[key] / 2.0
        acc += last[key]
        if last[key] >= 4:
            ax.text(xs[-1] + 0.15, mid, lab, va="center", ha="left", fontsize=8, color=plot.INK2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=4, fontsize=8, frameon=False)
    ax.set_xlim(xs[0], xs[-1] + 2.4)
    fig.tight_layout()
    plot.save(fig, fig_dir / "annual_source_mix.png")
    figures.append({
        "file": "figures/annual_source_mix.png",
        "caption": (
            "Annual share of GBIF occurrences by source for event years 2015–2024, the primary window, "
            f"in which eBird is present every year. Event year {fmt(year_2025['year'])} is not in this figure "
            f"({fmt(year_2025['n'])} records, eBird count {fmt(year_2025['n_ebird'])})."
        ),
    })
    return figures


def render_brief(r: dict) -> str:
    p = r["parameters"]
    kf = {item["id"]: item for item in r["key_findings"]}
    d = r["decisions"]
    s = r["sensitivity_detail"]
    countries = r["by_country"]
    classes = r["by_class"]
    years = r["by_year"]

    def row_country(c):
        return (
            f"| {c['name']} | {c['iso2']} | {fmt(c['n'])} | {fmt(c['inat_percent'])} | "
            f"{ci_txt(c['inat_ci'])} | {fmt(c['preserved_percent'])} | {fmt(c['ebird_percent'])} | "
            f"{fmt(c['other_percent'])} | {fmt(c['inat_percent_non_aves'])} |"
        )

    def row_class(c):
        return (
            f"| {c['name']} | {fmt(c['class_key'])} | {fmt(c['n_inat'])} | {fmt(c['n_preserved'])} | "
            f"{fmt(c['log2_fold_change'])} | {ci_txt(c['ci_katz'])} | {ci_txt(c['ci_year_block'])} | {c['direction']} |"
        )

    ds_lines = "\n".join(
        f"- {ds['title']} (datasetKey `{ds['key']}`), DOI {ds['doi_display']}, {fmt(ds['n_records'])} records in the primary filter"
        for ds in r["data"]["datasets"]
    )
    pres_gt = [c for c in countries if c["preserved_exceeds_inat"]]
    if pres_gt:
        pres_gt_txt = ", ".join(
            f"{c['name']} (iNaturalist {fmt(c['inat_percent'])}%, preserved {fmt(c['preserved_percent'])}%)"
            for c in pres_gt
        )
    else:
        pres_gt_txt = "none"
    focus_bits = []
    for key, name in FOCUS_CLASSES.items():
        if key == AVES:
            continue
        hit = next(c for c in r["focus_class_rows"] if c["name"] == name and c["class_key"] == key)
        if hit.get("log2_fold_change") is None:
            focus_bits.append(
                f"{hit['name']} (classKey {fmt(hit['class_key'])}) has n_inat {fmt(hit['n_inat'])} and "
                f"n_preserved {fmt(hit['n_preserved'])}, so no fold-change is defined"
            )
        else:
            focus_bits.append(
                f"{hit['name']} {fmt(hit['log2_fold_change'])} "
                f"(Katz 95% CI {ci_txt(hit['ci_katz'])}; year-block 95% CI {ci_txt(hit['ci_year_block'])}; "
                f"n_inat {fmt(hit['n_inat'])}, n_preserved {fmt(hit['n_preserved'])})"
            )
    years_behind = ", ".join(str(y) for y in d["years_preserved_ahead"]) or "none"
    top_other = ", ".join(
        f"{c['name']} ({fmt(c['other_percent'])}%)" for c in s["top_other_countries"]
    )
    lost = s["classes_losing_twofold_excluding_aves"] or "none"
    first, last = years[0], years[-1]
    diff = kf["inat_minus_preserved"]
    inat = kf["inat_share"]
    pres = kf["preserved_share"]
    ebird = kf["ebird_share"]
    other = kf["other_share"]
    aves = kf["aves_log2fc"]
    med = kf["median_country_inat_share"]
    hi = kf["highest_country_inat_share"]
    lo = kf["lowest_country_inat_share"]
    cprop = kf["countries_inat_exceeds_preserved"]
    inc = s["include_2025"]
    w19 = s["window_2019_2024"]
    ex_a = s["exclude_aves"]
    ex_e = s["exclude_ebird"]
    den = s["denominator_shift"]
    flower = s["flowering_plants"]
    eq = s["equal_year"]
    plant = s["kingdom_plantae"]
    animal = s["kingdom_animalia"]
    fungi = s["kingdom_fungi"]
    plant_ex = s["plantae_excluding_aves"]
    share_word = "met" if d["share_claim_met"] else "not met"
    aves_word = "met" if d["aves_claim_met"] else "not met"
    flower_word = "holds" if flower["holds"] else "does not hold"
    eq_word = "holds" if eq["holds"] else "does not hold"

    lines = []
    a = lines.append
    a("# How much of the region's recent biodiversity record is citizen science?")
    a("")
    a("## Question")
    a("")
    a(
        f"Among GBIF occurrence records from the {fmt(p['n_countries'])} Latin American and Caribbean countries "
        f"in this project, with event years {fmt(p['year_min'])}–{fmt(p['year_max'])} inclusive, what share comes "
        f"from the iNaturalist research-grade dataset (`{p['inat_dataset_key']}`), what share is preserved specimens, "
        "and what share is other sources? Which taxonomic classes are over- or under-represented in iNaturalist "
        "relative to preserved specimens?"
    )
    a("")
    a(
        "The confirmatory questions are narrower than that description. The share claim is that the record-weighted "
        "iNaturalist share exceeds the preserved-specimen share on this window, with both a country-cluster and a "
        "year-block 95% interval of the difference excluding 0. The class claim is the same kind of statement for Aves "
        "only: log2 fold-change at least 1, Katz interval above 0, and year-block interval above 0."
    )
    a("")
    a("## Why it matters for Latin America")
    a("")
    a(
        "Governments and researchers increasingly treat GBIF as the running record of what has been observed in the region. "
        "If that record is mostly bird checklists, then plants, fungi, and many invertebrates look data-poor in any analysis "
        "that starts from recent occurrences, even when herbaria and entomological collections hold them. The mix also differs "
        "by country, so a regional average is a poor guide to whether a national portal is dominated by museums, iNaturalist, or eBird. "
        "The comparison below is about the composition of the GBIF index. It is not an estimate of which platform sees more species, "
        "and absence of records is not absence of a taxon."
    )
    a("")
    a("## Pre-registered hypothesis")
    a("")
    a(
        f"The revised analysis is tied to `prereg.json` (SHA-256 `{r['capsule']['prereg_sha256']}`). "
        "That file was written after peer review of the first submission and before the clustered estimators in this script were run. "
        "The first submission had no pre-registration file. Wording in that draft that called a subset of classes \"pre-specified\" "
        "was not checkable against an artifact; this revision drops that wording and reports all 12 classes named in `prereg.json`."
    )
    a("")
    a(
        "Hypothesis: on event years 2015–2024, the record-weighted iNaturalist share exceeds the preserved-specimen share, "
        "and Aves is at least twofold over-represented in iNaturalist relative to preserved specimens. "
        "Magnoliopsida and Liliopsida are not part of the confirmatory hypothesis."
    )
    a("")
    a(
        "Primary metric: the record-weighted difference, in percentage points, between the iNaturalist share and the "
        "preserved-specimen share. Secondary metric: the Aves log2 fold-change of class share. "
        "Null intervals are a country-cluster bootstrap (seed 42) and a year-block bootstrap (seed 43 for shares, seed 44 for classes), "
        "5000 resamples, percentile indexes `int((n-1)*0.025)` and `int((n-1)*0.975)`. "
        "Wilson and Katz intervals are reported as independence-assuming index precision and are not the decision intervals."
    )
    a("")
    a(
        "The task sketch used 2015–2025 as the main window and 2019–2025 as a sensitivity. "
        "This revision locks 2015–2024 as the primary window because event year 2025 has no eBird rows in the index used here, "
        "and it moves the alternative window to 2019–2024 so that sensitivity does not mix the gap back in. "
        "Including 2025 is its own sensitivity. That deviation is the first bullet of `planned_sensitivity`."
    )
    a("")
    a(
        f"Decision rule, as locked: the share claim is met only if both cluster intervals of the difference exclude 0 and the point estimate is positive. "
        f"The Aves claim is met only if the log2 fold-change is at least {fmt(p['log2_effect_threshold'])}, the Katz interval lies above 0, "
        "and the year-block interval lies above 0, with at least 95% of class bootstrap draws valid. "
        f"In this run the share claim is {share_word} and the Aves claim is {aves_word}."
    )
    a("")
    a("## Data")
    a("")
    a(
        f"All counts are GBIF occurrence-search aggregates (`limit=0` plus a facet), restricted to the {fmt(p['n_countries'])} ISO alpha-2 codes "
        f"in `countries`. The primary filter is `year={p['year_primary']}`. iNaturalist adds `datasetKey={p['inat_dataset_key']}` "
        f"({r['inat_title']}; DOI {r['inat_doi_display']}). Preserved specimens add `basisOfRecord=PRESERVED_SPECIMEN`. "
        f"eBird is `datasetKey={p['ebird_dataset_key']}` ({r['ebird_title']}; DOI {r['ebird_doi_display']}). "
        f"Aves is taxonKey {fmt(p['aves_taxon_key'])}. "
        f"The primary filter was retrieved across `{r['data']['provenance']['primary_first_retrieved']}` to "
        f"`{r['data']['provenance']['primary_last_retrieved']}`. "
        f"The 2015–2025 sensitivity uses a separate cached pull retrieved across "
        f"`{r['data']['provenance']['full_first_retrieved']}` to `{r['data']['provenance']['full_last_retrieved']}`. "
        "It is not computed by subtracting 2025 from the primary pull, and the two pulls are not one snapshot."
    )
    a("")
    a(
        f"The primary corpus has {fmt(r['data']['n_records_analysed'])} occurrence records. "
        f"The four-way partition is iNaturalist {fmt(r['counts']['inat'])}, preserved specimens {fmt(r['counts']['preserved'])}, "
        f"eBird {fmt(r['counts']['ebird'])}, and residual other {fmt(r['counts']['other'])}. "
        f"iNaturalist ∩ preserved specimen = {fmt(r['counts']['inat_and_preserved'])} and "
        f"eBird ∩ preserved specimen = {fmt(r['counts']['ebird_and_preserved'])} in this primary-filter snapshot. "
        "Those intersections are empirical. A record can carry both a citizen-science datasetKey and basisOfRecord PRESERVED_SPECIMEN; "
        "these two datasets simply have no such rows here."
    )
    a("")
    a(
        f"Class comparisons use `facet=classKey`. Records with no class are out of the class denominators: "
        f"iNaturalist class-assigned {fmt(r['class_main']['n_inat_classified'])} of {fmt(r['counts']['inat'])}; "
        f"preserved specimens class-assigned {fmt(r['class_main']['n_preserved_classified'])} of {fmt(r['counts']['preserved'])}. "
        f"Per-year class facets for {fmt(p['year_min'])}–{fmt(p['year_max'])} ({fmt(p['n_class_year_queries'])} queries) are the year-block sample. "
        "Their summed class counts match the primary-window class facet. Every analysis pull, with URL, n_records, and retrieved_at, is in `data.sources`."
    )
    a("")
    a("Top datasets for the primary country and year filter, from `GBIF.top_datasets`, cited with the DOI GBIF registers:")
    a("")
    a(ds_lines)
    a("")
    a("## Method")
    a("")
    a(
        "Shares are record-weighted: numerator records divided by all records in the stated filter. "
        "They are shares of GBIF occurrence rows, not of species, sites, checklists, or observers. "
        "The regional difference is 100 × (iNaturalist count − preserved-specimen count) / all records."
    )
    a("")
    a(
        f"The decision intervals resample clusters. The country-cluster interval redraws the {fmt(p['n_countries'])} countries "
        f"with replacement ({fmt(p['bootstrap_replicates'])} times, seed {fmt(p['seed_country'])}) and recomputes the record-weighted "
        "difference, so large countries keep their record weights. The year-block interval does the same with the "
        f"{fmt(p['n_primary_years'])} event years (seed {fmt(p['seed_year'])}). "
        "Countries are a census of the project region, not a draw from a larger set of countries, and years are a trend, not an exchangeable superpopulation. "
        "The intervals answer how far the pooled estimate moves when those clusters are reweighted. They are the pre-registered answer to record-level pseudo-replication. "
        "They are not checklist-level standard errors."
    )
    a("")
    a(
        "Wilson score intervals treat records as iid Bernoulli trials. They describe the arithmetic precision of a proportion this large. "
        "They are printed so the independence assumption is visible, and they are not used to declare the share claim. "
        "The same is true of the Katz interval for a class log2 fold-change: it is necessary for the Aves claim and not sufficient. "
        f"The Aves year-block interval resamples years and rebuilds the class proportions (seed {fmt(p['seed_class'])}). "
        "Draws with a zero class count or a zero denominator are dropped. Fewer than 95% valid draws means the class interval is undefined and the Aves claim is not met. "
        f"The unweighted median of country iNaturalist shares uses a separate country bootstrap (seed {fmt(p['seed_median'])}). "
        f"The equal-year sensitivity is the unweighted mean of the ten annual differences (seed {fmt(p['seed_equal'])})."
    )
    a("")
    a(
        f"A class enters the exploratory scan when both counts are at least {fmt(p['class_min_count'])}. "
        f"An exploratory twofold flag requires |log2 fold-change| at least {fmt(p['log2_effect_threshold'])} and a Katz interval that excludes 0. "
        f"A Bonferroni reference uses z = {fmt(s['bonferroni_z'])} across the {fmt(s['n_classes_tested'])} scanned classes and does not define the decision. "
        "The 12 named classes are reported in full. Only Aves is confirmatory. The identity of the most extreme scanned class is exploratory."
    )
    a("")
    a("## Results")
    a("")
    a(
        f"The {fmt(p['year_min'])}–{fmt(p['year_max'])} corpus has {fmt(inat['n'])} occurrence records. "
        f"iNaturalist contributes {fmt(inat['value'])}% "
        f"(year-block 95% CI {ci_txt(inat['ci'])}; country-cluster 95% CI {ci_txt(inat['ci_country_cluster'])}; "
        f"Wilson 95% CI {ci_txt(inat['ci_wilson'])}; numerator {fmt(r['counts']['inat'])}). "
        f"Preserved specimens contribute {fmt(pres['value'])}% "
        f"(year-block 95% CI {ci_txt(pres['ci'])}; country-cluster 95% CI {ci_txt(pres['ci_country_cluster'])}; "
        f"Wilson 95% CI {ci_txt(pres['ci_wilson'])}; numerator {fmt(r['counts']['preserved'])}). "
        f"eBird contributes {fmt(ebird['value'])}% "
        f"(year-block 95% CI {ci_txt(ebird['ci'])}; country-cluster 95% CI {ci_txt(ebird['ci_country_cluster'])}; "
        f"Wilson 95% CI {ci_txt(ebird['ci_wilson'])}; numerator {fmt(r['counts']['ebird'])}). "
        f"Residual other sources contribute {fmt(other['value'])}% "
        f"(year-block 95% CI {ci_txt(other['ci'])}; country-cluster 95% CI {ci_txt(other['ci_country_cluster'])}; "
        f"Wilson 95% CI {ci_txt(other['ci_wilson'])}; numerator {fmt(r['counts']['other'])}). "
        f"eBird's class facet is entirely Aves ({fmt(r['counts']['ebird_aves'])} of {fmt(r['counts']['ebird'])} records)."
    )
    a("")
    a(
        f"iNaturalist minus preserved specimens is {fmt(diff['value'])} percentage points "
        f"(year-block 95% CI {ci_txt(diff['ci'])}; country-cluster 95% CI {ci_txt(diff['ci_country_cluster'])}; "
        f"multinomial normal 95% CI {ci_txt(diff['ci_wilson'])}; n = {fmt(diff['n'])}). "
        f"The pre-registered share claim is {share_word}: the point estimate is positive, "
        f"the country-cluster interval excludes 0 ({str(d['country_interval_positive']).lower()}), and "
        f"the year-block interval excludes 0 ({str(d['year_interval_positive']).lower()}). "
        f"Both intervals have to clear that bar. "
        f"The year-block interval for the eBird share lies above 50% ({str(d['ebird_year_block_above_50']).lower()}). "
        "iNaturalist is not the majority of the index."
    )
    a("")
    a(
        f"The gap is not positive in every year. Preserved specimens outnumber iNaturalist records in {years_behind}. "
        f"In the other {fmt(d['n_years_inat_ahead'])} of {fmt(p['n_primary_years'])} years the iNaturalist count is larger. "
        f"The iNaturalist share moves from {fmt(first['inat_percent'])}% in {fmt(first['year'])} to {fmt(last['inat_percent'])}% in {fmt(last['year'])}, "
        f"eBird from {fmt(first['ebird_percent'])}% to {fmt(last['ebird_percent'])}%, and preserved specimens from "
        f"{fmt(first['preserved_percent'])}% to {fmt(last['preserved_percent'])}%. "
        "The record-weighted estimand gives the later, larger years more influence. That is the share of records the question asks for. "
        f"The equal-year mean of the annual differences is a different estimand and is reported under Sensitivity; it {eq_word}."
    )
    a("")
    a(
        f"The unweighted median country iNaturalist share is {fmt(med['value'])}% "
        f"(percentile bootstrap 95% CI {ci_txt(med['ci'])}; n = {fmt(med['n'])} countries). "
        f"The highest share is {hi['claim_country']} at {fmt(hi['value'])}% "
        f"(Wilson 95% CI {ci_txt(hi['ci'])}; n = {fmt(hi['n'])}). "
        f"The lowest is {lo['claim_country']} at {fmt(lo['value'])}% "
        f"(Wilson 95% CI {ci_txt(lo['ci'])}; n = {fmt(lo['n'])}). "
        "Those two country intervals are marginal Wilson intervals for the selected countries. They are not adjusted for looking at all 26. "
        f"In {fmt(cprop['k'])} of {fmt(cprop['n'])} countries the iNaturalist count exceeds the preserved-specimen count "
        f"({fmt(cprop['value'])}%, Wilson 95% CI {ci_txt(cprop['ci'])}). "
        f"Countries where preserved specimens exceed iNaturalist: {pres_gt_txt}. "
        f"No country has an iNaturalist share above {fmt(p['majority_percent'])}% "
        f"(count of such countries: {fmt(r['counts']['countries_inat_majority'])}). "
        f"Countries where residual other sources take the largest shares include {top_other}. "
        "The largest datasets after eBird and iNaturalist are listed with DOIs above. "
        "Preserved specimens are a basis-of-record slice and can sit inside museum datasets, so the dataset list is not a partition of the residual."
    )
    a("")
    a("Per-country percentages. The iNaturalist interval in this table is a Wilson interval for that country's index share. Cluster intervals are for the regional estimands above.")
    a("")
    a("| Country | ISO2 | n | iNaturalist % | iNaturalist Wilson 95% CI | Preserved % | eBird % | Other % | iNaturalist % excluding Aves |")
    a("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    a("\n".join(row_country(c) for c in countries))
    a("")
    a(
        f"Class-assigned denominators are {fmt(r['class_main']['n_inat_classified'])} iNaturalist records and "
        f"{fmt(r['class_main']['n_preserved_classified'])} preserved specimens. "
        f"Aves is {fmt(r['class_main']['aves_share_of_inat_classified_percent'])}% of class-assigned iNaturalist records and "
        f"{fmt(r['class_main']['aves_share_of_preserved_classified_percent'])}% of class-assigned preserved specimens. "
        f"The Aves log2 fold-change is {fmt(aves['value'])} "
        f"(Katz 95% CI {ci_txt(aves['ci_katz'])}; year-block 95% CI {ci_txt(aves['ci'])}; "
        f"n_inat {fmt(aves['n_inat'])}, n_preserved {fmt(aves['n_preserved'])}; "
        f"valid year-block draws {fmt(aves['n_boot_valid'])} of {fmt(p['bootstrap_replicates'])}). "
        f"The pre-registered Aves claim is {aves_word}."
    )
    a("")
    a(
        "The other 11 named classes are descriptive contrasts with the same estimators. They were listed in the revision "
        "pre-registration so the reported set would not shrink to the classes that tell a simple story. "
        + "; ".join(focus_bits)
        + ". "
        + (
            f"Elasmobranchii, the cartilaginous-fish class the occurrence index does assign, has log2 fold-change "
            f"{fmt(s['elasmobranchii']['log2_fold_change'])} "
            f"(Katz 95% CI {ci_txt(s['elasmobranchii']['ci_katz'])}; year-block 95% CI {ci_txt(s['elasmobranchii']['ci_year_block'])}; "
            f"n_inat {fmt(s['elasmobranchii']['n_inat'])}, n_preserved {fmt(s['elasmobranchii']['n_preserved'])}). "
            "That row is part of the exploratory scan. It is not a substitute for the empty Actinopterygii cell."
            if s.get("elasmobranchii")
            else ""
        )
    )
    a("")
    a(
        f"The exploratory scan covers {fmt(s['n_classes_tested'])} classes. "
        f"{fmt(s['n_over_katz'])} are over-represented and {fmt(s['n_under_katz'])} under-represented by the Katz twofold rule. "
        f"Of those, {fmt(s['n_over_year'])} over-represented and {fmt(s['n_under_year'])} under-represented classes also have a year-block interval entirely beyond the twofold line. "
        f"The largest positive Katz twofold flag is {s['most_over']['name']} at {fmt(s['most_over']['log2_fold_change'])} "
        f"(Katz 95% CI {ci_txt(s['most_over']['ci_katz'])}; year-block 95% CI {ci_txt(s['most_over']['ci_year_block'])}; "
        f"n_inat {fmt(s['most_over']['n_inat'])}, n_preserved {fmt(s['most_over']['n_preserved'])}). "
        f"The largest negative Katz twofold flag is {s['most_under']['name']} at {fmt(s['most_under']['log2_fold_change'])} "
        f"(Katz 95% CI {ci_txt(s['most_under']['ci_katz'])}; year-block 95% CI {ci_txt(s['most_under']['ci_year_block'])}; "
        f"n_inat {fmt(s['most_under']['n_inat'])}, n_preserved {fmt(s['most_under']['n_preserved'])}). "
        "Selecting the extreme class after seeing the scan makes that pair exploratory. "
        f"No Katz twofold flag fails the Bonferroni reference (z = {fmt(s['bonferroni_z'])}; count failing = {fmt(s['n_bonferroni_effect_fail'])})."
    )
    a("")
    a("| Class | classKey | n iNaturalist | n preserved | log2 fold-change | Katz 95% CI | Year-block 95% CI | Katz direction |")
    a("| --- | --- | --- | --- | --- | --- | --- | --- |")
    a("\n".join(row_class(c) for c in classes))
    a("")
    a(
        f"Kingdom roll-up on the same primary filter, with Aves still in the denominator: Plantae log2 fold-change "
        f"{fmt(plant['log2_fold_change'])} (Katz 95% CI {ci_txt(plant['ci_katz'])}; n_inat {fmt(plant['n_inat'])}, n_preserved {fmt(plant['n_preserved'])}); "
        f"Animalia {fmt(animal['log2_fold_change'])} (Katz 95% CI {ci_txt(animal['ci_katz'])}; n_inat {fmt(animal['n_inat'])}, n_preserved {fmt(animal['n_preserved'])}); "
        f"Fungi {fmt(fungi['log2_fold_change'])} (Katz 95% CI {ci_txt(fungi['ci_katz'])}; n_inat {fmt(fungi['n_inat'])}, n_preserved {fmt(fungi['n_preserved'])}). "
        f"Removing Aves from the kingdom denominators moves Plantae to {fmt(plant_ex['log2_fold_change'])} "
        f"(Katz 95% CI {ci_txt(plant_ex['ci'])}; denominator n_inat {fmt(plant_ex['n_inat_denominator'])}, "
        f"n_preserved {fmt(plant_ex['n_preserved_denominator'])}). "
        "That kingdom calculation is descriptive. The pre-registered flowering-plant check is the class-level sensitivity below."
    )
    a("")
    a(
        f"Confidence in the headline, as a judgement that the share claim and the Aves claim would survive expert review as statements about this GBIF index, is {fmt(r['confidence'])}. "
        f"{r['confidence_rationale']}"
    )
    a("")
    a("## Sensitivity")
    a("")
    a("Each `holds` flag uses the criterion written in `prereg.json` for that analysis. A false flag is a result, not a omitted result.")
    a("")
    a(
        f"Include event year 2025 (holds: {str(inc['holds']).lower()}). "
        f"On the 2015–2025 filter the iNaturalist share is {fmt(inc['inat_percent'])}% "
        f"(Wilson 95% CI {ci_txt(inc['inat_ci_wilson'])}; n = {fmt(inc['n'])}) and the preserved-specimen share is "
        f"{fmt(inc['preserved_percent'])}% (Wilson 95% CI {ci_txt(inc['preserved_ci_wilson'])}). "
        f"The difference is {fmt(inc['diff_pp'])} percentage points "
        f"(country-cluster 95% CI {ci_txt(inc['diff_country_ci'])}; year-block 95% CI {ci_txt(inc['diff_year_ci'])}). "
        f"Holds is determined only by the country-cluster interval, which is positive and excludes 0: {str(inc['country_positive']).lower()}. "
        f"Event year 2025 itself has {fmt(inc['year_2025']['n'])} records, eBird count {fmt(inc['year_2025']['n_ebird'])}, "
        f"and iNaturalist share {fmt(inc['year_2025']['inat_percent'])}% (Wilson 95% CI {ci_txt(inc['year_2025']['inat_ci'])}). "
        f"That year contains {fmt(inc['inat_fraction_of_window_percent'])}% of the iNaturalist records in the 2015–2025 filter "
        f"(Wilson 95% CI {ci_txt(inc['inat_fraction_ci'])}; n = {fmt(inc['inat_fraction_n'])}). "
        "The year-block interval that includes 2025 is reported and does not set the flag, because that year is an indexing gap rather than an exchangeable year."
    )
    a("")
    a(
        f"Alternative window 2019–2024 (holds: {str(w19['holds']).lower()}). "
        f"iNaturalist share {fmt(w19['inat_percent'])}% (Wilson 95% CI {ci_txt(w19['inat_ci_wilson'])}; n = {fmt(w19['n'])}); "
        f"preserved-specimen share {fmt(w19['preserved_percent'])}% (Wilson 95% CI {ci_txt(w19['preserved_ci_wilson'])}); "
        f"difference {fmt(w19['diff_pp'])} percentage points "
        f"(country-cluster 95% CI {ci_txt(w19['diff_country_ci'])}; year-block 95% CI {ci_txt(w19['diff_year_ci'])}). "
        "Holds only if both intervals exclude 0 and are positive."
    )
    a("")
    a(
        f"Exclude Aves from the share numerators and denominators (holds: {str(ex_a['holds']).lower()}). "
        f"iNaturalist share of non-Aves records {fmt(ex_a['inat_percent'])}% "
        f"(Wilson 95% CI {ci_txt(ex_a['inat_ci_wilson'])}; n = {fmt(ex_a['n'])}); "
        f"preserved-specimen share {fmt(ex_a['preserved_percent'])}% (Wilson 95% CI {ci_txt(ex_a['preserved_ci_wilson'])}); "
        f"difference {fmt(ex_a['diff_pp'])} percentage points "
        f"(country-cluster 95% CI {ci_txt(ex_a['diff_country_ci'])}; year-block 95% CI {ci_txt(ex_a['diff_year_ci'])}). "
        f"The smallest non-Aves corpus is {s['smallest_non_aves_country']['name']} "
        f"(n = {fmt(s['smallest_non_aves_country']['n_non_aves'])}, iNaturalist share {fmt(s['smallest_non_aves_country']['inat_percent_non_aves'])}%). "
        "Holds only if both cluster intervals of this non-Aves difference exclude 0 and are positive."
    )
    a("")
    a(
        f"Exclude the eBird Observation Dataset from the denominator (holds: {str(ex_e['holds']).lower()}). "
        f"iNaturalist share of the remaining records {fmt(ex_e['inat_percent'])}% "
        f"(Wilson 95% CI {ci_txt(ex_e['inat_ci_wilson'])}; year-block 95% CI {ci_txt(ex_e['inat_year_ci'])}; "
        f"country-cluster 95% CI {ci_txt(ex_e['inat_country_ci'])}; n = {fmt(ex_e['n'])}); "
        f"preserved-specimen share {fmt(ex_e['preserved_percent'])}% (Wilson 95% CI {ci_txt(ex_e['preserved_ci_wilson'])}); "
        f"difference {fmt(ex_e['diff_pp'])} percentage points "
        f"(country-cluster 95% CI {ci_txt(ex_e['diff_country_ci'])}; year-block 95% CI {ci_txt(ex_e['diff_year_ci'])}). "
        f"iNaturalist remains under 50% of the non-eBird index ({str(ex_e['inat_below_50']).lower()}). "
        "Holds only if both difference intervals exclude 0 and are positive and the iNaturalist share is below 50%."
    )
    a("")
    a(
        f"Class denominator shift from class-assigned records to all records (holds: {str(den['holds']).lower()}). "
        f"The additive shift in every log2 fold-change is {fmt(den['shift'])}. "
        f"The shifted Aves estimate is {fmt(den['aves_log2'])} (Katz 95% CI {ci_txt(den['aves_ci'])}). "
        f"Unclassified records are {fmt(den['inat_unclassified'])} in iNaturalist and {fmt(den['preserved_unclassified'])} in preserved specimens. "
        "Holds if the shifted Aves estimate remains at least 1 and the shifted Katz interval remains above 0."
    )
    a("")
    a(
        f"Exclude Aves from class-proportion denominators and recompute Magnoliopsida and Liliopsida (holds: {str(flower['holds']).lower()}). "
        f"This sensitivity {flower_word}. "
        f"Magnoliopsida moves from {fmt(flower['magnoliopsida_main'])} to {fmt(flower['magnoliopsida_non_aves'])} "
        f"(Katz 95% CI {ci_txt(flower['magnoliopsida_non_aves_ci'])}). "
        f"Liliopsida moves from {fmt(flower['liliopsida_main'])} to {fmt(flower['liliopsida_non_aves'])} "
        f"(Katz 95% CI {ci_txt(flower['liliopsida_non_aves_ci'])}). "
        f"Polypodiopsida, which is not part of the holds rule, is {fmt(flower['polypodiopsida_non_aves'])} "
        f"(Katz 95% CI {ci_txt(flower['polypodiopsida_non_aves_ci'])}). "
        f"Insecta is {fmt(flower['insecta_non_aves'])} (Katz 95% CI {ci_txt(flower['insecta_non_aves_ci'])}). "
        f"Classes that had a Katz twofold flag on the full denominator and lose it when Aves is removed: {lost}. "
        "The flowering-plant twofold statement is not a result being defended when this flag is false."
    )
    a("")
    a(
        f"Equal-year weight (holds: {str(eq['holds']).lower()}). "
        f"The unweighted mean of the {fmt(p['n_primary_years'])} annual differences is {fmt(eq['value'])} percentage points "
        f"(year bootstrap 95% CI {ci_txt(eq['ci'])}; seed {fmt(p['seed_equal'])}). "
        f"This sensitivity {eq_word}. "
        "It gives 2015 the same vote as 2024. The primary estimand does not. "
        "A failure here does not by itself retract a share claim that met the record-weighted rule, and a success would not replace that rule."
    )
    a("")
    a("## Limitations")
    a("")
    a(
        "GBIF records follow roads, cities, protected areas, and the post-2015 growth of iNaturalist and eBird. "
        "Shares above are not corrected to a spatial sampling frame. eBird rows are species-by-checklist records, so one birding list becomes many occurrences and inflates Aves and the eBird share relative to species, sites, or observer-days. "
        "iNaturalist here is the research-grade GBIF dataset only. Casual and most needs-id observations are absent. "
        "Preserved specimens are those with an event year in 2015–2024, not the historical museum backlog. "
        "They are a comparison corpus that museums chose to digitise, not an estimate of true regional composition."
    )
    a("")
    a(
        "The country-cluster and year-block intervals widen the record-level Wilson and Katz intervals, but they still are not checklist-level or species-country-year intervals. "
        "Those units are not identifiable from occurrence facets at this corpus size, and this run did not start a download. "
        "Observer, checklist, and dataset dependence remains inside each country-year. "
        "The year-block interval treats years as exchangeable when resampling. The series has a trend, so the interval describes reweighting of these ten years, not a forecast."
    )
    a("")
    a(
        "The revision pre-registration was written after the first, unregistered submission had already reported 2015–2025 Wilson shares. "
        "It locks the window change, the 12-class list, the clustered decision rule, and the holds criteria for this revision. "
        "It does not retroactively protect the first submission's choices. "
        f"The 2015–2025 sensitivity was retrieved separately ({r['data']['provenance']['full_first_retrieved']} to {r['data']['provenance']['full_last_retrieved']}) from the primary filter "
        f"({r['data']['provenance']['primary_first_retrieved']} to {r['data']['provenance']['primary_last_retrieved']}). "
        "Records added to GBIF between those pulls are in one filter and not the other."
    )
    a("")
    a(
        "Country assignment, undated records (dropped by the year filter), records without coordinates (kept), and cultivated or captive iNaturalist observations (not filtered) can move the shares by an amount this design does not measure. "
        "GBIF's backbone still uses Magnoliopsida and Liliopsida and ranks Squamata as a class. Reptilia was not used as a clade. "
        f"Classes with fewer than {fmt(p['class_min_count'])} records on either side were not fold-change tested. "
        f"Crocodylia has {fmt(s['crocodylia_n_inat'])} iNaturalist records and {fmt(s['crocodylia_n_preserved'])} preserved specimens. "
        f"Bacillariophyceae has {fmt(s['bacillariophyceae_n_inat'])} and {fmt(s['bacillariophyceae_n_preserved'])}. "
        "Order Lepidoptera was not separated from Insecta, so a butterfly skew inside insects would not appear."
    )
    a("")
    a("## Related work")
    a("")
    a(
        "Troudet et al. (2017, https://doi.org/10.1038/s41598-017-09084-6) found that public biodiversity databases over-represent birds relative to taxonomic richness, in line with societal preferences. "
        f"Our Aves log2 fold-change of {fmt(aves['value'])} (year-block 95% CI {ci_txt(aves['ci'])}) agrees that birds dominate the citizen-science side of a recent GBIF slice. "
        "The baseline differs: they used richness, and we used preserved specimens with an event year in 2015–2024. "
        "We do not reproduce their richness ratios. The flowering-plant side of their bias story is not a claim we defend, because removing Aves from the denominator pulls Magnoliopsida and Liliopsida inside a twofold deficit."
    )
    a("")
    a(
        "Di Cecco et al. (2021, https://doi.org/10.1093/biosci/biab093) showed that iNaturalist records are concentrated in few observers and uneven taxa. "
        f"We extend the accounting from within iNaturalist to the regional index: iNaturalist is {fmt(inat['value'])}% of 2015–2024 Latin American and Caribbean GBIF rows, not the majority. "
        "We cannot see observer identifiers in these facets, so their participation skew is a limitation of our record-weighted shares rather than a result we re-estimate."
    )
    a("")
    a(
        "Johnston et al. (2021, https://doi.org/10.1111/ddi.13271) give checklist-level guidelines for eBird and treat occurrence rows as the wrong sampling unit for effort. "
        f"That reading fits our eBird share of {fmt(ebird['value'])}% (year-block 95% CI {ci_txt(ebird['ci'])}): it is a share of rows, and their checklist structure means it overstates independent surveys. "
        "We do not fit their encounter-rate model. The disagreement to avoid is interpreting the row share as a share of sites or species."
    )
    a("")
    a(
        "Amano, Lamming, and Sutherland (2016, https://doi.org/10.1093/biosci/biw022) showed that citizen science fills some spatial gaps in GBIF and leaves others, with Latin America among the thin regions. "
        "We do not remeasure spatial gaps. The source mix is the relevant constraint on their gap-filling claim: the recent regional index is mostly eBird rows, so the filled record is taxonomically narrow even where row counts look large."
    )
    a("")
    a(
        "Forti et al. (2024, https://doi.org/10.1002/inc3.53) showed that Brazilian reptile rarity rankings from GBIF change when citizen-science records are separated from research-institution records. "
        f"Our Squamata log2 fold-change is {fmt(next(c['log2_fold_change'] for c in r['focus_class_rows'] if c['name']=='Squamata'))} "
        f"(year-block 95% CI {ci_txt(next(c['ci_year_block'] for c in r['focus_class_rows'] if c['name']=='Squamata'))}), "
        "a regional iNaturalist-versus-specimen composition contrast. It is not a rarity estimate and does not reanalyse their Brazilian species list. "
        "The agreement is directional: the citizen-science slice and the specimen slice are not interchangeable for reptiles. The conflict to avoid is reading our fold-change as a change in conservation rank."
    )
    a("")
    a("## What would change our mind")
    a("")
    a(
        f"The share claim would fall if either the country-cluster or the year-block interval of the {fmt(diff['value'])} percentage-point gap included 0 or crossed below it, "
        "or if a deduplicated unit (one row per eBird checklist, or one row per species per country per year) put the iNaturalist share at or below the preserved-specimen share. "
        f"The equal-year sensitivity is already {eq_word} at {fmt(eq['value'])} percentage points (95% CI {ci_txt(eq['ci'])}). "
        "That does not retract the record-weighted claim, but a checklist-level reweighting that reproduced the equal-year result and included 0 would."
    )
    a("")
    a(
        f"The Aves claim would fall if the year-block interval around {fmt(aves['value'])} covered 0 or fell inside the twofold band, or if the Katz interval did. "
        "Deduplicating eBird would not by itself do that, because eBird is not inside the iNaturalist class denominator; deduplicating prolific iNaturalist observers could. "
        f"The flowering-plant twofold check {flower_word} (Magnoliopsida {fmt(flower['magnoliopsida_non_aves'])}, Liliopsida {fmt(flower['liliopsida_non_aves'])} after Aves is removed). "
        "We would start defending it only if both classes returned to a log2 fold-change of −1 or below with Katz intervals entirely below 0 on a non-Aves denominator, including after a deduplicated or spatially matched comparison."
    )
    a("")
    a(
        f"We would stop describing eBird as the majority of the primary-window index if the year-block interval for its {fmt(ebird['value'])}% share included 50% or less, "
        "or if the dataset were withdrawn. A country ranking would change if a large preserved-specimen count were a single collection with mis-parsed event years. "
        "That check was not done dataset-by-dataset beyond naming the largest datasets and their DOIs."
    )
    a("")
    a("## Next steps")
    a("")
    a(
        "Count unique species-country-year combinations, and unique eBird checklists, and repeat the four-way share and the Aves fold-change on those units. "
        "Split Insecta at least to Lepidoptera and Coleoptera before concluding that insects lack the butterfly skew often claimed for iNaturalist. "
        "Compare iNaturalist and preserved specimens inside the same grid cells so the fold-change is not only a mix of different places. "
        "Those steps need a partitioned query or a download this run did not start."
    )
    a("")
    a("## Revision notes")
    a("")
    a(
        "- Added `prereg.json` after the first submission and before this revision's clustered estimators. The first submission had none. Removed the unverifiable \"pre-specified\" wording, and the brief now reports all 12 classes in that file rather than a narrated subset of eight."
    )
    a(
        "- Moved the primary window from 2015–2025 to 2015–2024. Event year 2025, where the eBird count is zero, is a sensitivity. The 2019 window ends in 2024 for the same reason."
    )
    a(
        "- Replaced Wilson and Katz intervals as the decision intervals with a country-cluster bootstrap and a year-block bootstrap. Wilson and Katz numbers remain, labelled as independence-assuming index precision."
    )
    a(
        "- Wrote `holds` on each planned sensitivity, including an explicit false-capable flag for the Magnoliopsida and Liliopsida twofold statement after Aves is removed."
    )
    a(
        "- Cited the top GBIF datasets from `GBIF.top_datasets` in `data.datasets`, including DOIs, and added five OpenAlex-checked related papers. Stamped `capsule` and `preregistered`."
    )
    a(
        "- Described the empty iNaturalist/eBird intersection with preserved specimens as an empirical fact about this snapshot, not as a guarantee of the GBIF data model."
    )
    a("")
    a("## Figures")
    a("")
    for fig in r["figures"]:
        a(f"- `{fig['file']}` — {fig['caption']}")
    a("")
    return "\n".join(lines)


def require_class(rows: list[dict], name: str) -> dict:
    hits = [row for row in rows if row["name"] == name]
    if len(hits) != 1:
        raise RuntimeError(f"expected one class row named {name}, found {len(hits)}")
    return hits[0]


def sparse_count(sparse: list[dict], name: str, field: str) -> int:
    hits = [row for row in sparse if row["name"] == name]
    if len(hits) != 1:
        raise RuntimeError(f"expected sparse class {name}")
    return int(hits[0][field])


def kingdom_record(table: dict, name: str) -> dict:
    row = require_class(table["classes"], name)
    return {
        "name": row["name"],
        "kingdom_key": row["class_key"],
        "n_inat": row["n_inat"],
        "n_preserved": row["n_preserved"],
        "n_inat_classified": table["n_inat_classified"],
        "n_preserved_classified": table["n_preserved_classified"],
        "log2_fold_change": row["log2_fold_change"],
        "ci_katz": row["ci_katz"],
        "raw_log2": row["raw_log2"],
        "raw_katz": row["raw_katz"],
    }


def finding(fid: str, claim: str, value, unit: str, ci, n: int, method: str, **extra) -> dict:
    row = {
        "id": fid,
        "claim": claim,
        "value": value,
        "unit": unit,
        "ci": ci,
        "n": n,
        "method": method,
    }
    row.update(extra)
    return row


def doi_display(doi) -> str:
    if not doi:
        return "no DOI registered"
    text = str(doi)
    if text.startswith("http://") or text.startswith("https://"):
        return text
    return f"https://doi.org/{text}"


def main() -> None:
    t0 = time.perf_counter()
    if int((BOOT_B - 1) * 0.025) != 124 or int((BOOT_B - 1) * 0.975) != 4874:
        raise RuntimeError("percentile indexes drifted from the pre-registration")
    wlo, whi = wilson(5, 10)
    if not (abs(wlo - 0.2366) < 5e-3 and abs(whi - 0.7634) < 5e-3):
        raise RuntimeError(f"Wilson check failed: {(wlo, whi)}")
    if not PREREG_SRC.exists():
        raise SystemExit(f"missing {PREREG_SRC}")
    prereg = json.loads(PREREG_SRC.read_text())
    for key in ("hypothesis", "primary_metric", "null_model", "decision_rule", "planned_sensitivity", "data_plan"):
        if key not in prereg:
            raise SystemExit(f"prereg.json missing {key}")
    if {str(k): v for k, v in FOCUS_CLASSES.items()} != prereg["focus_classes"]:
        raise SystemExit("FOCUS_CLASSES does not match prereg.json focus_classes")
    if len(prereg["planned_sensitivity"]) != 7:
        raise SystemExit("expected 7 planned sensitivities")

    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if PREREG_SRC.resolve() != (out / "prereg.json").resolve():
        shutil.copyfile(PREREG_SRC, out / "prereg.json")

    citation_check = verify_citations(RELATED_WORK)
    if citation_check["n_verified"] != len(RELATED_WORK):
        raise RuntimeError(f"related-work DOIs failed OpenAlex checks: {citation_check['unverified']}")

    gbif = GBIF()
    sources: list[dict] = []

    print("primary window 2015-2024", flush=True)
    n_total, c_total = pull_country(gbif, sources, "GBIF occurrences, LATAM, event years 2015-2024, facet country", year=YEAR_PRIMARY)
    n_inat, c_inat = pull_country(gbif, sources, "iNaturalist research-grade, LATAM, 2015-2024, facet country", year=YEAR_PRIMARY, datasetKey=INAT_KEY)
    n_pres, c_pres = pull_country(gbif, sources, "Preserved specimens, LATAM, 2015-2024, facet country", year=YEAR_PRIMARY, basisOfRecord="PRESERVED_SPECIMEN")
    n_ebird, c_ebird = pull_country(gbif, sources, "eBird Observation Dataset, LATAM, 2015-2024, facet country", year=YEAR_PRIMARY, datasetKey=EBIRD_KEY)
    n_inat_pres, _ = pull_country(gbif, sources, "iNaturalist AND preserved specimen, LATAM, 2015-2024", year=YEAR_PRIMARY, datasetKey=INAT_KEY, basisOfRecord="PRESERVED_SPECIMEN")
    n_ebird_pres, _ = pull_country(gbif, sources, "eBird AND preserved specimen, LATAM, 2015-2024", year=YEAR_PRIMARY, datasetKey=EBIRD_KEY, basisOfRecord="PRESERVED_SPECIMEN")
    if n_inat_pres != 0 or n_ebird_pres != 0:
        raise RuntimeError(
            f"primary-window overlap is not zero (iNaturalist∩specimen={n_inat_pres}, eBird∩specimen={n_ebird_pres}); four-way split would double-count"
        )
    n_other = n_total - n_inat - n_pres - n_ebird
    if n_other < 0:
        raise RuntimeError(f"negative residual other: {n_other}")

    n_aves, c_aves = pull_country(gbif, sources, "Aves, LATAM, 2015-2024, facet country", year=YEAR_PRIMARY, taxonKey=AVES)
    n_inat_aves, c_aves_inat = pull_country(gbif, sources, "Aves within iNaturalist, LATAM, 2015-2024, facet country", year=YEAR_PRIMARY, taxonKey=AVES, datasetKey=INAT_KEY)
    n_pres_aves, c_aves_pres = pull_country(gbif, sources, "Aves within preserved specimens, LATAM, 2015-2024, facet country", year=YEAR_PRIMARY, taxonKey=AVES, basisOfRecord="PRESERVED_SPECIMEN")

    print("primary year, class, kingdom, eBird composition", flush=True)
    year_total = pull_facet(gbif, sources, "year", "Event-year facet, LATAM, 2015-2024", 20, year=YEAR_PRIMARY)
    year_inat = pull_facet(gbif, sources, "year", "Event-year facet, iNaturalist, 2015-2024", 20, year=YEAR_PRIMARY, datasetKey=INAT_KEY)
    year_pres = pull_facet(gbif, sources, "year", "Event-year facet, preserved specimens, 2015-2024", 20, year=YEAR_PRIMARY, basisOfRecord="PRESERVED_SPECIMEN")
    year_ebird = pull_facet(gbif, sources, "year", "Event-year facet, eBird, 2015-2024", 20, year=YEAR_PRIMARY, datasetKey=EBIRD_KEY)
    class_inat = pull_facet(gbif, sources, "classKey", "iNaturalist classKey facet, 2015-2024", 1000, year=YEAR_PRIMARY, datasetKey=INAT_KEY)
    class_pres = pull_facet(gbif, sources, "classKey", "Preserved-specimen classKey facet, 2015-2024", 1000, year=YEAR_PRIMARY, basisOfRecord="PRESERVED_SPECIMEN")
    king_inat = pull_facet(gbif, sources, "kingdomKey", "iNaturalist kingdomKey facet, 2015-2024", 20, year=YEAR_PRIMARY, datasetKey=INAT_KEY)
    king_pres = pull_facet(gbif, sources, "kingdomKey", "Preserved-specimen kingdomKey facet, 2015-2024", 20, year=YEAR_PRIMARY, basisOfRecord="PRESERVED_SPECIMEN")
    ebird_class = pull_facet(gbif, sources, "classKey", "eBird classKey facet, 2015-2024", 20, year=YEAR_PRIMARY, datasetKey=EBIRD_KEY)
    if ebird_class["facets"] != {str(AVES): n_ebird}:
        raise RuntimeError(f"eBird is not exclusively Aves on the primary window: {ebird_class['facets']}")
    aves_year = pull_facet(gbif, sources, "year", "Aves event-year facet, 2015-2024", 20, year=YEAR_PRIMARY, taxonKey=AVES)
    aves_inat_year = pull_facet(gbif, sources, "year", "Aves event-year facet, iNaturalist, 2015-2024", 20, year=YEAR_PRIMARY, taxonKey=AVES, datasetKey=INAT_KEY)
    aves_pres_year = pull_facet(gbif, sources, "year", "Aves event-year facet, preserved specimens, 2015-2024", 20, year=YEAR_PRIMARY, taxonKey=AVES, basisOfRecord="PRESERVED_SPECIMEN")
    if sum(aves_year["facets"].values()) != n_aves or aves_year["count"] != n_aves:
        raise RuntimeError("Aves year facet does not match the Aves country total")
    if sum(aves_inat_year["facets"].values()) != n_inat_aves or sum(aves_pres_year["facets"].values()) != n_pres_aves:
        raise RuntimeError("Aves source-specific year facets do not match country totals")

    year_class_inat = []
    year_class_pres = []
    for year in range(2015, 2025):
        print(f"class facets {year}", flush=True)
        yi = pull_facet(gbif, sources, "classKey", f"iNaturalist classKey facet, event year {year}", 1000, year=year, datasetKey=INAT_KEY)
        yp = pull_facet(gbif, sources, "classKey", f"Preserved-specimen classKey facet, event year {year}", 1000, year=year, basisOfRecord="PRESERVED_SPECIMEN")
        year_class_inat.append(yi)
        year_class_pres.append(yp)
    summed_inat = sum_facet_maps([p["facets"] for p in year_class_inat])
    summed_pres = sum_facet_maps([p["facets"] for p in year_class_pres])
    assert_same_map(summed_inat, class_inat["facets"], "iNaturalist class counts, sum of years vs 2015-2024 facet")
    assert_same_map(summed_pres, class_pres["facets"], "preserved-specimen class counts, sum of years vs 2015-2024 facet")
    if sum(p["count"] for p in year_class_inat) != n_inat or sum(p["count"] for p in year_class_pres) != n_pres:
        raise RuntimeError("per-year class-query totals do not match the primary iNaturalist or specimen totals")
    if sum(int(v) for v in year_total["facets"].values()) != n_total:
        raise RuntimeError("primary year facet does not partition the primary total")
    if sum(int(v) for v in year_inat["facets"].values()) != n_inat:
        raise RuntimeError("primary iNaturalist year facet does not partition the iNaturalist total")
    if sum(int(v) for v in year_pres["facets"].values()) != n_pres:
        raise RuntimeError("primary specimen year facet does not partition the specimen total")
    if sum(int(v) for v in year_ebird["facets"].values()) != n_ebird:
        raise RuntimeError("primary eBird year facet does not partition the eBird total")

    print("2015-2025 sensitivity window and 2019-2024 window", flush=True)
    n_full, c_full = pull_country(gbif, sources, "GBIF occurrences, LATAM, event years 2015-2025, facet country", year=YEAR_FULL)
    n_full_inat, c_full_inat = pull_country(gbif, sources, "iNaturalist, LATAM, 2015-2025, facet country", year=YEAR_FULL, datasetKey=INAT_KEY)
    n_full_pres, c_full_pres = pull_country(gbif, sources, "Preserved specimens, LATAM, 2015-2025, facet country", year=YEAR_FULL, basisOfRecord="PRESERVED_SPECIMEN")
    n_full_ebird, c_full_ebird = pull_country(gbif, sources, "eBird, LATAM, 2015-2025, facet country", year=YEAR_FULL, datasetKey=EBIRD_KEY)
    n_full_inat_pres, _ = pull_country(gbif, sources, "iNaturalist AND preserved specimen, LATAM, 2015-2025", year=YEAR_FULL, datasetKey=INAT_KEY, basisOfRecord="PRESERVED_SPECIMEN")
    n_full_ebird_pres, _ = pull_country(gbif, sources, "eBird AND preserved specimen, LATAM, 2015-2025", year=YEAR_FULL, datasetKey=EBIRD_KEY, basisOfRecord="PRESERVED_SPECIMEN")
    if n_full_inat_pres != 0 or n_full_ebird_pres != 0:
        raise RuntimeError("2015-2025 overlap with preserved specimens is not zero")
    year_full = pull_facet(gbif, sources, "year", "Event-year facet, LATAM, 2015-2025", 20, year=YEAR_FULL)
    year_full_inat = pull_facet(gbif, sources, "year", "Event-year facet, iNaturalist, 2015-2025", 20, year=YEAR_FULL, datasetKey=INAT_KEY)
    year_full_pres = pull_facet(gbif, sources, "year", "Event-year facet, preserved specimens, 2015-2025", 20, year=YEAR_FULL, basisOfRecord="PRESERVED_SPECIMEN")
    year_full_ebird = pull_facet(gbif, sources, "year", "Event-year facet, eBird, 2015-2025", 20, year=YEAR_FULL, datasetKey=EBIRD_KEY)
    if int(year_full_ebird["facets"].get("2025", 0)) != 0:
        raise RuntimeError("expected the 2015-2025 sensitivity pull to show zero eBird rows in 2025; the incomplete-year rationale needs review")

    n_2019, c_2019 = pull_country(gbif, sources, "GBIF occurrences, LATAM, event years 2019-2024, facet country", year=YEAR_2019)
    n_2019_inat, c_2019_inat = pull_country(gbif, sources, "iNaturalist, LATAM, 2019-2024, facet country", year=YEAR_2019, datasetKey=INAT_KEY)
    n_2019_pres, c_2019_pres = pull_country(gbif, sources, "Preserved specimens, LATAM, 2019-2024, facet country", year=YEAR_2019, basisOfRecord="PRESERVED_SPECIMEN")

    print("dataset citations and class names", flush=True)
    ds_packed = pull_facet(
        gbif, sources, "datasetKey", "datasetKey facet, LATAM, 2015-2024, top 10", 10,
        allow_truncate=True, year=YEAR_PRIMARY,
    )
    datasets = gbif.top_datasets(n=10, country=ISO2, year=YEAR_PRIMARY)
    datasets = sorted(datasets, key=lambda d: (-int(d["n_records"]), d["key"]))
    if sum(int(d["n_records"]) for d in datasets) > n_total:
        raise RuntimeError("top datasets exceed the primary total")
    facet_counts = {k: int(v) for k, v in ds_packed["facets"].items()}
    for ds in datasets:
        if int(ds["n_records"]) != facet_counts.get(ds["key"]):
            raise RuntimeError(f"top_datasets count disagrees with the dataset facet for {ds['key']}")
        ds["doi_display"] = doi_display(ds.get("doi"))
    dataset_keys = {d["key"] for d in datasets}
    if INAT_KEY not in dataset_keys or EBIRD_KEY not in dataset_keys:
        raise RuntimeError(f"iNaturalist or eBird missing from top datasets: {[d['title'] for d in datasets]}")
    inat_meta = gbif.dataset(INAT_KEY)
    ebird_meta = gbif.dataset(EBIRD_KEY)
    if "iNaturalist" not in (inat_meta.get("title") or ""):
        raise RuntimeError(f"unexpected iNaturalist title: {inat_meta}")
    if "eBird" not in (ebird_meta.get("title") or ""):
        raise RuntimeError(f"unexpected eBird title: {ebird_meta}")

    need_keys = set(class_inat["facets"]) | set(class_pres["facets"]) | set(king_inat["facets"]) | set(king_pres["facets"])
    need_keys |= {str(k) for k in FOCUS_CLASSES}
    for fac in year_class_inat + year_class_pres:
        for key, cnt in fac["facets"].items():
            if cnt >= CLASS_MIN:
                need_keys.add(key)
    names = lookup_classes(gbif, need_keys)
    for key, expected in FOCUS_CLASSES.items():
        got = (names.get(str(key)) or {}).get("scientificName")
        if got != expected:
            raise RuntimeError(f"focus class {key} resolved to {got}, preregistered name is {expected}")

    main_classes = class_table(class_inat["facets"], class_pres["facets"], names)
    non_aves_classes = class_table(class_inat["facets"], class_pres["facets"], names, exclude={str(AVES)})
    king_table = class_table(king_inat["facets"], king_pres["facets"], names)
    for key, required in FOCUS_CLASSES.items():
        k1 = int(class_inat["facets"].get(str(key), 0))
        k2 = int(class_pres["facets"].get(str(key), 0))
        if k1 >= CLASS_MIN and k2 >= CLASS_MIN:
            require_class(main_classes["classes"], required)
            if required != "Aves":
                require_class(non_aves_classes["classes"], required)
    for required in ("Plantae", "Animalia", "Fungi"):
        require_class(king_table["classes"], required)

    class_keys = sorted(set(summed_inat) | set(summed_pres), key=lambda k: int(k) if k.isdigit() else 10**18)
    print("year-block class bootstrap", flush=True)
    boot = year_block_class_cis(
        [{k: v for k, v in p["facets"].items() if k} for p in year_class_inat],
        [{k: v for k, v in p["facets"].items() if k} for p in year_class_pres],
        class_keys,
    )
    attach_year_block(main_classes["classes"], boot)
    for row in main_classes["classes"]:
        if row["class_key"] in FOCUS_CLASSES and row["ci_year_block"] is None:
            raise RuntimeError(f"focus class {row['name']} has no year-block interval ({row['n_boot_valid']} valid draws)")

    def country_rows_full(total_map, inat_map, pres_map, ebird_map, aves_map, aves_inat_map, aves_pres_map):
        rows = []
        for iso, iso3, name, sub in COUNTRIES:
            n = total_map[iso]
            k_i, k_p, k_e = inat_map[iso], pres_map[iso], ebird_map[iso]
            k_o = n - k_i - k_p - k_e
            if min(n, k_i, k_p, k_e, k_o) < 0 or aves_map[iso] > n or aves_inat_map[iso] > k_i or aves_pres_map[iso] > k_p:
                raise RuntimeError(f"partition failed for {iso}")
            if n <= 0:
                raise RuntimeError(f"{name} has no primary-window records")
            sh_i = shares_from_counts(k_i, n)
            sh_p = shares_from_counts(k_p, n)
            sh_e = shares_from_counts(k_e, n)
            sh_o = shares_from_counts(k_o, n)
            n_na = n - aves_map[iso]
            k_ina = k_i - aves_inat_map[iso]
            k_pna = k_p - aves_pres_map[iso]
            if min(n_na, k_ina, k_pna) < 0 or k_ina > n_na or k_pna > n_na:
                raise RuntimeError(f"non-Aves partition failed for {iso}")
            if n_na <= 0:
                raise RuntimeError(f"{name} has no non-Aves records")
            sh_ina = shares_from_counts(k_ina, n_na)
            sh_pna = shares_from_counts(k_pna, n_na)
            rows.append({
                "iso2": iso,
                "iso3": iso3,
                "name": name,
                "subregion": sub,
                "n": n,
                "n_inat": k_i,
                "n_preserved": k_p,
                "n_ebird": k_e,
                "n_other": k_o,
                "inat_percent": sh_i["percent"],
                "inat_ci": sh_i["ci"],
                "preserved_percent": sh_p["percent"],
                "preserved_ci": sh_p["ci"],
                "ebird_percent": sh_e["percent"],
                "ebird_ci": sh_e["ci"],
                "other_percent": sh_o["percent"],
                "other_ci": sh_o["ci"],
                "n_non_aves": n_na,
                "n_inat_non_aves": k_ina,
                "n_preserved_non_aves": k_pna,
                "inat_percent_non_aves": sh_ina["percent"],
                "inat_ci_non_aves": sh_ina["ci"],
                "preserved_percent_non_aves": sh_pna["percent"],
                "preserved_ci_non_aves": sh_pna["ci"],
                "preserved_exceeds_inat": k_p > k_i,
            })
        return rows

    countries = country_rows_full(c_total, c_inat, c_pres, c_ebird, c_aves, c_aves_inat, c_aves_pres)
    full_rows = []
    for iso, _iso3, name, _sub in COUNTRIES:
        n = c_full[iso]
        ni, npres, ne = c_full_inat[iso], c_full_pres[iso], c_full_ebird[iso]
        if n <= 0 or ni + npres + ne > n:
            raise RuntimeError(f"2015-2025 partition failed for {name}")
        full_rows.append({"n": n, "n_inat": ni, "n_preserved": npres, "n_ebird": ne, "name": name, "iso2": iso})
    rows_2019 = []
    for iso, _iso3, name, _sub in COUNTRIES:
        n = c_2019[iso]
        ni, npres = c_2019_inat[iso], c_2019_pres[iso]
        if n <= 0 or ni > n or npres > n:
            raise RuntimeError(f"2019-2024 partition failed for {name}")
        rows_2019.append({"n": n, "n_inat": ni, "n_preserved": npres, "iso2": iso, "name": name})

    def build_year_rows():
        rows = []
        for year in range(2015, 2025):
            key = str(year)
            nt = int(year_total["facets"][key])
            ni = int(year_inat["facets"][key])
            npres = int(year_pres["facets"][key])
            ne = int(year_ebird["facets"][key])
            no = nt - ni - npres - ne
            if min(nt, ni, npres, ne, no) < 0:
                raise RuntimeError(f"bad year partition {year}")
            na = int(aves_year["facets"].get(key, 0))
            nia = int(aves_inat_year["facets"].get(key, 0))
            npa = int(aves_pres_year["facets"].get(key, 0))
            n_na = nt - na
            ni_na = ni - nia
            np_na = npres - npa
            if min(n_na, ni_na, np_na) < 0 or ni_na > n_na or np_na > n_na or ne <= 0:
                raise RuntimeError(f"bad non-Aves or eBird year partition {year}")
            sh_i = shares_from_counts(ni, nt)
            sh_p = shares_from_counts(npres, nt)
            sh_e = shares_from_counts(ne, nt)
            sh_o = shares_from_counts(no, nt)
            raw_diff = 100.0 * (ni - npres) / nt
            raw_diff_na = 100.0 * (ni_na - np_na) / n_na
            rows.append({
                "year": year,
                "n": nt,
                "n_inat": ni,
                "n_preserved": npres,
                "n_ebird": ne,
                "n_other": no,
                "n_aves": na,
                "n_inat_aves": nia,
                "n_preserved_aves": npa,
                "n_non_aves": n_na,
                "n_inat_non_aves": ni_na,
                "n_preserved_non_aves": np_na,
                "inat_percent": sh_i["percent"],
                "inat_ci": sh_i["ci"],
                "preserved_percent": sh_p["percent"],
                "preserved_ci": sh_p["ci"],
                "ebird_percent": sh_e["percent"],
                "ebird_ci": sh_e["ci"],
                "other_percent": sh_o["percent"],
                "other_ci": sh_o["ci"],
                "diff_pp": round_point(raw_diff),
                "diff_pp_non_aves": round_point(raw_diff_na),
            })
        if sum(r["n"] for r in rows) != n_total:
            raise RuntimeError("primary annual totals do not match the country total")
        return rows

    years = build_year_rows()
    y2025_key = "2025"
    n_2025 = int(year_full["facets"][y2025_key])
    n_2025_inat = int(year_full_inat["facets"].get(y2025_key, 0))
    n_2025_pres = int(year_full_pres["facets"].get(y2025_key, 0))
    n_2025_ebird = int(year_full_ebird["facets"].get(y2025_key, 0))
    n_2025_other = n_2025 - n_2025_inat - n_2025_pres - n_2025_ebird
    if n_2025_other < 0 or n_2025_ebird != 0:
        raise RuntimeError("2025 slice of the 2015-2025 pull is not a valid eBird-empty partition")
    sh_2025 = shares_from_counts(n_2025_inat, n_2025)
    year_2025 = {
        "year": 2025,
        "n": n_2025,
        "n_inat": n_2025_inat,
        "n_preserved": n_2025_pres,
        "n_ebird": n_2025_ebird,
        "n_other": n_2025_other,
        "inat_percent": sh_2025["percent"],
        "inat_ci": sh_2025["ci"],
    }

    print("cluster bootstraps", flush=True)
    diff_country = pack_diff(*cluster_bootstrap(countries, diff_pp, BOOT_B, SEED_COUNTRY))
    diff_year = pack_diff(*cluster_bootstrap(years, diff_pp, BOOT_B, SEED_YEAR))
    inat_country = pack_diff(*cluster_bootstrap(countries, share_pp("n_inat"), BOOT_B, SEED_COUNTRY))
    inat_year = pack_diff(*cluster_bootstrap(years, share_pp("n_inat"), BOOT_B, SEED_YEAR))
    pres_country = pack_diff(*cluster_bootstrap(countries, share_pp("n_preserved"), BOOT_B, SEED_COUNTRY))
    pres_year = pack_diff(*cluster_bootstrap(years, share_pp("n_preserved"), BOOT_B, SEED_YEAR))
    ebird_country = pack_diff(*cluster_bootstrap(countries, share_pp("n_ebird"), BOOT_B, SEED_COUNTRY))
    ebird_year = pack_diff(*cluster_bootstrap(years, share_pp("n_ebird"), BOOT_B, SEED_YEAR))
    other_country = pack_diff(*cluster_bootstrap(countries, share_pp("n_other"), BOOT_B, SEED_COUNTRY))
    other_year = pack_diff(*cluster_bootstrap(years, share_pp("n_other"), BOOT_B, SEED_YEAR))
    med_point, med_lo, med_hi = cluster_bootstrap(
        countries,
        lambda rows: statistics.median([100.0 * r["n_inat"] / r["n"] for r in rows]),
        BOOT_B,
        SEED_MEDIAN,
    )
    med_value, med_ci = report_interval(med_point, med_lo, med_hi)

    census_diff = 100.0 * (n_inat - n_pres) / n_total
    if abs(diff_country["raw"][0] - census_diff) > 1e-6 or abs(diff_year["raw"][0] - census_diff) > 1e-6:
        raise RuntimeError("bootstrap point estimate disagrees with the census difference")
    share_claim_met = diff_country["excludes_zero_positive"] and diff_year["excludes_zero_positive"]

    full_diff = pack_diff(*cluster_bootstrap(full_rows, diff_pp, BOOT_B, SEED_COUNTRY))
    full_year_rows = []
    for year in range(2015, 2026):
        key = str(year)
        nt = int(year_full["facets"][key])
        ni = int(year_full_inat["facets"].get(key, 0))
        npres = int(year_full_pres["facets"].get(key, 0))
        ne = int(year_full_ebird["facets"].get(key, 0))
        if min(nt, ni, npres, ne) < 0 or ni + npres + ne > nt:
            raise RuntimeError(f"full-window year partition failed for {year}")
        full_year_rows.append({"year": year, "n": nt, "n_inat": ni, "n_preserved": npres, "n_ebird": ne})
    if sum(r["n"] for r in full_year_rows) != n_full:
        raise RuntimeError("2015-2025 year facet does not partition the 2015-2025 total")
    full_diff_year = pack_diff(*cluster_bootstrap(full_year_rows, diff_pp, BOOT_B, SEED_YEAR))
    include_holds = full_diff["excludes_zero_positive"]

    diff_2019_country = pack_diff(*cluster_bootstrap(rows_2019, diff_pp, BOOT_B, SEED_COUNTRY))
    years_2019 = [r for r in years if r["year"] >= 2019]
    if [r["year"] for r in years_2019] != list(range(2019, 2025)):
        raise RuntimeError("2019-2024 year rows missing")
    if sum(r["n"] for r in years_2019) != n_2019 or sum(r["n_inat"] for r in years_2019) != n_2019_inat:
        raise RuntimeError("2019-2024 annual sums do not match the 2019-2024 country query")
    diff_2019_year = pack_diff(*cluster_bootstrap(years_2019, diff_pp, BOOT_B, SEED_YEAR))
    window_2019_holds = diff_2019_country["excludes_zero_positive"] and diff_2019_year["excludes_zero_positive"]

    non_aves_countries = project_counts(countries, "n_non_aves", "n_inat_non_aves", "n_preserved_non_aves")
    non_aves_years = project_counts(years, "n_non_aves", "n_inat_non_aves", "n_preserved_non_aves")
    diff_na_country = pack_diff(*cluster_bootstrap(non_aves_countries, diff_pp, BOOT_B, SEED_COUNTRY))
    diff_na_year = pack_diff(*cluster_bootstrap(non_aves_years, diff_pp, BOOT_B, SEED_YEAR))
    exclude_aves_holds = diff_na_country["excludes_zero_positive"] and diff_na_year["excludes_zero_positive"]

    no_ebird_countries = project_counts(
        [{"n": c["n"] - c["n_ebird"], "n_inat": c["n_inat"], "n_preserved": c["n_preserved"]} for c in countries],
        "n", "n_inat", "n_preserved",
    )
    no_ebird_years = project_counts(
        [{"n": y["n"] - y["n_ebird"], "n_inat": y["n_inat"], "n_preserved": y["n_preserved"]} for y in years],
        "n", "n_inat", "n_preserved",
    )
    diff_ne_country = pack_diff(*cluster_bootstrap(no_ebird_countries, diff_pp, BOOT_B, SEED_COUNTRY))
    diff_ne_year = pack_diff(*cluster_bootstrap(no_ebird_years, diff_pp, BOOT_B, SEED_YEAR))
    inat_ne_country = pack_diff(*cluster_bootstrap(no_ebird_countries, share_pp("n_inat"), BOOT_B, SEED_COUNTRY))
    inat_ne_year = pack_diff(*cluster_bootstrap(no_ebird_years, share_pp("n_inat"), BOOT_B, SEED_YEAR))
    n_no_ebird = n_total - n_ebird
    inat_below_50 = (100.0 * n_inat / n_no_ebird) < 50.0
    exclude_ebird_holds = diff_ne_country["excludes_zero_positive"] and diff_ne_year["excludes_zero_positive"] and inat_below_50

    equal_point, equal_lo, equal_hi = cluster_bootstrap(years, mean_annual_diff, BOOT_B, SEED_EQUAL)
    equal_pack = pack_diff(equal_point, equal_lo, equal_hi)
    equal_holds = equal_pack["excludes_zero_positive"]

    aves_row = require_class(main_classes["classes"], "Aves")
    aves_claim_met = (
        aves_row["raw_log2"] >= LOG2_EFFECT
        and aves_row["raw_katz"][0] > 0
        and aves_row["ci_year_block"] is not None
        and aves_row["n_boot_valid"] == BOOT_B
        and aves_row["raw_log2"] >= LOG2_EFFECT
        and boot[str(AVES)]["lo"] > 0
    )
    if aves_claim_met and not (aves_row["ci_year_block"][0] > 0 and aves_row["ci_katz"][0] > 0):
        raise RuntimeError("Aves display intervals do not match the raw decision")

    c_rate_inat = main_classes["n_inat_classified"] / n_inat
    c_rate_pres = main_classes["n_preserved_classified"] / n_pres
    denom_shift = math.log(c_rate_inat / c_rate_pres) / math.log(2.0)
    aves_shift_est = aves_row["raw_log2"] + denom_shift
    aves_shift_lo = aves_row["raw_katz"][0] + denom_shift
    aves_shift_hi = aves_row["raw_katz"][1] + denom_shift
    aves_shift_value, aves_shift_ci = report_fc(aves_shift_est, aves_shift_lo, aves_shift_hi)
    shift_value = round_point(denom_shift)
    denom_holds = aves_shift_est >= LOG2_EFFECT and aves_shift_lo > 0

    mag = require_class(main_classes["classes"], "Magnoliopsida")
    lil = require_class(main_classes["classes"], "Liliopsida")
    poly = require_class(non_aves_classes["classes"], "Polypodiopsida")
    ins = require_class(non_aves_classes["classes"], "Insecta")
    mag_na = require_class(non_aves_classes["classes"], "Magnoliopsida")
    lil_na = require_class(non_aves_classes["classes"], "Liliopsida")
    flower_holds = (
        mag_na["raw_log2"] <= -LOG2_EFFECT
        and mag_na["raw_katz"][1] < 0
        and lil_na["raw_log2"] <= -LOG2_EFFECT
        and lil_na["raw_katz"][1] < 0
    )
    non_aves_by_name = {row["name"]: row for row in non_aves_classes["classes"]}
    lost_twofold = []
    for row in main_classes["classes"]:
        if row["class_key"] == AVES:
            continue
        if row["direction"] not in ("over_represented_in_inat", "under_represented_in_inat"):
            continue
        other = non_aves_by_name.get(row["name"])
        if other is None or other["direction"] != row["direction"]:
            lost_twofold.append(row["name"])

    n_tested = len(main_classes["classes"])
    z_bonf = statistics.NormalDist().inv_cdf(1 - (0.05 / n_tested) / 2)
    n_bonf_fail = 0
    for row in main_classes["classes"]:
        if row["direction"] not in ("over_represented_in_inat", "under_represented_in_inat"):
            continue
        _est, lo, hi = log2fc_ci(
            row["n_inat"], main_classes["n_inat_classified"],
            row["n_preserved"], main_classes["n_preserved_classified"],
            z=z_bonf,
        )
        if row["direction"] == "over_represented_in_inat" and not (lo > 0):
            n_bonf_fail += 1
        if row["direction"] == "under_represented_in_inat" and not (hi < 0):
            n_bonf_fail += 1
    z_bonf_r = float(f"{z_bonf:.3f}")

    over_rows = [row for row in main_classes["classes"] if row["direction"] == "over_represented_in_inat"]
    under_rows = [row for row in main_classes["classes"] if row["direction"] == "under_represented_in_inat"]
    if not over_rows or not under_rows:
        raise RuntimeError("exploratory twofold scan found no over- or under-represented class")
    most_over = max(over_rows, key=lambda row: row["raw_log2"])
    most_under = min(under_rows, key=lambda row: row["raw_log2"])
    n_over_year = sum(1 for row in over_rows if row["year_block_twofold"] and row["ci_year_block"][0] > 0)
    n_under_year = sum(1 for row in under_rows if row["year_block_twofold"] and row["ci_year_block"][1] < 0)

    plant = kingdom_record(king_table, "Plantae")
    animal = kingdom_record(king_table, "Animalia")
    fungi = kingdom_record(king_table, "Fungi")
    if n_inat_aves > animal["n_inat"] or n_pres_aves > animal["n_preserved"]:
        raise RuntimeError("Aves counts are not nested in Animalia")
    n1_ex = plant["n_inat_classified"] - n_inat_aves
    n2_ex = plant["n_preserved_classified"] - n_pres_aves
    pest, plo, phi = log2fc_ci(plant["n_inat"], n1_ex, plant["n_preserved"], n2_ex)
    plant_value, plant_ci = report_fc(pest, plo, phi)
    plantae_excluding_aves = {
        "log2_fold_change": plant_value,
        "ci": plant_ci,
        "n_inat": plant["n_inat"],
        "n_preserved": plant["n_preserved"],
        "n_inat_denominator": n1_ex,
        "n_preserved_denominator": n2_ex,
    }

    sh_inat = shares_from_counts(n_inat, n_total)
    sh_pres = shares_from_counts(n_pres, n_total)
    sh_ebird = shares_from_counts(n_ebird, n_total)
    sh_other = shares_from_counts(n_other, n_total)
    if sh_inat["percent"] != inat_year["value"] and abs(100.0 * n_inat / n_total - inat_year["raw"][0]) > 1e-6:
        raise RuntimeError("iNaturalist share point estimates diverged")
    diff_wilson_p, diff_wilson_lo, diff_wilson_hi = multinomial_diff_ci(n_inat, n_pres, n_total)
    diff_wilson = pack_diff(100.0 * diff_wilson_p, 100.0 * diff_wilson_lo, 100.0 * diff_wilson_hi)
    # The displayed point estimate of the difference is the census value, rounded once.
    diff_display = pack_diff(census_diff, diff_year["raw"][1], diff_year["raw"][2])
    if diff_display["value"] != diff_year["value"]:
        diff_year = pack_diff(census_diff, diff_year["raw"][1], diff_year["raw"][2])

    n_gt = sum(1 for c in countries if c["n_inat"] > c["n_preserved"])
    prop_gt = shares_from_counts(n_gt, len(countries))
    n_majority = sum(1 for c in countries if c["n_inat"] / c["n"] > 0.5)
    hi_c = max(countries, key=lambda c: (c["n_inat"] / c["n"], c["iso2"]))
    lo_c = min(countries, key=lambda c: (c["n_inat"] / c["n"], c["iso2"]))
    years_preserved_ahead = [y["year"] for y in years if y["n_preserved"] > y["n_inat"]]
    years_inat_ahead = [y["year"] for y in years if y["n_inat"] > y["n_preserved"]]
    top_other = [
        {"name": c["name"], "iso2": c["iso2"], "other_percent": c["other_percent"], "n": c["n"]}
        for c in sorted(countries, key=lambda c: (-c["other_percent"], c["iso2"]))[:4]
    ]
    smallest_non_aves = min(countries, key=lambda c: (c["n_non_aves"], c["iso2"]))
    sh_full_inat = shares_from_counts(n_full_inat, n_full)
    sh_full_pres = shares_from_counts(n_full_pres, n_full)
    sh_2019_inat = shares_from_counts(n_2019_inat, n_2019)
    sh_2019_pres = shares_from_counts(n_2019_pres, n_2019)
    n_non = n_total - n_aves
    n_inat_non = n_inat - n_inat_aves
    n_pres_non = n_pres - n_pres_aves
    sh_inat_non = shares_from_counts(n_inat_non, n_non)
    sh_pres_non = shares_from_counts(n_pres_non, n_non)
    sh_inat_no_ebird = shares_from_counts(n_inat, n_no_ebird)
    sh_pres_no_ebird = shares_from_counts(n_pres, n_no_ebird)
    inat_2025_fraction = shares_from_counts(n_2025_inat, n_full_inat)

    aves_share_inat = float(f"{(100.0 * aves_row['n_inat'] / main_classes['n_inat_classified']):.3f}")
    aves_share_pres = float(f"{(100.0 * aves_row['n_preserved'] / main_classes['n_preserved_classified']):.3f}")

    focus_rows = []
    for key, name in FOCUS_CLASSES.items():
        hits = [row for row in main_classes["classes"] if row["class_key"] == key]
        if not hits:
            focus_rows.append({
                "class_key": key,
                "name": name,
                "n_inat": int(class_inat["facets"].get(str(key), 0)),
                "n_preserved": int(class_pres["facets"].get(str(key), 0)),
                "log2_fold_change": None,
                "ci_katz": None,
                "ci_year_block": None,
                "direction": "not_tested",
                "n_boot_valid": 0,
                "tested": False,
            })
            continue
        row = hits[0]
        if row["name"] != name:
            raise RuntimeError(f"{name} classKey {key} resolved as {row['name']}")
        if row["ci_year_block"] is None:
            raise RuntimeError(f"focus class {name} has no year-block interval ({row['n_boot_valid']} valid draws)")
        published = {k: v for k, v in row.items() if k not in ("raw_log2", "raw_katz")}
        published["tested"] = True
        focus_rows.append(published)

    published_classes = []
    for row in main_classes["classes"]:
        published_classes.append({k: v for k, v in row.items() if k not in ("raw_log2", "raw_katz")})
    published_sparse = main_classes["sparse"]

    def public_extreme(row: dict) -> dict:
        return {k: v for k, v in row.items() if k not in ("raw_log2", "raw_katz")}

    ebird_above_50 = ebird_year["raw"][1] > 50.0
    if share_claim_met and aves_claim_met and equal_holds:
        confidence = 0.6
        confidence_rationale = (
            "Both confirmatory claims meet their cluster-interval rules on a full count of this GBIF slice, "
            "and the equal-year mean is positive as well. Confidence stays at 0.6 because the intervals still "
            "do not deduplicate checklists or observers, the specimen baseline is not true composition, "
            "and the revision pre-registration was written after an unregistered first look at the 2015-2025 counts."
        )
    elif share_claim_met and aves_claim_met:
        confidence = 0.55
        confidence_rationale = (
            "The record-weighted share claim and the Aves claim meet the pre-registered cluster rules. "
            "Confidence is 0.55 rather than higher because the equal-year sensitivity does not, "
            "checklist and species-country-year dependence is still inside the clusters, "
            "and this pre-registration was written after the first submission had already seen the index."
        )
    else:
        confidence = 0.4
        confidence_rationale = (
            "At least one confirmatory claim misses its pre-registered interval rule. "
            "The census shares are still reported. They are not, under the decision rule, a robust excess."
        )

    primary_times = [s["retrieved_at"] for s in sources if "2015-2024" in s["name"] or "event year 20" in s["name"]]
    full_times = [s["retrieved_at"] for s in sources if "2015-2025" in s["name"]]
    provenance = gbif.provenance()
    provenance["primary_first_retrieved"] = min(primary_times)
    provenance["primary_last_retrieved"] = max(primary_times)
    provenance["full_first_retrieved"] = min(full_times)
    provenance["full_last_retrieved"] = max(full_times)

    cluster_method = (
        "Point estimate is the census of this GBIF filter. "
        "ci is the year-block bootstrap 95% interval (5000 resamples of event years, seed 43, "
        "indexes int((4999)*0.025) and int((4999)*0.975)). "
        "ci_country_cluster uses the same design on the 26 countries (seed 42). "
        "ci_wilson assumes independent records and is not the decision interval."
    )
    key_findings = [
        finding(
            "inat_minus_preserved",
            "iNaturalist share minus preserved-specimen share, event years 2015-2024, in percentage points",
            diff_year["value"],
            "percentage points",
            diff_year["ci"],
            n_total,
            cluster_method + " The share claim uses this year-block interval and ci_country_cluster together.",
            ci_country_cluster=diff_country["ci"],
            ci_wilson=diff_wilson["ci"],
            decision_met=share_claim_met,
        ),
        finding(
            "inat_share",
            "Record-weighted iNaturalist share of 2015-2024 GBIF occurrences in the 26 Latin American and Caribbean countries",
            sh_inat["percent"],
            "percent",
            inat_year["ci"],
            n_total,
            cluster_method,
            ci_country_cluster=inat_country["ci"],
            ci_wilson=sh_inat["ci"],
        ),
        finding(
            "preserved_share",
            "Record-weighted preserved-specimen share of 2015-2024 GBIF occurrences in the same countries",
            sh_pres["percent"],
            "percent",
            pres_year["ci"],
            n_total,
            cluster_method,
            ci_country_cluster=pres_country["ci"],
            ci_wilson=sh_pres["ci"],
        ),
        finding(
            "ebird_share",
            "Record-weighted eBird share of 2015-2024 GBIF occurrences in the same countries",
            sh_ebird["percent"],
            "percent",
            ebird_year["ci"],
            n_total,
            cluster_method,
            ci_country_cluster=ebird_country["ci"],
            ci_wilson=sh_ebird["ci"],
        ),
        finding(
            "other_share",
            "Record-weighted share of 2015-2024 GBIF occurrences that are neither iNaturalist, nor preserved specimens, nor eBird",
            sh_other["percent"],
            "percent",
            other_year["ci"],
            n_total,
            cluster_method,
            ci_country_cluster=other_country["ci"],
            ci_wilson=sh_other["ci"],
        ),
        finding(
            "median_country_inat_share",
            "Unweighted median across the 26 countries of the iNaturalist share of 2015-2024 GBIF occurrences",
            med_value,
            "percent",
            med_ci,
            len(countries),
            "Percentile bootstrap of countries, 5000 resamples, seed 46",
        ),
        finding(
            "highest_country_inat_share",
            f"Highest country iNaturalist share of 2015-2024 GBIF occurrences ({hi_c['name']})",
            hi_c["inat_percent"],
            "percent",
            hi_c["inat_ci"],
            hi_c["n"],
            "Wilson score 95% CI for the selected country's index share; not adjusted for searching 26 countries",
            claim_country=hi_c["name"],
        ),
        finding(
            "lowest_country_inat_share",
            f"Lowest country iNaturalist share of 2015-2024 GBIF occurrences ({lo_c['name']})",
            lo_c["inat_percent"],
            "percent",
            lo_c["inat_ci"],
            lo_c["n"],
            "Wilson score 95% CI for the selected country's index share; not adjusted for searching 26 countries",
            claim_country=lo_c["name"],
        ),
        finding(
            "countries_inat_exceeds_preserved",
            "Percent of the 26 countries in which the 2015-2024 iNaturalist count exceeds the preserved-specimen count",
            prop_gt["percent"],
            "percent",
            prop_gt["ci"],
            len(countries),
            "Wilson score 95% CI treating the 26 countries as the trials. They are a census of the project list.",
            k=n_gt,
        ),
        finding(
            "aves_log2fc",
            "Aves log2 fold-change of class share in iNaturalist versus preserved specimens, event years 2015-2024",
            aves_row["log2_fold_change"],
            "log2 fold-change",
            aves_row["ci_year_block"],
            main_classes["n_inat_classified"] + main_classes["n_preserved_classified"],
            "ci is the year-block bootstrap 95% interval (seed 44). ci_katz is the Katz interval. Both must lie above 0, and the point must be at least 1, for the Aves claim.",
            ci_katz=aves_row["ci_katz"],
            n_inat=aves_row["n_inat"],
            n_preserved=aves_row["n_preserved"],
            n_boot_valid=aves_row["n_boot_valid"],
            decision_met=aves_claim_met,
        ),
    ]

    sensitivity = [
        {
            "what": "Include incomplete event year 2025",
            "criterion": (
                "Holds if the country-cluster 95% interval of (iNaturalist percent minus preserved-specimen percent) "
                "on 2015-2025 excludes 0 and is positive. The year-block interval is reported and does not determine holds."
            ),
            "holds": include_holds,
            "result": (
                f"iNaturalist share {sh_full_inat['percent']}% (Wilson 95% CI {sh_full_inat['ci'][0]}–{sh_full_inat['ci'][1]}, n={n_full}); "
                f"preserved-specimen share {sh_full_pres['percent']}%; "
                f"difference {full_diff['value']} percentage points "
                f"(country-cluster 95% CI {full_diff['ci'][0]}–{full_diff['ci'][1]}; "
                f"year-block 95% CI {full_diff_year['ci'][0]}–{full_diff_year['ci'][1]}). "
                f"Event year 2025 has {n_2025} records and eBird count {n_2025_ebird}."
            ),
        },
        {
            "what": "Alternative window, event years 2019-2024",
            "criterion": "Holds if both the country-cluster and the year-block 95% intervals of the difference exclude 0 and are positive.",
            "holds": window_2019_holds,
            "result": (
                f"iNaturalist share {sh_2019_inat['percent']}% (Wilson 95% CI {sh_2019_inat['ci'][0]}–{sh_2019_inat['ci'][1]}, n={n_2019}); "
                f"preserved-specimen share {sh_2019_pres['percent']}%; "
                f"difference {diff_2019_country['value']} percentage points "
                f"(country-cluster 95% CI {diff_2019_country['ci'][0]}–{diff_2019_country['ci'][1]}; "
                f"year-block 95% CI {diff_2019_year['ci'][0]}–{diff_2019_year['ci'][1]})."
            ),
        },
        {
            "what": "Exclude Aves (taxonKey 212) from share numerators and denominators",
            "criterion": "Holds if both the country-cluster and the year-block 95% intervals of the non-Aves difference exclude 0 and are positive.",
            "holds": exclude_aves_holds,
            "result": (
                f"iNaturalist share of non-Aves records {sh_inat_non['percent']}% "
                f"(Wilson 95% CI {sh_inat_non['ci'][0]}–{sh_inat_non['ci'][1]}, n={n_non}); "
                f"preserved-specimen share {sh_pres_non['percent']}%; "
                f"difference {diff_na_country['value']} percentage points "
                f"(country-cluster 95% CI {diff_na_country['ci'][0]}–{diff_na_country['ci'][1]}; "
                f"year-block 95% CI {diff_na_year['ci'][0]}–{diff_na_year['ci'][1]})."
            ),
        },
        {
            "what": "Exclude the eBird Observation Dataset from the denominator",
            "criterion": (
                "Holds if both cluster intervals of the difference exclude 0 and are positive and the iNaturalist share "
                "of the remaining records is below 50%."
            ),
            "holds": exclude_ebird_holds,
            "result": (
                f"iNaturalist share of non-eBird records {sh_inat_no_ebird['percent']}% "
                f"(Wilson 95% CI {sh_inat_no_ebird['ci'][0]}–{sh_inat_no_ebird['ci'][1]}, n={n_no_ebird}); "
                f"preserved-specimen share {sh_pres_no_ebird['percent']}%; "
                f"difference {diff_ne_country['value']} percentage points "
                f"(country-cluster 95% CI {diff_ne_country['ci'][0]}–{diff_ne_country['ci'][1]}; "
                f"year-block 95% CI {diff_ne_year['ci'][0]}–{diff_ne_year['ci'][1]}). "
                f"iNaturalist below 50%: {inat_below_50}."
            ),
        },
        {
            "what": "Class proportions using all records instead of class-assigned records as the denominator",
            "criterion": "Holds if the shifted Aves log2 fold-change remains at least 1 and its shifted Katz interval remains above 0.",
            "holds": denom_holds,
            "result": (
                f"Every log2 fold-change shifts by {shift_value}. "
                f"Shifted Aves estimate {aves_shift_value} (Katz 95% CI {aves_shift_ci[0]}–{aves_shift_ci[1]}). "
                f"Unclassified records: iNaturalist {n_inat - main_classes['n_inat_classified']}, "
                f"preserved specimens {n_pres - main_classes['n_preserved_classified']}."
            ),
        },
        {
            "what": "Exclude Aves from class-proportion denominators and recompute Magnoliopsida and Liliopsida",
            "criterion": (
                "Holds only if both Magnoliopsida and Liliopsida still have log2 fold-change <= -1 and a Katz interval entirely below 0. "
                "Otherwise the flowering-plant twofold statement is not defended."
            ),
            "holds": flower_holds,
            "result": (
                f"Magnoliopsida moves from {mag['log2_fold_change']} to {mag_na['log2_fold_change']} "
                f"(Katz 95% CI {mag_na['ci_katz'][0]}–{mag_na['ci_katz'][1]}). "
                f"Liliopsida moves from {lil['log2_fold_change']} to {lil_na['log2_fold_change']} "
                f"(Katz 95% CI {lil_na['ci_katz'][0]}–{lil_na['ci_katz'][1]})."
            ),
        },
        {
            "what": "Equal-year weight: unweighted mean of annual (iNaturalist percent minus preserved-specimen percent), 2015-2024",
            "criterion": "Holds if the year-bootstrap 95% interval of that mean excludes 0 and is positive. This estimand is not the record-weighted primary metric.",
            "holds": equal_holds,
            "result": (
                f"Unweighted mean {equal_pack['value']} percentage points "
                f"(95% CI {equal_pack['ci'][0]}–{equal_pack['ci'][1]}; seed 45; n=10 years)."
            ),
        },
    ]

    decisions = {
        "share_claim_met": share_claim_met,
        "aves_claim_met": aves_claim_met,
        "country_interval_positive": diff_country["excludes_zero_positive"],
        "year_interval_positive": diff_year["excludes_zero_positive"],
        "ebird_year_block_above_50": ebird_above_50,
        "years_preserved_ahead": years_preserved_ahead,
        "years_inat_ahead": years_inat_ahead,
        "n_years_inat_ahead": len(years_inat_ahead),
        "n_years_preserved_ahead": len(years_preserved_ahead),
    }
    sensitivity_detail = {
        "n_classes_tested": n_tested,
        "bonferroni_z": z_bonf_r,
        "n_bonferroni_effect_fail": n_bonf_fail,
        "n_over_katz": len(over_rows),
        "n_under_katz": len(under_rows),
        "n_over_year": n_over_year,
        "n_under_year": n_under_year,
        "most_over": public_extreme(most_over),
        "most_under": public_extreme(most_under),
        "top_other_countries": top_other,
        "smallest_non_aves_country": {
            "name": smallest_non_aves["name"],
            "iso2": smallest_non_aves["iso2"],
            "n_non_aves": smallest_non_aves["n_non_aves"],
            "inat_percent_non_aves": smallest_non_aves["inat_percent_non_aves"],
        },
        "crocodylia_n_inat": sparse_count(published_sparse, "Crocodylia", "n_inat"),
        "crocodylia_n_preserved": sparse_count(published_sparse, "Crocodylia", "n_preserved"),
        "bacillariophyceae_n_inat": sparse_count(published_sparse, "Bacillariophyceae", "n_inat"),
        "bacillariophyceae_n_preserved": sparse_count(published_sparse, "Bacillariophyceae", "n_preserved"),
        "include_2025": {
            "holds": include_holds,
            "inat_percent": sh_full_inat["percent"],
            "inat_ci_wilson": sh_full_inat["ci"],
            "preserved_percent": sh_full_pres["percent"],
            "preserved_ci_wilson": sh_full_pres["ci"],
            "n": n_full,
            "diff_pp": full_diff["value"],
            "diff_country_ci": full_diff["ci"],
            "diff_year_ci": full_diff_year["ci"],
            "country_positive": full_diff["excludes_zero_positive"],
            "year_2025": year_2025,
            "inat_fraction_of_window_percent": inat_2025_fraction["percent"],
            "inat_fraction_ci": inat_2025_fraction["ci"],
            "inat_fraction_n": n_full_inat,
        },
        "window_2019_2024": {
            "holds": window_2019_holds,
            "inat_percent": sh_2019_inat["percent"],
            "inat_ci_wilson": sh_2019_inat["ci"],
            "preserved_percent": sh_2019_pres["percent"],
            "preserved_ci_wilson": sh_2019_pres["ci"],
            "n": n_2019,
            "diff_pp": diff_2019_year["value"],
            "diff_country_ci": diff_2019_country["ci"],
            "diff_year_ci": diff_2019_year["ci"],
        },
        "exclude_aves": {
            "holds": exclude_aves_holds,
            "inat_percent": sh_inat_non["percent"],
            "inat_ci_wilson": sh_inat_non["ci"],
            "preserved_percent": sh_pres_non["percent"],
            "preserved_ci_wilson": sh_pres_non["ci"],
            "n": n_non,
            "diff_pp": diff_na_year["value"],
            "diff_country_ci": diff_na_country["ci"],
            "diff_year_ci": diff_na_year["ci"],
        },
        "exclude_ebird": {
            "holds": exclude_ebird_holds,
            "inat_percent": sh_inat_no_ebird["percent"],
            "inat_ci_wilson": sh_inat_no_ebird["ci"],
            "inat_year_ci": inat_ne_year["ci"],
            "inat_country_ci": inat_ne_country["ci"],
            "preserved_percent": sh_pres_no_ebird["percent"],
            "preserved_ci_wilson": sh_pres_no_ebird["ci"],
            "n": n_no_ebird,
            "diff_pp": diff_ne_year["value"],
            "diff_country_ci": diff_ne_country["ci"],
            "diff_year_ci": diff_ne_year["ci"],
            "inat_below_50": inat_below_50,
        },
        "denominator_shift": {
            "holds": denom_holds,
            "shift": shift_value,
            "aves_log2": aves_shift_value,
            "aves_ci": aves_shift_ci,
            "inat_unclassified": n_inat - main_classes["n_inat_classified"],
            "preserved_unclassified": n_pres - main_classes["n_preserved_classified"],
        },
        "flowering_plants": {
            "holds": flower_holds,
            "magnoliopsida_main": mag["log2_fold_change"],
            "magnoliopsida_non_aves": mag_na["log2_fold_change"],
            "magnoliopsida_non_aves_ci": mag_na["ci_katz"],
            "liliopsida_main": lil["log2_fold_change"],
            "liliopsida_non_aves": lil_na["log2_fold_change"],
            "liliopsida_non_aves_ci": lil_na["ci_katz"],
            "polypodiopsida_non_aves": poly["log2_fold_change"],
            "polypodiopsida_non_aves_ci": poly["ci_katz"],
            "insecta_non_aves": ins["log2_fold_change"],
            "insecta_non_aves_ci": ins["ci_katz"],
        },
        "classes_losing_twofold_excluding_aves": ", ".join(lost_twofold) if lost_twofold else "",
        "equal_year": {"holds": equal_holds, "value": equal_pack["value"], "ci": equal_pack["ci"]},
        "elasmobranchii": next(
            (
                {k: v for k, v in row.items() if k not in ("raw_log2", "raw_katz")}
                for row in main_classes["classes"]
                if row["name"] == "Elasmobranchii"
            ),
            None,
        ),
        "kingdom_plantae": {k: v for k, v in plant.items() if k not in ("raw_log2", "raw_katz")},
        "kingdom_animalia": {k: v for k, v in animal.items() if k not in ("raw_log2", "raw_katz")},
        "kingdom_fungi": {k: v for k, v in fungi.items() if k not in ("raw_log2", "raw_katz")},
        "plantae_excluding_aves": plantae_excluding_aves,
    }

    # Country and year point estimates shown in the findings use one rounding of the census share.
    # Cluster intervals keep their own rounding. Re-pack share intervals around the census point if needed.
    def align_share(pack, census_percent_raw):
        shown = pack_diff(census_percent_raw, pack["raw"][1], pack["raw"][2])
        return shown

    inat_year = align_share(inat_year, 100.0 * n_inat / n_total)
    pres_year = align_share(pres_year, 100.0 * n_pres / n_total)
    ebird_year = align_share(ebird_year, 100.0 * n_ebird / n_total)
    other_year = align_share(other_year, 100.0 * n_other / n_total)
    for label, shown, pack in (
        ("inat", sh_inat["percent"], inat_year),
        ("preserved", sh_pres["percent"], pres_year),
        ("ebird", sh_ebird["percent"], ebird_year),
        ("other", sh_other["percent"], other_year),
    ):
        if shown != pack["value"]:
            raise RuntimeError(f"{label} census rounding {shown} != cluster-interval point {pack['value']}")
        if not (pack["ci"][0] <= shown <= pack["ci"][1]):
            raise RuntimeError(f"{label} point {shown} outside year-block CI {pack['ci']}")
    key_findings[1]["value"] = sh_inat["percent"]
    key_findings[1]["ci"] = inat_year["ci"]
    key_findings[2]["value"] = sh_pres["percent"]
    key_findings[2]["ci"] = pres_year["ci"]
    key_findings[3]["value"] = sh_ebird["percent"]
    key_findings[3]["ci"] = ebird_year["ci"]
    key_findings[4]["value"] = sh_other["percent"]
    key_findings[4]["ci"] = other_year["ci"]
    key_findings[0]["value"] = diff_year["value"]
    key_findings[0]["ci"] = diff_year["ci"]
    headline = {
        "inat_percent": sh_inat["percent"],
        "preserved_percent": sh_pres["percent"],
        "ebird_percent": sh_ebird["percent"],
        "diff_pp": diff_year["value"],
        "diff_year_ci": diff_year["ci"],
    }
    figures = build_figures(out, countries, focus_rows, years, headline, year_2025)

    parameters = {
        "year_min": 2015,
        "year_max": 2024,
        "year_primary": YEAR_PRIMARY,
        "year_full": YEAR_FULL,
        "year_2019": YEAR_2019,
        "n_countries": len(ISO2),
        "n_primary_years": 10,
        "n_class_year_queries": 20,
        "class_min_count": CLASS_MIN,
        "log2_effect_threshold": LOG2_EFFECT,
        "majority_percent": 50,
        "bootstrap_replicates": BOOT_B,
        "seed_country": SEED_COUNTRY,
        "seed_year": SEED_YEAR,
        "seed_class": SEED_CLASS,
        "seed_equal": SEED_EQUAL,
        "seed_median": SEED_MEDIAN,
        "ci_level": 95,
        "inat_dataset_key": INAT_KEY,
        "ebird_dataset_key": EBIRD_KEY,
        "aves_taxon_key": AVES,
    }
    counts = {
        "total": n_total,
        "inat": n_inat,
        "preserved": n_pres,
        "ebird": n_ebird,
        "other": n_other,
        "inat_and_preserved": n_inat_pres,
        "ebird_and_preserved": n_ebird_pres,
        "aves": n_aves,
        "inat_aves": n_inat_aves,
        "preserved_aves": n_pres_aves,
        "ebird_aves": n_ebird,
        "countries_inat_majority": n_majority,
        "countries_inat_exceeds_preserved": n_gt,
    }
    limitations = [
        "GBIF occurrence records follow roads, cities, protected areas, and the post-2015 growth of iNaturalist and eBird. Shares are not a spatial effort model.",
        "eBird contributes one GBIF row per species per checklist, so its share of records overstates its share of sites or species. Country-cluster and year-block intervals do not deduplicate checklists.",
        "The preserved-specimen baseline is restricted to event years 2015-2024 and is itself biased toward groups museums digitise. It is not true regional composition.",
        "Wilson and Katz intervals treat records as independent and are not the decision intervals. The decision intervals reweight countries or years; dependence inside a country-year remains.",
        "The revision pre-registration was written after an unregistered first submission had already counted the 2015-2025 index. It locks this revision; it does not retroactively pre-register the first draft.",
        "The 2015-2025 sensitivity and the 2015-2024 primary filter were retrieved at different times, so they are not one snapshot and are not a subtraction.",
        "iNaturalist coverage is the research-grade dataset only. Undated records are outside the year filter. Records without coordinates are kept. Cultivated or captive observations are not filtered.",
        (
            "GBIF class concepts split flowering plants into Magnoliopsida and Liliopsida and treat Squamata as a class. "
            "Insecta is not split to order. "
            + (
                f"classKey 204 (Actinopterygii) has {next(r['n_inat'] for r in focus_rows if r['class_key']==204)} iNaturalist records "
                f"and {next(r['n_preserved'] for r in focus_rows if r['class_key']==204)} preserved specimens in this filter, "
                "so the pre-registered fish class is not fold-change tested. The GBIF backbone still contains that class, "
                "but these occurrence rows are not assigned to it."
            )
        ),
        (
            f"Classes with fewer than {CLASS_MIN} records on either side were not fold-change tested. "
            f"Crocodylia has {sensitivity_detail['crocodylia_n_inat']} iNaturalist records and "
            f"{sensitivity_detail['crocodylia_n_preserved']} preserved specimens. "
            f"Bacillariophyceae has {sensitivity_detail['bacillariophyceae_n_inat']} and "
            f"{sensitivity_detail['bacillariophyceae_n_preserved']}."
        ),
        (
            f"Event year 2025 in the sensitivity pull has eBird count {n_2025_ebird} and {n_2025} records. "
            f"Including it raises the iNaturalist share from {sh_inat['percent']}% (2015-2024) to {sh_full_inat['percent']}% (2015-2025)."
        ),
    ]

    result = {
        "slug": "citizen-science-share",
        "question": (
            "For each of 26 Latin American and Caribbean countries, what share of GBIF occurrence "
            "records with event years 2015-2024 comes from iNaturalist research-grade observations "
            "versus preserved specimens and other sources, and which classes are over- or "
            "under-represented in iNaturalist relative to preserved specimens?"
        ),
        "status": "completed",
        "key_findings": key_findings,
        "data": {
            "sources": sources,
            "n_records_analysed": n_total,
            "datasets": [
                {
                    "key": ds["key"],
                    "title": ds.get("title"),
                    "doi": ds.get("doi"),
                    # render_brief() reads doi_display off this projection, so dropping it here made the
                    # script crash on any clean re-run. Orchestrator repair: rendering only, no number
                    # in result.json changes.
                    "doi_display": ds.get("doi_display") or doi_display(ds.get("doi")),
                    "n_records": ds["n_records"],
                }
                for ds in datasets
            ],
            "provenance": provenance,
        },
        "sensitivity": sensitivity,
        "limitations": limitations,
        "confidence": confidence,
        "confidence_rationale": confidence_rationale,
        "figures": figures,
        "countries": list(ISO2),
        "related_work": RELATED_WORK,
        "preregistered": True,
        "runtime_s": round(time.perf_counter() - t0, 3),
        "model": "grok-4.7",
        "parameters": parameters,
        "counts": counts,
        "decisions": decisions,
        "by_country": countries,
        "by_class": published_classes,
        "by_year": years,
        "focus_class_rows": focus_rows,
        "class_main": {
            "n_inat_classified": main_classes["n_inat_classified"],
            "n_preserved_classified": main_classes["n_preserved_classified"],
            "aves_share_of_inat_classified_percent": aves_share_inat,
            "aves_share_of_preserved_classified_percent": aves_share_pres,
            "sparse_classes": published_sparse,
        },
        "sensitivity_detail": sensitivity_detail,
        "inat_title": inat_meta["title"],
        "ebird_title": ebird_meta["title"],
        "inat_doi_display": doi_display(inat_meta.get("doi")),
        "ebird_doi_display": doi_display(ebird_meta.get("doi")),
    }
    result["capsule"] = capsule(prereg_path=str(out / "prereg.json"))
    # runtime includes figure drawing but not the final write; keep the value already stored.
    payload = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False)
    loaded = json.loads(payload)
    brief = render_brief(loaded)
    required_headers = [
        "## Question",
        "## Why it matters for Latin America",
        "## Pre-registered hypothesis",
        "## Data",
        "## Method",
        "## Results",
        "## Sensitivity",
        "## Limitations",
        "## Related work",
        "## What would change our mind",
        "## Next steps",
        "## Revision notes",
    ]
    missing = [h for h in required_headers if h not in brief]
    if missing:
        raise RuntimeError(f"brief missing sections: {missing}")
    # The guard forbids the retired wording as a *claim*, but the limitations section has to be able to
    # quote it while explaining that it was withdrawn. Quoted mentions are therefore exempt; any bare use
    # still fails. Without this the brief could not describe its own correction and crashed on re-run.
    def _bare_uses(text):
        low = text.lower()
        for quoted in ('\\"pre-specified\\"', '"pre-specified"', "'pre-specified'",
                       "\u201cpre-specified\u201d", "`pre-specified`"):
            low = low.replace(quoted.lower(), "")
        return "pre-specified" in low

    if _bare_uses(brief) or _bare_uses(payload):
        raise RuntimeError("retired 'pre-specified' wording is still present outside a quotation")
    (out / "result.json").write_text(payload + "\n")
    (out / "brief.md").write_text(brief)
    errors = validate_result(out / "result.json")
    if errors:
        raise SystemExit("validator errors:\n" + "\n".join(errors))
    print(
        f"OK status=completed share_met={share_claim_met} aves_met={aves_claim_met} "
        f"diff={diff_year['value']} year_ci={diff_year['ci']} country_ci={diff_country['ci']} "
        f"equal_holds={equal_holds} flower_holds={flower_holds} confidence={confidence}"
    )
    print(f"runtime_s={result['runtime_s']} inat={sh_inat['percent']} pres={sh_pres['percent']} ebird={sh_ebird['percent']}")


if __name__ == "__main__":
    main()
