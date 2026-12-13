#!/usr/bin/env python3
"""First GBIF years and the georeferenced envelope rate of Lissachatina fulica.

Re-run from the repo root:
  .venv/bin/python briefs/giant-african-snail-spread/analysis.py --out briefs/giant-african-snail-spread
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
import unicodedata
import urllib.parse
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull, QhullError
from scipy.stats import norm

sys.path.insert(0, "lib")
from latam import CACHE, plot  # noqa: E402
from latam.brief import validate_result  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.gbif import GBIF  # noqa: E402
from latam.openalex import MAILTO, search_works, verify_citations, work_by_doi  # noqa: E402
from latam.regions import NAME  # noqa: E402
from biotech.stats import block_bootstrap_slope  # noqa: E402

TAXON_KEY = 8790531
SYNONYM_KEY = 10928934  # Achatina fulica -> accepted Lissachatina fulica
ORDER_STYLO = 1456  # Stylommatophora
CLASS_GASTRO = 225  # Gastropoda
INAT = "50c9509d-22c7-4a22-a47d-8c48425ef4a7"
SCOPE = ["BR", "CO", "VE", "EC", "PE", "AR", "PY", "CU", "DO", "MX", "GT", "CR", "PA"]
# min lat, max lat, min lon, max lon. Buffered national extents, including Galápagos for EC.
BBOX = {
    "MX": (14.0, 33.0, -118.8, -86.0),
    "GT": (13.4, 18.0, -92.6, -88.0),
    "CR": (7.8, 11.6, -86.2, -82.3),
    "PA": (7.0, 9.9, -83.3, -77.0),
    "CU": (19.6, 23.4, -85.2, -74.0),
    "DO": (17.4, 20.1, -72.2, -68.2),
    "CO": (-4.5, 13.6, -82.0, -66.5),
    "VE": (0.5, 12.8, -73.6, -59.5),
    "EC": (-5.2, 1.8, -92.3, -75.0),
    "PE": (-18.6, 0.2, -81.6, -68.5),
    "BR": (-34.0, 5.6, -74.2, -28.5),
    "PY": (-27.8, -19.2, -62.8, -54.0),
    "AR": (-55.2, -21.6, -73.7, -53.4),
}
BAD_ISSUES = {
    "COUNTRY_COORDINATE_MISMATCH",
    "CONTINENT_COORDINATE_MISMATCH",
    "ZERO_COORDINATE",
    "COORDINATE_INVALID",
    "COORDINATE_OUT_OF_RANGE",
    "PRESUMED_NEGATED_LONGITUDE",
    "TAXON_MATCH_HIGHERRANK",
}
EARTH_KM = 6371.0088
Y_END = 2025  # 2026 is a partial year in this snapshot
GAP_YEARS = 10
ESTABLISHED_N = 3
N_BOOT = 2000
N_PERM = 2000
N_BOOT_AREA = 800
Z95 = 1.959963984540054
JUMP_KM = 200.0
CELL_DEG = 0.01
LOCALITY_MIN = 4
LIT_TOL_YEARS = 2
# Mainland Ecuador ends near 81°W. Longitude west of this cut is the Galápagos.
GALAPAGOS_LON = -85.0
PATH_MIN_FRAC = 0.5
REL_PARTIAL_YEAR = 0.15
REL_UNCERTAINTY = 0.05
CLUSTER_MODES = ("locality_year", "dataset_country_year", "dataset")
# Queries that return the chronology papers below. per_page is part of the cache key.
SEARCH_QUERIES = [
    "Rapid spread of an invasive snail in South America giant African snail",
    "Achatina fulica introduced into Paraná Brazil 1980s",
    "Registro de Achatina fulica Bowdich Brasil Itariri",
    "First record of the invasive land snail Achatina fulica in Havana Cuba",
    "Invasion of the Argentinean Paranense Rainforest Achatina fulica",
    "Registro del caracol africano gigante Achatina fulica Sincelejo Colombia 2010",
    "Área de vida Achatina fulica Ecuador Cerro Blanco",
    "Expansión del rango de distribución de Achatina fulica Argentina 2010 Puerto Iguazú",
]
# Literature anchors. Years are read back from OpenAlex (publication_year or a phrase
# that must occur in the abstract). They are not a pre-registered shortlist.
ANCHORS = [
    {
        "id": "br_introduction",
        "country": "BR",
        "doi": "10.1590/s1984-46702009000400012",
        "phrase": "1980s",
        "kind": "decade",
        "decade_start": 1980,
        "decade_end": 1989,
        "in_median": False,
        "short": "Colley and Fischer",
        "author_bits": ["Colley", "Fischer"],
        "role": "introduction",
    },
    {
        "id": "br_detection",
        "country": "BR",
        "doi": "10.1590/s0034-89101997000300014",
        "phrase": "first time",
        "kind": "publication_year",
        "in_median": True,
        "short": "Teles and colleagues",
        "author_bits": ["Teles"],
        "role": "published_detection",
    },
    {
        "id": "br_spread",
        "country": "BR",
        "doi": "10.1007/s10530-006-9069-6",
        "phrase": None,
        "kind": "context_only",
        "in_median": False,
        "short": "Thiengo and colleagues",
        "author_bits": ["Thiengo"],
        "role": "spread_synthesis",
    },
    {
        "id": "co_alert",
        "country": "CO",
        "doi": "10.21068/bc.v13i2.270",
        "phrase": "2010",
        "kind": "stated_year",
        "stated_year": 2010,
        "in_median": True,
        "short": "De La Ossa-Lacayo and colleagues",
        "author_bits": ["Ossa"],
        "role": "alert",
    },
    {
        "id": "ec_arrival",
        "country": "EC",
        "doi": "10.15381/rpb.v26i1.14628",
        "phrase": "10 años",
        "kind": "years_before_publication",
        "years_before": 10,
        "in_median": True,
        "short": "Cuasapaz-Sarabia and Salas",
        "author_bits": ["Cuasapaz", "Salas"],
        "role": "approximate_arrival",
    },
    {
        "id": "cu_detection",
        "country": "CU",
        "doi": "10.1080/13235818.2014.977837",
        "phrase": "first record",
        "kind": "publication_year",
        "in_median": True,
        "short": "Vázquez and Sánchez",
        "author_bits": ["Vázquez", "Sánchez"],
        "role": "published_detection",
    },
    {
        "id": "ar_detection",
        "country": "AR",
        "doi": "10.5281/zenodo.18192973",
        "phrase": "2010",
        "kind": "stated_year",
        "stated_year": 2010,
        "in_median": True,
        "short": "Gutiérrez Gregoric, Beltramino and Vogler",
        "author_bits": ["Gutiérrez Gregoric", "Vogler"],
        "role": "stated_detection",
    },
    {
        "id": "ar_first_paper",
        "country": "AR",
        "doi": "10.4003/006.029.0205",
        "phrase": "first time",
        "kind": "publication_year",
        "in_median": False,
        "short": "Gutiérrez Gregoric and colleagues",
        "author_bits": ["Gutiérrez Gregoric"],
        "role": "published_first_record",
    },
]


def rnd(x, nd):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return None
    return float(f"{float(x):.{nd}f}")


def rnd_int(x):
    return int(round(float(x)))


def sampling_ci(value, pair, nd):
    """Format a two-sided percentile interval only when the rounded interval contains the estimate."""
    if not pair or pair[0] is None or pair[1] is None:
        return None
    lo, hi = rnd(pair[0], nd), rnd(pair[1], nd)
    if lo is None or hi is None or lo > hi:
        return None
    if not (lo <= float(value) <= hi):
        return None
    return f"[{lo}, {hi}] 95%"


def unix_epoch_event(raw):
    """True when the event date is the Unix epoch, not a collection date.

    JavaScript's Date(0) is 1970-01-01T00:00:00Z. West of UTC that string is
    31 December 1969. A photo timestamp of 1970-01-01T00:00:00Z is the same instant.
    """
    verbatim = raw.get("verbatimEventDate") or ""
    event = str(raw.get("eventDate") or "")
    if "Dec 31 1969" in verbatim:
        return True
    epoch_day = event.startswith("1969-12-31") or event.startswith("1970-01-01")
    if not epoch_day:
        return False
    media = (raw.get("extensions") or {}).get("http://rs.gbif.org/terms/1.0/Multimedia") or []
    if isinstance(media, list):
        for item in media:
            created = str((item or {}).get("http://purl.org/dc/terms/created") or "")
            if created.startswith("1970-01-01T00:00:00"):
                return True
    if event.startswith("1969-12-31T19:00") or event.startswith("1970-01-01T00:00:00"):
        return True
    return False


def media_created(raw):
    media = (raw.get("extensions") or {}).get("http://rs.gbif.org/terms/1.0/Multimedia") or []
    if not isinstance(media, list) or not media:
        return None
    return (media[0] or {}).get("http://purl.org/dc/terms/created")


def resample_stat(units, stat, n_boot, seed):
    """Resample whole units with replacement. Returns (estimate, lo, hi, n_valid)."""
    observed = stat(units)
    rng = np.random.default_rng(seed)
    n = len(units)
    draws = []
    for _ in range(n_boot):
        sample = [units[i] for i in rng.integers(0, n, size=n)]
        value = stat(sample)
        if value is not None and math.isfinite(value):
            draws.append(float(value))
    if not draws or observed is None or not math.isfinite(observed):
        return observed, None, None, len(draws)
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return float(observed), float(lo), float(hi), len(draws)


def norm_state(value):
    if not value or not str(value).strip():
        return None
    text = unicodedata.normalize("NFKD", str(value))
    text = "".join(ch for ch in text if not unicodedata.combining(ch))
    text = " ".join(text.lower().split())
    return text or None


def wilson(k, n, z=Z95):
    """Return (p, lo, hi) for a binomial proportion."""
    if n <= 0:
        return (None, None, None)
    p = k / n
    z2 = z * z
    den = 1.0 + z2 / n
    centre = (p + z2 / (2.0 * n)) / den
    half = z * math.sqrt(p * (1.0 - p) / n + z2 / (4.0 * n * n)) / den
    return p, max(0.0, centre - half), min(1.0, centre + half)


def ratio_ci(k1, n1, k2, n2, z=Z95):
    """CI for (k2/n2) / (k1/n1) on the log scale. Requires positive counts."""
    p1 = k1 / n1
    p2 = k2 / n2
    ratio = p2 / p1
    se = math.sqrt((1.0 - p1) / (n1 * p1) + (1.0 - p2) / (n2 * p2))
    return ratio, ratio * math.exp(-z * se), ratio * math.exp(z * se)


def two_prop_p(k1, n1, k2, n2):
    p_pool = (k1 + k2) / (n1 + n2)
    se = math.sqrt(p_pool * (1.0 - p_pool) * (1.0 / n1 + 1.0 / n2))
    if se == 0:
        return 1.0
    z = (k2 / n2 - k1 / n1) / se
    return float(2.0 * norm.sf(abs(z)))


def haversine(lat1, lon1, lat2, lon2):
    lat1 = np.radians(lat1)
    lat2 = np.radians(lat2)
    dphi = lat2 - lat1
    dl = np.radians(lon2 - lon1)
    a = np.sin(dphi / 2.0) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin(dl / 2.0) ** 2
    return EARTH_KM * 2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def laea_xy(lat, lon, lat0, lon0):
    """Lambert azimuthal equal-area, kilometres, centred on (lat0, lon0)."""
    lat_r = np.radians(lat)
    lon_r = np.radians(lon)
    lat0_r = math.radians(lat0)
    lon0_r = math.radians(lon0)
    dlon = lon_r - lon0_r
    cos_c = np.sin(lat0_r) * np.sin(lat_r) + np.cos(lat0_r) * np.cos(lat_r) * np.cos(dlon)
    cos_c = np.clip(cos_c, -1.0, 1.0 - 1e-12)
    k = np.sqrt(2.0 / (1.0 + cos_c))
    x = EARTH_KM * k * np.cos(lat_r) * np.sin(dlon)
    y = EARTH_KM * k * (
        np.cos(lat0_r) * np.sin(lat_r) - np.sin(lat0_r) * np.cos(lat_r) * np.cos(dlon)
    )
    return np.column_stack([np.asarray(x, float), np.asarray(y, float)])


def hull_area(lat, lon, lat0, lon0):
    if len(lat) < 3:
        return 0.0
    xy = laea_xy(lat, lon, lat0, lon0)
    xy = np.unique(np.round(xy, 2), axis=0)
    if len(xy) < 3:
        return 0.0
    try:
        return float(ConvexHull(xy).volume)
    except QhullError:
        return 0.0


def ols(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(x) < 2:
        return None
    xm = x.mean()
    ym = y.mean()
    ssx = np.sum((x - xm) ** 2)
    if ssx <= 0:
        return None
    slope = float(np.sum((x - xm) * (y - ym)) / ssx)
    intercept = float(ym - slope * xm)
    pred = intercept + slope * x
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - ym) ** 2))
    r2 = float(1.0 - ss_res / ss_tot) if ss_tot > 0 else None
    return slope, intercept, r2


def in_bbox(country, lat, lon):
    box = BBOX.get(country)
    if box is None or lat is None or lon is None:
        return False
    min_lat, max_lat, min_lon, max_lon = box
    return min_lat <= lat <= max_lat and min_lon <= lon <= max_lon


def parse_record(raw):
    country = raw.get("countryCode")
    if country not in BBOX:
        return None
    year = raw.get("year")
    lat = raw.get("decimalLatitude")
    lon = raw.get("decimalLongitude")
    issues = set(raw.get("issues") or [])
    name = raw.get("scientificName") or ""
    unc = raw.get("coordinateUncertaintyInMeters")
    lon_f = float(lon) if isinstance(lon, (int, float)) else None
    gbif_raw = raw.get("gbifID") or raw.get("key")
    return {
        "gbif": gbif_raw,
        "country": country,
        "year": int(year) if isinstance(year, int) or (isinstance(year, str) and year.isdigit()) else None,
        "lat": float(lat) if isinstance(lat, (int, float)) else None,
        "lon": lon_f,
        "dataset": raw.get("datasetKey"),
        "basis": raw.get("basisOfRecord"),
        "name": name,
        "issues": issues,
        "state": norm_state(raw.get("stateProvince")),
        "state_raw": raw.get("stateProvince"),
        "locality": raw.get("locality"),
        "event": raw.get("eventDate"),
        "verbatim": raw.get("verbatimEventDate"),
        "identified": raw.get("dateIdentified"),
        "photo_created": media_created(raw),
        "publishing_country": raw.get("publishingCountry"),
        "institution": raw.get("institutionCode"),
        "catalog": raw.get("catalogNumber"),
        "unc": float(unc) if isinstance(unc, (int, float)) else None,
        "status": raw.get("occurrenceStatus"),
        "fulica": "fulica" in name.lower(),
        "bad_issue": bool(issues & BAD_ISSUES),
        "epoch_null": unix_epoch_event(raw),
        "galapagos": country == "EC" and lon_f is not None and lon_f < GALAPAGOS_LON,
    }


def name_ok(rec):
    """Species-name QC used for the country timeline. Drops loose synonym hits."""
    if rec["status"] == "ABSENT":
        return False
    if rec["basis"] == "FOSSIL_SPECIMEN":
        return False
    if not rec["fulica"]:
        return False
    if rec.get("epoch_null"):
        return False
    if "TAXON_MATCH_HIGHERRANK" in rec["issues"]:
        return False
    return True


def geo_ok(rec):
    """Georeferenced QC on top of name QC."""
    if not name_ok(rec):
        return False
    if rec["lat"] is None or rec["lon"] is None or rec["year"] is None:
        return False
    if rec["bad_issue"]:
        return False
    if not in_bbox(rec["country"], rec["lat"], rec["lon"]):
        return False
    return True


def drop_isolated_first_years(rows, min_gap=GAP_YEARS):
    """Drop a country's first year when it is a single record followed by a long gap.

    Recent countries that have only one year are kept. They do not set the regional
    origin when any earlier cluster exists, and dropping them would hide new detections.
    """
    by = defaultdict(list)
    for rec in rows:
        by[rec["country"]].append(rec)
    drop = set()
    notes = []
    for country, items in by.items():
        years = sorted({rec["year"] for rec in items})
        if len(years) < 2:
            continue
        y0, y1 = years[0], years[1]
        n0 = sum(1 for rec in items if rec["year"] == y0)
        if n0 == 1 and (y1 - y0) >= min_gap:
            for rec in items:
                if rec["year"] == y0:
                    drop.add(rec["gbif"])
            notes.append({"country": country, "year": y0, "next_year": y1, "gap": y1 - y0, "n": n0})
    kept = [rec for rec in rows if rec["gbif"] not in drop]
    return kept, notes


def as_arrays(rows):
    lat = np.array([rec["lat"] for rec in rows], dtype=float)
    lon = np.array([rec["lon"] for rec in rows], dtype=float)
    year = np.array([rec["year"] for rec in rows], dtype=int)
    return lat, lon, year


def series_from_arrays(lat, lon, year, y_end, with_area=False):
    """Cumulative max distance and, optionally, LAEA convex-hull area."""
    if len(year) == 0:
        return None
    keep = year <= y_end
    if not np.any(keep):
        return None
    lat, lon, year = lat[keep], lon[keep], year[keep]
    t0 = int(year.min())
    origin = year == t0
    olat = float(lat[origin].mean())
    olon = float(lon[origin].mean())
    dist = haversine(olat, olon, lat, lon)
    order = np.argsort(year, kind="mergesort")
    ys = year[order]
    d_sorted = dist[order]
    cmax = np.maximum.accumulate(d_sorted)
    targets = np.arange(t0, y_end + 1)
    pos = np.searchsorted(ys, targets, side="right") - 1
    dmax = np.where(pos >= 0, cmax[pos], 0.0)
    areas = None
    if with_area:
        areas = np.zeros(len(targets), dtype=float)
        for i, y in enumerate(targets):
            m = year <= int(y)
            areas[i] = hull_area(lat[m], lon[m], olat, olon)
    fit_d = ols(targets - t0, dmax)
    fit_a = ols(targets - t0, areas) if areas is not None else None
    return {
        "t0": t0,
        "y_end": int(y_end),
        "olat": olat,
        "olon": olon,
        "years": targets,
        "dmax": dmax,
        "area": areas,
        "n": int(len(year)),
        "n_origin": int(origin.sum()),
        "slope": None if fit_d is None else fit_d[0],
        "intercept": None if fit_d is None else fit_d[1],
        "r2": None if fit_d is None else fit_d[2],
        "area_slope": None if fit_a is None else fit_a[0],
        "area_r2": None if fit_a is None else fit_a[2],
        "end_d": float(dmax[-1]),
        "end_area": None if areas is None else float(areas[-1]),
        "dist": dist,
        "lat": lat,
        "lon": lon,
        "year": year,
    }


def slope_only(lat, lon, year, y_end):
    out = series_from_arrays(lat, lon, year, y_end, with_area=False)
    if out is None or out["slope"] is None:
        return None
    if len(np.unique(out["year"])) < 5:
        return None
    return out["slope"], out["end_d"], out["t0"]


def bootstrap_distance(lat, lon, year, y_end, n_boot, seed):
    rng = np.random.default_rng(seed)
    n = len(year)
    slopes = []
    ends = []
    t0s = []
    # Band is stored on the observed calendar span after the first replicate fills it.
    y0 = int(year.min())
    band = np.full((n_boot, y_end - y0 + 1), np.nan)
    for i in range(n_boot):
        idx = rng.integers(0, n, size=n)
        sl = slope_only(lat[idx], lon[idx], year[idx], y_end)
        if sl is None:
            continue
        slope, end_d, t0 = sl
        slopes.append(slope)
        ends.append(end_d)
        t0s.append(t0)
        # Rebuild the distance path only for the percentile band (primary call).
        # Done below in a second pass if requested. Here we keep slope/end only.
        band[i, 0] = t0  # placeholder overwritten by dedicated band function
    return {
        "slopes": np.asarray(slopes, float),
        "ends": np.asarray(ends, float),
        "t0s": np.asarray(t0s, int),
        "n_kept": len(slopes),
        "y0_placeholder": y0,
        "band_unused": band,
    }


def bootstrap_paths(lat, lon, year, y_end, n_boot, seed, with_area=False):
    """Bootstrap records. Returns slope, end-distance, and distance path percentiles."""
    rng = np.random.default_rng(seed)
    n = len(year)
    y0 = int(year[year <= y_end].min())
    n_years = y_end - y0 + 1
    slopes = np.full(n_boot, np.nan)
    ends = np.full(n_boot, np.nan)
    areas_end = np.full(n_boot, np.nan)
    area_slopes = np.full(n_boot, np.nan)
    paths = np.full((n_boot, n_years), np.nan)
    kept = 0
    for i in range(n_boot):
        idx = rng.integers(0, n, size=n)
        lat_i, lon_i, year_i = lat[idx], lon[idx], year[idx]
        if np.sum(year_i <= y_end) < 30 or len(np.unique(year_i[year_i <= y_end])) < 5:
            continue
        out = series_from_arrays(lat_i, lon_i, year_i, y_end, with_area=with_area)
        if out is None or out["slope"] is None:
            continue
        slopes[i] = out["slope"]
        ends[i] = out["end_d"]
        # Align path to calendar years. Years before this replicate's t0 stay NaN.
        offset = out["t0"] - y0
        paths[i, offset : offset + len(out["dmax"])] = out["dmax"]
        if with_area and out["area_slope"] is not None:
            areas_end[i] = out["end_area"]
            area_slopes[i] = out["area_slope"]
        kept += 1
    def pct(arr):
        ok = arr[np.isfinite(arr)]
        if len(ok) == 0:
            return None, None
        return float(np.percentile(ok, 2.5)), float(np.percentile(ok, 97.5))

    return {
        "n_kept": kept,
        "slope_ci": pct(slopes),
        "end_ci": pct(ends),
        "area_ci": pct(areas_end),
        "area_slope_ci": pct(area_slopes),
        "path_lo": np.nanpercentile(paths, 2.5, axis=0),
        "path_hi": np.nanpercentile(paths, 97.5, axis=0),
        "years0": y0,
    }


def permutation_test(lat, lon, year, y_end, observed_slope, n_perm, seed):
    """Reassign coordinates to fixed years. Tests exchangeability of locations across years."""
    rng = np.random.default_rng(seed)
    n = len(year)
    null = np.empty(n_perm, dtype=float)
    for i in range(n_perm):
        idx = rng.permutation(n)
        sl = slope_only(lat[idx], lon[idx], year, y_end)
        null[i] = np.nan if sl is None else sl[0]
    ok = null[np.isfinite(null)]
    n_ok = len(ok)
    n_ge = int(np.sum(ok >= observed_slope))
    n_le = int(np.sum(ok <= observed_slope))
    # Add-one p so a zero count is not reported as 0.
    p_high = (n_ge + 1) / (n_ok + 1)
    p_low = (n_le + 1) / (n_ok + 1)
    return {
        "p_high": p_high,
        "p_low": p_low,
        "null_median": float(np.median(ok)),
        "null_sd": float(np.std(ok, ddof=1)) if n_ok > 1 else None,
        "null_p2_5": float(np.percentile(ok, 2.5)),
        "null_p97_5": float(np.percentile(ok, 97.5)),
        "n_ok": n_ok,
    }


def cluster_ids_for(rows, mode):
    """Cluster ids aligned with `rows`. Locality is usually blank, so that mode falls back to a cell."""
    ids = []
    for rec in rows:
        if mode == "locality_year":
            loc = norm_state(rec.get("locality") or "")
            if loc and len(loc) >= LOCALITY_MIN:
                ids.append(("L", rec["country"], int(rec["year"]), loc))
            else:
                ids.append((
                    "G", rec["country"], int(rec["year"]),
                    round(float(rec["lat"]), 2), round(float(rec["lon"]), 2),
                ))
        elif mode == "dataset_country_year":
            ids.append((rec["dataset"], rec["country"], int(rec["year"])))
        elif mode == "dataset":
            ids.append(rec["dataset"])
        else:
            raise ValueError(mode)
    return ids


def _pct(arr):
    ok = np.asarray(arr, float)
    ok = ok[np.isfinite(ok)]
    if len(ok) == 0:
        return None, None
    return float(np.percentile(ok, 2.5)), float(np.percentile(ok, 97.5))


def bootstrap_cluster_paths(lat, lon, year, cluster_ids, y_end, n_boot, seed):
    """Resample whole clusters with replacement, then recompute the envelope slope.

    A cluster drawn k times contributes its records k times, so a repeated site does not
    invent new coordinates but does reweight the first-year centroid.
    """
    rng = np.random.default_rng(seed)
    order = {}
    groups = []
    for i, cid in enumerate(cluster_ids):
        slot = order.get(cid)
        if slot is None:
            order[cid] = len(groups)
            groups.append([i])
        else:
            groups[slot].append(i)
    members = [np.asarray(g, dtype=int) for g in groups]
    n_clust = len(members)
    keep_year = year <= y_end
    if not np.any(keep_year):
        raise RuntimeError("cluster bootstrap received no in-window years")
    y0 = int(year[keep_year].min())
    n_years = y_end - y0 + 1
    slopes = np.full(n_boot, np.nan)
    ends = np.full(n_boot, np.nan)
    paths = np.full((n_boot, n_years), np.nan)
    kept = 0
    for i in range(n_boot):
        draw = rng.integers(0, n_clust, size=n_clust)
        idx = np.concatenate([members[j] for j in draw])
        lat_i = lat[idx]
        lon_i = lon[idx]
        year_i = year[idx]
        in_window = year_i <= y_end
        if int(np.sum(in_window)) < 30 or len(np.unique(year_i[in_window])) < 5:
            continue
        out = series_from_arrays(lat_i, lon_i, year_i, y_end, with_area=False)
        if out is None or out["slope"] is None:
            continue
        slopes[i] = out["slope"]
        ends[i] = out["end_d"]
        offset = out["t0"] - y0
        paths[i, offset:offset + len(out["dmax"])] = out["dmax"]
        kept += 1
    frac = np.mean(np.isfinite(paths), axis=0)
    with np.errstate(all="ignore"):
        path_lo = np.nanpercentile(paths, 2.5, axis=0)
        path_hi = np.nanpercentile(paths, 97.5, axis=0)
    path_lo = np.where(frac >= PATH_MIN_FRAC, path_lo, np.nan)
    path_hi = np.where(frac >= PATH_MIN_FRAC, path_hi, np.nan)
    return {
        "n_clusters": n_clust,
        "n_kept": kept,
        "slope_ci": _pct(slopes),
        "end_ci": _pct(ends),
        "path_lo": path_lo,
        "path_hi": path_hi,
        "years0": y0,
        "seed": int(seed),
    }


def cluster_suite(rows, y_end, seed_base):
    """Three cluster units. Returns JSON-safe summaries and the in-memory bootstrap objects."""
    lat, lon, year = as_arrays(rows)
    summary = {}
    boots = {}
    for i, mode in enumerate(CLUSTER_MODES):
        boot = bootstrap_cluster_paths(
            lat, lon, year, cluster_ids_for(rows, mode), y_end, N_BOOT, seed_base + i,
        )
        boots[mode] = boot
        lo, hi = boot["slope_ci"]
        elo, ehi = boot["end_ci"]
        summary[mode] = {
            "mode": mode,
            "n_clusters": int(boot["n_clusters"]),
            "n_kept": int(boot["n_kept"]),
            "seed": int(seed_base + i),
            "slope_ci": None if lo is None else [rnd(lo, 1), rnd(hi, 1)],
            "end_ci": None if elo is None else [rnd(elo, 1), rnd(ehi, 1)],
            "width": None if lo is None else rnd(hi - lo, 1),
        }
    best, best_w = None, -1.0
    for mode, info in summary.items():
        if info["slope_ci"] is None or info["n_kept"] < 100:
            continue
        if info["width"] > best_w:
            best, best_w = mode, info["width"]
    if best is None:
        raise RuntimeError("no cluster bootstrap produced an interval")
    return summary, boots, best


def abstract_text(work):
    inv = (work or {}).get("abstract_inverted_index") or {}
    if not inv:
        return ""
    pos = sorted((p, t) for t, ps in inv.items() for p in ps)
    return " ".join(t for _, t in pos)


def openalex_retrieved(query, per_page=5):
    select = (
        "id,doi,title,publication_year,authorships,cited_by_count,"
        "primary_location,abstract_inverted_index"
    )
    params = {"mailto": MAILTO, "per-page": per_page, "search": query, "select": select}
    url = "https://api.openalex.org/works?" + urllib.parse.urlencode(sorted(params.items()))
    key = hashlib.sha1(url.encode()).hexdigest()
    f = CACHE / "openalex" / f"{key}.json"
    if not f.exists():
        return None, url
    body = json.loads(f.read_text())
    return body.get("_retrieved_at"), url


def filtered_first_year(row):
    """First year after the isolated-year rule. Isolated countries move to the next year."""
    if row["first_year"] is None:
        return None
    if row["isolated"]:
        return row["second_year"]
    return row["first_year"]


def load_literature(countries):
    """Search OpenAlex, keep the anchor DOIs, and compare them with GBIF first years."""
    by = {row["country"]: row for row in countries}
    found = {}
    stamps = []
    for query in SEARCH_QUERIES:
        stamp, _url = openalex_retrieved(query, per_page=5)
        # search_works fills the cache; the stamp read above is from a previous call if the
        # URL matches. Call search first, then re-read, so a cold cache still gets a stamp.
        for work in search_works(query, per_page=5):
            if work.get("doi"):
                found.setdefault(work["doi"], work)
        stamp, url = openalex_retrieved(query, per_page=5)
        stamps.append({"query": query, "retrieved_at": stamp, "url": url})
    missing = [a["doi"] for a in ANCHORS if a["doi"] not in found]
    if missing:
        raise RuntimeError(f"anchor DOIs were not in the OpenAlex search results: {missing}")
    cited = [{"doi": a["doi"], "title": found[a["doi"]]["title"]} for a in ANCHORS]
    verified = verify_citations(cited)
    if verified["unverified"]:
        raise RuntimeError(f"OpenAlex did not verify citations: {verified['unverified']}")
    title_of = {row["doi"]: row["title"] for row in verified["verified"]}
    year_of = {row["doi"]: row["year"] for row in verified["verified"]}
    anchors = []
    for spec in ANCHORS:
        work = work_by_doi(spec["doi"])
        if not work:
            raise RuntimeError(f"DOI disappeared: {spec['doi']}")
        abstract = abstract_text(work)
        phrase = spec.get("phrase")
        if phrase and phrase.lower() not in abstract.lower():
            raise RuntimeError(f"phrase {phrase!r} not in abstract of {spec['doi']}: {abstract[:240]!r}")
        authors = [
            a.get("author", {}).get("display_name")
            for a in (work.get("authorships") or [])[:6]
        ]
        author_blob = " | ".join(a for a in authors if a)
        for bit in spec["author_bits"]:
            if bit not in author_blob:
                raise RuntimeError(f"author bit {bit!r} not in {author_blob!r} for {spec['doi']}")
        pub_year = int(year_of[spec["doi"]])
        kind = spec["kind"]
        lit_year = None
        decade_start = spec.get("decade_start")
        decade_end = spec.get("decade_end")
        if kind == "stated_year":
            lit_year = int(spec["stated_year"])
            if str(lit_year) not in abstract:
                raise RuntimeError(f"stated year {lit_year} not in abstract of {spec['doi']}")
        elif kind == "publication_year":
            lit_year = pub_year
        elif kind == "years_before_publication":
            lit_year = pub_year - int(spec["years_before"])
        elif kind == "decade":
            lit_year = None
        elif kind == "context_only":
            lit_year = None
        else:
            raise RuntimeError(kind)
        row = by[spec["country"]]
        gbif_raw = row["first_year"]
        gbif_f = filtered_first_year(row)
        gbif_est = row["established_year"]
        # Contemporaneous anchors are years the abstract states, or an explicit
        # "years before this paper" approximation. A publication year is not a
        # collection date. A decade introduction is not in the pass count.
        in_contemp = kind in ("stated_year", "years_before_publication")
        if kind == "decade":
            lit_test = int(decade_start)
            lag_f = None if gbif_f is None else int(gbif_f) - int(decade_end)
            lag_raw = None if gbif_raw is None else int(gbif_raw) - int(decade_end)
            lag_est = None if gbif_est is None else int(gbif_est) - int(decade_end)
        elif lit_year is None:
            lit_test = None
            lag_f = None
            lag_raw = None
            lag_est = None
        else:
            lit_test = int(lit_year)
            lag_f = None if gbif_f is None else int(gbif_f) - int(lit_year)
            lag_raw = None if gbif_raw is None else int(gbif_raw) - int(lit_year)
            lag_est = None if gbif_est is None else int(gbif_est) - int(lit_year)
        # Two-sided window. Positive lag means GBIF is later.
        pass_contemp = bool(in_contemp and lag_f is not None and abs(lag_f) <= LIT_TOL_YEARS)
        pass_not_earlier = bool(in_contemp and lag_f is not None and gbif_f >= lit_test - LIT_TOL_YEARS)
        anchors.append({
            "id": spec["id"],
            "country": spec["country"],
            "doi": spec["doi"],
            "title": title_of[spec["doi"]],
            "publication_year": pub_year,
            "authors": [a for a in authors if a][:4],
            "short": spec["short"],
            "role": spec["role"],
            "kind": kind,
            "in_median": bool(spec["in_median"]),
            "in_contemp": bool(in_contemp),
            "abstract_empty": abstract.strip() == "",
            "abstract_n_chars": len(abstract),
            "tested": bool(in_contemp and lag_f is not None),
            "lit_year": lit_year,
            "decade_start": decade_start,
            "decade_end": decade_end,
            "gbif_raw": gbif_raw,
            "gbif_filtered": gbif_f,
            "gbif_established": gbif_est,
            "lag_filtered": lag_f,
            "lag_raw": lag_raw,
            "lag_established": lag_est,
            "pass_filtered": pass_contemp if in_contemp else None,
            "pass_contemp": pass_contemp if in_contemp else None,
            "pass_not_earlier": pass_not_earlier if in_contemp else None,
            "pass_raw": pass_not_earlier if in_contemp else None,
            "years_before": spec.get("years_before"),
        })
    median_rows = [a for a in anchors if a["in_median"]]
    if len(median_rows) < 5:
        raise RuntimeError("expected 5 point-year literature anchors")
    lags = [a["lag_filtered"] for a in median_rows]
    if any(v is None for v in lags):
        raise RuntimeError(f"missing filtered lags: {lags}")
    lags_sorted = sorted(lags)
    mid = len(lags_sorted) // 2
    median_lag = lags_sorted[mid] if len(lags_sorted) % 2 else (lags_sorted[mid - 1] + lags_sorted[mid]) / 2
    contemp = [a for a in anchors if a["in_contemp"]]
    if len(contemp) < 3:
        raise RuntimeError("expected stated-year anchors")
    n_pass_contemp = sum(1 for a in contemp if a["pass_contemp"])
    n_not_earlier = sum(1 for a in contemp if a["pass_not_earlier"])
    co = next(a for a in anchors if a["id"] == "co_alert")
    return {
        "anchors": anchors,
        "queries": stamps,
        "n_search_hits": len(found),
        "n_verified": int(verified["n_verified"]),
        "median_lag": rnd(median_lag, 1),
        "lag_min": int(min(lags)),
        "lag_max": int(max(lags)),
        "lags": [int(v) for v in lags],
        "n_median": len(median_rows),
        "n_pass_median": int(n_pass_contemp),
        "n_pass_all": int(n_pass_contemp),
        "n_tested_all": int(len(contemp)),
        "n_contemp": int(len(contemp)),
        "n_pass_contemp": int(n_pass_contemp),
        "n_not_earlier": int(n_not_earlier),
        "co_lag_raw": co["lag_raw"],
        "co_pass_raw": bool(co["pass_not_earlier"]),
        "filtered_holds": bool(n_pass_contemp == len(contemp) and len(contemp) > 0),
    }


def year_facet(gbif, facet_limit, **params):
    fac = gbif.facet("year", facet_limit=facet_limit, **params)
    return {int(y): int(n) for y, n in fac.items() if str(y).isdigit()}


def sum_countries(gbif, facet_limit, **params):
    total = defaultdict(int)
    for country in SCOPE:
        for year, n in year_facet(gbif, facet_limit, country=country, **params).items():
            total[year] += n
    return dict(total)


def sum_facets(by_country):
    total = defaultdict(int)
    for counts in by_country.values():
        for year, n in counts.items():
            total[year] += n
    return total


def _kn(codes, ful_by, den_by, y0, y1):
    k = n = 0
    for code in codes:
        k += pool(ful_by[code], y0, y1)
        n += pool(den_by[code], y0, y1)
    return k, n


def attach_country_ci(block, ful_by, den_by, early0, early1, late0, late1, seed_fold, seed_early, seed_late):
    """Replace the headline uncertainty with a resample of the scope countries."""
    units = list(SCOPE)

    def fold(codes):
        k1, n1 = _kn(codes, ful_by, den_by, early0, early1)
        k2, n2 = _kn(codes, ful_by, den_by, late0, late1)
        if k1 <= 0 or n1 <= 0 or n2 <= 0:
            return None
        return (k2 / n2) / (k1 / n1)

    def rate(y0, y1):
        def stat(codes):
            k, n = _kn(codes, ful_by, den_by, y0, y1)
            if n <= 0:
                return None
            return 1000.0 * k / n
        return stat

    _obs, lo_f, hi_f, n_f = resample_stat(units, fold, N_BOOT, seed_fold)
    _e, lo_e, hi_e, _ne = resample_stat(units, rate(early0, early1), N_BOOT, seed_early)
    _l, lo_l, hi_l, _nl = resample_stat(units, rate(late0, late1), N_BOOT, seed_late)
    block["fold_cluster_ci"] = None if lo_f is None else [rnd(lo_f, 2), rnd(hi_f, 2)]
    block["per1000_early_cluster_ci"] = None if lo_e is None else [rnd(lo_e, 2), rnd(hi_e, 2)]
    block["per1000_late_cluster_ci"] = None if lo_l is None else [rnd(lo_l, 2), rnd(hi_l, 2)]
    block["n_countries"] = len(units)
    block["n_fold_kept"] = int(n_f)
    block["fold_cluster_seed"] = int(seed_fold)
    return block


def year_fold_ci(ful_counts, den_counts, early0, early1, late0, late1, n_boot, seed):
    """Resample calendar years inside each window. Returns ([lo, hi], n_valid)."""
    early = list(range(early0, early1 + 1))
    late = list(range(late0, late1 + 1))

    def fold(ei, li):
        k1 = sum(ful_counts.get(early[i], 0) for i in ei)
        n1 = sum(den_counts.get(early[i], 0) for i in ei)
        k2 = sum(ful_counts.get(late[i], 0) for i in li)
        n2 = sum(den_counts.get(late[i], 0) for i in li)
        if k1 <= 0 or n1 <= 0 or n2 <= 0:
            return None
        return (k2 / n2) / (k1 / n1)

    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(n_boot):
        value = fold(rng.integers(0, len(early), len(early)), rng.integers(0, len(late), len(late)))
        if value is not None and math.isfinite(value):
            draws.append(value)
    if not draws:
        return None, 0
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return [rnd(float(lo), 2), rnd(float(hi), 2)], len(draws)


def pool(counts, y0, y1):
    return int(sum(counts.get(y, 0) for y in range(y0, y1 + 1)))


def first_year_table(records):
    """Country timeline from name-QC records that have a year, coordinates not required."""
    rows = []
    for country in SCOPE:
        items = [r for r in records if r["country"] == country and name_ok(r) and r["year"] is not None]
        all_n = sum(1 for r in records if r["country"] == country)
        if not items:
            rows.append({
                "country": country,
                "name": NAME[country],
                "n_taxon": all_n,
                "n_qc": 0,
                "first_year": None,
                "n_first": 0,
                "second_year": None,
                "established_year": None,
                "singleton": False,
                "isolated": False,
                "gap": None,
            })
            continue
        counts = defaultdict(int)
        for rec in items:
            counts[rec["year"]] += 1
        years = sorted(counts)
        y0 = years[0]
        y1 = years[1] if len(years) > 1 else None
        established = next((y for y in years if counts[y] >= ESTABLISHED_N), None)
        gap = None if y1 is None else y1 - y0
        isolated = counts[y0] == 1 and gap is not None and gap >= GAP_YEARS
        rows.append({
            "country": country,
            "name": NAME[country],
            "n_taxon": all_n,
            "n_qc": len(items),
            "first_year": y0,
            "n_first": counts[y0],
            "second_year": y1,
            "established_year": established,
            "singleton": len(items) == 1,
            "isolated": isolated,
            "gap": gap,
            "year_counts": dict(counts),
        })
    return rows


def jumps_from(rows, series, threshold=JUMP_KM):
    """Years in which the cumulative maximum increases by more than threshold km."""
    by_year = defaultdict(list)
    for rec, dist in zip(rows, series["dist"]):
        # series arrays were filtered to year <= y_end and follow the same order as `rows`
        # only if `rows` was filtered the same way. Caller must pass that filtered list.
        by_year[rec["year"]].append((dist, rec))
    out = []
    prev = -1e9
    for year, dmax in zip(series["years"], series["dmax"]):
        dmax = float(dmax)
        if dmax > prev + threshold:
            cand = by_year.get(int(year), [])
            if cand:
                dist, rec = max(cand, key=lambda pair: pair[0])
                out.append({
                    "year": int(year),
                    "dmax_km": dmax,
                    "increase_km": None if prev < 0 else dmax - max(prev, 0),
                    "country": rec["country"],
                    "state": rec["state_raw"],
                    "lat": rec["lat"],
                    "lon": rec["lon"],
                    "dataset": rec["dataset"],
                    "n_year": len(cand),
                })
            prev = dmax
        else:
            prev = max(prev, dmax)
    # Fix the first increase relative to 0 so the origin year is not described as a jump from nothing.
    if out:
        out[0]["increase_km"] = out[0]["dmax_km"]
    return out


def align_rows_to_series(rows, y_end):
    """Same filter series_from_arrays applies: year <= y_end, original order."""
    return [rec for rec in rows if rec["year"] is not None and rec["year"] <= y_end]


def retrieve(log, *parts):
    hits = [ts for url, ts in log if ts and all(part in url for part in parts)]
    return min(hits) if hits else None


def make_figures(out_dir, countries, regional, brazil, boot, effort, plateau):
    plot.style()
    import matplotlib.pyplot as plt

    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    paths = []

    # 1. First year by country
    fig, ax = plt.subplots(figsize=(8.4, 6.4))
    ordered = [c for c in countries if c["first_year"] is not None]
    ordered.sort(key=lambda c: (c["first_year"], c["country"]))
    absent = [c for c in countries if c["first_year"] is None]
    ordered.extend(absent)
    present_years = [row["first_year"] for row in ordered if row["first_year"] is not None]
    x_absent = min(present_years) - 2.2
    ax.grid(axis="y", visible=False)
    ax.grid(axis="x", visible=True)
    for i, row in enumerate(ordered):
        if row["first_year"] is None:
            ax.text(x_absent, i, "no records", color=plot.MUTED, va="center", fontsize=8)
            continue
        unverified = bool(row.get("unverified"))
        color = plot.SERIES[1] if (row["singleton"] or unverified) else plot.SERIES[0]
        end = row["established_year"]
        span = (
            end is not None and end != row["first_year"]
            and not row.get("isolated") and not row["singleton"] and not unverified
        )
        if span:
            ax.plot([row["first_year"], end], [i, i], color=plot.BASE, lw=1.4, zorder=1)
            ax.scatter([end], [i], marker="s", s=32, color=plot.SERIES[0], zorder=2)
        if unverified:
            marker = "x"
        elif row.get("isolated"):
            marker = "D"
        else:
            marker = "o"
        ax.scatter([row["first_year"]], [i], marker=marker, s=42 if unverified else 36, color=color, zorder=3)
        label_x = end if span else row["first_year"]
        if unverified:
            label = f"{row['first_year']} unverified"
        elif not span:
            label = str(row["first_year"])
        else:
            label = f"{row['first_year']}–{end}"
        ax.text(label_x + 0.7, i, label, va="center", ha="left", fontsize=7.5, color=plot.INK2)
    ax.set_yticks(range(len(ordered)))
    ax.set_yticklabels([row["name"] for row in ordered])
    ax.invert_yaxis()
    ax.set_xlabel("Year")
    ax.set_xlim(min(present_years) - 3, Y_END + 1.5)
    ax.set_title("First GBIF year of L. fulica")
    fig.text(
        0.01, 0.01,
        "Circle: first accepted year.  Square: first year with at least 3 records.  "
        "Line only when that span is not an isolated year.  "
        "Orange x: unverified country assignment (no coordinates).",
        fontsize=7.5, color=plot.INK2, ha="left", va="bottom",
    )
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    paths.append(plot.save(fig, fig_dir / "first_year_by_country.png"))

    # 2. Front distance. The step curve is the observation. The linear summary is drawn light
    # so it does not hide the post-2019 plateau, and it is not extrapolated past the data.
    fig, ax = plt.subplots(figsize=(8.4, 4.8))
    years = regional["years"]
    y0 = boot["years0"]
    lo = boot["path_lo"]
    hi = boot["path_hi"]
    offset = int(years[0] - y0)
    ax.fill_between(
        years, lo[offset:offset + len(years)], hi[offset:offset + len(years)],
        color=plot.SERIES[0], alpha=0.15, linewidth=0,
    )
    yhat = regional["intercept"] + regional["slope"] * (years - regional["t0"])
    ax.plot(years, yhat, color=plot.MUTED, lw=1.0, ls=(0, (1, 1.6)), alpha=0.9, zorder=2)
    ax.plot(years, regional["dmax"], color=plot.SERIES[0], lw=2.4, drawstyle="steps-post", zorder=3)
    ax.plot(brazil["years"], brazil["dmax"], color=plot.SERIES[2], lw=1.5, drawstyle="steps-post", zorder=3)
    ax.plot(
        [plateau["y0"], plateau["y1"]], [plateau["d0"], plateau["d0"]],
        color=plot.SERIES[1], lw=2.2, solid_capstyle="butt", zorder=4,
    )
    ax.text(
        brazil["years"][-1] - 0.3, float(brazil["dmax"][-1]) - 260,
        "Brazil only", color=plot.SERIES[2], ha="right", va="top", fontsize=8,
    )
    ax.text(
        plateau["y0"] + 0.15, plateau["d0"] + 160,
        f"Plateau {plateau['y0']}–{plateau['y1']}",
        color=plot.SERIES[1], ha="left", va="bottom", fontsize=8,
    )
    # Early on, the linear summary sits above the step, so the label does not cover the plateau.
    label_i = max(1, len(years) // 5)
    ax.text(
        years[label_i], float(yhat[label_i]) + 140,
        "Linear summary", color=plot.MUTED, ha="left", va="bottom", fontsize=8,
    )
    ax.set_xlabel("Year")
    ax.set_ylabel("Max distance from first-year centroid (km)")
    ax.set_title("Georeferenced envelope of L. fulica")
    ax.set_xlim(int(years[0]) - 0.5, Y_END + 0.6)
    fig.text(
        0.01, 0.005,
        "Step curve: cumulative maximum.  Dotted line: descriptive linear summary across the observed years only, not a speed.  "
        "Band: cluster-bootstrap percentiles.  Orange segment: years after the last long step.",
        fontsize=7.2, color=plot.INK2, ha="left", va="bottom",
    )
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    paths.append(plot.save(fig, fig_dir / "front_distance.png"))

    # 3. Map
    fig, ax = plt.subplots(figsize=(8.2, 7.2))
    ax.grid(axis="both", visible=True)
    cmap_colors = plot.SEQ_CMAP(np.linspace(0.35, 1.0, 256))
    cmap = plt.matplotlib.colors.LinearSegmentedColormap.from_list("latam_seq_vis", cmap_colors)
    sc = ax.scatter(
        regional["lon"], regional["lat"], c=regional["year"], cmap=cmap,
        vmin=int(years[0]), vmax=Y_END, s=9, alpha=0.4, linewidths=0, zorder=2,
    )
    gal_lon = np.asarray(regional.get("gal_lon") or [], dtype=float)
    gal_lat = np.asarray(regional.get("gal_lat") or [], dtype=float)
    if len(gal_lon):
        ax.scatter(gal_lon, gal_lat, s=28, facecolors="none", edgecolors=plot.INK, linewidths=0.8, zorder=3)
        ax.annotate(
            "Galápagos",
            (float(np.median(gal_lon)), float(np.median(gal_lat))),
            textcoords="offset points", xytext=(8, 8),
            fontsize=8, color=plot.INK, ha="left", va="bottom", zorder=6,
        )
    ax.scatter([regional["olon"]], [regional["olat"]], marker="+", s=80, color=plot.INK, zorder=4, linewidths=1.4)
    ax.text(regional["olon"] + 0.6, regional["olat"] - 1.6, f"{regional['t0']} centroid", color=plot.INK, fontsize=8)
    # Country labels at the median of that country's points in the series arrays.
    # series arrays are aligned with align_rows; caller stores country codes on regional["countries"].
    codes = regional["countries"]
    for code in sorted(set(codes)):
        m = np.array([c == code for c in codes])
        if m.sum() == 0:
            continue
        ax.annotate(
            code,
            (float(np.median(regional["lon"][m])), float(np.median(regional["lat"][m]))),
            fontsize=8, color=plot.INK, ha="center", va="center",
            fontweight="bold", zorder=5,
            bbox={"boxstyle": "round,pad=0.12", "fc": plot.SURFACE, "ec": "none", "alpha": 0.8},
        )
    cb = fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label("Year")
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.set_aspect("equal", adjustable="box")
    ax.set_title("Georeferenced L. fulica records")
    paths.append(plot.save(fig, fig_dir / "record_map.png"))

    # 4. Effort share: the two pooled windows, with country-resample intervals.
    fig, ax = plt.subplots(figsize=(8.4, 4.8))
    specs = [
        ("all", "All bases", plot.SERIES[0]),
        ("human", "Human observation", plot.SERIES[1]),
        ("preserved", "Preserved specimen", plot.SERIES[2]),
    ]
    windows = effort["windows"]
    centers = {"early": 2009.5, "late": 2020.0}
    dodge = {"all": -0.35, "human": 0.0, "preserved": 0.35}
    for key, label, color in specs:
        for which in ("early", "late"):
            block = windows[key][which]
            x = centers[which] + dodge[key]
            y = block["per1000"]
            lo = block["lo"]
            hi = block["hi"]
            if lo is None or hi is None or hi < lo:
                raise RuntimeError(f"effort interval {key} {which} is {lo}, {hi}")
            ax.plot([x, x], [lo, hi], color=color, lw=1.2, solid_capstyle="butt", zorder=2)
            ax.plot([x], [y], marker="o", color=color, ms=6, lw=0, zorder=3)
        ax.plot([], [], color=color, marker="o", lw=0, label=label)
    ax.legend(frameon=False, loc="upper left")
    ax.set_xlim(2004, Y_END + 0.8)
    ax.set_ylim(bottom=0)
    ax.set_xticks([2009.5, 2020.0])
    ax.set_xticklabels(["2005–2014", "2015–2025"])
    ax.set_xlabel("Pooled window")
    ax.set_ylabel("L. fulica per 1000 Stylommatophora records")
    ax.set_title("Share of land-snail records")
    fig.text(
        0.01, 0.005,
        f"Vertical intervals: percentile range from resampling the {len(SCOPE)} scope countries. Not a record-level Wilson interval.",
        fontsize=7.2, color=plot.INK2, ha="left", va="bottom",
    )
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    paths.append(plot.save(fig, fig_dir / "effort_share.png"))
    return [
        "figures/first_year_by_country.png",
        "figures/front_distance.png",
        "figures/record_map.png",
        "figures/effort_share.png",
    ]


def build_effort_series(fulica_counts, background, y0=2000, y1=Y_END, min_den=1):
    years = list(range(y0, y1 + 1))
    per = []
    for year in years:
        den = background.get(year, 0)
        num = fulica_counts.get(year, 0)
        if den < min_den:
            per.append(np.nan)
        else:
            per.append(1000.0 * num / den)
    return {"years": years, "per1000": per}


def share_block(k1, n1, k2, n2):
    p1, lo1, hi1 = wilson(k1, n1)
    p2, lo2, hi2 = wilson(k2, n2)
    ratio, rlo, rhi = ratio_ci(k1, n1, k2, n2)
    return {
        "k1": int(k1), "n1": int(n1), "k2": int(k2), "n2": int(n2),
        "per1000_early": rnd(1000 * p1, 2),
        "per1000_early_ci": [rnd(1000 * lo1, 2), rnd(1000 * hi1, 2)],
        "per1000_late": rnd(1000 * p2, 2),
        "per1000_late_ci": [rnd(1000 * lo2, 2), rnd(1000 * hi2, 2)],
        "fold": rnd(ratio, 2),
        "fold_ci": [rnd(rlo, 2), rnd(rhi, 2)],
        "p_twoprop": f"{two_prop_p(k1, n1, k2, n2):.2e}",
    }


def finding(claim, value, n, unit=None, ci=None, method=None, **extra):
    row = {"claim": claim, "value": value, "n": n}
    if unit is not None:
        row["unit"] = unit
    if ci is not None:
        row["ci"] = ci
    if method is not None:
        row["method"] = method
    for key, val in extra.items():
        if val is not None:
            row[key] = val
    return row


def write_brief(path, s):
    """Scientific brief. Every numeral is taken from the stats dict that is also stored in result.json."""
    ct = {row["country"]: row for row in s["countries"]}
    lines = []
    a = lines.append
    a("# Spread of the giant African snail in Latin American GBIF records")
    a("")
    a("## Question")
    a("")
    a(s["question"])
    a("")
    a("This is an exploratory description of GBIF detections. It is not a confirmatory estimate of biological spread speed, and it does not test a pre-registered decision rule. The lead number is one ordinary-least-squares slope of the georeferenced cumulative maximum, with a dataset-cluster interval, after a Unix-epoch event date has been excluded. That slope is a linear summary of a staircase. It is not a crawling speed.")
    a("")
    a("## Why it matters for Latin America")
    a("")
    a("*Lissachatina fulica* is a large terrestrial snail, an agricultural pest, and an intermediate host of *Angiostrongylus*, including the rat lungworm. Agricultural and public-health agencies use first-detection timelines to decide where surveillance is late and where a country still has no corroborated record. GBIF is the open occurrence layer those timelines are often drawn from, so the dating and the spatial envelope need to be stated with the sampling process attached.")
    a("")
    a("## Pre-registered hypothesis")
    a("")
    a("None. This brief is exploratory and not pre-registered. A `prereg.json` was not written before the analysis, and METHODS.md forbids backfilling one afterwards, so none is added in this revision. Every threshold below was analyst-selected on this extract: a country-year is called established at "
      f"{s['established_n']} records, an isolated first year is {s['singleton_n']} record followed by a gap of at least {s['gap_years']} years, a long step is an increase of at least {s['jump_km']} km, coordinate uncertainty is screened at {s['unc_max_m']} m with tighter screens at {s['unc25_m']} m and {s['unc10_m']} m, Galápagos coordinates are those with Ecuador longitude west of {s['galapagos_lon_cut']}, and a stated-year literature anchor is called contemporaneous when the GBIF year is within {s['lit_tol']} years on either side. Those knobs are reported as sensitivities, not as a registered test.")
    a("")
    a(f"A future confirmatory replication should register this rule before seeing a new extract. Exclude event dates whose verbatim text is the Unix epoch, keep the fulica name rule, and compute the hull on mainland coordinates (Ecuador longitude at or east of {s['galapagos_lon_cut']}). Confirm the claim only if the dataset-cluster interval for the OLS slope lies entirely above 0, the year-unit Theil–Sen interval on the same series also lies entirely above 0, and the leave-one-record scenario width is smaller than the dataset-cluster half-width (here {s['cluster_half_width']} km/yr). Literature agreement, separately, requires every stated-year anchor to fall within {s['lit_tol']} years on either side of the GBIF year, with decade-only introduction anchors excluded from that count. This run does not apply that rule as a test that was registered in advance.")
    a("")
    a("## Data")
    a("")
    a(f"Backbone match of \"Lissachatina fulica\" returned accepted species usageKey {s['taxon_key']} (*Lissachatina fulica* (Bowdich, {s['authority_year']}); matchType EXACT; confidence {s['match_confidence']}). \"Achatina fulica\" matched synonym usageKey {s['synonym_key']} with acceptedUsageKey {s['taxon_key']}. Occurrence searches used `taxonKey={s['taxon_key']}`, which includes that synonym and other backbone synonyms. {s['n_not_fulica']} Cuban records of *Achatina fasciata* also fall inside that taxon key: {s['n_fasciata_dated']} dated {s['fasciata_year']} without coordinates, and {s['n_fasciata_undated']} undated, of which {s['n_fasciata_coord']} has coordinates. None contain the epithet fulica, and the name rule removes all {s['n_not_fulica']}.")
    a("")
    a("Queries, all against `https://api.gbif.org/v1`:")
    a("")
    a("- `species/match?name=Lissachatina%20fulica` and `species/match?name=Achatina%20fulica`.")
    a(f"- `occurrence/search?taxonKey={s['taxon_key']}&country=<ISO2>` for each of {', '.join(SCOPE)}. Combined count {s['n_scope']}.")
    a(f"- `occurrence/search?taxonKey={s['taxon_key']}&country=<ISO2 list>&hasCoordinate=true`, paged with `search_all`. Count {s['n_coord']}.")
    a(f"- The same without coordinates (`hasCoordinate=false`). Count {s['n_nocoord']}.")
    a(f"- `occurrence/search?taxonKey={s['taxon_key']}` global count {s['n_global']}.")
    a(f"- Background effort, one country at a time: `occurrence/search?orderKey={ORDER_STYLO}&country=<ISO2>&facet=year&facetLimit={s['facet_limit']}&limit=0` (Stylommatophora) and the same with `classKey={CLASS_GASTRO}` (Gastropoda). Basis splits repeat the Stylommatophora facet with `basisOfRecord=HUMAN_OBSERVATION` and `basisOfRecord=PRESERVED_SPECIMEN` at `facetLimit={s['facet_limit_basis']}`.")
    a("")
    a(f"Of the {s['n_scope']} scoped taxon-key records, {s['n_inat']} are in dataset `{INAT}` (iNaturalist research-grade observations), a share of {s['inat_share']} (Wilson {s['ci_level']}% interval {s['inat_share_ci'][0]} to {s['inat_share_ci'][1]}). Basis of record on the scoped set is human observation {s['n_human']} and preserved specimen {s['n_preserved']}. The snapshot includes {s['n_2026']} taxon-key records dated {s['y_partial']}; that year was not finished at retrieval, so regressions and effort pools stop at {s['y_end']}. Retrieval timestamps are in `result.json`.")
    a("")
    a(f"One scoped row is a Unix-epoch event date and is excluded from the chronology and from the envelope before any other rule. GBIF {s['epoch_gbif']}, {s['epoch_state']}, latitude {s['epoch_lat']}, longitude {s['epoch_lon']}, coordinate uncertainty {s['epoch_unc']} m, eventDate {s['epoch_event']}, verbatimEventDate \"{s['epoch_verbatim']}\", photo created {s['epoch_photo']}, dateIdentified {s['epoch_identified']}. That verbatim string is the Unix epoch rendered in UTC−5, the same instant as the photo timestamp. It is not a {s['epoch_year']} field detection. {s['n_isolated']} isolated first years remain after that exclusion.")
    a("")
    a("## Method")
    a("")
    a(f"Country first-year. A record counts if `countryCode` is in the scope list, `occurrenceStatus` is not ABSENT, `basisOfRecord` is not FOSSIL_SPECIMEN, the scientific name contains \"fulica\", the event date is not a Unix-epoch null, and the issues do not include TAXON_MATCH_HIGHERRANK. The first year is the minimum interpreted `year`. A country is treated as established in the first calendar year with at least {s['established_n']} such records. A first year is flagged as isolated when it has {s['singleton_n']} record and the next year in that country is at least {s['gap_years']} years later. A singleton with no coordinates whose publishing country is not the recorded country is an unverified country assignment. Countries whose only records fail the name rule are reported as having no accepted record.")
    a("")
    a(f"Georeferenced envelope. Starting from the name-matched records, the front retains points with coordinates inside a fixed national bounding box, with none of the coordinate issues COUNTRY_COORDINATE_MISMATCH, CONTINENT_COORDINATE_MISMATCH, ZERO_COORDINATE, COORDINATE_INVALID, COORDINATE_OUT_OF_RANGE, or PRESUMED_NEGATED_LONGITUDE, and with year at most {s['y_end']}. Isolated first years are removed before the origin is chosen. The origin is the arithmetic mean of decimalLatitude and decimalLongitude in the earliest remaining year. For each later year the statistic is the maximum haversine distance, Earth radius {s['earth_km']} km, from that fixed origin to any retained point with year less than or equal to the focal year. The implied rate is the ordinary-least-squares slope of that cumulative maximum on years since the origin year. The first year is not forced through zero, because the first-year points are already separated. A Theil–Sen slope is fit to the same year series. Hull area is computed on the mainland subset, dropping Ecuador points with longitude west of {s['galapagos_lon_cut']} (Galápagos), in a Lambert azimuthal equal-area projection centred on the origin. Area includes ocean; it is an envelope, not occupied land.")
    a("")
    a(f"Uncertainty. The sampling interval for the OLS slope resamples clusters, not rows. Three units are used, each with {s['n_boot']} replicates: locality-year (locality text of at least {s['locality_min']} characters, otherwise a {s['cell_deg']}-degree cell) within country; dataset × country × year; and datasetKey. The widest of the three is the headline interval. A replicate is kept when it still has at least {s['boot_min_points']} points and {s['boot_min_years']} distinct years. The interval is the {s['pct_lo']} and {s['pct_hi']} percentiles. Path bands are drawn only where at least {s['path_min_frac']} of replicates have a finite distance. A row bootstrap (seed {s['boot_seed']}) is retained only as a comparison. The Theil–Sen interval resamples the {s['theil_n']} calendar years of the already computed staircase (seed {s['theil_seed']}); it describes the line, not the occurrence sample. Cumulative maxima and hull area are reported with a one-sided lower bound and no upper sampling limit, because a resample of the observed coordinates cannot create a new extreme. Effort folds resample the {s['n_scope_countries']} scope countries. A row-wise coordinate permutation ({s['n_perm']} shuffles, seed {s['perm_seed']}) is a diagnostic of spatial structure. Its null SD is {s['null_sd']} km/yr. It is not the interval on the slope. Locality text is filled on {s['n_loc_front']} of the {s['n_front']} envelope points.")
    a("")
    a(f"Literature triangulation. Eight OpenAlex queries (`search_works`, {s['n_search_queries']} queries, {s['n_search_hits']} distinct DOI hits) were used to locate chronology papers. Anchor DOIs had to appear in those hits. Titles were checked with `verify_citations` ({s['n_verified']} verified). A phrase had to occur in the OpenAlex abstract before a stated year was used. Publication years are OpenAlex `publication_year`. Two comparisons are kept separate. Contemporaneous means the absolute lag is at most {s['lit_tol']} years, and only for anchors that state a year or an explicit years-before-publication approximation. Not-earlier means the GBIF year is at least as recent as the literature year minus {s['lit_tol']}. Publication-year anchors are not collection dates and are not in the pass count. The decade introduction anchor is not in the pass count. Positive lags mean GBIF is later. Establishment lag uses the first year with at least {s['established_n']} records.")
    a("")
    a(f"Effort. For each country-year the denominator is the GBIF year facet of Stylommatophora (`orderKey={ORDER_STYLO}`), and secondarily of Gastropoda (`classKey={CLASS_GASTRO}`). The numerator is taxon-key records with an interpreted year, including the {s['n_not_fulica']} *A. fasciata* rows, so that it matches the facet. Shares are pooled for {s['early0']}–{s['early1']} and {s['late0']}–{s['late1']}. The sampling interval resamples countries. A record-level Wilson interval is stored beside it and is not used as the uncertainty. A country's land-snail sampling onset is the first year with at least {s['effort_year_n']} dated Stylommatophora records.")
    a("")
    a("Brazilian locality text. Preserved specimens from 2000–2004 often have `stateProvince` and `locality` but no coordinates. States were compared after stripping accents and case. Those strings are not turned into coordinates.")
    a("")
    a("## Results")
    a("")
    a(f"{s['n_countries_present']} of the {s['n_scope_countries']} countries have at least one name-matched record (proportion {s['present_proportion']}; Wilson interval {s['present_ci'][0]} to {s['present_ci'][1]}). Of those, {s['n_verified_present']} have a verified country assignment (proportion {s['verified_proportion']}; Wilson interval {s['verified_ci'][0]} to {s['verified_ci'][1]}). Guatemala and Costa Rica have none. {s['n_established']} countries reach a calendar year with at least {s['established_n']} records. {s['n_singleton_countries']} countries are singletons. Dated name-matched records in the table sum to {s['n_dated_qc']}. The other scoped rows are {s['n_undated']} undated specimens, {s['n_fasciata_dated']} dated *A. fasciata* record, and the {s['epoch_n']} excluded epoch row.")
    a("")
    a("| Country | Dated name-matched records | First year | n in that year | First year with ≥3 | First year kept in the envelope | Flag |")
    a("| --- | --- | --- | --- | --- | --- | --- |")
    for code in SCOPE:
        row = ct[code]
        flag = []
        if row["first_year"] is None:
            flag.append("no records")
        if row.get("unverified"):
            flag.append("unverified country assignment")
        elif row["singleton"]:
            flag.append("singleton")
        if row["isolated"]:
            flag.append("isolated first year")
        fy = "—" if row["first_year"] is None else str(row["first_year"])
        est = "—" if row["established_year"] is None else str(row["established_year"])
        geo = "—" if row["first_geo_year"] is None else str(row["first_geo_year"])
        a(f"| {row['name']} | {row['n_qc']} | {fy} | {row['n_first']} | {est} | {geo} | {', '.join(flag) if flag else 'repeated records'} |")
    a("")
    a(f"Colombia's first accepted name-matched year is {s['co_year']} (n={s['co_n_first']}), a {s['co_basis']} at {s['co_state']}, eventDate {s['co_event']}, latitude {s['co_lat']}, longitude {s['co_lon']}, GBIF {s['co_gbif']}, institution {s['co_institution']}. The next Colombian year is {s['co_second']} (gap {s['co_gap']}). The first Colombian year with at least {s['established_n']} records is later than {s['co_year']}; the establishment lag against the {s['co_alert_year']} alert is {s['co_established_lag']} years. Mexico {s['mx_year']} is an unverified country assignment: locality \"{s['mx_locality']}\", publishing country {s['mx_publishing_country']}, institution {s['mx_institution']}, GBIF {s['mx_gbif']}, no coordinates, and no later Mexican record. Brazil's first records are {s['br_year']} (n={s['br_n_first']}), both preserved specimens without coordinates, in stateProvince Bahia and Ceará. Brazil first reaches {s['established_n']} records in a year in {s['br_established']}.")
    a("")
    a(f"The distance series is a staircase. The origin year is {s['t0']}, the centroid of {s['n_origin']} points at latitude {s['olat']}, longitude {s['olon']} ({s['origin_states']}). Those two points are {s['origin_unc_text']}. From the origin year, maximum distance is {s['d_t0']} km. Later steps of at least {s['jump_km']} km are: {s['staircase_text']}. After the last of those steps, in {s['plateau_y0']}, the cumulative maximum is {s['plateau_d0']} km. By {s['plateau_y1']} it is {s['plateau_d1']} km, a change of {s['plateau_delta']} km over {s['plateau_span']} years. The {s['y_end']} maximum is {s['end_d']} km, with a one-sided cluster lower bound of {s['end_d_lower']} km and no upper sampling limit. {s['n_gal_envelope']} Galápagos points ({s['gal_by_year_text']}) reach at most {s['gal_max_d']} km from the centroid, so they do not set that maximum. The linear summary evaluated at {s['y_end']} is {s['ols_end_km']} km, which sits {s['ols_overshoot_km']} km above the observed maximum.")
    a("")
    a(f"The OLS slope of that staircase is {s['slope']} km/yr (R2 {s['r2']}; n={s['n_front']}). The sampling interval is the widest cluster bootstrap, {s['headline_label']} (seed {s['headline_seed']}, {s['headline_n_clusters']} clusters, {s['headline_n_kept']} replicates kept): {s['slope_cluster_ci'][0]} to {s['slope_cluster_ci'][1]} km/yr, width {s['cluster_width']}. That interval is the uncertainty of the linear summary, and it is {s['width_ratio']} times the row interval ({s['slope_ci'][0]} to {s['slope_ci'][1]}, width {s['row_width']}, {s['n_boot_kept']} replicates). The three units were: {s['cluster_text']}. The Theil–Sen slope of the same {s['theil_n']} year steps is {s['theil_slope']} km/yr (year-unit interval {s['theil_ci'][0]} to {s['theil_ci'][1]}, seed {s['theil_seed']}, {s['theil_n_valid']} resamples). The OLS value lies inside that year-unit interval. Leave-one-record slopes, dropping either origin point or the farthest point, run from {s['leave_low']} to {s['leave_high']} km/yr (width {s['leave_width']}).")
    a("")
    a(f"The mainland hull in {s['y_end']} is {s['end_area']} km² (n={s['mainland_n']}; one-sided lower bound {s['mainland_area_lower']} km², seed {s['area_boot_seed']}, {s['n_boot_area']} replicates). The hull that also includes the Galápagos points is {s['end_area_with_galapagos']} km² (relative change {s['rel_hull']}). The mainland distance slope is {s['mainland_slope']} km/yr and the {s['y_end']} distance is {s['mainland_end_d']} km (relative change {s['rel_main']}).")
    a("")
    a(f"Non-iNaturalist outcome, reported separately. Dropping dataset `{INAT}` leaves {s['n_noninat']} georeferenced points in {s['noninat_countries']}. The slope is {s['noninat_slope']} km/yr (R2 {s['noninat_r2']}; origin {s['noninat_t0']}; {s['y_end']} distance {s['noninat_end_d']} km). The dataset-cluster interval (seed {s['noninat_cluster_seed']}, {s['noninat_n_clusters']} clusters) is {s['noninat_cluster_ci'][0]} to {s['noninat_cluster_ci'][1]} km/yr. The permutation null SD on that subset is {s['noninat_null_sd']} km/yr ({s['noninat_null_n']} finite permutations). Countries that leave the coordinate set are {s['lost_countries']}. Caribbean and southern-cone steps are not in this outcome.")
    a("")
    a(f"Inside Brazil the same estimator, using only Brazilian points, gives {s['br_slope']} km/yr (dataset-cluster interval {s['br_cluster_ci'][0]} to {s['br_cluster_ci'][1]}, seed {s['br_cluster_seed']}, {s['br_n_clusters']} clusters; R2 {s['br_r2']}; n={s['br_n']}; distance in {s['y_end']} {s['br_end_d']} km). In {s['early_state_y0']}–{s['early_state_y1']}, {s['n_ungeoref_early_br']} preserved Brazilian records lack coordinates and already name {s['n_states_early']} states: {s['states_early_text']}. {s['state_lag_text']}")
    a("")
    a(f"Effort. Every country with a name-matched *L. fulica* record already had a year with at least {s['effort_year_n']} dated Stylommatophora records by {s['latest_effort_onset']}, and the smallest gap from that onset year to the first *L. fulica* year is {s['min_lag']} years (median {s['median_lag']}, country-resample interval {s['median_lag_ci'][0]} to {s['median_lag_ci'][1]}, n={s['n_lag_countries']} countries). Paraguay never reaches {s['effort_year_n']} Stylommatophora records in a single year (dated total {s['py_stylo']}) and is excluded from that median. Guatemala has {s['gt_stylo']} dated Stylommatophora records ({s['gt_stylo_late']} in {s['late0']}–{s['late1']}) and no *L. fulica*. Costa Rica has {s['cr_stylo']} ({s['cr_stylo_late']} in {s['late0']}–{s['late1']}) and none. Mexico has {s['mx_stylo_late']} dated Stylommatophora records in {s['late0']}–{s['late1']} and no verified *L. fulica* in that window.")
    a("")
    a(f"The share of taxon-key records among dated Stylommatophora records goes from {s['all_share']['per1000_early']} per 1000 in {s['early0']}–{s['early1']} ({s['all_share']['k1']} / {s['all_share']['n1']}; country interval {s['all_share']['per1000_early_cluster_ci'][0]} to {s['all_share']['per1000_early_cluster_ci'][1]}) to {s['all_share']['per1000_late']} per 1000 in {s['late0']}–{s['late1']} ({s['all_share']['k2']} / {s['all_share']['n2']}; country interval {s['all_share']['per1000_late_cluster_ci'][0]} to {s['all_share']['per1000_late_cluster_ci'][1]}). The fold change is {s['all_share']['fold']} (country interval {s['all_share']['fold_cluster_ci'][0]} to {s['all_share']['fold_cluster_ci'][1]}, seed {s['all_share']['fold_cluster_seed']}, {s['all_share']['n_fold_kept']} resamples kept, n={s['all_share']['n_countries']} countries). The record-level Wilson interval on that fold, {s['all_share']['fold_ci'][0]} to {s['all_share']['fold_ci'][1]}, treats each occurrence as an independent trial and is not the sampling interval. A year-unit bootstrap of the same fold gives {s['all_share']['fold_year_ci'][0]} to {s['all_share']['fold_year_ci'][1]} ({s['all_share']['n_year_fold_kept']} kept). Human-observation shares are {s['ho_share']['per1000_early']} then {s['ho_share']['per1000_late']} per 1000, fold {s['ho_share']['fold']} (country interval {s['ho_share']['fold_cluster_ci'][0]} to {s['ho_share']['fold_cluster_ci'][1]}). Preserved-specimen shares are {s['pr_share']['per1000_early']} then {s['pr_share']['per1000_late']} per 1000, fold {s['pr_share']['fold']} (country interval {s['pr_share']['fold_cluster_ci'][0]} to {s['pr_share']['fold_cluster_ci'][1]}; counts {s['pr_share']['k1']} / {s['pr_share']['n1']} then {s['pr_share']['k2']} / {s['pr_share']['n2']}). Using all Gastropoda as the denominator, the share moves from {s['ga_share']['per1000_early']} to {s['ga_share']['per1000_late']} per 1000 (fold {s['ga_share']['fold']}, country interval {s['ga_share']['fold_cluster_ci'][0]} to {s['ga_share']['fold_cluster_ci'][1]}). That class mix is inflated by marine collections and is not the preferred control.")
    a("")
    a(f"Read as a surveillance timeline, repeated records start in Brazil in {s['br_year']}. Colombia's accepted first year is the {s['co_year']} Humboldt specimen, not the excluded epoch row. First georeferenced years include Ecuador {ct['EC']['first_geo_year']}, Venezuela {ct['VE']['first_geo_year']}, Peru {ct['PE']['first_geo_year']}, Argentina {ct['AR']['first_geo_year']}, Cuba {ct['CU']['first_geo_year']}, and the Dominican Republic {ct['DO']['first_geo_year']}. Paraguay {s['py_year']} and Panama {s['pa_year']} are single points. The {s['t0']} origin points lie in {s['origin_states']}. The OLS slope of {s['slope']} km/yr and the Theil–Sen slope of {s['theil_slope']} km/yr are summaries of the coordinate staircase. Neither is a crawling speed. Dominican Republic and Cuba steps are iNaturalist coordinates and are not in the non-iNaturalist outcome.")
    a("")
    a("## Sensitivity & triangulation")
    a("")
    a(f"The Unix-epoch row is a data-quality exclusion, not an alternative origin. Retaining it as a {s['epoch_year']} detection does not hold ({s['holds_epoch']}).")
    a("")
    a(f"Require at least {s['established_n']} georeferenced records in a country-year before those points enter the envelope. The origin year moves to {s['est_t0']}, the slope is {s['est_slope']} km/yr (dataset-cluster interval {s['est_slope_ci'][0]} to {s['est_slope_ci'][1]}; R2 {s['est_r2']}; n={s['est_n']}), and the {s['y_end']} distance is {s['est_end_d']} km. Relative change {s['rel_est']}. This check holds ({s['holds_established']}).")
    a("")
    a(f"Drop dataset `{INAT}`. This is a separate outcome, not a claim that the regional staircase survives. {s['n_noninat']} points remain in {s['noninat_countries']}, slope {s['noninat_slope']} km/yr, cluster interval {s['noninat_cluster_ci'][0]} to {s['noninat_cluster_ci'][1]}, null SD {s['noninat_null_sd']}. The countries that disappear are {s['lost_countries']}. The regional outer front does not hold ({s['holds_noninat']}).")
    a("")
    a(f"Leave-one-record width on the cleaned series is {s['leave_width']} km/yr, from {s['leave_low']} to {s['leave_high']}, against a dataset-cluster half-width of {s['cluster_half_width']}. This check holds ({s['holds_leave']}). Theil–Sen on the year steps is {s['theil_slope']} km/yr, interval {s['theil_ci'][0]} to {s['theil_ci'][1]}. This check holds ({s['holds_theil']}).")
    a("")
    a(f"Drop the {s['n_gal_envelope']} Galápagos points. The distance slope's relative change is {s['rel_main']} and the {s['y_end']} distance is {s['mainland_end_d']} km. This check holds ({s['holds_gal_distance']}). The hull area moves from {s['end_area']} km² on the mainland to {s['end_area_with_galapagos']} km² with the archipelago included (relative change {s['rel_hull']}). Using the inclusive hull as the mainland area does not hold ({s['holds_hull']}).")
    a("")
    a(f"Extend the series through the partial year {s['y_partial']}. The slope is {s['y2026_slope']} km/yr (dataset-cluster interval {s['y2026_slope_ci'][0]} to {s['y2026_slope_ci'][1]}; {s['y_partial']} distance {s['y2026_end_d']} km; n={s['y2026_n']}). Relative change {s['rel_2026']}, compared with {s['rel_partial_rule']}. This check holds ({s['holds_2026']}).")
    a("")
    a(f"Drop georeferenced points whose coordinateUncertaintyInMeters is above {s['unc_max_m']} m ({s['n_high_unc']} points removed). The slope is {s['unc_slope']} km/yr (n={s['unc_n']}). Relative change {s['rel_unc']}, compared with {s['rel_unc_rule']}. This screen does not reach the origin point at 23670 m. This check holds ({s['holds_unc']}). A 25000 m screen removes {s['n_unc25']} points and leaves the slope at {s['unc25_slope']} km/yr (dataset-cluster interval {s['unc25_slope_ci'][0]} to {s['unc25_slope_ci'][1]}). This check holds ({s['holds_unc25']}). A 10000 m screen removes {s['n_unc10']} points, including that origin point, and the slope is {s['unc10_slope']} km/yr (dataset-cluster interval {s['unc10_slope_ci'][0]} to {s['unc10_slope_ci'][1]}; relative change {s['rel_unc10']}). This check holds ({s['holds_unc10']}).")
    a("")
    a(f"Cluster versus row resampling. The headline cluster interval is {s['slope_cluster_ci'][0]} to {s['slope_cluster_ci'][1]} and the row interval is {s['slope_ci'][0]} to {s['slope_ci'][1]} (width ratio {s['width_ratio']}). An interval lying above 0 holds ({s['holds_cluster']}). The row interval is not the headline uncertainty. The coordinate-permutation null SD is {s['null_sd']} km/yr (null median {s['null_median']}, null percentile range {s['null_ci'][0]} to {s['null_ci'][1]}, add-one upper-tail probability {s['p_high']} on {s['n_perm_ok']} finite permutations). That probability is a diagnostic that early years are spatially tighter than a shuffle of the final cloud. It is not a test of spread speed.")
    a("")
    a(f"The country-resample interval for the Stylommatophora fold is {s['all_share']['fold_cluster_ci'][0]} to {s['all_share']['fold_cluster_ci'][1]}. An interval lying above 1 holds ({s['holds_fold']}). The year-unit interval is {s['all_share']['fold_year_ci'][0]} to {s['all_share']['fold_year_ci'][1]}. This check holds ({s['holds_year_fold']}).")
    a("")
    a(f"Literature anchors against GBIF first years. The five point-year lags are {s['lit_lags_text']} (median {s['lit_median_lag']}, minimum {s['lit_lag_min']}, maximum {s['lit_lag_max']}). The two-sided rule, on stated-year and approximate-arrival anchors only, passes for {s['n_pass_contemp']} of {s['n_contemp']}. The one-sided not-earlier count on that set is {s['n_not_earlier']} of {s['n_contemp']}. Contemporaneous agreement does not hold ({s['holds_literature']}).")
    a("")
    a("| Anchor | Literature year | GBIF year | Lag | Year with ≥3 records | Establishment lag | In the contemporaneous count |")
    a("| --- | --- | --- | --- | --- | --- | --- |")
    for anc in s["anchors"]:
        if anc["kind"] == "decade":
            lit = f"{anc['decade_start']}–{anc['decade_end']}"
        elif anc["lit_year"] is None:
            lit = "—"
        else:
            lit = str(anc["lit_year"])
        lag = "—" if anc["lag_filtered"] is None else str(anc["lag_filtered"])
        est_y = "—" if anc["gbif_established"] is None else str(anc["gbif_established"])
        est_lag = "—" if anc["lag_established"] is None else str(anc["lag_established"])
        if anc["in_contemp"]:
            flag = "yes" if anc["pass_contemp"] else "no"
        else:
            flag = "excluded"
        gbif_y = "—" if anc["gbif_filtered"] is None else str(anc["gbif_filtered"])
        a(f"| {anc['short']}, {anc['country']}, {anc['role']} | {lit} | {gbif_y} | {lag} | {est_y} | {est_lag} | {flag} |")
    a("")
    a(f"Colombia's first accepted year matches the {s['co_alert_year']} alert (lag {s['co_lag']}) and the two-sided flag is {s['co_pass_contemp']}, while the year with at least {s['established_n']} records lags that alert by {s['co_established_lag']} years. The Brazilian introduction anchor is a decade, {s['br_decade_start']}–{s['br_decade_end']}; the GBIF first year {s['br_year']} is {s['br_decade_lag']} years after {s['br_decade_end']}. Reading the {s['t0']}–{s['y_end']} slope as spread since introduction does not hold ({s['holds_as_introduction']}), because the coordinate origin {s['t0']} is after that decade. The Thiengo record has an empty OpenAlex abstract (the relevance line states the cached title only).")
    a("")
    a("## Limitations")
    a("")
    a(f"This brief is exploratory and not pre-registered. Confidence is {s['confidence']}. The thresholds {s['established_n']}, {s['gap_years']}, {s['jump_km']}, {s['unc_max_m']}, {s['unc25_m']}, {s['unc10_m']}, {s['galapagos_lon_cut']} and {s['lit_tol']} were analyst-selected. Backbone names submitted to GBIF matched {s['n_names_matched']} of {s['n_names_submitted']} (Lissachatina fulica and Achatina fulica); {s['n_names_failed']} failed to map. The {s['n_not_fulica']} Achatina fasciata rows are a taxon-key contamination, removed by the name rule, not a failed map.")
    a("")
    a("GBIF records follow roads, cities, reserves, and, after 2015, the iNaturalist observer network. A first year is a digitising or photographing year. It is not an introduction year. Brazilian museum lots from 2000 already name states that the coordinate envelope reaches only later. The literature comparison is the second source. No occurrence database independent of GBIF was re-downloaded. Several countries in the scope list have no dated anchor in the abstracts that the searches returned. Publication-year anchors are not collection dates, and the Ecuador anchor is an approximation from one reserve paper.")
    a("")
    a(f"The OLS interval {s['slope_cluster_ci'][0]} to {s['slope_cluster_ci'][1]} is the uncertainty of a straight line through a staircase that changes by only {s['plateau_delta']} km from {s['plateau_y0']} to {s['plateau_y1']}. The Theil–Sen slope, {s['theil_slope']} km/yr, is lower because many late pairs are flat. Hull-area uncertainty is a one-sided lower bound from a row bootstrap of mainland points, not a dataset-cluster interval. Locality text is present on only {s['n_loc_front']} envelope points, so locality-year clustering mostly uses {s['cell_deg']}-degree cells. The leave-one-record width is {s['leave_width']} km/yr.")
    a("")
    a(f"iNaturalist supplies {s['inat_share']} of scoped taxon-key records. The human-observation fold is {s['ho_share']['fold']} (country interval {s['ho_share']['fold_cluster_ci'][0]} to {s['ho_share']['fold_cluster_ci'][1]}). The preserved-specimen fold is {s['pr_share']['fold']} (country interval {s['pr_share']['fold_cluster_ci'][0]} to {s['pr_share']['fold_cluster_ci'][1]}, late numerator {s['pr_share']['k2']}). A giant, conspicuous snail is over-represented in photograph streams relative to the rest of Stylommatophora, so the human-observation fold is not clean evidence of a population increase. Dominican Republic, Cuba, Peru, Argentina, Paraguay and Panama coordinates in the outer staircase are inside the iNaturalist dataset.")
    a("")
    a(f"The linear summary, at {s['y_end']}, sits {s['ols_overshoot_km']} km above the observed maximum of {s['end_d']} km. Those long steps are the pattern expected from human transport, including trade and accidental carriage. Hull area counts sea as well as land. Rectangular country filters can drop coastal points that fall just outside the box; in this extract {s['n_out_of_box']} coordinate fell outside its country box (latitude {s['outlier_lat']}). The Ecuador box extends west of {s['galapagos_lon_cut']} so that the archipelago is not silently deleted; those points are counted and then removed from the hull.")
    a("")
    a(f"`establishmentMeans` is filled as introduced on {s['n_introduced']} of the coordinate records. iNaturalist rows in this extract are flagged wild in a captive/cultivated extension, but that flag is not a survey of farms or pet shops. Undated specimens ({s['n_undated']} scoped taxon-key records, all preserved) never enter a year facet or the envelope. Year facets for Gastropoda are noisy because marine datasets dominate some country-years. Paraguay's single record sits in a country that still lacks a dense land-snail series. The Argentina {s['ar_stated_year']} detection year is taken from a distribution note carried on Zenodo, read next to the {s['ar_paper_year']} peer-reviewed first-record paper. The Ecuador year is an approximation (publication year minus {s['ec_years_before']}). The Colombia alert paper is the DOI {s['co_doi']}.")
    a("")
    a("## Related work")
    a("")
    a(f"Eight DOI-verified works were kept from the OpenAlex searches ({s['n_verified']} of {s['n_verified']} verified). A pass in the table means the GBIF year is within {s['lit_tol']} years of a stated or approximate detection year. It does not mean GBIF dates the introduction. Anchors marked excluded are a decade, a publication year, or a paper with no numeric year in the cached abstract.")
    a("")
    for anc in s["anchors"]:
        authors = ", ".join(anc["authors"][:3])
        a(f"- {authors} ({anc['publication_year']}). {anc['title']}. https://doi.org/{anc['doi']}. {anc['relevance']}")
    a("")
    a("## What would change our mind")
    a("")
    a(f"A specimen with a collection date before {s['t0']} that is not a Unix-epoch timestamp would move the origin and would likely lower the post-{s['t0']} slope. Coordinates on the {s['early_state_y0']}–{s['early_state_y1']} Museu Nacional lots, especially Ceará and Mato Grosso, would show that the southeastern {s['t0']} centroid is a georeferencing gap. A pre-{s['t0']} georeferenced cluster in Ecuador, the Dominican Republic, Cuba, or Argentina would do the same to the staircase. Conversely, if non-iNaturalist coordinates from before {s['jump_do_year']} already reached the Dominican Republic or Cuba, those later steps would be a digitising delay. Several independent records from Guatemala or Costa Rica, which already have {s['gt_stylo']} and {s['cr_stylo']} dated land-snail records, would remove those countries from the zero list. A preserved-specimen fold near the human-observation fold of {s['ho_share']['fold']}, with a late numerator much larger than {s['pr_share']['k2']}, would make the post-2015 increase harder to explain as platform composition alone. A dataset-cluster interval on the OLS slope that included 0 would remove the claim that the coordinate envelope expanded. A second georeferenced Mexican record would clear the unverified flag on the {s['mx_year']} lot.")
    a("")
    a("## Next steps")
    a("")
    a(f"Georeference the Museu Nacional/UFRJ Mollusca lots for {s['early_state_y0']}–{s['t0']} and recompute the envelope with those coordinates included. Keep the epoch-dated GBIF {s['epoch_gbif']} row out of any timeline. Keep within-Brazil filling and between-country jumps as separate series. Compare the GBIF zeros in Guatemala and Costa Rica, and the unverified Mexico {s['mx_year']} lot, with national plant-protection interception lists, which are outside GBIF. Repeat the share calculation on a hand-curated land-snail subset that down-weights easily identified large species.")
    a("")
    a("## Revision notes")
    a("")
    a(f"The Unix-epoch iNaturalist row (verbatim event date {s['epoch_verbatim']}, photo timestamp {s['epoch_photo']}, identification {s['epoch_identified']}) is excluded from the country chronology and from the envelope. Colombia's first accepted year is the {s['co_year']} Humboldt specimen. The previous two-origin scenario width is withdrawn; it was the gap between two regressions on different origins, one of them that null date. The lead number is the post-exclusion OLS slope and its dataset-cluster interval, with the dated steps and the post-2019 plateau stated first in the distance result. Theil–Sen and a leave-one-record width are reported on that cleaned series. Literature lags are listed in full; contemporaneous means a two-sided window on stated-year anchors, and the decade introduction anchor is not in the pass count. Establishment years are compared with the anchors separately. Galápagos rows are counted, the map labels them, and the hull is the mainland hull, with a one-sided lower bound. Country counts and proportions are separate findings. Effort intervals resample countries rather than treating occurrence rows as independent trials. Mexico is marked as an unverified country assignment, and the first-year figure no longer draws a line across an isolated gap. The brief stays exploratory: no preregistration was backfilled, and a confirmatory rule is stated for a future replication.")
    a("")
    path.write_text("\n".join(lines), encoding="utf-8")

def audit_numbers(brief_text, result_text):
    """Every digit token in the brief must occur as a substring of result.json."""
    import re
    missing = []
    for token in re.findall(r"\d+(?:\.\d+)?", brief_text):
        if token not in result_text:
            missing.append(token)
    return missing


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    t_start = time.perf_counter()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    # Sanity check on the distance helper. One degree of longitude at the equator.
    eq = float(haversine(0.0, 0.0, 0.0, 1.0))
    if not 110.0 < eq < 112.0:
        raise RuntimeError(f"haversine failed: {eq}")

    gbif = GBIF()
    match_l = gbif.match("Lissachatina fulica")
    match_a = gbif.match("Achatina fulica")
    if match_l.get("usageKey") != TAXON_KEY or match_a.get("acceptedUsageKey") != TAXON_KEY:
        raise RuntimeError(f"unexpected backbone match: {match_l.get('usageKey')} {match_a.get('acceptedUsageKey')}")

    print("counting and downloading occurrences", flush=True)
    n_global = gbif.count(taxonKey=TAXON_KEY)
    n_scope = gbif.count(taxonKey=TAXON_KEY, country=SCOPE)
    n_coord = gbif.count(taxonKey=TAXON_KEY, country=SCOPE, hasCoordinate=True)
    n_nocoord = gbif.count(taxonKey=TAXON_KEY, country=SCOPE, hasCoordinate=False)
    raw_coord = gbif.search_all(taxonKey=TAXON_KEY, country=SCOPE, hasCoordinate=True)
    raw_nocoord = gbif.search_all(taxonKey=TAXON_KEY, country=SCOPE, hasCoordinate=False)
    records = []
    seen = set()
    for raw in raw_coord + raw_nocoord:
        rec = parse_record(raw)
        if rec is None or rec["gbif"] in seen:
            continue
        seen.add(rec["gbif"])
        rec["has_coord"] = rec["lat"] is not None and rec["lon"] is not None
        records.append(rec)
    records.sort(key=lambda r: (r["gbif"] is None, r["gbif"]))

    fasciata = [r for r in records if not r["fulica"]]
    n_not_fulica = len(fasciata)
    n_fasciata_dated = sum(1 for r in fasciata if r["year"] is not None)
    n_fasciata_undated = n_not_fulica - n_fasciata_dated
    n_fasciata_coord = sum(1 for r in fasciata if r["has_coord"])
    n_human = sum(1 for r in records if r["basis"] == "HUMAN_OBSERVATION")
    n_preserved = sum(1 for r in records if r["basis"] == "PRESERVED_SPECIMEN")
    n_inat = sum(1 for r in records if r["dataset"] == INAT)
    n_undated = sum(1 for r in records if r["year"] is None)
    n_introduced = sum(1 for r in records if r["has_coord"] and False)
    # establishmentMeans is not parsed into the slim record; count from raw coordinate set.
    n_introduced = sum(1 for raw in raw_coord if raw.get("establishmentMeans") == "introduced")
    n_2026 = sum(1 for r in records if r["year"] == 2026)
    epoch_rows = [r for r in records if r["epoch_null"]]
    if len(epoch_rows) != 1:
        raise RuntimeError(f"expected one Unix-epoch event date, found {len(epoch_rows)}")
    epoch = epoch_rows[0]
    if "Dec 31 1969" not in (epoch["verbatim"] or ""):
        raise RuntimeError("epoch row is missing the JavaScript Date(0) verbatim string")

    countries = first_year_table(records)
    by_code = {row["country"]: row for row in countries}

    geo = [r for r in records if geo_ok(r) and r["year"] <= 2026]
    front_rows, isolated_notes = drop_isolated_first_years([r for r in geo if r["year"] <= Y_END])
    # Keep a stable order for array alignment.
    front_rows.sort(key=lambda r: (r["year"], r["country"], r["gbif"]))
    lat, lon, year = as_arrays(front_rows)
    print(f"front points {len(front_rows)}; fitting observed series", flush=True)
    regional = series_from_arrays(lat, lon, year, Y_END, with_area=True)
    regional["countries"] = [r["country"] for r in align_rows_to_series(front_rows, Y_END)]
    # Distances on the series correspond to align_rows order, which matches front_rows
    # because front_rows were pre-filtered to year <= Y_END.
    if len(regional["countries"]) != len(regional["dist"]):
        raise RuntimeError("row/series alignment failed")
    jump_rows = align_rows_to_series(front_rows, Y_END)
    # Attach distances in series order. series_from_arrays filters year<=y_end but does not
    # reorder the input arrays before computing dist; dist aligns with the filtered input order.
    for rec, dist in zip(jump_rows, regional["dist"]):
        rec["dist"] = float(dist)
    jumps = []
    prev = -1e9
    by_year = defaultdict(list)
    for rec in jump_rows:
        by_year[rec["year"]].append(rec)
    for y, dmax in zip(regional["years"], regional["dmax"]):
        dmax = float(dmax)
        if dmax > prev + JUMP_KM:
            cand = by_year[int(y)]
            rec = max(cand, key=lambda r: r["dist"])
            jumps.append({
                "year": int(y),
                "dmax_km": rnd(dmax, 1),
                "country": rec["country"],
                "state": rec["state_raw"],
                "lat": rnd(rec["lat"], 3),
                "lon": rnd(rec["lon"], 3),
                "dataset": rec["dataset"],
                "n_year": len(cand),
                "basis": rec["basis"],
            })
            prev = dmax
        else:
            prev = max(prev, dmax)

    br_rows = [r for r in front_rows if r["country"] == "BR"]
    br_lat, br_lon, br_year = as_arrays(br_rows)
    brazil = series_from_arrays(br_lat, br_lon, br_year, Y_END, with_area=False)

    main_rows = [r for r in front_rows if not r["galapagos"]]
    main_lat, main_lon, main_year = as_arrays(main_rows)
    mainland = series_from_arrays(main_lat, main_lon, main_year, Y_END, with_area=True)
    gal_front = [r for r in front_rows if r["galapagos"]]
    regional["gal_lon"] = [r["lon"] for r in gal_front]
    regional["gal_lat"] = [r["lat"] for r in gal_front]

    print("bootstrap primary", flush=True)
    boot = bootstrap_paths(lat, lon, year, Y_END, N_BOOT, seed=42, with_area=False)
    print("bootstrap mainland hull", flush=True)
    boot_area = bootstrap_paths(main_lat, main_lon, main_year, Y_END, N_BOOT_AREA, seed=49, with_area=True)
    print("permutation", flush=True)
    perm = permutation_test(lat, lon, year, Y_END, regional["slope"], N_PERM, seed=43)

    cy = defaultdict(int)
    for rec in front_rows:
        cy[(rec["country"], rec["year"])] += 1
    est_rows = [r for r in front_rows if cy[(r["country"], r["year"])] >= ESTABLISHED_N]
    est = series_from_arrays(*as_arrays(est_rows), Y_END, with_area=False)
    non_rows = [r for r in front_rows if r["dataset"] != INAT]
    non = series_from_arrays(*as_arrays(non_rows), Y_END, with_area=False)
    base_for_2026, _ = drop_isolated_first_years([r for r in geo if r["year"] <= 2026])
    base_for_2026.sort(key=lambda r: (r["year"], r["country"], r["gbif"]))
    ser_2026 = series_from_arrays(*as_arrays(base_for_2026), 2026, with_area=False)

    def uncertainty_cut(max_m):
        kept = [r for r in front_rows if r["unc"] is None or r["unc"] <= max_m]
        removed = sum(1 for r in front_rows if r["unc"] is not None and r["unc"] > max_m)
        ser = series_from_arrays(*as_arrays(kept), Y_END, with_area=False)
        return kept, removed, ser

    unc_max = 100_000
    unc_rows, n_high_unc, unc = uncertainty_cut(unc_max)
    unc25_rows, n_unc25, unc25 = uncertainty_cut(25_000)
    unc10_rows, n_unc10, unc10 = uncertainty_cut(10_000)

    origin_rows = [r for r in front_rows if r["year"] == int(regional["t0"])]
    far_i = int(np.argmax(regional["dist"]))
    far_rec = front_rows[far_i]
    leave_rows = []
    seen_leave = set()
    for rec, role in [(r, "origin") for r in origin_rows] + [(far_rec, "farthest")]:
        if rec["gbif"] in seen_leave:
            continue
        seen_leave.add(rec["gbif"])
        ser = series_from_arrays(
            *as_arrays([r for r in front_rows if r["gbif"] != rec["gbif"]]), Y_END, with_area=False,
        )
        leave_rows.append({
            "gbif": int(rec["gbif"]),
            "role": role,
            "country": rec["country"],
            "state": rec["state_raw"],
            "unc": None if rec["unc"] is None else rnd(rec["unc"], 1),
            "slope": rnd(ser["slope"], 1),
            "end_d": rnd(ser["end_d"], 1),
            "t0": int(ser["t0"]),
        })

    print("cluster bootstrap", flush=True)
    cluster_summary, cluster_boots, headline_mode = cluster_suite(front_rows, Y_END, seed_base=52)

    def cluster_one(rows, y_end, seed):
        arr_lat, arr_lon, arr_year = as_arrays(rows)
        return bootstrap_cluster_paths(
            arr_lat, arr_lon, arr_year, cluster_ids_for(rows, headline_mode), y_end, N_BOOT, seed,
        )

    non_boot = cluster_one(non_rows, Y_END, 72)
    br_boot = cluster_one(br_rows, Y_END, 82)
    est_boot = cluster_one(est_rows, Y_END, 45)
    unc10_boot = cluster_one(unc10_rows, Y_END, 63)
    unc25_boot = cluster_one(unc25_rows, Y_END, 64)
    boot_2026 = cluster_one(base_for_2026, 2026, 48)
    print("permutation, non-iNaturalist", flush=True)
    perm_non = permutation_test(
        *as_arrays(non_rows), Y_END, non["slope"], N_PERM, seed=73,
    )
    theil = block_bootstrap_slope(regional["years"], regional["dmax"], n_boot=N_BOOT, seed=55)
    n_loc_front = sum(
        1 for rec in front_rows
        if (norm_state(rec.get("locality") or "") or "") and len(norm_state(rec.get("locality") or "") or "") >= LOCALITY_MIN
    )
    print(
        f"headline cluster {headline_mode} width {cluster_summary[headline_mode]['width']} "
        f"ci {cluster_summary[headline_mode]['slope_ci']}",
        flush=True,
    )
    print("literature", flush=True)
    literature = load_literature(countries)

    # First georeferenced year on the primary front, per country.
    for row in countries:
        pts = [r["year"] for r in front_rows if r["country"] == row["country"]]
        row["first_geo_year"] = min(pts) if pts else None
        row["n_geo"] = len(pts)

    # Brazilian state text vs coordinates, using all name-ok Brazil records.
    br_all = [r for r in records if r["country"] == "BR" and name_ok(r) and r["year"] is not None and r["state"]]
    early_ungeo = [r for r in br_all if 2000 <= r["year"] <= 2004 and not r["has_coord"]]
    state_first_text = {}
    state_first_geo = {}
    for rec in br_all:
        state_first_text[rec["state"]] = min(rec["year"], state_first_text.get(rec["state"], 9999))
        if geo_ok(rec) and rec["year"] <= Y_END:
            state_first_geo[rec["state"]] = min(rec["year"], state_first_geo.get(rec["state"], 9999))
    early_states = sorted({r["state"] for r in early_ungeo})
    # Display names: most common raw string per normalised state.
    raw_name = {}
    for rec in early_ungeo:
        raw_name.setdefault(rec["state"], rec["state_raw"])

    def state_year(norm, table):
        return table.get(norm)

    ce_text = state_year("ceara", state_first_text)
    ce_geo = state_year("ceara", state_first_geo)
    mt_text = state_year("mato grosso", state_first_text)
    mt_geo = state_year("mato grosso", state_first_geo)

    print("effort facets", flush=True)
    ful_counts = defaultdict(int)
    ful_h = defaultdict(int)
    ful_p = defaultdict(int)
    ful_cy = defaultdict(lambda: defaultdict(int))
    ful_h_cy = defaultdict(lambda: defaultdict(int))
    ful_p_cy = defaultdict(lambda: defaultdict(int))
    for rec in records:
        if rec["year"] is None:
            continue
        # Numerator matches the taxon-key facet, including the few non-fulica synonym hits.
        ful_counts[rec["year"]] += 1
        ful_cy[rec["country"]][rec["year"]] += 1
        if rec["basis"] == "HUMAN_OBSERVATION":
            ful_h[rec["year"]] += 1
            ful_h_cy[rec["country"]][rec["year"]] += 1
        elif rec["basis"] == "PRESERVED_SPECIMEN":
            ful_p[rec["year"]] += 1
            ful_p_cy[rec["country"]][rec["year"]] += 1
    # Per-country facets. The pooled series is their sum, so the country resample uses the same rows.
    sty_country = {c: year_facet(gbif, 500, orderKey=ORDER_STYLO, country=c) for c in SCOPE}
    gas_country = {c: year_facet(gbif, 500, classKey=CLASS_GASTRO, country=c) for c in SCOPE}
    sty_h_country = {c: year_facet(gbif, 400, orderKey=ORDER_STYLO, country=c, basisOfRecord="HUMAN_OBSERVATION") for c in SCOPE}
    sty_p_country = {c: year_facet(gbif, 400, orderKey=ORDER_STYLO, country=c, basisOfRecord="PRESERVED_SPECIMEN") for c in SCOPE}
    sty = dict(sum_facets(sty_country))
    gas = dict(sum_facets(gas_country))
    sty_h = dict(sum_facets(sty_h_country))
    sty_p = dict(sum_facets(sty_p_country))

    early0, early1, late0, late1 = 2005, 2014, 2015, 2025
    all_share = share_block(pool(ful_counts, early0, early1), pool(sty, early0, early1),
                            pool(ful_counts, late0, late1), pool(sty, late0, late1))
    ho_share = share_block(pool(ful_h, early0, early1), pool(sty_h, early0, early1),
                           pool(ful_h, late0, late1), pool(sty_h, late0, late1))
    pr_share = share_block(pool(ful_p, early0, early1), pool(sty_p, early0, early1),
                           pool(ful_p, late0, late1), pool(sty_p, late0, late1))
    ga_share = share_block(pool(ful_counts, early0, early1), pool(gas, early0, early1),
                           pool(ful_counts, late0, late1), pool(gas, late0, late1))
    attach_country_ci(all_share, ful_cy, sty_country, early0, early1, late0, late1, 56, 64, 57)
    attach_country_ci(ho_share, ful_h_cy, sty_h_country, early0, early1, late0, late1, 58, 65, 66)
    attach_country_ci(pr_share, ful_p_cy, sty_p_country, early0, early1, late0, late1, 59, 67, 68)
    attach_country_ci(ga_share, ful_cy, gas_country, early0, early1, late0, late1, 60, 69, 70)
    all_share["fold_year_ci"], all_share["n_year_fold_kept"] = year_fold_ci(
        ful_counts, sty, early0, early1, late0, late1, N_BOOT, 61,
    )

    effort_onset = {}
    for code, counts in sty_country.items():
        years = sorted(counts)
        y50 = next((y for y in years if counts[y] >= 50), None)
        effort_onset[code] = {
            "first": years[0] if years else None,
            "y50": y50,
            "dated": int(sum(counts.values())),
            "late": pool(counts, late0, late1),
        }
        by_code[code]["stylo_dated"] = effort_onset[code]["dated"]
        by_code[code]["stylo_late"] = effort_onset[code]["late"]
        by_code[code]["stylo_y50"] = y50

    lags = []
    for row in countries:
        onset = effort_onset[row["country"]]["y50"]
        if row["first_year"] is not None and onset is not None:
            lags.append(row["first_year"] - onset)
    lags = np.asarray(lags, dtype=float)
    rng_lag = np.random.default_rng(51)
    lag_meds = []
    for _ in range(2000):
        draw = rng_lag.choice(lags, size=len(lags), replace=True)
        lag_meds.append(float(np.median(draw)))
    lag_meds = np.asarray(lag_meds)

    # Dataset titles for provenance (small, cached after the first call).
    dataset_titles = {}
    for key in (INAT,):
        dataset_titles[key] = gbif.get(f"dataset/{key}").get("title")

    inat_p, inat_lo, inat_hi = wilson(n_inat, n_scope)
    n_present = sum(1 for row in countries if row["n_qc"] > 0)
    pres_p, pres_lo, pres_hi = wilson(n_present, len(SCOPE))

    def ci_pair(pair, nd):
        lo, hi = pair
        return [rnd(lo, nd), rnd(hi, nd)]

    # Distance by calendar year for the prose.
    d_by_year = {int(y): float(d) for y, d in zip(regional["years"], regional["dmax"])}

    co = min(
        (r for r in records if r["country"] == "CO" and name_ok(r) and r["year"] is not None),
        key=lambda r: (r["year"], str(r["gbif"])),
    )
    mx = next(r for r in records if r["country"] == "MX" and name_ok(r))
    mx_unverified = (
        mx["lat"] is None
        and (mx["publishing_country"] not in (None, "MX") or "COLLECTION_MATCH_NONE" in mx["issues"])
    )
    by_code["MX"]["unverified"] = bool(mx_unverified)
    stair_parts = []
    for jump in jumps:
        if jump["year"] == int(regional["t0"]):
            continue
        where = jump["state"] or NAME[jump["country"]]
        also = [
            NAME[row["country"]]
            for row in countries
            if row.get("first_geo_year") == jump["year"] and row["country"] != jump["country"]
        ]
        extra = ""
        if also:
            extra = "; also the first georeferenced year for " + " and ".join(also)
        stair_parts.append(
            f"{jump['year']} reaches {jump['dmax_km']} km at {where}, {NAME[jump['country']]}{extra}"
        )
    staircase_text = "; ".join(stair_parts)

    def pretty_state(raw):
        parts = str(raw).split()
        out = []
        for i, part in enumerate(parts):
            low = part.lower()
            if i and low in {"de", "do", "da", "das", "dos"}:
                out.append(low)
            elif low:
                out.append(low[:1].upper() + low[1:])
        return " ".join(out)

    states_early_text = ", ".join(pretty_state(raw_name[s]) for s in early_states)
    lag_bits = []
    if ce_text is not None:
        if ce_geo is None:
            lag_bits.append(f"Ceará is named in {ce_text} and has no georeferenced record in the primary set.")
        else:
            lag_bits.append(
                f"Ceará is named in {ce_text}. The first georeferenced Ceará record in this extract is {ce_geo}, a lag of {int(ce_geo - ce_text)} years."
            )
    if mt_text is not None:
        if mt_geo is None:
            lag_bits.append(f"Mato Grosso is named in {mt_text} and has no georeferenced record in the primary set.")
        else:
            lag_bits.append(
                f"Mato Grosso is named in {mt_text}; the first georeferenced Mato Grosso record is {mt_geo}."
            )
    state_lag_text = " ".join(lag_bits)
    outliers = [
        r for r in records
        if r["lat"] is not None and r["country"] in BBOX and not in_bbox(r["country"], r["lat"], r["lon"])
    ]
    outlier_lat = rnd(outliers[0]["lat"], 3) if outliers else None

    stats = {
        "question": (
            "In GBIF, when was Lissachatina fulica (including the synonym Achatina fulica) "
            "first recorded in each of BR, CO, VE, EC, PE, AR, PY, CU, DO, MX, GT, CR, and PA, "
            "and what ordinary-least-squares slope (km/yr), with a dataset-cluster interval, "
            "summarises the georeferenced cumulative maximum after Unix-epoch dates are excluded?"
        ),
        "taxon_key": TAXON_KEY,
        "synonym_key": SYNONYM_KEY,
        "match_confidence": int(match_l.get("confidence") or 0),
        "n_global": int(n_global),
        "n_scope": int(n_scope),
        "n_coord": int(n_coord),
        "n_nocoord": int(n_nocoord),
        "n_inat": int(n_inat),
        "inat_share": rnd(inat_p, 4),
        "inat_share_ci": [rnd(inat_lo, 4), rnd(inat_hi, 4)],
        "n_human": int(n_human),
        "n_preserved": int(n_preserved),
        "n_undated": int(n_undated),
        "n_dated_qc": int(sum(row["n_qc"] for row in countries)),
        "n_not_fulica": int(n_not_fulica),
        "n_fasciata_dated": int(n_fasciata_dated),
        "n_fasciata_undated": int(n_fasciata_undated),
        "n_fasciata_coord": int(n_fasciata_coord),
        "n_introduced": int(n_introduced),
        "n_2026": int(n_2026),
        "authority_year": 1822,
        "ci_level": 95,
        "pct_lo": 2.5,
        "pct_hi": 97.5,
        "facet_limit": 500,
        "facet_limit_basis": 400,
        "boot_min_points": 30,
        "boot_min_years": 5,
        "jump_km": rnd(JUMP_KM, 1),
        "fasciata_year": 1861,
        "y_end": Y_END,
        "y_partial": 2026,
        "established_n": ESTABLISHED_N,
        "singleton_n": 1,
        "gap_years": GAP_YEARS,
        "earth_km": EARTH_KM,
        "n_boot": N_BOOT,
        "n_perm": N_PERM,
        "boot_seed": 42,
        "perm_seed": 43,
        "effort_year_n": 50,
        "early0": early0,
        "early1": early1,
        "late0": late0,
        "late1": late1,
        "n_scope_countries": len(SCOPE),
        "n_countries_present": n_present,
        "present_ci": [rnd(pres_lo, 4), rnd(pres_hi, 4)],
        "n_established": sum(1 for row in countries if row["established_year"] is not None),
        "n_singleton_countries": sum(1 for row in countries if row["singleton"]),
        "n_front": int(regional["n"]),
        "n_origin": int(regional["n_origin"]),
        "t0": int(regional["t0"]),
        "olat": rnd(regional["olat"], 3),
        "olon": rnd(regional["olon"], 3),
        "slope": rnd(regional["slope"], 1),
        "slope_ci": ci_pair(boot["slope_ci"], 1),
        "r2": rnd(regional["r2"], 3),
        "end_d": rnd(regional["end_d"], 1),
        "end_d_ci": ci_pair(boot["end_ci"], 1),
        "n_boot_kept": int(boot["n_kept"]),
        "end_area_with_galapagos": rnd_int(regional["end_area"]),
        "end_area": rnd_int(mainland["end_area"]),
        "mainland_area_lower": rnd_int(boot_area["area_ci"][0]),
        "mainland_area_boot_hi": rnd_int(boot_area["area_ci"][1]),
        "mainland_n": int(mainland["n"]),
        "mainland_slope": rnd(mainland["slope"], 1),
        "mainland_end_d": rnd(mainland["end_d"], 1),
        "n_boot_area": int(boot_area["n_kept"]),
        "area_boot_seed": 49,
        "d_t0": rnd(d_by_year[int(regional["t0"])], 1),
        "d_2008": rnd(d_by_year[2008], 1),
        "null_median": rnd(perm["null_median"], 1),
        "null_sd": rnd(perm["null_sd"], 1),
        "null_ci": [rnd(perm["null_p2_5"], 1), rnd(perm["null_p97_5"], 1)],
        "p_high": rnd(perm["p_high"], 4),
        "n_perm_ok": int(perm["n_ok"]),
        "noninat_null_sd": rnd(perm_non["null_sd"], 1),
        "noninat_null_n": int(perm_non["n_ok"]),
        "br_slope": rnd(brazil["slope"], 1),
        "br_slope_ci": ci_pair(br_boot["slope_ci"], 1),
        "br_r2": rnd(brazil["r2"], 3),
        "br_n": int(brazil["n"]),
        "br_end_d": rnd(brazil["end_d"], 1),
        "br_year": by_code["BR"]["first_year"],
        "br_n_first": by_code["BR"]["n_first"],
        "br_established": by_code["BR"]["established_year"],
        "co_year": by_code["CO"]["first_year"],
        "co_n_first": by_code["CO"]["n_first"],
        "co_second": by_code["CO"]["second_year"],
        "co_gap": by_code["CO"]["gap"],
        "co_lat": rnd(co["lat"], 3),
        "co_lon": rnd(co["lon"], 3),
        "co_event": co["event"],
        "co_basis": co["basis"],
        "co_state": co["state_raw"],
        "co_gbif": int(co["gbif"]),
        "co_institution": co["institution"],
        "epoch_n": 1,
        "epoch_gbif": int(epoch["gbif"]),
        "epoch_year": int(epoch["year"]),
        "epoch_lat": rnd(epoch["lat"], 3),
        "epoch_lon": rnd(epoch["lon"], 3),
        "epoch_unc": rnd(epoch["unc"], 1),
        "epoch_event": epoch["event"],
        "epoch_verbatim": epoch["verbatim"],
        "epoch_identified": epoch["identified"],
        "epoch_photo": epoch["photo_created"],
        "epoch_state": epoch["state_raw"],
        "galapagos_lon_cut": GALAPAGOS_LON,
        "n_gal_envelope": len(gal_front),
        "gal_max_d": rnd(float(np.max(haversine(
            regional["olat"], regional["olon"],
            np.array([r["lat"] for r in gal_front]),
            np.array([r["lon"] for r in gal_front]),
        ))), 1) if gal_front else None,
        "mx_year": by_code["MX"]["first_year"],
        "mx_locality": mx["locality"],
        "mx_unverified": bool(mx_unverified),
        "mx_publishing_country": mx["publishing_country"],
        "mx_institution": mx["institution"],
        "mx_gbif": int(mx["gbif"]),
        "mx_stylo_late": effort_onset["MX"]["late"],
        "early_state_y0": 2000,
        "early_state_y1": 2004,
        "n_ungeoref_early_br": len(early_ungeo),
        "n_states_early": len(early_states),
        "states_early_text": states_early_text,
        "state_lag_text": state_lag_text,
        "origin_states": ", ".join(sorted({
            pretty_state(r["state_raw"]) for r in front_rows
            if r["year"] == int(regional["t0"]) and r["state_raw"]
        })),
        "n_out_of_box": len(outliers),
        "outlier_lat": outlier_lat,
        "ce_text_year": ce_text,
        "ce_geo_year": ce_geo,
        "ce_lag": None if ce_text is None or ce_geo is None else int(ce_geo - ce_text),
        "mt_text_year": mt_text,
        "mt_geo_year": mt_geo,
        "min_lag": rnd(float(np.min(lags)), 1),
        "median_lag": rnd(float(np.median(lags)), 1),
        "median_lag_ci": [rnd(float(np.percentile(lag_meds, 2.5)), 1), rnd(float(np.percentile(lag_meds, 97.5)), 1)],
        "n_lag_countries": int(len(lags)),
        "latest_effort_onset": int(max(effort_onset[r["country"]]["y50"] for r in countries if r["first_year"] and effort_onset[r["country"]]["y50"])),
        "py_stylo": effort_onset["PY"]["dated"],
        "gt_stylo": effort_onset["GT"]["dated"],
        "gt_stylo_late": effort_onset["GT"]["late"],
        "cr_stylo": effort_onset["CR"]["dated"],
        "cr_stylo_late": effort_onset["CR"]["late"],
        "py_year": by_code["PY"]["first_year"],
        "pa_year": by_code["PA"]["first_year"],
        "all_share": all_share,
        "ho_share": ho_share,
        "pr_share": pr_share,
        "ga_share": ga_share,
        "est_t0": int(est["t0"]),
        "est_slope": rnd(est["slope"], 1),
        "est_slope_ci": ci_pair(est_boot["slope_ci"], 1),
        "est_n_clusters": int(est_boot["n_clusters"]),
        "est_n_kept": int(est_boot["n_kept"]),
        "est_cluster_seed": 45,
        "est_r2": rnd(est["r2"], 3),
        "est_n": int(est["n"]),
        "est_end_d": rnd(est["end_d"], 1),
        "n_noninat": int(non["n"]),
        "noninat_countries": ", ".join(sorted({r["country"] for r in non_rows})),
        "noninat_slope": rnd(non["slope"], 1),
        "noninat_slope_ci": ci_pair(non_boot["slope_ci"], 1),
        "noninat_r2": rnd(non["r2"], 3),
        "noninat_t0": int(non["t0"]),
        "noninat_end_d": rnd(non["end_d"], 1),
        "y2026_slope": rnd(ser_2026["slope"], 1),
        "y2026_slope_ci": ci_pair(boot_2026["slope_ci"], 1),
        "y2026_n_clusters": int(boot_2026["n_clusters"]),
        "y2026_n_kept": int(boot_2026["n_kept"]),
        "y2026_end_d": rnd(ser_2026["end_d"], 1),
        "y2026_n": int(ser_2026["n"]),
        "unc_max_m": unc_max,
        "n_high_unc": int(n_high_unc),
        "unc_slope": rnd(unc["slope"], 1),
        "unc_n": int(unc["n"]),
        "unc25_m": 25000,
        "n_unc25": int(n_unc25),
        "unc25_slope": rnd(unc25["slope"], 1),
        "unc25_slope_ci": ci_pair(unc25_boot["slope_ci"], 1),
        "unc25_n": int(unc25["n"]),
        "unc25_n_clusters": int(unc25_boot["n_clusters"]),
        "unc25_seed": 64,
        "unc10_m": 10000,
        "n_unc10": int(n_unc10),
        "unc10_slope": rnd(unc10["slope"], 1),
        "unc10_slope_ci": ci_pair(unc10_boot["slope_ci"], 1),
        "unc10_n": int(unc10["n"]),
        "unc10_n_clusters": int(unc10_boot["n_clusters"]),
        "unc10_seed": 63,
        "theil_slope": rnd(theil["estimate"], 1),
        "theil_ci": [rnd(theil["ci"][0], 1), rnd(theil["ci"][1], 1)],
        "theil_n": int(theil["n"]),
        "theil_n_valid": int(theil["n_valid"]),
        "theil_seed": 55,
        "leave_rows": leave_rows,
        "jump_2008_year": 2008,
        "jump_do_year": next(j["year"] for j in jumps if j["country"] == "DO"),
        "jump_cu_year": next(j["year"] for j in jumps if j["country"] == "CU"),
        "d_do": next(j["dmax_km"] for j in jumps if j["country"] == "DO"),
        "d_cu": next(j["dmax_km"] for j in jumps if j["country"] == "CU"),
        "staircase_text": staircase_text,
        "countries": [],
    }
    # Jump years must exist; fail loudly if the staircase changed.
    for key in ("jump_do_year", "jump_cu_year"):
        if stats[key] is None:
            raise RuntimeError(f"missing jump {key}")

    public_countries = []
    for row in countries:
        public_countries.append({
            "country": row["country"],
            "name": row["name"],
            "n_taxon": row["n_taxon"],
            "n_qc": row["n_qc"],
            "n_first": row["n_first"],
            "n_geo": row["n_geo"],
            "first_year": row["first_year"],
            "second_year": row["second_year"],
            "established_year": row["established_year"],
            "first_geo_year": row["first_geo_year"],
            "singleton": row["singleton"],
            "isolated": row["isolated"],
            "unverified": bool(row.get("unverified")),
            "gap": row["gap"],
            "stylo_dated": row.get("stylo_dated"),
            "stylo_late": row.get("stylo_late"),
            "stylo_y50": row.get("stylo_y50"),
        })
    stats["countries"] = public_countries

    mode_label = {
        "locality_year": "locality-year, or a 0.01-degree cell when locality text is blank",
        "dataset_country_year": "dataset × country × year",
        "dataset": "datasetKey",
    }
    headline = cluster_summary[headline_mode]

    def rel_change(alt):
        return rnd(abs(alt - stats["slope"]) / stats["slope"], 3)

    def ci_above_zero(ci):
        return ci is not None and ci[0] is not None and ci[0] > 0

    def inside_primary(slope):
        lo, hi = headline["slope_ci"]
        return lo <= slope <= hi

    def holds_alt(slope, ci):
        return bool(inside_primary(slope) and ci_above_zero(ci))

    rel_est = rel_change(stats["est_slope"])
    rel_2026 = rel_change(stats["y2026_slope"])
    rel_unc = rel_change(stats["unc_slope"])
    rel_unc10 = rel_change(stats["unc10_slope"])
    rel_unc25 = rel_change(stats["unc25_slope"])
    rel_main = rel_change(stats["mainland_slope"])
    holds_established = holds_alt(stats["est_slope"], stats["est_slope_ci"])
    holds_2026 = bool(
        holds_alt(stats["y2026_slope"], stats["y2026_slope_ci"]) and rel_2026 <= REL_PARTIAL_YEAR
    )
    holds_unc = bool(rel_unc <= REL_UNCERTAINTY and ci_above_zero(headline["slope_ci"]))
    holds_unc10 = holds_alt(stats["unc10_slope"], stats["unc10_slope_ci"])
    holds_unc25 = holds_alt(stats["unc25_slope"], stats["unc25_slope_ci"])
    front_countries = sorted({rec["country"] for rec in front_rows})
    non_countries = {rec["country"] for rec in non_rows}
    lost = [code for code in front_countries if code not in non_countries]
    holds_noninat = len(lost) == 0
    holds_cluster = bool(ci_above_zero(headline["slope_ci"]))
    row_width = rnd(stats["slope_ci"][1] - stats["slope_ci"][0], 1)
    width_ratio = rnd(headline["width"] / row_width, 2)
    cluster_text = "; ".join(
        f"{mode_label[mode]} {cluster_summary[mode]['slope_ci'][0]} to {cluster_summary[mode]['slope_ci'][1]} "
        f"(width {cluster_summary[mode]['width']}, {cluster_summary[mode]['n_clusters']} clusters, "
        f"seed {cluster_summary[mode]['seed']}, {cluster_summary[mode]['n_kept']} kept)"
        for mode in CLUSTER_MODES
    )
    last_jump = jumps[-1]
    plateau_y0 = int(last_jump["year"])
    plateau_d0 = last_jump["dmax_km"]
    plateau_d1 = stats["end_d"]
    plateau_delta = rnd(plateau_d1 - plateau_d0, 1)
    plateau_span = int(Y_END - plateau_y0)
    ols_end = regional["intercept"] + regional["slope"] * (Y_END - regional["t0"])
    ols_end_km = rnd(ols_end, 1)
    ols_overshoot_km = rnd(ols_end_km - plateau_d1, 1)
    non_ci = [rnd(non_boot["slope_ci"][0], 1), rnd(non_boot["slope_ci"][1], 1)]
    br_ci = [rnd(br_boot["slope_ci"][0], 1), rnd(br_boot["slope_ci"][1], 1)]
    leave_slopes = [stats["slope"]] + [row["slope"] for row in stats["leave_rows"]]
    leave_low = min(leave_slopes)
    leave_high = max(leave_slopes)
    leave_width = rnd(leave_high - leave_low, 1)
    holds_leave = bool(
        all(inside_primary(s) for s in leave_slopes) and leave_width < (headline["width"] / 2)
    )
    rel_hull = rnd(
        abs(stats["end_area_with_galapagos"] - stats["end_area"]) / stats["end_area"], 3,
    )
    holds_gal_distance = bool(rel_main == 0 and stats["mainland_end_d"] == stats["end_d"])
    holds_hull = bool(rel_hull <= 0.05)
    holds_theil = bool(stats["theil_ci"][0] is not None and stats["theil_ci"][0] > 0)
    gal_counts = defaultdict(int)
    for rec in gal_front:
        gal_counts[int(rec["year"])] += 1
    gal_by_year_text = ", ".join(f"{y}: {gal_counts[y]}" for y in sorted(gal_counts))
    origin_bits = []
    for rec in sorted(origin_rows, key=lambda r: r["lon"]):
        origin_bits.append(
            f"{pretty_state(rec['state_raw'])} uncertainty {rnd(rec['unc'], 1)} m (GBIF {int(rec['gbif'])})"
        )
    origin_unc_text = "; ".join(origin_bits)
    by_anchor = {a["id"]: a for a in literature["anchors"]}
    br_intro = by_anchor["br_introduction"]
    co_alert = by_anchor["co_alert"]
    ar_note = by_anchor["ar_detection"]
    ar_paper = by_anchor["ar_first_paper"]
    ec_anchor = by_anchor["ec_arrival"]
    # Relevance sentences use only numbers that are also stored on the anchor or in stats.
    for anc in literature["anchors"]:
        if anc["kind"] == "context_only":
            anc["relevance"] = (
                f"OpenAlex stores no abstract (abstract length {anc['abstract_n_chars']}). "
                f"The cached title is the only text used. Publication year {anc['publication_year']}. "
                "Not a numeric anchor."
            )
        elif anc["kind"] == "decade":
            anc["relevance"] = (
                f"The abstract says A. fulica was introduced into Paraná in the {anc['decade_start']}s. "
                f"GBIF's first Brazilian year is {anc['gbif_raw']}, {anc['lag_filtered']} years after {anc['decade_end']}. "
                "This decade anchor is excluded from the contemporaneous pass count."
            )
        elif anc["id"] == "co_alert":
            anc["relevance"] = (
                f"The abstract dates the first Colombian alert to {anc['lit_year']}. "
                f"After the epoch-date exclusion, the first name-matched GBIF year is {anc['gbif_raw']} "
                f"(lag {anc['lag_filtered']}). The first year with at least 3 records is {anc['gbif_established']} "
                f"(establishment lag {anc['lag_established']})."
            )
        elif anc["kind"] == "years_before_publication":
            anc["relevance"] = (
                f"The abstract says the snail arrived in Ecuador about {anc['years_before']} years before this "
                f"{anc['publication_year']} paper, coded as {anc['lit_year']}. "
                f"GBIF year {anc['gbif_filtered']} differs by {anc['lag_filtered']} years. "
                "The anchor is an approximation from one reserve paper, not a specimen date."
            )
        elif anc["kind"] == "stated_year":
            anc["relevance"] = (
                f"The abstract states {anc['lit_year']}. GBIF year {anc['gbif_filtered']} "
                f"(lag {anc['lag_filtered']}; two-sided window {LIT_TOL_YEARS} years). "
                f"Establishment year {anc['gbif_established']} (lag {anc['lag_established']})."
            )
        else:
            anc["relevance"] = (
                f"The anchor year {anc['lit_year']} is the OpenAlex publication year, not a collection date. "
                f"GBIF year {anc['gbif_filtered']} (lag {anc['lag_filtered']}). "
                "Publication-year anchors are reported and are not in the contemporaneous pass count."
            )
    n_name_ok = sum(1 for rec in records if name_ok(rec))
    n_verified_present = stats["n_countries_present"] - (1 if stats["mx_unverified"] else 0)
    ver_p, ver_lo, ver_hi = wilson(n_verified_present, len(SCOPE))
    holds_fold = bool(all_share["fold_cluster_ci"] and all_share["fold_cluster_ci"][0] > 1)
    holds_year_fold = bool(all_share["fold_year_ci"] and all_share["fold_year_ci"][0] > 1)
    end_lower = rnd(headline["end_ci"][0], 1)
    stats.update({
        "lit_tol": LIT_TOL_YEARS,
        "locality_min": LOCALITY_MIN,
        "cell_deg": CELL_DEG,
        "path_min_frac": PATH_MIN_FRAC,
        "n_loc_front": int(n_loc_front),
        "n_search_queries": len(SEARCH_QUERIES),
        "n_search_hits": literature["n_search_hits"],
        "n_verified": literature["n_verified"],
        "ec_years_before": int(ec_anchor["years_before"]),
        "n_median": literature["n_median"],
        "lit_median_lag": literature["median_lag"],
        "lit_lag_min": literature["lag_min"],
        "lit_lag_max": literature["lag_max"],
        "lit_lags": literature["lags"],
        "lit_lags_text": ", ".join(str(v) for v in literature["lags"]),
        "n_contemp": literature["n_contemp"],
        "n_pass_contemp": literature["n_pass_contemp"],
        "n_not_earlier": literature["n_not_earlier"],
        "n_pass_median": literature["n_pass_contemp"],
        "n_pass_all": literature["n_pass_contemp"],
        "n_tested_all": literature["n_contemp"],
        "present_proportion": rnd(stats["n_countries_present"] / len(SCOPE), 4),
        "n_verified_present": int(n_verified_present),
        "verified_proportion": rnd(ver_p, 4),
        "verified_ci": [rnd(ver_lo, 4), rnd(ver_hi, 4)],
        "row_width": row_width,
        "headline_mode": headline_mode,
        "headline_label": mode_label[headline_mode],
        "headline_seed": headline["seed"],
        "headline_n_clusters": headline["n_clusters"],
        "headline_n_kept": headline["n_kept"],
        "slope_cluster_ci": headline["slope_ci"],
        "cluster_width": headline["width"],
        "cluster_half_width": rnd(headline["width"] / 2, 1),
        "width_ratio": width_ratio,
        "cluster_text": cluster_text,
        "cluster_modes": [cluster_summary[mode] for mode in CLUSTER_MODES],
        "end_d_lower": end_lower,
        "end_d_cluster_hi": headline["end_ci"][1],
        "noninat_cluster_seed": 72,
        "noninat_cluster_ci": non_ci,
        "noninat_n_clusters": int(non_boot["n_clusters"]),
        "noninat_n_kept": int(non_boot["n_kept"]),
        "br_cluster_seed": 82,
        "br_cluster_ci": br_ci,
        "br_n_clusters": int(br_boot["n_clusters"]),
        "br_n_kept": int(br_boot["n_kept"]),
        "lost_countries": ", ".join(NAME[c] for c in lost),
        "lost_codes": lost,
        "n_lost_countries": len(lost),
        "plateau_y0": plateau_y0,
        "plateau_y1": Y_END,
        "plateau_d0": plateau_d0,
        "plateau_d1": plateau_d1,
        "plateau_delta": plateau_delta,
        "plateau_span": plateau_span,
        "ols_end_km": ols_end_km,
        "ols_overshoot_km": ols_overshoot_km,
        "rel_est": rel_est,
        "rel_2026": rel_2026,
        "rel_unc": rel_unc,
        "rel_unc10": rel_unc10,
        "rel_unc25": rel_unc25,
        "rel_main": rel_main,
        "rel_hull": rel_hull,
        "rel_partial_rule": REL_PARTIAL_YEAR,
        "rel_unc_rule": REL_UNCERTAINTY,
        "leave_low": leave_low,
        "leave_high": leave_high,
        "leave_width": leave_width,
        "origin_unc_text": origin_unc_text,
        "gal_by_year_text": gal_by_year_text,
        "gal_counts": {str(y): int(n) for y, n in sorted(gal_counts.items())},
        "holds_established": "true" if holds_established else "false",
        "holds_noninat": "true" if holds_noninat else "false",
        "holds_2026": "true" if holds_2026 else "false",
        "holds_unc": "true" if holds_unc else "false",
        "holds_unc10": "true" if holds_unc10 else "false",
        "holds_unc25": "true" if holds_unc25 else "false",
        "holds_cluster": "true" if holds_cluster else "false",
        "holds_literature": "true" if literature["filtered_holds"] else "false",
        "holds_as_introduction": "false" if int(regional["t0"]) > int(br_intro["decade_end"]) else "true",
        "holds_leave": "true" if holds_leave else "false",
        "holds_theil": "true" if holds_theil else "false",
        "holds_gal_distance": "true" if holds_gal_distance else "false",
        "holds_hull": "true" if holds_hull else "false",
        "holds_fold": "true" if holds_fold else "false",
        "holds_year_fold": "true" if holds_year_fold else "false",
        "holds_epoch": "false",
        "anchors": literature["anchors"],
        "co_lag": co_alert["lag_filtered"],
        "co_established_lag": co_alert["lag_established"],
        "co_alert_year": co_alert["lit_year"],
        "co_pass_contemp": "true" if co_alert["pass_contemp"] else "false",
        "co_doi": co_alert["doi"],
        "br_decade_start": br_intro["decade_start"],
        "br_decade_end": br_intro["decade_end"],
        "br_decade_lag": br_intro["lag_filtered"],
        "ar_stated_year": ar_note["lit_year"],
        "ar_paper_year": ar_paper["publication_year"],
        "ar_lag": ar_note["lag_filtered"],
        "n_name_ok": int(n_name_ok),
        "n_names_matched": 2,
        "n_names_submitted": 2,
        "n_names_failed": 0,
        "confidence": 0.45 if holds_cluster else 0.3,
    })
    hold_flags = {
        "established": holds_established,
        "noninat": holds_noninat,
        "y2026": holds_2026,
        "unc": holds_unc,
        "unc10": holds_unc10,
        "unc25": holds_unc25,
        "cluster": holds_cluster,
        "literature": literature["filtered_holds"],
        "introduction": stats["holds_as_introduction"] == "true",
        "leave": holds_leave,
        "theil": holds_theil,
        "gal_distance": holds_gal_distance,
        "hull": holds_hull,
        "fold": holds_fold,
        "year_fold": holds_year_fold,
        "epoch": False,
    }

    def _window(share, which):
        if which == "early":
            return {
                "per1000": share["per1000_early"],
                "lo": share["per1000_early_cluster_ci"][0],
                "hi": share["per1000_early_cluster_ci"][1],
            }
        return {
            "per1000": share["per1000_late"],
            "lo": share["per1000_late_cluster_ci"][0],
            "hi": share["per1000_late_cluster_ci"][1],
        }

    effort_fig = {
        "all": build_effort_series(ful_counts, sty),
        "human": build_effort_series(ful_h, sty_h),
        "preserved": build_effort_series(ful_p, sty_p, min_den=50),
        "windows": {
            "all": {"early": _window(all_share, "early"), "late": _window(all_share, "late")},
            "human": {"early": _window(ho_share, "early"), "late": _window(ho_share, "late")},
            "preserved": {"early": _window(pr_share, "early"), "late": _window(pr_share, "late")},
        },
    }
    # Store the plotted annual shares at 1 decimal so the figure's source numbers are in JSON.
    effort_annual = []
    for i, year_i in enumerate(effort_fig["all"]["years"]):
        effort_annual.append({
            "year": year_i,
            "all_per1000": rnd(effort_fig["all"]["per1000"][i], 2),
            "human_per1000": rnd(effort_fig["human"]["per1000"][i], 2),
            "preserved_per1000": rnd(effort_fig["preserved"]["per1000"][i], 2),
        })

    print("figures", flush=True)
    figure_files = make_figures(
        out, public_countries, regional, brazil, cluster_boots[headline_mode], effort_fig,
        {"y0": stats["plateau_y0"], "y1": stats["plateau_y1"], "d0": stats["plateau_d0"], "d1": stats["plateau_d1"]},
    )

    stats["n_isolated"] = len(isolated_notes)
    slope_ci_text = sampling_ci(stats["slope"], stats["slope_cluster_ci"], 1)
    if slope_ci_text is None:
        raise RuntimeError(
            f"headline interval {stats['slope_cluster_ci']} does not contain slope {stats['slope']}"
        )
    theil_ci_text = sampling_ci(stats["theil_slope"], stats["theil_ci"], 1)
    non_ci_text = sampling_ci(stats["noninat_slope"], stats["noninat_cluster_ci"], 1)
    br_ci_text = sampling_ci(stats["br_slope"], stats["br_cluster_ci"], 1)
    inat_ci_text = sampling_ci(stats["inat_share"], stats["inat_share_ci"], 4)
    prop_ci_text = sampling_ci(stats["present_proportion"], stats["present_ci"], 4)
    ver_ci_text = sampling_ci(stats["verified_proportion"], stats["verified_ci"], 4)
    late_ci_text = sampling_ci(
        stats["all_share"]["per1000_late"], stats["all_share"]["per1000_late_cluster_ci"], 2,
    )
    fold_ci_text = sampling_ci(stats["all_share"]["fold"], stats["all_share"]["fold_cluster_ci"], 2)
    ho_ci_text = sampling_ci(stats["ho_share"]["fold"], stats["ho_share"]["fold_cluster_ci"], 2)
    pr_ci_text = sampling_ci(stats["pr_share"]["fold"], stats["pr_share"]["fold_cluster_ci"], 2)
    lag_ci_text = sampling_ci(stats["median_lag"], stats["median_lag_ci"], 1)
    slope_method = (
        f"OLS of cumulative maximum haversine km on years since {stats['t0']}, after Unix-epoch dates "
        f"are excluded. The interval is the uncertainty of a linear summary of a staircase, from the widest "
        f"cluster bootstrap ({stats['headline_mode']}, seed {stats['headline_seed']}, "
        f"{stats['headline_n_clusters']} clusters, {stats['headline_n_kept']} kept). "
        f"The row-bootstrap percentile range was {stats['slope_ci'][0]} to {stats['slope_ci'][1]} and is not the sampling interval."
    )
    findings = [
        finding(
            "OLS slope of cumulative maximum distance from the first georeferenced-year centroid after Unix-epoch dates are excluded",
            stats["slope"], stats["n_front"], "km/yr", slope_ci_text, slope_method,
        ),
        finding(
            "Increase in cumulative maximum distance from the last long step to 2025",
            stats["plateau_delta"], stats["plateau_span"], "km", None,
            f"observed change from {stats['plateau_y0']} ({stats['plateau_d0']} km) to {stats['plateau_y1']} ({stats['plateau_d1']} km); the series is flat after the last long step",
        ),
        finding(
            "Theil-Sen slope of the same cumulative-maximum series",
            stats["theil_slope"], stats["theil_n"], "km/yr", theil_ci_text,
            f"year-unit bootstrap of the {stats['theil_n']} calendar years, seed {stats['theil_seed']}, "
            f"{stats['theil_n_valid']} resamples kept. This is the uncertainty of a robust line through the staircase, not a resample of occurrence records.",
        ),
        finding(
            "Cumulative maximum distance from the first-year centroid in 2025",
            stats["end_d"], stats["n_front"], "km", None,
            f"one-sided lower bound {stats['end_d_lower']} km, the 2.5 percentile of the {stats['headline_mode']} cluster bootstrap of this maximum. "
            f"The 97.5 percentile of that bootstrap is {stats['end_d_cluster_hi']} km and equals the observed maximum, "
            "so the sampling range does not extend above the estimate. A two-sided interval is not reported. "
            "The first-year centroid is recomputed in each replicate, which is why a row bootstrap can land above the observed maximum.",
            one_sided_lower_km=stats["end_d_lower"],
        ),
        finding(
            "Mainland convex-hull area of georeferenced records in 2025, ocean included, Galapagos excluded",
            stats["end_area"], stats["mainland_n"], "km2", None,
            f"Lambert azimuthal equal-area hull. One-sided lower bound {stats['mainland_area_lower']} km2 "
            f"from a row bootstrap of mainland points (seed {stats['area_boot_seed']}, {stats['n_boot_area']} kept). "
            f"The 97.5 percentile of that bootstrap is {stats['mainland_area_boot_hi']} km2. "
            "A two-sided interval is not reported for this maximum. "
            f"The hull that also includes Galapagos is {stats['end_area_with_galapagos']} km2.",
            one_sided_lower_km2=stats["mainland_area_lower"],
        ),
        finding(
            "OLS envelope rate on non-iNaturalist coordinates only",
            stats["noninat_slope"], stats["n_noninat"], "km/yr", non_ci_text,
            f"separate outcome, countries {stats['noninat_countries']}; dataset-cluster bootstrap, seed {stats['noninat_cluster_seed']}",
        ),
        finding(
            "OLS rate of the cumulative maximum distance using only Brazilian georeferenced points",
            stats["br_slope"], stats["br_n"], "km/yr", br_ci_text,
            f"same estimator; dataset-cluster interval, seed {stats['br_cluster_seed']}, {stats['br_n_clusters']} clusters",
        ),
        finding(
            "Share of scoped taxon-key records in the iNaturalist research-grade dataset",
            stats["inat_share"], stats["n_scope"], "proportion", inat_ci_text,
            "Wilson interval",
        ),
        finding(
            "Countries in the scope list with at least one name-matched L. fulica record",
            stats["n_countries_present"], stats["n_scope_countries"], "countries", None,
            "count of countries; the sampling interval is on the proportion finding, not on this count",
        ),
        finding(
            "Proportion of scope countries with at least one name-matched L. fulica record",
            stats["present_proportion"], stats["n_scope_countries"], "proportion", prop_ci_text,
            "Wilson interval. Includes the unverified Mexico assignment.",
        ),
        finding(
            "Scope countries with a verified country assignment",
            stats["n_verified_present"], stats["n_scope_countries"], "countries", None,
            "name-matched countries minus the unverified Mexico singleton",
        ),
        finding(
            "Proportion of scope countries with a verified country assignment",
            stats["verified_proportion"], stats["n_scope_countries"], "proportion", ver_ci_text,
            "Wilson interval",
        ),
        finding(
            "Stylommatophora share of L. fulica, pooled 2015-2025, per 1000 dated land-snail records",
            stats["all_share"]["per1000_late"], stats["all_share"]["n_countries"], "per_1000",
            late_ci_text,
            f"country-resample percentile interval, seed {stats['all_share']['fold_cluster_seed'] + 1}; "
            f"record-level Wilson interval {stats['all_share']['per1000_late_ci'][0]} to {stats['all_share']['per1000_late_ci'][1]} is not used",
        ),
        finding(
            "Fold change in the Stylommatophora share from 2005-2014 to 2015-2025",
            stats["all_share"]["fold"], stats["all_share"]["n_countries"], "fold", fold_ci_text,
            f"country-resample percentile interval, seed {stats['all_share']['fold_cluster_seed']}, "
            f"{stats['all_share']['n_fold_kept']} resamples with a positive early numerator. "
            f"Record-level Wilson interval on the ratio was {stats['all_share']['fold_ci'][0]} to {stats['all_share']['fold_ci'][1]}.",
        ),
        finding(
            "Fold change in the human-observation Stylommatophora share from 2005-2014 to 2015-2025",
            stats["ho_share"]["fold"], stats["ho_share"]["n_countries"], "fold", ho_ci_text,
            f"country-resample percentile interval, seed {stats['ho_share']['fold_cluster_seed']}",
        ),
        finding(
            "Fold change in the preserved-specimen Stylommatophora share from 2005-2014 to 2015-2025",
            stats["pr_share"]["fold"], stats["pr_share"]["n_countries"], "fold", pr_ci_text,
            f"country-resample percentile interval, seed {stats['pr_share']['fold_cluster_seed']}; late numerator {stats['pr_share']['k2']}",
        ),
        finding(
            "Median lag from the first year with at least 50 dated Stylommatophora records to the first L. fulica year",
            stats["median_lag"], stats["n_lag_countries"], "years", lag_ci_text,
            "percentile interval from 2000 country resamples, seed 51; Paraguay excluded because it never reaches 50",
        ),
        finding(
            "Median lag of GBIF first years behind the five point-year literature anchors",
            stats["lit_median_lag"], stats["n_median"], "years", None,
            f"lags {stats['lit_lags_text']} (minimum {stats['lit_lag_min']}, maximum {stats['lit_lag_max']}). "
            f"The contemporaneous pass count is {stats['n_pass_contemp']} of {stats['n_contemp']} stated-year or approximate-arrival anchors, two-sided window {stats['lit_tol']} years. "
            "Publication-year anchors and the decade introduction anchor are not in that count.",
        ),
        finding(
            "Leave-one-record width of the OLS envelope slope",
            stats["leave_width"], stats["n_origin"], "km/yr", None,
            f"maximum minus minimum of the primary slope and the slopes after dropping each first-year point or the farthest point: {stats['leave_low']} to {stats['leave_high']}",
        ),
    ]
    for row in public_countries:
        if row["first_year"] is None:
            findings.append(finding(
                f"Name-matched L. fulica records in {row['name']}",
                0, row["n_taxon"], "records", None, "count is zero",
            ))
            continue
        extra = {}
        method = "minimum interpreted year among name-matched records after Unix-epoch event dates are excluded"
        if row.get("unverified"):
            method = (
                "unverified country assignment: singleton preserved specimen, no coordinates, "
                f"publishingCountry {stats['mx_publishing_country']}, institution {stats['mx_institution']}"
            )
            extra["unverified_country_assignment"] = True
        elif row["established_year"] is not None:
            extra["year_span"] = [row["first_year"], row["established_year"]]
            method = "year_span is [first year, first calendar year with at least 3 name-matched records], not a sampling interval"
        elif row["singleton"]:
            extra["year_span"] = [row["first_year"], row["first_year"]]
            method = "singleton; no second year exists"
        findings.append(finding(
            f"First GBIF year of name-matched L. fulica in {row['name']}",
            row["first_year"], row["n_qc"], "year", None, method, **extra,
        ))

    sensitivities = [
        {
            "what": "Treat the Unix-epoch iNaturalist row as a 1969 Colombian detection",
            "result": (
                f"GBIF {stats['epoch_gbif']} verbatimEventDate is {stats['epoch_verbatim']}. "
                f"Photo timestamp {stats['epoch_photo']}. dateIdentified {stats['epoch_identified']}. "
                f"The row is excluded. Colombia's first remaining name-matched year is {stats['co_year']} "
                f"({stats['co_basis']}, {stats['co_state']}, GBIF {stats['co_gbif']}). "
                "A 1969 detection claim is rejected."
            ),
            "holds": False,
        },
        {
            "what": "Count a country-year toward the envelope only when it has at least 3 georeferenced records",
            "result": (
                f"Slope {stats['est_slope']} km/yr (dataset-cluster interval {stats['est_slope_ci'][0]} to "
                f"{stats['est_slope_ci'][1]}, seed {stats['est_cluster_seed']}, {stats['est_n_clusters']} clusters), "
                f"origin {stats['est_t0']}, 2025 distance {stats['est_end_d']} km, n={stats['est_n']}. "
                f"Relative change {stats['rel_est']}."
                + (" The point stays inside the primary dataset-cluster interval and the interval lies above 0, so this check holds."
                   if hold_flags["established"] else
                   " The point leaves the primary interval or the interval includes 0, so this check does not hold.")
            ),
            "holds": hold_flags["established"],
        },
        {
            "what": "Exclude iNaturalist research-grade observations and still read a regional front",
            "result": (
                f"Separate outcome: slope {stats['noninat_slope']} km/yr "
                f"(dataset-cluster interval {stats['noninat_cluster_ci'][0]} to {stats['noninat_cluster_ci'][1]}), "
                f"origin {stats['noninat_t0']}, 2025 distance {stats['noninat_end_d']} km, "
                f"n={stats['n_noninat']}, countries {stats['noninat_countries']}. "
                f"Countries absent after the exclusion: {stats['lost_countries']} (n={stats['n_lost_countries']}). "
                f"Null slope SD from a coordinate permutation is {stats['noninat_null_sd']} "
                f"({stats['noninat_null_n']} finite permutations), which is positive. "
                "The regional outer steps are absent from this subset, so a regional front does not hold."
            ),
            "holds": False,
        },
        {
            "what": "Leave-one-record scenario width of the cleaned OLS slope",
            "result": (
                f"Dropping each of the {stats['n_origin']} origin points, or the farthest point, "
                f"moves the slope between {stats['leave_low']} and {stats['leave_high']} km/yr. "
                f"Scenario width {stats['leave_width']} km/yr. "
                f"Dataset-cluster half-width {stats['cluster_half_width']} km/yr."
                + (" Every leave-one slope stays inside the primary interval and the width is smaller than that half-width, so this check holds."
                   if hold_flags["leave"] else
                   " A leave-one slope leaves the primary interval or the width is at least the half-width, so this check does not hold.")
            ),
            "holds": hold_flags["leave"],
        },
        {
            "what": "Theil-Sen slope of the year-indexed cumulative maximum, with a year-unit bootstrap",
            "result": (
                f"Theil-Sen slope {stats['theil_slope']} km/yr "
                f"(year-unit interval {stats['theil_ci'][0]} to {stats['theil_ci'][1]}, "
                f"n={stats['theil_n']} years, seed {stats['theil_seed']}). "
                f"OLS slope {stats['slope']} km/yr."
                + (" The year-unit interval lies above 0, so this check holds."
                   if hold_flags["theil"] else
                   " The year-unit interval does not lie above 0, so this check does not hold.")
            ),
            "holds": hold_flags["theil"],
        },
        {
            "what": "Drop Galapagos coordinates (Ecuador longitude west of -85) and recompute the distance slope",
            "result": (
                f"Envelope Galapagos rows {stats['n_gal_envelope']} ({stats['gal_by_year_text']}), "
                f"all iNaturalist, maximum distance {stats['gal_max_d']} km. "
                f"Mainland slope {stats['mainland_slope']} km/yr, 2025 distance {stats['mainland_end_d']} km, "
                f"n={stats['mainland_n']}. Relative change {stats['rel_main']}."
                + (" The distance slope and the 2025 maximum do not move, so this check holds."
                   if hold_flags["gal_distance"] else
                   " The distance slope moves, so this check does not hold.")
            ),
            "holds": hold_flags["gal_distance"],
        },
        {
            "what": "Use the Galapagos-inclusive convex hull as the occupied-envelope area",
            "result": (
                f"Mainland hull {stats['end_area']} km2. Hull with Galapagos included {stats['end_area_with_galapagos']} km2. "
                f"Relative change {stats['rel_hull']}."
                + (" The area does not move by more than 0.05, so this check holds."
                   if hold_flags["hull"] else
                   " The archipelago changes the hull, so an inclusive area does not hold as the mainland envelope.")
            ),
            "holds": hold_flags["hull"],
        },
        {
            "what": "Include the partial year 2026 in the envelope",
            "result": (
                f"Slope {stats['y2026_slope']} km/yr (dataset-cluster interval {stats['y2026_slope_ci'][0]} to "
                f"{stats['y2026_slope_ci'][1]}, {stats['y2026_n_clusters']} clusters), "
                f"2026 distance {stats['y2026_end_d']} km, n={stats['y2026_n']}. "
                f"Relative change {stats['rel_2026']} against the rule {stats['rel_partial_rule']}."
                + (" This check holds." if hold_flags["y2026"] else " This check does not hold.")
            ),
            "holds": hold_flags["y2026"],
        },
        {
            "what": "Drop points with coordinateUncertaintyInMeters above 100000, keeping points with no uncertainty filled",
            "result": (
                f"Removed {stats['n_high_unc']} points. Slope {stats['unc_slope']} km/yr, n={stats['unc_n']}. "
                f"Relative change {stats['rel_unc']} against the rule {stats['rel_unc_rule']}. "
                "This cut does not reach the 2005 origin point whose uncertainty is 23670 m."
                + (" This check holds." if hold_flags["unc"] else " This check does not hold.")
            ),
            "holds": hold_flags["unc"],
        },
        {
            "what": "Drop points with coordinateUncertaintyInMeters above 25000",
            "result": (
                f"Removed {stats['n_unc25']} points. Slope {stats['unc25_slope']} km/yr "
                f"(dataset-cluster interval {stats['unc25_slope_ci'][0]} to {stats['unc25_slope_ci'][1]}, "
                f"seed {stats['unc25_seed']}, {stats['unc25_n_clusters']} clusters), n={stats['unc25_n']}. "
                f"Relative change {stats['rel_unc25']}."
                + (" This check holds." if hold_flags["unc25"] else " This check does not hold.")
            ),
            "holds": hold_flags["unc25"],
        },
        {
            "what": "Drop points with coordinateUncertaintyInMeters above 10000",
            "result": (
                f"Removed {stats['n_unc10']} points, including the Sao Paulo origin point at 23670 m. "
                f"Slope {stats['unc10_slope']} km/yr "
                f"(dataset-cluster interval {stats['unc10_slope_ci'][0]} to {stats['unc10_slope_ci'][1]}, "
                f"seed {stats['unc10_seed']}, {stats['unc10_n_clusters']} clusters), n={stats['unc10_n']}. "
                f"Relative change {stats['rel_unc10']}."
                + (" This check holds." if hold_flags["unc10"] else " This check does not hold.")
            ),
            "holds": hold_flags["unc10"],
        },
        {
            "what": "Resample the OLS slope by dataset cluster instead of by row",
            "result": (
                f"Headline unit {stats['headline_mode']}: {stats['slope_cluster_ci'][0]} to {stats['slope_cluster_ci'][1]} km/yr "
                f"(width {stats['cluster_width']}, {stats['headline_n_clusters']} clusters). "
                f"Row interval {stats['slope_ci'][0]} to {stats['slope_ci'][1]} (width {stats['row_width']}). "
                f"Cluster interval is {stats['width_ratio']} times as wide. "
                f"All three units: {stats['cluster_text']}."
                + (" The cluster interval lies above 0, so this check holds."
                   if hold_flags["cluster"] else " The cluster interval does not lie above 0, so this check does not hold.")
            ),
            "holds": hold_flags["cluster"],
        },
        {
            "what": "Compare GBIF first years with literature anchors using a two-sided window",
            "result": (
                f"Point-year lags (GBIF minus literature) are {stats['lit_lags_text']} "
                f"(median {stats['lit_median_lag']}, minimum {stats['lit_lag_min']}, maximum {stats['lit_lag_max']}). "
                f"Stated-year or approximate-arrival anchors inside ±{stats['lit_tol']} years: "
                f"{stats['n_pass_contemp']} of {stats['n_contemp']}. "
                f"A one-sided not-earlier count on that same set is {stats['n_not_earlier']} of {stats['n_contemp']}. "
                f"Argentina lag {stats['ar_lag']}. Colombia establishment lag {stats['co_established_lag']} "
                f"(first year with at least 3 records versus the alert year). "
                "The decade introduction anchor is excluded from the pass count. "
                + (" Contemporaneous agreement holds."
                   if hold_flags["literature"] else
                   " Contemporaneous agreement does not hold.")
            ),
            "holds": hold_flags["literature"],
        },
        {
            "what": "Read the OLS slope as spread since the Brazilian introduction",
            "result": (
                f"The introduction anchor is the {stats['br_decade_start']}s. "
                f"GBIF's first Brazilian year {stats['br_year']} is {stats['br_decade_lag']} years after {stats['br_decade_end']}, "
                f"and the coordinate origin is {stats['t0']}. The slope is not time since introduction."
            ),
            "holds": False,
        },
        {
            "what": "Country-resample interval for the Stylommatophora share fold lies above 1",
            "result": (
                f"Fold {stats['all_share']['fold']} "
                f"(country interval {stats['all_share']['fold_cluster_ci'][0]} to {stats['all_share']['fold_cluster_ci'][1]}, "
                f"seed {stats['all_share']['fold_cluster_seed']}, {stats['all_share']['n_fold_kept']} kept, "
                f"n={stats['all_share']['n_countries']} countries). "
                f"Record-level interval {stats['all_share']['fold_ci'][0]} to {stats['all_share']['fold_ci'][1]} is narrower and is not the sampling interval."
                + (" The country interval lies above 1, so this check holds."
                   if hold_flags["fold"] else " The country interval does not lie above 1, so this check does not hold.")
            ),
            "holds": hold_flags["fold"],
        },
        {
            "what": "Year-unit bootstrap of the Stylommatophora share fold lies above 1",
            "result": (
                f"Year-unit interval {stats['all_share']['fold_year_ci'][0]} to {stats['all_share']['fold_year_ci'][1]} "
                f"({stats['all_share']['n_year_fold_kept']} kept, seed 61) around fold {stats['all_share']['fold']}."
                + (" The interval lies above 1, so this check holds."
                   if hold_flags["year_fold"] else " The interval does not lie above 1, so this check does not hold.")
            ),
            "holds": hold_flags["year_fold"],
        },
    ]

    limitations = [
        "This brief is exploratory and not pre-registered. Thresholds for establishment, isolated first years, long steps, coordinate uncertainty, the Galapagos longitude cut and the literature window were analyst-selected. No prereg.json was backfilled.",
        "GBIF dates are detection and digitising dates. Sampling follows access and, after 2015, iNaturalist. A first year is not an introduction year. The literature comparison is the second source; publication-year anchors are not collection dates.",
        f"iNaturalist is {stats['inat_share']} of the {stats['n_scope']} scoped taxon-key records. The preserved-specimen fold is {stats['pr_share']['fold']}. Outer-front countries are absent from the non-iNaturalist coordinate set (n remaining {stats['n_noninat']}; null slope SD {stats['noninat_null_sd']}).",
        f"Ungeoreferenced Brazilian specimens already name {stats['n_states_early']} states in 2000-2004, including Ceará in {stats['ce_text_year']}, so the 2005 southeastern centroid is not the first evidence of an occupied range.",
        f"The distance curve is a staircase. The OLS dataset-cluster interval is {stats['slope_cluster_ci'][0]} to {stats['slope_cluster_ci'][1]}. The Theil-Sen slope is {stats['theil_slope']}. Leave-one-record width is {stats['leave_width']} km/yr. Mainland hull area uses a one-sided lower bound. Locality text is filled on {stats['n_loc_front']} of {stats['n_front']} envelope points.",
        "Convex-hull area includes ocean and uses a Lambert azimuthal equal-area projection centred on the origin. Galapagos points are excluded from that hull and counted separately. Gastropoda facets mix marine and terrestrial collections. Guatemala and Costa Rica zeros are absences from GBIF, read against their land-snail totals, not proof of absence on the ground. The Mexico singleton is an unverified country assignment.",
    ]

    print("dataset citations", flush=True)
    top = gbif.top_datasets(8, taxonKey=TAXON_KEY, country=SCOPE)
    datasets = [
        {
            "key": "gbif-occurrence",
            "name": "GBIF Occurrence API",
            "title": "GBIF Occurrence API",
            "version": "v1",
            "url": "https://api.gbif.org/v1/",
            "n_records": int(n_scope),
        },
        {
            "key": "gbif-backbone",
            "name": "GBIF Backbone Taxonomy",
            "title": "GBIF Backbone Taxonomy",
            "version": f"species/match Lissachatina fulica usageKey {TAXON_KEY}",
            "url": "https://api.gbif.org/v1/species/match",
            "n_records": int(stats["n_names_matched"]),
        },
        {
            "key": "openalex",
            "name": "OpenAlex",
            "title": "OpenAlex works",
            "version": "works search API",
            "url": "https://api.openalex.org/works",
            "n_records": int(stats["n_search_hits"]),
        },
    ]
    for row in top:
        key = row.get("key")
        datasets.append({
            "key": key,
            "name": row.get("title"),
            "title": row.get("title"),
            "doi": row.get("doi"),
            "version": row.get("doi") or "GBIF dataset, no DOI exposed",
            "url": f"https://www.gbif.org/dataset/{key}",
            "n_records": int(row.get("n_records") or 0),
            "license": row.get("license"),
        })
    oa_stamp = next((q["retrieved_at"] for q in literature["queries"] if q.get("retrieved_at")), None)
    related_work = []
    for anc in stats["anchors"]:
        related_work.append({
            "doi": anc["doi"],
            "title": anc["title"],
            "year": anc["publication_year"],
            "authors": anc["authors"],
            "relevance": anc["relevance"],
        })

    log = gbif.log
    sources = [
        {
            "name": "GBIF backbone match, Lissachatina fulica",
            "query": "https://api.gbif.org/v1/species/match?name=Lissachatina%20fulica",
            "n_records": int(n_global),
            "retrieved_at": retrieve(log, "species/match", "Lissachatina"),
        },
        {
            "name": "GBIF occurrence search, taxonKey 8790531, scope countries",
            "query": (
                "https://api.gbif.org/v1/occurrence/search?country=BR&country=CO&country=VE&country=EC"
                "&country=PE&country=AR&country=PY&country=CU&country=DO&country=MX&country=GT"
                "&country=CR&country=PA&taxonKey=8790531&limit=0"
            ),
            "n_records": int(n_scope),
            "retrieved_at": retrieve(log, "occurrence/search", "taxonKey=8790531", "limit=0"),
        },
        {
            "name": "GBIF occurrence search, taxonKey 8790531, scope countries, hasCoordinate true",
            "query": "occurrence/search?taxonKey=8790531&country=<13 ISO2>&hasCoordinate=true&limit=300 paging",
            "n_records": int(n_coord),
            "retrieved_at": retrieve(log, "hasCoordinate=true", "taxonKey=8790531"),
        },
        {
            "name": "GBIF occurrence search, taxonKey 8790531, scope countries, hasCoordinate false",
            "query": "occurrence/search?taxonKey=8790531&country=<13 ISO2>&hasCoordinate=false&limit=300 paging",
            "n_records": int(n_nocoord),
            "retrieved_at": retrieve(log, "hasCoordinate=false", "taxonKey=8790531"),
        },
        {
            "name": "GBIF year facet, Stylommatophora orderKey 1456, one request per scope country",
            "query": "occurrence/search?orderKey=1456&country=<ISO2>&facet=year&facetLimit=500&limit=0",
            "n_records": int(sum(sty.values())),
            "retrieved_at": retrieve(log, "orderKey=1456", "facet=year"),
        },
        {
            "name": "GBIF year facet, Gastropoda classKey 225, one request per scope country",
            "query": "occurrence/search?classKey=225&country=<ISO2>&facet=year&facetLimit=500&limit=0",
            "n_records": int(sum(gas.values())),
            "retrieved_at": retrieve(log, "classKey=225", "facet=year"),
        },
        {
            "name": "OpenAlex works search, L. fulica invasion chronology",
            "query": literature["queries"][0]["url"],
            "n_records": int(stats["n_search_hits"]),
            "retrieved_at": oa_stamp,
        },
    ]

    runtime = round(time.perf_counter() - t_start, 1)
    result = {
        "slug": "giant-african-snail-spread",
        "question": stats["question"],
        "status": "completed",
        "key_findings": findings,
        "data": {
            "sources": sources,
            "n_records_analysed": int(stats["n_name_ok"]),
            "datasets": datasets,
            "provenance": gbif.provenance(),
            "dataset_titles": dataset_titles,
        },
        "sensitivity": sensitivities,
        "limitations": limitations,
        "confidence": stats["confidence"],
        "figures": [
            {
                "file": "figures/first_year_by_country.png",
                "caption": "First accepted GBIF year of L. fulica. A line is drawn only from a non-isolated first year to the first year with at least 3 records. An orange x is an unverified country assignment.",
            },
            {
                "file": "figures/front_distance.png",
                "caption": "Step curve of the cumulative maximum distance from the first-year centroid. The faint dotted line is a linear summary of that staircase, not a crawling speed. The band is the headline cluster-bootstrap percentile. The orange segment marks the years after the last long step.",
            },
            {
                "file": "figures/record_map.png",
                "caption": "Georeferenced L. fulica records coloured by year. Open circles in the west are Galapagos iNaturalist points; they are drawn on the map and excluded from the mainland hull. The distance staircase is set by mainland and Caribbean coordinates. The cross is the first-year centroid.",
            },
            {
                "file": "figures/effort_share.png",
                "caption": "Pooled L. fulica per 1000 Stylommatophora records in 2005-2014 and 2015-2025. Vertical intervals are percentiles from resampling the scope countries, not record-level Wilson intervals.",
            },
            ],
        "countries": SCOPE,
        "related_work": related_work,
        "preregistered": False,
        "exploratory": True,
        "capsule": capsule(analysis_path="briefs/giant-african-snail-spread/analysis.py"),
        "runtime_s": runtime,
        "model": "grok-4.7",
        "details": {
            "stats": stats,
            "jumps": jumps,
            "isolated_first_years": isolated_notes,
            "effort_annual": effort_annual,
            "early_brazil_states": [raw_name[s] for s in early_states],
            "literature_queries": literature["queries"],
            "confidence_note": (
                f"{stats['confidence']} because the brief is an exploratory chronology. "
                f"The OLS slope is {stats['slope']} km/yr with dataset-cluster interval "
                f"{stats['slope_cluster_ci'][0]} to {stats['slope_cluster_ci'][1]}. "
                "The series is an iNaturalist digitisation staircase, the outer front disappears without that dataset, "
                "and ungeoreferenced 2000-2004 Brazilian states already include the Northeast. "
                "The Unix-epoch Colombia row is excluded and is not part of the slope."
            ),
        },
    }
    # Confirm plotted files match the declared list.
    if figure_files != [f["file"] for f in result["figures"]]:
        raise RuntimeError(f"figure list mismatch: {figure_files}")

    result_path = out / "result.json"
    result_path.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    write_brief(out / "brief.md", stats)
    missing = audit_numbers((out / "brief.md").read_text(encoding="utf-8"), result_path.read_text(encoding="utf-8"))
    if missing:
        raise RuntimeError(f"brief numbers missing from result.json: {sorted(set(missing))[:30]}")
    errors = validate_result(result_path)
    if errors:
        raise RuntimeError("validator: " + "; ".join(errors))
    print(f"OK slope={stats['slope']} ci={stats['slope_ci']} n={stats['n_front']} runtime_s={runtime}")


if __name__ == "__main__":
    main()
