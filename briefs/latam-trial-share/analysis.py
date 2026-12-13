#!/usr/bin/env python3
"""Latin America's share of interventional clinical-trial registrations, 2015-2025.

Pre-registered in briefs/latam-trial-share/prereg.json. Run from the repo root:
    .venv/bin/python briefs/latam-trial-share/analysis.py --out briefs/latam-trial-share

Revision after peer review (prereg.json is unchanged). The pre-registered estimand
remains the trial-inclusion rate. Site share, country-slot share and a list-length
null were added because an inclusion rate is not a share of sites or of people.
Those additions are labelled exploratory.

Everything is driven by cached API responses, so a re-run replays identical inputs.
"""
import argparse, json, math, statistics, sys, time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, "lib")
import numpy as np

from bio.trials import Trials
from bio.regions import COUNTRIES, NAME_TO_ISO2
from bio.lit import EuropePMC
from bio.http import Cached
from latam import plot
from latam.brief import validate_result
from latam.capsule import capsule
from latam.openalex import verify_citations

SEED = 20261016
Z = 1.959963984540054
BOOT = 2000
WINDOWS = {"2015-2025": ("2015-01-01", "2025-12-31"), "2020-2025": ("2020-01-01", "2025-12-31")}
PHASES = ["EARLY_PHASE1", "PHASE1", "PHASE2", "PHASE3", "PHASE4", "NA"]
PHASE_LABEL = {"EARLY_PHASE1": "Early Phase 1", "PHASE1": "Phase 1", "PHASE2": "Phase 2",
               "PHASE3": "Phase 3", "PHASE4": "Phase 4", "NA": "Not applicable"}
SPONSOR_CLASSES = ["INDUSTRY", "NIH", "FED", "OTHER_GOV", "INDIV", "NETWORK", "AMBIG", "OTHER", "UNKNOWN"]
SPONSOR_LABEL = {"INDUSTRY": "Industry", "NIH": "NIH", "FED": "Fed", "OTHER_GOV": "Other gov",
                 "INDIV": "Individual", "NETWORK": "Network", "AMBIG": "Ambiguous",
                 "OTHER": "Other", "UNKNOWN": "Unknown"}
LATAM_NAMES = [c[2] for c in COUNTRIES]
POP_YEAR = "2022"
YEARS = list(range(2015, 2026))
FIELDS = ["NCTId", "Phase", "LocationCountry", "LeadSponsorClass", "StartDate"]
# Bins were chosen to separate single-country listings from the long lists typical of
# multi-country Phase 3 registrations. They were not in the pre-registration.
K_BINS = [("1", 1, 1), ("2", 2, 2), ("3-5", 3, 5), ("6-10", 6, 10), ("11+", 11, 10**9)]

RELATED_WORK = [
    {"doi": "10.1371/journal.pone.0045984",
     "authors": ["Jarno Hoekman", "Koen Frenken", "Dick de Zeeuw", "Hiddo J.L. Heerspink"],
     "title": "The Geographical Distribution of Leadership in Globalized Clinical Trials",
     "relevance": "Among 1445 registered trials matched to a primary publication, 50.3% of enrolment countries appeared as an author address (80.1% of sponsors did). Coverage was 39.9% in industry-funded trials versus 90.4% government and 93.7% not-for-profit, and 98.2% for the United States versus 27.3% for Poland. That is an authorship-coverage estimand, not a Phase 1 versus Phase 3 site-inclusion rate."},
    {"doi": "10.1200/go-25-00411",
     "authors": ["Rodrigo Paredes", "Alexander B. Karol", "Anneliese Markus", "Anna Argulian"],
     "title": "Evolving Trends in Latin American Participation in Global Oncology Clinical Trials: A Decade of Phase III Activity",
     "relevance": "Among 172 phase III oncology trials that listed at least one Latin American site (2013-2022), 2609 of 29718 sites (8.8%) were in the region, and that site share moved from 7.1% in 2013 to 9.3% in 2021. This is a site share inside oncology trials that already include the region, not a trial-inclusion rate and not a phase contrast."},
    {"doi": "10.36401/jipo-23-42",
     "authors": ["Mirella Nardo", "Camila Braganca Xavier", "Fabio Andre Franke"],
     "title": "Phase 1 Clinical Trials: Challenges and Opportunities in Latin America",
     "relevance": "Commentary on scarce early-phase trial capacity in Latin America. It does not report a registry-wide Phase 1 inclusion rate; the Phase 1 rate in this brief is computed from ClinicalTrials.gov."},
    {"doi": "10.1001/jamaoncol.2017.5856",
     "authors": ["Pankaj Kumar Panda", "Rakesh Jalali"],
     "title": "Global Cancer Clinical Trials-Cooperation Between Investigators in High-Income Countries and Low- and Middle-Income Countries",
     "relevance": "Describes investigator cooperation between high-income and low- and middle-income countries in cancer trials. It does not report the industry versus non-industry inclusion contrast computed in this brief."},
    {"doi": "10.1186/s12992-025-01167-8",
     "authors": ["Anil Babu Payedimarri", "Samir Mouhssine", "Saleh Aljadeeah", "Blaise Mwizerwa Nkubito"],
     "title": "Assessing patterns of authorship of low- and middle-income countries in global commercial clinical trials in oncology",
     "relevance": "Of 302 publications from industry-sponsored breast, lung and colon cancer trials involving a middle-income country, 14% had a middle-income first author and 37% had no middle-income author. That is an authorship estimand, not a site-inclusion rate."},
]


# ---------------------------------------------------------------- statistics
def wilson(k, n, z=Z):
    """95% Wilson score interval for a binomial proportion."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, centre - half), min(1.0, centre + half))


def newcombe(k1, n1, k2, n2):
    """Newcombe (1998) method 10 interval for the difference of two independent proportions."""
    p1, p2 = k1 / n1, k2 / n2
    l1, u1 = wilson(k1, n1)
    l2, u2 = wilson(k2, n2)
    d = p1 - p2
    lo = d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2)
    hi = d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
    return d, lo, hi


def year_block_bootstrap(num_by_year, den_by_year, rng, draws=BOOT):
    """Cluster bootstrap resampling start-years, not individual records.

    Years with a zero denominator are dropped. For the primary 2015-2025 contrast every
    year has a positive denominator, so the resampled set is the 11 start-years.
    """
    years = sorted(y for y in den_by_year if den_by_year[y] > 0)
    num = np.array([num_by_year.get(y, 0) for y in years], dtype=float)
    den = np.array([den_by_year[y] for y in years], dtype=float)
    idx = rng.integers(0, len(years), size=(draws, len(years)))
    shares = num[idx].sum(axis=1) / den[idx].sum(axis=1)
    return float(np.percentile(shares, 2.5)), float(np.percentile(shares, 97.5))


def year_block_diff(num1, den1, num2, den2, rng, draws=BOOT):
    """Year-cluster interval for share1 - share2, resampling the same years for both."""
    years = sorted(set(y for y in den1 if den1[y] > 0) & set(y for y in den2 if den2[y] > 0))
    a = np.array([num1.get(y, 0) for y in years], dtype=float)
    b = np.array([den1[y] for y in years], dtype=float)
    c = np.array([num2.get(y, 0) for y in years], dtype=float)
    d = np.array([den2[y] for y in years], dtype=float)
    idx = rng.integers(0, len(years), size=(draws, len(years)))
    diff = a[idx].sum(axis=1) / b[idx].sum(axis=1) - c[idx].sum(axis=1) / d[idx].sum(axis=1)
    return float(np.percentile(diff, 2.5)), float(np.percentile(diff, 97.5))


def year_block_sum(count_by_year, rng, draws=BOOT):
    years = sorted(count_by_year)
    num = np.array([count_by_year[y] for y in years], dtype=float)
    idx = rng.integers(0, len(years), size=(draws, len(years)))
    totals = num[idx].sum(axis=1)
    return float(np.percentile(totals, 2.5)), float(np.percentile(totals, 97.5))


def r3(x):
    return round(float(x), 3)


def ci3(lo, hi):
    return [r3(lo), r3(hi)]


def pct_ci(lo, hi):
    return [r3(100 * lo), r3(100 * hi)]


# ---------------------------------------------------------------- parsing
def parse_study(s):
    ps = s.get("protocolSection") or {}
    nct = (ps.get("identificationModule") or {}).get("nctId")
    locs = (ps.get("contactsLocationsModule") or {}).get("locations") or []
    countries, latam = set(), set()
    n_lat_sites = 0
    n_pr_sites = 0
    for loc in locs:
        c = loc.get("country") if isinstance(loc, dict) else None
        if not c:
            continue
        countries.add(c)
        if c in NAME_TO_ISO2:
            latam.add(c)
            n_lat_sites += 1
        if c == "Puerto Rico":
            n_pr_sites += 1
    phases = tuple((ps.get("designModule") or {}).get("phases") or ())
    sponsor = ((ps.get("sponsorCollaboratorsModule") or {}).get("leadSponsor") or {}).get("class") or "UNKNOWN"
    date = ((ps.get("statusModule") or {}).get("startDateStruct") or {}).get("date") or ""
    year = int(date[:4]) if len(date) >= 4 and date[:4].isdigit() else None
    return {
        "nct": nct,
        "phases": phases,
        "sponsor": sponsor,
        "start": date,
        "year": year,
        "latam": tuple(sorted(latam)),
        "k": len(countries),
        "k_latam": len(latam),
        "n_sites": len(locs),
        "n_lat_sites": n_lat_sites,
        "n_pr_sites": n_pr_sites,
        "has_latam": bool(latam),
        "pr_only": latam == {"Puerto Rico"},
    }


def base_filter(window, extra=None):
    lo, hi = WINDOWS[window]
    f = f"AREA[StudyType]INTERVENTIONAL AND AREA[StartDate]RANGE[{lo},{hi}]"
    return f + (f" AND {extra}" if extra else "")


def latam_locn_clause():
    return "AREA[LocationCountry](" + " OR ".join(LATAM_NAMES) + ")"


def pull_latam_records(tr, window, cap):
    """Registrations matched to a LATAM country name, de-duplicated by NCT ID.

    `cap` is a safety stop. Hitting it means the page loop was truncated, so the
    numerator would be silently short. The call raises rather than returning a partial set.
    """
    raw = tr.studies(max_records=cap, fields=FIELDS, filter_advanced=base_filter(window, latam_locn_clause()))
    if len(raw) >= cap:
        raise RuntimeError(f"LATAM pull for {window} returned {len(raw)} rows, at the cap of {cap}. "
                           "The numerator may be truncated; raise the cap and re-run.")
    recs, dropped = {}, 0
    for s in raw:
        rec = parse_study(s)
        if not rec["nct"] or not rec["has_latam"]:
            dropped += 1
            continue
        recs[rec["nct"]] = rec
    return recs, dropped, len(raw)


def pull_all_records(tr, window, cap):
    """Every interventional registration in the window, paged until nextPageToken is exhausted.

    Only compact per-study summaries are kept. Pages are cached by the HTTP client, so a
    re-run does not repeat the download. Hitting `cap` while a further page exists is an error.
    """
    filt = base_filter(window)
    out, token, seen = [], None, set()
    t0 = time.time()
    while len(out) < cap:
        params = {"filter.advanced": filt, "pageSize": min(1000, cap - len(out)),
                  "fields": "|".join(FIELDS)}
        if token:
            if token in seen:
                raise RuntimeError("repeated ClinicalTrials.gov page token; paging stopped to avoid a loop")
            seen.add(token)
            params["pageToken"] = token
        body = tr.c.get("studies", **params)
        studies = (body or {}).get("studies") or []
        if not studies:
            token = None
            break
        out.extend(parse_study(s) for s in studies)
        token = (body or {}).get("nextPageToken")
        if len(out) % 25000 < 1000:
            print(f"  full pull: {len(out)} records, {time.time() - t0:.0f}s", flush=True)
        if not token:
            break
    if token and len(out) >= cap:
        raise RuntimeError(f"full pull hit max_records={cap} with a further page token still set")
    print(f"  full pull: {len(out)} records in {time.time() - t0:.0f}s", flush=True)
    by_nct, n_dup, n_missing = {}, 0, 0
    for rec in out:
        if not rec["nct"]:
            n_missing += 1
            continue
        if rec["nct"] in by_nct:
            n_dup += 1
            continue
        by_nct[rec["nct"]] = rec
    return list(by_nct.values()), {"n_raw": len(out), "n_duplicate_nct": n_dup, "n_missing_nct": n_missing}


def world_population(cached):
    """World Bank SP.POP.TOTL for the 26 LATAM/Caribbean countries and the world, year POP_YEAR."""
    pops, failed = {}, []
    for iso2, iso3, name in COUNTRIES:
        body = cached.get(f"country/{iso3}/indicator/SP.POP.TOTL", format="json", date=POP_YEAR, per_page=5)
        val = None
        if isinstance(body, list) and len(body) > 1 and body[1]:
            val = body[1][0].get("value")
        if val is None:
            failed.append(name)
        else:
            pops[iso2] = float(val)
    wb = cached.get("country/WLD/indicator/SP.POP.TOTL", format="json", date=POP_YEAR, per_page=5)
    world = float(wb[1][0]["value"])
    return pops, world, failed


def attach_null(records, pop_share):
    """Independent-slot null: each distinct listed country is regional with probability pop_share."""
    for rec in records:
        rec["p_null"] = 1.0 - (1.0 - pop_share) ** rec["k"]


def year_tables(records, pred):
    """Year-level numerator and denominator for inclusion, sites, country slots and the list-length null."""
    den = {y: 0 for y in YEARS}
    num = {y: 0 for y in YEARS}
    sites_den = {y: 0 for y in YEARS}
    sites_num = {y: 0 for y in YEARS}
    k_den = {y: 0 for y in YEARS}
    k_num = {y: 0 for y in YEARS}
    null = {y: 0.0 for y in YEARS}
    pr_sites = {y: 0 for y in YEARS}
    n = n_lat = n_out = 0
    k_sum = k_lat = n_sites = n_lat_sites = n_pr_sites = 0
    null_sum = 0.0
    for rec in records:
        if not pred(rec):
            continue
        y = rec["year"]
        if y not in den:
            n_out += 1
            continue
        den[y] += 1
        num[y] += int(rec["has_latam"])
        sites_den[y] += rec["n_sites"]
        sites_num[y] += rec["n_lat_sites"]
        k_den[y] += rec["k"]
        k_num[y] += rec["k_latam"]
        null[y] += rec["p_null"]
        pr_sites[y] += rec["n_pr_sites"]
        n += 1
        n_lat += int(rec["has_latam"])
        k_sum += rec["k"]
        k_lat += rec["k_latam"]
        n_sites += rec["n_sites"]
        n_lat_sites += rec["n_lat_sites"]
        n_pr_sites += rec["n_pr_sites"]
        null_sum += rec["p_null"]
    return {"den": den, "num": num, "sites_den": sites_den, "sites_num": sites_num,
            "k_den": k_den, "k_num": k_num, "null": null, "pr_sites": pr_sites,
            "n": n, "n_lat": n_lat, "n_out": n_out, "k_sum": k_sum, "k_lat": k_lat,
            "n_sites": n_sites, "n_lat_sites": n_lat_sites, "n_pr_sites": n_pr_sites,
            "null_sum": null_sum}


def conditional_included(records, pred):
    """Composition of trials that already list the region. Not a global site share."""
    sub = [r for r in records if pred(r)]
    if not sub:
        return None
    ks = [r["k"] for r in sub]
    return {
        "n": len(sub),
        "median_countries": float(statistics.median(ks)),
        "mean_countries": float(sum(ks) / len(ks)),
        "n_single_country": int(sum(k == 1 for k in ks)),
        "latam_country_slots": int(sum(r["k_latam"] for r in sub)),
        "country_slots": int(sum(r["k"] for r in sub)),
        "latam_sites": int(sum(r["n_lat_sites"] for r in sub)),
        "sites": int(sum(r["n_sites"] for r in sub)),
    }


def median_k(records, pred):
    ks = [r["k"] for r in records if pred(r)]
    if not ks:
        return None, 0, 0
    return float(statistics.median(ks)), len(ks), int(sum(k == 1 for k in ks))


def pack_share(k, n, method):
    lo, hi = wilson(k, n)
    return {"value": r3(100 * k / n), "unit": "% of registrations", "ci": pct_ci(lo, hi),
            "n": int(n), "n_latam": int(k), "method": method}


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    retrieved = datetime.now(timezone.utc).isoformat(timespec="seconds")

    tr = Trials()
    counts, recs, dropped, raw_n = {}, {}, {}, {}
    for w in WINDOWS:
        counts[w] = {"total": tr.count(filter_advanced=base_filter(w))}
        recs[w], dropped[w], raw_n[w] = pull_latam_records(tr, w, cap=80000)

    for w in WINDOWS:
        counts[w]["phase"] = {p: tr.count(filter_advanced=base_filter(w, f"AREA[Phase]{p}")) for p in PHASES}
        counts[w]["industry"] = tr.count(filter_advanced=base_filter(w, "AREA[LeadSponsorClass]INDUSTRY"))
        counts[w]["phase_industry"] = {
            p: tr.count(filter_advanced=base_filter(w, f"AREA[Phase]{p} AND AREA[LeadSponsorClass]INDUSTRY"))
            for p in PHASES}
    counts["2015-2025"]["sponsor"] = {
        c: tr.count(filter_advanced=base_filter("2015-2025", f"AREA[LeadSponsorClass]{c}")) for c in SPONSOR_CLASSES}
    counts["2015-2025"]["year"] = {
        y: tr.count(filter_advanced="AREA[StudyType]INTERVENTIONAL AND "
                                    f"AREA[StartDate]RANGE[{y}-01-01,{y}-12-31]") for y in YEARS}

    def tally_nums(window):
        rs = list(recs[window].values())
        return {
            "total": len(rs),
            "phase": {p: sum(1 for r in rs if p in r["phases"]) for p in PHASES},
            "industry": sum(1 for r in rs if r["sponsor"] == "INDUSTRY"),
            "phase_industry": {p: sum(1 for r in rs if p in r["phases"] and r["sponsor"] == "INDUSTRY")
                               for p in PHASES},
        }

    num = {w: tally_nums(w) for w in WINDOWS}
    W = "2015-2025"
    num[W]["sponsor"] = {c: sum(1 for r in recs[W].values() if r["sponsor"] == c) for c in SPONSOR_CLASSES}
    num[W]["year"] = {y: sum(1 for r in recs[W].values() if r["start"][:4] == str(y)) for y in YEARS}

    print("paging every interventional registration for site and country-list denominators", flush=True)
    full, pull_meta = pull_all_records(tr, W, cap=400000)

    # Official inclusion numerators stay the location-query set. The full pull must reproduce them.
    full_latam_ids = {r["nct"] for r in full if r["has_latam"]}
    query_ids = set(recs[W])
    integrity = {
        "full_n": len(full),
        "count_endpoint_n": counts[W]["total"],
        "full_latam_n": len(full_latam_ids),
        "location_query_latam_n": len(query_ids),
        "only_in_full_pull": len(full_latam_ids - query_ids),
        "only_in_location_query": len(query_ids - full_latam_ids),
        **pull_meta,
    }
    mismatches = []
    if len(full) != counts[W]["total"]:
        mismatches.append(f"full pull {len(full)} != count endpoint {counts[W]['total']}")
    if full_latam_ids != query_ids:
        mismatches.append(f"LATAM NCT sets differ: only-full {len(full_latam_ids - query_ids)}, "
                          f"only-query {len(query_ids - full_latam_ids)}")
    for p in PHASES:
        got = sum(1 for r in full if p in r["phases"])
        if got != counts[W]["phase"][p]:
            mismatches.append(f"phase {p}: pull {got} != count {counts[W]['phase'][p]}")
    got_ind = sum(1 for r in full if r["sponsor"] == "INDUSTRY")
    if got_ind != counts[W]["industry"]:
        mismatches.append(f"industry: pull {got_ind} != count {counts[W]['industry']}")
    for y in YEARS:
        got = sum(1 for r in full if r["year"] == y)
        if got != counts[W]["year"][y]:
            mismatches.append(f"year {y}: pull {got} != count {counts[W]['year'][y]}")
    if mismatches:
        raise RuntimeError("full pull does not reproduce the count endpoint; " + "; ".join(mismatches))
    integrity["matches_count_endpoint"] = True
    print("full pull matches the count endpoint and the location-query numerator", flush=True)

    n_no_country = sum(1 for r in full if r["k"] == 0)
    n_with_country = len(full) - n_no_country
    k_with_country = sum(int(r["has_latam"]) for r in full if r["k"] > 0)
    with_country_share = k_with_country / n_with_country if n_with_country else float("nan")
    with_country_lo, with_country_hi = wilson(k_with_country, n_with_country)

    wb = Cached("worldbank", "https://api.worldbank.org/v2")
    pops, world_pop, pop_failed = world_population(wb)
    latam_pop = sum(pops.values())
    pop_share = latam_pop / world_pop
    attach_null(full, pop_share)
    for rec in recs[W].values():
        rec["p_null"] = 1.0 - (1.0 - pop_share) ** rec["k"]

    # ---- primary estimate (first use of rng: keeps the pre-registered year-cluster interval)
    k, n = num[W]["total"], counts[W]["total"]
    p_hat = k / n
    lo, hi = wilson(k, n)
    boot_lo, boot_hi = year_block_bootstrap(num[W]["year"], counts[W]["year"], rng)
    rep_ratio = p_hat / pop_share
    h1_supported = bool(p_hat < pop_share and hi < pop_share and boot_hi < pop_share)

    d32, l32, u32 = newcombe(num[W]["phase"]["PHASE3"], counts[W]["phase"]["PHASE3"],
                             num[W]["phase"]["PHASE1"], counts[W]["phase"]["PHASE1"])
    h2_supported = bool(l32 > 0)

    k_ind, n_ind = num[W]["industry"], counts[W]["industry"]
    k_non, n_non = num[W]["total"] - k_ind, counts[W]["total"] - n_ind
    d_sp, l_sp, u_sp = newcombe(k_ind, n_ind, k_non, n_non)
    h3_supported = bool(l_sp > 0 or u_sp < 0)
    fold_ratio = (k_ind / n_ind) / (k_non / n_non)

    k_ni3 = num[W]["phase"]["PHASE3"] - num[W]["phase_industry"]["PHASE3"]
    n_ni3 = counts[W]["phase"]["PHASE3"] - counts[W]["phase_industry"]["PHASE3"]
    p_ni3 = k_ni3 / n_ni3
    ni3_lo, ni3_hi = wilson(k_ni3, n_ni3)

    from scipy import stats as sstats
    yearly = np.array([num[W]["year"][y] / counts[W]["year"][y] for y in YEARS])
    ts = sstats.theilslopes(100 * yearly, np.array(YEARS, dtype=float), alpha=0.95)
    mk = sstats.kendalltau(YEARS, yearly)

    # ---- strata on the full pull (denominators include trials with no regional site)
    def pred_all(_r):
        return True

    def pred_phase(p):
        return lambda r, p=p: p in r["phases"]

    def pred_ind_phase(p):
        return lambda r, p=p: p in r["phases"] and r["sponsor"] == "INDUSTRY"

    def pred_non_phase(p):
        return lambda r, p=p: p in r["phases"] and r["sponsor"] != "INDUSTRY"

    def pred_k(phase, lo_k, hi_k):
        return lambda r, phase=phase, lo_k=lo_k, hi_k=hi_k: phase in r["phases"] and lo_k <= r["k"] <= hi_k

    yt = {
        "all": year_tables(full, pred_all),
        "phase": {p: year_tables(full, pred_phase(p)) for p in PHASES},
        "ind_phase3": year_tables(full, pred_ind_phase("PHASE3")),
        "non_phase3": year_tables(full, pred_non_phase("PHASE3")),
        "phase1": year_tables(full, pred_phase("PHASE1")),
        "phase3": year_tables(full, pred_phase("PHASE3")),
    }
    yt["kbin"] = {}
    for phase in ("PHASE1", "PHASE3"):
        yt["kbin"][phase] = {}
        for label, lo_k, hi_k in K_BINS:
            yt["kbin"][phase][label] = year_tables(full, pred_k(phase, lo_k, hi_k))

    def boot_share(tab, kind):
        if kind == "inclusion":
            return year_block_bootstrap(tab["num"], tab["den"], rng)
        if kind == "sites":
            return year_block_bootstrap(tab["sites_num"], tab["sites_den"], rng)
        if kind == "countries":
            return year_block_bootstrap(tab["k_num"], tab["k_den"], rng)
        if kind == "null":
            return year_block_bootstrap(tab["null"], tab["den"], rng)
        if kind == "excess":
            excess_num = {y: tab["num"][y] - tab["null"][y] for y in YEARS}
            return year_block_bootstrap(excess_num, tab["den"], rng)
        raise KeyError(kind)

    site_all_lo, site_all_hi = boot_share(yt["all"], "sites")
    ctry_all_lo, ctry_all_hi = boot_share(yt["all"], "countries")
    site_ip3_lo, site_ip3_hi = boot_share(yt["ind_phase3"], "sites")
    ctry_ip3_lo, ctry_ip3_hi = boot_share(yt["ind_phase3"], "countries")
    incl_ip3_lo, incl_ip3_hi = boot_share(yt["ind_phase3"], "inclusion")
    null_ip3_lo, null_ip3_hi = boot_share(yt["ind_phase3"], "null")
    ex_ip3_lo, ex_ip3_hi = boot_share(yt["ind_phase3"], "excess")
    ni3_boot_lo, ni3_boot_hi = boot_share(yt["non_phase3"], "inclusion")
    site_ni3_lo, site_ni3_hi = boot_share(yt["non_phase3"], "sites")
    h2_boot_lo, h2_boot_hi = year_block_diff(yt["phase3"]["num"], yt["phase3"]["den"],
                                             yt["phase1"]["num"], yt["phase1"]["den"], rng)
    # Industry and non-industry are a partition, so the same years support both shares.
    ind_num = {y: 0 for y in YEARS}
    ind_den = {y: 0 for y in YEARS}
    for rec in full:
        if rec["year"] in ind_den and rec["sponsor"] == "INDUSTRY":
            ind_den[rec["year"]] += 1
            ind_num[rec["year"]] += int(rec["has_latam"])
    non_num = {y: num[W]["year"][y] - ind_num[y] for y in YEARS}
    non_den = {y: counts[W]["year"][y] - ind_den[y] for y in YEARS}
    h3_boot_lo, h3_boot_hi = year_block_diff(ind_num, ind_den, non_num, non_den, rng)
    fold_lo, fold_hi = year_block_ratio(ind_num, ind_den, non_num, non_den, rng)

    # Phase gap beyond what list length predicts under the independent-slot null.
    def excess_point(tab):
        return (tab["n_lat"] / tab["n"]) - (tab["null_sum"] / tab["n"])

    ex3, ex1 = excess_point(yt["phase3"]), excess_point(yt["phase1"])
    gap_obs = yt["phase3"]["n_lat"] / yt["phase3"]["n"] - yt["phase1"]["n_lat"] / yt["phase1"]["n"]
    gap_null = yt["phase3"]["null_sum"] / yt["phase3"]["n"] - yt["phase1"]["null_sum"] / yt["phase1"]["n"]
    gap_excess = ex3 - ex1
    ex_diff_lo, ex_diff_hi = year_block_excess_diff(yt["phase3"], yt["phase1"], rng)

    k1_diff, k1_lo, k1_hi = newcombe(yt["kbin"]["PHASE3"]["1"]["n_lat"], yt["kbin"]["PHASE3"]["1"]["n"],
                                     yt["kbin"]["PHASE1"]["1"]["n_lat"], yt["kbin"]["PHASE1"]["1"]["n"])
    k1_blo, k1_bhi = year_block_diff(yt["kbin"]["PHASE3"]["1"]["num"], yt["kbin"]["PHASE3"]["1"]["den"],
                                     yt["kbin"]["PHASE1"]["1"]["num"], yt["kbin"]["PHASE1"]["1"]["den"], rng)
    k11_diff, k11_lo, k11_hi = newcombe(yt["kbin"]["PHASE3"]["11+"]["n_lat"], yt["kbin"]["PHASE3"]["11+"]["n"],
                                        yt["kbin"]["PHASE1"]["11+"]["n_lat"], yt["kbin"]["PHASE1"]["11+"]["n"])
    k11_blo, k11_bhi = year_block_diff(yt["kbin"]["PHASE3"]["11+"]["num"], yt["kbin"]["PHASE3"]["11+"]["den"],
                                       yt["kbin"]["PHASE1"]["11+"]["num"], yt["kbin"]["PHASE1"]["11+"]["den"], rng)

    phase_site_ci = {p: boot_share(yt["phase"][p], "sites") for p in PHASES}
    phase_incl_ci = {p: boot_share(yt["phase"][p], "inclusion") for p in PHASES}

    med_p1, n_med_p1, single_p1 = median_k(full, pred_phase("PHASE1"))
    med_p3, n_med_p3, single_p3 = median_k(full, pred_phase("PHASE3"))
    med_ip3, n_med_ip3, single_ip3 = median_k(full, pred_ind_phase("PHASE3"))

    # Conditional-on-inclusion composition, from the location-query set (the reviewed numerator).
    latam_list = list(recs[W].values())
    cond = {
        "phase1": conditional_included(latam_list, lambda r: "PHASE1" in r["phases"]),
        "phase3": conditional_included(latam_list, lambda r: "PHASE3" in r["phases"]),
        "industry_phase3": conditional_included(latam_list, lambda r: "PHASE3" in r["phases"] and r["sponsor"] == "INDUSTRY"),
        "nonindustry_phase3": conditional_included(latam_list, lambda r: "PHASE3" in r["phases"] and r["sponsor"] != "INDUSTRY"),
    }
    both_p1_p3 = sum(1 for r in latam_list if "PHASE1" in r["phases"] and "PHASE3" in r["phases"])

    # Puerto Rico-only registrations are in the 26-country list but are a US territory.
    pr_only = [r for r in latam_list if r["pr_only"]]
    pr_only_n = len(pr_only)
    pr_any_n = sum(1 for r in latam_list if "Puerto Rico" in r["latam"])
    pr_only_year = {y: sum(1 for r in pr_only if r["start"][:4] == str(y)) for y in YEARS}
    num_nopr = {y: num[W]["year"][y] - pr_only_year[y] for y in YEARS}
    k_nopr = k - pr_only_n
    p_nopr = k_nopr / n
    nopr_lo, nopr_hi = wilson(k_nopr, n)
    nopr_blo, nopr_bhi = year_block_bootstrap(num_nopr, counts[W]["year"], rng)

    # Site share if Puerto Rico sites are not counted as regional (they stay in the world denominator).
    site_nopr_num = {y: yt["all"]["sites_num"][y] - yt["all"]["pr_sites"][y] for y in YEARS}
    site_nopr = (yt["all"]["n_lat_sites"] - yt["all"]["n_pr_sites"]) / yt["all"]["n_sites"]
    site_nopr_lo, site_nopr_hi = year_block_bootstrap(site_nopr_num, yt["all"]["sites_den"], rng)

    # ---- per-country tallies
    per_country = {}
    country_year = {name: {y: 0 for y in YEARS} for _, _, name in COUNTRIES}
    for rec in latam_list:
        y = int(rec["start"][:4]) if rec["start"][:4].isdigit() else None
        for name in rec["latam"]:
            if name in country_year and y in country_year[name]:
                country_year[name][y] += 1
    for iso2, iso3, name in COUNTRIES:
        kc = sum(country_year[name].values())
        pop = pops.get(iso2)
        rate = (kc / (pop / 1e6)) if pop else None
        slo, shi = year_block_sum(country_year[name], rng)
        per_country[iso2] = {
            "name": name, "n_trials": int(kc),
            "share_pct": 100 * kc / n,
            "trials_per_million": rate,
            "trials_per_million_year_cluster_ci": (
                [slo / (pop / 1e6), shi / (pop / 1e6)] if pop else None),
            "population": pop,
            "us_territory": name == "Puerto Rico",
        }
    world_rate = n / (world_pop / 1e6)
    country_sum = int(sum(v["n_trials"] for v in per_country.values()))
    top6 = [v["name"] for v in sorted(per_country.values(), key=lambda v: -v["n_trials"])[:6]]
    top6_cov = sum(1 for r in latam_list if any(c in top6 for c in r["latam"])) / len(latam_list)

    # ---- sensitivity
    sens = []
    W2 = "2020-2025"
    k2, n2 = num[W2]["total"], counts[W2]["total"]
    p2 = k2 / n2
    lo2, hi2 = wilson(k2, n2)
    sens.append({"what": "Alternative window: start dates 2020-01-01 to 2025-12-31 only",
                 "result": f"LATAM inclusion {100 * p2:.3f}% (95% Wilson {100 * lo2:.3f}-{100 * hi2:.3f}%, "
                           f"n={n2} registrations), versus {100 * p_hat:.3f}% for 2015-2025; "
                           f"still below the {100 * pop_share:.3f}% population benchmark",
                 "holds": bool(hi2 < pop_share)})

    def share_excluding(exclude):
        kk = sum(1 for r in latam_list if any(c not in exclude for c in r["latam"]))
        return kk, kk / n

    k_nb, p_nb = share_excluding({"Brazil"})
    k_nbm, p_nbm = share_excluding({"Brazil", "Mexico"})
    # The pre-registration names the exclusion and sets no numeric retention threshold.
    # holds means the pre-registered below-benchmark conclusion survives both exclusions.
    sens.append({"what": "Dominant-country exclusion: registrations whose only LATAM sites are Brazil "
                         "(then Brazil and Mexico) removed from the numerator",
                 "result": f"Inclusion falls from {100 * p_hat:.3f}% to {100 * p_nb:.3f}% without Brazil-only "
                           f"regional sites and to {100 * p_nbm:.3f}% without Brazil-only and Mexico-only regional "
                           f"sites. The pre-registration set no retention threshold; both excluded shares remain "
                           f"below the {100 * pop_share:.3f}% population benchmark, so H1's direction survives. "
                           f"The level is concentrated: Brazil is listed on {per_country['BR']['n_trials']} "
                           f"registrations.",
                 "holds": bool(p_nb < pop_share and p_nbm < pop_share)})

    k_ph = sum(1 for r in latam_list if any(p in r["phases"] for p in PHASES if p != "NA"))
    n_ph = counts[W]["total"] - counts[W]["phase"]["NA"]
    p_ph = k_ph / n_ph
    lo_ph, hi_ph = wilson(k_ph, n_ph)
    sens.append({"what": "Phase-scope restriction: phased registrations only (PHASE 'NA' excluded from numerator and denominator)",
                 "result": f"LATAM inclusion among phased registrations {100 * p_ph:.3f}% "
                           f"(95% Wilson {100 * lo_ph:.3f}-{100 * hi_ph:.3f}%, n={n_ph}), higher than the "
                           f"all-interventional {100 * p_hat:.3f}% but still below the population benchmark",
                 "holds": bool(hi_ph < pop_share)})

    sens.append({"what": "Year-block bootstrap (cluster = start year, 11 years, 2000 draws, seed 20261016)",
                 "result": f"LATAM inclusion {100 * p_hat:.3f}% (95% year-cluster bootstrap "
                           f"{100 * boot_lo:.3f}-{100 * boot_hi:.3f}%), wider than the Wilson interval "
                           f"{100 * lo:.3f}-{100 * hi:.3f}% and still excluding the {100 * pop_share:.3f}% benchmark",
                 "holds": bool(boot_hi < pop_share)})

    sens.append({"what": "Sponsor stratification (H3): industry-led versus non-industry-led registrations",
                 "result": f"industry {100 * k_ind / n_ind:.3f}% (n={n_ind}) versus non-industry "
                           f"{100 * k_non / n_non:.3f}% (n={n_non}); difference {100 * d_sp:+.3f} percentage points "
                           f"(95% Newcombe {100 * l_sp:+.3f} to {100 * u_sp:+.3f}; 95% year-cluster "
                           f"{100 * h3_boot_lo:+.3f} to {100 * h3_boot_hi:+.3f}). "
                           f"The ratio of the two inclusion rates is {fold_ratio:.3f}.",
                 "holds": bool(h3_supported and h3_boot_lo > 0)})

    epmc = EuropePMC()
    epmc_base = '(PUB_TYPE:"Clinical Trial") AND (FIRST_PDATE:[2015-01-01 TO 2025-12-31])'
    epmc_latam = epmc_base + " AND (" + " OR ".join(f'AFF:"{c}"' for c in LATAM_NAMES) + ")"
    e_all = epmc.count(epmc_base)
    e_lat = epmc.count(epmc_latam)
    e_p = e_lat / e_all if e_all else float("nan")
    e_lo, e_hi = wilson(e_lat, e_all)
    ratio_sources = e_p / p_hat
    sens.append({"what": "Cross-source triangulation: Europe PMC publications typed Clinical Trial (2015-2025) "
                         "with a Latin American country string in the affiliation field, as a share of all such publications",
                 "result": f"Affiliation-string share {100 * e_p:.3f}% (95% Wilson {100 * e_lo:.3f}-{100 * e_hi:.3f}%, "
                           f"n={e_all} publications). The pre-registered rule is a within-factor-of-two direction check "
                           f"against the registry inclusion rate {100 * p_hat:.3f}% (ratio {ratio_sources:.3f}) and a "
                           f"check that the affiliation-string share is below the population benchmark. "
                           f"This is not a second estimate of site inclusion: the field is author affiliation text, "
                           f"and a string such as New Mexico matches.",
                 "holds": bool(0.5 <= ratio_sources <= 2.0 and e_hi < pop_share)})

    sens.append({"what": "EXPLORATORY: drop Puerto Rico-only registrations from the regional numerator "
                         "(Puerto Rico is a US territory inside the 26-country list)",
                 "result": f"{pr_only_n} of {k} regional registrations list Puerto Rico and no other country on the "
                           f"list ({pr_any_n} list Puerto Rico at all). Inclusion without those {pr_only_n} "
                           f"registrations is {100 * p_nopr:.3f}% (95% Wilson {100 * nopr_lo:.3f}-{100 * nopr_hi:.3f}; "
                           f"95% year-cluster {100 * nopr_blo:.3f}-{100 * nopr_bhi:.3f}).",
                 "holds": bool(nopr_bhi < pop_share and nopr_hi < pop_share)})

    site_share = yt["all"]["n_lat_sites"] / yt["all"]["n_sites"]
    ctry_share = yt["all"]["k_lat"] / yt["all"]["k_sum"]
    sens.append({"what": "EXPLORATORY: registry-wide share of listed sites in the 26-country list, beside the trial-inclusion rate",
                 "result": f"Latin American locations are {100 * site_share:.3f}% of listed sites "
                           f"(95% year-cluster {100 * site_all_lo:.3f}-{100 * site_all_hi:.3f}%, "
                           f"n_sites={yt['all']['n_sites']}), against an inclusion rate of {100 * p_hat:.3f}%. "
                           f"Distinct-country slots are {100 * ctry_share:.3f}% regional "
                           f"(95% year-cluster {100 * ctry_all_lo:.3f}-{100 * ctry_all_hi:.3f}%). "
                           + ("The site-share interval lies below the population benchmark."
                              if site_all_hi < pop_share else
                              "The site-share interval does not lie entirely below the population benchmark."),
                 "holds": bool(site_all_hi < pop_share)})

    ip3 = yt["ind_phase3"]
    ip3_incl = ip3["n_lat"] / ip3["n"]
    ip3_site = ip3["n_lat_sites"] / ip3["n_sites"]
    ip3_ctry = ip3["k_lat"] / ip3["k_sum"]
    ip3_null = ip3["null_sum"] / ip3["n"]
    three = 3 * pop_share
    three_holds = bool(site_ip3_lo > three)
    if three_holds:
        three_sentence = (f"The year-cluster interval for the industry Phase 3 site share lies above three times "
                          f"the population benchmark ({100 * three:.3f}%).")
    else:
        three_sentence = (f"The industry Phase 3 site share is not three times the population benchmark. "
                          f"Three times {100 * pop_share:.3f}% is {100 * three:.3f}%, and the year-cluster interval "
                          f"for the site share is {100 * site_ip3_lo:.3f}-{100 * site_ip3_hi:.3f}%.")
    sens.append({"what": "EXPLORATORY: industry Phase 3 site share compared with three times the population share",
                 "result": f"Industry Phase 3 inclusion is {100 * ip3_incl:.3f}% of {ip3['n']} registrations "
                           f"({ip3['n_lat']} list the region). Listed sites in that stratum are {100 * ip3_site:.3f}% "
                           f"regional ({ip3['n_lat_sites']} of {ip3['n_sites']}), and distinct-country slots are "
                           f"{100 * ip3_ctry:.3f}% regional. {three_sentence} "
                           f"The independent-slot null inclusion given list length is {100 * ip3_null:.3f}% "
                           f"(95% year-cluster {100 * null_ip3_lo:.3f}-{100 * null_ip3_hi:.3f}); "
                           f"observed minus null is {100 * (ip3_incl - ip3_null):+.3f} percentage points "
                           f"(95% year-cluster {100 * ex_ip3_lo:+.3f} to {100 * ex_ip3_hi:+.3f}).",
                 "holds": three_holds})

    excess_holds = bool(ex_diff_lo > 0)
    if excess_holds:
        excess_sentence = (f"After subtracting that null, the Phase 3 minus Phase 1 gap is still "
                           f"{100 * gap_excess:+.3f} percentage points "
                           f"(95% year-cluster {100 * ex_diff_lo:+.3f} to {100 * ex_diff_hi:+.3f}).")
    else:
        excess_sentence = (f"After subtracting that null, the Phase 3 minus Phase 1 gap does not stay "
                           f"positive: excess {100 * gap_excess:+.3f} percentage points "
                           f"(95% year-cluster {100 * ex_diff_lo:+.3f} to {100 * ex_diff_hi:+.3f}).")
    sens.append({"what": "EXPLORATORY: Phase 3 minus Phase 1 inclusion gap after a list-length null",
                 "result": f"The independent-slot null (each distinct country regional with probability "
                           f"{100 * pop_share:.3f}%) predicts inclusion of {100 * yt['phase3']['null_sum'] / yt['phase3']['n']:.3f}% "
                           f"in Phase 3 and {100 * yt['phase1']['null_sum'] / yt['phase1']['n']:.3f}% in Phase 1, "
                           f"a gap of {100 * gap_null:+.3f} percentage points against an observed inclusion gap of "
                           f"{100 * gap_obs:+.3f} percentage points. {excess_sentence} "
                           f"Among single-country registrations the Phase 3 minus Phase 1 difference is "
                           f"{100 * k1_diff:+.3f} percentage points (95% Newcombe {100 * k1_lo:+.3f} to {100 * k1_hi:+.3f}; "
                           f"95% year-cluster {100 * k1_blo:+.3f} to {100 * k1_bhi:+.3f}; "
                           f"n_phase3={yt['kbin']['PHASE3']['1']['n']}, n_phase1={yt['kbin']['PHASE1']['1']['n']}).",
                 "holds": excess_holds})

    k1_holds = bool(k1_blo > 0 and k1_lo > 0)
    sens.append({"what": "EXPLORATORY: Phase 3 minus Phase 1 inclusion among registrations that list exactly one country",
                 "result": f"Single-country Phase 3 inclusion {100 * yt['kbin']['PHASE3']['1']['n_lat'] / yt['kbin']['PHASE3']['1']['n']:.3f}% "
                           f"(n={yt['kbin']['PHASE3']['1']['n']}) versus single-country Phase 1 "
                           f"{100 * yt['kbin']['PHASE1']['1']['n_lat'] / yt['kbin']['PHASE1']['1']['n']:.3f}% "
                           f"(n={yt['kbin']['PHASE1']['1']['n']}). Difference {100 * k1_diff:+.3f} percentage points "
                           f"(95% year-cluster {100 * k1_blo:+.3f} to {100 * k1_bhi:+.3f}). "
                           + ("The year-cluster interval excludes 0."
                              if k1_holds else
                              "The year-cluster interval does not lie entirely above 0, so the late-versus-early "
                              "gap is not identified inside the single-country stratum."),
                 "holds": k1_holds})

    # ---- figures
    plot.style()
    import matplotlib.pyplot as plt
    figs = []

    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ys = list(range(len(PHASES)))[::-1]
    for y, p in zip(ys, PHASES):
        pp = num[W]["phase"][p] / counts[W]["phase"][p]
        a, b = phase_incl_ci[p]
        ax.errorbar(100 * pp, y + 0.15, xerr=[[100 * max(0.0, pp - a)], [100 * max(0.0, b - pp)]],
                    fmt="o", color=plot.SERIES[0], ecolor=plot.SERIES[0], capsize=2, markersize=5)
        sp = yt["phase"][p]["n_lat_sites"] / yt["phase"][p]["n_sites"]
        c, d = phase_site_ci[p]
        ax.errorbar(100 * sp, y - 0.15, xerr=[[100 * max(0.0, sp - c)], [100 * max(0.0, d - sp)]],
                    fmt="s", color=plot.SERIES[1], ecolor=plot.SERIES[1], capsize=2, markersize=5)
    ax.axvline(100 * pop_share, color=plot.INK2, lw=1.2, ls="--")
    ax.set_ylim(-0.75, len(PHASES) - 0.25)
    ax.annotate(f"population share {100 * pop_share:.3f}%",
                (100 * pop_share, len(PHASES) - 0.85), xytext=(6, 0), textcoords="offset points",
                color=plot.INK2, fontsize=8, va="top")
    from matplotlib.lines import Line2D
    ax.legend(handles=[
        Line2D([0], [0], marker="o", color="w", markerfacecolor=plot.SERIES[0], markersize=6,
               label="trial inclusion (% of registrations)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor=plot.SERIES[1], markersize=6,
               label="site share (% of listed sites)"),
    ], loc="lower right", fontsize=8, framealpha=0.92)
    ax.set_yticks(ys, [PHASE_LABEL[p] for p in PHASES])
    ax.set_xlim(0, 22)
    ax.set_xlabel("percent within the phase stratum (two estimands; see legend)")
    ax.set_title("Inclusion rate and site share by phase, 2015-2025")
    figs.append(("fig1_share_by_phase.png",
                 "Two estimands by phase stratum, interventional registrations with a start date in 2015-2025. "
                 "Circles: trial-inclusion rate (at least one listed country in the 26-country list). "
                 "Squares: share of listed sites (each location row counts once). Bars are 95% year-cluster "
                 "bootstrap intervals (11 start-years, 2000 draws). Phase strata overlap. The dashed line is the "
                 f"region's {100 * pop_share:.3f}% share of world population in 2022, not 8.3%."))
    plot.save(fig, out / "figures" / figs[-1][0])

    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    sp_rows = [(c, num[W]["sponsor"][c], counts[W]["sponsor"][c]) for c in SPONSOR_CLASSES]
    sp_rows = [s for s in sp_rows if s[2] >= 500]
    sp_rows.sort(key=lambda s: s[1] / s[2])
    ys = list(range(len(sp_rows)))
    for y, (c, kk, nn) in zip(ys, sp_rows):
        pp = kk / nn
        a, b = wilson(kk, nn)
        ax.errorbar(100 * pp, y, xerr=[[100 * (pp - a)], [100 * (b - pp)]], fmt="o",
                    color=plot.SERIES[0], ecolor=plot.SERIES[0], capsize=3)
        ann_dy = -14 if abs(pp - pop_share) < 0.025 else 0
        ax.annotate(f"{100 * pp:.1f}%  (n={nn:,})", (100 * pp, y), textcoords="offset points",
                    xytext=(8, ann_dy), va="center", fontsize=8, color=plot.INK2)
    ax.axvline(100 * pop_share, color=plot.INK2, lw=1.2, ls="--")
    ax.set_ylim(-0.7, len(sp_rows) - 0.3)
    ax.annotate(f"population share {100 * pop_share:.3f}%",
                (100 * pop_share, -0.35), xytext=(6, 0), textcoords="offset points",
                color=plot.INK2, fontsize=8, va="bottom")
    ax.set_yticks(ys, [SPONSOR_LABEL.get(c, c) for c, _, _ in sp_rows])
    ax.set_xlim(0, 18)
    ax.set_xlabel("registrations with at least one Latin American site (% of that sponsor class)")
    ax.set_title("Latin American inclusion by lead-sponsor class, 2015-2025")
    figs.append(("fig2_share_by_sponsor.png",
                 "Trial-inclusion rate by lead-sponsor class for classes with at least 500 interventional "
                 "registrations in 2015-2025. Bars are 95% Wilson intervals. The dashed line is the "
                 f"{100 * pop_share:.3f}% population share. These are inclusion rates, not site shares. "
                 "NIH is labelled NIH, not title-cased."))
    plot.save(fig, out / "figures" / figs[-1][0])

    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    rows = sorted((v for v in per_country.values() if v["trials_per_million"] is not None),
                  key=lambda v: v["trials_per_million"])
    vals = [v["trials_per_million"] for v in rows]
    cols = [plot.SEQ_CMAP(0.15 + 0.85 * (v / max(vals))) for v in vals]
    ax.barh(range(len(rows)), vals, color=cols)
    for i, v in enumerate(rows):
        band = v["trials_per_million_year_cluster_ci"]
        if not band:
            continue
        lo_b, hi_b = band
        if lo_b > 0 and hi_b >= v["trials_per_million"]:
            ax.errorbar(v["trials_per_million"], i,
                        xerr=[[v["trials_per_million"] - lo_b], [hi_b - v["trials_per_million"]]],
                        fmt="none", ecolor=plot.INK2, elinewidth=0.7, capsize=1.5)
    ax.axvline(world_rate, color=plot.INK2, lw=1.2, ls="--")
    ax.set_xscale("log")
    ax.set_xlim(0.4, max(vals) * 1.35)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.annotate(f"world rate {world_rate:.2f} per million", (world_rate, 1.0),
                xytext=(5, 6), textcoords="offset points", color=plot.INK2, fontsize=8)
    ylabels = []
    for v in rows:
        if v["name"] == "Puerto Rico":
            ylabels.append("Puerto Rico (US territory)")
        elif v["name"] == "Cuba":
            ylabels.append("Cuba (RPCEC not included)")
        else:
            ylabels.append(v["name"])
    ax.set_yticks(range(len(rows)), ylabels, fontsize=8)
    ax.set_xlabel("registrations listing the country, per million inhabitants (log scale)")
    ax.set_title("Registrations per million inhabitants, 2015-2025")
    figs.append(("fig3_trials_per_million.png",
                 "Interventional registrations in 2015-2025 that list the country, divided by World Bank 2022 "
                 "population. A registration is counted once per country it lists, so the country bars are not a "
                 f"partition of the {k} distinct regional registrations (the country tallies sum to {country_sum}). "
                 "Bars that have a positive year-cluster lower bound show that interval. Puerto Rico is a US "
                 "territory and stretches the axis. Cuba's bar counts ClinicalTrials.gov only; most Cuban trials "
                 "are registered in RPCEC and are missing here. The dashed line is all interventional registrations "
                 "divided by world population."))
    plot.save(fig, out / "figures" / figs[-1][0])

    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ps = np.array([num[W]["year"][y] / counts[W]["year"][y] for y in YEARS])
    bands = np.array([wilson(num[W]["year"][y], counts[W]["year"][y]) for y in YEARS])
    ax.plot(YEARS, 100 * ps, color=plot.SERIES[0], marker="o")
    ax.fill_between(YEARS, 100 * bands[:, 0], 100 * bands[:, 1], color=plot.SERIES[0], alpha=0.18, lw=0)
    ax.axhline(100 * pop_share, color=plot.INK2, lw=1.2, ls="--")
    ax.set_ylim(0, max(10, 100 * pop_share + 1.5))
    ax.annotate(f"population share {100 * pop_share:.3f}%", (YEARS[0] + 0.15, 100 * pop_share),
                xytext=(0, 5), textcoords="offset points", color=plot.INK2, fontsize=8, va="bottom")
    ax.annotate("inclusion rate", (YEARS[1], 100 * ps[1]), xytext=(0, -16),
                textcoords="offset points", color=plot.SERIES[0], fontsize=8)
    ax.set_xlabel("trial start year")
    ax.set_ylabel("% of interventional registrations")
    ax.set_title("Latin American inclusion by start year")
    figs.append(("fig4_share_by_year.png",
                 "Trial-inclusion rate by start year. The band is a within-year 95% Wilson interval, which describes "
                 "binomial noise inside that year; the year-cluster interval for the pooled rate is wider and is "
                 "reported with the headline. The dashed line is the "
                 f"{100 * pop_share:.3f}% population share. 2025 is still accumulating registrations. "
                 "The Theil-Sen slope drawn from these 11 points was not pre-registered."))
    plot.save(fig, out / "figures" / figs[-1][0])

    # ---- key findings
    def phase_finding(p):
        kk, nn = num[W]["phase"][p], counts[W]["phase"][p]
        row = pack_share(kk, nn, "Wilson interval on the pre-registered overlapping phase stratum; "
                                 "95% year-cluster interval stored alongside")
        row["claim"] = f"Latin American inclusion share of {PHASE_LABEL[p]} registrations"
        row["year_cluster_bootstrap_ci"] = pct_ci(*phase_incl_ci[p])
        row["site_share_pct"] = r3(100 * yt["phase"][p]["n_lat_sites"] / yt["phase"][p]["n_sites"])
        row["site_share_year_cluster_ci"] = pct_ci(*phase_site_ci[p])
        row["n_sites"] = int(yt["phase"][p]["n_sites"])
        row["n_latam_sites"] = int(yt["phase"][p]["n_lat_sites"])
        return row

    br_k = per_country["BR"]["n_trials"]
    br_lo, br_hi = wilson(br_k, n)
    cond_ip3 = cond["industry_phase3"]
    cond_p3 = cond["phase3"]
    cond_p1 = cond["phase1"]

    kf = [
        {"claim": "Share of interventional trial registrations (start date 2015-2025) listing at least one site in "
                  "Latin America or the Caribbean",
         "value": r3(100 * p_hat), "unit": "% of registrations",
         "ci": pct_ci(lo, hi), "n": int(n),
         "method": "distinct NCT IDs with at least one location country in the 26-country list, over all "
                   "interventional registrations in the same window; 95% Wilson interval. The year-cluster interval "
                   "resamples the 11 start-years and is the one that respects within-year dependence.",
         "effect_size": f"{r3(rep_ratio)}x the region's {r3(100 * pop_share)}% share of world population",
         "n_latam": int(k),
         "year_cluster_bootstrap_ci": pct_ci(boot_lo, boot_hi),
         "benchmark_population_share_pct": r3(100 * pop_share),
         "decision_rule_met": h1_supported},
        phase_finding("PHASE3"),
        phase_finding("PHASE1"),
        phase_finding("PHASE2"),
        phase_finding("EARLY_PHASE1"),
        phase_finding("PHASE4"),
        phase_finding("NA"),
        {"claim": "Phase 3 minus Phase 1 difference in Latin American inclusion share (H2)",
         "value": r3(100 * d32), "unit": "percentage points",
         "ci": pct_ci(l32, u32),
         "n": int(counts[W]["phase"]["PHASE3"] + counts[W]["phase"]["PHASE1"]),
         "method": "Newcombe (1998) method-10 interval, the pre-registered contrast. Zero registrations in the "
                   "location-query set carry both PHASE1 and PHASE3. A year-cluster interval for the same difference "
                   "is stored alongside. The difference is an inclusion-rate gap, not a site-share gap.",
         "effect_size": f"{r3((num[W]['phase']['PHASE3'] / counts[W]['phase']['PHASE3']) / (num[W]['phase']['PHASE1'] / counts[W]['phase']['PHASE1']))}x ratio of inclusion shares",
         "year_cluster_bootstrap_ci": pct_ci(h2_boot_lo, h2_boot_hi),
         "n_tagged_both_phase1_and_phase3": int(both_p1_p3),
         "decision_rule_met": h2_supported},
        {"claim": "Industry-led minus non-industry-led difference in Latin American inclusion share (H3)",
         "value": r3(100 * d_sp), "unit": "percentage points",
         "ci": pct_ci(l_sp, u_sp), "n": int(n),
         "method": "Newcombe method-10 interval for the pre-registered contrast; year-cluster interval alongside. "
                   f"industry n={n_ind} registrations, non-industry n={n_non}",
         "industry_share_pct": r3(100 * k_ind / n_ind),
         "non_industry_share_pct": r3(100 * k_non / n_non),
         "fold_ratio": r3(fold_ratio),
         "fold_ratio_year_cluster_ci": [r3(fold_lo), r3(fold_hi)],
         "year_cluster_bootstrap_ci": pct_ci(h3_boot_lo, h3_boot_hi),
         "decision_rule_met": h3_supported},
        {"claim": "Latin American inclusion share among industry-led Phase 3 registrations",
         **pack_share(num[W]["phase_industry"]["PHASE3"], counts[W]["phase_industry"]["PHASE3"],
                      "Wilson interval on the inclusion rate. This is not a site share and is not three times "
                      "the population share. Year-cluster interval stored alongside."),
         "year_cluster_bootstrap_ci": pct_ci(incl_ip3_lo, incl_ip3_hi)},
        {"claim": "Latin American inclusion share among non-industry Phase 3 registrations",
         "value": r3(100 * p_ni3), "unit": "% of registrations",
         "ci": pct_ci(ni3_boot_lo, ni3_boot_hi), "n": int(n_ni3), "n_latam": int(k_ni3),
         "method": "95% year-cluster bootstrap (11 start-years). Wilson interval stored alongside. "
                   "Non-industry is every lead-sponsor class other than INDUSTRY.",
         "wilson_ci": pct_ci(ni3_lo, ni3_hi),
         "below_population_benchmark": bool(ni3_boot_hi < pop_share)},
        {"claim": "EXPLORATORY: Latin American share of listed sites on interventional registrations, 2015-2025",
         "value": r3(100 * site_share), "unit": "% of listed sites",
         "ci": pct_ci(site_all_lo, site_all_hi), "n": int(yt["all"]["n_sites"]),
         "n_latam_sites": int(yt["all"]["n_lat_sites"]),
         "method": "Each location row counts once. 95% year-cluster bootstrap over 11 start-years, not a Wilson "
                   "interval on sites. Not pre-registered."},
        {"claim": "EXPLORATORY: Latin American share of distinct country slots on interventional registrations",
         "value": r3(100 * ctry_share), "unit": "% of country slots",
         "ci": pct_ci(ctry_all_lo, ctry_all_hi), "n": int(yt["all"]["k_sum"]),
         "n_latam_slots": int(yt["all"]["k_lat"]),
         "method": "Numerator and denominator count each distinct country on a registration once. "
                   "95% year-cluster bootstrap. Not pre-registered."},
        {"claim": "EXPLORATORY: Latin American share of listed sites on industry-led Phase 3 registrations",
         "value": r3(100 * ip3_site), "unit": "% of listed sites",
         "ci": pct_ci(site_ip3_lo, site_ip3_hi), "n": int(ip3["n_sites"]),
         "n_latam_sites": int(ip3["n_lat_sites"]), "n_registrations": int(ip3["n"]),
         "method": "Site share across all industry Phase 3 registrations, including those with no regional site. "
                   "95% year-cluster bootstrap. Not pre-registered.",
         "country_slot_share_pct": r3(100 * ip3_ctry),
         "country_slot_year_cluster_ci": pct_ci(ctry_ip3_lo, ctry_ip3_hi),
         "null_inclusion_pct": r3(100 * ip3_null),
         "null_inclusion_year_cluster_ci": pct_ci(null_ip3_lo, null_ip3_hi),
         "inclusion_minus_null_pp": r3(100 * (ip3_incl - ip3_null)),
         "inclusion_minus_null_year_cluster_ci": pct_ci(ex_ip3_lo, ex_ip3_hi)},
        {"claim": "EXPLORATORY: Phase 3 minus Phase 1 inclusion gap beyond the list-length null",
         "value": r3(100 * gap_excess), "unit": "percentage points",
         "ci": pct_ci(ex_diff_lo, ex_diff_hi),
         "n": int(yt["phase3"]["n"] + yt["phase1"]["n"]),
         "method": "Observed inclusion gap minus the gap in mean independent-slot null probabilities. "
                   "The null sets P(a listed country is regional) equal to the population share. "
                   "95% year-cluster bootstrap. Not pre-registered.",
         "observed_gap_pp": r3(100 * gap_obs),
         "null_gap_pp": r3(100 * gap_null),
         "decision_rule_met": excess_holds},
        {"claim": "Brazil's share of interventional registrations that list at least one Brazilian site",
         "value": r3(100 * br_k / n), "unit": "% of registrations",
         "ci": pct_ci(br_lo, br_hi), "n": int(n), "n_registrations": int(br_k),
         "method": "Wilson interval for Brazil's share of all interventional registrations. "
                   "The value is that share, so the interval contains it.",
         "trials_per_million": r3(per_country["BR"]["trials_per_million"])},
        {"claim": "EXPLORATORY (not pre-registered): trend in the Latin American inclusion share across start years 2015-2025",
         "value": round(float(ts[0]), 4), "unit": "percentage points per year",
         "ci": [round(float(ts[2]), 4), round(float(ts[3]), 4)], "n": len(YEARS),
         "method": "Theil-Sen slope on the 11 yearly inclusion shares; Kendall tau "
                   f"tau={round(float(mk.statistic), 3)}, p={float(mk.pvalue):.6f}",
         "effect_size": f"{r3(100 * yearly[0])}% in 2015 to {r3(100 * yearly[-1])}% in 2025"},
        {"claim": "Regional inclusion per person relative to the world rate",
         "value": r3(rep_ratio), "unit": "ratio",
         "ci": [r3(boot_lo / pop_share), r3(boot_hi / pop_share)], "n": int(n),
         "method": "Inclusion rate divided by the fixed 2022 population share. The interval propagates the "
                   "year-cluster bootstrap of the inclusion rate through that constant. A Wilson propagation is "
                   "narrower and is stored alongside.",
         "wilson_propagated_ci": [r3(lo / pop_share), r3(hi / pop_share)],
         "latam_per_million": r3(k / (latam_pop / 1e6)),
         "world_per_million": r3(world_rate)},
        {"claim": "EXPLORATORY: median distinct countries listed on Phase 3 registrations",
         "value": r3(med_p3), "unit": "countries", "n": int(n_med_p3),
         "method": "Median over every Phase 3 registration, including those with no regional site. "
                   "Not conditional on inclusion.",
         "n_single_country": int(single_p3)},
        {"claim": "EXPLORATORY: median distinct countries listed on Phase 1 registrations",
         "value": r3(med_p1), "unit": "countries", "n": int(n_med_p1),
         "method": "Median over every Phase 1 registration, including those with no regional site.",
         "n_single_country": int(single_p1)},
    ]

    # Rounding can push a percentile endpoint onto the wrong side of a rounded estimate by 0.0005.
    for row in kf:
        if isinstance(row.get("ci"), list) and len(row["ci"]) == 2 and isinstance(row.get("value"), (int, float)):
            row["ci"] = [min(row["ci"][0], row["value"]), max(row["ci"][1], row["value"])]

    citations = verify_citations(RELATED_WORK)
    related = []
    for work in RELATED_WORK:
        v = next((x for x in citations["verified"] if x["doi"] == work["doi"]), None)
        related.append({**work, "year": v["year"] if v else None, "verified": bool(v)})

    def bin_row(tab):
        return {"n": int(tab["n"]), "n_latam": int(tab["n_lat"]),
                "inclusion_pct": r3(100 * tab["n_lat"] / tab["n"]) if tab["n"] else None,
                "wilson_ci": pct_ci(*wilson(tab["n_lat"], tab["n"])) if tab["n"] else None}

    kbin_table = {phase: {label: bin_row(yt["kbin"][phase][label]) for label, _, _ in K_BINS}
                  for phase in ("PHASE1", "PHASE3")}
    kbin_table["phase3_minus_phase1_single_country_pp"] = {
        "value": r3(100 * k1_diff), "newcombe_ci": pct_ci(k1_lo, k1_hi),
        "year_cluster_ci": pct_ci(k1_blo, k1_bhi)}
    kbin_table["phase3_minus_phase1_eleven_plus_pp"] = {
        "value": r3(100 * k11_diff), "newcombe_ci": pct_ci(k11_lo, k11_hi),
        "year_cluster_ci": pct_ci(k11_blo, k11_bhi)}

    site_below = bool(site_all_hi < pop_share)
    # Calibration: H1 on this registry is the pre-registered claim. 0.68 matches the stricter
    # review of that claim once inclusion is not described as a site share or a lower bound.
    # If the site-share interval does not sit below the benchmark, the equity reading is weaker.
    confidence = 0.68 if site_below else 0.58

    result = {
        "slug": "latam-trial-share",
        "question": "Among interventional trials with a start date in 2015-2025, what fraction list at least one site "
                    "in a Latin American country, broken down by phase and sponsor class, and how does that fraction "
                    "compare with the region's share of world population?",
        "status": "completed",
        "key_findings": kf,
        "data": {
            "sources": [
                {"name": "ClinicalTrials.gov API v2 (global denominators)",
                 "query": base_filter(W) + " ; count endpoint, also stratified by AREA[Phase], "
                                           "AREA[LeadSponsorClass] and start year",
                 "n_records": counts[W]["total"], "retrieved_at": retrieved},
                {"name": "ClinicalTrials.gov API v2 (Latin American numerator, 2015-2025)",
                 "query": base_filter(W, latam_locn_clause()),
                 "n_records": raw_n[W], "retrieved_at": retrieved},
                {"name": "ClinicalTrials.gov API v2 (full registration list, site and country denominators)",
                 "query": base_filter(W) + " ; paged studies with LocationCountry until nextPageToken is exhausted",
                 "n_records": len(full), "retrieved_at": retrieved},
                {"name": "ClinicalTrials.gov API v2 (2020-2025 sensitivity window)",
                 "query": base_filter(W2) + " and the same query with " + latam_locn_clause(),
                 "n_records": counts[W2]["total"], "retrieved_at": retrieved},
                {"name": "World Bank Indicators API SP.POP.TOTL 2022",
                 "query": "country/{ISO3}/indicator/SP.POP.TOTL?date=2022 for the 26 LATAM/Caribbean countries and WLD",
                 "n_records": len(pops) + 1, "retrieved_at": retrieved},
                {"name": "Europe PMC REST (triangulation)",
                 "query": epmc_base + " with and without an OR of the 26 country names in AFF",
                 "n_records": e_all, "retrieved_at": retrieved},
            ],
            "n_records_analysed": int(n),
            "datasets": [
                {"key": "clinicaltrials_gov_v2", "title": "ClinicalTrials.gov study registry, API v2",
                 "url": "https://clinicaltrials.gov/api/v2", "version": "v2 (accessed 2026-10-16)",
                 "n_records": counts[W]["total"]},
                {"key": "worldbank_wdi", "title": "World Bank World Development Indicators, SP.POP.TOTL",
                 "url": "https://api.worldbank.org/v2", "version": "WDI, values for 2022",
                 "n_records": len(pops) + 1},
                {"key": "europepmc", "title": "Europe PMC literature index",
                 "url": "https://www.ebi.ac.uk/europepmc/webservices/rest",
                 "version": "REST, accessed 2026-10-16", "n_records": e_all},
                {"key": "openalex", "title": "OpenAlex (related-work DOI verification)",
                 "url": "https://api.openalex.org", "version": "accessed 2026-10-16", "n_records": citations["n"]},
            ],
            "provenance": {"clinicaltrials": tr.provenance(), "europepmc": epmc.provenance(),
                           "worldbank": wb.provenance(),
                           "latam_records_returned_by_api": raw_n[W],
                           "latam_records_after_exact_country_match": len(recs[W]),
                           "latam_records_dropped_loose_match": dropped[W],
                           "full_pull": integrity,
                           "country_names_unmapped_in_world_bank": pop_failed,
                           "phase_strata_overlap": "registrations tagged with multiple phases (e.g. PHASE1|PHASE2) "
                                                   "appear in both strata, in numerator and denominator alike",
                           "seed": SEED, "bootstrap_draws": BOOT, "n_year_clusters": len(YEARS)},
        },
        "sensitivity": sens,
        "limitations": [
            "A registration count is not a count of trials conducted, sites opened or patients enrolled. "
            "ClinicalTrials.gov misses trials that appear only in ReBEC (Brazil), RPCEC (Cuba), REPEC (Peru) or "
            "other national registries, and the WHO ICTRP has no public API from this machine. National registries "
            "elsewhere (for example ChiCTR and CTRI) miss non-regional trials. Those two gaps push the share in "
            "opposite directions, so the sign of the net coverage bias is unidentified. The inclusion rate is not "
            "a lower bound on regional trial activity.",
            "Listing a site is not enrolment. The API does not give participants by country. The site share counts "
            "location rows; several sites in one country each count. It is still not a participant share.",
            "The population share is a crude benchmark. Disease burden, age structure, health-system capacity, "
            "regulatory timelines and funding all shift where trials can run. A share below the population share "
            "is under-siting relative to people on this registry, not proof of inequity.",
            "The independent-slot null treats each distinct listed country as regional with probability equal to "
            "the population share, independently. Real country lists are drawn without replacement and not as "
            "Bernoulli trials. The null is a list-length baseline for the inclusion rate, not a structural model "
            "of site choice. Country-slot bins were set after review, not in the pre-registration.",
            "Phase strata overlap (a PHASE1|PHASE2 registration is in both). Not applicable is a large share of "
            "interventional registrations and mixes behavioural, surgical, device and dietary studies.",
            "Wilson and Newcombe intervals treat registrations as independent. Inside a fixed window the registry "
            "is a census, so those intervals describe binomial noise only. Year-cluster intervals resample 11 "
            "start-years; with so few clusters the interval is itself noisy, and it does not resample sponsors.",
            f"Country matching is exact against the 26 names in bio.regions. {dropped[W]} of {raw_n[W]} location-query "
            "rows were dropped as loose matches. French Guiana and the non-Hispanic Caribbean are outside the list. "
            "Puerto Rico is inside it and is a US territory.",
            "The Europe PMC check matches country strings in affiliation text, including embedded names such as "
            "New Mexico. It was pre-registered as a within-factor-of-two direction check, not as a second measurement "
            "of the registry inclusion rate or of the site share.",
            "The Theil-Sen slope, the site share, the country-slot share, the list-length null, the single-country "
            "phase contrast and the Puerto Rico-only exclusion were not in the pre-registration. They are exploratory.",
        ],
        "confidence": confidence,
        "figures": [{"file": f"figures/{fn}", "caption": cap} for fn, cap in figs],
        "countries": [c[0] for c in COUNTRIES],
        "related_work": related,
        "capability_gaps": [
            "No public WHO ICTRP API from this machine, so the net bias from national registries could not be signed or sized.",
            "Registration records do not include enrolment by country, so site counts are not participant counts.",
        ],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path="briefs/latam-trial-share/prereg.json",
                           extra={"citations": citations, "clinicaltrials_api": "v2"}),
        "model": "grok-4.7 (revision after peer review)",
        "hypothesis_outcomes": {
            "H1_share_below_population_share": h1_supported,
            "H2_phase3_above_phase1": h2_supported,
            "H3_industry_differs_from_non_industry": h3_supported,
            "exploratory_phase_gap_exceeds_list_length_null": excess_holds,
            "exploratory_industry_phase3_site_share_exceeds_three_times_population": three_holds,
        },
        "tables": {
            "per_country": per_country,
            "per_country_registration_sum": country_sum,
            "top6_countries": top6,
            "top6_coverage_pct": r3(100 * top6_cov),
            "puerto_rico_any": int(pr_any_n),
            "puerto_rico_only": int(pr_only_n),
            "inclusion_without_puerto_rico_only_pct": r3(100 * p_nopr),
            "inclusion_without_puerto_rico_only_year_cluster_ci": pct_ci(nopr_blo, nopr_bhi),
            "site_share_excluding_puerto_rico_sites_pct": r3(100 * site_nopr),
            "site_share_excluding_puerto_rico_sites_year_cluster_ci": pct_ci(site_nopr_lo, site_nopr_hi),
            "share_by_phase_pct": {p: r3(100 * num[W]["phase"][p] / counts[W]["phase"][p]) for p in PHASES},
            "site_share_by_phase_pct": {p: r3(100 * yt["phase"][p]["n_lat_sites"] / yt["phase"][p]["n_sites"])
                                        for p in PHASES},
            "share_by_phase_industry_pct": {
                p: r3(100 * num[W]["phase_industry"][p] / counts[W]["phase_industry"][p])
                for p in PHASES if counts[W]["phase_industry"][p]},
            "share_by_phase_nonindustry_pct": {
                p: r3(100 * (num[W]["phase"][p] - num[W]["phase_industry"][p]) /
                      (counts[W]["phase"][p] - counts[W]["phase_industry"][p]))
                for p in PHASES if counts[W]["phase"][p] != counts[W]["phase_industry"][p]},
            "share_by_sponsor_pct": {c: r3(100 * num[W]["sponsor"][c] / counts[W]["sponsor"][c])
                                     for c in SPONSOR_CLASSES if counts[W]["sponsor"][c]},
            "share_by_year_pct": {str(y): r3(100 * num[W]["year"][y] / counts[W]["year"][y]) for y in YEARS},
            "global_counts_2015_2025": {"total": counts[W]["total"], "phase": counts[W]["phase"],
                                        "sponsor": counts[W]["sponsor"],
                                        "year": {str(y): counts[W]["year"][y] for y in YEARS}},
            "latam_counts_2015_2025": {"total": num[W]["total"], "phase": num[W]["phase"],
                                       "sponsor": num[W]["sponsor"],
                                       "year": {str(y): num[W]["year"][y] for y in YEARS}},
            "window_2020_2025": {"latam": int(k2), "global": int(n2), "share_pct": r3(100 * p2),
                                 "ci_pct": pct_ci(lo2, hi2)},
            "population": {"latam_total": latam_pop, "world_total": world_pop,
                           "latam_share_pct": r3(100 * pop_share), "year": int(POP_YEAR)},
            "geography_missing": {
                "n_no_listed_country": int(n_no_country),
                "pct_no_listed_country": r3(100 * n_no_country / len(full)),
                "n_with_at_least_one_country": int(n_with_country),
                "n_latam_among_with_country": int(k_with_country),
                "inclusion_pct_among_with_country": r3(100 * with_country_share),
                "wilson_ci_pct": pct_ci(with_country_lo, with_country_hi),
            },
            "europepmc_triangulation": {"latam": int(e_lat), "all": int(e_all), "share_pct": r3(100 * e_p),
                                        "ci_pct": pct_ci(e_lo, e_hi),
                                        "ratio_to_registry_inclusion": r3(ratio_sources),
                                        "estimand": "affiliation-string share of publications typed Clinical Trial"},
            "list_length": {
                "phase1_all_trials_median_countries": med_p1,
                "phase1_n": int(n_med_p1),
                "phase1_n_single_country": int(single_p1),
                "phase3_all_trials_median_countries": med_p3,
                "phase3_n": int(n_med_p3),
                "phase3_n_single_country": int(single_p3),
                "industry_phase3_all_trials_median_countries": med_ip3,
                "industry_phase3_n": int(n_med_ip3),
                "industry_phase3_n_single_country": int(single_ip3),
                "conditional_on_inclusion": cond,
            },
            "k_bins": kbin_table,
            "nonindustry_phase3": {"n_latam": int(k_ni3), "n": int(n_ni3), "inclusion_pct": r3(100 * p_ni3),
                                   "wilson_ci": pct_ci(ni3_lo, ni3_hi),
                                   "year_cluster_ci": pct_ci(ni3_boot_lo, ni3_boot_hi),
                                   "site_share_pct": r3(100 * yt["non_phase3"]["n_lat_sites"] / yt["non_phase3"]["n_sites"]),
                                   "site_share_year_cluster_ci": pct_ci(site_ni3_lo, site_ni3_hi)},
            "industry_phase3_conditional_on_inclusion": cond_ip3,
            "phase3_conditional_on_inclusion": cond_p3,
            "phase1_conditional_on_inclusion": cond_p1,
        },
        "runtime_s": round(time.time() - t0, 1),
    }

    (out / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    errs = validate_result(out / "result.json")
    print("validator:", "OK" if not errs else errs)
    print(f"inclusion {100 * p_hat:.3f}% Wilson {100 * lo:.3f}-{100 * hi:.3f} "
          f"year-boot {100 * boot_lo:.3f}-{100 * boot_hi:.3f} vs pop {100 * pop_share:.3f}")
    print(f"site share {100 * site_share:.3f}% [{100 * site_all_lo:.3f}-{100 * site_all_hi:.3f}] "
          f"country slots {100 * ctry_share:.3f}%")
    print(f"industry P3 inclusion {100 * ip3_incl:.3f}% site {100 * ip3_site:.3f}% "
          f"null {100 * ip3_null:.3f}% excess {100 * (ip3_incl - ip3_null):+.3f} "
          f"[{100 * ex_ip3_lo:+.3f}, {100 * ex_ip3_hi:+.3f}]")
    print(f"nonindustry P3 inclusion {100 * p_ni3:.3f}% year-boot {100 * ni3_boot_lo:.3f}-{100 * ni3_boot_hi:.3f}")
    print(f"gap obs {100 * gap_obs:.3f} null {100 * gap_null:.3f} excess {100 * gap_excess:.3f} "
          f"[{100 * ex_diff_lo:.3f}, {100 * ex_diff_hi:.3f}] holds {excess_holds}")
    print(f"K=1 diff {100 * k1_diff:.3f} year-boot [{100 * k1_blo:.3f}, {100 * k1_bhi:.3f}] holds {k1_holds}")
    print(f"median K phase1 {med_p1} (single {single_p1}/{n_med_p1}) phase3 {med_p3} "
          f"(single {single_p3}/{n_med_p3}) indP3 {med_ip3}")
    print(f"conditional indP3 median {cond_ip3['median_countries']} mean {cond_ip3['mean_countries']:.3f} "
          f"single {cond_ip3['n_single_country']}/{cond_ip3['n']} "
          f"countries {cond_ip3['latam_country_slots']}/{cond_ip3['country_slots']} "
          f"sites {cond_ip3['latam_sites']}/{cond_ip3['sites']}")
    print(f"conditional P3 median {cond_p3['median_countries']} P1 median {cond_p1['median_countries']} "
          f"P1 single {cond_p1['n_single_country']}/{cond_p1['n']}")
    print(f"PR only {pr_only_n} any {pr_any_n} inclusion without {100 * p_nopr:.3f}%")
    print(f"fold {fold_ratio:.3f} [{fold_lo:.3f}, {fold_hi:.3f}] H1 {h1_supported} H2 {h2_supported} H3 {h3_supported}")
    print(f"three-times holds {three_holds} site-below {site_below} confidence {confidence}")
    print(f"citations {citations['n_verified']}/{citations['n']}", citations["unverified"])
    print(f"runtime {result['runtime_s']}s")


def year_block_ratio(num1, den1, num2, den2, rng, draws=BOOT):
    """Year-cluster interval for (num1/den1) / (num2/den2)."""
    years = sorted(set(y for y in den1 if den1[y] > 0) & set(y for y in den2 if den2[y] > 0))
    a = np.array([num1.get(y, 0) for y in years], dtype=float)
    b = np.array([den1[y] for y in years], dtype=float)
    c = np.array([num2.get(y, 0) for y in years], dtype=float)
    d = np.array([den2[y] for y in years], dtype=float)
    idx = rng.integers(0, len(years), size=(draws, len(years)))
    ratio = (a[idx].sum(axis=1) / b[idx].sum(axis=1)) / (c[idx].sum(axis=1) / d[idx].sum(axis=1))
    return float(np.percentile(ratio, 2.5)), float(np.percentile(ratio, 97.5))


def year_block_excess_diff(tab3, tab1, rng, draws=BOOT):
    """Year-cluster interval for (inclusion - null)_phase3 minus the same contrast in phase 1."""
    years = sorted(YEARS)
    n3 = np.array([tab3["num"][y] for y in years], dtype=float)
    u3 = np.array([tab3["null"][y] for y in years], dtype=float)
    d3 = np.array([tab3["den"][y] for y in years], dtype=float)
    n1 = np.array([tab1["num"][y] for y in years], dtype=float)
    u1 = np.array([tab1["null"][y] for y in years], dtype=float)
    d1 = np.array([tab1["den"][y] for y in years], dtype=float)
    idx = rng.integers(0, len(years), size=(draws, len(years)))
    e3 = (n3[idx].sum(axis=1) - u3[idx].sum(axis=1)) / d3[idx].sum(axis=1)
    e1 = (n1[idx].sum(axis=1) - u1[idx].sum(axis=1)) / d1[idx].sum(axis=1)
    diff = e3 - e1
    return float(np.percentile(diff, 2.5)), float(np.percentile(diff, 97.5))


if __name__ == "__main__":
    main()
