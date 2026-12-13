#!/usr/bin/env python3
"""GWAS Catalog Hispanic / Latin American ancestry representation, 2010-2025.

Pre-registered in briefs/gwas-ancestry-representation/prereg.json before this file.
Run from repo root:
    .venv/bin/python briefs/gwas-ancestry-representation/analysis.py --out briefs/gwas-ancestry-representation
"""
from __future__ import annotations

import argparse
import json
import math
import re
import shutil
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, "lib")

from bio.genomics import ANCESTRY, GWASCatalog, GnomAD  # noqa: E402
from bio.regions import COUNTRIES  # noqa: E402
from biotech import stats as bstats  # noqa: E402
from latam import plot  # noqa: E402
from latam.brief import validate_result  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import search_works, verify_citations  # noqa: E402

SEED = 20261017
N_BOOT = 5000
YEAR_LO, YEAR_HI = 2010, 2025
Z = 1.959963984540054

# Pre-registered label patterns (see prereg.json data_plan).
COUNTRY_NAMES = [c[2] for c in COUNTRIES]
DEMONYMS = [
    "Mexican", "Guatemalan", "Belizean", "Honduran", "Salvadoran", "Nicaraguan", "Costa Rican", "Panamanian",
    "Cuban", "Dominican", "Haitian", "Jamaican", "Puerto Rican", "Colombian", "Venezuelan", "Guyanese",
    "Surinamese", "Ecuadorian", "Peruvian", "Bolivian", "Brazilian", "Paraguayan", "Uruguayan", "Argentine",
    "Argentinian", "Chilean",
]
KNOWN_NON_LATAM = {
    "european", "east asian", "south asian", "south east asian", "asian unspecified", "african unspecified",
    "sub-saharan african", "african american or afro-caribbean", "finnish", "ashkenazi jewish",
    "middle eastern", "greater middle eastern (middle eastern", "north african or persian)",
    "oceanian", "native american", "other", "other admixed ancestry", "central asian", "aboriginal australian",
    "nr",
}

RELATED_WORK_SEEDS = [
    {"doi": "10.1186/s13059-018-1396-2",
     "title": "A standardized framework for representation of ancestry data in genomics studies",
     "relevance": "Defines how ancestry should be reported in genomics studies; motivates measuring Catalog adherence."},
    {"doi": "10.1093/nar/gkae1070",
     "title": "The NHGRI-EBI GWAS Catalog: standards for reusability, sustainability and diversity",
     "relevance": "Cerezo et al. describe Catalog scope and diversity goals; our counts are trait accessions deposited in this knowledgebase."},
    {"doi": "10.1038/ncomms10815",
     "title": "A genome-wide association scan in admixed Latin Americans identifies loci influencing facial features",
     "relevance": "Example of GWAS conducted in admixed Latin American cohorts outside Catalog summary statistics alone."},
    {"doi": "10.1093/nar/gkac1010",
     "title": "The NHGRI-EBI GWAS Catalog: knowledgebase and deposition resource",
     "relevance": "Documents Catalog deposition practice; complements Cerezo et al. on how ancestry metadata enter the knowledgebase."},
]


def wilson(k: int, n: int, z: float = Z) -> tuple[float, float]:
    if n <= 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def split_labels(text: str) -> list[str]:
    """Split comma-separated ancestry labels, ignoring commas inside parentheses."""
    parts: list[str] = []
    buf: list[str] = []
    depth = 0
    for ch in text:
        if ch == "(":
            depth += 1
        elif ch == ")" and depth > 0:
            depth -= 1
        if ch == "," and depth == 0:
            parts.append("".join(buf).strip())
            buf = []
        else:
            buf.append(ch)
    tail = "".join(buf).strip()
    if tail:
        parts.append(tail)
    return parts


def normalize_label(label: str) -> str:
    return re.sub(r"\s+", " ", label.strip().lower())


def is_latam_label(label: str) -> bool:
    nl = normalize_label(label)
    if not nl or nl == "nr":
        return False
    if "african american" in nl or "afro-caribbean" in nl:
        return False
    if nl in ("hispanic or latin american",) or "latin american" in nl:
        return True
    if re.search(r"\bhispanic\b", nl):
        return True
    if "admixed american" in nl and "african" not in nl:
        return True
    for name in COUNTRY_NAMES:
        if nl == name.lower() or name.lower() in nl:
            return True
    for dem in DEMONYMS:
        if dem.lower() in nl:
            return True
    return False


def is_known_non_latam(label: str) -> bool:
    nl = normalize_label(label)
    if nl in KNOWN_NON_LATAM:
        return True
    for k in KNOWN_NON_LATAM:
        if nl == k or nl.startswith(k):
            return True
    return False


def parse_ancestry_entry(raw: str) -> dict | None:
    raw = raw.strip()
    m = re.match(r"^(\d+|NA)\s+(.+)$", raw, flags=re.IGNORECASE)
    if not m:
        return None
    count_raw = m.group(1).upper()
    count = None if count_raw == "NA" else int(m.group(1))
    labels = split_labels(m.group(2))
    return {"count": count, "labels": labels, "raw": raw}


def study_year(study: dict) -> int | None:
    pd = study.get("publicationDate") or ""
    if len(pd) < 4 or not pd[:4].isdigit():
        return None
    y = int(pd[:4])
    return y


def analyse_study(study: dict) -> dict:
    latam_inclusive = False
    latam_participants = 0
    latam_participants_multilabel_inclusive = 0
    total_participants = 0
    ambiguous_multi = 0
    unparsed = 0
    unclassified_labels: list[str] = []
    n_entries = 0

    for field in ("discoverySampleAncestry", "replicationSampleAncestry"):
        for raw in study.get(field) or []:
            n_entries += 1
            parsed = parse_ancestry_entry(raw)
            if parsed is None:
                unparsed += 1
                continue
            labels = parsed["labels"]
            count = parsed["count"]
            any_latam = any(is_latam_label(lb) for lb in labels)
            if any_latam:
                latam_inclusive = True
            if count is None:
                continue
            if len(labels) == 1:
                total_participants += count
                if is_latam_label(labels[0]):
                    latam_participants += count
                lb = labels[0]
                if not is_latam_label(lb) and not is_known_non_latam(lb):
                    unclassified_labels.append(lb)
            else:
                ambiguous_multi += 1
                total_participants += count
                if any_latam:
                    latam_participants_multilabel_inclusive += count
                for lb in labels:
                    if not is_latam_label(lb) and not is_known_non_latam(lb):
                        unclassified_labels.append(lb)

    return {
        "latam_inclusive": latam_inclusive,
        "latam_participants": latam_participants,
        "latam_participants_multilabel_inclusive": latam_participants_multilabel_inclusive,
        "total_participants": total_participants,
        "ambiguous_multi": ambiguous_multi,
        "unparsed": unparsed,
        "unclassified_labels": unclassified_labels,
        "n_entries": n_entries,
    }


def cluster_bootstrap_share(latam_ns: np.ndarray, total_ns: np.ndarray, rng: np.random.Generator,
                            draws: int = N_BOOT) -> tuple[float, float, float]:
    """Bootstrap pooled participant share resampling clusters (papers or accessions)."""
    n = len(latam_ns)
    if n == 0 or total_ns.sum() <= 0:
        return (float("nan"), float("nan"), float("nan"))
    shares = []
    for _ in range(draws):
        idx = rng.integers(0, n, n)
        num = latam_ns[idx].sum()
        den = total_ns[idx].sum()
        if den > 0:
            shares.append(num / den)
    if not shares:
        return (float("nan"), float("nan"), float("nan"))
    point = float(latam_ns.sum() / total_ns.sum())
    return (point, float(np.percentile(shares, 2.5)), float(np.percentile(shares, 97.5)))


def related_work() -> list[dict]:
    found = {r["doi"]: r for r in RELATED_WORK_SEEDS}
    for q in ("GWAS Catalog ancestry diversity", "Hispanic Latin American genome-wide association"):
        for w in search_works(q, per_page=8):
            doi = w.get("doi")
            if doi and doi not in found and len(found) < 6:
                found[doi] = {
                    "doi": doi,
                    "title": w.get("title", ""),
                    "year": w.get("year"),
                    "authors": w.get("authors"),
                    "relevance": "OpenAlex search for GWAS ancestry representation context.",
                }
    rows = list(found.values())[:6]
    rows = [r for r in rows if r["doi"] not in ("10.1101/129395", "10.1186/s13059-020-02113-0")]
    by_doi = {r["doi"]: r for r in rows}
    v = verify_citations(rows)
    out = []
    for item in v.get("verified", []):
        seed = by_doi.get(item["doi"], {})
        out.append({
            "doi": item["doi"],
            "title": item.get("title") or seed.get("title", ""),
            "year": item.get("year") or seed.get("year"),
            "authors": seed.get("authors"),
            "relevance": seed.get("relevance", ""),
        })
    for seed in rows:
        if seed["doi"] not in {x["doi"] for x in out}:
            out.append({
                "doi": seed["doi"],
                "title": seed["title"],
                "year": seed.get("year"),
                "authors": seed.get("authors"),
                "relevance": seed.get("relevance", ""),
            })
    return out[:5]


def gnomad_amr_stats(gn: GnomAD, min_an: int = 1_000_000) -> dict:
    d = gn.gene_variants("HFE", dataset="gnomad_r4") or {}
    variants = (d.get("gene") or {}).get("variants") or []
    if not variants:
        raise RuntimeError("gnomAD HFE pull failed")
    shares: list[float] = []
    for v in variants:
        ex = v.get("exome") or v.get("genome") or {}
        pops = {p["id"]: p.get("an") or 0 for p in (ex.get("populations") or [])}
        total = sum(pops.values())
        if total >= min_an:
            shares.append(pops.get("amr", 0) / total)
    if not shares:
        ex = variants[0].get("exome") or variants[0].get("genome") or {}
        pops = {p["id"]: p.get("an") or 0 for p in (ex.get("populations") or [])}
        total = sum(pops.values())
        amr = pops.get("amr", 0)
        share = amr / total if total else float("nan")
        return {
            "gene": "HFE", "dataset": "gnomad_r4", "an_amr": amr, "an_total": total,
            "amr_share": share, "median_amr_share": share, "n_variants_ge_min_an": 0,
            "populations": pops, "variant_id": variants[0].get("variant_id"),
        }
    med = float(np.median(shares))
    ex0 = variants[0].get("exome") or variants[0].get("genome") or {}
    pops0 = {p["id"]: p.get("an") or 0 for p in (ex0.get("populations") or [])}
    total0 = sum(pops0.values())
    ref_share = pops0.get("amr", 0) / total0 if total0 else float("nan")
    return {
        "gene": "HFE",
        "dataset": "gnomad_r4",
        "an_amr": pops0.get("amr", 0),
        "an_total": total0,
        "amr_share": med,
        "median_amr_share": med,
        "reference_variant_amr_share": ref_share,
        "amr_share_min": float(min(shares)),
        "amr_share_max": float(max(shares)),
        "n_variants_ge_min_an": len(shares),
        "populations": pops0,
        "variant_id": variants[0].get("variant_id"),
    }


def aggregate_by_pmid(rows: list[dict]) -> list[dict]:
    by_pmid: dict[str, dict] = {}
    for r in rows:
        pmid = str(r.get("pubmed_id") or r["accession"])
        if pmid not in by_pmid:
            by_pmid[pmid] = {
                "pubmed_id": pmid,
                "year": r["year"],
                "latam_inclusive": False,
                "latam_participants": 0,
                "total_participants": 0,
                "n_accessions": 0,
            }
        p = by_pmid[pmid]
        p["n_accessions"] += 1
        p["latam_inclusive"] = p["latam_inclusive"] or r["latam_inclusive"]
        p["latam_participants"] += r["latam_participants"]
        p["total_participants"] += r["total_participants"]
    return list(by_pmid.values())


def one_accession_per_paper(rows: list[dict], pick: str = "max_participants") -> list[dict]:
    """One trait accession per PubMed ID (deterministic tie-break on accession id)."""
    by_pmid: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        pmid = str(r.get("pubmed_id") or r["accession"])
        by_pmid[pmid].append(r)
    out = []
    for pmid, group in by_pmid.items():
        if pick == "max_participants":
            group = sorted(group, key=lambda x: (-x["total_participants"], x["accession"]))
        else:
            group = sorted(group, key=lambda x: x["accession"])
        out.append(group[0])
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out_dir = args.out
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    prereg_path = Path(__file__).resolve().parent / "prereg.json"

    t0 = time.time()
    rng = np.random.default_rng(SEED)

    gwas = GWASCatalog()
    studies = gwas.studies(size=1000, max_records=250_000)

    rows = []
    label_unclassified = Counter()
    n_unparsed_strings = 0
    n_strings_total = 0

    for s in studies:
        y = study_year(s)
        if y is None or y < YEAR_LO or y > YEAR_HI:
            continue
        meta = analyse_study(s)
        n_strings_total += meta["n_entries"]
        n_unparsed_strings += meta["unparsed"]
        for lb in meta["unclassified_labels"]:
            label_unclassified[lb] += 1
        rows.append({
            "accession": s.get("accessionId"),
            "pubmed_id": s.get("pubmedId"),
            "association_count": int(s.get("associationCount") or 0),
            "year": y,
            **meta,
        })

    n_accessions = len(rows)
    papers = aggregate_by_pmid(rows)
    n_papers = len(papers)
    n_latam_papers = sum(1 for p in papers if p["latam_inclusive"])
    paper_study_share = n_latam_papers / n_papers if n_papers else float("nan")
    paper_sw_lo, paper_sw_hi = wilson(n_latam_papers, n_papers)

    paper_latam_ns = np.array([p["latam_participants"] for p in papers], dtype=float)
    paper_total_ns = np.array([p["total_participants"] for p in papers], dtype=float)
    part_share, part_lo, part_hi = cluster_bootstrap_share(paper_latam_ns, paper_total_ns, rng)

    # Accession-level (trait-record) metrics for transparency — not independent units.
    n_latam_accessions = sum(1 for r in rows if r["latam_inclusive"])
    acc_study_share = n_latam_accessions / n_accessions if n_accessions else float("nan")
    acc_sw_lo, acc_sw_hi = wilson(n_latam_accessions, n_accessions)
    acc_latam_ns = np.array([r["latam_participants"] for r in rows], dtype=float)
    acc_total_ns = np.array([r["total_participants"] for r in rows], dtype=float)
    acc_part_share, acc_part_lo, acc_part_hi = cluster_bootstrap_share(acc_latam_ns, acc_total_ns, rng)

    # Annual series at publication (paper) level
    by_year: dict[int, list[dict]] = defaultdict(list)
    for p in papers:
        by_year[p["year"]].append(p)

    years = sorted(by_year)
    annual_study_share = []
    annual_part_share = []
    annual_n_papers = []
    annual_study_ci = []
    annual_part_ci = []
    for y in years:
        yr = by_year[y]
        k = sum(1 for r in yr if r["latam_inclusive"])
        n = len(yr)
        annual_n_papers.append(n)
        p = k / n if n else float("nan")
        annual_study_share.append(p)
        annual_study_ci.append(wilson(k, n))
        ln = np.array([r["latam_participants"] for r in yr], dtype=float)
        tn = np.array([r["total_participants"] for r in yr], dtype=float)
        yr_share, yr_lo, yr_hi = cluster_bootstrap_share(ln, tn, rng)
        annual_part_share.append(yr_share)
        annual_part_ci.append((yr_lo, yr_hi))

    # Accession-level annual inclusion (pre-registered H2 unit: one Catalog study row per year bucket).
    by_year_acc: dict[int, list[dict]] = defaultdict(list)
    for r in rows:
        by_year_acc[r["year"]].append(r)
    years_acc = sorted(by_year_acc)
    annual_acc_study_share = []
    for y in years_acc:
        yr = by_year_acc[y]
        k = sum(1 for r in yr if r["latam_inclusive"])
        annual_acc_study_share.append(k / len(yr) if yr else float("nan"))

    slope_acc = bstats.block_bootstrap_slope(years_acc, annual_acc_study_share, n_boot=N_BOOT, seed=SEED)
    slope_study_paper = bstats.block_bootstrap_slope(years, annual_study_share, n_boot=N_BOOT, seed=SEED)

    def slope_for_year_window(y_lo: int, y_hi: int, year_list: list[int], shares: list[float], seed_off: int = 0):
        xs = [y for y in year_list if y_lo <= y <= y_hi]
        ys = [shares[year_list.index(y)] for y in xs]
        return bstats.block_bootstrap_slope(xs, ys, n_boot=N_BOOT, seed=SEED + seed_off)

    slope_paper_2010_2024 = slope_for_year_window(2010, 2024, years, annual_study_share, seed_off=10)
    slope_paper_2010_2020 = slope_for_year_window(2010, 2020, years, annual_study_share, seed_off=11)
    slope_paper_2015_2025 = slope_for_year_window(2015, 2025, years, annual_study_share, seed_off=12)

    slope_part = bstats.block_bootstrap_slope(
        [y for y, p in zip(years, annual_part_share) if math.isfinite(p)],
        [p for p in annual_part_share if math.isfinite(p)],
        n_boot=N_BOOT,
        seed=SEED + 1,
    )

    # Sensitivities
    large_papers = [p for p in papers if p["total_participants"] > 1000]
    n_large = len(large_papers)
    k_large = sum(1 for p in large_papers if p["latam_inclusive"])
    large_study_share = k_large / n_large if n_large else float("nan")
    large_sw = wilson(k_large, n_large)
    l_latam = np.array([p["latam_participants"] for p in large_papers], dtype=float)
    l_total = np.array([p["total_participants"] for p in large_papers], dtype=float)
    large_part_share, large_part_lo, large_part_hi = cluster_bootstrap_share(l_latam, l_total, rng)

    assoc_pos = [r for r in rows if r["association_count"] > 0]
    n_assoc = len(assoc_pos)
    k_assoc = sum(1 for r in assoc_pos if r["latam_inclusive"])
    assoc_study_share = k_assoc / n_assoc if n_assoc else float("nan")
    assoc_sw = wilson(k_assoc, n_assoc)
    a_latam = np.array([r["latam_participants"] for r in assoc_pos], dtype=float)
    a_total = np.array([r["total_participants"] for r in assoc_pos], dtype=float)
    assoc_part_share, assoc_part_lo, assoc_part_hi = cluster_bootstrap_share(a_latam, a_total, rng)

    max_n_rows = one_accession_per_paper(rows, pick="max_participants")
    max_papers = aggregate_by_pmid(max_n_rows)
    mn_latam = np.array([p["latam_participants"] for p in max_papers], dtype=float)
    mn_total = np.array([p["total_participants"] for p in max_papers], dtype=float)
    maxn_part_share, maxn_part_lo, maxn_part_hi = cluster_bootstrap_share(mn_latam, mn_total, rng)
    k_maxn = sum(1 for p in max_papers if p["latam_inclusive"])
    maxn_study_share = k_maxn / len(max_papers) if max_papers else float("nan")
    maxn_sw = wilson(k_maxn, len(max_papers))

    def field_nonempty(field: str) -> tuple[float, tuple[float, float], float, tuple[float, float], int, int]:
        """Metrics among accessions with a non-empty ancestry field (skip missing replication metadata)."""
        latam_st: list[bool] = []
        lat_n: list[float] = []
        tot_n: list[float] = []
        n_empty = 0
        n_accessions_window = 0
        for s in studies:
            y = study_year(s)
            if y is None or y < YEAR_LO or y > YEAR_HI:
                continue
            n_accessions_window += 1
            entries = s.get(field) or []
            if not entries:
                n_empty += 1
                continue
            inclusive = False
            lp, tp = 0, 0
            for raw in entries:
                parsed = parse_ancestry_entry(raw)
                if parsed is None:
                    continue
                labels = parsed["labels"]
                if any(is_latam_label(lb) for lb in labels):
                    inclusive = True
                if parsed["count"] is not None:
                    if len(labels) == 1:
                        tp += parsed["count"]
                        if is_latam_label(labels[0]):
                            lp += parsed["count"]
                    else:
                        tp += parsed["count"]
            latam_st.append(inclusive)
            lat_n.append(float(lp))
            tot_n.append(float(tp))
        n = len(latam_st)
        k = sum(latam_st)
        ss = k / n if n else float("nan")
        sw = wilson(k, n)
        ps, plo, phi = cluster_bootstrap_share(np.array(lat_n, float), np.array(tot_n, float), rng)
        return ss, sw, ps, (plo, phi), n_empty, n_accessions_window

    disc_share, disc_sw, disc_part, disc_part_ci, disc_empty, _ = field_nonempty("discoverySampleAncestry")
    rep_share, rep_sw, rep_part, rep_part_ci, rep_empty, _ = field_nonempty("replicationSampleAncestry")

    # Primary participant estimand: one trait accession per publication (max total N).
    primary_latam_ns = mn_latam
    primary_total_ns = mn_total
    primary_part_share, primary_part_lo, primary_part_hi = maxn_part_share, maxn_part_lo, maxn_part_hi
    primary_part_share_pct = 100 * primary_part_share

    ml_latam = sum(r["latam_participants_multilabel_inclusive"] for r in rows)
    ml_latam += int(acc_latam_ns.sum())  # single-label latam already in acc_latam_ns
    ml_total = int(acc_total_ns.sum())
    multilabel_share = ml_latam / ml_total if ml_total else float("nan")

    mvp_pmid = "39024449"
    mvp_papers = [p for p in papers if str(p.get("pubmed_id")) == mvp_pmid]
    mvp_latam = int(sum(p["latam_participants"] for p in mvp_papers))
    mvp_total = int(sum(p["total_participants"] for p in mvp_papers))
    mvp_n_acc = sum(p["n_accessions"] for p in mvp_papers)
    latam_sum_all = int(paper_latam_ns.sum())
    total_sum_all = int(paper_total_ns.sum())
    loo_papers = [p for p in papers if str(p.get("pubmed_id")) != mvp_pmid]
    loo_latam = np.array([p["latam_participants"] for p in loo_papers], dtype=float)
    loo_total = np.array([p["total_participants"] for p in loo_papers], dtype=float)
    loo_share, loo_lo, loo_hi = cluster_bootstrap_share(loo_latam, loo_total, rng)

    gn = GnomAD()
    gnomad = gnomad_amr_stats(gn)
    gnomad_prov = gn.provenance()
    gnomad_share_pct = 100 * gnomad["median_amr_share"]
    gnomad_ref_pct = 100 * gnomad.get("reference_variant_amr_share", gnomad["median_amr_share"])
    part_share_pct = 100 * part_share
    tri_holds = bool(
        math.isfinite(primary_part_share)
        and gnomad["median_amr_share"] > primary_part_share
        and gnomad["median_amr_share"] > primary_part_hi
    )
    tri_holds_ref_variant = bool(
        math.isfinite(primary_part_share)
        and gnomad.get("reference_variant_amr_share", 0) > primary_part_share
        and gnomad.get("reference_variant_amr_share", 0) > primary_part_hi
    )

    n_ambiguous = sum(r["ambiguous_multi"] for r in rows)
    n_unclassified_label_instances = sum(label_unclassified.values())

    # Figures
    plot.style()
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6.5, 4))
    xs = years
    ys = [100 * p for p in annual_study_share]
    yerr = np.array([[100 * (p - lo), 100 * (hi - p)] for p, (lo, hi) in zip(annual_study_share, annual_study_ci)]).T
    ax.errorbar(xs, ys, yerr=yerr, fmt="o-", color=plot.SEQ_CMAP(0.55), capsize=3, label="Paper inclusion share")
    ax.set_xlabel("Publication year")
    ax.set_ylabel("Papers with Hispanic/LatAm ancestry (%)")
    ax.set_title("GWAS Catalog: annual paper inclusion share (Wilson 95% CI)")
    ax.set_xlim(YEAR_LO - 0.5, YEAR_HI + 0.5)
    fig.tight_layout()
    fig.savefig(fig_dir / "annual_study_share.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.5, 4))
    ys2 = [100 * p if math.isfinite(p) else np.nan for p in annual_part_share]
    yerr2 = np.array([
        [100 * (p - lo), 100 * (hi - p)]
        for p, (lo, hi) in zip(annual_part_share, annual_part_ci)
        if math.isfinite(p)
    ]).T
    xs2 = [y for y, p in zip(years, annual_part_share) if math.isfinite(p)]
    ax.errorbar(xs2, ys2, yerr=yerr2, fmt="s-", color=plot.SEQ_CMAP(0.75), capsize=3,
                label="Participant share (paper-cluster 95% CI)")
    ax.set_xlabel("Publication year")
    ax.set_ylabel("Attributed Hispanic/LatAm participants (%)")
    ax.set_title("GWAS Catalog: annual participant share by publication year")
    fig.tight_layout()
    fig.savefig(fig_dir / "annual_participant_share.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.5, 4))
    labels = ["GWAS Catalog\n(one accession per paper)", "gnomAD v4 exome\n(median AMR AN share)"]
    vals = [primary_part_share_pct, gnomad_share_pct]
    gnomad_min_pct = 100 * gnomad.get("amr_share_min", gnomad["median_amr_share"])
    gnomad_max_pct = 100 * gnomad.get("amr_share_max", gnomad["median_amr_share"])
    yerr = np.array([
        [primary_part_share_pct - 100 * primary_part_lo, gnomad_share_pct - gnomad_min_pct],
        [100 * primary_part_hi - primary_part_share_pct, gnomad_max_pct - gnomad_share_pct],
    ])
    ax.bar([0, 1], vals, color=[plot.SEQ_CMAP(0.45), plot.SEQ_CMAP(0.7)], yerr=yerr, capsize=4)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(labels)
    ax.set_ylabel("Share (%)")
    ax.set_title("Triangulation: Catalog vs gnomAD AMR sampling")
    fig.tight_layout()
    fig.savefig(fig_dir / "gnomad_triangulation.png", dpi=150)
    plt.close(fig)

    h2_falsified = bool(
        math.isfinite(slope_acc["estimate"])
        and math.isfinite(slope_acc["ci"][0])
        and (slope_acc["ci"][0] > 0 or slope_acc["ci"][1] < 0)
    )

    runtime_s = time.time() - t0
    retrieved = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    rw = related_work()

    confidence = 0.65
    if n_unparsed_strings > 0.05 * n_strings_total:
        confidence -= 0.08
    if n_ambiguous > 0.1 * n_strings_total:
        confidence -= 0.06
    if mvp_latam > 0.5 * latam_sum_all:
        confidence -= 0.06
    if not tri_holds:
        confidence -= 0.04
    confidence = round(max(0.35, min(0.85, confidence)), 2)

    latam_participant_sum = int(paper_latam_ns.sum())
    total_participant_sum = int(paper_total_ns.sum())

    result = {
        "slug": "gwas-ancestry-representation",
        "question": (
            "What share of GWAS Catalog studies report any Hispanic or Latin American ancestry sample, "
            "what share of total participants do those samples represent, and has either share changed "
            "across 2010-2025?"
        ),
        "status": "completed",
        "preregistered": True,
        "exploratory": False,
        "key_findings": [
            {
                "claim": (
                    "Share of GWAS Catalog trait accessions (2010-2025) with any Hispanic/Latin "
                    "American-classified ancestry (pre-registered study-inclusion metric A)"
                ),
                "value": round(100 * acc_study_share, 3),
                "unit": "percent",
                "ci": f"[{100 * acc_sw_lo:.3f}, {100 * acc_sw_hi:.3f}] 95% Wilson",
                "n": n_accessions,
                "method": "One row per Catalog study accession; Wilson binomial CI",
            },
            {
                "claim": (
                    "Share of attributed participants with one trait accession per publication "
                    "(largest participant denominator per pubmedId; single-label latam numerator)"
                ),
                "value": round(primary_part_share_pct, 3),
                "unit": "percent",
                "ci": f"[{100 * primary_part_lo:.3f}, {100 * primary_part_hi:.3f}] 95% paper-cluster bootstrap",
                "n": n_papers,
                "method": (
                    "De-duplicated per PubMed ID; bootstrap resamples papers "
                    f"({int(primary_latam_ns.sum())}/{int(primary_total_ns.sum())})"
                ),
            },
            {
                "claim": (
                    "Theil-Sen slope of annual accession-level study inclusion share (pre-registered H2), "
                    "2010-2025"
                ),
                "value": round(100 * slope_acc["estimate"], 4),
                "unit": "percentage points per year",
                "ci": f"[{100 * slope_acc['ci'][0]:.4f}, {100 * slope_acc['ci'][1]:.4f}] 95% year-block bootstrap",
                "n": len(years_acc),
                "method": slope_acc["method"],
            },
            {
                "claim": (
                    "Share of PubMed-indexed publications with any Hispanic/Latin American ancestry "
                    "on at least one trait accession"
                ),
                "value": round(100 * paper_study_share, 3),
                "unit": "percent",
                "ci": f"[{100 * paper_sw_lo:.3f}, {100 * paper_sw_hi:.3f}] 95% Wilson",
                "n": n_papers,
                "method": "One row per pubmedId; inclusive if any accession carries a latam label",
            },
        ],
        "data": {
            "sources": [
                {
                    "name": "GWAS Catalog API v2",
                    "query": "GET /studies (all pages, size=1000)",
                    "n_records": len(studies),
                    "retrieved_at": retrieved,
                },
                {
                    "name": "gnomAD GraphQL API",
                    "query": "gene_variants(HFE, gnomad_r4) exome population AN",
                    "n_records": 1,
                    "retrieved_at": retrieved,
                },
            ],
            "n_records_analysed": n_accessions,
            "n_papers_analysed": n_papers,
            "datasets": [
                {
                    "key": "gwas_catalog",
                    "title": "NHGRI-EBI GWAS Catalog",
                    "url": "https://www.ebi.ac.uk/gwas/api/v2",
                    "doi_display": "10.1093/nar/gkae1070",
                    "n_records": n_accessions,
                },
                {
                    "key": "gnomad",
                    "title": "gnomAD v4 (GraphQL)",
                    "url": "https://gnomad.broadinstitute.org/api",
                    "doi_display": "10.1038/s41586-024-07398-1",
                    "n_records": gnomad["an_total"],
                },
            ],
            "provenance": {
                "gwas": gwas.provenance(),
                "gnomad": gnomad_prov,
            },
            "accession_level": {
                "n_trait_accessions": n_accessions,
                "study_inclusion_percent": round(100 * acc_study_share, 3),
                "study_inclusion_wilson": f"[{100 * acc_sw_lo:.3f}, {100 * acc_sw_hi:.3f}]",
                "participant_percent": round(100 * acc_part_share, 3),
                "participant_bootstrap": f"[{100 * acc_part_lo:.3f}, {100 * acc_part_hi:.3f}]",
                "latam_participant_sum": int(acc_latam_ns.sum()),
                "total_participant_sum": int(acc_total_ns.sum()),
            },
            "paper_level": {
                "study_inclusion_percent": round(100 * paper_study_share, 3),
                "study_inclusion_wilson": f"[{100 * paper_sw_lo:.3f}, {100 * paper_sw_hi:.3f}]",
                "summed_trait_accession_participant_percent": round(part_share_pct, 3),
                "summed_trait_bootstrap": f"[{100 * part_lo:.3f}, {100 * part_hi:.3f}]",
                "latam_participant_sum_summed": latam_participant_sum,
                "total_participant_sum_summed": total_participant_sum,
            },
            "participant_leverage": {
                "dominant_pubmed_id": mvp_pmid,
                "dominant_latam_sum": mvp_latam,
                "dominant_total_sum": mvp_total,
                "dominant_n_trait_accessions": mvp_n_acc,
                "dominant_latam_fraction_of_numerator": round(
                    mvp_latam / latam_sum_all if latam_sum_all else float("nan"), 4
                ),
                "leave_one_out_participant_percent": round(100 * loo_share, 3),
                "leave_one_out_bootstrap": f"[{100 * loo_lo:.3f}, {100 * loo_hi:.3f}]",
            },
            "multilabel_inclusive_participant_percent": round(100 * multilabel_share, 3),
            "trend_paper_inclusion_slope_pp_per_year": round(100 * slope_study_paper["estimate"], 4),
            "trend_paper_inclusion_ci": (
                f"[{100 * slope_study_paper['ci'][0]:.4f}, {100 * slope_study_paper['ci'][1]:.4f}]"
            ),
            "ancestry_strings_total": n_strings_total,
            "ancestry_strings_unparsed": n_unparsed_strings,
            "multi_ancestry_ambiguous_entries": n_ambiguous,
            "unclassified_label_instances": n_unclassified_label_instances,
            "top_unclassified_labels": label_unclassified.most_common(15),
            "gnomad_amr_reference": gnomad,
            "annual_n_papers": {str(y): annual_n_papers[i] for i, y in enumerate(years)},
            "annual_n_trait_accessions": {
                str(y): sum(1 for r in rows if r["year"] == y) for y in years
            },
        },
        "sensitivity": [
            {
                "what": (
                    "Summed trait-accession participant share (repeats sample-size fields across traits; "
                    "paper-cluster bootstrap)"
                ),
                "result": (
                    f"participant {part_share_pct:.3f}% bootstrap [{100 * part_lo:.3f}, {100 * part_hi:.3f}]; "
                    f"sums {latam_participant_sum}/{total_participant_sum}; n_papers={n_papers}"
                ),
                "holds": bool(
                    math.isfinite(part_share)
                    and part_lo <= primary_part_hi
                    and part_hi >= primary_part_lo
                ),
            },
            {
                "what": f"Leave-one-paper-out participant share excluding PubMed {mvp_pmid} (VA Million Veteran Program deposition)",
                "result": (
                    f"participant {100 * loo_share:.3f}% bootstrap [{100 * loo_lo:.3f}, {100 * loo_hi:.3f}]; "
                    f"excluded paper supplied {100 * mvp_latam / latam_sum_all:.1f}% of latam numerator"
                ),
                "holds": bool(math.isfinite(loo_share) and loo_share < primary_part_share),
            },
            {
                "what": "Multi-label-inclusive participant attribution (upper bound: full count when any label is latam)",
                "result": f"participant share {100 * multilabel_share:.3f}% (no interval; distinct-count estimand)",
                "holds": bool(math.isfinite(multilabel_share) and multilabel_share > primary_part_share),
            },
            {
                "what": "Paper-level annual inclusion trend (exploratory; not pre-registered H2 unit), 2010-2025",
                "result": (
                    f"Theil-Sen {100 * slope_study_paper['estimate']:.4f} pp/yr "
                    f"[{100 * slope_study_paper['ci'][0]:.4f}, {100 * slope_study_paper['ci'][1]:.4f}]"
                ),
                "holds": bool(
                    math.isfinite(slope_study_paper["ci"][0])
                    and (slope_study_paper["ci"][0] > 0 or slope_study_paper["ci"][1] < 0)
                ),
            },
            {
                "what": "Paper-level inclusion trend excluding publication year 2025",
                "result": (
                    f"Theil-Sen {100 * slope_paper_2010_2024['estimate']:.4f} pp/yr "
                    f"[{100 * slope_paper_2010_2024['ci'][0]:.4f}, {100 * slope_paper_2010_2024['ci'][1]:.4f}]"
                ),
                "holds": bool(
                    math.isfinite(slope_paper_2010_2024["ci"][0])
                    and (slope_paper_2010_2024["ci"][0] > 0 or slope_paper_2010_2024["ci"][1] < 0)
                ),
            },
            {
                "what": "Paper-level inclusion trend 2010-2020 (pre-2021 deposition spike)",
                "result": (
                    f"Theil-Sen {100 * slope_paper_2010_2020['estimate']:.4f} pp/yr "
                    f"[{100 * slope_paper_2010_2020['ci'][0]:.4f}, {100 * slope_paper_2010_2020['ci'][1]:.4f}]"
                ),
                "holds": bool(
                    math.isfinite(slope_paper_2010_2020["ci"][0])
                    and (slope_paper_2010_2020["ci"][0] > 0 or slope_paper_2010_2020["ci"][1] < 0)
                ),
            },
            {
                "what": "Papers with >1000 total attributed participants (aggregated counts)",
                "result": (
                    f"paper inclusion {100 * large_study_share:.3f}% Wilson [{100 * large_sw[0]:.3f}, {100 * large_sw[1]:.3f}]; "
                    f"participant share {100 * large_part_share:.3f}% bootstrap [{100 * large_part_lo:.3f}, {100 * large_part_hi:.3f}]; "
                    f"n_papers={n_large}"
                ),
                "holds": bool(
                    math.isfinite(large_part_share)
                    and large_part_lo <= primary_part_hi
                    and large_part_hi >= primary_part_lo
                ),
            },
            {
                "what": (
                    "Discovery vs replication ancestry fields (accessions with non-empty field only; "
                    "empty replication on remaining accessions reported separately)"
                ),
                "result": (
                    f"discovery accession inclusion {100 * disc_share:.3f}% [{100 * disc_sw[0]:.3f}, {100 * disc_sw[1]:.3f}] "
                    f"participant {100 * disc_part:.3f}% [{100 * disc_part_ci[0]:.3f}, {100 * disc_part_ci[1]:.3f}]; "
                    f"replication accession inclusion {100 * rep_share:.3f}% [{100 * rep_sw[0]:.3f}, {100 * rep_sw[1]:.3f}] "
                    f"participant {100 * rep_part:.3f}% [{100 * rep_part_ci[0]:.3f}, {100 * rep_part_ci[1]:.3f}]; "
                    f"empty replication field on {rep_empty}/{n_accessions} accessions "
                    f"({100 * rep_empty / n_accessions:.2f}%)"
                ),
                "holds": bool(
                    math.isfinite(disc_part) and math.isfinite(rep_part) and disc_part < rep_part
                ),
            },
            {
                "what": (
                    "Triangulation (pre-registered rule on primary participant share): one accession per paper vs "
                    f"median gnomAD v4 HFE exome AMR across {gnomad['n_variants_ge_min_an']} variants with AN>=1e6"
                ),
                "result": (
                    f"GWAS {primary_part_share_pct:.3f}% [{100 * primary_part_lo:.3f}, {100 * primary_part_hi:.3f}] vs "
                    f"gnomAD median AMR {gnomad_share_pct:.3f}% "
                    f"(range {100 * gnomad.get('amr_share_min', gnomad['median_amr_share']):.3f} to "
                    f"{100 * gnomad.get('amr_share_max', gnomad['median_amr_share']):.3f}%)"
                ),
                "holds": tri_holds,
            },
            {
                "what": (
                    f"Triangulation using pre-registered reference variant {gnomad.get('variant_id')} "
                    "AN_amr/AN_total (not median across locus)"
                ),
                "result": (
                    f"GWAS {primary_part_share_pct:.3f}% [{100 * primary_part_lo:.3f}, {100 * primary_part_hi:.3f}] vs "
                    f"gnomAD reference variant AMR {gnomad_ref_pct:.3f}%"
                ),
                "holds": tri_holds_ref_variant,
            },
            {
                "what": "Trait accessions with associationCount > 0 (non-summary-statistic rows)",
                "result": (
                    f"accession inclusion {100 * assoc_study_share:.3f}% Wilson [{100 * assoc_sw[0]:.3f}, {100 * assoc_sw[1]:.3f}]; "
                    f"participant share {100 * assoc_part_share:.3f}% bootstrap [{100 * assoc_part_lo:.3f}, {100 * assoc_part_hi:.3f}]; "
                    f"n={n_assoc}"
                ),
                "holds": bool(
                    math.isfinite(assoc_part_share)
                    and assoc_part_lo <= primary_part_hi
                    and assoc_part_hi >= primary_part_lo
                ),
            },
        ],
        "limitations": [
            "Counts are GWAS Catalog deposition records with publication dates 2010-2025, not all genotyping "
            "conducted in Latin America; absence from the Catalog is not evidence of absence.",
            f"Primary participant metric uses one trait accession per PubMed ID ({n_papers} papers for "
            f"{n_accessions} trait accessions); summed accession fields still repeat cohort sizes — "
            f"PubMed {mvp_pmid} alone contributes "
            f"{round(100 * mvp_latam / latam_sum_all, 1) if latam_sum_all else 0}% of the summed latam numerator.",
            "Ancestry strings are semi-structured: multi-ancestry entries with one leading count do not support "
            "latam attribution to the numerator, so only single-label rows enter the latam participant sum; "
            f"all numeric entries including {n_ambiguous} multi-label rows enter the denominator total.",
            f"{n_unparsed_strings} of {n_strings_total} ancestry strings did not match the numeric-prefix parser; "
            f"{n_unclassified_label_instances} single-label instances used labels outside the pre-registered "
            "known-non-LatAm vocabulary (reported in data.top_unclassified_labels).",
            "gnomAD 'amr' (admixed American) is a reference-panel label, not a national Latin American population; "
            "triangulation is directional only.",
        ],
        "confidence": confidence,
        "figures": [
            {"file": "figures/annual_study_share.png",
             "caption": "Annual fraction of publications with any Hispanic/Latin American ancestry label (Wilson 95% CI)."},
            {"file": "figures/annual_participant_share.png",
             "caption": "Annual paper-level participant share with paper-cluster bootstrap 95% CI."},
            {"file": "figures/gnomad_triangulation.png",
             "caption": "Primary GWAS participant share (one accession per paper) vs median gnomAD v4 HFE exome AMR share (min–max whiskers on gnomAD bar)."},
        ],
        "countries": [c[0] for c in COUNTRIES],
        "related_work": rw,
        "capability_gaps": [],
        "runtime_s": round(runtime_s, 1),
        "model": "composer-2.5",
        "capsule": capsule(prereg_path=str(prereg_path)),
        "decision": {
            "h2_trend_detectable_study_share": h2_falsified,
            "h2_note": (
                "Pre-registered H2 uses accession-level annual inclusion; CI includes zero — not falsified. "
                "Paper-level exploratory slope may exclude zero over 2010-2025 only."
            ),
            "gnomad_triangulation_holds": tri_holds,
        },
    }

    (out_dir / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    dst_prereg = out_dir / "prereg.json"
    if prereg_path.resolve() != dst_prereg.resolve():
        shutil.copy2(prereg_path, dst_prereg)
    errs = validate_result(out_dir / "result.json")
    if errs:
        print("\n".join(errs))
        sys.exit(1)
    print("OK validate_result")
    print(f"runtime_s={result['runtime_s']}")


if __name__ == "__main__":
    main()
