#!/usr/bin/env python3
"""Endemic-infection GWAS Hispanic/Latin American share vs year-matched type 2 diabetes.

Pre-registered in briefs/endemic-gwas-latam-share/prereg.json before this file.
Run from repo root:
    .venv/bin/python briefs/endemic-gwas-latam-share/analysis.py --out briefs/endemic-gwas-latam-share
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "lib")

from bio.genomics import GnomAD, GWASCatalog  # noqa: E402
from bio.lit import EuropePMC  # noqa: E402
from bio.regions import COUNTRIES, ISO2  # noqa: E402
from latam import plot  # noqa: E402
from latam.brief import validate_result  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import search_works, verify_citations, work_by_doi  # noqa: E402

SEED = 20261017
N_BOOT = 5000
YEAR_LO, YEAR_HI = 2010, 2025
MATCH_SEED = 20261017
GNOMAD_GENE = "CYP2C9"

ENDEMIC_TRAITS = [
    "tuberculosis",
    "dengue",
    "Chagas disease",
    "leishmaniasis",
    "leprosy",
]
DIABETES_TRAIT = "type 2 diabetes"
PRIMARY_LABEL = "hispanic or latin american"

LATAM_ISO2 = set(ISO2)
COUNTRY_NAMES = [c[2] for c in COUNTRIES]
DEMONYMS = [
    "Mexican", "Guatemalan", "Belizean", "Honduran", "Salvadoran", "Nicaraguan", "Costa Rican", "Panamanian",
    "Cuban", "Dominican", "Haitian", "Jamaican", "Puerto Rican", "Colombian", "Venezuelan", "Guyanese",
    "Surinamese", "Ecuadorian", "Peruvian", "Bolivian", "Brazilian", "Paraguayan", "Uruguayan", "Argentine",
    "Argentinian", "Chilean",
]

RELATED_WORK_SEEDS = [
    {
        "doi": "10.1093/nar/gkae1070",
        "title": "The NHGRI-EBI GWAS Catalog: standards for reusability, sustainability and diversity",
        "relevance": "Catalog diversity standards; endemic vs comparator framing follows their ancestry metadata model.",
    },
    {
        "doi": "10.1186/s13059-018-1396-2",
        "title": "A standardized framework for representation of ancestry data in genomics studies",
        "relevance": "Ancestry reporting framework underlying Catalog controlled vocabulary.",
    },
    {
        "doi": "10.1038/ncomms10815",
        "title": "A genome-wide association scan in admixed Latin Americans identifies loci influencing facial features",
        "relevance": "Example GWAS conducted in admixed Latin American cohorts.",
    },
]


def split_labels(text: str) -> list[str]:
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


def is_primary_hispanic_label(label: str) -> bool:
    return normalize_label(label) == PRIMARY_LABEL


def is_expanded_latam_label(label: str) -> bool:
    nl = normalize_label(label)
    if not nl or nl == "nr":
        return False
    if "african american" in nl or "afro-caribbean" in nl:
        return False
    if is_primary_hispanic_label(label):
        return True
    if nl in ("native american",) or "native american" in nl:
        return True
    if nl in ("admixed american",) or "admixed american" in nl:
        return True
    for name in COUNTRY_NAMES:
        if nl == name.lower() or name.lower() in nl:
            return True
    for dem in DEMONYMS:
        if dem.lower() in nl:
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
    return int(pd[:4])


def discovery_participants(study: dict, label_fn) -> dict:
    latam = 0
    total = 0
    for raw in study.get("discoverySampleAncestry") or []:
        parsed = parse_ancestry_entry(raw)
        if parsed is None or parsed["count"] is None:
            continue
        labels = parsed["labels"]
        if len(labels) != 1:
            continue
        total += parsed["count"]
        if label_fn(labels[0]):
            latam += parsed["count"]
    return {"latam_participants": latam, "total_participants": total}


def fetch_trait_studies(gwas: GWASCatalog, trait: str) -> list[dict]:
    return gwas.studies(reportedTrait=trait, size=1000, max_records=5000)


def filter_year_window(studies: list[dict]) -> list[dict]:
    out = []
    for s in studies:
        y = study_year(s)
        if y is None or y < YEAR_LO or y > YEAR_HI:
            continue
        out.append(s)
    return out


def one_per_pmid(studies: list[dict]) -> list[dict]:
    by_pmid: dict[str, list[dict]] = defaultdict(list)
    for s in studies:
        pmid = str(s.get("pubmedId") or s.get("accessionId"))
        by_pmid[pmid].append(s)

    def score(st: dict) -> tuple:
        p = discovery_participants(st, is_primary_hispanic_label)
        return (-p["total_participants"], st.get("accessionId") or "")

    chosen = []
    for pmid, group in by_pmid.items():
        group = sorted(group, key=score)
        chosen.append(group[0])
    return chosen


def pooled_share(rows: list[dict], label_fn) -> tuple[float, int, int]:
    latam = sum(discovery_participants(r, label_fn)["latam_participants"] for r in rows)
    total = sum(discovery_participants(r, label_fn)["total_participants"] for r in rows)
    share = latam / total if total else float("nan")
    return share, latam, total


def match_diabetes_to_endemic(
    endemic_rows: list[dict],
    diabetes_pool: list[dict],
    rng: np.random.Generator,
) -> tuple[list[dict], dict[int, int]]:
    """Match diabetes studies to endemic year multiset without replacement."""
    year_need = Counter(study_year(r) for r in endemic_rows)
    by_year: dict[int, list[dict]] = defaultdict(list)
    for d in diabetes_pool:
        y = study_year(d)
        if y is not None:
            by_year[y].append(d)

    matched: list[dict] = []
    shortfall: dict[int, int] = {}
    for year in sorted(year_need):
        need = year_need[year]
        pool = sorted(by_year.get(year, []), key=lambda x: str(x.get("accessionId")))
        if not pool:
            shortfall[year] = need
            continue
        order = rng.permutation(len(pool))
        take = min(need, len(pool))
        for i in order[:take]:
            matched.append(pool[i])
        if take < need:
            shortfall[year] = need - take
    return matched, shortfall


def bootstrap_share_diff(
    endemic_rows: list[dict],
    diabetes_pool: list[dict],
    label_fn,
    rng: np.random.Generator,
    n_boot: int = N_BOOT,
) -> tuple[float, float, float, list[float]]:
    n = len(endemic_rows)
    if n == 0:
        return (float("nan"), float("nan"), float("nan"), [])

    match_rng = np.random.default_rng(MATCH_SEED)
    matched_point, _ = match_diabetes_to_endemic(endemic_rows, diabetes_pool, match_rng)
    e_share_p, _, _ = pooled_share(endemic_rows, label_fn)
    d_share_p, _, _ = pooled_share(matched_point, label_fn)
    point = e_share_p - d_share_p

    diffs: list[float] = []
    for b in range(n_boot):
        idx = rng.integers(0, n, n)
        boot_endemic = [endemic_rows[i] for i in idx]
        boot_match_rng = np.random.default_rng(MATCH_SEED + b + 1)
        boot_matched, _ = match_diabetes_to_endemic(boot_endemic, diabetes_pool, boot_match_rng)
        e_s, _, te = pooled_share(boot_endemic, label_fn)
        d_s, _, td = pooled_share(boot_matched, label_fn)
        if te > 0 and td > 0:
            diffs.append(e_s - d_s)

    if not diffs:
        return (point, float("nan"), float("nan"), [])
    lo, hi = float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))
    return (point, lo, hi, diffs)


def pmid_to_doi(epmc: EuropePMC, pmid: str) -> str | None:
    query = f"EXT_ID:{pmid}"
    rows, _ = epmc.search_meta(query, max_records=1, check_fields=True)
    if not rows:
        return None
    doi = rows[0].get("doi")
    return doi.strip() if doi else None


def study_has_latam_authorship(doi: str | None, auth_cache: dict) -> bool | None:
    if not doi:
        return None
    if doi in auth_cache:
        return auth_cache[doi]
    try:
        w = work_by_doi(doi)
    except Exception:
        auth_cache[doi] = None
        return None
    if not w:
        auth_cache[doi] = False
        return False
    flag = False
    for auth in w.get("authorships") or []:
        for inst in auth.get("institutions") or []:
            cc = (inst.get("country_code") or "").upper()
            if cc in LATAM_ISO2:
                flag = True
                break
        if flag:
            break
    auth_cache[doi] = flag
    return flag


def authorship_latam_fraction(
    rows: list[dict], epmc: EuropePMC, doi_cache: dict, auth_cache: dict,
) -> tuple[float, int, int]:
    has = 0
    resolved = 0
    for r in rows:
        pmid = str(r.get("pubmedId") or "")
        if pmid not in doi_cache:
            doi_cache[pmid] = pmid_to_doi(epmc, pmid)
        flag = study_has_latam_authorship(doi_cache[pmid], auth_cache)
        if flag is None:
            continue
        resolved += 1
        if flag:
            has += 1
    frac = has / resolved if resolved else float("nan")
    return frac, has, resolved


def bootstrap_authorship_diff(
    endemic_rows: list[dict],
    diabetes_pool: list[dict],
    epmc: EuropePMC,
    doi_cache: dict,
    auth_cache: dict,
    rng: np.random.Generator,
) -> tuple[float, float, float]:
    n = len(endemic_rows)
    match_rng = np.random.default_rng(MATCH_SEED)
    matched, _ = match_diabetes_to_endemic(endemic_rows, diabetes_pool, match_rng)
    e_frac, _, _ = authorship_latam_fraction(endemic_rows, epmc, doi_cache, auth_cache)
    d_frac, _, _ = authorship_latam_fraction(matched, epmc, doi_cache, auth_cache)
    point = e_frac - d_frac

    diffs: list[float] = []
    for b in range(N_BOOT):
        idx = rng.integers(0, n, n)
        boot_endemic = [endemic_rows[i] for i in idx]
        boot_match_rng = np.random.default_rng(MATCH_SEED + b + 1)
        boot_matched, _ = match_diabetes_to_endemic(boot_endemic, diabetes_pool, boot_match_rng)
        ef, _, en = authorship_latam_fraction(boot_endemic, epmc, doi_cache, auth_cache)
        df, _, dn = authorship_latam_fraction(boot_matched, epmc, doi_cache, auth_cache)
        if en > 0 and dn > 0:
            diffs.append(ef - df)

    if not diffs:
        return (point, float("nan"), float("nan"))
    return (point, float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5)))


def gnomad_amr_exome_median(gn: GnomAD) -> dict:
    rows, meta = gn.missense_table(GNOMAD_GENE, dataset="gnomad_r4")
    exome_rows = [r for r in rows if r.get("source") == "exome"]
    shares = []
    for r in exome_rows:
        pop = r.get("pop") or {}
        total_an = sum((pop.get(g) or {}).get("an") or 0 for g in pop)
        amr_an = (pop.get("amr") or {}).get("an") or 0
        if total_an > 0:
            shares.append(amr_an / total_an)
    med = float(np.median(shares)) if shares else float("nan")
    return {
        "gene": GNOMAD_GENE,
        "n_exome_missense_rows": len(exome_rows),
        "median_amr_an_share": med,
        "meta": meta,
    }


def related_work() -> list[dict]:
    found = {r["doi"]: r for r in RELATED_WORK_SEEDS}
    for q in ("GWAS Hispanic Latin American ancestry", "tuberculosis genome-wide association ancestry"):
        for w in search_works(q, per_page=6):
            doi = w.get("doi")
            if doi and doi not in found:
                found[doi] = {
                    "doi": doi,
                    "title": w.get("title", ""),
                    "year": w.get("year"),
                    "authors": w.get("authors"),
                    "relevance": "OpenAlex search for GWAS ancestry in infectious disease context.",
                }
    rows = list(found.values())[:6]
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
            out.append(seed)
    return out[:5]


def fmt_ci(lo: float, hi: float) -> str:
    return f"[{lo:.4f}, {hi:.4f}]"


def make_figures(
    out_dir: Path,
    endemic_share: float,
    diabetes_share: float,
    diff: float,
    diff_ci: tuple[float, float],
    trait_counts: dict[str, int],
    year_endemic: Counter,
    year_diabetes: Counter,
) -> list[dict]:
    plot.style()
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    figures = []

    fig, ax = plt.subplots(figsize=(5, 4))
    labels = ["Endemic infections", "Year-matched T2D"]
    vals = [endemic_share * 100, diabetes_share * 100]
    colors = [plot.SEQ_CMAP(0.25), plot.SEQ_CMAP(0.75)]
    bars = ax.bar(labels, vals, color=colors, width=0.55)
    for bar, v in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2, v + 0.3, f"{v:.2f}%", ha="center", va="bottom", fontsize=9)
    ax.set_ylabel("Discovery participants (%)")
    ax.set_title(f"Hispanic/Latin American share (diff {diff * 100:.2f} pp)")
    ax.set_ylim(0, max(vals) * 1.25 + 1)
    fig.tight_layout()
    p1 = "figures/fig1_shares.png"
    fig.savefig(out_dir / p1, dpi=150)
    plt.close(fig)
    figures.append({
        "file": p1,
        "caption": "Pooled discovery-participant share with the controlled label Hispanic or Latin American: endemic infection GWAS versus year-matched type 2 diabetes studies (2010–2025).",
    })

    fig, ax = plt.subplots(figsize=(6, 3.5))
    traits = list(trait_counts.keys())
    counts = [trait_counts[t] for t in traits]
    ax.barh(traits, counts, color=plot.SEQ_CMAP(0.5))
    ax.set_xlabel("Catalog studies (one per PubMed ID)")
    ax.set_title("Endemic trait panel size after year filter")
    fig.tight_layout()
    p2 = "figures/fig2_trait_counts.png"
    fig.savefig(out_dir / p2, dpi=150)
    plt.close(fig)
    figures.append({
        "file": p2,
        "caption": "Number of GWAS Catalog studies per endemic reportedTrait after restricting to publication years 2010–2025 and deduplicating on PubMed ID.",
    })

    years = sorted(set(year_endemic) | set(year_diabetes))
    e_counts = [year_endemic.get(y, 0) for y in years]
    d_counts = [year_diabetes.get(y, 0) for y in years]
    fig, ax = plt.subplots(figsize=(7, 3.5))
    w = 0.4
    x = np.arange(len(years))
    ax.bar(x - w / 2, e_counts, width=w, label="Endemic", color=plot.SEQ_CMAP(0.25))
    ax.bar(x + w / 2, d_counts, width=w, label="Matched T2D", color=plot.SEQ_CMAP(0.75))
    ax.set_xticks(x)
    ax.set_xticklabels([str(y) for y in years], rotation=45, ha="right")
    ax.set_ylabel("Studies")
    ax.legend(frameon=False)
    ax.set_title("Publication-year distribution")
    fig.tight_layout()
    p3 = "figures/fig3_years.png"
    fig.savefig(out_dir / p3, dpi=150)
    plt.close(fig)
    figures.append({
        "file": p3,
        "caption": "Publication-year counts for the endemic panel and the year-matched type 2 diabetes comparator.",
    })

    return figures


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out_dir = args.out
    out_dir.mkdir(parents=True, exist_ok=True)
    prereg_path = Path(__file__).resolve().parent / "prereg.json"

    t0 = time.time()
    rng = np.random.default_rng(SEED)
    gwas = GWASCatalog()
    retrieved = datetime.now(timezone.utc).isoformat()

    trait_raw: dict[str, list[dict]] = {}
    for trait in ENDEMIC_TRAITS:
        trait_raw[trait] = fetch_trait_studies(gwas, trait)
    diabetes_raw = fetch_trait_studies(gwas, DIABETES_TRAIT)

    endemic_accessions = []
    seen_acc = set()
    for trait in ENDEMIC_TRAITS:
        for s in filter_year_window(trait_raw[trait]):
            aid = s.get("accessionId")
            if aid and aid not in seen_acc:
                seen_acc.add(aid)
                endemic_accessions.append({**s, "_trait": trait})

    diabetes_filtered = filter_year_window(diabetes_raw)
    endemic_papers = one_per_pmid(endemic_accessions)
    diabetes_papers = one_per_pmid(diabetes_filtered)

    n_endemic_pmids = len(endemic_papers)
    status = "completed" if n_endemic_pmids >= 20 else "inconclusive"

    match_rng = np.random.default_rng(MATCH_SEED)
    matched_diabetes, year_shortfall = match_diabetes_to_endemic(endemic_papers, diabetes_papers, match_rng)

    e_share, e_latam, e_total = pooled_share(endemic_papers, is_primary_hispanic_label)
    d_share, d_latam, d_total = pooled_share(matched_diabetes, is_primary_hispanic_label)
    diff, diff_lo, diff_hi, _ = bootstrap_share_diff(
        endemic_papers, diabetes_papers, is_primary_hispanic_label, rng
    )
    primary_excludes_zero = (
        not math.isnan(diff_lo)
        and not math.isnan(diff_hi)
        and (diff_lo > 0 or diff_hi < 0)
    )

    trait_counts = {t: 0 for t in ENDEMIC_TRAITS}
    for s in endemic_papers:
        rt = s.get("reportedTrait") or ""
        if rt in trait_counts:
            trait_counts[rt] += 1

    year_endemic = Counter(study_year(s) for s in endemic_papers)
    year_diabetes = Counter(study_year(s) for s in matched_diabetes)

    # Sensitivities
    exp_diff, exp_lo, exp_hi, _ = bootstrap_share_diff(
        endemic_papers, diabetes_papers, is_expanded_latam_label, rng
    )
    exp_holds = not math.isnan(exp_lo) and not math.isnan(exp_hi) and (exp_lo > 0 or exp_hi < 0)

    large_endemic = [
        s for s in endemic_papers
        if discovery_participants(s, is_primary_hispanic_label)["total_participants"] > 1000
    ]
    large_diabetes_pool = [
        s for s in diabetes_papers
        if discovery_participants(s, is_primary_hispanic_label)["total_participants"] > 1000
    ]
    large_diff, large_lo, large_hi, _ = bootstrap_share_diff(
        large_endemic, large_diabetes_pool, is_primary_hispanic_label, rng
    )
    large_holds = not math.isnan(large_lo) and not math.isnan(large_hi) and (large_lo > 0 or large_hi < 0)

    no_tb = [s for s in endemic_papers if normalize_label(s.get("reportedTrait") or "") != "tuberculosis"]
    no_tb_diff, no_tb_lo, no_tb_hi, _ = bootstrap_share_diff(
        no_tb, diabetes_papers, is_primary_hispanic_label, rng
    )
    no_tb_holds = not math.isnan(no_tb_lo) and not math.isnan(no_tb_hi) and (no_tb_lo > 0 or no_tb_hi < 0)

    epmc = EuropePMC()
    doi_cache: dict[str, str | None] = {}
    auth_cache: dict[str, bool | None] = {}
    # Pre-resolve DOIs and authorship flags for all PMIDs in the analysis pools.
    all_pmids = {str(s.get("pubmedId") or "") for s in endemic_papers + diabetes_papers}
    for pmid in sorted(all_pmids):
        if pmid and pmid not in doi_cache:
            doi_cache[pmid] = pmid_to_doi(epmc, pmid)
            study_has_latam_authorship(doi_cache[pmid], auth_cache)

    auth_diff, auth_lo, auth_hi = bootstrap_authorship_diff(
        endemic_papers, diabetes_papers, epmc, doi_cache, auth_cache, rng
    )
    e_auth, e_auth_k, e_auth_n = authorship_latam_fraction(
        endemic_papers, epmc, doi_cache, auth_cache,
    )
    d_auth, d_auth_k, d_auth_n = authorship_latam_fraction(
        matched_diabetes, epmc, doi_cache, auth_cache,
    )
    auth_holds = not math.isnan(auth_lo) and not math.isnan(auth_hi) and (auth_lo > 0 or auth_hi < 0)

    gn = GnomAD()
    gnomad_stats = gnomad_amr_exome_median(gn)

    figures = make_figures(
        out_dir, e_share, d_share, diff, (diff_lo, diff_hi), trait_counts, year_endemic, year_diabetes
    )

    shortfall_total = sum(year_shortfall.values())
    confidence = 0.55
    if status == "inconclusive":
        confidence = 0.35
    elif primary_excludes_zero:
        confidence = 0.72 if diff > 0 else 0.68
    else:
        confidence = 0.58

    result = {
        "slug": "endemic-gwas-latam-share",
        "question": (
            "In GWAS Catalog studies published 2010-2025, does the discovery-participant share labelled "
            "Hispanic or Latin American for tuberculosis, dengue, Chagas disease, leishmaniasis and leprosy "
            "differ from the share in type 2 diabetes studies matched to the same publication-year distribution?"
        ),
        "status": status,
        "key_findings": [
            {
                "claim": (
                    "Primary: endemic minus year-matched type 2 diabetes discovery-participant share "
                    "(Hispanic or Latin American controlled label only), percentage points on 0-1 scale"
                ),
                "value": diff * 100,
                "unit": "percentage points",
                "ci": fmt_ci(diff_lo * 100, diff_hi * 100),
                "n": n_endemic_pmids,
                "method": f"study bootstrap {N_BOOT} draws, seed {SEED}, year rematch each draw",
                "effect_size": diff,
            },
            {
                "claim": "Endemic infection panel pooled Hispanic/Latin American discovery-participant share",
                "value": e_share * 100,
                "unit": "percent",
                "ci": None,
                "n": e_total,
                "method": "sum of labelled counts / sum of single-label discovery counts",
            },
            {
                "claim": "Year-matched type 2 diabetes pooled Hispanic/Latin American discovery-participant share",
                "value": d_share * 100,
                "unit": "percent",
                "ci": None,
                "n": d_total,
                "method": "same parser; diabetes matched to endemic year multiset",
            },
            {
                "claim": (
                    f"gnomAD v4 exome missense rows for {GNOMAD_GENE}: median amr allele-number share "
                    "(admixed American, separate estimand)"
                ),
                "value": gnomad_stats["median_amr_an_share"] * 100,
                "unit": "percent",
                "ci": None,
                "n": gnomad_stats["n_exome_missense_rows"],
                "method": "median of amr AN / total AN per exome missense row",
            },
        ],
        "data": {
            "sources": [
                {
                    "name": "GWAS Catalog v2",
                    "query": f"reportedTrait in {ENDEMIC_TRAITS + [DIABETES_TRAIT]}",
                    "n_records": len(endemic_accessions) + len(diabetes_filtered),
                    "retrieved_at": retrieved,
                },
                {
                    "name": "Europe PMC",
                    "query": "EXT_ID:{pmid} per included PubMed ID",
                    "n_records": len(doi_cache),
                    "retrieved_at": retrieved,
                },
                {
                    "name": "OpenAlex",
                    "query": "works/https://doi.org/{doi} for authorship country_code",
                    "n_records": e_auth_n + d_auth_n,
                    "retrieved_at": retrieved,
                },
                {
                    "name": "gnomAD v4",
                    "query": f"missense_table({GNOMAD_GENE}, gnomad_r4, exome rows)",
                    "n_records": gnomad_stats["n_exome_missense_rows"],
                    "retrieved_at": retrieved,
                },
            ],
            "n_records_analysed": n_endemic_pmids + len(matched_diabetes),
            "datasets": [
                {
                    "key": "gwas_catalog",
                    "title": "NHGRI-EBI GWAS Catalog",
                    "doi": "10.1093/nar/gkae1070",
                    "n_records": len(endemic_accessions) + len(diabetes_filtered),
                },
                {
                    "key": "gnomad_r4",
                    "title": "gnomAD v4",
                    "n_records": gnomad_stats["n_exome_missense_rows"],
                },
            ],
            "provenance": {
                "gwas": gwas.provenance(),
                "europepmc": epmc.provenance(),
                "gnomad": gn.provenance(),
                "year_match_shortfall_studies": shortfall_total,
                "year_match_shortfall_by_year": {str(k): v for k, v in year_shortfall.items()},
            },
        },
        "sensitivity": [
            {
                "what": "Expanded ancestry labels (countries, Brazilian, Mexican, admixed American, Native American)",
                "result": (
                    f"Difference {exp_diff * 100:.4f} pp, 95% CI {fmt_ci(exp_lo * 100, exp_hi * 100)}, "
                    f"n_endemic={n_endemic_pmids}"
                ),
                "holds": exp_holds,
            },
            {
                "what": "Discovery participant sum > 1000 per study",
                "result": (
                    f"Difference {large_diff * 100:.4f} pp, 95% CI {fmt_ci(large_lo * 100, large_hi * 100)}, "
                    f"n_endemic={len(large_endemic)}, n_diabetes_pool={len(large_diabetes_pool)}"
                ),
                "holds": large_holds,
            },
            {
                "what": "Exclude tuberculosis from endemic panel",
                "result": (
                    f"Difference {no_tb_diff * 100:.4f} pp, 95% CI {fmt_ci(no_tb_lo * 100, no_tb_hi * 100)}, "
                    f"n_endemic={len(no_tb)}"
                ),
                "holds": no_tb_holds,
            },
            {
                "what": "Triangulation: OpenAlex authorship with institution country_code in LATAM ISO2",
                "result": (
                    f"Endemic authorship share {e_auth * 100:.2f}% ({e_auth_k}/{e_auth_n}), "
                    f"matched diabetes {d_auth * 100:.2f}% ({d_auth_k}/{d_auth_n}); "
                    f"difference {auth_diff * 100:.4f} pp, 95% CI {fmt_ci(auth_lo * 100, auth_hi * 100)}"
                ),
                "holds": auth_holds,
            },
        ],
        "limitations": [
            "GWAS Catalog ancestry strings are semi-structured depositor text; the primary analysis counts only the controlled label Hispanic or Latin American on single-label rows.",
            "Participant totals sum reported discovery sample sizes and omit multi-label ancestry rows from the numerator, so shares are lower bounds when cohorts are described as admixed without the controlled token.",
            "Year matching cannot replace diabetes studies in years with zero Catalog entries; shortfall counts are recorded in provenance.",
            "OpenAlex authorship country codes reflect institutional affiliation, not participant ancestry, and Europe PMC linkage failed for some PMIDs.",
            "gnomAD amr is an admixed-American reference panel, not a national Latin American census; it is reported as a separate estimand only.",
        ],
        "confidence": confidence,
        "figures": figures,
        "countries": ["all LATAM"],
        "related_work": related_work(),
        "capability_gaps": [],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path=str(prereg_path)),
        "runtime_s": round(time.time() - t0, 2),
        "model": "composer-2.5",
    }

    result_path = out_dir / "result.json"
    result_path.write_text(json.dumps(result, indent=2) + "\n")

    errs = validate_result(result_path)
    if errs:
        print("VALIDATION FAILED:", errs)
        sys.exit(1)
    print("OK")

    # brief.md stub written by separate step if needed — analysis can invoke render if exists


if __name__ == "__main__":
    main()
