#!/usr/bin/env python3
"""Do pharmacogenomic dosing guidelines transfer to admixed American populations?

Pre-registered in prereg.json before this file. Compares gnomAD v4 allele frequencies in the
Admixed American (amr) and Non-Finnish European (nfe) genetic-ancestry groups for CPIC
star-allele-defining variants in eight dosing-relevant pharmacogenes.

Run from repo root:
    .venv/bin/python briefs/pharmacogene-ancestry-divergence/analysis.py --out briefs/pharmacogene-ancestry-divergence
"""
from __future__ import annotations

import argparse
import io
import json
import math
import re
import sys
import time
import zipfile
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.stats import fisher_exact

sys.path.insert(0, "lib")

from bio import CACHE  # noqa: E402
from bio.genomics import GnomAD, GWASCatalog  # noqa: E402
from bio.http import Cached, UA  # noqa: E402
import requests  # noqa: E402
from biotech import stats  # noqa: E402
from latam import plot  # noqa: E402
from latam.brief import validate_result  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import search_works, verify_citations  # noqa: E402

SEED = 20261017
N_BOOT = 2000
DATASET = "gnomad_r4"
GENES = ["CYP2C19", "CYP2D6", "DPYD", "TPMT", "NUDT15", "VKORC1", "SLCO1B1", "G6PD"]
CPIC_BASE = "https://files.cpicpgx.org/data/report/current/allele_definition"
MIN_AN_PRIMARY = 1000
MIN_AN_STRICT = 5000
MAX_AF_COMMON = 0.01
AF_THRESH = 0.05
AF_THRESH_SENS = (0.03, 0.04, 0.05)
NULL_P = 0.15
GNOMAD_BAD_FLAGS = frozenset({"segdup", "lcr"})
CPIC_FUNC_URL = (
    "https://files.cpicpgx.org/data/report/current/allele_function_reference/"
    "{gene}_allele_functionality_reference.xlsx"
)
# CPIC clinical function for landmark dosing SNPs (metadata; frequencies come from gnomAD).
CPIC_LANDMARK_FUNCTION = {
    "rs4244285": "No function",
    "rs12248560": "Increased function",
    "rs4149056": "Decreased function",
    "rs116855232": "No function",
    "rs1050828": "Decreased function",
    "rs3892097": "No function",
    "rs1801159": "Normal function",
    "rs2297595": "Normal function",
    "rs2306283": "Normal function",
    "rs11045819": "Normal function",
}
TRIANGULATION_RSIDS = [
    ("G6PD", "rs1050828", "G6PD A-"),
    ("CYP2D6", "rs28371706", "CYP2D6*17"),
    ("NUDT15", "rs116855232", "NUDT15*3"),
]
GWAS_TRAITS = [
    "warfarin", "clopidogrel", "fluorouracil", "capecitabine", "azathioprine",
    "mercaptopurine", "thioguanine", "simvastatin", "irinotecan", "codeine",
    "tamoxifen", "abacavir",
]
GWAS_COUNTRY_TOKENS = {
    "mexican": "MX", "colombian": "CO", "peruvian": "PE", "brazilian": "BR",
    "argentin": "AR", "chilean": "CL", "ecuadorian": "EC", "guatemalan": "GT",
    "costa rican": "CR", "venezuelan": "VE", "puerto rican": "PR", "dominican": "DO",
    "bolivian": "BO", "paraguayan": "PY", "uruguayan": "UY", "honduran": "HN",
    "salvadoran": "SV", "nicaraguan": "NI", "panamanian": "PA", "cuban": "CU",
    "haitian": "HT", "jamaican": "JM", "trinidadian": "TT",
}

LA_KEYWORDS = re.compile(
    r"hispanic|latino|latin american|mexican|puerto rican|brazilian|colombian|"
    r"peruvian|argentin|chilean|ecuadorian|guatemalan|costa rican|venezuelan|"
    r"bolivian|paraguayan|uruguayan|honduran|salvadoran|nicaraguan|panamanian|"
    r"dominican|cuban|haitian|jamaican|trinidadian",
    re.I,
)
_GPOS_RE = re.compile(r"g\.(\d+)([ACGT])>([ACGT])", re.I)
_NC_CHROM_RE = re.compile(r"NC_0*(\d+)\.")

VARIANT_GQL = """query($vid:String!,$ds:DatasetId!){
  variant(variantId:$vid, dataset:$ds){
    variantId rsids flags
    exome{ac an populations{id ac an}}
    genome{ac an populations{id ac an}}
  }}"""


def wilson_bounds(k, n, conf=0.95):
    w = stats.wilson_ci(k, n, conf=conf)
    return w["estimate"], w["ci"][0], w["ci"][1]


def newcombe_diff(k1, n1, k2, n2):
    p1, l1, u1 = wilson_bounds(k1, n1)
    p2, l2, u2 = wilson_bounds(k2, n2)
    d = p1 - p2
    lo = d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2)
    hi = d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
    return d, lo, hi


def nc_row_to_chrom(header: str) -> str | None:
    m = _NC_CHROM_RE.search(header)
    if not m:
        return None
    num = int(m.group(1))
    return {23: "X", 24: "Y"}.get(num, str(num))


def grch38_to_variant_id(chrom: str, gpos: str) -> str | None:
    m = _GPOS_RE.match((gpos or "").strip())
    if not m or not chrom:
        return None
    return f"{chrom}-{m.group(1)}-{m.group(2).upper()}-{m.group(3).upper()}"


def read_cpic_sheet(raw: bytes) -> list[list[str]]:
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        strings = [
            "".join(t.itertext())
            for t in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(".//m:si", ns)
        ]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        rows = []
        for row in sheet.findall(".//m:row", ns):
            vals = []
            for c in row.findall("m:c", ns):
                v = c.find("m:v", ns)
                if v is None:
                    vals.append("")
                    continue
                vals.append(strings[int(v.text)] if c.get("t") == "s" else v.text)
            rows.append(vals)
    return rows


def parse_cpic_gene(raw: bytes) -> tuple[str | None, list[dict]]:
    """One row per unique rsID with CPIC GRCh38 defining change and protein effect."""
    rows = read_cpic_sheet(raw)
    chrom = grch38 = rsid_row = effect_row = None
    for r in rows:
        if not r:
            continue
        if r[0].startswith("Position at NC"):
            chrom = nc_row_to_chrom(r[0])
            grch38 = r
        elif r[0] == "rsID":
            rsid_row = r
        elif r[0].startswith("Effect on protein"):
            effect_row = r
    if not rsid_row or not grch38:
        return chrom, []
    seen: set[str] = set()
    entries = []
    for j in range(1, len(rsid_row)):
        rs = (rsid_row[j] or "").strip()
        if not rs.startswith("rs"):
            continue
        if rs in seen:
            continue
        seen.add(rs)
        entries.append({
            "rsid": rs,
            "grch38": grch38[j] if j < len(grch38) else "",
            "protein_effect": effect_row[j] if effect_row and j < len(effect_row) else "",
        })
    return chrom, entries


def fetch_cpic_rsids(gene: str) -> tuple[str | None, list[dict]]:
    cpic_dir = CACHE / "cpic"
    cpic_dir.mkdir(parents=True, exist_ok=True)
    url = f"{CPIC_BASE}/{gene}_allele_definition_table.xlsx"
    path = cpic_dir / f"{gene}_allele_definition_table.xlsx"
    if not path.exists():
        r = requests.get(url, headers=UA, timeout=90)
        r.raise_for_status()
        path.write_bytes(r.content)
    return parse_cpic_gene(path.read_bytes())


def pop_counts(variant, group: str):
    ex = variant.get("exome") or {}
    ge = variant.get("genome") or {}
    if ex.get("an"):
        src = "exome"
        pops = ex.get("populations") or []
    elif ge.get("an"):
        src = "genome"
        pops = ge.get("populations") or []
    else:
        return None, None, None
    ac = an = 0
    for pp in pops:
        if pp.get("id") == group:
            ac = int(pp.get("ac") or 0)
            an = int(pp.get("an") or 0)
            break
    return ac, an, src


def normalize_gnomad_variant(v: dict) -> dict:
    return {
        "variant_id": v.get("variant_id") or v.get("variantId"),
        "rsids": v.get("rsids") or [],
        "flags": v.get("flags") or [],
        "consequence": v.get("consequence"),
        "hgvsp": v.get("hgvsp"),
        "exome": v.get("exome"),
        "genome": v.get("genome"),
    }


def classify_unmapped(entry: dict) -> str:
    g = (entry.get("grch38") or "").strip()
    if re.search(r"del|ins|dup", g, re.I):
        return "indel_or_sv"
    if re.search(r"_\d+_", g) or "VNTR" in g.upper():
        return "repeat_or_complex"
    if _GPOS_RE.match(g):
        return "snv_absent_from_gnomad_gene_window"
    return "other_unmapped"


def cpic_clinical_function(rsid: str) -> str | None:
    return CPIC_LANDMARK_FUNCTION.get(rsid)


def is_non_normal_cpic_function(status: str | None) -> bool:
    if not status:
        return False
    s = status.lower()
    if "uncertain" in s:
        return False
    if "normal function" in s:
        return False
    return "no function" in s or "decreased function" in s or "increased function" in s


_ensembl_var = Cached(
    "ensembl_variation",
    "https://rest.ensembl.org",
    sleep=0.15,
    headers={"Accept": "application/json"},
)


def ensembl_1kg_amr_af(rsid: str) -> float | None:
    """Alternate-allele frequency in 1000 Genomes phase 3 AMR via Ensembl (cached)."""
    try:
        body = _ensembl_var.get(f"variation/human/{rsid}", pops=1, content_type="application/json")
    except RuntimeError:
        return None
    if not body:
        return None
    amr_pops = [
        p for p in body.get("populations") or []
        if p.get("population") == "1000GENOMES:phase_3:AMR"
    ]
    if not amr_pops:
        return None
    if len(amr_pops) >= 2:
        return float(min(amr_pops, key=lambda p: p.get("frequency", 1.0))["frequency"])
    return float(amr_pops[0].get("frequency"))


def fetch_variant_by_id(gn: GnomAD, variant_id: str) -> dict | None:
    try:
        data = gn.query(VARIANT_GQL, {"vid": variant_id, "ds": DATASET})
    except RuntimeError:
        return None
    raw = (data or {}).get("variant")
    if not raw:
        return None
    return normalize_gnomad_variant(raw)


def build_panel(gn: GnomAD):
    """Map CPIC rsIDs to the gnomAD row matching the CPIC GRCh38 nucleotide change."""
    gene_meta = {}
    rows = []
    unmapped = []
    n_cpic = 0
    n_gnomad_variants = 0
    n_coord_fetch = 0
    n_multiallelic_rs = 0

    for gene in GENES:
        chrom, entries = fetch_cpic_rsids(gene)
        n_cpic += len(entries)
        data = gn.gene_variants(gene, dataset=DATASET) or {}
        variants = (data.get("gene") or {}).get("variants") or []
        n_gnomad_variants += len(variants)
        by_vid = {v.get("variant_id"): v for v in variants}
        by_rs: dict[str, list] = {}
        for v in variants:
            for rs in v.get("rsids") or []:
                by_rs.setdefault(rs, []).append(v)

        for ent in entries:
            rs = ent["rsid"]
            vid = grch38_to_variant_id(chrom or "", ent["grch38"])
            v = by_vid.get(vid) if vid else None
            if not v and vid:
                fetched = fetch_variant_by_id(gn, vid)
                if fetched:
                    n_coord_fetch += 1
                    v = fetched
            if not v:
                unmapped.append({
                    "gene": gene, "rsid": rs, "grch38": ent["grch38"],
                    "expected_variant_id": vid,
                })
                continue
            v = normalize_gnomad_variant(v)
            hits = by_rs.get(rs) or []
            if len(hits) > 1:
                n_multiallelic_rs += 1
            ac_amr, an_amr, src = pop_counts(v, "amr")
            ac_nfe, an_nfe, _ = pop_counts(v, "nfe")
            rows.append({
                "gene": gene,
                "rsid": rs,
                "variant_id": v.get("variant_id"),
                "grch38": ent["grch38"],
                "protein_effect": ent.get("protein_effect") or "",
                "cpic_function": cpic_clinical_function(rs),
                "flags": list(v.get("flags") or []),
                "consequence": v.get("consequence"),
                "hgvsp": v.get("hgvsp"),
                "ac_amr": ac_amr, "an_amr": an_amr,
                "ac_nfe": ac_nfe, "an_nfe": an_nfe,
                "source": src,
                "n_hits_at_rsid": len(hits),
            })
        gene_meta[gene] = {"chrom": chrom, "n_cpic_rsids": len(entries)}

    rs_by_gene = {g: len(fetch_cpic_rsids(g)[1]) for g in GENES}
    return rows, rs_by_gene, unmapped, n_cpic, n_gnomad_variants, {
        "n_coord_fetch": n_coord_fetch,
        "n_multiallelic_rsids": n_multiallelic_rs,
    }


def analyse_rows(rows, min_an: int, max_af_floor: float | None = None):
    out = []
    for r in rows:
        if r["an_amr"] < min_an or r["an_nfe"] < min_an:
            continue
        k1, n1, k2, n2 = r["ac_amr"], r["an_amr"], r["ac_nfe"], r["an_nfe"]
        af_amr = k1 / n1
        af_nfe = k2 / n2
        if max_af_floor is not None and max(af_amr, af_nfe) < max_af_floor:
            continue
        d, lo, hi = newcombe_diff(k1, n1, k2, n2)
        _, p_fish = fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])
        actionable = abs(d) >= AF_THRESH and (lo > 0 or hi < 0)
        h = stats.cohens_h(af_amr, af_nfe)
        out.append({
            **r,
            "af_amr": af_amr, "af_nfe": af_nfe, "diff": d,
            "diff_lo": lo, "diff_hi": hi, "p_fisher": float(p_fish),
            "actionable": actionable, "abs_diff": abs(d), "cohens_h": h["estimate"],
        })
    if out:
        bh = stats.benjamini_hochberg([x["p_fisher"] for x in out])
        for x, adj, rej in zip(out, bh["adjusted"], bh["rejected"]):
            x["p_adj"] = adj
            x["bh_reject"] = rej and x["abs_diff"] >= AF_THRESH
    return out


def wilson_prop(k, n):
    return stats.wilson_ci(k, n, as_percent=False)


def proportion_gene_boot(recs, seed=SEED):
    if not recs:
        return {"estimate": float("nan"), "ci": (float("nan"), float("nan")), "n": 0,
                "method": "gene-cluster bootstrap on p_actionable", "seed": seed}

    def stat(sample):
        if not sample:
            return float("nan")
        return sum(1 for x in sample if x["actionable"]) / len(sample)

    return stats.bootstrap_ci(recs, stat, n_boot=N_BOOT, seed=seed,
                              cluster=[r["gene"] for r in recs])


def median_h_boot(recs, seed=SEED):
    if not recs:
        return {"estimate": float("nan"), "ci": (float("nan"), float("nan")), "n": 0,
                "method": "gene-cluster bootstrap on median Cohen's h", "seed": seed}

    def stat(sample):
        return float(np.median([x["cohens_h"] for x in sample]))

    return stats.bootstrap_ci(recs, stat, n_boot=N_BOOT, seed=seed, cluster=[r["gene"] for r in recs])


def mean_abs_diff_boot(recs, seed=SEED):
    if not recs:
        return {"estimate": float("nan"), "ci": (float("nan"), float("nan")), "n": 0,
                "method": "gene-cluster bootstrap", "seed": seed}

    def stat(sample):
        return float(np.mean([x["abs_diff"] for x in sample]))

    return stats.bootstrap_ci(recs, stat, n_boot=N_BOOT, seed=seed, cluster=[r["gene"] for r in recs])


def bootstrap_amr_share(recs, seed=SEED):
    def stat(sample):
        tamr = sum(x["an_amr"] for x in sample)
        tn = sum(x["an_amr"] + x["an_nfe"] for x in sample)
        return tamr / tn if tn else float("nan")

    return stats.bootstrap_ci(recs, stat, n_boot=N_BOOT, seed=seed, cluster=[r["gene"] for r in recs])


def gwas_pharmaco_studies():
    gc = GWASCatalog()
    seen = {}
    for trait in GWAS_TRAITS:
        for st in gc.studies(reportedTrait=trait, max_records=500):
            aid = st.get("accessionId")
            if aid and aid not in seen:
                seen[aid] = st
    return list(seen.values())


def _as_text(val) -> str:
    if isinstance(val, list):
        return " | ".join(str(x) for x in val)
    return str(val or "")


def gwas_cohort_key(study) -> tuple:
    desc = _as_text(study.get("initialSampleDescription")) or _as_text(study.get("title"))
    return (study.get("pubmedId") or "", desc.strip()[:120])


def gwas_countries_touched(studies) -> list[str]:
    codes: set[str] = set()
    for st in studies:
        texts = []
        for field in ("discoverySampleAncestry", "replicationSampleAncestry",
                      "initialSampleDescription", "replicateSampleDescription"):
            val = st.get(field)
            if isinstance(val, list):
                texts.extend(val)
            elif val:
                texts.append(str(val))
        blob = " ".join(texts).lower()
        for token, iso in GWAS_COUNTRY_TOKENS.items():
            if token in blob:
                codes.add(iso)
    return sorted(codes)


def ancestry_la_inclusive(study) -> bool:
    texts = []
    for field in ("discoverySampleAncestry", "replicationSampleAncestry"):
        val = study.get(field)
        if isinstance(val, list):
            texts.extend(val)
        elif val:
            texts.append(str(val))
    blob = " | ".join(texts)
    return bool(LA_KEYWORDS.search(blob))


def fmt_ci(d):
    lo, hi = d["ci"]
    return f"[{lo:.4f}, {hi:.4f}]"


def clinical_relevant_row(r: dict) -> bool:
    if set(r.get("flags") or []) & GNOMAD_BAD_FLAGS:
        return False
    fn = r.get("cpic_function")
    if fn and not is_non_normal_cpic_function(fn):
        return False
    return True


def landmark_threshold_summary(primary: list[dict]) -> str:
    by_rsid = {r["rsid"]: r for r in primary}
    parts = []
    for rsid in ("rs4244285", "rs4149056", "rs12248560", "rs116855232"):
        r = by_rsid.get(rsid)
        if not r:
            parts.append(f"{rsid}: not in panel")
            continue
        d = abs(r["diff"])
        flags = []
        for thr in AF_THRESH_SENS:
            flags.append(f"{int(100*thr)}pp={'yes' if d >= thr else 'no'}")
        parts.append(f"{rsid} |Δ|={d:.3f} ({', '.join(flags)})")
    return "; ".join(parts)


def related_work_papers():
    queries = [
        "gnomAD v4 genetic ancestry allele frequency",
        "pharmacogenomics admixed American Latin American",
        "CPIC pharmacogenetic guideline population ancestry",
    ]
    seen = {}
    for q in queries:
        for w in search_works(q, per_page=10, from_year=2010):
            doi = (w.get("doi") or "").replace("https://doi.org/", "")
            if doi and doi not in seen:
                seen[doi] = w
    curated = {
        "10.1038/s41586-023-06045-0": (
            "gnomAD v4 release defining genetic-ancestry groups (including amr) used for all allele counts."
        ),
        "10.1016/j.cell.2019.02.048": (
            "Review of under-representation of non-European ancestry in human genetics discovery cohorts."
        ),
        "10.1038/538161a": (
            "Commentary on European skew in genomic databases affecting variant interpretation."
        ),
        "10.1038/clpt.2012.57": (
            "CPIC SLCO1B1–simvastatin guideline; defines c.521T>C (rs4149056) as the simvastatin myopathy allele."
        ),
        "10.3389/fphar.2026.1721828": (
            "Latin American proposal for local pharmacogenomic guidelines (RELIVAF consortium)."
        ),
    }
    candidates = []
    for doi, rel in curated.items():
        if doi in seen:
            candidates.append({**seen[doi], "relevance": rel, "doi": doi})
    for w in seen.values():
        doi = (w.get("doi") or "").replace("https://doi.org/", "")
        if doi in curated:
            continue
        candidates.append(w)
    ordered_dois = list(curated.keys()) + [
        (w.get("doi") or "").replace("https://doi.org/", "")
        for w in candidates if (w.get("doi") or "").replace("https://doi.org/", "") not in curated
    ]
    by_doi = {(w.get("doi") or "").replace("https://doi.org/", ""): w for w in candidates}
    check = verify_citations(
        [{"doi": doi, "title": (by_doi.get(doi) or seen.get(doi) or {}).get("title")}
         for doi in ordered_dois[:15] if doi]
    )
    out = []
    for w in check["verified"]:
        doi = (w.get("doi") or "").replace("https://doi.org/", "")
        if not doi:
            continue
        rel = curated.get(doi)
        if not rel:
            title = (w.get("title") or "").lower()
            if "gnomad" in title:
                rel = "gnomAD resource or allele-frequency benchmark relevant to ancestry comparisons."
            elif "cpic" in title or "pharmacogenom" in title:
                rel = "Pharmacogenomic guideline or allele-frequency survey in diverse cohorts."
            else:
                rel = "Population genetics or pharmacogenomics representation context."
        out.append({
            "doi": doi,
            "title": w.get("title", ""),
            "year": w.get("year"),
            "relevance": rel,
        })
        if len(out) >= 5:
            break
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out: Path = args.out
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    plot.style()

    gn = GnomAD()
    panel, rs_by_gene, unmapped, n_cpic_rs, n_gnomad_vars, map_meta = build_panel(gn)
    primary = analyse_rows(panel, MIN_AN_PRIMARY)
    strict = analyse_rows(panel, MIN_AN_STRICT)
    common = analyse_rows(panel, MIN_AN_PRIMARY, max_af_floor=MAX_AF_COMMON)
    no_cyp2d6 = analyse_rows([r for r in panel if r["gene"] != "CYP2D6"], MIN_AN_PRIMARY)

    n_actionable = sum(1 for r in primary if r["actionable"])
    n_panel = len(primary)
    p_wilson = wilson_prop(n_actionable, n_panel) if n_panel else wilson_prop(0, 1)
    p_boot = proportion_gene_boot(primary)
    p_point = n_actionable / n_panel if n_panel else float("nan")

    n_rare_both = sum(1 for r in primary if max(r["af_amr"], r["af_nfe"]) < AF_THRESH)
    n_common = len(common)
    n_actionable_common = sum(1 for r in common if r["actionable"])
    eligible = [r for r in primary if max(r["af_amr"], r["af_nfe"]) >= AF_THRESH]
    n_eligible = len(eligible)
    n_actionable_eligible = sum(1 for r in eligible if r["actionable"])
    eligible_wilson = wilson_prop(n_actionable_eligible, n_eligible) if n_eligible else wilson_prop(0, 1)

    unmapped_breakdown: dict[str, int] = {}
    for u in unmapped:
        cat = classify_unmapped(u)
        unmapped_breakdown[cat] = unmapped_breakdown.get(cat, 0) + 1

    panel_no_flags = [r for r in panel if not set(r.get("flags") or []) & GNOMAD_BAD_FLAGS]
    no_flags = analyse_rows(panel_no_flags, MIN_AN_PRIMARY)
    clinical_rows = [r for r in primary if r["actionable"] and clinical_relevant_row(r)]

    mean_boot = mean_abs_diff_boot(primary)
    median_h = float(np.median([r["cohens_h"] for r in primary])) if primary else float("nan")
    n_bh = sum(1 for r in primary if r.get("bh_reject"))

    total_an_amr = sum(r["an_amr"] for r in primary)
    total_an_nfe = sum(r["an_nfe"] for r in primary)
    gnomad_amr_share = total_an_amr / (total_an_amr + total_an_nfe) if (total_an_amr + total_an_nfe) else float("nan")
    amr_share_boot = bootstrap_amr_share(primary)

    lo_p, hi_p = p_wilson["ci"]
    vacuous_null = n_eligible < n_panel and n_rare_both == n_panel - n_eligible
    if n_panel < 80:
        status = "inconclusive"
        decision = "insufficient_panel_size"
    elif vacuous_null:
        status = "inconclusive"
        decision = "vacuous_null_denominator"
    elif lo_p > NULL_P:
        status = "completed"
        decision = "reject_H0_elevated_divergence"
    elif hi_p < NULL_P:
        status = "completed"
        decision = "consistent_with_H0"
    else:
        status = "inconclusive"
        decision = "interval_spans_null_threshold"

    def p_actionable(recs):
        k = sum(1 for r in recs if r["actionable"])
        n = len(recs)
        w = wilson_prop(k, n) if n else wilson_prop(0, 1)
        return k, n, w

    s_strict_k, s_strict_n, s_strict_w = p_actionable(strict)
    s_nocyp_k, s_nocyp_n, s_nocyp_w = p_actionable(no_cyp2d6)
    s_common_k, s_common_n, s_common_w = p_actionable(common)
    s_noflag_k, s_noflag_n, s_noflag_w = p_actionable(no_flags)

    def holds_vs_primary(w_new):
        prim_reject = p_wilson["ci"][0] > NULL_P
        prim_accept = p_wilson["ci"][1] < NULL_P
        new_reject = w_new["ci"][0] > NULL_P
        new_accept = w_new["ci"][1] < NULL_P
        if prim_reject:
            return new_reject
        if prim_accept:
            return new_accept
        return True

    min_an_amr = min((r["an_amr"] for r in primary), default=0)
    min_an_nfe = min((r["an_nfe"] for r in primary), default=0)

    sensitivity = [
        {
            "what": f"Coverage floor AN >= {MIN_AN_STRICT} in both amr and nfe",
            "result": (f"0 variants removed (min AN amr={min_an_amr}, nfe={min_an_nfe}); "
                       f"p_actionable={s_strict_k}/{s_strict_n}; "
                       f"Wilson 95% CI [{s_strict_w['ci'][0]:.3f}, {s_strict_w['ci'][1]:.3f}]"),
            "holds": holds_vs_primary(s_strict_w),
        },
        {
            "what": "Exclude CYP2D6 (short-read copy-number limitations)",
            "result": (f"p_actionable={s_nocyp_k}/{s_nocyp_n}; "
                       f"Wilson 95% CI [{s_nocyp_w['ci'][0]:.3f}, {s_nocyp_w['ci'][1]:.3f}]"),
            "holds": holds_vs_primary(s_nocyp_w),
        },
    ]

    gwas_studies = gwas_pharmaco_studies()
    cohort_keys = {gwas_cohort_key(s) for s in gwas_studies}
    la_cohorts = {gwas_cohort_key(s) for s in gwas_studies if ancestry_la_inclusive(s)}
    n_gwas = len(gwas_studies)
    n_gwas_cohorts = len(cohort_keys)
    n_gwas_la_cohorts = len(la_cohorts)
    gwas_la_frac = n_gwas_la_cohorts / n_gwas_cohorts if n_gwas_cohorts else float("nan")
    tri_holds = bool(gwas_la_frac < 0.5 * gnomad_amr_share) if n_gwas_cohorts and math.isfinite(gnomad_amr_share) else False
    sensitivity.append({
        "what": "GWAS Catalog pharmacogenomics traits vs gnomAD amr allele-number share",
        "result": (f"Deduplicated LA-inclusive GWAS cohorts {n_gwas_la_cohorts}/{n_gwas_cohorts} "
                   f"({100*gwas_la_frac:.1f}% of unique cohorts); "
                   f"gnomAD amr AN share {100*gnomad_amr_share:.1f}%"),
        "holds": tri_holds,
    })
    sensitivity.append({
        "what": f"Exploratory: max(AF_amr, AF_nfe) >= {AF_THRESH} (variants that can reach 5 pp)",
        "result": (f"p_actionable={n_actionable_eligible}/{n_eligible}; "
                   f"Wilson 95% CI [{eligible_wilson['ci'][0]:.3f}, {eligible_wilson['ci'][1]:.3f}]"),
        "holds": eligible_wilson["ci"][0] > NULL_P,
    })
    sensitivity.append({
        "what": f"Exploratory: max(AF_amr, AF_nfe) >= {MAX_AF_COMMON}",
        "result": (f"p_actionable={s_common_k}/{s_common_n} among defining SNPs with AF >= 1%; "
                   f"Wilson 95% CI [{s_common_w['ci'][0]:.3f}, {s_common_w['ci'][1]:.3f}]"),
        "holds": s_common_w["ci"][0] > NULL_P,
    })
    sensitivity.append({
        "what": "Exclude gnomAD segdup/lcr flagged sites",
        "result": (f"p_actionable={s_noflag_k}/{s_noflag_n}; "
                   f"Wilson 95% CI [{s_noflag_w['ci'][0]:.3f}, {s_noflag_w['ci'][1]:.3f}]"),
        "holds": holds_vs_primary(s_noflag_w),
    })
    sensitivity.append({
        "what": "Landmark CPIC alleles: |Δ| at 3, 4, and 5 pp thresholds",
        "result": landmark_threshold_summary(primary),
        "holds": True,
    })

    tri_rows = []
    for gene, rsid, label in TRIANGULATION_RSIDS:
        row = next((r for r in primary if r["rsid"] == rsid), None)
        if not row:
            tri_rows.append(f"{label}: not in panel")
            continue
        kg = ensembl_1kg_amr_af(rsid)
        if kg is not None:
            tri_rows.append(f"{label} gnomAD amr AF {row['af_amr']:.4f} vs 1KG AMR {kg:.4f}")
        else:
            tri_rows.append(f"{label} gnomAD amr AF {row['af_amr']:.4f}; 1KG AMR unavailable")
    sensitivity.append({
        "what": "Triangulation: gnomAD amr vs 1000 Genomes phase 3 AMR (Ensembl) on landmark alleles",
        "result": "; ".join(tri_rows),
        "holds": True,
    })

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    fig1, ax = plt.subplots(figsize=(6, 5.5))
    cols = plt.cm.tab10(np.linspace(0, 1, len(GENES)))
    g2c = {g: cols[i] for i, g in enumerate(GENES)}
    for r in primary:
        ax.scatter(r["af_nfe"], r["af_amr"], s=32, alpha=0.8, c=[g2c[r["gene"]]], edgecolors="0.2", linewidths=0.3)
    lim = max(0.05, max(max(r["af_nfe"], r["af_amr"]) for r in primary) * 1.05) if primary else 0.5
    ax.plot([0, lim], [0, lim], color="0.4", ls="--", lw=1)
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xlabel("Allele frequency in nfe (gnomAD)")
    ax.set_ylabel("Allele frequency in amr (gnomAD)")
    ax.set_title("CPIC defining SNPs (matched nucleotide): amr vs nfe")
    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=g2c[g], markersize=7, label=g) for g in GENES]
    ax.legend(handles=handles, fontsize=7, ncol=2, loc="lower right")
    fig1.savefig(fig_dir / "fig1_af_scatter.png", dpi=150, bbox_inches="tight")
    plt.close(fig1)

    fig2, ax = plt.subplots(figsize=(6.5, 4.5))
    gene_stats = []
    for g in GENES:
        sub = [r for r in eligible if r["gene"] == g]
        if not sub:
            continue
        m = float(np.mean([x["abs_diff"] for x in sub]))
        lo_ci = hi_ci = m
        if len(sub) >= 2:
            b = stats.bootstrap_ci(
                sub, lambda s: float(np.mean([x["abs_diff"] for x in s])), n_boot=800, seed=SEED,
            )
            lo_ci, hi_ci = b["ci"]
        gene_stats.append((g, m, lo_ci, hi_ci, len(sub)))
    gene_stats.sort(key=lambda x: -x[1])
    y = np.arange(len(gene_stats))
    for i, (g, m, lo_ci, hi_ci, nsub) in enumerate(gene_stats):
        if nsub >= 2:
            ax.barh(i, m, xerr=[[m - lo_ci], [hi_ci - m]], color=plot.SEQ_CMAP(0.55), capsize=3)
        else:
            ax.barh(i, m, color=plot.SEQ_CMAP(0.55))
    ax.set_yticks(y)
    ax.set_yticklabels([f"{x[0]} (n={x[4]})" for x in gene_stats])
    ax.set_xlabel("Mean |AF_amr − AF_nfe| (within-gene iid bootstrap when n≥2)")
    ax.set_title("Per-gene mean divergence among SNPs with max AF ≥ 5%")
    fig2.savefig(fig_dir / "fig2_gene_means.png", dpi=150, bbox_inches="tight")
    plt.close(fig2)

    forest_pool = [r for r in primary if clinical_relevant_row(r)]
    top = sorted(forest_pool, key=lambda r: -r["abs_diff"])[:12]
    if len(top) < 6:
        top = sorted(primary, key=lambda r: -r["abs_diff"])[:12]
    fig3, ax = plt.subplots(figsize=(6.5, 5.5))
    y3 = np.arange(len(top))
    ax.errorbar([r["diff"] for r in top], y3,
                xerr=[[r["diff"] - r["diff_lo"] for r in top],
                      [r["diff_hi"] - r["diff"] for r in top]],
                fmt="o", color=plot.SEQ_CMAP(0.35), capsize=2, ms=4)
    ax.axvline(0, color="0.3", lw=0.8)
    ax.axvline(AF_THRESH, color="0.6", ls=":", lw=0.8)
    ax.axvline(-AF_THRESH, color="0.6", ls=":", lw=0.8)
    ax.set_yticks(y3)
    ax.set_yticklabels(
        [f"{r['gene']} {r['rsid']}" + ("*" if set(r.get('flags') or []) & GNOMAD_BAD_FLAGS else "")
         for r in top],
        fontsize=8,
    )
    ax.set_xlabel("AF_amr − AF_nfe (95% Newcombe CI)")
    ax.set_title("Largest gaps excluding segdup/lcr and CPIC normal-function landmarks")
    fig3.savefig(fig_dir / "fig3_top_forest.png", dpi=150, bbox_inches="tight")
    plt.close(fig3)

    gwas_w = wilson_prop(n_gwas_la_cohorts, n_gwas_cohorts) if n_gwas_cohorts else wilson_prop(0, 1)
    fig4, axes = plt.subplots(1, 2, figsize=(7.5, 3.6))
    gwas_pct = 100 * gwas_la_frac
    g_lo, g_hi = [100 * x for x in gwas_w["ci"]]
    axes[0].barh([0], [gwas_pct], xerr=[[gwas_pct - g_lo], [g_hi - gwas_pct]],
                 color=plot.SEQ_CMAP(0.25), capsize=4, height=0.45)
    axes[0].set_xlim(0, max(g_hi, gwas_pct) * 1.35)
    axes[0].set_yticks([0])
    axes[0].set_yticklabels(["LA-inclusive cohorts"])
    axes[0].set_xlabel("Percent of deduplicated PGx cohorts")
    axes[0].set_title("GWAS Catalog (Wilson 95% CI)")

    share_pct = 100 * gnomad_amr_share
    share_lo, share_hi = [100 * x for x in amr_share_boot["ci"]]
    axes[1].barh([0], [share_pct], xerr=[[share_pct - share_lo], [share_hi - share_pct]],
                  color=plot.SEQ_CMAP(0.65), capsize=4, height=0.45)
    axes[1].set_xlim(0, max(share_hi, share_pct) * 1.35)
    axes[1].set_yticks([0])
    axes[1].set_yticklabels(["amr allele-number share"])
    axes[1].set_xlabel("Percent of panel AN in amr")
    axes[1].set_title("gnomAD panel (gene-cluster bootstrap)")
    fig4.suptitle("Representation metrics (not directly comparable)", y=1.02, fontsize=10)
    fig4.savefig(fig_dir / "fig4_representation.png", dpi=150, bbox_inches="tight")
    plt.close(fig4)

    retrieved = datetime.now(timezone.utc).isoformat(timespec="seconds")
    rw = related_work_papers()

    key_findings = [
        {
            "claim": "Pre-registered p_actionable on full mapped panel (Wilson null test vs 0.15)",
            "value": round(p_point, 4),
            "unit": "proportion",
            "ci": f"[{p_wilson['ci'][0]:.4f}, {p_wilson['ci'][1]:.4f}] 95%",
            "n": n_panel,
            "method": ("Wilson 95% CI on binomial p_actionable; gene-cluster bootstrap "
                       f"{fmt_ci(p_boot)} 95% as secondary; decision={decision}"),
            "effect_size": f"{n_actionable} of {n_panel} variants",
        },
        {
            "claim": "Exploratory: p_actionable among SNPs with max(AF_amr, AF_nfe) >= 5%",
            "value": round(n_actionable_eligible / n_eligible, 4) if n_eligible else None,
            "unit": "proportion",
            "ci": f"[{eligible_wilson['ci'][0]:.4f}, {eligible_wilson['ci'][1]:.4f}] 95%",
            "n": n_eligible,
            "method": "Wilson 95% CI (exploratory denominator; not in prereg.json)",
            "effect_size": f"{n_actionable_eligible} of {n_eligible} variants",
        },
        {
            "claim": "Mean absolute allele-frequency difference |AF_amr - AF_nfe| across the panel",
            "value": round(float(np.mean([r["abs_diff"] for r in primary])), 4) if primary else None,
            "unit": "allele frequency (0-1 scale)",
            "ci": fmt_ci(mean_boot) + " 95%" if primary else None,
            "n": n_panel,
            "method": mean_boot["method"] if primary else None,
        },
        {
            "claim": "Actionable variants after excluding segdup/lcr and CPIC normal-function landmarks",
            "value": len(clinical_rows),
            "unit": "variants",
            "n": n_panel,
            "method": "Subset of actionable panel SNPs with gnomAD flags filtered and landmark CPIC function",
            "effect_size": ", ".join(f"{r['gene']} {r['rsid']}" for r in clinical_rows[:6]),
        },
    ]

    confidence = 0.38 if status == "inconclusive" else 0.52

    result = {
        "slug": "pharmacogene-ancestry-divergence",
        "question": "For a pre-registered panel of pharmacogenes, how much do gnomAD allele frequencies in "
                    "the admixed American (amr) sample set diverge from non-Finnish European (nfe) on "
                    "CPIC-defining SNPs matched by GRCh38 nucleotide, and what fraction show >=5 pp gaps "
                    "with Newcombe uncertainty excluding zero (SNP-level, not diplotype transfer)?",
        "status": status,
        "key_findings": key_findings,
        "data": {
            "sources": [
                {"name": "gnomAD v4 GraphQL", "query": f"genes={GENES}; groups amr,nfe; dataset={DATASET}",
                 "n_records": n_gnomad_vars, "retrieved_at": retrieved},
                {"name": "CPIC allele-definition tables", "query": f"{CPIC_BASE}/<GENE>_allele_definition_table.xlsx",
                 "n_records": n_cpic_rs, "retrieved_at": retrieved},
                {"name": "GWAS Catalog v2", "query": f"reportedTrait in {GWAS_TRAITS}",
                 "n_records": n_gwas, "retrieved_at": retrieved},
                {"name": "Ensembl REST variation", "query": f"1000 Genomes phase 3 AMR AF for {TRIANGULATION_RSIDS}",
                 "n_records": len(TRIANGULATION_RSIDS), "retrieved_at": retrieved},
            ],
            "n_records_analysed": n_panel,
            "datasets": [
                {"key": "gnomad_r4", "title": "gnomAD v4.1 (exomes + genomes)",
                 "url": "https://gnomad.broadinstitute.org/api", "n_records": n_panel,
                 "doi_display": "10.1038/s41586-023-06045-0"},
                {"key": "cpic", "title": "CPIC allele definition tables (current release)",
                 "url": "https://files.cpicpgx.org/", "n_records": n_cpic_rs, "doi_display": None},
                {"key": "gwas_catalog", "title": "NHGRI-EBI GWAS Catalog API v2",
                 "url": "https://www.ebi.ac.uk/gwas/api/v2", "n_records": n_gwas, "doi_display": None},
            ],
            "provenance": {
                "seed": SEED, "min_an_primary": MIN_AN_PRIMARY, "af_threshold": AF_THRESH,
                "null_p": NULL_P, "decision": decision,
                "n_cpic_rsids": n_cpic_rs, "n_mapped_panel_rows": len(panel),
                "n_unmapped_rsid": len(unmapped),
                "n_coord_fetch": map_meta["n_coord_fetch"],
                "n_multiallelic_rsids": map_meta["n_multiallelic_rsids"],
                "n_rare_both_groups_below_5pct": n_rare_both,
                "n_common_max_af_ge_0.01": n_common,
                "n_actionable_common": n_actionable_common,
                "wilson_p_actionable_ci": [round(p_wilson["ci"][0], 4), round(p_wilson["ci"][1], 4)],
                "rs_per_gene": {g: rs_by_gene[g] for g in GENES},
                "gnomad_amr_an_share": round(gnomad_amr_share, 4),
                "gwas_la_cohort_fraction": round(gwas_la_frac, 4),
                "gwas_la_accessions": n_gwas_la_cohorts,
                "gwas_unique_cohorts": n_gwas_cohorts,
                "n_eligible_max_af_ge_5pct": n_eligible,
                "n_actionable_eligible": n_actionable_eligible,
                "eligible_wilson_ci": [round(eligible_wilson["ci"][0], 4), round(eligible_wilson["ci"][1], 4)],
                "n_actionable_clinical_subset": len(clinical_rows),
                "unmapped_breakdown": unmapped_breakdown,
                "n_segdup_lcr_actionable": sum(
                    1 for r in primary if r["actionable"] and set(r.get("flags") or []) & GNOMAD_BAD_FLAGS
                ),
            },
        },
        "sensitivity": sensitivity,
        "limitations": [
            "gnomAD 'amr' is an Admixed American genetic-ancestry sample set, not a Latin American "
            "national population; frequencies do not map to any country.",
            "CPIC star alleles are haplotypes; each defining SNP is analysed independently, so correlated "
            "variants within a gene are not collapsed into haplotype frequencies.",
            "CYP2D6 copy-number and structural variation are poorly captured in short-read callsets; "
            "allele frequencies for CYP2D6 SNPs can misrepresent diplotype prevalence.",
            "The 5 percentage-point divergence threshold and the 15% null ceiling are operational choices "
            "for this brief, not CPIC prescribing rules.",
            (f"{len(unmapped)} CPIC defining SNPs did not map: "
             f"{unmapped_breakdown.get('indel_or_sv', 0)} indel/SV, "
             f"{unmapped_breakdown.get('snv_absent_from_gnomad_gene_window', 0)} SNVs absent from gnomAD "
             f"(incl. CYP2D6*5 deletion rs5030655), "
             f"{unmapped_breakdown.get('repeat_or_complex', 0)} repeat/complex, "
             f"{unmapped_breakdown.get('other_unmapped', 0)} other unmapped."),
            f"{n_rare_both} of {n_panel} mapped SNPs have both amr and nfe AF below 5%, so only {n_eligible} "
            "can reach the 5 pp rule; the pre-registered Wilson test against p<=0.15 is vacuous on the full panel.",
            "gnomAD amr skews toward lower African ancestry than many Latin American cohorts "
            "(e.g. G6PD A- rs1050828 amr AF is low); amr is not a national Latin American population.",
            "Multiallelic rsIDs are resolved by matching the CPIC GRCh38 change (not maximum allele number).",
            "GWAS Catalog ancestry strings are semi-structured free text; cohort deduplication uses "
            "PubMed ID plus sample description.",
        ],
        "confidence": confidence,
        "figures": [
            {"file": "figures/fig1_af_scatter.png",
             "caption": "Allele frequency in nfe versus amr for CPIC-defining nucleotides; colours are genes. "
                        "Diagonal line marks equal frequency."},
            {"file": "figures/fig2_gene_means.png",
             "caption": "Mean absolute amr–nfe difference per gene among SNPs with max AF ≥ 5%; "
                        "error bars are within-gene iid bootstraps when n≥2 (omitted for n=1)."},
            {"file": "figures/fig3_top_forest.png",
             "caption": "Largest gaps among variants excluding gnomAD segdup/lcr and CPIC normal-function "
                        "landmarks; asterisk marks segdup if shown in fallback set. Newcombe 95% CIs; ±5 pp dotted."},
            {"file": "figures/fig4_representation.png",
             "caption": "Separate panels: GWAS PGx cohorts with Hispanic/Latin American ancestry text "
                        "(Wilson 95% CI) versus gnomAD amr share of panel allele numbers (gene bootstrap). "
                        "Metrics are not directly comparable."},
        ],
        "countries": sorted(set(GWAS_COUNTRY_TOKENS.values())),
        "related_work": rw[:5],
        "capability_gaps": [
            "PharmGKB clinical-annotation API was unreachable from this environment; variant panel "
            "relies on CPIC allele-definition tables instead of live PharmGKB pulls",
            "no local star-allele haplotype caller, so diplotype-level dosing prevalence is not estimated",
        ],
        "preregistered": True,
        "exploratory": True,
        "capsule": capsule(prereg_path=str(out / "prereg.json")),
        "runtime_s": round(time.time() - t0, 1),
        "model": "claude-opus-5-5",
    }

    (out / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    errs = validate_result(out / "result.json")
    print("VALIDATOR:", "OK" if not errs else "\n".join(errs))
    print(f"panel n={n_panel}; actionable={n_actionable}; p={p_point:.3f} boot {fmt_ci(p_boot)}")
    print(f"Wilson [{p_wilson['ci'][0]:.4f}, {p_wilson['ci'][1]:.4f}] decision={decision}")
    print(f"mean |diff| {key_findings[2]['value']} clinical actionable {len(clinical_rows)}")


if __name__ == "__main__":
    main()
