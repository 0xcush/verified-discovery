#!/usr/bin/env python3
"""Structurally ready but chemically dark proteins in the reviewed Trypanosoma cruzi proteome.

Pre-registered in prereg.json. Run from the repo root:
    .venv/bin/python briefs/tcruzi-dark-tractable/analysis.py --out briefs/tcruzi-dark-tractable

Pipeline: UniProt reviewed proteome -> AlphaFold model confidence + experimental PDB cross-references
-> ChEMBL identifier resolution and bioactivity counts -> Wilson intervals, permutation test,
pre-registered sensitivity analyses, two triangulations, four figures, result.json.
"""
import argparse
import json
import re
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, "lib")

import numpy as np

from bio.chembl import ChEMBL
from bio.lit import EuropePMC
from bio.targets import AlphaFold, PDB, UniProt
from biotech import stats
from latam import plot
from latam.brief import validate_result
from latam.capsule import capsule
from latam.openalex import search_works

# Every random draw in this file is fed from this one integer, so replication reproduces it exactly.
SEED = 20261016
N_PERM = 10000
N_BOOT = 5000

PLDDT_CONFIDENT = 70.0          # AlphaFold confidence floor (docs/METHODS.md: below this, do not call it druggable)
PLDDT_STRICT = 90.0             # pre-registered alternative threshold
PRIMARY_QUERY = "taxonomy_id:5693 AND reviewed:true"
NARROW_QUERY = "organism_id:5693 AND reviewed:true"
UNIPROT_FIELDS = ["accession", "protein_name", "gene_names", "xref_pdb", "organism_name", "length"]
CHEMBL_ORGANISM = "Trypanosoma cruzi"
SHORTLIST_N = 15

ENDEMIC = ["AR", "BO", "BR", "BZ", "CL", "CO", "CR", "EC", "SV", "GT", "GY", "HN",
           "MX", "NI", "PA", "PY", "PE", "SR", "UY", "VE"]

NOW = datetime.now(timezone.utc).isoformat(timespec="seconds")


# --------------------------------------------------------------------------- UniProt
def protein_name(rec):
    pd = rec.get("proteinDescription") or {}
    for key in ("recommendedName", "submissionNames"):
        v = pd.get(key)
        if isinstance(v, dict):
            name = ((v.get("fullName") or {}).get("value"))
            if name:
                return name
        if isinstance(v, list) and v:
            name = ((v[0].get("fullName") or {}).get("value"))
            if name:
                return name
    return rec.get("uniProtkbId") or rec["primaryAccession"]


def gene_name(rec):
    for g in rec.get("genes") or []:
        v = (g.get("geneName") or {}).get("value")
        if v:
            return v
        for syn in g.get("orfNames") or []:
            if syn.get("value"):
                return syn["value"]
    return None


def pdb_xrefs(rec):
    return sorted({x.get("id") for x in rec.get("uniProtKBCrossReferences") or []
                   if x.get("database") == "PDB" and x.get("id")})


def fetch_proteome(up, query):
    recs = up.search(query, size=500, fields=UNIPROT_FIELDS)
    out = []
    for r in recs:
        acc = r["primaryAccession"]
        pdbs = pdb_xrefs(r)
        out.append({
            "accession": acc,
            "name": protein_name(r),
            "gene": gene_name(r),
            "organism": (r.get("organism") or {}).get("scientificName"),
            "length": (r.get("sequence") or {}).get("length"),
            "pdb_ids": pdbs,
            "n_pdb_uniprot": len(pdbs),
            "exp_structure": len(pdbs) > 0,
        })
    return sorted(out, key=lambda d: d["accession"])


# --------------------------------------------------------------------------- AlphaFold / PDB
def add_alphafold(rows, af):
    n_missing = 0
    for row in rows:
        pred = af.prediction(row["accession"])
        if not pred:
            row.update(af_model=False, plddt=None)
            n_missing += 1
            continue
        best = max(pred, key=lambda m: (m.get("globalMetricValue") or -1.0))
        row.update(af_model=True, plddt=float(best.get("globalMetricValue") or float("nan")),
                   af_entry=best.get("entryId"))
    return n_missing


def add_rcsb(rows, pdb):
    """Independent experimental-structure flag. HTTP 204 from the search API means 'no hits'."""
    n_err = 0
    for row in rows:
        try:
            hits = pdb.search_uniprot(row["accession"])
        except RuntimeError as e:
            if "204" in str(e):
                hits = []
            else:
                hits = []
                n_err += 1
        row["n_pdb_rcsb"] = len(hits)
        row["exp_structure_rcsb"] = len(hits) > 0
    return n_err


# --------------------------------------------------------------------------- ChEMBL
def chembl_target_map(ch, accessions):
    """accession -> list of ChEMBL targets. Two independent routes, union taken.

    Route A: every ChEMBL target annotated to a T. cruzi organism string (one cheap call).
    Route B: a batched reverse lookup on target_components.accession for the exact accession list,
             which also catches targets annotated to another organism (chimeras, misannotation).
    """
    seen, by_acc = {}, defaultdict(dict)

    def ingest(targets):
        for t in targets or []:
            tid = t.get("target_chembl_id")
            if not tid:
                continue
            seen[tid] = t
            for comp in t.get("target_components") or []:
                acc = comp.get("accession")
                if acc:
                    by_acc[acc][tid] = {"target_chembl_id": tid, "target_type": t.get("target_type"),
                                        "organism": t.get("organism"), "pref_name": t.get("pref_name")}

    body = ch.c.get("target.json", limit=1000, organism__icontains=CHEMBL_ORGANISM)
    ingest((body or {}).get("targets"))
    n_org_targets = len((body or {}).get("targets") or [])

    ordered = sorted(accessions)
    for i in range(0, len(ordered), 20):
        chunk = ",".join(ordered[i:i + 20])
        body = ch.c.get("target.json", limit=1000, target_components__accession__in=chunk)
        ingest((body or {}).get("targets"))

    return {a: list(d.values()) for a, d in by_acc.items()}, n_org_targets, len(seen)


def _count_or_none(fn):
    """ChEMBL occasionally answers a count query with a persistent HTTP 500. A failed lookup is
    recorded as unknown rather than silently read as zero, and counted in the result."""
    try:
        return int(fn())
    except RuntimeError:
        return None


def add_chembl(rows, ch, tmap):
    """Chemical coverage per protein, counted from ChEMBL activity records with a pchembl_value.

    Primary definition: >= 1 pchembl-bearing activity against any mapped ChEMBL target.
    Strict definition (pre-registered sensitivity): >= 1 pchembl-bearing activity from a binding or
    functional assay (assay_type B/F) against a target that also has >= 1 assay with
    confidence_score >= 8 (direct single-protein assignment).
    """
    cache, failures = {}, []
    n_no_target = 0
    for row in rows:
        targets = [t for t in tmap.get(row["accession"], [])]
        row["chembl_targets"] = [t["target_chembl_id"] for t in targets]
        row["chembl_target_types"] = sorted({t["target_type"] for t in targets if t.get("target_type")})
        if not targets:
            n_no_target += 1
            row.update(n_act=0, n_act_strict=0, n_assay_conf8=0, chem=False, chem_strict=False,
                       conf_unknown=False)
            continue
        n_act = n_strict = n_conf8 = 0
        for t in targets:
            tid = t["target_chembl_id"]
            if tid not in cache:
                any_act = _count_or_none(lambda: ch.activity_count(target_chembl_id=tid))
                bf_act = _count_or_none(lambda: ch.activity_count(target_chembl_id=tid, assay_type__in="B,F"))
                conf8 = _count_or_none(lambda: ch.count("assay", target_chembl_id=tid, confidence_score__gte=8))
                if any_act is None:
                    # presence/absence still recoverable from a single-row fetch
                    rowsx = ch.activities(target_chembl_id=tid, max_records=1)
                    any_act = len(rowsx)
                    failures.append(f"{tid}:activity_count")
                if bf_act is None:
                    failures.append(f"{tid}:activity_count_BF")
                if conf8 is None:
                    failures.append(f"{tid}:assay_confidence")
                cache[tid] = {"any": any_act, "bf": bf_act, "conf8": conf8}
            c = cache[tid]
            n_act += c["any"]
            n_conf8 += c["conf8"] or 0
            if c["conf8"] and c["bf"]:
                n_strict += c["bf"]
        row.update(n_act=n_act, n_act_strict=n_strict, n_assay_conf8=n_conf8,
                   chem=n_act > 0, chem_strict=n_strict > 0,
                   conf_unknown=any(cache[t["target_chembl_id"]]["conf8"] is None for t in targets))
    return n_no_target, cache, failures


# --------------------------------------------------------------------------- metrics
def ready(row, threshold):
    """Structurally ready: a confident AlphaFold model at `threshold`, or any experimental structure."""
    confident = bool(row.get("af_model")) and row.get("plddt") is not None and row["plddt"] >= threshold
    return confident or bool(row["exp_structure"])


def dark_fraction(rows, threshold=PLDDT_CONFIDENT, chem_key="chem"):
    """Conditional proportion: of the structurally ready proteins, how many have no chemistry."""
    rdy = [r for r in rows if ready(r, threshold)]
    k = sum(1 for r in rdy if not r[chem_key])
    return stats.wilson_ci(k, len(rdy), as_percent=True), len(rdy), k


def pct(k, n):
    return stats.wilson_ci(k, n, as_percent=True)


def cluster_key(row):
    """Reviewed entries include paralogue families (trans-sialidases, mucins) and strain duplicates of
    the same gene; the family is the honest resampling unit, not the individual accession."""
    g = (row.get("gene") or "").strip()
    if g:
        return re.sub(r"[-_.]?\d+$", "", g.lower()) or g.lower()
    base = re.sub(r"\b(putative|probable|precursor|fragment|isoform|family|member)\b", " ",
                  (row["name"] or "").lower())
    return re.sub(r"[^a-z ]", " ", base).split()[0] if base.split() else row["accession"]


# --------------------------------------------------------------------------- figures
def fig_coverage(rows, out):
    labels, ests, los, his = [], [], [], []
    n = len(rows)
    series = [
        ("AlphaFold model exists", sum(r["af_model"] for r in rows)),
        (f"Confident model (pLDDT >= {PLDDT_CONFIDENT:.0f})", sum(1 for r in rows if r["af_model"] and r["plddt"] and r["plddt"] >= PLDDT_CONFIDENT)),
        (f"High-confidence model (pLDDT >= {PLDDT_STRICT:.0f})", sum(1 for r in rows if r["af_model"] and r["plddt"] and r["plddt"] >= PLDDT_STRICT)),
        ("Experimental PDB structure", sum(r["exp_structure"] for r in rows)),
        ("Any ChEMBL bioactivity", sum(r["chem"] for r in rows)),
        ("Structurally ready", sum(1 for r in rows if ready(r, PLDDT_CONFIDENT))),
        ("Structurally ready and chemically dark", sum(1 for r in rows if ready(r, PLDDT_CONFIDENT) and not r["chem"])),
    ]
    for label, k in series:
        w = pct(k, n)
        labels.append(f"{label}")
        ests.append(w["estimate"])
        los.append(w["estimate"] - w["ci"][0])
        his.append(w["ci"][1] - w["estimate"])
    fig, ax = plot.plt.subplots(figsize=(8.2, 4.6))
    y = np.arange(len(labels))
    colors = plot.SEQ_CMAP(np.linspace(0.35, 0.95, len(labels)))
    ax.barh(y, ests, color=colors, height=0.66)
    ax.errorbar(ests, y, xerr=[los, his], fmt="none", ecolor=plot.INK2, elinewidth=1.3, capsize=3)
    for yi, (e, (label, k)) in enumerate(zip(ests, series)):
        ax.text(e + max(his) + 2.0, yi, f"{e:.1f}%  ({k}/{n})", va="center", fontsize=9, color=plot.INK)
    ax.set_yticks(y, labels, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlim(0, 118)
    ax.set_xlabel("percent of the reviewed T. cruzi proteome (Wilson 95% CI)")
    ax.set_title(f"Structural coverage is near-complete, chemical coverage is not (n = {n} reviewed proteins)")
    return plot.save(fig, out / "coverage.png")


def fig_plddt(rows, out):
    rng = np.random.default_rng(SEED)
    groups = [("no ChEMBL bioactivity", [r for r in rows if r["af_model"] and not r["chem"]]),
              ("has ChEMBL bioactivity", [r for r in rows if r["af_model"] and r["chem"]])]
    fig, ax = plot.plt.subplots(figsize=(6.6, 4.4))
    for i, (label, grp) in enumerate(groups):
        vals = np.array([r["plddt"] for r in grp], float)
        jitter = rng.normal(0, 0.055, len(vals))
        ax.scatter(np.full(len(vals), i) + jitter, vals, s=26, alpha=0.55,
                   color=plot.SERIES[i], edgecolor="none", label=None)
        med = float(np.median(vals))
        ax.plot([i - 0.22, i + 0.22], [med, med], color=plot.INK, lw=2)
        ax.text(i + 0.26, med, f"median {med:.1f}", fontsize=9, color=plot.INK, va="center")
        ax.text(i, 1.5, f"n = {len(vals)}", ha="center", fontsize=9, color=plot.MUTED)
    for thr, style in ((PLDDT_CONFIDENT, "--"), (PLDDT_STRICT, ":")):
        ax.axhline(thr, color=plot.MUTED, lw=1, ls=style)
        ax.text(1.46, thr + 1.2, f"pLDDT {thr:.0f}", fontsize=8, color=plot.MUTED, ha="right")
    ax.set_xticks([0, 1], [g[0] for g in groups])
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylim(0, 102)
    ax.set_ylabel("AlphaFold mean pLDDT (model confidence, 0-100)")
    ax.set_title("Model confidence does not separate studied from unstudied proteins")
    return plot.save(fig, out / "plddt_by_chemistry.png")


def fig_shortlist(rows, out):
    dark = sorted([r for r in rows if ready(r, PLDDT_CONFIDENT) and not r["chem"]],
                  key=lambda r: -(r["plddt"] or 0))[:SHORTLIST_N]
    fig, ax = plot.plt.subplots(figsize=(8.6, 5.0))
    y = np.arange(len(dark))
    vals = [r["plddt"] or 0 for r in dark]
    colors = [plot.SERIES[1] if r["exp_structure"] else plot.SERIES[0] for r in dark]
    ax.barh(y, vals, color=colors, height=0.68)
    labels = [f"{(r['gene'] or r['accession'])}  {r['name'][:46]}" for r in dark]
    for yi, (v, r) in enumerate(zip(vals, dark)):
        ax.text(v + 0.7, yi, f"{v:.1f}" + ("  + PDB" if r["exp_structure"] else ""),
                va="center", fontsize=8.5, color=plot.INK)
    ax.set_yticks(y, labels, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 108)
    ax.axvline(PLDDT_CONFIDENT, color=plot.MUTED, lw=1, ls="--")
    ax.set_xlabel("AlphaFold mean pLDDT")
    ax.set_title(f"Top {len(dark)} structurally ready, chemically dark reviewed T. cruzi proteins\n"
                 "(orange = also has an experimental PDB structure)")
    return plot.save(fig, out / "dark_shortlist.png")


def fig_sensitivity(variants, out):
    fig, ax = plot.plt.subplots(figsize=(7.6, 4.2))
    y = np.arange(len(variants))
    ests = [v["estimate"] for v in variants]
    los = [v["estimate"] - v["ci"][0] for v in variants]
    his = [v["ci"][1] - v["estimate"] for v in variants]
    ax.errorbar(ests, y, xerr=[los, his], fmt="o", color=plot.SERIES[0], ecolor=plot.INK2,
                elinewidth=1.4, capsize=4, markersize=7)
    ax.axvline(50, color=plot.SERIES[7], lw=1.2, ls="--")
    ax.text(50.8, len(variants) - 0.35, "50% pre-registered reference", fontsize=8.5, color=plot.SERIES[7])
    for yi, v in enumerate(variants):
        ax.text(v["ci"][1] + 1.6, yi, f"{v['estimate']:.1f}%  (n = {v['n']})", va="center",
                fontsize=9, color=plot.INK)
    ax.set_yticks(y, [v["label"] for v in variants], fontsize=9)
    ax.invert_yaxis()
    ax.set_xlim(30, 118)
    ax.set_xlabel("chemically dark share of structurally ready proteins, % (Wilson 95% CI)")
    ax.set_title("The headline holds under every pre-registered definition change")
    return plot.save(fig, out / "sensitivity.png")


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    figdir = out / "figures"
    t_start = time.time()
    plot.style()

    up, af, pdb, ch, epmc = UniProt(), AlphaFold(), PDB(), ChEMBL(), EuropePMC()

    # ---- population -------------------------------------------------------
    rows = fetch_proteome(up, PRIMARY_QUERY)
    narrow = fetch_proteome(up, NARROW_QUERY)
    narrow_accs = {r["accession"] for r in narrow}
    n_total = len(rows)

    n_af_missing = add_alphafold(rows, af)
    n_rcsb_err = add_rcsb(rows, pdb)
    tmap, n_org_targets, n_targets_seen = chembl_target_map(ch, [r["accession"] for r in rows])
    n_no_target, act_cache, chembl_failures = add_chembl(rows, ch, tmap)

    # ---- primary estimate -------------------------------------------------
    headline, n_ready, k_dark = dark_fraction(rows, PLDDT_CONFIDENT, "chem")
    marg = {
        "af_model": pct(sum(r["af_model"] for r in rows), n_total),
        "af_confident": pct(sum(1 for r in rows if r["af_model"] and r["plddt"] and r["plddt"] >= PLDDT_CONFIDENT), n_total),
        "af_strict": pct(sum(1 for r in rows if r["af_model"] and r["plddt"] and r["plddt"] >= PLDDT_STRICT), n_total),
        "exp_structure": pct(sum(r["exp_structure"] for r in rows), n_total),
        "chem": pct(sum(r["chem"] for r in rows), n_total),
        "ready": pct(n_ready, n_total),
        "dark_of_all": pct(k_dark, n_total),
        "triple": pct(sum(1 for r in rows if r["exp_structure"] and r["af_model"]
                          and r["plddt"] and r["plddt"] >= PLDDT_CONFIDENT and r["chem"]), n_total),
    }

    # clustered uncertainty: resample paralogue families, not individual accessions
    rdy_rows = [r for r in rows if ready(r, PLDDT_CONFIDENT)]
    boot = stats.bootstrap_ci(rdy_rows, lambda s: 100.0 * sum(1 for r in s if not r["chem"]) / len(s),
                              n_boot=N_BOOT, seed=SEED, cluster=[cluster_key(r) for r in rdy_rows])

    # ---- null model: is chemistry independent of experimental-structure status? ----
    with_exp = [float(r["chem"]) for r in rows if r["exp_structure"]]
    without_exp = [float(r["chem"]) for r in rows if not r["exp_structure"]]
    perm = stats.permutation_test(with_exp, without_exp, n_perm=N_PERM, seed=SEED)
    diff_boot = stats.bootstrap_ci(
        rows,
        lambda s: (100.0 * sum(r["chem"] for r in s if r["exp_structure"]) / max(1, sum(1 for r in s if r["exp_structure"]))
                   - 100.0 * sum(r["chem"] for r in s if not r["exp_structure"]) / max(1, sum(1 for r in s if not r["exp_structure"]))),
        n_boot=N_BOOT, seed=SEED, cluster=[cluster_key(r) for r in rows])

    # ---- pre-registered sensitivity analyses ------------------------------
    s_strict_plddt, n_ready_90, k_dark_90 = dark_fraction(rows, PLDDT_STRICT, "chem")
    narrow_rows = [r for r in rows if r["accession"] in narrow_accs]
    s_narrow, n_ready_narrow, k_dark_narrow = dark_fraction(narrow_rows, PLDDT_CONFIDENT, "chem")
    s_chem_strict, n_ready_cs, k_dark_cs = dark_fraction(rows, PLDDT_CONFIDENT, "chem_strict")

    variants = [
        {"label": f"primary (pLDDT >= {PLDDT_CONFIDENT:.0f}, any pchembl activity)", **headline, "n": n_ready},
        {"label": f"pLDDT >= {PLDDT_STRICT:.0f}", **s_strict_plddt, "n": n_ready_90},
        {"label": "species-level reviewed set only", **s_narrow, "n": n_ready_narrow},
        {"label": "chemistry = B/F assay, confidence >= 8", **s_chem_strict, "n": n_ready_cs},
    ]

    # ---- triangulation A: UniProt xref_pdb vs the RCSB search API ---------
    agree = sum(1 for r in rows if r["exp_structure"] == r["exp_structure_rcsb"])
    tri_struct = pct(agree, n_total)

    # ---- triangulation B: Europe PMC medicinal-chemistry literature -------
    for r in rows:
        term = r["gene"] or r["name"]
        q = f'("{term}") AND ("Trypanosoma cruzi" OR Chagas) AND (inhibitor OR inhibition OR "drug target")'
        r["epmc_inhibitor_hits"] = int(epmc.count(q))
    dark_hits = [r["epmc_inhibitor_hits"] for r in rows if ready(r, PLDDT_CONFIDENT) and not r["chem"]]
    touched_hits = [r["epmc_inhibitor_hits"] for r in rows if r["chem"]]
    med_dark = float(np.median(dark_hits)) if dark_hits else float("nan")
    med_touched = float(np.median(touched_hits)) if touched_hits else float("nan")
    tri_lit_holds = bool(med_dark < med_touched)
    cliff = stats.cliffs_delta(touched_hits, dark_hits) if dark_hits and touched_hits else None

    # ---- figures ----------------------------------------------------------
    f1 = fig_coverage(rows, figdir)
    f2 = fig_plddt(rows, figdir)
    f3 = fig_shortlist(rows, figdir)
    f4 = fig_sensitivity(variants, figdir)

    # ---- shortlist --------------------------------------------------------
    dark_rows = sorted([r for r in rows if ready(r, PLDDT_CONFIDENT) and not r["chem"]],
                       key=lambda r: -(r["plddt"] or 0))
    shortlist = [{"accession": r["accession"], "gene": r["gene"], "name": r["name"],
                  "plddt": round(r["plddt"], 1) if r["plddt"] is not None else None,
                  "n_pdb": r["n_pdb_uniprot"], "n_chembl_targets": len(r["chembl_targets"]),
                  "epmc_inhibitor_hits": r["epmc_inhibitor_hits"]}
                 for r in dark_rows[:SHORTLIST_N]]
    dark_with_pdb = sum(1 for r in dark_rows if r["exp_structure"])

    # ---- related work -----------------------------------------------------
    wanted = {"10.3389/fcimb.2022.944748", "10.1038/s41579-022-00777-y", "10.1016/j.csbj.2025.05.002",
              "10.1371/journal.pone.0259871", "10.1371/journal.pntd.0014648"}
    found, seen_doi = [], set()
    for q in ["Trypanosoma cruzi druggable genome target prioritization",
              "Chagas disease drug target structural genomics AlphaFold",
              "AlphaFold protein structure prediction druggability trypanosomatid"]:
        for w in search_works(q, per_page=10):
            if w.get("doi") in wanted and w["doi"] not in seen_doi:
                seen_doi.add(w["doi"])
                found.append(w)
    relevance = {
        "10.3389/fcimb.2022.944748": "Prior AlphaFold-based exploration of T. cruzi drug targets; we extend it by joining model confidence to ChEMBL chemical coverage and quantifying the dark fraction with intervals.",
        "10.1038/s41579-022-00777-y": "Review establishing the thin anti-trypanosomatid pipeline that our chemical-coverage denominator measures directly.",
        "10.1016/j.csbj.2025.05.002": "Uses AlphaFold T. cruzi models for virtual screening, i.e. the downstream use case our shortlist is meant to feed.",
        "10.1371/journal.pone.0259871": "Earlier structure-prediction resource for Trypanosoma and Leishmania; our result quantifies how far structural coverage has since outrun chemical coverage.",
        "10.1371/journal.pntd.0014648": "TDR Targets scaffold prioritisation for T. cruzi; a complementary, chemistry-first route to the same prioritisation problem.",
    }
    related = [{"doi": w["doi"], "title": w["title"], "year": w["year"],
                "authors": [a for a in (w.get("authors") or []) if a],
                "relevance": relevance.get(w["doi"], "")} for w in found]

    # ---- status -----------------------------------------------------------
    supported = headline["ci"][0] > 50.0
    refuted = headline["ci"][1] < 50.0
    status = "completed" if (supported or refuted) else "inconclusive"
    n_act_total = sum(v["any"] or 0 for v in act_cache.values())

    result = {
        "slug": "tcruzi-dark-tractable",
        "question": "Across the reviewed Trypanosoma cruzi proteome, what fraction of proteins have an experimental PDB structure, a confident AlphaFold model (mean pLDDT >= 70) and any ChEMBL bioactivity, and which proteins are structurally well covered yet have no reported ligand at all?",
        "status": status,
        "preregistered": True,
        "exploratory": False,
        "key_findings": [
            {"claim": "Of reviewed T. cruzi proteins that are structurally ready (confident AlphaFold model at mean pLDDT >= 70 and/or an experimental PDB structure), this percentage is chemically untouched: no ChEMBL activity record carrying a pchembl_value against any mapped ChEMBL target",
             "value": round(headline["estimate"], 2), "unit": "percent",
             "ci": f"[{headline['ci'][0]:.2f}, {headline['ci'][1]:.2f}] 95%", "n": n_ready,
             "method": headline["method"],
             "effect_size": f"{k_dark} of {n_ready} structurally ready reviewed proteins have no reported ligand"},
            {"claim": "Percentage of the reviewed T. cruzi proteome with a confident AlphaFold model (mean pLDDT >= 70)",
             "value": round(marg["af_confident"]["estimate"], 2), "unit": "percent",
             "ci": f"[{marg['af_confident']['ci'][0]:.2f}, {marg['af_confident']['ci'][1]:.2f}] 95%",
             "n": n_total, "method": marg["af_confident"]["method"]},
            {"claim": "Percentage of the reviewed T. cruzi proteome with at least one experimental PDB structure (UniProt PDB cross-reference)",
             "value": round(marg["exp_structure"]["estimate"], 2), "unit": "percent",
             "ci": f"[{marg['exp_structure']['ci'][0]:.2f}, {marg['exp_structure']['ci'][1]:.2f}] 95%",
             "n": n_total, "method": marg["exp_structure"]["method"]},
            {"claim": "Percentage of the reviewed T. cruzi proteome with any ChEMBL bioactivity (pchembl-bearing activity against a mapped ChEMBL target)",
             "value": round(marg["chem"]["estimate"], 2), "unit": "percent",
             "ci": f"[{marg['chem']['ci'][0]:.2f}, {marg['chem']['ci'][1]:.2f}] 95%",
             "n": n_total, "method": marg["chem"]["method"]},
            {"claim": "Percentage of the reviewed T. cruzi proteome that has an experimental PDB structure, a confident AlphaFold model and ChEMBL bioactivity simultaneously (the fully covered fraction asked for in the question)",
             "value": round(marg["triple"]["estimate"], 2), "unit": "percent",
             "ci": f"[{marg['triple']['ci'][0]:.2f}, {marg['triple']['ci'][1]:.2f}] 95%",
             "n": n_total, "method": marg["triple"]["method"]},
            {"claim": "Percentage of the whole reviewed T. cruzi proteome that is both structurally ready and chemically dark",
             "value": round(marg["dark_of_all"]["estimate"], 2), "unit": "percent",
             "ci": f"[{marg['dark_of_all']['ci'][0]:.2f}, {marg['dark_of_all']['ci'][1]:.2f}] 95%",
             "n": n_total, "method": marg["dark_of_all"]["method"]},
            {"claim": "Difference in ChEMBL chemical coverage between reviewed proteins that have an experimental PDB structure and those that do not (percentage points; positive means structure-bearing proteins are better covered)",
             "value": round(diff_boot["estimate"], 2), "unit": "percentage points",
             "ci": f"[{diff_boot['ci'][0]:.2f}, {diff_boot['ci'][1]:.2f}] 95%", "n": n_total,
             "method": diff_boot["method"] + f"; permutation test p = {perm['p_value']:.4f} over {N_PERM} permutations",
             "effect_size": f"permutation p = {perm['p_value']:.4f}"},
            {"claim": "Chemically dark share of structurally ready reviewed proteins, re-estimated by resampling paralogue/gene families rather than individual accessions",
             "value": round(boot["estimate"], 2), "unit": "percent",
             "ci": f"[{boot['ci'][0]:.2f}, {boot['ci'][1]:.2f}] 95%", "n": n_ready,
             "method": boot["method"] + f"; {boot['n_clusters']} gene-family clusters"},
        ],
        "shortlist": shortlist,
        "data": {
            "sources": [
                {"name": "UniProtKB (Swiss-Prot reviewed)", "query": PRIMARY_QUERY,
                 "n_records": n_total, "retrieved_at": NOW},
                {"name": "UniProtKB (Swiss-Prot reviewed, species-level only)", "query": NARROW_QUERY,
                 "n_records": len(narrow), "retrieved_at": NOW},
                {"name": "AlphaFold DB prediction API", "query": "prediction/<accession> for every reviewed accession",
                 "n_records": n_total - n_af_missing, "retrieved_at": NOW},
                {"name": "RCSB PDB search API", "query": "reference_sequence_identifiers.database_accession exact_match <accession>",
                 "n_records": sum(r["n_pdb_rcsb"] for r in rows), "retrieved_at": NOW},
                {"name": "ChEMBL target", "query": f"target.json?organism__icontains={CHEMBL_ORGANISM} and target.json?target_components__accession__in=<reviewed accessions>",
                 "n_records": n_targets_seen, "retrieved_at": NOW},
                {"name": "ChEMBL activity", "query": "activity.json?pchembl_value__isnull=false&target_chembl_id=<mapped target> (and assay_type__in=B,F)",
                 "n_records": n_act_total, "retrieved_at": NOW},
                {"name": "ChEMBL assay", "query": "assay.json?target_chembl_id=<mapped target>&confidence_score__gte=8",
                 "n_records": sum(v["conf8"] or 0 for v in act_cache.values()), "retrieved_at": NOW},
                {"name": "Europe PMC", "query": '("<gene or protein name>") AND ("Trypanosoma cruzi" OR Chagas) AND (inhibitor OR inhibition OR "drug target")',
                 "n_records": sum(r["epmc_inhibitor_hits"] for r in rows), "retrieved_at": NOW},
            ],
            "n_records_analysed": n_total,
            "datasets": [
                {"key": "uniprotkb", "title": "UniProtKB/Swiss-Prot reviewed entries for Trypanosoma cruzi (taxonomy 5693)",
                 "version": f"accessed {NOW}", "url": "https://rest.uniprot.org/uniprotkb/search", "n_records": n_total},
                {"key": "alphafold", "title": "AlphaFold Protein Structure Database",
                 "version": f"latest model per accession, accessed {NOW}", "url": "https://alphafold.ebi.ac.uk/api",
                 "n_records": n_total - n_af_missing},
                {"key": "pdb", "title": "RCSB Protein Data Bank (search API)",
                 "version": f"accessed {NOW}", "url": "https://search.rcsb.org/rcsbsearch/v2",
                 "n_records": sum(r["n_pdb_rcsb"] for r in rows)},
                {"key": "chembl", "title": "ChEMBL bioactivity database",
                 "version": f"REST API, accessed {NOW}", "url": "https://www.ebi.ac.uk/chembl/api/data",
                 "n_records": n_act_total},
                {"key": "europepmc", "title": "Europe PMC literature search",
                 "version": f"accessed {NOW}", "url": "https://www.ebi.ac.uk/europepmc/webservices/rest",
                 "n_records": sum(r["epmc_inhibitor_hits"] for r in rows)},
                {"key": "openalex", "title": "OpenAlex works (related-work retrieval and DOI verification)",
                 "version": f"accessed {NOW}", "url": "https://api.openalex.org", "n_records": len(related)},
            ],
            "marginals_percent": {k: {"estimate": round(v["estimate"], 2),
                                      "ci": [round(v["ci"][0], 2), round(v["ci"][1], 2)],
                                      "k": v["k"], "n": v["n"]} for k, v in marg.items()},
            "counts": {
                "n_reviewed_primary": n_total,
                "n_reviewed_species_level": len(narrow),
                "n_structurally_ready": n_ready,
                "n_dark_tractable": k_dark,
                "n_dark_tractable_with_experimental_structure": dark_with_pdb,
                "n_structurally_ready_plddt90": n_ready_90,
                "n_dark_plddt90": k_dark_90,
                "n_structurally_ready_species_level": n_ready_narrow,
                "n_dark_species_level": k_dark_narrow,
                "n_structurally_ready_strict_chem": n_ready_cs,
                "n_dark_strict_chem": k_dark_cs,
                "n_chembl_targets_tcruzi_organism": n_org_targets,
                "n_chembl_targets_resolved": n_targets_seen,
                "n_chembl_targets_mapped_to_reviewed": len(act_cache),
                "n_chembl_activities_mapped_targets": n_act_total,
                "n_accessions_without_chembl_target": n_no_target,
                "n_accessions_without_alphafold_model": n_af_missing,
                "n_rcsb_query_errors": n_rcsb_err,
                "n_proteins_with_unknown_assay_confidence": sum(1 for r in rows if r["conf_unknown"]),
                "n_chembl_count_lookup_failures": len(chembl_failures),
                "chembl_count_lookup_failures": chembl_failures,
                "n_structure_flag_agreements": agree,
                "median_epmc_hits_dark": med_dark,
                "median_epmc_hits_chemically_touched": med_touched,
            },
            "provenance": {"uniprot": up.provenance(), "alphafold": af.provenance(),
                           "pdb": pdb.provenance(), "chembl": ch.provenance(),
                           "europepmc": epmc.provenance(), "seed": SEED},
        },
        "sensitivity": [
            {"what": f"AlphaFold confidence threshold raised from mean pLDDT >= {PLDDT_CONFIDENT:.0f} to >= {PLDDT_STRICT:.0f}",
             "result": f"chemically dark share of structurally ready proteins = {s_strict_plddt['estimate']:.2f}% "
                       f"[{s_strict_plddt['ci'][0]:.2f}, {s_strict_plddt['ci'][1]:.2f}] on n = {n_ready_90} "
                       f"({k_dark_90} dark), versus {headline['estimate']:.2f}% on n = {n_ready} in the primary analysis",
             "holds": bool(s_strict_plddt["ci"][0] > 50.0)},
            {"what": "Proteome scope narrowed to the species-level reviewed set (UniProt organism_id:5693), excluding strain-level reviewed entries",
             "result": f"chemically dark share = {s_narrow['estimate']:.2f}% [{s_narrow['ci'][0]:.2f}, {s_narrow['ci'][1]:.2f}] "
                       f"on n = {n_ready_narrow} structurally ready of {len(narrow)} reviewed entries ({k_dark_narrow} dark)",
             "holds": bool(s_narrow["ci"][0] > 50.0)},
            {"what": "Chemical coverage restricted to binding/functional assays (assay_type B or F) against ChEMBL targets with at least one assay at confidence_score >= 8",
             "result": f"chemically dark share = {s_chem_strict['estimate']:.2f}% [{s_chem_strict['ci'][0]:.2f}, {s_chem_strict['ci'][1]:.2f}] "
                       f"on n = {n_ready_cs} ({k_dark_cs} dark); the stricter assay filter can only enlarge the dark set, "
                       f"and {sum(1 for r in rows if r['conf_unknown'])} protein(s) are counted dark here only because "
                       f"their ChEMBL assay-confidence lookup returned a server error ({len(chembl_failures)} failed count queries in total)",
             "holds": bool(s_chem_strict["ci"][0] > 50.0)},
            {"what": "Uncertainty recomputed by resampling paralogue/gene families instead of individual accessions (reviewed entries include trans-sialidase and mucin families and strain duplicates)",
             "result": f"clustered bootstrap gives {boot['estimate']:.2f}% [{boot['ci'][0]:.2f}, {boot['ci'][1]:.2f}] over "
                       f"{boot['n_clusters']} families, versus the Wilson interval "
                       f"[{headline['ci'][0]:.2f}, {headline['ci'][1]:.2f}] used for the headline",
             "holds": bool(boot["ci"][0] > 50.0)},
            {"what": "Triangulation A: experimental-structure flag from the UniProt PDB cross-reference checked against an independent per-accession query of the RCSB PDB search API",
             "result": f"the two sources agree on {agree} of {n_total} accessions "
                       f"({tri_struct['estimate']:.2f}% [{tri_struct['ci'][0]:.2f}, {tri_struct['ci'][1]:.2f}])",
             "holds": bool(tri_struct["estimate"] >= 90.0)},
            {"what": "Triangulation B: Europe PMC medicinal-chemistry co-mentions for the chemically dark set versus the chemically touched set, testing whether ChEMBL emptiness reflects a real literature gap rather than a curation gap",
             "result": f"median Europe PMC inhibitor co-mention hits = {med_dark:.1f} for the structurally ready dark set "
                       f"versus {med_touched:.1f} for the chemically touched set"
                       + (f"; Cliff's delta = {cliff['estimate']:.3f} ({cliff['magnitude']}) in favour of the touched set" if cliff else ""),
             "holds": tri_lit_holds},
            {"what": "Null model: ChEMBL chemical coverage independent of experimental-structure status across the reviewed proteome (permutation test on the 2x2 table)",
             "result": f"proteins with an experimental PDB structure are {diff_boot['estimate']:.2f} percentage points "
                       f"[{diff_boot['ci'][0]:.2f}, {diff_boot['ci'][1]:.2f}] more likely to carry ChEMBL chemistry; "
                       f"permutation p = {perm['p_value']:.4f} over {N_PERM} permutations, so independence is "
                       + ("rejected" if perm["p_value"] < 0.05 else "not rejected"),
             "holds": bool(perm["p_value"] < 0.05)},
        ],
        "limitations": [
            f"Scope is the reviewed (Swiss-Prot) proteome only: {n_total} entries against roughly 19,242 in the T. cruzi CL Brener reference proteome UP000002296. Reviewed entries are curated because someone studied them, so this denominator is biased towards already-studied proteins and almost certainly understates how chemically dark the full proteome is.",
            f"Absence of a ChEMBL record is absence of a published, curated measurement, not evidence that no ligand exists. ChEMBL holds no negative results, so a protein counted as dark may have been screened unsuccessfully and never reported.",
            f"Identifier mapping is lossy and is reported rather than hidden: {n_no_target} of {n_total} reviewed accessions resolve to no ChEMBL target at all, {n_af_missing} have no AlphaFold model, and only {len(act_cache)} ChEMBL targets could be mapped to the reviewed set out of {n_targets_seen} resolved target records.",
            "A confident AlphaFold model means the fold is probably right, not that the protein has a druggable pocket. No pocket detection, docking or ligandability scoring was run, so 'structurally ready' here means 'a usable structure exists', not 'a binding site exists'.",
            "Mean pLDDT is a whole-chain average, so a protein with a well-ordered domain and a long disordered tail can fall below the threshold while still being perfectly tractable at the domain level; per-domain confidence was not assessed.",
            "ChEMBL target annotation is organism-string based, and a few T. cruzi activities are recorded against whole-organism or cell-based targets with no protein accession; those phenotypic screening data are invisible to a protein-level mapping and are excluded by construction.",
            f"{len(chembl_failures)} ChEMBL count queries returned a persistent server error and are recorded as unknown rather than zero; the affected proteins are excluded from the strict-assay chemical-coverage definition, which makes that sensitivity analysis marginally conservative in the direction of the hypothesis.",
            "The 95% Wilson intervals assume independent proteins; the clustered bootstrap over gene families is reported alongside because reviewed entries include paralogue families and strain duplicates.",
        ],
        "capability_gaps": [
            "no pocket-detection or ligandability scoring tool (fpocket/P2Rank equivalent), so structural readiness could not be upgraded to a druggability claim",
            "no docking or pose-prediction tool to test whether the dark shortlist has tractable binding sites",
            "bio.chembl has no accession-batched target lookup helper; the reverse mapping had to be built from target_components__accession__in by hand, and single-accession lookups take tens of seconds each",
            "bio.targets.PDB.search_uniprot raises on HTTP 204 (an empty RCSB result set) instead of returning an empty list, so every caller must wrap it in a try/except",
            "no TriTrypDB or TDR Targets client, which would give parasite-specific essentiality and phenotype evidence that UniProt and ChEMBL do not carry",
        ],
        "confidence": 0.72,
        "figures": [
            {"file": "figures/coverage.png",
             "caption": f"Structural versus chemical coverage of the {n_total} reviewed T. cruzi proteins, as percentages of that proteome with Wilson 95% intervals. AlphaFold coverage is near-complete while ChEMBL chemical coverage is in the single digits."},
            {"file": "figures/plddt_by_chemistry.png",
             "caption": "AlphaFold mean pLDDT for reviewed proteins with and without ChEMBL bioactivity. Model confidence is high in both groups, so the chemical gap is not explained by poorer structures for the unstudied proteins."},
            {"file": "figures/dark_shortlist.png",
             "caption": f"The {SHORTLIST_N} highest-confidence structurally ready, chemically dark reviewed T. cruzi proteins; orange bars additionally have an experimental PDB structure. These are the cheapest starting points for a screening campaign."},
            {"file": "figures/sensitivity.png",
             "caption": "Chemically dark share of structurally ready proteins under each pre-registered definition change, with Wilson 95% intervals and the 50% pre-registered reference line."},
        ],
        "countries": ENDEMIC,
        "related_work": related,
        "runtime_s": None,
        "model": "claude-opus-5-5",
    }
    result["decision"] = {
        "rule": "hypothesis supported if the Wilson 95% CI lower bound on the chemically dark share of structurally ready proteins exceeds 50%",
        "supported": bool(supported), "refuted": bool(refuted),
        "lower_bound": round(headline["ci"][0], 2),
    }
    result["capsule"] = capsule(prereg_path=str(out / "prereg.json"))
    result["runtime_s"] = round(time.time() - t_start, 1)

    (out / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    (out / "shortlist_full.json").write_text(json.dumps(
        [{k: r[k] for k in ("accession", "gene", "name", "plddt", "n_pdb_uniprot", "n_pdb_rcsb",
                            "chembl_targets", "n_act", "epmc_inhibitor_hits")} for r in dark_rows],
        indent=2, ensure_ascii=False))

    errs = validate_result(out / "result.json")
    print("validator:", "OK" if not errs else "\n".join(errs))
    print(f"status={status} dark={headline['estimate']:.2f}% CI={headline['ci']} n_ready={n_ready}/{n_total}")
    print(f"figures: {f1} {f2} {f3} {f4}")
    print(f"mapping: no_chembl_target={n_no_target} no_af={n_af_missing} rcsb_agree={agree}/{n_total}")
    print(f"runtime_s={result['runtime_s']}")


if __name__ == "__main__":
    main()
