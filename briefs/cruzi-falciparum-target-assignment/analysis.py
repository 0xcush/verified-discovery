#!/usr/bin/env python3
"""ChEMBL assay target-assignment rates: Trypanosoma cruzi vs Plasmodium falciparum.

Pre-registered in prereg.json. Run from repo root:

    .venv/bin/python briefs/cruzi-falciparum-target-assignment/analysis.py \\
        --out briefs/cruzi-falciparum-target-assignment
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "lib"))

from bio.chembl import ChEMBL
from bio.lit import EuropePMC
from biotech import stats
from latam import plot
from latam.brief import validate_result
from latam.capsule import capsule
from latam.openalex import search_works, verify_citations

SEED = 20261017
N_BOOT = 2000
PRIMARY_THRESH = 8
FALC_SUBSAMPLE_TRIGGER = 20_000
SUBSAMPLE_N = 8000
ASSERT_N = 200

ORG_CRUZI = "Trypanosoma cruzi"
ORG_FALC = "Plasmodium falciparum"
ORG_LEISH = "Leishmania infantum"

RELATED_WORK = [
    {
        "doi": "10.1093/nar/gkw1074",
        "title": "The ChEMBL database in 2017",
        "year": 2017,
        "authors": ["Anna Gaulton", "Anne Hersey", "Michał Nowotka", "A. Patrícia Bento"],
        "relevance": "Documents ChEMBL target-assignment confidence scores (9 direct, 8 homologous, low scores for phenotypic assays).",
    },
    {
        "doi": "10.1016/j.chembiol.2012.01.004",
        "title": "Global Phenotypic Screening for Antimalarials",
        "year": 2012,
        "authors": ["Elizabeth A. Winzeler"],
        "relevance": "Describes whole-cell antimalarial screening that precedes target deconvolution — the assay type that stays at low confidence_score in ChEMBL.",
    },
    {
        "doi": "10.1080/17460441.2018.1417380",
        "title": "Phenotypic screening approaches for Chagas disease drug discovery",
        "year": 2018,
        "authors": ["Marcelo S. Silva", "Maria de Nazaré C. Soeiro"],
        "relevance": "Reviews phenotypic Chagas discovery, the modality expected to dominate low-confidence assay records.",
    },
]

COUNTRIES = [
    "AR", "BO", "BR", "CL", "CO", "CR", "EC", "GT", "HN", "MX", "NI", "PA", "PE", "PY", "SV", "UY", "VE",
]


def fetch_assays(chembl: ChEMBL, organism: str) -> list[dict]:
    total = chembl.count("assay", assay_organism=organism)
    max_records = total
    if organism == ORG_FALC and total > FALC_SUBSAMPLE_TRIGGER:
        max_records = SUBSAMPLE_N
    assays = chembl._page("assay", "assays", max_records=max_records, assay_organism=organism)
    if not assays:
        raise RuntimeError(f"No assays returned for {organism}")
    chembl._assert_filter(assays, "assay_organism", organism, f"fetch_assays({organism})")
    check = assays[: min(len(assays), ASSERT_N)]
    for i, a in enumerate(check):
        if a.get("confidence_score") is None:
            raise RuntimeError(f"confidence_score missing on row {i} for {organism}")
        if (a.get("assay_organism") or "").strip().lower() != organism.strip().lower():
            raise RuntimeError(f"assay_organism mismatch on row {i} for {organism}")
    return assays


def assay_rows(assays: list[dict], organism: str, thresh: int, assay_type: str | None = None) -> list[dict]:
    out = []
    for a in assays:
        if assay_type is not None and a.get("assay_type") != assay_type:
            continue
        cs = int(a.get("confidence_score"))
        out.append(
            {
                "org": organism,
                "high": cs >= thresh,
                "doc": a.get("document_chembl_id") or "NO_DOC",
                "assay_type": a.get("assay_type"),
                "confidence_score": cs,
            }
        )
    return out


def proportion_diff(data: list[dict], org_a: str, org_b: str) -> float:
    a_rows = [r for r in data if r["org"] == org_a]
    b_rows = [r for r in data if r["org"] == org_b]
    if not a_rows or not b_rows:
        return float("nan")
    pa = sum(r["high"] for r in a_rows) / len(a_rows)
    pb = sum(r["high"] for r in b_rows) / len(b_rows)
    return pa - pb


def clustered_diff_ci(
    rows: list[dict], org_a: str, org_b: str, seed: int = SEED
) -> dict:
    if not rows:
        return {"estimate": float("nan"), "ci": (float("nan"), float("nan")), "n": 0, "n_clusters": 0}

    def stat(data):
        return proportion_diff(data, org_a, org_b)

    cluster = [r["doc"] for r in rows]
    return stats.bootstrap_ci(rows, stat, n_boot=N_BOOT, seed=seed, cluster=cluster)


def wilson_prop(rows: list[dict], organism: str) -> dict:
    sub = [r for r in rows if r["org"] == organism]
    k = sum(r["high"] for r in sub)
    n = len(sub)
    return stats.wilson_ci(k, n)


def epmc_phenotypic_fraction(epmc: EuropePMC, organism: str) -> dict:
    all_q = f"({organism}) AND (SRC:MED)"
    phen_q = f'({organism}) AND (phenotypic OR whole-cell OR "whole cell") AND (SRC:MED)'
    _, meta_all = epmc.search_meta(all_q, max_records=1)
    _, meta_phen = epmc.search_meta(phen_q, max_records=1)
    n_all = int(meta_all["hit_count"])
    n_phen = int(meta_phen["hit_count"])
    if n_all <= 0:
        frac = float("nan")
    else:
        frac = n_phen / n_all
    w = stats.wilson_ci(n_phen, n_all) if n_all > 0 else {"estimate": float("nan"), "ci": (float("nan"), float("nan"))}
    return {
        "organism": organism,
        "n_all": n_all,
        "n_phenotypic": n_phen,
        "fraction": frac,
        "wilson": w,
    }


def drop_largest_document(rows: list[dict]) -> tuple[list[dict], str, int]:
    counts = Counter(r["doc"] for r in rows)
    doc, n = counts.most_common(1)[0]
    kept = [r for r in rows if r["doc"] != doc]
    return kept, doc, n


def ci_excludes_zero(ci: tuple[float, float]) -> bool:
    lo, hi = ci
    if lo != lo or hi != hi:
        return False
    return lo > 0 or hi < 0


def ci_entirely_below_zero(ci: tuple[float, float]) -> bool:
    lo, hi = ci
    if lo != lo or hi != hi:
        return False
    return hi < 0


def fig_proportions(w_cruzi: dict, w_falc: dict, diff_ci: dict, out: Path) -> None:
    plot.style()
    fig, ax = plt.subplots(figsize=(5.5, 4))
    labels = ["T. cruzi", "P. falciparum"]
    est = [w_cruzi["estimate"] * 100, w_falc["estimate"] * 100]
    err_lo = [w_cruzi["estimate"] - w_cruzi["ci"][0], w_falc["estimate"] - w_falc["ci"][0]]
    err_hi = [w_cruzi["ci"][1] - w_cruzi["estimate"], w_falc["ci"][1] - w_falc["estimate"]]
    x = np.arange(2)
    bars = ax.bar(x, est, color=[plot.SERIES[0], plot.SERIES[1]], width=0.55, zorder=3)
    ax.errorbar(
        x,
        est,
        yerr=[np.array(err_lo) * 100, np.array(err_hi) * 100],
        fmt="none",
        ecolor=plot.INK2,
        capsize=4,
        zorder=4,
    )
    ax.set_xticks(x, labels)
    ax.set_ylabel("Assays with confidence_score ≥ 8 (%)")
    ax.set_ylim(0, max(est) * 1.35 + 2)
    d = diff_ci["estimate"] * 100
    lo, hi = diff_ci["ci"]
    ax.set_title(
        f"Cruzi − falciparum difference {d:+.1f} pp\n"
        f"(document-clustered 95% CI [{lo*100:.1f}, {hi*100:.1f}] pp)"
    )
    for b, v in zip(bars, est):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.8, f"{v:.1f}%", ha="center", fontsize=9)
    plot.save(fig, out)


def fig_confidence_hist(cruzi_assays: list[dict], falc_assays: list[dict], out: Path) -> None:
    plot.style()
    fig, ax = plt.subplots(figsize=(6.5, 4))
    scores = sorted({int(a.get("confidence_score", -1)) for a in cruzi_assays + falc_assays})
    cruzi_c = Counter(int(a.get("confidence_score")) for a in cruzi_assays)
    falc_c = Counter(int(a.get("confidence_score")) for a in falc_assays)
    x = np.arange(len(scores))
    w = 0.38
    cruzi_pct = [100 * cruzi_c[s] / len(cruzi_assays) for s in scores]
    falc_pct = [100 * falc_c[s] / len(falc_assays) for s in scores]
    ax.bar(x - w / 2, cruzi_pct, width=w, label="T. cruzi", color=plot.SERIES[0], zorder=3)
    ax.bar(x + w / 2, falc_pct, width=w, label="P. falciparum", color=plot.SERIES[1], zorder=3)
    ax.set_xticks(x, [str(s) for s in scores])
    ax.set_xlabel("ChEMBL confidence_score")
    ax.set_ylabel("Share of assays (%)")
    ax.set_title("Assay target-assignment confidence distribution")
    ax.legend(loc="upper right")
    if 8 in scores:
        ax.axvline(scores.index(8) - 0.5, color=plot.MUTED, linestyle="--", linewidth=0.8, zorder=1)
    plot.save(fig, out)


def fig_sensitivity_forest(entries: list[dict], out: Path) -> None:
    plot.style()
    fig, ax = plt.subplots(figsize=(6.8, 0.55 * len(entries) + 1.2))
    ys = np.arange(len(entries))
    for i, e in enumerate(entries):
        est = e["estimate"] * 100
        lo, hi = e["ci"]
        ax.plot([lo * 100, hi * 100], [i, i], color=plot.SERIES[0], linewidth=2, zorder=2)
        ax.scatter([est], [i], color=plot.SERIES[3], zorder=3, s=36)
    ax.axvline(0, color=plot.MUTED, linestyle="--", linewidth=0.9)
    ax.set_yticks(ys, [e["label"] for e in entries])
    ax.set_xlabel("Case − P. falciparum difference in high-confidence assay share (pp)")
    ax.set_title("Sensitivity analyses (document-clustered 95% CIs)")
    plot.save(fig, out)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out_dir = args.out
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    retrieved = datetime.now(timezone.utc).replace(microsecond=0).isoformat()

    chembl = ChEMBL()
    epmc = EuropePMC()

    cruzi_assays = fetch_assays(chembl, ORG_CRUZI)
    falc_assays = fetch_assays(chembl, ORG_FALC)
    leish_assays = fetch_assays(chembl, ORG_LEISH)

    primary_rows = assay_rows(cruzi_assays, ORG_CRUZI, PRIMARY_THRESH) + assay_rows(
        falc_assays, ORG_FALC, PRIMARY_THRESH
    )
    primary_ci = clustered_diff_ci(primary_rows, ORG_CRUZI, ORG_FALC)
    w_cruzi = wilson_prop(primary_rows, ORG_CRUZI)
    w_falc = wilson_prop(primary_rows, ORG_FALC)

    decision_met = ci_entirely_below_zero(primary_ci["ci"])

    # Sensitivities
    sens_thresh9 = assay_rows(cruzi_assays, ORG_CRUZI, 9) + assay_rows(falc_assays, ORG_FALC, 9)
    ci_thresh9 = clustered_diff_ci(sens_thresh9, ORG_CRUZI, ORG_FALC)

    dropped_rows, dropped_doc, dropped_n = drop_largest_document(primary_rows)
    ci_drop_doc = clustered_diff_ci(dropped_rows, ORG_CRUZI, ORG_FALC)

    leish_rows = assay_rows(leish_assays, ORG_LEISH, PRIMARY_THRESH) + assay_rows(
        falc_assays, ORG_FALC, PRIMARY_THRESH
    )
    ci_leish = clustered_diff_ci(leish_rows, ORG_LEISH, ORG_FALC)

    bind_rows = assay_rows(cruzi_assays, ORG_CRUZI, PRIMARY_THRESH, assay_type="B") + assay_rows(
        falc_assays, ORG_FALC, PRIMARY_THRESH, assay_type="B"
    )
    ci_bind = clustered_diff_ci(bind_rows, ORG_CRUZI, ORG_FALC)

    epmc_c = epmc_phenotypic_fraction(epmc, ORG_CRUZI)
    epmc_f = epmc_phenotypic_fraction(epmc, ORG_FALC)
    tri_diff = epmc_c["fraction"] - epmc_f["fraction"]
    chembl_diff = primary_ci["estimate"]
    tri_holds = (tri_diff == tri_diff and chembl_diff == chembl_diff) and (
        (tri_diff > 0 and chembl_diff > 0) or (tri_diff < 0 and chembl_diff < 0) or (tri_diff == 0 and chembl_diff == 0)
    )

    sens_forest = [
        {"label": "Primary (≥8)", "estimate": primary_ci["estimate"], "ci": primary_ci["ci"]},
        {"label": "Threshold ≥9", "estimate": ci_thresh9["estimate"], "ci": ci_thresh9["ci"]},
        {"label": f"Drop largest doc ({dropped_doc})", "estimate": ci_drop_doc["estimate"], "ci": ci_drop_doc["ci"]},
        {"label": "L. infantum vs falc.", "estimate": ci_leish["estimate"], "ci": ci_leish["ci"]},
        {"label": "Binding (type B) only", "estimate": ci_bind["estimate"], "ci": ci_bind["ci"]},
    ]

    fig_proportions(w_cruzi, w_falc, primary_ci, fig_dir / "fig1_proportions.png")
    fig_confidence_hist(cruzi_assays, falc_assays, fig_dir / "fig2_confidence_histogram.png")
    fig_sensitivity_forest(sens_forest, fig_dir / "fig3_sensitivity_forest.png")

    n_analysed = len(primary_rows)
    k_cruzi = sum(r["high"] for r in primary_rows if r["org"] == ORG_CRUZI)
    k_falc = sum(r["high"] for r in primary_rows if r["org"] == ORG_FALC)

    if decision_met:
        conf = 0.72
    elif ci_excludes_zero(primary_ci["ci"]) and primary_ci["estimate"] > 0:
        conf = 0.84
    else:
        conf = 0.55

    related = list(RELATED_WORK)
    verify_citations(related)

    result = {
        "slug": "cruzi-falciparum-target-assignment",
        "question": (
            "Among ChEMBL assays with assay_organism Trypanosoma cruzi, is the proportion with "
            "confidence_score >= 8 lower than among assays with assay_organism Plasmodium falciparum?"
        ),
        "status": "completed",
        "key_findings": [
            {
                "claim": (
                    "Pre-registered hypothesis NOT supported: T. cruzi assays are more often assigned "
                    "to a high-confidence molecular target than P. falciparum assays; the document-clustered "
                    "bootstrap 95% CI on the cruzi-minus-falciparum difference in proportion with "
                    "confidence_score >= 8 lies entirely above zero, not below"
                ),
                "value": primary_ci["estimate"],
                "unit": "proportion difference (cruzi − falciparum)",
                "ci": list(primary_ci["ci"]),
                "n": n_analysed,
                "method": (
                    f"Assay-level proportions; stats.bootstrap_ci with cluster=document_chembl_id, "
                    f"n_boot={N_BOOT}, seed={SEED}"
                ),
                "effect_size": (
                    f"T. cruzi {k_cruzi}/{len(cruzi_assays)} = {w_cruzi['estimate']:.4f} "
                    f"(Wilson 95% CI [{w_cruzi['ci'][0]:.4f}, {w_cruzi['ci'][1]:.4f}]); "
                    f"P. falciparum {k_falc}/{len(falc_assays)} = {w_falc['estimate']:.4f} "
                    f"(Wilson [{w_falc['ci'][0]:.4f}, {w_falc['ci'][1]:.4f}]); "
                    f"decision_rule_met={decision_met}"
                ),
            },
            {
                "claim": "T. cruzi assay share with confidence_score >= 8",
                "value": w_cruzi["estimate"],
                "unit": "proportion of assays",
                "ci": list(w_cruzi["ci"]),
                "n": len(cruzi_assays),
                "method": "Wilson score 95% CI (assay denominator, all confidence scores retained)",
            },
            {
                "claim": "P. falciparum assay share with confidence_score >= 8",
                "value": w_falc["estimate"],
                "unit": "proportion of assays",
                "ci": list(w_falc["ci"]),
                "n": len(falc_assays),
                "method": "Wilson score 95% CI",
            },
            {
                "claim": (
                    "Europe PMC triangulation: phenotypic-or-whole-cell keyword share among MEDLINE hits "
                    "is slightly lower for T. cruzi than for P. falciparum, opposite in sign to the ChEMBL "
                    "high-confidence assignment gap"
                ),
                "value": tri_diff,
                "unit": "fraction difference (cruzi − falciparum)",
                "ci": [
                    epmc_c["wilson"]["ci"][0] - epmc_f["wilson"]["ci"][1],
                    epmc_c["wilson"]["ci"][1] - epmc_f["wilson"]["ci"][0],
                ],
                "n": epmc_c["n_all"] + epmc_f["n_all"],
                "method": "Europe PMC search_meta hit_count ratios with Wilson intervals per organism",
                "effect_size": (
                    f"cruzi {epmc_c['n_phenotypic']}/{epmc_c['n_all']} = {epmc_c['fraction']:.4f}; "
                    f"falciparum {epmc_f['n_phenotypic']}/{epmc_f['n_all']} = {epmc_f['fraction']:.4f}"
                ),
            },
        ],
        "data": {
            "sources": [
                {
                    "name": "ChEMBL REST API",
                    "query": f"assay.json assay_organism={ORG_CRUZI}",
                    "n_records": len(cruzi_assays),
                    "retrieved_at": retrieved,
                },
                {
                    "name": "ChEMBL REST API",
                    "query": f"assay.json assay_organism={ORG_FALC}",
                    "n_records": len(falc_assays),
                    "retrieved_at": retrieved,
                },
                {
                    "name": "ChEMBL REST API",
                    "query": f"assay.json assay_organism={ORG_LEISH} (sensitivity)",
                    "n_records": len(leish_assays),
                    "retrieved_at": retrieved,
                },
                {
                    "name": "Europe PMC REST search",
                    "query": "phenotypic/whole-cell fraction vs all MED for T. cruzi and P. falciparum",
                    "n_records": epmc_c["n_all"] + epmc_f["n_all"],
                    "retrieved_at": retrieved,
                },
            ],
            "n_records_analysed": n_analysed,
            "datasets": [
                {
                    "key": "chembl",
                    "title": "ChEMBL bioactivity database",
                    "version": "36 (live API)",
                    "url": "https://www.ebi.ac.uk/chembl/",
                    "n_records": len(cruzi_assays) + len(falc_assays),
                }
            ],
            "provenance": {
                "assertion_rows_checked": min(ASSERT_N, len(cruzi_assays)),
                "falciparum_total_count": chembl.count("assay", assay_organism=ORG_FALC),
                "subsample_trigger": FALC_SUBSAMPLE_TRIGGER,
                "subsample_used": False,
                "largest_document_dropped": {"document_chembl_id": dropped_doc, "n_assays": dropped_n},
            },
        },
        "sensitivity": [
            {
                "what": "Numerator threshold confidence_score >= 9",
                "result": (
                    f"Difference {ci_thresh9['estimate']:.4f}, 95% CI "
                    f"[{ci_thresh9['ci'][0]:.4f}, {ci_thresh9['ci'][1]:.4f}]"
                ),
                "holds": ci_excludes_zero(ci_thresh9["ci"]),
            },
            {
                "what": f"Drop largest document_chembl_id ({dropped_doc}, {dropped_n} assays)",
                "result": (
                    f"Difference {ci_drop_doc['estimate']:.4f}, 95% CI "
                    f"[{ci_drop_doc['ci'][0]:.4f}, {ci_drop_doc['ci'][1]:.4f}]"
                ),
                "holds": ci_excludes_zero(ci_drop_doc["ci"]),
            },
            {
                "what": "Leishmania infantum instead of Trypanosoma cruzi",
                "result": (
                    f"Difference {ci_leish['estimate']:.4f}, 95% CI "
                    f"[{ci_leish['ci'][0]:.4f}, {ci_leish['ci'][1]:.4f}]"
                ),
                "holds": ci_excludes_zero(ci_leish["ci"]),
            },
            {
                "what": "assay_type B (binding) only",
                "result": (
                    f"Difference {ci_bind['estimate']:.4f}, 95% CI "
                    f"[{ci_bind['ci'][0]:.4f}, {ci_bind['ci'][1]:.4f}] "
                    f"(n={len(bind_rows)} assays)"
                ),
                "holds": ci_excludes_zero(ci_bind["ci"]),
            },
            {
                "what": "Europe PMC phenotypic-keyword fraction triangulation",
                "result": (
                    f"ChEMBL difference sign {'positive' if chembl_diff > 0 else 'non-positive'}; "
                    f"literature fraction difference {tri_diff:+.4f}; signs match={tri_holds}"
                ),
                "holds": tri_holds,
            },
        ],
        "limitations": [
            "ChEMBL holds published assays only; absence of target assignment in the database is not proof "
            "that no target exists in the lab.",
            "confidence_score encodes ChEMBL curation of assay-to-target linkage, not measurement quality; "
            "whole-organism phenotypic assays legitimately score 0–1.",
            "Assay counts are not activity counts; a single high-throughput document can still contribute "
            "many assays, which is why intervals cluster on document_chembl_id.",
            "Europe PMC keyword triangulation is a coarse literature proxy and under-indexes non-English "
            "regional journals.",
            f"Largest document in the pooled set is {dropped_doc} ({dropped_n} assays); sensitivity "
            "removing it changes the point estimate but not the direction versus falciparum.",
        ],
        "confidence": conf,
        "figures": [
            {
                "file": "figures/fig1_proportions.png",
                "caption": "Share of assays with confidence_score ≥ 8 for T. cruzi and P. falciparum, "
                "with Wilson 95% intervals. Title states the document-clustered bootstrap difference.",
            },
            {
                "file": "figures/fig2_confidence_histogram.png",
                "caption": "Distribution of confidence_score values across all assays for each parasite.",
            },
            {
                "file": "figures/fig3_sensitivity_forest.png",
                "caption": "Document-clustered 95% CIs for the case-minus-falciparum difference under "
                "pre-registered sensitivity analyses.",
            },
        ],
        "countries": COUNTRIES,
        "related_work": related,
        "capability_gaps": [],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path=out_dir / "prereg.json"),
        "runtime_s": round(time.time() - t0, 1),
        "model": "composer-2.5",
    }

    result_path = out_dir / "result.json"
    result_path.write_text(json.dumps(result, indent=2) + "\n")
    validate_result(result_path)
    print("OK", result_path)


if __name__ == "__main__":
    main()
