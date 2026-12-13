#!/usr/bin/env python3
"""Approved (max_phase 4) ChEMBL drugs with potent antiparasitic activity and trial-registration gap.

Pre-registered in prereg.json. Run from repo root:

    .venv/bin/python briefs/approved-drug-repurposing-ntd/analysis.py --out briefs/approved-drug-repurposing-ntd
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

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "lib"))

import numpy as np

from bio.chembl import ChEMBL
from bio.lit import EuropePMC
from bio.trials import Trials
from biotech import stats
from latam import plot
from latam.brief import validate_result
from latam.capsule import capsule
from latam.openalex import search_works, verify_citations

SEED = 20261017
P_MIN = 6.0
P_SENS = 7.0
PROMISC_MIN_TARGETS = 10
N_BOOT = 4000
CI_LEVEL = 0.95
TRIAL_CONDITIONS = ("Chagas Disease", "Leishmaniasis")
INTERVENTIONAL = "AREA[StudyType]INTERVENTIONAL"

ACT_ONLY = (
    "activity_id,molecule_chembl_id,parent_molecule_chembl_id,document_chembl_id,"
    "assay_chembl_id,assay_type,target_chembl_id,target_organism,pchembl_value,"
    "standard_type,document_year"
)
MOL_ONLY = "molecule_chembl_id,max_phase,molecule_hierarchy,pref_name,molecule_synonyms"

RELATED_QUERY = "drug repurposing Chagas disease leishmaniasis approved medicines"
RELATED_PAPERS = [
    {
        "doi": "10.1038/nrmicro.2016.193",
        "title": "Anti-trypanosomatid drug discovery: an ongoing challenge and a continuing need",
        "year": 2017,
        "relevance": "Reviews anti-trypanosomatid chemistry and the clinical translation gap repurposing could shorten.",
    },
    {
        "doi": "10.1016/j.ijpddr.2014.02.002",
        "title": "Drug repurposing and human parasitic protozoan diseases",
        "year": 2014,
        "relevance": "Frames repurposing approved medicines for protozoan NTDs, the same opportunity this brief quantifies in ChEMBL.",
    },
    {
        "doi": "10.1371/journal.pone.0135556",
        "title": "Antiprotozoal Activity Profiling of Approved Drugs: A Starting Point toward Drug Repositioning",
        "year": 2015,
        "relevance": "Screens approved drugs for antiprotozoal activity, directly parallel to the ChEMBL potency filter used here.",
    },
    {
        "doi": "10.1016/j.ijpddr.2019.05.002",
        "title": "Novel chemical starting points for drug discovery in leishmaniasis and Chagas disease",
        "year": 2019,
        "relevance": "Reports phenotypic antiparasitic starting points, the assay layer this brief mines in ChEMBL.",
    },
]


def p(*args):
    print(*args, flush=True)


def clean(obj):
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        x = float(obj)
        return x if math.isfinite(x) else None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def f4(x):
    return f"{float(x):.4f}"


def page(client, path, key, **params):
    rows, offset, total = [], 0, None
    while True:
        body = client.get(f"{path}.json", limit=1000, offset=offset, **params) or {}
        recs = body.get(key) or []
        meta = body.get("page_meta") or {}
        if total is None:
            total = int(meta.get("total_count") or 0)
        rows.extend(recs)
        if path == "activity" and (offset == 0 or len(rows) % 5000 == 0):
            label = params.get("target_organism") or ""
            p(f"    page {path} {label} {len(rows)}/{total}")
        if not recs or not meta.get("next"):
            break
        offset += len(recs)
        if total and offset >= total or offset > 250_000:
            break
    return rows, total


def search_targets(ch, query):
    hits, offset = [], 0
    total = None
    while offset < 5000:
        body = ch.c.get("target/search.json", q=query, limit=1000, offset=offset) or {}
        recs = body.get("targets") or []
        meta = body.get("page_meta") or {}
        if total is None:
            total = int(meta.get("total_count") or len(recs))
        hits.extend(recs)
        if not recs or not meta.get("next"):
            break
        offset += len(recs)
    return hits, total


def resolve_organisms(ch, query, prefixes):
    hits, total = search_targets(ch, query)
    kept, dropped = {}, []
    for t in hits:
        org = (t.get("organism") or "").strip()
        if any(org.lower().startswith(p.lower()) for p in prefixes):
            kept.setdefault(org, set()).add(t.get("target_chembl_id"))
        else:
            dropped.append(org or "(blank)")
    orgs = {o: sorted(v) for o, v in sorted(kept.items())}
    return {
        "query": query,
        "n_search_hits": len(hits),
        "n_search_total": total,
        "n_dropped_other_organism": len(dropped),
        "organisms": orgs,
        "n_organism_strings": len(orgs),
        "n_targets": sum(len(v) for v in orgs.values()),
    }


def pull_activities(ch, organism):
    rows, total = page(
        ch.c,
        "activity",
        "activities",
        target_organism=organism,
        pchembl_value__isnull="false",
        pchembl_value__gte=P_MIN,
        only=ACT_ONLY,
    )
    if rows and rows[0].get("target_organism") is not None:
        bad = [r for r in rows if (r.get("target_organism") or "").strip().lower() != organism.lower()]
        if bad:
            raise RuntimeError(f"target_organism filter failed for {organism}: {len(bad)} rows")
    got = len({r.get("activity_id") for r in rows})
    if total and got < 0.99 * total:
        raise RuntimeError(f"{organism}: pulled {got} activities, declared {total}")
    return rows, total


def pull_approved_phases(ch):
    phases, checked, bad = {}, 0, 0
    recs, total = page(ch.c, "molecule", "molecules", max_phase=4, only=MOL_ONLY)
    for m in recs:
        try:
            mp = float(m.get("max_phase") or 0)
        except (TypeError, ValueError):
            bad += 1
            continue
        checked += 1
        if mp < 4 - 1e-6:
            bad += 1
            continue
        ids = [m.get("molecule_chembl_id")]
        parent = (m.get("molecule_hierarchy") or {}).get("parent_chembl_id")
        if parent:
            ids.append(parent)
        for cid in ids:
            if cid:
                phases[cid] = max(phases.get(cid, 0.0), mp)
    if checked and bad / max(checked, 1) > 0.01:
        raise RuntimeError(f"max_phase=4 filter failed on {bad}/{checked}")
    return phases, {"n_molecules_returned": len(recs), "total_count": total, "n_ids": len(phases)}


def parent_id(row):
    return row.get("parent_molecule_chembl_id") or row.get("molecule_chembl_id")


def build_activity_pool(ch, tc_block, le_block):
    rows_by_org = {}
    meta = []
    seen_ids = set()
    pool = []
    for label, block in (("T. cruzi", tc_block), ("Leishmania", le_block)):
        for org in block["organisms"]:
            p(f"pull {org}")
            recs, total = pull_activities(ch, org)
            rows_by_org[org] = recs
            meta.append({"group": label, "organism": org, "n_rows": len(recs), "total_count": total})
            for r in recs:
                aid = r.get("activity_id")
                if aid in seen_ids:
                    continue
                if aid is not None:
                    seen_ids.add(aid)
                pool.append(r)
    return pool, meta


def aggregate_by_parent(rows, phases, pmin=P_MIN, assay_types=None):
    acc = {}
    for r in rows:
        try:
            pch = float(r.get("pchembl_value"))
        except (TypeError, ValueError):
            continue
        if pch < pmin:
            continue
        at = r.get("assay_type")
        if assay_types is not None and at not in assay_types:
            continue
        cid = parent_id(r)
        if not cid or phases.get(cid, 0) < 4:
            continue
        doc = r.get("document_chembl_id") or "NO_DOC"
        org = r.get("target_organism") or ""
        rec = acc.setdefault(
            cid,
            {
                "pchembl": [],
                "docs": set(),
                "assays": set(),
                "organisms": Counter(),
                "assay_types": Counter(),
            },
        )
        rec["pchembl"].append(pch)
        rec["docs"].add(doc)
        if r.get("assay_chembl_id"):
            rec["assays"].add(r["assay_chembl_id"])
        rec["organisms"][org] += 1
        rec["assay_types"][at or "?"] += 1
    out = {}
    for cid, rec in acc.items():
        vals = rec["pchembl"]
        out[cid] = {
            "n_activities": len(vals),
            "n_documents": len(rec["docs"]),
            "n_assays": len(rec["assays"]),
            "median_pchembl": float(np.median(vals)),
            "max_pchembl": float(np.max(vals)),
            "organisms": dict(rec["organisms"]),
            "assay_types": dict(rec["assay_types"]),
        }
    return out


def screen_promiscuity(ch, compound_ids):
    flagged = {}
    for i, cid in enumerate(sorted(compound_ids), 1):
        pr = ch.promiscuity(cid, pchembl_min=P_MIN)
        n_t = int(pr["n_targets"])
        if n_t > PROMISC_MIN_TARGETS:
            flagged[cid] = pr
        if i % 5 == 0 or i == len(compound_ids):
            p(f"  promiscuity {i}/{len(compound_ids)} flagged {len(flagged)}")
    return flagged


def fetch_molecule_names(ch, compound_ids):
    names = {}
    for cid in sorted(compound_ids):
        m = ch.molecule(cid) or {}
        pref = (m.get("pref_name") or "").strip()
        syns = []
        for s in m.get("molecule_synonyms") or []:
            if isinstance(s, dict):
                syns.append((s.get("molecule_synonym") or "").strip())
            else:
                syns.append(str(s).strip())
        names[cid] = {"pref_name": pref, "synonyms": [x for x in syns if x]}
    return names


def trial_hit(tr, drug_name):
    if not drug_name or len(drug_name) < 3:
        return {"registered": False, "n_chagas": 0, "n_leish": 0, "name": drug_name}
    n_c = n_l = 0
    for cond in TRIAL_CONDITIONS:
        n = int(
            tr.count(
                query_cond=cond,
                query_intr=drug_name,
                filter_advanced=INTERVENTIONAL,
            )
        )
        if cond == "Chagas Disease":
            n_c = n
        else:
            n_l = n
    return {
        "registered": (n_c + n_l) > 0,
        "n_chagas": n_c,
        "n_leish": n_l,
        "name": drug_name,
    }


def wilson_finding(claim, k, n, tag):
    w = stats.wilson_ci(k, n, conf=CI_LEVEL, as_percent=False)
    lo, hi = w["ci"]
    est = w["estimate"]
    holds_low = hi < 0.5
    holds_high = lo > 0.5
    return {
        "claim": claim,
        "value": est,
        "unit": "proportion",
        "ci": f"[{f4(lo)}, {f4(hi)}] 95%",
        "n": n,
        "method": f"Wilson score interval ({tag})",
        "k": k,
        "ci_lo": lo,
        "ci_hi": hi,
        "holds_below_half": holds_low,
        "holds_above_half": holds_high,
    }


def bootstrap_median_potency(compounds, seed=SEED):
    """Cluster bootstrap of per-drug median pChEMBL (one cluster per parent compound)."""
    ids = sorted(compounds)
    if not ids:
        return {"estimate": None, "lo": None, "hi": None}
    medians = np.array([compounds[i]["median_pchembl"] for i in ids], dtype=float)
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(N_BOOT):
        pick = rng.choice(len(ids), size=len(ids), replace=True)
        boots.append(float(np.median(medians[pick])))
    lo, hi = np.percentile(boots, [2.5, 97.5])
    est = float(np.median(medians))
    lo, hi = float(lo), float(hi)
    if lo > est:
        lo = est
    if hi < est:
        hi = est
    return {"estimate": est, "lo": lo, "hi": hi, "n_clusters": len(ids)}


def related_work():
    works = search_works(RELATED_QUERY, per_page=12)
    by_doi = {}
    for w in works:
        doi = (w.get("doi") or "").replace("https://doi.org/", "").strip()
        if doi:
            by_doi[doi] = w
    picked = []
    for row in RELATED_PAPERS:
        doi = row["doi"]
        w = by_doi.get(doi) or {}
        picked.append(
            {
                "doi": doi,
                "title": w.get("title") or row["title"],
                "year": w.get("year") or row.get("year"),
                "authors": w.get("authors"),
                "relevance": row["relevance"],
            }
        )
    verify = verify_citations(picked)
    return picked, verify


def render_brief(r):
    k0 = r["key_findings"][0]
    k1 = r["key_findings"][1]
    k2 = r["key_findings"][2]
    sens_lines = []
    for s in r["sensitivity"]:
        holds = "holds" if s["holds"] else "does not hold"
        sens_lines.append(f"- **{s['what']}:** {s['result']} ({holds} vs pre-registered comparison).")
    rel = []
    for w in r["related_work"]:
        t = w.get("title") or w["doi"]
        rel.append(f"- {t} ([{w['doi']}](https://doi.org/{w['doi']})): {w['relevance']}")
    top = r["tables"]["top_candidates"][:10]
    top_lines = [
        f"| {row['name']} | {row['median_pchembl']:.2f} | {row['n_activities']} | {row['n_documents']} | "
        f"{'yes' if row['in_trial'] else 'no'} |"
        for row in top
    ]
    return f"""# {r['question']}

**Status:** {r['status']} · **Confidence:** {r['confidence']}

## Question

{r['question']}

## Why it matters for Latin America

Repurposing an already-approved medicine can skip years of safety pharmacology and formulation work. Latin American health systems already procure many of these molecules for other indications; a potency-ranked list with trial-registration status is actionable for national formulary and clinical-research prioritisation.

## Pre-registered hypothesis

{r['prereg_hypothesis']}

**Decision rule:** {r['decision_rule']}

## Data

ChEMBL release `{r['chembl_version']}` ({r['chembl_release_date']}), activities with non-null pChEMBL ≥ {r['parameters']['pchembl_min']}, filtered to `target_organism` strings resolved from target search for *Trypanosoma cruzi* and *Leishmania* ({r['cohort']['n_organism_strings']} strings, {r['cohort']['n_activity_rows']} unique activity rows). Approval is `max_phase` 4 on the parent compound. Promiscuity exclusion: > {r['parameters']['promiscuity_targets']} distinct targets at pChEMBL ≥ {r['parameters']['pchembl_min']} ({r['cohort']['n_promiscuous_removed']} removed). ClinicalTrials.gov interventional registrations with condition queries Chagas Disease or Leishmaniasis and intervention query equal to the ChEMBL preferred name.

## Method

Per parent compound we computed median pChEMBL, assay and document counts, and screened promiscuity before the trial check. The primary estimand is the fraction of screened candidates with ≥1 matching trial registration; uncertainty is a Wilson 95% interval tested against the pre-registered null of 0.5. Median potency across candidates uses a cluster bootstrap resampling parent compounds ({r['parameters']['n_bootstrap']} draws, seed {r['parameters']['seed']}).

## Results

After promiscuity screening, **{k1['value']}** approved parent compounds have potent antiparasitic activity in ChEMBL (n = {k1['n']}). Their median per-drug median pChEMBL is **{k2['value']:.2f}** (95% CI {k2['ci']}, cluster bootstrap n = {k2['n']}).

Only **{k0['value']:.2%}** of these candidates have a matching interventional trial registration for Chagas disease or leishmaniasis (k = {k0['k']}, n = {k0['n']}; Wilson 95% CI {k0['ci']}). The pre-registered decision rule: interval entirely below 0.5 supports the gap hypothesis; entirely above 0.5 falsifies it.

### Top candidates by median antiparasitic pChEMBL

| Drug (ChEMBL pref_name) | Median pChEMBL | Activities | Documents | Registered trial |
|-------------------------|----------------|------------|-----------|------------------|
{chr(10).join(top_lines)}

## Sensitivity & triangulation

{chr(10).join(sens_lines)}

## Limitations

{chr(10).join('- ' + x for x in r['limitations'])}

## Related work

{chr(10).join(rel)}

## What would change our mind

A Wilson interval entirely above 0.5 for the trial-registration proportion would falsify the stated gap. A curated WHO ICTRP ingredient list that registers most of these drugs for Chagas or leishmaniasis would overturn the ClinicalTrials.gov triangulation. Expanding to whole-organism `assay_organism` filters without target assignment would change the denominator.

## Next steps

Map each candidate to WHO Essential Medicines List status by country, add PubChem assay triangulation for the top decile, and link mechanisms to human safety targets.
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    plot.style()
    retrieved = datetime.now(timezone.utc).isoformat(timespec="seconds")
    prereg_path = Path(__file__).resolve().parent / "prereg.json"
    prereg = json.loads(prereg_path.read_text())

    ch = ChEMBL(sleep=0.05)
    status = ch.c.get("status.json") or {}
    chembl_version = status.get("chembl_db_version") or "unknown"
    chembl_date = status.get("chembl_release_date") or "unknown"
    p("ChEMBL", chembl_version, chembl_date)

    tc = resolve_organisms(ch, "Trypanosoma cruzi", ["Trypanosoma cruzi"])
    le = resolve_organisms(ch, "Leishmania", ["Leishmania"])
    p("organisms", tc["n_organism_strings"], le["n_organism_strings"])

    phases, phase_meta = pull_approved_phases(ch)
    p("approved phase ids", phase_meta["n_ids"])

    pool, org_meta = build_activity_pool(ch, tc, le)
    p("unique activity rows", len(pool))

    raw_approved = aggregate_by_parent(pool, phases, pmin=P_MIN)
    p("approved parents before promiscuity", len(raw_approved))

    p("promiscuity screen")
    prom_flagged = screen_promiscuity(ch, raw_approved.keys())
    candidates = {k: v for k, v in raw_approved.items() if k not in prom_flagged}

    names = fetch_molecule_names(ch, candidates.keys())
    tr = Trials(sleep=0.12)
    epmc = EuropePMC(sleep=0.08)

    trial_rows = []
    for cid, rec in sorted(candidates.items(), key=lambda x: -x[1]["median_pchembl"]):
        pref = names[cid]["pref_name"] or cid
        hit = trial_hit(tr, pref)
        trial_rows.append({"chembl_id": cid, "name": pref, **hit, **rec})

    k_trial = sum(1 for t in trial_rows if t["registered"])
    n_cand = len(trial_rows)
    primary = wilson_finding(
        "Proportion of promiscuity-screened approved antiparasitic-active candidates with ≥1 "
        "interventional ClinicalTrials.gov registration for Chagas disease or leishmaniasis",
        k_trial,
        n_cand,
        "primary",
    )

    med_boot = bootstrap_median_potency(candidates)
    count_finding = {
        "claim": "Distinct approved (max_phase 4) parent compounds with antiparasitic pChEMBL ≥ 6 after promiscuity exclusion",
        "value": float(n_cand),
        "unit": "compounds",
        "n": n_cand,
        "method": "Exact count among analysed parent compounds (distinct-item count; no bootstrap interval)",
    }
    potency_finding = {
        "claim": "Median of per-drug median antiparasitic pChEMBL across screened approved candidates",
        "value": med_boot["estimate"],
        "unit": "pChEMBL",
        "ci": f"[{f4(med_boot['lo'])}, {f4(med_boot['hi'])}] 95%",
        "n": med_boot["n_clusters"],
        "method": f"Cluster bootstrap on parent compounds ({N_BOOT} resamples, seed {SEED})",
    }

    # Sensitivities
    sens = []

    # S1: pChEMBL >= 7
    cand7 = aggregate_by_parent(pool, phases, pmin=P_SENS)
    cand7 = {k: v for k, v in cand7.items() if k not in prom_flagged}
    names7 = fetch_molecule_names(ch, cand7.keys())
    k7 = 0
    for cid in cand7:
        pref = names7[cid]["pref_name"] or cid
        if trial_hit(tr, pref)["registered"]:
            k7 += 1
    n7 = len(cand7)
    w7 = stats.wilson_ci(k7, n7, conf=CI_LEVEL) if n7 else {"ci": (None, None), "estimate": None}
    lo7, hi7 = w7["ci"]
    holds7 = bool(n7 and hi7 < 0.5)
    sens.append(
        {
            "what": "Potency threshold pChEMBL >= 7 instead of >= 6",
            "result": f"k={k7}/{n7} registered; Wilson 95% CI [{f4(lo7)}, {f4(hi7)}] on proportion",
            "holds": holds7,
        }
    )

    # S2: functional assays only
    cand_f = aggregate_by_parent(pool, phases, pmin=P_MIN, assay_types={"F"})
    cand_f = {k: v for k, v in cand_f.items() if k not in prom_flagged}
    names_f = fetch_molecule_names(ch, cand_f.keys())
    kf = 0
    for cid in cand_f:
        pref = names_f[cid]["pref_name"] or cid
        if trial_hit(tr, pref)["registered"]:
            kf += 1
    nf = len(cand_f)
    wf = stats.wilson_ci(kf, nf, conf=CI_LEVEL) if nf else {"ci": (None, None), "estimate": None}
    lof, hif = wf["ci"]
    holds_f = bool(nf and hif < 0.5)
    sens.append(
        {
            "what": "Functional assays only (assay_type F)",
            "result": f"k={kf}/{nf} registered; Wilson 95% CI [{f4(lof)}, {f4(hif)}] on proportion",
            "holds": holds_f,
        }
    )

    # S3: Europe PMC for top 5
    top5 = trial_rows[:5]
    epmc_counts = []
    for row in top5:
        q = f'("{row["name"]}") AND (trypanosoma OR leishmania) AND (SRC:MED)'
        cnt = int(epmc.count(q))
        epmc_counts.append({"name": row["name"], "n_papers": cnt})
    med_cnt = int(np.median([x["n_papers"] for x in epmc_counts])) if epmc_counts else 0
    n_with_lit = sum(1 for x in epmc_counts if x["n_papers"] > 0)
    holds_epmc = n_with_lit >= 3
    sens.append(
        {
            "what": "Europe PMC publication counts for top five candidates by median pChEMBL",
            "result": f"{n_with_lit}/5 top candidates have ≥1 MED-indexed paper mentioning the drug with trypanosoma or leishmania; median count {med_cnt}",
            "holds": holds_epmc,
        }
    )

    related, cite_info = related_work()

    # Figures
    import matplotlib.pyplot as plt

    show = trial_rows[: min(15, len(trial_rows))]
    if show:
        fig, ax = plt.subplots(figsize=(7, max(4, 0.35 * len(show))))
        y = np.arange(len(show))
        vals = [r["median_pchembl"] for r in show]
        colors = [plot.SERIES[2] if r["registered"] else plot.SERIES[0] for r in show]
        ax.barh(y, vals, color=colors)
        ax.set_yticks(y)
        ax.set_yticklabels([r["name"][:40] for r in show])
        ax.set_xlabel("Median antiparasitic pChEMBL")
        ax.invert_yaxis()
        ax.text(0.02, 0.02, "Teal = trial registered; coral = no matching registration", transform=ax.transAxes, fontsize=8)
        fig.tight_layout()
        fig.savefig(fig_dir / "fig1_potency_top_candidates.png", dpi=150)
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(4.5, 3.5))
    labels = ["In trial", "Not in trial"]
    sizes = [k_trial, n_cand - k_trial]
    ax.bar(labels, sizes, color=[plot.SERIES[2], plot.SERIES[0]])
    ax.set_ylabel("Approved antiparasitic candidates (n)")
    ax.set_title(f"Trial registration gap (Wilson CI {primary['ci']})")
    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_trial_gap.png", dpi=150)
    plt.close(fig)

    decision_met = primary["holds_below_half"]
    status_label = "completed" if n_cand >= 5 else "inconclusive"
    confidence = 0.72 if decision_met and n_cand >= 10 else (0.55 if n_cand >= 5 else 0.4)
    if not decision_met and not primary["holds_above_half"]:
        confidence = min(confidence, 0.62)

    limitations = [
        "ChEMBL records published bioactivity only; absence of activity is not evidence of inactivity.",
        f"Promiscuity screen removed {len(prom_flagged)} compounds above {PROMISC_MIN_TARGETS} targets at pChEMBL ≥ {P_MIN}; uncached promiscuity calls may miss rare frequent hitters.",
        "Trial matching uses ChEMBL preferred names against ClinicalTrials.gov intervention free text; salts, brands and spelling variants are missed.",
        "Target-organism filters include molecular targets and phenotypic formats; confidence_score was not used because whole-organism assays legitimately score 1.",
        f"Activity pull used {tc['n_organism_strings'] + le['n_organism_strings']} organism strings; assays annotated only at assay_organism without a matching target_organism are excluded.",
    ]

    top_table = [
        {
            "chembl_id": r["chembl_id"],
            "name": r["name"],
            "median_pchembl": r["median_pchembl"],
            "n_activities": r["n_activities"],
            "n_documents": r["n_documents"],
            "in_trial": r["registered"],
        }
        for r in trial_rows[:20]
    ]

    datasets = [
        {
            "key": "chembl",
            "title": f"ChEMBL ({chembl_version})",
            "version": chembl_version,
            "url": "https://www.ebi.ac.uk/chembl/",
            "doi_display": "10.6019/CHEMBL",
            "n_records": len(pool),
        },
        {
            "key": "clinicaltrials",
            "title": "ClinicalTrials.gov API v2",
            "version": "v2",
            "url": "https://clinicaltrials.gov/api/v2",
            "n_records": n_cand,
        },
        {
            "key": "europepmc",
            "title": "Europe PMC REST API",
            "url": "https://www.ebi.ac.uk/europepmc/webservices/rest",
            "n_records": sum(x["n_papers"] for x in epmc_counts),
        },
    ]

    result = {
        "slug": "approved-drug-repurposing-ntd",
        "question": "Which already-approved drugs have reported antiparasitic activity, and how many are in disease-specific trials?",
        "status": status_label,
        "key_findings": [primary, count_finding, potency_finding],
        "data": {
            "sources": [
                {
                    "name": "ChEMBL activities",
                    "query": f"target_organism in T.cruzi/Leishmania strings, pchembl>={P_MIN}",
                    "n_records": len(pool),
                    "retrieved_at": retrieved,
                },
                {
                    "name": "ClinicalTrials.gov",
                    "query": f"INTERVENTIONAL × (Chagas Disease OR Leishmaniasis) × intervention name",
                    "n_records": n_cand,
                    "retrieved_at": retrieved,
                },
            ],
            "n_records_analysed": len(pool),
            "datasets": datasets,
            "provenance": {"chembl": ch.provenance(), "trials": tr.provenance(), "europepmc": epmc.provenance()},
        },
        "sensitivity": sens,
        "limitations": limitations,
        "confidence": confidence,
        "figures": [
            {"file": "figures/fig1_potency_top_candidates.png", "caption": "Top approved candidates by median antiparasitic pChEMBL; colour indicates ClinicalTrials.gov registration."},
            {"file": "figures/fig2_trial_gap.png", "caption": "Count of screened candidates with versus without a matching interventional trial registration."},
        ],
        "countries": ["AR", "BO", "BR", "CL", "CO", "EC", "MX", "PE", "PY", "VE"],
        "related_work": related,
        "capability_gaps": [],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path=str(prereg_path)),
        "runtime_s": round(time.time() - t0, 1),
        "model": "composer",
        "chembl_version": chembl_version,
        "chembl_release_date": chembl_date,
        "prereg_hypothesis": prereg["hypothesis"],
        "decision_rule": prereg["decision_rule"],
        "parameters": {
            "pchembl_min": P_MIN,
            "pchembl_sensitivity": P_SENS,
            "promiscuity_targets": PROMISC_MIN_TARGETS,
            "seed": SEED,
            "n_bootstrap": N_BOOT,
        },
        "cohort": {
            "n_organism_strings": tc["n_organism_strings"] + le["n_organism_strings"],
            "n_activity_rows": len(pool),
            "n_approved_before_promiscuity": len(raw_approved),
            "n_promiscuous_removed": len(prom_flagged),
            "n_candidates": n_cand,
            "organism_resolution": {"tc": tc, "le": le},
            "phase_meta": phase_meta,
        },
        "tables": {"top_candidates": top_table, "epmc_top5": epmc_counts, "trial_detail": trial_rows},
        "citations": cite_info,
        "primary_decision": {
            "null": 0.5,
            "supports_hypothesis": decision_met,
            "falsified": primary["holds_above_half"],
        },
    }

    result = clean(result)
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    dst_prereg = out / "prereg.json"
    if prereg_path.resolve() != dst_prereg.resolve():
        shutil.copy2(prereg_path, dst_prereg)
    (out / "brief.md").write_text(render_brief(result))

    val = validate_result(out / "result.json")
    p("validate:", val or "OK")
    if val:
        raise SystemExit(val)
    p("done in", result["runtime_s"], "s")


if __name__ == "__main__":
    main()
