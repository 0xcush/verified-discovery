#!/usr/bin/env python3
"""Same-paper parasite versus human enzyme IC50 selectivity on pre-registered pairs."""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "lib"))

from bio.chembl import ChEMBL  # noqa: E402
from bio.pubchem import PubChem  # noqa: E402
from bio.targets import UniProt  # noqa: E402
from biotech import stats  # noqa: E402
from biotech.screening import verify_cid  # noqa: E402
from latam import plot  # noqa: E402
from latam.brief import validate_result  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import search_works, verify_citations  # noqa: E402

SEED = 7
N_BOOT = 4000
MIN_UNITS = 15
MARGIN = 1.0
DOMINANT_DOC = "CHEMBL1201862"
PROM_MIN_TARGETS = 10
PCHEMBL_PROM = 6.0
MAX_PUBCHEM_CIDS = 25
WORKER_MODEL = "cursor-composer"

PAIR_SPECS = [
    {
        "key": "cruzipain_cathepsin_l",
        "parasite_label": "Trypanosoma cruzi cruzipain",
        "human_label": "Human cathepsin L (CTSL)",
        "parasite_up_query": '(protein_name:cruzipain) AND (organism_name:"Trypanosoma cruzi")',
        "human_up_query": '(gene:CTSL) AND (organism_name:"Homo sapiens")',
        "human_target_pick": re.compile(r"cathepsin.*\bl\b", re.I),
        "human_target_reject": re.compile(r"\bL and K\b", re.I),
    },
    {
        "key": "tcruzi_cyp51_human_cyp51a1",
        "parasite_label": "Trypanosoma cruzi sterol 14-alpha demethylase (CYP51)",
        "human_label": "Human lanosterol 14-alpha demethylase (CYP51A1)",
        "parasite_up_query": '(gene:CYP51) AND (organism_name:"Trypanosoma cruzi")',
        "human_up_query": '(gene:CYP51A1) AND (organism_name:"Homo sapiens")',
        "human_target_pick": None,
        "human_target_reject": None,
    },
    {
        "key": "leishmania_tr_human_gr",
        "parasite_label": "Leishmania donovani trypanothione reductase",
        "human_label": "Human glutathione reductase",
        "parasite_up_query": '(protein_name:"trypanothione reductase") AND (organism_name:"Leishmania donovani")',
        "human_up_query": '(gene:GSR) AND (organism_name:"Homo sapiens")',
        "human_target_pick": re.compile(r"glutathione reductase", re.I),
        "human_target_reject": None,
    },
]

LIT_QUERIES = [
    "Chagas cruzipain inhibitor selectivity cathepsin",
    "Trypanosoma cruzi CYP51 azole selectivity",
    "Leishmania trypanothione reductase inhibitor selectivity",
]


def _f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def ci_text(est, lo, hi):
    if lo is None or hi is None:
        return None
    return f"[{lo:.4f}, {hi:.4f}] 95%"


def median_bootstrap(values, cluster, n_boot=N_BOOT, seed=SEED):
    values = np.asarray(values, float)
    if values.size == 0:
        return {"estimate": None, "ci": None, "ci_text": None, "n": 0, "n_units": 0, "degenerate": True}
    cluster = np.asarray(cluster)
    est = float(np.median(values))

    def stat(v):
        return float(np.median(v))

    boot = stats.bootstrap_ci(values, stat, n_boot=n_boot, seed=seed, cluster=cluster)
    lo, hi = boot["ci"]
    return {
        "estimate": est,
        "ci": [float(lo), float(hi)],
        "ci_text": ci_text(est, lo, hi),
        "n": int(values.size),
        "n_units": int(boot.get("n_units") or len(set(cluster))),
        "degenerate": bool(boot.get("degenerate")),
    }


def resolve_accession(uniprot, query):
    rows = uniprot.search(query, size=5)
    if not rows:
        return None, "no_uniprot_hit"
    acc = rows[0].get("primaryAccession")
    if not acc:
        return None, "no_accession_on_hit"
    return str(acc).upper(), None


def pick_chembl_target(targets, pick_re=None, reject_re=None):
    if not targets:
        return None, "no_chembl_target"
    singles = [t for t in targets if (t.get("target_type") or "").upper() == "SINGLE PROTEIN"]
    pool = singles or list(targets)
    if pick_re is not None:
        filtered = [t for t in pool if pick_re.search(t.get("pref_name") or "")]
        if reject_re is not None:
            filtered = [t for t in filtered if not reject_re.search(t.get("pref_name") or "")]
        if filtered:
            pool = filtered
    pool = sorted(pool, key=lambda t: t.get("target_chembl_id") or "")
    return pool[0], None


def resolve_pair(spec, uniprot, chembl):
    out = {"key": spec["key"], "parasite_label": spec["parasite_label"], "human_label": spec["human_label"]}
    p_acc, p_err = resolve_accession(uniprot, spec["parasite_up_query"])
    h_acc, h_err = resolve_accession(uniprot, spec["human_up_query"])
    out["parasite_accession"] = p_acc
    out["human_accession"] = h_acc
    out["parasite_accession_error"] = p_err
    out["human_accession_error"] = h_err
    by_p, un_p = ({}, []) if not p_acc else chembl.targets_by_accession([p_acc])
    by_h, un_h = ({}, []) if not h_acc else chembl.targets_by_accession([h_acc])
    out["parasite_targets_n"] = len(by_p.get(p_acc, [])) if p_acc else 0
    out["human_targets_n"] = len(by_h.get(h_acc, [])) if h_acc else 0
    out["parasite_unresolved_accession"] = p_acc in un_p if p_acc else False
    out["human_unresolved_accession"] = h_acc in un_h if h_acc else False
    pt, pt_err = pick_chembl_target(by_p.get(p_acc, []) if p_acc else [])
    ht, ht_err = pick_chembl_target(
        by_h.get(h_acc, []) if h_acc else [],
        spec.get("human_target_pick"),
        spec.get("human_target_reject"),
    )
    out["parasite_target"] = pt
    out["human_target"] = ht
    out["parasite_target_error"] = pt_err
    out["human_target_error"] = ht_err
    if pt:
        out["parasite_target_id"] = pt.get("target_chembl_id")
        out["parasite_target_name"] = pt.get("pref_name")
    if ht:
        out["human_target_id"] = ht.get("target_chembl_id")
        out["human_target_name"] = ht.get("pref_name")
    return out


def pull_ic50(chembl, target_id):
    recs, info = chembl.activities_with_assay(
        target_chembl_id=target_id,
        standard_type="IC50",
        assay_type="B",
        require_pchembl=True,
        min_confidence=8,
    )
    info = dict(info or {})
    info["target_chembl_id"] = target_id
    info["n_rows"] = len(recs)
    return recs, info


def pull_ic50_loose(chembl, target_id):
    """Same pull without confidence filter to report how many rows confidence removes."""
    recs_all, info_all = chembl.activities_with_assay(
        target_chembl_id=target_id,
        standard_type="IC50",
        assay_type="B",
        require_pchembl=True,
        min_confidence=None,
    )
    recs_hi, info_hi = pull_ic50(chembl, target_id)
    dropped = int((info_all or {}).get("n_dropped_low_confidence") or 0)
    if not dropped and recs_all:
        dropped = max(0, len(recs_all) - len(recs_hi))
    return recs_hi, info_hi, {"n_before_confidence": len(recs_all), "n_dropped_confidence": dropped}


def median_table(rows):
    """(molecule, document) -> median pchembl."""
    bucket = defaultdict(list)
    smiles = {}
    for r in rows:
        mol = r.get("molecule_chembl_id")
        doc = r.get("document_chembl_id")
        p = _f(r.get("pchembl_value"))
        if not mol or not doc or p is None:
            continue
        rel = (r.get("standard_relation") or "").strip()
        if rel and rel != "=":
            continue
        bucket[(mol, doc)].append(p)
        if r.get("canonical_smiles"):
            smiles[mol] = r.get("canonical_smiles")
    out = {}
    for key, vals in bucket.items():
        out[key] = float(np.median(vals))
    return out, smiles


def paired_units(parasite_med, human_med, exclude_docs=(), exclude_mols=()):
    exd = set(exclude_docs or ())
    exm = set(exclude_mols or ())
    keys = set(parasite_med) & set(human_med)
    units = []
    for key in sorted(keys):
        if key[1] in exd or key[0] in exm:
            continue
        delta = parasite_med[key] - human_med[key]
        units.append(
            {
                "molecule_chembl_id": key[0],
                "document_chembl_id": key[1],
                "parasite_pchembl": parasite_med[key],
                "human_pchembl": human_med[key],
                "delta_pchembl": delta,
            }
        )
    return units


def rule_status(ci):
    if not ci:
        return "not_estimable"
    lo, hi = ci
    if hi < MARGIN:
        return "rule_met_below_margin"
    if lo > MARGIN:
        return "falsified_clears_margin"
    return "inconclusive_straddles"


def analyse_units(units, cluster_field="document_chembl_id"):
    if len(units) < MIN_UNITS:
        return {
            "estimable": False,
            "n_units": len(units),
            "reason": f"fewer_than_{MIN_UNITS}_units",
        }
    deltas = [u["delta_pchembl"] for u in units]
    clusters = [u[cluster_field] for u in units]
    med = median_bootstrap(deltas, clusters)
    med["rule"] = rule_status(med.get("ci"))
    med["estimable"] = True
    med["n_units"] = len(units)
    return med


def promiscuous_molecules(chembl, mol_ids):
    per, panel_info = chembl.promiscuity_panel(list(mol_ids), pchembl_min=PCHEMBL_PROM)
    bad = set()
    for mid, rec in (per or {}).items():
        st = rec.get("status")
        if st not in ("measured", "zero"):
            continue
        n = rec.get("n_targets")
        if n is not None and int(n) >= PROM_MIN_TARGETS:
            bad.add(mid)
    return bad, panel_info


def cid_from_smiles(pc, smiles):
    if not smiles:
        return None, "no_smiles"
    try:
        body = pc.c.post("compound/smiles/cid/JSON", body={"smiles": smiles})
    except RuntimeError:
        return None, "smiles_not_standardized"
    lst = ((body or {}).get("IdentifierList") or {}).get("CID") or []
    if not lst:
        return None, "unresolved"
    return int(lst[0]), None


def sample_cids_for_triangulation(units, smiles_by_mol, pc, chembl, rng):
    """Document-stratified sample of up to MAX_PUBCHEM_CIDS verified CIDs."""
    by_doc = defaultdict(list)
    for u in units:
        by_doc[u["document_chembl_id"]].append(u["molecule_chembl_id"])
    docs = sorted(by_doc)
    if not docs:
        return [], {"n_attempted": 0, "n_verified": 0}
    picked_mols = []
    i = 0
    while len(picked_mols) < MAX_PUBCHEM_CIDS and i < len(docs) * 50:
        doc = docs[i % len(docs)]
        mols = by_doc[doc]
        mol = mols[int(rng.integers(0, len(mols)))]
        if mol not in picked_mols:
            picked_mols.append(mol)
        i += 1
    out = []
    meta = {"n_attempted": 0, "n_verified": 0, "n_unresolved_cid": 0, "details": []}
    for mol in picked_mols[:MAX_PUBCHEM_CIDS]:
        meta["n_attempted"] += 1
        smi = smiles_by_mol.get(mol)
        if not smi:
            mrecs = chembl.molecules(molecule_chembl_id=mol, max_records=1)
            if mrecs:
                smi = (mrecs[0].get("molecule_structures") or {}).get("canonical_smiles")
        cid, err = cid_from_smiles(pc, smi) if smi else (None, "no_smiles")
        if cid is None:
            meta["n_unresolved_cid"] += 1
            meta["details"].append({"mol": mol, "status": err})
            continue
        ident = verify_cid(cid, client=pc)
        if not ident.get("exists"):
            meta["n_unresolved_cid"] += 1
            meta["details"].append({"mol": mol, "cid": cid, "status": "cid_not_found"})
            continue
        meta["n_verified"] += 1
        out.append({"mol": mol, "cid": cid, "formula": ident.get("formula"), "title": ident.get("title")})
    return out, meta


def pubchem_selectivity_fraction(pc, cid, parasite_acc, human_acc, allowed_aids):
    rows = pc.assay_summary(int(cid))
    if pc.truncated:
        return None, {"status": "truncated", "n_rows": len(rows)}
    by_aid = defaultdict(lambda: {"parasite": set(), "human": set()})
    for r in rows:
        aid = r.get("AID") or r.get("aid")
        if aid is None:
            continue
        aid = int(aid)
        if allowed_aids is not None and aid not in allowed_aids:
            continue
        acc = (r.get("Target Accession") or r.get("target_accession") or "").strip().upper()
        outcome = (r.get("Activity Outcome") or r.get("activity_outcome") or "").strip().lower()
        if not acc or not outcome:
            continue
        if acc == parasite_acc.upper():
            by_aid[aid]["parasite"].add(outcome)
        elif acc == human_acc.upper():
            by_aid[aid]["human"].add(outcome)
    flags = []
    aids_used = []
    for aid, ch in by_aid.items():
        if not ch["parasite"] or not ch["human"]:
            continue
        para_active = any("active" in o for o in ch["parasite"])
        human_inactive = any(o == "inactive" for o in ch["human"])
        flags.append(1 if (para_active and human_inactive) else 0)
        aids_used.append(aid)
    if not flags:
        return None, {"status": "no_comparable_aids", "n_rows": len(rows)}
    return float(np.mean(flags)), {"status": "measured", "n_aids": len(flags), "aids": aids_used, "n_rows": len(rows)}


def triangulate_pair(pc, pair_resolved, units, smiles_by_mol, chembl, rng):
    if not units or len(units) < MIN_UNITS:
        return {"estimable": False, "reason": "pair_not_estimable"}
    p_acc = pair_resolved.get("parasite_accession")
    h_acc = pair_resolved.get("human_accession")
    if not p_acc or not h_acc:
        return {"estimable": False, "reason": "missing_accession"}
    aids_p = set(int(a) for a in pc.aids_for_accession(p_acc))
    aids_h = set(int(a) for a in pc.aids_for_accession(h_acc))
    allowed = aids_p | aids_h
    cids, pick_meta = sample_cids_for_triangulation(units, smiles_by_mol, pc, chembl, rng)
    per_cid = []
    for item in cids:
        frac, info = pubchem_selectivity_fraction(pc, item["cid"], p_acc, h_acc, allowed)
        per_cid.append({**item, "fraction": frac, **info})
    measured = [r for r in per_cid if r.get("fraction") is not None]
    if len(measured) < 3:
        return {
            "estimable": False,
            "reason": "too_few_pubchem_measurements",
            "n_cids_verified": pick_meta.get("n_verified"),
            "per_cid": per_cid,
            "pick_meta": pick_meta,
            "n_aids_parasite": len(aids_p),
            "n_aids_human": len(aids_h),
        }
    vals = np.array([r["fraction"] for r in measured], float)
    aids_all = []
    for r in measured:
        aids_all.extend(r.get("aids") or [])
    if not aids_all:
        clusters = [r["cid"] for r in measured]
    else:
        # one row per CID; cluster list aligned to vals uses first aid per cid
        clusters = []
        for r in measured:
            aids = r.get("aids") or [r["cid"]]
            clusters.append(aids[0])
    est = float(np.mean(vals))

    def stat(v):
        return float(np.mean(v))

    boot = stats.bootstrap_ci(vals, stat, n_boot=min(N_BOOT, 2000), seed=SEED, cluster=clusters)
    lo, hi = boot["ci"]
    return {
        "estimable": True,
        "estimate": est,
        "ci": [float(lo), float(hi)],
        "ci_text": ci_text(est, lo, hi),
        "n_cids": len(measured),
        "n_aids_parasite": len(aids_p),
        "n_aids_human": len(aids_h),
        "per_cid": per_cid,
        "pick_meta": pick_meta,
        "holds": lo > 0.0,
    }


def pull_ki_units(chembl, parasite_id, human_id):
    recs_p, _ = chembl.activities_with_assay(
        target_chembl_id=parasite_id,
        standard_type="Ki",
        assay_type="B",
        require_pchembl=True,
        min_confidence=8,
    )
    recs_h, _ = chembl.activities_with_assay(
        target_chembl_id=human_id,
        standard_type="Ki",
        assay_type="B",
        require_pchembl=True,
        min_confidence=8,
    )
    mp, _ = median_table(recs_p)
    mh, _ = median_table(recs_h)
    return paired_units(mp, mh)


def related_work():
    works = []
    seen = set()
    for q in LIT_QUERIES:
        for w in search_works(q, per_page=5):
            doi = (w.get("doi") or "").strip()
            if not doi or doi in seen:
                continue
            seen.add(doi)
            works.append(
                {
                    "doi": doi,
                    "title": w.get("title") or "",
                    "year": w.get("year"),
                    "authors": w.get("authors"),
                    "relevance": q,
                }
            )
            if len(works) >= 5:
                break
        if len(works) >= 5:
            break
    verify_citations(works)
    return works[:5]


def run_pair(spec, uniprot, chembl):
    resolved = resolve_pair(spec, uniprot, chembl)
    if not resolved.get("parasite_target_id") or not resolved.get("human_target_id"):
        resolved["primary"] = {"estimable": False, "reason": "target_resolution_failed"}
        return resolved
    recs_p, info_p, conf_p = pull_ic50_loose(chembl, resolved["parasite_target_id"])
    recs_h, info_h, conf_h = pull_ic50_loose(chembl, resolved["human_target_id"])
    mp, smi_p = median_table(recs_p)
    mh, smi_h = median_table(recs_h)
    smiles = {**smi_p, **smi_h}
    units = paired_units(mp, mh)
    primary = analyse_units(units)
    primary["confidence_filter"] = {
        "parasite": conf_p,
        "human": conf_h,
        "pull_info_parasite": {k: info_p.get(k) for k in info_p if k.startswith("n_")},
        "pull_info_human": {k: info_h.get(k) for k in info_h if k.startswith("n_")},
    }
    resolved["units"] = units
    resolved["primary"] = primary
    resolved["smiles_by_mol"] = smiles
    return resolved


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    outdir = args.out
    figdir = outdir / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    here = Path(__file__).resolve().parent
    t0 = time.time()

    chembl = ChEMBL()
    uniprot = UniProt()
    pc = PubChem()
    rng = np.random.default_rng(SEED)

    try:
        st = chembl.c.get("status")
        release = (st or {}).get("chembl_db_version")
    except Exception:
        release = None
    pairs_out = []
    for spec in PAIR_SPECS:
        pairs_out.append(run_pair(spec, uniprot, chembl))

    # Sensitivities on estimable pairs only (applied per pair, stored aggregate)
    sens_entries = []
    prom_excl_results = []
    mol_cluster_results = []
    drop_doc_results = []
    ki_results = []
    tri_results = []

    for pr in pairs_out:
        key = pr["key"]
        units = pr.get("units") or []
        if not pr.get("primary", {}).get("estimable"):
            continue
        # molecule cluster
        mol_cluster = analyse_units(units, cluster_field="molecule_chembl_id")
        mol_cluster_results.append({"pair": key, **mol_cluster})
        units_nodoc = [u for u in units if u["document_chembl_id"] != DOMINANT_DOC]
        drop_doc = analyse_units(units_nodoc)
        drop_doc_results.append({"pair": key, **drop_doc})
        bad, _panel = promiscuous_molecules(chembl, {u["molecule_chembl_id"] for u in units})
        units_noprom = [u for u in units if u["molecule_chembl_id"] not in bad]
        prom_ex = analyse_units(units_noprom)
        prom_excl_results.append({"pair": key, "n_promiscuous_removed": len(bad), **prom_ex})
        ki_units = pull_ki_units(chembl, pr["parasite_target_id"], pr["human_target_id"])
        ki_an = analyse_units(ki_units)
        ki_results.append({"pair": key, **ki_an, "n_ki_units": len(ki_units)})
        tri = triangulate_pair(pc, pr, units, pr.get("smiles_by_mol") or {}, chembl, rng)
        tri["pair"] = key
        tri_results.append(tri)

    def sens_row(label, pairs_stats, null_rule=MARGIN, above=False):
        parts = []
        holds_all = True
        any_est = False
        for row in pairs_stats:
            if not row.get("estimable"):
                holds_all = False
                parts.append(f"{row.get('pair')}: not estimable")
                continue
            any_est = True
            ci = row.get("ci")
            if not ci:
                holds_all = False
                continue
            lo, hi = ci
            if above:
                ok = lo > null_rule
            else:
                ok = hi < null_rule
            if not ok:
                holds_all = False
            est = row.get("estimate")
            parts.append(
                f"{row['pair']}: median delta {est:.4f} {row.get('ci_text') or ''} n={row.get('n_units')}"
            )
        return {
            "what": label,
            "result": "; ".join(parts) if parts else "no estimable pairs",
            "holds": bool(any_est and holds_all),
        }

    sens_entries.append(
        sens_row("Bootstrap clustered on molecule_chembl_id", mol_cluster_results)
    )
    sens_entries.append(
        sens_row(f"Exclude document {DOMINANT_DOC}", drop_doc_results)
    )
    sens_entries.append(
        sens_row(
            f"Exclude promiscuous molecules (>={PROM_MIN_TARGETS} targets at pchembl>={PCHEMBL_PROM})",
            prom_excl_results,
        )
    )
    sens_entries.append(sens_row("Ki same-paper paired units", ki_results))

    tri_parts = []
    tri_holds = True
    for tr in tri_results:
        if not tr.get("estimable"):
            tri_holds = False
            tri_parts.append(f"{tr.get('pair')}: {tr.get('reason')}")
        else:
            tri_parts.append(
                f"{tr['pair']}: PubChem selective-active fraction {tr['estimate']:.4f} {tr['ci_text']} "
                f"(n_cids={tr['n_cids']})"
            )
            if not (tr.get("ci") and tr["ci"][0] > 0.0):
                tri_holds = False
    sens_entries.append(
        {
            "what": "PubChem triangulation (parasite active and human inactive on shared AIDs)",
            "result": "; ".join(tri_parts) if tri_parts else "no triangulation",
            "holds": bool(tri_results and tri_holds),
        }
    )

    findings = []
    n_estimable = 0
    for pr in pairs_out:
        prim = pr.get("primary") or {}
        if not prim.get("estimable"):
            findings.append(
                {
                    "claim": (
                        f"{pr['parasite_label']} versus {pr['human_label']}: same-paper IC50 selectivity "
                        f"is not estimable (n={prim.get('n_units', len(pr.get('units') or []))} "
                        f"molecule-document units; minimum {MIN_UNITS})."
                    ),
                    "value": float(prim.get("n_units") or len(pr.get("units") or [])),
                    "unit": "molecule-document units",
                    "n": int(prim.get("n_units") or len(pr.get("units") or [])),
                    "method": "ChEMBL IC50 paired units",
                }
            )
            continue
        n_estimable += 1
        est = prim["estimate"]
        lo, hi = prim["ci"]
        findings.append(
            {
                "claim": (
                    f"{pr['parasite_label']} versus {pr['human_label']}: median same-paper parasite-minus-human "
                    f"IC50 pChEMBL is {est:.4f} (95% CI {prim['ci_text']}, n={prim['n_units']} units, "
                    f"rule status {prim.get('rule')})."
                ),
                "value": float(est),
                "unit": "pChEMBL",
                "ci": prim["ci_text"],
                "n": int(prim["n_units"]),
                "method": "document-clustered bootstrap median",
            }
        )

    if n_estimable == 0:
        status = "inconclusive"
    else:
        status = "completed"

    limitations = [
        "ChEMBL holds published IC50 values only; the denominator is molecule-document pairs measured on both proteins in one paper, not all synthesised analogues.",
        "confidence_score >= 8 removes low-confidence target assignments; counts of dropped rows are reported per target pull.",
        "Human cathepsin L maps to more than one ChEMBL target; the analysis keeps a single SINGLE PROTEIN cathepsin L entry and does not assay the dual cathepsin L/K target.",
        "PubChem triangulation uses deposited screening outcomes on a small document-stratified CID sample and cannot recover unpublished negatives.",
    ]

    unmapped = []
    for pr in pairs_out:
        if pr.get("parasite_accession_error"):
            unmapped.append(f"{pr['key']} parasite UniProt: {pr['parasite_accession_error']}")
        if pr.get("human_accession_error"):
            unmapped.append(f"{pr['key']} human UniProt: {pr['human_accession_error']}")
        if pr.get("parasite_target_error") and not pr.get("parasite_target_id"):
            unmapped.append(f"{pr['key']} parasite ChEMBL: {pr['parasite_target_error']}")
        if pr.get("human_target_error") and not pr.get("human_target_id"):
            unmapped.append(f"{pr['key']} human ChEMBL: {pr['human_target_error']}")
    if unmapped:
        limitations.append("Identifier resolution failures: " + "; ".join(unmapped))

    confidence = 0.55 if n_estimable == 0 else 0.62
    if n_estimable >= 2:
        confidence = 0.68
    for pr in pairs_out:
        prim = pr.get("primary") or {}
        if prim.get("estimable") and prim.get("rule") == "inconclusive_straddles":
            confidence -= 0.05
    confidence = float(max(0.35, min(0.82, confidence)))

    now = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    works = related_work()

    total_units = sum(len(pr.get("units") or []) for pr in pairs_out)
    n_rows = sum(
        (pr.get("primary") or {}).get("confidence_filter", {}).get("parasite", {}).get("n_before_confidence", 0)
        + (pr.get("primary") or {}).get("confidence_filter", {}).get("human", {}).get("n_before_confidence", 0)
        for pr in pairs_out
    )

    question = (
        "For ChEMBL molecule-document pairs with IC50 pChEMBL on both a pre-registered parasite enzyme "
        "and its named human homologue at confidence_score >= 8, is the median parasite-minus-human "
        "pChEMBL below 1.0 with a document-clustered 95% interval lying entirely below 1.0?"
    )

    prereg = json.loads((here / "prereg.json").read_text())

    result = {
        "slug": "parasite-human-selectivity",
        "question": question,
        "status": status,
        "key_findings": findings,
        "data": {
            "sources": [
                {
                    "name": "ChEMBL",
                    "query": "activities_with_assay IC50 assay_type B require_pchembl min_confidence 8 on six resolved targets",
                    "n_records": int(n_rows),
                    "retrieved_at": now,
                },
                {
                    "name": "PubChem",
                    "query": "assay_summary and aids_for_accession for triangulation sample",
                    "n_records": int(sum(len(t.get("per_cid") or []) for t in tri_results)),
                    "retrieved_at": now,
                },
                {
                    "name": "UniProt",
                    "query": "accession resolution for three parasite-human pairs",
                    "n_records": 6,
                    "retrieved_at": now,
                },
            ],
            "n_records_analysed": int(total_units),
            "datasets": [
                {
                    "key": "chembl",
                    "title": "ChEMBL",
                    "version": release or "live REST",
                    "doi_display": release or "ChEMBL live REST",
                    "url": "https://www.ebi.ac.uk/chembl/",
                    "n_records": int(n_rows),
                },
                {
                    "key": "pubchem",
                    "title": "PubChem",
                    "version": "PUG-REST",
                    "doi_display": "PubChem PUG-REST",
                    "url": "https://pubchem.ncbi.nlm.nih.gov/",
                    "n_records": int(sum(len(t.get("per_cid") or []) for t in tri_results)),
                },
            ],
            "provenance": {"chembl_release": release, "seed": SEED, "n_boot": N_BOOT},
        },
        "sensitivity": sens_entries,
        "limitations": limitations,
        "confidence": confidence,
        "figures": [],
        "countries": ["all LATAM"],
        "related_work": works,
        "capability_gaps": [],
        "preregistered": True,
        "exploratory": False,
        "runtime_s": None,
        "model": WORKER_MODEL,
        "pairs": [
            {
                "key": pr["key"],
                "parasite_label": pr["parasite_label"],
                "human_label": pr["human_label"],
                "parasite_accession": pr.get("parasite_accession"),
                "human_accession": pr.get("human_accession"),
                "parasite_target_id": pr.get("parasite_target_id"),
                "human_target_id": pr.get("human_target_id"),
                "parasite_target_name": pr.get("parasite_target_name"),
                "human_target_name": pr.get("human_target_name"),
                "n_units": len(pr.get("units") or []),
                "primary": pr.get("primary"),
            }
            for pr in pairs_out
        ],
        "triangulation": tri_results,
    }

    # Figures
    plot.style()
    import matplotlib.pyplot as plt

    estimable = [pr for pr in pairs_out if (pr.get("primary") or {}).get("estimable")]
    if estimable:
        fig, ax = plt.subplots(figsize=(7.5, 4.5))
        labels = []
        ests = []
        err_lo = []
        err_hi = []
        colors = []
        palette = ["#2a78d6", "#1baf7a", "#eb6834"]
        for i, pr in enumerate(estimable):
            prim = pr["primary"]
            short = pr["key"].replace("_", "\n")
            labels.append(short)
            est = prim["estimate"]
            lo, hi = prim["ci"]
            ests.append(est)
            err_lo.append(est - lo)
            err_hi.append(hi - est)
            colors.append(palette[i % len(palette)])
        x = np.arange(len(labels))
        ax.bar(x, ests, color=colors, yerr=[err_lo, err_hi], capsize=4)
        ax.axhline(MARGIN, color="#898781", linestyle="--", linewidth=1, label="1 log margin")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel("Median parasite − human pChEMBL")
        ax.set_title("Same-paper IC50 selectivity by enzyme pair")
        ax.legend()
        plot.save(fig, figdir / "fig1_median_delta_by_pair.png")
        result["figures"].append(
            {
                "file": "figures/fig1_median_delta_by_pair.png",
                "caption": "Median parasite-minus-human IC50 pChEMBL with document-clustered 95% intervals; dashed line is the one-log margin.",
            }
        )

    result["capsule"] = capsule(prereg_path=str(here / "prereg.json"))
    result["runtime_s"] = round(time.time() - t0, 2)

    (outdir / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    ok = validate_result(outdir / "result.json")
    print(ok)
    if ok != "OK":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
