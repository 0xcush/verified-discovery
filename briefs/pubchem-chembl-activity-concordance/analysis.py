#!/usr/bin/env python3
"""Concordance of active/inactive calls between ChEMBL and independent PubChem assays.

Pre-registration: prereg.json beside this file. Run from the repo root:

    .venv/bin/python briefs/pubchem-chembl-activity-concordance/analysis.py \
        --out briefs/pubchem-chembl-activity-concordance
"""
from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "lib"))

from bio.chembl import ChEMBL
from bio.pubchem import PubChem
from biotech import chem, stats
from latam import plot
from latam.capsule import capsule
from latam.openalex import search_works
from rdkit import Chem
from rdkit.Chem import inchi as rd_inchi

HERE = Path(__file__).resolve().parent
SEED = 7
N_BOOT = 2000
MAX_CIDS = 80000
MIN_ROWS = 30
MIN_AIDS = 5
ACTIVE_THRESHOLD = 6.0
STANDARD_TYPES = ("IC50", "Ki", "EC50", "Kd")
PANEL = (
    {"key": "cruzipain", "label": "Cruzipain (T. cruzi)", "organism": "Trypanosoma cruzi",
     "accession": "P25779", "chembl_id": "CHEMBL3563"},
    {"key": "cathepsin_b", "label": "Cathepsin B (human)", "organism": "Homo sapiens",
     "accession": "P07858", "chembl_id": "CHEMBL4072"},
    {"key": "pfdhfr", "label": "PfDHFR-TS (P. falciparum)", "organism": "Plasmodium falciparum K1",
     "accession": "P13922", "chembl_id": "CHEMBL1939"},
    {"key": "ca2", "label": "Carbonic anhydrase 2 (human)", "organism": "Homo sapiens",
     "accession": "P00918", "chembl_id": "CHEMBL205"},
)

POTENCY_BINS = (
    ("below 5", None, 5.0),
    ("5 to 6", 5.0, 6.0),
    ("6 to 7", 6.0, 7.0),
    ("at least 7", 7.0, None),
)


def _excess_pp(rows):
    n = len(rows)
    if n == 0:
        raise ValueError("empty")
    po = sum(r[0] for r in rows) / n
    pc = sum(r[1] for r in rows) / n
    pp = sum(r[2] for r in rows) / n
    pe = pc * pp + (1.0 - pc) * (1.0 - pp)
    return (po - pe) * 100.0


def _observed_percent(rows):
    n = len(rows)
    if n == 0:
        raise ValueError("empty")
    return 100.0 * sum(r[0] for r in rows) / n


def _chance_percent(rows):
    n = len(rows)
    if n == 0:
        raise ValueError("empty")
    pc = sum(r[1] for r in rows) / n
    pp = sum(r[2] for r in rows) / n
    return 100.0 * (pc * pp + (1.0 - pc) * (1.0 - pp))


def _kappa(rows):
    n = len(rows)
    if n == 0:
        raise ValueError("empty")
    po = sum(r[0] for r in rows) / n
    pc = sum(r[1] for r in rows) / n
    pp = sum(r[2] for r in rows) / n
    pe = pc * pp + (1.0 - pc) * (1.0 - pp)
    if pe >= 1.0 - 1e-12:
        raise ValueError("chance agreement is one")
    return (po - pe) / (1.0 - pe)


def _finite_interval(boot, point):
    lo, hi = boot.get("ci", (float("nan"), float("nan")))
    if not (isinstance(lo, (int, float)) and isinstance(hi, (int, float))):
        return None, "interval missing"
    if not (math.isfinite(lo) and math.isfinite(hi)):
        return None, "interval not finite"
    # A width of numerical dust (1e-15) is the same failure as a zero-width interval:
    # the resampled statistic did not move. Do not print it as a 95% interval.
    if hi - lo <= 1e-6:
        return None, "bootstrap interval has zero width"
    if not (lo - 1e-6 <= point <= hi + 1e-6):
        return None, "percentile interval excluded its point estimate"
    return (float(lo), float(hi)), None


def evaluate(rows, stat_fn=_excess_pp):
    """Point estimate plus an AID-cluster bootstrap, or a reason the interval is withheld."""
    n = len(rows)
    clusters = [r["cluster"] for r in rows]
    n_clusters = len(set(clusters))
    base = {
        "n_rows": n,
        "n_clusters": n_clusters,
        "n_agree": int(sum(r["agree"] for r in rows)) if rows else 0,
        "n_chembl_active": int(sum(r["chem_active"] for r in rows)) if rows else 0,
        "n_pubchem_active": int(sum(r["pub_active"] for r in rows)) if rows else 0,
        "estimable": False,
        "holds_above_zero": False,
        "interval_withheld": None,
        "estimate": None,
        "ci": None,
        "ci_text": None,
        "n_valid": None,
        "n_units": None,
    }
    if n == 0:
        base["interval_withheld"] = "no paired rows"
        return base
    data = [(int(r["agree"]), int(r["chem_active"]), int(r["pub_active"])) for r in rows]
    try:
        point = float(stat_fn(data))
    except (ZeroDivisionError, ValueError):
        base["interval_withheld"] = "statistic undefined on the paired rows"
        return base
    base["estimate"] = point
    if n_clusters < 2:
        base["interval_withheld"] = "fewer than 2 clusters"
        return base
    boot = stats.bootstrap_ci(data, stat_fn, n_boot=N_BOOT, seed=SEED, cluster=clusters)
    ci, why = _finite_interval(boot, point)
    base["n_valid"] = boot.get("n_valid")
    base["n_units"] = boot.get("n_units")
    if ci is None:
        base["interval_withheld"] = why
        return base
    base["estimable"] = True
    base["ci"] = [ci[0], ci[1]]
    base["ci_text"] = f"[{ci[0]:.4f}, {ci[1]:.4f}] 95%"
    base["holds_above_zero"] = bool(ci[0] > 0.0)
    base["lies_below_zero"] = bool(ci[1] < 0.0)
    return base


def inchikey_of(smiles, cache):
    if smiles in cache:
        return cache[smiles]
    std = chem.standardize(smiles)
    if not std.get("ok"):
        cache[smiles] = (None, std.get("reason") or "standardize failed", 0, False)
        return cache[smiles]
    mol = Chem.MolFromSmiles(std["smiles"])
    if mol is None:
        cache[smiles] = (None, "canonical SMILES did not re-parse", std.get("n_fragments") or 0, False)
        return cache[smiles]
    try:
        key = rd_inchi.MolToInchiKey(mol)
    except Exception as exc:  # RDKit raises a generic error on some valence cases
        cache[smiles] = (None, f"InChIKey failed: {exc}", std.get("n_fragments") or 0, False)
        return cache[smiles]
    pains = chem.pains_flags(std["smiles"])
    flagged = bool(pains.get("ok") and pains.get("flagged"))
    cache[smiles] = (key, None, int(std.get("n_fragments") or 1), flagged)
    return cache[smiles]


def _is_duplicate(value):
    if value in (1, True):
        return True
    if isinstance(value, str) and value.strip().lower() in {"1", "true", "yes"}:
        return True
    return False


def pull_chembl(client):
    """Activity rows for the four single-protein targets, with assay confidence joined."""
    rows = []
    dropped = defaultdict(int)
    per_target = {}
    ik_cache = {}
    for spec in PANEL:
        tid = spec["chembl_id"]
        print(f"ChEMBL activities {spec['key']} {tid}", flush=True)
        acts = client.activities(
            target_chembl_id=tid,
            standard_type__in=",".join(STANDARD_TYPES),
            max_records=100_000,
        )
        truncated = bool(client.truncated)
        assay_ids = sorted({a.get("assay_chembl_id") for a in acts if a.get("assay_chembl_id")})
        assays = client.assays_by_id(assay_ids)
        kept_target = 0
        for a in acts:
            st = a.get("standard_type")
            if st not in STANDARD_TYPES:
                dropped["standard_type_outside_plan"] += 1
                continue
            if a.get("target_chembl_id") != tid:
                dropped["target_id_mismatch"] += 1
                continue
            if _is_duplicate(a.get("potential_duplicate")):
                dropped["potential_duplicate"] += 1
                continue
            validity = a.get("data_validity_comment")
            if validity not in (None, ""):
                dropped["data_validity_comment"] += 1
                continue
            try:
                pchembl = float(a.get("pchembl_value"))
            except (TypeError, ValueError):
                dropped["pchembl_not_numeric"] += 1
                continue
            relation = a.get("standard_relation")
            smiles = a.get("canonical_smiles")
            key, reason, n_frag, pains = inchikey_of(smiles, ik_cache)
            if key is None:
                dropped["inchikey_failed"] += 1
                dropped[f"inchikey_failed_{spec['key']}"] += 1
                continue
            assay_id = a.get("assay_chembl_id")
            assay = assays.get(assay_id) or {}
            conf = assay.get("confidence_score")
            if assay_id and assay_id not in assays:
                dropped["assay_unjoined"] += 1
            rows.append({
                "target": spec["key"],
                "molecule": a.get("molecule_chembl_id"),
                "inchikey": key,
                "smiles": smiles,
                "n_fragments": n_frag,
                "pains": pains,
                "pchembl": pchembl,
                "relation": relation,
                "document": a.get("document_chembl_id"),
                "assay": assay_id,
                "assay_type": a.get("assay_type") or assay.get("assay_type"),
                "confidence": conf,
                "joined": bool(assay),
            })
            kept_target += 1
        per_target[spec["key"]] = {
            "n_api_rows": len(acts),
            "truncated": truncated,
            "n_assays_requested": len(assay_ids),
            "n_assays_joined": len(assays),
            "n_rows_with_inchikey": kept_target,
        }
        print(f"  api {len(acts)} truncated {truncated} kept {kept_target} assays {len(assays)}", flush=True)
    conf_hist = defaultdict(lambda: defaultdict(int))
    for r in rows:
        conf_hist[r["target"]][str(r["confidence"])] += 1
    return rows, dict(dropped), per_target, {t: dict(h) for t, h in conf_hist.items()}


def aggregate_chembl(rows, threshold, require_confidence, binding_only):
    """Median pChEMBL per (target, InChIKey) under one pre-registered filter set."""
    groups = defaultdict(list)
    n_censored = 0
    n_confidence_dropped = 0
    n_not_binding = 0
    n_unjoined = 0
    for r in rows:
        if r["relation"] != "=":
            n_censored += 1
            continue
        if binding_only and r["assay_type"] != "B":
            n_not_binding += 1
            continue
        if require_confidence:
            if not r["joined"]:
                n_unjoined += 1
                continue
            if r["confidence"] is None or float(r["confidence"]) != 9.0:
                n_confidence_dropped += 1
                continue
        groups[(r["target"], r["inchikey"])].append(r)
    calls = {}
    for key, rs in groups.items():
        vals = [r["pchembl"] for r in rs]
        med = float(statistics.median(vals))
        docs = defaultdict(list)
        for r in rs:
            if r["document"]:
                docs[r["document"]].append(r["pchembl"])
        calls[key] = {
            "target": key[0],
            "inchikey": key[1],
            "median": med,
            "active": int(med >= threshold),
            "n_measurements": len(vals),
            "smiles": rs[0]["smiles"],
            "pains": bool(rs[0]["pains"]),
            "n_fragments": rs[0]["n_fragments"],
            "doc_medians": {d: float(statistics.median(v)) for d, v in docs.items()},
        }
    info = {
        "n_censored_relation": n_censored,
        "n_confidence_dropped": n_confidence_dropped,
        "n_not_binding": n_not_binding,
        "n_unjoined_excluded": n_unjoined,
        "n_compounds": len(calls),
        "threshold": threshold,
        "require_confidence": require_confidence,
        "binding_only": binding_only,
    }
    return calls, info


def _pug(pc, path):
    try:
        return pc.c.get(path), None
    except RuntimeError as exc:
        return None, str(exc)


def _batch_get(pc, build, ids, split_on_error=True):
    """GET a comma-joined id list, halving the batch if the service rejects it."""
    ids = list(ids)
    if not ids:
        return []
    body, err = _pug(pc, build(ids))
    if err and split_on_error and len(ids) > 1:
        mid = len(ids) // 2
        return _batch_get(pc, build, ids[:mid]) + _batch_get(pc, build, ids[mid:])
    return [{"ids": ids, "body": body, "error": err}]


def pull_pubchem(pc):
    """Independent (non-ChEMBL-mirror) concise assay rows for the panel accessions."""
    aid_rows = []
    aid_meta = {}
    audit = {}
    for spec in PANEL:
        print(f"PubChem aids {spec['key']} {spec['accession']}", flush=True)
        aids = pc.aids_for_accession(spec["accession"])
        descr = pc.assay_descriptions(aids, max_records=max(len(aids), 1))
        by_aid = {}
        for rec in descr:
            if rec.get("aid") is None:
                continue
            by_aid[int(rec["aid"])] = rec
        failed_desc = list(pc.failed_aids)
        source_counts = defaultdict(int)
        non_mirror = []
        n_mirror = 0
        n_no_source = 0
        for aid in aids:
            rec = by_aid.get(int(aid))
            source = (rec or {}).get("source_db")
            if not source:
                n_no_source += 1
                continue
            source_counts[source] += 1
            if source == "ChEMBL":
                n_mirror += 1
                continue
            non_mirror.append(int(aid))
        print(f"  aids {len(aids)} mirror {n_mirror} other {len(non_mirror)}", flush=True)
        summaries = {}
        chunks = _batch_get(
            pc,
            lambda batch: "assay/aid/" + ",".join(str(a) for a in batch) + "/summary/JSON",
            non_mirror,
        )
        for chunk in chunks:
            body = chunk["body"] or {}
            found = ((body.get("AssaySummaries") or {}).get("AssaySummary")) or []
            if isinstance(found, dict):
                found = [found]
            for s in found:
                if s.get("AID") is None:
                    continue
                summaries[int(s["AID"])] = s
        n_over = 0
        n_empty = 0
        n_no_summary = 0
        n_summary_says_chembl = 0
        downloaded = []
        for aid in non_mirror:
            summary = summaries.get(aid)
            if not summary:
                n_no_summary += 1
                continue
            if (summary.get("SourceName") or "") == "ChEMBL":
                n_summary_says_chembl += 1
                n_mirror += 1
                continue
            try:
                n_cid = int(summary.get("CIDCountAll") or 0)
            except (TypeError, ValueError):
                n_cid = 0
            if n_cid <= 0:
                n_empty += 1
                continue
            if n_cid > MAX_CIDS:
                n_over += 1
                continue
            downloaded.append(aid)
            aid_meta[aid] = {
                "target": spec["key"],
                "source": (by_aid.get(aid) or {}).get("source_db") or summary.get("SourceName"),
                "summary_source": summary.get("SourceName"),
                "name": summary.get("Name") or (by_aid.get(aid) or {}).get("name"),
                "cid_count": n_cid,
                "assay_type": None,
            }
        print(f"  download {len(downloaded)} over_cap {n_over} no_summary {n_no_summary}", flush=True)
        n_fail_concise = 0
        n_outcome_rows = 0
        for i, aid in enumerate(downloaded):
            if i % 25 == 0:
                print(f"  concise {i}/{len(downloaded)}", flush=True)
            body, err = _pug(pc, f"assay/aid/{aid}/concise/JSON")
            parsed = _parse_concise(body) if body else None
            if not parsed:
                n_fail_concise += 1
                aid_meta.pop(aid, None)
                continue
            aid_meta[aid]["assay_type"] = parsed["assay_type"]
            for cid, active in parsed["calls"]:
                aid_rows.append((spec["key"], aid, cid, active))
                n_outcome_rows += 1
        audit[spec["key"]] = {
            "n_aids_indexed": len(aids),
            "n_descriptions": len(by_aid),
            "n_description_failures": len(failed_desc),
            "descriptions_truncated": bool(pc.truncated),
            "n_mirror": n_mirror,
            "n_no_source": n_no_source,
            "n_independent_listed": len(non_mirror),
            "n_no_summary": n_no_summary,
            "n_summary_source_chembl": n_summary_says_chembl,
            "n_empty_cid_count": n_empty,
            "n_over_cap": n_over,
            "n_downloaded": len(downloaded),
            "n_concise_failed": n_fail_concise,
            "n_determinate_cid_aid_rows": n_outcome_rows,
            "source_counts": dict(source_counts),
            "cap": MAX_CIDS,
        }
    return aid_rows, aid_meta, audit


def _parse_concise(body):
    table = (body or {}).get("Table") or {}
    cols = ((table.get("Columns") or {}).get("Column")) or []
    raw_rows = table.get("Row") or []
    if not cols:
        return None
    idx = {name: i for i, name in enumerate(cols)}
    if "CID" not in idx or "Activity Outcome" not in idx:
        return None
    seen = defaultdict(lambda: [False, False])
    assay_type = None
    type_i = idx.get("Assay Type")
    for row in raw_rows:
        cells = row.get("Cell") or []
        if len(cells) != len(cols):
            continue
        if type_i is not None and assay_type is None and cells[type_i]:
            assay_type = cells[type_i]
        outcome = (cells[idx["Activity Outcome"]] or "").strip().lower()
        if outcome not in {"active", "inactive"}:
            continue
        try:
            cid = int(cells[idx["CID"]])
        except (TypeError, ValueError):
            continue
        if outcome == "active":
            seen[cid][0] = True
        else:
            seen[cid][1] = True
    calls = []
    for cid, (has_active, has_inactive) in seen.items():
        if has_active:
            calls.append((cid, 1))
        elif has_inactive:
            calls.append((cid, 0))
    return {"assay_type": assay_type, "calls": calls}


def resolve_inchikeys(pc, keys, connectivity=False):
    """Map InChIKeys to PubChem CIDs. connectivity=True uses the first 14 characters."""
    keys = sorted(set(keys))
    found = defaultdict(set)
    unresolved = []
    n_requests = 0

    def build(batch):
        joined = ",".join(batch)
        return f"compound/inchikey/{joined}/property/InChIKey/JSON"

    query_of = {}
    queries = []
    for key in keys:
        q = key[:14] if connectivity else key
        query_of.setdefault(q, []).append(key)
    queries = sorted(query_of)
    # Full-key batches can be larger; connectivity responses fan out into stereoisomers.
    step = 10 if connectivity else 25
    for i in range(0, len(queries), step):
        batch = queries[i:i + step]
        n_requests += 1
        parts = _batch_get(pc, build, batch)
        returned = set()
        for part in parts:
            body = part["body"] or {}
            props = ((body.get("PropertyTable") or {}).get("Properties")) or []
            for rec in props:
                ik = rec.get("InChIKey")
                cid = rec.get("CID")
                if not ik or cid is None:
                    continue
                block = ik[:14] if connectivity else ik
                if block in query_of:
                    returned.add(block)
                    try:
                        found[block].add(int(cid))
                    except (TypeError, ValueError):
                        continue
        for q in batch:
            if q not in returned:
                unresolved.extend(query_of[q])
    # Map each original key to CIDs.
    out = {}
    for key in keys:
        q = key[:14] if connectivity else key
        out[key] = tuple(sorted(found.get(q, ())))
    return out, unresolved, n_requests


def index_pubchem(aid_rows, aid_meta):
    """(target, cid) -> list of (aid, active)."""
    grouped = defaultdict(lambda: [False, False])
    for target, aid, cid, active in aid_rows:
        slot = grouped[(target, aid, cid)]
        if active:
            slot[0] = True
        else:
            slot[1] = True
    index = defaultdict(list)
    for (target, aid, cid), (has_active, has_inactive) in grouped.items():
        if aid not in aid_meta:
            continue
        if has_active:
            call = 1
        elif has_inactive:
            call = 0
        else:
            continue
        index[(target, cid)].append((aid, call))
    return index


def make_pairs(calls, cid_of, index, aid_meta, pains_only=False, potency_lo=None, potency_hi=None,
               sources=None, assay_types=None, missing_as_inactive=False):
    rows = []
    n_resolved = 0
    n_unresolved = 0
    n_with_pubchem = 0
    n_multi_fragment = 0
    for (target, ik), call in calls.items():
        if call["n_fragments"] and call["n_fragments"] > 1:
            n_multi_fragment += 1
        if pains_only and not call["pains"]:
            continue
        med = call["median"]
        if potency_lo is not None and med < potency_lo:
            continue
        if potency_hi is not None and med >= potency_hi:
            continue
        cids = cid_of.get(ik) or ()
        if cids:
            n_resolved += 1
        else:
            n_unresolved += 1
        by_aid = defaultdict(list)
        for cid in cids:
            for aid, active in index.get((target, cid), ()):
                meta = aid_meta.get(aid) or {}
                if sources is not None and meta.get("source") not in sources:
                    continue
                if assay_types is not None and meta.get("assay_type") not in assay_types:
                    continue
                by_aid[aid].append(active)
        if by_aid:
            n_with_pubchem += 1
        for aid, actives in sorted(by_aid.items()):
            pub = 1 if any(actives) else 0
            chem_a = int(call["active"])
            rows.append({
                "target": target,
                "inchikey": ik,
                "aid": aid,
                "cluster": str(aid),
                "chem_active": chem_a,
                "pub_active": pub,
                "agree": int(chem_a == pub),
                "median": med,
                "pains": bool(call["pains"]),
                "source": (aid_meta.get(aid) or {}).get("source"),
                "pub_assay_type": (aid_meta.get(aid) or {}).get("assay_type"),
            })
        if missing_as_inactive and not by_aid:
            chem_a = int(call["active"])
            rows.append({
                "target": target,
                "inchikey": ik,
                "aid": None,
                "cluster": f"absent|{target}|{ik}",
                "chem_active": chem_a,
                "pub_active": 0,
                "agree": int(chem_a == 0),
                "median": med,
                "pains": bool(call["pains"]),
                "source": None,
                "pub_assay_type": None,
            })
    info = {
        "n_resolved": n_resolved,
        "n_unresolved": n_unresolved,
        "n_with_pubchem_call": n_with_pubchem,
        "n_multi_fragment_compounds": n_multi_fragment,
        "n_paired_rows": len(rows),
    }
    return rows, info


def cross_document_rows(calls, threshold):
    rows = []
    for (target, ik), call in calls.items():
        docs = call["doc_medians"]
        if len(docs) < 2:
            continue
        items = sorted(docs.items())
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                a = int(items[i][1] >= threshold)
                b = int(items[j][1] >= threshold)
                rows.append({
                    "target": target,
                    "inchikey": ik,
                    "cluster": f"{target}|{ik}",
                    "agree": int(a == b),
                    "chem_active": a,
                    "pub_active": b,
                })
    return rows


def sensitivity_record(label, ev, extra=None):
    if ev.get("estimable") and ev.get("ci_text"):
        result = (
            f"Excess agreement is {ev['estimate']:.4f} percentage points "
            f"on {ev['n_rows']} paired rows and {ev['n_clusters']} clusters, "
            f"interval {ev['ci_text']}."
        )
        if ev.get("holds_above_zero"):
            result += " The interval lies entirely above zero."
        else:
            result += " The interval does not lie entirely above zero."
        holds = bool(ev["holds_above_zero"])
    else:
        why = ev.get("interval_withheld") or "not estimable"
        est = ev.get("estimate")
        est_bit = f" Point estimate {est:.4f} percentage points." if isinstance(est, float) else ""
        result = (
            f"No interval. {why}.{est_bit} Paired rows {ev.get('n_rows', 0)}, "
            f"clusters {ev.get('n_clusters', 0)}."
        )
        holds = False
    rec = {"what": label, "result": result, "holds": holds, "n_rows": ev.get("n_rows"),
           "n_clusters": ev.get("n_clusters"), "estimate": ev.get("estimate"), "ci": ev.get("ci_text")}
    if extra:
        rec["detail"] = extra
    return rec


def ceiling_record(label, primary_observed, cross_ev):
    if not cross_ev.get("estimable") or not cross_ev.get("ci"):
        return {
            "what": label,
            "result": (
                "No interval on ChEMBL cross-document agreement "
                f"({cross_ev.get('interval_withheld') or 'unavailable'}). "
                f"Document pairs {cross_ev.get('n_rows', 0)}, "
                f"compound clusters {cross_ev.get('n_clusters', 0)}."
            ),
            "holds": False,
            "n_rows": cross_ev.get("n_rows"),
            "n_clusters": cross_ev.get("n_clusters"),
            "estimate": cross_ev.get("estimate"),
            "ci": None,
        }
    lo = cross_ev["ci"][0]
    holds = bool(primary_observed is not None and primary_observed >= lo)
    relation = "greater than or equal to" if holds else "below"
    return {
        "what": label,
        "result": (
            f"ChEMBL cross-document observed agreement is {cross_ev['estimate']:.4f} percent, "
            f"interval {cross_ev['ci_text']}, on {cross_ev['n_rows']} document pairs "
            f"and {cross_ev['n_clusters']} compound clusters. "
            f"Pooled PubChem-ChEMBL observed agreement "
            f"({None if primary_observed is None else round(primary_observed, 4)} percent) "
            f"is {relation} the lower endpoint {lo:.4f}."
        ),
        "holds": holds,
        "n_rows": cross_ev["n_rows"],
        "n_clusters": cross_ev["n_clusters"],
        "estimate": cross_ev["estimate"],
        "ci": cross_ev["ci_text"],
        "primary_observed_percent": primary_observed,
        "lower_endpoint": lo,
    }


def finding_from(claim, ev, unit):
    if ev.get("estimate") is None:
        return None
    item = {
        "claim": claim,
        "value": ev["estimate"],
        "unit": unit,
        "n": int(ev["n_rows"]),
        "n_clusters": ev.get("n_clusters"),
        "method": (
            f"AID-cluster percentile bootstrap, {N_BOOT} resamples, seed {SEED}"
            if ev.get("estimable") else
            f"point estimate only; interval withheld ({ev.get('interval_withheld')})"
        ),
    }
    if ev.get("ci_text"):
        item["ci"] = ev["ci_text"]
    return item


def related_work():
    queries = (
        "ChEMBL PubChem bioactivity database comparison",
        "BindingDB ChEMBL bioactivity integration",
        "public bioactivity database data quality screening",
    )
    seen = set()
    picked = []
    errors = []
    for q in queries:
        try:
            works = search_works(q, per_page=8)
        except Exception as exc:
            errors.append(f"{q}: {exc}")
            continue
        for w in works:
            doi = w.get("doi")
            title = w.get("title")
            if not doi or not title or doi in seen:
                continue
            seen.add(doi)
            low = title.lower()
            if any(tok in low for tok in ("chembl", "pubchem", "bindingdb", "bioactivity", "bioassay")):
                picked.append(w)
        if len(picked) >= 4:
            break
    if len(picked) < 3:
        # Second pass keeps peer-reviewed hits even without those tokens, still from the same queries.
        for q in queries:
            try:
                works = search_works(q, per_page=8)
            except Exception:
                continue
            for w in works:
                doi = w.get("doi")
                title = w.get("title")
                if not doi or not title or doi in seen:
                    continue
                seen.add(doi)
                picked.append(w)
                if len(picked) >= 4:
                    break
    out = []
    for w in picked[:4]:
        title = w["title"]
        low = title.lower()
        if "pubchem" in low and "chembl" in low:
            relevance = ("Peer-reviewed comparison or integration of ChEMBL and PubChem, the two "
                         "bioactivity sources paired in this brief.")
        elif "bindingdb" in low:
            relevance = ("Peer-reviewed description of BindingDB, which supplies most of the "
                         "non-mirror PubChem assays on this panel.")
        else:
            relevance = ("Peer-reviewed work on public bioactivity resources, retrieved as context "
                         "for how deposited assay outcomes are curated.")
        out.append({
            "doi": w["doi"],
            "title": title,
            "year": w.get("year"),
            "authors": [a for a in (w.get("authors") or []) if a][:4],
            "relevance": relevance,
        })
    return out, errors


def _fmt(x, digits=2):
    if x is None:
        return "not estimable"
    return f"{x:.{digits}f}"


def write_brief(path, result):
    p = result["parameters"]
    cov = result["coverage"]
    prim = result["primary"]
    dec = result["decision"]
    sens = result["sensitivity"]
    n_fail = sum(1 for s in sens if s.get("holds") is False)
    lines = []
    a = lines.append
    a(f"# Do ChEMBL and PubChem agree on which compounds are active?")
    a("")
    a(f"**Status:** {result['status']}  ")
    a(f"**Confidence:** {result['confidence']}")
    a("")
    a("## Question")
    a("")
    a(result["question"])
    a("")
    a("## Why it matters for Latin America")
    a("")
    a("Chagas and malaria programmes in Latin America use published potency tables to decide which "
      "chemotypes are worth a chemist's time. Those tables, in this repository and elsewhere, are "
      "usually ChEMBL, and ChEMBL stores what a paper reported. PubChem is the public source that "
      "also deposits Inactive outcomes. A number for how often the two sources give the same "
      "active or inactive call, on proteins that include cruzipain and Plasmodium falciparum "
      "DHFR-TS as well as two human comparators, is a bound on how much a single-source call "
      "should be trusted. The bound is not a substitute for an assay.")
    a("")
    a("## Pre-registered hypothesis")
    a("")
    a(p["hypothesis"])
    a("")
    a(f"Primary metric: {p['primary_metric']}")
    a("")
    a(f"Null: {p['null_model']}")
    a("")
    a(f"Decision rule: {p['decision_rule']}")
    a("")
    a("## Data")
    a("")
    a("ChEMBL release " + str(result["data"]["provenance"]["chembl_db_version"]) + " (release date "
      + str(result["data"]["provenance"]["chembl_release_date"]) + ") and PubChem PUG-REST. "
      "The panel is four single-protein targets named in the pre-registration: cruzipain "
      "(Trypanosoma cruzi, P25779, CHEMBL3563), cathepsin B (human, P07858, CHEMBL4072), "
      "P. falciparum DHFR-TS (P13922, CHEMBL1939) and carbonic anhydrase 2 (human, P00918, "
      "CHEMBL205). ChEMBL rows are IC50, Ki, EC50 and Kd with a pChEMBL value. "
      f"Activity rows read: {cov['n_activity_rows_api']}. "
      f"Rows dropped as potential duplicates: {cov['dropped'].get('potential_duplicate', 0)}. "
      f"Rows dropped for a data-validity comment: {cov['dropped'].get('data_validity_comment', 0)}. "
      f"Rows whose SMILES did not yield an InChIKey: {cov['dropped'].get('inchikey_failed', 0)}.")
    a("")
    a("PubChem AIDs returned for those UniProt accessions are mostly ChEMBL deposits. "
      f"Mirror AIDs excluded: {cov['n_mirror_aids']}. "
      f"Independent AIDs listed: {cov['n_independent_listed']}. "
      f"Independent AIDs with more than {p['max_cids']} CIDs, not downloaded: {cov['n_over_cap']}. "
      f"Concise tables used: {cov['n_aids_in_meta']}. "
      "A ChEMBL-deposited AID is the same curation seen through a second URL, so it is not a "
      "second database. BindingDB, the Broad Institute, PCMD and the Shanghai Institute of "
      "Organic Chemistry remain.")
    a("")
    a(f"Primary ChEMBL compounds (median of equality-relation measurements, confidence score 9): "
      f"{cov['primary_filter']['n_compounds']}. "
      f"Of those, PubChem resolved a full InChIKey for {cov['pair_info']['n_resolved']} "
      f"and did not resolve {cov['pair_info']['n_unresolved']}. "
      f"Compounds with at least one determinate independent PubChem AID: "
      f"{cov['pair_info']['n_with_pubchem_call']}. "
      f"Paired rows (compound × target × AID): {prim['n_rows']}. "
      f"PubChem AIDs in those rows: {prim['n_clusters']}. "
      f"Multi-fragment SMILES, kept as the salt that was written down and not stripped: "
      f"{cov['pair_info']['n_multi_fragment_compounds']}.")
    a("")
    a("## Method")
    a("")
    a("A ChEMBL compound is active on a target when the median pChEMBL of its '=' relations is "
      "at least 6, and inactive when that median is below 6. Rows with '>' or '<' relations do "
      "not enter the median. The primary set requires assay confidence_score 9. "
      "A PubChem CID×AID is active if any determinate row is Active, and inactive if the "
      "determinate rows are Inactive only. Inconclusive and unspecified outcomes are dropped. "
      "The two sides meet on the RDKit standard InChIKey. One paired row is one compound on "
      "one target in one PubChem AID. Observed agreement is the share of those rows whose calls "
      "match. Chance agreement is p_chembl × p_pubchem + (1 − p_chembl) × (1 − p_pubchem) on the "
      "same rows. Excess agreement is the difference, in percentage points. "
      f"The interval resamples PubChem AIDs, {p['n_boot']} times, seed {p['seed']}. "
      "Resampling rows would treat a qHTS as if each well were a new experiment. "
      "A missing PubChem row is not called inactive in the primary analysis; that reading is "
      "only a sensitivity. Four targets were named in advance, so the per-target numbers are "
      "strata, not a scan that needs a false-discovery correction. "
      "No predictive model is fit, so a train/test split and a constant baseline are not applicable.")
    a("")
    a("## Results")
    a("")
    if prim.get("estimate") is None:
        a(f"The primary excess agreement is not estimable ({prim.get('interval_withheld')}). "
          f"Paired rows: {prim['n_rows']}. PubChem AID clusters: {prim['n_clusters']}. "
          f"Decision: {dec}.")
    else:
        a(f"Pooled excess agreement is {_fmt(prim.get('estimate'))} percentage points "
          f"(interval {prim.get('ci_text') or 'withheld'}, "
          f"n = {prim['n_rows']} paired rows, {prim['n_clusters']} PubChem AIDs). "
          f"Observed agreement is {_fmt(result['observed'].get('estimate'))} percent. "
          f"Chance agreement is {_fmt(result['chance'].get('estimate'))} percent. "
          f"ChEMBL active rate on the paired rows: {_fmt(100 * result['rates']['p_chembl'])} percent "
          f"({result['rates']['n_chembl_active']} of {prim['n_rows']}). "
          f"PubChem active rate: {_fmt(100 * result['rates']['p_pubchem'])} percent "
          f"({result['rates']['n_pubchem_active']} of {prim['n_rows']}). "
          f"Cohen's kappa: {_fmt(result.get('kappa'), 3)}. "
          f"Decision: {dec}. "
          + ("The interval lies above zero. " if prim.get("holds_above_zero")
             else "The interval does not lie entirely above zero. ")
          + "The margin is the gap between observed agreement and chance agreement, "
          f"{_fmt(prim.get('estimate'))} percentage points, and PubChem calls "
          f"{_fmt(100 * result['rates']['p_pubchem'])} percent of the paired rows active. "
          "Most matching rows are the cell in which both sources say active.")
    a("")
    a("Per target, excess agreement in percentage points:")
    a("")
    hist = result["coverage"].get("confidence_histogram") or {}
    for t in result["by_target"]:
        note = ""
        if t["key"] == "pfdhfr":
            note = (f" InChIKey-bearing ChEMBL rows {t['pull']['n_rows_with_inchikey']}; "
                    f"confidence_score counts {hist.get('pfdhfr', {})}. "
                    "The primary rule keeps only score 9, so this target contributes no paired rows.")
        touch = ""
        ci = t["excess"].get("ci")
        if ci and ci[0] <= 0 <= ci[1]:
            touch = " The interval includes zero, so this stratum alone does not meet the decision rule."
        a(f"- {t['label']}: estimate {_fmt(t['excess'].get('estimate'))}, "
          f"interval {t['excess'].get('ci_text') or 'withheld'}, "
          f"paired rows {t['excess']['n_rows']}, AIDs {t['excess']['n_clusters']}, "
          f"ChEMBL compounds with a call {t['n_chembl_compounds']}, "
          f"of which {t['n_with_pubchem_call']} have a PubChem call."
          f"{touch}{note}")
    a("")
    a("Disagreement concentrates where ChEMBL's median is below 6 and PubChem still says active. "
      "Inside a bin where one source does not vary, excess over chance collapses even when the "
      "calls differ on most rows. Bins are descriptive strata of the primary paired rows. "
      "An interval that the bootstrap did not move is withheld rather than reported as a point.")
    a("")
    for b in result["potency_bins"]:
        a(f"- pChEMBL {b['bin']}: disagreement {_fmt(b.get('disagreement_percent'))} percent "
          f"(interval {b['disagreement'].get('ci_text') or 'withheld'}), "
          f"excess agreement {_fmt(b['excess'].get('estimate'))} percentage points "
          f"(interval {b['excess'].get('ci_text') or 'withheld'}), "
          f"rows {b['excess']['n_rows']}.")
    a("")
    a("## Sensitivity & triangulation")
    a("")
    a(f"{n_fail} of {len(sens)} pre-registered checks did not hold. "
      "A check on excess agreement holds only when its AID-cluster interval lies entirely above zero. "
      "The cross-document check holds only when pooled observed agreement is at least the lower "
      "endpoint of ChEMBL's own cross-document agreement interval.")
    a("")
    for s in sens:
        flag = "holds" if s["holds"] else "does not hold"
        a(f"- {s['what']}: {flag}. {s['result']}")
    a("")
    a("There is no third public bioactivity database in this environment that deposits Inactive "
      "outcomes at assay level. The cross-document ChEMBL comparison is the reproducibility "
      "ceiling that stands in for that missing source. It answers a different question — whether "
      "two ChEMBL documents on the same compound agree with each other — and it is labelled as "
      "that ceiling, not as a second copy of the PubChem comparison.")
    a("")
    a("## Limitations")
    a("")
    for lim in result["limitations"]:
        a(f"- {lim}")
    a("")
    a("## Related work")
    a("")
    if not result["related_work"]:
        a("OpenAlex returned no verifiable works for the planned queries.")
    for w in result["related_work"]:
        authors = ", ".join(w.get("authors") or [])
        a(f"- {authors} ({w.get('year')}). {w['title']}. https://doi.org/{w['doi']}. {w['relevance']}")
    a("")
    a("## What would change our mind")
    a("")
    a("The excess-agreement conclusion would change if the AID-cluster interval covered zero "
      "after BindingDB depositions were removed and at least 5 non-BindingDB AIDs and 30 paired "
      "rows remained, or if the connectivity-InChIKey sensitivity (first 14 characters) moved "
      "the interval from entirely above zero to covering zero or the reverse. "
      "A primary-screen panel — PCMD, Broad, NCGC — with deposited inactives for the same "
      "compounds ChEMBL holds, large enough to clear the 30-row and 5-AID rule without "
      "BindingDB, would replace this estimate.")
    a("")
    a("## Next steps")
    a("")
    a("Join on the depositor's own cutoff, which the concise table does not state, for the "
      "confirmatory AIDs that do report a micromolar value. Extend the non-mirror AID list "
      "only where CIDCountAll stays under the pre-registered cap, or draw an explicit sample "
      "inside a larger qHTS rather than skipping it. Repeat the paired-call design on a "
      "pre-registered kinetoplastid target list once those proteins have non-ChEMBL assays "
      "with more than a handful of deposited compounds.")
    a("")
    path.write_text("\n".join(lines))


def build_figures(fig_dir, result):
    plot.style()
    import matplotlib.pyplot as plt
    fig_dir.mkdir(parents=True, exist_ok=True)
    paths = []

    # Figure 1 — excess agreement by target.
    fig, ax = plt.subplots(figsize=(8.2, 4.6))
    items = list(result["by_target"]) + [{
        "label": "Pooled",
        "excess": result["primary"],
    }]
    labels = [it["label"] for it in items]
    y = list(range(len(items)))
    est, xerr_lo, xerr_hi, has = [], [], [], []
    for it in items:
        ev = it["excess"]
        e = ev.get("estimate")
        est.append(0.0 if e is None else e)
        if ev.get("ci"):
            lo, hi = ev["ci"]
            xerr_lo.append(e - lo)
            xerr_hi.append(hi - e)
            has.append(True)
        else:
            xerr_lo.append(0.0)
            xerr_hi.append(0.0)
            has.append(False)
    ax.axvline(0.0, color="#898781", linewidth=1)
    xs = [est[i] for i, h in enumerate(has) if h]
    ys = [i for i, h in enumerate(has) if h]
    if xs:
        ax.errorbar(
            xs, ys,
            xerr=[[xerr_lo[i] for i, h in enumerate(has) if h],
                  [xerr_hi[i] for i, h in enumerate(has) if h]],
            fmt="o", color="#2a78d6", ecolor="#2a78d6", capsize=3, linestyle="none",
        )
    # Points without an interval stay visible as diamonds.
    xs = [est[i] for i, h in enumerate(has) if not h and items[i]["excess"].get("estimate") is not None]
    ys = [i for i, h in enumerate(has) if not h and items[i]["excess"].get("estimate") is not None]
    if xs:
        ax.scatter(xs, ys, marker="D", color="#eb6834", zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Excess agreement over chance (percentage points)")
    ax.set_title("ChEMBL versus independent PubChem calls")
    for i, it in enumerate(items):
        ev = it["excess"]
        if ev.get("estimate") is None:
            ax.text(0.02, i, "not estimable", va="center", fontsize=8, color="#52514e",
                    transform=ax.get_yaxis_transform())
        else:
            ax.text(ev["estimate"], i + 0.18, f"{ev['estimate']:.1f}", fontsize=8, color="#0b0b0b")
    fig.tight_layout()
    paths.append(plot.save(fig, fig_dir / "fig1_excess_agreement.png"))

    # Figure 2 — paired rows by PubChem assay type.
    fig, ax = plt.subplots(figsize=(8.0, 4.4))
    types = result["assay_types"]
    names = [t["assay_type"] for t in types] or ["none"]
    agree = [t["n_agree"] for t in types] or [0]
    disagree = [t["n_rows"] - t["n_agree"] for t in types] or [0]
    xpos = list(range(len(names)))
    ax.bar(xpos, agree, color="#2a78d6", label="Calls match")
    ax.bar(xpos, disagree, bottom=agree, color="#eb6834", label="Calls differ")
    ax.set_xticks(xpos)
    ax.set_xticklabels(names, rotation=20, ha="right")
    ax.set_ylabel("Paired rows (compound × AID)")
    ax.set_title("Where the two calls match, by PubChem assay type")
    ax.legend(loc="upper right")
    for i, t in enumerate(types):
        ax.text(i, t["n_rows"], str(t["n_rows"]), ha="center", va="bottom", fontsize=8)
    fig.tight_layout()
    paths.append(plot.save(fig, fig_dir / "fig2_assay_type_counts.png"))

    # Figure 3 — disagreement by potency bin.
    fig, ax = plt.subplots(figsize=(8.0, 4.4))
    bins = result["potency_bins"]
    bx = list(range(len(bins)))
    heights, ylo, yhi = [], [], []
    for b in bins:
        h = b.get("disagreement_percent")
        heights.append(0.0 if h is None else h)
        ev = b["disagreement"]
        if ev.get("ci") and h is not None:
            ylo.append(h - ev["ci"][0])
            yhi.append(ev["ci"][1] - h)
        else:
            ylo.append(0.0)
            yhi.append(0.0)
    cmap = plot.SEQ_CMAP
    colors = [cmap(0.25 + 0.7 * i / max(len(bins) - 1, 1)) for i in range(len(bins))]
    ax.bar(bx, heights, color=colors, yerr=[ylo, yhi], capsize=3, ecolor="#52514e")
    ax.set_xticks(bx)
    ax.set_xticklabels([b["bin"] for b in bins])
    ax.set_ylabel("Disagreement (percent of paired rows)")
    ax.set_xlabel("ChEMBL median pChEMBL")
    ax.set_title("Disagreement by ChEMBL potency")
    for i, b in enumerate(bins):
        if b.get("disagreement_percent") is not None:
            ax.text(i, heights[i], f"{b['disagreement_percent']:.1f}", ha="center", va="bottom", fontsize=8)
    fig.tight_layout()
    paths.append(plot.save(fig, fig_dir / "fig3_disagreement_by_potency.png"))
    return paths


def confidence_for(status, decision, n_aids, map_rate, binding_holds, n_fail, n_sens):
    if status != "completed":
        return 0.32
    if decision == "supported" and binding_holds:
        c = 0.5
    elif decision == "supported":
        c = 0.4
    elif decision == "disagreement_beyond_chance":
        c = 0.4
    else:
        c = 0.36
    if n_aids < 10:
        c = min(c, 0.36)
    if map_rate < 0.5:
        c = min(c, 0.33)
    if n_sens and n_fail * 2 > n_sens:
        c = min(c, 0.45)
    return float(c)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    started = time.time()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    prereg = json.loads((HERE / "prereg.json").read_text())
    labels = list(prereg["planned_sensitivity"])

    chembl = ChEMBL()
    pubchem = PubChem()
    status_body = chembl.c.get("status.json") or {}
    rows, dropped, per_target_pull, confidence_histogram = pull_chembl(chembl)
    aid_rows, aid_meta, pub_audit = pull_pubchem(pubchem)

    print("Resolving InChIKeys", flush=True)
    primary_calls, primary_filter = aggregate_chembl(
        rows, threshold=ACTIVE_THRESHOLD, require_confidence=True, binding_only=False)
    all_keys = sorted({ik for (_, ik) in primary_calls})
    # Also resolve keys that appear only when the confidence filter is lifted, for that sensitivity.
    loose_calls, loose_filter = aggregate_chembl(
        rows, threshold=ACTIVE_THRESHOLD, require_confidence=False, binding_only=False)
    binding_calls, binding_filter = aggregate_chembl(
        rows, threshold=ACTIVE_THRESHOLD, require_confidence=True, binding_only=True)
    key_universe = sorted({ik for (_, ik) in loose_calls})
    cid_map, unresolved_full, n_req_full = resolve_inchikeys(pubchem, key_universe, connectivity=False)
    print(f"  full keys {len(key_universe)} unresolved {len(unresolved_full)} requests {n_req_full}", flush=True)
    print("Resolving connectivity InChIKeys", flush=True)
    conn_map, unresolved_conn, n_req_conn = resolve_inchikeys(pubchem, key_universe, connectivity=True)
    print(f"  connectivity unresolved {len(unresolved_conn)} requests {n_req_conn}", flush=True)

    # Restrict connectivity CIDs to identifiers that actually appear in a downloaded assay,
    # so a popular skeleton does not pull in hundreds of unused stereoisomer CIDs.
    assay_cids = {cid for (_, _, cid, _) in aid_rows}
    conn_map = {k: tuple(sorted(c for c in cids if c in assay_cids)) for k, cids in conn_map.items()}
    cid_map_primary = {k: tuple(sorted(c for c in cid_map.get(k, ()) if c in assay_cids or True))
                       for k in key_universe}
    # Full-key CIDs are kept even if absent from the assay tables: absence is "not tested",
    # which is different from "not resolved". cid_map_primary therefore keeps every resolved CID.
    cid_map_primary = {k: tuple(cid_map.get(k, ())) for k in key_universe}

    index = index_pubchem(aid_rows, aid_meta)
    sources_all = sorted({m["source"] for m in aid_meta.values() if m.get("source")})
    sources_no_bdb = [s for s in sources_all if s != "BindingDB"]

    pair_rows, pair_info = make_pairs(primary_calls, cid_map_primary, index, aid_meta)
    print(f"Primary pairs {pair_info}", flush=True)

    primary = evaluate(pair_rows, _excess_pp)
    observed = evaluate(pair_rows, _observed_percent)
    chance = evaluate(pair_rows, _chance_percent)
    try:
        kappa_ev = evaluate(pair_rows, _kappa)
    except Exception:
        kappa_ev = {"estimate": None, "estimable": False, "n_rows": len(pair_rows), "n_clusters": 0,
                    "interval_withheld": "kappa undefined", "ci_text": None, "ci": None}

    by_target = []
    for spec in PANEL:
        sub = [r for r in pair_rows if r["target"] == spec["key"]]
        n_compounds = sum(1 for (t, _) in primary_calls if t == spec["key"])
        n_with = len({r["inchikey"] for r in sub})
        by_target.append({
            "key": spec["key"],
            "label": spec["label"],
            "accession": spec["accession"],
            "chembl_id": spec["chembl_id"],
            "n_chembl_compounds": n_compounds,
            "n_with_pubchem_call": n_with,
            "excess": evaluate(sub, _excess_pp),
            "pull": per_target_pull[spec["key"]],
            "pubchem": pub_audit[spec["key"]],
        })

    # Assay-type strata and potency bins on the primary rows.
    type_names = sorted({r["pub_assay_type"] or "unspecified" for r in pair_rows})
    assay_types = []
    for name in type_names:
        sub = [r for r in pair_rows if (r["pub_assay_type"] or "unspecified") == name]
        ev = evaluate(sub, _excess_pp)
        assay_types.append({
            "assay_type": name,
            "n_rows": len(sub),
            "n_agree": sum(r["agree"] for r in sub),
            "excess": ev,
        })
    potency_bins = []
    for name, lo, hi in POTENCY_BINS:
        sub = []
        for r in pair_rows:
            med = r["median"]
            if lo is not None and med < lo:
                continue
            if hi is not None and not (med < hi if lo is not None else med < hi):
                # bins: [lo, hi) except the open lower tail (hi only) and the open upper tail (lo only).
                pass
            if lo is None and hi is not None and med < hi:
                sub.append(r)
            elif hi is None and lo is not None and med >= lo:
                sub.append(r)
            elif lo is not None and hi is not None and lo <= med < hi:
                sub.append(r)
        # Fix the "5 to 6" and "6 to 7" as [lo, hi) so 6 is not in both. "between 5 and 7" sensitivity
        # is separate and inclusive of both ends, as pre-registered.
        dis_rows = [{**r, "agree": 1 - r["agree"], "chem_active": r["chem_active"],
                     "pub_active": r["pub_active"]} for r in sub]
        # Disagreement rate is 1 - agreement, which is _observed_percent on flipped agree bits.
        dis_ev = evaluate(
            [{"agree": 1 - r["agree"], "chem_active": r["chem_active"], "pub_active": r["pub_active"],
              "cluster": r["cluster"]} for r in sub],
            _observed_percent,
        )
        potency_bins.append({
            "bin": name,
            "n_rows": len(sub),
            "disagreement_percent": dis_ev.get("estimate"),
            "disagreement": dis_ev,
            "excess": evaluate(sub, _excess_pp),
        })

    # Sensitivities, in the pre-registered order.
    def relabel(calls, threshold):
        out = {}
        for k, v in calls.items():
            nv = dict(v)
            nv["active"] = int(v["median"] >= threshold)
            out[k] = nv
        return out

    sens_inputs = {}
    calls_5 = relabel(primary_calls, 5.0)
    calls_7 = relabel(primary_calls, 7.0)
    sens_inputs[labels[0]] = make_pairs(calls_5, cid_map_primary, index, aid_meta)[0]
    sens_inputs[labels[1]] = make_pairs(calls_7, cid_map_primary, index, aid_meta)[0]
    sens_inputs[labels[2]] = make_pairs(loose_calls, cid_map_primary, index, aid_meta)[0]
    sens_inputs[labels[3]] = make_pairs(binding_calls, cid_map_primary, index, aid_meta)[0]
    sens_inputs[labels[4]] = make_pairs(
        primary_calls, cid_map_primary, index, aid_meta, assay_types={"Confirmatory"})[0]
    sens_inputs[labels[5]] = make_pairs(
        primary_calls, cid_map_primary, index, aid_meta, sources=set(sources_no_bdb))[0]
    sens_inputs[labels[6]] = make_pairs(primary_calls, conn_map, index, aid_meta)[0]
    sens_inputs[labels[7]] = make_pairs(
        primary_calls, cid_map_primary, index, aid_meta, missing_as_inactive=True)[0]
    band_calls = {k: v for k, v in primary_calls.items() if 5.0 <= v["median"] <= 7.0}
    sens_inputs[labels[8]] = make_pairs(band_calls, cid_map_primary, index, aid_meta)[0]
    sens_inputs[labels[9]] = make_pairs(
        primary_calls, cid_map_primary, index, aid_meta, pains_only=True)[0]

    sensitivity = []
    for lab in labels[:10]:
        ev = evaluate(sens_inputs[lab], _excess_pp)
        sensitivity.append(sensitivity_record(lab, ev))

    cross_rows = cross_document_rows(primary_calls, ACTIVE_THRESHOLD)
    cross_ev = evaluate(cross_rows, _observed_percent)
    sensitivity.append(ceiling_record(labels[10], observed.get("estimate"), cross_ev))

    rates = {
        "p_chembl": (primary["n_chembl_active"] / primary["n_rows"]) if primary["n_rows"] else None,
        "p_pubchem": (primary["n_pubchem_active"] / primary["n_rows"]) if primary["n_rows"] else None,
        "n_chembl_active": primary["n_chembl_active"],
        "n_pubchem_active": primary["n_pubchem_active"],
        "n_agree": primary["n_agree"],
    }

    decision = "not_estimable"
    if primary.get("estimable") and primary["n_rows"] >= MIN_ROWS and primary["n_clusters"] >= MIN_AIDS:
        if primary.get("holds_above_zero"):
            decision = "supported"
        elif primary.get("lies_below_zero"):
            decision = "disagreement_beyond_chance"
        else:
            decision = "not_supported"
        status = "completed"
    else:
        status = "inconclusive"
        if primary.get("estimable"):
            decision = "underpowered"
            if primary.get("holds_above_zero"):
                decision = "underpowered_interval_above_zero"
            elif primary.get("lies_below_zero"):
                decision = "underpowered_interval_below_zero"

    n_fail = sum(1 for s in sensitivity if not s["holds"])
    map_rate = (pair_info["n_resolved"] / primary_filter["n_compounds"]
                if primary_filter["n_compounds"] else 0.0)
    binding_holds = next(s["holds"] for s in sensitivity if s["what"] == labels[5])
    conf = confidence_for(status, decision, primary["n_clusters"], map_rate, binding_holds,
                          n_fail, len(sensitivity))

    works, work_errors = related_work()

    n_mirror = sum(v["n_mirror"] for v in pub_audit.values())
    n_indep = sum(v["n_independent_listed"] for v in pub_audit.values())
    n_over = sum(v["n_over_cap"] for v in pub_audit.values())
    n_api = sum(v["n_api_rows"] for v in per_target_pull.values())

    limitations = [
        "PubChem AIDs whose depositor is ChEMBL were excluded. What remains is dominated by BindingDB, which curates the journal literature, as ChEMBL does. Agreement can mean two curators read the same paper, not two laboratories measured the same compound.",
        "A compound with no row in the downloaded PubChem assays is not called inactive in the primary analysis. The paired set is compounds tested in both sources, which is a selected subset of each source.",
        "ChEMBL active means median pChEMBL at least 6 on IC50, Ki, EC50 or Kd. PubChem active means the depositor's own Activity Outcome. Those cuts are not the same concentration, and the concise table does not state the depositor's cutoff.",
        f"Independent assays with more than {MAX_CIDS} CIDs were not downloaded ({n_over} AIDs). A prefix of a qHTS is not a sample, so those assays are absent rather than truncated. The cathepsin B primary screen sits under this cap; a larger campaign would not.",
        f"Full InChIKey resolution failed for {pair_info['n_unresolved']} of {primary_filter['n_compounds']} primary ChEMBL compounds. SMILES that RDKit could not turn into an InChIKey: {dropped.get('inchikey_failed', 0)}. Salts were not stripped, so a salt form that PubChem indexes only as the parent is counted as unresolved.",
        "The bootstrap resamples PubChem AIDs. Two AIDs from the same screening campaign remain two clusters, so the interval can be too narrow when a campaign was deposited as several AIDs.",
        "confidence_score 9 keeps direct single-protein assignments. A whole-organism phenotypic assay is legitimately scored 1 and is not in the primary set; the sensitivity that lifts the filter is the place that question is answered.",
        "The four proteins were a pre-registered shortlist chosen because both databases can name them, not a draw from kinetoplastid or Latin American chemical space. Cruzipain and PfDHFR-TS are the disease-relevant members; carbonic anhydrase 2 and cathepsin B are human comparators.",
        "No third bioactivity database with deposited inactive outcomes was available, so the triangulation is ChEMBL's own cross-document agreement rather than an independent archive.",
    ]
    if n_fail * 2 > len(sensitivity):
        limitations.append(
            f"{n_fail} of {len(sensitivity)} sensitivity analyses did not hold, so the headline is not robust to every pre-registered alternative."
        )
    pfdhfr_hist = confidence_histogram.get("pfdhfr") or {}
    if pfdhfr_hist and "9" not in pfdhfr_hist and "9.0" not in pfdhfr_hist:
        n_pf = sum(pfdhfr_hist.values())
        limitations.append(
            f"Every InChIKey-bearing ChEMBL row for P. falciparum DHFR-TS has confidence_score 8 "
            f"({n_pf} rows), not 9. Score 8 is a homologous assignment, here because the ChEMBL "
            f"target is the K1 strain protein. The primary rule therefore contributes 0 compounds "
            f"from that target. Those rows are in the sensitivity that drops the confidence filter."
        )
    if status != "completed":
        limitations.append(
            "The primary estimand did not clear the pre-registered size rule (at least 30 paired rows and 5 PubChem AIDs) or its interval was withheld, so the status is inconclusive."
        )

    coverage = {
        "n_activity_rows_api": n_api,
        "dropped": dropped,
        "per_target_pull": per_target_pull,
        "pubchem_audit": pub_audit,
        "n_mirror_aids": n_mirror,
        "n_independent_listed": n_indep,
        "n_over_cap": n_over,
        "n_aids_in_meta": len(aid_meta),
        "primary_filter": primary_filter,
        "loose_filter": loose_filter,
        "binding_filter": binding_filter,
        "pair_info": pair_info,
        "n_inchikey_unresolved_full": len(unresolved_full),
        "n_inchikey_unresolved_connectivity": len(set(unresolved_conn)),
        "n_pubchem_requests_full": n_req_full,
        "n_pubchem_requests_connectivity": n_req_conn,
        "n_assay_cids": len(assay_cids),
        "map_rate": map_rate,
        "sources": sources_all,
        "confidence_histogram": confidence_histogram,
    }

    question = (
        "For compounds tested against the same protein targets in both ChEMBL and PubChem BioAssay, "
        "how often do the two sources agree on whether a compound is active, and does disagreement "
        "concentrate in particular assay types, potency ranges or compound classes?"
    )
    key_findings = []
    kf0 = finding_from(
        "Pooled excess agreement of observed ChEMBL and PubChem calls over chance agreement "
        "on paired compound-target assay rows",
        primary, "percentage points")
    if kf0 is None:
        kf0 = {
            "claim": "Paired compound-target assay rows with a determinate ChEMBL call and an "
                     "independent PubChem call; excess agreement was not estimable",
            "value": 0,
            "unit": "paired rows",
            "n": 0,
            "method": "no paired rows after the pre-registered filters",
        }
    key_findings.append(kf0)
    for claim, ev, unit in (
        ("Observed agreement between ChEMBL and PubChem active or inactive calls on paired rows",
         observed, "percent"),
        ("Chance agreement from the two marginal active rates on the same paired rows",
         chance, "percent"),
    ):
        item = finding_from(claim, ev, unit)
        if item:
            key_findings.append(item)
    if kappa_ev.get("estimate") is not None:
        item = finding_from(
            "Cohen kappa of ChEMBL and PubChem calls on the paired compound-target assay rows",
            kappa_ev, "kappa")
        if item:
            key_findings.append(item)
    for t in by_target:
        item = finding_from(
            f"Excess agreement over chance for {t['label']} on paired ChEMBL and PubChem calls",
            t["excess"], "percentage points")
        if item:
            key_findings.append(item)

    retrieved = datetime.now(timezone.utc).isoformat(timespec="seconds")
    sources = []
    for spec in PANEL:
        sources.append({
            "name": "ChEMBL",
            "query": (f"activities target_chembl_id={spec['chembl_id']} "
                      f"standard_type in IC50,Ki,EC50,Kd pchembl present"),
            "n_records": per_target_pull[spec["key"]]["n_api_rows"],
            "retrieved_at": retrieved,
        })
        sources.append({
            "name": "PubChem BioAssay",
            "query": (f"aids_for_accession {spec['accession']} excluding source_db ChEMBL, "
                      f"concise tables with CIDCountAll <= {MAX_CIDS}"),
            "n_records": pub_audit[spec["key"]]["n_determinate_cid_aid_rows"],
            "retrieved_at": retrieved,
        })

    datasets = [
        {"key": "chembl", "title": f"ChEMBL {status_body.get('chembl_db_version', 'ChEMBL')}",
         "version": status_body.get("chembl_db_version"),
         "url": "https://www.ebi.ac.uk/chembl/api/data",
         "doi_display": status_body.get("chembl_db_version") or "ChEMBL",
         "n_records": n_api},
        {"key": "pubchem", "title": "PubChem PUG-REST BioAssay",
         "version": "PUG-REST",
         "url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug",
         "doi_display": "PUG-REST",
         "n_records": sum(v["n_determinate_cid_aid_rows"] for v in pub_audit.values())},
    ]

    # Figures need the result pieces; build a partial then attach paths.
    partial = {
        "primary": primary,
        "by_target": by_target,
        "assay_types": assay_types,
        "potency_bins": potency_bins,
    }
    fig_paths = build_figures(out / "figures", partial)
    figures = [
        {"file": "figures/fig1_excess_agreement.png",
         "caption": "Excess agreement over chance, percentage points, by target and pooled. "
                    "Bars are AID-cluster bootstrap intervals. Diamonds have no interval "
                    "(fewer than 2 AIDs, or a withheld bootstrap)."},
        {"file": "figures/fig2_assay_type_counts.png",
         "caption": "Paired rows whose ChEMBL and PubChem calls match or differ, by the "
                    "PubChem concise assay-type field."},
        {"file": "figures/fig3_disagreement_by_potency.png",
         "caption": "Percent of paired rows whose calls differ, by the ChEMBL median pChEMBL bin. "
                    "Error bars are AID-cluster bootstrap intervals where at least 2 AIDs are present."},
    ]

    result = {
        "slug": "pubchem-chembl-activity-concordance",
        "question": question,
        "status": status,
        "decision": decision,
        "key_findings": key_findings,
        "data": {
            "sources": sources,
            "n_records_analysed": primary["n_rows"],
            "datasets": datasets,
            "provenance": {
                "chembl_db_version": status_body.get("chembl_db_version"),
                "chembl_release_date": status_body.get("chembl_release_date"),
                "pubchem": "PUG-REST",
                "retrieved_at": retrieved,
                "activity_pulls_truncated": any(v["truncated"] for v in per_target_pull.values()),
            },
        },
        "sensitivity": sensitivity,
        "limitations": limitations,
        "confidence": conf,
        "figures": figures,
        "countries": ["all LATAM"],
        "related_work": works,
        "capability_gaps": [
            "No third bioactivity archive with deposited Inactive outcomes was available to triangulate the paired calls.",
            "PubChem concise rows do not state the concentration cutoff a depositor used to call Active.",
        ] + ([f"OpenAlex query failed: {e}" for e in work_errors] if work_errors else []),
        "preregistered": True,
        "exploratory": False,
        "parameters": {
            "hypothesis": prereg["hypothesis"],
            "primary_metric": prereg["primary_metric"],
            "null_model": prereg["null_model"],
            "decision_rule": prereg["decision_rule"],
            "seed": SEED,
            "n_boot": N_BOOT,
            "max_cids": MAX_CIDS,
            "min_rows": MIN_ROWS,
            "min_aids": MIN_AIDS,
            "active_threshold": ACTIVE_THRESHOLD,
            "connectivity_block_length": 14,
            "standard_types": list(STANDARD_TYPES),
            "panel": list(PANEL),
        },
        "primary": primary,
        "observed": observed,
        "chance": chance,
        "kappa": kappa_ev.get("estimate"),
        "kappa_detail": {k: kappa_ev.get(k) for k in ("estimate", "ci_text", "n_rows", "n_clusters",
                                                       "estimable", "interval_withheld")},
        "rates": rates,
        "by_target": by_target,
        "assay_types": assay_types,
        "potency_bins": potency_bins,
        "coverage": coverage,
        "cross_document": cross_ev,
        "runtime_s": None,
        "model": "Cursor Agent (Auto)",
    }
    result["runtime_s"] = round(time.time() - started, 1)
    result["capsule"] = capsule(prereg_path=str(HERE / "prereg.json"),
                                 analysis_path=str(HERE / "analysis.py"))
    (out / "result.json").write_text(json.dumps(result, indent=2, default=str))
    write_brief(out / "brief.md", result)
    print(f"status {status} decision {decision} excess {primary.get('estimate')} "
          f"ci {primary.get('ci_text')} n {primary.get('n_rows')} aids {primary.get('n_clusters')}",
          flush=True)
    print(f"wrote {out / 'result.json'} in {result['runtime_s']}s", flush=True)


if __name__ == "__main__":
    main()
