#!/usr/bin/env python
"""Clinical-phase distribution of potent ChEMBL actives: T. cruzi / Leishmania vs HIV-1.

Pre-registered comparison. Run from the repo root:

    .venv/bin/python briefs/ntd-pipeline-attrition/analysis.py --out briefs/ntd-pipeline-attrition
"""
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
from bio.trials import Trials
from biotech import stats
from latam import plot
from latam.brief import validate_result
from latam.capsule import capsule
from latam.openalex import search_works, verify_citations

SEED = 0
N_BOOT = 10_000
N_PERM = 10_000
P_MIN = 6
P_SENS = 7
PROMISC_CAP = 120
PROMISC_MIN_TARGETS = 10
ALPHA = 0.05
CI_LEVEL = 0.95
FAR_SMALLER = 0.5
CHUNK = 400

ACT_ONLY = (
    "activity_id,molecule_chembl_id,parent_molecule_chembl_id,document_chembl_id,"
    "assay_chembl_id,assay_type,target_chembl_id,target_organism,pchembl_value,"
    "standard_type,document_year"
)
MOL_ONLY = "molecule_chembl_id,max_phase,molecule_hierarchy"
BUCKETS = ["0 preclinical", "0.5-1", "2", "3", "4 approved"]

# OpenAlex query whose response is already cached. Titles below are the registry titles.
RELATED_QUERY = "drug discovery pipeline neglected tropical diseases Chagas leishmaniasis attrition"
RELEVANCE = {
    "10.2147/dddt.s16381":
        "Describes the DNDi product-development partnership, built because commercial development does not follow neglected-disease chemistry.",
    "10.1016/j.ijpddr.2019.05.002":
        "Reports phenotypic-screen starting points for leishmaniasis and Chagas disease, the kind of chemistry this ChEMBL cohort counts.",
    "10.1038/s41586-018-0327-4":
        "Reviews why tropical-disease drug discovery stalls between a chemical starting point and a medicine, the claim tested here.",
    "10.1371/journal.pmed.0010006":
        "States the neglected-disease pipeline gap from discovery through to patients, which this brief measures against an HIV-1 comparator.",
    "10.1038/nrmicro.2016.193":
        "Argues that anti-trypanosomatid chemistry exists and that clinical translation remains the scarce step.",
    "10.1590/0074-02760200501":
        "A Latin American account of the translational bottleneck specific to Chagas disease drug development.",
}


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
            label = params.get("target_organism") or params.get("parent_molecule_chembl_id") or ""
            print(f"    page {path} {label} {len(rows)}/{total}", flush=True)
        if not recs or not meta.get("next"):
            break
        offset += len(recs)
        if total and offset >= total or offset > 250_000:
            break
    return rows, total


def bucket_of(mp):
    if mp >= 4:
        return 4
    if mp >= 3:
        return 3
    if mp >= 2:
        return 2
    if mp >= 0.5:
        return 1
    return 0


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
    return {"query": query, "n_search_hits": len(hits), "n_search_total": total,
            "n_dropped_other_organism": len(dropped),
            "dropped_organisms": sorted(set(dropped)),
            "organisms": orgs, "n_organism_strings": len(orgs),
            "n_targets": sum(len(v) for v in orgs.values())}


def pull_activities(ch, organism):
    rows, total = page(
        ch.c, "activity", "activities",
        target_organism=organism, pchembl_value__isnull="false",
        pchembl_value__gte=P_MIN, only=ACT_ONLY,
    )
    if total > 200_000:
        raise RuntimeError(f"{organism}: activity total {total} looks unfiltered")
    if rows and rows[0].get("target_organism") is not None:
        bad = [r for r in rows if (r.get("target_organism") or "").strip().lower() != organism.lower()]
        if bad:
            raise RuntimeError(
                f"target_organism={organism!r} failed on {len(bad)}/{len(rows)} rows "
                f"(e.g. {bad[0].get('target_organism')!r})")
    got = len({r.get("activity_id") for r in rows})
    if total and got < 0.99 * total:
        raise RuntimeError(f"{organism}: pulled {got} unique activities, total_count {total}")
    return rows, total


def pull_phases(ch):
    phases, checked, bad = {}, 0, 0
    per_phase = {}
    for ph in (0.5, 1, 2, 3, 4):
        recs, total = page(ch.c, "molecule", "molecules", max_phase=ph, only=MOL_ONLY)
        per_phase[str(ph)] = {"n_returned": len(recs), "total_count": total}
        for m in recs:
            try:
                mp = float(m.get("max_phase"))
            except (TypeError, ValueError):
                bad += 1
                continue
            checked += 1
            if abs(mp - float(ph)) > 1e-6:
                bad += 1
                continue
            ids = [m.get("molecule_chembl_id")]
            parent = (m.get("molecule_hierarchy") or {}).get("parent_chembl_id")
            if parent:
                ids.append(parent)
            for cid in ids:
                if cid:
                    phases[cid] = max(phases.get(cid, 0.0), mp)
        print(f"  phase {ph}: {len(recs)} molecules (total_count {total})", flush=True)
    if checked and bad / checked > 0.01:
        raise RuntimeError(f"max_phase filter failed on {bad}/{checked} molecule rows")
    return phases, {"per_phase": per_phase, "n_ids": len(phases), "n_mismatch": bad}


def aggregate(rows, phases, pmin=P_MIN, assay_types=None, drop_docs=None):
    acc = {}
    for r in rows:
        try:
            pch = float(r.get("pchembl_value"))
        except (TypeError, ValueError):
            continue
        if pch < pmin:
            continue
        at = r.get("assay_type") or None
        if assay_types is not None and at not in assay_types:
            continue
        doc = r.get("document_chembl_id") or "NO_DOC"
        if drop_docs and doc in drop_docs:
            continue
        cid = r.get("parent_molecule_chembl_id") or r.get("molecule_chembl_id")
        if not cid:
            continue
        d = acc.get(cid)
        if d is None:
            d = acc[cid] = {"docs": {}, "assays": set(), "targets": set(), "types": set(),
                            "standards": Counter(), "best": pch, "n_rows": 0,
                            "used_parent": bool(r.get("parent_molecule_chembl_id"))}
        d["n_rows"] += 1
        d["best"] = max(d["best"], pch)
        d["assays"].add(r.get("assay_chembl_id"))
        d["targets"].add(r.get("target_chembl_id"))
        if at:
            d["types"].add(at)
        if r.get("standard_type"):
            d["standards"][r["standard_type"]] += 1
        year = r.get("document_year")
        y = int(year) if year not in (None, "") else None
        if doc not in d["docs"]:
            d["docs"][doc] = y
        else:
            old = d["docs"][doc]
            if y is not None and (old is None or y < old):
                d["docs"][doc] = y
    out = {}
    for cid, d in acc.items():
        docs = d["docs"]
        primary = min(docs, key=lambda k: (docs[k] if docs[k] is not None else 99999, k))
        out[cid] = {
            "max_phase": float(phases.get(cid, 0.0)),
            "primary_doc": primary,
            "primary_year": docs[primary],
            "n_docs": len(docs),
            "docs": docs,
            "assay_types": sorted(d["types"]),
            "n_assays": len([a for a in d["assays"] if a]),
            "n_targets_in_set": len([t for t in d["targets"] if t]),
            "best_pchembl": d["best"],
            "n_rows": d["n_rows"],
            "on_disease": False,
        }
    return out


def dominant_document(rows, pmin=P_MIN):
    docs = defaultdict(set)
    for r in rows:
        try:
            pch = float(r.get("pchembl_value"))
        except (TypeError, ValueError):
            continue
        if pch < pmin:
            continue
        cid = r.get("parent_molecule_chembl_id") or r.get("molecule_chembl_id")
        doc = r.get("document_chembl_id") or "NO_DOC"
        if cid:
            docs[doc].add(cid)
    if not docs:
        return None, 0
    doc = max(docs, key=lambda k: (len(docs[k]), k))
    return doc, len(docs[doc])


def year_key(rec):
    y = rec.get("primary_year")
    if y is None:
        return "NO_YEAR"
    return f"{int(y):04d}"


def cluster_stats(compounds, keyfn=None):
    groups = defaultdict(list)
    for rec in compounds.values():
        key = rec["primary_doc"] if keyfn is None else keyfn(rec)
        groups[key].append(rec)
    keys = sorted(groups)
    n = np.zeros(len(keys))
    k_clin = np.zeros(len(keys))
    k_appr = np.zeros(len(keys))
    k_on = np.zeros(len(keys))
    buckets = np.zeros((len(keys), 5))
    for i, k in enumerate(keys):
        recs = groups[k]
        n[i] = len(recs)
        for rec in recs:
            mp = rec["max_phase"]
            if mp >= 1:
                k_clin[i] += 1
            if mp >= 4:
                k_appr[i] += 1
            if mp >= 1 and rec.get("on_disease"):
                k_on[i] += 1
            buckets[i, bucket_of(mp)] += 1
    return {"docs": keys, "n": n, "k_clin": k_clin, "k_appr": k_appr, "k_on": k_on, "buckets": buckets}


def _percentile(reps, point):
    reps = np.asarray(reps, float)
    reps = reps[np.isfinite(reps)]
    if len(reps) == 0:
        return float(point), float(point), 0, True
    lo = float(np.percentile(reps, 2.5))
    hi = float(np.percentile(reps, 97.5))
    expanded = lo > point or hi < point
    lo = min(lo, float(point))
    hi = max(hi, float(point))
    return lo, hi, int(len(reps)), bool(expanded)


def boot_ratio(k, n, n_boot=N_BOOT, seed=SEED):
    point_n = float(n.sum())
    point = float(k.sum() / point_n) if point_n else float("nan")
    rng = np.random.default_rng(seed)
    reps = []
    n_clust = len(n)
    if n_clust == 0 or point_n == 0:
        return point, point, point, 0, True
    done = 0
    while done < n_boot:
        m = min(CHUNK, n_boot - done)
        idx = rng.integers(0, n_clust, size=(m, n_clust))
        den = n[idx].sum(axis=1)
        num = k[idx].sum(axis=1)
        ok = den > 0
        reps.append(num[ok] / den[ok])
        done += m
    reps = np.concatenate(reps) if reps else np.array([])
    lo, hi, n_valid, expanded = _percentile(reps, point)
    return point, lo, hi, n_valid, expanded


def boot_diff(k1, n1, k2, n2, n_boot=N_BOOT, seed=SEED):
    p1 = float(k1.sum() / n1.sum()) if n1.sum() else float("nan")
    p2 = float(k2.sum() / n2.sum()) if n2.sum() else float("nan")
    point = p1 - p2
    rng = np.random.default_rng(seed)
    reps = []
    c1, c2 = len(n1), len(n2)
    done = 0
    while done < n_boot:
        m = min(CHUNK, n_boot - done)
        i1 = rng.integers(0, c1, size=(m, c1))
        i2 = rng.integers(0, c2, size=(m, c2))
        d1 = n1[i1].sum(axis=1)
        d2 = n2[i2].sum(axis=1)
        ok = (d1 > 0) & (d2 > 0)
        diff = k1[i1].sum(axis=1)[ok] / d1[ok] - k2[i2].sum(axis=1)[ok] / d2[ok]
        reps.append(diff)
        done += m
    reps = np.concatenate(reps) if reps else np.array([])
    lo, hi, n_valid, expanded = _percentile(reps, point)
    return point, lo, hi, n_valid, expanded, p1, p2


def perm_p(k1, n1, k2, n2, obs, n_perm=N_PERM, seed=SEED):
    """One-sided document-permutation probabilities on both tails.

    The lower tail is the pre-registered support test (a difference at least as
    negative as observed). The upper tail is descriptive and is not in the decision rule.
    Both counts use the same permutations, so the lower-tail result is unchanged.
    """
    k = np.concatenate([k1, k2])
    n = np.concatenate([n1, n2])
    na = len(k1)
    rng = np.random.default_rng(seed)
    hits_low = 0
    hits_high = 0
    for _ in range(n_perm):
        order = rng.permutation(len(k))
        a, b = order[:na], order[na:]
        d = k[a].sum() / n[a].sum() - k[b].sum() / n[b].sum()
        if d <= obs + 1e-15:
            hits_low += 1
        if d >= obs - 1e-15:
            hits_high += 1
    p_low = float((hits_low + 1) / (n_perm + 1))
    p_high = float((hits_high + 1) / (n_perm + 1))
    return p_low, int(hits_low), p_high, int(hits_high)


def ci_str(lo, hi):
    return f"[{lo:.8f}, {hi:.8f}]"


def pct(x):
    return 100.0 * float(x)


def wilson_pct(k, n):
    w = stats.wilson_ci(int(k), int(n), conf=CI_LEVEL, as_percent=True)
    return float(w["estimate"]), float(w["ci"][0]), float(w["ci"][1])


def choose_prop_ci(point_pct, blo, bhi, wlo, whi):
    """Prefer the document-cluster interval when it has width. Otherwise use Wilson."""
    width = bhi - blo
    if width > 1e-6:
        return blo, bhi, "document-cluster percentile bootstrap"
    return wlo, whi, "Wilson score interval; the document bootstrap was a point mass"


def mark_indications(compounds, on_ids):
    for cid, rec in compounds.items():
        rec["on_disease"] = cid in on_ids
    return compounds


def assay_mix(compounds):
    only_b = only_f = both = other = 0
    for rec in compounds.values():
        ts = set(rec["assay_types"])
        b, f = "B" in ts, "F" in ts
        if b and f:
            both += 1
        elif b:
            only_b += 1
        elif f:
            only_f += 1
        else:
            other += 1
    return {"only_binding": only_b, "only_functional": only_f, "both": both,
            "neither_binding_nor_functional": other, "n": len(compounds)}


def size_summary(stats_obj):
    n = stats_obj["n"]
    docs = stats_obj["docs"]
    if len(n) == 0:
        return {"n_clusters": 0, "median_compounds": None, "max_compounds": 0,
                "max_share": None, "max_document": None}
    imax = max(range(len(n)), key=lambda i: (float(n[i]), str(docs[i])))
    return {"n_clusters": int(len(n)),
            "median_compounds": float(np.median(n)),
            "max_compounds": int(n[imax]),
            "max_share": float(n[imax] / n.sum()),
            "max_document": docs[imax]}


def indication_text(rec):
    return " ".join(str(rec.get(f) or "") for f in ("mesh_heading", "efo_term")).lower()


def fetch_indications(ch, terms):
    recs, meta = [], []
    seen = set()
    for term in terms:
        for field in ("mesh_heading__icontains", "efo_term__icontains"):
            rows, total = page(ch.c, "drug_indication", "drug_indications", **{field: term})
            matched = 0
            for rec in rows:
                if term.lower() in indication_text(rec):
                    matched += 1
                did = rec.get("drugind_id")
                if did not in seen:
                    seen.add(did)
                    recs.append(rec)
            meta.append({"term": term, "field": field, "total_count": total, "n_returned": len(rows),
                         "n_text_match": matched})
            if rows and matched / len(rows) < 0.8:
                raise RuntimeError(f"indication filter {field}={term!r} matched {matched}/{len(rows)}")
            print(f"  indications {field} {term}: {len(rows)} (total {total})", flush=True)
    return recs, meta


def classify_ntd(text):
    leish = "leishman" in text
    chagas = "chagas" in text
    tryp = "trypanosom" in text
    american = ("american" in text) or ("cruzi" in text) or chagas
    if leish or chagas or (tryp and american):
        return "on"
    if tryp:
        return "african_only"
    return "other"


def classify_hiv(text):
    if re.search(r"\bhiv\b", text) or "human immunodeficiency" in text or "acquired immunodeficiency" in text:
        return "on"
    return "other"


def indication_ids(recs, classifier):
    on, other, african = set(), set(), set()
    for rec in recs:
        kind = classifier(indication_text(rec))
        ids = {rec.get("parent_molecule_chembl_id"), rec.get("molecule_chembl_id")}
        ids = {i for i in ids if i}
        if kind == "on":
            on |= ids
        elif kind == "african_only":
            african |= ids
        else:
            other |= ids
    return on, other, african


def overlap_stats(compounds, on_ids):
    clinical = [c for c, r in compounds.items() if r["max_phase"] >= 1]
    matched = [c for c in clinical if c in on_ids]
    return {"n_clinical": len(clinical), "n_on_disease": len(matched),
            "n_compounds": len(compounds),
            "k_on_of_all": len(matched)}


def n_targets_for(ch, cid):
    targets, offset, total, pulled = set(), 0, None, 0
    while pulled < 4000:
        body = ch.c.get(
            "activity.json", limit=1000, offset=offset, parent_molecule_chembl_id=cid,
            pchembl_value__isnull="false", pchembl_value__gte=P_MIN,
            only="target_chembl_id,parent_molecule_chembl_id,pchembl_value",
        ) or {}
        recs = body.get("activities") or []
        meta = body.get("page_meta") or {}
        if total is None:
            total = int(meta.get("total_count") or 0)
        if total > 200_000:
            raise RuntimeError(f"promiscuity filter ignored for {cid}: total {total}")
        if recs and recs[0].get("parent_molecule_chembl_id") not in (None, cid):
            raise RuntimeError(f"parent filter failed for {cid}")
        for rec in recs:
            if rec.get("target_chembl_id"):
                targets.add(rec["target_chembl_id"])
        pulled += len(recs)
        if not recs or not meta.get("next"):
            break
        offset += len(recs)
    truncated = bool(total and pulled < total)
    return len(targets), total or pulled, truncated


def screen_promiscuity(ch, compounds):
    clinical = sorted(c for c, r in compounds.items() if r["max_phase"] >= 1)
    sample = clinical[:PROMISC_CAP]
    flagged, unresolved = [], []
    for i, cid in enumerate(sample, 1):
        n_t, n_act, truncated = n_targets_for(ch, cid)
        if n_t > PROMISC_MIN_TARGETS:
            flagged.append(cid)
        elif truncated:
            unresolved.append(cid)
        if i % 20 == 0 or i == len(sample):
            print(f"    promiscuity {i}/{len(sample)} flagged {len(flagged)}", flush=True)
    return {"n_clinical": len(clinical), "n_screened": len(sample), "n_flagged": len(flagged),
            "n_unresolved_truncated": len(unresolved), "flagged": flagged,
            "threshold_targets": PROMISC_MIN_TARGETS, "cap": PROMISC_CAP}


def drop_ids(compounds, ids):
    ban = set(ids)
    return {c: r for c, r in compounds.items() if c not in ban}


def fmt_diff_result(p1, n1, k1, p2, n2, k2, lo, hi):
    """All figures are percentages or percentage points, already scaled."""
    holds = bool(hi < 0 and hi > lo)
    text = (f"NTD {p1:.2f}% ({k1}/{n1}) versus HIV-1 {p2:.2f}% ({k2}/{n2}); "
            f"difference {p1 - p2:.2f} percentage points (interval {lo:.2f} to {hi:.2f}). ")
    if hi < 0 and hi > lo:
        text += "The interval lies entirely below zero."
    elif lo > 0 and hi > lo:
        text += "The interval lies entirely above zero, so this check did not hold."
    elif hi <= lo:
        text += "The interval is degenerate, so this check did not hold."
    else:
        text += "The interval includes zero, so this check did not hold."
    return text, holds


def direction_counts(recs):
    out = {"n": 0, "below": 0, "above": 0, "includes_zero": 0, "degenerate": 0}
    for rec in recs:
        if rec.get("empty") or rec.get("diff_pp") is None:
            continue
        out["n"] += 1
        lo, hi = rec["lo_pp"], rec["hi_pp"]
        if not (hi > lo):
            out["degenerate"] += 1
        elif hi < 0:
            out["below"] += 1
        elif lo > 0:
            out["above"] += 1
        else:
            out["includes_zero"] += 1
    return out


def comparison(comp_a, comp_b, seed=SEED, keyfn=None):
    sa, sb = cluster_stats(comp_a, keyfn), cluster_stats(comp_b, keyfn)
    point, lo, hi, n_valid, expanded, p1, p2 = boot_diff(
        sa["k_clin"], sa["n"], sb["k_clin"], sb["n"], seed=seed)
    k1, n1 = int(sa["k_clin"].sum()), int(sa["n"].sum())
    k2, n2 = int(sb["k_clin"].sum()), int(sb["n"].sum())
    return {"p1": p1, "p2": p2, "k1": k1, "n1": n1, "k2": k2, "n2": n2,
            "diff": point, "lo": lo, "hi": hi, "n_valid": n_valid, "expanded": expanded,
            "stats_a": sa, "stats_b": sb}


def dist_rows(compounds, stats_obj, seed):
    rows = []
    n_tot = int(stats_obj["n"].sum())
    for i, label in enumerate(BUCKETS):
        k = int(stats_obj["buckets"][:, i].sum())
        point, lo, hi, n_valid, expanded = boot_ratio(
            stats_obj["buckets"][:, i], stats_obj["n"], seed=seed)
        w_point, w_lo, w_hi = wilson_pct(k, n_tot) if n_tot else (float("nan"), float("nan"), float("nan"))
        blo, bhi = pct(lo), pct(hi)
        clo, chi, how = choose_prop_ci(pct(point), blo, bhi, w_lo, w_hi)
        rows.append({"bucket": label, "n": k, "n_compounds": n_tot,
                     "percent": pct(point) if n_tot else float("nan"),
                     "ci_low": clo, "ci_high": chi, "ci": ci_str(clo, chi),
                     "ci_method": how, "wilson_low": w_lo, "wilson_high": w_hi,
                     "bootstrap_low": blo, "bootstrap_high": bhi,
                     "n_boot_valid": n_valid, "ci_expanded": expanded})
    return rows


def prop_finding(claim, k, n, stats_k, stats_n, seed, finding_id):
    point, lo, hi, n_valid, expanded = boot_ratio(stats_k, stats_n, seed=seed)
    w_point, w_lo, w_hi = wilson_pct(k, n)
    blo, bhi = pct(lo), pct(hi)
    clo, chi, how = choose_prop_ci(pct(point), blo, bhi, w_lo, w_hi)
    return {"id": finding_id, "claim": claim, "value": pct(point), "unit": "percent",
            "ci": ci_str(clo, chi), "ci_low": clo, "ci_high": chi, "n": int(n),
            "method": f"{how}, {N_BOOT} resamples, seed {SEED}",
            "effect_size": f"{int(k)}/{int(n)} compounds",
            "wilson_low": w_lo, "wilson_high": w_hi, "n_boot_valid": n_valid,
            "ci_expanded": expanded}


def confidence_scores(ch, assay_ids, label, cap=4000):
    ids = sorted(a for a in assay_ids if a)
    sampled = False
    if len(ids) > cap:
        rng = np.random.default_rng(SEED)
        ids = sorted(rng.choice(ids, size=cap, replace=False).tolist())
        sampled = True
    print(f"  assay confidence {label}: {len(ids)} assays", flush=True)
    recs = ch.assays_by_id(ids)
    scores = []
    for a in ids:
        raw = (recs.get(a) or {}).get("confidence_score")
        try:
            scores.append(float(raw) if raw is not None else None)
        except (TypeError, ValueError):
            scores.append(None)
    known = [s for s in scores if s is not None]
    return {"label": label, "n_assays_in_set": len(assay_ids), "n_scored": len(ids),
            "sampled": sampled, "n_joined": len(recs),
            "n_score_9": sum(1 for s in known if s == 9),
            "n_score_8": sum(1 for s in known if s == 8),
            "n_score_le_1": sum(1 for s in known if s <= 1),
            "n_other": sum(1 for s in known if s not in (8, 9) and s > 1),
            "n_missing": sum(1 for s in scores if s is None)}


def known_drugs(ch, ntd):
    out = []
    for name in ("benznidazole", "nifurtimox", "miltefosine"):
        body = ch.c.get("molecule/search.json", q=name, limit=8) or {}
        hits = body.get("molecules") or []
        chosen = None
        for m in hits:
            pref = (m.get("pref_name") or "").strip().lower()
            if pref == name:
                chosen = m
                break
        if chosen is None and hits:
            chosen = hits[0]
        if not chosen:
            out.append({"name": name, "found": False})
            continue
        cid = chosen.get("molecule_chembl_id")
        parent = (chosen.get("molecule_hierarchy") or {}).get("parent_chembl_id") or cid
        try:
            phase = float(chosen["max_phase"]) if chosen.get("max_phase") is not None else None
        except (TypeError, ValueError):
            phase = None
        out.append({"name": name, "molecule_chembl_id": cid, "parent_chembl_id": parent,
                    "record_max_phase": phase, "in_ntd_set": parent in ntd or cid in ntd,
                    "assigned_phase": ntd.get(parent, ntd.get(cid, {})).get("max_phase")})
    return out


def spot_check(ch, compounds, phases, n=10):
    missing = [c for c in sorted(compounds) if c not in phases]
    sample = missing[:n]
    bad = []
    for cid in sample:
        m = ch.molecule(cid) or {}
        try:
            mp = float(m["max_phase"]) if m.get("max_phase") is not None else None
        except (TypeError, ValueError):
            mp = None
        parent = (m.get("molecule_hierarchy") or {}).get("parent_chembl_id")
        if mp is not None and mp >= 0.5:
            bad.append({"molecule": cid, "max_phase": mp, "parent": parent})
    return {"n_checked": len(sample), "n_contradicting": len(bad), "detail": bad,
            "n_missing_from_phase_map": len(missing)}


def trial_arm(tr, condition):
    n_reg = int(tr.count(query_cond=condition, filter_advanced="AREA[StudyType]INTERVENTIONAL"))
    studies = tr.studies(max_records=max(n_reg, 1), query_cond=condition,
                         filter_advanced="AREA[StudyType]INTERVENTIONAL",
                         fields=["NCTId", "InterventionName", "InterventionType"])
    names = set()
    for s in studies:
        for iv in (s.get("protocolSection", {}).get("armsInterventionsModule", {})
                   .get("interventions") or []):
            if iv.get("type") in ("DRUG", "BIOLOGICAL") and iv.get("name"):
                names.add(re.sub(r"\s+", " ", iv["name"].strip().lower()))
    print(f"  trials {condition}: {len(studies)}/{n_reg} studies, {len(names)} names", flush=True)
    return {"condition": condition, "n_interventional_registrations": n_reg,
            "n_studies_paged": len(studies), "names": names,
            "truncated": len(studies) < n_reg}


def render_brief(r):
    p = r["primary"]
    ind = r["indications"]
    dec = r["decision"]
    if dec == "supported":
        dec_sentence = ("The pre-registered rule is met: the interval lies entirely below zero and the "
                        "one-sided document-permutation probability is below the threshold.")
    elif dec == "falsified":
        dec_sentence = ("The pre-registered hypothesis is falsified: the interval lies entirely above zero, "
                        "so the NTD clinical-entry proportion is higher than the HIV-1 proportion.")
    else:
        dec_sentence = ("The pre-registered rule is not met, so the comparison is inconclusive: support "
                        "required an interval entirely below zero and a one-sided permutation probability "
                        "below the threshold.")
    org_lines = []
    for row in r["organism_activity"]:
        org_lines.append(f"| {row['group']} | {row['organism']} | {row['n_activities']} | {row['n_targets_resolved']} |")
    sens_lines = []
    for s in r["sensitivity"]:
        sens_lines.append(f"- **{s['what']}.** {s['result']}")
    if any(s["holds"] is False for s in r["sensitivity"]):
        sens_lines.append("Checks that did not hold are marked in the sentences above and are not treated as support.")
    lim_lines = "\n".join(f"- {x}" for x in r["limitations"])
    rel_lines = []
    for w in r["related_work"]:
        authors = ", ".join(w.get("authors") or [])
        rel_lines.append(f"- {authors} ({w['year']}). {w['title']}. DOI `{w['doi']}`. {w['relevance']}")
    kn = r["known_drugs"]
    flags = r.get("additional_flags") or {}
    if flags.get("approved_removed_includes_zero"):
        mind_approved = ("The approved-compound cut already has an interval that includes zero, so records at max_phase 4 carry the falsifying difference. That withdraws a reading of the primary difference as progress of antiparasitic series. The pre-registered decision remains the document-level comparison.")
    else:
        mind_approved = ("An interval on the approved-compound cut that included zero would mean records at max_phase 4 carry the falsifying difference, and would withdraw a reading of that difference as progress of antiparasitic series.")
    if flags.get("year_block_includes_zero"):
        mind_year = ("The year-block interval already includes zero, so the document-level falsification does not survive treating a publication year as the dependent unit.")
    else:
        mind_year = ("A year-block interval that included zero would mean the document-level falsification does not survive treating a publication year as the dependent unit.")
    kn_bits = []
    for d in kn:
        if not d.get("found", True) and "molecule_chembl_id" not in d:
            kn_bits.append(f"{d['name']} did not resolve")
        else:
            where = "in" if d.get("in_ntd_set") else "not in"
            kn_bits.append(f"{d['name']} is {where} the NTD compound set")
    dist_n = r["phase_distribution"]["ntd"]
    dist_h = r["phase_distribution"]["hiv"]
    dist_lines = ["| Bucket | NTD n | NTD % | NTD interval | HIV-1 n | HIV-1 % | HIV-1 interval |",
                  "| --- | --- | --- | --- | --- | --- | --- |"]
    for a, b in zip(dist_n, dist_h):
        dist_lines.append(
            f"| {a['bucket']} | {a['n']} | {a['percent']:.2f} | {a['ci_low']:.2f} to {a['ci_high']:.2f} "
            f"| {b['n']} | {b['percent']:.2f} | {b['ci_low']:.2f} to {b['ci_high']:.2f} |")
    am = r["assay_mix"]
    cf = r["confidence_summary"]
    sec = r["on_disease_findings"]
    text = f"""# How far do antiparasitic compounds actually get?

**Confidence:** {r['confidence']}

## Question

For parent compounds with at least one reported ChEMBL activity at pchembl {P_MIN} or higher against Trypanosoma cruzi or Leishmania spp., what share ever reached a clinical phase, and how does that share compare with compounds active against Human immunodeficiency virus 1?

## Why it matters for Latin America

Chagas disease and the leishmaniases are endemic across Latin America, and both still depend on a very small set of medicines. The usual account is that antiparasitic chemistry is published and then stalls before development. A phase distribution, set against a commercially developed infection, separates a shortage of potent published compounds from a shortage of compounds that anyone took into the clinic. This brief is not a country-level rate. The countries listed are the Latin American endemic setting the question is asked for.

## Pre-registered hypothesis

{r['hypothesis']}

The comparator, named before the pull, is Human immunodeficiency virus 1. It is an infectious-disease class with a long commercial development history, and its ChEMBL assays mix cell-based and molecular-target formats, which is closer to the antiparasitic corpus than a human kinase or GPCR class would be. The primary number is the difference in clinical-entry proportion, NTD minus HIV-1, in percentage points. Clinical entry means ChEMBL max_phase of at least 1 for any indication. The null is no difference. The rule supports the hypothesis only when the document-cluster bootstrap interval lies entirely below zero and the one-sided document-permutation probability is below {r['parameters']['alpha']}. An interval entirely above zero falsifies it. An interval that includes zero is inconclusive. The last sentence of the hypothesis says an interval that includes zero falsifies the claim; where that sentence and the decision rule disagree, this analysis follows the decision rule. A second, descriptive quantity is the share of clinical-stage compounds with a ChEMBL indication for Chagas disease, American trypanosomiasis or leishmaniasis, versus HIV or AIDS for the comparator.

## Data

ChEMBL release `{r['chembl_version']}` (release date {r['chembl_release_date']}), REST base `https://www.ebi.ac.uk/chembl/api/data`. Activities were filtered to a non-null pchembl value of at least {P_MIN}. No target confidence_score cutoff was applied: whole-organism antiparasitic assays are phenotypic and are legitimately unscored for a molecular target. Compounds are parent molecules (`parent_molecule_chembl_id`, or the molecule id when no parent is recorded). Clinical phase comes from every ChEMBL molecule with max_phase 0.5, 1, 2, 3 or 4; a parent absent from that list is treated as preclinical. The phase value was also copied onto the parent id in the molecule hierarchy, so a salt that carries the phase still marks the parent.

Organism strings came from ChEMBL target search, keeping names that start with Trypanosoma cruzi, Leishmania, or Human immunodeficiency virus 1. Search hits for other organisms were dropped and counted. Activity rows were then pulled by `target_organism` for every retained string.

| Group | Organism | Activity rows | Targets resolved |
| --- | --- | --- | --- |
{chr(10).join(org_lines)}

The NTD set has {r['cohort']['ntd_compounds']} parent compounds from {r['cohort']['ntd_activities']} activity rows and {r['cohort']['ntd_clusters']} primary documents. The HIV-1 set has {r['cohort']['hiv_compounds']} parent compounds from {r['cohort']['hiv_activities']} activity rows and {r['cohort']['hiv_clusters']} primary documents. {r['cohort']['n_in_both']} compounds sit in both sets. {r['cohort']['ntd_no_doc']} NTD compounds and {r['cohort']['hiv_no_doc']} HIV-1 compounds had no document id and share a single missing-document cluster within their set.

Phase lookup covered {r['phase_map']['n_ids']} molecule or parent ids. The complement spot check contradicted the preclinical assignment for {r['phase_spotcheck']['n_contradicting']} of {r['phase_spotcheck']['n_checked']} sampled compounds that were absent from the phase map. Known medicines: {'; '.join(kn_bits)}.

Assay types on the NTD compounds: {am['ntd']['only_functional']} functional only, {am['ntd']['only_binding']} binding only, {am['ntd']['both']} both, {am['ntd']['neither_binding_nor_functional']} neither. HIV-1 compounds: {am['hiv']['only_functional']} functional only, {am['hiv']['only_binding']} binding only, {am['hiv']['both']} both, {am['hiv']['neither_binding_nor_functional']} neither.

Confidence scores describe target assignment, not assay quality. Among joined NTD assays, {cf['ntd']['n_score_le_1']} of {cf['ntd']['n_scored']} scored 1 or below and {cf['ntd']['n_score_9']} scored 9. Among joined HIV-1 assays, {cf['hiv']['n_score_le_1']} of {cf['hiv']['n_scored']} scored 1 or below and {cf['hiv']['n_score_9']} scored 9. Sampled flag for HIV-1 assays: {str(cf['hiv']['sampled']).lower()}. Sampled flag for NTD assays: {str(cf['ntd']['sampled']).lower()}.

ClinicalTrials.gov API v2 supplied the triangulation: interventional registrations with condition queries Chagas Disease, Leishmaniasis and HIV Infections. OpenAlex supplied the related-work list. {r['citations']['n_verified']} of {r['citations']['n']} DOIs verified, with {r['citations'].get('n_unchecked', 0)} unchecked.

## Method

Each parent compound is assigned to one cluster, the document with the earliest document year, ties broken by document id. The clinical-entry proportion is the number of compounds with max_phase of at least 1 divided by the number of compounds. The primary interval resamples documents with replacement, independently in each set, {N_BOOT} times at seed {SEED}, and takes the {r['parameters']['percentile_low']} and {r['parameters']['percentile_high']} percentiles of the difference in proportions. If that percentile interval missed the point estimate, it was widened just enough to include the estimate. That widening was applied to the primary difference in {r['primary']['n_intervals_expanded']} interval. The permutation test reassigns document-level (clinical count, size) pairs between the two sets, keeping the number of documents per set fixed, {N_PERM} times, and reports a one-sided probability for a difference at least as low as observed, with the (hits + 1) / (permutations + 1) correction. The same permutations also yield a one-sided probability for a difference at least as high as observed. That upper-tail probability is descriptive and does not enter the decision rule. Marginal phase shares use the same document bootstrap. Wilson intervals are stored beside them and are used only when the bootstrap distribution is a point mass. Wilson intervals treat compounds as independent, so they are not the decision interval.

The phase buckets follow the pre-registration: preclinical (no phase or phase 0), 0.5 through phase 1, phase 2, phase 3, and phase 4. The primary numerator is still max_phase of at least 1, so a phase of 0.5 alone is not clinical entry. There are {r['cohort']['ntd_phase_0_5']} such NTD compounds and {r['cohort']['hiv_phase_0_5']} HIV-1 compounds.

Sensitivity analyses on the clinical-entry difference are scored only by whether the interval lies entirely below zero: potency cutoff {P_SENS}; binding assays only; functional assays only; removal of frequent hitters (more than {PROMISC_MIN_TARGETS} distinct targets at pchembl {P_MIN}, screened on the first {PROMISC_CAP} clinical-stage compounds in ChEMBL-id order in each set); dropping the document that contributes the most distinct compounds in each set. An interval entirely above zero fails that support check. The trial check holds only when the count of distinct drug or biological intervention names for Chagas disease plus leishmaniasis is under half the HIV count (ratio below {FAR_SMALLER}). Two further checks are reported and do not enter the decision rule: a year-block bootstrap that resamples the calendar year of the primary document, and a cut that removes every compound with max_phase of 4 or higher.

## Results

{dec_sentence}

The primary difference, NTD minus HIV-1, is {p['diff_pp']:.2f} percentage points (interval {p['diff_lo_pp']:.2f} to {p['diff_hi_pp']:.2f}). The NTD clinical-entry share is {p['ntd_percent']:.2f}% ({p['ntd_k']}/{p['ntd_n']} compounds). The HIV-1 share is {p['hiv_percent']:.2f}% ({p['hiv_k']}/{p['hiv_n']}). The one-sided permutation probability for a difference at least as low as observed is {p['permutation_p']:.4f}. The one-sided permutation probability for a difference at least as high as observed is {p['permutation_p_high']:.4f}; it is descriptive and is not part of the decision rule. The ratio of the two proportions is {p['ratio']:.3f}.

{chr(10).join(dist_lines)}

Intervals in the table are the reported 95% intervals on the percent of compounds in that bucket.

Among clinical-stage NTD compounds, {sec['ntd_of_clinical_percent']:.2f}% ({ind['ntd']['n_on_disease']}/{ind['ntd']['n_clinical']}, interval {sec['ntd_of_clinical_lo']:.2f} to {sec['ntd_of_clinical_hi']:.2f}) have a Chagas, American trypanosomiasis or leishmaniasis indication. Among clinical-stage HIV-1 compounds, {sec['hiv_of_clinical_percent']:.2f}% ({ind['hiv']['n_on_disease']}/{ind['hiv']['n_clinical']}, interval {sec['hiv_of_clinical_lo']:.2f} to {sec['hiv_of_clinical_hi']:.2f}) have an HIV or AIDS indication. As a share of every potent compound, the on-disease clinical yield is {sec['ntd_yield_percent']:.2f}% for the NTD set and {sec['hiv_yield_percent']:.2f}% for HIV-1. Indication rows that mentioned only African trypanosomiasis were not counted as on-disease; {ind['n_african_only_ids']} indication molecule ids were in that excluded class. This secondary contrast was pre-registered as a description and was not given a decision rule.

![Phase distribution](figures/fig1_phase_distribution.png)

![Difference across analyses](figures/fig2_difference_forest.png)

![On-disease clinical compounds](figures/fig3_on_disease.png)

![Trial-name triangulation](figures/fig4_trials_triangulation.png)

## Sensitivity & triangulation

{chr(10).join(sens_lines)}

{r['sensitivity_read']}

The largest primary-document cluster in the NTD set is {r['clusters']['ntd']['max_document']} with {r['clusters']['ntd']['max_compounds']} compounds ({r['clusters']['ntd']['max_share_percent']:.2f}% of the NTD set). The largest primary-document cluster in the HIV-1 set is {r['clusters']['hiv']['max_document']} with {r['clusters']['hiv']['max_compounds']} compounds ({r['clusters']['hiv']['max_share_percent']:.2f}% of the HIV-1 set). A primary-document cluster counts compounds assigned to that document. A document can also contribute rows for compounds whose earliest document is a different one, which is why the dominant-document exclusion names a larger row count than the number of compounds it removes.

## Limitations

{lim_lines}

## Related work

{chr(10).join(rel_lines)}

{r['literature_stance']}

## What would change our mind

An interval for the primary difference that included zero, or a lower-tail permutation probability at or above {r['parameters']['alpha']} when the interval lies below zero, would withdraw support for the pre-registered hypothesis. {mind_approved} {mind_year} A disease-specific phase, recorded for every compound rather than only those with a drug_indication row, that showed the on-disease clinical yield of the NTD set matching HIV-1 would also withdraw the development-bottleneck reading. The trial-name count is a registry census with free-text names; a curated ingredient list from WHO ICTRP that reversed the gap would withdraw the triangulation, not automatically the ChEMBL comparison.

## Next steps

Separate repurposing-library screens from de novo antiparasitic series, using approval year against the first antiparasitic document year. Repeat the same pre-registered contrast for Plasmodium once that corpus is pulled in full. Add ReBEC and WHO ICTRP when a public API exists, and collapse trial intervention strings to ingredients before counting them.

## Revision notes

A clean re-run wrote the result and then exited, because validation looks for the pre-registration beside the output file and a fresh output directory does not contain it. The script now copies the existing pre-registration into the output directory before validation. That file was not edited, and this revision does not add a pre-registration after the fact. The decision interval is still the document-cluster bootstrap. The lower-tail permutation probability is unchanged in definition; the upper tail is reported beside it so a probability near one is not read as evidence of no difference. The dominant-document note now separates compounds that have a row in the dropped document from compounds removed when those rows are dropped. Two checks that are not in the decision rule were added: a year-block bootstrap, and a cut that removes compounds at max_phase 4. Wilson intervals remain a fallback only when a document bootstrap has no width.
"""
    return text


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    plot.style()
    retrieved = datetime.now(timezone.utc).isoformat(timespec="seconds")
    prereg = json.loads((Path(__file__).resolve().parent / "prereg.json").read_text())

    ch = ChEMBL(sleep=0.05)
    status = ch.c.get("status.json") or {}
    chembl_version = status.get("chembl_db_version") or "unknown"
    chembl_date = status.get("chembl_release_date") or "unknown"
    print("ChEMBL", chembl_version, chembl_date, flush=True)

    ntd_res = []
    tc = resolve_organisms(ch, "Trypanosoma cruzi", ["Trypanosoma cruzi"])
    le = resolve_organisms(ch, "Leishmania", ["Leishmania"])
    hv = resolve_organisms(ch, "Human immunodeficiency virus 1",
                           ["Human immunodeficiency virus 1", "Human immunodeficiency virus type 1"])
    print("organisms", tc["n_organism_strings"], le["n_organism_strings"], hv["n_organism_strings"], flush=True)

    rows_by_org = {}
    organism_activity = []
    for group, block in (("NTD", tc), ("NTD", le), ("HIV-1", hv)):
        for org, tids in block["organisms"].items():
            print(f"pull {org}", flush=True)
            recs, total = pull_activities(ch, org)
            rows_by_org[org] = recs
            organism_activity.append({"group": group, "organism": org, "n_activities": len(recs),
                                      "total_count": total, "n_targets_resolved": len(tids)})
            print(f"  {org}: {len(recs)} / {total}", flush=True)

    ntd_rows, hiv_rows, seen = [], [], set()
    for row in organism_activity:
        for rec in rows_by_org[row["organism"]]:
            aid = rec.get("activity_id")
            if aid in seen:
                continue
            if aid is not None:
                seen.add(aid)
            if row["group"] == "NTD":
                ntd_rows.append(rec)
            else:
                hiv_rows.append(rec)
    print(f"rows NTD {len(ntd_rows)} HIV {len(hiv_rows)}", flush=True)

    print("phases", flush=True)
    phases, phase_meta = pull_phases(ch)

    ntd = aggregate(ntd_rows, phases)
    hiv = aggregate(hiv_rows, phases)
    print(f"compounds NTD {len(ntd)} HIV {len(hiv)}", flush=True)

    spot_n = spot_check(ch, ntd, phases, n=10)
    spot_h = spot_check(ch, hiv, phases, n=10)
    spot = {"n_checked": spot_n["n_checked"] + spot_h["n_checked"],
            "n_contradicting": spot_n["n_contradicting"] + spot_h["n_contradicting"],
            "detail": spot_n["detail"] + spot_h["detail"],
            "ntd": spot_n, "hiv": spot_h}
    drugs = known_drugs(ch, ntd)
    print("spot", spot["n_contradicting"], "drugs", [(d["name"], d.get("in_ntd_set")) for d in drugs], flush=True)

    print("indications", flush=True)
    ntd_ind_recs, ntd_ind_meta = fetch_indications(ch, ["chagas", "trypanosom", "leishman"])
    hiv_ind_recs, hiv_ind_meta = fetch_indications(ch, ["hiv", "immunodeficiency"])
    ntd_on, ntd_other, ntd_african = indication_ids(ntd_ind_recs, classify_ntd)
    hiv_on, hiv_other, _hiv_af = indication_ids(hiv_ind_recs, classify_hiv)
    mark_indications(ntd, ntd_on)
    mark_indications(hiv, hiv_on)

    print("primary bootstrap", flush=True)
    prim = comparison(ntd, hiv, seed=SEED)
    p_perm, perm_hits, p_perm_high, perm_hits_high = perm_p(
        prim["stats_a"]["k_clin"], prim["stats_a"]["n"],
        prim["stats_b"]["k_clin"], prim["stats_b"]["n"], prim["diff"], seed=SEED)
    print(f"diff {prim['diff']:.4f} CI {prim['lo']:.4f} {prim['hi']:.4f} "
          f"p_low {p_perm:.4g} p_high {p_perm_high:.4g}", flush=True)

    dist_n = dist_rows(ntd, prim["stats_a"], seed=SEED)
    dist_h = dist_rows(hiv, prim["stats_b"], seed=SEED)

    # Marginal clinical and approved CIs from the same cluster definition.
    ntd_clin_f = prop_finding(
        "Percent of distinct parent compounds with potent (pchembl at least 6) reported activity against "
        "a Trypanosoma cruzi or Leishmania target that reached clinical development (max_phase at least 1, "
        "any indication)",
        prim["k1"], prim["n1"], prim["stats_a"]["k_clin"], prim["stats_a"]["n"], SEED, "ntd_clinical_entry")
    hiv_clin_f = prop_finding(
        "Percent of distinct parent compounds with potent reported activity against Human immunodeficiency "
        "virus 1 that reached clinical development (max_phase at least 1, any indication)",
        prim["k2"], prim["n2"], prim["stats_b"]["k_clin"], prim["stats_b"]["n"], SEED, "hiv_clinical_entry")
    ntd_appr_f = prop_finding(
        "Percent of distinct NTD-active parent compounds that are approved (max_phase 4, any indication)",
        int(prim["stats_a"]["k_appr"].sum()), prim["n1"], prim["stats_a"]["k_appr"], prim["stats_a"]["n"],
        SEED, "ntd_approved")
    hiv_appr_f = prop_finding(
        "Percent of distinct HIV-1-active parent compounds that are approved (max_phase 4, any indication)",
        int(prim["stats_b"]["k_appr"].sum()), prim["n2"], prim["stats_b"]["k_appr"], prim["stats_b"]["n"],
        SEED, "hiv_approved")

    def on_finding(compounds, stats_obj, label, finding_id):
        k = int(stats_obj["k_on"].sum())
        n = int(stats_obj["k_clin"].sum())
        if n == 0:
            return {"id": finding_id, "claim": label, "value": float("nan"), "unit": "percent",
                    "ci": "[nan, nan]", "n": 0, "method": "undefined, no clinical compounds",
                    "effect_size": "0/0 compounds", "ci_low": float("nan"), "ci_high": float("nan")}
        point, lo, hi, n_valid, expanded = boot_ratio(stats_obj["k_on"], stats_obj["k_clin"], seed=SEED)
        w_point, w_lo, w_hi = wilson_pct(k, n)
        blo, bhi = pct(lo), pct(hi)
        clo, chi, how = choose_prop_ci(pct(point), blo, bhi, w_lo, w_hi)
        return {"id": finding_id, "claim": label, "value": pct(point), "unit": "percent",
                "ci": ci_str(clo, chi), "ci_low": clo, "ci_high": chi, "n": n,
                "method": f"{how} among clinical-stage compounds, {N_BOOT} resamples, seed {SEED}",
                "effect_size": f"{k}/{n} clinical compounds",
                "wilson_low": w_lo, "wilson_high": w_hi, "n_boot_valid": n_valid,
                "ci_expanded": expanded, "k": k}

    ntd_on_f = on_finding(
        ntd, prim["stats_a"],
        "Secondary: percent of clinical-stage NTD compounds with a ChEMBL drug indication for Chagas disease, "
        "American trypanosomiasis or leishmaniasis",
        "ntd_on_disease")
    hiv_on_f = on_finding(
        hiv, prim["stats_b"],
        "Secondary: percent of clinical-stage HIV-1 compounds with a ChEMBL drug indication for HIV infection "
        "or AIDS",
        "hiv_on_disease")

    diff_pp = pct(prim["diff"])
    diff_lo = pct(prim["lo"])
    diff_hi = pct(prim["hi"])
    # Containment in percentage points after scaling.
    diff_lo = min(diff_lo, diff_pp)
    diff_hi = max(diff_hi, diff_pp)
    ratio = (prim["p1"] / prim["p2"]) if prim["p2"] else float("nan")
    rule_interval = bool(diff_hi < 0 and diff_hi > diff_lo)
    rule_perm = bool(p_perm < ALPHA)
    if rule_interval and rule_perm:
        decision = "supported"
    elif diff_lo > 0 and diff_hi > diff_lo:
        decision = "falsified"
    else:
        decision = "not_met"

    variants = []

    def add_variant(label, comp_a, comp_b, keyfn=None):
        if len(comp_a) == 0 or len(comp_b) == 0:
            variants.append({"label": label, "diff_pp": None, "lo_pp": None, "hi_pp": None,
                             "n_ntd": len(comp_a), "n_hiv": len(comp_b), "empty": True})
            return variants[-1]
        c = comparison(comp_a, comp_b, seed=SEED, keyfn=keyfn)
        rec = {"label": label, "diff_pp": pct(c["diff"]), "lo_pp": pct(c["lo"]), "hi_pp": pct(c["hi"]),
               "ntd_percent": pct(c["p1"]), "hiv_percent": pct(c["p2"]),
               "k_ntd": c["k1"], "n_ntd": c["n1"], "k_hiv": c["k2"], "n_hiv": c["n2"],
               "n_valid": c["n_valid"], "expanded": c["expanded"], "empty": False}
        rec["lo_pp"] = min(rec["lo_pp"], rec["diff_pp"])
        rec["hi_pp"] = max(rec["hi_pp"], rec["diff_pp"])
        variants.append(rec)
        return rec

    add_variant("primary (pchembl>=6)", ntd, hiv)

    print("sensitivities S1 S2 S4", flush=True)
    s1 = add_variant("S1 pchembl>=7", aggregate(ntd_rows, phases, pmin=P_SENS),
                     aggregate(hiv_rows, phases, pmin=P_SENS))
    s2b = add_variant("S2 binding", aggregate(ntd_rows, phases, assay_types={"B"}),
                      aggregate(hiv_rows, phases, assay_types={"B"}))
    s2f = add_variant("S2 functional", aggregate(ntd_rows, phases, assay_types={"F"}),
                      aggregate(hiv_rows, phases, assay_types={"F"}))
    dom_n, dom_n_k = dominant_document(ntd_rows)
    dom_h, dom_h_k = dominant_document(hiv_rows)
    s4 = add_variant("S4 drop dominant document",
                     aggregate(ntd_rows, phases, drop_docs={dom_n}),
                     aggregate(hiv_rows, phases, drop_docs={dom_h}))
    print("year-block and approved-compound checks", flush=True)
    s_year = add_variant("Year-block bootstrap", ntd, hiv, keyfn=year_key)
    ntd_not_approved = {c: r for c, r in ntd.items() if r["max_phase"] < 4}
    hiv_not_approved = {c: r for c, r in hiv.items() if r["max_phase"] < 4}
    s_ap = add_variant("Approved compounds removed", ntd_not_approved, hiv_not_approved)

    print("promiscuity", flush=True)
    pro_n = screen_promiscuity(ch, ntd)
    pro_h = screen_promiscuity(ch, hiv)
    s3 = add_variant("S3 frequent hitters removed", drop_ids(ntd, pro_n["flagged"]),
                     drop_ids(hiv, pro_h["flagged"]))

    print("trials", flush=True)
    tr = Trials(sleep=0.1)
    chagas = trial_arm(tr, "Chagas Disease")
    leish = trial_arm(tr, "Leishmaniasis")
    hiv_tr = trial_arm(tr, "HIV Infections")
    ntd_names = chagas["names"] | leish["names"]
    hiv_names = hiv_tr["names"]
    tri = {"chagas": {k: v for k, v in chagas.items() if k != "names"},
           "leishmaniasis": {k: v for k, v in leish.items() if k != "names"},
           "hiv": {k: v for k, v in hiv_tr.items() if k != "names"},
           "n_ntd_distinct_drug_names": len(ntd_names),
           "n_hiv_distinct_drug_names": len(hiv_names),
           "n_name_overlap_chagas_leish": len(chagas["names"] & leish["names"]),
           "n_ntd_interventional_registrations": chagas["n_interventional_registrations"] + leish["n_interventional_registrations"],
           "n_hiv_interventional_registrations": hiv_tr["n_interventional_registrations"],
           "ratio_ntd_over_hiv": (len(ntd_names) / len(hiv_names)) if hiv_names else float("nan"),
           "truncated": chagas["truncated"] or leish["truncated"] or hiv_tr["truncated"]}
    print("trials", tri["n_ntd_distinct_drug_names"], tri["n_hiv_distinct_drug_names"], flush=True)

    print("assay confidence", flush=True)
    ntd_assays = {r.get("assay_chembl_id") for r in ntd_rows if r.get("assay_chembl_id")}
    hiv_assays = {r.get("assay_chembl_id") for r in hiv_rows if r.get("assay_chembl_id")}
    conf_n = confidence_scores(ch, ntd_assays, "ntd", cap=4000)
    conf_h = confidence_scores(ch, hiv_assays, "hiv", cap=4000)

    def sens_from(what, rec, extra=""):
        if rec.get("empty"):
            text = f"One set was empty (NTD n={rec['n_ntd']}, HIV-1 n={rec['n_hiv']}), so this check did not hold."
            return {"what": what, "result": text, "holds": False}
        text, holds = fmt_diff_result(rec["ntd_percent"], rec["n_ntd"], rec["k_ntd"],
                                      rec["hiv_percent"], rec["n_hiv"], rec["k_hiv"],
                                      rec["lo_pp"], rec["hi_pp"])
        if extra:
            text = extra + " " + text
        return {"what": what, "result": text, "holds": holds}

    s3_note = (f"Screened {pro_n['n_screened']} of {pro_n['n_clinical']} clinical NTD compounds and "
               f"{pro_h['n_screened']} of {pro_h['n_clinical']} clinical HIV-1 compounds; "
               f"flagged {pro_n['n_flagged']} and {pro_h['n_flagged']} with more than {PROMISC_MIN_TARGETS} targets; "
               f"truncated lookups left unresolved {pro_n['n_unresolved_truncated']} and "
               f"{pro_h['n_unresolved_truncated']}. Flagged compounds were removed from the numerator and the "
               f"denominator. Unresolved compounds were kept.")
    removed_n = len(ntd) - s4["n_ntd"]
    removed_h = len(hiv) - s4["n_hiv"]
    s4_note = (f"Document {dom_n} has activity rows for {dom_n_k} NTD compounds; dropping those rows "
               f"removes {removed_n} NTD compounds that have no remaining row and leaves {s4['n_ntd']} "
               f"({s4['k_ntd']} clinical). Document {dom_h} has activity rows for {dom_h_k} HIV-1 compounds; "
               f"dropping those rows removes {removed_h} HIV-1 compounds and leaves {s4['n_hiv']} "
               f"({s4['k_hiv']} clinical).")
    ntd_years = len({year_key(r) for r in ntd.values()})
    hiv_years = len({year_key(r) for r in hiv.values()})
    ntd_noyear = sum(1 for r in ntd.values() if r.get("primary_year") is None)
    hiv_noyear = sum(1 for r in hiv.values() if r.get("primary_year") is None)

    def _n(n, singular, plural):
        return f"{n} {singular if n == 1 else plural}"

    year_note = (f"Resampled {ntd_years} NTD publication years and {hiv_years} HIV-1 publication years. "
                 f"{_n(ntd_noyear, 'NTD compound', 'NTD compounds')} had no document year and "
                 f"{_n(hiv_noyear, 'HIV-1 compound', 'HIV-1 compounds')} had no document year. "
                 f"Each of those groups is one cluster in its set. The point estimate matches the "
                 f"primary contrast; only the resampling unit changes.")
    n_appr_n = sum(1 for r in ntd.values() if r["max_phase"] >= 4)
    n_appr_h = sum(1 for r in hiv.values() if r["max_phase"] >= 4)
    ap_note = (f"Removed {n_appr_n} NTD compounds and {n_appr_h} HIV-1 compounds with max_phase of 4 or "
               f"higher, then recomputed clinical entry on the compounds that remain. This cut is not "
               f"part of the pre-registered decision rule.")
    ratio_tri = tri["ratio_ntd_over_hiv"]
    holds_tri = bool(ratio_tri < FAR_SMALLER) and not tri["truncated"]
    tri_text = (f"Chagas disease plus leishmaniasis: {tri['n_ntd_distinct_drug_names']} distinct drug or "
                f"biological intervention names across {tri['n_ntd_interventional_registrations']} "
                f"interventional registrations; HIV infection: {tri['n_hiv_distinct_drug_names']} names across "
                f"{tri['n_hiv_interventional_registrations']} registrations; ratio {ratio_tri:.3f}. ")
    if tri["truncated"]:
        tri_text += "Paging was truncated, so this check did not hold."
        holds_tri = False
    elif holds_tri:
        tri_text += f"The NTD name count is under the ratio cutoff of {FAR_SMALLER}."
    else:
        tri_text += (f"The NTD name count is not under the ratio cutoff of {FAR_SMALLER}, "
                     "so this check did not hold.")

    sensitivity = [
        sens_from("S1 potency threshold: pchembl >= 7", s1),
        sens_from("S2 assay mix: binding assays only (assay_type B)", s2b),
        sens_from("S2 assay mix: functional assays only (assay_type F)", s2f),
        sens_from("S3 promiscuity: frequent hitters removed", s3, extra=s3_note),
        sens_from("S4 dominant-document exclusion", s4, extra=s4_note),
        {"what": "S5 triangulation against ClinicalTrials.gov", "result": tri_text, "holds": holds_tri},
        sens_from("Additional: year-block bootstrap of the primary difference", s_year, extra=year_note),
        sens_from("Additional: compounds with max_phase 4 removed", s_ap, extra=ap_note),
    ]
    prereg_dirs = direction_counts([s1, s2b, s2f, s3, s4])
    extra_dirs = direction_counts([s_year, s_ap])
    def _nv(n, singular, plural):
        return f"{n} {singular if n == 1 else plural}"

    sensitivity_read = (
        f"Of {prereg_dirs['n']} pre-registered ChEMBL difference checks, "
        f"{_nv(prereg_dirs['below'], 'has', 'have')} an interval entirely below zero, "
        f"{_nv(prereg_dirs['above'], 'lies', 'lie')} entirely above zero, and "
        f"{_nv(prereg_dirs['includes_zero'], 'includes', 'include')} zero"
        + (f", with {_nv(prereg_dirs['degenerate'], 'degenerate interval', 'degenerate intervals')}"
           if prereg_dirs["degenerate"] else "")
        + f". Of {extra_dirs['n']} additional checks, "
        f"{_nv(extra_dirs['below'], 'lies', 'lie')} entirely below zero, "
        f"{_nv(extra_dirs['above'], 'lies', 'lie')} entirely above zero, and "
        f"{_nv(extra_dirs['includes_zero'], 'includes', 'include')} zero"
        + (f", with {_nv(extra_dirs['degenerate'], 'degenerate interval', 'degenerate intervals')}"
           if extra_dirs["degenerate"] else "")
        + ". An interval entirely below zero is the only result counted as support for the "
        "pre-registered hypothesis."
    )
    n_fail = sum(1 for s in sensitivity if s["holds"] is False)
    if decision == "supported" and n_fail == 0 and spot["n_contradicting"] == 0:
        confidence = 0.6
    elif decision == "supported" and n_fail * 2 <= len(sensitivity) and spot["n_contradicting"] == 0:
        confidence = 0.52
    elif decision == "falsified" and n_fail * 2 <= len(sensitivity):
        confidence = 0.55
    elif decision == "supported":
        confidence = 0.4
    elif decision == "falsified":
        confidence = 0.42
    else:
        confidence = 0.38
    if spot["n_contradicting"]:
        confidence = min(confidence, 0.35)

    def _includes_zero(rec):
        if rec.get("empty") or rec.get("lo_pp") is None:
            return False
        return rec["hi_pp"] > rec["lo_pp"] and rec["lo_pp"] <= 0 <= rec["hi_pp"]

    # Year dependence and approved-drug composition are the two ways the document-level
    # falsification can be an artefact. If either additional interval includes zero, cap confidence.
    if _includes_zero(s_year) or _includes_zero(s_ap):
        confidence = min(confidence, 0.36)

    status_out = "completed" if decision in ("supported", "falsified") else "inconclusive"
    # A supported primary whose own sensitivities mostly fail is not a stable completed claim.
    if decision == "supported" and n_fail * 2 > len(sensitivity):
        status_out = "inconclusive"

    both = sorted(set(ntd) & set(hiv))
    mix = {"ntd": assay_mix(ntd), "hiv": assay_mix(hiv)}
    clus = {"ntd": size_summary(prim["stats_a"]), "hiv": size_summary(prim["stats_b"])}
    clus["ntd"]["max_share_percent"] = pct(clus["ntd"]["max_share"] or 0)
    clus["hiv"]["max_share_percent"] = pct(clus["hiv"]["max_share"] or 0)
    ntd_no = sum(1 for r in ntd.values() if r["primary_doc"] == "NO_DOC")
    hiv_no = sum(1 for r in hiv.values() if r["primary_doc"] == "NO_DOC")
    ntd_half = sum(1 for r in ntd.values() if 0.5 <= r["max_phase"] < 1)
    hiv_half = sum(1 for r in hiv.values() if 0.5 <= r["max_phase"] < 1)

    ind_block = {
        "ntd": overlap_stats(ntd, ntd_on),
        "hiv": overlap_stats(hiv, hiv_on),
        "n_ntd_indication_rows": len(ntd_ind_recs),
        "n_hiv_indication_rows": len(hiv_ind_recs),
        "n_african_only_ids": len(ntd_african),
        "n_ntd_indication_ids_on_disease": len(ntd_on),
        "n_hiv_indication_ids_on_disease": len(hiv_on),
        "n_hiv_indication_ids_other": len(hiv_other - hiv_on),
        "query_meta_ntd": ntd_ind_meta,
        "query_meta_hiv": hiv_ind_meta,
    }
    # yields
    ntd_yield = 100.0 * ind_block["ntd"]["n_on_disease"] / len(ntd) if ntd else float("nan")
    hiv_yield = 100.0 * ind_block["hiv"]["n_on_disease"] / len(hiv) if hiv else float("nan")
    on_disease_findings = {
        "ntd_of_clinical_percent": ntd_on_f["value"],
        "ntd_of_clinical_lo": ntd_on_f["ci_low"],
        "ntd_of_clinical_hi": ntd_on_f["ci_high"],
        "hiv_of_clinical_percent": hiv_on_f["value"],
        "hiv_of_clinical_lo": hiv_on_f["ci_low"],
        "hiv_of_clinical_hi": hiv_on_f["ci_high"],
        "ntd_yield_percent": ntd_yield,
        "hiv_yield_percent": hiv_yield,
    }

    primary_block = {
        "diff": prim["diff"], "diff_pp": diff_pp, "diff_lo": prim["lo"], "diff_hi": prim["hi"],
        "diff_lo_pp": diff_lo, "diff_hi_pp": diff_hi,
        "ntd_percent": pct(prim["p1"]), "hiv_percent": pct(prim["p2"]),
        "ntd_k": prim["k1"], "ntd_n": prim["n1"], "hiv_k": prim["k2"], "hiv_n": prim["n2"],
        "ratio": ratio, "permutation_p": p_perm, "permutation_hits": perm_hits,
        "permutation_p_high": p_perm_high, "permutation_hits_high": perm_hits_high,
        "n_boot_valid": prim["n_valid"], "ci_expanded": prim["expanded"],
        "n_intervals_expanded": int(bool(prim["expanded"])),
        "rule_interval_below_zero": rule_interval, "rule_permutation": rule_perm,
    }

    limitations = [
        "ChEMBL max_phase is the highest phase a compound reached for any indication, not for Chagas disease or leishmaniasis. The NTD clinical-entry proportion is an upper bound on disease-specific progress, and the primary comparison is biased toward no difference. The indication-matched secondary quantity is the check on that bias.",
        "Counts are counts of curated ChEMBL records. The database holds published activity, so negative results are largely missing, and the NTD and HIV-1 corpora were built by different communities. This is not a causal estimate of development funding.",
        "Compounds were not filtered on target confidence_score. A score of 1 means the assay was never assigned to a molecular target, which is the correct code for a whole-organism phenotypic screen, not a mark of bad data. Applying a score of at least 8 would have deleted that phenotypic corpus.",
        f"The complement assumption (absence from the clinical-phase molecule list means preclinical) was spot-checked on {spot['n_checked']} compounds and contradicted for {spot['n_contradicting']}. Phase was copied from salts onto parent ids, but a clinical compound whose phase lives on an unlinked id would still be counted as preclinical.",
        f"The frequent-hitter screen covered at most {PROMISC_CAP} clinical-stage compounds per set, in ChEMBL-id order, and removed flagged compounds from both the numerator and the denominator. Preclinical frequent hitters stayed in the denominator. Truncated target lists were not treated as clean.",
        f"{len(both)} parent compounds are in both sets and are counted in both proportions, so the sets are not independent. The document bootstrap resamples the sets separately and does not model that overlap.",
        "ClinicalTrials.gov intervention names are free text. Distinct-name counts over-count one drug written two ways and miss trials that exist only in ReBEC or WHO ICTRP. Registration counts are counts of registrations.",
        "A phenotypic screen of an existing drug library marks approved medicines as NTD-active and inflates max_phase. That is a property of the published corpus, not evidence that those medicines were developed for the parasite.",
    ]
    if prereg_dirs["below"] == 0:
        limitations.append(
            "Support for a lower NTD clinical-entry rate did not hold in any pre-registered ChEMBL difference check. "
            "The sensitivity section counts how many of those intervals lie above zero and how many include zero.")
    if _includes_zero(s_ap):
        limitations.append(
            "After compounds at max_phase 4 are removed, the difference in clinical-entry proportion has an interval that includes zero. The falsifying primary result is then not evidence that non-approved compounds active on these parasites reach the clinic more often than non-approved HIV-1 compounds.")
    if ntd_noyear or hiv_noyear:
        limitations.append(
            f"{_n(ntd_noyear, 'NTD compound', 'NTD compounds')} and {_n(hiv_noyear, 'HIV-1 compound', 'HIV-1 compounds')} have no document year, so the year-block bootstrap places each of those groups in a single cluster.")
    elif n_fail * 2 > len(sensitivity):
        limitations.append(
            "A majority of the sensitivity analyses did not hold as support for a lower NTD rate.")
    if decision == "not_met":
        limitations.append(
            "The primary interval includes zero or the permutation threshold was not met, so no directional claim is made.")
    if status_out == "inconclusive" and decision == "supported":
        limitations.append(
            "The primary interval excluded zero, but the result is not robust across the pre-registered sensitivities, so the status is inconclusive.")

    # Literature stance uses no fresh numbers beyond those already stored.
    if decision == "supported" and status_out == "completed":
        stance = ("The papers argue that antiparasitic starting points exist and that clinical translation is the scarce step. "
                  "On the pre-registered any-indication endpoint this comparison agrees: the NTD clinical-entry proportion is lower than the HIV-1 proportion.")
    elif decision == "falsified":
        stance = ("The papers argue that clinical translation is the scarce step. On the pre-registered any-indication endpoint this comparison conflicts with a simple reading of that claim, because the NTD clinical-entry proportion is not lower. "
                  "The indication-matched secondary quantity is the relevant description of development for the disease itself.")
    else:
        stance = ("The papers argue that clinical translation is the scarce step. This comparison does not resolve that claim: the pre-registered rule was not met.")

    works = search_works(RELATED_QUERY, per_page=6)
    related = []
    for w in works:
        doi = w.get("doi")
        if not doi or not w.get("title"):
            continue
        related.append({"doi": doi, "title": w["title"], "year": w.get("year"),
                        "authors": [a for a in (w.get("authors") or []) if a][:4],
                        "relevance": RELEVANCE.get(doi, "Peer-reviewed work on neglected-disease drug pipelines.")})
    cites = verify_citations(related)

    # Figures
    import matplotlib.pyplot as plt
    figs = []
    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    x = np.arange(len(BUCKETS))
    w = 0.38
    for i, (dist, lab, col) in enumerate((
            (dist_n, f"T. cruzi / Leishmania (n={len(ntd)})", plot.SERIES[0]),
            (dist_h, f"HIV-1 (n={len(hiv)})", plot.SERIES[1]))):
        vals = [d["percent"] for d in dist]
        yerr = np.array([[max(0.0, d["percent"] - d["ci_low"]) for d in dist],
                         [max(0.0, d["ci_high"] - d["percent"]) for d in dist]])
        ax.bar(x + (i - 0.5) * w, vals, w, color=col, label=lab)
        ax.errorbar(x + (i - 0.5) * w, vals, yerr=yerr, fmt="none", ecolor=plot.INK2,
                    elinewidth=1, capsize=2)
    ax.set_yscale("symlog", linthresh=0.2)
    ax.set_xticks(x)
    ax.set_xticklabels(BUCKETS, fontsize=8)
    ax.set_ylabel("Percent of parent compounds (symlog)")
    ax.set_xlabel("Highest ChEMBL phase")
    ax.set_title("Phase reached by potent compounds")
    ax.legend(fontsize=8, loc="upper right")
    cap1 = (f"Percent of distinct parent compounds in each max_phase bucket, with document-cluster "
            f"bootstrap 95% intervals. NTD n={len(ntd)}, HIV-1 n={len(hiv)}. The axis is symlog so the "
            f"clinical tail is visible beside the preclinical majority.")
    figs.append(("figures/fig1_phase_distribution.png", cap1))
    plot.save(fig, out / figs[-1][0])

    fig, ax = plt.subplots(figsize=(8.2, 5.4))
    forest = [v for v in variants if not v.get("empty") and v.get("diff_pp") is not None]
    forest = list(reversed(forest))
    ax.axvline(0, color=plot.MUTED, lw=1, ls="--")
    for i, v in enumerate(forest):
        col = plot.SERIES[0] if str(v["label"]).startswith("primary") else plot.SERIES[2]
        ax.plot([v["lo_pp"], v["hi_pp"]], [i, i], color=col, lw=2)
        ax.plot(v["diff_pp"], i, "o", color=col)
    ax.set_yticks(range(len(forest)))
    ax.set_yticklabels([v["label"] for v in forest], fontsize=8)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("NTD minus HIV-1 clinical-entry share (percentage points)")
    ax.set_title("Clinical-entry difference")
    cap2 = ("Bootstrap intervals for the difference in clinical-entry proportion. "
            "Every row resamples documents except the year-block row, which resamples calendar years. "
            "The dashed line is zero difference. A negative value means the NTD share is lower.")
    figs.append(("figures/fig2_difference_forest.png", cap2))
    plot.save(fig, out / figs[-1][0])

    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    labels = ["T. cruzi / Leishmania", "HIV-1"]
    matched = [10 * on_disease_findings["ntd_yield_percent"], 10 * on_disease_findings["hiv_yield_percent"]]
    # per 1,000 compounds = percent * 10
    totals = [10 * primary_block["ntd_percent"], 10 * primary_block["hiv_percent"]]
    other = [max(0.0, t - m) for t, m in zip(totals, matched)]
    ax.bar(labels, matched, color=plot.SERIES[0], label="Indication for this disease")
    ax.bar(labels, other, bottom=matched, color=plot.SEQ[2], label="Clinical for another indication")
    # Wilson-or-cluster CI on the clinical-entry percent, scaled per 1,000 (x10).
    ntd_lo = 10 * ntd_clin_f["ci_low"]
    ntd_hi = 10 * ntd_clin_f["ci_high"]
    hiv_lo = 10 * hiv_clin_f["ci_low"]
    hiv_hi = 10 * hiv_clin_f["ci_high"]
    yerr = np.array([[totals[0] - ntd_lo, totals[1] - hiv_lo],
                     [ntd_hi - totals[0], hiv_hi - totals[1]]])
    yerr = np.clip(yerr, 0, None)
    ax.errorbar(labels, totals, yerr=yerr, fmt="none", ecolor=plot.INK2, elinewidth=1, capsize=3)
    ax.set_ylabel("Compounds per 1,000 potent parents (normalised)")
    ax.set_title("Clinical-stage compounds per 1,000")
    ax.legend(fontsize=8)
    ax.set_ylim(0, max(ntd_hi, hiv_hi, max(totals)) * 1.25)
    cap3 = ("Clinical-stage compounds per 1,000 distinct potent parents, split by whether a ChEMBL "
            "drug_indication record names the disease class. Error bars are the 95% interval on the "
            "total clinical-stage rate, scaled per 1,000.")
    figs.append(("figures/fig3_on_disease.png", cap3))
    plot.save(fig, out / figs[-1][0])

    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    labs = ["Chagas + leishmaniasis", "HIV infection"]
    vals = [tri["n_ntd_distinct_drug_names"], tri["n_hiv_distinct_drug_names"]]
    ax.bar(labs, vals, color=[plot.SERIES[0], plot.SERIES[1]], width=0.55)
    for i, v in enumerate(vals):
        ax.annotate(str(v), (i, v), textcoords="offset points", xytext=(0, 4), ha="center", fontsize=9,
                    color=plot.INK)
    ax.set_ylabel("Distinct drug or biological names")
    ax.set_title("Registered intervention names")
    cap4 = ("Distinct free-text drug or biological intervention names in ClinicalTrials.gov interventional "
            "registrations. This is a census of one registry, so no sampling interval is drawn. Names are "
            "not ingredient-resolved.")
    figs.append(("figures/fig4_trials_triangulation.png", cap4))
    plot.save(fig, out / figs[-1][0])

    diff_finding = {
        "id": "difference",
        "claim": ("Difference in the clinical-entry proportion (max_phase at least 1, any indication) "
                  "between distinct parent compounds with potent reported activity against Trypanosoma cruzi "
                  "or Leishmania and compounds with potent reported activity against Human immunodeficiency "
                  "virus 1, NTD minus HIV-1"),
        "value": diff_pp, "unit": "percentage points", "ci": ci_str(diff_lo, diff_hi),
        "ci_low": diff_lo, "ci_high": diff_hi, "n": prim["n1"] + prim["n2"],
        "method": (f"document-cluster percentile bootstrap, {N_BOOT} resamples, seed {SEED}; "
                   f"one-sided lower-tail document permutation probability {p_perm:.4f} and "
                   f"descriptive upper-tail probability {p_perm_high:.4f} from {N_PERM} permutations"),
        "effect_size": f"ratio of proportions {ratio:.3f}",
        "n_clusters_ntd": clus["ntd"]["n_clusters"],
        "n_clusters_hiv": clus["hiv"]["n_clusters"],
        "permutation_p": p_perm,
        "permutation_p_high": p_perm_high,
    }

    cohort = {
        "ntd_compounds": len(ntd), "hiv_compounds": len(hiv),
        "ntd_activities": len(ntd_rows), "hiv_activities": len(hiv_rows),
        "ntd_clusters": clus["ntd"]["n_clusters"], "hiv_clusters": clus["hiv"]["n_clusters"],
        "n_in_both": len(both), "ntd_no_doc": ntd_no, "hiv_no_doc": hiv_no,
        "ntd_phase_0_5": ntd_half, "hiv_phase_0_5": hiv_half,
        "ntd_clinical": prim["k1"], "hiv_clinical": prim["k2"],
    }

    result = {
        "slug": "ntd-pipeline-attrition",
        "question": ("For compounds with reported activity at pchembl >= 6 against Trypanosoma cruzi or "
                     "Leishmania spp. in ChEMBL, what is the distribution across max_phase, and how does "
                     "that attrition profile compare with Human immunodeficiency virus 1?"),
        "status": status_out,
        "decision": decision,
        "hypothesis": prereg["hypothesis"],
        "key_findings": [diff_finding, ntd_clin_f, hiv_clin_f, ntd_appr_f, hiv_appr_f, ntd_on_f, hiv_on_f],
        "data": {
            "sources": [
                {"name": "ChEMBL activities, Trypanosoma cruzi and Leishmania spp.",
                 "query": "activity.json target_organism for each resolved organism string, pchembl_value__isnull=false, pchembl_value__gte=6",
                 "n_records": len(ntd_rows), "retrieved_at": retrieved},
                {"name": "ChEMBL activities, Human immunodeficiency virus 1",
                 "query": "activity.json target_organism for each resolved HIV-1 organism string, pchembl_value__isnull=false, pchembl_value__gte=6",
                 "n_records": len(hiv_rows), "retrieved_at": retrieved},
                {"name": "ChEMBL molecules with a clinical max_phase",
                 "query": "molecule.json max_phase in {0.5, 1, 2, 3, 4}",
                 "n_records": phase_meta["n_ids"], "retrieved_at": retrieved},
                {"name": "ChEMBL drug indications",
                 "query": "drug_indication.json mesh_heading__icontains and efo_term__icontains for chagas, trypanosom, leishman, hiv, immunodeficiency",
                 "n_records": len(ntd_ind_recs) + len(hiv_ind_recs), "retrieved_at": retrieved},
                {"name": "ClinicalTrials.gov interventional studies",
                 "query": "studies?query.cond in {Chagas Disease, Leishmaniasis, HIV Infections}&filter.advanced=AREA[StudyType]INTERVENTIONAL",
                 "n_records": tri["n_ntd_interventional_registrations"] + tri["n_hiv_interventional_registrations"],
                 "retrieved_at": retrieved},
            ],
            "n_records_analysed": len(ntd) + len(hiv),
            "datasets": [
                {"key": "chembl", "title": f"ChEMBL {chembl_version}",
                 "version": chembl_version, "release_date": chembl_date,
                 "url": "https://www.ebi.ac.uk/chembl/api/data",
                 "doi_display": chembl_version,
                 "n_records": len(ntd_rows) + len(hiv_rows)},
                {"key": "clinicaltrials", "title": "ClinicalTrials.gov API v2",
                 "version": "v2", "url": "https://clinicaltrials.gov/api/v2",
                 "doi_display": "v2",
                 "n_records": tri["n_ntd_interventional_registrations"] + tri["n_hiv_interventional_registrations"]},
                {"key": "openalex", "title": "OpenAlex works",
                 "version": "api", "url": "https://api.openalex.org",
                 "doi_display": "openalex",
                 "n_records": len(related)},
            ],
            "provenance": {"chembl": ch.provenance(), "chembl_version": chembl_version,
                           "chembl_release_date": chembl_date},
        },
        "sensitivity": sensitivity,
        "sensitivity_read": sensitivity_read,
        "sensitivity_directions": {"preregistered_chembl": prereg_dirs, "additional": extra_dirs},
        "additional_flags": {
            "year_block_includes_zero": _includes_zero(s_year),
            "approved_removed_includes_zero": _includes_zero(s_ap),
        },
        "limitations": limitations,
        "confidence": confidence,
        "figures": [{"file": f, "caption": c} for f, c in figs],
        "countries": ["AR", "BO", "BR", "CL", "CO", "CR", "EC", "GT", "GY", "HN", "MX", "NI", "PA",
                      "PE", "PY", "SR", "SV", "UY", "VE"],
        "related_work": related,
        "capability_gaps": [
            "No public WHO ICTRP or ReBEC API, so the trial triangulation counts ClinicalTrials.gov registrations only."
        ],
        "preregistered": True,
        "exploratory": False,
        "prereg_deviations": [
            "S1 filters the complete pchembl>=6 activity table at pchembl>=7 instead of issuing a second download. The subset is the same.",
            "Frequent-hitter counts use distinct targets at pchembl>=6 on parent_molecule_chembl_id, the same definition as ChEMBL.promiscuity, with a restricted field list.",
            "Indication rows that mention only African trypanosomiasis were excluded from the on-disease set so the secondary endpoint stays on Chagas disease, American trypanosomiasis and leishmaniasis.",
            "The hypothesis sentence treats an interval that includes zero as falsifying, while the decision rule calls that case inconclusive. The analysis follows the decision rule.",
            "A year-block bootstrap and a cut that removes compounds with max_phase of 4 or higher are reported as additional sensitivities and are not part of the pre-registered decision.",
            "The upper-tail document-permutation probability is reported beside the pre-registered lower-tail probability and is not used in the decision rule.",
        ],
        "parameters": {"pchembl_min": P_MIN, "pchembl_sensitivity": P_SENS, "seed": SEED,
                       "n_boot": N_BOOT, "n_perm": N_PERM, "alpha": ALPHA, "ci_level": CI_LEVEL,
                       "promiscuity_cap": PROMISC_CAP, "promiscuity_min_targets": PROMISC_MIN_TARGETS,
                       "far_smaller_ratio": FAR_SMALLER, "percentile_low": 2.5, "percentile_high": 97.5},
        "identifier_resolution": {"trypanosoma_cruzi": {k: v for k, v in tc.items() if k != "organisms"},
                                  "leishmania": {k: v for k, v in le.items() if k != "organisms"},
                                  "hiv": {k: v for k, v in hv.items() if k != "organisms"},
                                  "n_organisms_ntd": tc["n_organism_strings"] + le["n_organism_strings"],
                                  "n_organisms_hiv": hv["n_organism_strings"],
                                  "n_targets_ntd": tc["n_targets"] + le["n_targets"],
                                  "n_targets_hiv": hv["n_targets"],
                                  "n_search_dropped": tc["n_dropped_other_organism"] + le["n_dropped_other_organism"] + hv["n_dropped_other_organism"]},
        "organism_activity": organism_activity,
        "phase_map": phase_meta,
        "phase_spotcheck": spot,
        "known_drugs": drugs,
        "phase_distribution": {"ntd": dist_n, "hiv": dist_h},
        "primary": primary_block,
        "indications": ind_block,
        "on_disease_findings": on_disease_findings,
        "promiscuity": {"ntd": {k: v for k, v in pro_n.items() if k != "flagged"},
                        "hiv": {k: v for k, v in pro_h.items() if k != "flagged"},
                        "ntd_flagged_ids": pro_n["flagged"], "hiv_flagged_ids": pro_h["flagged"]},
        "triangulation": tri,
        "assay_mix": mix,
        "clusters": clus,
        "confidence_summary": {"ntd": conf_n, "hiv": conf_h},
        "variants": [{k: v for k, v in var.items() if k not in ("stats_a", "stats_b")} for var in variants],
        "cohort": cohort,
        "chembl_version": chembl_version,
        "chembl_release_date": chembl_date,
        "literature_stance": stance,
        "citations": cites,
        "n_unmapped_identifiers": spot["n_contradicting"],
        "capsule": capsule(prereg_path=str(Path(__file__).resolve().parent / "prereg.json"),
                           extra={"chembl_api": "data", "chembl_db_version": chembl_version,
                                  "clinicaltrials_api": "v2", "seed": SEED,
                                  "n_boot": N_BOOT, "n_perm": N_PERM}),
        "runtime_s": None,
        "model": "grok-4.7",
    }
    result["runtime_s"] = round(time.time() - t0, 1)
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    brief = render_brief(result)
    (out / "brief.md").write_text(brief)
    # validate_result looks for prereg.json beside result.json. A replication --out directory
    # does not contain it unless it is copied from the brief directory. The source file is not edited.
    prereg_src = Path(__file__).resolve().parent / "prereg.json"
    prereg_dst = out / "prereg.json"
    if prereg_src.exists() and prereg_src.resolve() != prereg_dst.resolve():
        shutil.copy2(prereg_src, prereg_dst)
    errs = validate_result(out / "result.json")
    print("VALIDATOR:", "OK" if not errs else "\n".join(errs))
    print("decision", decision, "status", status_out, "confidence", confidence)
    print("citations", cites.get("n_verified"), "/", cites.get("n"), "unverified", cites.get("unverified"),
          "unchecked", cites.get("n_unchecked"))
    print("runtime_s", result["runtime_s"])
    if errs:
        sys.exit(1)


if __name__ == "__main__":
    main()
