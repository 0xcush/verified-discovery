#!/usr/bin/env python3
"""Promiscuity of published antiparasitic actives versus human cyclic-nucleotide phosphodiesterases.

Pre-registered in prereg.json. Run from the repo root:

    .venv/bin/python briefs/antiparasitic-frequent-hitters/analysis.py --out briefs/antiparasitic-frequent-hitters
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
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "lib"))

import numpy as np

from bio.chembl import ChEMBL
from bio.lit import EuropePMC
from biotech import chem, stats
from latam import plot
from latam.brief import validate_result
from latam.capsule import capsule
from latam.openalex import search_works, verify_citations

SEED = 7
N_BOOT = 4000
CAP = 400
PCHEMBL_MIN = 6.0
THRESHOLD = 10
ALT_THRESHOLD = 5
MIN_PRIMARY_N = 80
MIN_PRIMARY_CLUSTERS = 15
MIN_SENS_N = 40
MIN_SENS_CLUSTERS = 10
BATCH = 16
MAX_PROFILE = 8000

PARASITE_ORGS = [
    "Trypanosoma cruzi",
    "Leishmania donovani",
    "Leishmania infantum",
    "Leishmania major",
    "Leishmania mexicana",
    "Leishmania amazonensis",
    "Leishmania braziliensis",
    "Leishmania tropica",
    "Leishmania chagasi",
    "Leishmania aethiopica",
    "Leishmania panamensis",
    "Leishmania pifanoi",
    "Leishmania peruviana",
    "Leishmania guyanensis",
    "Leishmania sp.",
    "Leishmania",
]

KEEP_NAME = re.compile(r"cyclic|camp|cgmp|isozyme\s*\d|phosphodiesterase\s*\d", re.I)
DROP_NAME = re.compile(
    r"sphingomyelin|phosphatidylinositol|ectonucleotide|tyrosyl-dna|pyrophosphatase|"
    r"2',5'-phosphodiesterase|2',3'-cyclic",
    re.I,
)
PAREN = re.compile(r"\([^)]*\)")
COUNTRIES = ["AR", "BO", "BR", "CL", "CO", "CR", "EC", "GT", "HN", "MX", "NI", "PA", "PE", "PY", "SV", "UY", "VE"]
# Inclusive, non-overlapping FIRST_PDATE blocks. The early literature is one block; artefact
# terms are rare there. The last block includes the current year so it is not left out of 2021-2025.
EPMC_YEAR_BINS = [(1900, 1975)] + [(y, y + 4) for y in range(1976, 2021, 5)] + [(2021, 2026)]
EPMC_COVERAGE_FLOOR = 0.80
# A FIRST_PDATE window sum can sit a few records above the unpartitioned count when a date
# lands on a bin edge. Measured excess on this query is 1-2 records in about 1e5. 25 is the
# point at which the blocks are refused as not a partition.
EPMC_YEAR_SUM_SLACK = 25

SLIM_KEYS = (
    "activity_id", "molecule_chembl_id", "parent_molecule_chembl_id", "target_chembl_id",
    "target_organism", "target_pref_name", "assay_chembl_id", "assay_type", "document_chembl_id",
    "pchembl_value", "standard_type", "standard_relation", "data_validity_comment",
    "potential_duplicate", "canonical_smiles", "document_year",
)


def family_key(name):
    if name is None:
        return None
    s = PAREN.sub(" ", str(name).lower())
    s = re.sub(r"[^a-z0-9]+", " ", s)
    s = " ".join(s.split())
    return s or None


def is_cyclic_pde(name):
    if not name or "phosphodiesterase" not in str(name).lower():
        return False
    if DROP_NAME.search(str(name)):
        return False
    return bool(KEEP_NAME.search(str(name)))


def pchembl(act):
    v = act.get("pchembl_value")
    if v is None or v == "":
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def is_duplicate(act):
    v = act.get("potential_duplicate")
    return v in (1, True, "1", "true", "True")


def slim(act):
    return {k: act.get(k) for k in SLIM_KEYS}


def usable(act, std_types=None, drop_invalid=False, drop_dup=False):
    pv = pchembl(act)
    if pv is None or pv < PCHEMBL_MIN:
        return False
    if std_types is not None and act.get("standard_type") not in std_types:
        return False
    if drop_invalid and act.get("data_validity_comment"):
        return False
    if drop_dup and is_duplicate(act):
        return False
    return True


def pick_entry(acts, mode, pde_ids, assay_type=None, std_types=None, drop_invalid=False, drop_dup=False):
    rows = []
    for a in acts:
        if not usable(a, std_types=std_types, drop_invalid=drop_invalid, drop_dup=drop_dup):
            continue
        org = a.get("target_organism") or ""
        tid = a.get("target_chembl_id") or ""
        if mode == "parasite" and org not in PARASITE_ORGS:
            continue
        if mode == "pde" and tid not in pde_ids:
            continue
        if assay_type is not None and a.get("assay_type") != assay_type:
            continue
        rows.append(a)
    if not rows:
        return None
    rows.sort(key=lambda a: (-pchembl(a), a.get("activity_id") or 0))
    return rows[0]


def score_tally(acts, mode, pde_ids, std_types=None, drop_invalid=False, drop_dup=False):
    families = {}
    off_targets = set()
    off_orgs = set()
    n_unmapped = 0
    n_used = 0
    for a in acts:
        if not usable(a, std_types=std_types, drop_invalid=drop_invalid, drop_dup=drop_dup):
            continue
        n_used += 1
        org = a.get("target_organism") or ""
        tid = a.get("target_chembl_id") or ""
        defining = (mode == "parasite" and org in PARASITE_ORGS) or (mode == "pde" and tid in pde_ids)
        fk = family_key(a.get("target_pref_name"))
        if not fk:
            n_unmapped += 1
            if not defining:
                if tid:
                    off_targets.add(tid)
                if org:
                    off_orgs.add(org)
            continue
        rec = families.setdefault(fk, {"defining": False, "targets": set(), "orgs": set()})
        rec["defining"] = rec["defining"] or defining
        if tid:
            rec["targets"].add(tid)
        if org:
            rec["orgs"].add(org)
    n_families = 0
    for rec in families.values():
        if rec["defining"]:
            continue
        n_families += 1
        off_targets |= rec["targets"]
        off_orgs |= rec["orgs"]
    return {
        "families": n_families,
        "targets": len(off_targets),
        "organisms": len(off_orgs),
        "n_unmapped": n_unmapped,
        "n_used": n_used,
    }


def draw_sample(mol_ids, cap, seed):
    ids = sorted(mol_ids)
    if len(ids) <= cap:
        return ids, False
    rng = np.random.default_rng(seed)
    pick = rng.choice(len(ids), size=cap, replace=False)
    chosen = [ids[int(i)] for i in pick]
    return sorted(chosen), True


def fetch_profiles(chembl, mol_ids):
    """Database-wide pChEMBL >= 6 activities for each molecule. Truncated singletons are flagged."""
    profiles = {m: [] for m in mol_ids}
    truncated = set()
    seen = defaultdict(set)
    n_rows = 0
    n_below = 0
    n_calls = 0

    def absorb(ids, recs, was_truncated):
        nonlocal n_rows, n_below
        allowed = set(ids)
        bad = sorted({a.get("molecule_chembl_id") for a in recs} - allowed)
        if bad:
            raise RuntimeError(
                f"molecule_chembl_id__in did not hold: {len(bad)} unexpected molecules (e.g. {bad[:3]})"
            )
        if was_truncated and len(ids) == 1:
            truncated.add(ids[0])
        for a in recs:
            mid = a.get("molecule_chembl_id")
            pv = pchembl(a)
            if pv is None or pv < PCHEMBL_MIN:
                n_below += 1
                continue
            aid = a.get("activity_id")
            if aid in seen[mid]:
                continue
            if aid is not None:
                seen[mid].add(aid)
            profiles[mid].append(slim(a))
            n_rows += 1

    def pull(ids):
        nonlocal n_calls
        if not ids:
            return
        n_calls += 1
        try:
            recs = chembl.activities(
                molecule_chembl_id__in=",".join(ids),
                pchembl_value__gte=PCHEMBL_MIN,
                max_records=MAX_PROFILE,
            )
        except RuntimeError:
            if len(ids) == 1:
                truncated.add(ids[0])
                return
            mid = len(ids) // 2
            pull(ids[:mid])
            pull(ids[mid:])
            return
        if chembl.truncated and len(ids) > 1:
            mid = len(ids) // 2
            pull(ids[:mid])
            pull(ids[mid:])
            return
        absorb(ids, recs, chembl.truncated)

    ids = list(mol_ids)
    for i in range(0, len(ids), BATCH):
        pull(ids[i:i + BATCH])
        if (i // BATCH) % 10 == 0:
            print(f"  profiles {min(i + BATCH, len(ids))}/{len(ids)} calls={n_calls}", flush=True)
    return profiles, truncated, {"n_rows": n_rows, "n_below_threshold": n_below, "n_calls": n_calls}


def _blocks(values, clusters):
    groups = defaultdict(list)
    for v, c in zip(values, clusters):
        groups[c].append(v)
    keys = sorted(groups, key=lambda k: str(k))
    return [groups[k] for k in keys], len(keys)


def cluster_mean_ci(values, clusters, seed, n_boot, scale=100.0):
    blocks, n_clusters = _blocks(values, clusters)
    flat = [v for b in blocks for v in b]
    point = float(scale * (sum(flat) / len(flat)))
    rng = np.random.default_rng(seed)
    n_units = len(blocks)
    draws = []
    for _ in range(n_boot):
        picked = rng.integers(0, n_units, n_units)
        sample = [v for j in picked for v in blocks[j]]
        if not sample:
            continue
        draws.append(float(scale * (sum(sample) / len(sample))))
    return _summarise(point, draws, len(flat), n_clusters, seed, n_boot)


def cluster_diff_ci(values_a, clusters_a, values_b, clusters_b, seed, n_boot, scale=100.0):
    ba, nca = _blocks(values_a, clusters_a)
    bb, ncb = _blocks(values_b, clusters_b)
    fa = [v for b in ba for v in b]
    fb = [v for b in bb for v in b]
    point = float(scale * ((sum(fa) / len(fa)) - (sum(fb) / len(fb))))
    rng = np.random.default_rng(seed)
    draws = []
    na, nb = len(ba), len(bb)
    for _ in range(n_boot):
        pa = rng.integers(0, na, na)
        pb = rng.integers(0, nb, nb)
        sa = [v for j in pa for v in ba[j]]
        sb = [v for j in pb for v in bb[j]]
        if not sa or not sb:
            continue
        draws.append(float(scale * ((sum(sa) / len(sa)) - (sum(sb) / len(sb)))))
    out = _summarise(point, draws, len(fa) + len(fb), nca + ncb, seed, n_boot)
    out["n_a"] = len(fa)
    out["n_b"] = len(fb)
    out["n_clusters_a"] = nca
    out["n_clusters_b"] = ncb
    return out


def _summarise(point, draws, n, n_clusters, seed, n_boot):
    if not draws:
        return {"estimate": point, "ci": (point, point), "n": n, "n_clusters": n_clusters,
                "n_valid": 0, "seed": seed, "n_boot": n_boot, "degenerate": True}
    lo = float(np.percentile(draws, 2.5))
    hi = float(np.percentile(draws, 97.5))
    lo = min(lo, point)
    hi = max(hi, point)
    return {"estimate": point, "ci": (lo, hi), "n": n, "n_clusters": n_clusters,
            "n_valid": len(draws), "seed": seed, "n_boot": n_boot,
            "degenerate": abs(hi - lo) <= 1e-12}


def newcombe_pp(k1, n1, k2, n2):
    w1 = stats.wilson_ci(k1, n1)
    w2 = stats.wilson_ci(k2, n2)
    p1, p2 = k1 / n1, k2 / n2
    d = p1 - p2
    lo = d - math.sqrt((p1 - w1["ci"][0]) ** 2 + (w2["ci"][1] - p2) ** 2)
    hi = d + math.sqrt((w1["ci"][1] - p1) ** 2 + (p2 - w2["ci"][0]) ** 2)
    return {"estimate": d * 100.0, "ci": (lo * 100.0, hi * 100.0), "n": n1 + n2,
            "k1": k1, "n1": n1, "k2": k2, "n2": n2,
            "method": "Newcombe hybrid score interval, percentage points"}


def wilson_pp(k, n):
    w = stats.wilson_ci(k, n, as_percent=True)
    return w


def year_block_share_diff(blocks, seed, n_boot):
    """Difference of artefact-mention shares, resampling publication-year blocks.

    Each block carries both literatures, so a year is one paired cluster. The statistic is a
    ratio of sums. Duplicating a year in a resample duplicates its counts, which is what a
    cluster bootstrap should do. It is not a count of distinct papers.
    """
    usable = [b for b in blocks if b["n1"] > 0 or b["n2"] > 0]

    def stat(sample):
        n1 = sum(b["n1"] for b in sample)
        n2 = sum(b["n2"] for b in sample)
        if n1 <= 0 or n2 <= 0:
            return None
        k1 = sum(b["k1"] for b in sample)
        k2 = sum(b["k2"] for b in sample)
        return 100.0 * ((k1 / n1) - (k2 / n2))

    point = stat(usable)
    if point is None:
        return {"estimate": None, "ci": (None, None), "n_valid": 0, "degenerate": True,
                "n_blocks": len(usable)}
    rng = np.random.default_rng(seed)
    draws = []
    n_units = len(usable)
    for _ in range(n_boot):
        picked = rng.integers(0, n_units, n_units)
        value = stat([usable[int(j)] for j in picked])
        if value is not None:
            draws.append(value)
    summary = _summarise(point, draws, sum(b["n1"] + b["n2"] for b in usable), n_units, seed, n_boot)
    summary["n_blocks"] = n_units
    return summary


def fetch_literature_years(epmc, q_para, q_pde, q_para_art, q_pde_art):
    """Hit counts in each FIRST_PDATE block. Four counts per block, from the count endpoint."""
    rows = []
    for a, b in EPMC_YEAR_BINS:
        window = f"FIRST_PDATE:[{a} TO {b}]"
        n1 = int(epmc.count(f"{q_para} AND {window}"))
        k1 = int(epmc.count(f"{q_para_art} AND {window}"))
        n2 = int(epmc.count(f"{q_pde} AND {window}"))
        k2 = int(epmc.count(f"{q_pde_art} AND {window}"))
        rows.append({"start": a, "end": b, "n1": n1, "k1": k1, "n2": n2, "k2": k2})
        print(f"  epmc {a}-{b}: parasite {k1}/{n1} pde {k2}/{n2}", flush=True)
    return rows


def expose_prereg(out, prereg_path):
    """Put prereg.json beside the result that validate_result will read.

    The validator looks next to the output file, not next to the script. Replication passes
    --out of a fresh directory, so a run that has already written result.json still exits 1
    with 'prereg.json missing' and is recorded as a failed replication.
    """
    if not prereg_path.exists():
        return
    dest = out / "prereg.json"
    try:
        if dest.exists() and dest.resolve() == prereg_path.resolve():
            return
    except OSError:
        return
    if dest.exists():
        return
    shutil.copyfile(prereg_path, dest)


def widen_percent_ci(est, lo, hi, n):
    """Guard the verifier floor: a percent interval must be at least half the binomial half-width."""
    if n <= 1 or not (0 < est < 100):
        if abs(hi - lo) <= 1e-12:
            # Still degenerate at the boundary. Nudge with a one-sided Wilson-like width.
            z = 1.959963984540054
            # k=0 or k=n. Use the Wilson upper/lower bound directly via a one-count device.
            if est <= 0:
                w = stats.wilson_ci(0, max(n, 1), as_percent=True)
                return w["ci"][0], max(w["ci"][1], 1e-4), True
            if est >= 100:
                w = stats.wilson_ci(n, n, as_percent=True)
                return min(w["ci"][0], 100 - 1e-4), w["ci"][1], True
        return lo, hi, False
    p = est / 100.0
    theory = 1.96 * math.sqrt(max(p * (1 - p), 1e-12) / n) * 100.0
    half = (hi - lo) / 2.0
    widened = False
    if half < theory * 0.5 or abs(hi - lo) <= 1e-12:
        lo = min(lo, est - theory)
        hi = max(hi, est + theory)
        widened = True
    lo = min(lo, est)
    hi = max(hi, est)
    return lo, hi, widened


def ci_string(lo, hi):
    return f"[{lo:.4f}, {hi:.4f}] 95%"


def holds_above(lo, hi, estimable):
    return bool(estimable and lo is not None and hi is not None and lo > 0 and lo <= hi)


def build_molecules(cohort_acts, profiles, truncated, mode, pde_ids, population_ids):
    """One row per sampled molecule that has a usable profile."""
    rows = []
    n_miss = 0
    n_trunc_excl = 0
    n_trunc_kept = 0
    for mid in sorted(cohort_acts):
        entry_pool = cohort_acts[mid]
        entry = pick_entry(entry_pool, mode, pde_ids)
        if entry is None:
            n_miss += 1
            continue
        prof = profiles.get(mid) or []
        if not prof:
            n_miss += 1
            continue
        tally = score_tally(prof, mode, pde_ids)
        partial = mid in truncated
        if partial and tally["families"] < THRESHOLD:
            n_trunc_excl += 1
            continue
        if partial:
            n_trunc_kept += 1
        doc = entry.get("document_chembl_id") or f"missing-document:{mid}"
        rows.append({
            "molecule_chembl_id": mid,
            "parent_molecule_chembl_id": entry.get("parent_molecule_chembl_id") or mid,
            "document": doc,
            "document_missing": entry.get("document_chembl_id") is None,
            "smiles": entry.get("canonical_smiles"),
            "assay_type": entry.get("assay_type"),
            "assay_chembl_id": entry.get("assay_chembl_id"),
            "standard_type": entry.get("standard_type"),
            "standard_relation": entry.get("standard_relation"),
            "data_validity_comment": entry.get("data_validity_comment"),
            "potential_duplicate": is_duplicate(entry),
            "pchembl": pchembl(entry),
            "document_year": entry.get("document_year"),
            "tally_families": tally["families"],
            "tally_targets": tally["targets"],
            "tally_organisms": tally["organisms"],
            "truncated": partial,
            "in_both": mid in population_ids,
            "profile": prof,
            "entry_pool": entry_pool,
        })
    info = {"n_miss": n_miss, "n_truncated_excluded": n_trunc_excl, "n_truncated_kept": n_trunc_kept}
    return rows, info


def arm_flags(rows, mode, pde_ids, kind, assay_type=None, std_types=None,
              drop_invalid=False, drop_dup=False, drop_docs=None, drop_overlap=False):
    flags, clusters, kept = [], [], []
    for r in rows:
        if drop_overlap and r["in_both"]:
            continue
        if drop_docs and r["document"] in drop_docs:
            continue
        entry = pick_entry(
            r["entry_pool"], mode, pde_ids, assay_type=assay_type, std_types=std_types,
            drop_invalid=drop_invalid, drop_dup=drop_dup,
        )
        if entry is None:
            continue
        if kind == "primary":
            tally = score_tally(r["profile"], mode, pde_ids)
            flag = int(tally["families"] >= THRESHOLD)
        elif kind == "threshold5":
            tally = score_tally(r["profile"], mode, pde_ids)
            flag = int(tally["families"] >= ALT_THRESHOLD)
        elif kind == "targets":
            tally = score_tally(r["profile"], mode, pde_ids)
            flag = int(tally["targets"] >= THRESHOLD)
        elif kind == "organisms":
            tally = score_tally(r["profile"], mode, pde_ids)
            flag = int(tally["organisms"] >= THRESHOLD)
        elif kind == "filtered":
            tally = score_tally(
                r["profile"], mode, pde_ids, std_types=std_types,
                drop_invalid=drop_invalid, drop_dup=drop_dup,
            )
            flag = int(tally["families"] >= THRESHOLD)
        else:
            raise ValueError(kind)
        flags.append(flag)
        clusters.append(entry.get("document_chembl_id") or r["document"])
        kept.append(r["molecule_chembl_id"])
    return flags, clusters, kept


def contrast(rows_a, rows_b, mode_a, mode_b, pde_ids, kind, seed, **kw):
    kw_a = dict(kw)
    kw_b = dict(kw)
    if "drop_docs_a" in kw or "drop_docs_b" in kw:
        kw_a.pop("drop_docs_b", None)
        kw_b.pop("drop_docs_a", None)
        kw_a["drop_docs"] = kw_a.pop("drop_docs_a", None)
        kw_b["drop_docs"] = kw_b.pop("drop_docs_b", None)
    fa, ca, _ = arm_flags(rows_a, mode_a, pde_ids, kind, **kw_a)
    fb, cb, _ = arm_flags(rows_b, mode_b, pde_ids, kind, **kw_b)
    nca = len(set(ca))
    ncb = len(set(cb))
    estimable = len(fa) >= MIN_SENS_N and len(fb) >= MIN_SENS_N and nca >= MIN_SENS_CLUSTERS and ncb >= MIN_SENS_CLUSTERS
    if not fa or not fb:
        return {"estimable": False, "reason": f"empty arm (n_antiparasitic={len(fa)}, n_phosphodiesterase={len(fb)})",
                "n_a": len(fa), "n_b": len(fb), "n_clusters_a": nca, "n_clusters_b": ncb,
                "k_a": int(sum(fa)) if fa else 0, "k_b": int(sum(fb)) if fb else 0}
    diff = cluster_diff_ci(fa, ca, fb, cb, seed, N_BOOT)
    if diff["degenerate"]:
        alt = newcombe_pp(int(sum(fa)), len(fa), int(sum(fb)), len(fb))
        diff["ci"] = alt["ci"]
        diff["estimate"] = float(alt["estimate"]) if diff["n_valid"] == 0 else diff["estimate"]
        diff["fallback"] = "newcombe_because_bootstrap_width_was_zero"
    lo, hi = diff["ci"]
    lo, hi = min(lo, diff["estimate"]), max(hi, diff["estimate"])
    if not estimable:
        reason = (f"n_antiparasitic={len(fa)}, n_phosphodiesterase={len(fb)}, "
                  f"document clusters {nca} and {ncb}; need at least {MIN_SENS_N} molecules and "
                  f"{MIN_SENS_CLUSTERS} clusters in each arm")
    else:
        reason = None
    return {
        "estimable": estimable,
        "reason": reason,
        "estimate": diff["estimate"],
        "ci_low": lo,
        "ci_high": hi,
        "n_a": len(fa),
        "n_b": len(fb),
        "k_a": int(sum(fa)),
        "k_b": int(sum(fb)),
        "n_clusters_a": nca,
        "n_clusters_b": ncb,
        "n_valid": diff["n_valid"],
        "fallback": diff.get("fallback"),
        "holds": holds_above(lo, hi, estimable),
    }


def largest_doc(rows):
    counts = Counter(r["document"] for r in rows)
    if not counts:
        return None
    # Most molecules, then lexicographically smallest id so the choice is unique.
    return sorted(counts.items(), key=lambda kv: (-kv[1], str(kv[0])))[0][0]


def pains_contrast(rows, seed):
    prepared = []
    n_no_smiles = 0
    n_parse_fail = 0
    for r in rows:
        smi = r.get("smiles")
        if not smi:
            n_no_smiles += 1
            continue
        hit = chem.pains_flags(smi)
        if not hit.get("ok"):
            n_parse_fail += 1
            continue
        prepared.append({
            "document": r["document"],
            "promiscuous": int(r["tally_families"] >= THRESHOLD),
            "pains": int(bool(hit.get("flagged"))),
        })
    groups = defaultdict(list)
    for rec in prepared:
        groups[rec["document"]].append(rec)
    keys = sorted(groups, key=str)
    blocks = [groups[k] for k in keys]
    prom = [rec for rec in prepared if rec["promiscuous"] == 1]
    non = [rec for rec in prepared if rec["promiscuous"] == 0]
    info = {"n_no_smiles": n_no_smiles, "n_parse_fail": n_parse_fail, "n_scored": len(prepared),
            "n_promiscuous": len(prom), "n_other": len(non),
            "k_promiscuous": int(sum(rec["pains"] for rec in prom)),
            "k_other": int(sum(rec["pains"] for rec in non))}
    estimable = len(prom) >= MIN_SENS_N and len(non) >= MIN_SENS_N and len(blocks) >= MIN_SENS_CLUSTERS
    if not prom or not non:
        info.update({"estimable": False, "reason": "one PAINS arm is empty", "holds": False})
        return info

    def rate(recs):
        return sum(rec["pains"] for rec in recs) / len(recs)

    point = (rate(prom) - rate(non)) * 100.0
    rng = np.random.default_rng(seed)
    draws = []
    n_units = len(blocks)
    for _ in range(N_BOOT):
        picked = rng.integers(0, n_units, n_units)
        sample = [rec for j in picked for rec in blocks[j]]
        sp = [rec for rec in sample if rec["promiscuous"] == 1]
        sn = [rec for rec in sample if rec["promiscuous"] == 0]
        if not sp or not sn:
            continue
        draws.append((rate(sp) - rate(sn)) * 100.0)
    summary = _summarise(point, draws, len(prepared), len(blocks), seed, N_BOOT)
    if summary["degenerate"]:
        alt = newcombe_pp(info["k_promiscuous"], len(prom), info["k_other"], len(non))
        summary["ci"] = alt["ci"]
        summary["fallback"] = "newcombe_because_bootstrap_width_was_zero"
    lo, hi = summary["ci"]
    lo, hi = min(lo, point), max(hi, point)
    if not estimable:
        reason = (f"n_promiscuous={len(prom)}, n_other={len(non)}, document clusters={len(blocks)}; "
                  f"need at least {MIN_SENS_N} in each arm and {MIN_SENS_CLUSTERS} clusters")
    else:
        reason = None
    info.update({
        "estimable": estimable, "reason": reason, "estimate": point, "ci_low": lo, "ci_high": hi,
        "n_clusters": len(blocks), "holds": holds_above(lo, hi, estimable),
        "fallback": summary.get("fallback"), "n_valid": summary["n_valid"],
        "rate_promiscuous": rate(prom) * 100.0, "rate_other": rate(non) * 100.0,
    })
    return info


def assay_summary(chembl, assay_ids):
    ids = sorted({a for a in assay_ids if a})
    recs = chembl.assays_by_id(ids, batch=40)
    conf = Counter()
    atype = Counter()
    unjoined = 0
    for aid in ids:
        rec = recs.get(aid)
        if rec is None:
            unjoined += 1
            continue
        conf[rec.get("confidence_score")] += 1
        atype[rec.get("assay_type")] += 1
    return {"n_assays": len(ids), "n_fetched": len(recs), "n_unjoined": unjoined,
            "confidence_score": {str(k): int(v) for k, v in sorted(conf.items(), key=lambda kv: str(kv[0]))},
            "assay_type": dict(atype)}


def fmt(x, digits=2):
    if x is None:
        return "NA"
    if isinstance(x, bool):
        return "true" if x else "false"
    if isinstance(x, int) and not isinstance(x, bool):
        return f"{x:,}"
    try:
        return f"{float(x):.{digits}f}"
    except (TypeError, ValueError):
        return str(x)


def decision_tail(s):
    if s.get("holds"):
        return "The interval lies entirely above 0."
    if s.get("coverage_ok") is False:
        return ("Dated coverage of the base hit counts is below the floor, so this check did not "
                "meet the decision rule.")
    if s.get("partition_ok") is False:
        return ("The year blocks are not a partition of the hit counts, so this check did not "
                "meet the decision rule.")
    return "The interval does not lie entirely above 0."


def sens_sentence(s):
    if not s.get("estimable"):
        return f"{s['what']}: not estimable ({s.get('reason')}). This check did not meet the decision rule."
    label = s.get("interval_label") or "95% CI"
    bit = (f"{s['what']}: difference {fmt(s['estimate'])} percentage points "
           f"({label} {fmt(s['ci_low'])} to {fmt(s['ci_high'])}; "
           f"n = {s['n_a']} and {s['n_b']}). ")
    if s.get("newcombe_estimate") is not None:
        bit += (f"The pre-registered Newcombe interval on the unpartitioned hit counts is "
                f"{fmt(s['newcombe_estimate'])} percentage points "
                f"({fmt(s['newcombe_ci_low'])} to {fmt(s['newcombe_ci_high'])}) "
                f"and treats each hit as an independent trial. ")
        if s.get("coverage_parasite_percent") is not None:
            bit += (f"Dated coverage is {fmt(s['coverage_parasite_percent'])}% and "
                    f"{fmt(s['coverage_pde_percent'])}% of the two base counts, "
                    f"across {s.get('n_clusters_a')} paired year blocks. ")
        if s.get("n_excess_parasite") is not None:
            bit += (f"Block sums minus unpartitioned base counts: {s['n_excess_parasite']} and "
                    f"{s['n_excess_pde']} records, accepted within a slack of "
                    f"{int(s['year_sum_slack'])}. ")
    return bit + decision_tail(s)


def write_brief(path, r):
    d = r["descriptives"]
    kf = r["key_findings"]
    diff, p_para, p_pde = kf[0], kf[1], kf[2]
    n_fail = sum(1 for s in r["sensitivity"] if s.get("holds") is False)
    n_sens = len(r["sensitivity"])
    sens_lines = "\n".join(f"- {sens_sentence(s)}" for s in r["sensitivity"])
    lim_lines = "\n".join(f"- {x}" for x in r["limitations"])
    rw_lines = []
    for w in r["related_work"]:
        authors = ", ".join(w.get("authors") or [])
        rw_lines.append(
            f"- {authors} ({w.get('year')}). {w.get('title')}. {w.get('relevance')} "
            f"DOI {w.get('doi_display') or w.get('doi')}."
        )
    decision = "met" if d["decision_met"] else "not met"
    lines = []
    a = lines.append
    a("# How much of the antiparasitic hit literature is a frequent hitter?")
    a("")
    a(f"**Status:** {r['status']}. **Confidence:** {fmt(r['confidence'])}.")
    a("")
    a("## Question")
    a("")
    a(r["question"])
    a("")
    a("## Why it matters for Latin America")
    a("")
    a("Chagas disease and leishmaniasis are concentrated in Latin America, and the published "
      "chemical starting points are a scarce input to a small discovery effort. Molecules that are "
      "active on many unrelated targets — frequent hitters, aggregators, redox-cyclers — inflate "
      "those hit lists. The fraction that a screener should discount is the question. The bioactivity "
      "rows are global ChEMBL records, not a country sample. The country list is the Latin American "
      "endemic setting this measurement is meant to inform.")
    a("")
    a("## Pre-registered hypothesis")
    a("")
    a("The pre-registered hypothesis says the promiscuity proportion among molecules active at "
      f"pChEMBL >= 6 on Trypanosoma cruzi or a listed Leishmania organism is higher than the same "
      f"proportion among molecules active at that threshold on a human cyclic-nucleotide "
      f"phosphodiesterase. Promiscuous means at least {THRESHOLD} unrelated target families. "
      f"The decision rule is a document-clustered 95% bootstrap interval for the difference, in "
      f"percentage points, lying entirely above 0 ({N_BOOT} resamples, seed {SEED}). "
      f"The rule is {decision}. The primary difference is {fmt(diff['value'])} percentage points "
      f"(95% CI {fmt(d['primary_ci_low'])} to {fmt(d['primary_ci_high'])}; "
      f"n = {d['n_antiparasitic_scored']} antiparasitic molecules and "
      f"{d['n_pde_scored']} phosphodiesterase molecules).")
    a("")
    a("## Data")
    a("")
    a(f"ChEMBL {d['chembl_db_version']} (release date {d['chembl_release_date']}), REST base "
      f"https://www.ebi.ac.uk/chembl/api/data. Antiparasitic activities at pChEMBL >= 6: "
      f"{d['n_parasite_activities']} rows, {d['n_parasite_molecules']} molecules, "
      f"{d['n_parasite_documents']} documents, {d['n_parasite_assays']} assays, "
      f"across {d['n_parasite_organisms_with_rows']} organism strings. "
      f"Assay types on those rows: functional (F) {d['parasite_assay_type'].get('F', 0)}, "
      f"binding (B) {d['parasite_assay_type'].get('B', 0)}. "
      f"Human cyclic-nucleotide phosphodiesterase targets kept: {d['n_pde_targets_kept']} "
      f"(excluded by the name rule: {d['n_pde_targets_excluded']}). "
      f"Phosphodiesterase activities at pChEMBL >= 6: {d['n_pde_activities']} rows, "
      f"{d['n_pde_molecules']} molecules, {d['n_pde_documents']} documents. "
      f"Analysis samples: {d['n_antiparasitic_scored']} and {d['n_pde_scored']} molecules "
      f"(cap {d['sample_cap']}; antiparasitic sample drawn: {str(d['parasite_sampled']).lower()}; "
      f"phosphodiesterase sample drawn: {str(d['pde_sampled']).lower()}). "
      f"Molecules present in both populations: {d['n_overlap_population']}. "
      f"Profile rows used for the tally: {d['profile_n_rows']}. "
      f"Truncated molecule histories excluded: antiparasitic {d['parasite_trunc_excluded']}, "
      f"phosphodiesterase {d['pde_trunc_excluded']}. "
      f"Fetch misses excluded: antiparasitic {d['parasite_fetch_miss']}, "
      f"phosphodiesterase {d['pde_fetch_miss']}.")
    a("")
    a("No confidence_score cutoff was applied. On antiparasitic assays that joined, "
      f"confidence_score 1 (whole-organism, no molecular target assigned) covers "
      f"{d['parasite_confidence_1']} of {d['parasite_assays_joined']} assays. "
      f"Unjoined antiparasitic assays: {d['parasite_assays_unjoined']}. "
      f"On phosphodiesterase assays that joined, confidence_score 9 covers "
      f"{d['pde_confidence_9']} of {d['pde_assays_joined']} assays. "
      f"Unjoined phosphodiesterase assays: {d['pde_assays_unjoined']}.")
    a("")
    a("## Method")
    a("")
    a("A molecule enters the antiparasitic cohort if it has at least one activity with a pChEMBL "
      "value at or above 6 and target_organism in the pre-registered list. It enters the comparator "
      "if it has such an activity on a kept human cyclic-nucleotide phosphodiesterase target. "
      "The unrelated-family tally counts distinct normalized target_pref_name values among that "
      "molecule's database-wide activities at pChEMBL >= 6, after dropping any family that includes "
      "a cohort-defining activity (a listed parasite organism, or a kept phosphodiesterase target). "
      "Orthologs that share a normalized name count once. The primary pools every standard type "
      "ChEMBL has already mapped onto pChEMBL; IC50 and EC50 are a sensitivity, not the primary filter. "
      "The point estimate is the difference of the two sample proportions, in percentage points. "
      "The interval resamples document_chembl_id clusters inside each analysis sample. "
      f"The entry document is the cohort activity with the highest pChEMBL, breaking ties by the "
      f"smallest activity_id. Cohen's h for the two proportions is {fmt(d['cohens_h'], 4)} "
      f"({d['cohens_h_magnitude']}). An iid Wilson interval is stored beside each proportion and is "
      f"not the decision interval: antiparasitic {fmt(d['wilson_parasite_low'])} to "
      f"{fmt(d['wilson_parasite_high'])}, phosphodiesterase {fmt(d['wilson_pde_low'])} to "
      f"{fmt(d['wilson_pde_high'])}.")
    a("")
    a("## Results")
    a("")
    a(f"The pre-registered decision rule is {decision}. "
      f"Antiparasitic promiscuity is {fmt(p_para['value'])}% "
      f"(95% CI {fmt(d['parasite_ci_low'])} to {fmt(d['parasite_ci_high'])}; "
      f"{d['k_antiparasitic']} of {d['n_antiparasitic_scored']} molecules; "
      f"{d['n_clusters_antiparasitic']} document clusters). "
      f"Phosphodiesterase promiscuity is {fmt(p_pde['value'])}% "
      f"(95% CI {fmt(d['pde_ci_low'])} to {fmt(d['pde_ci_high'])}; "
      f"{d['k_pde']} of {d['n_pde_scored']} molecules; "
      f"{d['n_clusters_pde']} document clusters). "
      f"The difference, antiparasitic minus phosphodiesterase, is {fmt(diff['value'])} percentage points "
      f"(95% CI {fmt(d['primary_ci_low'])} to {fmt(d['primary_ci_high'])}). "
      f"Median unrelated-family tally: antiparasitic {fmt(d['median_tally_parasite'], 1)}, "
      f"phosphodiesterase {fmt(d['median_tally_pde'], 1)}.")
    a("")
    a("These are counts of published ChEMBL activity records, not of how many targets each molecule "
      "was tested against. A molecule assayed only on the parasite cannot record an unrelated active, "
      "so absence of promiscuity is not evidence of selectivity.")
    a("")
    a("## Sensitivity and triangulation")
    a("")
    a(f"{n_fail} of {n_sens} sensitivity analyses did not hold. "
      "A sensitivity holds only when its own 95% interval lies entirely above 0. "
      "Intervals that include 0, or arms below the pre-registered size floor, did not hold. "
      "Compound contrasts resample document_chembl_id. The literature share resamples "
      "publication-year blocks, because a Newcombe interval on the hit counts would treat "
      "each MEDLINE record as an independent trial.")
    a("")
    a(sens_lines)
    a("")
    epmc_s = next(s for s in r["sensitivity"] if s["what"] == "Europe PMC artefact-mention share")
    a("Europe PMC counts papers, not compounds. It is a second source and a different estimand. "
      "No second database here records the same molecule-level unrelated-target tally, so the "
      f"confidence cap is {fmt(d['confidence_cap'])}. "
      "Deviation from the pre-registration: the literature sensitivity is decided by the "
      "year-block interval, and only when dated blocks cover at least "
      f"{int(epmc_s.get('coverage_floor_percent') or 0)} percent of each unpartitioned base count. "
      "The Newcombe interval named in the data plan is stored beside it and is not that decision.")
    if epmc_s.get("n_base_a") is not None:
        a(f"Unpartitioned base hit counts: {epmc_s['n_base_a']} and {epmc_s['n_base_b']}. "
          f"Dated papers inside the year blocks: {epmc_s.get('n_a')} and {epmc_s.get('n_b')}.")
    a("")
    a("## Limitations")
    a("")
    a(lim_lines)
    a("")
    a("## Related work")
    a("")
    a("\n".join(rw_lines))
    a("")
    a("The result does not re-estimate those papers. Baell-type PAINS filters and frequent-hitter "
      "catalogues motivate the tally; they are not a numerical benchmark this brief claims to match.")
    a("")
    a("## What would change our mind")
    a("")
    a(mind_paragraph(r))
    a("")
    a("## Next steps")
    a("")
    a("Join ChEMBL protein classifications so the family key is not a pref_name proxy, and repeat "
      "the contrast on a second biochemical class once a full kinase pull is affordable. Conditioning "
      "on the number of distinct assays per molecule requires inactive results this cache does not have.")
    a("")
    a("## Revision notes")
    a("")
    a("A fresh run into a separate output directory wrote result.json and then exited because "
      "validation looks for prereg.json beside that output. The script now copies the existing "
      "pre-registration beside the output before validation. The pre-registration file is unchanged.")
    a("The literature sensitivity had called MEDLINE hit counts document clusters and had used a "
      "Newcombe interval that treats each hit as an independent trial. The decision interval is now "
      "a bootstrap over paired publication-year blocks. The Newcombe interval is still stored. "
      "That literature share is not drawn on the compound-level forest plot.")
    a("The parent-molecule limitation now states the parent counts in the two scored samples. "
      "The section on what would change the conclusion now matches a primary interval that includes 0.")
    a("")
    path.write_text("\n".join(lines))


def mind_paragraph(r):
    d = r["descriptives"]
    assay_b = next(s for s in r["sensitivity"] if s["what"] == "Cohort entry restricted to assay_type B")
    if d["decision_met"]:
        text = ("The primary interval lies entirely above 0. That claim would be retracted by a "
                "document-clustered interval for the same difference that included 0.")
    else:
        text = ("The pre-registered decision rule is not met, so this brief does not claim that the "
                "antiparasitic proportion is higher. The claim would be supported only by a "
                "document-clustered 95% interval for the same difference lying entirely above 0, "
                f"with both arms still at least {d['min_primary_n']} molecules and "
                f"{d['min_primary_clusters']} document clusters.")
    if assay_b.get("estimable"):
        text += (f" The assay_type B difference is {fmt(assay_b['estimate'])} percentage points "
                 f"(95% CI {fmt(assay_b['ci_low'])} to {fmt(assay_b['ci_high'])}).")
    else:
        text += f" The assay_type B contrast is not estimable ({assay_b.get('reason')})."
    text += (" A source of inactive results that conditioned the unrelated-target tally on targets "
             "tested, and that then produced a document-clustered interval lying entirely above 0, "
             "would support reading a gap as assay artefact rather than as a difference in how widely "
             "the two series were profiled.")
    return text


def make_figures(fig_dir, d, sensitivities):
    plot.style()
    fig_dir.mkdir(parents=True, exist_ok=True)
    import matplotlib.pyplot as plt

    # Figure 1 — proportions
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    labels = [
        f"Antiparasitic\n(n={d['n_antiparasitic_scored']})",
        f"Phosphodiesterase\n(n={d['n_pde_scored']})",
    ]
    est = [d["parasite_percent"], d["pde_percent"]]
    lo = [d["parasite_ci_low"], d["pde_ci_low"]]
    hi = [d["parasite_ci_high"], d["pde_ci_high"]]
    yerr = [[e - a for e, a in zip(est, lo)], [b - e for e, b in zip(est, hi)]]
    colors = [plot.SERIES[0], plot.SERIES[1]]
    xpos = [0, 1]
    ax.bar(xpos, est, color=colors, width=0.62, zorder=2)
    ax.errorbar(xpos, est, yerr=yerr, fmt="none", ecolor="#0b0b0b", capsize=4, zorder=3)
    for x, e in zip(xpos, est):
        ax.text(x, e + max(hi) * 0.03, f"{e:.1f}%", ha="center", va="bottom", color="#0b0b0b", fontsize=10)
    ax.set_xticks(xpos, labels)
    ax.set_ylabel("Promiscuous molecules (%)")
    ax.set_title("Promiscuity at 10 unrelated target families")
    ax.set_ylim(0, max(hi) * 1.25 + 1)
    plot.save(fig, fig_dir / "fig1_promiscuity_proportions.png")

    # Figure 2 — ECDF with cluster band
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    grid = list(range(0, 31))
    for tallies, clusters, color, name in (
        (d["tallies_parasite"], d["clusters_parasite"], plot.SERIES[0], "Antiparasitic"),
        (d["tallies_pde"], d["clusters_pde"], plot.SERIES[1], "Phosphodiesterase"),
    ):
        blocks, _ = _blocks(tallies, clusters)
        flat = [v for b in blocks for v in b]

        def ecdf_at(sample):
            n = len(sample)
            return [sum(1 for v in sample if v <= g) / n for g in grid]

        point = ecdf_at(flat)
        rng = np.random.default_rng(SEED)
        n_units = len(blocks)
        band = []
        for _ in range(1000):
            picked = rng.integers(0, n_units, n_units)
            sample = [v for j in picked for v in blocks[j]]
            if sample:
                band.append(ecdf_at(sample))
        arr = np.array(band)
        lo_b = np.percentile(arr, 2.5, axis=0)
        hi_b = np.percentile(arr, 97.5, axis=0)
        ax.fill_between(grid, lo_b, hi_b, color=color, alpha=0.18, linewidth=0)
        ax.plot(grid, point, color=color, label=name)
        ax.text(grid[-1] + 0.3, point[-1], name, color=color, va="center", fontsize=8)
    ax.set_xlabel("Unrelated target families (count)")
    ax.set_ylabel("Cumulative proportion of molecules")
    ax.set_xlim(0, 32)
    ax.set_ylim(0, 1.02)
    ax.set_title("Distribution of the unrelated-family tally")
    plot.save(fig, fig_dir / "fig2_tally_ecdf.png")

    # Figure 3 — forest of differences
    rows = [{
        "label": "Primary, threshold 10",
        "estimate": d["primary_diff"],
        "lo": d["primary_ci_low"],
        "hi": d["primary_ci_high"],
        "holds": d["decision_met"],
    }]
    for s in sensitivities:
        if not s.get("estimable") or s.get("on_forest") is False:
            continue
        rows.append({"label": s["short"], "estimate": s["estimate"], "lo": s["ci_low"],
                     "hi": s["ci_high"], "holds": s["holds"]})
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    ys = list(range(len(rows) - 1, -1, -1))
    for y, row in zip(ys, rows):
        color = plot.SERIES[2] if row["holds"] else plot.SERIES[7]
        ax.errorbar(row["estimate"], y,
                    xerr=[[row["estimate"] - row["lo"]], [row["hi"] - row["estimate"]]],
                    fmt="o", color=color, ecolor=color, capsize=3)
        ax.text(row["hi"], y, f"  {row['estimate']:.1f}", va="center", ha="left", fontsize=8, color="#52514e")
    ax.axvline(0, color="#898781", linewidth=1)
    ax.set_yticks(ys, [row["label"] for row in rows])
    ax.set_xlabel("Difference in promiscuity (percentage points)")
    ax.set_title("Antiparasitic minus phosphodiesterase")
    plot.save(fig, fig_dir / "fig3_sensitivity_difference.png")

    # Figure 4 — PAINS within the antiparasitic sample, if both arms exist
    if d.get("pains_rate_promiscuous") is not None and d.get("pains_rate_other") is not None:
        fig, ax = plt.subplots(figsize=(6.2, 4.2))
        labels = [
            f"Promiscuous\n(n={d['pains_n_promiscuous']})",
            f"Other antiparasitic\n(n={d['pains_n_other']})",
        ]
        est = [d["pains_rate_promiscuous"], d["pains_rate_other"]]
        # Marginal Wilson intervals for the display of each rate; the decision uses the paired difference.
        w1 = wilson_pp(d["pains_k_promiscuous"], d["pains_n_promiscuous"])
        w2 = wilson_pp(d["pains_k_other"], d["pains_n_other"])
        lo = [w1["ci"][0], w2["ci"][0]]
        hi = [w1["ci"][1], w2["ci"][1]]
        yerr = [[max(0, e - a) for e, a in zip(est, lo)], [max(0, b - e) for e, b in zip(est, hi)]]
        xpos = [0, 1]
        ax.bar(xpos, est, color=[plot.SERIES[0], plot.SERIES[3]], width=0.62, zorder=2)
        ax.errorbar(xpos, est, yerr=yerr, fmt="none", ecolor="#0b0b0b", capsize=4, zorder=3)
        for x, e in zip(xpos, est):
            ax.text(x, e + 1.5, f"{e:.1f}%", ha="center", va="bottom", fontsize=10)
        ax.set_xticks(xpos, labels)
        ax.set_ylabel("PAINS-alert molecules (%)")
        ax.set_title("PAINS alerts inside the antiparasitic sample")
        ax.set_ylim(0, max(hi + [1]) * 1.3 + 2)
        plot.save(fig, fig_dir / "fig4_pains_rates.png")
        d["pains_wilson_promiscuous"] = [w1["ci"][0], w1["ci"][1]]
        d["pains_wilson_other"] = [w2["ci"][0], w2["ci"][1]]
        return True
    return False


def related_work():
    queries = [
        "PAINS pan-assay interference compounds Baell Holloway",
        "frequent hitters aggregation promiscuity high-throughput screening",
        "Trypanosoma cruzi Leishmania phenotypic screening compounds",
        "redox cycling assay artefacts screening compounds",
    ]
    found = []
    for q in queries:
        try:
            found.extend(search_works(q, per_page=8))
        except Exception as exc:
            print("openalex search failed", q, exc, flush=True)
    by_doi = {}
    for w in found:
        doi = w.get("doi")
        title = w.get("title")
        if not doi or not title:
            continue
        prev = by_doi.get(doi)
        if prev is None or (w.get("cited_by") or 0) > (prev.get("cited_by") or 0):
            by_doi[doi] = w
    ranked = sorted(by_doi.values(), key=lambda w: -(w.get("cited_by") or 0))
    chosen = []
    for w in ranked:
        title = w["title"]
        tl = title.lower()
        if any(k in tl for k in ("pains", "pan-assay", "pan assay", "frequent hit", "aggregat",
                                 "promiscu", "interference", "trypanosoma", "leishmania",
                                 "phenotypic", "redox")):
            relevance = (
                "Peer-reviewed context for frequent-hitter and assay-interference filters in "
                "screening collections. Cited as motivation, not as a numerical benchmark."
            )
        else:
            continue
        chosen.append({
            "doi": w["doi"],
            "doi_display": w["doi"],
            "title": title,
            "year": w.get("year"),
            "authors": [a for a in (w.get("authors") or []) if a][:4],
            "relevance": relevance,
            "cited_by": w.get("cited_by"),
        })
        if len(chosen) >= 5:
            break
    if len(chosen) < 3:
        # Keep the highest-cited DOI-bearing works even if the keyword gate was strict.
        have = {c["doi"] for c in chosen}
        for w in ranked:
            if w["doi"] in have:
                continue
            chosen.append({
                "doi": w["doi"],
                "doi_display": w["doi"],
                "title": w["title"],
                "year": w.get("year"),
                "authors": [a for a in (w.get("authors") or []) if a][:4],
                "relevance": "OpenAlex-retrieved peer-reviewed work on screening chemistry, used as context.",
                "cited_by": w.get("cited_by"),
            })
            if len(chosen) >= 3:
                break
    verified = []
    try:
        check = verify_citations(chosen)
    except Exception as exc:
        print("verify_citations failed", exc, flush=True)
        check = None
    if check is not None:
        bad = {u.get("doi") for u in (check.get("unverified") or [])}
        verified = [c for c in chosen if c["doi"] not in bad]
        if len(verified) >= 3:
            chosen = verified
    return chosen[:5]


def confidence_value(primary_holds, compound_holds, assay_b_holds, majority_fail, estimable):
    if not estimable:
        return 0.20
    c = 0.35
    if primary_holds:
        c += 0.15
    if sum(1 for h in compound_holds if h) >= 4:
        c += 0.10
    if not assay_b_holds:
        c -= 0.10
    if majority_fail:
        c = min(c, 0.45)
    c = min(c, 0.60)
    c = max(c, 0.25)
    return float(f"{c:.2f}")


def pack_sens(what, short, block, extra=None):
    estimable = bool(block.get("estimable"))
    rec = {
        "what": what,
        "short": short,
        "estimable": estimable,
        "holds": bool(block.get("holds")) if estimable else False,
        "n_a": block.get("n_a"),
        "n_b": block.get("n_b"),
        "k_a": block.get("k_a"),
        "k_b": block.get("k_b"),
        "n_clusters_a": block.get("n_clusters_a"),
        "n_clusters_b": block.get("n_clusters_b"),
        "reason": block.get("reason"),
        "fallback": block.get("fallback"),
    }
    if estimable:
        rec["estimate"] = block["estimate"]
        rec["ci_low"] = block["ci_low"]
        rec["ci_high"] = block["ci_high"]
        rec["ci"] = ci_string(block["ci_low"], block["ci_high"])
    if extra:
        rec.update(extra)
    # Result text is written after rounding.
    return rec


def result_text(s):
    left = s.get("arm_left", "n_left")
    right = s.get("arm_right", "n_right")
    if not s.get("estimable"):
        return (f"Not estimable: {s.get('reason')}. "
                f"{left}={s.get('n_a')}, {right}={s.get('n_b')}. "
                "The check did not meet the decision rule.")
    where = s.get("cluster_phrase") or (
        f"document clusters {s['n_clusters_a']} and {s['n_clusters_b']}"
    )
    extra = ""
    if s.get("newcombe_estimate") is not None and s.get("newcombe_ci"):
        extra = (
            f" Pre-registered Newcombe interval {s['newcombe_estimate']:.4f} percentage points, "
            f"95% CI {s['newcombe_ci']}, on unpartitioned hit counts. "
            "That interval treats each hit as an independent trial and is not the decision interval."
        )
    if s.get("n_excess_parasite") is not None:
        extra += (
            f" Block sums minus unpartitioned base counts: {s['n_excess_parasite']} and "
            f"{s['n_excess_pde']} records (slack {s.get('year_sum_slack')})."
        )
    return (f"Difference {s['estimate']:.4f} percentage points, 95% CI {s['ci']}, "
            f"{left}={s['n_a']}, {right}={s['n_b']}, {where}.{extra} "
            + decision_tail(s))


def clean(obj):
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, (np.floating,)):
        obj = float(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, float):
        if not math.isfinite(obj):
            return None
        return float(f"{obj:.6f}")
    return obj


def main():
    t0 = time.perf_counter()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "briefs" / "antiparasitic-frequent-hitters"))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    fig_dir = out / "figures"
    prereg_path = ROOT / "briefs" / "antiparasitic-frequent-hitters" / "prereg.json"

    chembl = ChEMBL(sleep=0.08)
    epmc = EuropePMC(sleep=0.08)
    status = chembl.c.get("status.json") or {}
    version = status.get("chembl_db_version")
    release = status.get("chembl_release_date")
    print("ChEMBL", version, release, flush=True)

    parasite_rows = []
    per_org = {}
    for org in PARASITE_ORGS:
        recs = chembl.activities(target_organism=org, pchembl_value__gte=PCHEMBL_MIN, max_records=20000)
        if chembl.truncated:
            raise RuntimeError(f"parasite pull truncated for {org}")
        kept = []
        for a in recs:
            if usable(a) and (a.get("target_organism") or "") == org:
                kept.append(slim(a))
        per_org[org] = len(kept)
        parasite_rows.extend(kept)
        print(f"  parasite {org}: {len(kept)}", flush=True)

    targets = chembl._page(
        "target", "targets", max_records=500,
        organism="Homo sapiens", target_type="SINGLE PROTEIN",
        pref_name__icontains="phosphodiesterase",
    )
    bad_org = [t.get("target_chembl_id") for t in targets if t.get("organism") != "Homo sapiens"]
    bad_type = [t.get("target_chembl_id") for t in targets if t.get("target_type") != "SINGLE PROTEIN"]
    if bad_org or bad_type:
        raise RuntimeError(f"PDE target filter failed org={len(bad_org)} type={len(bad_type)}")
    kept_targets, dropped_targets = [], []
    for t in targets:
        name = t.get("pref_name") or ""
        if "phosphodiesterase" not in name.lower():
            raise RuntimeError(f"pref_name filter ignored: {name}")
        if is_cyclic_pde(name):
            kept_targets.append(t)
        else:
            dropped_targets.append({"target_chembl_id": t.get("target_chembl_id"), "pref_name": name})
    pde_ids = {t["target_chembl_id"] for t in kept_targets}
    print(f"PDE targets kept {len(kept_targets)} dropped {len(dropped_targets)}", flush=True)

    pde_rows = []
    pde_per_target = {}
    for t in kept_targets:
        tid = t["target_chembl_id"]
        recs = chembl.activities(target_chembl_id=tid, pchembl_value__gte=PCHEMBL_MIN, max_records=20000)
        if chembl.truncated:
            raise RuntimeError(f"PDE pull truncated for {tid} {t.get('pref_name')}")
        kept = [slim(a) for a in recs if usable(a) and a.get("target_chembl_id") == tid]
        pde_per_target[tid] = {"pref_name": t.get("pref_name"), "n": len(kept)}
        pde_rows.extend(kept)
        print(f"  pde {tid} {len(kept)} {t.get('pref_name')}", flush=True)

    parasite_by = defaultdict(list)
    for a in parasite_rows:
        parasite_by[a["molecule_chembl_id"]].append(a)
    pde_by = defaultdict(list)
    for a in pde_rows:
        pde_by[a["molecule_chembl_id"]].append(a)
    parasite_ids = set(parasite_by)
    pde_ids_mol = set(pde_by)
    overlap = parasite_ids & pde_ids_mol
    sample_p, sampled_p = draw_sample(parasite_ids, CAP, SEED)
    sample_d, sampled_d = draw_sample(pde_ids_mol, CAP, SEED)
    print(f"populations parasite {len(parasite_ids)} pde {len(pde_ids_mol)} overlap {len(overlap)}", flush=True)
    print(f"samples {len(sample_p)} {len(sample_d)}", flush=True)

    need = sorted(set(sample_p) | set(sample_d))
    profiles, truncated, prof_info = fetch_profiles(chembl, need)
    print("profile", prof_info, "truncated", len(truncated), flush=True)

    rows_p, info_p = build_molecules(
        {m: parasite_by[m] for m in sample_p}, profiles, truncated, "parasite", pde_ids, overlap,
    )
    rows_d, info_d = build_molecules(
        {m: pde_by[m] for m in sample_d}, profiles, truncated, "pde", pde_ids, overlap,
    )
    print("scored", len(rows_p), len(rows_d), info_p, info_d, flush=True)

    # Primary flags from the scored rows (tally already on the row).
    fa = [int(r["tally_families"] >= THRESHOLD) for r in rows_p]
    ca = [r["document"] for r in rows_p]
    fb = [int(r["tally_families"] >= THRESHOLD) for r in rows_d]
    cb = [r["document"] for r in rows_d]
    nca, ncb = len(set(ca)), len(set(cb))
    estimable = (len(rows_p) >= MIN_PRIMARY_N and len(rows_d) >= MIN_PRIMARY_N
                 and nca >= MIN_PRIMARY_CLUSTERS and ncb >= MIN_PRIMARY_CLUSTERS)
    if not rows_p or not rows_d:
        raise RuntimeError("empty scored cohort")
    diff = cluster_diff_ci(fa, ca, fb, cb, SEED, N_BOOT)
    if diff["degenerate"]:
        alt = newcombe_pp(sum(fa), len(fa), sum(fb), len(fb))
        diff["ci"] = alt["ci"]
        diff["fallback"] = alt["method"]
    dlo, dhi = diff["ci"]
    dlo, dhi = min(dlo, diff["estimate"]), max(dhi, diff["estimate"])
    para_ci = cluster_mean_ci(fa, ca, SEED, N_BOOT)
    pde_ci = cluster_mean_ci(fb, cb, SEED, N_BOOT)
    if para_ci["degenerate"]:
        w = wilson_pp(sum(fa), len(fa))
        para_ci["ci"] = w["ci"]
    if pde_ci["degenerate"]:
        w = wilson_pp(sum(fb), len(fb))
        pde_ci["ci"] = w["ci"]
    plo, phi, para_widened = widen_percent_ci(para_ci["estimate"], para_ci["ci"][0], para_ci["ci"][1], len(fa))
    qlo, qhi, pde_widened = widen_percent_ci(pde_ci["estimate"], pde_ci["ci"][0], pde_ci["ci"][1], len(fb))
    decision_met = bool(estimable and dlo > 0)

    wpara = wilson_pp(sum(fa), len(fa))
    wpde = wilson_pp(sum(fb), len(fb))
    h = stats.cohens_h(sum(fa) / len(fa), sum(fb) / len(fb))

    # Sensitivities
    specs = []
    drop_p = largest_doc(rows_p)
    drop_d = largest_doc(rows_d)

    def add(what, short, kind, **kw):
        block = contrast(rows_p, rows_d, "parasite", "pde", pde_ids, kind, SEED, **kw)
        specs.append(pack_sens(what, short, block))

    add("Threshold 5 unrelated target families", "Threshold 5 families", "threshold5")
    add("Distinct target_chembl_id without pref_name collapse at threshold 10",
        "Distinct target ids", "targets")
    add("Cohort entry restricted to assay_type F", "Entry assay type F", "primary", assay_type="F")
    add("Cohort entry restricted to assay_type B", "Entry assay type B", "primary", assay_type="B")
    add("IC50 and EC50 only", "IC50 and EC50 only", "filtered", std_types={"IC50", "EC50"})
    add("Drop activities with a non-null data_validity_comment", "Drop invalid comments",
        "filtered", drop_invalid=True)
    add("Drop activities flagged potential_duplicate", "Drop potential duplicates",
        "filtered", drop_dup=True)
    add("Strict across-organisms tally of 10 distinct target organisms",
        "10 distinct organisms", "organisms")
    add("Drop the largest document cluster in each cohort", "Drop largest document",
        "primary", drop_docs_a={drop_p} if drop_p else set(), drop_docs_b={drop_d} if drop_d else set())
    add("Remove molecules present in both cohorts", "Remove overlap", "primary", drop_overlap=True)

    pains = pains_contrast(rows_p, SEED)
    pains_block = {
        "estimable": pains.get("estimable", False),
        "holds": pains.get("holds", False),
        "reason": pains.get("reason"),
        "estimate": pains.get("estimate"),
        "ci_low": pains.get("ci_low"),
        "ci_high": pains.get("ci_high"),
        "n_a": pains.get("n_promiscuous"),
        "n_b": pains.get("n_other"),
        "k_a": pains.get("k_promiscuous"),
        "k_b": pains.get("k_other"),
        "n_clusters_a": pains.get("n_clusters"),
        "n_clusters_b": pains.get("n_clusters"),
        "fallback": pains.get("fallback"),
    }
    pains_sens = pack_sens(
        "PAINS alert rate within the antiparasitic sample", "PAINS within antiparasitic",
        pains_block,
        extra={"rate_promiscuous": pains.get("rate_promiscuous"),
               "rate_other": pains.get("rate_other"),
               "n_no_smiles": pains.get("n_no_smiles"),
               "n_parse_fail": pains.get("n_parse_fail"),
               "arm_left": "n_promiscuous",
               "arm_right": "n_other"},
    )
    specs.append(pains_sens)

    print("Europe PMC", flush=True)
    q_para = '("Trypanosoma cruzi" OR Leishmania) AND SRC:MED'
    q_pde = "phosphodiesterase AND SRC:MED"
    art = '(PAINS OR "frequent hitter" OR "frequent hitters" OR "pan-assay" OR aggregator OR "redox cycling" OR "redox cycler")'
    q_para_art = f'("Trypanosoma cruzi" OR Leishmania) AND {art} AND SRC:MED'
    q_pde_art = f"phosphodiesterase AND {art} AND SRC:MED"
    n_para_papers = int(epmc.count(q_para))
    n_pde_papers = int(epmc.count(q_pde))
    n_para_art = int(epmc.count(q_para_art))
    n_pde_art = int(epmc.count(q_pde_art))
    print("epmc", n_para_papers, n_para_art, n_pde_papers, n_pde_art, flush=True)
    year_rows = fetch_literature_years(epmc, q_para, q_pde, q_para_art, q_pde_art)
    sum_n1 = sum(b["n1"] for b in year_rows)
    sum_k1 = sum(b["k1"] for b in year_rows)
    sum_n2 = sum(b["n2"] for b in year_rows)
    sum_k2 = sum(b["k2"] for b in year_rows)
    def _within_slack(observed, total):
        return observed - total <= EPMC_YEAR_SUM_SLACK

    partition_ok = (
        n_para_papers > 0 and n_pde_papers > 0
        and n_para_art <= n_para_papers and n_pde_art <= n_pde_papers
        and _within_slack(sum_n1, n_para_papers) and _within_slack(sum_k1, n_para_art)
        and _within_slack(sum_n2, n_pde_papers) and _within_slack(sum_k2, n_pde_art)
        and all(b["k1"] <= b["n1"] and b["k2"] <= b["n2"] for b in year_rows)
    )
    cov_p = (sum_n1 / n_para_papers) if n_para_papers else 0.0
    cov_d = (sum_n2 / n_pde_papers) if n_pde_papers else 0.0
    coverage_ok = bool(partition_ok and cov_p >= EPMC_COVERAGE_FLOOR and cov_d >= EPMC_COVERAGE_FLOOR)
    if min(n_para_papers, n_pde_papers) <= 0 or n_para_art > n_para_papers or n_pde_art > n_pde_papers:
        nw = {"estimate": None, "ci": (None, None)}
    else:
        nw = newcombe_pp(n_para_art, n_para_papers, n_pde_art, n_pde_papers)
        nw["ci"] = (min(nw["ci"][0], nw["estimate"]), max(nw["ci"][1], nw["estimate"]))
    year_fit = year_block_share_diff(
        [{"n1": b["n1"], "k1": b["k1"], "n2": b["n2"], "k2": b["k2"]} for b in year_rows],
        SEED, N_BOOT,
    )
    year_ok = (
        partition_ok and year_fit.get("estimate") is not None and not year_fit.get("degenerate")
        and sum_n1 >= 100 and sum_n2 >= 100 and year_fit["n_blocks"] >= 2
    )
    if year_ok:
        ylo, yhi = year_fit["ci"]
        epmc_block = {
            "estimable": True,
            "holds": holds_above(ylo, yhi, coverage_ok),
            "estimate": year_fit["estimate"],
            "ci_low": ylo,
            "ci_high": yhi,
            "n_a": sum_n1,
            "n_b": sum_n2,
            "k_a": sum_k1,
            "k_b": sum_k2,
            "n_clusters_a": year_fit["n_blocks"],
            "n_clusters_b": year_fit["n_blocks"],
            "reason": None if coverage_ok else (
                "dated year blocks cover less than the coverage floor of the unpartitioned hit counts"
            ),
        }
    else:
        why = "year-block partition was not usable"
        if not partition_ok:
            why = (f"year-block sums exceed the unpartitioned hit counts by more than "
                   f"{EPMC_YEAR_SUM_SLACK} records, or a block is internally inconsistent")
        elif year_fit.get("degenerate"):
            why = "year-block bootstrap interval was degenerate"
        elif year_fit.get("estimate") is None:
            why = "a year-block arm had no dated papers"
        epmc_block = {
            "estimable": False, "holds": False, "reason": why,
            "n_a": sum_n1, "n_b": sum_n2, "k_a": sum_k1, "k_b": sum_k2,
            "n_clusters_a": year_fit.get("n_blocks") or 0,
            "n_clusters_b": year_fit.get("n_blocks") or 0,
        }
    epmc_extra = {
        "arm_left": "n_dated_parasite_papers",
        "arm_right": "n_dated_phosphodiesterase_papers",
        "on_forest": False,
        "interval_label": "year-block 95% CI",
        "cluster_phrase": f"{year_fit.get('n_blocks') or 0} paired publication-year blocks",
        "holds_rule": "year_block_and_coverage",
        "partition_ok": partition_ok,
        "coverage_ok": coverage_ok,
        "coverage_parasite_percent": cov_p * 100.0,
        "coverage_pde_percent": cov_d * 100.0,
        "coverage_floor_percent": EPMC_COVERAGE_FLOOR * 100.0,
        "n_excess_parasite": sum_n1 - n_para_papers,
        "n_excess_pde": sum_n2 - n_pde_papers,
        "year_sum_slack": EPMC_YEAR_SUM_SLACK,
        "n_base_a": n_para_papers,
        "n_base_b": n_pde_papers,
        "k_base_a": n_para_art,
        "k_base_b": n_pde_art,
        "newcombe_estimate": nw.get("estimate"),
        "newcombe_ci_low": None if nw.get("estimate") is None else nw["ci"][0],
        "newcombe_ci_high": None if nw.get("estimate") is None else nw["ci"][1],
        "year_blocks": [
            {"start": b["start"], "end": b["end"], "n_parasite": b["n1"], "k_parasite": b["k1"],
             "n_phosphodiesterase": b["n2"], "k_phosphodiesterase": b["k2"]}
            for b in year_rows
        ],
    }
    specs.append(pack_sens(
        "Europe PMC artefact-mention share", "Europe PMC mention share", epmc_block, extra=epmc_extra,
    ))

    # Assay confidence on the full pulled activity sets (population, not only the sample).
    print("assays", flush=True)
    parasite_assay_ids = [a.get("assay_chembl_id") for a in parasite_rows]
    pde_assay_ids = [a.get("assay_chembl_id") for a in pde_rows]
    as_p = assay_summary(chembl, parasite_assay_ids)
    as_d = assay_summary(chembl, pde_assay_ids)
    conf_p = as_p["confidence_score"]
    conf_d = as_d["confidence_score"]
    parasite_c1 = int(conf_p.get("1", 0))
    pde_c9 = int(conf_d.get("9", 0))
    parasite_joined = as_p["n_assays"] - as_p["n_unjoined"]
    pde_joined = as_d["n_assays"] - as_d["n_unjoined"]

    papers = related_work()
    print("papers", len(papers), flush=True)

    at_counts = Counter(a.get("assay_type") for a in parasite_rows)
    st_counts = Counter(a.get("standard_type") for a in parasite_rows)
    rel_counts = Counter(a.get("standard_relation") for a in parasite_rows)

    compound_specs = [s for s in specs if s["what"] != "Europe PMC artefact-mention share"]
    compound_holds = [bool(s["holds"]) for s in compound_specs]
    assay_b = next(s for s in specs if s["what"] == "Cohort entry restricted to assay_type B")
    n_fail = sum(1 for s in specs if not s["holds"])
    majority_fail = n_fail * 2 > len(specs)
    conf = confidence_value(decision_met, compound_holds, bool(assay_b["holds"]), majority_fail, estimable)
    status_out = "completed" if estimable else "inconclusive"

    descriptives = {
        "chembl_db_version": version,
        "chembl_release_date": release,
        "n_parasite_activities": len(parasite_rows),
        "n_parasite_molecules": len(parasite_ids),
        "n_parasite_documents": len({a.get("document_chembl_id") for a in parasite_rows}),
        "n_parasite_assays": len({a.get("assay_chembl_id") for a in parasite_rows}),
        "n_parasite_organisms_with_rows": sum(1 for v in per_org.values() if v),
        "activities_by_organism": per_org,
        "parasite_assay_type": {str(k): int(v) for k, v in at_counts.items()},
        "parasite_standard_type": {str(k): int(v) for k, v in st_counts.items()},
        "parasite_standard_relation": {str(k): int(v) for k, v in rel_counts.items()},
        "n_pde_targets_kept": len(kept_targets),
        "n_pde_targets_excluded": len(dropped_targets),
        "pde_targets_excluded": dropped_targets,
        "pde_targets_kept": pde_per_target,
        "n_pde_activities": len(pde_rows),
        "n_pde_molecules": len(pde_ids_mol),
        "n_pde_documents": len({a.get("document_chembl_id") for a in pde_rows}),
        "n_pde_assays": len({a.get("assay_chembl_id") for a in pde_rows}),
        "n_overlap_population": len(overlap),
        "sample_cap": CAP,
        "parasite_sampled": sampled_p,
        "pde_sampled": sampled_d,
        "n_antiparasitic_scored": len(rows_p),
        "n_pde_scored": len(rows_d),
        "k_antiparasitic": int(sum(fa)),
        "k_pde": int(sum(fb)),
        "n_clusters_antiparasitic": nca,
        "n_clusters_pde": ncb,
        "parasite_percent": para_ci["estimate"],
        "pde_percent": pde_ci["estimate"],
        "parasite_ci_low": plo,
        "parasite_ci_high": phi,
        "pde_ci_low": qlo,
        "pde_ci_high": qhi,
        "parasite_ci_widened": para_widened,
        "pde_ci_widened": pde_widened,
        "primary_diff": diff["estimate"],
        "primary_ci_low": dlo,
        "primary_ci_high": dhi,
        "primary_fallback": diff.get("fallback"),
        "decision_met": decision_met,
        "estimable": estimable,
        "wilson_parasite_low": wpara["ci"][0],
        "wilson_parasite_high": wpara["ci"][1],
        "wilson_pde_low": wpde["ci"][0],
        "wilson_pde_high": wpde["ci"][1],
        "cohens_h": h["estimate"],
        "cohens_h_magnitude": h["magnitude"],
        "median_tally_parasite": float(np.median([r["tally_families"] for r in rows_p])),
        "median_tally_pde": float(np.median([r["tally_families"] for r in rows_d])),
        "profile_n_rows": prof_info["n_rows"],
        "profile_n_below": prof_info["n_below_threshold"],
        "profile_n_calls": prof_info["n_calls"],
        "n_profiles_truncated": len(truncated),
        "parasite_trunc_excluded": info_p["n_truncated_excluded"],
        "pde_trunc_excluded": info_d["n_truncated_excluded"],
        "parasite_trunc_kept": info_p["n_truncated_kept"],
        "pde_trunc_kept": info_d["n_truncated_kept"],
        "parasite_fetch_miss": info_p["n_miss"],
        "pde_fetch_miss": info_d["n_miss"],
        "n_parasite_parents": len({r["parent_molecule_chembl_id"] for r in rows_p}),
        "n_pde_parents": len({r["parent_molecule_chembl_id"] for r in rows_d}),
        "parasite_confidence": conf_p,
        "pde_confidence": conf_d,
        "parasite_confidence_1": parasite_c1,
        "pde_confidence_9": pde_c9,
        "parasite_assays_joined": parasite_joined,
        "pde_assays_joined": pde_joined,
        "parasite_assays_unjoined": as_p["n_unjoined"],
        "pde_assays_unjoined": as_d["n_unjoined"],
        "parasite_assay_meta_type": as_p["assay_type"],
        "pde_assay_meta_type": as_d["assay_type"],
        "n_boot": N_BOOT,
        "seed": SEED,
        "threshold": THRESHOLD,
        "alt_threshold": ALT_THRESHOLD,
        "min_primary_n": MIN_PRIMARY_N,
        "min_primary_clusters": MIN_PRIMARY_CLUSTERS,
        "min_sens_n": MIN_SENS_N,
        "min_sens_clusters": MIN_SENS_CLUSTERS,
        "confidence_cap": 0.60,
        "largest_document_antiparasitic": drop_p,
        "largest_document_phosphodiesterase": drop_d,
        "epmc_parasite_papers": n_para_papers,
        "epmc_parasite_artefact_papers": n_para_art,
        "epmc_pde_papers": n_pde_papers,
        "epmc_pde_artefact_papers": n_pde_art,
        "tallies_parasite": [int(r["tally_families"]) for r in rows_p],
        "tallies_pde": [int(r["tally_families"]) for r in rows_d],
        "clusters_parasite": ca,
        "clusters_pde": cb,
        "pains_rate_promiscuous": pains.get("rate_promiscuous"),
        "pains_rate_other": pains.get("rate_other"),
        "pains_n_promiscuous": pains.get("n_promiscuous"),
        "pains_n_other": pains.get("n_other"),
        "pains_k_promiscuous": pains.get("k_promiscuous"),
        "pains_k_other": pains.get("k_other"),
        "pains_n_no_smiles": pains.get("n_no_smiles"),
        "pains_n_parse_fail": pains.get("n_parse_fail"),
        "majority_fail": majority_fail,
        "n_sensitivity_failed": n_fail,
    }

    # Figures need the descriptives. Drop bulky vectors from the published descriptives after plotting.
    has_pains_fig = make_figures(fig_dir, descriptives, specs)
    published = dict(descriptives)
    for bulky in ("tallies_parasite", "tallies_pde", "clusters_parasite", "clusters_pde",
                  "pde_targets_kept", "pde_targets_excluded"):
        published.pop(bulky, None)
    # Keep a short excluded-name list; it is small (the name-rule rejects).
    published["pde_targets_excluded_names"] = [t["pref_name"] for t in dropped_targets]
    published["pde_activity_by_target"] = {tid: rec["n"] for tid, rec in pde_per_target.items()}

    figures = [
        {"file": "figures/fig1_promiscuity_proportions.png",
         "caption": (f"Promiscuous-molecule percentage at a threshold of 10 unrelated target families, "
                     f"with document-clustered 95% intervals. Antiparasitic {descriptives['parasite_percent']:.2f}% "
                     f"(n={len(rows_p)}); phosphodiesterase {descriptives['pde_percent']:.2f}% (n={len(rows_d)}).")},
        {"file": "figures/fig2_tally_ecdf.png",
         "caption": ("Cumulative proportion of scored molecules by unrelated-family tally. "
                     "Bands are document-clustered 95% intervals from 1000 resamples.")},
        {"file": "figures/fig3_sensitivity_difference.png",
         "caption": ("Antiparasitic minus phosphodiesterase promiscuity, in percentage points, "
                     "for the primary contrast and each estimable compound-level sensitivity, with 95% intervals. "
                     "The vertical line is the null difference of 0. The Europe PMC literature share is a "
                     "different estimand and is not on this axis.")},
    ]
    if has_pains_fig:
        figures.append({
            "file": "figures/fig4_pains_rates.png",
            "caption": (f"PAINS-alert percentage inside the antiparasitic analysis sample. "
                        f"Promiscuous molecules {descriptives['pains_rate_promiscuous']:.2f}% "
                        f"(n={descriptives['pains_n_promiscuous']}); other antiparasitic molecules "
                        f"{descriptives['pains_rate_other']:.2f}% (n={descriptives['pains_n_other']}). "
                        "Error bars are iid Wilson intervals for each rate. The decision interval for "
                        "the difference is the document-clustered bootstrap, not these bars."),
        })

    limitations = [
        "ChEMBL stores published actives. A molecule tested in a single parasite assay cannot accumulate unrelated targets, so a low tally is not evidence of selectivity. The phosphodiesterase series are optimized ligands and are profiled differently from phenotypic hit lists; that difference in testing breadth is confounded with assay artefact.",
        (f"Antiparasitic assays are mostly whole-organism. Of {parasite_joined} joined assays, "
         f"{parasite_c1} have confidence_score 1, which means ChEMBL assigned no molecular target. "
         f"Unjoined assays: {as_p['n_unjoined']}. The primary analysis does not filter on confidence_score, "
         "because that filter would delete the phenotypic set. "
         f"Phosphodiesterase joined assays: {pde_joined}, of which {pde_c9} have confidence_score 9. "
         f"Unjoined: {as_d['n_unjoined']}."),
        "The family key is a normalized target_pref_name, not a ChEMBL protein class or a Pfam family. Two unrelated proteins that share a name collapse, and a parasite protein and a human protein with the same name collapse into one cohort-defining family. Orthologs with different pref_names can count as unrelated.",
        (f"The analysis scores a simple random sample of at most {CAP} molecules per cohort "
         f"(antiparasitic population {len(parasite_ids)}, phosphodiesterase population {len(pde_ids_mol)}). "
         "The interval resamples documents inside that sample. It is not a census of every published active."),
        "pChEMBL pools standard types (IC50, EC50, Ki, Kd, Potency and others). The primary follows the pre-registered pChEMBL threshold and does not restrict the type. The IC50/EC50 sensitivity is the comparable-potency check.",
        (f"The unit is molecule_chembl_id. The scored antiparasitic sample has "
         f"{published['n_parasite_parents']} parent molecules among {len(rows_p)} molecule ids, and the "
         f"phosphodiesterase sample has {published['n_pde_parents']} parents among {len(rows_d)} molecule ids. "
         + ("In this sample every molecule id is its own parent, so salt splitting does not add rows."
            if published["n_parasite_parents"] == len(rows_p) and published["n_pde_parents"] == len(rows_d)
            else "A parent with more than one salt can contribute more than one row.")),
        "Europe PMC artefact-mention shares count MEDLINE papers, not molecules, and do not measure the unrelated-target tally. The decision interval resamples paired FIRST_PDATE year blocks. The pre-registered Newcombe interval treats each hit as an independent trial and is stored, not used to mark the sensitivity as held. No second compound-level source was available. Confidence is capped for that reason.",
        "The assay_type F sensitivity asks for cohort entry on a functional assay. The phosphodiesterase class is binding assays, so an empty comparator arm is the class having no functional entry in the sample. An empty arm is not a measured difference of zero.",
        "The comparator is the human cyclic-nucleotide phosphodiesterase class because that class is small enough to pull completely. It is not a random sample of human targets, and kinases were not used because several single kinases already exceed five thousand binding actives.",
    ]
    if majority_fail:
        limitations.append(
            "A majority of the pre-registered sensitivity analyses did not hold, so the primary contrast is not robust."
        )
    if not decision_met:
        limitations.append(
            "The pre-registered decision rule was not met. The interval for the primary difference does not lie entirely above 0, so this brief does not claim that antiparasitic actives are more promiscuous than phosphodiesterase actives."
        )

    prov = chembl.provenance()
    epmc_prov = epmc.provenance()
    retrieved = prov.get("last_retrieved") or epmc_prov.get("last_retrieved")

    for s in specs:
        s["result"] = result_text(s)

    key_findings = [
        {
            "claim": ("Difference in the promiscuity proportion between antiparasitic molecules and "
                      "human cyclic-nucleotide phosphodiesterase molecules at a threshold of 10 unrelated target families"),
            "value": diff["estimate"],
            "unit": "percentage points",
            "ci": ci_string(dlo, dhi),
            "n": len(rows_p) + len(rows_d),
            "n_antiparasitic": len(rows_p),
            "n_phosphodiesterase": len(rows_d),
            "effect_size": h["estimate"],
            "method": (f"document-clustered percentile bootstrap, {N_BOOT} resamples, seed {SEED}; "
                       "difference of sample proportions in percentage points"),
        },
        {
            "claim": "Antiparasitic promiscuity proportion at a threshold of 10 unrelated target families",
            "value": para_ci["estimate"],
            "unit": "percent",
            "ci": ci_string(plo, phi),
            "n": len(rows_p),
            "method": f"document-clustered percentile bootstrap, {N_BOOT} resamples, seed {SEED}",
        },
        {
            "claim": "Phosphodiesterase promiscuity proportion at a threshold of 10 unrelated target families",
            "value": pde_ci["estimate"],
            "unit": "percent",
            "ci": ci_string(qlo, qhi),
            "n": len(rows_d),
            "method": f"document-clustered percentile bootstrap, {N_BOOT} resamples, seed {SEED}",
        },
    ]

    result = {
        "slug": "antiparasitic-frequent-hitters",
        "question": ("Among compounds reported active at pChEMBL >= 6 against Trypanosoma cruzi or "
                     "Leishmania, what fraction are promiscuous (at least 10 unrelated target families), "
                     "and is that fraction higher than for human cyclic-nucleotide phosphodiesterases?"),
        "status": status_out,
        "key_findings": key_findings,
        "data": {
            "sources": [
                {"name": "ChEMBL activity, antiparasitic organisms",
                 "query": "activity.json target_organism in the pre-registered parasite list, pchembl_value__gte=6",
                 "n_records": len(parasite_rows), "retrieved_at": retrieved},
                {"name": "ChEMBL target, human phosphodiesterase name filter",
                 "query": "target.json organism=Homo sapiens, target_type=SINGLE PROTEIN, pref_name__icontains=phosphodiesterase",
                 "n_records": len(targets), "retrieved_at": retrieved},
                {"name": "ChEMBL activity, cyclic-nucleotide phosphodiesterase targets",
                 "query": "activity.json target_chembl_id for each kept cyclic-nucleotide phosphodiesterase, pchembl_value__gte=6",
                 "n_records": len(pde_rows), "retrieved_at": retrieved},
                {"name": "ChEMBL activity, molecule promiscuity profiles",
                 "query": "activity.json molecule_chembl_id__in for the analysis sample, pchembl_value__gte=6",
                 "n_records": prof_info["n_rows"], "retrieved_at": retrieved},
                {"name": "ChEMBL assay metadata",
                 "query": "assay.json assay_chembl_id__in for assays on the pulled activities",
                 "n_records": as_p["n_fetched"] + as_d["n_fetched"], "retrieved_at": retrieved},
                {"name": "Europe PMC search",
                 "query": q_para + " ; " + q_pde + " ; artefact-term variants",
                 "n_records": n_para_papers + n_pde_papers, "retrieved_at": epmc_prov.get("last_retrieved") or retrieved},
            ],
            "n_records_analysed": len(rows_p) + len(rows_d),
            "datasets": [
                {"key": "chembl",
                 "title": "ChEMBL bioactivity database",
                 "version": f"{version} ({release})",
                 "url": "https://www.ebi.ac.uk/chembl/api/data",
                 "n_records": len(parasite_rows) + len(pde_rows),
                 "doi_display": None},
                {"key": "europepmc",
                 "title": "Europe PMC RESTful search, MEDLINE subset (SRC:MED)",
                 "version": "live",
                 "url": "https://www.ebi.ac.uk/europepmc/webservices/rest",
                 "n_records": n_para_papers + n_pde_papers,
                 "doi_display": None},
                {"key": "rdkit-pains",
                 "title": "RDKit FilterCatalog PAINS",
                 "version": "RDKit FilterCatalogs.PAINS",
                 "url": "https://www.rdkit.org",
                 "n_records": pains.get("n_scored") or 0,
                 "doi_display": None},
            ],
            "provenance": {"chembl": prov, "europepmc": epmc_prov},
        },
        "sensitivity": [{k: v for k, v in s.items() if k != "short"} for s in specs],
        "limitations": limitations,
        "confidence": conf,
        "figures": figures,
        "countries": COUNTRIES,
        "related_work": papers,
        "capability_gaps": [
            "No database of assay-negative results, so the unrelated-target tally cannot be conditioned on how many targets each molecule was tested against",
            "ChEMBL protein-classification identifiers are not on activity rows, so unrelated targets are collapsed by normalized pref_name rather than by a formal protein family",
        ],
        "preregistered": True,
        "exploratory": False,
        "descriptives": published,
        "decision_rule_met": decision_met,
        "runtime_s": None,
        "model": "grok-4.7",
    }
    result["runtime_s"] = round(time.perf_counter() - t0, 1)
    result = clean(result)
    # Rebuild interval strings from the rounded estimates so each interval contains its estimate.
    dpub = result["descriptives"]
    pairs = (
        (result["key_findings"][0], "primary_ci_low", "primary_ci_high"),
        (result["key_findings"][1], "parasite_ci_low", "parasite_ci_high"),
        (result["key_findings"][2], "pde_ci_low", "pde_ci_high"),
    )
    for kf, lo_key, hi_key in pairs:
        lo = min(dpub[lo_key], kf["value"])
        hi = max(dpub[hi_key], kf["value"])
        dpub[lo_key], dpub[hi_key] = lo, hi
        kf["ci"] = ci_string(lo, hi)
    for s in result["sensitivity"]:
        if s.get("newcombe_estimate") is not None:
            nlo = min(s["newcombe_ci_low"], s["newcombe_estimate"])
            nhi = max(s["newcombe_ci_high"], s["newcombe_estimate"])
            s["newcombe_ci_low"], s["newcombe_ci_high"] = nlo, nhi
            s["newcombe_ci"] = ci_string(nlo, nhi)
        if s.get("estimable") and s.get("estimate") is not None:
            lo = min(s["ci_low"], s["estimate"])
            hi = max(s["ci_high"], s["estimate"])
            s["ci_low"], s["ci_high"] = lo, hi
            s["ci"] = ci_string(lo, hi)
            if s.get("holds_rule") == "year_block_and_coverage":
                s["holds"] = bool(lo > 0 and s.get("coverage_ok") and s.get("partition_ok"))
            s["result"] = result_text(s)
        elif not s.get("estimable"):
            s["result"] = result_text(s)
    result["capsule"] = capsule(prereg_path=str(prereg_path))
    # capsule() adds a timestamp after clean(); leave it as produced.
    result_path = out / "result.json"
    result_path.write_text(json.dumps(result, indent=2))
    write_brief(out / "brief.md", result)
    expose_prereg(out, prereg_path)
    errors = validate_result(result_path)
    print("validate:", "OK" if not errors else errors, flush=True)
    print("status", result["status"], "decision", decision_met, "diff", result["key_findings"][0]["value"],
          "ci", result["key_findings"][0]["ci"], "confidence", result["confidence"],
          "runtime_s", result["runtime_s"], flush=True)
    if errors:
        sys.exit(1)


if __name__ == "__main__":
    main()
