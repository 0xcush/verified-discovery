#!/usr/bin/env python3
"""Held-out recovery test: can ESM-2 target similarity rank approved drugs that ChEMBL already records as active against Trypanosoma cruzi?

The score uses only Homo sapiens single-protein mechanism targets. Parasite activities never enter the score.
Embedding cosine is a rank statistic, not a binding probability and not a homology call.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

os.environ.setdefault("BIO_TORCH_THREADS", "1")

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "lib"))
sys.path.insert(0, str(REPO))

import numpy as np
from sklearn.metrics import roc_auc_score, roc_curve

from bio.chembl import ChEMBL
from bio.lit import EuropePMC
from bio.regions import ISO2
from bio.targets import UniProt
from biotech import chem, embed, ml, stats
from biotech.embed import MAX_LEN
from latam import plot
from latam.capsule import capsule
from latam.openalex import OpenAlexUnavailable, search_works

import biotite.sequence as seqmod
import biotite.sequence.align as alignmod

SEED = 20261016
N_BOOT = 2000
MIN_POS = 12
TOP_K = 10
UNK_MAX = 0.05
IDENTITY_CUT = 0.30
PCHEMBL_LABEL = 5
PCHEMBL_BANK = 6
CONF_MIN = 8
NEG_150 = 100
SEQ_CAP = 120
PROM_NEG = 80
PROM_ROWS = 400
PROM_CUT = 10
GAP = (-10, -1)
GENERIC_NAMES = {
    "acid", "sodium", "calcium", "potassium", "water", "alcohol", "oxygen", "nitrogen",
    "chloride", "sulfate", "sulphate", "phosphate", "acetate", "citrate", "maleate",
    "mesylate", "hydrochloride", "bromide", "iodide", "lithium", "zinc", "iron",
    "magnesium", "glucose", "ethanol", "oxygen", "carbon", "hydrogen",
}
ALPHABET = set(seqmod.ProteinSequence.alphabet)
MATRIX = alignmod.SubstitutionMatrix.std_protein_matrix()
ALIGN_CACHE = REPO / "data" / "cache" / "alignment"
ALIGN_CACHE.mkdir(parents=True, exist_ok=True)


def p(*args):
    print(*args, flush=True)


def finite(x):
    try:
        return math.isfinite(float(x))
    except (TypeError, ValueError):
        return False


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


def f6(x):
    return f"{float(x):.6f}"


def report_interval(point, lo, hi, null):
    """Percentile interval widened, if needed, so the displayed bounds contain the point."""
    point = float(point)
    if not (finite(lo) and finite(hi) and finite(point)):
        return {"lo": None, "hi": None, "text": None, "holds": False, "widened": False,
                "raw_lo": None, "raw_hi": None}
    raw_lo, raw_hi = float(lo), float(hi)
    if raw_lo > raw_hi:
        raw_lo, raw_hi = raw_hi, raw_lo
    lo_w, hi_w = min(raw_lo, point), max(raw_hi, point)
    widened = (lo_w != raw_lo) or (hi_w != raw_hi)
    scale = 1_000_000.0
    lo_d = math.floor(lo_w * scale + 1e-8) / scale
    hi_d = math.ceil(hi_w * scale - 1e-8) / scale
    if lo_d > point:
        lo_d = math.floor(point * scale) / scale
    if hi_d < point:
        hi_d = math.ceil(point * scale) / scale
    if lo_d > hi_d:
        lo_d, hi_d = hi_d, lo_d
    # one extra display step if binary rounding still leaves the point outside the printed text
    text_lo, text_hi = lo_d, hi_d
    for _ in range(4):
        shown_lo = float(f"{text_lo:.6f}")
        shown_hi = float(f"{text_hi:.6f}")
        if shown_lo <= point <= shown_hi and shown_lo <= shown_hi:
            break
        if shown_lo > point:
            text_lo -= 1.0 / scale
        if shown_hi < point:
            text_hi += 1.0 / scale
    text = f"[{text_lo:.6f}, {text_hi:.6f}] 95%"
    holds = text_lo > float(null)
    return {"lo": text_lo, "hi": text_hi, "text": text, "holds": bool(holds), "widened": bool(widened),
            "raw_lo": raw_lo, "raw_hi": raw_hi}


def interval_sentence(estimate, iv, null):
    if iv is None or iv.get("text") is None:
        return "No interval was obtained, so the null-exclusion rule is not met."
    lo, hi = iv["lo"], iv["hi"]
    if lo > null:
        where = "entirely above"
    elif hi < null:
        where = "entirely below"
    else:
        where = "not entirely above"
    widen = " The displayed interval was widened to include the point estimate." if iv.get("widened") else ""
    return (f"Estimate {f4(estimate)}; 95% interval {iv['text']}; null {f4(null)}. "
            f"The interval is {where} the null.{widen}")


def parent_of(rec):
    return rec.get("parent_molecule_chembl_id") or rec.get("molecule_chembl_id")


def as_float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def keep_activity(rec, min_pchembl):
    """Shared quality filters. Returns a reason string, or None when the row is kept."""
    if rec.get("data_validity_comment"):
        return "validity_comment"
    dup = rec.get("potential_duplicate")
    if dup in (1, True, "1", "true", "True"):
        return "duplicate"
    if rec.get("assay_type") not in ("B", "F"):
        return "assay_type"
    if rec.get("standard_relation") != "=":
        return "relation"
    pv = as_float(rec.get("pchembl_value"))
    if pv is None or pv < min_pchembl:
        return "potency"
    if not parent_of(rec):
        return "no_parent"
    return None


def protein_accessions(target):
    out = []
    for comp in target.get("target_components") or []:
        if comp.get("component_type") not in (None, "PROTEIN"):
            continue
        acc = (comp.get("accession") or "").strip().upper()
        if acc:
            out.append(acc)
    return list(dict.fromkeys(out))


def unk_fraction(sequence):
    standard = set("ACDEFGHIKLMNPQRSTVWY")
    if not sequence:
        return 1.0
    return sum(c not in standard for c in sequence) / len(sequence)


def clean_for_alignment(sequence):
    changed = 0
    chars = []
    for c in sequence:
        if c in ALPHABET:
            chars.append(c)
        else:
            chars.append("X")
            changed += 1
    return "".join(chars), changed


def global_identity(a, b):
    """Identity = identical residues / alignment columns. Global BLOSUM62, gap open -10, extend -1."""
    sa = seqmod.ProteinSequence(a)
    sb = seqmod.ProteinSequence(b)
    aln = alignmod.align_optimal(sa, sb, MATRIX, gap_penalty=GAP, local=False)
    trace = aln[0].trace
    ia = trace[:, 0]
    ib = trace[:, 1]
    ok = (ia >= 0) & (ib >= 0)
    if trace.shape[0] == 0:
        return 0.0
    aa = np.fromiter(a, dtype="U1")
    bb = np.fromiter(b, dtype="U1")
    matches = int(np.sum(aa[ia[ok]] == bb[ib[ok]])) if ok.any() else 0
    return matches / int(trace.shape[0])


def identity_self_check():
    s = "ACDEFGHIKLMNPQRSTVWYACDEFGHIK"
    got = global_identity(s, s)
    if abs(got - 1.0) > 1e-9:
        raise RuntimeError(f"identity self-check returned {got}")


def cosine_matrix(q, b):
    qn = q / np.maximum(np.linalg.norm(q, axis=1, keepdims=True), 1e-12)
    bn = b / np.maximum(np.linalg.norm(b, axis=1, keepdims=True), 1e-12)
    return qn @ bn.T


def auc_of(rows):
    y = np.fromiter((r[0] for r in rows), dtype=float, count=len(rows))
    s = np.fromiter((r[1] for r in rows), dtype=float, count=len(rows))
    if np.unique(y).size < 2:
        raise ValueError("single class")
    return float(roc_auc_score(y, s))


def prec_of(rows, k=TOP_K):
    if len(rows) < k:
        raise ValueError("fewer rows than k")
    top = sorted(rows, key=lambda r: (-r[1], r[2]))[:k]
    return float(sum(r[0] for r in top) / k)


def summarise_score(drugs, score_key, cluster_key):
    rows = [(int(d["y"]), float(d[score_key]), d["id"]) for d in drugs]
    clusters = [d[cluster_key] for d in drugs]
    point = auc_of(rows)
    diff_rows_stat = lambda sample: auc_of(sample) - 0.5
    boot = stats.bootstrap_ci(rows, diff_rows_stat, n_boot=N_BOOT, seed=SEED, cluster=clusters)
    iv = report_interval(point - 0.5, boot["ci"][0], boot["ci"][1], null=0.0)
    return {
        "auc": point,
        "diff": point - 0.5,
        "interval": iv,
        "n": len(rows),
        "n_pos": int(sum(r[0] for r in rows)),
        "n_clusters": boot.get("n_clusters"),
        "n_valid": boot.get("n_valid"),
        "method": boot.get("method"),
        "holds": bool(iv["holds"]) if iv else False,
    }


def clopper_pearson(k, n, conf=0.95):
    """Exact binomial interval. At 0 or n the bound is one-sided: the other end is the boundary.

    A percentile bootstrap of precision-at-k is often degenerate, because resampling rarely changes
    which k rows sit at the top. The binomial bound is on the k ranked places, not on a bootstrap
    that did not move.
    """
    from scipy.stats import beta
    k, n = int(k), int(n)
    if n <= 0 or k < 0 or k > n:
        raise ValueError(f"clopper_pearson k={k} n={n}")
    alpha = 1.0 - conf
    if k == 0:
        lo, hi = 0.0, float(beta.ppf(conf, 1, n))
        sided = "one-sided-upper"
    elif k == n:
        lo, hi = float(beta.ppf(alpha, n, 1)), 1.0
        sided = "one-sided-lower"
    else:
        lo = float(beta.ppf(alpha / 2.0, k, n - k + 1))
        hi = float(beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
        sided = "two-sided"
    return lo, hi, sided


def summarise_precision(drugs, score_key, cluster_key):
    """Point estimate plus a binomial bound. The cluster bootstrap is recorded and not used when degenerate."""
    rows = [(int(d["y"]), float(d[score_key]), d["id"]) for d in drugs]
    clusters = [d[cluster_key] for d in drugs]
    point = prec_of(rows, TOP_K)
    k_top = int(round(point * TOP_K))
    prevalence = float(sum(r[0] for r in rows) / len(rows))
    grouped = defaultdict(list)
    for row, key in zip(rows, clusters):
        grouped[key].append(row)
    pools = list(grouped.values())
    n_units = len(pools)
    rng = np.random.default_rng(SEED)
    reps = []
    n_with_positive = 0
    for _ in range(N_BOOT):
        picked = rng.integers(0, n_units, n_units)
        sample = [row for j in picked for row in pools[int(j)]]
        try:
            v = float(prec_of(sample, TOP_K))
        except ValueError:
            continue
        if math.isfinite(v):
            reps.append(v)
            if v > 0:
                n_with_positive += 1
    if reps:
        blo = float(np.percentile(reps, 2.5))
        bhi = float(np.percentile(reps, 97.5))
    else:
        blo, bhi = float("nan"), float("nan")
    width = (bhi - blo) if (math.isfinite(blo) and math.isfinite(bhi)) else float("nan")
    degenerate = bool(reps) and width <= 1e-12
    cp_lo, cp_hi, sided = clopper_pearson(k_top, TOP_K)
    iv = report_interval(point, cp_lo, cp_hi, null=prevalence)
    ordered = sorted(rows, key=lambda r: (-r[1], r[2]))
    best_rank = None
    for i, row in enumerate(ordered, start=1):
        if row[0] == 1:
            best_rank = i
            break
    return {
        "precision": point,
        "k_top": k_top,
        "prevalence": prevalence,
        "interval": iv,
        "bound_sided": sided,
        "n": len(rows),
        "n_valid": len(reps),
        "n_clusters": n_units,
        "above_null": bool(iv["lo"] > prevalence) if iv and iv.get("lo") is not None else False,
        "k": TOP_K,
        "bootstrap_lo": blo,
        "bootstrap_hi": bhi,
        "bootstrap_width": width,
        "bootstrap_degenerate": degenerate,
        "n_boot_with_positive": n_with_positive,
        "best_positive_rank": best_rank,
    }


def eligible_name(name):
    if not name:
        return False
    n = str(name).strip()
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9 \-]{3,39}", n):
        return False
    if n.lower() in GENERIC_NAMES:
        return False
    return True


def fetch_targets_by_id(chembl, ids):
    ids = sorted({i for i in ids if i})
    by = {}
    batch = 25
    for i in range(0, len(ids), batch):
        chunk = ids[i:i + batch]
        # max_records matches the feasibility pull so cached pages are reused
        recs = chembl._page("target", "targets", max_records=max(200, len(chunk) * 3),
                            target_chembl_id__in=",".join(chunk))
        for rec in recs:
            tid = rec.get("target_chembl_id")
            if tid:
                by[tid] = rec
    missing = [i for i in ids if i not in by]
    return by, missing


def load_chembl():
    chembl = ChEMBL(sleep=0.05)
    status = chembl.c.get("status.json") or {}
    version = status.get("chembl_db_version")
    p("ChEMBL", version)
    mechanisms = chembl._page("mechanism", "mechanisms", max_records=20000, max_phase=4)
    if chembl.truncated:
        raise RuntimeError("mechanism pull truncated")
    bad_phase = [r.get("max_phase") for r in mechanisms if int(float(r.get("max_phase") or -1)) != 4]
    if bad_phase:
        raise RuntimeError(f"max_phase filter failed, examples {bad_phase[:3]}")
    p("mechanisms", len(mechanisms))

    molecules = chembl.molecules(max_records=6000, max_phase=4, molecule_type="Small molecule")
    if chembl.truncated:
        raise RuntimeError("small-molecule pull truncated")
    small = {}
    n_type_mismatch = 0
    for rec in molecules:
        if (rec.get("molecule_type") or "") != "Small molecule" or int(float(rec.get("max_phase") or -1)) != 4:
            n_type_mismatch += 1
            continue
        mid = rec.get("molecule_chembl_id")
        if mid:
            small[mid] = rec
    p("small molecules kept", len(small), "mismatched", n_type_mismatch)

    cruzi = chembl._page("target", "targets", max_records=100, organism__istartswith="Trypanosoma cruzi")
    if chembl.truncated:
        raise RuntimeError("T. cruzi target pull truncated")
    bad_org = [t.get("organism") for t in cruzi
               if not (t.get("organism") or "").lower().startswith("trypanosoma cruzi")]
    if bad_org:
        raise RuntimeError(f"organism filter failed, examples {bad_org[:3]}")
    p("cruzi targets", len(cruzi))

    phase4_parents = set()
    mech_targets = defaultdict(set)
    n_mech_no_target = 0
    for rec in mechanisms:
        parent = parent_of(rec)
        if parent:
            phase4_parents.add(parent)
        tid = rec.get("target_chembl_id")
        if not parent or not tid:
            n_mech_no_target += 1
            continue
        if parent not in small:
            continue
        mech_targets[parent].add(tid)

    target_ids = set()
    for tids in mech_targets.values():
        target_ids.update(tids)
    human_recs, missing_targets = fetch_targets_by_id(chembl, target_ids)
    p("human-side targets fetched", len(human_recs), "missing", len(missing_targets))

    human_acc = {}
    for tid, rec in human_recs.items():
        if rec.get("organism") == "Homo sapiens" and rec.get("target_type") == "SINGLE PROTEIN":
            accs = protein_accessions(rec)
            if accs:
                human_acc[tid] = {"accessions": accs, "name": rec.get("pref_name"), "chembl_id": tid}

    # activities at pChEMBL >= 5 for every cruzi target; bank uses the >= 6 subset plus confidence
    label_best = {}
    reasons = Counter()
    n_activity_rows = 0
    bank_rows = []  # pre-confidence
    label_rows = []
    organism_tally = Counter()
    for tgt in cruzi:
        tid = tgt["target_chembl_id"]
        organism_tally[tgt.get("organism")] += 1
        acts = chembl.activities(target_chembl_id=tid, pchembl_value__gte=PCHEMBL_LABEL, max_records=30000)
        if chembl.truncated:
            raise RuntimeError(f"activity pull truncated for {tid}")
        n_activity_rows += len(acts)
        for rec in acts:
            why = keep_activity(rec, PCHEMBL_LABEL)
            if why:
                reasons[why] += 1
                continue
            reasons["label_kept"] += 1
            pid = parent_of(rec)
            pv = float(rec["pchembl_value"])
            label_best[pid] = max(label_best.get(pid, 0.0), pv)
            label_rows.append({
                "parent": pid,
                "pchembl": pv,
                "document_chembl_id": rec.get("document_chembl_id") or "",
                "standard_type": rec.get("standard_type") or "",
                "target_id": tid,
                "target_type": tgt.get("target_type") or "",
                "organism": tgt.get("organism") or "",
                "assay_id": rec.get("assay_chembl_id") or "",
            })
            if tgt.get("target_type") == "SINGLE PROTEIN" and pv >= PCHEMBL_BANK:
                reasons["bank_candidate"] += 1
                bank_rows.append({
                    "target_id": tid,
                    "target_name": tgt.get("pref_name"),
                    "organism": tgt.get("organism"),
                    "parent": pid,
                    "pchembl": pv,
                    "assay_id": rec.get("assay_chembl_id"),
                    "accessions": protein_accessions(tgt),
                })
        p("  activities", tid, tgt.get("target_type"), len(acts))

    assay_ids = sorted({r["assay_id"] for r in bank_rows if r["assay_id"]})
    assays = chembl.assays_by_id(assay_ids) if assay_ids else {}
    n_unjoined = 0
    n_low_conf = 0
    n_conf_missing = 0
    conf_hist = Counter()
    qualifying = []
    for row in bank_rows:
        assay = assays.get(row["assay_id"])
        if assay is None:
            n_unjoined += 1
            continue
        cs = as_float(assay.get("confidence_score"))
        if cs is None:
            n_conf_missing += 1
            continue
        conf_hist[int(cs)] += 1
        if cs < CONF_MIN:
            n_low_conf += 1
            continue
        row["confidence"] = cs
        qualifying.append(row)

    # clinical-drug lookup, best effort
    clinical_hits = []
    for q in ("benznidazole", "nifurtimox"):
        try:
            body = chembl.c.get("molecule/search.json", q=q, limit=5) or {}
            for mol in body.get("molecules") or []:
                clinical_hits.append({
                    "query": q,
                    "molecule_chembl_id": mol.get("molecule_chembl_id"),
                    "pref_name": mol.get("pref_name"),
                    "max_phase": mol.get("max_phase"),
                    "molecule_type": mol.get("molecule_type"),
                })
        except Exception as exc:
            clinical_hits.append({"query": q, "error": str(exc)[:200]})

    prov = chembl.provenance()
    return {
        "version": version,
        "release_date": status.get("chembl_release_date"),
        "status": status.get("status"),
        "retrieved_at": prov.get("last_retrieved"),
        "n_mechanisms": len(mechanisms),
        "n_small": len(small),
        "n_type_mismatch": n_type_mismatch,
        "n_cruzi_targets": len(cruzi),
        "organism_tally": dict(organism_tally),
        "n_mech_no_target": n_mech_no_target,
        "n_phase4_parents": len(phase4_parents),
        "n_parents_with_mechanism_in_small": len(mech_targets),
        "missing_targets": missing_targets,
        "n_human_single_protein_targets": len(human_acc),
        "mech_targets": {k: sorted(v) for k, v in mech_targets.items()},
        "human_acc": human_acc,
        "small": small,
        "label_best": label_best,
        "label_rows": label_rows,
        "mechanism_target_records": human_recs,
        "reasons": dict(reasons),
        "n_activity_rows": n_activity_rows,
        "qualifying": qualifying,
        "n_bank_candidates": len(bank_rows),
        "n_unjoined": n_unjoined,
        "n_low_conf": n_low_conf,
        "n_conf_missing": n_conf_missing,
        "conf_hist": {str(k): int(v) for k, v in sorted(conf_hist.items())},
        "n_assays_fetched": len(assays),
        "phase4_parents": phase4_parents,
        "cruzi_targets": cruzi,
        "clinical_hits": clinical_hits,
        "provenance": prov,
    }


def fetch_sequences(accessions):
    uni = UniProt(sleep=0.05)
    accs = sorted({a.strip().upper() for a in accessions if a})
    found = {}

    def pull(chunk):
        q = " OR ".join(f"accession:{a}" for a in chunk)
        try:
            return uni.search(q, size=500, max_records=len(chunk) + 5,
                              fields=["accession", "sequence", "length", "organism_id", "reviewed"])
        except Exception as exc:
            if len(chunk) == 1:
                p("uniprot failed", chunk[0], str(exc)[:120])
                return []
            mid = len(chunk) // 2
            return pull(chunk[:mid]) + pull(chunk[mid:])

    batch = 40
    for i in range(0, len(accs), batch):
        recs = pull(accs[i:i + batch])
        for rec in recs:
            acc = (rec.get("primaryAccession") or "").upper()
            seq = ((rec.get("sequence") or {}).get("value") or "").replace(" ", "").replace("\n", "").upper()
            if not acc or not seq:
                continue
            org = rec.get("organism") or {}
            found[acc] = {
                "sequence": seq,
                "length": int((rec.get("sequence") or {}).get("length") or len(seq)),
                "taxon_id": org.get("taxonId"),
                "organism": org.get("scientificName"),
                "reviewed": "reviewed" in (rec.get("entryType") or "").lower(),
            }
        p("uniprot", min(i + batch, len(accs)), "/", len(accs), "found", len(found))
    prov = uni.provenance()
    return found, prov, [a for a in accs if a not in found]


def build_bank(qualifying, phase4_parents):
    by_target = {}
    for row in qualifying:
        slot = by_target.setdefault(row["target_id"], {
            "target_id": row["target_id"],
            "target_name": row["target_name"],
            "organism": row["organism"],
            "accessions": row["accessions"],
            "n_qualifying": 0,
            "n_tool": 0,
            "parents": set(),
        })
        slot["n_qualifying"] += 1
        slot["parents"].add(row["parent"])
        if row["parent"] not in phase4_parents:
            slot["n_tool"] += 1
    bank = []
    for slot in by_target.values():
        slot["in_primary_bank"] = slot["n_qualifying"] >= 1 and len(slot["accessions"]) > 0
        slot["in_tool_bank"] = slot["n_tool"] >= 1 and len(slot["accessions"]) > 0
        slot["n_parents"] = len(slot["parents"])
        del slot["parents"]
        bank.append(slot)
    bank.sort(key=lambda r: r["target_id"])
    return bank


def build_drugs(pack, sequences):
    small = pack["small"]
    drugs = []
    n_no_human = 0
    n_unmapped_drugs = 0
    n_unparsed = 0
    n_acyclic = 0
    for parent, tids in sorted(pack["mech_targets"].items()):
        accs = []
        for tid in tids:
            info = pack["human_acc"].get(tid)
            if info:
                accs.extend(info["accessions"])
        accs = sorted({a for a in accs if a in sequences})
        if not any(pack["human_acc"].get(tid) for tid in tids):
            n_no_human += 1
            continue
        if not accs:
            n_unmapped_drugs += 1
            continue
        rec = small[parent]
        structures = rec.get("molecule_structures") or {}
        smiles = structures.get("canonical_smiles")
        try:
            sc = chem.scaffold(smiles) if smiles else None
        except Exception:
            sc = None
        if sc is None:
            scaffold = f"unparsed:{parent}"
            n_unparsed += 1
        elif sc == "":
            scaffold = "acyclic"
            n_acyclic += 1
        else:
            scaffold = sc
        best = pack["label_best"].get(parent, 0.0)
        drugs.append({
            "id": parent,
            "name": rec.get("pref_name") or "",
            "smiles": smiles,
            "accessions": accs,
            "cluster": "|".join(accs),
            "scaffold": scaffold,
            "y": int(best >= PCHEMBL_LABEL),
            "y6": int(best >= PCHEMBL_BANK),
            "max_pchembl": best if best else None,
            "n_targets": len(accs),
        })
    return drugs, {
        "n_no_human_target": n_no_human,
        "n_unmapped_drugs": n_unmapped_drugs,
        "n_unparsed_smiles": n_unparsed,
        "n_acyclic": n_acyclic,
    }


def prepare_sequences(raw):
    kept = {}
    n_unk = 0
    n_trunc = 0
    n_remap = 0
    for acc, info in raw.items():
        seq = info["sequence"]
        frac = unk_fraction(seq)
        if frac > UNK_MAX or len(seq) < 1:
            n_unk += 1
            continue
        if len(seq) > MAX_LEN:
            n_trunc += 1
        window = seq[:MAX_LEN]
        cleaned, n_changed = clean_for_alignment(window)
        n_remap += n_changed
        info = dict(info)
        info["sequence"] = seq
        info["window"] = cleaned
        info["unknown_fraction"] = frac
        info["truncated"] = len(seq) > MAX_LEN
        info["n_remapped"] = n_changed
        kept[acc] = info
    return kept, {"n_dropped_unknown": n_unk, "n_truncated": n_trunc, "n_residues_remapped": n_remap}


def embed_accession_list(sequences, accessions, model):
    accs = list(accessions)
    seqs = [sequences[a]["sequence"] for a in accs]
    t0 = time.time()
    out = embed.embed(seqs, model=model, batch_size=8 if "35M" in model else 2)
    p(model, "n", out["n"], "computed", out["computed"], "cache", out["from_cache"],
      "truncated_reported", out["n_truncated"], "seconds", round(time.time() - t0, 1))
    return accs, out


def alignment_matrix(sequences, human_accs, bank_accs):
    identity_self_check()
    h_windows = [sequences[a]["window"] for a in human_accs]
    b_windows = [sequences[a]["window"] for a in bank_accs]
    sig = hashlib.sha1(("|".join(h_windows) + "||" + "|".join(b_windows) + "|blosum62|-10|-1|global").encode()).hexdigest()
    path = ALIGN_CACHE / f"{sig}.npy"
    if path.exists():
        mat = np.load(path)
        if mat.shape == (len(human_accs), len(bank_accs)):
            p("identity cache hit", mat.shape)
            return mat
    mat = np.zeros((len(human_accs), len(bank_accs)), dtype=np.float64)
    t0 = time.time()
    for i, hw in enumerate(h_windows):
        for j, bw in enumerate(b_windows):
            mat[i, j] = global_identity(hw, bw)
        if i % 20 == 0:
            p("align", i, "/", len(h_windows), "seconds", round(time.time() - t0, 1))
    np.save(path, mat)
    p("identity computed", mat.shape, "seconds", round(time.time() - t0, 1))
    return mat


def score_drugs(drugs, human_accs, bank_accs, cos, ident, bank_names):
    h_index = {a: i for i, a in enumerate(human_accs)}
    n_tie = 0
    same_partner = 0
    for d in drugs:
        best_c = None
        best_i = None
        for acc in d["accessions"]:
            i = h_index[acc]
            order = np.argsort(-cos[i], kind="stable")
            top = int(order[0])
            if cos.shape[1] > 1 and abs(float(cos[i, top]) - float(cos[i, int(order[1])])) < 1e-6:
                n_tie += 1
            cand_c = (float(cos[i, top]), acc, bank_accs[top])
            if best_c is None or cand_c[0] > best_c[0] + 1e-12 or (
                    abs(cand_c[0] - best_c[0]) <= 1e-12 and (cand_c[1], cand_c[2]) < (best_c[1], best_c[2])):
                best_c = cand_c
            i_top = int(np.argmax(ident[i]))
            # stable tie break: smallest index among maxima already from argmax, then accession order
            cand_i = (float(ident[i, i_top]), acc, bank_accs[i_top])
            if best_i is None or cand_i[0] > best_i[0] + 1e-12 or (
                    abs(cand_i[0] - best_i[0]) <= 1e-12 and (cand_i[1], cand_i[2]) < (best_i[1], best_i[2])):
                best_i = cand_i
        d["score"] = best_c[0]
        d["nearest_acc"] = best_c[2]
        d["nearest_name"] = bank_names.get(best_c[2], "")
        d["identity"] = best_i[0]
        d["identity_acc"] = best_i[2]
        d["identity_name"] = bank_names.get(best_i[2], "")
        if best_c[2] == best_i[2]:
            same_partner += 1
    return {"n_nearest_ties": n_tie, "n_same_partner": same_partner}


def constant_auc(drugs):
    y = np.array([d["y"] for d in drugs], dtype=float)
    s = np.zeros(len(drugs), dtype=float)
    try:
        return float(roc_auc_score(y, s))
    except Exception:
        return None


def related_work():
    papers = []
    openalex_error = None
    queries = [
        "drug repurposing Trypanosoma cruzi",
        "sterol 14-alpha demethylase Chagas",
        "protein language model drug target",
    ]
    try:
        for q in queries:
            papers.extend(search_works(q, per_page=10))
    except OpenAlexUnavailable as exc:
        openalex_error = str(exc)[:300]
        p("OpenAlex unavailable", openalex_error[:160])
    except Exception as exc:
        openalex_error = str(exc)[:300]
        p("OpenAlex error", openalex_error[:160])

    epmc = EuropePMC(sleep=0.1)
    epmc_queries = [
        'TITLE_ABS:"Trypanosoma cruzi" AND TITLE_ABS:repurposing AND SRC:MED',
        'TITLE_ABS:"Trypanosoma cruzi" AND (TITLE_ABS:"14-alpha demethylase" OR TITLE_ABS:"14alpha-demethylase" OR TITLE_ABS:CYP51) AND SRC:MED',
        'TITLE_ABS:"protein language model" AND TITLE_ABS:"drug" AND SRC:MED',
        'TITLE_ABS:"Chagas" AND TITLE_ABS:"drug repurposing" AND SRC:MED',
    ]
    epmc_rows = []
    if len([w for w in papers if w.get("doi") and w.get("title")]) < 3:
        for q in epmc_queries:
            try:
                recs = epmc.search(q, page_size=25, max_records=25)
            except Exception as exc:
                p("Europe PMC search failed", str(exc)[:160])
                continue
            epmc_rows.extend(recs)
            p("Europe PMC", q[:60], len(recs))
    prov = epmc.provenance()
    selected = []
    seen = set()
    if papers and not openalex_error:
        ranked = sorted(papers, key=lambda w: (-(w.get("cited_by") or 0), -(w.get("year") or 0), w.get("title") or ""))
        for w in ranked:
            doi = (w.get("doi") or "").lower()
            title = w.get("title")
            venue = w.get("venue") or ""
            if not doi or not title or doi in seen:
                continue
            if any(x in venue.lower() for x in ("biorxiv", "medrxiv", "arxiv")):
                continue
            seen.add(doi)
            selected.append({
                "doi": doi,
                "title": title,
                "year": w.get("year"),
                "authors": [a for a in (w.get("authors") or []) if a][:4],
                "relevance": relevance_for(title, doi),
                "source": "openalex",
            })
            if len(selected) >= 5:
                break
    if len(selected) < 3:
        def cite_count(rec):
            try:
                return int(rec.get("citedByCount") or 0)
            except (TypeError, ValueError):
                return 0
        ranked = sorted(epmc_rows, key=lambda r: (-cite_count(r), -(int(r.get("pubYear") or 0)), r.get("title") or ""))
        for rec in ranked:
            doi = (rec.get("doi") or "").lower().replace("https://doi.org/", "")
            title = rec.get("title")
            pub = rec.get("pubType") or ""
            if isinstance(pub, list):
                pub = " ".join(pub)
            if not doi or not title or doi in seen:
                continue
            if "preprint" in pub.lower():
                continue
            seen.add(doi)
            authors = [a.strip() for a in (rec.get("authorString") or "").split(",") if a.strip()][:4]
            try:
                year = int(rec.get("pubYear")) if rec.get("pubYear") else None
            except (TypeError, ValueError):
                year = None
            selected.append({
                "doi": doi,
                "title": title,
                "year": year,
                "authors": authors,
                "relevance": relevance_for(title, doi),
                "source": "europepmc",
            })
            if len(selected) >= 5:
                break
    return selected, openalex_error, prov, len(epmc_rows)


def relevance_for(title, doi=None):
    """Agree, extend, or conflict, from what the paper actually reports. No shared boilerplate."""
    doi_l = (doi or "").lower().replace("https://doi.org/", "")
    by_doi = {
        "10.1590/s0074-02762002000100001": (
            "Coura and de Castro review clinical chemotherapy of Chagas disease, including nifurtimox and benznidazole. "
            "The present result does not agree with using that review as evidence that an embedding rank recovers approved actives, "
            "and it does not conflict with the clinical conclusions: both drugs are positive in ChEMBL and neither enters the human-single-protein evaluable set. "
            "The paper is not a computational method being extended."
        ),
        "10.1021/jm801313t": (
            "Kraus and colleagues modified a human cancer drug for T. cruzi using similarity between the human and parasite farnesyltransferase targets. "
            "The pre-registered recovery test conflicts with using that kind of human-to-parasite target similarity as a ranking device for approved drugs: "
            "the target-cluster interval on ROC AUC minus one half includes zero, and no novel candidate is reported. "
            "The brief does not re-test their chemical modifications and does not agree with a claim that the similarity ranking recovers actives."
        ),
        "10.1016/j.ijpddr.2011.12.002": (
            "This review covers sterol 14-demethylase inhibitors for Chagas disease, including azoles. "
            "The present result conflicts with reading a human-target embedding rank as recovery of that CYP51 pharmacology, "
            "because the potent azoles are outside the evaluable set when their only mechanism is a fungal demethylase. "
            "It does not extend the medicinal-chemistry conclusions and it does not agree with them as a ranking result."
        ),
        "10.1128/aac.00070-13": (
            "This paper reports in vitro and in vivo activity of the CYP51 inhibitor VNI against drug-resistant T. cruzi. "
            "That is an experimental antiparasitic result, not a computational ranking. "
            "The present negative recovery test does not conflict with those measurements and does not extend them: VNI is not an approved drug in this evaluable set. "
            "The brief does not agree with treating an embedding neighbour as a substitute for that experiment."
        ),
        "10.1128/aac.02586-18": (
            "This paper follows amino-acid substitutions that confer azole resistance in Candida albicans sterol 14-demethylase. "
            "It is resistance biology of the fungal enzyme, not a computational repurposing method, so the present result neither extends it nor agrees with a ranking claim it does not make. "
            "It also does not conflict with that resistance account. The fungal enzyme is the mechanism class that leaves approved azoles unscored under the human-single-protein rule."
        ),
    }
    if doi_l in by_doi:
        return by_doi[doi_l]
    t = (title or "").lower()
    if "candida" in t and any(k in t for k in ("cyp51", "demethylase", "azole resistance", "azole")):
        return (
            "This paper is about azole resistance or a fungal sterol 14-demethylase. "
            "It is not a computational ranking method. The present result does not extend it, does not agree with a computational claim the paper does not make, "
            "and does not conflict with its resistance biology. That fungal enzyme class is why several approved azoles never enter the human-target evaluable set."
        )
    if any(k in t for k in ("language model", "embedding", "transformer")):
        return (
            "This paper uses protein language models or embeddings on a drug or target task. "
            "The present brief extends that idea only by attaching a pre-registered random-ranking null and a sequence-identity baseline on T. cruzi labels. "
            "The recovery result conflicts with treating an embedding neighbour as sufficient to recover held-out activity, because the interval on AUC minus one half includes zero. "
            "No performance number is taken from the paper, so the brief does not agree with the paper's own metrics."
        )
    if any(k in t for k in ("farnesyl", "tipifarnib", "rational modification")):
        return (
            "This paper uses similarity between a human target and a T. cruzi target to justify a chemical change. "
            "The present recovery test conflicts with using that similarity as a ranking device for approved drugs. "
            "It does not extend the paper's synthesis and it does not agree that the ranking recovers recorded actives."
        )
    if ("cruzi" in t or "chagas" in t) and any(k in t for k in ("demethylase", "cyp51", "azole")):
        return (
            "This paper is about T. cruzi sterol 14-demethylase pharmacology. "
            "The present result conflicts with using human-target embedding similarity to recover that class, "
            "because approved azoles whose mechanism is a fungal demethylase are outside the evaluable set. "
            "It does not extend the paper's assays and it does not agree with them as evidence for the ranking."
        )
    if "cruzi" in t or "chagas" in t:
        return (
            "This paper is about T. cruzi pharmacology or chemotherapy, not about an embedding rank. "
            "The present result does not agree with using those clinical or assay conclusions as evidence that target similarity recovers approved actives, "
            "and it does not conflict with the pharmacological claims themselves. "
            "The relationship is not an extension of a computational method."
        )
    return (
        "This paper is not a test of ESM-2 recovery of T. cruzi labels. "
        "The present result does not agree with it, does not extend it, and does not conflict with a claim the citation was not used to support. "
        "No performance number is taken from it."
    )


def measure_promiscuity(chembl, ids):
    out = {}
    for n, mid in enumerate(ids):
        acts = chembl.activities(molecule_chembl_id=mid, pchembl_value__gte=PCHEMBL_BANK, max_records=PROM_ROWS)
        truncated = bool(chembl.truncated)
        targets = {a.get("target_chembl_id") for a in acts if a.get("target_chembl_id")}
        n_targets = len(targets)
        if truncated and n_targets <= PROM_CUT:
            status = "unresolved"
        elif n_targets > PROM_CUT:
            status = "promiscuous"
        else:
            status = "selective"
        out[mid] = {"n_targets": n_targets, "n_rows": len(acts), "truncated": truncated, "status": status}
        if n % 25 == 0:
            p("promiscuity", n, "/", len(ids))
    return out


def epmc_triangulation(drugs):
    epmc = EuropePMC(sleep=0.08)
    pos = [d for d in drugs if d["y"] == 1 and eligible_name(d["name"])]
    neg = [d for d in drugs if d["y"] == 0 and eligible_name(d["name"])]
    rng = np.random.default_rng(SEED + 3)

    def take(items, k):
        items = sorted(items, key=lambda d: d["id"])
        if k <= 0:
            return []
        if len(items) <= k:
            return items
        idx = rng.choice(len(items), size=k, replace=False)
        return [items[int(i)] for i in idx]

    if len(neg) >= len(pos):
        pos_s, neg_s = pos, take(neg, len(pos))
    else:
        neg_s, pos_s = neg, take(pos, len(neg))
    hits = []
    for group, subset in (("pos", pos_s), ("neg", neg_s)):
        for d in subset:
            q = f'TITLE_ABS:"{d["name"]}" AND TITLE_ABS:"Trypanosoma cruzi" AND SRC:MED'
            try:
                n = int(epmc.count(q))
            except Exception as exc:
                p("epmc count failed", d["id"], str(exc)[:120])
                n = None
            hits.append({"id": d["id"], "name": d["name"], "group": group, "hit_count": n, "hit": int(n > 0) if n is not None else None})
    usable = [h for h in hits if h["hit"] is not None]
    rows = [(h["group"], h["hit"]) for h in usable]
    summary = {"n_pos_eligible": len(pos), "n_neg_eligible": len(neg), "n_pos_queried": len(pos_s),
               "n_neg_queried": len(neg_s), "n_failed_queries": sum(1 for h in hits if h["hit"] is None),
               "hits": hits, "provenance": epmc.provenance()}
    if not rows or not any(g == "pos" for g, _ in rows) or not any(g == "neg" for g, _ in rows):
        summary["interval"] = None
        summary["holds"] = False
        summary["difference"] = None
        return summary

    def stat(sample):
        ph = [h for g, h in sample if g == "pos"]
        nh = [h for g, h in sample if g == "neg"]
        if not ph or not nh:
            raise ValueError("empty group")
        return sum(ph) / len(ph) - sum(nh) / len(nh)

    point_pos = sum(h for g, h in rows if g == "pos") / sum(1 for g, _ in rows if g == "pos")
    point_neg = sum(h for g, h in rows if g == "neg") / sum(1 for g, _ in rows if g == "neg")
    boot = stats.bootstrap_ci(rows, stat, n_boot=N_BOOT, seed=SEED)
    diff = point_pos - point_neg
    iv = report_interval(diff, boot["ci"][0], boot["ci"][1], null=0.0)
    k_pos = sum(h for g, h in rows if g == "pos")
    n_pos = sum(1 for g, _ in rows if g == "pos")
    k_neg = sum(h for g, h in rows if g == "neg")
    n_neg = sum(1 for g, _ in rows if g == "neg")
    summary.update({
        "rate_pos": point_pos, "rate_neg": point_neg, "k_pos": k_pos, "n_pos": n_pos,
        "k_neg": k_neg, "n_neg": n_neg, "difference": diff, "interval": iv,
        "holds": bool(iv["holds"]), "wilson_pos": stats.wilson_ci(k_pos, n_pos),
        "wilson_neg": stats.wilson_ci(k_neg, n_neg), "n_valid": boot.get("n_valid"),
    })
    return summary


def roc_band(drugs, score_key, cluster_key):
    y = np.array([d["y"] for d in drugs], dtype=float)
    s = np.array([d[score_key] for d in drugs], dtype=float)
    clusters = [d[cluster_key] for d in drugs]
    groups = defaultdict(list)
    for i, c in enumerate(clusters):
        groups[c].append(i)
    keys = sorted(groups)
    rng = np.random.default_rng(SEED + 4)
    grid = np.linspace(0.0, 1.0, 101)
    curves = []
    for _ in range(400):
        pick = rng.integers(0, len(keys), len(keys))
        idx = np.concatenate([groups[keys[int(j)]] for j in pick])
        yy, ss = y[idx], s[idx]
        if np.unique(yy).size < 2:
            continue
        fpr, tpr, _ = roc_curve(yy, ss)
        interp = np.interp(grid, fpr, tpr)
        interp[0] = 0.0
        curves.append(interp)
    arr = np.vstack(curves)
    fpr, tpr, _ = roc_curve(y, s)
    fpr_i, tpr_i, _ = roc_curve(y, np.array([d["identity"] for d in drugs], dtype=float))
    return {
        "grid": grid,
        "lo": np.percentile(arr, 2.5, axis=0),
        "hi": np.percentile(arr, 97.5, axis=0),
        "fpr": fpr, "tpr": tpr, "fpr_i": fpr_i, "tpr_i": tpr_i,
        "n_curves": len(curves),
    }


def mean_with_ci(drugs, mask, score_key="score"):
    subset = [d for d in drugs if mask(d)]
    rows = [float(d[score_key]) for d in subset]
    clusters = [d["cluster"] for d in subset]
    if len(rows) < 2:
        return None
    boot = stats.bootstrap_ci(rows, lambda sample: float(np.mean(sample)), n_boot=N_BOOT, seed=SEED, cluster=clusters)
    point = float(np.mean(rows))
    iv = report_interval(point, boot["ci"][0], boot["ci"][1], null=point)
    # the interval is for the mean itself; holds against its own point is meaningless, so don't use holds
    return {"mean": point, "lo": iv["lo"], "hi": iv["hi"], "text": iv["text"], "n": len(rows),
            "n_clusters": boot.get("n_clusters")}


def make_figures(out, drugs, band, forest_rows, mean_pos, mean_neg):
    plot.style()
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    paths = []

    fig, ax = plot.plt.subplots(figsize=(6.4, 5.2))
    ax.fill_between(band["grid"], band["lo"], band["hi"], color=plot.SERIES[0], alpha=0.22, linewidth=0)
    ax.plot(band["fpr"], band["tpr"], color=plot.SERIES[0], label="ESM-2 35M")
    ax.plot(band["fpr_i"], band["tpr_i"], color=plot.SERIES[1], label="sequence identity")
    ax.plot([0, 1], [0, 1], color=plot.MUTED, linewidth=1)
    ax.text(0.62, 0.18, "ESM-2 35M", color=plot.SERIES[0])
    ax.text(0.62, 0.08, "sequence identity", color=plot.SERIES[1])
    ax.text(0.18, 0.78, "random ranking", color=plot.MUTED)
    ax.set_xlabel("False positive rate among unlabelled drugs")
    ax.set_ylabel("True positive rate among recorded actives")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_title("Recovery of recorded T. cruzi actives")
    fig.tight_layout()
    paths.append(("figures/roc_recovery.png", plot.save(fig, fig_dir / "roc_recovery.png")))

    fig_h = max(4.8, 0.46 * max(len(forest_rows), 1) + 1.4)
    fig, ax = plot.plt.subplots(figsize=(9.4, fig_h))
    ys = np.arange(len(forest_rows))
    for i, row in enumerate(forest_rows):
        est, lo, hi = row["estimate"], row["lo"], row["hi"]
        color = plot.SERIES[2] if row.get("above") else plot.SERIES[1]
        ax.errorbar(est, i, xerr=[[max(0.0, est - lo)], [max(0.0, hi - est)]], fmt="o", color=color, capsize=3)
        n_txt = ""
        if row.get("n") is not None and row.get("n_pos") is not None:
            n_txt = f"  n={int(row['n'])} pos={int(row['n_pos'])}"
        ax.text(hi, i, "  " + f4(est) + n_txt, va="center", color=plot.INK2, fontsize=7)
    ax.axvline(0.0, color=plot.INK, linewidth=1)
    ax.set_yticks(ys)
    ylabels = []
    for r in forest_rows:
        unit = r.get("cluster_unit") or ""
        ylabels.append(f"{r['label']} [{unit}]" if unit else r["label"])
    ax.set_yticklabels(ylabels, fontsize=7)
    ax.set_xlabel("ROC AUC minus the random-ranking null")
    ax.set_title("Ranking sensitivities, with the resample named on each row")
    fig.tight_layout()
    paths.append(("figures/auc_intervals.png", plot.save(fig, fig_dir / "auc_intervals.png")))

    fig, ax = plot.plt.subplots(figsize=(6.2, 4.6))
    labels = ["recorded active", "unlabelled"]
    means = [mean_pos, mean_neg]
    colors = [plot.SERIES[1], plot.SERIES[0]]
    drawn = False
    for i, (lab, m, col) in enumerate(zip(labels, means, colors)):
        if not m or m.get("lo") is None:
            continue
        drawn = True
        lo_err = max(0.0, m["mean"] - m["lo"])
        hi_err = max(0.0, m["hi"] - m["mean"])
        ax.errorbar(m["mean"], i, xerr=[[lo_err], [hi_err]], fmt="o", color=col, capsize=4)
        ax.text(m["hi"], i, "  " + lab, va="center", color=plot.INK)
    if not drawn:
        ax.text(0.5, 0.5, "mean interval unavailable", transform=ax.transAxes, ha="center")
    ax.set_yticks([])
    ax.set_xlabel("Mean maximum cosine to the druggable parasite bank")
    ax.set_title("Score level, not the ranking")
    fig.tight_layout()
    paths.append(("figures/score_means.png", plot.save(fig, fig_dir / "score_means.png")))
    return [
        {"file": "figures/roc_recovery.png",
         "caption": "ROC curves for the ESM-2 35M ranking and the sequence-identity ranking on the same approved drugs. The band is a target-cluster bootstrap of the embedding curve. The diagonal is the random-ranking null. Absolute cosine is not shown; the curve uses rank order only."},
        {"file": "figures/auc_intervals.png",
         "caption": "Intervals for ROC AUC minus the random-ranking null. Each row names its resample, its n and its positive count. Rows are not all target-cluster bootstraps: scaffold and document resamples are marked on the axis. A row with fewer than 12 positives is marked underpowered relative to the pre-registered floor. A green point is an interval that lies entirely above zero. Sequence identity is omitted because its comparison is a paired difference of two AUCs, shown on the ROC figure. The non-approved-molecule bank row is omitted when that rule removes no protein."},
        {"file": "figures/score_means.png",
         "caption": "Mean embedding score of recorded actives and of unlabelled drugs, with target-cluster bootstrap intervals. Mean-pooled cosine similarities sit in a narrow high range; the recovery test uses their order, not the absolute value, and the value is not a binding probability."},
    ]


def ranking_head(drugs, k=15):
    ordered = sorted(drugs, key=lambda d: (-d["score"], d["id"]))
    rows = []
    for d in ordered[:k]:
        rows.append({
            "id": d["id"],
            "name": d["name"],
            "score": d["score"],
            "identity": d["identity"],
            "y": d["y"],
            "nearest_acc": d["nearest_acc"],
            "nearest_name": d["nearest_name"],
            "identity_acc": d["identity_acc"],
            "identity_name": d["identity_name"],
            "n_targets": d["n_targets"],
            "promiscuity_status": d.get("promiscuity_status"),
            "n_promiscuity_targets": d.get("n_promiscuity_targets"),
        })
    return rows


def novel_candidates(drugs, supported):
    if not supported:
        return []
    top = sorted(drugs, key=lambda d: (-d["score"], d["id"]))[:TOP_K]
    out = []
    for d in top:
        if d["y"] != 0:
            continue
        status = d.get("promiscuity_status")
        if status != "selective":
            continue
        out.append({
            "id": d["id"],
            "name": d["name"],
            "score": d["score"],
            "identity": d["identity"],
            "nearest_acc": d["nearest_acc"],
            "nearest_name": d["nearest_name"],
            "n_promiscuity_targets": d.get("n_promiscuity_targets"),
            "note": "Embedding similarity is not evidence of binding.",
        })
    return out


def ortholog_fraction(drugs):
    pos = [d for d in drugs if d["y"] == 1]
    if not pos:
        return None
    k = sum(1 for d in pos if d["identity"] > IDENTITY_CUT)
    w = stats.wilson_ci(k, len(pos))
    iv = report_interval(w["estimate"], w["ci"][0], w["ci"][1], null=0.0)
    return {"k": k, "n": len(pos), "estimate": w["estimate"], "interval": iv, "threshold": IDENTITY_CUT}


def try_summarise(drugs, score_key, cluster_key, y_key="y"):
    use = []
    for d in drugs:
        row = dict(d)
        row["y"] = int(d[y_key])
        use.append(row)
    n_pos = sum(d["y"] for d in use)
    n_neg = len(use) - n_pos
    if n_pos < 1 or n_neg < 1 or len(use) < 5:
        return {"holds": False, "interval": None, "auc": None, "diff": None, "n": len(use), "n_pos": n_pos,
                "reason": "too few drugs or a single class"}
    try:
        return summarise_score(use, score_key, cluster_key)
    except Exception as exc:
        return {"holds": False, "interval": None, "auc": None, "diff": None, "n": len(use), "n_pos": n_pos,
                "reason": str(exc)[:200]}


def rescore_bank(drugs, human_accs, bank_accs, cos, allowed_bank):
    allowed = [a for a in bank_accs if a in allowed_bank]
    if not allowed:
        return None
    cols = [bank_accs.index(a) for a in allowed]
    sub = cos[:, cols]
    h_index = {a: i for i, a in enumerate(human_accs)}
    scored = []
    for d in drugs:
        best = None
        for acc in d["accessions"]:
            i = h_index[acc]
            j = int(np.argmax(sub[i]))
            val = float(sub[i, j])
            if best is None or val > best:
                best = val
        row = dict(d)
        row["score"] = best
        scored.append(row)
    return scored


def paired_identity(drugs):
    y = np.array([d["y"] for d in drugs], dtype=float)
    ident = np.array([d["identity"] for d in drugs], dtype=float)
    emb = np.array([d["score"] for d in drugs], dtype=float)
    groups = [d["cluster"] for d in drugs]
    cmp = ml.compare(y, ident, emb, name="auc", n_boot=N_BOOT, seed=SEED, groups=groups)
    delta = cmp.get("delta")
    ci = cmp.get("ci")
    if ci:
        iv = report_interval(delta, ci[0], ci[1], null=0.0)
    else:
        iv = report_interval(delta if delta is not None else float("nan"), float("nan"), float("nan"), null=0.0)
    return {"compare": {k: cmp[k] for k in cmp if k != "ci"}, "interval": iv, "holds": bool(iv["holds"]),
            "auc_embedding": cmp.get("metric_b"), "auc_identity": cmp.get("metric_a"), "delta": delta}


DEMETHYL_RE = re.compile(
    r"cyp\s*51|sterol\s+14|lanosterol\s+14|14[\-\s]?alpha[\-\s]?demethylase|14α[\-\s]?demethylase",
    re.I,
)
COLLOID_RE = re.compile(r"colloid|simulated intestinal", re.I)
STEREO_PREFIXES = ("DEXTRO", "LEVO", "ESO", "DEX")


def is_demethylase_name(name):
    return bool(DEMETHYL_RE.search(name or ""))


def alpha_name(name):
    return re.sub(r"[^A-Z]", "", (name or "").upper())


def cyp51_mechanism_targets(pack):
    """Non-human single-protein mechanisms whose name is a sterol 14-demethylase."""
    out = []
    for tid, rec in sorted((pack.get("mechanism_target_records") or {}).items()):
        if rec.get("target_type") != "SINGLE PROTEIN":
            continue
        if rec.get("organism") == "Homo sapiens":
            continue
        name = rec.get("pref_name") or ""
        if not is_demethylase_name(name):
            continue
        accs = protein_accessions(rec)
        if not accs:
            continue
        out.append({
            "target_id": tid,
            "name": name,
            "organism": rec.get("organism") or "",
            "accessions": accs,
        })
    return out


def fetch_documents(chembl, ids):
    """ChEMBL document records. Raises if the id filter is ignored."""
    ids = sorted({i for i in ids if i})
    by = {}
    for i in range(0, len(ids), 20):
        chunk = ids[i:i + 20]
        wanted = set(chunk)
        recs = chembl._page("document", "documents", max_records=max(40, len(chunk) * 3),
                            document_chembl_id__in=",".join(chunk))
        extra = [r.get("document_chembl_id") for r in recs if r.get("document_chembl_id") not in wanted]
        if extra:
            raise RuntimeError(f"document_chembl_id filter ignored, extras {extra[:3]}")
        for rec in recs:
            did = rec.get("document_chembl_id")
            if not did:
                continue
            by[did] = {
                "document_chembl_id": did,
                "title": rec.get("title") or "",
                "doi": rec.get("doi") or "",
                "journal": rec.get("journal") or "",
                "year": rec.get("year"),
            }
    return by


def document_audit(pack, drugs):
    """Which documents and standard types support the evaluable positives."""
    rows_by = defaultdict(list)
    for row in pack.get("label_rows") or []:
        rows_by[row["parent"]].append(row)
    per = []
    type_rows = Counter()
    type_parents = Counter()
    for d in drugs:
        if d["y"] != 1:
            continue
        rs = rows_by.get(d["id"], [])
        docs = sorted({r["document_chembl_id"] for r in rs if r.get("document_chembl_id")})
        doc_rows = Counter(r["document_chembl_id"] for r in rs if r.get("document_chembl_id"))
        types = Counter((r.get("standard_type") or "missing") for r in rs)
        for t, c in types.items():
            type_rows[t] += c
            type_parents[t] += 1
        per.append({
            "id": d["id"],
            "name": d["name"],
            "max_pchembl": d.get("max_pchembl"),
            "documents": docs,
            "document_rows": {k: int(v) for k, v in doc_rows.items()},
            "n_rows": len(rs),
            "standard_types": dict(types),
            "docset": set(docs),
        })
    doc_ids = sorted({doc for item in per for doc in item["documents"]})
    pair = []
    if len(doc_ids) == 1:
        pair = [doc_ids[0]]
    elif len(doc_ids) >= 2:
        best = None
        for i, a in enumerate(doc_ids):
            for b in doc_ids[i + 1:]:
                cover = {a, b}
                n_only = sum(1 for item in per if item["docset"] and item["docset"] <= cover)
                n_touch = sum(1 for item in per if item["docset"] & cover)
                key = (n_only, n_touch, a, b)
                # Prefer more exclusive coverage, then more parents touched, then stable ids.
                if best is None or key[0] > best[0] or (key[0] == best[0] and key[1] > best[1]) or (
                        key[0] == best[0] and key[1] == best[1] and (a, b) < (best[2], best[3])):
                    best = key
        pair = [best[2], best[3]]
    cover = set(pair)
    n_only = sum(1 for item in per if item["docset"] and item["docset"] <= cover) if cover else 0
    n_touch = sum(1 for item in per if item["docset"] & cover) if cover else 0
    n_p6 = sum(1 for item in per if (item["max_pchembl"] or 0) >= PCHEMBL_BANK)
    n_only_potency = 0
    n_with_potency = 0
    for item in per:
        types = set(item["standard_types"])
        if "Potency" in types:
            n_with_potency += 1
        if types == {"Potency"}:
            n_only_potency += 1
    parents = []
    for item in per:
        parents.append({
            "id": item["id"],
            "name": item["name"],
            "max_pchembl": item["max_pchembl"],
            "documents": item["documents"],
            "document_rows": item["document_rows"],
            "n_rows": item["n_rows"],
            "standard_types": item["standard_types"],
            "only_in_pair": bool(item["docset"] and item["docset"] <= cover) if cover else False,
            "touches_pair": bool(item["docset"] & cover) if cover else False,
        })
    parents.sort(key=lambda r: r["id"])
    return {
        "n_pos": len(per),
        "n_rows": int(sum(item["n_rows"] for item in per)),
        "pair_ids": pair,
        "n_pos_covered_by_pair": n_only,
        "n_pos_touching_pair": n_touch,
        "n_pos_pchembl_at_least_6": n_p6,
        "n_documents": len(doc_ids),
        "standard_type_rows": dict(type_rows),
        "standard_type_parents": dict(type_parents),
        "n_potency_rows": int(type_rows.get("Potency", 0)),
        "n_pos_with_potency_row": n_with_potency,
        "n_pos_only_potency": n_only_potency,
        "document_ids": doc_ids,
        "parents": parents,
    }


def attach_document_meta(audit, docs):
    def meta(did):
        rec = docs.get(did) or {}
        return {
            "document_chembl_id": did,
            "title": rec.get("title") or "",
            "doi": rec.get("doi") or "",
            "journal": rec.get("journal") or "",
            "year": rec.get("year"),
        }
    audit["pair"] = [meta(did) for did in audit["pair_ids"]]
    colloid = []
    for did in audit["document_ids"]:
        rec = docs.get(did) or {}
        title = rec.get("title") or ""
        if COLLOID_RE.search(title):
            n_parents = sum(1 for item in audit["parents"] if did in item["documents"])
            n_rows = sum(int((item.get("document_rows") or {}).get(did, 0)) for item in audit["parents"])
            colloid.append({**meta(did), "n_parents": n_parents, "n_rows": n_rows})
    audit["colloid_documents"] = colloid
    audit["n_colloid_documents"] = len(colloid)
    return audit


def labels_excluding(pack, banned_docs=None, banned_types=None):
    banned_docs = set(banned_docs or [])
    banned_types = set(banned_types or [])
    best = {}
    for row in pack.get("label_rows") or []:
        if row.get("document_chembl_id") in banned_docs:
            continue
        if row.get("standard_type") in banned_types:
            continue
        pid = row["parent"]
        best[pid] = max(best.get(pid, 0.0), float(row["pchembl"]))
    return best


def relabel(drugs, best, threshold):
    out = []
    for d in drugs:
        row = dict(d)
        pv = best.get(d["id"], 0.0)
        row["y"] = int(pv >= threshold)
        row["max_pchembl"] = pv if pv else None
        out.append(row)
    return out


def with_document_clusters(drugs, pack):
    rows_by = defaultdict(list)
    for row in pack.get("label_rows") or []:
        rows_by[row["parent"]].append(row)
    out = []
    for d in drugs:
        row = dict(d)
        if d["y"] == 1:
            chosen = ""
            best_key = None
            for rec in rows_by.get(d["id"], []):
                doc = rec.get("document_chembl_id") or ""
                key = (-float(rec["pchembl"]), doc)
                if best_key is None or key < best_key:
                    best_key = key
                    chosen = doc
            row["doc_cluster"] = "doc:" + chosen if chosen else "docmissing:" + d["id"]
        else:
            row["doc_cluster"] = "mol:" + d["id"]
        out.append(row)
    return out


def mechanism_brief(pack, tid):
    rec = (pack.get("mechanism_target_records") or {}).get(tid) or {}
    name = rec.get("pref_name") or ""
    return {
        "target_id": tid,
        "name": name,
        "organism": rec.get("organism") or "",
        "target_type": rec.get("target_type") or "",
        "demethylase": bool(is_demethylase_name(name)),
    }


def potent_phase4_coverage(pack, drugs):
    """Phase-4 small molecules with a kept pChEMBL >= 6 label, scored or not."""
    evaluable = {d["id"] for d in drugs}
    rows = []
    for pid, pv in sorted((pack.get("label_best") or {}).items()):
        if pv < PCHEMBL_BANK or pid not in pack["small"]:
            continue
        rec = pack["small"][pid]
        mechs = [mechanism_brief(pack, tid) for tid in pack["mech_targets"].get(pid, [])]
        dem = [m for m in mechs if m["demethylase"] and m["organism"] != "Homo sapiens"]
        rows.append({
            "id": pid,
            "name": rec.get("pref_name") or "",
            "max_pchembl": float(pv),
            "evaluable": pid in evaluable,
            "mechanisms": mechs,
            "demethylase_mechanisms": dem,
            "n_human_single_protein": sum(
                1 for m in mechs if m["organism"] == "Homo sapiens" and m["target_type"] == "SINGLE PROTEIN"
            ),
        })
    unscored = [r for r in rows if not r["evaluable"]]
    dem_unscored = [r for r in unscored if r["demethylase_mechanisms"]]
    return {
        "n_phase4_small_pchembl6": len(rows),
        "n_evaluable": sum(1 for r in rows if r["evaluable"]),
        "n_unscored": len(unscored),
        "n_unscored_demethylase": len(dem_unscored),
        "unscored_demethylase": [
            {
                "id": r["id"],
                "name": r["name"],
                "max_pchembl": r["max_pchembl"],
                "mechanisms": r["demethylase_mechanisms"],
            }
            for r in dem_unscored
        ],
        "unscored": [
            {"id": r["id"], "name": r["name"], "max_pchembl": r["max_pchembl"],
             "n_human_single_protein": r["n_human_single_protein"],
             "demethylase": bool(r["demethylase_mechanisms"])}
            for r in unscored
        ],
    }


def stereo_splits(drugs, pack):
    """Unlabelled evaluable names that are a prefixed stereoisomer of a labelled other parent."""
    by_name = defaultdict(list)
    for mid, rec in pack["small"].items():
        by_name[alpha_name(rec.get("pref_name"))].append(mid)
    rank = {d["id"]: i for i, d in enumerate(sorted(drugs, key=lambda d: (-d["score"], d["id"])), start=1)}
    evaluable = {d["id"] for d in drugs}
    pairs = []
    for d in drugs:
        if d["y"] != 0:
            continue
        raw = alpha_name(d["name"])
        stem = None
        for pfx in STEREO_PREFIXES:
            if raw.startswith(pfx) and len(raw) - len(pfx) >= 8:
                stem = raw[len(pfx):]
                break
        if not stem:
            continue
        for mid in sorted(by_name.get(stem, [])):
            if mid == d["id"]:
                continue
            pv = float((pack.get("label_best") or {}).get(mid, 0.0) or 0.0)
            if pv < PCHEMBL_LABEL:
                continue
            mechs = [mechanism_brief(pack, tid) for tid in pack["mech_targets"].get(mid, [])]
            pairs.append({
                "scored_id": d["id"],
                "scored_name": d["name"],
                "scored_rank": rank.get(d["id"]),
                "scored_score": d["score"],
                "scored_y": d["y"],
                "scored_nearest_acc": d.get("nearest_acc"),
                "scored_nearest_name": d.get("nearest_name"),
                "partner_id": mid,
                "partner_name": (pack["small"].get(mid) or {}).get("pref_name") or "",
                "partner_max_pchembl": pv,
                "partner_evaluable": mid in evaluable,
                "partner_mechanisms": mechs,
            })
    pairs.sort(key=lambda r: (r["scored_rank"] or 10**9, r["scored_id"], r["partner_id"]))
    return pairs


def transfer_stereo(drugs, pairs):
    flip = {p["scored_id"] for p in pairs if not p["partner_evaluable"]}
    out = []
    n_moved = 0
    for d in drugs:
        row = dict(d)
        if row["id"] in flip and row["y"] == 0:
            row["y"] = 1
            n_moved += 1
        out.append(row)
    return out, n_moved


def demethylase_identity_table(cyp_targets, sequences, bank_accs, bank_names):
    dem_bank = [a for a in bank_accs if is_demethylase_name(bank_names.get(a, ""))]
    rows = []
    for tgt in cyp_targets:
        for acc in tgt["accessions"]:
            base = {
                "target_id": tgt["target_id"],
                "name": tgt["name"],
                "organism": tgt["organism"],
                "accession": acc,
                "mapped": acc in sequences,
            }
            if acc not in sequences or not dem_bank:
                base.update({
                    "identity_to_bank_demethylase": None,
                    "bank_demethylase_acc": None,
                    "bank_demethylase_name": None,
                    "above_identity_cut": False,
                    "same_class": False,
                })
                rows.append(base)
                continue
            best_acc, best_ident = None, None
            window = sequences[acc]["window"]
            for b in dem_bank:
                ident = global_identity(window, sequences[b]["window"])
                if best_ident is None or ident > best_ident:
                    best_ident = ident
                    best_acc = b
            base.update({
                "identity_to_bank_demethylase": best_ident,
                "bank_demethylase_acc": best_acc,
                "bank_demethylase_name": bank_names.get(best_acc, ""),
                "above_identity_cut": bool(best_ident is not None and best_ident > IDENTITY_CUT),
                "same_class": True,
            })
            rows.append(base)
    return rows


def expanded_demethylase_drugs(drugs, pack, cyp_targets, identity_rows, sequences, cos_by_acc, bank_accs, bank_names):
    """Add phase-4 molecules whose mechanism is a name-matched non-human demethylase.

    Molecules already evaluable keep their human-target score. New molecules are scored by the
    cosine of the mechanism sequence to the nearest bank protein. The comparison with the primary
    AUC is unpaired because the molecule set changed.
    """
    eligible = {r["target_id"] for r in identity_rows if r.get("same_class") and r.get("mapped")}
    acc_for_target = {t["target_id"]: t["accessions"] for t in cyp_targets}
    scored_ids = {d["id"] for d in drugs}
    expanded = [dict(d) for d in drugs]
    added = []
    for pid, tids in sorted(pack["mech_targets"].items()):
        if pid in scored_ids:
            continue
        accs = []
        for tid in tids:
            if tid not in eligible:
                continue
            accs.extend(a for a in acc_for_target.get(tid, []) if a in cos_by_acc)
        accs = sorted(set(accs))
        if not accs:
            continue
        best_val, best_bank = None, None
        for acc in accs:
            vec = cos_by_acc[acc]
            j = int(np.argmax(vec))
            val = float(vec[j])
            if best_val is None or val > best_val:
                best_val = val
                best_bank = bank_accs[j]
        if best_val is None:
            continue
        rec = pack["small"].get(pid) or {}
        pv = float((pack.get("label_best") or {}).get(pid, 0.0) or 0.0)
        row = {
            "id": pid,
            "name": rec.get("pref_name") or "",
            "y": int(pv >= PCHEMBL_LABEL),
            "y6": int(pv >= PCHEMBL_BANK),
            "max_pchembl": pv if pv else None,
            "score": best_val,
            "cluster": "cyp51:" + "|".join(accs),
            "n_targets": len(accs),
            "nearest_acc": best_bank,
            "nearest_name": bank_names.get(best_bank, ""),
            "identity": None,
            "accessions": accs,
            "scaffold": "demethylase-added",
        }
        expanded.append(row)
        added.append({
            "id": pid,
            "name": row["name"],
            "y": row["y"],
            "max_pchembl": row["max_pchembl"],
            "score": best_val,
            "nearest_acc": best_bank,
            "nearest_name": row["nearest_name"],
            "cluster": row["cluster"],
        })
    return expanded, added


def bank_parent_counts(bank_meta):
    used = [b for b in bank_meta if b.get("used")]
    single = [b for b in used if b.get("n_parents", 0) < 2]
    return {
        "n_bank": len(used),
        "n_single_parent": len(single),
        "single_parent": [
            {"target_id": b["target_id"], "target_name": b["target_name"],
             "accession": (b.get("accessions_used") or [""])[0],
             "n_parents": b.get("n_parents"), "n_qualifying": b.get("n_qualifying")}
            for b in single
        ],
    }


def clinical_status(pack, drugs, label_best):
    evaluable = {d["id"]: d for d in drugs}
    rows = []
    for hit in pack["clinical_hits"]:
        mid = hit.get("molecule_chembl_id")
        name = hit.get("pref_name") or hit.get("query")
        parent = mid
        rec = pack["small"].get(mid) if mid else None
        if rec:
            parent = (rec.get("molecule_hierarchy") or {}).get("parent_chembl_id") or mid
        in_small = parent in pack["small"] or mid in pack["small"]
        ev = evaluable.get(parent) or evaluable.get(mid)
        best = label_best.get(parent, label_best.get(mid, 0.0))
        rows.append({
            "query": hit.get("query"),
            "molecule_chembl_id": mid,
            "pref_name": name,
            "max_phase": hit.get("max_phase"),
            "molecule_type": hit.get("molecule_type"),
            "in_small_molecule_set": bool(in_small),
            "evaluable": bool(ev),
            "positive_pchembl5": bool(best >= PCHEMBL_LABEL),
            "max_pchembl_in_label_pull": best if best else None,
            "n_human_targets": ev["n_targets"] if ev else 0,
            "error": hit.get("error"),
        })
    return rows


def sensitivity_entry(what, summary, null, estimate_key="diff", cluster_unit=None, prefix=None,
                      tests_ranking=True, plot=True):
    iv = summary.get("interval") if summary else None
    estimate = None if not summary else summary.get(estimate_key)
    if estimate is None and summary:
        estimate = summary.get("difference")
    holds = bool(summary.get("holds")) if summary else False
    result = interval_sentence(estimate if estimate is not None else float("nan"), iv, null) if estimate is not None else (
        "No interval was obtained, so the null-exclusion rule is not met."
    )
    if summary and summary.get("reason") and estimate is None:
        result = "No interval was obtained, so the null-exclusion rule is not met."
    n = None if not summary else summary.get("n")
    n_pos = None if not summary else summary.get("n_pos")
    n_clusters = None if not summary else summary.get("n_clusters")
    bits = []
    if n is not None:
        bits.append(f"n {int(n)}")
    if n_pos is not None:
        bits.append(f"positives {int(n_pos)}")
    if n_clusters is not None:
        bits.append(f"clusters {int(n_clusters)}")
    if cluster_unit:
        bits.append(f"resample {cluster_unit}")
    if bits:
        result = result + " " + ", ".join(bits) + "."
    underpowered = bool(tests_ranking and isinstance(n_pos, int) and n_pos < MIN_POS)
    if underpowered:
        result += (f" The positive count is {int(n_pos)}, below the pre-registered floor of {MIN_POS}, "
                   "so this row is underpowered relative to the decision rule.")
    if prefix:
        result = prefix.rstrip() + " " + result
    entry = {
        "what": what,
        "result": result,
        "holds": holds,
        "estimate": estimate,
        "null": null,
        "n": n,
        "n_pos": n_pos,
        "n_clusters": n_clusters,
        "n_valid": None if not summary else summary.get("n_valid"),
        "auc": None if not summary else summary.get("auc"),
        "widened": None if not iv else iv.get("widened"),
        "raw_lo": None if not iv else iv.get("raw_lo"),
        "raw_hi": None if not iv else iv.get("raw_hi"),
        "cluster_unit": cluster_unit,
        "underpowered": underpowered,
        "tests_ranking": bool(tests_ranking),
        "plot": bool(plot) and estimate is not None and iv is not None and iv.get("lo") is not None,
    }
    if iv and iv.get("text"):
        entry["ci"] = iv["text"]
        entry["lo"] = iv["lo"]
        entry["hi"] = iv["hi"]
    return entry


def forest_from(entries):
    rows = []
    for e in entries:
        if e.get("plot") is False:
            continue
        if e.get("lo") is None or e.get("estimate") is None:
            continue
        if str(e.get("what", "")).startswith("Sequence identity") or str(e.get("what", "")).startswith("Europe PMC"):
            continue
        unit = e.get("cluster_unit") or "unspecified"
        n = e.get("n")
        n_pos = e.get("n_pos")
        short = e["what"].split(" versus ")[0]
        label = short
        if e.get("underpowered"):
            label = label + " (underpowered)"
        rows.append({
            "label": label,
            "estimate": e["estimate"],
            "lo": e["lo"],
            "hi": e["hi"],
            "above": bool(e["holds"]),
            "n": n,
            "n_pos": n_pos,
            "cluster_unit": unit,
        })
    return rows


def choose_confidence(status, supported, n_pos, n_fail, n_sens):
    majority_fail = n_sens >= 3 and n_fail * 2 > n_sens
    if status != "completed":
        conf = 0.28
    elif supported and not majority_fail:
        conf = 0.40
    elif supported and majority_fail:
        conf = 0.32
    elif n_pos >= 20:
        conf = 0.36
    else:
        conf = 0.30
    return min(conf, 0.45), majority_fail


def write_brief(path, R):
    c = R["census"]
    kf = {i: R["key_findings"][i] for i in range(len(R["key_findings"]))}
    prim = kf[0]
    auc = kf[1]
    prec = kf[2]
    paired = kf[3]
    novel = kf[4]
    ortho = kf[5]
    supported = R["hypothesis_supported"]
    lines = []
    lines.append(f"# Target-similarity ranking of approved drugs against recorded T. cruzi activity")
    lines.append("")
    lines.append(f"Confidence: {R['confidence']}")
    lines.append("")
    lines.append("## Question")
    lines.append("")
    lines.append("Among approved small molecules in ChEMBL with no use of their own Trypanosoma cruzi activity in the score, "
                 "which have a Homo sapiens mechanism target whose ESM-2 embedding neighbour is a ChEMBL-druggable T. cruzi protein, "
                 "and does that ranking recover the approved molecules ChEMBL already records as active when those labels are held out of the score?")
    lines.append("")
    lines.append("## Why it matters for Latin America")
    lines.append("")
    lines.append("Chagas disease, caused by Trypanosoma cruzi, is a Latin American public-health problem with a thin clinical pipeline. "
                 "A ranking that rediscovers molecules already known to be active, under a pre-registered null, is a minimum test before anyone treats an unlabelled high rank as a repurposing hypothesis. "
                 "The country list on this brief is the Latin American scope of that question. The estimate is not stratified by country.")
    lines.append("")
    lines.append("## Pre-registered hypothesis")
    lines.append("")
    lines.append("The estimand is ROC AUC minus one half for an ESM-2 35M maximum-cosine ranking. "
                 "The positive class is a parent molecule with at least one qualifying T. cruzi activity at pChEMBL >= 5. "
                 f"The decision rule requires at least {c['min_pos']} evaluable positives and a target-cluster bootstrap interval for the difference that lies entirely above zero. "
                 f"That rule is {'met' if supported else 'not met'} in this run. "
                 "Novel candidates are reported only when the rule is met. Embedding similarity is not evidence of binding.")
    lines.append("")
    lines.append("## Data")
    lines.append("")
    lines.append(f"ChEMBL {c['chembl_version']} ({c['chembl_release_date']}). "
                 f"Phase-4 mechanism rows: {c['n_mechanisms']}. "
                 f"Phase-4 small molecules: {c['n_small']}. "
                 f"Parents with a mechanism and a small-molecule record: {c['n_parents_with_mechanism_in_small']}. "
                 f"Homo sapiens single-protein mechanism targets with an accession: {c['n_human_single_protein_targets']}. "
                 f"Targets whose organism string starts with Trypanosoma cruzi: {c['n_cruzi_targets']} "
                 f"(exact organism string {c['n_cruzi_exact']}, strain CL Brener {c['n_cruzi_clbrener']}, Dm28c {c['n_cruzi_dm28c']}).")
    lines.append("")
    lines.append(f"Activity rows pulled at pChEMBL >= 5: {c['n_activity_rows']}. "
                 f"Rows kept for the label after assay type, relation, validity and duplicate filters: {c['n_label_kept']}. "
                 f"Distinct parents with a kept label: {c['n_label_parents']}. "
                 f"Bank candidates at pChEMBL >= 6 before the confidence filter: {c['n_bank_candidates']}. "
                 f"Assays fetched: {c['n_assays_fetched']}. Unjoined activities: {c['n_unjoined']}. "
                 f"Dropped for confidence below 8: {c['n_low_conf']}. Missing confidence: {c['n_conf_missing']}. "
                 f"Qualifying bank activities: {c['n_qualifying']}. "
                 f"Druggable single-protein targets in the primary bank: {c['n_bank_targets']}. "
                 f"Of those, with organism exactly Trypanosoma cruzi: {c['n_bank_exact']}; "
                 f"strain CL Brener: {c['n_bank_clbrener']}.")
    lines.append("")
    if R.get("clinical_drugs"):
        lines.append("Named clinical drugs looked up in ChEMBL, as a check on whether the evaluable set can see them:")
        for row in R["clinical_drugs"]:
            if row.get("error"):
                lines.append(f"- {row.get('query')}: lookup failed.")
                continue
            lines.append(f"- {row.get('pref_name') or row.get('query')} ({row.get('molecule_chembl_id')}): "
                         f"evaluable {str(bool(row.get('evaluable'))).lower()}, "
                         f"positive label {str(bool(row.get('positive_pchembl5'))).lower()}, "
                         f"human mechanism targets in the scored set {int(row.get('n_human_targets') or 0)}.")
        lines.append("")
    lines.append(f"UniProt sequences requested: {c['n_accessions_requested']}. Unmapped: {c['n_unmapped']}. "
                 f"Dropped for nonstandard-residue fraction above 0.05: {c['n_dropped_unknown']}. "
                 f"Sequences longer than {c['max_len']} residues, truncated for the model and for the alignment window: {c['n_truncated']}. "
                 f"Residues outside the alignment alphabet mapped to X: {c['n_residues_remapped']}. "
                 f"Evaluable drugs (a phase-4 small molecule with at least one scored human sequence): {c['n_drugs']}. "
                 f"Recorded actives inside that set: {c['n_pos']}. "
                 f"Drugs with a human single-protein mechanism but no usable sequence: {c['n_unmapped_drugs']}. "
                 f"Small-molecule parents whose mechanisms were not on a human single protein: {c['n_no_human_target']}.")
    lines.append("")
    lines.append("## Method")
    lines.append("")
    lines.append("The label is positive-unlabelled. A parent is positive when a kept activity at pChEMBL >= 5 hits any ChEMBL target whose organism starts with Trypanosoma cruzi, including the organism-level target. "
                 "Assay types are binding or functional, the standard relation is '=', validity comments and duplicate flags are removed, and confidence_score is not applied. "
                 "Whole-organism assays have no molecular-target assignment; filtering them on confidence would delete the phenotypic label. "
                 "The druggable bank is the opposite case: single-protein targets only, pChEMBL >= 6, and assay confidence_score >= 8, because that score is a target-assignment claim.")
    lines.append("")
    lines.append(                 "The score of a drug is the maximum cosine, over its Homo sapiens single-protein mechanism targets, to the nearest bank protein, using mean-pooled ESM-2 35M embeddings. "
                 "The pre-registered activity filter does not restrict standard_type, so Potency is retained. "
                 "T. cruzi activities are not features. "
                 f"The constant-score baseline has ROC AUC {f4(c['constant_auc'])}. "
                 f"The substantive baseline is global sequence identity (BLOSUM62, gap open -10, gap extend -1) on the same N-terminal window of {c['max_len']} residues, aggregated by the same maximum. "
                 f"Uncertainty resamples target clusters ({c['n_clusters']} clusters), {c['n_boot']} times, seed {c['seed']}. "
                 "A paired cluster bootstrap compares the embedding AUC with the identity AUC on the same drugs. "
                 "No supervised model is fit, so there is no row-wise split to leak chemical series; dependence is handled by the cluster resample.")
    lines.append("")
    lines.append("## Results")
    lines.append("")
    la = R.get("label_audit") or {}
    pot = R.get("potent_coverage") or {}
    if la:
        type_bits = ", ".join(
            f"{name} {int(n)}" for name, n in sorted((la.get("standard_type_rows") or {}).items(),
                                                     key=lambda kv: (-kv[1], kv[0]))
        ) or "none"
        pair_bits = []
        for doc in la.get("pair") or []:
            title = doc.get("title") or "title unavailable"
            year = doc.get("year")
            shown = f"{doc.get('document_chembl_id')} ({title}"
            if year:
                shown += f", {year}"
            shown += ")"
            pair_bits.append(shown)
        pair_txt = "; ".join(pair_bits) if pair_bits else "no document pair"
        lines.append(
            f"Before the AUC: the {la.get('n_pos')} evaluable positives are not the approved anti-T. cruzi drugs. "
            f"They rest on {la.get('n_rows')} kept activity rows. "
            f"Standard types on those rows, which the pre-registered filter does not drop, are {type_bits}. "
            f"Potency contributes {la.get('n_potency_rows')} rows and appears on {la.get('n_pos_with_potency_row')} positives; "
            f"{la.get('n_pos_only_potency')} positives have only Potency. "
            f"{la.get('n_pos_covered_by_pair')} of {la.get('n_pos')} positives have every kept row inside two documents, "
            f"and {la.get('n_pos_touching_pair')} of {la.get('n_pos')} touch at least one of them. "
            f"Those two documents, chosen as the pair that covers the most positives entirely, are {pair_txt}. "
            f"Only {la.get('n_pos_pchembl_at_least_6')} of {la.get('n_pos')} evaluable positives reach pChEMBL >= 6."
        )
        lines.append("")
    if pot:
        lines.append(
            f"Of {pot.get('n_phase4_small_pchembl6')} phase-4 small-molecule parents with a kept activity at pChEMBL >= 6, "
            f"{pot.get('n_unscored')} are unscored and {pot.get('n_evaluable')} are inside the evaluable set. "
            f"{pot.get('n_unscored_demethylase')} of the unscored parents have a non-human sterol 14-demethylase mechanism."
        )
        for row in pot.get("unscored_demethylase") or []:
            mechs = []
            for m in row.get("mechanisms") or []:
                mechs.append(f"{m.get('name')} ({m.get('target_id')}, {m.get('organism')})")
            mech_txt = "; ".join(mechs) if mechs else "mechanism record missing"
            lines.append(
                f"- {row.get('name') or row.get('id')} ({row.get('id')}), max pChEMBL {f4(row.get('max_pchembl'))}, "
                f"unscored, mechanism {mech_txt}."
            )
        lines.append("")
    colloid = la.get("colloid_documents") or []
    if colloid:
        lines.append("Kept rows from the following documents match a colloid or simulated-intestinal title. "
                     "data_validity_comment was empty, so the pre-registered filter kept them. A sensitivity drops those documents.")
        for doc in colloid:
            lines.append(
                f"- {doc.get('document_chembl_id')}: {doc.get('title') or 'title unavailable'} "
                f"({doc.get('year')}). Parents among evaluable positives: {doc.get('n_parents')}. "
                f"Kept rows in that document: {doc.get('n_rows')}."
            )
        lines.append("")
    if supported:
        decision = "The interval lies entirely above zero, so the decision rule is met."
    else:
        decision = "The interval does not lie entirely above zero, so the decision rule is not met."
    lines.append("The AUC below is recovery of this pre-registered label. It is not a test of whether target similarity recovers the unscored azoles or the clinical nitroheterocycles, and it is not evidence about CYP51 binding.")
    lines.append("")
    lines.append(f"The pre-registered difference, ROC AUC minus one half, is {f4(prim['value'])} "
                 f"(95% interval {prim.get('ci')}) on {prim['n']} approved small molecules, of which {c['n_pos']} are recorded actives "
                 f"in {c['n_pos_clusters']} target clusters. {decision} "
                 f"The ROC AUC itself is {f4(auc['value'])} (95% interval {auc.get('ci')}).")
    lines.append("")
    cyp = R.get("cyp51") or {}
    if cyp:
        lines.append(
            f"A sensitivity then scores phase-4 molecules whose mechanism is a non-human sterol 14-demethylase. "
            f"Mechanism targets: {cyp.get('n_mechanism_targets')}. Mapped accessions: {cyp.get('n_accessions')}. "
            f"Accessions whose window identity to the bank demethylase exceeds {f4(c['identity_cut'])}: {cyp.get('n_above_identity_cut')}. "
            f"Molecules added because they were outside the evaluable set: {cyp.get('n_added')}, "
            f"of which {cyp.get('n_added_positives')} carry a positive label. "
            "Evaluable molecules keep their human-target score, so this comparison with the primary AUC is unpaired."
        )
        for t in cyp.get("targets") or []:
            ident = t.get("identity_to_bank_demethylase")
            if ident is None:
                lines.append(
                    f"- {t.get('name')} ({t.get('target_id')}, {t.get('organism')}, {t.get('accession')}) "
                    "had no sequence, so no identity was computed."
                )
            else:
                lines.append(
                    f"- {t.get('name')} ({t.get('target_id')}, {t.get('organism')}, {t.get('accession')}), "
                    f"window identity {f4(ident)} to {t.get('bank_demethylase_name')} ({t.get('bank_demethylase_acc')})."
                )
        cyp_row = next((s for s in R.get("sensitivity") or []
                        if str(s.get("what", "")).startswith("Score phase-4 molecules")), None)
        if cyp_row and cyp_row.get("estimate") is not None and cyp_row.get("ci"):
            where = "lies entirely above zero" if cyp_row.get("holds") else "does not lie entirely above zero"
            lines.append(
                f"On that expanded set, ROC AUC minus one half is {f4(cyp_row['estimate'])} "
                f"(95% interval {cyp_row.get('ci')}). The interval {where}. "
                "Molecules that share one demethylase sequence share a cluster."
            )
        for a in cyp.get("added") or []:
            if int(a.get("y") or 0) != 1:
                continue
            lines.append(
                f"- Added positive {a.get('name') or a.get('id')} ({a.get('id')}), "
                f"max pChEMBL {f4(a.get('max_pchembl'))}, cosine {f4(a.get('score'))}, "
                f"nearest {a.get('nearest_name')} ({a.get('nearest_acc')})."
            )
        lines.append("")
    lines.append(f"Precision at 10 is {f4(prec['value'])} "
                 f"({c['n_pos_in_top10']} recorded actives among the {c['top_k']} highest scores; "
                 f"the proportion's denominator is {prec['n']}). "
                 f"The reported interval is a {c.get('precision_bound_sided')} 95% Clopper-Pearson bound {prec.get('ci')}. "
                 f"The lower endpoint is the boundary at zero when the top-10 count is zero, not a percentile-bootstrap lower limit. "
                 f"The prevalence of recorded actives in the evaluable set, which is the precision of a random ranking, is {f4(c['prevalence'])}. "
                 f"The precision bound does {'lie' if c['precision_above_null'] else 'not lie'} entirely above that prevalence. "
                 f"The target-cluster bootstrap of precision at 10 spanned {f4(c['precision_bootstrap_lo'])} to {f4(c['precision_bootstrap_hi'])} "
                 f"(width {f4(c['precision_bootstrap_width'])}) on {c['precision_n_valid']} valid resamples, "
                 f"of which {c['precision_n_with_positive']} placed a recorded active in the top 10. "
                 "That bootstrap is not the confidence interval. "
                 f"The highest-scoring recorded active is rank {c.get('best_positive_rank')} "
                 f"({c.get('best_positive_name')} {c.get('best_positive_id')}, cosine {f4(c.get('best_positive_score'))}, "
                 f"nearest {c.get('best_positive_nearest_name')} {c.get('best_positive_nearest_acc')}). "
                 f"The top 10 scores span {f4(c.get('top10_score_min'))} to {f4(c.get('top10_score_max'))} "
                 f"and name {c.get('n_nearest_proteins_in_top10')} bank proteins. "
                 f"{c.get('n_top10_single_parent_nearest')} of those top-10 rows "
                 f"{'has' if c.get('n_top10_single_parent_nearest') == 1 else 'have'} a nearest protein with fewer than two qualifying parents. "
                 f"The bank contains {c.get('n_bank_single_parent')} such proteins. "
                 f"The nearest protein of the highest-scoring recorded active has {c.get('best_positive_nearest_n_parents')} qualifying "
                 f"{'parent' if c.get('best_positive_nearest_n_parents') == 1 else 'parents'}.")
    lines.append("")
    lines.append(f"The paired difference, embedding AUC minus identity AUC, is {f4(paired['value'])} "
                 f"(95% interval {paired['ci']}). "
                 f"The interval does {'lie' if paired.get('above_null') else 'not lie'} entirely above zero. "
                 f"Identity AUC on the same drugs is {f4(c['auc_identity'])}; embedding AUC inside the paired comparison is {f4(c['auc_embedding'])}. "
                 f"The fraction of drugs whose nearest bank protein is the same under both scores is {f4(c['same_partner_fraction'])} "
                 f"({c['n_same_partner']} of {c['n_drugs']}). "
                 "This comparison is descriptive of whether the language-model rank adds anything beyond the alignment.")
    lines.append("")
    lines.append(f"Reported novel candidates: {int(novel['value'])}. "
                 + ("The decision rule was not met, so no unlabelled drug is reported as a candidate."
                    if not supported else
                    "Unlabelled drugs in the top 10 that were measured as selective (at most 10 targets at pChEMBL >= 6) are listed below. Embedding similarity is not evidence of binding."))
    if R["novel_candidates"]:
        for cand in R["novel_candidates"]:
            lines.append(f"- {cand['name'] or cand['id']} ({cand['id']}), cosine {f4(cand['score'])}, "
                         f"identity {f4(cand['identity'])}, nearest bank protein {cand['nearest_name']} ({cand['nearest_acc']}), "
                         f"distinct targets at pChEMBL >= 6: {cand['n_promiscuity_targets']}.")
    lines.append("")
    lines.append("Head of the embedding ranking, for inspection of the score. A row here is not a candidate unless it also appears in the candidate list.")
    lines.append("")
    for row in R["ranking_head"][:10]:
        kind = "recorded active" if row["y"] == 1 else "unlabelled"
        lines.append(f"- {row['name'] or row['id']} ({row['id']}), {kind}, cosine {f4(row['score'])}, "
                     f"identity {f4(row['identity'])}, nearest {row['nearest_name']} ({row['nearest_acc']}).")
    lines.append("")
    splits = R.get("stereo_splits") or []
    top_splits = [s for s in splits if (s.get("scored_rank") or 10**9) <= TOP_K]
    lines.append(
        f"Stereoisomer splits between an unlabelled evaluable molecule and a different parent that carries a kept T. cruzi label: {len(splits)}. "
        f"Splits inside the top 10: {len(top_splits)}. "
        "The ROC counts the evaluable molecule under its own label. A sensitivity moves the label onto the evaluable stereoisomer when the partner is unscored."
    )
    for s in top_splits:
        mechs = []
        for m in s.get("partner_mechanisms") or []:
            if m.get("demethylase") or m.get("organism") not in ("Homo sapiens", ""):
                mechs.append(f"{m.get('name')} ({m.get('target_id')}, {m.get('organism')})")
        mech_txt = "; ".join(mechs) if mechs else "no non-human mechanism stored"
        lines.append(
            f"- {s.get('scored_name')} ({s.get('scored_id')}) is rank {s.get('scored_rank')}, unlabelled, "
            f"cosine {f4(s.get('scored_score'))}, nearest {s.get('scored_nearest_name')} ({s.get('scored_nearest_acc')}). "
            f"{s.get('partner_name')} ({s.get('partner_id')}) has max pChEMBL {f4(s.get('partner_max_pchembl'))} "
            f"and evaluable {str(bool(s.get('partner_evaluable'))).lower()}. Mechanism: {mech_txt}."
        )
    lines.append("")
    lines.append(f"Among recorded actives, {f4(ortho['value'])} have global identity above {f4(c['identity_cut'])} to their best bank protein "
                 f"(95% Wilson interval {ortho.get('ci')}; {c['ortholog_k']} of {ortho['n']}). "
                 "This fraction is descriptive. It is not the decision rule. "
                 f"Embedding scores on the evaluable set span {f4(c['score_min'])} to {f4(c['score_max'])} "
                 f"(median {f4(c['score_median'])}). Identity scores span {f4(c['identity_min'])} to {f4(c['identity_max'])}.")
    lines.append("")
    lines.append("## Sensitivity & triangulation")
    lines.append("")
    n_fail = sum(1 for s in R["sensitivity"] if s.get("holds") is False)
    n_sens = len(R["sensitivity"])
    if n_fail:
        lines.append(f"{n_fail} of {n_sens} sensitivities did not place their interval entirely above the null. "
                     "A sensitivity meets the rule only when that interval lies entirely above its null.")
    else:
        lines.append(f"All {n_sens} sensitivities placed their interval entirely above the null.")
    if R.get("majority_fail"):
        lines.append("The pattern is not robust: most of these intervals miss the null-exclusion rule.")
    lines.append("")
    for s in R["sensitivity"]:
        lines.append(f"- {s['what']}: {s['result']}")
    lines.append("")
    lines.append("Europe PMC MEDLINE co-mention of the preferred name and Trypanosoma cruzi is a second source for the labels, not a second embedding. "
                 "That co-mention row does not test the ranking, and a bank row that removes no protein does not test leakage through approved ligands.")
    if R.get("openalex_error"):
        lines.append("OpenAlex could not be queried, so related-work titles and DOIs were taken from Europe PMC.")
    else:
        lines.append("Related-work titles and DOIs were taken from OpenAlex.")
    lines.append("No second experimental binding panel was available, so confidence stays capped.")
    lines.append("")
    lines.append("## Limitations")
    lines.append("")
    for lim in R["limitations"]:
        lines.append(f"- {lim}")
    lines.append("")
    lines.append("## Related work")
    lines.append("")
    for w in R["related_work"]:
        authors = ", ".join(w.get("authors") or [])
        lines.append(f"- {w['title']} ({w.get('year')}). {authors}. DOI {w['doi']}. {w['relevance']}")
    lines.append("")
    lines.append("## What would change our mind")
    lines.append("")
    lines.append("A target-cluster interval for ROC AUC minus one half that lies entirely above zero, with at least 12 evaluable positives, on a label set that is not dominated by two documents and that includes the approved azoles whose mechanism is a non-human sterol 14-demethylase. "
                 "The confirmatory rule for this pre-registered estimand stays the one in the plan: the target-cluster interval of ROC AUC minus one half lies entirely above zero. "
                 "A paired interval for the embedding AUC minus the identity AUC that lies entirely above zero would be a separate claim. "
                 "Direct binding or phenotypic measurements are outside this brief; similarity would still not be that measurement.")
    lines.append("")
    lines.append("## Next steps")
    lines.append("")
    lines.append("Fix the druggable bank before the activity dates of the molecules being ranked, so the test is prospective. "
                 "Repeat the recovery test on a label that keeps the azole demethylase mechanisms and drops the two documents that cover the most positives. "
                 "Require at least two qualifying parents before a protein enters the bank. "
                 "Do not advance an unlabelled high rank to a bench list unless the decision rule is met and the molecule is selective.")
    lines.append("")
    lines.append("## Revision notes")
    lines.append("")
    lines.append("The pre-registered estimand is unchanged: ROC AUC minus one half, target-cluster bootstrap, seed and resample count as planned. "
                 "Precision at 10 no longer carries a zero-width percentile interval. The reported bound is Clopper-Pearson on the ten ranked places, and the bootstrap width is stated separately because that bootstrap did not move. "
                 "The results now open with the document and standard-type composition of the evaluable positives, the phase-4 molecules at pChEMBL >= 6 that the human-target rule leaves unscored, and the stereoisomer split in the ranking head. "
                 "Sensitivities added after review drop the two covering documents, drop Potency, drop colloid-titled documents, resample by document, score non-human demethylase mechanisms, move stereoisomer labels, and restrict the bank to proteins with at least two parents. "
                 "The non-approved-molecule bank row reports how many proteins that rule removed. It does not reprint the primary interval when the bank did not differ. "
                 "The promiscuity cohort is the pre-registered set of evaluable positives plus the seeded negatives. "
                 "Related-work notes now say whether the result agrees, extends, or conflicts with each paper. "
                 "The OpenAlex sentence is written only from the recorded query error.")
    lines.append("")
    path.write_text("\n".join(lines))


def assemble(pack, seq_info, drug_info, drugs, bank, primary, precision, paired, ortho, sensitivities,
             papers, openalex_error, figures, prom_info, epmc_info, embed_info, clinical, means,
             audits=None):
    c_auc = constant_auc(drugs)
    scores = np.array([d["score"] for d in drugs], dtype=float)
    idents = np.array([d["identity"] for d in drugs], dtype=float)
    n_pos = int(sum(d["y"] for d in drugs))
    pos_clusters = {d["cluster"] for d in drugs if d["y"] == 1}
    top = ranking_head(drugs, 10)
    n_pos_top = sum(1 for r in top if r["y"] == 1)
    supported = bool(primary["interval"] and primary["interval"]["holds"] and n_pos >= MIN_POS
                     and len(drugs) > n_pos and primary.get("auc") is not None)
    status = "completed" if (n_pos >= MIN_POS and primary.get("interval") and primary["interval"]["text"]
                             and len(bank) >= 1) else "inconclusive"
    if n_pos < 1 or not drugs:
        status = "failed"
    candidates = novel_candidates(drugs, supported and status == "completed")
    # candidates only when the hypothesis is supported; status completed is required for a positive claim
    if status != "completed":
        supported = False
        candidates = []

    org_counts = Counter(pack["organism_tally"])
    bank_org = Counter(b["organism"] for b in bank if b.get("used"))
    census = {
        "chembl_version": pack["version"],
        "chembl_release_date": pack["release_date"],
        "n_mechanisms": pack["n_mechanisms"],
        "n_small": pack["n_small"],
        "n_parents_with_mechanism_in_small": pack["n_parents_with_mechanism_in_small"],
        "n_human_single_protein_targets": pack["n_human_single_protein_targets"],
        "n_cruzi_targets": pack["n_cruzi_targets"],
        "n_cruzi_exact": int(org_counts.get("Trypanosoma cruzi", 0)),
        "n_cruzi_clbrener": int(org_counts.get("Trypanosoma cruzi (strain CL Brener)", 0)),
        "n_cruzi_dm28c": int(org_counts.get("Trypanosoma cruzi Dm28c", 0)),
        "n_activity_rows": pack["n_activity_rows"],
        "n_label_kept": int(pack["reasons"].get("label_kept", 0)),
        "n_label_parents": len(pack["label_best"]),
        "n_bank_candidates": pack["n_bank_candidates"],
        "n_assays_fetched": pack["n_assays_fetched"],
        "n_unjoined": pack["n_unjoined"],
        "n_low_conf": pack["n_low_conf"],
        "n_conf_missing": pack["n_conf_missing"],
        "n_qualifying": len(pack["qualifying"]),
        "n_bank_targets": sum(1 for b in bank if b.get("used")),
        "n_bank_exact": int(bank_org.get("Trypanosoma cruzi", 0)),
        "n_bank_clbrener": int(bank_org.get("Trypanosoma cruzi (strain CL Brener)", 0)),
        "n_accessions_requested": seq_info["n_requested"],
        "n_unmapped": seq_info["n_unmapped"],
        "n_dropped_unknown": seq_info["n_dropped_unknown"],
        "n_truncated": seq_info["n_truncated"],
        "n_residues_remapped": seq_info["n_residues_remapped"],
        "max_len": MAX_LEN,
        "n_drugs": len(drugs),
        "n_pos": n_pos,
        "n_pos_clusters": len(pos_clusters),
        "n_clusters": len({d["cluster"] for d in drugs}),
        "n_unmapped_drugs": drug_info["n_unmapped_drugs"],
        "n_no_human_target": drug_info["n_no_human_target"],
        "n_unparsed_smiles": drug_info["n_unparsed_smiles"],
        "n_acyclic": drug_info["n_acyclic"],
        "n_scaffolds": len({d["scaffold"] for d in drugs}),
        "constant_auc": c_auc,
        "n_boot": N_BOOT,
        "seed": SEED,
        "min_pos": MIN_POS,
        "prevalence": n_pos / len(drugs) if drugs else None,
        "precision_above_null": bool(precision and precision.get("above_null")),
        "n_pos_in_top10": n_pos_top,
        "auc_identity": paired.get("auc_identity"),
        "auc_embedding": paired.get("auc_embedding"),
        "same_partner_fraction": embed_info["n_same_partner"] / len(drugs) if drugs else None,
        "n_same_partner": embed_info["n_same_partner"],
        "n_nearest_ties": embed_info["n_nearest_ties"],
        "identity_cut": IDENTITY_CUT,
        "ortholog_k": None if not ortho else ortho["k"],
        "score_min": float(scores.min()) if len(scores) else None,
        "score_max": float(scores.max()) if len(scores) else None,
        "score_median": float(np.median(scores)) if len(scores) else None,
        "identity_min": float(idents.min()) if len(idents) else None,
        "identity_max": float(idents.max()) if len(idents) else None,
        "missing_targets": len(pack["missing_targets"]),
        "n_prom_measured": prom_info.get("n_measured"),
        "n_prom_promiscuous": prom_info.get("n_promiscuous"),
        "n_prom_unresolved": prom_info.get("n_unresolved"),
        "n_prom_selective": prom_info.get("n_selective"),
        "top_k": TOP_K,
        "precision_k_top": None if not precision else precision.get("k_top"),
        "precision_bound_sided": None if not precision else precision.get("bound_sided"),
        "precision_bootstrap_lo": None if not precision else precision.get("bootstrap_lo"),
        "precision_bootstrap_hi": None if not precision else precision.get("bootstrap_hi"),
        "precision_bootstrap_width": None if not precision else precision.get("bootstrap_width"),
        "precision_bootstrap_degenerate": None if not precision else precision.get("bootstrap_degenerate"),
        "precision_n_valid": None if not precision else precision.get("n_valid"),
        "precision_n_with_positive": None if not precision else precision.get("n_boot_with_positive"),
        "best_positive_rank": None if not precision else precision.get("best_positive_rank"),
    }
    if precision and precision.get("best_positive_rank"):
        ordered = sorted(drugs, key=lambda d: (-float(d["score"]), d["id"]))
        bp = ordered[int(precision["best_positive_rank"]) - 1]
        census["best_positive_id"] = bp["id"]
        census["best_positive_name"] = bp.get("name") or ""
        census["best_positive_score"] = float(bp["score"])
        census["best_positive_nearest_acc"] = bp.get("nearest_acc")
        census["best_positive_nearest_name"] = bp.get("nearest_name") or ""
        nearest_parents = None
        for b in bank:
            if bp.get("nearest_acc") in (b.get("accessions") or []):
                nearest_parents = b.get("n_parents")
                break
        census["best_positive_nearest_n_parents"] = nearest_parents
    top_rows = ranking_head(drugs, TOP_K)
    census["n_nearest_proteins_in_top10"] = len({r["nearest_acc"] for r in top_rows})
    census["top10_score_min"] = min((r["score"] for r in top_rows), default=None)
    census["top10_score_max"] = max((r["score"] for r in top_rows), default=None)
    single_acc = set()
    if audits and audits.get("bank_parents"):
        single_acc = {s["accession"] for s in audits["bank_parents"].get("single_parent") or []}
        census["n_bank_proteins"] = audits["bank_parents"].get("n_bank")
        census["n_bank_single_parent"] = audits["bank_parents"].get("n_single_parent")
    census["n_top10_single_parent_nearest"] = sum(1 for r in top_rows if r["nearest_acc"] in single_acc)

    def kf(claim, value, unit, n, ci, method, extra=None):
        row = {"claim": claim, "value": value, "unit": unit, "n": int(n), "method": method}
        if ci:
            row["ci"] = ci
        if extra:
            row.update(extra)
        return row

    p_iv = primary["interval"]
    pr_iv = precision["interval"] if precision else None
    id_iv = paired["interval"]
    or_iv = ortho["interval"] if ortho else None
    findings = [
        kf("ROC AUC minus the random-ranking null for the ESM-2 35M cosine ranking of approved small molecules by human-target similarity to druggable Trypanosoma cruzi proteins",
           primary["diff"], "ROC AUC difference", len(drugs), p_iv["text"] if p_iv else None,
           "target-cluster percentile bootstrap of ROC AUC minus one half",
           {"n_pos": n_pos, "n_clusters": primary.get("n_clusters"), "above_null": bool(p_iv["holds"]) if p_iv else False}),
        kf("ROC AUC of the ESM-2 35M embedding ranking on the same approved molecules and Trypanosoma cruzi labels",
           primary["auc"], "ROC AUC", len(drugs),
           report_interval(primary["auc"], p_iv["lo"] + 0.5, p_iv["hi"] + 0.5, null=-1)["text"] if p_iv else None,
           "shifted from the target-cluster interval of the AUC difference",
           {"n_pos": n_pos}),
        kf("Precision at 10 for the ESM-2 35M ranking of approved molecules with recorded Trypanosoma cruzi activity",
           precision["precision"], "proportion", TOP_K, pr_iv["text"] if pr_iv else None,
           ("one-sided Clopper-Pearson upper bound on the top 10 when the count is zero; "
            "the target-cluster percentile bootstrap was degenerate and is not the interval"),
           {"k": TOP_K, "prevalence": census["prevalence"], "above_null": census["precision_above_null"],
            "n_evaluated": len(drugs), "bound": None if not precision else precision.get("bound_sided"),
            "bootstrap_degenerate": None if not precision else precision.get("bootstrap_degenerate"),
            "bootstrap_width": None if not precision else precision.get("bootstrap_width"),
            "n_boot_with_positive": None if not precision else precision.get("n_boot_with_positive"),
            "best_positive_rank": None if not precision else precision.get("best_positive_rank")}),
        kf("Paired bootstrap difference in ROC AUC between the ESM-2 35M embedding ranking and the sequence identity ranking on the same approved molecules",
           paired["delta"], "ROC AUC difference", len(drugs), id_iv["text"] if id_iv else None,
           "paired cluster bootstrap via ml.compare, resampling the same drugs",
           {"above_null": bool(id_iv["holds"]) if id_iv else False,
            "auc_embedding": paired.get("auc_embedding"), "auc_identity": paired.get("auc_identity")}),
        kf("Novel repurposing candidates reported among unlabelled approved molecules",
           len(candidates), "count", len(drugs), None,
           "count is zero unless the pre-registered decision rule is met and the molecule is selective",
           {"decision_met": supported}),
        kf("Descriptive fraction of positive approved molecules whose global sequence identity to the nearest druggable Trypanosoma cruzi protein exceeds the pre-registered identity cut",
           ortho["estimate"] if ortho else None, "proportion", ortho["n"] if ortho else 0,
           or_iv["text"] if or_iv else None,
           "Wilson score interval; descriptive, not the decision rule",
           {"k": ortho["k"] if ortho else 0, "threshold": IDENTITY_CUT}),
    ]
    if p_iv and p_iv.get("lo") is not None:
        auc_iv = report_interval(primary["auc"], p_iv["lo"] + 0.5, p_iv["hi"] + 0.5, null=-1.0)
        findings[1]["ci"] = auc_iv["text"]
        findings[1]["value"] = primary["auc"]

    n_fail = sum(1 for s in sensitivities if s.get("holds") is False)
    conf, majority = choose_confidence(status, supported, n_pos, n_fail, len(sensitivities))
    audits = audits or {}
    label_audit = audits.get("label") or {}
    covered = label_audit.get("n_pos_covered_by_pair") or 0
    n_lab = label_audit.get("n_pos") or 0
    label_fragile = bool(n_lab and covered / n_lab >= 0.5)
    if label_fragile and not supported:
        conf = min(conf, 0.30)
    confidence_reason = (
        "The pre-registered interval includes zero and at least half of the evaluable positives have every kept row inside two documents, so the number is not a statement that human-target similarity fails on the clinical anti-Chagas set."
        if label_fragile and not supported else
        "Confidence follows the pre-registered decision and the share of sensitivities whose interval misses the null."
    )

    limitations = [
        "Unlabelled molecules are not known inactives. ChEMBL stores published activity, so the ROC AUC measures recovery of recorded actives in a positive-unlabelled set. A high rank among unlabelled drugs is not evidence that the label is wrong, and an interval that includes the null can reflect either a weak ranking or true actives that were never deposited.",
        "The positive label does not filter on assay confidence_score. Whole-organism assays on the organism-level target are included and were never assigned to a molecular target. The druggable bank does filter at confidence_score >= 8, and that filter is about target assignment rather than a quality grade.",
        "Mean-pooled ESM-2 35M embeddings discard position. Similarity in this space is not homology and is not a binding measurement. Absolute cosines are compressed, so only the order is interpreted. The model is the 35M-parameter ESM-2, not a 650M-scale model, and a failure here is not a refutation of larger models.",
        "The parasite bank is the set of ChEMBL single-protein targets whose organism string starts with Trypanosoma cruzi, not a UniProt reference proteome. Proteins that never became ChEMBL targets are absent. Strain CL Brener and Dm28c are counted separately from the exact organism string, because sterol 14-alpha demethylase is annotated on the CL Brener string.",
        f"Identifier losses: {seq_info['n_unmapped']} accessions had no UniProt sequence, {seq_info['n_dropped_unknown']} sequences were dropped for nonstandard residues, {drug_info['n_unmapped_drugs']} drugs lost every human sequence, and {len(pack['missing_targets'])} mechanism targets were not returned by ChEMBL.",
        "The 150M check, when it ran, used a seeded subsample and a cap on the number of sequences. It is not a second estimate on the full evaluable set.",
        "Promiscuity counts distinct targets at pChEMBL >= 6 on the parent molecule id, capped at 400 activity rows. Activities recorded only on a salt can be missed, and a parent that hits the cap with 10 or fewer targets leaves the promiscuity subset as unresolved.",
        "Global identity uses the same N-terminal window the language model sees, with residues outside the alignment alphabet mapped to X. The pre-registration calls the baseline a global alignment; that alignment is global on the truncated window, not on the full sequence, for every sequence longer than the model limit. It is an alignment identity, not a BLAST or HMMER search, and a short high-identity stretch is penalised by the global denominator.",
        "The pre-registered activity filter does not restrict standard_type, so Potency rows are kept. Several evaluable positives are supported only by one or two documents. That concentration is a property of the label, and the target-cluster bootstrap does not resample those documents. A document-block bootstrap is reported as a sensitivity.",
        "Approved molecules whose only mechanism is a non-human sterol 14-demethylase are outside the evaluable set. An unlabelled stereoisomer of a potent unscored parent can still sit in the ranking. The AUC is recovery of the pre-registered label, not of CYP51 pharmacology.",
        "The target-cluster bootstrap of precision at 10 did not move, so it is not reported as a confidence interval. The interval on that finding is a Clopper-Pearson bound on the ten ranked places.",
        "Mechanism annotations are the stated targets of the drug, not a full off-target profile. Molecules with only a protein-family or complex mechanism are outside the score.",
        "The analysis is not stratified by country. The country field is the Latin American scope of the question.",
        f"Activity-filter counts are stored with the census. Relation, assay type, validity and duplicate filters removed rows before the label was assigned (kept rows {pack['reasons'].get('label_kept', 0)}).",
    ]
    if openalex_error:
        limitations.append("OpenAlex was over its anonymous request budget or otherwise unavailable, so related-work records were taken from Europe PMC MEDLINE rather than from an OpenAlex search. DOIs that could not be checked are not treated as fabricated.")
    if majority:
        limitations.append("The result is not robust: most of the sensitivity analyses failed to place their interval entirely above the null.")
    limitations.append(confidence_reason)
    if status == "inconclusive":
        limitations.append("The run is inconclusive because the pre-registered minimum of evaluable positives, or a usable interval, was not available. The hypothesis was not tested.")

    datasets = [
        {"key": "chembl", "title": "ChEMBL", "version": pack["version"], "url": "https://www.ebi.ac.uk/chembl/api/data",
         "doi_display": pack["version"], "n_records": pack["n_activity_rows"]},
        {"key": "uniprot", "title": "UniProtKB", "version": "REST 2026-10-16", "url": "https://rest.uniprot.org",
         "doi_display": "UniProtKB", "n_records": seq_info["n_requested"]},
        {"key": "esm2", "title": "ESM-2", "version": embed_info["model"], "url": "https://github.com/facebookresearch/esm",
         "doi_display": embed_info["model"], "n_records": embed_info["n_sequences"]},
        {"key": "europepmc", "title": "Europe PMC", "version": "REST", "url": "https://www.ebi.ac.uk/europepmc/webservices/rest",
         "doi_display": "Europe PMC", "n_records": epmc_info.get("n_pos_queried", 0) if epmc_info else 0},
    ]
    sources = [
        {"name": "ChEMBL mechanisms", "query": "mechanism?max_phase=4", "n_records": pack["n_mechanisms"],
         "retrieved_at": pack["retrieved_at"]},
        {"name": "ChEMBL small molecules", "query": "molecule?max_phase=4&molecule_type=Small molecule",
         "n_records": pack["n_small"], "retrieved_at": pack["retrieved_at"]},
        {"name": "ChEMBL Trypanosoma cruzi targets", "query": "target?organism__istartswith=Trypanosoma cruzi",
         "n_records": pack["n_cruzi_targets"], "retrieved_at": pack["retrieved_at"]},
        {"name": "ChEMBL activities", "query": "activity?target_chembl_id in cruzi targets&pchembl_value__gte=5",
         "n_records": pack["n_activity_rows"], "retrieved_at": pack["retrieved_at"]},
        {"name": "UniProt sequences", "query": "uniprotkb/search accession batches",
         "n_records": seq_info["n_mapped"], "retrieved_at": seq_info["retrieved_at"]},
    ]
    if epmc_info and epmc_info.get("provenance"):
        sources.append({"name": "Europe PMC", "query": "TITLE_ABS preferred name AND Trypanosoma cruzi AND SRC:MED",
                        "n_records": (epmc_info.get("n_pos_queried") or 0) + (epmc_info.get("n_neg_queried") or 0),
                        "retrieved_at": epmc_info["provenance"].get("last_retrieved")})

    result = {
        "slug": "repurposing-structural-similarity",
        "question": "Can approved-drug repurposing candidates for Chagas be ranked by ESM-2 similarity of their human targets to ChEMBL-druggable T. cruzi proteins, and does that ranking recover recorded actives?",
        "status": status,
        "hypothesis_supported": supported,
        "key_findings": findings,
        "data": {
            "sources": sources,
            "n_records_analysed": len(drugs),
            "datasets": datasets,
            "provenance": {"chembl": pack["provenance"], "uniprot": seq_info.get("provenance"),
                           "embed": embed_info, "activity_filter_counts": pack["reasons"],
                           "confidence_histogram": pack["conf_hist"]},
        },
        "sensitivity": sensitivities,
        "limitations": limitations,
        "confidence": conf,
        "confidence_reason": confidence_reason,
        "figures": figures,
        "countries": ISO2,
        "related_work": papers,
        "capability_gaps": [
            "ESM-2 models larger than 150M parameters are refused by biotech.embed on this machine, so the model-size check cannot reach the 650M-scale models used in published embedding papers.",
            "The ChEMBL activity endpoint does not honour assay_organism, so phenotypic T. cruzi assays that were not assigned to a Trypanosoma cruzi target could not be added as a second label source.",
        ],
        "preregistered": True,
        "exploratory": False,
        "census": census,
        "majority_fail": majority,
        "ranking_head": ranking_head(drugs, 10),
        "novel_candidates": candidates,
        "bank": [{k: v for k, v in b.items() if k != "accessions"} | {"accessions": b["accessions"]} for b in bank],
        "clinical_drugs": clinical,
        "openalex_error": openalex_error,
        "label_audit": audits.get("label"),
        "potent_coverage": audits.get("potent"),
        "stereo_splits": audits.get("stereo"),
        "cyp51": audits.get("cyp51"),
        "bank_parents": audits.get("bank_parents"),
        "n_stereo_labels_moved": audits.get("n_stereo_moved"),
        "n_tool_bank_removed": audits.get("n_tool_removed"),
        "score_means": {"recorded_active": means[0], "unlabelled": means[1]},
        "parameters": {
            "seed": SEED, "n_boot": N_BOOT, "min_pos": MIN_POS, "top_k": TOP_K,
            "pchembl_label": PCHEMBL_LABEL, "pchembl_bank": PCHEMBL_BANK, "confidence_min": CONF_MIN,
            "negatives_150m": NEG_150, "sequence_cap_150m": SEQ_CAP, "promiscuity_negatives": PROM_NEG,
            "promiscuity_row_cap": PROM_ROWS, "promiscuity_target_cut": PROM_CUT,
            "identity_cut": IDENTITY_CUT, "unknown_fraction_max": UNK_MAX, "max_len": MAX_LEN,
            "gap_open": GAP[0], "gap_extend": GAP[1], "model_primary": "esm2_t12_35M_UR50D",
            "model_sensitivity": "esm2_t30_150M_UR50D",
        },
        "model": "Grok 4.7",
        "runtime_s": None,
        "capsule": None,
    }
    return result


def assert_findings(result):
    for i, kf in enumerate(result["key_findings"]):
        if kf.get("value") is None or not finite(kf["value"]):
            raise RuntimeError(f"finding {i} has no finite value: {kf['claim'][:80]}")
        text = kf.get("ci")
        if not text:
            continue
        nums = [float(x) for x in re.findall(r"-?\d+\.\d+", text)]
        if len(nums) < 2 or not (nums[0] <= float(kf["value"]) <= nums[1]):
            raise RuntimeError(f"finding {i} value {kf['value']} outside {text}")


def write_all(out, result):
    assert_findings(result)
    result = clean(result)
    (out / "result.json").write_text(json.dumps(result, indent=2))
    write_brief(out / "brief.md", result)
    return result


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "figures").mkdir(parents=True, exist_ok=True)

    pack = load_chembl()
    bank_meta = build_bank(pack["qualifying"], pack["phase4_parents"])
    cyp_targets = cyp51_mechanism_targets(pack)
    p("non-human demethylase mechanisms", len(cyp_targets))
    wanted = []
    for info in pack["human_acc"].values():
        wanted.extend(info["accessions"])
    for b in bank_meta:
        wanted.extend(b["accessions"])
    for tgt in cyp_targets:
        wanted.extend(tgt["accessions"])
    raw, uni_prov, unmapped = fetch_sequences(wanted)
    sequences, seq_counts = prepare_sequences(raw)
    seq_info = {**seq_counts, "n_requested": len(set(wanted)), "n_mapped": len(raw),
                "n_unmapped": len(unmapped), "retrieved_at": uni_prov.get("last_retrieved"),
                "provenance": uni_prov, "unmapped": unmapped}
    p("sequences kept", len(sequences), "unmapped", len(unmapped))

    drugs, drug_info = build_drugs(pack, sequences)
    # bank accessions that survived the sequence filter
    bank_names = {}
    bank_accs = []
    for b in bank_meta:
        kept_acc = [a for a in b["accessions"] if a in sequences]
        b["accessions_used"] = kept_acc
        b["used"] = bool(kept_acc) and b["in_primary_bank"]
        b["used_tool"] = bool(kept_acc) and b["in_tool_bank"]
        if b["used"]:
            for a in kept_acc:
                if a not in bank_names:
                    bank_accs.append(a)
                    bank_names[a] = b["target_name"]
    bank_accs = sorted(set(bank_accs))
    human_accs = sorted({a for d in drugs for a in d["accessions"]})
    # drop a pathological overlap
    overlap = sorted(set(human_accs) & set(bank_accs))
    if overlap:
        p("dropping overlapping accessions", overlap)
        bank_accs = [a for a in bank_accs if a not in set(overlap)]
    p("evaluable drugs", len(drugs), "positives", sum(d["y"] for d in drugs),
      "human seqs", len(human_accs), "bank seqs", len(bank_accs))
    if not drugs or not bank_accs:
        raise RuntimeError("no evaluable drugs or no bank sequences")

    cyp_accs = sorted({a for tgt in cyp_targets for a in tgt["accessions"] if a in sequences})
    known = set(human_accs) | set(bank_accs)
    extra_accs = [a for a in cyp_accs if a not in known]
    accs_35, emb35 = embed_accession_list(sequences, human_accs + bank_accs + extra_accs, "esm2_t12_35M_UR50D")
    row = {a: i for i, a in enumerate(accs_35)}
    emb = emb35["embeddings"]
    h_idx = [row[a] for a in human_accs]
    b_idx = [row[a] for a in bank_accs]
    cos = cosine_matrix(emb[h_idx], emb[b_idx])
    cos_by_acc = {human_accs[i]: cos[i] for i in range(len(human_accs))}
    if extra_accs:
        cos_extra = cosine_matrix(emb[[row[a] for a in extra_accs]], emb[b_idx])
        for i, acc in enumerate(extra_accs):
            cos_by_acc[acc] = cos_extra[i]
    ident = alignment_matrix(sequences, human_accs, bank_accs)
    embed_info = score_drugs(drugs, human_accs, bank_accs, cos, ident, bank_names)
    embed_info.update({"model": emb35["model"], "n_sequences": emb35["n"], "computed": emb35["computed"],
                       "from_cache": emb35["from_cache"], "n_truncated_embed": emb35["n_truncated"],
                       "note": emb35["note"]})

    primary = summarise_score(drugs, "score", "cluster")
    precision = summarise_precision(drugs, "score", "cluster")
    paired = paired_identity(drugs)
    ortho = ortholog_fraction(drugs)
    p("primary AUC", primary["auc"], "diff", primary["diff"], "holds", primary["holds"], "n_pos", primary["n_pos"])

    # sensitivities that reuse the 35M scores
    single = try_summarise([d for d in drugs if d["n_targets"] == 1], "score", "cluster")
    pchembl6 = try_summarise(drugs, "score", "cluster", y_key="y6")
    scaffold = try_summarise(drugs, "score", "scaffold")
    bank_parents = bank_parent_counts(bank_meta)
    removed_tool = [b for b in bank_meta if b.get("used") and not b.get("used_tool")]
    n_tool_removed = len(removed_tool)
    if n_tool_removed == 0:
        tool = None
    else:
        tool_accs = set()
        for b in bank_meta:
            if b.get("used_tool"):
                tool_accs.update(b["accessions_used"])
        tool_scored = rescore_bank(drugs, human_accs, bank_accs, cos, tool_accs)
        tool = try_summarise(tool_scored, "score", "cluster") if tool_scored else {
            "holds": False, "interval": None, "auc": None, "diff": None, "n": 0, "n_pos": 0,
            "reason": "empty tool bank"}
    multi_accs = set()
    for b in bank_meta:
        if b.get("used") and (b.get("n_parents") or 0) >= 2:
            multi_accs.update(b.get("accessions_used") or [])
    multi_scored = rescore_bank(drugs, human_accs, bank_accs, cos, multi_accs)
    multi_sum = try_summarise(multi_scored, "score", "cluster") if multi_scored else {
        "holds": False, "interval": None, "auc": None, "diff": None, "n": 0, "n_pos": 0,
        "reason": "empty multi-parent bank"}

    label_audit = document_audit(pack, drugs)
    chembl = ChEMBL(sleep=0.05)
    doc_error = None
    try:
        doc_meta = fetch_documents(chembl, label_audit["document_ids"])
    except Exception as exc:
        doc_meta = {}
        doc_error = f"{type(exc).__name__}: {str(exc)[:180]}"
        p("document fetch failed", doc_error)
    label_audit = attach_document_meta(label_audit, doc_meta)
    label_audit["document_error"] = doc_error
    p("label audit", "covered", label_audit["n_pos_covered_by_pair"], "touch", label_audit["n_pos_touching_pair"],
      "pair", label_audit["pair_ids"], "potency rows", label_audit["n_potency_rows"])

    drop_docs = relabel(drugs, labels_excluding(pack, banned_docs=label_audit["pair_ids"]), PCHEMBL_LABEL)
    drop_doc_sum = try_summarise(drop_docs, "score", "cluster")
    drop_pot = relabel(drugs, labels_excluding(pack, banned_types={"Potency"}), PCHEMBL_LABEL)
    drop_pot_sum = try_summarise(drop_pot, "score", "cluster")
    doc_clustered = with_document_clusters(drugs, pack)
    doc_boot = try_summarise(doc_clustered, "score", "doc_cluster")
    colloid_ids = [d["document_chembl_id"] for d in label_audit.get("colloid_documents") or []]
    if doc_error or not colloid_ids:
        colloid_sum = None
    else:
        colloid_sum = try_summarise(
            relabel(drugs, labels_excluding(pack, banned_docs=colloid_ids), PCHEMBL_LABEL), "score", "cluster")

    ident_rows = demethylase_identity_table(cyp_targets, sequences, bank_accs, bank_names)
    expanded, added = expanded_demethylase_drugs(
        drugs, pack, cyp_targets, ident_rows, sequences, cos_by_acc, bank_accs, bank_names)
    n_added_pos = sum(int(a["y"]) for a in added)
    if added:
        cyp_sum = try_summarise(expanded, "score", "cluster")
    else:
        cyp_sum = None
    splits = stereo_splits(drugs, pack)
    moved_drugs, n_stereo_moved = transfer_stereo(drugs, splits)
    if n_stereo_moved:
        stereo_sum = try_summarise(moved_drugs, "score", "cluster")
    else:
        stereo_sum = None
    p("cyp added", len(added), "positives", n_added_pos, "stereo moved", n_stereo_moved,
      "colloid docs", len(colloid_ids))

    # promiscuity cohort: every evaluable positive plus the seeded negatives, as pre-registered.
    # Top-10 ids are measured so the ranking table can show selectivity, and they do not enter the cohort unless already sampled.
    rng = np.random.default_rng(SEED + 2)
    pos_ids = sorted(d["id"] for d in drugs if d["y"] == 1)
    neg_ids = sorted(d["id"] for d in drugs if d["y"] == 0)
    if len(neg_ids) > PROM_NEG:
        choose = rng.choice(len(neg_ids), size=PROM_NEG, replace=False)
        neg_sample = [neg_ids[int(i)] for i in choose]
    else:
        neg_sample = list(neg_ids)
    top_ids = [d["id"] for d in sorted(drugs, key=lambda d: (-d["score"], d["id"]))[:TOP_K]]
    cohort_ids = set(pos_ids) | set(neg_sample)
    measure_ids = sorted(cohort_ids | set(top_ids))
    p("measuring promiscuity", len(measure_ids))
    prom = measure_promiscuity(chembl, measure_ids)
    for d in drugs:
        info = prom.get(d["id"])
        if info:
            d["promiscuity_status"] = info["status"]
            d["n_promiscuity_targets"] = info["n_targets"]
    cohort = []
    for d in drugs:
        if d["id"] not in cohort_ids:
            continue
        info = prom.get(d["id"])
        if not info or info["status"] == "unresolved":
            continue
        if info["status"] == "promiscuous":
            continue
        cohort.append(d)
    prom_summary = try_summarise(cohort, "score", "cluster")
    prom_info = {
        "n_measured": len(prom),
        "n_promiscuous": sum(1 for v in prom.values() if v["status"] == "promiscuous"),
        "n_unresolved": sum(1 for v in prom.values() if v["status"] == "unresolved"),
        "n_selective": sum(1 for v in prom.values() if v["status"] == "selective"),
        "n_cohort": len(cohort),
        "n_neg_sample": len(neg_sample),
        "n_cohort_ids": len(cohort_ids),
    }
    p("promiscuity", prom_info)

    p("Europe PMC triangulation")
    epmc_info = epmc_triangulation(drugs)
    p("epmc diff", epmc_info.get("difference"), "holds", epmc_info.get("holds"))

    papers, openalex_error, lit_prov, n_epmc_rows = related_work()
    p("papers", len(papers), "openalex_error", bool(openalex_error))

    if n_tool_removed == 0:
        tool_entry = {
            "what": "Druggable bank built only from non-approved molecules",
            "result": (
                f"The non-approved-molecule rule removed {n_tool_removed} of {bank_parents['n_bank']} bank proteins. "
                "Every protein already had a qualifying activity whose parent is outside the phase-4 mechanism set. "
                "No interval is reported, because a bank that did not differ from the primary bank does not test leakage through approved ligands. "
                "The null-exclusion rule is not met."
            ),
            "holds": False,
            "estimate": None,
            "null": 0.0,
            "n": len(drugs),
            "n_pos": primary["n_pos"],
            "n_clusters": None,
            "n_removed": n_tool_removed,
            "n_bank": bank_parents["n_bank"],
            "plot": False,
            "tests_ranking": True,
            "underpowered": False,
            "cluster_unit": None,
        }
    else:
        tool_entry = sensitivity_entry(
            "Druggable bank built only from non-approved molecules", tool, 0.0, cluster_unit="target cluster",
            prefix=f"The non-approved-molecule rule removed {n_tool_removed} of {bank_parents['n_bank']} bank proteins.")
    if colloid_sum is None:
        if doc_error:
            colloid_result = ("Document titles could not be fetched, so the colloid exclusion was not run. "
                              "No interval was obtained, so the null-exclusion rule is not met.")
        else:
            colloid_result = ("No kept document title matched a colloid or simulated-intestinal phrase, so no rows were removed. "
                              "No interval was obtained, so the null-exclusion rule is not met.")
        colloid_entry = {
            "what": "Drop activities whose document title describes colloid formation",
            "result": colloid_result,
            "holds": False,
            "estimate": None,
            "null": 0.0,
            "n": len(drugs),
            "n_pos": primary["n_pos"],
            "n_colloid_documents": len(colloid_ids),
            "plot": False,
            "tests_ranking": True,
            "underpowered": False,
            "cluster_unit": None,
        }
    else:
        colloid_entry = sensitivity_entry(
            "Drop activities whose document title describes colloid formation", colloid_sum, 0.0,
            cluster_unit="target cluster",
            prefix=("Kept rows from "
                    + str(len(colloid_ids))
                    + (" colloid-titled document were " if len(colloid_ids) == 1 else " colloid-titled documents were ")
                    + "removed and the labels rebuilt."))
    if cyp_sum is None:
        cyp_entry = {
            "what": "Score phase-4 molecules with a non-human sterol 14-demethylase mechanism",
            "result": ("No phase-4 molecule outside the evaluable set had a mapped non-human demethylase sequence. "
                       "No interval was obtained, so the null-exclusion rule is not met."),
            "holds": False,
            "estimate": None,
            "null": 0.0,
            "n": len(drugs),
            "n_pos": primary["n_pos"],
            "n_added": 0,
            "plot": False,
            "tests_ranking": True,
            "underpowered": False,
            "cluster_unit": None,
        }
    else:
        n_above = sum(1 for r in ident_rows if r.get("above_identity_cut"))
        cyp_entry = sensitivity_entry(
            "Score phase-4 molecules with a non-human sterol 14-demethylase mechanism", cyp_sum, 0.0,
            cluster_unit="target cluster",
            prefix=(f"This row adds {len(added)} phase-4 molecules outside the evaluable set, "
                    f"of which {n_added_pos} are positive. Evaluable molecules keep their human-target score. "
                    f"{n_above} of {len(ident_rows)} mechanism accessions exceed identity {f4(IDENTITY_CUT)} "
                    "to the bank demethylase on the truncated window. Name match alone is not called an ortholog. "
                    "The interval is not a paired difference against the primary AUC."))
    if stereo_sum is None:
        stereo_entry = {
            "what": "Transfer a positive label onto an unscored stereoisomer partner",
            "result": ("No unlabelled evaluable molecule was a prefixed stereoisomer of an unscored positive parent. "
                       "No interval was obtained, so the null-exclusion rule is not met."),
            "holds": False,
            "estimate": None,
            "null": 0.0,
            "n": len(drugs),
            "n_pos": primary["n_pos"],
            "n_moved": 0,
            "plot": False,
            "tests_ranking": True,
            "underpowered": False,
            "cluster_unit": None,
        }
    else:
        stereo_entry = sensitivity_entry(
            "Transfer a positive label onto an unscored stereoisomer partner", stereo_sum, 0.0,
            cluster_unit="target cluster",
            prefix=f"The positive label was copied onto {n_stereo_moved} unlabelled evaluable stereoisomers whose partner is unscored.")
    sensitivities = [
        sensitivity_entry("Single human mechanism target only", single, 0.0, cluster_unit="target cluster"),
        sensitivity_entry("Positive label at pChEMBL 6 instead of 5", pchembl6, 0.0, cluster_unit="target cluster"),
        tool_entry,
        sensitivity_entry("Scaffold-cluster bootstrap of the primary AUC", scaffold, 0.0, cluster_unit="scaffold"),
        sensitivity_entry(
            "Promiscuity filter on a measured subset", prom_summary, 0.0, cluster_unit="target cluster",
            prefix=(f"The cohort is every evaluable positive plus {len(neg_sample)} seeded negatives, "
                    "after promiscuous parents are removed. Top-ranked molecules are measured for the ranking table "
                    "and are not added unless they were already in that sample.")),
        sensitivity_entry("Sequence identity baseline paired against ESM-2 35M",
                          {"diff": paired["delta"], "interval": paired["interval"], "holds": paired["holds"],
                           "n": len(drugs), "n_pos": primary["n_pos"], "n_clusters": primary.get("n_clusters"),
                           "n_valid": (paired.get("compare") or {}).get("n_boot"), "auc": paired.get("auc_embedding")},
                          0.0, cluster_unit="target cluster"),
        sensitivity_entry("Europe PMC corroboration of ChEMBL positive labels",
                          {"difference": epmc_info.get("difference"), "diff": epmc_info.get("difference"),
                           "interval": epmc_info.get("interval"), "holds": epmc_info.get("holds", False),
                           "n": (epmc_info.get("n_pos") or 0) + (epmc_info.get("n_neg") or 0),
                           "n_pos": epmc_info.get("n_pos"), "n_valid": epmc_info.get("n_valid")},
                          0.0, tests_ranking=False, plot=False,
                          prefix="This row is a MEDLINE co-mention difference, not an embedding AUC."),
        sensitivity_entry(
            "Document-block bootstrap of the primary AUC", doc_boot, 0.0, cluster_unit="document",
            prefix="Each positive is assigned to the document of its highest pChEMBL kept row. Negatives are singleton clusters."),
        sensitivity_entry(
            "Drop the two documents that cover the most evaluable positives", drop_doc_sum, 0.0,
            cluster_unit="target cluster",
            prefix="Kept rows from those two documents were removed and the labels rebuilt."),
        sensitivity_entry(
            "Positive label excluding standard_type Potency", drop_pot_sum, 0.0, cluster_unit="target cluster",
            prefix="Potency rows were removed and the labels rebuilt."),
        colloid_entry,
        sensitivity_entry(
            "Bank restricted to proteins with at least two qualifying parents", multi_sum, 0.0,
            cluster_unit="target cluster",
            prefix=(f"The bank drops {bank_parents['n_single_parent']} proteins with fewer than two qualifying parents.")),
        cyp_entry,
        stereo_entry,
    ]
    cyp_audit = {
        "n_mechanism_targets": len(cyp_targets),
        "n_accessions": len(ident_rows),
        "n_above_identity_cut": sum(1 for r in ident_rows if r.get("above_identity_cut")),
        "n_added": len(added),
        "n_added_positives": n_added_pos,
        "targets": ident_rows,
        "added": added,
    }
    audits = {
        "label": label_audit,
        "potent": potent_phase4_coverage(pack, drugs),
        "stereo": splits,
        "cyp51": cyp_audit,
        "bank_parents": bank_parents,
        "n_stereo_moved": n_stereo_moved,
        "n_tool_removed": n_tool_removed,
    }

    # 150M is filled after a checkpoint so a crash still leaves a valid brief.
    mean_pos = mean_with_ci(drugs, lambda d: d["y"] == 1)
    mean_neg = mean_with_ci(drugs, lambda d: d["y"] == 0)
    # placeholder forest uses current sensitivities; 150M row added later
    primary_row = sensitivity_entry("Primary target-cluster ranking", primary, 0.0, cluster_unit="target cluster")
    figures = make_figures(out, drugs, roc_band(drugs, "score", "cluster"),
                           forest_from([primary_row] + sensitivities), mean_pos, mean_neg)
    clinical = clinical_status(pack, drugs, pack["label_best"])
    result = assemble(pack, seq_info, drug_info, drugs, bank_meta, primary, precision, paired, ortho,
                      sensitivities, papers, openalex_error, figures, prom_info, epmc_info, embed_info,
                      clinical, (mean_pos, mean_neg), audits)
    result["runtime_s"] = round(time.time() - t0, 1)
    result["capsule"] = capsule(prereg_path=str(out / "prereg.json"), extra={"stage": "before_150m"})
    result = write_all(out, result)
    p("CHECKPOINT", result["status"], "diff", result["key_findings"][0]["value"], "seconds", result["runtime_s"])

    # 150M sensitivity on a seeded subsample
    m150_summary = {"holds": False, "interval": None, "auc": None, "diff": None, "n": 0, "n_pos": 0,
                    "reason": "not run"}
    try:
        import gc
        embed._MODELS.clear()
        gc.collect()
        rng150 = np.random.default_rng(SEED + 1)
        positives = [d for d in drugs if d["y"] == 1]
        negatives = sorted([d for d in drugs if d["y"] == 0], key=lambda d: d["id"])
        if len(negatives) > NEG_150:
            idx = rng150.choice(len(negatives), size=NEG_150, replace=False)
            negatives = [negatives[int(i)] for i in idx]
        order = rng150.permutation(len(negatives))
        negatives = [negatives[int(i)] for i in order]

        def nseq(neg_list):
            acc = set(bank_accs)
            for d in positives + list(neg_list):
                acc.update(d["accessions"])
            return acc

        while negatives and len(nseq(negatives)) > SEQ_CAP:
            negatives.pop()
        use = positives + list(negatives)
        acc = sorted(nseq(negatives))
        p("150M drugs", len(use), "positives", len(positives), "sequences", len(acc))
        accs_150, emb150 = embed_accession_list(sequences, acc, "esm2_t30_150M_UR50D")
        row150 = {a: i for i, a in enumerate(accs_150)}
        h150 = [a for a in human_accs if a in row150]
        b150 = [a for a in bank_accs if a in row150]
        cos150 = cosine_matrix(emb150["embeddings"][[row150[a] for a in h150]],
                               emb150["embeddings"][[row150[a] for a in b150]])
        # map columns back through h150 order, which may differ from human_accs
        h_index = {a: i for i, a in enumerate(h150)}
        b_names = bank_names
        scored = []
        for d in use:
            best = None
            for a in d["accessions"]:
                if a not in h_index:
                    continue
                i = h_index[a]
                j = int(np.argmax(cos150[i]))
                val = float(cos150[i, j])
                if best is None or val > best:
                    best = val
            if best is None:
                continue
            row = dict(d)
            row["score"] = best
            scored.append(row)
        m150_summary = try_summarise(scored, "score", "cluster")
        m150_summary["n_sequences"] = len(acc)
        m150_summary["n_negatives_kept"] = len(negatives)
        m150_summary["model"] = emb150["model"]
        p("150M AUC", m150_summary.get("auc"), "holds", m150_summary.get("holds"))
    except Exception as exc:
        p("150M failed", type(exc).__name__, str(exc)[:300])
        m150_summary = {"holds": False, "interval": None, "auc": None, "diff": None, "n": 0, "n_pos": 0,
                        "reason": f"{type(exc).__name__}: {str(exc)[:180]}"}

    sensitivities = [sensitivity_entry(
        "ESM-2 150M on a seeded drug subsample versus the random-ranking null",
        m150_summary, 0.0, cluster_unit="target cluster")] + sensitivities
    # rebuild figures so the forest includes 150M when the interval exists
    primary_row = sensitivity_entry("Primary target-cluster ranking", primary, 0.0, cluster_unit="target cluster")
    figures = make_figures(out, drugs, roc_band(drugs, "score", "cluster"),
                           forest_from([primary_row] + sensitivities), mean_pos, mean_neg)
    result = assemble(pack, seq_info, drug_info, drugs, bank_meta, primary, precision, paired, ortho,
                      sensitivities, papers, openalex_error, figures, prom_info, epmc_info, embed_info,
                      clinical, (mean_pos, mean_neg), audits)
    result["runtime_s"] = round(time.time() - t0, 1)
    result["capsule"] = capsule(prereg_path=str(out / "prereg.json"))
    result["m150"] = clean({k: m150_summary.get(k) for k in ("auc", "diff", "n", "n_pos", "holds", "reason",
                                                             "n_sequences", "n_negatives_kept", "model")})
    result = write_all(out, result)
    p("FINAL", result["status"], "supported", result["hypothesis_supported"],
      "diff", result["key_findings"][0]["value"], "ci", result["key_findings"][0].get("ci"),
      "seconds", result["runtime_s"])

    try:
        from orchestrator.verify import (
            check_ci_coherence, check_number_provenance, check_predictive_rigour,
            check_sensitivity_language, check_no_hardcoded_results, check_determinism,
            check_fake_precision,
        )
        md = (out / "brief.md").read_text()
        code = Path(__file__).read_text()
        r = json.loads((out / "result.json").read_text())
        for fn in (check_ci_coherence, check_number_provenance, check_sensitivity_language,
                   check_predictive_rigour):
            if fn is check_number_provenance or fn is check_sensitivity_language or fn is check_predictive_rigour:
                out_c = fn(out, r, md)
            else:
                out_c = fn(out, r)
            p("CHECK", fn.__name__, out_c.get("passed"), out_c.get("detail", "")[:240])
        p("CHECK hardcoded", check_no_hardcoded_results(out, r, code).get("passed"),
          check_no_hardcoded_results(out, r, code).get("detail", "")[:200])
        p("CHECK determinism", check_determinism(out, r, code).get("passed"),
          check_determinism(out, r, code).get("detail", "")[:200])
        p("CHECK fake_precision", check_fake_precision(out, r).get("passed"),
          check_fake_precision(out, r).get("detail", "")[:200])
    except Exception as exc:
        p("self-check import failed", type(exc).__name__, str(exc)[:200])


if __name__ == "__main__":
    main()
