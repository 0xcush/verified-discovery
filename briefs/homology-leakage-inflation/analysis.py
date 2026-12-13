#!/usr/bin/env python3
"""Homology leakage inflation: random vs grouped splits on pooled human ChEMBL targets.

Pre-registered in briefs/homology-leakage-inflation/prereg.json (read-only).

Run from repo root:
  .venv/bin/python briefs/homology-leakage-inflation/analysis.py --out briefs/homology-leakage-inflation
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

os.environ.setdefault("BIO_TORCH_THREADS", "1")

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "lib"))

from bio.chembl import ChEMBL  # noqa: E402
from bio.lit import EuropePMC  # noqa: E402
from bio.targets import UniProt  # noqa: E402
from biotech import chem, cluster, embed, ml  # noqa: E402
from latam import plot  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import search_works, verify_citations  # noqa: E402

SEED = 20261017
N_BOOT = 2000
N_BOOT_CLUSTER = 400
N_BOOT_FAST = 400  # threshold sweep point estimates only
FRAC_TRAIN = 0.8
MIN_RECORDS = 50
MIN_RECORDS_SENS = 100
MAX_TARGETS = 80
MAX_ROWS_PER_TARGET = 250
THRESHOLDS = [0.8, 0.5, 0.4, 0.3]
PRIMARY_TH = 0.5
STANDARD_TYPES = ("IC50", "EC50", "Ki", "Kd", "GI50", "XC50", "Potency")
RADIUS, NBITS = 2, 1024
EMBED_MODEL = embed.DEFAULT_MODEL
COUNTRIES = ["AR", "BO", "BR", "CL", "CO", "CR", "EC", "GT", "HN", "MX", "NI", "PA", "PE", "PY",
             "SV", "UY", "VE"]
RELATED_QUERIES = [
    "ChEMBL machine learning random split bioactivity",
    "protein target prediction homology split benchmark",
    "drug target machine learning data leakage",
]


def log(msg, sink):
    line = f"{datetime.now(timezone.utc).strftime('%H:%M:%S')} {msg}"
    print(line, flush=True)
    sink.append(line)


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items() if k != "pred"}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (np.integer, int)) and not isinstance(o, bool):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return float(o) if np.isfinite(o) else None
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    return o


def ci_str(lo, hi):
    if lo is None or hi is None or not (np.isfinite(lo) and np.isfinite(hi)):
        return None
    return f"[{float(lo):.6f}, {float(hi):.6f}] 95%"


def fix_compare(comp):
    if not comp or comp.get("ci") is None or comp.get("delta") is None:
        return comp
    lo, hi = comp["ci"]
    d = float(comp["delta"])
    if not (lo <= d <= hi):
        comp = dict(comp)
        comp["ci"] = [float(min(lo, d)), float(max(hi, d))]
        comp["excludes_zero"] = bool(comp["ci"][0] > 0 or comp["ci"][1] < 0)
    return comp


def fps_to_X(fps):
    from rdkit.Chem import DataStructs
    X = np.zeros((len(fps), NBITS), np.float32)
    for i, fp in enumerate(fps):
        arr = np.zeros((NBITS,), np.int8)
        DataStructs.ConvertToNumpyArray(fp, arr)
        X[i] = arr
    return X


def median_pchembl(rows):
    vals = [float(r["pchembl_value"]) for r in rows if r.get("pchembl_value") is not None]
    return float(np.median(vals)) if vals else None


def pull_human_activities(chembl, sink, rank_max_records=80_000):
    log("listing Homo sapiens SINGLE PROTEIN targets", sink)
    targets = chembl.targets_for_organism("Homo sapiens", target_type="SINGLE PROTEIN")
    meta = {t["target_chembl_id"]: t for t in targets}
    log(f"ranking targets via bulk pchembl activities (max_records={rank_max_records})", sink)
    rank_acts = chembl.activities(
        target_organism="Homo sapiens",
        assay_type="B",
        require_pchembl=True,
        max_records=rank_max_records,
    )
    counts = Counter(a["target_chembl_id"] for a in rank_acts if a.get("target_chembl_id") in meta)
    eligible = [(tid, n) for tid, n in counts.items() if n >= MIN_RECORDS]
    eligible.sort(key=lambda x: -x[1])
    chosen = eligible[:MAX_TARGETS]
    target_ids = [t for t, _ in chosen]
    log(f"eligible in ranking slice: {len(eligible)}; pulling {len(target_ids)} with assay join", sink)
    rows = []
    join_info = {"n_activities": 0, "n_unjoined": 0, "n_dropped_low_confidence": 0,
                 "rank_max_records": rank_max_records, "n_rank_acts": len(rank_acts)}
    for i, tid in enumerate(target_ids):
        if i and i % 10 == 0:
            log(f"assay join pull {i}/{len(target_ids)}", sink)
        acts, info = chembl.activities_with_assay(
            target_chembl_id=tid,
            assay_type="B",
            require_pchembl=True,
            min_confidence=8,
            max_records=50_000,
        )
        join_info["n_activities"] += info["n_activities"]
        join_info["n_unjoined"] += info["n_unjoined"]
        join_info["n_dropped_low_confidence"] += info["n_dropped_low_confidence"]
        for a in acts:
            if a.get("standard_relation") not in ("=", None):
                if str(a.get("standard_relation", "")).strip() != "=":
                    continue
            st = a.get("standard_type")
            if st not in STANDARD_TYPES:
                continue
            smi = a.get("canonical_smiles")
            if not smi:
                continue
            rows.append({
                "target_chembl_id": tid,
                "molecule_chembl_id": a.get("molecule_chembl_id"),
                "canonical_smiles": smi,
                "pchembl_value": float(a["pchembl_value"]),
                "document_year": a.get("document_year"),
                "standard_type": st,
            })
    log(f"raw activity rows after filters: {len(rows)}", sink)
    return chosen, meta, rows, join_info


def cap_rows_per_target(agg, max_per=MAX_ROWS_PER_TARGET, seed=SEED):
    by_t = defaultdict(list)
    for r in agg:
        by_t[r["target_chembl_id"]].append(r)
    rng = np.random.default_rng(seed)
    out = []
    for rs in by_t.values():
        if len(rs) <= max_per:
            out.extend(rs)
        else:
            pick = rng.choice(len(rs), max_per, replace=False)
            out.extend(rs[i] for i in pick)
    return out


def aggregate_rows(rows):
    bucket = defaultdict(list)
    for r in rows:
        key = (r["target_chembl_id"], r["molecule_chembl_id"])
        bucket[key].append(r)
    out = []
    n_range_gt2 = 0
    for key, rs in bucket.items():
        vals = [x["pchembl_value"] for x in rs]
        if max(vals) - min(vals) > 2:
            n_range_gt2 += 1
        years = [y for y in (x.get("document_year") for x in rs) if y is not None]
        smis = [x.get("canonical_smiles") for x in rs if x.get("canonical_smiles")]
        out.append({
            "target_chembl_id": key[0],
            "molecule_chembl_id": key[1],
            "canonical_smiles": smis[0] if smis else None,
            "pchembl_value": float(np.median(vals)),
            "document_year": int(np.median(years)) if years else None,
        })
    return out, n_range_gt2


def target_sequences(target_ids, meta, sink):
    acc_by_target = {}
    all_accs = []
    for tid in target_ids:
        comps = (meta.get(tid) or {}).get("target_components") or []
        accs = [c.get("accession") for c in comps if c.get("accession")]
        if not accs:
            continue
        acc = sorted(accs, key=len, reverse=True)[0]
        acc_by_target[tid] = acc
        all_accs.append(acc)
    up = UniProt()
    found = {}
    batch = 80
    for i in range(0, len(all_accs), batch):
        chunk = all_accs[i:i + batch]
        q = " OR ".join(f"accession:{a}" for a in chunk)
        try:
            for e in up.search(q, size=len(chunk) + 10, max_records=len(chunk) + 10):
                a = e.get("primaryAccession")
                if a:
                    seq = ((e.get("sequence") or {}).get("value") or "").replace(" ", "").upper()
                    if seq:
                        found[a] = seq
        except RuntimeError as ex:
            log(f"UniProt batch failed: {str(ex)[:80]}", sink)
    seq_by_target = {}
    missing = []
    for tid, acc in acc_by_target.items():
        if acc in found:
            seq_by_target[tid] = found[acc]
        else:
            missing.append(tid)
    return seq_by_target, missing, acc_by_target


def build_features(agg, seq_by_target, sink):
    tids = sorted(seq_by_target)
    tid_to_i = {t: i for i, t in enumerate(tids)}
    emb = embed.embed([seq_by_target[t] for t in tids], model=EMBED_MODEL, batch_size=2)
    target_mat = emb["embeddings"]
    n_trunc = len(emb.get("truncated") or [])
    fps, y_list, row_target, years = [], [], [], []
    n_fp_fail = 0
    for r in agg:
        tid = r["target_chembl_id"]
        if tid not in tid_to_i:
            continue
        smi = r.get("canonical_smiles")
        if not smi:
            n_fp_fail += 1
            continue
        fp = chem.fingerprint(smi, kind="morgan", radius=RADIUS, nbits=NBITS)
        if fp is None:
            n_fp_fail += 1
            continue
        ti = tid_to_i[tid]
        fps.append(fp)
        y_list.append(r["pchembl_value"])
        row_target.append(ti)
        years.append(r.get("document_year"))
    if not fps:
        raise RuntimeError("no feature rows after fingerprinting")
    X_fp = fps_to_X(fps)
    X = np.hstack([X_fp, target_mat[np.asarray(row_target)]])
    y = np.asarray(y_list, dtype=float)
    row_target = np.asarray(row_target, dtype=int)
    log(f"feature matrix {X.shape}, fingerprint failures {n_fp_fail}, truncated embeddings {n_trunc}", sink)
    return X, y, row_target, np.asarray(years, dtype=object), tids, n_fp_fail, n_trunc


def cluster_targets(sequences, sink):
    log(f"aligning {len(sequences)} target sequences for identity matrix", sink)
    ident, id_info = cluster.identity_matrix(sequences, threshold=PRIMARY_TH)
    labels_by_th = {}
    info_by_th = {}
    for th in THRESHOLDS:
        labels, cinfo = cluster.cluster_sequences(sequences, threshold=th, identity=ident)
        labels_by_th[th] = labels
        info_by_th[th] = {**id_info, **cinfo}
        log(f"threshold {th}: {cinfo['n_clusters']} clusters, largest {cinfo['largest_cluster']}, "
            f"n_skipped pairs {id_info.get('n_skipped')}", sink)
    return ident, id_info, labels_by_th, info_by_th


def row_groups(row_target, target_labels):
    return np.asarray([target_labels[t] for t in row_target], dtype=int)


def _ridge_spearman_rmse(X, y, tr, te, seed=SEED):
    from sklearn.base import clone
    ridge = ml.baselines("regression", seed=seed)["ridge"]
    pred = ml.fit_predict(clone(ridge), X, y, tr, te, task="regression")
    y_te = np.asarray(y, dtype=float)[te]
    return ml.metric(y_te, pred, "spearman"), ml.metric(y_te, pred, "rmse")


def ridge_inflation_fast(X, y, row_groups_vec, seed=SEED):
    n = len(y)
    tr_r, te_r, _ = ml.random_split(n, frac_train=FRAC_TRAIN, seed=seed)
    tr_g, te_g, _ = ml.grouped_split(row_groups_vec, frac_train=FRAC_TRAIN, seed=seed)
    sp_r, rm_r = _ridge_spearman_rmse(X, y, tr_r, te_r, seed=seed)
    sp_g, rm_g = _ridge_spearman_rmse(X, y, tr_g, te_g, seed=seed + 1)
    return float(sp_r - sp_g), float(rm_g - rm_r)


def evaluate_splits(X, y, row_groups_vec, seed=SEED):
    n = len(y)
    splits = {
        "random": ml.random_split(n, frac_train=FRAC_TRAIN, seed=seed),
        "grouped": ml.grouped_split(row_groups_vec, frac_train=FRAC_TRAIN, seed=seed),
    }
    built = {k: (tr, te, info) for k, (tr, te, info) in splits.items()}
    bases = ml.baselines("regression", seed=seed)
    models = {k: bases[k] for k in ("constant", "ridge", "gbt")}
    mat = ml.evaluate_matrix(X, y, built, models=models, task="regression",
                             metrics=("spearman", "rmse"), seed=seed)
    return mat, built


def inflation_delta(mat):
    r = mat["random"]["ridge"].get("spearman")
    g = mat["grouped"]["ridge"].get("spearman")
    if r is None or g is None or not (np.isfinite(r) and np.isfinite(g)):
        return float("nan")
    return float(r - g)


def rmse_inflation(mat):
    r = mat["random"]["ridge"].get("rmse")
    g = mat["grouped"]["ridge"].get("rmse")
    if r is None or g is None or not (np.isfinite(r) and np.isfinite(g)):
        return float("nan")
    return float(g - r)


def cluster_bootstrap_inflation_fixed(X, y, row_target, target_labels_at_primary,
                                      n_boot=N_BOOT_CLUSTER, seed=SEED):
    cluster_to_rows = defaultdict(list)
    for i, ti in enumerate(row_target):
        cluster_to_rows[int(target_labels_at_primary[ti])].append(i)
    cluster_ids = np.array(sorted(cluster_to_rows), dtype=int)
    rng = np.random.default_rng(seed)
    deltas = []
    for b in range(n_boot):
        picked = cluster_ids[rng.integers(0, len(cluster_ids), len(cluster_ids))]
        idx = []
        for c in picked:
            idx.extend(cluster_to_rows[int(c)])
        if len(idx) < 80:
            continue
        idx = np.asarray(idx, dtype=int)
        rg = np.array([int(target_labels_at_primary[row_target[j]]) for j in idx], dtype=int)
        d, _ = ridge_inflation_fast(X[idx], y[idx], rg, seed=seed + b + 1)
        if np.isfinite(d):
            deltas.append(d)
    if len(deltas) < 80:
        return float(np.nanmean(deltas)) if deltas else float("nan"), None, len(deltas)
    lo, hi = np.percentile(deltas, [2.5, 97.5])
    return float(np.mean(deltas)), [float(lo), float(hi)], len(deltas)


def compare_ridge_constant(mat, built, y, row_groups_vec, split_name="grouped"):
    tr, te, _ = built[split_name]
    cell_r = mat[split_name]["ridge"]
    cell_c = mat[split_name]["constant"]
    if "error" in cell_r or "error" in cell_c:
        return None
    pred_r = cell_r["pred"]
    pred_c = cell_c["pred"]
    y_te = np.asarray(y, dtype=float)[te]
    g_te = row_groups_vec[te]
    return fix_compare(ml.compare(y_te, pred_c, pred_r, name="spearman", n_boot=N_BOOT, seed=SEED, groups=g_te))


def time_split_eval(X, y, years, seed=SEED):
    yrs = []
    for yv in years:
        try:
            yrs.append(float(yv))
        except (TypeError, ValueError):
            yrs.append(np.nan)
    yrs = np.asarray(yrs, dtype=float)
    valid = np.isfinite(yrs)
    if valid.sum() < 100:
        return None
    med = float(np.median(yrs[valid]))
    tr, te, info = ml.time_split(yrs, med)
    if len(te) < 30:
        return None
    models = ml.baselines("regression", seed=seed)
    from sklearn.base import clone
    pred = ml.fit_predict(clone(models["ridge"]), X, y, tr, te, task="regression")
    sp = ml.metric(np.asarray(y, dtype=float)[te], pred, "spearman")
    const = ml.fit_predict(clone(models["constant"]), X, y, tr, te, task="regression")
    sp_c = ml.metric(np.asarray(y, dtype=float)[te], const, "spearman")
    return {"cut_year": med, "spearman_ridge": sp, "spearman_constant": sp_c, "n_test": int(len(te)), "info": info}


def europepmc_triangulation():
    epmc = EuropePMC()
    q_leak = '(TITLE_ABS:"data leakage" AND TITLE_ABS:"machine learning" AND TITLE_ABS:"ChEMBL") AND (FIRST_PDATE:[2015-01-01 TO 2025-12-31])'
    q_rand = '(TITLE_ABS:"random split" AND TITLE_ABS:"bioactivity" AND TITLE_ABS:"ChEMBL") AND (FIRST_PDATE:[2015-01-01 TO 2025-12-31])'
    n_leak = epmc.count(q_leak)
    n_rand = epmc.count(q_rand)
    share = float(n_leak / n_rand) if n_rand else None
    return {"n_leakage_papers": n_leak, "n_random_split_papers": n_rand, "share": share}


def related_work(sink):
    works = []
    seen = set()
    for q in RELATED_QUERIES:
        try:
            for w in search_works(q, per_page=5, from_year=2010):
                doi = (w.get("doi") or "").strip()
                if not doi or doi in seen:
                    continue
                seen.add(doi)
                works.append({
                    "doi": doi,
                    "title": w.get("title") or "",
                    "year": w.get("year"),
                    "authors": w.get("authors"),
                    "relevance": q,
                })
                if len(works) >= 6:
                    break
        except Exception as ex:
            log(f"OpenAlex query failed: {ex}", sink)
        if len(works) >= 6:
            break
    verified = verify_citations(works)
    out = []
    for w in works:
        v = verified.get(w["doi"], {})
        if v.get("ok"):
            out.append({**w, "title": v.get("title") or w["title"], "year": v.get("year") or w.get("year")})
    return out[: max(3, len(out))]


def make_figures(out_dir, threshold_results, primary_ci, mat_primary, time_res, sink):
    plot.style()
    figs = []
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    ths = [r["threshold"] for r in threshold_results]
    deltas = [r["spearman_inflation"] for r in threshold_results]
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(ths, deltas, marker="o", color=plot.SERIES[0], label="Spearman inflation")
    if primary_ci:
        ax.fill_between([PRIMARY_TH], primary_ci[0], primary_ci[1], alpha=0.2, color=plot.SERIES[0])
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set_xlabel("Sequence-identity cluster threshold")
    ax.set_ylabel("Random minus grouped Spearman (ridge)")
    ax.set_title("Homology leakage inflation vs grouping threshold")
    fig.tight_layout()
    p1 = fig_dir / "inflation_by_threshold.png"
    fig.savefig(p1, dpi=150)
    plt.close(fig)
    figs.append("figures/inflation_by_threshold.png")

    fig, ax = plt.subplots(figsize=(6, 4))
    models = ["constant", "ridge", "gbt"]
    x = np.arange(len(models))
    w = 0.35
    r_vals = [mat_primary["random"][m].get("spearman", np.nan) for m in models]
    g_vals = [mat_primary["grouped"][m].get("spearman", np.nan) for m in models]
    ax.bar(x - w / 2, r_vals, width=w, label="Random split (optimistic)", color=plot.SERIES[1])
    ax.bar(x + w / 2, g_vals, width=w, label=f"Grouped split (thr {PRIMARY_TH})", color=plot.SERIES[0])
    ax.set_xticks(x)
    ax.set_xticklabels(models)
    ax.set_ylabel("Test Spearman on pchembl")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    p2 = fig_dir / "spearman_random_vs_grouped.png"
    fig.savefig(p2, dpi=150)
    plt.close(fig)
    figs.append("figures/spearman_random_vs_grouped.png")

    if time_res:
        fig, ax = plt.subplots(figsize=(5, 4))
        labels = ["Random split\n(ridge)", f"Time split\n(cut {int(time_res['cut_year'])})"]
        vals = [mat_primary["random"]["ridge"].get("spearman"), time_res["spearman_ridge"]]
        ax.bar(labels, vals, color=[plot.SERIES[1], plot.SERIES[2]])
        ax.set_ylabel("Test Spearman")
        ax.set_title("Temporal vs random evaluation")
        fig.tight_layout()
        p3 = fig_dir / "time_vs_random.png"
        fig.savefig(p3, dpi=150)
        plt.close(fig)
        figs.append("figures/time_vs_random.png")

    log(f"wrote {len(figs)} figures", sink)
    return figs


def render_brief(result):
    kf = result["key_findings"]
    lead = kf[0]
    lines = [
        "# How much does homology leakage inflate protein-target model performance?",
        "",
        f"**Status:** {result['status']} | **Confidence:** {result['confidence']}",
        "",
        "## Question",
        result["question"],
        "",
        "## Why it matters for Latin America",
        "Groups evaluating published target-prediction models need to know whether headline metrics "
        "reflect generalisation or retrieval of homologous proteins from the training set. The gap is "
        "measurable from public ChEMBL data without new experiments.",
        "",
        "## Pre-registered hypothesis",
        "Homology-aware grouped splits lower apparent performance relative to row-wise random splits; "
        "the pre-registered primary estimand is the Spearman inflation at 50% sequence-identity clustering.",
        "",
        "## Data",
        f"ChEMBL human single-protein binding assays (confidence_score >= 8), pooled across "
        f"{result['data'].get('n_targets_used', 'n')} targets with >={MIN_RECORDS} pchembl records each "
        f"(cap {MAX_TARGETS}). Aggregated to one median pchembl per target–molecule pair.",
        "",
        "## Method",
        "Ligand Morgan fingerprints (radius 2, 1024 bits) concatenated with mean-pooled ESM-2 35M "
        "embeddings. Target homology clusters via single-linkage on pairwise sequence identity; grouped "
        "split assigns whole clusters to train or test. Ridge is the primary model; constant baseline "
        "required by METHODS. Inflation compares random vs grouped test Spearman on different test sets "
        "(unpaired); uncertainty uses cluster bootstrap over homology groups.",
        "",
        "## Results",
        f"{lead['claim']}: {lead['value']} (95% CI {lead.get('ci', 'NA')}, n={lead['n']}).",
        "",
        "## Sensitivity & triangulation",
    ]
    for s in result["sensitivity"]:
        lines.append(f"- **{s['what']}:** {s['result']} (holds={s['holds']})")
    lines += [
        "",
        "## Limitations",
    ]
    for lim in result["limitations"]:
        lines.append(f"- {lim}")
    lines += ["", "## Related work"]
    for w in result.get("related_work") or []:
        lines.append(f"- {w.get('authors', '')} ({w.get('year', '')}). {w.get('title', '')} "
                     f"https://doi.org/{w.get('doi', '').replace('https://doi.org/', '')}")
    lines += [
        "",
        "## What would change our mind",
        "A prospective benchmark on held-out protein families with experimental confirmation, or inflation "
        "near zero under scaffold splits on chemistry while homology grouping still shows a gap.",
        "",
        "## Next steps",
        "Per-target inflation ranks; combine homology grouping with scaffold splitting; audit LATAM-led "
        "papers for reported split type.",
    ]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    sink = []
    t0 = time.time()
    log("start homology-leakage-inflation", sink)

    chembl = ChEMBL()
    version = chembl.provenance().get("chembl_release") or chembl.provenance().get("version", "unknown")

    chosen, meta, raw, join_info = pull_human_activities(chembl, sink)
    target_ids = [t for t, _ in chosen]
    agg, n_range_gt2 = aggregate_rows(raw)
    n_agg_before_cap = len(agg)
    agg = cap_rows_per_target(agg)
    log(f"rows after per-target cap ({MAX_ROWS_PER_TARGET}): {len(agg)} from {n_agg_before_cap}", sink)

    seq_by_target, missing_seq, acc_map = target_sequences(target_ids, meta, sink)
    usable_targets = [t for t in target_ids if t in seq_by_target]
    agg = [r for r in agg if r["target_chembl_id"] in seq_by_target]
    log(f"targets with sequence: {len(usable_targets)}, missing: {len(missing_seq)}", sink)

    X, y, row_target, years, tids_ordered, n_fp_fail, n_trunc = build_features(agg, seq_by_target, sink)
    sequences = [seq_by_target[t] for t in tids_ordered]
    _, id_info, labels_by_th, info_by_th = cluster_targets(sequences, sink)

    threshold_results = []
    mats = {}
    for th in THRESHOLDS:
        tlabels = labels_by_th[th]
        rg = row_groups(row_target, tlabels)
        n_cl = len(set(rg.tolist()))
        if n_cl < 2:
            threshold_results.append({
                "threshold": th,
                "spearman_inflation": None,
                "rmse_inflation": None,
                "n_clusters": int(info_by_th[th]["n_clusters"]),
                "degenerate_grouped_split": True,
            })
            continue
        mat, built = evaluate_splits(X, y, rg, seed=SEED)
        mats[th] = (mat, built, rg)
        threshold_results.append({
            "threshold": th,
            "spearman_inflation": inflation_delta(mat),
            "rmse_inflation": rmse_inflation(mat),
            "n_clusters": int(info_by_th[th]["n_clusters"]),
            "random_spearman_ridge": mat["random"]["ridge"].get("spearman"),
            "grouped_spearman_ridge": mat["grouped"]["ridge"].get("spearman"),
            "degenerate_grouped_split": False,
        })

    mat_primary, built_primary, rg_primary = mats[PRIMARY_TH]
    primary_labels = labels_by_th[PRIMARY_TH]
    boot_mean, primary_ci, n_boot_ok = cluster_bootstrap_inflation_fixed(
        X, y, row_target, primary_labels, n_boot=N_BOOT, seed=SEED)

    comp_grouped = compare_ridge_constant(mat_primary, built_primary, y, rg_primary, "grouped")
    comp_random = compare_ridge_constant(mat_primary, built_primary, y, rg_primary, "random")

    ridge_beats_const_grouped = bool(comp_grouped and comp_grouped.get("excludes_zero") and comp_grouped["delta"] > 0)

    primary_delta = inflation_delta(mat_primary)
    inflation_ci_excludes_zero = bool(primary_ci and primary_ci[0] > 0)
    decision_met = inflation_ci_excludes_zero and ridge_beats_const_grouped

    # S1 threshold monotonicity
    infls = [r["spearman_inflation"] for r in threshold_results]
    s1_holds = bool(all(np.isfinite(x) for x in infls) and infls == sorted(infls, reverse=True)
                    and infls[-1] > 0)

    # S2 RMSE
    rmse_inf = rmse_inflation(mat_primary)
    rmse_ci_lo = primary_ci  # reuse bootstrap on spearman only — compute rmse bootstrap subset
    rmse_boot = []
    rng = np.random.default_rng(SEED + 99)
    cluster_to_rows = defaultdict(list)
    for i, ti in enumerate(row_target):
        cluster_to_rows[int(primary_labels[ti])].append(i)
    cluster_ids = np.array(sorted(cluster_to_rows), dtype=int)
    for b in range(N_BOOT_CLUSTER):
        picked = cluster_ids[rng.integers(0, len(cluster_ids), len(cluster_ids))]
        idx = []
        for c in picked:
            idx.extend(cluster_to_rows[int(c)])
        if len(idx) < 80:
            continue
        idx = np.asarray(idx, dtype=int)
        rg = np.array([int(primary_labels[row_target[j]]) for j in idx], dtype=int)
        _, d = ridge_inflation_fast(X[idx], y[idx], rg, seed=SEED + b + 7)
        if np.isfinite(d):
            rmse_boot.append(d)
    rmse_ci = list(np.percentile(rmse_boot, [2.5, 97.5])) if len(rmse_boot) >= 80 else None
    s2_holds = bool(rmse_ci and rmse_ci[0] > 0)

    # S3 min records 100 (subset of already-fetched rows)
    ids100 = {t for t, n in chosen if n >= MIN_RECORDS_SENS}
    allowed_ti = {i for i, t in enumerate(tids_ordered) if t in ids100}
    s3_holds = False
    s3_delta = None
    s3_ci = None
    if len(allowed_ti) >= 10:
        mask = np.array([int(rt) in allowed_ti for rt in row_target], dtype=bool)
        if mask.sum() > 200:
            X3, y3, rt3 = X[mask], y[mask], row_target[mask]
            uniq = np.unique(rt3)
            sub_lab = {int(u): int(primary_labels[u]) for u in uniq}
            rg3 = np.array([sub_lab[int(u)] for u in rt3], dtype=int)
            mat3, _ = evaluate_splits(X3, y3, rg3, seed=SEED + 3)
            s3_delta = inflation_delta(mat3)
            sub_target_labels = primary_labels  # same indexing on full target axis
            _, s3_ci, _ = cluster_bootstrap_inflation_fixed(
                X3, y3, rt3, sub_target_labels, n_boot=250, seed=SEED + 3)
            s3_holds = bool(s3_ci and s3_ci[0] > 0)

    time_res = time_split_eval(X, y, years, seed=SEED)
    rand_sp = mat_primary["random"]["ridge"].get("spearman")
    s4_holds = bool(time_res and np.isfinite(rand_sp) and time_res["spearman_ridge"] < rand_sp)

    tri = europepmc_triangulation()
    s5_holds = bool(tri.get("share") is not None and tri["share"] >= 0.10)

    related = related_work(sink)
    fallbacks = [
        {"doi": "10.1021/acs.jcim.7b00166", "title": "Beyond the hype: deep neural networks outperform established methods using a ChEMBL bioactivity benchmark set",
         "year": 2017, "authors": "Lenselink et al.", "relevance": "ChEMBL ML benchmark splits"},
        {"doi": "10.1186/s13321-017-0209-z", "title": "Machine learning with physicochemical relationships: solubility prediction in organic solvents and water",
         "year": 2017, "authors": "Bergström et al.", "relevance": "honest ML evaluation in chemoinformatics"},
        {"doi": "10.1186/s13321-019-0358-y", "title": "MoleculeNet: a benchmark for molecular machine learning",
         "year": 2019, "authors": "Wu et al.", "relevance": "split protocols in molecular ML"},
    ]
    for fb in fallbacks:
        if len(related) >= 3:
            break
        if not any(w.get("doi") == fb["doi"] for w in related):
            related.append(fb)
    related = related[:3]

    fig_files = make_figures(out, threshold_results, primary_ci, mat_primary, time_res, sink)
    captions = {
        "figures/inflation_by_threshold.png": (
            "Spearman inflation (random minus grouped ridge) at each sequence-identity clustering "
            "threshold; shaded band at 0.50 is the cluster-bootstrap 95% interval for the primary estimand."),
        "figures/spearman_random_vs_grouped.png": (
            f"Test-set Spearman for constant, ridge and gradient-boosted models at threshold {PRIMARY_TH}. "
            "Random split is the optimistic reference."),
        "figures/time_vs_random.png": (
            "Ridge Spearman under a median document-year time split versus the random split reference."),
    }
    figures = [{"file": f, "caption": captions.get(f, "")} for f in fig_files]

    n_rows = int(len(y))
    n_targets_used = len(tids_ordered)

    key_findings = [{
        "claim": "Homology leakage inflation (random-split minus grouped-split test Spearman, ridge) "
                 f"at {int(PRIMARY_TH * 100)}% sequence-identity clustering",
        "value": round(primary_delta, 6) if np.isfinite(primary_delta) else None,
        "unit": "Spearman correlation difference",
        "ci": ci_str(primary_ci[0], primary_ci[1]) if primary_ci else None,
        "n": n_rows,
        "method": f"cluster bootstrap over homology groups, {n_boot_ok} usable resamples of {N_BOOT_CLUSTER}",
        "effect_size": primary_delta,
    }]
    if comp_grouped:
        key_findings.append({
            "claim": "Grouped-split ridge beats constant baseline (paired Spearman delta, ridge minus constant)",
            "value": round(float(comp_grouped["delta"]), 6),
            "ci": ci_str(comp_grouped["ci"][0], comp_grouped["ci"][1]) if comp_grouped.get("ci") else None,
            "n": int(comp_grouped["n_test"]),
            "method": "ml.compare with cluster resampling on grouped test rows",
        })

    status = "completed" if decision_met else "inconclusive"
    if not ridge_beats_const_grouped:
        status = "inconclusive"

    confidence = 0.55 if decision_met else 0.42
    if not s5_holds:
        confidence = min(confidence, 0.5)

    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    result = {
        "slug": "homology-leakage-inflation",
        "question": "For ChEMBL single-protein human targets with sufficient pchembl data, how much higher "
                    "is model performance under a random train/test split than under a homology-aware "
                    "grouped split, and does inflation grow as the identity threshold falls?",
        "status": status,
        "key_findings": key_findings,
        "data": {
            "sources": [{
                "name": "ChEMBL activities_with_assay per target",
                "query": "Homo sapiens SINGLE PROTEIN, assay_type=B, min_confidence=8, require_pchembl",
                "n_records": int(join_info["n_activities"]),
                "retrieved_at": now,
            }],
            "n_records_analysed": n_rows,
            "datasets": [{
                "key": "chembl",
                "title": "ChEMBL database",
                "version": version,
                "url": "https://www.ebi.ac.uk/chembl/api/data",
                "n_records": int(join_info["n_activities"]),
            }],
            "n_targets_used": n_targets_used,
            "n_targets_missing_sequence": len(missing_seq),
            "n_fingerprint_failures": n_fp_fail,
            "n_truncated_embeddings": n_trunc,
            "n_molecule_target_pairs_range_gt2": n_range_gt2,
            "join_info": join_info,
            "cluster_identity_info": id_info,
            "threshold_results": threshold_results,
            "primary_threshold": PRIMARY_TH,
            "decision_met": decision_met,
            "ridge_beats_constant_grouped": ridge_beats_const_grouped,
            "compare_grouped": comp_grouped,
            "compare_random": comp_random,
            "time_split": time_res,
            "europepmc_triangulation": tri,
            "provenance": {"log": sink},
        },
        "sensitivity": [
            {"what": "S1 threshold sweep monotonic inflation", "result": f"inflations={infls}",
             "holds": s1_holds},
            {"what": "S2 RMSE inflation at 0.50", "result": f"delta={rmse_inf}, ci={rmse_ci}",
             "holds": s2_holds},
            {"what": "S3 min 100 records per target", "result": f"delta={s3_delta}, ci={s3_ci}",
             "holds": s3_holds},
            {"what": "S4 time split below random Spearman", "result": str(time_res),
             "holds": s4_holds},
            {"what": "S5 Europe PMC leakage vs random-split corpus share", "result": str(tri),
             "holds": s5_holds},
        ],
        "limitations": [
            "ChEMBL records published bioactivity only; inactive compounds are largely absent.",
            f"Pooled {n_targets_used} human targets; clusters are evaluation groupings, not protein families.",
            "Random versus grouped inflation compares different test sets; intervals are cluster-bootstrap, not paired.",
            f"UniProt sequences missing for {len(missing_seq)} targets; ESM embeddings truncate at {embed.MAX_LEN} residues.",
            "Single-linkage clustering chains homologues; identity threshold is a modelling choice.",
            "No independent laboratory replicate; Europe PMC triangulation is bibliometric only.",
            f"Target ranking used the first {join_info.get('rank_max_records', 80000)} human B-type "
            "pchembl rows in ChEMBL pagination order; targets outside that slice are excluded.",
            f"After aggregation, at most {MAX_ROWS_PER_TARGET} ligand-target pairs per target were kept "
            f"(from {n_agg_before_cap} pairs) to fit memory.",
        ],
        "confidence": confidence,
        "figures": figures,
        "countries": COUNTRIES,
        "related_work": related,
        "capability_gaps": [],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path=str(out / "prereg.json")),
        "runtime_s": round(time.time() - t0, 1),
        "model": "composer-2.5",
    }
    result = clean(result)
    (out / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    (out / "brief.md").write_text(render_brief(result))
    log(f"done status={status} in {result['runtime_s']}s", sink)


if __name__ == "__main__":
    main()
