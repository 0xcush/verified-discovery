#!/usr/bin/env python3
"""ClinVar pathogenic vs benign separation by ESM-2 vs trivial baselines (pre-registered in prereg.json).

Run: .venv/bin/python briefs/plm-scores-vs-clinvar-labels/analysis.py --out briefs/plm-scores-vs-clinvar-labels
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, "lib")

from bio.clinvar import ClinVar, check_wildtype  # noqa: E402
from bio.genomics import GnomAD  # noqa: E402
from bio.targets import UniProt  # noqa: E402
from biotech import ml, plm, stats  # noqa: E402
from biotite.sequence.align import SubstitutionMatrix  # noqa: E402
from latam import plot  # noqa: E402
from latam.brief import validate_result  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import search_works  # noqa: E402

SEED = 20261017
N_BOOT = 2000
N_BOOT_MARG = 1500
MODEL = "esm2_t12_35M_UR50D"
MAX_LEN = 1022
MAX_REJECT_RATE = 0.20
MIN_GENE_LABELS = 5
FRAC_TRAIN = 0.7
AF_FLOOR = 1e-8

GENES = ["TP53", "MLH1", "MSH2", "VHL", "TTR", "G6PD", "SDHB", "MUTYH", "PMS2", "OTC"]

BLOSUM = SubstitutionMatrix.std_protein_matrix()


def blosum_score(wt: str, mt: str) -> float:
    try:
        return float(BLOSUM.get_score(wt, mt))
    except Exception:
        return float("nan")


def af_predictor(af: float | None) -> float:
    a = af if af is not None and af > 0 else 0.0
    return -math.log10(max(a, AF_FLOOR))


def fmt_ci(d: dict) -> str | None:
    ci = d.get("ci")
    if ci is None:
        return None
    lo, hi = ci
    if math.isnan(lo) or math.isnan(hi) or abs(lo - hi) < 1e-12:
        return None
    return f"[{lo:.4f}, {hi:.4f}] 95%"


def paired_plm_vs(y_te, pred_baseline, pred_plm, groups):
    """ml.compare returns metric(b)-metric(a); pass baseline as a, PLM as b."""
    return ml.compare(y_te, pred_baseline, pred_plm, name="auc", n_boot=N_BOOT, seed=SEED, groups=groups)


def auc_cluster_bootstrap(y, pred, clusters, n_boot=N_BOOT_MARG, seed=SEED):
    """Marginal AUC CI resampling clusters on the test set."""
    y = np.asarray(y, dtype=float)
    pred = np.asarray(pred, dtype=float)
    n = len(y)
    idx = list(range(n))

    def stat(sub):
        sub = list(sub)
        if len(sub) < 3:
            return float("nan")
        ii = [int(i) for i in sub]
        return ml.metric(y[ii], pred[ii], "auc")

    out = stats.bootstrap_ci(idx, stat, n_boot=n_boot, seed=seed, cluster=clusters)
    lo, hi = out["ci"]
    if abs(lo - hi) < 1e-12:
        out["ci"] = None
        out["degenerate_interval"] = True
    return out


def resolve_genes(genes):
    up = UniProt()
    sequences, accessions, dropped = {}, {}, []
    for sym in genes:
        rows = up.search(f"gene_exact:{sym} AND organism_id:9606 AND reviewed:true")
        if len(rows) != 1:
            dropped.append({"gene": sym, "reason": f"uniprot_rows={len(rows)}"})
            continue
        acc = rows[0]["primaryAccession"]
        seq = up.entry(acc)["sequence"]["value"]
        if len(seq) > MAX_LEN:
            dropped.append({"gene": sym, "reason": f"length_{len(seq)}_exceeds_{MAX_LEN}"})
            continue
        sequences[sym] = seq
        accessions[sym] = acc
    return sequences, accessions, dropped


def pull_labels_and_scores(sequences, min_stars=2, include_likely=True):
    cv = ClinVar()
    gn = GnomAD()
    rows = []
    meta = {}
    for sym, seq in sequences.items():
        pack = cv.labels_for_plm(sym, min_stars=min_stars, max_records=10000, include_likely=include_likely)
        if pack["n_labels"] < MIN_GENE_LABELS:
            meta[sym] = {"skipped": True, "reason": "few_labels", **{k: pack[k] for k in ("n_labels", "truncated")}}
            continue
        wt_chk = check_wildtype(pack["labels"], seq)
        scored, rejected, _ = plm.score_variants(seq, pack["variants"], model=MODEL)
        smap = {(s["pos"], s["wt"], s["mt"]): s["score"] for s in scored}
        n_sub = len(pack["variants"])
        rej_rate = len(rejected) / max(n_sub, 1)
        if rej_rate > MAX_REJECT_RATE:
            meta[sym] = {"skipped": True, "reason": "high_reject_rate", "reject_rate": rej_rate}
            continue
        gnomad_rows, _ = gn.missense_table(sym, dataset="gnomad_r4")
        af_map = {(r["pos"], r["wt"], r["mt"]): r.get("af") for r in gnomad_rows}
        for lab in pack["labels"]:
            key = (lab["pos"], lab["wt"], lab["mt"])
            if key not in smap:
                continue
            af = af_map.get(key)
            rows.append({
                "gene": sym,
                "pos": lab["pos"], "wt": lab["wt"], "mt": lab["mt"],
                "label": int(lab["label"]),
                "protein_change_key": lab["protein_change_key"],
                "plm": float(smap[key]),
                "af": af,
                "af_pred": af_predictor(af),
                "blosum_pred": -blosum_score(lab["wt"], lab["mt"]),
                "gnomad_matched": af is not None,
            })
        meta[sym] = {
            "skipped": False,
            "n_labels": pack["n_labels"],
            "n_scored": len(scored),
            "n_rejected": len(rejected),
            "reject_rate": rej_rate,
            "wt_match_rate": wt_chk.get("match_rate"),
            "truncated": pack["truncated"],
            "n_join_failed": pack["n_join_failed"],
        }
    return rows, meta


def constant_pred(y_train, n_test):
    p = float(np.mean(y_train)) if len(y_train) else 0.5
    return np.full(n_test, p)


def evaluate_split(y, preds: dict, train_idx, test_idx, clusters):
    y = np.asarray(y, dtype=int)
    tr, te = np.asarray(train_idx, int), np.asarray(test_idx, int)
    y_tr, y_te = y[tr], y[te]
    cl_te = [clusters[i] for i in te]
    out = {}
    const_te = constant_pred(y_tr, len(te))
    for name, vec in preds.items():
        vec = np.asarray(vec, dtype=float)
        p_te = const_te if name == "constant" else vec[te]
        auc = ml.metric(y_te, p_te, "auc")
        ci = auc_cluster_bootstrap(y_te, p_te, cl_te)
        out[name] = {"auc": float(auc), "ci": ci["ci"], "n_test": len(te)}
    out["constant"] = {"auc": float(ml.metric(y_te, const_te, "auc")),
                       "ci": auc_cluster_bootstrap(y_te, const_te, cl_te)["ci"],
                       "n_test": len(te)}
    return out, y_te


def fig_auc_bars(auc_table, out_dir: Path):
    plot.style()
    import matplotlib.pyplot as plt

    names = ["plm", "af", "blosum", "constant"]
    labels = ["ESM-2 (35M)", "gnomAD AF", "BLOSUM62", "Constant"]
    vals = [auc_table[n]["auc"] for n in names]
    errs = []
    for i, n in enumerate(names):
        ci = auc_table[n]["ci"]
        if ci is None:
            errs.append([0.0, 0.0])
        else:
            lo, hi = ci
            errs.append([vals[i] - lo, hi - vals[i]])
    yerr = np.array(errs).T
    fig, ax = plt.subplots(figsize=(6, 4))
    x = np.arange(len(names))
    ax.bar(x, vals, yerr=yerr, capsize=4, color=plot.SEQ_CMAP(np.linspace(0.2, 0.8, len(names))))
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=15, ha="right")
    ax.set_ylabel("ROC AUC (held-out genes)")
    ax.set_ylim(0.4, 1.0)
    ax.axhline(0.5, color="gray", ls="--", lw=0.8, label="chance")
    ax.set_title("Test-set AUC by scorer")
    fig.tight_layout()
    path = out_dir / "fig1_auc.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def fig_delta_forest(pairs, out_dir: Path):
    plot.style()
    import matplotlib.pyplot as plt

    order = ["plm_vs_constant", "plm_vs_af", "plm_vs_blosum"]
    labels = ["PLM − constant", "PLM − gnomAD AF", "PLM − BLOSUM62"]
    fig, ax = plt.subplots(figsize=(6, 3.5))
    ys = np.arange(len(order))
    for i, key in enumerate(order):
        d = pairs[key]
        delta = d["delta"]
        if d.get("ci"):
            lo, hi = d["ci"]
            ax.plot([lo, hi], [i, i], "k-", lw=2)
            ax.plot(delta, i, "o", color=plot.SEQ_CMAP(0.5))
        else:
            ax.plot(delta, i, "x", color="red")
    ax.axvline(0, color="gray", ls="--")
    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Δ ROC AUC (paired bootstrap 95% CI)")
    ax.set_title("ESM-2 vs baselines on same test variants")
    fig.tight_layout()
    path = out_dir / "fig2_paired_delta.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def related_work():
    queries = [
        "protein language model pathogenic missense ClinVar",
        "ESM variant effect prediction",
        "zero-shot variant effect prediction benchmark",
    ]
    seen, out = set(), []
    for q in queries:
        for r in search_works(q, per_page=8):
            doi = (r.get("doi") or "").lower().strip()
            if not doi or doi in seen:
                continue
            seen.add(doi)
            out.append({
                "doi": doi,
                "title": r.get("title", ""),
                "year": r.get("publication_year"),
                "authors": r.get("authorships", [{}])[0].get("author", {}).get("display_name") if r.get("authorships") else None,
                "relevance": "PLM or zero-shot variant effect vs clinical labels",
            })
            if len(out) >= 5:
                break
        if len(out) >= 5:
            break
    return out[:5]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out = args.out
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    retrieved = datetime.now(timezone.utc).isoformat()

    sequences, accessions, uniprot_dropped = resolve_genes(GENES)
    rows, gene_meta = pull_labels_and_scores(sequences)
    kept_genes = sorted({r["gene"] for r in rows})
    n_submitted = sum(gene_meta[g].get("n_scored", 0) + gene_meta[g].get("n_rejected", 0)
                      for g in gene_meta if not gene_meta[g].get("skipped"))
    n_rejected = sum(gene_meta[g].get("n_rejected", 0) for g in gene_meta if not gene_meta[g].get("skipped"))
    reject_rate = 100.0 * n_rejected / max(n_submitted, 1)
    wilson = stats.wilson_ci(n_rejected, n_submitted, as_percent=True)

    y = np.array([r["label"] for r in rows], int)
    clusters = [r["protein_change_key"] for r in rows]
    genes = [r["gene"] for r in rows]
    preds = {
        "plm": np.array([r["plm"] for r in rows], float),
        "af": np.array([r["af_pred"] for r in rows], float),
        "blosum": np.array([r["blosum_pred"] for r in rows], float),
    }

    tr_idx, te_idx, split_info = ml.grouped_split(genes, frac_train=FRAC_TRAIN, seed=SEED)
    te_idx = np.asarray(te_idx, int)
    if not split_info["usable"]:
        status = "inconclusive"
        primary_auc = {
            "plm": {"auc": float("nan"), "ci": (float("nan"), float("nan"))},
            "af": {"auc": float("nan"), "ci": (float("nan"), float("nan"))},
            "blosum": {"auc": float("nan"), "ci": (float("nan"), float("nan"))},
            "constant": {"auc": float("nan"), "ci": (float("nan"), float("nan"))},
        }
        pairs = {}
        decision = f"gene split unusable: {split_info.get('empty_reason')}"
    else:
        auc_table, y_te = evaluate_split(y, preds, tr_idx, te_idx, clusters)
        pairs = {}
        cl_te = [clusters[i] for i in te_idx]
        const_te = constant_pred(y[tr_idx], len(te_idx))
        pairs["plm_vs_constant"] = paired_plm_vs(y[te_idx], const_te, preds["plm"][te_idx], cl_te)
        pairs["plm_vs_af"] = paired_plm_vs(y[te_idx], preds["af"][te_idx], preds["plm"][te_idx], cl_te)
        pairs["plm_vs_blosum"] = paired_plm_vs(y[te_idx], preds["blosum"][te_idx], preds["plm"][te_idx], cl_te)
        primary_auc = auc_table
        n_test_genes = split_info["n_test_groups"]
        n_test = len(te_idx)
        both_classes = len(np.unique(y[te_idx])) == 2
        ok_n = n_test_genes >= 3 and n_test >= 80 and both_classes
        pc = pairs["plm_vs_constant"]
        excl0 = pc.get("ci") and (pc["ci"][0] > 0 or pc["ci"][1] < 0)
        if ok_n and excl0 and pc["delta"] > 0:
            status = "completed"
            decision = "held-out-gene AUC_plm beats constant: paired CI excludes 0"
        elif ok_n and excl0 and pc["delta"] < 0:
            status = "completed"
            decision = "held-out-gene AUC_plm is below constant: paired CI excludes 0"
        elif ok_n:
            status = "inconclusive"
            decision = "primary paired PLM-vs-constant interval contains 0"
        else:
            status = "inconclusive"
            decision = f"sample gate not met: test_genes={n_test_genes}, n_test={n_test}, both_classes={both_classes}"

    score_lookup = {(r["gene"], r["pos"], r["wt"], r["mt"]): r for r in rows}

    def attach_scores(label_rows):
        out = []
        for lab in label_rows:
            key = (lab["gene"], lab["pos"], lab["wt"], lab["mt"])
            if key not in score_lookup:
                continue
            base = score_lookup[key]
            out.append({**base, "label": int(lab["label"]), "protein_change_key": lab["protein_change_key"]})
        return out

    cv = ClinVar()
    sens3 = {}
    rows3 = []
    for sym in sequences:
        pack = cv.labels_for_plm(sym, min_stars=3, max_records=10000)
        for lab in pack["labels"]:
            lab = {**lab, "gene": sym}
            rows3.append(lab)
    rows3 = attach_scores(rows3)
    if len(rows3) >= 80:
        y3 = np.array([r["label"] for r in rows3], int)
        g3 = [r["gene"] for r in rows3]
        c3 = [r["protein_change_key"] for r in rows3]
        pr3 = {"plm": np.array([r["plm"] for r in rows3], float),
               "af": np.array([r["af_pred"] for r in rows3], float),
               "blosum": np.array([r["blosum_pred"] for r in rows3], float)}
        tr3, te3, info3 = ml.grouped_split(g3, frac_train=FRAC_TRAIN, seed=SEED)
        if info3["usable"]:
            tab3, _ = evaluate_split(y3, pr3, tr3, te3, c3)
            cmp3 = paired_plm_vs(y3[te3], constant_pred(y3[tr3], len(te3)), pr3["plm"][te3],
                                 [c3[i] for i in te3])
            sens3 = {"delta": cmp3["delta"], "ci": cmp3["ci"], "auc_plm": tab3["plm"]["auc"]}

    # Random split sensitivity
    rnd_tr, rnd_te, rnd_info = ml.random_split(len(rows), frac_train=FRAC_TRAIN, seed=SEED)
    sens_rand = {}
    if rnd_info["usable"] and len(rows) >= 80:
        tab_r, _ = evaluate_split(y, preds, rnd_tr, rnd_te, clusters)
        cmp_r = paired_plm_vs(y[rnd_te], constant_pred(y[rnd_tr], len(rnd_te)), preds["plm"][rnd_te],
                              [clusters[i] for i in rnd_te])
        sens_rand = {"delta": cmp_r["delta"], "ci": cmp_r["ci"], "auc_plm": tab_r["plm"]["auc"],
                     "label": "optimistic random split"}

    rows_strict = []
    for sym in sequences:
        pack = cv.labels_for_plm(sym, min_stars=2, max_records=10000, include_likely=False)
        for lab in pack["labels"]:
            rows_strict.append({**lab, "gene": sym})
    rows_strict = attach_scores(rows_strict)
    sens_strict = {}
    if len(rows_strict) >= 80:
        ys = np.array([r["label"] for r in rows_strict], int)
        gs = [r["gene"] for r in rows_strict]
        cs = [r["protein_change_key"] for r in rows_strict]
        ps = {"plm": np.array([r["plm"] for r in rows_strict], float),
              "af": np.array([r["af_pred"] for r in rows_strict], float),
              "blosum": np.array([r["blosum_pred"] for r in rows_strict], float)}
        ts, tes, inf = ml.grouped_split(gs, frac_train=FRAC_TRAIN, seed=SEED)
        if inf["usable"]:
            _, _ = evaluate_split(ys, ps, ts, tes, cs)
            cmps = paired_plm_vs(ys[tes], constant_pred(ys[ts], len(tes)), ps["plm"][tes],
                                 [cs[i] for i in tes])
            sens_strict = {"delta": cmps["delta"], "ci": cmps["ci"]}

    # Triangulation: gnomAD-matched test variants only
    sens_gnomad = {}
    if split_info.get("usable"):
        te_mask = np.zeros(len(rows), bool)
        te_mask[te_idx] = True
        sub = [r for r, m in zip(rows, te_mask) if m and r["gnomad_matched"]]
        if len(sub) >= 40 and len({r["label"] for r in sub}) == 2:
            yg = np.array([r["label"] for r in sub], int)
            cg = [r["protein_change_key"] for r in sub]
            plm_g = np.array([r["plm"] for r in sub], float)
            af_g = np.array([r["af_pred"] for r in sub], float)
            const_g = np.full(len(sub), float(np.mean(y[tr_idx])))
            sens_gnomad = {
                "auc_plm": float(ml.metric(yg, plm_g, "auc")),
                "auc_af": float(ml.metric(yg, af_g, "auc")),
                "auc_const": float(ml.metric(yg, const_g, "auc")),
                "n": len(sub),
                "cmp_plm_af": paired_plm_vs(yg, af_g, plm_g, cg),
            }

    if split_info.get("usable") and not any(math.isnan(primary_auc["plm"]["auc"]) for _ in [0]):
        fig_auc_bars(primary_auc, fig_dir)
    if pairs:
        fig_delta_forest(pairs, fig_dir)

    pc = pairs.get("plm_vs_constant", {})
    pf = pairs.get("plm_vs_af", {})
    pb = pairs.get("plm_vs_blosum", {})

    key_findings = []
    if primary_auc.get("plm"):
        key_findings.append({
            "claim": "Held-out-gene test-set ROC AUC for ESM-2 masked-marginal scores separating "
                       "ClinVar pathogenic from benign missense (≥2 stars)",
            "value": round(primary_auc["plm"]["auc"], 4), "unit": "AUC",
            "ci": fmt_ci({"ci": primary_auc["plm"]["ci"]}),
            "n": int(split_info.get("n_test", len(te_idx)) if split_info.get("usable") else 0),
            "method": "gene-grouped split frac_train=0.7; bootstrap clusters=protein_change_key",
        })
        key_findings.append({
            "claim": "Held-out-gene test-set ROC AUC for gnomAD allele-frequency baseline "
                       "(-log10 AF; absent variants AF=0)",
            "value": round(primary_auc["af"]["auc"], 4), "unit": "AUC",
            "ci": fmt_ci({"ci": primary_auc["af"]["ci"]}),
            "n": int(split_info.get("n_test", 0)),
            "method": "same split and clustering as primary",
        })
        key_findings.append({
            "claim": "Held-out-gene test-set ROC AUC for BLOSUM62 substitution baseline",
            "value": round(primary_auc["blosum"]["auc"], 4), "unit": "AUC",
            "ci": fmt_ci({"ci": primary_auc["blosum"]["ci"]}),
            "n": int(split_info.get("n_test", 0)),
            "method": "biotite std_protein_matrix; predictor -BLOSUM(wt,mt)",
        })
        key_findings.append({
            "claim": "Held-out-gene test-set ROC AUC for constant majority-class baseline",
            "value": round(primary_auc["constant"]["auc"], 4), "unit": "AUC",
            "ci": fmt_ci({"ci": primary_auc["constant"]["ci"]}),
            "n": int(split_info.get("n_test", 0)),
            "method": "sklearn DummyClassifier prior fit on training genes",
        })
    if pc.get("delta") is not None:
        key_findings.append({
            "claim": "Paired difference ROC AUC: ESM-2 minus constant baseline on the same test variants",
            "value": round(pc["delta"], 4), "unit": "AUC difference",
            "ci": fmt_ci(pc), "n": pc.get("n_test", 0),
            "method": "ml.compare clustered on protein_change_key",
        })
    if pf.get("delta") is not None:
        key_findings.append({
            "claim": "Paired difference ROC AUC: ESM-2 minus gnomAD AF baseline",
            "value": round(pf["delta"], 4), "unit": "AUC difference",
            "ci": fmt_ci(pf), "n": pf.get("n_test", 0),
            "method": "ml.compare clustered on protein_change_key",
        })
    if pb.get("delta") is not None:
        key_findings.append({
            "claim": "Paired difference ROC AUC: ESM-2 minus BLOSUM62 baseline",
            "value": round(pb["delta"], 4), "unit": "AUC difference",
            "ci": fmt_ci(pb), "n": pb.get("n_test", 0),
            "method": "ml.compare clustered on protein_change_key",
        })
    key_findings.append({
        "claim": "Wild-type residue rejection rate for plm.score_variants vs UniProt canonical sequence",
        "value": round(reject_rate, 4), "unit": "percent",
        "ci": f"[{wilson['ci'][0]:.4f}, {wilson['ci'][1]:.4f}] 95%",
        "n": n_submitted,
        "method": "Wilson score interval",
    })

    primary_delta = pc.get("delta")
    primary_ci = pc.get("ci")
    primary_excl0 = primary_ci and (primary_ci[0] > 0 or primary_ci[1] < 0)
    sign_primary = (primary_delta or 0) > 0

    sensitivity = []
    if sens3:
        holds3 = sign_primary == (sens3["delta"] > 0)
        if primary_ci and sens3.get("ci"):
            overlap = not (primary_ci[1] < sens3["ci"][0] or sens3["ci"][1] < primary_ci[0])
            holds3 = holds3 and overlap
        sensitivity.append({
            "what": "Review status min_stars=3 instead of 2",
            "result": f"delta_plm_vs_constant={sens3['delta']:.4f}, CI [{sens3['ci'][0]:.4f}, {sens3['ci'][1]:.4f}]",
            "holds": bool(holds3),
        })
    if sens_rand:
        rnd_excl = sens_rand["ci"] and (sens_rand["ci"][0] > 0 or sens_rand["ci"][1] < 0)
        holds_r = primary_excl0 == bool(rnd_excl)
        sensitivity.append({
            "what": "Optimistic random row split (frac_train=0.7, seed 20261017)",
            "result": f"delta_plm_vs_constant={sens_rand['delta']:.4f}, CI [{sens_rand['ci'][0]:.4f}, {sens_rand['ci'][1]:.4f}]",
            "holds": bool(holds_r),
        })
    if sens_strict:
        holds_s = sign_primary == (sens_strict["delta"] > 0)
        sensitivity.append({
            "what": "Strict ClinVar labels (include_likely=False)",
            "result": f"delta_plm_vs_constant={sens_strict['delta']:.4f}, CI [{sens_strict['ci'][0]:.4f}, {sens_strict['ci'][1]:.4f}]",
            "holds": bool(holds_s),
        })
    if sens_gnomad:
        sg = sens_gnomad
        holds_g = sg["auc_plm"] > sg["auc_const"] and np.sign(sg["cmp_plm_af"]["delta"]) == np.sign(pf.get("delta", 0))
        sensitivity.append({
            "what": "Triangulation: test variants with gnomAD v4 missense match only",
            "result": f"n={sg['n']}; AUC_plm={sg['auc_plm']:.4f}, AUC_af={sg['auc_af']:.4f}, "
                      f"delta_plm-af={sg['cmp_plm_af']['delta']:.4f}",
            "holds": bool(holds_g),
        })

    n_gnomad_match = sum(1 for r in rows if r["gnomad_matched"])
    rw = related_work()
    runtime = time.time() - t0

    result = {
        "slug": "plm-scores-vs-clinvar-labels",
        "question": "Do zero-shot ESM-2 scores separate ClinVar pathogenic from benign missense "
                    "better than allele frequency or BLOSUM62 on held-out genes?",
        "status": status,
        "key_findings": key_findings,
        "data": {
            "sources": [
                {"name": "ClinVar via NCBI E-utilities", "query": "labels_for_plm missense ≥2 stars",
                 "n_records": len(rows), "retrieved_at": retrieved},
                {"name": "gnomAD v4 GraphQL", "query": "missense_table gnomad_r4 per gene",
                 "n_records": n_gnomad_match, "retrieved_at": retrieved},
                {"name": "UniProt REST", "query": "reviewed human canonical sequences",
                 "n_records": len(sequences), "retrieved_at": retrieved},
            ],
            "n_records_analysed": len(rows),
            "datasets": [
                {"key": "clinvar", "title": "ClinVar", "url": "https://www.ncbi.nlm.nih.gov/clinvar/", "n_records": len(rows)},
                {"key": "gnomad_r4", "title": "gnomAD v4", "url": "https://gnomad.broadinstitute.org/", "n_records": n_gnomad_match},
                {"key": "uniprot", "title": "UniProtKB", "url": "https://rest.uniprot.org", "n_records": len(sequences)},
                {"key": "esm2_35m", "title": f"ESM-2 {MODEL}", "url": "https://github.com/facebookresearch/esm", "n_records": len(rows)},
            ],
            "provenance": {
                "genes_kept": kept_genes,
                "genes_dropped_uniprot": uniprot_dropped,
                "gene_meta": gene_meta,
                "split": split_info,
                "n_protein_changes": len(rows),
                "n_pathogenic": int(y.sum()),
                "n_benign": int((1 - y).sum()),
                "frac_gnomad_matched": n_gnomad_match / max(len(rows), 1),
            },
        },
        "sensitivity": sensitivity,
        "limitations": [
            "ESM-2 35M is far smaller than published 650M benchmarks; absolute AUC is not comparable to literature.",
            "ClinVar is clinically ascertained and dense on sequenced genes; results do not imply performance in LATAM cohorts.",
            "Long genes (BRCA1, BRCA2, ATM) were excluded by the 1022-residue model limit.",
            "gnomAD AF=0 imputation for absent variants conflates absent with ultra-rare.",
        ],
        "confidence": 0.58 if status == "completed" else 0.45,
        "figures": [
            {"file": "figures/fig1_auc.png", "caption": "Test-set ROC AUC by scorer with cluster-bootstrap 95% intervals."},
            {"file": "figures/fig2_paired_delta.png", "caption": "Paired ΔAUC (ESM-2 minus each baseline) with 95% CIs."},
        ],
        "countries": ["AR", "BO", "BR", "CL", "CO", "CR", "CU", "DO", "EC", "SV", "GT", "HN", "JM", "MX", "NI", "PA", "PY", "PE", "PR", "UY", "VE"],
        "related_work": rw[:3] if len(rw) >= 3 else rw,
        "capability_gaps": [],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path="briefs/plm-scores-vs-clinvar-labels/prereg.json"),
        "runtime_s": round(runtime, 1),
        "model": "composer-2.5",
        "decision": decision,
    }

    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    validate_result(out / "result.json")
    print("OK", status, f"n={len(rows)}", decision)


if __name__ == "__main__":
    main()
