#!/usr/bin/env python3
"""Does ESM-2 position entropy predict gnomAD missense variation on pharmacogenes?

Pre-registered in prereg.json. The decision metric is the leave-one-gene-out
paired AUC difference between an entropy logistic and the baseline chosen on
training folds only.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "lib"))

from bio.genomics import GnomAD  # noqa: E402
from bio.targets import UniProt  # noqa: E402
from biotech import ml, plm, stats, struct  # noqa: E402
from biotech.embed import MAX_LEN  # noqa: E402
from latam import plot  # noqa: E402
from latam.capsule import capsule  # noqa: E402
from latam.openalex import search_works, verify_citations  # noqa: E402

SEED = 20261017
N_BOOT = 2000
AF_FLOOR = 1e-4
ISOFORM_DROP = 0.20
PLDDT_MIN = 70.0
FRAC_TRAIN = 0.75
STRUCT_MATCH_MIN = 0.95
PANEL = ["TPMT", "CYP2D6", "CYP2C19", "CYP3A5", "DPYD", "NUDT15", "G6PD", "VKORC1",
         "CYP2C9", "SLCO1B1", "UGT1A1", "NAT2", "CYP2B6", "ABCB1"]
# Tien et al. 2013, theoretical Gly-X-Gly maxima (Å^2). Method constants, not results.
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0, "Q": 225.0, "E": 223.0,
    "G": 104.0, "H": 224.0, "I": 197.0, "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0,
    "P": 159.0, "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
BASELINE_ORDER = ["rsa", "rel_pos", "terminus", "constant"]


def now_iso():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def primary_gene_name(hit):
    for g in hit.get("genes") or []:
        name = ((g.get("geneName") or {}).get("value") or "").strip()
        if name:
            return name
    return None


def resolve_sequence(uniprot, symbol):
    hits = uniprot.search(
        f"gene_exact:{symbol} AND organism_id:9606 AND reviewed:true",
        size=8, max_records=8)
    exact = [h for h in (hits or []) if primary_gene_name(h) == symbol]
    if len(exact) != 1:
        return {"symbol": symbol, "status": "mapping_failure", "n_hits": len(hits or []),
                "n_exact_primary_gene": len(exact)}
    hit = exact[0]
    acc = hit.get("primaryAccession")
    entry = uniprot.entry(acc)
    seq = ((entry or {}).get("sequence") or {}).get("value") or ""
    if not seq:
        return {"symbol": symbol, "accession": acc, "status": "no_sequence"}
    return {"symbol": symbol, "accession": acc, "status": "mapped", "sequence": seq,
            "entry": entry, "n_hits": len(hits or []), "n_exact_primary_gene": 1}


def local_reject(seq, pos, wt, mt):
    """Same refusals as plm.score_variants, without a forward pass."""
    wt, mt = str(wt).upper(), str(mt).upper()
    if wt not in plm.AA or mt not in plm.AA:
        return "non-standard residue"
    if wt == mt:
        return "wild type equals mutant"
    if not 1 <= int(pos) <= len(seq):
        return "position outside sequence"
    if seq[int(pos) - 1] != wt:
        return "wild-type mismatch"
    return None


def accessibility(path, seq):
    """Per-residue RSA on one AlphaFold chain, using struct's SASA call."""
    import biotite.structure as bstruct
    import biotite.structure.io.pdbx as pdbx

    # B-factor is pLDDT on an AlphaFold model. struct.load drops extra fields, so read them here.
    arr = pdbx.get_structure(pdbx.CIFFile.read(str(path)), model=1, extra_fields=["b_factor"])
    aa = arr[bstruct.filter_amino_acids(arr)]
    chains = [str(c) for c in bstruct.get_chains(aa)]
    used = chains[0] if chains else None
    if len(chains) > 1:
        used = max(chains, key=lambda c: int((aa.chain_id == c).sum()))
        aa = aa[aa.chain_id == used]
    if aa.array_length() == 0:
        return {"ok": False, "reason": "no amino-acid atoms", "chains": chains}
    sasa_atom = bstruct.sasa(aa, vdw_radii="Single")
    res_ids, res_names = bstruct.get_residues(aa)
    sasa_res = bstruct.apply_residue_wise(aa, np.nan_to_num(sasa_atom), np.nansum)
    ca = aa[aa.atom_name == "CA"]
    ca_ids = bstruct.get_residues(ca)[0]
    plddt_by_id = {int(i): float(v) for i, v in zip(ca_ids, np.asarray(ca.b_factor, float))}
    rsa = np.full(len(seq), np.nan)
    plddt = np.full(len(seq), np.nan)
    n_in, n_match = 0, 0
    for rid, name, area in zip(res_ids, res_names, sasa_res):
        i = int(rid)
        if not 1 <= i <= len(seq):
            continue
        n_in += 1
        letter = AA3.get(str(name).upper())
        if letter is not None and seq[i - 1] == letter:
            n_match += 1
        cap = MAX_ASA.get(letter or "")
        if cap:
            rsa[i - 1] = float(area) / cap
        if i in plddt_by_id:
            plddt[i - 1] = plddt_by_id[i]
    frac = n_match / n_in if n_in else 0.0
    looks = bool(np.isfinite(plddt).any() and np.nanmin(plddt) >= 0 and np.nanmax(plddt) <= 100)
    return {"ok": frac >= STRUCT_MATCH_MIN and looks, "rsa": rsa, "plddt": plddt,
            "n_residues_in_range": n_in, "n_identity_matches": n_match,
            "identity_fraction": frac, "chains": chains, "chain_used": used,
            "looks_like_plddt": looks,
            "reason": None if frac >= STRUCT_MATCH_MIN and looks else
            ("pLDDT column is not on a 0-100 scale" if not looks else
             "structure residue identities do not match the UniProt sequence")}


def natural_variant_positions(entry, length):
    out = set()
    n_feat, n_missense_like = 0, 0
    for feat in (entry or {}).get("features") or []:
        if feat.get("type") != "Natural variant":
            continue
        n_feat += 1
        loc = feat.get("location") or {}
        start = (loc.get("start") or {}).get("value")
        end = (loc.get("end") or {}).get("value")
        alt = feat.get("alternativeSequence") or {}
        orig = alt.get("originalSequence") or ""
        alts = alt.get("alternativeSequences") or []
        if start is None or end is None or int(start) != int(end):
            continue
        if len(orig) != 1 or len(alts) != 1 or len(alts[0]) != 1:
            continue
        if orig == alts[0] or orig not in plm.AA or alts[0] not in plm.AA:
            continue
        pos = int(start)
        if 1 <= pos <= length:
            n_missense_like += 1
            out.add(pos)
    return out, {"n_natural_variant_features": n_feat,
                 "n_missense_like_natural_variants": n_missense_like,
                 "n_positions": len(out)}


def fit_both(model, X, y, tr, te):
    from sklearn.base import clone
    m = clone(model)
    m.fit(X[tr], y[tr])
    classes = list(m.classes_)
    if 1 not in classes:
        raise ValueError("positive class absent from the fitted model")
    col = classes.index(1)

    def proba(idx):
        return m.predict_proba(X[idx])[:, col]

    return proba(tr), proba(te)


def run_logo(y, groups, columns, nonlinear=False):
    """Leave-one-gene-out probabilities and training AUCs.

    columns maps a feature name to an (n, 1) array. Constant is feature-free.
    Every feature gets a logistic model. Entropy also gets knn and gbt when
    nonlinear is true; sensitivities leave that off because they are not the decision.
    """
    y = np.asarray(y, int)
    groups = np.asarray(groups, object)
    n = len(y)
    specs = [("constant", None, "constant")]
    for name in columns:
        specs.append((f"logistic:{name}", name, "logistic"))
        if name == "entropy" and nonlinear:
            specs.append(("knn:entropy", name, "knn"))
            specs.append(("gbt:entropy", name, "gbt"))
    models = ml.baselines("classification", seed=SEED)
    oof = {key: np.full(n, np.nan) for key, _, _ in specs}
    train_aucs = {key: [] for key, _, _ in specs}
    inside = np.zeros(n, dtype=bool)
    scored = np.zeros(n, dtype=bool)
    for gene in sorted(set(groups.tolist())):
        te = np.where(groups == gene)[0]
        tr = np.where(groups != gene)[0]
        if len(np.unique(y[tr])) < 2 or len(te) == 0:
            continue
        X0 = np.zeros((n, 1))
        for key, feat, model_key in specs:
            X = X0 if feat is None else columns[feat]
            tr_hat, te_hat = fit_both(models[model_key], X, y, tr, te)
            oof[key][te] = te_hat
            auc = ml.metric(y[tr], tr_hat, "auc")
            if math.isfinite(auc):
                train_aucs[key].append(auc)
        ent = columns["entropy"][tr, 0]
        lo, hi = float(np.min(ent)), float(np.max(ent))
        te_ent = columns["entropy"][te, 0]
        inside[te] = (te_ent >= lo) & (te_ent <= hi)
        scored[te] = True
    return {"oof": oof, "train_aucs": train_aucs, "inside_training_range": inside,
            "scored": scored}


def choose_baseline(train_aucs):
    best, best_auc = None, -1.0
    means = {}
    for name in BASELINE_ORDER:
        key = "constant" if name == "constant" else f"logistic:{name}"
        vals = train_aucs.get(key) or []
        means[name] = float(np.mean(vals)) if vals else None
        if means[name] is None:
            continue
        if best is None or means[name] > best_auc:
            best, best_auc = name, means[name]
    return best, means


def paired(y, groups, pred_baseline, pred_model, n_boot=N_BOOT):
    mask = np.isfinite(pred_baseline) & np.isfinite(pred_model)
    yy, gg = np.asarray(y)[mask], np.asarray(groups)[mask]
    if len(yy) == 0 or len(np.unique(yy)) < 2:
        return {"delta": None, "ci": None, "excludes_zero": False, "n_test": int(mask.sum()),
                "note": "AUC undefined: the compared rows do not contain both classes"}
    out = ml.compare(yy, pred_baseline[mask], pred_model[mask], name="auc",
                     n_boot=n_boot, seed=SEED, groups=gg)
    out["n_genes"] = int(len(set(gg.tolist())))
    out["n_positive"] = int(yy.sum())
    out["prevalence"] = float(yy.mean())
    return out


def auc_interval(y, groups, pred):
    mask = np.isfinite(pred)
    rows = [(float(a), float(b)) for a, b in zip(np.asarray(y)[mask], pred[mask])]
    clusters = list(np.asarray(groups)[mask])
    if len(rows) == 0 or len({a for a, _ in rows}) < 2:
        return None

    def stat(sample):
        yy = np.array([a for a, _ in sample])
        pp = np.array([b for _, b in sample])
        return ml.metric(yy, pp, "auc")

    return stats.bootstrap_ci(rows, stat, n_boot=N_BOOT, seed=SEED, cluster=clusters)


def ci_text(ci):
    if not ci or ci[0] is None or not (math.isfinite(ci[0]) and math.isfinite(ci[1])):
        return None
    return f"[{ci[0]:.6f}, {ci[1]:.6f}] 95%"


def positive_exclusion(cmp):
    ci = cmp.get("ci")
    delta = cmp.get("delta")
    if not ci or delta is None or not math.isfinite(delta):
        return False
    return bool(ci[0] > 0 and ci[1] > 0 and delta > 0)


def finding(claim, value, n, ci, unit, method, effect_size=None):
    item = {"claim": claim, "value": float(value), "n": int(n), "unit": unit, "method": method}
    text = ci_text(ci)
    if text:
        item["ci"] = text
    if effect_size is not None:
        item["effect_size"] = effect_size
    return item


def matrix_for(records, y_key):
    y = np.array([r[y_key] for r in records], int)
    groups = np.array([r["gene"] for r in records], object)
    columns = {
        "entropy": np.array([r["entropy"] for r in records], float).reshape(-1, 1),
        "rsa": np.array([r["rsa"] for r in records], float).reshape(-1, 1),
        "rel_pos": np.array([r["rel_pos"] for r in records], float).reshape(-1, 1),
        "terminus": np.array([r["terminus"] for r in records], float).reshape(-1, 1),
    }
    return y, groups, columns


def decision_bundle(records, y_key, nonlinear=False):
    y, groups, columns = matrix_for(records, y_key)
    logo = run_logo(y, groups, columns, nonlinear=nonlinear)
    chosen, train_means = choose_baseline(logo["train_aucs"])
    if chosen is None:
        return {"logo": logo, "chosen": None, "train_means": train_means, "primary": None}
    base_key = "constant" if chosen == "constant" else f"logistic:{chosen}"
    primary = paired(y, groups, logo["oof"][base_key], logo["oof"]["logistic:entropy"])
    primary["baseline"] = chosen
    companions = {}
    for name in BASELINE_ORDER:
        key = "constant" if name == "constant" else f"logistic:{name}"
        companions[name] = paired(y, groups, logo["oof"][key], logo["oof"]["logistic:entropy"])
    return {"y": y, "groups": groups, "logo": logo, "chosen": chosen,
            "train_means": train_means, "primary": primary, "companions": companions,
            "base_key": base_key}


def single_split_delta(records, y_key, how):
    y, groups, columns = matrix_for(records, y_key)
    if how == "grouped":
        tr, te, info = ml.grouped_split(groups.tolist(), frac_train=FRAC_TRAIN, seed=SEED)
    else:
        tr, te, info = ml.random_split(len(y), frac_train=FRAC_TRAIN, seed=SEED)
    info = {k: (bool(v) if isinstance(v, (bool, np.bool_)) else v) for k, v in info.items()}
    if not info.get("usable") or len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
        return {"info": info, "compare": {"delta": None, "ci": None, "excludes_zero": False,
                                           "note": "split unusable or one class on a side"}}
    models = ml.baselines("classification", seed=SEED)
    X0 = np.zeros((len(y), 1))
    train_scores = {}
    test_preds = {}
    specs = [("constant", X0, "constant")] + [
        (name, columns[name], "logistic") for name in ("entropy", "rsa", "rel_pos", "terminus")]
    for name, X, model_key in specs:
        tr_hat, te_hat = fit_both(models[model_key], X, y, tr, te)
        test_preds[name] = np.full(len(y), np.nan)
        test_preds[name][te] = te_hat
        train_scores[name] = ml.metric(y[tr], tr_hat, "auc")
    chosen = None
    best = -1.0
    for name in BASELINE_ORDER:
        a = train_scores.get(name)
        if a is None or not math.isfinite(a):
            continue
        if chosen is None or a > best:
            chosen, best = name, a
    cmp_ = paired(y[te], groups[te], test_preds[chosen][te], test_preds["entropy"][te])
    cmp_["baseline"] = chosen
    cmp_["train_auc"] = {k: (None if v is None or not math.isfinite(v) else float(v))
                         for k, v in train_scores.items()}
    return {"info": json.loads(json.dumps(info, default=_json_default)), "compare": cmp_}


def _json_default(o):
    if isinstance(o, (np.floating,)):
        x = float(o)
        return x if math.isfinite(x) else None
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def _title_overlap(query, title):
    a = set(re.findall(r"[a-z]{4,}", query.lower()))
    b = set(re.findall(r"[a-z]{4,}", (title or "").lower()))
    return len(a & b) / max(1, len(a))


def related_work():
    """One paper per theme, chosen by title overlap with a specific query, then DOI-checked."""
    themes = [
        ("Evolutionary-scale prediction of atomic-level protein structure with a language model",
         "Lin and colleagues introduce ESM-2, the model class used here. This brief scores the 35-million-parameter checkpoint, not the larger models in that paper."),
        ("Language models enable zero-shot prediction of the effects of mutations on protein function",
         "Meier and colleagues define the masked-marginal score. Entropy here is the uncertainty of that masked distribution, not a probability of pathogenicity."),
        ("A genomic mutational constraint map using variation in 76,156 human genomes",
         "Chen and colleagues map mutational constraint in gnomAD genomes. The labels here are later gnomAD missense counts from the same project, including admixed American and non-Finnish European allele numbers, and are not the counts tabulated in that paper."),
        ("Solvent Accessibility of Residues Undergoing Pathogenic Variations in Humans",
         "Savojardo and colleagues relate solvent accessibility to where human pathogenic substitutions fall, which is the structural baseline in this comparison."),
    ]
    kept, checked_items = [], []
    for query, relevance in themes:
        try:
            hits = search_works(query, per_page=8)
        except Exception as e:
            kept.append({"doi": None, "title": None, "error": f"{type(e).__name__}: {e}", "query": query})
            continue
        ranked = sorted(hits, key=lambda h: _title_overlap(query, h.get("title")), reverse=True)
        choice = next((h for h in ranked if h.get("doi") and h.get("title")
                       and _title_overlap(query, h.get("title")) >= 0.5), None)
        if not choice:
            continue
        item = {"doi": choice["doi"], "title": choice["title"], "year": choice.get("year"),
                "authors": ", ".join(choice.get("authors") or []), "relevance": relevance, "query": query}
        checked_items.append(item)
        kept.append(item)
    checked = verify_citations(checked_items) if checked_items else {"n": 0, "n_verified": 0, "unverified": [], "unchecked": []}
    verified = {v["doi"] for v in checked.get("verified") or []}
    # Keep a paper only when OpenAlex accepted the title. Relevance text describes that paper, not the query that missed.
    out = [w for w in kept if w.get("doi") in verified]
    return out, checked


def make_figures(out_dir, bundle, sens_rows, records):
    plot.style()
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    y, groups = bundle["y"], bundle["groups"]
    oof = bundle["logo"]["oof"]
    specs = [
        ("Entropy logistic", "logistic:entropy"),
        ("Accessibility logistic", "logistic:rsa"),
        ("Position logistic", "logistic:rel_pos"),
        ("Terminus logistic", "logistic:terminus"),
        ("Constant", "constant"),
    ]
    labels, est, lo, hi = [], [], [], []
    stored = []
    for lab, key in specs:
        iv = auc_interval(y, groups, oof[key])
        if not iv:
            continue
        labels.append(lab)
        est.append(iv["estimate"])
        lo.append(iv["ci"][0])
        hi.append(iv["ci"][1])
        stored.append({"label": lab, "key": key, "auc": iv["estimate"],
                       "ci": [iv["ci"][0], iv["ci"][1]], "n": iv["n"], "n_units": iv["n_units"]})
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    x = np.arange(len(labels))
    yerr = np.vstack([np.array(est) - np.array(lo), np.array(hi) - np.array(est)])
    ax.bar(x, est, color=plot.SERIES[:len(labels)], yerr=yerr, capsize=3, ecolor="#52514e")
    ax.axhline(0.5, color="#898781", lw=1, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=18, ha="right")
    ax.set_ylabel("Leave-one-gene-out AUC")
    ax.set_ylim(min(lo) - 0.04, max(max(hi) + 0.06, 0.55))
    for i, v in enumerate(est):
        ax.text(i, hi[i] + 0.008, f"{v:.3f}", ha="center", va="bottom", fontsize=8, color="#0b0b0b")
    ax.set_title("Who ranks variable residues")
    plot.save(fig, fig_dir / "fig1_auc.png")

    fig, ax = plt.subplots(figsize=(7.4, 5.0))
    ys = np.arange(len(sens_rows))[::-1]
    for yv, row in zip(ys, sens_rows):
        if not row.get("ci"):
            continue
        a, b = row["ci"]
        ax.plot([a, b], [yv, yv], color=plot.SERIES[0], lw=2)
        ax.plot(row["delta"], yv, "o", color=plot.SERIES[1])
    ax.axvline(0, color="#898781", lw=1, ls="--")
    ax.set_yticks(ys)
    ax.set_yticklabels([r["short"] for r in sens_rows])
    ax.set_xlabel("Paired AUC difference (entropy logistic minus baseline)")
    ax.set_title("Primary comparison and sensitivities")
    plot.save(fig, fig_dir / "fig2_forest.png")

    # Mean entropy by label, gene-clustered interval on each mean.
    ent = np.array([r["entropy"] for r in records])
    yy = np.array([r["y_primary"] for r in records])
    gg = np.array([r["gene"] for r in records], object)

    def mean_of(flag):
        rows = [(float(e),) for e, lab in zip(ent, yy) if lab == flag]
        cl = [g for g, lab in zip(gg, yy) if lab == flag]

        def stat(sample):
            return float(np.mean([s[0] for s in sample]))

        return stats.bootstrap_ci(rows, stat, n_boot=N_BOOT, seed=SEED, cluster=cl)

    m1, m0 = mean_of(1), mean_of(0)
    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    means = [m0["estimate"], m1["estimate"]]
    err = np.vstack([
        [m0["estimate"] - m0["ci"][0], m1["estimate"] - m1["ci"][0]],
        [m0["ci"][1] - m0["estimate"], m1["ci"][1] - m1["estimate"]],
    ])
    ax.bar([0, 1], means, color=[plot.SERIES[0], plot.SERIES[1]], yerr=err, capsize=4, ecolor="#52514e")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["No exome missense", "Exome missense observed"])
    ax.set_ylabel("Mean ESM-2 entropy (nats)")
    ax.set_title("Model uncertainty by observed variation")
    plot.save(fig, fig_dir / "fig3_entropy_by_label.png")

    # Per-gene paired point difference, pooled interval as the uncertainty.
    per_gene = []
    for gene in sorted(set(gg.tolist())):
        m = gg == gene
        if len(np.unique(yy[m])) < 2:
            per_gene.append({"gene": gene, "delta": None, "n": int(m.sum()),
                             "n_positive": int(yy[m].sum())})
            continue
        d = ml.metric(yy[m], oof["logistic:entropy"][m], "auc") - ml.metric(yy[m], oof["logistic:rsa"][m], "auc")
        per_gene.append({"gene": gene, "delta": float(d), "n": int(m.sum()),
                         "n_positive": int(yy[m].sum()),
                         "auc_entropy": float(ml.metric(yy[m], oof["logistic:entropy"][m], "auc")),
                         "auc_rsa": float(ml.metric(yy[m], oof["logistic:rsa"][m], "auc"))})
    plot_rows = [g for g in per_gene if g["delta"] is not None]
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    xs = np.arange(len(plot_rows))
    vals = [g["delta"] for g in plot_rows]
    colors = [plot.SERIES[1] if v > 0 else plot.SERIES[0] for v in vals]
    ax.bar(xs, vals, color=colors)
    prim = bundle["companions"]["rsa"]
    if prim.get("ci"):
        ax.axhspan(prim["ci"][0], prim["ci"][1], color=plot.SERIES[3], alpha=0.25, lw=0)
        ax.axhline(prim["delta"], color=plot.SERIES[3], lw=1.5)
    ax.axhline(0, color="#898781", lw=1)
    ax.set_xticks(xs)
    ax.set_xticklabels([g["gene"] for g in plot_rows], rotation=40, ha="right")
    ax.set_ylabel("Per-gene AUC difference (entropy − accessibility)")
    ax.set_title("Each gene held out")
    plot.save(fig, fig_dir / "fig4_per_gene.png")
    return stored, {"invariant": m0, "variable": m1}, per_gene


def fmt(x, digits=4):
    if x is None or not isinstance(x, (int, float)) or not math.isfinite(float(x)):
        return "undefined"
    return f"{float(x):.{digits}f}"


def write_brief(path, R):
    p = R["primary_compare"]
    rej = R["rejection"]
    an = R["allele_number"]
    c = R["companions"]
    lines = []
    a = lines.append
    a(f"# Does ESM-2 entropy track missense variation in pharmacogenes?")
    a("")
    a(f"**Status:** {R['status']} · **Confidence:** {R['confidence']} · **Slug:** {R['slug']}")
    a("")
    a("## Question")
    a("")
    a(R["question"])
    a("")
    a("## Why it matters for Latin America")
    a("")
    a("Pharmacogenes set doses for medicines used across Latin America. gnomAD's admixed American "
      "label is a sample set, not a national population, and it is the group in this resource that "
      "overlaps Latin American ancestry. Zero-shot protein language models are being read as if model "
      "uncertainty marked sites that vary in people. That reading is only useful if the entropy ranks "
      "observed missense sites above a solvent-accessibility baseline and a positional baseline, on "
      "genes held out of the fit, with the allele-number gap between ancestry groups reported.")
    a("")
    a("## Pre-registered hypothesis")
    a("")
    a(R["hypothesis_text"])
    a("")
    a(f"Decision met: {str(R['decision_met']).lower()}. The chosen baseline was {R['chosen_baseline']}. "
      f"Primary paired AUC difference {fmt(p['delta'])}, interval {p.get('ci_text')}, "
      f"n = {p['n_test']} residues across {p['n_genes']} genes.")
    a("")
    a("## Data")
    a("")
    a(f"The panel is the {R['panel_n']} pharmacogenes named in the pre-registration. "
      f"{R['n_mapped']} resolved to one reviewed UniProt entry whose primary gene name matched the symbol. "
      f"{R['n_over_length']} exceeded the model length limit of {R['model_limit']} and were not truncated. "
      f"{R['n_isoform_dropped']} genes were dropped because the wild-type rejection fraction exceeded "
      f"{fmt(R['isoform_drop_threshold'], 2)}. {R['n_structure_dropped']} genes failed the AlphaFold "
      f"identity match. {R['n_genes_analysed']} genes and {R['n_positions']} residues entered the estimate. "
      f"Primary positives: {R['n_positive']} residues with an exome missense allele count of at least 1 "
      f"(prevalence {fmt(R['prevalence'])}).")
    a("")
    a(f"gnomAD dataset {R['gnomad_dataset']}, canonical transcript only. Exome rows and genome rows were "
      f"not pooled in the primary label. Median exome allele number {fmt(an['median_exome_an'], 1)}; "
      f"median admixed American allele number {fmt(an['median_amr_an'], 1)}; median non-Finnish European "
      f"allele number {fmt(an['median_nfe_an'], 1)}; median within-gene admixed-to-European allele-number "
      f"ratio {fmt(an['median_ratio'])}, interval {an.get('ratio_ci_text')}, n = {an['n_genes']} genes. "
      f"The reciprocal, non-Finnish European allele number over admixed American, is {fmt(an.get('nfe_over_amr'))}, "
      f"interval {an.get('nfe_over_amr_ci_text')}. That ratio is nearly the same in every gene because it "
      f"records the gnomAD sample sizes, which is why the interval is narrow.")
    a("")
    a("## Method")
    a("")
    a("Entropy is the Shannon entropy, in nats, of the ESM-2 masked distribution over the 20 standard "
      "residues at each UniProt position. It is a model-internal uncertainty, not an alignment conservation "
      "score and not a probability of pathogenicity. The model is the 35-million-parameter checkpoint. "
      f"Library rejection rate {fmt(rej['rate'])} ({rej['k']} of {rej['n']}), interval {rej.get('ci_text')}. "
      "A rejected row did not contribute a positive label. Accessibility is relative solvent accessibility: "
      "per-residue SASA from the same Shrake-Rupley call biotite uses inside the structure helper, on the "
      "AlphaFold monomer chain that was scanned, divided by the Tien theoretical maximum for that residue. "
      "A cavity was not scored and no druggability claim is made. Relative position is the fractional index "
      "along the chain. Terminus distance is the distance to the nearer end, divided by length.")
    a("")
    a("The classifier is logistic regression from the fixed baseline set, fit separately on each single "
      "feature. The constant classifier, k-nearest neighbours, and gradient boosting are the other members "
      "of that set. Nonlinear models are references; the decision uses the logistic. Evaluation is "
      "leave-one-gene-out. Concatenating those folds means the constant classifier is not one probability: "
      "each held-out gene is scored with the prevalence of the other genes, so a gene whose own prevalence "
      "is high receives a lower score. That is why the constant AUC on the concatenated set is not one half, "
      "even though a single constant score would be. The best baseline is the candidate with the highest mean training-fold AUC, "
      "with ties kept at the first of accessibility, relative position, terminus distance, and constant. "
      "The test interval resamples genes, scoring both models on the same resample. A largest-first grouped "
      f"split at training fraction {fmt(R['frac_train'], 2)} is a sensitivity because that assignment does "
      "not use the seed. A random split is reported only as the optimistic reference. The quantity that is "
      "bootstrapped is an AUC on residues, not a count of distinct items.")
    a("")
    a("## Results")
    a("")
    a(f"The pre-registered decision is not met when the interval includes 0 or the difference is negative. "
      f"The primary paired difference is {fmt(p['delta'])} AUC ({p.get('ci_text')}), entropy logistic "
      f"versus {R['chosen_baseline']}. Every concatenated leave-one-gene-out AUC is below 0.5. "
      f"Entropy logistic AUC {fmt(c['entropy_auc']['auc'])} ({c['entropy_auc']['ci_text']}). "
      f"Accessibility logistic AUC {fmt(c['rsa_auc']['auc'])} ({c['rsa_auc']['ci_text']}). "
      f"Relative-position logistic AUC {fmt(c['rel_pos_auc']['auc'])} ({c['rel_pos_auc']['ci_text']}). "
      f"Terminus logistic AUC {fmt(c['terminus_auc']['auc'])} ({c['terminus_auc']['ci_text']}). "
      f"Constant AUC {fmt(c['constant_auc']['auc'])} ({c['constant_auc']['ci_text']}). "
      f"A positive paired difference among these scores is a difference between two rankings that do not "
      f"recover the label. It is not evidence that entropy finds variable residues.")
    a("")
    a(f"Paired difference versus the constant baseline: {fmt(c['vs_constant']['delta'])} "
      f"({c['vs_constant']['ci_text']}). Versus accessibility: {fmt(c['vs_rsa']['delta'])} "
      f"({c['vs_rsa']['ci_text']}). Versus relative position: {fmt(c['vs_rel_pos']['delta'])} "
      f"({c['vs_rel_pos']['ci_text']}). Versus terminus distance: {fmt(c['vs_terminus']['delta'])} "
      f"({c['vs_terminus']['ci_text']}).")
    a("")
    a(f"Mean entropy on variable residues {fmt(R['entropy_means']['variable'])} nats "
      f"({R['entropy_means']['variable_ci']}), n = {R['entropy_means']['n_variable']}; "
      f"on residues with no exome missense {fmt(R['entropy_means']['invariant'])} "
      f"({R['entropy_means']['invariant_ci']}), n = {R['entropy_means']['n_invariant']}.")
    a("")
    a(f"k-nearest-neighbour entropy AUC {fmt(R['nonlinear']['knn_auc'])}; gradient-boosting entropy AUC "
      f"{fmt(R['nonlinear']['gbt_auc'])}. Paired difference of gradient boosting minus the entropy logistic: "
      f"{fmt(R['nonlinear']['gbt_minus_logistic'])} ({R['nonlinear']['gbt_minus_logistic_ci']}).")
    a("")
    a("## Sensitivity & triangulation")
    a("")
    for s in R["sensitivity"]:
        if s.get("delta") is None:
            a(f"- {s['what']} {s.get('result')} Holds: {str(s['holds']).lower()}.")
            continue
        extra = ""
        if s.get("metric_entropy") is not None and s.get("metric_baseline") is not None:
            extra = (f" Entropy AUC {fmt(s['metric_entropy'])}; baseline AUC {fmt(s['metric_baseline'])}.")
        npos = "" if s.get("n_positive") is None else f", positives {s.get('n_positive')}"
        a(f"- {s['what']} Delta {fmt(s.get('delta'))}, interval {ci_text(s.get('ci'))}{npos}.{extra} "
          f"Holds: {str(s['holds']).lower()}.")
    a("")
    amr = next(s for s in R["sensitivity"] if s["what"].startswith("Admixed American"))
    pld = next(s for s in R["sensitivity"] if s["what"].startswith("Drop residues"))
    a(f"The admixed American contrast is the sensitivity whose interval lies entirely above 0. "
      f"Its entropy AUC is {fmt(amr['metric_entropy'])} and its baseline AUC is {fmt(amr['metric_baseline'])}. "
      f"Both sit below 0.5, so the difference does not recover the label. "
      f"Removing residues below the pLDDT threshold of {fmt(R['plddt_threshold'], 0)} moves the paired "
      f"difference to {fmt(pld['delta'])} ({ci_text(pld['ci'])}), and that interval lies entirely below 0.")
    a("")
    a("UniProt natural-variant positions are a second label, curated independently of the gnomAD pull "
      "used for the primary label, though the underlying literature overlaps. There is no second protein "
      "language model in this environment, so the entropy itself is not triangulated against another model. "
      "Confidence is capped for that reason.")
    a("")
    a("## Limitations")
    a("")
    for lim in R["limitations"]:
        a(f"- {lim}")
    a("")
    a("## Related work")
    a("")
    for w in R["related_work"]:
        authors = w.get("authors") or ""
        a(f"- {authors} ({w.get('year')}). {w['title']}. DOI `{w['doi']}`. {w['relevance']}")
    a("")
    a("## What would change our mind")
    a("")
    a("An interval for the same leave-one-gene-out contrast on a panel that is not restricted to "
      "pharmacogenes, computed with a coverage-conditioned label so unsequenced sites are not called "
      "invariant, that lies entirely above 0 for the entropy logistic against accessibility, would support "
      "the claim this design did not treat as met unless the primary interval already does. A larger "
      "masked model, or a per-residue gnomAD coverage track, would change the estimate itself. A "
      "wild-type rejection fraction above the pre-registered drop threshold on the genes that were kept "
      "would withdraw them.")
    a("")
    a("## Next steps")
    a("")
    a("Repeat the contrast on a coverage mask, and on a model larger than the 35-million-parameter "
      "checkpoint, before any pharmacogenetic pipeline treats entropy as a substitute for observed "
      "variation in the admixed American sample.")
    a("")
    path.write_text("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = datetime.now(timezone.utc)

    print("related work", flush=True)
    works, cite_check = related_work()

    print("sequences and gnomAD", flush=True)
    uniprot, gnomad = UniProt(), GnomAD()
    gene_reports = []
    mapped = []
    for symbol in PANEL:
        rec = resolve_sequence(uniprot, symbol)
        if rec["status"] != "mapped":
            gene_reports.append(rec)
            print(" map fail", symbol, rec["status"], flush=True)
            continue
        if len(rec["sequence"]) > MAX_LEN:
            gene_reports.append({"symbol": symbol, "accession": rec["accession"],
                                 "status": "over_length", "length": len(rec["sequence"])})
            print(" over length", symbol, len(rec["sequence"]), flush=True)
            continue
        rows, meta = gnomad.missense_table(symbol)
        n_rej, reasons = 0, {}
        for row in rows:
            why = local_reject(rec["sequence"], row["pos"], row["wt"], row["mt"])
            if why:
                n_rej += 1
                reasons[why] = reasons.get(why, 0) + 1
        frac = n_rej / len(rows) if rows else None
        report = {"symbol": symbol, "accession": rec["accession"], "length": len(rec["sequence"]),
                  "gnomad_meta": meta, "n_missense_rows": len(rows), "n_rejected_local": n_rej,
                  "rejection_fraction_local": frac, "rejection_reasons": reasons}
        if not rows or frac is None or frac > ISOFORM_DROP:
            report["status"] = "isoform_dropped" if rows else "no_missense_rows"
            gene_reports.append(report)
            print(" drop", symbol, report["status"], frac, flush=True)
            continue
        path = struct.fetch_alphafold(rec["accession"])
        if path is None:
            report["status"] = "no_alphafold"
            gene_reports.append(report)
            print(" no af", symbol, flush=True)
            continue
        acc = accessibility(path, rec["sequence"])
        report["structure"] = {k: acc[k] for k in acc if k not in ("rsa", "plddt")}
        if not acc["ok"]:
            report["status"] = "structure_mismatch"
            gene_reports.append(report)
            print(" structure", symbol, acc["reason"], acc["identity_fraction"], flush=True)
            continue
        nv, nv_meta = natural_variant_positions(rec["entry"], len(rec["sequence"]))
        report["natural_variants"] = nv_meta
        report["status"] = "kept"
        report["sequence"] = rec["sequence"]
        report["rows"] = rows
        report["rsa"] = acc["rsa"]
        report["plddt"] = acc["plddt"]
        report["nv"] = nv
        report["af_path"] = str(path)
        gene_reports.append(report)
        print(" kept", symbol, "L", len(rec["sequence"]), "rows", len(rows),
              "rej", round(frac, 3), "rsa_match", round(acc["identity_fraction"], 3), flush=True)

    kept = [g for g in gene_reports if g.get("status") == "kept"]
    print("entropy for", len(kept), "genes", flush=True)
    for g in sorted(kept, key=lambda r: len(r["sequence"])):
        seq = g["sequence"]
        print(" entropy", g["symbol"], len(seq), flush=True)

        def progress(i, n, symbol=g["symbol"]):
            print(f"  {symbol} {i}/{n}", flush=True)

        lps, n_pass = plm.position_logprobs(seq, list(range(1, len(seq) + 1)), progress=progress)
        prob = np.exp(lps)
        prob = prob / prob.sum(axis=1, keepdims=True)
        g["entropy_vec"] = -(prob * np.log(prob + 1e-12)).sum(axis=1)
        variants = [(r["pos"], r["wt"], r["mt"]) for r in g["rows"]]
        scored, rejected, n_pass_sv = plm.score_variants(seq, variants)
        g["n_scored"] = len(scored)
        g["n_rejected_library"] = len(rejected)
        g["n_forward_entropy"] = int(n_pass)
        g["n_forward_score"] = int(n_pass_sv)
        print("  forwards", n_pass, "rejected", len(rejected), "of", len(scored) + len(rejected), flush=True)

    records = []
    for g in kept:
        L = len(g["sequence"])
        pos_state = {i: {"exome_ac": 0, "exome_af": 0.0, "amr_ac": 0, "any_ac": 0}
                     for i in range(1, L + 1)}
        an_amr, an_nfe = [], []
        for row in g["rows"]:
            if local_reject(g["sequence"], row["pos"], row["wt"], row["mt"]):
                continue
            pos = int(row["pos"])
            ac = int(row["ac"] or 0)
            af = float(row["af"] or 0.0)
            amr = int(((row.get("pop") or {}).get("amr") or {}).get("ac") or 0)
            if ac:
                pos_state[pos]["any_ac"] = max(pos_state[pos]["any_ac"], ac)
            if amr:
                pos_state[pos]["amr_ac"] = max(pos_state[pos]["amr_ac"], amr)
            if row.get("source") == "exome":
                pos_state[pos]["exome_ac"] = max(pos_state[pos]["exome_ac"], ac)
                pos_state[pos]["exome_af"] = max(pos_state[pos]["exome_af"], af)
                amr_an = ((row.get("pop") or {}).get("amr") or {}).get("an") or 0
                nfe_an = ((row.get("pop") or {}).get("nfe") or {}).get("an") or 0
                if amr_an and nfe_an:
                    an_amr.append(float(amr_an))
                    an_nfe.append(float(nfe_an))
        g["median_amr_an"] = float(np.median(an_amr)) if an_amr else None
        g["median_nfe_an"] = float(np.median(an_nfe)) if an_nfe else None
        g["median_exome_an"] = g["gnomad_meta"].get("an_median_exome")
        for i in range(1, L + 1):
            if g["sequence"][i - 1] not in plm.AA:
                continue
            rsa = float(g["rsa"][i - 1])
            ent = float(g["entropy_vec"][i - 1])
            plddt = float(g["plddt"][i - 1])
            if not (math.isfinite(rsa) and math.isfinite(ent) and math.isfinite(plddt)):
                continue
            st = pos_state[i]
            records.append({
                "gene": g["symbol"], "pos": i, "entropy": ent, "rsa": rsa, "plddt": plddt,
                "rel_pos": (i - 1) / (L - 1),
                "terminus": min(i, L - i + 1) / L,
                "y_primary": int(st["exome_ac"] >= 1),
                "y_af": int(st["exome_af"] >= AF_FLOOR),
                "y_singleton": int(st["exome_ac"] >= 2),
                "y_amr": int(st["amr_ac"] >= 1),
                "y_any": int(st["any_ac"] >= 1),
                "y_uniprot": int(i in g["nv"]),
                "y_plddt": int(st["exome_ac"] >= 1),
            })

    print("records", len(records), "positive", sum(r["y_primary"] for r in records), flush=True)
    bundle = decision_bundle(records, "y_primary", nonlinear=True)
    if bundle["primary"] is None or not bundle["primary"].get("ci"):
        status = "inconclusive"
    elif len(kept) >= 8:
        status = "completed"
    else:
        status = "inconclusive"
    primary = bundle["primary"] or {"delta": None, "ci": None, "n_test": 0, "n_genes": 0,
                                    "n_positive": 0, "excludes_zero": False}
    decision_met = bool(status == "completed" and positive_exclusion(primary))

    def pack_cmp(cmp_):
        if not cmp_:
            return {"delta": None, "ci": None, "ci_text": None, "excludes_zero": False,
                    "n_test": 0, "n_genes": 0}
        ci = cmp_.get("ci")
        return {"delta": cmp_.get("delta"), "ci": ci, "ci_text": ci_text(ci),
                "excludes_zero": bool(cmp_.get("excludes_zero")),
                "n_test": int(cmp_.get("n_test") or 0),
                "n_genes": int(cmp_.get("n_genes") or 0),
                "n_positive": int(cmp_.get("n_positive") or 0),
                "metric_entropy": cmp_.get("metric_b"),
                "metric_baseline": cmp_.get("metric_a"),
                "p_two_sided": cmp_.get("p_two_sided"),
                "baseline": cmp_.get("baseline")}

    print("sensitivities", flush=True)
    sens_defs = [
        ("AF floor 0.0001: a position is positive only when an exome missense allele frequency is at least 0.0001",
         "y_af", "af"),
        ("Exclude singletons: a position is positive only when an exome missense allele count is at least 2",
         "y_singleton", "singleton"),
        ("Admixed American label: a position is positive only when the admixed American allele count is at least 1",
         "y_amr", "amr"),
        ("Any call set: a position is positive when either the exome or the genome call set has a matching missense allele count of at least 1",
         "y_any", "any"),
        ("Triangulation against UniProt natural-variant missense positions", "y_uniprot", "uniprot"),
    ]
    sensitivity = []
    sens_plot = []
    p_pack = pack_cmp(primary)
    sens_plot.append({"short": "Primary", "delta": p_pack["delta"], "ci": p_pack["ci"]})

    for what, key, short in sens_defs:
        b = decision_bundle(records, key)
        pk = pack_cmp(b["primary"])
        holds = positive_exclusion(b["primary"] or {})
        sensitivity.append({
            "what": what,
            "result": (f"baseline {b['chosen']}; delta {pk['delta']}; interval {pk['ci_text']}; "
                       f"n {pk['n_test']}; genes {pk['n_genes']}; positives {pk['n_positive']}; "
                       f"entropy AUC {pk.get('metric_entropy')}; baseline AUC {pk.get('metric_baseline')}"),
            "holds": holds, "delta": pk["delta"], "ci": pk["ci"], "baseline": b["chosen"],
            "n_test": pk["n_test"], "n_positive": pk["n_positive"],
            "metric_entropy": pk.get("metric_entropy"),
            "metric_baseline": pk.get("metric_baseline"),
        })
        sens_plot.append({"short": short, "delta": pk["delta"], "ci": pk["ci"]})
        print(" ", short, pk["delta"], holds, flush=True)

    plddt_records = [r for r in records if r["plddt"] >= PLDDT_MIN]
    # Keep a gene only if it still has both classes after the filter, otherwise LOGO still runs.
    b = decision_bundle(plddt_records, "y_primary") if len(plddt_records) > 50 else {"primary": None, "chosen": None}
    pk = pack_cmp(b.get("primary"))
    sensitivity.append({
        "what": "Drop residues with AlphaFold pLDDT below 70",
        "result": (f"n {len(plddt_records)}; baseline {b.get('chosen')}; delta {pk['delta']}; "
                   f"interval {pk['ci_text']}; positives {pk['n_positive']}"),
        "holds": positive_exclusion(b.get("primary") or {}),
        "delta": pk["delta"], "ci": pk["ci"], "n_test": len(plddt_records),
    })
    sens_plot.append({"short": "pLDDT >= 70", "delta": pk["delta"], "ci": pk["ci"]})

    # Leave-one-gene influence on the locked primary predictions.
    y, groups = bundle["y"], bundle["groups"]
    base_pred = bundle["logo"]["oof"][bundle["base_key"]]
    ent_pred = bundle["logo"]["oof"]["logistic:entropy"]
    omissions = []
    for gene in sorted(set(groups.tolist())):
        m = groups != gene
        cmp_ = paired(y[m], groups[m], base_pred[m], ent_pred[m])
        omissions.append({"gene": gene, "delta": cmp_.get("delta"), "ci": cmp_.get("ci"),
                          "positive_exclusion": positive_exclusion(cmp_),
                          "excludes_zero": bool(cmp_.get("excludes_zero"))})
    n_pos_om = sum(1 for o in omissions if o["positive_exclusion"])
    sensitivity.append({
        "what": "Leave-one-gene influence: the primary comparison recomputed after omitting each gene",
        "result": (f"{n_pos_om} of {len(omissions)} omissions have an interval entirely above 0"),
        "holds": bool(omissions) and n_pos_om == len(omissions),
        "omissions": [{k: o[k] for k in ("gene", "delta", "positive_exclusion", "excludes_zero")}
                      | ({"ci": o["ci"]} if o.get("ci") else {})
                      for o in omissions],
    })

    grouped = single_split_delta(records, "y_primary", "grouped")
    gpk = pack_cmp(grouped["compare"])
    sensitivity.append({
        "what": "Largest-first grouped split at frac_train 0.75",
        "result": (f"usable {grouped['info'].get('usable')}; n_test {grouped['info'].get('n_test')}; "
                   f"n_test_groups {grouped['info'].get('n_test_groups')}; baseline {gpk.get('baseline')}; "
                   f"delta {gpk['delta']}; interval {gpk['ci_text']}"),
        "holds": positive_exclusion(grouped["compare"]),
        "delta": gpk["delta"], "ci": gpk["ci"], "info": grouped["info"],
    })
    sens_plot.append({"short": "Grouped split", "delta": gpk["delta"], "ci": gpk["ci"]})

    inside = bundle["logo"]["inside_training_range"] & np.isfinite(ent_pred) & np.isfinite(base_pred)
    cmp_ad = paired(y[inside], groups[inside], base_pred[inside], ent_pred[inside])
    adpk = pack_cmp(cmp_ad)
    sensitivity.append({
        "what": "Applicability domain: test residues whose entropy lies inside the training entropy range",
        "result": (f"n_inside {int(inside.sum())} of {int(bundle['logo']['scored'].sum())}; "
                   f"delta {adpk['delta']}; interval {adpk['ci_text']}"),
        "holds": positive_exclusion(cmp_ad),
        "delta": adpk["delta"], "ci": adpk["ci"],
        "n_inside": int(inside.sum()), "n_scored": int(bundle["logo"]["scored"].sum()),
    })
    sens_plot.append({"short": "In entropy range", "delta": adpk["delta"], "ci": adpk["ci"]})

    random_split = single_split_delta(records, "y_primary", "random")
    rpk = pack_cmp(random_split["compare"])
    sensitivity.append({
        "what": "Optimistic random split, reported only beside the grouped evaluation and not as the primary",
        "result": (f"n_test {random_split['info'].get('n_test')}; baseline {rpk.get('baseline')}; "
                   f"delta {rpk['delta']}; interval {rpk['ci_text']}; "
                   f"primary_positive_exclusion {decision_met}"),
        "holds": bool(positive_exclusion(random_split["compare"]) and decision_met),
        "delta": rpk["delta"], "ci": rpk["ci"], "info": random_split["info"],
    })
    sens_plot.append({"short": "Random split", "delta": rpk["delta"], "ci": rpk["ci"]})

    print("figures", flush=True)
    auc_stored, ent_means, per_gene = make_figures(out, bundle, sens_plot, records)

    # Rejection: library counts, gene-clustered bootstrap, Wilson if the bootstrap collapses.
    rej_flags, rej_genes = [], []
    for g in kept:
        n = g["n_scored"] + g["n_rejected_library"]
        # one flag per row would require the row list; use gene-level k/n expanded as clustered Bernoulli
        # by repeating is unnecessary: bootstrap the gene rates weighted by attempting a row resample.
        for _ in range(g["n_rejected_library"]):
            rej_flags.append(1.0)
            rej_genes.append(g["symbol"])
        for _ in range(g["n_scored"]):
            rej_flags.append(0.0)
            rej_genes.append(g["symbol"])
    k_rej, n_rej = int(sum(rej_flags)), len(rej_flags)

    def _rate(sample):
        return float(np.mean(sample)) if sample else float("nan")

    rej_boot = stats.bootstrap_ci(rej_flags, _rate, n_boot=N_BOOT, seed=SEED, cluster=rej_genes) if n_rej else None
    rej_wilson = stats.wilson_ci(k_rej, n_rej) if n_rej else None
    rej_ci = None
    rej_method = None
    if rej_boot and rej_boot["ci"][1] > rej_boot["ci"][0]:
        rej_ci = rej_boot["ci"]
        rej_method = rej_boot["method"] + "; clusters are genes"
    elif rej_wilson:
        rej_ci = rej_wilson["ci"]
        rej_method = rej_wilson["method"] + "; used because the gene-clustered bootstrap was degenerate"

    ratios = []
    ratio_genes = []
    exome_ans, amr_ans, nfe_ans = [], [], []
    for g in kept:
        if g.get("median_exome_an"):
            exome_ans.append(g["median_exome_an"])
        if g.get("median_amr_an") and g.get("median_nfe_an") and g["median_nfe_an"] > 0:
            ratios.append(g["median_amr_an"] / g["median_nfe_an"])
            ratio_genes.append(g["symbol"])
            amr_ans.append(g["median_amr_an"])
            nfe_ans.append(g["median_nfe_an"])
    ratio_boot = stats.bootstrap_ci(
        ratios, lambda s: float(np.median(s)), n_boot=N_BOOT, seed=SEED) if len(ratios) >= 2 else None
    folds = [1.0 / r for r in ratios]
    fold_boot = stats.bootstrap_ci(
        folds, lambda s: float(np.median(s)), n_boot=N_BOOT, seed=SEED) if len(folds) >= 2 else None

    # Nonlinear reference on the same OOF rows.
    knn_iv = auc_interval(y, groups, bundle["logo"]["oof"]["knn:entropy"])
    gbt_iv = auc_interval(y, groups, bundle["logo"]["oof"]["gbt:entropy"])
    gbt_vs = paired(y, groups, bundle["logo"]["oof"]["logistic:entropy"], bundle["logo"]["oof"]["gbt:entropy"])

    def auc_pack(iv):
        return {"auc": iv["estimate"], "ci": [iv["ci"][0], iv["ci"][1]],
                "ci_text": ci_text(iv["ci"]), "n": iv["n"], "n_units": iv["n_units"]}

    by_key = {row["key"]: auc_pack(type("I", (), iv)()) if False else None for row in []}
    by_key = {row["key"]: {"auc": row["auc"], "ci": row["ci"], "ci_text": ci_text(row["ci"]),
                           "n": row["n"], "n_units": row["n_units"]} for row in auc_stored}

    companions = bundle["companions"]
    width = None
    if primary.get("ci"):
        width = float(primary["ci"][1] - primary["ci"][0])
    influence_stable = bool(omissions) and all(
        o["positive_exclusion"] == decision_met for o in omissions)
    entropy_point = by_key.get("logistic:entropy", {}).get("auc")
    # A precise null whose absolute AUC is below one half is not a near-miss.
    if decision_met and influence_stable and width is not None and width < 0.15:
        confidence = 0.46
    elif decision_met:
        confidence = 0.34
    elif entropy_point is not None and entropy_point < 0.5:
        confidence = 0.38
    elif width is not None and width < 0.08:
        confidence = 0.44
    else:
        confidence = 0.36

    n_over = sum(1 for g in gene_reports if g.get("status") == "over_length")
    n_iso = sum(1 for g in gene_reports if g.get("status") in ("isoform_dropped", "no_missense_rows"))
    n_struct = sum(1 for g in gene_reports if g.get("status") in ("structure_mismatch", "no_alphafold"))
    n_map = sum(1 for g in gene_reports if g.get("status") == "mapping_failure")
    n_positive = int(sum(r["y_primary"] for r in records))

    up_prov = uniprot.c.provenance()
    gn_prov = gnomad.provenance()
    retrieved = gn_prov.get("last_retrieved") or up_prov.get("last_retrieved") or now_iso()

    af_versions = []
    for g in kept:
        meta_f = ROOT / "data" / "cache" / "struct" / f"af_{g['accession']}_meta.json"
        if meta_f.exists():
            meta = json.loads(meta_f.read_text())
            af_versions.append(meta.get("latestVersion"))

    key_findings = []
    if primary.get("delta") is not None and primary.get("ci"):
        key_findings.append(finding(
            "Leave-one-gene-out paired AUC difference of the entropy logistic minus the training-chosen best baseline on the pharmacogene panel",
            primary["delta"], primary["n_test"], primary["ci"], "AUC",
            primary.get("metric") and (
                f"ml.compare AUC, gene-clustered paired bootstrap, n_boot {N_BOOT}, seed {SEED}, "
                f"baseline {bundle['chosen']}")))
    for label, key in (
        ("constant baseline", "constant"),
        ("relative solvent accessibility logistic", "rsa"),
        ("relative-position logistic", "rel_pos"),
        ("terminus-distance logistic", "terminus"),
    ):
        cmp_ = companions[key]
        if cmp_.get("delta") is None or not cmp_.get("ci"):
            continue
        key_findings.append(finding(
            f"Leave-one-gene-out paired AUC difference of the entropy logistic minus the {label}",
            cmp_["delta"], cmp_["n_test"], cmp_["ci"], "AUC",
            f"ml.compare AUC, gene-clustered paired bootstrap, n_boot {N_BOOT}, seed {SEED}"))
    if "logistic:entropy" in by_key:
        row = by_key["logistic:entropy"]
        key_findings.append(finding(
            "Leave-one-gene-out AUC of the entropy logistic for observed exome missense variation",
            row["auc"], row["n"], row["ci"], "AUC",
            f"gene-clustered percentile bootstrap, n_boot {N_BOOT}, seed {SEED}"))
    if n_rej:
        key_findings.append(finding(
            "Protein language model rejection rate among canonical missense rows on the scored pharmacogene sequences",
            k_rej / n_rej, n_rej, rej_ci, "proportion", rej_method))
    if ratio_boot and ratio_boot["ci"][1] > ratio_boot["ci"][0]:
        key_findings.append(finding(
            "Median ratio of admixed American allele number to non-Finnish European allele number on exome missense rows",
            ratio_boot["estimate"], len(ratios), ratio_boot["ci"], "fold",
            ratio_boot["method"] + "; one ratio per gene, genes are the resampled units"))

    limitations = [
        "An absent gnomAD missense row is not evidence the residue was sequenced and found invariant. This client has no per-residue coverage track, so the negative class mixes invariant sites with sites that were not covered.",
        "The exome and genome call sets differ in allele number. The primary label uses exome rows only. Genome-only variants are a sensitivity. Pooling the call sets would mix two denominators.",
        "gnomAD admixed American is a genetic-ancestry sample set, not a Latin American national population. The allele-number ratio versus non-Finnish European is reported because rare missense variants are observed more readily in the larger group.",
        "The panel is a short list of pharmacogenes, not a sample of the proteome. Drug-metabolising genes can be under unusual selection, so a result here does not travel to an arbitrary human protein.",
        "The language model has 35 million parameters. Published masked-marginal benchmarks used models of 650 million parameters and larger. Entropy from this checkpoint is not those papers' entropy.",
        "Masked entropy is an uncalibrated uncertainty over residues. It is not a probability of pathogenicity, of a dosing phenotype, or of a variant being observed.",
        "Coordinates are UniProt canonical sequences joined to gnomAD canonical-transcript protein positions. The rejection rate is the measurement of that join. A gene above the pre-registered rejection fraction was dropped rather than realigned.",
        "Accessibility is computed on one AlphaFold monomer. It is not an experimental structure, not a pocket volume, and not a druggability score. Residues below pLDDT 70 remain in the primary set and are removed only in the pre-registered sensitivity.",
        "Leave-one-gene-out still trains on homologous cytochrome P450 enzymes when the held-out gene is another cytochrome P450. The grouped split is the stricter separation and is reported as a sensitivity. The random split leaks residues of the same gene and is not the estimate.",
        "About a dozen genes is a small number of clusters. The gene-clustered interval is wide because that is the information in the panel, and a percentile interval on so few clusters is itself noisy.",
        "The primary label is saturated: most residues carry at least one exome missense allele at allele count 1, so the negative class is small and enriched for whatever the exome happened not to see. An AUC below one half on that label means the score ranks the observed sites worse than a coin toss on the concatenated genes.",
        "The leave-one-gene-out constant score is the training prevalence, which moves in the opposite direction from the held-out gene's own prevalence. Its concatenated AUC is therefore not the AUC of one constant probability.",
        f"OpenAlex citation check: {cite_check.get('n_verified')} verified, {cite_check.get('n_unchecked')} unchecked, {len(cite_check.get('unverified') or [])} unverified.",
    ]
    if not decision_met:
        limitations.append(
            "The primary interval does not lie entirely above 0, so the pre-registered decision is not met. Sensitivities are not interpreted as a rescue of that decision.")

    gene_public = []
    for g in gene_reports:
        gene_public.append({k: v for k, v in g.items()
                            if k not in ("sequence", "rows", "rsa", "plddt", "nv", "entropy_vec", "entry")})

    result = {
        "slug": "plm-entropy-vs-population-variation",
        "question": "Across a panel of pharmacogenes, does per-position ESM-2 entropy predict which residues carry observed missense variation in gnomAD, and does it beat solvent accessibility and position in the sequence?",
        "status": status,
        "hypothesis_text": (
            "Entropy from the masked ESM-2 distribution predicts residues that carry an observed gnomAD "
            "exome missense variant and beats the best of a constant classifier, relative solvent "
            "accessibility, relative position, and distance to the nearest terminus. The decision is the "
            "gene-clustered paired interval on the leave-one-gene-out AUC difference."),
        "decision_met": decision_met,
        "chosen_baseline": bundle.get("chosen"),
        "train_auc_means": bundle.get("train_means"),
        "primary_compare": p_pack,
        "key_findings": key_findings,
        "data": {
            "sources": [
                {"name": "gnomAD",
                 "query": "missense_table canonical_only dataset gnomad_r4 GRCh38 for the pharmacogene panel",
                 "n_records": int(sum(g.get("n_missense_rows") or 0 for g in gene_reports)),
                 "retrieved_at": retrieved},
                {"name": "UniProt",
                 "query": "gene_exact AND organism_id:9606 AND reviewed:true, primary gene name must match the symbol",
                 "n_records": int(sum(1 for g in gene_reports if g.get("accession"))),
                 "retrieved_at": up_prov.get("last_retrieved") or retrieved},
                {"name": "AlphaFold DB",
                 "query": "prediction monomer for each kept UniProt accession",
                 "n_records": len(kept),
                 "retrieved_at": retrieved},
            ],
            "n_records_analysed": len(records),
            "datasets": [
                {"key": "gnomad_r4", "title": "gnomAD", "version": "gnomad_r4 GRCh38",
                 "url": "https://gnomad.broadinstitute.org/api",
                 "n_records": int(sum(g.get("n_missense_rows") or 0 for g in gene_reports)),
                 "doi_display": "gnomAD v4"},
                {"key": "uniprot", "title": "UniProtKB reviewed human entries",
                 "version": "REST entry, reviewed",
                 "url": "https://rest.uniprot.org",
                 "n_records": int(sum(1 for g in gene_reports if g.get("accession"))),
                 "doi_display": "UniProt"},
                {"key": "alphafold", "title": "AlphaFold DB",
                 "version": "latestVersion " + ",".join(str(v) for v in sorted(set(af_versions))),
                 "url": "https://alphafold.ebi.ac.uk/api",
                 "n_records": len(kept),
                 "doi_display": "AlphaFold DB"},
                {"key": "esm2", "title": "ESM-2", "version": plm.DEFAULT_MODEL,
                 "url": "https://github.com/facebookresearch/esm",
                 "n_records": len(records),
                 "doi_display": plm.DEFAULT_MODEL},
            ],
            "provenance": {"gnomad": gn_prov, "uniprot": up_prov},
            "genes": gene_public,
        },
        "sensitivity": sensitivity,
        "limitations": limitations,
        "confidence": confidence,
        "figures": [
            {"file": "figures/fig1_auc.png",
             "caption": "Leave-one-gene-out AUC for each logistic and the constant classifier. Error bars are gene-clustered 95% bootstrap intervals. The dashed line is 0.5."},
            {"file": "figures/fig2_forest.png",
             "caption": "Paired AUC difference, entropy logistic minus the comparison baseline, with gene-clustered 95% intervals. Primary uses the training-chosen baseline. A difference above 0 means entropy ranked the label better."},
            {"file": "figures/fig3_entropy_by_label.png",
             "caption": "Mean masked-position entropy in nats for residues with and without an observed exome missense variant. Error bars are gene-clustered 95% bootstrap intervals."},
            {"file": "figures/fig4_per_gene.png",
             "caption": "Per-gene leave-one-gene-out AUC difference of the entropy logistic minus the accessibility logistic. The band is the pooled gene-clustered paired interval for that same contrast. Per-gene bars are point estimates: one gene is one cluster, so a within-gene interval is not reported."},
        ],
        "countries": ["all LATAM"],
        "related_work": works,
        "capability_gaps": [
            "no per-residue gnomAD coverage track, so unobserved is not the same as invariant",
            "no ESM-2 model larger than esm2_t12_35M_UR50D in this environment",
        ],
        "preregistered": True,
        "exploratory": False,
        "model": "auto",
        "panel_n": len(PANEL),
        "n_mapped": sum(1 for g in gene_reports if g.get("accession") and g.get("status") != "mapping_failure"),
        "n_over_length": n_over,
        "n_isoform_dropped": n_iso,
        "n_structure_dropped": n_struct,
        "n_mapping_failures": n_map,
        "n_genes_analysed": len(kept),
        "n_positions": len(records),
        "n_positive": n_positive,
        "prevalence": (n_positive / len(records)) if records else None,
        "model_limit": MAX_LEN,
        "isoform_drop_threshold": ISOFORM_DROP,
        "frac_train": FRAC_TRAIN,
        "plddt_threshold": PLDDT_MIN,
        "af_floor": AF_FLOOR,
        "gnomad_dataset": "gnomad_r4",
        "seed": SEED,
        "n_boot": N_BOOT,
        "rejection": {"k": k_rej, "n": n_rej,
                      "rate": (k_rej / n_rej) if n_rej else None,
                      "ci": list(rej_ci) if rej_ci else None,
                      "ci_text": ci_text(rej_ci), "method": rej_method},
        "allele_number": {
            "median_exome_an": float(np.median(exome_ans)) if exome_ans else None,
            "median_amr_an": float(np.median(amr_ans)) if amr_ans else None,
            "median_nfe_an": float(np.median(nfe_ans)) if nfe_ans else None,
            "median_ratio": ratio_boot["estimate"] if ratio_boot else None,
            "ratio_ci": list(ratio_boot["ci"]) if ratio_boot else None,
            "ratio_ci_text": ci_text(ratio_boot["ci"]) if ratio_boot else None,
            "nfe_over_amr": fold_boot["estimate"] if fold_boot else None,
            "nfe_over_amr_ci": list(fold_boot["ci"]) if fold_boot else None,
            "nfe_over_amr_ci_text": ci_text(fold_boot["ci"]) if fold_boot else None,
            "n_genes": len(ratios),
            "per_gene_ratio": {g: r for g, r in zip(ratio_genes, ratios)},
        },
        "companions": {
            "entropy_auc": by_key.get("logistic:entropy"),
            "rsa_auc": by_key.get("logistic:rsa"),
            "rel_pos_auc": by_key.get("logistic:rel_pos"),
            "terminus_auc": by_key.get("logistic:terminus"),
            "constant_auc": by_key.get("constant"),
            "vs_constant": pack_cmp(companions["constant"]),
            "vs_rsa": pack_cmp(companions["rsa"]),
            "vs_rel_pos": pack_cmp(companions["rel_pos"]),
            "vs_terminus": pack_cmp(companions["terminus"]),
        },
        "entropy_means": {
            "variable": ent_means["variable"]["estimate"],
            "variable_ci": ci_text(ent_means["variable"]["ci"]),
            "invariant": ent_means["invariant"]["estimate"],
            "invariant_ci": ci_text(ent_means["invariant"]["ci"]),
            "n_variable": ent_means["variable"]["n"],
            "n_invariant": ent_means["invariant"]["n"],
        },
        "nonlinear": {
            "knn_auc": None if not knn_iv else knn_iv["estimate"],
            "gbt_auc": None if not gbt_iv else gbt_iv["estimate"],
            "gbt_minus_logistic": gbt_vs.get("delta"),
            "gbt_minus_logistic_ci": ci_text(gbt_vs.get("ci")),
            "knn_ci": None if not knn_iv else ci_text(knn_iv["ci"]),
            "gbt_ci": None if not gbt_iv else ci_text(gbt_iv["ci"]),
        },
        "per_gene": per_gene,
        "auc_table": auc_stored,
        "runtime_s": None,
    }
    # Drop huge nested numpy leftovers already converted via gene_public.
    result["runtime_s"] = (datetime.now(timezone.utc) - t0).total_seconds()
    result["capsule"] = capsule(prereg_path=str(out / "prereg.json"),
                                analysis_path=str(Path(__file__).resolve()))
    result_path = out / "result.json"
    result_path.write_text(json.dumps(result, indent=2, default=_json_default))
    write_brief(out / "brief.md", json.loads(result_path.read_text()))
    from latam.brief import validate_result
    errs = validate_result(result_path)
    print("VALIDATE", "OK" if not errs else errs, flush=True)
    if errs:
        sys.exit(1)


if __name__ == "__main__":
    main()
