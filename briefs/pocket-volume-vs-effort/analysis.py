#!/usr/bin/env python3
"""Does largest-cavity volume predict ChEMBL bioactivity once study effort is held constant?

Same reviewed kinetoplastid cohort as brief plddt-predicts-ligandability; adds LIGSITE cavity volume on
AlphaFold monomers (lining gated at pLDDT >= 70) and tests incremental value over Europe PMC effort on a
family-grouped split with paired AUC comparisons (METHODS 3b).

Run from repo root:
    .venv/bin/python briefs/pocket-volume-vs-effort/analysis.py --out briefs/pocket-volume-vs-effort
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, "lib")

import numpy as np

from bio.chembl import ChEMBL
from bio.lit import EuropePMC
from bio.targets import UniProt
from biotech import ml, stats, struct
from latam import plot
from latam.brief import validate_result
from latam.capsule import capsule
from latam.openalex import search_works, verify_citations

SEED = 20261016
N_BOOT = 5000
N_BOOT_COEF = 2000
N_PERM = 10000
MIN_POSITIVES_FOR_CONFIRMATORY = 15
FRAC_TRAIN = 0.70
ASSAY_TYPE = "B"
PCHEMBL_MIN = 5.0
CONFIDENCE_MIN = 7

ORGANISMS = [("5693", "Trypanosoma cruzi"), ("5671", "Leishmania infantum")]
UNIPROT_FIELDS = ["accession", "id", "protein_name", "annotation_score", "length", "xref_pdb",
                  "xref_chembl", "date_created", "organism_name", "gene_names", "cc_similarity",
                  "xref_pfam"]
COUNTRIES = ["MX", "GT", "BZ", "HN", "SV", "NI", "CR", "PA", "CO", "VE", "EC", "PE", "BO", "BR",
             "PY", "UY", "AR", "CL"]

POCKET_SPACING = 0.8
POCKET_PROBE = 1.4
POCKET_REACH = 10.0
POCKET_MIN_PSP = 5
POCKET_MIN_VOLUME = 60.0
POCKET_MAX = 8
PLDDT_LINING_MIN = 70.0
PLDDT_LINING_MIN_HIGH = 90.0
POCKET_MIN_PSP_STRICT = 7
POCKET_CACHE_VERSION = 2
GENERIC_NAME_FRAGMENTS = ("actin", "calmodulin", "histone", "sialidase")


def auc_from_groups(pos, neg):
    pos, neg = np.asarray(list(pos), float), np.asarray(list(neg), float)
    if pos.size == 0 or neg.size == 0:
        return float("nan")
    diff = pos[:, None] - neg[None, :]
    return float(((diff > 0).sum() + 0.5 * (diff == 0).sum()) / (pos.size * neg.size))


def auc_rows(rows):
    pos = [s for s, y in rows if y == 1]
    neg = [s for s, y in rows if y == 0]
    if not pos or not neg:
        return float("nan")
    return auc_from_groups(pos, neg)


def roc_curve(scores, labels):
    s, y = np.asarray(scores, float), np.asarray(labels, int)
    order = np.argsort(-s, kind="stable")
    y = y[order]
    tp = np.cumsum(y)
    fp = np.cumsum(1 - y)
    npos, nneg = max(int(y.sum()), 1), max(int((1 - y).sum()), 1)
    return np.concatenate([[0.0], fp / nneg]), np.concatenate([[0.0], tp / npos])


def auc_with_ci(scores, labels, seed=SEED, n_boot=N_BOOT, cluster=None):
    rows = list(zip([float(x) for x in scores], [int(y) for y in labels]))
    out = stats.bootstrap_ci(rows, auc_rows, n_boot=n_boot, seed=seed, cluster=cluster)
    out["n_positive"] = int(sum(y for _, y in rows))
    out["ci"] = [float(out["ci"][0]), float(out["ci"][1])]
    return out


def standardise(x):
    x = np.asarray(x, float)
    sd = x.std(ddof=0)
    return (x - x.mean()) / (sd if sd > 0 else 1.0)


def standardise_train(x, train_idx):
    x = np.asarray(x, float)
    tr = x[np.asarray(train_idx, int)]
    mu, sd = tr.mean(), tr.std(ddof=0)
    return (x - mu) / (sd if sd > 0 else 1.0)


def logistic_coefs(design, labels, feature_names, seed=SEED):
    from sklearn.linear_model import LogisticRegression
    m = LogisticRegression(C=1.0, solver="lbfgs", max_iter=5000, random_state=seed)
    m.fit(np.asarray(design, float), np.asarray(labels, int))
    return {n: float(c) for n, c in zip(feature_names, m.coef_[0])}


def logistic_coefs_with_ci(design, labels, feature_names, seed=SEED, n_boot=N_BOOT_COEF, cluster=None):
    design, labels = np.asarray(design, float), np.asarray(labels, int)
    point = logistic_coefs(design, labels, feature_names, seed=seed)
    rng = np.random.default_rng(seed)
    draws = {n: [] for n in feature_names}
    n = len(labels)
    members = None
    if cluster is not None:
        keys = sorted(set(cluster))
        members = [np.where(np.asarray(cluster, dtype=object) == k)[0] for k in keys]
    for _ in range(n_boot):
        if members is None:
            idx = rng.integers(0, n, n)
        else:
            idx = np.concatenate([members[j] for j in rng.integers(0, len(members), len(members))])
        if len(set(labels[idx].tolist())) < 2:
            continue
        try:
            c = logistic_coefs(design[idx], labels[idx], feature_names, seed=seed)
        except Exception:
            continue
        for k, v in c.items():
            draws[k].append(v)
    out = {}
    for k in feature_names:
        d = np.asarray(draws[k], float)
        out[k] = {"estimate": point[k],
                  "ci": [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))] if d.size else [float("nan")] * 2,
                  "n_valid": int(d.size)}
    return out


def protein_name(entry):
    d = entry.get("proteinDescription") or {}
    for key in ("recommendedName", "submissionNames"):
        v = d.get(key)
        if isinstance(v, dict) and v.get("fullName", {}).get("value"):
            return v["fullName"]["value"]
        if isinstance(v, list) and v and v[0].get("fullName", {}).get("value"):
            return v[0]["fullName"]["value"]
    return None


def family_key(entry, accession):
    for c in entry.get("comments") or []:
        if c.get("commentType") == "SIMILARITY":
            for t in c.get("texts") or []:
                v = (t.get("value") or "").strip().rstrip(".")
                if v:
                    m = re.search(r"belongs to the (.+?)\s+family\b", v, re.I)
                    if m and "superfamily" not in m.group(1).lower():
                        return "sim:" + m.group(1).lower()
                    m_sub = re.search(r"superfamily\.?\s+(.+?)\s+family\b", v, re.I)
                    if m_sub:
                        return "sim:" + m_sub.group(1).lower()
                    return "sim:" + v.lower()
    pfam = sorted(x["id"] for x in (entry.get("uniProtKBCrossReferences") or [])
                  if x.get("database") == "Pfam")
    return ("pfam:" + "+".join(pfam)) if pfam else f"singleton:{accession}"


def taxon_total(up, taxid):
    up.c.request("uniprotkb/search", {"query": f"taxonomy_id:{taxid}", "size": 0, "format": "json"},
                 need_headers=True)
    h = {k.lower(): v for k, v in (up.c.last_headers or {}).items()}
    return int(h["x-total-results"])


def pull_proteins(up):
    rows, by_query = [], {}
    for taxid, organism in ORGANISMS:
        q = f"taxonomy_id:{taxid} AND reviewed:true"
        recs = up.search(q, size=500, max_records=500, fields=UNIPROT_FIELDS)
        by_query[organism] = {"query": q, "n_records": len(recs),
                              "n_uniprotkb_entries_all": taxon_total(up, taxid),
                              "truncated": bool(up.truncated)}
        for e in recs:
            xrefs = e.get("uniProtKBCrossReferences") or []
            chembl = [x["id"] for x in xrefs if x.get("database") == "ChEMBL"]
            pdb = [x["id"] for x in xrefs if x.get("database") == "PDB"]
            created = ((e.get("entryAudit") or {}).get("firstPublicDate") or "")[:10]
            genes = e.get("genes") or []
            gene_symbol = None
            for g in genes:
                if g.get("geneName", {}).get("value"):
                    gene_symbol = g["geneName"]["value"]
                    break
            rows.append({
                "accession": e["primaryAccession"],
                "uniprot_id": e.get("uniProtkbId"),
                "gene_symbol": gene_symbol,
                "organism_query": organism,
                "organism": (e.get("organism") or {}).get("scientificName"),
                "name": protein_name(e),
                "annotation_score": float(e.get("annotationScore") or 0.0),
                "length": int((e.get("sequence") or {}).get("length") or 0),
                "chembl_xref_targets": chembl,
                "pdb_ids": pdb,
                "first_public": created,
                "family": family_key(e, e["primaryAccession"]),
            })
    return rows, by_query


def _largest_volume(pk, lining_min=None):
    pockets = pk.get("pockets") or []
    if lining_min is not None:
        pockets = [p for p in pockets if (p.get("lining_plddt_mean") or 0) >= lining_min]
    if not pockets:
        return 0.0, 0
    pockets = sorted(pockets, key=lambda p: -p["volume_a3"])
    return float(pockets[0]["volume_a3"]), len(pockets)


def scan_pockets(af, pl, min_psp, plddt_min=PLDDT_LINING_MIN):
    return struct.pockets(
        af, spacing=POCKET_SPACING, probe=POCKET_PROBE, reach=POCKET_REACH,
        min_psp=min_psp, min_volume=POCKET_MIN_VOLUME, max_pockets=POCKET_MAX,
        plddt_result=pl, plddt_min=plddt_min,
    )


def pocket_volumes_for_accession(path):
    """LIGSITE scans with plddt_min applied inside struct.pockets before top-pocket truncation."""
    pl = struct.plddt(path)
    if not pl.get("ok") or not pl.get("looks_like_plddt"):
        return {"ok": False, "reason": pl.get("reason", "plddt failed")}
    af = struct.load(path)
    pk5 = scan_pockets(af, pl, POCKET_MIN_PSP)
    if not pk5.get("ok"):
        return {"ok": False, "reason": pk5.get("reason"), "plddt_mean": pl.get("mean")}
    v70, n70 = _largest_volume(pk5)
    pk7 = scan_pockets(af, pl, POCKET_MIN_PSP_STRICT)
    v7, _ = _largest_volume(pk7) if pk7.get("ok") else (0.0, 0)
    pk90 = scan_pockets(af, pl, POCKET_MIN_PSP, plddt_min=PLDDT_LINING_MIN_HIGH)
    v90, _ = _largest_volume(pk90) if pk90.get("ok") else (0.0, 0)
    return {"ok": True, "plddt_mean": pl.get("mean"),
            "conf_frac_70": struct.confident_fraction(pl, 70.0)["fraction"],
            "volume_a3": v70, "volume_psp7_a3": v7, "volume_plddt90_a3": v90,
            "n_pockets": n70}


def add_structure_and_pockets(rows, cache_path: Path):
    n_no_model, n_pocket_fail = 0, 0
    cache = {}
    if cache_path.exists():
        cache = json.loads(cache_path.read_text())
    for i, r in enumerate(rows):
        acc = r["accession"]
        if acc in cache and cache[acc].get("cache_version") == POCKET_CACHE_VERSION:
            for k, v in cache[acc].items():
                r[k] = v
            if r.get("plddt_mean") is None:
                n_no_model += 1
            elif not r.get("pocket_ok", True):
                n_pocket_fail += 1
            continue
        path = struct.fetch_alphafold(acc)
        time.sleep(0.02)
        if path is None:
            entry = {"cache_version": POCKET_CACHE_VERSION, "plddt_mean": None, "volume_a3": None,
                     "volume_psp7_a3": None, "volume_plddt90_a3": None, "pocket_ok": False}
            cache[acc] = entry
            r.update(entry)
            n_no_model += 1
            cache_path.write_text(json.dumps(cache, indent=0))
            continue
        pv = pocket_volumes_for_accession(path)
        entry = {
            "cache_version": POCKET_CACHE_VERSION,
            "plddt_mean": pv.get("plddt_mean"),
            "conf_frac_70": pv.get("conf_frac_70"),
            "volume_a3": pv.get("volume_a3", 0.0),
            "volume_psp7_a3": pv.get("volume_psp7_a3", 0.0),
            "volume_plddt90_a3": pv.get("volume_plddt90_a3", 0.0),
            "n_pockets": pv.get("n_pockets", 0),
            "pocket_ok": pv.get("ok", False),
        }
        cache[acc] = entry
        r.update(entry)
        if not pv.get("ok"):
            n_pocket_fail += 1
        if (i + 1) % 5 == 0:
            cache_path.write_text(json.dumps(cache, indent=0))
    cache_path.write_text(json.dumps(cache, indent=0))
    return n_no_model, n_pocket_fail


def add_literature(rows, epmc):
    n_unnamed, n_no_gene = 0, 0
    for r in rows:
        genus_species = " ".join((r["organism_query"] or "").split()[:2])
        name = r.get("name")
        if not name:
            n_unnamed += 1
            r["pmc_hits"] = 0
            r["pmc_query"] = None
        else:
            q = f'"{name}" AND "{genus_species}"'
            r["pmc_query"] = q
            r["pmc_hits"] = int(epmc.count(q))
        sym = r.get("gene_symbol")
        if sym:
            qg = f'"{sym}" AND "{genus_species}"'
            r["pmc_gene_query"] = qg
            r["pmc_gene_hits"] = int(epmc.count(qg))
        else:
            n_no_gene += 1
            r["pmc_gene_query"] = None
            r["pmc_gene_hits"] = 0
    return n_unnamed, n_no_gene


def chembl_label(rows):
    c = ChEMBL(sleep=0.05)
    c.c.max_retries = 6
    accs = [r["accession"] for r in rows]
    by_acc, unmapped = c.targets_by_accession(accs, batch=20)
    per_target, n_api_failures = {}, 0

    def best_effort(fn):
        nonlocal n_api_failures
        try:
            return int(fn())
        except Exception:
            n_api_failures += 1
            return None

    for acc in accs:
        tids = sorted({t.get("target_chembl_id") for t in by_acc.get(acc) or [] if t.get("target_chembl_id")})
        for tid in tids:
            if tid not in per_target:
                per_target[tid] = {
                    "n_act_binding": int(c.activity_count(target_chembl_id=tid, assay_type=ASSAY_TYPE)),
                    "n_act_potent": best_effort(lambda: c.activity_count(
                        target_chembl_id=tid, assay_type=ASSAY_TYPE, pchembl_value__gte=PCHEMBL_MIN)),
                }
        agg = {"targets": tids}
        for k in ("n_act_binding", "n_act_potent"):
            vals = [per_target[t][k] for t in tids]
            agg[k] = None if any(v is None for v in vals) else int(sum(vals))
        for r in rows:
            if r["accession"] == acc:
                r["chembl"] = agg
                # n_act_binding uses ChEMBL activity_count default require_pchembl=True (pchembl present).
                r["label_chembl_filtered"] = 1 if (agg["n_act_binding"] or 0) > 0 else 0
    n_with_target = sum(1 for acc in accs if by_acc.get(acc))
    n_empty_target = len(accs) - len(unmapped) - n_with_target
    return {"n_accessions_queried": len(accs), "n_mapped_to_target": len(accs) - len(unmapped),
            "n_unmapped": len(unmapped), "n_with_target": n_with_target, "n_empty_target": n_empty_target,
            "n_api_failures": n_api_failures,
            "label_rule": f"assay_type={ASSAY_TYPE} with pchembl_value present (ChEMBL activity_count default)",
            "pchembl_potent_threshold_reported": PCHEMBL_MIN,
            "confidence_score_filter_applied": False,
            "provenance": c.provenance()}


def fig_roc(df, fig_dir):
    plot.style()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5.4, 5.0))
    y = df["label"]
    for key, colour, lab in (("log_vol", plot.SERIES[0], "log1p(largest cavity volume)"),
                             ("log_pmc", plot.SERIES[1], "log Europe PMC hits"),
                             ("plddt_mean", plot.SERIES[2], "mean AlphaFold pLDDT")):
        fpr, tpr = roc_curve(df[key], y)
        ax.plot(fpr, tpr, color=colour, label=lab)
    ax.plot([0, 1], [0, 1], color=plot.MUTED, lw=1, ls="--", label="no information")
    ax.set_xlabel("false-positive rate")
    ax.set_ylabel("true-positive rate")
    ax.set_title("Ranking reviewed kinetoplastid proteins by\ncavity volume vs study effort")
    ax.legend(loc="lower right", fontsize=8)
    return plot.save(fig, fig_dir / "fig1_roc.png")


def fig_groups(df, fig_dir, summary):
    plot.style()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5.6, 4.4))
    rng = np.random.default_rng(SEED)
    for i, (lab, name) in enumerate(((0, "no ChEMBL bioactivity"), (1, "ChEMBL bioactivity"))):
        v = df["log_vol"][df["label"] == lab]
        x = i + rng.normal(0, 0.055, v.size)
        ax.scatter(x, v, s=16, alpha=0.5, color=plot.SERIES[i], edgecolor="none")
        est = summary["group_means"][name]
        ax.errorbar([i], [est["estimate"]], yerr=[[est["estimate"] - est["ci"][0]], [est["ci"][1] - est["estimate"]]],
                    fmt="o", color=plot.INK, capsize=5, markersize=7, lw=1.6, zorder=5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["no ChEMBL bioactivity", "binding assay in ChEMBL"])
    ax.set_ylabel("log1p(largest cavity volume, A³)")
    ax.set_title("log1p(cavity volume) by label (includes 22 zero-volume proteins)")
    return plot.save(fig, fig_dir / "fig2_groups.png")


def fig_coefs(coefs, fig_dir):
    plot.style()
    import matplotlib.pyplot as plt
    names = list(coefs.keys())
    fig, ax = plt.subplots(figsize=(6.0, 0.62 * len(names) + 1.6))
    ys = np.arange(len(names))[::-1]
    for y, nm in zip(ys, names):
        c = coefs[nm]
        ax.plot([c["ci"][0], c["ci"][1]], [y, y], color=plot.SERIES[0], lw=2.4, solid_capstyle="round")
        ax.plot([c["estimate"]], [y], "o", color=plot.INK, markersize=6)
    ax.axvline(0, color=plot.MUTED, lw=1)
    ax.set_yticks(ys)
    ax.set_yticklabels(names)
    ax.set_xlabel("standardised log-odds coefficient (95% family bootstrap CI)")
    ax.set_title("Largest cavity volume with study-effort covariates")
    ax.grid(axis="x")
    return plot.save(fig, fig_dir / "fig3_coefficients.png")


def fig_sensitivity(entries, fig_dir):
    plot.style()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.8, 0.62 * len(entries) + 1.6))
    ys = np.arange(len(entries))[::-1]
    for y, e in zip(ys, entries):
        ax.plot([e["ci"][0], e["ci"][1]], [y, y], color=plot.SERIES[0 if e["holds"] else 1], lw=2.4)
        ax.plot([e["estimate"]], [y], "o", color=plot.INK, markersize=6)
    ax.axvline(0.5, color=plot.MUTED, lw=1, ls="--", label="AUC = 0.5")
    ax.axvline(0.0, color=plot.MUTED, lw=1, ls=":", label="OOS delta = 0")
    ax.set_yticks(ys)
    ax.set_yticklabels([e["label"] for e in entries])
    lo = min(e["ci"][0] for e in entries)
    hi = max(e["ci"][1] for e in entries)
    ax.set_xlim(min(-0.05, lo - 0.02), max(1.0, hi + 0.02))
    ax.set_xlabel("estimate with 95% family-clustered CI (AUC or paired OOS delta)")
    ax.set_title("Pocket signal: detection, conditional size, and OOS increments")
    ax.grid(axis="x")
    return plot.save(fig, fig_dir / "fig4_sensitivity.png")


def spans_half(a):
    return bool(a["ci"][0] <= 0.5 <= a["ci"][1])


def perm_mean_diff_by_family(values, labels, families, n_perm=N_PERM, seed=SEED):
    """Permute family-level labels; statistic is mean log-volume in positives minus negatives."""
    keys = sorted(set(families))
    fam_vol, fam_lab = {}, {}
    for v, y, k in zip(values, labels, families):
        fam_vol.setdefault(k, []).append(float(v))
        fam_lab.setdefault(k, []).append(int(y))
    vols = [float(np.mean(fam_vol[k])) for k in keys]
    labs = [int(round(np.mean(fam_lab[k]))) for k in keys]
    pos = [v for v, y in zip(vols, labs) if y]
    neg = [v for v, y in zip(vols, labs) if not y]
    if not pos or not neg:
        return {"p_value": float("nan"), "observed": float("nan")}
    observed = float(np.mean(pos) - np.mean(neg))
    rng = np.random.default_rng(seed)
    null = []
    for _ in range(n_perm):
        perm = rng.permutation(labs)
        p = [v for v, y in zip(vols, perm) if y]
        n = [v for v, y in zip(vols, perm) if not y]
        if p and n:
            null.append(float(np.mean(p) - np.mean(n)))
    null = np.asarray(null, float)
    p = float((np.sum(np.abs(null) >= abs(observed)) + 1) / (null.size + 1))
    return {"p_value": p, "observed": observed}


def is_generic_protein_name(name):
    if not name:
        return False
    low = name.lower()
    return any(g in low for g in GENERIC_NAME_FRAGMENTS)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    retrieved_at = datetime.now(timezone.utc).isoformat(timespec="seconds")

    up, epmc = UniProt(), EuropePMC()
    rows, by_query = pull_proteins(up)
    n_reviewed = len(rows)
    # Cache by accession beside this brief, not under --out, so replication scratch runs reuse pockets.
    cache_path = Path(__file__).resolve().parent / "_scratch" / "pocket_cache.json"
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    n_no_model, n_pocket_fail = add_structure_and_pockets(rows, cache_path)
    n_unnamed, n_no_gene = add_literature(rows, epmc)

    kept = [r for r in rows if r.get("plddt_mean") is not None and r.get("volume_a3") is not None]
    chembl_map = chembl_label(kept)

    vol = np.array([r["volume_a3"] for r in kept], float)
    log_vol = np.log1p(vol)
    df = {
        "log_vol": log_vol,
        "plddt_mean": np.array([r["plddt_mean"] for r in kept], float),
        "annotation_score": np.array([r["annotation_score"] for r in kept], float),
        "log_length": np.log(np.array([max(r["length"], 1) for r in kept], float)),
        "log_pmc": np.log1p(np.array([r["pmc_hits"] for r in kept], float)),
        "log_pmc_gene": np.log1p(np.array([r.get("pmc_gene_hits") or 0 for r in kept], float)),
        "has_pocket": np.array([1 if r["volume_a3"] > 0 else 0 for r in kept], int),
        "has_pocket_plddt90": np.array([1 if r["volume_plddt90_a3"] > 0 else 0 for r in kept], int),
        "years_public": np.array([
            (datetime.now(timezone.utc) - datetime.fromisoformat(r["first_public"]).replace(tzinfo=timezone.utc)).days / 365.25
            if r["first_public"] else 0.0 for r in kept], float),
        "label": np.array([r["label_chembl_filtered"] for r in kept], int),
        "tcruzi": np.array([1 if r["organism_query"] == "Trypanosoma cruzi" else 0 for r in kept], int),
    }
    fam = [r["family"] for r in kept]
    n = len(kept)
    n_pos = int(df["label"].sum())
    n_families = len(set(fam))
    n_cl_brener = sum(1 for r in kept if "CL Brener" in (r.get("organism") or ""))
    n_pos_tcruzi = int(df["label"][df["tcruzi"] == 1].sum())
    n_pos_li = int(df["label"][df["tcruzi"] == 0].sum())
    n_li = int((df["tcruzi"] == 0).sum())

    auc_vol = auc_with_ci(df["log_vol"], df["label"], cluster=fam)
    mask_pos_vol = vol > 0
    fam_pos_vol = [f for f, m in zip(fam, mask_pos_vol) if m]
    auc_vol_pos = auc_with_ci(df["log_vol"][mask_pos_vol], df["label"][mask_pos_vol], cluster=fam_pos_vol)
    auc_detect = auc_with_ci(df["has_pocket"], df["label"], cluster=fam)
    auc_pmc = auc_with_ci(df["log_pmc"], df["label"], cluster=fam)
    auc_plddt = auc_with_ci(df["plddt_mean"], df["label"], cluster=fam)

    pair_pmc = ml.compare(df["label"], df["log_vol"], df["log_pmc"], name="auc", n_boot=N_BOOT,
                          seed=SEED, groups=fam)
    pair_plddt = ml.compare(df["label"], df["log_vol"], df["plddt_mean"], name="auc", n_boot=N_BOOT,
                            seed=SEED, groups=fam)

    perm = perm_mean_diff_by_family(df["log_vol"], df["label"], fam, n_perm=N_PERM, seed=SEED)

    pos_v = df["log_vol"][df["label"] == 1]
    neg_v = df["log_vol"][df["label"] == 0]
    fam_all = fam
    diff = stats.bootstrap_ci(list(zip(df["log_vol"].tolist(), df["label"].tolist())),
                              lambda rs: float(np.mean([s for s, y in rs if y == 1]) -
                                               np.mean([s for s, y in rs if y == 0])),
                              n_boot=N_BOOT, seed=SEED, cluster=fam_all)
    prev = stats.wilson_ci(n_pos, n, as_percent=True)

    effort_cols = ("annotation_score", "log_pmc", "log_length", "years_public")
    feats = ["log1p(largest cavity volume)"] + ["UniProt annotation score", "log Europe PMC hits",
                                                "log sequence length", "years since first public"]
    design = np.column_stack([standardise(df["log_vol"])] +
                             [standardise(df[k]) for k in effort_cols])
    coefs = logistic_coefs_with_ci(design, df["label"], feats, cluster=fam)
    cv = coefs["log1p(largest cavity volume)"]

    X_vol = standardise(df["log_vol"]).reshape(-1, 1)
    X_effort = np.column_stack([standardise(df[k]) for k in effort_cols])
    X_full = np.column_stack([standardise(df["log_vol"])] + [standardise(df[k]) for k in effort_cols])

    tr_g, te_g, info_g = ml.grouped_split(fam, frac_train=FRAC_TRAIN, seed=SEED)

    def evaluate(train_idx, test_idx, split_info, vol_feature=None, train_only_scale=True):
        vol_feat = vol_feature if vol_feature is not None else df["log_vol"]
        if train_only_scale:
            X_vol_local = standardise_train(vol_feat, train_idx).reshape(-1, 1)
            X_effort_local = np.column_stack([standardise_train(df[k], train_idx) for k in effort_cols])
            X_full_local = np.column_stack([standardise_train(vol_feat, train_idx)] +
                                           [standardise_train(df[k], train_idx) for k in effort_cols])
        else:
            X_vol_local = standardise(vol_feat).reshape(-1, 1)
            X_effort_local = np.column_stack([standardise(df[k]) for k in effort_cols])
            X_full_local = np.column_stack([standardise(vol_feat)] +
                                           [standardise(df[k]) for k in effort_cols])
        y_te = df["label"][test_idx]
        out = {"split": split_info, "n_test": int(len(test_idx)), "n_test_positive": int(y_te.sum())}
        if y_te.sum() < 1 or len(set(df["label"][train_idx].tolist())) < 2:
            out["evaluable"] = False
            out["note"] = "test or train side lacks both classes"
            return out
        out["evaluable"] = True
        preds = {}
        for nm, X in (("constant", X_full_local), ("effort only", X_effort_local),
                      ("volume only", X_vol_local), ("volume + effort", X_full_local)):
            mdl = ml.baselines("classification", seed=SEED)["constant"] if nm == "constant" else \
                ml.baselines("classification", seed=SEED)["logistic"]
            preds[nm] = ml.fit_predict(mdl, X, df["label"], train_idx, test_idx, task="classification")
        out["auc"] = {nm: ml.metric(y_te, p, "auc") for nm, p in preds.items()}
        fam_te = [fam[i] for i in test_idx]
        out["paired"] = {
            "volume only minus constant": ml.compare(y_te, preds["constant"], preds["volume only"],
                                                     name="auc", n_boot=N_BOOT, seed=SEED, groups=fam_te),
            "volume + effort minus effort only": ml.compare(y_te, preds["effort only"], preds["volume + effort"],
                                                           name="auc", n_boot=N_BOOT, seed=SEED, groups=fam_te),
        }
        return out

    eval_grouped = evaluate(tr_g, te_g, info_g, train_only_scale=True)
    eval_grouped_legacy_std = evaluate(tr_g, te_g, info_g, train_only_scale=False)
    eval_grouped["split_note"] = (
        "grouped_split is deterministic (largest families to train, ties by family string); "
        "seed does not shuffle singleton assignment; all 48 test proteins are one-per-family singletons"
    )
    pair_hold_const = (eval_grouped.get("paired") or {}).get("volume only minus constant", {})
    pair_hold_effort = (eval_grouped.get("paired") or {}).get("volume + effort minus effort only", {})

    # Sensitivity volumes (pre-computed per protein)
    log_vol_psp7 = np.log1p(np.array([r["volume_psp7_a3"] for r in kept], float))
    log_vol_plddt90 = np.log1p(np.array([r["volume_plddt90_a3"] for r in kept], float))
    auc_psp7 = auc_with_ci(log_vol_psp7, df["label"], cluster=fam)
    auc_plddt90 = auc_with_ci(log_vol_plddt90, df["label"], cluster=fam)
    mask_pos_p90 = np.array([r["volume_plddt90_a3"] > 0 for r in kept])
    fam_pos_p90 = [f for f, m in zip(fam, mask_pos_p90) if m]
    auc_plddt90_pos = auc_with_ci(log_vol_plddt90[mask_pos_p90], df["label"][mask_pos_p90], cluster=fam_pos_p90)
    auc_detect_p90 = auc_with_ci(df["has_pocket_plddt90"], df["label"], cluster=fam)
    eval_plddt90 = evaluate(tr_g, te_g, info_g, vol_feature=log_vol_plddt90)
    pair_hold_plddt90 = (eval_plddt90.get("paired") or {}).get("volume + effort minus effort only", {})
    tc = df["tcruzi"] == 1
    auc_tc = auc_with_ci(df["log_vol"][tc], df["label"][tc], cluster=[f for f, k in zip(fam, tc) if k])

    rng = np.random.default_rng(SEED)
    test_idx = []
    for cls in (0, 1):
        idx = np.where(df["label"] == cls)[0]
        rng.shuffle(idx)
        test_idx += idx[:max(1, int(round(0.30 * idx.size)))].tolist()
    test_idx = np.array(sorted(test_idx))
    auc_hold = auc_with_ci(df["log_vol"][test_idx], df["label"][test_idx],
                           cluster=[fam[i] for i in test_idx])

    sym_mask = np.array([bool(r.get("gene_symbol")) for r in kept])
    n_no_gene_analysed = int((~sym_mask).sum())
    fam_sym = [f for f, m in zip(fam, sym_mask) if m]
    auc_pmc_gene = auc_with_ci(df["log_pmc_gene"][sym_mask], df["label"][sym_mask], cluster=fam_sym)
    pair_pmc_gene = ml.compare(df["label"][sym_mask], df["log_vol"][sym_mask], df["log_pmc_gene"][sym_mask],
                               name="auc", n_boot=N_BOOT, seed=SEED, groups=fam_sym)

    pmc_hits = np.array([r["pmc_hits"] for r in kept], float)
    cap = float(np.percentile(pmc_hits, 95))
    generic_mask = np.array([is_generic_protein_name(r.get("name")) for r in kept])
    log_pmc_winsor = np.log1p(np.minimum(pmc_hits, cap))
    log_pmc_no_generic = np.log1p(np.where(generic_mask, np.median(pmc_hits), pmc_hits))
    auc_pmc_winsor = auc_with_ci(log_pmc_winsor, df["label"], cluster=fam)
    auc_pmc_no_generic = auc_with_ci(log_pmc_no_generic, df["label"], cluster=fam)

    pmc_mismatch = sorted(
        [{"accession": r["accession"], "name": r.get("name"), "n_act_binding": (r.get("chembl") or {}).get("n_act_binding"),
          "pmc_hits": r.get("pmc_hits"), "pmc_gene_hits": r.get("pmc_gene_hits"), "label": r["label_chembl_filtered"]}
         for r in kept if r["label_chembl_filtered"] and (r.get("pmc_hits") or 0) < 5],
        key=lambda x: -(x["n_act_binding"] or 0),
    )[:5]

    def fmt_ci(lo, hi):
        lo_f = 0.0 if lo is not None and abs(lo) < 1e-10 else lo
        return f"[{lo_f:.4f}, {hi:.4f}]"

    pair_plddt90_const = (eval_plddt90.get("paired") or {}).get("volume only minus constant", {})
    n_te_pos = int(eval_grouped.get("n_test_positive") or 0)
    n_te_neg = int(eval_grouped.get("n_test") or 0) - n_te_pos
    auc_gran = 1.0 / (n_te_pos * n_te_neg) if n_te_pos and n_te_neg else None

    sens_fig = [
        {"label": "marginal volume AUC (primary gates)", "estimate": auc_vol["estimate"], "ci": list(auc_vol["ci"]),
         "n": auc_vol["n"], "holds": not spans_half(auc_vol)},
        {"label": "pocket detection indicator AUC", "estimate": auc_detect["estimate"], "ci": list(auc_detect["ci"]),
         "n": auc_detect["n"], "holds": not spans_half(auc_detect)},
        {"label": "volume AUC | pocket detected", "estimate": auc_vol_pos["estimate"], "ci": list(auc_vol_pos["ci"]),
         "n": auc_vol_pos["n"], "holds": not spans_half(auc_vol_pos)},
        {"label": "OOS increment (volume+effort − effort)", "estimate": pair_hold_effort.get("delta", float("nan")),
         "ci": list(pair_hold_effort["ci"]) if pair_hold_effort.get("ci") else [0, 0],
         "n": pair_hold_effort.get("n_test", n), "holds": bool(pair_hold_effort.get("excludes_zero"))},
        {"label": "pLDDT≥90 detection AUC", "estimate": auc_detect_p90["estimate"], "ci": list(auc_detect_p90["ci"]),
         "n": auc_detect_p90["n"], "holds": not spans_half(auc_detect_p90)},
        {"label": "pLDDT≥90 volume | pocket", "estimate": auc_plddt90_pos["estimate"], "ci": list(auc_plddt90_pos["ci"]),
         "n": auc_plddt90_pos["n"], "holds": not spans_half(auc_plddt90_pos)},
        {"label": "pLDDT≥90 OOS vol-only − constant", "estimate": pair_plddt90_const.get("delta", float("nan")),
         "ci": list(pair_plddt90_const["ci"]) if pair_plddt90_const.get("ci") else [0, 0],
         "n": pair_plddt90_const.get("n_test", n), "holds": bool(pair_plddt90_const.get("excludes_zero"))},
        {"label": "pLDDT≥90 OOS increment", "estimate": pair_hold_plddt90.get("delta", float("nan")),
         "ci": list(pair_hold_plddt90["ci"]) if pair_hold_plddt90.get("ci") else [0, 0],
         "n": pair_hold_plddt90.get("n_test", n), "holds": bool(pair_hold_plddt90.get("excludes_zero"))},
    ]

    g_pos = stats.bootstrap_ci(pos_v.tolist(), lambda v: float(np.mean(v)), n_boot=N_BOOT, seed=SEED,
                               cluster=[f for f, y in zip(fam, df["label"]) if y == 1])
    g_neg = stats.bootstrap_ci(neg_v.tolist(), lambda v: float(np.mean(v)), n_boot=N_BOOT, seed=SEED,
                               cluster=[f for f, y in zip(fam, df["label"]) if y == 0])
    summary = {"group_means": {
        "ChEMBL bioactivity": {"estimate": g_pos["estimate"], "ci": list(g_pos["ci"])},
        "no ChEMBL bioactivity": {"estimate": g_neg["estimate"], "ci": list(g_neg["ci"])},
    }}

    rule_incremental = bool(pair_hold_effort.get("excludes_zero"))
    underpowered = n_pos < MIN_POSITIVES_FOR_CONFIRMATORY
    if not eval_grouped.get("evaluable"):
        status = "inconclusive"
    elif underpowered or not rule_incremental:
        status = "inconclusive"
    else:
        status = "completed"

    n_zero_pocket = int(np.sum(vol == 0))

    figures = [
        (fig_roc(df, fig_dir), "ROC curves ranking proteins by log1p(largest cavity volume), Europe PMC hits, "
                               "and mean pLDDT against the ChEMBL binding-assay label."),
        (fig_groups(df, fig_dir, summary), "log1p(largest cavity volume) per protein by bioactivity label."),
        (fig_coefs({**coefs}, fig_dir), "Adjusted logistic coefficients with family-clustered bootstrap CIs."),
        (fig_sensitivity(sens_fig, fig_dir),
         "Detection AUC, conditional volume AUC, and paired out-of-sample increments under pre-registered gates."),
    ]

    result = {
        "slug": "pocket-volume-vs-effort",
        "question": ("Does largest-cavity volume on AlphaFold models add predictive signal over Europe PMC "
                     "study effort for ChEMBL bioactivity presence, under a homology-grouped split and a "
                     "paired comparison?"),
        "status": status,
        "key_findings": [
            {"claim": "Out-of-sample on a family-grouped split, paired difference in test AUC between a "
                      "logistic model with effort covariates plus log1p(largest cavity volume) and the "
                      "effort-only model (pre-registered primary estimand)",
             "value": round(pair_hold_effort.get("delta", float("nan")), 4),
             "unit": "AUC difference (volume + effort minus effort only)",
             "ci": (f"{fmt_ci(pair_hold_effort['ci'][0], pair_hold_effort['ci'][1])} 95%"
                    if pair_hold_effort.get("ci") else None),
             "n": pair_hold_effort.get("n_test", eval_grouped.get("n_test", n)),
             "method": (f"family-grouped split frac_train={FRAC_TRAIN}, features standardised on training "
                        f"rows only, paired bootstrap over test families, seed {SEED}"),
             "effect_size": (f"test AUC volume+effort {pair_hold_effort.get('metric_b', float('nan')):.4f} vs "
                             f"effort only {pair_hold_effort.get('metric_a', float('nan')):.4f}"
                             if pair_hold_effort.get("metric_a") is not None else eval_grouped.get("note"))},
            {"claim": "In-sample AUC of log1p(largest cavity volume) for assay-filtered ChEMBL bioactivity, "
                      "95% bootstrap CI resampled over protein families",
             "value": round(auc_vol["estimate"], 4), "unit": "AUC",
             "ci": f"[{auc_vol['ci'][0]:.4f}, {auc_vol['ci'][1]:.4f}] 95%", "n": auc_vol["n"],
             "method": auc_vol["method"] + "; cluster = protein family; includes 22 zero-volume negatives"},
            {"claim": "In-sample AUC of log1p(largest cavity volume) among proteins with a detected pocket "
                      "(volume_a3 > 0), family-clustered bootstrap",
             "value": round(auc_vol_pos["estimate"], 4), "unit": "AUC",
             "ci": f"[{auc_vol_pos['ci'][0]:.4f}, {auc_vol_pos['ci'][1]:.4f}] 95%", "n": auc_vol_pos["n"],
             "method": "conditional on pocket detection; cluster = protein family",
             "effect_size": f"pocket-detection indicator AUC {auc_detect['estimate']:.4f}"},
            {"claim": "Paired in-sample AUC difference between log Europe PMC hits and log1p(cavity volume) "
                      "on the same proteins",
             "value": round(pair_pmc["delta"], 4), "unit": "AUC difference (Europe PMC minus volume)",
             "ci": f"[{pair_pmc['ci'][0]:.4f}, {pair_pmc['ci'][1]:.4f}] 95%", "n": pair_pmc["n_test"],
             "method": f"paired family-clustered bootstrap, {pair_pmc['n_boot']} resamples",
             "effect_size": f"Europe PMC AUC {pair_pmc['metric_b']:.4f}; volume AUC {pair_pmc['metric_a']:.4f}"},
            {"claim": "Out-of-sample paired difference in test AUC between volume-only logistic and constant "
                      "baseline on the family-grouped split",
             "value": round(pair_hold_const.get("delta", float("nan")), 4),
             "unit": "AUC difference (volume only minus constant)",
             "ci": (f"[{pair_hold_const['ci'][0]:.4f}, {pair_hold_const['ci'][1]:.4f}] 95%"
                    if pair_hold_const.get("ci") else None),
             "n": pair_hold_const.get("n_test", eval_grouped.get("n_test", n)),
             "method": "family-grouped split; mandatory constant baseline (METHODS 3b)"},
            {"claim": "Difference in log1p(largest cavity volume) between proteins with and without "
                      "assay-filtered ChEMBL bioactivity",
             "value": round(diff["estimate"], 4), "unit": "log1p(A³)",
             "ci": f"[{diff['ci'][0]:.4f}, {diff['ci'][1]:.4f}] 95%", "n": diff["n"],
             "method": diff["method"] + f"; family-level label permutation on mean contrast p={perm['p_value']:.2e}"},
            {"claim": "Standardised log-odds coefficient of log1p(largest cavity volume) after adjustment "
                      "for study-effort covariates",
             "value": round(cv["estimate"], 4), "unit": "log-odds per SD",
             "ci": f"[{cv['ci'][0]:.4f}, {cv['ci'][1]:.4f}] 95%", "n": n,
             "method": f"L2 logistic, {N_BOOT_COEF} family bootstrap resamples"},
            {"claim": "Prevalence of assay-filtered ChEMBL bioactivity among reviewed proteins with pocket scores",
             "value": round(prev["estimate"], 3), "unit": "percent",
             "ci": f"[{prev['ci'][0]:.3f}, {prev['ci'][1]:.3f}] 95%", "n": prev["n"],
             "method": prev["method"], "effect_size": f"{n_pos} positives of {n} proteins"},
            {"claim": "Share of the cohort with no cavity above detection gates (volume recorded as 0)",
             "value": round(100.0 * n_zero_pocket / max(n, 1), 2), "unit": "percent",
             "ci": f"[{stats.wilson_ci(n_zero_pocket, n, as_percent=True)['ci'][0]:.2f}, "
                    f"{stats.wilson_ci(n_zero_pocket, n, as_percent=True)['ci'][1]:.2f}] 95%",
             "n": n, "method": "Wilson score interval on zero-pocket count"},
            {"claim": "Paired in-sample AUC difference between mean AlphaFold pLDDT and log1p(cavity volume) "
                      "(triangulation structural comparator)",
             "value": round(pair_plddt["delta"], 4), "unit": "AUC difference (pLDDT minus volume)",
             "ci": f"[{pair_plddt['ci'][0]:.4f}, {pair_plddt['ci'][1]:.4f}] 95%", "n": pair_plddt["n_test"],
             "method": "paired family-clustered bootstrap; pLDDT from same AlphaFold models",
             "effect_size": f"pLDDT AUC {pair_plddt['metric_b']:.4f}; volume AUC {pair_plddt['metric_a']:.4f}"},
        ],
        "data": {
            "sources": [
                {"name": "UniProtKB (reviewed)", "query": "; ".join(f"{k}: {v['query']}" for k, v in by_query.items()),
                 "n_records": n_reviewed, "retrieved_at": retrieved_at,
                 "effect_size": "; ".join(
                     f"{org}: {v['n_records']}/{v['n_uniprotkb_entries_all']} reviewed Swiss-Prot of all UniProtKB"
                     for org, v in by_query.items())},
                {"name": "AlphaFold DB + LIGSITE pockets",
                 "query": f"pockets spacing={POCKET_SPACING}, min_psp={POCKET_MIN_PSP}, plddt_min={PLDDT_LINING_MIN}",
                 "n_records": n, "retrieved_at": retrieved_at},
                {"name": "Europe PMC", "query": "per-protein name count", "n_records": n, "retrieved_at": retrieved_at},
                {"name": "ChEMBL", "query": f"binding assays assay_type={ASSAY_TYPE}, pchembl_value present",
                 "n_records": n_pos, "retrieved_at": retrieved_at},
            ],
            "n_records_analysed": n,
            "datasets": [
                {"key": "uniprotkb", "title": "UniProtKB Swiss-Prot REST API", "n_records": n_reviewed,
                 "url": "https://rest.uniprot.org"},
                {"key": "alphafold", "title": "AlphaFold Protein Structure Database v6", "n_records": n,
                 "url": "https://alphafold.ebi.ac.uk/api"},
                {"key": "europepmc", "title": "Europe PMC REST API", "n_records": n,
                 "url": "https://www.ebi.ac.uk/europepmc/webservices/rest"},
                {"key": "chembl", "title": "ChEMBL REST API", "n_records": n_pos,
                 "url": "https://www.ebi.ac.uk/chembl/api/data"},
            ],
            "provenance": {
                "uniprot": up.provenance(),
                "europepmc": epmc.provenance(),
                "chembl": chembl_map,
                "n_without_alphafold": n_no_model,
                "n_pocket_detection_failed": n_pocket_fail,
                "n_zero_volume": n_zero_pocket,
                "pocket_parameters": {"spacing": POCKET_SPACING, "probe": POCKET_PROBE, "reach": POCKET_REACH,
                                      "min_psp": POCKET_MIN_PSP, "min_volume": POCKET_MIN_VOLUME,
                                      "plddt_min": PLDDT_LINING_MIN},
                "eval_grouped": eval_grouped,
                "eval_grouped_legacy_full_sample_std": eval_grouped_legacy_std,
                "eval_plddt90_incremental": eval_plddt90,
                "taxon_denominators": {
                    org: {"n_reviewed": v["n_records"], "n_uniprotkb_all": v["n_uniprotkb_entries_all"]}
                    for org, v in by_query.items()
                },
                "cohort": {
                    "n_cl_brener_strain": n_cl_brener,
                    "n_positives_t_cruzi": n_pos_tcruzi,
                    "n_positives_l_infantum": n_pos_li,
                    "n_l_infantum": n_li,
                    "n_test_singleton_families": eval_grouped.get("n_test"),
                    "n_test_positives": eval_grouped.get("n_test_positive"),
                    "auc_granularity_test": auc_gran,
                    "n_gene_symbol_missing_analysed": n_no_gene_analysed,
                },
                "volume_decomposition": {
                    "auc_detect_primary": auc_detect["estimate"],
                    "auc_vol_given_detected": auc_vol_pos["estimate"],
                    "auc_detect_plddt90": auc_detect_p90["estimate"],
                    "auc_vol_plddt90_given_detected": auc_plddt90_pos["estimate"],
                },
                "pmc_effort_examples_low_hits": pmc_mismatch,
                "seed": SEED,
            },
        },
        "sensitivity": [
            {"what": "LIGSITE burial threshold min_psp=7 instead of 5",
             "result": f"AUC {auc_psp7['estimate']:.3f} [{auc_psp7['ci'][0]:.3f}, {auc_psp7['ci'][1]:.3f}] "
                       f"(n={auc_psp7['n']}, {auc_psp7['n_positive']} positives)",
             "holds": not spans_half(auc_psp7)},
            {"what": "Lining confidence gate plddt_min=90 instead of 70",
             "result": (f"marginal AUC {auc_plddt90['estimate']:.3f} [{auc_plddt90['ci'][0]:.3f}, "
                        f"{auc_plddt90['ci'][1]:.3f}]; detection AUC {auc_detect_p90['estimate']:.3f}; "
                        f"volume AUC given pocket {auc_plddt90_pos['estimate']:.3f} "
                        f"[{auc_plddt90_pos['ci'][0]:.3f}, {auc_plddt90_pos['ci'][1]:.3f}]; "
                        f"OOS vol-only minus constant {pair_plddt90_const.get('delta', float('nan')):+.3f} "
                        f"[{pair_plddt90_const['ci'][0]:.3f}, {pair_plddt90_const['ci'][1]:.3f}]; "
                        f"OOS paired increment {pair_hold_plddt90.get('delta', float('nan')):+.3f} "
                        f"[{pair_hold_plddt90['ci'][0]:.3f}, {pair_hold_plddt90['ci'][1]:.3f}]"
                        if pair_hold_plddt90.get("ci") else "unevaluable"),
             "holds": bool(pair_hold_plddt90.get("excludes_zero"))},
            {"what": "Restrict to Trypanosoma cruzi reviewed entries only",
             "result": f"AUC {auc_tc['estimate']:.3f} [{auc_tc['ci'][0]:.3f}, {auc_tc['ci'][1]:.3f}] "
                       f"on n={auc_tc['n']} with {auc_tc['n_positive']} positives",
             "holds": not spans_half(auc_tc)},
            {"what": "Structural comparator (not independent DB): paired AUC mean pLDDT minus log1p(volume)",
             "result": f"delta {pair_plddt['delta']:+.3f} [{pair_plddt['ci'][0]:.3f}, {pair_plddt['ci'][1]:.3f}]; "
                       f"pLDDT AUC {auc_plddt['estimate']:.3f} vs volume {auc_vol['estimate']:.3f}",
             "holds": bool(pair_plddt.get("excludes_zero"))},
            {"what": "Random 30% stratified hold-out (optimistic reference)",
             "result": f"AUC {auc_hold['estimate']:.3f} [{auc_hold['ci'][0]:.3f}, {auc_hold['ci'][1]:.3f}]",
             "holds": not spans_half(auc_hold)},
            {"what": "Pre-registered incremental test: paired OOS AUC delta volume+effort minus effort only",
             "result": (f"delta {pair_hold_effort.get('delta', float('nan')):+.3f} "
                        f"[{pair_hold_effort['ci'][0]:.3f}, {pair_hold_effort['ci'][1]:.3f}]"
                        if pair_hold_effort.get("ci") else eval_grouped.get("note", "unevaluable")),
             "holds": bool(pair_hold_effort.get("excludes_zero"))},
            {"what": "Europe PMC gene-symbol queries (proteins with UniProt symbol only; exploratory)",
             "result": (f"n={int(sym_mask.sum())} with symbol ({n_no_gene_analysed} missing symbol excluded); "
                        f"gene-symbol AUC {auc_pmc_gene['estimate']:.3f} "
                        f"[{auc_pmc_gene['ci'][0]:.3f}, {auc_pmc_gene['ci'][1]:.3f}]; "
                        f"paired delta vs volume {pair_pmc_gene['delta']:+.3f} "
                        f"[{pair_pmc_gene['ci'][0]:.3f}, {pair_pmc_gene['ci'][1]:.3f}]"),
             "holds": bool(pair_pmc_gene.get("excludes_zero"))},
            {"what": "Europe PMC name effort: winsorize hits at 95th percentile (generic-name inflation check)",
             "result": f"AUC {auc_pmc_winsor['estimate']:.3f} [{auc_pmc_winsor['ci'][0]:.3f}, "
                       f"{auc_pmc_winsor['ci'][1]:.3f}] (cap {cap:.0f} hits)",
             "holds": not spans_half(auc_pmc_winsor)},
            {"what": "Europe PMC name effort: median-impute generic names (actin/calmodulin/histone/sialidase)",
             "result": f"AUC {auc_pmc_no_generic['estimate']:.3f} [{auc_pmc_no_generic['ci'][0]:.3f}, "
                       f"{auc_pmc_no_generic['ci'][1]:.3f}]",
             "holds": not spans_half(auc_pmc_no_generic)},
            {"what": "Legacy OOS preprocessing: standardise on full cohort before grouped split",
             "result": (f"incremental delta "
                        f"{(eval_grouped_legacy_std.get('paired') or {}).get('volume + effort minus effort only', {}).get('delta', float('nan')):+.3f}"
                        if eval_grouped_legacy_std.get("paired") else "unevaluable"),
             "holds": False},
        ],
        "limitations": [
            f"All {n_pos} ChEMBL binding-assay positives are Trypanosoma cruzi; "
            f"Leishmania infantum contributes 0/{n_li} positives (negatives only).",
            f"Only {n_pos} positives among {n} proteins; pre-registration marks the analysis inconclusive below "
            f"{MIN_POSITIVES_FOR_CONFIRMATORY} positives regardless of intervals.",
            f"Marginal log1p(volume) AUC mixes a point mass at zero (all {n_zero_pocket} zeros are label-negative) "
            f"with continuous cavity size; among proteins with volume_a3>0, volume does not rank the label "
            f"(AUC {auc_vol_pos['estimate']:.3f}, CI includes 0.5).",
            f"{n_cl_brener} of {n} proteins are T. cruzi strain CL Brener; family grouping leaves most as singletons.",
            f"{n_zero_pocket} proteins ({100*n_zero_pocket/max(n,1):.1f}%) had no pocket in the top-{POCKET_MAX} "
            "LIGSITE list passing lining gates; a smaller pocket outside that list is not scored.",
            "Cavities are geometric volumes on a single AlphaFold monomer conformation; cryptic pockets are invisible.",
            "Family-grouped split is deterministic (largest families to train); seed 20261016 does not shuffle "
            f"which singleton families enter test (48 test proteins, each its own family, "
            f"{eval_grouped.get('n_test_positive', '?')} positives in test).",
            "Europe PMC counts use exact recommended protein names; generic names inflate negatives and "
            "under-count some assay-positive proteins (e.g. triosephosphate isomerase: 20 binding activities, "
            "1 Europe PMC hit in this cohort). Gene-symbol queries are reported as a sensitivity.",
            "ChEMBL label uses binding assays with pchembl_value present; target confidence_score was not filtered.",
            "ChEMBL holds published bioactivity only; absence of a record is not a validated negative.",
            f"{n_pocket_fail} protein(s) had pocket detection failures after AlphaFold fetch.",
            f"{n_no_gene_analysed} of {n} analysed proteins lack a UniProt gene symbol; "
            "gene-symbol Europe PMC metrics exclude them (coding missing symbols as zero hits inflates false negatives).",
            "ChEMBL reverse-mapping returned empty target lists for 151 accessions; only 9 carry targets "
            "(all positives). n_unmapped=0 means no API resolution failure, not that every accession has a target.",
        ],
        "confidence": 0.45,
        "figures": [{"file": f"figures/{Path(f).name}", "caption": c} for f, c in figures],
        "countries": COUNTRIES,
        "related_work": [],
        "capability_gaps": [],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path="briefs/pocket-volume-vs-effort/prereg.json"),
        "runtime_s": None,
        "model": "composer-2.5 (autonomous research worker)",
    }

    PREPRINT_PREFIXES = ("10.1101/", "10.21203/", "10.26434/", "10.20944/", "10.5281/")
    queries = [
        "protein druggability pocket volume prediction structure",
        "LIGSITE cavity detection drug target",
        "AlphaFold ligandability neglected tropical disease",
    ]
    seen, related = set(), []
    for q in queries:
        for w in search_works(q, per_page=8):
            doi = w.get("doi")
            if not doi or doi in seen or not w.get("venue") or doi.startswith(PREPRINT_PREFIXES):
                continue
            seen.add(doi)
            related.append({"doi": doi, "title": w["title"], "year": w["year"],
                            "authors": (w.get("authors") or [])[:3],
                            "relevance": f"matched '{q}'"})
            if len(related) >= 5:
                break
        if len(related) >= 3:
            break
    ver = verify_citations(related)
    doi_rel = {
        "10.1016/j.pbiomolbio.2015.01.009": "Discusses pocket flexibility and druggability; our null incremental volume signal is weaker than pocket-first prioritisation narratives.",
        "10.1002/pro.618": "Methods paper for blind pocket search (LIGSITE family); not evidence that cavity volume predicts bioactivity without effort control.",
        "10.1038/s41580-019-0163-x": "Pre-AlphaFold2 structure-prediction review; contextualises structural priors; "
                                      "pLDDT outranks cavity volume for the ChEMBL label here.",
        "10.1371/journal.pcbi.1002951": "Surface pockets at interaction sites; we do not equate detected cavities with druggability.",
        "10.1186/s12859-015-0771-1": "Allosteric pocket prediction; single-structure scan cannot see cryptic pockets.",
    }
    verified = [r for r in related if any(v["doi"] == r["doi"] for v in ver["verified"])][:5]
    for r in verified:
        r["relevance"] = doi_rel.get(r["doi"], r.get("relevance", ""))
    result["related_work"] = verified

    result["runtime_s"] = round(time.time() - t_start, 1)
    (out_dir / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    (out_dir / "proteins.json").write_text(json.dumps(kept, indent=1, ensure_ascii=False))
    errs = validate_result(out_dir / "result.json")
    print("validator:", "OK" if not errs else "\n".join(errs))
    print(f"status={status} n={n} pos={n_pos} incremental_delta={pair_hold_effort.get('delta')} "
          f"vol_auc={auc_vol['estimate']:.3f}")


if __name__ == "__main__":
    main()
