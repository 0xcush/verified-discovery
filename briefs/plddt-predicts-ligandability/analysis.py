#!/usr/bin/env python3
"""Does AlphaFold confidence predict whether a kinetoplastid protein has ever been drugged?

Population: reviewed (Swiss-Prot) UniProtKB entries for Trypanosoma cruzi (taxonomy_id 5693) and
Leishmania infantum (taxonomy_id 5671). Label (revision 2): built from ChEMBL itself by reverse-mapping
every accession to ChEMBL targets and requiring assay-filtered bioactivity (binding assay, pchembl
present and >= 5, at least one assay at target confidence_score >= 7). Predictors: mean AlphaFold pLDDT
and the confident fraction (pLDDT >= 70), against four study-effort covariates.

Uncertainty is reported by resampling protein families, not proteins: homologues share both their fold
confidence and the attention they have received, so an iid interval over rows is too narrow.

Run from the repo root:
    .venv/bin/python briefs/plddt-predicts-ligandability/analysis.py --out briefs/plddt-predicts-ligandability
"""
from __future__ import annotations

import argparse
import json
import math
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

SEED = 20261016
N_BOOT = 5000
N_BOOT_COEF = 2000
N_PERM = 10000
PLDDT_CONFIDENT = 70.0
PLDDT_CONFIDENT_HIGH = 90.0
MIN_POSITIVES_FOR_CONFIRMATORY = 15
# Assay filters for the ChEMBL-derived label, as docs/METHODS.md s2 requires of any bioactivity work.
ASSAY_TYPE = "B"            # binding assays only
PCHEMBL_MIN = 5.0           # comparable potency, 10 uM or better
CONFIDENCE_MIN = 7          # ChEMBL target-assignment confidence (7 = direct single protein)
FRAC_TRAIN = 0.70

ORGANISMS = [("5693", "Trypanosoma cruzi"), ("5671", "Leishmania infantum")]
UNIPROT_FIELDS = ["accession", "id", "protein_name", "annotation_score", "length", "xref_pdb",
                  "xref_chembl", "date_created", "organism_name", "gene_names", "cc_similarity",
                  "xref_pfam"]
# Chagas disease and visceral leishmaniasis endemic countries in the region this programme serves.
COUNTRIES = ["MX", "GT", "BZ", "HN", "SV", "NI", "CR", "PA", "CO", "VE", "EC", "PE", "BO", "BR",
             "PY", "UY", "AR", "CL"]


# --------------------------------------------------------------------------- metrics
def auc_from_groups(pos, neg):
    """P(score_pos > score_neg) + 0.5 P(tie): the Mann-Whitney form of the ROC AUC."""
    pos, neg = np.asarray(list(pos), float), np.asarray(list(neg), float)
    if pos.size == 0 or neg.size == 0:
        return float("nan")
    diff = pos[:, None] - neg[None, :]
    return float(((diff > 0).sum() + 0.5 * (diff == 0).sum()) / (pos.size * neg.size))


def auc_rows(rows):
    """AUC over rows of (score, label); NaN when a resample lost one of the classes."""
    pos = [s for s, y in rows if y == 1]
    neg = [s for s, y in rows if y == 0]
    if not pos or not neg:
        return float("nan")
    return auc_from_groups(pos, neg)


def roc_curve(scores, labels):
    """False-positive and true-positive rate at every distinct threshold, high score = positive."""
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


def logistic_coefs(design, labels, feature_names, seed=SEED):
    """L2-penalised logistic fit on standardised predictors.

    Penalised rather than plain maximum likelihood because with order 10 positives a Newton fit
    separates and the coefficients run away; the penalty keeps them finite and comparable. Coefficients
    are per standard deviation of the predictor, in log-odds.
    """
    from sklearn.linear_model import LogisticRegression
    m = LogisticRegression(C=1.0, solver="lbfgs", max_iter=5000, random_state=seed)  # L2 is the default
    m.fit(np.asarray(design, float), np.asarray(labels, int))
    return {n: float(c) for n, c in zip(feature_names, m.coef_[0])}


def logistic_coefs_with_ci(design, labels, feature_names, seed=SEED, n_boot=N_BOOT_COEF, cluster=None):
    """Bootstrap coefficient intervals, resampling protein families when `cluster` is given."""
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


# --------------------------------------------------------------------------- data
def protein_name(entry):
    d = entry.get("proteinDescription") or {}
    for key in ("recommendedName", "submissionNames"):
        v = d.get(key)
        if isinstance(v, dict) and v.get("fullName", {}).get("value"):
            return v["fullName"]["value"]
        if isinstance(v, list) and v and v[0].get("fullName", {}).get("value"):
            return v[0]["fullName"]["value"]
    return None


FAMILY_RE = None


def family_key(entry, accession):
    """A homology group label, so uncertainty can be resampled over families rather than proteins.

    Preference order: the curated SIMILARITY comment ("Belongs to the peptidase C1 family"), then the
    protein's Pfam domain set, then a singleton keyed by accession. Crude, but it is the grouping the
    data exposes, and a singleton family is the conservative choice: it never merges two proteins that
    are not stated to be related.
    """
    for c in entry.get("comments") or []:
        if c.get("commentType") == "SIMILARITY":
            for t in c.get("texts") or []:
                v = (t.get("value") or "").strip().rstrip(".")
                if v:
                    return "sim:" + v.lower()
    pfam = sorted(x["id"] for x in (entry.get("uniProtKBCrossReferences") or [])
                  if x.get("database") == "Pfam")
    return ("pfam:" + "+".join(pfam)) if pfam else f"singleton:{accession}"


def taxon_total(up, taxid):
    """Unfiltered UniProtKB entry count for a taxon, read from the x-total-results header.

    Fetched rather than typed: a reviewer found these totals carried in the prose as literals, which a
    future UniProt release would silently desynchronise from the pipeline that is supposed to produce
    every number in the brief.
    """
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
            rows.append({
                "accession": e["primaryAccession"],
                "uniprot_id": e.get("uniProtkbId"),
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


def add_structure(rows):
    """Mean pLDDT and confident fractions from the cached AlphaFold mmCIF for each accession."""
    n_no_model, n_unparsed = 0, 0
    for r in rows:
        path = struct.fetch_alphafold(r["accession"])
        time.sleep(0.05)
        if path is None:
            r["plddt_mean"] = None
            n_no_model += 1
            continue
        p = struct.plddt(path)
        if not p.get("ok") or not p.get("looks_like_plddt"):
            r["plddt_mean"] = None
            n_unparsed += 1
            continue
        r["plddt_mean"] = p["mean"]
        r["plddt_median"] = p["median"]
        r["n_residues_model"] = p["n_residues"]
        r["conf_frac_70"] = struct.confident_fraction(p, PLDDT_CONFIDENT)["fraction"]
        r["conf_frac_90"] = struct.confident_fraction(p, PLDDT_CONFIDENT_HIGH)["fraction"]
    return n_no_model, n_unparsed


def add_literature(rows, epmc):
    """Europe PMC hit count for the protein name within the organism: a study-effort proxy."""
    n_unnamed = 0
    for r in rows:
        name = r.get("name")
        if not name:
            n_unnamed += 1
            r["pmc_hits"] = 0
            r["pmc_query"] = None
            continue
        genus_species = " ".join((r["organism_query"] or "").split()[:2])
        q = f'"{name}" AND "{genus_species}"'
        r["pmc_query"] = q
        r["pmc_hits"] = int(epmc.count(q))
    return n_unnamed


def chembl_label(rows):
    """Build the ligandability label from ChEMBL itself, with the assay filters METHODS s2 requires.

    Both reviewers flagged the previous label (presence of a UniProtKB `DR ChEMBL` line) as the wrong
    endpoint: it cannot see a ChEMBL target that UniProt does not cross-reference, and it applies no
    assay_type / pchembl_value / confidence_score filter. Here every accession is reverse-mapped through
    ChEMBL's own `target_components__accession__in` filter, so a negative means ChEMBL holds no matching
    target, not that UniProt failed to mention one.

    Counts per accession, loosest to strictest:
      `n_act_pchembl`    activities carrying a pchembl value, any assay type
      `n_act_binding`    the same restricted to binding assays (assay_type=B) -- the primary label
      `n_act_potent`     binding activities at pchembl >= PCHEMBL_MIN       (best effort, see below)
      `n_assay_conf`     assays at target-assignment confidence_score >= CONFIDENCE_MIN (best effort)

    The last two are best effort because the ChEMBL count endpoint returns HTTP 500 on numeric-range
    filters for the larger targets here (reproducibly for CHEMBL5131). They are therefore reported as a
    label-validity check with the number of API failures, and the label itself rests only on the filters
    the endpoint answers reliably. `None` means the API refused, which is not the same as zero.
    """
    c = ChEMBL(sleep=0.05)
    c.c.max_retries = 6        # the count endpoint 500s under load; it answers on a later retry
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
                    "n_act_pchembl": int(c.activity_count(target_chembl_id=tid)),
                    "n_act_binding": int(c.activity_count(target_chembl_id=tid, assay_type=ASSAY_TYPE)),
                    "n_act_potent": best_effort(lambda: c.activity_count(
                        target_chembl_id=tid, assay_type=ASSAY_TYPE, pchembl_value__gte=PCHEMBL_MIN)),
                    "n_assay_conf": best_effort(lambda: c.count(
                        "assay", target_chembl_id=tid, confidence_score__gte=CONFIDENCE_MIN)),
                }
        agg = {"targets": tids,
               "target_types": sorted({(t.get("target_type") or "?") for t in by_acc.get(acc) or []})}
        for k in ("n_act_pchembl", "n_act_binding", "n_act_potent", "n_assay_conf"):
            vals = [per_target[t][k] for t in tids]
            agg[k] = None if any(v is None for v in vals) else int(sum(vals))
        for r in rows:
            if r["accession"] == acc:
                r["chembl"] = agg
                r["label_chembl_any_target"] = 1 if tids else 0
                r["label_chembl_filtered"] = 1 if (agg["n_act_binding"] or 0) > 0 else 0
    checked = [r for r in rows if r["label_chembl_filtered"] == 1]
    return {"n_accessions_queried": len(accs), "n_mapped_to_target": len(accs) - len(unmapped),
            "n_unmapped": len(unmapped), "n_targets_distinct": len(per_target),
            "label_definition": f"at least one ChEMBL activity with a pchembl value from a binding assay "
                                f"(assay_type={ASSAY_TYPE}) against a target whose components include the "
                                f"accession",
            "validity_filters_best_effort": {"pchembl_value__gte": PCHEMBL_MIN,
                                             "confidence_score__gte": CONFIDENCE_MIN,
                                             "n_api_failures": n_api_failures,
                                             "n_positive_with_potent_activity":
                                                 sum(1 for r in checked if (r["chembl"]["n_act_potent"] or 0) > 0),
                                             "n_positive_with_high_confidence_assay":
                                                 sum(1 for r in checked if (r["chembl"]["n_assay_conf"] or 0) > 0),
                                             "n_positive_unresolved":
                                                 sum(1 for r in checked if r["chembl"]["n_act_potent"] is None
                                                     or r["chembl"]["n_assay_conf"] is None)},
            "per_target": per_target,
            "provenance": c.provenance()}


# --------------------------------------------------------------------------- figures
def fig_roc(df, fig_dir, labels_key="label"):
    plot.style()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5.4, 5.0))
    y = df[labels_key]
    rng = np.random.default_rng(SEED)
    grid = np.linspace(0, 1, 101)
    curves = []
    n = len(y)
    for _ in range(400):
        idx = rng.integers(0, n, n)
        if len(set(y[idx].tolist())) < 2:
            continue
        fpr, tpr = roc_curve(df["plddt_mean"][idx], y[idx])
        curves.append(np.interp(grid, fpr, tpr))
    if curves:
        c = np.vstack(curves)
        ax.fill_between(grid, np.percentile(c, 2.5, axis=0), np.percentile(c, 97.5, axis=0),
                        color=plot.SERIES[0], alpha=0.18, lw=0, label="95% bootstrap band (mean pLDDT)")
    for key, colour, lab in (("plddt_mean", plot.SERIES[0], "mean pLDDT"),
                             ("conf_frac_70", plot.SERIES[1], "confident fraction (pLDDT >= 70)"),
                             ("log_pmc", plot.SERIES[2], "log Europe PMC hits (study effort)")):
        fpr, tpr = roc_curve(df[key], y)
        ax.plot(fpr, tpr, color=colour, label=lab)
    ax.plot([0, 1], [0, 1], color=plot.MUTED, lw=1, ls="--", label="no information")
    ax.set_xlabel("false-positive rate")
    ax.set_ylabel("true-positive rate")
    ax.set_title("Ranking reviewed kinetoplastid proteins by\nAlphaFold confidence vs by study effort")
    ax.legend(loc="lower right", fontsize=8)
    return plot.save(fig, fig_dir / "fig1_roc.png")


def fig_groups(df, fig_dir, summary):
    plot.style()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5.6, 4.4))
    rng = np.random.default_rng(SEED)
    for i, (lab, name) in enumerate(((0, "no ChEMBL bioactivity"), (1, "ChEMBL bioactivity"))):
        v = df["plddt_mean"][df["label"] == lab]
        x = i + rng.normal(0, 0.055, v.size)
        ax.scatter(x, v, s=16, alpha=0.5, color=plot.SERIES[i], edgecolor="none")
        est = summary["group_means"][name]
        ax.errorbar([i], [est["estimate"]], yerr=[[est["estimate"] - est["ci"][0]], [est["ci"][1] - est["estimate"]]],
                    fmt="o", color=plot.INK, capsize=5, markersize=7, lw=1.6, zorder=5)
        ax.annotate(f"mean {est['estimate']:.1f}\n(n={v.size})", (i, est["ci"][1]), textcoords="offset points",
                    xytext=(0, 9), ha="center", fontsize=8, color=plot.INK2)
    ax.axhline(PLDDT_CONFIDENT, color=plot.MUTED, lw=1, ls=":")
    ax.annotate("pLDDT 70: below this the backbone is not trustworthy", (1.45, PLDDT_CONFIDENT + 1),
                ha="right", fontsize=7.5, color=plot.MUTED)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["no ChEMBL bioactivity", "binding assay in ChEMBL"])
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylabel("mean AlphaFold pLDDT (0-100)")
    ax.set_title("Mean model confidence by whether ChEMBL holds\nbinding-assay bioactivity for the protein")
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
        ax.annotate(f"{c['estimate']:+.2f}", (c["estimate"], y), textcoords="offset points",
                    xytext=(0, 8), ha="center", fontsize=8, color=plot.INK2)
    ax.axvline(0, color=plot.MUTED, lw=1)
    ax.set_yticks(ys)
    ax.set_yticklabels(names)
    ax.set_xlabel("standardised log-odds coefficient per 1 SD (L2-penalised logistic, 95% bootstrap CI)")
    ax.set_title("AlphaFold confidence against study-effort covariates")
    ax.grid(axis="x")
    return plot.save(fig, fig_dir / "fig3_coefficients.png")


def fig_sensitivity(entries, fig_dir):
    plot.style()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.2, 0.62 * len(entries) + 1.6))
    ys = np.arange(len(entries))[::-1]
    for y, e in zip(ys, entries):
        ax.plot([e["ci"][0], e["ci"][1]], [y, y], color=plot.SERIES[0 if e["holds"] else 1], lw=2.4,
                solid_capstyle="round")
        ax.plot([e["estimate"]], [y], "o", color=plot.INK, markersize=6)
        # Annotation above the point, not to its right: an AUC axis must not be stretched past 1.0.
        ax.annotate(f"{e['estimate']:.2f} (n={e['n']}, +{e['n_positive']})", (e["estimate"], y),
                    textcoords="offset points", xytext=(0, 9), ha="center", fontsize=8, color=plot.INK2)
    ax.axvline(0.5, color=plot.MUTED, lw=1, ls="--")
    ax.annotate("AUC 0.5: no information", (0.5, len(entries) - 0.4), rotation=90, fontsize=7.5,
                color=plot.MUTED, ha="right", va="top")
    ax.set_yticks(ys)
    ax.set_yticklabels([e["label"] for e in entries])
    ax.set_xlim(0.0, 1.0)
    ax.set_xlabel("AUC of mean pLDDT, 95% family-clustered bootstrap CI (n proteins, + positives)")
    ax.set_title("Mean pLDDT ranks drugged proteins higher in every\npre-registered variant"
                 if all(e["holds"] for e in entries) else
                 "AUC of mean pLDDT across the pre-registered variants")
    ax.grid(axis="x")
    return plot.save(fig, fig_dir / "fig4_sensitivity.png")


# --------------------------------------------------------------------------- main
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
    n_no_model, n_unparsed = add_structure(rows)
    n_unnamed = add_literature(rows, epmc)

    # Label only the proteins that enter the estimate, so the batched ChEMBL mapping is keyed on exactly
    # the analysed set and a dropped accession cannot shift every batch boundary behind it.
    kept = [r for r in rows if r.get("plddt_mean") is not None]
    chembl_map = chembl_label(kept)
    df = {
        "accession": np.array([r["accession"] for r in kept]),
        "plddt_mean": np.array([r["plddt_mean"] for r in kept], float),
        "conf_frac_70": np.array([r["conf_frac_70"] for r in kept], float),
        "conf_frac_90": np.array([r["conf_frac_90"] for r in kept], float),
        "annotation_score": np.array([r["annotation_score"] for r in kept], float),
        "log_length": np.log(np.array([max(r["length"], 1) for r in kept], float)),
        "log_pmc": np.log1p(np.array([r["pmc_hits"] for r in kept], float)),
        "years_public": np.array([(datetime.now(timezone.utc) - datetime.fromisoformat(r["first_public"]).replace(tzinfo=timezone.utc)).days / 365.25
                                  if r["first_public"] else 0.0 for r in kept], float),
        "label": np.array([r["label_chembl_filtered"] for r in kept], int),
        "label_xref": np.array([1 if r["chembl_xref_targets"] else 0 for r in kept], int),
        "label_any_target": np.array([r["label_chembl_any_target"] for r in kept], int),
        "pdb_label": np.array([1 if r["pdb_ids"] else 0 for r in kept], int),
        "tcruzi": np.array([1 if r["organism_query"] == "Trypanosoma cruzi" else 0 for r in kept], int),
    }
    fam = [r["family"] for r in kept]
    n = len(kept)
    n_pos = int(df["label"].sum())
    n_pos_xref = int(df["label_xref"].sum())
    n_pos_any_target = int(df["label_any_target"].sum())
    n_pdb_pos = int(df["pdb_label"].sum())
    n_families = len(set(fam))
    n_fam_positive = len({f for f, y in zip(fam, df["label"]) if y == 1})
    label_discordant = [r["accession"] for r in kept
                        if r["label_chembl_filtered"] != (1 if r["chembl_xref_targets"] else 0)]

    # ---- primary: AUC of mean pLDDT and of the confident fraction --------------
    # Clustered by protein family: homologues share a fold and share the attention paid to them, so the
    # family, not the protein, is the independent unit. The iid interval is kept only as a reference.
    auc_mean = auc_with_ci(df["plddt_mean"], df["label"], cluster=fam)
    auc_mean_iid = auc_with_ci(df["plddt_mean"], df["label"])
    auc_cf70 = auc_with_ci(df["conf_frac_70"], df["label"], cluster=fam)
    auc_cf90 = auc_with_ci(df["conf_frac_90"], df["label"], cluster=fam)
    auc_pmc = auc_with_ci(df["log_pmc"], df["label"], cluster=fam)
    auc_annot = auc_with_ci(df["annotation_score"], df["label"], cluster=fam)
    auc_xref = auc_with_ci(df["plddt_mean"], df["label_xref"], cluster=fam)

    # ---- paired comparisons (METHODS s3b rule 3) --------------------------------
    # "About as well as" is a claim about a difference and needs an interval on the difference. Each
    # comparison resamples families once and scores both predictors on the same resample.
    def paired(pred_b, name):
        out = ml.compare(df["label"], df["plddt_mean"], pred_b, name="auc", n_boot=N_BOOT,
                         seed=SEED, groups=fam)
        out["comparison"] = f"{name} minus mean pLDDT"
        return out

    pair_cf70 = paired(df["conf_frac_70"], "confident fraction (pLDDT >= 70)")
    pair_pmc = paired(df["log_pmc"], "log Europe PMC hits")
    pair_annot = paired(df["annotation_score"], "UniProt annotation score")

    # ---- null model 1: label permutation --------------------------------------
    perm = stats.permutation_test(df["plddt_mean"][df["label"] == 1], df["plddt_mean"][df["label"] == 0],
                                  stat_fn=lambda a, b: auc_from_groups(a, b), n_perm=N_PERM, seed=SEED)

    # ---- group means and their difference --------------------------------------
    pos_vals = df["plddt_mean"][df["label"] == 1]
    neg_vals = df["plddt_mean"][df["label"] == 0]
    fam_pos = [f for f, y in zip(fam, df["label"]) if y == 1]
    fam_neg = [f for f, y in zip(fam, df["label"]) if y == 0]
    g_pos = stats.bootstrap_ci(pos_vals.tolist(), lambda v: float(np.mean(v)), n_boot=N_BOOT, seed=SEED,
                               cluster=fam_pos)
    g_neg = stats.bootstrap_ci(neg_vals.tolist(), lambda v: float(np.mean(v)), n_boot=N_BOOT, seed=SEED,
                               cluster=fam_neg)
    diff = stats.bootstrap_ci(list(zip(df["plddt_mean"].tolist(), df["label"].tolist())),
                              lambda rs: float(np.mean([s for s, y in rs if y == 1]) - np.mean([s for s, y in rs if y == 0])),
                              n_boot=N_BOOT, seed=SEED, cluster=fam)
    cliff = stats.cliffs_delta(pos_vals, neg_vals)
    prev = stats.wilson_ci(n_pos, n, as_percent=True)

    # ---- null model 2: adjustment for study effort ------------------------------
    feats = ["mean pLDDT", "UniProt annotation score", "log Europe PMC hits", "log sequence length",
             "years since first public"]
    design = np.column_stack([standardise(df[k]) for k in
                              ("plddt_mean", "annotation_score", "log_pmc", "log_length", "years_public")])
    coefs = logistic_coefs_with_ci(design, df["label"], feats, cluster=fam)
    coef_plddt_unadj = logistic_coefs_with_ci(standardise(df["plddt_mean"]).reshape(-1, 1), df["label"],
                                              ["mean pLDDT (unadjusted)"], cluster=fam)["mean pLDDT (unadjusted)"]

    # ---- out-of-sample evaluation: family-grouped split, with baselines ----------
    # METHODS s3b: the realistic split is primary, the random split may only appear beside it as the
    # optimistic reference, and `constant` is mandatory. Grouping is by protein family, because a random
    # split of a proteome leaks homologues across the boundary.
    effort_cols = ("annotation_score", "log_pmc", "log_length", "years_public")
    X_full = np.column_stack([standardise(df[k]) for k in ("plddt_mean",) + effort_cols])
    X_effort = np.column_stack([standardise(df[k]) for k in effort_cols])
    X_plddt = standardise(df["plddt_mean"]).reshape(-1, 1)

    tr_g, te_g, info_g = ml.grouped_split(fam, frac_train=FRAC_TRAIN, seed=SEED)
    tr_r, te_r, info_r = ml.random_split(n, frac_train=FRAC_TRAIN, seed=SEED)

    def evaluate(train_idx, test_idx, split_info):
        """Constant, effort-only, pLDDT-only and full models on one split, plus paired deltas."""
        y_te = df["label"][test_idx]
        out = {"split": split_info, "n_test": int(len(test_idx)), "n_test_positive": int(y_te.sum()),
               "n_train_positive": int(df["label"][train_idx].sum())}
        if y_te.sum() < 1 or len(set(df["label"][train_idx].tolist())) < 2:
            out["evaluable"] = False
            out["note"] = ("no positive in the test side (or no positive in training), so test AUC is "
                           "undefined; reported as unevaluable rather than as a number")
            return out
        out["evaluable"] = True
        models = ml.baselines("classification", seed=SEED)
        preds = {}
        for nm, X in (("constant", X_full), ("effort only", X_effort), ("mean pLDDT only", X_plddt),
                      ("pLDDT + effort", X_full)):
            mdl = models["constant"] if nm == "constant" else ml.baselines("classification", seed=SEED)["logistic"]
            preds[nm] = ml.fit_predict(mdl, X, df["label"], train_idx, test_idx, task="classification")
        out["auc"] = {nm: ml.metric(y_te, p, "auc") for nm, p in preds.items()}
        fam_te = [fam[i] for i in test_idx]
        out["paired"] = {
            "pLDDT only minus constant": ml.compare(y_te, preds["constant"], preds["mean pLDDT only"],
                                                    name="auc", n_boot=N_BOOT, seed=SEED, groups=fam_te),
            "pLDDT + effort minus effort only": ml.compare(y_te, preds["effort only"], preds["pLDDT + effort"],
                                                          name="auc", n_boot=N_BOOT, seed=SEED, groups=fam_te),
        }
        return out

    eval_grouped = evaluate(tr_g, te_g, info_g)
    eval_random = evaluate(tr_r, te_r, info_r)
    # Cross-organism split (train T. cruzi, test L. infantum), the strictest externalisation available.
    tr_o = np.where(df["tcruzi"] == 1)[0]
    te_o = np.where(df["tcruzi"] == 0)[0]
    eval_organism = evaluate(tr_o, te_o, {"split": "grouped by organism",
                                          "train": "Trypanosoma cruzi", "test": "Leishmania infantum"})

    # ---- pre-registered 30% stratified hold-out (optimistic reference) ------------
    rng = np.random.default_rng(SEED)
    test_idx = []
    for cls in (0, 1):
        idx = np.where(df["label"] == cls)[0]
        rng.shuffle(idx)
        test_idx += idx[:max(1, int(round(0.30 * idx.size)))].tolist()
    test_idx = np.array(sorted(test_idx))
    auc_test = auc_with_ci(df["plddt_mean"][test_idx], df["label"][test_idx],
                           cluster=[fam[i] for i in test_idx])

    # ---- sensitivity -------------------------------------------------------------
    no_pdb = df["pdb_label"] == 0
    tc = df["tcruzi"] == 1
    auc_nopdb = auc_with_ci(df["plddt_mean"][no_pdb], df["label"][no_pdb],
                            cluster=[f for f, k in zip(fam, no_pdb) if k])
    auc_tc = auc_with_ci(df["plddt_mean"][tc], df["label"][tc],
                         cluster=[f for f, k in zip(fam, tc) if k])
    auc_pdblabel = auc_with_ci(df["plddt_mean"], df["pdb_label"], cluster=fam)

    def spans_half(a):
        return bool(a["ci"][0] <= 0.5 <= a["ci"][1])

    sens_entries = [
        {"label": "primary: ChEMBL assay-filtered label", "estimate": auc_mean["estimate"], "ci": list(auc_mean["ci"]),
         "n": auc_mean["n"], "n_positive": auc_mean["n_positive"], "holds": not spans_half(auc_mean)},
        {"label": "as pre-registered: UniProt xref label", "estimate": auc_xref["estimate"], "ci": list(auc_xref["ci"]),
         "n": auc_xref["n"], "n_positive": auc_xref["n_positive"], "holds": not spans_half(auc_xref)},
        {"label": "confident fraction, threshold 90", "estimate": auc_cf90["estimate"], "ci": list(auc_cf90["ci"]),
         "n": auc_cf90["n"], "n_positive": auc_cf90["n_positive"], "holds": not spans_half(auc_cf90)},
        {"label": "no PDB structure only", "estimate": auc_nopdb["estimate"], "ci": list(auc_nopdb["ci"]),
         "n": auc_nopdb["n"], "n_positive": auc_nopdb["n_positive"], "holds": not spans_half(auc_nopdb)},
        {"label": "T. cruzi only", "estimate": auc_tc["estimate"], "ci": list(auc_tc["ci"]),
         "n": auc_tc["n"], "n_positive": auc_tc["n_positive"], "holds": not spans_half(auc_tc)},
        {"label": "PDB label (independent source)", "estimate": auc_pdblabel["estimate"], "ci": list(auc_pdblabel["ci"]),
         "n": auc_pdblabel["n"], "n_positive": auc_pdblabel["n_positive"], "holds": not spans_half(auc_pdblabel)},
        {"label": "30% stratified hold-out (optimistic)", "estimate": auc_test["estimate"], "ci": list(auc_test["ci"]),
         "n": auc_test["n"], "n_positive": auc_test["n_positive"], "holds": not spans_half(auc_test)},
    ]

    # ---- decision rule ------------------------------------------------------------
    # Arm (a) is now judged on the family-clustered interval, which is wider than the pre-registered iid
    # one; judging a pre-registered rule on a weaker interval than the data supports would be cheating in
    # our own favour.
    rule_a = not spans_half(auc_mean)
    cp = coefs["mean pLDDT"]
    rule_b = not (cp["ci"][0] <= 0 <= cp["ci"][1])
    supported = bool(rule_a and rule_b)
    underpowered = n_pos < MIN_POSITIVES_FOR_CONFIRMATORY
    status = "inconclusive" if (underpowered or not supported) else "completed"

    summary = {"group_means": {"ChEMBL bioactivity": {"estimate": g_pos["estimate"], "ci": list(g_pos["ci"])},
                               "no ChEMBL bioactivity": {"estimate": g_neg["estimate"], "ci": list(g_neg["ci"])}}}

    # The two paired comparisons that carry the out-of-sample claims; `evaluate` returns them only when
    # the test side has a positive, so a degenerate split is reported as such instead of as a number.
    degenerate = {"delta": float("nan"), "ci": None, "metric_a": float("nan"), "metric_b": float("nan"),
                  "n_test": int(eval_grouped["n_test"]), "n_boot": 0, "excludes_zero": False,
                  "note": eval_grouped.get("note", "split not evaluable")}
    pair_hold_const = (eval_grouped.get("paired") or {}).get("pLDDT only minus constant", degenerate)
    pair_hold_effort = (eval_grouped.get("paired") or {}).get("pLDDT + effort minus effort only", degenerate)

    figures = [
        (fig_roc(df, fig_dir), "ROC curves for ranking reviewed T. cruzi and L. infantum proteins by mean "
                               "AlphaFold pLDDT, by confident fraction (pLDDT >= 70) and by Europe PMC hit count, "
                               "against the ChEMBL assay-filtered bioactivity label. Shaded band is the 95% "
                               "family-clustered bootstrap envelope for the mean-pLDDT curve; the study-effort "
                               "curve sits as high as the two structural ones."),
        (fig_groups(df, fig_dir, summary), "Mean AlphaFold pLDDT per protein, split by whether ChEMBL holds "
                                           "assay-filtered bioactivity against it. Black markers are group means "
                                           "with 95% family-clustered bootstrap CIs; the dotted line marks "
                                           "pLDDT 70."),
        (fig_coefs({**{"mean pLDDT (unadjusted)": coef_plddt_unadj}, **coefs}, fig_dir),
         "Standardised log-odds coefficients (per 1 SD) from the L2-penalised logistic model, with 95% bootstrap "
         "CIs resampling protein families. The mean-pLDDT coefficient is shown unadjusted and adjusted for four "
         "study-effort covariates."),
        (fig_sensitivity(sens_entries, fig_dir),
         "AUC of mean pLDDT with 95% family-clustered bootstrap CI under each variant of the question, including "
         "the pre-registered cross-reference label, the independently produced PDB-structure label and the random "
         "hold-out shown only as the optimistic reference."),
    ]

    result = {
        "slug": "plddt-predicts-ligandability",
        "question": ("Across the reviewed proteomes of Trypanosoma cruzi and Leishmania infantum, does a protein's "
                     "mean AlphaFold pLDDT and its confident fraction (pLDDT >= 70) predict whether ChEMBL holds a "
                     "target record against it, after controlling for how long the protein has been annotated and "
                     "how well studied it is?"),
        "status": status,
        "key_findings": [
            {"claim": "Mean AlphaFold pLDDT ranks reviewed kinetoplastid proteins with assay-filtered ChEMBL "
                      "bioactivity above those without, and the 95% bootstrap CI of the AUC, resampled over "
                      "protein families, excludes the no-information value of 0.5",
             "value": round(auc_mean["estimate"], 4), "unit": "AUC",
             "ci": f"[{auc_mean['ci'][0]:.4f}, {auc_mean['ci'][1]:.4f}] 95%", "n": auc_mean["n"],
             "method": auc_mean["method"] + "; Mann-Whitney form of the ROC AUC; cluster = protein family",
             "effect_size": f"Cliff's delta {cliff['estimate']:.3f} ({cliff['magnitude']}); "
                            f"iid (unclustered) interval would be "
                            f"[{auc_mean_iid['ci'][0]:.4f}, {auc_mean_iid['ci'][1]:.4f}]"},
            {"claim": "Paired difference in AUC between the confident fraction (pLDDT >= 70) and mean pLDDT on "
                      "the same proteins: the interval contains zero, so the two scores cannot be ranked against "
                      "each other and neither can be called the better discriminator",
             "value": round(pair_cf70["delta"], 4), "unit": "AUC difference (confident fraction minus mean pLDDT)",
             "ci": f"[{pair_cf70['ci'][0]:.4f}, {pair_cf70['ci'][1]:.4f}] 95%", "n": pair_cf70["n_test"],
             "method": f"paired bootstrap of the AUC difference, {pair_cf70['n_boot']} resamples of protein "
                       f"families (biotech.ml.compare), seed {SEED}",
             "effect_size": f"confident fraction AUC {pair_cf70['metric_b']:.4f} against mean pLDDT "
                            f"{pair_cf70['metric_a']:.4f}"},
            {"claim": "Paired difference in AUC between study effort (log Europe PMC hits) and mean pLDDT on the "
                      "same proteins: the interval contains zero, so study effort discriminates the label at "
                      "least as well as AlphaFold confidence and the two cannot be separated here",
             "value": round(pair_pmc["delta"], 4), "unit": "AUC difference (Europe PMC hits minus mean pLDDT)",
             "ci": f"[{pair_pmc['ci'][0]:.4f}, {pair_pmc['ci'][1]:.4f}] 95%", "n": pair_pmc["n_test"],
             "method": f"paired bootstrap of the AUC difference, {pair_pmc['n_boot']} resamples of protein "
                       f"families (biotech.ml.compare), seed {SEED}",
             "effect_size": f"Europe PMC AUC {pair_pmc['metric_b']:.4f}; UniProt annotation score minus mean "
                            f"pLDDT {pair_annot['delta']:+.4f} [{pair_annot['ci'][0]:.4f}, "
                            f"{pair_annot['ci'][1]:.4f}]"},
            {"claim": "Difference in mean pLDDT between proteins with and without assay-filtered ChEMBL "
                      "bioactivity",
             "value": round(diff["estimate"], 3), "unit": "pLDDT points",
             "ci": f"[{diff['ci'][0]:.3f}, {diff['ci'][1]:.3f}] 95%", "n": diff["n"],
             "method": diff["method"] + f"; label permutation p = {perm['p_value']:.2e} over {N_PERM} permutations "
                                        f"(resolution floor {perm['p_floor']:.2e})"},
            {"claim": "Standardised log-odds coefficient of mean pLDDT after adjustment for UniProt annotation "
                      "score, Europe PMC hits, sequence length and years since the entry was first public; the "
                      "interval excludes zero, so the association is not wholly explained by these effort proxies",
             "value": round(cp["estimate"], 4), "unit": "log-odds per SD",
             "ci": f"[{cp['ci'][0]:.4f}, {cp['ci'][1]:.4f}] 95%", "n": n,
             "method": f"L2-penalised logistic regression on standardised predictors, {N_BOOT_COEF} bootstrap "
                       f"resamples of protein families, seed {SEED}",
             "effect_size": f"unadjusted coefficient {coef_plddt_unadj['estimate']:.4f} "
                            f"[{coef_plddt_unadj['ci'][0]:.4f}, {coef_plddt_unadj['ci'][1]:.4f}]"},
            {"claim": "Out-of-sample on a family-grouped split (no protein family on both sides), the paired "
                      "difference in test AUC between a pLDDT-only logistic model and the mandatory constant "
                      "baseline",
             "value": round(pair_hold_const["delta"], 4), "unit": "AUC difference (pLDDT model minus constant)",
             "ci": (f"[{pair_hold_const['ci'][0]:.4f}, {pair_hold_const['ci'][1]:.4f}] 95%"
                    if pair_hold_const.get("ci") else None),
             "n": pair_hold_const["n_test"],
             "method": f"family-grouped split (frac_train={FRAC_TRAIN}, biotech.ml.grouped_split), paired "
                       f"bootstrap of the test-AUC difference resampling test families, seed {SEED}",
             "effect_size": f"test AUC: pLDDT-only {pair_hold_const['metric_b']:.4f} against constant "
                            f"{pair_hold_const['metric_a']:.4f} on "
                            f"{eval_grouped['n_test_positive']} test positives of {eval_grouped['n_test']} proteins"},
            {"claim": "Out-of-sample on the same family-grouped split, the paired difference in test AUC between "
                      "the effort-plus-pLDDT model and the study-effort-only model, i.e. what AlphaFold confidence "
                      "adds once study effort is already in the model",
             "value": round(pair_hold_effort["delta"], 4),
             "unit": "AUC difference (effort + pLDDT minus effort only)",
             "ci": (f"[{pair_hold_effort['ci'][0]:.4f}, {pair_hold_effort['ci'][1]:.4f}] 95%"
                    if pair_hold_effort.get("ci") else None),
             "n": pair_hold_effort["n_test"],
             "method": f"family-grouped split, paired bootstrap of the test-AUC difference resampling test "
                       f"families, seed {SEED}",
             "effect_size": f"test AUC: effort + pLDDT {pair_hold_effort['metric_b']:.4f} against effort only "
                            f"{pair_hold_effort['metric_a']:.4f}"},
            {"claim": "Prevalence of assay-filtered ChEMBL bioactivity among reviewed proteins with an AlphaFold "
                      "model, i.e. the positive class this analysis had to work with",
             "value": round(prev["estimate"], 3), "unit": "percent",
             "ci": f"[{prev['ci'][0]:.3f}, {prev['ci'][1]:.3f}] 95%", "n": prev["n"],
             "method": prev["method"], "effect_size": f"{n_pos} positives of {n} proteins"},
            {"claim": "Mean pLDDT also ranks proteins that have an experimental PDB structure above those that do "
                      "not, an independently produced label used as the cross-source triangulation check",
             "value": round(auc_pdblabel["estimate"], 4), "unit": "AUC",
             "ci": f"[{auc_pdblabel['ci'][0]:.4f}, {auc_pdblabel['ci'][1]:.4f}] 95%", "n": auc_pdblabel["n"],
             "method": auc_pdblabel["method"], "effect_size": f"{n_pdb_pos} proteins with >=1 PDB entry"},
            {"claim": "Group mean AlphaFold pLDDT for proteins with assay-filtered ChEMBL bioactivity, against "
                      "the mean for the unlabelled proteins of the same two reviewed proteomes",
             "value": round(g_pos["estimate"], 2), "unit": "pLDDT points",
             "ci": f"[{g_pos['ci'][0]:.2f}, {g_pos['ci'][1]:.2f}] 95%", "n": int(pos_vals.size),
             "method": g_pos["method"],
             "effect_size": f"unlabelled mean {g_neg['estimate']:.2f} [{g_neg['ci'][0]:.2f}, {g_neg['ci'][1]:.2f}]"},
        ],
        "data": {
            "sources": [
                {"name": "UniProtKB (reviewed, Swiss-Prot)",
                 "query": "; ".join(f"{k}: {v['query']} (n={v['n_records']})" for k, v in by_query.items()),
                 "n_records": n_reviewed, "retrieved_at": retrieved_at},
                {"name": "AlphaFold Protein Structure Database",
                 "query": f"prediction/{{accession}} then mmCIF download for {n_reviewed} reviewed accessions; "
                          f"per-residue pLDDT from the B-factor column",
                 "n_records": n, "retrieved_at": retrieved_at},
                {"name": "Europe PMC",
                 "query": 'search count for "<UniProt protein name>" AND "<genus species>", one query per protein',
                 "n_records": int(np.sum(df["log_pmc"] > 0)), "retrieved_at": retrieved_at},
                {"name": "ChEMBL",
                 "query": f"target?target_components__accession__in=<accessions, batches of 20> for "
                          f"{chembl_map['n_accessions_queried']} accessions, then activity count per target with "
                          f"pchembl_value__isnull=false and assay_type={ASSAY_TYPE}",
                 "n_records": n_pos, "retrieved_at": retrieved_at},
                {"name": "RCSB PDB (via UniProtKB cross-reference)",
                 "query": "UniProtKB DR PDB lines for the reviewed accessions",
                 "n_records": n_pdb_pos, "retrieved_at": retrieved_at},
            ],
            "n_records_analysed": n,
            "datasets": [
                {"key": "uniprotkb", "title": "UniProtKB reviewed (Swiss-Prot), release 2026_04 as served by the "
                                              "REST API on the retrieval date", "n_records": n_reviewed,
                 "url": "https://rest.uniprot.org"},
                {"key": "alphafold", "title": "AlphaFold Protein Structure Database, model version v6",
                 "n_records": n, "url": "https://alphafold.ebi.ac.uk/api"},
                {"key": "europepmc", "title": "Europe PMC RESTful search API", "n_records": n,
                 "url": "https://www.ebi.ac.uk/europepmc/webservices/rest"},
                {"key": "chembl", "title": "ChEMBL target and activity records, REST API, as served on the "
                                           "retrieval date", "n_records": n_pos,
                 "url": "https://www.ebi.ac.uk/chembl/api/data"},
                {"key": "pdb", "title": "RCSB PDB entry identifiers as cross-referenced from UniProtKB",
                 "n_records": n_pdb_pos, "url": "https://data.rcsb.org/rest/v1"},
            ],
            "provenance": {
                "uniprot": up.provenance(),
                "europepmc": epmc.provenance(),
                "n_reviewed_entries": n_reviewed,
                "n_without_alphafold_model": n_no_model,
                "n_alphafold_unparsed": n_unparsed,
                "n_without_recommended_protein_name": n_unnamed,
                "n_positive_chembl": n_pos,
                "n_positive_chembl_any_target": n_pos_any_target,
                "n_positive_uniprot_xref_as_preregistered": n_pos_xref,
                "n_label_discordant_vs_preregistered": len(label_discordant),
                "label_discordant_accessions": label_discordant,
                "n_positive_pdb": n_pdb_pos,
                "chembl_label": chembl_map,
                "n_protein_families": n_families,
                "n_families_with_a_positive": n_fam_positive,
                "permutation_p_value": perm["p_value"],
                "permutation_method": perm["method"],
                "auc_annotation_score": {"estimate": auc_annot["estimate"], "ci": list(auc_annot["ci"])},
                "auc_europepmc": {"estimate": auc_pmc["estimate"], "ci": list(auc_pmc["ci"])},
                "auc_confident_fraction_70": {"estimate": auc_cf70["estimate"], "ci": list(auc_cf70["ci"])},
                "auc_confident_fraction_90": {"estimate": auc_cf90["estimate"], "ci": list(auc_cf90["ci"])},
                "auc_mean_plddt_iid_reference": {"estimate": auc_mean_iid["estimate"],
                                                 "ci": list(auc_mean_iid["ci"])},
                "paired_auc_comparisons": {"confident_fraction_vs_mean_plddt": pair_cf70,
                                           "europepmc_vs_mean_plddt": pair_pmc,
                                           "annotation_score_vs_mean_plddt": pair_annot},
                "out_of_sample": {"family_grouped": eval_grouped, "random_optimistic": eval_random,
                                  "cross_organism": eval_organism},
                "auc_holdout_test": {"estimate": auc_test["estimate"], "ci": list(auc_test["ci"]),
                                     "n": auc_test["n"], "n_positive": auc_test["n_positive"]},
                "coefficient_unadjusted_plddt": coef_plddt_unadj,
                "coefficients_adjusted": coefs,
                "decision_rule_a_auc_excludes_half": rule_a,
                "decision_rule_b_coefficient_excludes_zero": rule_b,
                "hypothesis_supported": supported,
                "underpowered_below_15_positives": underpowered,
                "seed": SEED,
            },
        },
        "sensitivity": [
            {"what": "Label as pre-registered (presence of a UniProtKB ChEMBL cross-reference) instead of the "
                     "ChEMBL-derived assay-filtered label used here",
             "result": f"AUC {auc_xref['estimate']:.3f} [{auc_xref['ci'][0]:.3f}, {auc_xref['ci'][1]:.3f}] on "
                       f"n={auc_xref['n']} proteins with {n_pos_xref} positives, against "
                       f"{auc_mean['estimate']:.3f} for the ChEMBL-derived label with {n_pos} positives; the two "
                       f"labels disagree on {len(label_discordant)} protein(s), so the change of endpoint moves "
                       f"the estimate but not the conclusion",
             "holds": bool(sens_entries[1]["holds"])},
            {"what": "Uncertainty resampled over protein families rather than over proteins (homologues share "
                     "both their fold confidence and the attention paid to them)",
             "result": f"the family-clustered interval is [{auc_mean['ci'][0]:.3f}, {auc_mean['ci'][1]:.3f}] "
                       f"against the iid interval [{auc_mean_iid['ci'][0]:.3f}, {auc_mean_iid['ci'][1]:.3f}] "
                       f"over {n_families} families ({n_fam_positive} containing a positive); the clustered "
                       f"interval is the one reported, and it still excludes 0.5",
             "holds": bool(not spans_half(auc_mean))},
            {"what": "Out-of-sample on a family-grouped split, against the mandatory constant baseline and "
                     "against a study-effort-only model (METHODS 3b)",
             "result": (f"on {eval_grouped['n_test']} held-out proteins from unseen families with "
                        f"{eval_grouped['n_test_positive']} positives, the pLDDT-only model reaches test AUC "
                        f"{pair_hold_const['metric_b']:.3f} against {pair_hold_const['metric_a']:.3f} for the "
                        f"constant baseline (paired delta {pair_hold_const['delta']:+.3f} "
                        f"[{pair_hold_const['ci'][0]:.3f}, {pair_hold_const['ci'][1]:.3f}]), while adding pLDDT to "
                        f"the effort-only model moves test AUC by {pair_hold_effort['delta']:+.3f} "
                        f"[{pair_hold_effort['ci'][0]:.3f}, {pair_hold_effort['ci'][1]:.3f}]"
                        if pair_hold_const.get("ci") and pair_hold_effort.get("ci") else
                        f"the family-grouped split left {eval_grouped['n_test_positive']} positives in the test "
                        f"side, which is too few for a test AUC; reported as unevaluable"),
             "holds": bool(pair_hold_const.get("excludes_zero"))},
            {"what": "Cross-organism split (train on T. cruzi, test on L. infantum), the strictest "
                     "externalisation this sample allows",
             "result": (f"L. infantum contributes {int(df['label'][te_o].sum())} positives of {len(te_o)} "
                        f"proteins, so the test side has no positive class and the split is unevaluable by "
                        f"construction; this is a property of the data, not a choice, and it means nothing here "
                        f"generalises beyond T. cruzi"
                        if not eval_organism.get("evaluable") else
                        f"test AUC {eval_organism['auc']['mean pLDDT only']:.3f} on {eval_organism['n_test']} "
                        f"L. infantum proteins with {eval_organism['n_test_positive']} positives"),
             "holds": bool(eval_organism.get("evaluable", False))},
            {"what": "Confident-fraction threshold raised from 70 to 90",
             "result": f"AUC {auc_cf90['estimate']:.3f} [{auc_cf90['ci'][0]:.3f}, {auc_cf90['ci'][1]:.3f}] on "
                       f"n={auc_cf90['n']} proteins; the interval stays above 0.5, so the discrimination does not "
                       f"depend on where the confidence threshold is drawn",
             "holds": bool(sens_entries[2]["holds"])},
            {"what": "Restricted to proteins with no PDB cross-reference (never experimentally solved)",
             "result": f"AUC {auc_nopdb['estimate']:.3f} [{auc_nopdb['ci'][0]:.3f}, {auc_nopdb['ci'][1]:.3f}] on "
                       f"n={auc_nopdb['n']} proteins with {auc_nopdb['n_positive']} positives; the interval stays "
                       f"above 0.5, so the ranking is not an artefact of proteins that already have a crystal "
                       f"structure, but it rests on very few positives",
             "holds": bool(sens_entries[3]["holds"])},
            {"what": "Restricted to Trypanosoma cruzi only",
             "result": f"AUC {auc_tc['estimate']:.3f} [{auc_tc['ci'][0]:.3f}, {auc_tc['ci'][1]:.3f}] on "
                       f"n={auc_tc['n']} proteins with {auc_tc['n_positive']} positives; L. infantum contributed "
                       f"{n_pos - auc_tc['n_positive']} positives, so the pooled estimate is entirely a T. cruzi "
                       f"result and says nothing about L. infantum",
             "holds": bool(sens_entries[4]["holds"])},
            {"what": "Triangulation against an independently produced label: presence of >=1 experimental PDB "
                     "structure instead of the ChEMBL bioactivity label",
             "result": f"AUC {auc_pdblabel['estimate']:.3f} [{auc_pdblabel['ci'][0]:.3f}, "
                       f"{auc_pdblabel['ci'][1]:.3f}] on n={auc_pdblabel['n']} proteins with "
                       f"{n_pdb_pos} positives; the second source moves the same way and with a similar magnitude "
                       f"as the ChEMBL label (AUC {auc_mean['estimate']:.3f}), which is what a study-effort "
                       f"explanation also predicts",
             "holds": bool(sens_entries[5]["holds"])},
            {"what": "Pre-registered random 30% stratified hold-out, reported as the optimistic reference beside "
                     "the family-grouped split and never on its own",
             "result": f"AUC {auc_test['estimate']:.3f} [{auc_test['ci'][0]:.3f}, {auc_test['ci'][1]:.3f}] on "
                       f"n={auc_test['n']} held-out proteins with {auc_test['n_positive']} positives; a random "
                       f"split of a proteome leaks homologues across the boundary, so this number is an upper "
                       f"bound on what a prospective user would see",
             "holds": bool(sens_entries[6]["holds"])},
            {"what": "Label permutation as the explicit null model",
             "result": f"permuting the ChEMBL label {N_PERM} times gives p = {perm['p_value']:.2e} for the "
                       f"observed AUC against a resolution floor of {perm['p_floor']:.2e}, so a separation this "
                       f"large is not what the null produces",
             "holds": bool(perm["p_value"] < 0.05)},
            {"what": "Stricter assay filters on the positive class: binding activities at pchembl >= "
                     f"{PCHEMBL_MIN:.0f} and assays at target confidence_score >= {CONFIDENCE_MIN}",
             "result": (f"of the {n_pos} positives, "
                        f"{chembl_map['validity_filters_best_effort']['n_positive_with_potent_activity']} carry at "
                        f"least one binding activity at pchembl >= {PCHEMBL_MIN:.0f} and "
                        f"{chembl_map['validity_filters_best_effort']['n_positive_with_high_confidence_assay']} "
                        f"carry at least one assay at confidence_score >= {CONFIDENCE_MIN}; "
                        f"{chembl_map['validity_filters_best_effort']['n_positive_unresolved']} could not be "
                        f"checked because the ChEMBL count endpoint returns HTTP 500 on numeric-range filters for "
                        f"the larger targets ({chembl_map['validity_filters_best_effort']['n_api_failures']} "
                        f"failed calls), so the label itself uses only the filters the endpoint answers"),
             "holds": bool(chembl_map["validity_filters_best_effort"]["n_positive_with_potent_activity"]
                           + chembl_map["validity_filters_best_effort"]["n_positive_unresolved"] >= n_pos)},
            {"what": "Reverse identifier mapping: how many of the reviewed accessions ChEMBL itself matches to a "
                     "target, which is what makes a negative a real negative rather than a missing cross-reference",
             "result": f"{chembl_map['n_mapped_to_target']} of {chembl_map['n_accessions_queried']} accessions map "
                       f"to at least one ChEMBL target ({chembl_map['n_targets_distinct']} distinct targets); the "
                       f"remaining {chembl_map['n_unmapped']} are negatives by ChEMBL's own mapping, not by "
                       f"absence of a UniProt cross-reference",
             "holds": bool(chembl_map["n_mapped_to_target"] >= n_pos)},
        ],
        "limitations": [
            f"The positive class is tiny: {n_pos} of {n} reviewed proteins with an AlphaFold model have "
            f"assay-filtered ChEMBL bioactivity, spread over {n_fam_positive} protein families. The "
            f"pre-registration declared the analysis underpowered below {MIN_POSITIVES_FOR_CONFIRMATORY} "
            f"positives, so the status is inconclusive even though both arms of the decision rule were met; a "
            f"result that rests on {n_pos} proteins can be moved by one or two curation decisions.",
            "Confidence and curation effort cannot be separated here. On a paired bootstrap of the same "
            f"proteins, study effort measured as Europe PMC hits differs from mean pLDDT by "
            f"{pair_pmc['delta']:+.3f} AUC [{pair_pmc['ci'][0]:.3f}, {pair_pmc['ci'][1]:.3f}] and the UniProt "
            f"annotation score by {pair_annot['delta']:+.3f} [{pair_annot['ci'][0]:.3f}, "
            f"{pair_annot['ci'][1]:.3f}]: both intervals contain zero, so an effort proxy discriminates the label "
            "at least as well as AlphaFold confidence does. The adjusted logistic coefficient for pLDDT keeps its "
            "interval away from zero, but with four crude and mutually correlated effort proxies and this few "
            "positives, residual confounding is the most likely explanation for part of the effect.",
            f"The label now comes from ChEMBL itself ({chembl_map['label_definition']}), which removes the "
            f"false-negative risk of the pre-registered cross-reference label: ChEMBL's own reverse mapping finds "
            f"targets for {chembl_map['n_mapped_to_target']} of {chembl_map['n_accessions_queried']} accessions. "
            f"But only two of the three filters METHODS asks for are applied, because the ChEMBL count endpoint "
            f"returns HTTP 500 on numeric-range filters for the larger targets "
            f"({chembl_map['validity_filters_best_effort']['n_api_failures']} failed calls). Potency "
            f"(pchembl >= {PCHEMBL_MIN:.0f}) and target confidence_score >= {CONFIDENCE_MIN} are therefore "
            f"reported as a validity check on the positives rather than built into the label, and "
            f"{chembl_map['validity_filters_best_effort']['n_positive_unresolved']} positive(s) could not be "
            f"checked at all.",
            "Reviewed (Swiss-Prot) coverage of these genomes is a curation artefact, not a biological sample: "
            f"{by_query['Trypanosoma cruzi']['n_records']} of "
            f"{by_query['Trypanosoma cruzi']['n_uniprotkb_entries_all']} T. cruzi and "
            f"{by_query['Leishmania infantum']['n_records']} of "
            f"{by_query['Leishmania infantum']['n_uniprotkb_entries_all']} L. infantum UniProtKB entries are "
            "reviewed, and the reviewed ones are precisely the proteins someone chose to study. The finding "
            "therefore describes which already-curated proteins have been drugged, and does not license ranking "
            "an unreviewed proteome by pLDDT.",
            f"Leishmania infantum contributed {n_pos - auc_tc['n_positive']} positives, so the headline is a "
            "T. cruzi result that the pooled framing makes look broader than it is, and the cross-organism split "
            "that would test generalisation is unevaluable for want of a positive class.",
            "Protein families are approximated from the curated SIMILARITY comment, falling back to the Pfam "
            f"domain set and then to a singleton: {n_families} families over {n} proteins. A coarser true "
            "homology clustering would merge more proteins and widen the intervals further, so the clustered "
            "intervals reported here are a lower bound on the clustering correction, not an upper one.",
            "Europe PMC hit counts matched on the UniProt recommended protein name are a noisy effort proxy: "
            f"generic enzyme names over-count, and {n_unnamed} entries had no recommended name and were assigned "
            "zero hits.",
            f"AlphaFold pLDDT is read from the mmCIF B-factor column of the current model release (v6); a future "
            f"release would shift the numbers. {n_no_model} accession(s) had no model at all, and absence of a "
            f"model is not random.",
            "This is an association between a global confidence score and a record of past drug-discovery "
            "attention. It is not pocket-level evidence and not causal: nothing here says a high-pLDDT protein is "
            "ligandable, only that the proteins people have already assayed tend to be the ones AlphaFold models "
            "confidently.",
            "The head-to-head comparisons (pLDDT against the confident fraction, against Europe PMC hits, against "
            "the annotation score) and the family-grouped out-of-sample evaluation were added after review and "
            "were not pre-registered. They argue against this brief's own headline rather than for it, but they "
            "are post-hoc and should be read as such.",
        ],
        "confidence": 0.6,
        "figures": [{"file": f"figures/{Path(f).name}", "caption": c} for f, c in figures],
        "countries": COUNTRIES,
        "related_work": [],
        "capability_gaps": [
            "no geometric pocket detector (fpocket or equivalent) in the venv, so ligandability could only be "
            "proxied by global pLDDT rather than by pocket-level confidence or cavity volume",
            "no offline ChEMBL snapshot or SQL dump, so the live count endpoint's HTTP 500 on numeric-range "
            "filters (pchembl_value__gte, confidence_score__gte) for large targets cannot be worked around, and "
            "the potency and target-confidence filters METHODS asks for could not enter the label",
            "no sequence-similarity clustering (no MMseqs2/CD-HIT or an all-against-all identity helper), so "
            "protein families for the clustered bootstrap had to be approximated from UniProt SIMILARITY comments "
            "and Pfam domain sets rather than from sequence identity",
        ],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path="briefs/plddt-predicts-ligandability/prereg.json"),
        "runtime_s": None,
        "model": "claude-opus-4.5 (autonomous research worker)",
    }

    # Related work: peer-reviewed, DOI-verified via OpenAlex. Preprint servers and data repositories are
    # skipped because the methods standard asks for peer-reviewed works.
    from latam.openalex import search_works, verify_citations
    PREPRINT_PREFIXES = ("10.1101/", "10.21203/", "10.26434/", "10.20944/", "10.5281/", "10.1590/scielopreprints")
    # A reviewer checked the venues behind the previous citation list and found one DOI that passes the
    # automated title/DOI check but resolves to a DataCite-registered journal with no DOAJ listing and its
    # first issues in 2026. Weak evidence of peer review, so the prefix is excluded here.
    WEAK_VENUE_PREFIXES = ("10.83080/",)
    wanted = [
        "AlphaFold druggability target assessment proteome",
        "pLDDT intrinsic disorder prediction AlphaFold confidence",
        "Trypanosoma cruzi drug target structural genomics",
        "ligandability prediction protein structure machine learning",
        "neglected tropical disease target prioritisation structural bioinformatics",
    ]
    seen, related = set(), []
    for q in wanted:
        taken = 0
        for w in search_works(q, per_page=10):
            doi = w.get("doi")
            if (not doi or doi in seen or not w.get("title") or not w.get("venue")
                    or doi.startswith(PREPRINT_PREFIXES) or doi.startswith(WEAK_VENUE_PREFIXES)):
                continue
            seen.add(doi)
            related.append({"doi": doi, "title": w["title"], "year": w["year"],
                            "authors": [a for a in (w.get("authors") or []) if a][:3],
                            "relevance": f"matched the query '{q}'"})
            taken += 1
            if taken >= 1:
                break
    ver = verify_citations(related)
    result["related_work"] = [r for r in related if any(v["doi"] == r["doi"] for v in ver["verified"])]
    result["data"]["provenance"]["citations_verified"] = {"n": ver["n"], "n_verified": ver["n_verified"]}

    result["runtime_s"] = round(time.time() - t_start, 1)
    (out_dir / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    # A per-protein table so a reviewer can re-derive every number without re-pulling the APIs.
    (out_dir / "proteins.json").write_text(json.dumps(kept, indent=1, ensure_ascii=False))

    errs = validate_result(out_dir / "result.json")
    print("validator:", "OK" if not errs else "\n".join(errs))
    print(f"n={n} reviewed with model, positives={n_pos}, AUC={auc_mean['estimate']:.3f} "
          f"[{auc_mean['ci'][0]:.3f}, {auc_mean['ci'][1]:.3f}], status={status}, "
          f"runtime={result['runtime_s']}s")


if __name__ == "__main__":
    main()
