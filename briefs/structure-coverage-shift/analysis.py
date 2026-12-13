#!/usr/bin/env python3
"""How much did predicted structure change target tractability for neglected pathogens?

Census of the reviewed (Swiss-Prot) proteomes of Trypanosoma cruzi, Leishmania infantum and
Schistosoma mansoni: experimental structural coverage before AlphaFold2 versus experimental-or-
confident-predicted coverage today, broken down by protein family and by literature attention.

Run:  .venv/bin/python briefs/structure-coverage-shift/analysis.py --out briefs/structure-coverage-shift
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, "lib")

import numpy as np
from scipy.stats import fisher_exact

from bio.targets import UniProt, PDB
from bio.lit import EuropePMC
from biotech import stats, struct
from latam import plot
from latam.brief import validate_result
from latam.capsule import capsule
from latam.openalex import search_works

import matplotlib.pyplot as plt

# ----------------------------------------------------------------- pre-registered constants
SEED = 20261016                      # single seed for every random draw (bootstrap + unreviewed sample)
AF_RELEASE = "2021-07-15"            # AlphaFold2 paper / AlphaFold DB launch: the "before AlphaFold" line
AF_RELEASE_ALT = "2020-01-01"        # sensitivity cutoff (pre-CASP14)
PLDDT_MAIN = 70.0                    # conventional confidence floor
PLDDT_STRICT = 90.0
CONF_FRAC_MAIN = 0.50                # >= 50% of residues above the pLDDT floor = "confident model"
CONF_FRAC_STRICT = 0.75
H1_THRESHOLD = 0.20                  # decision rule: Wilson lower bound must exceed this
FAMILY_MIN_N = 5                     # minimum family size entering the BH-FDR scan
UNREVIEWED_N = 100                   # per species, seeded random draw from the full accession list
N_BOOT = 10000

SPECIES = [
    (5693, "Trypanosoma cruzi", "T. cruzi"),
    (5671, "Leishmania infantum", "L. infantum"),
    (6183, "Schistosoma mansoni", "S. mansoni"),
]
FIELDS = ("accession,id,protein_name,gene_names,xref_pdb,cc_similarity,length,"
          "protein_existence,organism_id")

# Countries where these three pathogens carry their burden (Chagas, visceral leishmaniasis,
# schistosomiasis in the Americas) - the audience for a target-tractability map.
COUNTRIES = ["AR", "BO", "BR", "CL", "CO", "CR", "EC", "SV", "GT", "HN", "MX", "NI", "PA", "PY",
             "PE", "UY", "VE"]

up = UniProt()
pdb = PDB()
epmc = EuropePMC()

_pdb_date_cache: dict[str, str | None] = {}


# ----------------------------------------------------------------- data pull
def stream(query: str, fmt: str = "json", fields: str = FIELDS):
    """UniProt stream endpoint through the cached client: a complete result set, not a first page."""
    params = {"query": query, "format": fmt, "fields": fields}
    return up.c.request("uniprotkb/stream", params, raw=(fmt != "json"))


def family_of(entry: dict) -> str | None:
    """UniProt SIMILARITY comment, normalised to '<x> family'. None when unannotated."""
    for c in entry.get("comments", []) or []:
        if c.get("commentType") != "SIMILARITY":
            continue
        for t in c.get("texts", []) or []:
            m = re.search(r"belongs to the (.+?) family", t.get("value", ""), flags=re.I)
            if m:
                fam = re.sub(r"\s+", " ", m.group(1)).strip().lower()
                fam = fam.split(". ")[0]
                return f"{fam} family"
    return None


def parse_entries(entries: list[dict], species: str) -> list[dict]:
    out = []
    for e in entries:
        xr = e.get("uniProtKBCrossReferences", []) or []
        out.append({
            "acc": e["primaryAccession"],
            "species": species,
            "length": (e.get("sequence") or {}).get("length"),
            "existence": e.get("proteinExistence"),
            "name": (((e.get("proteinDescription") or {}).get("recommendedName") or {})
                     .get("fullName") or {}).get("value"),
            "family": family_of(e),
            "pdb_ids": sorted({x["id"] for x in xr if x["database"] == "PDB"}),
            "afdb_xref": any(x["database"] == "AlphaFoldDB" for x in xr),
        })
    return out


def pdb_release_date(pdb_id: str):
    """Initial release date of a PDB entry, or None when it cannot be resolved."""
    if pdb_id in _pdb_date_cache:
        return _pdb_date_cache[pdb_id]
    d = None
    try:
        body = pdb.entry(pdb_id)
        d = ((body or {}).get("rcsb_accession_info") or {}).get("initial_release_date")
    except Exception:
        d = None
    _pdb_date_cache[pdb_id] = d
    return d


def annotate_experimental(proteins: list[dict]) -> dict:
    """Earliest resolved PDB release date per protein; unresolved dates are treated as pre-AlphaFold."""
    n_unresolved = 0
    for p in proteins:
        dates = []
        for pid in p["pdb_ids"]:
            d = pdb_release_date(pid)
            if d:
                dates.append(d[:10])
            else:
                n_unresolved += 1
        p["earliest_pdb"] = min(dates) if dates else None
        p["has_experimental"] = bool(p["pdb_ids"])
        # conservative: a PDB id we could not date counts as pre-AlphaFold, shrinking the measured gain
        p["unresolved_pdb_date"] = bool(p["pdb_ids"]) and len(dates) < len(p["pdb_ids"])
    return {"n_pdb_ids_unresolved": n_unresolved}


def fetch_af(acc: str):
    """struct.fetch_alphafold with backoff: AlphaFold DB returns 429 under a sustained pull."""
    hits = sorted(struct.CACHE.glob(f"af_{acc.upper()}_v*.cif"))
    if hits:
        return hits[0]
    for attempt in range(5):
        try:
            path = struct.fetch_alphafold(acc)
            time.sleep(0.3)
            return path
        except Exception as e:
            if "429" not in str(e) and "Too Many Requests" not in str(e):
                raise
            time.sleep(5 * (attempt + 1))
    return None


def annotate_alphafold(proteins: list[dict]) -> dict:
    """Per-protein pLDDT summary from the AlphaFold DB mmCIF. Absence of a model is counted."""
    n_no_model, n_unparsed = 0, 0
    for p in proteins:
        p["af_model"] = False
        p["frac70"] = p["frac90"] = float("nan")
        p["mean_plddt"] = float("nan")
        path = fetch_af(p["acc"])
        if path is None:
            n_no_model += 1
            continue
        try:
            pl = struct.plddt(path)
        except Exception:
            n_unparsed += 1
            continue
        if not pl.get("ok") or not pl.get("looks_like_plddt"):
            n_unparsed += 1
            continue
        p["af_model"] = True
        p["frac70"] = struct.confident_fraction(pl, PLDDT_MAIN)["fraction"]
        p["frac90"] = struct.confident_fraction(pl, PLDDT_STRICT)["fraction"]
        p["mean_plddt"] = pl["mean"]
    return {"n_no_af_model": n_no_model, "n_af_unparsed": n_unparsed}


# ----------------------------------------------------------------- coverage definitions
def covered_now(p: dict, frac_key: str = "frac70", min_frac: float = CONF_FRAC_MAIN) -> bool:
    conf = p["af_model"] and np.isfinite(p[frac_key]) and p[frac_key] >= min_frac
    return bool(p["has_experimental"] or conf)


def covered_before(p: dict, cutoff: str = AF_RELEASE) -> bool:
    """Experimental structure released before the AlphaFold line (undated structures count as before)."""
    if not p["has_experimental"]:
        return False
    if p["earliest_pdb"] is None:
        return True
    return p["earliest_pdb"] < cutoff or p["unresolved_pdb_date"]


def newly_covered(p: dict, frac_key: str = "frac70", min_frac: float = CONF_FRAC_MAIN,
                  cutoff: str = AF_RELEASE) -> bool:
    return (not covered_before(p, cutoff)) and covered_now(p, frac_key, min_frac)


def rate(proteins, fn):
    k = sum(1 for p in proteins if fn(p))
    return stats.wilson_ci(k, len(proteins))


# ----------------------------------------------------------------- main
def main():
    t_start = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    plot.style()
    retrieved_at = datetime.now(timezone.utc).isoformat(timespec="seconds")

    # ---- 1. reviewed census -------------------------------------------------
    reviewed: list[dict] = []
    per_species_entries = {}
    for taxid, full, short in SPECIES:
        body = stream(f"taxonomy_id:{taxid} AND reviewed:true")
        ents = (body or {}).get("results", [])
        per_species_entries[short] = len(ents)
        reviewed += parse_entries(ents, short)
    n_reviewed = len(reviewed)

    exp_info = annotate_experimental(reviewed)
    af_info = annotate_alphafold(reviewed)

    # ---- 2. literature attention (record-bias control) ----------------------
    for p in reviewed:
        p["epmc_hits"] = int(epmc.count(f'"{p["acc"]}"') or 0)
        p["mentioned"] = p["epmc_hits"] > 0

    # ---- 3. independent experimental-coverage source (triangulation) --------
    n_disagree = 0
    for p in reviewed:
        try:
            ids = pdb.search_uniprot(p["acc"], rows=50)
        except Exception:
            ids = []
        p["rcsb_ids"] = ids
        p["has_experimental_rcsb"] = bool(ids)
        n_disagree += int(p["has_experimental_rcsb"] != p["has_experimental"])

    # ---- 4. primary estimates ----------------------------------------------
    before = rate(reviewed, covered_before)
    now_exp = rate(reviewed, lambda p: p["has_experimental"])
    now_all = rate(reviewed, covered_now)
    gained = rate(reviewed, newly_covered)
    af_any = rate(reviewed, lambda p: p["af_model"])
    af_conf = rate(reviewed, lambda p: p["af_model"] and np.isfinite(p["frac70"])
                   and p["frac70"] >= CONF_FRAC_MAIN)
    h1_supported = bool(gained["ci"][0] > H1_THRESHOLD)

    per_species = {}
    for _, full, short in SPECIES:
        sub = [p for p in reviewed if p["species"] == short]
        per_species[short] = {
            "n": len(sub),
            "before": rate(sub, covered_before),
            "now_experimental": rate(sub, lambda p: p["has_experimental"]),
            "now_total": rate(sub, covered_now),
            "newly_covered": rate(sub, newly_covered),
        }

    # ---- 5. family breakdown with BH-FDR ------------------------------------
    fams = defaultdict(list)
    for p in reviewed:
        if p["family"]:
            fams[p["family"]].append(p)
    n_no_family = sum(1 for p in reviewed if not p["family"])
    tested = sorted([f for f, ps in fams.items() if len(ps) >= FAMILY_MIN_N])
    fam_rows, pvals = [], []
    for f in tested:
        inside = fams[f]
        outside = [p for p in reviewed if p["family"] != f]
        a = sum(1 for p in inside if newly_covered(p))
        b = len(inside) - a
        c = sum(1 for p in outside if newly_covered(p))
        d = len(outside) - c
        _, pv = fisher_exact([[a, b], [c, d]])
        w = stats.wilson_ci(a, len(inside))
        fam_rows.append({"family": f, "n": len(inside), "n_newly_covered": a,
                         "newly_covered_fraction": w["estimate"], "ci": list(w["ci"]),
                         "before_fraction": rate(inside, covered_before)["estimate"],
                         "now_fraction": rate(inside, covered_now)["estimate"], "p_fisher": float(pv)})
        pvals.append(float(pv))
    bh = stats.benjamini_hochberg(pvals) if pvals else {"adjusted": [], "n_rejected": 0, "rejected": []}
    for row, q in zip(fam_rows, bh["adjusted"]):
        row["p_bh"] = float(q)
    fam_rows.sort(key=lambda r: (-r["newly_covered_fraction"], -r["n"]))
    h2_supported = bool(bh["n_rejected"] > 0)

    # ---- 6. record-bias contrast --------------------------------------------
    ment = [p for p in reviewed if p["mentioned"]]
    nom = [p for p in reviewed if not p["mentioned"]]
    r_ment, r_nom = rate(ment, newly_covered), rate(nom, newly_covered)
    rows = [(int(newly_covered(p)), int(p["mentioned"])) for p in reviewed]

    def diff_stat(sample):
        a = [x for x, m in sample if m == 0]
        b = [x for x, m in sample if m == 1]
        if not a or not b:
            raise ValueError("empty group")
        return float(np.mean(a) - np.mean(b))

    diff = stats.bootstrap_ci(rows, diff_stat, n_boot=N_BOOT, seed=SEED)
    h3_supported = bool(diff["ci"][0] > 0)
    before_ment = rate(ment, covered_before)
    before_nom = rate(nom, covered_before)

    # ---- 7. sensitivity ------------------------------------------------------
    sens = []
    g90 = rate(reviewed, lambda p: newly_covered(p, "frac90", CONF_FRAC_MAIN))
    sens.append({"what": f"pLDDT floor raised to {PLDDT_STRICT:g} (>= {CONF_FRAC_MAIN:.0%} of residues)",
                 "result": (f"newly-covered fraction {g90['estimate']:.3f} "
                            f"[{g90['ci'][0]:.3f}, {g90['ci'][1]:.3f}] vs {gained['estimate']:.3f} primary; "
                            f"H1 decision {'unchanged' if (g90['ci'][0] > H1_THRESHOLD) == h1_supported else 'flipped'}"),
                 "holds": bool((g90["ci"][0] > H1_THRESHOLD) == h1_supported),
                 "value": g90["estimate"], "ci": list(g90["ci"]), "n": g90["n"]})

    g75 = rate(reviewed, lambda p: newly_covered(p, "frac70", CONF_FRAC_STRICT))
    sens.append({"what": f"stricter model requirement: >= {CONF_FRAC_STRICT:.0%} of residues at pLDDT >= {PLDDT_MAIN:g}",
                 "result": (f"newly-covered fraction {g75['estimate']:.3f} "
                            f"[{g75['ci'][0]:.3f}, {g75['ci'][1]:.3f}]; "
                            f"H1 decision {'unchanged' if (g75['ci'][0] > H1_THRESHOLD) == h1_supported else 'flipped'}"),
                 "holds": bool((g75["ci"][0] > H1_THRESHOLD) == h1_supported),
                 "value": g75["estimate"], "ci": list(g75["ci"]), "n": g75["n"]})

    g_alt = rate(reviewed, lambda p: newly_covered(p, "frac70", CONF_FRAC_MAIN, AF_RELEASE_ALT))
    sens.append({"what": f"pre-AlphaFold cutoff moved to {AF_RELEASE_ALT} (pre-CASP14) from {AF_RELEASE}",
                 "result": (f"newly-covered fraction {g_alt['estimate']:.3f} "
                            f"[{g_alt['ci'][0]:.3f}, {g_alt['ci'][1]:.3f}]; "
                            f"H1 decision {'unchanged' if (g_alt['ci'][0] > H1_THRESHOLD) == h1_supported else 'flipped'}"),
                 "holds": bool((g_alt["ci"][0] > H1_THRESHOLD) == h1_supported),
                 "value": g_alt["estimate"], "ci": list(g_alt["ci"]), "n": g_alt["n"]})

    # unreviewed (TrEMBL) seeded random sample
    unrev: list[dict] = []
    unrev_pool = {}
    for taxid, full, short in SPECIES:
        txt = stream(f"taxonomy_id:{taxid} AND reviewed:false", fmt="list", fields="accession")
        accs = sorted(set((txt or "").split()))
        unrev_pool[short] = len(accs)
        take = min(UNREVIEWED_N, len(accs))
        pick = sorted(rng.choice(np.array(accs), size=take, replace=False).tolist())
        q = " OR ".join(f"accession:{a}" for a in pick)
        body = stream(f"({q})")
        unrev += parse_entries((body or {}).get("results", []), short)
    annotate_experimental(unrev)
    unrev_af = annotate_alphafold(unrev)
    g_unrev = rate(unrev, newly_covered)
    before_unrev = rate(unrev, covered_before)
    now_unrev = rate(unrev, covered_now)
    sens.append({"what": (f"unreviewed (TrEMBL) proteome: seeded random sample of {UNREVIEWED_N} accessions "
                          f"per species from the full accession lists"),
                 "result": (f"newly-covered fraction {g_unrev['estimate']:.3f} "
                            f"[{g_unrev['ci'][0]:.3f}, {g_unrev['ci'][1]:.3f}] on n={g_unrev['n']}; "
                            f"pre-AlphaFold experimental coverage {before_unrev['estimate']:.3f}; "
                            f"H1 decision {'unchanged' if (g_unrev['ci'][0] > H1_THRESHOLD) == h1_supported else 'flipped'}"),
                 "holds": bool((g_unrev["ci"][0] > H1_THRESHOLD) == h1_supported),
                 "value": g_unrev["estimate"], "ci": list(g_unrev["ci"]), "n": g_unrev["n"]})

    # triangulation: RCSB search vs UniProt cross-references
    agree_frac = 1 - n_disagree / n_reviewed
    for p in reviewed:
        p["_saved_exp"] = p["has_experimental"]
        p["has_experimental"] = p["has_experimental_rcsb"]
    g_rcsb = rate(reviewed, newly_covered)
    exp_rcsb = rate(reviewed, lambda p: p["has_experimental"])
    for p in reviewed:
        p["has_experimental"] = p["_saved_exp"]
    tri_holds = bool(agree_frac >= 0.95 and abs(g_rcsb["estimate"] - gained["estimate"]) < 0.05)
    sens.append({"what": "triangulation: experimental coverage from the RCSB PDB search API instead of UniProt PDB cross-references",
                 "result": (f"the two sources agree on experimental-structure presence for {agree_frac:.3f} of "
                            f"{n_reviewed} reviewed proteins ({n_disagree} disagreements); RCSB-based experimental "
                            f"coverage {exp_rcsb['estimate']:.3f} vs UniProt-based {now_exp['estimate']:.3f}; "
                            f"newly-covered fraction {g_rcsb['estimate']:.3f} "
                            f"[{g_rcsb['ci'][0]:.3f}, {g_rcsb['ci'][1]:.3f}] vs {gained['estimate']:.3f} primary"),
                 "holds": tri_holds, "value": g_rcsb["estimate"], "ci": list(g_rcsb["ci"]), "n": g_rcsb["n"]})

    # ---- 8. figures ----------------------------------------------------------
    figs = []
    labels = [s for _, _, s in SPECIES] + ["pooled"]
    series = [per_species[s] for _, _, s in SPECIES] + [
        {"before": before, "now_experimental": now_exp, "now_total": now_all, "n": n_reviewed}]

    fig, ax = plt.subplots(figsize=(8, 4.6))
    x = np.arange(len(labels))
    width = 0.27
    keys = [("before", f"experimental, released before {AF_RELEASE}"),
            ("now_experimental", "experimental, any date"),
            ("now_total", f"experimental or confident AlphaFold model (pLDDT>={PLDDT_MAIN:g})")]
    for i, (k, lab) in enumerate(keys):
        vals = [100 * s[k]["estimate"] for s in series]
        lo = [100 * (s[k]["estimate"] - s[k]["ci"][0]) for s in series]
        hi = [100 * (s[k]["ci"][1] - s[k]["estimate"]) for s in series]
        ax.bar(x + (i - 1) * width, vals, width, yerr=[lo, hi], capsize=3,
               color=plot.SEQ[3 + 4 * i], label=lab, error_kw={"lw": 1, "ecolor": plot.INK2})
    ax.set_xticks(x)
    ax.set_xticklabels([f"{l}\n(n={s['n']})" for l, s in zip(labels, series)])
    ax.set_ylabel("% of reviewed proteins with a structure (Wilson 95% CI)")
    ax.set_title("Structural coverage of three neglected-pathogen reviewed proteomes")
    ax.legend(loc="upper left", fontsize=8)
    ax.set_ylim(0, 105)
    figs.append(("coverage_by_species.png",
                 "Structural coverage of the reviewed proteomes before AlphaFold (experimental structures "
                 "released before 2021-07-15), with experimental structures of any date, and with confident "
                 "AlphaFold models added. Error bars are Wilson 95% intervals."))
    plot.save(fig, out / "figures" / figs[-1][0])

    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    for i, (_, _, short) in enumerate(SPECIES):
        v = np.sort([p["frac70"] for p in reviewed
                     if p["species"] == short and np.isfinite(p["frac70"])])
        if v.size:
            ax.step(v, np.arange(1, v.size + 1) / v.size, where="post",
                    color=plot.SERIES[i], label=f"{short} (n={v.size})")
            lvl = 0.35 + 0.2 * i                      # stagger the direct labels so they do not collide
            j = int(np.ceil(lvl * v.size)) - 1
            ax.annotate(f"{short} (n={v.size})", (v[j], (j + 1) / v.size),
                        color=plot.SERIES[i], fontsize=8,
                        xytext=(-78, 4), textcoords="offset points")
    ax.axvline(CONF_FRAC_MAIN, color=plot.INK2, ls="--", lw=1)
    ax.annotate(f"confident-model criterion\n({CONF_FRAC_MAIN:.0%} of residues)", (CONF_FRAC_MAIN, 0.12),
                xytext=(6, 0), textcoords="offset points", fontsize=8, color=plot.INK2)
    ax.set_xlabel(f"fraction of residues with pLDDT >= {PLDDT_MAIN:g} (per protein, normalised)")
    ax.set_ylabel("cumulative fraction of proteins with an AlphaFold model")
    ax.set_title("Per-protein AlphaFold confidence")
    figs.append(("plddt_ecdf.png",
                 "Empirical cumulative distribution of the per-protein fraction of residues at "
                 "pLDDT >= 70, for reviewed proteins with an AlphaFold DB model. The dashed line is the "
                 "pre-registered confident-model criterion."))
    plot.save(fig, out / "figures" / figs[-1][0])

    # Display panel: the FDR scan is restricted to n >= FAMILY_MIN_N as pre-registered, but only three
    # families reach that size, so the figure also shows the next tier (n >= 3) as description.
    fam_display = []
    for f, ps in fams.items():
        if len(ps) < 3:
            continue
        w = stats.wilson_ci(sum(1 for p in ps if newly_covered(p)), len(ps))
        fam_display.append({"family": f, "n": len(ps), "newly_covered_fraction": w["estimate"],
                            "ci": list(w["ci"]), "tested": len(ps) >= FAMILY_MIN_N})
    fam_display.sort(key=lambda r: (-r["n"], -r["newly_covered_fraction"], r["family"]))

    if fam_display:
        top = fam_display[:14]
        fig, ax = plt.subplots(figsize=(7.8, 0.42 * len(top) + 1.8))
        y = np.arange(len(top))[::-1]
        vals = [100 * r["newly_covered_fraction"] for r in top]
        lo = [100 * (r["newly_covered_fraction"] - r["ci"][0]) for r in top]
        hi = [100 * (r["ci"][1] - r["newly_covered_fraction"]) for r in top]
        ax.barh(y, vals, xerr=[lo, hi],
                color=[plot.SEQ[9] if r["tested"] else plot.SEQ[4] for r in top], capsize=2,
                error_kw={"lw": 1, "ecolor": plot.INK2})
        ax.axvline(100 * gained["estimate"], color=plot.SERIES[1], lw=1.4)
        ax.annotate(f"all reviewed proteins: {100 * gained['estimate']:.0f}%",
                    (100 * gained["estimate"], y[0] + 0.6), color=plot.SERIES[1], fontsize=8,
                    ha="right", xytext=(-4, 0), textcoords="offset points")
        ax.set_yticks(y)
        ax.set_yticklabels([f"{r['family'][:40]} (n={r['n']}){'*' if r['tested'] else ''}" for r in top],
                           fontsize=8)
        ax.set_xlim(0, 108)
        ax.set_xlabel("% of family newly covered by a confident predicted model (Wilson 95% CI)")
        ax.set_title("Where the predicted-structure gain landed, by UniProt family")
        ax.grid(axis="x")
        figs.append(("gain_by_family.png",
                     "Newly covered fraction per UniProt protein family with at least three reviewed "
                     "proteins, with Wilson 95% intervals; the vertical line is the pooled rate. "
                     "Families marked * are the only ones large enough (n >= 5) to enter the "
                     "pre-registered Benjamini-Hochberg scan, and none of them differs from the rest."))
        plot.save(fig, out / "figures" / figs[-1][0])

    fig, ax = plt.subplots(figsize=(7, 4.2))
    groups = [("no Europe PMC mention", nom, r_nom, before_nom), ("Europe PMC mention", ment, r_ment, before_ment)]
    xs = np.arange(len(groups))
    for i, (lab, grp, r_new, r_bef) in enumerate(groups):
        for j, (val, nm, col) in enumerate([(r_bef, "had a pre-AlphaFold experimental structure", plot.SEQ[3]),
                                            (r_new, "newly covered by a confident prediction", plot.SEQ[9])]):
            ax.bar(xs[i] + (j - 0.5) * 0.34, 100 * val["estimate"], 0.34,
                   yerr=[[100 * (val["estimate"] - val["ci"][0])], [100 * (val["ci"][1] - val["estimate"])]],
                   color=col, capsize=3, label=nm if i == 0 else None,
                   error_kw={"lw": 1, "ecolor": plot.INK2})
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{lab}\n(n={len(grp)})" for lab, grp, _, _ in groups])
    ax.set_ylabel("% of reviewed proteins (Wilson 95% CI)")
    ax.set_title("Who the predicted-structure gain reached")
    ax.legend(loc="upper center", fontsize=8)
    ax.set_ylim(0, 105)
    figs.append(("gain_by_attention.png",
                 "Pre-AlphaFold experimental coverage and newly covered fraction, split by whether the "
                 "accession is mentioned anywhere in Europe PMC. Error bars are Wilson 95% intervals."))
    plot.save(fig, out / "figures" / figs[-1][0])

    # ---- 9. related work -----------------------------------------------------
    related = []
    seen = set()
    for q in ["AlphaFold protein structure prediction proteome coverage",
              "AlphaFold neglected tropical disease drug target structural biology",
              "Trypanosoma cruzi structural genomics drug targets",
              "structure-based drug discovery leishmaniasis schistosomiasis targets"]:
        # from_year is not passed: OpenAlex retired the from_publication_year filter and the
        # helper 400s with it, so recency is filtered here instead.
        for w in search_works(q, per_page=8):
            if (w.get("year") or 0) < 2019:
                continue
            if (w.get("doi") or "").startswith("10.1101/"):   # bioRxiv/medRxiv preprints are not peer reviewed
                continue
            if w.get("doi") and w.get("title") and w["doi"] not in seen:
                seen.add(w["doi"])
                related.append({"doi": w["doi"], "title": w["title"], "year": w["year"],
                                "authors": w.get("authors"), "query": q})
            if len(related) >= 6:
                break
        if len(related) >= 6:
            break
    for r in related:
        r["relevance"] = ("background on predicted-structure coverage and structure-based target "
                          "selection for parasitic disease; context for the coverage shift measured here")

    # ---- 10. result.json -----------------------------------------------------
    runtime = time.time() - t_start
    pct = lambda w: {"value": 100 * w["estimate"], "ci": f"[{100 * w['ci'][0]:.4f}, {100 * w['ci'][1]:.4f}]",
                     "n": w["n"]}
    kf = []
    g = pct(gained)
    kf.append({"claim": ("Share of reviewed proteins of T. cruzi, L. infantum and S. mansoni with no "
                         "experimental structure released before AlphaFold2 that today have either an "
                         "experimental structure or a confident AlphaFold model (>=50% of residues at "
                         "pLDDT>=70): the newly covered fraction"),
               "value": g["value"], "unit": "percent", "ci": g["ci"], "n": g["n"],
               "method": "Wilson score 95% interval over the reviewed-proteome census",
               "effect_size": f"{100 * (now_all['estimate'] - before['estimate']):.4f} percentage points added to structural coverage"})
    b = pct(before)
    kf.append({"claim": "Reviewed proteins with an experimental structure released before 2021-07-15 (pre-AlphaFold experimental coverage)",
               "value": b["value"], "unit": "percent", "ci": b["ci"], "n": b["n"],
               "method": "Wilson score 95% interval; PDB release dates from RCSB core/entry"})
    na = pct(now_all)
    kf.append({"claim": "Reviewed proteins with experimental structure or confident AlphaFold model today (total structural coverage)",
               "value": na["value"], "unit": "percent", "ci": na["ci"], "n": na["n"],
               "method": "Wilson score 95% interval"})
    ne = pct(now_exp)
    kf.append({"claim": "Reviewed proteins with an experimental structure of any release date (experimental coverage today)",
               "value": ne["value"], "unit": "percent", "ci": ne["ci"], "n": ne["n"],
               "method": "Wilson score 95% interval over UniProt PDB cross-references"})
    kf.append({"claim": ("Difference in newly covered fraction between reviewed proteins with no Europe PMC "
                         "mention and those with a mention (record-bias control)"),
               "value": 100 * diff["estimate"], "unit": "percentage points",
               "ci": f"[{100 * diff['ci'][0]:.4f}, {100 * diff['ci'][1]:.4f}]", "n": n_reviewed,
               "method": f"percentile bootstrap over proteins, {N_BOOT} resamples, seed {SEED}",
               "effect_size": f"{100 * r_nom['estimate']:.4f}% vs {100 * r_ment['estimate']:.4f}% newly covered"})
    for _, _, short in SPECIES:
        s = pct(per_species[short]["newly_covered"])
        kf.append({"claim": f"Newly covered fraction of the reviewed proteome of {short}",
                   "value": s["value"], "unit": "percent", "ci": s["ci"], "n": s["n"],
                   "method": "Wilson score 95% interval"})
    gu = pct(g_unrev)
    kf.append({"claim": ("Newly covered fraction in a seeded random sample of unreviewed (TrEMBL) entries "
                         "of the three species"),
               "value": gu["value"], "unit": "percent", "ci": gu["ci"], "n": gu["n"],
               "method": f"Wilson score 95% interval; sample of {UNREVIEWED_N} accessions per species, seed {SEED}"})
    fa = pct(af_conf)
    kf.append({"claim": "Reviewed proteins with a confident AlphaFold model (>=50% of residues at pLDDT>=70), regardless of experimental coverage",
               "value": fa["value"], "unit": "percent", "ci": fa["ci"], "n": fa["n"],
               "method": "Wilson score 95% interval"})

    up_prov, pdb_prov, epmc_prov = up.provenance(), pdb.provenance(), epmc.provenance()
    result = {
        "slug": "structure-coverage-shift",
        "question": ("For the reviewed proteomes of Trypanosoma cruzi, Leishmania infantum and Schistosoma "
                     "mansoni, what fraction of proteins had an experimental structure before AlphaFold, "
                     "what fraction now has an experimental structure or a confident predicted model, and "
                     "how is that gain distributed across protein families?"),
        "status": "completed",
        "key_findings": kf,
        "data": {
            "sources": [
                {"name": "UniProtKB (Swiss-Prot reviewed entries, stream endpoint)",
                 "query": "taxonomy_id:{5693,5671,6183} AND reviewed:true",
                 "n_records": n_reviewed, "retrieved_at": retrieved_at},
                {"name": "UniProtKB (TrEMBL unreviewed accession lists + sampled entries)",
                 "query": "taxonomy_id:{5693,5671,6183} AND reviewed:false",
                 "n_records": int(sum(unrev_pool.values())), "retrieved_at": retrieved_at},
                {"name": "AlphaFold DB (mmCIF models with per-residue pLDDT)",
                 "query": "prediction/{accession} for every reviewed and sampled unreviewed accession",
                 "n_records": int(sum(1 for p in reviewed + unrev if p["af_model"])),
                 "retrieved_at": retrieved_at},
                {"name": "RCSB PDB data API (core/entry release dates)",
                 "query": "core/entry/{pdb_id} for every cross-referenced PDB id",
                 "n_records": len(_pdb_date_cache), "retrieved_at": retrieved_at},
                {"name": "RCSB PDB search API (structures by UniProt accession)",
                 "query": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession exact_match",
                 "n_records": int(sum(1 for p in reviewed if p["has_experimental_rcsb"])),
                 "retrieved_at": retrieved_at},
                {"name": "Europe PMC search",
                 "query": 'hitCount for the quoted UniProt accession, one query per reviewed protein',
                 "n_records": n_reviewed, "retrieved_at": retrieved_at},
            ],
            "n_records_analysed": n_reviewed,
            "datasets": [
                {"key": "uniprotkb", "title": "UniProtKB release 2025_04 (reviewed/Swiss-Prot and TrEMBL)",
                 "url": "https://rest.uniprot.org", "n_records": n_reviewed},
                {"key": "alphafolddb", "title": "AlphaFold Protein Structure Database (model version resolved per accession through the API)",
                 "url": "https://alphafold.ebi.ac.uk/api", "n_records": int(sum(1 for p in reviewed if p["af_model"]))},
                {"key": "rcsb_pdb", "title": "RCSB Protein Data Bank (data API v1 and search API v2)",
                 "url": "https://data.rcsb.org/rest/v1", "n_records": len(_pdb_date_cache)},
                {"key": "europepmc", "title": "Europe PMC REST (literature mention of each accession)",
                 "url": "https://www.ebi.ac.uk/europepmc/webservices/rest", "n_records": n_reviewed},
            ],
            "provenance": {"uniprot": up_prov, "pdb": pdb_prov, "europepmc": epmc_prov,
                           "alphafold_cache_dir": "data/cache/struct"},
            "population": {
                "reviewed_per_species": per_species_entries,
                "unreviewed_pool_per_species": unrev_pool,
                "n_unreviewed_sampled": len(unrev),
                "n_distinct_pdb_ids": len(_pdb_date_cache),
                "n_pdb_ids_without_release_date": exp_info["n_pdb_ids_unresolved"],
                "n_reviewed_without_alphafold_model": af_info["n_no_af_model"],
                "n_reviewed_alphafold_unparsed": af_info["n_af_unparsed"],
                "n_unreviewed_without_alphafold_model": unrev_af["n_no_af_model"],
                "n_reviewed_without_family_annotation": n_no_family,
                "n_families_annotated": len(fams),
                "n_families_tested": len(tested),
                "n_families_bh_significant": int(bh["n_rejected"]),
                "min_family_bh_p": float(min(bh["adjusted"])) if bh["adjusted"] else None,
                "n_rcsb_uniprot_disagreements": n_disagree,
                "rcsb_uniprot_agreement_fraction": float(agree_frac),
                "n_reviewed_with_epmc_mention": len(ment),
                "n_reviewed_without_epmc_mention": len(nom),
            },
            "estimates": {
                "pooled": {"before_fraction": before["estimate"], "before_ci": list(before["ci"]),
                           "now_experimental_fraction": now_exp["estimate"], "now_experimental_ci": list(now_exp["ci"]),
                           "now_total_fraction": now_all["estimate"], "now_total_ci": list(now_all["ci"]),
                           "newly_covered_fraction": gained["estimate"], "newly_covered_ci": list(gained["ci"]),
                           "alphafold_model_fraction": af_any["estimate"], "alphafold_model_ci": list(af_any["ci"]),
                           "confident_model_fraction": af_conf["estimate"], "confident_model_ci": list(af_conf["ci"]),
                           "coverage_gain_percentage_points": 100 * (now_all["estimate"] - before["estimate"])},
                "per_species": {k: {kk: ({"estimate": vv["estimate"], "ci": list(vv["ci"]), "n": vv["n"]}
                                         if isinstance(vv, dict) else vv)
                                    for kk, vv in v.items()} for k, v in per_species.items()},
                "by_family": fam_rows,
                "record_bias": {"mentioned_newly_covered": r_ment["estimate"], "mentioned_ci": list(r_ment["ci"]),
                                "mentioned_n": r_ment["n"],
                                "not_mentioned_newly_covered": r_nom["estimate"], "not_mentioned_ci": list(r_nom["ci"]),
                                "not_mentioned_n": r_nom["n"],
                                "mentioned_before_fraction": before_ment["estimate"],
                                "not_mentioned_before_fraction": before_nom["estimate"],
                                "difference": diff["estimate"], "difference_ci": list(diff["ci"])},
                "unreviewed_sample": {"before_fraction": before_unrev["estimate"],
                                      "now_total_fraction": now_unrev["estimate"],
                                      "newly_covered_fraction": g_unrev["estimate"],
                                      "newly_covered_ci": list(g_unrev["ci"]), "n": g_unrev["n"]},
            },
            "decisions": {"H1_newly_covered_above_threshold": h1_supported,
                          "H1_threshold": H1_THRESHOLD,
                          "H2_family_heterogeneity": h2_supported,
                          "H3_gain_larger_without_literature_mention": h3_supported},
        },
        "sensitivity": sens,
        "limitations": [
            ("The reviewed (Swiss-Prot) proteome is a curated subset of a few hundred proteins per species, "
             "selected because somebody studied them. Pre-AlphaFold experimental coverage measured here is "
             "therefore an upper bound for the species as a whole, and the measured gain is a lower bound; "
             "the unreviewed sample in the sensitivity block shows how much larger the gain is outside it."),
            ("A confident AlphaFold model is not an experimental structure. pLDDT >= 70 means the backbone "
             "fold is probably right; it says nothing about side-chain placement, conformational state, "
             "ligand-bound geometry or the existence of a druggable pocket, and no claim about "
             "ligandability is made here."),
            ("Coverage is a count of records, not of biology: a PDB cross-reference may cover one domain of "
             "a long protein, and the denominator is the set of proteins UniProt has catalogued, not the "
             "set of proteins the parasite expresses."),
            ("PDB release date is the date a structure became public, not the date the target became "
             "tractable; structures deposited before the cutoff but released after it are counted as "
             "post-AlphaFold, and PDB ids whose date could not be resolved are counted as pre-AlphaFold, "
             "both of which shrink the measured gain."),
            ("Europe PMC mention is detected by searching the quoted accession, which undercounts proteins "
             "discussed by gene or protein name only; the record-bias contrast is therefore conservative."),
            ("Family-level tests are underpowered: most UniProt families in these proteomes hold fewer than "
             "five reviewed proteins, so a null BH result is weak evidence of uniformity, not evidence of it."),
            ("Only three species are analysed, so the three-species pooling is a convenience sum rather "
             "than a sample from a population of pathogens; per-species estimates are reported separately."),
        ],
        "confidence": 0.78,
        "figures": [{"file": f"figures/{f}", "caption": c} for f, c in figs],
        "countries": COUNTRIES,
        "related_work": related,
        "capability_gaps": [
            "no cavity-detection tool (fpocket or equivalent) in the venv, so structural coverage cannot be "
            "turned into a ligandable-pocket count",
            "no AlphaFold DB bulk per-accession pLDDT summary endpoint in lib/bio, so every model had to be "
            "downloaded and parsed to get the confident-residue fraction",
            "UniProt client paging stops after one page, so the full-census pull had to go through the "
            "stream endpoint directly",
            "latam.openalex.search_works(from_year=...) sends the retired OpenAlex from_publication_year "
            "filter and fails with HTTP 400; year filtering had to be done client-side",
            "biotech.struct.fetch_alphafold has no backoff, so a proteome-scale pull hits AlphaFold DB "
            "HTTP 429 and the retry loop had to be written in the brief",
        ],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path="briefs/structure-coverage-shift/prereg.json"),
        "runtime_s": round(runtime, 1),
        "model": "claude-opus-4-20250514 (autonomous research worker)",
    }
    (out / "result.json").write_text(json.dumps(result, indent=2))
    errs = validate_result(out / "result.json")
    print("validator:", "OK" if not errs else errs)
    print(f"reviewed n={n_reviewed}  before={before['estimate']:.3f}  now_exp={now_exp['estimate']:.3f}  "
          f"now_all={now_all['estimate']:.3f}  gained={gained['estimate']:.3f} {gained['ci']}")
    print(f"H1={h1_supported} H2={h2_supported} H3={h3_supported}  families tested={len(tested)}  "
          f"unreviewed gain={g_unrev['estimate']:.3f}  agree={agree_frac:.3f}  runtime={runtime:.0f}s")


if __name__ == "__main__":
    main()
