#!/usr/bin/env python3
"""Do ESM-2 embeddings beat sequence identity at grouping Trypanosoma cruzi / Leishmania drug targets?

Pre-registered in briefs/esm-embeddings-vs-identity/prereg.json (written before this file).

Design in one line: for every unordered pair of ChEMBL single-protein targets of T. cruzi and
Leishmania spp. that carries a UniProt protein-family annotation, score the pair twice -- mean-pooled
ESM-2 cosine similarity and global-alignment percent identity -- and compare how well each score
separates same-family from different-family pairs (ROC AUC), with a bootstrap that resamples PROTEINS
because pairs are not independent.

Run: .venv/bin/python briefs/esm-embeddings-vs-identity/analysis.py --out briefs/esm-embeddings-vs-identity
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "lib"))

from bio.chembl import ChEMBL                    # noqa: E402
from bio.targets import UniProt                  # noqa: E402
from biotech import embed, stats                 # noqa: E402
from latam import plot                           # noqa: E402
from latam.capsule import capsule                # noqa: E402
from latam.openalex import search_works, verify_citations  # noqa: E402
from sklearn.metrics import roc_auc_score, roc_curve        # noqa: E402

# --- fixed parameters, all declared in prereg.json -------------------------------------------------
SEED = 20261016
N_BOOT = 2000
N_PERM = 1000
GAP_OPEN = -10
GAP_EXTEND = -1
MIN_FAMILY_SIZE_SENS = 4          # planned sensitivity: families with >= 4 members
KMER_K = 3
MODEL_PRIMARY = "esm2_t12_35M_UR50D"
MODEL_LARGE = "esm2_t30_150M_UR50D"

# Pre-declared species list (prereg data_plan step 1). ChEMBL stores organism as a free-text string, so a
# fixed list of exact strings is the only reproducible filter; "Leishmania" is not a queryable prefix.
SPECIES = ["Trypanosoma cruzi", "Leishmania donovani", "Leishmania major", "Leishmania infantum",
           "Leishmania infantum JPCM5", "Leishmania mexicana", "Leishmania mexicana mexicana",
           "Leishmania amazonensis", "Leishmania braziliensis", "Leishmania tarentolae",
           "Leishmania tropica", "Leishmania panamensis", "Leishmania guyanensis",
           "Leishmania chagasi", "Leishmania aethiopica"]


# --------------------------------------------------------------------------- data pull
def pull_targets(chembl, log):
    """ChEMBL single-protein targets for the pre-declared species list.

    bio.chembl.targets_for_organism() sends `target_organism`, which the target endpoint silently
    ignores (it returns all 18k targets), so the documented `organism` filter is used directly.
    """
    rows = []
    for sp in SPECIES:
        recs = None
        for attempt in range(4):              # the ChEMBL API returns intermittent 500s under load
            try:
                recs = chembl._page("target", "targets", organism=sp,
                                    target_type="SINGLE PROTEIN", limit=100, max_records=1000)
                break
            except RuntimeError as e:
                log.append(f"ChEMBL retry {attempt + 1} for {sp}: {str(e)[:80]}")
                time.sleep(5 * (attempt + 1))
        if recs is None:
            log.append(f"ChEMBL FAILED for {sp}")
            continue
        for x in recs:
            accs = [c.get("accession") for c in (x.get("target_components") or []) if c.get("accession")]
            classes = []
            for c in (x.get("target_components") or []):
                for pc in (c.get("protein_classifications") or []):
                    if pc.get("protein_classification_id") is not None:
                        classes.append(pc["protein_classification_id"])
            rows.append({"chembl_id": x.get("target_chembl_id"), "organism": x.get("organism"),
                         "pref_name": x.get("pref_name"), "accessions": accs,
                         "chembl_class_ids": classes})
    return rows


def family_from_entry(entry):
    """UniProt curated family annotation: the first sentence of the SIMILARITY comment."""
    for c in (entry.get("comments") or []):
        if c.get("commentType") != "SIMILARITY":
            continue
        for t in (c.get("texts") or []):
            v = (t.get("value") or "").strip()
            if not v:
                continue
            first = v.split(". ")[0].strip().rstrip(".")
            first = re.sub(r"^belongs to the\s+", "", first, flags=re.I)
            first = re.sub(r"\s+", " ", first).lower()
            return first or None
    return None


def ec_numbers(entry):
    """EC numbers declared anywhere in the protein description (recommended / alternative / submitted)."""
    pd = entry.get("proteinDescription") or {}
    out = []
    for key in ("recommendedName", "submissionNames", "alternativeNames"):
        v = pd.get(key)
        for x in (v if isinstance(v, list) else ([v] if v else [])):
            out += [d.get("value") for d in (x.get("ecNumbers") or []) if d.get("value")]
    return sorted(set(out))


def ec_subsubclasses(ecs):
    """EC codes collapsed to class.subclass.sub-subclass ('1.8.1.12' and '1.8.1.-' both -> '1.8.1')."""
    out = set()
    for e in ecs:
        parts = e.split(".")
        if len(parts) >= 3 and all(p.isdigit() for p in parts[:3]):
            out.add(".".join(parts[:3]))
    return out


def go_molecular_functions(entry):
    """GO molecular-function term IDs from the UniProt cross-references (GoTerm values start 'F:')."""
    out = set()
    for x in (entry.get("uniProtKBCrossReferences") or []):
        if x.get("database") != "GO" or not x.get("id"):
            continue
        for p in (x.get("properties") or []):
            if p.get("key") == "GoTerm" and str(p.get("value", "")).startswith("F:"):
                out.add(x["id"])
    return sorted(out)


def pull_uniprot(accs, log):
    """UniProt entries for a list of accessions, batched; returns {accession: entry} and failures."""
    up = UniProt()
    found = {}
    batch = 100
    for i in range(0, len(accs), batch):
        chunk = accs[i:i + batch]
        q = " OR ".join(f"accession:{a}" for a in chunk)
        try:
            res = up.search(q, size=500, max_records=500)
        except RuntimeError as e:
            log.append(f"UniProt batch {i} failed: {str(e)[:80]}")
            continue
        for e in res:
            a = e.get("primaryAccession")
            if a:
                found[a] = e
    missing = [a for a in accs if a not in found]
    return found, missing, up


# --------------------------------------------------------------------------- scores
def align_identity_matrix(seqs, log):
    """Pairwise percent identity from biotite global alignment (BLOSUM62, affine gaps)."""
    from biotite.sequence import ProteinSequence
    from biotite.sequence.align import SubstitutionMatrix, align_optimal, get_sequence_identity

    alpha = set("ACDEFGHIKLMNPQRSTVWYBZX")
    ps = [ProteinSequence("".join(c if c in alpha else "X" for c in s)) for s in seqs]
    mat = SubstitutionMatrix.std_protein_matrix()
    n = len(ps)
    out = np.full((n, n), np.nan, float)
    np.fill_diagonal(out, 1.0)
    t0 = time.time()
    for i, j in combinations(range(n), 2):
        aln = align_optimal(ps[i], ps[j], mat, gap_penalty=(GAP_OPEN, GAP_EXTEND),
                            terminal_penalty=False, max_number=1)[0]
        v = float(get_sequence_identity(aln, mode="shortest"))
        out[i, j] = out[j, i] = v
    log.append(f"alignment of {n * (n - 1) // 2} pairs took {time.time() - t0:.1f}s")
    return out


def kmer_identity_matrix(seqs):
    """Alignment-free control: cosine between 3-mer count profiles."""
    vocab = {}
    rows = []
    for s in seqs:
        c = Counter(s[i:i + KMER_K] for i in range(len(s) - KMER_K + 1))
        for k in c:
            vocab.setdefault(k, len(vocab))
        rows.append(c)
    m = np.zeros((len(seqs), len(vocab)), np.float32)
    for r, c in enumerate(rows):
        for k, v in c.items():
            m[r, vocab[k]] = v
    norm = np.linalg.norm(m, axis=1, keepdims=True)
    norm[norm == 0] = 1.0
    unit = m / norm
    return (unit @ unit.T).astype(float)


# --------------------------------------------------------------------------- pair-level evaluation
def pair_arrays(idx, same, s_a, s_b, mask=None):
    """Scores and labels for all unordered pairs among protein positions `idx` (distinct originals).

    `mask` is an optional boolean matrix over original protein indices; only pairs it marks True are
    kept. It is applied on the original indices, so a bootstrap resample keeps the same pair-eligibility
    rule as the point estimate (used for the within-genus analysis, which is a pair filter, not a
    protein filter).
    """
    k = len(idx)
    ia, ib = np.triu_indices(k, 1)
    a = np.asarray(idx)[ia]
    b = np.asarray(idx)[ib]
    keep = a != b
    if mask is not None:
        keep = keep & mask[a, b]
    a, b = a[keep], b[keep]
    return s_a[a, b], s_b[a, b], same[a, b]


def auc_pair(ya, yb, lab):
    """(AUC of score a, AUC of score b, delta). NaN if the labels are degenerate."""
    if lab.sum() == 0 or lab.sum() == len(lab):
        return np.nan, np.nan, np.nan
    aa = float(roc_auc_score(lab, ya))
    ab = float(roc_auc_score(lab, yb))
    return aa, ab, aa - ab


def evaluate(idx_all, same, s_esm, s_base, n_boot=N_BOOT, seed=SEED, mask=None):
    """Point estimates plus protein-level bootstrap CIs for both AUCs and their difference.

    The three bootstrap_ci calls are seeded identically and therefore see identical resamples; the
    per-resample triple is memoised so the pair arrays are built once per resample rather than three
    times. This is a speed change only: every number is what three independent calls would give.
    """
    ye, yb, lab = pair_arrays(idx_all, same, s_esm, s_base, mask)
    a_esm, a_base, delta = auc_pair(ye, yb, lab)
    memo = {}

    def triple(sample):
        key = tuple(sample)
        v = memo.get(key)
        if v is None:
            y1, y2, l2 = pair_arrays(sample, same, s_esm, s_base, mask)
            v = memo[key] = auc_pair(y1, y2, l2)
        return v

    def mk(which):
        def f(sample):
            return triple(sample)[which]
        return f

    boots = {name: stats.bootstrap_ci(list(idx_all), mk(w), n_boot=n_boot, seed=seed)
             for name, w in (("esm", 0), ("base", 1), ("delta", 2))}
    return {"auc_esm": a_esm, "auc_base": a_base, "delta_auc": delta,
            "ci_esm": boots["esm"]["ci"], "ci_base": boots["base"]["ci"], "ci_delta": boots["delta"]["ci"],
            "n_proteins": len(idx_all), "n_pairs": int(len(lab)), "n_same_family": int(lab.sum()),
            "method": boots["delta"]["method"], "n_valid": boots["delta"]["n_valid"],
            "scores": (ye, yb, lab)}


def permutation_auc(idx_all, fams, s_esm, s_base, seed=SEED, n_perm=N_PERM):
    """Chance level: shuffle family labels across proteins, keeping the family-size profile."""
    rng = np.random.default_rng(seed)
    fams = list(fams)
    n = len(fams)
    ye, yb, lab = pair_arrays(idx_all, _same_matrix(fams), s_esm, s_base)
    obs_e, obs_b, _ = auc_pair(ye, yb, lab)
    ge = gb = 0
    for _ in range(n_perm):
        perm = list(rng.permutation(n))
        shuffled = [fams[p] for p in perm]
        y1, y2, l2 = pair_arrays(idx_all, _same_matrix(shuffled), s_esm, s_base)
        e, b, _ = auc_pair(y1, y2, l2)
        ge += (not np.isnan(e)) and e >= obs_e
        gb += (not np.isnan(b)) and b >= obs_b
    return {"p_esm": (ge + 1) / (n_perm + 1), "p_base": (gb + 1) / (n_perm + 1),
            "n_perm": n_perm, "seed": seed}


def _same_matrix(fams):
    f = np.asarray(fams, dtype=object)
    return (f[:, None] == f[None, :])


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    log = []

    # ---- 1. ChEMBL targets -------------------------------------------------------------------
    chembl = ChEMBL(sleep=0.2)
    targets = pull_targets(chembl, log)
    n_targets = len(targets)
    accs = sorted({a for t in targets for a in t["accessions"]})
    acc_to_target = {}
    for t in targets:
        for a in t["accessions"]:
            acc_to_target.setdefault(a, t)
    n_targets_no_acc = sum(1 for t in targets if not t["accessions"])

    # ---- 2. UniProt sequences + family annotation --------------------------------------------
    entries, missing, up = pull_uniprot(accs, log)
    recs = []
    n_no_family = n_no_sequence = 0
    for a in accs:
        e = entries.get(a)
        if e is None:
            continue
        seq = ((e.get("sequence") or {}).get("value") or "").strip().upper()
        fam = family_from_entry(e)
        if not seq:
            n_no_sequence += 1
            continue
        if not fam:
            n_no_family += 1
            continue
        pfam = sorted({x.get("id") for x in (e.get("uniProtKBCrossReferences") or [])
                       if x.get("database") == "Pfam" and x.get("id")})
        tgt = acc_to_target[a]
        recs.append({"accession": a, "sequence": seq, "length": len(seq), "family": fam,
                     "organism": tgt["organism"], "genus": tgt["organism"].split()[0],
                     "chembl_id": tgt["chembl_id"], "pref_name": tgt["pref_name"],
                     "reviewed": e.get("entryType", ""), "chembl_class_ids": tgt["chembl_class_ids"],
                     "pfam": pfam, "ec": ec_numbers(e), "go_mf": go_molecular_functions(e)})

    # Deduplicate identical sequences (the same protein curated under two accessions would otherwise
    # create a guaranteed-positive, guaranteed-identical pair).
    seen, dedup, n_dup_seq = set(), [], 0
    for r in sorted(recs, key=lambda r: r["accession"]):
        if r["sequence"] in seen:
            n_dup_seq += 1
            continue
        seen.add(r["sequence"])
        dedup.append(r)
    recs = dedup

    # Families with a single member contribute no positive pair but every one of their pairs is a
    # negative; they are kept (they are real negatives) -- the family-size sensitivity removes them.
    fams = [r["family"] for r in recs]
    fam_sizes = Counter(fams)
    n_proteins = len(recs)
    n_families = len(fam_sizes)
    n_singleton_families = sum(1 for f, c in fam_sizes.items() if c == 1)

    # ---- 3. scores ---------------------------------------------------------------------------
    seqs = [r["sequence"] for r in recs]
    emb = embed.embed(seqs, model=MODEL_PRIMARY)
    s_esm = embed.similarity_matrix(emb["embeddings"]).astype(float)
    n_truncated = int(emb["n_truncated"])
    trunc_acc = [recs[t["index"]]["accession"] for t in emb["truncated"]]

    trunc_seqs = [s[:embed.MAX_LEN] for s in seqs]      # identity on exactly what ESM-2 saw
    s_id = align_identity_matrix(trunc_seqs, log)
    s_kmer = kmer_identity_matrix(trunc_seqs)

    same = _same_matrix(fams)
    idx_all = list(range(n_proteins))

    # ---- 4. primary estimate -----------------------------------------------------------------
    primary = evaluate(idx_all, same, s_esm, s_id)
    perm = permutation_auc(idx_all, fams, s_esm, s_id)
    ye, yb, lab = primary["scores"]
    decision_met = bool(primary["ci_delta"][0] > 0)
    identity_better = bool(primary["ci_delta"][1] < 0)

    # ---- 5. sensitivity ----------------------------------------------------------------------
    sens = []
    forest = [{"label": f"primary ({MODEL_PRIMARY})", "delta": primary["delta_auc"],
               "ci": primary["ci_delta"], "n": n_proteins}]

    # S1: larger model
    emb_l = embed.embed(seqs, model=MODEL_LARGE)
    s_esm_l = embed.similarity_matrix(emb_l["embeddings"]).astype(float)
    r_large = evaluate(idx_all, same, s_esm_l, s_id)
    sens.append({"what": f"Larger protein language model ({MODEL_LARGE}, {emb_l['dim']} dims) in place of "
                         f"{MODEL_PRIMARY}, same pair set",
                 "result": (f"delta_auc = {r_large['delta_auc']:.3f} "
                            f"(95% CI {r_large['ci_delta'][0]:.3f} to {r_large['ci_delta'][1]:.3f}); "
                            f"AUC(ESM-2 150M) = {r_large['auc_esm']:.3f} vs AUC(identity) = "
                            f"{r_large['auc_base']:.3f}"),
                 "holds": bool(np.sign(r_large["delta_auc"]) == np.sign(primary["delta_auc"])),
                 "evidential": True,
                 "delta_auc": r_large["delta_auc"], "ci": list(r_large["ci_delta"]),
                 "auc_esm": r_large["auc_esm"], "auc_identity": r_large["auc_base"]})
    forest.append({"label": f"150M model", "delta": r_large["delta_auc"], "ci": r_large["ci_delta"],
                   "n": n_proteins})

    # S2: families with >= 4 members. Feasibility is reported explicitly: the threshold was fixed in the
    # pre-registration without a family-size histogram, and on this target set it is dead on arrival.
    size_hist = {int(k): int(v) for k, v in sorted(Counter(fam_sizes.values()).items())}
    n_proteins_by_threshold = {int(t): int(sum(c for c in fam_sizes.values() if c >= t))
                               for t in (2, 3, 4, 5)}
    keep2 = [i for i in idx_all if fam_sizes[fams[i]] >= MIN_FAMILY_SIZE_SENS]
    if len(keep2) >= 6 and len(set(fams[i] for i in keep2)) >= 2:
        r2 = evaluate(keep2, same, s_esm, s_id)
        sens.append({"what": f"Restricted to protein families with at least {MIN_FAMILY_SIZE_SENS} members "
                             f"among the analysed proteins",
                     "result": (f"{len(keep2)} proteins in {len(set(fams[i] for i in keep2))} families; "
                                f"delta_auc = {r2['delta_auc']:.3f} (95% CI {r2['ci_delta'][0]:.3f} to "
                                f"{r2['ci_delta'][1]:.3f})"),
                     "holds": bool(np.sign(r2["delta_auc"]) == np.sign(primary["delta_auc"])),
                     "evidential": True,
                     "delta_auc": r2["delta_auc"], "ci": list(r2["ci_delta"]), "n_proteins": len(keep2)})
        forest.append({"label": f">={MIN_FAMILY_SIZE_SENS}-member families", "delta": r2["delta_auc"],
                       "ci": r2["ci_delta"], "n": len(keep2)})
    else:
        sens.append({"what": f"Pre-registered: restricted to protein families with at least "
                             f"{MIN_FAMILY_SIZE_SENS} members",
                     "result": (f"not evaluated: only {len(keep2)} proteins qualify "
                                f"(family-size histogram, size: n_families = {size_hist}), too few to form "
                                f"a pair set with both classes present. The threshold was fixed in the "
                                f"pre-registration without a feasibility count; the feasible version of "
                                f"the same check is reported in the next entry"),
                     "holds": False, "evidential": False, "n_proteins": len(keep2)})

    # S2b (post-hoc, declared): the feasible version of the same idea -- drop singleton families, which
    # contribute only negative pairs, and keep every family with at least 2 members.
    keep2b = [i for i in idx_all if fam_sizes[fams[i]] >= 2]
    r2b = evaluate(keep2b, same, s_esm, s_id)
    sens.append({"what": "Post-hoc replacement for the infeasible >=4-member check: restricted to families "
                         "with at least 2 analysed members, i.e. every singleton family dropped so that "
                         "each retained protein can form at least one positive pair",
                 "result": (f"{len(keep2b)} proteins in "
                            f"{len(set(fams[i] for i in keep2b))} families, {r2b['n_pairs']} pairs "
                            f"({r2b['n_same_family']} same-family); delta_auc = {r2b['delta_auc']:.3f} "
                            f"(95% CI {r2b['ci_delta'][0]:.3f} to {r2b['ci_delta'][1]:.3f}); "
                            f"AUC(ESM-2) = {r2b['auc_esm']:.3f} vs AUC(identity) = {r2b['auc_base']:.3f}"),
                 "holds": bool(np.sign(r2b["delta_auc"]) == np.sign(primary["delta_auc"])),
                 "evidential": True,
                 "delta_auc": r2b["delta_auc"], "ci": list(r2b["ci_delta"]), "n_proteins": len(keep2b)})
    forest.append({"label": ">=2-member families", "delta": r2b["delta_auc"], "ci": r2b["ci_delta"],
                   "n": len(keep2b)})

    # S3: drop truncated proteins
    trunc_set = {t["index"] for t in emb["truncated"]}
    keep3 = [i for i in idx_all if i not in trunc_set]
    r3 = evaluate(keep3, same, s_esm, s_id)
    sens.append({"what": f"Dropped the {n_truncated} protein(s) longer than {embed.MAX_LEN} residues, where "
                         f"embed() truncates and the embedding represents only the N-terminal fragment",
                 "result": (f"{len(keep3)} proteins retained; delta_auc = {r3['delta_auc']:.3f} "
                            f"(95% CI {r3['ci_delta'][0]:.3f} to {r3['ci_delta'][1]:.3f})"),
                 "holds": bool(np.sign(r3["delta_auc"]) == np.sign(primary["delta_auc"])),
                 "evidential": True,
                 "delta_auc": r3["delta_auc"], "ci": list(r3["ci_delta"]), "n_proteins": len(keep3)})
    forest.append({"label": "no truncated proteins", "delta": r3["delta_auc"], "ci": r3["ci_delta"],
                   "n": len(keep3)})

    # S4: within-genus pairs only (drops the Trypanosoma x Leishmania orthologue-rich block).
    # The pre-registered quantity is ALL within-genus pairs pooled, so the cross-genus pairs are removed
    # with a pair mask and every protein is retained; the per-genus blocks are reported alongside it as a
    # breakdown, not as a substitute (the first version of this analysis reported only the larger block).
    genus = [r["genus"] for r in recs]
    gmask = _same_matrix(genus)
    by_genus = defaultdict(list)
    for i, g in enumerate(genus):
        by_genus[g].append(i)
    r4 = evaluate(idx_all, same, s_esm, s_id, mask=gmask)
    blocks = []
    for g, members in sorted(by_genus.items()):
        sub = evaluate(members, same, s_esm, s_id) if (
            len(members) >= 4 and len(set(fams[i] for i in members)) >= 2) else None
        n_pos = int(_same_matrix([fams[i] for i in members])[np.triu_indices(len(members), 1)].sum())
        blocks.append({"genus": g, "n_proteins": len(members), "n_same_family_pairs": n_pos,
                       "n_pairs": sub["n_pairs"] if sub else None,
                       "delta_auc": sub["delta_auc"] if sub else None,
                       "ci": list(sub["ci_delta"]) if sub else None,
                       "estimable": bool(sub is not None and not np.isnan(sub["delta_auc"]))})
    block_txt = "; ".join(
        (f"{b['genus']}: {b['n_proteins']} proteins, {b['n_pairs']} pairs, "
         f"delta_auc = {b['delta_auc']:.3f} (95% CI {b['ci'][0]:.3f} to {b['ci'][1]:.3f})")
        if b["estimable"] else
        f"{b['genus']}: {b['n_proteins']} proteins, {b['n_same_family_pairs']} same-family pairs, "
        f"not separately estimable"
        for b in blocks)
    sens.append({"what": "Cross-genus orthologue confound: all pairs spanning Trypanosoma x Leishmania "
                         "dropped, estimate recomputed on the pooled within-genus pairs of both genera "
                         "(the pre-registered quantity)",
                 "result": (f"{r4['n_proteins']} proteins, {r4['n_pairs']} within-genus pairs "
                            f"({r4['n_same_family']} same-family); delta_auc = {r4['delta_auc']:.3f} "
                            f"(95% CI {r4['ci_delta'][0]:.3f} to {r4['ci_delta'][1]:.3f}); "
                            f"AUC(ESM-2) = {r4['auc_esm']:.3f} vs AUC(identity) = {r4['auc_base']:.3f}. "
                            f"Per-genus breakdown -- {block_txt}"),
                 "holds": bool(np.sign(r4["delta_auc"]) == np.sign(primary["delta_auc"])),
                 "evidential": True,
                 "delta_auc": r4["delta_auc"], "ci": list(r4["ci_delta"]),
                 "n_proteins": r4["n_proteins"], "n_pairs": r4["n_pairs"], "by_genus": blocks})
    forest.append({"label": "within-genus pairs only", "delta": r4["delta_auc"], "ci": r4["ci_delta"],
                   "n": r4["n_proteins"]})

    # S5 (triangulation): second label sets, scored on the same two scores.
    # DEVIATION from prereg, recorded in result["prereg_deviations"]: the pre-registered second label
    # source was ChEMBL protein_classifications, but the ChEMBL target endpoint does not inline that
    # field (confirmed: target_components carries only accession, description, synonyms and xrefs), so
    # every analysed protein has an empty ChEMBL class list. Pfam domain membership from the UniProt
    # cross-references already retrieved is used instead: it is produced by the InterPro consortium from
    # profile HMMs, i.e. a different method and a different curation group from the UniProt SIMILARITY
    # comment, which is what the triangulation requirement asks for.
    # The pre-registered source (ChEMBL protein_classifications) is not inlined by the ChEMBL target
    # endpoint and is empty for every analysed protein. The first version of this analysis substituted
    # Pfam domain membership, which turned out to agree with the UniProt family label on every single
    # pair -- a restatement of the primary partition, not a second opinion. This revision adds two label
    # sets built from annotation of the catalysed reaction rather than of sequence family, keeps the Pfam
    # check as a descriptive label-quality control, and reports each label set's pair-level agreement
    # with the primary labels so the reader can see how independent each one actually is.
    n_chembl_class_missing = sum(1 for r in recs if not r["chembl_class_ids"])
    _ut = np.triu_indices(n_proteins, 1)
    n_all_pairs = int(len(_ut[0]))

    def shared_matrix(sets):
        """Boolean same-label matrix: two proteins share a label if their annotation sets intersect."""
        m = np.zeros((n_proteins, n_proteins), bool)
        for i in idx_all:
            for j in idx_all:
                if i != j and sets[i] and sets[j]:
                    m[i, j] = bool(sets[i] & sets[j])
        return m

    pfam_sets = [set(r["pfam"]) for r in recs]
    ec_sets = [ec_subsubclasses(r["ec"]) for r in recs]
    go_sets = [set(r["go_mf"]) for r in recs]
    same_pfam, same_ec, same_go = shared_matrix(pfam_sets), shared_matrix(ec_sets), shared_matrix(go_sets)
    n_pfam_pos = int(same_pfam[_ut].sum())
    n_label_agreement = int((same_pfam[_ut] == same[_ut]).sum())
    n_no_pfam = sum(1 for s in pfam_sets if not s)
    n_no_ec = sum(1 for s in ec_sets if not s)
    n_no_go = sum(1 for s in go_sets if not s)

    label_checks = [
        ("ec", ec_sets, same_ec, True,
         "EC sub-subclass (class.subclass.sub-subclass, so 1.8.1.12 and 1.8.1.- both count as 1.8.1) "
         "from the UniProt protein description: two proteins share a label if they catalyse reactions "
         "of the same EC sub-subclass. Enzyme classification describes the reaction, not the sequence "
         "family, so unlike Pfam it is not a restatement of the primary labels"),
        ("go_mf", go_sets, same_go, True,
         "Shared GO molecular-function term from the UniProt GO cross-references: two proteins share a "
         "label if any molecular-function term is common to both. Function-based and deliberately "
         "coarser than family, so generic terms such as ATP binding link proteins across families"),
        ("pfam", pfam_sets, same_pfam, False,
         "Shared Pfam domain membership (InterPro profile HMMs, via UniProt cross-references). Retained "
         "from the first version of this analysis as a label-quality control only: Pfam families are "
         "themselves sequence-similarity constructs, and on this set they reproduce the UniProt family "
         "partition exactly, so this check carries no independent evidence about delta_auc and is "
         "excluded from the count of sensitivities that hold"),
    ]
    triangulation = {}
    for name, sets, mat, evidential, descr in label_checks:
        keep = [i for i in idx_all if sets[i]]
        n_pos = int(mat[_ut].sum())
        agree = int((mat[_ut] == same[_ut]).sum())
        stem = (f"{len(keep)} of {n_proteins} proteins carry this annotation; the label set marks "
                f"{n_pos} pairs as same-label against {primary['n_same_family']} under the UniProt "
                f"family label, and the two label sets give the same verdict on {agree} of "
                f"{n_all_pairs} pairs")
        if len(keep) >= 6 and n_pos >= 3:
            r5 = evaluate(keep, mat, s_esm, s_id)
            triangulation[name] = {"n_proteins": len(keep), "n_same_label_pairs": n_pos,
                                   "n_pairs_agreeing_with_uniprot_family": agree,
                                   "auc_esm": r5["auc_esm"], "auc_identity": r5["auc_base"],
                                   "delta_auc": r5["delta_auc"], "ci": list(r5["ci_delta"])}
            sens.append({"what": f"Triangulation, label set {len(triangulation)} of 3: {descr}",
                         "result": (f"{stem}; AUC(ESM-2) = {r5['auc_esm']:.3f}, AUC(identity) = "
                                    f"{r5['auc_base']:.3f}, delta_auc = {r5['delta_auc']:.3f} "
                                    f"(95% CI {r5['ci_delta'][0]:.3f} to {r5['ci_delta'][1]:.3f})"),
                         "holds": bool(np.sign(r5["delta_auc"]) == np.sign(primary["delta_auc"])),
                         "evidential": evidential,
                         "delta_auc": r5["delta_auc"], "ci": list(r5["ci_delta"]),
                         "auc_esm": r5["auc_esm"], "auc_identity": r5["auc_base"],
                         "n_proteins": len(keep)})
            forest.append({"label": {"ec": "EC-reaction labels", "go_mf": "GO function labels",
                                     "pfam": "Pfam labels (descriptive)"}[name],
                           "delta": r5["delta_auc"], "ci": r5["ci_delta"], "n": len(keep)})
        else:
            triangulation[name] = {"n_proteins": len(keep), "n_same_label_pairs": n_pos,
                                   "n_pairs_agreeing_with_uniprot_family": agree, "estimable": False}
            sens.append({"what": f"Triangulation, label set {len(triangulation)} of 3: {descr}",
                         "result": f"not evaluated: {stem}, which is too few to estimate an AUC",
                         "holds": False, "evidential": False, "n_proteins": len(keep)})

    # S6: alignment-free baseline
    r6 = evaluate(idx_all, same, s_esm, s_kmer)
    sens.append({"what": f"Alternative baseline: {KMER_K}-mer composition cosine instead of "
                         f"global-alignment percent identity",
                 "result": (f"AUC({KMER_K}-mer) = {r6['auc_base']:.3f}; delta_auc vs ESM-2 = "
                            f"{r6['delta_auc']:.3f} (95% CI {r6['ci_delta'][0]:.3f} to "
                            f"{r6['ci_delta'][1]:.3f})"),
                 "holds": bool(np.sign(r6["delta_auc"]) == np.sign(primary["delta_auc"])),
                 "evidential": True,
                 "delta_auc": r6["delta_auc"], "ci": list(r6["ci_delta"]), "auc_kmer": r6["auc_base"]})
    forest.append({"label": f"{KMER_K}-mer baseline", "delta": r6["delta_auc"], "ci": r6["ci_delta"],
                   "n": n_proteins})

    # Only checks that can bear on the headline are counted: an analysis that could not be estimated, and
    # a label set that reproduces the primary partition exactly, are reported but carry no evidence.
    evidential = [s for s in sens if s.get("evidential")]
    n_sens_hold = sum(1 for s in evidential if s["holds"])
    n_sens_evidential = len(evidential)

    # ---- 6. figures --------------------------------------------------------------------------
    import matplotlib.pyplot as plt
    plot.style()
    figs = []

    fpr_e, tpr_e, _ = roc_curve(lab, ye)
    fpr_b, tpr_b, _ = roc_curve(lab, yb)
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    ax.plot(fpr_e, tpr_e, color=plot.SERIES[0],
            label=f"ESM-2 35M cosine (AUC {primary['auc_esm']:.3f})")
    ax.plot(fpr_b, tpr_b, color=plot.SERIES[1],
            label=f"global-alignment identity (AUC {primary['auc_base']:.3f})")
    ax.plot([0, 1], [0, 1], color=plot.MUTED, lw=1, ls="--", label="chance")
    ax.set_xlabel("false positive rate (different-family pairs called same-family)")
    ax.set_ylabel("true positive rate (same-family pairs recovered)")
    ax.set_title(f"Same-family recovery, {n_proteins} ChEMBL targets, {primary['n_pairs']} pairs")
    ax.legend(loc="lower right", fontsize=8)
    figs.append(("figures/roc.png", plot.save(fig, out / "figures/roc.png")))

    fig, ax = plt.subplots(figsize=(6.4, 0.42 * len(forest) + 1.8))
    ys = np.arange(len(forest))[::-1]
    for y, f in zip(ys, forest):
        lo, hi = f["ci"]
        ax.plot([lo, hi], [y, y], color=plot.SERIES[0] if f["label"].startswith("primary") else plot.INK2,
                lw=2.2 if f["label"].startswith("primary") else 1.4)
        ax.plot([f["delta"]], [y], "o", color=plot.SERIES[0] if f["label"].startswith("primary") else plot.INK2)
    ax.axvline(0, color=plot.SERIES[1], lw=1.2)
    ax.set_yticks(ys)
    ax.set_yticklabels([f"{f['label']} (n={f['n']})" for f in forest], fontsize=8)
    ax.set_xlabel("delta AUC = AUC(ESM-2 cosine) - AUC(sequence identity), 95% bootstrap CI over proteins")
    ax.set_title("Embedding advantage over identity, primary and sensitivity analyses")
    ax.grid(axis="x")
    figs.append(("figures/forest.png", plot.save(fig, out / "figures/forest.png")))

    fig, ax = plt.subplots(figsize=(5.4, 4.4))
    ax.scatter(yb[lab == 0] * 100, ye[lab == 0], s=9, alpha=0.35, color=plot.MUTED,
               label=f"different family (n={int((lab == 0).sum())})")
    ax.scatter(yb[lab == 1] * 100, ye[lab == 1], s=22, alpha=0.9, color=plot.SERIES[0],
               label=f"same family (n={int(lab.sum())})")
    ax.set_xlabel("global-alignment identity (%)")
    ax.set_ylabel("ESM-2 35M cosine similarity")
    ax.set_title("Each pair scored twice")
    ax.legend(loc="upper left", fontsize=8)
    figs.append(("figures/pairs.png", plot.save(fig, out / "figures/pairs.png")))

    # ---- 7. related work ---------------------------------------------------------------------
    queries = ["protein language model embeddings remote homology detection benchmark",
               "ESM-2 protein language model sequence representation function prediction",
               "Trypanosoma cruzi Leishmania drug target identification computational",
               "sequence identity versus embedding similarity protein family classification"]
    cands, seen_doi = [], set()
    for q in queries:
        for w in search_works(q, per_page=8):
            d = w.get("doi")
            if d and d not in seen_doi and w.get("title") and (w.get("year") or 0) >= 2015:
                seen_doi.add(d)
                cands.append(w)
    ver = verify_citations([{"doi": w["doi"], "title": w["title"]} for w in cands])
    ok = {v["doi"] for v in ver["verified"]}
    related = []
    for w in sorted(cands, key=lambda w: -(w.get("cited_by") or 0)):
        if w["doi"] in ok and len(related) < 5:
            related.append({"doi": w["doi"], "title": w["title"], "year": w["year"],
                            "authors": [a for a in (w.get("authors") or []) if a][:4],
                            "relevance": "benchmarking or applying protein language model embeddings "
                                         "against sequence-similarity baselines, or target informatics "
                                         "for trypanosomatid parasites"})

    # ---- 8. result.json ----------------------------------------------------------------------
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    status = "completed" if not np.isnan(primary["delta_auc"]) else "inconclusive"
    favoured = "sequence identity" if primary["delta_auc"] < 0 else "ESM-2 cosine"
    headline = ("ESM-2 embedding cosine beats alignment identity (interval entirely above zero)"
                if decision_met else
                ("alignment identity beats ESM-2 embedding cosine (interval entirely below zero)"
                 if identity_better else
                 "the pre-registered superiority hypothesis is not supported: the interval spans zero and "
                 f"the point estimate favours {favoured}"))

    key_findings = [
        {"claim": f"Difference in area under the ROC curve for the same-family versus different-family "
                  f"decision between ESM-2 ({MODEL_PRIMARY}) embedding cosine similarity and pairwise "
                  f"global-alignment sequence identity, on the same pair set: {headline}",
         "value": round(primary["delta_auc"], 4), "unit": "AUC difference",
         "ci": f"[{primary['ci_delta'][0]:.4f}, {primary['ci_delta'][1]:.4f}] 95%",
         "n": primary["n_proteins"], "method": primary["method"],
         "effect_size": f"delta AUC {primary['delta_auc']:+.3f} over {primary['n_pairs']} protein pairs "
                        f"({primary['n_same_family']} same-family)"},
        {"claim": "Area under the ROC curve for ESM-2 embedding cosine similarity recovering shared "
                  "protein family membership",
         "value": round(primary["auc_esm"], 4), "unit": "AUC",
         "ci": f"[{primary['ci_esm'][0]:.4f}, {primary['ci_esm'][1]:.4f}] 95%",
         "n": primary["n_proteins"],
         "method": f"ROC AUC over {primary['n_pairs']} pairs, bootstrap CI resampling proteins",
         "effect_size": f"permutation p = {perm['p_esm']:.4f} against shuffled family labels"},
        {"claim": "Area under the ROC curve for pairwise global-alignment sequence identity recovering "
                  "shared protein family membership",
         "value": round(primary["auc_base"], 4), "unit": "AUC",
         "ci": f"[{primary['ci_base'][0]:.4f}, {primary['ci_base'][1]:.4f}] 95%",
         "n": primary["n_proteins"],
         "method": f"ROC AUC over {primary['n_pairs']} pairs, bootstrap CI resampling proteins",
         "effect_size": f"permutation p = {perm['p_base']:.4f} against shuffled family labels"},
        {"claim": "ChEMBL single-protein drug targets of Trypanosoma cruzi and Leishmania spp. that "
                  "resolved to a UniProt sequence with a curated protein-family annotation and entered "
                  "the pair set",
         "value": n_proteins, "unit": "proteins", "n": n_targets,
         "method": f"ChEMBL target.json target_type='SINGLE PROTEIN' over {len(SPECIES)} pre-declared "
                   f"organism strings, mapped to UniProt accessions",
         "effect_size": f"{n_families} distinct protein families, of which {n_singleton_families} have a "
                        f"single member"},
        {"claim": "Evidence-bearing sensitivity analyses in which the sign of the embedding-minus-identity "
                  "AUC difference is unchanged from the primary estimate. The denominator counts only "
                  "checks that could be estimated and that are not a restatement of the primary labels: "
                  "the infeasible >=4-member family check and the Pfam label set, which reproduces the "
                  "UniProt family partition on every pair, are reported but excluded",
         "value": n_sens_hold, "unit": "analyses", "n": n_sens_evidential,
         "method": f"sign agreement with the primary delta_auc across {n_sens_evidential} evidence-bearing "
                   f"sensitivity analyses of {len(sens)} reported"},
    ]

    prov = {"chembl": chembl.provenance(), "uniprot": up.provenance(),
            "esm_primary": {"model": MODEL_PRIMARY, "dim": emb["dim"], "from_cache": emb["from_cache"],
                            "computed": emb["computed"], "n_truncated": n_truncated,
                            "truncated_accessions": trunc_acc},
            "esm_large": {"model": MODEL_LARGE, "dim": emb_l["dim"], "from_cache": emb_l["from_cache"],
                          "computed": emb_l["computed"], "n_truncated": int(emb_l["n_truncated"])},
            "seed": SEED, "n_boot": N_BOOT, "n_perm": N_PERM, "log": log}

    result = {
        "slug": "esm-embeddings-vs-identity",
        "question": "For ChEMBL target proteins of Trypanosoma cruzi and Leishmania, do ESM-2 embedding "
                    "distances recover shared target family membership better than pairwise sequence "
                    "identity, measured as ROC AUC for the same-family versus different-family decision?",
        "status": status,
        "key_findings": key_findings,
        "data": {
            "sources": [
                {"name": "ChEMBL target endpoint", "query": "target.json?target_type=SINGLE PROTEIN&"
                 f"organism=<each of {len(SPECIES)} pre-declared Trypanosoma cruzi / Leishmania strings>",
                 "n_records": n_targets, "retrieved_at": now},
                {"name": "UniProtKB search", "query": "uniprotkb/search?query=accession:<batched ChEMBL "
                 "target component accessions>", "n_records": len(entries), "retrieved_at": now},
                {"name": "ESM-2 embeddings (fair-esm, local CPU)",
                 "query": f"{MODEL_PRIMARY} and {MODEL_LARGE}, mean-pooled, max {embed.MAX_LEN} residues",
                 "n_records": n_proteins, "retrieved_at": now},
            ],
            "n_records_analysed": primary["n_pairs"],
            "datasets": [
                {"key": "chembl", "title": "ChEMBL bioactivity database, REST API v2 (data release served "
                 "at www.ebi.ac.uk/chembl/api/data)", "url": "https://www.ebi.ac.uk/chembl/api/data",
                 "n_records": n_targets},
                {"key": "uniprot", "title": "UniProtKB, REST API (rest.uniprot.org), entries retrieved "
                 "2026-10-16", "url": "https://rest.uniprot.org", "n_records": len(entries)},
                {"key": "esm2", "title": f"ESM-2 pretrained weights {MODEL_PRIMARY} and {MODEL_LARGE} "
                 "(fair-esm 2.0.0)", "url": "https://github.com/facebookresearch/esm",
                 "n_records": n_proteins},
                {"key": "blosum62", "title": "BLOSUM62 substitution matrix via biotite 1.8.0 "
                 "align_optimal global alignment", "url": "https://www.biotite-python.org",
                 "n_records": primary["n_pairs"]},
            ],
            "counts": {
                "n_chembl_single_protein_targets": n_targets,
                "n_targets_without_accession": n_targets_no_acc,
                "n_unique_accessions": len(accs),
                "n_accessions_unresolved_in_uniprot": len(missing),
                "n_accessions_without_sequence_returned": n_no_sequence,
                "n_accessions_without_family_annotation": n_no_family,
                "n_duplicate_sequences_dropped": n_dup_seq,
                "n_proteins_analysed": n_proteins,
                "n_families": n_families,
                "n_singleton_families": n_singleton_families,
                "n_pairs": primary["n_pairs"],
                "n_same_family_pairs": primary["n_same_family"],
                "n_truncated_at_1022_residues": n_truncated,
                "n_proteins_without_chembl_protein_class": n_chembl_class_missing,
                "n_proteins_without_pfam_crossreference": n_no_pfam,
                "n_proteins_without_ec_number": n_no_ec,
                "n_proteins_without_go_molecular_function": n_no_go,
                "n_pfam_sharing_pairs": n_pfam_pos,
                "n_pairs_where_uniprot_and_pfam_labels_agree": n_label_agreement,
                "n_ec_sharing_pairs": triangulation["ec"]["n_same_label_pairs"],
                "n_pairs_where_uniprot_and_ec_labels_agree":
                    triangulation["ec"]["n_pairs_agreeing_with_uniprot_family"],
                "n_go_sharing_pairs": triangulation["go_mf"]["n_same_label_pairs"],
                "n_pairs_where_uniprot_and_go_labels_agree":
                    triangulation["go_mf"]["n_pairs_agreeing_with_uniprot_family"],
                "n_within_genus_pairs": r4["n_pairs"],
                "n_within_genus_same_family_pairs": r4["n_same_family"],
                "largest_family_size": max(fam_sizes.values()),
                "family_size_histogram": size_hist,
                "n_proteins_in_families_of_at_least": n_proteins_by_threshold,
                "median_sequence_length": int(np.median([r["length"] for r in recs])),
                "n_sensitivity_analyses": len(sens),
                "n_sensitivity_analyses_evidential": n_sens_evidential,
            },
            "triangulation": triangulation,
            "permutation": perm,
            "provenance": prov,
        },
        "sensitivity": sens,
        "limitations": [
            "ChEMBL target records are a record of what medicinal chemists chose to assay and publish, not "
            "of the parasite proteomes: the analysed set is a few dozen proteins, so the pair set is small "
            "and the bootstrap intervals are wide.",
            f"{n_singleton_families} of {n_families} families have exactly one member here, so most pairs "
            "are negatives and the positive class is dominated by a few large families; a single family "
            "can move the AUC.",
            "UniProt family annotations are themselves assigned by curators largely on the basis of "
            "sequence similarity, so the primary comparison asks whether embeddings reproduce a "
            "similarity-derived label better than similarity does, which gives the identity baseline a "
            "structural advantage. The EC-reaction and GO-molecular-function label sets are the control "
            "for this and they genuinely disagree with the family labels "
            f"({n_all_pairs - triangulation['ec']['n_pairs_agreeing_with_uniprot_family']} and "
            f"{n_all_pairs - triangulation['go_mf']['n_pairs_agreeing_with_uniprot_family']} of "
            f"{n_all_pairs} pairs respectively), but EC and GO annotations in UniProt are themselves "
            "frequently transferred between homologues, so they reduce the circularity rather than "
            "removing it. Shared Pfam membership removes none of it: it reproduces the family partition "
            f"on all {n_label_agreement} of {n_all_pairs} pairs.",
            "Mean-pooled embeddings discard positional information and the primary model has 35M "
            "parameters, 100-400x smaller than the models published emergent-structure claims come from; "
            "results here do not transfer to larger models beyond the one 150M sensitivity run.",
            f"{n_truncated} protein(s) exceed the 1022-residue ESM-2 limit and their embeddings represent "
            "only the N-terminal fragment; the identity baseline was computed on the same truncated "
            "sequences so the comparison is matched, but both scores are then about fragments.",
            "Cosine similarity between pooled embeddings is not homology and is not reported as such; the "
            "claim is strictly about recovering a curated family label.",
            f"Identifier mapping losses: {len(missing)} of {len(accs)} ChEMBL component accession(s) "
            f"failed to resolve in UniProt, {n_no_sequence} resolved to an entry that returned no "
            f"sequence, and {n_no_family} carry no SIMILARITY family annotation; all are excluded, so the "
            f"analysed set is {n_proteins} of {len(accs)} accessions.",
            "The pre-registered triangulation source (ChEMBL protein_classifications) is not exposed by "
            "the ChEMBL target endpoint, so EC-reaction, GO-molecular-function and Pfam label sets were "
            "substituted; this is a deviation from the plan and is listed in prereg_deviations.",
            "The three triangulation label sets are scored on the same 39 proteins and the same two "
            "similarity scores as the primary analysis, so they test the robustness of the comparison to "
            "the choice of ground truth, not to the choice of protein set; nothing here is an "
            "out-of-sample replication.",
        ],
        "confidence": 0.6,
        "figures": [
            {"file": "figures/roc.png",
             "caption": f"ROC curves for the same-family versus different-family decision over "
                        f"{primary['n_pairs']} protein pairs: ESM-2 {MODEL_PRIMARY} cosine similarity "
                        f"(AUC {primary['auc_esm']:.3f}) against global-alignment percent identity "
                        f"(AUC {primary['auc_base']:.3f})."},
            {"file": "figures/forest.png",
             "caption": "Difference in AUC (ESM-2 cosine minus sequence identity) for the primary estimate "
                        "and every estimable sensitivity analysis, pre-registered and post-hoc, with 95% "
                        "bootstrap intervals obtained by resampling proteins rather than pairs. The Pfam "
                        "row is a label-quality control, not independent evidence."},
            {"file": "figures/pairs.png",
             "caption": "Every analysed protein pair scored twice, by global-alignment identity (x) and "
                        "ESM-2 cosine similarity (y), coloured by whether the two proteins share a "
                        "curated UniProt family."},
        ],
        "countries": ["AR", "BO", "BR", "CL", "CO", "CR", "EC", "GT", "HN", "MX", "NI", "PA", "PE", "PY",
                      "SV", "UY", "VE"],
        "related_work": related,
        "capability_gaps": [
            "bio.chembl.ChEMBL.targets_for_organism sends target_organism=, which the ChEMBL target "
            "endpoint ignores, so it returns all ~18.5k targets instead of the organism's; the analysis "
            "had to call _page with organism= directly",
            "no HMM/profile search (HMMER, Pfam scan) in lib, so the only non-embedding homology baseline "
            "available is pairwise alignment identity, which is weaker than a profile method",
            "no orthology assignment source (OrthoDB, OMA, TriTrypDB) in lib, so the cross-genus "
            "orthologue confound could only be handled by dropping cross-genus pairs wholesale",
            "no ground-truth protein grouping in lib that is independent of sequence similarity (SCOP/CATH "
            "folds, Rhea/MetaCyc reactions, or ChEMBL component protein_classifications via a per-component "
            "endpoint); EC and GO annotations are the closest available and are themselves often "
            "transferred between homologues, which caps how far the circularity can be removed",
        ],
        "preregistered": True,
        "exploratory": False,
        "prereg_deviations": [
            "Planned sensitivity 5 named ChEMBL protein-classification labels as the independent second "
            "label set. The ChEMBL target endpoint does not inline target_component protein "
            f"classifications ({n_chembl_class_missing} of {n_proteins} analysed proteins returned an "
            "empty class list), and per-component lookups were not affordable inside the time budget "
            "given the intermittent HTTP 500s the endpoint was returning. Three substitutes built from "
            "the UniProt entries already retrieved are reported instead: EC sub-subclass, shared GO "
            "molecular-function term, and shared Pfam domain.",
            "Planned sensitivity 2 (families with at least 4 members) could not be estimated: only one "
            "family reaches 4 members in this target set, leaving too few proteins to form a pair set "
            "with both classes present. It is reported as holds=false rather than silently dropped, the "
            "family-size histogram is published in data.counts, and a post-hoc feasible version of the "
            "same check (families with at least 2 members) is reported alongside it.",
            "Corrected in revision: the first version of this analysis implemented planned sensitivity 4 "
            "('drop pairs that span the two genera and recompute on within-genus pairs only') as the "
            "single largest genus block, discarding the Trypanosoma block entirely; both reviewers "
            "flagged this as an undeclared deviation. The pre-registered quantity -- all within-genus "
            "pairs of both genera pooled, removing only the cross-genus pairs -- is now what the "
            "sensitivity reports, with the per-genus blocks given as a breakdown.",
            "Added in revision, not pre-registered: two label sets (EC sub-subclass, GO molecular "
            "function) and the >=2-member family check are post-hoc additions prompted by review. They "
            "are labelled as such; the primary estimate and its decision rule are unchanged.",
        ],
        "capsule": capsule(prereg_path=str(out / "prereg.json")),
        "runtime_s": round(time.time() - t_start, 1),
        "model": "claude-opus-5-5 (autonomous research worker)",
        "decision": {"rule": "95% protein-level bootstrap CI of delta_auc excludes 0",
                     "met": decision_met, "identity_better": identity_better,
                     "verdict": headline},
    }
    (out / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    print(json.dumps({"delta_auc": primary["delta_auc"], "ci": primary["ci_delta"],
                      "auc_esm": primary["auc_esm"], "auc_identity": primary["auc_base"],
                      "n_proteins": n_proteins, "n_pairs": primary["n_pairs"],
                      "n_same": primary["n_same_family"], "n_families": n_families,
                      "sens_hold": f"{n_sens_hold}/{n_sens_evidential} of {len(sens)}", "perm": perm,
                      "runtime_s": result["runtime_s"], "n_related": len(related)}, indent=1, default=str))
    for s in sens:
        print(" -", s["holds"], s["result"][:140])


if __name__ == "__main__":
    main()
