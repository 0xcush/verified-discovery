#!/usr/bin/env python3
"""Is neglected-disease chemistry exploring new scaffolds or recycling old ones?

Per-year Bemis-Murcko scaffold novelty in Trypanosoma cruzi bioactivity records against a
comparator arm (human kinases CDK2 / ABL1 / PIM1). Novelty falls mechanically as the cumulative
scaffold set grows, so the pre-registered primary statistic is the DIFFERENCE between the two
curves. Plan in prereg.json.

Revision after review (prereg.json is unchanged). The primary Theil-Sen slope of D(t) is still
the decision-rule number. Added, and labelled post-hoc in the output: an early/late level
contrast around the 2016 comparator flood, a drop-2016 recomputation, a PUBLICATION-only
recomputation, per-kinase gaps from a re-fetch that restores target_chembl_id, and
document-clustered within-year bands in place of iid Wilson intervals.

Run from the repo root:
    .venv/bin/python briefs/scaffold-novelty-over-time/analysis.py --out briefs/scaffold-novelty-over-time
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, "lib")

from bio.chembl import ChEMBL                      # noqa: E402
from bio.lit import EuropePMC                      # noqa: E402
from biotech import chem, stats                    # noqa: E402
from latam import plot                             # noqa: E402
from latam.brief import validate_result            # noqa: E402
from latam.capsule import capsule                  # noqa: E402
from latam.openalex import search_works            # noqa: E402

# ---------------------------------------------------------------- pre-registered constants
SEED = 20261016                  # single seed for every random draw in this script
YEAR_FROM, YEAR_TO = 2005, 2025  # analysis window
BURNIN_YEAR = YEAR_FROM - 1      # every dated record from this year and earlier seeds the prior set
N_BOOT = 10000
N_RAREFY = 25                    # rarefaction repeats (pre-registered)
N_DOC_BOOT = 1000                # within-year document-cluster bands on the curves figure
PAGE = 1000
N_THREADS = 4
FIELDS = ("molecule_chembl_id,canonical_smiles,document_chembl_id,document_year,pchembl_value,"
          "assay_type,target_chembl_id,standard_type")
# The original `only` projection returned null target_chembl_id and assay_type on some pages
# (cached). Adding assay_chembl_id changes the request and those fields come back populated.
REPAIR_FIELDS = FIELDS + ",assay_chembl_id"
# Post-hoc window cut, chosen after the series showed a comparator scaffold flood in 2016.
# Early includes 2016 (the year those scaffolds enter). Late is every later year.
FLOOD_YEAR = 2016
LATE_FROM = 2017
KINASES = (("CDK2", "CHEMBL301"), ("ABL1", "CHEMBL1862"), ("PIM1", "CHEMBL2147"))

ARMS = {
    "antiparasitic": {"label": "T. cruzi antiparasitic", "params": {"target_organism": "Trypanosoma cruzi"}},
    "comparator": {"label": "kinases CDK2/ABL1/PIM1",
                   "params": {"target_chembl_id__in": "CHEMBL301,CHEMBL1862,CHEMBL2147"}},
}
YEARS = list(range(YEAR_FROM, YEAR_TO + 1))

RELEVANCE_BY_DOI = {
    "10.1093/nar/gkad1004": (
        "Describes the ChEMBL deposition model this analysis depends on: journal articles and "
        "patents carry a document year, while many deposited screening sets do not, which is why "
        "rows with a null document year are outside the dated series."
    ),
    "10.1371/journal.ppat.1005763": (
        "Reports open-library screening of the Malaria Box against neglected-disease pathogens, "
        "the library-access route the motivating hypothesis invokes. It is not a scaffold-novelty time series."
    ),
    "10.1186/s13321-017-0232-0": (
        "A neural-net versus classical QSAR benchmark on a ChEMBL bioactivity set. Cited because "
        "ChEMBL sets are reused as ML benchmarks where temporal and scaffold leakage matter; it is "
        "not a method for a per-year scaffold-novelty rate and it does not justify the time axis."
    ),
    "10.3390/molecules22010058": (
        "Reviews natural-product starting points against neglected tropical diseases, context for "
        "why antiparasitic papers can introduce chemotypes that are new inside the ChEMBL arm."
    ),
    "10.1038/srep04703": (
        "One phenotypic T. cruzi paper comparing nitroheterocycles with CYP51 inhibitors. It sits "
        "in the dated literature; per-year document counts show it is not the bulk of the arm."
    ),
    "10.1098/rsif.2014.1289": (
        "Argues for repositioning approved drugs against neglected tropical diseases as a cheaper "
        "path than de novo discovery, the alternative to the novel-scaffold exploration measured here."
    ),
}


# ---------------------------------------------------------------- data pull
def _get_page(ch, params, offset, fields):
    """One activity page. ChEMBL returns intermittent 500s, so retry, then drop the field projection."""
    for attempt in range(4):
        try:
            return ch.c.get("activity.json", limit=PAGE, offset=offset, only=fields,
                            pchembl_value__isnull="false", **params)
        except RuntimeError:
            time.sleep(5 * (attempt + 1))
    return ch.c.get("activity.json", limit=PAGE, offset=offset,
                    pchembl_value__isnull="false", **params)


def fetch_slice(ch, params, fields=FIELDS, max_records=40_000):
    """Page one ChEMBL activity query. Only pChEMBL-valued rows (comparable -log10(M) potency)."""
    out, offset, total = [], 0, 0
    while offset < max_records:
        body = _get_page(ch, params, offset, fields)
        recs = (body or {}).get("activities", [])
        meta = (body or {}).get("page_meta", {})
        total = meta.get("total_count", total)
        out += recs
        if not recs or not meta.get("next"):
            break
        offset += len(recs)
    return out, total


def pull(ch, fields=FIELDS):
    """All dated pChEMBL activity rows per arm: one query per year plus one pre-2005 burn-in query."""
    jobs = []
    for arm, spec in ARMS.items():
        jobs.append((arm, "burnin", dict(spec["params"], document_year__lte=BURNIN_YEAR)))
        for y in YEARS:
            jobs.append((arm, y, dict(spec["params"], document_year=y)))
    rows, totals = defaultdict(list), {}
    with ThreadPoolExecutor(N_THREADS) as ex:
        futs = {ex.submit(fetch_slice, ch, p, fields): (arm, key) for arm, key, p in jobs}
        for f, (arm, key) in futs.items():
            recs, total = f.result()
            rows[arm] += recs
            totals[f"{arm}:{key}"] = total
    return rows, totals


def pull_comparator_repaired(ch):
    """Comparator activities again, with assay_chembl_id in the field list, so target ids are populated."""
    params = ARMS["comparator"]["params"]
    jobs = [dict(params, document_year__lte=BURNIN_YEAR)]
    jobs += [dict(params, document_year=y) for y in YEARS]
    rows = []
    with ThreadPoolExecutor(N_THREADS) as ex:
        futs = [ex.submit(fetch_slice, ch, p, REPAIR_FIELDS) for p in jobs]
        for f in futs:
            recs, _total = f.result()
            rows += recs
    return rows


def fetch_doc_types(ch, doc_ids):
    """doc_type for each document id. Refuses a page whose total_count shows the id filter was ignored."""
    ids = sorted({d for d in doc_ids if d})
    out = {}
    batch = 30
    jobs = [ids[i:i + batch] for i in range(0, len(ids), batch)]

    def one(chunk):
        body = ch.c.get("document.json", limit=len(chunk), document_chembl_id__in=",".join(chunk))
        meta = (body or {}).get("page_meta") or {}
        total = meta.get("total_count")
        docs = (body or {}).get("documents") or []
        if total is not None and total > len(chunk):
            raise RuntimeError(
                f"document id filter ignored: asked for {len(chunk)} ids, total_count={total}")
        found = {}
        want = set(chunk)
        for rec in docs:
            did = rec.get("document_chembl_id")
            if did in want:
                found[did] = rec.get("doc_type") or "UNKNOWN"
        return found

    with ThreadPoolExecutor(N_THREADS) as ex:
        for found in ex.map(one, jobs):
            out.update(found)
    return out


# ---------------------------------------------------------------- scaffolds
def build_arm(records, scaffold_cache, generic=False):
    """mol -> scaffold, year -> set(mol), (year, document) -> set(mol). Returns parse failures too."""
    smiles_of, year_mols, doc_mols, failed = {}, defaultdict(set), defaultdict(set), set()
    for r in records:
        mol, smi = r.get("molecule_chembl_id"), r.get("canonical_smiles")
        y, doc = r.get("document_year"), r.get("document_chembl_id")
        if not mol or not smi or y is None:
            continue
        y = int(y)
        y = BURNIN_YEAR if y <= BURNIN_YEAR else y
        if y > YEAR_TO:
            continue
        smiles_of[mol] = smi
        year_mols[y].add(mol)
        doc_mols[(y, doc)].add(mol)
    scaf_of = {}
    for mol, smi in smiles_of.items():
        key = (smi, generic)
        if key not in scaffold_cache:
            scaffold_cache[key] = chem.scaffold(smi, generic=generic)
        s = scaffold_cache[key]
        if s is None:
            failed.add(mol)
        elif s != "":          # acyclic molecules have no Murcko scaffold; counted separately
            scaf_of[mol] = s
    return {"scaf_of": scaf_of, "year_mols": year_mols, "doc_mols": doc_mols,
            "n_failed": len(failed), "n_acyclic": len(smiles_of) - len(scaf_of) - len(failed),
            "n_mols": len(smiles_of)}


def scaffolds_by_year(arm, mol_filter=None):
    out = {}
    for y, mols in arm["year_mols"].items():
        use = mols if mol_filter is None else (mols & mol_filter.get(y, set()))
        out[y] = {arm["scaf_of"][m] for m in use if m in arm["scaf_of"]}
    return out


def novelty_curve(year_scaffolds):
    """Fraction (percent) of scaffolds seen in year t that appear in no earlier year of the same arm."""
    seen = set(year_scaffolds.get(BURNIN_YEAR, set()))
    curve, counts = {}, {}
    for t in YEARS:
        S = year_scaffolds.get(t, set())
        counts[t] = (len(S - seen), len(S))
        curve[t] = 100.0 * len(S - seen) / len(S) if S else float("nan")
        seen |= S
    return curve, counts


def difference_series(curves):
    """Years where both arms have a defined novelty rate, and the antiparasitic-minus-comparator gap."""
    ys, d = [], []
    for t in YEARS:
        a, b = curves["antiparasitic"][t], curves["comparator"][t]
        if math.isfinite(a) and math.isfinite(b):
            ys.append(t)
            d.append(a - b)
    return ys, d


def curves_from(arms, mol_filters=None, generic_arms=None):
    src = generic_arms or arms
    curves, counts = {}, {}
    for a in ARMS:
        f = None if mol_filters is None else mol_filters.get(a)
        curves[a], counts[a] = novelty_curve(scaffolds_by_year(src[a], f))
    return curves, counts


def gap_against(reference_curve, other_curve):
    """D(t) = reference (antiparasitic) minus other, on years where both are finite."""
    ys, d = [], []
    for t in YEARS:
        a, b = reference_curve[t], other_curve[t]
        if math.isfinite(a) and math.isfinite(b):
            ys.append(t)
            d.append(a - b)
    return ys, d


def without_years(arm, years_drop):
    drop = set(years_drop)
    new = dict(arm)
    new["year_mols"] = {y: set(m) for y, m in arm["year_mols"].items() if y not in drop}
    new["doc_mols"] = {k: v for k, v in arm["doc_mols"].items() if k[0] not in drop}
    return new


def without_docs(arm, drop_docs):
    """Drop documents, then rebuild each year's molecule set from the documents that remain."""
    new = dict(arm)
    year_mols, doc_mols = defaultdict(set), {}
    for (y, doc), mols in arm["doc_mols"].items():
        if doc in drop_docs:
            continue
        doc_mols[(y, doc)] = mols
        year_mols[y] |= set(mols)
    new["year_mols"] = year_mols
    new["doc_mols"] = doc_mols
    return new


def mol_years(records):
    s = set()
    for r in records:
        mol, y, smi = r.get("molecule_chembl_id"), r.get("document_year"), r.get("canonical_smiles")
        if not mol or y is None or not smi:
            continue
        y = int(y)
        if y > YEAR_TO:
            continue
        y = BURNIN_YEAR if y <= BURNIN_YEAR else y
        s.add((mol, y))
    return s


def document_bands(arm, n_boot, seed):
    """Within-year novelty interval, resampling documents. The prior scaffold set is held fixed.

    Scaffolds that share a paper are one cluster. An iid Wilson interval on scaffolds treats those
    as independent draws and is not used.
    """
    by_year = defaultdict(list)
    for (y, doc), mols in arm["doc_mols"].items():
        sc = {arm["scaf_of"][m] for m in mols if m in arm["scaf_of"]}
        if sc:
            by_year[y].append(sc)
    rng = np.random.default_rng(seed)
    seen = set()
    for sc in by_year.get(BURNIN_YEAR, []):
        seen |= sc
    bands = {}
    for t in YEARS:
        docs = by_year.get(t, [])
        if not docs:
            bands[t] = (float("nan"), float("nan"), float("nan"))
            continue
        union_obs = set()
        for sc in docs:
            union_obs |= sc
        point = 100.0 * len(union_obs - seen) / len(union_obs)
        nd = len(docs)
        reps = []
        draws = rng.integers(0, nd, size=(n_boot, nd))
        for row in draws:
            union = set()
            for j in row:
                union |= docs[int(j)]
            if union:
                reps.append(100.0 * len(union - seen) / len(union))
        if reps:
            lo, hi = np.percentile(reps, [2.5, 97.5])
            bands[t] = (point, float(lo), float(hi))
        else:
            bands[t] = (point, float("nan"), float("nan"))
        seen |= union_obs
    return bands


def line_envelope(xs, ys, n_boot, seed):
    """Year-block bootstrap envelope of the Theil-Sen line, slope and level together.

    The displayed band is the percentile of fitted values at each year. Level is re-estimated
    on every resample, so the band has width at the mean year. It is uncertainty of the fitted
    line, not a prediction interval for a single year.
    """
    rng = np.random.default_rng(seed)
    x = np.asarray(xs, float)
    y = np.asarray(ys, float)
    x_mean = float(x.mean())
    slope = stats.theil_sen(x, y)
    level = float(np.median(y - slope * (x - x_mean)))
    fits = []
    for _ in range(n_boot):
        idx = np.sort(rng.integers(0, len(x), len(x)))
        if len(set(x[idx].tolist())) < 3:
            continue
        s = stats.theil_sen(x[idx], y[idx])
        if not math.isfinite(s):
            continue
        lev = float(np.median(y[idx] - s * (x[idx] - x_mean)))
        fits.append(lev + s * (x - x_mean))
    arr = np.vstack(fits)
    lo = np.percentile(arr, 2.5, axis=0)
    hi = np.percentile(arr, 97.5, axis=0)
    return level, lo, hi


def vintage_for(year_scaffolds, year):
    first = {}
    for s in year_scaffolds.get(BURNIN_YEAR, set()):
        first.setdefault(s, "burnin")
    for t in YEARS:
        for s in year_scaffolds.get(t, set()):
            if s not in first:
                first[s] = t
    S = year_scaffolds.get(year, set())
    c = Counter(first.get(s, "missing") for s in S)
    n_before = sum(v for k, v in c.items() if k == "burnin" or (isinstance(k, int) and k < FLOOD_YEAR))
    return {
        "year": year,
        "n_scaffolds": len(S),
        "n_new": int(c.get(year, 0)),
        "n_first_seen_in_2016": int(c.get(FLOOD_YEAR, 0)) if year != FLOOD_YEAR else int(c.get(year, 0)),
        "n_first_seen_before_2016": int(n_before),
        "by_first_year": {str(k): int(v) for k, v in sorted(c.items(), key=lambda kv: str(kv[0]))},
    }


def year_composition(arm, year, doc_types):
    buckets = defaultdict(set)
    scaf_buckets = defaultdict(set)
    for (y, doc), mols in arm["doc_mols"].items():
        if y != year:
            continue
        kind = str(doc_types.get(doc, "UNRESOLVED")).upper()
        buckets[kind] |= set(mols)
        scaf_buckets[kind] |= {arm["scaf_of"][m] for m in mols if m in arm["scaf_of"]}
    patent = buckets.get("PATENT", set())
    paper = buckets.get("PUBLICATION", set())
    return {
        "n_molecules": len(set().union(*buckets.values())) if buckets else 0,
        "n_molecules_by_doc_type": {k: len(v) for k, v in sorted(buckets.items())},
        "n_scaffolds_by_doc_type": {k: len(v) for k, v in sorted(scaf_buckets.items())},
        "n_patent_molecules": len(patent),
        "n_publication_molecules": len(paper),
        "n_patent_only_molecules": len(patent - paper),
    }


def largest_doc(arm, year, doc_types):
    cands = [(doc, mols) for (y, doc), mols in arm["doc_mols"].items() if y == year]
    if not cands:
        return None
    doc, mols = max(cands, key=lambda kv: (len(kv[1]), str(kv[0])))
    n_year = len(arm["year_mols"].get(year, ()))
    return {
        "document_chembl_id": doc,
        "doc_type": doc_types.get(doc, "UNRESOLVED"),
        "n_molecules": len(mols),
        "n_molecules_in_year": n_year,
        "share_of_year_molecules": round(len(mols) / n_year, 4) if n_year else None,
    }


def rnd(x, n=4):
    return round(float(x), n)


def excludes_zero(ci):
    lo, hi = float(ci[0]), float(ci[1])
    if not (math.isfinite(lo) and math.isfinite(hi)):
        return False
    return lo > 0 or hi < 0


def pack_est(res):
    est, lo, hi = float(res["estimate"]), float(res["ci"][0]), float(res["ci"][1])
    if not math.isfinite(est) or not math.isfinite(lo) or not math.isfinite(hi):
        return {"estimate": None, "ci": None, "n": int(res.get("n") or 0),
                "method": res.get("method"), "ci_excludes_zero": False}
    return {"estimate": rnd(est), "ci": [rnd(lo), rnd(hi)], "n": int(res["n"]),
            "method": res.get("method"), "ci_excludes_zero": bool(excludes_zero(res["ci"]))}


def slope_sentence(res):
    if res["estimate"] is None:
        return f"slope undefined ({res['method']}; n={res['n']} years)"
    lo, hi = res["ci"]
    excl = "the 95% CI excludes zero" if res["ci_excludes_zero"] else "the 95% CI includes zero"
    return (f"slope {res['estimate']:+.4f} pp/yr, 95% CI [{lo:+.4f}, {hi:+.4f}] "
            f"over {res['n']} years; {excl}")


def safe_slope(xs, ys):
    if len(xs) < 3:
        return {"estimate": float("nan"), "ci": (float("nan"), float("nan")), "n": len(xs),
                "method": "undefined, fewer than 3 years"}
    return stats.block_bootstrap_slope(xs, ys, n_boot=N_BOOT, seed=SEED)


def circular_moving_block_bootstrap_slope(x, y, block_len, n_boot=N_BOOT, seed=SEED, conf=0.95):
    """Theil-Sen slope with a circular moving-block resample of the year series (serial dependence)."""
    rng = np.random.default_rng(seed)
    x = np.asarray(list(x), float)
    y = np.asarray(list(y), float)
    n = len(x)
    if n != len(y):
        raise ValueError("circular_moving_block_bootstrap_slope: x and y must match")
    point = stats.theil_sen(x, y)
    slopes = []
    for _ in range(n_boot):
        idx = []
        while len(idx) < n:
            start = int(rng.integers(0, n))
            for b in range(block_len):
                idx.append((start + b) % n)
        idx = np.asarray(idx[:n], int)
        if len(set(x[idx].tolist())) < 3:
            continue
        s = stats.theil_sen(x[idx], y[idx])
        if math.isfinite(s):
            slopes.append(s)
    if not slopes:
        return {"estimate": point, "ci": (float("nan"), float("nan")), "n": n,
                "method": f"Theil-Sen, circular moving-block bootstrap (block_len={block_len}), "
                          f"{n_boot} resamples", "seed": seed, "block_len": block_len, "n_valid": 0}
    a = (1 - conf) / 2 * 100
    return {
        "estimate": point,
        "ci": (float(np.percentile(slopes, a)), float(np.percentile(slopes, 100 - a))),
        "n": n,
        "method": (f"Theil-Sen slope, circular moving-block bootstrap over {n} years "
                   f"(block_len={block_len}), {n_boot} resamples"),
        "seed": seed,
        "block_len": block_len,
        "n_valid": len(slopes),
    }


def subset_series(ys, values, pred):
    xs, out = [], []
    for t, v in zip(ys, values):
        if pred(t):
            xs.append(t)
            out.append(v)
    return xs, out


def mean_diff_boot(early, late, n_boot, seed):
    """Late mean minus early mean, resampling years inside each window."""
    rng = np.random.default_rng(seed)
    a = np.asarray(list(early), float)
    b = np.asarray(list(late), float)
    point = float(b.mean() - a.mean())
    reps = np.empty(n_boot, float)
    for i in range(n_boot):
        aa = a[rng.integers(0, len(a), len(a))]
        bb = b[rng.integers(0, len(b), len(b))]
        reps[i] = float(bb.mean() - aa.mean())
    lo, hi = np.percentile(reps, [2.5, 97.5])
    return {"estimate": point, "ci": (float(lo), float(hi)), "n": int(len(a) + len(b)),
            "method": (f"difference of window means, percentile bootstrap resampling years within "
                       f"each window, {n_boot} resamples, n_early={len(a)}, n_late={len(b)}"),
            "seed": seed}


def spearman_boot(x, y, n_boot, seed):
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    rho, p = spearmanr(x, y)
    reps = []
    n = len(x)
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        if len(set(x[idx].tolist())) < 2 or len(set(y[idx].tolist())) < 2:
            continue
        r, _ = spearmanr(x[idx], y[idx])
        if math.isfinite(r):
            reps.append(float(r))
    lo, hi = np.percentile(reps, [2.5, 97.5]) if reps else (float("nan"), float("nan"))
    return float(rho), float(p), float(lo), float(hi), len(reps)


def per_year_rows(arm_name, arm, counts, curves, ys):
    rows = []
    for t in ys:
        n_new, n_s = counts[arm_name][t]
        rows.append({
            "arm": arm_name,
            "year": int(t),
            "n_scaffolds": int(n_s),
            "n_new_scaffolds": int(n_new),
            "n_molecules": int(len(arm["year_mols"].get(t, ()))),
            "n_documents": int(len({doc for (y, doc) in arm["doc_mols"] if y == t})),
            "novelty_percent": rnd(curves[arm_name][t], 4),
        })
    return rows


# ---------------------------------------------------------------- main
def main(out_dir):
    t0 = time.time()
    out = Path(out_dir)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    retrieved = datetime.now(timezone.utc).isoformat(timespec="seconds")

    ch = ChEMBL()
    raw, totals = pull(ch)
    print(f"primary pull {time.time() - t0:.0f}s", flush=True)
    repaired = pull_comparator_repaired(ch)
    print(f"repaired comparator pull {time.time() - t0:.0f}s  rows={len(repaired)}", flush=True)
    scaffold_cache = {}
    arms = {a: build_arm(raw[a], scaffold_cache) for a in ARMS}
    generic_arms = {a: build_arm(raw[a], scaffold_cache, generic=True) for a in ARMS}

    # ---- primary: difference of novelty curves, Theil-Sen slope with a year-block bootstrap
    curves, counts = curves_from(arms)
    ys, d = difference_series(curves)
    primary = stats.block_bootstrap_slope(ys, d, n_boot=N_BOOT, seed=SEED)
    moving_block_slopes = {
        bl: circular_moving_block_bootstrap_slope(ys, d, bl, n_boot=N_BOOT, seed=SEED)
        for bl in (3, 4, 5)
    }
    d_arr = np.asarray(d, float)
    lag1_autocorr = (float(np.corrcoef(d_arr[:-1], d_arr[1:])[0, 1])
                     if len(d_arr) > 2 and np.std(d_arr[:-1]) > 0 and np.std(d_arr[1:]) > 0
                     else float("nan"))
    mean_gap = stats.bootstrap_ci(d, lambda v: float(np.mean(v)), n_boot=N_BOOT, seed=SEED)
    arm_slopes, arm_levels = {}, {}
    for a in ARMS:
        v = [curves[a][t] for t in ys]
        arm_slopes[a] = stats.block_bootstrap_slope(ys, v, n_boot=N_BOOT, seed=SEED)
        arm_levels[a] = stats.bootstrap_ci(v, lambda x: float(np.mean(x)), n_boot=N_BOOT, seed=SEED)

    # ---- post-hoc windows. 2016 stays in the early window; 2017-2025 is the late window.
    early_ys, early_d = subset_series(ys, d, lambda t: t <= FLOOD_YEAR)
    late_ys, late_d = subset_series(ys, d, lambda t: t >= LATE_FROM)
    slope_gap_early = safe_slope(early_ys, early_d)
    slope_gap_late = safe_slope(late_ys, late_d)
    mean_gap_early = stats.bootstrap_ci(early_d, lambda v: float(np.mean(v)), n_boot=N_BOOT, seed=SEED)
    mean_gap_late = stats.bootstrap_ci(late_d, lambda v: float(np.mean(v)), n_boot=N_BOOT, seed=SEED)
    gap_late_minus_early = mean_diff_boot(early_d, late_d, N_BOOT, SEED)
    window_arm = {}
    for a in ARMS:
        v = [curves[a][t] for t in ys]
        e_ys, e_v = subset_series(ys, v, lambda t: t <= FLOOD_YEAR)
        l_ys, l_v = subset_series(ys, v, lambda t: t >= LATE_FROM)
        window_arm[a] = {
            "mean_early": stats.bootstrap_ci(e_v, lambda x: float(np.mean(x)), n_boot=N_BOOT, seed=SEED),
            "mean_late": stats.bootstrap_ci(l_v, lambda x: float(np.mean(x)), n_boot=N_BOOT, seed=SEED),
            "slope_early": safe_slope(e_ys, e_v),
            "slope_late": safe_slope(l_ys, l_v),
        }

    # ---- sensitivity 1: generic (carbon-skeleton) scaffolds
    g_curves, _ = curves_from(arms, generic_arms=generic_arms)
    g_ys, g_d = difference_series(g_curves)
    sens_generic = stats.block_bootstrap_slope(g_ys, g_d, n_boot=N_BOOT, seed=SEED)

    # ---- sensitivity 2: drop the largest contributing document per arm-year
    drop_filters, dropped_docs = {}, {}
    for a in ARMS:
        keep, nd = {}, 0
        by_year = defaultdict(list)
        for (y, doc), mols in arms[a]["doc_mols"].items():
            by_year[y].append((doc, mols))
        for y, docs in by_year.items():
            biggest = max(docs, key=lambda kv: (len(kv[1]), str(kv[0])))
            keep[y] = set().union(*[m for doc, m in docs if doc != biggest[0]]) if len(docs) > 1 else set()
            nd += 1
        drop_filters[a], dropped_docs[a] = keep, nd
    dl_curves, _ = curves_from(arms, mol_filters=drop_filters)
    dl_ys, dl_d = difference_series(dl_curves)
    sens_droplargest = stats.block_bootstrap_slope(dl_ys, dl_d, n_boot=N_BOOT, seed=SEED)

    # ---- sensitivity 3: rarefaction to equal distinct-molecule counts per arm-year
    # This is the only consumer of `rng`. Later draws use their own generators so this stream stays fixed.
    rng = np.random.default_rng(SEED)
    rare_curves = {a: defaultdict(list) for a in ARMS}
    for _ in range(N_RAREFY):
        filters = {a: {} for a in ARMS}
        for y in [BURNIN_YEAR] + YEARS:
            pools = {a: sorted(arms[a]["year_mols"].get(y, set())) for a in ARMS}
            k = min(len(pools[a]) for a in ARMS)
            for a in ARMS:
                pick = rng.choice(len(pools[a]), size=k, replace=False) if k else []
                filters[a][y] = {pools[a][i] for i in pick}
        rc, _ = curves_from(arms, mol_filters=filters)
        for a in ARMS:
            for t in YEARS:
                rare_curves[a][t].append(rc[a][t])
    rare_mean = {a: {t: float(np.nanmean(rare_curves[a][t])) if np.any(np.isfinite(rare_curves[a][t]))
                     else float("nan") for t in YEARS} for a in ARMS}
    r_ys, r_d = difference_series(rare_mean)
    sens_rarefy = stats.block_bootstrap_slope(r_ys, r_d, n_boot=N_BOOT, seed=SEED)

    # ---- sensitivity 4 (triangulation): ChEMBL document volume vs Europe PMC publication counts
    epmc = EuropePMC()
    epmc_q = ('(TITLE_ABS:"Trypanosoma cruzi" OR TITLE_ABS:"Chagas disease") AND '
              '(TITLE_ABS:"inhibitor" OR TITLE_ABS:"synthesis" OR TITLE_ABS:"derivatives") AND (SRC:MED)')
    chembl_docs = {t: len({doc for (y, doc) in arms["antiparasitic"]["doc_mols"] if y == t}) for t in YEARS}
    with ThreadPoolExecutor(N_THREADS) as ex:
        epmc_counts = dict(zip(YEARS, ex.map(
            lambda y: epmc.count(f'{epmc_q} AND (FIRST_PDATE:[{y}-01-01 TO {y}-12-31])'), YEARS)))
    rho, rho_p, rho_lo, rho_hi, rho_nvalid = spearman_boot(
        [chembl_docs[t] for t in YEARS], [epmc_counts[t] for t in YEARS], N_BOOT, SEED)

    # ---- post-hoc: drop 2016 from both arms, including from the cumulative prior
    arms_no_flood = {a: without_years(arms[a], {FLOOD_YEAR}) for a in ARMS}
    nf_curves, _nf_counts = curves_from(arms_no_flood)
    nf_ys, nf_d = difference_series(nf_curves)
    sens_drop_flood = safe_slope(nf_ys, nf_d)

    # ---- post-hoc: leave-one-year-out slopes (year omitted from the fit, scaffolds stay in the prior)
    loyo = []
    for i, t in enumerate(ys):
        loyo.append((int(t), float(stats.theil_sen(ys[:i] + ys[i + 1:], d[:i] + d[i + 1:]))))
    loyo_min = min(loyo, key=lambda kv: kv[1])
    loyo_max = max(loyo, key=lambda kv: kv[1])
    loyo_all_positive = all(s > 0 for _, s in loyo)

    # ---- post-hoc: per-kinase gaps on the repaired target ids
    orig_my = mol_years(raw["comparator"])
    repair_my = mol_years(repaired)
    n_target_null_original = sum(1 for r in raw["comparator"] if not r.get("target_chembl_id"))
    n_target_null_repaired = sum(1 for r in repaired if not r.get("target_chembl_id"))
    n_assay_null_repaired = sum(1 for r in repaired if not r.get("assay_type"))
    kinase_slopes = {}
    kinase_meta = {}
    for name, tid in KINASES:
        recs = [r for r in repaired if r.get("target_chembl_id") == tid]
        arm_k = build_arm(recs, scaffold_cache)
        curve_k, counts_k = novelty_curve(scaffolds_by_year(arm_k))
        ys_k, d_k = gap_against(curves["antiparasitic"], curve_k)
        kinase_slopes[name] = safe_slope(ys_k, d_k)
        mols_2016 = {r.get("molecule_chembl_id") for r in recs
                     if r.get("document_year") is not None and int(r["document_year"]) == FLOOD_YEAR}
        kinase_meta[name] = {
            "target_chembl_id": tid,
            "n_activity_rows": len(recs),
            "n_molecules": int(arm_k["n_mols"]),
            "n_molecules_in_2016": len(mols_2016),
            "n_years_in_gap": len(ys_k),
            "novelty_percent_2016": (rnd(curve_k[FLOOD_YEAR], 4)
                                     if math.isfinite(curve_k.get(FLOOD_YEAR, float("nan"))) else None),
            "n_scaffolds_2016": int(counts_k[FLOOD_YEAR][1]),
        }

    assay_ids = sorted({r.get("assay_chembl_id") for r in repaired if r.get("assay_chembl_id")})
    assays = ch.assays_by_id(assay_ids) if assay_ids else {}
    cs_rows = Counter()
    assay_type_rows = Counter()
    for r in repaired:
        assay_type_rows[r.get("assay_type") or "NULL"] += 1
        rec = assays.get(r.get("assay_chembl_id"))
        if rec is None:
            cs_rows["unjoined"] += 1
            continue
        cs = rec.get("confidence_score")
        cs_rows["null" if cs is None else str(int(cs))] += 1
    n_joined = sum(v for k, v in cs_rows.items() if k not in ("unjoined",))
    n_cs9 = cs_rows.get("9", 0)

    # ---- document types, then a PUBLICATION-only recomputation of the primary slope
    all_docs = {doc for a in ARMS for (_y, doc) in arms[a]["doc_mols"]}
    doc_types = fetch_doc_types(ch, all_docs)
    print(f"documents {len(doc_types)}/{len(all_docs)} typed, {time.time() - t0:.0f}s", flush=True)
    type_counts = Counter(str(doc_types.get(doc, "UNRESOLVED")).upper() for doc in all_docs)
    drop_nonpub = {doc for doc in all_docs if str(doc_types.get(doc, "")).upper() != "PUBLICATION"}
    arms_pub = {a: without_docs(arms[a], drop_nonpub) for a in ARMS}
    pub_curves, pub_counts = curves_from(arms_pub)
    pub_ys, pub_d = difference_series(pub_curves)
    sens_pub = safe_slope(pub_ys, pub_d)
    pub_early_d = [pub_d[i] for i, t in enumerate(pub_ys) if t <= FLOOD_YEAR]
    pub_late_d = [pub_d[i] for i, t in enumerate(pub_ys) if t >= LATE_FROM]
    pub_mean_gap_early = stats.bootstrap_ci(pub_early_d, lambda v: float(np.mean(v)),
                                            n_boot=N_BOOT, seed=SEED)
    pub_mean_gap_late = stats.bootstrap_ci(pub_late_d, lambda v: float(np.mean(v)),
                                           n_boot=N_BOOT, seed=SEED)
    pub_gap_late_minus_early = mean_diff_boot(pub_early_d, pub_late_d, N_BOOT, SEED)

    cs9_recs = []
    for r in repaired:
        aid = r.get("assay_chembl_id")
        rec = assays.get(aid) if aid else None
        if rec is not None and rec.get("confidence_score") == 9:
            cs9_recs.append(r)
    arm_cs9 = build_arm(cs9_recs, scaffold_cache)
    cs9_arms = {"antiparasitic": arms["antiparasitic"], "comparator": arm_cs9}
    cs9_curves, cs9_counts = curves_from(cs9_arms)
    cs9_ys, cs9_d = difference_series(cs9_curves)
    sens_cs9 = safe_slope(cs9_ys, cs9_d)
    cs9_early_d = [cs9_d[i] for i, t in enumerate(cs9_ys) if t <= FLOOD_YEAR]
    cs9_late_d = [cs9_d[i] for i, t in enumerate(cs9_ys) if t >= LATE_FROM]
    cs9_gap_late_minus_early = mean_diff_boot(cs9_early_d, cs9_late_d, N_BOOT, SEED)

    cs9_2016_rows = [r for r in cs9_recs if r.get("document_year") is not None
                     and int(r["document_year"]) == FLOOD_YEAR]
    cs8_2016_rows = []
    for r in repaired:
        if r.get("document_year") is None or int(r["document_year"]) != FLOOD_YEAR:
            continue
        aid = r.get("assay_chembl_id")
        rec = assays.get(aid) if aid else None
        if rec is not None and rec.get("confidence_score") == 8:
            cs8_2016_rows.append(r)
    cs9_2016_n_scaf = int(cs9_counts["comparator"][FLOOD_YEAR][1])
    n_new_cs9_2016, _ = cs9_counts["comparator"][FLOOD_YEAR]
    cs9_2016_nov = (rnd(100.0 * n_new_cs9_2016 / cs9_2016_n_scaf, 4) if cs9_2016_n_scaf else None)

    comp_scaf = scaffolds_by_year(arms["comparator"])
    vintages = [vintage_for(comp_scaf, y) for y in (2015, 2016, 2017, 2018)]
    comp_2016 = year_composition(arms["comparator"], FLOOD_YEAR, doc_types)
    anti_2016 = year_composition(arms["antiparasitic"], FLOOD_YEAR, doc_types)
    largest_2016 = largest_doc(arms["comparator"], FLOOD_YEAR, doc_types)

    # ---- how many pre-registered sign checks match the primary slope
    def _sgn(x):
        return (x > 0) - (x < 0)

    sens_slopes = {"generic_scaffold": sens_generic, "drop_largest_document": sens_droplargest,
                   "rarefied": sens_rarefy}
    triangulation_holds = bool(rho_lo > 0)
    ci_excludes_zero = bool(excludes_zero(primary["ci"]))

    packed = {
        "primary": pack_est(primary),
        "generic": pack_est(sens_generic),
        "drop_largest": pack_est(sens_droplargest),
        "rarefied": pack_est(sens_rarefy),
        "drop_2016": pack_est(sens_drop_flood),
        "publication_only": pack_est(sens_pub),
        "confidence_score_9_comparator": pack_est(sens_cs9),
        "publication_late_minus_early": pack_est(pub_gap_late_minus_early),
        "confidence9_late_minus_early": pack_est(cs9_gap_late_minus_early),
        "gap_early_slope": pack_est(slope_gap_early),
        "gap_late_slope": pack_est(slope_gap_late),
        "gap_early_mean": pack_est(mean_gap_early),
        "gap_late_mean": pack_est(mean_gap_late),
        "gap_late_minus_early": pack_est(gap_late_minus_early),
    }
    for name, _tid in KINASES:
        packed[name] = pack_est(kinase_slopes[name])

    def persists(res):
        """Same sign as the primary slope and a CI that excludes zero."""
        if res["estimate"] is None:
            return False
        return bool(res["ci_excludes_zero"] and _sgn(res["estimate"]) == _sgn(primary["estimate"]))

    prereg_holds = {
        "generic_scaffold": persists(packed["generic"]),
        "drop_largest_document": persists(packed["drop_largest"]),
        "rarefied": persists(packed["rarefied"]),
    }
    n_holds = sum(prereg_holds.values()) + int(triangulation_holds)
    within_persists = persists(packed["gap_early_slope"]) and persists(packed["gap_late_slope"])

    # ---- counts for the record
    n_rows = {a: len(raw[a]) for a in ARMS}
    n_dated_rows = {a: sum(1 for r in raw[a] if r.get("document_year") is not None
                           and int(r["document_year"]) <= YEAR_TO and r.get("canonical_smiles"))
                    for a in ARMS}
    n_scaf = {a: len(set(arms[a]["scaf_of"].values())) for a in ARMS}
    n_new_total = {a: sum(counts[a][t][0] for t in ys) for a in ARMS}
    n_scaf_year_obs = {a: sum(counts[a][t][1] for t in ys) for a in ARMS}
    undated = ch.count("activity", target_organism="Trypanosoma cruzi",
                       pchembl_value__isnull="false", document_year__isnull="true")
    total_tcruzi = ch.count("activity", target_organism="Trypanosoma cruzi", pchembl_value__isnull="false")
    undated_comp = ch.count(
        "activity",
        target_chembl_id__in="CHEMBL301,CHEMBL1862,CHEMBL2147",
        pchembl_value__isnull="false",
        document_year__isnull="true",
    )
    total_comp = ch.count(
        "activity",
        target_chembl_id__in="CHEMBL301,CHEMBL1862,CHEMBL2147",
        pchembl_value__isnull="false",
    )
    year_table = per_year_rows("antiparasitic", arms["antiparasitic"], counts, curves, ys)
    year_table += per_year_rows("comparator", arms["comparator"], counts, curves, ys)

    pub_ok = persists(packed["publication_only"])
    pub_level_ok = bool(packed["publication_late_minus_early"]["ci_excludes_zero"]
                        and (packed["publication_late_minus_early"]["estimate"] or 0) > 0)
    level_ok = bool(packed["gap_late_minus_early"]["ci_excludes_zero"]
                    and packed["gap_late_minus_early"]["estimate"] > 0)
    if ci_excludes_zero and level_ok and pub_ok:
        confidence = 0.4
    elif ci_excludes_zero and level_ok:
        confidence = 0.35
    elif ci_excludes_zero:
        confidence = 0.3
    else:
        confidence = 0.25

    # ---------------------------------------------------------------- figures
    plot.style()
    import matplotlib.pyplot as plt

    bands = {a: document_bands(arms[a], N_DOC_BOOT, SEED) for a in ARMS}
    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    for a, col in zip(ARMS, (plot.SERIES[0], plot.SERIES[1])):
        v = np.array([curves[a][t] for t in ys], float)
        lo = [bands[a][t][1] for t in ys]
        hi = [bands[a][t][2] for t in ys]
        ax.plot(ys, v, color=col, label=ARMS[a]["label"])
        ax.fill_between(ys, lo, hi, color=col, alpha=0.15, linewidth=0)
        ax.annotate(ARMS[a]["label"], (ys[-1], v[-1]), xytext=(4, 0), textcoords="offset points",
                    color=col, fontsize=9, va="center")
    ax.set_xlabel("document year")
    ax.set_ylabel("scaffolds new to the arm (% of that year's scaffolds)")
    ax.set_title("Scaffold novelty per year, document-clustered 95% bands")
    plot.save(fig, out / "figures/novelty_curves.png")

    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    ax.axhline(0, color=plot.MUTED, linewidth=1)
    ax.plot(ys, d, color=plot.SERIES[2], marker="o", label="difference")
    xs = np.array(ys, float)
    _level, band_lo, band_hi = line_envelope(ys, d, N_BOOT, SEED)
    ax.fill_between(xs, band_lo, band_hi, color=plot.INK, alpha=0.12, linewidth=0)
    xc = xs - xs.mean()
    level = float(np.median(np.array(d) - primary["estimate"] * xc))
    fit = level + primary["estimate"] * xc
    ax.plot(xs, fit, color=plot.INK, linestyle="--", linewidth=1.5)
    # Early and late means, with their year-resample intervals as horizontal spans.
    ax.plot([early_ys[0], early_ys[-1]], [mean_gap_early["estimate"], mean_gap_early["estimate"]],
            color=plot.SERIES[0], linewidth=2.2)
    ax.fill_between([early_ys[0], early_ys[-1]], mean_gap_early["ci"][0], mean_gap_early["ci"][1],
                    color=plot.SERIES[0], alpha=0.18, linewidth=0)
    ax.plot([late_ys[0], late_ys[-1]], [mean_gap_late["estimate"], mean_gap_late["estimate"]],
            color=plot.SERIES[1], linewidth=2.2)
    ax.fill_between([late_ys[0], late_ys[-1]], mean_gap_late["ci"][0], mean_gap_late["ci"][1],
                    color=plot.SERIES[1], alpha=0.18, linewidth=0)
    ax.axvline(FLOOD_YEAR + 0.5, color=plot.MUTED, linewidth=1, linestyle=":")
    ax.annotate(f"full-window Theil-Sen {primary['estimate']:+.2f} pp/yr\n"
                f"95% CI [{primary['ci'][0]:+.2f}, {primary['ci'][1]:+.2f}]",
                (xs[0], max(d)), fontsize=9, color=plot.INK, va="top")
    ax.annotate("2005-2016 mean", (early_ys[-1], mean_gap_early["estimate"]),
                xytext=(-4, 8), textcoords="offset points", ha="right", fontsize=8, color=plot.SERIES[0])
    ax.annotate("2017-2025 mean", (late_ys[0], mean_gap_late["estimate"]),
                xytext=(4, 8), textcoords="offset points", ha="left", fontsize=8, color=plot.SERIES[1])
    ax.set_xlabel("document year")
    ax.set_ylabel("novelty gap, antiparasitic - comparator (percentage points)")
    ax.set_title("Novelty gap: window means and the full-window fit")
    plot.save(fig, out / "figures/novelty_gap.png")

    fig, ax = plt.subplots(figsize=(7.6, 5.6))
    slope_rows = [
        ("primary (Murcko)", primary, "primary"),
        ("generic scaffold", sens_generic, "prereg"),
        ("drop largest doc/yr", sens_droplargest, "prereg"),
        ("rarefied to equal n", sens_rarefy, "prereg"),
        ("drop 2016 from history", sens_drop_flood, "post"),
        ("publications only", sens_pub, "post"),
        ("vs CDK2 only", kinase_slopes["CDK2"], "post"),
        ("vs ABL1 only", kinase_slopes["ABL1"], "post"),
        ("vs PIM1 only", kinase_slopes["PIM1"], "post"),
    ]
    colors = {"primary": plot.SERIES[0], "prereg": plot.SERIES[3], "post": plot.SERIES[1]}
    ypos = np.arange(len(slope_rows))[::-1]
    for yy, (nm, v, kind) in zip(ypos, slope_rows):
        if not math.isfinite(v["estimate"]):
            continue
        lo_err = max(0.0, float(v["estimate"] - v["ci"][0]))
        hi_err = max(0.0, float(v["ci"][1] - v["estimate"]))
        ax.errorbar(v["estimate"], yy, xerr=[[lo_err], [hi_err]], fmt="o", color=colors[kind], capsize=3)
        ax.annotate(f"{v['estimate']:+.2f}", (v["estimate"], yy), xytext=(0, 7),
                    textcoords="offset points", ha="center", fontsize=8, color=plot.INK)
    ax.axvline(0, color=plot.MUTED, linewidth=1)
    ax.set_yticks(ypos)
    ax.set_yticklabels([nm for nm, _v, _k in slope_rows])
    ax.set_xlabel("Theil-Sen slope of the novelty gap (percentage points per year)")
    ax.set_title("Gap slope: pre-registered variants and post-hoc checks")
    ax.grid(axis="x")
    ax.grid(axis="y", visible=False)
    plot.save(fig, out / "figures/slope_sensitivity.png")

    fig, ax = plt.subplots(figsize=(7.4, 3.8))
    for a, col in zip(ARMS, (plot.SERIES[0], plot.SERIES[1])):
        n_s = [counts[a][t][1] for t in ys]
        ax.plot(ys, n_s, color=col, marker="o")
        ax.annotate(ARMS[a]["label"], (ys[-1], n_s[-1]), xytext=(4, 0), textcoords="offset points",
                    color=col, fontsize=9, va="center")
    # Mark the comparator flood year with its scaffold denominator.
    comp_2016_n = counts["comparator"][FLOOD_YEAR][1]
    ax.annotate(f"{comp_2016_n} scaffolds",
                (FLOOD_YEAR, comp_2016_n), xytext=(0, 8), textcoords="offset points",
                ha="center", fontsize=8, color=plot.SERIES[1])
    ax.set_xlabel("document year")
    ax.set_ylabel("distinct Bemis-Murcko scaffolds in that year's documents")
    ax.set_title("Scaffold denominator behind each novelty rate")
    plot.save(fig, out / "figures/volume.png")

    # ---------------------------------------------------------------- related work
    works = []
    seen_doi = set()
    for q in ("Bemis-Murcko scaffold diversity medicinal chemistry over time",
              "Chagas disease drug discovery Trypanosoma cruzi screening scaffolds",
              "chemical space novelty analysis ChEMBL scaffold",
              "neglected tropical disease drug discovery compound libraries"):
        for w in search_works(q, per_page=6):
            doi, title = w.get("doi"), w.get("title")
            if doi and title and doi not in seen_doi:
                seen_doi.add(doi)
                works.append({"doi": doi, "title": title, "year": w.get("year"),
                              "authors": (w.get("authors") or [None])[0], "cited_by": w.get("cited_by")})
    works = sorted(works, key=lambda w: -(w.get("cited_by") or 0))[:6]
    for w in works:
        doi = (w.get("doi") or "").lower()
        w["relevance"] = RELEVANCE_BY_DOI.get(doi) or (
            f"Retrieved by the related-work search. The paper's claim is its title, "
            f"'{w.get('title')}'. It is context only and is not a source of the novelty rates."
        )
        w.pop("cited_by", None)

    # ---------------------------------------------------------------- result.json
    direction = "higher than the comparator, as a full-window slope" if primary["estimate"] > 0 else \
                "lower than the comparator, as a full-window slope" if primary["estimate"] < 0 else "flat"
    # Task wording targets journal papers; the pre-registered slope on PUBLICATION-only rows does not
    # exclude zero, so the paper-focused directional answer is inconclusive even when dated docs
    # (including patents) show a positive gap slope.
    status = "inconclusive" if not pub_ok else ("completed" if ci_excludes_zero else "inconclusive")

    def kf(claim, v, unit, ci=None, n=None, method=None, extra=None):
        o = {"claim": claim, "value": rnd(v), "unit": unit, "n": int(n)}
        if ci is not None:
            o["ci"] = f"[{rnd(ci[0])}, {rnd(ci[1])}] 95%"
        if method:
            o["method"] = method
        if extra:
            o.update(extra)
        return o

    year_method = (f"mean of annual rates; percentile bootstrap resampling years, {N_BOOT} resamples, "
                   f"seed {SEED}. The interval's n is the number of years. Scaffold-year totals are in "
                   f"provenance.scaffold_year_observations and are not the resampling unit.")
    key_findings = [
        kf(f"Theil-Sen slope of the year-by-year scaffold novelty difference (T. cruzi antiparasitic "
           f"minus comparator kinases), 2005-2025. Pre-registered decision-rule summary of D(t): the "
           f"novelty gap is {direction}. Read it as the linear summary of the early-versus-late level "
           f"shift, not as a constant annual change inside either window",
           primary["estimate"], "percentage points per year", primary["ci"], len(ys), primary["method"],
           {"effect_size": f"{primary['estimate']:.4f} pp/yr over {len(ys)} years"}),
        kf("Difference of mean scaffold-novelty gaps on PUBLICATION documents only, late years "
           "2017-2025 minus early years 2005-2016 (paper-only recomputation; patents excluded)",
           pub_gap_late_minus_early["estimate"], "percentage points", pub_gap_late_minus_early["ci"],
           pub_gap_late_minus_early["n"], pub_gap_late_minus_early["method"]),
        kf("Difference of mean scaffold-novelty gaps, late document years 2017-2025 minus early "
           "document years 2005-2016 (T. cruzi antiparasitic minus comparator kinases). Post-hoc "
           "level contrast around the 2016 comparator scaffold flood; years resampled within each window",
           gap_late_minus_early["estimate"], "percentage points", gap_late_minus_early["ci"],
           gap_late_minus_early["n"], gap_late_minus_early["method"]),
        kf("Mean scaffold novelty gap, antiparasitic minus comparator, over document years 2005-2016 "
           "(post-hoc early window, which includes the 2016 flood year)",
           mean_gap_early["estimate"], "percentage points", mean_gap_early["ci"],
           mean_gap_early["n"],
           f"mean of {mean_gap_early['n']} annual gaps; percentile bootstrap resampling years, "
           f"{N_BOOT} resamples, seed {SEED}"),
        kf("Mean scaffold novelty gap, antiparasitic minus comparator, over document years 2017-2025 "
           "(post-hoc late window, after 2016 scaffolds sit in the comparator prior)",
           mean_gap_late["estimate"], "percentage points", mean_gap_late["ci"],
           mean_gap_late["n"],
           f"mean of {mean_gap_late['n']} annual gaps; percentile bootstrap resampling years, "
           f"{N_BOOT} resamples, seed {SEED}"),
        kf("Mean scaffold novelty gap over the full window (antiparasitic minus comparator)",
           mean_gap["estimate"], "percentage points", mean_gap["ci"], len(ys),
           f"mean of {len(ys)} annual gaps; percentile bootstrap resampling years, {N_BOOT} resamples, "
           f"seed {SEED}"),
        kf("Mean per-year scaffold novelty rate, T. cruzi antiparasitic arm, full window",
           arm_levels["antiparasitic"]["estimate"], "mean annual rate (0-100 scale)",
           arm_levels["antiparasitic"]["ci"], len(ys), year_method),
        kf("Mean per-year scaffold novelty rate, comparator kinase arm, full window",
           arm_levels["comparator"]["estimate"], "mean annual rate (0-100 scale)",
           arm_levels["comparator"]["ci"], len(ys), year_method),
        kf("Mean per-year scaffold novelty rate, comparator kinase arm, document years 2005-2016",
           window_arm["comparator"]["mean_early"]["estimate"], "mean annual rate (0-100 scale)",
           window_arm["comparator"]["mean_early"]["ci"],
           window_arm["comparator"]["mean_early"]["n"], year_method),
        kf("Mean per-year scaffold novelty rate, comparator kinase arm, document years 2017-2025",
           window_arm["comparator"]["mean_late"]["estimate"], "mean annual rate (0-100 scale)",
           window_arm["comparator"]["mean_late"]["ci"],
           window_arm["comparator"]["mean_late"]["n"], year_method),
        kf("Theil-Sen slope of the T. cruzi antiparasitic novelty curve alone, full window "
           "(not bias-controlled; the cumulative scaffold set grows whether or not the rate changes)",
           arm_slopes["antiparasitic"]["estimate"], "percentage points per year",
           arm_slopes["antiparasitic"]["ci"], len(ys), arm_slopes["antiparasitic"]["method"]),
        kf("Theil-Sen slope of the comparator kinase novelty curve alone, full window "
           "(not bias-controlled). This full-window slope is the drop from the early-window level "
           "to the late-window level; within-window comparator slopes are in provenance.window_slopes",
           arm_slopes["comparator"]["estimate"], "percentage points per year",
           arm_slopes["comparator"]["ci"], len(ys), arm_slopes["comparator"]["method"]),
    ]

    g_pack, dl_pack, r_pack = packed["generic"], packed["drop_largest"], packed["rarefied"]
    sensitivity = [
        {"what": "Generic (carbon-skeleton) Bemis-Murcko scaffolds instead of atom-typed scaffolds",
         "result": (f"{slope_sentence(g_pack)}. "
                    f"{'The interval includes zero, so this coarser scaffold definition does not exclude a flat gap under the pre-registered rule.' if not g_pack['ci_excludes_zero'] else 'The interval excludes zero with the same sign as the primary slope.'}"),
         "holds": prereg_holds["generic_scaffold"]},
        {"what": "Exclude the single largest contributing document (most distinct molecules) per arm-year",
         "result": (f"{slope_sentence(dl_pack)} after dropping {dropped_docs['antiparasitic']} "
                    f"antiparasitic and {dropped_docs['comparator']} comparator arm-year documents. "
                    f"Dropping one document per year leaves the 2016 comparator "
                    f"flood in the series."),
         "holds": prereg_holds["drop_largest_document"]},
        {"what": (f"Rarefaction: each arm-year subsampled to the smaller arm's distinct-molecule count, "
                  f"{N_RAREFY} seeded repeats averaged"),
         "result": slope_sentence(r_pack),
         "holds": prereg_holds["rarefied"]},
        {"what": ("Triangulation: per-year distinct ChEMBL documents in the antiparasitic arm against "
                  "Europe PMC per-year counts of T. cruzi/Chagas medicinal-chemistry publications"),
         "result": (f"Spearman rho = {rnd(rho)} (two-sided p = {round(rho_p, 5)}), 95% CI "
                    f"[{rnd(rho_lo)}, {rnd(rho_hi)}] from a year-resample bootstrap ({rho_nvalid} valid "
                    f"resamples of {len(YEARS)} years). The correlation is a volume check only. It is "
                    f"not a test of scaffold novelty, and no second source produces a novelty series. "
                    f"The year-resample interval includes zero, so the triangulation check does not "
                    f"hold under interval exclusion."),
         "holds": triangulation_holds},
        {"what": ("Post-hoc (not pre-registered): mean novelty gap in 2017-2025 minus mean novelty gap "
                  "in 2005-2016, years resampled within each window"),
         "result": (f"late minus early = {packed['gap_late_minus_early']['estimate']:+.4f} percentage "
                    f"points, 95% CI [{packed['gap_late_minus_early']['ci'][0]:+.4f}, "
                    f"{packed['gap_late_minus_early']['ci'][1]:+.4f}], n_early="
                    f"{packed['gap_early_mean']['n']}, n_late={packed['gap_late_mean']['n']}. "
                    f"Early mean gap {packed['gap_early_mean']['estimate']:+.4f} "
                    f"[{packed['gap_early_mean']['ci'][0]:+.4f}, {packed['gap_early_mean']['ci'][1]:+.4f}]; "
                    f"late mean gap {packed['gap_late_mean']['estimate']:+.4f} "
                    f"[{packed['gap_late_mean']['ci'][0]:+.4f}, {packed['gap_late_mean']['ci'][1]:+.4f}]. "
                    f"The cut was chosen after seeing the 2016 scaffold flood."),
         "holds": level_ok},
        {"what": ("Post-hoc (not pre-registered): the positive full-window gap slope persists inside "
                  "2005-2016 and inside 2017-2025"),
         "result": (f"Early-window gap {slope_sentence(packed['gap_early_slope'])}. "
                    f"Late-window gap {slope_sentence(packed['gap_late_slope'])}. "
                    f"Comparator novelty slope early {slope_sentence(pack_est(window_arm['comparator']['slope_early']))}; "
                    f"late {slope_sentence(pack_est(window_arm['comparator']['slope_late']))}. "
                    f"Antiparasitic novelty slope early {slope_sentence(pack_est(window_arm['antiparasitic']['slope_early']))}; "
                    f"late {slope_sentence(pack_est(window_arm['antiparasitic']['slope_late']))}. "
                    f"A full-window slope whose pieces do not share its sign is a between-window shift."),
         "holds": within_persists},
        {"what": ("Post-hoc (not pre-registered): remove document year 2016 from both arms, so those "
                  "scaffolds are neither in that year's rate nor in the later prior, and recompute the gap slope"),
         "result": (f"{slope_sentence(packed['drop_2016'])}. "
                    f"The sign {'matches' if packed['drop_2016']['estimate'] is not None and _sgn(packed['drop_2016']['estimate']) == _sgn(primary['estimate']) else 'does not match'} "
                    f"the primary slope."),
         "holds": persists(packed["drop_2016"])},
        {"what": ("Post-hoc (not pre-registered): keep only documents with doc_type PUBLICATION "
                  "(drop patents and any other non-paper) and recompute the gap slope"),
         "result": (f"{slope_sentence(packed['publication_only'])}. "
                    f"Documents typed: {dict(type_counts)}. Unresolved document ids: "
                    f"{type_counts.get('UNRESOLVED', 0)}. "
                    f"The sign {'matches' if packed['publication_only']['estimate'] is not None and _sgn(packed['publication_only']['estimate']) == _sgn(primary['estimate']) else 'does not match'} "
                    f"the primary slope."),
         "holds": pub_ok},
        {"what": ("Post-hoc (not pre-registered): PUBLICATION-only late-minus-early mean gap "
                  "(2017-2025 minus 2005-2016), years resampled within each window"),
         "result": (f"late minus early = {packed['publication_late_minus_early']['estimate']:+.4f} "
                    f"percentage points, 95% CI "
                    f"[{packed['publication_late_minus_early']['ci'][0]:+.4f}, "
                    f"{packed['publication_late_minus_early']['ci'][1]:+.4f}]. "
                    f"Early mean {rnd(pub_mean_gap_early['estimate']):+.4f} "
                    f"[{rnd(pub_mean_gap_early['ci'][0]):+.4f}, {rnd(pub_mean_gap_early['ci'][1]):+.4f}]; "
                    f"late mean {rnd(pub_mean_gap_late['estimate']):+.4f} "
                    f"[{rnd(pub_mean_gap_late['ci'][0]):+.4f}, {rnd(pub_mean_gap_late['ci'][1]):+.4f}]. "
                    f"This is the paper-focused level contrast; its interval "
                    f"{'excludes' if pub_level_ok else 'includes'} zero."),
         "holds": pub_level_ok},
        {"what": ("Post-hoc (not pre-registered): comparator restricted to assay confidence_score 9 "
                  "(direct single-protein assignments) on the repaired pull; antiparasitic arm unchanged"),
         "result": (f"{slope_sentence(packed['confidence_score_9_comparator'])}. "
                    f"Late-minus-early level shift "
                    f"{packed['confidence9_late_minus_early']['estimate']:+.4f} percentage points, "
                    f"95% CI [{packed['confidence9_late_minus_early']['ci'][0]:+.4f}, "
                    f"{packed['confidence9_late_minus_early']['ci'][1]:+.4f}]. "
                    f"Comparator rows at score 9: {len(cs9_recs)} of {len(repaired)}. "
                    f"2016 score-9 novelty {cs9_2016_nov}% on {cs9_2016_n_scaf} scaffolds "
                    f"against {rnd(curves['comparator'][FLOOD_YEAR], 4)}% on "
                    f"{counts['comparator'][FLOOD_YEAR][1]} scaffolds in the primary pooled arm."),
         "holds": persists(packed["confidence_score_9_comparator"])},
        {"what": ("Post-hoc (not pre-registered): leave-one-year-out Theil-Sen slopes of D(t). "
                  "The omitted year leaves the fit; its scaffolds stay in the prior"),
         "result": (f"minimum slope {rnd(loyo_min[1]):+.4f} pp/yr when {loyo_min[0]} is omitted; "
                    f"maximum {rnd(loyo_max[1]):+.4f} pp/yr when {loyo_max[0]} is omitted. "
                    f"{'Every' if loyo_all_positive else 'Not every'} omitted year leaves a positive slope. "
                    f"This check does not take the 2016 scaffolds out of the cumulative prior."),
         "holds": bool(loyo_all_positive)},
    ]
    for name, tid in KINASES:
        pk = packed[name]
        sensitivity.append({
            "what": (f"Post-hoc (not pre-registered): gap slope with only {name} ({tid}) as the comparator. "
                     f"Target ids come from a re-fetch that includes assay_chembl_id; the original field "
                     f"projection had returned null target_chembl_id on some pages"),
            "result": (f"{slope_sentence(pk)}. Activity rows {kinase_meta[name]['n_activity_rows']}, "
                       f"molecules {kinase_meta[name]['n_molecules']}, "
                       f"molecules in 2016 {kinase_meta[name]['n_molecules_in_2016']}, "
                       f"years in the gap {kinase_meta[name]['n_years_in_gap']}. "
                       f"The sign {'matches' if pk['estimate'] is not None and _sgn(pk['estimate']) == _sgn(primary['estimate']) else 'does not match'} "
                       f"the primary slope."),
            "holds": persists(pk),
        })

    cs9_share = round(n_cs9 / n_joined, 4) if n_joined else None
    result = {
        "slug": "scaffold-novelty-over-time",
        "question": ("Across 2005-2025, has the rate at which antiparasitic bioactivity papers introduce "
                     "previously unseen Bemis-Murcko scaffolds risen, fallen or stayed flat, relative to "
                     "the same measure in a commercially-developed comparator target class?"),
        "status": status,
        "key_findings": key_findings,
        "data": {
            "sources": [
                {"name": "ChEMBL activity endpoint, T. cruzi arm (pchembl_value present, one query per "
                         "document year 2005-2025 plus a pre-2005 burn-in query)",
                 "query": "target_organism=Trypanosoma cruzi&pchembl_value__isnull=false&document_year=<year>",
                 "n_records": n_rows["antiparasitic"], "retrieved_at": retrieved},
                {"name": "ChEMBL activity endpoint, comparator kinase arm (CDK2 CHEMBL301, ABL1 "
                         "CHEMBL1862, PIM1 CHEMBL2147), primary field projection",
                 "query": ("target_chembl_id__in=CHEMBL301,CHEMBL1862,CHEMBL2147"
                           "&pchembl_value__isnull=false&document_year=<year>"),
                 "n_records": n_rows["comparator"], "retrieved_at": retrieved},
                {"name": "ChEMBL activity endpoint, comparator arm re-fetched with assay_chembl_id so "
                         "target_chembl_id and assay confidence can be read. Used for the kinase split "
                         "and the confidence_score tally, not as a replacement for the primary rows",
                 "query": ("target_chembl_id__in=CHEMBL301,CHEMBL1862,CHEMBL2147"
                           "&pchembl_value__isnull=false&document_year=<year>&only=...assay_chembl_id"),
                 "n_records": len(repaired), "retrieved_at": retrieved},
                {"name": "ChEMBL document endpoint, doc_type for documents in either arm",
                 "query": "document_chembl_id__in=<batch>",
                 "n_records": len(doc_types), "retrieved_at": retrieved},
                {"name": "Europe PMC search, per-year T. cruzi / Chagas medicinal-chemistry publication counts",
                 "query": epmc_q + " AND (FIRST_PDATE:[<year>-01-01 TO <year>-12-31])",
                 "n_records": int(sum(epmc_counts.values())), "retrieved_at": retrieved},
            ],
            "n_records_analysed": int(n_dated_rows["antiparasitic"] + n_dated_rows["comparator"]),
            "datasets": [
                {"key": "chembl", "title": "ChEMBL bioactivity database (REST API, data release served at "
                                           "https://www.ebi.ac.uk/chembl/api/data)",
                 "url": "https://www.ebi.ac.uk/chembl/api/data",
                 "n_records": int(n_rows["antiparasitic"] + n_rows["comparator"])},
                {"key": "europepmc", "title": "Europe PMC RESTful search (SRC:MED subset)",
                 "url": "https://www.ebi.ac.uk/europepmc/webservices/rest",
                 "n_records": int(sum(epmc_counts.values()))},
                {"key": "openalex", "title": "OpenAlex works index (related-work search and DOI verification)",
                 "url": "https://api.openalex.org", "n_records": len(works)},
            ],
            "provenance": {
                "chembl_total_counts": totals,
                "tcruzi_pchembl_rows_total": int(total_tcruzi),
                "tcruzi_pchembl_rows_without_document_year": int(undated),
                "comparator_pchembl_rows_total": int(total_comp),
                "comparator_pchembl_rows_without_document_year": int(undated_comp),
                "dated_share_of_pchembl_rows": {
                    "antiparasitic": rnd((total_tcruzi - undated) / total_tcruzi * 100, 2)
                    if total_tcruzi else None,
                    "comparator": rnd((total_comp - undated_comp) / total_comp * 100, 2)
                    if total_comp else None,
                },
                "gap_lag1_autocorrelation": rnd(lag1_autocorr, 4) if math.isfinite(lag1_autocorr) else None,
                "primary_slope_year_iid_bootstrap": pack_est(primary),
                "primary_slope_circular_moving_block_bootstrap": {
                    str(bl): pack_est(moving_block_slopes[bl]) for bl in (3, 4, 5)
                },
                "dated_pchembl_rows_analysed": {a: int(n_dated_rows[a]) for a in ARMS},
                "distinct_molecules": {a: int(arms[a]["n_mols"]) for a in ARMS},
                "distinct_scaffolds": {a: int(n_scaf[a]) for a in ARMS},
                "new_scaffolds_in_window": {a: int(n_new_total[a]) for a in ARMS},
                "scaffold_year_observations": {a: int(n_scaf_year_obs[a]) for a in ARMS},
                "smiles_parse_failures": {a: int(arms[a]["n_failed"]) for a in ARMS},
                "acyclic_molecules_without_scaffold": {a: int(arms[a]["n_acyclic"]) for a in ARMS},
                "years_with_both_arms_defined": len(ys),
                "years_dropped_for_empty_arm": len(YEARS) - len(ys),
                "novelty_percent_by_year": {a: {str(t): rnd(curves[a][t], 4) for t in ys} for a in ARMS},
                "novelty_gap_by_year": {str(t): rnd(x, 4) for t, x in zip(ys, d)},
                "per_year": year_table,
                "comparator_scaffold_vintage": vintages,
                "comparator_2016_by_doc_type": comp_2016,
                "antiparasitic_2016_by_doc_type": anti_2016,
                "comparator_largest_document_2016": largest_2016,
                "document_type_counts": dict(type_counts),
                "n_documents_typed": len(doc_types),
                "n_documents_requested": len(all_docs),
                "publication_only_years": len(pub_ys),
                "publication_only_scaffold_counts": {
                    a: {str(t): int(pub_counts[a][t][1]) for t in pub_ys} for a in ARMS
                },
                "publication_only_window_means": {
                    "gap_early": pack_est(pub_mean_gap_early),
                    "gap_late": pack_est(pub_mean_gap_late),
                    "gap_late_minus_early": packed["publication_late_minus_early"],
                },
                "confidence_score_9_comparator_sensitivity": {
                    "n_activity_rows": len(cs9_recs),
                    "slope": packed["confidence_score_9_comparator"],
                    "gap_late_minus_early": packed["confidence9_late_minus_early"],
                    "novelty_percent_2016": cs9_2016_nov,
                    "n_scaffolds_2016": cs9_2016_n_scaf,
                },
                "comparator_2016_confidence_rows": {
                    "confidence_score_8": len(cs8_2016_rows),
                    "confidence_score_9": len(cs9_2016_rows),
                },
                "window_means": {
                    "early": "2005-2016",
                    "late": "2017-2025",
                    "cut_note": ("Post-hoc. Early includes 2016, the year the comparator scaffold flood "
                                 "enters. Late is every later year, when those scaffolds are in the prior."),
                    "gap_early": packed["gap_early_mean"],
                    "gap_late": packed["gap_late_mean"],
                    "gap_late_minus_early": packed["gap_late_minus_early"],
                    "antiparasitic_early": pack_est(window_arm["antiparasitic"]["mean_early"]),
                    "antiparasitic_late": pack_est(window_arm["antiparasitic"]["mean_late"]),
                    "comparator_early": pack_est(window_arm["comparator"]["mean_early"]),
                    "comparator_late": pack_est(window_arm["comparator"]["mean_late"]),
                },
                "window_slopes": {
                    "gap_early": packed["gap_early_slope"],
                    "gap_late": packed["gap_late_slope"],
                    "antiparasitic_early": pack_est(window_arm["antiparasitic"]["slope_early"]),
                    "antiparasitic_late": pack_est(window_arm["antiparasitic"]["slope_late"]),
                    "comparator_early": pack_est(window_arm["comparator"]["slope_early"]),
                    "comparator_late": pack_est(window_arm["comparator"]["slope_late"]),
                },
                "leave_one_year_out": {
                    "min_slope_pp_per_year": rnd(loyo_min[1]),
                    "min_slope_year_omitted": loyo_min[0],
                    "max_slope_pp_per_year": rnd(loyo_max[1]),
                    "max_slope_year_omitted": loyo_max[0],
                    "all_positive": loyo_all_positive,
                    "slopes": {str(t): rnd(s) for t, s in loyo},
                },
                "kinase_split": kinase_meta,
                "kinase_slopes": {name: packed[name] for name, _tid in KINASES},
                "comparator_row_overlap": {
                    "n_molecule_years_primary": len(orig_my),
                    "n_molecule_years_repaired": len(repair_my),
                    "n_intersection": len(orig_my & repair_my),
                    "share_of_primary_in_repaired": round(len(orig_my & repair_my) / len(orig_my), 4) if orig_my else None,
                },
                "target_chembl_id_null_rows_primary_projection": int(n_target_null_original),
                "target_chembl_id_null_rows_repaired": int(n_target_null_repaired),
                "assay_type_null_rows_repaired": int(n_assay_null_repaired),
                "comparator_assay_type_rows_repaired": dict(assay_type_rows),
                "comparator_confidence_score_rows": dict(cs_rows),
                "comparator_confidence_rows_joined": int(n_joined),
                "comparator_confidence_9_rows": int(n_cs9),
                "comparator_confidence_9_share_of_joined": cs9_share,
                "n_comparator_assays_fetched": len(assays),
                "n_comparator_assay_ids": len(assay_ids),
                "chembl_documents_by_year": {str(t): int(chembl_docs[t]) for t in YEARS},
                "europepmc_publications_by_year": {str(t): int(epmc_counts[t]) for t in YEARS},
                "spearman_rho_chembl_vs_europepmc": rnd(rho),
                "spearman_p_value": round(rho_p, 5),
                "spearman_rho_ci": [rnd(rho_lo), rnd(rho_hi)],
                "sensitivity_slopes_pp_per_year": {
                    "generic_scaffold": g_pack["estimate"],
                    "drop_largest_document": dl_pack["estimate"],
                    "rarefied": r_pack["estimate"],
                    "drop_2016_from_history": packed["drop_2016"]["estimate"],
                    "publication_only": packed["publication_only"]["estimate"],
                    "confidence_score_9_comparator": packed["confidence_score_9_comparator"]["estimate"],
                    **{name: packed[name]["estimate"] for name, _tid in KINASES},
                },
                "n_preregistered_sign_checks_holding": int(n_holds),
                "generic_scaffold_ci_excludes_zero": bool(g_pack["ci_excludes_zero"]),
                "drop_largest_ci_excludes_zero": bool(dl_pack["ci_excludes_zero"]),
                "rarefied_ci_excludes_zero": bool(r_pack["ci_excludes_zero"]),
                "primary_ci_excludes_zero": ci_excludes_zero,
                "within_year_band": (f"document-cluster bootstrap of the scaffold-set novelty rate, "
                                     f"prior set held fixed, {N_DOC_BOOT} resamples, seed {SEED}. "
                                     f"Descriptive only: distinct-scaffold rates do not support a valid "
                                     f"iid or document-bootstrap percentile interval on the cumulative "
                                     f"novelty statistic (see METHODS). Bands show document resampling "
                                     f"uncertainty with the prior held fixed."),
                "gap_figure_band": ("year-block bootstrap envelope of the Theil-Sen line with level "
                                    "re-estimated on every resample, so the band has width at the mean year"),
                "assay_filters": (
                    "pchembl_value present (IC50/Ki/EC50 on -log10(M)). assay_type is not restricted. "
                    f"On the repaired comparator pull, {n_cs9} of {n_joined} joined activity rows have "
                    f"assay confidence_score 9 (share {cs9_share}). The T. cruzi arm is selected by "
                    "target_organism and is whole-organism phenotypic data; confidence_score is not "
                    "applied to it, because a phenotypic assay is often scored 1 for lack of a molecular "
                    "target rather than for poor data. The primary series uses the original field "
                    f"projection, in which {n_target_null_original} comparator rows came back with a null "
                    "target_chembl_id; the repaired pull has {n_target_null_repaired} null targets."
                ),
                "confidence_rule": (
                    "0.40 if the pre-registered slope CI excludes 0, the post-hoc late-minus-early gap "
                    "CI excludes 0 on the positive side, and the PUBLICATION-only slope does the same; "
                    "0.35 if the first two hold and the publication-only slope does not; 0.30 if only "
                    "the pre-registered slope CI excludes 0; 0.25 otherwise. Capped because the window "
                    "cut was chosen after seeing 2016, the comparator is three kinases, and undated "
                    "T. cruzi deposits are out of the series."
                ),
                "seed": SEED, "n_boot": N_BOOT, "n_rarefy": N_RAREFY, "n_doc_boot": N_DOC_BOOT,
                "future_confirmatory_rule": (
                    "A later replication that wants to test the level shift, rather than re-use this "
                    "post-hoc cut, should pre-register: mean D(2017-2025) minus mean D(2005-2016), with "
                    "a 95% CI from resampling years within each window, excludes 0."
                ),
            },
        },
        "sensitivity": sensitivity,
        "limitations": [
            f"ChEMBL records what was deposited. {int(undated)} of {int(total_tcruzi)} pChEMBL-valued "
            f"T. cruzi activity rows have no document year. They are deposited screening sets, and the "
            f"activity payload has no deposition timestamp, so they cannot be placed on the year axis. "
            f"Every rate below is a rate in dated documents (papers and patents that carry a year), "
            f"not a rate for the tested chemistry of the field.",
            "The pre-registered full-window slope is the decision-rule number. The series it summarises "
            "is a level shift between 2005-2016 and 2017-2025. Within-window gap slopes are a separate "
            "post-hoc description. The 2017 cut was chosen after seeing the 2016 comparator flood, so "
            "the level-shift interval is descriptive.",
            "Scaffold novelty is novelty relative to the prior content of the same ChEMBL arm, not to "
            "the chemical literature as a whole. A scaffold already known from another disease area "
            "counts as new here. Patents are dated documents and enter the primary series; the "
            "PUBLICATION-only sensitivity is the paper-only recomputation.",
            "The comparator arm is three human kinases, not commercial medicinal chemistry as a whole. "
            "The per-kinase split asks whether one of the three carries the gap.",
            "The T. cruzi arm is whole-organism phenotypic data (target_organism filter). "
            "confidence_score is a target-assignment score and is not used to drop those rows. "
            f"Comparator confidence_score was measured on the repaired pull: {n_cs9} of {n_joined} "
            f"joined rows are score 9 ({len(assays)} of {len(assay_ids)} assay ids returned a record).",
            f"The primary activity projection returned null target_chembl_id on "
            f"{n_target_null_original} comparator rows. A second pull with assay_chembl_id in the field "
            f"list returned {n_target_null_repaired} null targets. Kinase attribution uses the second pull. "
            f"Molecule-year overlap with the primary comparator pull is in provenance.comparator_row_overlap.",
            "assay_type is not restricted within arms. pChEMBL normalisation puts potencies on one "
            "scale; it does not make a whole-cell antiparasitic readout the same measurement as a "
            "kinase binding assay.",
            "The Bemis-Murcko definition strips side chains, so one scaffold can group compounds with "
            "unrelated pharmacology.",
            "Identifier resolution: molecules are ChEMBL ids with the SMILES ChEMBL returns. "
            f"RDKit parse failures: antiparasitic {int(arms['antiparasitic']['n_failed'])}, "
            f"comparator {int(arms['comparator']['n_failed'])}. "
            f"Acyclic molecules with no Murcko scaffold: antiparasitic "
            f"{int(arms['antiparasitic']['n_acyclic'])}, comparator {int(arms['comparator']['n_acyclic'])}.",
            "With 21 annual points a block-bootstrap interval on a Theil-Sen slope is itself noisy. "
            "The within-year bands resample documents and hold the prior scaffold set fixed, so they "
            "do not carry uncertainty about which scaffolds were already known.",
            "Europe PMC triangulation checks document volume. It does not check scaffold novelty. "
            "No independent novelty series was available, and confidence is capped for that.",
        ],
        "confidence": confidence,
        "figures": [
            {"file": "figures/novelty_curves.png",
             "caption": "Per-year share of each arm's scaffolds that appear in no earlier year of that "
                        "arm. Bands are 95% document-cluster bootstraps within the year; the prior "
                        "scaffold set is held fixed. The antiparasitic full-window slope interval "
                        "includes zero. The comparator full-window slope is the drop between the "
                        "early-window level and the late-window level."},
            {"file": "figures/novelty_gap.png",
             "caption": "Antiparasitic minus comparator novelty. Horizontal spans are the 2005-2016 and "
                        "2017-2025 means with year-resample intervals. The dashed line is the "
                        "pre-registered full-window Theil-Sen fit. The shaded envelope is a year-block "
                        "bootstrap of that line with the level re-estimated on every resample, so the "
                        "band has width at the mean year. It is uncertainty of the fitted line, not a "
                        "prediction interval for each year. The dotted line marks the break after 2016."},
            {"file": "figures/slope_sensitivity.png",
             "caption": "Theil-Sen slope of the novelty gap for the pre-registered variants and the "
                        "post-hoc checks (drop 2016 from the history, publications only, and each kinase "
                        "alone), with 95% year-block-bootstrap intervals."},
            {"file": "figures/volume.png",
             "caption": "Distinct Bemis-Murcko scaffolds per arm-year, the denominator of the novelty "
                        "rate. The labelled comparator point is the 2016 flood. Molecule counts for the "
                        "same years are in provenance.per_year."},
        ],
        "countries": ["AR", "BO", "BR", "CL", "CO", "CR", "EC", "SV", "GT", "HN", "MX", "NI", "PA", "PY",
                      "PE", "UY", "VE"],
        "related_work": works,
        "capability_gaps": [
            "no deposition timestamp on undated ChEMBL screening-set activities, so those rows cannot "
            "be placed on a year axis",
            "no patent-text source (PatentsView needs a key); patent documents are counted via ChEMBL "
            "doc_type but their claims are not read",
            "no compound-screening-library catalogue (vendor or open-screening-set composition) to "
            "test the screening-library-access explanation directly",
        ],
        "preregistered": True,
        "exploratory": False,
        "capsule": capsule(prereg_path="briefs/scaffold-novelty-over-time/prereg.json"),
        "runtime_s": round(time.time() - t0, 1),
        "model": "grok-4.7 (revision after review)",
    }

    (out / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    errs = validate_result(out / "result.json")
    print("VALIDATOR:", "OK" if not errs else "\n".join(errs))
    print(f"primary slope {primary['estimate']:+.4f} pp/yr CI "
          f"[{primary['ci'][0]:+.4f}, {primary['ci'][1]:+.4f}]  years={len(ys)}  "
          f"prereg_sign_holds={n_holds}/4  rho={rho:.4f}")
    print(f"level late-early {gap_late_minus_early['estimate']:+.4f} "
          f"CI [{gap_late_minus_early['ci'][0]:+.4f}, {gap_late_minus_early['ci'][1]:+.4f}]")
    print(f"early mean {mean_gap_early['estimate']:+.4f} late mean {mean_gap_late['estimate']:+.4f}")
    print(f"within slopes early {slope_gap_early['estimate']:+.4f} late {slope_gap_late['estimate']:+.4f}")
    print(f"drop2016 {sens_drop_flood['estimate']:+.4f} pub {sens_pub['estimate']:+.4f}")
    for name, _tid in KINASES:
        print(f"  {name} {kinase_slopes[name]['estimate']:+.4f} "
              f"CI [{kinase_slopes[name]['ci'][0]:+.4f}, {kinase_slopes[name]['ci'][1]:+.4f}] "
              f"n={kinase_slopes[name]['n']}")
    print(f"confidence {confidence} cs9 {n_cs9}/{n_joined} null_target {n_target_null_original}->"
          f"{n_target_null_repaired} overlap {len(orig_my & repair_my)}/{len(orig_my)}")
    print(f"doc types {dict(type_counts)} largest2016 {largest_2016}")
    print(f"rows: {n_rows} dated: {n_dated_rows} runtime {result['runtime_s']}s")
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    main(ap.parse_args().out)
