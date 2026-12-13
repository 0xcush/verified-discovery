"""Cheminformatics over ChEMBL/PubChem SMILES.

This module exists to let a worker say something defensible about a set of molecules. Two traps it is
built around (docs/BIOTECH_STRATEGY.md section 4):

  * **Frequent hitters and assay artefacts.** A compound active against everything is usually an
    aggregator, a redox cycler or a covalent promiscuous binder, not a lead. `pains_flags` gives the
    substructure half of that check; the target-count half lives in `bio.chembl.ChEMBL.promiscuity`.
    Use both before calling a scaffold promising.
  * **Activity cliffs.** Near-identical structures can differ by orders of magnitude in potency, so a
    structure-activity conclusion drawn from a handful of analogues is fragile. `activity_cliffs`
    quantifies how cliff-ridden a dataset is, so a worker can report that fragility instead of ignoring it.

Every function that parses SMILES can fail on real database content (ChEMBL contains entries RDKit will
not sanitize). Parsing failures are returned, never silently dropped, and callers are expected to report
the failure count in `result.json.limitations`.
"""
from __future__ import annotations

import math
from collections import defaultdict

_IMPORT_HINT = ("rdkit is required for lib/biotech/chem.py. Install it into the project venv with:\n"
                "    .venv/bin/pip install rdkit")

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, Crippen, Descriptors, QED, rdMolDescriptors
    from rdkit.Chem.Scaffolds import MurckoScaffold
    from rdkit.Chem import DataStructs
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
    RDLogger.DisableLog("rdApp.*")        # RDKit's parse warnings go to our return values instead
    HAVE_RDKIT = True
except ImportError:  # pragma: no cover - exercised only when the dependency is absent
    HAVE_RDKIT = False

__all__ = ["standardize", "descriptors", "lipinski_violations", "ro3", "leadlike", "fingerprint",
           "similarity", "scaffold", "scaffold_clusters", "diversity", "pains_flags", "activity_cliffs",
           "HAVE_RDKIT"]

_PAINS_CATALOG = None


def _require():
    if not HAVE_RDKIT:
        raise ImportError(_IMPORT_HINT)


def _mol(smiles):
    """Parse to an RDKit mol, returning (mol, reason). `mol` is None when parsing or sanitization fails."""
    _require()
    if smiles is None:
        return None, "smiles is None"
    s = str(smiles).strip()
    if not s:
        return None, "empty string"
    m = Chem.MolFromSmiles(s)
    if m is None:
        return None, "RDKit could not parse or sanitize the SMILES"
    if m.GetNumAtoms() == 0:
        return None, "parsed to zero atoms"
    return m, None


def standardize(smiles):
    """Canonical SMILES, or (None, reason) on failure.

    Returns a dict so a caller can count failures rather than discovering them as silent Nones later.
    The standardization here is deliberately light: parse, sanitize, strip stereo-free canonicalization is
    NOT applied, and salts are NOT stripped, because which salt form was tested can matter for potency.
    If you need the parent fragment, take the largest component yourself and say so in the brief.
    """
    m, reason = _mol(smiles)
    if m is None:
        return {"smiles": None, "ok": False, "reason": reason, "input": smiles}
    return {"smiles": Chem.MolToSmiles(m), "ok": True, "reason": None, "input": smiles,
            "n_fragments": len(Chem.GetMolFrags(m))}


def descriptors(smiles):
    """Standard physicochemical descriptors.

    cLogP is Crippen's estimate, not a measurement, and is routinely off by a log unit for charged or
    unusual chemotypes. QED is a composite desirability score trained on oral drugs, so it penalises
    perfectly good non-oral chemistry. Treat both as coarse filters, never as evidence.
    """
    m, reason = _mol(smiles)
    if m is None:
        return {"ok": False, "reason": reason, "input": smiles}
    return {
        "ok": True, "input": smiles, "smiles": Chem.MolToSmiles(m),
        "mw": float(Descriptors.MolWt(m)),
        "clogp": float(Crippen.MolLogP(m)),
        "tpsa": float(rdMolDescriptors.CalcTPSA(m)),
        "hbd": int(rdMolDescriptors.CalcNumHBD(m)),
        "hba": int(rdMolDescriptors.CalcNumHBA(m)),
        "rotatable_bonds": int(rdMolDescriptors.CalcNumRotatableBonds(m)),
        "aromatic_rings": int(rdMolDescriptors.CalcNumAromaticRings(m)),
        "fraction_csp3": float(rdMolDescriptors.CalcFractionCSP3(m)),
        "heavy_atoms": int(m.GetNumHeavyAtoms()),
        "qed": float(QED.qed(m)),
        "formal_charge": int(Chem.GetFormalCharge(m)),
    }


def lipinski_violations(smiles):
    """Count of Lipinski rule-of-five violations, with the individual flags.

    The rule describes the distribution of orally absorbed drugs circa 1997. It is a description, not a
    law: many approved drugs violate it, and violations say nothing at all about non-oral routes. Report
    it as a property of the set, never as a pass/fail on a compound.
    """
    d = descriptors(smiles)
    if not d["ok"]:
        return d
    flags = {"mw_gt_500": d["mw"] > 500, "clogp_gt_5": d["clogp"] > 5,
             "hbd_gt_5": d["hbd"] > 5, "hba_gt_10": d["hba"] > 10}
    return {"ok": True, "input": smiles, "violations": int(sum(flags.values())), "flags": flags,
             "note": "Lipinski is descriptive of oral drugs, not a validity criterion"}


def ro3(smiles):
    """Astex rule-of-three fragment criteria (MW < 300, cLogP <= 3, HBD <= 3, HBA <= 3, RotB <= 3)."""
    d = descriptors(smiles)
    if not d["ok"]:
        return d
    flags = {"mw_lt_300": d["mw"] < 300, "clogp_le_3": d["clogp"] <= 3, "hbd_le_3": d["hbd"] <= 3,
             "hba_le_3": d["hba"] <= 3, "rotb_le_3": d["rotatable_bonds"] <= 3}
    return {"ok": True, "input": smiles, "passes": bool(all(flags.values())), "flags": flags,
            "note": "fragment-screening criteria; irrelevant to lead-sized compounds"}


def leadlike(smiles):
    """Lead-likeness flag (250 <= MW <= 350, cLogP <= 3.5, RotB <= 7).

    Lead-likeness matters because optimisation reliably adds mass and lipophilicity, so a starting point
    at the top of drug-like space has nowhere to go. Again descriptive, not prescriptive.
    """
    d = descriptors(smiles)
    if not d["ok"]:
        return d
    flags = {"mw_in_250_350": 250 <= d["mw"] <= 350, "clogp_le_3_5": d["clogp"] <= 3.5,
             "rotb_le_7": d["rotatable_bonds"] <= 7}
    return {"ok": True, "input": smiles, "leadlike": bool(all(flags.values())), "flags": flags}


def fingerprint(smiles, kind: str = "morgan", radius: int = 2, nbits: int = 2048):
    """Binary fingerprint. kind in {'morgan', 'rdkit', 'maccs'}.

    Fingerprint choice changes every downstream similarity number, sometimes substantially. Morgan radius 2
    at 2048 bits is the de facto default and is what Tanimoto conventions (0.85 as 'similar') were tuned
    on; those conventions do not transfer to other fingerprints. Always report which one you used.
    """
    _require()
    m, reason = _mol(smiles)
    if m is None:
        return None
    if kind == "morgan":
        return AllChem.GetMorganFingerprintAsBitVect(m, radius, nBits=nbits)
    if kind == "rdkit":
        return Chem.RDKFingerprint(m, fpSize=nbits)
    if kind == "maccs":
        from rdkit.Chem import MACCSkeys
        return MACCSkeys.GenMACCSKeys(m)
    raise ValueError(f"unknown fingerprint kind {kind!r}; use 'morgan', 'rdkit' or 'maccs'")


def similarity(a, b, kind: str = "morgan", radius: int = 2, nbits: int = 2048):
    """Tanimoto similarity between two SMILES. Returns None if either fails to parse.

    A Tanimoto of 0.85 is the usual 'similar' threshold for Morgan fingerprints, but it is a convention
    with weak empirical backing and it behaves differently for small molecules, where few bits are set.
    """
    _require()
    fa, fb = fingerprint(a, kind, radius, nbits), fingerprint(b, kind, radius, nbits)
    if fa is None or fb is None:
        return None
    return float(DataStructs.TanimotoSimilarity(fa, fb))


def scaffold(smiles, generic: bool = False):
    """Bemis-Murcko scaffold as SMILES, or None on parse failure.

    `generic=True` additionally strips atom types and bond orders, giving the carbon skeleton. Note that
    the Murcko definition removes all side chains, so two compounds with the same scaffold can have very
    different pharmacology; scaffold identity is a grouping heuristic, not a claim about mechanism.
    Acyclic molecules have an empty scaffold and are returned as '' rather than None, which is a real
    category you should count separately.
    """
    m, reason = _mol(smiles)
    if m is None:
        return None
    core = MurckoScaffold.GetScaffoldForMol(m)
    if generic:
        core = MurckoScaffold.MakeScaffoldGeneric(core)
    return Chem.MolToSmiles(core)


def scaffold_clusters(smiles_list, generic: bool = False):
    """Group SMILES by Bemis-Murcko scaffold.

    Returns clusters plus the parse-failure list, because scaffold counts are frequently reported without
    saying how many inputs never parsed, which silently inflates the singleton rate.
    """
    _require()
    clusters, failed, acyclic = defaultdict(list), [], []
    for s in smiles_list:
        core = scaffold(s, generic=generic)
        if core is None:
            failed.append(s)
        elif core == "":
            acyclic.append(s)
        else:
            clusters[core].append(s)
    sizes = sorted((len(v) for v in clusters.values()), reverse=True)
    n_ok = sum(sizes)
    return {
        "clusters": dict(clusters),
        "n_clusters": len(clusters),
        "n_parsed": n_ok + len(acyclic),
        "n_failed": len(failed),
        "failed": failed,
        "n_acyclic": len(acyclic),
        "acyclic": acyclic,
        "largest_cluster": sizes[0] if sizes else 0,
        "singletons": sum(1 for s in sizes if s == 1),
        "singleton_fraction": (sum(1 for s in sizes if s == 1) / len(sizes)) if sizes else float("nan"),
        "method": f"Bemis-Murcko{' generic' if generic else ''} scaffold grouping",
    }


def diversity(smiles_list, kind: str = "morgan", radius: int = 2, nbits: int = 2048, max_n: int = 1500):
    """Mean pairwise Tanimoto distance (internal diversity) of a compound set.

    Strongly dependent on fingerprint and on set size: the figure is only comparable between sets computed
    with identical settings, which is why they are echoed in the return value. Pairwise cost is O(n^2), so
    sets larger than `max_n` are rejected rather than silently sampled, because a sampled diversity number
    reported as an exact one is a quiet lie.
    """
    _require()
    smiles_list = list(smiles_list)
    if len(smiles_list) > max_n:
        raise ValueError(f"diversity: {len(smiles_list)} molecules exceeds max_n={max_n}; "
                         "subsample explicitly and report that you did")
    fps, failed = [], []
    for s in smiles_list:
        f = fingerprint(s, kind, radius, nbits)
        (fps if f is not None else failed).append(f if f is not None else s)
    n = len(fps)
    if n < 2:
        return {"mean_distance": float("nan"), "n": n, "n_failed": len(failed),
                "method": f"{kind} r={radius} nbits={nbits}", "note": "need at least 2 parseable molecules"}
    sims = []
    for i in range(n):
        sims.extend(DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:]))
    import numpy as np
    sims = np.asarray(sims, float)
    return {
        "mean_distance": float(1 - sims.mean()),
        "mean_similarity": float(sims.mean()),
        "median_similarity": float(np.median(sims)),
        "max_similarity": float(sims.max()),
        "n": n, "n_failed": len(failed), "n_pairs": len(sims),
        "method": f"mean pairwise Tanimoto, {kind} fingerprint radius={radius} nbits={nbits}",
        "note": "comparable only against sets computed with identical fingerprint settings",
    }


def _pains_catalog():
    global _PAINS_CATALOG
    if _PAINS_CATALOG is None:
        params = FilterCatalogParams()
        params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
        _PAINS_CATALOG = FilterCatalog(params)
    return _PAINS_CATALOG


def pains_flags(smiles):
    """PAINS (pan-assay interference) substructure alerts.

    What a PAINS hit means and does not mean: it means the compound contains a substructure that has
    historically produced frequent false positives in certain assay formats. It does NOT mean the compound
    is inactive, and several approved drugs carry PAINS substructures. The original filters were derived
    from one assay panel (AlphaScreen), so applying them to whole-cell antiparasitic data is an
    extrapolation. Report PAINS rate as a property of a hit list that warrants follow-up, never as grounds
    for declaring an individual compound an artefact.
    """
    m, reason = _mol(smiles)
    if m is None:
        return {"ok": False, "reason": reason, "input": smiles}
    cat = _pains_catalog()
    matches = cat.GetMatches(m)
    names = [e.GetDescription() for e in matches]
    return {"ok": True, "input": smiles, "n_alerts": len(names), "alerts": names,
            "flagged": bool(names),
            "note": "PAINS filters derive from AlphaScreen data; a hit is a reason to check, not a verdict"}


def activity_cliffs(pairs, sim_threshold: float = 0.7, potency_threshold: float = 1.0,
                    kind: str = "morgan", radius: int = 2, nbits: int = 2048, max_n: int = 1200):
    """Find activity cliffs in (smiles, potency) data and summarise the SAR landscape.

    `potency` should be on a log scale (pChEMBL, i.e. -log10 M). Passing raw IC50 in nanomolar will
    produce meaningless differences, so this is the single most important thing to get right here.

    A cliff is a pair with Tanimoto >= `sim_threshold` and |potency difference| >= `potency_threshold`.
    Returns a Structure-Activity Landscape Index (SALI = |dPotency| / (1 - similarity)) per cliff pair,
    which is the standard quantification, plus the fraction of similar pairs that are cliffs.

    A high cliff fraction means the SAR is discontinuous and a model fitted to this data will generalise
    badly; that is the actionable conclusion, and it should be reported whenever structure-activity
    claims are made from small sets.

    **An identical-structure pair is a replicate measurement, not a cliff.** Two records of the same
    compound at Tanimoto 1.0 with potencies 1.5 log apart satisfy the definition above exactly, and on
    a four-molecule panel with one such duplicate this function reported `cliff_fraction: 1.0`. Nothing
    structural separates those two molecules: the difference is between two measurements. How large
    that difference ordinarily is has now been measured — `biotech.replicates` puts the same-compound
    within-assay rate of a >= 1 log pChEMBL gap at **10.62% [9.05, 12.30]** on a six-human-target panel
    of 69,340 ChEMBL rows, and the inter-laboratory rate at 24.25% [22.20, 26.29] — so a cliff rate at
    a 1-log cut is near its own noise floor before any duplicate contamination is added.

    Similarity 1.0 is reported as identical because that is what the fingerprint can see. It covers
    genuine duplicates, stereoisomers Morgan does not distinguish at this radius, and bit collisions:
    in every one of those cases SALI's denominator is zero and the potency difference is not
    attributable to a structural difference this representation resolves.

    `n_cliffs`, `n_similar_pairs` and `cliff_fraction` report the stated definition and therefore
    include identical pairs. The subset that cannot be attributed to structure is reported alongside:
    `n_identical_pairs`, `n_identical_cliffs`, `n_duplicate_smiles`, and
    `n_cliffs_excluding_identical` / `cliff_fraction_excluding_identical`. **Report the excluding
    figure, or deduplicate before calling, and say which you did.**
    """
    _require()
    import numpy as np
    pairs = list(pairs)
    if len(pairs) > max_n:
        raise ValueError(f"activity_cliffs: {len(pairs)} molecules exceeds max_n={max_n}; subsample and say so")
    fps, pots, smis, failed = [], [], [], []
    for s, p in pairs:
        f = fingerprint(s, kind, radius, nbits)
        if f is None or p is None or not math.isfinite(float(p)):
            failed.append(s)
            continue
        fps.append(f); pots.append(float(p)); smis.append(s)
    n = len(fps)
    if n < 2:
        return {"n": n, "n_failed": len(failed), "cliffs": [], "n_cliffs": 0,
                "empty_reason": "too_few_usable_molecules",
                "note": "need at least 2 usable (smiles, potency) pairs"}
    # Input duplicates measured on the SMILES as given. A caller who standardises first will see 0
    # here and still wants n_identical_pairs, which is about what the fingerprint resolves.
    seen = {}
    for s in smis:
        seen[s] = seen.get(s, 0) + 1
    n_dup_smiles = sum(c - 1 for c in seen.values() if c > 1)
    cliffs, n_similar, n_identical, n_identical_cliffs = [], 0, 0, 0
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
        for off, sim in enumerate(sims):
            j = i + 1 + off
            if sim < sim_threshold:
                continue
            n_similar += 1
            identical = sim >= 1.0
            n_identical += int(identical)
            d = abs(pots[i] - pots[j])
            if d >= potency_threshold:
                sali = d / (1 - sim) if sim < 1 else float("inf")
                n_identical_cliffs += int(identical)
                cliffs.append({"a": smis[i], "b": smis[j], "similarity": float(sim),
                               "potency_a": pots[i], "potency_b": pots[j],
                               "delta_potency": float(d), "sali": float(sali),
                               "identical_fingerprint": bool(identical),
                               "same_smiles": bool(smis[i] == smis[j])})
    cliffs.sort(key=lambda c: -c["sali"] if math.isfinite(c["sali"]) else -1e18)
    salis = [c["sali"] for c in cliffs if math.isfinite(c["sali"])]
    n_struct_similar = n_similar - n_identical
    n_struct_cliffs = len(cliffs) - n_identical_cliffs
    return {
        "n": n, "n_failed": len(failed), "failed": failed,
        "n_similar_pairs": n_similar, "n_cliffs": len(cliffs),
        "cliff_fraction": (len(cliffs) / n_similar) if n_similar else float("nan"),
        # The subset that no structural difference explains, separated rather than silently included.
        "n_identical_pairs": n_identical, "n_identical_cliffs": n_identical_cliffs,
        "n_duplicate_smiles": n_dup_smiles,
        "n_cliffs_excluding_identical": n_struct_cliffs,
        "cliff_fraction_excluding_identical": ((n_struct_cliffs / n_struct_similar)
                                               if n_struct_similar else float("nan")),
        "empty_reason": (None if n_similar else "no_pairs_above_similarity_threshold"),
        "max_sali": float(max(salis)) if salis else float("nan"),
        "mean_sali": float(np.mean(salis)) if salis else float("nan"),
        "cliffs": cliffs[:100],
        "method": (f"SALI cliffs, {kind} r={radius} nbits={nbits}, similarity>={sim_threshold}, "
                   f"|dPotency|>={potency_threshold} (potency must be log-scale, e.g. pChEMBL)"),
        "note": ("a high cliff_fraction means SAR is discontinuous and QSAR models will generalise poorly"
                 + (f"; {n_identical_cliffs} of {len(cliffs)} cliffs are between molecules the "
                    f"fingerprint cannot distinguish ({n_dup_smiles} duplicate input SMILES), which is "
                    f"a replicate measurement rather than structure-activity discontinuity — report "
                    f"cliff_fraction_excluding_identical, or deduplicate first, and say which"
                    if n_identical_cliffs else "")),
    }


def _mmp_fragment(smiles, max_variable_frac=0.5, min_context_heavy=5):
    """Single-cut fragmentations of one molecule as (context, variable) SMILES pairs.

    A single acyclic bond is cut, giving two fragments. Either side can serve as the constant context,
    so each cut yields two entries. The variable side is capped at `max_variable_frac` of the molecule's
    heavy atoms: without that cap, cutting a molecule in half and calling the swap a "transformation"
    turns every pair of unrelated compounds that happen to share a ring into a matched pair.
    """
    m, _reason = _mol(smiles)
    if m is None:
        return None
    from rdkit.Chem import rdMMPA
    total = m.GetNumHeavyAtoms()
    out = []
    try:
        frags = rdMMPA.FragmentMol(m, maxCuts=1, resultsAsMols=False)
    except Exception:
        return []
    for _core, chains in frags:
        parts = chains.split(".")
        if len(parts) != 2:
            continue
        for ctx, var in ((parts[0], parts[1]), (parts[1], parts[0])):
            (cm, _), (vm, _) = _mol(ctx), _mol(var)
            if cm is None or vm is None:
                continue
            ch, vh = cm.GetNumHeavyAtoms(), vm.GetNumHeavyAtoms()
            if ch < min_context_heavy or total == 0:
                continue
            if vh / total > max_variable_frac:
                continue
            out.append((ctx, var, ch, vh))
    return out


def matched_pairs(pairs, min_examples=3, max_n=600, max_variable_frac=0.5, min_context_heavy=5):
    """Matched molecular pairs and the potency change of each chemical transformation.

    `pairs` is (smiles, potency) with potency on a **log scale** (pChEMBL, -log10 M), exactly as for
    `activity_cliffs`. Raw nanomolar IC50 gives meaningless differences.

    An activity cliff found by fingerprint similarity says two molecules are close in a descriptor
    space. A matched molecular pair says something stronger and chemically interpretable: these two
    molecules are identical except for one substituent, so the potency difference is attributable to
    that single substitution. Two molecules here share a `context` (the constant part, after cutting one
    acyclic bond) and differ in the `variable` part; the transformation is written `from>>to`.

    Three things make the aggregate numbers easy to get wrong, and all three are reported so they can be
    handled rather than assumed:

    * **Pairs are not independent observations.** One molecule appears in many pairs, so an iid interval
      over pair deltas is fake precision. Every pair carries a `context` and a `cluster`, and any
      interval must resample those rather than the pairs: `stats.bootstrap_ci(deltas, cluster=clusters)`.
      This is METHODS.md 3 and it bites harder here than almost anywhere else, because the pair count
      grows roughly as the square of the number of molecules sharing a context.
    * **The same transformation in a different context is a different measurement.** A mean over a
      transformation pools chemical environments, so `n_distinct_contexts` is reported beside `n`; a
      transformation with 12 examples across 2 contexts is much weaker evidence than one with 6 across 6.
    * **The direction is arbitrary unless you fix it.** Each unordered pair is emitted once, ordered by
      canonical SMILES, so `from>>to` and its reverse are never both counted. `delta_potency` is
      signed as potency(to) - potency(from): positive means the transformation increases potency.

    Returns a dict with `pairs`, `transformations` (those with at least `min_examples` examples, sorted
    by absolute mean effect), and the counts needed to report the work honestly.
    """
    _require()
    import numpy as np
    pairs = list(pairs)
    if len(pairs) > max_n:
        raise ValueError(f"matched_pairs: {len(pairs)} molecules exceeds max_n={max_n}; "
                         "the pair count grows quadratically within a context — subsample and say so")
    # Canonicalise first so the same compound written two ways is one molecule, not a free pair.
    mols, failed = {}, []
    for s, p in pairs:
        st = standardize(s)
        if not st["ok"] or p is None or not math.isfinite(float(p)):
            failed.append(s)
            continue
        mols[st["smiles"]] = float(p)            # a duplicate SMILES keeps the last potency given

    by_context = defaultdict(list)
    n_frag_failed = 0
    for cs in mols:
        frags = _mmp_fragment(cs, max_variable_frac, min_context_heavy)
        if frags is None:
            n_frag_failed += 1
            continue
        seen = set()
        for ctx, var, _ch, _vh in frags:
            if (ctx, var) in seen:
                continue
            seen.add((ctx, var))
            by_context[ctx].append((cs, var))

    out_pairs, by_transform = [], defaultdict(list)
    for ctx, members in by_context.items():
        # One molecule can reach the same context through two different cuts; keep it once per context.
        uniq = {}
        for cs, var in members:
            uniq.setdefault((cs, var), None)
        members = sorted(uniq)
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                (a, va), (b, vb) = members[i], members[j]
                if a == b or va == vb:
                    continue
                lo, hi = (a, va), (b, vb)
                if hi[0] < lo[0]:                 # fixed direction: canonical SMILES order
                    lo, hi = hi, lo
                tr = f"{lo[1]}>>{hi[1]}"
                d = mols[hi[0]] - mols[lo[0]]
                rec = {"from_smiles": lo[0], "to_smiles": hi[0], "context": ctx,
                       "transform": tr, "delta_potency": d,
                       "potency_from": mols[lo[0]], "potency_to": mols[hi[0]],
                       "cluster": ctx}
                out_pairs.append(rec)
                by_transform[tr].append(rec)

    transforms = []
    for tr, recs in by_transform.items():
        if len(recs) < min_examples:
            continue
        ds = [r["delta_potency"] for r in recs]
        transforms.append({
            "transform": tr, "n": len(recs),
            "n_distinct_contexts": len({r["context"] for r in recs}),
            "n_distinct_molecules": len({r["from_smiles"] for r in recs} | {r["to_smiles"] for r in recs}),
            "mean_delta": float(np.mean(ds)), "median_delta": float(np.median(ds)),
            "sd_delta": float(np.std(ds, ddof=1)) if len(ds) > 1 else float("nan"),
            "min_delta": float(min(ds)), "max_delta": float(max(ds)),
        })
    transforms.sort(key=lambda t: -abs(t["mean_delta"]))

    return {
        "n": len(mols), "n_failed": len(failed), "failed": failed,
        "n_fragmentation_failed": n_frag_failed,
        "n_pairs": len(out_pairs),
        "n_contexts": len(by_context),
        "n_molecules_in_pairs": len({r["from_smiles"] for r in out_pairs}
                                    | {r["to_smiles"] for r in out_pairs}),
        "n_transformations": len(by_transform),
        "n_transformations_reported": len(transforms),
        "pairs": out_pairs,
        "transformations": transforms,
        "method": (f"single-cut matched molecular pairs (RDKit rdMMPA), variable fragment <= "
                   f"{max_variable_frac:.0%} of heavy atoms, context >= {min_context_heavy} heavy atoms, "
                   f"transformations reported at n >= {min_examples}; delta is signed "
                   "potency(to) - potency(from) on a log scale"),
        "note": ("pairs share molecules and contexts and are NOT independent: pass the per-pair "
                 "'cluster' to stats.bootstrap_ci(..., cluster=...) for any interval, and report "
                 "n_distinct_contexts beside n for every transformation"),
    }
