"""Protein structure analysis over experimental (PDB) and predicted (AlphaFold) models.

The central trap here is treating a prediction like a measurement. AlphaFold returns a structure for any
sequence, including ones with no stable fold at all, and the per-residue confidence (pLDDT) is the only
thing separating a useful model from a confident-looking invention:

  * pLDDT > 90  : backbone and side chains generally reliable
  * pLDDT 70-90 : backbone generally reliable, side chains less so
  * pLDDT 50-70 : low confidence, treat with caution
  * pLDDT < 50  : usually a sign of intrinsic disorder, NOT a structure

A low-pLDDT region is therefore evidence about disorder, not a shape. Never describe a low-confidence
region as a pocket, an interface or a binding site. `docs/BIOTECH_STRATEGY.md` section 4 makes this a
reviewer-checkable rule.

Downloads are cached under `data/cache/struct/` and never re-fetched, so replication replays byte-identical
inputs.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
CACHE = REPO / "data" / "cache" / "struct"
CACHE.mkdir(parents=True, exist_ok=True)

_IMPORT_HINT = ("biotite is required for lib/biotech/struct.py. Install into the project venv with:\n"
                "    .venv/bin/pip install biotite")

try:
    import biotite.structure as bstruct
    import biotite.structure.io.pdbx as pdbx
    from biotite.structure.io.pdb import PDBFile
    HAVE_BIOTITE = True
except ImportError:  # pragma: no cover
    HAVE_BIOTITE = False

__all__ = ["fetch_pdb", "fetch_alphafold", "load", "plddt", "confident_fraction", "pockets_proxy",
           "radius_of_gyration", "secondary_structure_fractions", "disorder_fraction_from_plddt",
           "HAVE_BIOTITE"]

# Kyte-Doolittle hydropathy, used only for the hydrophobic-patch proxy below.
KD = {"ALA": 1.8, "ARG": -4.5, "ASN": -3.5, "ASP": -3.5, "CYS": 2.5, "GLN": -3.5, "GLU": -3.5,
      "GLY": -0.4, "HIS": -3.2, "ILE": 4.5, "LEU": 3.8, "LYS": -3.9, "MET": 1.9, "PHE": 2.8,
      "PRO": -1.6, "SER": -0.8, "THR": -0.7, "TRP": -0.9, "TYR": -1.3, "VAL": 4.2}


def _require():
    if not HAVE_BIOTITE:
        raise ImportError(_IMPORT_HINT)


from bio.http import UA  # noqa: E402  (one User-Agent for every client; see BIO_CONTACT there)
RETRY_STATUS = (429, 500, 502, 503, 504)


def _request(url, timeout=120, max_retries=6):
    """GET with exponential backoff on throttling. A proteome-scale pull hits HTTP 429 on AlphaFold DB
    within a few hundred accessions, and a worker had to write its own retry loop inside a brief because
    this helper had none."""
    import random
    import time

    import requests
    from bio.offline import refuse_live
    refuse_live(url)
    last = None
    for attempt in range(max_retries):
        try:
            r = requests.get(url, timeout=timeout, headers=UA)
            if r.status_code in RETRY_STATUS:
                wait = float(r.headers.get("Retry-After") or 0) or (2 ** attempt)
                last = f"HTTP {r.status_code}"
                time.sleep(min(60.0, wait) + random.uniform(0, 0.4))   # jitter: agents run in parallel
                continue
            return r
        except requests.RequestException as e:
            last = str(e)[:140]
            time.sleep(min(60.0, 2 ** attempt))
    raise RuntimeError(f"request failed after {max_retries} attempts ({last}): {url}")


def _download(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    r = _request(url)
    if r.status_code in (400, 404):
        return None
    r.raise_for_status()
    dest.write_bytes(r.content)
    return dest


def fetch_pdb(pdb_id: str):
    """Download an experimental structure as mmCIF. Returns a Path, or None if the entry does not exist.

    An experimental structure is a model fitted to density, not a photograph: unresolved loops are simply
    absent from the coordinates, so residue counts here are counts of *observed* residues and are routinely
    lower than the sequence length. Report both if the difference matters.
    """
    pdb_id = str(pdb_id).strip().lower()
    if not pdb_id.isalnum() or not 4 <= len(pdb_id) <= 8:
        raise ValueError(f"implausible PDB id {pdb_id!r}")
    return _download(f"https://files.rcsb.org/download/{pdb_id.upper()}.cif", CACHE / f"pdb_{pdb_id}.cif")


def fetch_alphafold(uniprot_acc: str, version: int = None):
    """Download the AlphaFold DB model for a UniProt accession. Returns a Path, or None if absent.

    The file URL is resolved through the AlphaFold API rather than constructed, because the model version
    is bumped periodically (v4 -> v6 during 2025-2026) and a hardcoded version silently 403s once the
    release moves. Pass `version` only to pin an older release deliberately.

    Absence is informative and common: AlphaFold DB does not cover every accession, and coverage differs
    systematically by organism. A brief that reports structural coverage must count the misses.
    """
    acc = str(uniprot_acc).strip().upper()
    if version is not None:
        dest = CACHE / f"af_{acc}_v{version}.cif"
        return _download(f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v{version}.cif", dest)
    meta_f = CACHE / f"af_{acc}_meta.json"
    if meta_f.exists():
        import json
        meta = json.loads(meta_f.read_text())
    else:
        r = _request(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
        # The API answers 400 (not 404) for an accession it does not recognise, so both mean "absent".
        if r.status_code in (400, 404):
            return None
        r.raise_for_status()
        payload = r.json()
        if not payload:
            return None
        meta = payload[0]
        meta_f.write_text(__import__("json").dumps(meta))
    url = meta.get("cifUrl")
    if not url:
        return None
    return _download(url, CACHE / f"af_{acc}_v{meta.get('latestVersion', 'x')}.cif")


def plddt_summary(uniprot_acc: str):
    """AlphaFold DB's own confidence summary for an accession, without downloading the model.

    Returns ``{acc, mean_plddt, frac_very_high, frac_confident, frac_low, frac_very_low, version,
    length, organism, model_created, cif_url}``, or None if AlphaFold DB has no model.

    This exists because a proteome-scale confidence census previously meant downloading and parsing every
    mmCIF — gigabytes, and the step a worker reported as a gap. The metadata endpoint carries the same
    summary numbers. The bands are AlphaFold's own: very high >= 90, confident 70-90, low 50-70, very low
    < 50. For per-residue values, or for any claim about a specific region, you still need `plddt()` on
    the downloaded model; this is a census tool, not a substitute.
    """
    import json as _json
    acc = str(uniprot_acc).strip().upper()
    meta_f = CACHE / f"af_{acc}_meta.json"
    if meta_f.exists():
        meta = _json.loads(meta_f.read_text())
    else:
        r = _request(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
        if r.status_code in (400, 404):
            return None
        r.raise_for_status()
        payload = r.json()
        if not payload:
            return None
        meta = payload[0]
        meta_f.write_text(_json.dumps(meta))
    seq = meta.get("uniprotSequence") or meta.get("sequence") or ""
    return {"acc": acc, "mean_plddt": meta.get("globalMetricValue"),
            "frac_very_high": meta.get("fractionPlddtVeryHigh"),
            "frac_confident": meta.get("fractionPlddtConfident"),
            "frac_low": meta.get("fractionPlddtLow"),
            "frac_very_low": meta.get("fractionPlddtVeryLow"),
            "version": meta.get("latestVersion"), "length": len(seq) or None,
            "organism": meta.get("organismScientificName"), "gene": meta.get("gene"),
            "model_created": meta.get("modelCreatedDate"), "cif_url": meta.get("cifUrl"),
            "bands": "AlphaFold bands: very high >=90, confident 70-90, low 50-70, very low <50"}


def load(path):
    """Read a cached .cif/.pdb file into a biotite AtomArray (first model only)."""
    _require()
    path = Path(path)
    if path.suffix.lower() == ".pdb":
        return PDBFile.read(str(path)).get_structure(model=1)
    f = pdbx.CIFFile.read(str(path))
    return pdbx.get_structure(f, model=1)


def plddt(path):
    """Per-residue pLDDT from an AlphaFold mmCIF, plus summary statistics.

    AlphaFold stores pLDDT in the B-factor column. This function will happily read the B-factor column of
    an EXPERIMENTAL structure too, where it means crystallographic displacement and is on a completely
    different scale, so the return value carries `looks_like_plddt`. Check it before interpreting.
    """
    _require()
    path = Path(path)
    f = pdbx.CIFFile.read(str(path))
    arr = pdbx.get_structure(f, model=1, extra_fields=["b_factor"])
    ca = arr[(arr.atom_name == "CA") & bstruct.filter_amino_acids(arr)]
    vals = np.asarray(ca.b_factor, float)
    if vals.size == 0:
        return {"ok": False, "reason": "no CA atoms found", "path": str(path)}
    looks = bool(0.0 <= vals.min() and vals.max() <= 100.0)
    return {
        "ok": True, "path": str(path), "per_residue": vals.tolist(), "n_residues": int(vals.size),
        "mean": float(vals.mean()), "median": float(np.median(vals)),
        "min": float(vals.min()), "max": float(vals.max()),
        "looks_like_plddt": looks,
        "note": ("values are the B-factor column; in AlphaFold models that is pLDDT (0-100), in "
                 "experimental structures it is an atomic displacement parameter and must not be "
                 "interpreted as confidence"),
    }


def confident_fraction(plddt_result, threshold: float = 70.0):
    """Fraction of residues at or above a pLDDT threshold.

    70 is the conventional line below which the backbone should not be trusted. Reporting this fraction is
    the minimum honest summary of a predicted structure; a mean pLDDT alone hides a protein that is half
    excellent and half disordered.
    """
    vals = np.asarray(plddt_result["per_residue"] if isinstance(plddt_result, dict) else plddt_result, float)
    if vals.size == 0:
        return {"fraction": float("nan"), "n": 0, "threshold": threshold}
    n_ok = int((vals >= threshold).sum())
    return {"fraction": n_ok / vals.size, "n_confident": n_ok, "n": int(vals.size),
            "threshold": threshold,
            "method": f"fraction of residues with pLDDT >= {threshold}"}


def disorder_fraction_from_plddt(plddt_result, threshold: float = 50.0):
    """Fraction of residues below a pLDDT threshold, used as a disorder proxy.

    Very low pLDDT correlates with intrinsic disorder, and this is one of the few cases where low model
    confidence is itself a positive finding. It remains a proxy: low confidence can also mean the model
    simply failed. Cite it as "pLDDT-based disorder proxy", never as "predicted disorder".
    """
    vals = np.asarray(plddt_result["per_residue"] if isinstance(plddt_result, dict) else plddt_result, float)
    if vals.size == 0:
        return {"fraction": float("nan"), "n": 0, "threshold": threshold}
    n_low = int((vals < threshold).sum())
    return {"fraction": n_low / vals.size, "n_low_confidence": n_low, "n": int(vals.size),
            "threshold": threshold, "method": f"fraction of residues with pLDDT < {threshold}",
            "note": "proxy for intrinsic disorder, not a disorder predictor"}


def radius_of_gyration(structure):
    """Mass-weighted radius of gyration in angstroms, over amino-acid atoms."""
    _require()
    arr = structure[bstruct.filter_amino_acids(structure)]
    if arr.array_length() == 0:
        return float("nan")
    return float(bstruct.gyration_radius(arr))


def secondary_structure_fractions(structure):
    """Helix / sheet / coil fractions via biotite's P-SEA implementation.

    P-SEA assigns from backbone geometry alone, so it disagrees with DSSP at the margins, typically by a
    few percent. Use it to compare structures analysed the same way, not to quote an absolute helix
    content against literature values computed with DSSP.
    """
    _require()
    arr = structure[bstruct.filter_amino_acids(structure)]
    chains = bstruct.get_chains(arr)
    if len(chains) == 0:
        return {"ok": False, "reason": "no amino-acid chains"}
    sub = arr[arr.chain_id == chains[0]]
    try:
        sse = bstruct.annotate_sse(sub)
    except Exception as e:
        return {"ok": False, "reason": f"SSE annotation failed: {type(e).__name__}: {e}"}
    if len(sse) == 0:
        return {"ok": False, "reason": "no SSE assigned"}
    total = len(sse)
    counts = {k: int((sse == k).sum()) for k in ("a", "b", "c")}
    return {"ok": True, "chain": str(chains[0]), "n_residues": total,
            "helix": counts["a"] / total, "sheet": counts["b"] / total, "coil": counts["c"] / total,
            "method": "biotite P-SEA backbone-geometry assignment (differs from DSSP at the margins)"}


def pockets_proxy(structure, plddt_result=None, sasa_threshold: float = 10.0):
    """A crude druggability PROXY: buried-hydrophobic content and surface character.

    THIS IS NOT POCKET DETECTION. It does not find cavities, compute volumes, or rank binding sites. It
    computes solvent-accessible surface area per residue and summarises how much hydrophobic surface is
    buried, which correlates weakly with the existence of a ligandable pocket.

    **Prefer `pockets()`**, which does detect cavities geometrically (LIGSITE scan, validated against the
    bound-ligand site of two complexes) and reports per-cavity volume, lining residues and lining pLDDT.
    This proxy is kept only for the case where a whole-surface summary is wanted, or where the grid scan
    is too slow for the number of structures involved.

    Permitted use: ranking a large set of proteins for follow-up, with the proxy nature stated. Forbidden
    use: claiming a protein has, or lacks, a druggable pocket. A reviewer is instructed to treat the
    latter as a critical error.

    If `plddt_result` is supplied, residues below pLDDT 70 are excluded, because a proxy computed over
    coordinates the model is not confident about is meaningless.
    """
    _require()
    arr = structure[bstruct.filter_amino_acids(structure)]
    if arr.array_length() == 0:
        return {"ok": False, "reason": "no amino-acid atoms"}
    try:
        sasa_atom = bstruct.sasa(arr, vdw_radii="Single")
    except Exception as e:
        return {"ok": False, "reason": f"SASA failed: {type(e).__name__}: {e}"}
    res_ids = bstruct.get_residues(arr)[0]
    sasa_res = bstruct.apply_residue_wise(arr, np.nan_to_num(sasa_atom), np.nansum)
    names = bstruct.get_residues(arr)[1]

    keep = np.ones(len(res_ids), bool)
    excluded = 0
    if plddt_result is not None:
        vals = np.asarray(plddt_result["per_residue"] if isinstance(plddt_result, dict) else plddt_result, float)
        if vals.size == len(res_ids):
            keep = vals >= 70.0
            excluded = int((~keep).sum())
    if keep.sum() == 0:
        return {"ok": False, "reason": "every residue excluded by the pLDDT 70 filter",
                "n_excluded_low_plddt": excluded}

    sasa_k, names_k = sasa_res[keep], names[keep]
    hydro = np.array([KD.get(str(n), 0.0) for n in names_k], float)
    buried = sasa_k < sasa_threshold
    hydrophobic = hydro > 0
    return {
        "ok": True,
        "n_residues": int(keep.sum()),
        "n_excluded_low_plddt": excluded,
        "total_sasa": float(np.nansum(sasa_k)),
        "mean_sasa_per_residue": float(np.nanmean(sasa_k)),
        "buried_fraction": float(buried.mean()),
        "buried_hydrophobic_fraction": float((buried & hydrophobic).mean()),
        "surface_hydrophobic_fraction": float((~buried & hydrophobic).mean()),
        "mean_hydropathy": float(hydro.mean()),
        "method": (f"per-residue SASA (buried < {sasa_threshold} A^2) crossed with Kyte-Doolittle "
                   "hydrophobicity; low-pLDDT residues excluded when pLDDT supplied"),
        "WARNING": ("PROXY ONLY - this does not detect pockets, compute cavity volumes or rank binding "
                    "sites. Do not report it as pocket detection or as evidence that a target is or is "
                    "not druggable."),
    }


# ---------------------------------------------------------------- geometric cavity detection
def _shift_or(mask, dvec, steps):
    """Union of `mask` shifted 1..steps cells along `dvec`, with zero fill at the boundary.

    Used to answer "is there an occupied cell within `steps` cells in this direction", which is the inner
    loop of the PSP scan. Doing it by array shifts rather than per-cell ray marching is what makes the
    scan run in seconds on a 400k-cell grid.
    """
    acc = np.zeros_like(mask)
    cur = mask
    dx, dy, dz = dvec
    for _ in range(steps):
        nxt = np.zeros_like(cur)
        sx = slice(max(dx, 0), cur.shape[0] + min(dx, 0))
        sy = slice(max(dy, 0), cur.shape[1] + min(dy, 0))
        sz = slice(max(dz, 0), cur.shape[2] + min(dz, 0))
        tx = slice(max(-dx, 0), cur.shape[0] + min(-dx, 0))
        ty = slice(max(-dy, 0), cur.shape[1] + min(-dy, 0))
        tz = slice(max(-dz, 0), cur.shape[2] + min(-dz, 0))
        nxt[sx, sy, sz] = cur[tx, ty, tz]
        cur = nxt
        acc |= cur
    return acc


# The seven LIGSITE scan axes: three Cartesian and four cubic diagonals.
_PSP_DIRS = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]

# Van der Waals radii in angstrom (Bondi). Anything unlisted falls back to carbon.
_VDW = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90,
        "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "FE": 2.00, "ZN": 1.39, "MG": 1.73,
        "MN": 2.00, "CA": 2.31, "NA": 2.27, "K": 2.75, "CU": 1.40, "NI": 1.63, "CO": 2.00}


def pockets(structure, spacing: float = 0.8, probe: float = 1.4, reach: float = 10.0,
            min_psp: int = 5, min_volume: float = 60.0, max_pockets: int = 8,
            plddt_result=None, plddt_min: float = None, chain=None):
    """Geometric cavity detection by the LIGSITE protein-solvent-protein scan.

    This is actual cavity detection, unlike `pockets_proxy`: the protein is rasterised onto a grid, every
    free grid point is scanned along seven axes, and a point is called buried when it has protein on both
    sides along at least `min_psp` of them. Connected buried points become a pocket, and the pocket's
    volume is the number of its grid points times the cell volume.

    What it does **not** do, and these limits are the difference between a useful tool and an overclaim:

      * **It is geometry, not affinity.** A large cavity is not a druggable site. No chemistry, no
        electrostatics, no desolvation, no knowledge of what binds. Use it to rank and shortlist, and say
        that is what you did. A claim that a protein is druggable because this function found a cavity is
        a critical error.
      * **It scores one conformation.** A predicted or crystal structure is one snapshot; cryptic pockets
        that open on binding are invisible here, and a pocket present in one model may be absent in
        another. Report the structure and its source.
      * **On predicted models, confidence gates meaning.** A cavity whose lining residues sit at pLDDT 40
        is a cavity in noise. Pass `plddt_result` (from `plddt()`) with `plddt_min` to drop pockets whose
        lining residues are not confidently placed; the per-pocket `lining_plddt_mean` is reported either
        way so the caller can filter afterwards.
      * **Parameters matter.** `min_psp` 5 of 7 is the LIGSITE default and is deliberately not tuned here
        against any benchmark. Report the parameters you used, and prefer a sensitivity analysis over a
        single setting.
      * **It scans every chain you give it.** This is the trap that matters most when a predicted model
        is compared with an experimental one, because AlphaFold DB serves a *monomer* while a PDB entry
        is routinely a dimer or larger, and the interface between two chains is a large cavity that
        cannot exist in the monomer. Measured on haemoglobin beta: the AlphaFold model's top cavity is
        190.5 A^3, the top cavity of the whole 1HHO alpha/beta dimer is 362.0 A^3 across 4 pockets, and
        chain B of that same entry alone gives 191.0 A^3 across 1 pocket — the monomer answer. Comparing
        a prediction against an unrestricted experimental assembly therefore compares two different
        molecules, and will manufacture a large apparent disagreement out of nothing. Pass `chain` to
        restrict the scan, and say in the brief which chain you used and why.

    `chain` selects a single chain id (or an iterable of them) before rasterising. The default of None
    keeps every chain, which is the right behaviour when the assembly *is* the object of study.

    Returns a dict with `ok`, the parameters used, `n_pockets`, and `pockets`: a list, largest first, of
    ``{rank, volume_a3, n_points, centroid, buriedness_mean, lining_residues, n_lining,
    lining_plddt_mean}``. Deterministic: no randomness anywhere.
    """
    _require()
    from scipy import ndimage
    from scipy.spatial import cKDTree

    arr = structure[bstruct.filter_amino_acids(structure)]
    if chain is not None:
        wanted = {str(chain)} if isinstance(chain, str) else {str(c) for c in chain}
        present = {str(c) for c in set(arr.chain_id)}
        missing = wanted - present
        if missing:
            return {"ok": False, "reason": f"chain(s) {sorted(missing)} not in structure; present: {sorted(present)}"}
        arr = arr[np.isin(arr.chain_id, list(wanted))]
    chains_scanned = sorted({str(c) for c in set(arr.chain_id)})
    if arr.array_length() < 50:
        return {"ok": False, "reason": f"only {arr.array_length()} amino-acid atoms; too few to rasterise"}
    coord = np.asarray(arr.coord, dtype=float)
    elem = np.array([str(e).upper() for e in arr.element])
    radii = np.array([_VDW.get(e, _VDW["C"]) for e in elem]) + probe

    margin = reach + probe + 2.0
    lo = coord.min(axis=0) - margin
    hi = coord.max(axis=0) + margin
    dims = np.ceil((hi - lo) / spacing).astype(int) + 1
    n_cells = int(np.prod(dims))
    if n_cells > 40_000_000:
        return {"ok": False, "reason": f"grid of {n_cells} cells exceeds the memory budget; "
                                       f"increase spacing (currently {spacing} A)"}

    # Occupancy: a cell is protein if its centre lies within (vdW + probe) of any atom.
    gz, gy, gx = np.meshgrid(np.arange(dims[2]), np.arange(dims[1]), np.arange(dims[0]), indexing="ij")
    centres = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1) * spacing + lo
    tree = cKDTree(coord)
    occ_flat = np.zeros(centres.shape[0], dtype=bool)
    rmax = float(radii.max())
    # Query once at the maximum radius, then test the per-atom radius for the candidates it returns.
    near = tree.query_ball_point(centres, rmax, workers=-1) if hasattr(tree, "query_ball_point") \
        else tree.query_ball_point(centres, rmax)
    for i, idxs in enumerate(near):
        if not idxs:
            continue
        idxs = np.asarray(idxs)
        if (np.linalg.norm(coord[idxs] - centres[i], axis=1) <= radii[idxs]).any():
            occ_flat[i] = True
    occ = occ_flat.reshape(dims[2], dims[1], dims[0]).transpose(2, 1, 0)   # -> (x, y, z)

    steps = max(1, int(round(reach / spacing)))
    psp = np.zeros(occ.shape, dtype=np.uint8)
    for d in _PSP_DIRS:
        fwd = _shift_or(occ, d, steps)
        bwd = _shift_or(occ, (-d[0], -d[1], -d[2]), steps)
        psp += (fwd & bwd).astype(np.uint8)

    pocket_mask = (~occ) & (psp >= min_psp)
    labels, n = ndimage.label(pocket_mask, structure=np.ones((3, 3, 3), dtype=bool))
    cell_vol = spacing ** 3
    res_ids, res_names = bstruct.get_residues(arr)
    out = []
    for lab in range(1, n + 1):
        cells = np.argwhere(labels == lab)
        vol = len(cells) * cell_vol
        if vol < min_volume:
            continue
        pts = cells * spacing + lo
        centroid = pts.mean(axis=0)
        lining_idx = sorted({j for js in tree.query_ball_point(pts, 5.0) for j in js})
        lining = sorted({(str(arr.chain_id[j]), int(arr.res_id[j]), str(arr.res_name[j]))
                         for j in lining_idx}, key=lambda t: (t[0], t[1]))
        pl = None
        if plddt_result and plddt_result.get("per_residue"):
            per = {int(k): float(v) for k, v in plddt_result["per_residue"].items()} \
                if isinstance(plddt_result["per_residue"], dict) else \
                {int(i_): float(v) for i_, v in zip(res_ids, plddt_result["per_residue"])}
            vals = [per[r] for _, r, _ in lining if r in per]
            pl = float(np.mean(vals)) if vals else None
        out.append({"volume_a3": round(float(vol), 1), "n_points": int(len(cells)),
                    "centroid": [round(float(c), 2) for c in centroid],
                    "buriedness_mean": round(float(psp[labels == lab].mean()), 2),
                    "lining_residues": [f"{c}:{r}:{nm}" for c, r, nm in lining],
                    "n_lining": len(lining), "lining_plddt_mean": None if pl is None else round(pl, 2)})
    out.sort(key=lambda p: -p["volume_a3"])
    if plddt_min is not None:
        out = [p for p in out
               if p["lining_plddt_mean"] is None or p["lining_plddt_mean"] >= plddt_min]
    for i, p in enumerate(out[:max_pockets]):
        p["rank"] = i + 1
    return {"ok": True, "method": "LIGSITE protein-solvent-protein scan over a Cartesian grid",
            "params": {"spacing_a": spacing, "probe_a": probe, "reach_a": reach, "min_psp": min_psp,
                       "min_volume_a3": min_volume, "plddt_min": plddt_min},
            "grid_cells": int(n_cells), "n_atoms": int(arr.array_length()),
            "n_pockets": len(out), "pockets": out[:max_pockets],
            # Reported always, so a brief can never silently compare a monomer with an assembly.
            "chains_scanned": chains_scanned, "n_chains_scanned": len(chains_scanned),
            "caveat": ("geometric cavities only: no chemistry, one conformation, cryptic sites invisible; "
                       "a cavity is not a druggable site")}
