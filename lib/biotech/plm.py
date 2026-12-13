"""Zero-shot variant effect scoring with a protein language model, on CPU.

The method is the **masked marginal** score of Meier et al. 2021 (ESM-1v, NeurIPS; doi
10.1101/2021.07.09.450648). For a substitution wt->mt at position i in sequence x:

    score = log p(mt | x with position i masked) - log p(wt | x with position i masked)

A negative score means the model finds the mutant less likely than the wild type at that site, which
correlates with deleteriousness across deep mutational scans. Nothing here is trained on, or has any
knowledge of, clinical labels: the score comes only from sequence statistics the model learned.

Read the following before using it in a brief; reviewers are instructed to treat each as a critical error.

  * **This is not a pathogenicity predictor.** The score is a likelihood ratio under a language model. It
    has no calibration, no units anyone agrees on, and no threshold that means "pathogenic". Use it to
    rank, and report the ranking metric (AUC, Spearman) with uncertainty. Never convert it to a
    probability of disease.
  * **The model here is small.** `esm2_t12_35M_UR50D` has 35M parameters. The published zero-shot
    variant-effect results come from 650M (ESM-1v) and larger models, and performance drops sharply with
    scale. Benchmark this model on your own data rather than citing someone else's numbers for it.
  * **Masked marginals need one forward pass per position.** Per-position log-probability vectors are
    cached to `data/cache/plm/`, keyed by sha1(model|sequence)+position, so the second substitution at a
    position is free and a re-run is exact. Budget roughly 0.1-0.4 s per position on this box.
  * **Sequence context is the whole input.** The score depends on the exact isoform you pass. Scoring a
    variant against the wrong isoform, or against a sequence whose numbering differs from the variant's
    coordinates, silently produces a plausible-looking wrong answer. `score_variants` verifies that the
    wild-type residue you assert is the residue actually present and refuses the variant otherwise.
  * **Ancestry.** The training corpus (UniRef) is a protein database, not a human cohort, so this model
    has no direct ancestry composition. That does not make a downstream comparison fair: the *labels*
    you evaluate against (ClinVar, GWAS, curated sets) are overwhelmingly derived from European-ancestry
    cohorts. If you compare performance across ancestry groups, the asymmetry you measure is a property
    of the labels as much as of the model. Say so.

Everything is deterministic: the model runs in eval mode, with no dropout and no sampling.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from .embed import ALLOWED_MODELS, DEFAULT_MODEL, MAX_LEN, _load

REPO = Path(__file__).resolve().parents[2]
CACHE = REPO / "data" / "cache" / "plm"
CACHE.mkdir(parents=True, exist_ok=True)

AA = "ACDEFGHIKLMNPQRSTVWY"     # the 20 standard residues; anything else is refused

__all__ = ["position_logprobs", "score_variants", "pseudo_perplexity", "position_entropy",
           "AA", "ALLOWED_MODELS", "DEFAULT_MODEL"]


def _key(seq: str, pos: int, model_name: str) -> Path:
    h = hashlib.sha1(f"{model_name}|{seq}".encode()).hexdigest()
    return CACHE / h[:2] / f"{h}_{pos}.npy"


def _load_cached(f):
    """A cached position's log-probability row, or None if it cannot be used.

    `np.save` is not atomic, so a process killed mid-write leaves a truncated `.npy`, and an unhandled
    load error here would raise for that one (sequence, position) for ever -- a 500-residue protein is
    ~500 of these files and this box has been OOM-killed more than once. The shape is checked too: a row
    that is not one value per standard residue is not a row this module wrote. 2,631 cached files were
    intact when this was added, which is a reason to keep it that way and not to assume it.
    """
    try:
        a = np.load(f)
    except Exception:
        return None
    return a if getattr(a, "shape", None) == (len(AA),) else None


def _save_cached(f, lp):
    """Atomically, so an interrupted write cannot leave half a row behind."""
    f.parent.mkdir(parents=True, exist_ok=True)
    # `allow_pickle=False` and an explicit file object: np.save appends ".npy" to a path that does not
    # end in it, which would leave the temporary file under a name this function does not then rename.
    tmp = f.parent / (f.name + ".tmp")
    with open(tmp, "wb") as fh:
        np.save(fh, lp, allow_pickle=False)
    tmp.replace(f)


def _check(seq: str) -> str:
    seq = seq.strip().upper()
    if not seq:
        raise ValueError("empty sequence")
    if len(seq) > MAX_LEN:
        raise ValueError(f"sequence of {len(seq)} residues exceeds the model's {MAX_LEN}-residue limit; "
                         "truncating changes the score, so slice it yourself and say so in limitations")
    return seq


def position_logprobs(seq, positions, model: str = DEFAULT_MODEL, use_cache: bool = True, progress=None):
    """Masked log-probabilities over the 20 standard residues at each 1-based position.

    Returns ``(array of shape (len(positions), 20), n_forward_passes)``. Column order is `AA`.
    One forward pass per uncached position; results are cached per (model, sequence, position).
    """
    import torch
    seq = _check(seq)
    mdl, alphabet, bc = _load(model)
    aa_idx = [alphabet.get_idx(a) for a in AA]
    positions = list(positions)
    out, todo = {}, []
    for p in positions:
        if not 1 <= p <= len(seq):
            raise ValueError(f"position {p} outside the 1..{len(seq)} range of the sequence given")
        f = _key(seq, p, model)
        cached = _load_cached(f) if (use_cache and f.exists()) else None
        if cached is not None:
            out[p] = cached
        else:
            todo.append(p)
    _, _, tokens = bc([("wt", seq)])
    n_pass = 0
    for i, p in enumerate(todo):
        t = tokens.clone()
        t[0, p] = alphabet.mask_idx          # +0 offset: token 0 is BOS, so residue p sits at index p
        with torch.no_grad():
            logits = mdl(t)["logits"][0, p]
        lp = torch.log_softmax(logits, dim=-1)[aa_idx].numpy().astype(np.float32)
        out[p] = lp
        n_pass += 1
        if use_cache:
            _save_cached(_key(seq, p, model), lp)
        if progress and (i + 1) % 25 == 0:
            progress(i + 1, len(todo))
    return np.stack([out[p] for p in positions]), n_pass


def score_variants(seq, variants, model: str = DEFAULT_MODEL, use_cache: bool = True, progress=None):
    """Masked-marginal scores for substitutions on one sequence.

    `variants` is an iterable of ``(position, wt, mt)`` with a 1-based position, or of HGVS-style protein
    strings like ``"p.Arg117His"`` is NOT accepted — resolve those to (pos, wt, mt) yourself so the
    mapping is visible in your code.

    Returns ``(scored, rejected, n_forward_passes)``. `scored` is a list of dicts with `pos`, `wt`, `mt`,
    `score` (log p(mt) - log p(wt), both masked), `logp_mt`, `logp_wt` and `rank_mt` (1 = the model's
    most likely residue at that site). `rejected` lists ``(variant, reason)`` for variants whose asserted
    wild-type residue does not match the sequence, whose residue is not one of the 20 standard ones, or
    whose wild type and mutant are the same residue — a mismatch almost always means the variant was
    called against a different isoform, so these are refused rather than scored, and a residue
    substituted for itself would score exactly 0 by construction rather than by measurement.
    **Report ``len(rejected)`` as a rate**: AGENTS.md requires it, and a high rate is evidence that the
    variant set and the sequence disagree about which isoform they describe.
    """
    seq = _check(seq)
    want, rejected = [], []
    for v in variants:
        pos, wt, mt = int(v[0]), str(v[1]).upper(), str(v[2]).upper()
        if wt not in AA or mt not in AA:
            rejected.append((v, "non-standard residue"))
        elif wt == mt:
            # A substitution of a residue for itself scores exactly 0 by construction -- log p(mt)
            # minus log p(wt) over the same residue -- which is indistinguishable from a genuinely
            # neutral substitution the model scored at 0. It is not a substitution, so it is refused
            # rather than given a number that means something else.
            rejected.append((v, f"wild type and mutant are both {wt}: not a substitution, and its "
                                f"score would be 0 by construction rather than by measurement"))
        elif not 1 <= pos <= len(seq):
            rejected.append((v, f"position outside 1..{len(seq)}"))
        elif seq[pos - 1] != wt:
            rejected.append((v, f"asserted wild type {wt} but sequence has {seq[pos - 1]} at {pos}"))
        else:
            want.append((pos, wt, mt))
    if not want:
        return [], rejected, 0
    uniq = sorted({p for p, _, _ in want})
    lps, n_pass = position_logprobs(seq, uniq, model=model, use_cache=use_cache, progress=progress)
    row = {p: lps[i] for i, p in enumerate(uniq)}
    col = {a: i for i, a in enumerate(AA)}
    scored = []
    for pos, wt, mt in want:
        lp = row[pos]
        order = np.argsort(-lp)
        scored.append({"pos": pos, "wt": wt, "mt": mt,
                       "score": float(lp[col[mt]] - lp[col[wt]]),
                       "logp_mt": float(lp[col[mt]]), "logp_wt": float(lp[col[wt]]),
                       "rank_mt": int(np.where(order == col[mt])[0][0]) + 1,
                       "rank_wt": int(np.where(order == col[wt])[0][0]) + 1})
    return scored, rejected, n_pass


def position_entropy(seq, positions=None, model: str = DEFAULT_MODEL, use_cache: bool = True):
    """Shannon entropy (nats) of the masked residue distribution per position.

    Low entropy means the model is confident about which residue belongs there. It is a *model-internal*
    conservation proxy, not an alignment-derived conservation score; do not report it as conservation.
    """
    seq = _check(seq)
    positions = list(positions) if positions is not None else list(range(1, len(seq) + 1))
    lps, _ = position_logprobs(seq, positions, model=model, use_cache=use_cache)
    p = np.exp(lps)
    p = p / p.sum(axis=1, keepdims=True)        # renormalise over the 20 standard residues
    return -(p * np.log(p + 1e-12)).sum(axis=1)


def pseudo_perplexity(seq, model: str = DEFAULT_MODEL, use_cache: bool = True, stride: int = 1):
    """Masked pseudo-perplexity of a sequence: exp(-mean log p(x_i | x_masked at i)).

    Cost is one forward pass per scored position, so a 500-residue protein is ~500 passes. `stride > 1`
    scores every stride-th position instead and the result is then an estimate over that subsample —
    report the stride if you use it, because pseudo-perplexity on a subsample is not the same quantity.
    """
    seq = _check(seq)
    positions = list(range(1, len(seq) + 1, stride))
    lps, _ = position_logprobs(seq, positions, model=model, use_cache=use_cache)
    col = {a: i for i, a in enumerate(AA)}
    vals = [lps[i][col[seq[p - 1]]] for i, p in enumerate(positions) if seq[p - 1] in col]
    if not vals:
        raise ValueError("no standard residues at the scored positions")
    return float(np.exp(-np.mean(vals))), len(vals)
