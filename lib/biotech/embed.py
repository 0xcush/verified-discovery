"""Protein language model embeddings on CPU.

What these embeddings are: a fixed-length numerical summary of a sequence, produced by a model trained to
predict masked residues across evolutionary data. Nearby vectors tend to mean "the model saw similar
sequence statistics".

What they are NOT, and this is the trap:

  * **Similarity here is not homology.** Two proteins can sit close in embedding space without sharing
    ancestry, and remote homologues can sit far apart. If you need homology, run an alignment; cite BLAST
    or HMMER, not cosine similarity. Reviewers are instructed to treat "similar embedding therefore
    related protein" as a critical error.
  * **Mean pooling discards position.** Averaging per-residue vectors into one sequence vector throws away
    where anything is. Two proteins with the same composition but different domain order are nearly
    indistinguishable after pooling. Any claim about domains, motifs or active sites needs per-residue
    representations, not these.
  * **Small models are weak.** The default here is 35M parameters, chosen to run on a 4-core CPU box.
    Published results about emergent structure in protein language models come from models 100-400x
    larger. Do not transfer those claims to this model's outputs.

Embeddings are cached to `data/cache/esm/` keyed by sha1(sequence) plus the model name, so a re-run is
free and replication is exact.
"""
from __future__ import annotations

import hashlib
import os
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
CACHE = REPO / "data" / "cache" / "esm"
CACHE.mkdir(parents=True, exist_ok=True)

_IMPORT_HINT = ("fair-esm and torch are required for lib/biotech/embed.py. Install into the project venv:\n"
                "    .venv/bin/pip install torch --index-url https://download.pytorch.org/whl/cpu\n"
                "    .venv/bin/pip install fair-esm")

# Models small enough for this machine. Anything larger than ~650MB is refused on purpose: the box has
# ~7.6GB total and other agents run concurrently.
ALLOWED_MODELS = {
    "esm2_t12_35M_UR50D": {"layer": 12, "dim": 480, "approx_mb": 150},
    "esm2_t30_150M_UR50D": {"layer": 30, "dim": 640, "approx_mb": 600},
}
DEFAULT_MODEL = "esm2_t12_35M_UR50D"
MAX_LEN = 1022          # ESM-2 positional limit minus BOS/EOS

_MODELS = {}            # in-process cache: name -> (model, alphabet, batch_converter)

__all__ = ["embed", "similarity_matrix", "nearest", "ALLOWED_MODELS", "DEFAULT_MODEL", "MAX_LEN"]


def _load(model_name: str):
    """Lazy-load and cache a model in-process. Raises on models too big for this machine."""
    if model_name not in ALLOWED_MODELS:
        raise ValueError(f"model {model_name!r} not allowed here; choose from {sorted(ALLOWED_MODELS)} "
                         "(larger models do not fit this machine's memory budget)")
    if model_name in _MODELS:
        return _MODELS[model_name]
    try:
        import torch
        import esm as esm_lib
    except ImportError as e:
        raise ImportError(_IMPORT_HINT) from e
    model, alphabet = getattr(esm_lib.pretrained, model_name)()
    model.eval()
    # Thread count matters more than it looks. Several research agents run at once on a 4-core box, and
    # each one may fan out its own warm-up processes, so a fixed 2 threads per process oversubscribes
    # badly: measured ~0.5 s per masked-marginal forward pass in isolation against ~10 s under contention.
    # Default to 1 and let a single-tenant run raise it with BIO_TORCH_THREADS.
    try:
        n_threads = max(1, int(os.environ.get("BIO_TORCH_THREADS", "1")))
    except ValueError:
        n_threads = 1
    torch.set_num_threads(n_threads)
    bc = alphabet.get_batch_converter()
    _MODELS[model_name] = (model, alphabet, bc)
    return _MODELS[model_name]


def _key(seq: str, model_name: str) -> Path:
    h = hashlib.sha1(f"{model_name}|{seq}".encode()).hexdigest()
    return CACHE / f"{h}.npy"


def embed(sequences, model: str = DEFAULT_MODEL, batch_size: int = 4, use_cache: bool = True):
    """Mean-pooled per-sequence embeddings.

    Returns a dict with `embeddings` (n x dim float32 array, rows aligned to the input order), the model
    used, and a `truncated` list naming every sequence that exceeded MAX_LEN residues. Truncation is
    recorded rather than silent because a truncated embedding represents only the N-terminal fragment,
    and a brief that pools over truncated sequences must say so.

    Invalid residue characters are passed through to the alphabet, which maps unknowns to <unk>; sequences
    containing many unknowns produce embeddings dominated by that token, so `unknown_fraction` is returned
    per sequence for filtering.
    """
    sequences = [str(s).strip().upper() for s in sequences]
    if not sequences:
        return {"embeddings": np.zeros((0, 0), np.float32), "model": model, "truncated": [],
                "n": 0, "from_cache": 0, "computed": 0}

    dim = ALLOWED_MODELS.get(model, {}).get("dim")
    out = [None] * len(sequences)
    truncated, unknown_fraction = [], []
    standard = set("ACDEFGHIKLMNPQRSTVWY")
    for i, s in enumerate(sequences):
        unknown_fraction.append(0.0 if not s else sum(c not in standard for c in s) / len(s))
        if len(s) > MAX_LEN:
            truncated.append({"index": i, "original_length": len(s), "kept": MAX_LEN})

    todo = []
    from_cache = 0
    for i, s in enumerate(sequences):
        if use_cache:
            f = _key(s[:MAX_LEN], model)
            if f.exists():
                out[i] = np.load(f)
                from_cache += 1
                continue
        todo.append(i)

    if todo:
        import torch
        mdl, alphabet, bc = _load(model)
        layer = ALLOWED_MODELS[model]["layer"]
        for start in range(0, len(todo), batch_size):
            chunk = todo[start:start + batch_size]
            data = []
            for i in chunk:
                s = sequences[i][:MAX_LEN]   # truncation already recorded in the scan above
                data.append((f"seq{i}", s))
            _, _, toks = bc(data)
            with torch.no_grad():
                rep = mdl(toks, repr_layers=[layer], return_contacts=False)["representations"][layer]
            for row, (i, (_, s)) in enumerate(zip(chunk, data)):
                # mean over real residues only: drop BOS at 0 and EOS at len+1
                vec = rep[row, 1:len(s) + 1].mean(0).numpy().astype(np.float32)
                out[i] = vec
                if use_cache:
                    np.save(_key(sequences[i][:MAX_LEN], model), vec)

    arr = np.vstack([v.reshape(1, -1) for v in out]) if out and out[0] is not None else np.zeros((0, dim or 0), np.float32)
    return {
        "embeddings": arr.astype(np.float32),
        "model": model,
        "dim": int(arr.shape[1]) if arr.size else (dim or 0),
        "n": len(sequences),
        "truncated": truncated,
        "n_truncated": len(truncated),
        "unknown_fraction": unknown_fraction,
        "from_cache": from_cache,
        "computed": len(todo),
        "note": ("mean-pooled embeddings discard positional information; similarity in this space is NOT "
                 "homology and must not be reported as such"),
    }


def similarity_matrix(embeddings, metric: str = "cosine"):
    """Pairwise similarity between embedding rows.

    Cosine is the convention for pooled language-model embeddings. Note that these vectors are not
    centred, so cosine similarities are typically compressed into a narrow high range (often 0.7-1.0);
    absolute values are therefore uninformative and only the ordering carries meaning. Report ranks or
    z-scored similarities, never a raw cosine as if it were a probability.
    """
    e = np.asarray(embeddings, np.float32)
    if e.ndim != 2 or e.shape[0] == 0:
        raise ValueError("similarity_matrix: need a 2-D array with at least one row")
    if metric == "cosine":
        norms = np.linalg.norm(e, axis=1, keepdims=True)
        norms[norms == 0] = 1.0
        unit = e / norms
        return (unit @ unit.T).astype(np.float32)
    if metric == "euclidean":
        d = np.linalg.norm(e[:, None, :] - e[None, :, :], axis=-1)
        return (-d).astype(np.float32)
    raise ValueError(f"unknown metric {metric!r}; use 'cosine' or 'euclidean'")


def nearest(query_emb, bank_emb, k: int = 5, metric: str = "cosine"):
    """k nearest bank rows for each query row, as (indices, scores).

    Ties are broken by index order, which is arbitrary; if ties matter for your conclusion, report the
    tie rather than the arbitrary winner.
    """
    q = np.atleast_2d(np.asarray(query_emb, np.float32))
    b = np.atleast_2d(np.asarray(bank_emb, np.float32))
    if q.shape[1] != b.shape[1]:
        raise ValueError(f"dimension mismatch: query {q.shape[1]} vs bank {b.shape[1]}")
    if metric == "cosine":
        qn = q / np.maximum(np.linalg.norm(q, axis=1, keepdims=True), 1e-12)
        bn = b / np.maximum(np.linalg.norm(b, axis=1, keepdims=True), 1e-12)
        scores = qn @ bn.T
    else:
        scores = -np.linalg.norm(q[:, None, :] - b[None, :, :], axis=-1)
    k = min(k, b.shape[0])
    idx = np.argsort(-scores, axis=1, kind="stable")[:, :k]
    took = np.take_along_axis(scores, idx, axis=1)
    return {"indices": idx.tolist(), "scores": took.astype(float).tolist(), "k": k, "metric": metric}
