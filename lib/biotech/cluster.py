"""Group proteins by sequence similarity, so a predictive split can be honest.

METHODS.md §3b requires a realistic split for any predictive claim. For chemistry that means a scaffold
split; for proteins it means a split in which homologues cannot straddle the train/test boundary. Without
a grouping, a model that "predicts" a protein's property is often retrieving its close relative from the
training set, and the reported metric measures the database, not the model.

There is no MMseqs2 or CD-HIT in this environment, so clustering here is done in two stages, which is the
same shape as what those tools do and is fast enough for the proteome-scale sets this system works with:

  1. **k-mer prefilter.** Every sequence is reduced to its set of k-mers and pairs are scored by
     *containment* — shared k-mers over the smaller set — which is cheap and needs no alignment. The
     cut-off is derived from the identity threshold rather than guessed: a k-mer survives only if all k
     of its residues match, so two sequences at identity p share roughly p^k of their k-mers, and the
     default cut-off is half of ``threshold**k``. Measured on known pairs, haemoglobin beta against
     alpha (42% identity) has 3-mer containment 0.116 and against superoxide dismutase 0.077, so a
     Jaccard cut-off tuned by eye silently skipped the real homologue. The lower the identity threshold,
     the less can safely be skipped, which is the honest trade and not a bug.
  2. **Exact identity on survivors.** Pairs above the prefilter are aligned (Gonnet/BLOSUM62, affine
     gaps, no terminal penalty) and scored by true sequence identity. Only this number is reported.

What this is and is not:

  * It is a **grouping for evaluation**, not a phylogeny and not an orthology assignment. Single-linkage
    clustering chains: A near B and B near C puts A and C together even if they are not similar. That is
    the conservative direction for a split — it over-merges rather than under-merges, so the test set
    stays honestly separated — and it is the wrong direction for any biological claim about the clusters.
    Do not describe a cluster as a family.
  * **Identity is not homology and homology is not function.** Two sequences at 25% identity may be
    structurally related; two at 40% may do different things. Report the threshold you used and show that
    the conclusion survives moving it.
  * The threshold is a choice. 30% is the conventional "twilight zone" line below which alignment-based
    identity stops being reliable evidence of relatedness; 40-50% is stricter and leaves more, smaller
    clusters. Vary it as a sensitivity analysis rather than defending one number.

Deterministic: no randomness, and the cluster labels depend only on the sequences and the threshold.
"""
from __future__ import annotations

import numpy as np

__all__ = ["kmer_jaccard", "kmer_containment", "prefilter_for", "identity_matrix",
           "cluster_sequences", "cluster_sizes"]

DEFAULT_K = 3
DEFAULT_THRESHOLD = 0.30        # sequence identity at or above this joins two sequences
PREFILTER_SAFETY = 0.5          # half of threshold**k; see the module docstring for why


def prefilter_for(threshold: float, k: int = DEFAULT_K) -> float:
    """The k-mer containment below which a pair cannot plausibly reach `threshold` identity."""
    return PREFILTER_SAFETY * float(threshold) ** k


def _kmers(seq: str, k: int) -> set:
    s = str(seq).strip().upper()
    return {s[i:i + k] for i in range(len(s) - k + 1)} if len(s) >= k else {s}


def _pairwise_kmer(sequences, k, mode):
    sets = [_kmers(s, k) for s in sequences]
    n = len(sets)
    m = np.eye(n, dtype=float)
    for i in range(n):
        si = sets[i]
        for j in range(i + 1, n):
            sj = sets[j]
            inter = len(si & sj)
            denom = len(si | sj) if mode == "jaccard" else min(len(si), len(sj))
            v = inter / denom if denom else 0.0
            m[i, j] = m[j, i] = v
    return m


def kmer_jaccard(sequences, k: int = DEFAULT_K):
    """Pairwise k-mer Jaccard similarity: shared k-mers over the union. Not sequence identity.

    Reported here for completeness; `kmer_containment` is what the prefilter uses, because Jaccard
    penalises a length difference that has nothing to do with relatedness.
    """
    return _pairwise_kmer(sequences, k, "jaccard")


def kmer_containment(sequences, k: int = DEFAULT_K):
    """Pairwise k-mer containment: shared k-mers over the *smaller* set, with 1.0 on the diagonal.

    A fast, alignment-free proxy used only to decide which pairs are worth aligning. It is **not**
    sequence identity and must never be reported as such.
    """
    return _pairwise_kmer(sequences, k, "containment")


def identity_matrix(sequences, threshold: float = DEFAULT_THRESHOLD, prefilter: float = None,
                    k: int = DEFAULT_K, matrix: str = "BLOSUM62", gap_penalty=(-10, -1), progress=None):
    """Pairwise sequence identity, aligning only the pairs that survive the k-mer prefilter.

    `prefilter` defaults to `prefilter_for(threshold, k)`, the containment below which a pair cannot
    plausibly reach `threshold` identity. Pass a number to override it; pass 0.0 to align every pair,
    which is the only setting that cannot skip a real homologue and is worth the time on small sets.

    Returns ``(identity, info)``. `identity` is dense and symmetric with 1.0 on the diagonal; pairs below
    the prefilter are recorded as 0.0, which is a *floor*, not a measurement — `info["n_aligned"]` and
    `info["n_skipped"]` say how many of each there were, and both belong in the brief, because a
    prefilter that is too aggressive silently merges nothing and a reviewer cannot tell from the matrix.
    """
    if prefilter is None:
        prefilter = prefilter_for(threshold, k)
    try:
        import biotite.sequence as bseq
        import biotite.sequence.align as balign
    except ImportError as e:
        raise ImportError("biotite is required for lib/biotech/cluster.py: .venv/bin/pip install biotite") from e
    seqs = [str(s).strip().upper() for s in sequences]
    n = len(seqs)
    sub = balign.SubstitutionMatrix(bseq.ProteinSequence.alphabet, bseq.ProteinSequence.alphabet, matrix)
    pre = kmer_containment(seqs, k=k)
    objs, unparsed = [], []
    for i, s in enumerate(seqs):
        try:
            objs.append(bseq.ProteinSequence(s))
        except Exception:
            objs.append(None)
            unparsed.append(i)
    ident = np.eye(n, dtype=float)
    n_aligned = n_skipped = 0
    for i in range(n):
        for j in range(i + 1, n):
            if pre[i, j] < prefilter or objs[i] is None or objs[j] is None:
                n_skipped += 1
                continue
            aln = balign.align_optimal(objs[i], objs[j], sub, gap_penalty=gap_penalty,
                                       terminal_penalty=False, max_number=1)[0]
            v = float(balign.get_sequence_identity(aln))
            ident[i, j] = ident[j, i] = v
            n_aligned += 1
            if progress and n_aligned % 500 == 0:
                progress(n_aligned, n_aligned + n_skipped)
    return ident, {"n": n, "n_pairs": n * (n - 1) // 2, "n_aligned": n_aligned, "n_skipped": n_skipped,
                   "prefilter_containment": prefilter, "prefilter_threshold": threshold,
                   "k": k, "matrix": matrix,
                   "n_unparsed": len(unparsed), "unparsed_index": unparsed,
                   "note": ("pairs below the k-mer prefilter were not aligned and are recorded as "
                            "identity 0.0, which is a floor rather than a measurement")}


def cluster_sequences(sequences, threshold: float = DEFAULT_THRESHOLD, prefilter: float = None,
                      k: int = DEFAULT_K, identity=None, progress=None):
    """Single-linkage clusters at a sequence-identity threshold. Returns ``(labels, info)``.

    `labels` is one integer per sequence, suitable to pass straight to `biotech.ml.grouped_split` or as
    the `groups` argument of `ml.compare`. Clusters are numbered by size, largest first, so the labelling
    is stable across runs and comparable across thresholds.

    Pass a precomputed `identity` matrix to re-cluster at several thresholds without re-aligning — which
    is how the threshold sensitivity analysis should be done.
    """
    seqs = list(sequences)
    n = len(seqs)
    if n == 0:
        return np.array([], dtype=int), {"n": 0, "n_clusters": 0}
    if identity is None:
        identity, info = identity_matrix(seqs, threshold=threshold, prefilter=prefilter, k=k,
                                         progress=progress)
    else:
        identity = np.asarray(identity, dtype=float)
        if identity.shape != (n, n):
            raise ValueError(f"identity matrix shape {identity.shape} does not match {n} sequences")
        info = {"n": n, "precomputed": True}

    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i in range(n):
        for j in range(i + 1, n):
            if identity[i, j] >= threshold:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[max(ri, rj)] = min(ri, rj)
    roots = [find(i) for i in range(n)]
    sizes = {}
    for r in roots:
        sizes[r] = sizes.get(r, 0) + 1
    # Number clusters by size (largest first), ties broken by first member, so labels are deterministic.
    order = sorted(sizes, key=lambda r: (-sizes[r], r))
    remap = {r: idx for idx, r in enumerate(order)}
    labels = np.array([remap[r] for r in roots], dtype=int)
    counts = np.bincount(labels)
    info.update({"threshold": threshold, "n_clusters": int(labels.max()) + 1,
                 "largest_cluster": int(counts.max()), "n_singletons": int((counts == 1).sum()),
                 "method": "single-linkage over pairwise sequence identity",
                 "caveat": ("single linkage chains: a cluster is a grouping for evaluation, not a "
                            "protein family, and must not be described as one")})
    return labels, info


def cluster_sizes(labels):
    """Cluster size distribution, for the sentence a brief has to write about its split."""
    labels = np.asarray(labels, dtype=int)
    if labels.size == 0:
        return {"n": 0, "n_clusters": 0}
    counts = np.bincount(labels)
    return {"n": int(labels.size), "n_clusters": int(counts.size),
            "largest": int(counts.max()), "median": float(np.median(counts)),
            "n_singletons": int((counts == 1).sum()),
            "share_in_largest": float(counts.max() / labels.size)}
