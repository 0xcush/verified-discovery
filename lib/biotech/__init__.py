"""Deep-technical computation for autonomous biotech research.

Four modules, each wrapping a method the research workers would otherwise reimplement badly:

  * `stats`  — Wilson/bootstrap/permutation intervals, Theil-Sen trends, BH correction, effect sizes.
               Cluster-aware by design: `bootstrap_ci(..., cluster=...)` resamples groups, not rows.
  * `chem`   — RDKit cheminformatics: descriptors, fingerprints, scaffolds, diversity, PAINS alerts,
               activity cliffs.
  * `embed`  — ESM-2 protein language model embeddings on CPU, cached to disk.
  * `struct` — AlphaFold and PDB structures: pLDDT confidence, secondary structure, a clearly-labelled
               druggability PROXY that is not pocket detection.

`stats` imports cleanly with numpy and scipy alone. The other three raise an ImportError naming the
missing package, so a worker that lacks a dependency gets a clear instruction rather than a traceback.
"""
from . import stats  # noqa: F401  (always importable)

__all__ = ["stats", "chem", "embed", "struct"]


def __getattr__(name):
    """Import the heavy modules lazily so `import biotech` never pulls in torch or RDKit unnecessarily."""
    if name in ("chem", "embed", "struct"):
        import importlib
        mod = importlib.import_module(f".{name}", __name__)
        globals()[name] = mod
        return mod
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
