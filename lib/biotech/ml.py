"""Honest model evaluation: realistic splits, a real baseline, and a paired comparison.

Why this module exists. The headline failure mode of machine learning applied to biology is not a bad
model, it is a flattering split. A random split of bioactivity data puts near-identical analogues of the
same chemical series on both sides, so the test set is largely memorisation and the reported metric is
not an estimate of anything useful. The same happens with proteins split randomly across homologues, and
with any dataset split randomly across time. Replacing the split with a realistic one routinely removes
most of a model's apparent advantage, and in 2025-2026 several reported cases of deep models failing to
beat linear or even constant baselines under honest evaluation turned out to be exactly this.

This module therefore makes three things easy and one thing hard. Easy: a scaffold split, a grouped
split, a temporal split, and a constant baseline. Hard: claiming a model is better. `compare` returns a
**paired bootstrap** confidence interval on the metric *difference*, resampling the test items both
models were scored on. Two non-overlapping marginal intervals do not establish a difference; a paired
interval that excludes zero does.

Everything is deterministic given `seed`. No model here is a contribution; they are reference points.

  * `scaffold_split` groups by Bemis-Murcko scaffold, assigning whole scaffold groups, largest first, to
    the training side. No scaffold appears on both sides.
  * `grouped_split` does the same for any precomputed group label (assay, paper, target, cluster).
  * `time_split` trains on everything up to a cut year and tests after it — the only split that answers
    "would this have worked prospectively".
  * `baselines()` includes `constant`, which predicts the training mean (or majority class). If your
    model does not beat `constant` by a paired interval excluding zero, you have no result.
"""
from __future__ import annotations

from collections import defaultdict

import numpy as np

SEED = 20261016

__all__ = ["scaffold_split", "grouped_split", "random_split", "time_split", "baselines",
           "fit_predict", "metric", "compare", "evaluate_matrix",
           "conformal_regression", "coverage", "applicability_domain", "SEED"]

# ---------------------------------------------------------------- splits


def _health(tr, te):
    """`(usable, empty_reason)` for a split, so a split that is not a split cannot pass for one.

    A split whose test side is empty produced no evaluation, and every downstream number derived from
    it is NaN — which is worse than an error, because every NaN comparison is False, so a
    `if coverage < 0.9: warn` never fires. Measured before this was added: `grouped_split(["same"]*20)`
    returned `n_test: 0, frac_train_actual: 1.0` with nothing else to distinguish it from a working
    split, and `coverage()` on the result returned `{"coverage": nan, "n": 0, "n_missed": 0}` — a
    report of zero misses.

    Two groups are not enough to be safe, which is why the brief-level guard `n_clusters < 2` was not
    enough either: group sizes [1, 1] at `frac_train=0.8` give `target=2`, both groups fit in the
    training side, and the test side is empty with `n_groups: 2`.
    """
    if not len(tr) and not len(te):
        return False, "no_rows"
    if not len(te):
        return False, "empty_test"
    if not len(tr):
        return False, "empty_train"
    return True, None


def _assign_groups(groups, frac_train, seed):
    """Deterministically assign whole groups to train/test, largest group first.

    Largest-first is the standard scaffold-split convention: it puts the big, well-represented chemical
    series in training and leaves the singletons for test, which is the harder and more realistic
    direction. Ties are broken by the group key so the result does not depend on dict order.

    **`seed` is accepted and has no effect here, and that is deliberate.** There is no randomness in a
    largest-first assignment. It is kept in the signature because `random_split` takes one and callers
    pass `seed=SEED` uniformly, but a caller who varies the seed to show that a result is robust to the
    split gets the identical split back and would report stability that was never tested. Every info
    dict from a group split therefore carries `deterministic: True` and `seed_used: None`. To vary a
    group split, vary what defines the groups — the clustering threshold, generic versus exact
    scaffolds — or vary `frac_train`.
    """
    idx = defaultdict(list)
    for i, g in enumerate(groups):
        idx[g].append(i)
    order = sorted(idx, key=lambda g: (-len(idx[g]), str(g)))
    n = len(groups)
    target = int(round(frac_train * n))
    train, test = [], []
    for g in order:
        if len(train) + len(idx[g]) <= target or not train:
            train += idx[g]
        else:
            test += idx[g]
    # dtype=int explicitly: np.array(sorted([])) is a float64 array, and indexing with it raises
    # "arrays used as indices must be of integer (or boolean) type" — an error about dtypes where the
    # real condition is an empty test side, which is the thing the caller needs told.
    return np.array(sorted(train), dtype=int), np.array(sorted(test), dtype=int)


def scaffold_split(smiles_list, frac_train: float = 0.8, generic: bool = False, seed: int = SEED):
    """Split by Bemis-Murcko scaffold. Returns ``(train_idx, test_idx, info)``.

    `info` carries `n_scaffolds`, `n_train_scaffolds`, `n_test_scaffolds`, `n_unparsed`,
    `frac_train_actual`, and `usable`/`empty_reason`. Molecules RDKit cannot parse get their own
    singleton group keyed by their index and are counted in `n_unparsed`; report that count.

    **Check `usable` before evaluating.** A panel that is all one scaffold is a real dataset condition,
    not an error, and it yields an empty test side: four benzene analogues give `n_test: 0` with
    `frac_train_actual: 1.0`. `seed` does not affect the split (see `_assign_groups`).
    """
    from . import chem
    groups, unparsed = [], 0
    for i, s in enumerate(smiles_list):
        try:
            sc = chem.scaffold(s, generic=generic)
        except Exception:
            sc = None
        if not sc:
            sc = f"__unparsed_{i}"
            unparsed += 1
        groups.append(sc)
    tr, te = _assign_groups(groups, frac_train, seed)
    usable, reason = _health(tr, te)
    g = np.array(groups, dtype=object)
    info = {"split": "scaffold", "generic_scaffold": generic, "n_scaffolds": len(set(groups)),
            "usable": usable, "empty_reason": reason, "deterministic": True, "seed_used": None,
            "n_train_scaffolds": len(set(g[tr])) if len(tr) else 0,
            "n_test_scaffolds": len(set(g[te])) if len(te) else 0,
            "n_unparsed": unparsed, "n_train": len(tr), "n_test": len(te),
            "frac_train_actual": len(tr) / max(1, len(groups))}
    return tr, te, info


def grouped_split(groups, frac_train: float = 0.8, seed: int = SEED):
    """Split so that no group label spans train and test. Returns ``(train_idx, test_idx, info)``.

    Check `info["usable"]`: one group, or group sizes that all fit inside the training target, leave the
    test side empty. `seed` does not affect the split (see `_assign_groups`).
    """
    tr, te = _assign_groups(list(groups), frac_train, seed)
    usable, reason = _health(tr, te)
    g = np.array(list(groups), dtype=object)
    return tr, te, {"split": "grouped", "n_groups": len(set(g)),
                    "usable": usable, "empty_reason": reason,
                    "deterministic": True, "seed_used": None,
                    "n_train_groups": len(set(g[tr])) if len(tr) else 0,
                    "n_test_groups": len(set(g[te])) if len(te) else 0,
                    "n_train": len(tr), "n_test": len(te),
                    "frac_train_actual": len(tr) / max(1, len(g))}


def random_split(n: int, frac_train: float = 0.8, seed: int = SEED):
    """Row-wise random split. Included as the *optimistic reference*, not as an evaluation."""
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    k = int(round(frac_train * n))
    tr, te = np.sort(perm[:k]), np.sort(perm[k:])
    usable, reason = _health(tr, te)
    return tr, te, {"split": "random", "n_train": len(tr), "n_test": len(te),
                    "usable": usable, "empty_reason": reason,
                    "frac_train_actual": len(tr) / max(1, n), "seed": seed}


def time_split(times, cut):
    """Train on `times <= cut`, test on `times > cut`. Returns ``(train_idx, test_idx, info)``.

    A cut outside the range of `times` puts everything on one side and leaves the other empty —
    `time_split([2019, 2020, 2021], cut=2025)` trains on all three and tests on none, with
    `test_range: None` as the only hint. `info["usable"]` says so directly; check it before evaluating.
    """
    t = np.asarray(times, dtype=float)
    tr = np.where(t <= cut)[0]
    te = np.where(t > cut)[0]
    usable, reason = _health(tr, te)
    if not usable and reason in ("empty_test", "empty_train") and len(t):
        reason = f"{reason}: cut {float(cut)} is outside [{float(t.min())}, {float(t.max())}]"
    return tr, te, {"split": "time", "cut": float(cut), "n_train": len(tr), "n_test": len(te),
                    "usable": usable, "empty_reason": reason,
                    "frac_train_actual": len(tr) / max(1, len(t)),
                    "train_range": [float(t[tr].min()), float(t[tr].max())] if len(tr) else None,
                    "test_range": [float(t[te].min()), float(t[te].max())] if len(te) else None}

# ---------------------------------------------------------------- models


def baselines(task: str = "regression", seed: int = SEED):
    """Reference models, weakest first. `constant` is the floor every result must clear.

    regression: constant (training mean), ridge (linear), knn, gbt (gradient boosting)
    classification: constant (majority class), logistic (linear), knn, gbt

    Deliberately small and fixed: no hyperparameter search, because a search on the test set is the other
    half of the flattering-evaluation problem. If you tune, tune inside the training split and say how.
    """
    from sklearn.dummy import DummyClassifier, DummyRegressor
    from sklearn.ensemble import GradientBoostingClassifier, GradientBoostingRegressor
    from sklearn.linear_model import LogisticRegression, Ridge
    from sklearn.neighbors import KNeighborsClassifier, KNeighborsRegressor
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    if task == "regression":
        return {"constant": DummyRegressor(strategy="mean"),
                "ridge": make_pipeline(StandardScaler(with_mean=False), Ridge(alpha=1.0, random_state=seed)),
                "knn": KNeighborsRegressor(n_neighbors=5),
                "gbt": GradientBoostingRegressor(random_state=seed)}
    return {"constant": DummyClassifier(strategy="prior", random_state=seed),
            "logistic": make_pipeline(StandardScaler(with_mean=False),
                                      LogisticRegression(max_iter=2000, random_state=seed)),
            "knn": KNeighborsClassifier(n_neighbors=5),
            "gbt": GradientBoostingClassifier(random_state=seed)}


def fit_predict(model, X, y, train_idx, test_idx, task: str = "regression"):
    """Fit on the training rows and return predictions for the test rows.

    For classification the prediction is the positive-class probability, so a ranking metric such as AUC
    is meaningful. Raises if the training split has one class only, rather than returning a degenerate
    model that looks like it worked.
    """
    X, y = np.asarray(X, dtype=float), np.asarray(y)
    Xtr, ytr, Xte = X[train_idx], y[train_idx], X[test_idx]
    if task == "classification":
        if len(np.unique(ytr)) < 2:
            raise ValueError("training split contains a single class; the split is unusable for this task")
        model.fit(Xtr, ytr)
        p = model.predict_proba(Xte)
        classes = list(model.classes_)
        return p[:, classes.index(max(classes))]
    model.fit(Xtr, ytr)
    return model.predict(Xte)

# ---------------------------------------------------------------- metrics


def metric(y_true, y_pred, name: str = "spearman"):
    """One scalar metric. Supported: spearman, pearson, rmse, mae, r2, auc, ap, accuracy.

    Raises on an empty or mismatched input rather than returning NaN. NaN from this function means a
    genuinely undefined metric — a constant prediction has no rank correlation, a single-class test set
    has no AUC — and that distinction is only worth anything if "there was nothing to score" raises
    instead. `evaluate_matrix` catches it per cell and records `error`, so one unusable split still
    does not discard the table.
    """
    y_true, y_pred = np.asarray(y_true, dtype=float), np.asarray(y_pred, dtype=float)
    if y_true.size != y_pred.size:
        raise ValueError(f"metric({name!r}): y_true has {y_true.size} values and y_pred has "
                         f"{y_pred.size}; nothing can be scored against a different set of items")
    if y_true.size == 0:
        raise ValueError(f"metric({name!r}): the test set is empty. Check `info['usable']` on the "
                         f"split — a split with an empty test side evaluated nothing, and reporting "
                         f"NaN for it would read as an undefined metric rather than as no evaluation")
    if name in ("spearman", "pearson"):
        from scipy.stats import pearsonr, spearmanr
        # A constant vector has no rank correlation. Return nan rather than 0: "no correlation" and
        # "undefined" are different claims, and a bootstrap that silently averaged zeros would be wrong.
        const = (np.allclose(y_pred, y_pred.flat[0]) if y_pred.size else True) or \
                (np.allclose(y_true, y_true.flat[0]) if y_true.size else True)
        if len(y_true) < 3 or const:
            return float("nan")
        return float((spearmanr if name == "spearman" else pearsonr)(y_true, y_pred).statistic)
    if name == "rmse":
        return float(np.sqrt(np.mean((y_true - y_pred) ** 2)))
    if name == "mae":
        return float(np.mean(np.abs(y_true - y_pred)))
    if name == "r2":
        ss = np.sum((y_true - np.mean(y_true)) ** 2)
        return float("nan") if ss == 0 else float(1 - np.sum((y_true - y_pred) ** 2) / ss)
    if name in ("auc", "ap", "accuracy"):
        from sklearn.metrics import accuracy_score, average_precision_score, roc_auc_score
        if name == "accuracy":
            return float(accuracy_score(y_true, (y_pred >= 0.5).astype(int)))
        if len(np.unique(y_true)) < 2:
            return float("nan")
        return float((roc_auc_score if name == "auc" else average_precision_score)(y_true, y_pred))
    raise ValueError(f"unknown metric {name!r}")


def compare(y_true, pred_a, pred_b, name: str = "spearman", n_boot: int = 5000, seed: int = SEED,
            conf: float = 0.95, groups=None):
    """Paired bootstrap of ``metric(b) - metric(a)`` on the same test items.

    This is the test to use when claiming one model beats another: both models are scored on each
    resample of the *same* test set, so the shared difficulty of the items cancels. Pass `groups` (one
    label per test item, e.g. scaffold or assay) to resample groups instead of rows when the test items
    are clustered — an iid interval over clustered rows is too narrow.

    Returns a dict with `delta`, `ci`, `metric_a`, `metric_b`, `p_two_sided` (bootstrap, the proportion
    of resamples on the other side of zero, doubled), `n_test`, `n_boot` and `excludes_zero`.
    """
    y_true = np.asarray(y_true, dtype=float)
    a, b = np.asarray(pred_a, dtype=float), np.asarray(pred_b, dtype=float)
    if not (len(y_true) == len(a) == len(b)):
        raise ValueError("y_true, pred_a and pred_b must be the same length (the same test set)")
    m_a, m_b = metric(y_true, a, name), metric(y_true, b, name)
    rng = np.random.default_rng(seed)
    n = len(y_true)
    if groups is not None:
        g = np.asarray(list(groups), dtype=object)
        if len(g) != n:
            raise ValueError("groups must have one label per test item")
        keys = np.array(sorted(set(g)), dtype=object)
        members = {k: np.where(g == k)[0] for k in keys}
    deltas = []
    for _ in range(n_boot):
        if groups is None:
            idx = rng.integers(0, n, n)
        else:
            picked = keys[rng.integers(0, len(keys), len(keys))]
            idx = np.concatenate([members[k] for k in picked])
        d = metric(y_true[idx], b[idx], name) - metric(y_true[idx], a[idx], name)
        if not np.isnan(d):
            deltas.append(d)
    deltas = np.array(deltas)
    if len(deltas) < max(100, n_boot // 10):
        return {"delta": m_b - m_a, "ci": None, "metric_a": m_a, "metric_b": m_b,
                "n_test": n, "n_boot": len(deltas), "excludes_zero": False,
                "note": "too few usable bootstrap resamples for an interval (degenerate test set)"}
    lo, hi = np.percentile(deltas, [(1 - conf) / 2 * 100, (1 + conf) / 2 * 100])
    frac = float(np.mean(deltas <= 0)) if (m_b - m_a) > 0 else float(np.mean(deltas >= 0))
    return {"delta": float(m_b - m_a), "ci": [float(lo), float(hi)], "metric_a": m_a, "metric_b": m_b,
            "metric": name, "p_two_sided": float(min(1.0, 2 * frac)), "n_test": n,
            "n_boot": len(deltas), "conf": conf, "clustered": groups is not None,
            "excludes_zero": bool(lo > 0 or hi < 0)}


def evaluate_matrix(X, y, splits, models=None, task: str = "regression", metrics=("spearman", "rmse"),
                    seed: int = SEED):
    """Every model under every split. Returns ``{split_name: {model_name: {...}}}``.

    Each cell holds the metrics, `n_test`, and the test-set predictions under `pred`, so you can run
    `compare` on any pair afterwards. A cell that raises records `error` instead of failing the run,
    because one unusable split should not discard the rest of the table.
    """
    models = models or baselines(task, seed=seed)
    out = {}
    for sname, (tr, te, _info) in splits.items():
        out[sname] = {}
        for mname, model in models.items():
            try:
                from sklearn.base import clone
                pred = fit_predict(clone(model), X, y, tr, te, task=task)
                cell = {m: metric(np.asarray(y, dtype=float)[te], pred, m) for m in metrics}
                cell.update({"n_train": int(len(tr)), "n_test": int(len(te)), "pred": pred})
                out[sname][mname] = cell
            except Exception as e:
                out[sname][mname] = {"error": f"{type(e).__name__}: {e}"}
    return out


# ---------------------------------------------------------------- calibrated uncertainty
def conformal_regression(y_cal, pred_cal, pred_test, alpha: float = 0.1):
    """Split-conformal prediction intervals for a regression model.

    Fit the model on a training split, predict a held-out **calibration** split, and pass the calibration
    residuals here together with the test predictions. The returned interval has a distribution-free
    finite-sample guarantee: for exchangeable data, the probability that the true value falls inside is
    at least ``1 - alpha``, whatever the model is and however badly it is specified. The model does not
    have to be good, or correct, or Gaussian; it has to be *fixed* before calibration.

    The guarantee rests entirely on exchangeability, and this is the part that matters in practice here:
    **a realistic split deliberately breaks exchangeability.** Scaffold, grouped and temporal splits exist
    precisely because the test set is not drawn from the training distribution, so conformal coverage
    under those splits is an empirical question, not a guarantee. Measure it (`coverage` below) and report
    the measured number, never the nominal one. A brief that cites 90% coverage under a scaffold split
    without having measured it is making the same error the split was introduced to prevent.

    Returns ``{lower, upper, width, q, alpha, n_cal, note}`` with `lower`/`upper` as arrays over the test
    predictions. `q` is the conformal quantile of the absolute calibration residuals.
    """
    y_cal, pred_cal = np.asarray(y_cal, dtype=float), np.asarray(pred_cal, dtype=float)
    pred_test = np.asarray(pred_test, dtype=float)
    if len(y_cal) != len(pred_cal):
        raise ValueError("y_cal and pred_cal must be the same length")
    n = len(y_cal)
    if n < 20:
        raise ValueError(f"split-conformal needs a calibration set; {n} points cannot support "
                         f"a {1 - alpha:.0%} interval (the quantile index would exceed the sample)")
    scores = np.abs(y_cal - pred_cal)
    # The finite-sample correction: the ceil((n+1)(1-alpha))-th smallest score, not the plain quantile.
    k = int(np.ceil((n + 1) * (1 - alpha)))
    if k > n:
        raise ValueError(f"alpha={alpha} is too small for a calibration set of {n}; "
                         f"the smallest achievable alpha here is {1 / (n + 1):.3f}")
    q = float(np.sort(scores)[k - 1])
    return {"lower": pred_test - q, "upper": pred_test + q, "width": 2 * q, "q": q, "alpha": alpha,
            "n_cal": n,
            "note": ("distribution-free coverage >= 1-alpha under exchangeability only; a scaffold, "
                     "grouped or temporal split breaks exchangeability by design, so measure coverage "
                     "on the test set and report the measured value")}


def coverage(y_true, lower, upper):
    """Empirical coverage and mean width of a set of intervals. Report this, not the nominal level.

    Raises on an empty input. It used to return `{"coverage": nan, "n": 0, "n_missed": 0}` — a report
    of zero misses — behind a numpy "Mean of empty slice" warning that nothing reads, and because every
    NaN comparison is False, a caller's `if cov["coverage"] < target` check passed silently.
    """
    y_true = np.asarray(y_true, dtype=float)
    lower, upper = np.asarray(lower, dtype=float), np.asarray(upper, dtype=float)
    if not (len(y_true) == len(lower) == len(upper)):
        raise ValueError("y_true, lower and upper must be the same length")
    if len(y_true) == 0:
        raise ValueError("coverage: no intervals to measure. A measured coverage is the number "
                         "docs/METHODS.md 3b requires; NaN over zero items is not a measurement")
    inside = (y_true >= lower) & (y_true <= upper)
    return {"coverage": float(inside.mean()), "n": int(len(y_true)),
            "mean_width": float(np.mean(upper - lower)),
            "n_missed": int((~inside).sum())}


def applicability_domain(X_train, X_test, metric: str = "tanimoto", k: int = 5):
    """How far each test point sits from the training set, as a similarity to its k nearest neighbours.

    A prediction for a molecule unlike anything in training is an extrapolation, and the model's error on
    it is not the error its test metric reports. `tanimoto` is for binary fingerprints; `euclidean` for
    continuous features (returned as a negative distance so that higher always means closer, and the
    array is directly rankable either way).

    Returns ``{score, median, q10, n_train, n_test, metric, k}`` with `score` one value per test point.
    There is deliberately no threshold: "inside the domain" is a choice with consequences, so make it in
    the brief, state it, and show how the test metric changes across the range rather than hiding the
    extrapolations in an average.
    """
    A, B = np.asarray(X_train, dtype=float), np.asarray(X_test, dtype=float)
    if A.ndim != 2 or B.ndim != 2 or A.shape[1] != B.shape[1]:
        raise ValueError(f"feature shapes do not match: train {A.shape}, test {B.shape}")
    k = max(1, min(k, len(A)))
    if metric == "tanimoto":
        inter = B @ A.T
        a = (B * B).sum(axis=1)[:, None]
        b = (A * A).sum(axis=1)[None, :]
        sim = inter / np.maximum(a + b - inter, 1e-12)
    elif metric == "euclidean":
        d = np.sqrt(np.maximum(((B[:, None, :] - A[None, :, :]) ** 2).sum(axis=2), 0.0))
        sim = -d
    else:
        raise ValueError(f"unknown metric {metric!r}; use 'tanimoto' or 'euclidean'")
    nn = np.sort(sim, axis=1)[:, -k:]
    score = nn.mean(axis=1)
    return {"score": score, "median": float(np.median(score)), "q10": float(np.percentile(score, 10)),
            "n_train": int(len(A)), "n_test": int(len(B)), "metric": metric, "k": k}
