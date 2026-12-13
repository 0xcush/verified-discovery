"""Statistical primitives the methods standard requires.

Every function returns a dict carrying the estimate, the interval, the method name and the seed, so a
`result.json` key_finding can be built straight from it without the caller re-describing the method (and
getting the description wrong, which is a recurring reviewer complaint).

The trap this module exists to prevent: **treating clustered observations as independent.** Bioactivity
rows cluster within assays and papers; occurrence records cluster within datasets; trial records cluster
within sponsors. An iid interval over hundreds of thousands of such rows is arithmetically correct and
scientifically meaningless, because it describes the precision of a count, not the uncertainty of the
quantity anyone cares about. Pass `cluster=` to `bootstrap_ci` whenever the rows are not independent.

The second trap, closed on 2026-10-17 after it was found by probing: **a caller's own mistake in a
parameter must never come back as a scientific quantity.** None of these functions validated `conf`,
`alpha` or the resample count, and every one of them then answered confidently. Measured before the
fix, on k=5, n=20: `wilson_ci(conf=1.5)` returned the interval (0.0, 1.0) labelled "Wilson score 150%
CI", because `norm.ppf(1.25)` is NaN and `max(0.0, NaN)` is 0.0 while `min(1.0, NaN)` is 1.0 — every
NaN comparison is False, so the clamps silently widened the interval to the entire support.
`wilson_ci(conf=0)` returned **(0.25, 0.25)**, a zero-width interval, which is the exact shape the
verifier now fails as critical. `bootstrap_ci(n_boot=0)` and `block_bootstrap_slope(n_boot=0)` returned
`ci: (nan, nan)` with the note "no valid bootstrap replicates" — a note that blames the caller's
statistic for a condition the caller created by asking for zero resamples.
`permutation_test(n_perm=0)` returned `p_value: 1.0`, a confident non-significant result from no
permutations at all. And `benjamini_hochberg(alpha=1.5)` rejected every hypothesis it was given,
labelled "Benjamini-Hochberg FDR at alpha=1.5", so a scan of 200 targets with a mistyped alpha returns
200 findings. All five now raise `ValueError` naming the parameter and the value. A guard that fires is
worth more than an interval that is arithmetically derived from nonsense.
"""
from __future__ import annotations

import math
from collections import defaultdict

import numpy as np

__all__ = ["wilson_ci", "bootstrap_ci", "permutation_test", "theil_sen", "block_bootstrap_slope",
           "benjamini_hochberg", "cohens_h", "cliffs_delta"]


def _check_conf(conf, where: str) -> float:
    """A confidence level is strictly inside (0, 1), or there is no interval to report.

    Both endpoints are refused rather than clamped. At conf == 0 the Wilson interval collapses to a
    single point and a degenerate interval misread as a certainty is the failure this repository fails
    briefs for; at conf == 1 the normal quantile is infinite. Outside [0, 1] the quantile is NaN, and a
    NaN that reaches a `max()`/`min()` clamp disappears into the full support without a warning.
    """
    try:
        conf = float(conf)
    except (TypeError, ValueError):
        raise ValueError(f"{where}: conf={conf!r} is not a number; it is a probability in (0, 1)") from None
    if not (conf > 0.0 and conf < 1.0):
        raise ValueError(
            f"{where}: conf={conf} is not a confidence level. It must lie strictly inside (0, 1) — "
            f"0.95, not 95; and neither endpoint, since conf=0 yields a zero-width interval and "
            f"conf=1 an infinite one.")
    return conf


def _conf_label(conf: float) -> str:
    """The confidence level as a percentage string that does not lie.

    `int(conf * 100)` truncates, so conf=0.999999 printed as "99% CI" — a method description claiming
    less precision than was asked for. Non-integer percentages keep their digits.
    """
    pct = conf * 100.0
    return str(int(round(pct))) if abs(pct - round(pct)) < 1e-9 else f"{pct:.6g}"


def _check_resamples(n, name: str, where: str) -> int:
    """A resample count of zero is a request for no evidence, not a result."""
    try:
        n = int(n)
    except (TypeError, ValueError):
        raise ValueError(f"{where}: {name}={n!r} is not an integer") from None
    if n < 1:
        raise ValueError(
            f"{where}: {name}={n} asks for no resamples at all. Returning an interval or a p-value "
            f"from zero resamples would describe nothing; pass a positive count.")
    return n


def _z(conf: float) -> float:
    """Two-sided normal quantile. scipy is available, but this keeps the module import-light."""
    from scipy.stats import norm
    z = float(norm.ppf(1 - (1 - conf) / 2))
    if not math.isfinite(z):                      # unreachable via _check_conf; a tripwire, not a path
        raise ValueError(f"_z: conf={conf} gives a non-finite quantile {z}")
    return z


def wilson_ci(k: int, n: int, conf: float = 0.95, as_percent: bool = False) -> dict:
    """Wilson score interval for a binomial proportion.

    Preferred over the normal approximation: it stays inside [0, 1] and behaves at extreme proportions and
    small n, where the Wald interval produces intervals that cover impossible values.

    Assumes the n trials are independent. If your rows cluster (same assay, same paper, same dataset), this
    interval is too narrow and `bootstrap_ci(..., cluster=...)` is the honest alternative.
    """
    conf = _check_conf(conf, "wilson_ci")
    k, n = int(k), int(n)
    if n <= 0:
        return {"estimate": float("nan"), "ci": (float("nan"), float("nan")), "n": 0,
                "method": "Wilson score interval", "conf": conf, "seed": None,
                "note": "n == 0; interval undefined"}
    if not 0 <= k <= n:
        raise ValueError(f"k={k} must be within [0, n={n}]")
    z = _z(conf)
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    lo, hi = max(0.0, centre - half), min(1.0, centre + half)
    mult = 100.0 if as_percent else 1.0
    return {"estimate": p * mult, "ci": (lo * mult, hi * mult), "n": n, "k": k,
            "method": f"Wilson score {_conf_label(conf)}% CI", "conf": conf, "seed": None,
            "unit": "percent" if as_percent else "proportion"}


def bootstrap_ci(data, stat_fn, n_boot: int = 5000, seed: int = 7, conf: float = 0.95,
                 cluster=None) -> dict:
    """Non-parametric bootstrap interval, optionally resampling CLUSTERS rather than rows.

    `data` is a sequence; `stat_fn` maps a sequence to a scalar. When `cluster` is given (a sequence of the
    same length holding a group label per row), whole clusters are resampled with replacement and their
    rows carried along. That is the correct unit when rows within a group are not independent.

    Failure modes worth knowing:
      * A statistic that is undefined on some resamples (e.g. a ratio whose denominator can be zero)
        produces NaNs; those resamples are dropped and the count is reported in `n_valid`. If `n_valid`
        falls far below `n_boot`, the interval is not trustworthy.
      * The percentile bootstrap is biased for strongly skewed statistics at small n. Below roughly 20
        independent units, treat the interval as indicative.
      * Resampling clusters when there are very few clusters (< ~10) gives intervals that are themselves
        noisy; the `n_clusters` field is returned so a reviewer can see this.
    """
    conf = _check_conf(conf, "bootstrap_ci")
    n_boot = _check_resamples(n_boot, "n_boot", "bootstrap_ci")
    rng = np.random.default_rng(seed)
    data = list(data)
    n = len(data)
    if n == 0:
        raise ValueError("bootstrap_ci: empty data")
    point = float(stat_fn(data))

    if cluster is None:
        idx_pool = None
        n_units = n
    else:
        cluster = list(cluster)
        if len(cluster) != n:
            raise ValueError(f"cluster length {len(cluster)} != data length {n}")
        groups = defaultdict(list)
        for row, key in zip(data, cluster):
            groups[key].append(row)
        idx_pool = list(groups.values())
        n_units = len(idx_pool)

    stats = []
    for _ in range(n_boot):
        if idx_pool is None:
            sample = [data[i] for i in rng.integers(0, n, n)]
        else:
            picked = rng.integers(0, n_units, n_units)
            sample = [row for j in picked for row in idx_pool[j]]
        if not sample:
            continue
        try:
            v = float(stat_fn(sample))
        except (ZeroDivisionError, ValueError, FloatingPointError):
            continue
        if math.isfinite(v):
            stats.append(v)

    if not stats:
        return {"estimate": point, "ci": (float("nan"), float("nan")), "n": n,
                "method": "percentile bootstrap", "seed": seed, "conf": conf, "n_valid": 0,
                "note": "no valid bootstrap replicates"}
    a = (1 - conf) / 2 * 100
    lo, hi = float(np.percentile(stats, a)), float(np.percentile(stats, 100 - a))
    unit = "cluster" if cluster is not None else "row"
    return {"estimate": point, "ci": (lo, hi), "n": n, "n_units": n_units, "n_clusters": n_units if cluster is not None else None,
            "method": f"percentile bootstrap, {n_boot} resamples, resampled by {unit}, "
                      f"{_conf_label(conf)}% CI",
            "seed": seed, "conf": conf, "n_valid": len(stats)}


def permutation_test(a, b, stat_fn=None, n_perm: int = 10000, seed: int = 7,
                     alternative: str = "two-sided") -> dict:
    """Exchangeability test for a difference between two groups.

    Default statistic is the difference in means. The p-value uses the (r+1)/(n+1) correction, so it is
    never reported as exactly 0: with `n_perm` permutations the smallest achievable p-value is
    1/(n_perm+1), and claiming anything smaller is an artefact of the resolution of the test.

    Assumes exchangeability under the null. If the two groups differ in cluster structure (e.g. one is
    dominated by a single paper), permuting rows tests the wrong null.
    """
    n_perm = _check_resamples(n_perm, "n_perm", "permutation_test")
    if alternative not in ("two-sided", "greater", "less"):
        raise ValueError(f"permutation_test: alternative={alternative!r} must be one of "
                         f"'two-sided', 'greater', 'less' — an unrecognised value silently became "
                         f"a one-sided 'less' test")
    rng = np.random.default_rng(seed)
    a, b = np.asarray(list(a), float), np.asarray(list(b), float)
    if len(a) == 0 or len(b) == 0:
        raise ValueError("permutation_test: both groups must be non-empty")
    if stat_fn is None:
        def stat_fn(x, y):
            return float(np.mean(x) - np.mean(y))
    observed = float(stat_fn(a, b))
    pool = np.concatenate([a, b])
    na = len(a)
    count = 0
    for _ in range(n_perm):
        rng.shuffle(pool)
        v = float(stat_fn(pool[:na], pool[na:]))
        if alternative == "two-sided":
            count += abs(v) >= abs(observed) - 1e-12
        elif alternative == "greater":
            count += v >= observed - 1e-12
        else:
            count += v <= observed + 1e-12
    p = (count + 1) / (n_perm + 1)
    return {"estimate": observed, "p_value": float(p), "n": int(na + len(b)), "n_a": int(na), "n_b": int(len(b)),
            "method": f"permutation test, {n_perm} permutations, {alternative}", "seed": seed,
            "p_floor": 1 / (n_perm + 1)}


def theil_sen(x, y) -> float:
    """Median of pairwise slopes. Robust to outliers and does not assume normal residuals.

    Preferred over ordinary least squares for short count-derived series, where a single anomalous year
    can dominate an OLS fit. Returns NaN when fewer than two distinct x values are supplied.
    """
    x, y = np.asarray(list(x), float), np.asarray(list(y), float)
    if len(x) != len(y):
        raise ValueError("theil_sen: x and y must be the same length")
    slopes = [(y[j] - y[i]) / (x[j] - x[i])
              for i in range(len(x)) for j in range(i + 1, len(x)) if x[j] != x[i]]
    return float(np.median(slopes)) if slopes else float("nan")


def block_bootstrap_slope(x, y, n_boot: int = 5000, seed: int = 7, conf: float = 0.95) -> dict:
    """Theil-Sen slope with a block bootstrap over the x units (typically years).

    Resampling whole x units rather than individual points respects serial dependence: adjacent years in a
    publication or registration series are not independent draws. Resamples that leave fewer than three
    distinct x values are discarded, since a slope through two points is not informative.
    """
    conf = _check_conf(conf, "block_bootstrap_slope")
    n_boot = _check_resamples(n_boot, "n_boot", "block_bootstrap_slope")
    rng = np.random.default_rng(seed)
    x, y = np.asarray(list(x), float), np.asarray(list(y), float)
    if len(x) != len(y):
        raise ValueError(f"block_bootstrap_slope: x length {len(x)} != y length {len(y)}")
    point = theil_sen(x, y)
    slopes = []
    for _ in range(n_boot):
        idx = np.sort(rng.integers(0, len(x), len(x)))
        if len(set(x[idx].tolist())) < 3:
            continue
        s = theil_sen(x[idx], y[idx])
        if math.isfinite(s):
            slopes.append(s)
    if not slopes:
        return {"estimate": point, "ci": (float("nan"), float("nan")), "n": len(x),
                "method": "Theil-Sen with block bootstrap", "seed": seed, "conf": conf, "n_valid": 0}
    a = (1 - conf) / 2 * 100
    return {"estimate": point, "ci": (float(np.percentile(slopes, a)), float(np.percentile(slopes, 100 - a))),
            "n": len(x), "method": f"Theil-Sen slope, block bootstrap over {len(x)} x-units, {n_boot} resamples",
            "seed": seed, "conf": conf, "n_valid": len(slopes)}


def benjamini_hochberg(pvals, alpha: float = 0.05) -> dict:
    """Benjamini-Hochberg FDR control.

    Required whenever many units (species, genes, countries, targets) are scanned, which is the standard
    route to a false finding in this system. Controls the expected proportion of false positives among
    rejections, NOT the probability of any false positive; a BH-significant result is not a guarantee.

    Returns adjusted p-values in the original input order plus a boolean rejection mask.
    """
    try:
        alpha = float(alpha)
    except (TypeError, ValueError):
        raise ValueError(f"benjamini_hochberg: alpha={alpha!r} is not a number") from None
    if not (alpha > 0.0 and alpha < 1.0):
        raise ValueError(
            f"benjamini_hochberg: alpha={alpha} is not a false-discovery rate. It must lie strictly "
            f"inside (0, 1); at alpha >= 1 every hypothesis is rejected, which is how a scan of many "
            f"targets returns one finding per target.")
    p = np.asarray(list(pvals), float)
    if p.size and not np.all(np.isfinite(p)):
        raise ValueError("benjamini_hochberg: pvals contains NaN or infinity; a test that did not "
                         "produce a p-value must be excluded by the caller, not ranked")
    if p.size and (p.min() < 0.0 or p.max() > 1.0):
        raise ValueError(f"benjamini_hochberg: pvals outside [0, 1] "
                         f"(min {p.min()}, max {p.max()})")
    n = len(p)
    if n == 0:
        return {"adjusted": [], "rejected": [], "n": 0, "alpha": alpha,
                "method": "Benjamini-Hochberg FDR", "seed": None, "n_rejected": 0}
    order = np.argsort(p)
    ranked = p[order]
    adj = ranked * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]   # enforce monotonicity
    adj = np.clip(adj, 0, 1)
    out = np.empty(n, float)
    out[order] = adj
    rejected = out <= alpha
    return {"adjusted": out.tolist(), "rejected": rejected.tolist(), "n": n, "alpha": alpha,
            "method": f"Benjamini-Hochberg FDR at alpha={alpha}", "seed": None,
            "n_rejected": int(rejected.sum())}


def cohens_h(p1: float, p2: float) -> dict:
    """Effect size for the difference between two proportions (arcsine-transformed).

    Use alongside a p-value, never instead of a confidence interval. Conventional reading: 0.2 small,
    0.5 medium, 0.8 large. Those conventions are rules of thumb from behavioural research and carry no
    particular authority in this domain; report the raw difference too.
    """
    for v, name in ((p1, "p1"), (p2, "p2")):
        if not 0 <= v <= 1:
            raise ValueError(f"cohens_h: {name}={v} must be a proportion in [0, 1]")
    h = 2 * math.asin(math.sqrt(p1)) - 2 * math.asin(math.sqrt(p2))
    mag = abs(h)
    label = "negligible" if mag < 0.2 else "small" if mag < 0.5 else "medium" if mag < 0.8 else "large"
    return {"estimate": float(h), "magnitude": label, "p1": p1, "p2": p2,
            "method": "Cohen's h (arcsine difference of proportions)", "seed": None,
            "raw_difference": float(p1 - p2)}


def cliffs_delta(a, b) -> dict:
    """Non-parametric effect size: P(x > y) - P(x < y) for x drawn from a, y from b.

    Distribution-free, so it is the right companion to a permutation test on skewed data such as potency
    values. Ranges from -1 to 1. Ties are handled explicitly and counted in neither direction.
    """
    a, b = np.asarray(list(a), float), np.asarray(list(b), float)
    if len(a) == 0 or len(b) == 0:
        raise ValueError("cliffs_delta: both groups must be non-empty")
    greater = less = 0
    for x in a:
        greater += int(np.sum(x > b))
        less += int(np.sum(x < b))
    total = len(a) * len(b)
    d = (greater - less) / total
    mag = abs(d)
    label = "negligible" if mag < 0.147 else "small" if mag < 0.33 else "medium" if mag < 0.474 else "large"
    return {"estimate": float(d), "magnitude": label, "n_a": len(a), "n_b": len(b),
            "method": "Cliff's delta", "seed": None, "n_pairs": total}
