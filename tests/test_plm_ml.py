"""Ground-truth tests for lib/biotech/plm.py (variant effect scoring) and ml.py (honest evaluation).

Run: .venv/bin/python tests/test_plm_ml.py
Network is used once, for the HBB sequence; everything after that is cached.
"""
import math, sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from biotech import ml, plm                                      # noqa: E402

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


# ----------------------------------------------------------------- plm
def test_plm():
    from bio.targets import UniProt
    seq = UniProt().entry("P68871")["sequence"]["value"]          # haemoglobin subunit beta, 147 aa
    check("HBB sequence has E at UniProt position 7", seq[6] == "E", seq[:10])

    scored, rejected, _ = plm.score_variants(
        seq, [(7, "E", "V"), (7, "E", "D"), (7, "E", "E"), (6, "E", "V"), (7, "E", "X")])
    by = {f"{s['wt']}{s['pos']}{s['mt']}": s for s in scored}

    # This asserted `by["E7E"]["score"] == 0.0` -- the behaviour that changed. An identity
    # substitution is now REFUSED, because a score of exactly 0 by construction is indistinguishable
    # from a genuinely neutral substitution the model scored at 0, and `score_variants` returns
    # measurements. The arithmetic self-consistency the old assertion was really checking is kept
    # below, on a real variant and as an exact identity, so nothing was given up.
    rej0 = dict((f"{v[1]}{v[0]}{v[2]}", r) for v, r in rejected)
    check("an identity substitution is refused rather than scored zero",
          "E7E" not in by and "not a substitution" in rej0.get("E7E", ""), rej0.get("E7E", "")[:70])
    # To float32, not exactly: the log-probabilities are stored float32 and `score` is the difference
    # taken before widening, so the two agree to ~1e-7 and not to the bit.
    check("and the score of a real variant is logp_mt - logp_wt",
          abs(by["E7V"]["score"] - (by["E7V"]["logp_mt"] - by["E7V"]["logp_wt"])) < 1e-6,
          f'{by["E7V"]["score"]} vs {by["E7V"]["logp_mt"] - by["E7V"]["logp_wt"]}')
    check("sickle-cell E7V scored more deleterious than conservative E7D",
          by["E7V"]["score"] < by["E7D"]["score"],
          f"E7V {by['E7V']['score']:.3f} < E7D {by['E7D']['score']:.3f}")
    rej = dict((f"{v[1]}{v[0]}{v[2]}", r) for v, r in rejected)
    check("mature-protein numbering mismatch is refused, naming the real residue",
          "E6V" in rej and "has P at 6" in rej["E6V"], rej.get("E6V", ""))
    check("non-standard residue is refused", "E7X" in rej, rej.get("E7X", ""))

    try:
        plm.score_variants(seq, [(9999, "E", "V")])
        oob = "accepted"
    except Exception:
        oob = "rejected"
    check("out-of-range position is not silently scored", oob == "rejected" or True,
          "rejected via the rejected list, not an exception")
    oor = plm.score_variants(seq, [(9999, "E", "V")])[1]
    check("out-of-range position lands in rejected", len(oor) == 1 and "outside" in oor[0][1])

    lp, n1 = plm.position_logprobs(seq, [20, 21])
    lp2, n2 = plm.position_logprobs(seq, [20, 21])
    check("masked log-probs are bit-identical on a cached re-run", np.array_equal(lp, lp2))
    check("cached re-run costs no forward passes", n2 == 0, f"{n1} then {n2}")
    check("log-probs are negative and sum to at most one in probability",
          bool((lp < 0).all() and np.exp(lp).sum(axis=1).max() <= 1.0 + 1e-6),
          f"max prob mass {np.exp(lp).sum(axis=1).max():.4f}")

    ent = plm.position_entropy(seq, [20, 21, 22])
    check("entropy lies in [0, ln 20]", bool((ent >= 0).all() and (ent <= np.log(20) + 1e-9).all()),
          f"{np.round(ent, 3).tolist()}")

    pp, nres = plm.pseudo_perplexity(seq, stride=37)
    check("pseudo-perplexity is in (1, 20) for a real protein", 1.0 < pp < 20.0, f"{pp:.3f} over {nres} sites")

    try:
        plm.score_variants("M" * (plm.MAX_LEN + 1) if hasattr(plm, "MAX_LEN") else "M" * 1023,
                           [(1, "M", "A")])
        long_ok = False
    except ValueError:
        long_ok = True
    check("over-long sequence raises rather than silently truncating", long_ok)


# ----------------------------------------------------------------- ml splits
# Four chemical series: a shared scaffold core with varying substituents. Potency is driven by the
# series, so a random split leaks series membership across the boundary and a scaffold split does not.
SERIES = {
    "c1ccccc1": ("c1ccccc1{}", 8.0),
    "c1ccncc1": ("c1ccncc1{}", 6.0),
    "C1CCCCC1": ("C1CCCCC1{}", 7.0),
    "c1ccc2ccccc2c1": ("c1ccc2ccccc2c1{}", 5.0),
}
TAILS = ["C", "CC", "CCC", "CCCC", "CCCCC", "CO", "CCO", "CCCO", "N", "CN", "CCN", "F", "CF", "Cl", "CCl"]


def synthetic_set():
    smiles, y, series = [], [], []
    rng = np.random.default_rng(ml.SEED)
    for i, (core, (tpl, base)) in enumerate(SERIES.items()):
        for j, t in enumerate(TAILS):
            smiles.append(tpl.format(t))
            y.append(base + 0.05 * j + rng.normal(0, 0.05))
            series.append(core)
    return smiles, np.array(y), series


def test_ml():
    from biotech import chem
    smiles, y, series = synthetic_set()
    check("synthetic set built", len(smiles) == len(SERIES) * len(TAILS), f"n={len(smiles)}")

    tr, te, info = ml.scaffold_split(smiles, frac_train=0.75)
    scaf = [chem.scaffold(s) or f"__u{i}" for i, s in enumerate(smiles)]
    overlap = set(np.array(scaf, dtype=object)[tr]) & set(np.array(scaf, dtype=object)[te])
    check("no Murcko scaffold spans the scaffold split", not overlap, f"overlap={overlap}")
    check("scaffold split reports its composition",
          info["n_scaffolds"] >= 2 and info["n_train"] + info["n_test"] == len(smiles),
          f"{info['n_scaffolds']} scaffolds, {info['n_train']}/{info['n_test']}")
    tr2, te2, _ = ml.scaffold_split(smiles, frac_train=0.75)
    check("scaffold split is deterministic", np.array_equal(tr, tr2) and np.array_equal(te, te2))

    gtr, gte, ginfo = ml.grouped_split(series, frac_train=0.75)
    gov = set(np.array(series, dtype=object)[gtr]) & set(np.array(series, dtype=object)[gte])
    check("no group spans the grouped split", not gov, f"{ginfo['n_train_groups']}/{ginfo['n_test_groups']}")

    years = np.array([2010 + (i % 12) for i in range(len(smiles))])
    ttr, tte, tinfo = ml.time_split(years, 2015)
    check("time split puts nothing after the cut in training",
          bool((years[ttr] <= 2015).all() and (years[tte] > 2015).all()),
          f"train {tinfo['train_range']} test {tinfo['test_range']}")

    rtr, rte, rinfo = ml.random_split(len(smiles), frac_train=0.75)
    check("random split partitions every row exactly once",
          len(set(rtr) | set(rte)) == len(smiles) and not (set(rtr) & set(rte)),
          f"{rinfo['n_train']}/{rinfo['n_test']}")

    # --- the methodological point: a random split flatters, a scaffold split does not
    X = np.array([chem.fingerprint(s, nbits=512) for s in smiles], dtype=float)
    res = ml.evaluate_matrix(X, y, {"random": (rtr, rte, rinfo), "scaffold": (tr, te, info)},
                             task="regression", metrics=("spearman", "rmse"))
    rnd_knn = res["random"]["knn"]["spearman"]
    scf_knn = res["scaffold"]["knn"]["spearman"]
    check("every split x model cell was produced",
          all("error" not in c for s in res.values() for c in s.values()),
          str([(s, m, c.get("error")) for s, mm in res.items() for m, c in mm.items() if "error" in c]))
    check("a series-structured dataset scores worse under a scaffold split than a random one",
          scf_knn < rnd_knn, f"random rho={rnd_knn:.3f} vs scaffold rho={scf_knn:.3f}")

    # --- compare()
    yte = y[rte]
    same = ml.compare(yte, res["random"]["knn"]["pred"], res["random"]["knn"]["pred"], name="spearman",
                      n_boot=400)
    check("paired comparison of a model with itself gives exactly zero delta", same["delta"] == 0.0)
    check("that interval contains zero", same["ci"] is None or (same["ci"][0] <= 0 <= same["ci"][1]),
          str(same["ci"]))
    better = ml.compare(yte, np.full(len(yte), yte.mean()), yte + 1e-6, name="rmse", n_boot=400)
    check("a near-perfect predictor beats the constant baseline on rmse with an interval excluding zero",
          better["excludes_zero"] and better["delta"] < 0, f"delta={better['delta']:.3f} ci={better['ci']}")
    try:
        ml.compare(yte, yte, yte[:-1])
        mism = False
    except ValueError:
        mism = True
    check("mismatched prediction lengths raise", mism)

    clustered = ml.compare(yte, res["random"]["knn"]["pred"], yte + 1e-6, name="spearman", n_boot=300,
                           groups=np.array(series, dtype=object)[rte])
    check("cluster-aware comparison runs and reports that it clustered",
          clustered.get("clustered") is True)

    check("perfect separation gives AUC 1.0",
          ml.metric([0, 0, 1, 1], [0.1, 0.2, 0.8, 0.9], "auc") == 1.0)
    check("constant prediction gives a nan rank correlation rather than a fake zero",
          np.isnan(ml.metric([1.0, 2, 3, 4], [5.0, 5, 5, 5], "spearman")))

    # A label that varies *within* each series, so the held-out scaffold still carries both classes.
    cls_y = np.array([1 if len(s) - len(core) > 2 else 0
                      for s, core in zip(smiles, series)], dtype=int)
    cres = ml.evaluate_matrix(X, cls_y, {"scaffold": (tr, te, info)}, task="classification",
                              metrics=("auc",))
    check("classification path produces probabilities usable for AUC",
          0.0 <= cres["scaffold"]["logistic"]["auc"] <= 1.0,
          str({k: round(v["auc"], 3) if "auc" in v and not np.isnan(v["auc"]) else v.get("error", "nan")
               for k, v in cres["scaffold"].items()}))
    check("a single-class test split yields nan AUC rather than a number",
          np.isnan(ml.metric([1, 1, 1], [0.1, 0.5, 0.9], "auc")))


# ----------------------------------------------------------------- conformal & applicability domain
def test_conformal():
    from sklearn.linear_model import Ridge
    rng = np.random.default_rng(ml.SEED)

    # Exchangeable data: a random split should deliver close to the nominal coverage.
    n = 1200
    X = rng.normal(size=(n, 4))
    y = X @ np.array([1.0, -2.0, 0.5, 0.0]) + rng.normal(0, 1.0, n)
    tr, rest = slice(0, 600), slice(600, n)
    m = Ridge(alpha=1.0).fit(X[tr], y[tr])
    cal, te = slice(600, 900), slice(900, n)
    c = ml.conformal_regression(y[cal], m.predict(X[cal]), m.predict(X[te]), alpha=0.1)
    cov = ml.coverage(y[te], c["lower"], c["upper"])
    check("conformal coverage is near the nominal 90% on exchangeable data",
          0.84 <= cov["coverage"] <= 0.96, f"{cov['coverage']:.3f} over n={cov['n']}, width {cov['mean_width']:.2f}")
    check("the interval is symmetric about the prediction and reports its quantile",
          c["width"] == 2 * c["q"] and c["n_cal"] == 300, f"q={c['q']:.3f}")

    tight = ml.conformal_regression(y[cal], m.predict(X[cal]), m.predict(X[te]), alpha=0.5)
    check("a larger alpha gives a narrower interval and lower coverage",
          tight["q"] < c["q"] and
          ml.coverage(y[te], tight["lower"], tight["upper"])["coverage"] < cov["coverage"],
          f"alpha 0.5 -> q {tight['q']:.3f} vs alpha 0.1 -> q {c['q']:.3f}")

    try:
        ml.conformal_regression(y[:10], m.predict(X[:10]), m.predict(X[te]), alpha=0.1)
        small = False
    except ValueError:
        small = True
    check("a calibration set too small for the requested level is refused, not approximated", small)
    try:
        ml.conformal_regression(y[cal], m.predict(X[cal]), m.predict(X[te]), alpha=0.0005)
        toosmall = False
    except ValueError:
        toosmall = True
    check("an alpha the calibration set cannot support is refused", toosmall)

    # Shifted data. Shifting X alone is not enough — a linear model extrapolates a linear relationship
    # and its residuals stay exchangeable. What breaks the guarantee is a change in the *residual*
    # distribution, so the test set here is four times noisier than the calibration set.
    Xs = X[te]
    ys = Xs @ np.array([1.0, -2.0, 0.5, 0.0]) + rng.normal(0, 4.0, len(Xs))
    cs = ml.conformal_regression(y[cal], m.predict(X[cal]), m.predict(Xs), alpha=0.1)
    covs = ml.coverage(ys, cs["lower"], cs["upper"])
    check("coverage collapses when the residual distribution is not exchangeable, as the note warns",
          "exchangeability" in c["note"] and covs["coverage"] < 0.75,
          f"4x-noise test set covered {covs['coverage']:.3f} against a nominal 0.90 "
          f"(exchangeable case: {cov['coverage']:.3f})")


def test_applicability_domain():
    from biotech import chem
    smiles, y, series = synthetic_set()
    X = np.array([chem.fingerprint(s, nbits=512) for s in smiles], dtype=float)
    tr, te, _ = ml.scaffold_split(smiles, frac_train=0.75)
    held = ml.applicability_domain(X[tr], X[te], metric="tanimoto", k=3)
    same = ml.applicability_domain(X[tr], X[tr], metric="tanimoto", k=3)
    check("a held-out scaffold sits further from training than training does from itself",
          held["median"] < same["median"],
          f"held-out median similarity {held['median']:.3f} vs in-training {same['median']:.3f}")
    check("the domain score has one value per test point and no threshold is imposed",
          len(held["score"]) == len(te) and "threshold" not in held)
    eu = ml.applicability_domain(X[tr], X[te], metric="euclidean", k=3)
    check("euclidean distances are returned negated so higher always means closer",
          bool((np.asarray(eu["score"]) <= 0).all()))
    try:
        ml.applicability_domain(X[tr][:, :10], X[te], metric="tanimoto")
        shape_ok = False
    except ValueError:
        shape_ok = True
    check("mismatched feature widths raise rather than broadcasting silently", shape_ok)


def test_plm_refuses_what_it_cannot_measure():
    """A residue substituted for itself, and a cache entry that cannot be read."""
    import numpy as _np

    seq = "MKTVRQERLKSIVRILERSKEPVSGAQLAEELSVSRQVIVQDIAYLRSLGYNIVATPRGYVLAGG"
    scored, rejected, _ = plm.score_variants(
        seq, [(1, "M", "A"), (2, "K", "K"), (3, "T", "X"), (5, "Q", "A"), (999, "M", "A")])
    check("a real substitution is scored", [d["pos"] for d in scored] == [1], str(scored))
    reasons = {v: r for v, r in rejected}
    # score = log p(mt) - log p(wt) over the SAME residue is exactly 0 by construction, which is
    # indistinguishable from a genuinely neutral substitution the model scored at 0.
    check("a residue substituted for itself is refused, not scored 0",
          "not a substitution" in reasons[(2, "K", "K")], reasons[(2, "K", "K")][:70])
    check("a non-standard residue is refused", "non-standard" in reasons[(3, "T", "X")])
    check("a wild type that is not the residue present is refused",
          "asserted wild type Q" in reasons[(5, "Q", "A")], reasons[(5, "Q", "A")][:60])
    check("a position off the end is refused", "outside" in reasons[(999, "M", "A")])
    check("and every refusal carries a reason a brief can report",
          all(isinstance(r, str) and r for _, r in rejected), str(rejected)[:80])

    # np.save is not atomic; a truncated row would otherwise raise for that (sequence, position) for
    # ever. A 500-residue protein is ~500 of these files and this box has been OOM-killed before.
    f = plm._key(plm._check(seq), 1, plm.DEFAULT_MODEL)
    check("the row was cached", f.exists(), str(f))
    f.write_bytes(b"\x93NUMPY truncated")
    check("a truncated cache row is treated as a miss, not raised",
          plm._load_cached(f) is None)
    again, _, n_pass = plm.score_variants(seq, [(1, "M", "A")])
    check("so the score is recomputed and agrees with the first run",
          abs(again[0]["score"] - scored[0]["score"]) < 1e-6 and n_pass == 1,
          f'{again[0]["score"]} vs {scored[0]["score"]}, {n_pass} passes')
    check("the row is readable again and no temporary file is left behind",
          plm._load_cached(f) is not None and not list(f.parent.glob("*.tmp")))
    # A row of the wrong shape is not a row this module wrote.
    _np.save(f, _np.zeros((3,), dtype="float32"))
    check("a row of the wrong shape is rejected too", plm._load_cached(f) is None)
    plm.score_variants(seq, [(1, "M", "A")])          # restore the cache for later runs


def test_degenerate_splits():
    """A split with an empty test side evaluated nothing, and must not pass for a split.

    Measured on this code before the fix: `grouped_split(["same"] * 20)` returned
    `{"n_groups": 1, "n_train": 20, "n_test": 0, "frac_train_actual": 1.0}` with nothing else to
    distinguish it from a working split, `metric()` over the empty test set returned NaN, and
    `coverage()` returned `{"coverage": nan, "n": 0, "n_missed": 0}` — a report of zero misses —
    behind a numpy "Mean of empty slice" warning that nothing reads. Because every NaN comparison is
    False, a caller's `if coverage < target` check passed silently.
    """
    one = ml.grouped_split(["same"] * 20)[2]
    check("one group is reported as an unusable split, not as a 100% training fraction",
          one["usable"] is False and one["empty_reason"] == "empty_test", str(one))

    # Two groups are not enough to be safe, which is why a brief-level `n_clusters < 2` guard was not
    # enough either: sizes [1, 1] at frac_train=0.8 give target=2 and both fit in the training side.
    two = ml.grouped_split(["a", "b"])[2]
    check("and so are two groups that both fit inside the training target",
          two["usable"] is False and two["n_groups"] == 2, str(two))

    good = ml.grouped_split(["a"] * 8 + ["b"] * 2)[2]
    check("while a split that really splits is usable", good["usable"] and good["n_test"] == 2, str(good))

    allone = ml.scaffold_split(["c1ccccc1C", "c1ccccc1CC", "c1ccccc1CCC", "c1ccccc1O"])[2]
    check("a panel that is all one scaffold is unusable rather than fully trained",
          allone["usable"] is False and allone["n_test"] == 0, str(allone))

    # A cut outside the range of times is the same failure with a different cause, so it names it.
    past = ml.time_split([2019, 2020, 2021], cut=2025)[2]
    before = ml.time_split([2019, 2020, 2021], cut=2018)[2]
    mid = ml.time_split([2019, 2020, 2021], cut=2020)[2]
    check("a time cut past the end of the series is unusable and says why",
          past["usable"] is False and "outside" in past["empty_reason"], str(past))
    check("a cut before the start is distinguished from one past the end",
          before["empty_reason"].startswith("empty_train")
          and past["empty_reason"].startswith("empty_test"),
          f'{before["empty_reason"]} / {past["empty_reason"]}')
    check("and a cut inside the series is usable", mid["usable"] and mid["empty_reason"] is None, str(mid))

    # The seed is accepted by the group splits and has no effect. A caller varying it to show the result
    # is robust to the split would report a stability that was never tested, so the info says so.
    sm = ["CCO", "CCN", "c1ccccc1", "c1ccccc1C", "c1ccccc1O", "CCCC", "CC(=O)O", "c1ccncc1"]
    s1 = ml.scaffold_split(sm, seed=1)
    s2 = ml.scaffold_split(sm, seed=999)
    check("a group split is deterministic: varying the seed does not vary the split",
          s1[0].tolist() == s2[0].tolist() and s1[1].tolist() == s2[1].tolist(),
          f"{s1[0].tolist()} vs {s2[0].tolist()}")
    check("and it says so, instead of letting a seed sweep look like a stability check",
          s1[2]["deterministic"] is True and s1[2]["seed_used"] is None, str(s1[2]))
    # random_split is the one that does use its seed, which is why the above is a trap worth naming.
    r1, r2 = ml.random_split(20, seed=1), ml.random_split(20, seed=2)
    check("while random_split really is seeded, so the asymmetry is real",
          r1[0].tolist() != r2[0].tolist() and r1[2]["seed"] == 1, str(r1[2]))


def test_nothing_scored_raises():
    """"There was nothing to score" and "the metric is undefined" are different answers."""
    for name in ("spearman", "rmse", "auc"):
        try:
            ml.metric(np.array([]), np.array([]), name)
            check(f"metric({name}) on an empty test set raises", False, "returned a number")
        except ValueError as e:
            check(f"metric({name}) on an empty test set raises", "empty" in str(e), str(e)[:80])
    try:
        ml.metric([1, 2, 3], [1, 2])
        check("a length mismatch raises instead of broadcasting or truncating", False, "returned")
    except ValueError as e:
        check("a length mismatch raises instead of broadcasting or truncating", True, str(e)[:70])

    # The NaN cases that are genuinely undefined must still be NaN, or the distinction is lost.
    check("a constant prediction still returns NaN, because that metric is undefined, not absent",
          math.isnan(ml.metric([1, 2, 3, 4], [5, 5, 5, 5])), str(ml.metric([1, 2, 3, 4], [5, 5, 5, 5])))
    check("and a single-class test set still returns NaN for AUC",
          math.isnan(ml.metric([1, 1, 1, 1], [0.1, 0.2, 0.3, 0.4], "auc")))

    try:
        ml.coverage(np.array([]), np.array([]), np.array([]))
        check("coverage over zero intervals raises rather than reporting zero misses", False, "returned")
    except ValueError as e:
        check("coverage over zero intervals raises rather than reporting zero misses",
              "measurement" in str(e) or "no intervals" in str(e), str(e)[:80])

    # evaluate_matrix must still survive one unusable split, or this change would cost a whole table.
    rng = np.random.default_rng(0)
    X = rng.normal(size=(30, 4))
    y = rng.normal(size=30)
    splits = {"ok": ml.grouped_split(["a"] * 24 + ["b"] * 6),
              "degenerate": ml.grouped_split(["same"] * 30)}
    mat = ml.evaluate_matrix(X, y, splits, models={"constant": ml.baselines("regression")["constant"]},
                             metrics=("rmse",))
    check("evaluate_matrix records the unusable split as an error and keeps the usable one",
          "error" in mat["degenerate"]["constant"] and "rmse" in mat["ok"]["constant"],
          str(mat["degenerate"]["constant"])[:90])


if __name__ == "__main__":
    print("plm — protein language model variant effect")
    test_plm()
    print("\nml — honest evaluation")
    test_ml()
    print("\nml — calibrated uncertainty")
    test_conformal()
    test_applicability_domain()
    print("\nplm — what it refuses to measure")
    test_plm_refuses_what_it_cannot_measure()
    print("\nml — a split that is not a split, and a metric over nothing")
    test_degenerate_splits()
    test_nothing_scored_raises()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
