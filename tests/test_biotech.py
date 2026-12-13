#!/usr/bin/env python
"""Tests for lib/biotech. Run: .venv/bin/python tests/test_biotech.py  (pytest-compatible too).

These use real inputs (real drugs, a real protein, real structures) rather than synthetic ones, because
the failures that matter in this repo are the ones that only appear on real database content.
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

import numpy as np

from biotech import stats

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
BENZNIDAZOLE = "O=C(NCc1ccccc1)Cn1cnc([N+](=O)[O-])n1"
NIFURTIMOX = "CC1CS(=O)(=O)CCN1/N=C/c1ccc([N+](=O)[O-])o1"
QUERCETIN = "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12"   # carries a PAINS catechol
# Cruzipain (T. cruzi), the canonical Chagas drug target.
CRUZIPAIN_ACC = "P25779"
SHORT_SEQ = "MKTVRQERLKSIVRILERSKEPVSGAQLAEELSVSRQVIVQDIAYLRSLGYNIVATPRGYVLAGG"

_checks = []


def check(name):
    def deco(fn):
        _checks.append((name, fn))
        return fn
    return deco


# ---------------------------------------------------------------- stats
@check("wilson_ci brackets the point estimate and stays in range")
def test_wilson():
    r = stats.wilson_ci(50, 1000)
    assert r["ci"][0] < r["estimate"] < r["ci"][1], r
    assert 0 <= r["ci"][0] and r["ci"][1] <= 1
    edge = stats.wilson_ci(0, 30)
    assert edge["ci"][0] == 0.0 and edge["ci"][1] > 0, "zero successes must give a one-sided-looking interval inside [0,1]"
    assert stats.wilson_ci(5, 0)["n"] == 0, "n=0 must not raise"


@check("wilson_ci narrows as n grows")
def test_wilson_width():
    w_small = np.diff(stats.wilson_ci(5, 50)["ci"])[0]
    w_big = np.diff(stats.wilson_ci(500, 5000)["ci"])[0]
    assert w_big < w_small, (w_small, w_big)


@check("bootstrap_ci with cluster= gives WIDER intervals than iid (the behaviour that matters)")
def test_cluster_bootstrap_is_wider():
    # 40 clusters x 25 rows. Between-cluster variance dominates, so ignoring clustering
    # understates uncertainty badly. This is the fake-precision failure the repo keeps hitting.
    rng = np.random.default_rng(0)
    data, cluster = [], []
    for c in range(40):
        centre = rng.normal(0, 3.0)                  # large between-cluster spread
        for _ in range(25):
            data.append(centre + rng.normal(0, 0.2))  # small within-cluster spread
            cluster.append(c)

    def mean(xs):
        return float(np.mean(xs))

    iid = stats.bootstrap_ci(data, mean, n_boot=1500, seed=1)
    clu = stats.bootstrap_ci(data, mean, n_boot=1500, seed=1, cluster=cluster)
    w_iid = iid["ci"][1] - iid["ci"][0]
    w_clu = clu["ci"][1] - clu["ci"][0]
    assert w_clu > w_iid, f"cluster-aware interval must be wider: iid={w_iid:.4f} clustered={w_clu:.4f}"
    assert w_clu > 2 * w_iid, f"with this variance structure it should be much wider: {w_clu/w_iid:.1f}x"
    assert clu["n_clusters"] == 40 and iid["n_clusters"] is None
    assert "cluster" in clu["method"] and "row" in iid["method"]


@check("bootstrap_ci is deterministic under a fixed seed")
def test_bootstrap_deterministic():
    d = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    a = stats.bootstrap_ci(d, lambda x: float(np.mean(x)), n_boot=500, seed=42)
    b = stats.bootstrap_ci(d, lambda x: float(np.mean(x)), n_boot=500, seed=42)
    assert a["ci"] == b["ci"], "replication depends on this"


@check("permutation_test p-value never reports zero and detects a real difference")
def test_permutation():
    rng = np.random.default_rng(3)
    a, b = rng.normal(5, 1, 60), rng.normal(0, 1, 60)
    r = stats.permutation_test(a, b, n_perm=1000, seed=5)
    assert r["p_value"] <= 0.01, r
    assert r["p_value"] >= r["p_floor"] > 0, "p must respect the resolution floor"
    null = stats.permutation_test(rng.normal(0, 1, 50), rng.normal(0, 1, 50), n_perm=1000, seed=5)
    assert null["p_value"] > 0.05, null


@check("theil_sen is robust to an outlier that would swing OLS")
def test_theil_sen():
    x = list(range(10))
    y = [2 * i for i in x]
    clean = stats.theil_sen(x, y)
    # An END outlier is the case that genuinely swings a least-squares fit; a mid-sequence outlier
    # mostly moves the intercept, so it is a weak demonstration.
    y[9] = 500
    dirty = stats.theil_sen(x, y)
    ols = np.polyfit(x, y, 1)[0]
    assert abs(clean - 2.0) < 1e-9
    assert abs(dirty - 2.0) < 1.0, f"Theil-Sen should resist the outlier, got {dirty}"
    assert abs(ols - 2.0) > 10, f"sanity: OLS really is swung by this outlier (got {ols})"
    assert np.isnan(stats.theil_sen([1], [1]))


@check("block_bootstrap_slope returns an interval containing the point slope")
def test_block_bootstrap():
    x = list(range(2015, 2026))
    y = [0.8 + 1.1 * (i - 2015) for i in x]
    r = stats.block_bootstrap_slope(x, y, n_boot=800, seed=7)
    assert abs(r["estimate"] - 1.1) < 1e-6
    assert r["ci"][0] <= r["estimate"] <= r["ci"][1], r
    assert r["n_valid"] > 0


@check("benjamini_hochberg is monotone and rejects fewer than raw alpha")
def test_bh():
    p = [0.001, 0.008, 0.02, 0.04, 0.3, 0.5, 0.9]
    r = stats.benjamini_hochberg(p, alpha=0.05)
    adj = r["adjusted"]
    order = np.argsort(p)
    srt = [adj[i] for i in order]
    assert all(srt[i] <= srt[i + 1] + 1e-12 for i in range(len(srt) - 1)), "adjusted p must be monotone"
    assert all(a >= b - 1e-12 for a, b in zip(adj, p)), "adjusted p must be >= raw p"
    assert r["n_rejected"] <= sum(1 for v in p if v <= 0.05)
    assert stats.benjamini_hochberg([])["n"] == 0


@check("effect sizes behave at the extremes")
def test_effect_sizes():
    assert stats.cohens_h(0.5, 0.5)["estimate"] == 0.0
    assert stats.cohens_h(0.9, 0.1)["magnitude"] == "large"
    assert abs(stats.cliffs_delta([5, 6, 7], [1, 2, 3])["estimate"] - 1.0) < 1e-12
    assert abs(stats.cliffs_delta([1, 2, 3], [1, 2, 3])["estimate"]) < 1e-12
    try:
        stats.cohens_h(1.5, 0.2)
        raise AssertionError("should reject a proportion above 1")
    except ValueError:
        pass


@check("a bad conf is refused, not turned into an interval (every value here was measured before the fix)")
def test_conf_is_validated():
    # Measured on this code before 2026-10-17, k=5 n=20: each of these returned an interval.
    #   conf=1.5  -> ci (0.0, 1.0)   "Wilson score 150% CI"   (norm.ppf(1.25) is NaN; the max/min
    #                                                          clamps swallow it into the full support)
    #   conf=0.0  -> ci (0.25, 0.25) "Wilson score 0% CI"     (a ZERO-WIDTH interval, which the
    #                                                          verifier now fails as critical)
    #   conf=-1.0 -> ci (0.0, 1.0)   "Wilson score -100% CI"
    for bad in (1.5, 1.0, 0.0, -1.0, 95, float("nan")):
        for call in (lambda c: stats.wilson_ci(5, 20, conf=c),
                     lambda c: stats.bootstrap_ci([1, 2, 3, 4, 5], np.mean, n_boot=20, conf=c),
                     lambda c: stats.block_bootstrap_slope([1, 2, 3, 4], [1, 2, 3, 5], n_boot=20, conf=c)):
            try:
                got = call(bad)
            except ValueError as e:
                assert "conf" in str(e), f"the error must name the parameter: {e}"
                continue
            raise AssertionError(f"conf={bad} produced {got.get('ci')} labelled {got.get('method')!r}")
    # A bad conf must be refused even where the function has an early return for degenerate input:
    # wilson_ci(5, 0) returns before computing anything, and used to echo conf=1.5 back untouched.
    try:
        stats.wilson_ci(5, 0, conf=1.5)
        raise AssertionError("n == 0 must not excuse an invalid conf")
    except ValueError:
        pass
    assert stats.wilson_ci(5, 0)["n"] == 0, "and a valid conf at n == 0 must still not raise"


@check("the method string reports the confidence level it was given, without truncating it")
def test_conf_label_does_not_lie():
    # int(conf * 100) truncated: conf=0.999999 was published as "Wilson score 99% CI".
    assert stats.wilson_ci(5, 20)["method"] == "Wilson score 95% CI"
    assert stats.wilson_ci(5, 20, conf=0.99)["method"] == "Wilson score 99% CI"
    # (Not `"99%" not in label`: "99%" is a substring of "99.9999%". Assert the whole string.)
    assert stats.wilson_ci(5, 20, conf=0.999999)["method"] == "Wilson score 99.9999% CI"
    assert stats.wilson_ci(5, 20, conf=0.975)["method"] == "Wilson score 97.5% CI"
    assert "90%" in stats.wilson_ci(5, 20, conf=0.90)["method"]
    assert "99%" in stats.bootstrap_ci([1, 2, 3, 4, 5], np.mean, n_boot=20, conf=0.99)["method"]


@check("zero resamples is refused rather than answered with a confident nothing")
def test_resample_count_is_validated():
    # Before the fix: bootstrap_ci(n_boot=0) returned ci (nan, nan) with the note "no valid bootstrap
    # replicates" — blaming the caller's statistic for a condition the caller created — and
    # permutation_test(n_perm=0) returned p_value 1.0 from no permutations at all.
    for bad in (0, -5):
        for name, call in (("n_boot", lambda nb: stats.bootstrap_ci([1, 2, 3], np.mean, n_boot=nb)),
                           ("n_boot", lambda nb: stats.block_bootstrap_slope([1, 2, 3, 4], [1, 2, 3, 5], n_boot=nb)),
                           ("n_perm", lambda nb: stats.permutation_test([1, 2, 3], [9, 9, 9], n_perm=nb))):
            try:
                got = call(bad)
            except ValueError as e:
                assert name in str(e), f"the error must name the parameter: {e}"
                continue
            raise AssertionError(f"{name}={bad} returned {got}")
    # One resample is a legitimate (if useless) request, so the boundary must stay open.
    assert stats.bootstrap_ci([1, 2, 3], np.mean, n_boot=1)["n_valid"] == 1
    assert stats.permutation_test([1, 2, 3], [9, 9, 9], n_perm=1)["p_floor"] == 0.5


@check("an unrecognised permutation alternative is refused, not silently read as one-sided")
def test_permutation_alternative_is_validated():
    # The dispatch was if/elif/else, so alternative="greter" ran the 'less' branch and returned a
    # p-value for the opposite hypothesis.
    one = stats.permutation_test([5, 6, 7], [1, 2, 3], n_perm=200, alternative="greater")["p_value"]
    other = stats.permutation_test([5, 6, 7], [1, 2, 3], n_perm=200, alternative="less")["p_value"]
    assert one < other, (one, other)
    try:
        stats.permutation_test([5, 6, 7], [1, 2, 3], n_perm=50, alternative="greter")
        raise AssertionError("a misspelled alternative must raise, not pick a tail")
    except ValueError as e:
        assert "alternative" in str(e), e


@check("an FDR of 1.5 is refused instead of rejecting every hypothesis in the scan")
def test_bh_alpha_is_validated():
    # Before the fix: benjamini_hochberg([0.01, 0.9], alpha=1.5) rejected both, labelled
    # "Benjamini-Hochberg FDR at alpha=1.5". A 200-target scan with a mistyped alpha returns 200 hits.
    for bad in (1.5, 1.0, 0.0, -1.0, 5):
        try:
            got = stats.benjamini_hochberg([0.01, 0.9], alpha=bad)
        except ValueError as e:
            assert "alpha" in str(e), e
            continue
        raise AssertionError(f"alpha={bad} rejected {got['n_rejected']} of 2")
    # A p-value that is not a p-value must not be ranked silently either.
    for bad_p in ([0.01, float("nan")], [0.01, 1.4], [-0.2, 0.3]):
        try:
            stats.benjamini_hochberg(bad_p)
            raise AssertionError(f"{bad_p} must raise")
        except ValueError:
            pass
    assert stats.benjamini_hochberg([])["n"] == 0, "an empty scan is still a valid empty answer"


# ---------------------------------------------------------------- chem
@check("chem: standardize canonicalises and reports failures instead of hiding them")
def test_standardize():
    from biotech import chem
    ok = chem.standardize(ASPIRIN)
    assert ok["ok"] and ok["smiles"] == "CC(=O)Oc1ccccc1C(=O)O"
    bad = chem.standardize("this is not a molecule")
    assert bad["ok"] is False and bad["smiles"] is None and bad["reason"]
    assert chem.standardize("")["ok"] is False
    assert chem.standardize(None)["ok"] is False


@check("chem: descriptors match known values for benznidazole")
def test_descriptors():
    from biotech import chem
    d = chem.descriptors(BENZNIDAZOLE)
    assert d["ok"]
    assert 255 < d["mw"] < 268, d["mw"]          # literature MW 260.25
    assert d["aromatic_rings"] == 2, d
    assert 0 <= d["qed"] <= 1
    assert chem.descriptors("junk")["ok"] is False


@check("chem: lipinski and leadlike flags are coherent")
def test_rules():
    from biotech import chem
    assert chem.lipinski_violations(ASPIRIN)["violations"] == 0
    # A deliberately huge, greasy molecule must violate.
    big = "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC(=O)NCCCCCCCCCCCCCCCCCCCC(=O)O"
    assert chem.lipinski_violations(big)["violations"] >= 2
    assert chem.ro3(ASPIRIN)["passes"] is True
    assert isinstance(chem.leadlike(BENZNIDAZOLE)["leadlike"], bool)


@check("chem: similarity is 1 for identity and lower for different scaffolds")
def test_similarity():
    from biotech import chem
    assert abs(chem.similarity(ASPIRIN, ASPIRIN) - 1.0) < 1e-9
    s = chem.similarity(ASPIRIN, BENZNIDAZOLE)
    assert 0 <= s < 0.5, s
    assert chem.similarity("junk", ASPIRIN) is None


@check("chem: scaffolds group, count acyclics separately, and report parse failures")
def test_scaffolds():
    from biotech import chem
    assert chem.scaffold("CC(=O)O") == "", "acyclic molecules have an empty Murcko scaffold"
    assert chem.scaffold("junk") is None
    r = chem.scaffold_clusters([ASPIRIN, BENZNIDAZOLE, NIFURTIMOX, "CC(=O)O", "junk"])
    assert r["n_failed"] == 1 and r["n_acyclic"] == 1 and r["n_clusters"] == 3
    assert r["n_parsed"] == 4


@check("chem: diversity refuses oversized sets rather than silently sampling")
def test_diversity():
    from biotech import chem
    r = chem.diversity([ASPIRIN, BENZNIDAZOLE, NIFURTIMOX])
    assert 0 <= r["mean_distance"] <= 1 and r["n_pairs"] == 3
    try:
        chem.diversity([ASPIRIN] * 10, max_n=5)
        raise AssertionError("should refuse a set larger than max_n")
    except ValueError:
        pass


@check("chem: PAINS flags quercetin's catechol but not aspirin")
def test_pains():
    from biotech import chem
    q = chem.pains_flags(QUERCETIN)
    assert q["ok"] and q["flagged"] and q["n_alerts"] >= 1, q
    a = chem.pains_flags(ASPIRIN)
    assert a["ok"] and a["n_alerts"] == 0, a


@check("chem: activity_cliffs finds a real cliff between close analogues")
def test_cliffs():
    from biotech import chem
    # Two very close analogues with a 3-log potency gap must register as a cliff.
    pairs = [("c1ccccc1C(=O)Nc1ccccc1", 5.0),
             ("c1ccccc1C(=O)Nc1ccc(C)cc1", 8.0),
             (BENZNIDAZOLE, 6.0)]
    r = chem.activity_cliffs(pairs, sim_threshold=0.5, potency_threshold=1.0)
    assert r["n_similar_pairs"] >= 1, r
    assert r["n_cliffs"] >= 1, r
    c = r["cliffs"][0]
    assert c["delta_potency"] >= 1.0 and c["sali"] > 0
    flat = chem.activity_cliffs([("c1ccccc1C(=O)Nc1ccccc1", 5.0), ("c1ccccc1C(=O)Nc1ccc(C)cc1", 5.05)],
                                sim_threshold=0.5, potency_threshold=1.0)
    assert flat["n_cliffs"] == 0, "a flat SAR must produce no cliffs"


@check("chem: an identical-structure pair is reported as a replicate, not swallowed into the cliff rate")
def test_cliffs_identical_pairs():
    from biotech import chem
    # The same acid recorded twice, 1.5 log apart, plus one genuine analogue pair. Before this was
    # separated out, the panel reported cliff_fraction 1.0 from a single duplicated measurement.
    dup = [("c1ccccc1C(=O)O", 7.0), ("c1ccccc1C(=O)O", 5.5), ("c1ccccc1CC(=O)O", 6.9), ("CCCCCCCO", 4.0)]
    r = chem.activity_cliffs(dup, sim_threshold=0.7)
    assert r["n_identical_pairs"] == 1, r["n_identical_pairs"]
    assert r["n_identical_cliffs"] == 1, r["n_identical_cliffs"]
    assert r["n_duplicate_smiles"] == 1, r["n_duplicate_smiles"]
    assert r["n_cliffs_excluding_identical"] == 0, r["n_cliffs_excluding_identical"]
    # The stated definition is unchanged, so a brief cross-checking its own pair loop still agrees.
    assert r["n_cliffs"] == 1 and r["cliff_fraction"] == 1.0, r
    assert "replicate measurement" in r["note"], r["note"]
    assert r["cliffs"][0]["identical_fingerprint"] and r["cliffs"][0]["same_smiles"], r["cliffs"][0]

    # A panel with no duplicates must carry none of that, or the fields are noise.
    clean = [("c1ccccc1C(=O)O", 7.0), ("c1ccccc1CC(=O)O", 5.0), ("c1ccccc1CCC(=O)O", 6.0)]
    c = chem.activity_cliffs(clean, sim_threshold=0.5)
    assert c["n_identical_pairs"] == 0 and c["n_duplicate_smiles"] == 0, c
    assert c["n_cliffs_excluding_identical"] == c["n_cliffs"], c
    assert "replicate" not in c["note"], c["note"]
    assert c["cliff_fraction_excluding_identical"] == c["cliff_fraction"], c

    # No similar pairs at all is a real answer and must say so, because cliff_fraction is then NaN and
    # every NaN comparison is False — a caller's `> threshold` test passes silently.
    none = chem.activity_cliffs([("CCO", 5.0), ("c1ccncc1C(=O)Nc1ccccc1Br", 8.0)], sim_threshold=0.9)
    assert none["empty_reason"] == "no_pairs_above_similarity_threshold", none
    assert none["n_similar_pairs"] == 0 and np.isnan(none["cliff_fraction"]), none
    assert chem.activity_cliffs([("CCO", 5.0)])["empty_reason"] == "too_few_usable_molecules"


@check("chem: matched_pairs recovers the paracetamol/phenacetin transformation")
def test_mmp_ground_truth():
    from biotech import chem
    # Paracetamol and phenacetin are identical but for O-H -> O-Et on the acetamidophenyl core, so a
    # correct implementation must find exactly one pair and name that substitution unprompted.
    r = chem.matched_pairs([("CC(=O)Nc1ccc(O)cc1", 6.0), ("CCOc1ccc(NC(C)=O)cc1", 7.0)], min_examples=1)
    assert r["n_pairs"] == 1, r["n_pairs"]
    p = r["pairs"][0]
    assert p["transform"] == "O[*:1]>>CCO[*:1]", p["transform"]
    assert p["context"] == "CC(=O)Nc1ccc([*:1])cc1", p["context"]
    assert abs(p["delta_potency"] - 1.0) < 1e-9, p
    # Unrelated molecules share no context, so they must yield no pairs at all.
    assert chem.matched_pairs([(ASPIRIN, 5.0), (NIFURTIMOX, 6.0)], min_examples=1)["n_pairs"] == 0


@check("chem: matched_pairs emits each pair once, in a fixed direction, whatever the input order")
def test_mmp_direction_and_order():
    from biotech import chem
    import random
    series = [("CC(=O)Nc1ccc(%s)cc1" % r, p)
              for r, p in [("O", 6.0), ("F", 6.5), ("Cl", 6.9), ("OC", 6.2)]]
    r = chem.matched_pairs(series, min_examples=1)
    # Four molecules on one shared core give C(4,2)=6 pairs, each exactly once: a transformation and
    # its reverse must never both be counted, or every mean effect is diluted toward zero by construction.
    assert r["n_pairs"] == 6, r["n_pairs"]
    assert len({(p["from_smiles"], p["to_smiles"]) for p in r["pairs"]}) == 6
    for p in r["pairs"]:
        assert (p["to_smiles"], p["from_smiles"]) not in \
            {(q["from_smiles"], q["to_smiles"]) for q in r["pairs"]}
        assert abs(p["delta_potency"] - (p["potency_to"] - p["potency_from"])) < 1e-12
    shuffled = list(series)
    random.Random(7).shuffle(shuffled)
    s = chem.matched_pairs(shuffled, min_examples=1)
    assert s["n_pairs"] == r["n_pairs"]
    assert {p["transform"] for p in s["pairs"]} == {p["transform"] for p in r["pairs"]}


@check("chem: matched_pairs exposes the clustering that makes pair counts non-independent")
def test_mmp_clustering():
    from biotech import chem
    series = [("CC(=O)Nc1ccc(%s)cc1" % r, p)
              for r, p in [("O", 6.0), ("F", 6.5), ("Cl", 6.9), ("C", 6.2), ("OC", 6.1)]]
    r = chem.matched_pairs(series, min_examples=1)
    # Five molecules produce ten pairs but they all sit on one core, so there is one cluster, not ten
    # observations. An iid interval over the ten would be fake precision; this is what the cluster
    # label is for, and METHODS.md requires resampling it instead of the rows.
    assert r["n_pairs"] == 10, r["n_pairs"]
    assert r["n_molecules_in_pairs"] == 5
    assert len({p["cluster"] for p in r["pairs"]}) == 1, "the shared core is a single cluster"
    assert all(p["cluster"] == p["context"] for p in r["pairs"])
    # Clustered resampling must widen the interval relative to iid on exactly this data.
    deltas = [p["delta_potency"] for p in r["pairs"]]
    clusters = [p["cluster"] for p in r["pairs"]]
    iid = stats.bootstrap_ci(deltas, np.mean, seed=11)
    clu = stats.bootstrap_ci(deltas, np.mean, cluster=clusters, seed=11)
    # One cluster means a clustered resample reproduces the same rows every time, so the interval
    # collapses to a point and reports n_units: 1. That is the honest answer — these ten pairs carry one
    # core's worth of information — whereas the iid interval over the same numbers looks like a real
    # estimate spanning zero, computed from a sample size that does not exist.
    assert clu["n_units"] == 1 and clu["n_clusters"] == 1, clu
    assert (clu["ci"][1] - clu["ci"][0]) < 1e-9, clu["ci"]
    assert iid["n_units"] == 10 and (iid["ci"][1] - iid["ci"][0]) > 0.05, iid


@check("chem: matched_pairs reports a transformation's contexts and withholds thin ones")
def test_mmp_transform_aggregation():
    from biotech import chem
    # The same four substituents on two different cores, so each transformation recurs across contexts.
    a = [("CC(=O)Nc1ccc(%s)cc1" % r, p) for r, p in [("[H]", 6.0), ("F", 6.5), ("Cl", 6.9)]]
    b = [("O=C(Nc1ccc(%s)cc1)c1ccccc1" % r, p) for r, p in [("[H]", 7.0), ("F", 7.6), ("Cl", 7.8)]]
    r = chem.matched_pairs(a + b, min_examples=2)
    byname = {t["transform"]: t for t in r["transformations"]}
    cl_f = byname.get("Cl[*:1]>>F[*:1]")
    assert cl_f is not None, sorted(byname)
    # Cl->F is -0.4 on one core and -0.2 on the other: mean -0.3 across two distinct contexts.
    assert cl_f["n"] == 2 and cl_f["n_distinct_contexts"] == 2, cl_f
    assert abs(cl_f["mean_delta"] + 0.3) < 1e-9, cl_f["mean_delta"]
    assert cl_f["min_delta"] <= cl_f["mean_delta"] <= cl_f["max_delta"]
    # A transformation seen once is not a trend, and must not be reported at min_examples=2.
    assert all(t["n"] >= 2 for t in r["transformations"])
    assert r["n_transformations_reported"] <= r["n_transformations"]
    # Refusing an oversized set matters because pairs grow quadratically inside a context.
    try:
        chem.matched_pairs([(ASPIRIN, 5.0)] * 3, max_n=2)
        raise AssertionError("matched_pairs must refuse a set above max_n")
    except ValueError as e:
        assert "max_n" in str(e)


# ---------------------------------------------------------------- embed
@check("embed: ESM-2 embeddings are cached, deterministic, and record truncation")
def test_embed():
    from biotech import embed
    near_identical = SHORT_SEQ[:-1] + "A"
    r = embed.embed([SHORT_SEQ, near_identical])
    e = r["embeddings"]
    assert e.shape == (2, 480), e.shape
    assert r["dim"] == 480
    # second call must come entirely from cache and give identical vectors
    r2 = embed.embed([SHORT_SEQ, near_identical])
    assert r2["computed"] == 0 and r2["from_cache"] == 2, r2
    assert np.allclose(e, r2["embeddings"]), "cached embeddings must be bit-comparable for replication"
    long_r = embed.embed(["M" * 1200])
    assert long_r["n_truncated"] == 1, "truncation must be recorded on the compute path"
    assert long_r["truncated"][0]["kept"] == embed.MAX_LEN
    long_again = embed.embed(["M" * 1200])
    assert long_again["n_truncated"] == 1, (
        "truncation must STILL be recorded when the embedding comes from cache, otherwise a re-run "
        "silently drops the warning and replication produces a different provenance record")
    assert embed.embed([])["n"] == 0


@check("embed: similarity ranks a near-identical sequence above an unrelated one")
def test_embed_similarity():
    from biotech import embed
    gfp = "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTF"
    near = SHORT_SEQ[:-1] + "A"
    r = embed.embed([SHORT_SEQ, near, gfp])
    S = embed.similarity_matrix(r["embeddings"])
    assert S[0, 1] > S[0, 2], f"near-identical {S[0,1]:.4f} should beat unrelated {S[0,2]:.4f}"
    assert abs(S[0, 0] - 1.0) < 1e-4
    nn = embed.nearest(r["embeddings"][:1], r["embeddings"], k=2)
    assert nn["indices"][0][0] == 0 and nn["indices"][0][1] == 1


@check("embed: refuses models too large for this machine")
def test_embed_model_guard():
    from biotech import embed
    try:
        embed.embed([SHORT_SEQ], model="esm2_t48_15B_UR50D")
        raise AssertionError("should refuse a 15B model")
    except ValueError as e:
        assert "not allowed" in str(e)


# ---------------------------------------------------------------- struct
@check("struct: AlphaFold pLDDT matches the API's own reported confidence fractions")
def test_plddt_against_api():
    from biotech import struct as st
    p = st.fetch_alphafold(CRUZIPAIN_ACC)
    assert p is not None, "cruzipain must have an AlphaFold model"
    pl = st.plddt(p)
    assert pl["ok"] and pl["looks_like_plddt"]
    assert 80 < pl["mean"] < 95, pl["mean"]
    # The AlphaFold API reports fractionPlddtConfident+VeryHigh = 0.895 and VeryLow = 0.084 for P25779.
    conf = st.confident_fraction(pl, threshold=70)["fraction"]
    dis = st.disorder_fraction_from_plddt(pl, threshold=50)["fraction"]
    assert abs(conf - 0.895) < 0.02, f"confident fraction {conf} should match the API's 0.895"
    assert abs(dis - 0.084) < 0.02, f"disorder proxy {dis} should match the API's 0.084"


@check("struct: missing entries return None rather than caching an error page")
def test_struct_missing():
    from biotech import struct as st
    assert st.fetch_pdb("0000") is None
    assert st.fetch_alphafold("Q0Q0Q0Q0") is None


@check("struct: geometry and secondary structure on a real small protein")
def test_struct_geometry():
    from biotech import struct as st
    p = st.fetch_pdb("1CRN")           # crambin, 46 residues
    assert p is not None
    s = st.load(p)
    rg = st.radius_of_gyration(s)
    assert 8 < rg < 12, f"crambin Rg should be ~9.6 A, got {rg}"
    sse = st.secondary_structure_fractions(s)
    assert sse["ok"]
    total = sse["helix"] + sse["sheet"] + sse["coil"]
    assert abs(total - 1.0) < 1e-6, total


@check("struct: pockets_proxy carries its warning and honours the pLDDT filter")
def test_pockets_proxy():
    from biotech import struct as st
    p = st.fetch_alphafold(CRUZIPAIN_ACC)
    s, pl = st.load(p), st.plddt(p)
    r = st.pockets_proxy(s, pl)
    assert r["ok"]
    assert "WARNING" in r and "does not detect pockets" in r["WARNING"]
    assert r["n_excluded_low_plddt"] > 0, "cruzipain has a low-confidence propeptide region to exclude"
    assert 0 <= r["buried_hydrophobic_fraction"] <= 1
    unfiltered = st.pockets_proxy(s)
    assert unfiltered["n_residues"] > r["n_residues"], "the pLDDT filter must actually drop residues"



@check("struct: pockets finds the real ligand site in two protein-ligand complexes")
def test_pockets_ground_truth():
    """Ground truth: the top cavity of a complex must sit where the bound ligand sits."""
    import numpy as np
    from biotech import struct as st
    # (PDB id, ligand residue name, tolerance in angstrom between pocket and ligand centroid)
    for pdb_id, lig_name, tol in [("1hsg", "MK1", 4.0),      # HIV-1 protease + indinavir
                                  ("1stp", "BTN", 5.0)]:     # streptavidin + biotin
        full = st.load(st.fetch_pdb(pdb_id))
        lig = full[full.res_name == lig_name]
        assert lig.array_length() > 0, f"{pdb_id} has no {lig_name} to validate against"
        want = np.asarray(lig.coord).mean(axis=0)
        res = st.pockets(full, spacing=0.9)
        assert res["ok"] and res["pockets"], f"{pdb_id}: no cavity found"
        top = res["pockets"][0]
        dist = float(np.linalg.norm(np.array(top["centroid"]) - want))
        assert dist <= tol, (f"{pdb_id}: top cavity centre {dist:.2f} A from the bound {lig_name}, "
                             f"tolerance {tol} A (volume {top['volume_a3']} A^3)")
        assert top["n_lining"] >= 8 and all(":" in x for x in top["lining_residues"][:5]), top["n_lining"]


@check("struct: pockets is deterministic and monotone in its burial threshold")
def test_pockets_properties():
    from biotech import struct as st
    full = st.load(st.fetch_pdb("1hsg"))
    a, b = st.pockets(full, spacing=1.0), st.pockets(full, spacing=1.0)
    assert [p["volume_a3"] for p in a["pockets"]] == [p["volume_a3"] for p in b["pockets"]], "not deterministic"
    strict = st.pockets(full, spacing=1.0, min_psp=7)
    assert (sum(p["volume_a3"] for p in strict["pockets"])
            <= sum(p["volume_a3"] for p in a["pockets"])), "min_psp=7 found more volume than min_psp=5"
    assert a["params"]["min_psp"] == 5 and "not a druggable site" in a["caveat"]
    assert st.pockets(full[full.res_id <= 3])["ok"] is False, "too little structure must be refused"


@check("struct: pockets gates a predicted model on pLDDT")
def test_pockets_plddt_gate():
    from biotech import struct as st
    path = st.fetch_alphafold("P68871")
    model, pl = st.load(path), st.plddt(path)
    gated = st.pockets(model, spacing=1.0, plddt_result=pl, plddt_min=70.0)
    assert gated["ok"]
    for q in gated["pockets"]:
        assert q["lining_plddt_mean"] is None or q["lining_plddt_mean"] >= 70.0, q["lining_plddt_mean"]
    assert gated["params"]["plddt_min"] == 70.0


@check("cluster: globins group by identity threshold and unrelated proteins stay apart")
def test_cluster_ground_truth():
    """Ground truth from known human proteins: the haemoglobin subunits are a graded similarity series
    (HBB/HBD ~93%, the beta-like and alpha chains ~42%) and SOD1, TP53 and insulin are unrelated to all
    of them and to each other."""
    from bio.targets import UniProt
    from biotech import cluster as cl
    accs = {"P68871": "HBB", "P02042": "HBD", "P69905": "HBA1", "P02100": "HBE1",
            "P00441": "SOD1", "P04637": "TP53", "P01308": "INS"}
    u = UniProt()
    seqs = [u.entry(a)["sequence"]["value"] for a in accs]
    names = list(accs.values())

    def grouped(th):
        lab, info = cl.cluster_sequences(seqs, threshold=th)
        g = {}
        for n, l in zip(names, lab):
            g.setdefault(int(l), []).append(n)
        return {frozenset(v) for v in g.values()}, info

    g80, i80 = grouped(0.80)
    assert frozenset({"HBB", "HBD"}) in g80, f"HBB and HBD are 93% identical: {g80}"
    assert frozenset({"HBA1"}) in g80, f"HBA1 must not join beta at 80%: {g80}"

    g40, i40 = grouped(0.40)
    globins = frozenset({"HBB", "HBD", "HBA1", "HBE1"})
    assert globins in g40, (f"all four globins must group at 40% identity — this is the case a k-mer "
                            f"prefilter tuned by eye silently missed: {g40}")
    for lone in ("SOD1", "TP53", "INS"):
        assert frozenset({lone}) in g40, f"{lone} is unrelated and must stay a singleton: {g40}"

    assert i40["n_aligned"] + i40["n_skipped"] == i40["n_pairs"]
    assert grouped(0.30)[1]["n_skipped"] == 0, "at a 30% threshold nothing can safely be prefiltered out"
    lab, info = cl.cluster_sequences(seqs, threshold=0.40)
    lab2, _ = cl.cluster_sequences(seqs, threshold=0.40)
    assert list(lab) == list(lab2), "clustering must be deterministic"
    assert "not a protein family" in info["caveat"]
    sizes = cl.cluster_sizes(lab)
    assert sizes["n"] == 7 and sizes["largest"] == 4 and sizes["n_singletons"] == 3, sizes


@check("cluster: the prefilter is derived from the threshold, not guessed")
def test_cluster_prefilter():
    from biotech import cluster as cl
    assert cl.prefilter_for(0.8) > cl.prefilter_for(0.4) > cl.prefilter_for(0.3), "must fall with threshold"
    assert abs(cl.prefilter_for(0.4, k=3) - 0.5 * 0.4 ** 3) < 1e-12
    # containment is length-robust where Jaccard is not: a short fragment of a sequence is contained in
    # it. The long sequence must not repeat, or every k-mer of the fragment recurs and both metrics hit 1.
    import numpy as _np
    _rng = _np.random.default_rng(20261016)
    long_ = "".join(_rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), size=300))
    frag = long_[:40]
    cont = cl.kmer_containment([long_, frag])[0, 1]
    jac = cl.kmer_jaccard([long_, frag])[0, 1]
    assert cont > jac, f"containment {cont:.3f} should exceed Jaccard {jac:.3f} for a fragment"
    lab, info = cl.cluster_sequences([], threshold=0.4)
    assert info["n_clusters"] == 0 and len(lab) == 0, "an empty input must not raise"


@check("pockets: a prediction must not be compared with a whole crystal assembly")
def test_pockets_chain_selection():
    """The trap that manufactures a disagreement out of nothing.

    AlphaFold DB serves a monomer; a PDB entry is routinely a dimer or larger, and the interface between
    two chains is a large cavity that cannot exist in the monomer. Scanning the unrestricted assembly
    therefore compares two different molecules. Ground truth measured 2026-10-17 on haemoglobin beta.
    """
    from biotech import struct as st
    af = st.load(st.fetch_alphafold("P68871"))
    ex = st.load(st.fetch_pdb("1HHO"))          # alpha/beta dimer: chains A and B
    a = st.pockets(af)
    whole = st.pockets(ex)
    beta = st.pockets(ex, chain="B")
    assert a["n_chains_scanned"] == 1, a["chains_scanned"]
    assert whole["n_chains_scanned"] == 2, whole["chains_scanned"]
    assert beta["chains_scanned"] == ["B"], beta["chains_scanned"]
    va = a["pockets"][0]["volume_a3"]
    vw = whole["pockets"][0]["volume_a3"]
    vb = beta["pockets"][0]["volume_a3"]
    # The assembly's top cavity is far larger than the monomer's; the single chain reproduces it.
    assert vw > 1.5 * va, f"assembly top cavity {vw:.1f} should dwarf the monomer's {va:.1f}"
    assert abs(vb - va) / va < 0.15, f"chain B {vb:.1f} should match the AlphaFold monomer {va:.1f}"
    assert whole["n_pockets"] > beta["n_pockets"], (whole["n_pockets"], beta["n_pockets"])


@check("pockets: an absent chain is refused, not silently ignored")
def test_pockets_missing_chain():
    from biotech import struct as st
    ex = st.load(st.fetch_pdb("1HHO"))
    r = st.pockets(ex, chain="Z")
    assert not r["ok"] and "not in structure" in r["reason"], r


def main():
    passed, failed = 0, []
    for name, fn in _checks:
        try:
            fn()
            print(f"  PASS  {name}")
            passed += 1
        except Exception as e:
            print(f"  FAIL  {name}\n          {type(e).__name__}: {e}")
            failed.append(name)
    print(f"\n{passed}/{len(_checks)} passed")
    if failed:
        print("failed: " + ", ".join(failed))
    return 1 if failed else 0


# pytest compatibility: expose each check as a module-level test_ function (already named test_*).
if __name__ == "__main__":
    sys.exit(main())

