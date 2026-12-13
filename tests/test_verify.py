"""Regression tests for the deterministic verifier.

Every case here is either a check doing its job or a false positive that was found in a real brief and
fixed. The false-positive cases are the point of the file: a verifier that blocks correct work gets
switched off, so each fix needs a test that keeps it fixed.

Run: .venv/bin/python tests/test_verify.py   (no network)
"""
import json
import shutil
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))
sys.path.insert(0, str(REPO / "lib"))

import verify as V                                                   # noqa: E402

PASS, FAIL = [], []
TMP = Path(tempfile.mkdtemp(prefix="verify-test-"))
V.BRIEFS = TMP

BASE_RESULT = {
    "slug": "t", "title": "T", "status": "completed", "confidence": 0.5,
    "preregistered": True,
    "key_findings": [{"claim": "share of things", "value": 4.885, "unit": "percent",
                      "ci": "[4.5, 5.2] 95%", "n": 1000, "method": "Wilson"}],
    "sensitivity": [{"name": "alt window", "holds": True, "description": "held"}],
    "related_work": [], "data": {"datasets": [{"name": "X", "version": "1", "url": "https://x"}]},
    "limitations": ["small n"],
}
BASE_MD = """# T
## Question
q
## Why it matters for Latin America
w
## Pre-registered hypothesis
h
## Data
d
## Method
m
## Results
The share is **4.89%**.
## Sensitivity & triangulation
The alternative window holds.
## Limitations
l
## Related work
r
## What would change our mind
c
## Next steps
n
"""
BASE_CODE = "import numpy as np\nSEED = 20261016\n\n\ndef f(seed=SEED):\n    return np.random.default_rng(seed)\n"


def brief(slug, result=None, md=None, code=None, figures=1):
    d = TMP / slug
    (d / "figures").mkdir(parents=True, exist_ok=True)
    r = json.loads(json.dumps(BASE_RESULT)) if result is None else result
    (d / "result.json").write_text(json.dumps(r))
    (d / "brief.md").write_text(BASE_MD if md is None else md)
    (d / "analysis.py").write_text(BASE_CODE if code is None else code)
    for i in range(figures):
        # a non-trivial PNG-ish payload; figure_integrity only checks presence and size
        (d / "figures" / f"fig{i}.png").write_bytes(b"\x89PNG\r\n\x1a\n" + bytes(range(256)) * 40)
    return d


def named(slug, **kw):
    brief(slug, **kw)
    o = V.verify(slug, write=False)
    return {c["name"]: c for c in o["checks"]}, o


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


# ----------------------------------------------- number_provenance false positives
def test_provenance_false_positives():
    c, _ = named("round-2dp")
    check("a prose value that is a correct 2-dp rounding of a stored value traces",
          c["number_provenance"]["passed"],
          c["number_provenance"]["detail"])

    r = json.loads(json.dumps(BASE_RESULT))
    r["key_findings"][0].update({"value": 1670989, "unit": "records", "ci": None})
    md = BASE_MD.replace("The share is **4.89%**.", "We retrieved **1,670,989** records.")
    c, _ = named("comma-groups", result=r, md=md)
    check("a comma-grouped integer is read as one number, not three",
          c["number_provenance"]["passed"], c["number_provenance"]["detail"])

    r = json.loads(json.dumps(BASE_RESULT))
    r["key_findings"][0].update({"value": -1.48, "unit": "percentage points", "ci": "[-2.1, -0.9] 95%"})
    md = BASE_MD.replace("The share is **4.89%**.", "a deficit of **1.48 percentage points**")
    c, _ = named("abs-phrasing", result=r, md=md)
    check("prose stating a magnitude matches a negative stored value",
          c["number_provenance"]["passed"], c["number_provenance"]["detail"])

    md = BASE_MD.replace("The share is **4.89%**.",
                         "The share is **4.89%**. Capsule hash: SHA-256. Taxon key 2498387. "
                         "Stamp 20261016. Significance was assessed at 0.05 with z = 1.96.")
    c, _ = named("labels-and-constants", md=md)
    check("hash names, taxon keys, date stamps and convention constants are not treated as results",
          c["number_provenance"]["passed"], c["number_provenance"]["detail"])

    md = BASE_MD.replace(
        "The share is **4.89%**.",
        "The share is **4.89%**. Reviewed by gpt-5.3-codex-high and claude-sonnet-5-thinking-high; "
        "scored with esm2_t12_35M_UR50D on gnomad_r4 using BLOSUM62.")
    c, _ = named("model-names", md=md)
    check("a number welded into a hyphenated or underscored name is not a result",
          c["number_provenance"]["passed"], c["number_provenance"]["detail"])

    md = BASE_MD.replace("The share is **4.89%**.", "The share is **7.31%**.")
    c, _ = named("fabricated", md=md)
    check("a prose number with no stored counterpart still fails",
          not c["number_provenance"]["passed"], c["number_provenance"]["detail"])

    md = BASE_MD.replace("The share is **4.89%**.", "The share is **4.93%**.")
    c, _ = named("outside-half-unit", md=md)
    check("a value outside half a display unit of the stored value fails",
          not c["number_provenance"]["passed"], c["number_provenance"]["detail"])


# ----------------------------------------------- determinism
def test_determinism():
    c, _ = named("seeded-via-constant")
    check("a seed resolved through a module constant and a default argument counts as seeded",
          c["determinism"]["passed"], c["determinism"]["detail"])

    code = ('import numpy as np\n\n\ndef f():\n    """Bootstrap the estimate."""\n'
            '    return np.mean([1, 2, 3])\n')
    c, _ = named("bootstrap-word-only", code=code)
    check("the word bootstrap in a docstring is not treated as randomness",
          c["determinism"]["passed"], c["determinism"]["detail"])

    code = "import numpy as np\n\n\ndef f():\n    return np.random.default_rng()\n"
    c, _ = named("unseeded", code=code)
    check("an unseeded generator fails", not c["determinism"]["passed"], c["determinism"]["detail"])


# ----------------------------------------------- no_hardcoded_results
def test_hardcoded():
    code = BASE_CODE + "\nHEADLINE = 4.885\n"
    c, _ = named("hardcoded", code=code)
    check("a key-finding value typed as a literal in analysis.py fails",
          not c["no_hardcoded_results"]["passed"], c["no_hardcoded_results"]["detail"])
    c, _ = named("computed")
    check("a computed key-finding value passes", c["no_hardcoded_results"]["passed"])

    # The hole this check had until 2026-10-17: `abs(v) > 1` exempted every proportion, and a
    # proportion is the most common shape of headline finding in this repository.
    import verify as _vf
    from pathlib import Path as _P
    precise = _vf.check_no_hardcoded_results(
        _P("."), {"key_findings": [{"claim": "false-cliff rate", "value": 0.2425}]},
        "rate = 0.2425\nprint(rate)\n")
    check("a proportion typed as a literal now fails, where it used to be exempt",
          not precise["passed"] and precise["n_flagged"] == 1, precise["detail"][:90])

    # And the exemption that remains has to hold, or the check becomes a tax on small denominators:
    # 0.25 is one over four and 0.2 is one over five, both plausible as code constants and as results.
    for v in (0.25, 0.2, 0.75, 0.5, 0.05, 1.96, 2.5):
        g = _vf.check_no_hardcoded_results(
            _P("."), {"key_findings": [{"claim": "x", "value": v}]}, f"t = {v}\n")
        check(f"a round or conventional value ({v}) is still exempt", g["passed"], g["detail"][:70])

    # Integers stay exempt: a year or a count in the source is ordinary code. Measured across this
    # repository, 13 integer findings match a literal in their own analysis.py and all 13 are benign.
    for v in (2008, 5, 64.0):
        g = _vf.check_no_hardcoded_results(
            _P("."), {"key_findings": [{"claim": "x", "value": v}]}, f"YEAR = {v}\n")
        check(f"an integer-valued finding ({v}) is still exempt", g["passed"], g["detail"][:70])

    check("_decimals counts significant places, not float noise",
          (_vf._decimals(0.25), _vf._decimals(0.2425), _vf._decimals(0.1)) == (2, 4, 1),
          str((_vf._decimals(0.25), _vf._decimals(0.2425), _vf._decimals(0.1))))


# ----------------------------------------------- the type is the gate
def test_value_type_is_a_gate():
    """Quoting a number used to remove a finding from every numeric critical gate."""
    import verify as _vf
    from pathlib import Path as _P

    quoted = {"key_findings": [{"claim": "share", "value": "4.89", "n": 10,
                                "ci": "[9.0, 2.0] 95%", "unit": "percent"}],
              "confidence": 0.5}
    # The bypass, demonstrated: these two still cannot see a value they cannot read, which is exactly
    # why value_ranges has to be the one that refuses it.
    check("a string value is invisible to ci_coherence, even with a reversed interval",
          _vf.check_ci_coherence(_P("."), quoted)["passed"])
    check("and invisible to fake_precision", _vf.check_fake_precision(_P("."), quoted)["passed"])
    vr = _vf.check_value_ranges(_P("."), quoted)
    check("so value_ranges refuses a non-numeric value outright",
          not vr["passed"] and "not a number" in vr["detail"], vr["detail"][:80])
    check("and it is critical, so the brief is blocked before any reviewer",
          vr["severity"] == "critical", vr["severity"])

    boolean = {"key_findings": [{"claim": "x", "value": True, "n": 10}], "confidence": 0.5}
    check("a boolean value is refused too, since isinstance(True, int) is True",
          not _vf.check_value_ranges(_P("."), boolean)["passed"])

    # n is what every precision check is measured against, so its absence is a failure, not a skip.
    no_n = {"key_findings": [{"claim": "x", "value": 0.5}], "confidence": 0.5}
    o = _vf.check_value_ranges(_P("."), no_n)
    check("a finding with no n fails, because its precision cannot be checked",
          not o["passed"] and "no n" in o["detail"], o["detail"][:70])

    # n == 0 is sometimes the honest answer and must survive: giant-african-snail-spread reports zero
    # name-matched records for Guatemala and Costa Rica.
    zero = {"key_findings": [{"claim": "records in Guatemala", "value": 0, "n": 0}], "confidence": 0.5}
    check("n == 0 still passes, because zero records is a real measurement",
          _vf.check_value_ranges(_P("."), zero)["passed"])

    good = {"key_findings": [{"claim": "x", "value": 4.89, "n": 10, "unit": "percent"}], "confidence": 0.5}
    check("and an ordinary numeric finding is untouched",
          _vf.check_value_ranges(_P("."), good)["passed"])


def test_validator_refuses_the_same_shapes():
    """The worker's own validator must refuse what the verifier refuses, or the worker learns too late."""
    import json as _json, tempfile as _tf
    from pathlib import Path as _P
    sys.path.insert(0, str(REPO / "lib"))
    from latam.brief import validate_result

    base = {"slug": "x", "question": "q", "status": "completed",
            "key_findings": [{"claim": "c", "value": 0.5, "n": 10}],
            "data": {"sources": [{"name": "n", "query": "q", "n_records": 1, "retrieved_at": "t"}]},
            "sensitivity": [{"name": "s", "holds": True}], "limitations": ["a", "b"],
            "confidence": 0.5, "figures": [], "countries": ["BR"]}

    def run(**over):
        r = dict(base); r.update(over)
        d = _P(_tf.mkdtemp())
        (d / "result.json").write_text(_json.dumps(r))
        return validate_result(d / "result.json")

    check("the validator accepts a well-formed v1 result", run() == [], str(run()))
    check("a quoted value is refused at the point the worker writes it",
          any("must be a number" in e for e in run(key_findings=[{"claim": "c", "value": "0.5", "n": 10}])),
          str(run(key_findings=[{"claim": "c", "value": "0.5", "n": 10}])))
    check("a missing n is refused",
          any("non-negative integer" in e for e in run(key_findings=[{"claim": "c", "value": 0.5}])))
    check("a negative n is refused",
          any("non-negative integer" in e for e in run(key_findings=[{"claim": "c", "value": 0.5, "n": -3}])))
    check("n == 0 is accepted", run(key_findings=[{"claim": "c", "value": 0, "n": 0}]) == [],
          str(run(key_findings=[{"claim": "c", "value": 0, "n": 0}])))
    check("confidence given as True is refused, since isinstance(True, int) is True",
          any("confidence" in e for e in run(confidence=True)), str(run(confidence=True)))
    check("countries that are not strings are refused",
          any("countries" in e for e in run(countries=[1, 2])), str(run(countries=[1, 2])))
    # A code something can be done with. One brief published ['all'], and the dashboard counted it as
    # a 27th country alongside the 26 real ISO2 codes -- a count of countries that was not one.
    check("a country value that is not an ISO2 code of the region is refused",
          any("not ISO2 codes" in e for e in run(countries=["all"])), str(run(countries=["all"])))
    check("and so is a country NAME, with the code suggested",
          any("did you mean" in e for e in run(countries=["Brazil"])), str(run(countries=["Brazil"])))
    check("the documented sentinel for a brief with no country scope is accepted",
          run(countries=["all LATAM"]) == [], str(run(countries=["all LATAM"])))
    check("and real codes are accepted", run(countries=["BR", "CO", "MX"]) == [],
          str(run(countries=["BR", "CO", "MX"])))


# ----------------------------------------------- ci_coherence
def test_ci():
    r = json.loads(json.dumps(BASE_RESULT))
    r["key_findings"][0]["ci"] = "[5.5, 6.0] 95%"
    c, _ = named("ci-excludes", result=r)
    check("an interval that does not contain its own estimate fails",
          not c["ci_coherence"]["passed"], c["ci_coherence"]["detail"])
    r["key_findings"][0]["ci"] = "[5.2, 4.5] 95%"
    c, _ = named("ci-reversed", result=r)
    check("a reversed interval fails", not c["ci_coherence"]["passed"], c["ci_coherence"]["detail"])


# ----------------------------------------------- sensitivity_language
def test_sensitivity_language():
    r = json.loads(json.dumps(BASE_RESULT))
    r["sensitivity"] = [{"name": "alt window", "holds": False, "description": "did not hold"}]
    md = BASE_MD.replace("The alternative window holds.",
                         "The alternative window confirms the finding and the result holds.")
    c, _ = named("sens-affirmative", result=r, md=md)
    check("a failed sensitivity analysis described affirmatively fails",
          not c["sensitivity_language"]["passed"], c["sensitivity_language"]["detail"])
    md2 = BASE_MD.replace("The alternative window holds.",
                          "The alternative window does not hold: the direction reverses.")
    c, _ = named("sens-honest", result=r, md=md2)
    check("the same failure described honestly passes",
          c["sensitivity_language"]["passed"], c["sensitivity_language"]["detail"])


# ----------------------------------------------- predictive_rigour (METHODS.md 3b)
AUC_RESULT = {**json.loads(json.dumps(BASE_RESULT)),
              "key_findings": [{"claim": "discrimination of the label", "value": 0.86, "unit": "AUC",
                                "ci": "[0.75, 0.95] 95%", "n": 200, "method": "ROC"}]}


def test_predictive_rigour():
    c, _ = named("no-prediction")
    check("a brief with no predictive claim is not held to section 3b",
          c["predictive_rigour"]["passed"], c["predictive_rigour"]["detail"])

    code = (BASE_CODE + "\nfrom sklearn.metrics import roc_auc_score\n\n\n"
            "def auc(y, s):\n    return roc_auc_score(y, s)\n")
    r = json.loads(json.dumps(AUC_RESULT))
    r["key_findings"].append({"claim": "difference in AUC between the two scores on the same pair set",
                              "value": -0.048, "unit": "AUC difference", "ci": "[-0.147, 0.004] 95%",
                              "n": 39, "method": "bootstrap over proteins"})
    md = BASE_MD.replace("The share is **4.89%**.",
                         "Embedding similarity does not beat sequence identity: the AUC difference is "
                         "**-0.048** (95% CI -0.147 to 0.004), **0.86** for the primary score.")
    c, _ = named("metrics-import-no-fit", result=r, md=md, code=code)
    check("importing sklearn.metrics for an AUC is not treated as fitting a model",
          c["predictive_rigour"]["passed"], c["predictive_rigour"]["detail"])

    code = (BASE_CODE + "\nfrom sklearn.linear_model import LogisticRegression\n\n\n"
            "def fit(X, y):\n    m = LogisticRegression()\n    m.fit(X, y)\n    return m\n")
    md = BASE_MD.replace("The share is **4.89%**.",
                         "The model reaches **0.86** AUC on a held-out 30%.")
    c, _ = named("fit-random-split", result=AUC_RESULT, md=md, code=code)
    check("a fitted model evaluated on a row-wise random hold-out is flagged",
          not c["predictive_rigour"]["passed"], c["predictive_rigour"]["detail"])

    code2 = code + ("\nfrom biotech import ml\n\n\ndef split(s):\n"
                    "    return ml.scaffold_split(s)\n\n\nBASE = ml.baselines('classification')\n")
    c, _ = named("fit-scaffold-split", result=AUC_RESULT, md=md, code=code2)
    check("the same model with a scaffold split and a baseline passes",
          c["predictive_rigour"]["passed"], c["predictive_rigour"]["detail"])

    md3 = BASE_MD.replace("The share is **4.89%**.",
                          "Gradient boosting **outperforms** ridge, reaching **0.86** AUC.")
    c, _ = named("superiority-no-delta", result=AUC_RESULT, md=md3, code=code2)
    check("a superiority claim with no interval on the difference is flagged",
          not c["predictive_rigour"]["passed"], c["predictive_rigour"]["detail"])

    md4 = md3 + ("\nThe comparison across splits is **unpaired**: the two test sets differ.\n")
    c, _ = named("superiority-unpaired-disclosed", result=AUC_RESULT, md=md4, code=code2)
    check("the same claim passes once the comparison is disclosed as unpaired",
          c["predictive_rigour"]["passed"], c["predictive_rigour"]["detail"])


# ----------------------------------------------- sensitivity_majority
def _sens(n_fail, n_total):
    return ([{"name": f"s{i}", "holds": False, "result": "did not hold"} for i in range(n_fail)]
            + [{"name": f"s{i}", "holds": True, "result": "held"} for i in range(n_total - n_fail)])


def test_sensitivity_majority():
    base = json.loads(json.dumps(BASE_RESULT))
    base["sensitivity"] = _sens(2, 6)
    c, _ = named("sens-minority", result=base)
    check("a minority of failed sensitivity analyses is not flagged",
          c["sensitivity_majority"]["passed"], c["sensitivity_majority"]["detail"])

    bad = json.loads(json.dumps(BASE_RESULT))
    bad["sensitivity"] = _sens(5, 6)
    bad["confidence"] = 0.8
    md = BASE_MD.replace("The alternative window holds.", "Four of six checks are reported below.")
    c, _ = named("sens-majority-unacknowledged", result=bad, md=md)
    check("a majority of failures with a confident completed status is flagged",
          not c["sensitivity_majority"]["passed"], c["sensitivity_majority"]["detail"])

    for label, mutate in (
            ("status inconclusive", lambda r, m: (dict(r, status="inconclusive"), m)),
            ("confidence at or below 0.5", lambda r, m: (dict(r, confidence=0.4), m)),
            ("a limitation saying it is not robust",
             lambda r, m: (dict(r, limitations=["the headline is not robust: most checks did not hold"]), m)),
            ("the sensitivity section saying the checks did not hold",
             lambda r, m: (r, m.replace("Four of six checks are reported below.",
                                        "Most of these did not hold; the estimate is fragile.")))):
        r2, m2 = mutate(json.loads(json.dumps(bad)), md)
        c, _ = named("sens-ack-" + label.split()[0], result=r2, md=m2)
        check(f"acknowledging it with {label} clears the flag",
              c["sensitivity_majority"]["passed"], c["sensitivity_majority"]["detail"])

    few = json.loads(json.dumps(BASE_RESULT))
    few["sensitivity"] = _sens(2, 2)
    c, _ = named("sens-too-few", result=few)
    check("fewer than three checks is too few to call a majority",
          c["sensitivity_majority"]["passed"], c["sensitivity_majority"]["detail"])


# ----------------------------------------------- the docs must match the code
# ----------------------------------------------- result_freshness
def test_result_freshness():
    """A result older than the code that made it must block before the reviews are bought.

    This check had no test, which is how it sat at `major` — passing the verification and letting
    cycle.judge() spend two reviews on numbers no code on disk reproduces, which is precisely what its
    own docstring says it exists to prevent. citizen-science-share stored 19 findings against an
    analysis.py that computes 10.
    """
    import os

    c, _ = named("fresh-ok")
    check("a result newer than its analysis passes freshness", c["result_freshness"]["passed"],
          c["result_freshness"]["detail"])

    d = brief("fresh-stale")
    res_mtime = (d / "result.json").stat().st_mtime
    os.utime(d / "analysis.py", (res_mtime + 3600, res_mtime + 3600))   # edited an hour later
    o = V.verify("fresh-stale", write=False)
    c = {cc["name"]: cc for cc in o["checks"]}
    check("an analysis.py edited after the result fails freshness",
          not c["result_freshness"]["passed"], c["result_freshness"]["detail"])
    check("and it is critical, so the verification fails and no review is bought",
          c["result_freshness"]["severity"] == "critical" and not o["passed"],
          f"severity={c['result_freshness']['severity']} passed={o['passed']}")

    # The grace window is the false-positive guard: a worker touching the script seconds after the run
    # that wrote the result is the ordinary case, not a stale brief.
    d = brief("fresh-grace")
    res_mtime = (d / "result.json").stat().st_mtime
    os.utime(d / "analysis.py", (res_mtime + 60, res_mtime + 60))
    c = {cc["name"]: cc for cc in V.verify("fresh-grace", write=False)["checks"]}
    check("a touch inside the 120s grace window does not fail freshness",
          c["result_freshness"]["passed"], c["result_freshness"]["detail"])


def test_freshness_by_hash():
    """The exact arm: the capsule hashes analysis.py at stamping time, so the check needs no window.

    `git_commit` alone was never code identity in this repository — the worker writes analysis.py, runs
    it, and the orchestrator commits afterwards, so at stamping time the tree is dirty and the recorded
    commit predates the script. `capsule()` now records analysis_sha256 (and git_dirty), and freshness
    compares that hash with the file on disk: no grace window, and not defeatable by touching the file.
    """
    import hashlib
    import os

    d = brief("fresh-hash-ok")
    h = hashlib.sha256((d / "analysis.py").read_bytes()).hexdigest()
    r = json.loads((d / "result.json").read_text())
    r.setdefault("capsule", {})["analysis_sha256"] = h
    (d / "result.json").write_text(json.dumps(r))
    # Backdate the result so the modification-time arm would FAIL: the hash arm has to be the one
    # answering, or this test proves nothing about which arm ran.
    a_mtime = (d / "analysis.py").stat().st_mtime
    os.utime(d / "result.json", (a_mtime - 7200, a_mtime - 7200))
    c = {cc["name"]: cc for cc in V.verify("fresh-hash-ok", write=False)["checks"]}
    check("a script matching the capsule's hash passes, even two hours 'older' by mtime",
          c["result_freshness"]["passed"], c["result_freshness"]["detail"][:80])
    check("and the detail says the hash was what answered",
          "hashes to the script" in c["result_freshness"]["detail"], c["result_freshness"]["detail"][:70])

    d = brief("fresh-hash-bad")
    h = hashlib.sha256((d / "analysis.py").read_bytes()).hexdigest()
    r = json.loads((d / "result.json").read_text())
    r.setdefault("capsule", {})["analysis_sha256"] = h
    (d / "result.json").write_text(json.dumps(r))
    (d / "analysis.py").write_text(BASE_CODE + "\n# one more line\n")
    # And make the mtimes look innocent, so only the hash can detect the edit.
    res_mtime = (d / "result.json").stat().st_mtime
    os.utime(d / "analysis.py", (res_mtime - 3600, res_mtime - 3600))
    o = V.verify("fresh-hash-bad", write=False)
    c = {cc["name"]: cc for cc in o["checks"]}
    check("an edited script fails on the hash even when its mtime looks older than the result",
          not c["result_freshness"]["passed"], c["result_freshness"]["detail"][:90])
    check("and it is still critical, so no review is bought",
          c["result_freshness"]["severity"] == "critical" and not o["passed"],
          f'{c["result_freshness"]["severity"]} passed={o["passed"]}')


def test_capsule_records_what_is_true_at_stamping_time():
    import sys as _sys
    _sys.path.insert(0, str(REPO / "lib"))
    from latam.capsule import capsule

    d = brief("capsule-probe")
    (d / "prereg.json").write_text(json.dumps({"hypothesis": "h"}))
    cap = capsule(prereg_path=d / "prereg.json")
    import hashlib
    check("the capsule hashes the analysis.py beside the pre-registration",
          cap["analysis_sha256"] == hashlib.sha256((d / "analysis.py").read_bytes()).hexdigest(),
          str(cap["analysis_sha256"])[:16])
    check("and records whether the working tree was dirty, so git_commit cannot read as code identity",
          isinstance(cap["git_dirty"], (bool, type(None))), repr(cap["git_dirty"]))
    check("and still carries the pre-registration hash the prereg_fidelity check compares",
          cap["prereg_sha256"] == hashlib.sha256((d / "prereg.json").read_bytes()).hexdigest())
    check("a capsule with no prereg path has no analysis hash to claim",
          capsule()["analysis_sha256"] is None)


def test_fake_precision():
    """Understated uncertainty must block before the reviews are bought, like staleness.

    This is the same defect result_freshness had: registered `major`, so it never withheld `passed`,
    so a brief that misstates its own uncertainty still bought two reviewers — and of all the defects
    here this is the least reviewable, because a reader sees a number and an interval with no way to
    recompute either. Measured across 28 briefs holding a result.json, the check fires exactly once,
    on `[0.000000, 0.000000] 95%` for a precision-at-10 of 0, so promoting it demoted nothing.
    """
    def one(**kf):
        r = json.loads(json.dumps(BASE_RESULT))
        r["key_findings"] = [{"claim": "c", "method": "m", **kf}]
        return V.check_fake_precision(TMP, r)

    # An interval of zero width is not an interval, whatever the point estimate. This is the arm that
    # fires in practice, and it is a structural error rather than a precision judgement: a bootstrap
    # that returns the same value on every resample is the wrong tool for the statistic, not evidence
    # of certainty. The honest form is a one-sided bound.
    o = one(value=0.0, unit="proportion", n=962, ci="[0.000000, 0.000000] 95%")
    check("a 95% interval of zero width fails", not o["passed"], str(o.get("detail")))
    check("and it is critical", o["severity"] == "critical", o["severity"])
    check("a zero-width interval fails even at a boundary value, where the honest bound is one-sided",
          not one(value=1.0, unit="proportion", n=500, ci="[1.0, 1.0] 95%")["passed"])

    # The binomial arm, with its 2x margin. Clustering only ever widens an interval beyond the iid
    # minimum, so nothing correctly computed can come in under half of it: an interval this narrow
    # means an inflated n or a broken interval.
    check("an interval under half the binomial minimum fails",
          not one(value=50.0, unit="percent", n=100, ci="[49.9, 50.1] 95%")["passed"])
    check("an honest Wilson interval at the same n passes",
          one(value=50.0, unit="percent", n=100, ci="[40.4, 59.6] 95%")["passed"])
    check("a wide interval never fails for being wide",
          one(value=50.0, unit="percent", n=1000, ci="[10.0, 90.0] 95%")["passed"])

    # False-positive guards. The check must stay silent wherever it cannot reason, rather than
    # blocking a brief on a unit it does not understand.
    check("a percentage-point difference is not a proportion and is left alone",
          one(value=2.0, unit="percentage points", n=50, ci="[1.99, 2.01] 95%")["passed"])
    check("a finding with no interval is left alone",
          one(value=5.0, unit="count", n=100, ci=None)["passed"])
    check("a finding with n=1 is left alone, having no binomial minimum to compare against",
          one(value=50.0, unit="percent", n=1, ci="[49.9, 50.1] 95%")["passed"])

    # And end to end: critical means the verification fails, so cycle.judge() skips both reviewers.
    r = json.loads(json.dumps(BASE_RESULT))
    r["key_findings"] = [{"claim": "precision at 10", "value": 0.0, "unit": "proportion",
                          "n": 962, "ci": "[0.0, 0.0] 95%", "method": "bootstrap"}]
    brief("fakeprec-blocks", result=r)
    o = V.verify("fakeprec-blocks", write=False)
    c = {cc["name"]: cc for cc in o["checks"]}
    check("a zero-width interval fails the whole verification, so no review is bought",
          not c["fake_precision"]["passed"] and not o["passed"],
          f"check={c['fake_precision']['passed']} overall={o['passed']}")


def test_docs_match_checks():
    """Every check in the registry must be named in docs/SELF_IMPROVEMENT.md.

    The doc is what a reviewer or a future maintainer reads to know what is enforced. A check that exists
    but is undocumented is invisible, and a documented check that no longer exists is a lie; this test
    catches the first and `CHECKS` membership catches the second.
    """
    doc = (REPO / "docs" / "SELF_IMPROVEMENT.md").read_text()
    missing = [n for n, _ in V.CHECKS if n not in doc]
    check("every verifier check is documented in docs/SELF_IMPROVEMENT.md", not missing,
          f"{len(V.CHECKS)} checks; undocumented: {missing}")
    named = [n for n, _ in V.CHECKS]
    check("no two checks share a name", len(set(named)) == len(named), str(len(named)))
    # The doc groups the checks by severity, so every severity the registry produces must appear there.
    c, _ = named_run()
    severities = {res["severity"] for res in c.values()}
    check("every severity the registry emits is a heading in the doc",
          all(sv in doc.lower() for sv in severities), str(sorted(severities)))


def named_run():
    """One clean verification, used by the docs test to see which severities the registry emits."""
    return named("docs-probe")


# ----------------------------------------------- aggregation
def test_aggregation():
    r = json.loads(json.dumps(BASE_RESULT))
    r["key_findings"][0]["ci"] = "[5.5, 6.0] 95%"          # a critical failure
    c, o = named("agg-critical", result=r)
    check("a critical failure makes the whole verification fail", not o["passed"],
          f"n_critical_failed={o['n_critical_failed']}")
    c, o = named("agg-major-only", result=AUC_RESULT,
                 md=BASE_MD.replace("The share is **4.89%**.", "AUC was **0.86** on a held-out 30%."),
                 code=BASE_CODE + "\nfrom sklearn.svm import SVC\n\n\ndef f(X, y):\n    SVC().fit(X, y)\n")
    check("a major-only failure does not fail the verification",
          o["passed"] and o["n_major_failed"] >= 1,
          f"passed={o['passed']} n_major_failed={o['n_major_failed']}")


# ----------------------------------------------- citations: related_work[].authors
_REC_DOI = "10.1093/nar/gkad1004"
_REC = {"title": "The ChEMBL Database in 2023", "authorships": [
    {"author": {"display_name": "Barbara Zdrazil"}}, {"author": {"display_name": "Eloy Félix"}},
    {"author": {"display_name": "Kenneth López‐Pérez"}}]}


def _rw(authors="__omit__", doi=_REC_DOI):
    it = {"doi": doi, "title": "The ChEMBL Database in 2023"}
    if authors != "__omit__":
        it["authors"] = authors
    return [it]


def _cit(rw, record=True):
    """check_citations with OpenAlex stubbed, so the test needs no network. `record` is True for _REC,
    False for no record, or a list of authorships to serve instead."""
    saved = V.verify_citations, V.work_by_doi
    V.verify_citations = lambda items: {
        "n": len(items), "n_verified": len(items), "unverified": [], "unchecked": [],
        "verified": [{"doi": V.norm_doi(i["doi"]), "title": _REC["title"], "year": 2023} for i in items]}
    rec = _REC if record is True else dict(_REC, authorships=record) if record else None
    V.work_by_doi = lambda doi: rec
    try:
        return V.check_citations(None, {"status": "completed", "related_work": rw})
    finally:
        V.verify_citations, V.work_by_doi = saved


def test_citation_authors():
    c = _cit(_rw("Barbara Zdrazil, Eloy Félix"))
    check("a comma-joined authors string fails citations at major", not c["passed"]
          and c["severity"] == "major", c["detail"])
    c = _cit(_rw(["Barbara Zdrazil", "Eloy Félix"]))
    check("a list of full names that matches the record passes", c["passed"], c["detail"])
    c = _cit(_rw())
    check("an omitted authors field passes", c["passed"], c["detail"])
    c = _cit(_rw(None))
    check("an explicit null authors field is an omission and passes", c["passed"], c["detail"])
    c = _cit(_rw(["Barbara Zdrazil", "Eloy Fé"]))
    check("a surname cut short against the OpenAlex record fails", not c["passed"]
          and "truncated" in c["detail"] + str(c["flagged"]), str(c["flagged"]))
    c = _cit(_rw(["Barbara Zdrazil", "Eloy Fé"]), record=False)
    check("without a record, a plausible name is not called truncated", c["passed"], c["detail"])
    c = _cit(_rw(["Barbara Zdrazil", "Fé"]), record=False)
    check("without a record, a lone token under three letters fails", not c["passed"], str(c["flagged"]))
    c = _cit(_rw(["Barbara Zdrazil", ""]))
    check("an empty name string fails", not c["passed"], str(c["flagged"]))
    c = _cit(_rw(["Marcelo S. Silva"]))
    check("a name the record does not carry fails", not c["passed"], str(c["flagged"]))
    # False positives found on real briefs: OpenAlex's U+2010 hyphen and accents must not make a correct
    # name read as truncated (scaffold-split-ai-premium), and a subset of a long list is not truncation.
    c = _cit(_rw(["López-Pérez K", "Eloy Felix"]))
    check("a U+2010 hyphen or a dropped accent in the record is not a truncation", c["passed"],
          str(c["flagged"]))
    c = _cit(_rw(["Zdrazil B", "López-Pérez KE."]))
    check("surname-first names ending in capital initials are not truncations", c["passed"],
          str(c["flagged"]))
    c = _cit(_rw(["Barbara Zdrazil", "Eloy Félix", "et al."]))
    check("an 'et al.' tail is not an author mismatch", c["passed"], str(c["flagged"]))

    # display_name is OpenAlex's profile name, not the name as printed; AGENTS.md says cite as printed.
    # Reading only display_name flagged 22 of 12,116 cached raw names (another script, a married name,
    # a misattributed profile, and 'tuomi' read as a cut 'tuomilehto' of a co-author).
    au = [{"author": {"display_name": "Ιωάννα Ντάλλα"}, "raw_author_name": "Ioanna Ntalla"},
          {"author": {"display_name": "Maria Smith"}, "raw_author_name": "M. Jones"},
          {"author": {"display_name": "Rick Twee-Hee Ong"}, "raw_author_name": "Jirong Long"},
          {"author": {"display_name": "Tiinamaija Tuomi"}, "raw_author_name": "Tiinamaija Tuomi"},
          {"author": {"display_name": "Jaakko Tuomilehto"}, "raw_author_name": "J. Tuomilehto"}]
    c = _cit(_rw(["Ioanna Ntalla", "M. Jones", "Jirong Long", "Tiinamaija Tuomi"]), record=au)
    check("a name as printed (raw_author_name) passes where display_name differs", c["passed"],
          str(c["flagged"]))
    c = _cit(_rw(["Ιωάννα Ντάλλα", "Maria Smith"]), record=au)
    check("the display_name still passes", c["passed"], str(c["flagged"]))
    c = _cit(_rw(["Ioanna Ntalla", "Jirong Lo"]), record=au)
    check("a cut surname still fails when display and raw names differ", not c["passed"]
          and "truncated" in str(c["flagged"]), str(c["flagged"]))
    # Letters NFKD leaves whole, which the ASCII fold used to delete ('Weiß' -> 'wei', a cut 'weiss').
    for brief, recname in (("Anna Weiß", "Anna Weiss"), ("A. Strauß", "Andreas Strauss"),
                           ("A. Ødegård", "Anna Odegard"), ("T. Đặng", "Thanh Dang"),
                           ("Jürgen Müller", "Juergen Mueller"), ("Michał Nowak", "Michal Nowak")):
        c = _cit(_rw([brief]), record=[{"author": {"display_name": recname}}])
        check(f"{brief!r} matches the record's {recname!r}", c["passed"], str(c["flagged"]))
    c = _cit(_rw(["Anna Wei"]), record=[{"author": {"display_name": "Anna Weiß"}}])
    check("a surname cut short is still caught against a record with ß", not c["passed"], str(c["flagged"]))
    # The lone-short-token rule counts letters of a romanised name; with a record, the record decides.
    c = _cit(_rw(["王伟"]), record=[{"author": {"display_name": "Wei Wang"}, "raw_author_name": "王伟"}])
    check("a two-character CJK name the record carries passes", c["passed"], str(c["flagged"]))
    c = _cit(_rw(["王伟"]), record=False)
    check("without a record, a CJK name is not called truncated", c["passed"], str(c["flagged"]))
    c = _cit(_rw(["Ng"]), record=[{"author": {"display_name": "Ng"}}])
    check("a mononym the record carries exactly passes", c["passed"], str(c["flagged"]))
    c = _cit(_rw(["Barbara Zdrazil", "Fé"]))
    check("with a record, a lone cut token still fails", not c["passed"], str(c["flagged"]))
    c = _cit(_rw([]))
    check("an empty authors list is an omission and passes", c["passed"], str(c["flagged"]))
    c = _cit(_rw(["Barbara Zdrazil"]), record=[{"author": {}}])
    check("a record with no named authorship is no record, not a mismatch", c["passed"], str(c["flagged"]))
    c = _cit(_rw(["Barbara Zdrazil", None]))
    check("a None author still fails the type rule", not c["passed"], str(c["flagged"]))
    c = _cit(_rw(["The UniProt Consortium"]))
    check("an organisation byline the record does not list fails (brief/record mismatch)", not c["passed"],
          str(c["flagged"]))
    # The surname decides a match, not any shared token (round-2 finding): an initial, a particle or a
    # given name shared with a stranger let a wrong author pass (cruzi-falciparum-target-assignment).
    for brief, recname in (("Elizabeth A. Winzeler", "Anang A. Shelat"), ("Pedro de Souza", "María de la Cruz"),
                           ("Wesley C. Van Voorhis", "Herman van Vlijmen"), ("Maria Soeiro", "Maria Silva")):
        c = _cit(_rw([brief]), record=[{"author": {"display_name": recname}}])
        check(f"{brief!r} does not match the record's {recname!r}", not c["passed"], str(c["flagged"]))
    for brief, recname in (("Smith, Chris", "Christopher J. Smith"), ("Müller Ch.", "Christoph Müller"),
                           ("de Souza P", "Pedro de Souza"), ("John Smith Jr.", "John Smith")):
        c = _cit(_rw([brief]), record=[{"author": {"display_name": recname}}])
        check(f"surname-first or abbreviated {brief!r} matches {recname!r}", c["passed"], str(c["flagged"]))
    au = [{"author": {"display_name": "王伟"}, "raw_author_name": "王伟"}, {"author": {"display_name": "Li Zhang"}}]
    c = _cit(_rw(["Wei Wang", "Li Zhang"]), record=au)
    check("a romanised name is unverifiable, not wrong, when its record name is CJK-only", c["passed"],
          str(c["flagged"]))
    c = _cit(_rw(["Wei Wang", "Hans Gruber", "Li Zhang"]), record=au)
    check("more unmatched names than CJK-only authorships still fail", not c["passed"], str(c["flagged"]))
    from latam.openalex import summarize
    s = summarize({"authorships": [{"author": {"display_name": "A B"}}, {"author": {}},
                                   {"author": {}, "raw_author_name": "C D"}]})
    check("summarize() never emits a None author", s["authors"] == ["A B", "C D"], str(s["authors"]))


if __name__ == "__main__":
    try:
        for fn in (test_provenance_false_positives, test_determinism, test_hardcoded,
                   test_value_type_is_a_gate, test_validator_refuses_the_same_shapes, test_ci,
                   test_sensitivity_language, test_predictive_rigour, test_sensitivity_majority,
                   test_result_freshness, test_freshness_by_hash,
                   test_capsule_records_what_is_true_at_stamping_time,
                   test_fake_precision, test_citation_authors, test_docs_match_checks,
                   test_aggregation):
            print(fn.__name__)
            fn()
        print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
        if FAIL:
            print("failed: " + ", ".join(FAIL))
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    sys.exit(1 if FAIL else 0)
