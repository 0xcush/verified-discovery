#!/usr/bin/env python3
"""What replication compares, and how a mismatch is classified.

Run: .venv/bin/python tests/test_replicate.py

The diff stays a list of failing lines, so a figure-hash note cannot fail a caller that treats the
return value as that list. Classification reads the two capsules and refuses to guess when the
stored stamp predates the identity fields.
"""
import hashlib, importlib.metadata as md, sys, tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))
sys.path.insert(0, str(REPO / "lib"))

import replicate
from latam.capsule import capsule, freeze_sha256, loaded_lib_modules, pip_freeze_sha256, running_script

PASS, FAIL = [], []

HEAVY = ("torch", "rdkit", "esm", "fair-esm", "transformers")


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def _finding(value=1.0, n=10, ci=None):
    row = {"value": value, "n": n}
    if ci is not None:
        row["ci"] = ci
    return row


def _doc(value=1.0, n=10, ci=None, status="completed", sensitivity=None, **extra):
    d = {"key_findings": [_finding(value, n, ci)], "status": status}
    if sensitivity is not None:
        d["sensitivity"] = sensitivity
    d.update(extra)
    return d


def _cap(**over):
    cap = {
        "analysis_sha256": "a" * 64,
        "lib_modules": {"lib/bio/x.py": "1" * 64},
        "pip_freeze_sha256": "f" * 64,
        "packages": {"numpy": "2.5.4", "torch": "2.14.1", "scikit-learn": "1.9.1", "sklearn": "1.9.1"},
        "run_at": "2026-10-17T00:00:00+00:00",
        "git_commit": "abc1234",
        "git_dirty": True,
        "python": "3.12.3",
    }
    cap.update(over)
    return cap


def _mismatch(stored_cap, fresh_cap, value=2.0):
    """A numeric mismatch, so classification is about the capsules and not about a match."""
    return replicate.assess(_doc(capsule=stored_cap), _doc(value=value, capsule=fresh_cap))


def test_ci_and_status():
    same = _doc(ci=[0.1, 0.2])
    check("an unchanged result has no failing diffs",
          replicate.diff_results(same, same) == [] and replicate.diff_results(same, same).advisory == [])

    moved = _doc(ci=[0.1, 0.5])
    d = replicate.diff_results(same, moved)
    check("a CI-only change fails replication",
          d == ["key_findings[0].ci: [0.1, 0.2] vs [0.1, 0.5]"] and not replicate.assess(same, moved)["ok"],
          str(d))
    check("and it does not also report the unchanged value or n",
          not any(".value" in line or ".n:" in line for line in d), str(d))

    near = _doc(ci=[0.1 + 1e-12, 0.2])
    check("a CI inside the same tolerance as a point estimate is not a difference",
          replicate.diff_results(same, near) == [])

    text = _doc(ci="[0.0529, 0.1432] 95%")
    text_far = _doc(ci="[0.0529, 0.2000] 95%")
    d = replicate.diff_results(text, text_far)
    check("a contract-format CI string is compared elementwise",
          d == ["key_findings[0].ci: [0.0529, 0.1432] 95% vs [0.0529, 0.2000] 95%"], str(d))
    text_near = _doc(ci="[1.000000000001, 2.0] 95%")
    check("a CI string within tolerance does not fail",
          replicate.diff_results(_doc(ci="[1.0, 2.0] 95%"), text_near) == [])
    level = _doc(ci="[0.1, 0.2] 90%")
    d = replicate.diff_results(_doc(ci="[0.1, 0.2] 95%"), level)
    check("a changed confidence level is an element of the CI",
          d == ["key_findings[0].ci: [0.1, 0.2] 95% vs [0.1, 0.2] 90%"], str(d))

    d = replicate.diff_results(_doc(), _doc(status="inconclusive"))
    check("a status-only change still fails, and the line is unchanged",
          d == ["status completed vs inconclusive"], str(d))


def test_sensitivity():
    base = _doc(sensitivity=[{"what": "window", "holds": True, "result": "kept"}])
    flip = _doc(sensitivity=[{"what": "window", "holds": False, "result": "kept"}])
    d = replicate.diff_results(base, flip)
    check("a holds flip fails replication",
          d == ["sensitivity[0].holds: True vs False"] and not replicate.assess(base, flip)["ok"],
          str(d))

    prose = _doc(sensitivity=[{"what": "window", "holds": True, "result": "rewritten sentence"}])
    check("a sensitivity whose outcome still holds does not fail on its prose",
          replicate.diff_results(base, prose) == [])

    # Index alignment would call this a flip: position 0 changes from True to False. The name is
    # the identity, so a reordering with the same outcomes is the same result.
    named = _doc(sensitivity=[{"name": "a", "holds": True}, {"name": "b", "holds": False}])
    reordered = _doc(sensitivity=[{"name": "b", "holds": False}, {"name": "a", "holds": True}])
    check("sensitivities with names match by name, so order is not a disagreement",
          replicate.diff_results(named, reordered) == [])
    flipped = _doc(sensitivity=[{"name": "b", "holds": True}, {"name": "a", "holds": True}])
    d = replicate.diff_results(named, flipped)
    check("a named holds flip fails even when it is not the entry at index 0",
          d == ["sensitivity[b].holds: False vs True"], str(d))

    by_id = _doc(sensitivity=[{"id": "s1", "holds": True}, {"id": "s2", "holds": False}])
    by_id_re = _doc(sensitivity=[{"id": "s2", "holds": False}, {"id": "s1", "holds": True}])
    check("sensitivities with ids match by id",
          replicate.diff_results(by_id, by_id_re) == [])

    # One unnamed entry means the list has no key for every row, so the comparison is by index
    # and the unnamed flip is still seen.
    mixed = _doc(sensitivity=[{"name": "a", "holds": True}, {"what": "other", "holds": False}])
    mixed_flip = _doc(sensitivity=[{"name": "a", "holds": True}, {"what": "other", "holds": True}])
    d = replicate.diff_results(mixed, mixed_flip)
    check("a holds flip on an unnamed entry still fails when the list is only partly keyed",
          any(line == "sensitivity[1].holds: False vs True" for line in d), str(d))

    dropped = _doc(sensitivity=[{"what": "window", "holds": True}, {"what": "other", "holds": True}])
    d = replicate.diff_results(dropped, base)
    check("a dropped sensitivity is a disagreement, matched by index",
          "sensitivity length 2 vs 1" in d, str(d))


def test_figure_hashes():
    base = _doc(figure_hashes={"figures/a.png": "aaa", "figures/b.png": "bbb"})
    changed = _doc(figure_hashes={"figures/b.png": "BBB", "figures/a.png": "AAA"})
    d = replicate.diff_results(base, changed)
    verdict = replicate.assess(base, changed)
    check("a figure-hash change is not a failing diff", d == [], str(d))
    check("and it is reported as advisory, in figure order",
          d.advisory == ["figure figures/a.png hash: aaa vs AAA",
                         "figure figures/b.png hash: bbb vs BBB"],
          str(d.advisory))
    check("advisory notes do not fail replication and are not classified",
          verdict["ok"] is True and verdict["advisory"] == d.advisory and "classification" not in verdict,
          str(verdict))

    one_sided = _doc()
    d = replicate.diff_results(base, one_sided)
    check("a hash present on only one side is not compared",
          d == [] and d.advisory == [], str(d.advisory))

    same = _doc(figure_hashes={"figures/a.png": "aaa"})
    check("identical figure hashes produce no advisory",
          replicate.diff_results(same, same).advisory == [])

    per_fig = {"figures": [{"file": "figures/a.png", "caption": "c", "sha256": "aaa"}]}
    per_fig_b = {"figures": [{"file": "figures/a.png", "caption": "c", "sha256": "zzz"}]}
    d = replicate.diff_results(_doc(**per_fig), _doc(**per_fig_b))
    check("a per-figure sha256 is the same advisory channel",
          d == [] and d.advisory == ["figure figures/a.png hash: aaa vs zzz"], str(d.advisory))

    hashed = {"figures": [{"file": "figures/a.png", "hash": "aaa"}]}
    hashed_b = {"figures": [{"file": "figures/a.png", "hash": "zzz"}]}
    d = replicate.diff_results(_doc(**hashed), _doc(**hashed_b))
    check("a per-figure hash field is read the same way",
          d == [] and len(d.advisory) == 1, str(d.advisory))


def test_classification():
    cap = _cap()
    v = _mismatch(cap, _cap(run_at="2026-10-17T01:00:00+00:00", git_commit="fff9999",
                            git_dirty=False, python="3.13.0", analysis_path="briefs/x/analysis.py"))
    check("a numeric mismatch with the same code and environment is unexplained",
          v["ok"] is False and v["classification"] == "unexplained", str(v))
    check("run_at, git_commit and the python version are not environment drift",
          v["classification"] == "unexplained")

    v = _mismatch(cap, _cap(analysis_sha256="b" * 64))
    check("a different analysis.py hash is code drift",
          v["classification"] == "code_drift", str(v["classification"]))
    v = _mismatch(cap, _cap(lib_modules={"lib/bio/x.py": "2" * 64}))
    check("a changed lib module hash is code drift", v["classification"] == "code_drift")
    v = _mismatch(cap, _cap(lib_modules={"lib/bio/x.py": "1" * 64, "lib/bio/y.py": "3" * 64}))
    check("a lib module loaded on only one side is code drift", v["classification"] == "code_drift")

    v = _mismatch(cap, _cap(pip_freeze_sha256="e" * 64))
    check("a different pip-freeze hash is environment drift", v["classification"] == "env_drift")
    pkgs = dict(cap["packages"])
    pkgs["numpy"] = "1.0.0"
    v = _mismatch(cap, _cap(packages=pkgs))
    check("a changed package version is environment drift", v["classification"] == "env_drift")

    v = _mismatch(cap, _cap(analysis_sha256="b" * 64, pip_freeze_sha256="e" * 64,
                            packages={"numpy": "0"}))
    check("code drift wins when the environment changed too",
          v["classification"] == "code_drift", str(v["classification"]))

    # Matching numbers: the capsules can disagree and replication still passes. Classification is
    # what we say about a mismatch, not a second gate.
    agreed = replicate.assess(_doc(capsule=cap), _doc(capsule=_cap(analysis_sha256="b" * 64)))
    check("capsule disagreement alone does not fail replication",
          agreed["ok"] is True and "classification" not in agreed, str(agreed))

    old = {
        "git_commit": "c83f26b", "git_dirty": True, "python": "3.12.3",
        "packages": {"numpy": "2.5.4", "pandas": "3.0.6"},
        "run_at": "2026-10-17T17:47:30+00:00",
        "analysis_sha256": "c" * 64, "analysis_path": "briefs/x/analysis.py",
    }
    v = _mismatch(old, _cap(analysis_sha256="d" * 64))
    check("a stored capsule without the new identity fields is unknown, not code drift",
          v["classification"] == "unknown_old_capsule", str(v["classification"]))
    almost = _cap()
    almost.pop("pip_freeze_sha256")
    v = _mismatch(almost, _cap())
    check("a stamp missing only the freeze hash is still an old capsule",
          v["classification"] == "unknown_old_capsule")
    almost = _cap()
    almost.pop("lib_modules")
    check("a stamp missing only lib_modules is still an old capsule",
          _mismatch(almost, _cap())["classification"] == "unknown_old_capsule")
    check("no stored capsule at all is the old-capsule label",
          replicate.classify_drift({}, _doc(capsule=_cap())) == "unknown_old_capsule")
    check("a fresh run that produced no capsule is unexplained when the stored stamp is new",
          replicate.classify_drift(_doc(capsule=_cap()), None) == "unexplained")
    check("and a fresh run with no capsule against an old stamp stays unknown",
          replicate.classify_drift(_doc(capsule=old), None) == "unknown_old_capsule")

    # CI-only and holds-only, with a full new capsule on both sides, fail and are unexplained:
    # the identity fields match, so the disagreement is not code and not the environment.
    ci_stored = _doc(ci=[0.1, 0.2], capsule=_cap())
    ci_fresh = _doc(ci=[0.1, 0.9], capsule=_cap())
    v = replicate.assess(ci_stored, ci_fresh)
    check("a CI-only change against a new capsule fails and is unexplained",
          v["ok"] is False and any(".ci" in line for line in v["diffs"]) and v["classification"] == "unexplained",
          str(v))
    h_stored = _doc(sensitivity=[{"name": "w", "holds": True}], capsule=_cap())
    h_fresh = _doc(sensitivity=[{"name": "w", "holds": False}], capsule=_cap())
    v = replicate.assess(h_stored, h_fresh)
    check("a holds flip against a new capsule fails and is unexplained",
          v["ok"] is False and v["classification"] == "unexplained" and any("holds" in line for line in v["diffs"]),
          str(v))


def test_sandbox_script_hash():
    """A prereg copied into _replication/ has no analysis.py beside it. That path is not code drift."""
    script = running_script()
    check("this suite was started from a real file", script is not None and script.is_file(), str(script))
    digest = hashlib.sha256(script.read_bytes()).hexdigest()
    with tempfile.TemporaryDirectory() as td:
        prereg = Path(td) / "prereg.json"
        prereg.write_text("{}\n")
        fresh = capsule(prereg_path=str(prereg))
        check("a prereg directory with no analysis.py hashes the running script",
              fresh["analysis_sha256"] == digest, str(fresh.get("analysis_sha256")))
        check("and does not name the missing sibling as the analysis",
              fresh.get("analysis_path") != str(Path(td) / "analysis.py"))
        named = capsule(prereg_path=str(prereg), analysis_path=str(Path(td) / "no-such.py"))
        check("an explicit analysis path that is missing stays missing",
              named["analysis_sha256"] is None, str(named.get("analysis_sha256")))
        sibling = Path(td) / "analysis.py"
        sibling.write_text("sibling = 1\n")
        beside = capsule(prereg_path=str(prereg))
        check("analysis.py beside the prereg is the file that is hashed",
              beside["analysis_sha256"] == hashlib.sha256(sibling.read_bytes()).hexdigest()
              and beside["analysis_sha256"] != digest)

    stored = _cap(analysis_sha256=digest, analysis_path="briefs/slug/analysis.py",
                  lib_modules=fresh["lib_modules"], pip_freeze_sha256=fresh["pip_freeze_sha256"],
                  packages=fresh["packages"])
    v = replicate.assess(_doc(capsule=stored), _doc(value=2.0, capsule=fresh))
    check("the same script bytes reached through a different path are not code drift",
          v["ok"] is False and v["classification"] == "unexplained", str(v))
    other = dict(stored)
    other["analysis_sha256"] = "b" * 64
    v = replicate.assess(_doc(capsule=other), _doc(value=2.0, capsule=fresh))
    check("different script bytes are still code drift",
          v["classification"] == "code_drift", str(v["classification"]))
    blank = dict(fresh)
    blank["analysis_sha256"] = None
    blank["analysis_path"] = None
    v = replicate.assess(_doc(capsule=stored), _doc(value=2.0, capsule=blank))
    check("a fresh analysis hash of None is not code drift",
          v["classification"] == "unexplained", str(v["classification"]))

    with tempfile.TemporaryDirectory() as td:
        script_file = Path(td) / "analysis.py"
        script_file.write_text("value = 1\n")
        body = hashlib.sha256(script_file.read_bytes()).hexdigest()
        stamped = _cap(analysis_sha256=None, analysis_path=None,
                       lib_modules=fresh["lib_modules"], pip_freeze_sha256=fresh["pip_freeze_sha256"],
                       packages=fresh["packages"])
        bound = replicate.bind_executed_script(_doc(value=2.0, capsule=stamped), script_file)
        check("replication fills a missing hash from the script it ran",
              bound["capsule"]["analysis_sha256"] == body and stamped.get("analysis_sha256") is None,
              str(bound["capsule"].get("analysis_sha256")))
        same = _cap(analysis_sha256=body, analysis_path="briefs/slug/analysis.py",
                    lib_modules=stamped["lib_modules"], pip_freeze_sha256=stamped["pip_freeze_sha256"],
                    packages=stamped["packages"])
        v = replicate.assess(_doc(capsule=same), bound)
        check("those bytes matching the stored hash are not code drift",
              v["classification"] == "unexplained", str(v["classification"]))
        script_file.write_text("value = 2\n")
        edited = replicate.bind_executed_script(_doc(value=2.0, capsule=stamped), script_file)
        v = replicate.assess(_doc(capsule=same), edited)
        check("those bytes differing from the stored hash are code drift",
              v["classification"] == "code_drift", str(v["classification"]))
        kept = replicate.bind_executed_script(_doc(capsule=_cap(analysis_sha256="a" * 64)), script_file)
        check("a hash the script recorded is not replaced by the executed file",
              kept["capsule"]["analysis_sha256"] == "a" * 64)


def test_capsule_identity():
    saved = {name: sys.modules.pop(name) for name in HEAVY if name in sys.modules}
    try:
        cap = capsule()
        imported = [name for name in HEAVY if name in sys.modules]
    finally:
        sys.modules.update(saved)
    check("stamping a capsule does not import torch, rdkit, esm or transformers",
          imported == [], str(imported))

    for name in ("torch", "rdkit", "fair-esm", "transformers", "numpy", "scipy", "pandas",
                 "sklearn", "matplotlib"):
        check(f"packages records {name}",
              name in cap["packages"] and cap["packages"][name] == md.version(
                  "scikit-learn" if name == "sklearn" else name),
              repr(cap["packages"].get(name)))
    check("the original scikit-learn key is unchanged and matches the sklearn alias",
          cap["packages"].get("scikit-learn") == cap["packages"].get("sklearn")
          and cap["packages"]["scikit-learn"] == md.version("scikit-learn"))
    for name in ("statsmodels", "requests"):
        check(f"existing package {name} is still recorded",
              cap["packages"].get(name) == md.version(name), repr(cap["packages"].get(name)))

    for key in ("git_commit", "git_dirty", "python", "packages", "run_at",
                "prereg_sha256", "analysis_sha256", "analysis_path"):
        check(f"existing capsule key {key} is still present", key in cap)

    check("pip_freeze_sha256 is a sha256",
          isinstance(cap["pip_freeze_sha256"], str) and len(cap["pip_freeze_sha256"]) == 64)
    check("a freeze hash does not depend on line order",
          freeze_sha256("b==2\na==1\n") == freeze_sha256("a==1\n\nb==2")
          and freeze_sha256("a==1\n") != freeze_sha256("a==2\n"))
    check("the stamp's freeze hash is that function of the live freeze",
          cap["pip_freeze_sha256"] == pip_freeze_sha256())

    mods = cap["lib_modules"]
    check("lib_modules maps every loaded lib path to the file's sha256",
          isinstance(mods, dict) and mods and all(
              k.startswith("lib/") and v == hashlib.sha256((REPO / k).read_bytes()).hexdigest()
              for k, v in mods.items()),
          str(sorted(mods)))
    check("the capsule module itself is in lib_modules",
          "lib/latam/capsule.py" in mods)
    check("loaded_lib_modules agrees with the stamp", loaded_lib_modules() == mods)

    check("a capsule with no analysis path still has no analysis hash",
          capsule()["analysis_sha256"] is None)


def main():
    test_ci_and_status()
    test_sensitivity()
    test_figure_hashes()
    test_classification()
    test_sandbox_script_hash()
    test_capsule_identity()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + "; ".join(FAIL))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
