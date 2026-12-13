#!/usr/bin/env python3
"""Independent replication: re-run analysis.py into a scratch dir and diff the result.

  replicate.py SLUG

`ok` false means a stored number, its interval, a sensitivity outcome, or the top-level status did
not reproduce. Figure-hash notes are advisory and never flip `ok`. On a mismatch, `classification`
says whether the two capsules show code drift, environment drift, or neither; a capsule stamped
before those identity fields existed is `unknown_old_capsule` rather than a guess.

`inconclusive` true means we could not find out, because the machine killed the run — which is not
the brief's fault and must never be reported as a reproducibility defect. Callers check
`inconclusive` before `ok`.
"""
import hashlib, json, math, os, re, shutil, subprocess, sys, time
from common import *  # noqa

# A killed run arrives as a negative code from subprocess, or as 128+n through a shell in between.
KILL_EXITS = {-9: "SIGKILL", -15: "SIGTERM", 137: "SIGKILL", 143: "SIGTERM"}
MIN_MEM_GB = float(os.environ.get("BIO_REPLICATE_MIN_MEM_GB", "1.5"))
MEM_WAIT_S = int(os.environ.get("BIO_REPLICATE_MEM_WAIT_S", "240"))


def wait_for_memory(need_gb=MIN_MEM_GB, max_wait_s=MEM_WAIT_S, step_s=15):
    """Hold off starting an analysis the box is about to kill. Returns (ok, observed_gb).

    Workers' own analyses are the heaviest thing running here — a protein language model panel over a
    few thousand targets — several go at once, and other projects share these four cores. Starting a
    replication into that loses the run and teaches us nothing, so wait a bounded time first.
    """
    waited = 0
    while True:
        m = mem_available_gb()
        if m is None or m >= need_gb:
            return True, m
        if waited >= max_wait_s:
            return False, m
        time.sleep(step_s)
        waited += step_s


# An analysis legitimately reads its own pre-registration (and sometimes its task statement) from the
# directory it writes into, because the sanctioned reproducibility command in AGENTS.md is
# `analysis.py --out briefs/<slug>` — there, out IS the brief directory. Replication points `--out` at a
# scratch dir, so without seeding these the script dies on FileNotFoundError and the record reads
# "analysis.py failed or produced no result.json": a harness defect reported as a reproducibility defect,
# which then blocks the brief from being quoted in any paper. 18 of 45 briefs read prereg.json this way.
#
# Only declared INPUTS are seeded. result.json is deliberately not among them — seeding it would let a
# script that writes nothing be diffed against the stored result and pass.
SEED_INPUTS = ("prereg.json", "task.md")


def seed_inputs(d, out):
    """Copy the brief's declared inputs into the replication sandbox; returns the names copied."""
    seeded = []
    for name in SEED_INPUTS:
        src = d / name
        if src.is_file():
            shutil.copy2(src, out / name)
            seeded.append(name)
    return seeded


def machine_killed(returncode, stderr):
    """The signal that killed this run, or None if the script itself failed.

    A Python error leaves a traceback; a kill truncates the output wherever it stood. When both are
    present the script had already raised, so the code failure is the real one and takes precedence.
    """
    if returncode not in KILL_EXITS:
        return None
    if "Traceback (most recent call last)" in (stderr or ""):
        return None
    return KILL_EXITS[returncode]


def close(a, b):
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-9)
    return a == b


# The same numeric tokens verify.parse_interval pulls out of a CI string. Duplicated here so
# replication does not import the verifier: the two gates must be able to fail independently.
_CI_NUM = re.compile(r"-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?")


class _Diffs(list):
    """Failing diffs, plus figure-hash notes that must not fail replication.

    A list subclass so existing callers that compare the return value to a list of strings keep
    working. The advisory notes live on the attribute, not in the list: `not diffs` is how
    replication decides `ok`, and a figure change is not a reproducibility failure.
    """

    def __init__(self, items, advisory):
        super().__init__(items)
        self.advisory = list(advisory)


def _ci_parts(ci):
    """Elementwise reading of a CI, or None when it has none.

    A list is already elements. A string such as '[0.05, 0.14] 95%' contributes each number in it,
    including the stated confidence, so a change of either bound or of the level is visible. The
    comparison then uses the same tolerance as a point estimate.
    """
    if isinstance(ci, bool) or ci is None:
        return None
    if isinstance(ci, (list, tuple)):
        return list(ci)
    if isinstance(ci, str):
        try:
            return [float(x) for x in _CI_NUM.findall(ci)]
        except ValueError:
            return None
    return None


def _diff_ci(i, a, b, diffs):
    """One line, same shape as value and n. The comparison itself is elementwise."""
    if a is None and b is None:
        return
    pa, pb = _ci_parts(a), _ci_parts(b)
    if pa is not None and pb is not None and (pa or pb):
        same = len(pa) == len(pb) and all(close(x, y) for x, y in zip(pa, pb))
        if not same:
            diffs.append(f"key_findings[{i}].ci: {a} vs {b}")
        return
    if not close(a, b):
        diffs.append(f"key_findings[{i}].ci: {a} vs {b}")


def _sens_key(entry):
    """name, else id, when the entry carries one. Otherwise the entry is matched by index."""
    if not isinstance(entry, dict):
        return None
    name = entry.get("name")
    if name not in (None, ""):
        return ("name", name)
    ident = entry.get("id")
    if ident not in (None, "") and not isinstance(ident, bool):
        return ("id", ident)
    return None


def _diff_sensitivity(stored, fresh, diffs):
    sa = stored.get("sensitivity") or []
    sb = fresh.get("sensitivity") or []
    if not isinstance(sa, list) or not isinstance(sb, list):
        if sa != sb:
            diffs.append(f"sensitivity: {sa!r} vs {sb!r}")
        return
    keys_a = [_sens_key(e) for e in sa]
    keys_b = [_sens_key(e) for e in sb]
    # Keyed match only when every entry on both sides has a unique name or id. A mix, a duplicate,
    # or the contract's `what` field (which is not an id) falls back to index, which is what a
    # brief that never named its sensitivities has always been compared by.
    keyed = (bool(sa) or bool(sb)) and all(k is not None for k in keys_a + keys_b) \
        and len(set(keys_a)) == len(keys_a) and len(set(keys_b)) == len(keys_b)
    if keyed:
        fresh_by = {k: e for k, e in zip(keys_b, sb)}
        seen = set()
        for k, e in zip(keys_a, sa):
            seen.add(k)
            label = k[1]
            if k not in fresh_by:
                diffs.append(f"sensitivity[{label}].holds: {e.get('holds')} vs missing")
            elif e.get("holds") != fresh_by[k].get("holds"):
                diffs.append(f"sensitivity[{label}].holds: {e.get('holds')} vs {fresh_by[k].get('holds')}")
        for k, e in zip(keys_b, sb):
            if k not in seen:
                diffs.append(f"sensitivity[{k[1]}].holds: missing vs {e.get('holds')}")
        return
    if len(sa) != len(sb):
        diffs.append(f"sensitivity length {len(sa)} vs {len(sb)}")
    for j, (x, y) in enumerate(zip(sa, sb)):
        hx = x.get("holds") if isinstance(x, dict) else None
        hy = y.get("holds") if isinstance(y, dict) else None
        if hx != hy:
            diffs.append(f"sensitivity[{j}].holds: {hx} vs {hy}")


def _figure_hashes(result):
    """Figure id -> hash, from whichever of the known slots this result actually filled.

    An explicit `figure_hashes` map wins over a per-figure `sha256` or `hash` for the same id.
    A result that records none of these returns an empty map, and an empty map means "this side
    has no figure hashes" — not "every figure hashed to nothing".
    """
    out = {}
    if not isinstance(result, dict):
        return out
    top = result.get("figure_hashes")
    if isinstance(top, dict):
        for k, v in top.items():
            if v:
                out[str(k)] = v
    figs = result.get("figures")
    if isinstance(figs, list):
        for i, f in enumerate(figs):
            if not isinstance(f, dict):
                continue
            h = f.get("sha256") or f.get("hash")
            if not h:
                continue
            out.setdefault(str(f.get("file") or f.get("name") or i), h)
    return out


def _figure_advisories(stored, fresh):
    """Hash disagreements for figures both sides hashed. One-sided hashes are not a disagreement."""
    a, b = _figure_hashes(stored), _figure_hashes(fresh)
    if not a or not b:
        return []
    notes = []
    for k in sorted(set(a) & set(b)):
        if a[k] != b[k]:
            notes.append(f"figure {k} hash: {a[k]} vs {b[k]}")
    return notes


def diff_results(stored, fresh):
    """Differences between a stored result and a fresh one.

    The list is what fails replication: key-finding value, n and ci (elementwise, same tolerance),
    sensitivity `holds` (by name or id when every entry has one, otherwise by index), and status.
    Figure-hash disagreements are on `.advisory` and are not in the list.
    """
    diffs = []
    ka, kb = stored.get("key_findings", []), fresh.get("key_findings", [])
    if len(ka) != len(kb):
        diffs.append(f"key_findings length {len(ka)} vs {len(kb)}")
    for i, (x, y) in enumerate(zip(ka, kb)):
        for k in ("value", "n"):
            if not close(x.get(k), y.get(k)):
                diffs.append(f"key_findings[{i}].{k}: {x.get(k)} vs {y.get(k)}")
        _diff_ci(i, x.get("ci"), y.get("ci"), diffs)
    _diff_sensitivity(stored, fresh, diffs)
    if stored.get("status") != fresh.get("status"):
        diffs.append(f"status {stored.get('status')} vs {fresh.get('status')}")
    return _Diffs(diffs, _figure_advisories(stored, fresh))


def _capsule(result):
    if not isinstance(result, dict):
        return {}
    cap = result.get("capsule")
    return cap if isinstance(cap, dict) else {}


def _old_capsule(cap):
    """True when this stamp predates lib_modules and the freeze hash.

    Those two are the fields a classification needs. An older stamp still has analysis_sha256 and
    packages, but using them alone would call every historical mismatch code drift or env drift
    without the other half of the comparison the rule is built on. Unknown is the honest label.
    """
    return "lib_modules" not in cap or "pip_freeze_sha256" not in cap


def _analysis_hash_differs(stored, fresh):
    """True only when both sides recorded a content hash and the hashes are not the same.

    None, or any non-string, means the stamp did not see the file. That happens when `analysis.py`
    is not beside the pre-registration the script passed in, which is the replication sandbox, not
    a changed script.
    """
    if not isinstance(stored, str) or not isinstance(fresh, str):
        return False
    if not stored or not fresh:
        return False
    return stored != fresh


def _map_differs(a, b):
    if not isinstance(a, dict) or not isinstance(b, dict):
        return a != b
    if set(a) != set(b):
        return True
    return any(a[k] != b[k] for k in a)


def classify_drift(stored, fresh):
    """Why a fresh run disagreed with the stored result, from the two capsules.

    `code_drift` if both capsules recorded an analysis-script hash and those hashes differ, or if any
    loaded lib module hash differs. The analysis hash is compared only when both sides have one: a
    sandbox stamp of None is a missing file beside the pre-registration, not a different program, and
    `analysis_path` is never compared. Code is checked first because a library edit can also change
    which package versions get recorded. `env_drift` if the package versions or the pip-freeze hash
    differ and the code does not.
    Otherwise `unexplained` — the numbers moved and neither identity did (or the fresh run produced
    no capsule to compare). `unknown_old_capsule` when the stored stamp lacks the new identity fields.
    """
    stored_cap = _capsule(stored)
    if _old_capsule(stored_cap):
        return "unknown_old_capsule"
    fresh_cap = _capsule(fresh)
    if not fresh_cap:
        return "unexplained"
    # Content hashes only. `analysis_path` is not compared: replication's `--out` is `_replication/`,
    # so a brief that derives the script path from the pre-registration directory records None (or a
    # sandbox path) on the fresh side while the stored stamp names `briefs/<slug>/analysis.py`.
    # Those are different paths to the same file. A missing hash is unknown, not a different program;
    # comparing it would label every mismatch on those briefs code_drift and hide env_drift.
    if _analysis_hash_differs(stored_cap.get("analysis_sha256"), fresh_cap.get("analysis_sha256")):
        return "code_drift"
    if _map_differs(stored_cap.get("lib_modules"), fresh_cap.get("lib_modules")):
        return "code_drift"
    if stored_cap.get("pip_freeze_sha256") != fresh_cap.get("pip_freeze_sha256"):
        return "env_drift"
    if _map_differs(stored_cap.get("packages"), fresh_cap.get("packages")):
        return "env_drift"
    return "unexplained"


def assess(stored, fresh):
    """Diff two result documents the way replication does, without touching a brief.

    `classification` is set only on a mismatch. Advisory figure-hash notes leave `ok` true and
    carry no classification: nothing failed.
    """
    diffs = diff_results(stored, fresh)
    out = {"diffs": list(diffs), "advisory": list(diffs.advisory), "ok": not diffs}
    if not out["ok"]:
        out["classification"] = classify_drift(stored, fresh)
    return out


def bind_executed_script(fresh, script):
    """Fill a missing fresh analysis hash from the file replication actually ran.

    The subprocess is ``briefs/<slug>/analysis.py``. Its bytes are the content to compare. A stamp
    that recorded None looked beside the sandbox pre-registration and did not find the script; that
    None is not trusted over the file that was executed. A hash the script did record is left alone,
    so an explicit ``analysis_path`` stays the content the script chose.
    """
    script = Path(script)
    if not isinstance(fresh, dict) or not script.is_file():
        return fresh
    cap = fresh.get("capsule")
    if not isinstance(cap, dict) or cap.get("analysis_sha256"):
        return fresh
    fresh = dict(fresh)
    cap = dict(cap)
    cap["analysis_sha256"] = hashlib.sha256(script.read_bytes()).hexdigest()
    fresh["capsule"] = cap
    return fresh


def _stored_result(d):
    p = d / "result.json"
    if not p.is_file():
        return {}
    try:
        return json.loads(p.read_text())
    except Exception:
        return {}


def replicate(slug, timeout_min=30, attempts=2):
    d = BRIEFS / slug
    out = d / "_replication"
    t0 = time.time()
    rep = {"slug": slug, "ok": False, "inconclusive": False, "diffs": [], "advisory": [], "ran_at": now()}
    for attempt in range(1, attempts + 1):
        rep["attempts"] = attempt
        shutil.rmtree(out, ignore_errors=True)
        (out / "figures").mkdir(parents=True)
        rep["seeded_inputs"] = seed_inputs(d, out)
        enough, mem = wait_for_memory()
        rep["mem_available_gb_at_start"] = round(mem, 2) if mem is not None else None
        if not enough:
            rep.update(inconclusive=True, infra_failure="never had the memory to start", exit=None)
            break
        try:
            p = subprocess.run([str(REPO / ".venv/bin/python"), str(d / "analysis.py"), "--out", str(out)],
                               cwd=REPO, capture_output=True, text=True, timeout=timeout_min * 60)
        except subprocess.TimeoutExpired:
            rep["diffs"].append("replication timed out")   # a real property of the analysis, not infra
            rep["classification"] = classify_drift(_stored_result(d), None)
            break
        rep["exit"] = p.returncode
        rep["stderr_tail"] = p.stderr[-1500:]

        signame = machine_killed(p.returncode, p.stderr)
        if signame:
            if attempt < attempts:
                journal(event="replication_killed", task=slug, signal=signame, attempt=attempt,
                        mem_available_gb=rep["mem_available_gb_at_start"])
                continue
            rep.update(inconclusive=True, infra_failure=f"killed by {signame} with no traceback")
            break

        if p.returncode == 0 and (out / "result.json").exists():
            verdict = assess(json.loads((d / "result.json").read_text()),
                             bind_executed_script(json.loads((out / "result.json").read_text()),
                                                  d / "analysis.py"))
            rep["diffs"] = verdict["diffs"]
            rep["advisory"] = verdict["advisory"]
            rep["ok"] = verdict["ok"]
            if not verdict["ok"]:
                rep["classification"] = verdict["classification"]
        else:
            rep["diffs"].append("analysis.py failed or produced no result.json")
            rep["classification"] = classify_drift(_stored_result(d), None)
        break

    rep["duration_s"] = round(time.time() - t0, 1)
    (d / "replication.json").write_text(json.dumps(rep, indent=2))
    set_task(slug, replication={"ok": rep["ok"], "inconclusive": rep["inconclusive"],
                                "n_diffs": len(rep["diffs"]), "duration_s": rep["duration_s"]})
    ev = dict(event="replication", task=slug, ok=rep["ok"], inconclusive=rep["inconclusive"],
              n_diffs=len(rep["diffs"]), duration_s=rep["duration_s"],
              infra_failure=rep.get("infra_failure"))
    if rep.get("classification"):
        ev["classification"] = rep["classification"]
    journal(**ev)
    return rep


if __name__ == "__main__":
    print(json.dumps(replicate(sys.argv[1]), indent=2))
