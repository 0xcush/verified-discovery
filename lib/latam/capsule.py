"""Reproducibility capsule: environment + code identity stamped into result.json.

`git_commit` alone was a misleading claim about code identity in this repository, and systematically
so. A worker writes `analysis.py`, runs it (stamping the capsule during the run) and finishes; the
orchestrator commits afterwards. So at the moment the capsule is written the working tree virtually
always holds uncommitted changes, and the commit named in it is the one BEFORE the analysis existed.
The capsule therefore records `git_dirty`, and `analysis_sha256` — the hash of the script that
actually produced the result, which is the only code identity that is true at stamping time.

`orchestrator/verify.py`'s `result_freshness` check uses that hash where it is present: comparing it
against the file on disk is exact, where the modification-time comparison it falls back to needs a
two-minute grace window and can be defeated by touching the file.

Two further identity fields are additive, so a result stamped before they existed still validates.
`pip_freeze_sha256` is the environment: the sorted output of `pip freeze`, hashed, so a version
change is visible even for a package this dict does not name. `lib_modules` is the code that
actually ran: sha256 of every repo `lib/` module already loaded in this process. Hashing the whole
tree would call a library edit "drift" for a run that never imported it. Neither field is filled by
importing a heavy optional dependency. A missing torch must not sink the stamp, and importing one
just to read a version would load it into every brief.
"""
import hashlib, importlib.metadata as md, platform, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path
from . import REPO

# Distribution names tried in addition to the original set. sklearn's distribution is scikit-learn,
# which is already recorded under that key; the import name is added as an alias below so the stamp
# can be read under either. fair-esm is the distribution; esm is the import name and is recorded only
# when that distribution itself is installed.
_EXTRA_DISTRIBUTIONS = ("torch", "rdkit", "rdkit-pypi", "fair-esm", "esm", "transformers")


def git_commit():
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], text=True).strip()
    except Exception:
        return None


def git_dirty():
    """True if the working tree has uncommitted changes, None if git cannot be read.

    Not a reproach: in this repository it is the normal state while a worker is running, and recording
    it is what keeps `git_commit` from reading as "this result came from that commit".
    """
    try:
        out = subprocess.check_output(["git", "-C", str(REPO), "status", "--porcelain"], text=True)
        return bool(out.strip())
    except Exception:
        return None


def sha256(path):
    p = Path(path)
    return hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None


def running_script():
    """The file this process was started as, if that is a real file.

    Replication points ``--out`` at ``_replication/``, which is given the pre-registration but not
    ``analysis.py``. A brief that stamps ``capsule(prereg_path=out / "prereg.json")`` then finds no
    sibling script. The program that is executing is still ``briefs/<slug>/analysis.py``; its bytes
    are the identity, and the sandbox path is not. ``python -c`` has no file and returns None.
    """
    candidates = []
    main = sys.modules.get("__main__")
    main_file = getattr(main, "__file__", None) if main is not None else None
    if isinstance(main_file, str):
        candidates.append(main_file)
    if sys.argv and isinstance(sys.argv[0], str):
        candidates.append(sys.argv[0])
    for raw in candidates:
        try:
            p = Path(raw).resolve()
        except OSError:
            continue
        if p.is_file():
            return p
    return None


def _analysis_target(prereg_path, analysis_path):
    """Which file's bytes to hash.

    An explicit ``analysis_path`` is what the caller named. Otherwise the script beside the
    pre-registration wins, and only when that sibling is absent do we hash the running script.
    ``capsule()`` with no paths still hashes nothing: there is no analysis to claim.
    """
    if analysis_path:
        return analysis_path
    if not prereg_path:
        return None
    cand = Path(prereg_path).parent / "analysis.py"
    if cand.is_file():
        return cand
    return running_script()


def _dist_version(name):
    """Installed version of a distribution, or None. Never imports and never raises."""
    try:
        return md.version(name)
    except md.PackageNotFoundError:
        return None
    except Exception:
        return None


def freeze_sha256(text):
    """sha256 of a `pip freeze` listing with blank lines dropped and the rest sorted.

    pip does not promise an order, so the hash is of the set of pins, not of the printout.
    """
    lines = sorted(ln.strip() for ln in (text or "").splitlines() if ln.strip())
    body = ("\n".join(lines) + "\n") if lines else ""
    return hashlib.sha256(body.encode()).hexdigest()


def pip_freeze_sha256():
    """Identity of the interpreter's installed set. None if pip cannot be asked."""
    try:
        out = subprocess.check_output(
            [sys.executable, "-m", "pip", "freeze", "--disable-pip-version-check"],
            text=True, stderr=subprocess.DEVNULL, timeout=120)
    except Exception:
        return None
    return freeze_sha256(out)


def _module_source(mod):
    """The source file a loaded module came from, preferring .py over a cache .pyc."""
    f = getattr(mod, "__file__", None)
    if not isinstance(f, str) or not f:
        return None
    p = Path(f)
    if p.suffix == ".pyc" or p.parent.name == "__pycache__":
        if p.parent.name == "__pycache__":
            cand = p.parent.parent / (p.name.split(".")[0] + ".py")
        else:
            cand = p.with_suffix(".py")
        if cand.is_file():
            return cand
    return p


def loaded_lib_modules():
    """sha256 of each repo `lib/` module loaded in this process, keyed by repo-relative path.

    The snapshot is taken at capsule time, so it is exactly the library code this run executed.
    Paths are posix and sorted so the stamp does not depend on dict or import order.
    """
    lib_root = (REPO / "lib").resolve()
    repo_root = REPO.resolve()
    found = {}
    for mod in list(sys.modules.values()):
        src = _module_source(mod)
        if src is None:
            continue
        try:
            resolved = src.resolve()
        except OSError:
            continue
        try:
            resolved.relative_to(lib_root)
        except ValueError:
            continue
        if not resolved.is_file():
            continue
        try:
            rel = resolved.relative_to(repo_root).as_posix()
        except ValueError:
            continue
        try:
            found[rel] = hashlib.sha256(resolved.read_bytes()).hexdigest()
        except OSError:
            continue
    return dict(sorted(found.items()))


def capsule(prereg_path=None, analysis_path=None, extra=None):
    """The stamp for `result.json.capsule`.

    `analysis_path` defaults to `analysis.py` beside the pre-registration, which is where the contract
    puts it. Pass it explicitly if the script lives elsewhere. If that sibling is missing — replication's
    ``--out`` directory is the usual reason — the hash is of the script that is actually running, not
    None. A missing hash there is indistinguishable from a different program.
    """
    pk = {}
    for name in ("pandas", "numpy", "scipy", "statsmodels", "matplotlib", "requests", "scikit-learn"):
        try:
            pk[name] = md.version(name)
        except md.PackageNotFoundError:
            pass
    # Optional scientific stack. Absent here means not installed; it must not be an error, and it
    # must not be discovered by importing (torch, rdkit, fair-esm and transformers are native-heavy).
    for name in _EXTRA_DISTRIBUTIONS:
        if name in pk:
            continue
        ver = _dist_version(name)
        if ver is not None:
            pk[name] = ver
    if "scikit-learn" in pk and "sklearn" not in pk:
        pk["sklearn"] = pk["scikit-learn"]
    analysis_path = _analysis_target(prereg_path, analysis_path)
    c = {"git_commit": git_commit(), "git_dirty": git_dirty(),
         "python": platform.python_version(), "packages": pk,
         "run_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
         "prereg_sha256": sha256(prereg_path) if prereg_path else None,
         "analysis_sha256": sha256(analysis_path) if analysis_path else None,
         "analysis_path": (str(Path(analysis_path).relative_to(REPO))
                           if analysis_path and Path(analysis_path).is_absolute()
                           and str(Path(analysis_path)).startswith(str(REPO))
                           else (str(analysis_path) if analysis_path else None)),
         "pip_freeze_sha256": pip_freeze_sha256(),
         "lib_modules": loaded_lib_modules()}
    if extra:
        c.update(extra)
    return c
