#!/usr/bin/env python3
"""Track 2 of the improvement loop: turn repeated capability gaps into real tools.

  capability.py list                      # what workers said they were missing, by frequency
  capability.py build [--min-requests 2] [--max 1] [--model M]

When a worker cannot do something because a helper does not exist, it records a short string in
`result.json.capability_gaps`. A gap requested on enough separate briefs becomes a build task for an
agent that adds the helper to `lib/biotech/` or `lib/bio/`, with tests.

Guard rail (docs/SELF_IMPROVEMENT.md §4): the builder may NOT touch the verification layer. A system that
can edit its own checks has no checks. This is enforced by hashing every protected file before the
builder runs and comparing afterwards; a violation is reverted from the recorded bytes.

It used to be enforced with `git status --porcelain <paths>`, which had a live hole. `bio-sweep` commits
with `git add -A` every five minutes, so if a commit landed between the builder's edit and the check —
or if the builder committed, which it is told not to do but nothing stops — `git status` was clean, the
guard saw nothing, and `git checkout --` would have restored the *committed* modification anyway. The
guard that protects the checks cannot depend on the state of the index.
"""
import argparse, hashlib, json, subprocess, sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))
from common import BRIEFS, RUNS, load_backlog, run_agent, journal, now  # noqa: E402

STATE = RUNS / "capabilities.json"

# Never modifiable by the loop itself. The whole of `orchestrator/` is in here, not an enumerated
# handful of it: the builder is told to write only in `lib/` and `tests/`, so any orchestrator file it
# touches is a violation, and listing specific ones meant a new gate (the sweep's deadline, the orphan
# reaper, the model routing) was unprotected the day it was written. `common.py` holds the claim and the
# lock, `cycle.py` the order the gates run in, `routing.py` which model is chosen — each as load-bearing
# as the verifier it would otherwise be protecting alone.
_EXPLICIT = ["lib/latam/brief.py",
             "AGENTS.md",                 # the worker contract
             "docs/METHODS.md",           # the statistical standard the verifier enforces
             "docs/CONTRACT.md",          # the file formats every gate reads
             "docs/SELF_IMPROVEMENT.md",
             # Hand-authored, each carrying its own measurement. learn.py appends it to LESSONS.md and
             # never writes it; no autonomous agent may either.
             "docs/LESSONS_MEASURED.md"]
PROTECTED = sorted(set(_EXPLICIT) |
                   {f"orchestrator/{p.name}" for p in (REPO / "orchestrator").glob("*.py")})

PROMPT = """You are extending the instrument set of an autonomous biotech research system.
Working directory: {repo}. Read AGENTS.md, docs/BIOTECH_STRATEGY.md and lib/biotech/stats.py first to
match the existing style: every public function documents its assumptions AND its failure modes, and
returns enough metadata (method name, seed, n) that a result.json entry can be built from it directly.

Research workers reported these capability gaps, each requested on the number of separate briefs shown:

{gaps}

Implement the single highest-value gap listed above, and only that one.

Rules:
  * Write ONLY inside lib/biotech/ or lib/bio/, plus tests in tests/. Extend an existing module if one
    fits; create a new module only if none does.
  * You may NOT modify any of these files: {protected}. They are the system's own checks.
  * No new pip installs. Use what is importable: numpy, scipy, pandas, statsmodels, scikit-learn, rdkit,
    biotite, torch (CPU), fair-esm, transformers, requests, matplotlib, networkx.
  * Cache any network call on disk under data/cache/<source>/ keyed by the request, like lib/bio/http.py,
    so analyses stay replayable and replication stays exact.
  * Machine limits: 4 vCPU, ~7.6GB RAM shared with running agents, no GPU. Never load a model over ~650MB.
  * Add real tests to tests/ that run with `.venv/bin/python tests/<file>.py` and assert against known
    ground truth, not just that the code runs. Run them and make them pass.
  * If the gap cannot be implemented honestly within these limits, implement nothing and say why. An
    honest refusal is a good outcome; a plausible-looking fake is not.

Finish by reporting: which gap you implemented, the public API you added, what the tests assert, and
anything you deliberately left out.
"""


def jload(p):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return None


def collect():
    gaps = defaultdict(lambda: {"n": 0, "briefs": []})
    for t in load_backlog()["tasks"]:
        r = jload(BRIEFS / t["slug"] / "result.json") or {}
        for g in r.get("capability_gaps") or []:
            k = str(g).strip()[:200]
            if not k:
                continue
            gaps[k]["n"] += 1
            gaps[k]["briefs"].append(t["slug"])
    st = jload(STATE) or {}
    done, how = st.get("built", []), st.get("how", {})
    # Gap strings are truncated to 200 characters when collected, and a worker's wording varies, so match
    # on a normalised prefix rather than on exact equality. An exact-match-only check silently reported
    # closed gaps as still open.
    def norm(x):
        return " ".join(str(x).lower().split())

    PREFIX = 70      # enough to identify a gap, short enough to survive a reworded tail

    def same(a, b):
        """Two gap strings describe the same gap when one normalised form prefixes the other.

        Workers phrase the same missing capability differently from run to run, and `collect()` truncates
        at 200 characters, so exact equality marked closed gaps as still open. A 70-character shared
        prefix identifies the gap without colliding across the ones in this corpus.
        """
        a, b = norm(a), norm(b)
        if a == b:
            return True
        n = min(len(a), len(b), PREFIX)
        return n >= PREFIX and a[:n] == b[:n]

    rows = []
    for k, v in sorted(gaps.items(), key=lambda kv: -kv[1]["n"]):
        hit = next((d for d in done if same(d, k)), None)
        rows.append({"gap": k, "n_requests": v["n"], "briefs": v["briefs"],
                     "status": "built" if hit else "open",
                     **({"resolved_by": how.get(hit, "")} if hit else {})})
    return rows


def snapshot(paths=None):
    """`{relative path: (sha256, bytes)}` for every protected file that exists.

    The bytes are kept so a violation can be reverted to exactly what was there, without consulting
    git — which is the point: the index may have moved underneath us.
    """
    snap = {}
    for rel in (paths or PROTECTED):
        p = REPO / rel
        if p.is_file():
            b = p.read_bytes()
            snap[rel] = (hashlib.sha256(b).hexdigest(), b)
    return snap


def protected_changed(before=None):
    """Which protected files differ from `before` (or from git, if no snapshot was taken).

    Returns a list of short descriptions, empty when nothing protected moved.
    """
    if before is None:
        try:
            out = subprocess.check_output(["git", "-C", str(REPO), "status", "--porcelain"] + PROTECTED,
                                          text=True)
            return [l.strip() for l in out.splitlines() if l.strip()]
        except subprocess.CalledProcessError:
            return []
    now_ = snapshot(list(before))
    out = []
    for rel, (h, _) in before.items():
        cur = now_.get(rel)
        if cur is None:
            out.append(f"deleted {rel}")
        elif cur[0] != h:
            out.append(f"modified {rel}")
    return out


def revert_protected(before, which=None):
    """Write the recorded bytes back. Returns the paths actually restored."""
    done = []
    for rel in (which or list(before)):
        h, b = before[rel]
        p = REPO / rel
        if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest() != h:
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(b)
            done.append(rel)
    return done


def build(min_requests, model=None):
    rows = [r for r in collect() if r["status"] == "open" and r["n_requests"] >= min_requests]
    if not rows:
        print(f"no open capability gap requested on >= {min_requests} briefs")
        return None
    gaps = "\n".join(f"- {r['gap']}  (requested on {r['n_requests']} briefs: {', '.join(r['briefs'][:4])})"
                     for r in rows[:8])
    head = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True).strip()
    guard = snapshot()
    res = run_agent(PROMPT.format(repo=REPO, gaps=gaps, protected=", ".join(PROTECTED)),
                    role="plan", task="capability-build", model=model, timeout_min=40)
    violated = protected_changed(guard)
    if violated:
        restored = revert_protected(guard)
        journal(event="capability", ok=False, reason="touched protected files", files=violated,
                restored=restored, model=res.get("model"))
        print(f"REFUSED: builder modified protected files {violated}; restored {restored}")
        return None
    st = jload(STATE) or {"built": [], "history": []}
    st["built"].append(rows[0]["gap"])
    st["history"].append({"gap": rows[0]["gap"], "at": now(), "model": res.get("model"),
                          "log": res.get("log"), "head_before": head,
                          "n_protected": len(guard)})
    STATE.write_text(json.dumps(st, indent=2, ensure_ascii=False))
    journal(event="capability", ok=res.get("ok"), gap=rows[0]["gap"], model=res.get("model"))
    print(f"builder ran for: {rows[0]['gap']}")
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["list", "build"])
    ap.add_argument("--min-requests", type=int, default=2)
    ap.add_argument("--model")
    a = ap.parse_args()
    if a.cmd == "list":
        rows = collect()
        print(json.dumps(rows, indent=1) if rows else "no capability gaps reported yet")
    else:
        build(a.min_requests, a.model)
