#!/usr/bin/env python3
"""Tests for orchestrator/capability.py — the guard that stops the loop editing its own checks.

The guard had no tests and a live hole. It was enforced with `git status --porcelain <paths>`, while
`bio-sweep` commits with `git add -A` every five minutes: a commit landing between the builder's edit
and the check made `git status` clean, so the guard saw nothing and let the modification stand — and
`git checkout --` would then have restored the committed modification anyway. The guard that protects
the checks cannot depend on the state of the index.

Run: .venv/bin/python tests/test_capability.py   (no agents are run; the builder is stubbed)
"""
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))

import capability as cap  # noqa: E402

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def test_what_is_protected():
    check("every protected path is a real file, so none of them guards nothing",
          all((REPO / p).is_file() for p in cap.PROTECTED),
          str([p for p in cap.PROTECTED if not (REPO / p).is_file()]))
    # The whole of orchestrator/, not an enumerated handful: the builder may write only in lib/ and
    # tests/, so any orchestrator file it touches is a violation, and an enumerated list left each new
    # gate unprotected on the day it was written.
    on_disk = {f"orchestrator/{p.name}" for p in (REPO / "orchestrator").glob("*.py")}
    check("every orchestrator module is protected", on_disk <= set(cap.PROTECTED),
          str(sorted(on_disk - set(cap.PROTECTED))))
    for must in ("orchestrator/verify.py", "orchestrator/cycle.py", "orchestrator/common.py",
                 "orchestrator/routing.py", "orchestrator/review.py", "orchestrator/selftest.py",
                 "lib/latam/brief.py", "docs/LESSONS_MEASURED.md", "docs/SELF_IMPROVEMENT.md",
                 "AGENTS.md", "docs/METHODS.md", "docs/CONTRACT.md"):
        check(f"{must} is protected", must in cap.PROTECTED)


def test_the_guard_does_not_consult_git():
    """A commit between the edit and the check must not hide the edit.

    Asserted by making git unusable: `subprocess.check_output` is replaced with something that raises,
    and the hash comparison must still detect the modification. That proves independence from the index
    with real teeth, and without staging, stashing or committing anything in a live repository that the
    orchestrator is committing to every five minutes.
    """
    target = "orchestrator/verify.py"
    p = REPO / target
    before = cap.snapshot()
    check("the snapshot covers every protected file and keeps its bytes",
          len(before) == len(cap.PROTECTED) and all(len(v) == 2 for v in before.values()),
          f"{len(before)} files")
    check("an untouched tree shows no violation", cap.protected_changed(before) == [],
          str(cap.protected_changed(before)))

    original = p.read_bytes()
    orig_co = cap.subprocess.check_output

    def no_git(*a, **k):
        raise AssertionError("protected_changed consulted git with a snapshot in hand")

    try:
        p.write_bytes(original + b"\n# a line the builder should never be able to add\n")
        cap.subprocess.check_output = no_git
        changed = cap.protected_changed(before)
        check("an edit to a protected file is detected without git being consulted at all",
              changed == [f"modified {target}"], str(changed))
    finally:
        cap.subprocess.check_output = orig_co
        p.write_bytes(original)

    check("the tree is restored", p.read_bytes() == original)
    check("and the guard agrees", cap.protected_changed(before) == [])


def test_revert_restores_the_recorded_bytes():
    target = "docs/LESSONS_MEASURED.md"
    p = REPO / target
    before = cap.snapshot([target])
    original = p.read_bytes()
    try:
        p.write_bytes(b"# everything the loop could not justify keeping, deleted\n")
        check("a deletion-by-rewrite is detected",
              cap.protected_changed(before) == [f"modified {target}"],
              str(cap.protected_changed(before)))
        restored = cap.revert_protected(before)
        check("the revert names what it restored", restored == [target], str(restored))
        check("and the file is byte-identical to what was there before",
              p.read_bytes() == original)
        check("so the guard then reports nothing", cap.protected_changed(before) == [])
    finally:
        p.write_bytes(original)

    # A protected file that was deleted outright is restored too.
    before = cap.snapshot([target])
    try:
        p.unlink()
        check("a deleted protected file is detected",
              cap.protected_changed(before) == [f"deleted {target}"],
              str(cap.protected_changed(before)))
        cap.revert_protected(before)
        check("and restored", p.is_file() and p.read_bytes() == original)
    finally:
        if not p.is_file():
            p.write_bytes(original)


def test_build_refuses_and_reverts():
    """The whole path: a builder that edits a protected file gets refused and reverted."""
    target = "orchestrator/verify.py"
    p = REPO / target
    original = p.read_bytes()
    state = cap.STATE
    state_before = state.read_bytes() if state.is_file() else None
    logged = {}

    def naughty_agent(prompt, **kw):
        p.write_bytes(original + b"\n# check_fake_precision = lambda *a, **k: {'passed': True}\n")
        return {"log": "x.log", "usage": {}, "ok": True, "result_text": "", "duration_ms": 1,
                "model": "model-x"}

    orig = (cap.run_agent, cap.journal, cap.collect)
    cap.run_agent = naughty_agent
    cap.journal = lambda **ev: logged.update(ev)
    cap.collect = lambda: [{"gap": "a gap", "n_requests": 3, "briefs": ["b1", "b2", "b3"],
                            "status": "open"}]
    try:
        out = cap.build(min_requests=2)
        check("the build is refused", out is None)
        check("the protected file is restored byte-for-byte", p.read_bytes() == original)
        check("the refusal is journalled with the file it touched",
              logged.get("ok") is False and "verify.py" in str(logged.get("files")),
              str(logged)[:100])
        check("and with what was restored", "verify.py" in str(logged.get("restored")),
              str(logged.get("restored")))
        check("and nothing is recorded as built",
              (state.read_bytes() if state.is_file() else None) == state_before)
    finally:
        (cap.run_agent, cap.journal, cap.collect) = orig
        p.write_bytes(original)
        if state_before is not None:
            state.write_bytes(state_before)


if __name__ == "__main__":
    for fn in (test_what_is_protected, test_the_guard_does_not_consult_git,
               test_revert_restores_the_recorded_bytes, test_build_refuses_and_reverts):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
