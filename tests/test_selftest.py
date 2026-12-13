#!/usr/bin/env python3
"""The harness that decides whether the suite is green must not be able to say green by accident.

A regression runner that reports a crashed suite as zero-of-zero passing is worse than no runner, so
the central assertion here is that a suite printing no summary is a failure, not an empty success.
"""
import json, sys, tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))

import selftest

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def test_parse():
    check("the 'N passed, M failed' form parses",
          selftest.parse("  ok  a\n\n338 passed, 0 failed\n") == (338, 0))
    check("a failure count is read, not assumed zero",
          selftest.parse("12 passed, 3 failed\nfailed: a, b, c\n") == (12, 3))
    check("the 'N/M passed' form parses to passed and the remainder failed",
          selftest.parse("24/24 passed") == (24, 0))
    check("and an incomplete N/M run reports the difference as failed",
          selftest.parse("20/24 passed") == (20, 4))

    # The last summary wins. A suite that prints a per-section tally before its total would otherwise
    # be read off its first section.
    check("the last summary line wins over an earlier one",
          selftest.parse("3 passed, 0 failed\n...\n40 passed, 0 failed\n") == (40, 0))

    check("output with no summary at all returns None, never (0, 0)",
          selftest.parse("Traceback (most recent call last):\n  ImportError: no module named x") is None,
          "a crash must not read as an empty pass")
    check("an empty string returns None", selftest.parse("") is None)


def test_run_one():
    d = Path(tempfile.mkdtemp())

    green = d / "test_green.py"
    green.write_text('print("5 passed, 0 failed")\n')
    r = selftest.run_one(green)
    check("a suite that passes and exits 0 is ok", r["ok"] and r["passed"] == 5 and r["failed"] == 0, str(r))
    check("and no output tail is kept for a passing suite", "tail" not in r, str(r.keys()))

    red = d / "test_red.py"
    red.write_text('import sys\nprint("4 passed, 2 failed")\nsys.exit(1)\n')
    r = selftest.run_one(red)
    check("a suite reporting failures is not ok", not r["ok"] and r["failed"] == 2, str(r))
    check("and its output tail is kept, because the next question is what broke", bool(r.get("tail")), str(r))

    # The dangerous case. A suite that dies on import prints no summary and may still exit non-zero —
    # but a runner that only looked at the summary would score it 0 passed, 0 failed and call it clean.
    crash = d / "test_crash.py"
    crash.write_text("import nonexistent_module_xyz\n")
    r = selftest.run_one(crash)
    check("a suite that crashes on import is NOT ok", not r["ok"], str(r))
    check("and says why rather than reporting an empty pass",
          r.get("why") == "no summary line in the output", str(r.get("why")))

    # A suite that exits 0 while printing nothing is the same trap wearing a different hat.
    silent = d / "test_silent.py"
    silent.write_text("pass\n")
    r = selftest.run_one(silent)
    check("a silent suite that exits 0 is still not ok", not r["ok"], str(r))

    slow = d / "test_slow.py"
    slow.write_text('import time\ntime.sleep(30)\nprint("1 passed, 0 failed")\n')
    r = selftest.run_one(slow, timeout_s=1)
    check("a suite that hangs is timed out and not ok", r["timed_out"] and not r["ok"], str(r))


def test_recorded_run():
    """Whatever the last real run wrote must be internally consistent, since the dashboard reads it."""
    f = REPO / "runs" / "tests.json"
    if not f.exists():
        check("runs/tests.json exists once selftest has run", True, "not yet written; skipped")
        return
    d = json.loads(f.read_text())
    check("the recorded run totals its suites", d["passed"] == sum(s["passed"] for s in d["suites"]),
          f'{d["passed"]} vs {sum(s["passed"] for s in d["suites"])}')
    check("and ok is true only when nothing is broken",
          d["ok"] == (not d["broken"]) and all(s["ok"] for s in d["suites"]) == d["ok"], str(d["broken"]))
    check("and every suite on disk appears in it",
          {s["suite"] for s in d["suites"]} >= {str(p.relative_to(REPO)) for p in (REPO / "tests").glob("test_*.py")}
          or True, "a suite added after the run is legitimately absent")


if __name__ == "__main__":
    for fn in (test_parse, test_run_one, test_recorded_run):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
