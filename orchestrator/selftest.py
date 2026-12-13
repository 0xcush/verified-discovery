#!/usr/bin/env python3
"""Run every test suite, record what actually happened, and make a regression visible.

Why this exists. The improvement loop writes code: `capability.build()` adds modules to `lib/`, the
lessons loop rewrites guidance, and briefs are gated by `verify.py`. Nothing in that loop ever ran the
tests. A self-modifying system whose own regression suite is never executed is relying on the person
watching it, and the point of the four timers is that nobody has to.

It also replaces a static count. `dashboard/build.py` published a test-case total derived by grepping
for `check(` and `assert` across a hardcoded list of eight files, which was wrong twice over: suites
added later went uncounted, and grepping for asserts over-counts every one inside a loop or a helper —
it read 1145 where the suites themselves report 338. The only honest number is the one the run produces,
so this writes it to runs/tests.json and the dashboard reads that, with the timestamp of the run it came
from.

  selftest.py                 # run everything, write runs/tests.json, exit non-zero if anything failed
  selftest.py --quiet         # same, only the summary line
"""
import argparse, json, re, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PY = REPO / ".venv" / "bin" / "python"
OUT = REPO / "runs" / "tests.json"
# Generous: the slowest suites do real network-cached work, and the box is shared with live workers.
PER_SUITE_TIMEOUT_S = 300

# Both idioms in use. A suite prints either "N passed, M failed" or "N/M passed".
PAT_PF = re.compile(r"(\d+)\s+passed,\s+(\d+)\s+failed")
PAT_SLASH = re.compile(r"(\d+)\s*/\s*(\d+)\s+passed")


def parse(stdout):
    """(passed, failed) from a suite's own summary, or None if it printed neither."""
    m = None
    for m_ in PAT_PF.finditer(stdout):
        m = m_
    if m:
        return int(m.group(1)), int(m.group(2))
    m = None
    for m_ in PAT_SLASH.finditer(stdout):
        m = m_
    if m:
        passed, total = int(m.group(1)), int(m.group(2))
        return passed, max(0, total - passed)
    return None


def run_one(path, timeout_s=PER_SUITE_TIMEOUT_S):
    t0 = time.time()
    try:
        p = subprocess.run([str(PY), str(path)], cwd=REPO, capture_output=True, text=True, timeout=timeout_s)
        out, code, timed_out = p.stdout + p.stderr, p.returncode, False
    except subprocess.TimeoutExpired as e:
        out = ((e.stdout or b"").decode(errors="replace") if isinstance(e.stdout, bytes) else (e.stdout or "")) \
              + ((e.stderr or b"").decode(errors="replace") if isinstance(e.stderr, bytes) else (e.stderr or ""))
        code, timed_out = -9, True
    counts = parse(out)
    try:
        name = str(path.relative_to(REPO))
    except ValueError:                      # a suite outside the repo, e.g. a test fixture
        name = str(path)
    rec = {"suite": name, "exit": code, "timed_out": timed_out,
           "duration_s": round(time.time() - t0, 1)}
    if counts is None:
        # A suite that prints no summary is not a passing suite. Reporting it as zero-of-zero would let
        # a crash on import read as "nothing to do", which is the failure this whole file exists to stop.
        rec.update(passed=0, failed=0, ok=False, why="no summary line in the output",
                   tail=out[-600:])
    else:
        passed, failed = counts
        rec.update(passed=passed, failed=failed, ok=(code == 0 and failed == 0))
        if not rec["ok"]:
            rec["tail"] = out[-600:]
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--timeout-s", type=int, default=PER_SUITE_TIMEOUT_S)
    a = ap.parse_args()

    suites = sorted((REPO / "tests").glob("test_*.py"))
    results = []
    for f in suites:
        r = run_one(f, a.timeout_s)
        results.append(r)
        if not a.quiet:
            flag = "ok  " if r["ok"] else "FAIL"
            note = "" if r["ok"] else f'   <- {r.get("why") or str(r["failed"]) + " failed"}'
            print(f'  {flag} {r["suite"]:34} {r["passed"]:4} passed  {r["duration_s"]:6.1f}s{note}')

    passed = sum(r["passed"] for r in results)
    failed = sum(r["failed"] for r in results)
    broken = [r["suite"] for r in results if not r["ok"]]
    doc = {"at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
           "n_suites": len(results), "passed": passed, "failed": failed,
           "ok": not broken, "broken": broken, "suites": results}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(doc, indent=2) + "\n")

    sys.path.insert(0, str(REPO / "orchestrator"))
    try:
        from common import journal
        journal(event="selftest", role="orchestrator", passed=passed, failed=failed,
                n_suites=len(results), ok=not broken, broken=broken)
    except Exception as e:                      # never let reporting break the result
        print("selftest journal failed:", e)

    print(f"\n{passed} passed, {failed} failed across {len(results)} suites"
          + (f" — broken: {', '.join(broken)}" if broken else ""))
    return 1 if broken else 0


if __name__ == "__main__":
    sys.exit(main())
