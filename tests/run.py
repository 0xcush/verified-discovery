#!/usr/bin/env python3
"""Run every test file and report which passed, which failed and which need the data APIs.

Each file under tests/ is a plain script that exits non-zero on failure, so this runs them one by one in
a subprocess. By default it sets BIO_OFFLINE=1 (lib/bio/offline.py): a test that needs a live request
stops at the first one with OfflineCacheMiss and is reported as needing the network instead of retrying
for minutes. With a warm data/cache those tests replay and run like the rest.

    python tests/run.py               # offline, every file
    python tests/run.py verify http   # only files whose name contains one of these words
    python tests/run.py --online      # let tests reach the APIs
"""
import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

TESTS = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("only", nargs="*", help="run only files whose name contains one of these")
    ap.add_argument("--online", action="store_true", help="do not set BIO_OFFLINE")
    ap.add_argument("--timeout", type=int, default=600, help="seconds per file (default 600)")
    args = ap.parse_args()

    files = sorted(f for f in TESTS.glob("test_*.py") if not args.only or any(w in f.stem for w in args.only))
    env = dict(os.environ)
    if args.online:
        env.pop("BIO_OFFLINE", None)
    else:
        env["BIO_OFFLINE"] = "1"

    results = {"pass": [], "fail": [], "network": []}
    width = max((len(f.stem) for f in files), default=0)
    for f in files:
        t0 = time.monotonic()
        try:
            p = subprocess.run([sys.executable, str(f)], cwd=TESTS.parent, env=env, capture_output=True,
                               text=True, timeout=args.timeout)
            out, code = p.stdout + p.stderr, p.returncode
        except subprocess.TimeoutExpired as e:
            out, code = f"{e.stdout or ''}{e.stderr or ''}\ntimed out after {args.timeout}s", -1
        dt = time.monotonic() - t0
        if code == 0:
            kind = "pass"
        elif "OfflineCacheMiss" in out:
            kind = "network"
        else:
            kind = "fail"
        results[kind].append(f.stem)
        last = next((ln.strip() for ln in reversed(out.splitlines()) if ln.strip()), "")
        label = {"pass": "ok", "fail": "FAIL", "network": "needs network"}[kind]
        print(f"{f.stem:<{width}}  {label:<13} {dt:6.1f}s  {last[:80] if kind != 'network' else ''}")
        if kind == "fail":
            print("    " + "\n    ".join(out.strip().splitlines()[-15:]))

    print(f"\n{len(results['pass'])} passed, {len(results['fail'])} failed, "
          f"{len(results['network'])} need the data APIs (run with --online or a warm data/cache)")
    sys.exit(1 if results["fail"] else 0)


if __name__ == "__main__":
    main()
