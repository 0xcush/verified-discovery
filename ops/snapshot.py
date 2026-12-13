#!/usr/bin/env python3
"""Capture the state of the system at one instant, as data and as prose.

  .venv/bin/python ops/snapshot.py --label 2026-10-17-pause

Why this exists. The system rewrites itself continuously: briefs are re-run, manuscripts are rebuilt from
whatever their briefs now say, the dashboard regenerates, and the backlog mutates under four systemd
timers. That is the point of it, and it means "the state of the system" is not a thing you can describe
from memory an hour later -- a paper or a diagram written against a remembered state is wrong by the time
it is read. So the state is captured by code, from the same files the running system reads, and the
capture is committed.

What it deliberately does NOT do: it does not stop anything, and it does not interpret. It records
counts, statuses, gate verdicts, process liveness and git position. Judgement belongs in the prose
document that cites it, which names this file's output as its source.

Two honesty rules, both learned from defects in this repository:

* **A missing record is never a zero.** A brief with no `review.json` has no score; it does not have a
  score of 0. Absences are counted as absences and named.
* **A snapshot of a moving system must say that it was moving.** `processes` records what was still
  running at capture time, so a reader can tell whether the numbers were taken at rest.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))
from paper.evidence import usable_score  # noqa: E402

TIMERS = ("bio-cycle", "bio-sweep", "bio-warm", "bio-rescue")


def jload(p):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return None


def sh(*cmd) -> str:
    try:
        return subprocess.check_output(cmd, cwd=REPO, text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return ""


def git_state() -> dict:
    dirty = [l for l in sh("git", "status", "--porcelain").splitlines() if l.strip()]
    return {
        "commit": sh("git", "rev-parse", "HEAD"),
        "short": sh("git", "rev-parse", "--short", "HEAD"),
        "branch": sh("git", "rev-parse", "--abbrev-ref", "HEAD"),
        "subject": sh("git", "log", "-1", "--format=%s"),
        "committed_at": sh("git", "log", "-1", "--format=%cI"),
        "upstream_diff": sh("git", "rev-list", "--left-right", "--count", "HEAD...@{u}") or "no upstream",
        "n_dirty_paths": len(dirty),
        "dirty_paths": sorted(l[3:] for l in dirty)[:80],
    }


def code_inventory() -> dict:
    out = {}
    for name, rel in [("data_clients", "lib/bio"), ("compute_layer", "lib/biotech"),
                      ("brief_helpers", "lib/latam"), ("paper_layer", "lib/paper"),
                      ("orchestrator", "orchestrator"), ("dashboard", "dashboard"),
                      ("tests", "tests"), ("ops", "ops")]:
        d = REPO / rel
        files = [p for p in d.rglob("*.py") if "__pycache__" not in p.parts] if d.is_dir() else []
        out[name] = {"path": rel, "n_files": len(files),
                     "n_lines": sum(len(p.read_text(errors="replace").splitlines()) for p in files),
                     "modules": sorted(p.stem for p in files if p.stem != "__init__")}
    return out


def gate_definitions() -> dict:
    """The checks each gate actually runs, read from the source rather than from any document."""
    vtext = (REPO / "orchestrator" / "verify.py").read_text()
    m = re.search(r"CHECKS\s*=\s*\[(.*?)\]", vtext, re.S)
    brief_checks = re.findall(r'\(\s*"([a-z_]+)"', m.group(1)) if m else []
    ptext = (REPO / "lib" / "paper" / "verify.py").read_text()
    paper_checks = re.findall(r'Check\(\s*"([a-z_]+)"', ptext)
    seen, paper = set(), []
    for c in paper_checks:            # keep source order, drop duplicates
        if c not in seen:
            seen.add(c); paper.append(c)
    return {"brief_verifier": {"n": len(brief_checks), "checks": brief_checks},
            "paper_gate": {"n": len(paper), "checks": paper},
            "max_revisions": int(os.environ.get("BIO_MAX_REVISIONS", "2"))}


def briefs_state() -> dict:
    rows = []
    for d in sorted((REPO / "briefs").iterdir()):
        if not d.is_dir() or not (d / "result.json").is_file():
            continue
        res, ver, rep = jload(d / "result.json") or {}, jload(d / "verification.json"), jload(d / "replication.json")
        scores, n_invalid = [], 0
        for f in ("review.json", "review2.json"):
            r = jload(d / f)
            sc, why = usable_score(r)
            if sc is not None:
                scores.append(sc)
            elif why == "review_invalid":
                n_invalid += 1     # a crashed reviewer: counted as absent, never as a score of 0
        rows.append({
            "slug": d.name, "status": res.get("status"), "confidence": res.get("confidence"),
            "n_findings": len(res.get("key_findings") or []),
            "preregistered": (d / "prereg.json").is_file(),
            # None, never False: an absent record is not a failed one.
            "verify_passed": None if ver is None else bool(ver.get("passed")),
            "failed_checks": [] if ver is None else
                             [c["name"] for c in ver.get("checks", []) if not c.get("passed")],
            "replication_ok": None if rep is None else bool(rep.get("ok")),
            "replication_inconclusive": None if rep is None else bool(rep.get("inconclusive")),
            "n_reviews": len(scores),
            "n_invalid_reviews": n_invalid,
            "mean_score": (sum(scores) / len(scores)) if scores else None,
            "reviewer_spread": (max(scores) - min(scores)) if len(scores) >= 2 else None,
        })
    ver_known = [r for r in rows if r["verify_passed"] is not None]
    rep_known = [r for r in rows if r["replication_ok"] is not None]
    scored = [r for r in rows if r["mean_score"] is not None]
    pairs = [r for r in rows if r["reviewer_spread"] is not None]
    return {
        "n_with_result": len(rows),
        "status": dict(Counter(r["status"] for r in rows)),
        "n_findings_total": sum(r["n_findings"] for r in rows),
        "n_preregistered": sum(1 for r in rows if r["preregistered"]),
        "verifier": {"n_known": len(ver_known), "n_passed": sum(1 for r in ver_known if r["verify_passed"]),
                     "most_failed": dict(Counter(c for r in ver_known for c in r["failed_checks"]).most_common(8))},
        "replication": {"n_known": len(rep_known), "n_ok": sum(1 for r in rep_known if r["replication_ok"]),
                        "n_inconclusive": sum(1 for r in rep_known if r["replication_inconclusive"])},
        "review": {"n_scored": len(scored), "n_unscored": len(rows) - len(scored),
                   "mean_of_means": round(sum(r["mean_score"] for r in scored) / len(scored), 3) if scored else None,
                   "n_with_two_reviews": len(pairs),
                   "mean_abs_disagreement": round(sum(r["reviewer_spread"] for r in pairs) / len(pairs), 3) if pairs else None,
                   "max_disagreement": max((r["reviewer_spread"] for r in pairs), default=None)},
        "briefs": rows,
    }


def backlog_state() -> dict:
    b = jload(REPO / "queue" / "backlog.json") or {"tasks": []}
    tasks = b["tasks"]
    mx = int(os.environ.get("BIO_MAX_REVISIONS", "2"))
    # A brief at `revise` with revisions >= MAX_REVISIONS is excluded by sweep()'s candidate filter and
    # nothing resets the counter, so it is terminal while displaying as in-progress. Counted explicitly
    # because that is the kind of state a snapshot exists to make visible.
    stuck = [t["slug"] for t in tasks
             if t.get("status") == "revise" and (t.get("revisions") or 0) >= mx]
    return {"n_tasks": len(tasks), "status": dict(Counter(t.get("status") for t in tasks)),
            "max_revisions": mx, "n_terminal_revise": len(stuck), "terminal_revise": sorted(stuck),
            "n_operator_notes": sum(1 for t in tasks if t.get("operator_note")
                                    and not t.get("operator_note_cleared"))}


def papers_state() -> dict:
    sys.path.insert(0, str(REPO / "lib"))
    try:
        from paper.index import collect
    except Exception as e:
        return {"unavailable": f"{type(e).__name__}: {e}"}
    d = collect()
    return {"totals": d["totals"],
            "papers": [{k: r[k] for k in ("slug", "stage", "n_briefs", "built", "score", "n_scored",
                                          "n_words", "n_facts", "n_refs", "n_figures", "gate_passed",
                                          "n_critical", "evidence_at", "built_at", "venue")}
                       for r in d["papers"]]}


def site_state() -> dict:
    site = REPO / "dashboard" / "site"
    pages = sorted(p.relative_to(site).as_posix() for p in site.rglob("*.html")) if site.is_dir() else []
    return {"exists": site.is_dir(), "n_pages": len(pages),
            "top_level": [p for p in pages if "/" not in p],
            "n_brief_pages": sum(1 for p in pages if p.startswith("briefs/")),
            "n_paper_pages": sum(1 for p in pages if p.startswith("papers/")),
            "deploy": "ops/deploy.sh -> vercel project bio-latam (password-protected)"}


def runtime_state() -> dict:
    """What was still alive at capture time, and whether the autonomous loops were armed."""
    ps = sh("ps", "-eo", "pid,etimes,args")
    procs = []
    for line in ps.splitlines()[1:]:
        parts = line.strip().split(None, 2)
        if len(parts) < 3:
            continue
        pid, etimes, args = parts
        if re.search(r"orchestrator/(cycle|warm|rescue)\.py|briefs/[^ ]+/analysis\.py|cursor-agent", args):
            procs.append({"pid": int(pid), "age_s": int(etimes), "cmd": args[:150]})
    timers = {}
    for t in TIMERS:
        timers[t] = {
            "timer_active": sh("systemctl", "--user", "is-active", f"{t}.timer") or "unknown",
            "timer_enabled": sh("systemctl", "--user", "is-enabled", f"{t}.timer") or "unknown",
            "service_active": sh("systemctl", "--user", "is-active", f"{t}.service") or "unknown",
        }
    return {"processes": procs, "n_processes": len(procs), "timers": timers,
            "note": "timer_enabled=enabled with timer_active=inactive means paused by hand but armed "
                    "to resume on reboot",
            "load_avg": os.getloadavg(), "cache_entries": sum(1 for _ in (REPO / "data" / "cache").rglob("*")
                                                              if (REPO / "data" / "cache").is_dir())}


def journal_state() -> dict:
    p = REPO / "runs" / "journal.jsonl"
    if not p.is_file():
        return {"exists": False}
    rows = [json.loads(l) for l in p.read_text().splitlines() if l.strip()]
    # Rows written by the test suite rather than by a real run. Reported, not silently ignored: learn.py
    # and evaluate.py read this file to decide what the system changes about itself.
    fixtures = {"bad", "T", "r0", "r1", "r2", "r3", "r4"}

    def is_test_row(r):
        if "tests/" in (r.get("traceback") or "") or r.get("task") in fixtures:
            return True
        # `sweep_deadline` carries no task; its fixture signature is a skipped list of `rN` slugs. An
        # earlier version of this filter missed those and reported 40 synthetic rows where there were 80.
        sk = r.get("skipped")
        return (isinstance(sk, list) and bool(sk)
                and all(isinstance(x, str) and x[:1] == "r" and x[1:].isdigit() for x in sk))

    synthetic = [r for r in rows if is_test_row(r)]
    return {"exists": True, "n_rows": len(rows),
            "first": rows[0].get("ts") if rows else None, "last": rows[-1].get("ts") if rows else None,
            "events": dict(Counter(r.get("event") for r in rows).most_common(12)),
            "n_synthetic_rows": len(synthetic)}


def build(label: str) -> dict:
    return {
        "label": label,
        "captured_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "git": git_state(),
        "code": code_inventory(),
        "gates": gate_definitions(),
        "backlog": backlog_state(),
        "research": briefs_state(),
        "papers": papers_state(),
        "site": site_state(),
        "runtime": runtime_state(),
        "journal": journal_state(),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", default=datetime.now(timezone.utc).strftime("%Y-%m-%d"))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    snap = build(a.label)
    out = Path(a.out) if a.out else REPO / "runs" / f"snapshot-{a.label}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(snap, indent=1, default=str) + "\n")
    r, b, p = snap["research"], snap["backlog"], snap["papers"]
    shown = out.relative_to(REPO) if out.is_relative_to(REPO) else out
    print(f"snapshot {a.label} -> {shown}")
    print(f"  git {snap['git']['short']} on {snap['git']['branch']}, "
          f"{snap['git']['n_dirty_paths']} dirty path(s)")
    print(f"  code {sum(v['n_lines'] for v in snap['code'].values()):,} lines across "
          f"{sum(v['n_files'] for v in snap['code'].values())} files")
    print(f"  briefs {r['n_with_result']} with results, {r['n_findings_total']} findings; "
          f"verifier {r['verifier']['n_passed']}/{r['verifier']['n_known']}, "
          f"replication {r['replication']['n_ok']}/{r['replication']['n_known']}")
    print(f"  reviews {r['review']['n_with_two_reviews']} double-reviewed, mean disagreement "
          f"{r['review']['mean_abs_disagreement']}, max {r['review']['max_disagreement']}")
    print(f"  backlog {b['n_tasks']} tasks; {b['n_terminal_revise']} terminal at revise")
    if not p.get("unavailable"):
        print(f"  papers {p['totals']['n_papers']} registered, {p['totals']['n_built']} drafted, "
              f"{p['totals']['n_words']:,} words, {p['totals']['n_facts']} facts")
    print(f"  runtime {snap['runtime']['n_processes']} process(es) alive, load "
          f"{snap['runtime']['load_avg'][0]:.2f}")
    print(f"  journal {snap['journal']['n_rows']} rows, "
          f"{snap['journal']['n_synthetic_rows']} written by tests")
    return 0


if __name__ == "__main__":
    sys.exit(main())
