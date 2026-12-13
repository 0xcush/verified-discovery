"""papers CLI:  .venv/bin/python -m paper.cli {list,build,pdf,verify,status,candidates,index,rank}"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .build import PAPERS, REPO, build_paper, load_entry


def _slugs():
    return sorted(p.name for p in PAPERS.iterdir() if (p / "paper.json").is_file()) if PAPERS.is_dir() else []


def cmd_list(_):
    rows = []
    for s in _slugs():
        d = load_entry(s)
        v = PAPERS / s / "build" / "verification.json"
        rep = json.loads(v.read_text()) if v.is_file() else {}
        rows.append((s, d.get("stage", "?"), len(d.get("briefs") or []),
                     rep.get("submittable"), rep.get("n_critical_failed"), d.get("venue_target") or "-"))
    w = max([len(r[0]) for r in rows] + [4])
    print(f"{'paper'.ljust(w)}  stage       briefs  submittable  crit  venue")
    for r in rows:
        print(f"{r[0].ljust(w)}  {str(r[1])[:10]:10}  {r[2]:6}  {str(r[3]):11}  {str(r[4]):4}  {r[5]}")
    print(f"\n{len(rows)} paper(s)")


def cmd_build(a):
    targets = [a.slug] if a.slug else _slugs()
    fails = 0
    for s in targets:
        # A registered paper with no manuscript yet is the normal state of the pipeline, not an error.
        # Printing FAIL for it buries the one line that means something went wrong.
        if not (PAPERS / s / "manuscript.md").is_file():
            d = load_entry(s)
            why = "; ".join(d.get("blocked_on") or []) or f"{len(d.get('briefs') or [])} briefs ready"
            print(f"todo  {s}: not drafted ({d.get('stage', '?')}) -- {why[:110]}")
            continue
        try:
            rec = build_paper(s, accept_drift=getattr(a, 'accept_drift', False))
        except Exception as e:
            fails += 1
            print(f"FAIL  {s}: {type(e).__name__}: {e}")
            continue
        r = rec["verification"]
        p = rec["provenance"]
        flag = "ok  " if r["submittable"] else "GATE"
        print(f"{flag}  {s}: {p['n_words']} words, {p['n_facts_resolved']} facts from "
              f"{p['n_briefs']} briefs, {p['bibliography']['n_entries']} refs, "
              f"{p['n_figures']} figs, {p['n_tables']} tables "
              f"-- critical={r['n_critical_failed']} major={r['n_major_failed']}")
        for c in r["checks"]:
            if not c["passed"]:
                print(f"        {c['severity']:8} {c['name']}: {c['detail']}")
                for f in c["flagged"][:6]:
                    print(f"            - {json.dumps(f, default=str)[:170]}")
    return 1 if fails else 0


def cmd_pdf(a):
    """Compile drafted papers that pass the gate. A paper failing its gate gets no PDF: the PDF is
    the thing that leaves the building, and it must not exist for a draft the gate rejected."""
    from .pdf import PdfError, compile_pdf
    fails = 0
    for s in ([a.slug] if a.slug else _slugs()):
        v = PAPERS / s / "build" / "verification.json"
        if not v.is_file():
            print(f"todo  {s}: not built"); continue
        if not json.loads(v.read_text()).get("submittable"):
            fails += 1; print(f"GATE  {s}: verification not submittable, no PDF"); continue
        try:
            r = compile_pdf(s)
        except PdfError as e:
            fails += 1; print(f"FAIL  {e}"); continue
        print(f"ok    {s}: {r['pages']} pages, {r['bytes'] // 1024} KiB -> {Path(r['pdf']).relative_to(REPO)}")
    return 1 if fails else 0


def cmd_verify(a):
    s = a.slug
    f = PAPERS / s / "build" / "verification.json"
    if not f.is_file():
        print(f"{s}: not built yet"); return 1
    print(json.dumps(json.loads(f.read_text()), indent=1))
    return 0


def cmd_status(_):
    out = {}
    for s in _slugs():
        v = PAPERS / s / "build" / "verification.json"
        pr = PAPERS / s / "build" / "provenance.json"
        out[s] = {"verification": json.loads(v.read_text()) if v.is_file() else None,
                  "provenance": json.loads(pr.read_text()) if pr.is_file() else None}
    print(json.dumps(out, indent=1, default=str)[:12000])
    return 0


def cmd_candidates(_):
    """Which briefs are quotable right now, and which are not, and why."""
    from .facts import FactIndex, FactError
    rows = []
    for d in sorted((REPO / "briefs").iterdir()):
        if d.name.startswith("_") or not (d / "result.json").is_file():
            continue
        try:
            FactIndex([d.name]); rows.append((d.name, "quotable", ""))
        except FactError as e:
            try:
                FactIndex([d.name], require_replication=False)
                rows.append((d.name, "needs-replication", str(e).split(".")[0][:70]))
            except FactError as e2:
                rows.append((d.name, "blocked", str(e2).split(".")[0][:70]))
    w = max(len(r[0]) for r in rows)
    for st in ("quotable", "needs-replication", "blocked"):
        g = [r for r in rows if r[1] == st]
        print(f"\n== {st} ({len(g)})")
        for r in g:
            print(f"   {r[0].ljust(w)}  {r[2]}")
    return 0


def cmd_index(a):
    """Write the sortable index page, generated from the registry and the briefs' own records."""
    from .index import collect, render_index
    d = collect()
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(render_index(d))
    t = d["totals"]
    print(f"wrote {out}  ({t['n_papers']} papers, {t['n_built']} drafted, {t['n_findings']} findings, "
          f"{t['n_scored']} scored, {t['n_unscored']} unscored)")
    return 0


def cmd_rank(a):
    """The same ranking the page offers, in the terminal -- so the sort can be checked without a browser."""
    from .index import collect
    d = collect()
    key = {"score": "score", "evidence": "evidence_at", "built": "built_at"}[a.by]
    # Unranked rows are listed separately rather than sorted as a zero or as the epoch: an unreviewed
    # paper is not a rejected one, and sorting it as 0.0 would make the ranking one of review coverage.
    ranked = [r for r in d["papers"] if r.get(key) is not None]
    held = [r for r in d["papers"] if r.get(key) is None]
    ranked.sort(key=(lambda r: (-r["score"], -r["n_scored"], r["slug"])) if a.by == "score"
                else (lambda r: (r[key], r["slug"])), reverse=(a.by != "score"))
    w = max((len(r["slug"]) for r in d["papers"]), default=10)
    print(f"== ranked by {a.by} ({len(ranked)} of {len(d['papers'])})")
    for r in ranked:
        sc = "  --  " if r["score"] is None else f"{r['score']:5.2f}"
        cov = f"{r['n_scored']}/{r['n_briefs']}"
        split = "" if (r["max_reviewer_spread"] or 0) < 4 else f"  reviewers split by {r['max_reviewer_spread']}"
        # To the minute: every brief in this corpus was last measured on the same day, so a date-only
        # column makes a strict ordering look arbitrary.
        def when(v):
            return (v or "--").replace("T", " ")[:16]
        print(f"   {r['slug'].ljust(w)}  score {sc} over {cov:>5s}  "
              f"evidence {when(r['evidence_at']):16s}  built {when(r['built_at']):16s}"
              f"  {r['stage']}{split}")
    for r in held:
        print(f"   {r['slug'].ljust(w)}  NOT RANKED: {r.get('score_absent_reason') or 'no ' + key}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="paper.cli")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list").set_defaults(fn=cmd_list)
    b = sub.add_parser("build"); b.add_argument("slug", nargs="?")
    # Re-baseline the fact lock after a human has re-read every sentence whose quoted number moved.
    # Never use it to clear `fact_lock` (a token now quoting a different finding): re-point the token.
    b.add_argument("--accept-drift", action="store_true")
    b.set_defaults(fn=cmd_build)
    pd = sub.add_parser("pdf"); pd.add_argument("slug", nargs="?"); pd.set_defaults(fn=cmd_pdf)
    v = sub.add_parser("verify"); v.add_argument("slug"); v.set_defaults(fn=cmd_verify)
    sub.add_parser("status").set_defaults(fn=cmd_status)
    sub.add_parser("candidates").set_defaults(fn=cmd_candidates)
    i = sub.add_parser("index"); i.add_argument("--out", default=str(REPO / "papers" / "index.html"))
    i.set_defaults(fn=cmd_index)
    r = sub.add_parser("rank"); r.add_argument("--by", choices=("score", "evidence", "built"),
                                               default="score")
    r.set_defaults(fn=cmd_rank)
    a = ap.parse_args(argv)
    return a.fn(a) or 0


if __name__ == "__main__":
    sys.exit(main())
