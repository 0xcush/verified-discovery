"""Build one paper: resolve facts, render LaTeX/HTML/BibTeX, gate it, write the record.

Generated output goes to `papers/<slug>/build/` and is rewritten wholesale on every build, so nothing
there is ever hand-edited -- the same rule as a brief's `result.json`. The two hand-written files are
`paper.json` (the registry entry) and `manuscript.md` (the prose).

A build never half-writes. The fact resolver raises on the first token it cannot honour, before anything
is written, so a manuscript quoting a brief that has since failed its verifier produces an error and the
previous build on disk stays intact rather than being replaced by one with a hole in it.
"""
from __future__ import annotations

import json
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path

from .bib import Bibliography
from .evidence import paper_evidence
from .facts import FactIndex, ANY_TOKEN, compare_locks
from .render import parse_blocks, resolve_figure, to_html, to_latex
from .verify import verify

REPO = Path(__file__).resolve().parents[2]
PAPERS = REPO / "papers"


def _git_commit() -> str:
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                       text=True, timeout=10).strip()
    except Exception:
        return "unknown"


def load_entry(slug: str) -> dict:
    f = PAPERS / slug / "paper.json"
    if not f.is_file():
        raise FileNotFoundError(f"{f} does not exist; a paper needs a registry entry before a build")
    doc = json.loads(f.read_text())
    doc["slug"] = doc.get("slug") or slug
    if not doc.get("title"):
        raise ValueError(f"{f}: 'title' is required")
    if doc.get("briefs") is None:
        raise ValueError(f"{f}: 'briefs' is required (use [] for a paper with no evidence yet)")
    return doc


def build_paper(slug: str, *, write: bool = True, accept_drift: bool = False) -> dict:
    doc = load_entry(slug)
    src_path = PAPERS / slug / "manuscript.md"
    if not src_path.is_file():
        raise FileNotFoundError(f"{src_path} does not exist")
    source = src_path.read_text()
    if not doc["briefs"]:
        raise ValueError(f"{slug}: has a manuscript but no contributing briefs. A paper quotes verified "
                         f"briefs; add them to paper.json, or the manuscript has no evidence behind it.")

    require_rep = bool(doc.get("require_replication", True))
    fi = FactIndex(doc["briefs"], require_replication=require_rep)

    # Resolve the abstract and the body through the same index, so the abstract cannot carry a number
    # the body does not support.
    abstract_src = doc.get("abstract") or ""
    abstract, lock_a = fi.resolve(abstract_src)
    prose, lock_b = fi.resolve(source)
    lock = {**lock_a, **lock_b}

    # Compare against the lock the manuscript was last ACCEPTED against, not against itself. Until this was
    # added, the lock was written on every build and read by nothing, so `fact_lock` compared each brief
    # with the lock just resolved from it and could never fail. `accept_drift` is the re-baseline a human
    # gives after re-reading the sentences whose numbers moved -- the snapshot-test pattern.
    lock_path = PAPERS / slug / "build" / "facts.lock.json"
    try:
        prev_lock = json.loads(lock_path.read_text()) if lock_path.is_file() else None
    except Exception:
        prev_lock = None                     # an unreadable lock is treated as a first build, and says so
    moved_claim, moved_value = compare_locks(None if accept_drift else prev_lock, lock)
    rendered_doc = dict(doc, abstract=abstract,
                        date=doc.get("date") or datetime.now(timezone.utc).strftime("%d %B %Y"))

    blocks = parse_blocks(prose)
    out_dir = PAPERS / slug / "build"
    fig_dir = out_dir / "figures"
    for b in blocks:
        if b.kind == "fig":
            p = resolve_figure(b.payload["src"], fi.slugs)
            b.payload["_abs"] = str(p)
            b.payload["_path"] = f"figures/{p.parent.parent.name}-{p.name}"
            b.payload["_rel"] = b.payload["_path"]

    bib = Bibliography(fi, resolve_venues=bool(doc.get("resolve_venues", True)))
    tex = to_latex(rendered_doc, blocks, bib_name="references")

    words = len([w for w in ANY_TOKEN.sub("0", prose).split() if any(c.isalpha() for c in w)])
    # Reviewer scores and measurement dates for the contributing briefs. Recorded here so the index can
    # rank papers without re-reading 45 brief directories, and so a build is a dated snapshot of what the
    # evidence looked like. Both quantities are three-valued; see paper/evidence.py.
    ev = paper_evidence(fi.slugs)
    provenance = {
        "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "git_commit": _git_commit(),
        "n_briefs": len(fi.slugs),
        "briefs": {s: {"verify": fi.gates[s]["verify"], "replication": fi.gates[s]["replication"],
                       "confidence": fi.briefs[s].get("confidence"),
                       "status": fi.briefs[s].get("status"),
                       "score": ev["briefs"][s]["score"],
                       "n_reviews": ev["briefs"][s]["n_reviews"],
                       "reviewer_spread": ev["briefs"][s]["spread"],
                       "run_at": ev["briefs"][s]["run_at"],
                       "analysis_sha256": ((fi.briefs[s].get("capsule") or {}).get("analysis_sha256"))}
                   for s in fi.slugs},
        "evidence": {k: v for k, v in ev.items() if k != "briefs"},
        "n_facts_resolved": len(lock), "n_words": words,
        "n_figures": sum(1 for b in blocks if b.kind == "fig"),
        "n_tables": sum(1 for b in blocks if b.kind == "table"),
        "bibliography": bib.report(),
    }
    html = to_html(rendered_doc, blocks, bib, provenance)
    report = verify(rendered_doc, source, tex, blocks, fi, bib, lock, require_replication=require_rep,
                    drift={"moved_claim": moved_claim, "moved_value": moved_value,
                           "baseline": "accepted" if accept_drift else
                                       ("previous build" if prev_lock is not None else "none: first build")})

    rec = {"slug": slug, "title": doc["title"], "venue_target": doc.get("venue_target"),
           "provenance": provenance, "verification": report}

    if write:
        out_dir.mkdir(parents=True, exist_ok=True)
        # Wholesale means wholesale. Only the figures this build references are copied in, and nothing
        # removed the ones an earlier build left behind, so a figure dropped from the manuscript stayed
        # on disk -- and would be published beside the paper as though it were part of it.
        # `genomic-ancestry-representation` was carrying 6 files for 5 figures when this was found.
        if fig_dir.is_dir():
            shutil.rmtree(fig_dir)
        fig_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "main.tex").write_text(tex)
        (out_dir / "references.bib").write_text(bib.bibtex())
        (out_dir / "preview.html").write_text(html)
        # Unaccepted drift keeps the old baseline. Overwriting it would let the drift heal itself on the
        # next build, which is the failure this whole comparison exists to prevent. The fresh resolution is
        # kept beside it so the difference can be read.
        pending = out_dir / "facts.lock.pending.json"
        if (moved_claim or moved_value) and not accept_drift and prev_lock is not None:
            pending.write_text(json.dumps(lock, indent=1, sort_keys=True) + "\n")
        else:
            lock_path.write_text(json.dumps(lock, indent=1, sort_keys=True) + "\n")
            if pending.is_file():
                pending.unlink()
        (out_dir / "verification.json").write_text(json.dumps(report, indent=1) + "\n")
        (out_dir / "provenance.json").write_text(json.dumps(provenance, indent=1) + "\n")
        for b in blocks:
            if b.kind == "fig":
                shutil.copyfile(b.payload["_abs"], out_dir / b.payload["_path"])
        rec["out_dir"] = str(out_dir.relative_to(REPO) if out_dir.is_relative_to(REPO) else out_dir)
    return rec
