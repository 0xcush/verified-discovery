"""Compile a built paper to PDF with tectonic, and refuse a PDF that silently lost content.

TeX treats most content loss as a warning: a glyph the font lacks is dropped ("Missing character"),
an unknown \\cite renders as "[?]", an unresolved \\ref as "??", and the PDF is still written. Each of
those is a check that cannot fire looking like one that passed, so this module reads the engine's log
and fails on any of them. The PDF lands at `papers/<slug>/build/<slug>.pdf` (gitignored: it is
generated from main.tex, which is tracked).
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from .build import PAPERS

# Each pattern names a way the PDF can differ from main.tex while still being produced.
LOSSES = {
    "missing_glyph": re.compile(r"Missing character: There is no|could not represent character"),
    "undefined_citation": re.compile(r"Citation [`'].*?' .*undefined"),
    "undefined_reference": re.compile(r"Reference [`'].*?' .*undefined"),
    "missing_figure": re.compile(r"File [`'].*?' not found"),
}


class PdfError(RuntimeError):
    pass


def tectonic() -> str:
    exe = shutil.which("tectonic") or str(Path.home() / ".local/bin/tectonic")
    if not Path(exe).is_file():
        raise PdfError("tectonic not found on PATH or in ~/.local/bin")
    return exe


def scan(log: str) -> dict[str, list[str]]:
    """Every content-losing line in a TeX log, by kind. Empty means nothing was lost."""
    out: dict[str, list[str]] = {}
    for line in log.splitlines():
        for kind, rx in LOSSES.items():
            if rx.search(line):
                out.setdefault(kind, []).append(line.strip()[:200])
    return out


def compile_pdf(slug: str) -> dict:
    bdir = PAPERS / slug / "build"
    if not (bdir / "main.tex").is_file():
        raise PdfError(f"{slug}: no build/main.tex -- run `paper.cli build {slug}` first")
    with tempfile.TemporaryDirectory() as tmp:
        p = subprocess.run([tectonic(), "-X", "compile", "--keep-logs", "--outdir", tmp, "main.tex"],
                           cwd=bdir, capture_output=True, text=True, timeout=900,
                           env={**os.environ, "SOURCE_DATE_EPOCH": "0"})
        log = p.stdout + p.stderr
        lf = Path(tmp) / "main.log"
        if lf.is_file():
            log += lf.read_text(errors="replace")
        losses = scan(log)
        if p.returncode != 0 or not (Path(tmp) / "main.pdf").is_file():
            tail = "\n".join(log.strip().splitlines()[-15:])
            raise PdfError(f"{slug}: tectonic exited {p.returncode}\n{tail}")
        if losses:
            detail = "; ".join(f"{k}: {len(v)} (e.g. {v[0]})" for k, v in losses.items())
            raise PdfError(f"{slug}: PDF built but lost content -- {detail}")
        # The engine states the page count; the PDF's own page tree sits in compressed object streams.
        m = re.findall(r"Output written on \S+ \((\d+) pages?", log)
        pages = int(m[-1]) if m else None
        out = bdir / f"{slug}.pdf"
        shutil.copyfile(Path(tmp) / "main.pdf", out)
    return {"slug": slug, "pdf": str(out), "bytes": out.stat().st_size, "pages": pages}
