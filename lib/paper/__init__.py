"""Compose manuscripts from verified briefs.

A brief is one pre-registered measurement with its own three gates (deterministic verifier, independent
replication, two adversarial reviewers). A paper is a claim built from several of them, and it needs its
own gate, because composition introduces failure modes a single brief cannot have: a number typed into
prose that the brief later revises, a citation pooled from a brief that never verified it, two briefs
quoting the same quantity at different values, and a brief listed as evidence but never actually used.

    from paper import build_paper
    rec = build_paper("ntd-structural-tractability")

Layout. `papers/<slug>/paper.json` is the registry entry (title, authors, abstract, contributing briefs,
target venue); `papers/<slug>/manuscript.md` is the prose, carrying `{{v slug/i}}` fact tokens instead of
numbers; everything else under `papers/<slug>/build/` is generated and must never be hand-edited.
"""
from .facts import FactIndex, FactError, tokens_in, token_slugs           # noqa: F401
from .bib import Bibliography, cite_key, tex_escape          # noqa: F401
from .render import parse_blocks, to_latex, to_html, resolve_figure, RenderError  # noqa: F401
# Exported as `verify_paper`, not `verify`: re-exporting the function under its own module's name
# shadows `paper.verify` the module, so `from paper import verify` hands back a function and
# `paper.verify.verify` raises AttributeError.
from .verify import verify as verify_paper                   # noqa: F401
from . import verify                                         # noqa: F401
from .build import build_paper, PAPERS                       # noqa: F401
