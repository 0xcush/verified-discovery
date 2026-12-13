"""Render a manuscript to LaTeX (what journals and arXiv ingest) and to a standalone HTML preview.

This box has no pandoc and no TeX distribution, so nothing here compiles a PDF; it emits `.tex` and
`.bib` sources, which is the submission artifact anyway, plus HTML so the text can be read now.

The manuscript source is markdown restricted to the subset a paper needs, carrying three extensions:
`{{v slug/i |.2f}}` fact tokens (see `facts.py`), `[@citekey]` citations, and `![caption](fig.png)`
figures resolved against the contributing briefs' `figures/` directories.

Escaping is the whole difficulty. LaTeX needs `%`, `&`, `_`, `#`, `$` escaped in body text and must NOT
have them escaped inside the markup this module generates, inside inline code, or inside math. So each
paragraph is first split into protected spans (math, code, citations, already-generated commands), which
are set aside verbatim; only the remaining text runs are escaped; then emphasis is applied. Escaping the
whole string afterwards would turn every `\\cite{k}` into literal text, and escaping it before would
leave a stray `%` to comment out the rest of the line -- silently truncating a sentence in the PDF.
"""
from __future__ import annotations

import html as _html
import json
import re
from pathlib import Path

from .bib import author_list, tex_escape

REPO = Path(__file__).resolve().parents[2]

# Spans kept verbatim through escaping: $math$, $$display$$, `code`, and [@cite] (handled separately).
_PROTECT = re.compile(r"(\$\$.+?\$\$|\$[^$\n]+?\$|`[^`\n]+?`)", re.S)
_CITE = re.compile(r"\[@([A-Za-z][A-Za-z0-9_:-]*(?:\s*;\s*@[A-Za-z][A-Za-z0-9_:-]*)*)\]")
_FIG = re.compile(r"^!\[(?P<cap>.*?)\]\((?P<src>[^)\s]+)\)(?:\{(?P<opts>[^}]*)\})?\s*$")
_LINK = re.compile(r"\[([^\]]+)\]\((https?://[^)\s]+)\)")
_BOLD = re.compile(r"\*\*(?P<t>[^*\n]+)\*\*")
_ITAL = re.compile(r"(?<![*\w])\*(?P<t>[^*\n]+)\*(?![*\w])")


class RenderError(ValueError):
    pass


def _inline_tex(text: str) -> str:
    """Escape body text, keep math/code verbatim, then apply emphasis and citations."""
    parts = _PROTECT.split(text)
    out = []
    for i, part in enumerate(parts):
        if i % 2:                                     # a protected span
            if part.startswith("`"):
                out.append(r"\texttt{" + tex_escape(part.strip("`")) + "}")
            else:
                out.append(part)                      # math passes through untouched
            continue
        # Citations and links must be extracted before escaping, or their braces get escaped.
        holes: list[str] = []

        def stash(s: str) -> str:
            holes.append(s)
            return f"\x00{len(holes) - 1}\x00"

        part = _CITE.sub(lambda m: stash(r"\cite{" + ",".join(
            k.strip().lstrip("@") for k in m.group(1).split(";")) + "}"), part)
        part = _LINK.sub(lambda m: stash(r"\href{" + m.group(2).replace("%", r"\%") + "}{"
                                        + tex_escape(m.group(1)) + "}"), part)
        part = tex_escape(part)
        # A straight double quote typesets as a closing quote on both sides (”admixed American”).
        # Paired ones become TeX quotes; an unpaired one is left alone rather than guessed at.
        part = re.sub(r'"([^"\n]+)"', r"``\1''", part)
        part = _BOLD.sub(lambda m: r"\textbf{" + m.group("t") + "}", part)
        part = _ITAL.sub(lambda m: r"\emph{" + m.group("t") + "}", part)
        part = re.sub(r"\x00(\d+)\x00", lambda m: holes[int(m.group(1))], part)
        out.append(part)
    return "".join(out)


def _inline_html(text: str) -> str:
    parts = _PROTECT.split(text)
    out = []
    for i, part in enumerate(parts):
        if i % 2:
            out.append(f"<code>{_html.escape(part.strip('`$'))}</code>" if part.startswith("`")
                       else f"<em class='math'>{_html.escape(part.strip('$'))}</em>")
            continue
        holes: list[str] = []

        def stash(s: str) -> str:
            holes.append(s)
            return f"\x00{len(holes) - 1}\x00"

        part = _CITE.sub(lambda m: stash("<sup class='cite'>[" + ", ".join(
            k.strip().lstrip("@") for k in m.group(1).split(";")) + "]</sup>"), part)
        part = _LINK.sub(lambda m: stash(f"<a href='{_html.escape(m.group(2))}'>"
                                         f"{_html.escape(m.group(1))}</a>"), part)
        part = _html.escape(part)
        part = _BOLD.sub(lambda m: "<strong>" + m.group("t") + "</strong>", part)
        part = _ITAL.sub(lambda m: "<em>" + m.group("t") + "</em>", part)
        part = re.sub(r"\x00(\d+)\x00", lambda m: holes[int(m.group(1))], part)
        out.append(part)
    return "".join(out)


def _split_table(rows: list[str]) -> tuple[list[str], list[list[str]]]:
    def cells(r):
        return [c.strip() for c in r.strip().strip("|").split("|")]
    head = cells(rows[0])
    body = [cells(r) for r in rows[2:]]
    return head, body


class Block:
    __slots__ = ("kind", "payload")

    def __init__(self, kind, payload):
        self.kind, self.payload = kind, payload


def parse_blocks(text: str) -> list[Block]:
    """Markdown subset -> block list. Unknown constructs stay paragraphs rather than vanishing."""
    lines = text.replace("\r\n", "\n").split("\n")
    blocks: list[Block] = []
    buf: list[str] = []

    def flush():
        if buf:
            blocks.append(Block("para", " ".join(l.strip() for l in buf).strip()))
            buf.clear()

    i = 0
    while i < len(lines):
        ln = lines[i]
        s = ln.strip()
        if not s:
            flush(); i += 1; continue
        m = re.match(r"^(#{1,4})\s+(.*)$", s)
        if m:
            flush(); blocks.append(Block("head", (len(m.group(1)), m.group(2).strip()))); i += 1; continue
        mf = _FIG.match(s)
        if mf:
            flush(); blocks.append(Block("fig", mf.groupdict())); i += 1; continue
        if s.startswith("|") and i + 1 < len(lines) and re.match(r"^\|[\s:|-]+\|?$", lines[i + 1].strip()):
            flush()
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append(lines[i]); i += 1
            cap = None
            if i < len(lines) and lines[i].strip().lower().startswith("table:"):
                cap = lines[i].strip()[6:].strip(); i += 1
            blocks.append(Block("table", (rows, cap))); continue
        if re.match(r"^[-*]\s+", s):
            flush(); items = []
            while i < len(lines) and re.match(r"^[-*]\s+", lines[i].strip()):
                items.append(re.sub(r"^[-*]\s+", "", lines[i].strip())); i += 1
            blocks.append(Block("ul", items)); continue
        if re.match(r"^\d+[.)]\s+", s):
            flush(); items = []
            while i < len(lines) and re.match(r"^\d+[.)]\s+", lines[i].strip()):
                items.append(re.sub(r"^\d+[.)]\s+", "", lines[i].strip())); i += 1
            blocks.append(Block("ol", items)); continue
        if s.startswith(">"):
            flush(); q = []
            while i < len(lines) and lines[i].strip().startswith(">"):
                q.append(lines[i].strip().lstrip("> ").strip()); i += 1
            blocks.append(Block("quote", " ".join(q))); continue
        buf.append(ln); i += 1
    flush()
    return blocks


# -- figures ------------------------------------------------------------------

def resolve_figure(src: str, slugs) -> Path:
    """A figure reference is `slug/name.png` or a bare name searched across contributing briefs."""
    if "/" in src:
        slug, name = src.split("/", 1)
        p = REPO / "briefs" / slug / "figures" / name
        if p.is_file():
            return p
        raise RenderError(f"figure {src!r}: {p} does not exist")
    hits = [REPO / "briefs" / s / "figures" / src for s in slugs
            if (REPO / "briefs" / s / "figures" / src).is_file()]
    if not hits:
        raise RenderError(f"figure {src!r} not found in any of: "
                          f"{', '.join(f'briefs/{s}/figures/' for s in slugs)}")
    if len(hits) > 1:
        raise RenderError(f"figure {src!r} is ambiguous across {len(hits)} briefs "
                          f"({', '.join(str(h.relative_to(REPO)) for h in hits)}); "
                          f"qualify it as slug/{src}")
    return hits[0]


# -- LaTeX --------------------------------------------------------------------

PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage{iftex}
\ifXeTeX
  % The PDF is built with tectonic (XeTeX). Under pdfTeX's T1 Latin Modern, every character outside
  % Latin-1 -- the pi and kappa of the agreement statistics, em dashes, U+2212 minus, a "Ž" in an
  % author name -- was dropped with only a log warning, so a sentence lost its statistic and the PDF
  % still built. Libertinus covers all of them; `pdf.py` fails the build if any glyph is still missing.
  \usepackage{fontspec}
  % By file name, not family name: tectonic resolves fonts from its bundle, not from fontconfig.
  \setmainfont{LibertinusSerif}[Extension=.otf, UprightFont=*-Regular, BoldFont=*-Bold,
    ItalicFont=*-Italic, BoldItalicFont=*-BoldItalic]
  \setsansfont{LibertinusSans}[Extension=.otf, UprightFont=*-Regular, BoldFont=*-Bold,
    ItalicFont=*-Italic]
  % Libertinus Mono has no Greek, and code spans carry estimands such as `Δ = mean(d_pooled) − ...`.
  \setmonofont{DejaVuSansMono}[Extension=.ttf, UprightFont=*, BoldFont=*-Bold, Scale=MatchLowercase]
\else
  \usepackage[utf8]{inputenc}
  \usepackage[T1]{fontenc}
  \usepackage{lmodern}
\fi
\usepackage[margin=2.5cm]{geometry}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage{amsmath,amssymb}
\usepackage[numbers,sort&compress]{natbib}
\usepackage[hidelinks]{hyperref}
\usepackage{microtype}
\usepackage{authblk}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\setlength{\parskip}{0.3em}
\renewcommand{\arraystretch}{1.15}
"""


def to_latex(doc: dict, blocks: list[Block], bib_name: str = "references") -> str:
    out = [PREAMBLE]
    out.append(r"\title{" + tex_escape(doc["title"]) + "}")
    for a in doc.get("authors") or ["Anonymous"]:
        if isinstance(a, dict):
            out.append(r"\author[1]{" + tex_escape(a.get("name", "Anonymous")) + "}")
            if a.get("affiliation"):
                out.append(r"\affil[1]{" + tex_escape(a["affiliation"]) + "}")
        else:
            out.append(r"\author{" + tex_escape(a) + "}")
    out.append(r"\date{" + tex_escape(doc.get("date", "")) + "}")
    out.append(r"\begin{document}")
    out.append(r"\maketitle")
    if doc.get("abstract"):
        out.append(r"\begin{abstract}")
        out.append(_inline_tex(doc["abstract"].strip()))
        out.append(r"\end{abstract}")
    if doc.get("keywords"):
        out.append(r"\noindent\textbf{Keywords:} " + _inline_tex(", ".join(doc["keywords"])) + r"\\[1em]")
    # Heading depth is relative, not absolute: a manuscript whose top-level sections are `##` (the
    # usual shape, since `#` would duplicate the title that lives in the metadata) rendered every
    # section as \subsection, so the paper had no sections at all. Normalise against the shallowest
    # level the document actually uses.
    levels = [b.payload[0] for b in blocks if b.kind == "head"]
    base = min(levels) if levels else 1
    depth = ["section", "subsection", "subsubsection", "paragraph"]
    for b in blocks:
        if b.kind == "head":
            lvl, txt = b.payload
            out.append("\\" + depth[min(lvl - base, len(depth) - 1)] + "{" + _inline_tex(txt) + "}")
        elif b.kind == "para":
            out.append(_inline_tex(b.payload))
            out.append("")
        elif b.kind == "ul":
            out.append(r"\begin{itemize}\itemsep2pt")
            out += [r"  \item " + _inline_tex(x) for x in b.payload]
            out.append(r"\end{itemize}")
        elif b.kind == "ol":
            out.append(r"\begin{enumerate}\itemsep2pt")
            out += [r"  \item " + _inline_tex(x) for x in b.payload]
            out.append(r"\end{enumerate}")
        elif b.kind == "quote":
            out.append(r"\begin{quote}" + _inline_tex(b.payload) + r"\end{quote}")
        elif b.kind == "fig":
            p = b.payload
            width = (p.get("opts") or "width=0.8").replace("width=", "")
            out.append(r"\begin{figure}[htbp]\centering")
            out.append(r"  \includegraphics[width=" + width + r"\linewidth]{" + p["_path"] + "}")
            out.append(r"  \caption{" + _inline_tex(p["cap"]) + "}")
            out.append(r"  \label{fig:" + re.sub(r"[^a-z0-9]+", "-", p["src"].lower()) + "}")
            out.append(r"\end{figure}")
        elif b.kind == "table":
            rows, cap = b.payload
            head, body = _split_table(rows)
            spec = "l" + "r" * (len(head) - 1)
            out.append(r"\begin{table}[htbp]\centering\small")
            if cap:
                out.append(r"  \caption{" + _inline_tex(cap) + "}")
            out.append(r"  \begin{tabular}{" + spec + "}")
            out.append(r"  \toprule")
            out.append("  " + " & ".join(r"\textbf{" + _inline_tex(h) + "}" for h in head) + r" \\")
            out.append(r"  \midrule")
            for r in body:
                r = (r + [""] * len(head))[:len(head)]
                out.append("  " + " & ".join(_inline_tex(c) for c in r) + r" \\")
            out.append(r"  \bottomrule")
            out.append(r"  \end{tabular}")
            out.append(r"\end{table}")
    out.append(r"\bibliographystyle{unsrtnat}")
    out.append(r"\bibliography{" + bib_name + "}")
    out.append(r"\end{document}")
    return "\n".join(out) + "\n"


# -- HTML preview -------------------------------------------------------------

HTML_CSS = """
:root{--bg:#fbfaf7;--fg:#1b1a17;--mut:#6b675e;--rule:#ded8cb;--acc:#7a4a1e;--card:#fff}
@media(prefers-color-scheme:dark){:root:not([data-theme=light]){--bg:#14130f;--fg:#ece7dc;
 --mut:#9c968a;--rule:#332f27;--acc:#d8a366;--card:#1c1a16;color-scheme:dark}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);
 font:16px/1.65 Charter,Georgia,"Times New Roman",serif}
.wrap{max-width:46rem;margin:0 auto;padding:3rem max(16px,env(safe-area-inset-left,0px))}
h1{font-size:1.9rem;line-height:1.2;text-wrap:balance;margin:0 0 .4rem}
.by{color:var(--mut);font-size:.9rem;margin-bottom:2rem}
h2{font-size:1.25rem;margin:2.4rem 0 .6rem;padding-bottom:.25rem;border-bottom:1px solid var(--rule)}
h3{font-size:1.05rem;margin:1.6rem 0 .4rem}h4{font-size:.95rem;margin:1.2rem 0 .3rem;color:var(--mut)}
.abs{background:var(--card);border:1px solid var(--rule);border-left:3px solid var(--acc);
 padding:1.1rem 1.3rem;margin:0 0 2rem;font-size:.95rem}
.abs h2{margin:0 0 .5rem;border:0;font-size:.8rem;letter-spacing:.09em;text-transform:uppercase;color:var(--acc)}
code{font:.85em ui-monospace,Menlo,Consolas,monospace;background:var(--card);
 border:1px solid var(--rule);border-radius:3px;padding:.05em .3em}
sup.cite{color:var(--acc);font-size:.72em;font-family:ui-monospace,monospace}
figure{margin:1.8rem 0;text-align:center}figure img{max-width:100%;border:1px solid var(--rule);background:#fff}
figcaption{font-size:.82rem;color:var(--mut);margin-top:.5rem;text-align:left}
.tw{overflow-x:auto;margin:1.5rem 0}table{border-collapse:collapse;font-size:.85rem;min-width:100%}
th,td{padding:.4rem .7rem;border-bottom:1px solid var(--rule);text-align:right}
th:first-child,td:first-child{text-align:left}thead th{border-bottom:2px solid var(--fg)}
caption{caption-side:bottom;font-size:.8rem;color:var(--mut);padding-top:.5rem;text-align:left}
blockquote{margin:1.2rem 0;padding-left:1rem;border-left:3px solid var(--rule);color:var(--mut)}
ol.refs{font-size:.84rem;color:var(--mut);padding-left:1.4rem}ol.refs li{margin-bottom:.45rem}
ol.refs a{color:var(--acc)}.prov{margin-top:3rem;padding-top:1rem;border-top:1px solid var(--rule);
 font-size:.78rem;color:var(--mut)}em.math{font-style:italic}
"""


def to_html(doc: dict, blocks: list[Block], bib, provenance: dict) -> str:
    o = [f"<!doctype html><html><head><meta charset='utf-8'>",
         "<meta name='viewport' content='width=device-width,initial-scale=1'>",
         f"<title>{_html.escape(doc['title'])}</title><style>{HTML_CSS}</style></head><body>",
         "<div class='wrap'>", f"<h1>{_html.escape(doc['title'])}</h1>"]
    names = ", ".join(a.get("name", "") if isinstance(a, dict) else str(a)
                      for a in (doc.get("authors") or []))
    o.append(f"<div class='by'>{_html.escape(names)} &middot; {_html.escape(doc.get('date',''))}"
             f"{' &middot; ' + _html.escape(doc['venue_target']) if doc.get('venue_target') else ''}</div>")
    if doc.get("abstract"):
        o.append(f"<div class='abs'><h2>Abstract</h2>{_inline_html(doc['abstract'].strip())}</div>")
    levels = [b.payload[0] for b in blocks if b.kind == "head"]
    base = min(levels) if levels else 1
    for b in blocks:
        if b.kind == "head":
            lvl, txt = b.payload
            h = min(lvl - base + 2, 4)
            o.append(f"<h{h}>{_inline_html(txt)}</h{h}>")
        elif b.kind == "para":
            o.append(f"<p>{_inline_html(b.payload)}</p>")
        elif b.kind == "ul":
            o.append("<ul>" + "".join(f"<li>{_inline_html(x)}</li>" for x in b.payload) + "</ul>")
        elif b.kind == "ol":
            o.append("<ol>" + "".join(f"<li>{_inline_html(x)}</li>" for x in b.payload) + "</ol>")
        elif b.kind == "quote":
            o.append(f"<blockquote>{_inline_html(b.payload)}</blockquote>")
        elif b.kind == "fig":
            p = b.payload
            o.append(f"<figure><img src='{_html.escape(p['_rel'])}' alt=''>"
                     f"<figcaption>{_inline_html(p['cap'])}</figcaption></figure>")
        elif b.kind == "table":
            rows, cap = b.payload
            head, body = _split_table(rows)
            t = ["<div class='tw'><table>"]
            if cap:
                t.append(f"<caption>{_inline_html(cap)}</caption>")
            t.append("<thead><tr>" + "".join(f"<th>{_inline_html(h)}</th>" for h in head) + "</tr></thead><tbody>")
            for r in body:
                r = (r + [""] * len(head))[:len(head)]
                t.append("<tr>" + "".join(f"<td>{_inline_html(c)}</td>" for c in r) + "</tr>")
            t.append("</tbody></table></div>")
            o.append("".join(t))
    o.append("<h2>References</h2><ol class='refs'>")
    for k in sorted(bib.entries):
        e = bib.entries[k]
        au = ", ".join(author_list(e.get("authors"))[:3]) or "Unknown"
        o.append(f"<li><code>{k}</code> {_html.escape(au)}. "
                 f"{_html.escape(str(e.get('title') or ''))}. "
                 f"<em>{_html.escape(str(e.get('venue') or 'n/a'))}</em> {e.get('year') or ''}. "
                 f"<a href='https://doi.org/{_html.escape(e['doi'])}'>{_html.escape(e['doi'])}</a></li>")
    o.append("</ol>")
    o.append("<div class='prov'><strong>Provenance.</strong> " +
             _html.escape(json.dumps(provenance, sort_keys=True)) + "</div>")
    o.append("</div></body></html>")
    return "\n".join(o)
