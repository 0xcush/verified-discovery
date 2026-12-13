#!/usr/bin/env python3
"""Inline SVG diagrams for the architecture page, laid out from declarative specs.

Why inline SVG rather than Mermaid. The site is password-gated and otherwise loads nothing but Google
Fonts and one local script, so adding a diagramming library from a CDN would make every diagram depend
on a third party being reachable from behind the gate. Inline SVG renders with no network at all, and
because it is in the document it inherits the page's CSS custom properties — so one diagram is correct in
both themes without a second copy or a JavaScript re-render.

Why generated rather than drawn. Every label that states a count takes it from the live system. A diagram
is documentation, documentation goes stale silently, and the counts in this system move hourly. The
layout is declarative here; the numbers come from the caller.

Layout model: a diagram is a list of COLUMNS (or rows, for `flow_down`), each a list of nodes. Positions
are computed, never hand-placed, so adding a node cannot leave an arrow pointing at empty space.
"""
from __future__ import annotations

import html
from dataclasses import dataclass, field

E = html.escape

# Palette hooks. These are CSS custom properties the dashboard already defines, so the diagram follows
# the page's theme toggle with no extra work.
INK = "var(--ink)"
INK2 = "var(--ink-2)"
INK3 = "var(--muted)"
SURFACE = "var(--surface)"
SURFACE2 = "var(--surface-2)"
BORDER = "var(--border)"
GRID = "var(--grid)"
ACCENT = "var(--accent-ink)"
GOOD = "var(--good)"
WARN = "var(--warn)"
CRIT = "var(--crit)"

KIND_STROKE = {"plain": BORDER, "accent": ACCENT, "good": GOOD, "warn": WARN, "crit": CRIT,
               "store": BORDER, "ext": BORDER}
KIND_FILL = {"plain": SURFACE, "accent": SURFACE, "good": SURFACE, "warn": SURFACE, "crit": SURFACE,
             "store": SURFACE2, "ext": SURFACE2}


@dataclass
class Node:
    key: str
    title: str
    lines: list[str] = field(default_factory=list)
    kind: str = "plain"
    tag: str = ""            # small label above the title, e.g. "GATE 1"


def _wrap(text: str, width: int) -> list[str]:
    words, out, cur = text.split(), [], ""
    for w in words:
        if len(cur) + len(w) + 1 <= width:
            cur = f"{cur} {w}".strip()
        else:
            out.append(cur)
            cur = w
    if cur:
        out.append(cur)
    return out


def _node_svg(n: Node, x: float, y: float, w: float, h: float) -> str:
    stroke = KIND_STROKE.get(n.kind, BORDER)
    fill = KIND_FILL.get(n.kind, SURFACE)
    dash = ' stroke-dasharray="4 3"' if n.kind == "ext" else ""
    o = [f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="4" '
         f'fill="{fill}" stroke="{stroke}" stroke-width="1.5"{dash}/>']
    cy = y + 17
    if n.tag:
        o.append(f'<text x="{x+11:.1f}" y="{cy:.1f}" font-size="9" letter-spacing="1.2" '
                 f'fill="{stroke}" font-weight="600">{E(n.tag.upper())}</text>')
        cy += 15
    for i, line in enumerate(_wrap(n.title, 26)):
        o.append(f'<text x="{x+11:.1f}" y="{cy:.1f}" font-size="12.5" fill="{INK}" '
                 f'font-weight="600">{E(line)}</text>')
        cy += 15
    cy += 2
    for line in n.lines:
        for seg in _wrap(line, 32):
            o.append(f'<text x="{x+11:.1f}" y="{cy:.1f}" font-size="10.5" fill="{INK3}">{E(seg)}</text>')
            cy += 13
    return "".join(o)


def _node_height(n: Node, w: float) -> float:
    h = 14 + (15 if n.tag else 0) + 15 * len(_wrap(n.title, 26)) + 2
    for line in n.lines:
        h += 13 * len(_wrap(line, 32))
    return max(h + 10, 46)


# Every diagram needs its own marker id: several diagrams share one page, and a repeated id makes every
# arrow after the first resolve to whichever definition the browser finds first.
_MARKERS = __import__("itertools").count(1)


def _arrow_defs(mid: str) -> str:
    return (f'<defs><marker id="{mid}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" '
            f'markerHeight="7" orient="auto-start-reverse">'
            f'<path d="M0,1 L9,5 L0,9 z" fill="{INK3}"/></marker></defs>')


def _label(x: float, y: float, text: str, anchor="middle") -> str:
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-size="10" fill="{INK3}" '
            f'text-anchor="{anchor}">{E(text)}</text>')


def flow_right(columns: list[list[Node]], edges: list[tuple], *, title: str,
               col_w: float = 182, gap_x: float = 58, gap_y: float = 14) -> str:
    """Left-to-right flow. `edges` are (from_key, to_key, label) and may skip columns.

    Positions are derived from the node list, so an edge naming a key that does not exist raises rather
    than drawing an arrow into blank space -- the diagram equivalent of a fails-closed check.
    """
    pos: dict[str, tuple[float, float, float, float]] = {}
    col_heights = []
    for ci, col in enumerate(columns):
        hs = [_node_height(n, col_w) for n in col]
        col_heights.append(sum(hs) + gap_y * (len(col) - 1))
    H = max(col_heights) if col_heights else 0
    for ci, col in enumerate(columns):
        x = ci * (col_w + gap_x)
        hs = [_node_height(n, col_w) for n in col]
        y = (H - (sum(hs) + gap_y * (len(col) - 1))) / 2
        for n, h in zip(col, hs):
            pos[n.key] = (x, y, col_w, h)
            y += h + gap_y
    W = len(columns) * col_w + (len(columns) - 1) * gap_x
    mid = f"ah{next(_MARKERS)}"
    body = [_arrow_defs(mid)]
    for col in columns:
        for n in col:
            x, y, w, h = pos[n.key]
            body.append(_node_svg(n, x, y, w, h))
    for e in edges:
        a, b, lab = (e + ("",))[:3] if len(e) == 2 else e
        if a not in pos or b not in pos:
            raise KeyError(f"edge {a!r} -> {b!r} names a node the diagram does not have")
        ax, ay, aw, ah = pos[a]
        bx, by, bw, bh = pos[b]
        if bx > ax:                       # forward
            x1, y1, x2, y2 = ax + aw, ay + ah / 2, bx, by + bh / 2
            mid = (x1 + x2) / 2
            d = f"M{x1:.1f},{y1:.1f} C{mid:.1f},{y1:.1f} {mid:.1f},{y2:.1f} {x2:.1f},{y2:.1f}"
            body.append(f'<path d="{d}" fill="none" stroke="{INK3}" stroke-width="1.3" '
                        f'marker-end="url(#{mid})"/>')
            if lab:
                body.append(_label(mid, min(y1, y2) - 6 if abs(y1 - y2) > 8 else y1 - 7, lab))
        elif bx < ax:                     # feedback, routed under the row
            x1, y1 = ax + aw / 2, ay + ah
            x2, y2 = bx + bw / 2, by + bh
            low = H + 34
            d = (f"M{x1:.1f},{y1:.1f} L{x1:.1f},{low:.1f} L{x2:.1f},{low:.1f} L{x2:.1f},{y2:.1f}")
            body.append(f'<path d="{d}" fill="none" stroke="{INK3}" stroke-width="1.3" '
                        f'stroke-dasharray="5 4" marker-end="url(#{mid})"/>')
            if lab:
                body.append(_label((x1 + x2) / 2, low - 6, lab))
            H = max(H, low)
        else:                             # same column, vertical
            x1 = ax + aw / 2
            if by > ay:
                y1, y2 = ay + ah, by
            else:
                y1, y2 = ay, by + bh
            body.append(f'<path d="M{x1:.1f},{y1:.1f} L{x1:.1f},{y2:.1f}" fill="none" '
                        f'stroke="{INK3}" stroke-width="1.3" marker-end="url(#{mid})"/>')
            if lab:
                body.append(_label(x1 + 6, (y1 + y2) / 2, lab, anchor="start"))
    pad = 8
    return (f'<figure class="dgm"><svg viewBox="{-pad} {-pad} {W + 2*pad:.0f} {H + 2*pad + 12:.0f}" '
            f'role="img" aria-label="{E(title)}">{"".join(body)}</svg>'
            f'<figcaption>{E(title)}</figcaption></figure>')


def stack(rows: list[tuple[str, str, list[str]]], *, title: str, width: float = 760) -> str:
    """A layered stack: each row is (layer label, one-line summary, [chips]).

    Used for the module layers, where the relationship is containment rather than flow, and an arrow
    diagram would imply a sequence that does not exist.
    """
    body, y = [], 0.0
    for label, summary, chips in rows:
        chip_lines = _chip_rows(chips, width - 160)
        h = max(46.0, 26 + 17 * len(chip_lines))
        body.append(f'<rect x="0" y="{y:.1f}" width="{width:.1f}" height="{h:.1f}" rx="4" '
                    f'fill="{SURFACE}" stroke="{BORDER}" stroke-width="1.2"/>')
        body.append(f'<text x="12" y="{y+19:.1f}" font-size="11.5" font-weight="600" '
                    f'fill="{ACCENT}" letter-spacing=".4">{E(label)}</text>')
        body.append(f'<text x="12" y="{y+34:.1f}" font-size="10.5" fill="{INK3}">{E(summary)}</text>')
        cy = y + 18
        for line in chip_lines:
            body.append(f'<text x="152" y="{cy:.1f}" font-size="10.5" fill="{INK2}" '
                        f'font-family="monospace">{E(line)}</text>')
            cy += 17
        y += h + 8
    return (f'<figure class="dgm"><svg viewBox="-6 -6 {width+12:.0f} {y+12:.0f}" role="img" '
            f'aria-label="{E(title)}">{"".join(body)}</svg>'
            f'<figcaption>{E(title)}</figcaption></figure>')


def _chip_rows(chips: list[str], width: float, per_char: float = 6.1) -> list[str]:
    out, cur = [], ""
    for c in chips:
        trial = f"{cur}  {c}".strip()
        if len(trial) * per_char > width and cur:
            out.append(cur)
            cur = c
        else:
            cur = trial
    if cur:
        out.append(cur)
    return out


def gate_bars(gates: list[tuple[str, int, int, str]], *, title: str, width: float = 700) -> str:
    """One horizontal bar per gate: (label, k, n, note). An unmeasured gate gets no bar, not a zero bar.

    This is the distinction the whole system turns on, so the drawing has to respect it: a gate with no
    denominator is drawn as an explicit 'not measured' row. A zero-width bar would read as 0% pass.
    """
    body, y = [], 0.0
    bar_x, bar_w = 212.0, width - 212 - 86
    for label, k, n, note in gates:
        body.append(f'<text x="0" y="{y+13:.1f}" font-size="12" font-weight="600" fill="{INK}">'
                    f'{E(label)}</text>')
        if note:
            body.append(f'<text x="0" y="{y+27:.1f}" font-size="10" fill="{INK3}">{E(note)}</text>')
        body.append(f'<rect x="{bar_x}" y="{y+2:.1f}" width="{bar_w:.1f}" height="14" rx="2" '
                    f'fill="{GRID}"/>')
        if n:
            frac = k / n
            body.append(f'<rect x="{bar_x}" y="{y+2:.1f}" width="{bar_w*frac:.1f}" height="14" rx="2" '
                        f'fill="{GOOD if frac >= 0.85 else WARN}"/>')
            body.append(f'<text x="{bar_x+bar_w+8:.1f}" y="{y+13:.1f}" font-size="11.5" fill="{INK}" '
                        f'font-family="monospace">{k}/{n} &#183; {100*frac:.0f}%</text>')
        else:
            body.append(f'<text x="{bar_x+8:.1f}" y="{y+13:.1f}" font-size="11" fill="{INK3}" '
                        f'font-style="italic">not measured &#8212; no denominator</text>')
        y += 40
    return (f'<figure class="dgm"><svg viewBox="-6 -6 {width+12:.0f} {y+6:.0f}" role="img" '
            f'aria-label="{E(title)}">{"".join(body)}</svg>'
            f'<figcaption>{E(title)}</figcaption></figure>')
