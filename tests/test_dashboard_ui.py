"""Dashboard UI correctness: agreement chips, rounded intervals, contrast, phone CSS.

Run: .venv/bin/python tests/test_dashboard_ui.py   (pytest-compatible too).
"""
import os
import re
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "dashboard"))
import build as B  # noqa: E402


def _rel_lum(hex_color: str) -> float:
    h = hex_color.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))

    def f(c):
        return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4

    R, G, B_ = f(r), f(g), f(b)
    return 0.2126 * R + 0.7152 * G + 0.0722 * B_


def contrast(c1: str, c2: str) -> float:
    L1, L2 = _rel_lum(c1), _rel_lum(c2)
    lighter, darker = max(L1, L2), min(L1, L2)
    return (lighter + 0.05) / (darker + 0.05)


def _css_var(css: str, name: str, *, light_only=True) -> str:
    """Read a :root token. Prefer the light :root block (before dark media/theme)."""
    if light_only:
        m = re.search(r":root\{color-scheme:light;([^}]+)\}", css)
        block = m.group(1) if m else css
    else:
        block = css
    m = re.search(rf"--{re.escape(name)}:\s*(#[0-9a-fA-F]{{3,8}})", block)
    assert m, f"--{name} not found in CSS"
    return m.group(1)


def test_fmt_agreement_human_chip():
    assert B.fmt_agreement({"abs_diff": 0, "same_verdict": True}) == "2 reviewers agree"
    assert "disagree" in B.fmt_agreement({"abs_diff": 2, "same_verdict": False})
    assert "Δ" in B.fmt_agreement({"abs_diff": 2.0, "same_verdict": False})
    assert "{" not in B.fmt_agreement({"abs_diff": 0, "same_verdict": True})
    assert B.fmt_agreement(0.85) == "0.85"
    assert "{" not in B.fmt_agreement([1, 2])


def test_fmt_ci_rounds_like_fmt_val():
    out = B.fmt_ci([0.16870137, 1.41265574])
    assert "0.16870137" not in out and "1.41265574" not in out
    assert "nowrap" in out
    s = B.fmt_ci("[0.16870137, 1.41265574]")
    assert "0.16870137" not in s
    # no more than 4 digits after the decimal in any number token
    for num in re.findall(r"\d+\.\d+", re.sub(r"<[^>]+>", "", s)):
        assert len(num.split(".", 1)[1]) <= 4, num
    assert "–" in B.fmt_ci(None) or B.fmt_ci(None) == "–"


def test_light_muted_contrast():
    css = B.CSS
    muted = _css_var(css, "muted")
    # page background is the light --page token (--bg in the review wording)
    page = _css_var(css, "page")
    surface = _css_var(css, "surface")
    assert contrast(muted, page) >= 4.5, (muted, page, contrast(muted, page))
    assert contrast(muted, surface) >= 4.5, (muted, surface, contrast(muted, surface))
    # dark theme unchanged: muted stays the pre-fix dark value
    dark = re.search(r':root\[data-theme="dark"\]\{([^}]+)\}', css)
    assert dark
    dm = re.search(r"--muted:\s*(#[0-9a-fA-F]+)", dark.group(1))
    assert dm and dm.group(1).lower() == "#868d82"


def test_phone_media_query_present():
    css = B.CSS
    assert "@media(max-width:600px)" in css or "@media (max-width: 600px)" in css
    assert "min-height:44px" in css and "min-width:44px" in css
    assert "nav.links" in css and "overflow-x:auto" in css
    assert "table.kf" in css
    assert "kf-wrap" in css



def _phone_block(css: str) -> str:
    i = css.index("@media(max-width:600px){")
    depth, j = 0, css.index("{", i)
    for k in range(j, len(css)):
        depth += {"{": 1, "}": -1}.get(css[k], 0)
        if depth == 0:
            return css[j:k + 1]
    raise AssertionError("unterminated phone media block")


def test_table_edge_fade_is_a_visible_mask():
    """The phone .tbl fade must mask the viewport (content included), not paint surface-on-surface."""
    ph = _phone_block(B.CSS)
    assert "mask-image:linear-gradient(to right,transparent" in ph
    assert "background:\n    linear-gradient(to right,var(--surface)" not in B.CSS
    assert "animation-timeline:scroll(self inline)" in ph and "@keyframes tbl-edge" in B.CSS
    assert re.search(r"\.kf-wrap\.tbl\{[^}]*mask-image:none", ph), "stacked key-findings must not be faded"


def test_grids_never_show_grey_gap_cell():
    for sel in (".tiles", ".band"):
        m = re.search(r"\n" + re.escape(sel) + r"\{([^}]*)\}", B.CSS)
        assert m, sel
        assert "background:var(--grid)" not in m.group(1) and "gap:0" in m.group(1), sel


def test_eyebrow_spacing_phone_only():
    m = re.search(r"\n\.eyebrow\{([^}]*)\}", B.CSS)
    assert m and "margin-bottom" not in m.group(1), "desktop .eyebrow must keep its original spacing"
    assert ".hero .eyebrow,.head .eyebrow{display:block;margin-bottom:10px}" in _phone_block(B.CSS)


def _build_site(tmp: Path) -> Path:
    out = tmp / "site"
    env = os.environ.copy()
    env["BIO_SITE_OUT"] = str(out)
    # import-side SITE is already bound; call render helpers + write like main, but use env via rebuild
    # Prefer invoking main after patching B.SITE
    old = B.SITE
    B.SITE = out
    try:
        B.main()
    finally:
        B.SITE = old
    return out


def test_site_builds_and_badges_clean():
    with tempfile.TemporaryDirectory(prefix="dash-ui-") as td:
        out = _build_site(Path(td))
        expected = ["index.html", "protocol.html", "improve.html", "papers.html",
                    "stack.html", "methods.html"]
        for name in expected:
            p = out / name
            assert p.exists(), name
            assert p.stat().st_size > 200, name

        briefs = list((out / "briefs").glob("*.html"))
        assert briefs, "expected at least one brief page"
        badge_re = re.compile(r'<span class="badge[^"]*"[^>]*>(.*?)</span>', re.S)
        # Cards + key-findings tables only (not free-prose .md, which quotes result.json verbatim).
        ui_chunks = re.compile(
            r'<span class="nowrap">.*?</span>|class="val">.*?</div>|class="kf".*?</table>',
            re.S)
        for bp in briefs:
            html = bp.read_text()
            for m in badge_re.finditer(html):
                inner = m.group(1)
                plain = re.sub(r"<[^>]+>", "", inner)
                assert "{'" not in plain and "[{" not in plain, (bp.name, plain[:120])
                assert not re.search(r"\{['\"]?\w+['\"]?\s*:", plain), (bp.name, plain[:120])

            for chunk in ui_chunks.findall(html):
                for bracket in re.findall(r"\[[^\[\]]+\]", chunk):
                    for tok in re.findall(r"-?\d+\.\d+", bracket):
                        frac = tok.split(".", 1)[1]
                        assert len(frac) <= 4, (bp.name, tok, bracket[:80])


def test_render_brief_agreement_chip_no_dict_repr():
    task = {
        "slug": "ui-fix-demo", "title": "Demo", "question": "q?", "status": "accepted",
        "agreement": {"abs_diff": 2, "same_verdict": False},
        "countries": ["BR"],
    }
    b = {
        "task": task,
        "result": {
            "confidence": 0.7,
            "key_findings": [{
                "claim": "delta", "value": 0.5, "unit": None,
                "ci": [0.16870137, 1.41265574], "n": 10, "method": "bootstrap",
            }],
            "countries": ["BR"], "capsule": {},
        },
        "review": {"score": 8, "verdict": "accept", "reviewer_model": "a"},
        "review2": {"score": 6, "verdict": "revise", "reviewer_model": "b"},
        "replication": {"ok": True, "diffs": [], "duration_s": 1},
        "prereg": {"hypothesis": "h", "written_at": "2026-01-01"},
        "verification": {"passed": True, "checks": []},
        "brief_md": None,
    }
    html = B.render_brief("ui-fix-demo", b)
    assert "{'abs_diff'" not in html and "same_verdict" not in html
    assert "disagree" in html
    assert "0.16870137" not in html
    assert 'class="kf"' in html and "kf-wrap" in html
    assert "nowrap" in html


if __name__ == "__main__":
    failed = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"ok  {name}")
            except Exception as e:
                failed += 1
                print(f"FAIL {name}: {e}")
    sys.exit(1 if failed else 0)
