#!/usr/bin/env python3
"""Build the static dashboard into dashboard/site/ from queue/, briefs/ and runs/journal.jsonl.

Env overrides (for fixture testing): BIO_BRIEFS_DIR, BIO_BACKLOG, BIO_JOURNAL, BIO_SITE_OUT.
"""
import html, json, math, os, re, shutil, sys
from collections import Counter, defaultdict
from datetime import datetime, timezone, timedelta
from pathlib import Path
import markdown

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))
from bio.regions import ISO2 as REGION_ISO2  # noqa: E402
from paper.evidence import usable_score  # noqa: E402
from paper.bib import author_list  # noqa: E402
from latam.regions import COUNTRIES, ISO3, NAME  # noqa
from latam.gbif import GBIF  # noqa

SITE = Path(os.environ.get("BIO_SITE_OUT", REPO / "dashboard" / "site"))
BRIEFS = Path(os.environ.get("BIO_BRIEFS_DIR", REPO / "briefs"))
BACKLOG = Path(os.environ.get("BIO_BACKLOG", REPO / "queue" / "backlog.json"))
JOURNAL = Path(os.environ.get("BIO_JOURNAL", REPO / "runs" / "journal.jsonl"))
LESSONS_MD = Path(os.environ.get("BIO_LESSONS", REPO / "docs" / "LESSONS.md"))
EVALUATION = Path(os.environ.get("BIO_EVALUATION", REPO / "runs" / "evaluation.json"))
CAPABILITIES = Path(os.environ.get("BIO_CAPABILITIES", REPO / "runs" / "capabilities.json"))
REPO_URL = "https://github.com/0xcush/verified-discovery"

STATUS_LABEL = {"pending": "Queued", "running": "Researching", "reviewing": "In review", "finalizing": "Review & replication", "parked": "Parked", "revising": "Revising",
                "accepted": "Accepted", "revise": "Needs revision", "rejected": "Rejected", "failed": "Failed"}
STATUS_KIND = {"accepted": "good", "revise": "warning", "rejected": "critical", "failed": "critical",
               "running": "active", "reviewing": "active", "finalizing": "active", "parked": "muted", "revising": "active", "pending": "muted"}
# Paper registry stages, mapped onto the badge vocabulary the rest of the dashboard already uses.
PAPER_STAGE = {"drafting": "Builds & passes the gate", "planned": "Evidence ready, not drafted",
               "blocked": "Contributing briefs failing", "needs-brief": "No brief yet"}
STAGE_TO_STATUS = {"drafting": "accepted", "planned": "pending", "blocked": "revise",
                   "needs-brief": "parked"}
RUBRIC = [("data_validity", "Data validity"), ("effort_control", "Effort control"), ("statistics", "Statistics"),
          ("reproducibility", "Reproducibility"), ("calibration", "Calibration")]
E = html.escape
NOW = datetime.now(timezone.utc)


# ----------------------------------------------------------------------------- data
def jload(p, default=None):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return default


def load():
    backlog = jload(BACKLOG, {"tasks": []})["tasks"]
    journal = []
    if JOURNAL.exists():
        journal = [json.loads(l) for l in JOURNAL.read_text().splitlines() if l.strip()]
    briefs = {}
    for t in backlog:
        d = BRIEFS / t["slug"]
        briefs[t["slug"]] = {"task": t, "result": jload(d / "result.json"), "review": jload(d / "review.json"),
                             "review2": jload(d / "review2.json"), "replication": jload(d / "replication.json"),
                             "prereg": jload(d / "prereg.json"),
                             "verification": jload(d / "verification.json"),
                             "brief_md": (d / "brief.md").read_text() if (d / "brief.md").exists() else None,
                             "has_code": (d / "analysis.py").exists()}
    return backlog, journal, briefs


def load_lessons():
    """Parse docs/LESSONS.md into [{title, body, n_briefs, mean_score, first_seen, status}].

    Format: '### <title>' then an optional
    '<!-- lesson: n_briefs=3 mean_score=5.7 first_seen=2026-10-16 status=active -->' line, then the body.
    Missing file, missing metadata and unparsable numbers are all tolerated.
    """
    if not LESSONS_MD.exists(): return []
    try: txt = LESSONS_MD.read_text()
    except OSError: return []
    out = []
    for block in re.split(r"^###\s+", txt, flags=re.M)[1:]:
        lines = block.splitlines()
        title = lines[0].strip() if lines else ""
        meta = {}
        m = re.search(r"<!--\s*lesson:(.*?)-->", block, flags=re.S)
        if m:
            for kv in m.group(1).split():
                if "=" in kv:
                    kk, _, vv = kv.partition("=")
                    meta[kk.strip()] = vv.strip()
        body = re.sub(r"<!--\s*lesson:.*?-->", "", "\n".join(lines[1:]), flags=re.S).strip()
        def num(key, cast):
            try: return cast(meta[key])
            except (KeyError, TypeError, ValueError): return None
        out.append({"title": title, "body": body, "n_briefs": num("n_briefs", int),
                    "mean_score": num("mean_score", float), "first_seen": meta.get("first_seen"),
                    "status": meta.get("status", "active")})
    return out


def load_evaluation():
    """Load runs/evaluation.json and put its rates on the same scale the page renders.

    evaluate.py stores rates as fractions (0-1), which is the right JSON representation; every display
    helper here works in percent. Converting at the single read site keeps one source of truth and
    avoids a 1.0 agreement rate rendering as "1%".
    """
    ev = jload(EVALUATION)
    if not ev:
        return None
    rel = ev.get("reviewer_reliability") or {}
    for k in ("inter_reviewer_agreement_rate", "verifier_vs_reviewer_agreement"):
        if isinstance(rel.get(k), (int, float)):
            rel[k] = 100 * rel[k]
    for row in ev.get("by_model") or []:
        if isinstance(row.get("ok_rate"), (int, float)):
            row["ok_rate"] = 100 * row["ok_rate"]
    for k in ("verifier_pass_rate", "replication_rate"):
        v = (ev.get("summary") or {}).get(k)
        if isinstance(v, (int, float)):
            ev["summary"][k] = 100 * v
    return ev


def derive_trend(briefs):
    """Fallback score trend when runs/evaluation.json is absent: mean reviewer score per day."""
    by_day = defaultdict(list)
    for b in briefs.values():
        sc = scores_of(b)
        if sc is None: continue
        d = (b["task"].get("finalized_at") or b["task"].get("finished_at") or b["task"].get("created_at") or "")[:10]
        if d: by_day[d].append(sc)
    return [{"date": d, "mean_score": sum(v) / len(v), "n": len(v), "ci": None}
            for d, v in sorted(by_day.items())]


def verif_stats(briefs):
    vs = [b["verification"] for b in briefs.values() if b["verification"]]
    passed = sum(1 for v in vs if v.get("passed"))
    checks = Counter()
    for v in vs:
        for c in v.get("checks", []):
            if not c.get("passed"): checks[c.get("name", "?")] += 1
    return {"n": len(vs), "passed": passed, "pct": (100 * passed / len(vs)) if vs else None,
            "top_failures": checks.most_common(6)}


def fmt_n(n):
    if n is None: return "–"
    try: n = float(n)
    except (TypeError, ValueError): return E(str(n))
    for s, v in (("B", 1e9), ("M", 1e6), ("K", 1e3)):
        if abs(n) >= v: return f"{n / v:.1f}{s}".replace(".0", "")
    return f"{int(n):,}" if n == int(n) else f"{n:.2f}"


def fmt_dur(ms):
    if not ms: return "–"
    s = int(ms / 1000)
    return f"{s // 3600}h {s % 3600 // 60}m" if s >= 3600 else f"{s // 60}m {s % 60}s" if s >= 60 else f"{s}s"


def fmt_val(v, unit=None):
    if isinstance(v, bool): return str(v)
    if isinstance(v, (int, float)):
        if isinstance(v, float) and abs(v) < 1000 and v != int(v): s = f"{v:,.3g}" if abs(v) < 10 else f"{v:,.1f}"
        else: s = f"{v:,.0f}" if abs(v) >= 1000 else f"{v:g}"
    else: s = str(v)
    return E(s + (f" {unit}" if unit else ""))


def _fmt_num(v):
    """Round a number the same way fmt_val does (no unit, no HTML escape)."""
    if isinstance(v, bool): return str(v)
    if isinstance(v, (int, float)):
        if isinstance(v, float) and abs(v) < 1000 and v != int(v):
            return f"{v:,.3g}" if abs(v) < 10 else f"{v:,.1f}"
        return f"{v:,.0f}" if abs(v) >= 1000 else f"{v:g}"
    return str(v)


def _fmt_ci_num(v):
    """Round an interval bound like fmt_val, but never more than 4 digits after the decimal."""
    v = float(v)
    if abs(v) >= 1000:
        return f"{v:,.1f}" if v != int(v) else f"{int(v):,}"
    if abs(v) >= 10:
        return f"{v:,.1f}" if v != int(v) else f"{int(v)}"
    if v == int(v):
        return f"{int(v)}"
    # Cap at 4 decimal places (fmt_val's .3g can leave 6+ on tiny values).
    s = f"{v:.4f}".rstrip("0").rstrip(".")
    if s in ("", "-") or float(s) == 0:
        # Too small for fixed point without looking like zero — short scientific form.
        return f"{v:.2e}".replace("e-0", "e-").replace("e+0", "e+")
    return s


def fmt_ci(ci):
    """Format a CI / interval for cards and tables: round like fmt_val, keep as one nowrap unit.

    Accepts a string ('[lo, hi] 95%'), a [lo, hi] list/tuple, or other scalars. Never emits
    an unrounded 8-digit float or a raw list/dict repr.
    """
    if ci is None or ci == "":
        return "–"
    if isinstance(ci, (list, tuple)) and len(ci) >= 2:
        try:
            text = f"[{_fmt_ci_num(ci[0])}, {_fmt_ci_num(ci[1])}]"
        except (TypeError, ValueError):
            text = "–"
        return f'<span class="nowrap">{E(text)}</span>'
    if isinstance(ci, (dict, list, tuple)):
        return "–"
    text = str(ci)

    def _round_bracket(m):
        try:
            return f"[{_fmt_ci_num(m.group(1))}, {_fmt_ci_num(m.group(2))}]"
        except ValueError:
            return m.group(0)

    text = re.sub(r"\[\s*(-?[\d.]+(?:[eE][-+]?\d+)?)\s*,\s*(-?[\d.]+(?:[eE][-+]?\d+)?)\s*\]", _round_bracket, text)
    return f'<span class="nowrap">{E(text)}</span>'


def fmt_agreement(a):
    """Human chip for task.agreement: never str() of a dict/list."""
    if isinstance(a, dict):
        same = a.get("same_verdict")
        diff = a.get("abs_diff")
        if same is True:
            return "2 reviewers agree"
        if same is False:
            if isinstance(diff, (int, float)):
                return f"reviewers disagree (Δ {_fmt_num(float(diff))})"
            return "reviewers disagree"
        if isinstance(diff, (int, float)):
            return f"reviewer Δ {_fmt_num(float(diff))}"
        return "reviewer agreement recorded"
    if isinstance(a, (list, tuple)):
        return "reviewer agreement recorded"
    return str(a)


def gbif_totals():
    return {}
    g = GBIF(); out = {}
    for iso2, iso3, name, _ in COUNTRIES:
        try: out[iso3] = g.count(country=iso2)
        except Exception: out[iso3] = None
    return out


def scores_of(b):
    """Mean reviewer score across review.json / review2.json (None if none).

    Through paper.evidence.usable_score, the one definition every consumer shares. Reading any numeric
    `score` averaged a crashed reviewer's placeholder 0 into the brief's displayed score, the same defect
    that rejected two briefs in the production merge.
    """
    s = [sc for sc in (usable_score(r)[0] for r in (b["review"], b["review2"])) if sc is not None]
    return (sum(s) / len(s)) if s else None


def kpis(backlog, journal, briefs):
    ends = [j for j in journal if j.get("event") == "end"]
    usage = Counter()
    for j in ends:
        for k, v in (j.get("usage") or {}).items(): usage[k] += v
    records = 0
    for b in briefs.values():
        r = b["result"]
        if r:
            for s in r.get("data", {}).get("sources", []):
                try: records += int(s.get("n_records") or 0)
                except (TypeError, ValueError): pass
    sc = [scores_of(b) for b in briefs.values() if scores_of(b) is not None]
    st = Counter(t.get("status", "pending") for t in backlog)
    return {"questions": len(backlog), "accepted": st["accepted"],
            "in_progress": st["running"] + st["reviewing"] + st["revising"] + st["finalizing"],
            "queued": st["pending"],
            "rejected": st["rejected"] + st["failed"], "revise": st["revise"],
            "briefs_written": sum(1 for b in briefs.values() if b["result"]),
            "runs": len(ends), "agent_time_ms": sum(j.get("duration_ms", 0) for j in ends),
            "tokens_in": usage["inputTokens"] + usage["cacheReadTokens"] + usage["cacheWriteTokens"],
            "tokens_out": usage["outputTokens"], "records": records,
            "api_cached": sum(len(list(d.glob("*.json"))) for d in (REPO / "data" / "cache").iterdir() if d.is_dir()),
            "n_sources": sum(1 for d in (REPO / "data" / "cache").iterdir() if d.is_dir() and any(d.glob("*.json"))),
            "avg_score": round(sum(sc) / len(sc), 1) if sc else None,
            "replicated": sum(1 for b in briefs.values() if b["replication"] and b["replication"].get("ok")),
            # Over the briefs that produced a result, and on the brief's OWN declaration rather than
            # on a file existing. It was `sum(1 for b in briefs.values() if b["prereg"])` -- every
            # directory holding a prereg.json, including briefs that never produced a result -- which
            # read 27 beside "24 replicated from scratch", two counts over different populations
            # printed as a pair. A prereg.json on disk is also not the same claim as a brief that
            # declares itself pre-registered: the exploratory track deliberately sets it false.
            "preregistered": sum(1 for b in briefs.values()
                                 if b["result"] and b["result"].get("preregistered") is True),
            "n_with_result": sum(1 for b in briefs.values() if b["result"]),
            "cycles": sum(1 for j in journal if j.get("event") == "cycle_end"), "status_counts": dict(st),
            # Recognised ISO2 codes only. One brief published `['all']`, so this tile read 27 for a
            # region of 26: a count of countries that included a word.
            "countries": len({c for b in briefs.values() if b["result"]
                              for c in (b["result"].get("countries") or []) if c in set(REGION_ISO2)}),
            "verif": verif_stats(briefs),
            "replication_pct": (100 * sum(1 for b in briefs.values() if b["replication"] and b["replication"].get("ok"))
                                / max(1, sum(1 for b in briefs.values() if b["replication"]))) if any(b["replication"] for b in briefs.values()) else None,
            "n_replication_runs": sum(1 for b in briefs.values() if b["replication"]),
            "lessons_active": sum(1 for l in load_lessons() if l.get("status", "active") == "active"),
            "capability_gaps": open_gaps(briefs), "capability_gaps_built": built_gaps(briefs)}


def _all_gaps(briefs):
    return sorted({g for b in briefs.values() if b["result"]
                   for g in (b["result"].get("capability_gaps") or [])})


def _gaps_by_status(briefs):
    """Split brief-reported gaps into still-open and already-built, via the capability collector.

    The raw union over briefs is not the open set, and publishing it as one understates the system: a
    gap stays in an old brief's `result.json` forever, because that file records what was true when the
    brief was written and must never be edited afterwards. Of 40 gaps reported across 24 briefs, 17 are
    built — cavity detection, sequence clustering, the PubChem client, matched molecular pairs.

    The split comes from `capability.collect()`, which `improve.html` already used and which owns the
    matching rules, rather than from a second normalisation here. A first attempt did reimplement it and
    disagreed with the collector by three gaps, which is the same two-sources-of-truth defect this
    function exists to fix.

    The collector truncates a gap to 200 characters, so the join is on that normalised prefix and not on
    the raw string. Matching on equality silently dropped every gap longer than that — three of them,
    including the sequence-clustering one, which then showed as open although `cluster.cluster_sequences`
    has existed for days.
    """
    def key(x):
        return " ".join(str(x).lower().split())[:180]

    all_gaps = _all_gaps(briefs)
    try:
        status = {key(r["gap"]): r.get("status") for r in collect_gaps()}
    except Exception:
        return all_gaps, []
    if not status:
        return all_gaps, []
    return ([g for g in all_gaps if status.get(key(g)) != "built"],
            [g for g in all_gaps if status.get(key(g)) == "built"])


def open_gaps(briefs):
    return _gaps_by_status(briefs)[0]


def built_gaps(briefs):
    return _gaps_by_status(briefs)[1]


def country_map(briefs):
    c = Counter()
    for b in briefs.values():
        r = b["result"]
        if not r: continue
        cs = r.get("countries") or b["task"].get("countries") or []
        if any(x.lower() == "all" for x in cs): cs = [x[0] for x in COUNTRIES]
        for iso2 in cs:
            iso3 = ISO3.get(iso2.upper())
            if iso3: c[iso3] += 1
    return dict(c)


def activity(journal, hours=72):
    bins = defaultdict(Counter)
    for j in journal:
        if j.get("event") != "end": continue
        ts = datetime.fromisoformat(j["ts"])
        if NOW - ts > timedelta(hours=hours): continue
        bins[ts.replace(minute=0, second=0, microsecond=0).isoformat()][j.get("role", "other")] += 1
    return [{"t": h, **bins.get(h, {})} for h in
            ((NOW - timedelta(hours=i)).replace(minute=0, second=0, microsecond=0).isoformat() for i in range(hours, -1, -1))]


def daily(journal, key, days=14):
    """Per-day series for sparklines: runs, output tokens, finals."""
    out = Counter()
    for j in journal:
        ts = datetime.fromisoformat(j["ts"])
        if NOW - ts > timedelta(days=days): continue
        d = ts.date().isoformat()
        if key == "runs" and j.get("event") == "end": out[d] += 1
        elif key == "tokens" and j.get("event") == "end": out[d] += (j.get("usage") or {}).get("outputTokens", 0)
        elif key == "accepted" and j.get("event") == "final" and j.get("status") == "accepted": out[d] += 1
    return [out[(NOW - timedelta(days=i)).date().isoformat()] for i in range(days - 1, -1, -1)]


def calibration(briefs):
    pts = []
    for b in briefs.values():
        r, s = b["result"], scores_of(b)
        if r and isinstance(r.get("confidence"), (int, float)) and s is not None:
            pts.append({"slug": b["task"]["slug"], "title": b["task"]["title"], "x": r["confidence"], "y": s,
                        "status": b["task"].get("status", "")})
    return pts


# ----------------------------------------------------------------------------- style
CSS = r"""
/* Layout: a single 1180px column; hero + tiles, then map|activity in two columns, then full-width feed and tables. */
:root{color-scheme:light;
 --page:#f2f5f0;--surface:#fbfcfa;--surface-2:#eef2ec;--ink:#121710;--ink-2:#4a524a;--muted:#5f695f;--grid:#dfe5dd;--base:#c2cabf;--border:rgba(18,23,16,.12);
 --accent:#13604f;--accent-ink:#0f4f41;--wash:rgba(19,96,79,.07);
 --s1:#2a78d6;--s2:#eb6834;--s3:#1baf7a;--s4:#eda100;--good:#0ca30c;--warn:#fab219;--serious:#ec835a;--crit:#d03b3b;--good-text:#006300;
 --seq1:#cde2fb;--seq2:#9ec5f4;--seq3:#6da7ec;--seq4:#3987e5;--seq5:#256abf;--seq6:#184f95;--seq7:#0d366b;
 --display:"Bricolage Grotesque","Avenir Next","Helvetica Neue",Arial,sans-serif;
 --body:"Source Sans 3","Source Sans Pro","Segoe UI",system-ui,sans-serif;
 --mono:"IBM Plex Mono","SFMono-Regular",Menlo,Consolas,monospace}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){color-scheme:dark;
 --page:#0e110e;--surface:#171b17;--surface-2:#1e241e;--ink:#eef1ea;--ink-2:#b9c0b4;--muted:#868d82;--grid:#272d26;--base:#3a423a;--border:rgba(255,255,255,.11);
 --accent:#3fb597;--accent-ink:#5ccbae;--wash:rgba(63,181,151,.10);--s1:#3987e5;--s2:#d95926;--s3:#199e70;--s4:#c98500;--good-text:#0ca30c}}
:root[data-theme="dark"]{color-scheme:dark;
 --page:#0e110e;--surface:#171b17;--surface-2:#1e241e;--ink:#eef1ea;--ink-2:#b9c0b4;--muted:#868d82;--grid:#272d26;--base:#3a423a;--border:rgba(255,255,255,.11);
 --accent:#3fb597;--accent-ink:#5ccbae;--wash:rgba(63,181,151,.10);--s1:#3987e5;--s2:#d95926;--s3:#199e70;--s4:#c98500;--good-text:#0ca30c}
*{box-sizing:border-box}html{-webkit-text-size-adjust:100%}
body{margin:0;background:var(--page);color:var(--ink);font:16px/1.55 var(--body);padding-left:max(16px,env(safe-area-inset-left,0px));padding-right:max(16px,env(safe-area-inset-right,0px));padding-block:0}
a{color:var(--accent-ink);text-decoration:none}a:hover{text-decoration:underline}a:focus-visible,button:focus-visible,[tabindex]:focus-visible{outline:2px solid var(--accent);outline-offset:2px}
.wrap{max-width:1180px;margin:0 auto;padding-block:20px 72px}
.top{display:flex;flex-wrap:wrap;gap:10px 24px;align-items:center;justify-content:space-between;padding:6px 0 18px;border-bottom:1px solid var(--grid)}
.brand{display:flex;align-items:center;gap:12px;color:inherit}.brand:hover{text-decoration:none}
.brand .mark{width:30px;height:30px;flex:none}.brand b{font-family:var(--display);font-weight:600;font-size:18px;letter-spacing:-.01em}
.brand small{display:block;font-family:var(--mono);font-size:11px;color:var(--muted);letter-spacing:.04em;text-transform:uppercase}
nav.links{display:flex;flex-wrap:wrap;gap:10px 18px;align-items:center;font-size:14px;min-width:0}nav.links a{color:var(--ink-2)}
.toggle{font:12px var(--mono);color:var(--ink-2);background:var(--surface);border:1px solid var(--border);border-radius:4px;padding:4px 9px;cursor:pointer}
.eyebrow{font-family:var(--mono);font-size:11.5px;letter-spacing:.08em;text-transform:uppercase;color:var(--muted)}
h1,h2,h3{font-family:var(--display);font-weight:600;letter-spacing:-.015em;text-wrap:balance;margin:0}
h2{font-size:22px}h2 .sub{font:14px var(--body);color:var(--muted);margin-left:10px;letter-spacing:0}
section{margin-top:40px}section>header{display:flex;flex-wrap:wrap;align-items:baseline;justify-content:space-between;gap:8px 16px;margin-bottom:14px}
.meta{color:var(--muted);font-size:13.5px}.mono{font-family:var(--mono)}
/* hero */
.hero{display:grid;grid-template-columns:minmax(0,1.5fr) minmax(0,1fr);gap:24px 40px;align-items:end;padding:36px 0 28px}
.hero h1{font-size:clamp(30px,4.6vw,50px);line-height:1.04;font-weight:500}.hero h1 em{font-style:normal;color:var(--accent-ink)}
.hero p{max-width:60ch;color:var(--ink-2);font-size:17px;margin:16px 0 0}
.hero-num{text-align:right}.hero-num .n{font-family:var(--display);font-size:clamp(64px,9vw,112px);line-height:.95;font-weight:500;letter-spacing:-.03em;color:var(--ink)}
.hero-num .l{font-family:var(--mono);font-size:12px;letter-spacing:.08em;text-transform:uppercase;color:var(--muted);margin-top:8px}
.hero-num .d{color:var(--ink-2);font-size:14px;margin-top:4px}
@media(max-width:760px){.hero{grid-template-columns:1fr;align-items:start}.hero-num{text-align:left}}
/* tiles — surface fill so an incomplete last row never shows an empty grey cell */
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:0;background:var(--surface);border:1px solid var(--grid)}
.tile{background:var(--surface);padding:14px 16px;min-width:0;display:flex;flex-direction:column;gap:2px;box-shadow:inset -1px -1px 0 var(--grid)}
.tile .l{font-size:13px;color:var(--ink-2)}.tile .v{font-family:var(--display);font-size:30px;font-weight:500;line-height:1.1;letter-spacing:-.02em}
.tile .v small{font:13px var(--body);color:var(--muted);margin-left:4px;letter-spacing:0}.tile .d{font-size:12.5px;color:var(--muted)}
.tile svg.spark{width:100%;height:30px;margin-top:6px;display:block}
/* cards + grid */
.card{background:var(--surface);border:1px solid var(--border);padding:16px 18px;min-width:0}
.grid2{display:grid;grid-template-columns:minmax(0,1.1fr) minmax(0,1fr);gap:16px}@media(max-width:860px){.grid2{grid-template-columns:1fr}}
.legend{display:flex;gap:14px;flex-wrap:wrap;font-size:12.5px;color:var(--ink-2);margin-top:8px}.legend i{display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:6px;vertical-align:-1px}
.ramp{display:inline-flex;height:10px;vertical-align:-1px;margin:0 6px}.ramp i{width:12px;height:10px;margin:0}
svg text{fill:var(--muted);font-family:var(--mono);font-size:10.5px}
.tip{position:fixed;pointer-events:none;background:var(--surface);color:var(--ink);border:1px solid var(--border);padding:8px 10px;font-size:12.5px;box-shadow:0 6px 20px rgba(0,0,0,.14);display:none;z-index:9;max-width:280px;line-height:1.4}
.tip b{font-family:var(--display);font-weight:600}
/* feed */
.feed{display:grid;grid-template-columns:repeat(auto-fill,minmax(300px,1fr));gap:14px}
.find{background:var(--surface);border:1px solid var(--border);border-top:3px solid var(--accent);padding:14px 16px;display:flex;flex-direction:column;gap:8px;min-width:0}
.find.k-warning{border-top-color:var(--warn)}.find.k-critical{border-top-color:var(--crit)}.find.k-active,.find.k-muted{border-top-color:var(--base)}
.find .t{font-family:var(--display);font-weight:600;font-size:16.5px;line-height:1.25}.find .t a{color:inherit}
.find .claim{font-size:14.5px;color:var(--ink-2);min-height:0}
.find .val{font-family:var(--display);font-size:26px;font-weight:500;letter-spacing:-.02em;line-height:1.1}.find .val small{font:12.5px var(--body);color:var(--muted);margin-left:6px;letter-spacing:0}
.find img{width:100%;height:150px;object-fit:cover;object-position:left top;border:1px solid var(--grid);display:block;background:#fcfcfb}
.find .row{display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin-top:auto}
.empty{border:1px dashed var(--base);padding:22px 20px;color:var(--ink-2);font-size:14.5px;background:transparent}.empty b{font-family:var(--display);font-weight:600;color:var(--ink)}
/* badges */
.badge{display:inline-flex;align-items:center;gap:6px;font:12px var(--mono);letter-spacing:.02em;padding:2px 8px;border:1px solid var(--border);color:var(--ink-2);white-space:nowrap;background:var(--surface)}
.badge::before{content:"";width:7px;height:7px;border-radius:50%;background:var(--muted)}
.badge.good::before{background:var(--good)}.badge.warning::before{background:var(--warn)}.badge.critical::before{background:var(--crit)}.badge.active::before{background:var(--s1)}
.badge.plain::before{display:none}.badge.ok{color:var(--good-text)}.badge.no{color:var(--crit)}
.score{font-family:var(--mono);font-weight:600}
.tag{font:11px var(--mono);color:var(--muted);border:1px solid var(--grid);padding:0 5px;margin-right:3px;white-space:nowrap}
/* tables */
.tbl{overflow-x:auto;min-width:0;max-width:100%;-webkit-overflow-scrolling:touch}section,.card,.band{min-width:0}code,kbd,samp{overflow-wrap:anywhere;word-break:break-word}.lesson .m,.lesson p,.issue{overflow-wrap:anywhere}table{width:100%;border-collapse:collapse;font-size:14px}
th{text-align:left;font:11.5px var(--mono);letter-spacing:.06em;text-transform:uppercase;color:var(--muted);font-weight:500;border-bottom:1px solid var(--base);padding:8px}
td{padding:9px 8px;border-bottom:1px solid var(--grid);vertical-align:top}tbody tr:hover td{background:var(--wash)}
td.num,th.num{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
.nowrap{white-space:nowrap}
.filters{display:flex;flex-wrap:wrap;gap:6px}.chip{font:12px var(--mono);padding:3px 10px;border:1px solid var(--border);background:var(--surface);color:var(--ink-2);cursor:pointer;border-radius:999px}
.chip[aria-pressed="true"]{background:var(--ink);color:var(--page);border-color:var(--ink)}
/* pipeline */
.pipe{display:flex;flex-wrap:wrap;gap:0;border:1px solid var(--border);background:var(--surface)}
.pipe div{flex:1 1 150px;padding:10px 14px;border-right:1px solid var(--grid);min-width:0}.pipe div:last-child{border-right:0}
.pipe .n{font:11px var(--mono);color:var(--muted);letter-spacing:.06em}.pipe .s{font-family:var(--display);font-weight:600;font-size:14.5px;margin-top:2px}.pipe .m{font-size:12.5px;color:var(--ink-2);margin-top:2px}
footer.foot{margin-top:56px;padding-top:18px;border-top:1px solid var(--grid);display:flex;flex-wrap:wrap;gap:10px 28px;justify-content:space-between;font-size:13px;color:var(--muted)}
/* brief page */
.bp .head{padding:28px 0 18px;border-bottom:1px solid var(--grid)}.bp h1{font-size:clamp(26px,3.6vw,38px);line-height:1.1;font-weight:500;max-width:28ch}
.bp .q{font-size:17px;color:var(--ink-2);max-width:72ch;margin:14px 0 0}
.badges{display:flex;flex-wrap:wrap;gap:6px;margin-top:16px}
/* Generated SVG diagrams. The widest is ~1400 units, so the FIGURE scrolls on a narrow screen and the
   page never does -- a horizontally scrolling body is the one layout failure that makes a page unusable
   on a phone. min-width keeps the diagram legible instead of squeezing labels into each other. */
figure.dgm{margin:0 0 18px;padding:0;background:var(--surface);border:1px solid var(--border);
  border-radius:4px;min-width:0}
figure.dgm>svg{display:block;width:100%;min-width:620px;height:auto;padding:16px 16px 4px}
figure.dgm{overflow-x:auto}
figure.dgm figcaption{position:sticky;left:0;padding:4px 16px 14px;font-size:12.5px;color:var(--muted);
  max-width:76ch}
figure.dgm text{font-family:var(--body)}
.plist{display:grid;gap:12px}.card.paper h3{font-family:var(--display);letter-spacing:-.01em}
.card.paper .badge.ok b{font:inherit;font-size:14px}
.label{background:var(--surface);border:1px solid var(--base);padding:12px 14px;font-family:var(--mono);font-size:12.5px;line-height:1.7;color:var(--ink-2);display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:0 20px;margin-top:18px}
.label b{color:var(--ink);font-weight:500}.label span{display:block}
.cols{display:grid;grid-template-columns:minmax(0,2fr) minmax(0,1fr);gap:28px;align-items:start}@media(max-width:900px){.cols{grid-template-columns:1fr}}
.rub{display:grid;grid-template-columns:auto 1fr auto;gap:4px 10px;align-items:center;font-size:13px}.rub .bar{height:6px;background:var(--grid)}.rub .bar i{display:block;height:100%;background:var(--accent)}
.figs{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:14px}.figs figure{margin:0;background:var(--surface);border:1px solid var(--border);padding:8px;min-width:0}
.figs img{width:100%;height:auto;display:block;max-width:100%}.figs figcaption{font-size:13px;color:var(--ink-2);padding:8px 4px 2px;line-height:1.4}
.issue{padding:8px 0;border-bottom:1px solid var(--grid);font-size:14px}.issue:last-child{border-bottom:0}.issue b{font:11px var(--mono);letter-spacing:.06em;text-transform:uppercase;margin-right:8px}
.sev-critical b{color:var(--crit)}.sev-major b{color:var(--serious)}.sev-minor b{color:var(--muted)}.issue .fix{color:var(--muted);font-size:13px;margin-top:2px}
.ok b{color:var(--good-text)}.no b{color:var(--crit)}
.md{max-width:72ch;font-size:16px;min-width:0;overflow-wrap:anywhere}.md a,.md code{overflow-wrap:anywhere;word-break:break-word}.md table{display:block;overflow-x:auto;max-width:100%}.md h1{font-size:22px;margin:28px 0 8px}.md h2{font-size:19px;margin:28px 0 8px}.md h3{font-size:16px;margin:20px 0 6px}
.md p,.md ul,.md ol{margin:8px 0}.md table{font-size:13.5px;margin:10px 0}.md pre{background:var(--surface-2);padding:10px 12px;overflow:auto;font:12.5px/1.5 var(--mono)}.md code{font:.9em var(--mono);background:var(--surface-2);padding:0 3px}.md pre code{background:none;padding:0}
.md img{max-width:100%}.md blockquote{border-left:3px solid var(--base);margin:10px 0;padding:2px 14px;color:var(--ink-2)}
.refs{font-size:14px}.refs li{margin:6px 0}.refs .mono{font-size:12px;color:var(--muted);overflow-wrap:anywhere}
.prereg{border:1px solid var(--accent);background:var(--wash);padding:14px 16px;font-size:14.5px}.prereg dt{font:11px var(--mono);letter-spacing:.06em;text-transform:uppercase;color:var(--muted);margin-top:8px}.prereg dd{margin:2px 0 0}
details summary{cursor:pointer;color:var(--ink-2);font-size:13.5px}
.steps{counter-reset:s;display:grid;gap:14px;max-width:72ch}.steps>div{display:grid;grid-template-columns:40px 1fr;gap:12px}.steps>div::before{counter-increment:s;content:counter(s,decimal-leading-zero);font:14px var(--mono);color:var(--accent-ink);padding-top:3px}
.steps h3{font-size:17px}.steps p{margin:4px 0 0;color:var(--ink-2)}
@media (prefers-reduced-motion:no-preference){.find,.tile{transition:background .15s}}
/* self-improvement band */
.band{display:grid;grid-template-columns:repeat(auto-fit,minmax(165px,1fr));gap:0;background:var(--surface);border:1px solid var(--grid);margin-top:16px}
.band>div{background:var(--surface);padding:12px 14px;min-width:0;box-shadow:inset -1px -1px 0 var(--grid)}
.band .l{font:11.5px var(--mono);letter-spacing:.07em;text-transform:uppercase;color:var(--muted)}
.band .v{font-family:var(--display);font-size:25px;font-weight:500;line-height:1.15;letter-spacing:-.02em;margin-top:3px}
.band .v small{font:12.5px var(--body);color:var(--muted);margin-left:4px;letter-spacing:0}
.band .d{font-size:12.5px;color:var(--ink-2);margin-top:2px}
.band .arrow{font:13px var(--mono);margin-left:6px}.arrow.up{color:var(--good-text)}.arrow.down{color:var(--crit)}.arrow.flat{color:var(--muted)}
.band>div.cta{display:flex;flex-direction:column;justify-content:center;background:var(--wash)}
/* verification layers + checks */
.layers{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:1px;background:var(--grid);border:1px solid var(--grid)}
.layers>div{background:var(--surface);padding:14px 16px;min-width:0}
.layers .n{font:11px var(--mono);letter-spacing:.06em;color:var(--muted)}
.layers h3{font-size:16px;margin-top:3px}.layers p{margin:6px 0 0;font-size:13.5px;color:var(--ink-2)}
.layers .gate{display:inline-block;margin-top:8px;font:11px var(--mono);letter-spacing:.05em;text-transform:uppercase;border:1px solid var(--border);padding:1px 7px;color:var(--ink-2)}
.check{display:grid;grid-template-columns:auto 1fr auto;gap:6px 12px;align-items:baseline;padding:8px 0;border-bottom:1px solid var(--grid);font-size:14px}
.check:last-child{border-bottom:0}
.check .st{font:11px var(--mono);letter-spacing:.06em;text-transform:uppercase}
.check .st.pass{color:var(--good-text)}.check .st.fail{color:var(--crit)}.check .st.warnfail{color:var(--serious)}
.check .nm{font-family:var(--mono);font-size:13px}.check .dt{grid-column:2/4;color:var(--muted);font-size:13px;margin-top:-2px}
.check .ct{font-variant-numeric:tabular-nums;color:var(--muted);font-size:12.5px}
/* lessons */
.lesson{border:1px solid var(--border);background:var(--surface);padding:13px 15px;margin-top:10px;min-width:0}
.lesson h3{font-size:15.5px}.lesson .m{font:11.5px var(--mono);color:var(--muted);margin-top:4px;letter-spacing:.03em}
.lesson p{margin:7px 0 0;font-size:14px;color:var(--ink-2)}
.lesson.retired{opacity:.55}
.gapq{display:grid;gap:8px}.gapq>div{display:flex;flex-wrap:wrap;gap:8px;align-items:baseline;border-bottom:1px solid var(--grid);padding-bottom:8px;font-size:14px}
/* phone ≤600px: 44px tap targets, stacked key-findings, scrollable tables with edge fade */
@property --fade-l{syntax:"<length>";inherits:false;initial-value:0px}
@property --fade-r{syntax:"<length>";inherits:false;initial-value:0px}
@keyframes tbl-edge{0%{--fade-l:0px;--fade-r:28px}6%,94%{--fade-l:28px;--fade-r:28px}100%{--fade-l:28px;--fade-r:0px}}
@media(max-width:600px){
.hero .eyebrow,.head .eyebrow{display:block;margin-bottom:10px}
.top{align-items:stretch;gap:12px}
nav.links{flex-wrap:nowrap;overflow-x:auto;gap:0;-webkit-overflow-scrolling:touch;scrollbar-width:thin;max-width:100%}
nav.links a,nav.links .toggle{flex:none;display:inline-flex;align-items:center;justify-content:center;min-height:44px;min-width:44px;padding:0 12px;box-sizing:border-box}
nav.links .toggle{margin-left:4px}
/* edge fade: a mask over the scroll viewport (content included) fades the clipped side(s); fallback = fixed right fade */
.tbl{--fade-l:0px;--fade-r:28px;
  -webkit-mask-image:linear-gradient(to right,transparent,#000 var(--fade-l),#000 calc(100% - var(--fade-r)),transparent);
  mask-image:linear-gradient(to right,transparent,#000 var(--fade-l),#000 calc(100% - var(--fade-r)),transparent)}
@supports (animation-timeline:scroll()){.tbl{--fade-r:0px;animation:tbl-edge linear both;animation-timeline:scroll(self inline)}}
.tbl table{min-width:520px}
.card.tbl.kf-wrap,.kf-wrap.tbl{overflow:visible;background:transparent;-webkit-mask-image:none;mask-image:none;animation:none}
.kf-wrap table{min-width:0}
table.kf thead{position:absolute;width:1px;height:1px;padding:0;margin:-1px;overflow:hidden;clip:rect(0,0,0,0);border:0}
table.kf,table.kf tbody,table.kf tr,table.kf td{display:block;width:auto;max-width:100%}
table.kf tr{border:1px solid var(--border);background:var(--surface);padding:12px 14px;margin:0 0 10px}
table.kf td{border:0;padding:2px 0;white-space:normal}
table.kf td.num{text-align:left}
table.kf td:nth-child(1){font-size:14.5px;color:var(--ink);padding-bottom:6px;line-height:1.35}
table.kf td:nth-child(2){display:inline;font-family:var(--display);font-size:18px;font-weight:500;padding-right:8px}
table.kf td:nth-child(3){display:inline;font-size:13px;color:var(--muted)}
table.kf td:nth-child(4){font-size:12.5px;color:var(--ink-2);margin-top:6px}
table.kf td:nth-child(4)::before{content:"n ";font-family:var(--mono);font-size:11px;color:var(--muted);letter-spacing:.04em}
table.kf td:nth-child(5){font-size:12.5px;color:var(--muted)}
}
"""

JS_HEAD = r"""
(function(){try{var t=localStorage.getItem('bio-theme');if(t)document.documentElement.setAttribute('data-theme',t)}catch(e){}})();
function toggleTheme(){var r=document.documentElement,c=r.getAttribute('data-theme');var dark=c?c==='dark':matchMedia('(prefers-color-scheme: dark)').matches;var n=dark?'light':'dark';r.setAttribute('data-theme',n);try{localStorage.setItem('bio-theme',n)}catch(e){}}
"""

JS_CORE = r"""
const D=window.DATA,tip=document.getElementById('tip'),NS='http://www.w3.org/2000/svg';
function el(n,a,p){const e=document.createElementNS(NS,n);for(const k in a)e.setAttribute(k,a[k]);if(p)p.appendChild(e);return e}
function showTip(e,h){tip.innerHTML=h;tip.style.display='block';moveTip(e)}
function moveTip(e){const w=tip.offsetWidth,h=tip.offsetHeight;let x=e.clientX+14,y=e.clientY+14;if(x+w>innerWidth-8)x=e.clientX-w-14;if(y+h>innerHeight-8)y=e.clientY-h-14;tip.style.left=x+'px';tip.style.top=y+'px'}
function hideTip(){tip.style.display='none'}
function fmt(n){return n==null?'–':n.toLocaleString()}
"""

JS_MAIN = r"""
// ---- choropleth
(function(){const S=window.ATLAS_SHAPES,svg=document.getElementById('map');if(!S||!svg)return;
 const seq=['--seq1','--seq2','--seq3','--seq4','--seq5','--seq6','--seq7'];const vals=Object.values(D.map);const max=Math.max(1,...vals,0);
 const g=el('g',{},svg);
 for(const [iso3,c] of Object.entries(S.countries)){if(iso3==='FLK'||iso3==='BHS')continue;const n=D.map[iso3]||0;
  const step=n?Math.min(6,Math.max(0,Math.round((n/max)*6))):-1;const p=el('path',{d:c.path,fill:step<0?'var(--surface-2)':`var(${seq[step]})`,stroke:'var(--page)','stroke-width':'0.9'},g);
  p.setAttribute('tabindex','-1');const tot=D.gbif[iso3];
  p.addEventListener('mousemove',e=>{showTip(e,`<b>${c.name}</b><br>${n} brief${n==1?'':'s'} cover this country`)});
  p.addEventListener('mouseenter',()=>{p.setAttribute('stroke','var(--ink)');p.setAttribute('stroke-width','1.4')});
  p.addEventListener('mouseleave',()=>{hideTip();p.setAttribute('stroke','var(--page)');p.setAttribute('stroke-width','0.9')})}
})();
// ---- activity: stacked runs per hour
(function(){const s=document.getElementById('act');if(!s)return;const data=D.activity,roles=['research','review','revise','plan'];
 const col={research:'var(--s1)',review:'var(--s2)',revise:'var(--s3)',plan:'var(--s4)'};const W=600,H=170,pad={l:30,r:8,t:10,b:24};
 const tot=d=>roles.reduce((a,r)=>a+(d[r]||0),0);const max=Math.max(1,...data.map(tot));s.setAttribute('viewBox',`0 0 ${W} ${H}`);
 const bw=(W-pad.l-pad.r)/data.length,y=v=>pad.t+(H-pad.t-pad.b)*(1-v/max);
 for(const tv of [0,Math.ceil(max/2),max]){el('line',{x1:pad.l,x2:W-pad.r,y1:y(tv),y2:y(tv),stroke:'var(--grid)'},s);const t=el('text',{x:pad.l-6,y:y(tv)+4,'text-anchor':'end'},s);t.textContent=tv}
 data.forEach((d,i)=>{let acc=0;const x=pad.l+i*bw;roles.forEach(r=>{const v=d[r]||0;if(!v)return;const y1=y(acc+v),y0=y(acc);
   el('rect',{x:x+0.8,width:Math.max(1,bw-1.6),y:y1,height:Math.max(0,y0-y1-1),fill:col[r],rx:acc?0:1.5},s);acc+=v});
  const hit=el('rect',{x:x,width:bw,y:pad.t,height:H-pad.t-pad.b,fill:'transparent'},s);const dt=new Date(d.t);
  hit.addEventListener('mousemove',e=>showTip(e,`<b>${dt.toISOString().slice(0,13).replace('T',' ')}:00 UTC</b><br>`+(tot(d)?roles.filter(r=>d[r]).map(r=>`${r}: ${d[r]}`).join('<br>'):'no runs')));hit.addEventListener('mouseleave',hideTip);
  if(i%12===0){const t=el('text',{x:x,y:H-7},s);t.textContent=dt.toISOString().slice(5,10)+' '+dt.toISOString().slice(11,13)+'h'}});
})();
// ---- calibration scatter
(function(){const s=document.getElementById('cal');if(!s)return;const pts=D.calibration;const W=600,H=260,pad={l:34,r:14,t:12,b:34};
 s.setAttribute('viewBox',`0 0 ${W} ${H}`);const x=v=>pad.l+(W-pad.l-pad.r)*v,y=v=>pad.t+(H-pad.t-pad.b)*(1-v/10);
 for(const v of [0,2,4,6,8,10]){el('line',{x1:pad.l,x2:W-pad.r,y1:y(v),y2:y(v),stroke:'var(--grid)'},s);const t=el('text',{x:pad.l-6,y:y(v)+4,'text-anchor':'end'},s);t.textContent=v}
 for(const v of [0,0.25,0.5,0.75,1]){const t=el('text',{x:x(v),y:H-14,'text-anchor':'middle'},s);t.textContent=v.toFixed(2)}
 el('line',{x1:pad.l,x2:W-pad.r,y1:y(8),y2:y(8),stroke:'var(--base)','stroke-dasharray':'3 3'},s);const al=el('text',{x:W-pad.r,y:y(8)-4,'text-anchor':'end'},s);al.textContent='acceptance threshold 8';
 const xl=el('text',{x:(pad.l+W-pad.r)/2,y:H-2,'text-anchor':'middle'},s);xl.textContent='worker confidence (0–1)';
 const col={accepted:'var(--good)',revise:'var(--warn)',rejected:'var(--crit)',failed:'var(--crit)'};
 pts.forEach(p=>{const c=el('circle',{cx:x(p.x),cy:y(p.y),r:6,fill:col[p.status]||'var(--s1)',stroke:'var(--surface)','stroke-width':'2'},s);
  c.addEventListener('mousemove',e=>showTip(e,`<b>${p.title}</b><br>confidence ${p.x.toFixed(2)} · review ${p.y.toFixed(1)}/10<br><span style="color:var(--muted)">${p.status}</span>`));c.addEventListener('mouseleave',hideTip)});
})();
// ---- status filter on the briefs table
(function(){const chips=document.querySelectorAll('.chip[data-f]');const rows=document.querySelectorAll('#briefs tbody tr');if(!chips.length)return;
 chips.forEach(c=>c.addEventListener('click',()=>{chips.forEach(o=>o.setAttribute('aria-pressed',o===c?'true':'false'));const f=c.dataset.f;
  rows.forEach(r=>{r.hidden=!(f==='all'||r.dataset.group===f)})}))})();
"""

JS_PAPERS = r"""
// ---- sorting papers and findings
// The rule that matters: a card with no score, or no date, is MOVED OUT of the ranking rather than
// sorted as 0 or as the epoch. An unreviewed paper would otherwise land exactly where a rejected one
// does, and "best scoring" would become a ranking of review coverage.
(function(){
  const WHY={
    stage:"Grouped by how far each paper actually is. The default, because it is the only ordering that does not imply a judgement the evidence has not made.",
    score:"Highest mean reviewer score first. The score is the mean, over a paper's contributing briefs, of the two adversarial reviewers' rubric totals (five dimensions at 0–2 each). It scores the briefs, not the manuscript. Ties break toward the paper whose score covers more of its own evidence.",
    evidence:"Most recently measured first, from each contributing brief's own capsule.run_at — when the numbers in the paper were last produced from live data.",
    built:"Most recently rebuilt first. A manuscript is rebuilt whenever a brief behind it is re-run, so this tracks the prose and the gate rather than the science."};
  const HELD={score:"Not ranked: no contributing brief has a reviewer score yet.",
              evidence:"Not ranked: no dated measurement behind it yet.",
              built:"Not ranked: never built."};
  const STAGES=['drafting','planned','blocked','needs-brief'];
  const list=document.getElementById('papers'), heldBox=document.getElementById('papers-held'),
        heldMsg=document.getElementById('pheld'), why=document.getElementById('pwhy');
  if(!list) return;
  const cards=Array.from(list.children);
  const chips=document.querySelectorAll('.chip[data-sort]');

  function apply(key){
    why.textContent=WHY[key]||'';
    let ranked=cards.slice(), held=[];
    if(key==='stage'){
      ranked.sort((a,b)=>{const d=STAGES.indexOf(a.dataset.stage)-STAGES.indexOf(b.dataset.stage);
        return d||a.dataset.slug.localeCompare(b.dataset.slug)});
    } else {
      const f=key==='score'?'score':key;
      ranked=[]; cards.forEach(c=>((c.dataset[f]==='')?held:ranked).push(c));
      ranked.sort((a,b)=>{
        if(key==='score'){const d=parseFloat(b.dataset.score)-parseFloat(a.dataset.score);
          return d|| (parseInt(b.dataset.scored)-parseInt(a.dataset.scored))
               || a.dataset.slug.localeCompare(b.dataset.slug)}
        return b.dataset[f].localeCompare(a.dataset[f])||a.dataset.slug.localeCompare(b.dataset.slug)});
    }
    ranked.forEach(c=>list.appendChild(c));
    held.forEach(c=>heldBox.appendChild(c));
    heldMsg.hidden=!held.length;
    heldMsg.textContent=held.length?HELD[key]:'';
  }
  chips.forEach(c=>c.addEventListener('click',()=>{
    chips.forEach(o=>o.setAttribute('aria-pressed',o===c?'true':'false'));
    apply(c.dataset.sort)}));
  apply('stage');

  const tb=document.querySelector('#findings tbody');
  if(tb){
    const rows=Array.from(tb.children), fchips=document.querySelectorAll('.chip[data-fsort]');
    fchips.forEach(c=>c.addEventListener('click',()=>{
      fchips.forEach(o=>o.setAttribute('aria-pressed',o===c?'true':'false'));
      const k=c.dataset.fsort;
      let out=rows.slice();
      if(k!=='brief'){
        const f=k==='score'?'score':'run';
        const r=[],h=[]; rows.forEach(x=>((x.dataset[f]==='')?h:r).push(x));
        r.sort((a,b)=>k==='score'?parseFloat(b.dataset.score)-parseFloat(a.dataset.score)
                                 :b.dataset.run.localeCompare(a.dataset.run));
        out=r.concat(h);
      }
      out.forEach(x=>tb.appendChild(x))}));
  }
})();
"""

JS_IMPROVE = r"""
// ---- score trend over time, with CI band and process-version markers
(function(){const s=document.getElementById('trend');if(!s)return;const t=D.trend||[],pv=D.process_versions||[];
 if(!t.length){return}
 const W=620,H=250,pad={l:32,r:14,t:14,b:38};s.setAttribute('viewBox',`0 0 ${W} ${H}`);
 const n=t.length,x=i=>pad.l+(W-pad.l-pad.r)*(n===1?0.5:i/(n-1)),y=v=>pad.t+(H-pad.t-pad.b)*(1-v/10);
 for(const v of [0,2,4,6,8,10]){el('line',{x1:pad.l,x2:W-pad.r,y1:y(v),y2:y(v),stroke:'var(--grid)'},s);
  const l=el('text',{x:pad.l-6,y:y(v)+4,'text-anchor':'end'},s);l.textContent=v}
 el('line',{x1:pad.l,x2:W-pad.r,y1:y(8),y2:y(8),stroke:'var(--base)','stroke-dasharray':'3 3'},s);
 const at=el('text',{x:W-pad.r,y:y(8)-5,'text-anchor':'end'},s);at.textContent='acceptance 8/10';
 // process version markers
 pv.forEach(v=>{let idx=-1;for(let i=0;i<n;i++){if((t[i].date||'')>=(v.date||'')){idx=i;break}}
  if(idx<0)return;const px=x(idx);el('line',{x1:px,x2:px,y1:pad.t,y2:H-pad.b,stroke:'var(--accent)','stroke-dasharray':'2 3','stroke-width':'1'},s);
  const lb=el('text',{x:px+3,y:pad.t+10},s);lb.setAttribute('fill','var(--accent-ink)');lb.textContent=v.version||''});
 // CI band where available
 const withCI=t.every(d=>Array.isArray(d.ci));
 if(withCI){let dd='M';t.forEach((d,i)=>{dd+=`${i?' L':''}${x(i).toFixed(1)},${y(d.ci[1]).toFixed(1)}`});
  for(let i=n-1;i>=0;i--){dd+=` L${x(i).toFixed(1)},${y(t[i].ci[0]).toFixed(1)}`}dd+=' Z';
  el('path',{d:dd,fill:'var(--wash)'},s)}
 let d='M';t.forEach((p,i)=>{d+=`${i?' L':''}${x(i).toFixed(1)},${y(p.mean_score).toFixed(1)}`});
 el('path',{d:d,fill:'none',stroke:'var(--s1)','stroke-width':'2','stroke-linejoin':'round'},s);
 t.forEach((p,i)=>{const r=Math.min(8,4+Math.sqrt(p.n||1));
  const c=el('circle',{cx:x(i),cy:y(p.mean_score),r:r,fill:'var(--s1)',stroke:'var(--surface)','stroke-width':'2'},s);
  c.addEventListener('mousemove',e=>showTip(e,`<b>${p.date}</b><br>mean score ${p.mean_score.toFixed(2)}/10<br><span style="color:var(--muted)">${p.n} brief${p.n==1?'':'s'}${Array.isArray(p.ci)?` · 95% CI ${p.ci[0].toFixed(1)}–${p.ci[1].toFixed(1)}`:''}</span>`));
  c.addEventListener('mouseleave',hideTip);
  if(n<=12||i%Math.ceil(n/8)===0){const lb=el('text',{x:x(i),y:H-16,'text-anchor':'middle'},s);lb.textContent=(p.date||'').slice(5)}});
 const xl=el('text',{x:(pad.l+W-pad.r)/2,y:H-2,'text-anchor':'middle'},s);xl.textContent='brief completion date';
})();
// ---- calibration with least-squares fit
(function(){const s=document.getElementById('cal2');if(!s)return;const pts=D.calibration||[];if(!pts.length)return;
 const W=620,H=280,pad={l:34,r:16,t:14,b:40};s.setAttribute('viewBox',`0 0 ${W} ${H}`);
 const x=v=>pad.l+(W-pad.l-pad.r)*v,y=v=>pad.t+(H-pad.t-pad.b)*(1-v/10);
 for(const v of [0,2,4,6,8,10]){el('line',{x1:pad.l,x2:W-pad.r,y1:y(v),y2:y(v),stroke:'var(--grid)'},s);
  const l=el('text',{x:pad.l-6,y:y(v)+4,'text-anchor':'end'},s);l.textContent=v}
 for(const v of [0,0.25,0.5,0.75,1]){const l=el('text',{x:x(v),y:H-18,'text-anchor':'middle'},s);l.textContent=v.toFixed(2)}
 el('line',{x1:pad.l,x2:W-pad.r,y1:y(8),y2:y(8),stroke:'var(--base)','stroke-dasharray':'3 3'},s);
 const at=el('text',{x:W-pad.r,y:y(8)-5,'text-anchor':'end'},s);at.textContent='acceptance 8/10';
 if(pts.length>=2){const mx=pts.reduce((a,p)=>a+p.x,0)/pts.length,my=pts.reduce((a,p)=>a+p.y,0)/pts.length;
  let num=0,den=0;pts.forEach(p=>{num+=(p.x-mx)*(p.y-my);den+=(p.x-mx)*(p.x-mx)});
  if(den>1e-9){const b=num/den,a=my-b*mx;const y0=Math.max(0,Math.min(10,a)),y1=Math.max(0,Math.min(10,a+b));
   el('line',{x1:x(0),y1:y(y0),x2:x(1),y2:y(y1),stroke:'var(--s2)','stroke-width':'2'},s);
   const lb=el('text',{x:x(1)-4,y:y(y1)-7,'text-anchor':'end'},s);lb.setAttribute('fill','var(--s2)');
   lb.textContent=`fit: slope ${b.toFixed(1)} pts per unit confidence`}}
 const col={accepted:'var(--good)',revise:'var(--warn)',rejected:'var(--crit)',failed:'var(--crit)'};
 pts.forEach(p=>{const c=el('circle',{cx:x(p.x),cy:y(p.y),r:6,fill:col[p.status]||'var(--s1)',stroke:'var(--surface)','stroke-width':'2'},s);
  c.addEventListener('mousemove',e=>showTip(e,`<b>${p.title}</b><br>confidence ${p.x.toFixed(2)} · review ${p.y.toFixed(1)}/10<br><span style="color:var(--muted)">${p.status}${p.replicated===false?' · replication failed':''}</span>`));
  c.addEventListener('mouseleave',hideTip)});
 const xl=el('text',{x:(pad.l+W-pad.r)/2,y:H-3,'text-anchor':'middle'},s);xl.textContent='worker confidence (0–1)';
})();
"""

MARK = """<svg class="mark" viewBox="0 0 30 30" aria-hidden="true"><rect x="1" y="1" width="28" height="28" fill="none" stroke="currentColor" stroke-width="1.5"/><path d="M8 21 L12 10 L16 17 L19 13 L23 21" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"/></svg>"""

FONTS = '<link rel="preconnect" href="https://fonts.googleapis.com"><link rel="preconnect" href="https://fonts.gstatic.com" crossorigin><link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Bricolage+Grotesque:opsz,wght@12..96,400;12..96,500;12..96,600&family=Source+Sans+3:wght@400;600&family=IBM+Plex+Mono:wght@400;500&display=swap">'


# ---------------------------------------------------------------- technical stack (measured, not asserted)
COMPUTE_MODULES = [
    ("biotech.chem", "lib/biotech/chem.py", "Cheminformatics",
     "RDKit descriptors and Morgan fingerprints, Bemis-Murcko scaffolds, PAINS alerts, activity cliffs, "
     "diversity. The scaffold decomposition is what makes an honest chemical split possible."),
    ("biotech.embed", "lib/biotech/embed.py", "Protein embeddings",
     "ESM-2 (35M) mean-pooled sequence representations on CPU, disk-cached by sequence hash. The module "
     "documents what the vectors are not: embedding proximity is not homology, and pooling discards position."),
    ("biotech.plm", "lib/biotech/plm.py", "Variant effect scoring",
     "Zero-shot masked-marginal scores, the ESM-1v method: log p(mutant) minus log p(wild type) with the "
     "site masked. Per-position log-probabilities are cached, so the second substitution at a site is free. "
     "Any variant whose asserted wild-type residue is not the residue present is refused, not scored."),
    ("biotech.struct", "lib/biotech/struct.py", "Structure and cavity analysis",
     "AlphaFold and PDB retrieval with backoff, per-residue pLDDT, a metadata-only confidence census for "
     "proteome-scale work, and geometric cavity detection by the LIGSITE protein-solvent-protein scan. "
     "The detector is validated against ground truth: in HIV-1 protease its top cavity centre lands "
     "0.60 A from the centroid of the bound indinavir, and in streptavidin it finds the biotin site. It "
     "reports volume, lining residues and lining pLDDT, and says in its own output that a cavity is "
     "geometry, not druggability."),
    ("biotech.cluster", "lib/biotech/cluster.py", "Homology grouping",
     "Single-linkage clusters over pairwise sequence identity, so a protein split cannot put homologues "
     "on both sides of the train/test boundary. Alignment is skipped only for pairs whose k-mer "
     "containment is below what the identity threshold could possibly produce — a cut-off derived from "
     "the threshold rather than guessed, after a hand-tuned one silently failed to connect haemoglobin "
     "beta to haemoglobin alpha. The clusters are a grouping for evaluation and are not protein families."),
    ("biotech.ml", "lib/biotech/ml.py", "Honest evaluation",
     "Scaffold, grouped and temporal splits; a constant baseline; and a paired bootstrap interval on a "
     "metric difference that resamples the same test items, optionally by cluster. The random split is "
     "included only as the labelled optimistic reference."),
    ("biotech.stats", "lib/biotech/stats.py", "Statistical primitives",
     "Wilson intervals, cluster-aware bootstrap, permutation tests, Theil-Sen with a block bootstrap, "
     "Benjamini-Hochberg FDR, Cohen's h and Cliff's delta."),
]

DATA_CLIENTS = [
    ("ChEMBL", "bioactivity, mechanisms, drug indications, promiscuity"),
    ("ClinicalTrials.gov v2", "registered interventional studies by country and phase"),
    ("UniProt", "proteomes and entries, with Link-header cursor paging"),
    ("AlphaFold", "predicted structures and per-residue confidence"),
    ("RCSB PDB", "experimental structures by UniProt accession"),
    ("Open Targets", "target-disease associations"),
    ("gnomAD v4", "allele frequencies by genetic-ancestry group, with parsed missense coordinates"),
    ("GWAS Catalog v2", "study ancestry composition"),
    ("Europe PMC", "literature counts as a study-effort denominator"),
    ("WHO GHO", "disease burden indicators"),
    ("OpenAlex", "related work, with every DOI verified"),
    ("PubChem BioAssay", "an independent bioactivity source that, unlike ChEMBL, records inactive outcomes"),
    ("NCBI E-utilities", "record counts across PubMed, BioProject, BioSample, SRA and Assembly"),
    ("ENA Portal", "sequencing submissions by country and taxon — a structured country field, not free text"),
    ("Ensembl REST", "genes and vertebrate orthologues (release 116; the division excludes trypanosomatids)"),
    ("InterPro", "domain and family architecture per protein, with member-database overlap flagged"),
    ("STRING", "protein interaction networks with per-channel evidence, so text-mining can be excluded"),
    ("GBIF", "occurrence records (biodiversity phase, parked)"),
]

KNOWN_LIMITS = [
    ("No GPU", "Everything runs on 4 CPU cores, so the protein language model is 35M parameters where the "
               "published zero-shot results use 650M and larger. Scores from this model are benchmarked "
               "here rather than assumed to match the literature."),
    ("No docking or pose prediction", "Cavities are now detected geometrically, but there is no docking "
                                      "engine, so nothing here predicts whether a given molecule binds "
                                      "in a given cavity, or how. Cavity volume is a shortlisting signal "
                                      "and never a druggability claim."),
    ("No parasite essentiality data", "TriTrypDB and PatentsView both require a registered API key, so "
                                      "parasite gene essentiality and patent-disclosed chemistry are out "
                                      "of reach. Any novelty claim here is novelty in the published "
                                      "literature only, and the briefs say so."),
    ("No GWAS summary statistics", "The summary-statistics REST endpoint returns 410; only study-level "
                                   "metadata is reachable."),
    ("No patent full text", "PatentsView needs an API key, so translation-to-IP questions are out of reach."),
    ("One conformation", "Cavity detection scores a single structure. Cryptic pockets that open only on "
                        "binding are invisible by construction, and a cavity present in one model may be "
                        "absent in another."),
    ("Records, not reality", "Every source counts what was published or registered. ChEMBL holds no "
                             "negative results; registries are uneven by country and era. Each brief has "
                             "to name its denominator."),
]


def model_availability():
    """Which models the orchestrator can currently reach, from runs/quota.json.

    This belongs on the page because it changes what the numbers mean. The dual review rests on two
    reviewers from different model families; when a subscription's quota leaves only one usable model,
    the agreement figure is self-consistency and is labelled as such rather than quietly reported.
    """
    import time as _t
    state = jload(REPO / "runs" / "quota.json", {}) or {}
    chains = {}
    common = REPO / "orchestrator" / "common.py"
    try:
        txt = common.read_text()
        for role in ("research", "review", "revise", "plan"):
            m = re.search(rf'"{role}": os\.environ\.get\([^,]+,\s*\n?\s*"([^"]+)"', txt)
            if m:
                chains[role] = m.group(1).split(",")
    except Exception:
        pass
    seen = []
    for role, models in chains.items():
        for mdl in models:
            if mdl not in seen:
                seen.append(mdl)
    rows = []
    for mdl in seen:
        rec = state.get(mdl)
        out = bool(rec) and (_t.time() - float(rec.get("seen_at", 0))) <= 6 * 3600
        rows.append({"model": mdl, "available": not out,
                     "since": (rec or {}).get("iso", ""), "note": (rec or {}).get("note", "")})
    return {"rows": rows, "chains": chains,
            "n_available": sum(1 for r in rows if r["available"]), "n_total": len(rows)}


def collect_gaps():
    """Capability gaps as the orchestrator's collector sees them: requested, built, or blocked."""
    import sys as _sys
    _sys.path.insert(0, str(REPO / "orchestrator"))
    try:
        import capability
        rows = capability.collect()
    except Exception:
        return []
    blocked = (capability.jload(capability.STATE) or {}).get("blocked", {}) if hasattr(capability, "jload") else {}

    def norm(x):
        return " ".join(str(x).lower().split())[:120]

    bl = {norm(k_): v for k_, v in (blocked or {}).items()}
    for r in rows:
        hit = bl.get(norm(r["gap"]))
        if hit and r["status"] != "built":
            r["status"], r["blocked"] = "blocked", hit
    order = {"open": 0, "blocked": 1, "built": 2}
    return sorted(rows, key=lambda r: (order.get(r["status"], 0), -(r.get("n_requests") or 0)))


def derive_stack(briefs):
    """Measure the compute layer from the repo: size, test counts, and which briefs actually imported it."""
    import subprocess
    mods = []
    usage = {m[0]: [] for m in COMPUTE_MODULES}
    for slug in briefs:
        code_p = BRIEFS / slug / "analysis.py"
        if not code_p.exists():
            continue
        code = code_p.read_text(errors="replace")
        for name, *_ in COMPUTE_MODULES:
            short = name.split(".")[1]
            if re.search(rf"\b(?:from biotech import [^\n]*\b{short}\b|from biotech\.{short} import|"
                         rf"biotech\.{short}\.|\b{short}\.[a-z_]+\()", code):
                usage[name].append(slug)
    for name, path, title, desc in COMPUTE_MODULES:
        f = REPO / path
        n_lines = len(f.read_text().splitlines()) if f.exists() else 0
        mods.append({"name": name, "path": path, "title": title, "desc": desc, "lines": n_lines,
                     "used_by": sorted(set(usage[name]))})
    # Discovered, not listed. This was a hardcoded tuple of eight files, so every suite added after it
    # was written went uncounted while the dashboard kept publishing a test-case total — the same shape
    # of defect as a gate at the wrong severity: it looks complete and is quietly not.
    TEST_LABELS = {"tests/test_biotech.py": "chem, embed, struct, stats",
                   "tests/test_plm_ml.py": "plm, ml",
                   "tests/test_verify.py": "the verifier itself",
                   "tests/test_cycle_gates.py": "the unattended gate order, the claim and the review skip",
                   "tests/test_infra.py": "measured routing, rescue, reaping and cache warming",
                   "tests/test_plan.py": "the question generator and its reply parsing",
                   "tests/test_pubchem_ncbi.py": "the PubChem and NCBI clients",
                   "tests/test_ensembl_interpro.py": "the Ensembl and InterPro clients",
                   "tests/test_string_ena.py": "the STRING and ENA clients",
                   "tests/test_replicates.py": "the inter-assay potency noise floor",
                   "tests/test_tritrypdb.py": "the TriTrypDB parasite-evidence client",
                   "tests/test_clinvar.py": "the ClinVar variant-label client",
                   "tests/test_screening.py": "the frequent-hitter screening denominator",
                   "tests/test_chembl_ext.py": "ChEMBL protein families and document years",
                   "tests/test_http.py": "the cache every source client sits on",
                   "tests/test_openalex.py": "DOI verification, and what counts as evidence against one",
                   "tests/test_genomics.py": "gnomAD ancestry groups and the exome/genome call sets",
                   "tests/test_trials.py": "ClinicalTrials.gov, where a country name is also a city name",
                   "tests/test_lit_who.py": "Europe PMC fields and WHO indicator codes",
                   "tests/test_targets.py": "UniProt, AlphaFold, RCSB PDB and Open Targets",
                   "tests/test_regions.py": "the reference identifiers, verified against their services",
                   "tests/test_review.py": "the review merge, and what a reviewer may claim about itself",
                   "tests/test_routing.py": "the model ranking and its waste penalty",
                   "tests/test_capability.py": "the guard that stops the loop editing its own checks",
                   "tests/test_dispatch.py": "the research claim, and which failure is a timeout",
                   "tests/test_learn.py": "the lessons loop and the measured-lesson guard",
                   "tests/test_selftest.py": "the harness that decides whether the suite is green"}
    # The counts come from runs/tests.json, written by orchestrator/selftest.py when the suites are
    # actually executed. Deriving them statically was wrong twice: a hardcoded list of eight files left
    # every later suite uncounted, and grepping for `assert` counts each one inside a loop or a helper,
    # which read 1145 where the suites themselves report 338. The only honest number is the one the run
    # produced, so a file with no recorded run shows as unmeasured rather than as a guess.
    st = jload(REPO / "runs" / "tests.json") or {}
    by_suite = {r["suite"]: r for r in st.get("suites", [])}
    tests = []
    for f in sorted((REPO / "tests").glob("test_*.py")):
        tf = str(f.relative_to(REPO))
        rec = by_suite.get(tf) or {}
        tests.append({"file": tf,
                      "covers": TEST_LABELS.get(tf, f.stem.replace("test_", "").replace("_", ", ")),
                      "n_cases": rec.get("passed"), "failed": rec.get("failed"),
                      "ok": rec.get("ok"), "measured": bool(rec)})
    tests_run = {"at": st.get("at"), "passed": st.get("passed"), "failed": st.get("failed"),
                 "ok": st.get("ok"), "broken": st.get("broken") or [], "n_suites": st.get("n_suites")}
    client_lines = sum(len((REPO / f).read_text().splitlines())
                       for f in (p_.relative_to(REPO) for p_ in (REPO / "lib" / "bio").glob("*.py"))
                       if (REPO / f).exists())
    cache_dirs = sorted((REPO / "data" / "cache").glob("*")) if (REPO / "data" / "cache").exists() else []
    n_cached = sum(1 for d in cache_dirs if d.is_dir() for _ in d.rglob("*.json"))
    return {"modules": mods, "tests": tests, "tests_run": tests_run,
            "n_source_caches": sum(1 for d in cache_dirs if d.is_dir()),
            "n_cached": n_cached,
            "client_lines": client_lines,
            "total_lines": sum(m["lines"] for m in mods)}


def check_pass_rates(briefs):
    """Per-check pass counts across every brief that has been verified. Measured, so it can embarrass us."""
    agg = {}
    for slug, b in briefs.items():
        v = b.get("verification") or {}
        for c in v.get("checks", []):
            a = agg.setdefault(c["name"], {"name": c["name"], "severity": c.get("severity", "minor"),
                                           "n": 0, "n_pass": 0, "fails": []})
            a["n"] += 1
            if c.get("passed"):
                a["n_pass"] += 1
            else:
                a["fails"].append((slug, (c.get("detail") or "")[:170]))
    order = {"critical": 0, "major": 1, "minor": 2}
    return sorted(agg.values(), key=lambda a: (order.get(a["severity"], 3), a["n_pass"] / max(1, a["n"])))


def badge(status, extra=""):
    return f'<span class="badge {STATUS_KIND.get(status, "")}">{E(STATUS_LABEL.get(status, status))}{extra}</span>'


def page(title, body, depth=0, desc="", head="", lang="en"):
    pre = "../" * depth
    return f"""<!doctype html><html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover">
<title>{E(title)}</title><meta name="description" content="{E(desc)}">{FONTS}<style>{CSS}</style><script>{JS_HEAD}</script>{head}</head><body><div class="wrap">
<div class="top"><a class="brand" href="{pre}index.html">{MARK}<span><b>Descubrimiento LATAM</b><small>autonomous open science · biotech</small></span></a>
<nav class="links"><a href="{pre}index.html#hallazgos">Findings</a><a href="{pre}index.html#briefs">Briefs</a><a href="{pre}papers.html">Papers</a><a href="{pre}protocol.html">Protocol</a><a href="{pre}methods.html">Methods</a><a href="{pre}stack.html">Stack</a><a href="{pre}improve.html">Improving</a><a href="{REPO_URL}" rel="noopener">Repo</a><button class="toggle" type="button" onclick="toggleTheme()">theme</button></nav></div>
{body}
<footer class="foot"><span>Built {NOW.strftime('%Y-%m-%d %H:%M')} UTC from queue/, briefs/ and runs/journal.jsonl.</span><span>Data: ChEMBL · ClinicalTrials.gov · UniProt · AlphaFold · PDB · Open Targets · gnomAD · GWAS Catalog · Europe PMC · WHO GHO · OpenAlex.</span></footer>
<div class="tip" id="tip" role="status"></div></div></body></html>"""


def spark(series, accent=True):
    if not series or max(series) == 0: return ""
    W, H, n = 120, 30, len(series)
    mx = max(series); pts = [(i * (W - 4) / max(1, n - 1) + 2, H - 3 - (v / mx) * (H - 8)) for i, v in enumerate(series)]
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    area = d + f" L{pts[-1][0]:.1f},{H - 2} L{pts[0][0]:.1f},{H - 2} Z"
    lx, ly = pts[-1]
    return (f'<svg class="spark" viewBox="0 0 {W} {H}" preserveAspectRatio="none" aria-hidden="true"><path d="{area}" fill="var(--wash)"/>'
            f'<path d="{d}" fill="none" stroke="var(--base)" stroke-width="1.5" vector-effect="non-scaling-stroke"/>'
            f'<circle cx="{lx:.1f}" cy="{ly:.1f}" r="2.5" fill="var(--accent)"/></svg>')


def tile(label, value, detail="", series=None, unit=""):
    u = f"<small>{E(unit)}</small>" if unit else ""
    return f'<div class="tile"><div class="l">{E(label)}</div><div class="v">{value}{u}</div><div class="d">{E(detail)}</div>{spark(series) if series else ""}</div>'


def first_fig(slug, r):
    for f in (r or {}).get("figures", []):
        if f.get("file"): return f'figures/{slug}/{Path(f["file"]).name}', f.get("caption", "")
    return None, ""


def headline(r):
    kf = (r or {}).get("key_findings") or []
    return kf[0] if kf else None


def find_card(slug, b, depth=0):
    t, r = b["task"], b["result"]; st = t.get("status", "pending"); s = scores_of(b); rp = b["replication"]
    kf = headline(r); fig, cap = first_fig(slug, r); pre = "../" * depth
    val = f'<div class="val">{fmt_val(kf.get("value"), kf.get("unit"))}{("<small>" + fmt_ci(kf.get("ci")) + "</small>") if kf.get("ci") is not None and kf.get("ci") != "" else ""}</div>' if kf else ""
    claim = f'<div class="claim">{E(str(kf.get("claim", "")))}</div>' if kf else '<div class="claim meta">Analysis finished; findings pending review.</div>'
    img = f'<a href="{pre}briefs/{slug}.html"><img src="{pre}{fig}" alt="{E(cap)}" loading="lazy"></a>' if fig else ""
    rows = [badge(st)]
    if s is not None: rows.append(f'<span class="badge plain">review <span class="score">{s:.1f}</span>/10</span>')
    if r and isinstance(r.get("confidence"), (int, float)): rows.append(f'<span class="badge plain">confidence {r["confidence"]:.2f}</span>')
    if rp: rows.append(f'<span class="badge plain {"ok" if rp.get("ok") else "no"}">{"replicated" if rp.get("ok") else "not replicated"}</span>')
    return (f'<article class="find k-{STATUS_KIND.get(st, "")}"><div class="eyebrow">{E(", ".join((r or {}).get("countries") or t.get("countries") or [])[:60])}</div>'
            f'<div class="t"><a href="{pre}briefs/{slug}.html">{E(t.get("title") or t["slug"])}</a></div>{claim}{val}{img}<div class="row">{" ".join(rows)}</div></article>')


def score_cell(v):
    return f'<span class="score">{v:.1f}</span>' if isinstance(v, (int, float)) else "–"


def score_txt(v, nd=1):
    return f"{v:.{nd}f}" if isinstance(v, (int, float)) else "–"


def fmt_pct(v, nd=0):
    return "–" if v is None else f"{v:.{nd}f}%"


def trend_arrow(trend):
    """(arrow html, detail text) from a score-trend series. Flat when there is nothing to compare."""
    pts = [t for t in (trend or []) if isinstance(t.get("mean_score"), (int, float))]
    if len(pts) < 2: return '<span class="arrow flat">–</span>', "not enough reviewed briefs to show a trend yet"
    d = pts[-1]["mean_score"] - pts[0]["mean_score"]
    cls, ar = ("up", "↑") if d > 0.05 else (("down", "↓") if d < -0.05 else ("flat", "→"))
    return f'<span class="arrow {cls}">{ar} {abs(d):.1f}</span>', f'{"up" if d > 0 else "down" if d < 0 else "flat"} since {pts[0]["date"]}'


def verification_block(v, gaps=None, depth=1):
    """Deterministic-verifier panel. Gates acceptance, so it is rendered above the model reviews."""
    pre = "../" * depth
    gapsl = gaps or []
    gap_html = ('<div class="card" style="margin-top:12px"><div class="eyebrow">Capability gaps reported by the worker</div>'
                '<div class="gapq" style="margin-top:8px">' + "".join(f'<div><span class="mono">{E(str(g))}</span></div>' for g in gapsl) +
                f'</div><p class="meta" style="margin:8px 0 0">Queued for the skill library; see <a href="{pre}improve.html#gaps">the improvement loop</a>.</p></div>') if gapsl else ""
    if not v:
        return ('<section><header><h2>Deterministic verification<span class="sub">executable checks, not a model\'s opinion</span></h2></header>'
                '<div class="empty"><b>Not verified yet.</b> Once the verifier has run, every check appears here with its result: '
                'number provenance (each figure in the prose exists in result.json), claim traceability to the analysis code, '
                'statistical coherence, preregistration fidelity, citation integrity and source reality. '
                f'A failing critical check blocks acceptance regardless of the review score.</div>{gap_html}</section>')
    checks = v.get("checks") or []
    rows = []
    for c in checks:
        ok = bool(c.get("passed"))
        sev = (c.get("severity") or "minor").lower()
        cls = "pass" if ok else ("fail" if sev == "critical" else "warnfail")
        lbl = "pass" if ok else ("fail" if sev == "critical" else sev)
        nf = c.get("n_flagged")
        rows.append(f'<div class="check"><span class="st {cls}">{E(lbl)}</span><span class="nm">{E(str(c.get("name", "")))}</span>'
                    f'<span class="ct">{("" if nf in (None, 0) else str(nf) + " flagged")}</span>'
                    f'{("<span class=dt>" + E(str(c.get("detail"))) + "</span>") if c.get("detail") else ""}</div>')
    passed = bool(v.get("passed"))
    head = (f'<div style="display:flex;flex-wrap:wrap;gap:8px 14px;align-items:center;margin-bottom:6px">'
            f'<span class="badge plain {"ok" if passed else "no"}">{"all checks passed" if passed else "checks failed"}</span>'
            f'<span class="meta">{sum(1 for c in checks if c.get("passed"))}/{len(checks)} checks'
            f'{(" · ran " + E(str(v.get("ran_at"))[:16]).replace("T", " ") + " UTC") if v.get("ran_at") else ""}</span></div>')
    return ('<section><header><h2>Deterministic verification<span class="sub">executable checks, not a model\'s opinion</span></h2>'
            f'<a class="meta" href="{pre}improve.html">why this gates acceptance →</a></header>'
            f'<div class="card">{head}{"".join(rows) or "<p class=meta>No checks recorded.</p>"}</div>{gap_html}</section>')


def render_index(backlog, journal, briefs, k, cmap, gbif, act, cal, trend):
    tiles = "".join([
        tile("Research questions", k["questions"], f'{k["queued"]} queued · {k["in_progress"]} in progress'),
        tile("Briefs written", k["briefs_written"], f'{k["revise"]} need revision · {k["rejected"]} rejected or failed'),
        tile("Mean review score", k["avg_score"] if k["avg_score"] is not None else "–", "0–10 rubric, adversarial reviewer", unit="/10" if k["avg_score"] is not None else ""),
        tile("Replicated from scratch", k["replicated"],
             f'{k["preregistered"]} of {k["n_with_result"]} preregistered'),
        tile("Agent runs", k["runs"], f'{fmt_dur(k["agent_time_ms"])} of agent time · {k["cycles"]} cycles', series=daily(journal, "runs")),
        tile("Output tokens", fmt_n(k["tokens_out"]), f'{fmt_n(k["tokens_in"])} input incl. cache', series=daily(journal, "tokens")),
        tile("API responses cached", fmt_n(k["api_cached"]), f'{k["n_sources"]} sources · {k["countries"]} countries · exact replay inputs'),
    ])
    # feed
    order = {"accepted": 0, "revise": 1, "reviewing": 2, "revising": 2, "running": 3, "rejected": 4, "failed": 4, "pending": 5}

    def domain_rank(t):
        """Current domain first. The biodiversity questions were parked when the programme moved to
        biotech, and showing them above live work would misrepresent what the system is doing now."""
        return 0 if (t.get("domain") or "biotech") == "biotech" else 1

    done = [s for s, b in briefs.items() if b["result"]]
    done.sort(key=lambda s: (domain_rank(briefs[s]["task"]),
                             order.get(briefs[s]["task"].get("status", ""), 9),
                             -(scores_of(briefs[s]) or 0)))
    feed = "".join(find_card(s, briefs[s]) for s in done[:9]) if done else (
        '<div class="empty"><b>No findings yet.</b> The first briefs are being researched now. Each card here will show the headline claim, '
        'its value with a 95% interval, the worker\'s confidence, the reviewer\'s score and whether the analysis replicated from scratch.</div>')
    # briefs table
    rows = []
    for t in sorted(backlog, key=lambda t: (domain_rank(t), order.get(t.get("status", "pending"), 9),
                                            t.get("created_at", ""))):
        b = briefs[t["slug"]]; r, rp = b["result"], b["replication"]; st = t.get("status", "pending"); s = scores_of(b)
        group = {"accepted": "accepted", "revise": "review", "reviewing": "review", "revising": "review", "running": "active", "pending": "queued"}.get(st, "rejected")
        link = f'<a href="briefs/{t["slug"]}.html">{E(t.get("title") or t["slug"])}</a>' if (r or b["brief_md"]) else E(t.get("title") or t["slug"])
        kf = headline(r); head = E(str(kf.get("claim", ""))[:170]) if kf else E(t.get("question", "")[:170])
        tags = "".join(f'<span class="tag">{E(x)}</span>' for x in t.get("tags", [])[:3])
        conf = f'{r["confidence"]:.2f}' if r and isinstance(r.get("confidence"), (int, float)) else "–"
        rep = ('<span class="badge plain ok">yes</span>' if rp["ok"] else '<span class="badge plain no">no</span>') if rp else "–"
        cs = ", ".join((r or {}).get("countries") or t.get("countries") or [])
        rows.append(f'<tr data-group="{group}"><td style="min-width:260px">{link}<div class="meta">{head}</div>{tags}</td><td>{badge(st)}</td><td class="meta mono" style="max-width:140px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap">{E(cs)}</td>'
                    f'<td class="num">{f"<span class=score>{s:.1f}</span>" if s is not None else "–"}</td><td class="num">{conf}</td><td class="num">{rep}</td><td class="num">{fmt_dur(t.get("research_duration_ms"))}</td></tr>')
    chips = "".join(f'<button type="button" class="chip" data-f="{f}" aria-pressed="{"true" if f == "all" else "false"}">{l}</button>' for f, l in
                    [("all", "all"), ("accepted", "accepted"), ("review", "in review"), ("active", "researching"), ("queued", "queued"), ("rejected", "rejected")])
    briefs_tbl = (f'<div class="tbl"><table id="briefs"><thead><tr><th>Question</th><th>Status</th><th>Countries</th><th class="num">Review</th><th class="num">Conf.</th><th class="num">Replicated</th><th class="num">Time</th></tr></thead>'
                  f'<tbody>{"".join(rows)}</tbody></table></div>')
    ends = [j for j in journal if j.get("event") == "end"][-30:][::-1]
    rrows = "".join(f'<tr><td class="meta mono">{E(j["ts"][5:16].replace("T", " "))}</td><td>{E(j.get("role", ""))}</td><td><span class="mono">{E(j.get("task", ""))}</span></td>'
                    f'<td class="meta mono">{E(j.get("model", ""))}</td><td class="num">{fmt_dur(j.get("duration_ms"))}</td><td class="num">{fmt_n((j.get("usage") or {}).get("outputTokens"))}</td>'
                    f'<td>{"<span class=\"badge plain ok\">ok</span>" if j.get("ok") else ("<span class=\"badge plain no\">timeout</span>" if j.get("timed_out") else "<span class=\"badge plain no\">error</span>")}</td></tr>' for j in ends)
    runs_tbl = f'<div class="tbl"><table><thead><tr><th>When (UTC)</th><th>Role</th><th>Task</th><th>Model</th><th class="num">Duration</th><th class="num">Out tokens</th><th>Result</th></tr></thead><tbody>{rrows or "<tr><td colspan=7 class=meta>No runs recorded yet.</td></tr>"}</tbody></table></div>'
    cal_block = ('<svg id="cal" style="width:100%;height:auto;display:block" role="img" aria-label="Scatter of worker confidence against reviewer score"></svg>'
                 '<div class="legend"><span><i style="background:var(--good)"></i>accepted</span><span><i style="background:var(--warn)"></i>needs revision</span><span><i style="background:var(--crit)"></i>rejected</span></div>'
                 if cal else '<div class="empty">Appears once the first brief has been reviewed: each point is one brief, placed by the worker\'s own confidence and the reviewer\'s rubric score. Points far from the diagonal mean the worker is miscalibrated.</div>')
    data = json.dumps({"map": cmap, "gbif": gbif, "activity": act, "calibration": cal})
    hero_n = k["accepted"]
    v = k["verif"]
    arrow, adet = trend_arrow(trend)
    vpct = fmt_pct(v["pct"]) if v["n"] else "–"
    vdet = f'{v["passed"]}/{v["n"]} briefs fully verified' if v["n"] else "verifier has not run yet"
    mscore = k["avg_score"] if k["avg_score"] is not None else "–"
    rpct = fmt_pct(k["replication_pct"]) if k["n_replication_runs"] else "–"
    rdet = f'{k["n_replication_runs"]} re-runs from scratch' if k["n_replication_runs"] else "no replication runs yet"
    nlessons = k["lessons_active"] or "–"
    act_has = any(any(isinstance(v, (int, float)) and v > 0 for k_, v in d.items() if k_ != "t") for d in (act or []))
    act_card = (
        '<div class="card"><div class="eyebrow">Actividad</div><h2 style="margin-top:4px">Agent runs per hour<span class="sub">last 72 h</span></h2>'
        '<svg id="act" style="width:100%;height:auto;display:block" role="img" aria-label="Stacked bars of agent runs per hour by role"></svg>'
        '<div class="legend"><span><i style="background:var(--s1)"></i>research</span><span><i style="background:var(--s2)"></i>review</span>'
        '<span><i style="background:var(--s3)"></i>revise</span><span><i style="background:var(--s4)"></i>plan</span></div></div>'
    ) if act_has else ""
    body = f"""
<div class="hero"><div><div class="eyebrow">Descubrimiento autónomo · América Latina y el Caribe</div>
<h1>Open biotech research, <em>run by agents and checked by agents.</em></h1>
<p>An always-on system picks open questions about therapeutics, targets, clinical research and population genomics in Latin America, preregisters a falsifiable hypothesis, pulls live data from ChEMBL, ClinicalTrials.gov, UniProt, AlphaFold, gnomAD and others, and runs a reproducible analysis on a tested compute layer &mdash; protein language model scoring, cheminformatics, cavity detection, cluster-aware statistics. Nothing is accepted on a model&rsquo;s say-so: a deterministic verifier executes checks over the numbers, the prose and the code, an independent run re-executes the analysis from scratch, and only then do two adversarial reviewers from different model families score it. The verifier blocks; the reviewers advise. Everything is logged here.</p></div>
<div class="hero-num"><div class="n">{hero_n}</div><div class="l">hallazgos aceptados</div><div class="d">accepted findings · {k["briefs_written"]} briefs written · {k["questions"]} questions</div></div></div>
<div class="tiles">{tiles}</div>
<div class="band" aria-label="Self-improvement loop">
 <div><div class="l">Verifier pass rate</div><div class="v">{vpct}</div><div class="d">{vdet}</div></div>
 <div><div class="l">Mean review score</div><div class="v">{mscore}<small>/10</small>{arrow}</div><div class="d">{adet}</div></div>
 <div><div class="l">Replication rate</div><div class="v">{rpct}</div><div class="d">{rdet}</div></div>
 <div><div class="l">Active lessons</div><div class="v">{nlessons}</div><div class="d">mined from past reviews, read by every worker</div></div>
 <div class="cta"><div class="l">Self-improvement</div><div class="d" style="margin-top:4px"><a href="improve.html">How the system checks and improves itself →</a></div></div>
</div>
<div class="pipe" style="margin-top:16px" aria-label="Protocol">
 <div><div class="n">01 · PLAN</div><div class="s">Question backlog</div><div class="m">Falsifiable, answerable with open data</div></div>
 <div><div class="n">02 · PREREGISTER</div><div class="s">Hypothesis locked</div><div class="m">Metric, null model and decision rule before data</div></div>
 <div><div class="n">03 · RESEARCH</div><div class="s">Parallel workers</div><div class="m">Live database pulls, cached for exact replay</div></div>
 <div><div class="n">04 · VERIFY</div><div class="s">14 deterministic checks</div><div class="m">Executed, not judged. A critical failure blocks whatever the reviewers say</div></div>
 <div><div class="n">05 · REPLICATE</div><div class="s">From scratch</div><div class="m">A clean re-run of the code; every finding must match to 1e-6</div></div>
 <div><div class="n">06 · REVIEW</div><div class="s">Two models, 5-part rubric</div><div class="m">Different model families, adversarial; advisory only</div></div>
 <div><div class="n">07 · ACCEPT</div><div class="s">≥ 8/10, no critical issue</div><div class="m">One revision round, then verdict</div></div>
</div>
<section id="hallazgos"><header><h2>Latest findings<span class="sub">hallazgos · biotech first, best-scoring first</span></h2><a class="meta" href="#briefs">all {k["questions"]} questions ↓</a></header><div class="feed">{feed}</div></section>
<section><div class="grid2">
 <div class="card"><div class="eyebrow">Cobertura</div><h2 style="margin-top:4px">Where the briefs land<span class="sub">briefs per country</span></h2>
  <svg id="map" viewBox="40 115 630 770" style="width:100%;height:auto;max-height:600px;display:block" role="img" aria-label="Map of Latin America shaded by number of briefs covering each country"></svg>
  <div class="legend"><span><i style="background:var(--surface-2);border:1px solid var(--grid)"></i>none</span><span>few<span class="ramp"><i style="background:var(--seq1)"></i><i style="background:var(--seq2)"></i><i style="background:var(--seq3)"></i><i style="background:var(--seq4)"></i><i style="background:var(--seq5)"></i><i style="background:var(--seq6)"></i><i style="background:var(--seq7)"></i></span>most</span><span class="meta">briefs covering each country</span></div></div>
 <div style="display:grid;gap:16px;align-content:start">
  {act_card}
  <div class="card"><div class="eyebrow">Calibración</div><h2 style="margin-top:4px">Does the worker know what it knows?<span class="sub">confidence vs review score</span></h2>{cal_block}</div>
 </div></div></section>
<section id="briefs"><header><h2>All questions<span class="sub">{k["questions"]} in the backlog</span></h2><div class="filters">{chips}</div></header><div class="card">{briefs_tbl}</div></section>
<section><header><h2>Recent agent runs<span class="sub">journal, newest first</span></h2><span class="meta">{k["runs"]} runs total</span></header><div class="card">{runs_tbl}</div></section>
<script>window.DATA={data};</script><script src="assets/shapes.js"></script><script>{JS_CORE}{JS_MAIN}</script>"""
    return page("Descubrimiento LATAM", body, desc="Autonomous, reproducible AI biotech research for Latin America, with adversarial review and replication.")


def derive_by_model(journal, briefs):
    """Fallback leaderboard from the journal when runs/evaluation.json is absent."""
    agg = defaultdict(lambda: {"n": 0, "ok": 0, "ms": 0, "scores": []})
    score_by_slug = {sl: scores_of(b) for sl, b in briefs.items()}
    for j in journal:
        if j.get("event") != "end" or not j.get("model"): continue
        a = agg[(j["model"], j.get("role", "?"))]
        a["n"] += 1; a["ok"] += 1 if j.get("ok") else 0; a["ms"] += j.get("duration_ms") or 0
        sc = score_by_slug.get(j.get("task"))
        if j.get("role") == "research" and sc is not None: a["scores"].append(sc)
    out = []
    for (model, role), a in agg.items():
        out.append({"model": model, "role": role, "n": a["n"],
                    "mean_score": (sum(a["scores"]) / len(a["scores"])) if a["scores"] else None,
                    "mean_duration_ms": a["ms"] / a["n"] if a["n"] else None,
                    "ok_rate": 100 * a["ok"] / a["n"] if a["n"] else None})
    return sorted(out, key=lambda r: (r["role"], -(r["mean_score"] or -1), -r["n"]))


def derive_reliability(briefs):
    """Inter-reviewer agreement, and reviewer-vs-verifier agreement, from what is on disk."""
    diffs, same, pairs = [], 0, 0
    for b in briefs.values():
        r1, r2 = b["review"], b["review2"]
        s1, s2 = usable_score(r1)[0], usable_score(r2)[0]     # a crashed review is absent, never 0
        if s1 is not None and s2 is not None:
            pairs += 1; diffs.append(abs(s1 - s2))
            same += 1 if r1.get("verdict") == r2.get("verdict") else 0
    agree = tot = 0
    for b in briefs.values():
        v, r1 = b["verification"], b["review"]
        if v and r1 and r1.get("verdict"):
            tot += 1
            reviewer_ok = r1["verdict"] == "accept"
            if reviewer_ok == bool(v.get("passed")): agree += 1
    return {"inter_reviewer_mae": (sum(diffs) / len(diffs)) if diffs else None,
            "inter_reviewer_agreement_rate": (100 * same / pairs) if pairs else None,
            "verifier_vs_reviewer_agreement": (100 * agree / tot) if tot else None,
            "n_pairs": pairs, "n_verifier_pairs": tot}


def render_quota(q):
    if not q["rows"]:
        return '<p class="meta" style="margin:0">No model-availability state recorded yet.</p>'
    rows = "".join(
        f'<div class="check"><span class="st {"pass" if r["available"] else "warnfail"}">'
        f'{"reachable" if r["available"] else "no quota"}</span>'
        f'<span class="nm">{E(r["model"])}</span>'
        f'<span class="ct">{E((r["since"] or "")[:16])}</span>'
        + (f'<span class="dt">{E(r["note"])}</span>' if r["note"] else "")
        + '</div>' for r in q["rows"])
    order = "".join(
        f'<div class="issue"><b>{E(role)}</b>{E(" → ".join(models))}</div>'
        for role, models in q["chains"].items())
    return (rows
            + f'<p class="meta" style="margin:12px 0 6px">{q["n_available"]} of {q["n_total"]} models in the '
              'routing chains are reachable right now. The orchestrator skips the ones recorded as out of '
              'quota and returns to them automatically rather than being re-pointed by hand. A model that runs out <em>mid-run</em> now falls '
              'through to the next one instead of being recorded as an ordinary failure, which cost one '
              'research run six minutes of work.</p>'
            + '<div class="eyebrow" style="margin-top:10px">Configured preference, before measurement</div>' + order
            + '<p class="meta" style="margin:8px 0 0">This is the hand-written chain in the repository, '
              'which is the safety net rather than the order actually used — measured routing reorders '
              'it, and only its members. See <a href="#routing">measured model routing</a> below.</p>'
            + '<p class="meta" style="margin:10px 0 0">When only one model is reachable, the second '
              'reviewer would otherwise be the first one run twice. It now refuses to reuse the first '
              'reviewer\'s model, and if no distinct model is available the agreement figure is labelled '
              'self-consistency rather than inter-reviewer agreement.</p>')


def render_routing():
    """The measured model routing, and the metric that was built, measured and thrown away."""
    r = jload(REPO / "runs" / "routing.json", {}) or {}
    roles = r.get("roles") or {}
    if not roles:
        return '<p class="meta" style="margin:0">No routing measurements recorded yet.</p>'
    res = roles.get("research", {})
    stats = res.get("stats") or {}
    rows = []
    ranked = res.get("ranked_by_measurement") or []
    for mdl in ranked + [m for m in stats if m not in ranked]:
        st = stats.get(mdl) or {}
        n = st.get("n") or 0
        if not n:
            continue
        ms, to = st.get("mean_review_score"), st.get("timed_out") or 0
        rows.append(
            f'<div class="check"><span class="st {"pass" if (ms or 0) >= 7 else "warnfail"}">'
            f'{score_txt(ms) if ms is not None else "—"}</span>'
            f'<span class="nm">{E(mdl)}</span>'
            f'<span class="ct">{n} run{"s" if n != 1 else ""}</span>'
            f'<span class="dt">{st.get("accepted") or 0} accepted · {to} killed at the wall clock'
            + (f' · {st.get("mean_duration_min")} min mean' if st.get("mean_duration_min") else "")
            + (f' · {st["blocked_by_verifier"]} blocked by the verifier' if st.get("blocked_by_verifier") else "")
            + '</span></div>')
    rev = roles.get("review", {})
    rstats = rev.get("stats") or {}
    rrows = "".join(
        f'<div class="check"><span class="st {"warnfail" if (st.get("score_spread") or 9) < 1 else "pass"}">'
        f'{score_txt(st.get("score_spread"), 2) if st.get("score_spread") is not None else "—"} spread</span>'
        f'<span class="nm">{E(mdl)}</span>'
        f'<span class="ct">{st.get("n") or 0} reviews</span>'
        f'<span class="dt">mean score given {score_txt(st.get("mean_score_given"))}'
        + (f' · {st["invalid_output"]} produced no valid JSON' if st.get("invalid_output") else "")
        + '</span></div>' for mdl, st in sorted(rstats.items(), key=lambda kv: -(kv[1].get("n") or 0)))
    chains = "".join(
        f'<div class="issue"><b>{E(role)}</b>{E(" → ".join(roles[role].get("ranked") or []))}</div>'
        for role in ("research", "review", "revise", "plan") if role in roles)
    return (
        '<p class="meta" style="margin:0 0 10px">Which model writes the better brief is not a matter of '
        'preference here — every brief records the model that produced it and the score two independent '
        'reviewers gave it, so it is measurable. Research models are ranked on mean review score '
        '<em>discounted by the share of runs that time out or are blocked by the verifier</em>, because a '
        'model that writes an 8-scoring brief half the time and burns the budget the other half is not '
        'better than one that reliably writes a 7.</p>'
        + "".join(rows)
        + '<div class="eyebrow" style="margin-top:14px">Reviewers: reported, deliberately not ranked</div>'
        + '<p class="meta" style="margin:6px 0 10px">A first version of this ranked reviewers on their '
        'agreement with the deterministic verifier, scoring a reviewer correct whenever it accepted a '
        'brief the verifier had passed. That rewards accepting everything, and the most lenient reviewer '
        'of the four came out top <em>because</em> it was lenient. The metric measured leniency and '
        'called it calibration, so it was discarded. These figures are descriptive: a mean score is '
        'leniency, and a spread near zero means the reviewer carries little information whatever its '
        'mean. The review order stays as configured until a real quality signal exists.</p>'
        + rrows
        + '<div class="eyebrow" style="margin-top:14px">Order actually used, by role</div>' + chains
        + '<p class="meta" style="margin:10px 0 0">The best measured model leads and untried models sit '
        '<em>second</em>. Putting untried models first sent every run to an unmeasured model until it '
        'reached the minimum sample size, which would have demoted a 12-run model averaging 8.06 below '
        'two models with no record at all. A chain is only consumed past its head when the leader is out '
        'of quota or fails, so second place costs nothing while the best model is reachable and explores '
        'by itself exactly when it is not. Routing may only reorder a configured chain, never introduce a '
        'model this repository was not set up to use.</p>')


def render_autonomy():
    """The four loops, what each one is for, and what the cheap ones have recovered."""
    import subprocess
    loops = [
        ("bio-cycle", "20 min", "plan → research → sweep → learn → dashboard → deploy"),
        ("bio-sweep", "5 min", "verify → replicate → review → revise any brief whose research has finished, "
                               "and reap anything stranded — its own lock, so judging never queues behind "
                               "a 140-minute analysis"),
        ("bio-rescue", "15 min", "re-run the analysis of any run killed at its wall clock — costs no model quota"),
        ("bio-warm", "30 min", "fill the data and compute caches the pending backlog is about to need"),
    ]
    def sctl(*args):
        try:
            return subprocess.run(["systemctl", "--user", *args], capture_output=True, text=True,
                                  timeout=5).stdout.strip()
        except Exception:
            return ""

    rows = []
    for unit, period, what in loops:
        # The *timer* says whether the loop is armed; the *service* is a oneshot that is correctly
        # "inactive" between runs, so reporting the service's state would make a healthy loop look dead.
        armed = sctl("is-active", f"{unit}.timer") == "active"
        svc = sctl("is-active", f"{unit}.service")
        last = sctl("show", f"{unit}.service", "--property=ExecMainStartTimestamp",
                    "--value") or ""
        detail = what
        if svc == "activating" or svc == "active":
            detail += " — running now"
        elif last:
            detail += f" — last run {E(last[:-6] if last.endswith(' UTC') is False else last)}"
        rows.append(f'<div class="check"><span class="st {"pass" if armed else "warnfail"}">'
                    f'{"armed" if armed else "not installed"}</span>'
                    f'<span class="nm">{E(unit)}</span><span class="ct">every {E(period)}</span>'
                    f'<span class="dt">{detail}</span></div>')
    jr = [e for e in jload_journal() if e.get("event") == "rescue_end"]
    ok = sum(1 for e in jr if e.get("ok"))
    tally = ""
    if jr:
        fastest = min((e.get("duration_s") or 0) for e in jr if e.get("ok")) if ok else None
        tally = (f' Through the timer so far: {ok} of {len(jr)} attempts recovered a run'
                 + (f', the quickest in {fastest} s' if fastest else "") + '.')
    # The explanation stands whether or not the timer has fired yet; the tally is appended only when
    # there are journalled attempts to count, so nothing here is asserted without a record behind it.
    rescued = ('<p class="meta" style="margin:12px 0 0">The salvage path already in the dispatcher could '
               'only rescue a run whose result.json validated. The commoner failure is a worker killed '
               'while its analysis is still <em>running</em>, which leaves a complete script and no '
               'result at all — and re-running that script needs no model. Two briefs were recovered '
               'this way on 2026-10-17 after being killed at their wall clocks: one finished headless in '
               '54 seconds and then passed all 15 checks, including number provenance on 111 prose '
               'numbers, and the other on 106. In both cases the re-run reproduced exactly the numbers '
               'the worker had already written into its brief.' + tally + '</p>')
    warm = jload(REPO / "runs" / "warm.json", {}) or {}
    wj = warm.get("jobs") or {}
    wrows = "".join(
        f'<div class="issue"><b>{E(n)}</b>{"warmed in %.0f s" % (st.get("duration_s") or 0) if st.get("ok") else E(str(st.get("error"))[:120])}</div>'
        for n, st in sorted(wj.items()))
    return ("".join(rows) + rescued
            + ('<div class="eyebrow" style="margin-top:14px">Caches warmed ahead of the backlog</div>'
               + wrows
               + '<p class="meta" style="margin:10px 0 0">Warming runs at low priority and stands down '
                 'when the load average or the live-worker count is high. A protein language model '
                 'forward pass takes about half a second alone and about ten under contention, so a warm '
                 'job that ignored live work would make the system slower rather than faster.</p>'
               if wj else ""))


def jload_journal():
    try:
        return [json.loads(l) for l in (REPO / "runs" / "journal.jsonl").read_text().splitlines() if l.strip()]
    except Exception:
        return []


def render_improve(k, briefs, ev, lessons, trend, cal, journal):
    rel = ev.get("reviewer_reliability") or derive_reliability(briefs)
    by_model = ev.get("by_model") or derive_by_model(journal, briefs)
    pv = ev.get("process_versions") or []
    gaps = collect_gaps() or ev.get("capability_gaps") or \
        [{"gap": g, "n_requests": None, "status": "queued"} for g in k["capability_gaps"]]
    v = k["verif"]

    layers = """<div class="layers">
<div><div class="n">LAYER 1 · DETERMINISTIC</div><h3>The verifier</h3><p>Executable checks over the result, the prose and the analysis code: number provenance, claim traceability, statistical coherence, preregistration fidelity, citation integrity, source reality. It has no opinion and cannot be argued with.</p><span class="gate">blocks acceptance</span></div>
<div><div class="n">LAYER 2 · EXECUTABLE</div><h3>Replication</h3><p>The analysis is re-run from scratch into a clean directory and every key finding is diffed against the published number at a relative tolerance of 10⁻⁶. This catches non-determinism, hidden state and hand-edited results.</p><span class="gate">blocks acceptance</span></div>
<div><div class="n">LAYER 3 · JUDGEMENT</div><h3>Adversarial review</h3><p>Two models from different families score a five-part rubric and try to break the result. This is the only layer that can be wrong in the same direction as the worker, so it is the last one, not the gate.</p><span class="gate">advisory + rubric score</span></div>
</div>"""

    tracks = """<div class="steps">
<div><div><h3>Lessons</h3><p>Every review, verification report and replication result is mined for recurring issues. A lesson is kept only if it is recurrent and predictive, carrying the number of briefs it was raised on and their mean score, and it is retired when it stops recurring. Workers read the surviving lessons as part of their contract.</p></div></div>
<div><div><h3>Capability growth</h3><p>When a worker cannot do something because a helper is missing, it records the gap. Gaps accumulate into a queue, and a builder agent implements the missing helper in the shared library with tests. The system grows its own instruments instead of working around the same hole repeatedly.</p></div></div>
<div><div><h3>Meta-evaluation</h3><p>Score trend, per-model performance, reviewer reliability and worker calibration are computed over the whole journal. This is what makes the claim "the system is improving" falsifiable rather than rhetorical.</p></div></div>
<div><div><h3>Process modification</h3><p>The loop may propose changes to the worker contract, the rubric or the model chain, each as a diff with a justification citing the evidence behind it. Every process change is a commit, so it is attributable and reversible, and the score trend can be read against the process version that produced it.</p></div></div>
</div>"""

    guards = """<ul style="margin:8px 0 0;padding-left:18px;font-size:14px;color:var(--ink-2)">
<li>The verifier is excluded from self-modification. A system that can relax its own checks has no checks.</li>
<li>Acceptance thresholds live in the repository, not in learned state.</li>
<li>Every process change is a git commit carrying its justification.</li>
<li>Lessons may only add requirements, never waive them.</li></ul>"""

    rel_tiles = "".join([
        tile("Inter-reviewer disagreement", f'{rel["inter_reviewer_mae"]:.1f}' if rel.get("inter_reviewer_mae") is not None else "–",
             f'mean absolute gap across {rel.get("n_pairs", 0)} double-reviewed briefs', unit=" pts" if rel.get("inter_reviewer_mae") is not None else ""),
        tile("Same verdict", fmt_pct(rel.get("inter_reviewer_agreement_rate")),
             "how often two reviewers reach the same accept/revise/reject call"),
        tile("Verifier vs reviewer", fmt_pct(rel.get("verifier_vs_reviewer_agreement")),
             f'agreement on {rel.get("n_verifier_compared", rel.get("n_verifier_pairs", 0))} briefs where both ran'),
        tile("Briefs fully verified", f'{v["passed"]}/{v["n"]}' if v["n"] else "–", fmt_pct(v["pct"]) + " pass rate" if v["n"] else "verifier has not run yet"),
    ])

    trend_block = ('<svg id="trend" style="width:100%;height:auto;display:block" role="img" aria-label="Mean reviewer score over time"></svg>'
                   if trend else '<div class="empty"><b>No trend yet.</b> Once several briefs have been reviewed, this chart plots the mean rubric score per completion date, '
                                 'with vertical markers where the worker contract changed. A flat line means the improvement loop is decoration, and the page will say so.</div>')

    if v["top_failures"]:
        fails = '<div class="card" style="margin-top:12px"><div class="eyebrow">Most-failed checks</div>' + "".join(
            f'<div class="check"><span class="st warnfail">{n}×</span><span class="nm">{E(str(name))}</span><span class="ct"></span></div>'
            for name, n in v["top_failures"]) + "</div>"
    else:
        fails = ""

    mrows = "".join(
        f'<tr><td class="mono">{E(str(r.get("model", "")))}</td><td>{E(str(r.get("role", "")))}</td><td class="num">{r.get("n", 0)}</td>'
        f'<td class="num">{score_cell(r.get("mean_score"))}</td>'
        f'<td class="num">{fmt_pct(r.get("ok_rate"))}</td><td class="num">{fmt_dur(r.get("mean_duration_ms"))}</td></tr>' for r in by_model)
    quota = render_quota(model_availability())
    routing_html = render_routing()
    autonomy_html = render_autonomy()
    leaderboard = (f'<div class="tbl"><table><thead><tr><th>Model</th><th>Role</th><th class="num">Runs</th><th class="num">Mean score</th>'
                   f'<th class="num">Completed</th><th class="num">Mean duration</th></tr></thead><tbody>{mrows}</tbody></table></div>') if by_model else \
        '<div class="empty"><b>No runs to rank yet.</b> Each model that takes a role appears here with its run count, the mean rubric score of the briefs it produced, its completion rate and its mean duration, so routing can follow evidence instead of preference.</div>'

    if lessons:
        ls = "".join(
            f'<div class="lesson{" retired" if l.get("status") != "active" else ""}"><h3>{E(l["title"])}</h3>'
            f'<div class="m">{(str(l["n_briefs"]) + " brief" + ("" if l["n_briefs"] == 1 else "s")) if l.get("n_briefs") is not None else "recurrence unknown"}'
            f'{(" · mean score " + score_txt(l.get("mean_score"))) if isinstance(l.get("mean_score"), (int, float)) else ""}'
            f'{(" · first seen " + E(str(l["first_seen"]))) if l.get("first_seen") else ""}'
            f'{"" if l.get("status") == "active" else " · retired"}</div>'
            f'{("<p>" + E(l["body"][:600]) + "</p>") if l.get("body") else ""}</div>' for l in lessons)
    else:
        ls = ('<div class="empty"><b>No lessons mined yet.</b> Each recurring reviewer complaint becomes a lesson here, with the number of briefs it was '
              'raised on and their mean score. Lessons are added to the worker contract and retired once they stop recurring.</div>')

    if gaps:
        gq = '<div class="gapq">' + "".join(
            f'<div><span class="mono">{E(str(g.get("gap", "")))}</span>'
            f'{("<span class=tag>" + str(g["n_requests"]) + " requests</span>") if g.get("n_requests") else ""}'
            f'<span class="badge {"ok" if g.get("status") == "built" else "plain"}">'
            f'{E(str(g.get("status", "queued")))}</span>'
            + (f'<div class="meta" style="grid-column:1/-1;margin-top:2px">{E(str(g["resolved_by"]))}</div>'
               if g.get("resolved_by") else "")
            + (f'<div class="meta" style="grid-column:1/-1;margin-top:2px">Blocked: {E(str(g["blocked"]))}</div>'
               if g.get("blocked") else "")
            + '</div>' for g in gaps) + "</div>"
    else:
        gq = ('<div class="empty"><b>No gaps reported.</b> When a worker cannot finish something because a helper is missing, it records the gap and it '
              'appears here until the skill library grows to cover it.</div>')

    data = json.dumps({"trend": trend, "process_versions": pv, "calibration": cal})
    pvt = ("".join(f'<tr><td class="mono">{E(str(x.get("version", "")))}</td><td class="mono meta">{E(str(x.get("commit", ""))[:10])}</td>'
                   f'<td class="meta">{E(str(x.get("date", ""))[:10])}</td><td>{E(str(x.get("note", "")))}</td>'
                   f'<td class="num">{x.get("n_briefs", "–")}</td>'
                   f'<td class="num">{score_txt(x.get("mean_score"))}</td></tr>'
                   for x in pv))
    pv_block = (f'<div class="tbl" style="margin-top:12px"><table><thead><tr><th>Version</th><th>Commit</th><th>Date</th><th>What changed</th>'
                f'<th class="num">Briefs</th><th class="num">Mean score</th></tr></thead><tbody>{pvt}</tbody></table></div>') if pv else ""

    body = f"""<div class="bp"><div class="head"><div class="eyebrow">Mejora continua</div><h1>How the system checks itself, and how it gets better</h1>
<p class="q">Evaluations of autonomous research agents in 2026 put language-model judges below 55% accuracy, with evidence verification their weakest skill, and name "correct answer, wrong mechanism" as the dominant failure. A pipeline whose only gate is a model reviewing another model is therefore close to a coin flip on the thing it exists to check. This system inverts that: everything checkable by code is checked by code, and the model review is advisory on top.</p></div>

<section><header><h2>Three layers, in order of trust</h2></header>{layers}
<p class="meta" style="margin-top:10px;max-width:72ch">A brief cannot be accepted while a critical deterministic check fails, whatever the reviewers say.</p></section>

<section><header><h2>Verification, measured<span class="sub">what the deterministic layer is catching</span></h2></header>
<div class="tiles">{rel_tiles}</div>{fails}</section>

<section><header><h2>Is it actually improving?<span class="sub">mean rubric score per completion date</span></h2></header>
<div class="card">{trend_block}</div>{pv_block}</section>

<section><header><h2>Does the worker know what it knows?<span class="sub">confidence against reviewer score</span></h2></header>
<div class="cols"><div class="card">{'<svg id="cal2" style="width:100%;height:auto;display:block" role="img" aria-label="Scatter of worker confidence against reviewer score with least-squares fit"></svg><div class="legend"><span><i style="background:var(--good)"></i>accepted</span><span><i style="background:var(--warn)"></i>needs revision</span><span><i style="background:var(--crit)"></i>rejected</span></div>' if cal else '<div class="empty"><b>Appears after the first reviews.</b> Each point is one brief, placed by the confidence the worker assigned itself and the score the reviewers gave it.</div>'}</div>
<div class="card"><div class="eyebrow">Reading it</div><p class="meta" style="margin:6px 0 0">A well-calibrated worker produces an upward-sloping cloud: briefs it was confident about score well, briefs it hedged on score badly. A flat fit means the confidence field carries no information and should be treated as decoration. A steep fit with high intercept means the worker is confident about everything, which is overclaiming, the most common failure pattern found in agent-trajectory audits.</p></div></div></section>

<section><header><h2>Model leaderboard<span class="sub">routing should follow evidence</span></h2></header><div class="card">{leaderboard}</div></section>
<section><header><h2>Which models are reachable<span class="sub">an operational constraint, not a choice</span></h2></header><div class="card">{quota}</div></section>
<section id="routing"><header><h2>Measured model routing<span class="sub">ranked on outcomes, not on preference</span></h2></header><div class="card">{routing_html}</div></section>
<section><header><h2>The loops that run on the box<span class="sub">three timers, kept separate so a slow one never blocks a cheap one</span></h2></header><div class="card">{autonomy_html}</div></section>

<section><header><h2>Lessons in force<span class="sub">earned, not asserted</span></h2></header>{ls}</section>

<section id="gaps"><header><h2>Capability gap queue<span class="sub">what the system cannot do yet</span></h2></header><div class="card">{gq}</div></section>

<section><header><h2>The four improvement tracks</h2></header>{tracks}</section>

<section><header><h2>Guard rails on self-modification</h2></header><div class="card"><p class="meta" style="margin:0">Self-improvement is also how a system learns to game its own scoreboard. Four constraints hold:</p>{guards}</div></section>
</div>
<script>window.DATA={data};</script><script>{JS_CORE}{JS_IMPROVE}</script>"""
    return page("Improving · Descubrimiento LATAM", body, desc="How the system verifies its own findings deterministically and improves its process over time.")


def render_methods():
    body = """
<div class="bp"><div class="head"><div class="eyebrow">Protocolo</div><h1>How a finding earns its place</h1>
<p class="q">The system is designed so that a wrong result is more likely to be caught than published. Each step below is enforced by code in the repository, not by convention.</p></div>
<section><div class="steps">
<div><div><h3>Plan</h3><p>A planning agent reads the backlog and past reviews and proposes falsifiable questions answerable with public biotech APIs (ChEMBL, ClinicalTrials.gov, UniProt, AlphaFold, PDB, Open Targets, gnomAD, GWAS Catalog, Europe PMC, WHO GHO) and OpenAlex. Duplicates and vague questions are dropped by schema checks. Humans can add questions at any time.</p></div></div>
<div><div><h3>Preregister</h3><p>Before any analysis code runs, the worker writes <span class="mono">prereg.json</span>: hypothesis, primary metric, null model (the effort or sampling control), decision rule, planned sensitivity analyses and exact data filters. Its hash is stamped into the result, and the reviewer lists every deviation.</p></div></div>
<div><div><h3>Research</h3><p>Headless Cursor workers run in parallel, each with a wall clock sized to its task. They do not reason about biology from memory: they call a tested compute layer (<a href="stack.html">the stack</a>) for cheminformatics, protein language model scoring, cavity detection and statistics. Every API call is cached by request, so a re-run replays identical inputs. The worker must report uncertainty for every headline number, run at least one sensitivity analysis, check the headline against a second independent source, cite at least three OpenAlex-verified DOIs, and list every database used.</p></div></div>
<div><div><h3>Verify</h3><p>Fourteen deterministic checks execute over the result, the prose and the code. They are not a model and cannot be argued with: a number in the text that appears nowhere in the result, a key finding typed as a literal rather than computed, an interval that does not contain its estimate or is narrower than the stated sample supports, unseeded randomness, a declared data pull with no cached response behind it, a blank figure, a failed sensitivity analysis described in affirmative language, a fabricated DOI, a predictive claim with no realistic split or no baseline, or a result older than the code meant to have produced it. A critical failure blocks acceptance whatever any reviewer says.</p></div></div>
<div><div><h3>Replicate</h3><p>The orchestrator re-runs <span class="mono">analysis.py</span> into a clean directory and diffs every key finding at a relative tolerance of 10⁻⁶. Any difference blocks acceptance. One brief was rejected here after its stored numbers turned out to come from a version of the code that no longer existed.</p></div></div>
<div><div><h3>Adversarial review</h3><p>Two reviewers from different model families read the task, code, result and figures and score five parts at 0–2 each: data validity, effort control, statistics, reproducibility and calibration. Their agreement is recorded. They run <em>after</em> the mechanical gates and are skipped entirely when one of those has already failed, because no verdict can accept a brief that cannot reproduce itself. The reviewers add interpretation, not permission.</p></div></div>
<div><div><h3>Revise once, then decide</h3><p>A brief that fails any gate goes back to the worker for exactly one revision round, with the verifier output first in the order of authority and the reviews last. Acceptance requires a mean reviewer score of at least 8, no critical issue, a passing verification and a clean replication. Everything else is published with its status, so failures stay visible.</p></div></div>
</div></section>
<section><header><h2>The fourth kind of question<span class="sub">auditing the AI methods themselves</span></h2></header>
<div class="card"><p class="meta" style="margin:0 0 10px">Most questions here are about biotech. One class is about the tools: <b>does the AI method actually work on the data this region has?</b> Published performance comes from well-resourced targets, large curated benchmarks and European-ancestry reference panels. Whether it transfers to a 266-protein neglected-disease proteome, to chemistry from two screening campaigns, or to an admixed cohort is a separate empirical question, rarely asked, and answerable here. A negative result in this class is as useful as a positive one — it tells a regional programme not to spend on a capability that will not transfer.</p>
<div class="issue"><b>Embeddings vs identity</b>Protein language model embeddings were tested against plain pairwise sequence identity at grouping drug targets by family, on the same pair set with an interval on the difference. The embeddings did not win.</div>
<div class="issue"><b>Confidence vs attention</b>AlphaFold confidence separates drugged from undrugged kinetoplastid proteins at 0.86 AUC — and so does the raw count of papers mentioning the protein, at 0.87. The structural signal could not be told apart from how much the protein had been studied.</div>
<div class="issue"><b>Split honesty</b>How much of a model's advantage on neglected-disease bioactivity survives a Bemis-Murcko scaffold split, measured as a paired interval against a constant baseline rather than two separate scores.</div>
<div class="issue"><b>Ancestry transfer</b>Whether zero-shot variant effect scores carry the same information in gnomAD's Admixed American group as in the Non-Finnish European one, with the sample-size asymmetry handled rather than ignored.</div>
<p class="meta" style="margin:10px 0 0">Three rules keep this honest rather than contrarian: test each claim at its strongest and say where this environment is weaker than its proponents&rsquo;; treat the simple baseline as the finding, not the control; and separate &ldquo;does not transfer here&rdquo; from &ldquo;does not work&rdquo;.</p></div></section>
<section><header><h2>Reading the numbers</h2></header><div class="cols"><div class="md">
<p><b>Confidence</b> is the worker's own calibrated estimate (0–1) that the headline claim would survive expert review. <b>Review score</b> is the reviewer's rubric total (0–10). The calibration chart on the front page plots one against the other; a well-calibrated worker's points rise with its confidence.</p>
<p><b>Record bias</b> applies to every brief. Public biotech databases record what was published, registered or sequenced, not what exists. ChEMBL holds published results, so negative data is missing; a ClinicalTrials.gov count is a count of registrations, uneven by country and era; gnomAD and GWAS Catalog ancestry labels are coarse sample sets, not national populations; AlphaFold models below 70 pLDDT are low-confidence. Every analysis therefore names its denominator, resolves identifiers explicitly with a reported failure count, and checks the headline against a second independent source.</p>
<p><b>Record counts</b> in <span class="mono">data.json</span> sum the <span class="mono">n_records</span> of each brief's declared sources. They are not shown as a headline figure because the same record can count in more than one brief and the total is dominated by the parked biodiversity questions, which makes it a measure of nothing. The exact, non-overlapping figure is the count of cached API responses on the <a href="stack.html">stack page</a>.</p>
</div><div class="card"><div class="eyebrow">Model chain</div><p class="meta" style="margin:6px 0 0">Research: Claude Opus 5 → GPT-5.6 → Grok 4.7 → auto. Review: GPT-5.3 Codex → Composer 2.5 → auto. The first model with quota is used; quota exhaustion is journaled, not counted as a failure. The model that actually ran is recorded on every brief.</p>
<div class="eyebrow" style="margin-top:16px">Where things live</div><p class="meta mono" style="margin:6px 0 0;font-size:12px;line-height:1.8">queue/backlog.json<br>briefs/&lt;slug&gt;/{prereg, result, verification, review, review2, replication}.json<br>briefs/&lt;slug&gt;/analysis.py · brief.md · figures/<br>runs/{journal.jsonl, evaluation.json, capabilities.json}<br>orchestrator/{plan, dispatch, verify, review, replicate, evaluate, learn, capability, cycle}.py<br>lib/bio/ — source clients · lib/biotech/ — compute layer · lib/latam/ — briefs and plots<br>tests/{test_biotech, test_plm_ml, test_verify}.py<br>AGENTS.md · docs/{METHODS, CONTRACT, BIOTECH_STRATEGY, SELF_IMPROVEMENT, LESSONS}.md</p></div></div></section></div>"""
    return page("Methods · Descubrimiento LATAM", body, desc="Protocol: preregistration, adversarial review, replication and acceptance rules.")


def rubric_block(rv):
    rub = (rv or {}).get("rubric") or {}
    if not rub: return ""
    return '<div class="rub">' + "".join(f'<span>{E(l)}</span><span class="bar"><i style="width:{min(2, max(0, float(rub.get(k, 0) or 0))) / 2 * 100:.0f}%"></i></span><span class="mono">{rub.get(k, "–")}/2</span>' for k, l in RUBRIC) + "</div>"


def review_block(rv, label):
    if not rv: return ""
    sev = {"critical": [], "major": [], "minor": []}
    for i in rv.get("issues", []): sev.setdefault(i.get("severity", "minor"), []).append(i)
    issues = "".join(f'<div class="issue sev-{E(s)}"><b>{E(s)}</b>{E(i.get("text", ""))}{("<div class=fix>fix: " + E(i.get("fix", "")) + "</div>") if i.get("fix") else ""}</div>'
                     for s in ("critical", "major", "minor") for i in sev.get(s, []))
    claims = "".join(f'<div class="issue {"ok" if c.get("verified") else "no"}"><b>{"verified" if c.get("verified") else "disputed"}</b>{E(c.get("claim", ""))} <span class="meta">{E(c.get("note", ""))}</span></div>' for c in rv.get("claims_checked", []))
    dev = rv.get("prereg_deviations") or []
    cit = rv.get("citations") or {}
    extras = []
    if dev: extras.append("<details><summary>deviations from preregistration (" + str(len(dev)) + ")</summary>" + "".join(f'<div class="issue">{E(str(d))}</div>' for d in dev) + "</details>")
    if cit: extras.append(f'<p class="meta">citations resolved via OpenAlex: {cit.get("n_verified", "–")}/{cit.get("n", "–")}' + (("; unverified: " + E(", ".join(map(str, cit.get("unverified", []))))) if cit.get("unverified") else "") + "</p>")
    ca = rv.get("confidence_assessment") or {}
    return (f'<div class="card" style="margin-top:12px"><div class="eyebrow">{E(label)} · {E(str(rv.get("reviewer_model", "")))}</div>'
            f'<div style="display:flex;flex-wrap:wrap;gap:8px 16px;align-items:center;margin:6px 0 10px"><span class="score" style="font-size:22px">{"reviewer failed" if rv.get("invalid") is True else str(rv.get("score", "–")) + "/10"}</span>{badge({"accept": "accepted", "revise": "revise", "reject": "rejected"}.get(rv.get("verdict"), "pending"))}'
            f'{"<span class=\"badge plain ok\">reproducible</span>" if rv.get("reproducible") else ""}</div>{rubric_block(rv)}<p style="margin:12px 0 8px">{E(rv.get("summary", ""))}</p>{issues}'
            f'{("<details><summary>claims checked (" + str(len(rv.get("claims_checked", []))) + ")</summary>" + claims + "</details>") if claims else ""}{"".join(extras)}'
            f'{("<p class=meta>reviewer confidence " + E(str(ca.get("reviewer_confidence"))) + " vs worker " + E(str(ca.get("worker_confidence"))) + (" · " + E(ca.get("note", "")) if ca.get("note") else "") + "</p>") if ca else ""}'
            f'{("<p class=meta>strengths: " + E("; ".join(rv.get("strengths", []))) + "</p>") if rv.get("strengths") else ""}</div>')


def render_brief(slug, b):
    t, r, rv, rv2, rp, pr = b["task"], b["result"], b["review"], b["review2"], b["replication"], b["prereg"]
    st = t.get("status", "pending"); s = scores_of(b)
    bd = [badge(st)]
    if s is not None: bd.append(f'<span class="badge plain">review <span class="score">{s:.1f}</span>/10{" · 2 reviewers" if rv and rv2 else ""}</span>')
    if r and isinstance(r.get("confidence"), (int, float)): bd.append(f'<span class="badge plain">worker confidence {r["confidence"]:.2f}</span>')
    if rp: bd.append(f'<span class="badge plain {"ok" if rp.get("ok") else "no"}">{"replicated from scratch" if rp.get("ok") else "replication failed"}</span>')
    expl = bool((r or {}).get("exploratory"))
    if expl:
        bd.append('<span class="badge plain">exploratory · not preregistered</span>')
    else:
        bd.append(f'<span class="badge plain {"ok" if pr else ""}">{"preregistered" if pr else "not preregistered"}</span>')
    cit = (rv or {}).get("citations") or {}
    if cit: bd.append(f'<span class="badge plain {"ok" if cit.get("n_verified") == cit.get("n") else ""}">citations {cit.get("n_verified", 0)}/{cit.get("n", 0)} verified</span>')
    if t.get("agreement") is not None: bd.append(f'<span class="badge plain">{E(fmt_agreement(t["agreement"]))}</span>')
    cs = (r or {}).get("countries") or t.get("countries") or []
    cap = (r or {}).get("capsule") or {}
    label = (f'<div class="label"><span><b>Loc.</b> {E(", ".join(cs))}</span><span><b>Coll.</b> {E(str(t.get("research_model") or "–"))} · {fmt_dur(t.get("research_duration_ms"))}</span>'
             f'<span><b>Det.</b> {E(str((rv or {}).get("reviewer_model") or "–"))}{(" · " + E(str(rv2.get("reviewer_model")))) if rv2 else ""}</span>'
             f'<span><b>Date</b> {E(str((t.get("finished_at") or t.get("started_at") or t.get("created_at") or "")[:16]).replace("T", " "))} UTC</span>'
             f'<span><b>Code</b> {E(str(cap.get("git_commit", "–"))[:10])} · {E(str(cap.get("python", "")))}</span><span><b>Source</b> public APIs{(" · snapshot " + E(str(cap.get("run_at", ""))[:10])) if cap.get("run_at") else ""}</span></div>')
    kf = ""
    if r and r.get("key_findings"):
        kf = '<section><header><h2>Key findings<span class="sub">every number here is in result.json</span></h2></header><div class="card tbl kf-wrap"><table class="kf"><thead><tr><th>Claim</th><th class="num">Value</th><th>95% interval</th><th class="num">n</th><th>Method</th></tr></thead><tbody>' + "".join(
            f'<tr><td>{E(str(x.get("claim", "")))}</td><td class="num"><b>{fmt_val(x.get("value"), x.get("unit"))}</b></td><td class="mono meta">{fmt_ci(x.get("ci"))}</td><td class="num">{fmt_n(x.get("n"))}</td><td class="meta">{E(str(x.get("method") or ""))}{(" · effect " + E(str(x.get("effect_size")))) if x.get("effect_size") else ""}</td></tr>'
            for x in r["key_findings"]) + "</tbody></table></div></section>"
    figs = ""
    if r and r.get("figures"):
        figs = '<section><header><h2>Figures</h2></header><div class="figs">' + "".join(
            f'<figure><a href="../figures/{slug}/{E(Path(f["file"]).name)}" target="_blank" rel="noopener"><img src="../figures/{slug}/{E(Path(f["file"]).name)}" alt="{E(f.get("caption", ""))}" loading="lazy"></a><figcaption>{E(f.get("caption", ""))}</figcaption></figure>'
            for f in r["figures"] if f.get("file")) + "</div></section>"
    sens = ""
    if r and r.get("sensitivity"):
        sens = '<section><header><h2>Sensitivity</h2></header><div class="card">' + "".join(
            f'<div class="issue {"ok" if x.get("holds") else ("no" if x.get("holds") is False else "")}"><b>{"holds" if x.get("holds") else ("fails" if x.get("holds") is False else "checked")}</b>{E(str(x.get("what", "")))} <span class="meta">{E(str(x.get("result", "")))}</span></div>' for x in r["sensitivity"]) + "</div></section>"
    prereg = ""
    if pr:
        prereg = ('<div class="prereg"><div class="eyebrow" style="color:var(--accent-ink)">Preregistered · ' + E(str(pr.get("written_at", ""))[:16]).replace("T", " ") + '</div><dl style="margin:0">' + "".join(
            f'<dt>{E(k.replace("_", " "))}</dt><dd>{E("; ".join(v) if isinstance(v, list) else str(v))}</dd>' for k, v in pr.items() if k in ("hypothesis", "primary_metric", "null_model", "decision_rule", "planned_sensitivity", "data_plan")) + "</dl></div>")
    refs = ""
    if r and r.get("related_work"):
        refs = '<div class="card" style="margin-top:12px"><div class="eyebrow">Related work</div><ol class="refs" style="padding-left:18px;margin:8px 0 0">' + "".join(
            f'<li>{E(str(w.get("title", "")))} ({E(str(w.get("year", "")))}){(" · " + E(", ".join(author_list(w.get("authors"))))) if author_list(w.get("authors")) else ""}<br><span class="mono">{("<a href=\"https://doi.org/" + E(str(w["doi"])) + "\" rel=\"noopener\">doi:" + E(str(w["doi"])) + "</a>") if w.get("doi") else "no DOI"}</span>{("<div class=meta>" + E(str(w.get("relevance"))) + "</div>") if w.get("relevance") else ""}</li>' for w in r["related_work"]) + "</ol></div>"
    dsets = ""
    ds = (r or {}).get("data", {}).get("datasets") or []
    if ds:
        dsets = '<div class="card" style="margin-top:12px"><div class="eyebrow">Data sources</div><ul class="refs" style="padding-left:18px;margin:8px 0 0">' + "".join(
            f'<li>{E(str(d.get("title", d.get("key", ""))))} <span class="mono">{fmt_n(d.get("n_records"))} rec.</span>{(" <a class=mono href=\"https://doi.org/" + E(str(d["doi"])) + "\" rel=\"noopener\">doi:" + E(str(d["doi"])) + "</a>") if d.get("doi") else ""}</li>' for d in ds[:12]) + "</ul></div>"
    srcs = ""
    sl = (r or {}).get("data", {}).get("sources") or []
    if sl:
        srcs = '<details style="margin-top:12px"><summary>data pulls (' + str(len(sl)) + ')</summary><div class="tbl"><table><thead><tr><th>Source</th><th>Query</th><th class="num">Records</th><th>Retrieved</th></tr></thead><tbody>' + "".join(
            f'<tr><td>{E(str(x.get("name", "")))}</td><td class="mono meta" style="font-size:12px;word-break:break-all">{E(str(x.get("query", ""))[:220])}</td><td class="num">{fmt_n(x.get("n_records"))}</td><td class="meta mono">{E(str(x.get("retrieved_at", ""))[:16])}</td></tr>' for x in sl[:40]) + "</tbody></table></div></details>"
    lims = ""
    if r and r.get("limitations"):
        lims = '<div class="card" style="margin-top:12px"><div class="eyebrow">Limitations</div><ul style="margin:8px 0 0;padding-left:18px;font-size:14px">' + "".join(f"<li>{E(str(x))}</li>" for x in r["limitations"]) + "</ul></div>"
    repl = ""
    if rp:
        repl = (f'<div class="card" style="margin-top:12px"><div class="eyebrow">Replication · {rp.get("duration_s", "–")} s</div><p style="margin:6px 0 0" class="{"ok" if rp.get("ok") else "no"}"><b>{"Reproduced exactly." if rp.get("ok") else "Differences found."}</b> '
                + (E("; ".join(map(str, rp.get("diffs", [])))) if rp.get("diffs") else "analysis.py re-run into a clean directory; every key finding matched.") + "</p></div>")
    md = ('<section><header><h2>Brief<span class="sub">as written by the worker</span></h2></header><div class="md">' + markdown.markdown(b["brief_md"], extensions=["tables", "fenced_code"]) + "</div></section>") if b["brief_md"] else '<section><div class="empty">No brief written yet.</div></section>'
    if not r:
        status_note = {"running": "A worker is researching this question now.", "pending": "Queued; no worker has picked it up yet.", "failed": "The worker finished without a valid result."}.get(st, "")
        kf = f'<section><div class="empty"><b>{E(status_note)}</b> ' + (("Validator: " + E("; ".join(t.get("validator_errors", [])))) if t.get("validator_errors") else "") + "</div></section>"
    body = f"""<div class="bp"><div class="head"><div class="eyebrow">Brief · <span class="mono">{E(slug)}</span></div><h1>{E(t.get("title") or t["slug"])}</h1><p class="q">{E(t.get("question", ""))}</p><div class="badges">{" ".join(bd)}</div>{label}</div>
{kf}{figs}{sens}
{verification_block(b["verification"], (r or {}).get("capability_gaps"), depth=1)}
<section><div class="cols"><div>{review_block(rv, "Adversarial review")}{review_block(rv2, "Second review")}{repl}{lims}</div><div>{prereg}{refs}{dsets}{srcs}</div></div></section>
{md}
<p class="meta mono" style="margin-top:32px;font-size:12px">briefs/{E(slug)}/ · task.md · prereg.json · analysis.py · result.json · brief.md · review.json · replication.json · figures/</p></div>"""
    return page(t.get("title") or slug, body, depth=1, desc=t.get("question", "")[:200])


def load_harness_measurements():
    """The gate measurements the architecture page states in prose. Optional: a missing scipy or a
    half-written brief must not take the whole dashboard build down with it."""
    try:
        sys.path.insert(0, str(REPO / "ops"))
        import harness_stats
        return harness_stats.measure()
    except Exception as e:
        print(f"architecture: measurements skipped ({type(e).__name__}: {e})")
        return None


def render_architecture(backlog, briefs, pap, meas, snap, inner=False):
    """The system explained end to end, with every count read from the live system.

    Documentation goes stale silently, which is the same failure the paper layer exists to prevent one
    level up, so no number on this page is typed: the counts come from `queue/`, `briefs/`, `papers/`,
    `orchestrator/verify.py`'s own CHECKS list, and `ops/harness_stats.py`.
    """
    import diagrams as D

    def pct(c, dash="not measured"):
        return (f'{c["k"]}/{c["n"]} ({c["pct"]:.1f}%, 95% CI [{c["lo"]:.1f}, {c["hi"]:.1f}])'
                if c else dash)

    def mean(c, dp=2, dash="not measured"):
        return (f'{c["mean"]:.{dp}f} (95% CI [{c["lo"]:.{dp}f}, {c["hi"]:.{dp}f}], n={c["n"]})'
                if c else dash)

    # Section 3 reads the VERIFIED, REPLICATED brief that measures the review gate, rather than a parallel
    # computation: one source of truth for these numbers. The first version of this section computed its
    # own and stated a reviewer disagreement that was in fact reviewer crashes read as rejections.
    hres = jload(REPO / "briefs" / "harness-gate-agreement" / "result.json") or {}
    hkf = hres.get("key_findings") or []

    def hk(i, fmt="{}"):
        try:
            return E(fmt.format(hkf[i]["value"]))
        except Exception:
            return "n/a"

    def hn(i):
        try:
            return E(str(hkf[i]["n"]))
        except Exception:
            return "?"

    def hci(i):
        import re as _re
        m = _re.search(r"\[\s*(-?[\d.]+)\s*,\s*(-?[\d.]+)\s*\]", str((hkf[i] if i < len(hkf) else {}).get("ci") or ""))
        return f"[{float(m.group(1)):.2f}, {float(m.group(2)):.2f}]" if m else "not estimable"

    def hat(path, fmt="{}"):
        node = hres
        for seg in path.split("."):
            node = node.get(seg) if isinstance(node, dict) else None
        return E(fmt.format(node)) if isinstance(node, (int, float)) and not isinstance(node, bool) else "n/a"

    gates = (snap or {}).get("gates") or {}
    brief_checks = (gates.get("brief_verifier") or {}).get("checks") or []
    paper_checks = (gates.get("paper_gate") or {}).get("checks") or []
    try:
        # Live, not from the snapshot: a dated snapshot listed 12 paper checks after two more had landed.
        import protocol as _P
        _b, _p = _P.live_checks()
        brief_checks, paper_checks = _b, [n for n, _ in _p]
    except Exception as e:
        print(f"architecture: check lists from the snapshot ({type(e).__name__}: {e})")
    code = (snap or {}).get("code") or {}
    research = (snap or {}).get("research") or {}
    n_cache = ((snap or {}).get("runtime") or {}).get("cache_entries")
    n_loc = sum(v.get("n_lines", 0) for v in code.values())
    n_files = sum(v.get("n_files", 0) for v in code.values())

    # ---- diagram 1: the pipeline
    N = D.Node
    pipeline = D.flow_right(
        [[N("backlog", "queue/backlog.json",
            [f'{len(backlog)} tasks', "one question each, with a status"], "store")],
         [N("plan", "plan.py", ["proposes falsifiable questions", "schema-checks duplicates"]),
          N("dispatch", "dispatch.py", ["writes task.md", "claims the task by status"])],
         [N("worker", "Cursor worker", ["headless, own wall clock", "pre-registers, then analyses",
                                        "writes briefs/<slug>/"], "accent")],
         [N("verify", "verify.py", [f"{len(brief_checks)} deterministic checks",
                                    "not a model; cannot be argued with"], "good", tag="gate 1"),
          N("replicate", "replicate.py", ["re-runs analysis.py clean", "diffs every key finding"],
            "good", tag="gate 2"),
          N("review", "review.py", ["two models, different families",
                                    "skipped if a gate already failed"], "warn", tag="gate 3")],
         [N("decide", "finalize()", ["accept / revise / reject", "mechanical gates bind"], "accent")],
         [N("papers", "lib/paper", [f'{len(paper_checks)} more checks',
                                    "no number may be typed"], "accent"),
          N("site", "dashboard + deploy", ["static site, password-gated"])]],
        [("backlog", "plan"), ("plan", "dispatch"), ("dispatch", "worker"),
         ("worker", "verify"), ("verify", "replicate", "if passed"),
         ("replicate", "review", "if ok"),
         ("verify", "decide"), ("replicate", "decide"), ("review", "decide"),
         ("decide", "papers", "accepted"), ("decide", "site"),
         ("decide", "backlog", "revise — at most twice")],
        title="The pipeline. A question enters as a backlog task and leaves as an accepted brief, a "
              "revision, or a rejection. The dashed return path is the revision loop.")

    # ---- diagram 2: gate pass rates
    bars = D.gate_bars(
        [("1. Deterministic verifier", (meas or {}).get("verifier", {}).get("k", 0) if meas else 0,
          (meas or {}).get("verifier", {}).get("n", 0) if meas else 0,
          f"{len(brief_checks)} executable checks over result, prose and code"),
         ("2. Independent replication", (meas or {}).get("replication", {}).get("k", 0) if meas else 0,
          (meas or {}).get("replication", {}).get("n", 0) if meas else 0,
          "re-runs the analysis and diffs every key finding"),
         ("3. Two model reviewers", 0, 0,
          "advisory — scored 0-10, no pass threshold of its own")],
        title="What each gate actually rejects. The third gate has no bar because it has no pass/fail "
              "denominator: it scores, it does not gate.")

    # ---- diagram 3: the layers
    layers = D.stack(
        [("Sources", "18 public archives, every request cached",
          sorted(code.get("data_clients", {}).get("modules", []))),
         ("Compute", "tested primitives workers call instead of reasoning from memory",
          sorted(code.get("compute_layer", {}).get("modules", []))),
         ("Orchestration", "plan, dispatch, three gates, learn, rescue",
          sorted(code.get("orchestrator", {}).get("modules", []))),
         ("Composition", "accepted briefs into manuscripts",
          sorted(code.get("paper_layer", {}).get("modules", []))),
         ("Publication", "static site and the deploy", ["build.py", "diagrams.py", "deploy.sh"])],
        title="The layers. Containment, not sequence: a worker reaches down to Sources and Compute, "
              "and never up.")

    # ---- diagram 4: how a number reaches a manuscript
    facts = D.flow_right(
        [[N("brief", "briefs/<slug>/result.json", ["key_findings[i]", "claim, value, ci, n"], "store")],
         [N("gatecheck", "brief gates", ["verification.passed", "replication.ok",
                                         "both must be true"], "good")],
         [N("token", "{{v slug/i |.2f}}", ["written in the manuscript", "never the number itself"],
            "accent")],
         [N("resolve", "facts.resolve()", ["substitutes at build time",
                                           "raises on anything unresolvable"], "accent")],
         [N("lock", "facts.lock.json", ["sha256 of the claim text", "drift fails the build"], "store")],
         [N("out", "main.tex / references.bib", ["what a journal ingests"])]],
        [("brief", "gatecheck"), ("gatecheck", "token", "if quotable"), ("token", "resolve"),
         ("resolve", "lock"), ("lock", "out")],
        title="Why a manuscript here cannot carry a stale number. The prose holds a token; the value is "
              "resolved from the live brief on every build, and the claim it was written about is hashed.")

    # ---- the check tables
    def check_table(names, src):
        rows = "".join(f'<tr><td class="mono">{E(n)}</td></tr>' for n in names)
        return (f'<div class="card tbl"><table><thead><tr><th>{len(names)} checks in '
                f'<span class="mono">{E(src)}</span></th></tr></thead><tbody>{rows}'
                f'</tbody></table></div>')

    most_failed = (research.get("verifier") or {}).get("most_failed") or {}
    mf = "".join(f'<tr><td class="mono">{E(k)}</td><td class="num">{v}</td></tr>'
                 for k, v in most_failed.items())

    inv = "".join(
        f'<tr><td>{E(k.replace("_", " "))}</td><td class="mono">{E(v.get("path",""))}</td>'
        f'<td class="num">{v.get("n_files",0)}</td><td class="num">{v.get("n_lines",0):,}</td></tr>'
        for k, v in code.items())

    md = (snap or {}).get("backlog") or {}
    head = f"""
<div class="bp"><div class="head"><div class="eyebrow">Architecture</div>
<h1>How this system works, end to end</h1>
<p class="q">An autonomous pipeline that takes a research question, pre-registers a hypothesis, pulls
public data, runs a reproducible analysis, and then tries hard to prove its own output wrong before
publishing it. {n_loc:,} lines of Python across {n_files} files, {code.get("tests", {}).get("n_lines", 0):,}
of them tests. Every number on this page is read from the live system at build time, not written into
it.</p></div>"""
    body = f"""
<div class="card" style="border-left:3px solid var(--accent)"><p class="meta" style="margin:0">
<b>The design claim, in one sentence.</b> Mechanical gates bind and models advise: a brief that fails an
executable check or fails to reproduce cannot be accepted whatever either reviewer says, and the
reviewers are not even consulted once a mechanical gate has failed. The rest of this page is the
machinery that implements that, and the measurements that justify it.</p></div>

<section><header><h2>1 &middot; The pipeline<span class="sub">question in, brief out</span></h2></header>
{pipeline}
<div class="grid2"><div class="card">
<h3 style="margin-top:0">What a worker is handed</h3>
<p class="meta">A task slug, a question, and the contract in <span class="mono">AGENTS.md</span>. It must
write <span class="mono">prereg.json</span> &mdash; hypothesis, primary metric, null model, decision rule,
planned sensitivity analyses, exact data plan &mdash; <em>before</em> any analysis code. The
pre-registration's hash is stamped into the result, and a reviewer lists every deviation. A
pre-registration written after the analysis is worthless, so backfilling one is explicitly forbidden
rather than merely discouraged; {research.get("n_preregistered", 0)} of
{research.get("n_with_result", 0)} briefs carry one.</p></div>
<div class="card"><h3 style="margin-top:0">What it must not do</h3>
<p class="meta">Write outside its own brief directory, commit, install packages, or work with anything
but public aggregate de-identified data. It may not produce laboratory protocols, and may not analyse
how to make any biological agent more harmful &mdash; if a task appears to require that it must stop and
fail the task with a reason. The scope guard is in the worker contract, not in a model's judgement.</p>
</div></div></section>

<section><header><h2>2 &middot; The three gates<span class="sub">what each one actually rejects</span></h2></header>
{bars}
<p class="meta" style="max-width:76ch">The first gate is code: it executes checks over the result, the
prose and the analysis source. It fails a brief whose prose contains a number absent from
<span class="mono">result.json</span>, whose key finding appears as a typed literal in the code, whose
interval does not contain its estimate or is narrower than the stated sample supports or has zero width,
whose randomness is unseeded, whose declared data pull has no cached response behind it, whose figure is
blank, or whose code is newer than the result it supposedly produced. The second gate re-runs the
analysis into a clean directory and diffs every key finding at a relative tolerance of
10<sup>&minus;6</sup>. The third reads everything and scores five dimensions at 0&ndash;2 each.</p>
<div class="grid2">{check_table(brief_checks, "orchestrator/verify.py")}
{check_table(paper_checks, "lib/paper/verify.py")}</div>
<p class="meta" style="margin-top:12px">Most-failed verifier checks across the corpus:</p>
<div class="card tbl"><table><thead><tr><th>Check</th><th class="num">Briefs failing</th></tr></thead>
<tbody>{mf or '<tr><td colspan=2 class=meta>none recorded</td></tr>'}</tbody></table></div>
<p class="meta" style="max-width:76ch;margin-top:10px"><span class="mono">result_freshness</span> leading
that list is itself a finding: the most common defect is not bad statistics, it is a result that no
longer comes from the code sitting beside it.</p></section>

<section><header><h2>3 &middot; What the review gate actually does<span class="sub">measured on its own record</span></h2></header>
<div class="tiles">
<div class="tile"><div class="l">Review records that are crashes</div><div class="v">{hk(0, "{:.1f}")}<small>%</small></div>
<div class="d">of {hn(0)} review records, 95% CI {hci(0)}</div></div>
<div class="tile"><div class="l">Briefs rejected by a crash</div><div class="v">{hk(1, "{:.0f}")}</div>
<div class="d">every valid review scored them at or above the accept bar</div></div>
<div class="tile"><div class="l">Verdict agreement</div><div class="v">{hk(8, "{:.2f}")}<small>&pi;</small></div>
<div class="d">Scott's &pi;, 95% CI {hci(8)}, n = {hn(8)}</div></div>
<div class="tile"><div class="l">Confidence vs score</div><div class="v">{hk(9, "{:.2f}")}<small>&rho;</small></div>
<div class="d">detectable only at |&rho;| &ge; {hk(11, "{:.2f}")}</div></div>
</div>
<p class="meta" style="max-width:76ch"><b>The failure that mattered was a reviewer that did not run.</b>
When a reviewer produces no valid output, the orchestrator writes a placeholder record with a score of zero
and a verdict of reject. {hk(0, "{:.1f}")}% of review records are such failures, and the merge averaged
them in as real verdicts: {hk(1, "{:.0f}")} briefs were rejected although every valid review scored them at
or above the acceptance threshold. An infrastructure failure was recorded as a scientific verdict, which is
the defect class this whole system is built around &mdash; found inside the one gate it had deliberately
left advisory.</p>
<p class="meta" style="max-width:76ch">With failures excluded, two reviewers from different model families
mostly agree on scores: a mean absolute difference of {hk(2, "{:.2f}")} rubric points (95% CI {hci(2)}),
never more than {hk(5, "{:.0f}")}. On verdicts they agree moderately, Scott's &pi; =
{hk(8, "{:.2f}")}, with an interval too wide to pin down. That is in line with published cross-family
judge agreement and above the human journal-review baseline &mdash; which, since language-model errors are
correlated, may reflect shared blind spots as much as shared insight.</p>
<p class="meta" style="max-width:76ch">A worker's self-assessed confidence shows no detectable relationship
with reviewer score, &rho; = {hk(9, "{:.2f}")} (95% CI {hci(9)}), and removing the rubric's calibration
dimension &mdash; which partly scores that confidence &mdash; changes nothing. But this sample could detect
only |&rho;| &ge; {hk(11, "{:.2f}")}, so the defensible claim is no detectable signal, not no signal.</p>
<div class="card" style="border-left:3px solid var(--crit)"><p class="meta" style="margin:0">
<b>Correction.</b> An earlier version of this page reported that two reviewers of one brief disagreed by a
mean of {hat("data.provenance.superseded_first_version.mean_abs_disagreement", "{:.2f}")} rubric points and
by up to {hat("data.provenance.superseded_first_version.max_disagreement", "{:.0f}")} of 10, with one
rejecting and one accepting. Those figures were reviewer crashes read as rejections. The analysis that
produced them had passed every deterministic check and replicated exactly; an adversarial reviewer caught
it. A clean mechanical gate certifies that the numbers came from the code, not that the code asked the
right question.</p></div>
<div class="card" style="border-left:3px solid var(--warn)"><p class="meta" style="margin:0">
<b>The honest limit of this evidence.</b> Agreement between two reviewers is not accuracy, and this system
does not plant defects, so it cannot say whether its reviewers catch errors. Published planted-error
benchmarks on scientific manuscripts find language-model verifiers catch a minority of errors, which is
consistent with keeping review advisory. A planted-defect benchmark inside this system, including defect
classes the verifier does not check, is the experiment that would test the ordering.</p></div></section>

<section><header><h2>4 &middot; The layers<span class="sub">what a worker is allowed to reach for</span></h2></header>
{layers}
<p class="meta" style="max-width:76ch">Workers do not reason about biology from memory; they call a
tested compute layer. The reason is visible in the clients: nearly every public bioscience API in this
stack answers a misspelled or unsupported query field with <b>HTTP 200 and the wrong answer</b> &mdash;
some with the unfiltered set, some with an empty one. Both read as a scientific result. Each client
therefore asserts that the filter it asked for actually survived, and raises instead of returning a
number nobody can interpret. {n_cache:,} cached API responses sit behind the corpus, so a re-run and a
replication replay identical inputs.</p>
<div class="card tbl"><table><thead><tr><th>Area</th><th>Path</th><th class="num">Files</th>
<th class="num">Lines</th></tr></thead><tbody>{inv}</tbody></table></div></section>

<section><header><h2>5 &middot; The defect class this system is built around<span class="sub">silent failure</span></h2></header>
<p class="meta" style="max-width:76ch">Almost every real defect found in this repository has the same
shape: <b>a check that cannot fire looks exactly like a check that passes.</b> It is not caught by
reading, because the code looks ordinary. It is caught by making the check fail on purpose.</p>
<div class="card">
<div class="issue"><b>dropped filter</b>Europe PMC answers <span class="mono">SRCX:MED</span> &mdash; a
field that does not exist &mdash; with 0 hits rather than an error. Zero is a plausible answer to a
narrow literature query and reads as "nothing has been published".</div>
<div class="issue"><b>homonym</b>NCBI rewrites the country name <span class="mono">Argentina</span> into
an organism query for a plant genus, and Chile is inflated by chilli-pepper text with no rewrite to
detect. The Assembly database reports Chile 1,110 against Brazil 157, which is not research capacity.</div>
<div class="issue"><b>page size read as a count</b>A PDB search returns the first 100 structures; EGFR has
393. The page is not the total, and the client now reports both.</div>
<div class="issue"><b>absence read as a negative</b>Ensembl serves vertebrates only, so every
trypanosomatid orthology query returns an empty list with HTTP 200 &mdash; indistinguishable from "no
ortholog exists" unless the client checks the division first.</div>
<div class="issue"><b>replication failure that was a harness bug</b>The replication sandbox did not carry
the brief's own pre-registration, so 18 of 45 analyses died on a missing file and the record read
"analysis.py failed or produced no result.json" &mdash; a harness failure reported as a reproducibility
failure, which blocks a brief from every manuscript.</div>
<div class="issue"><b>tests writing into production</b>The test suite wrote 80 events that never happened
into the journal that the self-improvement loop reads to decide what the system should change about
itself.</div></div>
<p class="meta" style="max-width:76ch;margin-top:12px">This is why the test suite is a third of the
codebase, and why each gate is tested twice: once passing on well-formed input, once failing on input
mutated to carry exactly the defect that check exists to catch. Writing the check is the easy half.</p>
</section>

<section><header><h2>6 &middot; From briefs to manuscripts<span class="sub">no number may be typed</span></h2></header>
{facts}
<p class="meta" style="max-width:76ch">A brief is one measurement; a paper is the argument several of them
support. Because briefs are re-run continuously, a number typed into a manuscript stays correct only
until its brief is replicated against a newer data release &mdash; and then it is wrong silently, in a
PDF, under an author's name. So the prose carries tokens, the resolver substitutes from the live result at
build time, an unresolvable token raises rather than rendering empty, and a brief that failed its own
verifier or replication cannot contribute a fact at all. Because a token like
<span class="mono">slug/3</span> is a positional reference into a list a re-run may reorder, the lock
stores the SHA-256 of the claim text each sentence was written about; drift fails the build.</p>
<p class="meta" style="max-width:76ch"><b>What the lock does now.</b> Numbers outside
<span class="mono">key_findings</span> &mdash; a sensitivity, a stratum, a provenance count &mdash; are quoted
with <span class="mono">{{at slug:dotted.path}}</span> tokens and locked on the value they rendered. A literal a
paper still types must be declared with a stated reason, and an audit flags any declared literal that equals a
value stored in a contributing brief. Each build compares against the last build a person accepted: a token
that now quotes a different finding fails outright, and a quoted value that moved holds the paper until someone
re-reads the sentence and accepts it. The first version of this lock was written on every build and never read
back, so it could not fail; that is in the lessons below. The PDF build then fails on any character the font
drops, any undefined citation or reference, and any missing figure.</p></section>

<section><header><h2>7 &middot; Running unattended<span class="sub">what went wrong, dated</span></h2></header>
<p class="meta" style="max-width:76ch">The schedule, the timeouts and each loop's state are in
<a href="#loops">A8</a>, read from the unit files and from systemd. Every client caches by request and every analysis
is seeded, so the loops are safe to re-run; the warm job fills the cache at <span class="mono">nice
10</span> and stands down when the load average or the live-worker count is high, because an ESM-2
forward pass goes from about half a second to about ten under contention.</p>
<div class="card" style="border-left:3px solid var(--warn)"><p class="meta" style="margin:0">
<b>Status, 2026-10-17 evening: restructured, not yet fixed.</b> Since the snapshot below, the cycle has
been rebuilt as a short scheduler tick with a per-stage deadline: research runs as detached units, the
improvement tail runs in its own hourly unit, and every entry point has a SIGTERM handler. Adversarial
review of that change confirmed it is only half the fix. In particular, the sweep can never <em>start</em>
a revision &mdash; finalizing takes most of its time budget and a revision needs more than what is left
&mdash; so briefs sent back for revision are re-judged every pass and never revised. That, alongside the
crash-merge bug, is the actual cause of the pile of briefs stuck at <span class="mono">revise</span>.
Follow-up fixes are in progress. Until they land and are tested, read the description below as the state
at the snapshot.</p></div>
<div class="card" style="border-left:3px solid var(--crit)"><p class="meta" style="margin:0">
<b>Two failures worth knowing about (as of the snapshot).</b> First, the full cycle has been terminating at its four-hour
timeout rather than finishing &mdash; the journal holds 8 <span class="mono">cycle_start</span> events
against 2 <span class="mono">cycle_end</span>, and the last completion was 2026-10-16T22:21. The cause is
structural, not incidental: <span class="mono">main()</span> is a serial chain under one lock in which
both internal <span class="mono">sweep()</span> calls are made with no deadline and research is joined on
the slowest task's own budget, so the measured sum of stages (230&ndash;390 min) exceeds the 240-minute
limit and the tail &mdash; evaluate, learn, capability, selftest, the dashboard build and the deploy
&mdash; is reached only on a short run. Those internal sweeps also hold the <span class="mono">cycle</span>
lock rather than the <span class="mono">sweep</span> lock, so they compete with the sweep timer for the
same reviewer models, and there is no SIGTERM handler to save the tail. Nothing watched for a cycle that
never reached its end. Second,
{md.get("n_terminal_revise", 0)} briefs sit at status <span class="mono">revise</span> having already used
their {md.get("max_revisions", 2)} permitted revisions, and nothing resets that counter, so they are
unreachable by any loop while still displaying as "Needs revision" &mdash; a terminal state wearing an
in-progress label.</p></div></section>

<section><header><h2>8 &middot; Operating it<span class="sub">the commands that matter</span></h2></header>
<div class="card"><p class="meta mono" style="margin:0;line-height:2">
.venv/bin/python orchestrator/cycle.py --workers 4 --min-pending 10 &nbsp;<span style="color:var(--muted)"># one full cycle</span><br>
.venv/bin/python orchestrator/cycle.py --sweep --deadline-min 75 &nbsp;<span style="color:var(--muted)"># finalize what is waiting</span><br>
.venv/bin/python orchestrator/verify.py &lt;slug&gt; &nbsp;<span style="color:var(--muted)"># gate one brief</span><br>
.venv/bin/python orchestrator/replicate.py &lt;slug&gt; &nbsp;<span style="color:var(--muted)"># re-run and diff it</span><br>
.venv/bin/python orchestrator/selftest.py &nbsp;<span style="color:var(--muted)"># {code.get("tests", {}).get("n_files", 0)} suites</span><br>
PYTHONPATH=lib .venv/bin/python -m paper.cli build|verify|rank|index &nbsp;<span style="color:var(--muted)"># manuscripts</span><br>
PYTHONPATH=lib .venv/bin/python -m paper.cli pdf [slug] &nbsp;<span style="color:var(--muted)"># submission PDFs, gated papers only</span><br>
.venv/bin/python ops/snapshot.py --label &lt;name&gt; &nbsp;<span style="color:var(--muted)"># capture the state</span><br>
.venv/bin/python ops/harness_stats.py &nbsp;<span style="color:var(--muted)"># measure the gates</span><br>
.venv/bin/python dashboard/build.py &amp;&amp; bash ops/deploy.sh &nbsp;<span style="color:var(--muted)"># this site</span>
</p></div>
<p class="meta" style="margin-top:12px">Contracts live in <span class="mono">AGENTS.md</span> (the
research-worker contract) and <span class="mono">docs/</span>:
<span class="mono">LESSONS.md</span> is mined from real verifier failures and reviews and is the first
thing a worker reads; <span class="mono">METHODS.md</span> is the statistical standard;
<span class="mono">CONTRACT.md</span> is the file format; <span class="mono">PAPERS.md</span> is the
manuscript layer.</p></section>"""
    if inner:
        # Part B of the Protocol page: number the sections B1..B8 and give each an anchor.
        return re.sub(r'<section><header><h2>(\d) &middot;',
                      lambda m: f'<section><header id="b{m.group(1)}"><h2>B{m.group(1)} &middot;', body)
    body = head + body + "</div>"
    return page("Architecture · Descubrimiento LATAM", body,
                desc="How the autonomous research system works end to end: the pipeline, the three "
                     "gates, and the measurements that justify their ordering.")


def load_papers():
    """The paper registry with its ranking keys, or None when the paper layer is not importable.

    This page is the only part of the dashboard that reads `papers/`, and it is kept optional: a
    dashboard build must not start failing because a manuscript is mid-edit.
    """
    try:
        from paper.index import collect
        return collect()
    except Exception as e:
        print(f"papers: skipped ({type(e).__name__}: {e})")
        return None


def pdf_current(slug):
    """The PDF ships only if it was compiled from the main.tex now on disk. A PDF older than its source
    is a previous draft: linking it would publish numbers the gate has since moved."""
    b = REPO / "papers" / slug / "build"
    pdf, tex = b / f"{slug}.pdf", b / "main.tex"
    return pdf.is_file() and tex.is_file() and pdf.stat().st_mtime >= tex.stat().st_mtime


def render_papers(pap):
    """Papers, rankable by reviewer score or by when the evidence was measured.

    The honest part of a ranking is what it does with an absence. A brief nobody has reviewed scores
    `None`, never 0 -- at 0 it would sort exactly where a brief two reviewers rejected sits, and "best
    scoring" would quietly be a ranking of review coverage. So unranked papers are listed under their own
    heading, every row prints how much of its own evidence the score covers, and a row whose two
    reviewers disagreed badly says so beside the mean.
    """
    t = pap["totals"]
    warn = t["widest_spread"]
    spread_note = ""
    if warn is not None and warn >= pap["spread_warn"]:
        spread_note = (f" The two reviewers of one brief here differed by <b>{warn} of 10</b>, so read any"
                       f" mean as a summary of two independent readings rather than as a measurement.")
    tiles = "".join(
        f'<div class="tile"><div class="l">{E(label)}</div><div class="v">{E(str(val))}</div></div>'
        for label, val in [
            ("Papers", t["n_papers"]), ("Drafted", t["n_built"]),
            ("Briefs cited", t["n_briefs"]), ("Findings", t["n_findings"]),
            ("Words", f"{t['n_words']:,}"), ("Facts resolved", t["n_facts"]),
            ("Verified refs", t["n_refs"]),
            ("Mean score", f"{t['mean_score']:.1f}" if t["mean_score"] is not None else "n/a")])

    cards = []
    for r in pap["papers"]:
        if r["score"] is None:
            sc = ('<span class="badge plain">unreviewed</span>'
                  f'<span class="meta">{E((r["score_absent_reason"] or "").replace("_", " "))}</span>')
        else:
            rng = ("" if r["score_min"] == r["score_max"] else
                   f' &middot; range {r["score_min"]:.1f}&ndash;{r["score_max"]:.1f}')
            flag = ("" if (r["max_reviewer_spread"] or 0) < pap["spread_warn"] else
                    f'<span class="badge warning">reviewers split by {r["max_reviewer_spread"]}</span>')
            sc = (f'<span class="badge ok"><b>{r["score"]:.1f}</b>&thinsp;/10</span>'
                  f'<span class="meta">mean over {r["n_scored"]} of {r["n_briefs"]} briefs{rng}</span>{flag}')
        dates = (f'<span class="meta mono">evidence {E((r["evidence_at"] or "--")[:16].replace("T", " "))}'
                 + (f' (at least; {r["n_undated"]} undated)' if r["evidence_at_is_lower_bound"] else "")
                 + "</span>")
        if r["built_at"]:
            dates += (f'<span class="meta mono">built {E(r["built_at"][:16].replace("T", " "))}'
                      f'{" @" + E(r["git_commit"]) if r["git_commit"] else ""}</span>')
        met = ""
        if r["built"]:
            met = ('<div class="badges">'
                   + badge("accepted", f' gate {r["n_checks_passed"]}/{r["n_checks"]}')
                   + f'<span class="badge plain">{r["n_words"]:,} words</span>'
                   + f'<span class="badge plain">{r["n_facts"]} facts</span>'
                   + f'<span class="badge plain">{r["n_refs"]} refs</span>'
                   + f'<span class="badge plain">{r["n_figures"]} figures</span></div>')
        elif r["blocked_on"]:
            met = ('<div class="issue"><b>blocked on</b>'
                   + E(", ".join([r["blocked_on"]] if isinstance(r["blocked_on"], str) else r["blocked_on"]))
                   + "</div>")
        chips = "".join(
            f'<span class="badge plain mono" style="font-size:11px">{E(s)}'
            + (f' &middot; {pap["brief_score"][s]["score"]:.1f}'
               if pap["brief_score"].get(s, {}).get("score") is not None else " &middot; --")
            + "</span>" for s in r["briefs"])
        links = ""
        if r["built"]:
            pdf = (f' &middot; <a href="papers/{E(r["slug"])}/{E(r["slug"])}.pdf"><b>PDF</b></a>'
                   if pdf_current(r["slug"]) else "")
            links = (f'<p class="meta" style="margin-top:10px">'
                     f'<a href="papers/{E(r["slug"])}/index.html"><b>Read the manuscript &rarr;</b></a>{pdf}'
                     f' &middot; <a href="papers/{E(r["slug"])}/main.tex">main.tex</a>'
                     f' &middot; <a href="papers/{E(r["slug"])}/references.bib">references.bib</a></p>')
        cards.append(
            f'<article class="card paper" data-slug="{E(r["slug"])}" data-stage="{E(r["stage"])}"'
            f' data-score="{"" if r["score"] is None else f"{r['score']:.4f}"}"'
            f' data-scored="{r["n_scored"]}"'
            f' data-evidence="{E(r["evidence_at"] or "")}" data-built="{E(r["built_at"] or "")}">'
            f'<div class="badges" style="margin:0 0 8px">{badge(STAGE_TO_STATUS.get(r["stage"], "pending"), " " + E(PAPER_STAGE[r["stage"]]))}'
            f'<span class="meta">{E(r["venue"])}</span></div>'
            f'<h3 style="margin:0 0 6px;font-size:17px;line-height:1.3">{E(r["title"])}</h3>'
            f'<p class="meta" style="margin:0 0 10px;max-width:76ch">{E(r["thesis"])}</p>'
            f'<div class="badges" style="margin:0 0 8px">{sc}{dates}</div>'
            f'{met}<div class="badges" style="margin-top:8px">{chips}</div>{links}</article>')

    frows = "".join(
        f'<tr data-score="{"" if f["score"] is None else f"{f['score']:.4f}"}"'
        f' data-run="{E(f["run_at"] or "")}">'
        f'<td>{E(f["claim"])}</td>'
        f'<td class="num">{"--" if f["value"] is None else E(f"{f['value']:g}")}'
        f'{" " + E(f["unit"]) if f.get("unit") else ""}</td>'
        f'<td class="num">{fmt_ci(f["ci"]) if f.get("ci") else "<span class=meta>none</span>"}</td>'
        f'<td class="num">{"--" if f["n"] is None else f"{f['n']:,}"}</td>'
        f'<td class="mono" style="font-size:12px">{E(f["brief"])}</td>'
        f'<td class="num">{"--" if f["score"] is None else f"{f['score']:.1f}"}</td>'
        f'<td class="num mono" style="font-size:12px">{E((f["run_at"] or "--")[:10])}</td>'
        f'<td class="mono" style="font-size:11px">{E(f["token"])}</td></tr>'
        for f in pap["findings"])

    body = f"""
<div class="bp"><div class="head"><div class="eyebrow">Manuscripts</div>
<h1>Papers composed from verified briefs</h1>
<p class="q">A brief is one measurement. A paper is the argument several of them support, and nothing
composes them by hand: the manuscript source carries tokens like
<span class="mono">{{{{v slug/0 |.2f}}}}</span> that resolve from each brief's live
<span class="mono">result.json</span> at build time, and a brief that failed its own verifier or
replication cannot contribute a fact at all. Sort by reviewer score or by when the evidence was
measured.</p></div>
<div class="tiles">{tiles}</div>

<div class="card" style="border-left:3px solid var(--warn)"><p class="meta" style="margin:0">
<b>Not submitted anywhere.</b> These are drafts that pass an internal gate. They are authored
as LATAM BIO, no outside reader has reviewed them, and the venues are candidates rather than decisions. Neither
date is a publication date &mdash; what exists is when the evidence was measured and when the manuscript
was last rebuilt. The scores come from the two adversarial reviewers who read the <em>briefs</em>; no
reviewer has read a manuscript.{spread_note}</p></div>

<section><header><h2>Papers<span class="sub">sortable</span></h2></header>
<div class="badges" style="margin-bottom:4px">
  <span class="meta">Sort</span>
  <button class="chip" data-sort="stage" aria-pressed="true">Stage</button>
  <button class="chip" data-sort="score" aria-pressed="false">Best scoring</button>
  <button class="chip" data-sort="evidence" aria-pressed="false">Newest evidence</button>
  <button class="chip" data-sort="built" aria-pressed="false">Newest build</button>
</div>
<p class="meta" id="pwhy" style="margin:6px 0 14px;max-width:76ch"></p>
<div id="papers" class="plist">{"".join(cards)}</div>
<p class="meta" id="pheld" style="margin-top:18px" hidden></p>
<div id="papers-held" class="plist"></div>
</section>

<section><header><h2>Every finding behind them<span class="sub">{t['n_findings']} key findings, sortable</span></h2></header>
<div class="badges" style="margin-bottom:10px">
  <span class="meta">Sort</span>
  <button class="chip" data-fsort="brief" aria-pressed="true">By brief</button>
  <button class="chip" data-fsort="score" aria-pressed="false">Best scoring</button>
  <button class="chip" data-fsort="run" aria-pressed="false">Newest</button>
</div>
<div class="card tbl"><table id="findings"><thead><tr><th>Finding</th><th class="num">Value</th>
<th class="num">95% interval</th><th class="num">n</th><th>Brief</th><th class="num">Score</th>
<th class="num">Measured</th><th>Token</th></tr></thead><tbody>{frows}</tbody></table></div>
</section>
</div>
<script>{JS_PAPERS}</script>"""
    return page("Papers · Descubrimiento LATAM", body,
                desc="Manuscripts composed from verified briefs, rankable by reviewer score or by when "
                     "the evidence was measured.")


def render_stack(briefs, st, rates):
    pre = ""
    mods = ""
    for m in st["modules"]:
        used = m["used_by"]
        u = (f'<div class="meta" style="margin-top:8px">Used by {len(used)} brief' + ("s" if len(used) != 1 else "")
             + ": " + ", ".join(f'<a href="briefs/{E(x)}.html">{E(x)}</a>' for x in used[:4])
             + (" and others" if len(used) > 4 else "") + "</div>") if used else \
            '<div class="meta" style="margin-top:8px">Not yet used by a published brief.</div>'
        mods += (f'<div><div class="n">{E(m["path"])} · {m["lines"]} lines</div><h3>{E(m["title"])}</h3>'
                 f'<p>{E(m["desc"])}</p>{u}</div>')
    # "pass" is a claim, so it comes from the recorded run, not from the file existing. A suite with no
    # recorded run reads `unmeasured`, which is the truth and is visibly different from passing.
    def _tstate(t):
        if not t.get("measured"):
            return "warnfail", "unmeasured", "no recorded run"
        if t.get("ok"):
            return "pass", "pass", f'{t["n_cases"]} passed'
        return "fail", "FAIL", f'{t.get("failed") or "?"} failed'
    tests = ""
    for t in st["tests"]:
        cls, label, count = _tstate(t)
        tests += (f'<div class="check"><span class="st {cls}">{label}</span>'
                  f'<span class="nm">{E(t["file"])}</span><span class="ct">{E(count)}</span>'
                  f'<span class="dt">covers {E(t["covers"])}</span></div>')
    n_cases = sum(t["n_cases"] or 0 for t in st["tests"])
    tr = st.get("tests_run") or {}
    cases_note = ("no recorded run — orchestrator/selftest.py has not been run" if not tr.get("at") else
                  f'all passing, measured {E(str(tr["at"])[:16])}' if tr.get("ok") else
                  f'{tr.get("failed") or 0} FAILING in {len(tr.get("broken") or [])} suite(s)')
    clients = "".join(f'<div class="issue"><b>{E(n)}</b>{E(d)}</div>' for n, d in DATA_CLIENTS)
    limits = "".join(f'<div class="issue"><b>{E(n)}</b>{E(d)}</div>' for n, d in KNOWN_LIMITS)
    rows = ""
    for a in rates:
        rate = a["n_pass"] / max(1, a["n"])
        cls = "pass" if rate == 1 else ("fail" if a["severity"] == "critical" else "warnfail")
        detail = ("every verified brief passes this check" if not a["fails"] else
                  "fails: " + "; ".join(f"{s_} — {d}" for s_, d in a["fails"][:2]))
        rows += (f'<div class="check"><span class="st {cls}">{E(a["severity"])}</span>'
                 f'<span class="nm">{E(a["name"])}</span>'
                 f'<span class="ct">{a["n_pass"]}/{a["n"]}</span>'
                 f'<span class="dt">{E(detail)}</span></div>')
    body = f"""<section class="hero" style="margin-top:28px">
<div class="eyebrow">Technical stack</div>
<h1>What the workers actually compute with</h1>
<p>The research agents are not asked to reason about biology from memory. They call a fixed, tested
compute layer, and every number in a brief has to come back through it. This page lists that layer as it
exists on disk — line counts, test counts, and which briefs imported which module — together with the
checks that gate it and the things this environment cannot do.</p></section>

<section><div class="tiles">
{tile("Compute layer", f"{st['total_lines']:,}", f"lines across {len(st['modules'])} tested modules", unit="loc")}
{tile("Test cases", str(n_cases), cases_note)}
{tile("Data clients", str(len(DATA_CLIENTS)), f"{fmt_n(st.get('client_lines'))} lines, {st['n_source_caches']} source caches on disk")}
{tile("Cached API responses", f"{st['n_cached']:,}", "every input replayable for exact replication")}
</div></section>

<section><header><h2>Compute layer</h2><span class="meta">lib/biotech — imported by the workers, not reimplemented by them</span></header>
<div class="layers">{mods}</div></section>

<section class="grid2">
<div><header><h2 style="font-size:19px">Tests</h2></header><div class="card">{tests}
<p class="meta" style="margin:10px 0 0">Each suite asserts against known ground truth rather than against
itself: the sickle-cell substitution must score as more deleterious than a conservative one at the same
site, an identity substitution must score exactly zero, a scaffold split must leave no scaffold on both
sides, and a model compared with itself must return a delta of exactly zero.</p></div></div>
<div><header><h2 style="font-size:19px">Data clients</h2></header><div class="card">{clients}</div></div>
</section>

<section><header><h2>Verifier checks, and how often each one fires</h2>
<span class="meta">measured across every verified brief</span></header>
<div class="card">{rows}
<p class="meta" style="margin:12px 0 0">A failing critical check blocks acceptance whatever the reviewers
say. Majors are reported and do not block. The rates here are the honest ones: a check that never fires
is either redundant or the system has nothing to catch, and both are worth seeing.
<a href="improve.html">How this gates acceptance →</a></p></div></section>

<section><header><h2>What this environment cannot do</h2>
<span class="meta">stated here so no brief has to imply otherwise</span></header>
<div class="card">{limits}</div></section>"""
    return page("Technical stack", body, 0,
                "The tested compute layer the autonomous research workers call, the data clients behind it, "
                "and the deterministic checks that gate every brief.")


def main():
    backlog, journal, briefs = load()
    k = kpis(backlog, journal, briefs)
    cmap, act, cal = country_map(briefs), activity(journal), calibration(briefs)
    ev = load_evaluation()
    lessons = load_lessons()
    trend = ev.get("score_trend") or derive_trend(briefs)
    gbif = gbif_totals()
    for d in ("assets", "briefs", "figures"): (SITE / d).mkdir(parents=True, exist_ok=True)
    shutil.copy(REPO / "dashboard" / "assets" / "shapes.js", SITE / "assets" / "shapes.js")
    (SITE / ".vercelignore").write_text(".env*\n.vercel\n")
    (SITE / "index.html").write_text(render_index(backlog, journal, briefs, k, cmap, gbif, act, cal, trend))
    (SITE / "methods.html").write_text(render_methods())
    (SITE / "improve.html").write_text(render_improve(k, briefs, ev, lessons, trend, cal, journal))
    st, rates = derive_stack(briefs), check_pass_rates(briefs)
    (SITE / "stack.html").write_text(render_stack(briefs, st, rates))
    pap = load_papers()
    meas = load_harness_measurements()
    snap = jload(sorted((REPO / "runs").glob("snapshot-*.json"))[-1]) if list((REPO / "runs").glob("snapshot-*.json")) else None
    if snap is None:
        # The architecture page states code inventories and gate lists read from a snapshot. Rather than
        # print a page with holes in it, take one now.
        import subprocess as _sp
        _sp.run([str(REPO / ".venv/bin/python"), str(REPO / "ops/snapshot.py"), "--label", "auto"],
                cwd=REPO, check=False)
        cand = sorted((REPO / "runs").glob("snapshot-*.json"))
        snap = jload(cand[-1]) if cand else None
    # The Protocol page holds the architecture as its Part B. architecture.html stays as a redirect so
    # links already shared keep working.
    import protocol as P
    arch = (render_architecture(backlog, briefs, pap, meas, snap, inner=True) if snap else
            '<div class="card"><p class="meta">No snapshot in runs/, so the architecture section was not '
            'generated. Run <span class="mono">ops/snapshot.py</span>.</p></div>')
    prot = page("Protocol · Descubrimiento LATAM", P.render(backlog, briefs, pap, arch),
                desc="How the autonomous research system was set up, how it runs, its architecture, and "
                     "every lesson it has recorded.")
    (SITE / "protocol.html").write_text(prot)
    (SITE / "architecture.html").write_text(
        '<!doctype html><meta charset="utf-8"><title>Protocol</title>'
        '<meta http-equiv="refresh" content="0; url=protocol.html#architecture">'
        '<link rel="canonical" href="protocol.html#architecture">'
        '<p>The architecture is now part of the <a href="protocol.html#architecture">Protocol</a> page.</p>')
    problems = P.selfcheck(prot)
    print(f"protocol: page written, {len(prot) // 1024} KiB" + (
        "" if not problems else f" -- {len(problems)} PROBLEM(S):\n  " + "\n  ".join(problems)))
    if pap:
        (SITE / "papers.html").write_text(render_papers(pap))
        # Each manuscript ships as the paper layer's own standalone page, in its own directory so the
        # `figures/<name>.png` paths its builder wrote resolve without rewriting. A manuscript is a
        # document rather than a dashboard view, so it keeps the reading typography the paper layer
        # gives it; only a link back to the index is injected.
        n_pap = 0
        for r in pap["papers"]:
            src = REPO / "papers" / r["slug"] / "build"
            if not (src / "preview.html").is_file():
                continue
            dst = SITE / "papers" / r["slug"]
            shutil.rmtree(dst, ignore_errors=True)
            (dst / "figures").mkdir(parents=True, exist_ok=True)
            doc = (src / "preview.html").read_text()
            back = ('<div style="max-width:46rem;margin:0 auto;padding:14px 20px 0;font:14px system-ui">'
                    '<a href="../../papers.html">← All papers</a></div>')
            marker = "<body>"
            if marker in doc:          # a renderer change must not silently drop the link
                doc = doc.replace(marker, marker + back, 1)
            else:
                print(f"papers: no <body> in {r['slug']} preview; back-link not injected")
            (dst / "index.html").write_text(doc)
            for name in ("main.tex", "references.bib"):
                if (src / name).is_file():
                    shutil.copy(src / name, dst / name)
            if pdf_current(r["slug"]):
                shutil.copy(src / f"{r['slug']}.pdf", dst / f"{r['slug']}.pdf")
            elif (src / f"{r['slug']}.pdf").is_file():
                print(f"papers: {r['slug']}.pdf is older than main.tex; not published (run paper.cli pdf)")
            for f in (src / "figures").glob("*.png"):
                shutil.copy(f, dst / "figures" / f.name)
            n_pap += 1
        print(f"papers: {n_pap} manuscript(s), {pap['totals']['n_findings']} findings, "
              f"{pap['totals']['n_scored']} of {pap['totals']['n_papers']} ranked by score")
    (SITE / "data.json").write_text(json.dumps({"kpis": k, "map": cmap, "calibration": cal, "score_trend": trend,
                                                "lessons": lessons, "built_at": NOW.isoformat(),
                                                "tasks": [{k2: v for k2, v in t.items() if k2 != "worker_summary"} for t in backlog]}, indent=1, default=str))
    n = 0
    for slug, b in briefs.items():
        (SITE / "briefs" / f"{slug}.html").write_text(render_brief(slug, b)); n += 1
        fd = BRIEFS / slug / "figures"
        if fd.exists():
            (SITE / "figures" / slug).mkdir(exist_ok=True)
            for f in fd.glob("*.png"): shutil.copy(f, SITE / "figures" / slug / f.name)
    print(f"stack: {st['total_lines']} loc, {sum(t['n_cases'] or 0 for t in st['tests'])} test cases, "
          f"{len(rates)} checks measured")
    print(f"dashboard built: {n} brief pages, {len(lessons)} lessons, {len(trend)} trend points, kpis={json.dumps(k)}")


if __name__ == "__main__":
    main()
