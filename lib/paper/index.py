"""Render the papers index as a self-contained page that can be re-sorted by score or by date.

Why this is generated rather than written. The index carries the same numbers the manuscripts carry, and
the manuscripts are rebuilt whenever a contributing brief is re-run -- `cliff-rate-vs-noise-floor` moved
from ChEMBL 36 to 37 in the middle of one afternoon. A hand-written index would have been wrong within
the hour, in a page under our names, which is the same argument that keeps literal numbers out of a
manuscript (docs/PAPERS.md). So every figure on this page is read from `papers/*/paper.json`, the build
records under `papers/*/build/`, and the briefs' own review and result files.

**The ranking is the part that is easy to get dishonest.** Two things are reported alongside every score,
because without them the sort misleads:

* **How much of the paper the score covers.** A mean of 8.5 over two of six contributing briefs is not
  the same claim as 8.5 over six of six, so `n_scored/n_briefs` is printed on the face of every row.
* **How far the two reviewers disagreed.** The widest single-brief disagreement in this corpus is 9 points
  out of 10 -- one reviewer rejected `antiparasitic-frequent-hitters` with a 0 while the other accepted it
  with an 8. A mean over reviewers that far apart is an average of two incompatible readings, not a
  measurement, and a row carrying one says so.

And nothing unscored or undated is sorted as a zero. Papers with no reviewed evidence sort into their own
trailing group, labelled; if they were given 0.0 they would be indistinguishable from papers two reviewers
actually rejected, and "best scoring" would silently become a ranking of review coverage.

Neither date is a publication date, and the page says so: nothing here has been submitted anywhere. What
exists is `built_at` (when the manuscript was last rebuilt from its briefs) and `evidence_at` (the most
recent contributing measurement, from each brief's `capsule.run_at`).

The output is in Artifact page form -- a `<title>`, a `<style>` and body content, with no document
skeleton -- because publishing it is what it is for.
"""
from __future__ import annotations

import html
import json
from pathlib import Path

from .evidence import paper_evidence

REPO = Path(__file__).resolve().parents[2]
PAPERS = REPO / "papers"
BRIEFS = REPO / "briefs"

STAGE_ORDER = {"drafting": 0, "planned": 1, "blocked": 2, "needs-brief": 3}
STAGE_LABEL = {"drafting": "builds & passes the gate", "planned": "evidence ready, not drafted",
               "blocked": "contributing briefs failing", "needs-brief": "no brief yet"}
# A reviewer disagreement at or above this many rubric points makes the mean an average of two
# incompatible readings. Measured: the corpus maximum is 9.
SPREAD_WARN = 4


def _read(p: Path):
    try:
        return json.loads(p.read_text())
    except Exception:
        return None


def _ci_display(ci) -> str | None:
    """A finding's interval as one display string.

    Briefs write `ci` two ways -- 163 as a string like `"[65.33, 76.17] 95%"` and 26 as a two-element
    list -- so a consumer that assumed a string crashed on the list. This is for display only; the fact
    resolver parses the raw field itself and is strict about it, because a sentence in a manuscript must
    not be built on a shape we merely coerced.
    """
    if ci is None or isinstance(ci, str):
        return ci
    if isinstance(ci, (list, tuple)) and len(ci) == 2:
        return f"[{ci[0]}, {ci[1]}]"
    return str(ci)


def collect(papers_dir: Path | None = None, briefs_dir: Path | None = None) -> dict:
    """Everything the page shows, as plain data. Separated from rendering so it can be tested."""
    pd, bd = papers_dir or PAPERS, briefs_dir or BRIEFS
    rows, findings = [], []
    for d in sorted(x for x in pd.iterdir() if x.is_dir()) if pd.is_dir() else []:
        reg = _read(d / "paper.json")
        if not reg:
            continue
        build = d / "build"
        ver, prov = _read(build / "verification.json"), _read(build / "provenance.json")
        slugs = reg.get("briefs") or []
        ev = paper_evidence(slugs, briefs_dir=bd)
        row = {
            "slug": d.name,
            "title": reg.get("title") or d.name,
            "stage": reg.get("stage") or "?",
            "venue": (reg.get("venue_target") or "").split(" (primary)")[0],
            "thesis": reg.get("thesis") or "",
            "briefs": slugs,
            "n_briefs": len(slugs),
            "built": (build / "preview.html").is_file(),
            "built_at": (prov or {}).get("built_at"),
            "git_commit": (prov or {}).get("git_commit"),
            "n_words": (prov or {}).get("n_words"),
            "n_facts": (prov or {}).get("n_facts_resolved"),
            "n_figures": (prov or {}).get("n_figures"),
            "n_refs": ((prov or {}).get("bibliography") or {}).get("n_entries"),
            "n_checks_passed": sum(1 for c in (ver or {}).get("checks", []) if c.get("passed")),
            "n_checks": (ver or {}).get("n_checks"),
            "gate_passed": (ver or {}).get("passed"),
            "n_critical": (ver or {}).get("n_critical_failed"),
            "blocked_on": reg.get("blocked_on"),
            # the two sort keys, plus everything needed to read them honestly
            "score": ev["score"],
            "n_scored": ev["n_scored"],
            "n_unscored": ev["n_unscored"],
            "score_min": ev["score_min"],
            "score_max": ev["score_max"],
            "max_reviewer_spread": ev["max_reviewer_spread"],
            "score_absent_reason": ev.get("score_absent_reason"),
            "evidence_at": ev["evidence_at"],
            "evidence_from": ev["evidence_from"],
            "evidence_at_is_lower_bound": ev["evidence_at_is_lower_bound"],
            "n_undated": ev["n_undated"],
        }
        rows.append(row)

        # Every key finding behind this paper, carrying the score and date of the brief it came from.
        for s in slugs:
            be = ev["briefs"][s]
            res = _read(bd / s / "result.json") or {}
            for i, kf in enumerate(res.get("key_findings") or []):
                findings.append({
                    "paper": d.name, "paper_title": row["title"], "brief": s, "idx": i,
                    "claim": kf.get("claim") or "", "value": kf.get("value"),
                    "unit": kf.get("unit"), "ci": _ci_display(kf.get("ci")), "n": kf.get("n"),
                    "token": f"{{{{v {s}/{i}}}}}",
                    "score": be["score"], "n_reviews": be["n_reviews"], "spread": be["spread"],
                    "run_at": be["run_at"], "confidence": be["confidence"], "status": be["status"],
                })

    rows.sort(key=lambda r: (STAGE_ORDER.get(r["stage"], 9), r["slug"]))
    scored = [r for r in rows if r["score"] is not None]
    totals = {
        "n_papers": len(rows),
        "n_built": sum(1 for r in rows if r["built"]),
        "n_briefs": len({s for r in rows for s in r["briefs"]}),
        "n_words": sum(r["n_words"] or 0 for r in rows),
        "n_facts": sum(r["n_facts"] or 0 for r in rows),
        "n_refs": sum(r["n_refs"] or 0 for r in rows),
        "n_findings": len(findings),
        "n_scored": len(scored),
        "n_unscored": len(rows) - len(scored),
        # A corpus mean over papers that have a score. None, not 0, when none does.
        "mean_score": (sum(r["score"] for r in scored) / len(scored)) if scored else None,
        "widest_spread": max((r["max_reviewer_spread"] for r in rows
                              if r["max_reviewer_spread"] is not None), default=None),
        "newest_evidence": max((r["evidence_at"] for r in rows if r["evidence_at"]), default=None),
    }
    # Per-brief scores, flattened once. Part of `collect` rather than of the renderer because the
    # dashboard builds its own page from the same data and needs them too.
    brief_score = {}
    for f in findings:
        brief_score.setdefault(f["brief"], {"score": f["score"], "n_reviews": f["n_reviews"],
                                            "spread": f["spread"]})
    for r in rows:
        for s in r["briefs"]:
            brief_score.setdefault(s, {"score": None, "n_reviews": 0, "spread": None})
    return {"papers": rows, "findings": findings, "totals": totals, "spread_warn": SPREAD_WARN,
            "brief_score": brief_score}


# ---- rendering --------------------------------------------------------------

def _esc(x) -> str:
    return html.escape(str(x if x is not None else ""))


CSS = """
:root{
  --bg:#f7f6f3; --panel:#fffefb; --panel-2:#f1efe9; --ink:#1b1a17; --ink-2:#4a4740;
  --ink-3:#7c776c; --rule:#ddd9cf; --rule-2:#eae6dc;
  --accent:#0f5c4a; --accent-soft:#e3efe9; --warn:#8a4b12; --warn-soft:#f6e9da;
  --bad:#8c2f2f; --bad-soft:#f6e3e1; --good:#1f6b3f;
  --mono:ui-monospace,"SFMono-Regular",Menlo,Consolas,monospace;
}
@media (prefers-color-scheme:dark){ :root:not([data-theme="light"]){
  --bg:#13151a; --panel:#1b1e25; --panel-2:#23272f; --ink:#eceae4; --ink-2:#b9b5ab;
  --ink-3:#8b867c; --rule:#2e333c; --rule-2:#252931;
  --accent:#58c3a6; --accent-soft:#17312b; --warn:#d99a57; --warn-soft:#32261a;
  --bad:#dd8b84; --bad-soft:#331f1e; --good:#6fc98d; color-scheme:dark;
}}
:root[data-theme="dark"]{
  --bg:#13151a; --panel:#1b1e25; --panel-2:#23272f; --ink:#eceae4; --ink-2:#b9b5ab;
  --ink-3:#8b867c; --rule:#2e333c; --rule-2:#252931;
  --accent:#58c3a6; --accent-soft:#17312b; --warn:#d99a57; --warn-soft:#32261a;
  --bad:#dd8b84; --bad-soft:#331f1e; --good:#6fc98d; color-scheme:dark;
}
*{box-sizing:border-box}
body{background:var(--bg); color:var(--ink);
  font-family:"Source Serif 4",Georgia,"Times New Roman",serif; font-size:16px; line-height:1.55;
  -webkit-text-size-adjust:100%}
.wrap{max-width:1120px; margin:0 auto;
  padding-left:max(16px,env(safe-area-inset-left,0px)); padding-right:max(16px,env(safe-area-inset-right,0px));
  padding-block:clamp(28px,5vw,56px)}
h1{font-family:"Inter",system-ui,sans-serif; font-weight:650; letter-spacing:-.02em;
  font-size:clamp(1.65rem,4.4vw,2.5rem); line-height:1.12; margin:0 0 .5rem; text-wrap:balance}
.sub{color:var(--ink-2); max-width:68ch; margin:0 0 1.5rem; font-size:1.02rem}
.eyebrow{font-family:"Inter",system-ui,sans-serif; font-size:.7rem; font-weight:620;
  letter-spacing:.11em; text-transform:uppercase; color:var(--accent); margin:0 0 .6rem}
.totals{display:flex; flex-wrap:wrap; gap:0; border:1px solid var(--rule); border-radius:10px;
  background:var(--panel); overflow:hidden; margin:0 0 1.25rem}
.totals div{flex:1 1 7.5rem; min-width:0; padding:.7rem .85rem; border-right:1px solid var(--rule-2)}
.totals div:last-child{border-right:0}
.totals dt{font-family:"Inter",system-ui,sans-serif; font-size:.64rem; letter-spacing:.09em;
  text-transform:uppercase; color:var(--ink-3); margin:0 0 .15rem}
.totals dd{margin:0; font-family:"Inter",system-ui,sans-serif; font-weight:640;
  font-size:1.18rem; font-variant-numeric:tabular-nums; letter-spacing:-.01em}
.note{border-left:3px solid var(--warn); background:var(--warn-soft); color:var(--ink);
  padding:.8rem 1rem; border-radius:0 8px 8px 0; margin:0 0 1.5rem; font-size:.93rem}
.note b{font-family:"Inter",system-ui,sans-serif}
.bar{display:flex; flex-wrap:wrap; gap:.5rem .55rem; align-items:center; margin:0 0 .35rem}
.bar .lbl{font-family:"Inter",system-ui,sans-serif; font-size:.7rem; font-weight:620;
  letter-spacing:.09em; text-transform:uppercase; color:var(--ink-3); margin-right:.1rem}
button.chip{font:inherit; font-family:"Inter",system-ui,sans-serif; font-size:.82rem; font-weight:530;
  color:var(--ink-2); background:var(--panel); border:1px solid var(--rule); border-radius:999px;
  padding:.36rem .8rem; cursor:pointer; min-height:34px}
button.chip:hover{border-color:var(--accent); color:var(--ink)}
button.chip[aria-pressed="true"]{background:var(--accent); border-color:var(--accent); color:var(--panel);
  font-weight:600}
/* The pressed chip inverts to the accent, so its label needs the panel colour of the OTHER theme.
   These two rules were briefly written as one selector list wrapping an @media, which is not valid CSS
   and silently dropped both. */
:root[data-theme="dark"] button.chip[aria-pressed="true"]{color:#10231e}
@media (prefers-color-scheme:dark){
  :root:not([data-theme="light"]) button.chip[aria-pressed="true"]{color:#10231e}}
.why{font-size:.88rem; color:var(--ink-3); margin:0 0 1.3rem; max-width:72ch}
.group{margin:1.6rem 0 .5rem; font-family:"Inter",system-ui,sans-serif; font-size:.73rem;
  font-weight:620; letter-spacing:.09em; text-transform:uppercase; color:var(--ink-3);
  border-top:1px solid var(--rule); padding-top:.7rem}
.card{background:var(--panel); border:1px solid var(--rule); border-radius:12px;
  padding:1rem 1.1rem; margin:0 0 .8rem}
.card.unranked{background:var(--panel-2)}
.chead{display:flex; flex-wrap:wrap; gap:.4rem .7rem; align-items:baseline; margin-bottom:.4rem}
.stage{font-family:"Inter",system-ui,sans-serif; font-size:.68rem; font-weight:620; letter-spacing:.07em;
  text-transform:uppercase; padding:.2rem .5rem; border-radius:4px;
  background:var(--accent-soft); color:var(--accent)}
.s-blocked .stage,.s-needs-brief .stage{background:var(--bad-soft); color:var(--bad)}
.s-planned .stage{background:var(--panel-2); color:var(--ink-2)}
.venue{font-size:.86rem; color:var(--ink-3); margin-left:auto}
.card h3{font-family:"Inter",system-ui,sans-serif; font-size:1.07rem; font-weight:620;
  letter-spacing:-.012em; line-height:1.3; margin:.1rem 0 .35rem; text-wrap:balance}
.thesis{margin:0 0 .7rem; color:var(--ink-2); font-size:.97rem; max-width:76ch}
.rank{display:flex; flex-wrap:wrap; gap:.45rem .5rem; align-items:center; margin:0 0 .6rem}
.score{font-family:"Inter",system-ui,sans-serif; font-variant-numeric:tabular-nums; font-weight:650;
  font-size:1.02rem; padding:.2rem .5rem; border-radius:5px; background:var(--accent-soft);
  color:var(--accent)}
.score.none{background:var(--panel-2); color:var(--ink-3); font-weight:560; font-size:.84rem}
.cover,.dt{font-family:"Inter",system-ui,sans-serif; font-size:.78rem; color:var(--ink-3);
  font-variant-numeric:tabular-nums}
.flag{font-family:"Inter",system-ui,sans-serif; font-size:.73rem; font-weight:600; padding:.18rem .45rem;
  border-radius:4px; background:var(--warn-soft); color:var(--warn)}
.metrics{display:flex; flex-wrap:wrap; gap:.1rem 1.3rem; margin:0 0 .6rem; padding:0}
.metrics div{display:flex; gap:.35rem; align-items:baseline}
.metrics dt{font-family:"Inter",system-ui,sans-serif; font-size:.68rem; letter-spacing:.07em;
  text-transform:uppercase; color:var(--ink-3)}
.metrics dd{margin:0; font-family:"Inter",system-ui,sans-serif; font-weight:600; font-size:.9rem;
  font-variant-numeric:tabular-nums}
.bchip{font-family:var(--mono); font-size:.73rem; background:var(--panel-2); color:var(--ink-2);
  border:1px solid var(--rule-2); border-radius:4px; padding:.1rem .35rem; margin:0 .25rem .25rem 0;
  display:inline-block}
.bchip i{font-style:normal; color:var(--accent); font-weight:600}
.bchip.noscore i{color:var(--ink-3)}
.read{display:inline-block; font-family:"Inter",system-ui,sans-serif; font-weight:600; font-size:.88rem;
  color:var(--accent); text-decoration:none; border-bottom:1px solid currentColor; padding-bottom:1px}
.read:hover{color:var(--ink)}
.tabs{display:flex; gap:.3rem; border-bottom:1px solid var(--rule); margin:2.2rem 0 1.1rem}
button.tab{font:inherit; font-family:"Inter",system-ui,sans-serif; font-size:.92rem; font-weight:560;
  background:none; border:0; border-bottom:2px solid transparent; color:var(--ink-3);
  padding:.5rem .7rem; cursor:pointer; min-height:40px}
button.tab[aria-selected="true"]{color:var(--ink); border-bottom-color:var(--accent); font-weight:640}
.tscroll{overflow-x:auto; border:1px solid var(--rule); border-radius:10px; background:var(--panel)}
table{border-collapse:collapse; width:100%; font-size:.88rem}
th,td{text-align:left; padding:.5rem .7rem; border-bottom:1px solid var(--rule-2); vertical-align:top}
th{font-family:"Inter",system-ui,sans-serif; font-size:.68rem; letter-spacing:.07em; text-transform:uppercase;
  color:var(--ink-3); font-weight:620; white-space:nowrap; position:sticky; top:0; background:var(--panel)}
td.num{font-family:"Inter",system-ui,sans-serif; font-variant-numeric:tabular-nums; white-space:nowrap}
td.claim{min-width:22rem; color:var(--ink-2)}
td code{font-family:var(--mono); font-size:.78rem; color:var(--ink-3)}
tr:last-child td{border-bottom:0}
.empty{color:var(--ink-3); font-style:italic}
footer{margin-top:2.6rem; padding-top:1rem; border-top:1px solid var(--rule); color:var(--ink-3);
  font-size:.84rem}
footer code{font-family:var(--mono)}
@media (max-width:560px){
  .venue{margin-left:0; flex-basis:100%}
  .totals div{flex-basis:50%}
}
"""

JS = r"""
(function(){
  var D = window.__PAPERS__;
  var sortKey = 'stage';
  var tab = 'papers';

  // Date AND time to the minute. Every measurement in this corpus was produced on one day -- the
  // orchestrator re-runs briefs continuously -- so a date-only label makes "newest evidence" look like
  // an arbitrary order when it is in fact a strict one.
  function fmtDate(s){
    if(!s) return '--';
    s = String(s);
    return s.slice(0,10) + ' ' + s.slice(11,16);
  }
  function esc(s){
    return String(s==null?'':s).replace(/[&<>"]/g, function(c){
      return {'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]; });
  }

  // Papers with no score, or no date, are held out of the ranking rather than ranked as zero.
  // Sorting them as 0 or as the epoch would put an unreviewed paper exactly where a rejected one sits.
  function partition(rows, key){
    var field = key === 'score' ? 'score' : (key === 'evidence' ? 'evidence_at' : 'built_at');
    if(key === 'stage') return {ranked: rows.slice(), held: [], label: null};
    var ranked = [], held = [];
    rows.forEach(function(r){ (r[field]==null ? held : ranked).push(r); });
    ranked.sort(function(a,b){
      if(key === 'score'){
        if(b.score !== a.score) return b.score - a.score;
        // A tie on the mean goes to the paper whose score covers more of its evidence.
        if(b.n_scored !== a.n_scored) return b.n_scored - a.n_scored;
        return a.slug < b.slug ? -1 : 1;
      }
      var x = a[field], y = b[field];
      if(x === y) return a.slug < b.slug ? -1 : 1;
      return x < y ? 1 : -1;
    });
    var label = key === 'score'
      ? 'Not ranked: no contributing brief has a reviewer score yet'
      : 'Not ranked: no dated measurement behind it yet';
    return {ranked: ranked, held: held, label: held.length ? label : null};
  }

  function scoreBits(r){
    var out = [];
    if(r.score == null){
      out.push('<span class="score none">unreviewed</span>');
      if(r.score_absent_reason)
        out.push('<span class="cover">'+esc(r.score_absent_reason.replace(/_/g,' '))+'</span>');
    } else {
      out.push('<span class="score">'+r.score.toFixed(1)+'<span style="font-weight:500;font-size:.72em"> /10</span></span>');
      out.push('<span class="cover">mean over '+r.n_scored+' of '+r.n_briefs+' briefs'
               + (r.score_min!=null && r.score_max!=null && r.score_min!==r.score_max
                  ? ' &middot; range '+r.score_min.toFixed(1)+'&ndash;'+r.score_max.toFixed(1) : '')
               + '</span>');
      if(r.max_reviewer_spread != null && r.max_reviewer_spread >= D.spread_warn)
        out.push('<span class="flag" title="Two reviewers scored one of these briefs '
                 + r.max_reviewer_spread + ' rubric points apart, so this mean averages two '
                 + 'incompatible readings.">reviewers split by '+r.max_reviewer_spread+'</span>');
    }
    if(r.n_unscored && r.score != null)
      out.push('<span class="cover">'+r.n_unscored+' unreviewed</span>');
    return out.join('');
  }

  function dateBits(r){
    var out = ['<span class="dt">evidence '+fmtDate(r.evidence_at)
               + (r.evidence_at_is_lower_bound ? ' (at least; '+r.n_undated+' undated)' : '')+'</span>'];
    if(r.built_at) out.push('<span class="dt">built '+fmtDate(r.built_at)
                            + (r.git_commit ? ' @'+esc(r.git_commit) : '')+'</span>');
    return out.join('');
  }

  function card(r, held){
    var h = ['<article class="card s-'+esc(r.stage)+(held?' unranked':'')+'">'];
    h.push('<div class="chead"><span class="stage">'+esc(D.stage_label[r.stage]||r.stage)+'</span>'
           + '<span class="venue">'+esc(r.venue)+'</span></div>');
    h.push('<h3>'+esc(r.title)+'</h3>');
    if(r.thesis) h.push('<p class="thesis">'+esc(r.thesis)+'</p>');
    h.push('<div class="rank">'+scoreBits(r)+dateBits(r)+'</div>');
    if(r.built){
      h.push('<dl class="metrics">'
        + '<div><dt>gate</dt><dd>'+r.n_checks_passed+'/'+r.n_checks+'</dd></div>'
        + '<div><dt>words</dt><dd>'+Number(r.n_words).toLocaleString()+'</dd></div>'
        + '<div><dt>facts</dt><dd>'+r.n_facts+'</dd></div>'
        + '<div><dt>refs</dt><dd>'+r.n_refs+'</dd></div>'
        + '<div><dt>figures</dt><dd>'+r.n_figures+'</dd></div></dl>');
    } else if(r.blocked_on){
      h.push('<p class="thesis"><b>Blocked on:</b> '+esc([].concat(r.blocked_on).join(', '))+'</p>');
    }
    if(r.briefs.length){
      var chips = r.briefs.map(function(s){
        var be = D.brief_score[s] || {};
        var sc = be.score == null ? '--' : be.score.toFixed(1);
        return '<code class="bchip'+(be.score==null?' noscore':'')+'">'+esc(s)+' <i>'+sc+'</i></code>';
      }).join('');
      h.push('<p style="margin:.1rem 0 .6rem">'+chips+'</p>');
    }
    if(r.built) h.push('<a class="read" href="'+esc(r.slug)+'/index.html">Read the manuscript &rarr;</a>');
    h.push('</article>');
    return h.join('');
  }

  function renderPapers(){
    var p = partition(D.papers, sortKey);
    var out = [];
    if(sortKey === 'stage'){
      var last = null;
      p.ranked.forEach(function(r){
        if(r.stage !== last){ out.push('<p class="group">'+esc(D.stage_label[r.stage]||r.stage)+'</p>'); last = r.stage; }
        out.push(card(r, false));
      });
    } else {
      p.ranked.forEach(function(r){ out.push(card(r, false)); });
      if(p.label){
        out.push('<p class="group">'+esc(p.label)+'</p>');
        p.held.forEach(function(r){ out.push(card(r, true)); });
      }
    }
    document.getElementById('papers').innerHTML = out.join('');
  }

  function renderFindings(){
    var rows = D.findings.slice();
    var field = sortKey === 'score' ? 'score' : (sortKey === 'stage' ? null : 'run_at');
    if(field){
      var ranked = [], held = [];
      rows.forEach(function(r){ (r[field]==null ? held : ranked).push(r); });
      ranked.sort(function(a,b){
        if(field === 'score') return b.score - a.score || (a.brief<b.brief?-1:1) || a.idx-b.idx;
        return a[field] === b[field] ? (a.brief<b.brief?-1:1) : (a[field] < b[field] ? 1 : -1);
      });
      rows = ranked.concat(held);
    }
    var h = ['<div class="tscroll"><table><thead><tr>'
      + '<th>Finding</th><th>Value</th><th>95% CI</th><th>n</th>'
      + '<th>Brief</th><th>Score</th><th>Measured</th><th>Token</th></tr></thead><tbody>'];
    rows.forEach(function(r){
      var v = r.value == null ? '--'
        : (Math.abs(r.value) >= 1000 ? Number(r.value).toLocaleString()
           : Number(r.value).toPrecision(4).replace(/\.?0+$/,''));
      h.push('<tr><td class="claim">'+esc(r.claim)+'</td>'
        + '<td class="num">'+esc(v)+(r.unit?' <span style="color:var(--ink-3)">'+esc(r.unit)+'</span>':'')+'</td>'
        + '<td class="num">'+(r.ci?esc(r.ci):'<span class="empty">none</span>')+'</td>'
        + '<td class="num">'+(r.n==null?'--':Number(r.n).toLocaleString())+'</td>'
        + '<td><code>'+esc(r.brief)+'</code></td>'
        + '<td class="num">'+(r.score==null?'<span class="empty">unreviewed</span>'
            :r.score.toFixed(1)+(r.spread!=null&&r.spread>=D.spread_warn?' <span class="flag">split '+r.spread+'</span>':''))+'</td>'
        + '<td class="num">'+fmtDate(r.run_at)+'</td>'
        + '<td><code>'+esc(r.token)+'</code></td></tr>');
    });
    h.push('</tbody></table></div>');
    document.getElementById('findings').innerHTML = h.join('');
  }

  function render(){
    document.getElementById('papers').hidden = tab !== 'papers';
    document.getElementById('findings').hidden = tab !== 'findings';
    Array.prototype.forEach.call(document.querySelectorAll('button.tab'), function(b){
      b.setAttribute('aria-selected', String(b.dataset.tab === tab)); });
    Array.prototype.forEach.call(document.querySelectorAll('button.chip'), function(b){
      b.setAttribute('aria-pressed', String(b.dataset.sort === sortKey)); });
    var w = document.getElementById('why');
    w.textContent = D.why[sortKey] || '';
    if(tab === 'papers') renderPapers(); else renderFindings();
  }

  document.addEventListener('click', function(e){
    var b = e.target.closest ? e.target.closest('button') : null;
    if(!b) return;
    if(b.dataset.sort){ sortKey = b.dataset.sort; render(); }
    if(b.dataset.tab){ tab = b.dataset.tab; render(); }
  });
  render();
})();
"""


def render_index(data: dict | None = None, *, papers_dir: Path | None = None,
                 briefs_dir: Path | None = None) -> str:
    d = data or collect(papers_dir, briefs_dir)
    t = d["totals"]

    # The per-brief scores the cards print on their chips, flattened once rather than per card.
    # `collect` provides these; a caller passing hand-built data still gets a usable page.
    brief_score = d.get("brief_score") or {}

    why = {
        "stage": "Grouped by how far each paper actually is, which is the default because it is the only "
                 "ordering that does not imply a judgement the evidence has not made.",
        "score": "Highest mean reviewer score first. The score is the mean over this paper's contributing "
                 "briefs of their two adversarial reviewers' rubric totals (five dimensions, 0-2 each). "
                 "It scores the briefs, not the manuscript, and no reviewer has read any manuscript. "
                 "Ties break toward the paper whose score covers more of its own evidence.",
        "evidence": "Most recently measured first, from each contributing brief's own capsule.run_at. "
                    "This is when the numbers in the paper were last produced from live data, which is "
                    "the closest thing here to a date and is not a publication date.",
        "built": "Most recently rebuilt first. A manuscript is rebuilt whenever a brief behind it is "
                 "re-run, so this tracks the prose and the gate rather than the science.",
    }
    payload = {"papers": d["papers"], "findings": d["findings"], "stage_label": STAGE_LABEL,
               "spread_warn": d["spread_warn"], "brief_score": brief_score, "why": why}

    def tot(label, value):
        return f"<div><dt>{_esc(label)}</dt><dd>{_esc(value)}</dd></div>"

    mean = f"{t['mean_score']:.1f}" if t["mean_score"] is not None else "n/a"
    totals_html = "".join([
        tot("papers", t["n_papers"]),
        tot("drafted", t["n_built"]),
        tot("briefs", t["n_briefs"]),
        tot("findings", t["n_findings"]),
        tot("words", f"{t['n_words']:,}"),
        tot("facts", t["n_facts"]),
        tot("references", t["n_refs"]),
        tot("mean score", mean),
    ])

    spread_line = ""
    if t["widest_spread"] is not None and t["widest_spread"] >= SPREAD_WARN:
        spread_line = (f" The two reviewers of one brief in this corpus differed by "
                       f"<b>{t['widest_spread']} of 10</b>, so read any mean as a summary of two "
                       f"independent readings rather than as a measurement.")

    return f"""<title>Papers from the brief pipeline</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=Source+Serif+4:opsz,wght@8..60,400;8..60,600&display=swap">
<style>{CSS}</style>
<div class="wrap">
  <p class="eyebrow">Autonomous research &middot; Latin America</p>
  <h1>Papers composed from verified briefs</h1>
  <p class="sub">Each paper is built from accepted research briefs by <code>lib/paper</code>. No number is
  typed into a manuscript: the prose carries tokens that resolve from each brief's live
  <code>result.json</code> at build time, and a brief that has failed its own verifier or replication
  cannot contribute a fact at all. Sort below by reviewer score or by when the evidence was measured.</p>

  <dl class="totals">{totals_html}</dl>

  <p class="note"><b>Not submitted anywhere.</b> These are drafts that pass an internal gate. They are
  authored as LATAM BIO, no outside reader has reviewed them, and the venues are candidates rather than decisions.
  Neither date below is a publication date &mdash; what exists is when the evidence was measured and when
  the manuscript was last rebuilt. The scores come from two adversarial reviewers who read the
  <em>briefs</em>.{spread_line}</p>

  <div class="bar">
    <span class="lbl">Sort</span>
    <button class="chip" data-sort="stage" aria-pressed="true">Stage</button>
    <button class="chip" data-sort="score" aria-pressed="false">Best scoring</button>
    <button class="chip" data-sort="evidence" aria-pressed="false">Newest evidence</button>
    <button class="chip" data-sort="built" aria-pressed="false">Newest build</button>
  </div>
  <p class="why" id="why"></p>

  <div class="tabs" role="tablist">
    <button class="tab" data-tab="papers" role="tab" aria-selected="true">Papers</button>
    <button class="tab" data-tab="findings" role="tab" aria-selected="false">All findings</button>
  </div>

  <div id="papers"></div>
  <div id="findings" hidden></div>

  <footer>
    Generated from <code>papers/*/paper.json</code>, <code>papers/*/build/</code> and the briefs' own
    <code>review.json</code> and <code>result.json</code> by <code>paper.cli index</code>, so every figure
    here is read rather than written. Newest measurement behind any paper:
    <code>{_esc((t['newest_evidence'] or 'none')[:19])}</code>.
  </footer>
</div>
<script>window.__PAPERS__ = {json.dumps(payload, ensure_ascii=False)};</script>
<script>{JS}</script>
"""
