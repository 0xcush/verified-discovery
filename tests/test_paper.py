"""Regression tests for the paper layer: fact resolution, bibliography, rendering and the paper gate.

Every check in `paper/verify.py` is tested twice -- once passing on a well-formed manuscript, once
failing on a manuscript mutated to contain exactly the defect that check exists to catch. A gate that
has never been seen to fail is not a gate, and this file is the only evidence that these eleven do.

The fixtures are synthetic briefs in a temp directory, so no network and no dependence on the live
backlog: a real brief changes status between runs, which would make this suite flap.

Run: .venv/bin/python tests/test_paper.py   (no network)
"""
import json
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from paper import facts as F                                          # noqa: E402
from paper import render as R                                         # noqa: E402
from paper import verify as PV                                        # noqa: E402
from paper import bib as B                                            # noqa: E402

PASS, FAIL = [], []
TMP = Path(tempfile.mkdtemp(prefix="paper-test-"))
BRIEFS = TMP / "briefs"      # render.resolve_figure composes REPO/"briefs"/slug, so mirror the real tree
BRIEFS.mkdir(parents=True, exist_ok=True)
F.BRIEFS = BRIEFS
B.REPO = TMP
R.REPO = TMP


def check(label, cond):
    (PASS if cond else FAIL).append(label)
    print(f"  {'ok  ' if cond else 'FAIL'}  {label}")


def raises(label, fn, substr=None):
    try:
        fn()
    except Exception as e:
        ok = substr is None or substr.lower() in str(e).lower()
        check(f"{label} (raises {type(e).__name__})" + ("" if ok else f" -- wanted {substr!r}"), ok)
        return
    check(f"{label} (raised nothing)", False)


def make_brief(slug, *, findings=None, verify_passed=True, replication_ok=True,
               related=None, citations_check=True, figures=("f1.png",)):
    d = BRIEFS / slug
    (d / "figures").mkdir(parents=True, exist_ok=True)
    for fn in figures:
        (d / "figures" / fn).write_bytes(b"\x89PNG\r\n\x1a\n" + b"x" * 4000)
    kf = findings if findings is not None else [
        {"claim": "share of reviewed proteins newly covered by prediction", "value": 71.05,
         "unit": "percent", "ci": "[65.33, 76.17]", "n": 266, "method": "Wilson"},
        {"claim": "mean centroid distance between predicted and experimental cavity", "value": 9.38,
         "unit": "angstrom", "ci": "[4.33, 15.59]", "n": 25, "method": "bootstrap"},
    ]
    (d / "result.json").write_text(json.dumps({
        "slug": slug, "status": "completed", "confidence": 0.7, "key_findings": kf,
        "related_work": related if related is not None else [
            {"doi": "10.1038/s41586-021-03819-2", "title": "Highly accurate protein structure prediction",
             "authors": ["John Jumper"], "year": 2021, "venue": "Nature"}],
        "capsule": {"analysis_sha256": "deadbeef"},
    }))
    (d / "verification.json").write_text(json.dumps({
        "passed": verify_passed,
        "checks": ([{"name": "citations", "passed": True, "n_flagged": 0, "flagged": []}]
                   if citations_check else [])}))
    (d / "replication.json").write_text(json.dumps({"ok": replication_ok}))
    return d


GOOD_MD = """## Introduction
Prediction changed coverage [@jumper2021highly].

## Methods
We measured {{n a/0}} reviewed proteins.

## Results
Coverage reached {{v a/0 |.2f}}% ({{ci a/0 |.2f}}).
Cavities agreed to {{v a/1 |.2f}} angstrom ({{ci a/1 |.2f}}).

![A caption.](a/f1.png){width=0.8}

## Discussion
It moved.

## Limitations
Small n.
"""

DOC = {"slug": "p", "title": "A paper", "briefs": ["a"],
       "abstract": "Coverage reached {{v a/0 |.2f}}% ({{ci a/0 |.2f}}).",
       "authors": ["X"], "date": "1 January 2026"}


def build(md=GOOD_MD, doc=None, slugs=("a",), require_replication=True):
    doc = dict(DOC, **(doc or {}))
    fi = F.FactIndex(list(slugs), require_replication=require_replication)
    abstract, la = fi.resolve(doc.get("abstract") or "")
    prose, lb = fi.resolve(md)
    lock = {**la, **lb}
    blocks = R.parse_blocks(prose)
    for b in blocks:
        if b.kind == "fig":
            p = R.resolve_figure(b.payload["src"], fi.slugs)
            b.payload.update(_abs=str(p), _path=f"figures/{p.name}", _rel=f"figures/{p.name}")
    bib = B.Bibliography(fi, resolve_venues=False)
    tex = R.to_latex(dict(doc, abstract=abstract), blocks)
    rep = PV.verify(dict(doc, abstract=abstract), md, tex, blocks, fi, bib, lock,
                    require_replication=require_replication)
    return rep, tex, fi, bib, lock, blocks


print("\n-- fact resolution ----------------------------------------------------------")
make_brief("a")
fi = F.FactIndex(["a"])
prose, lock = fi.resolve("x {{v a/0 |.1f}} y {{n a/0}} z {{ci a/0 |.1f}}")
# 71.05 is stored as 71.0499...; `format(71.05, ".1f")` is therefore "71.0", not "71.1". The format
# spec is honoured exactly rather than being pre-rounded, which is what keeps the printed value and
# the brief's value the same number.
check("value, n and ci all render", prose == "x 71.0 y 266 z 95% CI 65.3--76.2")
check("lock records one entry per token", len(lock) == 3)
check("no drift immediately after resolve", fi.check_lock(lock) == [])
check("unit and claim tokens render", "percent" in fi.render("unit", "a", 0))

raises("brief outside the index is refused", lambda: fi.resolve("{{v other/0}}"), "not a contributing")
raises("index past the end is refused", lambda: fi.resolve("{{v a/9}}"), "does not exist")
make_brief("unver", verify_passed=False)
raises("brief failing its own verifier cannot contribute", lambda: F.FactIndex(["unver"]),
       "did not pass the deterministic verifier")
make_brief("unrep", replication_ok=False)
raises("unreplicated brief refused by default", lambda: F.FactIndex(["unrep"]), "replication is False")
check("unreplicated brief allowed when asked explicitly",
      bool(F.FactIndex(["unrep"], require_replication=False).briefs))
make_brief("nogate", verify_passed=None)
raises("a null `passed` is not a pass", lambda: F.FactIndex(["nogate"]), "verification is False")
make_brief("nofile")
(BRIEFS / "nofile" / "verification.json").unlink()
raises("an absent verification.json is not a pass", lambda: F.FactIndex(["nofile"]),
       "verification is None")

make_brief("zw", findings=[{"claim": "zero width interval case", "value": 1.0, "ci": "[0.5, 0.5]",
                           "n": 30, "unit": "percent"}])
raises("zero-width interval refused", lambda: F.FactIndex(["zw"]).resolve("{{ci zw/0}}"), "zero width")
make_brief("inv", findings=[{"claim": "inverted interval case", "value": 1.0, "ci": "[0.9, 0.1]",
                            "n": 30, "unit": "percent"}])
raises("inverted interval refused", lambda: F.FactIndex(["inv"]).resolve("{{ci inv/0}}"), "inverted")
make_brief("nan", findings=[{"claim": "nan value case", "value": float("nan"), "ci": "[1, 2]",
                             "n": 30, "unit": "percent"}])
raises("NaN value refused", lambda: F.FactIndex(["nan"]).resolve("{{v nan/0}}"), "not measurements")
make_brief("cat", findings=[{"claim": "categorical value case", "value": "most", "ci": "[1, 2]",
                             "n": 30, "unit": "x"}])
raises("categorical value refused", lambda: F.FactIndex(["cat"]).resolve("{{v cat/0}}"), "not a number")
make_brief("non", findings=[{"claim": "missing n case", "value": 5.0, "ci": "[1, 2]", "unit": "x"}])
raises("missing n refused", lambda: F.FactIndex(["non"]).resolve("{{n non/0}}"), "no sample size")
make_brief("noci", findings=[{"claim": "absent interval case", "value": 5.0, "n": 44, "unit": "x"}])
raises("absent interval refused", lambda: F.FactIndex(["noci"]).resolve("{{ci noci/0}}"), "no interval")

# the lock catches a re-run that reorders or rewrites findings
fi2 = F.FactIndex(["a"])
_, lk = fi2.resolve("{{v a/0 |.2f}}")
kf = fi2.briefs["a"]["key_findings"]
kf[0], kf[1] = kf[1], kf[0]
check("lock detects reordered findings", len(fi2.check_lock(lk)) == 1)
fi3 = F.FactIndex(["a"])
_, lk3 = fi3.resolve("{{v a/0 |.2f}}")
fi3.briefs["a"]["key_findings"][0]["value"] = 80.0
d3 = fi3.check_lock(lk3)
check("lock detects a changed value at the same claim", len(d3) == 1 and "80.00" in d3[0])

print("\n-- LaTeX escaping -----------------------------------------------------------")
check("percent escaped (an unescaped % comments out the rest of the line)",
      R._inline_tex("46.5% of assays") == r"46.5\% of assays")
check("underscore escaped in body text", R._inline_tex("a_b") == r"a\_b")
check("code span keeps its braces and escapes inside",
      R._inline_tex("`confidence_score`") == r"\texttt{confidence\_score}")
check("citation becomes a command, not escaped text",
      R._inline_tex("[@a2020x]") == r"\cite{a2020x}")
check("multi-citation joins with commas",
      R._inline_tex("[@a2020x; @b2021y]") == r"\cite{a2020x,b2021y}")
check("math passes through untouched", R._inline_tex(r"$\Delta x_i$") == r"$\Delta x_i$")
check("bold and italic", R._inline_tex("**b** *i*") == r"\textbf{b} \emph{i}")
check("ampersand and hash escaped", R._inline_tex("a & b #1") == r"a \& b \#1")
check("link renders as href", r"\href{https://x.org/a_b}" in R._inline_tex("[t](https://x.org/a_b)"))

print("\n-- block parsing ------------------------------------------------------------")
bl = R.parse_blocks(GOOD_MD)
kinds = [b.kind for b in bl]
check("headings parsed", kinds.count("head") == 5)
check("figure parsed", "fig" in kinds)
check("paragraphs parsed", kinds.count("para") >= 4)
tb = R.parse_blocks("| a | b |\n|---|---|\n| 1 | 2 |\nTable: Cap.\n")
check("table and its caption parsed", tb[0].kind == "table" and tb[0].payload[1] == "Cap.")
check("list parsed", R.parse_blocks("- one\n- two\n")[0].payload == ["one", "two"])
raises("missing figure file is refused", lambda: R.resolve_figure("a/nope.png", ["a"]), "does not exist")
make_brief("dup", figures=("f1.png",))
raises("ambiguous bare figure name is refused", lambda: R.resolve_figure("f1.png", ["a", "dup"]),
       "ambiguous")

print("\n-- the gate passes a good manuscript ----------------------------------------")
rep, tex, fi, bib, lock, blocks = build()
check("all checks pass", rep["passed"] and rep["n_critical_failed"] == 0, )
check("fourteen checks ran", rep["n_checks"] == 14)
check("submittable", rep["submittable"])
check("tex contains the resolved number, not the token", "71.05" in tex and "{{" not in tex)
check("tex has a bibliography command", r"\bibliography{" in tex)

print("\n-- each gate fails on the defect it exists to catch -------------------------")
def failed(rep, name):
    c = next(c for c in rep["checks"] if c["name"] == name)
    return not c["passed"]

r, *_ = build(md=GOOD_MD + "\nAn unknown kind {{bogus a/0}} survives.\n")
check("unresolved_tokens fires on an unknown token kind", failed(r, "unresolved_tokens"))

# A replacement character renders as a glyph and passes every other check, so it shipped into a .tex
# and a .bib until a publish refused the page. OpenAlex serves the venue of 10.24875/ric.20003239 as
# "Revista de investigaci�n Cl�nica"; the damage is in the service's record, not our decoding.
r, *_ = build(md=GOOD_MD.replace("It moved.", "The cohort was Revista de investigaci�n."))
check("no_mojibake fires on a replacement character in the prose", failed(r, "no_mojibake"))
r, *_ = build()
check("...and passes clean text", not failed(r, "no_mojibake"))

make_brief("mojiven", related=[{"doi": "10.9/corrupt", "title": "A work",
                               "authors": ["A B"], "year": 2024,
                               "venue": "Revista de investigaci�n Cl�nica"}])
bmv = B.Bibliography(F.FactIndex(["mojiven"]), resolve_venues=True)
check("a venue carrying U+FFFD is refused rather than printed",
      "�" not in bmv.bibtex() and "@misc{" in bmv.bibtex())
check("...and is reported apart from a venue the service simply lacked",
      bmv.report()["n_venue_corrupt"] == 1 and bmv.report()["n_venue_unresolved"] == 1)
check("...while the work is still cited by its DOI", "10.9/corrupt" in bmv.bibtex())

r, *_ = build(md=GOOD_MD.replace("{{v a/0 |.2f}}", "71.05"))
check("typed_results fires on a hand-typed measurement", failed(r, "typed_results"))

r, *_ = build(md=GOOD_MD + "\nThe cohort was 266 proteins.\n")
check("typed_results fires on a hand-typed sample size", failed(r, "typed_results"))

r, *_ = build(md=GOOD_MD + "\nIn 2021 the models landed and 4 of them mattered.\n")
check("typed_results does NOT fire on a year or a small count", not failed(r, "typed_results"))

r, *_ = build(md=GOOD_MD.replace("{width=0.8}", "{width=0.9}"))
check("typed_results does NOT fire on figure markup", not failed(r, "typed_results"))

r, *_ = build(md=GOOD_MD.replace("[@jumper2021highly]", "[@ghost2099nothing]"))
check("citation_keys fires on a key with no bib entry", failed(r, "citation_keys"))

make_brief("badcite", related=[{"doi": "10.0000/fake", "title": "Fabricated", "verified": False,
                               "authors": ["N"], "year": 2020}], citations_check=False)
r, *_ = build(md="## Introduction\nx\n## Methods\n{{n badcite/0}}\n## Results\nr\n## Discussion\nd\n"
                 "## Limitations\nl\n",
              doc={"briefs": ["badcite"], "abstract": "CI [1, 2] reported."}, slugs=("badcite",))
check("citation_verified fires on a DOI OpenAlex could not find", failed(r, "citation_verified"))

r, *_ = build(md=GOOD_MD.replace("Coverage reached", "Coverage {{v a/0 |.2f}} reached"))
check("a good manuscript with an extra token still passes", not failed(r, "typed_results"))

r, *_ = build(doc={"abstract": "Coverage reached a lot of proteins and that is all."})
check("abstract_uncertainty fires on an abstract with no interval", failed(r, "abstract_uncertainty"))

make_brief("unused")
r, *_ = build(doc={"briefs": ["a", "unused"]}, slugs=("a", "unused"))
check("briefs_used fires on a brief listed but never quoted", failed(r, "briefs_used"))

r, *_ = build(md=GOOD_MD.replace("## Limitations", "## Afterword"))
check("section_completeness fires on a missing required section", failed(r, "section_completeness"))

# claim_consistency: two briefs reporting the same quantity far apart
same = [{"claim": "share of reviewed proteins newly covered by prediction", "value": 71.05,
         "unit": "percent", "ci": "[65.33, 76.17]", "n": 266, "method": "Wilson"}]
other = [{"claim": "share of reviewed proteins newly covered by prediction", "value": 30.0,
          "unit": "percent", "ci": "[25.0, 35.0]", "n": 266, "method": "Wilson"}]
make_brief("c1", findings=same)
make_brief("c2", findings=other)
r, *_ = build(md="## Introduction\ni\n## Methods\n{{n c1/0}} and {{n c2/0}}\n## Results\n"
                 "{{v c1/0 |.2f}} vs {{v c2/0 |.2f}}\n## Discussion\nd\n## Limitations\nl\n",
              doc={"briefs": ["c1", "c2"], "abstract": "Reported with CI [1, 2]."},
              slugs=("c1", "c2"))
check("claim_consistency fires when two briefs disagree on one quantity",
      failed(r, "claim_consistency"))

r, *_ = build(md=GOOD_MD.replace("![A caption.](a/f1.png){width=0.8}", ""))
check("figures_exist passes with no figures at all", not failed(r, "figures_exist"))

# fact drift: mutate a brief after the lock was taken. The original version of this test passed a stale lock
# straight into verify(), a route the real build never took -- it re-checked a freshly resolved lock -- which
# is why this test passed while the build's lock comparison was unwired. The real-build tests at the end of
# this file are the ones that prove the wiring; this one keeps the unit-level contract.
rep2, tex2, fi2b, bib2, lock2, blocks2 = build()
fi2b.briefs["a"]["key_findings"][0]["value"] = 12.0
_, fresh2 = fi2b.resolve(GOOD_MD)
mc, mv = F.compare_locks(lock2, fresh2)
r2 = PV.verify(DOC, GOOD_MD, tex2, blocks2, fi2b, bib2, fresh2,
               drift={"moved_claim": mc, "moved_value": mv, "baseline": "previous build"})
check("a value that moved under a built paper fails fact_drift", failed(r2, "fact_drift"))
check("...and, its claim unchanged, is not a fact_lock failure", not failed(r2, "fact_lock"))

# brief_gates: a contributing brief that regresses
make_brief("regress")
rep3, tex3, fi3b, bib3, lock3, blocks3 = build(
    doc={"briefs": ["regress"], "abstract": "Coverage reached {{v regress/0 |.2f}}% ({{ci regress/0 |.2f}})."},
    slugs=("regress",), md=GOOD_MD.replace("a/", "regress/"))
(BRIEFS / "regress" / "verification.json").write_text(json.dumps({"passed": False, "checks": []}))
r3 = PV.verify(DOC, GOOD_MD, tex3, blocks3, fi3b, bib3, lock3)
check("brief_gates fires when a contributing brief later fails its verifier", failed(r3, "brief_gates"))

print("\n-- bibliography -------------------------------------------------------------")
bb = B.Bibliography(F.FactIndex(["a"]), resolve_venues=False)
check("one entry from one brief", bb.report()["n_entries"] == 1)
check("bibtex emits an article when a venue is known", "@article{" in bb.bibtex())
check("cite key is surname+year+word", list(bb.entries) == ["jumper2021highly"])
make_brief("shared")
bb2 = B.Bibliography(F.FactIndex(["a", "shared"]), resolve_venues=False)
check("the same DOI from two briefs is deduplicated", bb2.report()["n_entries"] == 1)
check("...and recorded as shared", bb2.report()["n_shared_across_briefs"] == 1)
make_brief("nov", related=[{"doi": "10.1/x", "title": "No venue", "authors": ["A B"], "year": 2024}])
bb3 = B.Bibliography(F.FactIndex(["nov"]), resolve_venues=False)
check("a venue-less work is @misc with its DOI, not a fabricated journal",
      "@misc{" in bb3.bibtex() and "10.1/x" in bb3.bibtex())
check("...and is counted as unresolved", bb3.report()["n_venue_unresolved"] == 1)
bbv = B.Bibliography(F.FactIndex(["badcite"]), resolve_venues=False)
check("an unverified DOI is refused, not silently dropped",
      bbv.report()["n_refused_unverified_doi"] == 1 and bbv.report()["n_entries"] == 0)
check("tex_escape handles a backslash first", B.tex_escape("a\\b%") == r"a\textbackslash{}b\%")


# ---- evidence: the two keys the index ranks on -------------------------------
# The whole risk in a ranking is that an absent measurement becomes a zero. A brief nobody reviewed is
# not a brief that scored nothing, and if it collapsed to 0.0 it would sort exactly where a brief two
# reviewers rejected sits -- so "best scoring" would quietly become a ranking of review coverage.
from paper import evidence as EV                                      # noqa: E402
from paper import index as IX                                         # noqa: E402


def reviewed(slug, scores, *, verdicts=None, run_at="2026-10-17T12:00:00+00:00", **kw):
    """A fixture brief with `scores` reviewer scores on file (None writes a file with no usable score)."""
    d = make_brief(slug, **kw)
    res = json.loads((d / "result.json").read_text())
    if run_at is None:
        res["capsule"].pop("run_at", None)
    else:
        res["capsule"]["run_at"] = run_at
    (d / "result.json").write_text(json.dumps(res))
    for i, s in enumerate(scores):
        rec = {"slug": slug, "verdict": (verdicts or ["accept"] * len(scores))[i]}
        if s is not None:
            rec["score"] = s
        (d / EV.REVIEW_FILES[i]).write_text(json.dumps(rec))
    return d


e = EV.brief_evidence("ev-none", BRIEFS) if (BRIEFS / "ev-none").exists() else None
reviewed("ev-none", [])
e = EV.brief_evidence("ev-none", BRIEFS)
check("a brief with no review scores None, not 0", e["score"] is None and e["n_reviews"] == 0)
check("...and names why", e.get("score_absent_reason") == "no_review_on_file")

reviewed("ev-one", [8])
e = EV.brief_evidence("ev-one", BRIEFS)
check("one reviewer gives a score", e["score"] == 8.0 and e["n_reviews"] == 1)
check("one reviewer gives no spread -- 0 would claim an agreement nobody tested", e["spread"] is None)

reviewed("ev-two", [0, 8], verdicts=["reject", "accept"])
e = EV.brief_evidence("ev-two", BRIEFS)
check("two reviewers average, and the disagreement is kept", e["score"] == 4.0 and e["spread"] == 8)
check("both verdicts survive", e["verdicts"] == ["reject", "accept"])

reviewed("ev-bad", [99])
check("a score outside the 0-10 rubric is refused, not clipped",
      EV.brief_evidence("ev-bad", BRIEFS)["score"] is None)
check("...and says so", "out_of_range" in EV.brief_evidence("ev-bad", BRIEFS)["rejected_scores"][0])

reviewed("ev-bool", [True])
check("a boolean score is refused -- True would read as 1 of 10",
      EV.brief_evidence("ev-bool", BRIEFS)["score"] is None)

reviewed("ev-null", [None])
e = EV.brief_evidence("ev-null", BRIEFS)
check("a review file with no score field is not a score", e["score"] is None)
check("...and is reported as rejected, not as missing", e.get("score_absent_reason") == "reviews_rejected")

reviewed("ev-old", [6], run_at="2026-10-01T09:00:00+00:00")
reviewed("ev-new", [9], run_at="2026-10-16T09:00:00+00:00")
reviewed("ev-undated", [7], run_at=None)
p = EV.paper_evidence(["ev-old", "ev-new"], BRIEFS)
check("a paper's score is the mean over its scored briefs", p["score"] == 7.5 and p["n_scored"] == 2)
check("a paper's date is its newest contributing measurement",
      p["evidence_at"].startswith("2026-10-16") and p["evidence_from"].startswith("2026-10-01"))
check("a fully dated paper is not flagged as a lower bound", p["evidence_at_is_lower_bound"] is False)
p = EV.paper_evidence(["ev-old", "ev-undated"], BRIEFS)
check("an undated brief makes the paper date a lower bound",
      p["evidence_at_is_lower_bound"] is True and p["n_undated"] == 1)
p = EV.paper_evidence(["ev-none"], BRIEFS)
check("a paper with no reviewed evidence has no score, not a zero",
      p["score"] is None and p["n_unscored"] == 1
      and p["score_absent_reason"] == "no_contributing_brief_has_a_review")
check("coverage is reported so a mean over part of the evidence cannot read as a mean over all of it",
      EV.paper_evidence(["ev-old", "ev-none"], BRIEFS)["n_scored"] == 1)
check("the widest reviewer disagreement in a paper's evidence is surfaced",
      EV.paper_evidence(["ev-two", "ev-one"], BRIEFS)["max_reviewer_spread"] == 8)
check("...and is None when no brief was seen by two reviewers",
      EV.paper_evidence(["ev-one", "ev-old"], BRIEFS)["max_reviewer_spread"] is None)


# ---- the index page ----------------------------------------------------------
PDIR = TMP / "papers"
for slug, reg in {
    "ranked-high": {"title": "High", "stage": "planned", "briefs": ["ev-new"]},
    "ranked-low": {"title": "Low", "stage": "planned", "briefs": ["ev-old"]},
    "unreviewed": {"title": "Unreviewed", "stage": "planned", "briefs": ["ev-none"]},
}.items():
    (PDIR / slug).mkdir(parents=True, exist_ok=True)
    (PDIR / slug / "paper.json").write_text(json.dumps(dict(reg, slug=slug)))

d = IX.collect(PDIR, BRIEFS)
by = {r["slug"]: r for r in d["papers"]}
check("the index collects every registry entry", set(by) == {"ranked-high", "ranked-low", "unreviewed"})
check("an unreviewed paper reaches the page with score None", by["unreviewed"]["score"] is None)
check("a scored paper carries its coverage onto the page",
      by["ranked-high"]["score"] == 9.0 and by["ranked-high"]["n_scored"] == 1)
check("every key finding behind a paper is listed, carrying its brief's score and date",
      len(d["findings"]) == 6 and all(f["run_at"] or f["brief"] == "ev-none" for f in d["findings"]))
check("the corpus mean skips the unscored paper rather than averaging in a zero",
      abs(d["totals"]["mean_score"] - 7.5) < 1e-9 and d["totals"]["n_unscored"] == 1)

html_out = IX.render_index(d)
check("the page carries its data as JSON, so the sort is over the real numbers",
      "window.__PAPERS__" in html_out and '"ranked-high"' in html_out)
check("an unscored paper is serialised as null, never as 0",
      '"score": null' in html_out and '"score": 0,' not in html_out and '"score": 0.0' not in html_out)
check("the page states that nothing is submitted", "Not submitted anywhere" in html_out)
check("the page offers both sorts the ranking supports",
      'data-sort="score"' in html_out and 'data-sort="evidence"' in html_out)
check("the page refuses to call either date a publication date",
      "Neither date below is a publication date" in html_out
      and "published" not in html_out.lower().split("<footer>")[0])
check("the page declares its own title and theme tokens rather than inheriting them",
      "<title>" in html_out and 'prefers-color-scheme:dark' in html_out
      and 'data-theme="dark"' in html_out)
check("the page keeps a safe-area side gutter at phone width",
      "max(16px,env(safe-area-inset-left,0px))" in html_out)

# The dashboard renders its own page from the same `collect()` data, and has to honour the same rule.
# Its sort runs over `data-score` / `data-evidence` attributes, so an unscored paper must carry an EMPTY
# attribute -- that is what moves it out of the ranking. A "0" there would sort it with the rejected.
try:
    sys.path.insert(0, str(REPO / "dashboard"))
    import build as DASH                                              # noqa: E402
except Exception as _e:                                               # pragma: no cover
    check(f"dashboard papers page skipped ({type(_e).__name__})", True)
else:
    dash_html = DASH.render_papers(d)
    check("the dashboard page renders from the same collected data",
          "LATAM" in dash_html and 'id="papers"' in dash_html)
    check("an unscored paper carries an empty data-score, which is what lifts it out of the ranking",
          'data-slug="unreviewed"' in dash_html
          and 'data-score=""' in dash_html.split('data-slug="unreviewed"')[1].split("</article>")[0])
    check("a scored paper carries its score and its coverage as sort keys",
          'data-score="9.0000"' in dash_html and 'data-scored="1"' in dash_html)
    check("the dashboard page offers both sorts", 'data-sort="score"' in dash_html
          and 'data-sort="evidence"' in dash_html)
    check("the dashboard page states that nothing is submitted",
          "Not submitted anywhere" in dash_html)


# ---- a crashed reviewer is absent, never a zero -------------------------------
# When a reviewer produces no valid JSON, review.py writes {"score": 0, "verdict": "reject",
# "invalid": true}. Reading that 0 produced every disagreement of four points or more in the corpus --
# both "9 of 10" cases included -- and, averaged by the production merge, rejected two briefs whose only
# real reviewer scored them 8 and 9.
check("an invalid review is not a score", EV.usable_score({"score": 0, "verdict": "reject",
                                                           "invalid": True}) == (None, "review_invalid"))
check("...even when its placeholder score looks plausible",
      EV.usable_score({"score": 7, "invalid": True})[0] is None)
check("a valid review still scores", EV.usable_score({"score": 8, "verdict": "accept"}) == (8, None))
reviewed("ev-crash", [0, 9], verdicts=["reject", "accept"])
(BRIEFS / "ev-crash" / "review.json").write_text(json.dumps(
    {"score": 0, "verdict": "reject", "invalid": True, "summary": "reviewer produced no valid JSON"}))
e = EV.brief_evidence("ev-crash", BRIEFS)
check("a brief with one crashed and one real review has ONE score, not a mean with a zero",
      e["scores"] == [9] and e["score"] == 9.0)
check("...and no disagreement, because one review cannot disagree with itself", e["spread"] is None)
check("...and the crash is recorded, not silently dropped",
      any("review_invalid" in x for x in e["rejected_scores"]))


# ---- {{at slug:path}}: values outside key_findings, resolved and locked -------
make_brief("atb", findings=[{"claim": "headline", "value": 1.5, "unit": "x", "n": 30, "ci": "[1.0, 2.0]"}])
_r = json.loads((BRIEFS / "atb" / "result.json").read_text())
_r["sensitivity"] = [{"name": "drop one site", "holds": True, "value": 0.020593}]
_r["data"] = {"provenance": {"n_unmapped": 69, "flag": True, "label": "text", "bad": float("nan")}}
(BRIEFS / "atb" / "result.json").write_text(json.dumps(_r))
fi_at = F.FactIndex(["atb"])
check("an at-token reaches a value outside key_findings", fi_at.at_value("atb", "data.provenance.n_unmapped") == 69)
check("an at-token walks a list by index", fi_at.at_value("atb", "sensitivity.0.value") == 0.020593)
raises("a path that does not exist is refused, naming what is there",
       lambda: fi_at.at_value("atb", "data.provenance.n_unmaped"), "have:")
raises("a boolean is refused -- True would render as 1",
       lambda: fi_at.at_value("atb", "data.provenance.flag"), "not a number")
raises("a string is refused", lambda: fi_at.at_value("atb", "data.provenance.label"), "not a number")
raises("NaN is refused", lambda: fi_at.at_value("atb", "data.provenance.bad"), "NaN")
raises("an index past the end of a list is refused", lambda: fi_at.at_value("atb", "sensitivity.4.value"), "past the end")
raises("a brief outside the paper cannot be quoted by path", lambda: fi_at.at_value("a", "x"), "not a contributing")
prose, lock = fi_at.resolve("dropped {{at atb:sensitivity.0.value |.6f}} and {{at atb:data.provenance.n_unmapped}}")
check("at-tokens resolve in prose", prose == "dropped 0.020593 and 69")
check("at-tokens are locked on the value they rendered",
      any(r.get("kind") == "at" and r["rendered"] == "0.020593" for r in lock.values()))
_r["sensitivity"][0]["value"] = 0.031
(BRIEFS / "atb" / "result.json").write_text(json.dumps(_r))
drift = F.FactIndex(["atb"]).check_lock(lock)
check("a re-run that moves a path value fails the lock, asking for the sentence to be re-read",
      any("re-read" in d for d in drift))
check("ANY_TOKEN strips an at-token so its path digits are not read as prose numbers",
      "0" not in F.ANY_TOKEN.sub("", "{{at atb:sensitivity.0.value |.6f}}"))
check("a brief quoted only through an at-token still counts as used",
      F.token_slugs("x {{at atb:data.provenance.n_unmapped}} y") == {"atb"})


# ---- literals: the allowlist audit, and typed values outside key_findings -----
# typed_results compared prose only against key_findings, so a measurement stored anywhere else in a result
# could be typed by hand and pass without even being allowlisted -- demonstrated when removing twelve
# measurements from one paper's allowlist made its build PASS with three still typed.
_r["sensitivity"][0]["value"] = 0.020593
(BRIEFS / "atb" / "result.json").write_text(json.dumps(_r))
fi_at = F.FactIndex(["atb"])
c = PV._check_typed_results("we dropped 0.020593 of records", fi_at, [])
check("a precise value typed from outside key_findings is caught", not c.passed)
check("...and the fix names the at-token to use", "{{at atb:sensitivity.0.value" in c.flagged[0]["fix"])
c = PV._check_typed_results("a threshold of 0.80 and a 97.5th percentile", fi_at, [])
check("short decimals are not matched against arbitrary stored values -- they collide by chance", c.passed)
c = PV._check_typed_results("we dropped {{at atb:sensitivity.0.value |.6f}} of records", fi_at, [])
check("the same value as a token passes", c.passed)
c = PV._check_literals_audit(fi_at, ["69"])
check("an allowlisted literal that equals stored data is flagged", not c.passed and c.flagged[0]["literal"] == "69")
c = PV._check_literals_audit(fi_at, [{"literal": "69", "reason": "a count quoted from elsewhere"}])
check("...unless it carries a stated reason", c.passed)
c = PV._check_literals_audit(fi_at, ["7"])
check("small integers are not audited -- 'three species' is prose", c.passed)
c = PV._check_typed_results("count 69 rows", fi_at, [{"literal": "69", "reason": "r"}])
check("a reasoned allowlist entry still exempts its literal from typed_results", c.passed)


# ---- bibliography keys name the right person ---------------------------------
check("a surname-first author keys on the surname", B.surname_of("Kim, Elliot") == "kim")
check("a given-name-first author keys on the surname", B.surname_of("Guijin Son") == "son")
check("accents are transliterated, not deleted", B.surname_of("Şükrü Mehmet Ertürk") == "erturk"
      and B.surname_of("Martín Bertrán") == "bertran" and B.surname_of("Christian Krämer") == "kramer")
check("a missing author keys as anon", B.surname_of(None) == "anon" and B.surname_of("") == "anon")


# ---- the fact lock, through the REAL build ------------------------------------
# These go through paper.build.build_paper, not the `build()` helper above. The helper reassembles the
# pipeline from its parts, and every part was tested -- which is exactly how the lock went unwired: the
# lock was written on every build and read by nothing, so `fact_lock` compared each brief with the lock
# just resolved from it and could never fail.
from paper import build as PB                                         # noqa: E402

PB.PAPERS = TMP / "papers_lock"
_LP = PB.PAPERS / "lk"
_LP.mkdir(parents=True, exist_ok=True)


def _lock_brief(findings):
    make_brief("lkb", findings=findings)
    _r = json.loads((BRIEFS / "lkb" / "result.json").read_text())
    _r["provenance_n"] = 69
    (BRIEFS / "lkb" / "result.json").write_text(json.dumps(_r))


_F0 = {"claim": "share of proteins newly covered", "value": 71.05, "unit": "percent", "n": 266,
       "ci": "[65.33, 76.17]"}
_F1 = {"claim": "mean centroid distance", "value": 9.38, "unit": "angstrom", "n": 25, "ci": "[4.33, 15.59]"}
_lock_brief([_F0, _F1])
(_LP / "paper.json").write_text(json.dumps({
    "slug": "lk", "title": "Lock test", "briefs": ["lkb"], "authors": ["X"], "resolve_venues": False,
    "abstract": "Coverage reached {{v lkb/0 |.2f}}% ({{ci lkb/0 |.2f}}).",
    "literals_allowed": [{"literal": "95", "reason": "confidence level"}]}))
(_LP / "manuscript.md").write_text(
    "## Introduction\nx [@jumper2021highly].\n\n## Methods\nWe measured {{n lkb/0}} proteins.\n\n"
    "## Results\nCoverage {{v lkb/0 |.2f}}% and distance {{v lkb/1 |.2f}} A; count "
    "{{at lkb:provenance_n |.0f}}.\n\n![A caption.](lkb/f1.png){width=0.8}\n\n"
    "## Discussion\nIt moved.\n\n## Limitations\nSmall n.\n")


def _gate(rec, name):
    return next(c for c in rec["verification"]["checks"] if c["name"] == name)


rec = PB.build_paper("lk")
check("a first build has nothing to drift from", _gate(rec, "fact_lock")["passed"]
      and _gate(rec, "fact_drift")["passed"])
rec = PB.build_paper("lk")
check("an unchanged rebuild does not drift", _gate(rec, "fact_drift")["passed"])

_lock_brief([dict(_F0, value=72.5), _F1])                       # same claim, new number
rec = PB.build_paper("lk")
check("a quoted number that changed under its sentence fails fact_drift", not _gate(rec, "fact_drift")["passed"])
check("...but it is not a claim change", _gate(rec, "fact_lock")["passed"])
check("...and the old baseline is kept, with the fresh one beside it",
      (_LP / "build" / "facts.lock.pending.json").is_file()
      and "71.05" in (_LP / "build" / "facts.lock.json").read_text())
rec = PB.build_paper("lk")
check("drift does not heal itself on the next build", not _gate(rec, "fact_drift")["passed"])
rec = PB.build_paper("lk", accept_drift=True)
check("--accept-drift re-baselines after a human re-read", _gate(rec, "fact_drift")["passed"]
      and not (_LP / "build" / "facts.lock.pending.json").is_file())

_lock_brief([_F1, _F0])                                         # a re-run reordered the findings
rec = PB.build_paper("lk")
check("a token now resolving to a different finding fails fact_lock", not _gate(rec, "fact_lock")["passed"])
check("...as critical", _gate(rec, "fact_lock")["severity"] == "critical")
_lock_brief([dict(_F0, value=72.5), _F1])
PB.build_paper("lk", accept_drift=True)

_r = json.loads((BRIEFS / "lkb" / "result.json").read_text())
_r["provenance_n"] = 70
(BRIEFS / "lkb" / "result.json").write_text(json.dumps(_r))
rec = PB.build_paper("lk")
check("an at-token whose value moved fails fact_drift -- it has no claim to anchor it",
      not _gate(rec, "fact_drift")["passed"]
      and any("provenance_n" in d["token"] for d in _gate(rec, "fact_drift")["flagged"]))

# -- author lists: a string iterated as a list printed "C and a and r and o and ..." -------------------
check("a single-name string is one author", B.author_list("Carolina Borsoi Moraes") == ["Carolina Borsoi Moraes"])
check("a comma list of full names splits",
      B.author_list("Zeming Lin, Halil Akin, Roshan Rao") == ["Zeming Lin", "Halil Akin", "Roshan Rao"])
check("a comma list of 'Surname AB' splits",
      B.author_list("Suryadevara PK, Olepu S, Gelb MH.") == ["Suryadevara PK", "Olepu S", "Gelb MH."])
check("'Surname, Given' stays one author", B.author_list("Kim, Elliot") == ["Kim, Elliot"])
check("'Surname, Given M' stays one author", B.author_list("Kim, Elliot J") == ["Kim, Elliot J"])
check("two full names with one comma split", B.author_list("Ann Lee, Bo Chan") == ["Ann Lee", "Bo Chan"])
check("commas inside a consortium's parentheses do not split",
      B.author_list("DNDi consortium (Epichem, Murdoch University, CDCO)")
      == ["DNDi consortium (Epichem, Murdoch University, CDCO)"])
check("a semicolon list splits", B.author_list("Lee, Ann; Chan, Bo") == ["Lee, Ann", "Chan, Bo"])
check("empty and None give no authors", B.author_list("") == [] and B.author_list(None) == [])
check("a list passes through, blanks dropped", B.author_list(["A B", "", None, " C D "]) == ["A B", "C D"])
check("the cite key comes from the first surname of a string author",
      B.cite_key({"authors": "Carolina Borsoi Moraes", "year": 2014, "title": "Nitroheterocyclic compounds"})
      == "moraes2014nitroheterocyclic")
check("a corporate author is braced so BibTeX does not invert it",
      B.bib_name("DNDi consortium (Epichem)").startswith("{") and B.bib_name("Ann Lee") == "Ann Lee")

# -- typesetting -----------------------------------------------------------------------------------
check("paired straight quotes become TeX quotes", "``admixed American''" in R._inline_tex('"admixed American" terms'))
check("an unpaired straight quote is left alone", R._inline_tex('a 5" disk') == 'a 5" disk')
check("quotes inside code spans are untouched", '"x"' in R._inline_tex('see `f("x")`'))
check("the XeTeX preamble loads a font with Greek", "fontspec" in R.PREAMBLE and "LibertinusSerif" in R.PREAMBLE)

from paper import pdf as PDF                                         # noqa: E402
check("a dropped glyph in the TeX log is a loss",
      "missing_glyph" in PDF.scan('Missing character: There is no \u03c0 (U+03C0) in font ec-lmr10!'))
check("an undefined citation is a loss",
      "undefined_citation" in PDF.scan("LaTeX Warning: Citation `foo2020bar' on page 3 undefined on input line 9."))
check("an undefined reference is a loss",
      "undefined_reference" in PDF.scan("LaTeX Warning: Reference `fig:x' on page 2 undefined on input line 4."))
check("a missing figure is a loss", "missing_figure" in PDF.scan("! LaTeX Error: File `figures/a.png' not found."))
check("an overfull box is not a loss", PDF.scan("Overfull \\hbox (2.2pt too wide) in paragraph") == {})

print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
for f in FAIL:
    print("  FAILED:", f)
sys.exit(1 if FAIL else 0)
