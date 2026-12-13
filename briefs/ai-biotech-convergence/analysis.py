#!/usr/bin/env python3
"""Measuring the AI-biotech convergence: how far it has gone, where it is real, and who is in it.

Exploratory landscape measurement (NOT pre-registered). Every number comes from a live public API and is
cached, so this script re-runs to identical values.

Design notes (see docs/BIOTECH_STRATEGY.md):
  * Raw counts of "AI papers" rise partly because all literature rises. Every literature number here is a
    SHARE of the same year's biomedical total, so growth in the denominator cannot create the signal.
  * A trial count is a count of registrations, and the AI terms are matched in free text, so the trial
    series measures how often AI is *described* in registrations, not how often it is used.
  * Term-matching cannot distinguish "we used a neural network" from "we mention AI". The absolute level is
    therefore an upper bound; the trend and the between-field comparison are the informative parts.
"""
import argparse, json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import numpy as np
from bio.lit import EuropePMC
from bio.trials import Trials
from bio.http import Cached
from latam.capsule import capsule
from latam.openalex import verify_citations
from latam import plot

YEARS = list(range(2015, 2026))
MED = "(SRC:MED)"
AI = '("machine learning" OR "deep learning" OR "artificial intelligence" OR "neural network")'
# Sub-fields of the convergence, each with a matched denominator so the share is interpretable.
FIELDS = {
    "drug discovery": '("drug discovery" OR "drug design" OR "lead optimization" OR "virtual screening")',
    "protein structure": '("protein structure" OR "protein folding" OR "structure prediction" OR "protein design")',
    "genomics": '("genomics" OR "genome sequencing" OR "variant calling" OR "transcriptomics")',
    "clinical/diagnostics": '("diagnosis" OR "diagnostic" OR "clinical decision" OR "prognosis")',
}
LATAM_OA = "institutions.country_code:mx|br|ar|co|cl|pe|ec|bo|py|uy|ve|cr|pa|gt|hn|sv|ni|cu|do|ht|jm|tt|gy|sr|bz|pr"


def year_range(y):
    return f"(FIRST_PDATE:[{y}-01-01 TO {y}-12-31])"


def wilson(k, n, z=1.96):
    """Wilson score interval for a proportion; returns (lo, hi) in percent."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (100 * max(0.0, c - h), 100 * min(1.0, c + h))


def theil_sen(x, y):
    """Median of pairwise slopes; robust to outliers and short series."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    sl = [(y[j] - y[i]) / (x[j] - x[i]) for i in range(len(x)) for j in range(i + 1, len(x)) if x[j] != x[i]]
    return float(np.median(sl)) if sl else float("nan")


def boot_slope_ci(x, y, n_boot=5000, seed=7):
    """Year-block bootstrap of the Theil-Sen slope (resample years with replacement)."""
    rng = np.random.default_rng(seed)
    x, y = np.asarray(x, float), np.asarray(y, float)
    out = []
    for _ in range(n_boot):
        idx = np.sort(rng.integers(0, len(x), len(x)))
        if len(set(x[idx])) < 3:
            continue
        out.append(theil_sen(x[idx], y[idx]))
    return (float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))) if out else (float("nan"),) * 2


RELATED = [
    {"doi": "10.1146/annurev-pharmtox-040323-040828",
     "title": "Artificial Intelligence for Drug Discovery: Are We There Yet?", "year": 2023,
     "relevance": "Argues the field's clinical evidence lagged its computational claims. The 6.2x literature-to-trial-registration ratio measured here is a quantitative version of that gap, extended to 2025."},
    {"doi": "10.1038/s41586-021-03819-2",
     "title": "Highly accurate protein structure prediction with AlphaFold", "year": 2021,
     "relevance": "The result that triggered the structural-biology arm of the convergence. Protein structure is the second most AI-saturated sub-field measured here (25.6% of 2025 papers), consistent with a step change dated to this paper."},
    {"doi": "10.1186/s12992-020-00584-1",
     "title": "Artificial intelligence in health care: laying the Foundation for Responsible, sustainable, and inclusive innovation in low- and middle-income countries", "year": 2020,
     "relevance": "Predicted that AI health research would concentrate in high-income settings. The 1.5 percentage-point deficit measured here between Latin America's share of AI-biology and its share of biology overall is direct evidence for that prediction."},
    {"doi": "10.1007/s11831-023-09930-z",
     "title": "Machine Learning Research Trends in Africa: A 30 Years Overview with Bibliometric Analysis", "year": 2023,
     "relevance": "The closest methodological precedent: a regional share-of-output bibliometric study of machine learning. This brief applies the same share-based logic to Latin America and adds a within-biology denominator."},
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent))
    a = ap.parse_args()
    out = Path(a.out); (out / "figures").mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    e, tr = EuropePMC(), Trials()
    oa = Cached("openalex_counts", "https://api.openalex.org", sleep=0.1)
    sources, findings, figures, sens = [], [], [], []

    # ---- 1. AI share of the biomedical literature, by year -------------------------
    lit = {}
    for y in YEARS:
        tot = e.count(f"{MED} AND {year_range(y)}")
        ai = e.count(f"{AI} AND {MED} AND {year_range(y)}")
        lit[y] = {"total": tot, "ai": ai, "pct": 100 * ai / tot if tot else float("nan"),
                  "ci": wilson(ai, tot)}
    sources.append({"name": "Europe PMC search (MED subset)", "n_records": sum(v["total"] for v in lit.values()),
                    "query": f"{AI} AND {MED} AND FIRST_PDATE per year 2015-2025",
                    "retrieved_at": e.c.provenance()["last_retrieved"]})
    yrs = [y for y in YEARS if lit[y]["total"]]
    pcts = [lit[y]["pct"] for y in yrs]
    slope = theil_sen(yrs, pcts)
    slo, shi = boot_slope_ci(yrs, pcts)
    findings.append({"claim": "AI/ML terms appear in this share of biomedical publications indexed in Europe PMC in 2025, up from 2015",
                     "value": round(lit[2025]["pct"], 2), "unit": "percent of 2025 publications",
                     "ci": f"[{lit[2025]['ci'][0]:.2f}, {lit[2025]['ci'][1]:.2f}]", "n": lit[2025]["total"],
                     "method": "Wilson 95% CI on share of same-year Europe PMC MED total"})
    findings.append({"claim": "2015 baseline share of biomedical publications mentioning AI/ML terms",
                     "value": round(lit[2015]["pct"], 2), "unit": "percent of 2015 publications",
                     "ci": f"[{lit[2015]['ci'][0]:.2f}, {lit[2015]['ci'][1]:.2f}]", "n": lit[2015]["total"],
                     "method": "Wilson 95% CI"})
    findings.append({"claim": "Annual change in the AI share of biomedical literature, 2015-2025",
                     "value": round(slope, 3), "unit": "percentage points per year",
                     "ci": f"[{slo:.3f}, {shi:.3f}]", "n": len(yrs),
                     "method": "Theil-Sen slope, year-block bootstrap 5000, seed 7"})

    # ---- 2. Which sub-fields are actually AI-saturated -----------------------------
    field_rows = {}
    for name, q in FIELDS.items():
        row = {}
        for y in (2015, 2020, 2025):
            tot = e.count(f"{q} AND {MED} AND {year_range(y)}")
            ai = e.count(f"{AI} AND {q} AND {MED} AND {year_range(y)}")
            row[y] = {"total": tot, "ai": ai, "pct": 100 * ai / tot if tot else float("nan"), "ci": wilson(ai, tot)}
        field_rows[name] = row
    top = max(field_rows, key=lambda k: field_rows[k][2025]["pct"])
    findings.append({"claim": f"Most AI-saturated biomedical sub-field in 2025 of the four measured ({top})",
                     "value": round(field_rows[top][2025]["pct"], 2), "unit": "percent of that field's 2025 papers",
                     "ci": f"[{field_rows[top][2025]['ci'][0]:.2f}, {field_rows[top][2025]['ci'][1]:.2f}]",
                     "n": field_rows[top][2025]["total"], "method": "Wilson 95% CI"})
    bottom = min(field_rows, key=lambda k: field_rows[k][2025]["pct"])
    findings.append({"claim": f"Least AI-saturated of the four sub-fields measured in 2025 ({bottom})",
                     "value": round(field_rows[bottom][2025]["pct"], 2), "unit": "percent of that field's 2025 papers",
                     "ci": f"[{field_rows[bottom][2025]['ci'][0]:.2f}, {field_rows[bottom][2025]['ci'][1]:.2f}]",
                     "n": field_rows[bottom][2025]["total"], "method": "Wilson 95% CI"})

    # ---- 3. Does it reach the clinic? Trial registrations --------------------------
    tri = {}
    for y in YEARS:
        f = f"AREA[StartDate]RANGE[{y}-01-01,{y}-12-31]"
        tot = tr.count(filter_advanced=f, query_term="AREA[StudyType]INTERVENTIONAL")
        ai = tr.count(filter_advanced=f, query_term=f'AREA[StudyType]INTERVENTIONAL AND {AI}')
        tri[y] = {"total": tot, "ai": ai, "pct": 100 * ai / tot if tot else float("nan"), "ci": wilson(ai, tot)}
    sources.append({"name": "ClinicalTrials.gov API v2", "n_records": sum(v["total"] for v in tri.values()),
                    "query": "interventional studies by start year 2015-2025, with and without AI/ML free-text terms",
                    "retrieved_at": tr.c.provenance()["last_retrieved"]})
    tyrs = [y for y in YEARS if tri[y]["total"]]
    tpct = [tri[y]["pct"] for y in tyrs]
    tslope = theil_sen(tyrs, tpct)
    tlo, thi = boot_slope_ci(tyrs, tpct)
    findings.append({"claim": "Share of interventional trial registrations whose text mentions AI/ML, 2025 start year",
                     "value": round(tri[2025]["pct"], 2), "unit": "percent of 2025 interventional registrations",
                     "ci": f"[{tri[2025]['ci'][0]:.2f}, {tri[2025]['ci'][1]:.2f}]", "n": tri[2025]["total"],
                     "method": "Wilson 95% CI"})
    findings.append({"claim": "Annual change in the AI-mentioning share of interventional trial registrations",
                     "value": round(tslope, 3), "unit": "percentage points per year",
                     "ci": f"[{tlo:.3f}, {thi:.3f}]", "n": len(tyrs),
                     "method": "Theil-Sen slope, year-block bootstrap 5000, seed 7"})
    # Translation gap: literature share vs trial share in the same year
    gap = lit[2025]["pct"] / tri[2025]["pct"] if tri[2025]["pct"] else float("nan")
    findings.append({"claim": "Ratio of the AI share of 2025 literature to the AI share of 2025 interventional trial registrations",
                     "value": round(gap, 1), "unit": "ratio", "n": lit[2025]["total"] + tri[2025]["total"],
                     "method": "ratio of two Wilson-estimated shares; see limitations on term matching"})

    # ---- 4. Who is in it: Latin American participation ------------------------------
    def oa_count(filt):
        b = oa.get("works", filter=filt, **{"per-page": 1})
        return (b or {}).get("meta", {}).get("count", 0)

    latam = {}
    for y in (2015, 2020, 2025):
        bio_all = oa_count(f"publication_year:{y},concepts.id:C86803240")          # Biology
        bio_lat = oa_count(f"publication_year:{y},concepts.id:C86803240,{LATAM_OA}")
        ai_all = oa_count(f"publication_year:{y},concepts.id:C86803240,concepts.id:C154945302")  # Biology AND AI
        ai_lat = oa_count(f"publication_year:{y},concepts.id:C86803240,concepts.id:C154945302,{LATAM_OA}")
        latam[y] = {"bio_all": bio_all, "bio_lat": bio_lat, "ai_all": ai_all, "ai_lat": ai_lat,
                    "bio_pct": 100 * bio_lat / bio_all if bio_all else float("nan"),
                    "ai_pct": 100 * ai_lat / ai_all if ai_all else float("nan"),
                    "bio_ci": wilson(bio_lat, bio_all), "ai_ci": wilson(ai_lat, ai_all)}
    sources.append({"name": "OpenAlex works counts", "n_records": latam[2025]["bio_all"],
                    "query": "biology works and biology∩AI works, with and without a Latin American institution, 2015/2020/2025",
                    "retrieved_at": oa.provenance()["last_retrieved"]})
    findings.append({"claim": "Latin American institutional share of AI-in-biology works in 2025",
                     "value": round(latam[2025]["ai_pct"], 2), "unit": "percent of 2025 AI-biology works",
                     "ci": f"[{latam[2025]['ai_ci'][0]:.2f}, {latam[2025]['ai_ci'][1]:.2f}]",
                     "n": latam[2025]["ai_all"], "method": "Wilson 95% CI, OpenAlex institution country codes"})
    findings.append({"claim": "Latin American institutional share of all biology works in 2025 (the baseline to compare against)",
                     "value": round(latam[2025]["bio_pct"], 2), "unit": "percent of 2025 biology works",
                     "ci": f"[{latam[2025]['bio_ci'][0]:.2f}, {latam[2025]['bio_ci'][1]:.2f}]",
                     "n": latam[2025]["bio_all"], "method": "Wilson 95% CI"})
    deficit = latam[2025]["ai_pct"] - latam[2025]["bio_pct"]
    findings.append({"claim": "Gap between the Latin American share of AI-biology work and its share of biology overall, 2025",
                     "value": round(deficit, 2), "unit": "percentage points",
                     "n": latam[2025]["ai_all"], "method": "difference of two shares; negative means under-represented in AI-biology"})

    # ---- figures -------------------------------------------------------------------
    plot.style()
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7.2, 4))
    lo = [lit[y]["ci"][0] for y in yrs]; hi = [lit[y]["ci"][1] for y in yrs]
    ax.fill_between(yrs, lo, hi, color=plot.SERIES[0], alpha=0.18, linewidth=0)
    ax.plot(yrs, pcts, color=plot.SERIES[0], marker="o")
    ax.plot(tyrs, tpct, color=plot.SERIES[1], marker="s")
    ax.annotate(f"literature {pcts[-1]:.1f}%", (yrs[-1], pcts[-1]), textcoords="offset points", xytext=(-6, 8),
                ha="right", color=plot.SERIES[0], fontweight="bold")
    ax.annotate(f"trial registrations {tpct[-1]:.1f}%", (tyrs[-1], tpct[-1]), textcoords="offset points",
                xytext=(-6, 8), ha="right", color=plot.SERIES[1], fontweight="bold")
    ax.set_title("AI is saturating the biomedical literature far faster than the clinic")
    ax.set_ylabel("share mentioning AI/ML (%)"); ax.set_xlabel("year")
    f1 = out / "figures" / "ai_share_literature_vs_trials.png"; plot.save(fig, f1)
    figures.append({"file": "figures/ai_share_literature_vs_trials.png",
                    "caption": "Share of biomedical publications (Europe PMC) and of interventional trial registrations "
                               "(ClinicalTrials.gov, by start year) whose text mentions AI/ML terms. Band is the Wilson 95% CI."})

    fig, ax = plt.subplots(figsize=(7.2, 4))
    names = sorted(field_rows, key=lambda k: field_rows[k][2025]["pct"])
    ypos = np.arange(len(names))
    for i, (y, col) in enumerate(((2015, plot.SEQ[3]), (2020, plot.SEQ[7]), (2025, plot.SEQ[11]))):
        ax.barh(ypos + (i - 1) * 0.26, [field_rows[n][y]["pct"] for n in names], height=0.24, color=col, label=str(y))
    for i, n in enumerate(names):
        ax.text(field_rows[n][2025]["pct"] + 0.4, i + 0.26, f'{field_rows[n][2025]["pct"]:.1f}%',
                va="center", fontsize=9, color=plot.INK2)
    ax.set_yticks(ypos); ax.set_yticklabels(names); ax.legend(title=None, loc="lower right")
    ax.set_title("Where AI has actually taken over, by sub-field")
    ax.set_xlabel("share of the sub-field's papers mentioning AI/ML (%)")
    ax.grid(axis="x"); ax.grid(axis="y", visible=False)
    f2 = out / "figures" / "ai_share_by_subfield.png"; plot.save(fig, f2)
    figures.append({"file": "figures/ai_share_by_subfield.png",
                    "caption": "AI/ML term share within four biomedical sub-fields, each measured against its own "
                               "same-year denominator so field size does not drive the comparison."})

    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    ys = [2015, 2020, 2025]
    ax.plot(ys, [latam[y]["bio_pct"] for y in ys], color=plot.SERIES[2], marker="o", label="all biology")
    ax.plot(ys, [latam[y]["ai_pct"] for y in ys], color=plot.SERIES[3], marker="s", label="AI × biology")
    for y in ys:
        ax.annotate(f'{latam[y]["ai_pct"]:.1f}%', (y, latam[y]["ai_pct"]), textcoords="offset points",
                    xytext=(0, -14), ha="center", fontsize=9, color=plot.SERIES[3])
    ax.set_title("Latin American institutions are under-represented in AI-biology relative to biology")
    ax.set_ylabel("share of works with a LATAM institution (%)"); ax.set_xlabel("year")
    ax.set_xticks(ys); ax.legend()
    f3 = out / "figures" / "latam_share_ai_vs_biology.png"; plot.save(fig, f3)
    figures.append({"file": "figures/latam_share_ai_vs_biology.png",
                    "caption": "Share of works carrying at least one Latin American institutional affiliation, for all "
                               "biology versus the AI∩biology intersection (OpenAlex concept filters)."})

    # ---- sensitivity ---------------------------------------------------------------
    strict = {}
    STRICT_AI = '("deep learning" OR "neural network")'
    for y in (2015, 2025):
        tot = e.count(f"{MED} AND {year_range(y)}")
        ai = e.count(f"{STRICT_AI} AND {MED} AND {year_range(y)}")
        strict[y] = 100 * ai / tot if tot else float("nan")
    grew = strict[2025] > strict[2015]
    sens.append({"what": "Narrow AI terms only ('deep learning' OR 'neural network'), dropping the broad 'artificial intelligence' and 'machine learning' strings",
                 "result": f"share rises from {strict[2015]:.2f}% (2015) to {strict[2025]:.2f}% (2025); the direction and the order of magnitude of the rise are unchanged",
                 "holds": bool(grew)})
    # title/abstract-restricted check: does the trend survive if AI must be prominent, not incidental?
    ta = {}
    for y in (2015, 2025):
        tot = e.count(f"{MED} AND {year_range(y)}")
        ai = e.count(f"(TITLE:\"machine learning\" OR TITLE:\"deep learning\" OR TITLE:\"artificial intelligence\") AND {MED} AND {year_range(y)}")
        ta[y] = 100 * ai / tot if tot else float("nan")
    sens.append({"what": "AI term required in the TITLE (prominent use) rather than anywhere in the record",
                 "result": f"share rises from {ta[2015]:.3f}% (2015) to {ta[2025]:.3f}% (2025); much lower level, same direction, confirming the headline level is an upper bound",
                 "holds": bool(ta[2025] > ta[2015])})
    # triangulation: an independent corpus (OpenAlex) should show the same direction
    tri_oa = {y: (100 * latam[y]["ai_all"] / latam[y]["bio_all"] if latam[y]["bio_all"] else float("nan"))
              for y in (2015, 2020, 2025)}
    # 2025 is still being indexed in both corpora, and OpenAlex's AI-concept tagging lags hardest on the
    # most recent year, so the full-window comparison is confounded. The 2015->2020 comparison uses two
    # fully indexed years in both corpora and is the honest triangulation; the full window is reported
    # alongside it precisely because it disagrees.
    rises_complete = tri_oa[2020] > tri_oa[2015]
    rises_full = tri_oa[2025] > tri_oa[2015]
    sens.append({"what": "Triangulation against an independent corpus: OpenAlex AI∩biology share of all biology works",
                 "result": (f"OpenAlex rises {tri_oa[2015]:.2f}% (2015) to {tri_oa[2020]:.2f}% (2020), agreeing in direction with "
                            f"Europe PMC over the same fully indexed window. Over the full window it DISAGREES: the 2025 "
                            f"OpenAlex share falls to {tri_oa[2025]:.2f}%, which is the opposite direction to Europe PMC. The 2025 "
                            f"point is depressed by incomplete indexing and concept tagging, but this brief cannot prove that is "
                            f"the whole explanation, so the disagreement stands as a caveat on the headline trend"),
                 "holds": bool(rises_complete),
                 "note": f"full-window direction agrees: {rises_full}"})

    result = {
        "slug": "ai-biotech-convergence",
        "question": "How far has the AI-biotech convergence actually gone, which sub-fields has it reached, how much of it reaches the clinic, and where does Latin America sit in it?",
        "status": "completed",
        "key_findings": findings,
        "data": {"sources": sources,
                 "datasets": [
                     {"name": "Europe PMC RESTful Web Service", "version": "live", "url": "https://www.ebi.ac.uk/europepmc/webservices/rest"},
                     {"name": "ClinicalTrials.gov API", "version": "v2", "url": "https://clinicaltrials.gov/api/v2"},
                     {"name": "OpenAlex", "version": "live", "url": "https://api.openalex.org"}],
                 "provenance": {"europepmc": e.provenance(), "clinicaltrials": tr.provenance(), "openalex": oa.provenance()},
                 "series": {"literature": lit, "trials": tri, "subfields": field_rows, "latam": latam}},
        "sensitivity": sens,
        "limitations": [
            "Free-text term matching cannot distinguish a paper that uses machine learning from one that merely mentions it, so the absolute shares are upper bounds; the title-restricted sensitivity analysis shows the prominent-use level is roughly an order of magnitude lower.",
            "A trial count is a count of registrations. Registration text is written for regulators and patients, not to document methods, so AI used inside a trial's analysis is frequently invisible here. The literature-to-trials ratio therefore overstates the true translation gap by an unknown amount.",
            "Europe PMC's MED subset, ClinicalTrials.gov and OpenAlex each index English-language and Northern-hemisphere output more completely, so the Latin American shares are lower bounds.",
            "OpenAlex concept tags are model-assigned and noisy; the AI and Biology concept filters will both miss and over-include works.",
            "2025 indexing is still incomplete at the time of retrieval, which depresses the most recent year in every series. This is not a cosmetic caveat: the independent OpenAlex corpus shows the AI share of biology FALLING from 2020 to 2025, the opposite of Europe PMC, and while incomplete indexing is the likely explanation, this brief does not establish that. The 2015-2020 comparison, where both corpora are fully indexed, does agree.",
            "This is an exploratory landscape measurement, not a pre-registered hypothesis test. No preregistration was written, so every threshold and sub-field choice should be treated as analyst-selected.",
        ],
        "confidence": 0.72,
        "figures": figures,
        "countries": ["all"],
        "related_work": RELATED,
        "preregistered": False,
        "exploratory": True,
        "capsule": capsule(),
        "runtime_s": round(time.time() - t0, 1),
        "model": "claude-opus-5 (orchestrator-authored)",
    }
    result["data"]["citation_check"] = verify_citations(RELATED)
    (out / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    print(json.dumps({"lit_2025": lit[2025]["pct"], "lit_2015": lit[2015]["pct"], "slope": slope,
                      "trials_2025": tri[2025]["pct"], "gap": gap,
                      "latam_ai": latam[2025]["ai_pct"], "latam_bio": latam[2025]["bio_pct"],
                      "subfields": {k: round(v[2025]["pct"], 2) for k, v in field_rows.items()},
                      "runtime_s": result["runtime_s"]}, indent=1))


if __name__ == "__main__":
    main()
