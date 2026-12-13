# Data contract — briefs/<slug>/ (v2, 2026-10-16)

Every file is JSON unless noted. Fields marked (v2) were added for the robustness protocol; the dashboard
treats them as optional so v1 briefs still render.

## prereg.json (v2) — written BEFORE any analysis code runs
```
{"slug", "hypothesis": "falsifiable statement", "primary_metric": "what number decides it",
 "null_model": "what effort/sampling control is compared against", "decision_rule": "e.g. 95% bootstrap CI excludes 0",
 "planned_sensitivity": ["..."], "data_plan": "exact GBIF filters", "written_at": iso, "worker_model"}
```
The orchestrator stamps `sha256` of this file into result.json.capsule.prereg_sha256 after the run; the reviewer
lists deviations in review.json.prereg_deviations.

## result.json
```
{"slug", "question", "status": "completed|inconclusive|failed",
 "key_findings": [{"claim", "value", "unit"?, "ci": "[lo, hi] 95%"?, "n", "method"?, "effect_size"?}],
 "data": {"sources": [{"name", "query", "n_records", "retrieved_at"}],   # n_records = records matched by that query; list the
                                                                       # distinct analysis-level pulls, not every facet call
          "n_records_analysed": int (v2: distinct occurrence records actually entering the estimate, if countable),
          "datasets": [{"key", "title", "doi"?, "n_records"}]  (v2: top GBIF datasets contributing, for citation),
          "provenance": {...}},
 "sensitivity": [{"what", "result", "holds": bool (v2)}],
 "limitations": [...], "confidence": 0-1, "figures": [{"file", "caption"}], "countries": [ISO2],
 "related_work": [{"doi", "title", "year", "authors"?, "relevance"}]  (v2: >=3 for completed, verified via OpenAlex),
 "capability_gaps": [str] (v3: tools/data that were missing and blocked work; mined by orchestrator/capability.py),
 "preregistered": bool (v2), "exploratory": bool (v2: true = landscape/hypothesis-generating, no prereg required), "capsule": {"git_commit", "python", "packages": {...}, "run_at", "gbif_api": "v1", "prereg_sha256"?} (v2),
 "runtime_s", "model"}
```

## review.json (and review2.json for the second reviewer)
```
{"slug", "score": 0-10 = sum of rubric, "verdict": "accept|revise|reject", "summary",
 "rubric": {"data_validity": 0-2, "effort_control": 0-2, "statistics": 0-2, "reproducibility": 0-2, "calibration": 0-2} (v2),
 "strengths": [], "issues": [{"severity": "critical|major|minor", "text", "fix"}],
 "claims_checked": [{"claim", "verified": bool, "note"}],
 "prereg_deviations": [] (v2), "citations": {"n": int, "n_verified": int, "unverified": []} (v2, filled by orchestrator),
 "confidence_assessment": {"worker_confidence", "reviewer_confidence", "note"}, "reproducible": bool, "reviewer_model"}
```

## verification.json — written by orchestrator/verify.py (deterministic, no model involved)
```
{"slug", "passed": bool (all critical checks passed), "n_critical_failed", "n_major_failed", "ran_at",
 "checks": [{"name", "passed", "severity": "critical|major|minor", "detail", "n_flagged", "flagged"?, "advisory"?}]}
```
Checks: number_provenance, no_hardcoded_results, ci_coherence, value_ranges (critical); fake_precision,
prereg_fidelity, citations, source_reality, figure_integrity, determinism (major); sensitivity_present (minor).

## replication.json — written by orchestrator/replicate.py
`{"slug", "ok", "diffs": [], "exit", "duration_s", "ran_at"}`

## queue/backlog.json task fields used by the dashboard
`slug, title, question, why, approach, countries, tags, status, created_at, proposed_by, research_model,
research_duration_ms, research_usage, review{score, verdict, summary, model}, review2{...}?, agreement?,
replication{ok, n_diffs, duration_s}, revisions, finalized_at`

Statuses: pending → running → reviewing → (revising →) accepted | revise | rejected | failed.
Acceptance (cycle.py): mean reviewer score ≥ 8, no critical issue from any reviewer, replication ok.
