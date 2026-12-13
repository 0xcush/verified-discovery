# bio — autonomous AI for scientific discovery in Latin America

An always-on system in which AI agents pick open research questions about **biotech in Latin America** —
therapeutics, targets, clinical research and population genomics — preregister a falsifiable hypothesis,
pull real open data, run a reproducible analysis on a tested compute layer, and publish a brief to a live
dashboard. Humans steer the question backlog and read the briefs.

Nothing is accepted because a model said it was good.

## Three gates, and only one of them is a model

| Gate | What it does | Can it grant acceptance? |
|---|---|---|
| **Deterministic verifier** (`orchestrator/verify.py`) | 14 executable checks over the result, the prose and the code | **Blocks only** |
| **Replication** (`orchestrator/replicate.py`) | Re-runs `analysis.py` from scratch into a clean directory and diffs every finding at rtol 1e-6 | **Blocks only** |
| **Adversarial review** (`orchestrator/review.py`) | Two reviewers from different model families, five-criterion rubric | Advisory |

The design follows from measurement rather than taste. 2026 meta-evaluations put language-model judge
accuracy below 55% and weakest exactly at evidence verification; the dominant failure is "right answer,
wrong mechanism". This system's own meta-evaluation reproduces the problem: the reviewers' verdicts
agreed with the deterministic verifier on **0 of the first 4 briefs**, and worker-stated confidence
correlates **negatively** with review score. Confidence is therefore shown on the dashboard as an
unvalidated self-report.

The verifier catches numbers in the prose that appear nowhere in the result, key findings typed as
literals rather than computed, intervals that do not contain their estimate or are narrower than the
stated n supports, unseeded randomness, declared data pulls with no cached response behind them, blank
figures, failed sensitivity analyses described in affirmative language, fabricated DOIs, a predictive
claim with no realistic split or no baseline, and a `result.json` older than the `analysis.py` that is
supposed to have produced it. Critical failures block acceptance regardless of any reviewer's verdict.

## Layout

```
queue/backlog.json          question backlog (pending → running → reviewing → accepted | revise | rejected)
briefs/<slug>/              task.md, prereg.json, analysis.py, result.json, brief.md, figures/,
                            verification.json, review.json, review2.json, replication.json

lib/bio/                    source clients, all cached and replayable: ChEMBL, ClinicalTrials.gov v2,
                            UniProt, AlphaFold, RCSB PDB, Open Targets, gnomAD v4, GWAS Catalog,
                            Europe PMC, WHO GHO, LATAM regions
lib/biotech/                the compute layer the workers call
  chem.py                   RDKit descriptors, fingerprints, Murcko scaffolds, PAINS alerts, activity cliffs
  embed.py                  ESM-2 protein embeddings on CPU, disk-cached
  plm.py                    zero-shot variant effect by masked marginals (the ESM-1v method)
  struct.py                 AlphaFold/PDB retrieval, pLDDT, and LIGSITE geometric cavity detection
  ml.py                     scaffold/grouped/temporal splits, a constant baseline, paired bootstrap comparison
  stats.py                  Wilson, cluster-aware bootstrap, permutation, Theil-Sen, BH-FDR, effect sizes
lib/latam/                  OpenAlex with DOI verification, plotting, reproducibility capsule, result validator

orchestrator/plan.py        tops up the backlog with new questions, schema-checked
orchestrator/dispatch.py    runs N headless cursor-agent workers in parallel; per-task budgets; salvages a
                            validated result whose write-up was cut off by the wall clock
orchestrator/verify.py      the deterministic verifier
orchestrator/replicate.py   clean re-run and diff
orchestrator/review.py      two adversarial reviewers, rubric-enforced verdicts
orchestrator/learn.py       mines recurring failures from reviews and verifier output into docs/LESSONS.md
orchestrator/evaluate.py    meta-evaluation: score trend, reviewer reliability, calibration
orchestrator/capability.py  turns worker-reported capability gaps into build tasks; cannot touch the verifier
orchestrator/cycle.py       plan → research → verify → replicate → review → evaluate → learn → build → deploy

dashboard/build.py          static dashboard; pages: findings, methods, stack, improving, one per brief
tests/                      ground-truth tests: test_biotech.py, test_plm_ml.py, test_verify.py
runs/journal.jsonl          every agent run: model, duration, tokens, outcome
ops/                        systemd user timer that runs cycles continuously
```

## What the workers compute with

Workers are not asked to reason about biology from memory. They call a fixed, tested layer, and every
number in a brief comes back through it. Each suite asserts against known ground truth rather than
against itself: the sickle-cell substitution must score as more deleterious than a conservative one at
the same site, an identity substitution must score exactly zero, cavity detection must land on the real
ligand site (its top cavity in HIV-1 protease sits 0.60 Å from bound indinavir), a scaffold split must
leave no scaffold on both sides, and a model compared with itself must return a delta of exactly zero.

Two standards are binding on briefs and mechanically checked. **METHODS.md §3b**: any predictive claim
needs a realistic split, a constant baseline, and a *paired* interval on the difference — two
non-overlapping marginal intervals are not evidence that one model beats another. **§3d**: a cavity is
geometry, not druggability.

## Running it

```sh
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python tests/run.py            # every suite; offline by default
.venv/bin/python tests/run.py --online   # let the data-client suites reach their APIs

.venv/bin/python orchestrator/dispatch.py next 4 --max-workers 4   # research
.venv/bin/python orchestrator/verify.py <slug>                     # the gate, standalone
.venv/bin/python orchestrator/cycle.py --workers 4                 # one full cycle
bash ops/install.sh                                                # continuous: systemd user timer
```

Every data client caches each response on disk under `data/cache/`, keyed by the full request, so a re-run
replays its inputs. With `BIO_OFFLINE=1` a request that is not in the cache raises `OfflineCacheMiss`
instead of going out, which makes "this run replayed exactly what the original saw" checkable rather than
assumed. `tests/run.py` uses it to tell a failing suite from one that only needs the APIs.

Workers are headless `cursor-agent` processes. `AGENTS.md` is the contract they follow; `docs/METHODS.md`
is the statistical standard; `docs/CONTRACT.md` is the file format; `docs/SELF_IMPROVEMENT.md` explains
the gates and the guard rails on self-modification; `docs/LESSONS.md` is mined automatically from what
previous briefs got wrong and is the first thing every worker reads.

## Scope guard

Public, aggregate, de-identified data only, toward therapeutics, diagnostics, public-health measurement
and research-capacity analysis. No laboratory protocols, no patient-level records, and nothing about
making any biological agent more harmful. The guard is in `AGENTS.md` and applies to every worker.

## License

The code is Apache-2.0 (`LICENSE`). The briefs contain data and numbers derived from the public sources
they cite, and those keep their own terms; every brief lists its sources, with versions and URLs, under
`data.datasets` in its `result.json`.
