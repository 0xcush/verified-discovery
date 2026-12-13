# Lessons

Mined from reviewer and verifier output. Read this before designing an analysis; a lesson stays only while it keeps recurring.

### Require interval exclusion before a sensitivity counts as held
<!-- lesson: n_briefs=11 mean_score=6.84 first_seen=2026-10-16 status=active topic=uncertainty -->
esm-embeddings-vs-identity treated "5 of 7 evidence-bearing sensitivities hold" as sign agreement while the primary interval [-0.1465, 0.0042] and the EC interval [-0.0859, 0.2239] both include zero. scaffold-novelty-over-time put the post-hoc late-minus-early gap (+18.4061 percentage points, 95% CI [10.1117, 27.2544]; early mean +1.4188, n=12, to late mean +19.8249) in `key_findings[0]`, while the pre-registered full-window slope of D(t) includes zero on publications alone (+0.7827 pp/yr, 95% CI [-0.1816, 1.5826]) and both within-window slopes include zero (2005–2016: −0.2550 pp/yr, CI [−2.2176, 0.9360]; 2017–2025: −0.9884 pp/yr, CI [−5.3378, 4.6202]). Set `sensitivity[].holds` true only when the interval excludes the pre-registered null, and write that pre-registered estimand as `key_findings[0]`. You have followed this when every `holds: true` row has an interval in `result.json` that excludes the null, and the lead finding still names the estimand in `prereg.json` after the publication-only and within-window intervals are stored beside it.

### Fix the denominator population and give the null real variance
<!-- lesson: n_briefs=7 mean_score=7.75 first_seen=2026-10-16 status=active topic=denominator/bias -->
structure-coverage-shift's denominator was every reviewed UniProt entry under taxonomy_id 5693/5671/6183, so child taxa entered the parent (58 of 115 T. cruzi entries are taxid 353153, CL Brener), and giant-african-snail-spread's front was 96.66% iNaturalist, leaving 140 georeferenced points in BR/CO/EC and 7 fewer countries once that dataset was removed. lionfish-caribbean-invasion recorded null slope SD 0.0000 on both effort surfaces, and `decision_rules.front_advance_beyond_effort_formal_prereg` compared the rate with a constant. When the claim is a proteome, restrict the denominator to one named reference proteome and report child taxids as their own rows; rerun the headline with the dominant dataset removed, and rebuild any null until the no-effect slope SD in `result.json.sensitivity` is positive. You have followed this when that exclusion entry states the remaining n and a positive null SD, and UniProt EC/GO labels transferred across homologues are absent from the independent-triangulation slot.

### Align the finding's cohort, parser, and source with the endpoint
<!-- lesson: n_briefs=4 mean_score=8.5 first_seen=2026-10-16 status=active topic=identifiers -->
plddt-predicts-ligandability's key finding called 93.73 (n=9) the mean for a ChEMBL target cross-reference when the n=9 analysis label is the assay-filtered cohort; structure-coverage-shift's `re.search(r"belongs to the (.+?) family")` stops at the "family" inside "superfamily"; tcruzi-dark-tractable's 88 dark proteins are 0/88 with `chembl_targets` in `shortlist_full.json`; esm-embeddings-vs-identity replaced pre-registered ChEMBL protein classifications with Pfam labels from the same UniProt records. Name the cohort field that produced the n, parse the sentence that ends in "family" and does not end in "superfamily", store `n_unmapped` separately from any dark or negative class, and query the pre-registered source for the pre-registered label. You have followed this when the finding's cohort words match the analysis label, superfamily comments are absent from the family table, unmapped accessions are their own count, and `data.datasets` names ChEMBL protein classifications whenever `prereg.json` does.

### Cite verified papers, name the datasets, and regenerate the brief
<!-- lesson: n_briefs=4 mean_score=5.07 first_seen=2026-10-16 status=active topic=provenance/citation -->
citizen-science-share reached `status: completed` with `related_work` empty and `data.datasets` empty, and `render_brief` raised `KeyError: 'doi_display'` because that field was never set on the dataset dicts, so a fresh `--out` run produced no brief. sampling-gaps-latam failed the same citations check with zero verified DOIs. Call `search_works()` and keep at least three OpenAlex-verified peer-reviewed DOIs in `related_work`, cite each pulled source — for GBIF, the top contributing datasets — with name, version, and URL in `data.datasets`, set `doi_display` before rendering, and stamp `result.json.capsule = capsule(prereg_path=...)`. You have followed this when `.venv/bin/python briefs/<slug>/analysis.py --out briefs/<slug>` exits 0 and `validate_result` passes with those fields populated.

### Write prereg.json before the analysis and execute it verbatim
<!-- lesson: n_briefs=3 mean_score=6.1 first_seen=2026-10-16 status=active topic=preregistration -->
giant-african-snail-spread and sampling-gaps-latam both failed `prereg_fidelity` with no `prereg.json`. citizen-science-share's prereg hash feeda4ece1e0 did not match the capsule hash (None); sensitivity[0] was labelled "Event years 2019-2025" against `planned_sensitivity` "Alternative window 2019-2024", and 5 sensitivities were reported against 7 planned. Write the hypothesis, primary metric, decision rule, and the full `planned_sensitivity` list to `prereg.json` before any analysis code, stamp `capsule(prereg_path=...)`, and leave that file unchanged. You have followed this when the capsule hash equals the hash of `prereg.json` and every planned window and label has a `result.json.sensitivity` entry under that same label.

### Set every sensitivity holds flag from the numbers, then match the prose
<!-- lesson: n_briefs=3 mean_score=4.88 first_seen=2026-10-16 status=active topic=sensitivity -->
ai-biotech-convergence wrote that OpenAlex moved in the same direction as Europe PMC while OpenAlex went from 6.18% (2015) to 4.47% (2025) and Europe PMC went from 0.83% to 11.95%, and andean-hummingbird-elevation called the post-hoc band-matched shift (+96.1 m, CI [13.4, 158.0], n=25) the best available estimate while the evidence-class control on the same species and band is −59.5 m (CI [−123.0, 72.4], n=13). citizen-science-share left `holds` null on 5 entries and sampling-gaps-latam left it unset on 6. Set `sensitivity[].holds` to a JSON boolean from the stored comparison — interval against the null, or sign against the primary — and use "same direction" or "best estimate" only on a `holds: true` entry. You have followed this when every sensitivity entry has boolean `holds` and the sensitivity paragraph's direction matches that flag.

### Match every prose number, including confidence, to result.json
<!-- lesson: n_briefs=3 mean_score=6.0 first_seen=2026-10-16 status=active topic=prose/data-mismatch -->
latam-trial-share's `brief.md` states confidence 0.82 while `result.json` and `analysis.py` set 0.68 when the site-share interval lies below the population benchmark and 0.58 otherwise, and `number_provenance` found 4.89% and 5.10 in the prose with no stored value. The same brief calls industry Phase 3 inclusion of 25.67% about three times the 8.152% population share (25.667/8.152 = 3.15) under a one-country-per-trial reading of the 2,664 included industry Phase 3 registrations, Limitation 1 calls 3.99% a lower bound, and sampling-gaps-latam shipped no `brief.md`. Generate `brief.md` from `result.json` after the run, and store `confidence`, every fold, and any bound as fields before they appear in a sentence, with the Phase 3 fold computed on those 2,664 multi-country registrations. You have followed this when `number_provenance` passes and the confidence in the brief header equals `result.json["confidence"]`.

### Show the headline after dropping one record and one country
<!-- lesson: n_briefs=2 mean_score=7.75 first_seen=2026-10-16 status=active topic=other -->
giant-african-snail-spread's OLS slope on the cumulative maximum moved from 269.5 km/yr to 120.0 km/yr when one 1969 Colombia record was removed (scenario width 149.5), and andean-hummingbird-elevation kept a four-country title and `countries: [CO, EC, PE, BO]` when revised matching was estimable for CO at +3.2 m (CI [−92.0, 77.9]) and for EC at +305.8 m (CI [104.1, 410.5]) from 1 species and 21 records. For a cumulative-maximum or front slope, store a leave-one-record scenario width in `result.json.sensitivity` and set `holds` false when that width changes the decision. Restrict the title and the `countries` field to strata whose n is reported beside the estimate. You have followed this when the sensitivity entry states the scenario width and every country named in the title has a stratum n in `result.json`.

<!-- measured lessons are appended here by learn.py from docs/LESSONS_MEASURED.md -->
## An API that ignores your filter answers 200 with the wrong number (seen three times now)

ChEMBL's target endpoint ignored `target_organism=` and returned all 18,552 targets instead of 20.
NCBI's BioProject database ignores `[Affiliation]` and returns the `[All Fields]` count with an **empty**
`errorlist.fieldsnotfound`. In both cases the status was 200 and the number was plausible.

Ensembl is the third. A single typo in an option name — `target_speces=` for `target_species=` —
returns HTTP 200 with homologies across **209 species**, the entire unfiltered Compara set, which is
indistinguishable from a successful filtered call. InterPro ignores unknown parameters the same way.

**So: assert every exact-match filter against what came back.** `ChEMBL._assert_filter`,
`NCBI.search(assert_fields=True)`, `Ensembl.orthologues()` and `InterPro._assert_filter` all do this
now, and the pattern belongs in any new client. A filter you did not verify is a filter you did not
apply.

## An empty result is not always a negative result

Three ways to ask Ensembl for a *T. cruzi* ortholog fail differently: an out-of-division species name
gives HTTP 400, an unknown taxon id gives HTTP 400, and a **valid NCBI taxon whose genome is outside
the division gives HTTP 200 with `homologies: []`**. Only the third is dangerous, because it reads
exactly like "this gene has no ortholog there". Before reporting an absence, establish that the source
would have been able to show you the presence.

## A country name is also a species name

Counting records by country through free text is not counting a country. Entrez rewrites `Argentina`
into an `[Organism]` query because *Argentina* is a plant genus, and `Chile` is inflated by chilli-pepper
records with no rewrite to give it away: NCBI Assembly reports Chile 1110 against Brazil 157, which is
the opposite of these countries' genomics capacity. Prefer a structured country field (ENA's
`country=`), report the homonym-excluded count as a sensitivity analysis, and name the denominator as
"records whose free text mentions X" when that is what it is.


## A predicted monomer is not a crystallised dimer

`biotech.struct.pockets()` scans every chain it is given. AlphaFold DB serves a **monomer**; a PDB entry
is routinely a dimer or larger, and the interface between two chains is a large cavity that cannot exist
in the monomer. Measured on haemoglobin beta: the AlphaFold model's top cavity is 190.5 A^3, the whole
1HHO alpha/beta dimer gives 362.0 A^3 across 4 pockets, and chain B of that same entry alone gives
191.0 A^3 across 1 pocket — the monomer answer, to within 0.3%.

So comparing a prediction against an unrestricted experimental assembly compares two different
molecules, and manufactures a large apparent disagreement out of nothing. Pass `chain=` to restrict the
scan; `pockets()` now always reports `chains_scanned` and `n_chains_scanned` so the comparison cannot be
made silently. State in the brief which chain was used and why.

The general form of this lesson: **before reporting that two methods disagree, check that they were
given the same object.**


## Two proteins chosen by hand are a hypothesis, not a result

A hand check found that all 200 of human TP53's top STRING partners clear a curated-evidence threshold
while only 7 of 87 of *T. cruzi* cruzipain's do, and that looked like a clean measurement of where
experiments have and have not been done. A panel of 47 human and 25 *T. cruzi* proteins, same definition
and same threshold, put the two means within 2 percentage points of each other with an interval spanning
zero. Both extremes were real; neither was representative.

The failure mode is not cherry-picking in the dishonest sense — it is reaching for the *famous* example,
which is famous precisely because it is extreme. When a contrast between two named things looks
dramatic, the next step is the panel, not the write-up.


## The bootstrap does not work on a statistic that counts distinct things

`ntd-chemical-space-quality` reported a singleton-scaffold difference of 21.78 percentage points with a
document-block percentile interval of [-14.98, 21.65] — the estimate sits *outside* its own interval, and
the verifier failed it on `ci_coherence`. The interval is not merely mispaired. It is invalid.

Resampling blocks with replacement duplicates blocks, and a duplicated document's scaffold is no longer a
singleton. So the resampled singleton fraction is systematically far below the observed one. Simulated on
3,939 documents with a realistic long tail: observed 63.95%, bootstrap mean 37.66%, a bias of **-26.3
percentage points**, with the observed value outside the resulting 95% interval. The same applies to
species richness, distinct-target counts, unique-compound counts and every other statistic whose value
depends on how many items are *distinct*.

So: never attach a naive percentile bootstrap to a count-of-distinct statistic. Either report it without
an interval and say why, use a method built for it (a rarefaction or subsampling curve at fixed sample
size, or an estimator such as Chao1 with its own variance), or change the estimand to one the bootstrap
can handle — a proportion of records rather than a proportion of distinct scaffolds.

**The giveaway is in the verifier output:** an estimate outside its own interval almost never means the
interval is slightly off. It means the resampling scheme does not estimate that quantity.


## "We could not check" and "it is wrong" are different answers, and the gates must say which

`replicate()` recorded every non-zero exit from a brief's `analysis.py` as the diff `analysis.py failed
or produced no result.json`. That sentence then travelled to two audiences who could not question it:
the reviewers, who read it as a reproducibility defect, and the revising worker, who read it as an
instruction to find the bug.

Neither is true when the machine ran out of memory. A worker's ESM-2 panel took this four-core box to
zero available memory and 3 GB of swap; anything started into that is killed. A brief whose numbers
reproduce exactly would have been sent to hunt a defect that was not in its code — and since the
blocking set would not change between rounds, it would stall after two wasted revisions and sit there.

The verifier already states the general principle for citations: *"the DOI does not exist" and "we could
not check" must not collapse into the same answer.* Replication needed the same rule, so a kill with no
traceback is now `inconclusive`, contributes no diffs, and makes the cycle **defer** rather than accuse.

Two details carry most of the weight. A traceback beats a kill signal, because excusing a real error
would let an irreproducible brief through the gate, and that direction is far more costly than a wasted
retry. And a *timeout* stays a genuine diff — how long an analysis takes is a property of the analysis,
not of the box.

The same question is worth asking of every check you write: when it fails, is it reporting a fact about
the brief, or a fact about the machine it ran on?


## A gate at the wrong severity is not a gate

`result_freshness` fails a brief whose `analysis.py` is newer than its `result.json`, and its docstring
says plainly why it exists: a brief's stored numbers came from code that no longer existed, and
*"replication eventually caught it, but only after two reviewers had already scored numbers that no code
on disk produces, which is the expensive way to find out."*

It was registered as `major`. Majors do not withhold `passed`, and `cycle.judge()` only skips the reviews
when the verification fails — so the check ran, printed its warning, and the two reviews were bought
anyway. It had been doing nothing but logging for its entire existence, and it had no test, which is how
that survived.

When you add a check, the severity is part of the check. Write the test that asserts the brief is
actually blocked, not merely that the failure is reported.

## A 95% interval of zero width is not an interval

A brief reported precision-at-10 of 0 with `ci: "[0.000000, 0.000000] 95%"`. The point estimate was
honest — the top ten ranked molecules contained no true positives — but the interval claimed 95%
confidence that the true value is exactly zero, with no uncertainty at all, over n=962.

The bootstrap really did return the same value on every resample, and that is the whole problem: it is
the signature of the wrong resampling unit, not of certainty. Precision-at-k depends on the composition
of a ten-item list, and resampling 962 items almost never changes which ten rank highest, so the
statistic does not move and the interval collapses. It is the same trap as resampling a count of
distinct things, further down this page: when a bootstrap returns zero width, the answer is not "we are
certain", it is "this bootstrap is uninformative about this statistic".

What to write instead, in order of preference: an exact one-sided bound (at a boundary value like 0 or 1
the honest interval is always one-sided — a Clopper–Pearson upper limit, say); or a resample of the unit
the statistic actually varies over; or the point estimate with no interval, stating in `limitations` that
the bootstrap was degenerate and why. Any of those is publishable. `[0, 0] 95%` is not, and the verifier
now fails it as a **critical**, before either reviewer sees the brief.

## Parse a model's reply with a balanced match, never a greedy one

`re.search(r"\[.*\]", text, re.S)` looks like it extracts a JSON array. With `re.S` it is greedy, so
it actually spans from the first `[` in the reply to the last `]` anywhere in it. A model that writes
`As shown in [1], here are the results:` before its array, or `Caveats [none].` after it, produces a
match containing prose, and `json.loads` fails. The same applies to `{.*}` for an object.

This cost twelve hours of a planning loop that reported success and produced nothing. If you are pulling
structured data out of generated text, collect every *balanced* candidate, try them longest first, and
accept the first that parses to the shape you wanted — and when none does, record the reply tail
somewhere a human will see it, because the first question is always what the model actually said.

## A one-log potency difference is near the measurement noise, and the floor is now measurable

Two briefs here cut on a difference in pChEMBL — an activity cliff at `|Δ| >= 1.0`, a matched pair at the
same threshold — and both treated that difference as chemistry. Neither had a null, and one said so in
its own limitations: *"A one-unit pChEMBL gap sits near ordinary assay noise. Within-group replicate
spans are reported; they are not an inter-laboratory variance."*

`biotech.replicates` now measures that floor from ChEMBL itself: take every compound measured more than
once against the same target with the same `standard_type`, and ask how often two measurements of the
**same molecule** differ by at least the cut. On a six-human-target panel (69,340 rows, 5,875 groups):

| stratum | median \|Δ pChEMBL\| | ≥ 1 log |
|---|---|---|
| within one assay record | 0.07 | **10.62%** [9.05, 12.30] |
| across assays, one document | 0.27 | **22.11%** [19.67, 24.92] |
| across documents (inter-laboratory) | 0.47 | **24.25%** [22.20, 26.29] |

So roughly a quarter of *identical* compounds re-measured in two laboratories clear a 1-log cut on
experimental spread alone. The brief above reported cliff rates of 15.13%, 13.74% and 5.48% — all three
overlapping the matching within-assay floor, and the last one below it.

Three things follow, and they apply to any brief that touches potency.

**If you cut on a difference, measure your own floor and report the contrast, not the raw rate.** Use
the stratum that matches how your pairs are formed: same-assay pairs belong against `within_assay`,
not against the inter-laboratory figure. Measure it on *your* targets — the panel above is purified and
cell-based human targets, and a whole-organism phenotypic screen at `confidence_score` 1 has no reason
to share its noise. Then consider the cut itself: the floor falls to 12.73% at 1.5 log and 6.78% at 2.0,
and a cliff definition that does not clear its own noise floor is not a cliff definition.

**If you regress on potency, the label noise bounds the error you can achieve.** An RMSE of 0.2 log
units against labels carrying ~0.47 log of inter-laboratory spread is not a model that needs improving;
it is a model at the data's ceiling. Report the achievable floor beside the metric, or a reader cannot
tell a good model from an exhausted dataset. A *paired* comparison between two models is still valid —
the noise is in both arms — but the absolute number means nothing without the ceiling.

**Never subtract the floor from a single measurement.** It bounds the false-positive rate of a call
across a set. It folds genuine assay-format differences in with transcription error, and neither is a
correction you can apply to one pair.

One trap inside the trap, because it moves the answer by a factor of 2.73 in the flattering direction:
ChEMBL re-deposits one measurement under two `document_chembl_id`s, so a naive "inter-laboratory"
comparison is mostly the same number entered twice. Unfiltered, the panel's median |Δ| is 0.0000 with
52.9% exact ties and a 1-log rate of 8.87%; dropping rows flagged `potential_duplicate` gives 0.4700,
4.3% and 24.25%. `replicate_groups` drops them by default and reports the count — but if you ever compute
this yourself, that filter is the difference between a floor and a reassuring artifact.



## A parameter nobody validated is a number nobody measured

The silent-filter trap is not only an API property. `lib/biotech/stats.py` holds the primitives every
brief's uncertainty comes from, and until 2026-10-17 not one of them validated its own arguments.
Measured on that code, `k=5, n=20`:

| call | returned |
|---|---|
| `wilson_ci(conf=1.5)` | `(0.0, 1.0)` labelled "Wilson score 150% CI" |
| `wilson_ci(conf=0.0)` | `(0.25, 0.25)` — a **zero-width** interval |
| `wilson_ci(conf=-1.0)` | `(0.0, 1.0)` labelled "Wilson score -100% CI" |
| `wilson_ci(conf=0.999999)` | labelled "Wilson score 99% CI" |
| `bootstrap_ci(n_boot=0)` | `(nan, nan)`, note "no valid bootstrap replicates" |
| `permutation_test(n_perm=0)` | `p_value: 1.0` |
| `benjamini_hochberg(alpha=1.5)` | every hypothesis rejected |

The mechanism behind the first three is worth knowing because it recurs: `norm.ppf(1.25)` is NaN, and
**every NaN comparison is False**, so `max(0.0, NaN)` returns `0.0` and `min(1.0, NaN)` returns `1.0`.
The two clamps that exist to keep a Wilson interval inside `[0, 1]` silently widened it to the entire
support. A clamp is not a validation; it is a way of losing the evidence that something was wrong.

Three readings generalise beyond this file.

* **A zero-width interval can come out of the primitive, not just out of a degenerate bootstrap.**
  `conf=0` is a one-character typo away from `conf=0.95` on a keyboard.
* **A label built with `int()` lies by truncation.** "99% CI" for `conf=0.999999` claims less precision
  than was asked for, which a reviewer cannot detect from the brief.
* **An error message that blames the caller's data for the caller's parameter sends the fix to the
  wrong place.** The `n_boot=0` note said "no valid bootstrap replicates", which describes a statistic
  undefined on resamples — a real condition this code reports elsewhere. Here there were no resamples
  because none were requested.

All seven now raise `ValueError` naming the parameter and the value. The boundary stays open where it
is meaningful: `n_boot=1` is useless but legitimate, and it must not raise.

## A loop that ends by being killed abandons its claims

`bio-sweep.service` is a `Type=oneshot` on a five-minute timer with `TimeoutStartSec=90min`. At
06:00 on 2026-10-17 it reached that timeout and systemd logged:

```
bio-sweep.service: start operation timed out. Terminating.
bio-sweep.service: Failed to kill control group /user.slice/.../bio-sweep.service, ignoring: Invalid argument
bio-sweep.service: Unit process 965751 (MainThread) remains running after unit stopped
bio-sweep.service: Unit process 956558 (MainThread) remains running after unit stopped
bio-sweep.service: Consumed 47min 51.236s CPU time, 3.3G memory peak, 1.1G memory swap peak
```

Two `finalize()` threads outlived their own service, each still holding a brief claimed in a transient
status. The orphan-status reaper that recovers those briefs 60 minutes later was written for a cycle
killed by the OOM killer — but it had been cleaning up after this instead: a scheduled kill that was
only necessary because nothing in the loop stopped on its own.

A long-running loop under a timer therefore needs its own deadline, set below the unit's timeout, and
that deadline must leave room for the longest stage the loop can **start**. For this sweep that stage
is replication, which re-runs a brief's `analysis.py` with `timeout_min=30, attempts=2` — an hour.

The tempting shortcut is the dangerous one. Shortening the replication budget so more briefs fit in a
pass would have been a two-line change, and `replicate()` records a timeout as
`diffs: ["replication timed out"]` with `inconclusive: False` — deliberately, because an analysis that
cannot finish in half an hour is a real property of the brief. Cutting that budget for a scheduling
reason would publish a scheduling constraint as a scientific verdict and send a worker to fix a defect
that does not exist. **The schedule gives way to the measurement, never the other way round.**

## Backpressure that proceeds anyway is a delay, not backpressure

The same `finalize()` waited for agent headroom before dispatching a revision, bounded at ten minutes,
and then dispatched **regardless** — the bound was written as a kindness, so that a brief whose gates
were already paid for would not be stranded on a busy box. Measured at 07:10 on 2026-10-17, with the
wait in place: six briefs held `revising` against three live agents, load average 9.3 on four cores,
and 1.5 GB available against the 1.8 GB floor `has_headroom()` exists to defend. Every one of them had
waited out its ten minutes and started anyway.

A queue is the thing that makes refusing safe. `revise` is a status the next sweep picks up five
minutes later, and the gate results already paid for are recorded on the task, so handing the brief
back costs a five-minute delay and nothing else. Two details make the refusal correct rather than a
livelock:

* The revision count is incremented **after** the wait succeeds. Incrementing before it meant each
  postponement charged one of `MAX_REVISIONS` for a round that never ran — three postponements and a
  brief is out of revisions without a single agent having been dispatched.
* The release is a compare-and-set out of the transient status, not a blind write, so a postponing
  process cannot stomp whatever claimed the brief in the meantime.

## A gate that could not run has not passed

Four separate checks in this repository counted an unrunnable check as a passed one, and the pattern is
the same every time: the code asks "can I check this?", finds it cannot, and falls through to the branch
that means "nothing wrong here".

* `latam.openalex.verify_citations` began `ok = (not a) or (overlap >= 0.3)`, where `a` is the set of
  long words in the **claimed** title. A title with no comparable words made the check unrunnable, and
  the citation verified. A real DOI is trivial to find; the title beside it was then unchecked.
* `review.dual_review` averaged the scores it received. When one of two reviewers returned no valid
  JSON — ordinarily a model quota failure — the merged score was one model's score alone, so a ten from
  one reviewer accepted the brief.
* `biotech.ml.metric` and `ml.coverage` returned NaN on an empty test set. A split with one scaffold,
  one cluster, or a time cut outside the data produces `n_test: 0`, and **every NaN comparison is
  False**, so a caller's `if coverage < target: warn` passed silently.
* `biotech.chem.activity_cliffs` returns `cliff_fraction: NaN` when nothing clears the similarity
  threshold — same NaN, same silence.

The fix in each case is to make the unrunnable case its own answer: `unverified` with a reason that says
the title could not be compared; `withheld` with the count of reviews that came back; a raise naming the
empty test set; an `empty_reason` field. **The reason has to be reported in a field the caller is
reading anyway**, because a reason nobody reads is the same as no reason.

One corollary worth stating separately: when a check is withheld rather than failed, the system must not
then act as if it failed. Withholding acceptance came back as `revise`, which would have sent a 45–60
minute revision agent to fix a brief whose only problem was that a reviewer did not run. Deferring for a
later pass is the honest response, bounded so a persistent shortage says "this needs a reviewer model"
instead of bouncing for ever.

## An identifier that resolves is not an identifier that is right

`bio.regions.NTD["schistosomiasis"]["efo"]` was `MONDO_0018870`. That id resolves, answers, and returns
**664 associated targets — for "arterial calcification of infancy"**. The query succeeds, the rows are
plausible, and a brief would have published target associations for an unrelated genetic disorder under
the name Schistosomiasis. Nothing in a pipeline can catch that: there is no error, no empty result and
no filter to assert.

What catches it is checking the identifier in **both directions**. Asserting the id against a label we
wrote ourselves is circular — "arterial calcification of infancy" matches a recorded label of "arterial
calcification of infancy" perfectly. So the test also searches the ontology for the *disease name* and
requires the recorded id among the hits, which is what found it, and which tolerates a preferred name
that is a legitimate synonym (Chagas disease is "American trypanosomiasis" in the ontology).

The same check over the rest of that file found every taxid and proteome id correct, and one thing worth
recording rather than fixing: a reference proteome may be a strain of its species. T. cruzi is taxon
5693 while `UP000002296` is taxon 353153, strain CL Brener. Filter UniProt by the proteome; never join
the two on a taxon id. STRING performs the same substitution for `species=5693`.

## A shared mutable flag describes the last thing that happened

`ChEMBL.truncated` is set by every paged pull, and a composite method makes more than one.
`activities_with_assay` pulls the activities — possibly capped — and then the assays, which almost never
are, so the flag read False by the time the caller saw it. Measured:
`activities(target_organism='Trypanosoma cruzi', max_records=50)` leaves `truncated` True, and the same
arguments through `activities_with_assay` leave it False. Every bioactivity brief pulls with a cap, so a
count of what was asked for was being published as a count of what exists.

The flag was not wrong about what it describes; it was answering a different question from the one the
caller was asking. Three ways out, in order of preference: return the fact in the call's own return value
(`info["truncated"]`), keep a log the caller can interrogate afterwards (`truncation_report()`), and only
then a client-level flag — and leave that flag's meaning alone rather than quietly redefining it, because
somebody is already reading it.

The same shape recurs wherever one object serves several calls. `PDB.search_uniprot` dropped RCSB's
`total_count` and returned the first `rows` entries: EGFR has 393 and the default call returns 100, so
"how many structures exist for this target" silently became "100" for every well-studied protein.

## The guard on self-modification cannot depend on the state of the index

`capability.build()` is the only thing stopping the improvement loop from editing its own checks, and it
was enforced with `git status --porcelain <protected paths>`. `bio-sweep` commits with `git add -A` every
five minutes. So a commit landing between the builder's edit and the check — or a builder that committed,
which it is told not to do and nothing stopped — made `git status` clean, the guard saw nothing, and the
modification stood. The revert was `git checkout -- <paths>`, which in that case would have restored the
committed modification.

Every protected file is now hashed before the builder runs and compared afterwards, and a violation is
reverted from the recorded bytes. The test asserts the detection with `subprocess.check_output` replaced
by something that raises, so the hash path is proved to need no git at all.

And what was protected was an enumerated handful — eight files. Every gate added after that list was
written was unprotected on the day it was written: the sweep's deadline, the orphan reaper, the
compare-and-set claim, the model routing and the review merge. It is now the whole of `orchestrator/`,
globbed rather than listed, plus the worker contract and the standards documents: 20 files. **A list of
things to protect, maintained by hand, protects the things somebody remembered.**

## A guard whose reference measurement is missing must not conclude "no problem"

Two guards written *today specifically to close a dropped-filter defect* failed open, in the same
syntactic shape, in two different modules. Both put the evidence and the test in one boolean expression,
so the absence of evidence collapsed into the "nothing wrong" branch.

```python
# bio/tritrypdb.py — the guard that catches a dropped organism filter
filter_applied = not (n is not None and db_total and n > db_total)
# db_total is the size of all of UniProtKB. If that measurement is missing (no x-total-results
# header on the `*` query) or zero, `and db_total` is false, the whole expression is True, and
# organism_coverage(185431) with the filter dropped publishes found=True, status="measured",
# n_entries=335,391,332, frac_with_phenotype=0.0 — the original defect, verbatim.

# biotech/screening.py — the guard that catches a capped pull
truncated = bool(getattr(pc, "truncated", False))
# A client that caps its own pull and exposes no `truncated` attribute is read as reporting a
# COMPLETE screening record, so every rate taken over its prefix is published as a rate over the
# deposit.
```

The fix in both is the same: three states, not two. `True`, `False`, and *unknown* — and unknown is
reported, never assumed. `organism_coverage` grew a `uniprot_db_total_unavailable` status that reports
nothing as measured, because the dropped-filter test is the one thing separating a measurement from an
unfiltered count. `assay_table` grew `truncation_unknown`, withholding the rows and saying that a rate
over them would be a rate over an unknown denominator.

Two refinements that keep the guard from becoming a tax:

* **Fire only where the ambiguity is real.** Fewer rows than the cap cannot be a prefix of it, so a
  client with no truncation oracle still works for every pull that came back short — which is most of
  them, and keeps an injected client usable.
* **Gate the verdict, not the lookup.** `organism_coverage` still probes the taxonomy on every call,
  because the taxon's *name* does not depend on whether the filter worked: "organism_id:185431 is
  T. brucei TREU927 and the filter was dropped" beats a dropped filter with no name. What is gated is
  treating a falsy answer as *evidence of absence* — and that now also requires a control taxon to
  still resolve, because a client or an endpoint that resolves nothing cannot prove that one particular
  taxon is missing.

Both of these were written by careful engineers, under instructions that named this exact defect class,
in the same hour. `X and Y` where `Y` is the reference measurement is worth grepping for.

## A count that could not be read is not a count of zero

Four clients, one line each, all the same:

```python
lib/bio/chembl.py   (body or {}).get("page_meta", {}).get("total_count", 0)
lib/bio/lit.py      (body or {}).get("hitCount", 0)
lib/bio/trials.py   (body or {}).get("totalCount", 0)
lib/bio/ncbi.py     int(res.get("count", 0))
```

A 204, a 404, or a 200 whose body lacks the field, becomes **zero records**. These are the counts a
brief publishes as denominators, and no gate downstream can tell a real zero from an invented one:
there is no error, no empty list, no filter to assert against. For Europe PMC the invented zero reads
as "nothing has been published" — the dangerous direction that client is already documented for,
reachable here without even a typo. For ClinicalTrials.gov it is "no trials are registered". For NCBI,
whose whole trap is that Entrez answers a dropped field tag with HTTP 200, it is indistinguishable from
a real absence of records.

In every one of the four a genuine zero is a real zero *from the service*: ChEMBL answers an absent
target with `page_meta: {"total_count": 0}`, Europe PMC answers an unmatchable phrase with
`hitCount: 0`, the trial registry with `totalCount: 0`, Entrez with `count: "0"`. So refusing the
unreadable case costs nothing at all — it is the one case where the number was never there.

**The general form, and the reason this is worth a lesson of its own:** `.get(field, <neutral value>)`
on a measurement is a fails-open guard wearing different clothes. `0` for a count, `False` for a flag,
`[]` for a record set, `{}` for a metadata block — each turns "no answer" into the most reassuring
answer available. The ones that matter are the fields a brief publishes or branches on; the fix is
always to make the unreadable case its own answer and then to check what a *real* zero looks like, so
the refusal costs nothing.

These four were found by grepping, in modules I had each read closely the same day. So was a fifth, in
a field I had written myself eight commits earlier while fixing this exact class elsewhere
(`bool(total is not None and len(ids) < total)` in `bio.targets`, where a body with no `total_count`
made a full page read as complete). Reading does not find this; the shape is too ordinary. Grep for
`, 0)`, `, False)`, `or 0`, `bool(getattr(` and `X and Y` where Y is the reference measurement.

## What `confidence_score >= 8` costs a parasite dataset, and a capped pull that nearly misreported it

AGENTS.md has long warned that `confidence_score` describes target *assignment* and not data quality,
and that "filtering a phenotypic dataset on `confidence_score >= 8` deletes it entirely". That warning
now has a number, reachable because the activities whose **assay** was performed on an organism are
reachable at all (`chembl.activities_for_assay_organism`, built 2026-10-17 from a reported gap: the
activity endpoint cannot filter on `assay_organism` because an activity row does not carry the field).

Measured on ChEMBL 36, *Trypanosoma cruzi*: **4,384 assays → 1,309 with pchembl-bearing activity →
44,248 activities**. Of those, 41,866 are functional and 2,382 binding — 94.6% phenotypic — and the
confidence distribution is 32,251 at 9, 738 at 8, **10,654 at 1 and 605 at 0**. So
`confidence_score >= 8` discards **11,259 rows, 25.4% of everything measured on the parasite**, and
`target_organism` is no substitute: on a 50-assay slice, 97 of 334 rows are *Homo sapiens* and 44 carry
no target organism at all, because an assay performed on the parasite can have its activity assigned
elsewhere or not assigned.

**And the first version of that measurement was wrong, by my own truncation defect.** The initial run
used a per-batch record cap of `max(1000, len(chunk) * 200)`; one batch of fifty assays exceeded it, so
rows were dropped and the figure came out as **47.6% of 23,528** instead of 25.4% of 44,248 — nearly
double, because the capped batches lost high-confidence rows disproportionately. What caught it was the
`n_activity_batches_capped` counter added in the same hour for exactly this reason. Two things follow.
A capped pull does not bias a proportion *neutrally*: it biases it by whatever the archive's ordering
correlates with, which here was the thing being measured. And a flag reporting truncation is worth
having even when you are the one writing the code that reads it — especially then, because you will
trust your own pull.

## A harness failure recorded as a reproducibility failure, and what it cost

`scaffold-promiscuity-confound` carried `replication.ok: false` with the diff
`"analysis.py failed or produced no result.json"`. That record is the strongest negative verdict this
system issues: a brief whose numbers do not come out of its own code cannot be accepted, and — since the
paper layer only quotes briefs with `verification.passed` and `replication.ok` both true — it cannot be
cited by any manuscript either. The brief sat blocked on it.

The stderr said what actually happened:
`FileNotFoundError: briefs/scaffold-promiscuity-confound/_replication/prereg.json`. `replicate.py` built
the sandbox as `_replication/` containing only `figures/`, while the analysis reads its own
pre-registration as `out / "prereg.json"` — which is *correct*, because the sanctioned reproducibility
command in AGENTS.md is `analysis.py --out briefs/<slug>`, where `out` **is** the brief directory.
Replication is the only caller that points `--out` somewhere else, so it was the only caller that broke.
**18 of 45 analyses in this repo read `prereg.json` that way.** Re-run by hand with the file seeded, the
brief exits 0 in 170 s and `diff_results(stored, fresh) == []`: it replicates exactly.

Three things worth carrying forward.

**A gate that reports the wrong cause is worse than a gate that does not fire.** The record did not say
"the harness could not start your script"; it said the brief does not reproduce. The next revision round
would have been spent hunting non-determinism that was never there — and a revision costs a 45-to-60
minute research agent. When a replication fails, read `stderr_tail` before `diffs`: an exception inside
the first second of the run is a different kind of event from numbers that came out different.

**A sandbox has to carry the inputs the contract promises.** `seed_inputs` now copies the brief's declared
inputs (`prereg.json`, `task.md`) and records what it copied in `seeded_inputs`. `result.json` is
deliberately *not* among them: seeding it would let a script that writes nothing be diffed against the
stored result and pass, which inverts the entire point of replication. The test that matters asserts the
absence, not the presence.

**The inverse of the fails-open shape is equally expensive.** Elsewhere in this file the recurring defect
is a check that cannot fire looking exactly like a check that passes. Here a check that could not *run*
looked exactly like a check that failed — and because this one blocks rather than waves through, it is
cheap to notice and easy to misread as science. A diagnostic written while chasing it made the same
mistake in miniature: it read `check["ok"]` where the field is `check["passed"]`, so every check in four
briefs' verification records printed as failing, with `None` for the reason. Four briefs looked
catastrophically broken for about a minute. If every item in a report says the same thing, suspect the
reader before the reported.
