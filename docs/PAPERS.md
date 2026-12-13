# Papers — composing manuscripts from verified briefs

A brief is one pre-registered measurement behind three gates: a deterministic verifier, an independent
replication, and two adversarial reviewers. A paper is a claim built from several briefs, and it is a
different artifact — it needs a literature position, a mechanism that the separate measurements agree on,
and a length and format a journal will take.

Composition introduces failure modes a single brief cannot have, which is why there is a paper gate as
well as a brief gate:

* a number typed into prose stays correct only until the brief it came from is re-run
* citations pooled from several briefs arrive under different spellings, and one brief may have cited a
  DOI that never verified
* two briefs can report the same quantity at different values
* a brief can be listed as evidence and never actually used, which inflates the apparent evidence base

## The rule

**A number may never be typed into a manuscript.** Prose carries tokens and the resolver substitutes
from the live `result.json` at build time:

```
Coverage reached {{v structure-coverage-shift/0 |.1f}}% ({{ci structure-coverage-shift/0 |.1f}})
over {{n structure-coverage-shift/0}} reviewed proteins.
```

Token kinds: `v` (value), `ci` (interval), `n` (sample size), `claim`, `unit`, `method`, `effect`.
The reference is `slug/index` into that brief's `key_findings`, and `|<spec>` is a Python format spec.

This is the brief verifier's `no_hardcoded_results` rule one level up. It is not a style preference: the
briefs are re-run continuously, and a typed number becomes wrong silently, in a PDF, under our names.

Three guarantees, each with a test in `tests/test_paper.py` that has been seen to fail:

1. **Fails closed.** An unresolvable token raises. It never renders as an empty string, a zero, or its
   own source text.
2. **An ungated brief cannot contribute a fact.** Verification and replication are checked at resolve
   time, so a brief that failed its own verifier cannot reach a manuscript through this door.
   `require_replication: false` in `paper.json` relaxes the second, and the paper must then say so.
3. **Position is pinned to content.** `slug/3` indexes a list that a re-run may reorder, so
   `facts.lock.json` stores the sha256 of the claim text the sentence was written about. If the brief is
   re-run and its findings move, the build fails rather than quietly reprinting an old number or
   acquiring a new one.

## Layout

```
papers/<slug>/paper.json        hand-written: title, authors, abstract, contributing briefs, venue
papers/<slug>/manuscript.md     hand-written: the prose, carrying fact tokens
papers/<slug>/build/            GENERATED -- never hand-edit
    main.tex  references.bib  preview.html  figures/
    facts.lock.json  verification.json  provenance.json
```

No LaTeX or pandoc is installed here, so nothing compiles a PDF; the build emits `.tex` and `.bib`,
which is the submission artifact for arXiv and most journals anyway, plus HTML so the text is readable
now.

## Commands

```
PYTHONPATH=lib .venv/bin/python -m paper.cli candidates   # which briefs are quotable, and why not
PYTHONPATH=lib .venv/bin/python -m paper.cli list         # the registry with gate status
PYTHONPATH=lib .venv/bin/python -m paper.cli build [slug] # build one or all; prints failing checks
PYTHONPATH=lib .venv/bin/python -m paper.cli pdf [slug]   # tectonic -> build/<slug>.pdf; gated papers only
PYTHONPATH=lib .venv/bin/python -m paper.cli verify <slug>
PYTHONPATH=lib .venv/bin/python -m paper.cli rank --by score|evidence|built
PYTHONPATH=lib .venv/bin/python -m paper.cli index --out papers/index.html
```

## Ranking: score and date

`rank` and the `index` page both order the registry by one of two keys, computed in `paper/evidence.py`
from the briefs' own `review.json` / `review2.json` and `result.json`:

* **score** — the mean, over a paper's contributing briefs, of the two adversarial reviewers' rubric
  totals (five dimensions at 0–2 each, so 0–10; docs/METHODS.md §8). It scores the **briefs**. No
  reviewer has read a manuscript, and the page says so.
* **evidence** — the most recent contributing measurement, from each brief's `capsule.run_at`. Not a
  publication date: nothing here has been submitted anywhere. `built` is a third key, the manuscript's
  own last build.

Three rules keep the ranking honest, each with a test that has been seen to fail:

1. **An absent measurement is never a zero.** A brief with no review has `score: None`, and a paper whose
   briefs are all unreviewed is listed out of the ranking under its own heading. If either became `0.0`
   it would sort exactly where a brief two reviewers rejected sits, and "best scoring" would silently be
   a ranking of review coverage.
2. **Coverage is printed on the face of the row.** `n_scored/n_briefs`, because a mean of 8.5 over two of
   six briefs is not the claim 8.5 over six of six.
3. **Reviewer disagreement is printed beside the mean.** With one reviewer, `spread` is `None`, not 0 —
   zero would assert an agreement nobody tested. The widest disagreement measured in this corpus is 9 of
   10, on `antiparasitic-frequent-hitters` (one reject at 0, one accept at 8), so a mean can be an average
   of two incompatible readings; a row carrying one is flagged.

A score outside 0–10, a non-integer, a boolean, or a review file with no `score` field is refused rather
than coerced, and the refusal is recorded — `True` would otherwise read as 1 of 10.

## Manuscript syntax

Markdown restricted to what a paper needs, plus three extensions.

| Construct | Written as |
|---|---|
| Section / subsection | `## Results` / `### Cohort` (depth is relative to the shallowest level used) |
| Fact | `{{v slug/0 |.2f}}`, `{{ci slug/0 |.2f}}`, `{{n slug/0}}` |
| Value outside `key_findings` | `{{at slug:data.provenance.n_unmapped |.0f}}` — any numeric leaf of the brief's `result.json`; list indices are path segments |
| Citation | `[@jumper2021highly]`, or `[@a2020x; @b2021y]` |
| Figure | `![Caption.](slug/figure.png){width=0.86}` — resolved against contributing briefs' `figures/` |
| Table | pipe table, optionally followed by `Table: caption.` |
| Emphasis / code / math | `**bold**`, `*italic*`, `` `code` ``, `$math$` (math passes through untouched) |

Citation keys come from the generated bibliography, which pools every brief's `related_work`, dedupes on
DOI and reads each brief's own `citations` verdict from its `verification.json`. To cite something new,
add it to a contributing brief's `related_work` — never to the `.bib`, which is generated.

A figure named bare (`fig1_roc.png`) is searched across contributing briefs and **refused if ambiguous**,
because two briefs here really do both have a `fig1_roc.png`. Qualify it as `slug/fig1_roc.png`.

## The fourteen checks

Severities follow the brief verifier: **critical** blocks, **major** must be answered in the text,
**minor** is advisory.

| Check | Severity | Fails when |
|---|---|---|
| `brief_gates` | critical | a contributing brief did not pass its verifier or replication |
| `unresolved_tokens` | critical | a `{{...}}` survives into the output (unknown kind, malformed reference) |
| `typed_results` | critical | a literal in the prose equals a brief's key-finding value or sample size, or (at three or more decimal places) any value stored in the brief |
| `literals_audit` | major | an allowlisted literal equals a value stored in a contributing brief and carries no stated `reason` |
| `fact_lock` | critical | a token now resolves to a different finding than at the last accepted build |
| `fact_drift` | major | a quoted number changed since the last accepted build; re-read, then `--accept-drift` |
| `citation_keys` | critical | a `\cite` key has no bibliography entry |
| `citation_verified` | critical | a cited DOI failed OpenAlex verification |
| `figures_exist` | critical | a referenced figure is missing or under 1 KiB (a blank plot) |
| `no_mojibake` | critical | U+FFFD survives into the rendered output |
| `abstract_uncertainty` | major | the abstract carries no interval — it is the part that gets quoted |
| `briefs_used` | major | a brief is listed as contributing but never quoted |
| `claim_consistency` | major | two *different* briefs report one quantity more than 10% apart |
| `section_completeness` | minor | a required section heading is absent |

`literals_allowed` in `paper.json` exempts a literal from `typed_results`. It is for numbers that are
genuinely prose — the `95` in "95% CI", a protocol code, a rubric bound, a design threshold, a figure
quoted from a cited paper — and **it locks nothing**, so it must never carry a measurement. An entry is
either a bare string or `{"literal": "21", "reason": "judge count in a cited study"}`; `literals_audit`
flags any bare entry that equals a value stored in a contributing brief, and a stated reason is the
answer that clears it. A reason is a claim about the literal's context and should be checked against the
prose, not stamped in bulk. An entry the prose never uses is a latent escape hatch and should be removed.

**If the number is a measurement, it is a token.** Before `{{at ...}}` existed, a value outside
`key_findings` — a sensitivity result, a provenance count, a per-stratum rate — could not be resolved, so
authors typed it and allowlisted it, and three papers did. Those values are now reachable by path and are
locked on the value they render: a re-run that moves one fails the build and asks a human to re-read the
sentence, because there is no claim text behind a path to confirm the sentence still describes it.

`no_mojibake` was added after a publish refused a page: OpenAlex serves the venue of
`10.24875/ric.20003239` as `Revista de investigaci\ufffdn Cl\ufffdnica`, and the bibliography printed it
into `references.bib`. The damage is in the service's own record — `primary_location.source.display_name`
carries it verbatim — not in our decoding. U+FFFD is what a decoder writes once a character is already
lost, so it can never be the intended text and cannot be repaired without inventing one. `bib.py` now
refuses such a venue, cites the work as `@misc` by DOI, and counts it in `n_venue_corrupt`, kept apart
from `n_venue_unresolved` because a corrupt record will not fix itself on a re-run. The gate check is the
backstop for every other path the same character can arrive by — a title, an author name, a brief's own
prose — and it fails only on a character actually present in the output, never on a venue already refused.

## Traps measured in this code

Five defects were found by the mutation tests in `tests/test_paper.py`, and all five were the fails-open
shape — a check that cannot fire looks exactly like a check that passes.

* **The fact lock was write-only, and the central guarantee of this layer was untrue.** `build_paper`
  wrote `facts.lock.json` on every build and nothing ever read it; `fact_lock` re-checked the lock it had
  just resolved, so it compared each brief with itself and could not fail. "A re-run that reorders
  findings fails the build" was false from the start. It survived because every piece had a unit test —
  one even passed a stale lock straight into `verify()`, a route the real build never took — and nothing
  tested the wiring. Now each build compares against the last *accepted* lock: a token resolving to a
  different finding fails `fact_lock` (critical); a quoted number that changed under its sentence fails
  `fact_drift` (major) until a human re-reads it and rebuilds with `--accept-drift`; and while drift is
  unaccepted the old baseline stays on disk, with the fresh resolution in `facts.lock.pending.json`, so
  drift cannot heal itself on the next build. The tests that prove it go through `build_paper` itself.

* **`unresolved_tokens` searched the escaped LaTeX for a bare `{{`.** `tex_escape` turns `{` into `\{`,
  so the pattern it looked for was one the renderer guarantees is absent. The check could never fire.
* **`typed_results` skipped every integer below 1900** as "prose, not a result", which exempted exactly
  the sample sizes a paper quotes: `266 proteins` sailed through. Integers are now checked, and what
  keeps ordinary prose quiet is that a literal must *match* a measured value, and that values at or
  below 20 are not matched at all.
* **An explicit `verified: false` on a citation was never honoured.** It fell through to the brief's
  gate, and when the brief carried no citations check it came back `unchecked` — so a DOI a brief had
  already recorded as unfindable was admitted to the bibliography as merely unverified.
* **`tex_escape` escaped the braces of its own `\textbackslash{}` replacement**, so a backslash in body
  text rendered as the literal text `\textbackslash\{\}`.
* **The bibliography's venue report described the resolution attempt, not the bibliography.** With
  `resolve_venues=False` it reported zero unresolved venues while emitting `@misc` for every one.

Three more, found by reading the output rather than by a test:

* **`related_work[].verified` is written by one brief in thirty-four.** Reading it reported all the
  others' verified DOIs as unchecked — the absence of a flag reading as the absence of a check. The
  authoritative verdict is the `citations` check inside `verification.json`.
* **A fact must not contain markup.** `_ci_text` emitted `95\%` and the renderer then escaped the
  backslash, printing `95\textbackslash{}\%`. Facts render plain text; escaping is the renderer's job.
* **Heading depth is relative.** A manuscript whose top-level sections are `##` — the usual shape, since
  `#` would duplicate the title held in metadata — rendered every section as `\subsection`, so the paper
  had no sections at all.
* **TeX drops content and still writes a PDF.** Under pdfTeX's T1 Latin Modern every character outside
  Latin-1 — π and κ in the agreement statistics, em dashes, U+2212, "Ž" in an author name — was dropped
  with a log warning. The PDF is built with tectonic (XeTeX) in Libertinus, code in DejaVu Sans Mono
  (Libertinus Mono has no Δ, which the first all-papers compile caught), and `paper/pdf.py` fails on
  any missing glyph, undefined citation or reference, or missing figure in the log. The site links a
  PDF only when it is newer than its `main.tex`.
* **A string is iterable.** Some briefs write `authors` as one string, and the BibTeX writer joined its
  characters: "Carolina Borsoi Moraes" shipped as `C and a and r and o and ...`, keyed `c2014...`, in
  three papers, through every check. `bib.author_list` parses every shape seen in the corpus, and the
  author list is then replaced by the OpenAlex record for the verified DOI — brief strings were also
  truncated mid-surname. Titles are double-braced so the style does not print "the chembl database".

And one in the package itself: `from .verify import verify` in `__init__.py` shadowed `paper.verify` the
module, so `from paper import verify` handed back a function. It is exported as `verify_paper`.

## Registry

`papers/*/paper.json` carries a `stage`:

| Stage | Meaning |
|---|---|
| `needs-brief` | no pre-registered brief measures this yet; the paper cannot quote anything |
| `blocked` | contributing briefs exist but fail their own gates; `blocked_on` names them |
| `planned` | briefs are quotable, manuscript not written |
| `drafting` | manuscript builds and passes the gate |

Setting a paper's authors is manual and deliberately not defaulted: every registry entry ships with a
`PLACEHOLDER` author so that an unset author block is visible in the output rather than silently
attributing the work to nobody.
