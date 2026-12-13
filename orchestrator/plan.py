#!/usr/bin/env python3
"""Top up the backlog with new, concrete, answerable research questions.

  plan.py ensure --min-pending 4 [--model M]
  plan.py propose N [--model M]
"""
import argparse, json, re, sys
from common import *  # noqa

PROMPT = """You are the planning agent of an autonomous system for AI-driven scientific discovery in Latin America.
The domain is **biotech**: therapeutics, diagnostics, target informatics, the clinical-research landscape, and
population genomics, using public data only. Working directory: {repo}. Read AGENTS.md,
docs/BIOTECH_STRATEGY.md (which sources work and the traps in each) and queue/backlog.json (existing
questions, status and review scores; read a couple of briefs/*/review.json to see what reviewers punish).

Propose {n} NEW research questions that are:
  * answerable TODAY in <35 min by one agent using only the public APIs wrapped in lib/bio
    (ChEMBL, ClinicalTrials.gov v2, UniProt, AlphaFold, RCSB PDB, Open Targets, gnomAD, GWAS Catalog,
    Europe PMC, WHO GHO) plus OpenAlex. No credentials, no bulk downloads, no wet-lab work;
  * specific and falsifiable, with a named denominator or comparator that controls for record bias,
    a natural sensitivity analysis, and a second source the headline can be triangulated against;
  * useful for the region (neglected tropical disease therapeutics, trial equity, target tractability,
    pharmacogenomics, diagnostics, research capacity);
  * not duplicates of existing slugs/questions.
Mix the three tractable classes: landscape/equity, target & compound informatics, genomic representation.

SCOPE GUARD: propose only questions about public, aggregate, de-identified data aimed at therapeutics,
diagnostics, public-health measurement or research capacity. Never propose anything involving patient-level
records, laboratory protocols, or the properties or enhancement of harmful biological agents.

Reply with ONLY a JSON array (no prose, no code fences) of objects:
{{"slug": "kebab-case-unique", "title": "...", "question": "one falsifiable question", "why": "2 sentences",
 "approach": "concrete data pulls naming the lib/bio client and filters + method + record-bias control + triangulation + sensitivity",
 "countries": ["ISO2", ...] or ["all"],
 "tags": ["trials"|"ntd"|"equity"|"chemistry"|"targets"|"structure"|"genomics"|"pharmacogenomics"|"repurposing"|"capacity"|"quality"|"pipeline"]}}
"""


def _slug(s):
    return re.sub(r"[^a-z0-9-]", "-", str(s).lower())[:60]


def extract_array(txt):
    """Pull the proposal array out of a model's reply.

    This used to be `re.search(r"\\[.*\\]", txt, re.S)`, which is **greedy**: it spans from the first
    `[` in the reply to the LAST `]` anywhere in it, so a single bracket in the surrounding prose — a
    citation marker, a bracketed aside, a second example — swallows the JSON along with everything
    after it and the parse fails. The planner then returned `[]` having only `print`ed the reason, which
    nothing reads, so the queue quietly stopped growing: three plan runs in a row completed `ok=True`
    and added no questions, while every loop looked healthy and the pending backlog drained to three.

    So: collect every fenced block and every *balanced* top-level `[...]`, try them longest first, and
    accept the first that parses to a list containing objects.
    """
    spans = re.findall(r"```(?:json)?\s*(\[.*?\])\s*```", txt, re.S)
    depth, start = 0, None
    for i, ch in enumerate(txt):
        if ch == "[":
            if depth == 0:
                start = i
            depth += 1
        elif ch == "]" and depth:
            depth -= 1
            if depth == 0:
                spans.append(txt[start:i + 1])
    for s in sorted(spans, key=len, reverse=True):
        try:
            v = json.loads(s)
        except json.JSONDecodeError:
            continue
        if isinstance(v, list) and any(isinstance(x, dict) for x in v):
            return v
    return None


REQUIRED = ("slug", "title", "question", "approach")


def propose(n, model=None):
    model = model or DEFAULT_MODELS["plan"]
    r = run_agent(PROMPT.format(repo=REPO, n=n), role="plan", task=f"propose-{n}", model=model, timeout_min=15, mode="ask")
    txt = r["result_text"] or ""
    items = extract_array(txt)
    if items is None:
        # Journalled, not printed. A planner failure that reaches only stdout is invisible to the
        # dashboard, to the learner and to anyone reading the journal, which is how this went unnoticed
        # for twelve hours. The reply tail goes with it, because the next question is always "what did
        # the model actually say".
        journal(event="plan_failed", why="no parseable JSON array in the reply", model=r.get("model") or model,
                reply_tail=txt[-600:], log=r.get("log"))
        return []

    def mutate(b):
        have = {t["slug"] for t in b["tasks"]}
        added, skipped = [], []
        for it in items:
            if not isinstance(it, dict) or not all(k in it for k in REQUIRED):
                skipped.append({"slug": str(it.get("slug") if isinstance(it, dict) else it)[:60],
                                "why": "missing a required field"})
                continue
            # Normalise BEFORE the duplicate test. The old order tested the raw slug and rewrote it
            # afterwards, so `Foo_Bar` cleared a check against an existing `foo-bar` and was appended
            # as a second task with the same slug — and get_task, set_task and claim_task all match the
            # first hit, so one of the two became permanently unreachable.
            it["slug"] = _slug(it["slug"])
            if not it["slug"] or it["slug"] in have:
                skipped.append({"slug": it["slug"], "why": "duplicate slug"})
                continue
            it.update(status="pending", created_at=now(), updated_at=now(),
                      proposed_by=r.get("model") or model, domain="biotech")
            b["tasks"].append(it)
            have.add(it["slug"])
            added.append(it["slug"])
        return added, skipped

    # update_backlog, not save_backlog: `propose` reads the backlog, builds a whole new document and
    # writes it, and with a sweep running every five minutes the status changes made in between would
    # be discarded by that write.
    added, skipped = update_backlog(mutate)
    journal(event="plan", added=added, skipped=skipped, n_proposed=len(items),
            model=r.get("model") or model)
    return added


def ensure(min_pending, model=None):
    pending = [t for t in load_backlog()["tasks"] if t.get("status", "pending") == "pending"]
    if len(pending) >= min_pending:
        return []
    return propose(max(3, min_pending - len(pending)), model)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=["ensure", "propose"])
    ap.add_argument("n", nargs="?", type=int, default=3); ap.add_argument("--min-pending", type=int, default=4)
    ap.add_argument("--model"); a = ap.parse_args()
    print(propose(a.n, a.model) if a.cmd == "propose" else ensure(a.min_pending, a.model))
