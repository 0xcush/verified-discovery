"""The deterministic gate a manuscript passes before it is called submittable.

It is the brief verifier's discipline applied one level up, and it is not a model: it executes checks
over the manuscript source, the fact lock and the contributing briefs, and it cannot be argued with.

Severities follow `orchestrator/verify.py`: a **critical** failure blocks the paper outright, a **major**
failure must be answered in the text, **minor** is advisory. Eleven checks:

 1. `brief_gates`       -- every contributing brief passed its own verifier and replication (critical)
 2. `unresolved_tokens` -- no `{{...}}` survives into the rendered output (critical): a token the
                           resolver did not recognise renders as its own source text, which in a PDF
                           reads as a typesetting slip rather than a missing measurement
 3. `typed_results`     -- no number that is a brief's measured value appears as a literal in the
                           prose (critical). This is the paper-level `no_hardcoded_results`: a typed
                           number is correct until the brief is re-run, and then it is wrong silently
 4. `fact_lock`         -- no drift between the lock and the briefs as they stand (critical)
 5. `citation_keys`     -- every `\\cite` key resolves in the generated bibliography (critical)
 6. `citation_verified` -- no cited DOI failed OpenAlex verification (critical)
 7. `figures_exist`     -- every referenced figure file exists and is non-empty (critical)
 8. `abstract_uncertainty` -- the abstract carries at least one interval (major): a headline number
                           with no uncertainty is the single most common reviewer complaint on our own
                           briefs, and an abstract is the part that gets quoted
 9. `briefs_used`       -- every brief listed as contributing is actually quoted (major): an unused
                           brief inflates the apparent evidence base
10. `claim_consistency` -- two briefs quoted for the same quantity do not disagree (major)
11. `section_completeness` -- the sections a paper of this kind needs are present (minor)
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from .facts import ANY_TOKEN, FactIndex, FactError, token_slugs

REPO = Path(__file__).resolve().parents[2]

REQUIRED_SECTIONS = ("introduction", "methods", "results", "discussion", "limitations")
# A number written with this many decimals or as a percentage is almost always a result, not a year.
_NUM_IN_PROSE = re.compile(r"(?<![\w.])(\d+\.\d+|\d{1,3}(?:,\d{3})+|\d+)\s*(%|percentage points|pp)?")


def _decimals(s: str) -> int:
    return len(s.split(".")[1]) if "." in s else 0


class Check:
    def __init__(self, name, passed, severity, detail, flagged=None):
        self.name, self.passed, self.severity = name, passed, severity
        self.detail, self.flagged = detail, flagged or []

    def as_dict(self):
        return {"name": self.name, "passed": self.passed, "severity": self.severity,
                "detail": self.detail, "n_flagged": len(self.flagged), "flagged": self.flagged[:25]}


def _check_brief_gates(slugs, require_replication) -> Check:
    bad = []
    for s in slugs:
        try:
            FactIndex([s], require_replication=require_replication)
        except FactError as e:
            bad.append({"slug": s, "reason": str(e).split(".")[0]})
    return Check("brief_gates", not bad, "critical",
                 f"{len(slugs) - len(bad)} of {len(slugs)} contributing briefs passed verification"
                 + (" and replication" if require_replication else " (replication not required)"), bad)


def _check_unresolved(rendered: str) -> Check:
    # `tex_escape` turns `{{` into `\{\{`, so a check that looks for a bare `{{` in the rendered
    # LaTeX can never fire -- it was searching for a string the renderer guarantees is absent. Match
    # the escaped form too, and strip backslashes before reporting so the message names the token the
    # author wrote.
    left = [m.group(0).replace("\\", "")
            for m in re.finditer(r"\\?\{\\?\{[^}]{0,140}?\\?\}\\?\}", rendered)]
    return Check("unresolved_tokens", not left, "critical",
                 "no unresolved tokens in the rendered manuscript" if not left
                 else f"{len(left)} token(s) survived into the output -- an unknown token kind or a "
                      f"malformed reference", [{"token": t} for t in dict.fromkeys(left)])


def _check_typed_results(source: str, fi: FactIndex, allowed) -> Check:
    """A literal in the prose that equals a brief's measured value, at the precision written."""
    # Every token form is stripped, including `{{at slug:path}}`: its path can hold list indices,
    # and left in place they would be read as hand-typed numbers.
    stripped = ANY_TOKEN.sub(" \x00 ", source)      # remove the legitimate tokens first
    # Markup is not prose. A figure's `{width=0.8}` option and the path inside `](...)` are instructions
    # to the renderer, and scanning them flagged `0.8` as a hand-typed AUC of 0.8425 -- a false positive
    # that would train an author to silence the check that exists to catch the real thing.
    stripped = re.sub(r"\{[a-z]+=[^}]*\}", " ", stripped)
    stripped = re.sub(r"\]\([^)]*\)", "] ", stripped)
    allowed_set = {_lit(a) for a in (allowed or [])}
    values = []
    for slug in fi.slugs:
        for i, f in enumerate(fi.briefs[slug].get("key_findings") or []):
            v = f.get("value")
            if isinstance(v, (int, float)) and not isinstance(v, bool) and v == v:
                values.append((slug, i, float(v)))
            n = f.get("n")
            if isinstance(n, int) and not isinstance(n, bool) and n > 20:
                values.append((slug, i, float(n)))
    flagged = []
    for m in _NUM_IN_PROSE.finditer(stripped):
        raw = m.group(1)
        if raw in allowed_set or f"{raw}{m.group(2) or ''}".strip() in allowed_set:
            continue
        try:
            x = float(raw.replace(",", ""))
        except ValueError:
            continue
        d = _decimals(raw)
        if 1900 <= x <= 2100 and d == 0 and not m.group(2):
            continue                                 # a year
        # An earlier version skipped every integer below 1900 as "prose, not a result", which exempted
        # exactly the sample sizes a paper quotes -- `266 proteins` sailed through. Integers are now
        # checked; what keeps ordinary prose quiet is that a literal must MATCH a measured value, and
        # that values at or below 20 are not matched at all (`three species`, `5 Angstrom`).
        hit = False
        for slug, i, v in values:
            if round(v, d) == round(x, d) and (d > 0 or abs(v) > 20):
                flagged.append({"literal": m.group(0).strip(), "matches": f"{slug}/{i}", "value": v,
                                "fix": f"write {{{{v {slug}/{i} |.{max(d,1)}f}}}} instead"})
                hit = True
                break
        # Values that are not key findings. Scanning only `key_findings` let a measurement stored anywhere
        # else in a result -- a sensitivity, a provenance count, a per-site rate -- be typed into prose and
        # pass this check silently, without even needing the allowlist. It was demonstrated, not argued:
        # removing twelve measurements from one paper's allowlist made its build PASS with three of them
        # still typed by hand. Restricted to three or more decimal places, because a short number like
        # 0.80 or 97.5 collides with an unrelated stored value too often to mean anything (a measured run
        # over six papers flagged only such coincidences at two decimals), while 0.020593 does not.
        if not hit and d >= 3:
            for slug in fi.slugs:
                for path, v in _numeric_leaves(fi.briefs[slug]):
                    if path.startswith("key_findings"):
                        continue
                    if round(v, d) == round(x, d):
                        flagged.append({"literal": m.group(0).strip(), "matches": f"{slug}:{path}",
                                        "value": v,
                                        "fix": f"write {{{{at {slug}:{path} |.{d}f}}}} instead"})
                        hit = True
                        break
                if hit:
                    break
    # dedupe by literal+match
    seen, uniq = set(), []
    for f in flagged:
        k = (f["literal"], f["matches"])
        if k not in seen:
            seen.add(k); uniq.append(f)
    return Check("typed_results", not uniq, "critical",
                 "no measured value appears as a typed literal" if not uniq
                 else f"{len(uniq)} number(s) in the prose are measurements typed by hand; resolve them "
                      f"from the brief instead", uniq)


def _lit(entry) -> str:
    """An allowlist entry is either a bare literal or {"literal": ..., "reason": ...}."""
    if isinstance(entry, dict):
        return str(entry.get("literal", "")).strip()
    return str(entry).strip()


def _numeric_leaves(node, path=""):
    """Every (dotted path, number) in a result.json, for the allowlist audit."""
    if isinstance(node, dict):
        for k, v in node.items():
            yield from _numeric_leaves(v, f"{path}.{k}" if path else str(k))
    elif isinstance(node, list):
        for i, v in enumerate(node):
            yield from _numeric_leaves(v, f"{path}.{i}" if path else str(i))
    elif isinstance(node, (int, float)) and not isinstance(node, bool) and node == node:
        yield path, float(node)


def _check_literals_audit(fi: FactIndex, allowed) -> Check:
    """An allowlisted literal that is actually data, sitting somewhere in a contributing brief.

    `literals_allowed` exists for numbers that are genuinely prose: the 95 in "95% CI", a protocol code,
    a rubric bound, a figure quoted from a cited paper. It suppresses `typed_results`, and it locks
    nothing -- so it is the one way a measurement can enter a manuscript unresolved and unlocked, and
    the adversarial review of `genomic-ancestry-representation` found three papers already relying on it
    for provenance and sensitivity values. Those values are now reachable with `{{at slug:path}}`, which
    resolves and locks them. This check names every allowlisted literal that matches a value in a
    contributing brief, with the paths it matches, so the author can tell a coincidence from a
    measurement that should have been a token.

    Major rather than critical: a coincidental match is possible (a cited paper's "21 judges" may equal
    some unrelated count), and the honest response to one is a sentence, not a refusal to build.
    """
    entries = list(allowed or [])
    flagged = []
    for entry in entries:
        lit = _lit(entry)
        # A reason is the answer the check asks for. A literal that matches data by coincidence is
        # acknowledged by saying what it is -- "confidence level of every interval" -- and then stops
        # being flagged. Without this, "95" matched a stored value in every paper, every paper failed
        # this check, and a check that always fails trains people to stop reading it.
        if isinstance(entry, dict) and str(entry.get("reason") or "").strip():
            continue
        try:
            x = float(lit.replace(",", ""))
        except ValueError:
            continue
        d = _decimals(lit)
        if 1900 <= x <= 2100 and d == 0:
            continue                                   # a year
        if d == 0 and abs(x) <= 20:
            continue                                   # same floor as typed_results: too common to mean anything
        hits = [f"{s}:{p}" for s in fi.slugs for p, v in _numeric_leaves(fi.briefs[s])
                if round(v, d) == round(x, d)]
        if hits:
            flagged.append({"literal": lit, "matches": hits[:6], "n_matches": len(hits),
                            "fix": f"if this is a measurement, write {{{{at {hits[0]}}}}} so it is "
                                   f"resolved and locked; if it is a coincidence, keep it and say what "
                                   f"it counts"})
    return Check("literals_audit", not flagged, "major",
                 f"{len(entries)} allowlisted literal(s); none matches a value in a contributing brief "
                 f"without a stated reason"
                 if not flagged else
                 f"{len(flagged)} allowlisted literal(s) equal a value stored in a contributing brief, "
                 f"so they may be measurements entering unlocked", flagged)


def _check_fact_lock(fi: FactIndex, lock: dict, drift: dict | None) -> Check:
    """A token that now resolves to a DIFFERENT finding than the sentence was written about.

    Compared against the previously accepted lock. The first version re-checked the lock it had just
    resolved, which by construction always matched -- a gate that could not fire.
    """
    d = drift or {}
    moved = d.get("moved_claim") or []
    base = d.get("baseline", "none: first build")
    return Check("fact_lock", not moved, "critical",
                 f"{len(lock or {})} facts; none moved to a different finding (baseline: {base})" if not moved
                 else f"{len(moved)} token(s) now resolve to a different finding than the sentence was "
                      f"written about -- re-point them; do not accept this drift",
                 moved)


def _check_fact_drift(drift: dict | None) -> Check:
    """Same finding, different number: a sentence a human must re-read before re-baselining."""
    moved = (drift or {}).get("moved_value") or []
    return Check("fact_drift", not moved, "major",
                 "no quoted number changed since the accepted baseline" if not moved
                 else f"{len(moved)} quoted number(s) changed since the accepted baseline; re-read each "
                      f"sentence, then rebuild with --accept-drift",
                 moved)


def _check_citation_keys(tex: str, bib) -> Check:
    used = set()
    for m in re.finditer(r"\\cite\{([^}]*)\}", tex):
        used |= {k.strip() for k in m.group(1).split(",") if k.strip()}
    missing = sorted(used - set(bib.entries))
    return Check("citation_keys", not missing, "critical",
                 f"{len(used)} distinct citation keys, all resolved in the bibliography" if not missing
                 else f"{len(missing)} citation key(s) have no bibliography entry",
                 [{"key": k, "fix": "cite a DOI that is in a contributing brief's related_work"}
                  for k in missing])


def _check_citation_verified(bib) -> Check:
    r = bib.report()
    bad = r["refused"]
    unchecked = r["n_unchecked"]
    passed = not bad
    detail = f"{r['n_entries']} entries, {r['n_refused_unverified_doi']} refused, {unchecked} unchecked"
    return Check("citation_verified", passed, "critical", detail,
                 [{"doi": b["doi"], "brief": b["brief"],
                   "reason": "OpenAlex could not find this DOI"} for b in bad])


def _check_figures(blocks) -> Check:
    bad = []
    n = 0
    for b in blocks:
        if b.kind != "fig":
            continue
        n += 1
        p = Path(b.payload.get("_abs", ""))
        if not p.is_file():
            bad.append({"figure": b.payload.get("src"), "reason": "file does not exist"})
        elif p.stat().st_size < 1024:
            bad.append({"figure": b.payload.get("src"),
                        "reason": f"only {p.stat().st_size} bytes -- a blank or truncated plot"})
    return Check("figures_exist", not bad, "critical",
                 f"{n} figure(s), all present and non-trivial", bad)


def _check_mojibake(rendered_tex: str, bib) -> Check:
    """No U+FFFD anywhere in what a publisher receives.

    U+FFFD is what a decoder emits once it has already lost a character, so its presence is proof of
    damage and it can never be the intended text. Nothing else caught it: the character renders as a
    glyph, passes every numeric and citation check, and ships inside `main.tex` and `references.bib`.

    Found when a publish refused the page: OpenAlex serves the venue of 10.24875/ric.20003239 as
    `Revista de investigaci\\ufffdn Cl\\ufffdnica`, and the bibliography printed it verbatim. `bib.py`
    now refuses a corrupt venue outright, so this check is the backstop for every other path -- a brief's
    own prose, a title, an author name -- where the same thing can arrive.
    """
    bad = []
    for i, line in enumerate(rendered_tex.splitlines(), 1):
        if "�" in line:
            c = line.index("�")
            bad.append({"line": i, "col": c + 1, "context": line[max(0, c - 50):c + 25]})
    # A venue that `bib.py` refused and replaced with a DOI citation is this defect already handled, not
    # an outstanding one. Reported in the detail, never failed: OpenAlex will not repair its record, so
    # failing on it would block the paper permanently over something we have already dealt with
    # correctly.
    corrupt = (bib.report() or {}).get("venue_corrupt") or []
    note = f"; {len(corrupt)} venue(s) refused as corrupt and cited by DOI instead" if corrupt else ""
    return Check("no_mojibake", not bad, "critical",
                 f"no replacement characters in the rendered output{note}", bad)


def _check_abstract(doc) -> Check:
    a = (doc.get("abstract") or "")
    has = bool(re.search(r"(95\\?%\s*CI|\bCI\b|interval|\[\s*-?\d|--)", a))
    return Check("abstract_uncertainty", has, "major",
                 "the abstract reports uncertainty" if has
                 else "the abstract quotes numbers with no interval; an abstract is the part that gets "
                      "quoted, so a headline without uncertainty is the claim that escapes", [])


def _check_briefs_used(fi: FactIndex, source: str) -> Check:
    used = token_slugs(source)       # a brief quoted only through `at` is still used
    unused = sorted(set(fi.slugs) - used)
    return Check("briefs_used", not unused, "major",
                 f"all {len(fi.slugs)} contributing briefs are quoted" if not unused
                 else f"{len(unused)} brief(s) are listed as contributing but never quoted",
                 [{"slug": s, "reason": "listed as evidence but no fact token references it"}
                  for s in unused])


def _check_claim_consistency(fi: FactIndex) -> Check:
    """Two briefs reporting the same quantity should not disagree without the text saying so."""
    buckets: dict[str, list] = {}
    for slug in fi.slugs:
        for i, f in enumerate(fi.briefs[slug].get("key_findings") or []):
            claim = re.sub(r"[^a-z ]", " ", str(f.get("claim", "")).lower())
            words = tuple(sorted(w for w in claim.split() if len(w) > 5))[:8]
            if len(words) < 4:
                continue
            buckets.setdefault(" ".join(words), []).append((slug, i, f.get("value"), f.get("unit")))
    bad = []
    for key, rows in buckets.items():
        # Only ACROSS briefs. Within one brief, two findings sharing their vocabulary are almost always
        # the two arms of a deliberate contrast -- industry against non-industry Phase 3, posted against
        # not-posted -- and flagging those made the check fire on every paper that reports a comparison,
        # which is every paper. A brief's internal coherence is its own verifier's job.
        if len({r[0] for r in rows}) < 2:
            continue
        vals = [r[2] for r in rows if isinstance(r[2], (int, float)) and not isinstance(r[2], bool)]
        if len(vals) < 2:
            continue
        lo, hi = min(vals), max(vals)
        if lo and abs(hi - lo) / max(abs(lo), 1e-12) > 0.10:
            bad.append({"quantity": key[:70],
                        "rows": [f"{r[0]}/{r[1]}={r[2]}" for r in rows],
                        "reason": "two contributing briefs report the same quantity more than 10% apart; "
                                  "the paper must reconcile them or say why they differ"})
    n_cross = sum(1 for rows in buckets.values() if len({r[0] for r in rows}) >= 2)
    return Check("claim_consistency", not bad, "major",
                 f"{n_cross} quantities measured by more than one brief, no unexplained disagreement"
                 if not bad else
                 f"{len(bad)} of {n_cross} cross-brief quantities disagree by more than 10%", bad)


def _check_sections(blocks) -> Check:
    heads = [str(b.payload[1]).lower() for b in blocks if b.kind == "head"]
    joined = " ".join(heads)
    missing = [s for s in REQUIRED_SECTIONS if s not in joined]
    return Check("section_completeness", not missing, "minor",
                 f"{len(heads)} headings covering the required sections" if not missing
                 else f"missing section(s): {', '.join(missing)}",
                 [{"section": s} for s in missing])


def verify(doc, source, rendered_tex, blocks, fi, bib, lock, *, require_replication=True,
           drift=None) -> dict:
    checks = [
        _check_brief_gates(fi.slugs, require_replication),
        _check_unresolved(rendered_tex),
        _check_typed_results(source, fi, doc.get("literals_allowed")),
        _check_literals_audit(fi, doc.get("literals_allowed")),
        _check_fact_lock(fi, lock, drift),
        _check_fact_drift(drift),
        _check_citation_keys(rendered_tex, bib),
        _check_citation_verified(bib),
        _check_figures(blocks),
        _check_mojibake(rendered_tex, bib),
        _check_abstract(doc),
        _check_briefs_used(fi, source),
        _check_claim_consistency(fi),
        _check_sections(blocks),
    ]
    crit = [c for c in checks if not c.passed and c.severity == "critical"]
    major = [c for c in checks if not c.passed and c.severity == "major"]
    return {"slug": doc.get("slug"), "passed": not crit and not major,
            "submittable": not crit, "n_critical_failed": len(crit), "n_major_failed": len(major),
            "n_checks": len(checks), "checks": [c.as_dict() for c in checks]}
