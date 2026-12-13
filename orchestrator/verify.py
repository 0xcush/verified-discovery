#!/usr/bin/env python3
"""Deterministic verification of a brief. No language model is involved in any judgement here.

Why this exists: 2026 meta-evaluations put LLM-judge accuracy below 55%, weakest at evidence
verification, and the dominant failure mode of autonomous research agents is "correct answer, wrong
mechanism" — a plausible result reached by reasoning that does not hold up. Neither is detectable by
asking another language model. So every check that can be made executable is made executable, and a
failed critical check blocks acceptance no matter what the reviewers say.

  verify.py SLUG            -> writes briefs/<slug>/verification.json, exits non-zero if a critical fails

Checks (severity in brackets):
  number_provenance  [critical] every number in brief.md prose appears in result.json
  no_hardcoded_results [critical] key-finding values are not typed literals in analysis.py
  ci_coherence       [critical] intervals contain their estimate and are the right way round
  value_ranges       [critical] proportions in range, n positive integer, values finite
  result_freshness   [critical] result.json is not older than the analysis.py that produced it
  fake_precision     [critical] intervals are not narrower than the stated n can support,
                                and a 95% interval of zero width is not an interval
  prereg_fidelity    [major]    prereg hash matches, and reported metrics trace to the plan
  citations          [major]    every DOI resolves and its title matches, and any authors field is a
                                list of full names that agrees with the registered record
  source_reality     [major]    declared pulls correspond to cached API responses that exist
  figure_integrity   [major]    every declared figure exists and is not a blank canvas
  determinism        [major]    randomness is seeded
  sensitivity_present[minor]    sensitivity entries carry an explicit holds flag
"""
import argparse, ast, hashlib, json, math, re, sys, unicodedata
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))
from latam.openalex import OpenAlexUnavailable, norm_doi, verify_citations, work_by_doi  # noqa: E402

BRIEFS = REPO / "briefs"
CACHE = REPO / "data" / "cache"
SEVERITY_ORDER = {"critical": 0, "major": 1, "minor": 2}
# Significance thresholds, z-values and percentile bounds are how a method is described, not findings.
CONVENTION_CONSTANTS = {0.1, 0.05, 0.025, 0.01, 0.005, 0.001, 0.0005, 0.0001, 1.96, 2.5, 97.5, 95.0, 99.0, 90.0, 0.5, 1.5, 2.0}


# --------------------------------------------------------------------------- helpers
def jload(p):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return None


def all_numbers(obj, acc=None):
    """Every numeric value anywhere in a nested structure, plus numbers embedded in its strings."""
    acc = [] if acc is None else acc
    if isinstance(obj, bool):
        return acc
    if isinstance(obj, (int, float)):
        if math.isfinite(obj):
            acc.append(float(obj))
    elif isinstance(obj, str):
        for m in re.finditer(r"-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", obj.replace(",", "")):
            try:
                acc.append(float(m.group()))
            except ValueError:
                pass
    elif isinstance(obj, dict):
        for v in obj.values():
            all_numbers(v, acc)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            all_numbers(v, acc)
    return acc


def strip_noise(md):
    """Remove code blocks, inline code, URLs, DOIs and markdown links' targets from prose."""
    md = re.sub(r"```.*?```", " ", md, flags=re.S)
    md = re.sub(r"`[^`]*`", " ", md)
    md = re.sub(r"https?://\S+", " ", md)
    md = re.sub(r"10\.\d{4,9}/\S+", " ", md)
    md = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", md)
    md = re.sub(r"<!--.*?-->", " ", md, flags=re.S)
    return md


def matches_any(x, pool, decimals):
    """True if x is a valid rendering of some pool value at x's own displayed precision.

    The rule is the half-unit rule: x matches p when ``|x - p| <= 0.5 * 10**-decimals``, which is exactly
    the set of values that print as x at that precision under any rounding convention. This is stricter
    than a relative tolerance and looser than equality, and it is the right rule because the question the
    check asks is "does the prose assert a quantity the result does not contain" — a number within half a
    display unit of a stored value asserts nothing different from the data.

    Python's own ``round`` cannot stand in for this: 4.885 is stored as 4.88499…, so ``round(4.885, 2)``
    is 4.88 while every human and most formatters write 4.89. Matching on ``round`` alone produced a
    false critical failure on exactly that value.

    Magnitudes count as a match: prose legitimately writes "a deficit of 1.48 points" for a value of
    -1.48. Sign errors are a reviewer's job; this check is about whether the number exists at all.
    """
    half = 0.5 * 10.0 ** (-decimals) + 1e-12
    for p in pool:
        try:
            if x == p or abs(x) == abs(p):
                return True
            if abs(x - p) <= half or abs(abs(x) - abs(p)) <= half:
                return True
            # the prose may render a fraction as a percentage or the reverse
            if decimals <= 2 and (abs(x - p * 100) <= half or abs(x - p / 100) <= half):
                return True
        except (ValueError, OverflowError, TypeError):
            continue
    return False


def parse_interval(s):
    """'[1.2, 3.4]' or '1.2-3.4' or '(1.2, 3.4)' -> (lo, hi) or None."""
    if not isinstance(s, str):
        return None
    nums = re.findall(r"-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", s.replace(",", " "))
    if len(nums) >= 2:
        try:
            return float(nums[0]), float(nums[1])
        except ValueError:
            return None
    return None


# --------------------------------------------------------------------------- checks
def check_number_provenance(d, r, md):
    """Every number stated in the prose must exist in the machine-readable result."""
    if not md:
        return dict(passed=False, severity="critical", detail="brief.md missing", n_flagged=1)
    pool = all_numbers(r)
    prose = strip_noise(md)
    flagged, checked = [], 0
    num_re = r"(?<![\w.])(-?\d{1,3}(?:,\d{3})+(?:\.\d+)?|-?\d+(?:\.\d+)?)\s*(%|percentage points|percent)?(?![\w])"
    for m in re.finditer(num_re, prose):
        raw, suffix = m.group(1), m.group(2)
        clean = raw.replace(",", "")
        try:
            x = float(clean)
        except ValueError:
            continue
        decimals = len(clean.split(".")[1]) if "." in clean else 0
        # Years, small counts and section-style integers are prose, not results.
        if decimals == 0 and (1900 <= x <= 2100 or abs(x) <= 12):
            continue
        # A number welded into a hyphenated or underscored token is part of a name, not a value:
        # gpt-5.3-codex-high, claude-sonnet-5-thinking-high, esm2_t12_35M_UR50D, gnomad_r4, BLOSUM62.
        # Revision notes name the reviewing models, so without this every revised brief fails.
        before = prose[:m.start()]
        after = prose[m.end():]
        in_token = (bool(re.search(r"[A-Za-z0-9][-_]$", before)) or bool(re.match(r"[-_][A-Za-z0-9]", after)))
        if in_token:
            continue
        # Identifiers (taxon keys, accessions, NCT numbers, seeds, YYYYMMDD stamps) are labels, not findings.
        near = prose[max(0, m.start() - 55):m.start()].lower()
        if decimals == 0 and (re.search(r"(key|id|ident|accession|nct|doi|taxon|chembl|uniprot|pdb|seed|version|code|sha)\s*\W*$", near)
                              or re.fullmatch(r"20\d{6}", clean)):
            continue
        # Conventional statistical constants are method vocabulary, not results.
        if abs(x) in CONVENTION_CONSTANTS:
            continue
        checked += 1
        if not matches_any(x, pool, decimals):
            flagged.append({"value": raw + (suffix or ""), "context": prose[max(0, m.start() - 70):m.end() + 40].replace("\n", " ").strip()})
    # A flagged number carrying decimals is almost certainly a computed value that is not in result.json.
    hard = [f for f in flagged if "." in f["value"]]
    soft = [f for f in flagged if "." not in f["value"]]
    return dict(passed=not hard, severity="critical", n_flagged=len(flagged),
                detail=(f"all {checked} prose numbers trace to result.json" if not flagged else
                        (f"{len(hard)} computed value(s) in the prose are absent from result.json: "
                         + "; ".join(f["value"] for f in hard[:8]) if hard else "")
                        + (("; " if hard else "")
                           + f"{len(soft)} integer(s) unmatched (advisory, likely identifiers): "
                           + "; ".join(f["value"] for f in soft[:6]) if soft else "")),
                flagged=hard[:20], advisory=soft[:20])


def _decimals(v):
    """How many significant decimal places a value actually carries. 0.25 -> 2, 0.2425 -> 4."""
    s = f"{float(v):.10f}".rstrip("0")
    return len(s.split(".")[1]) if "." in s else 0


def check_no_hardcoded_results(d, r, code):
    """A key finding whose exact value is typed as a literal in analysis.py was not computed.

    Three exemptions, and the reasoning for each, because the shape of this check decides what it can
    catch. An integer is ordinary code (a year, a threshold, a count), so integer-valued findings are
    exempt: measured across 28 briefs, 13 integer findings match a literal in their own source and all
    13 are benign — GBIF first-observation years 1969, 2000, 2008 and 2025 appear in the code as date
    filters. The convention constants (0.05, 1.96, 97.5 ...) are exempt because they describe a method.

    The third exemption was `abs(v) > 1`, and it was a hole: **a proportion is the most common shape of
    headline finding in this repository and every one of them was exempt.** A false-cliff rate of
    0.2425 typed as a literal was indistinguishable from one that was computed. The reason for the
    original exemption is real, though — 0.25 and 0.2 are both plausible computed proportions on small
    n and plausible code constants — so the exemption now turns on precision rather than magnitude: a
    value at or below 1 is checked only when it carries three or more decimal places. Measured over the
    265 numeric key findings in this repository, that flags **zero** briefs, while the old rule also
    flagged zero; it is a free tightening, not a new verdict on anything already published. The one
    value the magnitude rule alone would have added is `antiparasitic-frequent-hitters`' promiscuity
    proportion of 0.25, which is one over four and is exactly the coincidence this exemption is for.
    """
    if not code:
        return dict(passed=False, severity="critical", detail="analysis.py missing", n_flagged=1)
    try:
        tree = ast.parse(code)
    except SyntaxError as e:
        return dict(passed=False, severity="critical", detail=f"analysis.py does not parse: {e}", n_flagged=1)
    literals = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)) and not isinstance(node.value, bool):
            literals.add(float(node.value))
    flagged = []
    for kf in r.get("key_findings", []):
        v = kf.get("value")
        if not isinstance(v, (int, float)) or isinstance(v, bool):
            continue
        if float(v) not in literals or v == int(v) or float(v) in CONVENTION_CONSTANTS:
            continue
        # Above 1, any non-integer match counts. At or below 1, only a value precise enough that the
        # coincidence is not credible — see the docstring.
        if abs(v) > 1 or _decimals(v) >= 3:
            flagged.append({"claim": str(kf.get("claim"))[:110], "value": v,
                            "decimals": _decimals(v)})
    return dict(passed=not flagged, severity="critical", n_flagged=len(flagged),
                detail=("no key-finding value appears as a typed literal in analysis.py" if not flagged
                        else f"{len(flagged)} key finding(s) match a typed literal in analysis.py, so they may have been "
                             f"written down rather than computed: "
                             + "; ".join(f'{f["value"]}' for f in flagged[:6])
                             + ". If the match is a genuine coincidence — the same number appears as a "
                               "threshold or a previously published figure you compare against — derive "
                               "the finding from the data rather than from that constant, or name the "
                               "constant so the two are not the same literal, and say so in brief.md"),
                flagged=flagged[:10])


def check_ci_coherence(d, r, *_):
    """An interval must be ordered and must contain the estimate it belongs to."""
    flagged = []
    for i, kf in enumerate(r.get("key_findings", [])):
        iv, v = parse_interval(kf.get("ci")), kf.get("value")
        if iv is None or not isinstance(v, (int, float)) or isinstance(v, bool):
            continue
        lo, hi = iv
        if lo > hi:
            flagged.append({"i": i, "why": f"interval reversed [{lo}, {hi}]", "claim": str(kf.get("claim"))[:90]})
        elif not (lo - 1e-6 <= v <= hi + 1e-6):
            flagged.append({"i": i, "why": f"estimate {v} outside [{lo}, {hi}]", "claim": str(kf.get("claim"))[:90]})
    return dict(passed=not flagged, severity="critical", n_flagged=len(flagged),
                detail=("all intervals ordered and containing their estimate" if not flagged
                        else "; ".join(f'{f["why"]} ({f["claim"]})' for f in flagged[:5])),
                flagged=flagged[:10])


def check_value_ranges(d, r, *_):
    """Proportions in range, n a non-negative integer, every reported value finite and numeric.

    The type of `value` is itself a gate, and it was not. Every numeric check in this file guards with
    `isinstance(v, (int, float))` and *continues* otherwise, so a key finding written as
    `{"value": "4.89", "n": 10, "ci": "[9.0, 2.0] 95%"}` passed `ci_coherence` with a reversed
    interval, passed `fake_precision`, and passed this check — three critical gates bypassed by
    quoting a number. Measured over the 265 numeric key findings in this repository, every one is an
    int or a float and none is a bool, so refusing a non-numeric value fails no brief that exists; it
    closes the route out of the numeric gates altogether.

    A missing `n` is refused for the same reason: `fake_precision` compares an interval's width against
    what `n` supports, so a finding with no `n` is one whose precision cannot be checked. `n == 0` is
    allowed and is sometimes the honest answer — `giant-african-snail-spread` reports zero
    name-matched records for Guatemala and Costa Rica — but it has to be written down.
    """
    flagged = []
    for i, kf in enumerate(r.get("key_findings", [])):
        v, unit, n = kf.get("value"), (kf.get("unit") or "").lower(), kf.get("n")
        numeric = isinstance(v, (int, float)) and not isinstance(v, bool)
        if not numeric:
            flagged.append({"i": i, "why": f"value is not a number: {v!r} ({type(v).__name__}). "
                                           f"Every interval and precision check skips a non-numeric "
                                           f"value, so quoting a number removes it from the gates",
                            "claim": str(kf.get("claim"))[:90]})
        if "n" not in kf:
            flagged.append({"i": i, "why": "no n: the interval's precision cannot be checked against "
                                           "a sample size that was never stated",
                            "claim": str(kf.get("claim"))[:90]})
        if numeric and not math.isfinite(v):
            flagged.append({"i": i, "why": "value is not finite"})
        if numeric:
            if "percent" in unit and "point" not in unit and not (-0.0001 <= v <= 100.0001):
                flagged.append({"i": i, "why": f"percentage out of range: {v}"})
            if unit.strip() in ("fraction", "proportion") and not (0 <= v <= 1):
                flagged.append({"i": i, "why": f"proportion out of range: {v}"})
        if n is not None and (not isinstance(n, (int, float)) or isinstance(n, bool) or n < 0
                              or (isinstance(n, float) and n != int(n))):
            flagged.append({"i": i, "why": f"n is not a non-negative integer: {n!r}"})
    conf = r.get("confidence")
    if not isinstance(conf, (int, float)) or isinstance(conf, bool) or not (0 <= conf <= 1):
        flagged.append({"i": -1, "why": f"confidence outside [0,1]: {conf!r}"})
    return dict(passed=not flagged, severity="critical", n_flagged=len(flagged),
                detail=("all values within their declared ranges" if not flagged
                        else "; ".join(f['why'] for f in flagged[:6])),
                flagged=flagged[:10])


def check_fake_precision(d, r, *_):
    """An interval narrower than the stated n can support means the uncertainty model is wrong.

    For a proportion, the narrowest honest 95% half-width is ~1.96*sqrt(p(1-p)/n). Reporting much less
    than that is the signature of treating clustered records as independent, which inflates n.

    Critical, for the reason result_freshness was promoted: at `major` this never withheld `passed`, so
    a brief that misstates its own uncertainty still bought two reviewers — and understated uncertainty
    is close to the least reviewable defect there is, because a reader sees a number and an interval
    with no way to recompute either. Measured across 28 briefs holding a result.json it fires exactly
    once, so promoting it demotes nothing: no accepted brief fails it. Neither arm can fire on
    correctly-computed uncertainty. Clustering only ever makes an interval WIDER than the iid binomial
    minimum, so the only ways to come in under half of it are an inflated n or a broken interval. And a
    zero-width 95% interval is not a precision judgement at all, it is a structural error: the one
    firing is `[0.000000, 0.000000]` on a precision-at-10 of 0, where every bootstrap resample returned
    the same value because resampling 962 items rarely changes a top-10 list — the degenerate-bootstrap
    trap docs/LESSONS.md already names. The honest form is a one-sided bound, or the point estimate with
    the bootstrap declared uninformative and why. It is never [x, x] labelled 95%.
    """
    flagged = []
    for i, kf in enumerate(r.get("key_findings", [])):
        iv, v, n, unit = parse_interval(kf.get("ci")), kf.get("value"), kf.get("n"), (kf.get("unit") or "").lower()
        if iv is None or not isinstance(v, (int, float)) or isinstance(v, bool) or not isinstance(n, (int, float)) or n <= 1:
            continue
        lo, hi = iv
        half = (hi - lo) / 2
        if half <= 0:
            flagged.append({"i": i, "why": "degenerate interval of zero width", "claim": str(kf.get("claim"))[:90]})
            continue
        if "percent" in unit and "point" not in unit and 0 < v < 100:
            p = v / 100
            theory = 1.96 * math.sqrt(max(p * (1 - p), 1e-12) / n) * 100
            if half < theory * 0.5:
                flagged.append({"i": i, "claim": str(kf.get("claim"))[:90],
                                "why": f"half-width {half:.4g}pp is less than half the binomial minimum {theory:.4g}pp at n={n:g}"})
    return dict(passed=not flagged, severity="critical", n_flagged=len(flagged),
                detail=("no interval is narrower than its stated n supports" if not flagged
                        else "; ".join(f'{f["why"]}' for f in flagged[:5])),
                flagged=flagged[:10])


def check_prereg_fidelity(d, r, *_):
    """The preregistration must be the one that was hashed, and reported metrics should trace to it."""
    pre = d / "prereg.json"
    if not pre.exists():
        if r.get("exploratory") is True and r.get("preregistered") is False:
            return dict(passed=True, severity="major", n_flagged=0,
                        detail="exploratory brief, declared as not pre-registered")
        return dict(passed=False, severity="major", n_flagged=1,
                    detail="no prereg.json and the brief is not declared exploratory")
    h = hashlib.sha256(pre.read_bytes()).hexdigest()
    stamped = (r.get("capsule") or {}).get("prereg_sha256")
    if stamped != h:
        return dict(passed=False, severity="major", n_flagged=1,
                    detail=f"prereg.json hash {h[:12]} does not match the hash stamped in the capsule ({str(stamped)[:12]}); the plan may have been edited after the run")
    p = jload(pre) or {}
    plan_text = " ".join(str(p.get(k, "")) for k in ("hypothesis", "primary_metric", "planned_sensitivity", "decision_rule", "data_plan")).lower()
    plan_words = set(re.findall(r"[a-z]{5,}", plan_text))
    untraced = []
    for kf in r.get("key_findings", []):
        words = set(re.findall(r"[a-z]{5,}", str(kf.get("claim", "")).lower()))
        if words and len(words & plan_words) / len(words) < 0.12:
            untraced.append(str(kf.get("claim"))[:100])
    return dict(passed=len(untraced) <= max(2, len(r.get("key_findings", [])) // 2), severity="major",
                n_flagged=len(untraced),
                detail=(f"prereg hash matches; {len(untraced)} of {len(r.get('key_findings', []))} findings share little vocabulary with the plan"
                        + (" (possible analytic fork; exploratory additions must be labelled)" if untraced else "")),
                flagged=untraced[:6])


def check_citations(d, r, *_):
    rw = r.get("related_work") or []
    if not rw:
        ok = r.get("status") != "completed"
        return dict(passed=ok, severity="major", n_flagged=0 if ok else 1,
                    detail="no related work listed" + ("" if ok else "; a completed brief needs >=3 verified DOIs"))
    res = verify_citations(rw)
    unchecked = res.get("unchecked") or []
    # An outage or an exhausted request budget is not evidence that a DOI was invented. Those cite
    # entries are reported as unchecked and do not fail the brief; only a DOI that OpenAlex answered
    # about, and answered badly, counts against it.
    detail = f"{res['n_verified']} of {res['n']} DOIs resolved in OpenAlex with matching titles"
    if res["unverified"]:
        detail += "; unresolved: " + "; ".join(f"{u.get('doi')} ({u.get('reason')})" for u in res["unverified"][:4])
    if unchecked:
        detail += (f"; {len(unchecked)} could not be checked (OpenAlex unavailable or over its request "
                   "budget) and are not counted against the brief — set OPENALEX_API_KEY to restore "
                   "verification")
    authors = _author_problems(rw, {v["doi"] for v in res.get("verified") or []})
    if authors:
        detail += (f"; {len(authors)} entr{'y has' if len(authors) == 1 else 'ies have'} a malformed or "
                   "truncated authors field (write a list of full names as published, or omit it)")
    flagged = res["unverified"] + authors
    return dict(passed=not flagged, severity="major", n_flagged=len(flagged),
                detail=detail, flagged=flagged[:8], advisory=unchecked[:8])


# Name-suffix and list-tail tokens that are not a surname, so neither a match nor a truncation test may
# key on them.
_NAME_NOISE = {"jr", "sr", "ii", "iii", "iv", "et", "al"}

# Letters NFKD does not decompose, so the ASCII fold would delete them: 'Weiß' became 'wei', a strict
# prefix of the record's 'weiss', and read as a surname cut short; 'Ødegård' became 'degard' and read as
# not on the record. Mapped before the fold.
_NO_DECOMPOSE = str.maketrans({"ß": "ss", "ẞ": "ss", "ø": "o", "Ø": "o", "æ": "ae", "Æ": "ae",
                               "œ": "oe", "Œ": "oe", "đ": "d", "Đ": "d", "ð": "d", "Ð": "d",
                               "þ": "th", "Þ": "th", "ł": "l", "Ł": "l", "ı": "i", "ħ": "h", "Ħ": "h"})


def _name_tokens(name):
    """Accent-folded, lower-cased alphabetic tokens of a person's name ('Michał' == 'Michal').

    Separators become spaces before the ASCII fold, not after: OpenAlex writes 'López‐Pérez' with
    U+2010, which an ASCII fold deletes, so 'lopezperez' made the brief's correct 'López-Pérez K'
    (scaffold-split-ai-premium) read as a surname cut short.
    """
    nfkd = unicodedata.normalize("NFKD", str(name).translate(_NO_DECOMPOSE))
    spaced = "".join(ch if unicodedata.category(ch)[0] in "LM" else " " for ch in nfkd)
    folded = spaced.encode("ascii", "ignore").decode().lower()
    # German transliteration writes an umlaut as a trailing e ('Mueller' for 'Müller'), which the fold
    # turns into 'muller'. Both sides of every comparison pass through here, so dropping the e after
    # a/o/u is consistent and makes the two spellings one token.
    return [re.sub(r"([aou])e", r"\1", t) for t in re.findall(r"[a-z]+", folded) if t not in _NAME_NOISE]


def _record_names(w):
    """One name string per registered authorship, carrying both of OpenAlex's names for it.

    display_name is OpenAlex's disambiguated profile, which can be in another script ('Ιωάννα Ντάλλα'
    for 'Ioanna Ntalla'), use a different surname (a married name), or belong to a misattributed person
    ('Rick Twee-Hee Ong' for 'Jirong Long'). raw_author_name is the name as printed on the paper, which
    is what AGENTS.md tells workers to cite. Reading only display_name flagged 22 of 12,116 cached raw
    names at major; matching the tokens of both flags none.
    """
    return [" ".join(n for n in ((au.get("author") or {}).get("display_name"), au.get("raw_author_name"))
                     if isinstance(n, str) and n.strip())
            for au in ((w or {}).get("authorships") or [])]


# Particles that open or sit inside a surname ('de Souza', 'van Voorhis') and are shared by strangers.
_PARTICLES = {"de", "la", "del", "da", "das", "do", "dos", "di", "van", "von", "der", "den", "ten", "le",
              "du", "y", "e"}


def _surname(name, toks):
    """The token of a cited name that identifies its author, or None when the name has none.

    Surname-first forms put it first: 'Smith, Chris', or a name ending in initials ('Zdrazil B',
    'Miranda-Quintana RA.', 'Müller Ch.'). Otherwise it is the last word. Initials and particles are
    skipped, because 'a' or 'de' is shared with strangers.
    """
    sig = [t for t in toks if len(t) >= 2 and t not in _PARTICLES]
    if not sig:
        return toks[-1] if toks else None
    words = [w for w in re.findall(r"[^\W\d_]+\.?", str(name)) if w.rstrip(".").lower() not in _NAME_NOISE]
    last = words[-1] if words else ""
    initials = len(last.rstrip(".")) <= 3 and (last.rstrip(".").isupper() or last.endswith("."))
    return sig[0] if "," in str(name) or initials else sig[-1]


def _author_problems(rw, verified_dois):
    """related_work[].authors must be a list of full names, as published, or be left out.

    The paper layer builds its bibliography from these entries, so a malformed authors field becomes a
    malformed reference in a manuscript. Two shapes reached real briefs: one comma-joined string where a
    list belongs (plm-entropy-vs-population-variation, scaffold-novelty-over-time), and names copied from
    a display that cuts the last surname short. The type rule needs no network. The truncation rule
    compares against the OpenAlex record whenever the DOI already verified -- the same cached response
    the title check read, so it costs no request -- and otherwise falls back to the one shape that is a
    truncation on its face: a whole author string of a single token under three letters. A missing field,
    or an explicit null or empty list, is an omitted field and passes: AGENTS.md permits omitting
    authors, and twelve current entries write null for exactly that.
    """
    out = []
    for i, it in enumerate(rw):
        if not isinstance(it, dict) or it.get("authors") is None:
            continue
        a, doi = it["authors"], norm_doi(it.get("doi"))
        if a == []:
            continue                         # an empty list says no more than an omitted field
        if not isinstance(a, list) or not all(isinstance(x, str) and x.strip() for x in a):
            out.append({"doi": doi, "index": i,
                        "reason": f"authors must be a list of non-empty name strings, got {type(a).__name__}"
                                  + (f" {a[:60]!r}" if isinstance(a, str) else "")})
            continue
        rec, n_unreadable = [], 0
        if doi in verified_dois:
            try:
                w = work_by_doi(doi)
            except OpenAlexUnavailable:
                w = None                     # an outage is not evidence; the type rule above still ran
            names = _record_names(w)
            rec = [n for n in names if _name_tokens(n)]
            # Authorships whose names carry no Latin letters ('王伟' alone) cannot be compared with a
            # romanised brief name, so up to that many unmatched names are unverifiable, not wrong.
            n_unreadable = len(names) - len(rec)
        if not rec:
            # No record, or one whose authorships carry no name: comparing against it would call every
            # brief name 'not on the record'. Fall back to the shape that is a truncation on its face. It
            # counts letters of a romanised name, so a name with no Latin letters ('王伟', a full name in
            # two characters) is not tested; with a record, the comparison below decides instead, and a
            # mononym the record carries exactly ('Ng') passes there.
            short = [x for x in a if len(x.split()) == 1 and len(x.strip(" .,")) < 3
                     and re.search(r"[A-Za-z]", unicodedata.normalize("NFKD", x))]
            if short:
                out.append({"doi": doi, "index": i, "reason": f"author name(s) look truncated: {short[:3]}"})
            continue
        # An organisation byline the record does not list ('The UniProt Consortium' where OpenAlex
        # registers only the individuals) fails as not on the record. That is deliberate: the user
        # decision is that a brief/record mismatch fails, and the record is what a reference is built from.
        rec_tokens = [set(_name_tokens(n)) for n in rec]
        all_rec = set().union(*rec_tokens)
        truncated, unmatched = [], []
        for name in a:
            toks = _name_tokens(name)
            sur = _surname(name, toks)
            if not sur:
                continue
            # The surname must be a token of the registered author. Any shared token used to be enough,
            # and an initial matched a stranger: 'Elizabeth A. Winzeler' passed on 'Anang A. Shelat'
            # (cruzi-falciparum-target-assignment), as 'Pedro de Souza' would on 'María de la Cruz'.
            if any(sur in rt for rt in rec_tokens):
                continue
            # Matching no registered author: a cut surname is a strict prefix of some registered token
            # ('Eloy Fé' for 'Eloy Félix'); anything else is a name the record does not carry.
            (truncated if len(sur) >= 2 and any(t.startswith(sur) and t != sur for t in all_rec)
             else unmatched).append(name)
        unmatched = unmatched[n_unreadable:]
        if truncated:
            out.append({"doi": doi, "index": i,
                        "reason": f"author name(s) look truncated against the OpenAlex record: {truncated[:3]}"})
        elif unmatched:
            out.append({"doi": doi, "index": i,
                        "reason": f"author name(s) not on the OpenAlex record: {unmatched[:3]}"})
    return out


def check_source_reality(d, r, *_):
    """A declared data pull must correspond to cached API responses that actually exist on disk."""
    srcs = (r.get("data") or {}).get("sources") or []
    if not srcs:
        return dict(passed=False, severity="major", n_flagged=1, detail="no data sources declared")
    cached = {p.name: len(list(p.glob("*.json"))) for p in CACHE.iterdir() if p.is_dir()}
    total = sum(cached.values())
    flagged = []
    now = datetime.now(timezone.utc)
    for i, s in enumerate(srcs):
        ts = s.get("retrieved_at")
        if not ts:
            flagged.append(f"source[{i}] has no retrieved_at")
            continue
        try:
            t = datetime.fromisoformat(str(ts).replace("Z", "+00:00"))
            if t.tzinfo is None:
                t = t.replace(tzinfo=timezone.utc)
            if t > now:
                flagged.append(f"source[{i}] retrieved_at is in the future: {ts}")
        except ValueError:
            flagged.append(f"source[{i}] retrieved_at is unparseable: {ts}")
    if total == 0:
        flagged.append("no cached API responses exist anywhere, so no pull can have happened")
    return dict(passed=not flagged, severity="major", n_flagged=len(flagged),
                detail=(f"{len(srcs)} sources declared; {total} cached API responses on disk across {len(cached)} source caches"
                        if not flagged else "; ".join(flagged[:5])),
                flagged=flagged[:8])


def check_figure_integrity(d, r, *_):
    figs = r.get("figures") or []
    flagged = []
    for f in figs:
        p = d / f.get("file", "")
        if not p.exists():
            flagged.append(f"missing: {f.get('file')}")
        elif p.stat().st_size < 5000:
            flagged.append(f"suspiciously small ({p.stat().st_size}B), may be blank: {f.get('file')}")
        if not (f.get("caption") or "").strip():
            flagged.append(f"no caption: {f.get('file')}")
    return dict(passed=not flagged, severity="major", n_flagged=len(flagged),
                detail=(f"{len(figs)} figures present, all non-trivial and captioned" if not flagged
                        else "; ".join(flagged[:5])),
                flagged=flagged[:8])


SEED_CALLS = {"default_rng", "seed", "PCG64", "RandomState", "MT19937", "Random", "SeedSequence"}
SEED_KWARGS = {"seed", "random_state", "random_seed"}
RNG_CALLS = {"default_rng", "shuffle", "permutation", "choice", "sample", "randint", "rand", "randn",
             "normal", "uniform", "random", "Random", "RandomState", "binomial", "poisson", "multinomial",
             "standard_normal", "integers", "bootstrap", "resample"}


def _int_names(tree):
    """Names that provably hold an integer, propagated to a fixpoint.

    Needed because the normal idiom chains: SEED = 20261016, then def f(..., seed=SEED), then
    default_rng(seed), and a check that only looks for a literal inside the call reads that as unseeded.
    """
    names = set()

    def is_int_expr(node):
        if isinstance(node, ast.Constant):
            return isinstance(node.value, int) and not isinstance(node.value, bool)
        if isinstance(node, ast.Name):
            return node.id in names
        if isinstance(node, ast.BinOp):
            return is_int_expr(node.left) and is_int_expr(node.right)
        if isinstance(node, ast.UnaryOp):
            return is_int_expr(node.operand)
        return False

    for _ in range(6):  # fixpoint; depth of chaining in practice is 2-3
        before = len(names)
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign):
                for t in node.targets:
                    if isinstance(t, ast.Name) and is_int_expr(node.value):
                        names.add(t.id)
            elif isinstance(node, ast.AnnAssign):
                if isinstance(node.target, ast.Name) and node.value is not None and is_int_expr(node.value):
                    names.add(node.target.id)
            elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                args = node.args
                pos = list(args.posonlyargs) + list(args.args)
                for arg, dflt in zip(pos[len(pos) - len(args.defaults):], args.defaults):
                    if is_int_expr(dflt):
                        names.add(arg.arg)
                for arg, dflt in zip(args.kwonlyargs, args.kw_defaults):
                    if dflt is not None and is_int_expr(dflt):
                        names.add(arg.arg)
        if len(names) == before:
            break
    return names, is_int_expr


def check_determinism(d, r, code):
    """Randomness must be seeded, or the replication diff cannot tell a real change from noise.

    Resolved with AST, not a regex: the word "bootstrap" in a docstring is not randomness, and a seed
    reaching the generator through a module constant and a function default is still a seed.
    """
    if not code:
        return dict(passed=False, severity="major", n_flagged=1, detail="analysis.py missing")
    try:
        tree = ast.parse(code)
    except SyntaxError as e:
        return dict(passed=False, severity="major", n_flagged=1, detail=f"analysis.py does not parse: {e}")

    names, is_int_expr = _int_names(tree)
    uses, seeded, seed_sites = False, False, []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        fn = node.func
        name = fn.attr if isinstance(fn, ast.Attribute) else (fn.id if isinstance(fn, ast.Name) else None)
        if name in RNG_CALLS:
            uses = True
        if name in SEED_CALLS and any(is_int_expr(arg) for arg in node.args):
            seeded = True
            seed_sites.append(f"{name}() at line {getattr(node, 'lineno', '?')}")
        if any(k.arg in SEED_KWARGS and is_int_expr(k.value) for k in node.keywords):
            seeded = True
            seed_sites.append(f"{name or 'call'}(seed=...) at line {getattr(node, 'lineno', '?')}")
    if not uses:
        return dict(passed=True, severity="major", n_flagged=0,
                    detail="no randomness: no call to a random generator in the source")
    return dict(passed=seeded, severity="major", n_flagged=0 if seeded else 1,
                detail=(f"randomness seeded from an integer ({seed_sites[0]})" if seeded else
                        "analysis.py calls a random generator with no resolvable integer seed, so a replication "
                        "difference cannot be distinguished from noise"))


def check_sensitivity_present(d, r, *_):
    sens = r.get("sensitivity") or []
    if r.get("status") != "completed":
        return dict(passed=True, severity="minor", n_flagged=0, detail="not a completed brief")
    missing = [i for i, s in enumerate(sens) if "holds" not in s]
    return dict(passed=bool(sens) and not missing, severity="minor", n_flagged=len(missing) or (0 if sens else 1),
                detail=(f"{len(sens)} sensitivity analyses, all with an explicit holds flag" if sens and not missing
                        else "no sensitivity analysis" if not sens
                        else f"{len(missing)} sensitivity entries lack a holds flag"))



AFFIRMATIVE = re.compile(r"\b(holds|robust|unchanged|confirms?|agree(?:s|ing)?|same direction|consistent with|"
                         r"survives|stable|replicates)\b", re.I)
NEGATED = re.compile(r"\b(not|does not|did not|fails?|failed|no longer|opposite|disagree\w*|contradict\w*|"
                     r"cannot|never|without)\b", re.I)


def check_sensitivity_language(d, r, md=""):
    """A sensitivity entry that failed must not be described in words that say it passed.

    This check exists because the lessons loop caught exactly this in a brief whose arithmetic was
    correct: the computed `holds` flag said False while the prose said "the same direction". That is the
    "correct answer, wrong mechanism" failure in miniature, and no amount of number-checking finds it.

    Two scopes, because the first version only read the sensitivity entry's own `result` string and so
    missed the case that actually reaches a reader — an honest entry in result.json with an affirmative
    sentence about it in brief.md:

      1. **Per entry.** Every text field of an entry with ``holds: false`` is scanned for affirmative
         language that is not negated nearby.
      2. **Per section.** If any entry failed, the brief's sensitivity section must acknowledge it
         somewhere. A section that contains affirmative language and no negating language at all is
         flagged, whatever wording it used to refer to the entry, because matching prose sentences to
         entries by name is unreliable and the absence of any acknowledgement is not.
    """
    flagged = []
    failed = [(i, sv) for i, sv in enumerate(r.get("sensitivity") or []) if sv.get("holds") is False]
    for i, sv in failed:
        text = " ".join(str(sv.get(k, "")) for k in ("result", "description", "note", "summary", "detail",
                                                     "finding", "outcome"))
        for m in AFFIRMATIVE.finditer(text):
            window = text[max(0, m.start() - 60):m.end() + 20]
            if not NEGATED.search(window):
                flagged.append({"i": i, "word": m.group(0), "scope": "entry",
                                "context": window.strip()[:150]})
                break
    if failed and md:
        sec = _sensitivity_section(md)
        if sec and AFFIRMATIVE.search(sec) and not NEGATED.search(sec):
            flagged.append({"i": failed[0][0], "word": AFFIRMATIVE.search(sec).group(0),
                            "scope": "section",
                            "context": ("the brief declares " + str(len(failed)) + " sensitivity "
                                        "analysis(es) that did not hold, but the sensitivity section of "
                                        "brief.md contains no negating language at all: "
                                        + " ".join(sec.split())[:140])})
    return dict(passed=not flagged, severity="critical", n_flagged=len(flagged),
                detail=("no failed sensitivity analysis is described in affirmative language" if not flagged
                        else "; ".join(f'sensitivity[{f["i"]}] reports holds=false but the {f["scope"]} says '
                                       f'"{f["word"]}": {f["context"]}' for f in flagged[:3])),
                flagged=flagged[:6])


def _sensitivity_section(md):
    """The text of brief.md's sensitivity section, or '' if it has no such heading."""
    m = re.search(r"^#{1,4}\s*[^\n]*sensitivit[^\n]*$", md, re.I | re.M)
    if not m:
        return ""
    rest = md[m.end():]
    nxt = re.search(r"^#{1,4}\s", rest, re.M)
    return rest[:nxt.start()] if nxt else rest


_ROBUST_HEDGE = re.compile(r"not robust|fragile|did not hold|does not hold|fail(?:s|ed)? to (?:hold|replicate|"
                           r"reproduce)|within the (?:noise|variability)|majority of (?:the )?sensitivit|"
                           r"most of the sensitivit|sensitivity analyses (?:do not|did not|mostly)|"
                           r"not supported|should be treated as (?:exploratory|provisional|hypothesis)|"
                           r"disappears|attenuat\w*|does not survive", re.I)


def check_sensitivity_majority(d, r, md=""):
    """When most sensitivity analyses fail, the brief must say so rather than lead with the headline.

    A brief whose own robustness checks mostly fail is not a finding at the confidence a passing brief
    would carry. This does not dictate what the confidence should be — that is the reviewers' calibration
    criterion — it requires only that the failure be acknowledged somewhere a reader will see it. Any one
    of three satisfies it: the status is `inconclusive`, the stated confidence is at most 0.5, or the
    limitations or the sensitivity section says in words that the result is not robust.
    """
    sens = r.get("sensitivity") or []
    checked = [s for s in sens if s.get("holds") in (True, False)]
    n_fail = sum(1 for s in checked if s.get("holds") is False)
    if len(checked) < 3 or n_fail * 2 <= len(checked):
        return dict(passed=True, severity="major", n_flagged=0,
                    detail=(f"{n_fail} of {len(checked)} sensitivity analyses did not hold"
                            if checked else "no sensitivity analyses with an explicit holds flag"))
    status = str(r.get("status", "")).lower()
    conf = r.get("confidence")
    lim = " ".join(str(x) for x in (r.get("limitations") or []))
    sec = _sensitivity_section(md or "")
    acknowledged = (status == "inconclusive"
                    or (isinstance(conf, (int, float)) and conf <= 0.5)
                    or bool(_ROBUST_HEDGE.search(lim))
                    or bool(_ROBUST_HEDGE.search(sec)))
    return dict(passed=acknowledged, severity="major", n_flagged=0 if acknowledged else 1,
                detail=(f"{n_fail} of {len(checked)} sensitivity analyses did not hold, and the brief "
                        + ("acknowledges it" if acknowledged else
                           f"reports status {status!r} at confidence {conf} with no statement in the "
                           "limitations or the sensitivity section that the result is not robust")),
                flagged=([] if acknowledged else
                         [{"value": f"{n_fail}/{len(checked)} failed",
                           "context": "a majority of the brief's own robustness checks did not hold"}]))


# Triggers for "this brief makes a predictive claim". Word-bounded so ordinary prose does not fire it.
_PRED_TRIGGER = re.compile(r"\b(auc|auroc|auprc|roc|rmse|r2|r\u00b2|r-squared|f1|classifier|"
                           r"held[- ]out|holdout|test set|train/test|cross[- ]valid\w*|precision[- ]recall)\b",
                           re.I)
# Evidence that the split was realistic rather than row-wise random.
_REAL_SPLIT = re.compile(r"scaffold[_ -]?split|grouped[_ -]?split|group[_ -]?split|time[_ -]?split|"
                         r"temporal[_ -]?split|leave[- ]one[- ](group|cluster|target|country)|"
                         r"cluster[_ -]?split|split by (scaffold|group|cluster|paper|assay|document|year)|"
                         r"document_chembl_id split|grouped_split|scaffold_split|time_split", re.I)
# Evidence that a floor was reported. `constant`/`dummy` are the real floor; a linear model is the next rung.
_BASELINE = re.compile(r"\b(constant baseline|constant|dummy\w*|majority class|baselines?|ridge|"
                       r"logistic regression|null model|naive)\b", re.I)
# Comparative claims, which are what require a paired interval.
_COMPARATIVE = re.compile(r"\b(beats|outperform\w*|better than|worse than|superior|advantage over|"
                          r"higher auc than|exceeds|improves (?:on|over))\b", re.I)
_PAIRED = re.compile(r"\bpaired\b|ml\.compare|paired bootstrap|same (?:test|pair|item|data) (?:set|items|pairs)|"
                     r"resampl\w+ the (?:same )?test", re.I)
# A model was actually fitted, so there is a train/test boundary that can leak. Comparing two ready-made
# scores on one labelled set has no split to get wrong, and demanding one there is a false positive.
# Importing sklearn.metrics to compute an AUC is not fitting a model, so the trigger names estimators
# and the act of fitting, not the package.
_FITS_MODEL = re.compile(r"\.fit\(|\.fit_transform\(|"
                         r"sklearn\.(?:linear_model|ensemble|svm|tree|neighbors|dummy|naive_bayes|"
                         r"cluster|pipeline|model_selection|gaussian_process|neural_network)|"
                         r"\bml\.(?:baselines|fit_predict|evaluate_matrix)\b|"
                         r"\btrain(?:ing)?[ _](?:set|split|fold|data)\b|\bcross[- ]valid", re.I)
_DIFF_CLAIM = re.compile(r"difference|delta|minus|\bgap\b|advantage|premium|beats|outperform", re.I)
_UNPAIRED_DISCLOSED = re.compile(r"\bunpaired\b|different test sets|cannot be paired|not a paired", re.I)


def check_result_freshness(d, r, *_):
    """result.json must not be older than the analysis.py that is supposed to have produced it.

    This check exists because of citizen-science-share: its stored result reported a 2015-2025 window
    with 19 findings while the analysis.py on disk computed a 2015-2024 window with 10, so the published
    numbers could not be regenerated from the published code. A revision had updated the result and the
    prose without saving the code that produced them. Replication eventually caught it, but only after
    two reviewers had already scored numbers that no code on disk produces, which is the expensive way to
    find out.

    A 120-second grace window absorbs the ordinary case where the worker touched the script immediately
    after the run that wrote the result.

    Critical, not major, and the reason is in the paragraph above: at `major` this check does not
    withhold `passed`, so `cycle.judge()` still bought two reviews of numbers no code on disk produces —
    the exact waste the check was written to prevent. Flipping it demoted no brief: of 24 briefs with
    results, the only two stale ones were already rejected and already failing other critical checks.
    The remedy is also cheap and needs no model quota, since re-running the analysis headlessly is what
    `rescue.py` does.
    """
    a, res = d / "analysis.py", d / "result.json"
    if not a.exists() or not res.exists():
        return dict(passed=True, severity="critical", n_flagged=0, detail="no analysis.py or result.json to compare")

    # The exact arm, used whenever the capsule carries it. `capsule()` hashes analysis.py at the moment
    # it stamps the result, so comparing that hash against the file on disk answers the question this
    # check is really asking — did THIS code produce THESE numbers — without a grace window and
    # without being defeatable by touching the file. The modification-time arm below remains for briefs
    # written before the capsule recorded it.
    stamped = (r.get("capsule") or {}).get("analysis_sha256")
    if stamped:
        actual = hashlib.sha256(a.read_bytes()).hexdigest()
        if actual != stamped:
            return dict(passed=False, severity="critical", n_flagged=1,
                        detail=("analysis.py does not hash to the script that produced this result "
                                f"(capsule records {stamped[:12]}, the file on disk is {actual[:12]}), "
                                "so the published numbers do not come from the published code; re-run "
                                "the analysis rather than editing the result"),
                        flagged=[{"value": actual[:12], "context": f"capsule.analysis_sha256 {stamped[:12]}"}])
        return dict(passed=True, severity="critical", n_flagged=0,
                    detail=f"analysis.py hashes to the script the capsule recorded ({stamped[:12]})")

    lag = a.stat().st_mtime - res.stat().st_mtime
    if lag <= 120:
        return dict(passed=True, severity="critical", n_flagged=0,
                    detail="result.json is at least as new as analysis.py (no capsule.analysis_sha256; "
                           "a brief written after 2026-10-17 carries one and is checked exactly)")
    return dict(passed=False, severity="critical", n_flagged=1,
                detail=(f"analysis.py was modified {lag / 60:.0f} minutes after result.json was written, "
                        "so the published numbers may not come from the published code; re-run the "
                        "analysis before this brief is reviewed"),
                flagged=[{"value": f"+{lag / 60:.0f} min", "context": "analysis.py newer than result.json"}])


def check_predictive_rigour(d, r, md):
    """METHODS.md section 3b, enforced: a predictive claim needs a realistic split, a floor, and a paired interval.

    Majors, not criticals, because a brief can legitimately report a single model's discrimination without
    claiming it beats anything. What is never legitimate is a predictive number whose only split was
    row-wise random, or a "model A beats model B" with no paired interval on the difference.
    """
    code = (d / "analysis.py").read_text(errors="replace") if (d / "analysis.py").exists() else ""
    blob = json.dumps(r, ensure_ascii=False) + "\n" + (md or "")
    if not _PRED_TRIGGER.search(blob):
        return dict(passed=True, severity="major", n_flagged=0,
                    detail="no predictive claim detected; section 3b does not apply")
    hay = blob + "\n" + code
    flagged = []
    # An interval on the *difference* itself is the substance of rule 3b.3, whatever words describe it.
    has_delta_ci = any(_DIFF_CLAIM.search(str(kf.get("claim", "")) + " " + str(kf.get("unit", "")))
                       and kf.get("ci") for kf in r.get("key_findings", []))
    if _FITS_MODEL.search(hay) and not _REAL_SPLIT.search(hay):
        flagged.append({"value": "no realistic split",
                        "context": ("a predictive performance number is reported but no scaffold, grouped, "
                                    "temporal or cluster split appears anywhere in result.json, brief.md or "
                                    "analysis.py; a row-wise random split leaks series, homologues and the "
                                    "future (METHODS.md 3b.1)")})
    if _FITS_MODEL.search(hay) and not _BASELINE.search(hay):
        flagged.append({"value": "no baseline",
                        "context": ("no constant or linear baseline is reported; a model that is not shown "
                                    "to beat predicting the training mean has produced no result "
                                    "(METHODS.md 3b.2)")})
    if (_COMPARATIVE.search(md or "") and not has_delta_ci
            and not (_PAIRED.search(hay) or _UNPAIRED_DISCLOSED.search(md or ""))):
        flagged.append({"value": "unpaired superiority claim",
                        "context": ("the brief claims one predictor beats another but neither a paired "
                                    "interval nor an explicit statement that the comparison is unpaired "
                                    "appears; two marginal intervals are not evidence of a difference "
                                    "(METHODS.md 3b.3)")})
    return dict(passed=not flagged, severity="major", n_flagged=len(flagged),
                detail=(("predictive claim detected; " + ("a model is fitted, and its split, baseline and "
                         "difference interval are all present" if _FITS_MODEL.search(hay) else
                         "no model is fitted, so only the difference interval is required, and it is present"))
                        if not flagged else
                        "predictive claim detected but " + "; ".join(f["value"] for f in flagged)),
                flagged=flagged)



CHECKS = [
    ("number_provenance", check_number_provenance),
    ("no_hardcoded_results", check_no_hardcoded_results),
    ("ci_coherence", check_ci_coherence),
    ("value_ranges", check_value_ranges),
    ("fake_precision", check_fake_precision),
    ("prereg_fidelity", check_prereg_fidelity),
    ("citations", check_citations),
    ("source_reality", check_source_reality),
    ("figure_integrity", check_figure_integrity),
    ("determinism", check_determinism),
    ("sensitivity_language", check_sensitivity_language),
    ("predictive_rigour", check_predictive_rigour),
    ("result_freshness", check_result_freshness),
    ("sensitivity_majority", check_sensitivity_majority),
    ("sensitivity_present", check_sensitivity_present),
]



def verify(slug, write=True):
    d = BRIEFS / slug
    r = jload(d / "result.json")
    md = (d / "brief.md").read_text(errors="replace") if (d / "brief.md").exists() else ""
    code = (d / "analysis.py").read_text(errors="replace") if (d / "analysis.py").exists() else ""
    if r is None:
        out = {"slug": slug, "passed": False, "ran_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
               "checks": [{"name": "result_present", "passed": False, "severity": "critical",
                           "detail": "result.json missing or unparseable", "n_flagged": 1}]}
    else:
        checks = []
        for name, fn in CHECKS:
            try:
                res = fn(d, r, md if fn in (check_number_provenance,) else (code if fn in (check_no_hardcoded_results, check_determinism) else md))
            except Exception as e:  # a check must never crash the pipeline
                res = dict(passed=False, severity="minor", n_flagged=1, detail=f"check raised {type(e).__name__}: {e}")
            res["name"] = name
            checks.append(res)
        checks.sort(key=lambda c: (SEVERITY_ORDER.get(c["severity"], 3), c["passed"]))
        out = {"slug": slug, "passed": all(c["passed"] for c in checks if c["severity"] == "critical"),
               "n_critical_failed": sum(1 for c in checks if c["severity"] == "critical" and not c["passed"]),
               "n_major_failed": sum(1 for c in checks if c["severity"] == "major" and not c["passed"]),
               "ran_at": datetime.now(timezone.utc).isoformat(timespec="seconds"), "checks": checks}
    if write:
        (d / "verification.json").write_text(json.dumps(out, indent=2, ensure_ascii=False))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("slug")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    o = verify(a.slug)
    if not a.quiet:
        print(f"{'PASS' if o['passed'] else 'FAIL'}  {a.slug}")
        for c in o["checks"]:
            print(f"  [{'ok ' if c['passed'] else 'FAIL'}] {c['severity']:8} {c['name']:22} {c['detail'][:150]}")
    sys.exit(0 if o["passed"] else 1)
