"""Every number in a manuscript is resolved from a brief's `result.json`, never typed.

Why this exists. The brief verifier already refuses a `key_findings` value that appears as a typed
literal in `analysis.py`, because a number that no code reproduces is a number nobody can check. A
manuscript composed from eight briefs has exactly the same failure mode one level up, and worse: the
briefs keep being re-run. A paper that quotes "71.05%" as prose is correct until `structure-coverage-shift`
is replicated against a newer UniProt release, and then it is wrong silently, in a PDF, under our names.

So manuscript prose carries tokens, not numbers:

    newly covered fraction of {{n structure-coverage-shift/0}} reviewed proteins was
    {{v structure-coverage-shift/0 |.1f}}% ({{ci structure-coverage-shift/0}})

and `resolve()` substitutes from the live `result.json`. Three guarantees:

* **Fails closed.** An unresolvable token raises. It never renders as an empty string, a zero or the
  token text -- the three ways a missing measurement turns into a published claim.
* **A brief that did not pass its own gates cannot contribute a fact.** Verification and replication are
  checked at resolve time, so an unverified brief cannot reach a manuscript through this door.
* **Position is pinned to content.** `slug/3` is a positional reference into a list that a re-run may
  reorder, so the lockfile records the sha256 of the claim text that was at that index when the author
  wrote the sentence. If a re-run reorders or rewrites the findings, `check_lock()` fails loudly rather
  than letting the sentence keep its old number or silently acquire a new one.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
BRIEFS = REPO / "briefs"

# {{v slug/idx |.2f}} / {{ci slug/idx}} / {{n slug/idx}} / {{claim slug/idx}} / {{unit slug/idx}}
TOKEN = re.compile(
    r"\{\{\s*(?P<kind>v|ci|n|claim|unit|method|effect)\s+"
    r"(?P<slug>[a-z0-9][a-z0-9-]*)\s*/\s*(?P<idx>\d+)\s*"
    r"(?:\|\s*(?P<fmt>[^}\s]+)\s*)?\}\}"
)
KINDS = ("v", "ci", "n", "claim", "unit", "method", "effect")

# {{at slug:dotted.path |.4f}} -- a numeric value anywhere in a brief's result.json.
#
# Why this exists. The tokens above index `key_findings` only, so a number living anywhere else in a
# result -- a sensitivity analysis, a provenance count, a per-stratum rate under `result["human"]["strata"]`
# -- could not be resolved at all. Authors therefore typed those numbers and declared them in
# `literals_allowed`, which suppresses the typed-results check but locks nothing: a brief re-run that
# moved one of them left the manuscript silently wrong, which is exactly the failure this layer exists
# to prevent, displaced one step. Found by the adversarial review of `genomic-ancestry-representation`,
# whose fixer reported it rather than working around it.
#
# Path segments are dict keys or non-negative list indices. A list index is positional and a re-run may
# reorder the list, so an `at` token is locked on the VALUE it rendered: any change to it fails the build
# and asks a human to re-read the sentence. There is no claim text to hash for an arbitrary path, so the
# lock is deliberately stricter than for a key finding, not looser.
AT_TOKEN = re.compile(
    r"\{\{\s*at\s+(?P<slug>[a-z0-9][a-z0-9-]*)\s*:\s*(?P<path>[A-Za-z0-9_][A-Za-z0-9_.\-]*)\s*"
    r"(?:\|\s*(?P<fmt>[^}\s]+)\s*)?\}\}"
)
# Every token form, for code that must strip or detect tokens rather than resolve them. Anything that
# scans prose for typed numbers has to use this: an unstripped `{{at brief:sensitivity.2.value}}` would
# otherwise have its path digits read as hand-typed measurements.
#
# Built with the named groups removed: both patterns name `slug` and `fmt`, and one regex may not define
# a group name twice. Use `token_slugs()` when the slug is needed rather than matching this.
def _unnamed(p: str) -> str:
    return re.sub(r"\(\?P<\w+>", "(?:", p)


ANY_TOKEN = re.compile(f"(?:{_unnamed(TOKEN.pattern)})|(?:{_unnamed(AT_TOKEN.pattern)})")


def token_slugs(text: str) -> set[str]:
    """Every brief slug quoted by any token form."""
    return ({m.group("slug") for m in TOKEN.finditer(text)}
            | {m.group("slug") for m in AT_TOKEN.finditer(text)})


class FactError(ValueError):
    """A token could not be resolved to a measurement. Never swallow this."""


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _gate(slug: str, *, require_replication: bool = True) -> dict:
    """What the brief's own three gates say. A paper may not quote a brief that failed them."""
    d = BRIEFS / slug
    if not (d / "result.json").is_file():
        raise FactError(f"{slug}: no result.json, so it has no measurements to quote")
    ver = d / "verification.json"
    rep = d / "replication.json"
    out = {"verify": None, "replication": None}
    if ver.is_file():
        try:
            out["verify"] = bool(json.loads(ver.read_text()).get("passed"))
        except Exception as e:                       # a gate file we cannot read is not a gate that passed
            raise FactError(f"{slug}: verification.json is unreadable ({type(e).__name__}), "
                            f"which is not the same as a brief that passed verification") from e
    if rep.is_file():
        try:
            out["replication"] = bool(json.loads(rep.read_text()).get("ok"))
        except Exception as e:
            raise FactError(f"{slug}: replication.json is unreadable ({type(e).__name__})") from e
    if out["verify"] is not True:
        raise FactError(f"{slug}: verification is {out['verify']!r}, not True. A brief that did not pass "
                        f"the deterministic verifier cannot contribute a number to a manuscript. "
                        f"Re-run `orchestrator/verify.py {slug}` and fix what it reports.")
    if require_replication and out["replication"] is not True:
        raise FactError(f"{slug}: replication is {out['replication']!r}, not True. An unreplicated "
                        f"measurement may be quoted only with require_replication=False, and the "
                        f"manuscript must then say so in its limitations.")
    return out


class FactIndex:
    """The measurements a manuscript is allowed to quote, keyed `slug/index`."""

    def __init__(self, slugs, *, require_replication: bool = True):
        self.slugs = list(dict.fromkeys(slugs))
        self.require_replication = require_replication
        self.briefs: dict[str, dict] = {}
        self.gates: dict[str, dict] = {}
        for s in self.slugs:
            self.gates[s] = _gate(s, require_replication=require_replication)
            self.briefs[s] = json.loads((BRIEFS / s / "result.json").read_text())

    # -- lookup ---------------------------------------------------------------

    def finding(self, slug: str, idx: int) -> dict:
        if slug not in self.briefs:
            raise FactError(f"{slug}: not a contributing brief of this paper (have: "
                            f"{', '.join(self.slugs)}). Add it to the registry entry, so that its "
                            f"gates are checked, rather than quoting it from outside the index.")
        kf = self.briefs[slug].get("key_findings") or []
        if not 0 <= idx < len(kf):
            raise FactError(f"{slug}/{idx}: that brief has {len(kf)} key findings, so index {idx} "
                            f"does not exist")
        return kf[idx]

    def value(self, slug: str, idx: int):
        f = self.finding(slug, idx)
        v = f.get("value")
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            raise FactError(f"{slug}/{idx}: value is {v!r}, not a number. A categorical result belongs "
                            f"in the claim text; quote a count or a share instead.")
        if v != v or v in (float("inf"), float("-inf")):
            raise FactError(f"{slug}/{idx}: value is {v!r}. NaN and infinity are not measurements, and "
                            f"every NaN comparison is False, so this would pass every check downstream.")
        return v

    def n(self, slug: str, idx: int) -> int:
        f = self.finding(slug, idx)
        n = f.get("n")
        if isinstance(n, bool) or not isinstance(n, int) or n < 0:
            raise FactError(f"{slug}/{idx}: n is {n!r}. A number with no sample size behind it is not "
                            f"quotable -- say what it was measured on.")
        return n

    def ci(self, slug: str, idx: int) -> str:
        f = self.finding(slug, idx)
        raw = f.get("ci")
        if raw in (None, "", "[None, None]"):
            raise FactError(f"{slug}/{idx}: no interval. Quote this with {{{{v ...}}}} and state in the "
                            f"text that no interval is estimable here, rather than printing an absent one.")
        return str(raw)

    def at_value(self, slug: str, path: str):
        """The numeric value at a dotted path in a brief's result.json. Refuses anything that is not one.

        Every refusal names what was actually found, because the failure an author meets most is a path
        that is off by one segment, and "not found" alone sends them back to read 50 KB of JSON.
        """
        if slug not in self.briefs:
            raise FactError(f"{slug}: not a contributing brief of this paper (have: "
                            f"{', '.join(self.slugs)}). Add it to the registry entry, so that its "
                            f"gates are checked, rather than quoting it from outside the index.")
        node, walked = self.briefs[slug], []
        for seg in path.split("."):
            if seg == "":
                raise FactError(f"{slug}:{path}: empty path segment")
            if isinstance(node, dict):
                if seg not in node:
                    have = ", ".join(sorted(map(str, node))[:12])
                    raise FactError(f"{slug}:{path}: no key {seg!r} under "
                                    f"{'.'.join(walked) or '<root>'} (have: {have})")
                node = node[seg]
            elif isinstance(node, list):
                if not seg.isdigit():
                    raise FactError(f"{slug}:{path}: {'.'.join(walked) or '<root>'} is a list, so the "
                                    f"next segment must be an index, not {seg!r}")
                i = int(seg)
                if i >= len(node):
                    raise FactError(f"{slug}:{path}: index {i} past the end of "
                                    f"{'.'.join(walked) or '<root>'} (length {len(node)})")
                node = node[i]
            else:
                raise FactError(f"{slug}:{path}: {'.'.join(walked)} is a {type(node).__name__}, "
                                f"which has no {seg!r}")
            walked.append(seg)
        # bool is an int in Python; `True` would otherwise render as 1.
        if isinstance(node, bool) or not isinstance(node, (int, float)):
            raise FactError(f"{slug}:{path}: is {node!r} ({type(node).__name__}), not a number. Quote a "
                            f"count or a share; a categorical result belongs in prose that does not "
                            f"pretend to be a measurement.")
        if node != node or node in (float("inf"), float("-inf")):
            raise FactError(f"{slug}:{path}: is {node!r}. NaN and infinity are not measurements.")
        return node

    # -- rendering ------------------------------------------------------------

    @staticmethod
    def _fmt_num(v, fmt: str | None) -> str:
        if fmt:
            try:
                return format(v, fmt)
            except (ValueError, TypeError) as e:
                raise FactError(f"format spec {fmt!r} is not valid for {v!r}: {e}") from e
        # No spec: print what the value is, not a rounding we invented for it.
        if isinstance(v, int):
            return f"{v:,}"
        return f"{v:.4g}"

    def _ci_text(self, slug: str, idx: int, fmt: str | None) -> str:
        """Render as plain text. The renderer escapes what this returns, so emitting `95\\%` here
        produced `95\\textbackslash{}\\%` in the PDF -- a fact must never contain markup."""
        raw = self.ci(slug, idx)
        # Briefs write the interval either as `[lo, hi]` or as `[lo, hi] 95%`, so match the bracket
        # rather than every number in the string: a trailing confidence level made it a 3-number
        # string, the parse bailed out, and the raw brief text was printed instead -- which is why
        # one paper showed both `95% CI 65.3--76.2` and `[83.30, 95.04] 95%`.
        m = re.search(r"\[\s*(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s*,\s*"
                      r"(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s*\]", raw)
        if not m:
            raise FactError(f"{slug}/{idx}: interval {raw!r} is not of the form [lo, hi]; the brief "
                            f"must record a parsable interval rather than free text")
        lo, hi = float(m.group(1)), float(m.group(2))
        if lo == hi:
            raise FactError(f"{slug}/{idx}: interval [{lo}, {hi}] has zero width. A degenerate bootstrap "
                            f"is not a certainty -- report a one-sided bound or no interval, and say why.")
        if lo > hi:
            raise FactError(f"{slug}/{idx}: interval [{lo}, {hi}] is inverted")
        f = fmt or ".4g"
        return f"95% CI {format(lo, f)}--{format(hi, f)}"

    def render(self, kind: str, slug: str, idx: int, fmt: str | None = None) -> str:
        if kind == "v":
            return self._fmt_num(self.value(slug, idx), fmt)
        if kind == "n":
            return self._fmt_num(self.n(slug, idx), fmt)
        if kind == "ci":
            return self._ci_text(slug, idx, fmt)
        if kind in ("claim", "unit", "method", "effect"):
            key = {"claim": "claim", "unit": "unit", "method": "method", "effect": "effect_size"}[kind]
            val = self.finding(slug, idx).get(key)
            if not val:
                raise FactError(f"{slug}/{idx}: no {key!r} recorded in the brief")
            return str(val)
        raise FactError(f"unknown token kind {kind!r} (have: {', '.join(KINDS)})")

    # -- substitution ---------------------------------------------------------

    def resolve(self, text: str) -> tuple[str, dict]:
        """Substitute every token. Returns (prose, lock) and raises on the first token it cannot honour."""
        lock: dict[str, dict] = {}
        errors: list[str] = []

        def sub(m: re.Match) -> str:
            kind, slug, idx = m.group("kind"), m.group("slug"), int(m.group("idx"))
            fmt = m.group("fmt")
            try:
                out = self.render(kind, slug, idx, fmt)
            except FactError as e:
                errors.append(f"  {m.group(0)}\n      {e}")
                return m.group(0)
            f = self.finding(slug, idx)
            lock[m.group(0)] = {
                "kind": kind, "slug": slug, "index": idx, "fmt": fmt, "rendered": out,
                "claim_sha256": _sha(str(f.get("claim", ""))),
                "value": f.get("value"), "n": f.get("n"), "ci": f.get("ci"),
            }
            return out

        def sub_at(m: re.Match) -> str:
            slug, path, fmt = m.group("slug"), m.group("path"), m.group("fmt")
            try:
                v = self.at_value(slug, path)
                out = self._fmt_num(v, fmt)
            except FactError as e:
                errors.append(f"  {m.group(0)}\n      {e}")
                return m.group(0)
            lock[m.group(0)] = {"kind": "at", "slug": slug, "path": path, "fmt": fmt,
                                "rendered": out, "value": v}
            return out

        # `at` first, so that a key-finding token can never be half-matched inside an `at` path.
        prose = AT_TOKEN.sub(sub_at, text)
        prose = TOKEN.sub(sub, prose)
        if errors:
            raise FactError(f"{len(errors)} token(s) could not be resolved:\n" + "\n".join(errors))
        return prose, lock

    def check_lock(self, lock: dict) -> list[str]:
        """Re-resolve a lockfile against the briefs as they stand now. Returns human-readable drift."""
        drift = []
        for token, rec in sorted(lock.items()):
            if rec.get("kind") == "at":
                # No claim text exists for an arbitrary path, so the value itself is the lock: any change
                # means a human must re-read the sentence. Stricter than a key finding, by design.
                try:
                    now = self._fmt_num(self.at_value(rec["slug"], rec["path"]), rec.get("fmt"))
                except FactError as e:
                    drift.append(f"{token}: no longer resolvable -- {e}")
                    continue
                if now != rec["rendered"]:
                    drift.append(f"{token}: was {rec['rendered']!r}, the brief now says {now!r}. "
                                 f"There is no claim text behind a path to confirm the sentence is still "
                                 f"about the same thing, so re-read it before re-resolving.")
                continue
            slug, idx = rec["slug"], rec["index"]
            try:
                f = self.finding(slug, idx)
            except FactError as e:
                drift.append(f"{token}: {e}")
                continue
            if _sha(str(f.get("claim", ""))) != rec.get("claim_sha256"):
                drift.append(
                    f"{token}: the finding at {slug}/{idx} is no longer the one this sentence was "
                    f"written about. It now reads {str(f.get('claim'))[:90]!r}. The brief was re-run and "
                    f"its findings reordered or were rewritten -- re-resolve the manuscript, do not "
                    f"edit the number.")
                continue
            try:
                now = self.render(rec["kind"], slug, idx, rec.get("fmt"))
            except FactError as e:
                drift.append(f"{token}: no longer resolvable -- {e}")
                continue
            if now != rec["rendered"]:
                drift.append(f"{token}: was {rec['rendered']!r}, the brief now says {now!r}")
        return drift


def compare_locks(prev: dict | None, fresh: dict) -> tuple[list[dict], list[dict]]:
    """Drift between the lock a manuscript was last accepted against and the one just resolved.

    Returns (moved_claim, moved_value):

    * moved_claim -- a key-finding token now resolves to a finding with DIFFERENT claim text. The
      sentence is about a different finding than the one it was written about. Critical.
    * moved_value -- same claim (or an `at` path, which has none), different rendered text. The number in
      the sentence changed under it, and a human has to re-read it: "rose" may now be "fell", or a phrase
      like "an interval on the proportion" may now describe an interval on the count. Major.

    Why this exists. The lock was written on every build and read by nothing. `build_paper` resolved a
    fresh lock and checked the briefs against THAT lock, so `fact_lock` compared each brief with itself
    and could never fail. The claim that a re-run which reorders findings "fails the build" was untrue
    from the start, and was found only when a planned brief revision raised the question of whether the
    build would notice. A check that cannot fire looks exactly like one that passes.

    Tokens present in only one of the two locks are edits to the manuscript, not drift, and are ignored.
    `prev` is None on a first build, which has nothing to drift from.
    """
    if not prev:
        return [], []
    moved_claim, moved_value = [], []
    for tok in sorted(set(prev) & set(fresh)):
        a, b = prev[tok], fresh[tok]
        if a.get("claim_sha256") and b.get("claim_sha256") and a["claim_sha256"] != b["claim_sha256"]:
            moved_claim.append({"token": tok, "was": a.get("rendered"), "now": b.get("rendered"),
                                "why": "this token now resolves to a finding with different claim text"})
        elif a.get("rendered") != b.get("rendered"):
            moved_value.append({"token": tok, "was": a.get("rendered"), "now": b.get("rendered"),
                                "why": "the brief now gives a different value; re-read the sentence"})
    return moved_claim, moved_value


def tokens_in(text: str) -> list[str]:
    return [m.group(0) for m in ANY_TOKEN.finditer(text)]
