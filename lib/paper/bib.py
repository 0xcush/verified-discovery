"""The bibliography a manuscript cites, pooled across its contributing briefs and DOI-verified.

Every brief already carries `related_work` with a `verified` flag set by `latam.openalex.verify_citations`,
because a fabricated DOI is a critical verifier failure at brief level. Pooling across eight briefs adds
two problems the brief level never had:

* **The same paper arrives under several spellings.** AlphaFold is cited by four of our structural briefs,
  and the DOI is the only key that collapses them -- titles differ in case, dashes and trailing periods.
  Dedup is on `norm_doi`, and a work with no DOI is kept but cannot be deduplicated, so it is reported.
* **A citation that was never checked is not a citation that passed, and the verdict is not where it
  looks like it is.** Only one brief of the thirty-four writes a `verified` flag onto each
  `related_work` item, so reading that field reported every verified DOI in the other thirty-three as
  unchecked -- the absence of a flag read as the absence of a check. The authoritative verdict is the
  `citations` check inside `verification.json`, which the deterministic verifier writes for every brief
  ("6 of 6 DOIs resolved in OpenAlex with matching titles"), and which fails a brief that cites a DOI
  OpenAlex cannot find. So the verdict is read from there, with the item flag and the capsule as
  corroboration, and a brief with no `citations` check at all is `unchecked`, never assumed passed.

Venue comes from OpenAlex, cached. A DOI whose venue does not resolve is emitted as `@misc` with its DOI
rather than as an `@article` with an invented journal name, and counted in `n_venue_unresolved`.
"""
from __future__ import annotations

import json
import re
import sys
import unicodedata
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "lib") not in sys.path:
    sys.path.insert(0, str(REPO / "lib"))

from latam.openalex import norm_doi, work_by_doi, summarize, OpenAlexUnavailable  # noqa: E402

_LATEX = {"&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_",
          "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}"}


def tex_escape(s: str) -> str:
    r"""Escape for LaTeX body text.

    The backslash has to go first, because every other replacement introduces one -- but replacing it
    directly with `\textbackslash{}` means the `{` and `}` of that very replacement are then escaped by
    the loop, and a backslash in body text came out as the literal text `\textbackslash\{\}`. So the
    backslash is parked on a sentinel the loop cannot match and restored afterwards.
    """
    if s is None:
        return ""
    SENTINEL = "\x00bs\x00"
    s = str(s).replace("\\", SENTINEL)
    for k, v in _LATEX.items():
        s = s.replace(k, v)
    return s.replace(SENTINEL, r"\textbackslash{}")


def _split_top(s: str, sep: str) -> list[str]:
    """Split on `sep` outside parentheses: "DNDi consortium (Epichem, Murdoch University)" is one name."""
    parts, depth, cur = [], 0, []
    for ch in s:
        depth += ch == "(" ; depth -= ch == ")"
        if ch == sep and depth <= 0:
            parts.append("".join(cur)); cur = []
        else:
            cur.append(ch)
    parts.append("".join(cur))
    return [x.strip() for x in parts if x.strip()]


def author_list(raw) -> list[str]:
    """Every shape a brief's `authors` arrives in, as a list of names.

    Briefs write a list, but some write one string, and BibTeX code that iterates a string iterates its
    characters: "Carolina Borsoi Moraes" was printed as `C and a and r and o and ...`, and the cite key
    came out as `c2014nitroheterocyclic`. That shipped in three papers' references.bib and passed every
    check, because each check read the entry and none read the author list. Strings seen in the corpus:
    one name; a comma list of full names; a comma list of "Surname AB"; a semicolon list; a consortium
    name with commas inside parentheses; and "Kim, Elliot" (surname first, one author). A single comma
    splits only when both sides are at least two words, which keeps the last shape whole.
    """
    if raw is None:
        return []
    if isinstance(raw, (list, tuple)):
        return [str(a).strip() for a in raw if a is not None and str(a).strip()]
    s = str(raw).strip()
    if not s:
        return []
    if ";" in s:
        return _split_top(s, ";")
    parts = _split_top(s, ",")
    if len(parts) == 2 and min(len(x.split()) for x in parts) < 2:
        return [s]
    return parts


def bib_name(name: str) -> str:
    """A name as BibTeX should see it. A corporate author is braced so BibTeX does not invert it into
    "consortium, DNDi lead Optimization" or treat the words inside its parentheses as given names."""
    t = tex_escape(name)
    return "{" + t + "}" if ("(" in name or len(name.split()) > 4) else t


# More than this many authors renders as the first ones plus "others" (et al.), not a page of names.
MAX_AUTHORS = 10


def surname_of(name) -> str:
    """The family name of an author as OpenAlex displays it, ASCII-folded for use in a key.

    Two shapes arrive in the same author list: "Guijin Son" and "Kim, Elliot". Taking the last word made
    the second one "Elliot", so `Correlated Errors in Large Language Models` keyed as
    `elliot2025correlated` and an author citing it by its first author's surname got a dangling key --
    which is how this was found. A comma marks the surname-first form. And accents are transliterated
    rather than deleted: `[^A-Za-z]` turned Ertürk into "ertrk", Krämer into "krmer", Bertrán into
    "bertrn". The rendered reference was never affected (BibTeX parses both author forms correctly);
    the key is the authoring interface, and a key that misnames the author causes citing errors.
    """
    s = str(name or "").strip()
    if not s:
        return "anon"
    fam = s.split(",", 1)[0] if "," in s else s.split()[-1]
    fam = unicodedata.normalize("NFKD", fam)
    fam = "".join(c for c in fam if not unicodedata.combining(c))
    return re.sub(r"[^A-Za-z]", "", fam).lower() or "anon"


def cite_key(entry: dict) -> str:
    """A stable, readable key: surname + year + first title word."""
    surname = surname_of((author_list(entry.get("authors")) or [None])[0])
    year = entry.get("year") or "nd"
    words = re.findall(r"[A-Za-z]{4,}", str(entry.get("title") or ""))
    stop = {"the", "and", "for", "with", "from", "that", "this", "into", "over", "under", "using"}
    tail = next((w.lower() for w in words if w.lower() not in stop), "work")
    return f"{surname}{year}{tail}"


class Bibliography:
    def __init__(self, fact_index, *, resolve_venues: bool = True):
        self.entries: dict[str, dict] = {}       # cite key -> entry
        self.no_doi: list[dict] = []
        self.refused: list[dict] = []            # verified is False -- a DOI OpenAlex could not find
        self.unchecked: list[dict] = []          # verification never ran
        self.venue_unresolved: list[str] = []
        self.venue_corrupt: list[str] = []       # a venue string arrived carrying U+FFFD
        self.by_slug: dict[str, list[str]] = {}
        self._resolved_venues = bool(resolve_venues)
        self._collect(fact_index)
        if resolve_venues:
            self._resolve_venues()

    @staticmethod
    def _citation_verdict(slug: str) -> tuple[bool | None, set]:
        """(all_passed, flagged_dois) from the brief's own deterministic citations check.

        `None` means the check is absent -- the gate did not run, which is not a pass."""
        f = REPO / "briefs" / slug / "verification.json"
        if not f.is_file():
            return None, set()
        try:
            checks = (json.loads(f.read_text()).get("checks") or [])
        except Exception:
            return None, set()
        c = next((c for c in checks if c.get("name") == "citations"), None)
        if c is None:
            return None, set()
        flagged = set()
        for item in (c.get("flagged") or []):
            d = norm_doi(item.get("doi") if isinstance(item, dict) else item)
            if d:
                flagged.add(d)
        return bool(c.get("passed")) and not c.get("n_flagged"), flagged

    def _collect(self, fact_index) -> None:
        seen: dict[str, str] = {}                # norm_doi -> cite key
        for slug in fact_index.slugs:
            keys = []
            gate_passed, flagged_dois = self._citation_verdict(slug)
            for w in (fact_index.briefs[slug].get("related_work") or []):
                d = norm_doi(w.get("doi"))
                cap = ((fact_index.briefs[slug].get("capsule") or {}).get("citations") or {})
                cap_ok = {norm_doi(v.get("doi")) for v in (cap.get("verified") or [])}
                # Precedence: an explicit item verdict either way, then the capsule's verified list,
                # then the brief's own citations gate. An explicit `verified: False` used to fall
                # through to the gate and, when the brief carried no citations check, came back
                # `unchecked` -- so a DOI a brief had already recorded as unfindable was reported as
                # merely unverified and still admitted to the bibliography.
                if w.get("verified") is False or (d and d in flagged_dois):
                    ver = False
                elif w.get("verified") is True or (d and d in cap_ok):
                    ver = True
                elif gate_passed is True:
                    ver = True
                elif gate_passed is False:
                    ver = False
                else:
                    ver = None
                rec = dict(w, doi=d, authors=author_list(w.get("authors")),
                    authors_source="brief", verified=ver, verdict_source=(
                    "item" if w.get("verified") is not None else
                    "capsule" if (d and d in cap_ok) else
                    "verification.json" if gate_passed is not None else "unchecked"),
                    from_brief=slug)
                if not d:
                    self.no_doi.append(rec)
                    continue
                if ver is False:
                    # Refused, not dropped: a brief citing a DOI the registry does not hold is a defect
                    # in that brief, and silently omitting it from the paper hides it.
                    self.refused.append(rec)
                    continue
                if ver is None:
                    self.unchecked.append(rec)
                if d in seen:
                    k = seen[d]
                    self.entries[k].setdefault("from_briefs", []).append(slug)
                    keys.append(k)
                    continue
                k = cite_key(rec)
                base, i = k, 2
                while k in self.entries:
                    k = f"{base}{chr(96 + i)}" if i <= 26 else f"{base}{i}"
                    i += 1
                rec["from_briefs"] = [slug]
                self.entries[k] = rec
                seen[d] = k
                keys.append(k)
            self.by_slug[slug] = keys

    # U+FFFD is what a decoder writes when it has already lost a character, so a string containing one
    # can never be correct and cannot be repaired without guessing. OpenAlex serves
    # `Revista de investigaci�n Cl�nica` for 10.24875/ric.20003239 -- the damage is in their
    # data, not in our decoding (`primary_location.source.display_name` carries it verbatim). Printing it
    # would put a corrupt journal name in a .bib a publisher ingests; "fixing" it would be inventing a
    # journal name, which this module refuses to do anywhere else.
    REPLACEMENT = "�"

    @staticmethod
    def _usable_venue(v) -> bool:
        return bool(v) and Bibliography.REPLACEMENT not in str(v)

    def _resolve_venues(self) -> None:
        for k, e in self.entries.items():
            try:
                w = work_by_doi(e["doi"])
            except (OpenAlexUnavailable, Exception):     # an outage must not block a build
                w = None
            # The registry's author list replaces the brief's: briefs carry hand-typed, truncated
            # strings ("..., Sarah K Keatle" cut mid-surname at a field limit), and the DOI was already
            # verified against this same record, so it is the authority for who wrote the work.
            names = [((a.get("author") or {}).get("display_name") or "").strip()
                     for a in ((w or {}).get("authorships") or [])]
            names = [n for n in names if n]
            if names:
                e["authors"] = names
                e["authors_source"] = "openalex"
            if e.get("venue"):
                if not self._usable_venue(e["venue"]):
                    # A brief supplied it, so it was never looked up; drop it rather than print it.
                    self.venue_corrupt.append(k)
                    e.pop("venue")
                    self.venue_unresolved.append(k)
                continue
            s = summarize(w) if w else None
            if s and self._usable_venue(s.get("venue")):
                e["venue"] = s["venue"]
                e.setdefault("year", s.get("year"))
                e["cited_by"] = s.get("cited_by")
            else:
                if s and s.get("venue"):
                    # Separated from "the service had no venue": the service HAD one and it was corrupt,
                    # which is worth knowing because it will not fix itself on a re-run.
                    self.venue_corrupt.append(k)
                self.venue_unresolved.append(k)

    # -- output ---------------------------------------------------------------

    def bibtex(self) -> str:
        out = ["% Generated by lib/paper/bib.py from the contributing briefs' related_work.",
               "% Every DOI here was verified against OpenAlex at brief level. Do not hand-edit:",
               "% add the citation to a brief's related_work and rebuild.", ""]
        for k in sorted(self.entries):
            e = self.entries[k]
            kind = "article" if e.get("venue") else "misc"
            names = author_list(e.get("authors"))
            if len(names) > MAX_AUTHORS:
                names = names[:MAX_AUTHORS] + ["others"]
            auth = " and ".join(n if n == "others" else bib_name(n) for n in names) or "{Unknown}"
            lines = [f"@{kind}{{{k},",
                     f"  author  = {{{auth}}},",
                     # Double-braced: the bibliography style lowercases titles, and a single brace
                     # printed "the chembl database", "chagas disease", "trypanosoma cruzi".
                     f"  title   = {{{{{tex_escape(e.get('title'))}}}}},"]
            if e.get("venue"):
                lines.append(f"  journal = {{{tex_escape(e['venue'])}}},")
            if e.get("year"):
                lines.append(f"  year    = {{{e['year']}}},")
            lines.append(f"  doi     = {{{e['doi']}}},")
            if kind == "misc":
                lines.append("  note    = {Venue not resolved via OpenAlex; cited by DOI.},")
            lines.append("}")
            out.append("\n".join(lines))
            out.append("")
        return "\n".join(out)

    def report(self) -> dict:
        # Count what the bibliography actually holds, not what resolution attempted: with
        # `resolve_venues=False` the old version reported 0 unresolved venues while emitting `@misc`
        # entries for every one of them.
        no_venue = sorted(k for k, e in self.entries.items() if not e.get("venue"))
        return {"n_entries": len(self.entries),
                "venue_resolution_attempted": self._resolved_venues,
                "n_shared_across_briefs": sum(1 for e in self.entries.values()
                                              if len(e.get("from_briefs", [])) > 1),
                "n_no_doi": len(self.no_doi),
                "n_refused_unverified_doi": len(self.refused),
                "n_unchecked": len(self.unchecked),
                "n_venue_unresolved": len(no_venue),
                "venue_unresolved": no_venue,
                # Kept apart from the rest of `venue_unresolved`: these will not resolve on a re-run,
                # because the service's own record is damaged.
                "n_venue_corrupt": len(set(self.venue_corrupt)),
                "venue_corrupt": sorted(set(self.venue_corrupt)),
                "refused": [{"doi": r.get("doi"), "brief": r.get("from_brief")} for r in self.refused]}
