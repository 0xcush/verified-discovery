"""ClinVar: aggregated clinical significance assertions for human variants, as external
variant-effect ground truth for a protein language model.

Reached through NCBI E-utilities (`esearch`/`esummary` on ``db=clinvar``), so this module composes
`bio.ncbi.NCBI` rather than writing fresh HTTP: the dropped-field-tag check, the in-payload ERROR
check and the disk cache all come from there. **Aggregate, curated, publicly published variant
interpretation only** — `esearch`/`esummary` carry no patient-level data and nothing here goes looking
for any.

Why it exists: `biotech.plm` scores substitutions zero-shot and had no external label to be wrong
against. `labels_for_plm()` produces ``(pos, wt, mt) -> {0,1}`` rows that go straight into
`plm.score_variants`, with every join failure counted rather than dropped.

Traps, all measured live on 2026-10-17 against BRCA1 and TP53.

1. **There is no ``[Clinical Significance]`` index, and asking for one silently widens the query.**
   `einfo` lists no clinical-significance field (the closest are `FILT` Filter and `PROP` Properties).
   ``BRCA1[gene] AND "pathogenic"[Clinical Significance]`` returns HTTP 200, `count=14319`, an **empty**
   `errorlist.fieldsnotfound`, and `querytranslation = 'BRCA1[gene] AND "pathogenic"[All Fields]'` —
   Entrez dropped the index it does not have and matched the word *pathogenic* anywhere in the record,
   including every "Conflicting classifications of pathogenicity". The honest number is **4382**
   (`clinsig_pathogenic[Filter]`), so the dropped tag inflates it **3.3x**. `NCBI._assert_fields`
   catches this and `SIGNIFICANCE_FILTERS` gives the filters that do work.

2. **A `[Filter]` value ClinVar does not have returns count 0 with the tag intact.** `clinsig_pathogenic`,
   `clinsig_benign` and `clinsig_vus` exist; ``clinsig_likely_pathogenic[Filter]`` and
   ``clinsig_conflicting[Filter]`` return `count=0` with `querytranslation` still showing `[Filter]`, so
   the tag assertion passes and the zero reads as "no likely-pathogenic BRCA1 variants" (there are
   **579**, via ``"clinsig likely pathogenic"[Properties]``). The only signal is
   `errorlist.phrasesnotfound`, so `search()` here **raises** on a non-empty `phrases_not_found`.
   The `FILT` and `PROP` vocabularies are different: `clinsig_vus[Filter]` works (2614 for BRCA1) while
   ``"clinsig uncertain"[Properties]`` does not.

3. **`clinsig_pathogenic[Filter]` is a bucket, not a label.** Of 134 BRCA1 missense records it returns,
   81 are "Pathogenic" and 53 are "Pathogenic/Likely pathogenic"; for TP53 it is 88, 118 and one
   "Pathogenic/Likely pathogenic/Pathogenic, low penetrance". Every record's
   `germline_classification.description` is therefore re-read and normalised client-side
   (`significance_family`, `significance_strict`) and the server-side filter is asserted against it.

4. **`protein_change` is one change written out on every annotated isoform, and it is not the change on
   the transcript in the title.** The median BRCA1 missense record carries **21** comma-separated tokens
   (seen up to 160); e.g. ``c.1658A>T (p.His553Leu)`` gives
   ``H441L, H482L, H511L, ..., H553L, ...``. Taking the first token, or splitting on commas, manufactures
   21 variants at 21 different positions from one variant. Worse, the field is populated from *other*
   transcripts, and it can omit the transcript the title names: the intronic
   ``NM_000546.6(TP53):c.993+223T>G`` (VCV000135361) carries ``C209G, C341G, C182G, C302G`` although
   nothing changes in the MANE protein, and ``VCV000037452``, titled
   ``NM_007294.4(BRCA1):c.2155A>G (p.Lys719Glu)``, lists 20 tokens including ``K718E`` and ``K716E``
   but **not** ``K719E``. So the protein-level change is parsed from the **title's ``p.`` HGVS**, which
   is tied to the transcript the title names; the one-letter form is cross-checked against the
   `protein_change` token list as a flag only (`title_change_in_isoform_list`, false for 1 of the 547
   labelled records — that one).

5. **The protein-level join fails for a measurable minority, and that is the ceiling of this
   capability.** On the 552 ClinVar missense records labelled pathogenic-or-benign for BRCA1 + TP53,
   **547 (99.1%)** yield an unambiguous single-residue substitution and **5 (0.9%)** do not: two
   multi-allele haplotypes (``NC_000017.10:g.[41201181C>T;41201185A>T]``, ``c.[594-2A>C;641A>G]``), one
   two-residue ``delins``, one synonymous ``p.Gly1803=`` and one intronic ``c.993+223T>G``. The last two
   are there because **`"missense variant"[Molecular consequence]` matches the union over all
   transcripts**, so a record whose MANE-level change is synonymous, intronic or nonsense is still
   returned — 8 of those 547 are MANE-level nonsense (``alt == "*"``). `labels_for_plm` reports every
   drop by reason in `dropped`; across all genes it is a per-gene number, not a constant, so read it.

6. **Several ClinVar records describe one protein change, so records are clustered.** 547 labelled
   records collapse to **511** distinct ``(gene, transcript, wt, pos, alt)`` changes: 30 changes carry
   more than one record and **36 records (6.6%) are redundant** at the protein level. BRCA1 Y101* is
   reachable by three separate cDNA changes (``c.302_303delinsGA``, ``c.303T>A``, ``c.303T>G``), each a
   ClinVar record of its own. A PLM score is a function of (pos, wt, mt) alone, so an iid interval over
   ClinVar records counts the same protein-level observation up to three times. **Pass the
   ``protein_change_key`` field to `stats.bootstrap_ci(..., cluster=...)`** — it is on every row and is
   named in `labels_for_plm(...)["cluster_field"]`. In this cohort no duplicated change carried
   conflicting directions (0 of 30), but `significance_for_variants` checks and reports that.

7. **Review status is the difference between a benchmark and noise, and it is not free.** ClinVar's
   star rating is a review-status string, mapped here by `REVIEW_STATUS_STARS`; "Uncertain significance",
   "Conflicting classifications of pathogenicity", "not provided" and the submitter-specific "VUS-mid"
   (observed once) are **not labels** and `labels_for_plm` excludes them by construction. Of *all* 6464
   BRCA1 missense records only **1079 (16.7%)** are 2-star-or-better (TP53: 550 of 1522, **36.1%**), but
   within the pathogenic/benign cohort **480 of 547 (87.8%)** are — 250 at 3 stars, 230 at 2, 55 at 1,
   12 at 0. Requiring 2 stars costs little once you have restricted to assertions that are labels, and
   `min_stars` defaults to 2 for that reason.

8. **A capped pull is not a random sample.** `esearch` on ClinVar returns ids newest-first, and the cap
   is 9999 ids whatever `retmax` says (`bio.ncbi.ESEARCH_ID_CAP`). The first 400 BRCA1 missense ids are
   287/400 "Uncertain significance" on 2026-10-17 and 289/400 a few hours later, because ids come
   back newest-first and the slice moves with every new submission -- a number pinned to an unstable
   ordering, quoted here only to show how skewed the slice is; the gene-wide composition is different
   and does not drift this way. `truncated` is reported on
   every pull and a truncated pull must not be described as the gene's variant set.

9. **A variant-name search is not an exact lookup, and the accession indexes are not
   interchangeable.** ``BRCA1[gene] AND "Ser1613Gly"[Variant name]`` returns **2** records, because
   legacy and alias names are indexed too — the second is ``c.4897A>G (p.Ser1633Gly)``. Use
   `variant_by_accession` for an exact record. But ``"VCV000055396"[ClinVar accession]`` returns
   **count 0** with `phrasesnotfound` set: the `ACCN` index holds RCV/SCV accessions
   (``"RCV000031221"[ClinVar accession]`` -> uid 37640), a VCV needs ``[Variant Accession]`` (`VACC`),
   and `einfo` unhelpfully lists `ACCN` twice, as "ClinVar accession" *and* "Nucleotide/Protein
   Accession", both of which reject a VCV. `variant_by_accession` picks the tag from the prefix.
   **Three identifier slips are reported exactly like an absent record** (`count=0` with
   `phrasesnotfound`), so `parse_accession` normalises or rejects all of them before the wire: a
   version (``"VCV000055396.106"[Variant Accession]`` is 0, although `VCV000055396.106` is the
   `accession_version` ClinVar's own esummary prints for that record, beside ``VCV000041827.96``,
   ``VCV000012374.88`` and ``VCV000037640.55``), a padding slip (``VCV55396`` and ``VCV0000055396``
   are 0 where ``VCV000055396`` is 1; ``"0055396"[Variation ID]`` is 0 where ``"55396"`` is 1), and a
   malformed string (``VCV``, ``VCVabc``, ``VCV0``, ``VCV-000055396``, ``0``), which raises.

10. **An unknown symbol is distinguishable from a gene with nothing to show, and the two must not be
    confused.** ``NOTAREALGENE123[gene]`` gives `count=0` with
    `phrasesnotfound=['NOTAREALGENE123[gene]']`; ``TP53[gene] AND "stop lost"[Molecular consequence] AND
    clinsig_benign[Filter]`` gives `count=0` with an **empty** `phrasesnotfound`. So every empty result
    carries a top-level `empty_reason` in {`symbol_not_in_clinvar`, `no_variants_matching_filter`,
    `no_protein_level_join`, `no_high_confidence_labels`, `empty_pull_limit`, `""`} —
    `variants_for_gene`, `significance_for_variants` and `labels_for_plm` alike — and no bare empty
    list leaves this module. `empty_pull_limit` is the caller's own cap, not ClinVar's content:
    `max_records=0` returns no records for any query, and BRCA1 missense then reports 0 records
    against `count` 6464 (115 pathogenic / 157 benign at the `significance_for_variants` defaults),
    with `truncated` forced `True` because `NCBI.search` leaves it `False` at retmax 0. A negative
    `max_records` raises instead.
    TAS2R43 (102 records) and OR4F5 (22) confirm that the gene index is not limited to famous genes.
    OR4F5 is the worked example of the difference: 22 records, no 2-star pathogenic-or-benign missense,
    so `significance_for_variants("OR4F5")` is empty with `empty_reason="no_variants_matching_filter"`.
    The one deliberate exception is the **exact-identifier** lookup `variant_by_accession`, which
    returns `None` for a **well-formed** accession ClinVar does not hold — a countable absence of one
    record, not an empty set of variants, and `last_accession["empty_reason"]` says
    ``"accession_not_in_clinvar"`` so even that `None` is not bare. A malformed or mis-padded
    identifier is a caller error there and raises (§9).

11. **A caller's own bad argument must not become a ClinVar fact.** ``None[gene]`` is a term ClinVar
    answers with `count=0` and `phrasesnotfound=['None[gene]']`, which is indistinguishable from an
    unknown symbol: a gene variable that was accidentally `None` would be published as "ClinVar has
    never heard of this symbol". Every symbol argument therefore goes through `require_symbol`, which
    raises `TypeError` on a non-string and `ValueError` on an empty one, before any request is made.

**Ascertainment: this is an external label, not an unbiased one.** ClinVar holds variants that were
submitted after being *clinically sequenced and interpreted*, so it is dense on genes with a testing
market (BRCA1 has 16104 records; OR4F5 has 22) and on the populations those tests were sold to and the
reference panels used to call them. Allele-frequency-based claims about ancestry bias cannot be checked
against ClinVar without inheriting that bias, which is the subject of the brief that asked for this
module. Counts here are counts of *submitted interpretations*, not of variants that exist or of their
clinical effect.

Ground truth, recovered by this client (see `tests/test_clinvar.py`):
``VCV000055396`` BRCA1 ``c.5095C>T (p.Arg1699Trp)`` -> R1699W, **Pathogenic**, reviewed by expert panel
(3 stars); ``VCV000041827`` BRCA1 ``c.4837A>G (p.Ser1613Gly)`` -> S1613G, **Benign**, 3 stars;
``VCV000012374`` TP53 ``c.524G>A (p.Arg175His)`` -> R175H, **Pathogenic**, 3 stars.

What the end-to-end capability yields at the default `min_stars=2`: BRCA1 **251** labels (100
pathogenic / 151 benign) from 272 records, join failure 1.5%; TP53 **200** labels (176 / 24) from 213
records, join failure 0.5%. All **451** of those positions and wild-type residues match the UniProt
canonical sequence exactly (P38398, 1863 aa; P04637, 393 aa) via `check_wildtype`, so for these two
genes the RefSeq-to-UniProt numbering question costs nothing — which is a fact about these two genes,
not a guarantee. The rows go into `plm.score_variants` unmodified: a 4-row smoke run on P04637 used 3
forward passes and returned **0** wild-type rejections. The class balance is not controlled: TP53's
labelled missense set is 88% pathogenic
because that is what gets submitted, so any metric on it must be one that tolerates imbalance (and
`ml.baselines`' mandatory constant baseline will score 0.88 accuracy on it).
"""
import collections
import re

from .ncbi import NCBI

DB = "clinvar"

# Review status -> ClinVar star rating. The strings are exact `germline_classification.review_status`
# values; an unrecognised one maps to None (not 0), because "unknown review status" and "zero stars"
# are different and silently calling an unknown status 0 stars would quietly admit it to a 0-star pull.
REVIEW_STATUS_STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, single submitter": 1,
    "criteria provided, conflicting classifications": 1,
    "no assertion criteria provided": 0,
    "no classification provided": 0,
    "no classifications from unflagged records": 0,
    "no classification for the single variant": 0,
    "no assertion provided": 0,
}

# The `[Filter]` values that exist. `clinsig_likely_pathogenic` and `clinsig_conflicting` do NOT (see
# module docstring §2): they return count 0 with the tag intact, which is why `search()` raises on
# `phrases_not_found` instead of trusting a zero.
SIGNIFICANCE_FILTERS = {
    "pathogenic": "clinsig_pathogenic[Filter]",
    "benign": "clinsig_benign[Filter]",
    "vus": "clinsig_vus[Filter]",
}
# The `[Properties]` vocabulary, which is different again. Verified: "clinsig likely pathogenic" works
# (579 BRCA1 records), "clinsig uncertain" does not.
SIGNIFICANCE_PROPERTIES = {
    "likely_pathogenic": '"clinsig likely pathogenic"[Properties]',
    "likely_benign": '"clinsig likely benign"[Properties]',
    "has_conflicts": '"clinsig has conflicts"[Properties]',
}

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
    "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
    "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*", "Sec": "U", "Xaa": "X",
}
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")

# "NM_007294.4(BRCA1):c.5095C>T (p.Arg1699Trp)" -> transcript, gene, cDNA change, protein change.
# A record whose title is a genomic g. HGVS, or a haplotype "c.[a;b]", deliberately does not match.
_TITLE = re.compile(r"^(?P<tx>[A-Za-z][A-Za-z0-9_]*\.\d+)\((?P<gene>[^)]+)\):"
                    r"(?P<cdna>c\.[^ (\[]+)(?:\s+\(p\.(?P<prot>[^)]+)\))?\s*$")
# A single-residue substitution in 3-letter form, and nothing else: p.Gly1803= and
# p.Cys1787_Gly1788delinsSerAsp must not match.
_PSUB = re.compile(r"^(?P<wt>[A-Z][a-z]{2})(?P<pos>\d+)(?P<alt>[A-Z][a-z]{2})$")

# A ClinVar accession, optionally carrying the `.<n>` version ClinVar's own files and web pages print
# ("VCV000055396.106"). The version is NOT part of the identity and must be stripped before querying.
_ACCESSION = re.compile(r"^(?P<prefix>VCV|RCV|SCV)(?P<digits>\d+)(?:\.(?P<version>\d+))?$", re.I)
# A bare Variation ID. `"0055396"[Variation ID]` is count 0; `"55396"[Variation ID]` is the record.
_VARIATION_ID = re.compile(r"^\d+$")
# Which index each identifier namespace lives in. The ACCN index ("ClinVar accession") holds RCV/SCV
# and rejects a VCV; a VCV needs VACC ("Variant Accession"). See the module docstring §9.
ACCESSION_TAGS = {"VCV": "Variant Accession", "RCV": "ClinVar accession",
                  "SCV": "ClinVar accession", "ID": "Variation ID"}
# ClinVar zero-pads the digits of a VCV/RCV/SCV accession to this width. Measured 2026-10-17:
# `"VCV000055396"[Variant Accession]` -> 1 record; `"VCV55396"` and `"VCV0000055396"` -> count 0 with
# phrasesnotfound, i.e. a padding slip is reported exactly like an absent record.
ACCESSION_DIGITS = 9


def parse_accession(accession):
    """Normalise a ClinVar identifier, or raise — never let a malformed one reach the index.

    Returns ``{"requested", "base", "version", "tag", "kind"}``. `base` is the string to query:
    the digits are stripped of leading zeros and re-padded to `ACCESSION_DIGITS`, and any `.<n>`
    version is split off into `version`.

    **Three ways a caller's identifier becomes "ClinVar does not hold this variant" if it is not
    normalised and validated here first.** All measured live on 2026-10-17; each returns `count=0`
    with `phrasesnotfound` set, which is exactly what a genuinely absent record returns:

    * **a version** — ``"VCV000055396.106"[Variant Accession]`` is count 0, although
      `VCV000055396.106` is the `accession_version` ClinVar's own esummary reports for that record
      (``VCV000041827.96``, ``VCV000012374.88``, ``VCV000037640.55`` likewise). The version increments
      with every new submission, so it is not an identifier at all;
    * **padding** — ``"VCV55396"`` and ``"VCV0000055396"`` are both count 0 while ``"VCV000055396"``
      is one record; ``"0055396"[Variation ID]`` is count 0 while ``"55396"`` is one record;
    * **a malformed string** — ``VCV``, ``VCVabc``, ``VCV0``, ``VCV-000055396`` and ``0`` are their own
      unfound phrase, so a prefix-only or typo'd identifier reads as an absent record. These raise
      `ValueError` here, before any request. A non-string (or a bool) raises `TypeError`.

    A **well-formed** accession ClinVar does not hold is a different thing and is not an error: it is
    returned as `None` by `variant_by_accession` (e.g. ``VCV999999999999``, or Variation ID ``1``,
    which ClinVar genuinely does not carry — ``"1"[Variation ID]`` is count 0 with phrasesnotfound).
    """
    if isinstance(accession, bool) or not isinstance(accession, (str, int)):
        raise TypeError(
            f"accession must be a str (or an int Variation ID), got {type(accession).__name__} "
            f"({accession!r}). ClinVar answers the literal term '\"{str(accession).strip()}\"[Variant "
            f"Accession]' with count 0 and phrasesnotfound, which this module would otherwise report "
            f"as 'ClinVar does not hold this variant' — your bug stated as a fact about ClinVar.")
    raw = str(accession).strip()
    m = _ACCESSION.match(raw)
    if m:
        prefix, digits = m.group("prefix").upper(), m.group("digits")
        if int(digits) == 0:
            raise ValueError(
                f"accession={accession!r}: ClinVar {prefix} numbering starts at 1, so {raw!r} is not "
                f"an identifier. Querying it gives count 0 with phrasesnotfound, indistinguishable "
                f"from an absent record.")
        return {"requested": raw, "base": f"{prefix}{str(int(digits)).zfill(ACCESSION_DIGITS)}",
                "version": m.group("version"), "tag": ACCESSION_TAGS[prefix], "kind": prefix}
    if _VARIATION_ID.match(raw):
        if int(raw) == 0:
            raise ValueError(
                f"accession={accession!r}: ClinVar Variation IDs start at 1, so {raw!r} is not an "
                f"identifier; '\"0\"[Variation ID]' is count 0 with phrasesnotfound, which reads "
                f"exactly like an absent record.")
        return {"requested": raw, "base": str(int(raw)), "version": None,
                "tag": ACCESSION_TAGS["ID"], "kind": "ID"}
    raise ValueError(
        f"accession={accession!r}: expected a VCV/RCV/SCV accession, optionally versioned "
        f"('VCV000055396' or 'VCV000055396.106'), or a numeric Variation ID ('55396'). The accession "
        f"indexes are not interchangeable, and a malformed identifier is a caller error rather than "
        f"an absent record: ClinVar reports it in phrasesnotfound just like one.")


def require_symbol(symbol):
    """Return the stripped gene symbol, or raise. A caller bug must not be answered by ClinVar.

    ``None[gene]`` is a query ClinVar genuinely answers with `count=0` and
    `phrasesnotfound=['None[gene]']`, so a symbol variable that was accidentally `None` would come back
    as `empty_reason="symbol_not_in_clinvar"` — a caller's bug published as a statement about ClinVar's
    gene index (module docstring §11). A non-string raises `TypeError` and an empty or blank string
    raises `ValueError`, both before any request.
    """
    if not isinstance(symbol, str):
        raise TypeError(
            f"gene symbol must be a str, got {type(symbol).__name__} ({symbol!r}). ClinVar would "
            f"answer the literal term {str(symbol).strip()!r}+'[gene]' with count 0 and "
            f"phrasesnotfound, which this module would report as empty_reason="
            f"'symbol_not_in_clinvar' — your bug stated as a fact about ClinVar.")
    sym = symbol.strip()
    if not sym:
        raise ValueError("gene symbol is empty; '[gene]' is not a question about any gene")
    return sym


def stars(review_status):
    """ClinVar star rating for a review-status string, or None if the string is not a known status."""
    return REVIEW_STATUS_STARS.get((review_status or "").strip().lower())


def normalise_significance(description):
    """Collapse a ClinVar classification string to a family, keeping the raw string available.

    Returns one of ``"pathogenic"``, ``"benign"``, ``"uncertain"``, ``"conflicting"``, ``"risk"``,
    ``"other"``, ``"none"``. ClinVar aggregates across submitters, so a description is frequently a
    composite — "Pathogenic/Likely pathogenic", "Benign/Likely benign",
    "Pathogenic/Likely pathogenic/Pathogenic, low penetrance" — and one submitter-specific string
    ("VUS-mid") was observed in the wild and maps to ``"other"`` rather than being guessed into
    ``"uncertain"``. ``"other"`` is never a benchmark label.
    """
    d = (description or "").strip().lower()
    if not d:
        return "none"
    if "conflicting" in d:
        return "conflicting"
    toks = [t.strip() for t in d.split("/") if t.strip()]
    has_p = any("pathogenic" in t for t in toks)
    has_b = any("benign" in t for t in toks)
    if has_p and has_b:
        return "conflicting"
    if has_p:
        return "pathogenic"
    if has_b:
        return "benign"
    if d in ("uncertain significance", "uncertain significance/uncertain risk allele"):
        return "uncertain"
    if "risk allele" in d:
        return "risk"
    return "other"


def parse_title(title):
    """Parse a ClinVar esummary `title` into its protein-level change.

    Returns a dict with `transcript`, `transcript_base` (version stripped), `gene`, `cdna_change`,
    `protein_hgvs`, `wt`, `pos`, `alt` and `reason`. `wt`/`pos`/`alt` are None unless the title carries
    a single-residue ``p.`` substitution, and `reason` then says which of the observed failure modes
    applied: ``not_transcript_hgvs`` (a genomic ``g.`` title or a ``c.[a;b]`` haplotype),
    ``no_protein_hgvs`` (an intronic or UTR change), ``not_single_substitution`` (``delins``,
    ``fs``, ``dup``, a synonymous ``p.Gly1803=``) or ``unknown_three_letter_code``.

    **Never substitute the `protein_change` field for this** — that field lists the same change on every
    isoform and is populated from transcripts other than the one named here (module docstring §4).
    """
    m = _TITLE.match((title or "").strip())
    out = {"transcript": None, "transcript_base": None, "gene": None, "cdna_change": None,
           "protein_hgvs": None, "wt": None, "pos": None, "alt": None, "reason": ""}
    if not m:
        out["reason"] = "not_transcript_hgvs"
        return out
    out.update(transcript=m.group("tx"), transcript_base=m.group("tx").split(".")[0],
               gene=m.group("gene"), cdna_change=m.group("cdna"), protein_hgvs=m.group("prot"))
    if not m.group("prot"):
        out["reason"] = "no_protein_hgvs"
        return out
    pm = _PSUB.match(m.group("prot").strip())
    if not pm:
        out["reason"] = "not_single_substitution"
        return out
    wt, alt = AA3_TO_1.get(pm.group("wt")), AA3_TO_1.get(pm.group("alt"))
    if not wt or not alt:
        out["reason"] = "unknown_three_letter_code"
        return out
    out.update(wt=wt, pos=int(pm.group("pos")), alt=alt)
    return out


class ClinVar:
    """ClinVar through E-utilities, with asserted filters and an explicit reason for every empty result.

    Composes `bio.ncbi.NCBI`, so the dropped-field-tag assertion, the invalid-`db` check and the
    on-disk cache are inherited rather than reimplemented. Takes no required arguments.
    """

    def __init__(self, sleep=0.4):
        self.n = NCBI(sleep=sleep)
        self.c = self.n.c                 # the Cached instance, for cache_hits in tests
        self.last_query = {}              # the parsed esearch result of the most recent pull
        self.truncated = False            # True when the last pull hit retmax or ESEARCH_ID_CAP
        self.last_accession = {}          # the most recent variant_by_accession lookup, incl. `found`

    # ---- query building ----------------------------------------------------
    @staticmethod
    def gene_term(symbol, significance=None, molecular_consequence=None, variant_type=None,
                  review_status=None, extra=None):
        """Build a ClinVar esearch term from indexes ClinVar actually has.

        Only `GENE`, `Molecular consequence`, `Type of variation`, `Review status`, `Filter` and
        `Properties` are used, all confirmed present in `einfo` and confirmed to survive into
        `querytranslation`. `significance` is a key of `SIGNIFICANCE_FILTERS` or
        `SIGNIFICANCE_PROPERTIES` — **not** a free string, because ``"pathogenic"[Clinical Significance]``
        is silently rewritten to ``[All Fields]`` and inflates the BRCA1 count from 4382 to 14319.
        """
        parts = [f"{require_symbol(symbol)}[gene]"]
        if significance:
            key = str(significance).strip().lower()
            if key in SIGNIFICANCE_FILTERS:
                parts.append(SIGNIFICANCE_FILTERS[key])
            elif key in SIGNIFICANCE_PROPERTIES:
                parts.append(SIGNIFICANCE_PROPERTIES[key])
            else:
                raise ValueError(
                    f"significance={significance!r} is not a ClinVar filter. ClinVar has no "
                    f"[Clinical Significance] index and Entrez answers one with the unfiltered "
                    f"[All Fields] query. Use one of "
                    f"{sorted(set(SIGNIFICANCE_FILTERS) | set(SIGNIFICANCE_PROPERTIES))}.")
        if molecular_consequence:
            parts.append(f'"{str(molecular_consequence).strip()}"[Molecular consequence]')
        if variant_type:
            parts.append(f'"{str(variant_type).strip()}"[Type of variation]')
        if review_status:
            parts.append(f'"{str(review_status).strip()}"[Review status]')
        if extra:
            parts.append(f"({extra})")
        return " AND ".join(parts)

    @staticmethod
    def min_stars_term(min_stars):
        """An OR of the `Review status` strings worth at least `min_stars`, or None for 0.

        ClinVar has no numeric star index, so a star threshold is an enumeration of review-status
        strings. 2-or-better on BRCA1 missense is 1079 of 6464 records (16.7%).
        """
        if not min_stars:
            return None
        got = [s for s, v in REVIEW_STATUS_STARS.items() if v >= int(min_stars)]
        if not got:
            raise ValueError(f"no ClinVar review status reaches {min_stars} stars")
        return " OR ".join(f'"{s}"[Review status]' for s in sorted(got))

    # ---- primitives --------------------------------------------------------
    def search(self, term, retmax=0, **params):
        """One ClinVar esearch, with both silent-failure checks applied.

        Inherits `NCBI.search`'s field-tag assertion (a tag ClinVar does not index is dropped and the
        unfiltered count returned), and adds the check that one needs here: a **non-empty
        `phrases_not_found` raises**, because a `[Filter]` value ClinVar does not carry returns
        `count=0` with the tag still in `querytranslation` — a zero that reads as a biological absence.
        Returns the `NCBI.search` dict; also stored on `self.last_query`.
        """
        res = self.n.search(DB, term, retmax=retmax, **params)
        if res["phrases_not_found"]:
            raise RuntimeError(
                f"ClinVar esearch(term={term!r}) reports phrasesnotfound="
                f"{res['phrases_not_found']}, so count={res['count']} is an answer to a different "
                f"query: ClinVar does not carry that term/filter value (e.g. "
                f"clinsig_likely_pathogenic[Filter] returns 0 while "
                f"\"clinsig likely pathogenic\"[Properties] returns 579 for BRCA1). This zero is a "
                f"vocabulary failure, not an absence of variants.")
        self.last_query = res
        self.truncated = res["truncated"]
        return res

    def count(self, term, **params):
        """Number of ClinVar RECORDS matching `term` — submitted interpretations, not variants that
        exist, and not variants' effects. Ground truth: `count("BRCA1[gene]")` was 16104 on 2026-10-17."""
        return self.search(term, retmax=0, **params)["count"]

    def gene_exists(self, symbol):
        """True when `symbol` is in ClinVar's GENE index at all.

        This is the check that separates "ClinVar has never heard of this symbol" from "this gene has
        no variant matching your filters": the first gives `count=0` with
        `phrasesnotfound=['X[gene]']`, the second `count=0` with an empty `phrasesnotfound`.
        """
        res = self.n.search(DB, f"{require_symbol(symbol)}[gene]", retmax=0)
        return not res["phrases_not_found"] and res["count"] > 0

    def summaries(self, uids, **params):
        """esummary records for ClinVar UIDs, with the in-payload error rows separated out.

        Returns ``(records, error_uids)``. A nonexistent UID comes back as
        ``{"uid": ..., "error": "cannot get document summary"}`` with HTTP 200 — a dict, so
        `NCBI.esummary` keeps it and `missing_uids` stays empty. Those rows are pulled out here so a
        caller never mistakes one for a variant.
        """
        recs = self.n.esummary(DB, uids, **params)
        ok = [r for r in recs if not r.get("error")]
        bad = [str(r.get("uid")) for r in recs if r.get("error")]
        return ok, bad

    # ---- records -----------------------------------------------------------
    def _record(self, rec):
        """Flatten one esummary record, parsing the protein change from the title (never from
        `protein_change`, which lists every isoform and is filled from other transcripts)."""
        g = rec.get("germline_classification") or {}
        vs = (rec.get("variation_set") or [{}])[0]
        title = rec.get("title") or ""
        p = parse_title(title)
        tokens = [t.strip() for t in (rec.get("protein_change") or "").split(",") if t.strip()]
        one = f"{p['wt']}{p['pos']}{p['alt']}" if p["wt"] else None
        out = {
            "uid": str(rec.get("uid")),
            "accession": rec.get("accession"),
            # ClinVar's own versioned form (VCV000055396.106 on 2026-10-17). It increments with every
            # submission and is NOT an identifier: querying it gives count 0 (see `parse_accession`).
            "accession_version": rec.get("accession_version"),
            "title": title,
            "gene_symbols": sorted({(x or {}).get("symbol") for x in (rec.get("genes") or [])
                                    if (x or {}).get("symbol")}),
            "gene": p["gene"],
            "transcript": p["transcript"],
            "transcript_base": p["transcript_base"],
            "cdna_change": p["cdna_change"],
            "protein_hgvs": p["protein_hgvs"],
            "wt": p["wt"], "pos": p["pos"], "alt": p["alt"],
            "join_reason": p["reason"],
            "protein_change_one_letter": one,
            # The isoform list, kept only as a count and a consistency check. See docstring §4.
            "n_isoform_tokens": len(tokens),
            "title_change_in_isoform_list": (one in tokens) if one else None,
            "variant_type": rec.get("obj_type") or vs.get("variant_type"),
            "canonical_spdi": vs.get("canonical_spdi"),
            "significance_raw": g.get("description") or "",
            "significance_family": normalise_significance(g.get("description")),
            "significance_strict": (g.get("description") or "").strip() in ("Pathogenic", "Benign"),
            "review_status": g.get("review_status") or "",
            "stars": stars(g.get("review_status")),
            "last_evaluated": g.get("last_evaluated") or "",
            "molecular_consequences": list(rec.get("molecular_consequence_list") or []),
            "trait_names": [(t or {}).get("trait_name") for t in (g.get("trait_set") or [])],
            "n_scv": len(((rec.get("supporting_submissions") or {}).get("scv")) or []),
        }
        out["protein_change_key"] = (
            f"{out['gene'] or (out['gene_symbols'] or [''])[0]}:{out['transcript_base']}:{one}"
            if one else None)
        return out

    def variants_for_gene(self, symbol, significance=None, molecular_consequence=None,
                          variant_type=None, review_status=None, min_stars=None, extra=None,
                          max_records=400):
        """Curated ClinVar records for one gene symbol, flattened.

        Returns a dict:

        * ``variants`` — the records (see `_record`): clinical significance (raw **and** normalised
          family), `review_status`, `stars`, `molecular_consequences`, and the protein-level
          `wt`/`pos`/`alt` parsed from the title, with `join_reason` when that failed;
        * ``count`` — total records ClinVar reports for the query, which is **not** `len(variants)`
          when `max_records` capped the pull;
        * ``truncated`` — whether it did. ids come back newest-first, so a truncated pull is a
          biased slice (the first 400 BRCA1 missense ids were 287/400 "Uncertain significance" on
          2026-10-17 and 289/400 hours later -- newest-first ordering, so this particular number
          drifts with new submissions while the skew it illustrates does not);
        * ``empty_reason`` — ``"symbol_not_in_clinvar"``, ``"no_variants_matching_filter"``,
          ``"empty_pull_limit"`` or ``""``. Never a bare empty list, because an empty list reads as a
          biological negative. ``"empty_pull_limit"`` is ``max_records=0`` with `count > 0`: the
          records exist and your own limit excluded them (BRCA1 missense at `max_records=0` is 0
          records against `count` 6464), and `truncated` is `True` there even though `NCBI.search`
          leaves it `False` at retmax 0. A negative `max_records` raises, and a non-string `symbol`
          raises too (`require_symbol`): ``None[gene]`` is a query ClinVar answers, and answering it
          would publish a caller bug as "ClinVar has never heard of this symbol";
        * ``n_summary_errors`` / ``summary_error_uids`` — UIDs esummary answered with an in-payload
          error at HTTP 200;
        * ``query`` / ``query_translation`` — report the translation, not the term you sent;
        * ``n_protein_joined`` / ``n_protein_unjoined`` / ``join_reasons`` — the protein-level join rate;
        * ``n_records`` / ``n_distinct_protein_changes`` / ``n_redundant_records`` /
          ``duplicate_changes`` — the clustering. Rows are clustered by ``protein_change_key``
          (6.6% redundant on the BRCA1+TP53 labelled cohort); pass that field to
          `stats.bootstrap_ci(..., cluster=...)`.

        Every exact-match filter sent is asserted against what came back, because a filter Entrez drops
        is invisible otherwise.
        """
        sym = require_symbol(symbol)
        if min_stars and review_status:
            raise ValueError("pass either review_status or min_stars, not both")
        term = self.gene_term(sym, significance=significance,
                              molecular_consequence=molecular_consequence, variant_type=variant_type,
                              review_status=review_status,
                              extra=extra if not min_stars else
                              (f"({extra}) AND ({self.min_stars_term(min_stars)})" if extra
                               else self.min_stars_term(min_stars)))
        empty = {"variants": [], "count": 0, "truncated": False, "query": term,
                 "query_translation": "", "n_summary_errors": 0, "summary_error_uids": [],
                 "n_records": 0, "n_protein_joined": 0, "n_protein_unjoined": 0, "join_reasons": {},
                 "n_distinct_protein_changes": 0, "n_redundant_records": 0, "duplicate_changes": {},
                 "cluster_field": "protein_change_key", "symbol": sym}
        if not self.gene_exists(sym):
            return {**empty, "empty_reason": "symbol_not_in_clinvar",
                    "query_translation": self.n.last.get("query_translation", "")}
        limit = int(max_records)
        if limit < 0:
            raise ValueError(
                f"max_records={max_records!r} is negative. Entrez answers a negative retmax with "
                f"HTTP 200 and an in-payload ERROR ('retmax is not a positive number', measured "
                f"2026-10-17 on BRCA1[gene]), which surfaces as a RuntimeError from the esearch "
                f"layer; it is a caller bug, so it is named as one here. Pass a positive cap, or 0 "
                f"for a count-only pull (empty_reason='empty_pull_limit', not a filter negative).")
        res = self.search(term, retmax=limit)
        if not res["ids"]:
            # A zero (or negative) `max_records` cannot return a record whatever ClinVar holds, so an
            # empty pull under it is a limit, not a filter negative: `count` here is 6464 for BRCA1
            # missense. Reporting "no_variants_matching_filter" would publish the caller's limit as a
            # statement that the gene has no such variants, and `NCBI.search` leaves `truncated` False
            # at retmax=0 (`bool(retmax)` is False), so both are corrected here.
            if limit <= 0 and res["count"] > 0:
                # The returned dict said truncated True while `self.truncated` stayed False, so a
                # caller reading the instance flag -- which `search()` sets on every other path -- saw
                # a complete pull. The two must not disagree about the same pull.
                self.truncated = True
                return {**empty, "empty_reason": "empty_pull_limit", "truncated": True,
                        "count": res["count"], "query_translation": res["query_translation"]}
            return {**empty, "empty_reason": "no_variants_matching_filter",
                    "count": res["count"], "query_translation": res["query_translation"]}
        recs, bad = self.summaries(res["ids"])
        out = [self._record(r) for r in recs]
        self._assert_filters(out, sym, significance, molecular_consequence, variant_type,
                             review_status, min_stars)
        groups = collections.Counter(v["protein_change_key"] for v in out if v["protein_change_key"])
        joined = [v for v in out if v["protein_change_key"]]
        return {
            "symbol": sym, "variants": out, "count": res["count"], "truncated": res["truncated"],
            "query": term, "query_translation": res["query_translation"], "empty_reason": "",
            "n_summary_errors": len(bad), "summary_error_uids": bad,
            "n_records": len(out),
            "n_protein_joined": len(joined), "n_protein_unjoined": len(out) - len(joined),
            "join_reasons": dict(collections.Counter(v["join_reason"] for v in out
                                                     if not v["protein_change_key"])),
            "n_distinct_protein_changes": len(groups),
            "n_redundant_records": len(joined) - len(groups),
            "duplicate_changes": {k: c for k, c in groups.items() if c > 1},
            "cluster_field": "protein_change_key",
        }

    @staticmethod
    def _assert_filters(variants, symbol, significance, molecular_consequence, variant_type,
                        review_status, min_stars):
        """Fail loudly when a filter we sent did not hold in the records that came back.

        Entrez drops an index it does not have and answers the broader query with HTTP 200 — already
        the cause of one wrong result in this repo from ChEMBL and one from BioProject. The
        significance check allows the composite descriptions the server-side `[Filter]` genuinely
        folds in ("Pathogenic/Likely pathogenic"), because that is what the filter means, and
        `significance_strict` is on every row for a caller who wants only the uncomposed label.
        """
        def fail(what, bad, n):
            raise RuntimeError(
                f"ClinVar filter {what} did not hold for {symbol}: {len(bad)} of {n} records "
                f"disagree (e.g. {bad[:3]}). Entrez silently drops a filter it does not support and "
                f"returns the unfiltered set with HTTP 200, so treat this as a filter failure, not "
                f"as data.")
        n = len(variants)
        sym = symbol.strip().upper()
        bad = [v["accession"] for v in variants
               if sym not in {s.upper() for s in v["gene_symbols"]}
               and sym != (v["gene"] or "").upper()]
        if bad:
            fail("[gene]", bad, n)
        if significance:
            key = str(significance).strip().lower()
            # `[Filter]` values are aggregate-level: on 341 BRCA1+TP53 records, clinsig_pathogenic
            # never returned a conflicting aggregate, so they are asserted strictly. The
            # `[Properties]` values describe a *submission*, and a variant carrying one
            # likely-pathogenic submission can still aggregate to "Conflicting classifications", so
            # those allow `conflicting` rather than raising on a record the filter legitimately matched.
            want = {"pathogenic": {"pathogenic"},
                    "benign": {"benign"},
                    "vus": {"uncertain", "other"},
                    "likely_pathogenic": {"pathogenic", "conflicting"},
                    "likely_benign": {"benign", "conflicting"},
                    "has_conflicts": {"conflicting"}}.get(key)
            if want is not None:
                bad = [(v["accession"], v["significance_raw"]) for v in variants
                       if v["significance_family"] not in want]
                if bad:
                    fail(f"significance={significance!r}", bad, n)
        if molecular_consequence:
            mc = str(molecular_consequence).strip().lower()
            bad = [(v["accession"], v["molecular_consequences"]) for v in variants
                   if mc not in {x.lower() for x in v["molecular_consequences"]}]
            if bad:
                fail(f"[Molecular consequence]={molecular_consequence!r}", bad, n)
        if variant_type:
            vt = str(variant_type).strip().lower()
            bad = [(v["accession"], v["variant_type"]) for v in variants
                   if (v["variant_type"] or "").lower() != vt]
            if bad:
                fail(f"[Type of variation]={variant_type!r}", bad, n)
        if review_status:
            rs = str(review_status).strip().lower()
            bad = [(v["accession"], v["review_status"]) for v in variants
                   if v["review_status"].strip().lower() != rs]
            if bad:
                fail(f"[Review status]={review_status!r}", bad, n)
        if min_stars:
            bad = [(v["accession"], v["review_status"], v["stars"]) for v in variants
                   if v["stars"] is None or v["stars"] < int(min_stars)]
            if bad:
                fail(f"min_stars={min_stars}", bad, n)

    def variant_by_accession(self, accession):
        """One record by VCV accession, RCV/SCV accession or bare Variation ID, or None.

        Exact, unlike a `[Variant name]` search: ``"Ser1613Gly"[Variant name]`` returns 2 records
        because alias and legacy names are indexed, so name search is for discovery and this is for
        identity.

        **The accession indexes are not interchangeable.** ``"VCV000055396"[ClinVar accession]``
        returns count 0 with ``phrasesnotfound=['VCV000055396[ClinVar accession]']`` — the ACCN index
        holds RCV/SCV accessions (``"RCV000031221"[ClinVar accession]`` resolves to uid 37640), while a
        VCV needs ``[Variant Accession]`` (VACC). `einfo` lists ACCN twice, under the fullnames
        "ClinVar accession" *and* "Nucleotide/Protein Accession", and a VCV is rejected by both. The
        right tag is chosen here from the accession prefix, by `parse_accession`.

        **The identifier is normalised first, and a malformed one raises instead of returning None.**
        A version (``VCV000055396.106``, which is the `accession_version` ClinVar itself reports) and a
        padding slip (``VCV55396``, ``0055396``) both give `count=0` with `phrasesnotfound` — identical
        to an absent record — so `parse_accession` strips the version and re-pads the digits to 9, and
        raises `ValueError`/`TypeError` on anything that is not an identifier at all (``VCV``,
        ``VCVabc``, ``VCV0``, ``VCV-000055396``, ``0``, `None`). Read its docstring for the measurements.

        **A well-formed accession ClinVar does not hold returns None, not an exception.** The tag is
        real and is asserted like every other tag, so ``phrasesnotfound=['VCV999999999999[Variant
        Accession]']`` means the *identifier* is absent, which for an exact lookup is the honest answer
        — unlike the `[Filter]` *value* `search()` raises on, where a zero would read as a biological
        absence. The unfound phrase must be exactly the normalised identifier (the whole phrase, not a
        substring of it); any other phrase ClinVar reports as not found still raises.

        After every call, `self.last_accession` holds
        ``{"requested", "base", "version", "tag", "kind", "found", "empty_reason"}``, where
        `empty_reason` is ``"accession_not_in_clinvar"`` on a None and ``""`` otherwise — so a caller
        that must tell "absent" from anything else does not have to infer it from a bare None.
        """
        p = parse_accession(accession)
        base, tag = p["base"], p["tag"]
        self.last_accession = {**p, "found": False, "empty_reason": ""}
        term = f'"{base}"[{tag}]'
        probe = self.n.search(DB, term, retmax=5)
        # Exact phrase match, not a substring test: a malformed identifier used to be its own unfound
        # phrase, so "the identifier is a substring of the unfound phrase" was true for garbage too.
        # Entrez reports it unquoted in `phrasesnotfound` and bare in `quotedphrasesnotfound`.
        unfound = {q.strip().strip('"').lower() for q in probe["phrases_not_found"]}
        expected = {base.lower(), f"{base}[{tag}]".lower(), f'"{base}"[{tag}]'.lower()}
        if unfound and unfound <= expected:
            # The identifier itself is what ClinVar could not find, so this is an absent record.
            self.last_query = probe
            self.truncated = probe["truncated"]
            self.last_accession["empty_reason"] = "accession_not_in_clinvar"
            return None
        res = self.search(term, retmax=5)      # cached; raises on any other vocabulary failure
        if not res["ids"]:
            self.last_accession["empty_reason"] = "accession_not_in_clinvar"
            return None
        recs, _ = self.summaries(res["ids"][:5])
        out = [self._record(r) for r in recs]
        exact = [v for v in out if (v["accession"] or "").split(".")[0] == base]
        self.last_accession["found"] = True
        return (exact or out)[0]

    # ---- the protein-level lookup -----------------------------------------
    def significance_for_variants(self, symbol, min_stars=2, molecular_consequence="missense variant",
                                  max_records=400, significances=("pathogenic", "benign")):
        """A lookup from protein-level change to aggregated clinical significance.

        The key is ``"<gene>:<transcript without version>:<WT><pos><ALT>"`` — the only identifier that
        joins a ClinVar record to a protein language model's input, since the model sees nothing below
        the residue. The transcript is part of the key on purpose: ClinVar numbers a protein change
        against the transcript in the record's title, and two transcripts of the same gene do not share
        a coordinate system.

        Returns ``{"by_change": {key: {...}}, "n_keys": int, "n_records": int,
        "n_conflicting_keys": int, "conflicting": {...}, "per_significance": {...},
        "cluster_field": "protein_change_key", "truncated": bool, "join_failure_rate": float,
        "empty_reason": str}``.
        Each value carries `label` (`"pathogenic"`/`"benign"`), `max_stars`, `n_records`,
        `accessions`, `families` and `strict` — `n_records > 1` is the clustering, and
        `n_conflicting_keys` counts changes whose records disagree in direction (0 of 30 duplicated
        changes on the BRCA1+TP53 cohort, but it is checked per call, not assumed). `max_stars` is
        `None` — never a sentinel integer — when no record for that change carried a review status in
        `REVIEW_STATUS_STARS`, which is reachable only at `min_stars=0` because `_assert_filters`
        rejects an unmappable status otherwise.

        ``empty_reason`` is non-empty whenever `by_change` is, in
        {`symbol_not_in_clinvar`, `no_variants_matching_filter`, `no_protein_level_join`,
        `empty_pull_limit`}: an empty lookup must not reach a brief as "this gene has no pathogenic
        missense variants" (module docstring §10). OR4F5 at the defaults is
        `no_variants_matching_filter`. `empty_pull_limit` is the one that is not about ClinVar's
        content: at `max_records=0` BRCA1 gives `n_keys` 0 with `per_significance` reporting
        `count` 115 pathogenic and 157 benign, so the limit, not the filter, emptied the result.
        """
        sym = require_symbol(symbol)
        by, recs_total, joined, unjoined, trunc, per = {}, 0, 0, 0, False, {}
        for sig in significances:
            r = self.variants_for_gene(sym, significance=sig, min_stars=min_stars,
                                       molecular_consequence=molecular_consequence,
                                       max_records=max_records)
            per[sig] = {"count": r["count"], "n_records": r["n_records"],
                        "empty_reason": r["empty_reason"], "truncated": r["truncated"]}
            recs_total += r["n_records"]
            joined += r["n_protein_joined"]
            unjoined += r["n_protein_unjoined"]
            trunc = trunc or r["truncated"]
            for v in r["variants"]:
                k = v["protein_change_key"]
                if not k:
                    continue
                e = by.setdefault(k, {"key": k, "gene": v["gene"], "transcript_base": v["transcript_base"],
                                      "wt": v["wt"], "pos": v["pos"], "alt": v["alt"],
                                      "label": v["significance_family"], "max_stars": None,
                                      "n_records": 0, "accessions": [], "families": set(),
                                      "strict": False, "review_statuses": set()})
                e["n_records"] += 1
                e["accessions"].append(v["accession"])
                e["families"].add(v["significance_family"])
                e["review_statuses"].add(v["review_status"])
                e["strict"] = e["strict"] or v["significance_strict"]
                if v["stars"] is not None and (e["max_stars"] is None
                                               or v["stars"] > e["max_stars"]):
                    e["max_stars"] = v["stars"]
                    e["label"] = v["significance_family"]
        for e in by.values():
            e["families"] = sorted(e["families"])
            e["review_statuses"] = sorted(e["review_statuses"])
            e["conflicting"] = len(e["families"]) > 1
        conf = {k: e for k, e in by.items() if e["conflicting"]}
        empty_reason = ""
        if not by:
            # An empty lookup reads as "this gene has no such variants", so say which empty it is.
            # `empty_pull_limit` is checked before the filter negative: at max_records=0 every
            # per-significance pull is empty while `per_significance` reports 115 pathogenic and 157
            # benign BRCA1 records, so calling that a filter negative would publish the caller's limit.
            reasons = {p["empty_reason"] for p in per.values()}
            empty_reason = ("symbol_not_in_clinvar" if reasons == {"symbol_not_in_clinvar"}
                            else "no_protein_level_join" if recs_total
                            else "empty_pull_limit" if "empty_pull_limit" in reasons
                            else "no_variants_matching_filter")
        return {"by_change": by, "n_keys": len(by), "n_records": recs_total,
                "n_conflicting_keys": len(conf), "conflicting": conf, "per_significance": per,
                "n_protein_joined": joined, "n_protein_unjoined": unjoined,
                "join_failure_rate": (unjoined / (joined + unjoined)) if (joined + unjoined) else 0.0,
                "cluster_field": "protein_change_key", "truncated": trunc,
                "empty_reason": empty_reason, "symbol": sym}

    def labels_for_plm(self, symbol, min_stars=2, max_records=400, include_likely=True,
                       exclude_nonsense=True, molecular_consequence="missense variant"):
        """Binary variant-effect labels in the shape `biotech.plm.score_variants` takes.

        Returns ``{"labels": [...], "variants": [(pos, wt, mt), ...], "n_labels", "n_pathogenic",
        "n_benign", "n_records_pulled", "n_join_failed", "join_failure_rate", "dropped",
        "n_conflicting_keys", "cluster_field", "min_stars", "truncated", "empty_reason",
        "per_significance"}``. Each label row is
        ``{"pos", "wt", "mt", "label" (1 pathogenic / 0 benign), "stars", "significance",
        "n_records", "accessions", "protein_change_key", "gene", "transcript_base", "strict"}``.

        One row per **protein change**, not per ClinVar record, because a PLM score is a function of
        (pos, wt, mt) alone and 36 of 547 labelled BRCA1+TP53 records (6.6%) are protein-level
        duplicates. The row keeps `n_records`, and `protein_change_key` is the field to pass to
        `stats.bootstrap_ci(..., cluster=...)` if a caller nonetheless works per record.

        What is excluded, and why it must be reported rather than assumed:

        * anything whose `significance_family` is not pathogenic or benign — "Uncertain significance",
          "Conflicting classifications of pathogenicity", "not provided" and the submitter-specific
          "VUS-mid" are not labels;
        * records below `min_stars` (default 2), via a server-side `Review status` enumeration;
        * with `include_likely=False`, the composite "Pathogenic/Likely pathogenic" and
          "Benign/Likely benign" assertions that `clinsig_pathogenic[Filter]` folds in — 53 of 134
          BRCA1 and 119 of 207 TP53 missense pathogenic records, so this is not a small knob;
        * with `exclude_nonsense=True` (default), a title-level ``p.XnnnTer``: 8 of 547 records a
          ``"missense variant"[Molecular consequence]`` query returns are MANE-level nonsense, because
          the consequence list is the union over transcripts;
        * a change whose records disagree in direction.

        ``empty_reason`` is one of `symbol_not_in_clinvar`, `empty_pull_limit` or
        `no_high_confidence_labels`. The middle one is `max_records=0`, where the labels are absent
        because the pull was capped at nothing (BRCA1: `per_significance` still reports 115 pathogenic
        / 157 benign records) — do not read it as ClinVar having no confident labels for the gene.

        `wt`/`mt` numbering is the transcript in the ClinVar title (MANE Select for BRCA1 and TP53,
        where it coincides with the UniProt canonical sequence). That coincidence is **not** general, so
        pass the rows through `check_wildtype(labels, seq)` or rely on `plm.score_variants` refusing a
        wild-type mismatch — and report the rejection rate either way.
        """
        look = self.significance_for_variants(symbol, min_stars=min_stars, max_records=max_records,
                                              molecular_consequence=molecular_consequence)
        dropped = collections.Counter()
        labels = []
        for e in look["by_change"].values():
            if e["conflicting"]:
                dropped["conflicting_direction"] += 1
                continue
            if e["label"] not in ("pathogenic", "benign"):
                dropped[f"not_a_label:{e['label']}"] += 1
                continue
            if not include_likely and not e["strict"]:
                dropped["composite_likely"] += 1
                continue
            if exclude_nonsense and e["alt"] == "*":
                dropped["nonsense_at_title_transcript"] += 1
                continue
            if e["wt"] not in STANDARD_AA or e["alt"] not in STANDARD_AA:
                dropped["non_standard_residue"] += 1
                continue
            labels.append({"pos": e["pos"], "wt": e["wt"], "mt": e["alt"],
                           "label": 1 if e["label"] == "pathogenic" else 0,
                           "stars": e["max_stars"], "significance": e["label"],
                           "n_records": e["n_records"], "accessions": e["accessions"],
                           "protein_change_key": e["key"], "gene": e["gene"],
                           "transcript_base": e["transcript_base"], "strict": e["strict"]})
        labels.sort(key=lambda r: (r["pos"], r["wt"], r["mt"]))
        dropped["protein_join_failed"] = look["n_protein_unjoined"]
        empty = ""
        if not labels:
            # "no_high_confidence_labels" is a claim about ClinVar's content; it must not absorb the
            # two cases that are not about content at all (an unknown symbol, and a pull whose own
            # record limit was 0 — at max_records=0 the underlying counts are 115P/157B for BRCA1).
            empty = {"symbol_not_in_clinvar": "symbol_not_in_clinvar",
                     "empty_pull_limit": "empty_pull_limit"}.get(
                         look["empty_reason"], "no_high_confidence_labels")
        return {"labels": labels, "variants": [(r["pos"], r["wt"], r["mt"]) for r in labels],
                "n_labels": len(labels),
                "n_pathogenic": sum(r["label"] for r in labels),
                "n_benign": sum(1 - r["label"] for r in labels),
                "n_records_pulled": look["n_records"], "n_keys": look["n_keys"],
                "n_join_failed": look["n_protein_unjoined"],
                "join_failure_rate": look["join_failure_rate"],
                "dropped": dict(dropped), "n_conflicting_keys": look["n_conflicting_keys"],
                "cluster_field": "protein_change_key", "min_stars": int(min_stars or 0),
                "truncated": look["truncated"], "empty_reason": empty,
                "per_significance": look["per_significance"], "symbol": look["symbol"]}

    def star_fractions(self, symbol, molecular_consequence="missense variant", min_stars=2):
        """Count-endpoint measurement of what a star filter costs, with no record paging.

        ``{"n_total", "n_min_stars", "fraction", "min_stars", "query", "query_min_stars",
        "query_translation_min_stars"}``. Measured: BRCA1 missense 1079/6464 = 16.7% at 2 stars or
        better; TP53 missense 550/1522 = 36.1%. Within the pathogenic-or-benign cohort the same filter
        keeps 480 of 547 (87.8%), so the cost of requiring 2 stars is almost entirely the removal of
        assertions that were never labels.
        """
        base = self.gene_term(symbol, molecular_consequence=molecular_consequence)
        tot = self.count(base)
        q2 = f"({base}) AND ({self.min_stars_term(min_stars)})"
        strict = self.count(q2)
        return {"n_total": tot, "n_min_stars": strict,
                "fraction": (strict / tot) if tot else 0.0, "min_stars": int(min_stars),
                "query": base, "query_min_stars": q2,
                "query_translation_min_stars": self.last_query.get("query_translation", "")}

    def provenance(self):
        return self.n.provenance()


def check_wildtype(labels, sequence):
    """Check label rows against the protein sequence they will be scored on.

    ``labels`` is `labels_for_plm(...)["labels"]` (or anything with `pos`/`wt`). Returns
    ``{"n": int, "n_match": int, "n_mismatch": int, "n_out_of_range": int, "match_rate": float|None,
    "empty_reason": str, "mismatches": [...]}``.

    **`match_rate` is `None`, not 0.0, when `n == 0`.** Nothing was checked, and a caller told to
    "report `match_rate`" would otherwise publish 0% — a total RefSeq-to-UniProt numbering failure —
    for an empty label set (e.g. `labels_for_plm` on a gene with
    `empty_reason="no_high_confidence_labels"`). `empty_reason` is `"no_labels_checked"` in that case.

    ClinVar numbers a change against a RefSeq transcript's protein; a PLM is usually run on a UniProt
    sequence. For BRCA1 (NM_007294.4 / P38398, 1863 aa) and TP53 (NM_000546.6 / P04637, 393 aa) the two
    coincide, but an isoform mismatch elsewhere shifts every position and produces a benchmark that is
    silently scoring the wrong residues. Run this before scoring and report `match_rate`; it is the
    same check `plm.score_variants` applies, surfaced early so the cost is a number rather than a
    surprise rejection list.
    """
    seq = str(sequence or "")
    n = n_match = n_out = 0
    mism = []
    for r in labels:
        pos, wt = int(r["pos"]), str(r["wt"]).upper()
        n += 1
        if not 1 <= pos <= len(seq):
            n_out += 1
            mism.append({"pos": pos, "wt": wt, "seq": None})
        elif seq[pos - 1] == wt:
            n_match += 1
        else:
            mism.append({"pos": pos, "wt": wt, "seq": seq[pos - 1]})
    return {"n": n, "n_match": n_match, "n_mismatch": n - n_match, "n_out_of_range": n_out,
            "match_rate": (n_match / n) if n else None,
            "empty_reason": "" if n else "no_labels_checked", "mismatches": mism[:20]}
