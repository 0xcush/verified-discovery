#!/usr/bin/env python3
"""Tests for lib/bio/genomics.py — gnomAD allele frequencies and HGVS protein parsing.

This module had no test coverage at all, while three briefs make ancestry claims on top of it
(`plm-variant-ancestry-bias`, `pharmacogene-ancestry-divergence`, `gwas-ancestry-representation`).
An ancestry claim is among the highest-stakes claims this repository makes, so the properties that
decide whether one is readable are asserted here against real gnomAD content off `data/cache`.

Run: .venv/bin/python tests/test_genomics.py
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.genomics import GnomAD, ANCESTRY, ANCESTRY_BY_CALL_SET, parse_hgvsp  # noqa: E402

PASS, FAIL = [], []

# Measured on gnomad_r4 on 2026-10-17. CYP2C9 is a CPIC pharmacogene, so it is the gene this
# repository's ancestry work actually reads.
GENE = "CYP2C9"
CANON = "ENST00000260682"
N_VARIANTS, N_MISSENSE, N_ROWS, N_NONCANON = 2424, 871, 869, 2
N_EXOME, N_GENOME = 821, 48


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def test_parse_hgvsp():
    check("a clean single-residue substitution parses", parse_hgvsp("p.Leu515Pro") == (515, "L", "P"),
          str(parse_hgvsp("p.Leu515Pro")))
    # Everything that is not a substitution between two of the standard twenty must be refused rather
    # than guessed at: a frameshift or a nonsense call has no (pos, wt, mt) a language model can score,
    # and inventing one is the isoform/consequence error that produces a plausible wrong answer.
    for bad in ("p.Leu515=", "p.Leu515fs", "p.Arg132Ter", "p.Met1?", "p.Sec100Ala", "p.L515P",
                "c.1544T>C", "", None, "p.Ter515Leu"):
        check(f"{bad!r} is refused", parse_hgvsp(bad) is None, str(parse_hgvsp(bad)))


def test_missense_table():
    rows, meta = GnomAD().missense_table(GENE)
    check("the canonical transcript is the one gnomAD reports",
          meta["canonical_transcript_id"] == CANON, str(meta["canonical_transcript_id"]))
    check("the variant and missense counts are stable", 
          (meta["n_variants"], meta["n_missense"]) == (N_VARIANTS, N_MISSENSE),
          f'{meta["n_variants"]}/{meta["n_missense"]}')
    check("non-canonical rows are dropped and counted, not scored against the wrong sequence",
          meta["n_dropped_non_canonical"] == N_NONCANON and meta["n_rows"] == N_ROWS,
          f'dropped {meta["n_dropped_non_canonical"]}, rows {meta["n_rows"]}')
    check("every row the table keeps is on the canonical transcript",
          all(r["transcript_id"] == CANON for r in rows))
    check("and every row carries a parsed substitution",
          all(isinstance(r["pos"], int) and r["wt"] and r["mt"] for r in rows))

    # The ancestry labels have to be the ones the module documents, or a caller indexing pop["amr"]
    # reads a missing key as an absent measurement.
    ids = set()
    for r in rows:
        ids |= set(r["pop"])
    check("every ancestry id gnomAD returns is documented in ANCESTRY",
          not (ids - set(ANCESTRY)), str(sorted(ids - set(ANCESTRY))))
    check("and ANCESTRY documents no id gnomAD does not return",
          not (set(ANCESTRY) - ids), str(sorted(set(ANCESTRY) - ids)))

    # The group set is a property of the CALL SET, not of gnomAD v4. `ami` was missing from ANCESTRY
    # until this assertion was written, and it appears on the 48 genome rows and on no exome row — so
    # summing allele counts over ANCESTRY came up short on exactly those rows, and a per-group table
    # built by iterating the dict silently omitted a group that exists for some variants and not others.
    per = {}
    for r in rows:
        per.setdefault(r["source"], set()).update(r["pop"])
    check("the exome and genome call sets do not report the same ancestry groups",
          per["genome"] - per["exome"] == {"ami"},
          f'genome-only {sorted(per["genome"] - per["exome"])}, exome-only {sorted(per["exome"] - per["genome"])}')
    check("and ANCESTRY_BY_CALL_SET records which groups each one carries",
          set(ANCESTRY_BY_CALL_SET["exome"]) == per["exome"]
          and set(ANCESTRY_BY_CALL_SET["genome"]) == per["genome"],
          str({k: len(v) for k, v in ANCESTRY_BY_CALL_SET.items()}))

    # An allele number of zero means the group was not called, not that the frequency is zero.
    zeros = [(g, p) for r in rows for g, p in r["pop"].items() if not p["an"]]
    check("a group with no alleles called reports af None, never 0.0",
          all(p["af"] is None for _, p in zeros), f"{len(zeros)} such groups")
    check("and a group with alleles called reports af = ac/an",
          all(abs(p["af"] - p["ac"] / p["an"]) < 1e-12
              for r in rows for p in r["pop"].values() if p["an"]))


def test_call_set_mix_is_counted():
    """The docstring warned that mixing call sets is a silent confounder and gave no number to report.

    Measured on CYP2C9: 821 exome rows at a median AN of 1,461,604 against 48 genome rows at 152,156 —
    a 9.6-fold difference in sample size inside one gene. A contrast taken within a variant is
    unaffected, since both ancestry groups come from the same call set on that row; an aggregate taken
    across variants is pooling two denominators.
    """
    rows, meta = GnomAD().missense_table(GENE)
    check("the call-set mix is counted", (meta["n_exome"], meta["n_genome"]) == (N_EXOME, N_GENOME),
          f'{meta["n_exome"]}/{meta["n_genome"]}')
    check("every row's source is recorded, so the mix can be stratified",
          all(r["source"] in ("exome", "genome") for r in rows))
    check("the two call sets' median allele numbers differ about tenfold",
          9.0 < meta["an_median_ratio"] < 10.5, str(meta["an_median_ratio"]))
    check("and the note states it in words, with both counts",
          meta["call_set_note"] and "exome" in meta["call_set_note"]
          and f"{N_GENOME} " in meta["call_set_note"], str(meta["call_set_note"])[:90])
    check("the counts add up to the rows returned",
          meta["n_exome"] + meta["n_genome"] == meta["n_rows"])


def test_unknown_gene_is_not_an_empty_gene():
    """A mistyped symbol must not read as a gene with no missense variants."""
    try:
        rows, meta = GnomAD().missense_table("CYP2C9X")
        check("an unknown gene symbol raises instead of returning an empty table",
              False, f"returned {len(rows)} rows, meta {meta}")
    except RuntimeError as e:
        check("an unknown gene symbol raises instead of returning an empty table",
              "not found" in str(e).lower(), str(e)[:90])


if __name__ == "__main__":
    for fn in (test_parse_hgvsp, test_missense_table, test_call_set_mix_is_counted,
               test_unknown_gene_is_not_an_empty_gene):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
