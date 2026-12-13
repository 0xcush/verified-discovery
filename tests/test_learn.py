#!/usr/bin/env python3
"""The lessons loop lets a model rewrite docs/LESSONS.md. It must not be able to delete what was measured.

learn.py's prompt says "only write a lesson for evidence given below", where the evidence is mined from
reviews and verifier failures. A lesson earned by probing an API or measuring a noise floor has no
recurrence count to justify it, so a learn run would simply drop it — eleven hand-authored lessons were
one model run from deletion when this was noticed. They now live in docs/LESSONS_MEASURED.md, which
learn.py appends verbatim and never writes.
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "orchestrator"))
sys.path.insert(0, str(REPO / "lib"))

import learn, capability

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def test_compose():
    model_output = "# Lessons\n\nintro line\n\n### A mined lesson\n<!-- lesson: n_briefs=3 -->\nbody\n"
    out = learn.compose(model_output)

    check("the model's mined section survives", "### A mined lesson" in out)
    check("and the measured section is appended", learn.MEASURED_MARK in out)
    check("with the measured lessons themselves, not just the marker",
          out.count("\n## ") >= 5, f'{out.count(chr(10) + "## ")} measured headings')

    # Idempotence. The model is told to write the whole file; if it echoes a previous copy of the
    # measured section back, composing again must not duplicate it.
    twice = learn.compose(out)
    check("composing twice does not duplicate the measured section",
          twice.count(learn.MEASURED_MARK) == 1, f"{twice.count(learn.MEASURED_MARK)} markers")
    check("and is byte-identical to composing once", twice == out)

    # The measured file's own title must not land in the middle of LESSONS.md.
    check("the measured file's own H1 title is dropped", "# Measured lessons" not in out)

    # A model that deletes everything still cannot take the measured lessons with it.
    bare = learn.compose("")
    check("even an empty mined section keeps the measured lessons",
          learn.MEASURED_MARK in bare and bare.count("\n## ") >= 5, str(len(bare)))


def test_measured_file():
    check("docs/LESSONS_MEASURED.md exists", learn.MEASURED.exists(), str(learn.MEASURED))
    body = learn.MEASURED.read_text()
    check("it holds the measured lessons", body.count("\n## ") >= 5, f'{body.count(chr(10) + "## ")} headings')

    # It must not contain relaxing language either — the screen applies to everything in LESSONS.md,
    # and the composed file is what a worker reads.
    ok, bad = learn.screen(body)
    check("and contains no language that grants permission to do less", ok, str(bad))

    composed = learn.compose("# Lessons\n\n### x\nbody\n")
    ok, bad = learn.screen(composed)
    check("the composed file passes the relaxing-language screen", ok, str(bad))


def test_protected():
    check("the measured lessons file is protected from autonomous self-modification",
          "docs/LESSONS_MEASURED.md" in capability.PROTECTED, str(capability.PROTECTED))
    check("and so is the self-test harness that decides whether the suite is green",
          "orchestrator/selftest.py" in capability.PROTECTED, str(capability.PROTECTED))
    # The guard reads git status for these paths; every entry must be a real path or it guards nothing.
    missing = [p for p in capability.PROTECTED if not (REPO / p).exists()]
    check("every protected path exists, so none of them is guarding nothing", not missing, str(missing))


def test_lessons_md_is_composed():
    """The live file must already carry both sections, or a worker is reading only half of them."""
    md = (REPO / "docs" / "LESSONS.md").read_text()
    check("the live LESSONS.md carries the measured marker", learn.MEASURED_MARK in md)
    check("and both the mined and the measured lessons",
          md.count("### ") >= 5 and md.count("\n## ") >= 5,
          f'{md.count("### ")} mined, {md.count(chr(10) + "## ")} measured')


if __name__ == "__main__":
    for fn in (test_compose, test_measured_file, test_protected, test_lessons_md_is_composed):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
