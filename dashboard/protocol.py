"""The Protocol page: how this system was set up, how it runs, its architecture, and what it has learned.

Everything that can be read from the repository is read from it at build time -- the scope guard and the
worker workflow from AGENTS.md, the loop schedule from the unit files in ops/,
the build history from git, every lesson from docs/ -- because a page that explains a self-modifying
system goes stale silently, and stale documentation is the failure this system exists to prevent.

What cannot be read from a file is judgement: the phase summaries, the principles distilled from the
lessons, and the corrections log. Those are written here, dated, and each names the record it rests on.

Robustness. Each section is built inside `_safe()`. A section whose source is missing or unparsable is
replaced by a visible warning naming the error, never dropped -- a page that silently loses a section
reads exactly like a page that had nothing to say. `selfcheck()` then verifies the rendered page against
its sources (every lesson in docs/ appears, anchors are unique, no section failed) and the build prints
what it found.
"""
from __future__ import annotations

import html
import os
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import markdown

REPO = Path(__file__).resolve().parents[1]
E = html.escape

FAILED: list[str] = []          # sections that could not be generated on this build


# ---------------------------------------------------------------------------------------------- helpers

def _md(text: str) -> str:
    # Python-Markdown needs a blank line before a list that follows a paragraph line; the docs here are
    # written for GitHub's renderer, which does not, so a list would otherwise run inline as "- a - b".
    text = re.sub(r"(?m)^([^\n\-*\s|#][^\n]*)\n(?=[-*] )", r"\1\n\n", text or "")
    return markdown.markdown(text, extensions=["tables", "fenced_code"])


def _inline(text: str) -> str:
    """One line of markdown (a heading) as inline HTML: `code` and **bold**, everything else escaped."""
    out = E(text)
    out = re.sub(r"`([^`]+)`", r"<code>\1</code>", out)
    return re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", out)


def live_checks() -> tuple[list[str], list[tuple[str, str]]]:
    """The checks each verifier runs, read from source now rather than from a dated snapshot: the brief
    verifier's CHECKS registry, and every `Check("name", ..., "severity")` the paper gate returns."""
    v = _read("orchestrator/verify.py")
    m = re.search(r"^CHECKS\s*=\s*\[(.*?)^\]", v, flags=re.M | re.S)
    brief = re.findall(r'\(\s*"(\w+)"\s*,', m.group(1)) if m else []
    paper = re.findall(r'return Check\("(\w+)",[^\n]*?"(critical|major|minor)"', _read("lib/paper/verify.py"))
    if not brief or not paper:
        raise KeyError("could not read the verifiers' check lists")
    return brief, paper


def _read(rel: str) -> str:
    return (REPO / rel).read_text(encoding="utf-8")


def _section_of(text: str, heading: str, level: int = 2) -> str:
    """The body under a markdown heading that starts with `heading`, up to the next heading of the same
    or a higher level. Raises if the heading is missing, so a renamed section is reported, not skipped."""
    hashes = "#" * level
    m = re.search(rf"^{hashes}\s+{re.escape(heading)}[^\n]*\n", text, flags=re.M)
    if not m:
        raise KeyError(f"heading {hashes} {heading!r} not found")
    rest = text[m.end():]
    nxt = re.search(rf"^#{{1,{level}}}\s", rest, flags=re.M)
    return rest[: nxt.start()] if nxt else rest


def _slug(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", s.lower()).strip("-")[:60] or "x"


def _safe(name: str, fn, *a, **k) -> str:
    try:
        return fn(*a, **k)
    except Exception as e:                       # noqa: BLE001 -- reported on the page and in the build log
        FAILED.append(f"{name}: {type(e).__name__}: {e}")
        return (f'<div class="card" style="border-left:3px solid var(--crit)"><p class="meta" style="margin:0">'
                f'<b>This section could not be generated on this build.</b> {E(name)} &mdash; '
                f'<span class="mono">{E(type(e).__name__)}: {E(str(e))[:300]}</span>. Its source changed '
                f'shape; the rest of the page is unaffected.</p></div>')


def _h2(anchor: str, num: str, title: str, sub: str = "") -> str:
    s = f'<span class="sub">{E(sub)}</span>' if sub else ""
    return f'<header id="{anchor}"><h2>{E(num)} &middot; {E(title)}{s}</h2></header>'


def _note(text: str, tone: str = "accent") -> str:
    return (f'<div class="card" style="border-left:3px solid var(--{tone})"><p class="meta" style="margin:0">'
            f'{text}</p></div>')


def _git(*args: str) -> str:
    return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True,
                          timeout=30, check=True).stdout


# ---------------------------------------------------------------------------------------------- facts

def at_a_glance(backlog, briefs, pap) -> str:
    log = _git("log", "--format=%ct").split()
    first = datetime.fromtimestamp(int(log[-1]), timezone.utc)
    last = datetime.fromtimestamp(int(log[0]), timezone.utc)
    hours = (last - first).total_seconds() / 3600
    def lines(paths):
        return sum(sum(1 for _ in q.open(encoding="utf-8", errors="replace")) for q in paths)
    # The harness and the research are counted apart: the briefs' own analysis scripts are output of the
    # system, not the system, and adding them together quadruples the figure.
    harness = [q for d in ("lib", "orchestrator", "dashboard", "ops", "tests", "bench")
               for q in (REPO / d).rglob("*.py") if "__pycache__" not in q.parts]
    analyses = list((REPO / "briefs").glob("*/analysis.py"))
    loc, n_test_loc = lines(harness), lines(q for q in harness if "tests" in q.relative_to(REPO).parts[:1])
    tests = sorted((REPO / "tests").glob("test_*.py"))
    status = {}
    for t in backlog:
        status[t.get("status")] = status.get(t.get("status"), 0) + 1
    n_result = sum(1 for b in briefs.values() if b.get("result"))
    clients = [p for p in (REPO / "lib" / "bio").glob("*.py") if p.name != "__init__.py"]
    papers = (pap or {}).get("papers") or []
    n_pdf = sum(1 for r in papers if (REPO / "papers" / r["slug"] / "build" / f"{r['slug']}.pdf").is_file())
    n_lessons = len(mined_lessons()) + len(measured_lessons())

    def t(label, v, d):
        return f'<div class="tile"><div class="l">{E(label)}</div><div class="v">{v}</div><div class="d">{d}</div></div>'

    return ('<div class="tiles proto-tiles">'
            + t("Built over", f"{hours:.0f}<small>h</small>",
                f"{len(log)} commits, {first:%Y-%m-%d %H:%M} to {last:%Y-%m-%d %H:%M} UTC")
            + t("Harness", f"{loc:,}", f"lines of Python in {len(harness)} files; {n_test_loc:,} are tests, in {len(tests)} suites")
            + t("Analyses", f"{lines(analyses):,}", f"lines in {len(analyses)} briefs' own analysis.py")
            + t("Questions", f"{len(backlog)}",
                f"{status.get('accepted', 0)} accepted &middot; {n_result} with a result")
            + t("Public sources", f"{len(clients)}", "key-free clients in lib/bio, every request cached")
            + t("Papers", f"{sum(1 for r in papers if r.get('built'))}",
                f"drafted &middot; {n_pdf} with a compiled PDF")
            + t("Lessons", f"{n_lessons}", "mined and measured, in docs/LESSONS.md")
            + t("Gates", f"{len(live_checks()[0])} + {len(live_checks()[1])}",
                "deterministic checks on a brief, then on a paper")
            + "</div>")


# ---------------------------------------------------------------------------------------------- part A

DECISIONS = [
    ("2026-10-16", "Build an autonomous AI-for-science system for Latin America on public data, with outputs "
                   "<b>as robust as possible</b>, a private repository and a live dashboard."),
    ("2026-10-16", "Run headless Cursor workers in parallel on a schedule. The orchestrator commits; workers never do."),
    ("2026-10-16", "<b>Move the domain from biodiversity to biotech</b>: therapeutics, diagnostics, target "
                   "informatics, the clinical-research landscape and population genomics. The biodiversity "
                   "questions were parked with the reason recorded, not deleted."),
    ("2026-10-16", "Make the system improve itself, with the technical innovation visible."),
    ("2026-10-17", "Route research, revision and review to the models that still had quota after the monthly "
                   "pool ran out, and let the loop change its own checks <b>only through a planted-defect "
                   "meta-benchmark</b>, so the autonomy cannot grade its own homework."),
    ("2026-10-17", "Give fresh dual reviews to every brief hit by the crashed-reviewer merge bug; allow a "
                   "same-family review to block but never to accept alone."),
    ("2026-10-17", "Wrap up the research, drain, pause the loops and take a snapshot; document the system end "
                   "to end; write a paper about the system first."),
    ("2026-10-18", "Keep the loops off, including after a reboot. Author the papers as <b>LATAM BIO</b>. "
                   "Produce submission PDFs."),
    ("2026-10-18", "Land the second session's open work only after adversarial verification, with the loop's "
                   "ability to edit its own checks off by default."),
]


def purpose() -> str:
    agents = _read("AGENTS.md")
    guard = _section_of(agents, "Scope guard").strip()
    intro = agents.split("## Scope guard")[0]
    m = re.search(r"You are one worker.*?(?=\n\n)", intro, flags=re.S)
    who = m.group(0) if m else ""
    rows = "".join(f'<tr><td class="mono" style="white-space:nowrap">{d}</td><td>{t}</td></tr>'
                   for d, t in DECISIONS)
    return f"""
<div class="grid2"><div class="card"><h3 style="margin-top:0">What it is for</h3><div class="md">{_md(who)}</div>
<p class="meta">The test of the whole system is whether its output survives people trying to break it. So
the question it asks of every result is not "is this interesting" but "what would have to be true for this
to be wrong, and did we check".</p></div>
<div class="card" style="border-left:3px solid var(--crit)"><h3 style="margin-top:0">The scope guard, verbatim</h3>
<div class="md">{_md(guard)}</div><p class="meta">Read from <span class="mono">AGENTS.md</span> at build time.
It is part of every worker's contract rather than a model's judgement, and a worker that meets a task
requiring anything outside it must fail the task and say why.</p></div></div>
<h3 style="margin:22px 0 8px">The decisions that shaped it</h3>
<p class="meta" style="max-width:76ch">Every design choice below traces to one of these. They are the
owner's decisions, in order; the system's job was to implement them without weakening any.</p>
<div class="card tbl"><table><thead><tr><th>Date</th><th>Decision</th></tr></thead><tbody>{rows}</tbody></table></div>"""


# The build history, in phases. Boundaries are UTC; commits are placed by committer time, because author
# times in this repository come from two machines' clocks in two time zones.
PHASES = [
    ("2026-10-16T17:10", "Foundation",
     "An orchestrator, a worker contract and a seed backlog, then everything needed to run them unattended: "
     "model fallback chains for when a model's quota runs out, a cycle runner, systemd timers, a dashboard "
     "and a password-gated deploy. Within the first half hour came the robustness protocol: "
     "pre-registration, rubric-scored dual review, automated citation and pre-registration checks, and a "
     "methods standard. At 17:08 the domain moved from biodiversity to biotech, with nine cached public "
     "clients written for it."),
    ("2026-10-17T00:00", "The self-improving loop",
     "The deterministic verifier, lesson mining, meta-evaluation and a biotech compute layer (protein "
     "language models, cavity detection, conformal intervals, homology clustering). The capability track "
     "builds tools from gaps workers report, with the verification layer protected from it. The first real "
     "defect bought the gate order: two reviewers scored numbers no code could regenerate, so replication "
     "and the verifier now run before any reviewer, and a brief failing either is never reviewed at all. "
     "At about 20:40 every frontier model's monthly quota ran out mid-run."),
    ("2026-10-17T03:00", "Running unattended",
     "Three independent loops, measured model routing, and rescue of analyses killed at their wall clock "
     "(one finished headless in 54 seconds). Stranded briefs, an operator hold for evidence found outside "
     "the gates, and the rule that an infrastructure failure must never be reported as a scientific one."),
    ("2026-10-17T10:00", "Hardening, in two adversarial rounds",
     "Atomic backlog writes after a race was measured to lose 11 of 24 concurrent updates; judging "
     "decoupled from research; a deadline on every loop. Then a sweep for the defect class that runs "
     "through this whole repository -- a check that cannot fire looking like one that passed -- across "
     "statistics primitives, clients, the citation check, the review merge and the self-modification "
     "guard. Five new capabilities were each broken into and repaired twice by independent reviewers."),
    ("2026-10-17T19:05", "Papers, and the pause",
     "A manuscript layer that composes accepted briefs into papers with a gate of its own and no typed "
     "numbers, a ranking by score or evidence date, two harness defects that were blocking briefs from "
     "papers, the repository set up for orchestrated engineering workers, and then the deliberate stop: "
     "drain, pause the timers, snapshot."),
    ("2026-10-18T00:00", "Documentation, the systems paper, and two sessions",
     "The architecture explained from live state, a paper measuring the system's own gates -- whose first "
     "draft reported reviewer crashes as reviewer disagreement and was corrected -- the first adversarial "
     "review of the drafted papers, and the second session's scheduler restructure. The fact lock was found "
     "to be write-only and wired."),
    ("2100-01-01T00:00", "Submission",
     "Compiled PDFs that fail on any character the font drops, author lists taken from the scholarly "
     "record, the papers authored as LATAM BIO, and the loops disabled at boot. From the second session: "
     "replication that compares intervals and sensitivity outcomes, not only point values, and a "
     "citation check that refuses an author list that is not a list of full names."),
]


def timeline() -> str:
    raw = _git("log", "--reverse", "--format=%ct%x1f%h%x1f%s")
    commits = []
    for line in raw.splitlines():
        ct, h, s = line.split("\x1f", 2)
        commits.append((datetime.fromtimestamp(int(ct), timezone.utc), h, s))
    bounds = [datetime.fromisoformat(b).replace(tzinfo=timezone.utc) for b, _, _ in PHASES]
    groups: list[list] = [[] for _ in PHASES]
    for c in commits:
        i = next(k for k, b in enumerate(bounds) if c[0] < b)
        groups[i].append(c)
    out = []
    for (_, name, summary), g in zip(PHASES, groups):
        if not g:
            continue
        loop = [c for c in g if re.match(r"cycle \d{4}-", c[2])]
        human = [c for c in g if c not in loop]
        items = "".join(f'<li><span class="mono">{c[0]:%m-%d %H:%M}</span> <span class="mono" '
                        f'style="color:var(--muted)">{E(c[1])}</span> {E(c[2])}</li>' for c in human)
        span = f"{g[0][0]:%Y-%m-%d %H:%M} &ndash; {g[-1][0]:%m-%d %H:%M} UTC"
        auto = (f" &middot; {len(loop)} written by the autonomous loop itself" if loop else "")
        out.append(f"""<div class="lesson"><h3>{E(name)}</h3>
<div class="m">{span} &middot; {len(human)} engineering commits{auto}</div>
<p>{E(summary)}</p>
<details style="margin-top:8px"><summary>The {len(human)} commits</summary>
<ul style="font-size:13.5px;margin:8px 0 0;padding-left:18px;color:var(--ink-2)">{items}</ul></details></div>""")
    return ('<p class="meta" style="max-width:76ch">Read from <span class="mono">git log</span> on every '
            'build. The phase boundaries and summaries are written by hand; the commits under each are '
            'not.</p>' + "".join(out))


def machine() -> str:
    cores = os.cpu_count() or 0
    mem_gb = None
    try:
        m = re.search(r"MemTotal:\s+(\d+)", Path("/proc/meminfo").read_text())
        mem_gb = int(m.group(1)) / 1024 / 1024 if m else None
    except OSError:
        pass
    mem = f"{mem_gb:.1f} GB" if mem_gb else "unknown"
    return f"""
<div class="layers">
<div><div class="n">COMPUTE</div><h3>One small VPS</h3><p>{cores} CPU cores, {mem} of memory, no GPU, shared by
every concurrent agent, analysis and loop. That single fact shapes the scheduler: an ESM-2 forward pass takes
about 0.5 s alone and about 10 s under contention, so starting another worker on a loaded box slows every
running analysis toward its wall clock. Admission control checks memory, disk, live agents and load average,
and torch runs one thread by default.</p></div>
<div><div class="n">MODELS</div><h3>Headless Cursor agents</h3><p>Research, revision, review and planning all run
as <span class="mono">cursor-agent -p</span> on a flat subscription. Every role has an ordered fallback chain;
a model out of quota is recorded with a cooldown shared across processes, so nobody re-probes a dead model.
The monthly pool for every frontier model ran out on the first evening, which is why routing is measured
rather than assumed and why the review merge labels whether its two reviewers were really independent.</p></div>
<div><div class="n">DATA</div><h3>Public, key-free archives</h3><p>ChEMBL, PubChem, UniProt, AlphaFold DB, PDB,
Open Targets, gnomAD, GWAS Catalog, ClinVar, Ensembl, InterPro, STRING, ENA, NCBI, ClinicalTrials.gov, Europe
PMC, WHO GHO and OpenAlex, among others. Every request is cached on disk so a re-run and a replication replay
identical inputs. OpenAlex is called through its polite pool. Sources that need an account (TriTrypDB
searches, PatentsView) are recorded as gaps, not worked around.</p></div>
<div><div class="n">PUBLICATION</div><h3>One repository, one static site</h3><p>The repository holds the
code, the briefs and the loop state. The site is static, generated by <span class="mono">dashboard/build.py</span>
from the same files, so every number on it can be traced to a <span class="mono">result.json</span> here.</p></div>
</div>"""


def worker_protocol() -> str:
    agents = _read("AGENTS.md")
    flow = _section_of(agents, "Workflow")
    hard = _section_of(agents, "Hard rules")
    rules = re.findall(r"^(\d+[a-z]?)\.\s+(.+?)(?=\n\d+[a-z]?\.\s|\Z)", hard, flags=re.M | re.S)
    if not rules:
        raise KeyError("no numbered rules under '## Hard rules'")

    def first(t):
        # The rule's own statement: the bold label and the sentence after it. A line is not a sentence --
        # AGENTS.md wraps at 110 columns, so cutting at the first newline ended rules mid-clause.
        flat = " ".join(t.split())
        m = re.match(r"(\*\*.+?\*\*.*?[.!?:])(?=\s|$)", flat)
        return _md(m.group(1) if m else flat[:200])

    rows = "".join(f'<tr><td class="mono" style="vertical-align:top">{E(n)}</td><td><div class="md" '
                   f'style="font-size:14px">{first(t)}</div><details><summary>Full rule</summary><div class="md" '
                   f'style="font-size:13.5px">{_md(t)}</div></details></td></tr>' for n, t in rules)
    contract = _read("docs/CONTRACT.md")
    files = re.findall(r"^##\s+(.+)$", contract, flags=re.M)
    frows = "".join(f'<li class="mono" style="font-size:13.5px">{E(f)}</li>' for f in files)
    return f"""
<p class="meta" style="max-width:76ch">What a research worker is handed is one task and this contract. The
workflow and the hard rules below are read from <span class="mono">AGENTS.md</span> at build time, so they are
the ones workers are actually given today.</p>
<div class="cols"><div class="card"><h3 style="margin-top:0">The workflow, in order</h3><div class="md">{_md(flow)}</div></div>
<div><div class="card tbl"><table><thead><tr><th>#</th><th>Hard rule</th></tr></thead><tbody>{rows}</tbody></table></div>
<div class="card" style="margin-top:16px"><h3 style="margin-top:0">What a brief directory holds</h3>
<ul style="margin:6px 0 0;padding-left:18px">{frows}</ul>
<p class="meta">Formats from <span class="mono">docs/CONTRACT.md</span>.</p></div></div></div>"""


def methods_standard() -> str:
    m = _read("docs/METHODS.md")
    heads = re.findall(r"^##\s+(.+)$", m, flags=re.M)
    items = "".join(f"<li>{E(h)}</li>" for h in heads)
    return f"""
<div class="grid2"><div class="card"><h3 style="margin-top:0">The statistical standard</h3>
<ol style="margin:6px 0 0;padding-left:20px;columns:2;column-gap:24px;font-size:14px">{items}</ol>
<p class="meta">Section headings of <span class="mono">docs/METHODS.md</span>; the full text is on the
<a href="methods.html">Methods</a> page.</p></div>
<div class="card"><h3 style="margin-top:0">The rules that carry most weight</h3><ul class="meta" style="padding-left:18px;margin:6px 0 0">
<li><b>Pre-register before code.</b> The plan's hash is stamped into the result and compared; backfilling one
is forbidden, and a brief without one must call itself exploratory.</li>
<li><b>Counts are counts of records.</b> ChEMBL holds what was published, ClinicalTrials.gov what was
registered. Every denominator is named.</li>
<li><b>Resample the cluster, not the row.</b> Intervals on millions of correlated rows are fake precision.</li>
<li><b>Correct for scanning.</b> Many targets, genes or countries need FDR control or a pre-registered
shortlist.</li>
<li><b>Triangulate.</b> The headline is checked against a second independent source where one exists, and
confidence is capped where none does.</li>
<li><b>A sensitivity "holds" only on numbers.</b> Its interval must exclude the null; sign agreement is not
enough.</li>
<li><b>Overclaiming costs more than caution.</b> Reviewers score calibration.</li></ul></div></div>"""


def acceptance() -> str:
    return """
<div class="steps" style="max-width:80ch">
<div><div><h3>The deterministic verifier runs first</h3><p>Executable checks over the result, the prose and the
analysis source. A critical failure blocks acceptance whatever any reviewer says, and the reviewers are then not
run at all, because no verdict of theirs could change the outcome.</p></div></div>
<div><div><h3>Independent replication runs second</h3><p>The analysis is re-run from scratch in a clean directory
carrying only the brief's declared inputs, and every key finding is diffed. A kill with no traceback is
<i>inconclusive</i> and defers the brief; a traceback or a timeout is a real failure, because how long an
analysis takes is a property of the analysis.</p></div></div>
<div><div><h3>Two model reviewers advise</h3><p>Scored on a five-item rubric, the score derived from the rubric
rather than taken from the reviewer, the second reviewer drawn from a different model where one is reachable and
labelled as not independent where none is. Acceptance needs both reviews valid, a mean of at least eight and no
critical issue; with one valid review the brief waits rather than being accepted on one model's score.
<b>Known defect on the main branch today:</b> when the <i>first</i> reviewer crashes, its placeholder &mdash; a
score of zero with a critical issue &mdash; still enters the merge and rejects the brief. The fix, which treats a
crashed review as absent, and the owner's rule that a same-family review may block but never accept alone, are in
a draft that has not yet passed verification.</p></div></div>
<div><div><h3>Revise at most twice, and stop when nothing moves</h3><p>A revision that changes which check
fails has made progress; one that leaves the same check failing will not do better a third time, so it stops
and says so.</p></div></div>
<div><div><h3>An operator hold can only withhold</h3><p>A defect established by measurement outside the gates is
recorded on the task with its evidence. It blocks acceptance for one revision and is cleared by hand. It can never
grant acceptance.</p></div></div>
<div><div><h3>Papers have a gate of their own</h3><p>A manuscript may quote only briefs that passed the verifier
and replicated. Every number is a token resolved from the live brief, locked against the last accepted build,
and the PDF fails if typesetting drops a single character.</p></div></div>
</div>"""


def loops() -> str:
    rows = []
    for t in sorted((REPO / "ops").glob("bio-*.timer")):
        unit = t.stem
        ti = t.read_text()
        svc = (REPO / "ops" / f"{unit}.service")
        sv = svc.read_text() if svc.is_file() else ""
        every = (re.search(r"^OnUnitActiveSec=(.+)$", ti, flags=re.M) or [None, "?"])[1]
        tmo = (re.search(r"^TimeoutStartSec=(.+)$", sv, flags=re.M) or [None, "?"])[1]
        cmd = (re.search(r"^ExecStart=(.+)$", sv, flags=re.M) or [None, ""])[1]
        cmd = cmd.replace(str(REPO) + "/", "").replace(".venv/bin/python ", "")
        state = _unit_state(f"{unit}.timer")
        rows.append(f'<tr><td class="mono">{E(unit)}</td><td class="mono">{E(every)} after the last run</td>'
                    f'<td class="mono">{E(tmo)}</td><td class="mono" style="font-size:12.5px">{E(cmd)}</td>'
                    f'<td class="mono">{E(state)}</td></tr>')
    return f"""
<p class="meta" style="max-width:76ch">Read from the unit files in <span class="mono">ops/</span> and from
systemd at build time. The interval runs from the end of the previous run, so a slow loop delays itself and
never overlaps; each loop has its own lock, so a cheap loop never queues behind an expensive one; and a
failed run triggers an alert unit.</p>
<div class="card tbl"><table><thead><tr><th>Loop</th><th>Every</th><th>Killed after</th><th>Runs</th>
<th>State at build</th></tr></thead><tbody>{"".join(rows)}</tbody></table></div>
<div class="grid2" style="margin-top:16px"><div class="card"><h3 style="margin-top:0">What each loop is for</h3>
<ul class="meta" style="padding-left:18px;margin:6px 0 0">
<li><b>cycle</b> &mdash; a short scheduler tick: routing, rescue, planning new questions, and launching
research as detached units.</li>
<li><b>sweep</b> &mdash; judges any brief whose research has finished: verify, replicate, review, revise.
Its own lock, so a finished brief is judged within minutes whatever research is running.</li>
<li><b>improve</b> &mdash; the slow tail: evaluation, lesson mining, capability building, the regression
suite, the dashboard and the deploy.</li>
<li><b>rescue</b> &mdash; re-runs analyses killed at their wall clock. Costs no model quota.</li>
<li><b>warm</b> &mdash; fills the caches the pending questions are about to need, at low priority, standing
down when the box is busy.</li></ul></div>
<div class="card"><h3 style="margin-top:0">The rules every loop follows</h3>
<ul class="meta" style="padding-left:18px;margin:6px 0 0">
<li>End by returning, under a deadline set below the unit's timeout, leaving room for the longest stage it
can start. A loop that is killed abandons its claims.</li>
<li>Refuse rather than proceed when the box has no headroom; the queue is what makes refusing safe.</li>
<li>Claim a brief with a compare-and-set transition, never a blind write, and change shared state only inside
one lock around the read.</li>
<li>Journal every stage failure. Deciding not to stop is fine; deciding not to record never is.</li>
<li>Oldest-waiting brief first.</li></ul></div></div>"""


def _unit_state(unit: str) -> str:
    try:
        en = subprocess.run(["systemctl", "--user", "is-enabled", unit], capture_output=True, text=True,
                            timeout=10).stdout.strip() or "unknown"
        ac = subprocess.run(["systemctl", "--user", "is-active", unit], capture_output=True, text=True,
                            timeout=10).stdout.strip() or "unknown"
        if en == "not-found":
            return "not installed here"
        return f"{en}, {ac}"
    except (OSError, subprocess.SubprocessError):
        return "not readable here"


def tracks() -> str:
    si = _read("docs/SELF_IMPROVEMENT.md")
    found = re.findall(r"^###\s+(Track\s+\d+:\s*.+)$", si, flags=re.M)
    if not found:
        raise KeyError("no '### Track N:' headings in docs/SELF_IMPROVEMENT.md")
    out = []
    for title in found:
        body = _section_of(si, title, level=3).strip()
        first = body.split("\n\n")[0]
        out.append(f'<div class="lesson"><h3>{E(title)}</h3><div class="md" style="font-size:14px">'
                   f'{_md(first)}</div><details><summary>Full text</summary><div class="md" '
                   f'style="font-size:14px">{_md(body)}</div></details></div>')
    guard = _section_of(si, "4. Guard rails on self-modification")
    return (f'<p class="meta" style="max-width:76ch">The system improves along {len(found)} tracks, each '
            f'closing a different feedback loop and each written after something went wrong. Titles and '
            f'opening paragraphs are read from <span class="mono">docs/SELF_IMPROVEMENT.md</span>.</p>'
            + "".join(out)
            + f'<h3 style="margin:22px 0 8px">Guard rails on self-modification</h3>'
              f'<div class="card"><div class="md">{_md(guard)}</div></div>')


# ---------------------------------------------------------------------------------------------- part C

PRINCIPLES = [
    ("A check that cannot fire looks exactly like a check that passes",
     "The defect class this repository is built around. It is not found by reading, because the code looks "
     "ordinary; it is found by making the check fail on purpose.",
     ["The citation check verified any DOI whose claimed title had no comparable words.",
      "A guard written to catch a dropped organism filter evaluated to \"no problem\" whenever its reference "
      "count was missing, and would have published 335 million entries as one parasite's proteome.",
      "Every NaN comparison is False, so <span class=mono>if coverage &lt; target</span> passed silently on an "
      "empty test set.",
      "The manuscripts' fact lock was written on every build and never read back."]),
    ("An absent measurement is not a zero, a negative or a pass",
     "Three states, not two: present, absent, and unknown. Unknown is reported, never assumed.",
     ["Four clients read an unreadable count as zero records.",
      "A crashed reviewer was written as a score of 0 and averaged in as a rejection; two briefs whose only "
      "real reviewer scored them 8 and 9 were rejected.",
      "Ensembl answers a valid taxon outside its division with HTTP 200 and an empty list, which reads exactly "
      "like \"no ortholog exists\"."]),
    ("A filter you did not verify is a filter you did not apply",
     "Nearly every public bioscience API answers an unsupported field with HTTP 200 and a plausible number.",
     ["ChEMBL ignored <span class=mono>target_organism=</span> and returned all 18,552 targets instead of 20.",
      "One typo in an Ensembl option returned homologies across 209 species.",
      "Entrez rewrites \"Argentina\" into a plant-genus query; NCBI counts chilli peppers as Chile."]),
    ("An infrastructure failure must never be reported as a scientific one",
     "\"We could not check\" and \"it is wrong\" are different answers, and every gate must say which.",
     ["The replication sandbox did not carry the brief's pre-registration, so 18 of 45 analyses would have "
      "\"failed to reproduce\"; the blocked brief replicated exactly once the file was seeded.",
      "A memory kill was recorded as a reproducibility defect and would have sent a worker to hunt a bug that "
      "was not in its code.",
      "The schedule gives way to the measurement: a replication budget was not cut to fit a sweep."]),
    ("Mechanical gates bind; models advise, and are measured",
     "Reviewer agreement is not accuracy, and a reviewer's claim about its own review is not a measurement.",
     ["Two reviewers once scored numbers that no code on disk produced; only replication caught it.",
      "Reviewers from different families agree on verdicts only moderately, and worker confidence carries no "
      "detectable signal about review score.",
      "A reviewer-quality metric was built, measured and thrown away: it rewarded leniency."]),
    ("Before reporting a difference, check both sides measured the same thing",
     "Same object, same unit, same resampling scheme.",
     ["A predicted monomer was compared with a crystallised dimer and produced a 24.82 &Aring; artifact.",
      "A bootstrap of a count of distinct things is biased by about 26 points; an estimate outside its own "
      "interval means the scheme is wrong, not the number.",
      "About a quarter of identical compounds re-measured in two laboratories differ by a full log unit, so a "
      "1-log activity cliff needs its own noise floor."]),
    ("An identifier that resolves is not an identifier that is right",
     "Check identifiers in both directions: the id against the name, and the name back to the id.",
     ["The schistosomiasis ontology id returned 664 targets for arterial calcification of infancy.",
      "A reference proteome can be a strain of its species; joining on taxon id mixes the two."]),
    ("The famous example is extreme; the panel comes before the write-up",
     "Reaching for the well-known case is not dishonest, but it is not representative either.",
     ["TP53 and cruzipain made a dramatic curated-evidence contrast; a 72-protein panel put the two organisms "
      "within two points of each other."]),
    ("Shared state needs a lock around the read and a claim instead of a write",
     "Anything less is a race whose only symptom is work that quietly disappears.",
     ["24 concurrent backlog updates landed 13 and lost 11 before writes were made atomic.",
      "Two sweepers could both take the same brief and buy two reviews twice."]),
    ("A loop must end by returning, and a refusal must actually refuse",
     "Deadlines below timeouts, backpressure that hands work back, and output visible while it matters.",
     ["A sweep killed at its timeout left two threads running, each holding a brief.",
      "A bounded wait that proceeded anyway turned a cap of five agents into six on a box at load 9.3.",
      "A planning loop added zero questions for twelve hours while reporting success, because its failures "
      "were printed and never journalled."]),
    ("Never type a number a system can resolve, and lock what the sentence was written about",
     "A number typed into a manuscript stays correct only until its brief is re-run.",
     ["Adversarial review of the drafted papers found tokens quoting the wrong finding, which every gate had "
      "passed.",
      "Converting a typed 98.9% to a token found it was a mis-rounding of 98.95%.",
      "The first PDF compile showed the papers' references printing one author as \"C and a and r and o\"."]),
    ("What a loop may rewrite and what it may delete are different permissions",
     "Knowledge that cost a measurement should only be removable by hand.",
     ["Eleven hand-authored lessons were one model run from silent deletion by the lesson miner.",
      "The test suite wrote 80 events that never happened into the journal the system learns from."]),
    ("A list of things to protect, maintained by hand, protects what somebody remembered",
     "Protect by rule, not by enumeration, and do not depend on the state of the index.",
     ["Every gate added after the protected-files list was written was unprotected on the day it was written.",
      "The self-modification guard read git status, which a commit five minutes later made clean."]),
    ("Severity is part of the check",
     "Test that the brief is actually blocked, not merely that the failure is reported.",
     ["The freshness check was registered as major, so it logged and the reviews were bought anyway."]),
    ("Grep for the shape; reading does not find it",
     "<span class=mono>.get(field, 0)</span>, <span class=mono>or 0</span>, <span class=mono>X and Y</span> "
     "where Y is the reference measurement: each turns no answer into the most reassuring one.",
     ["Five fails-open counts were found by grepping modules that had each been read closely the same day."]),
    ("Record the correction; never overwrite the error",
     "Every mistake below is kept with the evidence that caught it, because the next reader needs to know "
     "which kind of reading produced it.",
     ["See the corrections log below."]),
]


CORRECTIONS = [
    ("2026-10-16", "An evaluation rate of 1.0 rendered as 1% on the dashboard.", "Normalised at the read site."),
    ("2026-10-17", "Two named proteins were reported as evidence of a curated-evidence gap between human and "
                   "<i>T. cruzi</i>.", "A 72-protein panel showed no organism-level gap; the claim was corrected."),
    ("2026-10-17", "A brief reported predicted and experimental pockets 24.82 &Aring; apart.",
     "It compared a monomer with an assembly. The operator note inverted the headline and was cleared by hand."),
    ("2026-10-17", "The cost of <span class=mono>confidence_score &ge; 8</span> on a parasite dataset was first "
                   "measured as 47.6% of 23,528 rows.",
     "A per-batch cap had dropped rows. The real figure is 25.4% of 44,248; a truncation counter caught it."),
    ("2026-10-17", "The published country count included a word.", "Fixed at the parser."),
    ("2026-10-17", "The snapshot first said the cycle had failed \"since 02:21\" and attributed a stop to a "
                   "memory kill.",
     "The last completion was 2026-10-16 22:21 and the stop was an operator's. The second session's audit "
     "caught it; the correction is kept in the snapshot."),
    ("2026-10-17", "The architecture page and the systems paper's first draft reported two reviewers "
                   "disagreeing by a mean of 1.70 points.",
     "Those were crashed reviewers read as zeros. An adversarial reviewer of the paper caught it."),
    ("2026-10-17", "A published benchmark was cited as an upper bound, and another as using planted errors.",
     "The bound ran the other way and was withdrawn; the second uses real published errors."),
    ("2026-10-17", "The systems paper said the second session's fix had been adopted.",
     "It was still in progress; reworded."),
    ("2026-10-17", "Two commit hashes were quoted before checking them.",
     "Both belonged to the other session. Hashes are now quoted only from the command's own output."),
    ("2026-10-17", "\"The lock held\" was said of a paper whose numbers had shifted.",
     "The fact lock was never read back, so it could not fail. Wired, with tests through the real build."),
    ("2026-10-17", "A paper stated 98.9%.", "The stored value is 0.9895, which is 98.95%."),
    ("2026-10-18", "Three papers' bibliographies printed string authors one letter at a time.",
     "Found by the first PDF compile; author lists now come from the scholarly record."),
    ("2026-10-18", "Typesetting silently dropped &pi;, &kappa;, &Delta;, the minus sign and accented names.",
     "Fonts changed, and a dropped character now fails the PDF build."),
]


def principles() -> str:
    out = []
    for i, (title, gist, ev) in enumerate(PRINCIPLES, 1):
        lis = "".join(f"<li>{e}</li>" for e in ev)
        out.append(f'<div class="lesson" id="p-{i}"><h3>{i}. {E(title)}</h3><p>{gist}</p>'
                   f'<ul style="margin:6px 0 0;padding-left:18px;font-size:13.5px;color:var(--ink-2)">{lis}</ul></div>')
    return ('<p class="meta" style="max-width:76ch">Distilled by hand from every lesson, defect and correction '
            'below. Each principle names the incidents it rests on; the full records follow.</p>'
            + "".join(out))


def corrections() -> str:
    rows = "".join(f'<tr><td class="mono" style="white-space:nowrap">{d}</td><td>{w}</td><td>{h}</td></tr>'
                   for d, w, h in CORRECTIONS)
    return ('<p class="meta" style="max-width:76ch">Times this system, or the people and agents operating it, '
            'said something that was not true, and what caught it. Most were caught by an adversarial reader '
            'or by a later, stricter build, not by the gate that was supposed to catch them.</p>'
            f'<div class="card tbl"><table><thead><tr><th>Date</th><th>What was wrong</th><th>What caught it, '
            f'and the fix</th></tr></thead><tbody>{rows}</tbody></table></div>')


def mined_lessons() -> list[dict]:
    txt = _read("docs/LESSONS.md")
    head = txt.split("<!-- measured lessons")[0]
    out = []
    for block in re.split(r"^###\s+", head, flags=re.M)[1:]:
        title, _, body = block.partition("\n")
        meta = dict(kv.split("=", 1) for kv in
                    (re.search(r"<!--\s*lesson:(.*?)-->", body) or [None, ""])[1].split() if "=" in kv)
        body = re.sub(r"<!--.*?-->", "", body, flags=re.S).strip()
        out.append({"title": title.strip(), "body": body, "meta": meta})
    return out


def measured_lessons() -> list[dict]:
    txt = _read("docs/LESSONS_MEASURED.md")
    parts = re.split(r"^##\s+", txt, flags=re.M)[1:]
    return [{"title": p.partition("\n")[0].strip(), "body": p.partition("\n")[2].strip()} for p in parts]


def paper_traps() -> list[str]:
    sec = _section_of(_read("docs/PAPERS.md"), "Traps measured in this code")
    return [b.strip() for b in re.split(r"^\*\s+", sec, flags=re.M)[1:]]


def harness_defects() -> list[dict]:
    if not (REPO / "docs/SNAPSHOT-2026-10-17.md").is_file():
        return []
    snap = _read("docs/SNAPSHOT-2026-10-17.md")
    six = _section_of(snap, "6. Known defects")
    parts = re.split(r"^###\s+", six, flags=re.M)[1:]
    return [{"title": p.partition("\n")[0].strip(), "body": p.partition("\n")[2].strip()} for p in parts]


def catalogue() -> str:
    mined, measured, traps, defects = mined_lessons(), measured_lessons(), paper_traps(), harness_defects()

    def item(title, body, meta=""):
        return (f'<details class="lesson" id="l-{_slug(title)}"><summary><b style="color:var(--ink)">'
                f'{_inline(title)}</b>{meta}</summary><div class="md" style="font-size:14px">{_md(body)}</div></details>')

    m1 = "".join(item(l["title"], l["body"],
                      f' <span class="mono" style="font-size:11.5px;color:var(--muted)">&middot; '
                      f'{E(l["meta"].get("topic", ""))} &middot; raised on {E(l["meta"].get("n_briefs", "?"))} briefs, '
                      f'mean score {E(l["meta"].get("mean_score", "?"))}</span>') for l in mined)
    m2 = "".join(item(l["title"], l["body"]) for l in measured)
    m3 = "".join(item(re.sub(r"\*\*(.+?)\*\*.*", r"\1", t.split("\n")[0])[:120], t) for t in traps)
    m4 = "".join(item(d["title"], d["body"]) for d in defects)
    return f"""
<p class="meta" style="max-width:76ch">Every lesson the system has recorded, read from <span class="mono">docs/</span>
on each build: {len(mined)} mined from reviews and verifier failures, {len(measured)} established by measurement,
and {len(traps)} traps found in the manuscript layer{f", plus {len(defects)} harness defects from the 2026-10-17 snapshot" if defects else ""}.
Open any one for the full record.</p>
<h3 style="margin:18px 0 6px">Mined from reviews and verifier failures <span class="mono" style="font-size:12px;color:var(--muted)">docs/LESSONS.md</span></h3>
<p class="meta" style="max-width:76ch">Written by the lesson miner, kept only while they recur, and read by every
worker before it designs an analysis.</p>{m1}
<h3 style="margin:22px 0 6px">Established by measurement <span class="mono" style="font-size:12px;color:var(--muted)">docs/LESSONS_MEASURED.md</span></h3>
<p class="meta" style="max-width:76ch">Each carries the measurement that established it. No loop may delete these.</p>{m2}
<h3 style="margin:22px 0 6px">Traps in the manuscript layer <span class="mono" style="font-size:12px;color:var(--muted)">docs/PAPERS.md</span></h3>{m3}
""" + (f'<h3 style="margin:22px 0 6px">Harness defects at the pause <span class="mono" style="font-size:12px;color:var(--muted)">docs/SNAPSHOT-2026-10-17.md &sect;6</span></h3>{m4}' if defects else "")


# ---------------------------------------------------------------------------------------------- part D

def state(backlog) -> str:
    mx = 2
    try:
        m = re.search(r'BIO_MAX_REVISIONS["\']?\s*,\s*["\']?(\d+)', _read("orchestrator/cycle.py"))
        mx = int(m.group(1)) if m else 2
    except OSError:
        pass
    terminal = sum(1 for t in backlog if t.get("status") == "revise" and (t.get("revisions") or 0) >= mx)
    units = sorted((REPO / "ops").glob("bio-*.timer"))
    timers = [_unit_state(f"{t.stem}.timer") for t in units]
    all_off = bool(timers) and all(s.startswith(("disabled", "not installed")) for s in timers)
    loop_line = ("All loops are <b>disabled</b>, including after a reboot, by the owner's decision of "
                 "2026-10-18. Nothing researches, judges or publishes until the owner resumes them."
                 if all_off else
                 "Loop states at build time: " + "; ".join(f"{E(u.stem)} {E(s)}"
                                                           for u, s in zip(units, timers)) + ".")
    return f"""
{_note(loop_line, "warn")}
<div class="card" style="margin-top:16px"><h3 style="margin-top:0">Open, as of 2026-10-18</h3>
<ul class="meta" style="padding-left:18px;margin:6px 0 0">
<li><b>{terminal} briefs sit at <span class="mono">revise</span> with their revisions used up</b> (counted at
build time). Nothing resets the counter, so they need a decision &mdash; reject, or a third round &mdash; not a
re-dispatch.</li>
<li><b>The second session's fixes</b> to the review merge and scheduler, the gated self-modification, and the
planted-defect meta-benchmark are drafts with confirmed findings from a second verification round. Until the
scheduler fix lands, the sweep cannot start a revision, which is what built the revise pile.</li>
<li><b>On resume, briefs are re-judged under the newest checks.</b> Three will fail the new author-list check
and need a revision; one of them feeds the bioactivity paper, which would drop out until it is revised.</li>
<li><b>Reviewer accuracy is unmeasured.</b> Agreement is measured; whether the reviewers catch planted defects
is what the meta-benchmark is for, and its numbers are not yet reproducible.</li>
<li><b>Review records carry no timestamp or brief hash</b>, so two briefs that were reviewed and now fail a gate
cannot be explained from the record. The second session is adding both.</li>
<li><b>Cost is not measured</b> per accepted brief, though agent time and tokens are journalled.</li>
<li><b>No paper has had an outside reader</b> or been submitted. The PDFs use a generic layout; each target
journal's template is a separate step.</li></ul></div>"""


# ---------------------------------------------------------------------------------------------- page

TOC = [
    ("A", "Setting it up", [("purpose", "Purpose, scope and decisions"), ("timeline", "How it was built"),
                            ("machine", "The machine and the accounts"), ("worker", "The research-worker protocol"), ("standard", "The statistical standard"),
                            ("acceptance", "How a brief is accepted"), ("loops", "Running unattended"),
                            ("tracks", "How it improves itself")]),
    ("B", "Architecture", [("architecture", "The system end to end")]),
    ("C", "What we learned", [("principles", "Principles"), ("corrections", "Corrections log"),
                              ("catalogue", "Every recorded lesson")]),
    ("D", "Where it stands", [("state", "State and open items")]),
]


def render(backlog, briefs, pap, arch_html: str) -> str:
    FAILED.clear()
    toc = "".join(
        f'<div><div class="n">PART {p}</div><h3>{E(name)}</h3><p>'
        + " &middot; ".join(f'<a href="#{a}">{E(t)}</a>' for a, t in items) + "</p></div>"
        for p, name, items in TOC)
    S = lambda anchor, num, title, sub, html_: f"<section>{_h2(anchor, num, title, sub)}{html_}</section>"
    body = f"""
<style>.proto-tiles{{grid-template-columns:repeat(auto-fit,minmax(250px,1fr))}}
.proto-wide{{max-width:none}}.proto-wide table{{display:table;width:100%}}
.proto-wide td:first-child,.proto-wide th:first-child{{white-space:nowrap}}
details.lesson>summary{{list-style-position:outside;margin-left:14px}}
details.lesson[open]>summary{{margin-bottom:6px}}</style>
<div class="bp"><div class="head"><div class="eyebrow">Protocol</div>
<h1>How this system was built, how it runs, and what it has learned</h1>
<p class="q">The full protocol of an autonomous research system for Latin American biotech on public data:
the decisions behind it, how it was set up, the contract its workers follow, the gates a result must pass,
the architecture that implements them, and every lesson it has recorded. Wherever a fact can be read from
the system it is read at build time, so this page describes the system as it is, not as it was meant to be.</p></div>
{_safe("at a glance", at_a_glance, backlog, briefs, pap)}
<div class="layers" style="margin-top:18px">{toc}</div>

<div class="eyebrow" style="margin-top:48px">Part A</div><h2 style="font-size:28px">Setting it up</h2>
{S("purpose", "A1", "Purpose, scope and decisions", "why it exists and what it may not do", _safe("purpose", purpose))}
{S("timeline", "A2", "How it was built", "from the first commit, in phases", _safe("timeline", timeline))}
{S("machine", "A3", "The machine and the accounts", "the constraints everything else answers to", _safe("machine", machine))}
{S("worker", "A4", "The research-worker protocol", "what a worker is handed", _safe("worker protocol", worker_protocol))}
{S("standard", "A5", "The statistical standard", "what rigorous means here", _safe("methods", methods_standard))}
{S("acceptance", "A6", "How a brief is accepted", "the order is the design", _safe("acceptance", acceptance))}
{S("loops", "A7", "Running unattended", "five loops, one box", _safe("loops", loops))}
{S("tracks", "A8", "How it improves itself", "and what it may not change", _safe("tracks", tracks))}

<div class="eyebrow" style="margin-top:56px" id="architecture">Part B</div><h2 style="font-size:28px">Architecture</h2>
{arch_html}

<div class="eyebrow" style="margin-top:56px">Part C</div><h2 style="font-size:28px">What we learned</h2>
{S("principles", "C1", "Principles", "what the lessons have in common", _safe("principles", principles))}
{S("corrections", "C2", "Corrections log", "what we said that was wrong", _safe("corrections", corrections))}
{S("catalogue", "C3", "Every recorded lesson", "read from docs/ on each build", _safe("catalogue", catalogue))}

<div class="eyebrow" style="margin-top:56px">Part D</div><h2 style="font-size:28px">Where it stands</h2>
{S("state", "D1", "State and open items", "dated", _safe("state", state, backlog))}
</div>"""
    return body


def selfcheck(page_html: str) -> list[str]:
    """What is wrong with the rendered page, checked against its own sources. Empty means nothing."""
    problems = list(FAILED)
    ids = re.findall(r'\bid="([^"]+)"', page_html)
    dup = sorted({i for i in ids if ids.count(i) > 1})
    if dup:
        problems.append(f"duplicate anchors: {dup[:8]}")
    for _, _, items in TOC:
        for a, _ in items:
            if f'id="{a}"' not in page_html:
                problems.append(f"table of contents links to #{a}, which the page does not have")
    try:
        for l in mined_lessons() + measured_lessons():
            if f'id="l-{_slug(l["title"])}"' not in page_html:
                problems.append(f"lesson missing from the page: {l['title'][:80]}")
    except Exception as e:                       # noqa: BLE001
        problems.append(f"could not read the lessons to check them: {e}")
    return problems
