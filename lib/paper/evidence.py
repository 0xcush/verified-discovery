"""Reviewer scores and measurement dates for the briefs behind a paper — the two keys the index sorts on.

Both quantities are easy to get subtly wrong in the same way, and the way is the one this repository keeps
meeting: **an absent measurement must not become a zero.** A brief nobody has reviewed is not a brief that
scored nothing, and a paper whose contributing briefs are all unreviewed has no score at all. If either
collapsed to 0.0 it would sort to the bottom of "best scoring" indistinguishably from a brief two
reviewers actually rejected, and the ranking would quietly be a ranking of review coverage.

So every quantity here is three-valued: a number, or `None` with a named reason, and the caller is given
the counts needed to say how much of the paper the number covers.

The scores themselves come from `briefs/<slug>/review.json` and `review2.json`, written by two independent
adversarial reviewers against the five-dimension rubric in docs/METHODS.md §8 (each dimension 0-2, so the
sum is 0-10). They disagree more than one would like — `antiparasitic-frequent-hitters` drew a 0/reject
and an 8/accept on the same brief — which is why `spread` is reported beside the mean and why a mean over
one review carries `spread: None` rather than a 0 that would claim an agreement nobody tested.

The date is `result.json`'s `capsule.run_at`, stamped by the analysis itself. A file mtime is not used:
a copy, a checkout or a rsync resets it, and the question being asked is when the measurement was made.
"""
from __future__ import annotations

import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
BRIEFS = REPO / "briefs"

REVIEW_FILES = ("review.json", "review2.json")
# Five rubric dimensions scored 0-2 each (docs/METHODS.md §8).
SCORE_MIN, SCORE_MAX = 0, 10


def _read(path: Path):
    try:
        return json.loads(path.read_text())
    except Exception:
        return None


def usable_score(review: dict | None) -> tuple[int | None, str | None]:
    """(score, rejection reason) for one review record. THE single definition of a usable score.

    Every consumer of reviewer scores in this repository goes through this function -- the paper ranking,
    `ops/harness_stats.py`, `ops/snapshot.py` and the `harness-gate-agreement` brief -- because four
    separate readers is how one of them ends up checking a flag the other three ignore.

    A reason means the record existed but carried no usable score.

    **An invalid review is not a score of zero.** When a reviewer produces no valid JSON,
    `orchestrator/review.py` writes `{"score": 0, "verdict": "reject", "invalid": true}` -- a placeholder
    that every consumer reads as a measurement. This function did not check `invalid`, so four crashed
    reviews were averaged in as real rejections: they produced every disagreement of four points or more
    in the corpus, including both "9 of 10" cases, and the paper ranking's "reviewers split by 9" flag
    was built on them. The same placeholder, averaged by `dual_review`, rejected two briefs whose only
    real reviewer scored them 8 and 9. Found by an adversarial review of the paper that claimed those
    disagreements as its headline.
    """
    if not isinstance(review, dict):
        return None, None
    if review.get("invalid") is True:
        return None, "review_invalid"
    if "score" not in review:
        return None, "no_score_field"
    s = review["score"]
    # bool is an int in Python, and `True` would read as a score of 1.
    if isinstance(s, bool) or not isinstance(s, (int, float)):
        return None, f"score_not_a_number:{type(s).__name__}"
    if s != int(s):
        return None, f"score_not_an_integer:{s}"
    s = int(s)
    if not SCORE_MIN <= s <= SCORE_MAX:
        return None, f"score_out_of_range:{s}"
    return s, None


def brief_evidence(slug: str, briefs_dir: Path | None = None) -> dict:
    """Reviewer scores and the measurement date for one brief.

    `score` is the mean of the usable reviewer scores, or None when there are none. `spread` is the
    largest disagreement between two reviewers, and is None below two reviews — with one reviewer there
    is no disagreement to measure, and 0 would assert that two reviewers agreed.
    """
    d = (briefs_dir or BRIEFS) / slug
    scores, verdicts, rejected = [], [], []
    for name in REVIEW_FILES:
        r = _read(d / name)
        if r is None:
            continue
        s, why = usable_score(r)
        if why:
            rejected.append(f"{name}: {why}")
        elif s is not None:
            scores.append(s)
            verdicts.append(r.get("verdict"))

    res = _read(d / "result.json") or {}
    run_at = ((res.get("capsule") or {}).get("run_at")) or None

    out = {
        "slug": slug,
        "scores": scores,
        "n_reviews": len(scores),
        "score": (sum(scores) / len(scores)) if scores else None,
        "spread": (max(scores) - min(scores)) if len(scores) >= 2 else None,
        "verdicts": verdicts,
        "rejected_scores": rejected,
        "run_at": run_at,
        "confidence": res.get("confidence"),
        "status": res.get("status"),
    }
    if not scores:
        out["score_absent_reason"] = "reviews_rejected" if rejected else "no_review_on_file"
    if run_at is None:
        out["date_absent_reason"] = "no_capsule_run_at" if res else "no_result_json"
    return out


def paper_evidence(slugs, briefs_dir: Path | None = None) -> dict:
    """The score and the date for a whole paper, with how much of it they cover.

    The score is the unweighted mean over the contributing briefs that have one. `n_unscored` is part of
    the answer, not a footnote: a mean of 8.5 over two of six briefs is a different claim from 8.5 over
    six of six, and the index prints both.

    `evidence_at` is the most recent contributing measurement. When a brief carries no date,
    `evidence_at_is_lower_bound` is True — the newest measurement may be one of the undated ones, so the
    date can only be read as "at least this recent".
    """
    per = {s: brief_evidence(s, briefs_dir) for s in slugs}
    scored = [e for e in per.values() if e["score"] is not None]
    dates = sorted(e["run_at"] for e in per.values() if e["run_at"])
    n_undated = sum(1 for e in per.values() if not e["run_at"])
    out = {
        "briefs": per,
        "n_briefs": len(per),
        "score": (sum(e["score"] for e in scored) / len(scored)) if scored else None,
        "n_scored": len(scored),
        "n_unscored": len(per) - len(scored),
        "score_min": min((e["score"] for e in scored), default=None),
        "score_max": max((e["score"] for e in scored), default=None),
        # The widest single-brief reviewer disagreement anywhere in the paper's evidence. None when no
        # brief was seen by two reviewers -- there is then no disagreement measurement to report.
        "max_reviewer_spread": max((e["spread"] for e in per.values() if e["spread"] is not None),
                                   default=None),
        "evidence_at": dates[-1] if dates else None,
        "evidence_from": dates[0] if dates else None,
        "n_undated": n_undated,
        "evidence_at_is_lower_bound": bool(dates) and n_undated > 0,
    }
    if not scored:
        out["score_absent_reason"] = "no_contributing_brief_has_a_review" if per else "no_contributing_briefs"
    return out
