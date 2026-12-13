#!/usr/bin/env python3
"""Adversarial review of a finished brief. Automated pre-checks (citations, prereg hash, validator) are
computed first and handed to the reviewer model, which writes review.json (or review2.json for the second,
different-family reviewer). `dual_review` runs both and computes agreement.

  review.py SLUG [--model M] [--second]
"""
import argparse, hashlib, json, os, sys
from common import *  # noqa
sys.path.insert(0, str(REPO / "lib"))
from latam.brief import validate_result  # noqa
from latam.openalex import verify_citations  # noqa

RUBRIC = ("data_validity", "effort_control", "statistics", "reproducibility", "calibration")
SECOND_CHAIN = os.environ.get("BIO_REVIEW2_MODELS", "claude-sonnet-5-thinking-high,grok-4.7-xhigh,composer-2.5,auto").split(",")

PROMPT = """You are a skeptical peer reviewer for an autonomous science system (Latin American biodiversity).
Working directory: {repo}. Read AGENTS.md, docs/METHODS.md (the rubric is §8) and docs/CONTRACT.md.
Review briefs/{slug}/: task.md, prereg.json (if present), analysis.py, result.json, brief.md, and every figure in figures/.
You MAY run read-only checks (`.venv/bin/python -c ...` against cached data, or re-run
`.venv/bin/python briefs/{slug}/analysis.py --out briefs/{slug}/_review`) to verify numbers.

Automated pre-checks already done for you (treat as facts):
{prechecks}

Try hard to break the result: effort/sampling bias in GBIF, taxonomic mismatches, wrong filters, dominance of one
dataset, absence-of-records treated as absence, p-hacking or garden-of-forking-paths vs the pre-registration,
numbers in brief.md not in result.json, misleading figures, overclaimed confidence, missing uncertainty, multiple
comparisons without correction, citations that do not support the claim they are attached to.

Write ONLY the file briefs/{slug}/{outfile} (nothing else), valid JSON with exactly these keys:
{{
  "slug": "{slug}",
  "rubric": {{"data_validity": 0-2, "effort_control": 0-2, "statistics": 0-2, "reproducibility": 0-2, "calibration": 0-2}},
  "score": <integer = sum of rubric>,
  "verdict": "accept" | "revise" | "reject",
  "summary": "<2-3 sentences>",
  "strengths": ["..."],
  "issues": [{{"severity": "critical"|"major"|"minor", "text": "...", "fix": "..."}}],
  "claims_checked": [{{"claim": "...", "verified": true|false, "note": "..."}}],
  "prereg_deviations": ["..."],
  "confidence_assessment": {{"worker_confidence": <float>, "reviewer_confidence": <float>, "note": "..."}},
  "reproducible": true|false,
  "reviewer_model": "{model}"
}}
Rules: accept only if score >= 8 and no critical issue; reject if score < 5 or a critical issue invalidates the
headline; otherwise revise. Be concrete: quote the number or line you dispute. Do not edit any other file.
"""


def prechecks(slug):
    d = BRIEFS / slug
    out = {}
    out["validator"] = validate_result(d / "result.json") if (d / "result.json").exists() else ["result.json missing"]
    r = jload(d / "result.json") or {}
    rw = r.get("related_work") or []
    out["citations"] = verify_citations(rw) if rw else {"n": 0, "n_verified": 0, "unverified": [], "verified": []}
    pre = d / "prereg.json"
    if pre.exists():
        h = hashlib.sha256(pre.read_bytes()).hexdigest()
        out["prereg"] = {"present": True, "hash_matches_capsule": (r.get("capsule") or {}).get("prereg_sha256") == h,
                         "content": jload(pre)}
    else:
        out["prereg"] = {"present": False}
    out["datasets_cited"] = len((r.get("data") or {}).get("datasets") or [])
    out["sensitivity_holds"] = [s.get("holds") for s in r.get("sensitivity") or []]
    return out


def jload(p):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return None


def review(slug, model=None, second=False, exclude=()):
    d = BRIEFS / slug
    outfile = "review2.json" if second else "review.json"
    role = "review2" if second else "review"
    pc = prechecks(slug)
    pc_text = json.dumps({k: v for k, v in pc.items() if k != "prereg"} | {"prereg": {k: v for k, v in pc["prereg"].items() if k != "content"}}, indent=1)[:4000]
    (d / outfile).unlink(missing_ok=True)
    # The second reviewer must not be the same model as the first. Two scores from one model are one
    # score written twice, and the inter-reviewer agreement this system measures would be meaningless.
    chain = [m for m in (SECOND_CHAIN if second else MODEL_CHAINS["review"]) if m not in exclude]
    chain_model = model or (chain[0] if chain else None)
    if second and not model:
        MODEL_CHAINS["review2"] = chain or SECOND_CHAIN
    r = run_agent(PROMPT.format(repo=REPO, slug=slug, model="{auto}", prechecks=pc_text, outfile=outfile),
                  role=role, task=slug, model=chain_model, timeout_min=25)
    rv = jload(d / outfile)
    # The score is recomputed from the rubric, never taken from the reviewer. A reviewer that writes
    # `"score": 99` with no rubric at all used to have that number carried straight into
    # `if rv["score"] >= 8` and accepted the brief on it — the rubric branch clamped every item to
    # 0..2 and summed them, and the else branch trusted the model. A self-reported score is not a
    # measurement, and the whole reason the rubric is five fields is so that the number can be derived.
    if rv is not None:
        rub = rv.get("rubric")
        if isinstance(rub, dict) and all(k in rub for k in RUBRIC):
            rub = {k: max(0, min(2, int(rub.get(k) or 0))) for k in RUBRIC}
            rv["rubric"] = rub
            rv["score"] = sum(rub.values())
        else:
            # No usable rubric: the review cannot be scored, so it scores zero and says why. It is not
            # discarded — its issues and prose may still be worth reading in the revision prompt.
            rv["rubric"] = {k: 0 for k in RUBRIC}
            rv["score"] = 0
            rv["unscorable"] = ("the reviewer did not return a rubric with all five fields, so the "
                                "score could not be derived; a self-reported score is not used")
            rv.setdefault("issues", []).append(
                {"severity": "major", "text": rv["unscorable"], "fix": "rerun the review"})
    if rv is None:
        rv = {"slug": slug, "score": 0, "verdict": "reject", "summary": "reviewer produced no valid JSON",
              "issues": [{"severity": "critical", "text": "no review output", "fix": "rerun review"}], "invalid": True,
              "rubric": {k: 0 for k in RUBRIC}}
    rv["reviewer_model"] = r.get("model")
    rv["review_run"] = r["log"]
    rv["citations"] = {k: pc["citations"][k] for k in ("n", "n_verified", "unverified")}
    rv["prereg_present"] = pc["prereg"]["present"]
    rv["validator_errors"] = pc["validator"]
    # enforce verdict rules mechanically
    crit = any(i.get("severity") == "critical" for i in rv.get("issues", []))
    if pc["citations"]["unverified"]:
        rv.setdefault("issues", []).append({"severity": "major", "text": f"{len(pc['citations']['unverified'])} citation(s) could not be verified in OpenAlex: " + "; ".join(f"{u.get('doi')} ({u.get('reason')})" for u in pc["citations"]["unverified"]), "fix": "replace with real DOIs found via search_works()"})
    if pc["validator"]:
        rv.setdefault("issues", []).append({"severity": "critical", "text": "validator errors: " + "; ".join(pc["validator"]), "fix": "fix result.json"}); crit = True
    if rv["score"] >= 8 and not crit:
        rv["verdict"] = "accept"
    elif rv["score"] < 5 or crit:
        rv["verdict"] = "reject" if (rv["score"] < 5 or any("invalidat" in (i.get("text") or "").lower() for i in rv.get("issues", []) if i.get("severity") == "critical")) else "revise"
    else:
        rv["verdict"] = "revise"
    (d / outfile).write_text(json.dumps(rv, indent=2, ensure_ascii=False))
    set_task(slug, **{("review2" if second else "review"): {"score": rv.get("score"), "verdict": rv.get("verdict"), "summary": rv.get("summary"),
                                                             "model": rv["reviewer_model"], "usage": r["usage"], "duration_ms": r["duration_ms"], "rubric": rv.get("rubric")}})
    return rv


def dual_review(slug, n_reviewers=None):
    n = n_reviewers or int(os.environ.get("BIO_REVIEWERS", "2"))
    r1 = review(slug)
    merged = {"score": r1["score"], "verdict": r1["verdict"], "critical": any(i.get("severity") == "critical" for i in r1.get("issues", [])), "scores": [r1["score"]],
              "models": [r1.get("reviewer_model")]}
    if n >= 2:
        first_model = r1.get("reviewer_model")
        r2 = review(slug, second=True, exclude=(first_model,) if first_model else ())
        second_model = r2.get("reviewer_model")
        if not r2.get("invalid"):
            merged["scores"].append(r2["score"])
            merged["models"].append(second_model)
            merged["score"] = round(sum(merged["scores"]) / len(merged["scores"]), 1)
            merged["critical"] = merged["critical"] or any(i.get("severity") == "critical" for i in r2.get("issues", []))
            # Agreement between two runs of the same model is not inter-reviewer agreement. When quota
            # leaves only one usable model, say so rather than reporting a number that means something
            # else. See runs/quota.json for which models were unavailable.
            independent = bool(first_model and second_model and first_model != second_model)
            merged["agreement"] = {"abs_diff": abs(r1["score"] - r2["score"]),
                                   "same_verdict": r1["verdict"] == r2["verdict"],
                                   "independent": independent,
                                   "models": [first_model, second_model]}
            if not independent:
                merged["agreement"]["note"] = ("both reviews came from the same model, so this is "
                                               "self-consistency, not inter-reviewer agreement")
            # Both verdicts decide the critical->reject rule. Only the first was consulted, so a second
            # reviewer that rejected on a critical issue was downgraded to `revise` whenever the first
            # said `revise` — the stricter of two adversarial reviews being overruled by the milder.
            merged["_r2_verdict"] = r2.get("verdict")
            set_task(slug, agreement=merged["agreement"])
        else:
            merged["second_reviewer"] = {"invalid": True, "model": second_model}
    # Acceptance requires the number of reviews it was asked for. A gate that could not run has not
    # passed: with `BIO_REVIEWERS=2` and one reviewer failing to produce valid JSON, the merged score
    # was one model's score alone and the brief could be accepted on it. The brief is not rejected for
    # that — it waits, and the next sweep retries when quota has recovered.
    merged["n_valid_reviews"] = len(merged["scores"])
    merged["n_reviewers_asked"] = n
    enough = merged["n_valid_reviews"] >= n
    verdicts = [v for v in (r1.get("verdict"), merged.get("_r2_verdict")) if v]
    if merged["score"] >= 8 and not merged["critical"] and enough:
        merged["verdict"] = "accept"
    elif merged["score"] < 5:
        merged["verdict"] = "reject"
    elif merged["critical"] and "reject" in verdicts:
        merged["verdict"] = "reject"
    else:
        merged["verdict"] = "revise"
        if merged["score"] >= 8 and not merged["critical"] and not enough:
            merged["withheld"] = (f"{merged['n_valid_reviews']} of {n} reviewers produced a valid "
                                  f"review; acceptance needs both, so this waits for a retry rather "
                                  f"than being accepted on one model's score")
    merged.pop("_r2_verdict", None)
    set_task(slug, review_merged=merged)
    return merged


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("slug"); ap.add_argument("--model"); ap.add_argument("--second", action="store_true")
    ap.add_argument("--dual", action="store_true")
    a = ap.parse_args()
    out = dual_review(a.slug) if a.dual else review(a.slug, a.model, a.second)
    print(json.dumps(out, indent=2)[:2500])
