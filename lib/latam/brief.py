"""result.json contract + validator. Workers call `validate_result(path)` before finishing."""
import json, math
from pathlib import Path

REQUIRED = ["slug", "question", "status", "key_findings", "data", "sensitivity", "limitations",
            "confidence", "figures", "countries"]
STATUSES = {"completed", "inconclusive", "failed"}


def validate_result(path):
    p = Path(path)
    errs = []
    try:
        r = json.loads(p.read_text())
    except Exception as e:
        return [f"result.json unreadable: {e}"]
    for k in REQUIRED:
        if k not in r:
            errs.append(f"missing key: {k}")
    if errs:
        return errs
    if r["status"] not in STATUSES:
        errs.append(f"status must be one of {sorted(STATUSES)}")
    if not isinstance(r["key_findings"], list) or (r["status"] == "completed" and len(r["key_findings"]) < 1):
        errs.append("key_findings must be a non-empty list for completed briefs")
    for i, kf in enumerate(r["key_findings"]):
        for k in ("claim", "value", "n"):
            if k not in kf:
                errs.append(f"key_findings[{i}] missing {k}")
        v, n = kf.get("value"), kf.get("n")
        # The type is part of the contract, because the verifier's numeric checks skip a value they
        # cannot read: a value written as "4.89" passed ci_coherence with a reversed interval,
        # fake_precision, and value_ranges. Quoting a number took a finding out of three critical
        # gates. A categorical result belongs in `claim` with a count as the value, not as the value.
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            errs.append(f"key_findings[{i}].value must be a number, not {type(v).__name__} ({v!r}); "
                        f"put a categorical result in `claim` and make the value its count or share")
        elif isinstance(v, float) and (math.isnan(v) or math.isinf(v)):
            errs.append(f"key_findings[{i}].value is not finite")
        # n is what every precision check is measured against. 0 is allowed and is sometimes the
        # honest answer; absent, fractional or a string is not.
        if isinstance(n, bool) or not isinstance(n, int) or n < 0:
            errs.append(f"key_findings[{i}].n must be a non-negative integer, not {n!r} — it is the "
                        f"sample size the interval's width is judged against")
    d = r["data"]
    if not isinstance(d.get("sources"), list) or not d["sources"]:
        errs.append("data.sources must list at least one source with name/query/n_records/retrieved_at")
    for i, s in enumerate(d.get("sources", [])):
        for k in ("name", "query", "n_records", "retrieved_at"):
            if k not in s:
                errs.append(f"data.sources[{i}] missing {k}")
    if r["status"] == "completed" and len(r["sensitivity"]) < 1:
        errs.append("at least one sensitivity analysis is required for a completed brief")
    if len(r["limitations"]) < 2:
        errs.append("list at least two limitations (sampling bias in GBIF is almost always one)")
    c = r["confidence"]
    if isinstance(c, bool) or not (isinstance(c, (int, float)) and 0 <= c <= 1):
        errs.append("confidence must be a number in [0,1]")
    for i, f in enumerate(r["figures"]):
        if "file" not in f or "caption" not in f:
            errs.append(f"figures[{i}] needs file and caption")
        elif not (p.parent / f["file"]).exists():
            errs.append(f"figure file missing: {f['file']}")
    if not isinstance(r["countries"], list) or not r["countries"]:
        errs.append("countries must be a non-empty list of ISO2 codes touched by the analysis")
    elif not all(isinstance(x, str) and x.strip() for x in r["countries"]):
        errs.append("countries must be non-empty strings (ISO2 codes, or 'all LATAM'), "
                    f"got {[type(x).__name__ for x in r['countries']][:6]}")
    else:
        # Each value must be a code something can be done with. One brief published `['all']`, which
        # the dashboard then counted as a 27th country alongside the 26 real ISO2 codes — a count of
        # countries that was not a count of countries. `'all LATAM'` is the sentinel for a brief whose
        # scope is not country-specific; `'all'` is not, and neither is a country's name.
        try:
            import sys as _sys
            from pathlib import Path as _P
            _sys.path.insert(0, str(_P(__file__).resolve().parents[1]))
            from bio.regions import ISO2 as _ISO2, NAME_TO_ISO2 as _NAMES
        except Exception:
            _ISO2, _NAMES = [], {}
        if _ISO2:
            allowed = set(_ISO2) | {"all LATAM"}
            bad = [x for x in r["countries"] if x not in allowed]
            if bad:
                hint = {b: _NAMES[b] for b in bad if b in _NAMES}
                errs.append(
                    f"countries holds {bad[:6]}, which are not ISO2 codes of the region nor the "
                    f"sentinel 'all LATAM'. Use the two-letter codes of the countries the analysis "
                    f"actually touched, or exactly 'all LATAM' when the scope is not country-specific"
                    + (f" (did you mean {hint}?)" if hint else ""))
    # ---- v2 robustness fields (required for completed briefs written after 2026-10-16T17:00Z) ----
    v2 = (p.parent / "prereg.json").exists() or "capsule" in r or "related_work" in r
    if v2:
        rw = r.get("related_work") or []
        if r["status"] == "completed" and len(rw) < 3:
            errs.append("related_work must list >=3 peer-reviewed works with DOIs (verified against OpenAlex)")
        for i, w in enumerate(rw):
            if not w.get("doi") or not w.get("title"):
                errs.append(f"related_work[{i}] needs doi and title")
        if not isinstance(r.get("capsule"), dict) or not r["capsule"].get("run_at"):
            errs.append("capsule missing: set result['capsule'] = capsule(prereg_path=...)")
        if (p.parent / "prereg.json").exists():
            try:
                pr = json.loads((p.parent / "prereg.json").read_text())
                for k in ("hypothesis", "primary_metric", "null_model", "decision_rule", "planned_sensitivity", "data_plan"):
                    if k not in pr:
                        errs.append(f"prereg.json missing {k}")
            except Exception as e:
                errs.append(f"prereg.json unreadable: {e}")
        elif r["status"] == "completed":
            # Exploratory track: landscape measurement and hypothesis generation, allowed WITHOUT a
            # pre-registration provided it is labelled as such everywhere it is shown. A brief may never
            # backfill a prereg.json after the analysis; declaring exploratory is the honest alternative.
            if r.get("exploratory") is True and r.get("preregistered") is False:
                if not any("exploratory" in str(l).lower() for l in r.get("limitations", [])):
                    errs.append("an exploratory brief must state in limitations that it is exploratory and not pre-registered")
            else:
                errs.append("prereg.json missing: pre-register before analysing, or set exploratory=true and preregistered=false")
        ds = d.get("datasets") or []
        if r["status"] == "completed" and not ds:
            errs.append("data.datasets must list every database used (name, version/release, url)")
        for i, sv in enumerate(r["sensitivity"]):
            if "holds" not in sv:
                errs.append(f"sensitivity[{i}] needs holds: true|false")
    return errs


if __name__ == "__main__":
    import sys
    e = validate_result(sys.argv[1])
    print("\n".join(e) if e else "OK")
    sys.exit(1 if e else 0)
