#!/usr/bin/env python
"""Tests for lib/biotech/screening.py — PubChem screening denominators for promiscuity claims.

Run: .venv/bin/python tests/test_screening.py   (pytest-compatible too).

Every number here was measured live against PubChem on 2026-10-17 and is replayed from the
`bio.http.Cached` on-disk cache, so the suite runs offline after the first pull. The compounds are
real and chosen as opposite extremes: curcumin (CID 969516), the canonical frequent hitter, and
atenolol (CID 2249), the textbook cardioselective beta-1 blocker.

There is one test per trap documented in the module docstring, because those are the assertions that
protect a future brief:

  1. the droppable `aids_type` parameter NAME (978 actives becomes 5213 on a one-letter typo)
  2. "never screened" (CID 5485076) vs "no such compound" (CID 999999999) vs a hit rate of zero
  3. rows clustered by AID, and the row-level estimand differing from the assay-level one
  4. four identifier namespaces in one Target Accession column
  5. the 62% of assays that declare no target at all
  6. counter-screen / cytotoxicity / reporter assays inside a "target panel"
  7. PubChem's active and inactive AID lists double-counting the 46 assays in both
  8. Unspecified/Inconclusive outcomes excluded from every denominator
  9. PAINS filters not catching the frequent hitter they are reached for
 10. a CID being a bare integer, so a wrong-namespace id answers about the wrong molecule
 11. the caller's own record cap, which must never be reportable as "never screened" and must never
     become a measurement: a SHORT cap returns a prefix of the archive's own ordering, and curcumin's
     first 40 rows are 0/40 active against 978/2103 for the full record, so every hit rate, ranking
     and difference over a truncated pull is refused rather than published
 12. the per-client memo, keyed on client IDENTITY (two clients that compare equal must not share an
     entry), which retains neither the client nor its rows
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.pubchem import PubChem
from biotech import screening, stats
from biotech.screening import (ATENOLOL_CID, COUNTERSCREEN_PATTERN, CURCUMIN_CID,
                               NEVER_SCREENED_CID, STATUS_NOT_SCREENED, STATUS_SCREENED,
                               STATUS_UNKNOWN_CID, UNKNOWN_CID, assay_counts, assay_table,
                               classify_accession, compare_hit_rates, hit_rate,
                               is_counterscreen_like, screening_effort, selectivity,
                               tested_targets, validate_ground_truth)

# ---- ground truth, all verified live against PubChem PUG-REST --------------------------------------
QUERCETIN_CID = 5280343          # PAINS-flagged (catechol_A), 1033 Active rows
CURCUMIN_K, CURCUMIN_N = 978, 2103          # active / outcome-determinate assays
ATENOLOL_K, ATENOLOL_N = 38, 1641
CURCUMIN_ROWS, CURCUMIN_AIDS = 6114, 5213
ATENOLOL_ROWS, ATENOLOL_AIDS = 3358, 2691
CURCUMIN_MIXED = 46             # AIDs holding both an Active and an Inactive row
CURCUMIN_NO_TARGET = 3231       # AIDs with neither accession nor GeneID
CURCUMIN_ACCESSIONS = 916       # distinct Target Accession strings, four namespaces
CURCUMIN_TARGET_KEYS = 1024
CURCUMIN_ACTIVE_AIDS = 978      # aids_type=active
CURCUMIN_INACTIVE_AIDS = 1171   # aids_type=inactive; overlaps the above by CURCUMIN_MIXED
CURCUMIN_ALL_AIDS = 5213
SHORT_CAP = 40                  # the cap that used to publish curcumin at 0/40 = 0.0 (trap 11)

_PC = PubChem()
_checks = []


def check(name):
    def deco(fn):
        _checks.append((name, fn))
        return fn
    return deco


# ---------------------------------------------------------------- the headline
@check("ground truth: curcumin 978/2103 hits, atenolol 38/1641, Wilson intervals disjoint")
def test_ground_truth():
    cur = hit_rate(CURCUMIN_CID, client=_PC, n_boot=0)
    ate = hit_rate(ATENOLOL_CID, client=_PC, n_boot=0)
    assert (cur["k"], cur["n"]) == (CURCUMIN_K, CURCUMIN_N), (cur["k"], cur["n"])
    assert (ate["k"], ate["n"]) == (ATENOLOL_K, ATENOLOL_N), (ate["k"], ate["n"])
    assert abs(cur["hit_rate"] - 0.46505) < 1e-4, cur["hit_rate"]
    assert abs(ate["hit_rate"] - 0.023157) < 1e-5, ate["hit_rate"]
    # The direction a promiscuity claim predicts, and by a margin no interval can close.
    assert cur["wilson"]["ci"][0] > ate["wilson"]["ci"][1], (cur["wilson"], ate["wilson"])
    assert cur["hit_rate"] / ate["hit_rate"] > 15, cur["hit_rate"] / ate["hit_rate"]


@check("compare_hit_rates gives +44.19 pp with a seeded bootstrap interval that excludes zero")
def test_compare():
    c = compare_hit_rates(CURCUMIN_CID, ATENOLOL_CID, client=_PC, n_boot=2000, seed=7)
    assert c["comparable"] is True, c
    assert abs(c["difference"] - 0.44189) < 1e-4, c["difference"]
    lo, hi = c["ci"]
    assert lo < c["difference"] < hi, c
    assert abs(lo - 0.4192) < 0.004 and abs(hi - 0.4636) < 0.004, c["ci"]
    assert c["excludes_zero"] is True and c["fold"] > 15, c
    # Determinism: the same seed must give the same interval, or replication diffs.
    again = compare_hit_rates(CURCUMIN_CID, ATENOLOL_CID, client=_PC, n_boot=2000, seed=7)
    assert again["ci"] == c["ci"], (c["ci"], again["ci"])


@check("validate_ground_truth() reproduces the headline and prints both denominators")
def test_validate_runs():
    c = validate_ground_truth(client=_PC, n_boot=500, verbose=True)
    assert c["comparable"] and c["difference"] > 0.4, c


# ---------------------------------------------------------------- trap 1: droppable parameter NAME
@check("trap 1: a misspelt aids_type is silently ignored and returns 5213 AIDs instead of 978")
def test_droppable_aids_type():
    def n_aids(**params):
        body = _PC.c.get(f"compound/cid/{CURCUMIN_CID}/aids/JSON", **params)
        info = ((body or {}).get("InformationList") or {}).get("Information") or []
        return len(info[0].get("AID") or []) if info else 0
    assert n_aids(aids_type="active") == CURCUMIN_ACTIVE_AIDS, n_aids(aids_type="active")
    # One letter short. HTTP 200, a plausible number, and 5.3x the truth.
    assert n_aids(aids_typ="active") == CURCUMIN_ALL_AIDS, n_aids(aids_typ="active")
    assert n_aids(aids_typ="active") != n_aids(aids_type="active")
    # assay_counts sends only literals, and its numbers match the independent row table.
    counts = assay_counts(CURCUMIN_CID, client=_PC)
    assert counts["n_active"] == CURCUMIN_ACTIVE_AIDS, counts
    assert counts["n_all"] == CURCUMIN_ALL_AIDS, counts


@check("trap 1 defence: assay_counts raises when the aids_type filter did not hold")
def test_assay_counts_postcondition():
    class Inflated:
        """A client whose active list came back unfiltered — exactly what a dropped filter looks like."""
        def __init__(self, inner):
            self._inner = inner
            self.c = self
        def get(self, path, **params):
            if params.get("aids_type") == "active":
                return self._inner.c.get(path, aids_type="all")
            return self._inner.c.get(path, **params)
        def __getattr__(self, k):
            return getattr(self._inner, k)
    try:
        assay_counts(ATENOLOL_CID, client=Inflated(_PC))
    except RuntimeError as e:
        assert "did not hold" in str(e), str(e)
    else:
        raise AssertionError("assay_counts accepted an active count equal to the unfiltered total")


# ---------------------------------------------------------------- trap 2: 0/0 is unknown, not zero
@check("trap 2: a real compound never screened -> status not_screened and hit_rate None, not 0.0")
def test_never_screened():
    t = assay_table(NEVER_SCREENED_CID, client=_PC)
    assert t["status"] == STATUS_NOT_SCREENED, t["status"]
    assert t["rows"] == [] and "never in a screened library" in t["reason"]
    hr = hit_rate(NEVER_SCREENED_CID, client=_PC)
    assert hr["hit_rate"] is None, hr["hit_rate"]          # the assertion that stops the inversion
    assert hr["k"] == 0 and hr["n"] == 0 and hr["wilson"] is None
    assert hr["denominator_known"] is False, hr
    assert "UNKNOWN" in hr["interpretation"] and "not a hit rate of 0" in hr["interpretation"]


@check("trap 2: a CID that does not exist is distinguished from one that was never screened")
def test_unknown_cid():
    bad = assay_table(UNKNOWN_CID, client=_PC)
    real = assay_table(NEVER_SCREENED_CID, client=_PC)
    # Both 404 on assaysummary; only a second endpoint separates them, and it must.
    assert bad["status"] == STATUS_UNKNOWN_CID, bad["status"]
    assert real["status"] == STATUS_NOT_SCREENED, real["status"]
    assert bad["status"] != real["status"]
    assert "no compound record" in bad["reason"], bad["reason"]
    assert hit_rate(UNKNOWN_CID, client=_PC)["denominator_known"] is False


@check("trap 2: a compound with no denominator is excluded from a panel, not scored zero")
def test_panel_excludes_unknown_denominator():
    panel = selectivity([CURCUMIN_CID, QUERCETIN_CID, ATENOLOL_CID, NEVER_SCREENED_CID],
                        client=_PC, n_boot=200)
    assert panel["n_compounds"] == 4 and panel["n_with_denominator"] == 3, panel["n_with_denominator"]
    assert [e["cid"] for e in panel["excluded"]] == [NEVER_SCREENED_CID], panel["excluded"]
    assert panel["most_promiscuous"] == CURCUMIN_CID, panel["most_promiscuous"]
    assert panel["most_selective"] == ATENOLOL_CID, panel["most_selective"]
    # every molecule carries its own denominator rather than a shared assumed one
    ns = {c["cid"]: c["n"] for c in panel["compounds"]}
    assert len({ns[CURCUMIN_CID], ns[QUERCETIN_CID], ns[ATENOLOL_CID]}) == 3, ns
    assert ns[NEVER_SCREENED_CID] == 0
    assert panel["effort_correlation"]["n"] == 3, panel["effort_correlation"]
    c = compare_hit_rates(CURCUMIN_CID, NEVER_SCREENED_CID, client=_PC, n_boot=50)
    assert c["comparable"] is False and c["difference"] is None, c


# ---------------------------------------------------------------- trap 3: clustering by assay
@check("trap 3: rows cluster by AID (6114 rows / 5213 assays, up to 22 rows for one AID)")
def test_clustering():
    eff = screening_effort(CURCUMIN_CID, client=_PC)
    assert eff["n_rows"] == CURCUMIN_ROWS and eff["n_assays"] == CURCUMIN_AIDS, eff
    assert eff["n_rows"] > eff["n_assays"], eff
    assert eff["n_rows_per_assay_max"] == 22, eff["n_rows_per_assay_max"]
    assert eff["n_rows_per_target_max"] == 170, eff["n_rows_per_target_max"]
    assert eff["cluster_field"] == "aid", eff["cluster_field"]
    # the same clustering on the selective compound, so neither reference constant is unasserted
    ate = screening_effort(ATENOLOL_CID, client=_PC)
    assert (ate["n_rows"], ate["n_assays"]) == (ATENOLOL_ROWS, ATENOLOL_AIDS), ate
    assert ate["n_rows_per_assay_max"] == 40, ate["n_rows_per_assay_max"]
    hr = hit_rate(CURCUMIN_CID, client=_PC, n_boot=300, with_rows=True)
    rb = hr["rows_bootstrap"]
    assert rb["cluster_field"] == "aid" and rb["n_clusters"] == CURCUMIN_N, rb
    assert rb["n"] > rb["n_clusters"], rb          # more rows than clusters: the cluster matters
    assert rb["ci"][0] < rb["estimate"] < rb["ci"][1], rb
    # the row-level estimand is NOT the assay-level hit rate, and must not be passed off as it
    assert abs(rb["estimate"] - hr["hit_rate"]) > 0.02, (rb["estimate"], hr["hit_rate"])
    # the cluster a caller must pass to stats.bootstrap_ci comes back pre-aligned
    assert len(hr["cluster"]) == len(hr["rows"]) == rb["n"], (len(hr["cluster"]), rb["n"])
    assert hr["cluster"] == [r["aid"] for r in hr["rows"]]


# ---------------------------------------------------------------- trap 4: four namespaces, one column
@check("trap 4: Target Accession mixes UniProt, RefSeq, GenBank and PDB chain ids")
def test_accession_namespaces():
    assert classify_accession("1DE9_A") == "pdb_chain"       # not a protein accession at all
    assert classify_accession("NP_003983") == "refseq_protein"
    assert classify_accession("P49761") == "uniprot"
    assert classify_accession("A0A0C5K5S3") == "uniprot"
    assert classify_accession("AAI32976") == "genbank"
    assert classify_accession("578162") == "other"
    assert classify_accession(None) is None and classify_accession("") is None
    eff = screening_effort(CURCUMIN_CID, client=_PC)
    assert eff["n_distinct_accessions"] == CURCUMIN_ACCESSIONS, eff["n_distinct_accessions"]
    ns = eff["n_by_namespace"]
    assert sum(ns.values()) == CURCUMIN_ACCESSIONS, ns
    assert ns["pdb_chain"] == 21 and ns["uniprot"] == 338 and ns["refseq_protein"] == 327, ns
    # so the accession count cannot be reported as a protein count
    assert len([k for k in ns if ns[k] > 0]) >= 4, ns
    assert "upper bound" in tested_targets(CURCUMIN_CID, client=_PC)["upper_bound_note"]


@check("trap 4: targets key on Target GeneID when present, so fewer keys than accession strings")
def test_target_keys():
    tt = tested_targets(CURCUMIN_CID, client=_PC)
    assert tt["n_targets"] == CURCUMIN_TARGET_KEYS, tt["n_targets"]
    assert tt["n_geneid_keys"] > 0 and tt["n_accession_only_keys"] > 0, tt
    assert tt["n_geneid_keys"] + tt["n_accession_only_keys"] == tt["n_targets"]
    one = [t for t in tt["targets"] if t["key_type"] == "gene_id" and len(t["accessions"]) > 1]
    # a GeneID carrying several accession strings is the double-count this keying removes
    assert one, "expected at least one GeneID with more than one accession string"
    assert all(t["n_assays"] >= 1 and t["aids"] for t in tt["targets"][:50])


# ---------------------------------------------------------------- trap 5: assays with no target
@check("trap 5: 3231 of curcumin's 5213 assays declare no target, so the target denominator is partial")
def test_assays_without_target():
    eff = screening_effort(CURCUMIN_CID, client=_PC)
    assert eff["n_assays_without_target"] == CURCUMIN_NO_TARGET, eff["n_assays_without_target"]
    assert abs(eff["frac_assays_without_target"] - 0.6198) < 1e-3, eff["frac_assays_without_target"]
    by_target = hit_rate(CURCUMIN_CID, unit="target", client=_PC, n_boot=0)
    by_assay = hit_rate(CURCUMIN_CID, unit="assay", client=_PC, n_boot=0)
    assert (by_target["k"], by_target["n"]) == (320, 766), (by_target["k"], by_target["n"])
    assert by_target["n"] < by_assay["n"], (by_target["n"], by_assay["n"])
    assert by_target["n_assays_without_target"] == CURCUMIN_NO_TARGET
    # the selectivity ordering survives the change of unit
    ate = hit_rate(ATENOLOL_CID, unit="target", client=_PC, n_boot=0)
    assert (ate["k"], ate["n"]) == (10, 697), (ate["k"], ate["n"])
    assert by_target["hit_rate"] > 10 * ate["hit_rate"], (by_target["hit_rate"], ate["hit_rate"])


# ---------------------------------------------------------------- trap 6: counter-screens
@check("trap 6: counter-screen/cytotoxicity/reporter assays are counted and can be excluded")
def test_counterscreens():
    assert is_counterscreen_like("qHTS counterscreen for luciferase inhibitors")
    assert is_counterscreen_like("NCI human tumor cell line growth inhibition assay")
    assert is_counterscreen_like("Cytotoxicity against HepG2 cells")
    assert not is_counterscreen_like("Inhibition of human carbonic anhydrase II")
    assert not is_counterscreen_like(None)
    assert COUNTERSCREEN_PATTERN.search("Cell viability measured by ATP")
    eff = screening_effort(CURCUMIN_CID, client=_PC)
    assert eff["n_assays_counterscreen_like"] == 1796, eff["n_assays_counterscreen_like"]
    base = hit_rate(CURCUMIN_CID, client=_PC, n_boot=0)
    excl = hit_rate(CURCUMIN_CID, client=_PC, n_boot=0, exclude_counterscreens=True)
    assert excl["n"] == 1436 and excl["k"] == 615, (excl["k"], excl["n"])
    assert excl["n_excluded_counterscreens"] == 1796, excl["n_excluded_counterscreens"]
    assert excl["n"] < base["n"], (excl["n"], base["n"])
    ate = hit_rate(ATENOLOL_CID, client=_PC, n_boot=0, exclude_counterscreens=True)
    # the 20-fold contrast is not made by counter-screens: it survives dropping them
    assert excl["hit_rate"] / ate["hit_rate"] > 10, (excl["hit_rate"], ate["hit_rate"])


# ---------------------------------------------------------------- trap 7: double-counted assays
@check("trap 7: PubChem's active and inactive AID lists overlap on the 46 assays with both outcomes")
def test_overlap_double_count():
    counts = assay_counts(CURCUMIN_CID, client=_PC)
    assert counts["n_active"] == CURCUMIN_ACTIVE_AIDS, counts
    assert counts["n_inactive"] == CURCUMIN_INACTIVE_AIDS, counts
    assert counts["n_determinate_from_rows"] == CURCUMIN_N, counts
    # naive sum over-counts; the row table resolves the overlap explicitly
    assert counts["n_active"] + counts["n_inactive"] == CURCUMIN_N + CURCUMIN_MIXED, counts
    assert counts["n_overlap_implied"] == CURCUMIN_MIXED, counts["n_overlap_implied"]
    eff = screening_effort(CURCUMIN_CID, client=_PC)
    assert eff["n_assays_mixed"] == CURCUMIN_MIXED, eff["n_assays_mixed"]
    # an assay with both outcomes counts as a hit, and hit_rate says how many those were
    assert hit_rate(CURCUMIN_CID, client=_PC, n_boot=0)["n_mixed_units"] == CURCUMIN_MIXED


# ---------------------------------------------------------------- trap 8: indeterminate outcomes
@check("trap 8: Unspecified and Inconclusive rows are excluded from every denominator, and counted")
def test_indeterminate_excluded():
    eff = screening_effort(CURCUMIN_CID, client=_PC)
    assert eff["outcomes"]["unspecified"] == 2897, eff["outcomes"]
    assert eff["outcomes"]["inconclusive"] == 629, eff["outcomes"]
    assert eff["n_assays_determinate"] + eff["n_assays_indeterminate"] == eff["n_assays"], eff
    assert eff["n_assays_indeterminate"] == 3110, eff["n_assays_indeterminate"]
    # 3110 of 5213 assays carry no direction: the denominator is 2103, not 5213
    assert eff["n_assays_determinate"] == CURCUMIN_N
    hr = hit_rate(CURCUMIN_CID, client=_PC, n_boot=0)
    assert hr["n"] == CURCUMIN_N and hr["n_indeterminate"] == 3110, hr
    assert hr["n_units_total"] == CURCUMIN_AIDS, hr["n_units_total"]
    assert eff["denominator_known"] is True and eff["status"] == STATUS_SCREENED


# ---------------------------------------------------------------- trap 9: PAINS misses the hitter
@check("trap 9: PAINS flags quercetin but NOT curcumin, whose measured hit rate is 46.5%")
def test_pains_alongside_hit_rate():
    panel = selectivity([CURCUMIN_CID, QUERCETIN_CID, ATENOLOL_CID], client=_PC, n_boot=100,
                        pains=True)
    if panel["pains_error"]:
        raise AssertionError(panel["pains_error"])     # RDKit present in this venv; do not skip
    by = {c["cid"]: c for c in panel["compounds"]}
    assert by[CURCUMIN_CID]["n_pains_alerts"] == 0, by[CURCUMIN_CID]["n_pains_alerts"]
    assert by[CURCUMIN_CID]["hit_rate"] > 0.4, by[CURCUMIN_CID]["hit_rate"]
    assert by[QUERCETIN_CID]["n_pains_alerts"] >= 1, by[QUERCETIN_CID]["n_pains_alerts"]
    assert any("catechol" in a for a in by[QUERCETIN_CID]["pains_alerts"]), by[QUERCETIN_CID]
    assert by[ATENOLOL_CID]["n_pains_alerts"] == 0 and by[ATENOLOL_CID]["hit_rate"] < 0.05
    # so a PAINS alert and a measured hit rate are different evidence, and both are returned
    assert by[CURCUMIN_CID]["smiles"], by[CURCUMIN_CID].get("smiles")


# ---------------------------------------------------------------- effort is the confounder
@check("screening effort is reported beside the hit rate, with a correlation across the panel")
def test_effort_reported():
    panel = selectivity([CURCUMIN_CID, QUERCETIN_CID, ATENOLOL_CID], client=_PC, n_boot=100)
    for c in panel["compounds"]:
        for field in ("n_assays", "n_assays_determinate", "n_distinct_target_keys",
                      "n_assays_without_target", "n_assays_counterscreen_like"):
            assert isinstance(c[field], int), (c["cid"], field, c[field])
        assert c["n_assays_determinate"] == c["n"], c
    corr = panel["effort_correlation"]
    assert corr is not None and -1.0 <= corr["rho"] <= 1.0, corr
    assert corr["x"].startswith("log10") and corr["n"] == 3, corr
    # a two-compound panel cannot support a correlation and must not invent one
    assert selectivity([CURCUMIN_CID, ATENOLOL_CID], client=_PC,
                       n_boot=50)["effort_correlation"] is None


@check("hit_rate rejects an unknown unit rather than guessing")
def test_bad_unit():
    try:
        hit_rate(CURCUMIN_CID, unit="molecule", client=_PC, n_boot=0)
    except ValueError as e:
        assert "unit must be" in str(e), str(e)
    else:
        raise AssertionError("an unrecognised unit was accepted")


# ---------------------------------------------------------------- caching / provenance
@check("a second identical request is served from the on-disk cache (cache_hits rises)")
def test_cache_hits():
    before = _PC.c.cache_hits
    assay_table(ATENOLOL_CID, client=_PC, use_memo=False)
    assert _PC.c.cache_hits > before, (before, _PC.c.cache_hits)


@check("provenance() delegates to Cached and reports real PubChem URLs")
def test_provenance():
    p = screening.provenance(client=_PC)
    assert p["base"] == "https://pubchem.ncbi.nlm.nih.gov/rest/pug", p
    assert p["n_urls"] > 0 and p["sample_urls"] and p["last_retrieved"], p


# ------------------------------------------- trap 11: the caller's own limit is not a biological fact
@check("trap 11: max_records=0 raises instead of reporting curcumin as never screened")
def test_zero_max_records_is_not_a_negative():
    # Before the fix this returned status not_screened with the "never in a screened library" reason
    # for a compound with 6114 deposited rows: a biological negative manufactured by the caller.
    for mr in (0, -1):
        try:
            assay_table(CURCUMIN_CID, client=_PC, max_records=mr, use_memo=False)
        except ValueError as e:
            assert "max_records must be >= 1" in str(e), str(e)
            assert "never a fact about the compound" in str(e), str(e)
        else:
            raise AssertionError(f"max_records={mr} was accepted and could report a false negative")
    for fn in (hit_rate, screening_effort, tested_targets):
        try:
            fn(CURCUMIN_CID, client=_PC, max_records=0)
        except ValueError as e:
            assert "max_records" in str(e), str(e)
        else:
            raise AssertionError(f"{fn.__name__} accepted max_records=0")


@check("trap 11: a SHORT truncated pull is `truncated` too, and an empty truncated pull is "
       "`truncated`, never `not_screened`")
def test_truncated_pull_says_so():
    # REPLACED ASSERTION (round 2), stated explicitly because rule 4 forbids weakening one: this
    # check used to assert `short["status"] == STATUS_SCREENED`, which encoded the residual defect —
    # a short pull presented as a screening record is what let hit_rate publish 0/40 for curcumin.
    # The replacement is strictly more specific: a named status, the flag, the row count AND the
    # reason text, where the old one pinned only the status and the flag.
    short = assay_table(ATENOLOL_CID, client=_PC, max_records=1, use_memo=False)
    assert short["status"] == screening.STATUS_TRUNCATED, short["status"]
    assert short["status"] != STATUS_SCREENED, short["status"]
    assert short["n_rows"] == 1 and short["truncated"] is True, short
    assert "PREFIX" in short["reason"] and "max_records=1" in short["reason"], short["reason"]

    class TruncatedEmpty:
        """A client that reports truncation on an empty pull — its own cap, not PubChem's answer."""
        def __init__(self):
            self.truncated = True
            self.unmapped_cids = []
        def assay_summary(self, cid, max_records=50_000):
            return []
        def compound_properties(self, cids=None, props=None):
            raise AssertionError("a truncated pull must not be adjudicated as never-screened")

    t = assay_table(CURCUMIN_CID, client=TruncatedEmpty(), use_memo=False)
    assert t["status"] == screening.STATUS_TRUNCATED, t["status"]
    assert t["status"] != STATUS_NOT_SCREENED and t["truncated"] is True, t
    assert "truncated" in t["reason"] and "NOT evidence" in t["reason"], t["reason"]
    hr = hit_rate(CURCUMIN_CID, client=TruncatedEmpty(), n_boot=0)
    assert hr["hit_rate"] is None and hr["denominator_known"] is False, hr
    assert hr["status"] == screening.STATUS_TRUNCATED, hr["status"]
    assert "TRUNCATED" in hr["interpretation"], hr["interpretation"]
    panel = selectivity([CURCUMIN_CID], client=TruncatedEmpty(), n_boot=0)
    assert [e["cid"] for e in panel["excluded"]] == [CURCUMIN_CID], panel["excluded"]
    assert panel["most_promiscuous"] is None, panel["most_promiscuous"]


@check("trap 11: a SHORT positive cap cannot manufacture a hit rate of 0.0 — hit_rate, selectivity, "
       "compare_hit_rates and screening_effort all refuse the prefix")
def test_short_cap_is_not_a_measurement():
    # The expectation is constructed here from the raw PubChem rows with this file's own arithmetic,
    # not from screening.py's units, so this check cannot agree with the code by construction.
    raw = _PC.assay_summary(CURCUMIN_CID, max_records=SHORT_CAP)
    assert len(raw) == SHORT_CAP and _PC.truncated is True, (len(raw), _PC.truncated)
    outcomes = {}
    for r in raw:
        outcomes.setdefault(r["AID"], set()).add((r.get("Activity Outcome") or "").strip().lower())
    det = {a: v for a, v in outcomes.items() if v & {"active", "probe", "inactive"}}
    k_prefix = sum(1 for v in det.values() if v & {"active", "probe"})
    # The false negative itself, measured live: the first 40 deposited rows of the module's own
    # frequent-hitter reference carry no Active outcome at all.
    assert (k_prefix, len(det)) == (0, SHORT_CAP), (k_prefix, len(det))
    full = hit_rate(CURCUMIN_CID, client=_PC, n_boot=0)
    assert (full["k"], full["n"]) == (CURCUMIN_K, CURCUMIN_N), (full["k"], full["n"])

    hr = hit_rate(CURCUMIN_CID, client=_PC, max_records=SHORT_CAP, n_boot=0)
    # Round 1 returned 0.0 here, with a Wilson 95% CI of (0.0, 0.0876) and status "screened".
    assert hr["hit_rate"] is None, hr["hit_rate"]
    assert hr["wilson"] is None and hr["denominator_known"] is False, hr
    assert hr["status"] == screening.STATUS_TRUNCATED and hr["truncated"] is True, hr["status"]
    assert (hr["k"], hr["n"]) == (k_prefix, len(det)), (hr["k"], hr["n"])
    assert hr["k_n_are_prefix_counts"] is True, hr
    assert "TRUNCATED" in hr["interpretation"], hr["interpretation"]
    assert f"max_records={SHORT_CAP}" in hr["interpretation"], hr["interpretation"]
    # why None and not 0.0: the interval that used to be published EXCLUDES the measured truth
    would_have = stats.wilson_ci(k_prefix, len(det), conf=0.95)
    assert would_have["ci"][1] < full["hit_rate"], (would_have["ci"], full["hit_rate"])

    # the panel API: no rate, no ranking, and the signal is present rather than merely quiet
    panel = selectivity([CURCUMIN_CID, QUERCETIN_CID, ATENOLOL_CID], client=_PC,
                        max_records=SHORT_CAP, n_boot=50)
    assert panel["most_selective"] is None, panel["most_selective"]   # was CURCUMIN_CID
    assert panel["most_promiscuous"] is None, panel["most_promiscuous"]
    assert panel["n_truncated"] == 3 and panel["n_with_denominator"] == 0, panel
    assert sorted(e["cid"] for e in panel["excluded"]) == sorted(
        [CURCUMIN_CID, QUERCETIN_CID, ATENOLOL_CID]), panel["excluded"]
    assert all(c["truncated"] is True and c["hit_rate"] is None for c in panel["compounds"]), panel
    assert all(e["truncated"] is True for e in panel["excluded"]), panel["excluded"]
    assert "truncated" in panel["note"] and f"max_records={SHORT_CAP}" in panel["note"], panel["note"]

    c = compare_hit_rates(CURCUMIN_CID, ATENOLOL_CID, client=_PC, max_records=SHORT_CAP, n_boot=50)
    # was comparable True, difference 0.0, ci (0.0, 0.0) between compounds 44 pp apart
    assert c["comparable"] is False and c["difference"] is None and c["ci"] is None, c
    assert c["truncated"] is True and c["truncated_a"] is True and c["truncated_b"] is True, c

    eff = screening_effort(CURCUMIN_CID, client=_PC, max_records=SHORT_CAP)
    assert eff["denominator_known"] is False and eff["truncated"] is True, eff
    assert eff["status"] == screening.STATUS_TRUNCATED, eff["status"]
    assert "TRUNCATED PREFIX" in eff["note"], eff["note"]
    tt = tested_targets(CURCUMIN_CID, client=_PC, max_records=SHORT_CAP)
    assert tt["truncated"] is True and tt["status"] == screening.STATUS_TRUNCATED, tt["status"]


class NRows:
    """An injected client whose answer is exactly `n` rows.

    `n` differs per instance on purpose: that is what gives the memo test teeth. The round-1 test
    used two instances of a *one-row* class, so `n_rows == 1` passed whether the second client got
    its own rows or was served the first one's.
    """
    def __init__(self, n):
        self.n = n
        self.truncated = False
        self.unmapped_cids = []

    def assay_summary(self, cid, max_records=50_000):
        return [{"AID": str(i + 1), "SID": "1", "CID": str(cid), "Activity Outcome": "Active",
                 "Target GeneID": "7157", "Assay Name": "stub"} for i in range(self.n)]

    def compound_properties(self, cids=None, props=None):
        return []


class EqualNRows(NRows):
    """The same, but with value equality — a frozen dataclass, a NamedTuple or any client with
    `__eq__`. Every instance compares equal and hashes alike, so a memo keyed on the client OBJECT
    served the second one the first one's rows (dict lookup goes through `__eq__`)."""
    def __hash__(self):
        return 0

    def __eq__(self, other):
        return isinstance(other, EqualNRows)


@check("trap 12: the memo is keyed on client IDENTITY, so neither a different client nor an "
       "equal-comparing one is served another's rows")
def test_memo_honours_the_client():
    warm = assay_table(CURCUMIN_CID, client=_PC)          # real rows into the memo
    assert warm["n_rows"] == CURCUMIN_ROWS, warm["n_rows"]
    for cls in (NRows, EqualNRows):
        three, seven = cls(3), cls(7)
        # Before round 1 this returned the real client's 6114 rows with the memo on.
        t3 = assay_table(CURCUMIN_CID, client=three)
        assert t3["n_rows"] == 3, (cls.__name__, t3["n_rows"])
        assert t3["rows"][0]["assay_name"] == "stub", t3["rows"][0]
        # The teeth: 3 here means the second client was served the first client's rows, which is
        # what an object-keyed memo did for `EqualNRows` after round 1.
        t7 = assay_table(CURCUMIN_CID, client=seven)
        assert t7["n_rows"] == 7, (cls.__name__, t7["n_rows"])
        assert t3 is not t7, cls.__name__
        assert t3 is assay_table(CURCUMIN_CID, client=three), "the per-client memo should memoise"
        assert hit_rate(CURCUMIN_CID, client=three, n_boot=0)["n"] == 3, cls.__name__
        assert hit_rate(CURCUMIN_CID, client=seven, n_boot=0)["n"] == 7, cls.__name__
        # and the real client's entries are untouched by either stub
        assert assay_table(CURCUMIN_CID, client=_PC)["n_rows"] == CURCUMIN_ROWS
        assert hit_rate(CURCUMIN_CID, client=_PC, n_boot=0)["n"] == CURCUMIN_N


@check("trap 12: the memo retains neither a per-call client nor its rows, and is bounded")
def test_memo_does_not_retain_clients():
    import gc
    before = len(screening._TABLE_CACHE)
    for _ in range(5):
        c = NRows(2)
        assert assay_table(CURCUMIN_CID, client=c)["n_rows"] == 2
    del c
    gc.collect()
    # A worker that builds a client per call would otherwise keep every client and every row table
    # (6114 dicts for curcumin) alive for the life of the process.
    assert len(screening._TABLE_CACHE) == before, (before, len(screening._TABLE_CACHE))
    assert all(ref() is not None for _tok, ref in screening._CLIENT_SLOTS.values()), \
        screening._CLIENT_SLOTS
    # and one long-lived client cannot grow the memo without bound either
    many = NRows(1)
    for cid in range(1, screening._MEMO_MAX_ENTRIES + 20):
        assay_table(cid, client=many)
    assert len(screening._TABLE_CACHE) <= screening._MEMO_MAX_ENTRIES, len(screening._TABLE_CACHE)
    del many
    gc.collect()
    assert len(screening._TABLE_CACHE) <= before, (before, len(screening._TABLE_CACHE))


@check("a confidence level outside (0, 1) raises instead of becoming a 150% CI over (0.0, 1.0)")
def test_conf_validated():
    for bad in (1.5, 0, 1, -0.5, 95, "ninety-five", None):
        for call in (lambda c: hit_rate(ATENOLOL_CID, client=_PC, n_boot=0, conf=c),
                     lambda c: compare_hit_rates(CURCUMIN_CID, ATENOLOL_CID, client=_PC,
                                                 n_boot=0, conf=c),
                     lambda c: selectivity([ATENOLOL_CID], client=_PC, n_boot=0, conf=c)):
            try:
                call(bad)
            except ValueError as e:
                assert "conf must be" in str(e) and "(0, 1)" in str(e), str(e)
            else:
                raise AssertionError(f"conf={bad!r} was accepted and would label its own interval")
    ok = hit_rate(ATENOLOL_CID, client=_PC, n_boot=0, conf=0.9)
    assert ok["wilson"]["method"] == "Wilson score 90% CI", ok["wilson"]["method"]
    assert 0.0 < ok["wilson"]["ci"][0] < ok["wilson"]["ci"][1] < 1.0, ok["wilson"]["ci"]
    # a value inside (0, 1) is coerced to float and labelled correctly, strings included
    coerced = hit_rate(ATENOLOL_CID, client=_PC, n_boot=0, conf="0.95")
    assert coerced["wilson"]["method"] == "Wilson score 95% CI", coerced["wilson"]["method"]
    assert coerced["wilson"]["conf"] == 0.95, coerced["wilson"]["conf"]


@check("trap 10: verify_cid round-trips a CID to the molecule it actually names")
def test_verify_cid():
    cur = screening.verify_cid(CURCUMIN_CID, client=_PC)
    assert cur["exists"] is True and cur["formula"] == "C21H20O6", cur
    assert cur["title"] == "Curcumin" and cur["smiles"], cur
    ate = screening.verify_cid(ATENOLOL_CID, client=_PC)
    assert ate["formula"] == "C14H22N2O3", ate["formula"]
    bad = screening.verify_cid(UNKNOWN_CID, client=_PC)
    assert bad["exists"] is False and bad["formula"] is None, bad
    # the trap itself: a number from the wrong namespace still resolves to a real compound, so the
    # formula is the only check there is
    other = screening.verify_cid(1234, client=_PC)
    assert other["exists"] is True and other["formula"] == "C28H40N2O5", other
    assert other["title"] != cur["title"], (other["title"], cur["title"])


@check("the namespace census matches the module's own comment: 338/327/228/21/2")
def test_namespace_census_exact():
    ns = screening_effort(CURCUMIN_CID, client=_PC)["n_by_namespace"]
    assert ns == {"uniprot": 338, "refseq_protein": 327, "genbank": 228,
                  "pdb_chain": 21, "other": 2}, ns
    assert sum(ns.values()) == CURCUMIN_ACCESSIONS, ns


@check("RESIDUAL: the truncation oracle does not fail open, and one compound is not a ranking")
def test_guards_do_not_fail_open():
    """Two defects of the same shape as the day's others, both found by the adversarial pass.

    `truncated = bool(getattr(pc, "truncated", False))` read a client that cannot report truncation as
    one reporting a complete record, so a rate over its prefix was published as a rate over the
    deposit. And `selectivity` took both ends of its "ranking" from a field of one compound, naming it
    simultaneously the most promiscuous and the most selective in the panel.
    """
    class NoFlag:
        def __init__(self, n=5):
            self.n = n

        def assay_summary(self, cid, max_records=None):
            return [{"AID": i, "Activity Outcome": "Inactive", "Target Accession": None}
                    for i in range(self.n)]

    # Rows exactly at the cap, from a client with no oracle: unknowable, so no rate.
    t = assay_table(CURCUMIN_CID, client=NoFlag(5), max_records=5, use_memo=False)
    assert t["status"] == screening.STATUS_TRUNCATED and t["truncation_unknown"] is True, t["status"]
    assert t["rows"] == [] and t["n_rows_withheld"] == 5, t
    assert "unknown denominator" in t["reason"], t["reason"]
    hr = hit_rate(CURCUMIN_CID, client=NoFlag(5), max_records=5, n_boot=0)
    assert hr["hit_rate"] is None and hr["denominator_known"] is False, hr

    # Fewer rows than the cap cannot be a prefix of it, so the oracle is not needed and an injected
    # client still works -- which is what a brief's own cached wrapper is.
    for kwargs in ({"max_records": 50}, {}):
        ok = assay_table(CURCUMIN_CID, client=NoFlag(5), use_memo=False, **kwargs)
        assert ok["status"] == "screened" and ok["n_rows"] == 5, (kwargs, ok["status"])
    assert hit_rate(CURCUMIN_CID, client=NoFlag(5), n_boot=0)["hit_rate"] == 0.0

    # A client that DOES report truncation is untouched.
    class WithFlag(NoFlag):
        truncated = False
    assert assay_table(CURCUMIN_CID, client=WithFlag(5), max_records=5,
                       use_memo=False)["status"] == "screened"

    # One usable compound is not a comparison.
    one = selectivity([CURCUMIN_CID], client=_PC, n_boot=50)
    assert one["n_with_denominator"] == 1 and one["n_ranked"] == 1, one["n_ranked"]
    assert one["most_selective"] is None and one["most_promiscuous"] is None, one
    assert "not a comparison" in one["ranking_note"], one["ranking_note"]
    # Two are, and the ranking must still be the measured one.
    two = selectivity([CURCUMIN_CID, ATENOLOL_CID], client=_PC, n_boot=50)
    assert two["n_ranked"] == 2 and two["ranking_note"] is None, two["ranking_note"]
    assert two["most_promiscuous"] == CURCUMIN_CID and two["most_selective"] == ATENOLOL_CID, two



def main():
    passed, failed = 0, []
    for name, fn in _checks:
        try:
            fn()
            print(f"  PASS  {name}")
            passed += 1
        except Exception as e:
            print(f"  FAIL  {name}\n          {type(e).__name__}: {e}")
            failed.append(name)
    print(f"\n{passed}/{len(_checks)} passed")
    if failed:
        print("failed: " + ", ".join(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
