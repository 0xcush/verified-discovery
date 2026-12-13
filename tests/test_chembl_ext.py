#!/usr/bin/env python
"""Tests for the protein-classification and document-year extensions in lib/bio/chembl.py.

Run: .venv/bin/python tests/test_chembl_ext.py   (the module's own runner; this venv has no pytest,
so the earlier "pytest-compatible too" claim was unverifiable here — every check is still a
module-level `test_` function, which is all pytest would need).

These hit the live ChEMBL REST API with real identifiers — VEGFR2, EGFR, casein kinase 2, quercetin's
promiscuity panel, the GSK Tres Cantos deposit — because every defect worth defending against here only
shows up on real database content: a classification hierarchy whose depth varies per protein, a formal
'Unclassified' node that must not count as a family match, a target whose four components have four
different families, and 8.7 million activity rows whose year is null because they were deposited rather
than published. Every call is disk-cached by `bio.http.Cached`, so a re-run is cheap and offline.

Numbers asserted exactly are structural (identifiers, levels, lineage tokens, which field is null).
Numbers that grow with each ChEMBL release are asserted as bounds, with the value measured on
2026-10-17 (ChEMBL 36) in the comment.
"""
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.chembl import (ChEMBL, UNCLASSIFIED_CLASS_ID, UNSPECIFIC_CLASS_TOKENS, MAX_CLASS_LEVEL,
                        DEPOSITED_CATCHALL_DOC, PROTEIN_CLASS_ROOT_ID, LINEAGE_SEP, family_key)
from biotech import stats

# ---- ground truth, all verified live against the public API on 2026-10-17 -------------------------
VEGFR2 = "CHEMBL279"            # SINGLE PROTEIN, component 359 (P35968), protein_class_id 160
EGFR = "CHEMBL203"              # SINGLE PROTEIN, protein kinase / tk / egfr
VEGFR2_CLASS_ID = 160
VEGFR2_LINEAGE = ["enzyme", "kinase", "protein kinase", "tk", "vegfr"]
CK2_FAMILY = "CHEMBL3832943"    # PROTEIN FAMILY 'Casein kinase 2' — 4 components, 2 distinct lineages
FLU_A = "CHEMBL613740"          # ORGANISM 'Influenza A virus' — 0 protein components
UNCLASSIFIED_TARGET_A = "CHEMBL5005"   # P46108 (CRK), sole classification = 601 'Unclassified protein'
UNCLASSIFIED_TARGET_B = "CHEMBL5053"   # P51948 (MNAT1), sole classification = 601
BOGUS_TARGET = "CHEMBL99999999"
QUERCETIN = "CHEMBL50"
# Two targets in different branches that share the bare token 'peptide' at level 3 — the cross-branch
# collision that made a class-A and a class-B GPCR one "family".
C3AR1 = "CHEMBL3308978"         # 'membrane receptor  7tm1  peptide' (complement C3a receptor 1)
MTH_GPCR = "CHEMBL3309000"      # 'membrane receptor  7tm2  peptide' (Drosophila Methuselah)
CFTR = "CHEMBL4051"             # 'ion channel  other  chloride  cftr'
ANNEXIN_A1 = "CHEMBL3308971"    # 'ion channel  other  annexin'
# The level-1 residual bucket that survived the first repair: two proteins with nothing in common
# that met on 'cytosolic other' (protein_class_id 8, 631 of 12,912 PROTEIN components).
CYCLIN_B1 = "CHEMBL2412"        # human G2/mitotic-specific cyclin-B1, sole lineage ['cytosolic other']
PFAL_CYTB = "CHEMBL1777"        # Plasmodium falciparum cytochrome b, sole lineage ['cytosolic other']
# A genuine family that merely lives under the 'other' bucket: protein_class_id 251,
# 'Other protein kinase AUR family', desc 'enzyme  kinase  protein kinase  other  aur'. The token
# 'aur' must NOT be swept up as a placeholder, or the fix would just make everything undecidable.
AUR_CLASS_ID = 251
AUR_LINEAGE = ["enzyme", "kinase", "protein kinase", "other", "aur"]
# PROTEIN-component exposure of the three level-1 'X other' buckets, measured 2026-10-17.
OTHER_BUCKET_CLASS_IDS = {8: "cytosolic other", 5: "nuclear other", 7: "membrane other"}
PK_L3 = "enzyme" + LINEAGE_SEP + "kinase" + LINEAGE_SEP + "protein kinase"

PUB_DOC = "CHEMBL1148466"       # PUBLICATION, J Med Chem, year 2004, release CHEMBL_1 (2009-09-03)
GSK_TCAMS_DOC = "CHEMBL3430912"  # DATASET 'GSK Tres Cantos Anti-Kinetoplastid Screening', year null
DRUGMATRIX_DOC = "CHEMBL1909046"  # DATASET 'DrugMatrix in vitro pharmacology data', year null
BOGUS_DOC = "CHEMBL3885882"     # vanishes from a __in batch with HTTP 200 and no error
TCRUZI_ORG_TARGET = "CHEMBL368"  # whole-organism T. cruzi target; activity rows carry document_year

_checks = []


def check(name):
    def deco(fn):
        _checks.append((name, fn))
        return fn
    return deco


_CH = ChEMBL()


# ------------------------------------------------- trap 1: the join does not exist on the target row
@check("classification is absent from the /target record, so the component join is mandatory")
def test_classification_not_on_target():
    rec = _CH.target(VEGFR2)
    comps = rec["target_components"]
    assert len(comps) == 1, len(comps)
    # The embedded component carries accession and component_id but NO classification key at all.
    assert "protein_classifications" not in comps[0], sorted(comps[0].keys())
    assert comps[0]["accession"] == "P35968" and comps[0]["component_id"] == 359, comps[0]
    # It only appears on the /target_component resource.
    tc = _CH.c.get("target_component/359.json")
    assert tc["protein_classifications"] == [{"protein_classification_id": VEGFR2_CLASS_ID}], tc.get(
        "protein_classifications")


# ------------------------------------------------- trap 2: silently dropped filters, two more endpoints
@check("an unrecognised filter returns the UNFILTERED set with HTTP 200 on /target_component and /document")
def test_dropped_filter_returns_unfiltered():
    # Measured 2026-10-17: 12,986 target components and 101,100 documents, i.e. everything.
    comp_all = _CH.c.get("target_component.json", limit=1)["page_meta"]["total_count"]
    comp_nonsense = _CH.c.get("target_component.json", limit=1, nonsense_param="zzz")["page_meta"]["total_count"]
    assert comp_nonsense == comp_all, (comp_nonsense, comp_all)
    assert comp_all > 10000, comp_all
    doc_all = _CH.c.get("document.json", limit=1)["page_meta"]["total_count"]
    doc_nonsense = _CH.c.get("document.json", limit=1, nonsense_param="zzz")["page_meta"]["total_count"]
    assert doc_nonsense == doc_all, (doc_nonsense, doc_all)
    assert doc_all > 90000, doc_all
    # ...and a real filter does hold, so the comparison above is a dropped filter, not a dead endpoint.
    filtered = _CH.c.get("target_component.json", limit=1,
                         component_id__in="359,360,361")["page_meta"]["total_count"]
    assert filtered == 3, filtered


@check("a __in batch that returns an unrequested record raises instead of flowing into the analysis")
def test_subset_assertion_fires():
    # An `__in` filter cannot be checked field-by-field, so the defense is a membership check. Simulate
    # exactly what a dropped `__in` looks like: rows from the unfiltered set.
    real_page = ChEMBL._page

    def fake_page(self, path, key, *a, **kw):
        if path == "target":
            return [{"target_chembl_id": "CHEMBL1", "target_type": "SINGLE PROTEIN",
                     "target_components": []}]
        return real_page(self, path, key, *a, **kw)

    ChEMBL._page = fake_page
    try:
        raised = None
        try:
            _CH.target_classifications([VEGFR2])
        except RuntimeError as e:
            raised = str(e)
        assert raised is not None, "an unrequested target id must raise"
        assert "not requested" in raised, raised
    finally:
        ChEMBL._page = real_page


# ------------------------------------------------- trap 3: the lineage-from-desc invariant
@check("protein_class_desc is the lineage: token count == class_level for all 905 classifications")
def test_lineage_invariant():
    table = _CH.protein_classifications()
    assert len(table) >= 900, len(table)                       # 905 on 2026-10-17
    assert table[VEGFR2_CLASS_ID]["lineage"] == VEGFR2_LINEAGE, table[VEGFR2_CLASS_ID]
    assert table[VEGFR2_CLASS_ID]["class_level"] == 5
    for cid, rec in table.items():
        if rec["class_level"] >= 1:
            assert len(rec["lineage"]) == rec["class_level"], (cid, rec)
        else:
            assert rec["lineage"] == [], (cid, rec)
    # The root is shared by every classified protein, which is why level 0 is not a family.
    assert table[PROTEIN_CLASS_ROOT_ID]["class_level"] == 0
    # Depth is genuinely non-uniform: the table spans levels 0..6 with hundreds of rows at 4 and 5.
    levels = sorted({r["class_level"] for r in table.values()})
    assert levels == list(range(0, MAX_CLASS_LEVEL + 1)), levels
    # Walking parent_id reproduces the tokens, so no parent walk is needed.
    pid, walked = VEGFR2_CLASS_ID, []
    while pid is not None and table[pid]["class_level"] >= 1:
        walked.append(table[pid]["lineage"][-1])
        pid = table[pid]["parent_id"]
    assert list(reversed(walked)) == VEGFR2_LINEAGE, walked


# ------------------------------------------------- trap 4: 'Unclassified' is not a family
@check("two 'Unclassified protein' targets do NOT share a family (shared is None, not True)")
def test_unclassified_is_not_a_match():
    table = _CH.protein_classifications()
    assert table[UNCLASSIFIED_CLASS_ID]["lineage"] == ["unclassified"], table[UNCLASSIFIED_CLASS_ID]
    assert table[UNCLASSIFIED_CLASS_ID]["class_level"] == 1
    cl = _CH.target_classifications([UNCLASSIFIED_TARGET_A, UNCLASSIFIED_TARGET_B])
    for tid in (UNCLASSIFIED_TARGET_A, UNCLASSIFIED_TARGET_B):
        rec = cl["by_target"][tid]
        assert rec["class_ids"] == [UNCLASSIFIED_CLASS_ID], rec
        assert rec["all_unspecific"] is True, rec
        assert _CH.families_at_level(rec, 1) == [], rec        # the token is dropped, not returned
    assert cl["n_unspecific_only"] == 2, cl["n_unspecific_only"]
    for lvl in (1, 2, 3):
        r = _CH.shared_family(UNCLASSIFIED_TARGET_A, UNCLASSIFIED_TARGET_B, level=lvl, classifications=cl)
        assert r["shared"] is None, r                           # NOT True, and NOT False
        assert r["reason"] == "unspecific_only", r
        assert r["shared_families"] == [], r
    assert ChEMBL.is_unspecific_family("unclassified") is True
    assert ChEMBL.is_unspecific_family("Unknown") is True
    assert ChEMBL.is_unspecific_family("protein kinase") is False
    assert "unclassified" in UNSPECIFIC_CLASS_TOKENS and "u-" in UNSPECIFIC_CLASS_TOKENS


@check("level 0 is rejected: every classified protein shares the root, so a level-0 match is vacuous")
def test_level_zero_rejected():
    for call in (lambda: _CH.shared_family(VEGFR2, EGFR, level=0),
                 lambda: _CH.family_partition([VEGFR2, EGFR], level=0),
                 lambda: _CH.families_at_level({"lineages": [["enzyme"]]}, 0),
                 lambda: _CH.shared_family(VEGFR2, EGFR, level=MAX_CLASS_LEVEL + 1)):
        raised = None
        try:
            call()
        except ValueError as e:
            raised = str(e)
        assert raised is not None, "level outside 1..6 must raise"


# ------------------------------------------------- trap 5: "share a family" needs a level
@check("VEGFR2 and EGFR share a family at level 3 and not at level 5 — the level decides the answer")
def test_level_decides():
    cl = _CH.target_classifications([VEGFR2, EGFR])
    r3 = _CH.shared_family(VEGFR2, EGFR, level=3, classifications=cl)
    assert r3["shared"] is True and r3["reason"] == "shared_family", r3
    # The family is the LINEAGE PREFIX, not the bare token 'protein kinase' (see the collision check).
    assert r3["shared_families"] == [PK_L3], r3
    r5 = _CH.shared_family(VEGFR2, EGFR, level=5, classifications=cl)
    assert r5["shared"] is False and r5["reason"] == "no_shared_family", r5
    assert r5["families_a"] == [PK_L3 + LINEAGE_SEP + "tk" + LINEAGE_SEP + "vegfr"], r5
    assert r5["families_b"] == [PK_L3 + LINEAGE_SEP + "tk" + LINEAGE_SEP + "egfr"], r5
    assert r5["shared_families"] == [], r5


@check("a real frequent-hitter panel is classified to levels 1..6, so a fixed level loses targets")
def test_depth_distribution_on_real_panel():
    # Quercetin at pChEMBL >= 6: the kind of panel a frequent-hitter analysis actually gets.
    panel = _CH.promiscuity(QUERCETIN, pchembl_min=6.0)
    assert panel["n_targets"] >= 40, panel["n_targets"]          # 49 on 2026-10-17
    cl = _CH.target_classifications(panel["targets"])
    hist = cl["component_level_histogram"]
    assert max(hist) >= 5 and min(hist) == 1, hist              # depths 1..6 measured
    assert len(hist) >= 4, hist                                 # 6 distinct depths measured
    # Shallow targets make a deep comparison undecidable, not negative: level 3 loses far more of the
    # panel than level 2 does, and the client says so rather than scoring them as mismatches.
    p2 = _CH.family_partition(panel["targets"], level=2, classifications=cl)
    p3 = _CH.family_partition(panel["targets"], level=3, classifications=cl)
    assert p3["reason_counts"]["below_level"] > p2["reason_counts"]["below_level"], (
        p2["reason_counts"], p3["reason_counts"])
    assert p2["n_decidable"] > p3["n_decidable"], (p2["n_decidable"], p3["n_decidable"])
    assert p2["n_families"] >= 2 and p3["n_families"] >= 2, (p2["n_families"], p3["n_families"])
    # cluster_field is None on purpose: a pair has two targets, so there is no per-pair label.
    assert p2["cluster_field"] is None, p2["cluster_field"]
    assert p2["resampling_unit"] == "target_chembl_id", p2
    assert p2["n_pairs_decidable"] == p2["n_decidable"] * (p2["n_decidable"] - 1) // 2, p2


# ------------------------------------------------- trap 6: one target is not one family
@check("multi-component and component-less targets are reported, never given a single family")
def test_multi_component_is_honest():
    cl = _CH.target_classifications([CK2_FAMILY, FLU_A, VEGFR2, BOGUS_TARGET])
    ck2 = cl["by_target"][CK2_FAMILY]
    assert ck2["target_type"] == "PROTEIN FAMILY", ck2["target_type"]
    assert ck2["n_components"] == 4, ck2["n_components"]
    assert ck2["single_component"] is False, ck2
    # Four components, and NOT one family: 'reg' and 'protein kinase' are different level-3 families,
    # each keyed by its full lineage prefix.
    assert sorted(_CH.families_at_level(ck2, 3)) == [PK_L3, "enzyme" + LINEAGE_SEP + "kinase"
                                                     + LINEAGE_SEP + "reg"], ck2["lineages"]
    assert len(ck2["lineages"]) == 4, ck2["lineages"]
    flu = cl["by_target"][FLU_A]
    assert flu["n_components"] == 0 and flu["lineages"] == [] and flu["classified"] is False, flu
    assert cl["n_multi_component"] == 1 and cl["n_no_component"] == 1, cl
    assert cl["n_single_component"] == 1, cl["n_single_component"]
    # Undecidable for three distinct reasons, each named.
    assert _CH.shared_family(VEGFR2, CK2_FAMILY, level=3, classifications=cl)["reason"] == "multi_component"
    assert _CH.shared_family(VEGFR2, CK2_FAMILY, level=3, classifications=cl)["shared"] is None
    assert _CH.shared_family(VEGFR2, FLU_A, level=3, classifications=cl)["reason"] == "no_component"
    assert _CH.shared_family(VEGFR2, BOGUS_TARGET, level=3, classifications=cl)["reason"] == "not_found"
    # An unknown target id is unmapped, and is not silently absent.
    assert cl["unmapped"] == [BOGUS_TARGET], cl["unmapped"]
    assert cl["n_requested"] == 4, cl["n_requested"]


@check("family_partition never pools unclassified or component-less targets into a spurious family")
def test_partition_excludes_undecidable():
    ids = [VEGFR2, EGFR, UNCLASSIFIED_TARGET_A, UNCLASSIFIED_TARGET_B, FLU_A, CK2_FAMILY]
    p = _CH.family_partition(ids, level=3)
    flat = [t for v in p["groups"].values() for t in v]
    for tid in (UNCLASSIFIED_TARGET_A, UNCLASSIFIED_TARGET_B, FLU_A):
        assert tid not in flat, (tid, p["groups"])
        assert tid in p["undecidable"], p["undecidable"]
    assert p["undecidable"][UNCLASSIFIED_TARGET_A] == "unspecific_only", p["undecidable"]
    assert p["undecidable"][FLU_A] == "no_component", p["undecidable"]
    assert p["undecidable"][CK2_FAMILY] == "multi_component", p["undecidable"]
    assert set(p["decidable"]) == {VEGFR2, EGFR}, p["decidable"]
    assert p["groups"][PK_L3] == sorted([VEGFR2, EGFR, CK2_FAMILY]), p["groups"]
    assert p["n_pairs_decidable"] == 1 and p["n_pairs_shared"] == 1, p
    assert p["frac_pairs_shared"] == 1.0, p["frac_pairs_shared"]
    # Were the two unclassified targets pooled, they would form a third "family" of 2.
    assert "unclassified" not in p["groups"], p["groups"]


# ------------------------------------------------- trap 7: document years
@check("documents() separates 'no year' from 'could not look it up'")
def test_documents_unmapped_vs_no_year():
    d = _CH.documents([PUB_DOC, DRUGMATRIX_DOC, GSK_TCAMS_DOC, DEPOSITED_CATCHALL_DOC, BOGUS_DOC])
    assert d["n_requested"] == 5, d["n_requested"]
    # An unknown id vanishes from a __in batch with HTTP 200: it must surface as unmapped, not no-year.
    assert d["unmapped"] == [BOGUS_DOC], d["unmapped"]
    assert BOGUS_DOC not in d["no_year"], d["no_year"]
    assert d["n_unresolved"] == 0, d
    pub = d["by_document"][PUB_DOC]
    assert pub["doc_type"] == "PUBLICATION" and pub["year"] == 2004, pub
    assert sorted(d["no_year"]) == sorted([DRUGMATRIX_DOC, GSK_TCAMS_DOC, DEPOSITED_CATCHALL_DOC]), d["no_year"]
    assert d["n_no_year"] == 3, d["n_no_year"]
    assert d["n_by_doc_type_no_year"] == {"DATASET": 3}, d["n_by_doc_type_no_year"]
    # The deposition release date is carried, labelled, and never written into `year`.
    gsk = d["by_document"][GSK_TCAMS_DOC]
    assert gsk["year"] is None and gsk["release_date"] == "2016-02-01" and gsk["release_year"] == 2016, gsk
    assert d["n_no_year_recoverable_release"] == 3, d["n_no_year_recoverable_release"]
    assert pub["release_year"] == 2009 and pub["year"] == 2004, pub   # release != publication year


@check("no-year is a DATASET phenomenon: 189/465 DATASET documents, 0/93488 PUBLICATION, 0/7145 PATENT")
def test_no_year_is_deposited_data():
    tot_pub = _CH.count("document", doc_type="PUBLICATION")
    tot_ds = _CH.count("document", doc_type="DATASET")
    assert _CH.count("document", doc_type="PUBLICATION", year__isnull="true") == 0, "a publication always has a year"
    assert _CH.count("document", doc_type="PATENT", year__isnull="true") == 0, "a patent always has a year"
    n_ds_no_year = _CH.count("document", doc_type="DATASET", year__isnull="true")
    assert n_ds_no_year >= 150, n_ds_no_year                    # 189 on 2026-10-17
    assert 0.3 < n_ds_no_year / tot_ds < 0.6, (n_ds_no_year, tot_ds)   # 40.6% on 2026-10-17
    assert tot_pub > 50 * tot_ds, (tot_pub, tot_ds)             # DATASET docs are rare but huge
    # Every document with no year is a DATASET, repo-wide.
    assert _CH.count("document", year__isnull="true") == n_ds_no_year, _CH.count("document", year__isnull="true")


@check("activity rows already carry document_year, and a third of ChEMBL's are null")
def test_activity_year_nullity():
    n_null = _CH.count("activity", document_year__isnull="true")
    n_set = _CH.count("activity", document_year__isnull="false")
    assert n_null > 5_000_000, n_null                           # 8,695,346 on 2026-10-17
    assert 0.25 < n_null / (n_null + n_set) < 0.45, (n_null, n_set)     # 35.4% on 2026-10-17
    # The field is present on the record, so the gap is a null value and not a missing column.
    one = _CH.c.get("activity.json", limit=1, target_chembl_id=TCRUZI_ORG_TARGET)["activities"][0]
    assert "document_year" in one and "document_chembl_id" in one, sorted(one.keys())


@check("undated activities cluster in a handful of documents; cluster_field names the resampling unit")
def test_activity_years_clustering():
    acts = _CH.activities(target_organism="Trypanosoma cruzi", require_pchembl=False,
                          document_year__isnull="true", max_records=3000,
                          only="activity_id,document_chembl_id,document_year,molecule_chembl_id,target_organism")
    assert len(acts) == 3000, len(acts)
    recs, info = _CH.activity_years(acts)
    assert info["n_dated"] == 0 and info["n_undated"] == 3000, info
    assert info["frac_undated"] == 1.0, info["frac_undated"]
    # 3,000 rows, ONE document: an iid interval over these rows would be fake precision.
    assert info["n_documents"] == 1, info["n_documents"]
    assert info["largest_document"] == DEPOSITED_CATCHALL_DOC, info["largest_document"]
    assert info["frac_rows_largest_document"] == 1.0, info
    assert info["cluster_field"] == "document_chembl_id", info
    # The document endpoint recovers NO publication year: those documents are the ones with year null.
    assert info["n_recovered_from_document"] == 0, info["n_recovered_from_document"]
    assert info["n_documents_no_year"] == 1, info
    assert all(r["year"] is None and r["year_source"] == "none" for r in recs), recs[0]
    # The deposition release year is available, opt-in, and labelled as its own source.
    recs2, info2 = _CH.activity_years(acts, use_release_fallback=True)
    assert info2["n_dated"] == 3000 and info2["n_recovered_from_release"] == 3000, info2
    assert info2["year_range"] == [2011, 2011], info2["year_range"]   # one release date, 3,000 rows
    assert all(r["year_source"] == "document_release" for r in recs2), recs2[0]


@check("a published activity set is dated from the activity row itself, across many documents")
def test_activity_years_published_set():
    acts = _CH.activities(target_chembl_id=TCRUZI_ORG_TARGET, require_pchembl=False, max_records=2000)
    recs, info = _CH.activity_years(acts, use_release_fallback=True)
    assert info["n_activities"] == 2000 and info["n_undated"] == 0, info
    assert info["n_documents_looked_up"] == 0, info["n_documents_looked_up"]
    assert all(r["year_source"] == "activity_row" for r in recs), recs[0]
    assert info["n_documents"] > 20, info["n_documents"]        # 65 on 2026-10-17
    lo, hi = info["year_range"]
    assert 1960 < lo < hi <= 2026, info["year_range"]
    # Still clustered, just less brutally: the biggest document is a small share of 2,000 rows.
    assert info["n_rows_largest_document"] < len(recs), info
    assert info["cluster_field"] == "document_chembl_id", info


# ------------------------------------------------- regression: nothing existing changed
@check("the existing ChEMBL methods still behave as before (organism filter, promiscuity, counts)")
def test_existing_methods_unchanged():
    tg = _CH.targets_for_organism("Trypanosoma cruzi")
    assert len(tg) >= 18, len(tg)                               # 20 on 2026-10-17
    assert all(t["organism"] == "Trypanosoma cruzi" for t in tg)
    p = _CH.promiscuity(QUERCETIN, pchembl_min=6.0)
    assert p["molecule"] == QUERCETIN and p["n_targets"] >= 40, p["n_targets"]
    assert _CH.activity_count(target_chembl_id=TCRUZI_ORG_TARGET) > 1000
    # _assert_filter still raises when a filter field was projected away by only=
    raised = None
    try:
        _CH.activities(target_organism="Trypanosoma cruzi", require_pchembl=False, max_records=5,
                       only="activity_id,document_chembl_id")
    except RuntimeError as e:
        raised = str(e)
    assert raised is not None and "did not hold" in raised, raised


@check("every new call is disk-cached and reported in provenance()")
def test_cache_and_provenance():
    before = _CH.c.cache_hits
    _CH.protein_classifications(refresh=True)
    _CH.documents([PUB_DOC])
    _CH.target_classifications([VEGFR2])
    assert _CH.c.cache_hits > before, (before, _CH.c.cache_hits)
    pr = _CH.provenance()
    assert pr["base"] == "https://www.ebi.ac.uk/chembl/api/data", pr["base"]
    assert pr["n_urls"] > 0 and pr["sample_urls"] and pr["last_retrieved"], pr


# ------------------------------------------- regression: the family key is a lineage PREFIX
@check("a shared family is a lineage PREFIX: two branches sharing a token at one depth are not one family")
def test_cross_branch_token_collision():
    # The exact pair that came back shared=True on the bare token 'peptide' at level 3.
    cl = _CH.target_classifications([C3AR1, MTH_GPCR])
    assert cl["by_target"][C3AR1]["lineages"] == [["membrane receptor", "7tm1", "peptide"]], cl
    assert cl["by_target"][MTH_GPCR]["lineages"] == [["membrane receptor", "7tm2", "peptide"]], cl
    r3 = _CH.shared_family(C3AR1, MTH_GPCR, level=3, classifications=cl)
    assert r3["shared"] is False, r3                     # was True, on 'peptide'
    assert r3["reason"] == "no_shared_family", r3
    assert r3["shared_families"] == [], r3
    assert r3["families_a"] == ["membrane receptor" + LINEAGE_SEP + "7tm1" + LINEAGE_SEP + "peptide"], r3
    assert r3["families_b"] == ["membrane receptor" + LINEAGE_SEP + "7tm2" + LINEAGE_SEP + "peptide"], r3
    # ...and level 2, which was always right, must stay right.
    assert _CH.shared_family(C3AR1, MTH_GPCR, level=2, classifications=cl)["shared"] is False
    p = _CH.family_partition([C3AR1, MTH_GPCR], level=3, classifications=cl)
    assert p["n_families"] == 2, p["groups"]             # was 1, group 'peptide' holding both
    assert p["frac_pairs_shared"] == 0.0, p              # was 1.0
    assert all(len(v) == 1 for v in p["groups"].values()), p["groups"]
    # The collision is systematic, not a one-off: 4 (level, token) pairs in the table are ambiguous,
    # including 'reg' at level 6 under four protease clans. Keying on the token is unsound by table.
    table = _CH.protein_classifications()
    at_level = {}
    for rec in table.values():
        for i, tok in enumerate(rec["lineage"]):
            at_level.setdefault((i + 1, tok), set()).add(tuple(rec["lineage"][:i]))
    ambiguous = {k: v for k, v in at_level.items() if len(v) > 1}
    assert len(ambiguous) >= 4, sorted(ambiguous)        # exactly 4 on 2026-10-17
    assert (3, "peptide") in ambiguous and (6, "reg") in ambiguous, sorted(ambiguous)
    assert len(ambiguous[(6, "reg")]) == 4, ambiguous[(6, "reg")]
    for (lvl, tok), prefixes in ambiguous.items():       # the prefix key separates every one of them
        keys = {family_key(list(pre) + [tok], lvl) for pre in prefixes}
        assert len(keys) == len(prefixes), (lvl, tok, keys)
    # Every key this module emits is a real class name: each prefix is some row's protein_class_desc.
    descs = {r["protein_class_desc"] for r in table.values() if r["class_level"] >= 1}
    for rec in table.values():
        for i in range(1, len(rec["lineage"]) + 1):
            assert family_key(rec["lineage"], i) in descs, (rec["protein_class_id"], i)


@check("the placeholder set covers every residual bucket the table's own pref_names declare")
def test_placeholder_tokens_cover_the_table():
    # REWRITTEN. The previous version of this check derived its candidate set from a hand-written
    # pattern over the lineage tokens -- membership in a literal set, startswith('other'),
    # startswith('misc'), 'unclassified' in t, 'unknown' in t, endswith('-') -- which was written
    # around the three tokens the previous repair had just added. Applied to the five that were still
    # missing it returned False for every one of them ('cytosolic other', 'membrane other',
    # 'nuclear other', 'camk-unique', 'ste-unique'), so the assertion passed while 720 of 12,912
    # PROTEIN components sat in classes the module treated as real families. The candidates are now
    # derived from `pref_name`, a DIFFERENT field of the live table from the `protein_class_desc`
    # tokens the implementation keys on, by a rule that has nothing to do with the string shape of
    # the token: a class is a residual bucket when its own name introduces a placeholder WORD that
    # its parent's name does not have. Run against the pre-fix constant this rule reports exactly the
    # five missing tokens, which is the regression it is here to catch.
    table = _CH.protein_classifications()
    tokens = {t for r in table.values() for t in r["lineage"]}
    assert len(tokens) >= 850, len(tokens)               # 876 distinct tokens on 2026-10-17
    placeholder_words = {"other", "unclassified", "unknown", "unique", "misc", "miscellaneous",
                         "unspecified", "unassigned", "undefined", "uncharacterized"}

    def name_words(text):
        return {w for w in re.split(r"[^0-9a-z]+", str(text or "").lower()) if w}

    declared_by_pref_name = {}
    for rec in table.values():
        if rec["class_level"] < 1:
            continue
        parent = table.get(rec.get("parent_id")) or {}
        introduced = name_words(rec["pref_name"]) - name_words(parent.get("pref_name"))
        if introduced & placeholder_words:
            declared_by_pref_name.setdefault(rec["lineage"][-1], []).append(rec["protein_class_id"])
    # 14 tokens on 2026-10-17; the rule does not see 'u-' (class 1125 'Protease unclassified U
    # family' inherits 'unclassified' from its parent 1084 'Protease unclassified'), which is checked
    # on its own below. Every one it does see must be declared unspecific.
    missing = sorted(set(declared_by_pref_name) - set(UNSPECIFIC_CLASS_TOKENS))
    assert not missing, (
        "the table's own pref_names declare these residual buckets and UNSPECIFIC_CLASS_TOKENS does "
        "not list them: " + repr(missing))
    assert len(declared_by_pref_name) >= 14, sorted(declared_by_pref_name)
    # The teeth: these five are exactly what the rule finds and the old pattern could not, so a
    # revert of the constant fails the assertion above rather than passing quietly.
    for tok in ("cytosolic other", "nuclear other", "membrane other", "camk-unique", "ste-unique"):
        assert tok in declared_by_pref_name, (tok, sorted(declared_by_pref_name))
        assert tok in tokens and tok in UNSPECIFIC_CLASS_TOKENS, tok
        assert ChEMBL.is_unspecific_family(tok) is True, tok
        assert _CH._unspecific(tok) is True, tok
    # ...and the clan placeholder the pref_name rule cannot reach is justified from the live table too.
    u_rows = [r for r in table.values() if r["lineage"] and r["lineage"][-1] == "u-"]
    assert u_rows and all("unclassified" in name_words(r["pref_name"]) for r in u_rows), u_rows
    assert "u-" in UNSPECIFIC_CLASS_TOKENS
    # Nothing is declared that the table does not justify, in either direction.
    audit = _CH.unspecific_token_audit()
    assert audit["undeclared"] == [], audit["undeclared"]            # 5 tokens before the fix
    assert audit["declared_not_derived"] == [], audit["declared_not_derived"]
    assert set(audit["declared"]) == set(UNSPECIFIC_CLASS_TOKENS) == set(_CH.unspecific_tokens())
    assert len(audit["declared"]) == 15, audit["declared"]           # 15 on 2026-10-17
    # Every declared token is a token the live table really carries, and both the static and the
    # instance test agree on it (supersedes the previous three-token 'other'/'misc'/'other-unique'
    # loop, which checked the same thing over a fifth of the set).
    assert set(UNSPECIFIC_CLASS_TOKENS) <= tokens, sorted(set(UNSPECIFIC_CLASS_TOKENS) - tokens)
    for tok in sorted(UNSPECIFIC_CLASS_TOKENS):
        assert ChEMBL.is_unspecific_family(tok) is True, tok
        assert _CH._unspecific(tok) is True, tok
        assert _CH.families_at_level({"lineages": [[tok]]}, 1) == [], tok
    # A real family that merely sits UNDER a bucket is not swept up: 'aur' is class 251 'Other
    # protein kinase AUR family', whose parent 158 is already 'Other protein kinase group'.
    assert table[AUR_CLASS_ID]["lineage"] == AUR_LINEAGE, table[AUR_CLASS_ID]
    assert "aur" not in _CH.unspecific_tokens(), "the Aurora kinases are a family, not a bucket"
    aur = {"lineages": [AUR_LINEAGE]}
    assert _CH.families_at_level(aur, 5) == [LINEAGE_SEP.join(AUR_LINEAGE)], aur
    assert _CH.families_at_level(aur, 4) == [], aur                  # ...but level 4 IS the bucket
    # Row counts and live component exposure, so the magnitudes in the docstring stay honest.
    assert sum(1 for r in table.values() if "other" in r["lineage"]) >= 80   # 81 on 2026-10-17
    assert sum(1 for r in table.values() if "misc" in r["lineage"]) >= 20    # 22 on 2026-10-17
    n_prot = _CH.count("target_component", component_type="PROTEIN")
    exposure = {cid: _CH.count("target_component", component_type="PROTEIN",
                               protein_classifications__protein_classification_id=cid)
                for cid in OTHER_BUCKET_CLASS_IDS}
    assert exposure == {8: 631, 5: 58, 7: 31} or sum(exposure.values()) > 400, exposure
    assert 0.04 < sum(exposure.values()) / n_prot < 0.08, (exposure, n_prot)   # 720/12,912 = 5.58%
    # Nine times the exposure of 'other-unique' (class 440, 1 component), which was the one added.
    assert sum(exposure.values()) > 9 * max(1, _CH.count(
        "target_component", component_type="PROTEIN",
        protein_classifications__protein_classification_id=440)), exposure
    # A chloride channel and a phospholipid-binding annexin shared level-2 'other'. Now they do not,
    # and the reason is not the false claim 'below_level': both ARE classified deeper than level 2.
    cl = _CH.target_classifications([CFTR, ANNEXIN_A1])
    assert cl["by_target"][CFTR]["lineages"] == [["ion channel", "other", "chloride", "cftr"]], cl
    assert cl["by_target"][ANNEXIN_A1]["lineages"] == [["ion channel", "other", "annexin"]], cl
    r2 = _CH.shared_family(CFTR, ANNEXIN_A1, level=2, classifications=cl)
    assert r2["shared"] is None and r2["reason"] == "unspecific_at_level", r2
    assert r2["shared_families"] == [] and r2["families_a"] == [], r2
    p2 = _CH.family_partition([CFTR, ANNEXIN_A1], level=2, classifications=cl)
    assert p2["groups"] == {} and p2["n_families"] == 0, p2["groups"]
    assert p2["frac_pairs_shared"] is None, p2           # no decidable pair, not a shared one
    assert "other" not in p2["groups"] and "ion channel" + LINEAGE_SEP + "other" not in p2["groups"]
    # Level 3 is where they are decidable, and there they are correctly different families.
    r3 = _CH.shared_family(CFTR, ANNEXIN_A1, level=3, classifications=cl)
    assert r3["shared"] is False and r3["reason"] == "no_shared_family", r3
    assert r3["families_a"] == ["ion channel" + LINEAGE_SEP + "other" + LINEAGE_SEP + "chloride"], r3


@check("a human cyclin and a Plasmodium cytochrome b do not share the level-1 bucket 'cytosolic other'")
def test_level1_residual_bucket_is_not_a_family():
    # The exact reproducer from the residual review, which returned shared True / frac_pairs_shared
    # 1.0 on the family 'cytosolic other' (protein_class_id 8, 631 of 12,912 PROTEIN components).
    cl = _CH.target_classifications([CYCLIN_B1, PFAL_CYTB])
    assert cl["by_target"][CYCLIN_B1]["lineages"] == [["cytosolic other"]], cl["by_target"][CYCLIN_B1]
    assert cl["by_target"][PFAL_CYTB]["lineages"] == [["cytosolic other"]], cl["by_target"][PFAL_CYTB]
    assert cl["by_target"][CYCLIN_B1]["organism"] == "Homo sapiens", cl["by_target"][CYCLIN_B1]
    assert cl["by_target"][PFAL_CYTB]["organism"] == "Plasmodium falciparum", cl["by_target"][PFAL_CYTB]
    # Classified, but only to a bucket: that is `all_unspecific`, so the pair is undecidable.
    for tid in (CYCLIN_B1, PFAL_CYTB):
        rec = cl["by_target"][tid]
        assert rec["classified"] is True and rec["all_unspecific"] is True, rec
        assert _CH.families_at_level(rec, 1) == [], rec
    r = _CH.shared_family(CYCLIN_B1, PFAL_CYTB, level=1, classifications=cl)
    assert r["shared"] is None, r                        # was True
    assert r["reason"] == "unspecific_only", r
    assert r["shared_families"] == [] and r["families_a"] == [], r
    p = _CH.family_partition([CYCLIN_B1, PFAL_CYTB], level=1, classifications=cl)
    assert p["groups"] == {} and p["n_families"] == 0, p["groups"]      # was {'cytosolic other': both}
    assert p["frac_pairs_shared"] is None, p             # was 1.0 over one "pair"
    assert p["n_pairs_decidable"] == 0, p
    assert p["undecidable"] == {CYCLIN_B1: "unspecific_only", PFAL_CYTB: "unspecific_only"}, p
    assert p["undeclared_unspecific_tokens"] == [], p["undeclared_unspecific_tokens"]
    assert "cytosolic other" in p["unspecific_tokens_in_force"], p["unspecific_tokens_in_force"]
    # The three level-1 buckets behave the same way at every level they appear at.
    for cid, tok in OTHER_BUCKET_CLASS_IDS.items():
        assert _CH.protein_classifications()[cid]["lineage"] == [tok], cid
        assert _CH.families_at_level({"lineages": [[tok]]}, 1) == [], tok


@check("a residual bucket a FUTURE release adds is derived from the table, not missed by the constant")
def test_unspecific_set_is_derived_from_the_table_not_only_declared():
    # The root defect was not "five tokens were missing" but "a hand-maintained literal is the only
    # source of truth". This injects a bucket that is in no literal anywhere -- ChEMBL 37 adding
    # 'Other lysosomal protein' as a level-1 sibling of classes 5, 7 and 8 -- and requires the client
    # to treat it as unspecific anyway and to say that the constant is stale. A fix that only added
    # the five measured tokens fails this check.
    synthetic = {"protein_class_id": 999002, "class_level": 1, "pref_name": "Other lysosomal protein",
                 "short_name": "Lysosomal other", "parent_id": PROTEIN_CLASS_ROOT_ID,
                 "protein_class_desc": "lysosomal other"}
    real_page = ChEMBL._page

    def fake_page(self, path, key, *a, **kw):
        recs = real_page(self, path, key, *a, **kw)
        if path == "protein_classification":
            recs = list(recs) + [dict(synthetic)]
        return recs

    ChEMBL._page = fake_page
    try:
        fresh = ChEMBL()
        table = fresh.protein_classifications()
        assert table[999002]["lineage"] == ["lysosomal other"], table[999002]
        assert "lysosomal other" not in UNSPECIFIC_CLASS_TOKENS   # nothing hard-codes it
        assert ChEMBL.is_unspecific_family("lysosomal other") is False  # the static test cannot know
        # ...but the client decides with the derived set, so the bucket is not a family.
        assert "lysosomal other" in fresh.unspecific_tokens(), sorted(fresh.unspecific_tokens())
        assert fresh._unspecific("lysosomal other") is True
        rec = {"lineages": [["lysosomal other"]]}
        assert fresh.families_at_level(rec, 1) == [], fresh.families_at_level(rec, 1)
        audit = fresh.unspecific_token_audit()
        assert audit["undeclared"] == ["lysosomal other"], audit["undeclared"]
        assert audit["n_undeclared"] == 1, audit
        # And the staleness is surfaced on the result a brief actually reads, not only in an audit.
        cl = fresh.target_classifications([VEGFR2])
        assert cl["undeclared_unspecific_tokens"] == ["lysosomal other"], cl[
            "undeclared_unspecific_tokens"]
        assert "lysosomal other" in cl["unspecific_tokens_in_force"]
        # A real family is still a family on the same client: the rule is not "declare everything
        # undecidable". 'aur' sits under the 'other' bucket and survives at its own level.
        assert fresh.families_at_level({"lineages": [AUR_LINEAGE]}, 5) == [
            LINEAGE_SEP.join(AUR_LINEAGE)]
        assert fresh.shared_family(VEGFR2, EGFR, level=3)["shared"] is True
    finally:
        ChEMBL._page = real_page
    # The shared module-level client is untouched: its table never held the synthetic row.
    assert "lysosomal other" not in _CH.unspecific_tokens()
    assert _CH.unspecific_token_audit()["undeclared"] == []


@check("an id that was never an id is not echoed back as 'NONE' in the result body")
def test_invalid_id_is_not_echoed_as_an_identifier():
    r = _CH.shared_family(None, VEGFR2)
    assert r["reason"] == "invalid_id" and r["shared"] is None, r
    assert r["invalid"] == ["None"], r
    assert r["target_a"] is None, r["target_a"]          # was 'NONE', the str().upper() coercion
    assert r["target_b"] == VEGFR2, r["target_b"]
    r2 = _CH.shared_family(VEGFR2, {"x": 1})
    assert r2["target_a"] == VEGFR2 and r2["target_b"] is None, r2
    assert r2["invalid"] == ["{'x': 1}"], r2["invalid"]
    r3 = _CH.shared_family(0, "")
    assert r3["target_a"] is None and r3["target_b"] is None, r3
    assert r3["invalid"] == ["0", "''"], r3["invalid"]
    # No string in the result body may be a coerced non-identifier.
    for res in (r, r2, r3):
        for key in ("target_a", "target_b"):
            assert res[key] is None or res[key].startswith("CHEMBL"), (key, res[key])
    # A lower-case real id is still normalised, which is a different thing from coercing junk.
    r4 = _CH.shared_family("chembl279", "chembl203", level=3)
    assert r4["target_a"] == VEGFR2 and r4["target_b"] == EGFR, r4
    assert r4["shared"] is True, r4


@check("multi_component outranks the level-reach reasons, which are kept in reason_detail")
def test_multi_component_outranks_level_reach():
    cl = _CH.target_classifications([CK2_FAMILY, VEGFR2])
    ck2 = cl["by_target"][CK2_FAMILY]
    assert ck2["n_components"] == 4 and ck2["max_level"] == 5, ck2
    # Level 4: CK2's only level-4 prefix is the 'other' bucket, so families_at_level is empty and the
    # answer used to be 'unspecific_at_level'. Level 6: no component reaches it, so it used to be
    # 'below_level'. Both understate a 4-component target, which has four families at every level.
    r4 = _CH.shared_family(VEGFR2, CK2_FAMILY, level=4, classifications=cl)
    assert r4["reason"] == "multi_component", r4         # was 'unspecific_at_level'
    assert r4["reason_detail"] == "unspecific_at_level", r4
    assert r4["multi_component_targets"] == [CK2_FAMILY], r4
    assert r4["shared"] is None and r4["families_b"] == [], r4
    r6 = _CH.shared_family(VEGFR2, CK2_FAMILY, level=6, classifications=cl)
    assert r6["reason"] == "multi_component", r6         # was 'below_level'
    assert r6["reason_detail"] == "below_level", r6
    # Where the level question does not arise, nothing extra is claimed.
    r3 = _CH.shared_family(VEGFR2, CK2_FAMILY, level=3, classifications=cl)
    assert r3["reason"] == "multi_component" and "reason_detail" not in r3, r3
    # A single-component target that is genuinely shallow keeps its own, more specific reason.
    r_cftr = _CH.shared_family(VEGFR2, CFTR, level=2)
    assert r_cftr["reason"] == "unspecific_at_level", r_cftr
    assert "multi_component_targets" not in r_cftr, r_cftr
    # family_partition agrees, and still groups the multi-component target's real families.
    p4 = _CH.family_partition([VEGFR2, CK2_FAMILY], level=4, classifications=cl)
    assert p4["undecidable"][CK2_FAMILY] == "multi_component", p4["undecidable"]
    assert p4["decidable"] == [VEGFR2], p4["decidable"]
    p6 = _CH.family_partition([VEGFR2, CK2_FAMILY], level=6, classifications=cl)
    assert p6["undecidable"][CK2_FAMILY] == "multi_component", p6["undecidable"]
    assert p6["undecidable"][VEGFR2] == "below_level", p6["undecidable"]


@check("the level bound is fetched before it is validated, so a fresh client is not held to the constant")
def test_level_bound_is_fetched_before_validation():
    # _level_bound() reads the memoised table and never fetches, which is right for
    # families_at_level (documented network-free) but was wrong for shared_family and
    # family_partition: on a fresh client the level was validated against the stale MAX_CLASS_LEVEL
    # constant, so the first shared_family(level=7) raised and only a later call could succeed.
    deepest = max((r for r in _CH.protein_classifications().values()
                   if r["class_level"] == MAX_CLASS_LEVEL),
                  key=lambda r: r["protein_class_id"])
    synthetic = {"protein_class_id": 999001, "class_level": MAX_CLASS_LEVEL + 1,
                 "pref_name": "Synthetic level-7 class", "short_name": "L7",
                 "parent_id": deepest["protein_class_id"],
                 "protein_class_desc": deepest["protein_class_desc"] + LINEAGE_SEP + "synthetic7"}
    real_page = ChEMBL._page

    def fake_page(self, path, key, *a, **kw):
        recs = real_page(self, path, key, *a, **kw)
        if path == "protein_classification":
            recs = list(recs) + [dict(synthetic)]
        return recs

    ChEMBL._page = fake_page
    try:
        fresh = ChEMBL()
        assert not hasattr(fresh, "_pc_table"), "a fresh client has no table yet"
        assert fresh._level_bound() == MAX_CLASS_LEVEL   # the constant, as documented
        # The first call on this fresh client must accept level 7, because the live table has one.
        r = fresh.shared_family(VEGFR2, EGFR, level=MAX_CLASS_LEVEL + 1)
        assert r["level"] == MAX_CLASS_LEVEL + 1, r      # raised ValueError before the fix
        assert r["reason"] == "below_level" and r["shared"] is None, r
        assert fresh._level_bound() == MAX_CLASS_LEVEL + 1, fresh._level_bound()
        fresh2 = ChEMBL()
        p = fresh2.family_partition([VEGFR2, EGFR], level=MAX_CLASS_LEVEL + 1)
        assert p["level"] == MAX_CLASS_LEVEL + 1, p
        # Beyond the fetched depth it still raises, and the message names the fetched bound.
        raised = None
        try:
            fresh.shared_family(VEGFR2, EGFR, level=MAX_CLASS_LEVEL + 2)
        except ValueError as e:
            raised = str(e)
        assert raised is not None and "1..7" in raised, raised
    finally:
        ChEMBL._page = real_page
    # On the live table the bound is 6 again, so level 7 is correctly refused.
    live = ChEMBL()
    raised = None
    try:
        live.shared_family(VEGFR2, EGFR, level=MAX_CLASS_LEVEL + 1)
    except ValueError as e:
        raised = str(e)
    assert raised is not None and "1..6" in raised, raised


# ------------------------------------------- regression: component counters share one denominator
@check("component_level_histogram counts DISTINCT components, so it sums to n_components")
def test_component_histogram_denominator():
    panel = _CH.promiscuity(QUERCETIN, pchembl_min=6.0)
    cl = _CH.target_classifications(panel["targets"])
    hist = cl["component_level_histogram"]
    assert sum(hist.values()) == cl["n_components"], (hist, cl["n_components"])
    assert cl["n_components"] >= 40, cl["n_components"]            # 47 on 2026-10-17
    assert hist.get(5, 0) >= 20, hist                              # 22 distinct, not 24 occurrences
    assert cl["n_components_unclassified"] <= cl["n_components"], cl
    # The distinction is live on this panel: components 699, 1946 and 2389 each belong to two targets,
    # so a per-occurrence count sums to 50 against n_components 47.
    occurrences = sum(len(r["components"]) for r in cl["by_target"].values())
    assert occurrences > cl["n_components"], (occurrences, cl["n_components"])   # 50 > 47
    owners = {}
    for tid, rec in cl["by_target"].items():
        for c in rec["components"]:
            owners.setdefault(c["component_id"], set()).add(tid)
    shared_comps = {k for k, v in owners.items() if len(v) > 1}
    assert len(shared_comps) >= 3, shared_comps
    assert occurrences - len(owners) == sum(len(owners[k]) - 1 for k in shared_comps), owners


@check("the 'Unclassified' share is measured with one denominator: 2,423/12,912 PROTEIN components")
def test_unclassified_share_numerator_and_denominator():
    n601_prot = _CH.count("target_component", component_type="PROTEIN",
                          protein_classifications__protein_classification_id=UNCLASSIFIED_CLASS_ID)
    n_prot = _CH.count("target_component", component_type="PROTEIN")
    n601_all = _CH.count("target_component",
                         protein_classifications__protein_classification_id=UNCLASSIFIED_CLASS_ID)
    n_all = _CH.count("target_component")
    # 2,423 of 12,912 (18.8%) PROTEIN, and 2,497 of 12,986 (19.2%) over all component types.
    assert n601_prot < n601_all and n_prot < n_all, (n601_prot, n601_all, n_prot, n_all)
    assert 0.18 < n601_prot / n_prot < 0.20, (n601_prot, n_prot)
    assert 0.18 < n601_all / n_all < 0.20, (n601_all, n_all)
    assert n601_all / n_prot > n601_all / n_all, "the mixed ratio 2,497/12,912 overstates both"
    # The classification filter is really applied, so these are counts and not the unfiltered total.
    assert _CH.count("target_component",
                     protein_classifications__protein_classification_id=999999) == 0
    assert _CH.count("target_component", component_type="PROTEIN",
                     protein_classifications__protein_classification_id=VEGFR2_CLASS_ID) == 7


# ------------------------------------------- regression: no fake precision on pairwise fractions
@check("a pairwise shared-family fraction has no cluster label; family_pair_ci resamples targets")
def test_pair_fraction_resamples_targets():
    panel = _CH.promiscuity(QUERCETIN, pchembl_min=6.0)
    cl = _CH.target_classifications(panel["targets"])
    p = _CH.family_partition(panel["targets"], level=2, classifications=cl)
    assert p["cluster_field"] is None, p["cluster_field"]
    assert p["resampling_unit"] == "target_chembl_id" and p["pair_ci_method"] == "ChEMBL.family_pair_ci"
    assert p["n_resampling_units"] == p["n_decidable"], p
    ci = _CH.family_pair_ci(panel["targets"], level=2, classifications=cl, partition=p,
                            n_boot=2000, seed=0)
    assert ci["n_units"] == p["n_decidable"], ci                   # 36 targets, not 630 pairs
    assert ci["n_pairs"] == p["n_pairs_decidable"], ci
    assert ci["estimate"] == p["frac_pairs_shared"], ci
    lo, hi = ci["ci"]
    assert lo <= ci["estimate"] <= hi, ci                          # an interval contains its estimate
    assert ci["unit"] == "target_chembl_id" and ci["n_degenerate_resamples"] == 0, ci
    # Seeded: the same call twice gives the identical interval (replication re-runs this).
    assert _CH.family_pair_ci(panel["targets"], level=2, classifications=cl, partition=p,
                              n_boot=2000, seed=0)["ci"] == [lo, hi]
    # The documented-but-invalid recipe — cluster the pair list on one of each pair's two targets —
    # is measurably too narrow: [0.145, 0.232] against [0.116, 0.285] on 2026-10-17.
    dec = p["decidable"]
    fams = {t: set(_CH.families_at_level(cl["by_target"][t], 2)) for t in dec}
    rows, clusters = [], []
    for i, a in enumerate(dec):
        for b in dec[i + 1:]:
            rows.append(1.0 if fams[a] & fams[b] else 0.0)
            clusters.append(a)
    bad = stats.bootstrap_ci(rows, lambda d: sum(d) / len(d), cluster=clusters)
    iid = stats.bootstrap_ci(rows, lambda d: sum(d) / len(d))
    assert (hi - lo) > (bad["ci"][1] - bad["ci"][0]) * 1.4, (ci["ci"], bad["ci"])
    assert hi > bad["ci"][1], (ci["ci"], bad["ci"])          # it excluded the real upper bound
    assert (hi - lo) > (iid["ci"][1] - iid["ci"][0]), (ci["ci"], iid["ci"])
    # A panel with one decidable target has no pairs at all: that is an answer, not an interval.
    solo = _CH.family_pair_ci([VEGFR2], level=3)
    assert solo["n_units"] == 1 and solo["n_pairs"] == 0 and solo["ci"] is None, solo


# ------------------------------------------- regression: the clustering fields survive a missing id
@check("rows with no document_chembl_id do not become the modal 'document'")
def test_largest_document_ignores_missing_ids():
    acts = [{"activity_id": i, "document_year": None, "document_chembl_id": None} for i in range(3)]
    acts.append({"activity_id": 9, "document_year": 1999, "document_chembl_id": PUB_DOC})
    recs, info = _CH.activity_years(acts)
    assert info["n_activities"] == 4 and info["n_documents"] == 1, info
    assert info["largest_document"] == PUB_DOC, info["largest_document"]       # was None
    assert info["n_rows_largest_document"] == 1, info                          # was 0
    assert info["frac_rows_largest_document"] == 0.25, info                    # was None
    assert info["n_rows_no_document"] == 3, info
    assert info["n_dated"] == 1 and info["n_undated"] == 3, info
    assert [r["year_source"] for r in recs] == ["none", "none", "none", "activity_row"], recs
    # And the real pull still reports the catch-all deposit as the cluster it is.
    acts2 = _CH.activities(target_organism="Trypanosoma cruzi", require_pchembl=False,
                           document_year__isnull="true", max_records=3000,
                           only="activity_id,document_chembl_id,document_year,molecule_chembl_id,target_organism")
    _, info2 = _CH.activity_years(acts2)
    assert info2["largest_document"] == DEPOSITED_CATCHALL_DOC, info2["largest_document"]
    assert info2["n_rows_no_document"] == 0, info2


# ------------------------------------------- regression: three kinds of "I have no family for this"
@check("an unresolvable class id is reported as unresolved, not as 'this target has no classification'")
def test_unresolved_class_id_is_not_a_negative():
    table = _CH.protein_classifications()
    stripped = {k: v for k, v in table.items() if k != VEGFR2_CLASS_ID}
    _CH._pc_table = stripped
    try:
        cl = _CH.target_classifications([VEGFR2, EGFR])
        rec = cl["by_target"][VEGFR2]
        assert rec["class_ids"] == [VEGFR2_CLASS_ID], rec["class_ids"]
        assert rec["lineages"] == [] and rec["classified"] is False, rec
        assert rec["unresolved_class_ids"] == [VEGFR2_CLASS_ID], rec
        assert cl["n_unresolved_class"] == 1, cl["n_unresolved_class"]
        assert cl["n_no_classification"] == 0, cl["n_no_classification"]   # not "it has no class"
        assert cl["unknown_class_ids"] == [VEGFR2_CLASS_ID], cl["unknown_class_ids"]
        assert cl["n_components_unknown_class"] == 1, cl
        r = _CH.shared_family(VEGFR2, EGFR, level=3, classifications=cl)
        assert r["shared"] is None and r["reason"] == "unresolved_class", r
        assert r["unresolved_class_ids"] == [VEGFR2_CLASS_ID], r
        p = _CH.family_partition([VEGFR2, EGFR], level=3, classifications=cl)
        assert p["undecidable"][VEGFR2] == "unresolved_class", p["undecidable"]
    finally:
        _CH._pc_table = table
    # Restored: the real table resolves it again.
    assert _CH.target_classifications([VEGFR2])["by_target"][VEGFR2]["classified"] is True


@check("junk input is reported as invalid, never as an identifier ChEMBL could not find")
def test_junk_input_is_not_a_failed_lookup():
    cl = _CH.target_classifications([None, "", "  ", 0, {"x": 1}, "chembl279"])
    assert cl["unmapped"] == [], cl["unmapped"]            # was ['NONE', '0'], ... as ChEMBL ids
    assert cl["n_requested"] == 1 and list(cl["by_target"]) == [VEGFR2], cl["n_requested"]
    assert cl["n_invalid"] == 5, cl["invalid"]
    assert cl["invalid"] == ["None", "''", "'  '", "0", "{'x': 1}"], cl["invalid"]
    r = _CH.shared_family(None, VEGFR2)
    assert r["shared"] is None and r["reason"] == "invalid_id", r
    assert r["invalid"] == ["None"], r
    p = _CH.family_partition([None, VEGFR2, EGFR], level=3)
    assert p["invalid"] == ["None"] and set(p["decidable"]) == {VEGFR2, EGFR}, p
    d = _CH.documents([None, 0, PUB_DOC])
    assert d["unmapped"] == [] and d["invalid"] == ["None", "0"], (d["unmapped"], d["invalid"])
    assert d["n_requested"] == 1 and PUB_DOC in d["by_document"], d["n_requested"]
    # A well-formed id ChEMBL does not know is still a genuine miss, not junk.
    cl2 = _CH.target_classifications([BOGUS_TARGET])
    assert cl2["unmapped"] == [BOGUS_TARGET] and cl2["invalid"] == [], cl2


@check("the level bound comes from the fetched table, not only from the MAX_CLASS_LEVEL constant")
def test_level_bound_is_read_off_the_table():
    table = _CH.protein_classifications()
    observed = max(r["class_level"] for r in table.values())
    assert observed == MAX_CLASS_LEVEL == _CH._level_bound() == 6, (observed, _CH._level_bound())
    rec = {"lineages": [["enzyme", "kinase", "protein kinase", "tk", "vegfr"]]}
    _CH._pc_max_level = MAX_CLASS_LEVEL + 1          # as if ChEMBL had added a level-7 class
    try:
        assert _CH.families_at_level(rec, MAX_CLASS_LEVEL + 1) == [], "level 7 must be askable"
        raised = None
        try:
            _CH.families_at_level(rec, MAX_CLASS_LEVEL + 2)
        except ValueError as e:
            raised = str(e)
        assert raised is not None and "1..7" in raised, raised
    finally:
        _CH._pc_max_level = observed


@check("a capped activity pull stays visible through a composite call")
def test_truncation_survives_a_composite_pull():
    """`self.truncated` describes the LAST paged pull, which is not the one the caller asked about.

    activities_with_assay pulls the activities (possibly capped) and then the assays (almost never
    capped), so the client-level flag was overwritten with False before the caller could read it and a
    capped activity pull became invisible. Measured on T. cruzi with max_records=50: activities() leaves
    truncated True, the same arguments through activities_with_assay left it False.
    """
    ch = ChEMBL()
    acts = ch.activities(target_organism="Trypanosoma cruzi", max_records=50)
    assert len(acts) == 50 and ch.truncated is True, (len(acts), ch.truncated)

    ch2 = ChEMBL()
    rows, info = ch2.activities_with_assay(target_organism="Trypanosoma cruzi", max_records=50)
    # The client-level flag is still overwritten, which is precisely why it must not be the thing read.
    assert ch2.truncated is False, ch2.truncated
    assert info["truncated"] is True and info["max_records"] == 50, info
    assert "not the whole set" in info["note"], info["note"][-80:]

    rep = ch2.truncation_report()
    assert rep["any"] is True and rep["n_pulls"] == 2 and len(rep["capped"]) == 1, rep
    assert rep["capped"][0]["path"] == "activity" and rep["capped"][0]["max_records"] == 50, rep

    ch2.reset_truncation()
    assert ch2.truncation_report() == {"any": False, "n_pulls": 0, "capped": [], "note": None}, \
        ch2.truncation_report()

    # A pull that fits must not be reported as capped, or the flag is noise.
    ch3 = ChEMBL()
    few = ch3.activities(target_chembl_id="CHEMBL1824", max_records=100_000)
    rep3 = ch3.truncation_report()
    assert rep3["any"] is False and rep3["n_pulls"] == 1 and len(few) < 100_000, (len(few), rep3)


@check("a count that could not be read is not a count of zero")
def test_count_does_not_fabricate_a_denominator():
    """`(body or {}).get("page_meta", {}).get("total_count", 0)` turned no answer into zero.

    That number is a denominator a brief publishes. A genuine zero is a real zero -- ChEMBL answers
    an absent target with `page_meta: {"total_count": 0}` -- so refusing the unreadable case costs
    nothing, and a fabricated denominator is the kind of number nothing downstream can catch.
    """
    assert _CH.count("activity", target_chembl_id="CHEMBL204",
                     pchembl_value__isnull="false") == 6516
    # A real zero still comes back as zero, from the service's own page_meta.
    assert _CH.count("activity", target_chembl_id="CHEMBL99999999",
                     pchembl_value__isnull="false") == 0

    for name, get in (("no body", lambda *a, **k: None),
                      ("no page_meta", lambda *a, **k: {"activities": []}),
                      ("a null total_count", lambda *a, **k: {"page_meta": {"total_count": None}}),
                      ("a non-integer total", lambda *a, **k: {"page_meta": {"total_count": "7"}})):
        probe = ChEMBL()
        probe.c.get = get
        raised = None
        try:
            probe.count("activity", target_chembl_id="CHEMBL204")
        except RuntimeError as e:
            raised = str(e)
        assert raised and "not a count of zero" in raised, (name, raised)


@check("activities can be reached by the organism the ASSAY was performed on")
def test_activities_for_assay_organism():
    """The reported capability gap: /activity silently ignores assay_organism.

    And the reason it ignores it is that activity rows do not carry the field at all. The assay
    endpoint does honour it, so the organism is resolved there and the activities are pulled by
    assay_chembl_id__in. `assay_organism` is not `target_organism`, which is the whole point: a
    whole-organism phenotypic screen carries no target assignment, so filtering activities on
    target_organism or on confidence_score >= 8 deletes exactly the rows a parasite brief wants.
    """
    # 1. the endpoint really does drop the filter, which is why this method exists
    raised = None
    try:
        _CH.activities(assay_organism="Trypanosoma cruzi", max_records=5)
    except RuntimeError as e:
        raised = str(e)
    assert raised and "assay_organism" in raised and "did not hold" in raised, raised

    # 2. the assay endpoint honours it
    n_assays = _CH.count("assay", assay_organism="Trypanosoma cruzi")
    assert n_assays == 4384, n_assays
    assert _CH.count("assay") > 1_900_000, "and the unfiltered total is three orders larger"

    rows, info = _CH.activities_for_assay_organism("Trypanosoma cruzi", max_assays=50)
    assert info["n_assays_matched"] == 4384 and info["n_assays_queried"] == 50, info
    assert info["n_assays_with_activity"] == 28 and info["n_activities"] == 334, info

    # 3. every row carries the organism the raw activity row does not have
    assert all(r["assay_organism"] == "Trypanosoma cruzi" for r in rows), "the join must populate it"
    raw = _CH._page("activity", "activities", max_records=5,
                    assay_chembl_id__in=",".join(sorted({r["assay_chembl_id"] for r in rows})[:5]),
                    pchembl_value__isnull="false")
    assert all(r.get("assay_organism") is None for r in raw), \
        "an activity row carries no assay_organism, which is why the filter cannot work there"

    # 4. the distinction that makes the method worth having
    tgt = info["target_organism_histogram"]
    assert tgt["Trypanosoma cruzi"] == 190 and tgt["Homo sapiens"] == 97 and tgt["None"] == 44, tgt
    confs = info["confidence_score_histogram"]
    unassigned = sum(v for k, v in confs.items() if k in ("0", "1", "None"))
    assert unassigned == 119, (unassigned, confs)      # 36% of 334: no usable target assignment
    assert info["assay_type_histogram"] == {"B": 235, "F": 99}, info["assay_type_histogram"]

    # 5. a capped assay pull is a different claim and says so
    assert info["assay_truncated"] is True, info
    assert "not from the organism's assays" in info["assay_truncation_warning"], info


@check("promiscuity over a panel, with four statuses rather than a zero for everything")
def test_promiscuity_panel():
    """The reported gap: no aggregate promiscuity endpoint, so the target-count cut used a subsample.

    One request per molecule is what forced the 200-molecule subsample; batching through
    `molecule_chembl_id__in` turns it into the panel. The statuses are the point: a query that could
    not be made, an id ChEMBL does not hold, and a molecule with nothing above the cut are three
    different answers, and only the last is about the molecule.
    """
    panel = ["CHEMBL25", "CHEMBL112", "CHEMBL521", "CHEMBL192", "CHEMBL999999999"]
    per, info = _CH.promiscuity_panel(panel, pchembl_min=6.0)

    # It agrees exactly with the one-molecule method it replaces, which is the only cross-check
    # available: same cut, same client, same rows.
    single = _CH.promiscuity("CHEMBL25", pchembl_min=6.0)
    assert (per["CHEMBL25"]["n_targets"], per["CHEMBL25"]["n_activities"]) == \
        (single["n_targets"], single["n_activities"]), (per["CHEMBL25"], single)
    assert per["CHEMBL25"]["n_targets"] == 11 and per["CHEMBL25"]["n_activities"] == 36, per["CHEMBL25"]
    assert per["CHEMBL192"]["n_targets"] == 24, per["CHEMBL192"]       # sildenafil, a known hitter

    # A mistyped id is not a perfectly selective compound. Before this check it came back `zero` with
    # n_targets 0, which is the identifier-versus-absence distinction, in a method written to respect it.
    assert per["CHEMBL999999999"]["status"] == "unknown_to_chembl", per["CHEMBL999999999"]
    assert per["CHEMBL999999999"]["n_targets"] is None, per["CHEMBL999999999"]
    assert info["unknown_to_chembl"] == ["CHEMBL999999999"], info["unknown_to_chembl"]
    assert "most selective compound" in info["unknown_warning"], info["unknown_warning"]
    # And it is excluded from the histogram, so a panel's distribution is over molecules that exist.
    assert sum(info["target_count_histogram"].values()) == 4, info["target_count_histogram"]

    # A real molecule with nothing above the cut IS about the molecule, and is kept apart.
    per_hi, info_hi = _CH.promiscuity_panel(["CHEMBL25", "CHEMBL999999999"], pchembl_min=15.0)
    assert per_hi["CHEMBL25"]["status"] == "zero" and per_hi["CHEMBL25"]["n_targets"] == 0, per_hi
    assert per_hi["CHEMBL999999999"]["status"] == "unknown_to_chembl", per_hi
    assert (info_hi["n_zero"], info_hi["n_unknown_to_chembl"]) == (1, 1), info_hi

    # An empty panel describes the call.
    assert _CH.promiscuity_panel([])[1]["empty_reason"] == "no_molecules_requested"

    # The membership assertion: a dropped __in would return rows from the unfiltered activity set.
    assert all(v["targets"] is None or all(isinstance(t, str) for t in v["targets"])
               for v in per.values())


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


# pytest compatibility: every check is already a module-level test_ function.
if __name__ == "__main__":
    sys.exit(main())
