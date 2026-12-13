#!/usr/bin/env python3
"""Tests for lib/bio/regions.py — the reference identifiers every neglected-disease brief starts from.

This is static data, which is exactly why it had no tests and exactly why it needed them: a wrong
ontology id resolves, answers, and returns plausible rows. `NTD["schistosomiasis"]["efo"]` was
MONDO_0018870, which is **"arterial calcification of infancy"** — 664 associated targets for an
unrelated genetic disorder, with nothing anywhere in the pipeline able to notice. Every identifier here
is now asserted against the name its own service returns.

Run: .venv/bin/python tests/test_regions.py    (deterministic off data/cache)
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "lib"))

from bio.regions import COUNTRIES, ISO2, ISO3, NAME, NAME_TO_ISO2, NTD  # noqa: E402
from bio.http import Cached                                              # noqa: E402
from bio.targets import OpenTargets                                      # noqa: E402

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print(("  ok   " if cond else "  FAIL ") + name + (f"  — {detail}" if detail else ""))


def test_country_tables_agree():
    check("26 countries and territories", len(COUNTRIES) == 26, str(len(COUNTRIES)))
    check("every ISO2 code is two upper-case letters",
          all(len(a) == 2 and a.isupper() for a, _, _ in COUNTRIES))
    check("every ISO3 code is three upper-case letters",
          all(len(b) == 3 and b.isupper() for _, b, _ in COUNTRIES))
    check("the derived tables cover every row",
          len(ISO2) == len(ISO3) == len(NAME) == len(NAME_TO_ISO2) == 26)
    check("names map back to their own codes",
          all(NAME_TO_ISO2[NAME[c]] == c for c in ISO2))
    check("no code or name is duplicated",
          len(set(ISO2)) == 26 and len(set(NAME.values())) == 26)


def test_every_taxon_is_the_organism_claimed():
    """A wrong taxid queries the wrong organism and every downstream number is about something else."""
    up = Cached("uniprot", "https://rest.uniprot.org", sleep=0.15)
    for k, v in NTD.items():
        t = up.get(f"taxonomy/{v['taxid']}.json") or {}
        got = t.get("scientificName") or ""
        genus = v["pathogen"].split()[0]
        check(f"{k}: taxid {v['taxid']} is {v['pathogen']}",
              genus.lower() in got.lower(), f"UniProt says {got!r}")


def test_a_proteome_may_be_a_strain_of_its_species():
    """Deliberate for T. cruzi, and the thing not to join on."""
    up = Cached("uniprot", "https://rest.uniprot.org", sleep=0.15)
    for k, v in NTD.items():
        pid = v.get("uniprot_proteome")
        if not pid:
            continue
        pr = up.get(f"proteomes/{pid}.json") or {}
        tax = (pr.get("taxonomy") or {}).get("taxonId")
        check(f"{k}: proteome {pid} is taxon {v.get('proteome_taxid')}",
              tax == v.get("proteome_taxid"), f"UniProt says {tax}")
    chagas = NTD["chagas"]
    check("the T. cruzi proteome taxon is NOT the species taxon, and both are recorded",
          chagas["proteome_taxid"] == 353153 and chagas["taxid"] == 5693
          and chagas["proteome_taxid"] != chagas["taxid"],
          f'{chagas["taxid"]} vs {chagas["proteome_taxid"]}')


def test_every_ontology_id_is_the_disease_claimed():
    """The one that was wrong. MONDO_0018870 resolved, answered, and meant another disease entirely."""
    ot = OpenTargets()
    for k, v in NTD.items():
        d = ot.disease_targets(v["efo"], size=1)
        dis = ((d or {}).get("disease") or {})
        got = dis.get("name")
        check(f"{k}: {v['efo']} resolves", got is not None,
              "" if got is not None else "Open Targets returned null")
        check(f"{k}: {v['efo']} is {v['ontology_label']!r}",
              (got or "").lower() == v["ontology_label"].lower(), f"Open Targets says {got!r}")
    # Name equality against a label we wrote ourselves is circular: "arterial calcification of infancy"
    # would have matched a recorded label of "arterial calcification of infancy". So the id is also
    # checked from the other direction — searching the ontology for the DISEASE NAME must return it.
    # That is the check that would have caught MONDO_0018870, and it tolerates a preferred name that is
    # a synonym, which "American trypanosomiasis" for Chagas disease legitimately is.
    gql = ("query($q:String!){search(queryString:$q,entityNames:[\"disease\"],"
           "page:{index:0,size:10}){hits{id name}}}")
    for k, v in NTD.items():
        hits = ((ot.query(gql, {"q": v["disease"]}) or {}).get("search") or {}).get("hits") or []
        ids = [h["id"] for h in hits]
        check(f"{k}: searching the ontology for {v['disease']!r} returns {v['efo']}",
              v["efo"] in ids, f"top hits {ids[:5]}")

    check("schistosomiasis no longer points at arterial calcification of infancy",
          NTD["schistosomiasis"]["efo"] == "MONDO_0015254", NTD["schistosomiasis"]["efo"])


if __name__ == "__main__":
    for fn in (test_country_tables_agree, test_every_taxon_is_the_organism_claimed,
               test_a_proteome_may_be_a_strain_of_its_species,
               test_every_ontology_id_is_the_disease_claimed):
        print(fn.__name__)
        fn()
    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    if FAIL:
        print("failed: " + ", ".join(FAIL))
    sys.exit(1 if FAIL else 0)
