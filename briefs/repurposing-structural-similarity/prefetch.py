#!/usr/bin/env python3
"""Cache warmer: issues exactly the pulls named in prereg.json data_plan so analysis.py replays them.

No analysis happens here. This exists only because the ChEMBL API is returning intermittent HTTP 500s
today and paging it inside the analysis would make the run time dominated by retries.
"""
import sys, time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "lib"))
from bio.chembl import ChEMBL  # noqa: E402
from bio.targets import UniProt  # noqa: E402


def page_tolerant(c, path, key, limit=1000, max_records=100000, **params):
    out, offset, failed = [], 0, []
    while offset < max_records:
        body = None
        for attempt in range(3):
            try:
                body = c.c.get(f"{path}.json", limit=limit, offset=offset, **params)
                break
            except RuntimeError as e:
                print(f"  retry {attempt} {path} offset={offset}: {str(e)[:60]}", flush=True)
                time.sleep(3 * (attempt + 1))
        if body is None:
            failed.append(offset)
            offset += limit
            continue
        recs = body.get(key, [])
        out += recs
        if not recs or not body.get("page_meta", {}).get("next"):
            break
        offset += limit
    return out, failed


def main():
    c = ChEMBL(sleep=0.1)
    t0 = time.time()
    mech, f1 = page_tolerant(c, "mechanism", "mechanisms")
    print("mechanisms", len(mech), "failed pages", f1, round(time.time() - t0, 1), flush=True)
    hum, f2 = page_tolerant(c, "target", "targets", organism="Homo sapiens", target_type="SINGLE PROTEIN")
    print("human SP targets", len(hum), f2, round(time.time() - t0, 1), flush=True)
    mols, f3 = page_tolerant(c, "molecule", "molecules", max_phase=4)
    print("approved molecules", len(mols), f3, round(time.time() - t0, 1), flush=True)

    tcz, f4 = page_tolerant(c, "target", "targets", organism="Trypanosoma cruzi", target_type="SINGLE PROTEIN")
    print("tcruzi SP targets", len(tcz), f4, flush=True)
    for t in tcz:
        acts, _ = page_tolerant(c, "activity", "activities", target_chembl_id=t["target_chembl_id"],
                                pchembl_value__isnull="false", max_records=20000)
        print("  ", t["target_chembl_id"], t.get("pref_name", "")[:40], len(acts), flush=True)

    approved = sorted({m["molecule_chembl_id"] for m in mols})
    hacc = {t["target_chembl_id"] for t in hum}
    drugs = sorted({m["molecule_chembl_id"] for m in mech
                    if m.get("molecule_chembl_id") in set(approved) and m.get("target_chembl_id") in hacc})
    print("approved drugs with human SP mechanism target", len(drugs), flush=True)
    nlab = 0
    for i in range(0, len(drugs), 100):
        batch = ",".join(drugs[i:i + 100])
        acts, _ = page_tolerant(c, "activity", "activities", target_organism="Trypanosoma cruzi",
                                pchembl_value__gte=6, molecule_chembl_id__in=batch, max_records=5000)
        nlab += len(acts)
        print("  label batch", i, len(acts), round(time.time() - t0, 1), flush=True)
    print("label activity rows", nlab, round(time.time() - t0, 1), flush=True)

    # UniProt sequences for parasite bank candidates and for every human mechanism target of an approved drug
    accs = sorted({cc.get("accession") for t in (tcz + hum) for cc in (t.get("target_components") or [])
                   if cc.get("accession")})
    up = UniProt()
    tgt_ids = {m["target_chembl_id"] for m in mech if m.get("molecule_chembl_id") in set(approved)}
    want = sorted({cc.get("accession") for t in (tcz + hum)
                   if t["target_chembl_id"] in tgt_ids or t.get("organism") == "Trypanosoma cruzi"
                   for cc in (t.get("target_components") or []) if cc.get("accession")})
    print("accessions to fetch", len(want), "of", len(accs), flush=True)
    got = 0
    for i in range(0, len(want), 100):
        q = " OR ".join(f"accession:{a}" for a in want[i:i + 100])
        try:
            got += len(up.search(q, size=500, max_records=500, fields=["accession", "sequence", "protein_name", "gene_names", "organism_name"]))
        except RuntimeError as e:
            print("  uniprot batch failed", i, str(e)[:60], flush=True)
    print("uniprot entries", got, round(time.time() - t0, 1), flush=True)


if __name__ == "__main__":
    main()
