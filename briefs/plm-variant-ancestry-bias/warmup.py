#!/usr/bin/env python3
"""Cache-warming pass: pull the pre-registered genes from gnomAD and compute the ESM-2 masked
log-probability vector at every protein position that the analysis will need.

This writes nothing into the brief. It exists only so that `analysis.py` finds a warm
`data/cache/plm/` cache; `analysis.py` recomputes the same positions and is identical with or
without it. Selection logic is kept byte-identical to analysis.py's.
"""
import sys
import time

sys.path.insert(0, "lib")

from bio.genomics import GnomAD
from bio.targets import UniProt
from biotech import plm

GENES = ["TPMT", "NUDT15", "VKORC1", "TTR", "SOD1", "VHL", "OTC", "SDHB",
         "HFE", "NAT2", "G6PD", "STK11", "SERPINA1", "CYP3A5", "CYP2C19", "CYP2C9"]
GROUPS = ("amr", "nfe", "afr")
MODEL = "esm2_t12_35M_UR50D"


def ac(row, g):
    return (row["pop"].get(g) or {}).get("ac") or 0


def main():
    up, gn = UniProt(), GnomAD()
    t0 = time.time()
    todo = sys.argv[1:] or GENES
    for sym in todo:
        hits = up.search(f"gene_exact:{sym} AND organism_id:9606 AND reviewed:true", size=10,
                         max_records=10)
        if not hits:
            print(f"{sym}: no reviewed UniProt entry", flush=True)
            continue
        acc = hits[0]["primaryAccession"]
        seq = up.entry(acc)["sequence"]["value"]
        rows, _ = gn.missense_table(sym)
        sel = [r for r in rows if any(ac(r, g) > 0 for g in GROUPS)]
        variants = [(r["pos"], r["wt"], r["mt"]) for r in sel]
        scored, rejected, n_pass = plm.score_variants(seq, variants, model=MODEL)
        print(f"{sym} {acc} len={len(seq)} sel={len(sel)} scored={len(scored)} "
              f"rejected={len(rejected)} passes={n_pass} elapsed={time.time() - t0:.0f}s", flush=True)
    print(f"done in {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
