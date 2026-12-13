#!/usr/bin/env python3
"""Warm the data and compute caches so research workers spend their wall clock on thinking, not waiting.

Why this exists. Three research runs were killed at their wall clock in a row, and none of them died
doing science. `antiparasitic-frequent-hitters` was killed at 45 minutes and then finished headless in
54 seconds; `repurposing-structural-similarity` was killed at 45 and again at 90 minutes. The budget had
gone on paging bioactivity records, resolving accessions and running protein language model forward
passes — all of it cacheable, none of it needing a model, and all of it repeated by the next worker that
happened to touch the same proteins.

So this runs continuously and cheaply in the background at low priority, filling `data/cache/` with the
pulls and tensors the pending backlog is about to need. Every client already caches by request, so a
warmed entry is replayed byte-for-byte by the worker and again by replication.

Two design rules, both learned the hard way:

* **Yield to live work.** Four cores are shared with every research worker, and an ESM-2 forward pass
  goes from ~0.5 s to ~10 s under contention. A warm job runs only when load and worker count are low,
  at `nice 10`, and checks again between steps.
* **Never fail loudly.** A warm job that raises must not stop the sweep or leave a half-written cache
  entry that a worker would read as complete. Each job is isolated and its exception recorded.

  warm.py sweep [--jobs a,b] [--max-minutes N] [--force]
  warm.py list
  warm.py status
"""
import argparse, json, os, sys, time, traceback
from pathlib import Path
from common import *  # noqa
sys.path.insert(0, str(REPO / "lib"))

STATE = RUNS / "warm.json"
# Above this 1-minute load average the box is busy with real work and a warm job would slow it down.
LOAD_CEILING = float(os.environ.get("BIO_WARM_LOAD_CEILING", "3.0"))
MAX_AGENTS_FOR_WARM = int(os.environ.get("BIO_WARM_MAX_AGENTS", "3"))

# The organisms and panels the biotech backlog keeps coming back to.
PARASITES = {
    "Trypanosoma cruzi": "UP000002296",          # Chagas disease
    "Trypanosoma brucei": "UP000008524",         # sleeping sickness; the tractable relative
    "Leishmania major": "UP000000542",           # cutaneous leishmaniasis
    "Leishmania infantum": "UP000008153",        # visceral leishmaniasis, endemic in Brazil
    "Schistosoma mansoni": "UP000008854",        # schistosomiasis
}
# Pharmacogenes with documented ancestry-dependent frequencies — the population-genomics questions.
PHARMACOGENES = ["TPMT", "CYP2D6", "CYP2C19", "CYP3A5", "DPYD", "NUDT15", "G6PD", "VKORC1",
                 "CYP2C9", "SLCO1B1", "UGT1A1", "NAT2", "CYP2B6", "ABCB1"]


def load_state():
    try:
        return json.loads(STATE.read_text())
    except Exception:
        return {"jobs": {}}


def save_state(st):
    with flock("warm", block=True):
        STATE.write_text(json.dumps(st, indent=2, ensure_ascii=False) + "\n")


def load_avg():
    try:
        return os.getloadavg()[0]
    except OSError:
        return 0.0


def quiet_enough(force=False):
    """True when warming will not take CPU away from a live research worker."""
    if force:
        return True
    return load_avg() <= LOAD_CEILING and running_agents() <= MAX_AGENTS_FOR_WARM


# ---- jobs -------------------------------------------------------------------
# Each job is a callable returning a small dict of counts. Keep them idempotent: a second run should be
# all cache hits and near-instant, which is also how `status` reports that a job is already warm.

def job_chembl_parasites():
    from bio.chembl import ChEMBL
    c = ChEMBL()
    out = {}
    for organism in PARASITES:
        ts = c.targets_for_organism(organism)
        out[organism] = {"targets": len(ts)}
        # Single-protein targets are the ones bioactivity questions actually use.
        single = [t for t in ts if (t.get("target_type") or "").upper() == "SINGLE PROTEIN"][:40]
        n_act = 0
        for t in single:
            if not quiet_enough():
                out[organism]["yielded"] = True
                break
            n_act += len(c.activities(target_chembl_id=t["target_chembl_id"], max_records=2000))
        out[organism]["activities"] = n_act
    return out


def job_approved_drugs():
    """Approved drugs and their indications/mechanisms — the repurposing questions all start here."""
    from bio.chembl import ChEMBL
    c = ChEMBL()
    mols = c.molecules(max_phase=4, max_records=6000)
    # `bool(getattr(c, "truncated", False))` would read a client that cannot report truncation as one
    # reporting a complete pull -- the fails-open shape of the measured lesson. The shipped ChEMBL
    # client always exposes it, so this is about an injected client; `None` says "unknown", which for a
    # cache-warming report is the honest answer and is not the same as False.
    _t = getattr(c, "truncated", None)
    return {"approved_molecules": len(mols), "truncated": None if _t is None else bool(_t)}


def job_uniprot_proteomes():
    from bio.targets import UniProt
    u = UniProt()
    out = {}
    for organism, pid in PARASITES.items():
        try:
            rows = u.proteome(pid, reviewed=None, max_records=12_000)
            out[organism] = len(rows)
        except Exception as e:
            out[organism] = f"error: {type(e).__name__}: {e}"[:160]
        if not quiet_enough():
            out["yielded"] = True
            break
    return out


def job_pharmacogene_panel():
    """UniProt entries, AlphaFold confidence and PDB coverage for the pharmacogene panel."""
    from bio.targets import UniProt, AlphaFold, PDB
    from biotech import struct
    u, af, pdb = UniProt(), AlphaFold(), PDB()
    out = {"genes": {}}
    for g in PHARMACOGENES:
        rec = {}
        try:
            hits = u.search(f'gene_exact:{g} AND organism_id:9606 AND reviewed:true', size=5, max_records=5)
            if not hits:
                out["genes"][g] = {"unmapped": True}
                continue
            acc = hits[0].get("primaryAccession") or hits[0].get("accession")
            rec["accession"] = acc
            s = struct.plddt_summary(acc)
            rec["mean_plddt"] = s and round(s.get("mean_plddt", 0), 2)
            rec["pdb_entries"] = len(pdb.search_uniprot(acc) or [])
        except Exception as e:
            rec["error"] = f"{type(e).__name__}: {e}"[:160]
        out["genes"][g] = rec
        if not quiet_enough():
            out["yielded"] = True
            break
    return out


def job_esm_parasite_targets():
    """ESM-2 embeddings for parasite single-protein targets, the slowest thing a worker ever waits on."""
    from bio.chembl import ChEMBL
    from bio.targets import UniProt
    from biotech import embed
    c, u = ChEMBL(), UniProt()
    accs = []
    for organism in PARASITES:
        for t in c.targets_for_organism(organism):
            if (t.get("target_type") or "").upper() != "SINGLE PROTEIN":
                continue
            for comp in t.get("target_components") or []:
                a = comp.get("accession")
                if a:
                    accs.append(a)
    accs = sorted(set(accs))
    seqs, unmapped = [], 0
    for a in accs:
        e = u.entry(a)
        s = ((e or {}).get("sequence") or {}).get("value")
        if s and 30 <= len(s) <= 1800:   # the long tail of huge proteins is not worth the wall clock
            seqs.append(s)
        else:
            unmapped += 1
    done = 0
    for s in seqs:
        if not quiet_enough():
            break
        embed.embed([s])                 # disk-cached per sequence
        done += 1
    return {"accessions": len(accs), "sequences": len(seqs), "embedded_this_pass": done,
            "unmapped_or_skipped": unmapped}


def job_trials_latam():
    """Cache ClinicalTrials.gov counts for the conditions the backlog keeps asking about.

    `count` and `by_country` take the API's query keys (`query_cond`), not `condition`.
    Passing `condition=` is HTTP 400. This job used to catch that per condition, store
    the error string, and return normally — so sweep() recorded `ok: true` for a job
    that had counted nothing, on every run. A failure now propagates, and sweep journals
    `ok: false`.
    """
    from bio.trials import Trials, LATAM_COUNTRIES
    t = Trials()
    conditions = ["Chagas Disease", "Leishmaniasis", "Schistosomiasis", "Dengue", "Tuberculosis",
                  "Malaria", "Zika Virus Infection", "Diabetes Mellitus", "Breast Neoplasms"]
    out = {}
    errors = []
    for cond in conditions:
        try:
            total = t.count(query_cond=cond)
            by_c = t.by_country(LATAM_COUNTRIES, query_cond=cond) or {}
            out[cond] = {"total": total, "latam": sum(by_c.values())}
        except Exception as e:
            errors.append(f"{cond}: {type(e).__name__}: {e}"[:160])
            out[cond] = f"error: {type(e).__name__}: {e}"[:160]
        if not quiet_enough():
            out["yielded"] = True
            break
    if errors:
        # Raising is what makes sweep() journal ok false. Swallowing it is how this
        # job reported success while every condition had failed.
        raise RuntimeError("trials_latam failed: " + "; ".join(errors)[:500])
    return out


def job_gnomad_pharmacogenes():
    from bio.genomics import GnomAD
    g = GnomAD()
    out = {}
    for gene in PHARMACOGENES:
        try:
            tbl = g.missense_table(gene) if hasattr(g, "missense_table") else g.gene_variants(gene)
            out[gene] = len(tbl) if tbl is not None else 0
        except Exception as e:
            out[gene] = f"error: {type(e).__name__}: {e}"[:160]
        if not quiet_enough():
            out["yielded"] = True
            break
    return out


JOBS = {
    "chembl_parasites": job_chembl_parasites,
    "approved_drugs": job_approved_drugs,
    "uniprot_proteomes": job_uniprot_proteomes,
    "pharmacogene_panel": job_pharmacogene_panel,
    "trials_latam": job_trials_latam,
    "gnomad_pharmacogenes": job_gnomad_pharmacogenes,
    "esm_parasite_targets": job_esm_parasite_targets,   # last: slowest, and safe to cut short
}


def sweep(jobs=None, max_minutes=45, force=False):
    names = jobs or list(JOBS)
    st = load_state()
    started = time.time()
    try:
        os.nice(10)      # background work yields to live workers
    except OSError:
        pass
    results = {}
    for name in names:
        if name not in JOBS:
            results[name] = {"error": f"unknown job (have: {', '.join(JOBS)})"}
            continue
        if time.time() - started > max_minutes * 60:
            results[name] = {"skipped": "sweep out of time"}
            continue
        if not quiet_enough(force):
            results[name] = {"skipped": f"busy: load {load_avg():.2f}, {running_agents()} agents"}
            continue
        t0 = time.time()
        journal(event="warm_start", role="warm", task=name)
        try:
            out = JOBS[name]()
            rec = {"ok": True, "duration_s": round(time.time() - t0, 1), "at": now(), "result": out}
        except Exception as e:
            rec = {"ok": False, "duration_s": round(time.time() - t0, 1), "at": now(),
                   "error": f"{type(e).__name__}: {e}"[:300], "traceback": traceback.format_exc()[-800:]}
        results[name] = rec
        st["jobs"][name] = {k: v for k, v in rec.items() if k != "traceback"}
        save_state(st)
        journal(event="warm_end", role="warm", task=name, ok=rec["ok"], duration_s=rec["duration_s"])
    st["last_sweep"] = {"at": now(), "jobs": list(results), "duration_s": round(time.time() - started, 1),
                        "load_at_start": round(load_avg(), 2)}
    save_state(st)
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("sweep", "list", "status"))
    ap.add_argument("--jobs")
    ap.add_argument("--max-minutes", type=int, default=45)
    ap.add_argument("--force", action="store_true", help="warm even when the box is busy")
    a = ap.parse_args()
    if a.cmd == "list":
        print("\n".join(JOBS))
        return
    if a.cmd == "status":
        st = load_state()
        print(json.dumps({"load": round(load_avg(), 2), "agents": running_agents(),
                          "quiet_enough": quiet_enough(), **st}, indent=2)[:4000])
        return
    out = sweep(a.jobs.split(",") if a.jobs else None, a.max_minutes, a.force)
    print(json.dumps(out, indent=2, default=str)[:6000])


if __name__ == "__main__":
    main()
