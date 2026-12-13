# Do cavities on AlphaFold models agree with cavities on experimental structures?

**Status:** completed · **Confidence:** 0.62 · **Runtime:** 477.3 s

## Question

For proteins that have both an AlphaFold model and an experimental PDB structure, how well do the number, volume and location of geometric cavities agree between the two, and does agreement depend on the pLDDT of the cavity lining?

## Why it matters for Latin America

Structure-based target work in the region relies heavily on AlphaFold because experimental structures are sparse relative to predicted models. Pocket-level claims therefore rest on whether geometric cavities on predicted models line up with cavities on crystal structures — a question answerable from public coordinates alone.

## Pre-registered hypothesis

Among reviewed kinetoplastid and schistosome proteins with both AlphaFold and PDB data, the largest AlphaFold cavity centroid would lie within 5 Å of the largest experimental cavity centroid after Cα superposition when lining mean pLDDT ≥ 70. The pre-registered decision rule required the 95% bootstrap CI of the mean rank-1 centroid distance in that stratum to lie entirely below 5 Å.

## Data

We analysed **35** reviewed UniProt entries across *Trypanosoma cruzi*, *Leishmania infantum* and *Schistosoma mansoni* with at least one PDB cross-reference and an AlphaFold DB model. **31** accession–structure pairs completed download, superposition and pocket detection on a **single SIFTS-mapped experimental chain** per accession (**0** cohort entries dropped for missing chain mapping); **25** had at least one cavity on both the chain-restricted experimental structure and the aligned AlphaFold model (the rank-1 comparison cohort). For each accession we used the PDB entry with the best reported resolution from RCSB. Structures were cached from UniProtKB, RCSB PDB and AlphaFold DB (see `result.json` for retrieval timestamps and `data.pocket_scan_chains` for `chains_scanned` metadata).

## Method

Geometric cavities were detected with the in-repo LIGSITE-style scan (`struct.pockets`, spacing 1.0 Å, probe 1.4 Å, reach 10 Å, `min_psp` 5, minimum volume 60 Å³). **Experimental scans used `chain=`** set to the author asym id from RCSB `core/polymer_entity` SIFTS UniProt mapping (first lexicographic chain when several map to the same accession); AlphaFold scans used the single model chain when present. AlphaFold coordinates were superimposed onto the mapped experimental chain using matched Cα atoms (residue index and name; chain labels differ between sources). The **primary metric** was the Euclidean distance between the rank-1 (largest-volume) cavity centroids in the superposed frame; lining agreement used the Jaccard index of lining residue indices. Uncertainty used percentile bootstrap resampling over proteins (5 000 replicates, seed 20261017) or Wilson intervals for proportions. A cavity is **geometry only** — not evidence of druggability, affinity or ligand binding.

## Results

The pre-registered confirmatory rule **was not met**: the 95% bootstrap CI for mean rank-1 centroid distance in the high–pLDDT stratum is not entirely below 5 Å. For the **25** proteins with rank-1 cavities on both structures, the mean centroid distance was **9.38 Å** (95% CI **4.33–15.59 Å**). The same mean applied to the high–pLDDT stratum because **0** of 25 usable proteins had rank-1 lining mean pLDDT below 70. **64.0%** of proteins (95% CI **44.52–79.75%**, n=25) placed rank-1 centroids within 5 Å. Median lining Jaccard overlap was **0.658** (95% CI **0.170–0.750**). Spearman correlation between lining pLDDT and centroid distance was **−0.282** (95% CI **−0.679–0.152**, n=25).

**Detection concordance:** **80.65%** of pairs (95% CI **63.72–90.81%**, n=31) had at least one cavity on both structures.

**Positive control:** on HIV-1 protease (PDB 1HSG), the rank-1 cavity centroid lay **0.517 Å** from the indinavir (MK1) centroid.

**Revision sanity check (haemoglobin β):** with the same chain restriction, rank-1 volumes were **192.0 Å³** (AlphaFold P68871) vs **187.0 Å³** (PDB 1HHO chain B); `chains_scanned` were `['A']` and `['B']` respectively.

## Sensitivity & triangulation

| Check | Result | Holds |
|-------|--------|-------|
| `min_psp` 7 vs 5 | Mean distance **8.89 Å** (CI **1.38–22.63**, n=7); 1HSG control **0.899 Å** | false |
| `plddt_min` 70 on AlphaFold pockets | Mean **9.38 Å** (CI **4.33–15.59**, n=25) | false |
| Resolution ≤ 2.5 Å vs > 2.5 Å | High-res mean **9.47 Å** (n=22); lower-res **8.73 Å** (n=3) | false |
| Both structures yield ≥1 cavity | **80.65%** of pairs (Wilson CI **63.72–90.81%**) | true |

Three of four pre-registered sensitivity checks did **not** hold for spatial metrics; only cavity-detection concordance held. Stricter burial (`min_psp` 7) and resolution strata remain underpowered on some arms.

## Limitations

Four of 35 cohort proteins failed at download, superposition or pocket detection. Three of four pre-registered sensitivity analyses did not hold for spatial metrics; only cavity-detection concordance held. Experimental pockets are one author chain per accession; homodimers with two SIFTS-mapped chains use a single chain. The cohort is small and parasite-focused. Only one conformation per structure was scored; cryptic pockets are invisible. We did not score chemistry or ligandability.

## Related work

Results sit alongside AlphaFold accuracy studies (Jumper et al., 2021; Yin et al., 2022) and binding-site prediction work (McGreig et al., 2022). Those papers emphasise global backbone accuracy and site prediction pipelines; this brief adds a direct geometric cavity comparison on parasite proteins with both structure types.

## What would change our mind

A confirmatory replication that pre-registers chain-matched scanning and still finds a mean rank-1 distance CI entirely below 5 Å in the high–pLDDT stratum would support pocket co-localisation. A **nearest-cavity** match (not rank-1 vs rank-1) that places most pairs within 5 Å would weaken strict rank-1 disagreement.

## Next steps

Pre-register nearest-neighbour cavity matching and volume-rank concordance on the same cohort; expand to human Swiss-Prot entries with both PDB and AlphaFold; compare cavities to ligand centroids where ligands are present in PDB.

## Revision notes

- **Cause:** The first run scanned every chain in crystallographic assemblies while AlphaFold models are monomers, manufacturing large centroid offsets and near-zero lining Jaccard (e.g. whole 1HHO dimer vs P68871 monomer).
- **Fix:** Map each accession to a PDB author chain via RCSB SIFTS polymer entities; pass `chain=` to `struct.pockets()` on experimental and AlphaFold structures; superimpose on the mapped chain only; report `chains_scanned` / `n_chains_scanned` in `result.json` (`data.pocket_scan_chains`).
- **Headline change:** Chain-matched scanning replaced whole-assembly experimental scans; the mean rank-1 centroid distance is now **9.38 Å** (95% CI **4.33–15.59 Å**), **64.0%** of proteins are within 5 Å, and median lining Jaccard is **0.658**. The pre-registered CI still crosses the 5 Å threshold, so the confirmatory decision rule remains not met.
- **Cohort:** **31** pairs completed chain-matched pocket scans; **0** dropped for missing SIFTS chain mapping.
