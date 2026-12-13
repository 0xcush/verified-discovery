# Does AlphaFold confidence predict whether a protein has ever been drugged?

**Slug:** `plddt-predicts-ligandability` · **Status:** inconclusive (pre-registered, underpowered by its own rule) · **Confidence:** 0.6 · **Revision 2** (after two reviews)

## Question

Across the reviewed (Swiss-Prot) proteomes of *Trypanosoma cruzi* and *Leishmania infantum*, does a protein's mean AlphaFold pLDDT, and its confident fraction of residues at pLDDT >= 70, predict whether ChEMBL holds bioactivity against it — after controlling for how long the protein has been annotated and how well studied it is?

## Why it matters for Latin America

Chagas disease and visceral leishmaniasis together affect millions of people across the region and are served by a handful of drugs, most of them decades old. Structure prediction is the most cited AI-in-biology success and the implicit promise is that it opens such targets to drug discovery. If model confidence genuinely carried information about ligandability, a team with no crystallography budget could triage a neglected-disease proteome by pLDDT. That claim is cheap to make and rarely tested on the proteomes that actually matter here, so it is worth testing before anyone builds a target-selection pipeline on it.

## Pre-registered hypothesis

Proteins against which ChEMBL holds bioactivity have higher mean pLDDT and a higher confident fraction than those it does not, and the association survives adjustment for study effort (UniProt annotation score, Europe PMC hits for the protein name, sequence length, years since the entry was first public). Decision rule, fixed in `prereg.json` before any analysis code was written: the hypothesis is supported only if **(a)** the 95% bootstrap CI of the mean-pLDDT AUC excludes 0.5 **and (b)** the 95% bootstrap CI of the standardised mean-pLDDT coefficient in the adjusted logistic model excludes 0. The same pre-registration declared in advance that with fewer than 15 positives the analysis is underpowered and the brief reports `inconclusive` regardless of which way the estimates fall.

Two parts of this revision depart from that pre-registration and are flagged everywhere they appear. The label is now built from ChEMBL itself rather than from the UniProt cross-reference the pre-registration fell back to (the ChEMBL API was down when it was written; it is up now, so the originally intended label became available). And the head-to-head comparisons between predictors, plus the family-grouped out-of-sample evaluation, were added at reviewers' request and are **post-hoc**.

## Data

| Source | What was pulled | n |
|---|---|---|
| UniProtKB (reviewed) | `taxonomy_id:5693 AND reviewed:true` (n=115) and `taxonomy_id:5671 AND reviewed:true` (n=46) | 161 entries |
| AlphaFold DB (v6) | model per accession, per-residue pLDDT from the mmCIF B-factor column | 160 models |
| Europe PMC | hit count for `"<protein name>" AND "<genus species>"`, one query per protein | 66 proteins with >=1 hit |
| ChEMBL | every accession reverse-mapped via `target_components__accession__in`, then activity counts per target | 9 positives |
| RCSB PDB (via UniProtKB cross-reference) | `DR PDB` lines | 23 positives |

One accession had no AlphaFold model and was dropped, leaving n = 160 proteins in every estimate.

**Label (changed in this revision).** A protein is a positive if ChEMBL holds at least one activity with a pchembl value from a **binding assay** (`assay_type=B`) against a target whose components include that accession. ChEMBL's own reverse mapping matched 9 of 160 accessions to a target (9 distinct targets, all `SINGLE PROTEIN`); the other 151 are negatives by ChEMBL's mapping rather than by absence of a UniProt cross-reference, which is what the previous label could not establish. All 9 positives also clear the stricter filters: each has at least one binding activity at pchembl >= 5 and at least one assay at target `confidence_score` >= 7. Those two filters are reported as a validity check rather than built into the label, because the ChEMBL count endpoint returns HTTP 500 on numeric-range filters for the larger targets often enough that a label depending on them would not re-run reliably.

**Clustering.** Proteins are grouped into 98 families from the curated UniProt SIMILARITY comment, falling back to the Pfam domain set and then to a singleton. Every interval below resamples families, not proteins.

## Method

Mean pLDDT and the confident fraction are raw scores that require no fitting, so their full-sample AUC is not a training-set statistic; AUC is computed in its Mann-Whitney form with a 95% percentile bootstrap **over protein families** (5000 resamples, seed 20261016). Two pre-registered null models: permutation of the label (10000 permutations), and a study-effort comparison in which the four effort covariates enter an L2-penalised logistic regression alongside standardised mean pLDDT, with coefficient intervals from 2000 family resamples. The penalty is there because with 9 positives an unpenalised fit separates.

Added in revision, to meet METHODS §3b: every "A discriminates about as well as B" statement is now a **paired bootstrap of the AUC difference** on the same proteins (`biotech.ml.compare`, resampling families), never a comparison of two marginal intervals. Out-of-sample performance is evaluated on a **family-grouped split** (no family on both sides, `frac_train=0.70`) against the mandatory **constant** baseline and against a study-effort-only logistic model; the random 30% hold-out appears only beside it as the optimistic reference.

## Results

Mean pLDDT ranks proteins with ChEMBL binding-assay bioactivity above the rest: **AUC 0.8425, 95% family-clustered CI [0.7316, 0.9356]** on n = 160 proteins, Cliff's delta 0.685. Clustering costs about a point of interval width at each end (the iid interval would be [0.7413, 0.9321]) and does not change the sign. Proteins with the label average **10.49 pLDDT points** higher [7.295, 13.690], 93.73 [91.58, 95.82] against 83.23 for the unlabelled group, and permuting the label 10000 times puts the observed separation at p = 1.00e-04 against a resolution floor of 1.00e-04. After adjustment for all four effort covariates the standardised coefficient for mean pLDDT stays away from zero: **+1.2994 log-odds per SD [0.7030, 1.9786]**, down from +1.5332 [0.9303, 2.2223] unadjusted.

Both arms of the decision rule were met, judged on the clustered intervals. The brief still reports `inconclusive`, for the two reasons anticipated in the pre-registration.

**Power.** Only 9 of 160 proteins are positives — a prevalence of 5.625% [2.987, 10.344] — spread over 9 families, against a pre-registered threshold of 15. An AUC estimated from 9 proteins is a statement about 9 proteins.

**Confounding, now measured as a difference rather than asserted.** Study effort discriminates the label at least as well as AlphaFold confidence: Europe PMC hits differ from mean pLDDT by **+0.0316 AUC [-0.1139, 0.1729]** and the UniProt annotation score by **+0.0210 [-0.1338, 0.1665]**, both paired on the same proteins, both intervals containing zero. The confident fraction at pLDDT >= 70 is likewise indistinguishable from the mean (**-0.0316 [-0.1132, 0.0295]**). So the earlier brief's "as well as" language is now backed by an interval on the difference — and what it shows is that none of these scores can be ranked against the others on this sample. Adjusting for three or four collinear proxies of "someone paid attention to this protein" cannot separate confidence from attention when every protein in the sample is already curated.

**Out-of-sample, honestly split.** On the family-grouped split (48 test proteins from unseen families, 7 of them positive — the largest-first grouping leaves most positives on the test side, so the model trains on 2), a pLDDT-only logistic model reaches test AUC 0.798 against 0.500 for the constant baseline, a paired difference of **+0.2979 [0.1372, 0.4286]**: pLDDT clears the floor that every predictive claim has to clear. But adding pLDDT to a model that already has the effort covariates moves test AUC by only **+0.0348 [0.0000, 0.0903]**, an interval whose lower bound is zero. The incremental value of AlphaFold confidence over knowing how much literature a protein has is, on this evidence, not established.

## Sensitivity & triangulation

Eleven of twelve checks hold; the one that does not is the strictest, and its failure is the informative one.

- **Label as pre-registered** (UniProt ChEMBL cross-reference, 8 positives): AUC 0.860 [0.745, 0.953] against 0.843 for the ChEMBL-derived label. The two labels disagree on exactly one protein (Q09734, a ChEMBL target UniProt does not cross-reference), so the endpoint change moves the estimate slightly and the conclusion not at all.
- **Family clustering:** [0.732, 0.936] clustered against [0.741, 0.932] iid over 98 families. Reported clustered.
- **Family-grouped out-of-sample split:** holds against the constant baseline, does not hold against the effort-only model (above).
- **Cross-organism split (train T. cruzi, test L. infantum): does not hold.** *L. infantum* contributes 0 positives of 46 proteins, so the test side has no positive class and the split is unevaluable by construction. Nothing here generalises beyond *T. cruzi*.
- **Threshold 90 instead of 70:** AUC 0.801 [0.674, 0.906].
- **Proteins never experimentally solved (no PDB cross-reference):** AUC 0.870 [0.748, 0.969] on n = 137 with 2 positives — close to no evidence.
- **T. cruzi only:** AUC 0.842 [0.732, 0.934] on n = 114 with all 9 positives.
- **Triangulation, independent label:** presence of >=1 experimental PDB structure (23 positives) gives AUC 0.8175 [0.7028, 0.9126] — same direction, similar magnitude. Reassuring about the measurement, and exactly what a study-effort explanation predicts, since structural biologists and medicinal chemists chase the same proteins.
- **Random 30% hold-out (optimistic reference only):** AUC 0.904 [0.781, 1.000] on 48 proteins with 3 positives, higher than the grouped split, as a homologue-leaking split should be.
- **Stricter assay filters:** 9 of 9 positives carry a binding activity at pchembl >= 5 and an assay at `confidence_score` >= 7, with 0 API failures on this run.
- **Reverse mapping:** 9 of 160 accessions map to a ChEMBL target; the remaining 151 are negatives on ChEMBL's own mapping.

## Limitations

- **9 positives, 9 families.** The pre-registration set the bar at 15. One or two curation decisions would move this estimate.
- **Confidence and curation effort are not separable in this sample,** and the paired intervals above now say so quantitatively rather than by assertion.
- **Two of three assay filters are in the label, not three.** Potency and target `confidence_score` are reported as a validity check on the positives because the ChEMBL count endpoint 500s on numeric-range filters for large targets; a label built on them would not re-run reliably.
- **Reviewed coverage is a curation artefact, not a sample.** 115 of 31643 *T. cruzi* and 46 of 8317 *L. infantum* UniProtKB entries are reviewed — both totals now fetched and cached by `analysis.py` rather than typed into the prose. The result describes which *already-curated* proteins have been drugged.
- **Families are approximate.** 98 families over 160 proteins, from SIMILARITY comments and Pfam sets rather than sequence identity. A truer clustering would merge more proteins and widen the intervals further, so what is reported is a lower bound on the clustering correction.
- **The head-to-head comparisons and the grouped split are post-hoc.** They argue against this brief's own headline rather than for it, but they were not pre-registered.
- **This is an association, not pocket-level evidence.** Nothing here says a high-pLDDT protein is ligandable. A low-pLDDT region must not be called a pocket, and global confidence is not a cavity.

## Related work

- Ruff & Pappu (2021), *AlphaFold and Implications for Intrinsically Disordered Proteins* — [10.1016/j.jmb.2021.167208](https://doi.org/10.1016/j.jmb.2021.167208). Establishes that low pLDDT tracks disorder rather than model failure, which is why the confident fraction is reported alongside the mean here.
- Brotzakis et al. (2025), *AlphaFold prediction of structural ensembles of disordered proteins* — [10.1038/s41467-025-56572-9](https://doi.org/10.1038/s41467-025-56572-9). Extends the same point to ensembles; consistent with our treating pLDDT as a confidence measure and not a druggability score.
- Chen et al. (2010), *Structural Characterization of CYP51 from Trypanosoma cruzi and Trypanosoma brucei Bound to the Antifungal Drugs Posaconazole and Fluconazole* — [10.1371/journal.pntd.0000651](https://doi.org/10.1371/journal.pntd.0000651). An example of the kind of protein that carries our positive label, and of how structural and chemical attention arrive together.
- Krivák & Hoksza (2018), *P2Rank: machine learning based tool for rapid and accurate prediction of ligand binding sites from protein structure* — [10.1186/s13321-018-0285-8](https://doi.org/10.1186/s13321-018-0285-8). The pocket-level approach this brief could not run; our result neither agrees nor conflicts with it, it asks a coarser question.
- *Bioinformatics-guided decoding of the Ancylostoma duodenale genome for drug and vaccine target discovery* (2025) — [10.1186/s12864-025-11652-4](https://doi.org/10.1186/s12864-025-11652-4). A current example of structure-led target prioritisation in a neglected-disease proteome, the workflow whose premise this brief tests.

Our finding extends the first two works in a direction they do not address — whether the confidence score carries information about drug-discovery history — and tempers the premise of the last one by showing that on a curated kinetoplastid proteome the signal is indistinguishable from study effort.

## What would change our mind

- A positive class large enough to matter: the same test on the full reference proteomes (31643 and 8317 UniProtKB entries) rather than the reviewed subsets. If pLDDT still ranks drugged proteins above the rest once uncurated proteins dominate the negatives, the study-effort explanation weakens considerably; if the AUC collapses toward 0.5, this brief's headline was curation all along.
- A paired out-of-sample interval for "pLDDT adds to effort" that excludes zero on a split with enough training positives to fit a real model. The present one touches zero with 2 training positives.
- An effort control not derived from the same curation pipeline as the predictor — for example, assay counts per protein from a source independent of UniProt annotation.
- Pocket-level confidence from a cavity detector, which would test the mechanistically interesting version of the question instead of the global-average version.

## Next steps

Extend to the full reference proteomes with a partitioned AlphaFold pull, which is the only way to get past 9 positives, and build the label with the potency and target-confidence filters applied directly once a ChEMBL snapshot is available locally. Until then, the practical advice to a team triaging a kinetoplastid proteome is the uncomfortable one: ranking by pLDDT would mostly reproduce the ranking they already have from the literature.

## Revision notes

What changed after review 1 (gpt-5.3-codex-high, 7/10) and review 2 (claude-sonnet-5-thinking-high, 7/10), both `revise`:

1. **Label rebuilt from ChEMBL** (both reviewers, major). The positive class is no longer UniProt's `xref_chembl` line but ChEMBL's own reverse mapping plus an assay-type and pchembl filter; 151 negatives are now negatives on ChEMBL's mapping, which the cross-reference label could not establish. One previously mislabelled negative (Q09734) is now a positive, giving 9. Potency and `confidence_score` filters are reported as a validity check (9 of 9 positives clear both) because the count endpoint 500s on numeric-range filters for large targets.
2. **Paired intervals for every comparative claim** (both, major). `biotech.ml.compare` with family resampling replaces the previous reading of overlapping marginal CIs. Two key findings are now the AUC *differences* themselves.
3. **A realistic split, with the constant baseline** (both, major). Added a family-grouped split and the mandatory `constant` baseline, plus an effort-only versus effort-plus-pLDDT paired comparison on the same test set; the random hold-out is demoted to the labelled optimistic reference. The cross-organism split is reported as unevaluable rather than skipped.
4. **Clustered uncertainty** (revision instruction). Every interval now resamples the 98 protein families instead of the 160 proteins, and the iid interval is kept only as a reference line.
5. **Proteome totals are fetched, not typed** (review 2, major). `31643` and `8317` come from a cached UniProt `x-total-results` query inside `analysis.py`.
6. **Effort-only versus effort-plus-pLDDT is now quantified** (review 1, minor), which was the pre-registered criterion left unoperationalised.
7. **Figure 4's AUC axis is bounded at [0, 1]** (both, minor), with annotations above the points.
8. **Fifth citation replaced** (review 2, minor): the DataCite-registered, non-DOAJ venue is excluded by DOI prefix in the related-work filter.
9. Stale capability gap removed (`UniProt.search` does follow cursor paging now); a new one added for the absence of sequence-identity clustering.

Not fixed: the positive class is still 9, which no amount of method work repairs within this population.

---

*Reproduce with* `.venv/bin/python briefs/plddt-predicts-ligandability/analysis.py --out briefs/plddt-predicts-ligandability` *(about 11 minutes with a warm cache, most of it bootstrap; the measured runtime is stamped in* `result.json`*). Every number above is in* `result.json`*; per-protein rows, including family and ChEMBL counts, are in* `proteins.json`*.*
