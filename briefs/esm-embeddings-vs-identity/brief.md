# ESM-2 embeddings do not beat alignment identity at recovering a similarity-derived family label in trypanosomatid drug targets

**Slug:** `esm-embeddings-vs-identity` · **Status:** completed · **Confidence:** 0.6 · **Countries:** AR, BO, BR, CL, CO, CR, EC, GT, HN, MX, NI, PA, PE, PY, SV, UY, VE

## Question

For ChEMBL single-protein drug targets of *Trypanosoma cruzi* and *Leishmania* spp., does cosine similarity
between mean-pooled ESM-2 embeddings separate same-family from different-family protein pairs better than
pairwise global-alignment sequence identity, measured as area under the ROC curve on one and the same pair
set?

The comparison is strictly about recovering a curated protein-family label — a label that UniProt curators
assign largely from sequence similarity, which is the qualifier the headline needs. Pooled-embedding cosine
is not homology and is not reported as such.

## Why it matters for Latin America

Embeddings from protein language models are now used routinely to transfer annotation and to prioritise
targets, on the assumption that they carry more than sequence similarity does. Chagas disease and the
leishmaniases are the diseases where that assumption would pay off most: their proteomes are sparsely
annotated, their target sets are small, and groups in the region often have neither the compute nor the
assay throughput to test a long candidate list. If an off-the-shelf embedding does not beat a pairwise
alignment on these proteomes, then the cheap, interpretable, decades-old baseline is the right default for
this setting, and the embedding has to earn its place rather than be assumed into it.

## Pre-registered hypothesis

Pre-registered in `prereg.json` before any analysis code was written (`preregistered: true`; the
pre-registration hash is stamped into `result.json.capsule.prereg_sha256`).

- **Hypothesis.** ESM-2 (`esm2_t12_35M_UR50D`) cosine similarity separates same-family from
  different-family pairs *strictly better* than global-alignment percent identity. Falsifiable form:
  `delta_auc = AUC(ESM-2 cosine) - AUC(percent identity) > 0` on the identical pair set.
- **Primary metric.** `delta_auc`, both AUCs computed over the same set of unordered protein pairs.
- **Null model.** The identity baseline itself: embeddings add nothing, so `delta_auc = 0`. A seeded
  permutation test that shuffles family labels across proteins gives the chance level for each AUC
  separately.
- **Decision rule.** The hypothesis is supported only if the 95% percentile bootstrap interval of
  `delta_auc`, resampling proteins with replacement (2000 resamples, seed 20261016), lies entirely above
  zero. An interval containing zero is reported as inconclusive on superiority; an interval entirely below
  zero means identity is the better family classifier.

## Data

- **ChEMBL target endpoint** (`target.json`, `target_type='SINGLE PROTEIN'`), queried once for each of 15
  pre-declared *T. cruzi* / *Leishmania* organism strings, because ChEMBL stores organism as free text and
  there is no queryable genus prefix. 48 single-protein targets. No bioactivity rows are used, so no
  `pchembl_value`, `assay_type` or target `confidence_score` filter applies here: the unit is target
  identity, not potency.
- **UniProtKB REST** (`uniprotkb/search` by accession, batched), for sequence, organism, the curated
  SIMILARITY family comment that supplies the primary family label, and three alternative label sources:
  EC numbers from the protein description, GO molecular-function cross-references, and Pfam
  cross-references. 7 of the 39 analysed proteins carry no EC number, 0 carry no GO molecular-function
  term and 0 carry no Pfam cross-reference.
- **ESM-2 weights** `esm2_t12_35M_UR50D` (480 dimensions) and `esm2_t30_150M_UR50D` (640 dimensions) via
  fair-esm on CPU, mean-pooled, 1022-residue limit.
- **BLOSUM62** via biotite `align_optimal` for the identity baseline.

Every API response is served from `data/cache/`, so a re-run replays identical inputs.

**Denominator and attrition.** Of the 48 ChEMBL component accessions, 0 failed to resolve in UniProt, 5
resolved to an entry that returned no sequence, and 4 carry no SIMILARITY family annotation. All are
excluded, leaving 39 proteins, 0 of them duplicate sequences. Those 39 proteins fall into 26 distinct
families whose size histogram is 19 families of 1 member, 2 of 2, 4 of 3 and 1 of 4; the largest family
has 4 members and only 4 proteins sit in a family of that size. Median sequence length is 451
residues and 0 proteins exceed the 1022-residue ESM-2 limit, so nothing was truncated in this run. The pair
set is all 741 unordered pairs, of which 20 are same-family positives.

This is a count of what medicinal chemists chose to assay and publish on these parasites, not of the
parasite proteomes.

## Method

Each pair is scored twice on exactly the same sequences: ESM-2 mean-pooled embedding cosine, and percent
identity from a BLOSUM62 global alignment (gap open −10, gap extend −1, terminal penalties off, identity
over the shorter sequence). Both scores are then evaluated as classifiers of the same-family label by ROC
AUC, so the two methods differ only in the score, never in the pair set or the labels.

No model is fitted here, so there is no train/test split: both scores are fixed functions of the sequences
and neither is tuned on these proteins. What would otherwise leak is the dependence between pairs that share
a protein, and that is handled by a cluster split at the protein level. Every interval comes from a
percentile bootstrap that resamples the 39 **proteins** with replacement and rebuilds their pairs inside
each resample (2000 resamples, seed 20261016), so a protein's pairs always travel together and are never
divided across a replicate. The method label stored in `result.json` reads "resampled by row" because each
row handed to the bootstrap is one protein. Pairs are the thing being classified but they are not the
independent unit, and an interval that resampled the 741 pairs directly would be fake precision on 39
proteins.

Analyses that restrict the pair set rather than the protein set — the within-genus check — apply a pair
mask inside each bootstrap replicate, so the same pair-eligibility rule holds in the point estimate and in
every resample.

The two scores are compared **paired**, not as two marginal intervals: they are evaluated on the same pairs
with the same labels, and within each bootstrap replicate both AUCs are recomputed on the same resampled
proteins, so the interval reported for `delta_auc` is an interval on the paired difference. Chance level
comes from a seeded permutation test, 1000 permutations, that shuffles family labels across proteins while
keeping the family-size profile.

## Results

**The pre-registered superiority hypothesis is not supported, and the point estimate runs the other way.**
`delta_auc = -0.048` (95% CI −0.1465 to 0.0042, n = 39 proteins over 741 pairs with 20 same-family
positives). The interval contains zero, so identity is not shown to be better either; what is ruled out is
the claim the brief set out to test, namely a clear embedding advantage.

Both scores are strong classifiers of family membership in absolute terms, which is the context the
difference has to be read in:

| score | AUC | 95% CI (protein bootstrap) | permutation p |
|---|---|---|---|
| ESM-2 `esm2_t12_35M_UR50D` cosine | 0.946 | 0.8481 to 0.9991 | 0.0010 |
| global-alignment percent identity | 0.994 | 0.9769 to 1.0000 | 0.0010 |

Both are far above the shuffled-label chance level (permutation p = 0.0010 for each, 1000 permutations), so
the finding is not that embeddings fail to see family structure. They see it well; they just do not see it
better than an alignment on this target set. `figures/roc.png` shows the two ROC curves, and
`figures/pairs.png` shows every pair scored on both axes: the same-family pairs that identity places near
the top of its range are the same pairs ESM-2 scores high, while a handful of same-family pairs with low
alignment identity are not rescued by the embedding.

## Sensitivity & triangulation

9 analyses are reported; 7 of them can bear on the headline, and the sign of `delta_auc` is unchanged in 5
of those 7. The two excluded from the count are named below with the reason: one could not be estimated at
all, and one is a restatement of the primary labels rather than a check on them. `figures/forest.png` draws
every estimable analysis with its interval.

- **Larger model** (`esm2_t30_150M_UR50D`, 640 dimensions, same pair set): **holds.**
  `delta_auc = -0.059` (95% CI −0.189 to 0.000), AUC 0.935 against 0.994 for identity. Scaling the model up
  by this one step does not reverse the direction.
- **Truncation** (drop proteins longer than 1022 residues): **holds.** No protein in this set exceeds the
  limit, so all 39 are retained and the estimate is unchanged, `delta_auc = -0.048` (95% CI −0.147 to
  0.004). This is a null check rather than a perturbation.
- **Cross-genus orthologue confound** (drop every *Trypanosoma* × *Leishmania* pair and pool what is left):
  **holds.** All 39 proteins are retained and the 391 within-genus pairs, 9 of them same-family, give
  `delta_auc = -0.086` (95% CI −0.250 to 0.000), with AUC 0.911 for ESM-2 against 0.996 for identity. The
  per-genus blocks agree with each other: *Leishmania* 25 proteins and 300 pairs, `delta_auc = -0.088`
  (95% CI −0.277 to 0.000); *Trypanosoma* 14 proteins and 91 pairs, `delta_auc = -0.084` (95% CI −0.330 to
  0.025). Removing the orthologue-rich cross-genus block widens the interval and moves the estimate further
  from zero, not towards it.
- **Family-size restriction, feasible version** (drop singleton families, keep families with at least 2
  analysed members): **holds.** 20 proteins in 7 families, 190 pairs of which 20 are same-family,
  `delta_auc = -0.034` (95% CI −0.093 to 0.005), AUC 0.962 against 0.996.
- **Triangulation 1, EC-reaction labels** (two proteins count as same-label if they share an EC
  sub-subclass, e.g. 1.8.1.12 and 1.8.1.- both map to 1.8.1): **does not hold, and this is the most
  informative check in the brief.** 32 of 39 proteins carry an EC number; the EC labels mark 19 pairs as
  same-label against 20 under the family label and disagree with the family label on 11 of 741 pairs, so
  unlike Pfam this is a genuinely different partition. Under it the ordering reverses:
  AUC 0.889 for ESM-2 against 0.843 for identity, `delta_auc = 0.046` (95% CI −0.086 to 0.224). Both scores
  are much worse at predicting the catalysed reaction than at predicting the family, and identity loses
  more than the embedding does. The interval spans zero, so this is not evidence that embeddings win; it is
  evidence that the direction of the primary estimate is tied to a ground truth built from sequence
  similarity.
- **Triangulation 2, GO molecular-function labels** (same-label if the two proteins share any GO
  molecular-function term): **holds.** All 39 proteins carry such a term; the labels mark 28 pairs as
  same-label and disagree with the family label on 16 of 741 pairs, because generic terms such as ATP
  binding link proteins across families. AUC 0.675 for ESM-2 against 0.818 for identity,
  `delta_auc = -0.143` (95% CI −0.304 to 0.031).
- **Pfam-domain labels:** reported but **not counted as evidence.** Shared Pfam membership agrees with the
  UniProt family label on 741 of 741 pairs — 20 Pfam-sharing pairs against 20 same-family pairs — and
  therefore reproduces the primary estimate exactly (`delta_auc = -0.048`, 95% CI −0.147 to 0.004, AUC
  0.946 against 0.994). A check that agrees on every pair cannot corroborate or falsify anything; it is a
  label-quality control and is excluded from the 5-of-7 count. Both reviewers were right that the first
  version of this brief counted it as a sensitivity that held.
- **Family-size restriction as pre-registered** (families with at least 4 members): **could not be
  evaluated**, and is likewise excluded from the count rather than scored. Only 1 family reaches 4 members,
  giving 4 proteins — too few for a pair set with both classes. The threshold was fixed in the
  pre-registration without a feasibility count, which is the mistake; the histogram is now published and
  the feasible version above replaces it.
- **Alignment-free baseline** (3-mer composition cosine instead of alignment identity): **does not hold.**
  Against the 3-mer control, ESM-2 is ahead: AUC 0.877 for the 3-mer score and `delta_auc = 0.068`
  (95% CI −0.045 to 0.220), a sign flip relative to the primary estimate, though that interval also spans
  zero. Embeddings beat a crude composition score and do not beat a real alignment.

Four deviations from the pre-registration are recorded in `result.json.prereg_deviations`: the planned
ChEMBL protein-classification label set was unavailable (the ChEMBL target endpoint does not inline
`protein_classifications`; the class list was empty for all 39 analysed proteins, and per-component lookups
were not affordable within the time budget given intermittent HTTP 500s), so the three label sets above
were substituted; the pre-registered family-size sensitivity could not be estimated; the within-genus
sensitivity, which the first version computed on the largest genus block only, now computes the
pre-registered pooled quantity; and the EC, GO and ≥2-member checks are post-hoc additions prompted by
review, labelled as such.

## Limitations

- The analysed set is 39 proteins and 741 pairs. The bootstrap intervals are correspondingly wide and the
  primary interval spans zero; this is a small-sample result about one target set, not a benchmark.
- 19 of 26 families have exactly one member, so most pairs are negatives and the 20 positives are
  concentrated in a few families. A single family can move either AUC.
- **The baseline is close to the labels' own construction rule.** UniProt family annotations are assigned by
  curators largely on the basis of sequence similarity, which gives alignment identity a structural
  advantage. The EC and GO label sets are the control for this, and they do disagree with the family label
  (on 11 and 16 of 741 pairs), but EC and GO annotations are themselves routinely transferred between
  homologues, so they reduce the circularity rather than removing it. Pfam removes none of it: it agrees on
  741 of 741 pairs. The headline should be read as "embeddings do not beat identity at reproducing a
  similarity-derived label on this target set", which is weaker than "embeddings carry no information
  beyond sequence similarity" — and the EC check, where the point estimate reverses, is the direct evidence
  that the stronger claim would be wrong.
- The EC and GO checks change only the ground truth, not the protein set or the scores, so they test
  robustness to the definition of "same family" and are not an out-of-sample replication. Their intervals
  are wide (−0.086 to 0.224 and −0.304 to 0.031) and neither excludes zero, so neither settles the
  direction.
- Mean pooling discards positional information, and the primary model has 35M parameters, 100–400× smaller
  than the models that published emergent-structure claims come from. Nothing here transfers beyond the one
  150M sensitivity run.
- No profile-HMM search (HMMER, Pfam scan) is available in `lib/`, so the only non-embedding homology
  baseline is pairwise alignment identity — weaker than a profile method, which would likely widen the gap
  in identity's favour rather than close it.
- No orthology source (OrthoDB, OMA, TriTrypDB) is available, so the cross-genus orthologue confound could
  only be handled by dropping cross-genus pairs wholesale instead of modelling orthology.
- ChEMBL target records are what was assayed and published; absence of a target here is not evidence that it
  is not druggable.

## Related work

- Meier, Rao, Verkuil, Liu et al. (2021), *Language models enable zero-shot prediction of the effects of
  mutations on protein function*. [10.1101/2021.07.09.450648](https://doi.org/10.1101/2021.07.09.450648) —
  the ESM line of work and the zero-shot transfer claim this brief tests on a parasite target set.
- Chowdhury, Bouatta, Biswas, Floristean et al. (2022), *Single-sequence protein structure prediction using
  a language model and deep learning*.
  [10.1038/s41587-022-01432-w](https://doi.org/10.1038/s41587-022-01432-w) — evidence that language-model
  representations carry structural information without alignments.
- Heinzinger, Weißenow, Gómez Sánchez, Henkel et al. (2024), *Bilingual language model for protein sequence
  and structure*. [10.1093/nargab/lqae150](https://doi.org/10.1093/nargab/lqae150) — embedding
  representations evaluated against sequence-similarity baselines.
- Liu, Wang, You, Xie et al. (2024), *PLMSearch: Protein language model powers accurate and fast sequence
  search for remote homology*. [10.1038/s41467-024-46808-5](https://doi.org/10.1038/s41467-024-46808-5) —
  the closest comparison: language-model search against alignment-based homology detection, where the
  reported advantage is concentrated in the remote-homology regime.
- Liu, Chen, Wang (2015), *Application of learning to rank to protein remote homology detection*.
  [10.1093/bioinformatics/btv413](https://doi.org/10.1093/bioinformatics/btv413) — pre-language-model
  baseline for the same family-recovery task.

PLMSearch locates the embedding advantage in remote homology, where alignment identity is weakest. The
target set here is the opposite regime: ChEMBL's trypanosomatid targets are well-studied, often
cross-genus orthologous enzymes whose family members are recognisable by alignment, which is a plausible
reason the advantage does not appear.

## What would change our mind

- A pair set with more positives and larger families: the primary interval spans zero, so a set with enough
  same-family pairs to tighten it could put `delta_auc` cleanly on either side.
- A label set not derived from sequence similarity — curated structural or mechanistic classes, or ligand
  overlap — would remove identity's structural advantage. We got part of the way: the EC-reaction labels
  disagree with the family labels on 11 of 741 pairs and reverse the point estimate to
  `delta_auc = 0.046` (95% CI −0.086 to 0.224). A fold-level (SCOP/CATH) or reaction-database label set on
  a set large enough to tighten that interval is the single highest-value follow-up, and it could move the
  headline. The Pfam label set did not help at all: it agreed with the family labels on 741 of 741 pairs.
- A remote-homology stratification: if the pairs with low alignment identity but shared family were isolated
  and ESM-2 beat identity on that subset, the pooled estimate would be the wrong summary. We could not test
  this here with 20 positives.
- A profile method (HMMER/Pfam scan) as the baseline, or a much larger model than 150M, could move the
  estimate in either direction; neither was available.

## Next steps

1. Repeat on a full trypanosomatid proteome rather than the ChEMBL target slice, where family sizes are
   large enough to stratify by alignment identity and to estimate the remote-homology subset separately.
2. Add a profile-HMM baseline to `lib/` and re-run, so the comparison is against the method a
   bioinformatician would actually use.
3. Score the same pairs with an orthology source (OrthoDB/TriTrypDB) to separate orthologue pairs from
   within-genus paralogue pairs, instead of discarding cross-genus pairs.
4. If the embedding advantage is real only in the remote regime, state it that way for target
   prioritisation: use alignments first, and reach for embeddings on the residue of candidates alignments
   leave unexplained.

## Revision notes

This is the revised version of the brief, after two reviewers scored it 7 and returned `revise`. The
analysis was re-run end to end (`analysis.py --out briefs/esm-embeddings-vs-identity`); every number below
comes from that run, and the primary estimate is numerically identical to the reviewed one
(`delta_auc = -0.048`, 95% CI −0.1465 to 0.0042), because the primary design did not change.

- **Triangulation is now a real second opinion (both reviewers, major).** The Pfam label set agreed with
  the UniProt family label on 741 of 741 pairs, so it restated the primary partition instead of testing it.
  Two label sets built from annotation of the catalysed reaction rather than of sequence family — EC
  sub-subclass and shared GO molecular-function term — were added; they disagree with the family label on
  11 and 16 of 741 pairs. Under EC labels the point estimate reverses (`delta_auc = 0.046`, 95% CI −0.086
  to 0.224). Pfam is retained as a label-quality control, explicitly not counted as evidence.
- **The within-genus sensitivity now computes the pre-registered quantity (both reviewers, major).** The
  first version evaluated the largest genus block only (*Leishmania*, 25 proteins) and silently dropped
  *Trypanosoma*. It now drops only the cross-genus pairs and pools all 391 within-genus pairs across both
  genera (`delta_auc = -0.086`, 95% CI −0.250 to 0.000), with the per-genus blocks reported as a
  breakdown. The earlier shortcut is now listed in `prereg_deviations`.
- **The robustness count no longer flatters itself.** The headline count was "4 of 6 sensitivities hold",
  which included the non-independent Pfam check and an unevaluable one. It is now 5 of 7 evidence-bearing
  analyses out of 9 reported, with the two excluded ones named and explained.
- **The infeasible family-size threshold is documented (both reviewers, minor).** The family-size histogram
  (19 families of 1, 2 of 2, 4 of 3, 1 of 4) is published in `result.json.data.counts`, and a feasible
  version of the check — families with at least 2 members, 20 proteins, `delta_auc = -0.034` (95% CI
  −0.093 to 0.005) — is reported next to the pre-registered one, which remains recorded as not evaluated.
- **The title and framing now carry the circularity qualifier (reviewer 2, minor):** the claim is about
  recovering a similarity-derived family label, not about family structure in general.
- **Unchanged by design.** The pre-registration was written before any analysis code and its hash still
  matches (`preregistered: true`); no decision rule, metric or hypothesis was altered after seeing results,
  and the post-hoc additions are labelled as post-hoc. Uncertainty remains a protein-cluster bootstrap
  rather than an iid interval over the 741 pairs. Confidence stays at 0.6: the robustness layer is more
  honest than it was, but the sample is still 39 proteins with 20 positives, and the EC check shows the
  direction of the estimate depends on how "same family" is defined.
