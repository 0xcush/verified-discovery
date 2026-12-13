# Does ESM-2 entropy track missense variation in pharmacogenes?

**Status:** completed · **Confidence:** 0.38 · **Slug:** plm-entropy-vs-population-variation

## Question

Across a panel of pharmacogenes, does per-position ESM-2 entropy predict which residues carry observed missense variation in gnomAD, and does it beat solvent accessibility and position in the sequence?

## Why it matters for Latin America

Pharmacogenes set doses for medicines used across Latin America. gnomAD's admixed American label is a sample set, not a national population, and it is the group in this resource that overlaps Latin American ancestry. Zero-shot protein language models are being read as if model uncertainty marked sites that vary in people. That reading is only useful if the entropy ranks observed missense sites above a solvent-accessibility baseline and a positional baseline, on genes held out of the fit, with the allele-number gap between ancestry groups reported.

## Pre-registered hypothesis

Entropy from the masked ESM-2 distribution predicts residues that carry an observed gnomAD exome missense variant and beats the best of a constant classifier, relative solvent accessibility, relative position, and distance to the nearest terminus. The decision is the gene-clustered paired interval on the leave-one-gene-out AUC difference.

Decision met: false. The chosen baseline was rel_pos. Primary paired AUC difference -0.0029, interval [-0.016803, 0.011511] 95%, n = 5071 residues across 12 genes.

## Data

The panel is the 14 pharmacogenes named in the pre-registration. 14 resolved to one reviewed UniProt entry whose primary gene name matched the symbol. 2 exceeded the model length limit of 1022 and were not truncated. 0 genes were dropped because the wild-type rejection fraction exceeded 0.20. 0 genes failed the AlphaFold identity match. 12 genes and 5071 residues entered the estimate. Primary positives: 3829 residues with an exome missense allele count of at least 1 (prevalence 0.7551).

gnomAD dataset gnomad_r4, canonical transcript only. Exome rows and genome rows were not pooled in the primary label. Median exome allele number 1461317.5; median admixed American allele number 44676.0; median non-Finnish European allele number 1111813.0; median within-gene admixed-to-European allele-number ratio 0.0402, interval [0.040105, 0.040219] 95%, n = 12 genes. The reciprocal, non-Finnish European allele number over admixed American, is 24.8664, interval [24.864035, 24.934315] 95%. That ratio is nearly the same in every gene because it records the gnomAD sample sizes, which is why the interval is narrow.

## Method

Entropy is the Shannon entropy, in nats, of the ESM-2 masked distribution over the 20 standard residues at each UniProt position. It is a model-internal uncertainty, not an alignment conservation score and not a probability of pathogenicity. The model is the 35-million-parameter checkpoint. Library rejection rate 0.0000 (0 of 8113), interval [0.000000, 0.000473] 95%. A rejected row did not contribute a positive label. Accessibility is relative solvent accessibility: per-residue SASA from the same Shrake-Rupley call biotite uses inside the structure helper, on the AlphaFold monomer chain that was scanned, divided by the Tien theoretical maximum for that residue. A cavity was not scored and no druggability claim is made. Relative position is the fractional index along the chain. Terminus distance is the distance to the nearer end, divided by length.

The classifier is logistic regression from the fixed baseline set, fit separately on each single feature. The constant classifier, k-nearest neighbours, and gradient boosting are the other members of that set. Nonlinear models are references; the decision uses the logistic. Evaluation is leave-one-gene-out. Concatenating those folds means the constant classifier is not one probability: each held-out gene is scored with the prevalence of the other genes, so a gene whose own prevalence is high receives a lower score. That is why the constant AUC on the concatenated set is not one half, even though a single constant score would be. The best baseline is the candidate with the highest mean training-fold AUC, with ties kept at the first of accessibility, relative position, terminus distance, and constant. The test interval resamples genes, scoring both models on the same resample. A largest-first grouped split at training fraction 0.75 is a sensitivity because that assignment does not use the seed. A random split is reported only as the optimistic reference. The quantity that is bootstrapped is an AUC on residues, not a count of distinct items.

## Results

The pre-registered decision is not met when the interval includes 0 or the difference is negative. The primary paired difference is -0.0029 AUC ([-0.016803, 0.011511] 95%), entropy logistic versus rel_pos. Every concatenated leave-one-gene-out AUC is below 0.5. Entropy logistic AUC 0.3891 ([0.335288, 0.475413] 95%). Accessibility logistic AUC 0.3714 ([0.309553, 0.456480] 95%). Relative-position logistic AUC 0.3920 ([0.333823, 0.481102] 95%). Terminus logistic AUC 0.3521 ([0.306117, 0.434036] 95%). Constant AUC 0.3531 ([0.306085, 0.435525] 95%). A positive paired difference among these scores is a difference between two rankings that do not recover the label. It is not evidence that entropy finds variable residues.

Paired difference versus the constant baseline: 0.0360 ([0.019806, 0.056865] 95%). Versus accessibility: 0.0178 ([0.005428, 0.034916] 95%). Versus relative position: -0.0029 ([-0.016803, 0.011511] 95%). Versus terminus distance: 0.0370 ([0.020969, 0.063051] 95%).

Mean entropy on variable residues 1.9034 nats ([1.792425, 2.033461] 95%), n = 3829; on residues with no exome missense 1.8605 ([1.745868, 1.993806] 95%), n = 1242.

k-nearest-neighbour entropy AUC 0.4867; gradient-boosting entropy AUC 0.4449. Paired difference of gradient boosting minus the entropy logistic: 0.0557 ([0.002202, 0.086150] 95%).

## Sensitivity & triangulation

- AF floor 0.0001: a position is positive only when an exome missense allele frequency is at least 0.0001 Delta 0.0131, interval [-0.030665, 0.069798] 95%, positives 234. Entropy AUC 0.4022; baseline AUC 0.3891. Holds: false.
- Exclude singletons: a position is positive only when an exome missense allele count is at least 2 Delta 0.0082, interval [-0.006279, 0.026347] 95%, positives 2616. Entropy AUC 0.3912; baseline AUC 0.3830. Holds: false.
- Admixed American label: a position is positive only when the admixed American allele count is at least 1 Delta 0.0920, interval [0.044932, 0.109764] 95%, positives 856. Entropy AUC 0.4938; baseline AUC 0.4018. Holds: true.
- Any call set: a position is positive when either the exome or the genome call set has a matching missense allele count of at least 1 Delta 0.0107, interval [-0.001790, 0.027083] 95%, positives 3933. Entropy AUC 0.3747; baseline AUC 0.3640. Holds: false.
- Triangulation against UniProt natural-variant missense positions Delta -0.0006, interval [-0.021329, 0.020397] 95%, positives 271. Entropy AUC 0.3254; baseline AUC 0.3260. Holds: false.
- Drop residues with AlphaFold pLDDT below 70 Delta -0.0235, interval [-0.038118, -0.009081] 95%. Holds: false.
- Leave-one-gene influence: the primary comparison recomputed after omitting each gene 0 of 12 omissions have an interval entirely above 0 Holds: false.
- Largest-first grouped split at frac_train 0.75 Delta -0.0089, interval [-0.044560, 0.051377] 95%. Holds: false.
- Applicability domain: test residues whose entropy lies inside the training entropy range Delta -0.0024, interval [-0.015668, 0.011779] 95%. Holds: false.
- Optimistic random split, reported only beside the grouped evaluation and not as the primary Delta 0.0185, interval [-0.033402, 0.066386] 95%. Holds: false.

UniProt natural-variant positions are a second label, curated independently of the gnomAD pull used for the primary label, though the underlying literature overlaps. There is no second protein language model in this environment, so the entropy itself is not triangulated against another model. Confidence is capped for that reason.

## Limitations

- An absent gnomAD missense row is not evidence the residue was sequenced and found invariant. This client has no per-residue coverage track, so the negative class mixes invariant sites with sites that were not covered.
- The exome and genome call sets differ in allele number. The primary label uses exome rows only. Genome-only variants are a sensitivity. Pooling the call sets would mix two denominators.
- gnomAD admixed American is a genetic-ancestry sample set, not a Latin American national population. The allele-number ratio versus non-Finnish European is reported because rare missense variants are observed more readily in the larger group.
- The panel is a short list of pharmacogenes, not a sample of the proteome. Drug-metabolising genes can be under unusual selection, so a result here does not travel to an arbitrary human protein.
- The language model has 35 million parameters. Published masked-marginal benchmarks used models of 650 million parameters and larger. Entropy from this checkpoint is not those papers' entropy.
- Masked entropy is an uncalibrated uncertainty over residues. It is not a probability of pathogenicity, of a dosing phenotype, or of a variant being observed.
- Coordinates are UniProt canonical sequences joined to gnomAD canonical-transcript protein positions. The rejection rate is the measurement of that join. A gene above the pre-registered rejection fraction was dropped rather than realigned.
- Accessibility is computed on one AlphaFold monomer. It is not an experimental structure, not a pocket volume, and not a druggability score. Residues below pLDDT 70 remain in the primary set and are removed only in the pre-registered sensitivity.
- Leave-one-gene-out still trains on homologous cytochrome P450 enzymes when the held-out gene is another cytochrome P450. The grouped split is the stricter separation and is reported as a sensitivity. The random split leaks residues of the same gene and is not the estimate.
- About a dozen genes is a small number of clusters. The gene-clustered interval is wide because that is the information in the panel, and a percentile interval on so few clusters is itself noisy.
- The primary label is saturated: most residues carry at least one exome missense allele at allele count 1, so the negative class is small and enriched for whatever the exome happened not to see. An AUC below one half on that label means the score ranks the observed sites worse than a coin toss on the concatenated genes.
- The leave-one-gene-out constant score is the training prevalence, which moves in the opposite direction from the held-out gene's own prevalence. Its concatenated AUC is therefore not the AUC of one constant probability.
- OpenAlex citation check: 4 verified, 0 unchecked, 0 unverified.
- The primary interval does not lie entirely above 0, so the pre-registered decision is not met. Sensitivities are not interpreted as a rescue of that decision.

## Related work

- Zeming Lin, Halil Akin, Roshan Rao, Brian Hie (2023). Evolutionary-scale prediction of atomic-level protein structure with a language model. DOI `10.1126/science.ade2574`. Lin and colleagues introduce ESM-2, the model class used here. This brief scores the 35-million-parameter checkpoint, not the larger models in that paper.
- Joshua Meier, Roshan Rao, Robert Verkuil, Jason J. Liu (2021). Language models enable zero-shot prediction of the effects of mutations on protein function. DOI `10.1101/2021.07.09.450648`. Meier and colleagues define the masked-marginal score. Entropy here is the uncertainty of that masked distribution, not a probability of pathogenicity.
- Siwei Chen, Laurent C. Francioli, Julia K. Goodrich, Ryan L. Collins (2023). A genomic mutational constraint map using variation in 76,156 human genomes. DOI `10.1038/s41586-023-06045-0`. The gnomAD resource whose v4 exome and genome call sets supply the missense labels and the admixed American and non-Finnish European allele numbers.
- Castrense Savojardo, Matteo Manfredi, Pier Luigi Martelli, Rita Casadio (2021). Solvent Accessibility of Residues Undergoing Pathogenic Variations in Humans: From Protein Structures to Protein Sequences. DOI `10.3389/fmolb.2020.626363`. Savojardo and colleagues relate solvent accessibility to where human pathogenic substitutions fall, which is the structural baseline in this comparison.

## What would change our mind

An interval for the same leave-one-gene-out contrast on a panel that is not restricted to pharmacogenes, computed with a coverage-conditioned label so unsequenced sites are not called invariant, that lies entirely above 0 for the entropy logistic against accessibility, would support the claim this design did not treat as met unless the primary interval already does. A larger masked model, or a per-residue gnomAD coverage track, would change the estimate itself. A wild-type rejection fraction above the pre-registered drop threshold on the genes that were kept would withdraw them.

## Next steps

Repeat the contrast on a coverage mask, and on a model larger than the 35-million-parameter checkpoint, before any pharmacogenetic pipeline treats entropy as a substitute for observed variation in the admixed American sample.
