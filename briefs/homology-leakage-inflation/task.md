# How much does homology leakage inflate protein-target model performance?

**Slug:** `homology-leakage-inflation`

## Question
For ChEMBL single-protein targets with enough activity data, how much higher is measured model performance under a random train/test split than under a split that keeps sequence-similar proteins together, and does the inflation grow with the identity threshold used to define the groups?

## Why it matters
Papers reporting target-prediction performance routinely use random splits. If the inflation is large, published numbers describe memorised homology rather than generalisation, and a Latin American group deciding whether to trust a published model needs the size of that gap. This is measurable here with no new data at all.

## Suggested data & approach
Pull ChEMBL activities for single-protein human targets with >=50 pchembl-valued records. Featurise ligands with biotech.chem fingerprints and targets with biotech.embed. Build cluster labels with cluster.cluster_sequences at thresholds 0.8, 0.5, 0.4 and 0.3 (note: at 0.30 nothing can be prefiltered, so report n_skipped). Evaluate the same model under ml.random_split and ml.grouped_split via ml.evaluate_matrix, always with ml.baselines including constant. Primary metric: the DIFFERENCE in metric between random and grouped, with a paired bootstrap interval from ml.compare resampling clusters. Decision rule: 95% CI of the difference excludes 0. Sensitivity: metric choice, threshold, minimum records per target, and a time_split as a third regime.

## Countries in scope
all LATAM

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
