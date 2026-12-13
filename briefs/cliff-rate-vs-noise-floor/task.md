# How much of a published activity cliff is measurement noise?

**Slug:** `cliff-rate-vs-noise-floor`

## Question
At the conventional activity-cliff threshold (Morgan Tanimoto >= 0.8 and |delta pChEMBL| >= 1.0), what fraction of the measured cliff rate is attributable to experimental spread rather than chemistry — and does that fraction differ between target-based assays and whole-organism phenotypic assays of the kind that dominate Trypanosoma cruzi and Leishmania screening? State the cliff cut at which the measured rate first exceeds its own noise floor with a non-overlapping interval.

## Why it matters
Cliff and matched-pair shortlists decide which analogues a resource-limited laboratory actually orders, and a 1-log potency gap sits near ordinary assay noise. An earlier brief here (antiparasitic-activity-cliffs) reported T. cruzi 15.13% [11.94, 18.90] against a human kinase comparator at 13.74% [11.61, 15.99] and could not say whether either exceeded noise, because no noise floor existed; it named that absence as its own capability gap. The floor now exists and a first panel measurement puts the same-compound within-assay rate at 10.62% [9.05, 12.30] and the inter-laboratory rate at 24.25% [22.20, 26.29] on six human targets. Whether that transfers to phenotypic parasite screens is unknown and is the question. If the cliff cut has to move, every cliff-based shortlist in neglected-disease discovery moves with it.

## Suggested data & approach
Use `from biotech import replicates` (replicate_groups -> replicate_pairs -> noise_floor / false_cliff_rate / cliff_cut_curve) and `from biotech import chem` (activity_cliffs, matched_pairs). Read the replicates module docstring in full first: it documents six traps it defends against, and the largest changes the answer by 2.73x.

Pre-register: (a) the target panel, naming each ChEMBL target id, with a target-based arm and a phenotypic arm (T. cruzi CHEMBL368 and a Leishmania target are the obvious phenotypic choices; pick target-based comparators with enough repeated measurements, which you must check first with a feasibility count); (b) the primary estimand as the CONTRAST between the cliff rate and the noise floor measured on the same assays, not the raw rate; (c) the decision rule, e.g. the contrast's 95% clustered-bootstrap interval excludes zero; (d) the cut sweep you will report.

Three things that will decide whether this brief is any good. First, match the stratum to how your pairs are formed: same-assay cliff pairs belong against the within_assay floor, not the inter-laboratory one — using the wrong stratum is the easiest way to get a large, wrong answer. Second, measure the floor on YOUR OWN targets; do not inherit the six-human-target panel figure, and report how the two differ, because that difference is itself a result. Third, pairs are not independent observations — one molecule joins many pairs — so pass the per-pair cluster key to stats.bootstrap_ci(..., cluster=...) for every interval, including the contrast.

Triangulate the phenotypic arm against PubChem with `from biotech import screening`, which carries inactive outcomes ChEMBL does not. Report the duplicate-deposition effect (drop_potential_duplicates True vs False) as a named sensitivity entry, since it is the largest single methodological choice available to you. Do NOT subtract a floor from any individual pair or measurement: the floor bounds a false-positive rate across a set and nothing else.

ADDED 2026-10-17 after the cliff machinery was audited, and it bears directly on your primary estimand.
`biotech.chem.activity_cliffs` counts an IDENTICAL-STRUCTURE pair as a cliff, because two records of the
same compound satisfy "Tanimoto >= threshold and |delta pChEMBL| >= threshold" exactly. On a
four-molecule panel holding one duplicated acid 1.5 log apart it reported cliff_fraction 1.0 — a rate
of 100% from a pair of measurements with no structural difference between them at all. The module now
reports `n_identical_pairs`, `n_identical_cliffs`, `n_duplicate_smiles`,
`n_cliffs_excluding_identical` and `cliff_fraction_excluding_identical` beside the headline, and
`empty_reason` when nothing clears the similarity threshold (cliff_fraction is NaN then, and NaN passes
every comparison silently).

So your contamination has three distinguishable layers and they are not the same number:
  (a) identical structures recorded twice — not chemistry at all, and `n_identical_cliffs` counts them;
  (b) same-compound replicates within one assay — the within_assay floor, 10.62% [9.05, 12.30];
  (c) genuine analogue pairs whose potency difference is inside measurement spread.
Report (a) as a count and exclude it, measure (b) on your own assays, and only then estimate (c).
A cliff rate that has not had (a) removed is not a cliff rate.

Also: `bio.chembl` now reports truncation per pull. `activities_with_assay` returns `info["truncated"]`
and `ChEMBL.truncation_report()` gives the history — `self.truncated` describes only the LAST paged
pull, so a capped activity pull used to be invisible once the assays were joined. If any of your pulls
hits `max_records`, say so beside the count: a count of what you asked for is not a count of what exists.


ADDED 2026-10-17, second note: your phenotypic arm can be the ORGANISM rather than one target, and it
should be. `bio.chembl.ChEMBL.activities_for_assay_organism("Trypanosoma cruzi")` reaches every
activity whose ASSAY was performed on the parasite, which `activities(assay_organism=...)` cannot --
an activity row does not carry that field, so the filter has nothing to match and the client raises.
Measured on ChEMBL 36: 4,384 T. cruzi assays, 1,309 of them carrying pchembl-bearing activity, 44,248
activities, 41,866 functional against 2,382 binding.

Three consequences for your pre-registration.

First, CHEMBL368 is a target and the organism is not. If you keep a single-target phenotypic arm, say
why, and report what the organism-wide set would have contributed; the noise floor is a property of how
a measurement is made, and a floor estimated on one target's assays is a floor for that target's
laboratories.

Second, do not filter on `confidence_score >= 8`. It discards 11,259 of the 44,248 rows -- 25.4% of
everything measured on the parasite -- because a whole-organism screen is legitimately unassigned
(10,654 rows at 1, 605 at 0). `target_organism` is no substitute either: on a 50-assay slice, 97 of 334
rows are Homo sapiens and 44 have no target organism, since an assay performed on the parasite can have
its activity assigned elsewhere. The method returns the assay-type, confidence and target-organism
histograms so you can report the cut you chose and what it cost, which is the sensitivity entry this
question needs.

Third, read `info["truncated"]`, `info["assay_truncated"]` and `info["n_activity_batches_capped"]`. The
first version of the 25.4% above was measured as 47.6% because one activity batch hit its record cap and
the dropped rows were disproportionately high-confidence -- a capped pull does not bias a proportion
neutrally, it biases it by whatever the archive's ordering correlates with. `n_activities` is a lower
bound whenever a batch capped, and a rate over it is a rate over a prefix.


## Countries in scope
all LATAM

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
