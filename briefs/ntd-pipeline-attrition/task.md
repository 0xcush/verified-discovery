# How far do antiparasitic compounds actually get?

**Slug:** `ntd-pipeline-attrition`

## Question
For compounds with reported activity against Trypanosoma cruzi or Leishmania spp. in ChEMBL, what is the distribution across max_phase (preclinical through approved), and how does that attrition profile compare with a pre-registered comparator target class with commercial interest?

## Why it matters
The claim that neglected-disease chemistry stalls before the clinic is widely asserted. Measuring the phase distribution against a commercial comparator shows whether the bottleneck is chemistry or development funding.

## Suggested data & approach
ChEMBL.activities(target_organism='Trypanosoma cruzi', pchembl_value__gte=6) and the same for Leishmania; map to molecule_chembl_id, then ChEMBL.molecule() for max_phase (batch via molecules(molecule_chembl_id__in=...) where possible, else partition). Comparator: a commercially-developed target class chosen and named in prereg.json. Phase distribution with multinomial CIs; bootstrap resampling by *assay/document*, not by row, because compounds cluster within papers. Sensitivity: pchembl >= 7; exclude promiscuous compounds via ChEMBL.promiscuity.

## Countries in scope
all

## Done when
- result.json passes the validator with status completed or inconclusive
- brief.md written with all required sections
- at least one sensitivity analysis
- uncertainty reported for every headline number
