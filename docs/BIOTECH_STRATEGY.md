# How this system should do biotech research

Written 2026-10-16, when the program moved from biodiversity to biotech. This is the reasoning behind
the question backlog and the worker contract, based on probing every candidate data source from this machine.

## 1. The constraint that decides everything: no wet lab

An autonomous agent can run computation, not experiments. So the system cannot discover a drug. What it can
do is **narrow the search space for people who do have labs**, and **measure the structure of the field**
well enough to redirect effort. Every question in the backlog is chosen to produce an output a bench
scientist, a funder, or a health ministry can act on without first repeating the analysis.

Three question classes pass that test:

| Class | What a brief produces | Who acts on it |
|---|---|---|
| **A. Landscape & equity** | where trials, pipelines and research capacity actually are, with gaps quantified | funders, ministries, WHO/PAHO programmes |
| **B. Target & compound informatics** | which targets are tractable, which scaffolds are real vs artefacts, where structural coverage is missing | medicinal chemists, structural biologists |
| **C. Genomic representation & pharmacogenomics** | how badly reference data misrepresents regional populations, and the clinical consequence | clinical genetics labs, regulators |

## 2. Why Latin America is the right frame for biotech, not a constraint

The region concentrates diseases with large burden and almost no commercial pipeline. Chagas disease
(*Trypanosoma cruzi*) has roughly 6-7 million infections and two drugs, both from the 1970s, both with
serious tolerability problems. Cutaneous and visceral leishmaniasis, dengue, and soil-transmitted
helminths are similar: high burden, thin pipeline, strong public-data footprint. At the same time,
admixed Latin American populations are among the most underrepresented in the genomic reference data that
variant interpretation and polygenic scores depend on, which makes precision medicine systematically less
accurate there. Both facts are measurable with open data, and both are actionable.

## 3. Data sources confirmed working from this machine (no credentials, 2026-10-16)

| Source | Endpoint | What it is good for |
|---|---|---|
| ChEMBL | `www.ebi.ac.uk/chembl/api/data` | bioactivity, targets, approved drugs, assay metadata |
| ClinicalTrials.gov v2 | `clinicaltrials.gov/api/v2` | 607k studies, full location/sponsor/phase fields |
| Open Targets | `api.platform.opentargets.org/api/v4/graphql` (POST) | target-disease association evidence |
| UniProt | `rest.uniprot.org` | proteomes, protein annotation, cross-references |
| AlphaFold DB | `alphafold.ebi.ac.uk/api` | predicted structures + per-residue confidence |
| RCSB PDB | `data.rcsb.org/rest/v1` | experimental structures |
| PubChem | `pubchem.ncbi.nlm.nih.gov/rest/pug` | compound properties, synonyms |
| gnomAD | `gnomad.broadinstitute.org/api` (GraphQL) | allele frequencies by ancestry, incl. admixed American |
| GWAS Catalog v2 | `www.ebi.ac.uk/gwas/api/v2` | study ancestry, associations |
| Europe PMC | `www.ebi.ac.uk/europepmc/webservices/rest` | literature, full-text search |
| OpenAlex | `api.openalex.org` | bibliometrics, institutions, verified DOIs |
| openFDA | `api.fda.gov` | drug labels, adverse events |
| LOTUS | `lotus.naturalproducts.net/api` | natural products and their source organisms |
| WHO GHO | `ghoapi.azureedge.net/api` | burden and health-system indicators |

Not usable today: GWAS Catalog summary-statistics REST (410, retired), PatentsView (needs a key),
COCONUT (endpoint moved), WHO ICTRP (no public API). Patent landscape work is therefore out of scope
until a key is provided.

## 4. The methodological traps specific to biotech data

These are the mistakes that make a computational biotech result wrong, and the worker contract requires
controlling for each one that applies:

- **Bioactivity is not comparable across assays.** ChEMBL mixes binding and functional assays, organisms,
  and units. Use `pchembl_value`, filter on `assay_type` and `confidence_score`, and never pool IC50 with
  Ki without saying so.
- **Frequent hitters and assay artefacts.** Compounds active against everything are usually aggregators or
  redox-cyclers, not leads. Flag promiscuity (actives across many unrelated targets) before calling a
  scaffold promising.
- **Publication and registration bias.** ChEMBL holds what was published; negative results are missing.
  ClinicalTrials.gov holds what was registered; registration is uneven by country and era, so a count of
  trials is a count of registrations.
- **Activity cliffs.** Near-identical structures can differ by orders of magnitude in potency, so
  structure-activity conclusions from small sets are fragile.
- **Ancestry labels are coarse and sometimes wrong.** gnomAD "admixed American" is not "Latin American",
  and GWAS Catalog ancestry strings are free-text-ish. Say what the label actually means.
- **Reference bias.** Variant interpretation pipelines are built on European-ancestry data; an apparent
  excess of "variants of uncertain significance" in a population can be an artefact of who was sequenced.
- **Structure confidence.** AlphaFold pLDDT below ~70 means the region is probably disordered or wrong;
  never treat a low-confidence pocket as druggable.
- **Target identity.** UniProt accessions, ChEMBL target IDs and gene symbols do not map one-to-one.
  Resolve identifiers explicitly and report how many failed to map.

## 5. Validation strategy: triangulate across independent sources

A single database can be systematically wrong. The standard here is that a headline claim should be
checked against a second, independently-produced source wherever one exists: a ChEMBL activity trend
against Europe PMC publication counts; a trial-geography claim against WHO burden data; a genomic
representation claim against GWAS Catalog ancestry fields as well as gnomAD sample composition. Where no
second source exists, the brief says so and the confidence is capped accordingly.

## 6. Scope guard

The system works only with **public, aggregate, de-identified data**, and only toward therapeutics,
diagnostics, public-health measurement and research-capacity analysis. It does not design, select for, or
describe routes to enhanced pathogen function, toxins, or any other harm-capable biological agent; it does
not work with patient-level records; and it does not produce laboratory protocols. Questions that would
require any of those are rejected at the planning stage.

## 7. What changes in the protocol versus the biodiversity phase

The protocol (pre-registration, rubric review by two model families, from-scratch replication) carries over
unchanged. Three additions: identifier resolution must be reported with failure counts; every bioactivity
analysis states its assay filters; and the cross-source triangulation above becomes a reviewer rubric item
under data validity.

## 8. The fourth question class: auditing the AI methods themselves

Added 2026-10-16, once the compute layer could support it. Classes A-C ask questions *about* biotech.
There is a fourth class that this system is unusually well placed to ask, because it has the methods
installed, a deterministic verifier that will not let it flatter itself, and no commercial interest in
the answer: **does the AI method actually work on the data this region has?**

The literature on AI for biology reports performance almost entirely on well-resourced targets, large
curated benchmarks, and European-ancestry reference panels. Whether those numbers transfer to
kinetoplastid proteomes, to neglected-disease chemistry with a few hundred compounds from two screening
campaigns, or to admixed populations is a separate empirical question that is rarely asked and is
directly answerable here. A negative result in this class is as useful as a positive one and is more
likely: it tells a regional programme not to spend on a capability that will not transfer.

Four worked examples now in the backlog or published:

| Question | The AI claim under test | What the honest design requires |
|---|---|---|
| `esm-embeddings-vs-identity` | protein language model embeddings group proteins better than sequence identity | the same pair set for both scores, an interval on the *difference* — it did not beat identity |
| `plddt-predicts-ligandability` | structure-prediction confidence indicates druggability | a study-effort control; raw Europe PMC hit count predicted equally well |
| `scaffold-split-ai-premium` | machine learning predicts potency on neglected-disease chemistry | a Bemis-Murcko split, a constant baseline, and a paired interval |
| `plm-variant-ancestry-bias` | zero-shot variant effect scores transfer across populations | frequency matching and an honest account of gnomAD's sample-size asymmetry |

Three rules make this class worth doing rather than merely contrarian.

1. **Test the claim as its proponents state it**, at its strongest, with the model and settings they
   would use, and say plainly where this environment is weaker than theirs — a 35M-parameter language
   model is not ESM-1v, and benchmarking it is not a refutation of ESM-1v.
2. **The baseline is the finding.** Most of the value is in what the simple method achieves: sequence
   identity, a linear model, a study-effort count, predicting the training mean. METHODS.md §3b makes
   the constant baseline mandatory for exactly this reason.
3. **Separate "does not transfer here" from "does not work".** A method can be real and still fail on a
   266-protein neglected-disease proteome or a 5,000-allele cohort. Say which claim the evidence supports.


## 9. Measuring the evidence base itself, not just the biology

Two sources added on 2026-10-17 make a question class available that this project could not ask before:
how much *evidence* exists for a neglected disease, measured rather than asserted.

**Interaction evidence is unevenly distributed per protein — which is not the same as a gap between
organisms.** STRING reports a combined confidence that fuses experiments, curated databases,
co-expression, genomic context and text-mining. All 200 of human TP53's top partners clear a curated-only
(experiments + databases) score of 0.4; of the 87 partners STRING offers for *Trypanosoma cruzi*
cruzipain, **7** do, and the highest-ranked have no experimental support at all.

That contrast is real and reproducible, and it was tempting to write it up as the inequity this project
exists to quantify. It does not survive a panel. The brief `ntd-interaction-evidence-gap` ran the same
measurement, same threshold, over 47 human and 25 *T. cruzi* proteins and found mean curated fractions of
about 47% and 48% — a difference of -1.8 percentage points whose 95% interval spans zero, reported as
inconclusive. TP53 and cruzipain are outliers in opposite directions, and two proteins chosen by hand are
a hypothesis, not a result.

The usable guidance is therefore narrower and more practical: **curated coverage varies enough per protein
that it must be measured for the panel actually in use**, and a brief that excludes text-mining has to
report how many edges survived rather than assuming enough did.

It is also a trap. Several briefs here treat literature effort as the confounder they are controlling
for; using a text-mining-inclusive network inside such a brief smuggles the confounder back in as the
measurement. Use `CURATED_CHANNELS`, report how many edges survive, and if too few survive say that the
question cannot be answered for that organism rather than quietly falling back to the combined score.

**Sequencing archives make regional capacity measurable, with one hard denominator.** ENA's `country`
field gives submission counts per country and taxon: for *T. cruzi* read runs, Brazil 316, Colombia 159,
Bolivia 158, Peru 142, Ecuador 84, Argentina 25, down to single records for several countries. These are
counts of what was **submitted to a public archive**, not of what was sequenced, and submission practice
differs by country, institution and era. Do not reach for NCBI free-text search as the primary source
here: country names are species names, and NCBI Assembly returns Chile 1110 against Brazil 157 because
of chilli peppers. ENA's structured field is the measurement; NCBI is at best a caveated triangulation.
