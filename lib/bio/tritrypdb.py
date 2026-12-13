"""TriTrypDB / VEuPathDB: parasite gene identifiers and knock-down phenotype evidence.

Two bases, because the one you want is keyed and the one that works is a substitute:

* ``https://tritrypdb.org/tritrypdb/service`` — the VEuPathDB WDK service. **Metadata is public;
  every data endpoint requires an API key.** Measured 2026-10-17 from this machine, no credentials:
  ``GET /record-types`` 200 (24 record types), ``GET /record-types/gene`` 200 (277,598 bytes, 143
  attributes, 65 tables), ``GET /`` 200 (``projectId`` TriTrypDB, ``buildNumber`` **71**,
  ``releaseDate`` **20 August 2026**), ``GET /users/current`` 200 (``isGuest: true``) — but
  ``POST /record-types/gene/records``, ``POST /record-types/gene/searches/<name>/reports/standard``,
  ``GET /record-types/gene/searches/GenesByTaxonGene`` and ``GET /ontologies`` all return **HTTP 401**
  with the body ``"Valid API Key required for this endpoint."``. ``GET`` on the records route returns
  405, not 401, so the route exists and it is the request that is rejected, not the path. The same 401
  comes back from ``w1.tritrypdb.org`` and from ``orthomcl.org``; the old bulk file trees
  (``/common/downloads/...``) now answer 404, ``ftp.veupathdb.org`` does not resolve and
  ``static-content.veupathdb.org`` answers 403. **So: no gene record, no PhenotypeScore table and no
  OrthologsLite table can be pulled from here without a registered key.** `TriTrypDB.access()` reports
  that measurement, `gene()`, `phenotype_evidence()` and `orthologue_group()` raise
  `ApiKeyRequired` rather than returning an empty structure that would read as a biological negative,
  and they send a documented WDK body as soon as a key is configured (``api_key=`` or
  ``$VEUPATHDB_API_KEY``). That request path has never returned 200 here, and is labelled unverified
  everywhere it appears.

* ``https://rest.uniprot.org`` — the public substitute this module actually delivers, through
  UniProt's ``VEuPathDB`` cross-references (``TriTrypDB:Tb927.10.6940``) and its curated
  ``DISRUPTION PHENOTYPE`` comments. `TriTrypIds` is that surface.

What the substitute does and does not carry (all counts measured 2026-10-17, UniProt release served
live, ``x-total-results``):

================================================  =======  ========  ============  ==================
organism_id                                       entries  reviewed  VEuPathDB xr  disruption pheno.
================================================  =======  ========  ============  ==================
185431 *T. brucei brucei* TREU927                    8,596       119         7,174                 58
353153 *T. cruzi* CL Brener                         19,246        58         1,140                  2
5693 *T. cruzi* (species-level entries)              2,263         -         1,283                  0
5661 *Leishmania donovani*                           8,887        41         8,825                  4
================================================  =======  ========  ============  ==================

(The ``scientificName`` of each taxon is read live by `organism_coverage()`; 5661 is *Leishmania
donovani*, not the genus. The 5661 row was measured 2026-10-17.)

**58 genes is the whole public T. brucei phenotype set, and 2 is the whole T. cruzi CL Brener one.**
Worse for Chagas work: both of those two CL Brener entries (Q4D9P2, Q4E409) carry **no VEuPathDB
cross-reference at all**, so the number of *T. cruzi* TriTrypDB **gene ids** with phenotype evidence
reachable this way is **zero** — they are addressable only by UniProt accession. Genome-wide RIT-seq
essentiality is not in it either. Any brief that wants genome-scale essentiality for a trypanosomatid
needs the keyed TriTrypDB service or the primary publications; this module cannot substitute for
either, and says so rather than returning a confident zero.

Traps, each found by probing and each defended here:

1. **"Never tested" is not "not essential".** 58 of 8,596 *T. brucei* entries (0.67%) and 2 of 19,246
   *T. cruzi* CL Brener entries (0.010%) carry a curated disruption phenotype; 119 and 58 entries
   respectively are reviewed at all, so silence is overwhelmingly *uncurated*, not negative.
   `phenotype_evidence()` therefore returns a three-valued ``status`` —
   ``phenotype_recorded`` / ``no_phenotype_curated`` / ``gene_id_not_cross_referenced`` — sets
   ``tested`` to ``True`` or ``None`` and **never** to ``False``, exposes no boolean essentiality
   field at all, and returns ``annotations: None`` (not ``[]``) when nothing was curated, so a caller
   that reaches for ``len(r["annotations"])`` without reading ``status`` raises a TypeError instead of
   silently counting zero evidence as evidence of dispensability.

2. **The obvious spelling of the cross-reference database is wrong and fails silently.**
   ``xref:tritrypdb-Tb927.10.6940`` returns **HTTP 200 with 0 results**; so does
   ``xref:veupath-Tb927.10.6940`` and ``database:tritrypdb AND organism_id:185431``. The working forms
   are ``xref:veupathdb-Tb927.10.6940`` (1 hit) and ``database:veupathdb`` (7,174 hits for 185431).
   A typo is indistinguishable from "this parasite gene has no protein entry", so every zero-hit
   answer here is only returned *after* a cached control query for `XREF_CONTROL_GENE` has proved the
   query form still works; if the control also comes back empty, this module raises.

3. **An unknown UniProt query parameter is ignored; an unknown query field is not.**
   ``&nonsense_param=zzz`` on a search for ``organism_id:185431`` returns HTTP 200 and the full
   unfiltered 8,596 (the ChEMBL/NCBI/InterPro dropped-filter defect again), while
   ``cc_nonsense_field:*`` is a clean HTTP 400 and ``fields=not_a_field`` is a clean HTTP 400. So the
   dangerous direction is a silently-dropped *parameter*, and the gene id a lookup returns is checked
   against the gene id that was asked for (``n_discarded_not_matching``).

4. **Which *T. cruzi* taxon you query decides whether the mapping is 1:1 or 10:1.** Gene ids are
   strain-scoped (``TcCLB.*`` CL Brener, ``Tb927.*`` TREU927; ``TcBrA4``, ``TCSYLVIO``, ``BCY84``,
   ``C4B63``, ``C3747``, ``TcG``, ``TCDM``, ``TcCL`` also observed). For ``organism_id:353153``
   (CL Brener) the 1,140 cross-referenced accessions carry 1,153 ``TcCLB`` gene ids, **98.9% exactly
   one each**, max 2, no gene id shared between accessions, and exactly one strain prefix per entry.
   For the species-level ``organism_id:5693`` the 1,283 cross-referenced accessions carry 7,726
   distinct gene ids — **mean 10.15, median 11, max 57 gene ids per accession, spanning a mean of 8.73
   and up to 12 distinct strain prefixes**, only 3.8% one-to-one, and 2,188 of those gene ids (28.3%)
   map back to more than one accession. *T. brucei* 185431 is in between: 7,174 accessions, 7,624 gene
   ids, 94.8% one-to-one, max 15. A per-accession "the TriTrypDB gene" does not exist for the
   species-level *T. cruzi* entries, so `genes_by_accession()` returns a **list** per accession with
   its ``strain_prefix``, plus ``n_multi_mapped`` and ``max_gene_ids_per_accession``, and never picks
   one for you. Worked example: cruzipain (P28593) carries 13 TriTrypDB gene ids across 12 strain
   prefixes (``TcCLB``, ``TcCL``, ``TcBrA4``, ``TcG``, ``TcYC6``, ``TCSYLVIO``, ``TCDM``, ``BCY84``,
   ``C3747``, ``C4B63``, ``ECC02``, ``Tc``). Picking the first would be picking a strain at random.
   `phenotype_evidence(accession=...)` honours the same rule: it reports ``gene_ids`` (plus
   ``n_gene_ids``, ``strain_prefixes``, ``gene_id_ambiguous``) and sets ``gene_id`` to **None** unless
   exactly one id exists, because two of the reviewed *T. brucei* phenotype entries carry both the
   current id and the old alternate-assembly one (Q57X81 -> ``Tb11.v5.0150`` + ``Tb927.7.4650``,
   Q57ZI5 -> ``Tb11.v5.0184`` + ``Tb927.7.5040``) and the alphabetically first is the obsolete one.

5. **Identifier mapping is lossy in both directions, and the loss is the number to report.** 1,422 of
   8,596 *T. brucei* entries (16.5%) and 18,106 of 19,246 *T. cruzi* CL Brener entries (**94.1%**)
   carry no VEuPathDB cross-reference at all; 3 of the 58 phenotype-bearing *T. brucei* entries have
   no parasite gene id. `genes_by_accession()` splits a miss four ways — ``no_veupathdb_xref`` (entry
   exists, no cross-reference), ``accession_not_in_uniprot`` (direct fetch 404s),
   ``accession_inactive_merged`` / ``accession_inactive_demerged`` / ``accession_inactive``, and
   ``invalid_accession_format`` (rejected before the call, because UniProt answers a malformed
   accession with HTTP 400 and would otherwise kill the whole batch). The inactive split matters: a
   withdrawn accession is served as an ``entryType: "Inactive"`` stub **under the accession you asked
   for**, carrying no cross-references, so a client that does not read ``entryType`` invents a mapping
   absence out of a dead entry — P02023 is DEMERGED into P68872/P68873/P68871, and P68871 does carry a
   VEuPathDB cross-reference (``HostDB:ENSG00000244734``). The successors are reported in
   ``inactive_by_accession`` and never collapsed to one. A well-formed but
   nonexistent accession returns 200 with 0 results, which is why the split needs the direct
   fetch rather than the search alone. That fetch is an HTTP 404, which `bio.http.Cached` cannot
   cache, so the absent verdict is recorded in ``data/cache/tritrypdb/absent_accessions.json`` and a
   re-run of the same analysis makes no live call for it.

6. **Phenotype rows are clustered by source publication, and one row cites several publications.**
   The 58 *T. brucei* annotations carry 89 PubMed evidence rows over **57 distinct PMIDs**, and one
   paper (PMID 19043568) backs 6 of them. Because ``pubmed`` is a *list*, no single element of it is
   "the paper": on the five-gene panel all five rows cite 19043568, yet their first PMIDs are three
   different papers, so ``cluster=[r["pubmed"][0] for r in rows]`` claims ``n_units: 3`` for one
   experiment. `pubmed_clusters()` therefore groups rows into connected components over shared PMIDs
   and `phenotype_panel()` puts that label on every row as ``pubmed_cluster`` (``cluster_field``
   names it): pass ``cluster=[r["pubmed_cluster"] for r in rows]`` to
   ``stats.bootstrap_ci(..., cluster=...)`` and quote ``n_pubmed_clusters`` (1 on that panel, and
   never more than ``n_rows``) as the independent-unit count. ``n_distinct_pmids_cited`` (7 there) is
   a citation count, not a cluster count. A gene can also contribute several rows, so ``requested``
   is the right cluster for a per-gene statistic and is on every row too.

7. **The ``VEuPathDB`` cross-reference is not TriTrypDB.** It is one UniProt database name shared by
   every VEuPathDB project, and the project lives inside the id string: ``TriTrypDB:Tb927.10.6940``,
   but also ``HostDB:ENSG00000244734`` (haemoglobin beta P68871 carries exactly that) and
   ``PlasmoDB:PF3D7_API04500``. ``database:veupathdb`` matches **73,514 human entries** and 5,364
   *P. falciparum* 3D7 entries. So a client that reads this cross-reference without splitting on the
   project prefix will hand a brief a human Ensembl gene id as a parasite gene id. Everything here
   filters on ``project="TriTrypDB"`` by default and counts what it dropped as
   ``n_other_project_xrefs``, with ``only_other_veupathdb_project`` as its own mapping reason **in
   both directions**: ``accessions_for_gene("PF3D7_0709000")`` (9 PlasmoDB entries) and
   ``accessions_for_gene("ENSG00000244734")`` (5 HostDB entries) report that reason and name the
   projects, rather than "not cross-referenced", and those exact matches no longer inflate
   ``n_discarded_not_matching``, which counts only entries that do not carry the id at all (the
   dropped-parameter defence of trap 3). A gene id is also never truncated at a colon: only
   ``TriTrypDB:``-qualified or bare ids are accepted, and anything else — ``None``, a query fragment
   like ``"Tb927.10.6940 OR organism_id:9606"`` — is ``invalid_gene_id_format`` reported under the
   string that was passed, not an answer about the text after the colon.

8. **Gene ids change between releases**, and the two sides of this module are versioned separately:
   `provenance()` carries the TriTrypDB ``build_number``/``release_date`` read live from the service
   root (71 / 20 August 2026) and the UniProt call log, so a brief can state both.

9. **A taxon id that does not exist is not an organism with no data, and the dangerous direction is
   the one with a huge count.** ``organism_id:0`` — what a lookup that failed to a ``0`` default
   sends — answers HTTP 200 with ``x-total-results`` **335,391,332** (so does ``organism_id:00``),
   while ``organism_id:0 AND reviewed:true`` and ``organism_id:0 AND cc_disruption_phenotype:*`` both
   answer 0: a nonexistent taxon with a hard zero phenotype fraction over a 335M denominator.
   All of UniProtKB is **150,006,383** entries (query ``*``, measured 2026-10-17 by this client and
   by ``curl``; ``x-uniprot-release`` **2026_03**, released 02 September 2026), so that count is
   arithmetically impossible and the filter was dropped. `organism_coverage()` therefore resolves
   every id against ``taxonomy/<id>.json`` **before** believing any count (0 and 99999999 are both
   404s), checks ``n_entries`` against the size of the database and each sub-count against
   ``n_entries``, withholds all four counts unless they survive, and reports ``frac_*`` as ``None``
   unless ``status == "measured"``. **Validate a taxon id before passing it; a 0 is now refused
   rather than measured.**

10. **A capped pull is not a count.** `UniProt.search` stops at its ``max_records`` and sets
    ``truncated``; the reverse lookup asks for `GENE_HITS_CAP` (500) rows, and a capped lookup used to
    report ``n_accessions: 500`` with no signal anywhere in the result. ``truncated`` is now carried by
    `accessions_for_gene`, `phenotype_evidence`, `phenotype_panel` (as ``truncated`` /
    ``n_truncated_lookups``) and `genes_by_accession` (``n_truncated_blocks``), and counted in
    `provenance()`. Measured headroom, 2026-10-17: the most accessions any one TriTrypDB gene id maps
    to is **26** (``BCY84_02439``, across the 7,726 gene ids on species-level *T. cruzi* entries;
    2,188 of those ids map to more than one accession), against **2** for *T. brucei* TREU927 (7,624
    ids, 30 of them multi-accession) and **1** for CL Brener (1,153 ids) — so real data sits 19x below
    the cap and a ``truncated: True`` means something changed, not that a gene is popular.
"""
import json
import os
import re
from datetime import datetime, timezone

from . import CACHE
from .http import Cached
from .targets import UniProt

TRITRYP_BASE = "https://tritrypdb.org/tritrypdb/service"
UNIPROT_BASE = "https://rest.uniprot.org"

# The UniProt cross-reference database that carries TriTrypDB gene ids. `tritrypdb` and `veupath`
# both return HTTP 200 with zero hits (trap 2), so this name is not a caller-supplied parameter.
XREF_DB = "veupathdb"
XREF_DB_NAME = "VEuPathDB"          # as it appears in `uniProtKBCrossReferences[].database`
# The project prefix inside the xref id. The same UniProt database name serves HostDB (73,514 human
# entries), PlasmoDB and the rest, so the project is a filter, not a decoration (trap 7).
PROJECT = "TriTrypDB"
# A gene id known to be cross-referenced (Q38AR6, T. brucei TREU927 dipeptidyl-peptidase 8-like).
# Used as the control that distinguishes "no mapping" from "the xref query form stopped working".
XREF_CONTROL_GENE = "Tb927.10.6940"
# An organism_id known to carry entries (8,596 for T. brucei TREU927). `organism_coverage()` uses it
# the same way: a zero is only reported once a query known to return rows still returns them.
COVERAGE_CONTROL_ORGANISM = 185431
# A taxon known to resolve, used to prove the taxonomy endpoint works before believing a 404 from it.
TAXON_CONTROL = 185431
# The whole of UniProtKB, measured 2026-10-17 as `x-total-results` for query `*` (size=0), on
# UniProt release 2026_03 (02 September 2026) — it moves with the release, hence the live guard. Any
# `organism_id:<id>` total above this is arithmetically impossible, which is how a silently-dropped
# organism filter is caught: `organism_id:0` answers HTTP 200 with 335,391,332 (trap 9). The guard in
# `organism_coverage()` re-measures this live rather than trusting the constant, which is here so a
# brief can quote the denominator without a call.
UNIPROTKB_TOTAL_MEASURED = 150_006_383
# `UniProt.search` caps a result set and sets `self.truncated`; `_gene_hits_detail` asks for this
# many rows. Measured headroom, 2026-10-17: the most accessions any single TriTrypDB gene id maps to
# is 26 (BCY84_02439, over the 7,726 gene ids on species-level T. cruzi entries), 2 for T. brucei
# TREU927 and 1 for CL Brener — so real data is 19x below the cap, and the cap is still reported.
GENE_HITS_CAP = 500
MAX_ACCESSIONS_PER_GENE_ID_MEASURED = 26

# Gene record tables on the keyed service that carry the evidence this module cannot reach without a
# key. Read live from GET /record-types/gene on 2026-10-17 (65 tables); these are the relevant ones.
PHENOTYPE_TABLES = ("PhenotypeScore", "Phenotype", "PhenotypeGraphs", "PhenotypeGraphsDataTable",
                    "EdaPhenotypeDatasets", "EdaPhenotypeGraphsDataTable")
ORTHOLOGY_TABLES = ("Orthologs", "OrthologsLite")

# Strain attribution verified from the `organism.scientificName` of the entries carrying the prefix.
# The other prefixes in trap 4 were observed but not individually attributed to a strain, so they are
# returned as a raw `strain_prefix` and not named here.
VERIFIED_STRAIN_PREFIXES = {
    "TcCLB": "Trypanosoma cruzi (strain CL Brener)",
    "Tb927": "Trypanosoma brucei brucei (strain 927/4 GUTat10.1)",
}

# Measured denominators, for a brief that needs to name one without re-pulling (see module docstring).
ORGANISM_IDS = {
    "T. brucei TREU927": 185431,
    "T. cruzi CL Brener": 353153,
    "T. cruzi (species-level)": 5693,
}

# UniProt accession grammar. A malformed accession is HTTP 400 and would abort a whole batch, so the
# format is checked before the call and reported as its own failure reason.
ACCESSION_RE = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")
# Gene ids are alphanumeric with dots/underscores/hyphens; anything else is not a TriTrypDB gene id.
GENE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{2,}$")
# A VEuPathDB project prefix is a bare alphanumeric token (`TriTrypDB`, `PlasmoDB`, `HostDB`). Anything
# else in front of a colon is not a project, so the whole string is malformed rather than foreign: an
# id must never be truncated at a colon and the remainder answered about (``Tb927.10.6940 OR
# organism_id:9606`` is not a question about gene ``9606``).
PROJECT_RE = re.compile(r"^[A-Za-z][A-Za-z0-9]*$")

PHENOTYPE_SOURCE = ("UniProtKB curated DISRUPTION PHENOTYPE comments "
                    "(not the TriTrypDB PhenotypeScore/Phenotype tables, which are behind an API key)")


class ApiKeyRequired(RuntimeError):
    """Raised instead of returning an empty record when a VEuPathDB data endpoint needs a key.

    An empty gene record and a 401 are not the same answer, and a brief must never be able to confuse
    them. Carries the probe that measured the requirement.
    """

    def __init__(self, probe):
        self.probe = probe
        super().__init__(
            f"{probe.get('message', 'VEuPathDB data endpoint requires an API key')} "
            f"(probe: {probe.get('method')} {probe.get('probe_url')} -> HTTP {probe.get('http_status')}; "
            f"measured {probe.get('probed_at')}). Set api_key= or $VEUPATHDB_API_KEY. "
            "No record is returned, because 'keyed' is not 'absent'.")


def split_xref_id(xref_id):
    """``"TriTrypDB:Tb927.10.6940"`` -> ``("TriTrypDB", "Tb927.10.6940")``.

    An id with no colon is returned as ``(None, id)``: the project is what distinguishes a parasite
    gene id from the HostDB human gene id that shares this cross-reference database (trap 7), so a
    missing project is reported rather than assumed.
    """
    s = str(xref_id).strip()
    if ":" in s:
        project, _, gid = s.partition(":")
        return project or None, gid
    return None, s


def strain_prefix(gene_id):
    """The strain-scoped prefix of a TriTrypDB gene id, e.g. ``TcCLB.506885.70`` -> ``TcCLB``.

    Gene ids do not cross strains: of the 1,153 ``TcCLB`` ids on *T. cruzi* CL Brener entries, every
    one carries that prefix and no other prefix appears. The prefix is everything before the first
    dot or underscore, which is the form every observed id family uses — ``Tb927.10.6940``,
    ``TcCLB.506885.70``, ``BCY84_10688``, ``C4B63_14g241``, ``TCSYLVIO_003477``.
    """
    _, gid = split_xref_id(gene_id)
    return re.split(r"[._]", gid, maxsplit=1)[0]


def parse_gene_id(gene_id, project=PROJECT):
    """``(gene_id_or_passed_string, reason_or_None)`` for a caller-supplied gene id.

    The one place either half of this module turns a caller's string into a gene id, because the
    first repair pass fixed `TriTrypIds` and left `TriTrypDB.gene()` on a bare
    ``str(gene_id).strip()``: ``gene(None)`` built a WDK request for the literal gene id ``"None"``
    and reported ``strain_prefix: "None"``, and ``gene("TriTrypDB:Tb927.10.6940")`` — this project's
    own prefix — was rejected as a malformed id.

    Accepts a bare id (``Tb927.10.6940``) or one qualified with `project`. **Nothing is truncated and
    nothing is invented.** An id qualified with another VEuPathDB project gets reason
    ``only_other_veupathdb_project``; anything else — ``None``, ``""``, a non-string, a query fragment
    like ``"Tb927.10.6940 OR organism_id:9606"``, a second colon — gets ``invalid_gene_id_format``,
    and the value returned beside it is **the object the caller passed**, not a cleaned-up version of
    it and never the tail after a colon.
    """
    if gene_id is None:
        return None, "invalid_gene_id_format"
    s = str(gene_id).strip()
    project_asked, gid = split_xref_id(s)
    if project_asked is not None and not PROJECT_RE.match(project_asked):
        return gene_id, "invalid_gene_id_format"
    if not GENE_ID_RE.match(gid):
        return gene_id, "invalid_gene_id_format"
    if project_asked is not None and project_asked.lower() != project.lower():
        return gid, "only_other_veupathdb_project"
    return gid, None


def inactive_detail(entry):
    """``None`` for a live UniProt entry, or what killed an inactive one.

    Returns ``{"entry_type", "reason_type", "merge_demerge_to": [...], "reason"}``. UniProt serves a
    withdrawn accession as an **Inactive stub under the accession you asked for** — measured for
    P02023, which comes back (in the search row *and* the direct fetch) as ``entryType: "Inactive"``
    with ``inactiveReason {"inactiveReasonType": "DEMERGED", "mergeDemergeTo": ["P68872", "P68873",
    "P68871"]}``. The stub carries no cross-references, so a client that does not read ``entryType``
    reports it as "this entry exists and has no TriTrypDB gene id" — a mapping absence invented out of
    a dead accession, when the live successor P68871 does carry a VEuPathDB cross-reference
    (HostDB's). ``reason`` is
    ``accession_inactive_merged`` (one successor), ``accession_inactive_demerged`` (several, and this
    module never picks one of them) or ``accession_inactive`` for anything else, including DELETED.

    The single-successor MERGED branch has a live case, measured 2026-10-17: ``A4GX73`` (a secondary
    accession of P68871) comes back from the **search** as ``entryType: "Inactive"`` with
    ``{"inactiveReasonType": "MERGED", "mergeDemergeTo": ["P68871"]}``, while the **direct fetch**
    ``uniprotkb/A4GX73.json`` silently serves P68871's live reviewed entry under
    ``primaryAccession: "P68871"``. The two routes disagree about which accession you are holding, and
    the search row is the one that says it is dead — which is why `genes_by_accession` reads
    ``entryType`` on whichever record it got and records the successor in ``resolved_to`` either way.
    """
    if (entry or {}).get("entryType") != "Inactive" and not (entry or {}).get("inactiveReason"):
        return None
    ir = (entry or {}).get("inactiveReason") or {}
    rtype = ir.get("inactiveReasonType")
    targets = [str(t).upper() for t in (ir.get("mergeDemergeTo") or [])]
    reason = ("accession_inactive_merged" if rtype == "MERGED" and len(targets) == 1 else
              "accession_inactive_demerged" if rtype == "DEMERGED" else "accession_inactive")
    return {"entry_type": (entry or {}).get("entryType"), "reason_type": rtype,
            "merge_demerge_to": targets, "reason": reason}


def pubmed_clusters(rows):
    """Cluster labels for phenotype rows that share a source publication, one label per row.

    A row cites **several** PMIDs, so "the publication" is not a single value and the obvious recipe
    ``[r["pubmed"][0] for r in rows]`` is wrong in the dangerous direction: the five-gene *T. brucei*
    panel (Tb927.4.5180, Tb927.11.2880, Tb927.6.4820, Tb927.11.14840, Tb927.11.8220) is five rows that
    **all** cite PMID 19043568, but their sorted first PMIDs are 17940067 / 18545648 / 18545648 /
    18545648 / 16436376, which `stats.bootstrap_ci` reads as ``n_units: 3`` — three experiments' worth
    of independence claimed for one, and an interval too narrow by that factor.

    Rows are therefore grouped into connected components over shared PMIDs and labelled by the lowest
    PMID in the component, so the number of distinct labels is **at most** the number of rows by
    construction. On that panel every row gets the single label ``16436376`` (``n_units: 1``). A row
    citing no PMID is its own cluster, labelled ``unpublished:<index>``, because it shares evidence
    with nothing. Components are coarser than "one paper per row" whenever papers overlap, which is
    the conservative direction: it never claims independence the evidence does not have.
    """
    rows = list(rows)
    parent = list(range(len(rows)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    seen = {}
    for i, r in enumerate(rows):
        for p in (r.get("pubmed") or []):
            if p in seen:
                a, b = find(seen[p]), find(i)
                if a != b:
                    parent[max(a, b)] = min(a, b)
            else:
                seen[p] = i
    members = {}
    for i in range(len(rows)):
        members.setdefault(find(i), []).append(i)
    labels = [None] * len(rows)
    for root, idx in members.items():
        pmids = sorted({p for i in idx for p in (rows[i].get("pubmed") or [])})
        for i in idx:
            labels[i] = pmids[0] if pmids else f"unpublished:{i}"
    return labels


class TriTrypDB:
    """The VEuPathDB WDK service for TriTrypDB: public metadata, keyed data.

    Every method that only needs metadata works with no credentials and is disk-cached. Every method
    that needs a gene record raises `ApiKeyRequired` unless a key is configured, and the measurement
    behind that refusal is available from `access()`.
    """

    def __init__(self, project="TriTrypDB", base=TRITRYP_BASE, api_key=None, sleep=0.3):
        self.project = project
        # Resolve the key **before** building the HTTP client. `$VEUPATHDB_API_KEY` used to set
        # `self.api_key` (so `_require_key()` passed) while the header was taken from the constructor
        # argument alone, so the documented environment path sent an unkeyed POST and surfaced the 401
        # as a bare RuntimeError instead of `ApiKeyRequired` — the one contract this class has.
        self.api_key = api_key or os.environ.get("VEUPATHDB_API_KEY") or None
        self.c = Cached("tritrypdb", base, sleep=sleep,
                        headers=({"Auth-Key": self.api_key} if self.api_key else None))
        self._probe_file = CACHE / "tritrypdb" / "access_probe.json"

    # ------------------------------------------------------------------ public metadata
    def service_info(self):
        """Service root: project id, WDK build number and release date. Public, no key.

        Verified live: ``projectId`` TriTrypDB, ``buildNumber`` 71, ``releaseDate`` 20 August 2026.
        Gene ids change between builds, so this is what a brief should quote as the release.
        """
        d = self.c.get("") or {}
        return {"project_id": d.get("projectId"), "build_number": d.get("buildNumber"),
                "release_date": d.get("releaseDate"), "display_name": d.get("displayName"),
                "description": d.get("description"), "base": self.c.base}

    def record_types(self):
        """The record types the service exposes (24 observed, including ``gene`` and ``organism``)."""
        return list(self.c.get("record-types") or [])

    def _gene_record_type(self):
        return self.c.get("record-types/gene") or {}

    def gene_attributes(self):
        """``{attribute_name: displayName}`` for the gene record type (143 observed). Public.

        This is the catalogue of what a keyed ``records`` POST could ask for — ``product``,
        ``organism``, ``strain``, ``ncbi_tax_id``, ``orthomcl_name``, ``ortholog_number``,
        ``external_db_version`` — and it is readable without a key, which is how
        `gene()`'s attribute list was built without ever seeing a 200 from that endpoint.
        """
        return {a["name"]: a.get("displayName") for a in self._gene_record_type().get("attributes", [])}

    def gene_tables(self):
        """``{table_name: displayName}`` for the gene record type (65 observed). Public.

        Contains the tables this module cannot reach: ``PhenotypeScore`` ("Phenotype Scores"),
        ``Phenotype``, ``PhenotypeGraphs`` ("High Throughput Phenotype Graphs"), ``Orthologs`` and
        ``OrthologsLite`` ("Orthologs and Paralogs within VEuPathDB"). Their presence here is the
        evidence that the data exists and the 401 is an access limit, not an absence.
        """
        return {t["name"]: t.get("displayName") for t in self._gene_record_type().get("tables", [])}

    def evidence_tables_behind_key(self):
        """The phenotype/orthology tables that exist on the gene record type but need a key.

        Returns ``{"phenotype": {...}, "orthology": {...}, "n_tables_total": int}`` using the live
        table catalogue, so this reports what the service says today rather than a frozen list.
        """
        tables = self.gene_tables()
        return {"phenotype": {k: tables[k] for k in PHENOTYPE_TABLES if k in tables},
                "orthology": {k: tables[k] for k in ORTHOLOGY_TABLES if k in tables},
                "n_tables_total": len(tables)}

    # ------------------------------------------------------------------ access measurement
    def access(self, refresh=False):
        """Measure, once, whether the data endpoints accept an unkeyed request.

        Returns ``{"metadata_public": bool, "data_requires_api_key": bool, "http_status": int,
        "message": str, "probe_url": str, "method": "POST", "api_key_configured": bool,
        "probed_at": iso8601, "from_cache": bool}``.

        The probe is a real ``POST /record-types/gene/records`` for `XREF_CONTROL_GENE`. A 401 cannot
        be cached by the shared HTTP layer (it raises), so the measurement is written to
        ``data/cache/tritrypdb/access_probe.json`` and replayed from there, which keeps a replication
        offline and deterministic. `refresh=True` re-probes.
        """
        if not refresh and self._probe_file.exists():
            d = json.loads(self._probe_file.read_text())
            d["from_cache"] = True
            d["api_key_configured"] = bool(self.api_key)
            return d
        path = "record-types/gene/records"
        url = f"{self.c.base}/{path}"
        out = {"metadata_public": bool(self.record_types()), "probe_url": url, "method": "POST",
               "probed_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
               "api_key_configured": bool(self.api_key), "from_cache": False}
        try:
            body = self.c.post(path, self._records_body(XREF_CONTROL_GENE, ["primary_key"]))
            out.update({"http_status": 200, "data_requires_api_key": False,
                        "message": "data endpoint answered without a key",
                        "n_records": len(body.get("records", [])) if isinstance(body, dict) else None})
        except RuntimeError as e:
            m = re.search(r"-> HTTP (\d+): (.*)", str(e), re.S)
            status = int(m.group(1)) if m else None
            msg = (m.group(2).strip().splitlines() or [""])[0] if m else str(e)[:200]
            out.update({"http_status": status, "data_requires_api_key": status in (401, 403),
                        "message": msg})
        self._probe_file.parent.mkdir(parents=True, exist_ok=True)
        self._probe_file.write_text(json.dumps(out, indent=1))
        return out

    def _require_key(self):
        if self.api_key:
            return
        raise ApiKeyRequired(self.access())

    def _post_records(self, body):
        """POST the records route, turning a rejected key back into `ApiKeyRequired`.

        A key the service refuses is still "keyed, not absent": without this, a configured-but-invalid
        key reached the caller as an opaque ``RuntimeError('... -> HTTP 401 ...')`` that a brief's
        try/except could swallow into an empty record, which is exactly what this class exists to
        prevent. Any other status is re-raised untouched.
        """
        try:
            return self.c.post("record-types/gene/records", body)
        except RuntimeError as e:
            m = re.search(r"-> HTTP (\d+): (.*)", str(e), re.S)
            status = int(m.group(1)) if m else None
            if status not in (401, 403):
                raise
            msg = (m.group(2).strip().splitlines() or [""])[0] if m else str(e)[:200]
            raise ApiKeyRequired({
                "metadata_public": True, "data_requires_api_key": True, "http_status": status,
                "message": msg, "probe_url": f"{self.c.base}/record-types/gene/records",
                "method": "POST", "api_key_configured": bool(self.api_key), "from_cache": False,
                "probed_at": datetime.now(timezone.utc).isoformat(timespec="seconds")}) from e

    # ------------------------------------------------------------------ keyed data surface
    def _records_body(self, gene_id, attributes, tables=()):
        """The WDK ``records`` POST body this client sends.

        Shape taken from the public record-type metadata (``primaryKeyColumnRefs ==
        ["source_id", "project_id"]``, ``recordIdAttributeName == "primary_key"``) and **not**
        confirmed against a 200 response: every POST to this route from this machine returned 401.
        Documented here so the day a key exists, the request that was attempted is on the record.
        """
        return {"attributes": list(attributes), "tables": list(tables),
                "primaryKey": [{"name": "source_id", "value": str(gene_id)},
                               {"name": "project_id", "value": self.project}]}

    def gene(self, gene_id, attributes=("primary_key", "product", "organism", "gene_type",
                                        "ncbi_tax_id", "strain", "external_db_version",
                                        "orthomcl_name", "ortholog_number", "paralog_number")):
        """One gene record from the keyed service. Raises `ApiKeyRequired` without a key.

        Never returns an empty record for a missing key, and never returns ``{}`` for an unknown gene
        id either: with a key, a gene id the service does not know is reported as
        ``{"found": False, "reason": "gene_id_not_found_in_project"}`` with the project and build
        named, because "TriTrypDB build 71 has no such id" and "we could not ask" are different
        answers. Unverified path (see `_records_body`).

        The id is parsed by the shared `parse_gene_id`, so this method cannot build a request for the
        literal gene id ``"None"`` (it used to: ``gene(None)`` returned ``{"found": True, "gene_id":
        "None", "strain_prefix": "None"}`` against a stubbed 200), it accepts its own
        ``TriTrypDB:``-qualified form, and a foreign-project id is ``only_other_veupathdb_project``
        with the project named rather than a format error — the WDK body carries
        ``project_id: self.project``, so asking it about a PlasmoDB id would be asking the wrong
        project. Both failures are reported under the object the caller passed.

        Because the 200 shape of this route is unverified, a body carrying no ``attributes`` is
        ``{"found": False, "reason": "keyed_record_without_attributes", "unverified_response_shape":
        True}`` rather than a found gene with an empty record.
        """
        self._require_key()
        gid, bad = parse_gene_id(gene_id, self.project)
        if bad == "only_other_veupathdb_project":
            return {"found": False, "reason": "only_other_veupathdb_project", "gene_id": gid,
                    "project_asked": split_xref_id(str(gene_id).strip())[0],
                    "project": self.project}
        if bad:
            return {"found": False, "reason": "invalid_gene_id_format", "gene_id": gid}
        try:
            body = self._post_records(self._records_body(gid, attributes))
        except ApiKeyRequired:
            raise
        except RuntimeError as e:
            if "HTTP 404" in str(e) or "HTTP 400" in str(e):
                return {"found": False, "reason": "gene_id_not_found_in_project", "gene_id": gid,
                        "project": self.project, "build_number": self.service_info().get("build_number")}
            raise
        if not body:
            return {"found": False, "reason": "gene_id_not_found_in_project", "gene_id": gid,
                    "project": self.project}
        attrs = (body or {}).get("attributes") or {}
        if not attrs:
            # The 200 shape of this route has never been observed from here, so an answer carrying
            # no attributes is reported as what it is rather than as a found gene: `{"found": True,
            # "attributes": {}}` would read as a gene record that exists and says nothing.
            return {"found": False, "reason": "keyed_record_without_attributes", "gene_id": gid,
                    "project": self.project, "unverified_response_shape": True,
                    "build_number": self.service_info().get("build_number")}
        return {"found": True, "gene_id": gid, "attributes": attrs,
                "strain_prefix": strain_prefix(gid),
                "build_number": self.service_info().get("build_number")}

    def phenotype_evidence(self, gene_id):
        """The gene's ``PhenotypeScore``/``Phenotype`` tables. Raises `ApiKeyRequired` without a key.

        These tables are listed by `gene_tables()` and unreachable from here (HTTP 401), so this
        method exists to refuse loudly rather than to let a caller mistake an access failure for a
        parasite that tolerates losing the gene. Use `TriTrypIds.phenotype_evidence()` for the public
        substitute and read its ``status``. Unverified path.
        """
        self._require_key()
        return self._post_records(self._records_body(gene_id, ["primary_key"], PHENOTYPE_TABLES))

    def orthologue_group(self, gene_id):
        """The gene's OrthoMCL group and ``OrthologsLite`` table. Raises `ApiKeyRequired` without a key.

        This is the query ``rest.ensembl.org`` cannot answer — its Compara set is the vertebrate
        division, so a trypanosomatid comes back as ``homologies: []``, which reads like a biological
        negative (see `bio.ensembl`). TriTrypDB does hold it: ``orthomcl_name`` is attribute 21 of the
        gene record type and ``OrthologsLite`` is one of its 65 tables. Both are behind the key, and
        ``orthomcl.org``'s own service answers the same 401, so **the gap is documented, not closed**.
        Unverified path.
        """
        self._require_key()
        return self._post_records(self._records_body(gene_id, ["primary_key", "orthomcl_name",
                                                               "ortholog_number", "paralog_number"],
                                                     ORTHOLOGY_TABLES))

    def provenance(self):
        p = self.c.provenance()
        try:
            info = self.service_info()
            p["build_number"] = info.get("build_number")
            p["release_date"] = info.get("release_date")
        except Exception as e:
            # Recorded, not forgotten: a brief publishes this block, and a provenance record silently
            # missing the build it was taken against reads as a provenance record for no build.
            p["build_number"] = None
            p["release_date"] = None
            p["service_info_error"] = f"{type(e).__name__}: {str(e)[:160]}"
        p["data_access"] = {k: self.access().get(k) for k in
                            ("http_status", "data_requires_api_key", "api_key_configured")}
        return p


class TriTrypIds:
    """UniProt-sourced TriTrypDB gene ids and curated knock-down phenotypes. Public, no key.

    This is the reachable half of the capability: the UniProt <-> TriTrypDB identifier bridge, and the
    small set of curated disruption phenotypes UniProt carries for trypanosomatids. It is **not** a
    substitute for TriTrypDB's genome-wide phenotype tables — 58 *T. brucei* and 2 *T. cruzi* CL
    Brener genes have a curated phenotype here, against 8,596 and 19,246 entries.
    """

    def __init__(self, sleep=0.15, project=PROJECT):
        self.u = UniProt(sleep=sleep)
        self.project = project              # the VEuPathDB project whose ids count as parasite genes
        # `Cached` cannot cache an HTTP 404 (it returns None before writing), so a nonexistent
        # accession would cost a live call on every re-run and a replication would not be offline.
        # Negative verdicts are therefore recorded here, next to the access probe.
        self._missing_file = CACHE / "tritrypdb" / "absent_accessions.json"
        self._taxon_control = None          # see `_taxonomy_control`
        self._control = None
        self._coverage_control = None
        self._db_total = None               # size of all of UniProtKB; see `_uniprotkb_total`
        self.n_discarded_not_matching = 0   # entries returned whose xrefs did not contain the gene id
        self.n_other_project_xrefs = 0      # VEuPathDB xrefs dropped because another project owns them
        # Reverse direction: entries that really do carry the gene id asked for, under another
        # VEuPathDB project. These are exact matches in the wrong project, not near misses, and
        # counting them as `n_discarded_not_matching` inflated that provenance number (9 for a
        # PlasmoDB id) and mis-described clean matches as dropped-parameter noise.
        self.n_other_project_gene_id_matches = 0
        # Lookups whose result set hit `GENE_HITS_CAP` and is therefore a lower bound, not a count.
        self.n_truncated_lookups = 0

    # ------------------------------------------------------------------ internals
    def _absent_record(self, path, key=None):
        """Load, and optionally extend, an on-disk record of things a service answered 404 for."""
        try:
            known = set(json.loads(path.read_text()))
        except Exception:
            known = set()
        if key is not None and key not in known:
            known.add(key)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(sorted(known)))
        return known

    def _absent(self, accession=None):
        """Load, and optionally extend, the on-disk record of accessions UniProt answered 404 for."""
        return self._absent_record(self._missing_file, accession or None)

    def _taxonomy_control(self):
        """Prove ``taxonomy/<id>.json`` still resolves a known taxon before believing a 404 from it.

        The same discipline as `_xref_control` and `_coverage_control`, and it was the one probe in this
        module that had none: a falsy answer was taken as proof the taxon does not exist and written
        into a permanent on-disk record, so a single bad response poisoned that taxon for every later
        run. `TAXON_CONTROL` is T. brucei TREU927, which this module already depends on elsewhere.
        """
        if self._taxon_control is None:
            try:
                self._taxon_control = bool(self.u.c.get(f"taxonomy/{TAXON_CONTROL}.json"))
            except Exception:
                self._taxon_control = False
        return self._taxon_control

    def _total(self, query):
        """``x-total-results`` for a query, without pulling the records."""
        self.u.c.request("uniprotkb/search", {"query": query, "size": 0, "format": "json"},
                         need_headers=True)
        h = {k.lower(): v for k, v in (self.u.c.last_headers or {}).items()}
        v = h.get("x-total-results")
        return int(v) if v is not None else None

    def _xref_control(self):
        """Prove the ``xref:veupathdb-`` query form still returns hits before trusting a zero.

        ``xref:tritrypdb-...`` and ``xref:veupath-...`` answer HTTP 200 with 0 results, so an empty
        result is only safe to report once a gene id known to be cross-referenced still resolves.
        """
        if self._control is None:
            hits, _info = self._gene_hits_detail(XREF_CONTROL_GENE)
            self._control = bool(hits)
        if not self._control:
            raise RuntimeError(
                f"UniProt xref control failed: xref:{XREF_DB}-{XREF_CONTROL_GENE} returned no entry, "
                "so a zero-hit answer cannot be distinguished from a broken query form. Refusing to "
                "report absence.")
        return True

    def _gene_hits_detail(self, gene_id, fields=("accession", "reviewed", "organism_name",
                                                 "protein_name", "xref_veupathdb")):
        """``(entries, info)`` for ``xref:veupathdb-<gene_id>``, split by which project matched.

        `info` carries ``other_project`` — entries whose cross-references **do** contain this exact id,
        but under another VEuPathDB project (``PlasmoDB:PF3D7_0709000``, ``HostDB:ENSG00000244734``;
        trap 7) — and ``n_discarded_not_matching``, which counts only entries whose cross-references do
        not contain the id at all. That second number is the dropped-parameter defence (trap 3), so a
        wrong-project exact match must not be added to it.

        It also carries ``truncated`` — `UniProt.search` caps the pull at `GENE_HITS_CAP` (500) rows
        and sets its own ``truncated`` flag, which this method used to drop on the floor, so a capped
        reverse lookup published ``n_accessions: 500`` as if it were the count (trap 10) — and
        ``canonical_gene_id``, the id as the matched cross-reference spells it, because the UniProt
        query is case-insensitive and ``tb927.10.6940`` resolved to Q38AR6 while reporting
        ``strain_prefix: "tb927"``, for which no strain is attributed.
        """
        gid = str(gene_id).strip()
        rows = self.u.search(f"xref:{XREF_DB}-{gid}", fields=list(fields), max_records=GENE_HITS_CAP)
        truncated = bool(self.u.truncated)
        if truncated:
            self.n_truncated_lookups += 1
        kept, other, discarded, canonical = [], [], 0, None
        for r in rows:
            mine, foreign = self._xrefs(r, count_dropped=False)
            for x in mine:
                if x["gene_id"].lower() == gid.lower():
                    canonical = x["gene_id"]
            # The gene id asked for must actually be among this project's cross-references on the
            # entry that came back: UniProt offers `suggestions` for a near miss, and an unrecognised
            # query parameter is dropped silently (trap 3), so the returned set is checked.
            if any(x["gene_id"].lower() == gid.lower() for x in mine):
                kept.append(r)
                continue
            hit = [x for x in foreign if x["gene_id"].lower() == gid.lower()]
            if hit:
                other.append({"accession": r.get("primaryAccession"), "project": hit[0]["project"],
                              "gene_id": hit[0]["gene_id"]})
                self.n_other_project_gene_id_matches += 1
            else:
                discarded += 1
                self.n_discarded_not_matching += 1
        return kept, {"other_project": other, "n_discarded_not_matching": discarded,
                      "truncated": truncated, "n_rows_returned": len(rows),
                      "row_cap": GENE_HITS_CAP, "canonical_gene_id": canonical}

    def _parse_gene_id(self, gene_id):
        """`parse_gene_id` against this client's project. Both halves of the module share it."""
        return parse_gene_id(gene_id, self.project)

    def _xrefs(self, entry, count_dropped=True):
        """The entry's VEuPathDB cross-references **restricted to this client's project**.

        Returns ``(kept, other_projects)``; `other_projects` are the ids owned by another VEuPathDB
        project, which for a human or Plasmodium entry is all of them (trap 7).
        """
        kept, other = [], []
        for x in entry.get("uniProtKBCrossReferences", []):
            if x.get("database") != XREF_DB_NAME:
                continue
            project, gid = split_xref_id(x["id"])
            rec = {"gene_id": gid, "project": project, "strain_prefix": strain_prefix(gid),
                   "strain": VERIFIED_STRAIN_PREFIXES.get(strain_prefix(gid))}
            if project == self.project:
                kept.append(rec)
            else:
                other.append(rec)
                if count_dropped:
                    self.n_other_project_xrefs += 1
        return sorted(kept, key=lambda d: d["gene_id"]), sorted(other, key=lambda d: d["gene_id"])

    # ------------------------------------------------------------------ identifier mapping
    def genes_by_accession(self, accessions, chunk=50):
        """Map UniProt accessions to TriTrypDB gene ids.

        Returns ``{"by_accession": {acc: [{"gene_id", "project", "strain_prefix", "strain"}, ...]},
        "reasons": {acc: reason}, "unmapped": [...], "n_unmapped", "n_requested", "n_gene_ids",
        "n_multi_mapped", "max_gene_ids_per_accession", "resolved_to": {asked: primary},
        "truncated", "n_truncated_blocks"}``.

        A valid accession is keyed by its uppercased form; **a rejected input is keyed by the object
        the caller passed**, so ``genes_by_accession([None, "Q38AR6"])`` files the failure under
        ``None`` and not under the invented accession-shaped string ``"NONE"``. ``truncated`` is True
        if any batch query hit its row cap, which means the batch is incomplete and the counts here
        are lower bounds.

        One accession can carry **many** gene ids and the count depends on the taxon the entry was
        filed under: species-level *T. cruzi* entries average 10.15 gene ids across 8.73 strains
        (max 57), while CL Brener entries are 98.9% one-to-one (trap 4). The value is therefore always
        a list and never collapsed.

        ``reasons[acc]`` is one of ``mapped``, ``no_veupathdb_xref`` (the entry exists and carries no
        cross-reference — 16.5% of *T. brucei* and 94.1% of CL Brener entries),
        ``only_other_veupathdb_project`` (it carries VEuPathDB ids, but HostDB's or PlasmoDB's, not
        this project's — trap 7; the dropped ids are kept in ``other_project_by_accession``),
        ``accession_not_in_uniprot`` (a direct fetch 404s), ``invalid_accession_format`` (rejected
        before the call; UniProt answers a malformed accession with HTTP 400 and would abort the
        batch), or — for a withdrawn accession — ``accession_inactive_merged`` /
        ``accession_inactive_demerged`` / ``accession_inactive``, with ``entryType`` and the successor
        accessions in ``inactive_by_accession`` (see `inactive_detail`). **A dead accession is not a
        mapping absence:** P02023 is DEMERGED into P68872/P68873/P68871 and the last of those does
        carry a cross-reference, so reporting it as ``no_veupathdb_xref`` would invent an absence.
        Several successors are never collapsed to one; ``resolved_to`` records the successor only when
        there is exactly one (a plain merge, i.e. the accession asked for was secondary), or when
        UniProt served the entry under a different primary accession outright.
        """
        # A rejected input is keyed by **what the caller passed**, not by a cleaned-up version of it:
        # `str(None).strip().upper()` invented the key "NONE", so a brief reading `reasons` saw a
        # failure filed under an accession-shaped string nobody had asked about, and an empty string
        # was dropped from the batch without appearing anywhere at all.
        asked, bad = [], []
        for raw in accessions:
            norm = "" if raw is None else str(raw).strip().upper()
            if ACCESSION_RE.match(norm):
                if norm not in asked:
                    asked.append(norm)
            elif raw not in bad:
                bad.append(raw)
        by, reasons, resolved, other_by, inactive = {}, {}, {}, {}, {}
        for a in bad:
            by[a], reasons[a], other_by[a] = [], "invalid_accession_format", []
        fields = ["accession", "reviewed", "organism_name", "xref_veupathdb"]
        seen, n_truncated_blocks = {}, 0
        for i in range(0, len(asked), chunk):
            block = asked[i:i + chunk]
            q = " OR ".join(f"(accession:{a})" for a in block)
            rows = self.u.search(q, fields=fields, max_records=10 * chunk)
            # A block of `chunk` accessions returns about `chunk` rows; hitting the cap means the
            # filter was dropped or an accession fans out, and either way the batch is incomplete.
            if self.u.truncated:
                n_truncated_blocks += 1
                self.n_truncated_lookups += 1
            for r in rows:
                seen[r["primaryAccession"].upper()] = r
        for a in asked:
            rec = seen.get(a)
            if rec is None:
                # 200-with-zero-results does not distinguish "no such entry" from "no xref": ask
                # directly, unless this accession is already on the recorded-absent list.
                direct = None if a in self._absent() else self.u.c.get(f"uniprotkb/{a}.json")
                if not direct:
                    self._absent(a)
                    by[a], reasons[a], other_by[a] = [], "accession_not_in_uniprot", []
                    continue
                prim = (direct.get("primaryAccession") or a).upper()
                if prim != a:
                    resolved[a] = prim
                rec = direct
            # A withdrawn accession comes back as an Inactive stub *under the accession asked for*,
            # with no cross-references on it. Read as a live entry that is what "no_veupathdb_xref"
            # looks like, so the dead entry would be published as a mapping absence (P02023).
            dead = inactive_detail(rec)
            if dead:
                by[a], other_by[a], reasons[a], inactive[a] = [], [], dead["reason"], dead
                if len(dead["merge_demerge_to"]) == 1:
                    resolved[a] = dead["merge_demerge_to"][0]
                continue
            xr, other = self._xrefs(rec)
            by[a], other_by[a] = xr, other
            reasons[a] = ("mapped" if xr else
                          "only_other_veupathdb_project" if other else "no_veupathdb_xref")
        counts = [len(v) for v in by.values()]
        unmapped = [a for a in by if not by[a]]
        # `key=str`: a rejected input is keyed by the object the caller passed, so these keys are not
        # all strings and a bare `sorted` would raise comparing None with an accession.
        return {"by_accession": by, "reasons": reasons, "unmapped": sorted(unmapped, key=str),
                "other_project_by_accession": other_by,
                "inactive_by_accession": inactive, "n_inactive": len(inactive),
                "n_unmapped": len(unmapped), "n_requested": len(asked) + len(bad),
                "n_invalid_format": len(bad),
                "truncated": n_truncated_blocks > 0, "n_truncated_blocks": n_truncated_blocks,
                "n_gene_ids": sum(counts),
                "n_other_project_xrefs": sum(len(v) for v in other_by.values()),
                "n_multi_mapped": sum(1 for c in counts if c > 1),
                "max_gene_ids_per_accession": max(counts) if counts else 0,
                "project": self.project, "resolved_to": resolved}

    def accessions_for_gene(self, gene_id):
        """Reverse mapping: UniProt accessions cross-referenced to one TriTrypDB gene id.

        Returns ``{"gene_id", "accessions": [...], "n_accessions", "found": bool, "reason",
        "entries": [...], "strain_prefix", "projects_found", "other_project_entries"}``. ``reason`` is
        ``mapped``, ``gene_id_not_cross_referenced``, ``only_other_veupathdb_project`` or
        ``invalid_gene_id_format`` — and the empty case is only returned after `_xref_control()` has
        shown the query form still works, so it is a statement about this gene id and not about a typo
        in the cross-reference database name (trap 2). 28.3% of species-level *T. cruzi* gene ids map
        to more than one accession, so this is a list too.

        The id is taken as given: a bare id or one qualified with this project, never truncated at a
        colon. ``PF3D7_0709000`` and ``ENSG00000244734`` are cross-referenced — under PlasmoDB and
        HostDB — so they come back ``only_other_veupathdb_project`` with those projects in
        ``projects_found``, not as "not cross-referenced" (trap 7, now in both directions).

        Three fields say what kind of answer this is. ``truncated`` is True when the pull hit
        `GENE_HITS_CAP`, in which case ``n_accessions`` is a **lower bound** and
        ``n_accessions_is_lower_bound`` says so (trap 10; the measured worst case in real data is 26
        accessions for one gene id, so this should not fire — if it does, the number must not be
        quoted). ``gene_id_as_asked`` keeps the caller's spelling while ``gene_id`` and
        ``strain_prefix`` are taken from the matched cross-reference, so a lowercase id no longer
        resolves to an entry and then reports an unattributable strain prefix. ``project_verified``
        is True only when ``projects_found`` came from live entries: for a caller-qualified foreign id
        (``PlasmoDB:...``) the project name is echoed from the input and this module does **not**
        check that such a VEuPathDB project exists, so a misspelling (``TriTryDB:...``) is reported as
        an unverified foreign project rather than as a measurement.
        """
        gid, bad = self._parse_gene_id(gene_id)
        base = {"gene_id": gid, "gene_id_as_asked": gene_id, "accessions": [], "n_accessions": 0,
                "found": False, "entries": [], "strain_prefix": strain_prefix(gid) if gid else None,
                "projects_found": [], "project_verified": False, "other_project_entries": [],
                "truncated": False, "n_accessions_is_lower_bound": False, "row_cap": GENE_HITS_CAP,
                "n_rows_returned": 0}   # every path carries the same keys, including the rejections
        if bad == "invalid_gene_id_format":
            return {**base, "reason": "invalid_gene_id_format", "strain_prefix": None}
        if bad == "only_other_veupathdb_project":
            project = split_xref_id(str(gene_id).strip())[0]
            return {**base, "reason": "only_other_veupathdb_project", "projects_found": [project],
                    "project_verified": False}
        hits, info = self._gene_hits_detail(gid)
        cap = {"truncated": info["truncated"], "n_accessions_is_lower_bound": info["truncated"],
               "n_rows_returned": info["n_rows_returned"]}
        if not hits:
            self._xref_control()
            if info["other_project"]:
                return {**base, **cap, "reason": "only_other_veupathdb_project",
                        "projects_found": sorted({o["project"] for o in info["other_project"]}),
                        "project_verified": True,
                        "other_project_entries": info["other_project"]}
            return {**base, **cap, "reason": "gene_id_not_cross_referenced"}
        canonical = info["canonical_gene_id"] or gid
        return {**base, **cap, "gene_id": canonical, "strain_prefix": strain_prefix(canonical),
                "accessions": sorted(h["primaryAccession"] for h in hits),
                "n_accessions": len(hits), "found": True, "reason": "mapped", "entries": hits,
                "projects_found": [self.project], "project_verified": True}

    # ------------------------------------------------------------------ phenotype evidence
    @staticmethod
    def _annotations(entry):
        out = []
        for com in entry.get("comments", []):
            if com.get("commentType") != "DISRUPTION PHENOTYPE":
                continue
            for txt in com.get("texts", []):
                pmids = sorted({e.get("id") for e in (txt.get("evidences") or [])
                                if e.get("source") == "PubMed" and e.get("id")})
                out.append({"accession": entry.get("primaryAccession"), "text": txt.get("value"),
                            "pubmed": pmids, "n_pubmed": len(pmids),
                            "evidence_codes": sorted({e.get("evidenceCode")
                                                      for e in (txt.get("evidences") or [])
                                                      if e.get("evidenceCode")}),
                            "source": PHENOTYPE_SOURCE})
        return out

    def phenotype_evidence(self, gene_id=None, accession=None):
        """Curated knock-down / knockout phenotype evidence for one parasite gene.

        **Absence here is not evidence of non-essentiality.** 58 of 8,596 *T. brucei* TREU927 entries
        and 2 of 19,246 *T. cruzi* CL Brener entries carry a curated disruption phenotype, so the
        overwhelmingly common reason for silence is that nobody curated the experiment — or nobody ran
        it. The return shape forces that distinction and gives you no way to spell "not essential":

        * ``status == "phenotype_recorded"`` — ``tested is True``, ``annotations`` is a non-empty list,
          each with ``text``, ``pubmed`` and ``source``. Read the text; the phenotypes range from
          "no growth defect" to "lethal", and this module does not classify them.
        * ``status == "no_phenotype_curated"`` — ``tested is None``, ``annotations is None``,
          ``n_annotations is None``. **Never tested, or tested and not curated — unknown, not
          negative.** ``annotations`` is ``None`` rather than ``[]`` so that a caller who skips the
          status and calls ``len()`` gets a TypeError instead of a zero.
        * ``status == "gene_id_not_cross_referenced"`` — no UniProt entry is cross-referenced to this
          gene id at all (94.1% of CL Brener entries carry no cross-reference in the other direction),
          so this is an identifier-mapping failure, not a biological statement. The other mapping
          failures (``only_other_veupathdb_project``, ``invalid_gene_id_format``,
          ``accession_not_in_uniprot``, ``accession_inactive*``) arrive the same way.

        Pass ``gene_id`` (a TriTrypDB id) or ``accession`` (a UniProt accession); gene_id wins.

        **A gene id is never chosen for you.** Gene ids are strain-scoped and one accession can carry
        13 of them across 12 strains (trap 4); two reviewed *T. brucei* accessions carry one id from
        the current assembly and one from the old alternate assembly (Q57X81 → Tb11.v5.0150 and
        Tb927.7.4650). So the accession path reports every id in ``gene_ids`` (with
        ``n_gene_ids`` and ``strain_prefixes``) and sets ``gene_id`` to the single id when there is
        exactly one and to **None** when there are several, with ``gene_id_ambiguous: True``. Picking
        the alphabetically first would be picking a strain, or an assembly, at random.
        """
        def _ident(gid, gene_ids, truncated=False):
            """The identifier block every return path of this method carries.

            ``truncated`` rides here so no path can forget it: a capped identifier lookup means
            ``gene_ids``/``accessions`` are a lower bound, and the first repair pass carried that flag
            in `accessions_for_gene` only (trap 10).
            """
            return {"gene_id": gid, "gene_ids": list(gene_ids), "n_gene_ids": len(gene_ids),
                    "gene_id_ambiguous": len(gene_ids) > 1, "truncated": bool(truncated),
                    "strain_prefixes": sorted({strain_prefix(g) for g in gene_ids})}

        if gene_id:
            m = self.accessions_for_gene(gene_id)
            if not m["found"]:
                return {**_ident(m["gene_id"], [], m["truncated"]), "accessions": [],
                        "status": m["reason"],
                        "tested": None, "n_annotations": None, "annotations": None,
                        "source": PHENOTYPE_SOURCE,
                        "interpretation": "identifier mapping failed; no statement about the gene"}
            entries, gid, accs = m["entries"], m["gene_id"], m["accessions"]
            gene_ids, trunc = [gid], m["truncated"]
        else:
            acc = str(accession or "").strip().upper()
            if not ACCESSION_RE.match(acc):
                return {**_ident(None, []), "accessions": [], "status": "invalid_accession_format",
                        "tested": None, "n_annotations": None, "annotations": None,
                        "source": PHENOTYPE_SOURCE, "interpretation": "input rejected before the call"}
            rows = self.u.search(f"accession:{acc}",
                                 fields=["accession", "reviewed", "organism_name",
                                         "xref_veupathdb", "cc_disruption_phenotype"],
                                 max_records=5)
            trunc = bool(self.u.truncated)
            if not rows:
                return {**_ident(None, [], trunc), "accessions": [],
                        "status": "accession_not_in_uniprot",
                        "tested": None, "n_annotations": None, "annotations": None,
                        "source": PHENOTYPE_SOURCE, "interpretation": "no such UniProt entry"}
            dead = inactive_detail(rows[0])
            if dead:
                # A withdrawn accession carries no comments, so without this it would come back
                # "no_phenotype_curated" — a statement about a gene, made from a dead identifier.
                return {**_ident(None, [], trunc), "accessions": [acc], "status": dead["reason"],
                        "tested": None, "n_annotations": None, "annotations": None,
                        "source": PHENOTYPE_SOURCE, "inactive": dead,
                        "interpretation": "the UniProt accession is inactive (" +
                                          f"{dead['reason_type']} -> " +
                                          ", ".join(dead["merge_demerge_to"] or ["nothing"]) +
                                          "); ask about a live accession, none was chosen for you"}
            entries, accs = rows, [r["primaryAccession"] for r in rows]
            xr, _other = self._xrefs(rows[0], count_dropped=False)
            gene_ids = [x["gene_id"] for x in xr]
            # One accession, many strain-scoped ids (trap 4). Never collapse to xr[0]: that silently
            # answers about a different strain's gene — or, for Q57X81/Q57ZI5, the old alternate
            # assembly's id — than the one a brief will cite.
            gid = gene_ids[0] if len(gene_ids) == 1 else None
        # The xref search returns no comments; re-fetch each entry for the phenotype field.
        anns = []
        for e in entries:
            full = e if "comments" in e else (self.u.c.get(f"uniprotkb/{e['primaryAccession']}.json") or {})
            anns += self._annotations(full)
        amb = ("" if len(gene_ids) <= 1 else
               f"; {len(gene_ids)} strain-scoped gene ids are cross-referenced to this accession, so "
               "gene_id is None and gene_ids holds all of them — none was picked")
        if not anns:
            return {**_ident(gid, gene_ids, trunc), "accessions": accs,
                    "status": "no_phenotype_curated",
                    "tested": None, "n_annotations": None, "annotations": None,
                    "source": PHENOTYPE_SOURCE,
                    "interpretation": "never tested, or tested and not curated — unknown, not "
                                      "negative" + amb}
        return {**_ident(gid, gene_ids, trunc), "accessions": accs, "status": "phenotype_recorded",
                "tested": True, "n_annotations": len(anns), "annotations": anns,
                "source": PHENOTYPE_SOURCE,
                "interpretation": "a knock-down/knockout phenotype was curated; read the text, which "
                                  "may describe no defect as well as lethality" + amb}

    def phenotype_panel(self, gene_ids=(), accessions=()):
        """Phenotype evidence for a panel, with the cluster a caller must resample.

        Returns ``{"by_gene": {id: <phenotype_evidence>}, "rows": [...], "n_rows",
        "cluster_field": "pubmed_cluster", "n_pubmed_clusters", "n_distinct_pmids_cited",
        "n_distinct_genes_with_phenotype", "n_rows_without_gene_id", "n_requested",
        "n_phenotype_recorded", "n_no_phenotype_curated", "n_not_cross_referenced",
        "truncated", "n_truncated_lookups"}``.

        ``truncated`` is True if **any** member lookup hit `GENE_HITS_CAP`, with
        ``n_truncated_lookups`` counting them: an aggregate built on a capped lookup is a lower bound
        and no interval should be quoted over it (trap 10).

        The panel does **not** deduplicate its input. A gene id passed twice gives ``n_rows`` 2
        against ``n_phenotype_recorded`` 1, and the two alternate-assembly ids of one accession count
        as two genes in ``n_distinct_genes_with_phenotype`` for one experiment; in both cases
        ``n_pubmed_clusters`` correctly collapses to 1, which is why that is the number to resample.

        Each row is one curated phenotype statement and carries ``requested`` (the gene id or
        accession asked for), ``gene_id`` (the resolved TriTrypDB id, **None** when the accession
        carries several or none), ``accession``, ``pubmed``, ``pubmed_cluster`` and ``text``.

        **Rows are clustered by publication, and a row cites several publications**, so the cluster is
        the connected component over shared PMIDs that `pubmed_clusters` computes, not a PMID picked
        out of a row's list:

            stats.bootstrap_ci(values, cluster=[r["pubmed_cluster"] for r in rows])

        ``cluster_field`` names that field. ``n_pubmed_clusters`` is the number a brief must quote as
        its independent-unit count, and it is **at most ``n_rows``** by construction;
        ``n_distinct_pmids_cited`` is a count of citations and can exceed ``n_rows`` (5 rows of the
        *T. brucei* panel cite 7 PMIDs over 1 cluster), which is why it is not called a cluster count.
        Across all 58 *T. brucei* annotations there are 89 PubMed evidence rows and 57 distinct PMIDs,
        one paper backing 6 of them. ``requested`` is the cluster for a per-gene statistic.
        """
        by, rows = {}, []
        keys = [("gene", g) for g in gene_ids] + [("acc", a) for a in accessions]
        for kind, k in keys:
            r = self.phenotype_evidence(gene_id=k) if kind == "gene" else self.phenotype_evidence(accession=k)
            by[k] = r
            for a in (r["annotations"] or []):
                rows.append({**a, "requested": k, "gene_id": r.get("gene_id"),
                             "gene_ids": list(r.get("gene_ids") or [])})
        for row, label in zip(rows, pubmed_clusters(rows)):
            row["pubmed_cluster"] = label
        pmids = {p for r in rows for p in (r["pubmed"] or [])}
        n_clusters = len({r["pubmed_cluster"] for r in rows})
        if n_clusters > len(rows):
            # Unreachable: `pubmed_clusters` labels components, not citations. Kept because the whole
            # point of this field is that a cluster count can never exceed the row count, and a brief
            # that published more clusters than rows would publish an interval that is too narrow.
            raise RuntimeError(f"cluster invariant violated: {n_clusters} clusters > {len(rows)} rows")
        counts = {s: sum(1 for v in by.values() if v["status"] == s)
                  for s in ("phenotype_recorded", "no_phenotype_curated",
                            "gene_id_not_cross_referenced")}
        return {"by_gene": by, "rows": rows, "n_rows": len(rows),
                "cluster_field": "pubmed_cluster", "n_pubmed_clusters": n_clusters,
                "n_distinct_pmids_cited": len(pmids),
                "n_distinct_genes_with_phenotype": len({r["gene_id"] for r in rows if r["gene_id"]}),
                "n_rows_without_gene_id": sum(1 for r in rows if not r["gene_id"]),
                "n_requested": len(keys),
                "n_truncated_lookups": sum(1 for v in by.values() if v.get("truncated")),
                "truncated": any(v.get("truncated") for v in by.values()),
                "n_phenotype_recorded": counts["phenotype_recorded"],
                "n_no_phenotype_curated": counts["no_phenotype_curated"],
                "n_not_cross_referenced": counts["gene_id_not_cross_referenced"]}

    def _uniprotkb_total(self):
        """The size of all of UniProtKB (``x-total-results`` for query ``*``), cached per instance.

        The reference an ``organism_id:<id>`` total is checked against: a per-organism count larger
        than the whole database is proof the filter was not applied. Measured 2026-10-17: 150,006,383
        (`UNIPROTKB_TOTAL_MEASURED`), against 335,391,332 for ``organism_id:0``.
        """
        if self._db_total is None:
            self._db_total = self._total("*")
        return self._db_total

    def organism_coverage(self, organism_id):
        """The denominators for one organism, from ``x-total-results``: how much is curated at all.

        Returns ``{"organism_id", "found", "status", "taxon_scientific_name", "taxon_rank",
        "organism_filter_applied", "n_entries", "n_reviewed", "n_with_veupathdb_xref",
        "n_with_disruption_phenotype", "frac_with_phenotype", "frac_with_xref",
        "n_entries_unfiltered", "interpretation"}``. A brief that cites a phenotype count must cite
        these beside it: for 185431 it is 58 phenotypes out of 8,596 entries (0.67%) with 7,174
        cross-referenced; for 353153 it is 2 out of 19,246 (0.010%) with 1,140 cross-referenced.
        ``organism_id`` is exact — it does **not** include child taxa, which is why species-level
        *T. cruzi* (5693) and CL Brener (353153) are separate rows and why ``organism_id:5693``
        reports 0 phenotypes while ``taxonomy_id:5693`` reports 2.

        **The taxon id is resolved against UniProt's taxonomy endpoint before any count is believed,
        in both directions.** The first repair pass ran that check only when ``n_entries`` was 0,
        which left the opposite and more dangerous failure open: ``organism_id:0`` (what a lookup that
        failed to a 0 default sends) answers HTTP 200 with **335,391,332** entries, 0 reviewed, 0
        cross-referenced and 0 phenotypes, so ``organism_coverage(0)`` returned ``found: True``,
        ``status: "measured"`` and ``frac_with_phenotype: 0.0`` — a hard zero phenotype fraction
        published as a measurement of a taxon that does not exist. ``taxonomy/0.json`` is a 404
        (measured), so the id is now rejected whatever the counts say.

        Three guards, in this order, and ``status`` names which one spoke:

        * ``organism_id_filter_not_applied`` — ``n_entries`` exceeds the whole of UniProtKB
          (`_uniprotkb_total`, 150,006,383 measured 2026-10-17), so the ``organism_id`` filter was
          silently dropped (trap 3 in this field). The four counts are returned as **None** and the
          unfiltered total is kept in ``n_entries_unfiltered``; ``found: False``.
        * ``organism_id_incoherent_totals`` — a sub-count exceeds ``n_entries``, which no filtered
          subset can do. Counts suppressed the same way.
        * ``uniprot_total_header_missing`` — no ``x-total-results`` came back, so nothing was counted;
          that is not an organism with no entries either.
        * ``organism_id_not_in_uniprot_taxonomy`` — ``taxonomy/<id>.json`` is a 404 (measured for
          99999999 **and for 0**), so there is no such taxon to measure; ``found: False``. The 404 is
          cached by `bio.http.Cached` as a marked negative entry, and it is believed only after
          `_taxonomy_control` shows the endpoint still resolves a taxon that exists.
        * ``uniprot_db_total_unavailable`` — the size of UniProtKB could not be read, so the
          dropped-filter test could not run. Nothing is reported as measured: that test is the one
          thing separating a measurement from an unfiltered count, and the guard used to fail OPEN
          here, publishing organism_id:185431's 335,391,332 unfiltered entries as `measured`.
        * ``no_uniprot_entries_for_this_organism_id`` — the taxon exists and has no entries.

        Any zero — whichever of those statuses explains it — is reported only after the control
        organism (`COVERAGE_CONTROL_ORGANISM`, 8,596 entries) still returns its rows; a zero there
        raises instead, because a broken ``organism_id:`` query form would make every organism empty.

        A measured row is ``status: "measured"``, ``found: True``, and now carries
        ``taxon_scientific_name`` (and ``taxon_rank``) from the same taxonomy lookup — the field was
        advertised by the first repair pass and filled only on the absent path, so every organism a
        brief actually measured reported ``None``. Measured 2026-10-17: 185431 ->
        "Trypanosoma brucei brucei (strain 927/4 GUTat10.1)", 353153 -> "Trypanosoma cruzi (strain CL
        Brener)", 5693 -> "Trypanosoma cruzi", 5661 -> "Leishmania donovani". ``frac_*`` is None
        unless ``status == "measured"``, so arithmetic on a non-measurement raises a TypeError rather
        than publishing a zero.
        """
        oid = int(organism_id)
        n = self._total(f"organism_id:{oid}")
        rev = self._total(f"organism_id:{oid} AND reviewed:true")
        xref = self._total(f"organism_id:{oid} AND database:{XREF_DB}")
        pheno = self._total(f"organism_id:{oid} AND cc_disruption_phenotype:*")
        db_total = self._uniprotkb_total()
        subs = [s for s in (rev, xref, pheno) if s is not None]
        # `not (n is not None and db_total and n > db_total)` FAILED OPEN. A falsy `db_total` -- no
        # x-total-results header on the `*` query, or a zero -- made the whole dropped-filter guard
        # evaluate to "filter applied", so `organism_coverage(185431)` with the organism filter dropped
        # published found True / status measured / n_entries 335,391,332 / frac_with_phenotype 0.0: the
        # exact defect the guard was added to close, reachable by the guard's own reference measurement
        # going missing. A check that could not run has not passed, so the three cases are kept apart.
        if not db_total:
            filter_applied = None       # unknown: there is nothing to compare against
        else:
            filter_applied = not (n is not None and n > db_total)
        # The same shape as `filter_applied` above, one line below it, and it was left there when that
        # one was fixed: with every sub-count missing its header `subs` is empty, `and subs` is falsy,
        # and the coherence guard evaluates to "coherent". Found by grepping for the pattern the
        # measured lesson names (`X and Y` where Y is the reference measurement) rather than by reading
        # -- which is the argument for writing the lesson that way.
        #
        # A missing sub-count is also not an organism with no reviewed entries, no cross-references and
        # no phenotypes: the fractions below would be None/int, which raised a TypeError from inside
        # this function instead of using its own vocabulary. n_entries and its sub-counts are now
        # guarded symmetrically.
        n_missing_subs = sum(1 for x in (rev, xref, pheno) if x is None)
        if n_missing_subs:
            coherent = None
        else:
            coherent = not (n is not None and subs and max(subs) > n)
        if filter_applied is True and coherent is True and not n:
            # Every zero goes through the control first, whichever status ends up explaining it: if
            # the `organism_id:` query form itself broke, every organism would report 0 and a real
            # taxon would be published as empty.
            if self._coverage_control is None:
                self._coverage_control = bool(self._total(f"organism_id:{COVERAGE_CONTROL_ORGANISM}"))
            if not self._coverage_control:
                raise RuntimeError(
                    f"UniProt organism_id control failed: organism_id:{COVERAGE_CONTROL_ORGANISM} "
                    "returned no entries, so a zero cannot be distinguished from a broken query "
                    "form. Refusing to report absence.")
        # The probe always runs, because the taxon's NAME is the one thing here that is independent of
        # whether the organism filter worked: "organism_id:185431 is T. brucei TREU927 and the filter
        # was dropped" is a more useful answer than a dropped filter with no name. What is gated is
        # believing a falsy answer as EVIDENCE OF ABSENCE -- see the status chain below, where that
        # verdict is reached only after the dropped-filter and coherence tests have passed, and only
        # after a control taxon still resolves.
        #
        # `bio.http.Cached` caches a 404 as a marked negative entry (added 2026-10-17), so a mistyped
        # id costs one live call ever and a replication stays offline without this module keeping its
        # own record. The record it used to keep was worse than redundant: no control query, no expiry,
        # one shared file, and a read-modify-write with no lock -- two processes probing at once lost
        # each other's entries, which made this suite non-deterministic while an agent probed the same
        # taxa. A falsy answer was written in permanently, so one bad response poisoned that taxon for
        # every later run.
        tax = self.u.c.get(f"taxonomy/{oid}.json")

        status, note = "measured", None
        if n is None:
            # No `x-total-results` header: the service answered something this client cannot count,
            # which is not the same as an organism with no entries.
            status = ("uniprot_total_header_missing",
                      "UniProt returned no x-total-results header, so nothing was counted")
        elif filter_applied is None:
            status = ("uniprot_db_total_unavailable",
                      f"the size of UniProtKB could not be read (x-total-results for query '*' came "
                      f"back {db_total!r}), so organism_id:{oid}'s {n} entries could not be checked "
                      f"against it. The dropped-filter test is the one thing that distinguishes a "
                      f"measurement from an unfiltered count, so nothing here is reported as measured")
        elif not filter_applied:
            status = ("organism_id_filter_not_applied",
                      f"organism_id:{oid} returned {n} entries, more than all of UniProtKB "
                      f"({db_total}): the organism filter was not applied, so none of these counts "
                      "is about this organism")
        elif coherent is None:
            status = ("uniprot_total_header_missing",
                      f"{n_missing_subs} of the 3 sub-counts came back with no x-total-results header, "
                      f"so they were not counted and neither the coherence test nor any fraction can "
                      f"be computed. An uncounted sub-count is not a sub-count of zero")
        elif not coherent:
            status = ("organism_id_incoherent_totals",
                      f"a sub-count exceeds n_entries ({max(subs)} > {n}), which a filtered subset "
                      "cannot do; the counts are not trustworthy")
        elif not tax:
            # Only here is a falsy taxonomy answer treated as absence, and only if the endpoint still
            # resolves a taxon that exists: a client or an endpoint that resolves nothing cannot
            # support the claim that this particular taxon does not.
            if not self._taxonomy_control():
                raise RuntimeError(
                    f"UniProt taxonomy control failed: taxonomy/{TAXON_CONTROL}.json did not resolve, "
                    f"so a falsy answer for {oid} cannot be distinguished from the endpoint being "
                    f"unavailable. Refusing to report that this taxon does not exist.")
            status = ("organism_id_not_in_uniprot_taxonomy",
                      f"taxonomy/{oid}.json is a 404: no such taxon in UniProt, so there is nothing "
                      "here to measure (a 0 default lands here)")
        elif not n:
            status = ("no_uniprot_entries_for_this_organism_id",
                      "the taxon exists in UniProt's taxonomy and has no UniProtKB entries")
        if isinstance(status, tuple):
            status, note = status
        measured = status == "measured"
        # When the filter was dropped or the totals are incoherent the numbers are not about this
        # organism at all, so they are withheld rather than labelled.
        usable = filter_applied and coherent and n is not None
        return {"organism_id": oid, "found": measured, "status": status,
                "organism_filter_applied": filter_applied,
                "taxon_scientific_name": (tax or {}).get("scientificName"),
                "taxon_rank": (tax or {}).get("rank"),
                "n_entries": n if usable else None,
                "n_reviewed": rev if usable else None,
                "n_with_veupathdb_xref": xref if usable else None,
                "n_with_disruption_phenotype": pheno if usable else None,
                "n_entries_unfiltered": None if usable else n,
                "frac_with_phenotype": (pheno / n) if (measured and n) else None,
                "frac_with_xref": (xref / n) if (measured and n) else None,
                "interpretation": note}

    def provenance(self):
        p = self.u.provenance()
        p["xref_database"] = XREF_DB
        p["xref_project"] = self.project
        p["xref_control_gene"] = XREF_CONTROL_GENE
        p["phenotype_source"] = PHENOTYPE_SOURCE
        p["n_discarded_not_matching"] = self.n_discarded_not_matching
        p["n_other_project_xrefs"] = self.n_other_project_xrefs
        p["n_other_project_gene_id_matches"] = self.n_other_project_gene_id_matches
        p["n_truncated_lookups"] = self.n_truncated_lookups
        return p
