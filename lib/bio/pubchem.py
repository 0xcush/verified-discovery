"""PubChem PUG-REST client: compound properties, per-compound bioactivity summaries, assays by target.

What PubChem adds over ChEMBL (see docs/BIOTECH_STRATEGY.md): it aggregates depositor-submitted
screening data — NCGC/MLPCN qHTS campaigns, NCI cell-line panels, individual papers — much of which
never reaches ChEMBL. For a Latin American question that usually means phenotypic screens against
neglected-disease compounds exist here and nowhere else.

**Counts here are counts of deposited records, not of reality.** `assay_summary()` returns the assays
some depositor chose to submit for one compound; "Inactive" rows exist in PubChem (unlike ChEMBL) but
only for compounds that happened to be in a screened library, so the absence of a row is not evidence
of anything. Name the denominator in any brief.

Traps this wrapper handles, all observed live on 2026-10-17:

  * **The SMILES property key is not the one you asked for.** Requesting `CanonicalSMILES` returns the
    key `ConnectivitySMILES`. Every record therefore also gets a normalised `SMILES` alias, and
    `SMILES_KEYS` lists the spellings seen.
  * **A bad CID in a batch returns a row with no properties instead of an error.**
    `/compound/cid/2244,999999999/property/MolecularFormula/JSON` returns
    `[{"CID":2244,"MolecularFormula":"C9H8O4"},{"CID":999999999}]` with HTTP 200. Rows missing every
    requested property are moved to `unmapped_cids` rather than flowing on as data.
  * **`MolecularWeight` is returned as a JSON string** ("180.16"), while `XLogP` and `TPSA` are
    numbers. Cast before arithmetic.
  * **A well-formed accession that looks fake may be real.** `P99999` is human cytochrome c and returns
    10 AIDs; a genuinely absent accession (e.g. `Q7Z9Q9`) 404s, which this client turns into `[]`.
  * **An assay's own `target` block reports an NCBI protein accession** — RefSeq for AID 910
    (`NP_000509.1`), GenBank for AID 1030 (`AAP35567.1`) — never the UniProt accession the query used,
    so `aids_for_accession()` cannot echo-check its own filter. That
    is stated rather than faked; the filter it *can* check (CID, AID) it does check.

Politeness: PubChem asks for <= 5 requests/second and answers HTTP 503 when throttled (which `Cached`
retries with backoff). `sleep` is floored at 0.25 s for that reason.
"""
from .http import Cached

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

# Spellings PubChem has been seen to use for the connectivity/canonical SMILES property. Requesting
# `CanonicalSMILES` came back as `ConnectivitySMILES`, so never index a single one of these.
SMILES_KEYS = ("CanonicalSMILES", "ConnectivitySMILES", "SMILES", "IsomericSMILES", "SmilesCanonical")

DEFAULT_PROPS = ("MolecularFormula", "MolecularWeight", "CanonicalSMILES", "XLogP",
                 "HBondDonorCount", "HBondAcceptorCount", "TPSA")

# PUG-REST URL length limit makes very large GET batches unsafe; 100 CIDs is comfortably inside it.
CID_BATCH = 100


class PubChem:
    """PUG-REST wrapper. Takes no required arguments; every response is disk-cached by request."""

    truncated = False            # True when the last capped call hit its max_records

    def __init__(self, sleep=0.25):
        # PubChem throttles at >5 req/s with HTTP 503; do not let a caller drop below 0.25 s.
        self.c = Cached("pubchem", BASE, sleep=max(float(sleep), 0.25))
        self.unmapped_names = []     # names the name->CID lookup could not resolve at all
        self.unmapped_cids = []      # CIDs returned with none of the requested properties
        self.failed_aids = []        # AID chunks/ids whose description could not be fetched

    # ---- post-conditions ---------------------------------------------------
    @staticmethod
    def _assert_subset(got, wanted, what, where):
        """Fail loudly when an identifier filter did not hold.

        PubChem embeds identifiers in the URL path rather than in query parameters, so it cannot drop
        an unrecognised filter the way ChEMBL's REST API does — but it *can* resolve an identifier to
        something else (a CID alias, a parent compound) and return records the caller never asked for.
        A record outside the requested set is a filter failure, not data, and is raised rather than
        averaged into a brief.
        """
        extra = sorted(set(got) - set(wanted))
        if extra:
            raise RuntimeError(
                f"PubChem {where}: {len(extra)} returned {what} were not requested (e.g. {extra[:5]}). "
                f"Requested {len(set(wanted))} {what}. Treat this as a filter failure, not as data.")

    # ---- compound properties ----------------------------------------------
    def compound_properties(self, names=None, cids=None, props=DEFAULT_PROPS):
        """Computed/derived properties for compounds given by name and/or CID.

        Returns a flat list of dicts, one per compound resolved. A record from a name lookup carries
        `_query_name` so the caller can map back; a record from a CID lookup carries `_query_cid`.
        Every record gains a normalised `SMILES` key when any SMILES spelling is present (see
        `SMILES_KEYS`) — the API returned `ConnectivitySMILES` for a `CanonicalSMILES` request.

        Honest reporting of failures, which the caller must pass into `limitations`:
          * `self.unmapped_names` — names PubChem could not resolve (HTTP 404 -> no record at all).
          * `self.unmapped_cids`  — CIDs that came back with **none** of the requested properties.
            PubChem returns `{"CID": 999999999}` with HTTP 200 for a nonexistent CID, so a silent
            property-less row is the only signal that the identifier is bad.

        Names are resolved one request at a time (PUG-REST name lookup takes a single name); CIDs are
        batched at `CID_BATCH` per GET.
        """
        props = tuple(props)
        if not props:
            raise ValueError("compound_properties needs at least one property name")
        pstr = ",".join(props)
        out = []
        self.unmapped_names, self.unmapped_cids = [], []

        for name in (names or []):
            body = self.c.get(f"compound/name/{self._quote(name)}/property/{pstr}/JSON")
            recs = ((body or {}).get("PropertyTable", {}) or {}).get("Properties", []) or []
            recs = [r for r in recs if self._has_any(r, props)]
            if not recs:
                self.unmapped_names.append(name)
                continue
            for r in recs:
                rec = self._normalise(r)
                rec["_query_name"] = name
                out.append(rec)

        ids = [int(x) for x in (cids or [])]
        for i in range(0, len(ids), CID_BATCH):
            chunk = ids[i:i + CID_BATCH]
            body = self.c.get(f"compound/cid/{','.join(str(x) for x in chunk)}/property/{pstr}/JSON")
            recs = ((body or {}).get("PropertyTable", {}) or {}).get("Properties", []) or []
            self._assert_subset([r.get("CID") for r in recs if r.get("CID") is not None],
                                chunk, "CIDs", "compound_properties()")
            seen = set()
            for r in recs:
                cid = r.get("CID")
                if not self._has_any(r, props):
                    # HTTP 200 with a CID and nothing else: the identifier does not exist.
                    self.unmapped_cids.append(cid)
                    continue
                seen.add(cid)
                rec = self._normalise(r)
                rec["_query_cid"] = cid
                out.append(rec)
            self.unmapped_cids += [c for c in chunk if c not in seen and c not in self.unmapped_cids]
        return out

    @staticmethod
    def _has_any(rec, props):
        """True when the record carries at least one requested property (CID alone is not a result)."""
        wanted = set(props) | set(SMILES_KEYS)
        return any(rec.get(k) not in (None, "") for k in wanted)

    @staticmethod
    def _normalise(rec):
        """Copy the record and add a `SMILES` alias under whichever spelling the API used."""
        out = dict(rec)
        for k in SMILES_KEYS:
            if rec.get(k):
                out.setdefault("SMILES", rec[k])
                break
        return out

    @staticmethod
    def _quote(s):
        import urllib.parse
        return urllib.parse.quote(str(s).strip(), safe="")

    # ---- bioactivity summary ----------------------------------------------
    def assay_summary(self, cid, max_records=50_000):
        """Per-compound bioactivity summary table for one CID, as a list of dicts.

        The endpoint answers with a column-oriented table,
        `{"Table":{"Columns":{"Column":[...]},"Row":[{"Cell":[...]}]}}`; this zips header to cells so a
        caller never has to index by position. Columns observed for CID 2244: AID, Panel Member ID, SID,
        CID, Activity Outcome, Target Accession, Target GeneID, Activity Value [uM], Activity Name,
        Assay Name, Assay Type, PubMed ID, RNAi. Empty cells become `None`.

        Aspirin (CID 2244) has 6194 rows and benznidazole (CID 31593) 3505, so this is a large pull for
        a well-screened compound: `max_records` caps it and sets `truncated`.

        **These rows are deposited screening outcomes, one per (assay, substance) pair.** They are
        clustered by AID — one qHTS campaign contributes thousands of rows — so any interval over them
        must resample the AID, not the row (`stats.bootstrap_ci(..., cluster=...)`). `Activity Outcome`
        includes "Inactive", which ChEMBL does not carry, but only for compounds that happened to sit in
        a screened library; a missing row is not a negative result.

        A CID with no deposited bioactivity 404s, which returns `[]`.
        """
        body = self.c.get(f"compound/cid/{int(cid)}/assaysummary/JSON")
        table = (body or {}).get("Table") or {}
        cols = ((table.get("Columns") or {}).get("Column")) or []
        rows = table.get("Row") or []
        if not cols:
            self.truncated = False
            return []
        out = []
        for row in rows[:max_records]:
            cells = row.get("Cell") or []
            if len(cells) != len(cols):
                raise RuntimeError(
                    f"PubChem assay_summary(cid={cid}): a row has {len(cells)} cells for "
                    f"{len(cols)} columns, so the header/row zip cannot be trusted. Columns: {cols}")
            out.append({c: (v if v not in ("", None) else None) for c, v in zip(cols, cells)})
        self.truncated = len(rows) > max_records
        # Post-condition: every row must belong to the compound that was asked about.
        if out and "CID" in cols:
            self._assert_subset([r["CID"] for r in out if r.get("CID")], [str(int(cid))],
                                "CIDs", f"assay_summary(cid={cid})")
        return out

    # ---- assays by target --------------------------------------------------
    def aids_for_accession(self, accession):
        """Every PubChem AID whose assay target carries this UniProt/NCBI protein accession.

        Returns a list of ints, sorted, and `[]` (never `None`) when the accession has no assays or does
        not exist — the endpoint 404s in both cases and PubChem does not distinguish them.

        Ground truth: `P68871` (haemoglobin beta) returns 69 AIDs including 910. Beware that an
        accession that looks like a placeholder can be real: `P99999` is human cytochrome c and returns
        10 AIDs.

        No post-condition is asserted on the accession itself, and that is a limitation worth stating:
        an assay's `target` block reports an **NCBI** protein accession (AID 910 -> RefSeq
        `NP_000509.1`, AID 1030 -> GenBank `AAP35567.1`), never a UniProt one, so
        the response carries nothing to check the UniProt accession against. The identifier is in the
        URL path rather than a droppable query parameter, so the ChEMBL failure mode (a silently
        ignored filter returning the unfiltered set) cannot occur here.
        """
        acc = str(accession).strip().upper()
        if not acc:
            return []
        body = self.c.get(f"assay/target/accession/{self._quote(acc)}/aids/JSON")
        aids = ((body or {}).get("IdentifierList") or {}).get("AID") or []
        return sorted({int(a) for a in aids})

    def assay_descriptions(self, aids, max_records=500, chunk=25):
        """Assay metadata for a list of AIDs. Returns a list of dicts, one per AID resolved.

        Each dict carries: `aid`, `name`, `source_db`, `source_id`, `description` (the depositor's
        paragraphs joined), `comment`, `protocol`, `activity_outcome_method`, `project_category`,
        `target_names`, `target_accessions` (NCBI RefSeq/GenBank, not UniProt — see
        `aids_for_accession`), `n_targets`,
        `revision`, `n_results`.

        `max_records` caps the pull and sets `truncated`; a chunk that fails is retried one AID at a
        time and anything still failing is recorded in `self.failed_aids` rather than dropped silently,
        because "we could not ask" and "there is nothing there" are different claims.

        Ground truth: AID 1030 is "qHTS Assay for Inhibitors of Aldehyde Dehydrogenase 1 (ALDH1A1)",
        deposited by NCGC under source id ALDH101.
        """
        ids, seen = [], set()
        for a in aids:
            try:
                v = int(a)
            except (TypeError, ValueError):
                continue
            if v not in seen:
                seen.add(v)
                ids.append(v)
        self.truncated = len(ids) > max_records
        ids = ids[:max_records]
        self.failed_aids = []
        out = []

        def fetch(batch):
            if not batch:
                return
            try:
                body = self.c.get(f"assay/aid/{','.join(str(x) for x in batch)}/description/JSON")
            except RuntimeError:
                if len(batch) == 1:
                    self.failed_aids.append(batch[0])
                    return
                mid = len(batch) // 2
                fetch(batch[:mid])
                fetch(batch[mid:])
                return
            containers = (body or {}).get("PC_AssayContainer") or []
            if not containers:
                self.failed_aids.extend(batch)
                return
            got = []
            for cont in containers:
                descr = ((cont or {}).get("assay") or {}).get("descr") or {}
                rec = self._assay_record(descr)
                if rec.get("aid") is not None:
                    got.append(rec["aid"])
                out.append(rec)
            self._assert_subset(got, batch, "AIDs", "assay_descriptions()")
            self.failed_aids.extend([a for a in batch if a not in set(got)])

        step = max(1, int(chunk))
        for i in range(0, len(ids), step):
            fetch(ids[i:i + step])
        return out

    @staticmethod
    def _assay_record(descr):
        src = ((descr.get("aid_source") or {}).get("db")) or {}
        targets = descr.get("target") or []
        return {
            "aid": ((descr.get("aid") or {}).get("id")),
            "revision": ((descr.get("aid") or {}).get("version")),
            "name": descr.get("name"),
            "source_db": src.get("name"),
            "source_id": ((src.get("source_id") or {}).get("str")),
            "description": PubChem._join(descr.get("description")),
            "comment": PubChem._join(descr.get("comment")),
            "protocol": PubChem._join(descr.get("protocol")),
            # PubChem's activity_outcome_method code; 2 is the confirmatory/dose-response screen used
            # by the qHTS depositions. The integer is not self-describing, so it is passed through.
            "activity_outcome_method": descr.get("activity_outcome_method"),
            "project_category": descr.get("project_category"),
            "target_names": [t.get("name") for t in targets if t.get("name")],
            "target_accessions": [((t.get("mol_id") or {}).get("protein_accession"))
                                  for t in targets if (t.get("mol_id") or {}).get("protein_accession")],
            "n_targets": len(targets),
            "n_results": len(descr.get("results") or []),
        }

    @staticmethod
    def _join(v):
        """`description`, `comment` and `protocol` arrive as lists of paragraph strings (often with
        empty strings used as blank lines), not as a single string."""
        if v is None:
            return None
        if isinstance(v, str):
            return v.strip() or None
        return ("\n".join(str(x) for x in v).strip()) or None

    def provenance(self):
        return self.c.provenance()
