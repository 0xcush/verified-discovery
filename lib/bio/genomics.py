"""Population genomics: gnomAD allele frequencies and GWAS Catalog study ancestry.

Traps: gnomAD's 'amr' label means 'admixed American' sample set, which is not the same as 'Latin American
population'; GWAS Catalog ancestry strings are semi-structured. State what a label actually covers.

A second trap, measured rather than assumed: the set of ancestry groups a variant carries depends on
which call set the row came from, not only on gnomAD's version. See `ANCESTRY` and
`GnomAD.missense_table`.
"""
import re

from .http import Cached

# gnomAD genetic-ancestry group codes (v4). 'amr' = admixed American.
#
# `ami` (Amish) was missing until 2026-10-17 and was found by asserting this dict against what the API
# actually returns, on CYP2C9: the GENOME call set carries 10 groups including `ami`, while the EXOME
# call set carries 9 and never includes it. So the set of ancestry groups is not a property of gnomAD
# v4 — it is a property of the call set a given row came from. A caller that sums allele counts over
# `ANCESTRY` to reconstruct a row's total will come up short on exactly the genome rows, and a caller
# that iterates this dict to build a per-group table will silently omit a group that exists for some
# of its variants and not others. `missense_table`'s meta reports the call-set mix for this reason.
ANCESTRY = {"afr": "African/African-American", "ami": "Amish", "amr": "Admixed American",
            "asj": "Ashkenazi Jewish", "eas": "East Asian", "fin": "Finnish",
            "nfe": "Non-Finnish European", "sas": "South Asian", "mid": "Middle Eastern",
            "remaining": "Remaining"}
# Which groups each v4 call set reports, measured on CYP2C9 on 2026-10-17. Check a row's `source`
# before assuming a group is absent from the data rather than absent from that call set.
ANCESTRY_BY_CALL_SET = {"exome": tuple(k for k in ANCESTRY if k != "ami"),
                        "genome": tuple(ANCESTRY)}


class GnomAD:
    def __init__(self, sleep=0.3):
        self.c = Cached("gnomad", "https://gnomad.broadinstitute.org", sleep=sleep)

    def query(self, gql, variables=None):
        body = self.c.post("api", {"query": gql, "variables": variables or {}})
        if body and body.get("errors"):
            raise RuntimeError(f"gnomAD error: {body['errors'][:1]}")
        return (body or {}).get("data")

    def gene_variants(self, symbol, dataset="gnomad_r4", reference_genome="GRCh38"):
        """Variants in a gene with per-ancestry allele counts. Large genes return a lot; cache absorbs it."""
        gql = """query($s:String!,$ds:DatasetId!,$rg:ReferenceGenomeId!){
          gene(gene_symbol:$s,reference_genome:$rg){gene_id symbol canonical_transcript_id
            variants(dataset:$ds){variant_id consequence hgvsp hgvsc transcript_id rsids flags
              genome{ac an populations{id ac an}} exome{ac an populations{id ac an}}}}}"""
        return self.query(gql, {"s": symbol, "ds": dataset, "rg": reference_genome})

    def missense_table(self, symbol, dataset="gnomad_r4", reference_genome="GRCh38",
                       canonical_only=True):
        """Missense variants of a gene as rows ready for protein-level scoring.

        Each row has `variant_id`, `transcript_id`, `pos`, `wt`, `mt` (one-letter, 1-based **transcript
        protein** coordinates), `hgvsp`, `flags`, and per-ancestry `ac`/`an`/`af` under `pop`, plus the
        overall `ac`/`an`/`af`. Exome counts are used when present and genome counts otherwise; which one
        a row used is recorded in `source`, because the two call sets have different sample sizes and
        mixing them without saying so is a silent confounder.

        Returns ``(rows, meta)``. `meta` reports `n_variants`, `n_missense`, `n_unparsed_hgvsp`,
        `n_dropped_non_canonical` and `canonical_transcript_id`. The caller must report the drop counts:
        the protein coordinates are only valid for the transcript the variant was annotated against, so
        scoring a non-canonical row against the canonical sequence is exactly the isoform error that
        produces plausible, wrong answers.

        `meta` also counts the call-set mix, because the warning above was given without a number to
        report. Measured on CYP2C9 in gnomad_r4 on 2026-10-17: of 869 canonical missense rows, **821
        came from the exome call set at a median AN of 1,461,604 and 48 from the genome call set at a
        median AN of 152,156 — a 9.6-fold difference in sample size within one gene.** An allele
        frequency is comparable across those rows; its precision is not, and a count pooled over them
        is a count over two different denominators. `n_exome`, `n_genome`, `an_median_exome`,
        `an_median_genome` and `an_median_ratio` are there to be reported. A contrast taken *within* a
        variant (one ancestry group against another on the same row) is unaffected, since both groups
        come from the same call set for that row; an aggregate taken *across* variants is not.
        """
        d = self.gene_variants(symbol, dataset=dataset, reference_genome=reference_genome) or {}
        gene = d.get("gene") or {}
        canon = gene.get("canonical_transcript_id")
        variants = gene.get("variants") or []
        rows, n_mis, n_bad, n_noncanon = [], 0, 0, 0
        for v in variants:
            if v.get("consequence") != "missense_variant":
                continue
            n_mis += 1
            if canonical_only and canon and v.get("transcript_id") != canon:
                n_noncanon += 1
                continue
            sub = parse_hgvsp(v.get("hgvsp"))
            if not sub:
                n_bad += 1
                continue
            pos, wt, mt = sub
            cs = v.get("exome") or v.get("genome") or {}
            src = "exome" if v.get("exome") else ("genome" if v.get("genome") else None)
            pop = {}
            for pp in cs.get("populations") or []:
                an = pp.get("an") or 0
                pop[pp["id"]] = {"ac": pp.get("ac"), "an": an,
                                 "af": (pp.get("ac") / an) if an else None}
            an_all = cs.get("an") or 0
            rows.append({"variant_id": v.get("variant_id"), "transcript_id": v.get("transcript_id"),
                         "hgvsp": v.get("hgvsp"), "pos": pos, "wt": wt, "mt": mt,
                         "flags": v.get("flags") or [], "source": src,
                         "ac": cs.get("ac"), "an": an_all,
                         "af": (cs.get("ac") / an_all) if an_all else None, "pop": pop})
        def _median(xs):
            xs = sorted(x for x in xs if x)
            if not xs:
                return None
            m = len(xs) // 2
            return float(xs[m]) if len(xs) % 2 else float((xs[m - 1] + xs[m]) / 2)

        an_ex = _median([r["an"] for r in rows if r["source"] == "exome"])
        an_ge = _median([r["an"] for r in rows if r["source"] == "genome"])
        n_ex = sum(1 for r in rows if r["source"] == "exome")
        n_ge = sum(1 for r in rows if r["source"] == "genome")
        return rows, {"gene": gene.get("symbol"), "gene_id": gene.get("gene_id"),
                      "canonical_transcript_id": canon, "dataset": dataset,
                      "n_variants": len(variants), "n_missense": n_mis,
                      "n_unparsed_hgvsp": n_bad, "n_dropped_non_canonical": n_noncanon,
                      "n_rows": len(rows),
                      "n_exome": n_ex, "n_genome": n_ge,
                      "an_median_exome": an_ex, "an_median_genome": an_ge,
                      "an_median_ratio": (round(an_ex / an_ge, 2) if an_ex and an_ge else None),
                      "call_set_note": (
                          f"{n_ex} rows from the exome call set (median AN {an_ex:,.0f}) and {n_ge} "
                          f"from the genome call set (median AN {an_ge:,.0f}), a "
                          f"{an_ex / an_ge:.1f}-fold difference in sample size; report this before "
                          f"pooling an aggregate across variants"
                          if n_ex and n_ge and an_ex and an_ge else None)}

    def provenance(self):
        return self.c.provenance()


AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
       "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
       "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}
_HGVSP = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")


def parse_hgvsp(hgvsp):
    """``'p.Leu515Pro'`` -> ``(515, 'L', 'P')``. Returns None for anything that is not a clean
    single-residue substitution between two standard amino acids (so synonymous, frameshift, nonsense,
    extension and three-letter codes outside the standard 20 are refused rather than guessed at)."""
    if not hgvsp:
        return None
    m = _HGVSP.match(hgvsp.strip())
    if not m:
        return None
    wt, pos, mt = AA3.get(m.group(1)), int(m.group(2)), AA3.get(m.group(3))
    if not wt or not mt or wt == mt:
        return None
    return pos, wt, mt


class GWASCatalog:
    def __init__(self, sleep=0.15):
        self.c = Cached("gwas", "https://www.ebi.ac.uk/gwas/api/v2", sleep=sleep)

    def studies(self, size=100, max_records=5000, **params):
        out, page = [], 0
        while len(out) < max_records:
            body = self.c.get("studies", size=size, page=page, **params)
            if not body:
                break
            items = (body.get("_embedded") or {}).get("studies", [])
            out += items
            page += 1
            total_pages = (body.get("page") or {}).get("totalPages", 0)
            if not items or page >= total_pages:
                break
        return out

    def provenance(self):
        return self.c.provenance()
