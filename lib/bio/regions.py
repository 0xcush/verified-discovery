"""Latin America & the Caribbean reference used across biotech briefs."""
COUNTRIES = [
    ("MX", "MEX", "Mexico"), ("GT", "GTM", "Guatemala"), ("BZ", "BLZ", "Belize"), ("HN", "HND", "Honduras"),
    ("SV", "SLV", "El Salvador"), ("NI", "NIC", "Nicaragua"), ("CR", "CRI", "Costa Rica"), ("PA", "PAN", "Panama"),
    ("CU", "CUB", "Cuba"), ("DO", "DOM", "Dominican Republic"), ("HT", "HTI", "Haiti"), ("JM", "JAM", "Jamaica"),
    ("PR", "PRI", "Puerto Rico"), ("TT", "TTO", "Trinidad and Tobago"), ("CO", "COL", "Colombia"),
    ("VE", "VEN", "Venezuela"), ("GY", "GUY", "Guyana"), ("SR", "SUR", "Suriname"), ("EC", "ECU", "Ecuador"),
    ("PE", "PER", "Peru"), ("BO", "BOL", "Bolivia"), ("BR", "BRA", "Brazil"), ("PY", "PRY", "Paraguay"),
    ("UY", "URY", "Uruguay"), ("AR", "ARG", "Argentina"), ("CL", "CHL", "Chile"),
]
ISO2 = [c[0] for c in COUNTRIES]
ISO3 = {c[0]: c[1] for c in COUNTRIES}
NAME = {c[0]: c[2] for c in COUNTRIES}
NAME_TO_ISO2 = {c[2]: c[0] for c in COUNTRIES}

# Pathogens and diseases with high regional burden and thin commercial pipelines.
#
# Every identifier here was resolved against its own service on 2026-10-17 and `ontology_label` records
# the name that service returned. That is not bookkeeping: `schistosomiasis` carried
# **MONDO_0018870, which is "arterial calcification of infancy"** — a live id that resolves, answers,
# and returns 664 associated targets for an unrelated genetic disorder. Nothing in a pipeline can catch
# that, because the query succeeds. It is now MONDO_0015254, and `tests/test_regions.py` asserts every
# id against the label beside it, so the next wrong one fails a test instead of a brief.
#
# `taxid` is the species; `uniprot_proteome` may be a strain-level reference proteome of that species.
# For T. cruzi the pair is deliberate and they differ: taxon 5693 is the species, while UP000002296 is
# taxon 353153, strain CL Brener. Filter UniProt by the proteome, not by the species taxon, and never
# join the two on a taxon id. STRING does the same substitution: `species=5693` resolves to 353153.
NTD = {
    "chagas": {"disease": "Chagas disease", "pathogen": "Trypanosoma cruzi", "taxid": 5693,
               "uniprot_proteome": "UP000002296", "proteome_taxid": 353153,
               "proteome_strain": "strain CL Brener",
               "efo": "EFO_0008559", "ontology_label": "American trypanosomiasis", "mesh": "D014355",
               "drugs": ["benznidazole", "nifurtimox"]},
    "leishmaniasis_cutaneous": {"disease": "Cutaneous leishmaniasis", "pathogen": "Leishmania braziliensis",
                                "taxid": 5660, "uniprot_proteome": "UP000007258", "proteome_taxid": 5660,
                                "efo": "MONDO_0005446", "ontology_label": "cutaneous leishmaniasis"},
    "leishmaniasis_visceral": {"disease": "Visceral leishmaniasis", "pathogen": "Leishmania infantum",
                               "taxid": 5671, "uniprot_proteome": "UP000008153", "proteome_taxid": 5671,
                               "efo": "MONDO_0005445", "ontology_label": "visceral leishmaniasis"},
    "dengue": {"disease": "Dengue", "pathogen": "Dengue virus", "taxid": 12637,
               "efo": "MONDO_0005502", "ontology_label": "dengue disease"},
    "schistosomiasis": {"disease": "Schistosomiasis", "pathogen": "Schistosoma mansoni", "taxid": 6183,
                        "uniprot_proteome": "UP000008854", "proteome_taxid": 6183,
                        # Was MONDO_0018870 until 2026-10-17: that id is "arterial calcification of
                        # infancy". It resolved, answered, and was wrong.
                        "efo": "MONDO_0015254", "ontology_label": "schistosomiasis"},
}
