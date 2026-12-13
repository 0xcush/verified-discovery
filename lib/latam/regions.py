"""Country reference for Latin America & the Caribbean (GBIF uses ISO-3166-1 alpha-2)."""
COUNTRIES = [
    # iso2, iso3, name, subregion
    ("MX", "MEX", "Mexico", "North America"),
    ("GT", "GTM", "Guatemala", "Central America"),
    ("BZ", "BLZ", "Belize", "Central America"),
    ("HN", "HND", "Honduras", "Central America"),
    ("SV", "SLV", "El Salvador", "Central America"),
    ("NI", "NIC", "Nicaragua", "Central America"),
    ("CR", "CRI", "Costa Rica", "Central America"),
    ("PA", "PAN", "Panama", "Central America"),
    ("CU", "CUB", "Cuba", "Caribbean"),
    ("DO", "DOM", "Dominican Republic", "Caribbean"),
    ("HT", "HTI", "Haiti", "Caribbean"),
    ("JM", "JAM", "Jamaica", "Caribbean"),
    ("PR", "PRI", "Puerto Rico", "Caribbean"),
    ("TT", "TTO", "Trinidad and Tobago", "Caribbean"),
    ("CO", "COL", "Colombia", "South America"),
    ("VE", "VEN", "Venezuela", "South America"),
    ("GY", "GUY", "Guyana", "South America"),
    ("SR", "SUR", "Suriname", "South America"),
    ("EC", "ECU", "Ecuador", "South America"),
    ("PE", "PER", "Peru", "South America"),
    ("BO", "BOL", "Bolivia", "South America"),
    ("BR", "BRA", "Brazil", "South America"),
    ("PY", "PRY", "Paraguay", "South America"),
    ("UY", "URY", "Uruguay", "South America"),
    ("AR", "ARG", "Argentina", "South America"),
    ("CL", "CHL", "Chile", "South America"),
]
ISO2 = [c[0] for c in COUNTRIES]
ISO3 = {c[0]: c[1] for c in COUNTRIES}
NAME = {c[0]: c[2] for c in COUNTRIES}
SUBREGION = {c[0]: c[3] for c in COUNTRIES}
NAME_TO_ISO2 = {c[2].lower(): c[0] for c in COUNTRIES}
# Approximate land area, km2 (World Bank 2022) for density normalisation.
AREA_KM2 = {"MX": 1943950, "GT": 107160, "BZ": 22810, "HN": 111890, "SV": 20720, "NI": 120340,
            "CR": 51060, "PA": 74340, "CU": 103800, "DO": 48320, "HT": 27560, "JM": 10830,
            "PR": 8870, "TT": 5130, "CO": 1109500, "VE": 882050, "GY": 196850, "SR": 156000,
            "EC": 248360, "PE": 1280000, "BO": 1083300, "BR": 8358140, "PY": 397300,
            "UY": 175020, "AR": 2736690, "CL": 743532}
# Bounding box of the region (minLon, minLat, maxLon, maxLat), handy for WKT filters.
BBOX = (-118.5, -56.5, -34.0, 33.0)
