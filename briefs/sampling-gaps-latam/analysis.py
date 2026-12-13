#!/usr/bin/env python3
"""Where are Latin America's GBIF data deserts?

Falsifiable questions
1. Which of the 26 LATAM countries has the lowest georeferenced occurrence
   density (records / km²), all-time and for years 2015–2025?
2. Did the gap between the best- and worst-covered countries widen from
   2000–2004 to 2020–2024? Gap = ratio of maximum to minimum country density
   in that window. A widening is a 95% country-bootstrap interval for
   log2(ratio_late / ratio_early) that lies entirely above 0. Gini of the 26
   densities is the distributional companion. Both are scale-free: raw
   records grew everywhere, so the absolute gap (max − min) is reported but
   is not the decision statistic.

Effort controls
- Densities are per km² (null: records proportional to land area).
- Location quotient = country density / area-weighted regional density.
- Sensitivities: drop the iNaturalist research dataset; preserved specimens
  only; drop Caribbean countries; Animalia-only and Plantae-only rankings.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
import time
import unicodedata
from pathlib import Path

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2

sys.path.insert(0, "lib")
from latam import plot
from latam.brief import validate_result
from latam.gbif import GBIF
from latam.regions import AREA_KM2, ISO2, NAME, SUBREGION

INAT_KEY = "50c9509d-22c7-4a22-a47d-8c48425ef4a7"
EBIRD_KEY = "4fa7b334-ce0d-4e88-aaae-2e0c138d049e"
KINGDOM = {
    "1": "Animalia",
    "2": "Archaea",
    "3": "Bacteria",
    "4": "Chromista",
    "5": "Fungi",
    "6": "Plantae",
    "7": "Protozoa",
    "8": "Viruses",
}
WINDOWS = [(2000, 2004), (2005, 2009), (2010, 2014), (2015, 2019), (2020, 2024)]
SINCE = (2015, 2025)
N_BOOT = 4000
SEED = 42
ADMIN_ISOS = ["BR", "MX", "CO", "PE", "AR"]

# Admin-1 land area (km²). Source: Wikidata P2046 for first-level units
# contained by the country (P150), queried 2026-10-16, except:
#   * Tierra del Fuego is the Isla Grande sector only (21,571 km²). The
#     Wikidata figure (987,168 km²) includes the Antarctic claim, which is
#     absent from World Bank land area for Argentina and is not the land
#     GBIF points from this province usually refer to.
#   * Ciudad Autónoma de Buenos Aires (203.3 km², Wikidata Q1486) was missing
#     from the P150 result set and is added.
ADMIN = {
    "BR": [
        ("acre", "Acre", 152581.0),
        ("alagoas", "Alagoas", 27767.0),
        ("amapa", "Amapá", 142814.6),
        ("amazonas", "Amazonas", 1559167.9),
        ("bahia", "Bahia", 565733.0),
        ("ceara", "Ceará", 146348.3),
        ("distrito-federal", "Distrito Federal", 5760.8),
        ("espirito-santo", "Espírito Santo", 46077.5),
        ("goias", "Goiás", 340086.0),
        ("maranhao", "Maranhão", 331983.2),
        ("mato-grosso", "Mato Grosso", 903357.0),
        ("mato-grosso-do-sul", "Mato Grosso do Sul", 357145.5),
        ("minas-gerais", "Minas Gerais", 586514.0),
        ("para", "Pará", 1245870.7),
        ("paraiba", "Paraíba", 56584.6),
        ("parana", "Paraná", 199314.9),
        ("pernambuco", "Pernambuco", 98937.8),
        ("piaui", "Piauí", 251755.5),
        ("rio-de-janeiro", "Rio de Janeiro", 43696.1),
        ("rio-grande-do-norte", "Rio Grande do Norte", 53306.8),
        ("rio-grande-do-sul", "Rio Grande do Sul", 281707.1),
        ("rondonia", "Rondônia", 237765.3),
        ("roraima", "Roraima", 223644.5),
        ("santa-catarina", "Santa Catarina", 95730.7),
        ("sao-paulo", "São Paulo", 248209.4),
        ("sergipe", "Sergipe", 22050.3),
        ("tocantins", "Tocantins", 278420.7),
    ],
    "MX": [
        ("aguascalientes", "Aguascalientes", 5617.8),
        ("baja-california", "Baja California", 71450.0),
        ("baja-california-sur", "Baja California Sur", 73909.0),
        ("campeche", "Campeche", 57484.9),
        ("chiapas", "Chiapas", 73311.0),
        ("chihuahua", "Chihuahua", 247455.0),
        ("coahuila", "Coahuila", 151595.0),
        ("colima", "Colima", 5626.9),
        ("durango", "Durango", 123317.0),
        ("guanajuato", "Guanajuato", 30607.0),
        ("guerrero", "Guerrero", 63596.0),
        ("hidalgo", "Hidalgo", 20821.4),
        ("jalisco", "Jalisco", 78588.0),
        ("cdmx", "Ciudad de México", 1485.0),
        ("michoacan", "Michoacán", 58599.0),
        ("morelos", "Morelos", 4879.0),
        ("nayarit", "Nayarit", 27857.0),
        ("nuevo-leon", "Nuevo León", 64156.0),
        ("oaxaca", "Oaxaca", 93793.0),
        ("puebla", "Puebla", 34306.0),
        ("queretaro", "Querétaro", 11699.0),
        ("quintana-roo", "Quintana Roo", 44705.0),
        ("san-luis-potosi", "San Luis Potosí", 60983.0),
        ("sinaloa", "Sinaloa", 57377.0),
        ("sonora", "Sonora", 179503.0),
        ("mexico", "Estado de México", 22351.0),
        ("tabasco", "Tabasco", 24738.0),
        ("tamaulipas", "Tamaulipas", 80175.0),
        ("tlaxcala", "Tlaxcala", 3991.0),
        ("veracruz", "Veracruz", 71820.0),
        ("yucatan", "Yucatán", 39612.0),
        ("zacatecas", "Zacatecas", 75539.0),
    ],
    "CO": [
        ("amazonas", "Amazonas", 109665.0),
        ("antioquia", "Antioquia", 63612.0),
        ("arauca", "Arauca", 23818.0),
        ("san-andres", "San Andrés y Providencia", 52.5),
        ("atlantico", "Atlántico", 3388.0),
        ("bogota", "Bogotá", 1578.0),
        ("bolivar", "Bolívar", 25978.0),
        ("boyaca", "Boyacá", 23189.0),
        ("caldas", "Caldas", 7888.0),
        ("caqueta", "Caquetá", 88965.0),
        ("casanare", "Casanare", 44995.0),
        ("cauca", "Cauca", 29308.0),
        ("cesar", "Cesar", 22905.0),
        ("choco", "Chocó", 46530.0),
        ("cordoba", "Córdoba", 25020.0),
        ("cundinamarca", "Cundinamarca", 22623.0),
        ("guainia", "Guainía", 72238.0),
        ("guaviare", "Guaviare", 53460.0),
        ("huila", "Huila", 19890.0),
        ("la-guajira", "La Guajira", 20848.0),
        ("magdalena", "Magdalena", 23188.0),
        ("meta", "Meta", 85635.0),
        ("narino", "Nariño", 33268.0),
        ("norte-de-santander", "Norte de Santander", 21658.0),
        ("putumayo", "Putumayo", 24885.0),
        ("quindio", "Quindío", 1845.0),
        ("risaralda", "Risaralda", 3600.0),
        ("santander", "Santander", 30537.0),
        ("sucre", "Sucre", 10917.0),
        ("tolima", "Tolima", 23562.0),
        ("valle-del-cauca", "Valle del Cauca", 22140.0),
        ("vaupes", "Vaupés", 54135.0),
        ("vichada", "Vichada", 100242.0),
    ],
    "PE": [
        ("amazonas", "Amazonas", 39249.1),
        ("apurimac", "Apurímac", 20895.8),
        ("arequipa", "Arequipa", 63345.4),
        ("ayacucho", "Ayacucho", 43821.1),
        ("cajamarca", "Cajamarca", 33304.3),
        ("callao", "Callao", 145.9),
        ("cusco", "Cusco", 71986.5),
        ("huancavelica", "Huancavelica", 22125.2),
        ("huanuco", "Huánuco", 37265.8),
        ("ica", "Ica", 21327.8),
        ("junin", "Junín", 44328.8),
        ("la-libertad", "La Libertad", 25499.9),
        ("lambayeque", "Lambayeque", 14231.0),
        ("lima", "Lima", 34828.1),
        ("loreto", "Loreto", 368773.2),
        ("madre-de-dios", "Madre de Dios", 85300.5),
        ("moquegua", "Moquegua", 15734.0),
        ("pasco", "Pasco", 25025.8),
        ("piura", "Piura", 35657.5),
        ("puno", "Puno", 71999.0),
        ("san-martin", "San Martín", 51288.1),
        ("tacna", "Tacna", 16075.9),
        ("tumbes", "Tumbes", 4669.2),
        ("ucayali", "Ucayali", 102199.3),
        ("ancash", "Áncash", 35889.9),
    ],
    "AR": [
        ("buenos-aires", "Buenos Aires", 307571.0),
        ("catamarca", "Catamarca", 102602.0),
        ("chaco", "Chaco", 99633.0),
        ("chubut", "Chubut", 224686.0),
        ("cordoba", "Córdoba", 165321.0),
        ("corrientes", "Corrientes", 88199.0),
        ("entre-rios", "Entre Ríos", 78781.0),
        ("formosa", "Formosa", 72066.0),
        ("jujuy", "Jujuy", 53219.0),
        ("la-pampa", "La Pampa", 143440.0),
        ("la-rioja", "La Rioja", 89680.0),
        ("mendoza", "Mendoza", 148827.0),
        ("misiones", "Misiones", 29801.0),
        ("neuquen", "Neuquén", 94078.0),
        ("rio-negro", "Río Negro", 203013.0),
        ("salta", "Salta", 155488.0),
        ("san-juan", "San Juan", 89651.0),
        ("san-luis", "San Luis", 76748.0),
        ("santa-cruz", "Santa Cruz", 243943.0),
        ("santa-fe", "Santa Fe", 133007.0),
        ("santiago-del-estero", "Santiago del Estero", 136351.0),
        ("tierra-del-fuego", "Tierra del Fuego", 21571.0),
        ("tucuman", "Tucumán", 22524.0),
        ("caba", "Ciudad Autónoma de Buenos Aires", 203.3),
    ],
}

# Extra strings, already in the form norm() produces, mapped to slugs.
EXTRA_ALIASES = {
    "BR": {
        "df": "distrito-federal",
        "federal district": "distrito-federal",
        "brasilia": "distrito-federal",
        "brasilia df": "distrito-federal",
        "ac": "acre",
        "al": "alagoas",
        "ap": "amapa",
        "am": "amazonas",
        "ba": "bahia",
        "ce": "ceara",
        "es": "espirito-santo",
        "go": "goias",
        "ma": "maranhao",
        "mt": "mato-grosso",
        "ms": "mato-grosso-do-sul",
        "mg": "minas-gerais",
        "pa": "para",
        "pb": "paraiba",
        "pr": "parana",
        "pe": "pernambuco",
        "pi": "piaui",
        "rj": "rio-de-janeiro",
        "rn": "rio-grande-do-norte",
        "rs": "rio-grande-do-sul",
        "ro": "rondonia",
        "rr": "roraima",
        "sc": "santa-catarina",
        "sp": "sao-paulo",
        "se": "sergipe",
        "to": "tocantins",
    },
    "MX": {
        "veracruz de ignacio de la llave": "veracruz",
        "veracruz llave": "veracruz",
        "michoacan de ocampo": "michoacan",
        "coahuila de zaragoza": "coahuila",
        "queretaro de arteaga": "queretaro",
        "mexico city": "cdmx",
        "ciudad de mexico": "cdmx",
        "distrito federal": "cdmx",
        "federal district": "cdmx",
        "df": "cdmx",
        "cdmx": "cdmx",
        "cmx": "cdmx",
        "mexico d f": "cdmx",
        "mexico df": "cdmx",
        "d f": "cdmx",
        "estado de mexico": "mexico",
        "edomex": "mexico",
        "mex": "mexico",
        "mexico": "mexico",
        "san luis": "san-luis-potosi",
        "baja california norte": "baja-california",
        "quintana roo": "quintana-roo",
        "nuevo leon": "nuevo-leon",
        "san luis potosi": "san-luis-potosi",
        "baja california sur": "baja-california-sur",
    },
    "CO": {
        "bogota": "bogota",
        "bogota dc": "bogota",
        "bogota d c": "bogota",
        "bogota d c colombia": "bogota",
        "santa fe de bogota": "bogota",
        "distrito capital": "bogota",
        "distrito capital de bogota": "bogota",
        "san andres": "san-andres",
        "san andres y providencia": "san-andres",
        "san andres providencia y santa catalina": "san-andres",
        "san andres providencia santa catalina": "san-andres",
        "archipielago de san andres": "san-andres",
        "archipielago de san andres providencia y santa catalina": "san-andres",
        "islas de san andres y providencia": "san-andres",
        "san andres island": "san-andres",
        "norte de santander": "norte-de-santander",
        "valle del cauca": "valle-del-cauca",
        "valle": "valle-del-cauca",
        "la guajira": "la-guajira",
        "guajira": "la-guajira",
        "bogota capital district": "bogota",
        "bogota district capital": "bogota",
    },
    "PE": {
        "cuzco": "cusco",
        "cusco": "cusco",
        "cuzco cusco": "cusco",
        "cusco cuzco": "cusco",
        "callao": "callao",
        "provincia constitucional del callao": "callao",
        "constitutional province of callao": "callao",
        "lima metropolitana": "lima",
        "lima province": "lima",
        "municipalidad metropolitana de lima": "lima",
        "ancash": "ancash",
        "huanuco": "huanuco",
        "junin": "junin",
        "san martin": "san-martin",
        "apurimac": "apurimac",
        "madre de dios": "madre-de-dios",
        "el callao": "callao",
    },
    "AR": {
        "caba": "caba",
        "c a b a": "caba",
        "capital federal": "caba",
        "ciudad autonoma de buenos aires": "caba",
        "ciudad de buenos aires": "caba",
        "buenos aires city": "caba",
        "buenos aires df": "caba",
        "buenos aires": "buenos-aires",
        "bs as": "buenos-aires",
        "tierra del fuego": "tierra-del-fuego",
        "tierra del fuego antartida e islas del atlantico sur": "tierra-del-fuego",
        "tierra del fuego antarctica and south atlantic islands": "tierra-del-fuego",
        "tierra del fuego antartida": "tierra-del-fuego",
        "tdf": "tierra-del-fuego",
        "santiago del estero": "santiago-del-estero",
        "entre rios": "entre-rios",
        "rio negro": "rio-negro",
        "la pampa": "la-pampa",
        "la rioja": "la-rioja",
        "san juan": "san-juan",
        "san luis": "san-luis",
        "santa cruz": "santa-cruz",
        "santa fe": "santa-fe",
        "autonomous city of buenos aires": "caba",
        "ciudad autonoma de buenos aires": "caba",
    },
}

PREFIXES = tuple(sorted([
    "provincia constitucional del ",
    "territorio federal de ",
    "archipielago de ",
    "departamento del ",
    "departamento de ",
    "provincia del ",
    "provincia de ",
    "territorio de ",
    "territory of ",
    "department of ",
    "estado de ",
    "estado do ",
    "estado da ",
    "region de ",
    "regiao de ",
    "state of ",
    "etat du ",
    "etat de ",
    "etat do ",
    "t f de ",
    "t f do ",
    "tf de ",
    "est do ",
    "est da ",
    "est de ",
    "depto de ",
    "dpto de ",
    "prov de ",
], key=len, reverse=True))

SUFFIXES = (
    "department", "departamento", "provincia", "territory", "territorio",
    "departement",     "province", "region", "regiao", "state", "dept", "prov",
)

STOP = {
    "de", "del", "la", "las", "los", "el", "y", "e", "do", "da", "das", "dos",
    "of", "the", "and", "ignacio", "llave", "zaragoza", "ocampo", "arteaga",
}

REJECT = {
    "", "unknown", "not stated", "not specified", "na", "n a", "null", "none",
    "sin dato", "sin datos", "desconocido", "desconocida", "ignorado",
    "no disponible", "nd", "s d", "sd", "no aplica", "not applicable",
    "unspecified", "nao informado", "sin informacion", "sin localidad",
    "indefinido", "indeterminado", "no determinado", "not known",
    "desconhecida", "ignorada", "s i", "si",
}

BAD_TOKENS = {
    "divisa", "border", "limite", "fronteira", "road", "km", "municipio",
    "municipality", "between", "vicinity", "near",
}


def norm(s: str) -> str:
    s = fix_mojibake(s)
    s = unicodedata.normalize("NFKD", s)
    s = "".join(c for c in s if not unicodedata.combining(c))
    s = s.lower()
    s = re.sub(r"[^a-z0-9]+", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def fix_mojibake(s: str) -> str:
    if "Ã" in s or "Â" in s:
        try:
            return s.encode("latin1").decode("utf-8")
        except (UnicodeEncodeError, UnicodeDecodeError):
            return s
    return s


def strip_admin(s: str) -> str:
    changed = True
    while changed and s:
        changed = False
        for p in PREFIXES:
            if s.startswith(p):
                s = s[len(p):].strip()
                changed = True
                break
        if not s:
            break
        for suf in SUFFIXES:
            if s.endswith(" " + suf):
                s = s[: -(len(suf) + 1)].strip()
                changed = True
                break
    return s


def build_matchers():
    alias = {iso: {} for iso in ADMIN}
    tokens = {iso: {} for iso in ADMIN}
    for iso, units in ADMIN.items():
        for slug, display, _area in units:
            keys = {norm(display), slug.replace("-", " ")}
            for k in keys:
                alias[iso][k] = slug
            tokens[iso][slug] = set()
            for k in keys:
                tokens[iso][slug].update(k.split())
        for k, slug in EXTRA_ALIASES[iso].items():
            if slug not in tokens[iso]:
                raise KeyError(f"{iso} extra alias to unknown {slug}")
            if k in alias[iso] and alias[iso][k] != slug:
                raise KeyError(f"{iso} alias clash on {k!r}")
            alias[iso][k] = slug
            tokens[iso][slug].update(k.split())
    return alias, tokens


ALIASES, UNIT_TOKENS = build_matchers()


def match_state(iso: str, raw: str):
    if raw is None:
        return None
    if any(ch in raw for ch in "/|;?"):
        return None
    n = norm(raw)
    if any(ch.isdigit() for ch in raw) and n not in ALIASES[iso]:
        return None
    if n in REJECT:
        return None
    if any(tok in BAD_TOKENS for tok in n.split()):
        return None
    if n in ALIASES[iso]:
        return ALIASES[iso][n]
    s = strip_admin(n)
    if not s or s in REJECT:
        return None
    if s in ALIASES[iso]:
        return ALIASES[iso][s]
    cands = []
    for alias, slug in ALIASES[iso].items():
        if s.startswith(alias + " "):
            cands.append((len(alias), slug, alias))
    if not cands:
        return None
    cands.sort(key=lambda t: t[0], reverse=True)
    length, slug, alias = cands[0]
    if any(c[0] == length and c[1] != slug for c in cands):
        return None
    rest = s[len(alias):].strip().split()
    allowed = STOP | UNIT_TOKENS[iso][slug]
    if all(tok in allowed for tok in rest):
        return slug
    return None


def _self_test_matcher():
    cases = [
        ("BR", "São Paulo", "sao-paulo"),
        ("BR", "Estado de São Paulo", "sao-paulo"),
        ("BR", "Mato Grosso do Sul", "mato-grosso-do-sul"),
        ("BR", "Mato Grosso", "mato-grosso"),
        ("BR", "Paraíba", "paraiba"),
        ("BR", "Paraiba do Sul", None),
        ("BR", "Amazonas/Rondonia", None),
        ("BR", "Distrito Federal", "distrito-federal"),
        ("BR", "SÃ£o Paulo", "sao-paulo"),
        ("MX", "Veracruz de Ignacio de la Llave", "veracruz"),
        ("MX", "Ciudad de México", "cdmx"),
        ("MX", "Estado de México", "mexico"),
        ("MX", "México", "mexico"),
        ("MX", "Mexico City", "cdmx"),
        ("MX", "Distrito Federal", "cdmx"),
        ("MX", "Baja California Sur", "baja-california-sur"),
        ("MX", "Baja California", "baja-california"),
        ("MX", "Baja California Sur (State)", "baja-california-sur"),
        ("PE", "Cuzco [Cusco]", "cusco"),
        ("PE", "Cusco", "cusco"),
        ("PE", "Cuzco Department", "cusco"),
        ("PE", "Lima Department", "lima"),
        ("PE", "Provincia Constitucional del Callao", "callao"),
        ("AR", "Ciudad Autónoma de Buenos Aires", "caba"),
        ("AR", "Buenos Aires", "buenos-aires"),
        ("AR", "Provincia de Buenos Aires", "buenos-aires"),
        ("AR", "Tierra Del Fuego", "tierra-del-fuego"),
        ("CO", "Valle del Cauca", "valle-del-cauca"),
        ("CO", "Cauca", "cauca"),
        ("CO", "Norte de Santander", "norte-de-santander"),
        ("CO", "Santander", "santander"),
        ("CO", "Bogotá D.C.", "bogota"),
        ("CO", "[Not Stated]", None),
        ("CO", "San Andrés de Tumaco", None),
    ]
    for iso, raw, expect in cases:
        got = match_state(iso, raw)
        if got != expect:
            raise AssertionError(f"match {iso} {raw!r} -> {got!r}, expected {expect!r}")


def gini(x) -> float:
    x = np.sort(np.asarray(x, dtype=float))
    if np.any(x < 0):
        raise ValueError("gini input has negatives")
    total = float(x.sum())
    n = int(x.size)
    if n == 0 or total <= 0:
        return 0.0
    i = np.arange(1, n + 1, dtype=float)
    return float((2.0 * np.sum(i * x)) / (n * total) - (n + 1) / n)


def gini_weighted(x, w) -> float:
    x = np.asarray(x, dtype=float)
    w = np.asarray(w, dtype=float)
    if np.any(w < 0):
        raise ValueError("negative weight")
    weight = float(w.sum())
    if weight <= 0:
        return 0.0
    mean = float(np.sum(w * x) / weight)
    if mean <= 0:
        return 0.0
    diff = np.abs(x[:, None] - x[None, :])
    ww = w[:, None] * w[None, :]
    return float(np.sum(ww * diff) / (2.0 * weight * weight * mean))


def _self_test_gini():
    g = gini([1, 2, 3])
    if abs(g - (2 / 9)) > 1e-9:
        raise AssertionError(f"gini toy {g}")
    if abs(gini_weighted([1, 2, 3], [1, 1, 1]) - g) > 1e-9:
        raise AssertionError("weighted gini mismatch")
    if abs(gini([5, 5, 5, 5])) > 1e-12:
        raise AssertionError("gini of equals")


def garwood(k: int) -> tuple[float, float]:
    """Exact 95% Poisson CI (Garwood) for a count."""
    k = int(k)
    if k < 0:
        raise ValueError(k)
    if k == 0:
        low = 0.0
    else:
        low = 0.5 * float(chi2.ppf(0.025, 2 * k))
    high = 0.5 * float(chi2.ppf(0.975, 2 * (k + 1)))
    return low, high


def rsig(x, n=4):
    if x is None:
        return None
    x = float(x)
    if not math.isfinite(x):
        return None
    return float(f"{x:.{n}g}")


def rdec(x, n=3):
    if x is None:
        return None
    x = float(x)
    if not math.isfinite(x):
        return None
    return round(x, n)


def year_dict(facet: dict) -> dict:
    out = {}
    for k, v in facet.items():
        try:
            y = int(k)
        except (TypeError, ValueError):
            continue
        if 1500 <= y <= 2026:
            out[y] = int(v)
    return out


def sum_years(years: dict, y0: int, y1: int) -> int:
    return int(sum(c for y, c in years.items() if y0 <= y <= y1))


def subtract_years(a: dict, b: dict) -> tuple[dict, int]:
    out = {}
    clipped = 0
    for y in set(a) | set(b):
        d = int(a.get(y, 0)) - int(b.get(y, 0))
        if d < 0:
            clipped += -d
            d = 0
        out[y] = d
    return out, clipped


def occurrence_summary(gbif: GBIF, facet=None, facet_limit=1000, **params):
    q = {"limit": 0}
    q.update(params)
    if facet is not None:
        q["facet"] = facet
        q["facetLimit"] = facet_limit
    body = gbif.get("occurrence/search", **q)
    url, ts = gbif.log[-1]
    counts = {}
    if facet is not None:
        wanted = []
        if isinstance(facet, (list, tuple)):
            wanted = [f.lower().replace("_", "") for f in facet]
        else:
            wanted = [facet.lower().replace("_", "")]
        found = {}
        for fc in body.get("facets") or []:
            field = fc["field"].lower().replace("_", "")
            if field in wanted:
                found[field] = {c["name"]: int(c["count"]) for c in fc["counts"]}
        if len(wanted) == 1:
            counts = found.get(wanted[0], {})
        else:
            counts = found
    return int(body["count"]), counts, url, ts


def window_vector(rows, key_years, y0, y1, areas):
    return np.array([sum_years(r[key_years], y0, y1) / areas[i] for i, r in enumerate(rows)], dtype=float)


def ratio_max_min(d: np.ndarray):
    d = np.asarray(d, dtype=float)
    if d.size == 0 or np.any(d < 0):
        return None
    mn = float(d.min())
    if mn <= 0:
        return None
    return float(d.max() / mn)


def bootstrap_filter(dens_w, areas, rng, n_boot=N_BOOT):
    """dens_w: (n_windows, n_countries) densities. Returns percentile CIs."""
    w_n, n = dens_w.shape
    g_s = np.full((n_boot, w_n), np.nan)
    r_s = np.full((n_boot, w_n), np.nan)
    g_w = np.full((n_boot, w_n), np.nan)
    dlog = np.full(n_boot, np.nan)
    dgini = np.full(n_boot, np.nan)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        for w in range(w_n):
            sample = dens_w[w, idx]
            g_s[b, w] = gini(sample)
            r_s[b, w] = ratio_max_min(sample) if sample.min() > 0 else np.nan
            g_w[b, w] = gini_weighted(sample, areas[idx])
        r0, r1 = r_s[b, 0], r_s[b, -1]
        if np.isfinite(r0) and np.isfinite(r1) and r0 > 0 and r1 > 0:
            dlog[b] = math.log2(r1 / r0)
        dgini[b] = g_s[b, -1] - g_s[b, 0]
    return g_s, r_s, g_w, dlog, dgini


def pct_ci(samples, nd=4):
    s = np.asarray(samples, dtype=float)
    s = s[np.isfinite(s)]
    if s.size == 0:
        return None, None
    lo, hi = np.percentile(s, [2.5, 97.5])
    return rdec(float(lo), nd) if nd else rsig(float(lo)), rdec(float(hi), nd) if nd else rsig(float(hi))


def ci_sig(samples, n=4):
    s = np.asarray(samples, dtype=float)
    s = s[np.isfinite(s)]
    if s.size == 0:
        return None, None
    lo, hi = np.percentile(s, [2.5, 97.5])
    return rsig(float(lo), n), rsig(float(hi), n)


def verdict_from_ci(lo, hi):
    if lo is None or hi is None:
        return "indeterminate"
    if lo > 0:
        return "widening"
    if hi < 0:
        return "closing"
    return "indeterminate"


def pull_countries(gbif: GBIF):
    rows = []
    sources_acc = []
    for iso in ISO2:
        print(f"country {iso}", flush=True)
        n_geo, facets, url, ts = occurrence_summary(
            gbif, facet=["year", "kingdomKey"], facet_limit=1000,
            country=iso, hasCoordinate=True,
        )
        years = year_dict(facets.get("year", {}))
        kingdoms = facets.get("kingdomkey", {})
        n_all, _, url_all, ts_all = occurrence_summary(gbif, country=iso)
        n_inat, inat_fac, url_i, ts_i = occurrence_summary(
            gbif, facet="year", facet_limit=1000,
            country=iso, hasCoordinate=True, datasetKey=INAT_KEY,
        )
        n_ebird, ebird_fac, url_e, ts_e = occurrence_summary(
            gbif, facet="year", facet_limit=1000,
            country=iso, hasCoordinate=True, datasetKey=EBIRD_KEY,
        )
        n_pres, pres_fac, url_p, ts_p = occurrence_summary(
            gbif, facet=["year", "kingdomKey"], facet_limit=1000,
            country=iso, hasCoordinate=True, basisOfRecord="PRESERVED_SPECIMEN",
        )
        n_ds, ds_fac, url_d, ts_d = occurrence_summary(
            gbif, facet="datasetKey", facet_limit=5,
            country=iso, hasCoordinate=True,
        )
        sources_acc.append({
            "iso": iso,
            "geo": (n_geo, url, ts),
            "all": (n_all, url_all, ts_all),
            "inat": (n_inat, url_i, ts_i),
            "ebird": (n_ebird, url_e, ts_e),
            "pres": (n_pres, url_p, ts_p),
            "dataset": (n_ds, url_d, ts_d),
        })
        rows.append({
            "iso": iso,
            "name": NAME[iso],
            "subregion": SUBREGION[iso],
            "area": float(AREA_KM2[iso]),
            "n_all": n_all,
            "n_geo": n_geo,
            "years_geo": years,
            "kingdoms": {str(k): int(v) for k, v in kingdoms.items()},
            "n_inat": n_inat,
            "years_inat": year_dict(inat_fac if isinstance(inat_fac, dict) else {}),
            "n_ebird": n_ebird,
            "years_ebird": year_dict(ebird_fac if isinstance(ebird_fac, dict) else {}),
            "n_pres": n_pres,
            "years_pres": year_dict(pres_fac.get("year", {}) if isinstance(pres_fac, dict) else {}),
            "kingdoms_pres": (
                {str(k): int(v) for k, v in pres_fac.get("kingdomkey", {}).items()}
                if isinstance(pres_fac, dict) else {}
            ),
            "datasets": ds_fac if isinstance(ds_fac, dict) else {},
        })
    return rows, sources_acc


def pull_admin(gbif: GBIF):
    out = {}
    for iso in ADMIN_ISOS:
        print(f"admin {iso}", flush=True)
        n_all, fac_all, url_a, ts_a = occurrence_summary(
            gbif, facet="stateProvince", facet_limit=5000,
            country=iso, hasCoordinate=True,
        )
        n_since, fac_since, url_s, ts_s = occurrence_summary(
            gbif, facet="stateProvince", facet_limit=5000,
            country=iso, hasCoordinate=True, year=f"{SINCE[0]},{SINCE[1]}",
        )
        out[iso] = {
            "n_geo": n_all,
            "facet_all": fac_all,
            "truncated_all": len(fac_all) >= 5000,
            "n_since": n_since,
            "facet_since": fac_since,
            "truncated_since": len(fac_since) >= 5000,
            "url_all": url_a,
            "ts_all": ts_a,
            "url_since": url_s,
            "ts_since": ts_s,
        }
    return out


def aggregate_admin(raw):
    """Return per-unit counts and match diagnostics."""
    result = {}
    for iso in ADMIN_ISOS:
        units = []
        for slug, display, area in ADMIN[iso]:
            units.append({
                "iso": iso, "slug": slug, "display": display, "area_km2": area,
                "n_all": 0, "n_since": 0,
            })
        by_slug = {u["slug"]: u for u in units}
        diag = {}
        for period, facet_key, n_key, trunc_key in (
            ("all", "facet_all", "n_all", "truncated_all"),
            ("since", "facet_since", "n_since", "truncated_since"),
        ):
            matched = 0
            unmatched = []
            for name, count in raw[iso][facet_key].items():
                slug = match_state(iso, name)
                if slug is None:
                    unmatched.append((name, int(count)))
                else:
                    by_slug[slug][n_key] += int(count)
                    matched += int(count)
            unmatched.sort(key=lambda t: -t[1])
            facet_sum = int(sum(raw[iso][facet_key].values()))
            diag[period] = {
                "facet_rows": len(raw[iso][facet_key]),
                "facet_sum": facet_sum,
                "matched": matched,
                "match_frac_of_facet": (matched / facet_sum) if facet_sum else None,
                "truncated": bool(raw[iso][trunc_key]),
                "null_state_records": int(raw[iso]["n_geo" if period == "all" else "n_since"]) - facet_sum,
                "unmatched_top": [{"name": n, "count": c} for n, c in unmatched[:12]],
            }
        for u in units:
            u["density_all"] = u["n_all"] / u["area_km2"]
            u["density_since"] = u["n_since"] / u["area_km2"]
            lo, hi = garwood(u["n_all"])
            u["density_all_ci"] = [lo / u["area_km2"], hi / u["area_km2"]]
            lo, hi = garwood(u["n_since"])
            u["density_since_ci"] = [lo / u["area_km2"], hi / u["area_km2"]]
        result[iso] = {"units": units, "diag": diag, "n_geo": raw[iso]["n_geo"], "n_since": raw[iso]["n_since"]}
    return result


def dataset_titles(gbif: GBIF, rows):
    keys = []
    for r in rows:
        for k in r["datasets"]:
            if k not in keys:
                keys.append(k)
    titles = {}
    for k in keys:
        try:
            body = gbif.get(f"dataset/{k}")
            titles[k] = body.get("title") or k
        except RuntimeError:
            titles[k] = k
    return titles


def density_ci(n, area):
    lo, hi = garwood(n)
    return rsig(lo / area), rsig(hi / area)


def index_extremes(dens, isos):
    dens = np.asarray(dens, dtype=float)
    w = int(np.argmin(dens))
    b = int(np.argmax(dens))
    order = np.argsort(dens)
    second = int(order[1]) if len(order) > 1 else w
    return {
        "worst": isos[w],
        "best": isos[b],
        "second_worst": isos[second],
        "worst_v": float(dens[w]),
        "best_v": float(dens[b]),
        "second_v": float(dens[second]),
        "ratio": ratio_max_min(dens),
        "gini": gini(dens),
    }


def build_country_table(rows):
    areas = np.array([r["area"] for r in rows], dtype=float)
    n_geo = np.array([r["n_geo"] for r in rows], dtype=float)
    regional_density = float(n_geo.sum() / areas.sum())
    table = []
    for r in rows:
        ex_years, clip = subtract_years(r["years_geo"], r["years_inat"])
        r["years_exinat"] = ex_years
        r["inat_year_clip"] = clip
        eb_years, clip_e = subtract_years(r["years_geo"], r["years_ebird"])
        r["years_exebird"] = eb_years
        r["ebird_year_clip"] = clip_e
        n_ex = r["n_geo"] - r["n_inat"]
        if n_ex < 0:
            n_ex = 0
        r["n_exinat"] = int(n_ex)
        n_exeb = r["n_geo"] - r["n_ebird"]
        if n_exeb < 0:
            n_exeb = 0
        r["n_exebird"] = int(n_exeb)
        n_since = sum_years(r["years_geo"], *SINCE)
        n_since_ex = sum_years(ex_years, *SINCE)
        n_since_eb = sum_years(eb_years, *SINCE)
        n_since_pres = sum_years(r["years_pres"], *SINCE)
        n_animal = int(r["kingdoms"].get("1", 0))
        n_plant = int(r["kingdoms"].get("6", 0))
        dens_all = r["n_geo"] / r["area"]
        rec = {
            "iso": r["iso"],
            "name": r["name"],
            "subregion": r["subregion"],
            "area_km2": r["area"],
            "n_all_records": r["n_all"],
            "n_georeferenced": r["n_geo"],
            "georef_rate": rsig(r["n_geo"] / r["n_all"], 4) if r["n_all"] else None,
            "n_since_2015_2025": n_since,
            "density_all": rsig(dens_all),
            "density_all_ci": list(density_ci(r["n_geo"], r["area"])),
            "density_since": rsig(n_since / r["area"]),
            "density_since_ci": list(density_ci(n_since, r["area"])),
            "location_quotient": rsig(dens_all / regional_density),
            "n_inat": r["n_inat"],
            "inat_share": rsig(r["n_inat"] / r["n_geo"], 4) if r["n_geo"] else None,
            "n_exinat": int(n_ex),
            "density_exinat": rsig(n_ex / r["area"]),
            "density_exinat_since": rsig(n_since_ex / r["area"]),
            "n_ebird": r["n_ebird"],
            "ebird_share": rsig(r["n_ebird"] / r["n_geo"], 4) if r["n_geo"] else None,
            "n_exebird": int(n_exeb),
            "n_exebird_since": int(n_since_eb),
            "density_exebird": rsig(n_exeb / r["area"]),
            "density_exebird_since": rsig(n_since_eb / r["area"]),
            "density_all_records": rsig(r["n_all"] / r["area"]),
            "n_preserved": r["n_pres"],
            "preserved_share": rsig(r["n_pres"] / r["n_geo"], 4) if r["n_geo"] else None,
            "density_preserved": rsig(r["n_pres"] / r["area"]),
            "density_preserved_since": rsig(n_since_pres / r["area"]),
            "n_animalia": n_animal,
            "n_plantae": n_plant,
            "density_animalia": rsig(n_animal / r["area"]),
            "density_plantae": rsig(n_plant / r["area"]),
            "inat_year_clipped_records": clip,
            "ebird_year_clipped_records": clip_e,
        }
        # top dataset filled later
        table.append(rec)
        r["n_since"] = n_since
        r["n_since_ex"] = n_since_ex
        r["n_since_eb"] = n_since_eb
        r["n_since_pres"] = n_since_pres
    return table, regional_density


def matrix_from(rows, count_fn):
    """count_fn(row, y0, y1) -> count. Returns (n_windows, n_countries)."""
    mats = []
    for y0, y1 in WINDOWS:
        mats.append([count_fn(r, y0, y1) / r["area"] for r in rows])
    return np.array(mats, dtype=float)


def loo_log_change(early, late):
    n = len(early)
    vals = []
    for i in range(n):
        mask = np.ones(n, dtype=bool)
        mask[i] = False
        r0 = ratio_max_min(early[mask])
        r1 = ratio_max_min(late[mask])
        if r0 and r1 and r0 > 0:
            vals.append(math.log2(r1 / r0))
    if not vals:
        return None, None
    return rdec(min(vals), 3), rdec(max(vals), 3)


def make_figures(out: Path, table, windows_main, admin_units):
    plot.style()
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    # 1. country density, all-time vs 2015-2025
    order = sorted(table, key=lambda r: r["density_all"])
    names = [r["name"] for r in order]
    y = np.arange(len(order))
    h = 0.38
    fig, ax = plt.subplots(figsize=(9.2, 9.4), constrained_layout=True)
    ax.barh(y - h / 2, [r["density_all"] for r in order], height=h,
            color=plot.SERIES[0], label="All years")
    ax.barh(y + h / 2, [r["density_since"] for r in order], height=h,
            color=plot.SERIES[1], label="2015–2025")
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=8)
    ax.set_xscale("log")
    ax.set_xlabel("Georeferenced records per km²")
    ax.set_title("Georeferenced GBIF density by country")
    ax.grid(axis="x")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower right", frameon=False)
    plot.save(fig, fig_dir / "country_density.png")

    # 2. gap over time: ratio and gini
    labels = [f"{a}–{b}" for a, b in WINDOWS]
    x = np.arange(len(WINDOWS))
    fig, axes = plt.subplots(2, 1, figsize=(8.4, 7.2), sharex=True, constrained_layout=True)
    series = [
        ("geo", "All georeferenced", plot.SERIES[0], True),
        ("exinat", "Excluding iNaturalist", plot.SERIES[1], False),
        ("exebird", "Excluding eBird", plot.SERIES[3], False),
        ("preserved", "Preserved specimens", plot.SERIES[2], False),
    ]
    for key, lab, color, band in series:
        w = windows_main[key]
        ratios = [rec["ratio"] if rec["ratio"] else np.nan for rec in w]
        ginis = [rec["gini"] if rec["gini"] is not None else np.nan for rec in w]
        axes[0].plot(x, ratios, marker="o", color=color, label=lab)
        axes[1].plot(x, ginis, marker="o", color=color, label=lab)
        if band:
            rlo = [rec["ratio_ci"][0] if rec["ratio_ci"][0] else np.nan for rec in w]
            rhi = [rec["ratio_ci"][1] if rec["ratio_ci"][1] else np.nan for rec in w]
            glo = [rec["gini_ci"][0] if rec["gini_ci"][0] is not None else np.nan for rec in w]
            ghi = [rec["gini_ci"][1] if rec["gini_ci"][1] is not None else np.nan for rec in w]
            axes[0].fill_between(x, rlo, rhi, color=color, alpha=0.18, linewidth=0)
            axes[1].fill_between(x, glo, ghi, color=color, alpha=0.18, linewidth=0)
    axes[0].set_ylabel("Best ÷ worst density")
    axes[0].set_yscale("log")
    axes[0].set_title("Gap between best- and worst-covered countries")
    axes[0].grid(axis="y")
    axes[0].legend(loc="best", frameon=False, fontsize=8)
    axes[1].set_ylabel("Gini of country densities")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels)
    axes[1].set_xlabel("Five-year window")
    axes[1].set_title("Inequality of georeferenced density")
    axes[1].grid(axis="y")
    axes[1].legend(loc="best", frameon=False, fontsize=8)
    plot.save(fig, fig_dir / "coverage_gap.png")

    # 3. lowest admin-1 units, two panels
    def lowest(units, key, k=12):
        pool = [u for u in units if u["n_all"] >= 1]
        pool.sort(key=lambda u: u[key])
        return pool[:k]

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 6.4), constrained_layout=True)
    panels = [
        (axes[0], "density_all", "All years", "Lowest admin-1 density, all years"),
        (axes[1], "density_since", "2015–2025", "Lowest admin-1 density, 2015–2025"),
    ]
    iso_color = {iso: plot.SERIES[i] for i, iso in enumerate(ADMIN_ISOS)}
    for ax, key, _lab, title in panels:
        top = lowest(admin_units, key, 12)
        top = list(reversed(top))  # lowest at top after barh default? barh puts first at bottom
        # We want lowest at top, so pass lowest-last to barh (first drawn at bottom).
        ys = np.arange(len(top))
        vals = [u[key] for u in top]
        colors = [iso_color[u["iso"]] for u in top]
        ax.barh(ys, vals, color=colors)
        ax.set_yticks(ys)
        ax.set_yticklabels([f"{u['display']} ({u['iso']})" for u in top], fontsize=8)
        if vals and min(vals) > 0:
            ax.set_xscale("log")
        ax.set_xlabel("Georeferenced records per km²")
        ax.set_title(title)
        ax.grid(axis="x")
        ax.grid(axis="y", visible=False)
        finite = [v for v in vals if v > 0]
        if finite:
            ax.set_xlim(min(finite) * 0.7, max(finite) * 1.6)
    # direct legend via proxy artists
    handles = [
        plt.Line2D([0], [0], marker="s", color="none", markerfacecolor=iso_color[iso],
                   markersize=8, label=NAME[iso])
        for iso in ADMIN_ISOS
    ]
    axes[1].legend(handles=handles, loc="lower right", frameon=False, fontsize=8)
    plot.save(fig, fig_dir / "admin1_lowest.png")

    # 4. georeferencing rate
    order_g = sorted(table, key=lambda r: (r["georef_rate"] is None, r["georef_rate"] or 0))
    fig, ax = plt.subplots(figsize=(9.2, 9.2), constrained_layout=True)
    rates = [100 * (r["georef_rate"] or 0) for r in order_g]
    cmap_norm = mcolors.Normalize(vmin=min(rates), vmax=max(rates) if max(rates) > min(rates) else 100)
    colors = [plot.SEQ_CMAP(cmap_norm(v)) for v in rates]
    y = np.arange(len(order_g))
    ax.barh(y, rates, color=colors)
    ax.set_yticks(y)
    ax.set_yticklabels([r["name"] for r in order_g], fontsize=8)
    ax.set_xlabel("Share of occurrence records with coordinates (%)")
    ax.set_xlim(0, 100)
    ax.set_title("Georeferencing rate by country")
    ax.grid(axis="x")
    ax.grid(axis="y", visible=False)
    for yi, v in zip(y, rates):
        ax.text(min(v + 1.2, 92), yi, f"{v:.1f}", va="center", ha="left", fontsize=7, color=plot.INK2)
    plot.save(fig, fig_dir / "georef_rate.png")


def pack_unit(u):
    return {
        "iso": u["iso"],
        "slug": u["slug"],
        "display": u["display"],
        "area_km2": u["area_km2"],
        "n_all": u["n_all"],
        "n_since_2015_2025": u["n_since"],
        "density_all": rsig(u["density_all"]),
        "density_all_ci": [rsig(u["density_all_ci"][0], 4), rsig(u["density_all_ci"][1], 4)],
        "density_since": rsig(u["density_since"]),
        "density_since_ci": [rsig(u["density_since_ci"][0], 4), rsig(u["density_since_ci"][1], 4)],
    }


def main():
    _self_test_matcher()
    _self_test_gini()
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="briefs/sampling-gaps-latam")
    args = parser.parse_args()
    out = Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    gbif = GBIF()
    rows, source_acc = pull_countries(gbif)
    admin_raw = pull_admin(gbif)
    titles = dataset_titles(gbif, rows)
    table, regional_density = build_country_table(rows)
    isos = [r["iso"] for r in rows]
    areas = np.array([r["area"] for r in rows], dtype=float)

    for rec, r in zip(table, rows):
        if not r["datasets"]:
            rec["top_dataset_key"] = None
            rec["top_dataset_title"] = None
            rec["top_dataset_n"] = 0
            rec["top_dataset_share"] = None
            continue
        top_key = max(r["datasets"], key=lambda k: r["datasets"][k])
        top_n = int(r["datasets"][top_key])
        rec["top_dataset_key"] = top_key
        rec["top_dataset_title"] = titles.get(top_key, top_key)
        rec["top_dataset_n"] = top_n
        rec["top_dataset_share"] = rsig(top_n / r["n_geo"], 4) if r["n_geo"] else None

    # window matrices
    def counts_geo(r, y0, y1):
        return sum_years(r["years_geo"], y0, y1)

    def counts_ex(r, y0, y1):
        return sum_years(r["years_exinat"], y0, y1)

    def counts_pres(r, y0, y1):
        return sum_years(r["years_pres"], y0, y1)

    def counts_eb(r, y0, y1):
        return sum_years(r["years_exebird"], y0, y1)

    mats = {
        "geo": matrix_from(rows, counts_geo),
        "exinat": matrix_from(rows, counts_ex),
        "preserved": matrix_from(rows, counts_pres),
        "exebird": matrix_from(rows, counts_eb),
    }
    rng = np.random.default_rng(SEED)
    boots = {}
    for key in ("geo", "exinat", "preserved"):
        boots[key] = bootstrap_filter(mats[key], areas, rng)

    # Caribbean exclusion on the georeferenced series only
    keep = np.array([SUBREGION[iso] != "Caribbean" for iso in isos])
    mats_cont = mats["geo"][:, keep]
    areas_cont = areas[keep]
    boot_cont = bootstrap_filter(mats_cont, areas_cont, rng)

    def window_records(key, boot):
        g_s, r_s, g_w, dlog, dgini = boot
        recs = []
        raw_ratios = []
        raw_ginis = []
        dens = mats[key] if key in mats else None
        for i, (y0, y1) in enumerate(WINDOWS):
            d = dens[i]
            ex = index_extremes(d, isos)
            raw_ratios.append(ex["ratio"])
            raw_ginis.append(ex["gini"])
            glo, ghi = pct_ci(g_s[:, i], nd=4)
            rlo, rhi = ci_sig(r_s[:, i], n=4)
            recs.append({
                "window": f"{y0}-{y1}",
                "y0": y0,
                "y1": y1,
                "gini": rdec(ex["gini"], 4),
                "gini_ci": [glo, ghi],
                "gini_area_weighted": rdec(gini_weighted(d, areas), 4),
                "ratio": rsig(ex["ratio"]),
                "ratio_ci": [rlo, rhi],
                "best": ex["best"],
                "best_name": NAME[ex["best"]],
                "best_density": rsig(ex["best_v"]),
                "worst": ex["worst"],
                "worst_name": NAME[ex["worst"]],
                "worst_density": rsig(ex["worst_v"]),
                "second_worst": ex["second_worst"],
                "second_worst_name": NAME[ex["second_worst"]],
                "second_worst_density": rsig(ex["second_v"]),
                "gap_abs": rsig(ex["best_v"] - ex["worst_v"]),
            })
        dlog_lo, dlog_hi = pct_ci(dlog, nd=3)
        dgini_lo, dgini_hi = pct_ci(dgini, nd=4)
        point_log = None
        if raw_ratios[0] and raw_ratios[-1]:
            point_log = rdec(math.log2(raw_ratios[-1] / raw_ratios[0]), 3)
        point_gini = rdec(raw_ginis[-1] - raw_ginis[0], 4)
        share_widen = float(np.mean(dlog[np.isfinite(dlog)] > 0)) if np.isfinite(dlog).any() else None
        return recs, {
            "log2_ratio_change": point_log,
            "log2_ratio_change_ci": [dlog_lo, dlog_hi],
            "gini_change": point_gini,
            "gini_change_ci": [dgini_lo, dgini_hi],
            "bootstrap_share_ratio_widened": rdec(share_widen, 3) if share_widen is not None else None,
            "verdict": verdict_from_ci(dlog_lo, dlog_hi),
            "n_boot": N_BOOT,
        }

    windows_out = {}
    changes = {}
    for key in ("geo", "exinat", "preserved"):
        windows_out[key], changes[key] = window_records(key, boots[key])

    # continental (non-Caribbean) change, georeferenced only
    g_s, r_s, g_w, dlog, dgini = boot_cont
    cont_early = index_extremes(mats_cont[0], [iso for iso, k in zip(isos, keep) if k])
    cont_late = index_extremes(mats_cont[-1], [iso for iso, k in zip(isos, keep) if k])
    cont_log = None
    if cont_early["ratio"] and cont_late["ratio"]:
        cont_log = rdec(math.log2(cont_late["ratio"] / cont_early["ratio"]), 3)
    cont_log_ci = list(pct_ci(dlog, nd=3))
    cont_gini_early = rdec(cont_early["gini"], 4)
    cont_gini_late = rdec(cont_late["gini"], 4)
    cont_gini_change = rdec(cont_late["gini"] - cont_early["gini"], 4)
    cont_gini_ci = list(pct_ci(dgini, nd=4))
    cont_verdict = verdict_from_ci(cont_log_ci[0], cont_log_ci[1])

    # 10-year sensitivity on georeferenced counts
    d_2000_2009 = np.array([sum_years(r["years_geo"], 2000, 2009) / r["area"] for r in rows])
    d_2016_2025 = np.array([sum_years(r["years_geo"], 2016, 2025) / r["area"] for r in rows])
    dec_early = index_extremes(d_2000_2009, isos)
    dec_late = index_extremes(d_2016_2025, isos)
    dec_log = rdec(math.log2(dec_late["ratio"] / dec_early["ratio"]), 3) if dec_early["ratio"] and dec_late["ratio"] else None
    # bootstrap decade change with a fresh slice of the same rng stream
    dec_mat = np.vstack([d_2000_2009, d_2016_2025])
    _g, _r, _gw, dec_dlog, dec_dgini = bootstrap_filter(dec_mat, areas, rng)
    dec_log_ci = list(pct_ci(dec_dlog, nd=3))
    dec_verdict = verdict_from_ci(dec_log_ci[0], dec_log_ci[1])

    loo_lo, loo_hi = loo_log_change(mats["geo"][0], mats["geo"][-1])

    # all-time extremes
    dens_all = np.array([r["n_geo"] / r["area"] for r in rows])
    dens_since = np.array([r["n_since"] / r["area"] for r in rows])
    dens_ex = np.array([r["n_exinat"] / r["area"] for r in rows])
    dens_pres = np.array([r["n_pres"] / r["area"] for r in rows])
    dens_eb = np.array([r["n_exebird"] / r["area"] for r in rows])
    dens_anim = np.array([int(r["kingdoms"].get("1", 0)) / r["area"] for r in rows])
    dens_plant = np.array([int(r["kingdoms"].get("6", 0)) / r["area"] for r in rows])
    ex_all = index_extremes(dens_all, isos)
    ex_since = index_extremes(dens_since, isos)
    ex_exinat = index_extremes(dens_ex, isos)
    ex_ebird = index_extremes(dens_eb, isos)
    ex_pres = index_extremes(dens_pres, isos)
    ex_anim = index_extremes(dens_anim, isos)
    ex_plant = index_extremes(dens_plant, isos)

    # all-time ratio bootstrap (one more, after the pre-specified ones)
    one = dens_all.reshape(1, -1)
    g_one, r_one, _, _, _ = bootstrap_filter(one, areas, rng)
    all_ratio_ci = ci_sig(r_one[:, 0], 4)
    all_gini_ci = pct_ci(g_one[:, 0], nd=4)

    # eBird bootstrap is last so the earlier resample stream (and its CIs) stay fixed.
    boots["exebird"] = bootstrap_filter(mats["exebird"], areas, rng)
    windows_out["exebird"], changes["exebird"] = window_records("exebird", boots["exebird"])

    # admin
    admin = aggregate_admin(admin_raw)
    all_units = []
    for iso in ADMIN_ISOS:
        all_units.extend(admin[iso]["units"])
    matched_fracs = []
    for iso in ADMIN_ISOS:
        matched_fracs.append(admin[iso]["diag"]["all"]["match_frac_of_facet"] or 0)
    min_match = float(min(matched_fracs))
    # headline units: matched at least once all-time
    ranked_all = sorted([u for u in all_units if u["n_all"] >= 1], key=lambda u: u["density_all"])
    ranked_since = sorted([u for u in all_units if u["n_all"] >= 1], key=lambda u: u["density_since"])
    large_all = [u for u in ranked_all if u["area_km2"] >= 50000]
    large_since = [u for u in ranked_since if u["area_km2"] >= 50000]
    zeros = [u for u in all_units if u["n_all"] == 0]
    lowest_u = ranked_all[0]
    second_u = ranked_all[1]
    lowest_since_u = ranked_since[0]
    lowest_large = large_all[0]
    lowest_large_since = large_since[0]

    # per-country lowest
    per_country_lowest = {}
    for iso in ADMIN_ISOS:
        uu = sorted([u for u in admin[iso]["units"] if u["n_all"] >= 1], key=lambda u: u["density_all"])
        per_country_lowest[iso] = pack_unit(uu[0])

    # regional aggregates for the brief
    n_geo_tot = int(sum(r["n_geo"] for r in rows))
    n_all_tot = int(sum(r["n_all"] for r in rows))
    n_inat_tot = int(sum(r["n_inat"] for r in rows))
    n_ebird_tot = int(sum(r["n_ebird"] for r in rows))
    n_pres_tot = int(sum(r["n_pres"] for r in rows))
    n_since_tot = int(sum(r["n_since"] for r in rows))
    n_since_inat = int(sum(sum_years(r["years_inat"], *SINCE) for r in rows))
    n_since_ebird = int(sum(sum_years(r["years_ebird"], *SINCE) for r in rows))
    area_tot = float(areas.sum())
    georef_rate = n_geo_tot / n_all_tot
    inat_share = n_inat_tot / n_geo_tot
    inat_share_since = n_since_inat / n_since_tot if n_since_tot else None
    ebird_share = n_ebird_tot / n_geo_tot
    ebird_share_since = n_since_ebird / n_since_tot if n_since_tot else None
    pres_share = n_pres_tot / n_geo_tot
    # undated share among georeferenced: count minus sum of year facet
    year_sum = int(sum(sum(r["years_geo"].values()) for r in rows))
    undated_share = (n_geo_tot - year_sum) / n_geo_tot if n_geo_tot else None

    ch = changes["geo"]
    # Calibrated after seeing the filters, not a formula. The census ranking
    # (Bolivia thinnest, Costa Rica densest, on hasCoordinate=true) will
    # reproduce, but the single thinnest country flips under eBird removal
    # (Paraguay), preserved specimens (Uruguay), and Plantae (Argentina).
    # The 2000–2004 to 2020–2024 extreme-ratio change has a bootstrap
    # interval that includes both signs, and leave-one-out flips the sign.
    # 0.55 is the judgement that this qualified description survives review
    # and that an unqualified desert name or a trend claim would not.
    confidence = 0.55

    status = "completed"
    if min_match < 0.75:
        status = "inconclusive"

    # figures need window CIs already rounded — use windows_out
    make_figures(out, table, windows_out, all_units)

    def kf(claim, value, n, unit=None, ci=None, method=None, **extra):
        d = {"claim": claim, "value": value, "n": int(n)}
        if unit is not None:
            d["unit"] = unit
        if ci is not None:
            d["ci"] = ci
        if method is not None:
            d["method"] = method
        d.update(extra)
        return d

    worst_row = next(r for r in table if r["iso"] == ex_all["worst"])
    best_row = next(r for r in table if r["iso"] == ex_all["best"])
    worst_since_row = next(r for r in table if r["iso"] == ex_since["worst"])
    best_since_row = next(r for r in table if r["iso"] == ex_since["best"])
    second_row = next(r for r in table if r["iso"] == ex_all["second_worst"])

    findings = [
        kf(
            f"Lowest all-time georeferenced density is {worst_row['name']}",
            worst_row["density_all"],
            worst_row["n_georeferenced"],
            unit="records/km^2",
            ci=worst_row["density_all_ci"],
            method="GBIF occurrence count with hasCoordinate=true divided by World Bank 2022 land area; 95% Garwood Poisson CI on the count, scaled by area",
            country=worst_row["iso"],
        ),
        kf(
            f"Location quotient of {worst_row['name']} (density divided by the area-weighted regional density)",
            worst_row["location_quotient"],
            worst_row["n_georeferenced"],
            unit="ratio",
            method="Regional density is total georeferenced records divided by total land area of the 26 countries",
            country=worst_row["iso"],
            regional_density=rsig(regional_density),
        ),
        kf(
            f"Second-lowest all-time georeferenced density is {second_row['name']}",
            second_row["density_all"],
            second_row["n_georeferenced"],
            unit="records/km^2",
            ci=second_row["density_all_ci"],
            method="Same density definition as the lowest country",
            country=second_row["iso"],
        ),
        kf(
            f"Highest all-time georeferenced density is {best_row['name']}",
            best_row["density_all"],
            best_row["n_georeferenced"],
            unit="records/km^2",
            ci=best_row["density_all_ci"],
            method="Same density definition as the lowest country",
            country=best_row["iso"],
        ),
        kf(
            "All-time ratio of highest to lowest country georeferenced density",
            rsig(ex_all["ratio"]),
            26,
            unit="ratio",
            ci=list(all_ratio_ci),
            method=f"Percentile bootstrap of the 26 countries, {N_BOOT} resamples, seed {SEED}",
        ),
        kf(
            f"Lowest 2015–2025 georeferenced density is {worst_since_row['name']}",
            worst_since_row["density_since"],
            worst_since_row["n_since_2015_2025"],
            unit="records/km^2",
            ci=worst_since_row["density_since_ci"],
            method="Sum of year facet counts for 2015 through 2025 with hasCoordinate=true, divided by land area; undated records are excluded from this window",
            country=worst_since_row["iso"],
        ),
        kf(
            f"Highest 2015–2025 georeferenced density is {best_since_row['name']}",
            best_since_row["density_since"],
            best_since_row["n_since_2015_2025"],
            unit="records/km^2",
            ci=best_since_row["density_since_ci"],
            method="Same 2015–2025 definition",
            country=best_since_row["iso"],
        ),
        kf(
            "Gini of country georeferenced densities in 2000–2004",
            windows_out["geo"][0]["gini"],
            26,
            unit="gini",
            ci=windows_out["geo"][0]["gini_ci"],
            method=f"Unweighted Gini across 26 countries; percentile bootstrap, {N_BOOT} resamples, seed {SEED}",
        ),
        kf(
            "Gini of country georeferenced densities in 2020–2024",
            windows_out["geo"][-1]["gini"],
            26,
            unit="gini",
            ci=windows_out["geo"][-1]["gini_ci"],
            method=f"Unweighted Gini across 26 countries; percentile bootstrap, {N_BOOT} resamples, seed {SEED}",
        ),
        kf(
            "Change in unweighted Gini from 2000–2004 to 2020–2024 (positive means more unequal)",
            ch["gini_change"],
            26,
            unit="gini points",
            ci=ch["gini_change_ci"],
            method="Paired country bootstrap: the same resample is applied to both windows",
        ),
        kf(
            "log2 change in best-to-worst density ratio from 2000–2004 to 2020–2024 (positive means the gap widened)",
            ch["log2_ratio_change"],
            26,
            unit="log2 fold",
            ci=ch["log2_ratio_change_ci"],
            method="Paired country bootstrap of log2(ratio_2020_2024 / ratio_2000_2004). Widening requires the 95% interval to lie entirely above 0",
            verdict=ch["verdict"],
            bootstrap_share_widened=ch["bootstrap_share_ratio_widened"],
        ),
        kf(
            f"Best-to-worst density ratio in 2000–2004",
            windows_out["geo"][0]["ratio"],
            26,
            unit="ratio",
            ci=windows_out["geo"][0]["ratio_ci"],
            method="Max/min of records in 2000–2004 with coordinates, per km²",
            best=windows_out["geo"][0]["best"],
            worst=windows_out["geo"][0]["worst"],
        ),
        kf(
            f"Best-to-worst density ratio in 2020–2024",
            windows_out["geo"][-1]["ratio"],
            26,
            unit="ratio",
            ci=windows_out["geo"][-1]["ratio_ci"],
            method="Max/min of records in 2020–2024 with coordinates, per km²",
            best=windows_out["geo"][-1]["best"],
            worst=windows_out["geo"][-1]["worst"],
        ),
        kf(
            f"Lowest all-time georeferenced density among matched admin-1 units in BR, MX, CO, PE, AR is {lowest_u['display']} ({lowest_u['iso']})",
            rsig(lowest_u["density_all"]),
            lowest_u["n_all"],
            unit="records/km^2",
            ci=[rsig(lowest_u["density_all_ci"][0]), rsig(lowest_u["density_all_ci"][1])],
            method="stateProvince strings matched to canonical admin-1 names; density uses Wikidata P2046 area. Units with zero matched records are excluded from this ranking and listed separately",
            country=lowest_u["iso"],
            area_km2=lowest_u["area_km2"],
        ),
        kf(
            f"Lowest all-time density among matched admin-1 units larger than 50,000 km² is {lowest_large['display']} ({lowest_large['iso']})",
            rsig(lowest_large["density_all"]),
            lowest_large["n_all"],
            unit="records/km^2",
            ci=[rsig(lowest_large["density_all_ci"][0]), rsig(lowest_large["density_all_ci"][1])],
            method="Same admin-1 matching, restricted to units with area >= 50,000 km²",
            country=lowest_large["iso"],
            area_km2=lowest_large["area_km2"],
        ),
        kf(
            f"Lowest 2015–2025 density among matched admin-1 units is {lowest_since_u['display']} ({lowest_since_u['iso']})",
            rsig(lowest_since_u["density_since"]),
            lowest_since_u["n_since"],
            unit="records/km^2",
            ci=[rsig(lowest_since_u["density_since_ci"][0]), rsig(lowest_since_u["density_since_ci"][1])],
            method="stateProvince facet for year=2015,2025 and hasCoordinate=true, same name match and areas",
            country=lowest_since_u["iso"],
            area_km2=lowest_since_u["area_km2"],
        ),
        kf(
            f"Lowest Plantae georeferenced density is {NAME[ex_plant['worst']]}",
            rsig(ex_plant["worst_v"]),
            int(next(r["kingdoms"].get("6", 0) for r in rows if r["iso"] == ex_plant["worst"])),
            unit="records/km^2",
            method="Kingdom facet kingdomKey=6 (Plantae) among hasCoordinate=true records, divided by land area",
            country=ex_plant["worst"],
        ),
        kf(
            f"Lowest Animalia georeferenced density is {NAME[ex_anim['worst']]}",
            rsig(ex_anim["worst_v"]),
            int(next(r["kingdoms"].get("1", 0) for r in rows if r["iso"] == ex_anim["worst"])),
            unit="records/km^2",
            method="Kingdom facet kingdomKey=1 (Animalia) among hasCoordinate=true records, divided by land area",
            country=ex_anim["worst"],
        ),
        kf(
            f"Lowest all-time georeferenced density after removing eBird is {NAME[ex_ebird['worst']]}",
            rsig(ex_ebird["worst_v"]),
            int(next(r["n_exebird"] for r in rows if r["iso"] == ex_ebird["worst"])),
            unit="records/km^2",
            method=f"Subtract datasetKey {EBIRD_KEY} from hasCoordinate=true counts, then divide by land area",
            country=ex_ebird["worst"],
            second_country=ex_ebird["second_worst"],
            second_density=rsig(ex_ebird["second_v"]),
            best_country=ex_ebird["best"],
            best_density=rsig(ex_ebird["best_v"]),
        ),
        kf(
            f"Lowest 2015–2025 georeferenced density after removing eBird is {NAME[index_extremes(np.array([r['n_since_eb'] / r['area'] for r in rows]), isos)['worst']]}",
            rsig(min(r["n_since_eb"] / r["area"] for r in rows)),
            int(min(rows, key=lambda r: r["n_since_eb"] / r["area"])["n_since_eb"]),
            unit="records/km^2",
            method=f"2015–2025 year-facet counts minus the eBird dataset (datasetKey {EBIRD_KEY}), divided by land area",
            country=min(rows, key=lambda r: r["n_since_eb"] / r["area"])["iso"],
        ),
        kf(
            "Share of georeferenced records from the eBird Observation Dataset",
            rsig(ebird_share, 4),
            n_ebird_tot,
            unit="fraction",
            method=f"datasetKey {EBIRD_KEY} with hasCoordinate=true, summed over 26 countries, divided by all georeferenced records",
        ),
        kf(
            "Share of 2015–2025 georeferenced records from the eBird Observation Dataset",
            rsig(ebird_share_since, 4),
            n_since_ebird,
            unit="fraction",
            method="Year-facet counts for 2015–2025 on the eBird dataset divided by all georeferenced year-facet counts in that window",
        ),
        kf(
            "Share of georeferenced records from the iNaturalist dataset",
            rsig(inat_share, 4),
            n_inat_tot,
            unit="fraction",
            method=f"datasetKey {INAT_KEY} with hasCoordinate=true, summed over 26 countries, divided by all georeferenced records",
        ),
        kf(
            "Share of 2015–2025 georeferenced records from the iNaturalist dataset",
            rsig(inat_share_since, 4),
            n_since_inat,
            unit="fraction",
            method="Year-facet counts for 2015–2025 on the iNaturalist dataset divided by all georeferenced year-facet counts in that window",
        ),
        kf(
            "Regional georeferencing rate",
            rsig(georef_rate, 4),
            n_geo_tot,
            unit="fraction",
            method="Sum of hasCoordinate=true counts divided by all occurrence counts, 26 countries",
        ),
    ]

    # sensitivity narratives use the same rounded numbers
    def sens_country(label, ex):
        return (
            f"{label}: lowest density is {NAME[ex['worst']]} at {rsig(ex['worst_v'])} records/km^2 "
            f"among 26 countries; highest is {NAME[ex['best']]} at {rsig(ex['best_v'])}; "
            f"max/min ratio {rsig(ex['ratio'])}."
        )

    sens = [
        {
            "what": f"Exclude the eBird Observation Dataset (datasetKey {EBIRD_KEY}), the largest dataset in every country, by subtracting its georeferenced counts.",
            "result": (
                f"{sens_country('All-time excluding eBird', ex_ebird)} "
                f"Second-lowest is {NAME[ex_ebird['second_worst']]} at {rsig(ex_ebird['second_v'])} records/km^2. "
                f"log2 change in best/worst ratio from 2000–2004 to 2020–2024 is {changes['exebird']['log2_ratio_change']} "
                f"(95% bootstrap CI {changes['exebird']['log2_ratio_change_ci'][0]} to {changes['exebird']['log2_ratio_change_ci'][1]}), "
                f"verdict {changes['exebird']['verdict']}. "
                f"Gini change {changes['exebird']['gini_change']} "
                f"(CI {changes['exebird']['gini_change_ci'][0]} to {changes['exebird']['gini_change_ci'][1]})."
            ),
        },
        {
            "what": f"Exclude iNaturalist datasetKey {INAT_KEY} by subtracting that dataset's georeferenced counts from each country (records belong to one dataset).",
            "result": (
                f"{sens_country('All-time', ex_exinat)} "
                f"2015–2025 lowest remains a country-level question on dated records. "
                f"log2 change in best/worst ratio from 2000–2004 to 2020–2024 is {changes['exinat']['log2_ratio_change']} "
                f"(95% bootstrap CI {changes['exinat']['log2_ratio_change_ci'][0]} to {changes['exinat']['log2_ratio_change_ci'][1]}), "
                f"verdict {changes['exinat']['verdict']}. "
                f"Gini change {changes['exinat']['gini_change']} "
                f"(CI {changes['exinat']['gini_change_ci'][0]} to {changes['exinat']['gini_change_ci'][1]}). "
                f"Main-filter verdict was {ch['verdict']}."
            ),
        },
        {
            "what": "Restrict to basisOfRecord=PRESERVED_SPECIMEN and hasCoordinate=true (museum specimens, not citizen-science observations).",
            "result": (
                f"{sens_country('All-time preserved', ex_pres)} "
                f"log2 change in best/worst ratio is {changes['preserved']['log2_ratio_change']} "
                f"(95% bootstrap CI {changes['preserved']['log2_ratio_change_ci'][0]} to {changes['preserved']['log2_ratio_change_ci'][1]}), "
                f"verdict {changes['preserved']['verdict']}. "
                f"Gini change {changes['preserved']['gini_change']} "
                f"(CI {changes['preserved']['gini_change_ci'][0]} to {changes['preserved']['gini_change_ci'][1]})."
            ),
        },
        {
            "what": "Drop the six Caribbean countries (CU, DO, HT, JM, PR, TT) and recompute the georeferenced best/worst gap on the remaining 20.",
            "result": (
                f"2000–2004 ratio {rsig(cont_early['ratio'])} ({NAME[cont_early['worst']]} to {NAME[cont_early['best']]}); "
                f"2020–2024 ratio {rsig(cont_late['ratio'])} ({NAME[cont_late['worst']]} to {NAME[cont_late['best']]}). "
                f"log2 change {cont_log} (95% CI {cont_log_ci[0]} to {cont_log_ci[1]}), verdict {cont_verdict}. "
                f"Gini {cont_gini_early} to {cont_gini_late} (change {cont_gini_change}, CI {cont_gini_ci[0]} to {cont_gini_ci[1]})."
            ),
        },
        {
            "what": "Alternate windows: georeferenced density in 2000–2009 versus 2016–2025, same 26 countries.",
            "result": (
                f"Ratio {rsig(dec_early['ratio'])} ({NAME[dec_early['worst']]} lowest, {NAME[dec_early['best']]} highest) versus "
                f"{rsig(dec_late['ratio'])} ({NAME[dec_late['worst']]} lowest, {NAME[dec_late['best']]} highest). "
                f"log2 change {dec_log} (95% CI {dec_log_ci[0]} to {dec_log_ci[1]}), verdict {dec_verdict}."
            ),
        },
        {
            "what": "Kingdom split of all-time georeferenced records (kingdomKey facet): Plantae versus Animalia.",
            "result": (
                f"Lowest Plantae density is {NAME[ex_plant['worst']]} at {rsig(ex_plant['worst_v'])} records/km^2; "
                f"highest is {NAME[ex_plant['best']]} at {rsig(ex_plant['best_v'])}. "
                f"Lowest Animalia density is {NAME[ex_anim['worst']]} at {rsig(ex_anim['worst_v'])}; "
                f"highest is {NAME[ex_anim['best']]} at {rsig(ex_anim['best_v'])}. "
                f"All-taxa lowest country is {NAME[ex_all['worst']]}."
            ),
        },
    ]

    # sources
    def group_source(name, query, field):
        n = 0
        stamps = []
        example = None
        for s in source_acc:
            nn, url, ts = s[field]
            n += int(nn)
            if ts:
                stamps.append(ts)
            if example is None:
                example = url
        return {
            "name": name,
            "query": query,
            "n_records": int(n),
            "retrieved_at": min(stamps) if stamps else None,
            "example_url": example,
        }

    sources = [
        group_source(
            "GBIF occurrence search, georeferenced, year and kingdom facets, by country",
            "GET https://api.gbif.org/v1/occurrence/search?hasCoordinate=true&country={ISO2}&facet=year&facet=kingdomKey&facetLimit=1000&limit=0",
            "geo",
        ),
        group_source(
            "GBIF occurrence search, all records (georeferencing denominator), by country",
            "GET https://api.gbif.org/v1/occurrence/search?country={ISO2}&limit=0",
            "all",
        ),
        group_source(
            "GBIF occurrence search, iNaturalist dataset, georeferenced, year facet, by country",
            f"GET https://api.gbif.org/v1/occurrence/search?hasCoordinate=true&datasetKey={INAT_KEY}&country={{ISO2}}&facet=year&facetLimit=1000&limit=0",
            "inat",
        ),
        group_source(
            "GBIF occurrence search, eBird dataset, georeferenced, year facet, by country",
            f"GET https://api.gbif.org/v1/occurrence/search?hasCoordinate=true&datasetKey={EBIRD_KEY}&country={{ISO2}}&facet=year&facetLimit=1000&limit=0",
            "ebird",
        ),
        group_source(
            "GBIF occurrence search, preserved specimens, georeferenced, year and kingdom facets, by country",
            "GET https://api.gbif.org/v1/occurrence/search?hasCoordinate=true&basisOfRecord=PRESERVED_SPECIMEN&country={ISO2}&facet=year&facet=kingdomKey&facetLimit=1000&limit=0",
            "pres",
        ),
        group_source(
            "GBIF occurrence search, datasetKey facet (top 5), georeferenced, by country",
            "GET https://api.gbif.org/v1/occurrence/search?hasCoordinate=true&country={ISO2}&facet=datasetKey&facetLimit=5&limit=0",
            "dataset",
        ),
    ]
    admin_n = 0
    admin_ts = []
    admin_urls = []
    for iso, blob in admin_raw.items():
        admin_n += int(blob["n_geo"])
        admin_ts += [blob["ts_all"], blob["ts_since"]]
        admin_urls += [blob["url_all"], blob["url_since"]]
    sources.append({
        "name": "GBIF stateProvince facet for BR, MX, CO, PE, AR",
        "query": "GET https://api.gbif.org/v1/occurrence/search?hasCoordinate=true&country={BR|MX|CO|PE|AR}&facet=stateProvince&facetLimit=5000&limit=0 and the same with year=2015,2025",
        "n_records": int(admin_n),
        "retrieved_at": min(t for t in admin_ts if t),
        "example_url": admin_urls[0],
    })
    sources.append({
        "name": "World Bank land area 2022 as shipped in lib/latam/regions.py AREA_KM2",
        "query": "static table AREA_KM2 for 26 ISO2 codes; vintage year 2022, not a live request",
        "n_records": 26,
        "retrieved_at": "2022-12-31T00:00:00+00:00",
    })
    sources.append({
        "name": "Wikidata first-level admin areas (P2046 via country P150), with two documented corrections",
        "query": "SPARQL: country wdt:P297 {BR,MX,CO,PE,AR}; wdt:P150; wdt:P2046. Retrieved 2026-10-16. Tierra del Fuego set to 21571 km^2 (Isla Grande; Wikidata 987168 includes the Antarctic claim). CABA added at 203.3 km^2 (Q1486).",
        "n_records": int(sum(len(v) for v in ADMIN.values())),
        "retrieved_at": "2026-10-16T16:20:09+00:00",
    })

    admin_table = []
    for iso in ADMIN_ISOS:
        for u in admin[iso]["units"]:
            admin_table.append(pack_unit(u))
    diag_out = {}
    for iso in ADMIN_ISOS:
        d = admin[iso]["diag"]
        diag_out[iso] = {
            "all": {
                "facet_rows": d["all"]["facet_rows"],
                "facet_sum": d["all"]["facet_sum"],
                "matched": d["all"]["matched"],
                "match_frac_of_facet": rsig(d["all"]["match_frac_of_facet"], 4),
                "truncated": d["all"]["truncated"],
                "null_state_records": d["all"]["null_state_records"],
                "unmatched_top": d["all"]["unmatched_top"],
            },
            "since_2015_2025": {
                "facet_rows": d["since"]["facet_rows"],
                "facet_sum": d["since"]["facet_sum"],
                "matched": d["since"]["matched"],
                "match_frac_of_facet": rsig(d["since"]["match_frac_of_facet"], 4),
                "truncated": d["since"]["truncated"],
                "null_state_records": d["since"]["null_state_records"],
                "unmatched_top": d["since"]["unmatched_top"],
            },
        }

    geo_windows_public = []
    for rec in windows_out["geo"]:
        geo_windows_public.append(rec)
    # area-weighted gini point estimates already on rec; add CI from boot
    g_s, r_s, g_w, dlog, dgini = boots["geo"]
    for i, rec in enumerate(geo_windows_public):
        lo, hi = pct_ci(g_w[:, i], nd=4)
        rec["gini_area_weighted_ci"] = [lo, hi]
    w_gini_change = rdec(
        geo_windows_public[-1]["gini_area_weighted"] - geo_windows_public[0]["gini_area_weighted"], 4
    )
    # paired weighted gini change CI
    w_delta = g_w[:, -1] - g_w[:, 0]
    w_delta_ci = list(pct_ci(w_delta, nd=4))

    limitations = [
        "GBIF is a sampling-effort surface, not a survey. Records follow roads, cities, research stations, and protected areas, and citizen-science platforms dominate after 2015. Density per km² removes land area but not observer effort or species richness: an Amazonian state should hold more records than a desert if sampling were even per species, so a low density understates the biological shortfall there.",
        "The land-area denominator (World Bank 2022 country areas; Wikidata admin-1 areas) does not include exclusive economic zones. Marine records filed to a country inflate coastal and island densities. Coordinate centroids and records with huge coordinate uncertainty still count as georeferenced because the query is only hasCoordinate=true.",
        "All-time density includes undated records and 2026 (a partial year as of this run). Window and 2015–2025 densities use the year facet only, so they miss records with a null year. Publication lag means the newest years are incomplete.",
        "The primary series is every georeferenced record. eBird is the largest dataset in every country; removing it changes which country is thinnest. iNaturalist is a much smaller share, so excluding it barely moves the ranking. Preserved specimens are the museum-effort control and are a different quantity, not a drop-in replacement for the primary series.",
        "stateProvince is free text. Counts were aggregated with a deterministic alias list; ambiguous strings (two states, roads, municipalities) were left unmatched. Unmatched records are omitted, so admin-1 densities are slight undercounts. A unit with zero matched records is not declared empty. Admin-1 coverage was limited to Brazil, Mexico, Colombia, Peru, and Argentina. Tierra del Fuego uses 21571 km² (Isla Grande), not the Antarctic claim. Records with a null stateProvince are not assigned to any unit.",
        "The country bootstrap of the best-to-worst ratio cannot exceed the full-sample ratio, because a resample cannot invent a country more extreme than the observed extremes. The upper end of that percentile interval therefore sits on the point estimate. It measures how far the ratio falls when extreme countries are omitted. The 26 countries are the whole region, so the point ratio is a census figure. Garwood intervals on one country's count are counting error only and are tiny at these sample sizes. The ratio itself is less stable than the Gini because it uses only two countries.",
        f"Minimum fraction of stateProvince facet records matched to a canonical admin-1 unit was {rsig(min_match, 4)}. Facet limit was 5000 names per country-period.",
    ]

    runtime = round(time.perf_counter() - t0, 1)
    result = {
        "slug": "sampling-gaps-latam",
        "question": (
            "Which Latin American countries and first-level subdivisions have the lowest "
            "georeferenced GBIF occurrence density (records/km², all-time and 2015–2025), "
            "and has the best-to-worst country gap widened or narrowed since 2000?"
        ),
        "status": status,
        "key_findings": findings,
        "data": {
            "sources": sources,
            "provenance": gbif.provenance(),
        },
        "sensitivity": sens,
        "limitations": limitations,
        "confidence": confidence,
        "figures": [
            {
                "file": "figures/country_density.png",
                "caption": (
                    f"Georeferenced GBIF records per km² for 26 Latin American countries, "
                    f"all years versus 2015–2025. Lowest all-time density is {worst_row['name']} "
                    f"at {worst_row['density_all']} records/km²; highest is {best_row['name']} "
                    f"at {best_row['density_all']}."
                ),
            },
            {
                "file": "figures/coverage_gap.png",
                "caption": (
                    f"Best-to-worst density ratio and unweighted Gini by five-year window. "
                    f"The shaded band is the 95% country-bootstrap interval for all georeferenced records. "
                    f"log2 change in the ratio from 2000–2004 to 2020–2024 is {ch['log2_ratio_change']} "
                    f"(CI {ch['log2_ratio_change_ci'][0]} to {ch['log2_ratio_change_ci'][1]}), verdict {ch['verdict']}."
                ),
            },
            {
                "file": "figures/admin1_lowest.png",
                "caption": (
                    f"Twelve lowest-density matched admin-1 units in Brazil, Mexico, Colombia, Peru, and Argentina. "
                    f"Lowest all-time is {lowest_u['display']} ({lowest_u['iso']}) at {rsig(lowest_u['density_all'])} records/km²."
                ),
            },
            {
                "file": "figures/georef_rate.png",
                "caption": (
                    f"Share of GBIF occurrence records with coordinates, by country. "
                    f"The regional rate is {rsig(100 * georef_rate, 4)}% of {n_all_tot} records."
                ),
            },
        ],
        "countries": list(ISO2),
        "runtime_s": runtime,
        "model": "grok-4.7",
        "tables": {
            "regional": {
                "n_countries": 26,
                "area_km2": area_tot,
                "n_records": n_all_tot,
                "n_georeferenced": n_geo_tot,
                "georef_rate": rsig(georef_rate, 4),
                "regional_density": rsig(regional_density),
                "n_since_2015_2025": n_since_tot,
                "density_since_regional": rsig(n_since_tot / area_tot),
                "n_inat": n_inat_tot,
                "inat_share": rsig(inat_share, 4),
                "n_inat_since": n_since_inat,
                "inat_share_since": rsig(inat_share_since, 4),
                "n_ebird": n_ebird_tot,
                "ebird_share": rsig(ebird_share, 4),
                "n_ebird_since": n_since_ebird,
                "ebird_share_since": rsig(ebird_share_since, 4),
                "exebird_worst": ex_ebird["worst"],
                "exebird_worst_density": rsig(ex_ebird["worst_v"]),
                "exebird_second": ex_ebird["second_worst"],
                "exebird_second_density": rsig(ex_ebird["second_v"]),
                "exebird_best": ex_ebird["best"],
                "exebird_best_density": rsig(ex_ebird["best_v"]),
                "exebird_ratio": rsig(ex_ebird["ratio"]),
                "exebird_log2": changes["exebird"]["log2_ratio_change"],
                "exebird_log2_ci": changes["exebird"]["log2_ratio_change_ci"],
                "exebird_gini_change": changes["exebird"]["gini_change"],
                "exebird_gini_change_ci": changes["exebird"]["gini_change_ci"],
                "exebird_verdict": changes["exebird"]["verdict"],
                "n_preserved": n_pres_tot,
                "preserved_share": rsig(pres_share, 4),
                "year_facet_sum": year_sum,
                "undated_georef_share": rsig(undated_share, 4),
                "n_boot": N_BOOT,
                "seed": SEED,
                "min_admin_match_frac": rsig(min_match, 4),
                "n_admin_units": len(all_units),
                "n_admin_units_zero_matched": len(zeros),
                "zero_matched_units": [f"{u['display']} ({u['iso']})" for u in zeros],
                "loo_log2_ratio_change_min": loo_lo,
                "loo_log2_ratio_change_max": loo_hi,
                "area_weighted_gini_2000_2004": geo_windows_public[0]["gini_area_weighted"],
                "area_weighted_gini_2020_2024": geo_windows_public[-1]["gini_area_weighted"],
                "area_weighted_gini_change": w_gini_change,
                "area_weighted_gini_change_ci": w_delta_ci,
                "all_time_gini": rdec(ex_all["gini"], 4),
                "all_time_gini_ci": list(all_gini_ci),
                "gap_abs_2000_2004": windows_out["geo"][0]["gap_abs"],
                "gap_abs_2020_2024": windows_out["geo"][-1]["gap_abs"],
                "second_lowest_admin": pack_unit(second_u),
                "lowest_large_admin_since": pack_unit(lowest_large_since),
                "per_country_lowest_admin": per_country_lowest,
                "exinat_worst": ex_exinat["worst"],
                "exinat_worst_density": rsig(ex_exinat["worst_v"]),
                "preserved_worst": ex_pres["worst"],
                "preserved_worst_density": rsig(ex_pres["worst_v"]),
                "plantae_worst": ex_plant["worst"],
                "plantae_worst_density": rsig(ex_plant["worst_v"]),
                "animalia_worst": ex_anim["worst"],
                "animalia_worst_density": rsig(ex_anim["worst_v"]),
                "plantae_best": ex_plant["best"],
                "plantae_best_density": rsig(ex_plant["best_v"]),
                "animalia_best": ex_anim["best"],
                "animalia_best_density": rsig(ex_anim["best_v"]),
                "cont_log2": cont_log,
                "cont_log2_ci": cont_log_ci,
                "cont_verdict": cont_verdict,
                "decade_log2": dec_log,
                "decade_log2_ci": dec_log_ci,
                "decade_verdict": dec_verdict,
                "main_verdict": ch["verdict"],
            },
            "countries": table,
            "windows_georeferenced": geo_windows_public,
            "windows_exinat": windows_out["exinat"],
            "windows_preserved": windows_out["preserved"],
            "windows_exebird": windows_out["exebird"],
            "changes": changes,
            "admin1": admin_table,
            "admin1_match": diag_out,
        },
    }

    def convert(o):
        if isinstance(o, dict):
            return {str(k): convert(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [convert(v) for v in o]
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            x = float(o)
            if not math.isfinite(x):
                return None
            return x
        if isinstance(o, float):
            if not math.isfinite(o):
                return None
            return o
        return o

    dest = out / "result.json"
    dest.write_text(json.dumps(convert(result), indent=2, ensure_ascii=False) + "\n")
    errs = validate_result(dest)
    if errs:
        print("VALIDATION ERRORS:", errs, flush=True)
        sys.exit(1)
    print("status", status)
    print("worst", worst_row["name"], worst_row["density_all"], "best", best_row["name"], best_row["density_all"])
    print("since worst", worst_since_row["name"], worst_since_row["density_since"], "best", best_since_row["name"], best_since_row["density_since"])
    print("verdict", ch["verdict"], "log2", ch["log2_ratio_change"], "CI", ch["log2_ratio_change_ci"])
    print("gini change", ch["gini_change"], ch["gini_change_ci"])
    print("admin", lowest_u["display"], lowest_u["iso"], rsig(lowest_u["density_all"]), "match", rsig(min_match, 4))
    print("large", lowest_large["display"], lowest_large["iso"], rsig(lowest_large["density_all"]))
    print("confidence", confidence, "runtime", runtime)
    print("zeros", len(zeros))
    for iso in ADMIN_ISOS:
        print(iso, "match", diag_out[iso]["all"]["match_frac_of_facet"], "trunc", diag_out[iso]["all"]["truncated"])


if __name__ == "__main__":
    main()
