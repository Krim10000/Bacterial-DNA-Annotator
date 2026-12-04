#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Construye módulos funcionales sigma sobre la capa sigma -> operón.

Un **módulo** es un par (sigma, término funcional normalizado). Los términos se
extraen de `target_functions` (producto, EC, RHEA) y, opcionalmente, de
`data/regulation/<genoma>/genes.tsv`. El término `kw` es una palabra clave de un
vocabulario controlado y **no** es una anotación GO ni una función confirmada.

Salidas por genoma:

    data/sigma/modules/<genoma>/sigma_modules.tsv
    data/sigma/modules/<genoma>/sigma_modules_summary.json
    data/sigma/modules/<genoma>/sigma_modules_report.md

Con `--all` además:

    data/sigma/modules/sigma_modules_all.tsv
    data/sigma/modules/sigma_modules_all_summary.json
    data/sigma/modules/sigma_modules_all_report.md

La tabla global agrega por (sigma, término) y no duplica filas por genoma.

Modo `--gold` (auxiliar, para genomas sin `sigma_regulon.tsv`): deriva una red
sigma -> operón a partir de TSS curados (`data/sigma/gold/<genoma>/`) y operones
de `data/dbtbs/gt_operons.tsv`, con mapeo posicional documentado. No sustituye la
red de predicción y se marca `source=gold_tss_mapped` en todas las filas.

Uso:
    .venv/bin/python scripts/sigma/80_build_modules.py --genome ecoli_k12
    .venv/bin/python scripts/sigma/80_build_modules.py --all --limit 5
    .venv/bin/python scripts/sigma/80_build_modules.py --genome subtilis --gold
    .venv/bin/python scripts/sigma/80_build_modules.py --selftest

No usa red, no instala paquetes y no escribe fuera de `--out`
(por defecto `data/sigma/modules/`).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import re
import sys
import tempfile
import time
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Callable, Iterable, Iterator

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"
DEFAULT_OUT = ROOT / "data" / "sigma" / "modules"
DEFAULT_DATA_ROOT = ROOT / "data"

# --------------------------------------------------------------------------
# Esquema de salida
# --------------------------------------------------------------------------
OUTPUT_COLS = [
    "genome",
    "module_id",
    "sigma",
    "sigma_class",
    "term_type",
    "term",
    "term_label",
    "scope",
    "n_operons",
    "n_genes",
    "n_operons_strong",
    "n_operons_medium",
    "n_operons_low",
    "n_operons_none",
    "n_operons_assigned",
    "n_operons_ambiguous",
    "n_operons_unresolved",
    "n_operons_status_unknown",
    "confidence_tier",
    "mean_confidence",
    "genomes_support",
    "genomes_list",
    "examples",
    "tf_status",
    "tf_overlap",
    "tf_names",
    "enrichment_status",
    "enrich_pvalue",
    "enrich_qvalue",
    "enrich_odds_ratio",
    "enrich_direction",
    "n_scope_operons",
    "n_scope_sigma",
    "n_scope_term",
    "frac_within_sigma",
    "frac_background",
    "evidence",
    "provenance",
]

REGULON_COLS = [
    "genome", "operon_id", "operon_label", "sigma", "sigma_class",
    "confidence_label", "sigma_status", "target_genes", "target_functions",
    "tf_overlap", "tf_names", "pathway_context", "evidence", "detected_by",
    "provenance",
]
GOLD_AUDIT_COLS = REGULON_COLS + [
    "mapping_kind", "tss_pos", "tss_strand", "dist_to_start",
    "n_tss_candidates", "source", "pmid",
]

TERM_TYPE_ORDER = {"ec": 0, "rhea": 1, "kw": 2, "product": 3}
TERM_TYPE_LABEL = {"ec": "EC", "rhea": "RHEA", "kw": "palabra clave",
                   "product": "producto"}

STRONG_LABELS = {
    "sospecha_fuerte", "fuerte", "gold_curated", "curated", "high", "alta",
}
MEDIUM_LABELS = {"sospecha_media", "media", "medium"}
LOW_LABELS = {"sospecha_baja", "baja", "low"}
CONFIDENCE_WEIGHTS = {"strong": 1.0, "medium": 0.66, "low": 0.33, "none": 0.05}

SIGMA_CLASS_FALLBACK = {
    "sigma70": "housekeeping",
    "sigma54": "alternative",
    "sigma32": "stress",
    "sigma38": "stationary",
    "sigma28": "flagellar",
    "sigma24": "ecf",
    "sigma19": "ecf",
    "sigmaE": "ecf",
    "sigmaB": "stress",
    "sigmaH": "sporulation",
    "sigmaK": "sporulation",
    "sigmaF": "sporulation",
    "sigma_unresolved": "unknown",
}

# Límites de presentación. No cambian el conteo: solo ejemplos/listas.
MAX_EXAMPLES = 3
MAX_TF_NAMES = 20
MAX_GENOMES_LIST = 12
MIN_ENRICH_SCOPE = 10

# --------------------------------------------------------------------------
# Vocabulario controlado de palabras clave.
#
# Es una heurística de agrupación, no una ontología. Un gen aporta como máximo
# UNA palabra clave, la primera que coincide en este orden (más específica
# primero). El texto analizado es el producto normalizado, nunca el nombre del
# gen, para no confundir nombres con funciones.
# --------------------------------------------------------------------------
KEYWORD_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = tuple(
    (label, re.compile(pattern))
    for label, pattern in (
        ("flagellar",
         r"flagell|flagellin|\bflg[a-z]|\bflh[a-z]|\bfli[a-z]|motility|"
         r"chemotaxis|hook|basal body"),
        ("sporulation",
         r"sporulat|\bspore\b|germinat|mother cell|forespore"),
        ("chaperone",
         r"chaperon|heat shock|\bdnak\b|\bgrol\b|\bgroes\b|\bhtpg\b|"
         r"\bhsp\d|\bibp[ab]?\b"),
        ("protease",
         r"protease|peptidase|proteol|\bclp[abpx]\b|\blon\b|\bhtpx\b|"
         r"\bdegp\b|\bftsh\b"),
        ("ribosomal",
         r"ribosom|\brrna\b|\b50s\b|\b30s\b|16s|23s|5s rrna|"
         r"\brpl[a-z]|\brps[a-z]|\brpm[a-z]"),
        ("translation",
         r"translation|trna|aminoacyl|elongation factor|initiation factor|"
         r"release factor|ribosome recycling"),
        ("transcription",
         r"rna polymerase|transcription|sigma factor|"
         r"transcriptional regulator|helix turn helix|two component"),
        ("dna replication",
         r"dna replication|dna polymerase|helicase|primase|replisome|"
         r"\bdnaa\b|\bdnab\b|\bdnae\b|\bdnaq\b|\bssb\b|gyrase|topoisomerase"),
        ("dna repair",
         r"dna repair|recombin|excision repair|mismatch repair|photolyase|"
         r"translesion|\bmuts\b|\bmutl\b|\breca\b|\buvr[a-z]|\bruv[a-z]"),
        ("cell division",
         r"cell division|septum|ftsz|divisome|chromosome segregation|"
         r"partition"),
        ("cell wall",
         r"cell wall|peptidoglycan|murein|lipopolysaccharide"),
        ("transport",
         r"transport|permease|symporter|antiporter|abc transporter|"
         r"atp binding cassette|porin|channel|efflux|\bpump\b"),
        ("membrane", r"membrane"),
        ("oxidative stress",
         r"oxidative|superoxide|catalase|peroxidase|\bsod[abc]?\b|"
         r"glutathione|thioredoxin"),
        ("osmotic stress",
         r"osmotic|\bosmo|trehalose|glycogen|betaine"),
        ("nitrogen",
         r"nitrogen|\bnif[a-z]|nitrate|nitrite|glutamine synthetase|"
         r"ammonium"),
        ("iron", r"\biron\b|ferric|ferrous|siderophore|heme|enterobactin"),
        ("sulfur", r"sulfur|sulfate|sulfite|thiosulfate"),
        ("phosphorus", r"phosphate|phosphonate|phosphorus"),
        ("carbohydrate",
         r"glycolysis|gluconeogenesis|pentose|\bsugar\b|glucose|fructose|"
         r"ribose|galactose|lactose|maltose|sucrose|xylose"),
        ("lipid", r"fatty acid|\blipid|acyl|phospholipid"),
        ("amino acid",
         r"aminotransferase|decarboxylase|deaminase|amino acid"),
        ("nucleotide", r"nucleotide|purine|pyrimidine|nucleoside"),
        ("metabolism",
         r"dehydrogenase|kinase|synthase|transferase|oxidase|reductase|"
         r"hydrolase|isomerase|lyase|ligase|mutase|phosphatase|"
         r"decarboxylase"),
        ("virulence",
         r"virulence|toxin|hemolysin|adhesin|invasion|secretion system"),
        ("biofilm", r"biofilm|curli|fimbri|\bpili\b|adhesin"),
        ("antibiotic resistance",
         r"resistance|beta lactamase|tetracycline|chloramphenicol|"
         r"aminoglycoside"),
        ("hydrogenase", r"hydrogenase|formate dehydrogenase|hydrogen"),
        ("photosynthesis",
         r"photosynth|light harvesting|bacteriochlorophyll|carotenoid"),
    )
)

EC_RE = re.compile(r"\[?\s*EC\s*[:#]?\s*([0-9]+\.[0-9]+\.[0-9]+\.[0-9]+)", re.I)
RHEA_RE = re.compile(r"RHEA\s*[:\-]?\s*(\d+)", re.I)
BARE_EC_RE = re.compile(r"^\s*([0-9]+\.[0-9]+\.[0-9]+\.[0-9]+)\s*$")
GENERIC_PRODUCT_RE = re.compile(
    r"^(hypothetical|putative|probable|possible|predicted|uncharacterized|"
    r"unknown|conserved|duf|protein of unknown)\b"
)
MOBILE_PRODUCT_RE = re.compile(
    r"\b(transposase|integrase|insertion element|transposon|mobile element|"
    r"is\d+)\b"
)

csv.field_size_limit(10_000_000)


# --------------------------------------------------------------------------
# Utilidades de texto, IO y formato
# --------------------------------------------------------------------------
def _cell(value: Any) -> str:
    """Normaliza una celda para TSV: sin tabs ni saltos de línea."""
    if value is None:
        return ""
    return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ").strip()


def normalize_text(value: Any) -> str:
    """Minúsculas, ASCII y separadores simples. Determinista."""
    text = unicodedata.normalize("NFKD", str(value))
    text = text.encode("ascii", "ignore").decode("ascii").lower()
    text = re.sub(r"[^a-z0-9]+", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def parse_genes(raw: Any) -> list[str]:
    """Lista de genes de `target_genes` (coma). Descarta vacíos y placeholders."""
    text = _cell(raw)
    if not text or text.lower() in {"not_available", "not available", "na",
                                     "none", "-"}:
        return []
    out: list[str] = []
    seen: set[str] = set()
    for item in re.split(r"[,\s]+", text):
        gene = item.strip()
        if not gene or gene in {"-", "not_available"} or gene in seen:
            continue
        seen.add(gene)
        out.append(gene)
    return out


def _slug(value: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("_")
    return slug or "na"


def _confidence_bucket(label: Any) -> str:
    text = _cell(label).lower()
    if text in STRONG_LABELS:
        return "strong"
    if text in MEDIUM_LABELS:
        return "medium"
    if text in LOW_LABELS:
        return "low"
    return "none"


def _status_bucket(label: Any) -> str:
    text = _cell(label).lower()
    if text == "assigned":
        return "assigned"
    if text == "ambiguous":
        return "ambiguous"
    if text == "unresolved":
        return "unresolved"
    return "unknown"


def confidence_tier(counts: dict[str, int]) -> str:
    """Tier cualitativo a partir de conteos strong/medium/low/none."""
    strong = int(counts.get("strong", 0))
    medium = int(counts.get("medium", 0))
    low = int(counts.get("low", 0))
    none = int(counts.get("none", 0))
    total = strong + medium + low + none
    if total <= 0:
        return "baja"
    if strong and (strong * 2 >= total or total <= 2):
        return "alta"
    if strong + medium >= max(1, math.ceil(total / 2)):
        return "media"
    return "baja"


def _mean_confidence(counts: dict[str, int]) -> float:
    total = sum(int(counts.get(k, 0)) for k in
                ("strong", "medium", "low", "none"))
    if total <= 0:
        return 0.0
    return sum(CONFIDENCE_WEIGHTS[k] * int(counts.get(k, 0))
               for k in CONFIDENCE_WEIGHTS) / total


def _fmt_float(value: Any, digits: int = 6) -> str:
    if value is None:
        return "not_available"
    try:
        number = float(value)
    except (TypeError, ValueError):
        return "not_available"
    if not math.isfinite(number):
        return "not_available"
    return f"{number:.{digits}g}"


def _atomic_write_text(path: Path, writer: Callable[[Any], None]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp",
                               dir=str(path.parent))
    os.close(fd)
    tmp_path = Path(tmp)
    try:
        with tmp_path.open("w", encoding="utf-8", newline="") as fh:
            writer(fh)
        os.replace(tmp_path, path)
        try:
            os.chmod(path, 0o644)
        except OSError:
            pass
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise


def _write_tsv(path: Path, rows: Iterable[dict[str, Any]],
               cols: list[str]) -> None:
    def _writer(fh: Any) -> None:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(_cell(row.get(col, "")) for col in cols) + "\n")

    _atomic_write_text(path, _writer)


def _write_json(path: Path, obj: Any) -> None:
    def _writer(fh: Any) -> None:
        json.dump(obj, fh, ensure_ascii=False, indent=2)
        fh.write("\n")

    _atomic_write_text(path, _writer)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        try:
            header = next(reader)
        except StopIteration:
            return []
        rows: list[dict[str, str]] = []
        for values in reader:
            if not values:
                continue
            if len(values) < len(header):
                values = values + [""] * (len(header) - len(values))
            rows.append({name: values[i] for i, name in enumerate(header)})
        return rows


def _read_gzip_lines(path: Path) -> Iterator[str]:
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            yield from fh
    else:
        with path.open(encoding="utf-8", errors="replace") as fh:
            yield from fh


# --------------------------------------------------------------------------
# Parseo de funciones y términos
# --------------------------------------------------------------------------
def split_function_entries(raw: Any) -> list[str]:
    text = _cell(raw)
    if not text or text.lower() in {"not_available", "not available", "na",
                                     "none"}:
        return []
    return [entry for entry in (part.strip() for part in re.split(r";\s*", text))
            if entry]


def parse_function_entry(entry: str) -> tuple[str, str, set[str], set[str]] | None:
    """Devuelve (gen, producto_normalizado, ECs, RHEAs) de una entrada."""
    text = _cell(entry)
    if not text:
        return None
    if "(+" in text and "más)" in text:
        return None

    ecs = set(EC_RE.findall(text))
    rheas = {"RHEA:" + number for number in RHEA_RE.findall(text)}

    gene = ""
    product = text
    if ":" in text:
        left, right = text.split(":", 1)
        left = left.strip()
        right = right.strip()
        if left and right and " " not in left and len(left) <= 64:
            gene = left
            product = right

    product = EC_RE.sub(" ", product)
    product = RHEA_RE.sub(" ", product)
    product = re.sub(r"\[[^\]]*\]", " ", product)
    product = normalize_text(product)
    return gene, product, ecs, rheas


def keyword_for_product(product: Any) -> str | None:
    """Primera palabra clave que coincide (orden específico -> general)."""
    text = normalize_text(product)
    if not text:
        return None
    for label, pattern in KEYWORD_PATTERNS:
        if pattern.search(text):
            return label
    return None


def product_term(product: Any, gene: Any = "") -> str | None:
    """Producto normalizado si es informativo; descarta genéricos y móviles."""
    text = normalize_text(product)
    if not text or len(text) < 4:
        return None
    if gene and text == normalize_text(gene):
        return None
    if GENERIC_PRODUCT_RE.match(text) or MOBILE_PRODUCT_RE.search(text):
        return None
    if len(text.split()) < 2 and len(text) < 6:
        return None
    return text


def _ec_from_field(raw: Any) -> set[str]:
    """ECs de una celda `ec` de genes.tsv o de un atributo GFF."""
    text = _cell(raw)
    if not text or text.lower() in {"not_available", "na", "none"}:
        return set()
    ecs = set(EC_RE.findall(text))
    for part in re.split(r"[,;]\s*", text):
        match = BARE_EC_RE.match(part)
        if match:
            ecs.add(match.group(1))
    return ecs


def extract_terms(target_functions: Any, target_genes: Any = "",
                  gene_annotations: dict[str, dict[str, str]] | None = None,
                  *, add_gene_ec: bool = True) -> list[tuple[str, str]]:
    """Términos (tipo, valor) de un operón, deduplicados y ordenados.

    Tipos: ``ec``, ``rhea``, ``kw`` y ``product``. Si no hay términos
    informativos devuelve ``[]``; el llamador decide reportar
    ``not_available``.
    """
    terms: set[tuple[str, str]] = set()
    for entry in split_function_entries(target_functions):
        parsed = parse_function_entry(entry)
        if parsed is None:
            continue
        gene, product, ecs, rheas = parsed
        for ec in ecs:
            terms.add(("ec", ec))
        for rhea in rheas:
            terms.add(("rhea", rhea))
        if product:
            keyword = keyword_for_product(product)
            if keyword:
                terms.add(("kw", keyword))
            normalized_product = product_term(product, gene)
            if normalized_product:
                terms.add(("product", normalized_product))

    if add_gene_ec and gene_annotations:
        for gene in parse_genes(target_genes):
            meta = gene_annotations.get(gene)
            if not meta:
                continue
            for ec in _ec_from_field(meta.get("ec", "")):
                terms.add(("ec", ec))

    return sorted(terms, key=lambda item: (TERM_TYPE_ORDER[item[0]], item[1]))


def load_gene_annotations(data_root: Path, genome: str
                          ) -> dict[str, dict[str, str]]:
    """Índice gen -> {product, ec} desde data/regulation/<genoma>/genes.tsv."""
    path = Path(data_root) / "regulation" / genome / "genes.tsv"
    index: dict[str, dict[str, str]] = {}
    for row in _read_tsv(path):
        meta = {
            "product": _cell(row.get("product")),
            "ec": _cell(row.get("ec")),
        }
        for key in ("gene_name", "locus_tag", "gene_id"):
            name = _cell(row.get(key))
            if not name:
                continue
            current = index.setdefault(name, {"product": "", "ec": ""})
            if meta["product"] and not current["product"]:
                current["product"] = meta["product"]
            if meta["ec"] and not current["ec"]:
                current["ec"] = meta["ec"]
    return index


# --------------------------------------------------------------------------
# Estadística: Fisher unilateral + Benjamini-Hochberg
# --------------------------------------------------------------------------
def _log_comb(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return (math.lgamma(n + 1) - math.lgamma(k + 1)
            - math.lgamma(n - k + 1))


def fisher_exact_greater(a: int, b: int, c: int, d: int) -> float:
    """P(X >= a) para la tabla [[a, b], [c, d]] (alternativa greater).

    Implementación pura con enteros exactos para tablas pequeñas y log-gamma
    para tablas grandes. Es la ruta usada en tests y como fallback sin SciPy.
    """
    a, b, c, d = int(a), int(b), int(c), int(d)
    if min(a, b, c, d) < 0:
        raise ValueError("conteos negativos en la tabla de contingencia")
    n = a + b + c + d
    if n == 0:
        return 1.0
    row1 = a + b
    col1 = a + c
    if row1 == 0 or col1 == 0:
        return 1.0
    low = max(0, row1 + col1 - n)
    high = min(row1, col1)
    if a > high:
        return 0.0
    if a <= low:
        return 1.0

    if n <= 5000:
        denominator = math.comb(n, col1)
        numerator = sum(
            math.comb(row1, k) * math.comb(n - row1, col1 - k)
            for k in range(a, high + 1)
        )
        return min(1.0, numerator / denominator)

    # Cola logarítmica para tablas grandes; evita desbordar float.
    log_denominator = _log_comb(n, col1)
    probabilities = []
    for k in range(a, high + 1):
        log_p = (_log_comb(row1, k) + _log_comb(n - row1, col1 - k)
                 - log_denominator)
        if log_p > -745.0:
            probabilities.append(math.exp(log_p))
    value = math.fsum(probabilities) if probabilities else 0.0
    return min(1.0, value)


def fisher_pvalue(a: int, b: int, c: int, d: int) -> float:
    """Fisher unilateral; usa SciPy si está disponible, con fallback puro."""
    if min(a, b, c, d) < 0:
        raise ValueError("conteos negativos en la tabla de contingencia")
    try:
        from scipy.stats import fisher_exact  # type: ignore
    except Exception:  # noqa: BLE001
        return fisher_exact_greater(a, b, c, d)
    result = fisher_exact([[a, b], [c, d]], alternative="greater")
    # SciPy >=1.9 devuelve SignificanceResult(.pvalue); versiones antiguas,
    # una tupla (odds_ratio, pvalue).
    pvalue = getattr(result, "pvalue", None)
    if pvalue is None:
        pvalue = result[1]
    return float(pvalue)


def bh_fdr(pvalues: Iterable[float]) -> list[float]:
    """q-valores Benjamini-Hochberg, con empates agrupados y monotonía."""
    values = [min(1.0, max(0.0, float(p))) for p in pvalues]
    m = len(values)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda index: (values[index], index))
    ranks = [0] * m
    position = 0
    while position < m:
        end = position
        while end + 1 < m and values[order[end + 1]] == values[order[position]]:
            end += 1
        for offset in range(position, end + 1):
            ranks[order[offset]] = end + 1
        position = end + 1

    qvalues = [1.0] * m
    previous = 1.0
    for rank in range(m, 0, -1):
        index = order[rank - 1]
        adjusted = values[index] * m / ranks[index]
        previous = min(previous, adjusted)
        qvalues[index] = min(1.0, previous)
    return qvalues


# --------------------------------------------------------------------------
# Construcción de módulos
# --------------------------------------------------------------------------
def _new_accumulator() -> dict[str, Any]:
    return {
        "operon_ids": set(),
        "genes": set(),
        "strong": 0,
        "medium": 0,
        "low": 0,
        "none": 0,
        "assigned": 0,
        "ambiguous": 0,
        "unresolved": 0,
        "status_unknown": 0,
        "sigma_class": "",
        "examples": [],
        "tf_sum": 0,
        "tf_known_operons": 0,
        "tf_missing_operons": 0,
        "tf_names": set(),
    }


def _parse_tf_overlap(value: Any) -> int | None:
    text = _cell(value).lower()
    if text in {"", "not_available", "not available", "na", "none"}:
        return None
    try:
        return max(0, int(float(text)))
    except (TypeError, ValueError):
        return None


def _tf_names(value: Any) -> set[str]:
    text = _cell(value)
    if not text or text.lower() in {"not_available", "na", "none"}:
        return set()
    return {part.strip() for part in re.split(r"[;,]", text) if part.strip()}


def _example_text(row: dict[str, Any], genes: list[str]) -> str:
    label = _cell(row.get("operon_label")) or _cell(row.get("operon_id"))
    preview = ",".join(genes[:3])
    return f"{label}({preview})" if preview else label


def _enrichment(a: int, scope_sigma: int, scope_term: int, scope_total: int,
                min_scope: int = MIN_ENRICH_SCOPE) -> dict[str, Any]:
    """Fisher unilateral del módulo contra el resto del scope."""
    empty = {
        "status": "not_available",
        "pvalue": None,
        "odds_ratio": None,
        "n_scope_sigma": scope_sigma,
        "n_scope_term": scope_term,
        "n_scope_operons": scope_total,
    }
    if scope_total < min_scope or a <= 0 or scope_sigma <= 0 or scope_term <= 0:
        return empty
    b = scope_sigma - a
    c = scope_term - a
    d = scope_total - a - b - c
    if min(b, c, d) < 0:
        return empty
    pvalue = fisher_pvalue(a, b, c, d)
    odds = (a * d) / (b * c) if b * c > 0 else None
    return {
        "status": "ok",
        "pvalue": pvalue,
        "odds_ratio": odds,
        "n_scope_sigma": scope_sigma,
        "n_scope_term": scope_term,
        "n_scope_operons": scope_total,
    }


def build_modules(rows: Iterable[dict[str, Any]], *, genome: str,
                  scope: str = "core", min_operons: int = 2,
                  gene_annotations: dict[str, dict[str, str]] | None = None,
                  source_kind: str = "sigma_regulon",
                  n_operons_total: int | None = None,
                  min_enrich_scope: int = MIN_ENRICH_SCOPE
                  ) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Agrupa operones en módulos (sigma, término) y calcula enriquecimiento.

    Devuelve ``(modules, stats)``. Los módulos son diccionarios numéricos; el
    formateo a TSV ocurre en la escritura.
    """
    scope = scope.lower()
    if scope not in {"core", "all"}:
        raise ValueError("scope debe ser 'core' o 'all'")

    selected = 0
    n_with_terms = 0
    scope_sigma: Counter[str] = Counter()
    scope_term: Counter[tuple[str, str]] = Counter()
    confidence_counts: Counter[str] = Counter()
    status_counts: Counter[str] = Counter()
    accumulators: dict[tuple[str, str, str], dict[str, Any]] = {}

    for row in rows:
        sigma = _cell(row.get("sigma"))
        if not sigma or sigma.lower() in {"not_available", "na", "none"}:
            continue
        bucket = _confidence_bucket(row.get("confidence_label"))
        if scope == "core" and bucket not in {"strong", "medium"}:
            continue
        selected += 1
        confidence_counts[bucket] += 1
        status_counts[_status_bucket(row.get("sigma_status"))] += 1

        terms = extract_terms(
            row.get("target_functions", ""),
            row.get("target_genes", ""),
            gene_annotations,
        )
        if not terms:
            continue
        n_with_terms += 1
        scope_sigma[sigma] += 1

        genes = parse_genes(row.get("target_genes"))
        operon_id = (_cell(row.get("operon_id"))
                     or f"{genome}:__row{selected}")
        sigma_class = (_cell(row.get("sigma_class"))
                       or SIGMA_CLASS_FALLBACK.get(sigma, "unknown"))
        tf_overlap = _parse_tf_overlap(row.get("tf_overlap"))
        names = _tf_names(row.get("tf_names"))
        example = _example_text(row, genes)

        for term_type, term in terms:
            scope_term[(term_type, term)] += 1
            key = (sigma, term_type, term)
            acc = accumulators.get(key)
            if acc is None:
                acc = _new_accumulator()
                accumulators[key] = acc
            if operon_id in acc["operon_ids"]:
                continue
            acc["operon_ids"].add(operon_id)
            acc["genes"].update(genes)
            acc[bucket] += 1
            acc[_status_bucket(row.get("sigma_status"))] += 1
            if not acc["sigma_class"]:
                acc["sigma_class"] = sigma_class
            if len(acc["examples"]) < MAX_EXAMPLES:
                acc["examples"].append(example)
            if tf_overlap is None:
                acc["tf_missing_operons"] += 1
            else:
                acc["tf_sum"] += tf_overlap
                acc["tf_known_operons"] += 1
            if names and len(acc["tf_names"]) < 100:
                acc["tf_names"].update(names)

    scope_total = n_with_terms
    modules: list[dict[str, Any]] = []
    for (sigma, term_type, term), acc in accumulators.items():
        n_operons = len(acc["operon_ids"])
        if n_operons < max(1, int(min_operons)):
            continue
        counts = {key: int(acc[key]) for key in
                  ("strong", "medium", "low", "none")}
        enrichment = _enrichment(
            n_operons,
            scope_sigma.get(sigma, 0),
            scope_term.get((term_type, term), 0),
            scope_total,
            min_scope=min_enrich_scope,
        )
        tf_status = (
            "not_available" if acc["tf_known_operons"] == 0
            else ("partial" if acc["tf_missing_operons"] else "ok")
        )
        tf_overlap: Any = (
            acc["tf_sum"] if acc["tf_known_operons"] else "not_available"
        )
        tf_names = ""
        if tf_status != "not_available":
            sorted_names = sorted(acc["tf_names"])
            tf_names = ";".join(sorted_names[:MAX_TF_NAMES])
            if len(sorted_names) > MAX_TF_NAMES:
                tf_names += f";(+{len(sorted_names) - MAX_TF_NAMES})"
            tf_names = tf_names or "none"

        module = {
            "genome": genome,
            "module_id": f"{genome}:{sigma}:{term_type}:{_slug(term)}",
            "sigma": sigma,
            "sigma_class": acc["sigma_class"] or "unknown",
            "term_type": term_type,
            "term": term,
            "term_label": (
                f"EC {term}" if term_type == "ec"
                else (term if term_type != "kw" else term)
            ),
            "scope": scope,
            "n_operons": n_operons,
            "n_genes": len(acc["genes"]),
            "n_operons_strong": counts["strong"],
            "n_operons_medium": counts["medium"],
            "n_operons_low": counts["low"],
            "n_operons_none": counts["none"],
            "n_operons_assigned": int(acc["assigned"]),
            "n_operons_ambiguous": int(acc["ambiguous"]),
            "n_operons_unresolved": int(acc["unresolved"]),
            "n_operons_status_unknown": int(acc["status_unknown"]),
            "confidence_tier": confidence_tier(counts),
            "mean_confidence": _mean_confidence(counts),
            "genomes_support": 1,
            "genomes_list": genome,
            "examples": "; ".join(acc["examples"]),
            "tf_status": tf_status,
            "tf_overlap": tf_overlap,
            "tf_names": tf_names,
            "enrichment_status": enrichment["status"],
            "enrich_pvalue": enrichment["pvalue"],
            "enrich_qvalue": None,
            "enrich_odds_ratio": enrichment["odds_ratio"],
            "enrich_direction": (
                "not_available" if enrichment["status"] != "ok"
                else "not_significant"
            ),
            "n_scope_operons": enrichment["n_scope_operons"],
            "n_scope_sigma": enrichment["n_scope_sigma"],
            "n_scope_term": enrichment["n_scope_term"],
            "frac_within_sigma": (
                n_operons / enrichment["n_scope_sigma"]
                if enrichment["n_scope_sigma"] else None
            ),
            "frac_background": (
                enrichment["n_scope_term"] / scope_total
                if scope_total else None
            ),
            "tf_known_operons": acc["tf_known_operons"],
            "tf_missing_operons": acc["tf_missing_operons"],
            "provenance": json.dumps({
                "version": VERSION,
                "genome": genome,
                "scope": scope,
                "source": source_kind,
                "min_operons": int(min_operons),
                "term_lexicon": "sigma_modules.kw.v1",
                "background": "scope_operons_with_terms",
                "enrichment": "fisher_greater+bh_fdr",
            }, ensure_ascii=False, sort_keys=True),
        }
        module["evidence"] = (
            f"sigma={sigma}; term={term_type}:{term}; source={source_kind}; "
            f"scope={scope}; background={scope_total} operones con términos; "
            f"test=fisher_greater; fdr=bh"
        )
        modules.append(module)

    tested = [module for module in modules
              if module["enrichment_status"] == "ok"]
    qvalues = bh_fdr([float(module["enrich_pvalue"]) for module in tested])
    for module, qvalue in zip(tested, qvalues):
        module["enrich_qvalue"] = qvalue
        odds = module["enrich_odds_ratio"]
        pvalue = float(module["enrich_pvalue"])
        if qvalue <= 0.05 and (odds is None or odds > 1.0):
            module["enrich_direction"] = "enriched_fdr"
        elif pvalue <= 0.05 and (odds is None or odds > 1.0):
            module["enrich_direction"] = "enriched_nominal"
        else:
            module["enrich_direction"] = "not_significant"

    modules.sort(key=_module_sort_key)
    stats = {
        "n_operons_total": (
            int(n_operons_total) if n_operons_total is not None else selected
        ),
        "n_operons_selected": selected,
        "n_operons_with_terms": n_with_terms,
        "n_modules_raw": len(accumulators),
        "n_modules": len(modules),
        "n_modules_tested": len(tested),
        "n_enriched_fdr": sum(
            1 for module in modules
            if module["enrich_direction"] == "enriched_fdr"
        ),
        "n_enriched_nominal": sum(
            1 for module in modules
            if module["enrich_direction"] == "enriched_nominal"
        ),
        "sigma_counts": dict(scope_sigma),
        "confidence_counts": dict(confidence_counts),
        "status_counts": dict(status_counts),
        "term_counts": dict(scope_term),
    }
    return modules, stats


def _module_sort_key(module: dict[str, Any]) -> tuple[Any, ...]:
    """Ordena por FDR, soporte entre genomas, tier y tamaño."""
    tier_rank = {"alta": 0, "media": 1, "baja": 2}
    qvalue = module.get("enrich_qvalue")
    qvalue = float(qvalue) if qvalue is not None else 1.0
    return (
        qvalue,
        -int(module.get("genomes_support", 0)),
        tier_rank.get(module.get("confidence_tier", "baja"), 3),
        -int(module.get("n_operons", 0)),
        module.get("sigma", ""),
        TERM_TYPE_ORDER.get(module.get("term_type", ""), 9),
        module.get("term", ""),
    )


# --------------------------------------------------------------------------
# Formato de filas
# --------------------------------------------------------------------------
def _format_value(column: str, value: Any) -> str:
    if column in {"enrich_pvalue", "enrich_qvalue"}:
        return _fmt_float(value)
    if column == "mean_confidence":
        return _fmt_float(value, digits=3)
    if column.startswith("frac_"):
        return _fmt_float(value, digits=4)
    if value is None:
        return "not_available"
    return _cell(value)


def _tsv_rows(modules: Iterable[dict[str, Any]]) -> Iterator[dict[str, str]]:
    for module in modules:
        yield {column: _format_value(column, module.get(column))
               for column in OUTPUT_COLS}


def _module_brief(module: dict[str, Any]) -> dict[str, Any]:
    return {
        "module_id": module.get("module_id"),
        "sigma": module.get("sigma"),
        "term_type": module.get("term_type"),
        "term": module.get("term"),
        "n_operons": module.get("n_operons"),
        "n_genes": module.get("n_genes"),
        "confidence_tier": module.get("confidence_tier"),
        "enrich_pvalue": module.get("enrich_pvalue"),
        "enrich_qvalue": module.get("enrich_qvalue"),
        "enrich_direction": module.get("enrich_direction"),
    }


# --------------------------------------------------------------------------
# Resumen y reporte
# --------------------------------------------------------------------------
LIMITATIONS = [
    "Los módulos son agrupaciones por término funcional, no funciones confirmadas.",
    "La palabra clave es una heurística de vocabulario controlado sobre el producto; no es una anotación GO.",
    "No se asigna KEGG ni ruta metabólica: no hay mapa de rutas en esta capa.",
    "Los términos EC/RHEA/producto se heredan tal cual de la entrada; esta capa no re-anota ni corrige un EC erróneo.",
    "La confianza refleja la asignación sigma de entrada, no validación experimental.",
    "El enriquecimiento usa Fisher unilateral contra el resto de operones del mismo scope; términos de un mismo operón no son independientes.",
    "Los conteos de genes no son genes únicos entre genomas en la tabla global.",
    "Si un operón no tiene términos informativos, no entra en módulos y se reporta `not_available`.",
]


def build_summary(genome: str, modules: list[dict[str, Any]],
                  stats: dict[str, Any], *, scope: str, min_operons: int,
                  source_kind: str, inputs: dict[str, str],
                  tsv_sha256: str, extra: dict[str, Any] | None = None
                  ) -> dict[str, Any]:
    tier_counts = Counter(module["confidence_tier"] for module in modules)
    sigma_counts = Counter(module["sigma"] for module in modules)
    term_type_counts = Counter(module["term_type"] for module in modules)
    summary: dict[str, Any] = {
        "version": VERSION,
        "genome": genome,
        "source_kind": source_kind,
        "scope": scope,
        "min_operons": int(min_operons),
        "n_operons_total": int(stats.get("n_operons_total", 0)),
        "n_operons_selected": int(stats.get("n_operons_selected", 0)),
        "n_operons_with_terms": int(stats.get("n_operons_with_terms", 0)),
        "n_modules_raw": int(stats.get("n_modules_raw", 0)),
        "n_modules": len(modules),
        "n_modules_tested": int(stats.get("n_modules_tested", 0)),
        "n_enriched_fdr": int(stats.get("n_enriched_fdr", 0)),
        "n_enriched_nominal": int(stats.get("n_enriched_nominal", 0)),
        "n_modules_by_term_type": dict(sorted(term_type_counts.items())),
        "n_modules_by_sigma": dict(sorted(sigma_counts.items())),
        "n_modules_by_tier": dict(sorted(tier_counts.items())),
        "sigma_counts_selected": dict(sorted(
            stats.get("sigma_counts", {}).items())),
        "confidence_counts_selected": dict(sorted(
            stats.get("confidence_counts", {}).items())),
        "sigma_status_counts_selected": dict(sorted(
            stats.get("status_counts", {}).items())),
        "top_modules": [_module_brief(module) for module in modules[:10]],
        "limitations": list(LIMITATIONS),
        "inputs": inputs,
        "outputs": {"sigma_modules_tsv_sha256": tsv_sha256},
    }
    if extra:
        summary.update(extra)
    return summary


def _md(text: Any) -> str:
    return _cell(text).replace("|", "\\|")


def _fmt_cell(value: Any) -> str:
    if value is None:
        return "not_available"
    if isinstance(value, float):
        return _fmt_float(value)
    return _md(value)


def _module_table(modules: list[dict[str, Any]], limit: int = 15) -> list[str]:
    lines = [
        "| sigma | tipo | término | operones | genes | tier | p | q | dirección |",
        "|---|---|---|---:|---:|---|---:|---:|---|",
    ]
    for module in modules[:limit]:
        lines.append(
            "| {sigma} | {term_type} | {term} | {n_operons} | {n_genes} | "
            "{confidence_tier} | {p} | {q} | {direction} |".format(
                sigma=_md(module.get("sigma")),
                term_type=_md(module.get("term_type")),
                term=_md(module.get("term")),
                n_operons=module.get("n_operons", 0),
                n_genes=module.get("n_genes", 0),
                confidence_tier=_md(module.get("confidence_tier")),
                p=_fmt_cell(module.get("enrich_pvalue")),
                q=_fmt_cell(module.get("enrich_qvalue")),
                direction=_md(module.get("enrich_direction")),
            )
        )
    return lines


def render_report(genome: str, summary: dict[str, Any],
                  modules: list[dict[str, Any]], *, global_scope: bool = False
                  ) -> str:
    title = ("Módulos funcionales sigma — tabla global"
             if global_scope else f"Módulos funcionales sigma — `{genome}`")
    lines = [
        f"# {title}",
        "",
        f"> **Estado:** v{VERSION} · capa derivada · CPU · sin red · sin GPU.",
        ">",
        "> **Qué hace:** agrupa operones por factor sigma y término funcional",
        "> normalizado (producto, EC, RHEA o palabra clave) y calcula soporte,",
        "> confianza y enriquecimiento contra el resto de operones del mismo scope.",
        ">",
        "> **Qué no hace:** no confirma función, no asigna KEGG/rutas y no",
        "> valida experimentalmente la asignación sigma.",
        "",
        "## 1. Entrada y alcance",
        "",
        "| campo | valor |",
        "|---|---|",
        f"| fuente | `{_md(summary.get('source_kind'))}` |",
        f"| scope | `{_md(summary.get('scope'))}` |",
        f"| operones totales | {summary.get('n_operons_total', 0)} |",
        f"| operones seleccionados | {summary.get('n_operons_selected', 0)} |",
        f"| operones con términos | {summary.get('n_operons_with_terms', 0)} |",
        f"| módulos crudos | {summary.get('n_modules_raw', 0)} |",
        f"| módulos emitidos | {summary.get('n_modules', 0)} |",
        f"| módulos testeados | {summary.get('n_modules_tested', 0)} |",
        f"| enriquecidos FDR<=0.05 | {summary.get('n_enriched_fdr', 0)} |",
        f"| enriquecidos nominal p<=0.05 | {summary.get('n_enriched_nominal', 0)} |",
        f"| min_operons | {summary.get('min_operons', 0)} |",
        "",
    ]
    if summary.get("n_genomes") is not None:
        # Insertar antes del cierre de la tabla para no partirla en dos.
        lines[-1:-1] = [
            f"| genomas | {summary.get('n_genomes', 0)} |",
            f"| genomas con módulos | {summary.get('n_genomes_with_modules', 0)} |",
        ]

    mapping = summary.get("gold_mapping")
    if mapping:
        lines += [
            "### 1.1 Entrada gold (auxiliar)",
            "",
            "Esta corrida **no** usa la red de predicción sigma -> operón:",
            "deriva una red auxiliar desde TSS curados y operones DBTBS/BSGatlas.",
            "El mapeo TSS -> operón es posicional y heurístico.",
            "",
            "| campo | valor |",
            "|---|---|",
            f"| TSS gold | {mapping.get('n_gold_tss', 0)} |",
            f"| TSS mapeados aguas arriba | {mapping.get('n_tss_mapped', 0)} |",
            f"| TSS internos (no mapeados) | {mapping.get('n_tss_internal', 0)} |",
            f"| TSS sin operón | {mapping.get('n_tss_no_operon', 0)} |",
            f"| ventana | {mapping.get('window', 0)} pb |",
            f"| operones con sigma | {mapping.get('n_operons_with_sigma', 0)} |",
            f"| operones totales | {mapping.get('n_operons_total', 0)} |",
            "",
            "Limitación: un TSS interno no se asigna al operón contenedor;",
            "se cuenta como no mapeado para no atribuirle todo el operón.",
            "",
        ]

    lines += [
        "## 2. Método",
        "",
        "1. Se leen filas sigma -> operón y se seleccionan por `scope`:",
        "   `core` = solo `sospecha_fuerte`/`sospecha_media`; `all` = todo operón",
        "   con sigma no vacío.",
        "2. De `target_functions` se extraen EC (`[EC x.y.z.w]`), RHEA",
        "   (`RHEA:n`) y producto normalizado; el producto aporta como máximo",
        "   una palabra clave del vocabulario controlado.",
        "3. Un módulo es `(sigma, tipo, término)`. Se deduplican operones y se",
        "   cuentan genes, tiers de confianza y estados sigma.",
        "4. Enriquecimiento: Fisher unilateral de la tabla",
        "   `[[a, b], [c, d]]` contra los operones del mismo scope que tienen",
        "   algún término; `a` = operones del módulo, `b` = mismos sigma sin el",
        "   término, `c` = con el término y otro sigma, `d` = resto. Se aplica",
        "   Benjamini-Hochberg sobre todos los módulos testeados.",
        "5. Si no hay términos o el scope tiene menos de",
        f"   {MIN_ENRICH_SCOPE} operones con términos, el enriquecimiento queda",
        "   `not_available`.",
        "",
        "## 3. Módulos",
        "",
    ]
    if modules:
        lines += _module_table(modules, limit=15)
    else:
        lines.append("`not_available`: no se formaron módulos con los umbrales "
                     "actuales.")
    lines += [""]

    enriched = [module for module in modules
                if module.get("enrich_direction") == "enriched_fdr"]
    nominal = [module for module in modules
               if module.get("enrich_direction") == "enriched_nominal"]
    lines += ["## 4. Enriquecimiento", ""]
    if enriched:
        lines.append(f"{len(enriched)} módulo(s) sobreviven BH FDR<=0.05:")
        lines.append("")
        lines += _module_table(enriched, limit=15)
    elif nominal:
        lines.append("Ningún módulo sobrevive BH FDR<=0.05. Los p nominales "
                     "más bajos son:")
        lines.append("")
        lines += _module_table(
            sorted(nominal, key=lambda module: float(module["enrich_pvalue"])),
            limit=10,
        )
    else:
        lines.append("Sin módulos con enriquecimiento nominal p<=0.05.")
    lines += [""]

    lines += ["## 5. Ejemplos de módulos", ""]
    for module in modules[:5]:
        lines.append(
            f"- `{_md(module.get('module_id'))}`: "
            f"{module.get('n_operons', 0)} operones, "
            f"{module.get('n_genes', 0)} genes; "
            f"ejemplos: {_md(module.get('examples')) or 'not_available'}"
        )
    if not modules:
        lines.append("- `not_available`")
    lines += [""]

    lines += ["## 6. Límites", ""]
    for limitation in summary.get("limitations", LIMITATIONS):
        lines.append(f"- {limitation}")
    lines += [""]

    lines += [
        "## 7. Siguiente etapa",
        "",
        "Estos módulos son la unidad de entrada para priorizar hipótesis",
        "sigma -> función en las siguientes capas (comparación entre genomas,",
        "asociación a rutas con mapa explícito y validación contra gold).",
        "No deben presentarse como funciones confirmadas.",
        "",
    ]
    return "\n".join(lines)


# --------------------------------------------------------------------------
# Procesamiento por genoma
# --------------------------------------------------------------------------
def _keep_row_factory(scope: str, header: list[str]) -> Callable[[list[str]], bool]:
    index = {name: position for position, name in enumerate(header)}
    confidence_pos = index.get("confidence_label")
    sigma_pos = index.get("sigma")

    def _keep(values: list[str]) -> bool:
        if sigma_pos is None or sigma_pos >= len(values):
            return False
        if not _cell(values[sigma_pos]):
            return False
        if scope == "core" and confidence_pos is not None:
            if confidence_pos >= len(values):
                return False
            return _confidence_bucket(values[confidence_pos]) in {
                "strong", "medium"
            }
        return True

    return _keep


def _row_dict(header: list[str], values: list[str]) -> dict[str, str]:
    if len(values) < len(header):
        values = values + [""] * (len(header) - len(values))
    return {name: values[position] for position, name in enumerate(header)}


def iter_genome_chunks(path: Path, *, scope: str = "core", limit: int = 0
                       ) -> Iterator[tuple[str, list[dict[str, str]], int]]:
    """Itera (genoma, filas seleccionadas, n_filas_totales) por streaming.

    El archivo global está ordenado por genoma. Se valida que cada genoma
    aparezca en un solo bloque contiguo.
    """
    if not path.exists():
        return
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        try:
            header = next(reader)
        except StopIteration:
            return
        genome_position = header.index("genome")
        keep = _keep_row_factory(scope, header)
        seen: set[str] = set()
        emitted = 0
        current: str | None = None
        chunk: list[dict[str, str]] = []
        total = 0

        for values in reader:
            if genome_position >= len(values):
                continue
            genome = _cell(values[genome_position])
            if genome != current:
                if current is not None:
                    seen.add(current)
                    yield current, chunk, total
                    emitted += 1
                    if limit and emitted >= limit:
                        return
                if genome in seen:
                    raise ValueError(
                        f"el genoma {genome!r} reaparece fuera de su bloque; "
                        "el TSV debe estar ordenado por genoma"
                    )
                current = genome
                chunk = []
                total = 0
            total += 1
            if keep(values):
                chunk.append(_row_dict(header, values))
        if current is not None:
            yield current, chunk, total


def read_regulon_rows(path: Path) -> list[dict[str, str]]:
    return _read_tsv(path)


def _inputs_for_genome(data_root: Path, genome: str,
                       source_kind: str) -> dict[str, str]:
    inputs: dict[str, str] = {}
    if source_kind == "sigma_regulon":
        path = Path(data_root) / "sigma" / "regulon" / genome / "sigma_regulon.tsv"
        inputs["sigma_regulon.tsv"] = _sha256(path) if path.exists() else \
            "not_available"
        genes_path = Path(data_root) / "regulation" / genome / "genes.tsv"
        inputs["genes.tsv"] = (
            _sha256(genes_path) if genes_path.exists() else "not_available"
        )
    else:
        candidates = {
            "gold_tss.tsv": Path(data_root) / "sigma" / "gold" / genome /
                            "tss_sigma.tsv",
            "gt_operons.tsv": Path(data_root) / "dbtbs" / "gt_operons.tsv",
            "genes.tsv": Path(data_root) / "regulation" / genome / "genes.tsv",
            "annotations.gff.gz": Path(data_root) / "annotations" /
                                  f"{genome}.gff.gz",
        }
        for name, path in candidates.items():
            inputs[name] = _sha256(path) if path.exists() else "not_available"
    return inputs


def process_genome(data_root: Path, out_root: Path, genome: str, rows: list[dict[str, str]],
                   *, scope: str, min_operons: int, source_kind: str,
                   n_operons_total: int | None = None,
                   gene_annotations: dict[str, dict[str, str]] | None = None,
                   extra_summary: dict[str, Any] | None = None,
                   gold_rows: list[dict[str, Any]] | None = None
                   ) -> tuple[dict[str, Any], list[dict[str, Any]],
                              dict[str, Any]]:
    modules, stats = build_modules(
        rows,
        genome=genome,
        scope=scope,
        min_operons=min_operons,
        gene_annotations=gene_annotations,
        source_kind=source_kind,
        n_operons_total=n_operons_total,
    )
    out_dir = Path(out_root) / genome
    tsv_path = out_dir / "sigma_modules.tsv"
    _write_tsv(tsv_path, _tsv_rows(modules), OUTPUT_COLS)

    if gold_rows is not None:
        _write_tsv(out_dir / "gold_regulon_input.tsv", gold_rows,
                   GOLD_AUDIT_COLS)

    inputs = _inputs_for_genome(data_root, genome, source_kind)
    summary = build_summary(
        genome, modules, stats,
        scope=scope,
        min_operons=min_operons,
        source_kind=source_kind,
        inputs=inputs,
        tsv_sha256=_sha256(tsv_path),
        extra=extra_summary,
    )
    _write_json(out_dir / "sigma_modules_summary.json", summary)
    _atomic_write_text(
        out_dir / "sigma_modules_report.md",
        lambda fh: fh.write(render_report(genome, summary, modules)),
    )
    return summary, modules, stats


# --------------------------------------------------------------------------
# Modo gold: TSS curados -> operones (auxiliar, sin tocar la red de predicción)
# --------------------------------------------------------------------------
def _parse_gff_attributes(text: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for part in re.findall(r'(?:[^;"]|"[^"]*")+', text):
        if "=" not in part:
            continue
        key, value = part.split("=", 1)
        attrs[key.strip()] = value.strip().strip('"')
    return attrs


def load_gff_annotations(data_root: Path, genome: str
                         ) -> dict[str, dict[str, str]]:
    """Nombre de gen -> {product, ec} desde data/annotations/<genoma>.gff[.gz]."""
    base = Path(data_root) / "annotations"
    path = base / f"{genome}.gff.gz"
    if not path.exists():
        path = base / f"{genome}.gff"
    index: dict[str, dict[str, str]] = {}
    if not path.exists():
        return index
    for line in _read_gzip_lines(path):
        if not line or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9 or fields[2] not in {"CDS", "gene"}:
            continue
        attrs = _parse_gff_attributes(fields[8])
        name = (attrs.get("Name") or attrs.get("gene")
                or attrs.get("locus_tag") or "").strip()
        if not name:
            continue
        product = (attrs.get("comment") or attrs.get("product")
                   or attrs.get("Note") or "").strip()
        ec = (attrs.get("ec") or attrs.get("EC_number") or "").strip()
        current = index.setdefault(name, {"product": "", "ec": ""})
        if product and len(product) > len(current["product"]):
            current["product"] = product
        if ec and not current["ec"]:
            current["ec"] = ec
    return index


def load_operons_for_gold(data_root: Path, genome: str
                          ) -> tuple[list[dict[str, Any]], str]:
    """Operones de la tabla estándar o, si no existe, de DBTBS/BSGatlas."""
    standard = Path(data_root) / "regulation" / genome / "operons.tsv"
    dbtbs = Path(data_root) / "dbtbs" / "gt_operons.tsv"
    if not standard.exists() and dbtbs.exists():
        operons: list[dict[str, Any]] = []
        for row in _read_tsv(dbtbs):
            try:
                start = int(float(row.get("start", "")))
                end = int(float(row.get("end", "")))
            except (TypeError, ValueError):
                continue
            names = [_cell(name) for name in
                     _cell(row.get("gene_names")).split(",") if _cell(name)]
            genes = [_cell(gene) for gene in
                     _cell(row.get("genes")).split(",") if _cell(gene)]
            operons.append({
                "operon_id": _cell(row.get("operon_id")),
                "operon_label": _cell(row.get("operon_name"))
                                or _cell(row.get("operon_id")),
                "contig": "",
                "start": start,
                "end": end,
                "strand": _cell(row.get("strand")),
                "gene_names": names,
                "genes": genes,
            })
        return operons, "data/dbtbs/gt_operons.tsv"

    path = Path(data_root) / "regulation" / genome / "operons.tsv"
    operons = []
    for row in _read_tsv(path):
        try:
            start = int(float(row.get("start", "")))
            end = int(float(row.get("end", "")))
        except (TypeError, ValueError):
            continue
        names = [_cell(name) for name in
                 _cell(row.get("gene_names")).split(",") if _cell(name)]
        operons.append({
            "operon_id": _cell(row.get("operon_id")),
            "operon_label": _cell(row.get("label")) or _cell(row.get("operon_id")),
            "contig": _cell(row.get("contig")),
            "start": start,
            "end": end,
            "strand": _cell(row.get("strand")),
            "gene_names": names,
            "genes": [],
        })
    return operons, str(path)


def _gold_function_entries(operon: dict[str, Any],
                           annotations: dict[str, dict[str, str]],
                           fallback: dict[str, dict[str, str]]
                           ) -> tuple[str, int, int]:
    entries: list[str] = []
    with_product = 0
    with_ec = 0
    for gene in operon["gene_names"]:
        meta = annotations.get(gene) or fallback.get(gene) or {}
        # El producto va dentro de un campo separado por "; ": se neutraliza
        # el punto y coma para no romper target_functions.
        product = _cell(meta.get("product")).replace(";", ",")
        ecs = sorted(_ec_from_field(meta.get("ec", "")))
        if product and normalize_text(product) != normalize_text(gene):
            entry = f"{gene}:{product}"
            with_product += 1
        else:
            entry = gene
        if ecs:
            entry += "".join(f" [EC {ec}]" for ec in ecs)
            with_ec += 1
        entries.append(entry)
    if not entries:
        return "not_available", with_product, with_ec
    return "; ".join(entries), with_product, with_ec


def map_gold_tss_to_operons(gold_rows: list[dict[str, str]],
                            operons: list[dict[str, Any]],
                            *, window: int = 500
                            ) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Mapea TSS curados a operones por posición (auxiliar y documentado).

    Un TSS dentro de un operón se considera interno y NO se asigna. Un TSS
    aguas arriba se asigna al operón más cercano de la misma cadena dentro de
    ``window``. Si hay varios TSS para un operón se conserva el más cercano.
    """
    by_strand: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for operon in operons:
        if operon["strand"] in {"+", "-"}:
            by_strand[operon["strand"]].append(operon)

    per_operon: dict[str, list[dict[str, Any]]] = defaultdict(list)
    stats: dict[str, Any] = {
        "n_gold_tss": len(gold_rows),
        "n_tss_mapped": 0,
        "n_tss_internal": 0,
        "n_tss_no_operon": 0,
        "n_multi_tss_operons": 0,
        "n_operons_total": len(operons),
        "window": int(window),
    }

    for gold in gold_rows:
        try:
            position = int(float(_cell(gold.get("pos"))))
        except (TypeError, ValueError):
            stats["n_tss_no_operon"] += 1
            continue
        strand = _cell(gold.get("strand"))
        contig = _cell(gold.get("contig"))
        same_strand = by_strand.get(strand, [])

        # Interno: no atribuir todo el operón a un TSS interno. Un TSS en el
        # borde 5' del operón (start en +, end en -) sí es aguas arriba.
        internal = []
        for operon in same_strand:
            if contig and operon["contig"] and operon["contig"] != contig:
                continue
            if strand == "+":
                inside = operon["start"] < position <= operon["end"]
            else:
                inside = operon["start"] <= position < operon["end"]
            if inside:
                internal.append(operon)
        if internal:
            stats["n_tss_internal"] += 1
            continue

        candidates: list[tuple[int, str, dict[str, Any]]] = []
        for operon in same_strand:
            if contig and operon["contig"] and operon["contig"] != contig:
                continue
            distance = (operon["start"] - position if strand == "+"
                        else position - operon["end"])
            if 0 <= distance <= int(window):
                candidates.append((distance, operon["operon_id"], operon))
        if not candidates:
            stats["n_tss_no_operon"] += 1
            continue
        candidates.sort(key=lambda item: (item[0], item[1]))
        distance, operon_id, operon = candidates[0]
        stats["n_tss_mapped"] += 1
        per_operon[operon_id].append({
            "distance": distance,
            "gold": gold,
            "operon": operon,
            "n_candidates": len(candidates),
        })

    rows: list[dict[str, str]] = []
    for operon_id, matches in per_operon.items():
        matches.sort(key=lambda item: item["distance"])
        chosen = matches[0]
        gold = chosen["gold"]
        operon = chosen["operon"]
        if len(matches) > 1:
            stats["n_multi_tss_operons"] += 1
        sigma = _cell(gold.get("sigma"))
        if not sigma:
            continue
        row = {
            "genome": _cell(gold.get("genome_id")) or "subtilis",
            "operon_id": operon_id,
            "operon_label": operon["operon_label"],
            "sigma": sigma,
            "sigma_class": SIGMA_CLASS_FALLBACK.get(sigma, "unknown"),
            "confidence_label": "gold_curated",
            "sigma_status": "assigned",
            "target_genes": ",".join(operon["gene_names"]),
            "target_functions": "not_available",
            "tf_overlap": "not_available",
            "tf_names": "not_available",
            "pathway_context": "not_available",
            "evidence": (
                f"gold_tss={_cell(gold.get('contig'))}:{_cell(gold.get('pos'))}"
                f"{_cell(gold.get('strand'))}; operon={operon_id}; "
                f"dist_to_start={chosen['distance']}; "
                f"source={_cell(gold.get('source'))}; "
                f"pmid={_cell(gold.get('pmid'))}; mapping=upstream"
            ),
            "detected_by": "gold_tss_mapped",
            "provenance": json.dumps({
                "version": VERSION,
                "genome": _cell(gold.get("genome_id")) or "subtilis",
                "mapping": "gold_tss_to_operon_by_position",
                "window": int(window),
                "distance": chosen["distance"],
                "source": _cell(gold.get("source")),
                "confidence": _cell(gold.get("confidence")),
            }, ensure_ascii=False, sort_keys=True),
            "mapping_kind": "upstream",
            "tss_pos": _cell(gold.get("pos")),
            "tss_strand": _cell(gold.get("strand")),
            "dist_to_start": str(chosen["distance"]),
            "n_tss_candidates": str(len(matches)),
            "source": _cell(gold.get("source")),
            "pmid": _cell(gold.get("pmid")),
        }
        rows.append(row)

    rows.sort(key=lambda row: row["operon_id"])
    stats["n_operons_with_sigma"] = len(rows)
    stats["n_tss_selected"] = len(rows)
    return rows, stats


def build_gold_rows(data_root: Path, genome: str, *, window: int = 500
                    ) -> tuple[list[dict[str, str]], dict[str, Any]]:
    gold_path = (Path(data_root) / "sigma" / "gold" / genome /
                 "tss_sigma.tsv")
    if not gold_path.exists():
        raise FileNotFoundError(
            f"no existe el gold {gold_path}; no hay TSS curados para {genome}"
        )
    gold_rows = _read_tsv(gold_path)
    operons, operon_source = load_operons_for_gold(data_root, genome)
    if not operons:
        raise FileNotFoundError(
            f"no hay operones para {genome} en {operon_source}"
        )
    annotations = load_gff_annotations(data_root, genome)
    fallback = load_gene_annotations(data_root, genome)

    mapped, mapping_stats = map_gold_tss_to_operons(
        gold_rows, operons, window=window
    )

    n_with_product = 0
    n_with_ec = 0
    for row in mapped:
        operon_id = row["operon_id"]
        operon = next((item for item in operons
                       if item["operon_id"] == operon_id), None)
        if operon is None:
            continue
        target_functions, with_product, with_ec = _gold_function_entries(
            operon, annotations, fallback
        )
        row["target_functions"] = target_functions
        n_with_product += with_product
        n_with_ec += with_ec

    mapping_stats.update({
        "operon_source": operon_source,
        "n_genes_with_product": n_with_product,
        "n_genes_with_ec": n_with_ec,
        "annotation_source": (
            f"data/annotations/{genome}.gff.gz"
            if (Path(data_root) / "annotations" / f"{genome}.gff.gz").exists()
            else f"data/regulation/{genome}/genes.tsv"
        ),
    })
    return mapped, mapping_stats


# --------------------------------------------------------------------------
# Tabla global
# --------------------------------------------------------------------------
def _new_global() -> dict[str, Any]:
    return {
        "n_genomes": 0,
        "n_genomes_with_modules": 0,
        "n_operons_total": 0,
        "n_operons_selected": 0,
        "n_operons_with_terms": 0,
        "n_modules_raw": 0,
        "modules": {},
        "sigma_totals": Counter(),
        "term_totals": Counter(),
    }


def accumulate_global(global_acc: dict[str, Any],
                      modules: list[dict[str, Any]],
                      stats: dict[str, Any]) -> None:
    global_acc["n_genomes"] += 1
    if modules:
        global_acc["n_genomes_with_modules"] += 1
    global_acc["n_operons_total"] += int(stats.get("n_operons_total", 0))
    global_acc["n_operons_selected"] += int(stats.get("n_operons_selected", 0))
    global_acc["n_operons_with_terms"] += int(
        stats.get("n_operons_with_terms", 0))
    global_acc["n_modules_raw"] += int(stats.get("n_modules_raw", 0))
    global_acc["sigma_totals"].update(stats.get("sigma_counts", {}))
    global_acc["term_totals"].update(stats.get("term_counts", {}))

    for module in modules:
        key = (module["sigma"], module["term_type"], module["term"])
        acc = global_acc["modules"].get(key)
        if acc is None:
            acc = {
                "n_operons": 0, "n_genes": 0,
                "strong": 0, "medium": 0, "low": 0, "none": 0,
                "assigned": 0, "ambiguous": 0, "unresolved": 0,
                "status_unknown": 0, "sigma_class": "",
                "examples": [], "genomes_support": 0, "genomes": [],
                "tf_sum": 0, "tf_known_operons": 0,
                "tf_missing_operons": 0, "tf_names": set(),
            }
            global_acc["modules"][key] = acc
        acc["n_operons"] += int(module["n_operons"])
        acc["n_genes"] += int(module["n_genes"])
        for bucket in ("strong", "medium", "low", "none"):
            acc[bucket] += int(module[f"n_operons_{bucket}"])
        for status in ("assigned", "ambiguous", "unresolved", "status_unknown"):
            acc[status] += int(module[f"n_operons_{status}"])
        if not acc["sigma_class"]:
            acc["sigma_class"] = module["sigma_class"]
        for example in str(module["examples"]).split("; "):
            if example and len(acc["examples"]) < MAX_EXAMPLES:
                acc["examples"].append(f"{module['genome']}:{example}")
        known_tf = int(module.get("tf_known_operons", 0))
        if known_tf and isinstance(module["tf_overlap"], int):
            acc["tf_sum"] += int(module["tf_overlap"])
        acc["tf_known_operons"] += known_tf
        acc["tf_missing_operons"] += int(module.get("tf_missing_operons", 0))
        if module["tf_names"] and module["tf_names"] != "none":
            for name in str(module["tf_names"]).split(";"):
                name = name.strip()
                if name and not name.startswith("(+"):
                    acc["tf_names"].add(name)
        acc["genomes_support"] += 1
        if len(acc["genomes"]) < MAX_GENOMES_LIST:
            acc["genomes"].append(module["genome"])


def finalize_global(global_acc: dict[str, Any], *, scope: str,
                    min_operons: int) -> tuple[list[dict[str, Any]],
                                               dict[str, Any]]:
    scope_total = int(global_acc["n_operons_with_terms"])
    sigma_totals = global_acc["sigma_totals"]
    term_totals = global_acc["term_totals"]
    modules: list[dict[str, Any]] = []
    for (sigma, term_type, term), acc in global_acc["modules"].items():
        n_operons = int(acc["n_operons"])
        if n_operons < max(1, int(min_operons)):
            continue
        counts = {key: int(acc[key]) for key in
                  ("strong", "medium", "low", "none")}
        enrichment = _enrichment(
            n_operons,
            sigma_totals.get(sigma, 0),
            term_totals.get((term_type, term), 0),
            scope_total,
        )
        tf_status = (
            "not_available" if acc["tf_known_operons"] == 0
            else ("partial" if acc["tf_missing_operons"] else "ok")
        )
        tf_overlap: Any = (
            acc["tf_sum"] if acc["tf_known_operons"] else "not_available"
        )
        tf_names = ""
        if tf_status != "not_available":
            sorted_names = sorted(acc["tf_names"])
            tf_names = ";".join(sorted_names[:MAX_TF_NAMES])
            if len(sorted_names) > MAX_TF_NAMES:
                tf_names += f";(+{len(sorted_names) - MAX_TF_NAMES})"
            tf_names = tf_names or "none"
        genomes_support = int(acc["genomes_support"])
        genomes_list = ",".join(acc["genomes"])
        if genomes_support > len(acc["genomes"]):
            genomes_list += f";(+{genomes_support - len(acc['genomes'])})"

        module = {
            "genome": "ALL",
            "module_id": f"ALL:{sigma}:{term_type}:{_slug(term)}",
            "sigma": sigma,
            "sigma_class": acc["sigma_class"] or "unknown",
            "term_type": term_type,
            "term": term,
            "term_label": f"EC {term}" if term_type == "ec" else term,
            "scope": scope,
            "n_operons": n_operons,
            "n_genes": int(acc["n_genes"]),
            "n_operons_strong": counts["strong"],
            "n_operons_medium": counts["medium"],
            "n_operons_low": counts["low"],
            "n_operons_none": counts["none"],
            "n_operons_assigned": int(acc["assigned"]),
            "n_operons_ambiguous": int(acc["ambiguous"]),
            "n_operons_unresolved": int(acc["unresolved"]),
            "n_operons_status_unknown": int(acc["status_unknown"]),
            "confidence_tier": confidence_tier(counts),
            "mean_confidence": _mean_confidence(counts),
            "genomes_support": genomes_support,
            "genomes_list": genomes_list,
            "examples": "; ".join(acc["examples"]),
            "tf_status": tf_status,
            "tf_overlap": tf_overlap,
            "tf_names": tf_names,
            "enrichment_status": enrichment["status"],
            "enrich_pvalue": enrichment["pvalue"],
            "enrich_qvalue": None,
            "enrich_odds_ratio": enrichment["odds_ratio"],
            "enrich_direction": (
                "not_available" if enrichment["status"] != "ok"
                else "not_significant"
            ),
            "n_scope_operons": enrichment["n_scope_operons"],
            "n_scope_sigma": enrichment["n_scope_sigma"],
            "n_scope_term": enrichment["n_scope_term"],
            "frac_within_sigma": (
                n_operons / enrichment["n_scope_sigma"]
                if enrichment["n_scope_sigma"] else None
            ),
            "frac_background": (
                enrichment["n_scope_term"] / scope_total
                if scope_total else None
            ),
            "tf_known_operons": acc["tf_known_operons"],
            "tf_missing_operons": acc["tf_missing_operons"],
            "provenance": json.dumps({
                "version": VERSION,
                "scope": scope,
                "source": "pooled_sigma_regulon",
                "min_operons": int(min_operons),
                "term_lexicon": "sigma_modules.kw.v1",
                "background": "pooled_scope_operons_with_terms",
                "enrichment": "fisher_greater+bh_fdr",
                "pooled": True,
            }, ensure_ascii=False, sort_keys=True),
        }
        module["evidence"] = (
            f"sigma={sigma}; term={term_type}:{term}; "
            f"source=pooled_sigma_regulon; scope={scope}; "
            f"background={scope_total} operones con términos; "
            f"test=fisher_greater; fdr=bh; genomes={genomes_support}"
        )
        modules.append(module)

    tested = [module for module in modules
              if module["enrichment_status"] == "ok"]
    qvalues = bh_fdr([float(module["enrich_pvalue"]) for module in tested])
    for module, qvalue in zip(tested, qvalues):
        module["enrich_qvalue"] = qvalue
        odds = module["enrich_odds_ratio"]
        pvalue = float(module["enrich_pvalue"])
        if qvalue <= 0.05 and (odds is None or odds > 1.0):
            module["enrich_direction"] = "enriched_fdr"
        elif pvalue <= 0.05 and (odds is None or odds > 1.0):
            module["enrich_direction"] = "enriched_nominal"
        else:
            module["enrich_direction"] = "not_significant"

    modules.sort(key=_module_sort_key)
    stats = {
        "n_operons_total": int(global_acc["n_operons_total"]),
        "n_operons_selected": int(global_acc["n_operons_selected"]),
        "n_operons_with_terms": scope_total,
        "n_modules_raw": int(global_acc["n_modules_raw"]),
        "n_modules": len(modules),
        "n_modules_tested": len(tested),
        "n_enriched_fdr": sum(
            1 for module in modules
            if module["enrich_direction"] == "enriched_fdr"
        ),
        "n_enriched_nominal": sum(
            1 for module in modules
            if module["enrich_direction"] == "enriched_nominal"
        ),
        "sigma_counts": dict(sigma_totals),
        "term_counts": dict(term_totals),
        "confidence_counts": {},
        "status_counts": {},
    }
    return modules, stats


def build_global_summary(modules: list[dict[str, Any]], stats: dict[str, Any],
                         *, scope: str, min_operons: int,
                         global_acc: dict[str, Any], failures: list[dict[str, str]],
                         tsv_sha256: str, input_path: Path) -> dict[str, Any]:
    tier_counts = Counter(module["confidence_tier"] for module in modules)
    sigma_counts = Counter(module["sigma"] for module in modules)
    term_type_counts = Counter(module["term_type"] for module in modules)
    return {
        "version": VERSION,
        "genome": "ALL",
        "source_kind": "pooled_sigma_regulon",
        "scope": scope,
        "min_operons": int(min_operons),
        "n_genomes": int(global_acc["n_genomes"]),
        "n_operons_total": int(stats["n_operons_total"]),
        "n_operons_selected": int(stats["n_operons_selected"]),
        "n_operons_with_terms": int(stats["n_operons_with_terms"]),
        "n_modules_raw": int(stats["n_modules_raw"]),
        "n_modules": len(modules),
        "n_modules_tested": int(stats["n_modules_tested"]),
        "n_enriched_fdr": int(stats["n_enriched_fdr"]),
        "n_enriched_nominal": int(stats["n_enriched_nominal"]),
        "n_modules_by_term_type": dict(sorted(term_type_counts.items())),
        "n_modules_by_sigma": dict(sorted(sigma_counts.items())),
        "n_modules_by_tier": dict(sorted(tier_counts.items())),
        "n_genomes_with_modules": int(global_acc["n_genomes_with_modules"]),
        "top_modules": [_module_brief(module) for module in modules[:20]],
        "limitations": list(LIMITATIONS) + [
            "La tabla global agrega por (sigma, término); el test de enriquecimiento es pooled y no controla estratificación por genoma.",
            "Los ejemplos y la lista de genomas están truncados; los conteos no.",
            "Un módulo global no implica que el término esté conservado en todos los genomas de soporte.",
        ],
        "inputs": {
            "sigma_regulon_all.tsv": (
                _sha256(input_path) if input_path.exists() else "not_available"
            ),
        },
        "outputs": {"sigma_modules_all_tsv_sha256": tsv_sha256},
        "failures": failures,
    }


# --------------------------------------------------------------------------
# Autoprueba
# --------------------------------------------------------------------------
def selftest() -> str:
    """Autoprueba determinista de términos, agrupación y estadística."""
    terms = extract_terms(
        "abcA:chaperone A [EC 1.1.1.1] [RHEA:12345]; "
        "abcB:flagellin; abcC:hypothetical protein"
    )
    assert ("ec", "1.1.1.1") in terms, terms
    assert ("rhea", "RHEA:12345") in terms, terms
    assert ("kw", "chaperone") in terms, terms
    assert ("kw", "flagellar") in terms, terms
    assert ("product", "chaperone a") in terms, terms
    assert ("product", "flagellin") in terms, terms
    assert not extract_terms("hypothetical protein"), "genérico no es término"
    assert not extract_terms("IS5 transposase"), "móvil no es término"
    assert not extract_terms("not_available"), "not_available no es término"

    pvalue = fisher_exact_greater(8, 2, 1, 5)
    assert abs(pvalue - 0.024475524475524476) < 1e-12, pvalue

    qvalues = bh_fdr([0.01, 0.04, 0.03, 0.5])
    assert qvalues[0] <= qvalues[2] <= qvalues[1], qvalues
    assert abs(qvalues[0] - 0.04) < 1e-12, qvalues

    rows = [
        {
            "genome": "demo", "operon_id": "demo:1:+",
            "operon_label": "abcA", "sigma": "sigma32",
            "sigma_class": "stress", "confidence_label": "sospecha_fuerte",
            "sigma_status": "assigned", "target_genes": "abcA,abcB",
            "target_functions": "abcA:chaperone A [EC 1.1.1.1]; "
                               "abcB:heat shock protein",
            "tf_overlap": "1", "tf_names": "LexA",
        },
        {
            "genome": "demo", "operon_id": "demo:2:+",
            "operon_label": "abcC", "sigma": "sigma32",
            "sigma_class": "stress", "confidence_label": "sospecha_media",
            "sigma_status": "assigned", "target_genes": "abcC",
            "target_functions": "abcC:chaperone B",
            "tf_overlap": "0", "tf_names": "",
        },
        {
            "genome": "demo", "operon_id": "demo:3:+",
            "operon_label": "xyzA", "sigma": "sigma70",
            "sigma_class": "housekeeping", "confidence_label":
            "sospecha_fuerte", "sigma_status": "assigned",
            "target_genes": "xyzA", "target_functions":
            "xyzA:ribosomal protein L1", "tf_overlap": "not_available",
            "tf_names": "not_available",
        },
        {
            "genome": "demo", "operon_id": "demo:4:+",
            "operon_label": "xyzB", "sigma": "sigma70",
            "sigma_class": "housekeeping", "confidence_label":
            "sospecha_baja", "sigma_status": "ambiguous",
            "target_genes": "xyzB", "target_functions":
            "xyzB:DNA polymerase III [EC 2.7.7.7]", "tf_overlap": "0",
            "tf_names": "",
        },
    ]
    modules, stats = build_modules(
        rows, genome="demo", scope="all", min_operons=2
    )
    assert stats["n_operons_selected"] == 4, stats
    assert stats["n_operons_with_terms"] == 4, stats
    assert stats["n_modules"] >= 1, stats
    assert any(module["sigma"] == "sigma32"
               and module["term"] == "chaperone" for module in modules), modules
    assert all(module["n_operons"] >= 2 for module in modules), modules
    assert all(module["confidence_tier"] in {"alta", "media", "baja"}
               for module in modules), modules

    core_modules, core_stats = build_modules(
        rows, genome="demo", scope="core", min_operons=1
    )
    assert core_stats["n_operons_selected"] == 3, core_stats
    assert any(module["sigma"] == "sigma70"
               and module["term"] == "ribosomal"
               for module in core_modules), core_modules
    assert not any(module["sigma"] == "sigma70"
                   and module["term"] == "dna replication"
                   for module in core_modules), core_modules

    no_terms, no_stats = build_modules(
        [{"genome": "demo", "operon_id": "demo:9:+", "sigma": "sigma70",
          "confidence_label": "sospecha_fuerte", "sigma_status": "assigned",
          "target_genes": "x", "target_functions": "hypothetical protein",
          "tf_overlap": "not_available", "tf_names": "not_available"}],
        genome="demo", scope="all", min_operons=1,
    )
    assert no_terms == [] and no_stats["n_modules"] == 0, (no_terms, no_stats)
    assert no_stats["n_operons_with_terms"] == 0, no_stats

    assert confidence_tier({"strong": 3, "medium": 0, "low": 0,
                            "none": 0}) == "alta"
    assert confidence_tier({"strong": 0, "medium": 1, "low": 0,
                            "none": 0}) == "media"
    assert confidence_tier({"strong": 0, "medium": 0, "low": 0,
                            "none": 1}) == "baja"

    return f"OK sigma_modules selftest (v{VERSION})"


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def _parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Construye módulos funcionales sigma sobre sigma -> operón.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--genome", help="Genoma a procesar (p. ej. ecoli_k12).")
    parser.add_argument("--all", action="store_true",
                        help="Procesa todos los genomas del regulón global.")
    parser.add_argument("--limit", type=int, default=0,
                        help="Máximo de genomas en --all (0 = todos).")
    parser.add_argument("--offset", type=int, default=0,
                        help="Desplazamiento de genomas en --all.")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT,
                        help="Directorio de salida (default: data/sigma/modules).")
    parser.add_argument("--data-root", type=Path, default=DEFAULT_DATA_ROOT,
                        help="Raíz de datos de entrada (default: data).")
    parser.add_argument("--scope", choices=("core", "all"), default="core",
                        help="core = fuerte/media (prioritario); all = todo "
                             "operón con sigma.")
    parser.add_argument("--min-operons", type=int, default=2,
                        help="Mínimo de operones para emitir un módulo "
                             "(default: 2).")
    parser.add_argument("--gold", action="store_true",
                        help="Modo auxiliar: deriva sigma->operón desde gold "
                             "TSS + operones DBTBS (genomas sin regulón).")
    parser.add_argument("--gold-window", type=int, default=500,
                        help="Ventana aguas arriba para mapear TSS gold "
                             "(default: 500 pb).")
    parser.add_argument("--selftest", action="store_true",
                        help="Ejecuta una autoprueba sin datos reales.")
    return parser.parse_args(argv)


def _run_all(args: argparse.Namespace, data_root: Path,
             out_root: Path) -> int:
    global_path = data_root / "sigma" / "regulon" / "sigma_regulon_all.tsv"
    global_acc = _new_global()
    failures: list[dict[str, str]] = []
    summaries: list[dict[str, Any]] = []
    started = time.time()
    processed = 0

    if global_path.exists():
        chunks: Iterator[tuple[str, list[dict[str, str]], int]]
        chunks = iter_genome_chunks(global_path, scope=args.scope, limit=0)
        skipped = 0
        for genome, rows, total in chunks:
            if skipped < args.offset:
                skipped += 1
                continue
            if args.limit and processed >= args.limit:
                break
            try:
                annotations = (load_gene_annotations(data_root, genome)
                               if rows else None)
                summary, modules, stats = process_genome(
                    data_root, out_root, genome, rows,
                    scope=args.scope, min_operons=args.min_operons,
                    source_kind="sigma_regulon", n_operons_total=total,
                    gene_annotations=annotations,
                )
                accumulate_global(global_acc, modules, stats)
                summaries.append(summary)
                processed += 1
                print(f"[{processed}] {genome}: {summary['n_modules']} módulos "
                      f"({summary['n_enriched_fdr']} FDR)", flush=True)
            except Exception as exc:  # noqa: BLE001
                failures.append({"genome": genome, "error": str(exc)})
                print(f"FALLO {genome}: {exc}", file=sys.stderr, flush=True)
    else:
        regulon_root = data_root / "sigma" / "regulon"
        genomes = sorted(
            entry.name for entry in regulon_root.iterdir()
            if entry.is_dir() and (entry / "sigma_regulon.tsv").exists()
        ) if regulon_root.exists() else []
        if args.offset:
            genomes = genomes[args.offset:]
        if args.limit:
            genomes = genomes[:args.limit]
        if not genomes:
            print(f"error: no hay genomas en {regulon_root}", file=sys.stderr)
            return 1
        for genome in genomes:
            try:
                path = regulon_root / genome / "sigma_regulon.tsv"
                rows = read_regulon_rows(path)
                annotations = load_gene_annotations(data_root, genome)
                summary, modules, stats = process_genome(
                    data_root, out_root, genome, rows,
                    scope=args.scope, min_operons=args.min_operons,
                    source_kind="sigma_regulon", n_operons_total=len(rows),
                    gene_annotations=annotations,
                )
                accumulate_global(global_acc, modules, stats)
                summaries.append(summary)
                processed += 1
                print(f"[{processed}/{len(genomes)}] {genome}: "
                      f"{summary['n_modules']} módulos "
                      f"({summary['n_enriched_fdr']} FDR)", flush=True)
            except Exception as exc:  # noqa: BLE001
                failures.append({"genome": genome, "error": str(exc)})
                print(f"FALLO {genome}: {exc}", file=sys.stderr, flush=True)

    if not summaries:
        print("error: no se procesó ningún genoma", file=sys.stderr)
        return 1

    modules, stats = finalize_global(
        global_acc, scope=args.scope, min_operons=args.min_operons
    )
    out_root.mkdir(parents=True, exist_ok=True)
    global_tsv = out_root / "sigma_modules_all.tsv"
    _write_tsv(global_tsv, _tsv_rows(modules), OUTPUT_COLS)
    summary = build_global_summary(
        modules, stats, scope=args.scope, min_operons=args.min_operons,
        global_acc=global_acc, failures=failures,
        tsv_sha256=_sha256(global_tsv), input_path=global_path,
    )
    _write_json(out_root / "sigma_modules_all_summary.json", summary)
    _atomic_write_text(
        out_root / "sigma_modules_all_report.md",
        lambda fh: fh.write(render_report("ALL", summary, modules,
                                          global_scope=True)),
    )
    elapsed = time.time() - started
    print(f"lote: {len(summaries)}/{len(summaries) + len(failures)} genomas "
          f"en {elapsed:.1f}s")
    print(f"global: {global_tsv} ({len(modules)} módulos, "
          f"{summary['n_enriched_fdr']} FDR<=0.05)")
    print(f"resumen: {out_root / 'sigma_modules_all_summary.json'}")
    if failures:
        print(f"fallos: {len(failures)} (ver stderr)", file=sys.stderr)
    return 0


def _run_genome(args: argparse.Namespace, data_root: Path,
                out_root: Path) -> int:
    genome = args.genome
    if not genome:
        print("error: indica --genome, --all o --selftest", file=sys.stderr)
        return 2
    out_dir = out_root / genome
    regulon_path = (data_root / "sigma" / "regulon" / genome /
                    "sigma_regulon.tsv")

    if args.gold:
        try:
            rows, mapping_stats = build_gold_rows(
                data_root, genome, window=args.gold_window
            )
        except Exception as exc:  # noqa: BLE001
            print(f"FALLO {genome} (gold): {exc}", file=sys.stderr)
            return 1
        if not rows:
            print(f"error: gold sin operones mapeados para {genome}",
                  file=sys.stderr)
            return 1
        extra = {
            "gold_mapping": mapping_stats,
            "gold_warning": (
                "Entrada auxiliar derivada de gold TSS + operones DBTBS; "
                "no es la red de predicción sigma->operón."
            ),
        }
        summary, modules, _ = process_genome(
            data_root, out_root, genome, rows,
            scope=args.scope, min_operons=args.min_operons,
            source_kind="gold_tss_mapped",
            n_operons_total=int(mapping_stats.get("n_operons_total", len(rows))),
            extra_summary=extra, gold_rows=rows,
        )
    else:
        if not regulon_path.exists():
            print(
                f"error: no existe {regulon_path}. Si el genoma tiene gold "
                f"TSS y operones, probá --gold.",
                file=sys.stderr,
            )
            return 1
        rows = read_regulon_rows(regulon_path)
        if not rows:
            print(f"error: {regulon_path} está vacío", file=sys.stderr)
            return 1
        annotations = load_gene_annotations(data_root, genome)
        summary, modules, _ = process_genome(
            data_root, out_root, genome, rows,
            scope=args.scope, min_operons=args.min_operons,
            source_kind="sigma_regulon", n_operons_total=len(rows),
            gene_annotations=annotations,
        )

    print(f"{genome}: {summary['n_modules']} módulos · "
          f"{summary['n_enriched_fdr']} FDR<=0.05 · "
          f"{summary['n_operons_with_terms']} operones con términos")
    print(f"salida: {out_dir}")
    return 0


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    if args.all and args.genome:
        print("error: usa --genome o --all, no ambos", file=sys.stderr)
        return 2
    if args.gold and args.all:
        print("error: --gold es por genoma; no combine con --all",
              file=sys.stderr)
        return 2
    if not args.all and not args.genome:
        print("error: indica --genome, --all o --selftest", file=sys.stderr)
        return 2
    if args.min_operons < 1:
        print("error: --min-operons debe ser >= 1", file=sys.stderr)
        return 2

    data_root = args.data_root.resolve()
    out_root = args.out.resolve()
    if args.limit < 0 or args.offset < 0:
        print("error: --limit y --offset deben ser >= 0", file=sys.stderr)
        return 2
    if args.gold_window < 0:
        print("error: --gold-window debe ser >= 0", file=sys.stderr)
        return 2
    if args.all:
        return _run_all(args, data_root, out_root)
    return _run_genome(args, data_root, out_root)


if __name__ == "__main__":
    raise SystemExit(main())
