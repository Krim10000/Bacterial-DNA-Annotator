"""Evidencia de ligando para factores de transcripción.

Esta capa convierte las salidas ya calculadas de ``effector_structure`` y
``effector_consensus`` —más las tablas de metal, identidad, bolsillos y el
catálogo holo opcional— en una tabla TF→ligando con procedencia explícita.

No hace docking, no ejecuta P2Rank/BioMetAll/LMetalSite/AlphaFill, no consulta
la red y no escribe en ``data/``. Un bolsillo no es una unión: ``pocket_only``
es geometría y ``ligand_candidate`` es la co-ocurrencia de un bolsillo con un
efector de consenso de nivel TF. Ninguno demuestra unión in vivo.

Prioridad (mayor gana, por TF × bolsillo)::

    holo_structure        catálogo holo curado con identidad
    metal_curated         metal curado con identidad estructura↔proteína
    metal_predicted       BioMetAll/LMetalSite, o metal curado degradado
    ligand_alpha_fill     ligando estructural/AlphaFill en el bolsillo
    ligand_candidate      bolsillo + efector de effector_consensus
    pocket_only           solo geometría del bolsillo
    no_data / not_checked no hay evidencia estructural (o no se comprobó)

Estados
-------
``holo_structure``
    ``data/reference/tf_ligands.tsv`` declara un ligando holo curado para el TF
    y la identidad estructura↔proteína es utilizable. Si no hay identidad no se
    eleva: se informa y se decide con las demás fuentes.
``metal_curated``
    Ion curado en el bolsillo y metal con identidad utilizable.
``metal_predicted``
    Predicción geométrica/de secuencia, o metal curado sin identidad (se
    degrada y se explica en ``evidence``).
``ligand_alpha_fill``
    El bolsillo trae un ligando estructural/AlphaFill; no afirma unión.
``ligand_candidate``
    Hay bolsillo y un efector de ``effector_consensus``. El consenso es de
    nivel TF: no se asigna el efector a un bolsillo concreto.
``pocket_only``
    Solo geometría, sin metal, ligando ni efector de consenso.
``no_data``
    Se comprobó el TF y no hay bolsillo/ligando en las fuentes consultadas.
``not_checked``
    El genoma no tiene cobertura estructural comprobada: no es ausencia.

El módulo es *cache-first*: solo lee TSV ya calculados.
"""
from __future__ import annotations

import csv
import json
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable, Mapping

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "tf_ligand_evidence"
VERSION = "1.0.0"
PROJECT_ROOT = Path(__file__).resolve().parents[2]

#: Contrato exacto de la tabla de salida, en este orden.
CONTRACT_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "protein_id", "pocket_id", "ligand", "ligand_type",
    "metal", "source", "evidence", "claim_level", "status",
)

#: Estados admitidos, de mayor a menor prioridad.
STATES: tuple[str, ...] = (
    "holo_structure", "metal_curated", "metal_predicted",
    "ligand_alpha_fill", "ligand_candidate", "pocket_only", "no_data",
    "not_checked",
)
CLAIM_PRIORITY = {
    "holo_structure": 7,
    "metal_curated": 6,
    "metal_predicted": 5,
    "ligand_alpha_fill": 4,
    "ligand_candidate": 3,
    "pocket_only": 2,
    "no_data": 1,
    "not_checked": 0,
}

#: Prioridad de los estados de ``effector_structure`` al deduplicar.
ES_PRIORITY = {
    "curated_pocket": 4,
    "predicted_metal": 3,
    "structural_candidate": 2,
    "pocket_only": 1,
    "no_data": 0,
    "not_checked": 0,
}

#: Prioridad de ``claim_level`` en ``effector_consensus``.
CONSENSUS_CLAIM_ORDER = {
    "curated_reference": 3,
    "ortholog_candidate": 2,
    "context_candidate": 1,
    "structural_candidate": 1,
}

#: Entradas bajo ``out_root``.
EFFECTOR_STRUCTURE_DIR = Path("effector_structure")
EFFECTOR_STRUCTURE_TABLE = "tf_effector_structure.tsv"
CONSENSUS_DIR = Path("effector_consensus")
CONSENSUS_TABLE = "tf_effector_edges.tsv"
POCKET_CATALOG_DIR = Path("pocket_catalog")
POCKET_CATALOG_TABLE = "pockets.tsv"
POCKET_CATALOG_IDENTITY = "structure_identity.tsv"

#: Entradas bajo ``data_root``.
CURATED = Path("sigma/structures/pocket_metal_curated.tsv")
PREDICTED = Path("sigma/structures/pocket_metal_predictions_by_pocket.tsv")
IDENTITY = Path("sigma/structures/structure_identity.tsv")
TF_LIGANDS = Path("reference/tf_ligands.tsv")
GENES_TEMPLATE = Path("regulation") / "{genome}" / "genes.tsv"

#: Iones monoatómicos reconocidos por código. Reconoce el símbolo, no el
#: estado redox ni la presencia celular.
METAL_CODES = frozenset("""
LI BE NA MG AL K CA SC TI V CR MN FE CO NI CU ZN GA RB SR Y ZR NB MO TC RU
RH PD AG CD IN SN SB CS BA LA CE PR ND SM EU GD TB DY HO ER TM YB LU HF TA W
RE OS IR PT AU HG TL PB BI TH PA U
""".split())

#: Nombres habituales de iones en tablas curadas.
METAL_NAMES = {
    "zinc": "Zn", "iron": "Fe", "ferrous": "Fe", "ferric": "Fe",
    "copper": "Cu", "cuprous": "Cu", "cupric": "Cu",
    "manganese": "Mn", "magnesium": "Mg", "calcium": "Ca",
    "cobalt": "Co", "nickel": "Ni", "cadmium": "Cd", "mercury": "Hg",
    "silver": "Ag", "gold": "Au", "sodium": "Na", "potassium": "K",
    "lithium": "Li", "molybdenum": "Mo", "tungsten": "W",
    "selenium": "Se", "arsenic": "As", "lead": "Pb", "barium": "Ba",
    "strontium": "Sr", "chromium": "Cr", "vanadium": "V",
}

#: Ligandos que no se proponen.
IGNORED_LIGANDS = frozenset({"HOH", "WAT", "DOD", "SOL"})

#: Sinónimos de ``ligand_type``; el valor canónico es el de la derecha.
TYPE_SYNONYMS = {
    "metabolite": "metabolite",
    "metabolism": "metabolite",
    "ion": "ion",
    "ions": "ion",
    "metal": "ion",
    "cation": "ion",
    "anion": "ion",
    "protein": "protein",
    "peptide": "protein",
    "condition": "condition",
    "environment": "condition",
    "environmental": "condition",
    "drug": "small_molecule",
    "compound": "small_molecule",
    "chemical": "small_molecule",
    "small_molecule": "small_molecule",
    "small molecule": "small_molecule",
    "ligand": "small_molecule",
    "cofactor": "cofactor",
    "unknown": "unknown",
    "": "unknown",
}

_NOISE = frozenset({
    "", "na", "n/a", "nan", "none", "null", "unknown", "not_available",
    "not available", "-", "--", "sin_dato", "no_data", "not_checked",
})
_TRUE = frozenset({"true", "yes", "1", "y", "t", "si", "sí"})
_FALSE = frozenset({"false", "no", "0", "n", "f"})
_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_CODE_RE = re.compile(r"^([A-Za-z0-9]{1,5})(?:\(([^()]*)\))?$")
_ELEMENT_RE = re.compile(r"^([A-Za-z]{1,2})")


# ---------------------------------------------------------------------------
# Utilidades de texto, números y TSV
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    """Texto de una celda sin tabs, saltos ni espacios repetidos."""
    return " ".join(
        str(value or "").replace("\t", " ").replace("\n", " ")
        .replace("\r", " ").split())


def _clean(value: Any) -> str:
    """Como ``_text`` pero convierte centinelas en cadena vacía."""
    text = _text(value)
    return "" if text.casefold() in _NOISE else text


def _norm_rank(value: Any) -> str:
    """Normaliza ``1``, ``1.0`` y ``" 1 "`` al mismo texto (``"1"``)."""
    text = _clean(value)
    try:
        return str(int(float(text)))
    except (TypeError, ValueError, OverflowError):
        return text


def _as_int(value: Any, default: int = 0) -> int:
    try:
        return int(float(_clean(value)))
    except (TypeError, ValueError, OverflowError):
        return default


def _as_float(value: Any) -> float | None:
    try:
        return float(_clean(value))
    except (TypeError, ValueError, OverflowError):
        return None


def _is_false(value: Any) -> bool:
    return _clean(value).casefold() in _FALSE


def _unique(values: Iterable[Any]) -> list[str]:
    """Valores no vacíos, sin repetir, conservando el orden."""
    out: list[str] = []
    seen: set[str] = set()
    for value in values:
        text = _text(value)
        key = text.casefold()
        if not key or key in seen:
            continue
        seen.add(key)
        out.append(text)
    return out


def _join_unique(values: Iterable[Any], sep: str = ";") -> str:
    return sep.join(_unique(values))


def _pick(row: Mapping[str, Any], *keys: str) -> str:
    """Primer valor no vacío de ``row`` entre ``keys``."""
    for key in keys:
        value = _clean(row.get(key))
        if value:
            return value
    return ""


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV; devuelve ``[]`` si el archivo no existe."""
    path = Path(path)
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        rows = []
        for row in csv.DictReader(fh, delimiter="\t"):
            if any(_text(value) for value in row.values()):
                rows.append({str(k or ""): v for k, v in row.items()})
        return rows


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]]) -> None:
    """Escribe el contrato exacto; crea el directorio si falta."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(CONTRACT_COLUMNS), delimiter="\t",
            lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "")
                             for column in CONTRACT_COLUMNS})


def _path_text(path: Path, root: Path) -> str:
    try:
        return path.relative_to(root).as_posix()
    except ValueError:
        return path.as_posix()


def _genes_relpath(genome: str) -> Path:
    """Ruta relativa de ``genes.tsv`` para el genoma."""
    return Path(str(GENES_TEMPLATE).format(genome=genome))


def _row_genome(row: Mapping[str, Any], genome: str) -> bool:
    """Una fila aplica al genoma si no declara otro distinto."""
    value = _clean(row.get("genome"))
    return not value or value == genome


# ---------------------------------------------------------------------------
# Parsing de metales y ligandos
# ---------------------------------------------------------------------------
def _element(token: Any) -> str:
    """Símbolo de metal canónico (``Zn``, ``Fe``) o ``""``."""
    text = _clean(token)
    if not text:
        return ""
    match = _ELEMENT_RE.match(text)
    if not match:
        return ""
    symbol = match.group(1)
    canonical = symbol[:1].upper() + symbol[1:].lower()
    return canonical if canonical.upper() in METAL_CODES else ""


def format_metals(value: Any) -> str:
    """Normaliza iones (``ZN;FE2+``, ``zinc``) a ``Zn;Fe``.

    Solo reconoce símbolos de la lista explícita o nombres habituales. No
    valida estado redox, coordinación ni presencia celular.
    """
    text = _clean(value)
    if not text:
        return ""
    parts: list[str] = []
    for token in re.split(r"[;,\s]+", text):
        if not token:
            continue
        named = METAL_NAMES.get(token.casefold())
        if named:
            parts.append(named)
            continue
        element = _element(token)
        if element:
            parts.append(element)
    return _join_unique(parts)


def parse_ligand_codes(value: Any) -> list[tuple[str, str]]:
    """Códigos HETATM de un campo de ligando, con su PDB de origen.

    Acepta ``ZN(1ABC);POA(2DEF)`` o ``ZN;POA``. Ignora agua y centinelas.
    """
    text = _clean(value)
    if not text or text.casefold() in _NOISE:
        return []
    out: list[tuple[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for token in re.split(r"[;,|]+", text):
        token = token.strip()
        if not token:
            continue
        match = _CODE_RE.match(token)
        if not match:
            continue
        code = match.group(1).upper()
        if not code or code in IGNORED_LIGANDS or code.casefold() in _NOISE:
            continue
        key = (code, _clean(match.group(2)))
        if key not in seen:
            seen.add(key)
            out.append(key)
    return out


def _codes_type(codes: Iterable[str]) -> str:
    """``metal``, ``mixed`` o ``small_molecule`` según los códigos."""
    values = _unique(codes)
    if not values:
        return ""
    metals = [code for code in values if code.upper() in METAL_CODES]
    if len(metals) == len(values):
        return "metal"
    if metals:
        return "mixed"
    return "small_molecule"


def normalize_ligand_type(value: Any) -> str:
    """Tipo de ligando/efector canónico; ``""`` se vuelve ``unknown``."""
    text = _clean(value).casefold().replace(" ", "_")
    return TYPE_SYNONYMS.get(text, text or "unknown")


def _type_join(values: Iterable[Any]) -> str:
    types = _unique(normalize_ligand_type(value) for value in values)
    if len(types) > 1:
        known = [value for value in types if value != "unknown"]
        types = known or types
    return _join_unique(types)


def _pocket_key(accession: Any, rank: Any) -> tuple[str, str] | None:
    acc = _clean(accession).upper()
    if not acc:
        return None
    return acc, _norm_rank(rank)


def _split_pocket_id(value: Any) -> tuple[str, str]:
    text = _clean(value)
    if ":p" in text:
        accession, rank = text.rsplit(":p", 1)
        return _clean(accession), _norm_rank(rank)
    return "", ""


# ---------------------------------------------------------------------------
# Índices de identidad y evidencia
# ---------------------------------------------------------------------------
def _identity_index(
        rows: Iterable[Mapping[str, Any]]) -> tuple[
            dict[str, Mapping[str, Any]], dict[tuple[str, str],
                                              Mapping[str, Any]]]:
    by_accession: dict[str, Mapping[str, Any]] = {}
    by_sequence: dict[tuple[str, str], Mapping[str, Any]] = {}
    for row in rows:
        accession = _clean(row.get("accession")).upper()
        if accession:
            by_accession.setdefault(accession, row)
        sequence = (_clean(row.get("sequence_id"))
                    or _clean(row.get("protein_id"))
                    or _clean(row.get("gene_id")))
        genome = _clean(row.get("genome"))
        if sequence:
            by_sequence.setdefault((sequence, genome), row)
            by_sequence.setdefault((sequence, ""), row)
    return by_accession, by_sequence


def _identity_from_row(row: Mapping[str, Any] | None,
                       source: str) -> dict[str, str]:
    if not row:
        return {}
    return {
        "identity": _clean(row.get("identity")),
        "coverage": _clean(row.get("coverage")),
        "identity_class": _clean(row.get("identity_class")),
        "curated_join_allowed": _clean(row.get("curated_join_allowed")),
        "origin": _clean(row.get("origin")),
        "source": source,
    }


def _merge_identity(primary: Mapping[str, str],
                    secondary: Mapping[str, str]) -> dict[str, str]:
    out = dict(primary)
    for key in ("identity", "coverage", "identity_class",
                "curated_join_allowed", "origin", "source"):
        if not out.get(key) and secondary.get(key):
            out[key] = secondary[key]
    return out


def _identity_row(by_accession: Mapping[str, Mapping[str, Any]],
                  by_sequence: Mapping[tuple[str, str], Mapping[str, Any]],
                  accession: str, protein_id: str,
                  genome: str) -> Mapping[str, Any] | None:
    if accession:
        row = by_accession.get(accession.upper())
        if row is not None:
            return row
    if protein_id:
        row = by_sequence.get((protein_id, genome))
        if row is not None:
            return row
        row = by_sequence.get((protein_id, ""))
        if row is not None:
            return row
    return None


def _resolve_identity(
        es_row: Mapping[str, Any], *, accession: str, protein_id: str,
        genome: str,
        catalog_by_accession: Mapping[str, Mapping[str, Any]],
        catalog_by_sequence: Mapping[tuple[str, str], Mapping[str, Any]],
        data_by_accession: Mapping[str, Mapping[str, Any]],
        data_by_sequence: Mapping[tuple[str, str], Mapping[str, Any]],
) -> dict[str, str]:
    """Identidad de la estructura, con precedencia catálogo > global."""
    out = {
        "identity": _clean(es_row.get("identity")),
        "coverage": _clean(es_row.get("coverage")),
        "identity_class": _clean(es_row.get("identity_class")),
        "curated_join_allowed": _clean(es_row.get("curated_join_allowed")),
        "origin": "",
        "source": ("effector_structure"
                   if _clean(es_row.get("identity")) else ""),
    }
    catalog_row = _identity_row(
        catalog_by_accession, catalog_by_sequence,
        accession, protein_id, genome)
    out = _merge_identity(
        out, _identity_from_row(catalog_row, "pocket_catalog_identity"))
    data_row = _identity_row(
        data_by_accession, data_by_sequence, accession, protein_id, genome)
    out = _merge_identity(
        out, _identity_from_row(data_row, "structure_identity"))
    return out


def identity_status(
        identity: Mapping[str, Any], *, require_curated_join: bool = True,
        min_identity: float = 0.0) -> tuple[bool, str]:
    """Si la identidad permite elevar a ``holo_structure``/``metal_curated``.

    Devuelve ``(ok, motivo)``. Sin identidad numérica no se eleva nunca; no hay
    opción para desactivar esta regla.
    """
    value = _as_float(identity.get("identity"))
    if value is None:
        return False, "sin identidad"
    if value <= 0:
        return False, (f"identity={value:g} no utilizable")
    if min_identity > 0 and value < min_identity:
        return False, (f"identity={value:g} < "
                       f"min_identity={min_identity:g}")
    if require_curated_join and _is_false(identity.get("curated_join_allowed")):
        return False, "curated_join_allowed=False"
    return True, ""


def _curated_metal(row: Mapping[str, Any] | None) -> bool:
    if not row:
        return False
    return bool(
        _clean(row.get("ions"))
        or _as_int(row.get("n_metal_overlap")) > 0
        or _clean(row.get("metal_residues"))
    )


def _curated_ions(row: Mapping[str, Any] | None) -> str:
    if not row:
        return ""
    value = _clean(row.get("ions"))
    return format_metals(value) or value


def _prediction_info(
        rows: Iterable[Mapping[str, Any]]) -> dict[str, Any]:
    has_site = False
    tools: list[str] = []
    metals: list[str] = []
    n_sites = 0
    details: list[str] = []
    for row in rows:
        raw_n = _clean(row.get("n_sites"))
        n = _as_int(raw_n) if raw_n else _as_int(row.get("n_site_residues"))
        if n <= 0:
            continue
        has_site = True
        n_sites += n
        tool = (_clean(row.get("tool")) or _clean(row.get("source"))
                or "prediccion")
        tools.append(tool)
        metal = format_metals(
            _pick(row, "metals", "lmetalsite_metals", "ions"))
        if metal:
            metals.append(metal)
        bits = [f"n_sites={n}", f"tool={tool}"]
        confidence = _clean(row.get("confidence_rank"))
        if confidence:
            bits.append(f"confidence_rank={confidence}")
        if metal:
            bits.append(f"metales={metal}")
        details.append("; ".join(bits))
    return {
        "has_site": has_site,
        "tools": _join_unique(tools),
        "metals": _join_unique(metals),
        "n_sites": n_sites,
        "details": _join_unique(details, sep="; "),
    }


def _alpha_codes(catalog_row: Mapping[str, Any] | None,
                 es_row: Mapping[str, Any],
                 include_alpha_fill: bool) -> list[str]:
    if not include_alpha_fill:
        return []
    codes: list[str] = []
    if catalog_row is not None:
        codes.extend(code for code, _ in
                     parse_ligand_codes(catalog_row.get("ligand")))
    status = _clean(es_row.get("status"))
    ligand = _clean(es_row.get("ligand"))
    metal = _clean(es_row.get("metal"))
    if ligand and (status == "structural_candidate"
                   or (not metal
                       and status not in {"curated_pocket",
                                          "predicted_metal"})):
        codes.extend(code for code, _ in parse_ligand_codes(ligand))
    return _unique(codes)


def _alpha_info(codes: Iterable[str], evidence_text: str = "") -> dict | None:
    values = _unique(codes)
    if not values:
        return None
    ligand = ";".join(values)
    return {
        "codes": ligand,
        "metal": format_metals(ligand),
        "ligand_type": _codes_type(values) or "small_molecule",
        "source": ("alphafill"
                   if "alphafill" in (evidence_text or "").casefold()
                   else "pocket_ligand"),
    }


def _consensus_index(
        rows: Iterable[Mapping[str, Any]]) -> dict[str, list[dict[str, str]]]:
    """Efectores de consenso por TF; deduplica y ordena por claim."""
    raw: dict[str, dict[tuple[str, str], dict[str, str]]] = defaultdict(dict)
    for row in rows:
        effector = _clean(row.get("effector"))
        tf = _clean(row.get("tf"))
        if not (effector and tf):
            continue
        entry = {
            "effector": effector,
            "effector_type": normalize_ligand_type(row.get("effector_type")),
            "claim_level": _clean(row.get("claim_level")),
            "status": _clean(row.get("status")),
            "conflict": _clean(row.get("conflict")),
            "sources": (_clean(row.get("sources"))
                        or _clean(row.get("source"))),
            "ion": _clean(row.get("ion")),
            "pmid": _clean(row.get("pmid")),
            "n_sources": _clean(row.get("n_sources")),
        }
        key = (effector.casefold(), entry["effector_type"])
        bucket = raw[tf.casefold()]
        if key in bucket:
            old = bucket[key]
            old["sources"] = _join_unique([old["sources"],
                                           entry["sources"]])
            if (CONSENSUS_CLAIM_ORDER.get(entry["claim_level"], 0)
                    > CONSENSUS_CLAIM_ORDER.get(old["claim_level"], 0)):
                old["claim_level"] = entry["claim_level"]
            old["conflict"] = ("yes" if "yes" in {old["conflict"],
                                                  entry["conflict"]}
                               else (old["conflict"] or entry["conflict"]))
            old["status"] = _join_unique([old["status"], entry["status"]])
            old["n_sources"] = str(max(_as_int(old["n_sources"]),
                                      _as_int(entry["n_sources"])))
        else:
            bucket[key] = entry
    out: dict[str, list[dict[str, str]]] = {}
    for tf, bucket in raw.items():
        values = list(bucket.values())
        values.sort(key=lambda item: (
            -CONSENSUS_CLAIM_ORDER.get(item["claim_level"], 0),
            item["effector"].casefold()))
        out[tf] = values
    return out


def _consensus_summary(
        entries: Iterable[Mapping[str, str]]) -> dict[str, Any] | None:
    values = list(entries)
    if not values:
        return None
    conflict = "yes" if any(
        item.get("conflict") == "yes" or item.get("status") == "conflict"
        for item in values) else "no"
    return {
        "ligands": _join_unique(item.get("effector") for item in values),
        "ligand_types": _type_join(
            item.get("effector_type") for item in values),
        "claim_levels": _join_unique(
            item.get("claim_level") for item in values),
        "statuses": _join_unique(item.get("status") for item in values),
        "conflict": conflict,
        "sources": _join_unique(item.get("sources") for item in values),
        "n": len(values),
        "detail": "; ".join(
            f"{item.get('effector')}({item.get('effector_type') or '?'})"
            for item in values),
    }


def _genes_index(
        rows: Iterable[Mapping[str, Any]]) -> tuple[
            dict[str, list[str]], dict[str, str]]:
    by_name: dict[str, list[str]] = defaultdict(list)
    by_id: dict[str, str] = {}
    for row in rows:
        gene_id = _clean(row.get("gene_id")) or _clean(row.get("protein_id"))
        name = _clean(row.get("gene_name"))
        if gene_id:
            by_id.setdefault(gene_id, name)
        if name and gene_id and gene_id not in by_name[name.casefold()]:
            by_name[name.casefold()].append(gene_id)
    return by_name, by_id


def _resolve_protein_id(tf: str, protein_id: str,
                        by_name: Mapping[str, list[str]],
                        by_id: Mapping[str, str]) -> str:
    pid = _clean(protein_id)
    if pid:
        return pid
    candidates = by_name.get(tf.casefold(), [])
    if candidates:
        return candidates[0]
    if tf in by_id:
        return tf
    return ""


def _holo_index(
        rows: Iterable[Mapping[str, Any]],
        genome: str) -> dict[str, list[dict[str, str]]]:
    out: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        row_genome = _clean(row.get("genome"))
        if row_genome and row_genome != genome:
            continue
        tf = _pick(row, "tf", "gene", "gene_name", "tf_name")
        ligand = _pick(row, "ligand", "ligand_code", "holo_ligand",
                       "het_code", "effector", "compound")
        if not (tf and ligand):
            continue
        out[tf.casefold()].append({
            "tf": tf,
            "protein_id": _pick(row, "protein_id", "protein", "sequence_id",
                                "gene_id"),
            "pocket_id": _pick(row, "pocket_id", "pocket"),
            "ligand": ligand,
            "ligand_type": normalize_ligand_type(
                _pick(row, "ligand_type", "type", "effector_type")),
            "metal": format_metals(_pick(row, "metal", "ion", "ions")),
            "accession": _pick(row, "accession", "pdb_id", "pdb",
                               "structure_id", "acc"),
            "identity": _clean(row.get("identity")),
            "coverage": _clean(row.get("coverage")),
            "curated_join_allowed": _clean(
                row.get("curated_join_allowed")),
            "source": (_pick(row, "source", "database", "reference")
                       or "tf_ligands"),
        })
    return dict(out)


def _holo_identity(
        holo: Mapping[str, str], *, genome: str,
        catalog_by_accession: Mapping[str, Mapping[str, Any]],
        catalog_by_sequence: Mapping[tuple[str, str], Mapping[str, Any]],
        data_by_accession: Mapping[str, Mapping[str, Any]],
        data_by_sequence: Mapping[tuple[str, str], Mapping[str, Any]],
) -> dict[str, str]:
    out = {
        "identity": _clean(holo.get("identity")),
        "coverage": _clean(holo.get("coverage")),
        "identity_class": "",
        "curated_join_allowed": _clean(holo.get("curated_join_allowed")),
        "origin": "",
        "source": "tf_ligands" if _clean(holo.get("identity")) else "",
    }
    accession = _clean(holo.get("accession"))
    protein_id = _clean(holo.get("protein_id"))
    catalog_row = _identity_row(
        catalog_by_accession, catalog_by_sequence,
        accession, protein_id, genome)
    out = _merge_identity(
        out, _identity_from_row(catalog_row, "pocket_catalog_identity"))
    data_row = _identity_row(
        data_by_accession, data_by_sequence, accession, protein_id, genome)
    return _merge_identity(
        out, _identity_from_row(data_row, "structure_identity"))


def _holo_metal(holo: Mapping[str, str]) -> str:
    metal = _clean(holo.get("metal"))
    if metal:
        return format_metals(metal) or metal
    codes = parse_ligand_codes(holo.get("ligand"))
    if len(codes) == 1 and codes[0][0].upper() in METAL_CODES:
        return format_metals(codes[0][0])
    return ""


# ---------------------------------------------------------------------------
# Construcción de filas
# ---------------------------------------------------------------------------
def _base_row(genome: str, tf: str, protein_id: str) -> dict[str, str]:
    row = {column: "" for column in CONTRACT_COLUMNS}
    row.update({"genome": genome, "tf": tf, "protein_id": protein_id})
    return row


def _merge_evidence(*texts: str) -> str:
    """Une evidencias sin duplicar la advertencia final."""
    caveat = "no demuestra union in vivo"
    parts: list[str] = []
    for text in texts:
        clean = _clean(text).replace(caveat, "").strip("; ").strip()
        if clean:
            parts.append(clean)
    joined = "; ".join(_unique(parts))
    return f"{joined}; {caveat}" if joined else caveat


def _merge_rows(first: Mapping[str, str],
                second: Mapping[str, str]) -> dict[str, str]:
    """Fusiona dos filas de la misma clave; gana el estado prioritario."""
    if (CLAIM_PRIORITY.get(_clean(first.get("status")), -1)
            >= CLAIM_PRIORITY.get(_clean(second.get("status")), -1)):
        winner, loser = first, second
    else:
        winner, loser = second, first
    out = dict(winner)
    out["source"] = _join_unique([first.get("source"),
                                  second.get("source")])
    out["evidence"] = _merge_evidence(first.get("evidence", ""),
                                      second.get("evidence", ""))
    out["claim_level"] = ("" if out.get("status") in {"no_data",
                                                      "not_checked"}
                          else out.get("status", ""))
    return out


def _pocket_row(
        *, genome: str, tf: str, protein_id: str,
        es_row: Mapping[str, Any],
        catalog_row: Mapping[str, Any] | None,
        curated_row: Mapping[str, Any] | None,
        predictions: Iterable[Mapping[str, Any]],
        identity: Mapping[str, str],
        consensus: Iterable[Mapping[str, str]],
        include_consensus: bool,
        include_alpha_fill: bool,
        require_curated_join: bool,
        min_identity: float,
) -> dict[str, str]:
    pocket_id = _clean(es_row.get("pocket_id"))
    curated = _curated_metal(curated_row)
    curated_ions = _curated_ions(curated_row) if curated else ""
    prediction = _prediction_info(predictions)
    catalog_evidence = (_clean(catalog_row.get("evidence"))
                        if catalog_row is not None else "")
    es_evidence = (_clean(es_row.get("evidence"))
                   .replace("no demuestra union in vivo", "")
                   .strip("; ").strip())
    alpha = _alpha_info(
        _alpha_codes(catalog_row, es_row, include_alpha_fill),
        " ".join([es_evidence, catalog_evidence]))
    identity_ok, identity_reason = identity_status(
        identity, require_curated_join=require_curated_join,
        min_identity=min_identity)
    cons = (_consensus_summary(consensus)
            if include_consensus else None)

    # Prioridad explícita. El metal curado sin identidad no se eleva.
    if curated and identity_ok:
        status = "metal_curated"
    elif curated:
        status = "metal_predicted"
    elif prediction["has_site"]:
        status = "metal_predicted"
    elif alpha is not None:
        status = "ligand_alpha_fill"
    elif cons is not None:
        status = "ligand_candidate"
    else:
        status = "pocket_only"

    ligand = ""
    ligand_type = ""
    metal = ""
    if status in {"metal_curated", "metal_predicted"}:
        metal = curated_ions or prediction["metals"]
        ligand = metal
        ligand_type = "metal"
    elif status == "ligand_alpha_fill" and alpha is not None:
        ligand = alpha["codes"]
        metal = alpha["metal"]
        ligand_type = alpha["ligand_type"]
    elif status == "ligand_candidate" and cons is not None:
        # El consenso es de nivel TF: no aporta metal estructural ni se
        # asigna a un bolsillo concreto.
        ligand = cons["ligands"]
        ligand_type = cons["ligand_types"]
        metal = ""

    sources = ["effector_structure"]
    if catalog_row is not None:
        sources.append("pocket_catalog")
    if curated:
        sources.append("metal_curated")
    if prediction["has_site"]:
        sources.extend(_unique(re.split(r"[;,|]+",
                                        prediction["tools"])))
    if alpha is not None:
        sources.append(alpha["source"])
    if cons is not None:
        sources.append("effector_consensus")
    if identity.get("source"):
        sources.append(identity["source"])
    source = _join_unique(sources)

    evidence: list[str] = []
    if es_evidence:
        evidence.append("effector_structure: " + es_evidence)
    else:
        evidence.append(
            "effector_structure: status={}; metal={}; ligand={}".format(
                _clean(es_row.get("status")) or "n/d",
                _clean(es_row.get("metal")) or "n/d",
                _clean(es_row.get("ligand")) or "n/d"))
    if catalog_row is not None:
        parts = ["pocket_catalog"]
        probability = _clean(catalog_row.get("probability"))
        if probability:
            parts.append(f"probability={probability}")
        residues = _clean(catalog_row.get("residues"))
        if residues:
            parts.append(f"residuos={len(residues.split())}")
        catalog_status = _clean(catalog_row.get("status"))
        if catalog_status:
            parts.append(f"status_catalogo={catalog_status}")
        catalog_ligand = _clean(catalog_row.get("ligand"))
        if catalog_ligand:
            parts.append(f"ligand={catalog_ligand}")
        evidence.append(": ".join([parts[0], "; ".join(parts[1:])])
                        if len(parts) > 1 else parts[0])
    if curated:
        evidence.append(
            "metal curado: iones={}; residuos={}; fuentes={}; overlap={}; "
            "n_sources={}".format(
                curated_ions or "n/d",
                _clean(curated_row.get("metal_residues")) or "n/d",
                _clean(curated_row.get("sources")) or "n/d",
                _clean(curated_row.get("n_metal_overlap")) or "0",
                _clean(curated_row.get("n_sources")) or "n/d"))
        if not identity_ok:
            evidence.append(
                "metal curado sin identidad utilizable ({}): degradado a "
                "metal_predicted".format(identity_reason or "sin dato"))
    if prediction["has_site"]:
        evidence.append(
            "prediccion {}: n_sites={}; {}".format(
                prediction["tools"] or "n/d", prediction["n_sites"],
                prediction["details"] or "sin detalle"))
    if alpha is not None:
        evidence.append(
            "ligando estructural {}: {}; metal={} (trasplante/bolsillo; "
            "no es union medida)".format(
                alpha["source"], alpha["codes"],
                alpha["metal"] or "n/d"))
    if cons is not None:
        evidence.append(
            "efector_consensus: ligandos={}; tipos={}; claim={}; status={}; "
            "conflict={}; fuentes={}".format(
                cons["ligands"], cons["ligand_types"],
                cons["claim_levels"] or "n/d", cons["statuses"] or "n/d",
                cons["conflict"], cons["sources"] or "n/d"))
        evidence.append(
            "ligand_candidate: co-ocurrencia bolsillo x efector de consenso; "
            "no asigna el efector al bolsillo ni demuestra union")
    if identity.get("identity") or identity.get("curated_join_allowed"):
        evidence.append(
            "identidad={}; cobertura={}; clase={}; join_curado={}; "
            "origen={}".format(
                identity.get("identity") or "n/d",
                identity.get("coverage") or "n/d",
                identity.get("identity_class") or "n/d",
                identity.get("curated_join_allowed") or "n/d",
                identity.get("source") or "n/d"))
    if status == "pocket_only":
        evidence.append(
            "geometria: sin metal, sin ligando estructural y sin efector de "
            "consenso; no se eleva")
    evidence.append("no demuestra union in vivo")

    row = _base_row(genome, tf, protein_id)
    row.update({
        "pocket_id": pocket_id,
        "ligand": ligand,
        "ligand_type": ligand_type,
        "metal": metal,
        "source": source,
        "evidence": "; ".join(part for part in evidence if part),
        "claim_level": status,
        "status": status,
    })
    return row


def _state_row(genome: str, tf: str, protein_id: str, status: str,
               evidence: Iterable[str],
               sources: Iterable[str] = ()) -> dict[str, str]:
    row = _base_row(genome, tf, protein_id)
    row.update({
        "source": _join_unique(sources),
        "evidence": _merge_evidence(*evidence),
        "claim_level": "",
        "status": status,
    })
    return row


def _holo_row(
        *, genome: str, tf: str, protein_id: str,
        holo: Mapping[str, str], identity: Mapping[str, str]) -> dict[str, str]:
    metal = _holo_metal(holo)
    ligand_type = _clean(holo.get("ligand_type")) or "unknown"
    evidence = _merge_evidence(
        "tf_ligands: holo curado {} para {}; tipo={}; metal={}; "
        "fuente={}".format(
            _clean(holo.get("ligand")) or "n/d",
            _clean(holo.get("pocket_id")) or "sin bolsillo declarado",
            ligand_type, metal or "n/d", holo.get("source") or "tf_ligands"),
        "identidad={}; cobertura={}; join_curado={}; origen={}".format(
            identity.get("identity") or "n/d",
            identity.get("coverage") or "n/d",
            identity.get("curated_join_allowed") or "n/d",
            identity.get("source") or "n/d"),
        "holo_structure exige identidad estructura-proteina; no es "
        "afinidad ni union medida",
    )
    row = _base_row(genome, tf, protein_id)
    row.update({
        "pocket_id": _clean(holo.get("pocket_id")),
        "ligand": _clean(holo.get("ligand")),
        "ligand_type": ligand_type,
        "metal": metal,
        "source": _join_unique(["tf_ligands", identity.get("source")]),
        "evidence": evidence,
        "claim_level": "holo_structure",
        "status": "holo_structure",
    })
    return row


# ---------------------------------------------------------------------------
# Núcleo
# ---------------------------------------------------------------------------
def _module_config(values: Mapping[str, Any] | None) -> dict[str, Any]:
    allowed = set(MODULE.defaults())
    raw = {key: value for key, value in (values or {}).items()
           if key in allowed}
    return MODULE.config(raw)


def build(data_root: Path | str, genome: str,
          out_root: Path | str | None = None, *,
          include_no_data: bool = True,
          include_pocket_only: bool = True,
          include_consensus: bool = True,
          include_alpha_fill: bool = True,
          include_holo: bool = True,
          require_curated_join: bool = True,
          min_identity: float = 0.0) -> dict[str, Any]:
    """Construye las filas y el resumen sin escribir en disco.

    ``out_root`` es obligatorio: de ahí se leen ``effector_structure``,
    ``effector_consensus`` y ``pocket_catalog``. ``data_root`` aporta las
    tablas de metal, identidad, genes y el catálogo holo opcional.
    """
    genome = _text(genome)
    if not genome:
        raise ValueError("Falta el genoma.")
    if not _GENOME_RE.match(genome):
        raise ValueError(f"Nombre de genoma no válido: {genome!r}")
    data_root = Path(data_root)
    out_root = Path(out_root) if out_root is not None else None
    if out_root is None:
        raise FileNotFoundError(
            "Se necesita out_root para leer effector_structure, "
            "effector_consensus y pocket_catalog.")

    include_no_data = bool(include_no_data)
    include_pocket_only = bool(include_pocket_only)
    include_consensus = bool(include_consensus)
    include_alpha_fill = bool(include_alpha_fill)
    include_holo = bool(include_holo)
    require_curated_join = bool(require_curated_join)
    min_identity = float(min_identity or 0.0)

    es_path = out_root / EFFECTOR_STRUCTURE_DIR / genome \
        / EFFECTOR_STRUCTURE_TABLE
    if not es_path.is_file():
        raise FileNotFoundError(
            f"Falta {_path_text(es_path, out_root)}; ejecuta "
            f"effector_structure para {genome}.")
    consensus_path = out_root / CONSENSUS_DIR / genome / CONSENSUS_TABLE
    catalog_dir = out_root / POCKET_CATALOG_DIR / genome
    catalog_path = catalog_dir / POCKET_CATALOG_TABLE
    catalog_identity_path = catalog_dir / POCKET_CATALOG_IDENTITY
    genes_path = data_root / _genes_relpath(genome)
    tf_ligands_path = data_root / TF_LIGANDS

    es_rows_all = read_tsv(es_path)
    es_rows = [row for row in es_rows_all if _row_genome(row, genome)]
    consensus_rows_all = read_tsv(consensus_path)
    consensus_rows = [row for row in consensus_rows_all
                      if _row_genome(row, genome)]
    catalog_rows_all = read_tsv(catalog_path)
    catalog_rows = [row for row in catalog_rows_all
                    if _row_genome(row, genome)]
    catalog_identity_rows = read_tsv(catalog_identity_path)
    curated_rows = read_tsv(data_root / CURATED)
    predicted_rows = read_tsv(data_root / PREDICTED)
    identity_rows = read_tsv(data_root / IDENTITY)
    holo_rows_all = read_tsv(tf_ligands_path) if include_holo else []
    genes_rows = read_tsv(genes_path)

    # Índices de evidencia.
    curated_by: dict[tuple[str, str], Mapping[str, Any]] = {}
    for row in curated_rows:
        key = _pocket_key(row.get("accession"), row.get("pocket_rank"))
        if key:
            curated_by.setdefault(key, row)
    predicted_by: dict[tuple[str, str], list[Mapping[str, Any]]] = \
        defaultdict(list)
    for row in predicted_rows:
        key = _pocket_key(row.get("accession"), row.get("pocket_rank"))
        if key:
            predicted_by[key].append(row)
    catalog_by: dict[tuple[str, str], Mapping[str, Any]] = {}
    for row in catalog_rows:
        key = _pocket_key(row.get("accession"), row.get("pocket_rank"))
        if key:
            catalog_by.setdefault(key, row)

    catalog_by_accession, catalog_by_sequence = _identity_index(
        catalog_identity_rows)
    data_by_accession, data_by_sequence = _identity_index(identity_rows)
    consensus_index = _consensus_index(consensus_rows)
    holo_index = _holo_index(holo_rows_all, genome) if include_holo else {}
    genes_by_name, genes_by_id = _genes_index(genes_rows)

    # Pockets de effector_structure, deduplicados por TF × pocket_id.
    es_pockets: dict[str, dict[str, Mapping[str, Any]]] = defaultdict(dict)
    es_states: dict[str, list[Mapping[str, Any]]] = defaultdict(list)
    for row in es_rows:
        protein = _clean(row.get("protein_id"))
        tf = (_clean(row.get("tf")) or _clean(genes_by_id.get(protein))
              or protein)
        if not tf:
            continue
        key = tf.casefold()
        pocket_id = _clean(row.get("pocket_id"))
        if pocket_id:
            bucket = es_pockets[key]
            current = bucket.get(pocket_id)
            if (current is None
                    or ES_PRIORITY.get(_clean(row.get("status")), -1)
                    > ES_PRIORITY.get(_clean(current.get("status")), -1)):
                bucket[pocket_id] = row
        else:
            es_states[key].append(row)

    # TFs: unión de effector_structure, consenso con evidencia y holo.
    tf_meta: dict[str, dict[str, Any]] = {}
    tf_order: list[str] = []

    def register(tf: Any, protein_id: Any, source: str) -> str | None:
        display = _clean(tf)
        pid = _clean(protein_id)
        if not display and pid:
            display = _clean(genes_by_id.get(pid)) or pid
        if not display:
            return None
        key = display.casefold()
        entry = tf_meta.get(key)
        if entry is None:
            entry = {"tf": display, "protein_id": pid, "sources": []}
            tf_meta[key] = entry
            tf_order.append(key)
        else:
            if pid and not entry["protein_id"]:
                entry["protein_id"] = pid
            if not entry["tf"]:
                entry["tf"] = display
        if source and source not in entry["sources"]:
            entry["sources"].append(source)
        return key

    for row in es_rows:
        register(row.get("tf"), row.get("protein_id"), "effector_structure")
    for row in consensus_rows:
        if not (_clean(row.get("effector"))
                or _clean(row.get("claim_level"))
                or _clean(row.get("status")) in {"consensus", "conflict"}):
            continue
        register(row.get("tf"), "", "effector_consensus")
    for entries in holo_index.values():
        for holo in entries:
            register(holo.get("tf"), holo.get("protein_id"), "tf_ligands")
    for entry in tf_meta.values():
        if not entry["protein_id"]:
            entry["protein_id"] = _resolve_protein_id(
                entry["tf"], "", genes_by_name, genes_by_id)

    # Cobertura estructural: una fila no not_checked o un catálogo presente.
    es_statuses = {_clean(row.get("status")) for row in es_rows}
    structural_checked = (bool(es_rows)
                          and any(status and status != "not_checked"
                                  for status in es_statuses))
    if not structural_checked and catalog_path.is_file():
        structural_checked = True

    rows_with_score: list[tuple[dict[str, str], float]] = []
    downgraded = 0
    holo_degraded = 0
    consensus_without_pocket = 0

    for key in tf_order:
        meta = tf_meta[key]
        tf = meta["tf"]
        protein_id = meta["protein_id"]
        pockets = es_pockets.get(key, {})
        consensus_entries = consensus_index.get(key, [])
        holo_entries = holo_index.get(key, [])

        tf_rows: list[dict[str, str]] = []
        for pocket_id in sorted(pockets):
            es_row = pockets[pocket_id]
            accession, rank = _split_pocket_id(pocket_id)
            pocket_key = (_pocket_key(accession, rank)
                          if accession else None)
            catalog_row = catalog_by.get(pocket_key) if pocket_key else None
            curated_row = curated_by.get(pocket_key) if pocket_key else None
            predictions = (predicted_by.get(pocket_key, [])
                           if pocket_key else [])
            identity = _resolve_identity(
                es_row, accession=accession, protein_id=protein_id,
                genome=genome,
                catalog_by_accession=catalog_by_accession,
                catalog_by_sequence=catalog_by_sequence,
                data_by_accession=data_by_accession,
                data_by_sequence=data_by_sequence)
            row = _pocket_row(
                genome=genome, tf=tf, protein_id=protein_id,
                es_row=es_row, catalog_row=catalog_row,
                curated_row=curated_row, predictions=predictions,
                identity=identity, consensus=consensus_entries,
                include_consensus=include_consensus,
                include_alpha_fill=include_alpha_fill,
                require_curated_join=require_curated_join,
                min_identity=min_identity)
            if row["status"] == "pocket_only" and not include_pocket_only:
                continue
            if "degradado a metal_predicted" in row["evidence"]:
                downgraded += 1
            tf_rows.append(row)

        degraded_holo: list[str] = []
        for holo in holo_entries:
            identity = _holo_identity(
                holo, genome=genome,
                catalog_by_accession=catalog_by_accession,
                catalog_by_sequence=catalog_by_sequence,
                data_by_accession=data_by_accession,
                data_by_sequence=data_by_sequence)
            ok, reason = identity_status(
                identity, require_curated_join=require_curated_join,
                min_identity=min_identity)
            if not ok:
                holo_degraded += 1
                degraded_holo.append(
                    "tf_ligands: holo curado sin identidad utilizable "
                    f"({reason or 'sin dato'}); no se eleva a holo_structure")
                continue
            tf_rows.append(_holo_row(
                genome=genome, tf=tf, protein_id=protein_id,
                holo=holo, identity=identity))

        if tf_rows and degraded_holo:
            note = "; ".join(degraded_holo)
            for row in tf_rows:
                row["evidence"] = _merge_evidence(row["evidence"], note)

        if not tf_rows:
            if not include_no_data:
                continue
            status = "no_data" if structural_checked else "not_checked"
            evidence: list[str] = []
            for state_row in es_states.get(key, []):
                state_text = _clean(state_row.get("evidence"))
                if state_text:
                    evidence.append("effector_structure: " + state_text)
            evidence.extend(degraded_holo)
            if consensus_entries:
                summary = _consensus_summary(consensus_entries)
                if summary is not None:
                    evidence.append(
                        "efector_consensus: ligandos={}; tipos={}; claim={}; "
                        "status={}; conflict={} (sin bolsillo estructural; "
                        "no se eleva a ligand_candidate)".format(
                            summary["ligands"], summary["ligand_types"],
                            summary["claim_levels"] or "n/d",
                            summary["statuses"] or "n/d",
                            summary["conflict"]))
                if not pockets and not holo_entries:
                    consensus_without_pocket += 1
            if pockets:
                evidence.append(
                    "bolsillo(s) sin metal/ligando/efector y geometria "
                    "excluida; no se propone ligando")
            if status == "not_checked":
                evidence.append(
                    "genoma sin cobertura estructural comprobada; no se "
                    "comprobó (no es ausencia)")
            elif not evidence:
                evidence.append(
                    "sin bolsillo ni ligando en las fuentes consultadas; "
                    "no es ausencia de union")
            state_sources = ["effector_structure"]
            if catalog_path.is_file():
                state_sources.append("pocket_catalog")
            if consensus_entries:
                state_sources.append("effector_consensus")
            if holo_entries:
                state_sources.append("tf_ligands")
            tf_rows.append(_state_row(genome, tf, protein_id, status,
                                      evidence, state_sources))

        score = 0.0
        if pockets:
            scores = [_as_float(row.get("score")) or 0.0
                      for row in pockets.values()]
            score = max(scores) if scores else 0.0
        for row in tf_rows:
            rows_with_score.append((row, score))

    # Deduplicación por (tf, protein_id, pocket_id) y orden estable.
    merged: dict[tuple[str, str, str], dict[str, str]] = {}
    score_by_key: dict[tuple[str, str, str], float] = {}
    for row, score in rows_with_score:
        key = (row["tf"].casefold(), row["protein_id"], row["pocket_id"])
        score_by_key[key] = max(score_by_key.get(key, 0.0), score)
        current = merged.get(key)
        merged[key] = row if current is None else _merge_rows(current, row)
    rows = list(merged.values())
    rows.sort(key=lambda row: (
        row["tf"].casefold(), row["protein_id"],
        -CLAIM_PRIORITY.get(row["status"], -1),
        -score_by_key.get((row["tf"].casefold(), row["protein_id"],
                           row["pocket_id"]), 0.0),
        row["pocket_id"]))

    # Resumen y cobertura.
    by_status = Counter(row["status"] for row in rows)
    by_claim = Counter(row["claim_level"] for row in rows
                       if row["claim_level"])
    by_type = Counter(row["ligand_type"] for row in rows
                      if row["ligand_type"])
    tfs_by_status: dict[str, set[str]] = defaultdict(set)
    tfs_with_pocket: set[str] = set()
    tfs_with_ligand: set[str] = set()
    tfs_with_metal: set[str] = set()
    for row in rows:
        key = row["tf"].casefold()
        tfs_by_status[row["status"]].add(key)
        if row["pocket_id"]:
            tfs_with_pocket.add(key)
        if row["ligand"]:
            tfs_with_ligand.add(key)
        if row["metal"]:
            tfs_with_metal.add(key)
    n_tfs = len(tf_meta)

    def coverage(count: int) -> float:
        return round(count / n_tfs, 4) if n_tfs else 0.0

    warnings = [
        "Un bolsillo no es una union: geometria, prediccion, trasplante y "
        "co-ocurrencia con el consenso no demuestran union in vivo.",
        "ligand_candidate = bolsillo + efector de consenso; el consenso es "
        "de nivel TF y no se asigna a un bolsillo concreto.",
        "metal_curated exige identidad estructura-proteina; sin identidad el "
        "metal curado se degrada a metal_predicted.",
        "No hay gold universal de union TF-ligando: benchmark partial/"
        "no_gold, sin F1.",
    ]
    if not tf_ligands_path.is_file():
        warnings.append(
            "Sin data/reference/tf_ligands.tsv: no habra holo_structure; no "
            "es ausencia de holo.")
    if not (data_root / CURATED).is_file():
        warnings.append(
            f"Sin {CURATED.as_posix()}: no habra metal_curated.")
    if not (data_root / PREDICTED).is_file():
        warnings.append(
            f"Sin {PREDICTED.as_posix()}: no habra metal_predicted.")
    if (not (data_root / IDENTITY).is_file()
            and not catalog_identity_path.is_file()):
        warnings.append(
            "Sin tablas de identidad: el metal curado no se puede elevar.")
    if not consensus_path.is_file():
        warnings.append(
            "Sin effector_consensus: no habra ligand_candidate; los "
            "bolsillos quedan pocket_only.")
    if not catalog_path.is_file():
        warnings.append(
            "Sin pocket_catalog: no se leen ligandos crudos del catalogo; "
            "solo effector_structure/metal.")
    if holo_degraded:
        warnings.append(
            f"{holo_degraded} fila(s) de tf_ligands sin identidad; no se "
            "elevaron a holo_structure.")
    if consensus_without_pocket:
        warnings.append(
            f"{consensus_without_pocket} TF con efector de consenso y sin "
            "bolsillo; quedan no_data (no ligand_candidate).")
    if not structural_checked:
        warnings.append(
            "Sin cobertura estructural comprobada; los TF sin filas quedan "
            "not_checked, no no_data.")
    warnings = list(dict.fromkeys(warnings))

    inputs = {
        "effector_structure": {
            "path": _path_text(es_path, out_root),
            "present": True,
            "n_rows": len(es_rows_all),
            "n_genome": len(es_rows),
            "n_pockets": sum(len(value) for value in es_pockets.values()),
        },
        "effector_consensus": {
            "path": _path_text(consensus_path, out_root),
            "present": consensus_path.is_file(),
            "n_rows": len(consensus_rows_all),
            "n_genome": len(consensus_rows),
            "n_tfs_with_effector": len(consensus_index),
        },
        "pocket_catalog": {
            "path": _path_text(catalog_path, out_root),
            "present": catalog_path.is_file(),
            "n_rows": len(catalog_rows_all),
            "n_genome": len(catalog_rows),
        },
        "pocket_catalog_identity": {
            "path": _path_text(catalog_identity_path, out_root),
            "present": catalog_identity_path.is_file(),
            "n_rows": len(catalog_identity_rows),
        },
        "metal_curated": {
            "path": CURATED.as_posix(),
            "present": (data_root / CURATED).is_file(),
            "n_rows": len(curated_rows),
        },
        "metal_predictions": {
            "path": PREDICTED.as_posix(),
            "present": (data_root / PREDICTED).is_file(),
            "n_rows": len(predicted_rows),
        },
        "structure_identity": {
            "path": IDENTITY.as_posix(),
            "present": (data_root / IDENTITY).is_file(),
            "n_rows": len(identity_rows),
        },
        "tf_ligands": {
            "path": TF_LIGANDS.as_posix(),
            "present": tf_ligands_path.is_file(),
            "n_rows": len(holo_rows_all),
            "n_used": sum(len(value) for value in holo_index.values()),
        },
        "genes": {
            "path": _genes_relpath(genome).as_posix(),
            "present": genes_path.is_file(),
            "n_rows": len(genes_rows),
        },
    }

    summary = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "columns": list(CONTRACT_COLUMNS),
        "priority": list(STATES),
        "benchmark": {
            "status": "partial",
            "gold": False,
            "metric": "cobertura por estado y procedencia; sin F1",
            "note": "No hay gold universal de union TF-ligando in vivo; "
                    "solo se reporta cobertura y trazabilidad.",
        },
        "inputs": inputs,
        "n_rows": len(rows),
        "n_tfs": n_tfs,
        "n_tfs_with_pocket": len(tfs_with_pocket),
        "n_tfs_with_ligand": len(tfs_with_ligand),
        "n_tfs_with_metal": len(tfs_with_metal),
        "n_ligand_candidate": by_status.get("ligand_candidate", 0),
        "n_pocket_only": by_status.get("pocket_only", 0),
        "n_no_data": by_status.get("no_data", 0),
        "n_not_checked": by_status.get("not_checked", 0),
        "n_curated_downgraded": downgraded,
        "n_holo_degraded": holo_degraded,
        "n_consensus_without_pocket": consensus_without_pocket,
        "n_consensus_tfs": len(consensus_index),
        "by_status": dict(sorted(by_status.items())),
        "by_claim_level": dict(sorted(by_claim.items())),
        "by_ligand_type": dict(sorted(by_type.items())),
        "n_tfs_by_status": {key: len(value)
                            for key, value in sorted(tfs_by_status.items())},
        "coverage": {
            "tfs_with_pocket": coverage(len(tfs_with_pocket)),
            "tfs_with_ligand": coverage(len(tfs_with_ligand)),
            "tfs_with_metal": coverage(len(tfs_with_metal)),
            "tfs_holo_structure": coverage(
                len(tfs_by_status.get("holo_structure", set()))),
            "tfs_metal_curated": coverage(
                len(tfs_by_status.get("metal_curated", set()))),
            "tfs_metal_predicted": coverage(
                len(tfs_by_status.get("metal_predicted", set()))),
            "tfs_ligand_alpha_fill": coverage(
                len(tfs_by_status.get("ligand_alpha_fill", set()))),
            "tfs_ligand_candidate": coverage(
                len(tfs_by_status.get("ligand_candidate", set()))),
            "tfs_pocket_only": coverage(
                len(tfs_by_status.get("pocket_only", set()))),
            "tfs_no_data": coverage(
                len(tfs_by_status.get("no_data", set()))),
            "tfs_not_checked": coverage(
                len(tfs_by_status.get("not_checked", set()))),
        },
        "warnings": warnings,
    }
    return {"rows": rows, "summary": summary}


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    if not root.exists():
        return ModuleStatus(False, ("Falta data_root.",))
    detail = {
        "metal_curated": (root / CURATED).exists(),
        "metal_predictions": (root / PREDICTED).exists(),
        "structure_identity": (root / IDENTITY).exists(),
        "tf_ligands": (root / TF_LIGANDS).exists(),
        "out_dir": (root.parent / "out" / EFFECTOR_STRUCTURE_DIR).exists(),
    }
    reasons: list[str] = []
    if not detail["metal_curated"] and not detail["metal_predictions"]:
        reasons.append("Sin tablas de metal: no habra metal_curated/"
                       "metal_predicted.")
    if not detail["structure_identity"]:
        reasons.append("Sin structure_identity.tsv global: la identidad solo "
                       "puede venir de effector_structure/pocket_catalog.")
    if not detail["tf_ligands"]:
        reasons.append("Sin data/reference/tf_ligands.tsv: no habra "
                       "holo_structure.")
    return ModuleStatus(True, tuple(reasons), detail=detail)


@credit("SRC:p2rank", "SRC:fpocket", role="bolsillos")
@credit("SRC:metalpdb", "SRC:biolip3", "SRC:uniprot", "SRC:biometall", "SRC:lmetalsite", "SRC:alphafill", role="metal y ligandos")
@credit("SRC:regulondb", "SRC:prodoric", "SRC:foldseek", "SRC:enzymm", role="curaduría y homología")
def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    if isinstance(genome, Mapping):
        genome = str(genome.get("genome") or "")
    genome = _text(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False,
                            error="Selecciona un genoma.")
    cfg = _module_config(ctx.config)
    try:
        result = build(Path(ctx.data_root), genome, Path(ctx.out_root),
                       **cfg)
    except (FileNotFoundError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))
    outdir = Path(ctx.out_root) / MODULE_ID / genome
    table = outdir / "tf_ligand_edges.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(table, result["rows"])
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [table, summary_path]
    summary = result["summary"]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"table": table, "summary": summary_path},
        metrics={
            "n_rows": summary["n_rows"],
            "n_tfs": summary["n_tfs"],
            "n_holo_structure": summary["by_status"].get(
                "holo_structure", 0),
            "n_metal_curated": summary["by_status"].get("metal_curated", 0),
            "n_metal_predicted": summary["by_status"].get(
                "metal_predicted", 0),
            "n_ligand_alpha_fill": summary["by_status"].get(
                "ligand_alpha_fill", 0),
            "n_ligand_candidate": summary["by_status"].get(
                "ligand_candidate", 0),
            "n_pocket_only": summary["by_status"].get("pocket_only", 0),
            "n_no_data": summary["by_status"].get("no_data", 0),
            "n_not_checked": summary["by_status"].get("not_checked", 0),
        },
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba sintética, sin red y sin datos del proyecto."""
    with tempfile.TemporaryDirectory() as tmp:
        data = Path(tmp) / "data"
        out = Path(tmp) / "out"
        genome = "g1"

        def write(path: Path, text: str) -> None:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")

        write(out / EFFECTOR_STRUCTURE_DIR / genome
              / EFFECTOR_STRUCTURE_TABLE,
              "genome\ttf\tprotein_id\tpocket_id\tligand\tmetal\t"
              "metal_evidence_level\tpocket_score\tidentity\tcoverage\t"
              "structure_source\tevidence\tclaim_level\tstatus\n"
              "g1\ttf1\tp1\tA1:p1\t\t\tgeometry\t10\t1.0\t1.0\tafdb_k12\t"
              "geometria\tpocket_only\tpocket_only\n"
              "g1\ttf2\tp2\tA2:p1\t\t\tgeometry\t9\t1.0\t1.0\tafdb_k12\t"
              "geometria\tpocket_only\tpocket_only\n"
              "g1\ttf4\tp4\tA4:p1\t\t\tgeometry\t7\t1.0\t1.0\tafdb_k12\t"
              "geometria\tpocket_only\tpocket_only\n"
              "g1\ttf5\tp5\tA5:p1\t\t\tgeometry\t6\t1.0\t1.0\tafdb_k12\t"
              "geometria\tpocket_only\tpocket_only\n"
              "g1\ttf6\tp6\t\t\t\t\t\t\t\t\t\tno_data\n")
        write(out / CONSENSUS_DIR / genome / CONSENSUS_TABLE,
              "genome\ttf\teffector\teffector_type\tclaim_level\tstatus\t"
              "conflict\tsources\tn_sources\n"
              "g1\ttf1\tArabinose\tmetabolite\tcurated_reference\t"
              "consensus\tno\tPRODORIC\t1\n"
              "g1\ttf6\tX\tmetabolite\tcurated_reference\tconsensus\tno\t"
              "PRODORIC\t1\n")
        write(out / POCKET_CATALOG_DIR / genome / POCKET_CATALOG_TABLE,
              "accession\tgenome\tprotein_id\tpocket_rank\tscore\t"
              "probability\tresidues\tligand\tstatus\n"
              "A1\tg1\tp1\t1\t10\t0.5\tA_1 A_2\tnot_available\t"
              "pocket_only\n"
              "A2\tg1\tp2\t1\t9\t0.4\tA_3\tnot_available\tpocket_only\n"
              "A4\tg1\tp4\t1\t7\t0.3\tA_4\tnot_available\tpocket_only\n"
              "A5\tg1\tp5\t1\t6\t0.2\tA_5\tnot_available\tpocket_only\n")
        write(data / CURATED,
              "accession\tpocket_rank\tions\tmetal_residues\tsources\t"
              "n_metal_overlap\tn_sources\n"
              "A4\t1\tZn\tA_4\tuniprot\t2\t1\n")
        write(data / PREDICTED,
              "accession\tpocket_rank\tn_sites\ttool\n"
              "A5\t1\t2\tbiometall\n")
        write(data / IDENTITY,
              "accession\tsequence_id\tgenome\torigin\tidentity\tcoverage\t"
              "identity_class\tcurated_join_allowed\n"
              "A4\tp4\tg1\tself_folded_kaggle\t0.95\t0.90\tpositional\t"
              "True\n")
        write(data / _genes_relpath(genome),
              "genome\tgene_id\tgene_name\n"
              "g1\tp1\ttf1\ng1\tp2\ttf2\ng1\tp4\ttf4\ng1\tp5\ttf5\n"
              "g1\tp6\ttf6\n")

        result = build(data, genome, out)
        rows = {row["tf"]: row for row in result["rows"]}
        assert rows["tf1"]["status"] == "ligand_candidate", rows["tf1"]
        assert rows["tf1"]["ligand"] == "Arabinose"
        assert rows["tf1"]["ligand_type"] == "metabolite"
        assert rows["tf2"]["status"] == "pocket_only", rows["tf2"]
        assert rows["tf2"]["ligand"] == ""
        assert rows["tf4"]["status"] == "metal_curated", rows["tf4"]
        assert rows["tf4"]["metal"] == "Zn"
        assert rows["tf5"]["status"] == "metal_predicted", rows["tf5"]
        assert rows["tf6"]["status"] == "no_data", rows["tf6"]
        assert rows["tf6"]["claim_level"] == ""
        assert "no demuestra union in vivo" in rows["tf1"]["evidence"]
        assert result["summary"]["benchmark"]["status"] == "partial"
        assert result["summary"]["benchmark"]["gold"] is False
    return ("tf_ligand_evidence OK: holo/metal curado con identidad > "
            "prediccion > AlphaFill > consenso+bolsillo > geometria; "
            "pocket_only no se eleva y ligand_candidate no es union")


MODULE = Module(
    id=MODULE_ID,
    name="Evidencia de ligando TF",
    summary="Convierte bolsillos, metales, AlphaFill y consenso TF→efector en "
            "evidencia de ligando por TF, separando holo, metal curado, "
            "predicción, ligando estructural, candidato y geometría.",
    order=46,
    category="estructura",
    scope="catalog_species",
    modes=("species",),
    version=VERSION,
    consumes=("pockets", "metal_evidence", "structure_identity",
             "tf_candidates", "genes", "tf_effector_structure",
             "effector_consensus",),
    options=(
        Option("include_no_data", "Incluir TF sin evidencia", "bool", True,
               help="Emite no_data/not_checked para TF sin evidencia "
                    "estructural."),
        Option("include_pocket_only", "Incluir geometría sola", "bool", True,
               help="Emite pocket_only para bolsillos sin metal, ligando ni "
                    "efector de consenso; no los eleva."),
        Option("include_consensus", "Usar consenso TF→efector", "bool", True,
               help="Convierte bolsillo + efector de effector_consensus en "
                    "ligand_candidate; el consenso es de nivel TF."),
        Option("include_alpha_fill", "Usar ligando del bolsillo", "bool", True,
               help="Propone el ligando estructural/AlphaFill del bolsillo "
                    "como ligand_alpha_fill."),
        Option("include_holo", "Usar catálogo holo", "bool", True,
               help="Lee data/reference/tf_ligands.tsv si existe; sin él no "
                    "hay holo_structure."),
        Option("require_curated_join", "Exigir join curado permitido", "bool",
               True, advanced=True,
               help="Si la identidad trae curated_join_allowed=False, no se "
                    "eleva a holo_structure/metal_curated."),
        Option("min_identity", "Identidad mínima", "float", 0.0,
               min=0.0, max=1.0, step=0.01, advanced=True,
               help="Umbral en escala 0-1 para holo_structure/metal_curated; "
                    "0 desactiva el filtro."),
    ),
    docs="modules/tf_ligand_evidence/README.md",
    input_kind="genome",
    run_label="Construir evidencia de ligando TF",
    produces=("tf_ligand_evidence",),
    deliverable="tf_ligand_evidence",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee tablas)",
)

__all__ = [
    "CLAIM_PRIORITY", "CONTRACT_COLUMNS", "CURATED", "EFFECTOR_STRUCTURE_DIR",
    "EFFECTOR_STRUCTURE_TABLE", "IDENTITY", "MODULE", "MODULE_ID",
    "POCKET_CATALOG_DIR", "POCKET_CATALOG_TABLE", "PREDICTED", "STATES",
    "TF_LIGANDS", "VERSION", "build", "format_metals", "identity_status",
    "normalize_ligand_type", "parse_ligand_codes", "read_tsv", "run_fn",
    "selftest_fn", "status_fn", "write_tsv",
]
