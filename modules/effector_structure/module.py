"""Propone efectores metálicos o ligandos desde bolsillos y estructuras.

El módulo no mide unión, no hace docking y no ejecuta predictores: cruza la
lista local de candidatos a TF con los bolsillos del catálogo y con la
evidencia de metal/ligando ya calculada por MetalPDB/BioLiP/UniProt, BioMetAll,
LMetalSite y AlphaFill.

Prioridad explícita (mayor gana)::

    metal curado con identidad
    > BioMetAll / LMetalSite
    > AlphaFill (ligando estructural)
    > geometría del bolsillo

Un bolsillo no es una unión. ``curated_pocket`` es evidencia curada de un sitio
metálico en una estructura que se pudo mapear a la proteína; ``predicted_metal``
es una predicción geométrica; ``structural_candidate`` es un bolsillo con o sin
ligando trasplantado. Ninguno demuestra unión in vivo.

Estados
-------
``curated_pocket``
    Metal curado con identidad estructura↔secuencia (y join permitido si la
    tabla lo declara).
``predicted_metal``
    BioMetAll/LMetalSite, o metal curado cuyo mapeo no tiene identidad
    suficiente (se degrada y se explica en ``evidence``).
``structural_candidate``
    Bolsillo con ligando AlphaFill/estructural; no afirma metal.
``pocket_only``
    Solo geometría de bolsillo (p. ej. P2Rank), sin metal ni ligando
    declarados. No es ``predicted_metal``.
``no_data``
    Se comprobó la proteína y no tiene bolsillo (o ninguno con metal/ligando
    cuando la geometría está excluida).
``not_checked``
    El genoma no está en el catálogo de bolsillos: no es ausencia.

El catálogo nuevo ``out/pocket_catalog/<genoma>/pockets.tsv`` tiene prioridad
si existe (``use_pocket_catalog=True``). Es *cache-first*: el módulo solo lee
las tablas ya calculadas y nunca vuelve a correr P2Rank/fpocket.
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

MODULE_ID = "effector_structure"

#: Contrato exacto de la tabla de salida, en este orden.
CONTRACT_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "protein_id", "pocket_id", "ligand", "metal",
    "metal_evidence_level", "pocket_score", "identity", "coverage",
    "structure_source", "evidence", "claim_level", "status",
)

#: Estados admitidos. ``claim_level`` repite el estado cuando hay evidencia
#: estructural y queda vacío en ``no_data``/``not_checked``.
STATES: tuple[str, ...] = (
    "curated_pocket", "predicted_metal", "structural_candidate",
    "pocket_only", "no_data", "not_checked",
)
CLAIM_PRIORITY = {
    "curated_pocket": 4,
    "predicted_metal": 3,
    "structural_candidate": 2,
    "pocket_only": 1,
    "no_data": 1,
    "not_checked": 0,
}

#: Niveles de ``metal_evidence_level``. No son una probabilidad.
METAL_EVIDENCE_LEVELS: tuple[str, ...] = (
    "curated", "predicted", "alphafill", "ligand", "geometry", "",
)

#: Rutas relativas a ``data_root`` (normalmente ``<proyecto>/data``).
CURATED = Path("sigma/structures/pocket_metal_curated.tsv")
PREDICTED = Path("sigma/structures/pocket_metal_predictions_by_pocket.tsv")
CANDIDATES = Path("sigma/structures/pocket_candidates_enriched.tsv")
IDENTITY = Path("sigma/structures/structure_identity.tsv")
LMETALSITE = Path("sigma/structures/pocket_lmetalsite.tsv")
TF_DIR = Path("tf_candidates")
STRUCTURES_DIR = Path("structures")

#: Catálogo nuevo, cache-first. Relativo a ``out_root``:
#: ``out/pocket_catalog/<genoma>/pockets.tsv``.
POCKET_CATALOG_DIR = Path("pocket_catalog")
POCKET_CATALOG_TABLE = "pockets.tsv"
POCKET_CATALOG_IDENTITY = "structure_identity.tsv"

#: Ruta relativa a ``out_root`` (procedencia opcional, no evidencia).
CONSENSUS_DIR = Path("effector_consensus")
CONSENSUS_TABLE = "tf_effector_edges.tsv"

#: Códigos PDB de iones metálicos monoatómicos que se reconocen en AlphaFill.
#: El reconocimiento es por código, no por química: no valida el estado redox.
METAL_CODES = frozenset("""
LI BE NA MG AL K CA SC TI V CR MN FE CO NI CU ZN GA RB SR Y ZR NB MO TC RU
RH PD AG CD IN SN SB CS BA LA CE PR ND SM EU GD TB DY HO ER TM YB LU HF TA W
RE OS IR PT AU HG TL PB BI TH PA U
""".split())

#: Ligandos que no se proponen como efector.
IGNORED_LIGANDS = frozenset({"HOH", "WAT", "DOD"})

_NOISE = frozenset({
    "", "na", "n/a", "nan", "none", "null", "unknown", "not_available",
    "not available", "-", "--", "sin_dato", "no_data", "not_checked",
})
_TRUE = frozenset({"true", "yes", "1", "y", "t", "si", "sí"})
_FALSE = frozenset({"false", "no", "0", "n", "f"})
_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_LIGAND_RE = re.compile(r"^\s*([A-Za-z0-9]{1,5})\s*(?:\(([^()]*)\))?\s*$")
_ION_RE = re.compile(r"^([A-Za-z]{1,2})(?:\s*\d*[+-]?)?$")


# ---------------------------------------------------------------------------
# Utilidades de texto y TSV
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    """Texto de una celda, sin tabs/saltos ni espacios repetidos."""
    return " ".join(
        str(value or "").replace("\t", " ").replace("\n", " ")
        .replace("\r", " ").split())


def _clean(value: Any) -> str:
    """Como ``_text`` pero convierte centinelas en cadena vacía."""
    text = _text(value)
    return "" if text.casefold() in _NOISE else text


def _norm_rank(value: Any) -> str:
    text = _text(value)
    try:
        return str(int(float(text)))
    except (TypeError, ValueError):
        return text


def _as_int(value: Any) -> int:
    try:
        return int(float(_text(value)))
    except (TypeError, ValueError):
        return 0


def _as_float(value: Any, default: float = 0.0) -> float:
    try:
        return float(_text(value))
    except (TypeError, ValueError):
        return default


def _is_true(value: Any) -> bool:
    return _text(value).casefold() in _TRUE


def _is_false(value: Any) -> bool:
    return _text(value).casefold() in _FALSE


def _split_multi(value: Any) -> list[str]:
    return [part.strip() for part in re.split(r"[;,]", _text(value))
            if part.strip()]


def _join_unique(values: Iterable[Any], sep: str = ";") -> str:
    seen: list[str] = []
    for value in values:
        text = _text(value)
        if text and text not in seen:
            seen.append(text)
    return sep.join(seen)


def _pick(row: Mapping[str, Any], *keys: str) -> str:
    """Primer valor no vacío de ``row`` entre varios nombres de columna."""
    for key in keys:
        value = _clean(row.get(key))
        if value:
            return value
    return ""


def _protein_keys(value: Any) -> list[str]:
    """Variantes de un ``protein_id`` para tolerar prefijos de genoma.

    El catálogo y ``tf_candidates.tsv`` usan el mismo id, pero algunos paneles
    lo escriben como ``<genoma>|<id>`` o ``<genoma>:<id>``. Se prueban la forma
    literal y los sufijos, sin inventar correspondencias.
    """
    raw = _clean(value)
    if not raw:
        return []
    keys = [raw]
    if "|" in raw:
        keys.append(raw.rsplit("|", 1)[-1].strip())
    if ":" in raw:
        keys.append(raw.rsplit(":", 1)[-1].strip())
    return [key for key in dict.fromkeys(keys) if key]


def _catalog_candidate(row: Mapping[str, Any]) -> dict[str, str]:
    """Normaliza una fila de ``pocket_catalog`` al esquema interno.

    No agrega metal ni ligando: solo copia lo que la tabla declara. ``score``
    puede venir como ``score`` (catálogo nuevo) o ``p2rank_score``.
    """
    accession = _pick(row, "accession", "uniprot", "uniprot_accession",
                      "acc", "structure").upper()
    rank = _pick(row, "pocket_rank", "p2rank_rank", "rank")
    if not rank:
        named = _pick(row, "p2rank_pocket", "pocket_id", "pocket")
        match = re.search(r"(?:pocket|p)\s*_?(\d+)$", named, re.IGNORECASE)
        if match:
            rank = match.group(1)
    return {
        "accession": accession,
        "genome": _pick(row, "genome", "genome_id"),
        "protein_id": _pick(row, "protein_id", "sequence_id", "protein",
                            "gene_id"),
        "pocket_rank": rank,
        "score": _pick(row, "score", "p2rank_score"),
        "probability": _pick(row, "probability", "p2rank_probability"),
        "residues": _pick(row, "residues", "residue_ids"),
        "ligand": _pick(row, "ligand", "ligands"),
        "evidence": _pick(row, "evidence"),
        "status": _pick(row, "status"),
        "pocket_type": _pick(row, "pocket_type", "type"),
        "tier": _pick(row, "tier"),
        "catalog": "pocket_catalog",
    }


def _candidate_index(
        rows: Iterable[Mapping[str, Any]],
) -> tuple[dict[str, list[dict[str, str]]],
           dict[str, set[str]]]:
    """Índice por ``protein_id`` literal y alias únicos de prefijo."""
    by_protein: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        protein_id = _clean(row.get("protein_id"))
        if protein_id:
            by_protein[protein_id].append(dict(row))
    aliases: dict[str, set[str]] = defaultdict(set)
    for protein_id in by_protein:
        for alias in _protein_keys(protein_id)[1:]:
            aliases[alias].add(protein_id)
    return dict(by_protein), dict(aliases)


def _pockets_for(
        by_protein: Mapping[str, list[dict[str, str]]],
        aliases: Mapping[str, set[str]], protein_id: str,
) -> list[dict[str, str]]:
    """Bolsillos del TF, probando el id literal y alias no ambiguos."""
    for key in _protein_keys(protein_id):
        if key in by_protein:
            return list(by_protein[key])
        candidates = aliases.get(key, set())
        if len(candidates) == 1:
            return list(by_protein[next(iter(candidates))])
    return []


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV; devuelve ``[]`` si el archivo no existe."""
    path = Path(path)
    if not path.exists():
        return []
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return [row for row in csv.DictReader(fh, delimiter="\t")
                if any(_text(value) for value in row.values())]


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]]) -> None:
    """Escribe el contrato exacto; crea el directorio si falta."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(CONTRACT_COLUMNS),
                                delimiter="\t", lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "")
                             for column in CONTRACT_COLUMNS})


def _pocket_id(accession: str, rank: str) -> str:
    accession = _clean(accession)
    rank = _norm_rank(rank)
    if accession and rank:
        return f"{accession}:p{rank}"
    if accession:
        return accession
    return f"p{rank}" if rank else ""


def _element(code: str) -> str:
    """Normaliza un ion: ``ZN``/``zn``/``Zn2+`` → ``Zn``."""
    text = _text(code)
    match = _ION_RE.match(text)
    if match:
        letters = match.group(1)
        return letters[:1].upper() + letters[1:].lower()
    return text


def _format_metals(value: Any) -> str:
    """Lista de metales normalizados, sin duplicados y en orden estable."""
    tokens = (value if isinstance(value, (list, tuple, set))
              else _split_multi(value))
    metals: list[str] = []
    for token in tokens:
        code = _text(token).split("(")[0].strip()
        # "NA" es sodio en un campo químico y "n/a" en un campo de texto:
        # se conserva si es un código metálico conocido.
        if not code or (code.casefold() in _NOISE
                        and code.upper() not in METAL_CODES):
            continue
        metals.append(_element(code))
    return _join_unique(metals)


def _parse_ligands(value: Any) -> list[str]:
    """Códigos de ligando de una cadena AlphaFill (``ZN(1ABC);POA(2DEF)``)."""
    codes: list[str] = []
    for token in _split_multi(value):
        match = _LIGAND_RE.match(token)
        if not match:
            continue
        code = match.group(1).upper()
        if code in IGNORED_LIGANDS:
            continue
        if code.casefold() in _NOISE and code.upper() not in METAL_CODES:
            continue
        if code not in codes:
            codes.append(code)
    return codes


# ---------------------------------------------------------------------------
# Índices de evidencia
# ---------------------------------------------------------------------------
def _curated_metal(row: Mapping[str, Any] | None) -> bool:
    """True si la fila curada declara un sitio metálico, no solo un bolsillo."""
    if not row:
        return False
    return bool(
        _format_metals(row.get("ions"))
        or _as_int(row.get("n_metal_overlap")) > 0
        or _clean(row.get("metal_residues"))
    )


def _identity_index(rows: Iterable[Mapping[str, Any]]) -> dict[tuple[str, ...], dict]:
    """Índice por accession, (accession,genoma) y (accession,genoma,proteína)."""
    index: dict[tuple[str, ...], dict] = {}
    for row in rows:
        accession = _clean(row.get("accession")).upper()
        if not accession:
            continue
        genome = _clean(row.get("genome"))
        protein_id = _pick(row, "sequence_id", "protein_id", "protein",
                           "gene_id")
        index.setdefault((accession, genome, protein_id), dict(row))
        if genome:
            index.setdefault((accession, genome), dict(row))
        index.setdefault((accession,), dict(row))
    return index


def _identity_for(index: Mapping[tuple[str, ...], dict], accession: str,
                  genome: str, protein_id: str) -> dict:
    accession = _clean(accession).upper()
    for key in ((accession, genome, protein_id), (accession, genome),
                (accession,)):
        if key in index:
            return dict(index[key])
    return {}


def _prediction_info(preds: Iterable[Mapping[str, Any]],
                     lmetalsite: Mapping[str, Any] | None) -> dict[str, Any]:
    """Resume BioMetAll/LMetalSite sin inventar el ion que no declaran."""
    tools: list[str] = []
    metals: list[str] = []
    details: list[str] = []
    n_sites = 0
    for row in preds:
        sites = _as_int(row.get("n_sites"))
        tool = _clean(row.get("tool")) or "metal_predictor"
        if sites > 0:
            n_sites += sites
            tools.append(tool)
            details.append(f"{tool}:n_sites={sites}")
        row_metals = _text(row.get("metals") or row.get("ions"))
        if row_metals:
            metals.extend(_split_multi(row_metals))
    lmetalsite = lmetalsite or {}
    if _is_true(lmetalsite.get("has_lmetalsite_site")):
        already = "lmetalsite" in tools
        tools.append("lmetalsite")
        if not already:
            n_sites += max(1, _as_int(lmetalsite.get("n_lmetalsite_residues")))
        metals.extend(_split_multi(lmetalsite.get("lmetalsite_metals")))
        details.append(
            "lmetalsite:residuos={};metales={};prob={}".format(
                _clean(lmetalsite.get("n_lmetalsite_residues")) or "n/d",
                _text(lmetalsite.get("lmetalsite_metals")) or "n/d",
                _clean(lmetalsite.get("lmetalsite_max_prob")) or "n/d"))
    tools = [tool for tool in dict.fromkeys(tools) if tool]
    return {
        "has_site": bool(tools),
        "tools": _join_unique(tools),
        "level": "predicted",
        "metals": _format_metals(metals),
        "n_sites": n_sites,
        "details": "; ".join(details),
    }


def _alphafill_info(row: Mapping[str, Any]) -> dict[str, Any] | None:
    """Ligando estructural de AlphaFill/catálogo, si la fila lo trae."""
    raw = _text(row.get("ligand"))
    codes = _parse_ligands(raw)
    if not codes:
        return None
    evidence = _text(row.get("evidence")).casefold()
    status = _text(row.get("status")).casefold()
    alpha = "alphafill" in evidence or status == "pocket_ligand"
    metals = [code for code in codes if code.upper() in METAL_CODES]
    return {
        "codes": codes,
        "raw": raw,
        "metals": metals,
        "level": "alphafill" if alpha else "ligand",
    }


def _structure_source(accession: str, identity: Mapping[str, Any],
                      structures_root: Path) -> str:
    """Procedencia de la estructura; no es un nivel de evidencia."""
    accession = _clean(accession)
    parts: list[str] = []
    origin = _clean(identity.get("origin") or identity.get("source"))
    if origin:
        parts.append(origin)
    if accession and structures_root:
        checks = (
            (structures_root / "p2rank" / f"{accession}.pdb_predictions.csv",
             "p2rank_local"),
            (structures_root / "afdb" / f"{accession}.pdb", "afdb_local"),
        )
        for path, label in checks:
            if path.exists():
                parts.append(label)
    if not parts and accession:
        parts.append("catalog_structure")
    return _join_unique(parts)


def _identity_status(identity: Mapping[str, Any], *, require_identity: bool,
                     require_curated_join: bool,
                     min_identity: float) -> tuple[bool, str]:
    """Decide si la identidad permite sostener ``curated_pocket``."""
    value = _clean(identity.get("identity"))
    if not value:
        return (not require_identity, "sin identidad estructura-secuencia")
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        numeric = None
    if numeric is not None and numeric <= 0:
        return (False, f"identidad {value} no utilizable")
    if min_identity > 0 and _as_float(value, -1.0) < min_identity:
        return (False, f"identidad {value} < min_identity {min_identity}")
    if require_curated_join:
        flag = _clean(identity.get("curated_join_allowed"))
        if flag and _is_false(flag):
            return (False, "curated_join_allowed=False")
    return (True, "")


# ---------------------------------------------------------------------------
# Construcción de filas
# ---------------------------------------------------------------------------
def _base_row(genome: str, tf: str, protein_id: str) -> dict[str, str]:
    row = {column: "" for column in CONTRACT_COLUMNS}
    row.update({"genome": genome, "tf": tf, "protein_id": protein_id})
    return row


def _catalog_note(candidate: Mapping[str, Any], path: Path | None) -> str:
    """Procedencia del catálogo nuevo; no agrega metal ni ligando."""
    parts = ["pocket_catalog"]
    if path is not None:
        parts.append(path.as_posix())
    probability = _clean(candidate.get("probability"))
    if probability:
        parts.append(f"probability={probability}")
    residues = _text(candidate.get("residues")).split()
    if residues:
        parts.append(f"residuos={len(residues)}")
    status = _clean(candidate.get("status"))
    if status:
        parts.append(f"status_catalogo={status}")
    return ": ".join([parts[0], "; ".join(parts[1:])]) if len(parts) > 1 \
        else parts[0]


def _pocket_row(*, genome: str, tf: str, protein_id: str,
                candidate: Mapping[str, Any],
                curated: Mapping[str, Any] | None,
                preds: Iterable[Mapping[str, Any]],
                lmetalsite: Mapping[str, Any] | None,
                identity: Mapping[str, Any],
                structures_root: Path,
                include_geometry: bool,
                include_alphafill: bool,
                require_identity: bool,
                require_curated_join: bool,
                min_identity: float,
                catalog_note: str = "") -> dict[str, str] | None:
    accession = _clean(candidate.get("accession"))
    rank = _norm_rank(candidate.get("pocket_rank"))
    pocket_id = _pocket_id(accession, rank)
    curated = curated or {}
    curated_metal = _curated_metal(curated)
    curated_ions = _format_metals(curated.get("ions"))
    pred_info = _prediction_info(preds, lmetalsite)
    alpha = _alphafill_info(candidate) if include_alphafill else None

    identity_ok, identity_reason = _identity_status(
        identity, require_identity=require_identity,
        require_curated_join=require_curated_join,
        min_identity=min_identity)

    if curated_metal and identity_ok:
        status, level = "curated_pocket", "curated"
    elif curated_metal:
        status, level = "predicted_metal", "predicted"
    elif pred_info["has_site"]:
        status, level = "predicted_metal", pred_info["level"]
    elif alpha is not None:
        status, level = "structural_candidate", alpha["level"]
    elif include_geometry:
        # Solo geometría: no es metal predicho ni ligando.
        status, level = "pocket_only", "geometry"
    else:
        return None

    metal = ""
    ligand = ""
    if curated_metal:
        metal = curated_ions or pred_info["metals"]
        ligand = metal
    elif pred_info["has_site"]:
        metal = pred_info["metals"]
        ligand = metal
    elif alpha is not None:
        metal = _format_metals(alpha["metals"])
        ligand = _join_unique(alpha["codes"])

    evidence: list[str] = []
    if catalog_note:
        evidence.append(catalog_note)
    if curated_metal:
        evidence.append(
            "metal curado: iones={}; residuos={}; fuentes={}; overlap={}; "
            "n_sources={}".format(
                curated_ions or "n/d",
                _clean(curated.get("metal_residues")) or "n/d",
                _clean(curated.get("sources")) or "n/d",
                _clean(curated.get("n_metal_overlap")) or "0",
                _clean(curated.get("n_sources")) or "n/d"))
        if not identity_ok:
            evidence.append(
                "metal curado sin identidad utilizable ({}): degradado a "
                "predicted_metal".format(identity_reason or "sin dato"))
    if pred_info["has_site"]:
        evidence.append(
            "prediccion {}: n_sites={}; metales={}".format(
                pred_info["tools"] or "n/d", pred_info["n_sites"],
                pred_info["metals"] or "no declarado"))
        if pred_info["details"]:
            evidence.append(pred_info["details"])
    if alpha is not None:
        evidence.append(
            "ligando estructural {}: {} (trasplante de estructura homologa; "
            "no es union medida)".format(alpha["level"],
                                         _join_unique(alpha["codes"])))
    if level == "geometry":
        evidence.append(
            "geometria: p2rank score={}; sin metal ni ligando".format(
                _clean(candidate.get("score")) or "n/d"))
    if identity:
        evidence.append(
            "identidad={}; cobertura={}; clase={}; join_curado={}".format(
                _clean(identity.get("identity")) or "n/d",
                _clean(identity.get("coverage")) or "n/d",
                _clean(identity.get("identity_class")) or "n/d",
                _clean(identity.get("curated_join_allowed")) or "n/d"))
    evidence.append("no demuestra union in vivo")

    row = _base_row(genome, tf, protein_id)
    row.update({
        "pocket_id": pocket_id,
        "ligand": ligand,
        "metal": metal,
        "metal_evidence_level": level,
        "pocket_score": _clean(candidate.get("score")),
        "identity": _clean(identity.get("identity")),
        "coverage": _clean(identity.get("coverage")),
        "structure_source": _structure_source(accession, identity,
                                              structures_root),
        "evidence": "; ".join(part for part in evidence if part),
        "claim_level": status,
        "status": status,
    })
    return row


def _state_row(genome: str, tf: str, protein_id: str, status: str,
               evidence: str) -> dict[str, str]:
    row = _base_row(genome, tf, protein_id)
    row.update({"evidence": evidence, "status": status,
                "claim_level": "" if status in {"no_data", "not_checked"}
                else status})
    return row


# ---------------------------------------------------------------------------
# Núcleo
# ---------------------------------------------------------------------------
def _module_config(values: Mapping[str, Any] | None) -> dict[str, Any]:
    allowed = set(MODULE.defaults())
    raw = {key: value for key, value in (values or {}).items()
           if key in allowed}
    return MODULE.config(raw)


def build(data_root: Path | str, genome: str, out_root: Path | str | None = None,
          *, use_pocket_catalog: bool = True,
          include_no_data: bool = True, include_unknown_tf: bool = False,
          include_geometry: bool = True, include_alphafill: bool = True,
          require_identity: bool = True, require_curated_join: bool = True,
          min_identity: float = 0.0) -> dict[str, Any]:
    """Construye las filas y el resumen sin escribir en disco.

    ``out_root`` se usa para leer el catálogo nuevo
    ``out/pocket_catalog/<genoma>/pockets.tsv`` y su
    ``structure_identity.tsv``. Si no existe, se cae al catálogo antiguo de
    ``data/sigma/structures/``. También se usa para declarar la procedencia de
    un ``effector_consensus`` existente, que no es evidencia estructural.
    """
    genome = _text(genome)
    if not genome:
        raise ValueError("Falta el genoma.")
    if not _GENOME_RE.match(genome):
        raise ValueError(f"Nombre de genoma no válido: {genome!r}")
    use_pocket_catalog = bool(use_pocket_catalog)
    include_no_data = bool(include_no_data)
    include_unknown_tf = bool(include_unknown_tf)
    include_geometry = bool(include_geometry)
    include_alphafill = bool(include_alphafill)
    require_identity = bool(require_identity)
    require_curated_join = bool(require_curated_join)
    min_identity = float(min_identity or 0.0)
    data_root = Path(data_root)
    out_root = Path(out_root) if out_root is not None else None

    tf_path = data_root / TF_DIR / genome / "tf_candidates.tsv"
    if not tf_path.exists():
        raise FileNotFoundError(f"Falta {TF_DIR}/{genome}/tf_candidates.tsv "
                                f"en {data_root}.")

    # Catálogo nuevo cache-first (out/pocket_catalog/<genoma>/...).
    catalog_dir = (out_root / POCKET_CATALOG_DIR / genome
                   if out_root is not None else None)
    catalog_path = (catalog_dir / POCKET_CATALOG_TABLE
                    if catalog_dir is not None else None)
    catalog_identity_path = (catalog_dir / POCKET_CATALOG_IDENTITY
                             if catalog_dir is not None else None)
    catalog_available = bool(catalog_path is not None and catalog_path.is_file())
    catalog_present = bool(catalog_available and use_pocket_catalog)
    catalog_rows_all: list[dict[str, str]] = []
    catalog_skipped = 0
    catalog_used = False
    if catalog_present:
        catalog_rows_all = read_tsv(catalog_path)
        candidates = []
        for row in catalog_rows_all:
            row_genome = _clean(row.get("genome"))
            if row_genome and row_genome != genome:
                catalog_skipped += 1
                continue
            candidates.append(_catalog_candidate(row))
        catalog_used = True
        candidates_path = catalog_path
        genome_candidates = candidates
        # Un archivo con cabecera pero sin filas sí declara cobertura; un
        # archivo con filas solo de otro genoma no.
        genome_covered = bool(genome_candidates) or catalog_skipped == 0
    else:
        candidates_path = data_root / CANDIDATES
        if not candidates_path.exists():
            raise FileNotFoundError(f"Falta {CANDIDATES} en {data_root}.")
        candidates = read_tsv(candidates_path)
        genome_candidates = [row for row in candidates
                             if _clean(row.get("genome")) == genome]
        genome_covered = bool(genome_candidates)

    curated_rows = read_tsv(data_root / CURATED)
    predicted_rows = read_tsv(data_root / PREDICTED)
    lmetalsite_rows = read_tsv(data_root / LMETALSITE)
    tf_rows = read_tsv(tf_path)
    structures_root = data_root / STRUCTURES_DIR

    # Identidad: la del catálogo nuevo si existe; si no, la global antigua.
    identity_path = data_root / IDENTITY
    identity_source = "sigma_structures"
    if catalog_used and catalog_identity_path is not None \
            and catalog_identity_path.is_file():
        identity_path = catalog_identity_path
        identity_source = "pocket_catalog"
    elif catalog_used and identity_path.exists():
        identity_source = "sigma_structures_fallback"
    identity_rows = read_tsv(identity_path)

    # Índices de evidencia por (accession, pocket_rank).
    curated_by: dict[tuple[str, str], dict[str, str]] = {}
    for row in curated_rows:
        key = (_clean(row.get("accession")).upper(),
               _norm_rank(row.get("pocket_rank")))
        if key[0]:
            curated_by.setdefault(key, row)
    predicted_by: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in predicted_rows:
        key = (_clean(row.get("accession")).upper(),
               _norm_rank(row.get("pocket_rank")))
        if key[0]:
            predicted_by[key].append(row)
    lmetalsite_by: dict[tuple[str, str], dict[str, str]] = {}
    for row in lmetalsite_rows:
        key = (_clean(row.get("accession")).upper(),
               _norm_rank(row.get("pocket_rank")))
        if key[0]:
            lmetalsite_by.setdefault(key, row)
    identity_by = _identity_index(identity_rows)

    # Pockets del genoma y TFs locales.
    cand_by_protein, cand_aliases = _candidate_index(genome_candidates)
    catalog_label = (POCKET_CATALOG_DIR / genome / POCKET_CATALOG_TABLE
                     if catalog_used else None)

    tf_flag_by_protein: dict[str, str] = {}
    selected: list[dict[str, str]] = []
    seen_proteins: set[str] = set()
    for row in tf_rows:
        flag = _text(row.get("tf_candidate")).casefold()
        protein_id = _clean(row.get("protein_id"))
        if protein_id:
            tf_flag_by_protein.setdefault(protein_id, flag)
        if flag and flag not in {"yes", "true", "1", "y", "candidate"}:
            if not (include_unknown_tf and flag == "unknown"):
                continue
        if not protein_id or protein_id in seen_proteins:
            continue
        seen_proteins.add(protein_id)
        gene = _clean(row.get("gene"))
        selected.append({"tf": gene or protein_id, "protein_id": protein_id})

    rows: list[dict[str, str]] = []
    linked_keys: set[tuple[str, str]] = set()
    linked_accessions: set[str] = set()
    tfs_with_pocket: set[str] = set()
    tfs_with_metal: set[str] = set()
    tfs_with_ligand: set[str] = set()
    state_catalog_note = ("pocket_catalog: no se recalcularon pockets; "
                          if catalog_used else "")
    for tf_info in selected:
        tf = tf_info["tf"]
        protein_id = tf_info["protein_id"]
        pockets = _pockets_for(cand_by_protein, cand_aliases, protein_id)
        tf_rows_out: list[dict[str, str]] = []
        seen_pockets: set[tuple[str, str]] = set()
        for candidate in pockets:
            accession = _clean(candidate.get("accession"))
            rank = _norm_rank(candidate.get("pocket_rank"))
            key = (accession.upper(), rank)
            if key in seen_pockets:
                continue
            seen_pockets.add(key)
            if accession:
                linked_accessions.add(accession.upper())
                linked_keys.add(key)
            identity = _identity_for(identity_by, accession, genome,
                                     protein_id)
            row = _pocket_row(
                genome=genome, tf=tf, protein_id=protein_id,
                candidate=candidate,
                curated=curated_by.get(key),
                preds=predicted_by.get(key, []),
                lmetalsite=lmetalsite_by.get(key),
                identity=identity,
                structures_root=structures_root,
                include_geometry=bool(include_geometry),
                include_alphafill=bool(include_alphafill),
                require_identity=bool(require_identity),
                require_curated_join=bool(require_curated_join),
                min_identity=float(min_identity or 0.0),
                catalog_note=(_catalog_note(candidate, catalog_label)
                              if catalog_used else ""),
            )
            if row is not None:
                tf_rows_out.append(row)

        if tf_rows_out:
            rows.extend(tf_rows_out)
            tf_key = (tf.casefold(), protein_id)
            if any(row["pocket_id"] for row in tf_rows_out):
                tfs_with_pocket.add(tf_key)
            if any(row["status"] in {"curated_pocket", "predicted_metal"}
                   for row in tf_rows_out):
                tfs_with_metal.add(tf_key)
            if any(row["ligand"] for row in tf_rows_out):
                tfs_with_ligand.add(tf_key)
        elif include_no_data:
            if not genome_covered:
                rows.append(_state_row(
                    genome, tf, protein_id, "not_checked",
                    state_catalog_note +
                    "genoma sin bolsillos en el catalogo; no se comprobo "
                    "(no es ausencia)"))
            elif pockets:
                rows.append(_state_row(
                    genome, tf, protein_id, "no_data",
                    state_catalog_note +
                    "bolsillo(s) sin metal/ligando y geometria excluida; "
                    "no se propone efector"))
            else:
                rows.append(_state_row(
                    genome, tf, protein_id, "no_data",
                    state_catalog_note +
                    "la proteina no tiene bolsillo en el catalogo; no es "
                    "ausencia de union"))

    rows.sort(key=lambda row: (
        row["tf"].casefold(), row["protein_id"],
        -CLAIM_PRIORITY.get(row["status"], -1),
        -_as_float(row["pocket_score"]), row["pocket_id"]))

    # Resumen y procedencia.
    by_status = Counter(row["status"] for row in rows)
    by_claim = Counter(row["claim_level"] for row in rows if row["claim_level"])
    by_level = Counter(row["metal_evidence_level"] for row in rows
                       if row["metal_evidence_level"])
    tfs_by_status: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for row in rows:
        tfs_by_status[row["status"]].add(
            (row["tf"].casefold(), row["protein_id"]))
    n_tfs = len(selected)
    n_curated_metal = sum(1 for key in linked_keys
                          if _curated_metal(curated_by.get(key)))
    n_curated_upgraded = sum(1 for row in rows
                             if row["metal_evidence_level"] == "curated")
    n_curated_downgraded = sum(
        1 for row in rows
        if "degradado a predicted_metal" in row["evidence"])
    n_geometry = sum(1 for row in rows
                     if row["metal_evidence_level"] == "geometry")
    n_alphafill = sum(1 for row in rows
                      if row["metal_evidence_level"] in {"alphafill", "ligand"})
    n_predicted = sum(1 for row in rows
                      if row["status"] == "predicted_metal")
    n_pockets_linked = len(linked_keys)

    selected_pids = {info["protein_id"] for info in selected}
    n_non_tf = sum(
        1 for row in genome_candidates
        if _clean(row.get("protein_id")) not in selected_pids
        and tf_flag_by_protein.get(_clean(row.get("protein_id")))
        != "unknown")
    n_unknown_tf = sum(
        1 for row in genome_candidates
        if _clean(row.get("protein_id")) not in selected_pids
        and tf_flag_by_protein.get(_clean(row.get("protein_id")))
        == "unknown")

    warnings: list[str] = [
        "Un bolsillo no es una union: geometria, prediccion y ligando "
        "trasplantado no demuestran union in vivo.",
        "curated_pocket exige identidad estructura-secuencia; no es una "
        "medicion de afinidad.",
        "predicted_metal es una prediccion (BioMetAll/LMetalSite), no una "
        "observacion del ion.",
        "AlphaFill trasplanta ligandos de estructuras homologas; el ligando "
        "propuesto no confirma la union.",
        "No hay gold universal de union TF-ligando: el benchmark es "
        "partial/no_gold y no se reporta F1.",
    ]
    for label, path in (("curada", CURATED), ("predicha", PREDICTED)):
        if not (data_root / path).exists():
            warnings.append(f"Sin tabla {label} ({path}); las filas afectadas "
                            "quedan sin ese nivel de evidencia.")
    if not identity_path.exists():
        warnings.append(
            f"Sin tabla de identidad ({identity_path.name}); las filas "
            "afectadas quedan sin identidad/cobertura.")
    if catalog_used:
        warnings.append(
            f"pocket_catalog cache-first: {len(genome_candidates)} bolsillo(s) "
            f"de {POCKET_CATALOG_DIR / genome / POCKET_CATALOG_TABLE}; no se "
            "recalcularon pockets.")
        if not (catalog_identity_path is not None
                and catalog_identity_path.is_file()):
            warnings.append(
                "pocket_catalog sin structure_identity.tsv propio; la "
                "identidad viene del catálogo antiguo o queda vacía.")
        if not genome_candidates:
            warnings.append(
                f"{genome} no tiene filas en pocket_catalog: sus TF quedan "
                "no_data, no not_checked.")
    elif catalog_available and not use_pocket_catalog:
        warnings.append(
            "pocket_catalog existe pero use_pocket_catalog=False; se usó el "
            "catálogo antiguo.")
    if not genome_covered:
        fallback = (POCKET_CATALOG_DIR / genome / POCKET_CATALOG_TABLE
                    if catalog_available else CANDIDATES)
        warnings.append(
            f"{genome} no tiene bolsillos en {fallback}: sus TF quedan "
            "not_checked, no no_data.")
    if n_curated_downgraded:
        warnings.append(
            f"{n_curated_downgraded} fila(s) con metal curado sin identidad "
            "utilizable se degradaron a predicted_metal.")
    if not selected:
        warnings.append(
            "No hay TF locales en tf_candidates.tsv; la tabla queda vacia. "
            "No se inventan filas.")

    consensus_path = None
    consensus_rows: list[dict[str, str]] = []
    if out_root is not None:
        consensus_path = out_root / CONSENSUS_DIR / genome / CONSENSUS_TABLE
        consensus_rows = read_tsv(consensus_path)
    selected_tfs = {info["tf"].casefold() for info in selected}
    consensus_matched = sum(
        1 for row in consensus_rows
        if _clean(row.get("tf")).casefold() in selected_tfs)
    consensus_input = {
        "path": str(consensus_path) if consensus_path else "",
        "present": bool(consensus_path and consensus_path.exists()),
        "n_rows": len(consensus_rows),
        "n_tfs_matched": consensus_matched,
        "note": ("solo procedencia: no se usa como evidencia estructural ni "
                 "cambia claim_level"),
    }
    if consensus_input["present"]:
        warnings.append(
            "effector_consensus existe y se declara, pero no se usa como "
            "evidencia estructural.")

    def ratio(count: int) -> float:
        return round(count / n_tfs, 4) if n_tfs else 0.0

    summary: dict[str, Any] = {
        "module": MODULE_ID,
        "genome": genome,
        "catalog": {
            "mode": "pocket_catalog" if catalog_used else "sigma_structures",
            "requested": use_pocket_catalog,
            "present": catalog_present,
            "available": catalog_available,
            "cache_first": True,
            "n_rows": len(catalog_rows_all),
            "identity_source": identity_source if catalog_used else "",
        },
        "columns": list(CONTRACT_COLUMNS),
        "benchmark": {
            "status": "partial",
            "gold": False,
            "metric": "cobertura por estado y procedencia; sin F1",
            "note": ("No hay gold universal de union TF-ligando in vivo; "
                     "solo se reporta cobertura y trazabilidad."),
        },
        "n_rows": len(rows),
        "n_tfs": n_tfs,
        "n_tfs_selected": n_tfs,
        "n_tfs_with_pocket": len(tfs_with_pocket),
        "n_tfs_with_metal": len(tfs_with_metal),
        "n_tfs_with_ligand": len(tfs_with_ligand),
        "n_pockets_linked": n_pockets_linked,
        "n_candidate_rows": (len(catalog_rows_all) if catalog_used
                             else len(candidates)),
        "n_candidate_rows_genome": len(genome_candidates),
        "n_candidate_rows_non_tf": n_non_tf,
        "n_candidate_rows_unknown_tf": n_unknown_tf,
        "n_curated_metal_linked": n_curated_metal,
        "n_curated_upgraded": n_curated_upgraded,
        "n_curated_downgraded": n_curated_downgraded,
        "n_predicted_rows": n_predicted,
        "n_alphafill_rows": n_alphafill,
        "n_geometry_rows": n_geometry,
        "by_status": dict(sorted(by_status.items())),
        "by_claim_level": dict(sorted(by_claim.items())),
        "by_metal_evidence_level": dict(sorted(by_level.items())),
        "n_tfs_by_status": {key: len(value) for key, value
                            in sorted(tfs_by_status.items())},
        "coverage": {
            "tfs_with_pocket": ratio(len(tfs_with_pocket)),
            "tfs_with_metal": ratio(len(tfs_with_metal)),
            "tfs_with_ligand": ratio(len(tfs_with_ligand)),
            "tfs_curated_pocket": ratio(len(tfs_by_status["curated_pocket"])),
            "tfs_predicted_metal": ratio(len(tfs_by_status["predicted_metal"])),
            "tfs_structural_candidate": ratio(
                len(tfs_by_status["structural_candidate"])),
            "tfs_pocket_only": ratio(len(tfs_by_status["pocket_only"])),
            "tfs_no_data": ratio(len(tfs_by_status["no_data"])),
            "tfs_not_checked": ratio(len(tfs_by_status["not_checked"])),
        },
        "inputs": {
            "candidates": {
                "path": (str(POCKET_CATALOG_DIR / genome / POCKET_CATALOG_TABLE)
                         if catalog_used else str(CANDIDATES)),
                "source": ("pocket_catalog" if catalog_used
                           else "sigma_structures"),
                "present": True,
                "n_rows": (len(catalog_rows_all) if catalog_used
                           else len(candidates)),
                "n_used": len(genome_candidates),
            },
            "pocket_catalog": {
                "path": str(POCKET_CATALOG_DIR / genome / POCKET_CATALOG_TABLE),
                "present": catalog_present,
                "available": catalog_available,
                "requested": use_pocket_catalog,
                "n_rows": len(catalog_rows_all),
                "n_used": len(genome_candidates),
                "n_skipped_other_genome": catalog_skipped,
                "identity_path": str(POCKET_CATALOG_DIR / genome
                                     / POCKET_CATALOG_IDENTITY),
                "identity_present": bool(
                    catalog_identity_path is not None
                    and catalog_identity_path.is_file()),
                "identity_source": identity_source if catalog_used else "",
                "note": ("cache-first: solo se leen tablas ya calculadas; no "
                         "se ejecutan P2Rank/fpocket"),
            },
            "curated": {
                "path": str(CURATED),
                "present": (data_root / CURATED).exists(),
                "n_rows": len(curated_rows), "n_used": n_curated_metal,
            },
            "predicted": {
                "path": str(PREDICTED),
                "present": (data_root / PREDICTED).exists(),
                "n_rows": len(predicted_rows),
                "n_used": sum(1 for key in linked_keys
                              if predicted_by.get(key)),
            },
            "lmetalsite": {
                "path": str(LMETALSITE),
                "present": (data_root / LMETALSITE).exists(),
                "n_rows": len(lmetalsite_rows),
                "n_used": sum(1 for key in linked_keys
                              if lmetalsite_by.get(key)),
            },
            "identity": {
                "path": (str(POCKET_CATALOG_DIR / genome
                             / POCKET_CATALOG_IDENTITY)
                         if identity_source == "pocket_catalog"
                         else str(IDENTITY)),
                "source": identity_source,
                "present": identity_path.exists(),
                "n_rows": len(identity_rows),
                "n_used": sum(1 for accession in linked_accessions
                              if (accession,) in identity_by),
            },
            "tf_candidates": {
                "path": str(TF_DIR / genome / "tf_candidates.tsv"),
                "present": True, "n_rows": len(tf_rows), "n_used": n_tfs,
            },
            "structures": {
                "path": str(STRUCTURES_DIR),
                "present": structures_root.exists(),
                "n_rows": 0, "n_used": 0,
            },
            "consensus": consensus_input,
        },
        "rules": [
            "prioridad: metal curado con identidad > BioMetAll/LMetalSite > "
            "AlphaFill > geometria",
            "un bolsillo, una prediccion o un ligando trasplantado no "
            "demuestran union in vivo",
            "curated_pocket exige identidad y, si la tabla lo declara, "
            "curated_join_allowed",
            "no_data = se comprobo y no hay bolsillo/evidencia; "
            "not_checked = falto cobertura del genoma",
            "pocket_only = solo geometria; no es predicted_metal ni implica "
            "metal/ligando",
            "identity/coverage se copian de structure_identity.tsv en escala "
            "0-1; vacio significa sin dato, no cero",
            "pocket_catalog tiene prioridad sobre sigma/structures; es "
            "cache-first y no se recalculan pockets",
        ],
        "limits": [
            "Cobertura de bolsillos del catalogo, no de todos los genomas.",
            "El metal curado con identidad es escaso; la mayoria de filas "
            "son prediccion o geometria.",
            "AlphaFill, BioMetAll y LMetalSite tienen coberturas y licencias "
            "distintas; no se redistribuyen sus modelos.",
            "No se ejecutan P2Rank, BioMetAll, LMetalSite, fpocket ni docking: "
            "solo se leen tablas precalculadas.",
            "pocket_catalog solo cubre los genomas que ya tienen estructura y "
            "pockets en caché; no se infiere cobertura del proteoma completo.",
            "Un bolsillo puede ser interfaz, cavidad o artefacto.",
        ],
        "warnings": warnings,
    }
    return {"rows": rows, "summary": summary}


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    missing = [str(path) for path in (CANDIDATES, TF_DIR)
               if not (root / path).exists()]
    if missing:
        return ModuleStatus(False, tuple(
            f"Falta {path}." for path in missing))
    detail = {
        "candidates": str(root / CANDIDATES),
        "tf_candidates": str(root / TF_DIR),
        "curated": (root / CURATED).exists(),
        "predicted": (root / PREDICTED).exists(),
        "identity": (root / IDENTITY).exists(),
        "lmetalsite": (root / LMETALSITE).exists(),
        "structures": (root / STRUCTURES_DIR).exists(),
    }
    warnings = []
    if not detail["curated"]:
        warnings.append("Sin metales curados: no habra curated_pocket.")
    if not detail["predicted"]:
        warnings.append("Sin predicciones: no habra predicted_metal.")
    return ModuleStatus(True, tuple(warnings), detail=detail)


@credit("SRC:p2rank", "SRC:fpocket", "SRC:metalpdb", "SRC:biolip3", "SRC:uniprot", "SRC:biometall", "SRC:lmetalsite", role="bolsillos y evidencia")
@credit("SRC:alphafill", "SRC:foldseek", "SRC:enzymm", role="ligandos, homología y catálisis")
def run_fn(ctx: RunContext, genome: str = "") -> ModuleResult:
    if isinstance(genome, Mapping):
        genome = str(genome.get("genome") or "")
    genome = _text(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False,
                            error="Selecciona un genoma para el modo especie.")
    cfg = _module_config(ctx.config)
    try:
        result = build(Path(ctx.data_root), genome, Path(ctx.out_root), **cfg)
    except (FileNotFoundError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))
    outdir = Path(ctx.out_root) / MODULE_ID / genome
    table = outdir / "tf_effector_structure.tsv"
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
            "n_curated_pocket": summary["by_status"].get("curated_pocket", 0),
            "n_predicted_metal": summary["by_status"].get("predicted_metal", 0),
            "n_structural_candidate": summary["by_status"].get(
                "structural_candidate", 0),
            "n_pocket_only": summary["by_status"].get("pocket_only", 0),
            "n_no_data": summary["by_status"].get("no_data", 0),
            "n_not_checked": summary["by_status"].get("not_checked", 0),
        },
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba sintética, sin red y sin datos del proyecto."""
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp) / "data"
        out = Path(tmp) / "out"
        genome = "g1"

        def write(path: Path, text: str) -> None:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")

        write(root / CANDIDATES,
              "accession\tgenome\tprotein_id\tpocket_rank\tscore\tligand\t"
              "evidence\tstatus\n"
              "A1\tg1\tp1\t1\t50\tnot_available\tp2rank\tpocket_only\n"
              "A2\tg1\tp2\t1\t40\tnot_available\tp2rank\tpocket_only\n"
              "A9\tg1\tp9\t1\t30\tnot_available\tp2rank\tpocket_only\n")
        write(root / CURATED,
              "accession\tpocket_rank\tions\tmetal_residues\tsources\t"
              "n_metal_overlap\tn_sources\n"
              "A1\t1\tZn\tA_1 A_2\tuniprot\t2\t1\n"
              "A2\t1\tMg\tA_3\tuniprot\t1\t1\n")
        write(root / PREDICTED,
              "accession\tpocket_rank\tn_sites\ttool\nA2\t1\t1\tbiometall\n")
        write(root / IDENTITY,
              "accession\tsequence_id\tgenome\torigin\tidentity\tcoverage\t"
              "identity_class\tcurated_join_allowed\n"
              "A1\tp1\tg1\tself_folded_kaggle\t0.95\t0.90\tpositional\tTrue\n")
        write(root / TF_DIR / genome / "tf_candidates.tsv",
              "genome\tprotein_id\tgene\ttf_candidate\n"
              "g1\tp1\ttf1\tyes\ng1\tp2\ttf2\tyes\n"
              "g1\tp3\ttf3\tyes\ng1\tp9\tnon_tf\tno\n")
        result = build(root, genome, out)
        rows = {row["tf"]: row for row in result["rows"]}
        assert rows["tf1"]["status"] == "curated_pocket", rows["tf1"]
        assert rows["tf1"]["metal"] == "Zn"
        assert rows["tf1"]["claim_level"] == "curated_pocket"
        assert rows["tf2"]["status"] == "predicted_metal", rows["tf2"]
        assert rows["tf2"]["metal_evidence_level"] == "predicted"
        assert rows["tf3"]["status"] == "no_data"
        assert "non_tf" not in rows
        assert result["summary"]["benchmark"]["status"] == "partial"
        assert result["summary"]["benchmark"]["gold"] is False

        # Catálogo nuevo: pockets.tsv + structure_identity.tsv propios.
        catalog = out / POCKET_CATALOG_DIR / genome
        write(catalog / POCKET_CATALOG_TABLE,
              "accession\tgenome\tprotein_id\tpocket_rank\tscore\t"
              "probability\tresidues\tligand\tevidence\tstatus\n"
              "A7\tg1\tp1\t1\t12.0\t0.90\tA_1 A_2\tnot_available\t"
              "p2rank\tpocket_only\n"
              "A8\tg1\tp2\t1\t8.0\t0.70\tA_3\tnot_available\t"
              "p2rank\tpocket_only\n")
        write(catalog / POCKET_CATALOG_IDENTITY,
              "accession\tgenome\tprotein_id\tidentity\tcoverage\t"
              "curated_join_allowed\tsource\tevidence\n"
              "A7\tg1\tp1\t1.0\t1.0\tyes\tafdb_k12\taccession_gene_exact\n"
              "A8\tg1\tp2\t1.0\t1.0\tyes\tafdb_k12\taccession_gene_exact\n")
        catalog_result = build(root, genome, out)
        catalog_rows = {row["tf"]: row for row in catalog_result["rows"]}
        assert catalog_rows["tf1"]["status"] == "pocket_only"
        assert catalog_rows["tf1"]["metal"] == ""
        assert catalog_rows["tf1"]["ligand"] == ""
        assert "pocket_catalog" in catalog_rows["tf1"]["evidence"]
        assert catalog_rows["tf1"]["identity"] == "1.0"
        assert catalog_rows["tf2"]["status"] == "pocket_only"
        assert catalog_rows["tf3"]["status"] == "no_data"
        assert catalog_result["summary"]["catalog"]["mode"] == "pocket_catalog"
    return ("effector_structure OK: curado con identidad > prediccion > "
            "geometria; pocket_only no es metal; catalogo cache-first y sin "
            "gold")


MODULE = Module(
    id=MODULE_ID,
    name="Estructura de efectores",
    summary="Propone ligandos/metales por TF desde bolsillos y estructuras, "
            "separando metal curado, predicción, AlphaFill y geometría.",
    order=45,
    category="estructura",
    scope="catalog_species",
    modes=("species",),
    version="0.2.0",
    consumes=("pockets", "metal_evidence", "structure_identity",
              "tf_candidates"),
    options=(
        Option("use_pocket_catalog", "Preferir pocket_catalog", "bool", True,
               help="Lee out/pocket_catalog/<genoma>/pockets.tsv y su "
                    "structure_identity.tsv si existen, sin recalcular "
                    "pockets; si faltan, usa data/sigma/structures/."),
        Option("include_no_data", "Incluir TF sin bolsillo", "bool", True,
               help="Emite una fila no_data/not_checked para cada TF sin "
                    "bolsillo o sin cobertura."),
        Option("include_unknown_tf", "Incluir TF unknown", "bool", False,
               help="Incluye candidatos con tf_candidate=unknown además de "
                    "los yes."),
        Option("include_geometry", "Incluir geometría sin ligando", "bool", True,
               help="Emite pocket_only para bolsillos sin metal ni ligando; "
                    "son hipótesis, no uniones ni predicted_metal."),
        Option("include_alphafill", "Usar ligandos AlphaFill", "bool", True,
               help="Propone ligandos trasplantados como structural_candidate."),
        Option("require_identity", "Exigir identidad para curado", "bool", True,
               help="Sin identidad estructura↔secuencia, un metal curado se "
                    "degrada a predicted_metal."),
        Option("require_curated_join", "Exigir join curado permitido", "bool",
               True, advanced=True,
               help="Si structure_identity.tsv trae curated_join_allowed=False, "
                    "no se eleva a curated_pocket."),
        Option("min_identity", "Identidad mínima", "float", 0.0,
               min=0.0, max=1.0, step=0.01, advanced=True,
               help="Umbral en escala 0-1; 0 desactiva el filtro."),
    ),
    docs="modules/effector_structure/README.md",
    input_kind="genome",
    run_label="Proponer efectores estructurales",
    produces=("tf_effector_structure",),
    deliverable="tf_effector_structure",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee tablas)",
)

__all__ = [
    "CLAIM_PRIORITY", "CONTRACT_COLUMNS", "METAL_EVIDENCE_LEVELS", "MODULE",
    "MODULE_ID", "POCKET_CATALOG_DIR", "POCKET_CATALOG_IDENTITY",
    "POCKET_CATALOG_TABLE", "STATES", "build", "read_tsv", "run_fn",
    "selftest_fn", "status_fn", "write_tsv",
]
