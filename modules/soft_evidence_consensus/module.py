"""Consenso de evidencia suave: transporte, motivo, ligando, prior y signo.

El módulo **no descubre** ninguna de esas evidencias: lee tablas ya calculadas
por otros módulos y las integra en un score ponderado y en un estado
explícitamente acotado. Las reglas centrales son:

- Los pesos están documentados y suman 1.0; el score se normaliza entre los
  canales realmente presentes (no se suman ceros ausentes).
- El ``claim_level`` nunca pasa de ``supported_candidate``. No existe
  ``closed``: una suma de evidencias suaves no cierra un ciclo.
- ``documented`` no cuenta como evidencia independiente. ``curated_evidence``
  y ``independent_evidence`` se publican separados y el estado
  ``supported_candidate`` exige al menos dos canales independientes.
- ``pocket_only`` es geometría: no suma como ligando.
- Los conflictos se conservan en la columna ``conflict`` y en ``reasons``; no
  se borra la evidencia que discrepa.
- ``cycles.tsv`` solo aporta contexto; jamás convierte una fila en cierre.

Las entradas son opcionales. Si no hay ninguna tabla, la salida es una tabla
vacía con cabecera y un ``summary.json`` que lo declara; no se inventan filas.
"""
from __future__ import annotations

import csv
import json
import math
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "soft_evidence_consensus"
VERSION = "0.1.0"

#: Contrato exacto de ``soft_evidence_edges.tsv``, en este orden.
OUTPUT_COLUMNS: tuple[str, ...] = (
    "genome", "subject", "edge_type", "source", "evidence_type",
    "soft_score", "independent_evidence", "curated_evidence", "conflict",
    "claim_level", "status", "reasons",
)

#: Pesos documentados. Suman exactamente 1.0.
WEIGHTS: dict[str, float] = {
    "transport": 0.20,
    "motif": 0.20,
    "ligand": 0.20,
    "functional_prior": 0.25,
    "sign": 0.15,
}
EVIDENCE_ORDER: tuple[str, ...] = (
    "transport", "motif", "ligand", "functional_prior", "sign",
)
WEIGHT_SUM = round(sum(WEIGHTS.values()), 10)

#: Umbral mínimo del score normalizado para ``supported_candidate``.
MIN_SUPPORTED_SCORE = 0.55
#: Canales independientes mínimos. Un ``documented`` no cuenta.
MIN_INDEPENDENT_CHANNELS = 2

CLAIM_SUPPORTED = "supported_candidate"
CLAIM_INSUFFICIENT = "insufficient"
CLAIM_LEVELS: tuple[str, ...] = (CLAIM_SUPPORTED, CLAIM_INSUFFICIENT)
#: ``status`` no inventa estados: coincide con el claim acotado.
STATUSES: tuple[str, ...] = CLAIM_LEVELS

#: Estados de entrada que no aportan evidencia.
NON_EVIDENCE_STATUSES = frozenset({
    "no_data", "not_checked", "missing", "sin_dato", "no_evidence",
    "not_available", "na", "n/a", "none", "",
    # ``holo_ligand_evidence`` usa no_ligand. En cambio ``no_effector`` y
    # ``binding_only`` de ``sign_normalization`` pueden conservar sign_target;
    # se dejan pasar y el parser descarta los signos desconocidos.
    "no_ligand",
})

POCKET_ONLY = "pocket_only"

#: Score neutro cuando una tabla no trae columna numérica. No es probabilidad.
DEFAULT_TRANSPORT_SCORE = 0.50
DEFAULT_MOTIF_SCORE = 0.50
DEFAULT_LIGAND_SCORE = 0.60
DEFAULT_FUNCTIONAL_SCORE = 0.50
DEFAULT_SIGN_SCORE = 0.50

#: Score por estado de ligando cuando no hay columna ``score``.
LIGAND_STATUS_SCORE: dict[str, float] = {
    "holo_structure": 1.00,
    "holo_ligand": 1.00,
    "metal_curated": 0.95,
    "curated": 0.90,
    "documented": 0.90,
    "metal_predicted": 0.80,
    "ligand_alpha_fill": 0.75,
    "ligand_candidate": 0.65,
    "ligand": 0.60,
    "supported": 0.60,
}
DEFAULT_LIGAND_STATUS = "ligand_candidate"
DEFAULT_HOLO_STATUS = "holo_structure"

#: ``claim_level``/``status`` que significan curación/documentación. No son
#: evidencia independiente.
CURATED_VALUES = frozenset({
    "documented", "curated", "curated_reference", "holo_structure",
    "holo_ligand", "metal_curated", "database_curated", "reference",
})

#: Entradas opcionales y su ruta relativa a ``out/``.
INPUT_SPECS: dict[str, tuple[str, str]] = {
    "transport": ("transport_inference", "transport_inference.tsv"),
    "motif": ("motif_tf_assignment", "motif_tf_assignment.tsv"),
    "ligand": ("tf_ligand_evidence", "tf_ligand_edges.tsv"),
    "functional_prior": ("functional_prior", "functional_prior.tsv"),
    "holo_ligand": ("holo_ligand_evidence", "holo_ligand_evidence.tsv"),
    "sign": ("sign_normalization", "tf_sign_normalization.tsv"),
    "cycles": ("regulatory_cycles", "cycles.tsv"),
}

#: Columnas mínimas esperadas (se aceptan alias; esto documenta el contrato).
INPUT_COLUMNS: dict[str, tuple[str, ...]] = {
    "transport": ("genome", "gene", "protein_id", "metabolite", "direction",
                  "score", "source", "evidence", "claim_level", "status"),
    "motif": ("genome", "motif_class", "tf", "score", "evidence",
              "claim_level", "status"),
    "ligand": ("genome", "tf", "protein_id", "pocket_id", "ligand",
               "ligand_type", "metal", "source", "evidence", "claim_level",
               "status"),
    "functional_prior": ("genome", "tf", "score", "function", "sign",
                         "source", "evidence", "claim_level", "status",
                         "conflict"),
    "holo_ligand": ("genome", "tf", "ligand", "source", "evidence",
                    "claim_level", "status", "score"),
    "sign": ("genome", "tf", "sign_target", "sign_effector",
             "sign_semantics", "score", "source", "evidence", "claim_level",
             "status", "conflict"),
    "cycles": ("genome", "cycle_id", "cycle_type", "tf", "n_missing",
               "missing", "sign_product", "claim_level", "status"),
}

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_SPLIT_RE = re.compile(r"[;|]")
_NUMBER_RE = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")
_CONFLICT_RE = re.compile(
    r"(?:^|[;\s])conflict\s*[=:]\s*(yes|true|1|si|sí)\b", re.IGNORECASE)
_STATUS_CONFLICT_RE = re.compile(
    r"status\s*[=:]\s*conflict\b", re.IGNORECASE)
_BASE_RE = re.compile(r"^(?:l|d|dl|ld)-")
_NOISE_VALUES = frozenset({
    "unknown", "none", "null", "na", "n/a", "-", "?", "sin_dato",
    "not_checked", "no_data",
})

#: Alias conservadores de metabolitos. No se eliminan estereoisómeros.
METABOLITE_ALIASES: dict[str, str] = {
    "fe2+": "fe2", "fe(2+)": "fe2", "fe(ii)": "fe2", "iron(2+)": "fe2",
    "iron (ii)": "fe2", "iron(ii)": "fe2",
    "fe3+": "fe3", "fe(3+)": "fe3", "fe(iii)": "fe3", "iron(3+)": "fe3",
    "iron (iii)": "fe3", "iron(iii)": "fe3",
    "camp": "camp", "cyclic-amp": "camp", "cyclic amp": "camp",
    "cyclicamp": "camp", "3',5'-cyclic amp": "camp",
    "3,5-cyclic amp": "camp", "adenosine 3',5'-cyclic monophosphate": "camp",
    "o2": "o2", "oxygen": "o2", "molecular oxygen": "o2", "dioxygen": "o2",
}

_SIGN_MAP = {
    "+": "+", "activated": "+", "activation": "+", "activador": "+",
    "activa": "+", "positive": "+", "up": "+", "induce": "+", "induces": "+",
    "-": "-", "repressed": "-", "repression": "-", "represor": "-",
    "reprime": "-", "negative": "-", "down": "-", "inhibit": "-",
    "inhibits": "-", "inhibe": "-",
    "bend": "bend", "dual": "dual", "unknown": "unknown", "": "",
}
_DIRECTION_MAP = {
    "import": "import", "import_candidate": "import", "uptake": "import",
    "in": "import", "influx": "import",
    "export": "export", "export_candidate": "export", "efflux": "export",
    "out": "export", "outflux": "export",
    "unknown": "unknown", "": "unknown",
}


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    return str(value or "").strip()


def _first(row: Mapping[str, Any], *keys: str) -> str:
    for key in keys:
        value = _text(row.get(key))
        if value:
            return value
    return ""


def _split_list(value: Any) -> list[str]:
    text = _text(value)
    if not text:
        return []
    return [part.strip() for part in _SPLIT_RE.split(text) if part.strip()]


def _unique(values: Iterable[Any]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        text = _text(value)
        if text and text not in seen:
            seen.add(text)
            out.append(text)
    return out


def _dedupe(values: Iterable[Any]) -> list[str]:
    return _unique(values)


def _safe_value(value: Any) -> str:
    """Evita tabuladores, saltos de línea y separadores dentro de un valor."""
    return re.sub(r"[\t\r\n;]+", "|", _text(value)).strip(" |")


def _reason(key: str, value: Any) -> str:
    return f"{key}={_safe_value(value)}"


def _clamp(value: float) -> float:
    return max(0.0, min(1.0, float(value)))


def _score(value: Any, default: float | None = None) -> float | None:
    """Convierte un score 0–1. Acepta ``0,65`` y texto con el número."""
    text = _text(value).replace(",", ".")
    if not text:
        return default
    try:
        number = float(text)
    except ValueError:
        match = _NUMBER_RE.search(text)
        if not match:
            return default
        number = float(match.group())
    if math.isnan(number):
        return default
    return _clamp(number)


def _int_value(value: Any, default: int = 0) -> int:
    text = _text(value)
    if not text:
        return default
    try:
        return int(float(text.replace(",", ".")))
    except ValueError:
        match = _NUMBER_RE.search(text)
        return int(float(match.group())) if match else default


def _truthy(value: Any) -> bool:
    return _text(value).casefold() in {
        "1", "true", "yes", "y", "si", "sí", "conflict", "conflicto",
    }


def _option_bool(value: Any, default: bool = True) -> bool:
    if isinstance(value, bool):
        return value
    text = _text(value).casefold()
    if not text:
        return default
    return text not in {"0", "false", "no", "off", "n"}


def _norm_sign(value: Any) -> str:
    text = _text(value).casefold()
    return _SIGN_MAP.get(text, text)


def _norm_direction(value: Any) -> str:
    text = _text(value).casefold()
    return _DIRECTION_MAP.get(text, text or "unknown")


def _norm_key(value: Any) -> str:
    return " ".join(_text(value).casefold().split())


def _metabolite_key(value: Any) -> str:
    text = _text(value).casefold()
    text = text.replace("–", "-").replace("—", "-").replace("_", " ")
    text = " ".join(text.split()).strip(" .,")
    text = re.sub(r"\s*([+\-])\s*", r"\1", text)
    if not text:
        return ""
    return METABOLITE_ALIASES.get(text, text)


def _base_key(value: Any) -> str:
    key = _metabolite_key(value)
    return _BASE_RE.sub("", key)


def _source_label(module: str, row: Mapping[str, Any]) -> str:
    """Fuente legible: módulo + etiquetas cortas; descarta rutas largas."""
    parts = [module]
    for value in _split_list(_first(row, "source", "sources",
                                   "source_module")):
        if (value and "/" not in value and "\\" not in value
                and len(value) <= 80
                and value.casefold() not in {"nan", "none", "null"}):
            parts.append(value)
    return ";".join(_unique(parts))


def _is_curated(row: Mapping[str, Any]) -> bool:
    """``documented``/``curated`` no es evidencia independiente."""
    claim = _first(row, "claim_level", "claim", "evidence_level").casefold()
    status = _first(row, "status", "state").casefold()
    source = _first(row, "source", "sources", "source_module").casefold()
    if claim in CURATED_VALUES or status in CURATED_VALUES:
        return True
    return "documented" in source or "curated" in source


def _row_conflict(row: Mapping[str, Any]) -> bool:
    for key in ("status", "state", "claim_level", "claim"):
        if "conflict" in _text(row.get(key)).casefold():
            return True
    # Si la tabla publica ``conflict``, esa decisión manda. No se resucita un
    # ``conflict=yes`` que una normalización aguas arriba ya resolvió.
    explicit = [key for key in ("conflict", "conflicts", "has_conflict")
                if key in row and _text(row.get(key))]
    if explicit:
        return any(_truthy(row.get(key)) for key in explicit)
    detail = " ".join([_text(row.get("evidence")), _text(row.get("details")),
                       _text(row.get("reasons"))])
    return bool(_CONFLICT_RE.search(detail) or _STATUS_CONFLICT_RE.search(detail))


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV tolerante a BOM, líneas vacías y columnas faltantes."""
    path = Path(path)
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return [row for row in csv.DictReader(fh, delimiter="\t")
                if any(_text(value) for value in row.values())]


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              columns: tuple[str, ...] = OUTPUT_COLUMNS) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


def _valid_genome(genome: str) -> str:
    value = _text(genome)
    if not value or not _GENOME_RE.match(value) or ".." in value:
        raise ValueError(f"genoma inválido: {genome!r}")
    return value


def _input_path(out_root: Path, genome: str, key: str) -> Path:
    subdir, filename = INPUT_SPECS[key]
    return Path(out_root) / subdir / genome / filename


def _load_table(out_root: Path, genome: str, key: str) -> tuple[
        list[dict[str, str]], dict[str, Any]]:
    path = _input_path(out_root, genome, key)
    rows = read_tsv(path)
    info: dict[str, Any] = {
        "path": str(path),
        "present": path.is_file(),
        "n_rows": len(rows),
        "n_used": 0,
        "n_skipped": 0,
    }
    return rows, info


# ---------------------------------------------------------------------------
# Estructuras de trabajo
# ---------------------------------------------------------------------------
@dataclass
class Channel:
    """Aporte de un canal (transporte, motivo, ligando, prior o signo)."""

    score: float = 0.0
    independent: bool = False
    curated: bool = False
    sources: list[str] = field(default_factory=list)
    reasons: list[str] = field(default_factory=list)
    conflicts: list[str] = field(default_factory=list)
    n_rows: int = 0
    ligand_keys: set[str] = field(default_factory=set)
    ligand_display: set[str] = field(default_factory=set)

    def add(self, *, score: float, independent: bool, curated: bool,
            source: str = "", reason: str = "",
            conflict: str = "") -> None:
        self.score = max(self.score, _clamp(score))
        self.independent = self.independent or independent
        self.curated = self.curated or curated
        if source:
            self.sources.append(source)
        if reason:
            self.reasons.append(reason)
        if conflict:
            self.conflicts.append(conflict)
        self.n_rows += 1


@dataclass
class TfAccumulator:
    """Evidencia acumulada por TF antes de calcular el score."""

    key: str
    display: str
    channels: dict[str, Channel] = field(default_factory=dict)
    pocket_only: int = 0
    extra_conflicts: list[str] = field(default_factory=list)
    cycle_reasons: list[str] = field(default_factory=list)

    def channel(self, name: str) -> Channel:
        return self.channels.setdefault(name, Channel())


@dataclass
class TransportAgg:
    """Evidencia de transporte agrupada por metabolito."""

    key: str
    display: str
    score: float = 0.0
    sources: list[str] = field(default_factory=list)
    genes: list[str] = field(default_factory=list)
    directions: list[str] = field(default_factory=list)
    n_rows: int = 0
    independent: bool = False
    curated: bool = False
    conflict: bool = False
    linked: bool = False
    reasons: list[str] = field(default_factory=list)


@dataclass
class LigandRecord:
    display: str
    status: str
    score: float
    source: str
    independent: bool
    curated: bool
    conflict: bool
    ligands: list[str]
    keys: set[str]
    reason: str


def _acc(accs: dict[str, TfAccumulator], tf: str) -> TfAccumulator:
    key = _norm_key(tf)
    if key not in accs:
        accs[key] = TfAccumulator(key=key, display=_text(tf))
    return accs[key]


# ---------------------------------------------------------------------------
# Lectura de canales
# ---------------------------------------------------------------------------
def _parse_transport(rows: list[dict[str, str]],
                     info: dict[str, Any]) -> dict[str, TransportAgg]:
    aggs: dict[str, TransportAgg] = {}
    for row in rows:
        status = _first(row, "status", "state").casefold()
        if status in NON_EVIDENCE_STATUSES:
            info["n_skipped"] += 1
            continue
        metabolite = _first(row, "metabolite", "substrate", "ligand",
                            "compound", "chebi_name")
        if not metabolite or metabolite.casefold() in _NOISE_VALUES:
            info["n_skipped"] += 1
            continue
        key = _metabolite_key(metabolite)
        if not key:
            info["n_skipped"] += 1
            continue
        raw_score = _first(row, "score", "confidence", "probability")
        score = _score(raw_score, DEFAULT_TRANSPORT_SCORE)
        assert score is not None
        agg = aggs.get(key)
        if agg is None:
            agg = TransportAgg(key=key, display=_text(metabolite))
            aggs[key] = agg
        agg.score = max(agg.score, score)
        agg.n_rows += 1
        agg.sources.append(_source_label("transport_inference", row))
        gene = _first(row, "gene", "gene_name", "protein_id")
        if gene:
            agg.genes.append(gene)
        direction = _norm_direction(_first(row, "direction", "effect"))
        if direction:
            agg.directions.append(direction)
        if not _text(raw_score):
            agg.reasons.append(_reason("score_ausente", f"{DEFAULT_TRANSPORT_SCORE:.2f}"))
        if _row_conflict(row):
            agg.conflict = True
            agg.reasons.append("input_conflict[transport]")
        curated = _is_curated(row)
        agg.independent = agg.independent or not curated
        agg.curated = agg.curated or curated
        info["n_used"] += 1
    for agg in aggs.values():
        directions = set(agg.directions)
        if "import" in directions and "export" in directions:
            agg.conflict = True
            agg.reasons.append("direccion_import_vs_export")
    return aggs


def _parse_motif(rows: list[dict[str, str]], info: dict[str, Any],
                 accs: dict[str, TfAccumulator]) -> None:
    classes: dict[str, set[str]] = {}
    for row in rows:
        tf = _first(row, "tf", "subject", "regulator", "tf_name")
        status = _first(row, "status", "state").casefold()
        if not tf or status in NON_EVIDENCE_STATUSES:
            info["n_skipped"] += 1
            continue
        score = _score(_first(row, "score", "confidence"),
                       DEFAULT_MOTIF_SCORE)
        assert score is not None
        acc = _acc(accs, tf)
        motif = _first(row, "motif_class", "motif", "class", "motif_id")
        reason = _reason("motivo", f"{motif or 'sin_clase'}:{score:.3f}")
        conflict = "input_conflict[motif]" if _row_conflict(row) else ""
        curated = _is_curated(row)
        acc.channel("motif").add(
            score=score, independent=not curated, curated=curated,
            source=_source_label("motif_tf_assignment", row),
            reason=reason, conflict=conflict)
        if motif:
            classes.setdefault(_norm_key(motif), set()).add(acc.key)
        info["n_used"] += 1
    for motif, keys in classes.items():
        if len(keys) > 1:
            for key in keys:
                accs[key].channel("motif").conflicts.append(
                    f"motif_class_compartida[{_safe_value(motif)}]")


def _read_ligand_table(rows: list[dict[str, str]], info: dict[str, Any],
                       module: str, default_status: str,
                       records: dict[str, list[LigandRecord]],
                       pocket_counts: dict[str, int]) -> None:
    for row in rows:
        tf = _first(row, "tf", "subject", "regulator", "tf_name")
        status = (_first(row, "status", "state", "claim_level")
                  or default_status).casefold()
        if not tf:
            info["n_skipped"] += 1
            continue
        if status == POCKET_ONLY:
            key = _norm_key(tf)
            pocket_counts[key] = pocket_counts.get(key, 0) + 1
            info["n_pocket_only"] = int(info.get("n_pocket_only", 0)) + 1
            info["n_used"] += 1
            continue
        if status in NON_EVIDENCE_STATUSES:
            info["n_skipped"] += 1
            info["n_no_data"] = int(info.get("n_no_data", 0)) + 1
            continue
        ligands = _split_list(_first(
            row, "ligand", "ligands", "effector", "ligand_name",
            "holo_ligand", "ligand_code", "compound", "metabolite"))
        ligands = [name for name in ligands
                   if name.casefold() not in _NOISE_VALUES]
        if not ligands:
            info["n_skipped"] += 1
            continue
        keys = {_metabolite_key(name) for name in ligands}
        keys.discard("")
        if not keys:
            info["n_skipped"] += 1
            continue
        raw_score = _first(row, "score", "confidence", "probability",
                           "pocket_score")
        score = _score(raw_score)
        if score is None:
            score = LIGAND_STATUS_SCORE.get(status, DEFAULT_LIGAND_SCORE)
        curated = _is_curated(row)
        key = _norm_key(tf)
        records.setdefault(key, []).append(LigandRecord(
            display=_text(tf),
            status=status,
            score=score,
            source=_source_label(module, row),
            independent=not curated,
            curated=curated,
            conflict=_row_conflict(row),
            ligands=_unique(ligands),
            keys=keys,
            reason=_reason("ligando", f"{';'.join(_unique(ligands))}:{score:.3f}"),
        ))
        info["n_used"] += 1


def _finalize_ligand(accs: dict[str, TfAccumulator],
                     records: dict[str, list[LigandRecord]]) -> None:
    for key, recs in records.items():
        if not recs:
            continue
        if key not in accs:
            accs[key] = TfAccumulator(key=key, display=recs[0].display)
        acc = accs[key]
        ch = acc.channel("ligand")
        best = max(recs, key=lambda item: item.score)
        ch.score = max(ch.score, best.score)
        ch.independent = any(rec.independent for rec in recs)
        ch.curated = any(rec.curated for rec in recs)
        ch.n_rows = len(recs)
        ch.reasons.extend(rec.reason for rec in recs)
        for rec in recs:
            if rec.source:
                ch.sources.append(rec.source)
            if rec.conflict:
                ch.conflicts.append("input_conflict[ligand]")
            ch.ligand_keys.update(rec.keys)
            ch.ligand_display.update(rec.ligands)
        ch.reasons.append(_reason("ligandos",
                                  ";".join(sorted(_unique(ch.ligand_display),
                                                  key=str.casefold))))
        ch.reasons.append(_reason("estado_ligando",
                                  f"{best.status};n_filas={len(recs)}"))
        unique_sets = [frozenset(rec.keys) for rec in recs if rec.keys]
        unique_sets = list(dict.fromkeys(unique_sets))
        for i, left in enumerate(unique_sets):
            for right in unique_sets[i + 1:]:
                if left.isdisjoint(right):
                    ch.conflicts.append("ligando_disjunto")


def _parse_functional(rows: list[dict[str, str]], info: dict[str, Any],
                      accs: dict[str, TfAccumulator]) -> None:
    records: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        tf = _first(row, "tf", "subject", "regulator", "tf_name", "gene")
        status = _first(row, "status", "state").casefold()
        if not tf or status in NON_EVIDENCE_STATUSES:
            info["n_skipped"] += 1
            continue
        score = _score(_first(row, "score", "prior_score", "confidence",
                              "weight"))
        if score is None:
            score = _score(_first(row, "prior", "value"),
                           DEFAULT_FUNCTIONAL_SCORE)
        assert score is not None
        curated = _is_curated(row)
        _acc(accs, tf)
        records.setdefault(_norm_key(tf), []).append({
            "score": score,
            "function": _first(row, "function", "role", "annotation",
                               "description", "effect", "activity"),
            "sign": _norm_sign(_first(row, "sign", "effect_sign",
                                      "direction")),
            "source": _source_label("functional_prior", row),
            "independent": not curated,
            "curated": curated,
            "conflict": _row_conflict(row),
        })
        info["n_used"] += 1
    for key, recs in records.items():
        acc = accs.get(key)
        if acc is None or not recs:
            continue
        ch = acc.channel("functional_prior")
        best = max(recs, key=lambda item: item["score"])
        ch.score = max(ch.score, best["score"])
        ch.independent = any(rec["independent"] for rec in recs)
        ch.curated = any(rec["curated"] for rec in recs)
        ch.n_rows = len(recs)
        ch.sources.extend(rec["source"] for rec in recs)
        functions = _unique(rec["function"] for rec in recs if rec["function"])
        signs = _unique(rec["sign"] for rec in recs
                        if rec["sign"] and rec["sign"] != "unknown")
        ch.reasons.append(_reason("funcion", ";".join(functions) or "sin_funcion"))
        if signs:
            ch.reasons.append(_reason("signo_prior", ";".join(signs)))
        ch.reasons.append(_reason("n_filas", len(recs)))
        if len(functions) > 1:
            ch.conflicts.append("funcion_distinta")
        if len(signs) > 1:
            ch.conflicts.append("signo_prior_distinto")
        if any(rec["conflict"] for rec in recs):
            ch.conflicts.append("input_conflict[functional_prior]")


def _parse_sign(rows: list[dict[str, str]], info: dict[str, Any],
                accs: dict[str, TfAccumulator]) -> None:
    records: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        tf = _first(row, "tf", "subject", "regulator", "tf_name")
        status = _first(row, "status", "state").casefold()
        if not tf or status in NON_EVIDENCE_STATUSES:
            info["n_skipped"] += 1
            continue
        facts: list[tuple[str, str]] = []
        target = _norm_sign(_first(row, "sign_target", "target_sign",
                                   "sign_target_effect"))
        effector = _norm_sign(_first(row, "sign_effector", "effector_sign",
                                     "sign_effector_effect"))
        if target:
            facts.append(("target", target))
        if effector:
            facts.append(("effector", effector))
        if not facts:
            sign = _norm_sign(_first(row, "sign", "effect", "direction"))
            semantics = (_first(row, "sign_semantics", "semantics",
                                "sign_type", "semantic") or "sign").casefold()
            if sign:
                facts.append((semantics, sign))
        if not facts:
            info["n_skipped"] += 1
            continue
        score = _score(_first(row, "score", "confidence", "probability"))
        if score is None:
            score = DEFAULT_SIGN_SCORE
        curated = _is_curated(row)
        _acc(accs, tf)
        records.setdefault(_norm_key(tf), []).append({
            "facts": facts,
            "score": score,
            "source": _source_label("sign_normalization", row),
            "independent": not curated,
            "curated": curated,
            "conflict": _row_conflict(row),
        })
        info["n_used"] += 1
    for key, recs in records.items():
        acc = accs.get(key)
        if acc is None or not recs:
            continue
        ch = acc.channel("sign")
        best = max(recs, key=lambda item: item["score"])
        ch.score = max(ch.score, best["score"])
        ch.independent = any(rec["independent"] for rec in recs)
        ch.curated = any(rec["curated"] for rec in recs)
        ch.n_rows = len(recs)
        ch.sources.extend(rec["source"] for rec in recs)
        by_semantics: dict[str, set[str]] = {}
        rendered: list[str] = []
        for rec in recs:
            if rec["conflict"]:
                ch.conflicts.append("input_conflict[sign]")
            for semantics, sign in rec["facts"]:
                if sign and sign != "unknown":
                    by_semantics.setdefault(semantics, set()).add(sign)
                    rendered.append(f"{semantics}:{sign}")
        for semantics, signs in by_semantics.items():
            if "+" in signs and "-" in signs:
                ch.conflicts.append(f"signo_opuesto[{semantics}]")
        if rendered:
            ch.reasons.append(_reason("signos", ";".join(_unique(rendered))))
            ch.reasons.append(_reason("semantica",
                                      ";".join(sorted(by_semantics))))
        else:
            ch.score = 0.0
            ch.reasons.append("signo_desconocido=true")
        ch.reasons.append(_reason("n_filas", len(recs)))


def _parse_cycles(rows: list[dict[str, str]], info: dict[str, Any]
                  ) -> dict[str, list[dict[str, Any]]]:
    cycles: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        tf = _first(row, "tf", "subject", "regulator")
        if not tf:
            info["n_skipped"] += 1
            continue
        status = _first(row, "status", "state")
        missing = _first(row, "missing", "missing_edges")
        n_missing = _int_value(_first(row, "n_missing", "missing_count"))
        conflict = _row_conflict(row) or "conflicto" in missing.casefold()
        cycle = {
            "cycle_id": _first(row, "cycle_id", "id"),
            "status": status or "unknown",
            "claim_level": _first(row, "claim_level", "claim"),
            "n_missing": n_missing,
            "missing": missing,
            "sign_product": _first(row, "sign_product", "sign"),
            "conflict": bool(conflict),
            "incomplete": (n_missing > 0
                           or status.casefold() in {"incomplete", "partial"}),
        }
        cycles.setdefault(_norm_key(tf), []).append(cycle)
        info["n_used"] += 1
    return cycles


# ---------------------------------------------------------------------------
# Integración y score
# ---------------------------------------------------------------------------
def _attach_transport(accs: dict[str, TfAccumulator],
                      transport: dict[str, TransportAgg]) -> None:
    if not transport:
        return
    exact = dict(transport)
    base: dict[str, list[TransportAgg]] = {}
    for key, agg in transport.items():
        base.setdefault(_base_key(key), []).append(agg)
    for acc in accs.values():
        ligand = acc.channels.get("ligand")
        if ligand is None or not ligand.ligand_keys:
            continue
        matched: dict[str, TransportAgg] = {}
        for ligand_key in sorted(ligand.ligand_keys):
            agg = exact.get(ligand_key)
            if agg is not None:
                matched[agg.key] = agg
                continue
            candidates = base.get(_base_key(ligand_key), [])
            if len({candidate.key for candidate in candidates}) != 1:
                continue
            candidate = candidates[0]
            # Solo se acepta el emparejamiento por base si un lado no declara
            # estereoquímica; D- y L- simultáneos no se colapsan.
            if (_base_key(ligand_key) == ligand_key
                    or _base_key(candidate.key) == candidate.key):
                matched[candidate.key] = candidate
        if not matched:
            continue
        ch = acc.channel("transport")
        for key in sorted(matched):
            agg = matched[key]
            agg.linked = True
            ch.score = max(ch.score, agg.score)
            ch.independent = ch.independent or agg.independent
            ch.curated = ch.curated or agg.curated
            ch.sources.extend(agg.sources)
            ch.n_rows += agg.n_rows
            ch.reasons.append(_reason(
                "transporte_ligando", f"{agg.display}:{agg.score:.3f}"))
            if agg.conflict:
                ch.conflicts.append(f"transporte_conflict[{agg.display}]")
        ch.reasons.append(_reason(
            "match", ";".join(sorted(agg.display
                                     for agg in matched.values()))))


def _annotate_cycles(accs: dict[str, TfAccumulator],
                     cycles: dict[str, list[dict[str, Any]]]) -> None:
    for key, items in cycles.items():
        acc = accs.get(key)
        if acc is None:
            continue
        for cyc in items:
            acc.cycle_reasons.append(
                _reason("ciclo", f"{cyc['cycle_id']}|{cyc['status']}|"
                                   f"missing={cyc['n_missing']}"))
            if cyc["conflict"]:
                acc.extra_conflicts.append(
                    f"ciclo_conflict[{_safe_value(cyc['cycle_id'])}]")
            if cyc["incomplete"]:
                acc.cycle_reasons.append("ciclo_incompleto=true")


def _tf_row(genome: str, acc: TfAccumulator, *,
            include_pocket_only: bool) -> dict[str, str] | None:
    observed = [name for name in EVIDENCE_ORDER if name in acc.channels]
    present = [name for name in observed if acc.channels[name].score > 0.0]
    if not present:
        return None
    numerator = sum(WEIGHTS[name] * acc.channels[name].score
                    for name in present)
    denominator = sum(WEIGHTS[name] for name in present)
    score = numerator / denominator if denominator else 0.0
    independent = [name for name in present
                   if acc.channels[name].independent]
    curated = [name for name in present if acc.channels[name].curated]
    conflicts: list[str] = []
    for name in observed:
        conflicts.extend(acc.channels[name].conflicts)
    conflicts.extend(acc.extra_conflicts)
    is_conflict = bool(conflicts)
    # El score ponderado queda solo como orden/visualización. La decisión
    # supported/insufficient se toma por gates cualitativos, no por suma.
    gate_scores = {name: acc.channels[name].score for name in present}
    gates = {
        "canales_independientes": len(independent) >= MIN_INDEPENDENT_CHANNELS,
        "sin_conflicto": not is_conflict,
        "score_minimo_por_canal": all(
            value + 1e-9 >= 0.50 for value in gate_scores.values()),
    }
    supported = all(gates.values())
    claim = CLAIM_SUPPORTED if supported else CLAIM_INSUFFICIENT

    reasons: list[str] = [
        _reason("componentes", "|".join(
            f"{name}:{acc.channels[name].score:.3f}x{WEIGHTS[name]:.2f}"
            for name in present)),
        _reason("pesos_normalizados", f"{denominator:.3f}"),
        _reason("score", f"{score:.3f}"),
        _reason("independiente",
                f"{len(independent)};curado={len(curated)}"),
        _reason("gates", ";".join(
            f"{name}={str(value).lower()}" for name, value in gates.items())),
        _reason("umbral_supported",
                f"{MIN_SUPPORTED_SCORE:.2f};min_independiente="
                f"{MIN_INDEPENDENT_CHANNELS}"),
        _reason("score_legacy_no_decision", f"{MIN_SUPPORTED_SCORE:.2f}"),
    ]
    for name in observed:
        reasons.extend(acc.channels[name].reasons)
    mixed = sorted(set(independent) & set(curated))
    if mixed:
        reasons.append(_reason("evidencia_mixta", ";".join(mixed)))
    if include_pocket_only and acc.pocket_only:
        reasons.append(_reason(
            "pocket_only", f"{acc.pocket_only};no_suma_como_ligando=true"))
    reasons.extend(acc.cycle_reasons)
    for conflict in conflicts:
        reasons.append(_reason("conflicto", conflict))
    reasons.append("no_cierra_ciclo=true")

    sources: list[str] = []
    for name in present:
        sources.extend(acc.channels[name].sources)
    return {
        "genome": genome,
        "subject": acc.display,
        "edge_type": "tf_soft_consensus",
        "source": ";".join(_unique(sources)),
        "evidence_type": ";".join(present),
        "soft_score": f"{score:.3f}",
        "independent_evidence": ";".join(independent),
        "curated_evidence": ";".join(curated),
        "conflict": "yes" if is_conflict else "no",
        "claim_level": claim,
        "status": claim,
        "reasons": ";".join(_dedupe(reasons)),
    }


def _transport_row(genome: str, agg: TransportAgg) -> dict[str, str]:
    reasons = [
        _reason("metabolito", agg.display),
        _reason("direccion", ";".join(sorted(set(agg.directions))) or "unknown"),
        _reason("genes", ";".join(_unique(agg.genes)) or "sin_gen"),
        _reason("n_filas", agg.n_rows),
        _reason("canal", f"transport:{agg.score:.3f}"),
        _reason("peso", f"{WEIGHTS['transport']:.2f}"),
        "canal_unico=true",
        "no_cierra_ciclo=true",
    ]
    reasons.extend(agg.reasons)
    if agg.conflict:
        reasons.append(_reason("conflicto", "direccion_o_entrada"))
    return {
        "genome": genome,
        "subject": agg.display,
        "edge_type": "transport_metabolite",
        "source": ";".join(_unique(agg.sources)),
        "evidence_type": "transport",
        "soft_score": f"{agg.score:.3f}",
        "independent_evidence": "transport" if agg.independent else "",
        "curated_evidence": "transport" if agg.curated else "",
        "conflict": "yes" if agg.conflict else "no",
        "claim_level": CLAIM_INSUFFICIENT,
        "status": CLAIM_INSUFFICIENT,
        "reasons": ";".join(_dedupe(reasons)),
    }


# ---------------------------------------------------------------------------
# Construcción y resumen
# ---------------------------------------------------------------------------
def build(out_root: Path, genome: str, data_root: Path | None = None, *,
          include_transport: bool = True,
          include_transport_standalone: bool = True,
          include_pocket_only: bool = True,
          use_cycles: bool = True) -> dict[str, Any]:
    """Construye las filas de consenso sin escribir en disco.

    ``data_root`` se acepta por simetría con el contrato de módulos, pero este
    módulo solo lee ``out_root``: no recalcula evidencia ni toca ``data/``.
    """
    del data_root  # el módulo es solo lector de out/
    genome = _valid_genome(genome)
    out_root = Path(out_root)
    warnings: list[str] = []

    rows: dict[str, list[dict[str, str]]] = {}
    infos: dict[str, dict[str, Any]] = {}
    for key in INPUT_SPECS:
        rows[key], infos[key] = _load_table(out_root, genome, key)

    accs: dict[str, TfAccumulator] = {}

    transport = _parse_transport(rows["transport"], infos["transport"])
    if not include_transport:
        for agg in transport.values():
            agg.linked = True
    _parse_motif(rows["motif"], infos["motif"], accs)

    ligand_records: dict[str, list[LigandRecord]] = {}
    pocket_counts: dict[str, int] = {}
    _read_ligand_table(rows["ligand"], infos["ligand"], "tf_ligand_evidence",
                       DEFAULT_LIGAND_STATUS, ligand_records, pocket_counts)
    _read_ligand_table(rows["holo_ligand"], infos["holo_ligand"],
                       "holo_ligand_evidence", DEFAULT_HOLO_STATUS,
                       ligand_records, pocket_counts)
    _finalize_ligand(accs, ligand_records)
    # ``pocket_only`` no crea canal de ligando, pero sí se anota en el TF que
    # tenga otros canales. Los TF con solo pocket_only no generan fila.
    for key, count in pocket_counts.items():
        if key not in accs:
            accs[key] = TfAccumulator(key=key, display=key)
        accs[key].pocket_only += count

    _parse_functional(rows["functional_prior"], infos["functional_prior"], accs)
    _parse_sign(rows["sign"], infos["sign"], accs)

    cycles: dict[str, list[dict[str, Any]]] = {}
    if use_cycles:
        cycles = _parse_cycles(rows["cycles"], infos["cycles"])
        _annotate_cycles(accs, cycles)

    if include_transport:
        _attach_transport(accs, transport)

    result_rows: list[dict[str, str]] = []
    for key in sorted(accs, key=str.casefold):
        row = _tf_row(genome, accs[key],
                      include_pocket_only=include_pocket_only)
        if row is not None:
            result_rows.append(row)

    transport_rows: list[dict[str, str]] = []
    if include_transport and include_transport_standalone:
        for agg in transport.values():
            if not agg.linked:
                transport_rows.append(_transport_row(genome, agg))
    result_rows.extend(transport_rows)
    result_rows.sort(key=lambda row: (row["edge_type"],
                                      row["subject"].casefold(),
                                      row["status"]))

    summary = _summary(genome, result_rows, infos, transport,
                       accs, cycles, warnings)
    return {"rows": result_rows, "summary": summary}


def _summary(genome: str, rows: list[dict[str, str]],
             infos: dict[str, dict[str, Any]],
             transport: dict[str, TransportAgg],
             accs: dict[str, TfAccumulator],
             cycles: dict[str, list[dict[str, Any]]],
             warnings: list[str]) -> dict[str, Any]:
    by_status: dict[str, int] = {}
    by_claim: dict[str, int] = {}
    by_evidence: dict[str, int] = {}
    by_edge: dict[str, int] = {}
    by_source: dict[str, int] = {}
    n_tf_rows = 0
    n_transport_rows = 0
    n_conflict = 0
    n_curated_only = 0
    for row in rows:
        by_status[row["status"]] = by_status.get(row["status"], 0) + 1
        by_claim[row["claim_level"]] = by_claim.get(row["claim_level"], 0) + 1
        by_edge[row["edge_type"]] = by_edge.get(row["edge_type"], 0) + 1
        if row["edge_type"] == "tf_soft_consensus":
            n_tf_rows += 1
        elif row["edge_type"] == "transport_metabolite":
            n_transport_rows += 1
        if row["conflict"] == "yes":
            n_conflict += 1
        if not row["independent_evidence"] and row["curated_evidence"]:
            n_curated_only += 1
        for name in _split_list(row["evidence_type"]):
            by_evidence[name] = by_evidence.get(name, 0) + 1
        for name in _split_list(row["source"]):
            by_source[name] = by_source.get(name, 0) + 1

    present_inputs = [key for key, info in infos.items() if info["present"]]
    evidence_inputs = [key for key in
                       ("transport", "motif", "ligand", "functional_prior",
                        "holo_ligand", "sign")
                       if infos[key]["present"]]
    n_linked = sum(1 for agg in transport.values() if agg.linked)
    n_unlinked = len(transport) - n_linked
    n_pocket = sum(int(info.get("n_pocket_only", 0))
                   for info in infos.values())

    if not evidence_inputs:
        warnings.append(
            "No hay tablas de evidencia suave; la salida queda vacía. "
            "No se inventan filas.")
    elif not rows:
        warnings.append(
            "Las tablas existen pero no aportaron evidencia utilizable "
            "(no_data/not_checked o canales sin score); no se inventan filas.")
    if n_pocket:
        warnings.append(
            f"pocket_only se ignoró como ligando en {n_pocket} fila(s): "
            "es geometría, no unión.")
    if n_unlinked:
        warnings.append(
            f"{n_unlinked} metabolito(s) con transporte no se enlazaron a un "
            "TF; si se publican, quedan como canal único insuficiente.")
    if not infos["cycles"]["present"]:
        warnings.append(
            "cycles.tsv no está disponible; no se anota contexto de ciclo.")
    warnings.append(
        "La evidencia suave no cierra ciclos: el claim máximo es "
        "supported_candidate y nunca 'closed'.")
    warnings.append(
        "No hay gold universal de evidencia suave; el benchmark es "
        "partial/no_gold y no se reporta F1.")

    summary: dict[str, Any] = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "status": "ok" if evidence_inputs else "no_inputs",
        "weights": dict(WEIGHTS),
        "weights_sum": WEIGHT_SUM,
        "claim_levels": list(CLAIM_LEVELS),
        "statuses": list(STATUSES),
        "max_claim_level": CLAIM_SUPPORTED,
        "closure_policy": "never_closed",
        "thresholds": {
            "min_supported_score": MIN_SUPPORTED_SCORE,
            "min_independent_channels": MIN_INDEPENDENT_CHANNELS,
        },
        "inputs": infos,
        "n_inputs_present": len(present_inputs),
        "n_rows": len(rows),
        "n_tf_rows": n_tf_rows,
        "n_transport_rows": n_transport_rows,
        "n_supported_candidate": by_claim.get(CLAIM_SUPPORTED, 0),
        "n_insufficient": by_claim.get(CLAIM_INSUFFICIENT, 0),
        "n_conflict_rows": n_conflict,
        "n_curated_only": n_curated_only,
        "n_tfs": len({key for key, acc in accs.items()
                      if any(ch.score > 0 for ch in acc.channels.values())}),
        "n_pocket_only_ignored": n_pocket,
        "n_transport_linked": n_linked,
        "n_transport_unlinked": n_unlinked,
        "by_status": dict(sorted(by_status.items())),
        "by_claim_level": dict(sorted(by_claim.items())),
        "by_evidence_type": dict(sorted(by_evidence.items())),
        "by_edge_type": dict(sorted(by_edge.items())),
        "by_source": dict(sorted(by_source.items())),
        "cycles": {
            "present": infos["cycles"]["present"],
            "n_rows": infos["cycles"]["n_rows"],
            "n_tfs": len(cycles),
            "n_conflict_cycles": sum(
                1 for items in cycles.values() for cyc in items
                if cyc["conflict"]),
        },
        "benchmark": {
            "status": "partial",
            "gold": False,
            "metric": "cobertura de canales, conflictos y estados acotados",
            "note": ("No hay gold universal de evidencia suave; no se "
                     "reporta F1."),
        },
        "warnings": list(dict.fromkeys(warnings)),
    }
    return summary


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    if not root.exists():
        return ModuleStatus(False, ("Falta data_root.",))
    candidates: list[str] = []
    for out in (root.parent / "out", root / "out"):
        if not out.exists():
            continue
        for subdir, _filename in INPUT_SPECS.values():
            path = out / subdir
            if path.exists() and str(path) not in candidates:
                candidates.append(str(path))
    return ModuleStatus(
        True,
        detail={
            "hint": ("todas las entradas son opcionales; sin tablas la "
                     "salida es vacía y se declara en summary.json"),
            "found": candidates,
        },
    )


@credit("SRC:prodoric", "SRC:regulondb", "SRC:uniprot", "SRC:go", "SRC:pdb", role="curaduría y anotación")
@credit("SRC:rhea", "SRC:kegg", role="reacciones y rutas")
def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    genome_text = _text(genome)
    if not genome_text:
        return ModuleResult(MODULE_ID, False,
                            error="Selecciona un genoma.")
    config = dict(ctx.config or {})
    try:
        result = build(
            Path(ctx.out_root), genome_text, Path(ctx.data_root),
            include_transport=_option_bool(
                config.get("include_transport", True)),
            include_transport_standalone=_option_bool(
                config.get("include_transport_standalone", True)),
            include_pocket_only=_option_bool(
                config.get("include_pocket_only", True)),
            use_cycles=_option_bool(config.get("use_cycles", True)),
        )
    except (ValueError, OSError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))

    outdir = Path(ctx.out_root) / MODULE_ID / genome_text
    outdir.mkdir(parents=True, exist_ok=True)
    edges_path = outdir / "soft_evidence_edges.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(edges_path, result["rows"])
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [edges_path, summary_path]
    summary = result["summary"]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"edges": edges_path, "table": edges_path,
                 "summary": summary_path},
        metrics={
            "n_rows": summary["n_rows"],
            "n_tf_rows": summary["n_tf_rows"],
            "n_transport_rows": summary["n_transport_rows"],
            "n_supported_candidate": summary["n_supported_candidate"],
            "n_insufficient": summary["n_insufficient"],
            "n_conflict_rows": summary["n_conflict_rows"],
            "n_pocket_only_ignored": summary["n_pocket_only_ignored"],
            "n_transport_linked": summary["n_transport_linked"],
            "n_transport_unlinked": summary["n_transport_unlinked"],
        },
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba sintética, sin red, sin datos reales y sin escribir fuera."""
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "out"
        genome = "g1"
        _write_synthetic(out, genome)
        result = build(out, genome)
        rows = result["rows"]
        assert rows, "la autoprueba esperaba filas"
        assert all(set(row) == set(OUTPUT_COLUMNS) for row in rows)
        assert all(row["claim_level"] in CLAIM_LEVELS for row in rows)
        assert all(row["status"] in STATUSES for row in rows)
        assert not any(row["claim_level"] == "closed" for row in rows)
        by_subject = {row["subject"]: row for row in rows
                      if row["edge_type"] == "tf_soft_consensus"}
        assert "CRP" in by_subject, by_subject
        crp = by_subject["CRP"]
        assert crp["claim_level"] == CLAIM_SUPPORTED, crp
        assert crp["status"] == CLAIM_SUPPORTED, crp
        assert set(crp["evidence_type"].split(";")) == {
            "transport", "motif", "ligand", "functional_prior", "sign"}
        assert abs(float(crp["soft_score"]) - 0.740) < 1e-6, crp
        assert "no_cierra_ciclo=true" in crp["reasons"], crp
        assert "DOC" in by_subject, by_subject
        doc = by_subject["DOC"]
        assert doc["claim_level"] == CLAIM_INSUFFICIENT, doc
        assert doc["independent_evidence"] == "", doc
        assert set(doc["curated_evidence"].split(";")) == {
            "functional_prior", "sign"}, doc
        assert "FNR" not in by_subject, by_subject
        assert result["summary"]["n_pocket_only_ignored"] >= 1
        assert result["summary"]["benchmark"]["gold"] is False
    return ("soft_evidence_consensus OK: pesos normalizados, "
            "documented no independiente, pocket_only no suma, "
            "conflictos visibles y sin 'closed'")


def _write_synthetic(out: Path, genome: str) -> None:
    def table(path: Path, header: str, lines: list[str]) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(header + "\n" + ("\n".join(lines) + "\n"
                                        if lines else ""), encoding="utf-8")

    table(
        out / "transport_inference" / genome / "transport_inference.tsv",
        "genome\tgene\tprotein_id\tmetabolite\tdirection\ttransporter_family\t"
        "score\treasons\tsource\tevidence\tclaim_level\tstatus",
        [f"{genome}\tcrp\tP1\tcAMP\timport_candidate\tsymporter\t0.900\t"
         "sintetico\ttransport_inference\tsintetico\tsoft_inference\t"
         "transport_candidate"])
    table(
        out / "motif_tf_assignment" / genome / "motif_tf_assignment.tsv",
        "genome\tmotif_class\ttf\tscore\tevidence\tclaim_level\tstatus",
        [f"{genome}\tm1\tCRP\t0.800\tsintetico\tsoft_assignment\t"
         "assigned_candidate"])
    table(
        out / "tf_ligand_evidence" / genome / "tf_ligand_edges.tsv",
        "genome\ttf\tprotein_id\tpocket_id\tligand\tligand_type\tmetal\t"
        "source\tevidence\tclaim_level\tstatus",
        [f"{genome}\tCRP\tP1\tp1\tcAMP\tmetabolite\t\t"
         "tf_ligand_evidence\tligand_candidate\tligand_candidate\t"
         "ligand_candidate",
         f"{genome}\tFNR\tP2\tp1\t\t\t\ttf_ligand_evidence\tpocket_only\t"
         "pocket_only\tpocket_only"])
    table(
        out / "functional_prior" / genome / "functional_prior.tsv",
        "genome\ttf\tscore\tfunction\tsign\tsource\tevidence\tclaim_level\t"
        "status\tconflict",
        [f"{genome}\tCRP\t0.600\tDNA-binding transcriptional activator\t+\t"
         "UniProt\tsintetico\tfunctional_prior\tfunctional_prior\tno",
         f"{genome}\tDOC\t0.950\trepresor\t-\tUniProt\tsintetico\t"
         "documented\tdocumented\tno"])
    table(
        out / "sign_normalization" / genome / "tf_sign_normalization.tsv",
        "genome\ttf\tsign_target\tsign_effector\tsign_semantics\tscore\t"
        "source\tevidence\tclaim_level\tstatus\tconflict",
        [f"{genome}\tCRP\t-\t+\ttarget|effector\t0.800\tsign_normalization\t"
         "sintetico\tnormalized\tnormalized\tno",
         f"{genome}\tDOC\t-\t\t\t0.900\tsign_normalization\t"
         "sintetico\tdocumented\tdocumented\tno"])
    table(
        out / "regulatory_cycles" / genome / "cycles.tsv",
        "genome\tcycle_id\tcycle_type\tnodes\tedges\tsign_product\ttf\t"
        "operon\tenzyme\tmetabolite\tcondition\tn_edges\tn_missing\tmissing\t"
        "claim_level\tstatus",
        [f"{genome}\trc:CRP:1\tfeedback_metabolic\t\t\t+\tCRP\top\t1.1\t"
         "cAMP\t\t4\t1\tedge:missing\tmixed\ttopological_candidate"])


MODULE = Module(
    id=MODULE_ID,
    name="Consenso de evidencia suave",
    summary="Integra transporte, motivo→TF, ligando, prior funcional y signo "
            "con pesos normalizados; no cierra ciclos y separa evidencia "
            "curada de independiente.",
    order=47,
    category="regulación",
    scope="species",
    modes=("species",),
    version=VERSION,
    options=(
        Option("include_transport", "Incluir transporte", "bool", True,
               help="Usa transporte como canal y lo enlaza al ligando del TF "
                    "solo si el metabolito coincide sin ambigüedad."),
        Option("include_transport_standalone",
               "Publicar transporte sin TF", "bool", True,
               help="Emite filas transport_metabolite para los metabolitos "
                    "transportados que no se enlazaron a un TF; siempre "
                    "quedan insufficient."),
        Option("include_pocket_only", "Anotar pocket_only", "bool", True,
               help="Conserva pocket_only como razón, sin sumarlo al ligando "
                    "ni al score."),
        Option("use_cycles", "Anotar ciclos", "bool", True,
               help="Lee cycles.tsv solo como contexto; no cierra el ciclo."),
    ),
    docs="modules/soft_evidence_consensus/README.md",
    input_kind="genome",
    run_label="Construir consenso de evidencia suave",
    consumes=("transport_inference", "motif_tf_assignment",
             "tf_ligand_evidence", "holo_ligand_evidence",
             "functional_prior", "sign_normalization",),
    produces=("soft_evidence_consensus",),
    deliverable="soft_evidence_consensus",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee tablas)",
)

__all__ = [
    "CLAIM_INSUFFICIENT", "CLAIM_LEVELS", "CLAIM_SUPPORTED",
    "EVIDENCE_ORDER", "INPUT_COLUMNS", "INPUT_SPECS", "MIN_INDEPENDENT_CHANNELS",
    "MIN_SUPPORTED_SCORE", "MODULE", "MODULE_ID", "OUTPUT_COLUMNS", "STATUSES",
    "VERSION", "WEIGHTS", "WEIGHT_SUM", "build", "read_tsv", "run_fn",
    "selftest_fn", "status_fn", "write_tsv",
]
