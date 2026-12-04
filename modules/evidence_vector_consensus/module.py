"""Consenso vectorial con signo para ciclos regulatorios.

El proyecto venía usando un estado binario del tipo ``closed``. Este módulo lo
sustituye por una **acumulación vectorial con signo**: cada evidencia aporta

    v_e = w_canal * d_e * r_e

donde ``d_e=+1`` apoya, ``d_e=-1`` contradice y ``d_e=0`` es neutral. La
evidencia contraria no se borra: se suma aparte como ``conflict_mass`` y deja
su canal en ``top_negative``.

Reglas deliberadas
------------------
- ``closed`` no existe en este módulo. El único ``claim_level`` es
  ``convergent_support``: una acumulación de evidencia, nunca un cierre.
- Los pesos por canal son explícitos y calibrables; no hay una suma oculta.
- ``support_mass`` suma aportes positivos y ``conflict_mass`` suma el valor
  absoluto de los negativos. ``net_support = support_mass - conflict_mass``.
- El intervalo se calcula con bootstrap determinista (semilla fija) sobre las
  evidencias o sobre los canales, a elección. No es una probabilidad.
- ``topological_only`` significa que solo existe la topología del ciclo;
  ``insufficient`` significa que ni siquiera hay topología ni evidencia.
- ``cycles.tsv`` es el andamio de ``loop_id``: sin ciclos no se inventan lazos.
  Las tablas de evidencia que no se pueden enlazar a un ciclo se cuentan y se
  declaran, no se fuerzan.

Entradas (todas opcionales)
---------------------------
``out/regulatory_cycles/<g>/cycles.tsv``
``out/effector_consensus/<g>/tf_effector_edges.tsv``
``out/ligand_pathway_match/<g>/ligand_pathway_match.tsv``
``out/metabolic_edges/<g>/reaction_metabolite.tsv``
``out/transport_inference/<g>/transport_inference.tsv``
``out/sign_normalization/<g>/tf_sign_normalization.tsv``
``data/regulation/<g>/regulon.json``

El módulo solo lee esas tablas. No descarga, no ejecuta docking, no consulta
la red y no escribe en ``data/``.
"""
from __future__ import annotations

import csv
import json
import math
import random
import re
import tempfile
import unicodedata
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "evidence_vector_consensus"
VERSION = "0.1.0"

#: Canales del vector, en el orden que se publica en ``evidence``.
CHANNEL_ORDER: tuple[str, ...] = (
    "cycle_sign", "tf_operon", "reaction", "ligand", "transport",
    "condition", "ptm", "structure", "sign",
)
CHANNELS = CHANNEL_ORDER

#: Pesos por canal. Suman 1.0 en el perfil por defecto, pero la suma no es
#: obligatoria: son unidades de masa calibrables, no probabilidades.
WEIGHTS: dict[str, float] = {
    "cycle_sign": 0.15,
    "tf_operon": 0.20,
    "reaction": 0.15,
    "ligand": 0.15,
    "transport": 0.10,
    "condition": 0.10,
    "ptm": 0.05,
    "structure": 0.05,
    "sign": 0.05,
}
WEIGHT_SUM = round(sum(WEIGHTS.values()), 10)

#: Único nivel de afirmación. No existe ``closed`` ni ``validated`` aquí.
CLAIM_LEVEL = "convergent_support"
CLAIM_LEVELS: tuple[str, ...] = (CLAIM_LEVEL,)

STATUS_SUPPORTED = "supported"
STATUS_CONTRADICTED = "contradicted"
STATUS_UNDETERMINED = "undetermined"
STATUS_INSUFFICIENT = "insufficient"
STATUS_TOPOLOGICAL_ONLY = "topological_only"
STATUSES: tuple[str, ...] = (
    STATUS_SUPPORTED, STATUS_CONTRADICTED, STATUS_UNDETERMINED,
    STATUS_INSUFFICIENT, STATUS_TOPOLOGICAL_ONLY,
)

#: Contrato exacto de ``evidence_vectors.tsv``, en este orden.
OUTPUT_COLUMNS: tuple[str, ...] = (
    "genome", "loop_id", "tf", "cycle_type", "status", "net_support",
    "support_mass", "conflict_mass", "n_channels", "lower_ci", "upper_ci",
    "top_positive", "top_negative", "evidence", "claim_level",
)

DEFAULT_BOOTSTRAP_ITERATIONS = 2000
DEFAULT_BOOTSTRAP_SEED = 20261130
DEFAULT_CI_LEVEL = 0.95
DEFAULT_BOOTSTRAP_UNIT = "evidence"
BOOTSTRAP_UNITS: tuple[str, ...] = ("evidence", "channel")
#: Tope de evidencias serializadas por fila. El resto se declara como ``(+N)``.
MAX_EVIDENCE_ITEMS = 60

#: Entradas bajo ``out/``. Todas son opcionales.
INPUT_SPECS: dict[str, tuple[str, str]] = {
    "cycles": ("regulatory_cycles", "cycles.tsv"),
    "effector_consensus": ("effector_consensus", "tf_effector_edges.tsv"),
    "ligand_pathway_match": ("ligand_pathway_match",
                             "ligand_pathway_match.tsv"),
    "metabolic_edges": ("metabolic_edges", "reaction_metabolite.tsv"),
    "transport_inference": ("transport_inference",
                            "transport_inference.tsv"),
    "sign_normalization": ("sign_normalization",
                           "tf_sign_normalization.tsv"),
    "condition_edges": ("condition_edges", "condition_edges.tsv"),
    "ptm_evidence": ("ptm_evidence", "ptm_evidence.tsv"),
    "dna_interface_mapping": ("dna_interface_mapping", "tf_interface_map.tsv"),
}
#: Entrada bajo ``data/``.
REGULON_SPEC: tuple[str, str] = ("regulation", "regulon.json")

DEFAULTS: dict[str, Any] = {
    "bootstrap_iterations": DEFAULT_BOOTSTRAP_ITERATIONS,
    "bootstrap_seed": DEFAULT_BOOTSTRAP_SEED,
    "bootstrap_unit": DEFAULT_BOOTSTRAP_UNIT,
    "ci_level": DEFAULT_CI_LEVEL,
    "use_regulon": True,
    "dedupe_evidence": True,
    "weight_overrides": "",
    "use_calibrated_weights": True,
}

RULES: tuple[str, ...] = (
    "v_e = w_canal * d_e * r_e; d=+1 apoya, d=-1 contradice, d=0 neutral",
    "support_mass = suma(max(v_e,0)); conflict_mass = suma(abs(min(v_e,0)))",
    "net_support = support_mass - conflict_mass",
    "n_channels cuenta canales con al menos una evidencia con signo",
    "el IC se remuestrea con semilla fija sobre evidencias o sobre canales",
    "claim_level=convergent_support; 'closed' no existe en esta tabla",
)

#: Regla publicada para cada estado. No es una probabilidad.
STATUS_RULES: dict[str, str] = {
    STATUS_SUPPORTED: "net_support > 0 y lower_ci > 0",
    STATUS_CONTRADICTED: "net_support < 0 y upper_ci < 0",
    STATUS_UNDETERMINED: "el IC cruza 0 o la masa neta es 0",
    STATUS_INSUFFICIENT: "sin topología y sin evidencia",
    STATUS_TOPOLOGICAL_ONLY: "solo topología, sin evidencia con signo",
}

LIMITATIONS: tuple[str, ...] = (
    "convergent_support no demuestra regulación, unión ni transporte in vivo.",
    "Los pesos son una decisión del proyecto, no una probabilidad calibrada.",
    "El bootstrap es determinista y mide estabilidad del signo, no error "
    "experimental.",
    "Un ciclo incompleto puede conservar evidencia; el estado no lo convierte "
    "en cierre.",
    "La dirección de una reacción se interpreta respecto del tipo de ciclo; "
    "no es flujo metabólico medido.",
    "Las tablas de transporte y reacción se enlazan por metabolito/EC; una "
    "coincidencia textual no demuestra identidad química.",
    "Sin cycles.tsv no hay loop_id: no se inventan lazos a partir de "
    "evidencia suelta.",
    "No hay gold universal de ciclos regulatorios; no se reporta F1.",
)

BENCHMARK: dict[str, Any] = {
    "status": "partial",
    "gold": False,
    "no_gold": True,
    "metric": "cobertura de canales, masa de apoyo/conflicto y estados",
    "note": ("No hay gold universal de ciclos regulatorios; el benchmark es "
             "partial/no_gold y no se reporta F1."),
}

#: Calidad declarada por estado/claim cuando la tabla no trae score numérico.
_QUALITY: dict[str, float] = {
    "validated": 1.00,
    "documented": 0.95,
    "documented_reference": 0.90,
    "curated": 0.95,
    "curated_reference": 0.95,
    "consensus": 0.90,
    "normalized": 0.85,
    "normalized_prior": 0.85,
    "supported": 0.85,
    "high": 0.95,
    "medium": 0.80,
    "low": 0.60,
    "candidate": 0.70,
    "soft": 0.65,
    "soft_match": 0.65,
    "topological_candidate": 0.70,
    "partial": 0.60,
    "incomplete": 0.55,
    "mixed": 0.55,
    "conflict": 0.55,
    "rejected": 0.30,
    "no_data": 0.0,
    "not_checked": 0.0,
    "no_ligand": 0.0,
    "no_effector": 0.0,
    "insufficient": 0.0,
    "": 0.0,
}

_NON_EVIDENCE_STATUSES = frozenset({
    "", "no_data", "not_checked", "not_available", "missing", "na", "n/a",
    "none", "null", "no_evidence", "no_ligand", "no_effector", "insufficient",
})
_NEGATIVE_STATUSES = frozenset({
    "rejected", "refuted", "contradicted", "inconsistent", "not_supported",
    "no_regulation", "negative_evidence",
})
_CONFLICT_RE = re.compile(
    r"(?:^|[;\s])conflict\s*[=:]\s*(?:yes|true|1|si|sí)\b", re.IGNORECASE)
_STATUS_CONFLICT_RE = re.compile(r"status\s*[=:]\s*conflict\b", re.IGNORECASE)
_NEGATIVE_TEXT_RE = re.compile(
    r"\b(?:rejected|refuted|contradicted|inconsistent|not[_ ]supported|"
    r"no[_ ]regulation)\b", re.IGNORECASE)

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_NUMBER_RE = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")
_OPERON_NODE_RE = re.compile(r"operon:([^\s→,;|()]+)", re.IGNORECASE)

#: Alias conservadores de metabolito/efector. La clave es el texto normalizado.
#: No se colapsan enantiómeros distintos (D- frente a L-) salvo que la tabla ya
#: use el nombre sin estereoquímica.
_METABOLITE_ALIASES: dict[str, str] = {
    "tryptophan": "tryptophan",
    "l tryptophan": "tryptophan",
    "arabinose": "arabinose",
    "l arabinose": "arabinose",
    "beta l arabinopyranose": "arabinose",
    "alpha l arabinopyranose": "arabinose",
    "camp": "camp",
    "cyclic amp": "camp",
    "3 5 cyclic amp": "camp",
    "adenosine 3 5 cyclic monophosphate": "camp",
    "oxygen": "oxygen",
    "o2": "oxygen",
    "molecular oxygen": "oxygen",
    "h2o2": "h2o2",
    "hydrogen peroxide": "h2o2",
    "fe": "iron",
    "iron": "iron",
    "iron ion fe2": "iron",
    "iron ii": "iron",
    "fe2": "iron",
    "fe 2": "iron",
    "fe2+": "iron",
    "fe 2+": "iron",
    "iron ion fe2+": "iron",
    "iron 2+": "iron",
    "fe3+": "iron",
    "fe 3+": "iron",
    "iron ion fe3+": "iron",
    "mn": "manganese",
    "manganese": "manganese",
    "manganese ion mn2": "manganese",
    "manganese ion mn2+": "manganese",
    "mn2": "manganese",
    "mn 2": "manganese",
    "mn2+": "manganese",
    "mn 2+": "manganese",
}
_SIGN_MAP: dict[str, str] = {
    "+": "+", "1": "+", "positive": "+", "activated": "+",
    "activation": "+", "activator": "+", "up": "+", "induce": "+",
    "induces": "+", "activado": "+",
    "-": "-", "-1": "-", "negative": "-", "repressed": "-",
    "repression": "-", "repressor": "-", "down": "-", "inhibit": "-",
    "inhibits": "-", "inhibe": "-", "reprimido": "-",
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


def _safe_value(value: Any) -> str:
    """Evita tabuladores, saltos de línea y separadores dentro de un valor."""
    text = re.sub(r"[\t\r\n]+", " ", _text(value))
    text = text.replace(";", "/").replace("|", "/")
    return " ".join(text.split())


def _norm_text(value: Any) -> str:
    text = unicodedata.normalize("NFKC", _text(value)).casefold()
    text = text.replace("–", "-").replace("—", "-").replace("_", " ")
    text = re.sub(r"[^0-9a-z+]+", " ", text)
    return " ".join(text.split())


def _norm_tf(value: Any) -> str:
    text = _norm_text(value)
    return re.sub(r"^tf ", "", text)


def _display_tf(value: Any) -> str:
    text = _text(value)
    return re.sub(r"^tf:", "", text, flags=re.IGNORECASE).strip()


def _norm_metabolite(value: Any) -> str:
    key = _norm_text(value)
    if not key:
        return ""
    return _METABOLITE_ALIASES.get(key, key)


def _norm_operon(value: Any) -> str:
    text = _text(value).casefold().strip()
    if text.startswith("operon:"):
        text = text[7:]
    return " ".join(text.split())


def _norm_enzyme(value: Any) -> str:
    text = _norm_text(value)
    return re.sub(r"^ec ", "", text)


def _operon_keys(value: Any) -> set[str]:
    """Claves de operón de un campo suelto o de un texto de nodos/aristas."""
    keys: set[str] = set()
    text = _text(value)
    if not text:
        return keys
    direct = _norm_operon(text)
    if direct:
        keys.add(direct)
    for match in _OPERON_NODE_RE.finditer(text):
        key = _norm_operon(match.group(1))
        if key:
            keys.add(key)
    return keys


def _parse_sign(value: Any) -> str:
    return _SIGN_MAP.get(_text(value).casefold(), "")


def _sign_product(left: str, right: str) -> str:
    if left not in {"+", "-"} or right not in {"+", "-"}:
        return ""
    return "+" if left == right else "-"


def _score(value: Any) -> float | None:
    text = _text(value).replace(",", ".")
    if not text:
        return None
    try:
        number = float(text)
    except ValueError:
        match = _NUMBER_RE.search(text)
        if not match:
            return None
        number = float(match.group())
    if math.isnan(number) or math.isinf(number):
        return None
    return max(0.0, min(1.0, number))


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


def _is_conflict(row: Mapping[str, Any]) -> bool:
    """Conflicto explícito. Si la tabla publica ``conflict``, esa columna manda."""
    explicit = [key for key in ("conflict", "has_conflict", "conflicts")
                if key in row and _text(row.get(key))]
    if explicit:
        return any(_truthy(row.get(key)) for key in explicit)
    for key in ("status", "state", "claim_level", "claim"):
        if "conflict" in _text(row.get(key)).casefold():
            return True
    detail = " ".join([_text(row.get("evidence")), _text(row.get("details")),
                       _text(row.get("reasons"))])
    return bool(_CONFLICT_RE.search(detail) or
                _STATUS_CONFLICT_RE.search(detail))


def _is_negative(row: Mapping[str, Any]) -> bool:
    """Evidencia explícitamente rechazada/contradicha por su fuente."""
    for key in ("status", "state", "claim_level", "claim"):
        if _text(row.get(key)).casefold() in _NEGATIVE_STATUSES:
            return True
    detail = " ".join([_text(row.get("evidence")), _text(row.get("details")),
                       _text(row.get("reasons"))])
    return bool(_NEGATIVE_TEXT_RE.search(detail))


def _is_non_evidence(row: Mapping[str, Any]) -> bool:
    status = _first(row, "status", "state")
    return bool(status) and status.casefold() in _NON_EVIDENCE_STATUSES


def _reliability(row: Mapping[str, Any], default: float = 0.60) -> float:
    """Fiabilidad 0-1: score numérico si existe; si no, estado/claim/confianza."""
    score = _score(_first(row, "score", "prior", "reliability",
                          "confidence_score"))
    if score is not None and score > 0:
        return max(0.05, score)
    for key in ("confidence", "claim_level", "claim", "status", "state"):
        value = _text(row.get(key)).casefold()
        if value in _QUALITY and _QUALITY[value] > 0:
            return _QUALITY[value]
    return max(0.05, min(1.0, default))


def _valid_genome(genome: str) -> str:
    value = _text(genome)
    if not value or not _GENOME_RE.match(value) or ".." in value:
        raise ValueError(f"genoma inválido: {genome!r}")
    return value


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV tolerante a BOM, líneas vacías y columnas faltantes."""
    path = Path(path)
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return [row for row in csv.DictReader(fh, delimiter="\t")
                if any(_text(value) for value in row.values())]


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              columns: Sequence[str] = OUTPUT_COLUMNS) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


def resolve_weights(overrides: Mapping[str, Any] | None = None) -> dict[str, float]:
    """Valida pesos por canal. No exige que sumen 1: son calibrables."""
    weights = dict(WEIGHTS)
    if overrides:
        for key, value in overrides.items():
            if key not in WEIGHTS:
                raise ValueError(f"canal de peso desconocido: {key!r}")
            try:
                number = float(value)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"peso no numérico para {key!r}") from exc
            if math.isnan(number) or math.isinf(number) or number < 0:
                raise ValueError(f"peso inválido para {key!r}: {value!r}")
            weights[key] = number
    if sum(weights.values()) <= 0:
        raise ValueError("la suma de pesos debe ser mayor que cero.")
    return weights


# ---------------------------------------------------------------------------
# Estructuras de trabajo
# ---------------------------------------------------------------------------
@dataclass
class Contribution:
    """Una evidencia con signo: ``v = w_canal * d * r``."""

    channel: str
    direction: int
    reliability: float
    source: str
    detail: str

    def value(self, weights: Mapping[str, float]) -> float:
        return float(weights[self.channel]) * int(self.direction) * \
            float(self.reliability)


@dataclass
class Loop:
    """Ciclo topológico y su vector de evidencias."""

    loop_id: str
    tf: str
    cycle_type: str
    operon: str
    enzyme: str
    metabolite: str
    condition: str
    sign_product: str
    topology_present: bool
    n_edges: int
    n_missing: int
    missing: str
    status_in: str
    claim_in: str
    genome: str = ""
    operon_keys: set[str] = field(default_factory=set)
    contributions: list[Contribution] = field(default_factory=list)
    dedupe: bool = True
    _seen: set[tuple[Any, ...]] = field(default_factory=set, repr=False)

    @property
    def tf_key(self) -> str:
        return _norm_tf(self.tf)

    @property
    def metabolite_key(self) -> str:
        return _norm_metabolite(self.metabolite)

    @property
    def enzyme_key(self) -> str:
        return _norm_enzyme(self.enzyme)

    @property
    def condition_key(self) -> str:
        return _norm_text(self.condition)

    def add(self, channel: str, direction: int, reliability: float,
            source: str, key: str, detail: str) -> None:
        if channel not in WEIGHTS:
            raise ValueError(f"canal desconocido: {channel!r}")
        if direction not in {-1, 0, 1}:
            raise ValueError(f"dirección inválida: {direction!r}")
        reliability = max(0.0, min(1.0, float(reliability)))
        if reliability <= 0 or direction == 0:
            return
        marker = (channel, key, int(direction), source, round(reliability, 6))
        if self.dedupe:
            if marker in self._seen:
                return
            self._seen.add(marker)
        self.contributions.append(Contribution(
            channel=channel,
            direction=int(direction),
            reliability=reliability,
            source=source,
            detail=_safe_value(detail),
        ))


# ---------------------------------------------------------------------------
# Carga de ciclos
# ---------------------------------------------------------------------------
def load_cycles(path: Path, genome: str) -> tuple[
        list[Loop], dict[str, Any], list[str]]:
    rows = read_tsv(path)
    info: dict[str, Any] = {
        "path": str(path), "present": Path(path).is_file(),
        "n_rows": len(rows), "n_used": 0, "n_skipped": 0,
    }
    warnings: list[str] = []
    loops: list[Loop] = []
    seen: set[str] = set()
    for index, row in enumerate(rows, start=1):
        row_genome = _first(row, "genome", "genome_id")
        if row_genome and row_genome != genome:
            info["n_skipped"] += 1
            continue
        tf = _display_tf(_first(row, "tf", "regulator", "tf_name"))
        if not tf:
            info["n_skipped"] += 1
            continue
        cycle_id = _first(row, "cycle_id", "loop_id", "id")
        if not cycle_id:
            cycle_id = f"loop:{_norm_tf(tf)}:{index}"
        if cycle_id in seen:
            cycle_id = f"{cycle_id}#{index}"
        seen.add(cycle_id)
        operon = _first(row, "operon", "operon_id", "target_operon")
        nodes = _first(row, "nodes", "path")
        edges_text = _first(row, "edges", "edge_list")
        n_edges = _int_value(_first(row, "n_edges", "edges_count"), 0)
        missing = _first(row, "missing", "missing_evidence")
        n_missing = _int_value(_first(row, "n_missing", "missing_count"), 0)
        if n_missing <= 0 and missing:
            n_missing = len([part for part in re.split(r"[;,]", missing)
                             if part.strip()])
        topology_present = bool(nodes or edges_text or n_edges > 0)
        sign_product = _parse_sign(_first(row, "sign_product", "cycle_sign",
                                          "sign"))
        loop = Loop(
            loop_id=cycle_id,
            tf=tf,
            cycle_type=_first(row, "cycle_type", "type") or "unknown",
            operon=operon,
            enzyme=_first(row, "enzyme", "ec", "ec_number"),
            metabolite=_first(row, "metabolite", "ligand", "effector"),
            condition=_first(row, "condition", "environment"),
            sign_product=sign_product,
            topology_present=topology_present,
            n_edges=n_edges,
            n_missing=max(0, n_missing),
            missing=missing,
            status_in=_first(row, "status", "state"),
            claim_in=_first(row, "claim_level", "claim"),
            genome=genome,
        )
        keys = _operon_keys(operon)
        keys.update(_operon_keys(nodes))
        keys.update(_operon_keys(edges_text))
        loop.operon_keys = keys
        if sign_product:
            direction = -1 if (_is_conflict(row) or _is_negative(row)) else 1
            reliability = _reliability(row, default=0.70)
            if _is_conflict(row):
                reliability = min(reliability, 0.60)
            loop.add(
                "cycle_sign", direction, reliability, "regulatory_cycles",
                key=f"{sign_product}|{loop.status_in}",
                detail=(f"sign_product={sign_product}|status={loop.status_in}"
                        f"|claim={loop.claim_in}|missing={n_missing}"),
            )
        loops.append(loop)
        info["n_used"] += 1
    if not info["present"]:
        warnings.append(
            "cycles.tsv no está disponible: no hay loop_id y no se inventan "
            "lazos a partir de evidencia suelta.")
    elif not loops:
        warnings.append(
            "cycles.tsv existe pero no aportó ciclos utilizables; la tabla "
            "de salida queda vacía.")
    return loops, info, warnings


# ---------------------------------------------------------------------------
# Carga de regulón (TF → operón)
# ---------------------------------------------------------------------------
def load_regulon(path: Path, genome: str) -> tuple[
        list[dict[str, Any]], dict[str, Any], list[str]]:
    info: dict[str, Any] = {
        "path": str(path), "present": Path(path).is_file(),
        "n_rows": 0, "n_used": 0, "n_skipped": 0,
    }
    warnings: list[str] = []
    if not Path(path).is_file():
        return [], info, warnings
    try:
        payload = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError) as exc:
        warnings.append(f"regulon.json no se pudo leer: {exc}")
        info["n_skipped"] = 1
        return [], info, warnings
    raw = payload.get("edges") if isinstance(payload, Mapping) else payload
    if not isinstance(raw, list):
        raw = []
    edges: list[dict[str, Any]] = []
    for edge in raw:
        if not isinstance(edge, Mapping):
            info["n_skipped"] += 1
            continue
        tf = _display_tf(_first(edge, "tf", "regulator", "gene"))
        target = _first(edge, "target_operon", "operon_id", "operon")
        if not tf or not target:
            info["n_skipped"] += 1
            continue
        edge_genome = _first(edge, "genome", "genome_id")
        if edge_genome and edge_genome != genome:
            info["n_skipped"] += 1
            continue
        edges.append({
            "tf": tf,
            "target_operon": target,
            "target_label": _first(edge, "target_label", "target_gene",
                                   "target_genes"),
            "sign": _first(edge, "sign"),
            "status": _first(edge, "status", "state"),
            "confidence": _first(edge, "confidence", "claim_level"),
            "source": _first(edge, "source"),
            "evidence": _first(edge, "evidence"),
            "raw": dict(edge),
        })
        info["n_rows"] += 1
    return edges, info, warnings


# ---------------------------------------------------------------------------
# Índices y enlace de evidencia a ciclos
# ---------------------------------------------------------------------------
def build_index(loops: Sequence[Loop]) -> dict[str, dict[str, list[Loop]]]:
    by_tf: dict[str, list[Loop]] = defaultdict(list)
    by_operon: dict[str, list[Loop]] = defaultdict(list)
    by_metabolite: dict[str, list[Loop]] = defaultdict(list)
    by_enzyme: dict[str, list[Loop]] = defaultdict(list)
    by_condition: dict[str, list[Loop]] = defaultdict(list)
    for loop in loops:
        by_tf[loop.tf_key].append(loop)
        for key in loop.operon_keys:
            by_operon[key].append(loop)
        if loop.metabolite_key:
            by_metabolite[loop.metabolite_key].append(loop)
        if loop.enzyme_key:
            by_enzyme[loop.enzyme_key].append(loop)
        if loop.condition_key:
            by_condition[loop.condition_key].append(loop)
    return {
        "tf": {key: list(value) for key, value in by_tf.items()},
        "operon": {key: list(value) for key, value in by_operon.items()},
        "metabolite": {key: list(value) for key, value in by_metabolite.items()},
        "enzyme": {key: list(value) for key, value in by_enzyme.items()},
        "condition": {key: list(value) for key, value in by_condition.items()},
    }


def _narrow(
        candidates: Sequence[Loop],
        *,
        operon_keys: Iterable[str] = (),
        metabolite_key: str = "",
        condition_key: str = "",
) -> list[Loop]:
    """Elige ciclos por especificidad; si hay ambigüedad y no hay clave, no
    se reparte la misma evidencia entre varios lazos."""
    candidates = list(candidates)
    keys = {key for key in operon_keys if key}
    if keys:
        hit = [loop for loop in candidates if loop.operon_keys & keys]
        if hit:
            return hit
    if metabolite_key:
        hit = [loop for loop in candidates
               if loop.metabolite_key == metabolite_key]
        if hit:
            return hit
    if condition_key:
        hit = [loop for loop in candidates
               if loop.condition_key == condition_key]
        if hit:
            return hit
    # Si la evidencia trae una clave específica y no coincide, no se reparte
    # por el simple hecho de que el TF tenga un único ciclo.
    if keys or metabolite_key or condition_key:
        return []
    return candidates if len(candidates) == 1 else []


def _attach_regulon(
        loops: Sequence[Loop], edges: Sequence[Mapping[str, Any]],
        index: Mapping[str, Mapping[str, list[Loop]]],
        info: dict[str, Any],
) -> None:
    for edge in edges:
        tf_key = _norm_tf(edge["tf"])
        candidates = index["tf"].get(tf_key, [])
        if not candidates:
            info["n_skipped"] += 1
            continue
        keys = _operon_keys(edge["target_operon"])
        keys.update(_operon_keys(edge.get("target_label", "")))
        targets = _narrow(candidates, operon_keys=keys)
        if not targets:
            info["n_skipped"] += 1
            continue
        raw = edge.get("raw") or {}
        direction = -1 if (_is_conflict(raw) or _is_negative(raw)) else 1
        reliability = _reliability(raw, default=0.75)
        if direction < 0:
            reliability = min(reliability, 0.60)
        for loop in targets:
            loop.add(
                "tf_operon", direction, reliability, "regulon.json",
                key=(f"{_norm_operon(edge['target_operon'])}"
                     f"|{edge.get('sign', '')}|{edge.get('status', '')}"),
                detail=(f"target_operon={edge['target_operon']}"
                        f"|sign={edge.get('sign', '')}"
                        f"|status={edge.get('status', '')}"
                        f"|confidence={edge.get('confidence', '')}"),
            )
        info["n_used"] += 1


def _attach_effector_consensus(
        loops: Sequence[Loop], rows: Sequence[Mapping[str, Any]],
        index: Mapping[str, Mapping[str, list[Loop]]],
        info: dict[str, Any],
) -> None:
    for row in rows:
        if _is_non_evidence(row):
            info["n_skipped"] += 1
            continue
        tf = _display_tf(_first(row, "tf", "regulator", "reference_tf"))
        candidates = index["tf"].get(_norm_tf(tf), [])
        if not candidates:
            info["n_skipped"] += 1
            continue
        effector = _first(row, "effector", "ligand", "metabolite")
        condition = _first(row, "condition", "environment")
        effector_type = _first(row, "effector_type", "type").casefold()
        is_condition = (effector_type == "condition"
                        or (condition and not effector)
                        or (not effector_type and _norm_text(effector) in {
                            "oxygen", "o2", "anaerobic", "aerobic"}))
        channel = "condition" if is_condition else "ligand"
        target_text = condition if is_condition and condition else effector
        target_key = _norm_metabolite(target_text)
        if not target_key:
            info["n_skipped"] += 1
            continue
        targets = _narrow(
            candidates,
            metabolite_key=target_key if channel == "ligand" else "",
            condition_key=target_key if channel == "condition" else "",
        )
        if (not targets and len(candidates) == 1
                and not candidates[0].metabolite_key
                and not candidates[0].condition_key):
            # El ciclo no declara ligando/condición: la evidencia del TF
            # puede aportar esa identidad sin repartirse entre varios lazos.
            targets = candidates
        if not targets:
            info["n_skipped"] += 1
            continue
        conflict = _is_conflict(row) or _is_negative(row)
        direction = -1 if conflict else 1
        reliability = _reliability(row, default=0.65)
        if conflict:
            reliability = min(reliability, 0.60)
        for loop in targets:
            loop.add(
                channel, direction, reliability, "effector_consensus",
                key=(f"{target_key}|{_first(row, 'sign')}"
                     f"|{_first(row, 'status')}|{int(conflict)}"),
                detail=(f"effector={target_text}"
                        f"|type={effector_type or 'unknown'}"
                        f"|sign={_first(row, 'sign')}"
                        f"|status={_first(row, 'status')}"
                        f"|claim={_first(row, 'claim_level')}"),
            )
        info["n_used"] += 1


def _attach_ligand_pathway(
        loops: Sequence[Loop], rows: Sequence[Mapping[str, Any]],
        index: Mapping[str, Mapping[str, list[Loop]]],
        info: dict[str, Any],
) -> None:
    for row in rows:
        if _is_non_evidence(row):
            info["n_skipped"] += 1
            continue
        tf = _display_tf(_first(row, "tf", "regulator"))
        candidates = index["tf"].get(_norm_tf(tf), [])
        if not candidates:
            info["n_skipped"] += 1
            continue
        ligand = _first(row, "ligand", "effector")
        metabolite = _first(row, "metabolite", "compound")
        target_key = _norm_metabolite(metabolite or ligand)
        if not target_key:
            info["n_skipped"] += 1
            continue
        operon_id = _first(row, "operon_id", "target_operon", "operon")
        targets = _narrow(candidates, operon_keys=_operon_keys(operon_id),
                          metabolite_key=target_key)
        if not targets:
            info["n_skipped"] += 1
            continue
        conflict = _is_conflict(row) or _is_negative(row)
        direction = -1 if conflict else 1
        reliability = _reliability(row, default=0.60)
        if conflict:
            reliability = min(reliability, 0.60)
        for loop in targets:
            loop.add(
                "ligand", direction, reliability, "ligand_pathway_match",
                key=f"{target_key}|{int(conflict)}",
                detail=(f"ligand={ligand}|metabolite={metabolite}"
                        f"|operon={operon_id}"
                        f"|direction={_first(row, 'direction')}"
                        f"|match={_first(row, 'match_level')}"
                        f"|score={_first(row, 'score')}"),
            )
        info["n_used"] += 1


def _reaction_direction(role: str, cycle_type: str) -> int:
    role = role.casefold()
    sensing = cycle_type.casefold() in {
        "sensing_transport", "sensing_environment", "redox_sensing",
    }
    if sensing:
        return 1 if role == "consume" else -1
    return 1 if role == "product" else -1


def _attach_reactions(
        loops: Sequence[Loop], rows: Sequence[Mapping[str, Any]],
        index: Mapping[str, Mapping[str, list[Loop]]],
        info: dict[str, Any],
) -> None:
    for row in rows:
        if _is_non_evidence(row):
            info["n_skipped"] += 1
            continue
        role = _first(row, "role", "direction_role").casefold()
        if role not in {"product", "consume"}:
            info["n_skipped"] += 1
            continue
        metabolite = _first(row, "metabolite", "compound", "ligand")
        metabolite_key = _norm_metabolite(metabolite)
        if not metabolite_key:
            info["n_skipped"] += 1
            continue
        ec = _first(row, "ec", "ec_number", "enzyme")
        reaction = _first(row, "reaction_id", "rhea_id", "reaction")
        candidates: list[Loop] = []
        if ec:
            candidates = list(index["enzyme"].get(_norm_enzyme(ec), []))
        if not candidates:
            candidates = list(index["metabolite"].get(metabolite_key, []))
        if not candidates:
            info["n_skipped"] += 1
            continue
        targets = [loop for loop in candidates
                   if not loop.metabolite_key
                   or loop.metabolite_key == metabolite_key]
        if not targets:
            info["n_skipped"] += 1
            continue
        for loop in targets:
            direction = _reaction_direction(role, loop.cycle_type)
            reliability = {
                "edge": 0.70, "consume": 0.65, "transport_reaction": 0.50,
            }.get(_first(row, "status").casefold(), 0.60)
            loop.add(
                "reaction", direction, reliability, "metabolic_edges",
                key=(f"{_norm_enzyme(ec)}|{reaction}|{metabolite_key}|{role}"),
                detail=(f"ec={ec}|reaction={reaction}"
                        f"|metabolite={metabolite}|role={role}"
                        f"|status={_first(row, 'status')}"),
            )
        info["n_used"] += 1


def _attach_transport(
        loops: Sequence[Loop], rows: Sequence[Mapping[str, Any]],
        index: Mapping[str, Mapping[str, list[Loop]]],
        info: dict[str, Any],
) -> None:
    for row in rows:
        if _is_non_evidence(row):
            info["n_skipped"] += 1
            continue
        metabolite = _first(row, "metabolite", "substrate", "ligand",
                            "compound")
        metabolite_key = _norm_metabolite(metabolite)
        if not metabolite_key:
            info["n_skipped"] += 1
            continue
        candidates = index["metabolite"].get(metabolite_key, [])
        if not candidates:
            info["n_skipped"] += 1
            continue
        score = _score(_first(row, "score", "confidence", "probability"))
        if score is None or score <= 0:
            info["n_skipped"] += 1
            continue
        conflict = _is_conflict(row) or _is_negative(row)
        direction = -1 if conflict else 1
        reliability = min(score, 0.60) if conflict else score
        for loop in candidates:
            loop.add(
                "transport", direction, reliability, "transport_inference",
                key=(f"{metabolite_key}|{_first(row, 'direction')}"
                     f"|{int(conflict)}"),
                detail=(f"metabolite={metabolite}"
                        f"|direction={_first(row, 'direction')}"
                        f"|score={score:.3f}"
                        f"|status={_first(row, 'status')}"),
            )
        info["n_used"] += 1


def _attach_condition_edges(
        loops: Sequence[Loop], rows: Sequence[Mapping[str, Any]],
        index: Mapping[str, Mapping[str, list[Loop]]],
        info: dict[str, Any],
) -> None:
    """Aporta condición/entorno del TF; no cierra el ciclo."""
    for row in rows:
        if _is_non_evidence(row):
            info["n_skipped"] += 1
            continue
        tf_key = _norm_tf(_first(row, "tf", "regulator"))
        if not tf_key:
            info["n_skipped"] += 1
            continue
        candidates = index["tf"].get(tf_key, [])
        if not candidates:
            info["n_skipped"] += 1
            continue
        status = _first(row, "status").casefold()
        conflict = _is_conflict(row) or _is_negative(row)
        direction = -1 if conflict else 1
        reliability = {"reference": 0.85, "candidate": 0.55}.get(
            status, 0.45)
        for loop in candidates:
            loop.add(
                "condition", direction, reliability, "condition_edges",
                key=(f"{tf_key}|{_first(row, 'condition')}"
                     f"|{_first(row, 'sign')}|{int(conflict)}"),
                detail=(f"condition={_first(row, 'condition')}"
                        f"|metabolite={_first(row, 'metabolite')}"
                        f"|sign={_first(row, 'sign')}|status={status}"),
            )
        info["n_used"] += 1


def _attach_ptm_evidence(
        loops: Sequence[Loop], rows: Sequence[Mapping[str, Any]],
        index: Mapping[str, Mapping[str, list[Loop]]],
        info: dict[str, Any],
) -> None:
    """Aporta estado fosforilado candidato, sin demostrar unión."""
    for row in rows:
        if _is_non_evidence(row):
            info["n_skipped"] += 1
            continue
        tf_key = _norm_tf(_first(row, "tf", "regulator"))
        if not tf_key:
            info["n_skipped"] += 1
            continue
        candidates = index["tf"].get(tf_key, [])
        if not candidates:
            info["n_skipped"] += 1
            continue
        status = _first(row, "status").casefold()
        if status not in {"candidate", "reference", "supported"}:
            info["n_skipped"] += 1
            continue
        reliability = 0.55
        for loop in candidates:
            loop.add(
                "ptm", 1, reliability, "ptm_evidence",
                key=(f"{tf_key}|{_first(row, 'domain')}"
                     f"|{_first(row, 'residue')}"),
                detail=(f"domain={_first(row, 'domain')}"
                        f"|residue={_first(row, 'residue')}"
                        f"|kinase={_first(row, 'kinase')}"
                        f"|status={status}"),
            )
        info["n_used"] += 1


def _attach_structure(
        loops: Sequence[Loop], rows: Sequence[Mapping[str, Any]],
        index: Mapping[str, Mapping[str, list[Loop]]],
        info: dict[str, Any],
) -> None:
    """Marca contacto estructural PDB mapeado a un TF; no especificidad."""
    for row in rows:
        if _is_non_evidence(row):
            info["n_skipped"] += 1
            continue
        tf_key = _norm_tf(_first(row, "tf", "regulator"))
        if not tf_key:
            info["n_skipped"] += 1
            continue
        candidates = index["tf"].get(tf_key, [])
        if not candidates:
            info["n_skipped"] += 1
            continue
        status = _first(row, "status").casefold()
        if status not in {"candidate", "observed", "structural_match"}:
            info["n_skipped"] += 1
            continue
        identity = _score(_first(row, "identity")) or 0.0
        coverage = _score(_first(row, "coverage")) or 0.0
        reliability = max(0.0, min(0.60, 0.30 * identity + 0.30 * coverage))
        if reliability <= 0:
            info["n_skipped"] += 1
            continue
        for loop in candidates:
            loop.add(
                "structure", 1, reliability, "dna_interface_mapping",
                key=(f"{tf_key}|{_first(row, 'pdb_id')}"
                     f"|{_first(row, 'chain')}"),
                detail=(f"pdb={_first(row, 'pdb_id')}"
                        f"|chain={_first(row, 'chain')}"
                        f"|identity={identity:.3f}"
                        f"|coverage={coverage:.3f}"
                        f"|status={status}"),
            )
        info["n_used"] += 1


def _attach_sign(
        loops: Sequence[Loop], rows: Sequence[Mapping[str, Any]],
        index: Mapping[str, Mapping[str, list[Loop]]],
        info: dict[str, Any],
) -> None:
    for row in rows:
        if _is_non_evidence(row):
            info["n_skipped"] += 1
            continue
        tf = _display_tf(_first(row, "tf", "regulator"))
        candidates = index["tf"].get(_norm_tf(tf), [])
        if not candidates:
            info["n_skipped"] += 1
            continue
        sign_target = _parse_sign(_first(row, "sign_target"))
        sign_effector = _parse_sign(_first(row, "sign_effector"))
        cycle_sign = _parse_sign(_first(row, "cycle_sign", "sign"))
        if not cycle_sign:
            cycle_sign = _sign_product(sign_target, sign_effector)
        if not cycle_sign:
            info["n_skipped"] += 1
            continue
        effector = _first(row, "effector", "ligand", "metabolite")
        target_key = _norm_metabolite(effector)
        targets = _narrow(candidates, metabolite_key=target_key,
                          condition_key=_norm_text(effector))
        if not targets and len(candidates) == 1:
            # El signo normalizado es una propiedad del TF; si el ciclo es
            # único, se enlaza aunque la etiqueta del efector no coincida.
            targets = candidates
        if not targets:
            info["n_skipped"] += 1
            continue
        conflict = _is_conflict(row) or _is_negative(row)
        for loop in targets:
            if conflict:
                direction = -1
            elif loop.sign_product:
                direction = 1 if cycle_sign == loop.sign_product else -1
            else:
                direction = 1
            reliability = _reliability(row, default=0.65)
            if conflict:
                reliability = min(reliability, 0.60)
            loop.add(
                "sign", direction, reliability, "sign_normalization",
                key=(f"{cycle_sign}|{sign_target}|{sign_effector}"
                     f"|{int(conflict)}"),
                detail=(f"effector={effector}|cycle_sign={cycle_sign}"
                        f"|sign_target={sign_target}"
                        f"|sign_effector={sign_effector}"
                        f"|status={_first(row, 'status')}"),
            )
        info["n_used"] += 1


# ---------------------------------------------------------------------------
# Bootstrap determinista y estado
# ---------------------------------------------------------------------------
def _percentile(values: Sequence[float], q: float) -> float:
    """Percentil con interpolación lineal; ``values`` debe estar ordenado."""
    if not values:
        return 0.0
    if len(values) == 1:
        return float(values[0])
    position = (len(values) - 1) * max(0.0, min(1.0, q))
    lower = int(math.floor(position))
    upper = int(math.ceil(position))
    if lower == upper:
        return float(values[lower])
    fraction = position - lower
    return float(values[lower] * (1.0 - fraction) +
                 values[upper] * fraction)


def bootstrap_ci(
        contributions: Sequence[Contribution],
        weights: Mapping[str, float],
        *,
        iterations: int = DEFAULT_BOOTSTRAP_ITERATIONS,
        seed: int = DEFAULT_BOOTSTRAP_SEED,
        unit: str = DEFAULT_BOOTSTRAP_UNIT,
        ci_level: float = DEFAULT_CI_LEVEL,
) -> tuple[float, float, float]:
    """Intervalo determinista de ``net_support``.

    ``unit="evidence"`` remuestrea los aportes ``v_e``.
    ``unit="channel"`` remuestrea la masa neta de cada canal.
    Devuelve ``(net, lower, upper)`` redondeados a 6 decimales.
    """
    if unit not in BOOTSTRAP_UNITS:
        raise ValueError(f"unidad de bootstrap inválida: {unit!r}")
    values = [item.value(weights) for item in contributions
              if item.direction != 0 and item.reliability > 0]
    net = round(sum(values), 6)
    if unit == "channel":
        channel_net: dict[str, float] = defaultdict(float)
        for item in contributions:
            if item.direction == 0 or item.reliability <= 0:
                continue
            channel_net[item.channel] += item.value(weights)
        units = [round(value, 12) for value in channel_net.values()]
    else:
        units = [round(value, 12) for value in values]
    if not units:
        return net, 0.0, 0.0
    units.sort()
    iterations = max(2, int(iterations))
    rng = random.Random(int(seed))
    n = len(units)
    replicates = [0.0] * iterations
    for index in range(iterations):
        total = 0.0
        for _ in range(n):
            total += units[rng.randrange(n)]
        replicates[index] = total
    replicates.sort()
    alpha = (1.0 - max(0.0, min(1.0, float(ci_level)))) / 2.0
    lower = _percentile(replicates, alpha)
    upper = _percentile(replicates, 1.0 - alpha)
    # El IC percentil contiene la masa observada; se explicita para que un
    # consumidor nunca vea lower > net > upper por interpolación discreta.
    lower = min(lower, net)
    upper = max(upper, net)
    return net, round(lower, 6), round(upper, 6)


MIN_NET_SUPPORT = 0.05


def _status(loop: Loop, net: float, lower: float, upper: float,
            n_contributions: int, n_channels: int = 0) -> str:
    if n_contributions == 0:
        return (STATUS_TOPOLOGICAL_ONLY if loop.topology_present
                else STATUS_INSUFFICIENT)
    # El criterio es la dirección neta, no que el IC cruce cero.
    # Un ciclo incompleto no se eleva: la topología falta una pieza.
    if net >= MIN_NET_SUPPORT and n_channels >= 3:
        return STATUS_SUPPORTED
    if net <= -MIN_NET_SUPPORT:
        return STATUS_CONTRADICTED
    return STATUS_UNDETERMINED


def _channel_tops(contributions: Sequence[Contribution],
                  weights: Mapping[str, float]) -> tuple[str, str]:
    positive: dict[str, float] = defaultdict(float)
    negative: dict[str, float] = defaultdict(float)
    for item in contributions:
        value = item.value(weights)
        if value > 0:
            positive[item.channel] += value
        elif value < 0:
            negative[item.channel] -= value
    def top(values: Mapping[str, float]) -> str:
        if not values:
            return ""
        best = max(values.values())
        names = [name for name in CHANNEL_ORDER
                 if name in values and abs(values[name] - best) < 1e-12]
        return ";".join(f"{name}={values[name]:.3f}" for name in names)
    return top(positive), top(negative)


def _evidence_text(loop: Loop, weights: Mapping[str, float]) -> str:
    topology = (f"topology|present={'yes' if loop.topology_present else 'no'}"
                f"|n_edges={loop.n_edges}|n_missing={loop.n_missing}")
    if loop.missing:
        topology += f"|missing={_safe_value(loop.missing)}"
    ordered = sorted(
        loop.contributions,
        key=lambda item: (CHANNEL_ORDER.index(item.channel),
                          item.source, item.detail),
    )
    items = [topology]
    for item in ordered[:MAX_EVIDENCE_ITEMS]:
        value = item.value(weights)
        items.append(
            f"{item.channel}|d={item.direction:+d}"
            f"|r={item.reliability:.3f}|w={weights[item.channel]:.3f}"
            f"|v={value:+.3f}|source={item.source}|{item.detail}")
    if len(ordered) > MAX_EVIDENCE_ITEMS:
        items.append(f"...(+{len(ordered) - MAX_EVIDENCE_ITEMS})")
    return ";".join(items)


def row_for_loop(
        loop: Loop, weights: Mapping[str, float], *,
        iterations: int = DEFAULT_BOOTSTRAP_ITERATIONS,
        seed: int = DEFAULT_BOOTSTRAP_SEED,
        unit: str = DEFAULT_BOOTSTRAP_UNIT,
        ci_level: float = DEFAULT_CI_LEVEL,
) -> dict[str, Any]:
    contributions = loop.contributions
    # Agregación por canal: una evidencia fuerte por canal, no una por fila.
    # Evita que docenas de reacciones del mismo metabolito inflen el soporte.
    by_channel: dict[str, list[float]] = {}
    for item in contributions:
        by_channel.setdefault(item.channel, []).append(item.value(weights))
    support = round(sum(max(values) if max(values) > 0 else 0.0
                        for values in by_channel.values()), 6)
    conflict = round(sum(max((-value for value in values if value < 0),
                             default=0.0)
                         for values in by_channel.values()), 6)
    _, lower, upper = bootstrap_ci(
        contributions, weights, iterations=iterations, seed=seed,
        unit=unit, ci_level=ci_level)
    net = round(support - conflict, 6)
    lower = min(lower, net)
    upper = max(upper, net)
    n_channels = len({item.channel for item in contributions
                      if item.direction != 0 and item.reliability > 0})
    status = _status(loop, net, lower, upper, len(contributions), n_channels)
    top_positive, top_negative = _channel_tops(contributions, weights)
    return {
        "genome": loop.genome,
        "loop_id": loop.loop_id,
        "tf": loop.tf,
        "cycle_type": loop.cycle_type,
        "status": status,
        "net_support": f"{net:.6f}",
        "support_mass": f"{support:.6f}",
        "conflict_mass": f"{conflict:.6f}",
        "n_channels": str(n_channels),
        "lower_ci": f"{lower:.6f}",
        "upper_ci": f"{upper:.6f}",
        "top_positive": top_positive,
        "top_negative": top_negative,
        "evidence": _evidence_text(loop, weights),
        "claim_level": CLAIM_LEVEL,
    }


# ---------------------------------------------------------------------------
# Construcción del resultado
# ---------------------------------------------------------------------------
def _load_table(out_root: Path, genome: str, key: str) -> tuple[
        list[dict[str, str]], dict[str, Any]]:
    subdir, filename = INPUT_SPECS[key]
    path = Path(out_root) / subdir / genome / filename
    rows = read_tsv(path)
    return rows, {
        "path": str(path), "present": path.is_file(),
        "n_rows": len(rows), "n_used": 0, "n_skipped": 0,
    }


def build(
        out_root: Path,
        genome: str,
        data_root: Path | None = None,
        *,
        weights: Mapping[str, Any] | None = None,
        bootstrap_iterations: int = DEFAULT_BOOTSTRAP_ITERATIONS,
        bootstrap_seed: int = DEFAULT_BOOTSTRAP_SEED,
        bootstrap_unit: str = DEFAULT_BOOTSTRAP_UNIT,
        ci_level: float = DEFAULT_CI_LEVEL,
        use_regulon: bool = True,
        dedupe_evidence: bool = True,
) -> dict[str, Any]:
    """Construye la tabla vectorial y su resumen para un genoma.

    No escribe nada: ``run_fn`` se encarga de publicar los TSV/JSON.
    """
    genome = _valid_genome(genome)
    out_root = Path(out_root)
    data_root = (Path(data_root) if data_root is not None
                 else out_root.parent / "data")
    resolved = resolve_weights(weights)
    iterations = max(2, min(int(bootstrap_iterations), 100000))
    seed = int(bootstrap_seed)
    ci_level = max(0.0, min(1.0, float(ci_level)))
    if bootstrap_unit not in BOOTSTRAP_UNITS:
        raise ValueError(f"unidad de bootstrap inválida: {bootstrap_unit!r}")
    warnings: list[str] = []

    loops, cycles_info, cycle_warnings = load_cycles(
        out_root / INPUT_SPECS["cycles"][0] / genome /
        INPUT_SPECS["cycles"][1], genome)
    warnings.extend(cycle_warnings)
    infos: dict[str, dict[str, Any]] = {"cycles": cycles_info}

    tables: dict[str, list[dict[str, str]]] = {}
    for key in ("effector_consensus", "ligand_pathway_match",
                "metabolic_edges", "transport_inference",
                "sign_normalization", "condition_edges", "ptm_evidence",
                "dna_interface_mapping"):
        rows, info = _load_table(out_root, genome, key)
        tables[key] = rows
        infos[key] = info

    regulon_path = data_root / REGULON_SPEC[0] / genome / REGULON_SPEC[1]
    if use_regulon:
        regulon_edges, regulon_info, regulon_warnings = load_regulon(
            regulon_path, genome)
        warnings.extend(regulon_warnings)
    else:
        regulon_edges = []
        regulon_info = {
            "path": str(regulon_path), "present": regulon_path.is_file(),
            "n_rows": 0, "n_used": 0, "n_skipped": 0, "disabled": True,
        }
        warnings.append(
            "use_regulon=false: no se lee regulon.json; el canal tf_operon "
            "queda vacío para este genoma.")
    infos["regulon"] = regulon_info

    for loop in loops:
        loop.dedupe = bool(dedupe_evidence)
    index = build_index(loops)
    if use_regulon:
        _attach_regulon(loops, regulon_edges, index, regulon_info)
    _attach_effector_consensus(
        loops, tables["effector_consensus"], index,
        infos["effector_consensus"])
    _attach_ligand_pathway(
        loops, tables["ligand_pathway_match"], index,
        infos["ligand_pathway_match"])
    _attach_reactions(
        loops, tables["metabolic_edges"], index, infos["metabolic_edges"])
    _attach_transport(
        loops, tables["transport_inference"], index,
        infos["transport_inference"])
    _attach_sign(
        loops, tables["sign_normalization"], index,
        infos["sign_normalization"])
    _attach_condition_edges(
        loops, tables["condition_edges"], index, infos["condition_edges"])
    _attach_ptm_evidence(
        loops, tables["ptm_evidence"], index, infos["ptm_evidence"])
    _attach_structure(
        loops, tables["dna_interface_mapping"], index,
        infos["dna_interface_mapping"])

    if not dedupe_evidence:
        # La deduplicación es una regla del módulo; si se desactiva, se
        # conservan duplicados pero se advierte de la inflación de masa.
        warnings.append(
            "dedupe_evidence=false: las filas repetidas inflan support_mass/"
            "conflict_mass; no se recomienda para calibración.")

    rows = [
        row_for_loop(
            loop, resolved, iterations=iterations, seed=seed,
            unit=bootstrap_unit, ci_level=ci_level)
        for loop in sorted(loops, key=lambda item: (
            item.tf_key, item.loop_id))
    ]
    summary = _summary(
        genome, loops, rows, infos, warnings,
        weights=resolved, weights_source=("override" if weights else "default"),
        bootstrap_iterations=iterations, bootstrap_seed=seed,
        bootstrap_unit=bootstrap_unit, ci_level=ci_level,
        use_regulon=use_regulon, dedupe_evidence=dedupe_evidence)
    return {
        "genome": genome,
        "rows": rows,
        "summary": summary,
        "loops": loops,
    }


def _summary(
        genome: str,
        loops: Sequence[Loop],
        rows: Sequence[Mapping[str, Any]],
        infos: Mapping[str, Mapping[str, Any]],
        warnings: Sequence[str],
        *,
        weights: Mapping[str, float],
        weights_source: str,
        bootstrap_iterations: int,
        bootstrap_seed: int,
        bootstrap_unit: str,
        ci_level: float,
        use_regulon: bool,
        dedupe_evidence: bool,
) -> dict[str, Any]:
    by_status = Counter(row["status"] for row in rows)
    by_cycle_type = Counter(row["cycle_type"] for row in rows)
    by_n_channels = Counter(int(row["n_channels"]) for row in rows)
    n_evidence = sum(len(loop.contributions) for loop in loops)
    n_positive = sum(1 for loop in loops for item in loop.contributions
                     if item.direction > 0)
    n_negative = sum(1 for loop in loops for item in loop.contributions
                     if item.direction < 0)
    n_conflict_rows = sum(1 for row in rows
                          if float(row["conflict_mass"]) > 0)
    cycles_present = bool(infos["cycles"]["present"])
    any_input = any(info["present"] and not info.get("disabled")
                    for key, info in infos.items() if key != "cycles")
    warnings = list(dict.fromkeys(warnings))
    warnings.append(
        "claim_level=convergent_support: la evidencia acumulada no cierra "
        "ningún ciclo; 'closed' no existe en esta tabla.")
    warnings.append(
        "No hay gold universal de ciclos regulatorios; benchmark "
        "partial/no_gold y sin F1.")
    if not cycles_present:
        warnings.append(
            "Sin cycles.tsv la salida queda vacía: no se inventan loop_id.")
    elif not rows:
        warnings.append(
            "cycles.tsv está presente pero no produjo filas utilizables.")
    if cycles_present and not any_input:
        warnings.append(
            "No hay tablas de evidencia; los ciclos solo pueden quedar "
            "topological_only/insufficient.")
    for key, info in infos.items():
        if key in {"cycles", "regulon"}:
            continue
        if info.get("present") and info.get("n_rows", 0) > 0 \
                and info.get("n_used", 0) == 0:
            warnings.append(
                f"{key}: la tabla está presente pero ninguna fila se enlazó "
                "a un ciclo; no se inventan lazos.")
    if use_regulon and not infos["regulon"]["present"]:
        warnings.append(
            "regulon.json no está disponible; el canal tf_operon queda "
            "vacío para este genoma.")
    if dedupe_evidence and n_evidence:
        warnings.append(
            "Las evidencias repetidas se deduplicaron por canal/fuente/"
            "dirección antes de sumar masa.")

    if rows:
        status = "ok"
    elif cycles_present:
        status = "no_rows"
    elif any_input:
        status = "no_cycles"
    else:
        status = "no_inputs"
    return {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "status": status,
        "claim_level": CLAIM_LEVEL,
        "claim_levels": list(CLAIM_LEVELS),
        "closure_policy": "never_closed",
        "no_closed": True,
        "rules": list(RULES),
        "status_rules": dict(STATUS_RULES),
        "channels": list(CHANNEL_ORDER),
        "weights": {key: round(float(weights[key]), 6)
                    for key in CHANNEL_ORDER},
        "weights_sum": round(sum(weights.values()), 10),
        "weights_source": weights_source,
        "statuses": list(STATUSES),
        "bootstrap": {
            "iterations": int(bootstrap_iterations),
            "seed": int(bootstrap_seed),
            "unit": bootstrap_unit,
            "ci_level": float(ci_level),
            "deterministic": True,
        },
        "inputs": {key: dict(value) for key, value in infos.items()},
        "n_inputs_present": sum(1 for info in infos.values()
                                if info.get("present")
                                and not info.get("disabled")),
        "n_loops": len(loops),
        "n_rows": len(rows),
        "n_evidence": n_evidence,
        "n_positive_evidence": n_positive,
        "n_negative_evidence": n_negative,
        "n_conflict_rows": n_conflict_rows,
        "n_channels": len({item.channel for loop in loops
                           for item in loop.contributions}),
        "n_supported": by_status.get(STATUS_SUPPORTED, 0),
        "n_contradicted": by_status.get(STATUS_CONTRADICTED, 0),
        "n_undetermined": by_status.get(STATUS_UNDETERMINED, 0),
        "n_insufficient": by_status.get(STATUS_INSUFFICIENT, 0),
        "n_topological_only": by_status.get(STATUS_TOPOLOGICAL_ONLY, 0),
        "by_status": dict(sorted(by_status.items())),
        "by_cycle_type": dict(sorted(by_cycle_type.items())),
        "by_n_channels": {str(key): value
                          for key, value in sorted(by_n_channels.items())},
        "benchmark": dict(BENCHMARK),
        "limitations": list(LIMITATIONS),
        "warnings": warnings,
    }


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    if not root.exists():
        return ModuleStatus(False, ("Falta data_root.",))
    found: list[str] = []
    for out in (root.parent / "out", root / "out"):
        if not out.exists():
            continue
        for subdir, filename in INPUT_SPECS.values():
            path = out / subdir
            if path.exists() and str(path) not in found:
                found.append(str(path))
        for subdir, filename in (REGULON_SPEC,):
            path = root / subdir
            if path.exists() and str(path) not in found:
                found.append(str(path))
    return ModuleStatus(
        True,
        detail={
            "hint": ("todas las entradas son opcionales; sin cycles.tsv no "
                     "se inventan lazos y la tabla queda vacía"),
            "found": found,
        },
    )


def _parse_weight_overrides(value: Any) -> dict[str, Any]:
    if not value:
        return {}
    if isinstance(value, Mapping):
        return dict(value)
    text = _text(value)
    if not text:
        return {}
    try:
        payload = json.loads(text)
    except ValueError as exc:
        raise ValueError(
            "weight_overrides debe ser un objeto JSON, por ejemplo "
            '{"tf_operon": 0.25}') from exc
    if not isinstance(payload, Mapping):
        raise ValueError("weight_overrides debe ser un objeto JSON.")
    return dict(payload)


@credit("SRC:regulondb", "SRC:prodoric", "SRC:regprecise", "SRC:uniprot", "SRC:go", "SRC:pdb", role="curaduría y anotación")
@credit("SRC:rhea", "SRC:kegg", "SRC:chebi", role="reacciones y rutas")
def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    genome_text = _text(genome)
    if not genome_text:
        return ModuleResult(MODULE_ID, False,
                            error="Selecciona un genoma.")
    config = dict(ctx.config or {})
    try:
        overrides = _parse_weight_overrides(config.get("weight_overrides"))
        if not overrides and _option_bool(
                config.get("use_calibrated_weights", True)):
            calib = (Path(ctx.out_root) / MODULE_ID /
                     "calibrated_weights.json")
            if calib.is_file():
                try:
                    payload = json.loads(calib.read_text(encoding="utf-8"))
                    weights = payload.get("weights") or {}
                    if isinstance(weights, Mapping):
                        overrides = dict(weights)
                except (OSError, ValueError):
                    overrides = {}
        result = build(
            Path(ctx.out_root), genome_text, Path(ctx.data_root),
            weights=overrides or None,
            bootstrap_iterations=int(config.get(
                "bootstrap_iterations", DEFAULT_BOOTSTRAP_ITERATIONS)),
            bootstrap_seed=int(config.get(
                "bootstrap_seed", DEFAULT_BOOTSTRAP_SEED)),
            bootstrap_unit=_text(config.get(
                "bootstrap_unit", DEFAULT_BOOTSTRAP_UNIT)),
            ci_level=float(config.get("ci_level", DEFAULT_CI_LEVEL)),
            use_regulon=_option_bool(config.get("use_regulon", True)),
            dedupe_evidence=_option_bool(config.get("dedupe_evidence", True)),
        )
    except (ValueError, OSError, TypeError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))

    outdir = Path(ctx.out_root) / MODULE_ID / genome_text
    outdir.mkdir(parents=True, exist_ok=True)
    table_path = outdir / "evidence_vectors.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(table_path, result["rows"])
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [table_path, summary_path]
    summary = result["summary"]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"edges": table_path, "table": table_path,
                 "summary": summary_path},
        metrics={
            "n_rows": summary["n_rows"],
            "n_supported": summary["n_supported"],
            "n_contradicted": summary["n_contradicted"],
            "n_undetermined": summary["n_undetermined"],
            "n_insufficient": summary["n_insufficient"],
            "n_topological_only": summary["n_topological_only"],
            "n_evidence": summary["n_evidence"],
            "n_conflict_rows": summary["n_conflict_rows"],
        },
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba sintética, sin red, datos reales ni escritura fuera de tmp."""
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        out = root / "out"
        data = root / "data"
        genome = "g1"
        _write_synthetic(out, data, genome)
        result = build(out, genome, data)
        rows = result["rows"]
        assert rows, "la autoprueba esperaba filas"
        assert all(set(row) == set(OUTPUT_COLUMNS) for row in rows)
        assert all(row["claim_level"] == CLAIM_LEVEL for row in rows)
        assert all(row["status"] in STATUSES for row in rows)
        assert not any(row["status"] == "closed" for row in rows)
        by_tf = {row["tf"]: row for row in rows}
        assert by_tf["TrpR"]["status"] == STATUS_SUPPORTED, by_tf["TrpR"]
        assert by_tf["FNR"]["status"] == STATUS_UNDETERMINED, by_tf["FNR"]
        assert by_tf["PerR"]["status"] == STATUS_CONTRADICTED, by_tf["PerR"]
        assert float(by_tf["PerR"]["net_support"]) < 0, by_tf["PerR"]
        assert by_tf["HapR"]["status"] == STATUS_TOPOLOGICAL_ONLY, by_tf["HapR"]
        assert by_tf["NoTopo"]["status"] == STATUS_INSUFFICIENT, by_tf["NoTopo"]
        assert float(by_tf["TrpR"]["support_mass"]) > 0
        assert float(by_tf["PerR"]["conflict_mass"]) > 0
        assert result["summary"]["benchmark"]["no_gold"] is True
    return ("evidence_vector_consensus OK: vector con signo, apoyo y "
            "conflicto separados, bootstrap determinista y sin 'closed'")


def _write_synthetic(out: Path, data: Path, genome: str) -> None:
    def table(path: Path, header: str, lines: list[str]) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(header + "\n" + ("\n".join(lines) + "\n"
                                         if lines else ""), encoding="utf-8")

    cycles_header = (
        "genome\tcycle_id\tcycle_type\tnodes\tedges\tsign_product\ttf\t"
        "operon\tenzyme\tmetabolite\tcondition\tn_edges\tn_missing\tmissing\t"
        "claim_level\tstatus"
    )
    table(
        out / "regulatory_cycles" / genome / "cycles.tsv", cycles_header,
        [
            # TrpR-like: ciclo documentado y coherente con las tablas.
            f"{genome}\trc:TrpR:1\tfeedback_metabolic\ttf:TrpR → operon:op1 "
            f"→ gene:g1 → reaction:4.2.1.20 → metabolite:L-tryptophan → "
            f"tf:TrpR\ttf:TrpR→operon:op1(tf_operon,-)\t-\tTrpR\top1\t"
            f"4.2.1.20\tL-tryptophan\t\t5\t0\tdocumented\ttopological_candidate",
            # FNR incomplete: topología con faltantes y evidencia en tensión.
            f"{genome}\tinc:FNR:1\tredox_sensing\tcondition:Oxygen → tf:FNR → "
            f"operon:op2 → ⇢ ? ⇢\tcondition:Oxygen→tf:FNR(sensed,+)\tunknown"
            f"\tFNR\top2\t\t\tOxygen\t3\t2\tenvironment→condition;"
            f"transporte:not_checked\tmixed\tincomplete",
            # PerR conflict: evidencia contraria dominante.
            f"{genome}\trc:PerR:1\tfeedback_metabolic\ttf:PerR → operon:op3 "
            f"→ gene:g3 → reaction:1.1.1.1 → metabolite:Fe → tf:PerR\t"
            f"tf:PerR→operon:op3(tf_operon,-)\tunknown\tPerR\top3\t1.1.1.1"
            f"\tFe\t\t4\t1\tsign:unknown\tmixed\ttopological_candidate",
            # HapR topological: solo topología.
            f"{genome}\trc:HapR:1\tfeedback_regulatory\ttf:HapR → operon:op4 "
            f"→ tf:HapR\ttf:HapR→operon:op4(tf_operon,+)\tunknown\tHapR\top4\t\t"
            f"\t\t2\t0\tdocumented\ttopological_candidate",
            # Sin topología ni evidencia: insuficiente.
            f"{genome}\tloop:NoTopo:1\tunknown\t\t\tunknown\tNoTopo\t\t\t"
            f"\t\t0\t0\t\tmixed\tno_data",
        ])
    table(
        out / "effector_consensus" / genome / "tf_effector_edges.tsv",
        "genome\ttf\teffector\teffector_type\tcondition\tsign\tstatus\t"
        "claim_level\tconflict\tsource",
        [
            f"{genome}\ttrpR\tL-tryptophan\tmetabolite\t\t-\tconsensus\t"
            f"curated_reference\tno\tRegulonDB",
            f"{genome}\tfnr\tOxygen\tcondition\tOxygen\t-\tconflict\t"
            f"curated_reference\tyes\tPRODORIC",
            f"{genome}\tperR\tFe\tmetabolite\t\t+\tconflict\t"
            f"curated_reference\tyes\tPRODORIC",
            f"{genome}\tperR\tH2O2\tmetabolite\t\t-\tconflict\t"
            f"curated_reference\tyes\tPRODORIC",
            f"{genome}\tperR\tMn\tmetabolite\t\t+\tconflict\t"
            f"curated_reference\tyes\tPRODORIC",
        ])
    table(
        out / "ligand_pathway_match" / genome / "ligand_pathway_match.tsv",
        "genome\ttf\tligand\toperon_id\tenzyme_gene\treaction\tmetabolite\t"
        "direction\tmatch_level\tscore\tevidence\tclaim_level\tstatus",
        [
            f"{genome}\tTrpR\tL-tryptophan\top1\ttrpA\tRHEA:1\t"
            f"L-tryptophan\tproduces\texact\t1.0\tsintetico\tsoft_match\t"
            f"candidate",
        ])
    table(
        out / "metabolic_edges" / genome / "reaction_metabolite.tsv",
        "genome\tgene\tprotein_id\tec\trhea_id\treaction_id\tdirection\t"
        "metabolite\trole\tsource\tevidence\tstatus",
        [
            f"{genome}\ttrpA\tP1\t4.2.1.20\tRHEA:1\tRHEA:1\tUN\t"
            f"L-tryptophan\tproduct\tsintetico\tsintetico\tedge",
        ])
    table(
        out / "transport_inference" / genome / "transport_inference.tsv",
        "genome\tgene\tprotein_id\tmetabolite\tdirection\ttransporter_family"
        "\tscore\treasons\tsource\tevidence\tclaim_level\tstatus",
        [
            f"{genome}\tmtr\tP2\tL-tryptophan\timport_candidate\tfamily\t"
            f"0.900\tsintetico\ttransport_inference\tsintetico\t"
            f"soft_inference\ttransport_candidate",
        ])
    table(
        out / "sign_normalization" / genome / "tf_sign_normalization.tsv",
        "genome\ttf\teffector\tsign_target\tsign_effector\tcycle_sign\t"
        "sign_semantics\tsources\tconflict\tevidence\tclaim_level\tstatus",
        [
            f"{genome}\tTrpR\tL-tryptophan\t-\t+\t-\tsintetico\t"
            f"sign_normalization\tno\tsintetico\tnormalized_prior\tnormalized",
        ])
    (data / "regulation" / genome).mkdir(parents=True, exist_ok=True)
    (data / "regulation" / genome / "regulon.json").write_text(
        json.dumps({
            "edges": [
                {"tf": "TrpR", "target_operon": "op1", "sign": "-",
                 "status": "validated", "confidence": "high",
                 "source": "documented", "evidence": "sintetico"},
                {"tf": "FNR", "target_operon": "op2", "sign": "+",
                 "status": "validated", "confidence": "high",
                 "source": "documented", "evidence": "sintetico"},
            ]
        }, ensure_ascii=False),
        encoding="utf-8")


MODULE = Module(
    id=MODULE_ID,
    name="Consenso vectorial con signo",
    summary=("Acumula evidencia a favor y en contra por canal (cycle_sign, "
             "tf_operon, reaction, ligand, transport, condition, sign) y "
             "publica support/conflict/net con bootstrap determinista; no "
             "emite 'closed'."),
    order=48,
    category="regulación",
    scope="species",
    modes=("species",),
    version=VERSION,
    options=(
        Option("bootstrap_iterations", "Iteraciones de bootstrap", "int",
               DEFAULT_BOOTSTRAP_ITERATIONS, min=100, max=20000,
               help="Remuestreos deterministas para lower_ci/upper_ci."),
        Option("bootstrap_seed", "Semilla del bootstrap", "int",
               DEFAULT_BOOTSTRAP_SEED, min=0, max=2147483647,
               help="Semilla fija: el mismo insumo produce el mismo IC."),
        Option("bootstrap_unit", "Unidad de bootstrap", "select",
               DEFAULT_BOOTSTRAP_UNIT, choices=BOOTSTRAP_UNITS,
               help="'evidence' remuestrea aportes; 'channel' remuestrea "
                    "canales."),
        Option("ci_level", "Nivel del intervalo", "float",
               DEFAULT_CI_LEVEL, min=0.5, max=0.999, step=0.005,
               help="Nivel del intervalo percentil determinista."),
        Option("use_regulon", "Usar regulón local", "bool", True,
               help="Lee data/regulation/<genoma>/regulon.json para tf_operon."),
        Option("dedupe_evidence", "Deduplicar evidencia", "bool", True,
               help="Evita inflar masa con filas idénticas del mismo canal."),
        Option("use_calibrated_weights", "Usar pesos calibrados", "bool", True,
               help="Lee out/evidence_vector_consensus/calibrated_weights.json si existe."),
        Option("weight_overrides", "Calibrar pesos (JSON)", "text", "",
               help='Objeto JSON, por ejemplo {"tf_operon": 0.25}. No exige '
                    "suma 1: son unidades de masa."),
    ),
    docs="modules/evidence_vector_consensus/README.md",
    input_kind="genome",
    run_label="Construir consenso vectorial con signo",
    consumes=("regulatory_cycles", "effector_consensus",
             "ligand_pathway_match", "metabolic_edges",
             "transport_inference", "sign_normalization",),
    produces=("evidence_vector_consensus",),
    deliverable="evidence_vector_consensus",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee tablas)",
)

__all__ = [
    "BENCHMARK", "BOOTSTRAP_UNITS", "CHANNELS", "CHANNEL_ORDER",
    "CLAIM_LEVEL", "CLAIM_LEVELS", "DEFAULT_BOOTSTRAP_ITERATIONS",
    "DEFAULT_BOOTSTRAP_SEED", "DEFAULT_BOOTSTRAP_UNIT", "DEFAULT_CI_LEVEL",
    "INPUT_SPECS", "LIMITATIONS", "MODULE", "MODULE_ID", "OUTPUT_COLUMNS",
    "RULES", "STATUS_RULES",
    "STATUSES", "STATUS_CONTRADICTED", "STATUS_INSUFFICIENT",
    "STATUS_SUPPORTED", "STATUS_TOPOLOGICAL_ONLY", "STATUS_UNDETERMINED",
    "VERSION", "WEIGHTS", "WEIGHT_SUM", "build", "bootstrap_ci", "read_tsv",
    "resolve_weights", "run_fn", "selftest_fn", "status_fn", "write_tsv",
]
