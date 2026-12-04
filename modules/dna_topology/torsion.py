"""Interfaz de supercoiling/torsión: ΔLk y topoisomerasas.

Este archivo **no mide** supercoiling ni infiere ΔLk desde la secuencia. Solo:

1. lee mediciones declaradas en una tabla opcional;
2. calcula ΔLk = Lk − Lk0 cuando hay un Lk medido y el largo en pb;
3. emite ``candidate`` si existe una medición con método, o ``not_checked``
   si falta;
4. separa presencia génica de topoisomerasa (no es actividad) de actividad o
   susceptibilidad medidas.

La aritmética ΔLk = Lk − Lk0 con Lk0 = N / 10.5 es una transformación de una
medición, no una predicción. No se emiten probabilidades ni scores.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Iterable

from .contracts import (
    INTERFACE_CANDIDATE_FIELDS,
    STATUS_CANDIDATE,
    STATUS_NOT_CHECKED,
    interface_candidate,
)
from .tableio import read_tsv, to_float

#: Periodo helicoidal de referencia para Lk0 de ADN B relajado.
LINKING_PERIOD_BP = 10.5
#: Ruta opcional de mediciones; no se crea ni se descarga.
MEASUREMENTS_PATH = "regulation/{genome}/torsion_measurements.tsv"
#: Ruta opcional de anotación de topoisomerasas.
TOPOISOMERASES_PATH = "regulation/{genome}/topoisomerases.tsv"

#: Medidas aceptadas. ``writhe`` no se acepta como ΔLk.
MEASURE_KINDS = ("delta_lk", "linking_number", "superhelical_density")
#: Evidencia de topoisomerasa. Solo activity/susceptibility son medidas.
TOPO_EVIDENCE_KINDS = ("gene_presence", "activity", "susceptibility")

TORSION_FIELDS = INTERFACE_CANDIDATE_FIELDS


def delta_lk_from_lk(linkage_number: float, bp: int,
                     period: float = LINKING_PERIOD_BP) -> dict[str, Any]:
    """ΔLk a partir de un Lk **medido**; no estima Lk desde la secuencia."""
    if period <= 0:
        raise ValueError("period debe ser > 0")
    if bp <= 0:
        raise ValueError("bp debe ser > 0")
    lk0 = bp / period
    dlk = float(linkage_number) - lk0
    return {
        "lk0": lk0,
        "delta_lk": dlk,
        "superhelical_density": dlk / lk0 if lk0 else None,
    }


def delta_lk_from_sigma(sigma: float, bp: int,
                        period: float = LINKING_PERIOD_BP) -> dict[str, Any]:
    """ΔLk derivado de una densidad superhelicoidal **medida**."""
    if period <= 0:
        raise ValueError("period debe ser > 0")
    if bp <= 0:
        raise ValueError("bp debe ser > 0")
    lk0 = bp / period
    return {
        "lk0": lk0,
        "delta_lk": float(sigma) * lk0,
        "superhelical_density": float(sigma),
    }


def read_measurements(data_root: Path, genome: str) -> list[dict[str, str]]:
    """Lee la tabla opcional de mediciones; ``[]`` si no existe."""
    return read_tsv(data_root / MEASUREMENTS_PATH.format(genome=genome))


def read_topoisomerases(data_root: Path, genome: str) -> list[dict[str, str]]:
    """Lee la tabla opcional de topoisomerasas; ``[]`` si no existe."""
    return read_tsv(data_root / TOPOISOMERASES_PATH.format(genome=genome))


def _row_bp(row: dict[str, str]) -> int | None:
    for key in ("bp", "length_bp", "region_bp"):
        value = row.get(key)
        try:
            text = str(value or "").strip()
            if text:
                return int(float(text))
        except (TypeError, ValueError):
            continue
    return None


def resolve_measurement(row: dict[str, str]) -> dict[str, Any]:
    """Convierte una fila de medición en ΔLk o en un motivo de not_checked."""
    measure = str(row.get("measure") or "").strip().lower()
    method = str(row.get("method") or "").strip()
    source = str(row.get("source") or "").strip()
    value = to_float(row.get("value"))
    if measure not in MEASURE_KINDS:
        return {"ok": False,
                "reason": f"medida no soportada: {measure or 'vacía'}"}
    if not method:
        return {"ok": False, "reason": "medición sin método declarado"}
    if value is None:
        return {"ok": False, "reason": "medición sin valor numérico"}
    if measure == "delta_lk":
        return {
            "ok": True,
            "delta_lk": value,
            "superhelical_density": None,
            "lk0": None,
            "metric_kind": "delta_lk_measured",
            "method": method,
            "source": source,
            "citation": str(row.get("citation") or "").strip(),
        }
    bp = _row_bp(row)
    if bp is None or bp <= 0:
        return {"ok": False,
                "reason": "la medición requiere bp para calcular ΔLk"}
    if measure == "linking_number":
        result = delta_lk_from_lk(value, bp)
        metric_kind = "delta_lk_from_measured_lk"
    else:
        result = delta_lk_from_sigma(value, bp)
        metric_kind = "delta_lk_from_measured_sigma"
    return {
        "ok": True,
        "delta_lk": result["delta_lk"],
        "superhelical_density": result["superhelical_density"],
        "lk0": result["lk0"],
        "metric_kind": metric_kind,
        "method": method,
        "source": source,
        "citation": str(row.get("citation") or "").strip(),
    }


def _priority(row: dict[str, str]) -> int:
    measure = str(row.get("measure") or "").strip().lower()
    return {"delta_lk": 0, "linking_number": 1,
            "superhelical_density": 2}.get(measure, 99)


def build_torsion_rows(genome: str, region_ids: Iterable[str],
                       measurements: list[dict[str, str]],
                       topoisomerases: list[dict[str, str]], *,
                       measurement_table_present: bool,
                       topo_table_present: bool) -> list[dict[str, Any]]:
    """Emite dos filas por región: ΔLk y contexto de topoisomerasas."""
    by_region: dict[str, list[dict[str, str]]] = {}
    for row in measurements:
        region_id = str(row.get("region_id") or "").strip()
        if region_id:
            by_region.setdefault(region_id, []).append(row)
    topo_by_region: dict[str, list[dict[str, str]]] = {}
    for row in topoisomerases:
        region_id = str(row.get("region_id") or "").strip()
        if region_id:
            topo_by_region.setdefault(region_id, []).append(row)

    rows: list[dict[str, Any]] = []
    for region_id in region_ids:
        candidates = by_region.get(region_id, [])
        if not candidates:
            evidence = ("Sin medición de ΔLk/Lk para la región."
                        if measurement_table_present
                        else "Sin tabla de mediciones de torsión.")
            rows.append(interface_candidate(
                genome, region_id, "supercoiling_torsion",
                "supercoiling_delta_lk", STATUS_NOT_CHECKED,
                metric_kind="none", evidence=evidence,
                limits="No se estima supercoiling desde la secuencia.",
                source=MEASUREMENTS_PATH.format(genome=genome),
            ))
        else:
            best = sorted(candidates, key=_priority)[0]
            resolved = resolve_measurement(best)
            if not resolved["ok"]:
                rows.append(interface_candidate(
                    genome, region_id, "supercoiling_torsion",
                    "supercoiling_delta_lk", STATUS_NOT_CHECKED,
                    metric_kind="none",
                    evidence=f"Medición no usable: {resolved['reason']}.",
                    limits="No se completa el valor con una estimación.",
                    source=MEASUREMENTS_PATH.format(genome=genome),
                ))
            else:
                rows.append(interface_candidate(
                    genome, region_id, "supercoiling_torsion",
                    "supercoiling_delta_lk", STATUS_CANDIDATE,
                    metric_value=resolved["delta_lk"],
                    metric_kind=resolved["metric_kind"],
                    threshold="medición con método declarado",
                    evidence=(
                        f"ΔLk={resolved['delta_lk']:.3f}; "
                        f"σ={resolved['superhelical_density'] if resolved['superhelical_density'] is not None else 'NA'}; "
                        f"método={resolved['method']}; "
                        f"fuente={resolved['source'] or 'sin fuente'}."
                    ),
                    limits="Es una medición declarada, no una predicción; "
                           "no se generaliza a otras regiones.",
                    source=MEASUREMENTS_PATH.format(genome=genome),
                ))

        topo = topo_by_region.get(region_id, [])
        measured = [item for item in topo
                    if str(item.get("evidence_kind") or "").strip().lower()
                    in {"activity", "susceptibility"}]
        if measured:
            kinds = {str(item.get("evidence_kind") or "").strip().lower()
                     for item in measured}
            genes = {str(item.get("gene") or "").strip()
                     for item in measured if item.get("gene")}
            rows.append(interface_candidate(
                genome, region_id, "supercoiling_torsion",
                "topoisomerase_context", STATUS_CANDIDATE,
                metric_value=len(measured), metric_kind="count",
                threshold="actividad o susceptibilidad medida",
                evidence=("Evidencia medida de topoisomerasa: "
                          f"{', '.join(sorted(kinds))}; "
                          f"genes={', '.join(sorted(genes)) or 'NA'}."),
                limits="Actividad medida no implica que actúe en esta región "
                       "in vivo.",
                source=TOPOISOMERASES_PATH.format(genome=genome),
            ))
        elif topo:
            genes = sorted({str(item.get("gene") or "").strip()
                            for item in topo if item.get("gene")})
            rows.append(interface_candidate(
                genome, region_id, "supercoiling_torsion",
                "topoisomerase_context", STATUS_NOT_CHECKED,
                metric_kind="none",
                evidence=("Solo presencia génica de topoisomerasa "
                          f"({', '.join(genes) or 'sin gen'}); la presencia "
                          "no es actividad."),
                limits="No se infiere actividad ni susceptibilidad por nombre.",
                source=TOPOISOMERASES_PATH.format(genome=genome),
            ))
        else:
            rows.append(interface_candidate(
                genome, region_id, "supercoiling_torsion",
                "topoisomerase_context", STATUS_NOT_CHECKED,
                metric_kind="none",
                evidence=("Sin anotación/actividad de topoisomerasas para la "
                          "región."
                          if topo_table_present
                          else "Sin tabla de topoisomerasas."),
                limits="La susceptibilidad a torsión no se calcula.",
                source=TOPOISOMERASES_PATH.format(genome=genome),
            ))
    return rows


def topoisomerase_summary(data_root: Path, genome: str) -> dict[str, Any]:
    """Resumen de presencia génica; nunca se presenta como actividad."""
    table = read_topoisomerases(data_root, genome)
    genes = sorted({str(row.get("gene") or "").strip()
                    for row in table if row.get("gene")})
    activities = sum(
        1 for row in table
        if str(row.get("evidence_kind") or "").strip().lower()
        in {"activity", "susceptibility"}
    )
    return {
        "table_present": bool(table),
        "genes": genes,
        "n_activity_rows": activities,
        "note": "presencia génica ≠ actividad",
    }
