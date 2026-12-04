"""Interfaz de ocupación/roadblock: RNAP, nucleoide y competencia.

No se infiere ocupación ni competencia desde la secuencia. Solo se lee una
tabla opcional con mediciones declaradas. Una ocupación de RNAP o del nucleoide
**no** es un roadblock: para pasar a ``candidate`` la tabla debe declarar
evidencia funcional de competencia u oclusión. En cualquier otro caso el
resultado es ``no_evidence`` (si hay ocupación pero no roadblock) o
``not_checked`` (si falta la medición).
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Iterable

from .contracts import (
    INTERFACE_CANDIDATE_FIELDS,
    STATUS_CANDIDATE,
    STATUS_NO_EVIDENCE,
    STATUS_NOT_CHECKED,
    interface_candidate,
)
from .tableio import read_tsv

#: Ruta opcional de ocupación/competencia; no se crea ni se descarga.
OCCUPANCY_PATH = "regulation/{genome}/occupancy.tsv"

#: Clases de factor aceptadas.
FACTOR_CLASSES = ("rnap", "nucleoid", "competition")
#: Métodos de medición aceptados.
EVIDENCE_KINDS = ("chip", "chip_exo", "footprint", "emsa",
                  "competition", "rnap_occlusion")
#: Solo estas evidencias son funcionales para roadblock.
ROADBLOCK_EVIDENCE = frozenset({"competition", "rnap_occlusion"})

OCCUPANCY_FIELDS = INTERFACE_CANDIDATE_FIELDS


def read_occupancy(data_root: Path, genome: str) -> list[dict[str, str]]:
    """Lee la tabla opcional de ocupación; ``[]`` si no existe."""
    return read_tsv(data_root / OCCUPANCY_PATH.format(genome=genome))


def _normalize(value: Any) -> str:
    return str(value or "").strip().lower()


def build_occupancy_rows(genome: str, region_ids: Iterable[str],
                         rows: list[dict[str, str]], *,
                         table_present: bool) -> list[dict[str, Any]]:
    """Una fila ``roadblock_occupancy`` por región."""
    by_region: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        region_id = str(row.get("region_id") or "").strip()
        if region_id:
            by_region.setdefault(region_id, []).append(row)

    out: list[dict[str, Any]] = []
    for region_id in region_ids:
        region_rows = by_region.get(region_id, [])
        if not region_rows:
            evidence = ("Sin fila de ocupación para la región."
                        if table_present
                        else "Sin tabla de ocupación/competencia.")
            out.append(interface_candidate(
                genome, region_id, "roadblock_occupancy",
                "roadblock_occupancy", STATUS_NOT_CHECKED,
                metric_kind="none", evidence=evidence,
                limits="La ocupación no es una feature de secuencia.",
                source=OCCUPANCY_PATH.format(genome=genome),
            ))
            continue

        functional = [
            row for row in region_rows
            if _normalize(row.get("evidence_kind")) in ROADBLOCK_EVIDENCE
            and _normalize(row.get("factor_class")) in FACTOR_CLASSES
        ]
        if functional:
            factors = sorted({
                str(row.get("factor") or "").strip()
                for row in functional if row.get("factor")
            })
            methods = sorted({
                _normalize(row.get("evidence_kind")) for row in functional
            })
            out.append(interface_candidate(
                genome, region_id, "roadblock_occupancy",
                "roadblock_occupancy", STATUS_CANDIDATE,
                metric_value=len(functional), metric_kind="count",
                threshold="evidencia funcional de competencia/oclusión",
                evidence=(f"Evidencia funcional en {len(functional)} fila(s); "
                          f"factores={', '.join(factors) or 'NA'}; "
                          f"métodos={', '.join(methods)}."),
                limits="La competencia medida en un ensayo no demuestra el "
                       "efecto in vivo en todas las condiciones.",
                source=OCCUPANCY_PATH.format(genome=genome),
            ))
        else:
            factors = sorted({
                str(row.get("factor") or "").strip()
                for row in region_rows if row.get("factor")
            })
            methods = sorted({
                _normalize(row.get("evidence_kind")) for row in region_rows
            })
            out.append(interface_candidate(
                genome, region_id, "roadblock_occupancy",
                "roadblock_occupancy", STATUS_NO_EVIDENCE,
                metric_value=len(region_rows), metric_kind="count",
                threshold="evidencia funcional de competencia/oclusión",
                evidence=(f"Ocupación medida ({len(region_rows)} fila(s); "
                          f"factores={', '.join(factors) or 'NA'}; "
                          f"métodos={', '.join(methods)}), pero sin evidencia "
                          "funcional de roadblock."),
                limits="Ocupación ≠ roadblock; no se infiere represión.",
                source=OCCUPANCY_PATH.format(genome=genome),
            ))
    return out


def occupancy_summary(data_root: Path, genome: str) -> dict[str, Any]:
    table = read_occupancy(data_root, genome)
    classes = sorted({_normalize(row.get("factor_class"))
                      for row in table if row.get("factor_class")})
    functional = sum(
        1 for row in table
        if _normalize(row.get("evidence_kind")) in ROADBLOCK_EVIDENCE
    )
    return {
        "table_present": bool(table),
        "classes": classes,
        "n_functional_rows": functional,
        "note": "ocupación ≠ roadblock",
    }
