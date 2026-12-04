"""Caso de estudio LacI: O1/O2/O3, nunca entrenamiento.

El JSON adjunto declara el rol ``case_study_not_training``. O1 tiene una
coordenada verificada en este repositorio; O2 y O3 quedan ``not_located`` para
no inventar coordenadas. El caso sirve para ejercitar la interfaz de
``dna_loop``, no para ajustar umbrales ni para reportar desempeño.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .geometry import Site, site_from_row

CASE_PATH = Path(__file__).with_name("case_laci.json")
CASE_ROLE = "case_study_not_training"


def load_case(path: Path | None = None) -> dict[str, Any]:
    """Carga y valida el rol del caso; no lo usa como entrenamiento."""
    case_path = path or CASE_PATH
    data = json.loads(case_path.read_text(encoding="utf-8"))
    if data.get("role") != CASE_ROLE:
        raise ValueError(
            f"rol de caso inválido: {data.get('role')!r}; se esperaba "
            f"{CASE_ROLE!r}")
    if data.get("training") is not False:
        raise ValueError("el caso LacI no puede declararse como entrenamiento")
    return data


def case_sites(case: dict[str, Any]) -> list[Site]:
    """Sitios localizados; ``not_located`` no se convierte en coordenada."""
    sites: list[Site] = []
    for index, row in enumerate(case.get("sites") or []):
        if str(row.get("status") or "") != "located":
            continue
        merged = dict(row)
        merged.setdefault("contig", case.get("contig", ""))
        merged.setdefault("region_id", case.get("case_id", "laci"))
        site = site_from_row(merged, index)
        if not site.validation_error():
            sites.append(site)
    return sites


def case_report(case: dict[str, Any]) -> list[dict[str, Any]]:
    """Estado por sitio del caso; ``not_located`` es ``not_checked``."""
    rows: list[dict[str, Any]] = []
    for index, row in enumerate(case.get("sites") or []):
        status = str(row.get("status") or "")
        located = status == "located"
        site = None
        if located:
            merged = dict(row)
            merged.setdefault("contig", case.get("contig", ""))
            merged.setdefault("region_id", case.get("case_id", "laci"))
            site = site_from_row(merged, index)
        reason = (site.validation_error() if site is not None
                  else str(row.get("reason") or "coordenada no localizada"))
        rows.append({
            "case_id": case.get("case_id", ""),
            "site_id": row.get("site_id", ""),
            "status": "candidate" if located and not reason
                      else "not_checked",
            "reason": reason,
            "contig": (site.contig if site is not None
                       else case.get("contig", "")),
            "start": site.start if site is not None else None,
            "end": site.end if site is not None else None,
            "strand": site.strand if site is not None else "",
            "claim_level": "case_study_geometry_only",
            "limits": ("Caso de estudio, no entrenamiento. Un par compatible "
                       "no demuestra loop."),
        })
    return rows
