"""Detección y clasificación de proteínas arquitectónicas (NAPs).

Separación explícita:

- **presencia**: una proteína H-NS/Fis/IHF/HU/StpA aparece como candidata en
  ``tf_candidates.tsv``. Es presencia candidata, **no** unión.
- **ocupación**: una tabla opcional declara ChIP/ChIP-exo/footprint/EMSA.
- **unión**: solo footprint/EMSA/ChIP-exo se consideran proximidad a unión;
  ChIP es ocupación poblacional. Aun así, unión no es función.

H-NS, Fis, IHF, HU y StpA **no** se modelan como operadores discretos. No se
emite un mecanismo ``nap_operator``.
"""
from __future__ import annotations

import re
from typing import Any

from modules.dna_topology.contracts import (
    STATUS_CANDIDATE,
    STATUS_NO_EVIDENCE,
    STATUS_NOT_CHECKED,
)

#: Factores arquitectónicos contemplados.
NAP_FACTORS = ("H-NS", "Fis", "IHF", "HU", "StpA")

#: Modo de acción declarado; ninguno es un operador discreto.
NAP_MODES = {
    "H-NS": "nucleoid_bridging_and_silencing",
    "Fis": "nucleoid_remodeling",
    "IHF": "site_specific_bending_not_a_simple_operator",
    "HU": "nucleoid_abundant_non_specific",
    "StpA": "hns_paralog",
}

#: Reglas de alias por gen/producto. Se exige palabra completa.
NAP_ALIASES = {
    "H-NS": re.compile(r"\b(hns|h-ns)\b", re.IGNORECASE),
    "Fis": re.compile(r"\bfis\b", re.IGNORECASE),
    "IHF": re.compile(r"\b(ihf|ihfa|ihfb|hima|himd)\b", re.IGNORECASE),
    "HU": re.compile(r"\b(hu|hupa|hupb|hup)\b", re.IGNORECASE),
    "StpA": re.compile(r"\bstpa\b", re.IGNORECASE),
}

#: Evidencia de ocupación aceptada en la tabla opcional.
OCCUPANCY_EVIDENCE = ("chip", "chip_exo", "footprint", "emsa")
#: Evidencias más próximas a unión sitio-específica.
BINDING_EVIDENCE = frozenset({"chip_exo", "footprint", "emsa"})


def _norm(value: Any) -> str:
    return str(value or "").strip()


def canonical_nap(*texts: Any) -> str | None:
    """Devuelve el factor canónico si algún texto contiene un alias NAP."""
    for text in texts:
        value = _norm(text)
        if not value:
            continue
        for factor in NAP_FACTORS:
            if NAP_ALIASES[factor].search(value):
                return factor
    return None


def row_nap_factor(row: dict[str, Any]) -> str | None:
    """Factor NAP de una fila de ``tf_candidates.tsv``, si existe.

    No exige ``tf_candidate=yes``: H-NS/Fis/IHF/HU/StpA no son TF clásicos y
    la tabla se usa como inventario de proteínas. La evidencia sigue siendo
    presencia, nunca unión.
    """
    factor = canonical_nap(
        row.get("gene"), row.get("complex_name"),
        row.get("component_evidence"), row.get("tf_family"),
    )
    if factor:
        return factor
    component = _norm(row.get("component")).lower()
    if component == "architectural":
        # Componente arquitectónico sin alias reconocible: no se inventa un
        # factor ni se trata como operador.
        return None
    return None


def detect_nap_presence(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Una fila por factor detectado; presencia candidata, nunca unión."""
    by_factor: dict[str, dict[str, Any]] = {}
    for row in rows:
        factor = row_nap_factor(row)
        if not factor:
            continue
        if factor in by_factor:
            continue
        by_factor[factor] = {
            "factor": factor,
            "protein_id": _norm(row.get("protein_id")),
            "gene": _norm(row.get("gene")),
            "presence_status": STATUS_CANDIDATE,
            "source": "tf_candidates.tsv",
            "evidence": ("presencia candidata en tf_candidates; "
                         "no demuestra unión"),
            "operator_model": "not_discrete",
            "mode": NAP_MODES.get(factor, "unknown"),
        }
    return [by_factor[factor] for factor in NAP_FACTORS
            if factor in by_factor]


def presence_status(table_present: bool,
                    factors_present: list[str]) -> str:
    if not table_present:
        return STATUS_NOT_CHECKED
    return STATUS_CANDIDATE if factors_present else STATUS_NO_EVIDENCE


def classify_occupancy(rows: list[dict[str, Any]], *, table_present: bool,
                       region_id: str, factor: str) -> dict[str, Any]:
    """Separa ocupación medida de unión próxima, sin inferir función."""
    if not table_present:
        return {
            "occupancy_status": STATUS_NOT_CHECKED,
            "binding_status": STATUS_NOT_CHECKED,
            "evidence": "Sin tabla de ocupación de NAPs.",
            "n_rows": 0,
        }
    factor_key = (canonical_nap(factor)
                  or _norm(factor).lower())
    region_key = _norm(region_id)
    matching = [
        row for row in rows
        if _norm(row.get("region_id")) == region_key
        and (canonical_nap(row.get("factor"))
             or _norm(row.get("factor")).lower()) == factor_key
    ]
    if not matching:
        return {
            "occupancy_status": STATUS_NO_EVIDENCE,
            "binding_status": STATUS_NO_EVIDENCE,
            "evidence": "La tabla existe pero no tiene fila para esta "
                        "región/factor.",
            "n_rows": 0,
        }
    methods = {
        _norm(row.get("evidence_kind")).lower() for row in matching
    }
    occupancy_ok = any(
        _norm(row.get("value")) or _norm(row.get("method"))
        for row in matching
    )
    occupancy_status = (STATUS_CANDIDATE if occupancy_ok
                        else STATUS_NO_EVIDENCE)
    binding_status = (STATUS_CANDIDATE
                      if methods & BINDING_EVIDENCE
                      else STATUS_NO_EVIDENCE)
    return {
        "occupancy_status": occupancy_status,
        "binding_status": binding_status,
        "evidence": (
            f"{len(matching)} fila(s) de ocupación; métodos="
            f"{', '.join(sorted(methods)) or 'NA'}; "
            "footprint/EMSA/ChIP-exo se tratan como proximidad a unión, "
            "ChIP como ocupación poblacional."
        ),
        "n_rows": len(matching),
    }
