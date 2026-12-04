"""Benchmark de ``dna_loop``: ``no_gold``.

No hay gold de loops físicos. Este archivo solo define controles descriptivos:

- resumen de estados ``candidate``/``no_evidence``/``not_checked``;
- fracción de compatibilidad geométrica observada frente a una nulidad de
  distancias uniformes en el rango observado.

No se calcula F1, accuracy, AUC ni un p-valor: no hay gold y la geometría no
demuestra looping. K-12/DBTBS se declaran como referencia parcial.
"""
from __future__ import annotations

import random
from typing import Any, Iterable, Sequence

from .geometry import (
    PHASE_PERIOD_BP,
    PHASE_TOLERANCE_BP,
    helical_phase,
)

BENCHMARK_STATUS = "no_gold"
REFERENCE_STATUS = "partial_reference"
FORBIDDEN_METRICS = ("f1", "accuracy", "precision", "recall", "auc", "roc_auc")

REFERENCE_RESOURCES = (
    {
        "name": "RegulonDB (K-12)",
        "role": "referencia parcial de operadores; no gold de loops",
        "used_for_scoring": False,
    },
    {
        "name": "DBTBS (B. subtilis)",
        "role": "referencia parcial de operadores; no gold de loops",
        "used_for_scoring": False,
    },
)

BENCHMARK = {
    "status": BENCHMARK_STATUS,
    "reference_status": REFERENCE_STATUS,
    "supports": ("state_summary", "phase_uniform_null"),
    "forbidden_metrics": FORBIDDEN_METRICS,
    "resources": REFERENCE_RESOURCES,
    "note": ("Sin gold no se reporta F1 ni accuracy. La compatibilidad "
             "geométrica es una hipótesis, no un loop demostrado."),
}


def geometry_summary(rows: Iterable[dict[str, Any]]) -> dict[str, Any]:
    """Conteos y tasas por estado; no es una validación."""
    rows = list(rows)
    n = len(rows)
    statuses = [str(row.get("status") or "") for row in rows]
    candidates = statuses.count("candidate")
    return {
        "n_pairs": n,
        "candidate": candidates,
        "no_evidence": statuses.count("no_evidence"),
        "not_checked": statuses.count("not_checked"),
        "candidate_rate": (candidates / n) if n else None,
        "status": BENCHMARK_STATUS,
        "note": "Tasa descriptiva; candidate ≠ loop demostrado.",
    }


def phase_uniform_null(distances: Sequence[float], *, seed: int = 0,
                       n_null: int = 1000,
                       period: float = PHASE_PERIOD_BP,
                       tolerance_bp: float = PHASE_TOLERANCE_BP) -> dict[
                           str, Any]:
    """Compatibilidad observada vs. distancias uniformes en el mismo rango.

    Es un control descriptivo, no una prueba de significancia.
    """
    values = [float(value) for value in distances if value and value > 0]
    if not values:
        return {
            "n": 0,
            "observed_fraction": None,
            "null_fraction": None,
            "status": BENCHMARK_STATUS,
            "note": "Sin distancias; no se calcula nulidad.",
        }
    observed = sum(
        1 for value in values
        if helical_phase(value, period=period,
                         tolerance_bp=tolerance_bp)["geometry_compatible"]
    ) / len(values)
    rng = random.Random(int(seed))
    low, high = min(values), max(values)
    null_hits = 0
    for _ in range(int(n_null)):
        value = rng.uniform(low, high)
        if helical_phase(value, period=period,
                         tolerance_bp=tolerance_bp)["geometry_compatible"]:
            null_hits += 1
    return {
        "n": len(values),
        "observed_fraction": observed,
        "null_fraction": null_hits / n_null if n_null else None,
        "null_n": int(n_null),
        "range_bp": (low, high),
        "status": BENCHMARK_STATUS,
        "note": ("Control descriptivo; no es un p-valor ni una validación "
                 "biológica."),
    }


def describe() -> dict[str, Any]:
    return dict(BENCHMARK)
