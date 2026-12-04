"""Productor: Ejecuta la cadena DIAMOND+HMMER de evidencia de brechas.

Envoltorio del script existente. No reimplementa el algoritmo.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = Path("scripts/evidence/run_all.sh")


def _status(data_root: Path) -> ModuleStatus:
    script = PROJECT_ROOT / SCRIPT
    if not script.exists():
        return ModuleStatus(False, (f"Falta {SCRIPT}.",))
    return ModuleStatus(True, detail={"script": str(script)})


def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("gap_evidence", False, error="Selecciona un genoma.")
    script = PROJECT_ROOT / SCRIPT
    try:
        r = subprocess.run(
            ["bash", str(script)],
            cwd=str(PROJECT_ROOT), capture_output=True, text=True,
            timeout=int(ctx.config.get("timeout", 3600) or 3600),
        )
    except Exception as exc:  # noqa: BLE001
        return ModuleResult("gap_evidence", False, error=str(exc))
    out = ctx.data_root / "data/metabolism/evidence/gap_evidence.tsv".format(genome=genome)
    if r.returncode != 0:
        return ModuleResult("gap_evidence", False,
                            error=(r.stderr or r.stdout or "script falló")[-1200:])
    if not out.exists():
        return ModuleResult("gap_evidence", False,
                            error=f"El script terminó sin {out}.")
    return ModuleResult(
        "gap_evidence", True, outputs={"source": out},
        metrics={"exists": True},
        warnings=[
            "Es un lote global de 500 brechas; no es una consulta por FASTA sin adaptar la selección.",
            "Es un productor de proyecto: revisa cobertura y procedencia.",
        ],
    )


def _selftest() -> str:
    return f"script existe: {SCRIPT.exists()}"


MODULE = Module(
    id="gap_evidence",
    name="Evidencia de brechas",
    summary="Ejecuta la cadena DIAMOND+HMMER de evidencia de brechas.",
    order=22,
    category="metabolismo",
    scope="reference_species",
    modes=('species',),
    version="1.0.0",
    consumes=('gaps', 'proteins', 'pfam_panel'),
    produces=("gap_evidence",),
    options=(
        Option("timeout", "Timeout (s)", "int", 3600, min=60, max=28800,
               advanced=True),
    ),
    docs="modules/gap_evidence/README.md",
    input_kind="genome",
    run_label="Ejecutar productor",
    deliverable="gap_evidence",
    run_fn=_run,
    status_fn=_status,
    estimate_fn=lambda cfg: "minutos; depende de DB y genoma",
)
