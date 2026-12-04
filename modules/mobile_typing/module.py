"""Productor: Ejecuta el pipeline móvil existente y publica la tabla del genoma.

Envoltorio del script existente. No reimplementa el algoritmo.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = Path("scripts/mobile/run_all.sh")


def _status(data_root: Path) -> ModuleStatus:
    script = PROJECT_ROOT / SCRIPT
    if not script.exists():
        return ModuleStatus(False, (f"Falta {SCRIPT}.",))
    return ModuleStatus(True, detail={"script": str(script)})


@credit("SRC:hmmer", "SRC:pfam", "SRC:ncbi", role="dominios y genomas")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("mobile_typing", False, error="Selecciona un genoma.")
    script = PROJECT_ROOT / SCRIPT
    try:
        r = subprocess.run(
            ["bash", str(script)],
            cwd=str(PROJECT_ROOT), capture_output=True, text=True,
            timeout=int(ctx.config.get("timeout", 3600) or 3600),
        )
    except Exception as exc:  # noqa: BLE001
        return ModuleResult("mobile_typing", False, error=str(exc))
    out = ctx.data_root / "data/mobile_typing/{genome}.tsv".format(genome=genome)
    if r.returncode != 0:
        return ModuleResult("mobile_typing", False,
                            error=(r.stderr or r.stdout or "script falló")[-1200:])
    if not out.exists():
        return ModuleResult("mobile_typing", False,
                            error=f"El script terminó sin {out}.")
    return ModuleResult(
        "mobile_typing", True, outputs={"source": out},
        metrics={"exists": True},
        warnings=[
            "El pipeline actual recorre genomas piloto; no todos parten de un FASTA nuevo.",
            "Es un productor de proyecto: revisa cobertura y procedencia.",
        ],
    )


def _selftest() -> str:
    return f"script existe: {SCRIPT.exists()}"


MODULE = Module(
    id="mobile_typing",
    name="Tipado móvil",
    summary="Ejecuta el pipeline móvil existente y publica la tabla del genoma.",
    order=51,
    category="genómica",
    scope="reference_species",
    modes=('species',),
    version="1.0.0",
    consumes=('proteins', 'pfam_panel'),
    produces=("mobile_typing",),
    options=(
        Option("timeout", "Timeout (s)", "int", 3600, min=60, max=28800,
               advanced=True),
    ),
    docs="modules/mobile_typing/README.md",
    input_kind="genome",
    run_label="Ejecutar productor",
    deliverable="mobile_typing",
    run_fn=_run,
    status_fn=_status,
    estimate_fn=lambda cfg: "minutos; depende de DB y genoma",
)
