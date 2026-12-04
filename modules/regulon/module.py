"""Regulón: construye TF → operón con signo y evidencia.

Envoltorio del script existente ``scripts/regulation/13_build_regulon.py``.
No reimplementa el escaneo de motivos ni la curación de K-12: ejecuta el
script y expone su salida como artefacto del DAG.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = Path("scripts/regulation/13_build_regulon.py")


def _status(data_root: Path) -> ModuleStatus:
    script = PROJECT_ROOT / SCRIPT
    if not script.exists():
        return ModuleStatus(False, (f"Falta {SCRIPT}.",))
    if not (data_root / "regulation").exists():
        return ModuleStatus(False, ("Faltan genomas en data/regulation/.",))
    return ModuleStatus(True, detail={"script": str(script)})


@credit("SRC:regulondb", role="operones y motivos curados")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("regulon", False, error="Selecciona un genoma.")
    script = PROJECT_ROOT / SCRIPT
    out = ctx.data_root / "regulation" / genome / "regulon.json"
    if not (ctx.data_root / "regulation" / genome / "operons.tsv").exists():
        return ModuleResult("regulon", False,
                            error=f"Falta regulation/{genome}/operons.tsv.")
    try:
        r = subprocess.run(
            [sys.executable, str(script), "--genome", genome],
            cwd=str(PROJECT_ROOT), capture_output=True, text=True,
            timeout=int(ctx.config.get("timeout", 600) or 600),
        )
    except Exception as exc:  # noqa: BLE001
        return ModuleResult("regulon", False, error=str(exc))
    if r.returncode != 0 or not out.exists():
        return ModuleResult(
            "regulon", False,
            error=(r.stderr or r.stdout or f"sin {out}")[-1000:])
    return ModuleResult(
        "regulon", True, outputs={"regulon": out},
        metrics={"bytes": out.stat().st_size},
        warnings=["Las aristas `motif` son heurísticas; no son validación.",
                  "La regla lógica por operón es asumida salvo curación."],
    )


def _selftest() -> str:
    return f"script existe: {SCRIPT.exists()}"


MODULE = Module(
    id="regulon",
    name="Aristas TF→operón",
    summary="Ejecuta el escaneo de motivos/curado existente y produce "
            "regulon.json para downstream.",
    order=34,
    category="regulación",
    scope="species",
    modes=('species',),
    version="1.0.0",
    consumes=("operons", "genes"),
    produces=("regulon",),
    options=(
        Option("timeout", "Timeout (s)", "int", 600, min=30, max=7200,
               advanced=True),
    ),
    docs="modules/regulon/README.md",
    input_kind="genome",
    run_label="Construir regulón",
    deliverable="regulon",
    run_fn=_run,
    status_fn=_status,
    estimate_fn=lambda cfg: "5–60 s por genoma",
)
