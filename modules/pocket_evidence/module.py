"""Evidencia multi-pista por bolsillo: catálisis, metal, alostería y ligando.

Envoltorio de ``scripts/sigma/126_pocket_multievidence.py`` y
``scripts/sigma/134_pocket_metal_v3.py``. No inventa una probabilidad única ni
convierte geometría en función: produce tablas con tier y fuentes.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

PROJECT_ROOT = Path(__file__).resolve().parents[2]
MV = Path("scripts/sigma/126_pocket_multievidence.py")
V3 = Path("scripts/sigma/134_pocket_metal_v3.py")
BASE = Path("data/sigma/structures")
NEEDS = ("pocket_catalytic_cross.tsv", "pocket_metal_curated.tsv",
         "pocket_metal_predictions_by_pocket.tsv",
         "pocket_allosteric_prior.tsv", "pocket_allosteric_allopred.tsv",
         "allosteric_consensus.tsv", "pocket_candidates_enriched.tsv",
         "pocket_local_plddt.tsv", "structure_identity.tsv",
         "pocket_lmetalsite.tsv")


def _status(data_root: Path) -> ModuleStatus:
    missing = [str(BASE / n) for n in NEEDS if not (data_root / BASE / n).exists()]
    if not (PROJECT_ROOT / MV).exists() or not (PROJECT_ROOT / V3).exists():
        missing.append("scripts/sigma/126/134")
    if missing:
        return ModuleStatus(False, tuple(f"Falta {p}." for p in missing))
    return ModuleStatus(True, detail={"mv": str(MV), "v3": str(V3)})


@credit("SRC:metalpdb", "SRC:biolip3", "SRC:m-csa", "SRC:passer", "SRC:allopred", "SRC:lmetalsite", "SRC:p2rank", role="integra evidencia por bolsillo")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    for script in (MV, V3):
        try:
            r = subprocess.run(
                [sys.executable, str(PROJECT_ROOT / script)],
                cwd=str(PROJECT_ROOT), capture_output=True, text=True,
                timeout=int(ctx.config.get("timeout", 900) or 900),
            )
        except Exception as exc:  # noqa: BLE001
            return ModuleResult("pocket_evidence", False, error=str(exc))
        if r.returncode != 0:
            return ModuleResult("pocket_evidence", False,
                                error=(r.stderr or r.stdout)[-1200:])
    mv = ctx.data_root / BASE / "pocket_multievidence.tsv"
    v3 = ctx.data_root / BASE / "pocket_multievidence_v3.tsv"
    if not mv.exists() or not v3.exists():
        return ModuleResult("pocket_evidence", False,
                            error=f"Falta {mv} o {v3}.")
    return ModuleResult(
        "pocket_evidence", True, outputs={"multievidence": mv, "v3": v3},
        metrics={"multievidence": mv.stat().st_size, "v3": v3.stat().st_size},
        warnings=["126/134 son capas de integración, no generan P2Rank/fpocket, "
                  "catálisis, PASSer/AlloPred ni metal curado.",
                  "Un tier alto no demuestra catálisis, metal ni alostería.",
                  "Las fuentes externas tienen coberturas y licencias distintas; "
                  "el universo 72/423 (metal) no es el 275/1.767 (alostería) "
                  "ni el 555/999 (TF)."],
    )


def _selftest() -> str:
    return f"scripts: {MV.exists()}, {V3.exists()}"


MODULE = Module(
    id="pocket_evidence",
    name="Evidencia de bolsillos",
    summary="Integra catálisis, metal, alostería y ligando por bolsillo en "
            "tablas con fuentes y tiers.",
    order=44,
    category="estructura",
    scope="catalog",
    modes=('catalog',),
    version="1.0.0",
    consumes=("pockets", "pocket_catalysis", "metal_evidence",
              "allostery_prior", "structure_identity", "pocket_lmetalsite"),
    produces=("pocket_multievidence", "pocket_metal_v3"),
    options=(
        Option("timeout", "Timeout (s)", "int", 900, min=60, max=7200,
               advanced=True),
    ),
    docs="modules/pocket_evidence/README.md",
    input_kind=None,
    run_label="Integrar evidencia de bolsillos",
    deliverable="pocket_multievidence",
    run_fn=_run,
    status_fn=_status,
    estimate_fn=lambda cfg: "1–10 min según tablas",
)
