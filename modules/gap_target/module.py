"""Gen diana por brecha: DIAMOND/RBH desde el proteoma del genoma.

Envoltorio de ``scripts/metabolism/53_gap_target_gene.py``. El script recorre
las brechas del proyecto; este módulo filtra y publica el subconjunto del
genoma solicitado como artefacto del DAG.
"""
from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = Path("scripts/metabolism/53_gap_target_gene.py")
TABLE = Path("metabolism/gap_target_gene.tsv")


def _status(data_root: Path) -> ModuleStatus:
    script = PROJECT_ROOT / SCRIPT
    needs = [data_root / "db/uniprot_sprot.fasta",
             data_root / "metabolism/gap_interpretation.tsv",
             data_root / "metabolism/evidence/gap_evidence_all.tsv"]
    missing = [str(p) for p in needs if not p.exists()]
    if not script.exists():
        missing.insert(0, str(SCRIPT))
    if missing:
        return ModuleStatus(False, tuple(f"Falta {p}." for p in missing))
    return ModuleStatus(True, detail={"script": str(script)})


def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("gap_target", False, error="Selecciona un genoma.")
    script = PROJECT_ROOT / SCRIPT
    if not (ctx.data_root / "regulation" / genome / "genes.tsv").exists():
        return ModuleResult("gap_target", False,
                            error=f"Falta regulation/{genome}/genes.tsv.")
    try:
        r = subprocess.run(
            [sys.executable, str(script), "--threads",
             str(ctx.config.get("threads", 4) or 4)],
            cwd=str(PROJECT_ROOT), capture_output=True, text=True,
            timeout=int(ctx.config.get("timeout", 7200) or 7200),
        )
    except Exception as exc:  # noqa: BLE001
        return ModuleResult("gap_target", False, error=str(exc))
    table = ctx.data_root / TABLE
    if r.returncode != 0 or not table.exists():
        return ModuleResult("gap_target", False,
                            error=(r.stderr or r.stdout or f"sin {table}")[-1000:])
    rows = [x for x in csv.DictReader(table.open(), delimiter="\t")
            if x.get("genome") == genome]
    outdir = ctx.out_root / "gap_target"
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{genome}_gap_target.tsv"
    fields = list(rows[0].keys()) if rows else ["genome", "gap", "target_gene"]
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    if not rows:
        return ModuleResult("gap_target", False,
                            error=f"Sin filas de gen diana para {genome}.")
    return ModuleResult(
        "gap_target", True, outputs={"table": out, "source": table},
        metrics={"rows": len(rows), "with_target": sum(1 for x in rows if x.get("target_gene"))},
        warnings=["Gen diana por homología/RBH; no demuestra que sea la enzima.",
                  "El script recorre las brechas del proyecto y filtra este genoma."],
    )


def _selftest() -> str:
    return f"script existe: {SCRIPT.exists()}"


MODULE = Module(
    id="gap_target",
    name="Gen diana por brecha",
    summary="Ejecuta DIAMOND/RBH del proyecto y publica los genes diana del "
            "genoma solicitado.",
    order=45,
    category="metabolismo",
    scope="species",
    modes=('species',),
    version="1.0.0",
    consumes=("gaps", "gap_evidence", "proteins"),
    produces=("gap_target",),
    options=(
        Option("threads", "Hilos DIAMOND", "int", 4, min=1, max=32),
        Option("timeout", "Timeout (s)", "int", 7200, min=60, max=28800,
               advanced=True),
    ),
    docs="modules/gap_target/README.md",
    input_kind="genome",
    run_label="Asignar gen diana",
    deliverable="gap_target",
    run_fn=_run,
    status_fn=_status,
    estimate_fn=lambda cfg: "1–10 min según proteoma",
)
