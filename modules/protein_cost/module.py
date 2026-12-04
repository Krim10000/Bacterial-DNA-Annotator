"""Coste biosintético por proteína y por proteoma.

Cruza longitud y coste en fosfatos de alta energía (~P) para cada proteína de
un genoma. Es una pista estructural, no una anotación.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

SCRIPT = Path("scripts/genome/123_protein_cost_stats.py")


def _stats_module():
    root = Path(__file__).resolve().parents[2]
    path = root / SCRIPT
    spec = importlib.util.spec_from_file_location("_protein_cost_stats", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"no se pudo cargar {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _status(data_root: Path) -> ModuleStatus:
    if not (data_root / "annotations_ab_initio").is_dir() and not (
            data_root / "regulation").is_dir():
        return ModuleStatus(False, ("Faltan proteomas en data/.",))
    return ModuleStatus(True, detail={"script": str(SCRIPT)})


@credit("SRC:akashi-gojobori-2002", role="coste aminoacídico")
@credit("SRC:ncbi", role="proteomas de referencia")
@credit("SRC:pyrodigal", role="predicción de CDS")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    mod = _stats_module()
    if not genome:
        return ModuleResult("protein_cost", False, error="Selecciona un genoma.")
    # El script usa globals; se alinean con el data_root del contexto.
    mod.AB = ctx.data_root / "annotations_ab_initio"
    mod.REG = ctx.data_root / "regulation"
    found = mod.proteomes(limit=genome)
    if not found:
        return ModuleResult("protein_cost", False,
                            error=f"Sin proteoma para {genome}.")
    _, faa, labels = found[0]
    rows, stats = mod.characterize(genome, faa, labels)
    unk = mod.unknown_vs_known(genome, rows)
    grid = mod.grid_rows(genome, rows)
    top = int(ctx.config.get("top", 20) or 20)
    detail = bool(ctx.config.get("detail", True))

    outdir = ctx.out_root / "protein_cost"
    outdir.mkdir(parents=True, exist_ok=True)
    outputs: dict[str, Path] = {}
    if detail:
        path = outdir / f"{genome}_proteins.tsv"
        fields = list(rows[0]) if rows else ["genome"]
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                               extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        outputs["proteins"] = path
    grid_path = outdir / f"{genome}_grid.tsv"
    with grid_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["genome", "len_bin", "cost_class", "n"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(grid)
    outputs["grid"] = grid_path
    flagged = sorted(
        (r for r in rows if r.get("flag_small_expensive") or r.get("flag_large_cheap")),
        key=lambda r: (r.get("flag_small_expensive", 0), abs(r.get("cost_z", 0))),
        reverse=True,
    )[:max(1, top)]
    summary = {
        **stats,
        "unknown_vs_known": unk,
        "top_flagged": [{k: r.get(k) for k in
                         ("protein_id", "length", "cost_mean", "cost_z",
                          "flag_small_expensive", "flag_large_cheap", "known")}
                        for r in flagged],
        "source": {
            "cost_table": "Akashi & Gojobori 2002, PNAS 99:3695-3700, tabla 4",
            "proteome": str(faa),
            "labels": "protein_paths.tsv / genes.tsv (heurística)",
        },
    }
    summary_path = outdir / f"{genome}_summary.json"
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                            encoding="utf-8")
    outputs["summary"] = summary_path
    ctx.results["protein_cost"] = [summary_path]
    return ModuleResult("protein_cost", True, outputs=outputs,
                        metrics={"proteins": len(rows),
                                 "n_small_expensive": stats.get("n_small_expensive", 0),
                                 "n_large_cheap": stats.get("n_large_cheap", 0)},
                        warnings=["El coste es un descriptor de secuencia; no prueba función.",
                                  "La etiqueta conocida/desconocida es heurística."])


def _selftest() -> str:
    mod = _stats_module()
    assert callable(mod.characterize) and callable(mod.unknown_vs_known)
    return "motor de coste de aminoácidos OK"


MODULE = Module(
    id="protein_cost",
    name="Coste de aminoácidos",
    summary="Cruza longitud y coste biosintético por proteína y por proteoma; "
            "señala pequeñas-caras y grandes-baratas.",
    order=25,
    category="genómica",
    scope="species",
    modes=('species',),
    options=(
        Option("detail", "Guardar detalle por proteína", "bool", True,
               help="Escribe una fila por proteína además del resumen."),
        Option("top", "Proteínas marcadas en el resumen", "int", 20,
               min=1, max=200, step=5),
    ),
    docs="modules/protein_cost/README.md",
    input_kind="genome",
    run_label="Calcular coste",
    consumes=("proteins",),
    produces=("protein_cost_grid",),
    deliverable="protein_cost_grid",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "~1–5 s por proteoma (CPU)",
)
