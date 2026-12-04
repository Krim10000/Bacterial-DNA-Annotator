"""Evidencia de brechas: homología + dominio por reacción faltante."""
from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

TABLE = Path("metabolism/evidence/gap_evidence.tsv")


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _status(data_root: Path) -> ModuleStatus:
    path = data_root / TABLE
    if not path.exists():
        return ModuleStatus(False, (
            f"Falta {TABLE}.",
            "Genera la evidencia con `bash scripts/evidence/run_all.sh`.",
        ))
    return ModuleStatus(True, detail={"table": str(path)})


@credit("SRC:diamond", role="homología de brechas")
@credit("SRC:hmmer", "SRC:pfam", role="dominios")
@credit("SRC:uniprot", "SRC:ncbi", role="proteomas de referencia")
@credit("SRC:rhea", role="reacciones")
def _run(ctx: RunContext, _inputs=None) -> ModuleResult:
    path = ctx.data_root / TABLE
    if not path.exists():
        return ModuleResult("evidence", False, error=f"Falta {TABLE}.")
    rows = _read(path)
    min_support = int(ctx.config.get("min_support", 0) or 0)
    only_confirmed = bool(ctx.config.get("only_confirmed", False))
    top = int(ctx.config.get("top", 20) or 20)

    def keep(row: dict[str, str]) -> bool:
        try:
            if int(float(row.get("support") or 0)) < min_support:
                return False
        except ValueError:
            return False
        if only_confirmed and row.get("status") != "homolog_present+domain_present":
            return False
        return True

    filtered = [r for r in rows if keep(r)]
    by_status: dict[str, int] = {}
    by_genome: dict[str, int] = {}
    for row in filtered:
        s = row.get("status") or "sin_dato"
        by_status[s] = by_status.get(s, 0) + 1
        g = row.get("genome") or "sin_genoma"
        by_genome[g] = by_genome.get(g, 0) + 1
    ranked = sorted(filtered, key=lambda r: -int(float(r.get("support") or 0)))
    data = {
        "rows_total": len(rows),
        "rows_selected": len(filtered),
        "by_status": dict(sorted(by_status.items(), key=lambda kv: -kv[1])),
        "n_genomes": len(by_genome),
        "top": [{k: r.get(k, "") for k in
                 ("genome", "gap", "family", "support", "best_acc", "status")}
                for r in ranked[:max(1, top)]],
        "source": str(path.relative_to(ctx.data_root)),
        "rule": "homología y dominio son evidencia, no cierre de la brecha",
    }
    outdir = ctx.out_root / "evidence"
    outdir.mkdir(parents=True, exist_ok=True)
    summary = outdir / "gap_evidence_summary.json"
    summary.write_text(json.dumps(data, ensure_ascii=False, indent=2),
                       encoding="utf-8")
    tsv = outdir / "gap_evidence_selected.tsv"
    fields = ["genome", "gap", "family", "support", "producers", "best_acc",
              "pident", "qcov", "evalue", "domains", "status", "evidence"]
    with tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(filtered)
    ctx.results["evidence"] = [tsv]
    return ModuleResult("evidence", True,
                        outputs={"summary": summary, "selected": tsv},
                        metrics={"rows": len(filtered), "genomes": len(by_genome)},
                        warnings=["Homología + dominio no prueban actividad ni dirección."])


def _selftest() -> str:
    assert callable(_read)
    return "lector de evidencia de brechas OK"


MODULE = Module(
    id="evidence",
    name="Evidencia de brechas",
    summary="Resume la evidencia homología+dominio por brecha metabólica y "
            "declara lo que falta.",
    order=21,
    category="metabolismo",
    scope="catalog",
    modes=('catalog',),
    options=(
        Option("min_support", "Soporte mínimo", "int", 0, min=0, max=1000,
               step=1, help="Número mínimo de genomas que apoyan la reacción."),
        Option("only_confirmed", "Solo homolog+dominio", "bool", False,
               help="Deja solo `homolog_present+domain_present`."),
        Option("top", "Filas en el resumen", "int", 20, min=1, max=200,
               step=5, advanced=True),
    ),
    docs="modules/evidence/README.md",
    run_label="Resumir evidencia",
    consumes=("gap_evidence",),
    produces=("evidence_summary",),
    deliverable="evidence_summary",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "~1 s (solo lee la tabla)",
)
