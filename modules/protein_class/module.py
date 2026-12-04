"""Clasificador de proteínas por capas: secuencia → dominio → estructura → contexto."""
from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from modules._bridge import ROOT  # noqa: F401  (añade webapp/ al sys.path)
from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

TABLE = Path("labels/protein_class")


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _counts(rows: list[dict[str, str]], key: str) -> dict[str, int]:
    out: dict[str, int] = {}
    for row in rows:
        value = (row.get(key) or "sin_dato").strip() or "sin_dato"
        out[value] = out.get(value, 0) + 1
    return dict(sorted(out.items(), key=lambda kv: (-kv[1], kv[0])))


def _status(data_root: Path) -> ModuleStatus:
    path = data_root / TABLE
    if not path.is_dir() or not any(path.glob("*.tsv")):
        return ModuleStatus(False, (
            f"Faltan clases en {TABLE}.",
            "Genera con el clasificador por capas (`protein_class_router`).",
        ))
    return ModuleStatus(True, detail={"dir": str(path)})


@credit("SRC:pfam", "SRC:go", "SRC:goa", role="dominios y ontología")
@credit("SRC:uniprot", role="anotación")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("protein_class", False, error="Selecciona un genoma.")
    path = ctx.data_root / TABLE / f"{genome}.tsv"
    if not path.exists():
        return ModuleResult("protein_class", False,
                            error=f"Sin clases para {genome}.")
    rows = _read(path)
    classes = _counts(rows, "protein_class")
    routes = _counts(rows, "route")
    confidence = _counts(rows, "class_confidence")
    coverage = _counts(rows, "coverage")
    only_known = bool(ctx.config.get("only_known", False))
    if only_known:
        rows = [r for r in rows if r.get("protein_class") != "unknown"]
    outdir = ctx.out_root / "protein_class"
    outdir.mkdir(parents=True, exist_ok=True)
    selected = outdir / f"{genome}_protein_class.tsv"
    fields = list(rows[0]) if rows else ["genome", "gene_id", "protein_class"]
    with selected.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    summary = {
        "genome": genome,
        "source": str(path.relative_to(ctx.data_root)),
        "genes": len(rows),
        "by_class": classes,
        "by_route": routes,
        "by_confidence": confidence,
        "coverage": coverage,
        "layers": ["secuencia", "dominio/Pfam", "estructura", "contexto/operón"],
        "rule": "clase probable y ruta; no es una anotación funcional",
    }
    out = outdir / f"{genome}_protein_class_summary.json"
    out.write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                   encoding="utf-8")
    ctx.results["protein_class"] = [out]
    return ModuleResult("protein_class", True,
                        outputs={"summary": out, "classes": selected},
                        metrics={"genes": len(rows), "classes": len(classes)},
                        warnings=["`unknown` no significa no-enzima: falta evidencia.",
                                  "La clase no es una probabilidad calibrada."])


def _selftest() -> str:
    from protein_class_router import PROTEIN_CLASSES
    assert "enzyme_like" in PROTEIN_CLASSES and "sigma_regulator" in PROTEIN_CLASSES
    return "router de clases y sus 7 clases OK"


MODULE = Module(
    id="protein_class",
    name="Clases de proteína",
    summary="Clasifica por capas (secuencia, dominio, estructura, contexto) y "
            "elige la rama de análisis; no es una anotación funcional.",
    order=28,
    category="anotación",
    scope="reference_species",
    modes=('species',),
    options=(
        Option("only_known", "Solo clases conocidas", "bool", False,
               help="Excluye `unknown`; no convierte el resto en negativo."),
    ),
    docs="modules/protein_class/README.md",
    input_kind="genome",
    run_label="Resumir clases",
    consumes=("protein_class_table",),
    produces=("protein_class_table",),
    deliverable="protein_class_table",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee la tabla)",
)
