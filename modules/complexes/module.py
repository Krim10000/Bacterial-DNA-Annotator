"""Complejos proteicos: resume candidatos por vecindad génica y evidencia."""
from __future__ import annotations

import json
from pathlib import Path

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit


def _read_tsv(path: Path) -> list[dict[str, str]]:
    import csv
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _counts(rows: list[dict[str, str]], key: str) -> dict[str, int]:
    out: dict[str, int] = {}
    for row in rows:
        value = (row.get(key) or "sin_dato").strip() or "sin_dato"
        out[value] = out.get(value, 0) + 1
    return dict(sorted(out.items(), key=lambda kv: (-kv[1], kv[0])))


def _status(data_root: Path) -> ModuleStatus:
    if not (data_root / "complexes").is_dir():
        return ModuleStatus(False, ("Faltan datos de complejos.",))
    return ModuleStatus(True, detail={"dir": str(data_root / "complexes")})


def _genome_status(data_root: Path, genome: str) -> ModuleStatus:
    path = data_root / "complexes" / f"{genome}.complexes.tsv"
    if path.is_file() and path.stat().st_size > 0:
        return ModuleStatus(True)
    return ModuleStatus(False, (
        f"Sin candidatos de complejo para {genome}.",
        "Es una tabla precalculada por genoma: genera la capa con "
        "`python scripts/complexes/build_candidates.py --fit --apply`."))


def _status_mode(data_root: Path, mode: str) -> ModuleStatus:
    if mode != "species":
        return ModuleStatus(False, (f"Modo no soportado: {mode}",))
    return _status(data_root)


@credit("SRC:complexportal", "SRC:string", "SRC:foldseek", role="complejos y homología estructural")
@credit("SRC:pdb", "SRC:uniprot", role="estructuras y anotación")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("complexes", False, error="Selecciona un genoma.")
    path = ctx.data_root / "complexes" / f"{genome}.complexes.tsv"
    if not path.exists():
        return ModuleResult("complexes", False,
                            error=f"Sin candidatos de complejo para {genome}.")
    rows = _read_tsv(path)
    order = {"low": 0, "medium": 1, "high": 2}
    minimum = order.get(str(ctx.config.get("min_confidence") or "low"), 0)
    rows = [r for r in rows
            if order.get((r.get("confidence") or "low").lower(), 0) >= minimum]
    if ctx.config.get("only_complete"):
        rows = [r for r in rows if r.get("status") == "complex_complete"]
    data = {
        "mode": "species",
        "genome": genome,
        "source": "catalog_cache",
        "source_path": str(path.relative_to(ctx.data_root)),
        "rows": len(rows),
        "by_status": _counts(rows, "status"),
        "by_confidence": _counts(rows, "confidence"),
        "by_name": _counts(rows, "name"),
        "complete": sum(1 for r in rows if r.get("status") == "complex_complete"),
    }
    outdir = ctx.out_root / "complexes"
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"{genome}_complexes_summary.json"
    out.write_text(json.dumps(data, ensure_ascii=False, indent=2),
                   encoding="utf-8")
    ctx.results["complexes"] = [out]
    return ModuleResult("complexes", True, outputs={"summary": out},
                        metrics={"rows": len(rows), "complete": data["complete"]},
                        warnings=["La vecindad génica no demuestra interacción física.",
                                  "Modo especie: se reutiliza el cache; no se "
                                  "recalculó el pipeline de complejos."])


def _selftest() -> str:
    from complexes import infer
    assert callable(infer)
    return "motor de complejos OK"


MODULE = Module(
    id="complexes",
    name="Complejos proteicos",
    summary="Resume candidatos a complejo por vecindad, evidencia y "
            "completitud de subunidades.",
    order=45,
    category="estructura",
    scope="catalog_species",
    modes=('species',),
    options=(
        Option("min_confidence", "Confianza mínima", "select", "low",
               choices=("low", "medium", "high"),
               help="Filtro de presentación; no recalcula el modelo."),
        Option("only_complete", "Solo complejos completos", "bool", False,
               help="Excluye parciales y subcomplejos."),
    ),
    genome_status_fn=_genome_status,
    docs="modules/complexes/README.md",
    input_kind="genome",
    run_label="Resumir complejos",
    consumes=("genome",),
    produces=("complexes",),
    deliverable="complexes",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    mode_status_fn=_status_mode,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee la tabla)",
)
