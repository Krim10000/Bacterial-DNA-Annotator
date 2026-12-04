"""Recomendación de análisis posterior por proteína.

Convierte varias señales ya calculadas en **una recomendación explícita y
revisable** por proteína, para que la siguiente acción no dependa de la
memoria de quien miró la tabla:

- confianza del modelo (pLDDT/pTM del catálogo ESMFold);
- homólogo Swiss-Prot (identidad y cobertura): ¿hay plantilla?;
- coste biosintético relativo dentro de la especie (``cost_z``);
- evidencia de sitio metálico (``metal_candidates_v3``).

Regla (documentada y en el código):

| situación | recomendación |
|---|---|
| homólogo ≥30 % id y ≥70 % cob | ``modelo_plantilla`` — no gastar GPU |
| sin homólogo, ≤150 aa, pLDDT bajo | ``predecir_desorden`` — probablemente IDP |
| sin homólogo, >150 aa, pLDDT bajo | ``plegar_gpu`` — el caso que sí pide de novo |
| candidato metálico strong y tier A/B | ``revisar_sitio_metal`` |

Y en paralelo, ``model_advice`` dice con qué herramienta mirarla:
``plantilla`` (hay homólogo), ``msa_model`` (pLDDT bajo sin homólogo: AF2/Boltz,
que sí usan MSA), ``desorden`` (corta y floja: predecir desorden) o ``ninguno``.
| pLDDT ≥0,80 y sin señales | ``sin_accion`` |

La recomendación **no** afirma nada sobre la proteína: propone el próximo paso
y deja la razón escrita.

Salida (bajo ``data_root``):

- ``sigma/structures/analysis_recommendations.tsv``
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

STRUCT = Path("sigma/structures")
CATALOG = STRUCT / "esmfold_catalog.tsv"
LEGACY = STRUCT / "kaggler_catalog.tsv"
METALS = STRUCT / "metal_candidates_v3.tsv"
OUTPUT = STRUCT / "analysis_recommendations.tsv"
COST_DIR = Path("sigma/protein_cost/by_genome")

COLUMNS = ("accession", "genome", "protein_id", "length", "plddt", "ptm",
           "tier", "cost_z", "pident", "coverage", "metal_level",
           "recommendation", "reason", "model_advice", "model_reason",
           "priority")
SCHEMA = "analysis_recommendations/1"

MIN_PIDENT, MIN_COVERAGE = 30.0, 0.70
SHORT_PROTEIN = 150
LOW_PLDDT, HIGH_PLDDT = 0.70, 0.80
#: Orden de atención: menor = antes.
PRIORITY = {"revisar_sitio_metal": 1, "plegar_gpu": 2,
            "predecir_desorden": 3, "modelo_plantilla": 4, "sin_accion": 5}


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _catalog_rows(esmfold_dir: Path) -> list[dict[str, str]]:
    rows = _read_tsv(Path(esmfold_dir))
    return rows


def _homologs(data_root: Path) -> dict[tuple[str, str], tuple[float, float]]:
    out: dict[tuple[str, str], tuple[float, float]] = {}
    base = data_root / "annotations_ab_initio"
    if not base.is_dir():
        return out
    for genome_dir in sorted(p for p in base.iterdir() if p.is_dir()):
        for row in _read_tsv(genome_dir / "protein_paths.tsv"):
            try:
                out[(genome_dir.name, row.get("protein_id", ""))] = (
                    float(row.get("pident") or 0),
                    float(row.get("coverage") or 0))
            except ValueError:
                continue
    return out


def _costs(data_root: Path) -> dict[tuple[str, str], float]:
    out: dict[tuple[str, str], float] = {}
    base = data_root / COST_DIR
    if not base.is_dir():
        return out
    import gzip
    for path in sorted(base.glob("*.tsv.gz")):
        genome = path.name[:-len(".tsv.gz")]
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                try:
                    out[(genome, row.get("protein_id", ""))] = float(row["cost_z"])
                except (KeyError, ValueError):
                    continue
    return out


def _metal_levels(data_root: Path) -> dict[str, str]:
    """``accession -> mejor nivel de evidencia metálica``."""
    order = {"confirmed": 0, "strong": 1, "moderate": 2, "weak": 3}
    best: dict[str, str] = {}
    for row in _read_tsv(data_root / METALS):
        acc = row.get("accession", "")
        level = row.get("metal_evidence_level", "")
        if not acc or level not in order:
            continue
        if acc not in best or order[level] < order[best[acc]]:
            best[acc] = level
    return best


def recommend(plddt: float, tier: str, length: int, pident: float,
              coverage: float, metal_level: str) -> tuple[str, str]:
    """Devuelve ``(recomendación, razón)``; función pura y comprobable."""
    has_homolog = pident >= MIN_PIDENT and coverage >= MIN_COVERAGE
    if metal_level in {"confirmed", "strong"} and tier in {"A", "B"}:
        return ("revisar_sitio_metal",
                f"metal {metal_level} en tier {tier}; revisar coordinación")
    if has_homolog:
        return ("modelo_plantilla",
                f"homólogo {pident:.0f} % id / {coverage:.0%} cob")
    if plddt and plddt < LOW_PLDDT:
        if 0 < length <= SHORT_PROTEIN:
            return ("predecir_desorden",
                    f"pLDDT {plddt:.2f} y {length} aa sin homólogo; probable IDP")
        return ("plegar_gpu",
                f"pLDDT {plddt:.2f} sin homólogo en {length} aa")
    if plddt >= HIGH_PLDDT:
        return ("sin_accion", f"pLDDT {plddt:.2f} sin señales pendientes")
    return ("sin_accion", "sin señal que justifique otra acción")


def model_advice(plddt: float, length: int, pident: float,
                 coverage: float) -> tuple[str, str]:
    """Con qué modelo conviene mirar esta proteína, si es que conviene.

    Es ortogonal a la recomendación de acción: dice **qué herramienta**, no
    **qué hacer**. ESMFold es de secuencia única; cuando el pLDDT es bajo y no
    hay plantilla, el remedio concreto es un modelo con MSA (AF2-ColabFold,
    Boltz-2 o AF3). Cuando la proteína es corta, el problema suele ser
    desorden y ningún modelo lo arregla.
    """
    has_homolog = pident >= MIN_PIDENT and coverage >= MIN_COVERAGE
    if has_homolog:
        return ("plantilla",
                f"homólogo {pident:.0f} % / {coverage:.0%}: modelar por plantilla "
                "antes que replegar")
    if not plddt or plddt >= LOW_PLDDT:
        return ("ninguno", "pLDDT suficiente para lo que se va a afirmar")
    if 0 < length <= SHORT_PROTEIN:
        return ("desorden",
                f"pLDDT {plddt:.2f} en {length} aa: predecir desorden antes que "
                "plegar; un modelo de MSA devolvería baja confianza igual")
    return ("msa_model",
            f"pLDDT {plddt:.2f} sin homólogo en {length} aa: ESMFold va sin MSA; "
            "AF2-ColabFold o Boltz-2 sí la usan y es donde se espera mejora")


def build_recommendations(data_root: Path) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Cruza catálogo, homólogos, coste y metales; no escribe."""
    catalog_path = data_root / CATALOG
    if not catalog_path.is_file():
        catalog_path = data_root / LEGACY
    rows = _catalog_rows(catalog_path)
    homologs = _homologs(data_root)
    costs = _costs(data_root)
    metals = _metal_levels(data_root)
    out: list[dict[str, str]] = []
    for row in rows:
        acc = row.get("accession", "")
        genome = row.get("genome", "")
        pid = row.get("protein_id", "")
        try:
            plddt = float(row.get("plddt") or 0)
        except ValueError:
            plddt = 0.0
        try:
            length = int(float(row.get("length") or 0))
        except ValueError:
            length = 0
        pident, coverage = homologs.get((genome, pid), (0.0, 0.0))
        level = metals.get(acc, "")
        rec, reason = recommend(plddt, row.get("tier", ""), length, pident,
                                coverage, level)
        advice, advice_reason = model_advice(plddt, length, pident, coverage)
        out.append({
            "accession": acc, "genome": genome, "protein_id": pid,
            "length": str(length), "plddt": f"{plddt:.3f}",
            "ptm": row.get("ptm", ""), "tier": row.get("tier", ""),
            "cost_z": (f"{costs[(genome, pid)]:.2f}" if (genome, pid) in costs else ""),
            "pident": f"{pident:.1f}", "coverage": f"{coverage:.2f}",
            "metal_level": level, "recommendation": rec, "reason": reason,
            "model_advice": advice, "model_reason": advice_reason,
            "priority": str(PRIORITY[rec]),
        })
    out.sort(key=lambda r: (int(r["priority"]), -int(r["length"] or 0), r["accession"]))
    summary = {
        "module": "next_analysis",
        "schema": SCHEMA,
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "proteins": len(out),
        "by_recommendation": dict(sorted(Counter(
            r["recommendation"] for r in out).items())),
        "by_model_advice": dict(sorted(Counter(
            r["model_advice"] for r in out).items())),
        "criteria": {"min_pident": MIN_PIDENT, "min_coverage": MIN_COVERAGE,
                     "short_protein": SHORT_PROTEIN,
                     "low_plddt": LOW_PLDDT, "high_plddt": HIGH_PLDDT},
        "limits": [
            "Recomienda el próximo paso, no afirma función.",
            "cost_z se lee del perfil de coste si está calculado; si no, va vacío.",
        ],
    }
    return out, summary


def write_recommendations(data_root: Path, rows: list[dict[str, str]],
                          summary: dict[str, Any]) -> tuple[Path, Path]:
    root = Path(data_root) / STRUCT
    root.mkdir(parents=True, exist_ok=True)
    path = root / OUTPUT.name
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    spath = root / "analysis_recommendations_summary.json"
    spath.write_text(json.dumps({**summary, "tsv": str(path)}, indent=1,
                                ensure_ascii=False) + "\n", encoding="utf-8")
    return path, spath


def _status(data_root: Path) -> ModuleStatus:
    has_catalog = any((Path(data_root) / p).is_file() for p in (CATALOG, LEGACY))
    if not has_catalog:
        return ModuleStatus(False, ("falta esmfold_catalog.tsv (o su espejo)",),
                            {"mode": "catalog"})
    return ModuleStatus(True, detail={"mode": "catalog", "metals": (Path(data_root) / METALS).is_file()})


@credit("SRC:esmfold", role="confianza del modelo ESMFold")
def _run(ctx: RunContext, inputs: Any = None) -> ModuleResult:
    rows, summary = build_recommendations(ctx.data_root)
    if not rows:
        return ModuleResult("next_analysis", False,
                            error="No hay catálogo ESMFold para recomendar.")
    tsv, spath = write_recommendations(ctx.data_root, rows, summary)
    ctx.log(f"next_analysis: {summary['proteins']} proteínas, "
            f"{summary['by_recommendation']}")
    return ModuleResult("next_analysis", True,
                        outputs={"recommendations": tsv, "summary": spath},
                        metrics={"proteins": summary["proteins"],
                                 **summary["by_recommendation"],
                                 "model_advice": summary["by_model_advice"]})


def _selftest() -> str:
    assert recommend(0.55, "C", 100, 0, 0, "")[0] == "predecir_desorden"
    assert recommend(0.55, "C", 400, 0, 0, "")[0] == "plegar_gpu"
    assert recommend(0.90, "A", 400, 45, 0.85, "")[0] == "modelo_plantilla"
    assert recommend(0.90, "A", 400, 12, 0.2, "")[0] == "sin_accion"  # homólogo débil
    assert recommend(0.85, "A", 400, 0, 0, "strong")[0] == "revisar_sitio_metal"
    assert recommend(0.95, "A", 400, 0, 0, "")[0] == "sin_accion"
    # el consejo de modelo es ortogonal a la acción
    assert model_advice(0.55, 400, 0, 0)[0] == "msa_model"
    assert model_advice(0.55, 100, 0, 0)[0] == "desorden"
    assert model_advice(0.55, 400, 45, 0.85)[0] == "plantilla"
    assert model_advice(0.95, 400, 0, 0)[0] == "ninguno"
    return "reglas de recomendación y consejo de modelo OK"


MODULE = Module(
    id="next_analysis",
    name="Análisis posterior recomendado",
    summary="Recomienda por proteína el siguiente paso (plantilla, plegar en "
            "GPU, desorden o revisar metal) con la razón escrita, para que el "
            "DAG y la GUI sepan qué falta.",
    order=39,
    category="estructura",
    scope="catalog",
    modes=("catalog",),
    version="1.0.0",
    consumes=("esmfold_catalog", "metal_candidates_v3"),
    produces=("analysis_recommendations",),
    options=(
        Option("short_protein", "Umbral de proteína corta (aa)", "int",
               SHORT_PROTEIN, min=10, max=1000, step=10),
        Option("low_plddt", "pLDDT bajo (desorden posible)", "float", LOW_PLDDT,
               min=0, max=1, step=0.05),
    ),
    docs="modules/next_analysis/README.md",
    input_kind=None,
    run_label="Calcular recomendaciones",
    deliverable="analysis_recommendations",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "segundos; sólo lee tablas",
)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=PROJECT_ROOT / "data")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    rows, summary = build_recommendations(args.data_root)
    write_recommendations(args.data_root, rows, summary)
    if args.json:
        print(json.dumps(summary, indent=2, ensure_ascii=False))
    else:
        print(summary["by_recommendation"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
