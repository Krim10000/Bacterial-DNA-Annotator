"""Resultados de plegado ESMFold: del lote plegado al catálogo del proyecto.

Este módulo **actualiza** el estado estructural de las proteínas que se
plegaron con ESMFold. No inventa taxonomía: registra una fuente más
(``esmfold``) junto a ``afdb`` y ``pdb``, y deja a esas proteínas en igualdad
con las demás para pockets, metales y alostería.

Reutiliza la lógica de indexado de ``scripts/sigma/99_ingest_kaggler.py``
—parseo de zips, ``metrics.tsv``, tier por pLDDT/pTM— sin duplicarla.

Salidas (bajo ``data_root``, donde las leen los scripts):

- ``sigma/structures/esmfold_catalog.tsv``        catálogo canónico
- ``sigma/structures/esmfold_pending_targets.tsv`` dianas aún sin estructura
- ``sigma/structures/esmfold_summary.json``
- ``sigma/structures/kaggler_catalog.tsv``        espejo heredado (compatibilidad)
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

INGEST = PROJECT_ROOT / "scripts/sigma/99_ingest_kaggler.py"
STRUCT = Path("sigma/structures")
CATALOG = STRUCT / "esmfold_catalog.tsv"
LEGACY = STRUCT / "kaggler_catalog.tsv"
PENDING = STRUCT / "esmfold_pending_targets.tsv"
SUMMARY = STRUCT / "esmfold_summary.json"
DEFAULT_BLOCKS = "Kaggler"

COLUMNS = ("accession", "genome", "protein_id", "length", "plddt", "ptm",
           "tier", "tier_reason", "block", "source", "compute_venue",
           "description", "afdb_exists")
SCHEMA = "esmfold_results/1"


def _load_ingest():
    spec = importlib.util.spec_from_file_location("_ingest_kaggler", INGEST)
    if spec is None or spec.loader is None:
        raise ImportError(f"no se pudo cargar {INGEST}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _pending_targets(data_root: Path, covered: set[str]) -> list[dict[str, str]]:
    """Dianas desconocidas que siguen sin estructura (ni ESMFold ni AFDB)."""
    import csv
    path = Path(data_root) / "metabolism/targets/UNCHAR_UNIQUE_3931.tsv"
    if not path.is_file():
        return []
    out = []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for target in csv.DictReader(fh, delimiter="\t"):
            pdb = str(target.get("pdb") or "").strip()
            if target.get("uniprot") in covered or (pdb and Path(pdb).exists()):
                continue
            out.append({"uniprot": target.get("uniprot", ""),
                        "genome": target.get("genome", ""),
                        "protein_id": target.get("protein_id", "")})
    return out


def build_results(data_root: Path, blocks_dir: Path,
                  compute_venue: str = "kaggle") -> dict[str, Any]:
    """Indexa los lotes plegados una sola vez y devuelve todo lo derivado."""
    ingest = _load_ingest()
    res = ingest.build(Path(data_root), Path(blocks_dir))
    rows = [{**row, "source": "esmfold", "compute_venue": compute_venue}
            for row in res.get("catalog", [])]
    covered = {r["accession"] for r in rows}
    pending = _pending_targets(data_root, covered)
    summary = {
        "module": "esmfold_results",
        "schema": SCHEMA,
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "source": "esmfold",
        "compute_venue": compute_venue,
        "blocks_dir": str(blocks_dir),
        "structures": len(rows),
        "genomes": len({r["genome"] for r in rows if r.get("genome")}),
        "tiers": res.get("n_tiers", {}),
        "coverage": {
            "targets": res.get("n_unknown_targets", 0),
            "with_structure": res.get("n_union", 0),
            "missing": len(pending),
        },
        "pending": len(pending),
        "errors": res.get("errors", []),
        "limits": [
            "esmfold es una fuente más de estructura, no una categoría de proteína.",
            "El tier A/B/C es confianza del modelo (pLDDT/pTM), no calidad biológica.",
        ],
    }
    return {"rows": rows, "summary": summary, "pending": pending,
            "genomes": res.get("genomes", {})}


def write_results(data_root: Path, out: dict[str, Any],
                  mirror_legacy: bool = True) -> dict[str, Path]:
    """Escribe catálogo canónico, pendientes, resumen y espejo heredado."""
    import csv
    root = Path(data_root) / STRUCT
    root.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}
    catalog = root / CATALOG.name
    # Se conservan TODAS las columnas de 99 (más source/compute_venue): los
    # scripts 102/105/126/134 leen campos como `status` o `pdb_member`, y el
    # espejo debe seguir siendo compatible.
    extra = [k for row in out["rows"] for k in row if k not in COLUMNS]
    fieldnames = list(dict.fromkeys(list(COLUMNS) + extra))
    with catalog.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out["rows"])
    paths["catalog"] = catalog
    if mirror_legacy:
        legacy = root / LEGACY.name
        legacy.write_text(catalog.read_text(encoding="utf-8"), encoding="utf-8")
        paths["legacy"] = legacy
    pending = root / PENDING.name
    with pending.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["uniprot", "genome", "protein_id"],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out["pending"])
    paths["pending"] = pending
    summary_path = root / SUMMARY.name
    summary = {**out["summary"], "catalog": str(catalog), "pending_path": str(pending)}
    summary_path.write_text(json.dumps(summary, indent=1, ensure_ascii=False) + "\n",
                            encoding="utf-8")
    paths["summary"] = summary_path
    return paths


def _status(data_root: Path) -> ModuleStatus:
    blocks = Path(data_root) / DEFAULT_BLOCKS
    if not blocks.is_dir():
        return ModuleStatus(False, (f"no hay lotes plegados en {blocks}",),
                            {"mode": "catalog"})
    if not INGEST.is_file():
        return ModuleStatus(False, ("falta 99_ingest_kaggler.py",),
                            {"mode": "catalog"})
    return ModuleStatus(True, detail={"blocks": str(blocks), "mode": "catalog"})


@credit("SRC:esmfold", role="plegado de proteínas")
@credit("SRC:afdb", "SRC:pdb", role="estructuras de referencia")
def _run(ctx: RunContext, inputs: Any = None) -> ModuleResult:
    venue = str(ctx.config.get("compute_venue", "kaggle"))
    blocks = Path(ctx.config.get("blocks_dir") or (ctx.data_root / DEFAULT_BLOCKS))
    out = build_results(ctx.data_root, blocks, venue)
    paths = write_results(ctx.data_root, out,
                          mirror_legacy=bool(ctx.config.get("mirror_legacy", True)))
    summary = out["summary"]
    ctx.log(f"esmfold_results: {summary['structures']} estructuras, "
            f"cobertura {summary['coverage']['with_structure']}/"
            f"{summary['coverage']['targets']}, faltan {summary['coverage']['missing']}.")
    return ModuleResult("esmfold_results", True, outputs=paths,
                        metrics={**summary["coverage"],
                                 "structures": summary["structures"],
                                 "tiers": summary["tiers"]})


def _selftest() -> str:
    assert CATALOG.name == "esmfold_catalog.tsv"
    assert "compute_venue" in COLUMNS and "block" in COLUMNS
    assert INGEST.is_file(), f"falta {INGEST}"
    return "contrato del catálogo ESMFold OK"


MODULE = Module(
    id="esmfold_results",
    name="Resultados ESMFold",
    summary="Ingesta los lotes plegados con ESMFold y actualiza el catálogo "
            "estructural del proyecto. Kaggle/Modal queda como compute_venue.",
    order=37,
    category="estructura",
    scope="catalog",
    modes=("catalog",),
    version="1.0.0",
    consumes=("esmfold_queue",),
    produces=("esmfold_catalog", "esmfold_pending"),
    options=(
        Option("blocks_dir", "Directorio de lotes plegados", "text", DEFAULT_BLOCKS,
               help="Relativo a data_root; por defecto Kaggler."),
        Option("compute_venue", "Sitio de cómputo", "text", "kaggle",
               help="kaggle | modal | local. Se anota, no cambia los datos."),
        Option("mirror_legacy", "Escribir espejo kaggler_catalog.tsv", "bool", True,
               help="Compatibilidad con los scripts 102/105/126/134."),
    ),
    docs="modules/esmfold_results/README.md",
    input_kind=None,
    run_label="Actualizar catálogo ESMFold",
    deliverable="esmfold_catalog",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "segundos a un par de minutos (índice de zips)",
)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=PROJECT_ROOT / "data")
    parser.add_argument("--venue", default="kaggle")
    parser.add_argument("--no-mirror", action="store_true")
    args = parser.parse_args(argv)
    out = build_results(args.data_root, args.data_root / DEFAULT_BLOCKS, args.venue)
    paths = write_results(args.data_root, out, mirror_legacy=not args.no_mirror)
    print(json.dumps({k: str(v) for k, v in paths.items()}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
