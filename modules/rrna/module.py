"""rRNA: Infernal/Rfam con respaldo barrnap, como módulo independiente."""
from __future__ import annotations

import csv
import json
import re
import tempfile
from pathlib import Path
from typing import Any

from modules._bridge import ROOT
from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit


def _status(data_root: Path) -> ModuleStatus:
    import shutil
    tool = shutil.which("cmsearch")
    fallback = shutil.which("barrnap")
    if not tool and not fallback:
        return ModuleStatus(False, ("Faltan cmsearch (Infernal) y barrnap.",))
    model = data_root / "rfam_models" / "bac_rRNA.cm"
    if tool and not model.exists():
        return ModuleStatus(False, (
            f"Falta {model.relative_to(data_root)}.",
            "Constrúyelo con `bash scripts/rrna/00_build_ncrna_panel.sh` o usa barrnap.",
        ))
    return ModuleStatus(True, detail={"cmsearch": bool(tool), "barrnap": bool(fallback),
                                      "model": str(model)})


def _safe(name: str) -> str:
    stem = Path(name).name
    for ext in (".gz", ".fna", ".fa", ".fasta", ".fas"):
        if stem.lower().endswith(ext):
            stem = stem[: -len(ext)]
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", stem)[:80] or "genoma"


@credit("SRC:infernal", "SRC:rfam", "SRC:barrnap", role="detección de rRNA contra Rfam")
def _run(ctx: RunContext, inputs: Any) -> ModuleResult:
    from rrna_calling import call_rrna_fasta, default_cm_path

    if not inputs:
        return ModuleResult("rrna", False, error="No hay archivos FASTA.")
    outdir = ctx.out_root / "rrna"
    outdir.mkdir(parents=True, exist_ok=True)
    strategy = str(ctx.config.get("strategy") or "recall")
    rows: list[dict[str, Any]] = []
    metrics: dict[str, Any] = {}
    warnings: list[str] = []
    for item in inputs:
        name, data = (item.get("name", "genoma.fna"), item.get("data", b"")) \
            if isinstance(item, dict) else item
        stem = _safe(str(name))
        with tempfile.TemporaryDirectory(prefix="rrna_") as td:
            fasta = Path(td) / f"{stem}.fna"
            if bytes(data)[:2] == b"\x1f\x8b":
                import gzip
                data = gzip.decompress(bytes(data))
            fasta.write_bytes(bytes(data))
            cm = ctx.data_root / "rfam_models" / "bac_rRNA.cm"
            res = call_rrna_fasta(
                fasta, cm_path=cm if cm.exists() else default_cm_path(ROOT),
                strategy=strategy,
                cpu=int(ctx.config.get("cpu", 2) or 2),
            )
        features = res.get("features", [])
        for f in features:
            f["genome"] = stem
            rows.append(f)
        metrics[stem] = {"features": len(features), "tool": res.get("tool"),
                         "strategy": res.get("strategy"),
                         "reason": res.get("reason", "")}
        if not features:
            warnings.append(f"{name}: sin rRNA ({res.get('reason', 'sin hits')}).")

    path = outdir / "rrna.tsv"
    fields = ["genome", "contig", "type", "start", "end", "strand", "product",
              "source", "score", "evalue", "rfam", "model"]
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    summary = outdir / "rrna_summary.json"
    summary.write_text(json.dumps(metrics, ensure_ascii=False, indent=2),
                       encoding="utf-8")
    ctx.results["rrna"] = [path]
    return ModuleResult("rrna", True,
                        outputs={"features": path, "summary": summary},
                        metrics={"features": len(rows), "genomes": len(metrics)},
                        warnings=warnings + [
                            "La estrategia `recall` prioriza copias; para bordes exactos usa `exact`.",
                            "rRNA no demuestra función más allá del tipo asignado.",
                        ])


def _selftest() -> str:
    from rrna_calling import call_rrna_fasta, default_cm_path
    assert callable(call_rrna_fasta) and callable(default_cm_path)
    return "motor de rRNA OK"


MODULE = Module(
    id="rrna",
    name="ARN ribosómico (rRNA)",
    summary="Llama 16S/23S/5S con Infernal/Rfam y respaldo barrnap; declara "
            "herramienta y estrategia.",
    order=11,
    category="anotación",
    scope="species",
    modes=('species',),
    options=(
        Option("strategy", "Estrategia", "select", "recall",
               choices=("recall", "balanced", "exact", "fast"),
               help="recall = copias; exact = bordes de Infernal/Rfam."),
        Option("cpu", "Hilos", "int", 2, min=1, max=8, step=1, advanced=True),
    ),
    docs="modules/rrna/README.md",
    input_kind="fasta",
    run_label="Anotar rRNA",
    consumes=("genome", "rfam_rrna_model"),
    produces=("rrna_features",),
    deliverable="rrna_features",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "~2–20 s por genoma (según estrategia y copias)",
)
