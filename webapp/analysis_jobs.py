"""Cola de análisis de proteínas con herramientas seleccionables.

Un solo trabajo en segundo plano recibe:
- proteínas seleccionadas (id, secuencia, genoma, estado plegado),
- herramientas (pockets, enzymm, metals, function),
- número de workers y opción de plegar antes las que falten.

El proceso escribe log y ``analysis_summary.json``; la GUI lo muestra con una
consola auto-refrescable.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Iterable

try:
    from . import fold_jobs
except ImportError:  # app.py con webapp/ en sys.path
    import fold_jobs  # type: ignore

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = PROJECT_ROOT / "scripts" / "analyze_batch.py"
TOOLS = ("pockets", "fpocket", "enzymm", "metals", "function",
         "prosite", "alphafill")


def _rows(rows: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    out = []
    for row in rows:
        out.append({
            "protein_id": str(row.get("protein_id", "")),
            "sequence": str(row.get("sequence", "")),
            "genome": str(row.get("genome", "")),
            "length": int(row.get("length") or len(str(row.get("sequence", "")))),
            "folded": bool(row.get("folded")),
            "accession": str(row.get("accession", "")),
            "pdb": str(row.get("pdb", "")),
        })
    return out


def start_analysis(rows: Iterable[dict[str, Any]], tools: Iterable[str], *,
                   workers: int = 1, auto_fold: bool = False,
                   force: bool = False, data_root: str | Path,
                   out_root: str | Path) -> dict[str, Any]:
    """Escribe el spec y lanza la cola de análisis."""
    selected = [tool for tool in tools if tool in TOOLS]
    if not selected:
        raise ValueError("selecciona al menos una herramienta")
    folder = Path(out_root) / "analysis_queue"
    folder.mkdir(parents=True, exist_ok=True)
    spec = folder / "selection.json"
    spec.write_text(json.dumps({
        "data_root": str(data_root),
        "out_root": str(folder / "results"),
        "project_out_root": str(out_root),
        "tools": selected,
        "workers": max(1, min(8, int(workers))),
        "auto_fold": bool(auto_fold),
        "force": bool(force),
        "proteins": _rows(rows),
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    command = [sys.executable, str(SCRIPT), "--spec", str(spec)]
    job = fold_jobs.start_process(
        command, folder, n=len(_rows(rows)), label="analysis",
        summary_name="analysis_summary.json")
    job.update({"tools": selected, "workers": int(workers),
                "auto_fold": bool(auto_fold), "spec": str(spec),
                "out_root": str(folder / "results")})
    Path(job["job_json"]).write_text(
        json.dumps(job, ensure_ascii=False, indent=2), encoding="utf-8")
    (folder / "latest.json").write_text(
        json.dumps(job, ensure_ascii=False, indent=2), encoding="utf-8")
    return job


def latest(out_root: str | Path) -> dict[str, Any]:
    return fold_jobs.latest_job(Path(out_root) / "analysis_queue")


def progress(job: dict[str, Any]) -> dict[str, Any]:
    return fold_jobs.progress(job)


def results(job: dict[str, Any]) -> list[dict[str, Any]]:
    data = fold_jobs.load_summary(job)
    return [item for item in data.get("results") or []
            if isinstance(item, dict)]


def cancel(job: dict[str, Any]) -> dict[str, Any]:
    return fold_jobs.cancel(job)


__all__ = ["PROJECT_ROOT", "SCRIPT", "TOOLS", "cancel", "latest", "progress",
           "results", "start_analysis"]
