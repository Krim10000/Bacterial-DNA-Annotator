"""Convergencia catalítica global, integrada como módulo y GUI.

Envuelve el escaneo que agrupa plantillas M-CSA de EnzyMM sobre el catálogo
consolidado, calcula identidad de secuencia y deja candidatos. La GUI lo lanza
en segundo plano con consola.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

try:
    from . import fold_jobs
except ImportError:  # app.py con webapp/ en sys.path
    import fold_jobs  # type: ignore

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = PROJECT_ROOT / "scripts" / "structure" / "convergence_scan.py"
DEFAULT_OUT = PROJECT_ROOT / "out_fl" / "convergence"


def start_scan(out_root: str | Path | None = None, *,
               identity: float = 0.35) -> dict[str, Any]:
    folder = Path(out_root or DEFAULT_OUT)
    folder.mkdir(parents=True, exist_ok=True)
    command = [sys.executable, str(SCRIPT), "--out", str(folder),
               "--identity", str(identity)]
    return fold_jobs.start_process(
        command, folder, n=0, label="convergence",
        summary_name="convergence_summary.json")


def latest(out_root: str | Path | None = None) -> dict[str, Any]:
    return fold_jobs.latest_job(Path(out_root or DEFAULT_OUT))


def progress(job: dict[str, Any]) -> dict[str, Any]:
    return fold_jobs.progress(job)


def load_results(out_root: str | Path | None = None) -> dict[str, Any]:
    folder = Path(out_root or DEFAULT_OUT)
    try:
        summary = json.loads((folder / "convergence_summary.json").read_text(
            encoding="utf-8"))
    except (OSError, ValueError):
        summary = {}
    rows = []
    path = folder / "convergence_candidates.tsv"
    if path.is_file():
        import csv
        with path.open(encoding="utf-8", errors="replace", newline="") as fh:
            rows = [dict(row) for row in csv.DictReader(fh, delimiter="\t")]
    return {"summary": summary if isinstance(summary, dict) else {},
            "rows": rows, "path": str(path)}


__all__ = ["DEFAULT_OUT", "PROJECT_ROOT", "SCRIPT", "latest", "load_results",
           "progress", "start_scan"]
