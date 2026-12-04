"""Cola de plegado en segundo plano y consola persistente.

La GUI no se queda bloqueada: ``start_batch`` lanza ``scripts/fold_batch.py``
con ``subprocess.Popen``, escribe el log a disco y guarda un ``job.json``. La
página puede leer el log, el progreso y el estado aunque se recargue o el
navegador se cierre; el proceso sigue vivo.

No usa Streamlit, para poder probarse sin la GUI.
"""
from __future__ import annotations

import json
import os
import re
import signal
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]
BATCH_SCRIPT = PROJECT_ROOT / "scripts" / "fold_batch.py"
DEFAULT_DIR = PROJECT_ROOT / "out_fl" / "folding_queue"
LOCK_PATH = PROJECT_ROOT / "out_fl" / ".heavy_job.lock"


def _lock_read() -> dict[str, Any]:
    try:
        data = json.loads(LOCK_PATH.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _lock_clear() -> None:
    try:
        LOCK_PATH.unlink()
    except OSError:
        pass


def active_job() -> dict[str, Any]:
    """Trabajo pesado vivo (análisis/plegado/convergencia), o ``{}``.

    Es un candado global: la GUI y las colas comparten la misma máquina/CPU.
    Un lock con PID muerto se considera obsoleto y se elimina.
    """
    data = _lock_read()
    pid = int(data.get("pid") or 0)
    if pid <= 0:
        _lock_clear()
        return {}
    if _alive(pid):
        return data
    _lock_clear()
    return {}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _dir(out_root: str | Path | None = None) -> Path:
    return Path(out_root) if out_root is not None else DEFAULT_DIR


def start_process(command: list[str], folder: str | Path, *,
                  n: int = 0, label: str = "job",
                  summary_name: str = "batch_summary.json") -> dict[str, Any]:
    """Lanza un proceso de cola ya construido y devuelve el descriptor."""
    current = active_job()
    if current:
        raise RuntimeError(
            "Ya hay un trabajo pesado en ejecución "
            f"({current.get('label', 'job')}, PID {current.get('pid')}). "
            "Espera a que termine o deténlo antes de lanzar otro.")
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    log = folder / "job.log"
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    job_path = folder / f"job_{stamp}.json"
    with log.open("w", encoding="utf-8") as fh:
        process = subprocess.Popen(
            command, cwd=str(PROJECT_ROOT), stdout=fh, stderr=subprocess.STDOUT,
            start_new_session=True)
    job = {
        "id": stamp, "created_at": _now(), "pid": process.pid,
        "command": command, "log": str(log), "job_json": str(job_path),
        "out_root": str(folder), "n": int(n), "label": label,
        "summary_name": summary_name, "status": "running",
    }
    try:
        LOCK_PATH.parent.mkdir(parents=True, exist_ok=True)
        LOCK_PATH.write_text(json.dumps({
            "id": stamp, "pid": process.pid, "label": label,
            "created_at": job["created_at"], "folder": str(folder),
            "command": command,
        }, ensure_ascii=False, indent=2), encoding="utf-8")
    except OSError:
        pass
    job_path.write_text(json.dumps(job, ensure_ascii=False, indent=2),
                        encoding="utf-8")
    (folder / "latest.json").write_text(
        json.dumps(job, ensure_ascii=False, indent=2), encoding="utf-8")
    return job


def start_batch(rows: list[dict[str, Any]], out_root: str | Path | None = None,
                *, max_len: int = 400, min_len: int = 50) -> dict[str, Any]:
    """Escribe el FASTA y lanza la cola; devuelve el descriptor del trabajo."""
    folder = _dir(out_root)
    folder.mkdir(parents=True, exist_ok=True)
    fasta = folder / "selection.faa"
    fasta.write_text("".join(
        f">{row['protein_id']}\n{row['sequence']}\n" for row in rows),
        encoding="utf-8")
    results = folder / "results"
    results.mkdir(parents=True, exist_ok=True)
    command = [sys.executable, str(BATCH_SCRIPT),
               "--fasta", str(fasta), "--out-root", str(results),
               "--max-len", str(max_len), "--min-len", str(min_len)]
    job = start_process(command, folder, n=len(rows), label="fold",
                        summary_name="batch_summary.json")
    job.update({"fasta": str(fasta), "max_len": max_len,
                "min_len": min_len, "out_root": str(results)})
    (Path(job["job_json"])).write_text(
        json.dumps(job, ensure_ascii=False, indent=2), encoding="utf-8")
    return job


def load_job(path: str | Path) -> dict[str, Any]:
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def load_summary(job: dict[str, Any]) -> dict[str, Any]:
    """Lee ``batch_summary.json`` del trabajo, si existe."""
    try:
        data = json.loads((Path(job.get("out_root", "")) /
                           str(job.get("summary_name") or
                               "batch_summary.json")).read_text(
                                   encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def latest_job(folder: str | Path | None = None) -> dict[str, Any]:
    return load_job(_dir(folder) / "latest.json")


def _alive(pid: int) -> bool:
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except OSError:
        return False
    try:
        cmdline = Path(f"/proc/{pid}/cmdline").read_bytes().decode(
            "utf-8", errors="replace")
        return ("fold_batch.py" in cmdline
                or "analyze_batch.py" in cmdline
                or "convergence_scan.py" in cmdline)
    except OSError:
        return True


def read_log(job: dict[str, Any], *, tail: int = 80) -> list[str]:
    try:
        lines = Path(job.get("log", "")).read_text(
            encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return []
    return lines[-tail:] if tail > 0 else lines


def progress(job: dict[str, Any]) -> dict[str, Any]:
    """Lee progreso y estado del log/summary del trabajo."""
    log_path = Path(job.get("log", ""))
    lines = read_log(job, tail=100000)
    current = total = 0
    matches = [re.search(r"\[(\d+)/(\d+)\]", line) for line in lines]
    for match in matches:
        if match:
            current, total = int(match.group(1)), int(match.group(2))
    summary_path = (Path(job.get("out_root", "")) /
                    str(job.get("summary_name") or "batch_summary.json"))
    done = summary_path.is_file()
    failed = any("❌" in line for line in lines[-5:])
    alive = _alive(int(job.get("pid") or 0))
    final_line = ""
    for line in reversed(lines):
        if line.startswith("terminado:"):
            final_line = line
            break
    if done and final_line:
        status = "done" if not final_line.startswith("terminado: 0/") else "error"
    elif final_line:
        status = "error" if failed else "done"
    elif not alive:
        status = "stopped"
    else:
        status = "running"
    if total <= 0:
        total = int(job.get("n") or 0)
    return {
        "status": status,
        "current": min(current, total) if total else 0,
        "total": total,
        "log": lines,
        "final_line": final_line,
        "summary": str(summary_path) if done else "",
        "alive": alive,
    }


def cancel(job: dict[str, Any]) -> dict[str, Any]:
    """Detiene el grupo de procesos de la cola (Linux)."""
    pid = int(job.get("pid") or 0)
    if pid <= 0:
        return {"ok": False, "error": "sin pid"}
    try:
        os.killpg(os.getpgid(pid), signal.SIGTERM)
    except OSError as exc:
        return {"ok": False, "error": str(exc)}
    lock = _lock_read()
    if int(lock.get("pid") or 0) == pid:
        _lock_clear()
    return {"ok": True}


__all__ = ["BATCH_SCRIPT", "DEFAULT_DIR", "cancel", "latest_job", "load_job",
           "progress", "read_log", "start_batch", "start_process",
           "load_summary", "active_job"]
