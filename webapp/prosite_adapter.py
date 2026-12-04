"""PROSITE local ligero: patrones/motivos con ``ps_scan.pl``.

No requiere Java ni InterProScan. Instala ``ps_scan`` (~0,7 MB) + ``prosite.dat``
(~25 MB) en ``.scratch/prosite``. Es opcional: si falta, la app lo indica.
"""
from __future__ import annotations

import os
import re
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]
HOME = Path(os.environ.get("PROSITE_HOME", PROJECT_ROOT / ".scratch" / "prosite"))
SCRIPT = HOME / "ps_scan" / "ps_scan.pl"
DATA = HOME / "data" / "prosite.dat"


def available() -> tuple[bool, str]:
    if not SCRIPT.is_file():
        return False, f"falta {SCRIPT}"
    if not DATA.is_file():
        return False, f"falta {DATA}"
    return True, ""


@lru_cache(maxsize=1)
def _descriptions() -> dict[str, dict[str, str]]:
    """AC → {name, description}; parsea prosite.dat sin dependencias."""
    out: dict[str, dict[str, str]] = {}
    if not DATA.is_file():
        return out
    name = ""
    accession = ""
    description: list[str] = []
    in_entry = False
    try:
        lines = DATA.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return out
    for line in lines + ["//"]:
        if line.startswith("ID   "):
            name = line[5:].strip().split(";")[0].strip()
            in_entry = True
        elif line.startswith("AC   "):
            accession = line[5:].strip().rstrip(";").split(";")[0].strip()
        elif line.startswith("DE   "):
            description.append(line[5:].strip())
        elif line.startswith("//"):
            if in_entry and accession:
                out[accession] = {
                    "name": name,
                    "description": " ".join(description).strip(),
                }
            name = ""
            accession = ""
            description = []
            in_entry = False
    return out


def scan(sequence: str, *, timeout: int = 60) -> dict[str, Any]:
    """Escanea una secuencia con los patrones PROSITE; devuelve hits."""
    ok, why = available()
    if not ok:
        return {"ok": False, "hits": [], "error": why,
                "install": "bash scripts/install_prosite.sh"}
    seq = re.sub(r"[^A-Za-z]", "", str(sequence or "")).upper()
    if not seq:
        return {"ok": False, "hits": [], "error": "secuencia vacía"}
    with tempfile.TemporaryDirectory(prefix="prosite_") as td:
        fasta = Path(td) / "query.fa"
        fasta.write_text(f">query\n{seq}\n", encoding="utf-8")
        try:
            proc = subprocess.run(
                ["perl", str(SCRIPT), "-r", "-d", str(DATA), "-o", "pff",
                 str(fasta)],
                capture_output=True, text=True, timeout=timeout)
        except (OSError, subprocess.TimeoutExpired) as exc:
            return {"ok": False, "hits": [],
                    "error": f"{type(exc).__name__}: {exc}"}
    if proc.returncode != 0:
        return {"ok": False, "hits": [],
                "error": (proc.stderr or proc.stdout or "ps_scan falló")[-800:]}
    descriptions = _descriptions()
    hits: list[dict[str, Any]] = []
    for line in (proc.stdout or "").splitlines():
        fields = line.split("\t")
        if len(fields) < 4:
            continue
        accession = fields[3].strip()
        info = descriptions.get(accession, {})
        hits.append({
            "accession": accession,
            "name": info.get("name", ""),
            "description": info.get("description", ""),
            "start": fields[1],
            "end": fields[2],
        })
    return {"ok": True, "hits": hits,
            "source": "PROSITE (patrones)",
            "limitation": ("motivo/patrón de secuencia; no confirma función, "
                           "mecanismo ni estructura")}


__all__ = ["DATA", "HOME", "SCRIPT", "available", "scan"]
