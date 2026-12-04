"""Pruebas de la capa documental (fichas, créditos, enlaces y fechas)."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools" / "docs"


def _run(script: str, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(TOOLS / script), *args],
        cwd=ROOT, capture_output=True, text=True, timeout=120,
    )


def test_creditos_y_fichas() -> None:
    res = _run("check_credits.py", "--strict")
    assert res.returncode == 0, res.stdout + res.stderr


def test_enlaces_de_fichas_y_literatura() -> None:
    res = _run("check_links.py", "modules", "literatura", "CREDITOS.md",
               "--fail")
    assert res.returncode == 0, res.stdout + res.stderr


def test_registro_de_fuentes() -> None:
    res = _run("../provenance/check_sources.py", "--strict")
    assert res.returncode == 0, res.stdout + res.stderr


def test_todos_los_documentos_tienen_fecha() -> None:
    res = _run("stamp_docs.py", "--check")
    assert res.returncode == 0, res.stdout + res.stderr
