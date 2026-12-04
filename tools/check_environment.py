#!/usr/bin/env python3
"""Comprueba que el intérprete que ejecuta los módulos sea el correcto.

Evita el falso positivo de ``prody``: el módulo comprueba dependencias con el
intérprete actual; si se lanza con ``python3`` del sistema en vez del ``.venv``,
puede declarar una herramienta ausente aunque esté instalada en el proyecto.
"""
from __future__ import annotations

import importlib.util
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    print(f"python:   {sys.executable}")
    print(f"version:  {sys.version.split()[0]}")
    print(f"venv:     {sys.prefix}")
    print(f"proyecto: {ROOT}")
    print(f"p2rank:   {shutil.which('p2rank') or 'NO'}")
    print(f"fpocket:  {shutil.which('fpocket') or 'NO'}")
    for name in ("prody", "numpy", "scipy"):
        print(f"{name:8s} {bool(importlib.util.find_spec(name))}")
    expected = ROOT / ".venv" / "bin" / "python"
    if expected.exists() and Path(sys.executable).resolve() != expected.resolve():
        print(f"AVISO: usa {expected} para la app y los módulos", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
