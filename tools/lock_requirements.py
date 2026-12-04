#!/usr/bin/env python3
"""Genera ``requirements-lock.txt`` a partir de un requirements y el entorno.

Resuelve el cierre de dependencias **ya instaladas** en el intérprete actual y
escribe versiones exactas. Es un lock *best effort*: refleja el entorno probado
(Linux + Python del proyecto), no sustituye a un lock con hashes de otra
plataforma.

Uso::

    .venv/bin/python tools/lock_requirements.py --write
    .venv/bin/python tools/lock_requirements.py --check
"""
from __future__ import annotations

import argparse
import re
import sys
from importlib import metadata
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "requirements.txt"
DEFAULT_OUTPUT = ROOT / "requirements-lock.txt"
HEADER = (
    "# requirements-lock.txt — entorno probado (generado, no editar a mano)\n"
    "# Generado por tools/lock_requirements.py desde requirements.txt.\n"
    "# Plataforma de referencia: Linux + Python del proyecto. Reproducible en\n"
    "# esa plataforma; instala con: .venv/bin/python -m pip install -r requirements-lock.txt\n"
)
_NAME_RE = re.compile(r"^\s*([A-Za-z0-9_.\-]+)")


def _normalise(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def _top_level(path: Path) -> list[str]:
    names: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if not line or line.startswith("-"):
            continue
        match = _NAME_RE.match(line)
        if match:
            names.append(match.group(1))
    return names


def _requires(name: str) -> list[str]:
    try:
        dist = metadata.distribution(name)
    except metadata.PackageNotFoundError:
        return []
    out: list[str] = []
    for requirement in dist.requires or []:
        # Solo dependencias base; se omiten extras y markers de plataforma.
        if "extra ==" in requirement or "extra==" in requirement:
            continue
        match = _NAME_RE.match(requirement)
        if match:
            out.append(match.group(1))
    return out


def closure(top_level: list[str]) -> dict[str, str]:
    """``nombre normalizado -> name==version`` del cierre instalado."""
    seen: set[str] = set()
    pending = list(top_level)
    result: dict[str, str] = {}
    while pending:
        raw = pending.pop()
        key = _normalise(raw)
        if key in seen:
            continue
        seen.add(key)
        try:
            version = metadata.version(raw)
        except metadata.PackageNotFoundError:
            continue
        result[key] = f"{raw}=={version}"
        pending.extend(_requires(raw))
    return result


def build(input_path: Path = DEFAULT_INPUT) -> str:
    rows = closure(_top_level(input_path))
    lines = [HEADER]
    lines.extend(rows[key] for key in sorted(rows))
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    ap.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    content = build(args.input)
    if args.write:
        args.output.write_text(content, encoding="utf-8")
        print(f"escrito {args.output} ({len(content.splitlines())} líneas)")
    if args.check:
        expected = content
        actual = args.output.read_text(encoding="utf-8") if args.output.is_file() else ""
        if actual != expected:
            print("ERROR: requirements-lock.txt desactualizado; "
                  "regenera con --write", file=sys.stderr)
            return 1
        print("requirements-lock.txt al día")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
