#!/usr/bin/env python3
"""Comprueba enlaces internos de los documentos Markdown.

- Ignora URLs http(s), mailto y anclas puras.
- Resuelve rutas relativas al directorio del documento.
- Ignora bloques de código cercados.
- No sigue enlaces; solo verifica que el destino exista.

Uso:
    python tools/docs/check_links.py            # todos los .md del proyecto
    python tools/docs/check_links.py modules literatura
    python tools/docs/check_links.py --fail     # código 1 si hay rotos
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LINK_RE = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
SKIP_DIRS = {"dist", ".venv", ".venv_equilibrator", ".git", "__pycache__",
             "node_modules", "build", ".scratch"}


def iter_md(paths: list[Path]):
    for p in paths:
        if p.is_file() and p.suffix == ".md":
            yield p
        elif p.is_dir():
            for f in p.rglob("*.md"):
                if not any(part in SKIP_DIRS for part in f.parts):
                    yield f


def strip_code(text: str) -> str:
    # quita bloques ```...``` y `código inline`
    text = re.sub(r"```.*?```", "", text, flags=re.S)
    text = re.sub(r"`[^`\n]*`", "", text)
    return text


def check(path: Path) -> list[tuple[str, str]]:
    text = strip_code(path.read_text(encoding="utf-8", errors="replace"))
    bad = []
    for raw in LINK_RE.findall(text):
        target = raw.strip().strip("<>").split("#", 1)[0]
        if not target or target.startswith(("http://", "https://", "mailto:",
                                            "tel:", "data:", "#")):
            continue
        target = target.replace("%20", " ")
        dest = (path.parent / target).resolve()
        try:
            dest.relative_to(ROOT)
        except ValueError:
            continue
        if not dest.exists():
            bad.append((path.relative_to(ROOT).as_posix(), raw))
    return bad


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("paths", nargs="*", help="archivos o carpetas")
    ap.add_argument("--fail", action="store_true", help="código 1 si hay rotos")
    args = ap.parse_args()
    bases = [ROOT / p for p in args.paths] if args.paths else [ROOT]
    files = list(iter_md(bases))
    broken = []
    for f in files:
        for doc, link in check(f):
            broken.append((doc, link))
    for doc, link in broken:
        print(f"ROTO {doc}: {link}")
    print(f"\n{len(files)} documentos; {len(broken)} enlaces rotos.")
    return 1 if (args.fail and broken) else 0


if __name__ == "__main__":
    sys.exit(main())
