#!/usr/bin/env python3
"""Verifica la coherencia de fichas, créditos y literatura.

Comprueba:
- cada `modules/*/module.py` tiene `README.md` con fecha, sección de
  herramientas y enlace a `CREDITOS.md`;
- `CREDITOS.md` menciona cada módulo;
- las fichas de componentes no-GUI existen;
- `literatura/README.md` enlaza los documentos de literatura presentes.

Uso:
    python tools/docs/check_credits.py
    python tools/docs/check_credits.py --strict   # código 1 si falta algo
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
COMPONENTS = {
    "oric": ROOT / "scripts/oric/README.md",
    "rrna": ROOT / "scripts/rrna/README.md",
    "complejos": ROOT / "scripts/complexes/README.md",
    "alosteria": ROOT / "scripts/allostery/README.md",
    "referencia": ROOT / "scripts/reference/README.md",
    "evidencia": ROOT / "scripts/evidence/README.md",
    "regulacion": ROOT / "scripts/regulation/README.md",
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--strict", action="store_true")
    args = ap.parse_args()
    problems: list[str] = []

    modules = sorted(p.parent for p in (ROOT / "modules").glob("*/module.py"))
    credits = (ROOT / "CREDITOS.md").read_text(encoding="utf-8", errors="replace")
    for mod in modules:
        mid = mod.name
        readme = mod / "README.md"
        if not readme.exists():
            problems.append(f"módulo {mid}: falta {readme.relative_to(ROOT)}")
            continue
        text = readme.read_text(encoding="utf-8", errors="replace")
        if not re.search(r"Última\s+modificación", text, re.I):
            problems.append(f"módulo {mid}: README sin fecha")
        if "Herramientas y bases de datos" not in text:
            problems.append(f"módulo {mid}: README sin sección de créditos")
        if "CREDITOS.md" not in text:
            problems.append(f"módulo {mid}: README sin enlace a CREDITOS.md")
        if f"`{mid}`" not in credits and f"| `{mid}` |" not in credits:
            problems.append(f"CREDITOS.md: no menciona el módulo {mid}")

    for cid, path in COMPONENTS.items():
        if not path.exists():
            problems.append(f"componente {cid}: falta {path.relative_to(ROOT)}")
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        if not re.search(r"Última\s+modificación", text, re.I):
            problems.append(f"componente {cid}: ficha sin fecha")
        if "Herramientas y bases de datos" not in text and "Créditos" not in text:
            problems.append(f"componente {cid}: ficha sin créditos")

    lit = ROOT / "literatura"
    index = lit / "README.md"
    if not index.exists():
        problems.append("literatura: falta README.md")
    else:
        idx = index.read_text(encoding="utf-8", errors="replace")
        for doc in lit.glob("literatura_*.md"):
            if doc.name not in idx:
                problems.append(f"literatura/README.md: no enlaza {doc.name}")

    for p in problems:
        print("FALTA", p)
    print(f"\n{len(modules)} módulos, {len(COMPONENTS)} componentes, "
          f"{len(list(lit.glob('*.md')))} documentos de literatura; "
          f"{len(problems)} problemas.")
    return 1 if (args.strict and problems) else 0


if __name__ == "__main__":
    sys.exit(main())
