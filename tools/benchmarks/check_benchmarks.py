#!/usr/bin/env python3
"""Valida el registro de benchmarks por módulo.

Comprueba:
- cada `modules/*/module.py` tiene una fila en `benchmarks/registry.tsv`;
- el estado es uno de los permitidos;
- la fuente existe;
- la ficha del módulo contiene una sección `## Benchmark`.

Uso:
    python tools/benchmarks/check_benchmarks.py
    python tools/benchmarks/check_benchmarks.py --strict
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = ROOT / "benchmarks" / "registry.tsv"
COLUMNS = ["module", "status", "dataset", "metric", "value", "source"]
STATUSES = {"validated", "partial", "no_gold", "descriptive", "not_applicable"}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--strict", action="store_true")
    args = ap.parse_args()
    if not REGISTRY.exists():
        print(f"FALTA {REGISTRY}")
        return 1 if args.strict else 0
    with REGISTRY.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = list(reader)
        missing = set(COLUMNS) - set(reader.fieldnames or [])
    problems: list[str] = []
    if missing:
        problems.append(f"faltan columnas: {sorted(missing)}")
    modules = sorted(p.parent.name for p in (ROOT / "modules").glob("*/module.py"))
    by_module = {r.get("module", ""): r for r in rows}
    for mod in modules:
        row = by_module.get(mod)
        if not row:
            problems.append(f"{mod}: sin fila en benchmarks/registry.tsv")
            continue
        status = (row.get("status") or "").strip()
        if status not in STATUSES:
            problems.append(f"{mod}: estado inválido {status!r}")
        src = (row.get("source") or "").strip()
        if not src or not (ROOT / src).exists():
            problems.append(f"{mod}: fuente inexistente {src!r}")
        readme = ROOT / "modules" / mod / "README.md"
        if not readme.exists() or "## Benchmark" not in readme.read_text(
                encoding="utf-8", errors="replace"):
            problems.append(f"{mod}: README sin sección ## Benchmark")
    extra = set(by_module) - set(modules)
    for mod in sorted(extra):
        problems.append(f"{mod}: fila sin módulo")
    for p in problems:
        print("ERROR", p)
    from collections import Counter
    counts = Counter((r.get("status") or "?").strip() for r in rows)
    print(f"{len(modules)} módulos; {len(rows)} filas; estados: {dict(sorted(counts.items()))}; "
          f"{len(problems)} problemas.")
    return 1 if (args.strict and problems) else 0


if __name__ == "__main__":
    sys.exit(main())
