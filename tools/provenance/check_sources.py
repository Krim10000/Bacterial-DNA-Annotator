#!/usr/bin/env python3
"""Valida el registro de fuentes (`provenance/sources.tsv`).

Comprueba columnas, IDs únicos, tipos permitidos, URL/DOI y módulos.
No inspecciona aún las tablas de evidencia: eso es la fase siguiente.

Uso:
    python tools/provenance/check_sources.py
    python tools/provenance/check_sources.py --strict
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = ROOT / "provenance" / "sources.tsv"
COLUMNS = ["source_id", "name", "source_type", "url", "doi_or_pmid",
           "license", "version", "retrieved_at", "module", "notes"]
TYPES = {"curated_db", "curated_derived", "public_db", "automatic_tool",
         "publication", "inference", "user", "reference_db", "guideline"}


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
    seen: set[str] = set()
    for i, row in enumerate(rows, 2):
        sid = (row.get("source_id") or "").strip()
        if not sid.startswith("SRC:"):
            problems.append(f"línea {i}: source_id sin prefijo SRC:")
        if sid in seen:
            problems.append(f"línea {i}: source_id duplicado {sid}")
        seen.add(sid)
        typ = (row.get("source_type") or "").strip()
        if typ not in TYPES:
            problems.append(f"línea {i}: source_type inválido {typ!r}")
        if not (row.get("url") or "").strip():
            problems.append(f"línea {i}: falta URL")
        if not (row.get("module") or "").strip():
            problems.append(f"línea {i}: falta module")
    for p in problems:
        print("ERROR", p)
    print(f"{len(rows)} fuentes; {len(problems)} problemas.")
    return 1 if (args.strict and problems) else 0


if __name__ == "__main__":
    sys.exit(main())
