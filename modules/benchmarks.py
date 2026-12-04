"""Acceso al registro de benchmarks por módulo (`benchmarks/registry.tsv`)."""
from __future__ import annotations

import csv
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "benchmarks" / "registry.tsv"


@lru_cache(maxsize=1)
def load() -> dict[str, dict[str, str]]:
    if not REGISTRY.exists():
        return {}
    with REGISTRY.open(newline="", encoding="utf-8") as fh:
        return {r["module"]: r for r in csv.DictReader(fh, delimiter="\t")}


def for_module(module_id: str) -> dict[str, str] | None:
    return load().get(module_id)
