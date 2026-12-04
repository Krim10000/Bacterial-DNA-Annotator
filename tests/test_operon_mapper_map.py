"""Mapeo por coordenadas de Operon-mapper."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "opm_map", ROOT / "scripts/validation/119_operon_mapper_map.py")
M = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(M)


def test_overlap():
    assert M.overlap(10, 20, 10, 20) == 1.0
    assert M.overlap(10, 20, 20, 30) == 0.0
