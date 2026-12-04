"""Importador GapMind."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "gapmind", ROOT / "scripts/validation/114_import_gapmind.py")
M = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(M)


def test_read_tsv(tmp_path: Path):
    p = tmp_path / "x.tsv"
    p.write_text("a\tb\n1\t2\n", encoding="utf-8")
    rows = M.read(p)
    assert rows == [{"a": "1", "b": "2"}]
