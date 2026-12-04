"""Importador gapseq."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "gapseq", ROOT / "scripts/validation/115_import_gapseq.py")
M = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(M)


def test_read_skips_comments(tmp_path: Path):
    p = tmp_path / "x.tbl"
    p.write_text("# comment\na\tb\n1\t2\n", encoding="utf-8")
    assert M.read(p) == [{"a": "1", "b": "2"}]
