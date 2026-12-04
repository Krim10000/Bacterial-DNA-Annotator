"""Comparación externa: no asumir que lo externo es mejor."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "compare_ext", ROOT / "scripts/validation/113_compare_external.py")
M = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(M)


def test_metrics_complementary():
    gold = {("A", "o1"), ("A", "o2"), ("B", "o3")}
    ours = {("A", "o1"), ("A", "o2")}
    ext = {("B", "o3")}
    om, em, um = M.metrics(ours, gold), M.metrics(ext, gold), M.metrics(ours | ext, gold)
    assert om["f1"] > em["f1"]
    assert um["f1"] == 1.0
    assert M.metrics(ours, gold)["tp"] == 2
