"""Mapeo GapMind paso→EC."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "gm", ROOT / "scripts/validation/118_gapmind_gap_map.py")
M = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(M)


def test_parse_steps(tmp_path: Path):
    p = tmp_path / "arg.steps"
    p.write_text("argA\tN-acylglutamate synthase\tEC:2.3.1.1\n", encoding="utf-8")
    d = M.read_step_defs(tmp_path)
    assert d["argA"] == {"2.3.1.1"}
