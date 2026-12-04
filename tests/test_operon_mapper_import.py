"""Parser de Operon-mapper."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "opm", ROOT / "scripts/validation/117_import_operon_mapper.py")
M = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
import sys
sys.modules[SPEC.name] = M
SPEC.loader.exec_module(M)


def test_parse_synthetic():
    text = ("Operon\tIdGene\tType\tCOGgene\tPosLeft\tpostRight\tStrand\tFunction\n"
            "1\n\tg1\tCDS\tCOG1\t10\t20\t+\tA\n\tg2\tCDS\tCOG2\t30\t40\t+\tB\n")
    ops = M.parse_operons(text, "x")
    assert len(ops) == 1
    assert ops[0].genes == ["g1", "g2"]
    assert ops[0].row("evidence")["start"] == "10"
