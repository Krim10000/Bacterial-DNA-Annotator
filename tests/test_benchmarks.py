"""Cada módulo declara su benchmark (o su ausencia de gold)."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_benchmark_is_available_to_the_gui() -> None:
    from modules.benchmarks import for_module
    assert for_module("pockets")["status"] in {"no_gold", "partial"}
    assert for_module("sigma")["metric"]


def test_benchmark_registry() -> None:
    res = subprocess.run(
        [sys.executable, str(ROOT / "tools/benchmarks/check_benchmarks.py"),
         "--strict"],
        cwd=ROOT, capture_output=True, text=True, timeout=120,
    )
    assert res.returncode == 0, res.stdout + res.stderr
