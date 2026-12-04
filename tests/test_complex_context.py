"""Contexto de complejo en tf_candidates."""
from __future__ import annotations

from pathlib import Path

from modules.tf_candidates.module import _complex_context

ROOT = Path(__file__).resolve().parents[1]


def test_complex_context_k12():
    ctx = _complex_context(ROOT / "data", "ecoli_k12")
    assert ctx
    pid = next(iter(ctx))
    rec = ctx[pid]
    assert rec["complex_id"]
    assert rec["complex_name"]
    assert rec["complex_status"]


def test_complex_context_missing(tmp_path: Path):
    assert _complex_context(tmp_path, "nope") == {}
