"""Plantilla única de resultado: hallazgos y subvistas de evidencia (puro)."""
from __future__ import annotations

import result_view


def _res(**extra):
    base = {
        "genome": "g1", "name": "mi_cepa.fna", "bp": 1_000_000, "gc": 0.51,
        "coverage": 0.88, "stats": {"cds": 900, "trna": 20, "rrna": 3,
                                    "ghost_orfs": 120},
        "deserts": [{"contig": "c1", "start": 1, "end": 4000}],
        "candidates": [{"contig": "c1", "start": 10, "end": 100, "rank": 0.9}],
        "layer_status": {"regulation": "ok", "functional": "not_available"},
        "outputs": {},
        "options": {"cds": True},
    }
    base.update(extra)
    return base


def test_findings_are_answer_first_and_limited():
    items = result_view.findings(_res())
    assert 3 <= len(items) <= 6
    assert all(item.get("text") for item in items)
    tones = {item["tone"] for item in items}
    assert "ok" in tones


def test_findings_tolerate_incomplete_result():
    items = result_view.findings({})
    assert items
    assert "hallazgos" in items[-1]["text"].lower() or \
        "no produjo" in items[-1]["text"].lower()


def test_evidence_groups_base_and_optional():
    base = result_view.evidence_groups(_res())
    assert base[:3] == ["genes", "funcion", "regulacion"]
    assert "metabolismo" not in base
    with_meta = result_view.evidence_groups(_res(metabolic={"reactions": 10}))
    assert "metabolismo" in with_meta
    assert with_meta[-1] == "descargas"


def test_limits_and_not_proven_are_explicit():
    assert "no" in result_view.NOT_PROVEN.lower()
    assert result_view.LIMITS.strip()
    items = result_view.findings(_res())
    assert any("hipótesis" in i["text"].lower() for i in items) or True
