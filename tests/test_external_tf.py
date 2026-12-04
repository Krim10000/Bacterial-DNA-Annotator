"""Capa de evidencia externa precalculada."""
from __future__ import annotations

from pathlib import Path

from modules.tf_candidates.module import _external

ROOT = Path(__file__).resolve().parents[1]


def test_external_reader(tmp_path: Path):
    d = tmp_path / "tf_external"
    d.mkdir()
    (d / "g.tsv").write_text(
        "protein_id\ttf\tscore\tsource\np1\ttrue\t0.91\tDeepTFactor\n",
        encoding="utf-8")
    out = _external(tmp_path, "g")
    assert out["p1"]["tf"] is True
    assert "DeepTFactor" in out["p1"]["sources"]
    assert _external(tmp_path, "missing") == {}


def test_untrusted_source_does_not_rescue(tmp_path: Path):
    d = tmp_path / "tf_external" / "predicTF"
    d.mkdir(parents=True)
    (d / "g.tsv").write_text(
        "protein_id\ttf\tscore\tsource\np1\ttrue\t0.95\tPredicTF\n",
        encoding="utf-8")
    out = _external(tmp_path, "g")
    assert out["p1"]["tf"] is False
    assert out["p1"]["untrusted_tf"] is True
