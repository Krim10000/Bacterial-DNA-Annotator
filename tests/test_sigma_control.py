"""Pruebas del grafo de control sigma."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_control", ROOT / "scripts" / "sigma" / "90_build_control_graph.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def _write(p: Path, text: str) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")


def test_selftest():
    assert "OK" in MOD.selftest()


def test_build_detects_cycle_and_ffl(tmp_path: Path):
    data = tmp_path / "data"
    _write(data / "regulation" / "g" / "operon_genes.tsv",
           "operon_id\tgene_name\n"
           "op_tf\ttfX\nop_sig\trpoD\nop_target\ttgtA\n")
    _write(data / "sigma" / "g" / "sigma_promoters.tsv",
           "operon_id\tsigma\tconfidence_label\tsigma_status\toperon_label\tevidence\n"
           "op_tf\tsigma32\tsospecha_media\tassigned\tTF\tpromoter\n"
           "op_tf\tsigma70\tsospecha_media\tassigned\tTF\tpromoter\n"
           "op_sig\tsigma70\tsospecha_fuerte\tassigned\tsigma\tpromoter\n"
           "op_target\tsigma32\tsospecha_fuerte\tassigned\ttarget\tpromoter\n")
    _write(data / "regulation" / "g" / "regulon.json", json.dumps({"edges": [
        {"tf": "TFX", "target_operon": "op_target", "sign": "+",
         "confidence": "high", "evidence": "test"},
        {"tf": "TFX", "target_operon": "op_sig", "sign": "-",
         "confidence": "high", "evidence": "test"},
    ]}))
    res = MOD.build(data, "g")
    assert res["n_cycles"] >= 1
    assert any(c["sign_status"] == "known" for c in res["cycles"])
    assert any(m["motif"] == "coherent_ffl" for m in res["motifs"])
