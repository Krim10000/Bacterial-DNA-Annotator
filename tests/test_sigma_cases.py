"""Pruebas del anotador de CASES regulatorios."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sigma_cases", ROOT / "scripts" / "sigma" / "91_annotate_cases.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def _write(p: Path, text: str) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")


def test_selftest():
    assert "OK" in MOD.selftest()


def test_classify():
    assert MOD.classify("+", 100, 50, True) == "activator_class_I_candidate"
    assert MOD.classify("+", 60, 50, True) == "activator_class_II_candidate"
    assert MOD.classify("-", 40, 50, True) == "repressor_steric_candidate"
    assert MOD.classify("bend", 100, 50, True) == "architectural_bend"


def test_build_one_case(tmp_path: Path):
    data = tmp_path / "data"
    _write(data / "regulation" / "g" / "regulon.json", json.dumps({"edges": [
        {"tf": "TFX", "target_operon": "op1", "target_label": "t1",
         "target_genes": "b1", "sign": "+", "dist_to_start": 100,
         "confidence": "high", "evidence": "test"}]}))
    _write(data / "regulation" / "g" / "promoters.tsv",
           "operon_id\tdist_10_to_start\nop1\t50\n")
    _write(data / "regulation" / "g" / "genes.tsv",
           "locus_tag\tproduct\tec\nb1\tkinase\t2.7.1.1\n")
    _write(data / "sigma" / "g" / "sigma_promoters.tsv",
           "operon_id\tsigma\tconfidence_label\nop1\tsigma70\tsospecha_media\n")
    res = MOD.build(data, "g")
    assert res["n_cases"] == 1
    assert res["cases"][0]["case_type"] == "activator_class_I_candidate"
    assert res["cases"][0]["condition"] == "not_available"
