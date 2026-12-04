"""Contrato del módulo de supercoiling/torsión."""
from __future__ import annotations

import csv
from pathlib import Path

from modules import get
from modules.base import RunContext

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def test_module_registered_and_scope():
    mod = get("dna_supercoiling")
    assert mod is not None
    assert mod.name == "Supercoiling y torsión del ADN"
    assert mod.scope == "species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert (ROOT / mod.docs).exists()
    assert "no estima" in mod.summary.lower()


def test_status_and_selftest():
    mod = get("dna_supercoiling")
    status = mod.status(DATA)
    assert status.available
    assert status.detail["genomes_with_operons"] > 0
    assert "supercoiling" in mod.selftest().lower()


def test_run_small_without_measurements(tmp_path: Path):
    mod = get("dna_supercoiling")
    ctx = RunContext(
        data_root=DATA, out_root=tmp_path,
        config=mod.config({"max_regions": 5, "window": 200}),
    )
    result = mod.run(ctx, "ecoli_k12")
    assert result.ok, result.error
    for key in ("context", "candidates", "intergenic", "gene_candidates", "summary"):
        assert result.outputs[key].exists(), key
    with result.outputs["context"].open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert rows
    assert all(int(row["valid_bp"]) > 0 for row in rows)
    assert all(row["delta_lk_status"] == "not_checked" for row in rows)
    assert all(row["delta_lk"] == "" for row in rows)
    assert all(row["claim_level"] == "not_checked" for row in rows)
    assert any(row["topoisomerase_genes"] for row in rows)
    with result.outputs["intergenic"].open(encoding="utf-8") as fh:
        intergenic = list(csv.DictReader(fh, delimiter="	"))
    assert intergenic
    assert all(row["claim_level"] != "measured_delta_lk"
               for row in intergenic)
    assert all(row["delta_lk_status"] == "not_checked" for row in intergenic)
    assert any(row["orientation"] in {"divergent", "convergent"}
               for row in intergenic)


def test_runtime_does_not_use_curated_sources():
    text = "\n".join(
        (ROOT / "modules" / "dna_supercoiling" / name).read_text(
            encoding="utf-8")
        for name in ("module.py",)
    ).lower()
    assert "prodoric" not in text
    assert "regulondb" not in text
    assert "requests" not in text
