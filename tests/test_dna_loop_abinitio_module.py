"""Contrato del módulo de candidatos de loops de ADN."""
from __future__ import annotations

from pathlib import Path

from modules import get
from modules.base import RunContext

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
GENOME = "GCF_007990505.1_ASM799050v1"


def test_module_is_registered_and_self_explanatory():
    mod = get("dna_loop_abinitio")
    assert mod is not None
    assert mod.name == "Candidatos de loops de ADN"
    assert "no son loops demostrados" in mod.summary.lower()
    assert mod.scope == "species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert (ROOT / mod.docs).exists()
    assert "sospechas ab initio" not in (mod.name + mod.summary).lower()


def test_status_and_selftest():
    mod = get("dna_loop_abinitio")
    status = mod.status(DATA)
    assert status.available
    assert status.detail["genomes_with_operons"] > 0
    assert "candidato" in mod.selftest().lower()


def test_small_run_contract(tmp_path: Path):
    mod = get("dna_loop_abinitio")
    config = mod.config({
        "route": "kmer",
        "max_operons": 8,
        "top_motifs": 2,
        "min_pwm_score": 6.0,
        "scan_radius": 300,
        "max_pairs_per_operon": 2,
        "max_total_pairs": 5,
    })
    ctx = RunContext(data_root=DATA, out_root=tmp_path, config=config)
    result = mod.run(ctx, GENOME)
    assert result.ok, result.error
    assert result.module == "dna_loop_abinitio"
    for key in ("motifs", "sites", "pairs", "operon_top", "summary"):
        assert key in result.outputs
        assert result.outputs[key].exists(), key
    assert result.metrics["route"] == "kmer"
    assert result.metrics["loop_demonstrated"] == "no"
