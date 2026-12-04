"""Cadena de módulos derivados después de anotar un FASTA."""
from __future__ import annotations

from pathlib import Path

import pytest

from webapp import module_pipeline, staging

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "webapp" / "samples" / "demo.fna"


@pytest.mark.skipif(not DEMO.exists(), reason="sin demo")
def test_staging_builds_expected_layout(tmp_path: Path):
    res = {
        "genome": "demo", "gff": "##gff-version 3\n",
        "sequences": {"c1": "ATGAAATAA"},
        "proteins_fasta": ">p1\nMK\n",
        "features": [{"id": "p1", "type": "CDS", "contig": "c1",
                      "start": 1, "end": 9, "strand": "+",
                      "product": "test"}],
        "regulation": {"rows": [], "promoter_rows": []},
        "functional": {"hits": {}},
    }
    staged = staging.build(res, ROOT / "data", tmp_path)
    assert (staged / "annotations_ab_initio/demo/proteins.faa").exists()
    assert (staged / "regulation/demo/genes.tsv").exists()
    assert (staged / "regulation/demo/genes_meta.json").exists()


@pytest.mark.skipif(not DEMO.exists(), reason="sin demo")
def test_chain_runs_protein_cost_after_annotation(tmp_path: Path):
    from webapp.pipeline_adapter import DEFAULT_OPTIONS, run_in_memory
    opts = dict(DEFAULT_OPTIONS)
    opts.update({"functional": False, "membrane": False, "taxonomy": False,
                 "structural_b": False, "structural_b_filters": False,
                 "complexes": False, "ncrna": False, "oric": False})
    res = run_in_memory("demo.fna", DEMO.read_bytes(), tmp_path, ROOT / "data",
                        opts, threads=1)
    report = module_pipeline.run_chain(res, ROOT / "data", tmp_path,
                                       only=("protein_cost",))
    assert report["steps"]
    assert report["steps"][0]["module"] == "protein_cost"
    assert report["steps"][0]["status"] == "done"
