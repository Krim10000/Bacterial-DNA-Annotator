"""Pipeline ab initio por especie: datos locales, sin fuentes curadas."""
from __future__ import annotations

import csv
from pathlib import Path

from modules.dna_loop_abinitio.io import load_genome_data, resolve_genome
from modules.dna_loop_abinitio.pipeline import (
    AbInitioParams,
    run_species,
    write_outputs,
)
from modules.dna_loop_abinitio.treemm import parse_oparams

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
GENOME = "GCF_007990505.1_ASM799050v1"


def test_resolve_and_load_local_genome():
    source = resolve_genome(DATA, GENOME)
    assert source.exists()
    data = load_genome_data(DATA, GENOME)
    assert data.seqs
    assert data.operons
    assert data.tf_candidates
    assert all(set(seq) <= set("ACGTN") for seq in data.seqs.values())


def test_pipeline_small_run_and_outputs(tmp_path: Path):
    params = AbInitioParams(
        max_operons=12, top_motifs=2, scan_radius=300,
        min_pwm_score=6.0, max_total_pairs=10,
    )
    result = run_species(DATA, GENOME, params)
    assert result["summary"]["n_operons_scanned"] == 12
    assert result["summary"]["loop_demonstrated"] == "no"
    assert result["summary"]["status"] == "candidate"
    assert result["motifs"]
    assert result["pairs"]
    assert all(row["status"] == "candidate" for row in result["pairs"])
    paths = write_outputs(tmp_path, result)
    for key in ("motifs", "sites", "pairs", "operon_top", "summary"):
        assert paths[key].exists(), key
    with paths["pairs"].open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == result["summary"]["n_pairs"]
    assert all(row["loop_demonstrated"] == "no" for row in rows)
    assert all(row["tier"] in {"A_tf_context", "B_motif_pair"} for row in rows)
    assert result["operon_top"]
    assert all(row["loop_demonstrated"] == "no"
               for row in result["operon_top"])


def test_runtime_does_not_reference_curated_motif_databases():
    text = "\n".join(
        (ROOT / "modules" / "dna_loop_abinitio" / name).read_text(
            encoding="utf-8")
        for name in ("io.py", "pipeline.py", "__main__.py")
    ).lower()
    assert "prodoric" not in text
    assert "regulondb" not in text
    assert "requests" not in text
    assert "urlopen" not in text


def test_parse_treemm_box1_matrix(tmp_path: Path):
    params = tmp_path / "oparams.txt"
    params.write_text(
        " motif 0 pmotif_ontree NA pmotif 0.2 lspacer 10 lvarspacer 3\n"
        "  box1 _lbox1 2 _ref_posbox1 1\n"
        "   0 _pmatbox1 0.7 0.1 0.1 0.1\n"
        "   1 _pmatbox1 0.1 0.1 0.1 0.7\n"
        " motif 1 pmotif_ontree NA pmotif 0.2 lspacer 5 lvarspacer 1\n"
        "  box1 _lbox1 1 _ref_posbox1 1\n"
        "   0 _pmatbox1 0.25 0.25 0.25 0.25\n",
        encoding="utf-8",
    )
    motifs = parse_oparams(params)
    assert len(motifs) == 2
    assert motifs[0]["consensus"] == "AT"
    assert motifs[0]["width"] == 2
    assert motifs[1]["consensus"] == "N"


def test_no_loop_coordinates_hardcoded():
    text = (ROOT / "modules" / "dna_loop_abinitio" / "pipeline.py").read_text(
        encoding="utf-8")
    for coord in ("366323", "365922", "366415"):
        assert coord not in text
