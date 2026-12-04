"""Pruebas sintéticas de ``dna_topology`` (sin red, sin datos reales).

Cubren contrato, features de secuencia, estados, ventanas, fallback a genes y
los dos TSV. No usan ``data/`` del proyecto ni secuencias descargadas.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.dna_topology.module import (
    CANDIDATE_FIELDS,
    CHECKED_MECHANISMS,
    FEATURE_FIELDS,
    MECHANISM_CASE,
    MODULE_ID,
    STATUSES,
    UNCHECKED_MECHANISMS,
    extract_regions,
    sequence_features,
    status_fn,
    topology_candidates,
)

ROOT = Path(__file__).resolve().parents[1]
HEADER_OPERONS = ("operon_id\tlabel\tcontig\tstart\tend\tstrand\n")
HEADER_GENES = ("genome\tcontig\tstart\tend\tstrand\tgene_id\tgene_name\n")


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _make_data(tmp_path: Path, *, with_sequence: bool = True) -> Path:
    """Genoma sintético de 2000 pb con cinco regiones distintas."""
    data = tmp_path / "data"
    base = data / "regulation" / "demogen"
    base.mkdir(parents=True)

    seq = list("ACGT" * 500)
    # Región +: tres A-tracts separados 10 pb (fase coherente).
    seq[120:124] = "AAAA"
    seq[130:134] = "AAAA"
    seq[140:144] = "AAAA"
    # Región +: G-rich con C escaso (GC skew positivo).
    seq[700:780] = "G" * 80
    seq[780:790] = "C" * 10
    # Región -: A-rich; al reverse-complementar queda T-rich.
    seq[1200:1280] = "A" * 80
    # Región -: G-rich; al reverse-complementar el GC skew cambia de signo.
    seq[1600:1680] = "G" * 80
    # Región + sin señales: composición GGGCCC, sin A-tracts y skew ~0.
    seq[1750:1950] = list(("GGGCCC" * 34)[:200])

    (base / "operons.tsv").write_text(
        HEADER_OPERONS
        + "op_arch\tarch\tchr1\t300\t400\t1\n"
        + "op_skew\tskew\tchr1\t900\t1000\t1\n"
        + "op_minus\tminus\tchr1\t1100\t1200\t-1\n"
        + "op_minus_skew\tminus_skew\tchr1\t1500\t1600\t-1\n"
        + "op_plain\tplain\tchr1\t1950\t2000\t1\n",
        encoding="utf-8",
    )
    (base / "genes_meta.json").write_text(json.dumps({
        "genome": "demogen",
        "seq_source": {"kind": "fasta",
                       "path": "regulation/demogen/demo.fna"},
    }), encoding="utf-8")
    if with_sequence:
        text = "".join(seq)
        (base / "demo.fna").write_text(
            ">chr1\n" + "\n".join(text[i:i + 60]
                                  for i in range(0, len(text), 60)) + "\n",
            encoding="utf-8",
        )
    else:
        (base / "genes_meta.json").write_text(json.dumps({
            "genome": "demogen", "seq_source": {"kind": "none"},
        }), encoding="utf-8")
    return data


def _run(data: Path, out: Path, **cfg):
    mod = get("dna_topology")
    assert mod is not None
    config = mod.config(cfg)
    return mod.run(RunContext(data, out, config), "demogen")


# ---------------------------------------------------------------------------
# Contrato
# ---------------------------------------------------------------------------
def test_module_contract_and_options():
    mod = get("dna_topology")
    assert mod is not None
    assert mod.id == MODULE_ID
    assert mod.input_kind == "genome"
    assert mod.scope == "species"
    assert set(mod.defaults()) == {"window", "min_at", "min_a_tract",
                                   "max_regions"}
    assert mod.defaults()["window"] == 200
    assert "OK" in mod.selftest()
    with pytest.raises(ValueError):
        mod.config({"window": 5})
    with pytest.raises(ValueError):
        mod.config({"min_at": 2.0})


def test_status_fn_requires_regions(tmp_path: Path):
    empty = tmp_path / "data"
    empty.mkdir()
    assert not status_fn(empty).available
    base = empty / "regulation" / "g"
    base.mkdir(parents=True)
    (base / "genes.tsv").write_text(HEADER_GENES, encoding="utf-8")
    status = status_fn(empty)
    assert status.available
    assert status.detail["genomes_with_regions"] == 1


def test_no_probability_fields():
    assert not any("prob" in field.lower() for field in CANDIDATE_FIELDS)
    assert "score" not in CANDIDATE_FIELDS
    assert "metric_value" in CANDIDATE_FIELDS


def test_every_mechanism_belongs_to_a_case():
    mechanisms = set(CHECKED_MECHANISMS) | {
        mechanism for mechanism, _evidence, _limits in UNCHECKED_MECHANISMS
    }
    assert mechanisms <= set(MECHANISM_CASE)
    assert len(set(MECHANISM_CASE.values())) == 5


# ---------------------------------------------------------------------------
# Features puras
# ---------------------------------------------------------------------------
def test_phased_a_tracts_give_curvature_proxy():
    seq = "AAAA" + "CGCGCG" + "AAAA" + "CGCGCG" + "AAAA"
    values = sequence_features(seq, min_at=0.40, min_a_tract=4)
    assert values["a_tract_count"] == 3
    assert values["a_tract_max"] == 4
    assert values["curvature_proxy"] is not None
    assert values["curvature_proxy"] > 0.90
    assert values["a_tract_phase_bp"] is not None
    assert values["at_rich"] is True


def test_gc_skew_sign_and_bendability_proxy():
    g_rich = sequence_features("GGGGGGGGCC", min_a_tract=4)
    c_rich = sequence_features("CCCCCCCCGG", min_a_tract=4)
    assert g_rich["gc_skew"] > 0.0
    assert c_rich["gc_skew"] < 0.0
    assert abs(g_rich["gc_skew"] + c_rich["gc_skew"]) < 1e-9

    flexible = sequence_features("CACACACACACACACACACA", min_a_tract=4)
    assert flexible["bendability_proxy"] is not None
    assert flexible["bendability_proxy"] > 0.35


def test_candidates_use_only_declared_states():
    values = sequence_features("AAAA" + "CGCGCG" + "AAAA" + "CGCGCG" + "AAAA",
                               min_at=0.40, min_a_tract=4)
    rows = topology_candidates("demo", "r1", values, checked=True,
                               min_at=0.40, min_a_tract=4)
    assert {row["status"] for row in rows} <= set(STATUSES)
    assert any(row["mechanism"] == "intrinsic_curvature"
               and row["status"] == "candidate" for row in rows)
    assert any(row["mechanism"] == "supercoiling_delta_lk"
               and row["status"] == "not_checked" for row in rows)
    assert any(row["mechanism"] == "architectural_protein_binding"
               and row["status"] == "not_checked" for row in rows)

    unchecked = topology_candidates("demo", "r1", None, checked=False,
                                    reason="sin_secuencia")
    assert len(unchecked) == 10
    assert all(row["status"] == "not_checked" for row in unchecked)

    plain = sequence_features("GGGCCC" * 40, min_at=0.60, min_a_tract=4)
    plain_rows = topology_candidates("demo", "r2", plain, checked=True)
    assert any(row["mechanism"] == "at_richness"
               and row["status"] == "no_evidence" for row in plain_rows)


# ---------------------------------------------------------------------------
# Ejecución sobre genoma sintético
# ---------------------------------------------------------------------------
def test_run_writes_both_tables_and_separates_cases(tmp_path: Path):
    data = _make_data(tmp_path)
    out = tmp_path / "out"
    result = _run(data, out)
    assert result.ok, result.error
    features_path = out / MODULE_ID / "demogen" / "architectural_features.tsv"
    candidates_path = out / MODULE_ID / "demogen" / "topology_candidates.tsv"
    assert features_path.exists() and candidates_path.exists()
    assert result.outputs["features"] == features_path
    assert result.outputs["candidates"] == candidates_path

    features = _read_tsv(features_path)
    assert len(features) == 5
    assert tuple(features[0]) == FEATURE_FIELDS
    by_id = {row["region_id"]: row for row in features}

    assert by_id["op_arch"]["status"] == "candidate"
    assert float(by_id["op_arch"]["curvature_proxy"]) > 0.5
    assert by_id["op_skew"]["status"] == "candidate"
    assert float(by_id["op_skew"]["gc_skew"]) > 0.10
    assert by_id["op_minus"]["strand"] == "-"
    assert float(by_id["op_minus"]["at_frac"]) > 0.60
    assert by_id["op_minus_skew"]["strand"] == "-"
    assert float(by_id["op_minus_skew"]["gc_skew"]) < -0.10
    assert by_id["op_plain"]["status"] == "no_evidence"

    candidates = _read_tsv(candidates_path)
    assert tuple(candidates[0]) == CANDIDATE_FIELDS
    statuses = {row["status"] for row in candidates}
    assert statuses <= set(STATUSES)
    assert {row["status"] for row in candidates} == set(STATUSES)
    mechanisms = {row["mechanism"] for row in candidates}
    assert {row["case"] for row in candidates} == {
        "dna_architecture", "architectural_proteins", "supercoiling",
        "dna_loops", "roadblock",
    }
    assert {"supercoiling_delta_lk", "topoisomerase_context", "dna_loop",
            "roadblock_occupancy", "architectural_protein_binding"} <= mechanisms
    assert all(row["status"] == "not_checked" for row in candidates
               if row["mechanism"] == "supercoiling_delta_lk")
    assert all(row["status"] == "not_checked" for row in candidates
               if row["mechanism"] == "dna_loop")
    assert result.metrics["regions"] == 5
    assert result.metrics["candidate"] > 0
    assert result.metrics["not_checked"] > 0
    assert result.metrics["sequence_available"] is True


def test_run_without_sequence_marks_not_checked(tmp_path: Path):
    data = _make_data(tmp_path, with_sequence=False)
    result = _run(data, tmp_path / "out")
    assert result.ok, result.error
    assert result.metrics["sequence_available"] is False
    features = _read_tsv(result.outputs["features"])
    assert all(row["status"] == "not_checked" for row in features)
    assert all(row["reason"] for row in features)
    candidates = _read_tsv(result.outputs["candidates"])
    assert all(row["status"] == "not_checked" for row in candidates)
    assert any("Sin secuencia" in warning for warning in result.warnings)


def test_run_without_regions_fails(tmp_path: Path):
    data = tmp_path / "data"
    (data / "regulation").mkdir(parents=True)
    result = _run(data, tmp_path / "out")
    assert not result.ok
    assert "regiones" in result.error


def test_window_without_acgt_bases_is_not_checked(tmp_path: Path):
    data = _make_data(tmp_path)
    base = data / "regulation" / "demogen"
    (base / "demo.fna").write_text(">chr1\n" + "N" * 2000 + "\n",
                                   encoding="utf-8")
    result = _run(data, tmp_path / "out")
    assert result.ok, result.error
    features = _read_tsv(result.outputs["features"])
    assert all(row["status"] == "not_checked" for row in features)
    assert all(row["reason"] == "sin_bases_validas" for row in features)


def test_invalid_genome_name_is_rejected(tmp_path: Path):
    mod = get("dna_topology")
    result = mod.run(RunContext(tmp_path / "data", tmp_path / "out",
                                mod.config({})), "../fuera")
    assert not result.ok
    assert "inválido" in result.error


def test_max_regions_limits_output(tmp_path: Path):
    data = _make_data(tmp_path)
    result = _run(data, tmp_path / "out", max_regions=2)
    assert result.ok, result.error
    assert result.metrics["regions"] == 2
    assert len(_read_tsv(result.outputs["features"])) == 2


def test_genes_fallback_when_no_operons(tmp_path: Path):
    data = _make_data(tmp_path)
    base = data / "regulation" / "demogen"
    (base / "operons.tsv").unlink()
    (base / "genes.tsv").write_text(
        HEADER_GENES
        + "demogen\tchr1\t300\t400\t1\tg1\tgene1\n"
        + "demogen\tchr1\t900\t1000\t1\tg2\tgene2\n",
        encoding="utf-8",
    )
    regions = extract_regions(data, "demogen", max_regions=10)
    assert len(regions) == 2
    assert regions[0]["region_kind"] == "gene"
    assert regions[0]["region_id"] == "g1"
    result = _run(data, tmp_path / "out")
    assert result.ok, result.error
    assert result.metrics["regions"] == 2


# ---------------------------------------------------------------------------
# Documentación exigida
# ---------------------------------------------------------------------------
def test_readme_and_plan_contract():
    readme = (ROOT / "modules/dna_topology/README.md").read_text(encoding="utf-8")
    assert "2026-11-29" in readme
    assert "Herramientas y bases de datos" in readme
    assert "CREDITOS.md" in readme
    assert "## Benchmark" in readme
    assert "no_gold" in readme
    assert "No mide supercoiling" in readme

    plan = (ROOT / "docs/DNA_TOPOLOGY_PLAN.md").read_text(encoding="utf-8")
    assert "2026-11-29" in plan
    for token in ("control_loops", "sigma_general", "tf_candidates",
                  "dna_loop", "no_gold", "partial", "ΔLk", "O1/O2/O3",
                  "Herramientas y bases de datos"):
        assert token in plan, token
