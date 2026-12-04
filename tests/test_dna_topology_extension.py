"""Pruebas sintéticas de la extensión de ``dna_topology``.

Cubren features extendidas, la interfaz de torsión y la de ocupación, y que la
ejecución siga escribiendo las tablas originales sin cambiar su contrato.
Sin red, sin datos reales.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.dna_topology.contracts import INTERFACE_CANDIDATE_FIELDS
from modules.dna_topology.occupancy import build_occupancy_rows
from modules.dna_topology.templates import (
    PWM_TEMPLATE,
    TSV_TEMPLATES,
    write_templates,
)
from modules.dna_topology.shape import (
    EXTENDED_FEATURE_KEYS,
    EXTENDED_FIELDS,
    extended_features,
    repeat_features,
    thresholds_met,
)
from modules.dna_topology.torsion import (
    build_torsion_rows,
    delta_lk_from_lk,
    delta_lk_from_sigma,
    resolve_measurement,
)

HEADER_OPERONS = "operon_id\tlabel\tcontig\tstart\tend\tstrand\n"


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _make_data(tmp_path: Path, *, with_sequence: bool = True) -> Path:
    data = tmp_path / "data"
    base = data / "regulation" / "demogen"
    base.mkdir(parents=True)
    seq = list("ACGT" * 250)  # 1000 pb
    # Ventana de op1: [200, 400). A-tracts + motivo G4.
    motif = "GGGGAAAAGGGGAAAAGGGGAAAAGGGG"
    seq[240:240 + len(motif)] = motif
    seq[280:284] = "AAAA"
    seq[300:304] = "AAAA"
    seq[320:324] = "AAAA"
    # Ventana de op2: [600, 800). Composición sin señales fuertes.
    seq[620:780] = list(("GGGCCC" * 40)[:160])
    (base / "operons.tsv").write_text(
        HEADER_OPERONS
        + "op1\tuno\tchr1\t401\t500\t1\n"
        + "op2\tdos\tchr1\t801\t900\t1\n",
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
    return mod.run(RunContext(data, out, mod.config(cfg)), "demogen")


# ---------------------------------------------------------------------------
# Features extendidas
# ---------------------------------------------------------------------------
def test_extended_features_cover_declared_keys_without_probabilities():
    seq = "AAAA" + "CGCGCG" + "AAAA" + "CGCGCG" + "AAAA" + \
          "GGGGCCCCGGGGCCCCGGGGCCCCGGGG"
    values = extended_features(seq, min_a_tract=4)
    assert set(EXTENDED_FEATURE_KEYS) <= set(values)
    assert not any("prob" in key.lower() for key in values)
    assert values["a_tract_count_ext"] == 3
    assert values["a_tract_phase_coherence"] is not None
    assert values["a_tract_phase_coherence"] > 0.90
    assert values["g4_motif_count"] >= 1
    assert values["g4_proxy_per_kb"] is not None
    assert values["valid_bp"] == len(seq)


def test_repeat_features_detect_inverted_repeat_proxy():
    # AAAACG y su reverse-complement CGTTTT en la misma ventana.
    values = repeat_features("AAAACGAAAACGTTTT", k=6)
    assert values["inverted_repeat_pairs"] >= 1
    assert values["inverted_repeat_density"] is not None
    assert values["repeat_density_proxy"] is not None


def test_extended_thresholds_map_to_states():
    values = {
        "a_tract_phase_coherence": 0.9,
        "g4_motif_count": 0,
        "inverted_repeat_pairs": 0,
    }
    assert thresholds_met(values) == ("a_tract_phase_coherence",)
    assert thresholds_met({"g4_motif_count": 2}) == ("g4_motif_count",)
    assert thresholds_met({}) == ()


# ---------------------------------------------------------------------------
# Interfaz de torsión
# ---------------------------------------------------------------------------
def test_delta_lk_arithmetic_from_measured_lk_and_sigma():
    from_lk = delta_lk_from_lk(420.0, 4000)
    assert abs(from_lk["lk0"] - 4000 / 10.5) < 1e-9
    assert abs(from_lk["delta_lk"] - (420.0 - 4000 / 10.5)) < 1e-9
    assert abs(from_lk["superhelical_density"] - 0.1025) < 1e-3

    from_sigma = delta_lk_from_sigma(0.05, 2100)
    assert abs(from_sigma["lk0"] - 200.0) < 1e-9
    assert abs(from_sigma["delta_lk"] - 10.0) < 1e-9


def test_resolve_measurement_requires_method_and_supported_kind():
    base = {"measure": "linking_number", "value": "420", "bp": "4000",
            "method": "gel", "source": "synthetic"}
    resolved = resolve_measurement(base)
    assert resolved["ok"] is True
    assert resolved["metric_kind"] == "delta_lk_from_measured_lk"

    assert resolve_measurement({**base, "method": ""})["ok"] is False
    assert resolve_measurement({**base, "measure": "writhe"})["ok"] is False
    assert resolve_measurement(
        {**base, "measure": "linking_number", "bp": ""})["ok"] is False


def test_torsion_rows_without_table_are_not_checked():
    rows = build_torsion_rows(
        "g", ["r1"], [], [], measurement_table_present=False,
        topo_table_present=False,
    )
    assert len(rows) == 2
    assert {row["mechanism"] for row in rows} == {
        "supercoiling_delta_lk", "topoisomerase_context"}
    assert all(row["status"] == "not_checked" for row in rows)


def test_torsion_rows_with_measurement_and_gene_presence():
    measurements = [{
        "region_id": "r1", "measure": "delta_lk", "value": "-6",
        "unit": "dimensionless", "method": "gel", "source": "synthetic",
        "citation": "none",
    }]
    topo = [{"region_id": "r1", "gene": "gyrA",
             "evidence_kind": "gene_presence"}]
    rows = build_torsion_rows(
        "g", ["r1"], measurements, topo, measurement_table_present=True,
        topo_table_present=True,
    )
    by_mech = {row["mechanism"]: row for row in rows}
    assert by_mech["supercoiling_delta_lk"]["status"] == "candidate"
    assert by_mech["supercoiling_delta_lk"]["metric_value"] == -6.0
    assert by_mech["topoisomerase_context"]["status"] == "not_checked"
    assert "presencia" in by_mech["topoisomerase_context"]["evidence"].lower()

    topo_active = [{"region_id": "r1", "gene": "gyrA",
                    "evidence_kind": "activity"}]
    active = build_torsion_rows(
        "g", ["r1"], measurements, topo_active, measurement_table_present=True,
        topo_table_present=True,
    )
    assert any(row["mechanism"] == "topoisomerase_context"
               and row["status"] == "candidate" for row in active)


# ---------------------------------------------------------------------------
# Interfaz de ocupación
# ---------------------------------------------------------------------------
def test_occupancy_absent_is_not_checked_and_binding_is_not_roadblock():
    absent = build_occupancy_rows("g", ["r1"], [], table_present=False)
    assert len(absent) == 1
    assert absent[0]["status"] == "not_checked"

    chip = [{"region_id": "r1", "factor": "RNAP", "factor_class": "rnap",
             "evidence_kind": "chip", "value": "1", "method": "chip"}]
    binding = build_occupancy_rows("g", ["r1"], chip, table_present=True)
    assert binding[0]["status"] == "no_evidence"
    assert "roadblock" in binding[0]["evidence"].lower()

    functional = [{"region_id": "r1", "factor": "RNAP",
                   "factor_class": "rnap",
                   "evidence_kind": "rnap_occlusion", "value": "1",
                   "method": "competition"}]
    roadblock = build_occupancy_rows(
        "g", ["r1"], functional, table_present=True)
    assert roadblock[0]["status"] == "candidate"


# ---------------------------------------------------------------------------
# Ejecución del módulo
# ---------------------------------------------------------------------------
def test_run_keeps_original_tables_and_adds_new_ones(tmp_path: Path):
    data = _make_data(tmp_path)
    result = _run(data, tmp_path / "out")
    assert result.ok, result.error
    outdir = tmp_path / "out" / "dna_topology" / "demogen"
    for name in (
        "architectural_features.tsv",
        "topology_candidates.tsv",
        "architecture_components.tsv",
        "torsion_context.tsv",
        "occupancy_context.tsv",
        "component_candidates.tsv",
        "component_contracts.tsv",
    ):
        assert (outdir / name).exists(), name

    features = _read_tsv(outdir / "architectural_features.tsv")
    candidates = _read_tsv(outdir / "topology_candidates.tsv")
    extended = _read_tsv(outdir / "architecture_components.tsv")
    contracts = _read_tsv(outdir / "component_contracts.tsv")
    assert len(features) == 2
    assert len(candidates) == 20  # 10 mecanismos por región, sin cambios
    assert len(extended) == 2
    assert tuple(extended[0]) == EXTENDED_FIELDS
    assert len(contracts) == 5
    assert {row["component_id"] for row in contracts} == {
        "dna_architecture", "architectural_proteins",
        "supercoiling_torsion", "dna_loops", "roadblock_occupancy",
    }
    # El contrato original sigue: las filas no evaluadas no se convierten.
    assert all(row["status"] == "not_checked" for row in candidates
               if row["mechanism"] in {
                   "supercoiling_delta_lk", "dna_loop", "roadblock_occupancy"})
    # Las interfaces nuevas no inventan mediciones.
    torsion = _read_tsv(outdir / "torsion_context.tsv")
    occupancy = _read_tsv(outdir / "occupancy_context.tsv")
    interface_rows = _read_tsv(outdir / "component_candidates.tsv")
    assert tuple(torsion[0]) == INTERFACE_CANDIDATE_FIELDS
    assert tuple(occupancy[0]) == INTERFACE_CANDIDATE_FIELDS
    assert tuple(interface_rows[0]) == INTERFACE_CANDIDATE_FIELDS
    assert all(row["status"] == "not_checked" for row in torsion)
    assert all(row["status"] == "not_checked" for row in occupancy)
    assert result.metrics["extended_features"] == 2
    assert result.metrics["component_contracts"] == 5
    assert result.metrics["torsion_table_present"] is False


def test_run_with_optional_tables_marks_measured_and_unmeasured(tmp_path: Path):
    data = _make_data(tmp_path)
    base = data / "regulation" / "demogen"
    (base / "torsion_measurements.tsv").write_text(
        "region_id\tmeasure\tvalue\tunit\tbp\tmethod\tsource\tcitation\n"
        "op1\tdelta_lk\t-6\tdimensionless\t400\tgel\tsynthetic\tnone\n",
        encoding="utf-8",
    )
    (base / "occupancy.tsv").write_text(
        "region_id\tfactor\tfactor_class\tevidence_kind\tvalue\tmethod\t"
        "source\tcitation\n"
        "op1\tRNAP\trnap\tchip\t1\tchip\tsynthetic\tnone\n"
        "op2\tRNAP\trnap\trnap_occlusion\t1\tcompetition\tsynthetic\tnone\n",
        encoding="utf-8",
    )
    result = _run(data, tmp_path / "out")
    assert result.ok, result.error
    assert result.metrics["torsion_table_present"] is True
    assert result.metrics["occupancy_table_present"] is True
    torsion = _read_tsv(result.outputs["torsion"])
    occupancy = _read_tsv(result.outputs["occupancy"])
    by_region = {(row["region_id"], row["mechanism"]): row
                 for row in torsion}
    assert by_region[("op1", "supercoiling_delta_lk")]["status"] == \
        "candidate"
    assert by_region[("op2", "supercoiling_delta_lk")]["status"] == \
        "not_checked"
    occ_by_region = {row["region_id"]: row for row in occupancy}
    assert occ_by_region["op1"]["status"] == "no_evidence"
    assert occ_by_region["op2"]["status"] == "candidate"
    assert result.metrics["occupancy_candidate"] == 1
    assert result.metrics["torsion_candidate"] == 1


def test_run_without_sequence_marks_extended_not_checked(tmp_path: Path):
    data = _make_data(tmp_path, with_sequence=False)
    result = _run(data, tmp_path / "out")
    assert result.ok, result.error
    extended = _read_tsv(result.outputs["extended_features"])
    assert len(extended) == 2
    assert all(row["status"] == "not_checked" for row in extended)
    assert all(row["reason"] for row in extended)
    assert result.metrics["extended_not_checked"] == 2


# ---------------------------------------------------------------------------
# Plantillas de interfaz
# ---------------------------------------------------------------------------
def test_write_templates_creates_all_interface_files(tmp_path: Path):
    import pytest

    dest = tmp_path / "data"
    rows = write_templates(dest, "demo")
    assert len(rows) == len(TSV_TEMPLATES) + 1
    assert all(row["created"] for row in rows)
    for row in rows:
        assert Path(row["path"]).exists()
    for template, header in TSV_TEMPLATES.items():
        path = dest / template.format(genome="demo")
        text = path.read_text(encoding="utf-8").strip().splitlines()
        assert text[0] == "\t".join(header)
        assert len(text) == 1  # solo cabecera, sin valores inventados
    pwms = json.loads(
        (dest / "regulation/demo/dna_pwms.json").read_text(encoding="utf-8"))
    assert pwms["pwms"] == PWM_TEMPLATE["pwms"]
    with pytest.raises(ValueError):
        write_templates(dest, "../fuera")


def test_write_templates_does_not_overwrite_by_default(tmp_path: Path):
    dest = tmp_path / "data"
    first = write_templates(dest, "demo")
    path = Path(first[0]["path"])
    path.write_text("region_id\tmeasure\tvalue\nr1\tdelta_lk\t-6\n",
                    encoding="utf-8")
    second = write_templates(dest, "demo")
    assert all(not row["created"] for row in second)
    assert "delta_lk" in path.read_text(encoding="utf-8")

    third = write_templates(dest, "demo", overwrite=True)
    assert all(row["created"] for row in third)
    assert "delta_lk" not in path.read_text(encoding="utf-8")
