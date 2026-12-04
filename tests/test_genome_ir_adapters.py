"""Pruebas del contrato de adaptadores de fuente al GenomeIR.

Cada módulo fuente que alimenta el IR debe exponer
``export_ir_edges(data_root, out_root, genome)`` y devolver el diccionario
documentado en ``modules/genome_ir/adapters.py``. Estas pruebas usan salidas
sintéticas en ``tmp_path``: no necesitan ``data/`` ni ``out/`` reales.
"""
from pathlib import Path

import pytest

from modules.case_template_transfer.module import (
    export_ir_edges as case_export,
)
from modules.control_loops.module import (
    IR_EDGE_TYPE_BY_TYPE,
    export_ir_edges as control_export,
)
from modules.genome_ir import adapters
from modules.genome_ir.module import build
from modules.operon_regulator_candidates.module import (
    export_ir_edges as operon_export,
)
from modules.regulatory_cycles.module import (
    export_ir_edges as cycle_export,
)

EXPORTS = (
    ("control_loops", control_export),
    ("regulatory_cycles", cycle_export),
    ("operon_regulator_candidates", operon_export),
    ("case_template_transfer", case_export),
)
EXPORT_KEYS = ("module", "present", "source", "edges", "warnings")
EDGE_KEYS = ("source", "target", "edge_type", "sign", "artifact",
             "claim_level", "status", "evidence")


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _edge_of(edges: list[dict], source: str, target: str) -> dict:
    return next(edge for edge in edges
                if edge["source"] == source and edge["target"] == target)


@pytest.fixture()
def empty_roots(tmp_path: Path):
    data = tmp_path / "data"
    out = tmp_path / "out"
    data.mkdir()
    out.mkdir()
    return data, out


@pytest.fixture()
def with_outputs(tmp_path: Path):
    data = tmp_path / "data"
    out = tmp_path / "out"
    _write(out / "control_loops" / "g" / "control_edges.tsv",
           "source\ttarget\ttype\tsign\tcondition\tstatus\tconfidence\t"
           "evidence\tsource_ref\tcitation\tmechanism\n"
           "tf:LacI\toperon:op1\ttf_regulon\t-\tc\tdocumented\thigh\te\tsrc\t"
           "cita\tbinding\n"
           "sigma:sigma70\toperon:op1\tsigma_promoter\t+\t\tcandidate\tlow\te\t"
           "src\tcita\tpromoter\n"
           "operon:op1\tgene:g1\toperon_encodes\tunknown\t\tcurated_case\thigh\t"
           "e\tsrc\tcita\tmembership\n")
    _write(out / "control_loops" / "g" / "control_loops.tsv",
           "loop_id\tstatus\tsign\tcondition\tsuspicion\tnodes\tmissing\n"
           "lac\tsigned_loop_candidate\tunknown\tlactosa\tstrong_suspicion\t"
           "tf:LacI→operon:op1\t\n")
    _write(out / "regulatory_cycles" / "g" / "cycles.tsv",
           "genome\tcycle_id\tcycle_type\tnodes\tedges\tsign_product\ttf\t"
           "operon\tenzyme\tmetabolite\tcondition\tn_edges\tn_missing\tmissing\t"
           "claim_level\tstatus\n"
           "g\trc:1\tautoregulation\ttf:X → operon:opX → gene:gX → tf:X\t\t+\tX\t"
           "opX\t\t\t\t3\t0\t\tcandidate\tcandidate\n")
    _write(out / "regulatory_cycles" / "g" / "cycle_edges.tsv",
           "genome\tcycle_id\tcycle_type\tposition\tsource\ttarget\tsource_type\t"
           "target_type\tedge_type\tsign\tstatus\tclaim_level\tconfidence\t"
           "condition\tsource_ref\tevidence\tcitation\tmechanism\n"
           "g\trc:1\tautoregulation\t2\toperon:opX\tgene:gX\toperon\tgene\t"
           "operon_gene\t+\tstructural\tstructural\tlow\t\tsrc\te\tc\tmembership\n"
           "g\trc:1\tautoregulation\t1\ttf:X\toperon:opX\ttf\toperon\ttf_operon\t+\t"
           "candidate\tcandidate\tlow\t\tsrc\te\tc\tbinding\n")
    _write(out / "operon_regulator_candidates" / "g" /
           "theoretical_regulators.tsv",
           "genome\toperon_id\tcandidate_tf\tstatus\tevidence_type\tclaim_level\t"
           "dbd\tmissing\n"
           "g\top1\tmetJ\tcandidate\tknown_ligand_match\ttheoretical_candidate\t"
           "MetJ\t\n")
    _write(out / "case_template_transfer" / "g" / "case_instances.tsv",
           "target_genome\tcase_id\ttarget_tf\ttarget_operon\tstatus\t"
           "claim_level\tmissing\tevidence\tcomponent_coverage\n"
           "g\tEC_lac\tLacI\top1\ttemplate_partial\ttemplate_transfer\tligand\t"
           "case=EC_lac;tf=name\t0.75\n"
           "g\tEC_fur\t\top2\ttemplate_partial\ttemplate_transfer\ttf\tcase=x\t0.5\n"
           "g\tEC_fur_nuevo\tFur\top3\ttemplate_complete\ttemplate_transfer\t\t"
           "case=EC_fur\ttemplate_complete\t1.00\n")
    return data, out


def test_las_cuatro_fuentes_exponen_el_contrato(empty_roots):
    data, out = empty_roots
    for module_id, export in EXPORTS:
        payload = export(data, out, "g")
        assert isinstance(payload, dict), module_id
        for key in EXPORT_KEYS:
            assert key in payload, f"{module_id}: falta {key}"
        assert payload["module"] == module_id
        assert payload["present"] is False
        assert payload["edges"] == []
        assert isinstance(payload["warnings"], list)


def test_adaptador_control_loops_normaliza_tipos(with_outputs):
    data, out = with_outputs
    payload = control_export(data, out, "g")
    assert payload["present"] is True
    assert payload["module"] == "control_loops"
    edges = payload["edges"]
    assert _edge_of(edges, "tf:LacI", "operon:op1")["edge_type"] == "tf_operon"
    assert _edge_of(edges, "sigma:sigma70",
                    "operon:op1")["edge_type"] == "sigma_operon"
    assert _edge_of(edges, "operon:op1",
                    "gene:g1")["edge_type"] == "operon_gene"
    assert _edge_of(edges, "tf:LacI", "operon:op1")["claim_level"] == "documented"
    assert payload["rows"][0]["loop_id"] == "lac"
    for edge in edges:
        assert set(EDGE_KEYS) <= set(edge)
        assert edge["artifact"] == "control_loops"


def test_mapeo_de_tipos_de_control_documentado():
    assert IR_EDGE_TYPE_BY_TYPE["tf_regulon"] == "tf_operon"
    assert IR_EDGE_TYPE_BY_TYPE["sigma_promoter"] == "sigma_operon"
    assert IR_EDGE_TYPE_BY_TYPE["metabolite_modulates"] == "metabolite_tf"
    assert IR_EDGE_TYPE_BY_TYPE["condition_enables"] == "condition_tf"
    assert IR_EDGE_TYPE_BY_TYPE["operon_encodes"] == "operon_gene"
    assert IR_EDGE_TYPE_BY_TYPE["enzyme_produces"] == "gene_metabolite"
    assert IR_EDGE_TYPE_BY_TYPE["protein_modulates"] == "protein_tf"


def test_adaptador_cycles_ordena_cycle_edges_por_position(with_outputs):
    data, out = with_outputs
    payload = cycle_export(data, out, "g")
    assert payload["present"] is True
    assert payload["rows"][0]["cycle_id"] == "rc:1"
    ordered = payload["cycle_edges"]["rc:1"]
    assert [edge["target"] for edge in ordered] == ["operon:opX", "gene:gX"]
    assert _edge_of(payload["edges"], "tf:X",
                    "operon:opX")["artifact"] == "regulatory_cycles"


def test_adaptador_operon_candidates_y_case_transfer(with_outputs):
    data, out = with_outputs
    operon = operon_export(data, out, "g")
    assert operon["present"] is True
    assert _edge_of(operon["edges"], "tf:metJ",
                    "operon:op1")["claim_level"] == "theoretical_candidate"
    assert operon["nodes_after_edges"][0]["node_id"] == "tf:metJ"
    assert operon["nodes_after_edges"][0]["metadata"] == "dbd=MetJ"
    case = case_export(data, out, "g")
    assert case["present"] is True
    # Solo las instancias con TF destino producen arista; sin TF no se inventa.
    assert len(case["edges"]) == 2
    edges_by_target = {edge["target"]: edge for edge in case["edges"]}
    assert edges_by_target["operon:op1"]["claim_level"] == "template_transfer"
    assert edges_by_target["operon:op1"]["status"] == "template_partial"
    assert (edges_by_target["operon:op3"]["source"],
            edges_by_target["operon:op3"]["status"]) == ("tf:Fur",
                                                         "template_complete")


def test_build_usa_los_adaptadores_y_resuelve_aristas(with_outputs):
    data, out = with_outputs
    result = build(data, out, "g")
    circuits = {row["circuit_id"]: row for row in result["circuits"]}
    assert set(circuits) == {"control:lac", "rc:1"}
    assert circuits["control:lac"]["edges"]
    assert circuits["rc:1"]["edges"]
    # control_loops no está en ir_edges si la tabla publicada no la referencia,
    # pero toda arista de circuito debe existir en el IR.
    edge_keys = {(row["source"], row["target"], row["edge_type"])
                 for row in result["edges"]}
    from modules.genome_ir import contract
    for circuit in result["circuits"]:
        for edge in contract.parse_circuit_edges(circuit["edges"]):
            assert (edge["source"], edge["target"],
                    edge["edge_type"]) in edge_keys
    # Los candidatos teóricos entran al IR con su claim.
    theoretical = [row for row in result["edges"]
                   if row["source_artifact"] == "operon_regulator_candidates"]
    assert theoretical
    # Las transferencias de plantilla entran con claim de transferencia; la
    # arista que ya existía en regulatory_network NO se reescribe (merge policy).
    transfer = [row for row in result["edges"]
                if row["source_artifact"] == "case_template_transfer"]
    assert len(transfer) == 1
    assert transfer[0]["claim_level"] == "template_transfer"
    existing = next(row for row in result["edges"]
                    if (row["source"], row["target"]) == ("tf:LacI", "operon:op1")
                    and row["edge_type"] == "tf_operon")
    assert existing["source_artifact"] != "case_template_transfer"


def test_resolve_circuit_edges_no_inventa():
    from modules.genome_ir import contract
    ir_index = {("tf:A", "operon:O"): [
        {"source": "tf:A", "target": "operon:O", "edge_type": "tf_operon",
         "sign": "+"}]}
    text = adapters.resolve_circuit_edges(
        ["tf:A", "operon:O", "gene:G"], ir_index=ir_index)
    assert text == "tf:A->operon:O(tf_operon,+)"
    assert contract.parse_circuit_edges(text)[0]["sign"] == "+"
    # Sin arista publicada, el circuito queda vacío: no se inventa nada.
    assert adapters.resolve_circuit_edges(
        ["tf:B", "operon:O"], ir_index=ir_index) == ""
