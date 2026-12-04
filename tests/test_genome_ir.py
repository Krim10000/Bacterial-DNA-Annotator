"""Pruebas del GenomeIR: contrato, adaptadores, aristas de circuito y números.

Las pruebas con datos reales se saltan si no existen ``data/`` y ``out/``
(por ejemplo en CI limpio): nunca dependen de que el IR ya esté regenerado.
"""
import csv
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.genome_ir import contract
from modules.genome_ir.module import MODULE, build

ROOT = Path(__file__).resolve().parents[1]
REAL_DATA = ROOT / "data"
REAL_OUT = ROOT / "out"


def _read(path: Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


# ---------------------------------------------------------------------------
# Contrato y formato
# ---------------------------------------------------------------------------
def test_contrato_columnas_estables():
    assert contract.NODE_COLUMNS == (
        "genome", "node_id", "node_type", "label", "source", "claim_level",
        "status", "metadata")
    assert contract.EDGE_COLUMNS == (
        "genome", "edge_id", "source", "target", "edge_type", "sign",
        "source_artifact", "claim_level", "status", "evidence")
    assert contract.CIRCUIT_COLUMNS == (
        "genome", "circuit_id", "circuit_type", "status", "suspicion", "sign",
        "condition", "nodes", "edges", "evidence", "missing", "claim_level")
    assert MODULE.deliverable == "ir_circuits"
    assert "ir_circuits" in MODULE.produces


def test_formato_de_aristas_ida_y_vuelta():
    rows = [
        {"source": "tf:LacI", "target": "operon:g:1:-", "edge_type": "tf_operon",
         "sign": "-"},
        {"source": "metabolite:allolactose", "target": "tf:LacI",
         "edge_type": "metabolite_tf", "sign": ""},
    ]
    text = contract.format_circuit_edges(rows)
    assert text == ("tf:LacI->operon:g:1:-(tf_operon,-);"
                    "metabolite:allolactose->tf:LacI(metabolite_tf,unknown)")
    parsed = contract.parse_circuit_edges(text)
    assert [row["edge_type"] for row in parsed] == ["tf_operon",
                                                    "metabolite_tf"]
    assert parsed[0]["target"] == "operon:g:1:-"
    assert parsed[1]["sign"] == "unknown"
    assert contract.parse_circuit_edges("") == []
    assert contract.parse_circuit_edges("basura-sin-formato") == []


def test_parseo_de_nodos_y_aristas_vacias():
    assert contract.parse_source_nodes("tf:A→operon:B → gene:C") == [
        "tf:A", "operon:B", "gene:C"]
    assert contract.split_circuit_nodes("tf:A;operon:B") == ["tf:A", "operon:B"]
    assert contract.node_kind("tf:A") == "tf"
    assert contract.node_kind("sin_prefijo") == "unknown"


def test_validacion_detecta_errores_y_resuelve_referencias():
    nodes = [{"genome": "g", "node_id": "tf:A", "node_type": "tf"},
             {"genome": "g", "node_id": "operon:O", "node_type": "operon"}]
    edges = [{"genome": "g", "edge_id": "e1", "source": "tf:A",
              "target": "operon:O", "edge_type": "tf_operon", "sign": "+"}]
    circuits = [{"genome": "g", "circuit_id": "c1", "status": "candidate",
                 "suspicion": "topology_only",
                 "edges": "tf:A->operon:O(tf_operon,+)"},
                {"genome": "g", "circuit_id": "c2", "status": "candidate",
                 "suspicion": "topology_only",
                 "edges": "tf:A->operon:O(tf_operon,+);tf:A->operon:X(tf_operon,+)"}]
    report = contract.validate_ir(nodes, edges, circuits)
    assert report["circuit_edge_refs"] == 3
    assert not report["ok"]  # c2 referencia una arista que no está en el IR
    assert report["warnings"]
    assert contract.validate_ir(nodes, edges, circuits[:1])["ok"]


# ---------------------------------------------------------------------------
# Construcción con fuentes sintéticas: aristas resueltas, no inventadas
# ---------------------------------------------------------------------------
@pytest.fixture()
def synthetic_tree(tmp_path: Path):
    data = tmp_path / "data"
    out = tmp_path / "out"
    reg = data / "regulation" / "g"
    _write(reg / "genes.tsv", "gene_id\tgene_name\ng1\tlacZ\n")
    _write(reg / "operons.tsv", "operon_id\tlabel\nop1\tlacZYA\n")
    _write(reg / "operon_genes.tsv",
           "operon_id\tgene_id\tgene_name\nop1\tg1\tlacZ\n")
    _write(out / "regulatory_network" / "g" / "edges.tsv",
           "source\ttarget\tedge_type\tsign\tsource_artifact\tclaim_level\t"
           "status\tevidence\n"
           "tf:LacI\toperon:op1\ttf_operon\t-\tsrc\tdocumented\tdocumented\te\n"
           "operon:op1\tgene:g1\toperon_gene\t+\tsrc\tstructural\tstructural\te\n")
    _write(out / "control_loops" / "g" / "control_edges.tsv",
           "source\ttarget\ttype\tsign\tcondition\tstatus\tconfidence\t"
           "evidence\tsource_ref\tcitation\tmechanism\n"
           "tf:LacI\toperon:op1\ttf_regulon\t-\tc\tdocumented\thigh\te\tsrc\tcita\tbinding\n"
           "metabolite:allolactose\ttf:LacI\tmetabolite_modulates\tunknown\tc\t"
           "curated_case\tmedium\te\tsrc\tcita\tallostery\n")
    _write(out / "control_loops" / "g" / "control_loops.tsv",
           "loop_id\tstatus\tsign\tcondition\tsuspicion\tnodes\tmissing\n"
           "lac\tsigned_loop_candidate\tunknown\tlactosa\tstrong_suspicion\t"
           "tf:LacI→operon:op1 → metabolite:allolactose→tf:LacI\t\n"
           "sin_aristas\tincomplete\tunknown\t\tincomplete_components\t"
           "tf:Z→operon:opZ\t\n")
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
           "g\trc:1\tautoregulation\t1\ttf:X\toperon:opX\ttf\toperon\ttf_operon\t+\t"
           "candidate\tcandidate\tlow\t\tsrc\te\tc\tbinding\n"
           "g\trc:1\tautoregulation\t2\toperon:opX\tgene:gX\toperon\tgene\t"
           "operon_gene\t+\tstructural\tstructural\tlow\t\tsrc\te\tc\tmembership\n"
           "g\trc:1\tautoregulation\t3\tgene:gX\ttf:X\tgene\ttf\tgene_tf\t+\t"
           "candidate\tcandidate\tlow\t\tsrc\te\tc\tcoding\n")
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
           "case=EC_lac;tf=name\t0.75\n")
    return data, out


def test_build_resuelve_aristas_de_circuitos_y_no_inventa(synthetic_tree):
    data, out = synthetic_tree
    result = get("genome_ir").run(
        RunContext(data_root=data, out_root=out, config={}), "g")
    assert result.ok, result.error
    circuits = {row["circuit_id"]: row
                for row in _read(out / "genome_ir" / "g" / "ir_circuits.tsv")}
    assert set(circuits) == {"control:lac", "control:sin_aristas", "rc:1"}
    # control lac: aristas normalizadas de control + red; el par sin arista se omite.
    lac_edges = contract.parse_circuit_edges(circuits["control:lac"]["edges"])
    assert {edge["edge_type"] for edge in lac_edges} == {
        "tf_operon", "metabolite_tf"}
    # circuito sin aristas: queda vacío (dato válido), no se inventa.
    assert circuits["control:sin_aristas"]["edges"] == ""
    # camino del ciclo: aristas exactas publicadas por la fuente, en orden.
    cycle_edges = contract.parse_circuit_edges(circuits["rc:1"]["edges"])
    assert [edge["edge_type"] for edge in cycle_edges] == [
        "tf_operon", "operon_gene", "gene_tf"]
    # invariantes: estados de control intactos y adaptadores reflejados.
    assert circuits["control:lac"]["suspicion"] == "strong_suspicion"
    assert result.metrics["circuits"] == 3
    assert result.metrics["circuit_edges"]["circuits_with_edges"] == 2
    assert (out / "genome_ir" / "g" / "run_manifest.json").exists()


def test_aristas_de_circuito_existen_en_ir_edges(synthetic_tree):
    data, out = synthetic_tree
    result = get("genome_ir").run(
        RunContext(data_root=data, out_root=out, config={}), "g")
    assert result.ok, result.error
    edges_path = out / "genome_ir" / "g" / "ir_edges.tsv"
    keys = {(row["source"], row["target"], row["edge_type"])
            for row in _read(edges_path)}
    for circuit in _read(out / "genome_ir" / "g" / "ir_circuits.tsv"):
        for edge in contract.parse_circuit_edges(circuit["edges"]):
            assert (edge["source"], edge["target"],
                    edge["edge_type"]) in keys, circuit["circuit_id"]
    report = result.metrics["validation"]
    assert report["ok"] is True


def test_include_theoretical_se_respeta(synthetic_tree):
    data, out = synthetic_tree
    get("genome_ir").run(RunContext(data_root=data, out_root=out,
                                    config={"include_theoretical": False}), "g")
    edges = _read(out / "genome_ir" / "g" / "ir_edges.tsv")
    assert not [row for row in edges
                if row["source_artifact"] == "operon_regulator_candidates"]


# ---------------------------------------------------------------------------
# Números reales congelados (se saltan si no hay data/ u out/)
# ---------------------------------------------------------------------------
def _real_ready(genome: str) -> bool:
    return (
        (REAL_DATA / "regulation" / genome / "operons.tsv").exists()
        and (REAL_OUT / "regulatory_cycles" / genome / "cycles.tsv").exists()
    )


@pytest.mark.skipif(not _real_ready("ecoli_k12"),
                    reason="sin data/out reales de K-12")
def test_numeros_reales_k12():
    result = build(REAL_DATA, REAL_OUT, "ecoli_k12")
    summary = result["summary"]
    assert summary["circuits"] == 140
    assert summary["by_suspicion"].get("strong_suspicion") == 2
    assert summary["by_status"]["signed_loop_candidate"] == 2
    circuits = {row["circuit_id"]: row for row in result["circuits"]}
    # Los circuitos de lazos curados (lac, trp) tienen aristas resueltas.
    for cid in ("control:lac", "control:trp"):
        assert cid in circuits
        assert contract.parse_circuit_edges(circuits[cid]["edges"]), cid
    # Los circuitos de ciclos topológicos traen aristas, no la columna vacía.
    cycle_circuits = [row for row in result["circuits"]
                      if row["circuit_type"] != "control_loop"]
    con_aristas = [row for row in cycle_circuits if row["edges"]]
    assert len(con_aristas) >= int(0.9 * len(cycle_circuits))
    assert result["summary"]["validation"]["ok"] is True


@pytest.mark.skipif(not _real_ready("subtilis"),
                    reason="sin data/out reales de B. subtilis")
def test_numeros_reales_subtilis():
    result = build(REAL_DATA, REAL_OUT, "subtilis")
    summary = result["summary"]
    assert summary["circuits"] == 65
    assert summary["by_suspicion"].get("strong_suspicion", 0) == 0
    assert all(row["edges"] for row in result["circuits"])
    assert summary["validation"]["ok"] is True
