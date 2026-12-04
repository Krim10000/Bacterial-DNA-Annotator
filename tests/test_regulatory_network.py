"""Pruebas sintéticas de ``regulatory_network``.

No usan red, ``data/`` real, ``CASES`` ni RegulonDB GT como entrada. Cada
prueba construye su propio genoma mínimo en ``tmp_path`` y comprueba el
contrato de nodos/aristas, la deduplicación, los conflictos y las reglas de
reutilización de tablas.
"""
from __future__ import annotations

import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.regulatory_network import module as rn
from modules.regulatory_network.module import (
    EDGE_COLUMNS,
    EDGE_TYPES,
    NODE_COLUMNS,
    NODE_TYPES,
    UNRESOLVED_COLUMNS,
    build,
)


def _write(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")


def _fixture(tmp_path: Path) -> tuple[Path, Path]:
    """Genoma con TF/sigma/operón/gen/reacción/metabolito/condición/ambiente."""
    data = tmp_path / "data"
    out = tmp_path / "out"
    reg = data / "regulation" / "g"
    reg.mkdir(parents=True)
    _write(reg / "regulon.json", json.dumps({
        "genome": "g",
        "nodes": [{"id": "O1", "type": "operon", "label": "O1"}],
        "edges": [
            {"tf": "A", "target_operon": "O1", "target_label": "O1",
             "sign": "-", "source": "documented", "status": "validated",
             "target_genes": "gA", "evidence": "synthetic documented"},
            {"tf": "A", "target_operon": "O1", "target_label": "O1",
             "sign": "+", "source": "motif", "status": "consensus",
             "target_genes": "gA", "evidence": "synthetic motif"},
            {"tf": "B", "target_operon": "O1", "target_label": "O1",
             "sign": "+", "source": "documented", "status": "validated",
             "target_genes": "gA", "evidence": "synthetic documented B"},
        ],
    }, ensure_ascii=False))
    _write(reg / "operons.tsv",
           "operon_id\tlabel\tgenes\tgene_names\n"
           "O1\tO1\tgA\tgA\n")
    _write(reg / "operon_genes.tsv",
           "operon_id\tposition\tgene_id\tgene_name\tlink_rule\n"
           "O1\t1\tgA\tgA\tdist_close\n")
    _write(reg / "genes.tsv",
           "genome\tgene_id\tgene_name\tec\tacc\tstatus\n"
           "g\tgA\tgA\t1.1.1.1\tP1\tvalidated\n")
    _write(data / "sigma" / "g" / "sigma_promoters.tsv",
           "genome\toperon_id\toperon_label\tsigma\tsigma_status\tstatus\t"
           "confidence\tscore\tpvalue\tevidence\n"
           "g\tO1\tO1\tsigma70\tassigned\tconsensus\thigh\t9.0\t0.01\t"
           "synthetic PWM\n"
           "g\tO1\tO1\tsigma24\tunresolved\tunresolved\tlow\t1.0\t0.9\t"
           "synthetic unresolved\n")

    _write(out / "metabolic_edges" / "g" / "reaction_metabolite.tsv",
           "genome\tgene\tprotein_id\tec\trhea_id\treaction_id\tdirection\t"
           "metabolite\trole\tsource\tevidence\tstatus\n"
           "g\tgA\tNP_1\t1.1.1.1\tRHEA:100\tRHEA:100\tUN\tL-tryptophan\t"
           "product\tsynthetic\tproduct\tedge\n"
           "g\tgA\tNP_1\t1.1.1.1\tRHEA:100\tRHEA:100\tUN\tsubstrateX\t"
           "consume\tsynthetic\tconsume\tconsume\n"
           "g\tgA\tNP_1\t1.1.1.1\tRHEA:100\tRHEA:100\tUN\ttransportX\t"
           "product\tsynthetic\ttransport\ttransport_reaction\n")

    _write(out / "transport_edges" / "g" / "transport_edges.tsv",
           "genome\tgene\tmetabolite\tdirection\ttransporter\trhea_id\t"
           "source\tevidence\tstatus\n"
           "g\tgA\tL-tryptophan\timport\tT1\tRHEA:300\tsynthetic\t"
           "reviewed\ttransport_reviewed\n"
           "g\tgA\tL-tryptophan\texport\tT1\tRHEA:300\tsynthetic\t"
           "not-import\ttransport_reviewed\n"
           "g\tgA\tL-tryptophan\timport\tT1\tRHEA:300\tsynthetic\t"
           "not-checked\tnot_checked\n")

    _write(out / "effector_consensus" / "g" / "tf_effector_edges.tsv",
           "genome\ttf\teffector\teffector_type\tsign\tstatus\tclaim_level\t"
           "conflict\tevidence\tpmid\tn_sources\tsources\n"
           "g\tA\tL-tryptophan\tmetabolite\t-\tconsensus\t"
           "curated_reference\tno\tsynthetic consensus\t1\t2\tcurated\n"
           "g\tB\tL-tryptophan\tmetabolite\t+\tconsensus\t"
           "curated_reference\tno\tsynthetic consensus\t1\t2\tcurated\n"
           "g\tA\tcAMP\tmetabolite\t+\tconflict\tcurated_reference\tyes\t"
           "synthetic conflict\t2\t2\tcurated\n"
           "g\tB\tanaerobic\tcondition\t+\tconsensus\tcurated_reference\t"
           "no\tsynthetic condition\t3\t1\tcontext\n"
           "g\tA\tproteinX\tprotein\t+\tconsensus\tcandidate\tno\t"
           "synthetic protein\t4\t1\torthology\n")

    _write(out / "tf_ligand_evidence" / "g" / "tf_ligand_edges.tsv",
           "genome\ttf\tligand\tligand_type\tpocket_id\tsource\tevidence\t"
           "claim_level\tstatus\n"
           "g\tA\tL-tryptophan\tmetabolite\tP1\teffector_structure\t"
           "synthetic pocket\tstructural_candidate\tligand_candidate\n")
    return data, out


def _by_type(edges: list[dict[str, str]],
             edge_type: str) -> list[dict[str, str]]:
    return [row for row in edges if row["edge_type"] == edge_type]


def _edge(edges: list[dict[str, str]], source: str, target: str,
          edge_type: str) -> dict[str, str]:
    return next(row for row in edges
                if row["source"] == source and row["target"] == target
                and row["edge_type"] == edge_type)


# ---------------------------------------------------------------------------
# Contrato y salidas
# ---------------------------------------------------------------------------
def test_contract_columns_and_node_types(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    result = build(data, out, "g")
    assert list(result["nodes"][0]) == list(NODE_COLUMNS)
    assert list(result["edges"][0]) == list(EDGE_COLUMNS)
    assert list(result["unresolved"][0]) == list(UNRESOLVED_COLUMNS)
    assert all(row["node_type"] in NODE_TYPES for row in result["nodes"])
    assert all(row["edge_type"] in EDGE_TYPES for row in result["edges"])
    assert result["summary"]["contract"]["nodes"] == list(NODE_COLUMNS)
    assert result["summary"]["contract"]["edges"] == list(EDGE_COLUMNS)


def test_build_counts_and_benchmark(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    result = build(data, out, "g")
    summary = result["summary"]
    assert summary["counts"]["nodes"] == 11
    assert summary["counts"]["edges"] == 12
    assert summary["counts"]["unresolved"] == 5
    assert summary["counts"]["conflict_edges"] == 2
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] == "no_gold"
    assert "F1" in summary["benchmark"]["note"]
    assert summary["counts"]["by_edge_type"] == {
        "condition_tf": 1,
        "environment_metabolite": 1,
        "gene_reaction": 1,
        "metabolite_tf": 3,
        "operon_gene": 1,
        "reaction_metabolite": 1,
        "reaction_consumes": 1,
        "sigma_operon": 1,
        "tf_operon": 2,
    }


def test_run_writes_four_outputs(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    mod = get("regulatory_network")
    assert mod is not None
    ctx = RunContext(data, out, {})
    result = mod.run(ctx, "g")
    assert result.ok, result.error
    outdir = out / "regulatory_network" / "g"
    for name in ("nodes.tsv", "edges.tsv", "unresolved.tsv", "summary.json"):
        assert (outdir / name).exists()
    header = (outdir / "edges.tsv").read_text(
        encoding="utf-8").splitlines()[0].split("\t")
    assert tuple(header) == EDGE_COLUMNS
    summary = json.loads((outdir / "summary.json").read_text(
        encoding="utf-8"))
    assert summary["module"] == "regulatory_network"
    assert summary["genome"] == "g"


def test_invalid_genome_is_rejected(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    mod = get("regulatory_network")
    ctx = RunContext(data, out, {})
    result = mod.run(ctx, "../g")
    assert not result.ok
    assert "inválido" in (result.error or "")


# ---------------------------------------------------------------------------
# TF/sigma/operón/gen
# ---------------------------------------------------------------------------
def test_tf_operon_conflict_is_preserved(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    edges = build(data, out, "g")["edges"]
    edge = _edge(edges, "tf:A", "operon:O1", "tf_operon")
    assert edge["conflict"] == "yes"
    assert edge["sign"] == "unknown"
    assert edge["status"] == "conflict"
    assert edge["claim_level"] == "unknown"
    assert "synthetic documented" in edge["evidence"]
    assert "synthetic motif" in edge["evidence"]
    assert edge["source_artifact"].endswith(
        "data/regulation/g/regulon.json")
    assert edge["source_type"] == "tf"
    assert edge["target_type"] == "operon"


def test_sigma_operon_uses_alternative_location(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    result = build(data, out, "g")
    edge = _edge(result["edges"], "sigma:sigma70", "operon:O1",
                 "sigma_operon")
    assert edge["sign"] == "+"
    assert edge["status"] == "consensus"
    assert edge["claim_level"] == "motif"
    assert edge["source_artifact"].endswith(
        "data/sigma/g/sigma_promoters.tsv")
    assert result["summary"]["inputs"]["sources"]["sigma_promoters"] == \
        "data_sigma"
    assert any(row["reason"] == "sigma_unresolved"
               for row in result["unresolved"])


def test_operon_gene_is_structural(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    edge = _edge(build(data, out, "g")["edges"], "operon:O1", "gene:gA",
                 "operon_gene")
    assert edge["sign"] == "+"
    assert edge["status"] == "structural"
    assert edge["claim_level"] == "structural_candidate"
    assert "position=1" in edge["evidence"]


# ---------------------------------------------------------------------------
# Metabolismo
# ---------------------------------------------------------------------------
def test_reaction_metabolite_only_product_edge(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    edges = build(data, out, "g")["edges"]
    reaction_edges = _by_type(edges, "reaction_metabolite")
    targets = {row["target"] for row in reaction_edges}
    assert targets == {"metabolite:tryptophan"}
    assert not any("transportx" in target for target in targets)
    assert not any("substratex" in target for target in targets)
    edge = reaction_edges[0]
    assert edge["source"] == "reaction:1.1.1.1"
    assert edge["status"] == "curated_reference"
    assert edge["claim_level"] == "curated_reference"
    assert "role=product" in edge["evidence"]
    assert "status=edge" in edge["evidence"]


def test_gene_reaction_exists_for_consume_and_dedups(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    result = build(data, out, "g")
    gene_edges = _by_type(result["edges"], "gene_reaction")
    assert len(gene_edges) == 1
    edge = gene_edges[0]
    assert edge["source"] == "gene:gA"
    assert edge["target"] == "reaction:1.1.1.1"
    assert "role=product" in edge["evidence"]
    assert "role=consume" in edge["evidence"]
    assert result["summary"]["counts"]["merged_edges"] == 4
    assert any(row["reason"] == "status_transport_reaction"
               for row in result["unresolved"])


def test_environment_only_reviewed_import(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    result = build(data, out, "g")
    env_edges = _by_type(result["edges"], "environment_metabolite")
    assert len(env_edges) == 1
    edge = env_edges[0]
    assert edge["source"] == "environment:extracellular"
    assert edge["target"] == "metabolite:tryptophan"
    assert edge["status"] == "transport_reviewed"
    assert edge["claim_level"] == "curated_reference"
    reasons = {row["reason"] for row in result["unresolved"]}
    assert "direction_export" in reasons
    assert "status_not_checked" in reasons


# ---------------------------------------------------------------------------
# Efectores y apoyo estructural
# ---------------------------------------------------------------------------
def test_effector_ligand_merge_and_condition(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    result = build(data, out, "g")
    edge = _edge(result["edges"], "metabolite:tryptophan", "tf:A",
                 "metabolite_tf")
    assert edge["conflict"] == "no"
    assert edge["claim_level"] == "curated_reference"
    assert "out/effector_consensus/g/tf_effector_edges.tsv" in \
        edge["source_artifact"]
    assert "out/tf_ligand_evidence/g/tf_ligand_edges.tsv" in \
        edge["source_artifact"]
    assert "synthetic consensus" in edge["evidence"]
    assert "synthetic pocket" in edge["evidence"]

    condition = _edge(result["edges"], "condition:anaerobic", "tf:B",
                      "condition_tf")
    assert condition["sign"] == "+"
    assert condition["target_type"] == "tf"

    conflict = _edge(result["edges"], "metabolite:cyclic-amp", "tf:A",
                     "metabolite_tf")
    assert conflict["conflict"] == "yes"
    assert conflict["sign"] == "unknown"
    assert conflict["status"] == "conflict"
    assert conflict["claim_level"] == "unknown"

    assert not any(row["label"].casefold() == "proteinx"
                   for row in result["nodes"])
    assert any(row["reason"] == "unsupported_effector_type"
               for row in result["unresolved"])


def test_options_disable_optional_layers(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    result = build(data, out, "g", {
        "include_sigma": False,
        "include_ligand_evidence": False,
        "include_transport": False,
    })
    assert not _by_type(result["edges"], "sigma_operon")
    assert not _by_type(result["edges"], "environment_metabolite")
    edge = _edge(result["edges"], "metabolite:tryptophan", "tf:A",
                 "metabolite_tf")
    assert "tf_ligand_edges.tsv" not in edge["source_artifact"]


# ---------------------------------------------------------------------------
# Deduplicación, determinismo y respaldo Rhea
# ---------------------------------------------------------------------------
def test_edge_ids_are_unique_and_deterministic(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    first = build(data, out, "g")
    second = build(data, out, "g")
    assert first["nodes"] == second["nodes"]
    assert first["edges"] == second["edges"]
    ids = [row["edge_id"] for row in first["edges"]]
    assert len(ids) == len(set(ids))
    assert all(row["edge_id"].startswith("edge:") for row in first["edges"])


def _fallback_fixture(tmp_path: Path) -> tuple[Path, Path]:
    data = tmp_path / "data"
    out = tmp_path / "out"
    reg = data / "regulation" / "g"
    reg.mkdir(parents=True)
    _write(reg / "regulon.json", json.dumps({
        "genome": "g",
        "edges": [{"tf": "A", "target_operon": "O1", "target_label": "O1",
                   "sign": "+", "source": "documented",
                   "status": "validated", "evidence": "synthetic"}],
    }))
    _write(reg / "operons.tsv",
           "operon_id\tlabel\tgenes\tgene_names\nO1\tO1\tgA\tgA\n")
    _write(reg / "operon_genes.tsv",
           "operon_id\tposition\tgene_id\tgene_name\nO1\t1\tgA\tgA\n")
    _write(reg / "genes.tsv",
           "genome\tgene_id\tgene_name\tec\tacc\tstatus\n"
           "g\tgA\tgA\t1.1.1.1\tP1\tvalidated\n"
           "g\tgB\tgB\t2.2.2.2\tP2\tvalidated\n")
    rhea = data / "metabolism" / "tsv"
    _write(rhea / "rhea2ec.tsv",
           "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
           "100\tUN\t100\t1.1.1.1\n"
           "200\tUN\t200\t2.2.2.2\n")
    _write(rhea / "rhea2uniprot_sprot.tsv",
           "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
           "100\tUN\t100\tP1\n")
    _write(rhea / "rhea_participants.tsv",
           "# RHEA_ID\tDIRECTION_TYPE\tROLE\tCHEBI_ID\tTRANSPORT\tMASTER_ID\n"
           "100\tUN\tproducts\tCHEBI:1\tfalse\t100\n"
           "100\tUN\tsubstrates\tCHEBI:2\tfalse\t100\n"
           "200\tUN\tproducts\tCHEBI:3\ttrue\t200\n")
    _write(rhea / "chebiId_name.tsv",
           "CHEBI:1\tL-tryptophan\n"
           "CHEBI:2\tsubstrateX\n"
           "CHEBI:3\ttransportX\n")
    return data, out


def test_rhea_fallback_only_products(tmp_path: Path) -> None:
    data, out = _fallback_fixture(tmp_path)
    result = build(data, out, "g")
    summary = result["summary"]
    assert summary["inputs"]["sources"]["metabolic_edges"] == "rhea_fallback"
    targets = {row["target"] for row in _by_type(
        result["edges"], "reaction_metabolite")}
    assert targets == {"metabolite:tryptophan"}
    assert not any("transportx" in target for target in targets)
    assert len(_by_type(result["edges"], "gene_reaction")) == 2
    assert any(row["reason"] == "transport_reaction"
               for row in result["unresolved"])
    # La regla estricta de transporte impide inventar environment→metabolito
    # a partir de una reacción Rhea de transporte.
    assert not _by_type(result["edges"], "environment_metabolite")


def test_missing_metabolic_and_rhea_does_not_invent(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    (out / "metabolic_edges" / "g" / "reaction_metabolite.tsv").unlink()
    result = build(data, out, "g")
    assert result["summary"]["inputs"]["sources"]["metabolic_edges"] == \
        "not_available"
    assert not _by_type(result["edges"], "reaction_metabolite")
    assert not _by_type(result["edges"], "gene_reaction")
    assert any("Rhea" in warning for warning in result["warnings"])


def test_no_cycles_are_enumerated(tmp_path: Path) -> None:
    data, out = _fixture(tmp_path)
    result = build(data, out, "g")
    assert all("cycle" not in row["edge_type"] for row in result["edges"])
    assert all("cycle" not in column for column in EDGE_COLUMNS)
    assert set(result["summary"]["counts"]["by_edge_type"]) == set(
        row["edge_type"] for row in result["edges"])


def test_selftest_is_synthetic() -> None:
    assert rn._selftest().startswith("OK regulatory_network")
