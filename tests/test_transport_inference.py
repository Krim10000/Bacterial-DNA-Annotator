"""Pruebas sintéticas de ``transport_inference`` (sin red ni datos reales).

Cubren el contrato, la detección de transportadores, la asignación de
metabolito por producto/operón/consumo, las direcciones import/export, el
score suave, la no invención cuando falta transportador o metabolito y la
reutilización de las entradas opcionales.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.transport_inference import module as ti

GENOME = "g1"

GENES_HEADER = (
    "genome\tgene_id\tlocus_tag\tgene_name\tproduct\tec\tacc\n"
)
TRANSPORT_GENE = (
    "g1\tp_araE\tb1\taraE\tL-arabinose MFS transporter\t\tP1\n"
)
ENZYME_GENE = (
    "g1\tp_araA\tb2\taraA\tL-arabinose isomerase\t5.3.1.4\tP2\n"
)
EXPORT_GENE = (
    "g1\tp_tetA\tb3\ttetA\ttetracycline efflux pump\t\tP3\n"
)
ORPHAN_GENE = (
    "g1\tp_orfX\tb4\torfX\thypothetical protein\t\tP4\n"
)

OPERONS = (
    "operon_id\tposition\tgene_id\tgene_name\n"
    "g1:opA\t1\tp_araE\taraE\n"
    "g1:opA\t2\tp_araA\taraA\n"
    "g1:opT\t1\tp_tetA\ttetA\n"
    "g1:opX\t1\tp_orfX\torfX\n"
)

REACTIONS = (
    "genome\tgene\tprotein_id\tec\trhea_id\tmetabolite\trole\n"
    "g1\taraA\tp_araA\t5.3.1.4\tRHEA:1\tL-arabinose\tconsume\n"
)

CHEBI = "CHEBI:1\tL-arabinose\nCHEBI:2\ttetracycline\n"


def _write(path: Path, content: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def _make_data(tmp_path: Path, *, genes: str | None = None,
               operons: str | None = OPERONS,
               reactions: str | None = REACTIONS,
               chebi: str | None = CHEBI,
               effectors: str | None = None,
               regulatory: str | None = None,
               functional: str | None = None) -> tuple[Path, Path]:
    root = tmp_path / "data"
    out = tmp_path / "out"
    _write(root / "regulation" / GENOME / "genes.tsv",
           genes if genes is not None else
           GENES_HEADER + TRANSPORT_GENE + ENZYME_GENE + EXPORT_GENE +
           ORPHAN_GENE)
    if operons is not None:
        _write(root / "regulation" / GENOME / "operon_genes.tsv", operons)
    if reactions is not None:
        _write(out / "metabolic_edges" / GENOME /
               "reaction_metabolite.tsv", reactions)
    if chebi is not None:
        _write(root / "metabolism" / "tsv" / "chebiId_name.tsv", chebi)
    if effectors is not None:
        _write(out / "effector_consensus" / GENOME /
               "tf_effector_edges.tsv", effectors)
    if regulatory is not None:
        _write(out / "regulatory_network" / GENOME / "edges.tsv",
               regulatory)
    if functional is not None:
        _write(root / "annotations_ab_initio" / GENOME / "functional.tsv",
               functional)
    return root, out


def _run(root: Path, out: Path, **overrides):
    mod = get("transport_inference")
    assert mod is not None
    config = {**mod.defaults(), **overrides}
    ctx = RunContext(data_root=root, out_root=out, config=config,
                     log=lambda _message: None)
    return mod.run(ctx, GENOME)


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _header(path: Path) -> tuple[str, ...]:
    with path.open(encoding="utf-8", newline="") as handle:
        return tuple(next(csv.reader(handle, delimiter="\t")))


def _by(path: Path, gene: str, metabolite: str) -> dict[str, str]:
    found = [row for row in _rows(path)
             if row["gene"] == gene and row["metabolite"] == metabolite]
    assert len(found) == 1, (gene, metabolite, found)
    return found[0]


# ---------------------------------------------------------------------------
# Contrato y registro
# ---------------------------------------------------------------------------
def test_module_contract_and_status(tmp_path: Path):
    mod = get("transport_inference")
    assert mod is not None
    assert mod.id == "transport_inference"
    assert mod.scope == "catalog_species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert mod.run_fn is not None and mod.status_fn is not None
    assert {option.key for option in mod.options} == {
        "include_not_checked", "max_not_checked", "max_rows"}
    assert mod.produces == ("transport_inference",)

    root, _out = _make_data(tmp_path)
    status = mod.status(root)
    assert status.available, status.reasons
    assert status.detail["n_genomes_with_genes"] == 1
    assert status.detail["chebi_names"] is True


def test_output_columns_are_exact():
    assert ti.OUTPUT_COLUMNS == (
        "genome", "gene", "protein_id", "metabolite", "direction",
        "transporter_family", "score", "reasons", "source", "evidence",
        "claim_level", "status",
    )


def test_selftest_is_synthetic_and_ok():
    mod = get("transport_inference")
    assert mod is not None
    message = mod.selftest()
    assert "OK" in message
    assert "sin red" in message


# ---------------------------------------------------------------------------
# Importe por consumo catabólico
# ---------------------------------------------------------------------------
def test_transporter_plus_consumption_is_import_candidate(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    assert _header(result.outputs["tsv"]) == ti.OUTPUT_COLUMNS

    row = _by(result.outputs["tsv"], "araE", "L-arabinose")
    assert row["direction"] == ti.DIRECTION_IMPORT
    assert row["status"] == ti.STATUS_IMPORT
    assert row["claim_level"] == ti.CLAIM_LEVEL == "soft_inference"
    assert row["protein_id"] == "p_araE"
    assert row["transporter_family"] == "mfs"
    assert float(row["score"]) == 1.0
    assert "transportador_detectado" in row["reasons"]
    assert "enzima_catabolica_consume" in row["reasons"]
    assert "sin_ruta_biosintetica_observada" in row["reasons"]
    assert "contexto_operon" in row["reasons"]
    assert "transport_reviewed" not in row["status"]
    assert "transport_reviewed" not in row["claim_level"]
    for needle in (
            "components=transportador:0.30",
            "enzima_catabolica_consume:0.25",
            "sin_ruta_biosintetica:0.10",
            "contexto_operon:0.10",
            "claim=soft_inference"):
        assert needle in row["evidence"], needle
    assert "genes.tsv" in row["source"]
    assert "reaction_metabolite.tsv" in row["source"]
    assert "operon_genes.tsv" in row["source"]


def test_biosynthesis_removes_absence_evidence(tmp_path: Path):
    reactions = REACTIONS + (
        "g1\taraA\tp_araA\t5.3.1.4\tRHEA:1\tL-arabinose\tproduct\n")
    root, out = _make_data(tmp_path, reactions=reactions)
    result = _run(root, out)
    assert result.ok, result.error
    row = _by(result.outputs["tsv"], "araE", "L-arabinose")
    assert row["status"] == ti.STATUS_IMPORT
    # El consumo catabólico sigue bastando para proponer importe, pero ya no
    # se suma la ausencia de biosíntesis.
    assert "sin_ruta_biosintetica_observada" not in row["reasons"]
    assert "sin_ruta_biosintetica:" not in row["evidence"]
    assert float(row["score"]) == 0.9
    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["n_import"] == 1


# ---------------------------------------------------------------------------
# Exporte
# ---------------------------------------------------------------------------
def test_efflux_pump_is_export_candidate(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    row = _by(result.outputs["tsv"], "tetA", "tetracycline")
    assert row["direction"] == ti.DIRECTION_EXPORT
    assert row["status"] == ti.STATUS_EXPORT
    assert row["transporter_family"] == "efflux"
    assert "bomba_exporte" in row["reasons"]
    assert "metabolito_en_producto" in row["reasons"]
    assert float(row["score"]) == 0.65
    assert row["claim_level"] == "soft_inference"
    assert not any(other["direction"] == ti.DIRECTION_IMPORT
                   for other in _rows(result.outputs["tsv"])
                   if other["gene"] == "tetA")


# ---------------------------------------------------------------------------
# No invención: sin transportador / sin metabolito
# ---------------------------------------------------------------------------
def test_without_transporter_is_not_checked(tmp_path: Path):
    genes = GENES_HEADER + ENZYME_GENE + ORPHAN_GENE
    operons = (
        "operon_id\tposition\tgene_id\tgene_name\n"
        "g1:opA\t1\tp_araA\taraA\n"
        "g1:opX\t1\tp_orfX\torfX\n"
    )
    root, out = _make_data(tmp_path, genes=genes, operons=operons)
    result = _run(root, out)
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    assert rows
    orphan = [row for row in rows if row["metabolite"] == "L-arabinose"]
    assert len(orphan) == 1
    row = orphan[0]
    assert row["status"] == ti.STATUS_NOT_CHECKED
    assert row["direction"] == ti.DIRECTION_UNKNOWN
    assert row["gene"] == "" and row["protein_id"] == ""
    assert row["transporter_family"] == ""
    assert "sin_transportador" in row["reasons"]
    assert float(row["score"]) < 0.5
    assert row["claim_level"] == "soft_inference"
    assert all(other["gene"] != "araE" for other in rows)


def test_without_metabolite_does_not_emit_empty_rows(tmp_path: Path):
    genes = (
        GENES_HEADER +
        "g1\tp_np\tb9\tnpX\tMFS transporter\t\tP9\n"
    )
    root, out = _make_data(tmp_path, genes=genes, operons=None,
                           reactions=None, chebi=None)
    result = _run(root, out)
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    assert rows == []
    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["n_transporters"] == 1
    assert summary["counts"]["n_transporters_without_metabolite"] == 1
    assert summary["counts"]["n_rows"] == 0
    assert any("no tienen metabolito candidato" in warning
               for warning in summary["warnings"])
    assert any("no se emiten filas vacías" in warning
               for warning in summary["warnings"])


# ---------------------------------------------------------------------------
# Score, evidencia y resumen
# ---------------------------------------------------------------------------
def test_score_is_bounded_and_evidence_lists_components(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    assert rows
    for row in rows:
        score = float(row["score"])
        assert 0.0 <= score <= 1.0
        assert row["claim_level"] == "soft_inference"
        assert row["status"] != "transport_reviewed"
        assert "score=" in row["evidence"]
        assert "components=" in row["evidence"]
        assert "claim=soft_inference" in row["evidence"]
    import_row = _by(result.outputs["tsv"], "araE", "L-arabinose")
    components = import_row["evidence"].split("components=", 1)[1].split(
        ";", 1)[0]
    total = sum(float(part.rsplit(":", 1)[1])
                for part in components.split(","))
    assert round(total, 3) == float(import_row["score"])


def test_summary_declares_partial_benchmark_and_soft_claim(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["module"] == "transport_inference"
    assert summary["claim_level"] == "soft_inference"
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] == "no_gold"
    assert summary["counts"]["n_transport_reviewed"] == 0
    assert summary["counts"]["n_soft_inference"] == summary["counts"]["n_rows"]
    assert summary["inputs"]["genes"]["present"] is True


# ---------------------------------------------------------------------------
# Entradas opcionales
# ---------------------------------------------------------------------------
def test_functional_annotation_can_detect_transporter(tmp_path: Path):
    genes = (
        GENES_HEADER +
        "g1\tp_araE\tb1\taraE\thypothetical protein\t\tP1\n" +
        ENZYME_GENE + EXPORT_GENE + ORPHAN_GENE
    )
    functional = (
        "p_araE\tsp|P1|ARA1_ECOLI\t90.0\t400\t10\t0\t1\t400\t1\t400\t"
        "1e-100\t500\tsp|P1|ARA1_ECOLI L-arabinose MFS transporter\n"
    )
    root, out = _make_data(tmp_path, genes=genes, functional=functional)
    result = _run(root, out)
    assert result.ok, result.error
    row = _by(result.outputs["tsv"], "araE", "L-arabinose")
    assert row["status"] == ti.STATUS_IMPORT
    assert row["transporter_family"] == "mfs"


def test_effector_context_is_candidate_without_extra_score(tmp_path: Path):
    chebi = CHEBI + "CHEBI:3\tD-xylose\n"
    effectors = (
        "genome\ttf\teffector\teffector_type\tsign\tstatus\tclaim_level\n"
        "g1\tAraC\tD-xylose\tcondition\t+\tconsensus\tcurated_reference\n"
    )
    regulatory = (
        "source\ttarget\tsource_type\ttarget_type\n"
        "tf:AraC\toperon:g1:opA\ttf\toperon\n"
    )
    root, out = _make_data(tmp_path, chebi=chebi, effectors=effectors,
                           regulatory=regulatory)
    result = _run(root, out)
    assert result.ok, result.error
    row = _by(result.outputs["tsv"], "araE", "D-xylose")
    assert row["status"] == ti.STATUS_TRANSPORT
    assert row["direction"] == ti.DIRECTION_UNKNOWN
    assert "efector_consenso" in row["reasons"]
    # El efector descubre el candidato, pero no suma un sexto componente.
    assert "efector" not in row["evidence"].split("components=", 1)[1].split(
        ";", 1)[0]
    assert float(row["score"]) == 0.5


# ---------------------------------------------------------------------------
# Opciones, truncamiento y errores
# ---------------------------------------------------------------------------
def test_include_not_checked_can_be_disabled(tmp_path: Path):
    genes = GENES_HEADER + ENZYME_GENE + ORPHAN_GENE
    operons = (
        "operon_id\tposition\tgene_id\tgene_name\n"
        "g1:opA\t1\tp_araA\taraA\n"
    )
    root, out = _make_data(tmp_path, genes=genes, operons=operons)
    result = _run(root, out, include_not_checked=False)
    assert result.ok, result.error
    assert _rows(result.outputs["tsv"]) == []
    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["n_rows"] == 0


def test_max_rows_truncates_and_summary_declares_it(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out, max_rows=1)
    assert result.ok, result.error
    assert len(_rows(result.outputs["tsv"])) == 1
    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["truncated"] > 0
    assert any("truncada" in warning for warning in summary["warnings"])


def test_missing_genes_is_explicit_error(tmp_path: Path):
    root, out = _make_data(tmp_path)
    (root / "regulation" / GENOME / "genes.tsv").unlink()
    result = _run(root, out)
    assert result.ok is False
    assert "genes.tsv" in (result.error or "")


def test_max_not_checked_zero_suppresses_orphans(tmp_path: Path):
    genes = GENES_HEADER + ENZYME_GENE + ORPHAN_GENE
    operons = (
        "operon_id\tposition\tgene_id\tgene_name\n"
        "g1:opA\t1\tp_araA\taraA\n"
    )
    root, out = _make_data(tmp_path, genes=genes, operons=operons)
    result = _run(root, out, max_not_checked=0)
    assert result.ok, result.error
    assert _rows(result.outputs["tsv"]) == []
    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["n_orphans"] == 0
    assert summary["counts"]["n_orphans_pool"] > 0
    assert any("max_not_checked" in warning
               for warning in summary["warnings"])


def test_global_consume_without_operon_is_not_checked(tmp_path: Path):
    genes = GENES_HEADER + ENZYME_GENE + ORPHAN_GENE
    root, out = _make_data(tmp_path, genes=genes, operons=None)
    result = _run(root, out)
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    row = next(row for row in rows
               if row["metabolite"] == "L-arabinose")
    assert row["status"] == ti.STATUS_NOT_CHECKED
    assert row["gene"] == ""
    assert "contexto_operon" not in row["reasons"]
    assert float(row["score"]) == 0.35
    assert "operon_genes.tsv" not in row["source"]
