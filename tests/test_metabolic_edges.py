"""Pruebas sintéticas de ``metabolic_edges`` (sin red ni datos reales).

Cubren el contrato, la regla producto=edge / sustrato=consume, la elección de
dirección, la exclusión de reacciones de transporte, la ausencia de reacciones
inventadas y la reutilización en modo catálogo.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.metabolic_edges import module as me

GENOME = "g1"

PARTICIPANTS = (
    "# RHEA_ID\tDIRECTION_TYPE\tROLE\tCHEBI_ID\tTRANSPORT\tMASTER_ID\n"
    "100\tUN\tproducts\tCHEBI:1\tfalse\t100\n"
    "100\tUN\tsubstrates\tCHEBI:2\tfalse\t100\n"
    "100\tLR\tproducts\tCHEBI:9\tfalse\t100\n"
    "200\tUN\tproducts\tCHEBI:3\ttrue\t200\n"
    "200\tUN\tsubstrates\tCHEBI:4\ttrue\t200\n"
)

EQUATIONS = (
    "# RHEA_ID\tDIRECTION_TYPE\tEQUATION\n"
    "100\tUN\tA = B\n"
    "200\tUN\tC = D\n"
)

RHEA2EC = (
    "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
    "100\tUN\t100\t1.1.1.1\n"
    "200\tUN\t200\t2.2.2.2\n"
    "300\tUN\t300\t3.3.3.3\n"
)

RHEA2UNIPROT = (
    "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
    "100\tUN\t100\tP1\n"
    "200\tUN\t200\tP2\n"
)

CHEBI_NAMES = (
    "CHEBI:1\tproductA\n"
    "CHEBI:2\tsubstrateA\n"
    "CHEBI:3\ttransportedProduct\n"
    "CHEBI:4\ttransportedSubstrate\n"
    "CHEBI:9\tstereoDuplicate\n"
)

GENES = (
    "genome\tgene_id\tlocus_tag\tgene_name\tproduct\tec\tacc\tstatus\t"
    "confidence\n"
    "g1\tp1\tb1\tgA\tenzyme A\t1.1.1.1\tP1\tvalidated\thigh\n"
    "g1\tp2\tb2\tgB\tenzyme B\t2.2.2.2\tP2\tvalidated\thigh\n"
    "g1\tp3\tb3\tgC\tenzyme C\t9.9.9.9\t\tvalidated\thigh\n"
    "g1\tp4\tb4\tgD\tenzyme D\t3.3.3.3\t\tvalidated\thigh\n"
)


def _write(path: Path, content: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def _make_data(tmp_path: Path) -> Path:
    root = tmp_path / "data"
    rhea = root / "metabolism" / "tsv"
    _write(rhea / "rhea_participants.tsv", PARTICIPANTS)
    _write(rhea / "rhea_equations.tsv", EQUATIONS)
    _write(rhea / "rhea2ec.tsv", RHEA2EC)
    _write(rhea / "rhea2uniprot_sprot.tsv", RHEA2UNIPROT)
    _write(rhea / "chebiId_name.tsv", CHEBI_NAMES)
    _write(root / "regulation" / GENOME / "genes.tsv", GENES)
    return root


def _run(root: Path, out: Path, **overrides):
    mod = get("metabolic_edges")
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


def _out(tmp_path: Path, name: str = "reaction_metabolite.tsv") -> Path:
    return tmp_path / "out" / "metabolic_edges" / GENOME / name


# ---------------------------------------------------------------------------
# Contrato y registro
# ---------------------------------------------------------------------------
def test_module_contract_and_status(tmp_path: Path):
    mod = get("metabolic_edges")
    assert mod is not None
    assert mod.id == "metabolic_edges"
    assert mod.scope == "catalog_species"
    assert mod.modes == ("catalog", "species")
    assert mod.input_kind == "genome"
    assert mod.run_fn is not None and mod.status_fn is not None
    assert {option.key for option in mod.options} == {
        "mode", "include_substrates", "include_transport_reactions",
        "use_equations", "max_rows"}

    root = _make_data(tmp_path)
    status = mod.status(root)
    assert status.available, status.reasons
    assert status.detail["n_genomes_with_genes"] == 1
    assert status.detail["rhea_participants"] is True
    assert status.detail["rhea2ec"] is True


def test_output_columns_are_exact():
    assert me.OUTPUT_COLUMNS == (
        "genome", "gene", "protein_id", "ec", "rhea_id", "reaction_id",
        "direction", "metabolite", "role", "source", "evidence", "status",
    )


def test_selftest_is_synthetic_and_ok():
    mod = get("metabolic_edges")
    assert mod is not None
    message = mod.selftest()
    assert "OK" in message
    assert "sin red" in message


# ---------------------------------------------------------------------------
# Producto vs sustrato
# ---------------------------------------------------------------------------
def test_products_are_edges_and_substrates_are_consume(tmp_path: Path):
    root = _make_data(tmp_path)
    result = _run(root, tmp_path / "out")
    assert result.ok, result.error
    assert result.outputs["tsv"].exists()
    assert result.outputs["summary"].exists()
    assert _header(result.outputs["tsv"]) == me.OUTPUT_COLUMNS

    rows = _rows(result.outputs["tsv"])
    products = [row for row in rows if row["role"] == "product"]
    consume = [row for row in rows if row["role"] == "consume"]
    assert products and consume

    for row in products:
        assert row["status"] in {me.STATUS_EDGE, me.STATUS_TRANSPORT_REACTION}
        assert row["rhea_id"] == row["reaction_id"]
        assert row["reaction_id"].startswith("RHEA:")
        assert row["evidence"].count("role=products") == 1
    for row in consume:
        assert row["status"] == me.STATUS_CONSUME
        assert row["role"] == "consume"

    # productA es el único producto no-transporte de la reacción 100.
    product_a = [row for row in products
                 if row["metabolite"] == "productA"]
    assert len(product_a) == 1
    row = product_a[0]
    assert row["gene"] == "gA"
    assert row["protein_id"] == "p1"
    assert row["ec"] == "1.1.1.1"
    assert row["rhea_id"] == "RHEA:100"
    assert row["reaction_id"] == "RHEA:100"
    assert row["direction"] == "UN"
    assert row["status"] == me.STATUS_EDGE
    assert "equation=A = B" in row["evidence"]
    assert "rhea_participants.tsv" in row["source"]
    assert "genes.tsv" in row["source"]

    substrate_a = [row for row in consume
                   if row["metabolite"] == "substrateA"]
    assert len(substrate_a) == 1
    assert substrate_a[0]["status"] == me.STATUS_CONSUME


def test_only_products_generate_reaction_metabolite(tmp_path: Path):
    root = _make_data(tmp_path)
    result = _run(root, tmp_path / "out")
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    edges = [row for row in rows if row["status"] == me.STATUS_EDGE]
    assert {row["metabolite"] for row in edges} == {"productA"}
    assert "substrateA" not in {row["metabolite"] for row in edges}


# ---------------------------------------------------------------------------
# Dirección, transporte y no invención
# ---------------------------------------------------------------------------
def test_direction_prefers_un_and_ignores_other_variants(tmp_path: Path):
    root = _make_data(tmp_path)
    result = _run(root, tmp_path / "out")
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    assert {row["direction"] for row in rows} == {"UN"}
    # La variante LR declaraba otro producto; no debe aparecer.
    assert "stereoDuplicate" not in {row["metabolite"] for row in rows}


def test_transport_reaction_is_not_biosynthesis(tmp_path: Path):
    root = _make_data(tmp_path)
    result = _run(root, tmp_path / "out")
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    transported = [row for row in rows
                   if row["metabolite"] == "transportedProduct"]
    assert len(transported) == 1
    assert transported[0]["role"] == "product"
    assert transported[0]["status"] == me.STATUS_TRANSPORT_REACTION
    assert "transport=true" in transported[0]["evidence"]
    # No cuenta como arista de biosíntesis.
    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["n_edges"] == 1
    assert summary["counts"]["n_transport_reactions"] == 1

    without_transport = _run(root, tmp_path / "out_no_transport",
                             include_transport_reactions=False)
    assert without_transport.ok, without_transport.error
    assert "transportedProduct" not in {
        row["metabolite"] for row in _rows(without_transport.outputs["tsv"])}


def test_no_invented_reactions_without_rhea(tmp_path: Path):
    root = _make_data(tmp_path)
    result = _run(root, tmp_path / "out")
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    # gC tiene EC sin Rhea y gD apunta a un master sin participantes.
    assert not any(row["gene"] in {"gC", "gD"} for row in rows)
    assert not any(row["reaction_id"] in {"RHEA:300"} for row in rows)

    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["n_ec_without_rhea"] == 1
    assert summary["counts"]["n_masters_without_participants"] == 1
    assert summary["counts"]["n_genes_without_rhea"] == 2
    assert summary["benchmark"]["gold"] == "no_gold"
    assert summary["benchmark"]["status"] == "partial"


def test_all_genes_are_indexed_not_only_operon(tmp_path: Path):
    root = _make_data(tmp_path)
    # No existe operon_genes.tsv: la fuente global debe bastar.
    assert not (root / "regulation" / GENOME / "operon_genes.tsv").exists()
    result = _run(root, tmp_path / "out")
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    assert {"gA", "gB"} <= {row["gene"] for row in rows}
    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["n_genes"] == 4
    assert summary["counts"]["n_genes_with_reaction"] == 2


def test_include_substrates_can_be_disabled(tmp_path: Path):
    root = _make_data(tmp_path)
    result = _run(root, tmp_path / "out", include_substrates=False)
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    assert rows
    assert {row["role"] for row in rows} == {"product"}
    assert all(row["status"] != me.STATUS_CONSUME for row in rows)


# ---------------------------------------------------------------------------
# Reutilización, errores y truncamiento
# ---------------------------------------------------------------------------
def test_catalog_mode_reuses_output_without_recomputing(tmp_path: Path):
    root = _make_data(tmp_path)
    first = _run(root, tmp_path / "out")
    assert first.ok, first.error
    original = first.outputs["tsv"].read_text(encoding="utf-8")

    # Se rompe la entrada: el modo catálogo no debe necesitarla.
    (root / "regulation" / GENOME / "genes.tsv").unlink()
    second = _run(root, tmp_path / "out", mode="catalog")
    assert second.ok, second.error
    assert second.outputs["tsv"].read_text(encoding="utf-8") == original
    assert second.metrics["mode"] == "catalog"
    assert any("reutiliza" in warning.lower()
               for warning in second.warnings)


def test_catalog_mode_without_output_is_explicit_error(tmp_path: Path):
    root = _make_data(tmp_path)
    result = _run(root, tmp_path / "out", mode="catalog")
    assert result.ok is False
    assert "salida previa" in (result.error or "")


def test_missing_genes_is_explicit_error(tmp_path: Path):
    root = _make_data(tmp_path)
    (root / "regulation" / GENOME / "genes.tsv").unlink()
    result = _run(root, tmp_path / "out")
    assert result.ok is False
    assert "genes.tsv" in (result.error or "")


def test_max_rows_truncates_and_summary_declares_it(tmp_path: Path):
    root = _make_data(tmp_path)
    result = _run(root, tmp_path / "out", max_rows=1)
    assert result.ok, result.error
    assert len(_rows(result.outputs["tsv"])) == 1
    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["truncated"] >= 1
    assert any("truncada" in warning for warning in result.warnings)
