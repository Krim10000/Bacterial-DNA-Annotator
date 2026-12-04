"""Pruebas sintéticas de ``transport_edges`` (sin red ni datos reales).

Cubren el contrato, la regla T1=import / T2=revisión, la evidencia negativa,
el estado not_checked, el mapeo local por accesión, la exclusión de genomas
ajenos y la reutilización en modo catálogo.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.transport_edges import module as te

GENOME = "g1"

GENES = (
    "genome\tgene_id\tlocus_tag\tgene_name\tproduct\tec\tacc\n"
    "g1\tp1\tb1\tgA\ttransporter A\t\tP12345\n"
    "g1\tp2\tb2\tgB\ttransporter B\t\tP23456\n"
    "g1\tp3\tb3\tgC\ttransporter C\t\tP34567\n"
)

TRANSPORT_EVIDENCE = (
    "genome\tgap\tchebi\ttransport_rhea\ttransporter_acc\tquery\tpident\t"
    "qcov\tevalue\tdescription\ttier\n"
    "g1\tmetX\tCHEBI:1\tRHEA:5\tP12345\tq1\t90.0\t0.90\t1e-30\t"
    "transporter A\tt1_bacterial\n"
    "g1\tmetY\tCHEBI:2\tRHEA:6\tP23456\tq2\t40.0\t0.80\t1e-20\t"
    "review hit\tt1_review\n"
    "g1\tmetZ\tCHEBI:3\tRHEA:7\t\tq3\t35.0\t0.80\t1e-20\t"
    "sin transportador\tt1_review\n"
    "g1\tmetR\tCHEBI:6\tRHEA:10\t\tq5\t30.0\t0.70\t1e-10\t"
    "reacción sin homólogo\ttransport_reaction_only\n"
    "g2\tmetOther\tCHEBI:10\tRHEA:9\tP99999\tq4\t99.0\t1.00\t1e-50\t"
    "otro genoma\tt1_bacterial\n"
)

TRANSPORT_AUDIT = (
    "genome\tgap\tchebi\ttransport_status\tn_rhea\tn_hits\ttransport_note\n"
    "g1\tmetN\tCHEBI:4\tno_transport\t0\t0\t\n"
    "g2\tmetOther\tCHEBI:10\ttransport_reaction_only\t1\t1\t\n"
)

TRANSPORT_AUDIT2 = (
    "genome\tgap\tchebi\ttransport_status\tn_hits\n"
    "g1\tmetR\tCHEBI:6\ttransport_reaction_only\t1\n"
)

CHEBI_NAMES = (
    "CHEBI:1\tmetX\n"
    "CHEBI:2\tmetY\n"
    "CHEBI:3\tmetZ\n"
    "CHEBI:4\tmetN\n"
    "CHEBI:5\tmetW\n"
    "CHEBI:6\tmetR\n"
)

CHEBI_TRANSPORT = (
    "chebi\trhea\n"
    "CHEBI:1\t5\n"
    "CHEBI:5\t8\n"
)

RHEA2ACC = (
    "rhea\tacc\tsuperkingdom\torganism\n"
    "5\tP12345\tBacteria\tEscherichia coli\n"
    "6\tP23456\tBacteria\tEscherichia coli\n"
    "7\tP34567\tBacteria\tEscherichia coli\n"
    "8\tP88888\tBacteria\tOtra especie\n"
)

EFFECTORS = (
    "genome\ttf\teffector\teffector_type\tstatus\tsign\tevidence\n"
    "g1\ttfA\tmetX\timport\tconsensus\t+\tedge-tfA\n"
    "g1\ttfB\tmetY\timport\tconsensus\t+\tedge-tfB\n"
    "g1\ttfC\tmetZ\timport\tconsensus\t+\tedge-tfC\n"
    "g1\ttfD\tmetN\timport\tconsensus\t-\tedge-tfD\n"
    "g1\ttfE\tmetW\timport\tconsensus\t+\tedge-tfE\n"
    "g1\ttfF\tOxygen\tcondition\tconsensus\t-\tedge-tfF\n"
    "g1\ttfG\tmetQ\timport\tconsensus\t+\tedge-tfG\n"
    "g1\ttfH\tmetX\tmetabolite\tconsensus\t+\tedge-tfH\n"
)


def _write(path: Path, content: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def _make_data(tmp_path: Path, *, with_effectors: bool = True) -> tuple[Path, Path]:
    root = tmp_path / "data"
    out = tmp_path / "out"
    _write(root / "metabolism" / "transport_evidence.tsv",
           TRANSPORT_EVIDENCE)
    _write(root / "metabolism" / "transport_audit.tsv", TRANSPORT_AUDIT)
    _write(root / "metabolism" / "transport_audit2.tsv", TRANSPORT_AUDIT2)
    _write(root / "metabolism" / "tsv" / "chebiId_name.tsv", CHEBI_NAMES)
    ref = root / "metabolism" / "transport_t1" / "ref"
    _write(ref / "chebi_transport_rhea.tsv", CHEBI_TRANSPORT)
    _write(ref / "rhea2acc_transport.tsv", RHEA2ACC)
    _write(root / "regulation" / GENOME / "genes.tsv", GENES)
    if with_effectors:
        _write(out / "effector_consensus" / GENOME /
               "tf_effector_edges.tsv", EFFECTORS)
    return root, out


def _run(root: Path, out: Path, **overrides):
    mod = get("transport_edges")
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


def _out(tmp_path: Path, name: str = "transport_edges.tsv") -> Path:
    return tmp_path / "out" / "transport_edges" / GENOME / name


def _by_metabolite(rows: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    return {row["metabolite"]: row for row in rows}


# ---------------------------------------------------------------------------
# Contrato y registro
# ---------------------------------------------------------------------------
def test_module_contract_and_status(tmp_path: Path):
    mod = get("transport_edges")
    assert mod is not None
    assert mod.id == "transport_edges"
    assert mod.scope == "catalog_species"
    assert mod.modes == ("catalog", "species")
    assert mod.input_kind == "genome"
    assert mod.run_fn is not None and mod.status_fn is not None
    assert {option.key for option in mod.options} == {
        "mode", "include_negative", "include_not_checked",
        "include_condition", "max_rows"}

    root, _out_dir = _make_data(tmp_path)
    status = mod.status(root)
    assert status.available, status.reasons
    assert status.detail["n_transport_tables"] >= 3
    assert status.detail["n_genomes_with_genes"] == 1


def test_output_columns_are_exact():
    assert te.OUTPUT_COLUMNS == (
        "genome", "gene", "protein_id", "metabolite", "direction",
        "transporter", "rhea_id", "source", "evidence", "status",
    )


def test_selftest_is_synthetic_and_ok():
    mod = get("transport_edges")
    assert mod is not None
    message = mod.selftest()
    assert "OK" in message
    assert "sin red" in message


# ---------------------------------------------------------------------------
# T1, revisión, T2 y negativos
# ---------------------------------------------------------------------------
def test_t1_bacterial_becomes_import_with_local_gene(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    assert result.outputs["tsv"].exists()
    assert result.outputs["summary"].exists()
    assert _header(result.outputs["tsv"]) == te.OUTPUT_COLUMNS

    rows = _by_metabolite(_rows(result.outputs["tsv"]))
    row = rows["metX"]
    assert row["status"] == te.STATUS_REVIEWED
    assert row["direction"] == "import"
    assert row["gene"] == "gA"
    assert row["protein_id"] == "p1"
    assert row["transporter"] == "P12345"
    assert row["rhea_id"] == "RHEA:5"
    assert "transport_evidence.tsv" in row["source"]
    assert "genes.tsv" in row["source"]
    assert "tier=t1_bacterial" in row["evidence"]
    assert "local_gene=gA" in row["evidence"]


def test_t1_review_is_not_published_as_import(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    rows = _by_metabolite(_rows(result.outputs["tsv"]))
    for name in ("metY", "metZ"):
        assert rows[name]["status"] == te.STATUS_REVIEW
        assert rows[name]["direction"] == "transport"
        assert rows[name]["direction"] != "import"
    assert rows["metY"]["gene"] == "gB"
    # metZ no traía transportador en la tabla; se resolvió por Rhea→accesión.
    assert rows["metZ"]["gene"] == "gC"
    assert rows["metZ"]["transporter"] == "P34567"


def test_t2_is_reaction_only_and_negative_is_preserved(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    rows = _by_metabolite(_rows(result.outputs["tsv"]))

    assert rows["metR"]["status"] == te.STATUS_REACTION_ONLY
    assert rows["metR"]["direction"] == "transport"
    assert rows["metR"]["gene"] == ""
    assert rows["metR"]["rhea_id"] == "RHEA:10"

    assert rows["metN"]["status"] == te.STATUS_NO_TRANSPORT
    assert rows["metN"]["direction"] == "unknown"
    assert rows["metN"]["transporter"] == ""


def test_global_chebi_transport_is_reaction_only_without_local_acc(
        tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    rows = _by_metabolite(_rows(result.outputs["tsv"]))
    row = rows["metW"]
    assert row["status"] == te.STATUS_REACTION_ONLY
    assert row["rhea_id"] == "RHEA:8"
    assert row["gene"] == ""
    assert row["protein_id"] == ""
    assert "chebi_transport_rhea.tsv" in row["source"]


# ---------------------------------------------------------------------------
# Not checked, condición y no invención
# ---------------------------------------------------------------------------
def test_missing_evidence_is_not_checked_not_invented(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    rows = _by_metabolite(_rows(result.outputs["tsv"]))

    assert rows["metQ"]["status"] == te.STATUS_NOT_CHECKED
    assert rows["metQ"]["direction"] == "unknown"
    assert rows["metQ"]["transporter"] == ""
    assert "transport=not_checked" in rows["metQ"]["evidence"]

    # condition no es un importe: se publica con dirección condition y estado
    # not_checked porque la tabla de transporte no lo cubre.
    assert rows["Oxygen"]["status"] == te.STATUS_NOT_CHECKED
    assert rows["Oxygen"]["direction"] == "condition"
    assert rows["Oxygen"]["transporter"] == ""

    # El tipo metabolite no se trata como transporte.
    assert "metX" in rows
    assert rows["metX"]["status"] == te.STATUS_REVIEWED


def test_foreign_genome_rows_are_ignored(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    assert "metOther" not in {row["metabolite"] for row in rows}
    assert {row["genome"] for row in rows} == {GENOME}


def test_every_non_checked_row_declares_source_or_evidence(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    assert rows
    for row in rows:
        assert row["source"], row
        assert row["status"] in {
            te.STATUS_REVIEWED, te.STATUS_REVIEW, te.STATUS_REACTION_ONLY,
            te.STATUS_NO_TRANSPORT, te.STATUS_NOT_CHECKED}
        if row["status"] == te.STATUS_NOT_CHECKED:
            assert "not_checked" in row["evidence"]
        else:
            assert row["evidence"]


def test_include_flags_can_suppress_negative_or_not_checked(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out, include_negative=False,
                  include_not_checked=False, include_condition=False)
    assert result.ok, result.error
    rows = _rows(result.outputs["tsv"])
    assert rows
    assert all(row["status"] in {
        te.STATUS_REVIEWED, te.STATUS_REVIEW, te.STATUS_REACTION_ONLY}
        for row in rows)
    assert "metN" not in {row["metabolite"] for row in rows}
    assert "metQ" not in {row["metabolite"] for row in rows}
    assert "Oxygen" not in {row["metabolite"] for row in rows}


# ---------------------------------------------------------------------------
# Reutilización, ausencia de consenso y errores
# ---------------------------------------------------------------------------
def test_catalog_mode_reuses_output_without_recomputing(tmp_path: Path):
    root, out = _make_data(tmp_path)
    first = _run(root, out)
    assert first.ok, first.error
    original = first.outputs["tsv"].read_text(encoding="utf-8")

    (root / "metabolism" / "transport_evidence.tsv").unlink()
    second = _run(root, out, mode="catalog")
    assert second.ok, second.error
    assert second.outputs["tsv"].read_text(encoding="utf-8") == original
    assert second.metrics["mode"] == "catalog"
    assert any("reutiliza" in warning.lower()
               for warning in second.warnings)


def test_catalog_mode_without_output_is_explicit_error(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out, mode="catalog")
    assert result.ok is False
    assert "salida previa" in (result.error or "")


def test_without_effectors_table_rows_still_work(tmp_path: Path):
    root, out = _make_data(tmp_path, with_effectors=False)
    result = _run(root, out)
    assert result.ok, result.error
    rows = _by_metabolite(_rows(result.outputs["tsv"]))
    assert rows["metX"]["status"] == te.STATUS_REVIEWED
    assert rows["metN"]["status"] == te.STATUS_NO_TRANSPORT
    assert "Oxygen" not in rows


def test_missing_genes_is_explicit_error(tmp_path: Path):
    root, out = _make_data(tmp_path)
    (root / "regulation" / GENOME / "genes.tsv").unlink()
    result = _run(root, out)
    assert result.ok is False
    assert "genes.tsv" in (result.error or "")


def test_max_rows_truncates_and_summary_declares_it(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out, max_rows=2)
    assert result.ok, result.error
    assert len(_rows(result.outputs["tsv"])) == 2
    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["truncated"] >= 1
    assert any("truncada" in warning for warning in result.warnings)


def test_summary_counts_and_benchmark(tmp_path: Path):
    root, out = _make_data(tmp_path)
    result = _run(root, out)
    assert result.ok, result.error
    summary = json.loads(
        result.outputs["summary"].read_text(encoding="utf-8"))
    counts = summary["counts"]
    assert counts["n_reviewed"] == 1
    assert counts["n_review"] == 2
    assert counts["n_reaction_only"] == 2
    assert counts["n_no_transport"] == 1
    assert counts["n_not_checked"] == 2
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] == "no_gold"
    assert summary["rules"]
    assert summary["limitations"]
