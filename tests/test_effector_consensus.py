"""Pruebas sintéticas de ``effector_consensus`` (sin red ni datos reales)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.effector_consensus.module import (
    CANONICAL_COLUMNS,
    CONFLICT_COLUMNS,
    OUTPUT_COLUMNS,
)


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _row(genome: str, tf: str, effector: str = "", **values: str) -> dict[str, str]:
    row = {column: "" for column in CANONICAL_COLUMNS}
    row.update({
        "genome": genome,
        "tf": tf,
        "reference_tf": values.pop("reference_tf", tf),
        "effector": effector,
        "effector_type": values.pop("effector_type", "metabolite"),
        "sign": values.pop("sign", ""),
        "source": values.pop("source", "synthetic"),
        "claim_level": values.pop("claim_level", ""),
        "status": values.pop("status", "candidate"),
        "n_sources": "1",
        "sources": values.pop("sources", "synthetic"),
        "conflict": values.pop("conflict", ""),
        "evidence": values.pop("evidence", "synthetic"),
    })
    row.update(values)
    return row


def _write_rows(path: Path, rows: list[dict[str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(CANONICAL_COLUMNS),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "")
                             for column in CANONICAL_COLUMNS})
    return path


def _dataset(tmp_path: Path) -> tuple[Path, Path]:
    out = tmp_path / "out"
    genome = "g1"
    curated = [
        _row("__catalog__", "T1", "A", sign="+", status="curated_reference",
             claim_level="curated_reference", source="PRODORIC"),
        _row("__catalog__", "T1", "A", sign="+", status="curated_reference",
             claim_level="curated_reference", source="PRODORIC"),
        _row("__catalog__", "T2", "B", sign="+", status="curated_reference",
             claim_level="curated_reference", source="PRODORIC"),
        _row("__catalog__", "T7", "E", sign="+", status="curated_reference",
             claim_level="curated_reference", source="PRODORIC"),
        _row(genome, "T3", "C", sign="+", status="curated_reference",
             claim_level="curated_reference", source="PRODORIC"),
        _row("other", "T9", "Z", sign="+", status="curated_reference",
             claim_level="curated_reference", source="PRODORIC"),
    ]
    orth = [
        _row(genome, "T1", "A", sign="+", status="transferred",
             claim_level="ortholog_candidate", source="PRODORIC",
             identity="98.0", coverage="0.95", evalue="1e-30"),
        _row(genome, "T1", "A", sign="+", status="transferred",
             claim_level="ortholog_candidate", source="PRODORIC"),
        _row(genome, "T2", "B", sign="+", status="transferred",
             claim_level="ortholog_candidate", source="PRODORIC"),
        _row(genome, "T5", "D", sign="-", status="transferred",
             claim_level="ortholog_candidate", source="PRODORIC"),
        _row(genome, "T7", "F", sign="-", status="transferred",
             claim_level="ortholog_candidate", source="PRODORIC"),
        _row(genome, "T8", "", status="not_checked",
             claim_level="ortholog_candidate", source="PRODORIC",
             evidence="match=none"),
    ]
    context = [
        _row(genome, "T1", "X", sign="unknown",
             status="context_candidate", claim_level="context_candidate",
             source="curated_pathways", sources="path1.tsv",
             evidence="operon_pathway"),
        _row(genome, "T2", "", status="no_data",
             claim_level="context_candidate", source="effector_context",
             evidence="sin_paso_curado"),
        _row(genome, "T4", "Y", sign="unknown",
             status="context_candidate", claim_level="context_candidate",
             source="curated_pathways", sources="path1.tsv",
             evidence="operon_pathway"),
        _row(genome, "T8", "", status="no_data",
             claim_level="context_candidate", source="effector_context",
             evidence="sin_paso_curado"),
    ]
    _write_rows(out / "effector_curated" / "effector_curated.tsv", curated)
    _write_rows(out / "effector_orthology" / genome /
                "tf_effector_orthology.tsv", orth)
    _write_rows(out / "effector_context" / genome /
                "tf_effector_context.tsv", context)
    _write(out / "effector_structure" / genome /
           "tf_effector_structure.tsv", "tf\teffector\nT1\tZ\n")
    return out, tmp_path / "data"


def _build(out: Path, data: Path, **config):
    mod = get("effector_consensus")
    assert mod is not None
    cfg = mod.defaults()
    cfg.update(config)
    ctx = RunContext(data_root=data, out_root=out, config=cfg)
    return mod.run(ctx, "g1")


# ---------------------------------------------------------------------------
# Contrato
# ---------------------------------------------------------------------------
def test_module_contract_and_status(tmp_path: Path):
    mod = get("effector_consensus")
    assert mod is not None
    assert mod.scope == "catalog_species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert {option.key for option in mod.options} == {
        "include_no_data", "strict_attributes"}
    status = mod.status(tmp_path)
    assert status.available
    assert isinstance(mod.selftest(), str)
    assert "effector_consensus" in mod.selftest()


# ---------------------------------------------------------------------------
# Prioridad, deduplicación y conflicto
# ---------------------------------------------------------------------------
def test_consensus_priority_and_sources(tmp_path: Path):
    out, data = _dataset(tmp_path)
    result = _build(out, data)
    assert result.ok, result.error
    rows = _read(result.outputs["edges"])
    conflicts = _read(result.outputs["conflicts"])

    with result.outputs["edges"].open(encoding="utf-8", newline="") as fh:
        header = next(csv.reader(fh, delimiter="\t"))
    assert tuple(header) == OUTPUT_COLUMNS
    assert tuple(header[:len(CANONICAL_COLUMNS)]) == CANONICAL_COLUMNS
    with result.outputs["conflicts"].open(encoding="utf-8", newline="") as fh:
        conflict_header = next(csv.reader(fh, delimiter="\t"))
    assert tuple(conflict_header) == CONFLICT_COLUMNS

    by_tf = {row["tf"]: row for row in rows}
    assert set(by_tf) == {"T1", "T2", "T3", "T4", "T5", "T7", "T8"}
    assert "T9" not in by_tf

    t1 = by_tf["T1"]
    assert t1["effector"] == "A"
    assert t1["claim_level"] == "curated_reference"
    assert t1["status"] == "conflict"
    assert t1["conflict"] == "yes"
    assert t1["n_sources"] == "2"
    assert t1["sources"] == "effector_curated;effector_orthology"
    assert "curated" in t1["evidence"]
    assert "ortholog" in t1["evidence"]

    t2 = by_tf["T2"]
    assert t2["effector"] == "B"
    assert t2["status"] == "consensus"
    assert t2["conflict"] == "no"
    assert t2["n_sources"] == "2"
    assert "effector_context" not in t2["sources"]

    t3 = by_tf["T3"]
    assert t3["effector"] == "C"
    assert t3["claim_level"] == "curated_reference"
    assert t3["status"] == "consensus"

    t4 = by_tf["T4"]
    assert t4["effector"] == "Y"
    assert t4["claim_level"] == "context_candidate"
    assert t4["status"] == "consensus"
    assert t4["sources"] == "effector_context"

    t5 = by_tf["T5"]
    assert t5["effector"] == "D"
    assert t5["claim_level"] == "ortholog_candidate"
    assert t5["status"] == "consensus"

    t7 = by_tf["T7"]
    assert t7["effector"] == "E"
    assert t7["claim_level"] == "curated_reference"
    assert t7["status"] == "conflict"
    assert t7["conflict"] == "yes"

    t8 = by_tf["T8"]
    assert t8["effector"] == ""
    assert t8["claim_level"] == ""
    assert t8["status"] == "not_checked"
    assert t8["n_sources"] == "2"
    assert t8["sources"] == "effector_orthology;effector_context"

    assert result.metrics["n_consensus"] == 4
    assert result.metrics["n_conflict"] == 2
    assert result.metrics["n_no_data"] == 0
    assert result.metrics["n_not_checked"] == 1
    assert result.metrics["n_conflict_records"] == 2

    t1_conflicts = [row for row in conflicts if row["tf"] == "T1"]
    assert len(t1_conflicts) == 1
    assert t1_conflicts[0]["chosen_effector"] == "A"
    assert t1_conflicts[0]["alternative_effector"] == "X"
    assert t1_conflicts[0]["conflict_type"] == "different_effector"
    assert t1_conflicts[0]["sources"] == "effector_context"
    assert "curated_pathways" in t1_conflicts[0]["source_labels"]

    t7_conflicts = [row for row in conflicts if row["tf"] == "T7"]
    assert len(t7_conflicts) == 1
    assert t7_conflicts[0]["alternative_effector"] == "F"
    assert t7_conflicts[0]["sources"] == "effector_orthology"

    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_tfs"] == 7
    assert summary["inputs"]["effector_curated"]["n_used"] == 4
    assert summary["inputs"]["effector_curated"]["n_catalog_linked"] == 4
    assert summary["inputs"]["effector_curated"]["n_other_genome"] == 1
    assert summary["structure_implemented"] is False
    assert summary["structure_input_present"] is True
    assert summary["by_claim_level"]["curated_reference"] == 4
    assert any("no está implementado" in warning
               for warning in summary["warnings"])
    assert summary["benchmark"]["status"] == "partial"


def test_duplicate_rows_do_not_inflate_n_sources(tmp_path: Path):
    out, data = _dataset(tmp_path)
    result = _build(out, data)
    rows = _read(result.outputs["edges"])
    t1 = next(row for row in rows if row["tf"] == "T1")
    assert t1["n_sources"] == "2"
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["inputs"]["effector_curated"]["n_used"] == 4
    assert summary["inputs"]["effector_orthology"]["n_used"] == 5


# ---------------------------------------------------------------------------
# Empate y conflictos de atributos
# ---------------------------------------------------------------------------
def test_tie_at_best_level_does_not_choose(tmp_path: Path):
    out = tmp_path / "out"
    curated = [
        _row("g1", "T1", "A", sign="+", status="curated_reference",
             claim_level="curated_reference", source="PRODORIC"),
        _row("g1", "T1", "B", sign="+", status="curated_reference",
             claim_level="curated_reference", source="PRODORIC"),
    ]
    _write_rows(out / "effector_curated" / "effector_curated.tsv", curated)
    result = _build(out, tmp_path / "data")
    assert result.ok, result.error
    rows = _read(result.outputs["edges"])
    assert len(rows) == 2
    assert {row["effector"] for row in rows} == {"A", "B"}
    assert all(row["status"] == "conflict" for row in rows)
    assert all(row["conflict"] == "yes" for row in rows)
    assert all(row["claim_level"] == "curated_reference" for row in rows)

    conflicts = _read(result.outputs["conflicts"])
    assert len(conflicts) == 2
    assert all(row["conflict_type"] == "tie_at_best_level" for row in conflicts)
    assert all(row["chosen_effector"] == "" for row in conflicts)
    assert {row["alternative_effector"] for row in conflicts} == {"A", "B"}


def test_attribute_conflict_can_be_relaxed(tmp_path: Path):
    out = tmp_path / "out"
    genome = "g1"
    curated = [_row("g1", "T1", "A", sign="+", status="curated_reference",
                    claim_level="curated_reference", source="PRODORIC")]
    orth = [_row(genome, "T1", "A", sign="-", status="transferred",
                 claim_level="ortholog_candidate", source="PRODORIC")]
    _write_rows(out / "effector_curated" / "effector_curated.tsv", curated)
    _write_rows(out / "effector_orthology" / genome /
                "tf_effector_orthology.tsv", orth)
    result = _build(out, tmp_path / "data")
    assert result.ok, result.error
    row = _read(result.outputs["edges"])[0]
    assert row["effector"] == "A"
    assert row["sign"] == "+"
    assert row["status"] == "conflict"
    assert row["conflict"] == "yes"
    conflicts = _read(result.outputs["conflicts"])
    assert len(conflicts) == 1
    assert conflicts[0]["conflict_type"] == "different_sign"

    relaxed = _build(out, tmp_path / "data", strict_attributes=False)
    assert relaxed.ok, relaxed.error
    row = _read(relaxed.outputs["edges"])[0]
    assert row["status"] == "consensus"
    assert row["conflict"] == "no"
    assert _read(relaxed.outputs["conflicts"]) == []


def test_without_any_source_is_an_error(tmp_path: Path):
    result = _build(tmp_path / "out", tmp_path / "data")
    assert not result.ok
    assert "No hay ninguna fuente de efectores" in (result.error or "")


def test_include_no_data_false_hides_state_rows(tmp_path: Path):
    out, data = _dataset(tmp_path)
    result = _build(out, data, include_no_data=False)
    assert result.ok, result.error
    rows = _read(result.outputs["edges"])
    assert all(row["effector"] for row in rows)
    assert "T8" not in {row["tf"] for row in rows}
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_no_data"] == 0
