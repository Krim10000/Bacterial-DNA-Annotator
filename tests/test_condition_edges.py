"""Pruebas sintéticas de ``condition_edges`` (sin red ni datos reales)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.condition_edges.module import (
    CLAIM_LEVEL,
    OUTPUT_COLUMNS,
    REFERENCE_COLUMNS,
    STATUS_CANDIDATE,
    STATUS_NOT_CHECKED,
    STATUS_REFERENCE,
    build,
)

GENOME = "g1"

TF_COLUMNS = ("genome", "gene", "protein_id", "tf_candidate", "status",
              "confidence")
GENE_COLUMNS = ("genome", "gene_id", "locus_tag", "gene_name", "product",
                "gene_type")
EFFECTOR_COLUMNS = ("genome", "tf", "effector", "effector_type", "condition",
                    "sign", "claim_level", "status", "source", "evidence")
TRANSPORT_COLUMNS = ("genome", "gene", "metabolite", "direction", "status",
                     "claim_level", "source", "evidence")


# ---------------------------------------------------------------------------
# Utilidades de dataset sintético
# ---------------------------------------------------------------------------
def _write(path: Path, columns: tuple[str, ...],
           rows: list[dict[str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})
    return path


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _header(path: Path) -> list[str]:
    with path.open(encoding="utf-8", newline="") as fh:
        return next(csv.reader(fh, delimiter="\t"), [])


def _reference(tf: str, condition: str, metabolite: str,
               effect: str = "activates", sign: str = "+",
               source: str = "synthetic", evidence: str | None = None
               ) -> dict[str, str]:
    return {
        "tf": tf,
        "condition": condition,
        "metabolite": metabolite,
        "effect": effect,
        "sign": sign,
        "source": source,
        "evidence": evidence or f"{tf} synthetic reference",
    }


def _tf(gene: str, flag: str = "yes", status: str = "candidate",
        confidence: str = "high") -> dict[str, str]:
    return {
        "genome": GENOME,
        "gene": gene,
        "protein_id": f"p_{gene}",
        "tf_candidate": flag,
        "status": status,
        "confidence": confidence,
    }


def _gene(name: str, locus: str | None = None) -> dict[str, str]:
    return {
        "genome": GENOME,
        "gene_id": f"p_{name}",
        "locus_tag": locus or f"b_{name}",
        "gene_name": name,
        "product": f"{name} product",
        "gene_type": "CDS",
    }


def _effector(tf: str, effector: str, sign: str, condition: str = "",
              claim: str = "curated_reference", status: str = "consensus",
              effector_type: str = "metabolite") -> dict[str, str]:
    return {
        "genome": GENOME,
        "tf": tf,
        "effector": effector,
        "effector_type": effector_type,
        "condition": condition,
        "sign": sign,
        "claim_level": claim,
        "status": status,
        "source": "synthetic",
        "evidence": "synthetic effector edge",
    }


def _default_references() -> list[dict[str, str]]:
    return [
        _reference("FNR", "anaerobiosis", "O2", "inhibits", "-"),
        _reference("Fur", "iron-replete", "Fe2+", "co_repressor", "+"),
        _reference("PerR", "H2O2 stress", "H2O2", "inactivates", "-"),
    ]


def _dataset(tmp_path: Path, *, references: list[dict[str, str]] | None = None,
             tfs: list[dict[str, str]] | None = None,
             genes: list[dict[str, str]] | None = None,
             effectors: list[dict[str, str]] | None = None,
             transport: list[dict[str, str]] | None = None,
             write_reference: bool = True) -> tuple[Path, Path]:
    data = tmp_path / "data"
    out = tmp_path / "out"
    if write_reference:
        _write(data / "regulatory" / "conditions" /
               "condition_sensor_map.tsv", REFERENCE_COLUMNS,
               references if references is not None else _default_references())
    _write(data / "regulation" / GENOME / "genes.tsv", GENE_COLUMNS,
           genes if genes is not None else
           [_gene("fnr"), _gene("fur"), _gene("perR")])
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", TF_COLUMNS,
           tfs if tfs is not None else
           [_tf("fnr"), _tf("fur"), _tf("perR")])
    if effectors is not None:
        _write(out / "effector_consensus" / GENOME / "tf_effector_edges.tsv",
               EFFECTOR_COLUMNS, effectors)
    if transport is not None:
        _write(out / "transport_inference" / GENOME /
               "transport_inference.tsv", TRANSPORT_COLUMNS, transport)
    return out, data


def _run(out: Path, data: Path, **config: object):
    module = get("condition_edges")
    assert module is not None, "condition_edges no está registrado"
    ctx = RunContext(data, out, {**module.defaults(), **config})
    return module.run(ctx, GENOME)


def _by_tf(rows: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    return {row["tf"]: row for row in rows}


# ---------------------------------------------------------------------------
# Contrato y tabla de referencia
# ---------------------------------------------------------------------------
def test_module_contract_and_status(tmp_path: Path):
    module = get("condition_edges")
    assert module is not None
    assert module.id == "condition_edges"
    assert module.docs == "modules/condition_edges/README.md"
    assert module.defaults() == {"include_candidates": True,
                                 "include_not_checked": True}

    out, data = _dataset(tmp_path)
    status = module.status(data)
    assert status.available is True

    result = _run(out, data)
    assert result.ok, result.error
    assert result.outputs["edges"].exists()
    assert result.outputs["summary"].exists()
    assert _header(result.outputs["edges"]) == list(OUTPUT_COLUMNS)
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["module"] == "condition_edges"
    assert summary["claim_level"] == CLAIM_LEVEL
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] is False
    assert summary["n_rows"] == result.metrics["n_rows"]


def test_status_without_reference_table_is_unavailable(tmp_path: Path):
    data = tmp_path / "data"
    data.mkdir(parents=True)
    module = get("condition_edges")
    assert module is not None
    status = module.status(data)
    assert status.available is False
    assert any("condition_sensor_map.tsv" in reason
               for reason in status.reasons)


# ---------------------------------------------------------------------------
# Casos sintéticos pedidos: FNR/O2, Fur/Fe, PerR/H2O2
# ---------------------------------------------------------------------------
def test_fnr_o2_reference(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[_reference("FNR", "anaerobiosis", "O2", "inhibits", "-")],
        tfs=[_tf("fnr")],
        genes=[_gene("fnr")],
        effectors=[_effector("FNR", "Oxygen", "-", condition="Oxygen",
                             effector_type="condition")],
    )
    result = _run(out, data)
    assert result.ok, result.error
    rows = _read(result.outputs["edges"])
    assert len(rows) == 1
    row = rows[0]
    assert row["genome"] == GENOME
    assert row["tf"] == "FNR"
    assert row["condition"] == "anaerobiosis"
    assert row["metabolite"] == "O2"
    assert row["effect"] == "inhibits"
    assert row["sign"] == "-"
    assert row["claim_level"] == CLAIM_LEVEL
    assert row["status"] == STATUS_REFERENCE
    assert "effector_consensus" in row["evidence"]
    assert "tf_candidates" in row["evidence"]


def test_fur_fe_reference(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[_reference("Fur", "iron-replete", "Fe2+",
                               "co_repressor", "+")],
        tfs=[_tf("fur")],
        genes=[_gene("fur")],
        effectors=[_effector("Fur", "Fe", "+")],
    )
    result = _run(out, data)
    assert result.ok, result.error
    row = _read(result.outputs["edges"])[0]
    assert row["tf"] == "Fur"
    assert row["metabolite"] == "Fe2+"
    assert row["sign"] == "+"
    assert row["status"] == STATUS_REFERENCE


def test_perr_h2o2_reference(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[_reference("PerR", "H2O2 stress", "H2O2",
                               "inactivates", "-")],
        tfs=[_tf("perR", confidence="high")],
        genes=[_gene("perR")],
        effectors=[_effector("PerR", "H2O2", "-")],
    )
    result = _run(out, data)
    assert result.ok, result.error
    row = _read(result.outputs["edges"])[0]
    assert row["tf"] == "PerR"
    assert row["metabolite"] == "H2O2"
    assert row["sign"] == "-"
    assert row["status"] == STATUS_REFERENCE


def test_perr_without_local_support_is_candidate(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[_reference("PerR", "H2O2 stress", "H2O2",
                               "inactivates", "-")],
        tfs=[_tf("perR")],
        genes=[_gene("perR")],
        effectors=[],
    )
    result = _run(out, data)
    assert result.ok, result.error
    row = _read(result.outputs["edges"])[0]
    assert row["status"] == STATUS_CANDIDATE
    assert row["claim_level"] == CLAIM_LEVEL
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_candidate"] == 1
    assert summary["n_reference"] == 0


def test_peroxide_alias_matches_hydrogen_peroxide(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[_reference("PerR", "H2O2 stress", "H2O2",
                               "inactivates", "-")],
        tfs=[_tf("perR")],
        genes=[_gene("perR")],
        effectors=[_effector("PerR", "Hydrogen peroxide", "-")],
    )
    result = _run(out, data)
    assert result.ok, result.error
    assert _read(result.outputs["edges"])[0]["status"] == STATUS_REFERENCE


# ---------------------------------------------------------------------------
# No inventar: TF ausente y tabla ausente
# ---------------------------------------------------------------------------
def test_absent_tf_is_not_emitted(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[
            _reference("FNR", "anaerobiosis", "O2", "inhibits", "-"),
            _reference("LasR", "C12-HSL quorum sensing", "C12-HSL"),
        ],
        tfs=[_tf("fnr")],
        genes=[_gene("fnr")],
        effectors=[_effector("FNR", "Oxygen", "-")],
    )
    result = _run(out, data)
    assert result.ok, result.error
    rows = _read(result.outputs["edges"])
    assert {row["tf"] for row in rows} == {"FNR"}
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["missing_pairs"] == ["LasR/C12-HSL quorum sensing"]
    assert any("no se emiten" in warning for warning in summary["warnings"])


def test_missing_reference_table_is_an_error(tmp_path: Path):
    out, data = _dataset(tmp_path, write_reference=False)
    with pytest.raises(FileNotFoundError, match="condition_sensor_map.tsv"):
        build(out, GENOME, data)
    result = _run(out, data)
    assert result.ok is False
    assert "condition_sensor_map.tsv" in (result.error or "")


def test_no_local_tf_leaves_empty_table(tmp_path: Path):
    out, data = _dataset(tmp_path, tfs=[], genes=[], effectors=[])
    result = _run(out, data)
    assert result.ok, result.error
    assert _read(result.outputs["edges"]) == []
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_rows"] == 0
    assert summary["n_tfs_present"] == 0
    assert len(summary["missing_pairs"]) == 3
    assert any("No se emitió ninguna fila" in warning
               for warning in summary["warnings"])


# ---------------------------------------------------------------------------
# Estados finos y opciones
# ---------------------------------------------------------------------------
def test_only_effector_edge_is_not_checked(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[_reference("VpsT", "high c-di-GMP", "c-di-GMP")],
        tfs=[],
        genes=[],
        effectors=[_effector("VpsT", "c-di-GMP", "+")],
    )
    result = _run(out, data)
    assert result.ok, result.error
    row = _read(result.outputs["edges"])[0]
    assert row["tf"] == "VpsT"
    assert row["status"] == STATUS_NOT_CHECKED
    assert "no se comprobó" in row["evidence"]


def test_not_candidate_tf_counts_as_not_checked(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[_reference("Fur", "iron-replete", "Fe2+",
                               "co_repressor", "+")],
        tfs=[_tf("fur", flag="no", status="not_candidate")],
        genes=[_gene("fur")],
        effectors=[_effector("Fur", "Fe", "+")],
    )
    result = _run(out, data)
    assert result.ok, result.error
    row = _read(result.outputs["edges"])[0]
    assert row["status"] == STATUS_NOT_CHECKED


def test_include_candidates_false_hides_candidates(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[
            _reference("FNR", "anaerobiosis", "O2", "inhibits", "-"),
            _reference("PerR", "H2O2 stress", "H2O2", "inactivates", "-"),
        ],
        tfs=[_tf("fnr"), _tf("perR")],
        genes=[_gene("fnr"), _gene("perR")],
        effectors=[_effector("FNR", "Oxygen", "-")],
    )
    result = _run(out, data, include_candidates=False)
    assert result.ok, result.error
    rows = _read(result.outputs["edges"])
    assert {row["tf"] for row in rows} == {"FNR"}
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert "PerR/H2O2 stress (candidate)" in summary["skipped_pairs"]


def test_include_not_checked_false_hides_not_checked(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[_reference("VpsT", "high c-di-GMP", "c-di-GMP")],
        tfs=[],
        genes=[],
        effectors=[_effector("VpsT", "c-di-GMP", "+")],
    )
    result = _run(out, data, include_not_checked=False)
    assert result.ok, result.error
    assert _read(result.outputs["edges"]) == []
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert "VpsT/high c-di-GMP (not_checked)" in summary["skipped_pairs"]


# ---------------------------------------------------------------------------
# Transporte opcional, duplicados y alias
# ---------------------------------------------------------------------------
def test_transport_inference_adds_evidence_without_upgrading(tmp_path: Path):
    transport = [{
        "genome": GENOME,
        "gene": "cyoB",
        "metabolite": "O2",
        "direction": "import",
        "status": "not_checked",
        "claim_level": "soft_inference",
        "source": "synthetic",
        "evidence": "synthetic transport",
    }]
    out, data = _dataset(
        tmp_path,
        references=[_reference("FNR", "anaerobiosis", "O2",
                               "inhibits", "-")],
        tfs=[_tf("fnr")],
        genes=[_gene("fnr")],
        effectors=[],
        transport=transport,
    )
    result = _run(out, data)
    assert result.ok, result.error
    row = _read(result.outputs["edges"])[0]
    assert row["status"] == STATUS_CANDIDATE
    assert "transport_inference" in row["evidence"]
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["inputs"]["transport_inference"]["present"] is True
    assert summary["inputs"]["transport_inference"][
        "n_reference_metabolites_found"] == 1


def test_regulon_edge_confirms_tf_but_tfs_modeled_does_not(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[_reference("FNR", "anaerobiosis", "O2",
                               "inhibits", "-")],
        tfs=[],
        genes=[],
        effectors=[],
    )
    regulon = data / "regulation" / GENOME / "regulon.json"
    regulon.write_text(
        json.dumps({"tfs_present": [], "tfs_modeled": ["FNR"],
                    "edges": []}), encoding="utf-8")
    result = _run(out, data)
    assert result.ok, result.error
    assert _read(result.outputs["edges"]) == []

    regulon.write_text(
        json.dumps({"tfs_present": [], "tfs_modeled": [],
                    "edges": [{"tf": "FNR"}]}), encoding="utf-8")
    result = _run(out, data)
    assert result.ok, result.error
    row = _read(result.outputs["edges"])[0]
    assert row["tf"] == "FNR"
    assert row["status"] == STATUS_CANDIDATE
    assert "regulon: TF presente" in row["evidence"]


def test_duplicate_reference_rows_are_deduplicated(tmp_path: Path):
    duplicate = _reference("FNR", "anaerobiosis", "O2", "inhibits", "-")
    out, data = _dataset(
        tmp_path,
        references=[duplicate, dict(duplicate)],
        tfs=[_tf("fnr")],
        genes=[_gene("fnr")],
        effectors=[_effector("FNR", "Oxygen", "-")],
    )
    result = _run(out, data)
    assert result.ok, result.error
    assert len(_read(result.outputs["edges"])) == 1


def test_evidence_keeps_reference_and_local_sources(tmp_path: Path):
    out, data = _dataset(
        tmp_path,
        references=[_reference("CRP", "glucose limitation", "cAMP",
                               "activates", "+", source="reference-source")],
        tfs=[_tf("crp")],
        genes=[_gene("crp")],
        effectors=[_effector("CRP", "cAMP", "+")],
    )
    result = _run(out, data)
    assert result.ok, result.error
    row = _read(result.outputs["edges"])[0]
    assert row["source"] == "reference-source"
    assert row["tf"] == "CRP"
    assert row["status"] == STATUS_REFERENCE
    assert "referencia:" in row["evidence"]
    assert "regulon" not in row["evidence"]
