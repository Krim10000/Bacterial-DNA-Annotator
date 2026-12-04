"""Pruebas sintéticas de ``modules.soft_evidence_consensus``.

No usan red, no leen ``data/`` ni ``out/`` reales, no ejecutan transporte,
motivos, docking ni ciclos y no escriben fuera de ``tmp_path``. Comprueban
contrato, pesos, normalización, ``documented`` frente a independiente,
``pocket_only``, conflictos, ciclos y estados acotados.
"""
from __future__ import annotations

import csv
import json
import socket
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.soft_evidence_consensus import module as sec

GENOME = "g1"

TRANSPORT_HEADER = (
    "genome\tgene\tprotein_id\tmetabolite\tdirection\ttransporter_family\t"
    "score\treasons\tsource\tevidence\tclaim_level\tstatus"
)
MOTIF_HEADER = (
    "genome\tmotif_class\ttf\tscore\tevidence\tclaim_level\tstatus"
)
LIGAND_HEADER = (
    "genome\ttf\tprotein_id\tpocket_id\tligand\tligand_type\tmetal\t"
    "source\tevidence\tclaim_level\tstatus"
)
HOLO_HEADER = (
    "genome\ttf\tligand\tligand_type\tmetal\tsource\tevidence\t"
    "claim_level\tstatus\tscore"
)
FUNCTIONAL_HEADER = (
    "genome\ttf\tscore\tfunction\tsign\tsource\tevidence\tclaim_level\t"
    "status\tconflict"
)
SIGN_HEADER = (
    "genome\ttf\tsign_target\tsign_effector\tsign_semantics\tscore\t"
    "source\tevidence\tclaim_level\tstatus\tconflict"
)
CYCLES_HEADER = (
    "genome\tcycle_id\tcycle_type\tnodes\tedges\tsign_product\ttf\toperon\t"
    "enzyme\tmetabolite\tcondition\tn_edges\tn_missing\tmissing\t"
    "claim_level\tstatus"
)


# ---------------------------------------------------------------------------
# Utilidades sintéticas
# ---------------------------------------------------------------------------
def _write(path: Path, header: str, rows: list[str] | None = None) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    body = header + "\n"
    if rows:
        body += "\n".join(rows) + "\n"
    path.write_text(body, encoding="utf-8")
    return path


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _header(path: Path) -> tuple[str, ...]:
    with path.open(encoding="utf-8", newline="") as fh:
        return tuple(next(csv.reader(fh, delimiter="\t")))


def _transport(metabolite: str, score: str = "0.900", *,
               gene: str = "g", protein: str = "p",
               direction: str = "import_candidate",
               status: str = "transport_candidate",
               source: str = "transport_inference",
               evidence: str = "sintetico",
               claim: str = "soft_inference") -> str:
    return "\t".join([
        GENOME, gene, protein, metabolite, direction, "", score, "",
        source, evidence, claim, status,
    ])


def _motif(motif_class: str, tf: str, score: str = "0.800", *,
           status: str = "assigned_candidate",
           claim: str = "soft_assignment",
           evidence: str = "sintetico") -> str:
    return "\t".join([GENOME, motif_class, tf, score, evidence, claim, status])


def _ligand(tf: str, ligand: str, status: str = "ligand_candidate", *,
            score: str = "", source: str = "tf_ligand_evidence",
            evidence: str = "sintetico", claim: str = "",
            protein: str = "p", pocket: str = "p1",
            ligand_type: str = "metabolite") -> str:
    return "\t".join([
        GENOME, tf, protein, pocket, ligand, ligand_type, "", source,
        evidence, claim, status,
    ])


def _holo(tf: str, ligand: str, status: str = "holo_structure", *,
          score: str = "", source: str = "holo_ligand_evidence",
          evidence: str = "sintetico", claim: str = "") -> str:
    return "\t".join([
        GENOME, tf, ligand, "metabolite", "", source, evidence, claim,
        status, score,
    ])


def _functional(tf: str, score: str = "0.600", *,
                function: str = "regulador",
                sign: str = "+", source: str = "UniProt",
                evidence: str = "sintetico",
                claim: str = "functional_prior",
                status: str = "functional_prior",
                conflict: str = "no") -> str:
    return "\t".join([
        GENOME, tf, score, function, sign, source, evidence, claim, status,
        conflict,
    ])


def _sign(tf: str, *, target: str = "", effector: str = "",
          semantics: str = "", score: str = "0.800",
          source: str = "sign_normalization",
          evidence: str = "sintetico", claim: str = "normalized",
          status: str = "normalized", conflict: str = "no") -> str:
    return "\t".join([
        GENOME, tf, target, effector, semantics, score, source, evidence,
        claim, status, conflict,
    ])


def _cycle(tf: str, *, cycle_id: str = "rc:1", status: str = "topological_candidate",
           missing: str = "", n_missing: str = "0",
           conflict: str = "no") -> str:
    return "\t".join([
        GENOME, cycle_id, "feedback_metabolic", "", "", "+", tf, "op",
        "1.1", "cAMP", "", "4", n_missing, missing, "mixed", status,
    ])


def _run(tmp_path: Path, **config):
    mod = get("soft_evidence_consensus")
    assert mod is not None
    cfg = mod.defaults()
    cfg.update(config)
    ctx = RunContext(data_root=tmp_path / "data",
                     out_root=tmp_path / "out", config=cfg)
    return mod.run(ctx, GENOME)


def _tf_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [row for row in rows if row["edge_type"] == "tf_soft_consensus"]


def _by_subject(rows: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    return {row["subject"]: row for row in _tf_rows(rows)}


# ---------------------------------------------------------------------------
# Contrato
# ---------------------------------------------------------------------------
def test_module_contract_and_weights(tmp_path: Path):
    mod = get("soft_evidence_consensus")
    assert mod is not None
    assert mod.id == "soft_evidence_consensus"
    assert mod.scope == "species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert {option.key for option in mod.options} == {
        "include_transport", "include_transport_standalone",
        "include_pocket_only", "use_cycles",
    }
    assert sec.WEIGHTS == {
        "transport": 0.20, "motif": 0.20, "ligand": 0.20,
        "functional_prior": 0.25, "sign": 0.15,
    }
    assert abs(sum(sec.WEIGHTS.values()) - 1.0) < 1e-12
    assert sec.WEIGHT_SUM == 1.0
    assert tuple(sec.OUTPUT_COLUMNS) == (
        "genome", "subject", "edge_type", "source", "evidence_type",
        "soft_score", "independent_evidence", "curated_evidence", "conflict",
        "claim_level", "status", "reasons",
    )
    assert sec.CLAIM_LEVELS == ("supported_candidate", "insufficient")
    assert sec.STATUSES == sec.CLAIM_LEVELS
    assert "closed" not in sec.CLAIM_LEVELS
    status = mod.status(tmp_path)
    assert status.available
    assert isinstance(mod.selftest(), str)
    assert "soft_evidence_consensus" in mod.selftest()


def test_without_any_table_is_an_empty_honest_output(tmp_path: Path):
    result = _run(tmp_path)
    assert result.ok, result.error
    assert result.outputs["edges"].is_file()
    assert _header(result.outputs["edges"]) == sec.OUTPUT_COLUMNS
    assert _read(result.outputs["edges"]) == []
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["status"] == "no_inputs"
    assert summary["n_rows"] == 0
    assert summary["n_supported_candidate"] == 0
    assert summary["n_insufficient"] == 0
    assert any("No hay tablas de evidencia suave" in warning
               for warning in summary["warnings"])
    assert summary["closure_policy"] == "never_closed"
    assert summary["max_claim_level"] == "supported_candidate"
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] is False


# ---------------------------------------------------------------------------
# Score, pesos y estados
# ---------------------------------------------------------------------------
def test_all_five_channels_support_candidate_with_normalized_score(
        tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "transport_inference" / GENOME / "transport_inference.tsv",
           TRANSPORT_HEADER, [_transport("cAMP", "0.900")])
    _write(out / "motif_tf_assignment" / GENOME / "motif_tf_assignment.tsv",
           MOTIF_HEADER, [_motif("m1", "CRP", "0.800")])
    _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv",
           LIGAND_HEADER, [_ligand("CRP", "cAMP", score="0.650")])
    _write(out / "functional_prior" / GENOME / "functional_prior.tsv",
           FUNCTIONAL_HEADER, [_functional("CRP", "0.600", sign="+")])
    _write(out / "sign_normalization" / GENOME / "tf_sign_normalization.tsv",
           SIGN_HEADER, [_sign("CRP", target="-", effector="+",
                               score="0.800")])

    result = _run(tmp_path)
    assert result.ok, result.error
    rows = _read(result.outputs["edges"])
    assert len(rows) == 1
    row = rows[0]
    assert row["subject"] == "CRP"
    assert row["edge_type"] == "tf_soft_consensus"
    assert row["evidence_type"] == (
        "transport;motif;ligand;functional_prior;sign")
    assert row["soft_score"] == "0.740"
    assert row["independent_evidence"] == (
        "transport;motif;ligand;functional_prior;sign")
    assert row["curated_evidence"] == ""
    assert row["conflict"] == "no"
    assert row["claim_level"] == "supported_candidate"
    assert row["status"] == "supported_candidate"
    assert "componentes=transport:0.900x0.20" in row["reasons"]
    assert "pesos_normalizados=1.000" in row["reasons"]
    assert "independiente=5|curado=0" in row["reasons"]
    assert "umbral_supported=0.55|min_independiente=2" in row["reasons"]
    assert "no_cierra_ciclo=true" in row["reasons"]
    assert "closed" not in row["claim_level"]
    assert "transport_inference" in row["source"]
    assert "motif_tf_assignment" in row["source"]
    assert "tf_ligand_evidence" in row["source"]
    assert "functional_prior" in row["source"]
    assert "sign_normalization" in row["source"]

    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_tf_rows"] == 1
    assert summary["n_transport_rows"] == 0
    assert summary["n_supported_candidate"] == 1
    assert summary["n_transport_linked"] == 1
    assert summary["n_transport_unlinked"] == 0


def test_documented_is_curated_and_not_independent(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "functional_prior" / GENOME / "functional_prior.tsv",
           FUNCTIONAL_HEADER, [_functional(
               "DOC", "0.950", function="represor", sign="-",
               source="UniProt", claim="documented", status="documented")])
    _write(out / "sign_normalization" / GENOME / "tf_sign_normalization.tsv",
           SIGN_HEADER, [_sign(
               "DOC", target="-", score="0.900", claim="documented",
               status="documented")])

    result = _run(tmp_path)
    assert result.ok, result.error
    rows = _read(result.outputs["edges"])
    assert len(rows) == 1
    row = rows[0]
    assert row["soft_score"] == "0.931"
    assert row["independent_evidence"] == ""
    assert row["curated_evidence"] == "functional_prior;sign"
    assert row["claim_level"] == "insufficient"
    assert row["status"] == "insufficient"
    assert "independiente=0|curado=2" in row["reasons"]
    assert "documented" not in row["independent_evidence"]
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_curated_only"] == 1


def test_pocket_only_never_adds_as_ligand(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "motif_tf_assignment" / GENOME / "motif_tf_assignment.tsv",
           MOTIF_HEADER, [_motif("m1", "POCK", "0.700")])
    _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv",
           LIGAND_HEADER, [
               _ligand("POCK", "ATP", status="pocket_only"),
               _ligand("ONLY", "GTP", status="pocket_only"),
           ])

    result = _run(tmp_path)
    assert result.ok, result.error
    rows = _tf_rows(_read(result.outputs["edges"]))
    assert len(rows) == 1
    row = rows[0]
    assert row["subject"] == "POCK"
    assert row["evidence_type"] == "motif"
    assert "ligand" not in row["evidence_type"]
    assert row["soft_score"] == "0.700"
    assert row["claim_level"] == "insufficient"
    assert "pocket_only=1|no_suma_como_ligando=true" in row["reasons"]
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_pocket_only_ignored"] == 2
    assert summary["n_tf_rows"] == 1


# ---------------------------------------------------------------------------
# Conflictos visibles
# ---------------------------------------------------------------------------
def test_disjoint_ligands_are_an_explicit_conflict(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "motif_tf_assignment" / GENOME / "motif_tf_assignment.tsv",
           MOTIF_HEADER, [_motif("m1", "C1", "0.800")])
    _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv",
           LIGAND_HEADER, [
               _ligand("C1", "A", score="0.650"),
               _ligand("C1", "B", score="0.650"),
           ])

    result = _run(tmp_path)
    assert result.ok, result.error
    row = _by_subject(_read(result.outputs["edges"]))["C1"]
    assert row["conflict"] == "yes"
    assert row["claim_level"] == "insufficient"
    assert row["status"] == "insufficient"
    assert row["soft_score"] == "0.725"
    assert "motif" in row["independent_evidence"]
    assert "ligand" in row["independent_evidence"]
    assert "conflicto=ligando_disjunto" in row["reasons"]
    assert "ligandos=A|B" in row["reasons"]
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_conflict_rows"] == 1


def test_sign_semantics_are_not_mixed_but_opposite_sign_conflicts(
        tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "sign_normalization" / GENOME / "tf_sign_normalization.tsv",
           SIGN_HEADER, [
               _sign("S1", target="+", effector="-"),
               _sign("S2", target="+"),
               _sign("S2", target="-"),
               _sign("S3", target="+"),
               _sign("S3", effector="-"),
           ])

    result = _run(tmp_path)
    assert result.ok, result.error
    rows = _by_subject(_read(result.outputs["edges"]))
    assert rows["S1"]["conflict"] == "no"
    assert "signos=target:+|effector:-" in rows["S1"]["reasons"]
    assert rows["S2"]["conflict"] == "yes"
    assert "conflicto=signo_opuesto[target]" in rows["S2"]["reasons"]
    assert rows["S3"]["conflict"] == "no"
    assert rows["S3"]["evidence_type"] == "sign"


# ---------------------------------------------------------------------------
# Transporte y enlace al ligando
# ---------------------------------------------------------------------------
def test_transport_links_by_ligand_and_publishes_unlinked_rows(
        tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "transport_inference" / GENOME / "transport_inference.tsv",
           TRANSPORT_HEADER, [
               _transport("L-arabinose", "0.750"),
               _transport("X", "0.800"),
           ])
    _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv",
           LIGAND_HEADER, [_ligand("ARA", "Arabinose", score="0.650")])

    result = _run(tmp_path)
    assert result.ok, result.error
    rows = _read(result.outputs["edges"])
    tf = _by_subject(rows)["ARA"]
    assert "transport" in tf["evidence_type"]
    assert tf["soft_score"] == "0.700"
    assert "transporte_ligando=L-arabinose:0.750" in tf["reasons"]

    standalone = [row for row in rows
                  if row["edge_type"] == "transport_metabolite"]
    assert len(standalone) == 1
    assert standalone[0]["subject"] == "X"
    assert standalone[0]["soft_score"] == "0.800"
    assert standalone[0]["claim_level"] == "insufficient"
    assert standalone[0]["status"] == "insufficient"
    assert standalone[0]["independent_evidence"] == "transport"
    assert "canal_unico=true" in standalone[0]["reasons"]

    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_transport_linked"] == 1
    assert summary["n_transport_unlinked"] == 1
    assert summary["n_transport_rows"] == 1


def test_ambiguous_stereoisomers_are_not_linked(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "transport_inference" / GENOME / "transport_inference.tsv",
           TRANSPORT_HEADER, [
               _transport("D-arabinose", "0.700"),
               _transport("L-arabinose", "0.750"),
           ])
    _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv",
           LIGAND_HEADER, [_ligand("ARA", "Arabinose", score="0.650")])

    result = _run(tmp_path)
    assert result.ok, result.error
    rows = _read(result.outputs["edges"])
    assert "transport" not in _by_subject(rows)["ARA"]["evidence_type"]
    assert {row["subject"] for row in rows
            if row["edge_type"] == "transport_metabolite"} == {
        "D-arabinose", "L-arabinose"}


def test_transport_direction_conflict_is_visible(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "transport_inference" / GENOME / "transport_inference.tsv",
           TRANSPORT_HEADER, [
               _transport("M", "0.700", direction="import_candidate"),
               _transport("M", "0.800", direction="export_candidate",
                          status="export_candidate"),
           ])

    result = _run(tmp_path)
    assert result.ok, result.error
    rows = [row for row in _read(result.outputs["edges"])
            if row["edge_type"] == "transport_metabolite"]
    assert len(rows) == 1
    row = rows[0]
    assert row["conflict"] == "yes"
    assert row["soft_score"] == "0.800"
    assert row["claim_level"] == "insufficient"
    assert "direccion_import_vs_export" in row["reasons"]
    assert "conflicto=direccion_o_entrada" in row["reasons"]


# ---------------------------------------------------------------------------
# Holo curado: aporta al score, no a la independencia
# ---------------------------------------------------------------------------
def test_holo_curated_contributes_score_but_not_independence(
        tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "transport_inference" / GENOME / "transport_inference.tsv",
           TRANSPORT_HEADER, [_transport("cAMP", "0.900")])
    _write(out / "motif_tf_assignment" / GENOME / "motif_tf_assignment.tsv",
           MOTIF_HEADER, [_motif("m1", "H", "0.800")])
    _write(out / "holo_ligand_evidence" / GENOME / "holo_ligand_evidence.tsv",
           HOLO_HEADER, [_holo("H", "cAMP", status="holo_structure")])

    result = _run(tmp_path)
    assert result.ok, result.error
    row = _by_subject(_read(result.outputs["edges"]))["H"]
    assert row["evidence_type"] == "transport;motif;ligand"
    assert row["soft_score"] == "0.900"
    assert row["independent_evidence"] == "transport;motif"
    assert row["curated_evidence"] == "ligand"
    assert row["conflict"] == "no"
    assert row["claim_level"] == "supported_candidate"
    assert "evidencia_mixta" not in row["reasons"]


# ---------------------------------------------------------------------------
# Ciclos: contexto, nunca cierre
# ---------------------------------------------------------------------------
def test_cycles_annotate_but_never_close(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "motif_tf_assignment" / GENOME / "motif_tf_assignment.tsv",
           MOTIF_HEADER, [
               _motif("m1", "C", "0.800"),
               _motif("m2", "D", "0.800"),
           ])
    _write(out / "functional_prior" / GENOME / "functional_prior.tsv",
           FUNCTIONAL_HEADER, [_functional("D", "0.700")])
    _write(out / "regulatory_cycles" / GENOME / "cycles.tsv",
           CYCLES_HEADER, [
               _cycle("C", cycle_id="rc:C:1", status="incomplete",
                      missing="conflicto:metabolite_tf", n_missing="1"),
               _cycle("D", cycle_id="rc:D:1", status="incomplete",
                      missing="edge:missing", n_missing="1"),
           ])

    result = _run(tmp_path)
    assert result.ok, result.error
    rows = _by_subject(_read(result.outputs["edges"]))
    assert rows["C"]["conflict"] == "yes"
    assert rows["C"]["claim_level"] == "insufficient"
    assert "ciclo_conflict[rc:C:1]" in rows["C"]["reasons"]
    assert "no_cierra_ciclo=true" in rows["C"]["reasons"]

    assert rows["D"]["conflict"] == "no"
    assert rows["D"]["claim_level"] == "supported_candidate"
    assert "ciclo_incompleto=true" in rows["D"]["reasons"]
    assert "no_cierra_ciclo=true" in rows["D"]["reasons"]
    assert all(row["claim_level"] != "closed"
               for row in _read(result.outputs["edges"]))
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["cycles"]["present"] is True
    assert summary["cycles"]["n_rows"] == 2
    assert summary["cycles"]["n_conflict_cycles"] == 1


def test_cycles_only_do_not_invent_tf_rows(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "regulatory_cycles" / GENOME / "cycles.tsv",
           CYCLES_HEADER, [_cycle("ONLY_CYCLE")])
    result = _run(tmp_path)
    assert result.ok, result.error
    assert _read(result.outputs["edges"]) == []
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["status"] == "no_inputs"
    assert summary["cycles"]["n_tfs"] == 1


# ---------------------------------------------------------------------------
# Ejecución, errores y no-red
# ---------------------------------------------------------------------------
def test_run_writes_outputs_and_rejects_invalid_genome(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "motif_tf_assignment" / GENOME / "motif_tf_assignment.tsv",
           MOTIF_HEADER, [_motif("m1", "T1")])
    mod = get("soft_evidence_consensus")
    assert mod is not None
    ctx = RunContext(data_root=tmp_path / "data", out_root=out,
                     config=mod.defaults())
    result = mod.run(ctx, GENOME)
    assert result.ok, result.error
    assert set(result.outputs) == {"edges", "table", "summary"}
    assert result.outputs["edges"].is_file()
    assert result.outputs["summary"].is_file()
    assert mod.id in ctx.results
    assert result.metrics["n_tf_rows"] == 1
    assert _header(result.outputs["edges"]) == sec.OUTPUT_COLUMNS

    empty = mod.run(ctx, "")
    assert not empty.ok
    assert "genoma" in (empty.error or "").casefold()
    traversal = mod.run(ctx, "../evil")
    assert not traversal.ok
    assert "genoma" in (traversal.error or "").casefold()


def test_does_not_open_network_sockets(tmp_path: Path, monkeypatch):
    out = tmp_path / "out"
    _write(out / "motif_tf_assignment" / GENOME / "motif_tf_assignment.tsv",
           MOTIF_HEADER, [_motif("m1", "NET")])
    _write(out / "functional_prior" / GENOME / "functional_prior.tsv",
           FUNCTIONAL_HEADER, [_functional("NET")])

    def boom(*args, **kwargs):
        raise AssertionError("el módulo no debe abrir sockets")

    monkeypatch.setattr(socket, "socket", boom)
    result = _run(tmp_path)
    assert result.ok, result.error
    assert _by_subject(_read(result.outputs["edges"]))["NET"][
        "claim_level"] == "supported_candidate"


def test_input_conflict_marker_in_evidence_is_preserved(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "motif_tf_assignment" / GENOME / "motif_tf_assignment.tsv",
           MOTIF_HEADER, [_motif("m1", "IC", "0.800")])
    _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv",
           LIGAND_HEADER, [_ligand(
               "IC", "A", score="0.650",
               evidence="efector_consensus: conflict=yes; status=conflict")])

    result = _run(tmp_path)
    assert result.ok, result.error
    row = _by_subject(_read(result.outputs["edges"]))["IC"]
    assert row["conflict"] == "yes"
    assert row["claim_level"] == "insufficient"
    assert "conflicto=input_conflict[ligand]" in row["reasons"]


def test_options_can_disable_transport_coverage(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "transport_inference" / GENOME / "transport_inference.tsv",
           TRANSPORT_HEADER, [
               _transport("L-arabinose", "0.900"),
               _transport("X", "0.800"),
           ])
    _write(out / "motif_tf_assignment" / GENOME / "motif_tf_assignment.tsv",
           MOTIF_HEADER, [_motif("m1", "ARA", "0.800")])
    _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv",
           LIGAND_HEADER, [_ligand("ARA", "Arabinose", score="0.650")])

    default = _run(tmp_path)
    assert default.ok, default.error
    default_rows = _read(default.outputs["edges"])
    assert _by_subject(default_rows)["ARA"]["evidence_type"] == (
        "transport;motif;ligand")
    assert any(row["edge_type"] == "transport_metabolite"
               for row in default_rows)

    no_standalone = _run(tmp_path, include_transport_standalone=False)
    assert no_standalone.ok, no_standalone.error
    no_standalone_rows = _read(no_standalone.outputs["edges"])
    assert all(row["edge_type"] == "tf_soft_consensus"
               for row in no_standalone_rows)
    assert "transport" in _by_subject(no_standalone_rows)["ARA"]["evidence_type"]

    no_transport = _run(tmp_path, include_transport=False)
    assert no_transport.ok, no_transport.error
    no_transport_rows = _read(no_transport.outputs["edges"])
    assert all(row["edge_type"] == "tf_soft_consensus"
               for row in no_transport_rows)
    ara = _by_subject(no_transport_rows)["ARA"]
    assert ara["evidence_type"] == "motif;ligand"
    assert "transport" not in ara["reasons"]


HOLO_ACTUAL_HEADER = (
    "genome\ttf\tprotein_id\tpdb_id\tligand_code\tligand_name\tchain\t"
    "residue_count\tcontact_distance\tsource\tevidence\tclaim_level\tstatus"
)
SIGN_ACTUAL_HEADER = (
    "genome\ttf\teffector\tsign_target\tsign_effector\tcycle_sign\t"
    "sign_semantics\tsources\tconflict\tevidence\tclaim_level\tstatus"
)


def test_sibling_table_schemas_are_accepted(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "transport_inference" / GENOME / "transport_inference.tsv",
           TRANSPORT_HEADER, [_transport("cAMP", "0.900")])
    _write(out / "motif_tf_assignment" / GENOME / "motif_tf_assignment.tsv",
           MOTIF_HEADER, [_motif("m1", "H", "0.800")])
    _write(out / "holo_ligand_evidence" / GENOME / "holo_ligand_evidence.tsv",
           HOLO_ACTUAL_HEADER, [
               "\t".join([GENOME, "H", "P", "1ABC", "CMP", "cAMP", "A",
                          "20", "3.1", "pdb", "contacto", "holo_structure",
                          "holo_ligand"]),
               "\t".join([GENOME, "H2", "P2", "", "", "", "", "", "", "pdb",
                          "sin ligando", "holo_structure", "no_ligand"]),
               "\t".join([GENOME, "H3", "P3", "", "", "", "", "", "", "pdb",
                          "sin cubrir", "holo_structure", "not_checked"]),
           ])
    _write(out / "sign_normalization" / GENOME / "tf_sign_normalization.tsv",
           SIGN_ACTUAL_HEADER, [
               "\t".join([GENOME, "S", "X", "+", "-", "-", "semantica",
                          "UniProt", "no", "normalizado",
                          "normalized_prior", "normalized"]),
               "\t".join([GENOME, "S2", "", "+", "unknown", "unknown",
                          "semantica", "UniProt", "no", "sin efector",
                          "soft", "no_effector"]),
               "\t".join([GENOME, "S3", "Y", "+", "-", "-", "semantica",
                          "UniProt", "yes", "discrepancia", "soft",
                          "conflict"]),
           ])

    result = _run(tmp_path)
    assert result.ok, result.error
    rows = _by_subject(_read(result.outputs["edges"]))
    assert rows["H"]["evidence_type"] == "transport;motif;ligand"
    assert rows["H"]["soft_score"] == "0.900"
    assert rows["H"]["curated_evidence"] == "ligand"
    assert rows["H"]["independent_evidence"] == "transport;motif"
    assert rows["H"]["claim_level"] == "supported_candidate"
    assert "H2" not in rows
    assert "H3" not in rows
    assert rows["S"]["evidence_type"] == "sign"
    assert rows["S"]["conflict"] == "no"
    # ``no_effector`` puede conservar sign_target; no se descarta el signo.
    assert rows["S2"]["evidence_type"] == "sign"
    assert rows["S2"]["conflict"] == "no"
    assert rows["S3"]["conflict"] == "yes"
    assert rows["S3"]["claim_level"] == "insufficient"
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["inputs"]["holo_ligand"]["n_used"] == 1
    assert summary["inputs"]["sign"]["n_used"] == 3
