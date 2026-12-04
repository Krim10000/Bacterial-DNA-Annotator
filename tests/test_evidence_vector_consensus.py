"""Pruebas sintéticas de ``modules.evidence_vector_consensus``.

No usan red, no leen ``data/`` ni ``out/`` reales y escriben solo en
``tmp_path``. Cubren contrato, modelo ``v=w*d*r``, canales, estados
(supported/contradicted/undetermined/insufficient/topological_only),
bootstrap determinista, archivos de salida y ausencia de ``closed``.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.evidence_vector_consensus import module as evc

GENOME = "g1"

CYCLES_HEADER = (
    "genome\tcycle_id\tcycle_type\tnodes\tedges\tsign_product\ttf\toperon\t"
    "enzyme\tmetabolite\tcondition\tn_edges\tn_missing\tmissing\t"
    "claim_level\tstatus"
)
EFFECTOR_HEADER = (
    "genome\ttf\teffector\teffector_type\tcondition\tsign\tstatus\t"
    "claim_level\tconflict\tsource"
)
LIGAND_HEADER = (
    "genome\ttf\tligand\toperon_id\tenzyme_gene\treaction\tmetabolite\t"
    "direction\tmatch_level\tscore\tevidence\tclaim_level\tstatus"
)
REACTION_HEADER = (
    "genome\tgene\tprotein_id\tec\trhea_id\treaction_id\tdirection\t"
    "metabolite\trole\tsource\tevidence\tstatus"
)
TRANSPORT_HEADER = (
    "genome\tgene\tprotein_id\tmetabolite\tdirection\ttransporter_family\t"
    "score\treasons\tsource\tevidence\tclaim_level\tstatus"
)
SIGN_HEADER = (
    "genome\ttf\teffector\tsign_target\tsign_effector\tcycle_sign\t"
    "sign_semantics\tsources\tconflict\tevidence\tclaim_level\tstatus"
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


def _cycle(
    *,
    cycle_id: str,
    tf: str,
    cycle_type: str = "feedback_metabolic",
    nodes: str = "tf:X → operon:op → tf:X",
    edges: str = "tf:X→operon:op(tf_operon,+)",
    sign_product: str = "unknown",
    operon: str = "op",
    enzyme: str = "",
    metabolite: str = "",
    condition: str = "",
    n_edges: int = 2,
    n_missing: int = 0,
    missing: str = "",
    claim: str = "mixed",
    status: str = "topological_candidate",
) -> str:
    return "\t".join([
        GENOME, cycle_id, cycle_type, nodes, edges, sign_product, tf, operon,
        enzyme, metabolite, condition, str(n_edges), str(n_missing), missing,
        claim, status,
    ])


def _effector(tf: str, effector: str, *, effector_type: str = "metabolite",
              condition: str = "", sign: str = "", status: str = "consensus",
              claim: str = "curated_reference", conflict: str = "no",
              source: str = "sintetico") -> str:
    return "\t".join([
        GENOME, tf, effector, effector_type, condition, sign, status, claim,
        conflict, source,
    ])


def _ligand(tf: str, ligand: str, *, operon_id: str = "op",
            enzyme_gene: str = "g", reaction: str = "RHEA:1",
            metabolite: str = "", direction: str = "produces",
            match_level: str = "exact", score: str = "1.0",
            status: str = "candidate") -> str:
    return "\t".join([
        GENOME, tf, ligand, operon_id, enzyme_gene, reaction,
        metabolite or ligand, direction, match_level, score, "sintetico",
        "soft_match", status,
    ])


def _reaction(ec: str, metabolite: str, *, gene: str = "g",
              reaction: str = "RHEA:1", role: str = "product",
              status: str = "edge") -> str:
    return "\t".join([
        GENOME, gene, "P1", ec, reaction, reaction, "UN", metabolite, role,
        "sintetico", "sintetico", status,
    ])


def _transport(metabolite: str, *, score: str = "0.900",
               direction: str = "import_candidate",
               status: str = "transport_candidate") -> str:
    return "\t".join([
        GENOME, "mtr", "P2", metabolite, direction, "family", score,
        "sintetico", "transport_inference", "sintetico", "soft_inference",
        status,
    ])


def _sign(tf: str, *, effector: str = "", target: str = "",
          effector_sign: str = "", cycle_sign: str = "",
          status: str = "normalized", claim: str = "normalized_prior",
          conflict: str = "no") -> str:
    return "\t".join([
        GENOME, tf, effector, target, effector_sign, cycle_sign, "sintetico",
        "sign_normalization", conflict, "sintetico", claim, status,
    ])


def _regulon(data: Path, edges: list[dict[str, str]]) -> Path:
    path = data / "regulation" / GENOME / "regulon.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"edges": edges}, ensure_ascii=False),
                    encoding="utf-8")
    return path


def _build(tmp_path: Path, **kwargs):
    return evc.build(tmp_path / "out", GENOME, tmp_path / "data", **kwargs)


def _run(tmp_path: Path, **config):
    mod = get("evidence_vector_consensus")
    assert mod is not None
    cfg = mod.defaults()
    cfg.update(config)
    ctx = RunContext(data_root=tmp_path / "data", out_root=tmp_path / "out",
                     config=cfg, log=lambda _msg: None)
    return mod.run(ctx, GENOME)


def _full_fixture(tmp_path: Path) -> None:
    out = tmp_path / "out"
    data = tmp_path / "data"
    _write(out / "regulatory_cycles" / GENOME / "cycles.tsv", CYCLES_HEADER, [
        _cycle(cycle_id="rc:TrpR:1", tf="TrpR", sign_product="-",
               operon="op1", enzyme="4.2.1.20",
               metabolite="L-tryptophan", claim="documented",
               status="topological_candidate"),
    ])
    _regulon(data, [{
        "tf": "TrpR", "target_operon": "op1", "sign": "-",
        "status": "validated", "confidence": "high", "source": "documented",
        "evidence": "sintetico",
    }])
    _write(out / "effector_consensus" / GENOME / "tf_effector_edges.tsv",
           EFFECTOR_HEADER, [
               _effector("trpR", "L-tryptophan", sign="-"),
           ])
    _write(out / "ligand_pathway_match" / GENOME / "ligand_pathway_match.tsv",
           LIGAND_HEADER, [_ligand("TrpR", "L-tryptophan", operon_id="op1",
                                   metabolite="L-tryptophan")])
    _write(out / "metabolic_edges" / GENOME / "reaction_metabolite.tsv",
           REACTION_HEADER, [_reaction("4.2.1.20", "L-tryptophan")])
    _write(out / "transport_inference" / GENOME / "transport_inference.tsv",
           TRANSPORT_HEADER, [_transport("L-tryptophan")])
    _write(out / "sign_normalization" / GENOME / "tf_sign_normalization.tsv",
           SIGN_HEADER, [_sign("TrpR", effector="L-tryptophan", target="-",
                               effector_sign="+", cycle_sign="-")])


# ---------------------------------------------------------------------------
# Contrato
# ---------------------------------------------------------------------------
def test_module_contract_and_weights(tmp_path: Path):
    mod = get("evidence_vector_consensus")
    assert mod is not None
    assert mod.id == "evidence_vector_consensus"
    assert mod.scope == "species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert mod.order == 48
    assert {option.key for option in mod.options} == {
        "bootstrap_iterations", "bootstrap_seed", "bootstrap_unit",
        "ci_level", "use_regulon", "dedupe_evidence", "weight_overrides",
        "use_calibrated_weights",
    }
    assert evc.WEIGHTS == {
        "cycle_sign": 0.15, "tf_operon": 0.20, "reaction": 0.15,
        "ligand": 0.15, "transport": 0.10, "condition": 0.10,
        "ptm": 0.05, "structure": 0.05, "sign": 0.05,
    }
    assert abs(sum(evc.WEIGHTS.values()) - 1.0) < 1e-12
    assert evc.WEIGHT_SUM == 1.0
    assert tuple(evc.OUTPUT_COLUMNS) == (
        "genome", "loop_id", "tf", "cycle_type", "status", "net_support",
        "support_mass", "conflict_mass", "n_channels", "lower_ci", "upper_ci",
        "top_positive", "top_negative", "evidence", "claim_level",
    )
    assert evc.CLAIM_LEVEL == "convergent_support"
    assert evc.CLAIM_LEVELS == ("convergent_support",)
    assert "closed" not in evc.CLAIM_LEVELS
    assert set(evc.STATUSES) == {
        "supported", "contradicted", "undetermined", "insufficient",
        "topological_only",
    }
    (tmp_path / "data").mkdir()
    assert mod.status(tmp_path / "data").available
    assert "evidence_vector_consensus" in mod.selftest()


# ---------------------------------------------------------------------------
# Casos biológicos sintéticos
# ---------------------------------------------------------------------------
def test_trpr_like_is_supported(tmp_path: Path):
    _full_fixture(tmp_path)
    result = _build(tmp_path)
    assert result["rows"], result["summary"]
    row = next(row for row in result["rows"] if row["tf"] == "TrpR")
    assert row["status"] == evc.STATUS_SUPPORTED, row
    assert float(row["net_support"]) > 0
    assert float(row["support_mass"]) > 0
    assert float(row["conflict_mass"]) == 0
    assert float(row["lower_ci"]) > 0
    assert int(row["n_channels"]) >= 5
    assert row["claim_level"] == "convergent_support"
    assert row["top_positive"]
    assert row["top_negative"] == ""
    assert "topology|present=yes" in row["evidence"]
    assert "cycle_sign|d=+1" in row["evidence"]
    assert "no_cierra" not in row["evidence"]
    assert result["summary"]["n_supported"] == 1


def test_fnr_incomplete_is_undetermined(tmp_path: Path):
    out = tmp_path / "out"
    data = tmp_path / "data"
    _write(out / "regulatory_cycles" / GENOME / "cycles.tsv", CYCLES_HEADER, [
        _cycle(cycle_id="inc:FNR:1", tf="FNR", cycle_type="redox_sensing",
               nodes="condition:Oxygen → tf:FNR → operon:op2 → ⇢ ? ⇢",
               sign_product="unknown", operon="op2", condition="Oxygen",
               n_edges=3, n_missing=2,
               missing="environment→condition;transporte:not_checked",
               status="incomplete"),
    ])
    _regulon(data, [{
        "tf": "FNR", "target_operon": "op2", "sign": "+",
        "status": "validated", "confidence": "high", "source": "documented",
        "evidence": "sintetico",
    }])
    _write(out / "effector_consensus" / GENOME / "tf_effector_edges.tsv",
           EFFECTOR_HEADER, [
               _effector("fnr", "Oxygen", effector_type="condition",
                         condition="Oxygen", sign="-", status="conflict",
                         conflict="yes", source="PRODORIC"),
           ])
    result = _build(tmp_path)
    row = result["rows"][0]
    assert row["status"] == evc.STATUS_UNDETERMINED, row
    assert float(row["net_support"]) > 0
    assert float(row["conflict_mass"]) > 0
    assert float(row["lower_ci"]) <= 0 <= float(row["upper_ci"])
    assert int(row["n_channels"]) == 2
    assert "n_missing=2" in row["evidence"]
    assert "condition|d=-1" in row["evidence"]
    assert row["claim_level"] == "convergent_support"


def test_perr_conflict_is_contradicted(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "regulatory_cycles" / GENOME / "cycles.tsv", CYCLES_HEADER, [
        _cycle(cycle_id="rc:PerR:1", tf="PerR", sign_product="unknown",
               operon="op3", enzyme="1.1.1.1", metabolite="Fe"),
    ])
    _write(out / "effector_consensus" / GENOME / "tf_effector_edges.tsv",
           EFFECTOR_HEADER, [
               _effector("perR", "Fe", sign="+", status="conflict",
                         conflict="yes"),
               _effector("perR", "H2O2", sign="-", status="conflict",
                         conflict="yes"),
               _effector("perR", "Mn", sign="+", status="conflict",
                         conflict="yes"),
           ])
    result = _build(tmp_path)
    row = next(row for row in result["rows"] if row["tf"] == "PerR")
    assert row["status"] == evc.STATUS_CONTRADICTED, row
    assert float(row["net_support"]) < 0
    assert float(row["support_mass"]) == 0
    assert float(row["conflict_mass"]) > 0
    assert float(row["upper_ci"]) < 0
    assert int(row["n_channels"]) == 1
    assert row["top_positive"] == ""
    assert row["top_negative"].startswith("ligand=")
    assert "topology|present=yes" in row["evidence"]


def test_hapr_topological_only(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "regulatory_cycles" / GENOME / "cycles.tsv", CYCLES_HEADER, [
        _cycle(cycle_id="rc:HapR:1", tf="HapR",
               cycle_type="feedback_regulatory", sign_product="unknown",
               operon="op4", n_missing=0, claim="documented"),
    ])
    result = _build(tmp_path)
    row = result["rows"][0]
    assert row["status"] == evc.STATUS_TOPOLOGICAL_ONLY, row
    assert float(row["net_support"]) == 0
    assert float(row["support_mass"]) == 0
    assert float(row["conflict_mass"]) == 0
    assert int(row["n_channels"]) == 0
    assert row["top_positive"] == ""
    assert row["top_negative"] == ""
    assert "topology|present=yes" in row["evidence"]
    assert row["claim_level"] == "convergent_support"


def test_no_evidence_and_no_topology(tmp_path: Path):
    # Sin cycles.tsv no hay loop_id: la salida es vacía y honesta.
    result = _build(tmp_path)
    assert result["rows"] == []
    assert result["summary"]["status"] == "no_inputs"
    assert result["summary"]["n_rows"] == 0
    assert result["summary"]["closure_policy"] == "never_closed"

    # Un ciclo declarado sin topología y sin evidencia sí es insufficient.
    out = tmp_path / "out"
    _write(out / "regulatory_cycles" / GENOME / "cycles.tsv", CYCLES_HEADER, [
        _cycle(cycle_id="loop:NoTopo:1", tf="NoTopo", nodes="", edges="",
               sign_product="unknown", operon="", n_edges=0, n_missing=0,
               status="no_data"),
    ])
    result = _build(tmp_path)
    row = result["rows"][0]
    assert row["status"] == evc.STATUS_INSUFFICIENT, row
    assert int(row["n_channels"]) == 0
    assert "topology|present=no" in row["evidence"]


def test_evidence_without_cycles_does_not_invent_loops(tmp_path: Path):
    out = tmp_path / "out"
    _write(out / "ligand_pathway_match" / GENOME / "ligand_pathway_match.tsv",
           LIGAND_HEADER, [_ligand("TrpR", "L-tryptophan", operon_id="op1")])
    result = _build(tmp_path)
    assert result["rows"] == []
    assert result["summary"]["status"] == "no_cycles"
    assert result["summary"]["inputs"]["ligand_pathway_match"]["n_used"] == 0
    assert any("no hay loop_id" in warning
               or "no se inventan lazos" in warning
               for warning in result["summary"]["warnings"])


# ---------------------------------------------------------------------------
# Determinismo, bootstrap y calibración
# ---------------------------------------------------------------------------
def test_determinism_and_row_order_independence(tmp_path: Path):
    _full_fixture(tmp_path)
    first = _build(tmp_path)
    second = _build(tmp_path)
    assert first["rows"] == second["rows"]
    assert json.dumps(first["summary"], sort_keys=True) == \
        json.dumps(second["summary"], sort_keys=True)

    # Invertir el orden de las filas de entrada no cambia la tabla.
    import shutil
    other = tmp_path / "other"
    shutil.copytree(tmp_path / "out", other / "out")
    _write(other / "out" / "regulatory_cycles" / GENOME / "cycles.tsv",
           CYCLES_HEADER, [
               _cycle(cycle_id="rc:TrpR:1", tf="TrpR", sign_product="-",
                      operon="op1", enzyme="4.2.1.20",
                      metabolite="L-tryptophan", claim="documented"),
               _cycle(cycle_id="rc:HapR:1", tf="HapR",
                      cycle_type="feedback_regulatory",
                      sign_product="unknown", operon="op4", nodes="x",
                      n_missing=0),
           ])
    # Solo comparamos el ciclo TrpR; HapR no existe en el primer fixture.
    rows = evc.build(other / "out", GENOME, tmp_path / "data")["rows"]
    by_tf = {row["tf"]: row for row in rows}
    assert by_tf["TrpR"] == first["rows"][0]


@pytest.mark.parametrize("unit", ["evidence", "channel"])
def test_bootstrap_is_deterministic_and_contains_net(tmp_path: Path, unit: str):
    _full_fixture(tmp_path)
    first = _build(tmp_path, bootstrap_unit=unit, bootstrap_seed=7,
                   bootstrap_iterations=300)
    second = _build(tmp_path, bootstrap_unit=unit, bootstrap_seed=7,
                    bootstrap_iterations=300)
    assert first["rows"] == second["rows"]
    row = first["rows"][0]
    net = float(row["net_support"])
    assert float(row["lower_ci"]) <= net <= float(row["upper_ci"])
    assert first["summary"]["bootstrap"]["unit"] == unit
    assert first["summary"]["bootstrap"]["deterministic"] is True


def test_weight_override_is_explicit_and_calibratable(tmp_path: Path):
    _full_fixture(tmp_path)
    default = _build(tmp_path)
    calibrated = _build(tmp_path, weights={"tf_operon": 0.30})
    assert calibrated["summary"]["weights"]["tf_operon"] == 0.30
    assert calibrated["summary"]["weights_source"] == "override"
    assert abs(calibrated["summary"]["weights_sum"] - 1.10) < 1e-9
    assert calibrated["rows"][0]["net_support"] != default["rows"][0]["net_support"]
    assert calibrated["rows"][0]["claim_level"] == "convergent_support"


def test_negative_weight_and_unknown_channel_are_rejected():
    with pytest.raises(ValueError, match="desconocido"):
        evc.resolve_weights({"not_a_channel": 0.1})
    with pytest.raises(ValueError, match="inválido"):
        evc.resolve_weights({"tf_operon": -0.1})
    with pytest.raises(ValueError, match="suma"):
        evc.resolve_weights({key: 0.0 for key in evc.CHANNELS})


def test_invalid_genome_and_bad_bootstrap_unit(tmp_path: Path):
    with pytest.raises(ValueError, match="genoma"):
        evc.build(tmp_path / "out", "../escape", tmp_path / "data")
    (tmp_path / "out").mkdir()
    with pytest.raises(ValueError, match="bootstrap"):
        evc.build(tmp_path / "out", GENOME, tmp_path / "data",
                  bootstrap_unit="bogus")


# ---------------------------------------------------------------------------
# Ejecución y contrato de archivos
# ---------------------------------------------------------------------------
def test_regulon_can_be_disabled_and_data_root_is_inferred(tmp_path: Path):
    _full_fixture(tmp_path)
    with_regulon = _build(tmp_path)
    without = evc.build(tmp_path / "out", GENOME,
                        use_regulon=False)
    assert without["summary"]["inputs"]["regulon"]["disabled"] is True
    assert without["summary"]["inputs"]["regulon"]["n_used"] == 0
    row = next(row for row in without["rows"] if row["tf"] == "TrpR")
    assert int(row["n_channels"]) == int(
        next(row for row in with_regulon["rows"]
             if row["tf"] == "TrpR")["n_channels"]) - 1
    # Sin data_root explícito se usa <out_root>/../data, no el data/ del repo.
    inferred = evc.build(tmp_path / "out", GENOME)
    assert inferred["summary"]["inputs"]["regulon"]["present"] is True


def test_run_fn_writes_contract(tmp_path: Path):
    _full_fixture(tmp_path)
    result = _run(tmp_path)
    assert result.ok, result.error
    table = result.outputs["table"]
    summary_path = result.outputs["summary"]
    assert table.is_file() and summary_path.is_file()
    assert result.outputs["edges"] == table
    assert _header(table) == evc.OUTPUT_COLUMNS
    rows = _read(table)
    assert len(rows) == 1
    assert rows[0]["tf"] == "TrpR"
    assert rows[0]["status"] == evc.STATUS_SUPPORTED
    assert "closed" not in rows[0]["status"]
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["module"] == "evidence_vector_consensus"
    assert summary["closure_policy"] == "never_closed"
    assert summary["no_closed"] is True
    assert summary["claim_level"] == "convergent_support"
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] is False
    assert summary["benchmark"]["no_gold"] is True
    assert summary["bootstrap"]["deterministic"] is True
    assert summary["n_supported"] == 1
    assert result.metrics["n_rows"] == 1


def test_run_fn_reports_bad_weight_json(tmp_path: Path):
    _full_fixture(tmp_path)
    result = _run(tmp_path, weight_overrides="{not-json")
    assert not result.ok
    assert "weight_overrides" in (result.error or "")
    assert not (tmp_path / "out" / "evidence_vector_consensus").exists()
