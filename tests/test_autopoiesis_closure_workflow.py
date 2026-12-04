"""Pruebas del flujo automático autopoiesis → cierre → recomendaciones."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules.base import ModuleResult, RunContext
from modules import get
import modules.autopoiesis_closure_workflow.module as wf

MODULE_ID = "autopoiesis_closure_workflow"
GENOME = "g1"


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _tsv(path: Path, columns: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _fixture(tmp_path: Path) -> tuple[Path, Path]:
    project = tmp_path / "proyecto"
    data = project / "data"
    out = project / "out"
    _write(data / "kegg" / "pathway_reactions.tsv",
           "pathway_id\tpathway_name\trhea\n")
    _write(data / "regulation" / GENOME / "genes.tsv",
           "gene_id\tlocus_tag\tgene_name\tproduct\tec\n")
    return data, out


def _fake_audits(data_root, out_root, genome, cfg, log):
    audit = Path(out_root) / "metabolic_completeness_audit" / genome
    _tsv(audit / "pathway_completeness.tsv",
         ["genome", "pathway_id", "pathway_name", "step", "reaction_id",
          "ec", "gene", "protein_id", "status", "gap_type", "missing",
          "evidence"],
         [{"genome": genome, "pathway_id": "map1", "pathway_name": "Ruta",
           "step": "1", "reaction_id": "RHEA:1", "ec": "1.1.1.1",
           "gene": "", "protein_id": "", "status": "incomplete",
           "gap_type": "missing_enzyme", "missing": "enzima", "evidence": ""}])
    _tsv(audit / "missing_enzyme_candidates.tsv",
         ["genome", "pathway_id", "step", "ec", "candidate_gene",
          "candidate_protein", "candidate_family", "sequence_length",
          "composition", "domains", "synteny", "operon_context", "pocket",
          "ligand", "structural_match", "evidence_channels", "score",
          "claim_level", "status", "missing"],
         [{"genome": genome, "pathway_id": "map1", "step": "1",
           "ec": "1.1.1.1", "candidate_gene": "y1",
           "candidate_protein": "P1", "candidate_family": "",
           "sequence_length": "250", "composition": "", "domains": "PF1",
           "synteny": "", "operon_context": "", "pocket": "", "ligand": "",
           "structural_match": "", "evidence_channels": "domains=PF1",
           "score": "5", "claim_level": "weak_candidate",
           "status": "weak_candidate", "missing": "enzima"}])
    auto = Path(out_root) / "autopoiesis_audit" / genome
    _tsv(auto / "autopoiesis_summary.tsv",
         ["genome", "subsystem", "n_components", "n_present", "n_missing",
          "status", "notes"],
         [{"genome": genome, "subsystem": "precursor_metabolism",
           "n_components": "2", "n_present": "1", "n_missing": "1",
           "status": "partial", "notes": ""}])
    return [
        {"name": "metabolic_completeness_audit", "status": "ok",
         "elapsed": 0.01, "detail": ""},
        {"name": "autopoiesis_audit", "status": "ok", "elapsed": 0.01,
         "detail": ""},
    ], []


def _fake_closure(data_root, out_root, genome, cfg, phase, log):
    closure_cfg = wf._closure_config(cfg)
    allow_fold = bool(closure_cfg.get("allow_fold"))
    captured = {"allow_fold": allow_fold, **dict(cfg)}
    closure = Path(out_root) / "metabolic_closure_cycle" / genome
    closure.mkdir(parents=True, exist_ok=True)
    summary = {
        "network": {"n_steps": 10, "explained_without_new_protein": 6,
                    "protein_gaps": 4,
                    "counts_by_kind": {"missing_enzyme": 4,
                                       "environment_supplied": 6}},
        "stage2": {"executed": allow_fold,
                    "rounds": [{"round": 1, "n_selected": 1,
                                "n_folded": 1}] if allow_fold else []},
        "stage3": {"n_recommendations": 2, "n_not_foldable": 1},
    }
    _write(closure / "summary.json",
           json.dumps(summary, ensure_ascii=False) + "\n")
    _tsv(closure / "closure_gaps.tsv", ["pathway_id"], [{"pathway_id": "map1"}])
    _tsv(closure / "closure_candidates.tsv", ["pathway_id"],
         [{"pathway_id": "map1"}])
    _tsv(closure / "closure_recommendations.tsv",
         ["pathway_id", "step", "ec", "candidate_protein", "candidate_length",
          "suspicion", "foldable_local", "recommendation"],
         [{"pathway_id": "map1", "step": "1", "ec": "1.1.1.1",
           "candidate_protein": "P1", "candidate_length": "250",
           "suspicion": "moderada", "foldable_local": "sí",
           "recommendation": "priorizar plegado (hipótesis)"}])
    phase.update({"status": "ok", "elapsed": 0.01,
                   "detail": f"pliegues={int(allow_fold)}"})
    result = ModuleResult(
        module="metabolic_closure_cycle", ok=True,
        outputs={
            "gaps": closure / "closure_gaps.tsv",
            "candidates": closure / "closure_candidates.tsv",
            "recommendations": closure / "closure_recommendations.tsv",
            "summary": closure / "summary.json",
        },
        metrics={"n_candidates": 1, "n_stage2_folded": int(allow_fold)},
    )
    _fake_closure.calls.append(captured)
    warnings = [] if allow_fold else [
        "Etapa 2 no ejecutada: " + wf._fold_available()[1]]
    return result, warnings


_fake_closure.calls = []


def _run(data: Path, out: Path, config: dict | None = None):
    module = get(MODULE_ID)
    cfg = module.config(config or {})
    return module.run(RunContext(data, out, cfg, log=lambda _m: None), GENOME)


def test_contrato_y_autoprueba():
    module = get(MODULE_ID)
    assert module.id == MODULE_ID
    assert module.order == 96
    assert module.scope == "species"
    assert module.input_kind == "genome"
    assert module.deliverable == "autopoiesis_closure_report"
    assert module.deliverable in module.produces
    assert "OK" in module.selftest()


def test_flujo_completo_degradado_sin_plegado(tmp_path, monkeypatch):
    data, out = _fixture(tmp_path)
    monkeypatch.setattr(wf, "_run_audits", _fake_audits)
    monkeypatch.setattr(wf, "_run_closure", _fake_closure)
    monkeypatch.setattr(wf, "_fold_available", lambda: (False, "sin backend"))
    _fake_closure.calls.clear()
    result = _run(data, out)
    assert result.ok, result.error
    for key in ("summary", "report", "state", "recommendations"):
        assert result.outputs[key].is_file(), key
    assert result.metrics["n_protein_gaps"] == 4
    assert result.metrics["n_recommendations"] == 1
    assert any("Etapa 2 no ejecutada" in w for w in result.warnings)
    assert _fake_closure.calls and _fake_closure.calls[-1]["allow_fold"] is False
    report = result.outputs["report"].read_text(encoding="utf-8")
    assert "Autopoiesis y cierre metabólico" in report
    assert "No declara un cierre experimental" in report
    assert "P1" in report
    state = json.loads(result.outputs["state"].read_text(encoding="utf-8"))
    assert state["genome"] == GENOME
    assert state["phases"]
    assert state["options"]["auto_fold"] is True


def test_flujo_plegado_automatico_si_hay_backend(tmp_path, monkeypatch):
    data, out = _fixture(tmp_path)
    monkeypatch.setattr(wf, "_run_audits", _fake_audits)
    monkeypatch.setattr(wf, "_run_closure", _fake_closure)
    monkeypatch.setattr(wf, "_fold_available", lambda: (True, "ESMFold"))
    _fake_closure.calls.clear()
    result = _run(data, out)
    assert result.ok, result.error
    assert _fake_closure.calls[-1]["allow_fold"] is True
    assert result.metrics["n_folded"] == 1
    text = result.outputs["report"].read_text(encoding="utf-8")
    assert "Rondas ejecutadas" in text


def test_auto_fold_false_no_pliega(tmp_path, monkeypatch):
    data, out = _fixture(tmp_path)
    monkeypatch.setattr(wf, "_run_audits", _fake_audits)
    monkeypatch.setattr(wf, "_run_closure", _fake_closure)
    monkeypatch.setattr(wf, "_fold_available", lambda: (True, "ESMFold"))
    _fake_closure.calls.clear()
    result = _run(data, out, {"auto_fold": False})
    assert result.ok, result.error
    assert _fake_closure.calls[-1]["allow_fold"] is False


def test_faltan_datos_minimos(tmp_path: Path):
    project = tmp_path / "proyecto"
    (project / "data").mkdir(parents=True)
    module = get(MODULE_ID)
    result = module.run(RunContext(project / "data", project / "out", {},
                                   log=lambda _m: None), GENOME)
    assert result.ok is False
    assert "kegg/pathway_reactions.tsv" in (result.error or "")


def test_opciones_estrictas(tmp_path: Path):
    module = get(MODULE_ID)
    with pytest.raises(ValueError):
        module.config({"no_existe": 1})
    with pytest.raises(ValueError):
        module.config({"max_folds": 999})
    data, out = _fixture(tmp_path)
    raw = {**module.defaults(), "auto_fold": "quizá"}
    result = module.run(RunContext(data, out, raw, log=lambda _m: None), GENOME)
    assert result.ok is False
    assert "booleano" in (result.error or "")
    cfg = module.config({"auto_fold": False, "max_folds": 3})
    assert cfg["auto_fold"] is False and cfg["max_folds"] == 3


def test_configuracion_de_cierre_usa_max_fold_y_allow_fold(monkeypatch):
    monkeypatch.setattr(wf, "_fold_available", lambda: (True, "ok"))
    cfg = wf._closure_config({"auto_fold": True, "max_folds": 7,
                              "fold_rounds": 2, "include_environment": True})
    assert cfg["max_fold"] == 7
    assert "max_folds" not in cfg
    assert cfg["allow_fold"] is True


def test_genoma_invalido(tmp_path: Path):
    data, out = _fixture(tmp_path)
    module = get(MODULE_ID)
    result = module.run(RunContext(data, out, module.config({}),
                                   log=lambda _m: None), "../malo")
    assert result.ok is False
    assert "genoma inválido" in (result.error or "")
