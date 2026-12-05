"""Pruebas del ciclo de cierre metabólico (etapas y recomendaciones)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
import modules.metabolic_closure_cycle.module as mcc

MODULE_ID = "metabolic_closure_cycle"
GENOME = "g1"

PATHWAY_COLUMNS = mcc.GAP_COLUMNS  # solo para referencia de esquema del módulo


def _write_tsv(path: Path, columns: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _fixture(tmp_path: Path) -> Path:
    project = tmp_path / "proyecto"
    data = project / "data"
    out = project / "out"
    (data / "kegg").mkdir(parents=True)
    (data / "kegg" / "pathway_reactions.tsv").write_text(
        "pathway_id\tpathway_name\trhea\n", encoding="utf-8")
    (data / "regulation" / GENOME).mkdir(parents=True)
    seq_strong = "M" + "A" * 249
    seq_long = "M" + "A" * 799
    _write(data / "regulation" / GENOME / "proteins.faa",
           f">P_STRONG\n{seq_strong}\n>P_LONG\n{seq_long}\n")
    audit = out / "metabolic_completeness_audit" / GENOME
    _write_tsv(audit / "pathway_completeness.tsv",
               list(mcc.GAP_EXPLANATIONS.keys())[:0] or
               ["genome", "pathway_id", "pathway_name", "step", "reaction_id",
                "ec", "gene", "protein_id", "status", "gap_type", "missing",
                "evidence"],
               [
                   {"genome": GENOME, "pathway_id": "map00010",
                    "pathway_name": "Glycolysis", "step": "1",
                    "reaction_id": "RHEA:10", "ec": "1.1.1.1",
                    "gene": "g1", "protein_id": "p1", "status": "present",
                    "gap_type": "enzyme_present", "missing": "",
                    "evidence": "red"},
                   {"genome": GENOME, "pathway_id": "map00010",
                    "pathway_name": "Glycolysis", "step": "2",
                    "reaction_id": "RHEA:11", "ec": "", "gene": "",
                    "protein_id": "", "status": "supplied",
                    "gap_type": "environment_supplied",
                    "missing": "glucosa", "evidence": "medio"},
                   {"genome": GENOME, "pathway_id": "map00010",
                    "pathway_name": "Glycolysis", "step": "3",
                    "reaction_id": "RHEA:12", "ec": "7.1.1.1", "gene": "",
                    "protein_id": "", "status": "incomplete",
                    "gap_type": "missing_transport", "missing": "lactato",
                    "evidence": "transport"},
                   {"genome": GENOME, "pathway_id": "map00010",
                    "pathway_name": "Glycolysis", "step": "4",
                    "reaction_id": "RHEA:1", "ec": "5.4.2.1", "gene": "",
                    "protein_id": "", "status": "incomplete",
                    "gap_type": "missing_enzyme", "missing": "P4",
                    "evidence": "sin red"},
                   {"genome": GENOME, "pathway_id": "map00010",
                    "pathway_name": "Glycolysis", "step": "5",
                    "reaction_id": "RHEA:2", "ec": "2.7.1.1", "gene": "",
                    "protein_id": "", "status": "incomplete",
                    "gap_type": "missing_enzyme", "missing": "P5",
                    "evidence": "sin red"},
               ])
    cand_cols = ["genome", "pathway_id", "step", "ec", "candidate_gene",
                 "candidate_protein", "candidate_family", "sequence_length",
                 "composition", "domains", "synteny", "operon_context",
                 "pocket", "ligand", "structural_match", "evidence_channels",
                 "score", "claim_level", "status", "missing"]
    _write_tsv(audit / "missing_enzyme_candidates.tsv", cand_cols, [
        {"genome": GENOME, "pathway_id": "map00010", "step": "4",
         "ec": "5.4.2.1", "candidate_gene": "y4", "candidate_protein":
         "P_STRONG", "candidate_family": "", "sequence_length": "250",
         "composition": "ok", "domains": "PF1",
         "synteny": "anchor=g1", "operon_context": "",
         "pocket": "", "ligand": "", "structural_match": "",
         "evidence_channels": "domains=PF1;homology=Q1;synteny=anchor",
         "score": "7.5", "claim_level": "candidate", "status": "candidate",
         "missing": "P4"},
        {"genome": GENOME, "pathway_id": "map00010", "step": "5",
         "ec": "2.7.1.1", "candidate_gene": "y5", "candidate_protein":
         "P_LONG", "candidate_family": "", "sequence_length": "800",
         "composition": "ok", "domains": "", "synteny": "",
         "operon_context": "", "pocket": "", "ligand": "",
         "structural_match": "",
         "evidence_channels": "sequence_length=ok;composition=ok",
         "score": "1.0", "claim_level": "weak_candidate",
         "status": "weak_candidate", "missing": "P5"},
    ])
    _write_tsv(audit / "review_priority.tsv",
               ["genome", "pathway_id", "step", "ec", "candidate_gene",
                "candidate_protein", "candidate_kind", "claim_level",
                "priority", "strong_channels", "weak_channels", "seed",
                "pool", "missing", "recommendation"],
               [
                   {"genome": GENOME, "pathway_id": "map00010", "step": "4",
                    "ec": "5.4.2.1", "candidate_gene": "y4",
                    "candidate_protein": "P_STRONG",
                    "candidate_kind": "no_descrita",
                    "claim_level": "candidate", "priority": "120",
                    "strong_channels": "domains;homology",
                    "weak_channels": "synteny", "seed": "vecindad",
                    "pool": "no_descrita", "missing": "P4",
                    "recommendation": "revisar"},
                   {"genome": GENOME, "pathway_id": "map00010", "step": "5",
                    "ec": "2.7.1.1", "candidate_gene": "y5",
                    "candidate_protein": "P_LONG",
                    "candidate_kind": "no_descrita",
                    "claim_level": "weak_candidate", "priority": "60",
                    "strong_channels": "", "weak_channels": "sequence",
                    "seed": "", "pool": "no_descrita", "missing": "P5",
                    "recommendation": "débil"},
               ])
    # Referencias: RHEA:1 → Q123; longitud 300 en el FASTA de referencia.
    _write_tsv(data / "metabolism" / "targets" / "refs.tsv",
               ["target_id", "acc", "rhea", "domains"],
               [{"target_id": "t1", "acc": "Q123", "rhea": "RHEA:1",
                 "domains": ""}])
    _write(data / "db" / "uniprot_sprot.fasta",
           ">sp|Q123|REF_ECOLI Reference\n" + "M" * 300 + "\n")
    # Contexto de autopoiesis (opcional).
    _write_tsv(out / "autopoiesis_audit" / GENOME /
               "autopoiesis_summary.tsv",
               ["genome", "subsystem", "n_components", "n_present",
                "n_missing", "status", "notes"],
               [{"genome": GENOME, "subsystem": "precursor_metabolism",
                 "n_components": "3", "n_present": "2", "n_missing": "1",
                 "status": "partial", "notes": ""}])
    return project


def _run(project: Path, **overrides):
    module = get(MODULE_ID)
    config = module.config(overrides)
    return module.run(RunContext(project / "data", project / "out", config,
                                 log=lambda _message: None), GENOME)


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_contrato_y_autoprueba():
    module = get(MODULE_ID)
    assert module.id == MODULE_ID
    assert module.order == 95
    assert module.scope == "species"
    assert module.modes == ("species",)
    assert "pathway_completeness" in module.consumes
    assert module.deliverable == "closure_cycle_recommendations"
    assert module.deliverable in module.produces
    assert "OK" in module.selftest()


def test_corrida_por_defecto_clasifica_y_recomienda(tmp_path: Path):
    project = _fixture(tmp_path)
    result = _run(project)
    assert result.ok, result.error
    for key in ("gaps", "candidates", "recommendations", "summary",
                "report"):
        assert result.outputs[key].is_file(), key
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["network"]["n_steps"] == 5
    assert summary["network"]["counts_by_kind"]["missing_enzyme"] == 2
    assert summary["network"]["explained_without_new_protein"] == 3
    assert summary["stage2"]["executed"] is False
    assert summary["stage3"]["n_not_foldable"] >= 1
    gaps = _rows(result.outputs["gaps"])
    assert any(row["gap_type"] == "missing_transport"
               and row["requires_protein"] == "no" for row in gaps)
    recs = _rows(result.outputs["recommendations"])
    long_rec = next(row for row in recs
                    if row["candidate_protein"] == "P_LONG")
    assert "No recomiendo plegar" in long_rec["recommendation"]
    assert long_rec["reference_length"] == ""  # RHEA:2 no tiene refs
    strong_rec = next(row for row in recs
                      if row["candidate_protein"] == "P_STRONG")
    assert strong_rec["reference_length"] == "300"
    assert strong_rec["reference_accession"] == "Q123"
    report = result.outputs["report"].read_text(encoding="utf-8")
    assert "no declara una ruta cerrada" in report
    assert "No recomiendo plegar" in report
    assert "Autopoiesis" in report
    gaps_json = summary["stage1"]["statuses"]
    assert gaps_json["prioridad_alta"] >= 1


def test_sin_auditoria_falla_con_mensaje(tmp_path: Path):
    project = tmp_path / "proyecto"
    (project / "data").mkdir(parents=True)
    (project / "out").mkdir()
    result = _run(project)
    assert result.ok is False
    assert "metabolic_completeness_audit" in (result.error or "")


def test_etapa2_plegado_simulado(tmp_path: Path, monkeypatch):
    project = _fixture(tmp_path)
    monkeypatch.setattr(mcc, "_fold_available",
                        lambda: (True, "ESMFold simulado"))
    calls = []

    def fake_fold(candidate, sequence, data_root, out_root, genome, cfg):
        calls.append(candidate.protein)
        return {"ok": True, "folded": True, "fold_status": "plegada_y_analizada",
                "match": "homolog", "product": "fosfoglucomutasa",
                "accession": "Q1", "pdb": str(out_root / "fake.pdb")}

    monkeypatch.setattr(mcc, "_fold_candidate", fake_fold)
    result = _run(project, allow_fold=True, fold_rounds=1, max_fold=10)
    assert result.ok, result.error
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["stage2"]["executed"] is True
    assert summary["stage2"]["rounds"][0]["n_folded"] >= 1
    assert "P_STRONG" in calls
    assert "P_LONG" not in calls  # fuera de rango de plegado
    candidates = _rows(result.outputs["candidates"])
    strong = next(row for row in candidates
                  if row["candidate_protein"] == "P_STRONG")
    assert strong["folded"] == "sí"
    assert "no es un cierre" in result.outputs["report"].read_text(
        encoding="utf-8")


def test_opciones_estrictas(tmp_path: Path):
    module = get(MODULE_ID)
    with pytest.raises(ValueError):
        module.config({"no_existe": 1})
    with pytest.raises(ValueError):
        module.config({"max_fold": 999})
    project = _fixture(tmp_path)
    raw = {**module.defaults(), "allow_fold": "quizá"}
    result = module.run(RunContext(project / "data", project / "out", raw,
                                   log=lambda _message: None), GENOME)
    assert result.ok is False
    assert "booleano" in (result.error or "")
    cfg = module.config({"allow_fold": False, "max_fold": 3})
    assert cfg["allow_fold"] is False and cfg["max_fold"] == 3


def test_load_protein_sequences_desde_annotations_gz(tmp_path):
    import gzip
    project = tmp_path / "proyecto"
    data = project / "data"
    (data / "annotations").mkdir(parents=True)
    path = data / "annotations" / "g1.faa.gz"
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write(">P1\n" + "M" * 120 + "\n")
    path_used, sequences = mcc._load_protein_sequences(data, "g1")
    assert path_used == path
    assert sequences["P1"] == "M" * 120


def test_sin_proteinas_no_falla_en_el_resumen(tmp_path):
    project = _fixture(tmp_path)
    (project / "data" / "regulation" / GENOME / "proteins.faa").unlink()
    result = _run(project)
    assert result.ok, result.error
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["sources"]["proteins"] == ""
    assert not any("NoneType" in warning for warning in result.warnings)


def test_p2rank_se_ejecuta_tras_plegar(tmp_path, monkeypatch):
    import webapp.folding_everywhere as FE
    import webapp.function_catalog as FC

    monkeypatch.setattr(
        FE, "fold_sequence",
        lambda *args, **kwargs: {"ok": True, "pdb": str(tmp_path / "m.pdb"),
                                 "plddt": 80})
    monkeypatch.setattr(FC, "lookup_sequence", lambda *a, **k: {})
    monkeypatch.setattr(
        FC, "sequence_function",
        lambda *a, **k: {"ok": True, "row": {}})
    calls = []

    def fake_p2rank(pdb, out_root, **kwargs):
        calls.append((pdb, out_root))
        return {"ok": True, "pockets": [
            {"rank": "1", "score": "0.91", "probability": "0.88",
             "residues": "1,2,3"}]}

    monkeypatch.setattr(FC, "run_p2rank", fake_p2rank)
    candidate = mcc.Candidate(protein="P1", sequence_length=120)
    result = mcc._fold_candidate(
        candidate, "M" * 120, tmp_path, tmp_path, GENOME,
        {"analyze_folded": True, "analyze_pockets": True})
    assert result["ok"] is True
    assert calls
    assert result["pockets"][0]["rank"] == "1"


def test_p2rank_desactivable(tmp_path, monkeypatch):
    import webapp.folding_everywhere as FE
    import webapp.function_catalog as FC

    monkeypatch.setattr(
        FE, "fold_sequence",
        lambda *args, **kwargs: {"ok": True, "pdb": str(tmp_path / "m.pdb")})
    monkeypatch.setattr(FC, "lookup_sequence", lambda *a, **k: {})
    monkeypatch.setattr(FC, "sequence_function", lambda *a, **k: {"ok": True})
    calls = []
    monkeypatch.setattr(FC, "run_p2rank",
                        lambda *a, **k: calls.append(1) or {"ok": True,
                                                            "pockets": []})
    result = mcc._fold_candidate(
        mcc.Candidate(protein="P1"), "M" * 120, tmp_path, tmp_path, GENOME,
        {"analyze_folded": True, "analyze_pockets": False})
    assert result["ok"] is True
    assert not calls


def test_aliases_gene_id_a_proteina_del_gff(tmp_path):
    import gzip
    project = tmp_path / "proyecto"
    data = project / "data"
    (data / "annotations").mkdir(parents=True)
    (data / "regulation" / GENOME).mkdir(parents=True)
    with gzip.open(data / "annotations" / f"{GENOME}.faa.gz", "wt",
                   encoding="utf-8") as fh:
        fh.write(">WP_1\n" + "M" * 120 + "\n")
    with gzip.open(data / "annotations" / f"{GENOME}.gff.gz", "wt",
                   encoding="utf-8") as fh:
        fh.write("##gff-version 3\n")
        fh.write("ctg\tX\tCDS\t1\t360\t.\t+\t0\t"
                 "ID=cds-WP_1;protein_id=WP_1;locus_tag=RS1\n")
    _write(data / "regulation" / GENOME / "genes.tsv",
           "contig\tstart\tgene_id\tlocus_tag\tacc\n"
           "ctg\t1\tctg__ctg_1\tRS1\t\n")
    path, seqs = mcc._load_protein_sequences(data, GENOME)
    assert path is not None and "WP_1" in seqs
    aliases = mcc._load_sequence_aliases(data, GENOME, seqs)
    assert aliases["ctg__ctg_1"] == "M" * 120


def test_foldable_razones_de_tamano():
    assert mcc._foldable(30, 50, 400)[0] is False
    assert "corta" in mcc._foldable(30, 50, 400)[1]
    assert mcc._foldable(500, 50, 400)[0] is False
    assert "larga" in mcc._foldable(500, 50, 400)[1]
    assert mcc._foldable(250, 50, 400)[0] is True


def test_determinismo(tmp_path: Path):
    project = _fixture(tmp_path)
    first = _run(project)
    second = _run(project)
    for key in ("gaps", "candidates", "recommendations", "summary", "report"):
        assert first.outputs[key].read_bytes() == second.outputs[key].read_bytes()
