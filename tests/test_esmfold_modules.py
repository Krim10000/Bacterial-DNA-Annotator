"""Pruebas de los módulos de plegado ESMFold y recomendación posterior.

Sintéticas: montan un ``data_root`` mínimo en ``tmp_path``. Comprueban el
contrato del módulo (id/scope/modes/produces), las reglas de decisión y que los
artefactos están registrados para que el DAG los vea.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from modules.artifacts import ARTIFACTS  # noqa: E402
from modules.esmfold_queue.module import MODULE as QUEUE  # noqa: E402
from modules.esmfold_queue.module import build_queue, write_batch  # noqa: E402
from modules.esmfold_results.module import MODULE as RESULTS  # noqa: E402
from modules.esmfold_results.module import _pending_targets  # noqa: E402
from modules.next_analysis.module import MODULE as NEXT  # noqa: E402
from modules.next_analysis.module import (  # noqa: E402
    build_recommendations, model_advice, recommend)


def _tsv(path: Path, cols: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def _root(tmp: Path) -> Path:
    root = tmp / "data"
    _tsv(root / "metabolism/targets/UNCHAR_UNIQUE_3931.tsv",
         ["uniprot", "genome", "protein_id", "description", "clusters", "pdb"],
         [{"uniprot": "A1", "genome": "g1", "protein_id": "p1",
           "description": "", "clusters": "1", "pdb": ""},
          {"uniprot": "A2", "genome": "g1", "protein_id": "p2",
           "description": "", "clusters": "1", "pdb": ""},
          {"uniprot": "A3", "genome": "g1", "protein_id": "p3",
           "description": "", "clusters": "1", "pdb": ""}])
    # p1 con homólogo fuerte, p2 sin homólogo y corta, p3 sin homólogo y larga
    _tsv(root / "annotations_ab_initio/g1/protein_paths.tsv",
         ["protein_id", "pident", "coverage", "product", "uniprot", "label",
          "evidence_toward"],
         [{"protein_id": "p1", "pident": "45", "coverage": "0.85", "product": "X",
           "uniprot": "A1", "label": "B_uncharacterized_homolog",
           "evidence_toward": "uncharacterized_family"},
          {"protein_id": "p2", "pident": "10", "coverage": "0.30", "product": "",
           "uniprot": "A2", "label": "B_uncharacterized_homolog",
           "evidence_toward": "uncharacterized_family"},
          {"protein_id": "p3", "pident": "5", "coverage": "0.10", "product": "",
           "uniprot": "", "label": "C_no_swissprot_hit",
           "evidence_toward": "unknown"},
          {"protein_id": "p4", "pident": "8", "coverage": "0.20", "product": "",
           "uniprot": "A4", "label": "B_uncharacterized_homolog",
           "evidence_toward": "uncharacterized_family"}])
    (root / "annotations_ab_initio/g1").mkdir(parents=True, exist_ok=True)
    (root / "annotations_ab_initio/g1/proteins.faa").write_text(
        ">p1\n" + "A" * 400 + "*\n" + ">p2\n" + "W" * 100 + "*\n"
        + ">p3\n" + "L" * 600 + "*\n" + ">p4\n" + "F" * 250 + "*\n",
        encoding="utf-8")
    return root


@pytest.fixture()
def root(tmp_path: Path) -> Path:
    return _root(tmp_path)


def test_contrato_de_los_tres_modulos():
    assert QUEUE.id == "esmfold_queue" and QUEUE.scope == "catalog"
    assert RESULTS.id == "esmfold_results" and RESULTS.scope == "catalog"
    assert NEXT.id == "next_analysis" and NEXT.scope == "catalog"
    assert QUEUE.produces == ("esmfold_queue",)
    assert set(RESULTS.produces) == {"esmfold_catalog", "esmfold_pending"}
    assert NEXT.produces == ("analysis_recommendations",)
    # el nombre correcto es esmfold: kaggle es sólo dónde se calculó
    assert "kaggler" not in QUEUE.name.lower()


def test_artefactos_visibles_para_el_dag():
    ids = {a.id for a in ARTIFACTS}
    for key in ("esmfold_queue", "esmfold_catalog", "esmfold_pending",
                "analysis_recommendations", "metal_candidates_v3"):
        assert key in ids, key
    cat = next(a for a in ARTIFACTS if a.id == "esmfold_catalog")
    assert cat.producer == "esmfold_results" and cat.scope == "project"


def test_cola_prioriza_y_separa_plantilla(root: Path):
    rows, summary = build_queue(root, universe="panel")
    by = {r["uniprot"]: r for r in rows}
    assert summary["rows"] == 3
    # con homólogo -> no gasta GPU
    assert by["A1"]["needs_fold"] == "false" and by["A1"]["priority"] == "3"
    assert by["A1"]["reason"] == "template_homolog"
    # corta y sin homólogo -> riesgo de desorden
    assert by["A2"]["priority"] == "2"
    assert by["A2"]["reason"] == "short_no_homolog_disorder_risk"
    # larga y sin homólogo -> la que sí pide de novo
    assert by["A3"]["priority"] == "1" and by["A3"]["needs_fold"] == "true"
    assert by["A3"]["reason"] == "denovo_no_homolog"
    # el hash permite verificar el lote enviado a plegar
    assert len(by["A3"]["sequence_sha256"]) == 64
    # orden: primero lo que pide de novo
    assert rows[0]["priority"] == "1"


def test_cola_excluye_lo_que_ya_tiene_estructura(root: Path):
    _tsv(root / "sigma/structures/esmfold_catalog.tsv",
         ["accession", "genome", "protein_id"],
         [{"accession": "A3", "genome": "g1", "protein_id": "p3"}])
    rows, summary = build_queue(root, universe="panel")
    assert "A3" not in {r["uniprot"] for r in rows}
    assert summary["rows"] == 2


def test_universo_proteomas_no_depende_del_panel(root: Path):
    """Sin panel enlatado, las desconocidas de los proteomas entran solas."""
    rows, summary = build_queue(root, universe="proteomas")
    # A4 entra aunque NO esté en el panel; A3 (C_ sin uniprot) sigue fuera
    assert {r["uniprot"] for r in rows} == {"A1", "A2", "A4"}
    assert summary["universe"] == "proteomas"
    assert "A3" not in {r["uniprot"] for r in rows}


def test_universo_proteomas_excluye_lo_que_ya_tiene_afdb(root: Path):
    _tsv(root / "metabolism/targets/afdb_catalog.tsv", ["accession"],
         [{"accession": "A2"}])
    rows, _ = build_queue(root, universe="proteomas")
    assert {r["uniprot"] for r in rows} == {"A1", "A4"}


def test_universo_invalido_falla(root: Path):
    with pytest.raises(ValueError):
        build_queue(root, universe="todo")


def test_write_batch_filtra_ordena_y_deduplica(root: Path):
    rows = [
        {"uniprot": "A1", "genome": "g1", "protein_id": "p1", "length": "400",
         "priority": "1", "reason": "denovo_no_homolog", "needs_fold": "true",
         "sequence_sha256": "h1"},
        {"uniprot": "A2", "genome": "g1", "protein_id": "p2", "length": "100",
         "priority": "1", "reason": "denovo_no_homolog", "needs_fold": "true",
         "sequence_sha256": "h2"},
        {"uniprot": "A3", "genome": "g1", "protein_id": "p3", "length": "500",
         "priority": "1", "reason": "denovo_no_homolog", "needs_fold": "true",
         "sequence_sha256": "h1"},          # misma secuencia que A1
        {"uniprot": "A4", "genome": "g1", "protein_id": "p1", "length": "450",
         "priority": "3", "reason": "template_homolog", "needs_fold": "false",
         "sequence_sha256": "h4"},          # plantilla: no se pliega
    ]
    fa, man = write_batch(rows, root, root / "batches", "set_900", size=10,
                          min_len=300, max_len=600, priority="1")
    ids = [l[1:] for l in fa.read_text().splitlines() if l.startswith(">")]
    # A1 y A3 comparten hash: sólo entra la primera; A2 fuera de rango, A4 plantilla
    assert ids == ["A1"]
    assert man.is_file()


def test_pendientes_descuentan_lo_cubierto(root: Path):
    pend = _pending_targets(root, {"A1", "A2"})
    assert [p["uniprot"] for p in pend] == ["A3"]


@pytest.mark.parametrize("plddt,tier,length,pident,cob,level,esperado", [
    (0.55, "C", 100, 0, 0.0, "", "predecir_desorden"),
    (0.55, "C", 400, 0, 0.0, "", "plegar_gpu"),
    (0.90, "A", 400, 45, 0.85, "", "modelo_plantilla"),
    (0.85, "A", 400, 0, 0.0, "strong", "revisar_sitio_metal"),
    (0.65, "C", 400, 0, 0.0, "strong", "plegar_gpu"),   # metal pero tier C
    (0.95, "A", 400, 0, 0.0, "", "sin_accion"),
])
def test_reglas_de_recomendacion(plddt, tier, length, pident, cob, level, esperado):
    assert recommend(plddt, tier, length, pident, cob, level)[0] == esperado


@pytest.mark.parametrize("plddt,length,pident,cob,esperado", [
    (0.55, 400, 45, 0.85, "plantilla"),      # hay homólogo: no replegar
    (0.55, 400, 0, 0.0, "msa_model"),        # el caso que pide MSA (AF2/Boltz)
    (0.55, 100, 0, 0.0, "desorden"),         # corta y floja: no es problema de modelo
    (0.95, 400, 0, 0.0, "ninguno"),
])
def test_consejo_de_modelo(plddt, length, pident, cob, esperado):
    advice, reason = model_advice(plddt, length, pident, cob)
    assert advice == esperado
    assert reason  # siempre con la razón escrita


def test_el_consejo_no_confunde_homologo_con_modelo(plddt=0.55):
    """Un homólogo manda sobre el modelo: plantilla, no AF."""
    advice, reason = model_advice(plddt, 600, 60, 0.9)
    assert advice == "plantilla"
    assert "plantilla" in reason


def test_recomendaciones_cruzan_las_cuatro_fuentes(root: Path):
    _tsv(root / "sigma/structures/esmfold_catalog.tsv",
         ["accession", "genome", "protein_id", "length", "plddt", "ptm", "tier"],
         [{"accession": "A1", "genome": "g1", "protein_id": "p1", "length": "400",
           "plddt": "0.90", "ptm": "0.9", "tier": "A"},
          {"accession": "A2", "genome": "g1", "protein_id": "p2", "length": "100",
           "plddt": "0.55", "ptm": "0.4", "tier": "C"}])
    _tsv(root / "sigma/structures/metal_candidates_v3.tsv",
         ["accession", "metal_evidence_level"],
         [{"accession": "A1", "metal_evidence_level": "strong"}])
    rows, summary = build_recommendations(root)
    by = {r["accession"]: r for r in rows}
    assert by["A1"]["recommendation"] == "revisar_sitio_metal"
    assert by["A1"]["metal_level"] == "strong"
    assert by["A2"]["recommendation"] == "predecir_desorden"
    # el homólogo de p1 (45 %/0.85) queda registrado aunque decida el metal
    assert by["A1"]["pident"] == "45.0"
    assert summary["by_recommendation"]["revisar_sitio_metal"] == 1
    assert summary["proteins"] == 2
    # el consejo de modelo viaja en la misma fila
    assert by["A2"]["model_advice"] == "desorden"
    assert summary["by_model_advice"]["desorden"] == 1


def test_selftests_corren():
    for mod in (QUEUE, RESULTS, NEXT):
        assert mod.selftest_fn()  # no lanza
