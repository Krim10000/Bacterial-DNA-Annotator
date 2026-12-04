"""Pruebas del DAG de módulos y del catálogo de artefactos.

No ejecutan módulos: comprueban contrato, orden, ciclos, rutas y plan/resolve
sin efectos secundarios. Usan ``tmp_path`` para no depender de ``data/``.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from modules.artifacts import (
    DEFAULT_REGISTRY,
    ArtifactRegistry,
    ArtifactSpec,
)
from modules.base import Module
from modules.dag import (
    DAG,
    CycleError,
    UnknownModuleError,
    build_dag,
    plan,
    resolve,
)
from modules.registry import discover


#: Los 34 módulos que existían cuando se construyó el DAG (2026-11-29).
#: Si se añade un módulo nuevo, el DAG lo incluye igualmente vía discover();
#: esta lista solo fija el contrato que no debe perderse.
KNOWN_34 = (
    "annotation", "rrna", "oric", "metabolism", "evidence", "gap_evidence",
    "protein_cost", "tf_candidates", "protein_class", "ncrna_go", "regulation",
    "go_mf_cc", "labels", "go_bp", "regulon", "sigma", "structure", "pockets",
    "structure_fetch", "pocket_metals", "pocket_allostery", "complexes",
    "gap_target", "gap_context", "control_loops", "mobile", "mobile_typing",
    "ghost", "taxonomy", "taxonomy_assign", "membrane", "targets", "target_map",
    "validation",
)


@pytest.fixture(scope="module")
def dag() -> DAG:
    return build_dag()


@pytest.fixture()
def empty_root(tmp_path: Path) -> Path:
    root = tmp_path / "data"
    root.mkdir()
    return root


# ---------------------------------------------------------------------------
# Cobertura y contrato
# ---------------------------------------------------------------------------
def test_los_34_modulos_estan_en_el_dag(dag: DAG) -> None:
    assert len(KNOWN_34) == 34
    assert set(KNOWN_34) <= set(dag.modules)
    # No se registran helpers como módulos rotos y no se pierde ningún módulo.
    assert not [mid for mid in dag.modules if mid.startswith("broken:")]
    assert len(dag.modules) >= 34


def test_el_registro_cubre_a_los_modulos_conocidos(dag: DAG) -> None:
    for mid in KNOWN_34:
        assert dag.consumes(mid) or dag.produces(mid), (
            f"{mid} no tiene artefactos declarados ni documentados")
    assert DEFAULT_REGISTRY.validate() == []


def test_relaciones_pedidas_por_el_contrato(dag: DAG) -> None:
    assert "regulon" in dag.produces("regulon")
    assert "regulon" in dag.consumes("control_loops")
    assert "gaps" in dag.consumes("gap_target")
    assert "pockets" in dag.consumes("pocket_metals")

    # Estas aristas vienen de Module.consumes/produces, no solo del registro.
    assert "regulon" in dag.declared_produces("regulon")
    assert "gaps" in dag.declared_consumes("gap_target")
    assert "pocket_evidence" not in KNOWN_34  # se añadió después del corte


def test_tipos_derived_external_gold() -> None:
    proteins = DEFAULT_REGISTRY.spec("proteins")
    swissprot = DEFAULT_REGISTRY.spec("swissprot_db")
    gold = DEFAULT_REGISTRY.spec("regulondb_gt")
    assert proteins.kind == "derived" and proteins.producer == "annotation"
    assert swissprot.kind == "external" and swissprot.producer is None
    assert gold.kind == "gold" and gold.producer is None
    assert proteins.is_derived and swissprot.is_external and gold.is_gold


# ---------------------------------------------------------------------------
# Grafo: ciclos y orden
# ---------------------------------------------------------------------------
def test_sin_ciclos(dag: DAG) -> None:
    assert dag.cycles == ()
    assert dag.topological_order()  # no lanza


def test_orden_estable_y_respeta_aristas(dag: DAG) -> None:
    order = dag.topological_order()
    index = {mid: i for i, mid in enumerate(order)}
    assert set(order) == set(dag.modules)
    assert len(order) == len(dag.modules)
    for producer, consumer, artifact in dag.edges:
        assert index[producer] < index[consumer], (
            f"{artifact}: {producer} debe ir antes que {consumer}")
    # Estable entre construcciones y entre llamadas.
    assert order == dag.topological_order()
    assert order == build_dag().topological_order()


def test_orden_de_las_cadenas_principales(dag: DAG) -> None:
    index = {mid: i for i, mid in enumerate(dag.topological_order())}
    assert index["annotation"] < index["regulation"]
    assert index["regulation"] < index["regulon"]
    assert index["regulon"] < index["control_loops"]
    assert index["structure_fetch"] < index["pockets"]
    assert index["pockets"] < index["pocket_metals"]


def test_deteccion_de_ciclos_con_modulos_sinteticos() -> None:
    a = Module(id="a", name="A", summary="", consumes=("x",), produces=("y",))
    b = Module(id="b", name="B", summary="", consumes=("y",), produces=("x",))
    specs = (
        ArtifactSpec("x", "x/{genome}.tsv", "b"),
        ArtifactSpec("y", "y/{genome}.tsv", "a"),
    )
    cyclic = DAG([a, b], registry=ArtifactRegistry(specs))
    assert cyclic.cycles
    with pytest.raises(CycleError):
        cyclic.topological_order()
    # No estricto: sigue siendo inspeccionable.
    assert set(cyclic.topological_order(strict=False)) == {"a", "b"}


# ---------------------------------------------------------------------------
# Rutas
# ---------------------------------------------------------------------------
def test_rutas_por_genoma(tmp_path: Path) -> None:
    root = tmp_path / "data"
    path = DEFAULT_REGISTRY.path("regulon", "ecoli_k12", root)
    assert path == root / "regulation" / "ecoli_k12" / "regulon.json"
    assert DEFAULT_REGISTRY.path("proteins", "GCF_000006685.1_ASM668v1", root) \
        == root / "annotations_ab_initio" / "GCF_000006685.1_ASM668v1" / "proteins.faa"
    # Rutas globales no llevan {genome}.
    assert DEFAULT_REGISTRY.path("swissprot_db", "ecoli_k12", root) \
        == root / "db" / "swissprot.dmnd"


def test_rutas_no_escapan_de_data_root() -> None:
    with pytest.raises(ValueError):
        DEFAULT_REGISTRY.path("proteins", "../fuera")
    with pytest.raises(ValueError):
        ArtifactSpec("malo", "../{genome}.tsv", "annotation")


# ---------------------------------------------------------------------------
# plan / resolve: sin efectos secundarios
# ---------------------------------------------------------------------------
def test_plan_y_resolve_no_escriben(empty_root: Path) -> None:
    antes = sorted(str(p.relative_to(empty_root))
                   for p in empty_root.rglob("*"))
    p = plan("ecoli_k12", empty_root)
    r = resolve("control_loops", "ecoli_k12", empty_root)
    despues = sorted(str(p.relative_to(empty_root))
                     for p in empty_root.rglob("*"))
    assert antes == despues == []
    assert p.genome == "ecoli_k12"
    assert r.genome == "ecoli_k12"
    assert p.order == tuple(p.order)


def test_resolve_presente_y_esperando_productores(empty_root: Path) -> None:
    # Proteoma presente: protein_cost ya puede correr.
    faa = empty_root / "annotations_ab_initio" / "ecoli_k12" / "proteins.faa"
    faa.parent.mkdir(parents=True)
    faa.write_text(">p1\nMKV\n", encoding="utf-8")

    r = resolve("protein_cost", "ecoli_k12", empty_root)
    assert r.executable is True
    assert r.status == "ready"
    assert "proteins" in r.present_artifacts
    assert r.producers_to_execute == ()

    # control_loops sigue esperando regulón/sigma/tf_candidates.
    w = resolve("control_loops", "ecoli_k12", empty_root)
    assert w.executable is False
    assert w.status == "waiting"
    assert "regulon" in w.missing_artifacts
    assert "sigma_promoters" in w.missing_artifacts
    assert {"regulon", "sigma", "tf_candidates"} <= set(w.producers_to_execute)
    assert "regulon" in w.missing
    assert w.missing == w.missing_artifacts


def test_gold_presente_no_bloquea(empty_root: Path) -> None:
    gt = empty_root / "regulondb" / "gt" / "gt_operons.tsv"
    gt.parent.mkdir(parents=True)
    gt.write_text("operon_id\tgenome\n", encoding="utf-8")
    r = resolve("validation", "ecoli_k12", empty_root)
    # RegulonDB ya está; DBTBS es opcional y no bloquea.
    assert r.executable is True
    assert "regulondb_gt" in r.present_artifacts
    assert "dbtbs_gt" in r.optional_missing


def test_skip_externo_se_reporta(empty_root: Path) -> None:
    r = resolve("metabolism", "ecoli_k12", empty_root)
    assert r.executable is False
    assert r.status == "skipped_external"
    assert "swissprot_db" in r.external_skips
    assert r.skip_reason and "externo" in r.skip_reason.lower()
    assert "db/swissprot.dmnd" in r.skip_reason


def test_skip_gold_se_reporta(empty_root: Path) -> None:
    r = resolve("validation", "ecoli_k12", empty_root)
    assert r.executable is False
    assert r.status == "skipped_gold"
    assert "regulondb_gt" in r.gold_skips
    assert r.skip_reason and "gold" in r.skip_reason.lower()


def test_plan_agrega_estados_y_productores(empty_root: Path) -> None:
    p = plan("ecoli_k12", empty_root)
    assert "swissprot_db" in p.external_skips
    assert "regulondb_gt" in p.gold_skips
    assert "regulon" in p.producers_to_execute
    assert p.by_module["metabolism"].status == "skipped_external"
    assert p.by_module["validation"].status == "skipped_gold"
    assert p.by_module["regulon"].status == "waiting"
    assert p.module("metabolism").module_id == "metabolism"
    # Serializable sin objetos Path.
    json.dumps(p.as_dict())


def test_plan_acotado_a_un_modulo(empty_root: Path) -> None:
    p = plan("ecoli_k12", empty_root, module_ids=["regulon"])
    assert p.order == ("regulon",)
    assert [r.module_id for r in p.modules] == ["regulon"]
    # Los productores a ejecutar son los de sus insumos (operones/genes),
    # no el propio módulo consultado.
    assert "regulation" in p.producers_to_execute
    assert "regulon" not in p.producers_to_execute


def test_modulo_desconocido(dag: DAG) -> None:
    with pytest.raises(UnknownModuleError):
        dag.resolve("no_existe", "ecoli_k12", Path("/tmp"))
    with pytest.raises(UnknownModuleError):
        plan("ecoli_k12", Path("/tmp"), module_ids=["no_existe"], dag=dag)


def test_artefacto_desconocido_es_error_del_registro() -> None:
    with pytest.raises(KeyError):
        DEFAULT_REGISTRY.path("no_registrado", "ecoli_k12")


def test_alcance_proyecto_se_advierte(empty_root: Path) -> None:
    # ``gaps`` es una tabla agregada del proyecto: aunque exista, no garantiza
    # filas para el genoma consultado. El plan lo advierte.
    gaps = empty_root / "metabolism" / "gap_interpretation.tsv"
    gaps.parent.mkdir(parents=True)
    gaps.write_text("genome\tgap\n", encoding="utf-8")
    r = resolve("gap_target", "ecoli_k12", empty_root)
    assert any("Alcance proyecto" in w for w in r.warnings)


def test_dag_incluye_modulos_nuevos_sin_tocar_la_lista() -> None:
    # discover() puede crecer (p. ej. pocket_evidence); el DAG no debe romperse.
    dag = build_dag()
    discovered = {m.id for m in discover()}
    assert set(dag.modules) == discovered
    assert set(KNOWN_34) <= discovered
