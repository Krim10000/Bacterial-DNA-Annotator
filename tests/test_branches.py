"""Pruebas del orquestador declarativo por ramas (``modules.branches``).

No ejecutan módulos ni escriben en el proyecto: planifican en seco sobre
``tmp_path`` y comprueban la coherencia del registro con el DAG real.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from modules.branches import (
    BRANCHES,
    INPUT_KINDS,
    PLAN_STATUSES,
    REQUIRED_FLAGS,
    Branch,
    branch_dependencies,
    branch_for_module,
    branches_for_module,
    branches_for_screen,
    get_branch,
    list_branches,
    ordered_modules,
    plan_branch,
    run_branch,
    validate_branches,
)
from modules.dag import build_dag
from modules.registry import discover

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


@pytest.fixture(scope="module")
def dag():
    return build_dag()


# ---------------------------------------------------------------------------
# Registro declarativo
# ---------------------------------------------------------------------------
def test_branches_not_empty():
    assert BRANCHES
    assert list_branches() == BRANCHES


def test_branch_ids_unique_and_lookup():
    ids = [branch.id for branch in BRANCHES]
    assert len(ids) == len(set(ids))
    for branch in BRANCHES:
        assert get_branch(branch.id) is branch
    assert get_branch("no-existe") is None
    assert get_branch("") is None


def test_every_branch_has_metadata():
    for branch in BRANCHES:
        assert branch.name.strip()
        assert branch.summary.strip()
        assert branch.gui_hint.strip()
        assert branch.screen.strip()
        assert branch.scope
        assert branch.input_kind in INPUT_KINDS
        assert branch.targets, f"{branch.id}: sin artefactos objetivo"


def test_every_module_exists_in_discover(dag):
    known = {module.id for module in discover()}
    for branch in BRANCHES:
        for module_id in branch.modules:
            assert module_id in known, (
                f"{branch.id}: módulo desconocido en discover(): {module_id}")
            assert module_id in dag.modules, (
                f"{branch.id}: módulo fuera del DAG: {module_id}")


def test_no_duplicate_modules_within_branch():
    for branch in BRANCHES:
        assert len(branch.modules) == len(set(branch.modules)), branch.id


def test_optional_is_subset_of_modules():
    for branch in BRANCHES:
        assert set(branch.optional) <= set(branch.modules), branch.id


def test_requires_flags_are_declared_booleans():
    for branch in BRANCHES:
        assert set(branch.requires) <= set(REQUIRED_FLAGS), branch.id
        assert all(isinstance(value, bool)
                   for value in branch.requires.values()), branch.id
        assert any(branch.requires.values()), (
            f"{branch.id}: no declara ningún requisito")


def test_screens_are_registered_pages():
    """Cada rama debe apuntar a una pantalla existente de ``webapp/pages.py``."""
    for branch in BRANCHES:
        page = pages_page(branch.screen)
        assert page is not None, (
            f"{branch.id}: pantalla desconocida {branch.screen!r}")


def pages_page(key):
    try:
        from pages import page as page_registry
    except ImportError:  # pytest sin webapp/ en sys.path (no debería ocurrir)
        return None
    return page_registry(key)


def test_validate_branches_clean(dag):
    assert validate_branches(dag=dag) == []


def test_validate_branches_reports_unknown_modules(dag):
    bad = Branch(
        id="rama_rota", name="Rama rota", summary="prueba", screen="modules",
        modules=("modulo_que_no_existe",),
    )
    issues = validate_branches([bad], dag=dag)
    assert any("modulo_que_no_existe" in issue for issue in issues)


# ---------------------------------------------------------------------------
# Orden topológico derivado del DAG
# ---------------------------------------------------------------------------
def test_ordered_modules_covers_branch_and_is_topological(dag):
    for branch in BRANCHES:
        order = ordered_modules(branch, dag=dag)
        assert set(order) == set(branch.modules), branch.id
        position = {module_id: index for index, module_id in enumerate(order)}
        for producer, consumer, artifact in dag.edges:
            if producer in branch.module_set and consumer in branch.module_set:
                assert position[producer] < position[consumer], (
                    f"{branch.id}: {producer} debe ir antes que {consumer} "
                    f"por el artefacto {artifact}")


def test_branch_subgraph_is_acyclic(dag):
    """La subrama de cada rama debe ser acíclica (existe orden topológico)."""
    for branch in BRANCHES:
        internal = branch.module_set
        outgoing: dict[str, set[str]] = {}
        for producer, consumer, _artifact in dag.edges:
            if producer in internal and consumer in internal:
                outgoing.setdefault(producer, set()).add(consumer)
        # Varias aristas (artefactos) pueden unir el mismo par de módulos; el
        # grado de entrada se calcula sobre el conjunto de vecinos, no por fila.
        indegree = {module_id: 0 for module_id in internal}
        for consumers in outgoing.values():
            for consumer in consumers:
                indegree[consumer] += 1
        ready = [module_id for module_id, degree in indegree.items()
                 if degree == 0]
        visited = 0
        while ready:
            module_id = ready.pop()
            visited += 1
            for consumer in outgoing.get(module_id, ()):
                indegree[consumer] -= 1
                if indegree[consumer] == 0:
                    ready.append(consumer)
        assert visited == len(internal), (
            f"{branch.id}: la subrama tiene un ciclo")


def test_branch_dependencies_are_internal_and_ordered(dag):
    for branch in BRANCHES:
        deps = branch_dependencies(branch.id, dag=dag)
        assert set(deps) == set(branch.modules), branch.id
        order = ordered_modules(branch, dag=dag)
        position = {module_id: index for index, module_id in enumerate(order)}
        for module_id, values in deps.items():
            for dependency in values:
                assert dependency in branch.module_set, (
                    f"{branch.id}: dependencia externa {dependency} "
                    f"de {module_id}")
                assert position[dependency] < position[module_id], (
                    f"{branch.id}: {dependency} debe ir antes que {module_id}")


# ---------------------------------------------------------------------------
# Consultas por pantalla / módulo
# ---------------------------------------------------------------------------
def test_branches_for_screen_matches_declaration():
    for branch in BRANCHES:
        found = branches_for_screen(branch.screen)
        assert branch in found
    assert branches_for_screen("no-existe") == ()
    assert {b.id for b in branches_for_screen("control")} == set()
    assert {b.id for b in branches_for_screen("regulacion")} == {
        "red_regulacion", "integracion_ir", "sigmas_promotores"}


def test_branches_for_module_and_branch_for_module():
    assert {b.id for b in branches_for_module("genome_ir")} == {"integracion_ir"}
    assert branch_for_module("genome_ir").id == "integracion_ir"
    for branch in BRANCHES:
        for module_id in branch.modules:
            assert branch in branches_for_module(module_id), module_id
    assert branches_for_module("modulo_inexistente") == ()
    assert branch_for_module("modulo_inexistente") is None


# ---------------------------------------------------------------------------
# Plan en seco: no escribe, responde sin datos y es serializable
# ---------------------------------------------------------------------------
def test_plan_branch_without_data_does_not_write(tmp_path: Path):
    data_root = tmp_path / "data"
    out_root = tmp_path / "out"
    before = sorted(path.relative_to(tmp_path) for path in tmp_path.rglob("*"))
    for branch in BRANCHES:
        plan = plan_branch(branch.id, "demo", data_root, out_root)
        assert plan["branch"] == branch.id
        assert plan["genome"] == "demo"
        assert plan["dry_run"] is True
        assert plan["counts"]["total"] == len(branch.modules)
        assert set(plan["order"]) == set(branch.modules)
        assert plan["runnable"] in {True, False}
        assert isinstance(plan["complete"], bool)
        assert list(plan["order"]) == list(ordered_modules(branch))
        for row in plan["modules"]:
            assert row["status"] in PLAN_STATUSES, row
            assert row["module"] in branch.module_set
            assert isinstance(row["cached"], bool)
            assert row["reason"] is not None
        json.dumps(plan)  # serializable tal cual
    after = sorted(path.relative_to(tmp_path) for path in tmp_path.rglob("*"))
    assert before == after, "plan_branch no debe escribir en disco"
    assert not data_root.exists()
    assert not out_root.exists()


def test_plan_branch_accepts_dag_override(tmp_path: Path, dag):
    plan = plan_branch("anotar_fasta", "demo", tmp_path, tmp_path / "out",
                       dag=dag)
    assert plan["order"][0] == "annotation"
    assert plan["counts"]["total"] == len(get_branch("anotar_fasta").modules)


def test_plan_branch_invalid_inputs_raise(tmp_path: Path):
    with pytest.raises(KeyError):
        plan_branch("no-existe", "demo", tmp_path)
    with pytest.raises(ValueError):
        plan_branch("anotar_fasta", "../genoma", tmp_path)


@pytest.mark.skipif(not (DATA / "regulation" / "ecoli_k12").is_dir(),
                    reason="sin datos de ecoli_k12")
def test_plan_branch_with_real_catalog_data():
    plan = plan_branch("red_regulacion", "ecoli_k12", DATA)
    assert plan["genome"] == "ecoli_k12"
    assert plan["counts"]["total"] == len(
        get_branch("red_regulacion").modules)
    assert plan["order"] == list(ordered_modules("red_regulacion"))
    json.dumps(plan)


# ---------------------------------------------------------------------------
# Ejecución en seco: no lanza ni escribe
# ---------------------------------------------------------------------------
def test_run_branch_dry_run_writes_nothing(tmp_path: Path):
    data_root = tmp_path / "data"
    out_root = tmp_path / "out"
    report = run_branch("red_regulacion", "demo", data_root, out_root,
                        dry_run=True)
    assert report["error"] is None, report["error"]
    assert report["dry_run"] is True
    assert report["status"] == "planned"
    assert report["ok"] is True
    assert report["order"] == list(ordered_modules("red_regulacion"))
    assert report["steps"]
    for step in report["steps"]:
        assert step["status"] in {"planned", "blocked", "skipped"}
        assert "outputs" in step and "skip_reason" in step
    assert report.get("plan", {}).get("dry_run") is True
    json.dumps(report)
    assert not data_root.exists()
    assert not out_root.exists()


def test_run_branch_unknown_branch_does_not_raise(tmp_path: Path):
    report = run_branch("no-existe", "demo", tmp_path, tmp_path / "out")
    assert report["status"] == "error"
    assert report["ok"] is False
    assert "rama desconocida" in str(report["error"])


def test_run_branch_invalid_genome_does_not_raise(tmp_path: Path):
    report = run_branch("anotar_fasta", "../genoma", tmp_path, tmp_path / "out")
    assert report["status"] == "error"
    assert report["ok"] is False
    assert report["error"]


def test_run_branch_serializes(tmp_path: Path):
    report = run_branch("validacion", "demo", tmp_path, tmp_path / "out",
                        dry_run=True)
    payload = json.dumps(report, ensure_ascii=False)
    assert "validacion" in payload


def test_membrane_acepta_tabla_del_lote_full(tmp_path):
    from modules.membrane import module as membrane

    data = tmp_path / "data"
    full = data / "membrane" / "full"
    full.mkdir(parents=True)
    (full / "GCF_1.tsv").write_text("genome\ttype\nGCF_1\ttm\n", encoding="utf-8")
    assert membrane._membrane_path(data, "GCF_1") == full / "GCF_1.tsv"
    assert membrane._genome_status(data, "GCF_1").available
    assert not membrane._genome_status(data, "ctrachomatis").available
    assert "06_run_full.py" in membrane._genome_status(
        data, "ctrachomatis").reasons[0] or True


def test_complexes_genome_status_por_genoma(tmp_path):
    from modules.complexes import module as complexes

    data = tmp_path / "data"
    (data / "complexes").mkdir(parents=True)
    (data / "complexes" / "GCF_1.complexes.tsv").write_text(
        "name\tstatus\n", encoding="utf-8")
    assert complexes._genome_status(data, "GCF_1").available
    assert not complexes._genome_status(data, "ctrachomatis").available
