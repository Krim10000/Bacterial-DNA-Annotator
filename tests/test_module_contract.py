"""Contrato completo de los módulos autodescubiertos.

Comprueban lo que la task-3 formalizó: todo módulo declara ``deliverable``,
``consumes``, ``produces`` e ``input_kind`` coherentes; ``deliverable`` está en
``produces``; los artefactos citados están registrados en
``modules/artifacts.py``, en ``modules/planner.OUT_ARTIFACTS`` o declarados como
deuda en ``modules/artifacts.UNREGISTERED_ARTIFACTS``; y el README lleva el
bloque generado por ``tools/modules/docgen.py``.

Los 5 módulos del refactor GenomeIR quedan fuera del check estricto: su
contrato lo cierra su propia tarea (task-1).
"""
from __future__ import annotations

import json
import re

import pytest

from modules.artifacts import (
    DEFAULT_REGISTRY,
    UNREGISTERED_ARTIFACTS,
)
from modules.planner import OUT_ARTIFACTS
from modules.registry import discover

IR_MODULES = frozenset({
    "genome_ir", "control_loops", "regulatory_cycles",
    "case_template_transfer", "operon_regulator_candidates",
})
ARTIFACT_ID = re.compile(r"^[a-z][a-z0-9_]*$")
VALID_INPUT_KINDS = {None, "fasta", "genome", "proteins", "structure"}

#: IDs admitidos sin `ArtifactSpec`: registro + salidas out-root conocidas +
#: deuda declarada. Un id fuera de este conjunto debe registrarse.
KNOWN_IDS = (
    set(DEFAULT_REGISTRY.ids) | set(OUT_ARTIFACTS)
    | set(UNREGISTERED_ARTIFACTS)
)


@pytest.fixture(scope="module")
def modules():
    return [mod for mod in discover() if mod.id not in IR_MODULES]


@pytest.fixture(scope="module")
def ir_modules():
    return [mod for mod in discover() if mod.id in IR_MODULES]


def test_el_registro_descubre_todos_los_modulos(modules, ir_modules) -> None:
    assert len(modules) >= 80
    ids = [mod.id for mod in modules]
    assert len(ids) == len(set(ids))
    assert not [mid for mid in ids if mid.startswith("broken:")]
    assert len(ir_modules) == 5


def test_todo_modulo_declara_deliverable(modules) -> None:
    faltan = [mod.id for mod in modules if not mod.deliverable]
    assert not faltan, f"sin deliverable: {faltan}"


def test_todo_modulo_declara_consumes_y_produces(modules) -> None:
    sin_consumes = [mod.id for mod in modules if not mod.consumes]
    sin_produces = [mod.id for mod in modules if not mod.produces]
    assert not sin_consumes, f"sin consumes: {sin_consumes}"
    assert not sin_produces, f"sin produces: {sin_produces}"


def test_deliverable_pertenece_a_produces(modules) -> None:
    for mod in modules:
        assert mod.deliverable in mod.produces, (
            f"{mod.id}: deliverable {mod.deliverable!r} no está en "
            f"produces {mod.produces}")


def test_ids_de_artefacto_en_snake_case(modules) -> None:
    for mod in modules:
        for artifact in (*mod.consumes, *mod.produces):
            assert ARTIFACT_ID.match(artifact), (
                f"{mod.id}: id de artefacto no estable {artifact!r}")


def test_artefactos_citados_registrados_o_deuda_declarada(modules) -> None:
    problems: list[str] = []
    for mod in modules:
        for kind, artifacts in (("consume", mod.consumes),
                                ("produce", mod.produces)):
            for artifact in artifacts:
                if artifact in KNOWN_IDS:
                    continue
                problems.append(
                    f"{mod.id}: {kind} {artifact!r} sin registrar en "
                    "artifacts.py, planner.OUT_ARTIFACTS ni "
                    "UNREGISTERED_ARTIFACTS")
    assert not problems, "\n".join(problems)


def test_input_kind_valido_y_declarado_cuando_hace_falta(modules) -> None:
    for mod in modules:
        assert mod.input_kind in VALID_INPUT_KINDS, (
            f"{mod.id}: input_kind inválido {mod.input_kind!r}")
        if mod.needs_active_species:
            assert mod.input_kind, (
                f"{mod.id}: usa especie activa y no declara input_kind")


def test_contrato_serializable(modules) -> None:
    for mod in modules:
        contract = mod.contract()
        json.dumps(contract)
        for key in ("id", "scope", "modes", "consumes", "produces",
                    "deliverable", "input_kind"):
            assert key in contract
        assert contract["id"] == mod.id


def test_readme_con_bloque_autogenerado(modules) -> None:
    from pathlib import Path

    from tools.modules.docgen import END, START

    root = Path(__file__).resolve().parents[1]
    sin_bloque = []
    for mod in modules:
        readme = root / "modules" / mod.id / "README.md"
        text = readme.read_text(encoding="utf-8") if readme.exists() else ""
        if START not in text or END not in text:
            sin_bloque.append(mod.id)
    assert not sin_bloque, f"README sin bloque auto:contract: {sin_bloque}"


def test_auditoria_de_contrato_sin_deuda_no_declarada() -> None:
    from tools.modules.audit_contract import contract_issues

    issues = contract_issues()
    assert not issues, "\n".join(issues)


def test_el_dag_no_tiene_ciclos_y_cubre_todo_modulo_no_aislado() -> None:
    from modules.dag import build_dag

    dag = build_dag()
    assert dag.cycles == ()
    ids = {mod.id for mod in discover()}
    assert ids <= set(dag.modules)
    # El orden topológico es estable y respeta las aristas.
    order = dag.topological_order()
    index = {mid: i for i, mid in enumerate(order)}
    for producer, consumer, artifact in dag.edges:
        assert index[producer] < index[consumer], (
            f"{artifact}: {producer} debe ir antes que {consumer}")


def test_registro_generado_actualizado() -> None:
    from pathlib import Path

    from tools.modules import generate_registry

    root = Path(__file__).resolve().parents[1]
    data = generate_registry.build()
    expected = generate_registry.render_markdown(data)
    path_md = root / "docs" / "MODULE_REGISTRY.md"
    path_json = root / "docs" / "MODULE_REGISTRY.json"
    assert path_md.exists() and path_json.exists()
    assert path_md.read_text(encoding="utf-8") == expected, (
        "docs/MODULE_REGISTRY.md desactualizado; ejecuta "
        "tools/modules/generate_registry.py --write")
    saved = json.loads(path_json.read_text(encoding="utf-8"))
    assert saved["n_modules"] == data["n_modules"]
    assert saved["n_contract_complete"] == data["n_contract_complete"]
