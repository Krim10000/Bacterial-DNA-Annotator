"""Créditos por módulo: decoradores, declaraciones y registro de procedencia.

Comprueban que el vínculo módulo → fuente declarado en ``modules/credits.py``
solo usa IDs ``SRC:*`` del registro ``provenance/sources.tsv``, que la
cobertura es suficiente y que el decorador se aplica de verdad a los ``run_fn``
reales sin alterar su comportamiento.
"""
from __future__ import annotations

import pytest

from modules import credits
from modules.registry import discover


@pytest.fixture(autouse=True)
def _clean_credits():
    credits.reset()
    yield
    credits.reset()


def test_registro_de_fuentes_tiene_forma_valida() -> None:
    sources = credits.all_sources()
    assert len(sources) >= 50
    for row in sources:
        assert row["source_id"].startswith("SRC:"), row
        assert row["name"], row
        assert row["url"], row
        assert row["source_type"], row


def test_ids_de_credito_existen_en_el_registro() -> None:
    known = set(credits.source_ids())
    problems = []
    for mod in discover():
        for item in credits.credits_for(mod.id):
            if item["source_id"] not in known:
                problems.append(f"{mod.id}: {item['source_id']} desconocido")
            if not item.get("registered"):
                problems.append(
                    f"{mod.id}: {item['source_id']} no está registrado")
    assert not problems, "\n".join(problems)


def test_sin_fuentes_duplicadas_por_modulo() -> None:
    for mod in discover():
        ids = [item["source_id"] for item in credits.credits_for(mod.id)]
        assert len(ids) == len(set(ids)), f"{mod.id}: fuentes duplicadas"


def test_validate_limpio() -> None:
    assert credits.validate() == []


def test_cobertura_minima_de_creditos() -> None:
    report = credits.coverage()
    assert report["n_modules"] >= 80
    assert report["n_modules_with_credits"] >= 60
    assert report["n_modules_with_credits"] / report["n_modules"] >= 0.70
    # La deuda queda enumerada (no créditos inventados para cerrar el número).
    assert report["modules_without_credits"]
    assert all(isinstance(mid, str)
               for mid in report["modules_without_credits"])
    # Las fuentes usadas son un subconjunto del registro.
    assert set(report["sources_used"]) <= set(credits.source_ids())


def test_el_decorador_solo_adjunta_atributos() -> None:
    @credits.credit("SRC:pyrodigal", role="prueba")
    def funcion() -> int:
        return 42

    assert funcion() == 42  # no envuelve ni altera el resultado
    assert isinstance(funcion.__credits__, tuple)
    assert funcion.__credits__[0]["source_id"] == "SRC:pyrodigal"
    assert funcion.__credits__[0]["role"] == "prueba"
    # Se puede apilar.
    credits.credit("SRC:rfam", role="otra")(funcion)
    ids = {item["source_id"] for item in funcion.__credits__}
    assert ids == {"SRC:pyrodigal", "SRC:rfam"}


def test_decoradores_aplicados_a_run_fn_reales() -> None:
    import modules.annotation.module as annotation
    import modules.pockets.module as pockets

    def ids(module) -> set[str]:
        return {item["source_id"]
                for item in getattr(module.MODULE.run_fn, "__credits__", ())}

    assert "SRC:pyrodigal" in ids(annotation)
    assert {"SRC:p2rank", "SRC:fpocket"} <= ids(pockets)
    # Decorar no cambia el contrato ni la callabilidad.
    assert callable(annotation.MODULE.run_fn)
    assert annotation.MODULE.deliverable == "genome_annotation"


def test_declare_se_combina_con_el_resto() -> None:
    credits.declare("control_loops", "SRC:hmmer", role="declaración de prueba")
    try:
        ids = credits.module_sources("control_loops")
        assert "SRC:hmmer" in ids
        assert credits.validate() == []
    finally:
        credits.reset()
    assert "SRC:hmmer" not in credits.module_sources("control_loops")


def test_id_desconocido_es_error_de_validacion() -> None:
    credits.declare("annotation", "SRC:no_existe", role="inventada")
    try:
        problems = credits.validate()
        assert any("SRC:no_existe" in msg for msg in problems)
    finally:
        credits.reset()


def test_columna_module_del_tsv_se_respeta() -> None:
    hints = credits.provenance_module_hints()
    module_ids = {mod.id for mod in discover()}
    # Toda pista es un módulo real o una etapa histórica documentada.
    from tools.modules.sync_credits import _KNOWN_STAGES

    assert set(hints) - module_ids <= _KNOWN_STAGES
    # La pista histórica se refleja en los créditos del módulo.
    regulation = credits.module_sources("regulation")
    assert "SRC:regulondb" in regulation


def test_documentacion_de_creditos_actualizada() -> None:
    from pathlib import Path

    from tools.modules import sync_credits

    root = Path(__file__).resolve().parents[1]
    data = sync_credits.build()
    assert data["validation_problems"] == []
    expected_md = sync_credits.render_markdown(data)
    expected_json = sync_credits.render_json(data)
    assert (root / "docs" / "CREDITS_MODULES.md").read_text(
        encoding="utf-8") == expected_md, (
        "docs/CREDITS_MODULES.md desactualizado; ejecuta "
        "tools/modules/sync_credits.py --write")
    assert (root / "docs" / "CREDITS_MODULES.json").read_text(
        encoding="utf-8") == expected_json


def test_webapp_expone_module_sources_sin_streamlit() -> None:
    from webapp import credits as web_credits

    rows = web_credits.module_sources("annotation")
    assert rows
    ids = {item["source_id"] for item in rows}
    assert "SRC:pyrodigal" in ids
    assert all(item.get("source_id", "").startswith("SRC:") for item in rows)
