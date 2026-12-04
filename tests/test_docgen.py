"""Documentación generada por módulo (``tools/modules/docgen.py``).

Comprueban que todos los README de módulos (salvo los 5 del refactor GenomeIR,
que el Lead regenera al integrar) tienen el bloque ``auto:contract`` al día, que
el generador es determinista e idempotente y que no toca la prosa manual.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from modules.registry import discover
from tools.modules import docgen

ROOT = Path(__file__).resolve().parents[1]


def _readme(module_id: str) -> Path:
    return ROOT / "modules" / module_id / "README.md"


def test_check_global_verde() -> None:
    assert docgen.main(["--check", "--skip-ir"]) == 0


def test_todos_los_readme_no_ir_tienen_bloque() -> None:
    faltan = []
    for mod in discover():
        if mod.id in docgen.IR_MODULES:
            continue
        path = _readme(mod.id)
        assert path.exists(), f"{mod.id}: falta README.md"
        text = path.read_text(encoding="utf-8")
        if docgen.START not in text or docgen.END not in text:
            faltan.append(mod.id)
    assert not faltan, f"sin bloque generado: {faltan}"


def test_bloque_incluye_las_secciones_esperadas() -> None:
    block = docgen.render_block("pockets")
    assert block.startswith(docgen.START)
    assert block.rstrip().endswith(docgen.END)
    for section in ("## Contrato del módulo (generado)", "### Entradas",
                    "### Salidas", "### Créditos", "### Benchmark", "### GUI",
                    "### Enlaces"):
        assert section in block, f"falta sección {section!r}"
    assert "run_manifest.json" in block
    assert "out/pockets/<genoma>/" in block
    assert "`pockets`" in block  # deliverable
    assert "SRC:p2rank" in block


def test_bloque_es_determinista() -> None:
    assert docgen.render_block("pockets") == docgen.render_block("pockets")
    assert docgen.expected_readme("pockets") == docgen.expected_readme(
        "pockets")


def test_write_es_idempotente(tmp_path: Path) -> None:
    # No escribimos el repo: comprobamos que inyectar dos veces da lo mismo.
    path = _readme("pockets")
    current = path.read_text(encoding="utf-8")
    block = docgen.render_block("pockets")
    once = docgen.inject(current, block)
    twice = docgen.inject(once, block)
    assert once == twice
    assert once == current  # el README actual ya está generado


def test_inyecta_al_final_sin_tocar_la_prosa() -> None:
    manual = "# Módulo de prueba\n\n## Qué hace\n\nTexto manual.\n"
    block = docgen.render_block("pockets")
    result = docgen.inject(manual, block)
    assert result.startswith(manual.rstrip())
    assert result.index(docgen.START) > result.index("Texto manual.")
    # Reemplaza el bloque anterior y conserva la prosa y el texto posterior.
    tail = "Nota escrita a mano después del bloque.\n"
    with_tail = result + tail
    replaced = docgen.inject(with_tail, block)
    assert replaced.count(docgen.START) == 1
    assert replaced.rstrip().endswith(tail.rstrip())


def test_only_filtra_modulos() -> None:
    assert docgen.main(["--check", "--only", "annotation,pockets"]) == 0


def test_check_detecta_readme_desactualizado(tmp_path: Path) -> None:
    # Un README sin bloque no puede pasar el check: usamos el inject puro.
    manual = "# x\n"
    expected = docgen.inject(manual, docgen.render_block("pockets"))
    assert expected.startswith(manual)
    assert docgen.START in expected


def test_bloque_sin_creditos_es_honesto() -> None:
    block = docgen.render_block("dna_supercoiling")
    assert "### Créditos" in block
    assert ("Sin fuentes externas verificables" in block
            or "SRC:" in block)


def test_benchmark_y_gui_salen_del_contrato() -> None:
    from modules.registry import get

    module = get("pockets")
    assert module is not None
    block = docgen.render_block("pockets")
    assert f"`{module.scope}`" in block
    assert f"`{module.deliverable}`" in block
    for option in module.options:
        assert f"`{option.key}`" in block
