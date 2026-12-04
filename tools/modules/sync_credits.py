#!/usr/bin/env python3
"""Sincroniza la documentación de créditos por módulo.

Genera ``docs/CREDITS_MODULES.md`` (tabla módulo → fuentes, cobertura y deuda)
y ``docs/CREDITS_MODULES.json`` (misma información, machine-readable) a partir
de:

- ``modules/credits.py``: decoradores ``@credit``, ``declare()`` y la columna
  ``module`` de ``provenance/sources.tsv``;
- ``modules.registry.discover()``: nombres y categorías de los módulos.

El JSON es el que consume la página de créditos de la GUI
(``webapp/credits.py::module_sources``) con respaldo a ``modules.credits`` y al
TSV si falta.

Uso
---
    python3 tools/modules/sync_credits.py --write
    python3 tools/modules/sync_credits.py --check   # exit 1 si desactualizado

``--check`` también falla si ``modules.credits.validate()`` reporta IDs
desconocidos o duplicados: la documentación y el registro deben coincidir.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

DOC_MD = ROOT / "docs" / "CREDITS_MODULES.md"
DOC_JSON = ROOT / "docs" / "CREDITS_MODULES.json"


def build() -> dict[str, Any]:
    from modules import credits
    from modules.artifacts import UNREGISTERED_ARTIFACTS
    from modules.registry import discover

    modules = sorted(discover(), key=lambda m: (m.category, m.order, m.id))
    known_ids = {mod.id for mod in modules}
    rows: list[dict[str, Any]] = []
    with_credits: list[str] = []
    without: list[str] = []
    for mod in modules:
        items = credits.credits_for(mod.id)
        sources = [{
            "source_id": item["source_id"],
            "name": item["name"],
            "role": item["role"],
            "origin": item["origin"],
            "url": item["url"],
            "license": item["license"],
            "source_type": item["source_type"],
        } for item in items]
        row = {
            "id": mod.id,
            "name": mod.name,
            "category": mod.category,
            "scope": mod.scope,
            "n_sources": len(sources),
            "sources": sources,
        }
        rows.append(row)
        (with_credits if sources else without).append(mod.id)
    hints = credits.provenance_module_hints()
    unknown_hints = {hint: ids for hint, ids in hints.items()
                     if hint not in known_ids and hint not in _KNOWN_STAGES}
    problems = credits.validate()
    return {
        "generated_from": (
            "modules.credits.credits_for() (decoradores @credit + declare + "
            "provenance/sources.tsv) + modules.registry.discover()"),
        "n_modules": len(rows),
        "n_modules_with_credits": len(with_credits),
        "n_modules_without_credits": len(without),
        "coverage": round(len(with_credits) / len(rows), 4) if rows else 0.0,
        "n_sources": len(credits.all_sources()),
        "validation_problems": problems,
        "modules_without_credits": without,
        "unused_sources": list(credits.unused_sources()),
        "provenance_hints": hints,
        "provenance_unknown_hints": unknown_hints,
        "unregistered_artifacts": sorted(UNREGISTERED_ARTIFACTS),
        "modules": rows,
    }


#: Pistas históricas de la columna ``module`` que no son IDs de módulo pero
#: describen etapas/categorías conocidas (no son deuda por sí mismas).
_KNOWN_STAGES = frozenset({
    "curation", "rescue", "catalytic_funnel", "regulatory", "structural",
    "operons",
})


def render_markdown(data: dict[str, Any]) -> str:
    lines: list[str] = [
        "# Créditos por módulo",
        "",
        "> **Última modificación:** 2026-12-01",
        "> **Generado automáticamente.** No editar a mano: regenerar con",
        "> `python3 tools/modules/sync_credits.py --write`.",
        "",
        "Este documento responde una pregunta que ni `CREDITOS.md` ni la GUI "
        "respondían solos: **¿qué fuentes respaldan cada módulo?** La fuente de "
        "verdad es `provenance/sources.tsv`; el vínculo módulo → fuente lo "
        "declaran los decoradores `@credit` de `module.py` y, como pista "
        "histórica, la columna `module` del TSV.",
        "",
        "## Resumen",
        "",
        f"- Módulos: **{data['n_modules']}**",
        f"- Con al menos una fuente acreditada: "
        f"**{data['n_modules_with_credits']}** "
        f"({data['coverage'] * 100:.0f} %)",
        f"- Sin crédito verificado: **{data['n_modules_without_credits']}**",
        f"- Fuentes en el registro: **{data['n_sources']}**",
        f"- Problemas de validación: **{len(data['validation_problems'])}**",
        "",
        "## Módulos y fuentes",
        "",
        "| Módulo | Categoría | Fuentes |",
        "|---|---|---|",
    ]
    for row in data["modules"]:
        if row["sources"]:
            names = "<br>".join(
                f"`{item['source_id']}`"
                + (f" — {item['name']}" if item["name"] else "")
                + (f" · {item['role']}" if item["role"] else "")
                for item in row["sources"])
        else:
            names = "— (sin crédito verificado)"
        lines.append(f"| `{row['id']}` | {row['category']} | {names} |")
    lines += [
        "",
        "## Módulos sin crédito verificado",
        "",
        "No se inventan fuentes: estos módulos no tienen una fila de "
        "`provenance/sources.tsv` ni un decorador `@credit` que los respalde. "
        "La deuda queda visible para cerrarla módulo a módulo.",
        "",
    ]
    if data["modules_without_credits"]:
        lines += [f"- `{mid}`" for mid in data["modules_without_credits"]]
    else:
        lines.append("Ninguno.")
    lines += [
        "",
        "## Fuentes del registro sin uso declarado",
        "",
        "Filas de `provenance/sources.tsv` que ningún módulo acredita. Pueden "
        "ser dependencias de scripts históricos, de la capa de curaduría o "
        "fuentes pendientes de conectar a un módulo.",
        "",
    ]
    if data["unused_sources"]:
        lines += [f"- `{sid}`" for sid in data["unused_sources"]]
    else:
        lines.append("Ninguna.")
    lines += [
        "",
        "## Pistas de procedencia que no son módulos",
        "",
        "La columna `module` del TSV es histórica y a veces nombra etapas "
        "(no IDs de `modules/`). Se conservan como pistas; no son enlaces "
        "válidos por sí mismas.",
        "",
    ]
    if data["provenance_unknown_hints"]:
        for hint, ids in sorted(data["provenance_unknown_hints"].items()):
            lines.append(f"- `{hint}`: " + ", ".join(f"`{sid}`" for sid in ids))
    else:
        lines.append("Ninguna.")
    lines += [
        "",
        "## Deuda de artefactos fuera del registro",
        "",
        "Artefactos lógicos citados por el contrato de los módulos que todavía "
        "no tienen `ArtifactSpec` (viven en `out_root` o son recursos externos "
        "sin catalogar). Se listan en `modules/artifacts.py::"
        "UNREGISTERED_ARTIFACTS` y se explican en `docs/MODULE_CONTRACT.md`.",
        "",
        f"Total: **{len(data['unregistered_artifacts'])}** artefactos.",
        "",
    ]
    lines += [f"- `{aid}`" for aid in data["unregistered_artifacts"]]
    lines += [
        "",
        "## Cómo mantenerlo",
        "",
        "1. Si un módulo usa una herramienta o base de datos, añádela antes a "
        "`provenance/sources.tsv` (con `SRC:...`) y actualiza la tabla «Qué usa "
        "cada módulo» de `CREDITOS.md`.",
        "2. Decora la función `run_fn` con `@credit(\"SRC:...\", role=\"...\")` "
        "en `modules/<id>/module.py`; para `run_fn` generados usa "
        "`modules.credits.declare()`.",
        "3. Regenera con `python3 tools/modules/sync_credits.py --write` y "
        "comprueba `--check` en CI.",
        "4. No acredites una herramienta que el módulo no ejecuta: es preferible "
        "dejar el módulo sin crédito y anotar la deuda.",
        "",
    ]
    return "\n".join(lines) + "\n"


def render_json(data: dict[str, Any]) -> str:
    return json.dumps(data, ensure_ascii=False, indent=2) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true")
    group.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    data = build()
    if data["validation_problems"]:
        for problem in data["validation_problems"]:
            print(f"ERROR créditos: {problem}")
        return 1
    md = render_markdown(data)
    js = render_json(data)
    if args.write:
        DOC_MD.write_text(md, encoding="utf-8")
        DOC_JSON.write_text(js, encoding="utf-8")
        print(f"escrito {DOC_MD.relative_to(ROOT)} y "
              f"{DOC_JSON.relative_to(ROOT)}")
        print(f"módulos con créditos: {data['n_modules_with_credits']}/"
              f"{data['n_modules']}")
        return 0
    problems = []
    for path, expected in ((DOC_MD, md), (DOC_JSON, js)):
        current = path.read_text(encoding="utf-8") if path.exists() else ""
        if current != expected:
            problems.append(f"{path.relative_to(ROOT)} desactualizado")
    for problem in problems:
        print(f"DESACTUALIZADO {problem}")
    if problems:
        print("ejecuta python3 tools/modules/sync_credits.py --write")
        return 1
    print("créditos por módulo al día")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
