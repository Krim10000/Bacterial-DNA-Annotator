#!/usr/bin/env python3
"""Genera un registro de módulos/artefactos desde el contrato.

Uso:
    python3 tools/modules/generate_registry.py --write
    python3 tools/modules/generate_registry.py --check

No edita módulos ni benchmarks. Genera ``docs/MODULE_REGISTRY.md`` y
``docs/MODULE_REGISTRY.json`` para revisar el contrato y el DAG derivado. El
registro incluye, por módulo, ``deliverable``, ``input_kind``, la cobertura de
créditos (``modules/credits.py``) y los artefactos producidos que aún no están
en el catálogo (deuda declarada).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
import sys
sys.path.insert(0, str(ROOT))

from modules.artifacts import (  # noqa: E402
    DEFAULT_REGISTRY,
    UNREGISTERED_ARTIFACTS,
)
from modules.credits import credits_for  # noqa: E402
from modules.graph import plan  # noqa: E402
from modules.planner import OUT_ARTIFACTS  # noqa: E402
from modules.registry import discover  # noqa: E402


def build() -> dict:
    modules = []
    known_artifacts = set(DEFAULT_REGISTRY.ids)
    out_artifacts = set(OUT_ARTIFACTS)
    declared_debt = set(UNREGISTERED_ARTIFACTS)
    n_credits = 0
    for module in sorted(discover(), key=lambda m: (m.order, m.id)):
        produces = tuple(getattr(module, "produces", ()) or ())
        consumes = tuple(getattr(module, "consumes", ()) or ())
        missing_produced = [a for a in produces if a not in known_artifacts]
        undeclared = [a for a in missing_produced
                      if a not in out_artifacts and a not in declared_debt]
        sources = credits_for(module.id)
        if sources:
            n_credits += 1
        modules.append({
            "id": module.id,
            "name": module.name,
            "order": module.order,
            "category": module.category,
            "scope": module.scope,
            "modes": list(module.modes),
            "version": module.version,
            "input_kind": module.input_kind,
            "consumes": list(consumes),
            "produces": list(produces),
            "deliverable": module.deliverable,
            "missing_produced_artifacts": missing_produced,
            "undeclared_artifacts": undeclared,
            "credits": {
                "n_sources": len(sources),
                "sources": [item["source_id"] for item in sources],
            },
            "has_readme_contract": (ROOT / "modules" / module.id
                                    / "README.md").exists(),
        })
    policies = plan()
    return {
        "n_modules": len(modules),
        "n_artifacts": len(DEFAULT_REGISTRY),
        "n_contract_complete": sum(
            1 for m in modules
            if m["deliverable"] and m["consumes"] and m["produces"]),
        "n_with_credits": n_credits,
        "n_unregistered_artifacts": len(declared_debt),
        "modules": modules,
        "policies": policies,
        "generated_from": (
            "modules.registry.discover() + modules.artifacts.DEFAULT_REGISTRY "
            "+ modules.credits.credits_for()"),
    }


def render_markdown(data: dict) -> str:
    lines = [
        "# Registro generado de módulos y artefactos",
        "",
        "> **Última modificación:** 2026-12-01",
        "> **Generado automáticamente.** No editar a mano.",
        "> Regenerar con `python3 tools/modules/generate_registry.py --write`.",
        "> Plantilla y ciclo de vida del contrato: "
        "[`MODULE_CONTRACT.md`](MODULE_CONTRACT.md).",
        "",
        f"- Módulos: **{data['n_modules']}** "
        f"(contrato completo: **{data['n_contract_complete']}**)",
        f"- Artefactos registrados en `data_root`: **{data['n_artifacts']}**",
        f"- Artefactos lógicos declarados como deuda: "
        f"**{data['n_unregistered_artifacts']}**",
        f"- Módulos con al menos una fuente acreditada: "
        f"**{data['n_with_credits']}** (ver "
        "[`CREDITS_MODULES.md`](CREDITS_MODULES.md))",
        "",
        "## Módulos",
        "",
        "| orden | id | scope | input_kind | deliverable | produce | "
        "falta artefacto | créditos |",
        "|---:|---|---|---|---|---|---|---:|",
    ]
    for m in data["modules"]:
        missing = ", ".join(m["missing_produced_artifacts"]) or "—"
        produces = ", ".join(m["produces"]) or "—"
        modes = ", ".join(m["modes"])
        credits = m["credits"]["n_sources"]
        lines.append(
            f"| {m['order']} | `{m['id']}` | {m['scope']} ({modes}) | "
            f"{m['input_kind'] or '—'} | `{m['deliverable']}` | {produces} | "
            f"{missing} | {credits} |")
    undeclared = [m for m in data["modules"] if m["undeclared_artifacts"]]
    lines += ["", "## Deuda de artefactos no declarada", ""]
    if undeclared:
        for m in undeclared:
            lines.append(f"- `{m['id']}`: "
                         + ", ".join(f"`{a}`" for a in
                                     m["undeclared_artifacts"]))
    else:
        lines.append("Ninguna: todo artefacto producido está registrado en "
                     "`modules/artifacts.py` o declarado en "
                     "`UNREGISTERED_ARTIFACTS`.")
    lines += ["", "## Políticas derivadas", "",
              "| id | modo | after |", "|---|---|---|"]
    for p in data["policies"]:
        lines.append(f"| `{p['id']}` | {p['mode']} | "
                     f"{', '.join(p['after']) or '—'} |")
    return "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    data = build()
    md = render_markdown(data)
    path_md = ROOT / "docs" / "MODULE_REGISTRY.md"
    path_json = ROOT / "docs" / "MODULE_REGISTRY.json"
    if args.write:
        path_md.write_text(md, encoding="utf-8")
        path_json.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n",
                             encoding="utf-8")
        print(f"escrito {path_md.relative_to(ROOT)} y "
              f"{path_json.relative_to(ROOT)}")
        print(f"contrato completo: {data['n_contract_complete']}/"
              f"{data['n_modules']}; con créditos: "
              f"{data['n_with_credits']}/{data['n_modules']}")
        return 0
    if args.check:
        current = path_md.read_text(encoding="utf-8") if path_md.exists() else ""
        if current != md:
            print("MODULE_REGISTRY.md desactualizado; ejecuta --write")
            return 1
        print("registro actualizado")
        return 0
    print(md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
