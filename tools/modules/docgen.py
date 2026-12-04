#!/usr/bin/env python3
"""Genera el bloque de contrato de cada ``modules/<id>/README.md``.

Cada ficha de módulo mezcla prosa escrita a mano (qué hace, límites, ejemplos)
con datos que **sí** se pueden derivar del código: el contrato del módulo
(``Module``), sus entradas/salidas, los créditos de ``provenance/sources.tsv``,
el benchmark declarado y las opciones que la GUI dibuja sola.

Este generador no reescribe la prosa: inserta un bloque delimitado al final de
cada README, entre::

    <!-- auto:contract:start -->
    ...
    <!-- auto:contract:end -->

Si los marcadores no existen, los añade al final del archivo (y no toca nada
más). El bloque es determinista (sin fechas ni hashes) para que ``--check`` sea
estable en CI.

Uso
---
    python3 tools/modules/docgen.py --write            # todos los módulos
    python3 tools/modules/docgen.py --check            # exit 1 si falta algo
    python3 tools/modules/docgen.py --write --only annotation,pockets
    python3 tools/modules/docgen.py --write --skip-ir # sin los 5 de GenomeIR

El bloque incluye: Contrato (scope, modes, input_kind, consumes, produces,
deliverable), Entradas, Salidas (convención ``out/<id>/<genoma>/`` y
``run_manifest.json``), Créditos (``modules/credits.py``), Benchmark
(``benchmarks/registry.tsv``), GUI (autodescubierta, nº de opciones) y enlaces.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import Any, Iterable

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

MODULES_DIR = ROOT / "modules"
BENCHMARKS_TSV = ROOT / "benchmarks" / "registry.tsv"
START = "<!-- auto:contract:start -->"
END = "<!-- auto:contract:end -->"

#: Módulos del refactor GenomeIR (task-1): el Lead corre el docgen global al
#: integrar; hasta entonces se pueden saltar con ``--skip-ir``.
IR_MODULES: frozenset[str] = frozenset({
    "genome_ir", "control_loops", "regulatory_cycles",
    "case_template_transfer", "operon_regulator_candidates",
})

INPUT_KIND_HELP = {
    "fasta": "FASTA (uno o varios; `.fna`, `.fa`, `.fasta`, `.fas`, `.gz`).",
    "genome": "id del genoma activo (lo elige la GUI).",
    "proteins": "proteínas ya traducidas (`[{\"id\", \"aa\"}]`).",
    "structure": "estructura 3D (`.pdb`, `.ent`, `.cif`, `.mmcif`), una o varias.",
    None: "sin entrada de archivo: lee catálogo/proyecto o recibe `None`.",
}

SCOPE_HELP = {
    "species": "solo especie activa (genoma/FASTA/proteínas).",
    "catalog": "solo catálogo precalculado; no usa especie activa.",
    "catalog_species": "especie activa + catálogo del proyecto.",
    "reference_species": "especie activa + referencia/modelo externo.",
    "benchmark": "evaluación sobre referencia; no usa especie activa.",
}
MODE_HELP = {
    "catalog": "Catálogo",
    "species": "Especie",
    "comparative": "Comparativo",
    "benchmark": "Benchmark",
}


# ---------------------------------------------------------------------------
# Datos auxiliares
# ---------------------------------------------------------------------------
def load_benchmarks() -> dict[str, list[dict[str, str]]]:
    """``module`` -> filas de ``benchmarks/registry.tsv``."""
    out: dict[str, list[dict[str, str]]] = {}
    try:
        with BENCHMARKS_TSV.open(newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                mid = (row.get("module") or "").strip()
                if mid:
                    out.setdefault(mid, []).append(row)
    except OSError:
        return {}
    return out


def artifact_info(artifact_id: str) -> dict[str, Any]:
    """Dónde vive un artefacto: `data/`, `out/` o deuda declarada."""
    from modules.artifacts import DEFAULT_REGISTRY, UNREGISTERED_ARTIFACTS
    from modules.planner import OUT_ARTIFACTS

    spec = DEFAULT_REGISTRY.get(artifact_id)
    if spec is not None:
        return {
            "id": artifact_id,
            "location": f"data/{spec.path_template}",
            "kind": spec.kind,
            "description": spec.description,
            "registered": True,
            "root": "data",
        }
    template = OUT_ARTIFACTS.get(artifact_id)
    if template:
        return {
            "id": artifact_id,
            "location": f"out/{template.format(genome='<genoma>')}",
            "kind": "out",
            "description": "salida lógica bajo `out_root` (sin `ArtifactSpec`).",
            "registered": True,
            "root": "out",
        }
    if artifact_id in UNREGISTERED_ARTIFACTS:
        return {
            "id": artifact_id,
            "location": "out/<módulo>/<genoma>/ (id lógico)",
            "kind": "logical",
            "description": "artefacto lógico sin `ArtifactSpec`; deuda "
                           "declarada en `modules/artifacts.py`.",
            "registered": False,
            "root": "out",
        }
    return {
        "id": artifact_id,
        "location": "?",
        "kind": "unknown",
        "description": "artefacto no registrado ni declarado como deuda.",
        "registered": False,
        "root": "?",
    }


def resolve_credits(module_id: str) -> list[dict[str, Any]]:
    try:
        from modules.credits import credits_for

        return list(credits_for(module_id))
    except Exception:  # noqa: BLE001 - la documentación no debe romper
        return []


# ---------------------------------------------------------------------------
# Render del bloque
# ---------------------------------------------------------------------------
def _md_table(headers: tuple[str, ...], rows: Iterable[tuple[str, ...]]) -> list[str]:
    lines = ["| " + " | ".join(headers) + " |",
             "|" + "|".join("---" for _ in headers) + "|"]
    for row in rows:
        cells = [str(cell).replace("|", "\\|").replace("\n", " ")
                 for cell in row]
        lines.append("| " + " | ".join(cells) + " |")
    return lines


def _artifact_rows(module_id: str, artifacts: Iterable[str],
                   *, produced: bool) -> list[tuple[str, str, str]]:
    rows: list[tuple[str, str, str]] = []
    for artifact_id in artifacts:
        info = artifact_info(artifact_id)
        note = info["description"] or ""
        if info["kind"] == "logical" and not produced:
            note = "entrada lógica sin `ArtifactSpec` (deuda declarada)."
        if info["kind"] == "unknown":
            note = "**falta registrar o declarar la deuda**."
        rows.append((f"`{artifact_id}`", f"`{info['location']}`", note))
    return rows


def render_block(module_id: str) -> str:
    """Bloque generado para un módulo, sin tocar el README."""
    from modules.registry import get

    module = get(module_id)
    if module is None:
        raise KeyError(f"módulo desconocido: {module_id}")
    benchmarks = load_benchmarks().get(module_id, [])
    credits = resolve_credits(module_id)
    options = tuple(module.options)
    lines: list[str] = [START, ""]
    lines.append("## Contrato del módulo (generado)")
    lines.append("")
    lines.append("> Generado por `tools/modules/docgen.py` a partir de "
                 "`module.py`, `modules/artifacts.py`, "
                 "`provenance/sources.tsv` y `benchmarks/registry.tsv`.")
    lines.append("> No editar a mano: edita el contrato y ejecuta "
                 "`python3 tools/modules/docgen.py --write`.")
    lines.append("")
    lines += _md_table(
        ("Campo", "Valor"),
        (
            ("`id`", f"`{module.id}`"),
            ("`name`", module.name),
            ("`version`", f"`{module.version}`"),
            ("`scope`", f"`{module.scope}` — {SCOPE_HELP.get(module.scope, '')}"),
            ("`modes`", " · ".join(f"`{m}` ({MODE_HELP.get(m, m)})"
                                   for m in module.modes)),
            ("`input_kind`",
             f"`{module.input_kind}` — "
             f"{INPUT_KIND_HELP.get(module.input_kind, '')}"
             if module.input_kind else
             f"`None` — {INPUT_KIND_HELP[None]}"),
            ("`deliverable`", f"`{module.deliverable}`"),
            ("`experimental`", "sí" if module.experimental else "no"),
            ("`gpu`", "sí" if module.gpu else "no"),
        ))
    lines.append("")
    lines.append("### Entradas")
    lines.append("")
    if module.consumes:
        lines += _md_table(("Artefacto", "Dónde vive", "Nota"),
                           _artifact_rows(module.id, module.consumes,
                                          produced=False))
    else:
        lines.append("Sin artefactos de entrada declarados "
                     "(el módulo recibe `None` o solo usa el genoma activo).")
    lines.append("")
    lines.append("### Salidas")
    lines.append("")
    if module.produces:
        lines += _md_table(("Artefacto", "Dónde vive", "Nota"),
                           _artifact_rows(module.id, module.produces,
                                          produced=True))
    else:
        lines.append("Sin artefactos de salida declarados.")
    lines.append("")
    lines.append(f"- **Principal** (`deliverable`): `{module.deliverable}`.")
    lines.append(f"- **Carpeta de ejecución**: `out/{module.id}/<genoma>/` "
                 "(o `out/" + module.id + "/` si la salida no es por genoma).")
    lines.append("- **Manifiesto**: cada ejecución deja `run_manifest.json` "
                 "con el contrato, las opciones, las entradas, las salidas, "
                 "las métricas y los créditos (ver `modules/store.py`).")
    unregistered = [a for a in module.produces
                    if not artifact_info(a)["registered"]]
    if unregistered:
        lines.append("- **Deuda de registro**: "
                     + ", ".join(f"`{a}`" for a in unregistered)
                     + " son ids lógicos fuera de `data_root`; ver "
                     "`docs/MODULE_CONTRACT.md`.")
    lines.append("")
    lines.append("### Créditos")
    lines.append("")
    if credits:
        for item in credits:
            name = item.get("name") or item["source_id"]
            role = item.get("role") or ""
            origin = {"provenance": "registro de procedencia",
                      "decorator": "decorador `@credit`",
                      "declared": "declaración programática"}.get(
                          item.get("origin", ""), "")
            detail = f" — {role}" if role else ""
            if origin:
                detail += f" ({origin})"
            url = item.get("url") or ""
            if url:
                lines.append(f"- **{name}** (`{item['source_id']}`)"
                             f"{detail} · [{url}]({url})")
            else:
                lines.append(f"- **{name}** (`{item['source_id']}`){detail}")
    else:
        lines.append("Sin fuentes externas verificables para este módulo. "
                     "No se inventan créditos: la deuda está documentada en "
                     "`docs/CREDITS_MODULES.md`.")
    lines.append("")
    lines.append("### Benchmark")
    lines.append("")
    if benchmarks:
        lines += _md_table(
            ("Estado", "Dataset", "Métrica", "Valor", "Fuente"),
            tuple((row.get("status", ""), row.get("dataset", ""),
                   row.get("metric", ""), row.get("value", ""),
                   f"`{row.get('source', '')}`") for row in benchmarks))
    else:
        lines.append("Sin entrada en `benchmarks/registry.tsv`.")
    lines.append("")
    lines.append("### GUI")
    lines.append("")
    keys = ", ".join(f"`{o.key}`" for o in options) or "sin opciones"
    lines.append("- Autodescubierto en la página **Módulos** "
                 "(`modules/registry.py`); no hay registro central que editar.")
    lines.append(f"- **{len(options)} opciones**: {keys}.")
    lines.append(f"- Botón de ejecución: «{module.run_label}»; "
                 f"`input_kind={module.input_kind}`.")
    lines.append("")
    lines.append("### Enlaces")
    lines.append("")
    lines.append("- [`module.py`](module.py) — contrato y ejecución.")
    lines.append("- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) "
                 "— plantilla y ciclo de vida de un módulo.")
    lines.append("- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) "
                 "— registro generado (contrato + DAG).")
    lines.append("- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) "
                 "— créditos por módulo y cobertura.")
    lines.append("- [`provenance/sources.tsv`](../../provenance/sources.tsv) "
                 "— registro de fuentes.")
    lines.append("")
    lines.append(END)
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Inyección en README
# ---------------------------------------------------------------------------
def inject(readme_text: str, block: str) -> str:
    """Inserta/reemplaza el bloque autogenerado; no toca la prosa manual."""
    if START in readme_text and END in readme_text:
        before = readme_text.split(START, 1)[0]
        tail = readme_text.split(END, 1)[1].lstrip("\n")
        body = block + ("\n" + tail if tail else "")
        return before.rstrip() + "\n\n" + body
    text = readme_text.rstrip()
    return (text + "\n\n" + block) if text else block


def expected_readme(module_id: str) -> str:
    path = MODULES_DIR / module_id / "README.md"
    current = path.read_text(encoding="utf-8") if path.exists() else ""
    return inject(current, render_block(module_id))


def write_module(module_id: str) -> bool:
    path = MODULES_DIR / module_id / "README.md"
    new = expected_readme(module_id)
    current = path.read_text(encoding="utf-8") if path.exists() else ""
    if new == current:
        return False
    path.write_text(new, encoding="utf-8")
    return True


def check_module(module_id: str) -> str | None:
    path = MODULES_DIR / module_id / "README.md"
    if not path.exists():
        return f"{module_id}: falta README.md"
    try:
        new = expected_readme(module_id)
    except Exception as exc:  # noqa: BLE001 - se reporta como desactualizado
        return f"{module_id}: no se pudo generar el bloque ({exc})"
    current = path.read_text(encoding="utf-8")
    if new != current:
        return f"{module_id}: README desactualizado"
    return None


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _target_ids(only: str | None, skip_ir: bool) -> list[str]:
    from modules.registry import discover

    ids = [mod.id for mod in discover()]
    if only:
        wanted = [part.strip() for part in only.split(",") if part.strip()]
        missing = sorted(set(wanted) - set(ids))
        if missing:
            raise SystemExit(f"módulos desconocidos: {missing}")
        ids = wanted
    elif skip_ir:
        ids = [mid for mid in ids if mid not in IR_MODULES]
    return ids


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true",
                       help="escribe el bloque en cada README")
    group.add_argument("--check", action="store_true",
                       help="exit 1 si algún README está desactualizado")
    ap.add_argument("--only", metavar="ID[,ID...]",
                    help="limita la acción a esos módulos")
    ap.add_argument("--skip-ir", action="store_true",
                    help="omite los 5 módulos del refactor GenomeIR")
    args = ap.parse_args(argv)
    ids = _target_ids(args.only, args.skip_ir)
    if args.write:
        changed = 0
        for mid in ids:
            try:
                if write_module(mid):
                    changed += 1
            except Exception as exc:  # noqa: BLE001
                print(f"ERROR {mid}: {exc}")
                return 1
        print(f"{len(ids)} módulos revisados; {changed} README actualizados")
        return 0
    problems = [msg for msg in (check_module(mid) for mid in ids) if msg]
    for msg in problems:
        print(f"DESACTUALIZADO {msg}")
    if problems:
        print(f"{len(problems)} README desactualizados; ejecuta --write")
        return 1
    print(f"{len(ids)} README al día")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
