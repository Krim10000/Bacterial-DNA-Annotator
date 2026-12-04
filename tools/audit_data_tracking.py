#!/usr/bin/env python3
"""Audita qué archivos de ``data/`` están trackeados en Git y los clasifica.

El proyecto no publica los datos del catálogo: licencias de terceros, tamaño y
capacidad de regeneración hacen que deban vivir fuera del repositorio. Este
script deja un inventario reproducible y una política explícita:

- ``licencia``: bases que requieren aceptación y no se redistribuyen
  (RegulonDB, KEGG, DoriC, STRING, DBTBS, PRODORIC, RegPrecise…). La GUI las
  gestiona en ``webapp/licenses.py`` + ``Sistema → Estado``.
- ``publico_descargable``: bases públicas que se bajan desde su fuente
  (UniProt/Swiss-Prot, Rhea, NCBI, Rfam, ORCA…) con checksum y comando.
- ``generado``: tablas/derivados del pipeline que se regeneran con scripts.
- ``redistribuible``: demos pequeños que sí pueden acompañar al repositorio.
- ``desconocido``: a revisar; no debería quedarse en Git sin justificación.

Uso::

    python -m tools.audit_data_tracking --write docs/DATA_TRACKING_AUDIT.md
    python -m tools.audit_data_tracking --json
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from dataclasses import asdict, dataclass
from datetime import date
from pathlib import Path
from typing import Iterable, Sequence

PROJECT_ROOT = Path(__file__).resolve().parents[1]

CATEGORIES: tuple[str, ...] = (
    "licencia",
    "publico_descargable",
    "generado",
    "redistribuible",
    "desconocido",
)

#: Qué hacer con cada categoría (se imprime en el informe).
ACTIONS: dict[str, str] = {
    "licencia": (
        "Mantener fuera de Git. La GUI muestra términos, registra la "
        "aceptación en out/licenses/acceptances.json y luego descarga o abre "
        "el portal (webapp/licenses.py)."),
    "publico_descargable": (
        "Fuera de Git; descargar con setup_data/doctor y verificar checksum. "
        "No fragmentar ni redistribuir."),
    "generado": (
        "Fuera de Git; regenerar con los scripts del pipeline. Nunca "
        "commitear derivados."),
    "redistribuible": (
        "Puede ir en Git si es pequeño y no contiene datos de terceros "
        "restingidos."),
    "desconocido": (
        "Revisar a mano: si es dato derivado/licenciado, sacarlo de Git; si "
        "es un demo propio, documentarlo."),
}

#: Prefijos de archivos de bases con licencia (nunca se redistribuyen).
LICENSE_PREFIXES: tuple[str, ...] = (
    "data/doric/",
    "data/doric_ground_truth.json",
    "data/doric14.tar.gz",
    "data/doric12.1.rar",
    "data/regulondb/",
    "data/kegg/",
    "data/dbtbs/",
    "data/bsgatlas/",
    "data/operon_finder/string",
    "data/regulatory/external/prodoric/",
    "data/regprecise/",
)

#: Prefijos de bases públicas descargables o con downloader propio.
PUBLIC_PREFIXES: tuple[str, ...] = (
    "data/annotations/",       # NCBI Datasets
    "data/db/",                # UniProt/Swiss-Prot, Foldseek, Bakta/DFAST
    "data/models/",            # ORCA
    "data/reactions/",         # Rhea
    "data/rfam_models/",       # Rfam
    "data/taxonomy/",          # NCBI taxonomy
)

#: Prefijos de tablas/derivados propios del pipeline.
GENERATED_PREFIXES: tuple[str, ...] = (
    "data/metabolism/",
    "data/mobile_typing/",
    "data/membrane/",
    "data/marker_validation/",
    "data/benchmark/",
    "data/chains/",
    "data/orca_predictions/",
    "data/orca_predictions_fix/",
    "data/orca_predictions.json",
    "data/mobile_defense/",
    "data/mobile_elements.json",
    "data/defense_systems.json",
    "data/defense_virulence.json",
    "data/architecture_annotations.json",
    "data/annotations_ab_initio/",
    "data/rna_annotations/",
    "data/tokenizer/",
)

#: Archivos pequeños que sí pueden publicarse como demo.
REDISTRIBUTABLE_FILES: tuple[str, ...] = (
    "data/README.md",
    "data/annotations/demo_genomic.fna",
    "data/annotations/demo.gff",
    "data/mock_annotations.gff3",
    "data/test_ecoli.gbff",
)


@dataclass(frozen=True)
class Entry:
    path: str
    category: str
    size: int


@dataclass(frozen=True)
class Summary:
    category: str
    n_files: int
    size: int

    @property
    def size_mb(self) -> float:
        return round(self.size / 1048576, 2)


def classify(path: str) -> str:
    """Clasifica una ruta ``data/...`` según la política del proyecto."""
    normalized = path.replace("\\", "/").lstrip("./")
    if normalized in REDISTRIBUTABLE_FILES:
        return "redistribuible"
    for prefix in LICENSE_PREFIXES:
        if normalized == prefix or normalized.startswith(prefix):
            return "licencia"
    for prefix in PUBLIC_PREFIXES:
        if normalized == prefix or normalized.startswith(prefix):
            return "publico_descargable"
    for prefix in GENERATED_PREFIXES:
        if normalized == prefix or normalized.startswith(prefix):
            return "generado"
    return "desconocido"


def _git(project_root: Path, *args: str) -> str:
    result = subprocess.run(
        ["git", "-C", str(project_root), *args],
        capture_output=True, text=True, check=False,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"git {' '.join(args)} falló: {result.stderr.strip()}")
    return result.stdout


def tracked_data_paths(project_root: Path) -> list[str]:
    """Rutas de ``data/`` trackeadas, relativas al proyecto."""
    if not (project_root / ".git").exists() and not _inside_git(project_root):
        return []
    try:
        raw = _git(project_root, "ls-files", "-z", "--", "data")
    except RuntimeError:
        return []
    paths = [item for item in raw.split("\0") if item]
    # ``git -C <proyecto> ls-files`` puede devolver rutas con prefijo del repo
    # padre; nos quedamos con el tramo desde ``data/``.
    normalized: list[str] = []
    for path in paths:
        parts = path.split("/")
        if "data" in parts:
            index = parts.index("data")
            normalized.append("/".join(parts[index:]))
        else:
            normalized.append(path)
    return sorted(set(normalized))


def _inside_git(project_root: Path) -> bool:
    try:
        _git(project_root, "rev-parse", "--is-inside-work-tree")
        return True
    except (RuntimeError, FileNotFoundError):
        return False


def large_tracked_outside_data(project_root: Path,
                               threshold: int = 100 * 1024 * 1024
                               ) -> list[tuple[int, str]]:
    """Archivos trackeados >umbral fuera de ``data/`` (para el informe)."""
    try:
        raw = _git(project_root, "ls-files", "-z")
    except RuntimeError:
        return []
    found: list[tuple[int, str]] = []
    for item in raw.split("\0"):
        if not item or "/data/" in f"/{item}":
            continue
        path = project_root / item
        try:
            size = path.stat().st_size
        except OSError:
            continue
        if size > threshold:
            found.append((size, item))
    return sorted(found, reverse=True)


def scan(project_root: Path = PROJECT_ROOT) -> tuple[list[Entry], list[Summary],
                                                    list[tuple[int, str]]]:
    entries: list[Entry] = []
    for path in tracked_data_paths(project_root):
        try:
            size = (project_root / path).stat().st_size
        except OSError:
            size = 0
        entries.append(Entry(path=path, category=classify(path), size=size))
    totals = {category: [0, 0] for category in CATEGORIES}
    for entry in entries:
        totals[entry.category][0] += 1
        totals[entry.category][1] += entry.size
    summaries = [
        Summary(category=category, n_files=totals[category][0],
                size=totals[category][1])
        for category in CATEGORIES
    ]
    return entries, summaries, large_tracked_outside_data(project_root)


def render_report(project_root: Path = PROJECT_ROOT) -> str:
    entries, summaries, large = scan(project_root)
    total_files = sum(item.n_files for item in summaries)
    total_size = sum(item.size for item in summaries)
    lines = [
        "# Auditoría de datos trackeados en Git",
        "",
        f"> **Generado:** {date.today().isoformat()} por "
        "`python -m tools.audit_data_tracking --write docs/DATA_TRACKING_AUDIT.md`.",
        "",
        "Este documento es el inventario de qué hay bajo `data/` en Git y qué",
        "política aplica a cada cosa. La regla base: **Git solo guarda código,",
        "documentación y demos pequeños; los datos del catálogo viven fuera**.",
        "",
        "## Resumen",
        "",
        f"- Archivos de `data/` trackeados: **{total_files}** "
        f"({round(total_size / 1048576, 1)} MB).",
        f"- Archivos trackeados >100 MB fuera de `data/`: "
        f"**{len(large)}**.",
        "",
        "| categoría | archivos | MB | política |",
        "|---|---:|---:|---|",
    ]
    for summary in summaries:
        lines.append(
            f"| `{summary.category}` | {summary.n_files} | "
            f"{summary.size_mb} | {ACTIONS[summary.category]} |")
    lines += [
        "",
        "## Detalle por directorio de `data/`",
        "",
        "| directorio | archivos | MB | categoría |",
        "|---|---:|---:|---|",
    ]
    by_dir: dict[tuple[str, str], list[int]] = {}
    for entry in entries:
        token = entry.path.split("/")
        directory = token[1] if len(token) > 2 else "(raíz)"
        key = (directory, entry.category)
        by_dir.setdefault(key, [0, 0])
        by_dir[key][0] += 1
        by_dir[key][1] += entry.size
    for (directory, category), (count, size) in sorted(
            by_dir.items(), key=lambda item: (-item[1][1], item[0])):
        lines.append(
            f"| `{directory}` | {count} | {round(size / 1048576, 2)} | "
            f"`{category}` |")
    if large:
        lines += ["", "## Trackeados >100 MB fuera de `data/`", "",
                  "| MB | archivo |", "|---:|---|"]
        for size, path in large:
            lines.append(f"| {round(size / 1048576, 1)} | `{path}` |")
    lines += [
        "",
        "## Política aplicada",
        "",
        "- **Licencias:** `webapp/licenses.py` + **Sistema → Estado → 🔗 Bases",
        "  externas con licencia o registro**. La app muestra términos, registra",
        "  la aceptación en `out/licenses/acceptances.json` (fecha y hash del",
        "  texto) y solo entonces descarga o abre el portal. Los datos quedan en",
        "  `data/` local y **no se commitean**.",
        "- **Bases públicas:** `setup_data`/`Sistema → Estado` las descarga con",
        "  sus propios botones; no se fragmentan ni se redistribuyen.",
        "- **Derivados:** se regeneran con `scripts/`/`run_pipeline.sh`.",
        "- **Demos pequeños:** pueden quedarse en Git si no contienen datos de",
        "  terceros restringidos.",
        "",
        "## Cómo se mantiene",
        "",
        "```bash",
        "python -m tools.audit_data_tracking --write docs/DATA_TRACKING_AUDIT.md",
        "python tools/check_repo_hygiene.py   # falla si data/ o >100 MB vuelven al índice",
        "```",
        "",
        "El guard de higiene corre en `.githooks/pre-commit` (ver",
        "`tools/install_git_hooks.sh`) y en CI.",
        "",
        "---",
        "",
        f"_Última modificación: {date.today().isoformat()}._",
    ]
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Inventario y clasificación de data/ trackeado en Git.")
    parser.add_argument("--project", type=Path, default=PROJECT_ROOT,
                        help="raíz del proyecto (por defecto: dna_poc)")
    parser.add_argument("--write", type=Path, default=None,
                        help="escribe el informe Markdown en esta ruta")
    parser.add_argument("--json", action="store_true",
                        help="imprime el inventario como JSON")
    args = parser.parse_args(argv)
    project = args.project.resolve()
    entries, summaries, large = scan(project)
    if args.json:
        payload = {
            "project": str(project),
            "entries": [asdict(entry) for entry in entries],
            "summary": [asdict(summary) for summary in summaries],
            "large_outside_data": [
                {"size": size, "path": path} for size, path in large],
        }
        print(json.dumps(payload, ensure_ascii=False, indent=2))
        return 0
    report = render_report(project)
    if args.write:
        destination = args.write
        if not destination.is_absolute():
            destination = project / destination
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(report, encoding="utf-8")
        print(f"informe escrito en {destination}")
    else:
        print(report)
    return 0


if __name__ == "__main__":
    sys.exit(main())
