#!/usr/bin/env python3
"""Guard de higiene del repositorio.

Falla si en el índice de Git aparece:

1. un archivo de ``data/`` (excepto ``data/README.md``);
2. un archivo de más de 100 MB (límite de GitHub);
3. un archivo que ya está ignorado por ``.gitignore`` pero sigue trackeado
   (síntoma típico de datos que se colaron antes de añadir la regla).

Se usa en el hook ``.githooks/pre-commit`` y en CI. Pensado para el repo de
desarrollo: el repo limpio de publicación ya excluye ``data/`` por diseño.

Uso::

    python tools/check_repo_hygiene.py
    python tools/check_repo_hygiene.py --max-mb 100 --json
    python tools/check_repo_hygiene.py --staged   # solo lo preparado
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Sequence

DEFAULT_MAX_MB = 100
README_ALLOWED = "data/README.md"
#: ``reports/`` es un snapshot curado que se publica a propósito; las reglas de
#: .gitignore solo aplican a reportes nuevos, no a ese snapshot ya versionado.
IGNORED_TRACKED_ALLOWED = ("reports/", "reports")
PROJECT_ROOT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class Violation:
    kind: str
    path: str
    detail: str
    size: int = 0

    @property
    def size_mb(self) -> float:
        return round(self.size / 1048576, 2)


def _git(project_root: Path, *args: str) -> str:
    result = subprocess.run(
        ["git", "-C", str(project_root), *args],
        capture_output=True, text=True, check=False,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"git {' '.join(args)} falló: {result.stderr.strip()}")
    return result.stdout


def _git_root(project_root: Path) -> Path:
    return Path(_git(project_root, "rev-parse", "--show-toplevel").strip())


def _project_prefix(project_root: Path, git_root: Path) -> str:
    relative = project_root.resolve().relative_to(git_root.resolve())
    return relative.as_posix().strip(".")


def _data_prefix(project_root: Path, git_root: Path) -> str:
    prefix = _project_prefix(project_root, git_root)
    return f"{prefix}/data".strip("/")


def _paths_from_z(raw: str) -> list[str]:
    return [item for item in raw.split("\0") if item]


def _normalize(path: str, data_prefix: str) -> str:
    """Devuelve la ruta ``data/...`` o la ruta original si no es de data."""
    parts = path.split("/")
    if "data" in parts:
        index = parts.index("data")
        return "/".join(parts[index:])
    return path


def _index_size(git_root: Path, path: str) -> int:
    """Tamaño del blob en el índice; 0 si no está (p. ej. borrado)."""
    try:
        return int(_git(git_root, "cat-file", "-s", f":{path}").strip())
    except (RuntimeError, ValueError):
        return 0


def tracked_paths(project_root: Path,
                  staged: bool = False) -> tuple[Path, list[str]]:
    git_root = _git_root(project_root)
    if staged:
        raw = _git(git_root, "diff", "--cached", "--name-only",
                   "-z", "--diff-filter=ACMR")
        return git_root, _paths_from_z(raw)
    raw = _git(git_root, "ls-files", "-z")
    return git_root, _paths_from_z(raw)


def _project_relative(path: str, project_prefix: str) -> str:
    if project_prefix and path.startswith(project_prefix + "/"):
        return path[len(project_prefix) + 1:]
    return path


def _allowed_ignored(relative: str) -> bool:
    return any(relative == item.rstrip("/")
               or relative.startswith(item)
               for item in IGNORED_TRACKED_ALLOWED)


def tracked_ignored(project_root: Path) -> list[str]:
    """Archivos trackeados que ``.gitignore`` ya marcaría como ignorados."""
    git_root = _git_root(project_root)
    prefix = _project_prefix(project_root, git_root)
    return [
        path for path in _paths_from_z(
            _git(git_root, "ls-files", "-z", "-ci", "--exclude-standard"))
        if not _allowed_ignored(_project_relative(path, prefix))
    ]


def check(project_root: Path = PROJECT_ROOT, *,
          max_mb: int = DEFAULT_MAX_MB,
          staged: bool = False) -> list[Violation]:
    """Ejecuta las tres comprobaciones y devuelve las violaciones."""
    project = project_root.resolve()
    if max_mb <= 0:
        raise ValueError("max_mb debe ser > 0")
    data_root = (project / "data").resolve()
    try:
        git_root, paths = tracked_paths(project, staged=staged)
    except RuntimeError as exc:
        raise RuntimeError(
            "no se pudo inspeccionar Git; ejecuta el guard dentro del repo") from exc
    data_prefix = _data_prefix(project, git_root)
    readme_allowed = f"{data_prefix}/README.md"
    max_bytes = max_mb * 1024 * 1024
    violations: list[Violation] = []
    for path in paths:
        if path.startswith(data_prefix + "/"):
            if _normalize(path, data_prefix) == README_ALLOWED:
                continue
            violations.append(Violation(
                kind="data_tracked", path=path,
                detail=f"no se trackean datos; solo {README_ALLOWED}",
            ))
        size = _index_size(git_root, path)
        if size > max_bytes:
            violations.append(Violation(
                kind="too_large", path=path, size=size,
                detail=f"supera {max_mb} MB; usa manifests/downloaders",
            ))
    if not staged:
        for path in tracked_ignored(project):
            violations.append(Violation(
                kind="ignored_tracked", path=path,
                detail="está en .gitignore pero sigue trackeado; "
                       "haz git rm --cached",
            ))
    # Evita duplicados si una ruta cae en dos comprobaciones.
    unique: dict[tuple[str, str], Violation] = {}
    for violation in violations:
        unique[(violation.kind, violation.path)] = violation
    return sorted(unique.values(), key=lambda item: (item.kind, item.path))


def render(violations: Sequence[Violation]) -> str:
    if not violations:
        return ("✅ Higiene del repo correcta: sin datos trackeados, "
                "sin archivos >100 MB y sin ignorados trackeados fuera del "
                "snapshot reports/.\n")
    lines = [f"❌ {len(violations)} problemas de higiene del repositorio:"]
    for violation in violations:
        size = f" ({violation.size_mb} MB)" if violation.size else ""
        lines.append(
            f"  - [{violation.kind}] {violation.path}{size}: "
            f"{violation.detail}")
    lines.append(
        "Arreglo: git rm --cached <ruta>; para datos usa los downloaders "
        "de webapp/setup_data o la GUI de licencias.")
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Guard de higiene: data/ y archivos >100 MB en Git.")
    parser.add_argument("--project", type=Path, default=PROJECT_ROOT,
                        help="raíz del proyecto (por defecto: dna_poc)")
    parser.add_argument("--max-mb", type=int, default=DEFAULT_MAX_MB,
                        help="tamaño máximo permitido por archivo (MB)")
    parser.add_argument("--staged", action="store_true",
                        help="comprobar solo lo preparado (pre-commit)")
    parser.add_argument("--json", action="store_true",
                        help="salida JSON")
    args = parser.parse_args(argv)
    try:
        violations = check(args.project, max_mb=args.max_mb,
                           staged=args.staged)
    except (RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.json:
        payload = {
            "ok": not violations,
            "max_mb": args.max_mb,
            "staged": args.staged,
            "violations": [asdict(violation) for violation in violations],
        }
        print(json.dumps(payload, ensure_ascii=False, indent=2))
    else:
        print(render(violations), end="")
    return 0 if not violations else 1


if __name__ == "__main__":
    sys.exit(main())
