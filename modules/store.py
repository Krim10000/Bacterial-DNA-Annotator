"""Contrato de almacenamiento de salidas y manifiestos de ejecución.

Reglas del proyecto (ver ``docs/DATA_LAYOUT.md``):

1. ``data_root`` es **solo lectura** para los módulos: contiene el catálogo y
   las tablas precalculadas del proyecto.
2. Toda salida derivada vive bajo ``out_root`` y, por convención,
   ``out_root/<module_id>/`` (o ``out_root/<module_id>/<genome>/`` cuando la
   salida es por genoma).
3. Cada ejecución deja un ``run_manifest.json`` junto a sus salidas, con el
   módulo, versión, configuración, entradas, salidas, métricas, contrato y
   créditos. El manifiesto es ``out/``: no se commitea, pero permite auditar
   qué produjo cada cosa y con qué opciones.

Este módulo no ejecuta nada ni crea directorios fuera de ``out_root``. Sus
funciones nunca lanzan: si no se puede escribir el manifiesto, la ejecución del
módulo sigue y se devuelve ``None``.
"""
from __future__ import annotations

import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Mapping

#: Versión del esquema del manifiesto; cambiar si se rompe compatibilidad.
MANIFEST_SCHEMA = 1
#: Nombre del archivo de manifiesto junto a las salidas del módulo.
MANIFEST_NAME = "run_manifest.json"
#: Archivo global (una línea JSON por ejecución) en ``out_root``.
LEDGER_NAME = "run_ledger.jsonl"


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _safe_id(value: str, what: str) -> str:
    """Valida un id para que no pueda escapar de ``out_root``."""
    text = str(value or "").strip()
    if not text or text in {".", ".."} or "/" in text or "\\" in text:
        raise ValueError(f"{what} inválido: {value!r}")
    return text


def module_root(out_root: Path | str, module_id: str) -> Path:
    """``out_root/<module_id>``; valida el id del módulo."""
    return Path(out_root) / _safe_id(module_id, "module_id")


def module_dir(out_root: Path | str, module_id: str,
               genome: str | None = None) -> Path:
    """Carpeta de salida de un módulo (y genoma, si se indica)."""
    path = module_root(out_root, module_id)
    if genome:
        path = path / _safe_id(genome, "genome")
    return path


def output_dir(out_root: Path | str, module_id: str,
               outputs: Mapping[str, Any] | None = None,
               genome: str | None = None) -> Path:
    """Deduce la carpeta que contiene las salidas de una ejecución.

    Si todas las salidas comparten una carpeta dentro de ``out_root``, esa
    carpeta es la del manifiesto (p. ej. ``out/genome_ir/ecoli_k12``). Si no,
    se usa ``out_root/<module_id>[/<genome>]``.
    """
    root = Path(out_root)
    paths = [Path(str(v)) for v in (outputs or {}).values() if v]
    parents = {p.parent for p in paths}
    if len(parents) == 1:
        candidate = next(iter(parents))
        try:
            if candidate == root or root in candidate.parents:
                return candidate
        except OSError:  # pragma: no cover - rutas raras
            pass
    return module_dir(root, module_id, genome)


def _jsonable(value: Any) -> Any:
    """Convierte a JSON lo que se pueda; el resto se representa como texto."""
    try:
        json.dumps(value)
        return value
    except (TypeError, ValueError):
        pass
    if isinstance(value, Mapping):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_jsonable(v) for v in value]
    if hasattr(value, "__dict__"):
        return _jsonable(vars(value))
    return str(value)


def _rel(path: Path, root: Path) -> str:
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except (OSError, ValueError):
        return str(path)


def write_manifest(*, out_root: Path | str, module_id: str, version: str = "",
                   ok: bool, elapsed: float = 0.0,
                   started_at: str | None = None,
                   finished_at: str | None = None,
                   config: Mapping[str, Any] | None = None,
                   inputs: Any = None,
                   outputs: Mapping[str, Any] | None = None,
                   metrics: Mapping[str, Any] | None = None,
                   warnings: Iterable[str] = (),
                   error: str | None = None,
                   genome: str | None = None,
                   contract: Mapping[str, Any] | None = None,
                   credits: Iterable[Any] = ()) -> Path | None:
    """Escribe ``run_manifest.json`` junto a las salidas. Nunca lanza."""
    try:
        root = Path(out_root)
        out_paths = {str(k): Path(str(v)) for k, v in (outputs or {}).items()
                     if v}
        target_dir = output_dir(root, module_id, outputs, genome)
        target_dir.mkdir(parents=True, exist_ok=True)
        manifest = {
            "schema": MANIFEST_SCHEMA,
            "module": module_id,
            "version": str(version or ""),
            "ok": bool(ok),
            "elapsed_s": round(float(elapsed or 0.0), 3),
            "started_at": started_at or _now(),
            "finished_at": finished_at or _now(),
            "genome": genome or "",
            "config": _jsonable(dict(config or {})),
            "inputs": _jsonable(inputs),
            "outputs": {name: _rel(path, root) for name, path in out_paths.items()},
            "metrics": _jsonable(dict(metrics or {})),
            "warnings": [str(w) for w in warnings],
            "error": error,
            "contract": _jsonable(dict(contract or {})),
            "credits": _jsonable(list(credits)),
        }
        path = target_dir / MANIFEST_NAME
        path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
                        encoding="utf-8")
        # Registro global: una línea por ejecución. Es solo para auditoría;
        # si falla, el manifiesto ya quedó escrito.
        try:
            ledger = root / LEDGER_NAME
            ledger.parent.mkdir(parents=True, exist_ok=True)
            line = {k: manifest[k] for k in
                    ("module", "version", "ok", "elapsed_s", "started_at",
                     "genome", "outputs")}
            line["manifest"] = _rel(path, root)
            with ledger.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps(line, ensure_ascii=False) + "\n")
        except OSError:
            pass
        return path
    except (OSError, ValueError):
        return None


def load_manifest(path: Path | str) -> dict[str, Any] | None:
    """Lee un manifiesto; ``None`` si no existe o está corrupto."""
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None


def find_manifests(out_root: Path | str) -> list[Path]:
    """Lista los manifiestos bajo ``out_root`` (orden estable)."""
    root = Path(out_root)
    if not root.exists():
        return []
    return sorted(root.rglob(MANIFEST_NAME))


def run_dirs(out_root: Path | str) -> dict[tuple[str, str], Path]:
    """Mapa ``(module_id, genome) -> carpeta`` a partir de los manifiestos."""
    found: dict[tuple[str, str], Path] = {}
    for path in find_manifests(out_root):
        data = load_manifest(path) or {}
        key = (str(data.get("module") or path.parent.name),
               str(data.get("genome") or ""))
        if key not in found:
            found[key] = path.parent
    return found


def _same_path(left: Path, right: Path) -> bool:
    try:
        return os.path.samefile(left, right)
    except OSError:
        return left == right


__all__ = ["MANIFEST_NAME", "MANIFEST_SCHEMA", "LEDGER_NAME", "module_root",
           "module_dir", "output_dir", "write_manifest", "load_manifest",
           "find_manifests", "run_dirs"]
