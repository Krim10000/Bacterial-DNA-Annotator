"""Contexto único de la GUI: qué genoma está abierto y desde dónde.

La app tiene un solo contexto activo:

- ``mi_genoma``: un genoma abierto (demo incluida, un FASTA subido o un genoma
  del catálogo abierto explícitamente). Las vistas de especie (navegador,
  regulación, metabolismo, estructura, composición) leen de su ``data_root``.
- ``catalogo``: modo de solo lectura para explorar los 400; **no** cambia el
  contexto de Mi genoma.

El contexto se guarda en ``session_state`` y, cuando es posible, en la URL
(``?contexto=mi_genoma:<genoma>``). Este módulo no importa Streamlit al
cargarse: usa ``session_state`` sólo si está disponible.
"""
from __future__ import annotations

import os
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]

KIND_GENOME = "mi_genoma"
KIND_CATALOG = "catalogo"
ORIGINS = ("demo", "subida", "catalogo")


def project_data_root() -> Path:
    return Path(os.environ.get("DNA_DATA_ROOT", str(PROJECT_ROOT / "data")))


def project_out_root() -> Path:
    return Path(os.environ.get("DNA_OUT_ROOT", str(PROJECT_ROOT / "out_fl")))


@dataclass(frozen=True)
class Context:
    """Contexto activo de la aplicación."""

    kind: str = KIND_GENOME
    genome: str = ""
    origin: str = ""
    data_root: str = ""
    label: str = ""
    run_id: str = ""

    @property
    def is_open(self) -> bool:
        return bool(self.genome)

    @property
    def is_uploaded(self) -> bool:
        return self.origin == "subida"

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any] | None) -> "Context":
        data = data or {}
        kind = str(data.get("kind") or KIND_GENOME)
        if kind not in (KIND_GENOME, KIND_CATALOG):
            kind = KIND_GENOME
        origin = str(data.get("origin") or "")
        return cls(
            kind=kind,
            genome=str(data.get("genome") or ""),
            origin=origin if origin in ORIGINS else "",
            data_root=str(data.get("data_root") or ""),
            label=str(data.get("label") or ""),
            run_id=str(data.get("run_id") or ""),
        )


def _state() -> dict[str, Any] | None:
    try:
        import streamlit as st  # type: ignore

        return st.session_state
    except Exception:  # noqa: BLE001 - sin Streamlit
        return None


#: Contexto en memoria para tests/CLI (Streamlit ausente).
_FALLBACK: Context | None = None


def get_context() -> Context:
    state = _state()
    if state is None:
        return _FALLBACK or Context()
    raw = state.get("gui_context")
    if isinstance(raw, Context):
        return raw
    if isinstance(raw, dict):
        return Context.from_dict(raw)
    return Context()


def _set(value: Context) -> Context:
    global _FALLBACK
    _FALLBACK = value
    state = _state()
    if state is not None:
        state["gui_context"] = value.as_dict()
        state["genoma_global"] = value.genome or None
    return value


def set_context(genome: str, *, origin: str, data_root: str | Path | None = None,
                label: str = "", run_id: str = "") -> Context:
    """Abre/actualiza Mi genoma con un origen explícito."""
    genome = str(genome or "").strip()
    if not genome:
        return close_context()
    return _set(Context(
        kind=KIND_GENOME, genome=genome, origin=origin,
        data_root=str(data_root or project_data_root()), label=label,
        run_id=run_id,
    ))


def open_catalog_genome(genome: str, data_root: str | Path | None = None,
                        label: str = "") -> Context:
    return set_context(genome, origin="catalogo", data_root=data_root, label=label)


def open_demo(data_root: str | Path | None = None) -> Context:
    return set_context("demo", origin="demo", data_root=data_root or project_data_root())


def close_context() -> Context:
    return _set(Context(kind=KIND_CATALOG))


def set_catalog_mode(enabled: bool = True) -> bool:
    state = _state()
    if state is not None:
        state["catalog_mode"] = bool(enabled)
    return bool(enabled)


def catalog_mode() -> bool:
    state = _state()
    return bool(state.get("catalog_mode")) if state is not None else False


def ensure_context(data_root: str | Path | None = None) -> Context:
    """Inicializa el contexto si no hay ninguno: demo o primer genoma."""
    ctx = get_context()
    if ctx.is_open and ctx.kind == KIND_GENOME:
        return ctx
    root = Path(data_root or project_data_root())
    # 1) Si hay genomas del catálogo, el contexto abre el primero.
    reg = root / "regulation"
    if reg.exists():
        for candidate in sorted(reg.iterdir()):
            if candidate.is_dir() and (candidate / "genes.tsv").exists():
                return open_catalog_genome(candidate.name, root)
    # 2) Respaldo: la demo incluida (instalación sin datos).
    demo_genes = PROJECT_ROOT / "webapp" / "demo" / "genes.tsv"
    if demo_genes.exists():
        return open_demo(root)
    return ctx


def context_genome() -> str:
    return get_context().genome


def context_data_root() -> Path:
    ctx = get_context()
    if ctx.data_root:
        return Path(ctx.data_root)
    return project_data_root()


def is_uploaded() -> bool:
    return get_context().is_uploaded


def origin_label(ctx: Context | None = None) -> str:
    ctx = ctx or get_context()
    return {
        "demo": "Demo",
        "subida": "FASTA subido",
        "catalogo": "Catálogo",
    }.get(ctx.origin, "sin contexto")


def go_query(genome: str | None = None) -> dict[str, str]:
    """Parámetros de URL que representan el contexto (para enlaces)."""
    ctx = get_context()
    genome = genome if genome is not None else ctx.genome
    if not genome:
        return {}
    return {"contexto": f"{KIND_GENOME}:{genome}"}


def context_from_query(value: str | None) -> Context | None:
    """Parsea ``?contexto=mi_genoma:<genoma>``; ``None`` si no aplica."""
    if not value:
        return None
    kind, _, genome = str(value).partition(":")
    if kind not in (KIND_GENOME, KIND_CATALOG) or not genome:
        return None
    if kind == KIND_CATALOG:
        return Context(kind=KIND_CATALOG)
    return Context(kind=KIND_GENOME, genome=genome, origin="catalogo",
                   data_root=str(project_data_root()))


def catalog_genomes(data_root: str | Path | None = None) -> list[str]:
    """Genomas ya anotados en el catálogo local (solo lectura)."""
    root = Path(data_root or project_data_root())
    reg = root / "regulation"
    if not reg.is_dir():
        return []
    return sorted(d.name for d in reg.iterdir()
                  if d.is_dir() and (d / "genes.tsv").exists())


__all__ = [
    "Context", "KIND_CATALOG", "KIND_GENOME", "ORIGINS", "catalog_genomes",
    "catalog_mode", "close_context", "context_data_root", "context_from_query",
    "context_genome", "ensure_context", "get_context", "go_query", "is_uploaded",
    "open_catalog_genome", "open_demo", "origin_label", "project_data_root",
    "project_out_root", "set_catalog_mode", "set_context",
]
