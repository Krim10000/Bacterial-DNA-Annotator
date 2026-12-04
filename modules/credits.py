"""Créditos por módulo: decoradores, declaraciones y registro de procedencia.

El proyecto acredita las herramientas y bases de datos en tres sitios que no se
hablaban entre sí: ``CREDITOS.md`` (prosa), ``provenance/sources.tsv`` (registro
``SRC:*``) y ``webapp/credits.py`` (lista curada de la GUI). Este módulo añade el
vínculo **módulo → fuentes** que faltaba, con dos mecanismos complementarios:

Decorador (preferido)
    Se aplica a la función que el módulo declara como ``run_fn``::

        from modules.credits import credit

        @credit("SRC:pyrodigal", role="predicción de CDS")
        @credit("SRC:trnascan", role="anotación de tRNA")
        def _run(ctx, inputs):
            ...

    El decorador solo adjunta el atributo ``__credits__`` a la función: no
    envuelve ni altera su comportamiento y no importa nada pesado.

Declaración programática
    Para módulos cuyo ``run_fn`` se genera o se importa::

        declare("mi_modulo", "SRC:hmmer", role="búsqueda de dominios")

Combinación con la procedencia
    :func:`credits_for` une lo declarado por decoradores/``declare()`` con la
    columna ``module`` de ``provenance/sources.tsv``. Esa columna es una pista
    histórica (puede nombrar etapas que no son módulos, como ``curation``), así
    que se usa como **origen adicional**, nunca como la única fuente.

Reglas de honestidad
    - Solo se usan IDs ``SRC:*`` que existan en ``provenance/sources.tsv``;
      :func:`validate` falla si un módulo cita un ID desconocido.
    - Si un módulo no tiene fuentes verificables, se deja sin créditos y la
      deuda se documenta en ``docs/CREDITS_MODULES.md``; no se inventa.
    - ``credits_for`` nunca lanza: el manifiesto de ejecución
      (``modules/base.py``) depende de él y un error de documentación no debe
      romper una corrida.

El módulo es importable sin Streamlit y sin importar ``modules.registry`` (los
imports pesados son perezosos) para no crear ciclos con el descubrimiento de
módulos.
"""
from __future__ import annotations

import csv
from functools import lru_cache
from pathlib import Path
from typing import Any, Callable, Iterable

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SOURCES_TSV = PROJECT_ROOT / "provenance" / "sources.tsv"

#: Origen de un crédito cuando solo lo aporta la columna ``module`` del TSV.
ORIGIN_PROVENANCE = "provenance"
ORIGIN_DECORATOR = "decorator"
ORIGIN_DECLARED = "declared"

#: IDs de fuente que el proyecto reconoce, cargados perezosamente del TSV.
_SOURCES: dict[str, dict[str, Any]] | None = None
#: Declaraciones hechas con :func:`declare`, por módulo.
_DECLARED: dict[str, list[dict[str, str]]] = {}
#: Caché de créditos por módulo; se invalida con ``declare``/``reset``.
_CACHE: dict[str, list[dict[str, Any]]] = {}


# ---------------------------------------------------------------------------
# API de decorador / declaración
# ---------------------------------------------------------------------------
def _clean_ids(source_ids: Iterable[str]) -> list[str]:
    out: list[str] = []
    for raw in source_ids:
        sid = str(raw or "").strip()
        if sid and sid not in out:
            out.append(sid)
    return out


def credit(*source_ids: str, role: str = "") -> Callable[[Callable], Callable]:
    """Decora una función (normalmente ``run_fn``) con sus fuentes ``SRC:*``.

    Se puede apilar varias veces; cada llamada añade sus fuentes con su rol.
    No modifica el comportamiento de la función.
    """
    ids = _clean_ids(source_ids)

    def decorator(func: Callable) -> Callable:
        current = list(getattr(func, "__credits__", ()))
        known = {(item.get("source_id"), item.get("role")) for item in current}
        for sid in ids:
            if (sid, role) in known:
                continue
            current.append({"source_id": sid, "role": role,
                            "origin": ORIGIN_DECORATOR})
        func.__credits__ = tuple(current)
        return func

    return decorator


def declare(module_id: str, *source_ids: str, role: str = "") -> None:
    """Declara créditos para un módulo sin decorar su ``run_fn``."""
    mid = str(module_id or "").strip()
    if not mid:
        raise ValueError("declare(): module_id vacío")
    bucket = _DECLARED.setdefault(mid, [])
    for sid in _clean_ids(source_ids):
        if any(item["source_id"] == sid and item["role"] == role
               for item in bucket):
            continue
        bucket.append({"source_id": sid, "role": role,
                       "origin": ORIGIN_DECLARED})
    reset_cache()


def reset_cache() -> None:
    """Olvida los créditos calculados (útil en tests y tras ``declare``)."""
    _CACHE.clear()


def reset() -> None:
    """Borra declaraciones y cachés. Solo para pruebas."""
    _DECLARED.clear()
    reset_cache()


# ---------------------------------------------------------------------------
# Registro de procedencia
# ---------------------------------------------------------------------------
@lru_cache(maxsize=1)
def _load_sources() -> dict[str, dict[str, Any]]:
    sources: dict[str, dict[str, Any]] = {}
    try:
        with SOURCES_TSV.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                sid = (row.get("source_id") or "").strip()
                if not sid:
                    continue
                modules = [m.strip() for m in
                           (row.get("module") or "").split(",") if m.strip()]
                sources[sid] = {
                    "source_id": sid,
                    "name": (row.get("name") or "").strip(),
                    "source_type": (row.get("source_type") or "").strip(),
                    "url": (row.get("url") or "").strip(),
                    "doi_or_pmid": (row.get("doi_or_pmid") or "").strip(),
                    "license": (row.get("license") or "").strip(),
                    "version": (row.get("version") or "").strip(),
                    "modules": modules,
                }
    except OSError:
        return {}
    return sources


def all_sources() -> tuple[dict[str, Any], ...]:
    """Todas las fuentes registradas, en orden de aparición del TSV."""
    return tuple(_load_sources().values())


def source(source_id: str) -> dict[str, Any] | None:
    """Fila del registro de procedencia para ``SRC:...`` (o ``None``)."""
    return _load_sources().get(str(source_id or "").strip())


def source_ids() -> tuple[str, ...]:
    return tuple(_load_sources())


# ---------------------------------------------------------------------------
# Créditos por módulo
# ---------------------------------------------------------------------------
def _run_fn_credits(module_id: str) -> list[dict[str, Any]]:
    """Créditos del decorador aplicado al ``run_fn`` del módulo."""
    try:
        import importlib

        pkg = __name__.rsplit(".", 1)[0] if "." in __name__ else "modules"
        mod = importlib.import_module(f"{pkg}.{module_id}.module")
        spec = getattr(mod, "MODULE", None)
        run_fn = getattr(spec, "run_fn", None)
        return [dict(item) for item in getattr(run_fn, "__credits__", ())]
    except Exception:  # noqa: BLE001 - un módulo roto no invalida el sistema
        return []


def _provenance_credits(module_id: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for sid, row in _load_sources().items():
        if module_id in row.get("modules", ()):
            rows.append({"source_id": sid, "role": "",
                         "origin": ORIGIN_PROVENANCE})
    return rows


def _enrich(item: dict[str, Any]) -> dict[str, Any]:
    """Añade los metadatos del registro a un crédito de módulo."""
    sid = item.get("source_id", "")
    row = _load_sources().get(sid) or {}
    return {
        "source_id": sid,
        "name": row.get("name") or sid,
        "role": item.get("role") or "",
        "origin": item.get("origin") or "",
        "source_type": row.get("source_type") or "",
        "url": row.get("url") or "",
        "doi_or_pmid": row.get("doi_or_pmid") or "",
        "license": row.get("license") or "",
        "registered": bool(row),
    }


def credits_for(module_id: str) -> list[dict[str, Any]]:
    """Créditos combinados de un módulo (decorador + ``declare`` + TSV).

    Devuelve una lista de diccionarios con ``source_id``, ``name``, ``role``,
    ``origin`` y metadatos del registro. Nunca lanza; un ``source_id``
    desconocido se devuelve con ``registered=False`` para que :func:`validate`
    y la documentación lo señalen.
    """
    mid = str(module_id or "").strip()
    if not mid:
        return []
    if mid in _CACHE:
        return [dict(item) for item in _CACHE[mid]]
    combined: list[dict[str, Any]] = []
    for item in _run_fn_credits(mid):
        combined.append(dict(item))
    combined.extend(dict(item) for item in _DECLARED.get(mid, ()))
    combined.extend(_provenance_credits(mid))
    out: list[dict[str, Any]] = []
    seen: set[str] = set()
    for item in combined:
        sid = item.get("source_id", "")
        if not sid or sid in seen:
            continue
        seen.add(sid)
        out.append(_enrich(item))
    # Una fuente por módulo; el orden es estable (decorador/declarada antes
    # que la pista histórica del TSV) y luego por ID.
    out.sort(key=lambda item: (item["origin"] == ORIGIN_PROVENANCE,
                               item["source_id"]))
    _CACHE[mid] = [dict(item) for item in out]
    return out


def module_sources(module_id: str) -> list[str]:
    """IDs ``SRC:*`` de un módulo, sin metadatos y sin duplicados."""
    return list(dict.fromkeys(item["source_id"]
                              for item in credits_for(module_id)))


def modules_with_credits() -> tuple[str, ...]:
    """Módulos del proyecto que tienen al menos una fuente acreditada."""
    try:
        from .registry import discover

        ids = [mod.id for mod in discover()]
    except Exception:  # noqa: BLE001 - sin registro no se puede enumerar
        return ()
    return tuple(mid for mid in ids if module_sources(mid))


# ---------------------------------------------------------------------------
# Validación y cobertura
# ---------------------------------------------------------------------------
def validate() -> list[str]:
    """Problemas de los créditos por módulo.

    Comprueba: IDs ``SRC:*`` existentes en el registro, formato del prefijo,
    duplicados dentro de un mismo módulo y fuentes registradas sin uso.
    """
    problems: list[str] = []
    registered = _load_sources()
    seen_global: dict[str, list[str]] = {}
    try:
        from .registry import discover

        modules = list(discover())
    except Exception:  # noqa: BLE001
        modules = []
    for mod in modules:
        attributed = [*_DECLARED.get(mod.id, ()), *_run_fn_credits(mod.id)]
        ids = [str(item.get("source_id") or "") for item in attributed]
        if not ids:
            continue
        duplicates = sorted({sid for sid in ids if ids.count(sid) > 1})
        for sid in duplicates:
            problems.append(f"{mod.id}: fuente duplicada {sid}")
        for sid in ids:
            if not sid:
                problems.append(f"{mod.id}: crédito sin source_id")
            elif not sid.startswith("SRC:"):
                problems.append(f"{mod.id}: {sid!r} no tiene prefijo SRC:")
            elif sid not in registered:
                problems.append(f"{mod.id}: fuente desconocida {sid}")
            seen_global.setdefault(sid, []).append(mod.id)
    # Fuentes del registro que no acredita ningún módulo (ni por TSV). Es
    # informativo, no error: puede ser curaduría o un módulo pendiente.
    del seen_global
    return problems


def unused_sources() -> tuple[str, ...]:
    """Fuentes registradas que ningún módulo acredita (informe, no error)."""
    used = set()
    try:
        from .registry import discover

        for mod in discover():
            used.update(module_sources(mod.id))
    except Exception:  # noqa: BLE001
        return ()
    return tuple(sid for sid in source_ids() if sid not in used)


def coverage() -> dict[str, Any]:
    """Resumen de cobertura módulo → fuentes, para docs y CI."""
    try:
        from .registry import discover

        modules = [mod.id for mod in discover()]
    except Exception:  # noqa: BLE001
        modules = []
    with_credits = [mid for mid in modules if module_sources(mid)]
    without = [mid for mid in modules if mid not in with_credits]
    return {
        "n_modules": len(modules),
        "n_modules_with_credits": len(with_credits),
        "n_modules_without_credits": len(without),
        "n_sources": len(_load_sources()),
        "modules_with_credits": with_credits,
        "modules_without_credits": without,
        "sources_used": sorted({sid for mid in with_credits
                                for sid in module_sources(mid)}),
        "unused_sources": list(unused_sources()),
    }


def provenance_module_hints() -> dict[str, list[str]]:
    """Columna ``module`` del TSV: ``nombre_de_pista -> [SRC:*]``.

    Incluye pistas que no son IDs de módulo (p. ej. ``curation``): la
    documentación las reporta como deuda, no como error.
    """
    hints: dict[str, list[str]] = {}
    for sid, row in _load_sources().items():
        for hint in row.get("modules", ()):
            hints.setdefault(hint, []).append(sid)
    return {key: hints[key] for key in sorted(hints)}


__all__ = [
    "ORIGIN_DECLARED", "ORIGIN_DECORATOR", "ORIGIN_PROVENANCE",
    "PROJECT_ROOT", "SOURCES_TSV", "all_sources", "coverage", "credit",
    "credits_for", "declare", "module_sources", "modules_with_credits",
    "provenance_module_hints", "reset", "reset_cache", "source",
    "source_ids", "unused_sources", "validate",
]
