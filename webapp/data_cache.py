"""Caché de proceso para tablas TSV/JSON de solo lectura.

Streamlit reejecuta el script completo en cada interacción; volver a parsear
los TSV del proyecto en cada rerun es la causa principal de lentitud del
navegador (K-12 tarda ~18 s por rerun sin caché). Este módulo cachea el
resultado por ``(ruta, mtime, tamaño)``: si el fichero cambia (pipeline nuevo,
datos regenerados), se vuelve a leer.

No sustituye a ``st.cache_data``: es deliberadamente simple y funciona también
en tests/CLI sin runtime de Streamlit. ``clear()`` vacía la caché.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any

import pandas as pd

_CACHE: dict[tuple[Any, ...], Any] = {}
_STATS = {"hits": 0, "misses": 0}


def _signature(path: Path) -> tuple[str, int, int]:
    try:
        stat = path.stat()
    except OSError:
        return (str(path), 0, 0)
    return (str(path), stat.st_mtime_ns, stat.st_size)


def _freeze(value: Any) -> Any:
    """Valor hashable para la clave de caché (listas/dicts → tuplas)."""
    if isinstance(value, dict):
        return tuple(sorted((str(k), _freeze(v)) for k, v in value.items()))
    if isinstance(value, (list, tuple, set)):
        return tuple(_freeze(item) for item in value)
    return value


def _cached(key: tuple[Any, ...], loader):
    sig, value = _CACHE.get(key, (None, None))
    if sig is not None and sig == key[0]:
        _STATS["hits"] += 1
        return value
    _STATS["misses"] += 1
    value = loader()
    _CACHE[key] = (key[0], value)
    return value


def read_tsv(path: Path | str, *, fillna: bool = True,
             **kwargs: Any) -> pd.DataFrame:
    """Lee un TSV con caché; devuelve una copia para que quien lo use mute.

    ``kwargs`` se pasan a :func:`pandas.read_csv`. La firma incluye la ruta y
    los argumentos, así que dos lecturas con ``usecols`` distintos no se pisan.
    """
    target = Path(path)
    key = (_signature(target),
           tuple(sorted((str(name), _freeze(value))
                        for name, value in kwargs.items())),
           bool(fillna))
    frame = _cached(key, lambda: _load_tsv(target, fillna, kwargs))
    return frame.copy()


def _load_tsv(path: Path, fillna: bool, kwargs: dict[str, Any]) -> pd.DataFrame:
    if not path.is_file():
        return pd.DataFrame()
    try:
        frame = pd.read_csv(path, sep="\t", dtype=str, **kwargs)
    except (OSError, ValueError, pd.errors.ParserError):
        return pd.DataFrame()
    if fillna:
        frame = frame.fillna("")
    return frame


def read_json(path: Path | str) -> Any:
    """Lee un JSON con caché; lanza ``ValueError`` si no se puede parsear."""
    target = Path(path)
    key = (_signature(target), "json")
    return copy.deepcopy(_cached(key, lambda: json.loads(
        target.read_text(encoding="utf-8"))))


def signature(path: Path | str) -> tuple[str, int, int]:
    """Firma pública de un fichero (ruta, mtime_ns, tamaño)."""
    return _signature(Path(path))


def memo(path: Path | str, tag: str, loader) -> Any:
    """Cachea un valor *derivado* de un fichero (p. ej. GO agregado por gen).

    ``tag`` distingue derivaciones distintas del mismo fichero. El valor se
    devuelve copiado para que el consumidor pueda mutarlo sin romper la caché.
    """
    target = Path(path)
    key = (_signature(target), "derived", tag)
    value = _cached(key, lambda: loader())
    if isinstance(value, pd.DataFrame):
        return value.copy()
    return copy.deepcopy(value)


def stats() -> dict[str, int]:
    """Contadores para tests/diagnóstico."""
    return dict(_STATS)


def clear() -> None:
    _CACHE.clear()
    _STATS["hits"] = 0
    _STATS["misses"] = 0


__all__ = ["clear", "memo", "read_json", "read_tsv", "signature", "stats"]
