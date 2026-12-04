"""Catálogo de genomas anotados: métricas, filtros y comparación.

Este módulo es **puro** (no importa Streamlit ni pandas): lee lo que el
pipeline ya dejó en ``data/`` y devuelve estructuras de Python. La página
«Descubrir → Catálogo» (``webapp/catalog_view.py``) lo usa para explorar los
genomas, filtrarlos, compararlos y abrirlos como «Mi genoma»; los tests y
cualquier herramienta pueden usarlo sin arrancar la interfaz.

Datos que se leen (nada se recalcula)
-------------------------------------
- ``<data_root>/regulation/<genoma>/genes.tsv``: una fila por gen.
- ``<data_root>/regulation/<genoma>/operons.tsv``: una fila por operón.
- ``<data_root>/regulation/<genoma>/operon_genes.tsv``: un enlace
  operón↔gen.
- ``<data_root>/sigma/<genoma>/sigma_summary.json``: ``n_factors`` y
  ``n_factors_validated`` (no todos los genomas lo tienen).
- ``<data_root>/labels/gene_evidence/<genoma>.tsv``: subconjunto con
  etiquetas funcionales.

Los conteos son de **filas del TSV**, no de genes únicos: sirven para
explorar el catálogo y comparar tamaños, no como métrica científica. Un
genoma sin un fichero se tolera: el conteo queda en 0 y ``errors`` explica lo
que faltó.

Rendimiento
-----------
Contar filas exige abrir cada TSV y el catálogo tiene cientos de genomas. Para
que la GUI no repita ese coste en cada rerun hay una caché de proceso por
``(ruta, mtime, tamaño)``: si un fichero cambia, se vuelve a contar.
``clear_cache()`` la vacía (tests, herramientas, datos regenerados).

Ejemplos (doctest)
------------------
>>> catalog_genomes(_demo_root())
['g1', 'g2']
>>> _m = genome_metrics(_demo_root(), "g1")
>>> (_m["genes"], _m["operons"], _m["operon_genes"])
(2, 1, 2)
>>> (_m["sigma_factors"], _m["sigma_validated"], _m["has_labels"])
(3, 1, True)
>>> [row["genome"] for row in catalog_table(_demo_root(), search="G1")]
['g1']
>>> [row["genome"] for row in catalog_table(_demo_root(), only_complete=True)]
['g1']
>>> [row["genome"] for row in compare(_demo_root(), ["g2", "g1", "g1", "nope"])]
['g2', 'g1']
>>> availability_summary(_demo_root())
{'n_genomes': 2, 'with_genes': 2, 'with_operons': 1, 'with_sigma': 1, 'with_labels': 1}
"""
from __future__ import annotations

import csv
import functools
import json
import os
import tempfile
from pathlib import Path
from typing import Any, Iterable

PROJECT_ROOT = Path(__file__).resolve().parents[1]

#: Tope de genomas que devuelve :func:`compare` (la vista añade el suyo).
MAX_COMPARE = 8

#: Cabecera esperada en la primera columna de cada TSV (para no contar el
#: encabezado como dato). Si el fichero no trae cabecera, se cuentan todas las
#: filas: la lectura es tolerante.
_FIRST_COLUMN = {
    "genes.tsv": "genome",
    "operons.tsv": "operon_id",
    "operon_genes.tsv": "operon_id",
}

#: Caché de proceso ``(ruta, mtime_ns, tamaño) -> filas`` (ver docstring).
_CACHE: dict[tuple[str, int, int], int] = {}

#: Tabla canónica id→organismo generada por ``tools/catalog/build_id_table.py``.
ID_TABLE_REL = Path("catalog") / "genome_ids.tsv"

#: Caché de metadatos por raíz de datos y firma de sus fuentes.
_META_CACHE: dict[str, tuple[tuple[tuple[str, int, int], ...],
                             dict[str, dict[str, Any]]]] = {}


# ---------------------------------------------------------------------------
# Utilidades internas
# ---------------------------------------------------------------------------
def _root(data_root: str | Path | None) -> Path:
    """Resuelve la raíz de datos; ``None`` usa ``DNA_DATA_ROOT`` o ``data/``."""
    if data_root is None or not str(data_root).strip():
        return Path(os.environ.get("DNA_DATA_ROOT", str(PROJECT_ROOT / "data")))
    return Path(data_root)


def _read_tsv_dicts(path: Path) -> list[dict[str, str]]:
    try:
        with path.open(encoding="utf-8", newline="") as handle:
            return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]
    except OSError:
        return []


def _clean_meta(value: Any) -> str:
    text = str(value if value is not None else "").strip()
    return "" if text.lower() in {"unknown", "nan", "none"} else text


def _meta_signature(root: Path) -> tuple[tuple[str, int, int], ...]:
    paths = (root / ID_TABLE_REL, root / "reference_genomes.json",
             root / "curation" / "organism_curation.tsv",
             root / "curation" / "genomes_master.tsv")
    signature: list[tuple[str, int, int]] = []
    for path in paths:
        try:
            stat = path.stat()
        except OSError:
            signature.append((str(path), 0, 0))
        else:
            signature.append((str(path), stat.st_mtime_ns, stat.st_size))
    return tuple(signature)


def _metadata_from_sources(root: Path) -> dict[str, dict[str, Any]]:
    """Deriva la tabla al vuelo si ``data/catalog/genome_ids.tsv`` no existe."""
    out: dict[str, dict[str, Any]] = {}
    try:
        refs = json.loads((root / "reference_genomes.json").read_text(
            encoding="utf-8"))
    except (OSError, ValueError):
        refs = []
    for entry in refs if isinstance(refs, list) else []:
        if not isinstance(entry, dict):
            continue
        genome = _clean_meta(entry.get("id") or entry.get("genome"))
        if not genome:
            continue
        out[genome] = {
            "genome": genome, "kind": "reference", "accession": "",
            "organism": _clean_meta(entry.get("species")
                                    or entry.get("organism")),
            "strain": _clean_meta(entry.get("strain")), "phylum": "",
            "size_mb": "", "gc": "", "lifestyle": "",
            "source": "data/reference_genomes.json",
        }
    master = _read_tsv_dicts(root / "curation" / "genomes_master.tsv")
    curated = _read_tsv_dicts(root / "curation" / "organism_curation.tsv")
    for row in master + curated:
        genome = _clean_meta(row.get("genome"))
        if not genome:
            continue
        out[genome] = {
            "genome": genome, "kind": "catalog", "accession": genome,
            "organism": _clean_meta(row.get("organism")),
            "strain": _clean_meta(row.get("strain")),
            "phylum": _clean_meta(row.get("phylum")),
            "size_mb": _clean_meta(row.get("genome_size_mb")
                                   or row.get("size_mb")),
            "gc": _clean_meta(row.get("gc")),
            "lifestyle": _clean_meta(row.get("lifestyle_curated")
                                     or row.get("lifestyle_expected")),
            "source": "data/curation/",
        }
    return out


def _float_or_none(value: Any) -> float | None:
    try:
        return float(str(value).replace(",", "."))
    except (TypeError, ValueError):
        return None


def genome_metadata(data_root: str | Path | None = None) -> dict[str, dict[str, Any]]:
    """Tabla ``id -> {organismo, cepa, filo, tamaño, GC, estilo de vida}``.

    Lee ``<data_root>/catalog/genome_ids.tsv`` (generado por
    ``tools/catalog/build_id_table.py``). Si no existe, deriva los metadatos de
    ``reference_genomes.json`` y ``curation/organism_curation.tsv``. Nunca
    lanza: una raíz sin fuentes devuelve ``{}``.

    >>> genome_metadata(_demo_root()) == {}
    True
    """
    root = _root(data_root)
    key = str(root.resolve()) if root.exists() else str(root)
    signature = _meta_signature(root)
    cached = _META_CACHE.get(key)
    if cached is not None and cached[0] == signature:
        return {name: dict(row) for name, row in cached[1].items()}

    table = root / ID_TABLE_REL
    rows: dict[str, dict[str, Any]] = {}
    if table.is_file():
        for row in _read_tsv_dicts(table):
            genome = _clean_meta(row.get("genome"))
            if not genome:
                continue
            rows[genome] = {
                "genome": genome,
                "kind": _clean_meta(row.get("kind")) or "unknown",
                "accession": _clean_meta(row.get("accession")),
                "organism": _clean_meta(row.get("organism")),
                "strain": _clean_meta(row.get("strain")),
                "phylum": _clean_meta(row.get("phylum")),
                "size_mb": _float_or_none(row.get("size_mb")),
                "gc": _float_or_none(row.get("gc")),
                "lifestyle": _clean_meta(row.get("lifestyle")),
                "source": _clean_meta(row.get("source")),
            }
    else:
        for genome, row in _metadata_from_sources(root).items():
            rows[genome] = {
                **row,
                "size_mb": _float_or_none(row.get("size_mb")),
                "gc": _float_or_none(row.get("gc")),
            }
    _META_CACHE[key] = (signature, {name: dict(row) for name, row in rows.items()})
    return rows


def _metadata_for(root: Path, genome: str) -> dict[str, Any]:
    meta = genome_metadata(root).get(genome)
    if meta is None:
        return {"kind": "unknown", "accession": "", "organism": "",
                "strain": "", "phylum": "", "size_mb": None, "gc": None,
                "lifestyle": "", "source": ""}
    return meta


def _count_rows(path: Path, header: str) -> int:
    """Cuenta filas de datos de un TSV (sin el encabezado), con caché.

    Es tolerante: un fichero inexistente o ilegible devuelve 0 y nunca lanza.
    La cabecera se detecta por el nombre de la primera columna (``header``); si
    no coincide, se cuentan todas las filas no vacías.
    """
    try:
        info = path.stat()
    except OSError:
        return 0
    key = (str(path), info.st_mtime_ns, info.st_size)
    cached = _CACHE.get(key)
    if cached is not None:
        return cached
    try:
        with path.open("rb") as handle:
            first = handle.readline()
            if not first.strip():  # sin cabecera: cuenta todo lo que haya
                total = sum(1 for line in handle if line.strip())
            else:
                rest = sum(1 for line in handle if line.strip())
                token = first.split(b"\t", 1)[0].strip().decode(
                    "utf-8", "replace")
                total = rest if token == header else rest + 1
    except OSError:
        return 0
    _CACHE[key] = total
    return total


def _as_int(value: Any, errors: list[str], field: str) -> int:
    """Convierte a entero no negativo; si no se puede, anota el error."""
    try:
        number = int(value or 0)
    except (TypeError, ValueError):
        errors.append(f"{field} no numérico: {value!r}")
        return 0
    return max(0, number)


def _as_minimum(value: Any) -> int:
    """Normaliza un filtro numérico (``None``/texto inválido -> 0)."""
    try:
        return max(0, int(value or 0))
    except (TypeError, ValueError):
        return 0


def clear_cache() -> None:
    """Vacía la caché de conteos (tests, herramientas, datos regenerados)."""
    _CACHE.clear()


@functools.lru_cache(maxsize=1)
def _demo_root() -> Path:
    """``data_root`` mínimo para los doctests (g1 completo; g2 solo genes).

    Se crea una sola vez por proceso, en un directorio temporal. No se usa en
    la aplicación: solo documenta los ejemplos ejecutables del módulo.
    """
    root = Path(tempfile.mkdtemp(prefix="catalog_doctest_"))
    regulation = root / "regulation"

    g1 = regulation / "g1"
    g1.mkdir(parents=True)
    (g1 / "genes.tsv").write_text(
        "genome\tgene_id\n"
        "g1\tg1_1\n"
        "g1\tg1_2\n", encoding="utf-8")
    (g1 / "operons.tsv").write_text(
        "operon_id\tlabel\n"
        "g1:1\top_1\n", encoding="utf-8")
    (g1 / "operon_genes.tsv").write_text(
        "operon_id\tgene_id\n"
        "g1:1\tg1_1\n"
        "g1:1\tg1_2\n", encoding="utf-8")

    g2 = regulation / "g2"
    g2.mkdir(parents=True)
    (g2 / "genes.tsv").write_text(
        "genome\tgene_id\n"
        "g2\tg2_1\n", encoding="utf-8")

    sigma = root / "sigma" / "g1"
    sigma.mkdir(parents=True)
    (sigma / "sigma_summary.json").write_text(
        json.dumps({"n_factors": 3, "n_factors_validated": 1}),
        encoding="utf-8")

    labels = root / "labels" / "gene_evidence"
    labels.mkdir(parents=True)
    (labels / "g1.tsv").write_text(
        "genome\tgene_id\n"
        "g1\tg1_1\n", encoding="utf-8")
    return root


# ---------------------------------------------------------------------------
# API pública
# ---------------------------------------------------------------------------
def catalog_genomes(data_root: str | Path | None) -> list[str]:
    """Genomas del catálogo: directorios con ``genes.tsv``, en orden alfabético.

    Las entradas ocultas (``.tmp``, etc.) y los ficheros sueltos de
    ``regulation/`` se ignoran. Si no hay ``regulation/`` devuelve ``[]``.

    >>> catalog_genomes(_demo_root())
    ['g1', 'g2']
    >>> catalog_genomes(_demo_root() / "no-existe")
    []
    """
    regulation = _root(data_root) / "regulation"
    if not regulation.is_dir():
        return []
    found: list[str] = []
    try:
        entries = list(regulation.iterdir())
    except OSError:
        return []
    for entry in entries:
        if not entry.is_dir() or entry.name.startswith("."):
            continue
        if (entry / "genes.tsv").is_file():
            found.append(entry.name)
    return sorted(found)


def genome_metrics(data_root: str | Path | None, genome: str) -> dict[str, Any]:
    """Métricas de un genoma, tolerando ficheros ausentes o ilegibles.

    Devuelve un dict con estas claves:

    - ``genome``: nombre del genoma (tal cual se pidió).
    - ``genes``, ``operons``, ``operon_genes``: filas de datos de sus TSV.
    - ``sigma_factors``, ``sigma_validated``: de ``sigma_summary.json``.
    - ``has_operons``: hay al menos un operón.
    - ``has_sigma``: el JSON de sigma existe y es válido.
    - ``has_labels``: existe ``labels/gene_evidence/<genoma>.tsv``.
    - ``organism``, ``strain``, ``phylum``, ``kind``, ``accession``,
      ``size_mb``, ``gc``, ``lifestyle``, ``metadata_source``: de la tabla
      id→organismo (:func:`genome_metadata`); vacíos/``None`` si no hay.
    - ``errors``: lista de motivos tolerados (nunca se lanza excepción).

    >>> metrics = genome_metrics(_demo_root(), "g1")
    >>> metrics["has_operons"], metrics["has_sigma"], metrics["errors"]
    (True, True, [])
    >>> genome_metrics(_demo_root(), "no-existe")["errors"]
    ['sin genes.tsv']
    """
    name = str(genome or "").strip()
    errors: list[str] = []
    metrics: dict[str, Any] = {
        "genome": name,
        "genes": 0,
        "operons": 0,
        "operon_genes": 0,
        "sigma_factors": 0,
        "sigma_validated": 0,
        "has_operons": False,
        "has_sigma": False,
        "has_labels": False,
        "errors": errors,
    }
    if not name:
        errors.append("genoma vacío")
        return metrics

    root = _root(data_root)
    regulation = root / "regulation" / name

    if (regulation / "genes.tsv").is_file():
        metrics["genes"] = _count_rows(regulation / "genes.tsv", "genome")
    else:
        errors.append("sin genes.tsv")
    if (regulation / "operons.tsv").is_file():
        metrics["operons"] = _count_rows(regulation / "operons.tsv",
                                         "operon_id")
    if (regulation / "operon_genes.tsv").is_file():
        metrics["operon_genes"] = _count_rows(
            regulation / "operon_genes.tsv", "operon_id")
    metrics["has_operons"] = metrics["operons"] > 0

    sigma_path = root / "sigma" / name / "sigma_summary.json"
    if sigma_path.is_file():
        try:
            data = json.loads(sigma_path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:  # tolerante: queda has_sigma=False
            errors.append(f"sigma_summary.json ilegible: {exc}")
        else:
            if isinstance(data, dict):
                metrics["has_sigma"] = True
                metrics["sigma_factors"] = _as_int(
                    data.get("n_factors"), errors, "n_factors")
                metrics["sigma_validated"] = _as_int(
                    data.get("n_factors_validated"), errors,
                    "n_factors_validated")
            else:
                errors.append("sigma_summary.json no es un objeto JSON")

    metrics["has_labels"] = (
        root / "labels" / "gene_evidence" / f"{name}.tsv").is_file()
    meta = _metadata_for(root, name)
    metrics.update({
        "kind": meta.get("kind", "unknown"),
        "accession": meta.get("accession", ""),
        "organism": meta.get("organism", ""),
        "strain": meta.get("strain", ""),
        "phylum": meta.get("phylum", ""),
        "size_mb": meta.get("size_mb"),
        "gc": meta.get("gc"),
        "lifestyle": meta.get("lifestyle", ""),
        "metadata_source": meta.get("source", ""),
    })
    return metrics


def catalog_table(data_root: str | Path | None, *, search: str = "",
                  min_genes: int = 0, min_operons: int = 0,
                  only_complete: bool = False) -> list[dict[str, Any]]:
    """Filas del catálogo con los filtros de la vista «Explorar».

    - ``search``: subcadena sin distinguir mayúsculas sobre genoma, organismo,
      cepa o accesión (p. ej. "escherichia").
    - ``min_genes`` / ``min_operons``: umbrales inclusivos (0 = sin filtro).
    - ``only_complete``: exige ``genes > 0`` y ``operons > 0``.

    Devuelve la lista de :func:`genome_metrics` en orden alfabético. Es
    O(número de genomas): abre los TSV de cada uno (con :func:`_count_rows`
    cacheado), nunca carga un genoma completo en memoria.

    >>> [row["genome"] for row in catalog_table(_demo_root())]
    ['g1', 'g2']
    >>> [row["genome"] for row in catalog_table(_demo_root(), min_genes=2)]
    ['g1']
    >>> [row["genome"] for row in catalog_table(_demo_root(), min_operons=1)]
    ['g1']
    >>> catalog_table(_demo_root(), search="zzz")
    []
    """
    needle = str(search or "").strip().casefold()
    minimum_genes = _as_minimum(min_genes)
    minimum_operons = _as_minimum(min_operons)
    rows: list[dict[str, Any]] = []
    for genome in catalog_genomes(data_root):
        metrics = genome_metrics(data_root, genome)
        if needle and not any(
                needle in str(metrics.get(field, "")).casefold()
                for field in ("genome", "organism", "strain", "accession")):
            continue
        if metrics["genes"] < minimum_genes:
            continue
        if metrics["operons"] < minimum_operons:
            continue
        if only_complete and not (metrics["genes"] > 0
                                  and metrics["operons"] > 0):
            continue
        rows.append(metrics)
    return rows


def compare(data_root: str | Path | None,
            genomes: Iterable[str] | str | None) -> list[dict[str, Any]]:
    """Compara genomas concretos: sin duplicados, sin desconocidos, tope 8.

    Conserva el orden pedido, ignora los nombres que no están en el catálogo y
    devuelve como máximo :data:`MAX_COMPARE` filas de :func:`genome_metrics`.

    >>> [row["genome"] for row in compare(_demo_root(), ["g2", "g1", "g1"])]
    ['g2', 'g1']
    >>> compare(_demo_root(), ["fantasma"])
    []
    >>> len(compare(_demo_root(), ["g1", "g2"]))
    2
    """
    if isinstance(genomes, str):
        genomes = [genomes]
    known = set(catalog_genomes(data_root))
    selected: list[dict[str, Any]] = []
    seen: set[str] = set()
    for genome in genomes or ():
        name = str(genome or "").strip()
        if not name or name in seen or name not in known:
            continue
        seen.add(name)
        selected.append(genome_metrics(data_root, name))
        if len(selected) >= MAX_COMPARE:
            break
    return selected


def availability_summary(data_root: str | Path | None) -> dict[str, int]:
    """Cuántos genomas hay y cuántos tienen cada dato (para las métricas).

    >>> availability_summary(_demo_root())
    {'n_genomes': 2, 'with_genes': 2, 'with_operons': 1, 'with_sigma': 1, 'with_labels': 1}
    """
    rows = catalog_table(data_root)
    return {
        "n_genomes": len(rows),
        "with_genes": sum(1 for row in rows if row["genes"] > 0),
        "with_operons": sum(1 for row in rows if row["has_operons"]),
        "with_sigma": sum(1 for row in rows if row["has_sigma"]),
        "with_labels": sum(1 for row in rows if row["has_labels"]),
    }


__all__ = [
    "ID_TABLE_REL", "MAX_COMPARE", "availability_summary", "catalog_genomes",
    "catalog_table", "clear_cache", "compare", "genome_metrics",
    "genome_metadata",
]

if __name__ == "__main__":  # pragma: no cover - utilidad de documentación
    import doctest

    raise SystemExit(doctest.testmod())
