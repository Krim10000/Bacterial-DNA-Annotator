"""Vista **Pockets** de P2Rank: tabla, filtros, residuos y descargas.

Se apoya en las tablas ya calculadas por ``scripts/sigma/102_p2rank_batch.py``
(``data/sigma/structures/p2rank_tier_a/pockets.tsv``) y en las visualizaciones
que P2Rank deja por accesión. **No** ejecuta P2Rank, **no** lee la red y **no**
un visor 3D opcional con py3Dmol/stmol. La vista lista, filtra, muestra
residuos, permite abrir PyMOL/ChimeraX y, si las dependencias están, resalta el
pocket sobre la estructura.

También cruza el pLDDT local del pocket (``pocket_candidates_enriched.tsv``,
o ``pocket_local_plddt.tsv`` como respaldo) por ``(accession, pocket_rank)``.
Así se distingue el **tier global** de la estructura (A/B/C) de la **clase
local** de los residuos del pocket (``high``/``medium``/``low``). Si la tabla
local falta, la vista sigue funcionando y deja esas columnas vacías.

Además cruza el tipo de cavidad (``pocket_catalytic_cross.tsv``, generado por
``scripts/sigma/117_pocket_catalytic_cross.py``) por
``(accession, pocket_rank)``: ``catalytic`` si el pocket solapa residuos
catalíticos de EnzyMM/M-CSA, ``unknown`` si se barrió y no solapa, y
``not_available`` si la accesión no está en el cruce. Un tipo ``catalytic`` es
una **hipótesis de sitio catalítico**, no función confirmada, y el cruce no
evalúa alostería.

Funciones puras (sin runtime de Streamlit): ``load_pockets``,
``filter_pockets``, ``table_view`` y ``resumen``. ``resumen`` se llama así,
sin tilde, para conservar el nombre pedido por la interfaz.

Uso desde ``app.py`` dentro de la pestaña Pockets de Sigma::

    import pockets_view
    pockets_view.render(DATA_ROOT, genome)

Límite central: P2Rank detecta **cavidades geométricas**, no función. Un score
alto no demuestra ligando, sitio catalítico ni actividad enzimática. El pLDDT
local alto solo indica que la geometría local está mejor definida.
"""
from __future__ import annotations

import io
import zipfile
from pathlib import Path

import pandas as pd
import streamlit as st

from i18n import tr

#: Columnas canónicas de la tabla de pockets. Las de catálogo, ``n_residues``
#: y pLDDT local son derivadas o se agregan al cruzar tablas; la vista nunca
#: inventa sus valores.
POCKET_COLUMNS = (
    "accession", "tier", "pocket_rank", "score", "probability",
    "sas_points", "surf_atoms", "residue_ids", "status",
    "genome", "protein_id", "description", "n_residues",
    "local_plddt_mean", "local_plddt_min", "local_plddt_max",
    "local_class", "local_n_found",
    "pocket_type", "catalytic_overlap", "evidence_strength",
    "metal_evidence_level", "candidate_priority", "candidate_class",
    "functional_support", "lmetalsite_n_residues", "lmetalsite_metals",
    "lmetalsite_max_prob", "metal_curated_overlap",
)

#: Columnas que se convierten a número (el resto se conserva como texto).
NUMERIC_INT_COLUMNS = ("pocket_rank", "sas_points", "surf_atoms",
                       "local_n_found", "catalytic_overlap",
                       "lmetalsite_n_residues", "metal_curated_overlap")
NUMERIC_FLOAT_COLUMNS = ("score", "probability",
                         "local_plddt_mean", "local_plddt_min",
                         "local_plddt_max", "lmetalsite_max_prob")

#: Clases de pLDDT local (mismo vocabulario que 108/109).
LOCAL_CLASS_ORDER = ("high", "medium", "low", "not_available")
LOCAL_CLASS_LABELS = {
    "high": "alto (≥0,80)",
    "medium": "medio (0,70–0,80)",
    "low": "bajo (<0,70)",
    "not_available": "sin dato",
}
LOCAL_CLASS_SHORT = {
    "high": "alto",
    "medium": "medio",
    "low": "bajo",
    "not_available": "sin dato",
}

#: Tipos de cavidad del cruce catalítico (117). ``catalytic`` es un tipo
#: compatible por solapamiento con M-CSA, no una función confirmada.
POCKET_TYPE_ORDER = ("catalytic", "unknown", "not_available")
POCKET_TYPE_LABELS = {
    "catalytic": "catalítico (solapa M-CSA)",
    "unknown": "sin solapamiento M-CSA",
    "not_available": "sin cruce catalítico",
}

#: Orden y etiquetas de la tabla que se muestra en pantalla.
TABLE_COLUMNS = (
    ("accession", "Accesión"),
    ("tier", "Tier"),
    ("local_class", "pLDDT local"),
    ("pocket_rank", "Pocket"),
    ("pocket_type", "Tipo"),
    ("catalytic_overlap", "Solape M-CSA"),
    ("metal_evidence_level", "Metal"),
    ("candidate_priority", "Prioridad metal"),
    ("candidate_class", "Clase metal"),
    ("lmetalsite_n_residues", "Res. LMetalSite"),
    ("lmetalsite_metals", "Iones"),
    ("score", "Score"),
    ("local_plddt_mean", "pLDDT local (media)"),
    ("probability", "Probabilidad"),
    ("n_residues", "Residuos (n)"),
    ("residue_ids", "Residuos (primeros)"),
    ("sas_points", "Puntos SAS"),
    ("surf_atoms", "Átomos de superficie"),
    ("genome", "Genoma"),
    ("protein_id", "Proteína"),
)

#: Archivos de visualización que P2Rank puede dejar por accesión.
ASSET_KEYS = ("pml", "cxc", "points", "structure")

#: Tablas de pLDDT local, en orden de preferencia: el diccionario enriquecido
#: (109) ya trae el join; la tabla cruda (108) sirve de respaldo.
LOCAL_PLDDT_FILES = ("pocket_candidates_enriched.tsv",
                     "pocket_local_plddt.tsv")

#: Cruce catalítico por pocket (117): ``pocket_type`` y ``catalytic_overlap``.
POCKET_TYPE_FILE = "pocket_catalytic_cross.tsv"

#: Tabla v3 (134): nivel de evidencia metálica y prioridad.
METAL_V3_FILE = "pocket_multievidence_v3.tsv"
METAL_LEVEL_ORDER = ("confirmed", "strong", "moderate", "weak", "none")
METAL_LEVEL_LABELS = {
    "confirmed": "confirmado (metal curado)",
    "strong": "fuerte (LMetalSite ≥2 res, prob ≥0,90)",
    "moderate": "moderado (LMetalSite)",
    "weak": "débil (LMetalSite/BioMetAll/AlphaFill)",
    "none": "sin evidencia",
}
PRIORITY_ORDER = ("P1", "P2", "P3", "P4", "P5", "none")
PRIORITY_LABELS = {
    "P1": "P1 · metal curado",
    "P2": "P2 · fuerte + función",
    "P3": "P3 · fuerte + apoyo",
    "P4": "P4 · fuerte solo / moderado + función",
    "P5": "P5 · débil / exploratorio",
    "none": "sin candidato",
}


def _empty_frame() -> pd.DataFrame:
    """DataFrame vacío con columnas estables (nunca lanza)."""
    return pd.DataFrame({col: pd.Series(dtype="object")
                         for col in POCKET_COLUMNS})


def _with_attrs(df: pd.DataFrame, *, available: bool, warning: str,
                sources: list[str] | None = None,
                local_source: Path | None = None,
                local_available: bool = False,
                type_source: Path | None = None,
                type_available: bool = False) -> pd.DataFrame:
    df.attrs["pockets_available"] = bool(available)
    df.attrs["pockets_warning"] = str(warning or "")
    df.attrs["pockets_sources"] = list(sources or [])
    df.attrs["pockets_local_plddt_available"] = bool(local_available)
    df.attrs["pockets_local_plddt_source"] = (
        str(local_source) if local_source is not None else "")
    df.attrs["pockets_type_available"] = bool(type_available)
    df.attrs["pockets_type_source"] = (
        str(type_source) if type_source is not None else "")
    return df


def pockets_path(data_root: Path | str, tier: str = "A") -> Path:
    """Ruta convenida de ``pockets.tsv`` para un tier (puede no existir)."""
    return (Path(data_root) / "sigma" / "structures"
            / f"p2rank_tier_{str(tier).strip().lower()}" / "pockets.tsv")


def _pockets_files(data_root: Path | str) -> list[Path]:
    """Todos los ``p2rank_tier_*/pockets.tsv`` presentes, ordenados.

    Se descubre el tier B automáticamente si algún día se genera; la vista no
    depende de un único nombre de carpeta.
    """
    base = Path(data_root) / "sigma" / "structures"
    if not base.is_dir():
        return []
    return sorted(base.glob("p2rank_tier_*/pockets.tsv"))


def _catalog_meta(data_root: Path | str) -> dict[str, dict[str, str]]:
    """Metadatos por accesión desde el catálogo (features como respaldo)."""
    base = Path(data_root) / "sigma" / "structures"
    lookup: dict[str, dict[str, str]] = {}
    for name in ("kaggler_catalog.tsv", "structure_features.tsv"):
        path = base / name
        if not path.exists():
            continue
        try:
            table = pd.read_csv(path, sep="\t", dtype=str,
                                keep_default_na=False)
        except Exception:  # noqa: BLE001 - archivo opcional e ilegible
            continue
        if "accession" not in table.columns:
            continue
        for row in table.to_dict(orient="records"):
            acc = str(row.get("accession") or "").strip()
            if not acc:
                continue
            item = lookup.setdefault(acc, {})
            for key in ("genome", "protein_id", "description", "tier"):
                value = str(row.get(key) or "").strip()
                if value and not item.get(key):
                    item[key] = value
    return lookup


# ------------------------------------------------------- pLDDT local (108/109)
def local_plddt_path(data_root: Path | str) -> Path | None:
    """Primera tabla de pLDDT local disponible, o ``None``.

    Prefiere ``pocket_candidates_enriched.tsv`` (diccionario ya unido) y cae a
    ``pocket_local_plddt.tsv`` (tabla cruda por pocket).
    """
    base = Path(data_root) / "sigma" / "structures"
    for name in LOCAL_PLDDT_FILES:
        path = base / name
        if path.is_file():
            return path
    return None


def _normalize_rank(value) -> str:
    """``1``, ``1.0`` y ``" 1 "`` -> ``"1"`` para cruzar tablas."""
    text = str(value if value is not None else "").strip()
    try:
        return str(int(float(text)))
    except (TypeError, ValueError):
        return text


def _local_class(value) -> str:
    text = str(value if value is not None else "").strip().lower()
    return text if text in LOCAL_CLASS_ORDER else "not_available"


def _local_number(value) -> float | None:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return None


def _local_plddt_lookup(
        data_root: Path | str) -> tuple[dict[tuple[str, str], dict], Path | None]:
    """Índice ``(accession, rank) -> datos locales`` desde la tabla de pLDDT.

    Nunca lanza: si el archivo falta, está vacío o no tiene las columnas
    esperadas, devuelve un índice vacío (y la ruta si el archivo existe) para
    que la vista siga funcionando sin la capa local.
    """
    path = local_plddt_path(data_root)
    if path is None:
        return {}, None
    try:
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except Exception:  # noqa: BLE001 - archivo opcional e ilegible
        return {}, path
    if table.empty or "local_class" not in table.columns:
        return {}, path
    if "accession" not in table.columns or "pocket_rank" not in table.columns:
        return {}, path

    lookup: dict[tuple[str, str], dict] = {}
    for row in table.to_dict(orient="records"):
        acc = str(row.get("accession") or "").strip().upper()
        if not acc:
            continue
        key = (acc, _normalize_rank(row.get("pocket_rank")))
        if key in lookup:
            continue
        n_found = row.get("local_n_found")
        if n_found in (None, ""):
            n_found = row.get("n_found")
        lookup[key] = {
            "local_class": _local_class(row.get("local_class")),
            "local_plddt_mean": _local_number(row.get("local_plddt_mean")),
            "local_plddt_min": _local_number(row.get("local_plddt_min")),
            "local_plddt_max": _local_number(row.get("local_plddt_max")),
            "local_n_found": _local_number(n_found) or 0,
        }
    return lookup, path


# ------------------------------------------------------- tipo de pocket (117)
def pocket_type_path(data_root: Path | str) -> Path | None:
    """Ruta del cruce catalítico por pocket, o ``None`` si no existe."""
    path = Path(data_root) / "sigma" / "structures" / POCKET_TYPE_FILE
    return path if path.is_file() else None


def _pocket_type(value) -> str:
    text = str(value if value is not None else "").strip().lower()
    return text if text in POCKET_TYPE_ORDER else "not_available"


def _pocket_type_lookup(
        data_root: Path | str) -> tuple[dict[tuple[str, str], dict], Path | None]:
    """Índice ``(accession, rank) -> tipo de pocket`` desde el cruce 117.

    Nunca lanza: si la tabla falta, está vacía o no tiene las columnas
    esperadas, devuelve un índice vacío (y la ruta si el archivo existe) para
    que la vista siga funcionando sin la capa catalítica.
    """
    path = pocket_type_path(data_root)
    if path is None:
        return {}, None
    try:
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except Exception:  # noqa: BLE001 - archivo opcional e ilegible
        return {}, path
    if table.empty or "pocket_type" not in table.columns:
        return {}, path
    if "accession" not in table.columns or "pocket_rank" not in table.columns:
        return {}, path

    lookup: dict[tuple[str, str], dict] = {}
    for row in table.to_dict(orient="records"):
        acc = str(row.get("accession") or "").strip().upper()
        if not acc:
            continue
        key = (acc, _normalize_rank(row.get("pocket_rank")))
        if key in lookup:
            continue
        overlap = _local_number(row.get("catalytic_overlap"))
        lookup[key] = {
            "pocket_type": _pocket_type(row.get("pocket_type")),
            "catalytic_overlap": int(overlap) if overlap is not None else None,
            "evidence_strength": str(
                row.get("evidence_strength") or "").strip(),
        }
    return lookup, path


# --------------------------------------------------- evidencia metálica (134)
def metal_v3_path(data_root: Path | str) -> Path | None:
    """Ruta de la tabla v3 de metales, o ``None`` si no existe."""
    path = Path(data_root) / "sigma" / "structures" / METAL_V3_FILE
    return path if path.is_file() else None


def _metal_level(value) -> str:
    text = str(value if value is not None else "").strip().lower()
    return text if text in METAL_LEVEL_ORDER else "none"


def _metal_priority(value) -> str:
    text = str(value if value is not None else "").strip().upper()
    if text in ("P1", "P2", "P3", "P4", "P5"):
        return text
    return "none"


def _metal_v3_lookup(
        data_root: Path | str) -> tuple[dict[tuple[str, str], dict], Path | None]:
    """Índice ``(accession, rank) -> evidencia metálica v3``.

    Nunca lanza: si la tabla falta, está vacía o no tiene las columnas
    esperadas, devuelve un índice vacío.
    """
    path = metal_v3_path(data_root)
    if path is None:
        return {}, None
    try:
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except Exception:  # noqa: BLE001 - archivo opcional e ilegible
        return {}, path
    required = {"accession", "pocket_rank", "metal_evidence_level",
                "candidate_priority"}
    if table.empty or not required.issubset(table.columns):
        return {}, path

    lookup: dict[tuple[str, str], dict] = {}
    for row in table.to_dict(orient="records"):
        acc = str(row.get("accession") or "").strip().upper()
        if not acc:
            continue
        key = (acc, _normalize_rank(row.get("pocket_rank")))
        if key in lookup:
            continue
        n_res = _local_number(row.get("lmetalsite_n_residues"))
        max_prob = _local_number(row.get("lmetalsite_max_prob"))
        overlap = _local_number(row.get("metal_curated_overlap"))
        lookup[key] = {
            "metal_evidence_level": _metal_level(
                row.get("metal_evidence_level")),
            "candidate_priority": _metal_priority(
                row.get("candidate_priority")),
            "candidate_class": str(row.get("candidate_class") or "").strip(),
            "functional_support": str(
                row.get("functional_support") or "").strip(),
            "lmetalsite_n_residues": int(n_res) if n_res is not None else None,
            "lmetalsite_metals": str(
                row.get("lmetalsite_metals") or "").strip(),
            "lmetalsite_max_prob": max_prob,
            "metal_curated_overlap": int(overlap) if overlap is not None else None,
        }
    return lookup, path


def _residue_items(value) -> list[str]:
    """Lista de residuos de una celda ``residue_ids`` (separados por espacio)."""
    if value is None:
        return []
    return [item for item in str(value).replace(",", " ").split() if item]


def _count_residues(value) -> int:
    return len(_residue_items(value))


def format_residues(value, max_items: int = 12) -> str:
    """Resume ``residue_ids`` para la tabla; el TSV mantiene la lista completa."""
    items = _residue_items(value)
    if not items:
        return "—"
    try:
        limit = max(1, int(max_items))
    except (TypeError, ValueError):
        limit = 12
    shown = " ".join(items[:limit])
    remaining = len(items) - limit
    if remaining > 0:
        return f"{shown} … (+{remaining})"
    return shown


def _add_metadata(df: pd.DataFrame, data_root: Path | str) -> pd.DataFrame:
    """Agrega genoma/proteína/descripción desde el catálogo, sin exigirlo."""
    out = df.copy()
    meta = _catalog_meta(data_root)
    for column in ("genome", "protein_id", "description"):
        if column in out.columns:
            continue
        out[column] = out["accession"].map(
            lambda acc: str((meta.get(str(acc)) or {}).get(column) or ""))
    # Si la columna existía pero venía vacía, completar solo las celdas vacías.
    for column in ("genome", "protein_id", "description"):
        values = out[column].astype(str)
        missing = values.eq("") | values.str.lower().isin(("nan", "none"))
        if missing.any():
            filled = out["accession"].map(
                lambda acc: str((meta.get(str(acc)) or {}).get(column) or ""))
            out.loc[missing, column] = filled.loc[missing]
    return out


def load_pockets(data_root: Path | str, genome: str | None = None,
                 tier: str | None = None) -> pd.DataFrame:
    """Carga los pockets P2Rank de forma defensiva.

    Lee todos los ``p2rank_tier_*/pockets.tsv`` que encuentre, normaliza los
    tipos numéricos, cuenta residuos y cruza la accesión con
    ``kaggler_catalog.tsv`` (o ``structure_features.tsv``) para obtener
    ``genome``, ``protein_id`` y ``description``.

    También cruza la tabla de pLDDT local por ``(accession, pocket_rank)``
    (``pocket_candidates_enriched.tsv`` o ``pocket_local_plddt.tsv``). Un
    pocket sin contraparte queda con ``local_class=not_available``; si la tabla
    local no existe, la capa local queda vacía y la carga no falla.

    Y cruza el tipo de cavidad del 117 (``pocket_catalytic_cross.tsv``) por
    ``(accession, pocket_rank)``: ``pocket_type`` (``catalytic``/``unknown``/
    ``not_available``), ``catalytic_overlap`` y ``evidence_strength``. Si la
    tabla no existe, esas columnas quedan vacías.

    ``genome`` y ``tier`` son filtros opcionales. Si no hay archivos, el
    DataFrame vacío conserva las columnas estables y los metadatos de la carga
    quedan en ``df.attrs`` (``pockets_available``, ``pockets_warning``,
    ``pockets_sources``, ``pockets_local_plddt_available``,
    ``pockets_local_plddt_source``, ``pockets_type_available`` y
    ``pockets_type_source``). Nunca lanza por un archivo ausente, vacío o raro.
    """
    files = _pockets_files(data_root)
    local_lookup, local_path = _local_plddt_lookup(data_root)
    local_available = local_path is not None
    type_lookup, type_path = _pocket_type_lookup(data_root)
    type_available = type_path is not None
    metal_lookup, metal_path = _metal_v3_lookup(data_root)
    metal_available = metal_path is not None
    if not files:
        return _with_attrs(
            _empty_frame(), available=False,
            warning="No hay resultados P2Rank: falta "
                    "`data/sigma/structures/p2rank_tier_*/pockets.tsv`.",
            sources=[], local_source=local_path,
            local_available=local_available,
            type_source=type_path, type_available=type_available)

    frames: list[pd.DataFrame] = []
    warnings: list[str] = []
    used: list[str] = []
    for path in files:
        try:
            table = pd.read_csv(path, sep="\t", dtype=str,
                                keep_default_na=False)
        except Exception as exc:  # noqa: BLE001 - la UI no debe romperse
            warnings.append(f"No se pudo leer {path}: {exc}")
            continue
        used.append(str(path))
        if table.empty:
            warnings.append(f"{path.name} existe pero no tiene filas.")
            continue
        for column in POCKET_COLUMNS:
            if column not in table.columns and column != "n_residues":
                table[column] = ""
        frames.append(table)

    if not frames:
        message = " ".join(warnings) or "No hay pockets en las tablas P2Rank."
        return _with_attrs(_empty_frame(), available=False,
                           warning=message, sources=used,
                           local_source=local_path,
                           local_available=local_available,
                           type_source=type_path,
                           type_available=type_available)

    df = pd.concat(frames, ignore_index=True, sort=False)
    df = df.reindex(columns=[c for c in POCKET_COLUMNS if c != "n_residues"]
                    + [c for c in df.columns
                       if c not in POCKET_COLUMNS])
    for column in ("accession", "tier", "residue_ids", "status"):
        df[column] = df[column].fillna("").astype(str).str.strip()
    df["accession"] = df["accession"].replace("", pd.NA)
    df = df[df["accession"].notna()].copy()
    invalid = df["accession"].astype(str).str.contains(r"\s", regex=True)
    if invalid.any():
        warnings.append(
            f"Se ignoraron {int(invalid.sum())} fila(s) con accesión inválida "
            "(espacios): probable línea mal formada de P2Rank.")
        df = df[~invalid].copy()
    if df.empty:
        return _with_attrs(_empty_frame(), available=False,
                           warning="La tabla P2Rank no tiene accesiones.",
                           sources=used, local_source=local_path,
                           local_available=local_available,
                           type_source=type_path,
                           type_available=type_available)

    for column in NUMERIC_INT_COLUMNS:
        df[column] = pd.to_numeric(df[column], errors="coerce").astype("Int64")
    for column in NUMERIC_FLOAT_COLUMNS:
        df[column] = pd.to_numeric(df[column], errors="coerce")

    if local_lookup:
        keys = [(str(acc).strip().upper(), _normalize_rank(rank))
                for acc, rank in zip(df["accession"], df["pocket_rank"])]
        classes: list[str] = []
        means: list[float | None] = []
        minima: list[float | None] = []
        maxima: list[float | None] = []
        found: list[int] = []
        for key in keys:
            item = local_lookup.get(key)
            if item is None:
                classes.append("not_available")
                means.append(None)
                minima.append(None)
                maxima.append(None)
                found.append(0)
                continue
            classes.append(item["local_class"])
            means.append(item["local_plddt_mean"])
            minima.append(item["local_plddt_min"])
            maxima.append(item["local_plddt_max"])
            found.append(int(item["local_n_found"] or 0))
        df["local_class"] = pd.Series(classes, index=df.index,
                                      dtype="object")
        df["local_plddt_mean"] = pd.Series(means, index=df.index,
                                           dtype="float64")
        df["local_plddt_min"] = pd.Series(minima, index=df.index,
                                          dtype="float64")
        df["local_plddt_max"] = pd.Series(maxima, index=df.index,
                                          dtype="float64")
        df["local_n_found"] = pd.Series(found, index=df.index,
                                        dtype="Int64")

    if type_lookup:
        keys = [(str(acc).strip().upper(), _normalize_rank(rank))
                for acc, rank in zip(df["accession"], df["pocket_rank"])]
        types: list[str] = []
        overlaps: list[int | None] = []
        strengths: list[str] = []
        for key in keys:
            item = type_lookup.get(key)
            if item is None:
                types.append("not_available")
                overlaps.append(None)
                strengths.append("")
                continue
            types.append(item["pocket_type"])
            overlaps.append(item["catalytic_overlap"])
            strengths.append(item["evidence_strength"])
        df["pocket_type"] = pd.Series(types, index=df.index, dtype="object")
        df["catalytic_overlap"] = pd.Series(overlaps, index=df.index,
                                           dtype="Int64")
        df["evidence_strength"] = pd.Series(strengths, index=df.index,
                                            dtype="object")

    if metal_lookup:
        keys = [(str(acc).strip().upper(), _normalize_rank(rank))
                for acc, rank in zip(df["accession"], df["pocket_rank"])]
        levels, priorities, classes, supports = [], [], [], []
        n_res, ions, probs, curated = [], [], [], []
        for key in keys:
            item = metal_lookup.get(key)
            if item is None:
                levels.append("none")
                priorities.append("none")
                classes.append("")
                supports.append("")
                n_res.append(None)
                ions.append("")
                probs.append(None)
                curated.append(None)
                continue
            levels.append(item["metal_evidence_level"])
            priorities.append(item["candidate_priority"])
            classes.append(item["candidate_class"])
            supports.append(item["functional_support"])
            n_res.append(item["lmetalsite_n_residues"])
            ions.append(item["lmetalsite_metals"])
            probs.append(item["lmetalsite_max_prob"])
            curated.append(item["metal_curated_overlap"])
        df["metal_evidence_level"] = pd.Series(levels, index=df.index,
                                               dtype="object")
        df["candidate_priority"] = pd.Series(priorities, index=df.index,
                                             dtype="object")
        df["candidate_class"] = pd.Series(classes, index=df.index,
                                          dtype="object")
        df["functional_support"] = pd.Series(supports, index=df.index,
                                             dtype="object")
        df["lmetalsite_n_residues"] = pd.Series(n_res, index=df.index,
                                                dtype="Int64")
        df["lmetalsite_metals"] = pd.Series(ions, index=df.index,
                                            dtype="object")
        df["lmetalsite_max_prob"] = pd.Series(probs, index=df.index,
                                              dtype="float64")
        df["metal_curated_overlap"] = pd.Series(curated, index=df.index,
                                                dtype="Int64")

    df = _add_metadata(df, data_root)
    df["n_residues"] = df["residue_ids"].map(_count_residues).astype("Int64")

    df = df.drop_duplicates(
        subset=["accession", "tier", "pocket_rank"], keep="first")
    df = df.sort_values(["accession", "pocket_rank"],
                        na_position="last").reset_index(drop=True)

    if genome:
        genome_df = filter_pockets(df, genome=genome)
        if genome_df.empty:
            return _with_attrs(
                _empty_frame(), available=True,
                warning=(f"No hay pockets P2Rank para el genoma "
                         f"`{genome}`; hay {len(df)} pockets en "
                         f"{df['accession'].nunique()} accesiones."),
                sources=used, local_source=local_path,
                local_available=local_available,
                type_source=type_path, type_available=type_available)
        df = genome_df
    if tier:
        df = filter_pockets(df, tier=tier)

    warning = " ".join(warnings)
    if df.empty:
        warning = warning or "No quedaron pockets después de filtrar."
    return _with_attrs(df, available=True, warning=warning, sources=used,
                       local_source=local_path,
                       local_available=local_available,
                       type_source=type_path,
                       type_available=type_available)


def _as_list(value) -> list[str]:
    if value is None:
        return []
    if isinstance(value, str):
        value = [value]
    try:
        return [str(item).strip() for item in value if str(item).strip()]
    except TypeError:
        return [str(value).strip()]


def filter_pockets(df: pd.DataFrame | None, *, tier=None,
                   local_class=None, pocket_type=None,
                   metal_level=None, candidate_priority=None,
                   min_probability: float | None = None,
                   min_score: float | None = None,
                   query: str = "", accessions=None,
                   genome: str | None = None) -> pd.DataFrame:
    """Filtra pockets por tier, pLDDT local, tipo, score, accesión, genoma o texto.

    ``tier``, ``local_class``, ``pocket_type``, ``metal_level``,
    ``candidate_priority``, ``accessions`` y ``genome`` aceptan un valor o una
    lista; vacío o ``None`` significa «todos». La
    búsqueda es por subcadena, sin distinguir mayúsculas, en accesión, proteína,
    descripción, residuos, estado, genoma, clase local y tipo de pocket.
    ``min_probability``/``min_score`` descartan las filas sin valor numérico.
    """
    if df is None or not isinstance(df, pd.DataFrame) or df.empty:
        return _empty_frame()
    out = df.copy()

    tiers = _as_list(tier)
    if tiers and "tier" in out.columns:
        wanted = {item.lower() for item in tiers}
        out = out[out["tier"].astype(str).str.lower().isin(wanted)]

    local_classes = _as_list(local_class)
    if local_classes and "local_class" in out.columns:
        wanted = {item.lower() for item in local_classes}
        out = out[out["local_class"].astype(str).str.lower().isin(wanted)]

    pocket_types = _as_list(pocket_type)
    if pocket_types and "pocket_type" in out.columns:
        wanted = {item.lower() for item in pocket_types}
        out = out[out["pocket_type"].astype(str).str.lower().isin(wanted)]

    metal_levels = _as_list(metal_level)
    if metal_levels and "metal_evidence_level" in out.columns:
        wanted = {item.lower() for item in metal_levels}
        out = out[out["metal_evidence_level"].astype(str).str.lower().isin(wanted)]

    priorities = _as_list(candidate_priority)
    if priorities and "candidate_priority" in out.columns:
        wanted = {item.lower() for item in priorities}
        out = out[out["candidate_priority"].astype(str).str.lower().isin(wanted)]

    accs = _as_list(accessions)
    if accs and "accession" in out.columns:
        wanted = {item.lower() for item in accs}
        out = out[out["accession"].astype(str).str.lower().isin(wanted)]

    genomes = _as_list(genome)
    if genomes and "genome" in out.columns:
        wanted = {item.lower() for item in genomes}
        out = out[out["genome"].astype(str).str.lower().isin(wanted)]

    if min_probability is not None and "probability" in out.columns:
        try:
            threshold = float(min_probability)
        except (TypeError, ValueError):
            threshold = 0.0
        values = pd.to_numeric(out["probability"], errors="coerce")
        out = out[values >= threshold]

    if min_score is not None and "score" in out.columns:
        try:
            threshold = float(min_score)
        except (TypeError, ValueError):
            threshold = 0.0
        values = pd.to_numeric(out["score"], errors="coerce")
        out = out[values >= threshold]

    text = str(query or "").strip()
    if text and not out.empty:
        columns = [column for column in
                   ("accession", "tier", "local_class", "pocket_type",
                    "protein_id", "description", "residue_ids", "status",
                    "genome")
                   if column in out.columns]
        if columns:
            mask = pd.Series(False, index=out.index)
            for column in columns:
                mask |= out[column].astype(str).str.contains(
                    text, case=False, na=False, regex=False)
            out = out[mask]

    out = out.reset_index(drop=True)
    out.attrs.update(df.attrs)
    return out


def resumen(df: pd.DataFrame | None) -> dict:
    """Resumen numérico de pockets (sin Streamlit).

    Claves: ``total``, ``structures``, ``genomes``, ``by_tier``,
    ``by_local_class``, ``high_probability`` (probabilidad ≥ 0,5),
    ``median_probability``, ``max_score`` y ``total_residues``.
    """
    empty = {
        "total": 0, "structures": 0, "genomes": 0, "by_tier": {},
        "by_local_class": {}, "by_pocket_type": {},
        "by_metal_level": {}, "by_candidate_priority": {},
        "catalytic_pockets": 0, "metal_pockets": 0, "p2_pockets": 0,
        "high_probability": 0, "median_probability": None,
        "max_score": None, "total_residues": 0,
    }
    if df is None or not isinstance(df, pd.DataFrame) or df.empty:
        return empty

    total = int(len(df))
    structures = (int(df["accession"].nunique())
                  if "accession" in df.columns else 0)
    genomes = 0
    if "genome" in df.columns:
        values = df["genome"].astype(str).str.strip()
        values = values[~values.str.lower().isin(("", "nan", "none", "na"))]
        genomes = int(values.nunique())

    by_tier: dict[str, int] = {}
    if "tier" in df.columns:
        counts = df["tier"].astype(str).value_counts()
        by_tier = {str(key): int(value) for key, value in counts.items()}

    by_local_class: dict[str, int] = {}
    if "local_class" in df.columns:
        classes = df["local_class"].astype(str).str.strip().str.lower()
        classes = classes[~classes.isin(("", "nan", "none", "na", "<na>"))]
        counts = classes.value_counts()
        by_local_class = {str(key): int(value)
                          for key, value in counts.items()}

    by_pocket_type: dict[str, int] = {}
    if "pocket_type" in df.columns:
        types = df["pocket_type"].astype(str).str.strip().str.lower()
        types = types[~types.isin(("", "nan", "none", "na", "<na>"))]
        counts = types.value_counts()
        by_pocket_type = {str(key): int(value)
                          for key, value in counts.items()}

    by_metal_level: dict[str, int] = {}
    if "metal_evidence_level" in df.columns:
        levels = df["metal_evidence_level"].astype(str).str.strip().str.lower()
        levels = levels[~levels.isin(("", "nan", "none", "na", "<na>"))]
        counts = levels.value_counts()
        by_metal_level = {str(key): int(value)
                          for key, value in counts.items()}

    by_candidate_priority: dict[str, int] = {}
    if "candidate_priority" in df.columns:
        priorities = df["candidate_priority"].astype(str).str.strip()
        priorities = priorities[
            ~priorities.str.lower().isin(("", "nan", "none", "na", "<na>"))]
        counts = priorities.value_counts()
        by_candidate_priority = {str(key): int(value)
                                 for key, value in counts.items()}

    probabilities = (pd.to_numeric(df["probability"], errors="coerce")
                     if "probability" in df.columns else pd.Series(dtype=float))
    probabilities = probabilities.dropna()
    scores = (pd.to_numeric(df["score"], errors="coerce")
              if "score" in df.columns else pd.Series(dtype=float))
    scores = scores.dropna()
    residues = (pd.to_numeric(df["n_residues"], errors="coerce")
                if "n_residues" in df.columns else pd.Series(dtype=float))

    return {
        "total": total,
        "structures": structures,
        "genomes": genomes,
        "by_tier": by_tier,
        "by_local_class": by_local_class,
        "by_pocket_type": by_pocket_type,
        "by_metal_level": by_metal_level,
        "by_candidate_priority": by_candidate_priority,
        "catalytic_pockets": by_pocket_type.get("catalytic", 0),
        "metal_pockets": sum(by_metal_level.get(level, 0) for level in
                             ("confirmed", "strong", "moderate")),
        "p2_pockets": by_candidate_priority.get("P2", 0),
        "high_probability": int((probabilities >= 0.5).sum()),
        "median_probability": (round(float(probabilities.median()), 3)
                               if not probabilities.empty else None),
        "max_score": (round(float(scores.max()), 3)
                      if not scores.empty else None),
        "total_residues": int(residues.fillna(0).sum()),
    }


def table_view(df: pd.DataFrame | None) -> pd.DataFrame:
    """Vista legible y estable de la tabla de pockets."""
    columns = [dst for _, dst in TABLE_COLUMNS]
    if df is None or not isinstance(df, pd.DataFrame) or df.empty:
        return pd.DataFrame({col: pd.Series(dtype="object")
                             for col in columns})
    view = pd.DataFrame(index=df.index)
    for source, destination in TABLE_COLUMNS:
        if source == "residue_ids":
            view[destination] = df["residue_ids"].map(format_residues)
        elif source == "metal_evidence_level":
            view[destination] = df[source].map(
                lambda value: METAL_LEVEL_LABELS.get(
                    str(value).strip().lower(), value))
        elif source == "candidate_priority":
            view[destination] = df[source].map(
                lambda value: PRIORITY_LABELS.get(
                    str(value).strip().upper(), value))
        else:
            view[destination] = (df[source] if source in df.columns else "")
    return view.reset_index(drop=True)


def _clean_accession(accession) -> str:
    text = str(accession or "").strip()
    if not text or any(not (ch.isalnum() or ch in "._-") for ch in text):
        return ""
    return text


def _first_existing(candidates) -> Path | None:
    for candidate in candidates:
        if candidate is not None and Path(candidate).is_file():
            return Path(candidate)
    return None


def pocket_asset_paths(data_root: Path | str,
                       accession) -> dict[str, Path | None]:
    """Rutas de visualización de una accesión existentes (o ``None``).

    Claves: ``pml`` (PyMOL), ``cxc`` (ChimeraX), ``points``
    (``*_points.pdb.gz``) y ``structure`` (PDB que cargan los scripts). Si la
    accesión no es válida o no hay carpeta, todas las claves valen ``None``.
    """
    empty = {key: None for key in ASSET_KEYS}
    acc = _clean_accession(accession)
    if not acc:
        return empty
    base = Path(data_root) / "sigma" / "structures" / "p2rank" / acc
    vis = base / "visualizations"
    data = vis / "data"
    pml = _first_existing([
        vis / f"{acc}.pdb_pymol.pml",
        *sorted(vis.glob("*.pdb_pymol.pml")),
    ])
    cxc = _first_existing([
        vis / f"{acc}.pdb_chimerax.cxc",
        *sorted(vis.glob("*.pdb_chimerax.cxc")),
    ])
    points = _first_existing([
        data / f"{acc}.pdb_points.pdb.gz",
        *sorted(data.glob("*_points.pdb.gz")),
        *sorted(vis.glob("*_points.pdb.gz")),
    ])
    structure = _first_existing([
        data / f"{acc}.pdb",
        *sorted(data.glob("*.pdb")),
        Path(data_root) / "sigma" / "structures" / "pdb" / f"{acc}.pdb",
    ])
    return {"pml": pml, "cxc": cxc, "points": points,
            "structure": structure}


def bundle_bytes(data_root: Path | str, accession) -> bytes | None:
    """ZIP en memoria con los scripts y la estructura que necesitan.

    El ``.pml``/``.cxc`` cargan ``data/<acc>.pdb`` y
    ``data/<acc>.pdb_points.pdb.gz`` con rutas relativas. El ZIP reproduce esa
    carpeta ``data/`` para que los comandos de la documentación funcionen al
    descomprimir el archivo. Devuelve ``None`` si no hay scripts.
    """
    acc = _clean_accession(accession)
    if not acc:
        return None
    assets = pocket_asset_paths(data_root, acc)
    if not assets["pml"] and not assets["cxc"]:
        return None
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for key in ("pml", "cxc"):
            path = assets[key]
            if path is not None:
                archive.write(path, arcname=path.name)
        if assets["structure"] is not None:
            archive.write(assets["structure"], arcname=f"data/{acc}.pdb")
        if assets["points"] is not None:
            archive.write(assets["points"],
                          arcname=f"data/{assets['points'].name}")
    return buffer.getvalue()


def _download_frame(df: pd.DataFrame) -> pd.DataFrame:
    """Columnas canónicas para el TSV filtrado (sin columnas internas)."""
    columns = [column for column in POCKET_COLUMNS if column in df.columns]
    return df.reindex(columns=columns)


def _residue_selection(value) -> dict[str, list[int]]:
    """Convierte ``A_12 B_7`` en ``{"A": [12], "B": [7]}`` para py3Dmol."""
    out: dict[str, list[int]] = {}
    for item in _residue_items(value):
        chain, _, resi = item.rpartition("_")
        try:
            number = int(resi)
        except ValueError:
            continue
        out.setdefault(chain or "", []).append(number)
    return out


def _render_3d(structure: Path | None, residues=None) -> None:
    """Visor 3D embebido opcional (py3Dmol/stmol), sin prometer función."""
    if structure is None or not structure.is_file():
        st.caption("No hay PDB local para el visor 3D.")
        return
    try:
        import py3Dmol
        from stmol import showmol
    except Exception:  # noqa: BLE001 - dependencia opcional
        st.caption(
            "`py3Dmol`/`stmol` no están disponibles; usá PyMOL/ChimeraX "
            "o descargá el ZIP."
        )
        return
    try:
        text = structure.read_text(errors="replace")
        view = py3Dmol.view(width=760, height=420)
        view.addModel(text, "pdb")
        view.setStyle({"cartoon": {"color": "spectrum"}})
        selection = _residue_selection(residues)
        for chain, numbers in selection.items():
            sel = {"resi": numbers}
            if chain:
                sel["chain"] = chain
            view.addStyle(sel, {"stick": {"colorscheme": "redCarbon",
                                          "radius": 0.22}})
        view.zoomTo()
        showmol(view, height=420, width=760)
        st.caption(
            "Los residuos resaltados son los del pocket P2Rank. "
            "**Pocket geométrico ≠ función**: el visor no asigna ligando, "
            "actividad ni sitio catalítico."
        )
    except Exception as exc:  # noqa: BLE001 - no romper la vista
        st.caption(f"No se pudo renderizar el visor 3D: {exc}")


def _render_assets(data_root: Path, accession: str, residues=None) -> None:
    """Visor 3D opcional, descargas y comandos para PyMOL/ChimeraX."""
    assets = pocket_asset_paths(data_root, accession)
    available = [key for key in ASSET_KEYS if assets.get(key) is not None]
    st.caption(
        "P2Rank **no genera PNG**: produce scripts de visualización y una nube "
        "de puntos. Esta vista incluye un visor 3D opcional con py3Dmol/stmol "
        "y también permite abrir los scripts en PyMOL o ChimeraX."
    )
    if not available:
        st.info(
            f"No hay visualizaciones P2Rank para `{accession}`. "
            "La tabla de pockets sigue disponible; las visualizaciones se "
            f"buscan en `data/sigma/structures/p2rank/{accession}/"
            "visualizations/`."
        )
        return

    _render_3d(assets["structure"], residues)

    pml, cxc, points = assets["pml"], assets["cxc"], assets["points"]
    cols = st.columns(4)
    if pml is not None:
        cols[0].download_button(
            "⬇️ .pml (PyMOL)", data=pml.read_bytes(), file_name=pml.name,
            mime="text/plain", key=f"pockets_dl_pml_{accession}")
    if cxc is not None:
        cols[1].download_button(
            "⬇️ .cxc (ChimeraX)", data=cxc.read_bytes(), file_name=cxc.name,
            mime="text/plain", key=f"pockets_dl_cxc_{accession}")
    if points is not None:
        cols[2].download_button(
            "⬇️ points.pdb.gz", data=points.read_bytes(),
            file_name=points.name, mime="application/gzip",
            key=f"pockets_dl_points_{accession}")
    bundle = bundle_bytes(data_root, accession)
    if bundle is not None:
        cols[3].download_button(
            "⬇️ ZIP con estructura", data=bundle,
            file_name=f"{accession}_p2rank_visualizacion.zip",
            mime="application/zip",
            key=f"pockets_dl_bundle_{accession}")
        st.caption(
            "El ZIP incluye el `.pml`/`.cxc` y la carpeta `data/` con la "
            "estructura y los puntos: es la forma más simple de abrirlo en "
            "otra máquina."
        )

    st.markdown("**Cómo abrirlo**")
    if bundle is not None:
        st.code(
            "unzip " + f"{accession}_p2rank_visualizacion.zip -d {accession}_p2rank\n"
            f"cd {accession}_p2rank\n"
            f"pymol {accession}.pdb_pymol.pml      # PyMOL\n"
            f"chimerax {accession}.pdb_chimerax.cxc  # ChimeraX",
            language="bash",
        )
    st.caption(
        "Los scripts cargan `data/"
        f"{accession}.pdb` y `data/{accession}.pdb_points.pdb.gz` con rutas "
        "**relativas**: hay que ejecutarlos desde la carpeta que contiene "
        "`data/` (el ZIP ya la prepara). Si abres solo el `.pml` desde otra "
        "carpeta, PyMOL no encontrará la estructura."
    )
    st.code(
        f"# Desde el repositorio, sin descargar nada:\n"
        f"cd data/sigma/structures/p2rank/{accession}/visualizations\n"
        f"pymol {accession}.pdb_pymol.pml\n"
        f"chimerax {accession}.pdb_chimerax.cxc",
        language="bash",
    )


def render(data_root: Path | str, genome: str) -> None:
    """Pinta la pestaña Pockets: métricas, filtros, tabla, residuos y descargas."""
    st.subheader("🕳️ Pockets (P2Rank)")
    st.caption(
        "P2Rank predice **cavidades geométricas** en una estructura. Un pocket "
        "**no es una función**: no demuestra ligando, sitio catalítico ni "
        "actividad. Esta vista no vuelve a correr P2Rank; solo lee resultados "
        "ya calculados y ofrece las visualizaciones para PyMOL/ChimeraX. "
        "La columna **pLDDT local** describe la confianza de los residuos del "
        "pocket y es distinta del **tier global** de la estructura."
    )

    root = Path(data_root)
    pockets = load_pockets(root)
    if pockets.empty:
        st.warning(pockets.attrs.get("pockets_warning")
                   or "No hay resultados P2Rank para mostrar.")
        st.markdown(
            "**Cómo generar los pockets** (no se ejecuta desde la GUI):")
        st.code(
            "python scripts/sigma/102_p2rank_batch.py --tier A --jobs 4",
            language="bash",
        )
        st.caption(
            "La tabla esperada es "
            "`data/sigma/structures/p2rank_tier_a/pockets.tsv`. Esta pestaña "
            "no se rompe si falta el archivo."
        )
        return

    total_stats = resumen(pockets)
    genome_df = (filter_pockets(pockets, genome=genome)
                 if str(genome or "").strip() else pockets)

    if str(genome or "").strip() and genome_df.empty:
        st.info(
            f"El genoma activo `{genome}` no tiene pockets P2Rank en la tabla. "
            f"Hay {total_stats['total']} pockets en "
            f"{total_stats['structures']} accesiones de tier "
            f"{', '.join(sorted(total_stats['by_tier'])) or '—'}."
        )
        use_all = st.checkbox(
            "Ver todas las accesiones disponibles", value=True,
            key="pockets_show_all")
        base = pockets if use_all else genome_df
    elif genome_df.empty:
        base = pockets
    else:
        only_genome = st.checkbox(
            f"Solo el genoma activo (`{genome}`)", value=True,
            key="pockets_only_genome")
        base = genome_df if only_genome else pockets

    st.markdown("#### Filtros")
    tiers = sorted(str(item) for item in pockets["tier"].dropna().unique()
                   if str(item).strip())
    present_classes = {
        str(item).strip().lower()
        for item in pockets["local_class"].dropna().unique()
        if str(item).strip()} if "local_class" in pockets.columns else set()
    local_classes = [name for name in LOCAL_CLASS_ORDER
                     if name in present_classes]
    local_classes += sorted(present_classes - set(LOCAL_CLASS_ORDER))
    present_types = {
        str(item).strip().lower()
        for item in pockets["pocket_type"].dropna().unique()
        if str(item).strip()} if "pocket_type" in pockets.columns else set()
    pocket_types = [name for name in POCKET_TYPE_ORDER
                    if name in present_types]
    pocket_types += sorted(present_types - set(POCKET_TYPE_ORDER))
    f1, f2, f3, f4, f5, f6 = st.columns([1.0, 1.4, 1.4, 1.0, 1.0, 2.0])
    tier_sel = f1.multiselect(
        "Tier de estructura", tiers, default=tiers,
        help="Tier A/B/C describe la calidad global de la estructura de "
             "partida; no es una medida de la calidad local del pocket.",
        key="pockets_tier_filter")
    if local_classes:
        local_sel = f2.multiselect(
            "Clase de pLDDT local", local_classes, default=local_classes,
            format_func=lambda value: tr(LOCAL_CLASS_LABELS.get(value, value)),
            help="pLDDT de los residuos del pocket. Es independiente del tier "
                 "global: un tier C puede tener un pocket localmente alto.",
            key="pockets_local_class_filter")
    else:
        local_sel = []
        f2.caption("Sin datos de `pLDDT local`: "
                   "`pocket_candidates_enriched.tsv` / "
                   "`pocket_local_plddt.tsv` ausentes o vacíos.")
    if pocket_types:
        type_sel = f3.multiselect(
            "Tipo de pocket", pocket_types, default=pocket_types,
            format_func=lambda value: tr(POCKET_TYPE_LABELS.get(value, value)),
            help="`catalytic` = el pocket solapa residuos catalíticos de "
                 "EnzyMM/M-CSA (hipótesis, no función confirmada). "
                 "`unknown` = se barrió y no solapa. `not_available` = la "
                 "accesión no está en el cruce catalítico.",
            key="pockets_pocket_type_filter")
    else:
        type_sel = []
        f3.caption("Sin datos de `pocket_type`: "
                   "`pocket_catalytic_cross.tsv` ausente o vacío.")
    min_probability = f4.slider(
        "Probabilidad mínima", min_value=0.0, max_value=1.0, value=0.0,
        step=0.01, key="pockets_probability_filter")
    min_score = f5.number_input(
        "Score mínimo", min_value=0.0, value=0.0, step=1.0,
        key="pockets_score_filter")
    query = f6.text_input(
        "Buscar accesión, proteína, residuo o genoma",
        placeholder="p. ej. A0PMY7, methyltransferase, A_107",
        key="pockets_query_filter")

    g1, g2, g3 = st.columns([1.5, 1.5, 2.0])
    present_levels = {
        str(item).strip().lower()
        for item in pockets["metal_evidence_level"].dropna().unique()
        if str(item).strip()} if "metal_evidence_level" in pockets.columns else set()
    metal_levels = [name for name in METAL_LEVEL_ORDER
                    if name in present_levels]
    metal_levels += sorted(present_levels - set(METAL_LEVEL_ORDER))
    present_priorities = {
        str(item).strip().upper()
        for item in pockets["candidate_priority"].dropna().unique()
        if str(item).strip()} if "candidate_priority" in pockets.columns else set()
    priorities = [name for name in PRIORITY_ORDER
                  if name in present_priorities]
    priorities += sorted(present_priorities - set(PRIORITY_ORDER))
    if metal_levels:
        metal_sel = g1.multiselect(
            "Evidencia metálica", metal_levels, default=metal_levels,
            format_func=lambda value: tr(METAL_LEVEL_LABELS.get(value, value)),
            help="Nivel ordinal de la capa metálica (134). `strong` exige "
                 "LMetalSite ≥2 residuos con prob ≥0,90; no es una probabilidad.",
            key="pockets_metal_level_filter")
    else:
        metal_sel = []
        g1.caption("Sin tabla v3 de metales: "
                   "`pocket_multievidence_v3.tsv` ausente o vacía.")
    if priorities:
        priority_sel = g2.multiselect(
            "Prioridad metálica", priorities, default=priorities,
            format_func=lambda value: tr(PRIORITY_LABELS.get(value, value)),
            help="P1 confirmado; P2 fuerte + catálisis/consenso alostérico; "
                 "P3 fuerte + apoyo; P4 fuerte solo; P5 débil/exploratorio.",
            key="pockets_priority_filter")
    else:
        priority_sel = []
        g2.caption("Sin prioridad metálica en la tabla v3.")
    g3.caption(
        "La capa metálica es **ordinal**, no una probabilidad. MIB2 no entra "
        "como evidencia positiva; BioMetAll/AlphaFill son apoyo. "
        "Ver `docs/POCKET_PIPELINE_V3.md`.")

    filtered = filter_pockets(
        base, tier=tier_sel, local_class=local_sel, pocket_type=type_sel,
        metal_level=metal_sel, candidate_priority=priority_sel,
        min_probability=min_probability,
        min_score=(float(min_score) if float(min_score) > 0 else None),
        query=query)

    st.caption(
        f"**{len(filtered):,} de {len(base):,}** pockets visibles. "
        "El TSV filtrado incluye la lista completa de `residue_ids`, las "
        "columnas de pLDDT local, el tipo de pocket y la evidencia metálica v3."
    )
    if filtered.empty:
        st.info("Ningún pocket coincide con los filtros.")
        return

    stats = resumen(filtered)
    m1, m2, m3, m4, m5, m6 = st.columns(6)
    m1.metric("Estructuras", f"{stats['structures']:,}")
    m2.metric("Pockets", f"{stats['total']:,}")
    m3.metric("Catalíticos", (f"{stats['catalytic_pockets']:,}"
                              if stats["by_pocket_type"] else "—"))
    m4.metric("Residuos", f"{stats['total_residues']:,}")
    m5.metric("Prob. ≥ 0,5", f"{stats['high_probability']:,}")
    m6.metric("Score máx.", str(stats["max_score"] if
                                stats["max_score"] is not None else "—"))
    if stats["by_local_class"]:
        parts = [
            f"**{stats['by_local_class'].get(name, 0):,}** "
            f"{LOCAL_CLASS_SHORT[name]}"
            for name in LOCAL_CLASS_ORDER
            if stats["by_local_class"].get(name)
        ]
        st.caption(
            "pLDDT local de la selección: " + " · ".join(parts)
            + ". `Tier` es la confianza global del modelo; `pLDDT local` es la "
            "de los residuos del pocket. No son intercambiables.")
    if stats["by_pocket_type"]:
        parts = [
            f"**{stats['by_pocket_type'].get(name, 0):,}** "
            f"{POCKET_TYPE_LABELS[name]}"
            for name in POCKET_TYPE_ORDER
            if stats["by_pocket_type"].get(name)
        ]
        st.caption(
            "Tipo de la selección: " + " · ".join(parts)
            + ". `catalytic` significa solapamiento con residuos catalíticos "
            "de plantilla M-CSA; **no** confirma reacción, sustrato ni función, "
            "y el cruce no evalúa alostería.")
    if stats["by_metal_level"]:
        parts = [
            f"**{stats['by_metal_level'].get(name, 0):,}** "
            f"{METAL_LEVEL_LABELS[name]}"
            for name in METAL_LEVEL_ORDER
            if stats["by_metal_level"].get(name)
        ]
        st.caption(
            "Evidencia metálica de la selección: " + " · ".join(parts)
            + f". Candidatos P2: **{stats['p2_pockets']:,}**. "
            "Es un nivel ordinal, no una probabilidad; MIB2 no entra como "
            "evidencia positiva.")

    slug = "".join(ch if (ch.isalnum() or ch in "-_.") else "_"
                   for ch in str(genome or "genoma"))[:60] or "genoma"
    st.download_button(
        "⬇️ Descargar TSV filtrado",
        data=_download_frame(filtered).to_csv(
            sep="\t", index=False, lineterminator="\n").encode("utf-8"),
        file_name=f"{slug}_p2rank_pockets_filtrado.tsv",
        mime="text/tab-separated-values",
        key="pockets_download_tsv",
    )

    st.markdown("#### Tabla de pockets")
    st.dataframe(
        table_view(filtered), width="stretch", hide_index=True,
        column_config={
            "Score": st.column_config.NumberColumn(format="%.2f"),
            "Probabilidad": st.column_config.NumberColumn(format="%.3f"),
            "pLDDT local (media)": st.column_config.NumberColumn(
                format="%.2f"),
            "Solape M-CSA": st.column_config.NumberColumn(format="%d"),
        },
    )
    st.caption(
        "`pocket_rank` es el orden de P2Rank dentro de la estructura; "
        "`probability` es la probabilidad del modelo P2Rank, no una "
        "probabilidad biológica calibrada. `Tier` (A/B/C) describe la "
        "estructura global; `pLDDT local` describe solo los residuos del "
        "pocket. `Tipo` viene del cruce catalítico: `catalytic` si el pocket "
        "solapa residuos catalíticos de EnzyMM/M-CSA, `unknown` si se barrió y "
        "no solapa, `not_available` si la accesión no está en el cruce. Los "
        "residuos se muestran abreviados en la tabla; el TSV y el detalle "
        "conservan la lista completa (`cadena_residuo`)."
    )
    with st.expander(f"Ver residuos completos ({len(filtered):,} pockets)"):
        residues = filtered.reindex(
            columns=[c for c in ("accession", "tier", "pocket_rank",
                                 "residue_ids", "n_residues")
                     if c in filtered.columns])
        st.dataframe(
            residues.rename(columns={
                "accession": "Accesión", "tier": "Tier",
                "pocket_rank": "Pocket", "residue_ids": "Residuos",
                "n_residues": "N residuos",
            }),
            width="stretch", hide_index=True,
        )

    st.markdown("#### Visualización y descargas por accesión")
    accessions = sorted(str(item) for item in filtered["accession"]
                        .dropna().unique() if str(item).strip())
    if accessions:
        accession = st.selectbox(
            "Accesión para descargar visualizaciones", accessions,
            key="pockets_asset_accession")
        subset = filtered[filtered["accession"].astype(str) == accession]
        residues = None
        if not subset.empty:
            ranks = sorted({int(v) for v in subset["pocket_rank"]
                            if str(v).strip().isdigit()})
            if ranks:
                rank = st.selectbox(
                    "Pocket para el visor 3D", ranks,
                    key="pockets_3d_rank")
                row = subset[subset["pocket_rank"].astype(str) == str(rank)]
                if not row.empty:
                    residues = row.iloc[0].get("residue_ids")
        _render_assets(root, accession, residues)

    st.markdown("---")
    st.caption(
        "**Límites.** P2Rank detecta cavidades geométricas sobre una "
        "estructura predicha o experimental; **pocket ≠ función**. Un score "
        "alto no implica ligando, cofactor, sitio catalítico ni validación "
        "experimental. `probability` es del modelo y no está calibrada como "
        "probabilidad biológica. `tier` describe la estructura de partida "
        "(Kaggler/AlphaFold), no la calidad del pocket. `local_class` describe "
        "el pLDDT de los residuos del pocket y tampoco demuestra función: un "
        "pocket C con pLDDT local alto sigue siendo solo una cavidad. P2Rank "
        "no genera PNG: las visualizaciones son scripts `.pml`/`.cxc` y "
        "`_points.pdb.gz`; el visor 3D embebido es solo una ayuda, no una "
        "validación. La asociación con el genoma se hace por "
        "accesión vía `kaggler_catalog.tsv`; si falta el catálogo, la vista "
        "sigue mostrando los pockets pero no puede atribuirlos a un genoma. "
        "`pocket_type=catalytic` es un solapamiento con residuos catalíticos "
        "de plantilla M-CSA: **no** confirma reacción, sustrato ni función. "
        "La alostería no está evaluada: no hay predictor de sitio alostérico "
        "en el pipeline, así que ningún pocket lleva esa etiqueta."
    )
    sources = pockets.attrs.get("pockets_sources") or []
    if sources:
        st.caption("Fuente: " + ", ".join(f"`{Path(p).name}`"
                                          for p in sources) + ".")
    local_source = pockets.attrs.get("pockets_local_plddt_source")
    if local_source:
        st.caption(f"pLDDT local: `{Path(local_source).name}` "
                   "(join por accesión y `pocket_rank`).")
    type_source = pockets.attrs.get("pockets_type_source")
    if type_source:
        st.caption(f"Tipo de pocket: `{Path(type_source).name}` "
                   "(join por accesión y `pocket_rank`; M-CSA vía EnzyMM).")
