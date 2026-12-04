"""Aristas condición/entorno → TF (``condition_edges``).

El módulo publica, para un genoma, los pares conocidos de la tabla de
referencia ``data/regulatory/conditions/condition_sensor_map.tsv`` que enlazan
una condición o un metabolito con la actividad de un TF.

Reglas deliberadas
------------------
* Solo se emite una fila si el TF aparece en ``tf_candidates``/``regulon`` o
  si ``effector_consensus`` trae una arista local para ese TF. **No se
  inventan** TF ni condiciones.
* ``claim_level`` siempre es ``curated_reference``: la fuente es la tabla
  curada, no una medición de este genoma.
* ``status`` distingue tres situaciones:
  ``reference`` (TF confirmado y una arista local curada coincide),
  ``candidate`` (TF confirmado sin coincidencia local) y
  ``not_checked`` (el TF solo consta como gen o arista de efector, sin
  confirmación local como TF).
* La tabla se lee en runtime; **no** se consultan PRODORIC, RegulonDB ni
  CASES/GT, y no se recalcula ninguna fuente.
* No cierra ningún lazo: una arista condición→TF no demuestra regulación,
  unión, transporte ni fenotipo.
"""
from __future__ import annotations

import csv
import json
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable, Mapping

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext

MODULE_ID = "condition_edges"
VERSION = "0.1.0"

#: Nivel de evidencia de toda fila publicada: procede de la tabla curada.
CLAIM_LEVEL = "curated_reference"

#: Estados posibles de una fila.
STATUS_REFERENCE = "reference"
STATUS_CANDIDATE = "candidate"
STATUS_NOT_CHECKED = "not_checked"
STATUSES: tuple[str, ...] = (
    STATUS_REFERENCE, STATUS_CANDIDATE, STATUS_NOT_CHECKED,
)

#: Contrato de la tabla de referencia curada.
REFERENCE_COLUMNS: tuple[str, ...] = (
    "tf", "condition", "metabolite", "effect", "sign", "source", "evidence",
)

#: Contrato exacto de ``condition_edges.tsv``.
OUTPUT_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "condition", "metabolite", "effect", "sign", "source",
    "evidence", "claim_level", "status",
)

#: Ruta relativa a ``data_root``.
REFERENCE_RELATIVE: Path = (
    Path("regulatory") / "conditions" / "condition_sensor_map.tsv"
)

#: Valores que cuentan como ``tf_candidate=yes``.
_TRUE_VALUES = frozenset({"yes", "true", "1", "y", "si", "sí"})

#: ``claim_level`` de ``effector_consensus`` que puede apoyar una fila.
_CURATED_CLAIMS = frozenset({"curated_reference", "curated", "reference"})

#: Normalización de signos.
_SIGN_MAP = {
    "+": "+", "positive": "+", "activation": "+", "activates": "+",
    "activador": "+", "activadora": "+", "up": "+", "co_repressor": "+",
    "coactivator": "+", "co-activator": "+",
    "-": "-", "negative": "-", "repression": "-", "represses": "-",
    "repressor": "-", "inhibits": "-", "inactivates": "-",
    "represor": "-", "represora": "-", "down": "-",
    "unknown": "unknown", "desconocido": "unknown", "": "",
}


# ---------------------------------------------------------------------------
# Lectura, escritura y normalización
# ---------------------------------------------------------------------------
def text(value: Any) -> str:
    """Devuelve texto limpio y sin ``None``."""
    return str(value or "").strip()


def _first(row: Mapping[str, Any], *keys: str) -> str:
    for key in keys:
        value = text(row.get(key))
        if value:
            return value
    return ""


def _key(value: Any) -> str:
    """Clave de comparación tolerante a mayúsculas y espacios."""
    text_value = text(value).replace("–", "-").replace("—", "-")
    return " ".join(text_value.split()).casefold()


def _short(value: Any, limit: int = 260) -> str:
    clean = " ".join(text(value).split())
    return clean if len(clean) <= limit else clean[: limit - 1] + "…"


def _normalize_sign(value: Any) -> str:
    mapped = _SIGN_MAP.get(_key(value), None)
    if mapped is not None:
        return mapped
    cleaned = _key(value)
    return cleaned if cleaned in {"+", "-"} else "unknown"


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV tolerante a BOM, líneas vacías y columnas faltantes."""
    return [dict(row) for row in _iter_tsv(path)]


def _iter_tsv(path: Path) -> Iterable[dict[str, str]]:
    path = Path(path)
    if not path.exists():
        return
    try:
        with path.open(encoding="utf-8-sig", errors="replace",
                       newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row and any(text(value) for value in row.values()):
                    yield dict(row)
    except OSError:
        return


def _read_table(path: Path) -> tuple[tuple[str, ...], list[dict[str, str]]]:
    with Path(path).open(encoding="utf-8-sig", errors="replace",
                         newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = tuple(reader.fieldnames or ())
        rows = [dict(row) for row in reader
                if row and any(text(value) for value in row.values())]
    return header, rows


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              columns: tuple[str, ...] = OUTPUT_COLUMNS) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


# ---------------------------------------------------------------------------
# Sinónimos de metabolitos y condiciones
# ---------------------------------------------------------------------------
#: Cada grupo declara el nombre canónico y sus alias. La comparación es por
#: palabra completa; ``fe`` no se usa como subcadena de ``ferric``.
METABOLITE_ALIASES: dict[str, tuple[str, ...]] = {
    "O2": ("o2", "oxygen", "dioxygen", "oxígeno", "oxigeno", "molecular oxygen"),
    "Fe2+": ("fe2+", "fe(ii)", "fe", "iron", "iron(ii)", "hierro",
             "ferrous", "iron-replete", "iron replete"),
    "H2O2": ("h2o2", "hydrogen peroxide", "peroxide", "peróxido de hidrógeno",
             "peroxido de hidrogeno"),
    "phosphate": ("phosphate", "fosfato", "inorganic phosphate", "pi",
                  "phosphate starvation"),
    "c-di-GMP": ("c-di-gmp", "cyclic di-gmp", "cyclic digmp",
                 "bis-(3'-5')-cyclic dimeric gmp"),
    "C12-HSL": ("c12-hsl", "3-oxo-c12-hsl", "3-oxo-c12 hsl",
                "n-(3-oxododecanoyl)-l-homoserine lactone"),
    "C4-HSL": ("c4-hsl", "n-butyryl-l-homoserine lactone",
               "n-butanoyl-l-homoserine lactone"),
    "AIP": ("aip", "autoinducing peptide"),
    "glucose": ("glucose", "glucosa", "d-glucose"),
    "cAMP": ("camp", "cyclic amp", "cyclic-amp", "3',5'-cyclic amp",
             "cyclic adenosine monophosphate"),
}

CONDITION_ALIASES: dict[str, tuple[str, ...]] = {
    "anaerobiosis": ("anaerobiosis", "anaerobic", "anaerobic growth",
                     "anaerobio", "low oxygen", "hypoxia"),
    "iron-replete": ("iron-replete", "iron replete", "iron sufficiency",
                     "high iron", "hierro"),
    "H2O2 stress": ("h2o2 stress", "oxidative stress", "peroxide stress",
                    "estrés oxidativo", "estres oxidativo"),
    "phosphate limitation": ("phosphate limitation", "phosphate starvation",
                             "limitación de fosfato", "limitacion de fosfato"),
    "high c-di-GMP": ("high c-di-gmp", "elevated c-di-gmp"),
    "C12-HSL quorum sensing": ("c12-hsl quorum sensing", "c12-hsl",
                               "las quorum sensing"),
    "C4-HSL quorum sensing": ("c4-hsl quorum sensing", "c4-hsl",
                              "rhl quorum sensing"),
    "AIP quorum sensing": ("aip quorum sensing", "aip", "agr quorum sensing"),
    "glucose excess": ("glucose excess", "glucose", "glucosa",
                       "carbon catabolite repression", "ccr"),
    "glucose limitation": ("glucose limitation", "low glucose",
                           "glucose starvation", "camp high"),
}


def _alias_table(groups: Mapping[str, Iterable[str]]) -> dict[str, str]:
    table: dict[str, str] = {}
    for canonical, aliases in groups.items():
        table[_key(canonical)] = canonical
        for alias in aliases:
            table[_key(alias)] = canonical
    return table


_METABOLITE_ALIAS_TABLE = _alias_table(METABOLITE_ALIASES)
_CONDITION_ALIAS_TABLE = _alias_table(CONDITION_ALIASES)


def _canonical(value: Any, table: Mapping[str, str]) -> str:
    """Devuelve el nombre canónico de un metabolito/condición, o ``""``."""
    clean = _key(value)
    if not clean:
        return ""
    if clean in table:
        return table[clean]
    padded = f" {clean} "
    best_alias = ""
    best_canonical = ""
    for alias, canonical in table.items():
        if len(alias) < 3:
            continue
        if f" {alias} " in padded and len(alias) > len(best_alias):
            best_alias = alias
            best_canonical = canonical
    return best_canonical


def _canonical_metabolite(value: Any) -> str:
    return _canonical(value, _METABOLITE_ALIAS_TABLE)


def _canonical_condition(value: Any) -> str:
    return _canonical(value, _CONDITION_ALIAS_TABLE)


def _canonical_exact(value: Any, table: Mapping[str, str]) -> str:
    """Canonicaliza solo por alias exacto (sin coincidencia por subcadena).

    Se usa para transporte: ``(2S)-2-hydroxy-3-oxobutyl phosphate`` no debe
    confundirse con el metabolito ``phosphate`` de la referencia.
    """
    return table.get(_key(value), "")


# ---------------------------------------------------------------------------
# Tabla de referencia
# ---------------------------------------------------------------------------
def reference_path(data_root: Path) -> Path:
    return Path(data_root) / REFERENCE_RELATIVE


def load_reference(data_root: Path) -> tuple[list[dict[str, str]], Path,
                                             list[str]]:
    """Carga y valida la tabla de referencia curada.

    Falla de forma explícita si la tabla no existe, está vacía o no tiene las
    columnas del contrato: sin referencia no hay nada que emitir y no se debe
    devolver una tabla vacía como si se hubiera comprobado algo.
    """
    path = reference_path(data_root)
    if not path.exists():
        raise FileNotFoundError(
            "Falta la tabla de referencia "
            f"{REFERENCE_RELATIVE.as_posix()}; sin ella no se pueden emitir "
            "aristas condición→TF.")
    header, raw_rows = _read_table(path)
    if not header:
        raise ValueError(f"La tabla de referencia {path} está vacía.")
    missing = [column for column in REFERENCE_COLUMNS if column not in header]
    if missing:
        raise ValueError(
            f"La tabla de referencia {path} no tiene las columnas "
            f"obligatorias: {', '.join(missing)}.")
    if not raw_rows:
        raise ValueError(f"La tabla de referencia {path} no tiene filas.")

    warnings: list[str] = []
    rows: list[dict[str, str]] = []
    seen: set[tuple[str, ...]] = set()
    for raw in raw_rows:
        row = {column: text(raw.get(column)) for column in REFERENCE_COLUMNS}
        if not row["tf"]:
            warnings.append(
                f"Fila de referencia sin tf ignorada: {_short(raw, 120)}")
            continue
        sign = _normalize_sign(row["sign"])
        if sign not in {"+", "-"}:
            warnings.append(
                f"Signo no reconocido para {row['tf']}/{row['condition']}: "
                f"{row['sign']!r}; la fila no puede apoyarse localmente.")
        row["sign"] = sign if sign in {"+", "-"} else "unknown"
        row["tf_key"] = _key(row["tf"])
        row["condition_key"] = (_canonical_condition(row["condition"])
                                or _key(row["condition"]))
        row["metabolite_key"] = (_canonical_metabolite(row["metabolite"])
                                 or _key(row["metabolite"]))
        signature = (row["tf_key"], row["condition_key"],
                     row["metabolite_key"], _key(row["effect"]), row["sign"])
        if signature in seen:
            continue
        seen.add(signature)
        rows.append(row)
    if not rows:
        raise ValueError(
            f"La tabla de referencia {path} no contiene filas utilizables.")
    return rows, path, warnings


# ---------------------------------------------------------------------------
# Fuentes locales del genoma
# ---------------------------------------------------------------------------
def _source_paths(data_root: Path, out_root: Path,
                  genome: str) -> dict[str, Path]:
    regulation = Path(data_root) / "regulation" / genome
    return {
        "genes": regulation / "genes.tsv",
        "regulon": regulation / "regulon.json",
        "tf_candidates": (Path(data_root) / "tf_candidates" / genome /
                          "tf_candidates.tsv"),
        "effector_consensus": (Path(out_root) / "effector_consensus" / genome /
                               "tf_effector_edges.tsv"),
        "transport_inference": (Path(out_root) / "transport_inference" / genome /
                                "transport_inference.tsv"),
    }


def _index_genes(path: Path, warnings: list[str]) -> dict[str, dict[str, str]]:
    index: dict[str, dict[str, str]] = {}
    n_rows = 0
    for row in _iter_tsv(path):
        n_rows += 1
        for column in ("gene_name", "gene", "locus_tag", "gene_id",
                       "protein_id"):
            key = _key(row.get(column))
            if key and key not in index:
                index[key] = row
    if not path.exists():
        warnings.append(
            f"Sin {path}; no se puede anotar el gen local del TF.")
    elif not n_rows:
        warnings.append(f"{path} existe pero no tiene filas.")
    return index


def _index_tf_candidates(path: Path, warnings: list[str]) -> tuple[
        dict[str, dict[str, Any]], int, int]:
    index: dict[str, dict[str, Any]] = {}
    n_rows = 0
    confirmed_keys: set[str] = set()
    for row in _iter_tsv(path):
        n_rows += 1
        gene = _first(row, "gene", "gene_name", "tf", "name")
        key = _key(gene)
        if not key:
            continue
        flag = _key(_first(row, "tf_candidate", "is_tf"))
        confirmed = flag in _TRUE_VALUES
        if key not in index:
            index[key] = {
                "row": row,
                "gene": gene,
                "confirmed": confirmed,
                "flag": flag,
            }
        if confirmed:
            confirmed_keys.add(key)
    if not path.exists():
        warnings.append(
            f"Sin {path}; la lista local de TF se limita al regulón y a las "
            "aristas de efector.")
    elif not n_rows:
        warnings.append(f"{path} existe pero no tiene filas.")
    return index, n_rows, len(confirmed_keys)


def _load_regulon(path: Path, warnings: list[str]) -> set[str]:
    if not path.exists():
        warnings.append(
            f"Sin {path}; no se usa la lista de TF del regulón.")
        return set()
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        warnings.append(f"No se pudo leer {path}: {exc}; no se usa.")
        return set()

    tfs: set[str] = set()
    if isinstance(payload, dict):
        # ``tfs_modeled`` es la lista del modelo (p. ej. el set de E. coli
        # aplicado a otro genoma); no prueba que el TF exista localmente.
        for value in payload.get("tfs_present") or ():
            key = _key(value)
            if key:
                tfs.add(key)
        edges = payload.get("edges") or ()
        nodes = payload.get("nodes") or ()
    elif isinstance(payload, list):
        edges = payload
        nodes = ()
    else:
        edges = ()
        nodes = ()
    for edge in edges:
        if not isinstance(edge, dict):
            continue
        for column in ("tf", "regulator", "tf_name"):
            key = _key(edge.get(column))
            if key:
                tfs.add(key)
    for node in nodes:
        if not isinstance(node, dict):
            continue
        if _key(node.get("type")) not in {"tf", "regulator"}:
            continue
        for column in ("id", "name", "tf", "label"):
            key = _key(node.get(column))
            if key:
                tfs.add(key)
    return tfs


def _index_effectors(path: Path, warnings: list[str]) -> tuple[
        dict[str, list[dict[str, str]]], int]:
    index: dict[str, list[dict[str, str]]] = defaultdict(list)
    n_rows = 0
    for row in _iter_tsv(path):
        n_rows += 1
        key = _key(_first(row, "tf", "regulator", "tf_name"))
        if not key:
            continue
        if not _first(row, "effector", "metabolite", "ligand") and not _first(
                row, "condition", "condicion"):
            continue
        index[key].append(row)
    if not path.exists():
        warnings.append(
            f"Sin {path}; los pares de referencia quedan como candidate si "
            "el TF está confirmado, o not_checked si solo consta como gen.")
    elif not n_rows:
        warnings.append(f"{path} existe pero no tiene filas.")
    return index, n_rows


def _index_transport(path: Path, warnings: list[str]) -> tuple[
        dict[str, list[dict[str, str]]], int]:
    index: dict[str, list[dict[str, str]]] = defaultdict(list)
    n_rows = 0
    for row in _iter_tsv(path):
        n_rows += 1
        metabolite = _first(row, "metabolite", "effector", "ligand")
        key = (_canonical_exact(metabolite, _METABOLITE_ALIAS_TABLE)
               or _key(metabolite))
        if key:
            index[key].append(row)
    if not path.exists():
        warnings.append(
            f"Sin {path} (opcional); no se agrega contexto de transporte.")
    return index, n_rows


def _load_local(data_root: Path, out_root: Path, genome: str,
                warnings: list[str]) -> dict[str, Any]:
    paths = _source_paths(data_root, out_root, genome)
    genes = _index_genes(paths["genes"], warnings)
    candidates, n_candidates, n_confirmed = _index_tf_candidates(
        paths["tf_candidates"], warnings)
    regulon = _load_regulon(paths["regulon"], warnings)
    effectors, n_effectors = _index_effectors(
        paths["effector_consensus"], warnings)
    transport, n_transport = _index_transport(
        paths["transport_inference"], warnings)
    return {
        "paths": paths,
        "genes": genes,
        "candidates": candidates,
        "regulon": regulon,
        "effectors": effectors,
        "transport": transport,
        "counts": {
            "genes": len(genes),
            "tf_candidates": n_candidates,
            "tf_confirmed": n_confirmed,
            "effector_consensus": n_effectors,
            "transport_inference": n_transport,
        },
    }


# ---------------------------------------------------------------------------
# Enlace referencia × genoma
# ---------------------------------------------------------------------------
def _same_pair(row: Mapping[str, Any], metabolite_key: str,
               condition_key: str) -> bool:
    """¿La fila local habla del mismo metabolito o de la misma condición?"""
    effector = _first(row, "effector", "metabolite", "ligand")
    condition = _first(row, "condition", "condicion")
    effector_key = _canonical_metabolite(effector) or _key(effector)
    condition_value = _canonical_condition(condition) or _key(condition)
    if metabolite_key and effector_key == metabolite_key:
        return True
    if condition_key and condition_value == condition_key:
        return True
    # Un efector de tipo «condición» puede traer el metabolito en `condition`.
    if metabolite_key and condition_value == metabolite_key:
        return True
    if condition_key and effector_key == condition_key:
        return True
    return False


def _effector_support(ref: Mapping[str, str],
                      effector_rows: Iterable[Mapping[str, str]]) -> tuple[
                          bool, list[str], list[str]]:
    """Busca coincidencia curada de metabolito/condición y signo.

    Devuelve ``(hay_soporte, detalles, detalles_no_concluyentes)``. Solo una
    fila con ``claim_level`` curado y el mismo signo puede convertir el par en
    ``reference``.
    """
    support: list[str] = []
    weak: list[str] = []
    ref_sign = ref.get("sign", "")
    for row in effector_rows:
        if not _same_pair(row, ref["metabolite_key"],
                          ref["condition_key"]):
            continue
        effector = (_first(row, "effector", "metabolite", "ligand")
                    or _first(row, "condition", "condicion"))
        claim = _key(_first(row, "claim_level"))
        sign = _normalize_sign(_first(row, "sign"))
        status = _first(row, "status") or "?"
        note = " (consenso en conflicto)" if _key(status) == "conflict" else ""
        detail = (f"{_short(effector, 80)} sign={sign or '?'} "
                  f"claim={claim or '?'} status={status}{note}")
        if claim not in _CURATED_CLAIMS:
            weak.append(detail + " (no curado)")
            continue
        if ref_sign in {"+", "-"} and sign == ref_sign:
            support.append(detail)
        elif ref_sign in {"+", "-"} and sign in {"+", "-"}:
            weak.append(detail + f" (signo ≠ {ref_sign})")
        else:
            weak.append(detail + " (signo no comparable)")
    return bool(support), support, weak


def _transport_evidence(
        transport_rows: Iterable[Mapping[str, str]]) -> list[str]:
    details: list[str] = []
    for row in transport_rows:
        metabolite = _first(row, "metabolite", "effector", "ligand")
        details.append(
            f"{_short(metabolite, 60)} direction={_first(row, 'direction') or '?'} "
            f"status={_first(row, 'status') or '?'} "
            f"claim={_first(row, 'claim_level') or '?'}")
        if len(details) >= 2:
            break
    return details


def _compose_evidence(ref: Mapping[str, str],
                      candidate: Mapping[str, Any] | None,
                      gene: Mapping[str, str] | None,
                      in_regulon: bool,
                      support: list[str],
                      weak: list[str],
                      effector_rows: list[Mapping[str, str]],
                      transport_rows: list[Mapping[str, str]],
                      status: str) -> str:
    parts = [f"referencia: {_short(ref.get('evidence'), 300)}"]
    if candidate is not None:
        row = candidate["row"]
        parts.append(
            "tf_candidates: "
            f"gene={candidate['gene']} tf_candidate={candidate['flag'] or '?'} "
            f"status={_first(row, 'status') or '?'} "
            f"confidence={_first(row, 'confidence') or '?'}")
    elif gene is not None:
        parts.append(
            "genes.tsv: gen presente "
            f"({_first(gene, 'gene_name', 'locus_tag', 'gene_id')}); "
            "sin fila en tf_candidates")
    if in_regulon:
        parts.append("regulon: TF presente en regulon.json")
    if support:
        parts.append("effector_consensus: " + " | ".join(support[:3]))
    elif weak:
        parts.append("effector_consensus: coincidencia no concluyente: "
                     + " | ".join(weak[:2]))
    elif effector_rows:
        parts.append(
            "effector_consensus: sin coincidencia de metabolito/condición/signo")
    else:
        parts.append("effector_consensus: sin arista local para el TF")
    if transport_rows:
        parts.append("transport_inference: "
                     + " | ".join(_transport_evidence(transport_rows))
                     + " (no demuestra sensor ni unión)")
    if status == STATUS_CANDIDATE:
        parts.append(
            "estado candidate: el par es de referencia y el TF está "
            "confirmado, pero no hay evidencia local curada que lo apoye; "
            "no demuestra regulación en este genoma")
    elif status == STATUS_NOT_CHECKED:
        parts.append(
            "estado not_checked: el TF solo consta como gen o arista de "
            "efector; no se comprobó localmente su identidad como TF")
    return " || ".join(part for part in parts if part)


def build(out_root: Path, genome: str, data_root: Path, *,
          include_candidates: bool = True,
          include_not_checked: bool = True) -> dict[str, Any]:
    """Construye las aristas condición→TF de un genoma.

    No escribe archivos; :func:`run_fn` se encarga de eso.
    """
    genome = text(genome)
    if not genome:
        raise ValueError("Selecciona un genoma.")
    out_root = Path(out_root)
    data_root = Path(data_root)

    warnings: list[str] = []
    reference_rows, ref_path, ref_warnings = load_reference(data_root)
    warnings.extend(ref_warnings)
    local = _load_local(data_root, out_root, genome, warnings)
    counts = local["counts"]

    rows: list[dict[str, str]] = []
    emitted: set[tuple[str, ...]] = set()
    by_tf: dict[str, int] = {}
    by_status: dict[str, int] = {}
    by_condition: dict[str, int] = {}
    by_metabolite: dict[str, int] = {}
    missing_pairs: list[str] = []
    skipped_pairs: list[str] = []
    present_tfs: set[str] = set()
    confirmed_tfs: set[str] = set()
    n_pairs_present = 0
    n_transport_matched = 0

    for ref in reference_rows:
        key = ref["tf_key"]
        candidate = local["candidates"].get(key)
        gene = local["genes"].get(key)
        in_regulon = key in local["regulon"]
        effector_rows = local["effectors"].get(key, [])
        present = (candidate is not None or in_regulon or bool(effector_rows))
        pair_label = f"{ref['tf']}/{ref['condition']}"
        if not present:
            missing_pairs.append(pair_label)
            continue
        n_pairs_present += 1
        present_tfs.add(key)
        confirmed = in_regulon or bool(candidate and candidate["confirmed"])
        if confirmed:
            confirmed_tfs.add(key)

        support, support_details, weak = _effector_support(ref, effector_rows)
        if confirmed:
            status = STATUS_REFERENCE if support else STATUS_CANDIDATE
        else:
            status = STATUS_NOT_CHECKED

        if status == STATUS_CANDIDATE and not include_candidates:
            skipped_pairs.append(pair_label + " (candidate)")
            continue
        if status == STATUS_NOT_CHECKED and not include_not_checked:
            skipped_pairs.append(pair_label + " (not_checked)")
            continue

        transport_rows = local["transport"].get(
            ref["metabolite_key"], []) if ref["metabolite_key"] else []
        if transport_rows:
            n_transport_matched += 1

        evidence = _compose_evidence(
            ref, candidate, gene, in_regulon, support_details, weak,
            effector_rows, transport_rows, status)
        row = {
            "genome": genome,
            "tf": ref["tf"],
            "condition": ref["condition"],
            "metabolite": ref["metabolite"],
            "effect": ref["effect"],
            "sign": ref["sign"],
            "source": ref["source"],
            "evidence": evidence,
            "claim_level": CLAIM_LEVEL,
            "status": status,
        }
        signature = (key, ref["condition_key"], ref["metabolite_key"],
                     _key(ref["effect"]), ref["sign"])
        if signature in emitted:
            continue
        emitted.add(signature)
        rows.append(row)
        by_tf[ref["tf"]] = by_tf.get(ref["tf"], 0) + 1
        by_status[status] = by_status.get(status, 0) + 1
        by_condition[ref["condition"]] = by_condition.get(ref["condition"], 0) + 1
        by_metabolite[ref["metabolite"]] = by_metabolite.get(
            ref["metabolite"], 0) + 1

    if missing_pairs:
        warnings.append(
            f"{len(missing_pairs)} par(es) de referencia no se emiten porque el "
            "TF no aparece en tf_candidates/regulon ni en una arista de efector "
            "local: " + ", ".join(missing_pairs[:6])
            + ("…" if len(missing_pairs) > 6 else ""))
    if skipped_pairs:
        warnings.append(
            f"{len(skipped_pairs)} par(es) presente(s) se omiten por las "
            "opciones include_candidates/include_not_checked.")
    if not rows:
        warnings.append(
            "No se emitió ninguna fila; no se inventan TF ni condiciones.")
    warnings.append(
        "Una arista condición→TF no demuestra regulación, unión, transporte "
        "ni fenotipo; el módulo no cierra ningún lazo.")
    warnings.append(
        "Benchmark partial/no_gold: no hay gold universal condición→TF; no se "
        "reporta F1.")
    warnings = list(dict.fromkeys(warnings))

    summary: dict[str, Any] = {
        "module": MODULE_ID,
        "genome": genome,
        "claim_level": CLAIM_LEVEL,
        "sign_convention": (
            "signo del efecto de la condición/metabolito sobre la actividad "
            "del TF: + la aumenta, - la reduce"),
        "benchmark": {
            "status": "partial",
            "gold": False,
            "metric": "cobertura de pares de referencia y soporte local",
            "note": ("No hay gold universal condición→TF; no se reporta F1."),
        },
        "reference": {
            "path": str(ref_path),
            "present": True,
            "n_rows": len(reference_rows),
            "n_emitted": len(rows),
            "n_conditions": len({row["condition_key"]
                                 for row in reference_rows}),
            "n_metabolites": len({row["metabolite_key"]
                                  for row in reference_rows}),
        },
        "inputs": {
            "genes": {
                "path": str(local["paths"]["genes"]),
                "present": local["paths"]["genes"].exists(),
                "n_terms": counts["genes"],
            },
            "regulon": {
                "path": str(local["paths"]["regulon"]),
                "present": local["paths"]["regulon"].exists(),
                "n_tfs": len(local["regulon"]),
            },
            "tf_candidates": {
                "path": str(local["paths"]["tf_candidates"]),
                "present": local["paths"]["tf_candidates"].exists(),
                "n_rows": counts["tf_candidates"],
                "n_confirmed": counts["tf_confirmed"],
            },
            "effector_consensus": {
                "path": str(local["paths"]["effector_consensus"]),
                "present": local["paths"]["effector_consensus"].exists(),
                "n_rows": counts["effector_consensus"],
            },
            "transport_inference": {
                "path": str(local["paths"]["transport_inference"]),
                "present": local["paths"]["transport_inference"].exists(),
                "n_rows": counts["transport_inference"],
                "n_reference_metabolites_found": n_transport_matched,
            },
        },
        "n_reference_pairs": len(reference_rows),
        "n_pairs_present": n_pairs_present,
        "n_tfs_present": len(present_tfs),
        "n_tfs_confirmed": len(confirmed_tfs),
        "n_rows": len(rows),
        "n_reference": by_status.get(STATUS_REFERENCE, 0),
        "n_candidate": by_status.get(STATUS_CANDIDATE, 0),
        "n_not_checked": by_status.get(STATUS_NOT_CHECKED, 0),
        "by_status": dict(sorted(by_status.items())),
        "by_tf": dict(sorted(by_tf.items())),
        "by_condition": dict(sorted(by_condition.items())),
        "by_metabolite": dict(sorted(by_metabolite.items())),
        "n_conditions": len(by_condition),
        "n_metabolites": len(by_metabolite),
        "missing_pairs": missing_pairs,
        "skipped_pairs": skipped_pairs,
        "warnings": warnings,
    }
    return {"rows": rows, "summary": summary}


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    if not root.exists():
        return ModuleStatus(False, ("Falta data_root.",))
    ref = reference_path(root)
    reasons: list[str] = []
    found: list[str] = []
    if ref.exists():
        found.append(str(ref))
    else:
        reasons.append(
            f"Falta {REFERENCE_RELATIVE.as_posix()}: el módulo no puede "
            "emitir aristas sin la tabla de referencia.")
    for candidate in (root / "tf_candidates", root / "regulation"):
        if candidate.exists():
            found.append(str(candidate))
    return ModuleStatus(
        ref.exists(),
        reasons=tuple(reasons),
        detail={
            "hint": ("lee la tabla de referencia y, por genoma, "
                     "genes.tsv/tf_candidates/regulon.json; "
                     "effector_consensus y transport_inference son opcionales"),
            "found": found,
        },
    )


def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    genome = text(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False,
                            error="Selecciona un genoma.")
    config = dict(ctx.config or {})
    include_candidates = bool(config.get("include_candidates", True))
    include_not_checked = bool(config.get("include_not_checked", True))
    try:
        result = build(
            Path(ctx.out_root), genome, Path(ctx.data_root),
            include_candidates=include_candidates,
            include_not_checked=include_not_checked,
        )
    except (FileNotFoundError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))

    outdir = Path(ctx.out_root) / MODULE_ID / genome
    outdir.mkdir(parents=True, exist_ok=True)
    edges_path = outdir / "condition_edges.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(edges_path, result["rows"], OUTPUT_COLUMNS)
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [edges_path, summary_path]
    summary = result["summary"]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"edges": edges_path, "table": edges_path,
                 "summary": summary_path},
        metrics={
            "n_rows": summary["n_rows"],
            "n_reference": summary["n_reference"],
            "n_candidate": summary["n_candidate"],
            "n_not_checked": summary["n_not_checked"],
            "n_tfs_present": summary["n_tfs_present"],
            "n_missing_pairs": len(summary["missing_pairs"]),
        },
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba sintética, sin red y sin datos del proyecto."""
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        data = root / "data"
        out = root / "out"
        genome = "g"
        reference = [
            {"tf": "FNR", "condition": "anaerobiosis", "metabolite": "O2",
             "effect": "inhibits", "sign": "-", "source": "synthetic",
             "evidence": "FNR synthetic reference"},
            {"tf": "Fur", "condition": "iron-replete", "metabolite": "Fe2+",
             "effect": "co_repressor", "sign": "+", "source": "synthetic",
             "evidence": "Fur synthetic reference"},
            {"tf": "PerR", "condition": "H2O2 stress", "metabolite": "H2O2",
             "effect": "inactivates", "sign": "-", "source": "synthetic",
             "evidence": "PerR synthetic reference"},
            {"tf": "LasR", "condition": "C12-HSL quorum sensing",
             "metabolite": "C12-HSL", "effect": "activates", "sign": "+",
             "source": "synthetic", "evidence": "LasR synthetic reference"},
        ]
        _write_rows(data / REFERENCE_RELATIVE, REFERENCE_COLUMNS, reference)
        _write_rows(
            data / "regulation" / genome / "genes.tsv",
            ("genome", "gene_id", "locus_tag", "gene_name", "product"),
            [
                {"genome": genome, "gene_id": "p1", "locus_tag": "b1",
                 "gene_name": "fnr", "product": "FNR"},
                {"genome": genome, "gene_id": "p2", "locus_tag": "b2",
                 "gene_name": "fur", "product": "Fur"},
                {"genome": genome, "gene_id": "p3", "locus_tag": "b3",
                 "gene_name": "perR", "product": "PerR"},
            ])
        _write_rows(
            data / "tf_candidates" / genome / "tf_candidates.tsv",
            ("genome", "gene", "protein_id", "tf_candidate", "status",
             "confidence"),
            [
                {"genome": genome, "gene": "fnr", "protein_id": "p1",
                 "tf_candidate": "yes", "status": "candidate",
                 "confidence": "high"},
                {"genome": genome, "gene": "fur", "protein_id": "p2",
                 "tf_candidate": "yes", "status": "candidate",
                 "confidence": "high"},
                {"genome": genome, "gene": "perR", "protein_id": "p3",
                 "tf_candidate": "yes", "status": "candidate",
                 "confidence": "medium"},
            ])
        _write_rows(
            out / "effector_consensus" / genome / "tf_effector_edges.tsv",
            ("genome", "tf", "effector", "effector_type", "condition", "sign",
             "claim_level", "status", "source", "evidence"),
            [
                {"genome": genome, "tf": "FNR", "effector": "Oxygen",
                 "effector_type": "condition", "condition": "Oxygen",
                 "sign": "-", "claim_level": "curated_reference",
                 "status": "consensus", "source": "synthetic",
                 "evidence": "synthetic"},
                {"genome": genome, "tf": "Fur", "effector": "Fe",
                 "effector_type": "metabolite", "condition": "", "sign": "+",
                 "claim_level": "curated_reference", "status": "consensus",
                 "source": "synthetic", "evidence": "synthetic"},
            ])

        result = build(out, genome, data)
        rows = result["rows"]
        by_tf = {row["tf"]: row for row in rows}
        assert set(by_tf) == {"FNR", "Fur", "PerR"}, by_tf
        assert by_tf["FNR"]["status"] == STATUS_REFERENCE, by_tf["FNR"]
        assert by_tf["Fur"]["status"] == STATUS_REFERENCE, by_tf["Fur"]
        assert by_tf["PerR"]["status"] == STATUS_CANDIDATE, by_tf["PerR"]
        assert all(row["claim_level"] == CLAIM_LEVEL for row in rows)
        assert "LasR" not in by_tf
        assert "LasR/C12-HSL quorum sensing" in result["summary"]["missing_pairs"]
        assert result["summary"]["n_reference"] == 2
        assert result["summary"]["n_candidate"] == 1
        assert result["summary"]["benchmark"]["status"] == "partial"
    return ("condition_edges OK: referencia FNR/O2 y Fur/Fe apoyadas, "
            "PerR/H2O2 candidata, TF ausente no inventado")


# ---------------------------------------------------------------------------
# Utilidades internas para la autoprueba
# ---------------------------------------------------------------------------
def _write_rows(path: Path, columns: Iterable[str],
                rows: Iterable[Mapping[str, Any]]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


MODULE = Module(
    id=MODULE_ID,
    name="Aristas condición → TF",
    summary="Enlaza una tabla de referencia condición/metabolito→TF con los "
            "TF del genoma y con las aristas locales de efector; no inventa "
            "TF ni cierra lazos.",
    order=45,
    category="regulación",
    scope="catalog_species",
    modes=("species",),
    version=VERSION,
    options=(
        Option("include_candidates", "Incluir candidate", "bool", True,
               help="Emite pares de referencia con TF confirmado pero sin "
                    "evidencia local curada que los apoye."),
        Option("include_not_checked", "Incluir not_checked", "bool", True,
               help="Emite pares cuyo TF solo consta como gen o arista de "
                    "efector, sin confirmación local como TF."),
    ),
    docs="modules/condition_edges/README.md",
    input_kind="genome",
    run_label="Construir aristas condición→TF",
    consumes=("genes", "regulon", "tf_candidates", "effector_consensus",
             "transport_inference",),
    produces=("condition_edges",),
    deliverable="condition_edges",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee tablas)",
)

__all__ = [
    "CLAIM_LEVEL", "CONDITION_ALIASES", "METABOLITE_ALIASES", "MODULE",
    "MODULE_ID", "OUTPUT_COLUMNS", "REFERENCE_COLUMNS", "REFERENCE_RELATIVE",
    "STATUSES", "STATUS_CANDIDATE", "STATUS_NOT_CHECKED", "STATUS_REFERENCE",
    "VERSION", "build", "load_reference", "read_tsv", "reference_path",
    "run_fn", "selftest_fn", "status_fn", "write_tsv",
]
