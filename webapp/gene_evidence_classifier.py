"""Clasificador de proteínas que consume ``gene_evidence.tsv`` en streaming.

Este módulo **solo consume** la evidencia ya producida por la capa de labels
(GO directo, GO BP, ortología, etc.). No reanota GO, EC, ortología ni
dominios, y no usa el gold de sigma como feature.

Diseño
------
- ``iter_evidence`` recorre el TSV fila a fila; nunca materializa el archivo.
- ``aggregate_by_protein`` agrupa por ``(genome, gene_id, protein_id)`` con
  una base SQLite temporal en disco. Así el archivo completo (5M+ filas) no
  se carga en RAM y el agrupamiento funciona aunque las filas de una misma
  proteína no sean contiguas (p. ej. base + homología + ``no_data``).
- ``classify_protein`` arma un resumen de términos/evidencia y delega la
  decisión de clase en :func:`protein_class_router.route_record`.

Contrato de salida
------------------
Cada proteína produce una fila con::

    genome, gene_id, protein_id, protein_class, class_confidence,
    class_reason, route, process_association, pathway_association,
    source, evidence, with_from, coverage, notes

``class_confidence`` es una etiqueta cualitativa (``high``/``medium``/``low``/
``unknown``) heredada del router. **No es una probabilidad** y no se convierte
en una.

Cobertura
---------
``coverage`` describe la evidencia disponible, no la calidad de la
clasificación:

- ``full``: hay al menos un término de proceso (``P``) y al menos un término
  de función (``F``) o de componente (``C``).
- ``partial``: hay términos, pero falta proceso o falta función/componente.
- ``no_data``: no hay ningún término consumible.

Asociaciones
------------
``process_association`` usa solo términos con ``aspect == "P"``.
``pathway_association`` usa términos con nombre/ID/origen de pathway (GO BP
con "pathway" en el nombre o IDs tipo KEGG/Reactome). Si no hay términos del
tipo correspondiente, el campo vale ``no_data``; no se inventa una ruta.

Limitaciones
------------
- La evidencia no trae conteo de segmentos transmembrana. Para no perder
  transportadores anotados por GO, el router recibe una señal ``tm`` derivada
  de términos ``F``/``C`` de membrana o transporte (nunca de un proceso ``P``
  genérico). Es un proxy de anotación, no una predicción estructural; queda
  declarado en ``notes`` como ``tm_proxy=go_membrane_transport``.
- Los términos de regulación ("regulation of ...") y los antagonistas de
  sigma no se usan para asignar clase; siguen disponibles para asociaciones.
- Las asociaciones y la evidencia conservan los IDs/nombres de origen para
  trazabilidad; no se amplían con ancestros GO ni con ortología nueva.
"""
from __future__ import annotations

import csv
import re
import sqlite3
import tempfile
from collections.abc import Iterable, Iterator, Mapping
from pathlib import Path
from typing import Any

try:  # import como módulo suelto (tests/conftest añade webapp/ a sys.path)
    from protein_class_router import route_record
except ImportError:  # import como paquete (webapp.gene_evidence_classifier)
    from webapp.protein_class_router import route_record

#: Columnas de entrada de ``gene_evidence.tsv``.
EVIDENCE_FIELDS: tuple[str, ...] = (
    "genome", "gene_id", "protein_id", "source", "evidence", "aspect",
    "term_id", "term_name", "confidence", "with_from", "coverage", "notes",
)

#: Columnas de salida por proteína (orden estable del TSV).
OUTPUT_FIELDS: tuple[str, ...] = (
    "genome", "gene_id", "protein_id", "protein_class",
    "class_confidence", "class_reason", "route",
    "process_association", "pathway_association",
    "source", "evidence", "with_from", "coverage", "notes",
)

NO_DATA = "no_data"
SOURCE = "gene_evidence"

_ALLOWED_CLASSES = frozenset({
    "enzyme_like", "sigma_regulator", "other_regulator", "transporter",
    "ribosomal", "structural_accessory", "unknown",
})
_ALLOWED_CONFIDENCE = frozenset({"high", "medium", "low", "unknown"})
_ALLOWED_COVERAGE = frozenset({"full", "partial", NO_DATA})

#: Términos que describen la regulación de un proceso, no la clase de la
#: proteína evaluada. Se excluyen del texto que ve el router.
_REGULATION_RE = re.compile(
    r"\b(?:positive regulation of|negative regulation of|regulation of|"
    r"modulation of)\b",
    re.I,
)
#: Un antagonista de sigma no es un factor sigma.
_SIGMA_ANTAGONIST_RE = re.compile(r"\bantagonist\b", re.I)
#: "sigma factor binding" indica que la proteína une sigma, no que sea sigma.
_SIGMA_BINDING_RE = re.compile(
    r"\bsigma\b[^;|]{0,40}\bbinding\b|\bbinding\b[^;|]{0,40}\bsigma\b",
    re.I,
)

_EC_RE = re.compile(r"\b[1-7]\.\d{1,3}\.\d{1,3}\.\d{1,3}\b")

_MEMBRANE_RE = re.compile(
    r"\btransmembrane\b|\bmembrane\b|\b7tm\b", re.I,
)
_TRANSPORT_ACTIVITY_RE = re.compile(
    r"\b(?:transporter|permease|symporter|antiporter|channel|porin|"
    r"efflux pump|transport protein|transport system|transport complex)\b",
    re.I,
)
_TRANSPORT_REGULATION_RE = re.compile(
    r"\b(?:positive regulation of|negative regulation of|regulation of|"
    r"modulation of)\b",
    re.I,
)
_HTH_RE = re.compile(r"\bhth\b|helix[- ]turn[- ]helix", re.I)

_PATHWAY_NAME_RE = re.compile(r"\bpathway\b", re.I)
_PATHWAY_ID_RE = re.compile(
    r"^(?:map\d+|ko\d+|pathway[:|]|PW[:|]|R-[A-Z]{3}-\d|REACTOME[:|]|WP\d+)",
    re.I,
)

_BATCH_SIZE = 50_000
_GROUPING_SQL = (
    "SELECT genome, gene_id, protein_id, source, evidence, aspect, term_id, "
    "term_name, confidence, with_from, coverage, notes "
    "FROM ev ORDER BY genome, gene_id, protein_id, seq"
)


def _value(row: Mapping[str, Any], field: str) -> str:
    raw = row.get(field)
    if raw is None:
        return ""
    return str(raw).strip()


def _unique(items: Iterable[str]) -> list[str]:
    out: list[str] = []
    seen: set[str] = set()
    for item in items:
        item = str(item).strip()
        if item and item not in seen:
            seen.add(item)
            out.append(item)
    return out


def _sanitize(value: Any) -> str:
    """Evita tabs/saltos de línea en un campo TSV."""
    text = "" if value is None else str(value)
    return (
        text.replace("\t", " ")
        .replace("\r", " ")
        .replace("\n", " ")
        .strip()
    )


def iter_evidence(
    path: str | Path,
    *,
    genomes: Iterable[str] | None = None,
) -> Iterator[dict[str, str]]:
    """Itera ``gene_evidence.tsv`` fila a fila, sin cargar el archivo.

    Devuelve diccionarios con las 12 columnas del contrato, con espacios
    recortados. Valida que el encabezado tenga todas las columnas esperadas.

    ``genomes`` es un filtro opcional: las filas de otros genomas se descartan
    antes de construir el diccionario. No cambia el contrato de las filas
    entregadas.
    """
    source = Path(path)
    wanted: set[str] | None = None
    if genomes is not None:
        wanted = {str(g).strip() for g in genomes if str(g).strip()}
        if not wanted:
            wanted = None

    with source.open("r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            raise ValueError(f"{source}: archivo vacío sin encabezado") from None
        header = [field.strip() for field in header]
        missing = [field for field in EVIDENCE_FIELDS if field not in header]
        if missing:
            raise ValueError(
                f"{source}: faltan columnas de gene_evidence: {', '.join(missing)}"
            )
        positions = {field: header.index(field) for field in EVIDENCE_FIELDS}
        width = len(header)
        genome_position = positions["genome"]
        for raw in reader:
            if not raw:
                continue
            if wanted is not None:
                if len(raw) <= genome_position:
                    raw = raw + [""] * (width - len(raw))
                if raw[genome_position].strip() not in wanted:
                    continue
            if len(raw) < width:
                raw = raw + [""] * (width - len(raw))
            if not any(value.strip() for value in raw):
                continue
            yield {
                field: raw[positions[field]].strip()
                for field in EVIDENCE_FIELDS
            }


def aggregate_by_protein(
    path: str | Path,
    *,
    genomes: Iterable[str] | None = None,
    tmp_dir: str | Path | None = None,
) -> Iterator[tuple[tuple[str, str, str], list[dict[str, str]]]]:
    """Agrupa la evidencia por ``(genome, gene_id, protein_id)``.

    Es un generador de ``((genome, gene_id, protein_id), filas)``. Para no
    cargar 5M+ filas en RAM usa una base SQLite temporal con clave primaria
    ``(genome, gene_id, protein_id, seq)``; las filas se leen ordenadas y se
    entrega un grupo por proteína, aunque en el TSV original estén separadas.

    ``genomes`` permite filtrar durante la lectura (útil para corridas
    pequeñas). ``tmp_dir`` permite elegir el disco temporal; si se omite se
    usa el directorio temporal del sistema.
    """
    with tempfile.TemporaryDirectory(
        prefix="gene_evidence_agg_",
        dir=str(tmp_dir) if tmp_dir is not None else None,
    ) as tmp:
        db_path = Path(tmp) / "evidence.sqlite3"
        conn = sqlite3.connect(str(db_path))
        try:
            conn.execute("PRAGMA journal_mode=OFF")
            conn.execute("PRAGMA synchronous=OFF")
            conn.execute("PRAGMA temp_store=FILE")
            conn.execute("PRAGMA cache_size=-65536")  # 64 MiB, no todo el TSV
            conn.execute(
                "CREATE TABLE ev ("
                "genome TEXT NOT NULL, gene_id TEXT NOT NULL, "
                "protein_id TEXT NOT NULL, seq INTEGER NOT NULL, "
                "source TEXT, evidence TEXT, aspect TEXT, term_id TEXT, "
                "term_name TEXT, confidence TEXT, with_from TEXT, "
                "coverage TEXT, notes TEXT, "
                "PRIMARY KEY (genome, gene_id, protein_id, seq)"
                ") WITHOUT ROWID"
            )
            insert_sql = (
                "INSERT INTO ev VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)"
            )
            batch: list[tuple[Any, ...]] = []
            seq = 0
            for row in iter_evidence(path, genomes=genomes):
                batch.append((
                    row["genome"], row["gene_id"], row["protein_id"], seq,
                    row["source"], row["evidence"], row["aspect"],
                    row["term_id"], row["term_name"], row["confidence"],
                    row["with_from"], row["coverage"], row["notes"],
                ))
                seq += 1
                if len(batch) >= _BATCH_SIZE:
                    conn.executemany(insert_sql, batch)
                    batch.clear()
            if batch:
                conn.executemany(insert_sql, batch)
            conn.commit()

            cursor = conn.execute(_GROUPING_SQL)
            current: tuple[str, str, str] | None = None
            rows: list[dict[str, str]] = []
            for raw in cursor:
                key = (raw[0], raw[1], raw[2])
                if key != current:
                    if current is not None:
                        yield current, rows
                    current = key
                    rows = []
                rows.append({
                    field: "" if raw[index] is None else str(raw[index])
                    for index, field in enumerate(EVIDENCE_FIELDS)
                })
            if current is not None:
                yield current, rows
        finally:
            conn.close()


def _dedupe_rows(rows: Iterable[Mapping[str, Any]]) -> list[dict[str, str]]:
    """Copia las filas normalizadas y elimina duplicados exactos."""
    out: list[dict[str, str]] = []
    seen: set[tuple[str, ...]] = set()
    for row in rows:
        normalized = tuple(_value(row, field) for field in EVIDENCE_FIELDS)
        if normalized in seen:
            continue
        seen.add(normalized)
        out.append(dict(zip(EVIDENCE_FIELDS, normalized)))
    return out


def _is_no_data_row(row: Mapping[str, str]) -> bool:
    return (
        row["source"] == NO_DATA
        or row["evidence"] == NO_DATA
        or (not row["term_id"] and not row["term_name"])
    )


def _term_label(row: Mapping[str, str]) -> str:
    term_id = row["term_id"]
    term_name = row["term_name"]
    if term_id and term_name:
        return f"{term_id}|{term_name}"
    return term_id or term_name


def _class_text(terms: Iterable[Mapping[str, str]]) -> str:
    """Texto que ve el router: nombres de términos con señal de clase."""
    names: list[str] = []
    for term in terms:
        name = term["term_name"] or term["term_id"]
        if not name:
            continue
        if _REGULATION_RE.search(name):
            continue
        if _SIGMA_ANTAGONIST_RE.search(name):
            continue
        if _SIGMA_BINDING_RE.search(name):
            continue
        if name not in names:
            names.append(name)
    return " ".join(names)


def _ec_numbers(rows: Iterable[Mapping[str, str]]) -> list[str]:
    numbers: list[str] = []
    for row in rows:
        for field in ("term_id", "term_name", "notes"):
            for match in _EC_RE.finditer(row[field]):
                ec = match.group(0)
                if ec not in numbers:
                    numbers.append(ec)
    return numbers


def _tm_proxy(terms: Iterable[Mapping[str, str]]) -> bool:
    """Señal de membrana/transporte derivada de GO, no un conteo de TM.

    Solo usa términos ``F``/``C`` (función/componente) y, en ``P``, términos
    que nombran explícitamente un transportador. Un proceso ``P`` genérico
    como "transmembrane transport" no se usa para no convertir un enzima de
    membrana en transportador por prioridad del router.
    """
    for term in terms:
        name = term["term_name"] or term["term_id"]
        if not name or _TRANSPORT_REGULATION_RE.search(name):
            continue
        aspect = term["aspect"].upper()
        if aspect in {"F", "C"}:
            if _TRANSPORT_ACTIVITY_RE.search(name) or _MEMBRANE_RE.search(name):
                return True
        elif aspect == "P" and _TRANSPORT_ACTIVITY_RE.search(name):
            return True
    return False


def _hth_proxy(terms: Iterable[Mapping[str, str]]) -> bool:
    return any(_HTH_RE.search(term["term_name"] or term["term_id"]) for term in terms)


def _is_pathway(row: Mapping[str, str]) -> bool:
    if _PATHWAY_NAME_RE.search(row["term_name"]):
        return True
    if _PATHWAY_ID_RE.match(row["term_id"]):
        return True
    haystack = f"{row['source']} {row['notes']}".lower()
    return "pathway" in haystack


def _format_association(terms: Iterable[Mapping[str, str]]) -> str:
    labels = sorted({
        label for label in (_term_label(term) for term in terms) if label
    })
    return ";".join(labels) if labels else NO_DATA


def _coverage(terms: list[Mapping[str, str]]) -> str:
    if not terms:
        return NO_DATA
    aspects = {term["aspect"].upper() for term in terms if term["aspect"]}
    has_process = "P" in aspects
    has_function_or_component = bool(aspects & {"F", "C"})
    if has_process and has_function_or_component:
        return "full"
    return "partial"


def _evidence_codes(rows: Iterable[Mapping[str, str]]) -> str:
    codes = _unique(
        row["evidence"] for row in rows
        if row["evidence"] and row["evidence"] != NO_DATA
    )
    return ";".join(codes) if codes else NO_DATA


def _with_from(rows: Iterable[Mapping[str, str]]) -> str:
    values: list[str] = []
    seen: set[str] = set()
    for row in rows:
        if _is_no_data_row(row):
            continue
        candidates = [row["source"]]
        candidates.extend(
            token.strip()
            for token in re.split(r"[|;]", row["with_from"])
            if token.strip()
        )
        for candidate in candidates:
            if candidate and candidate not in seen:
                seen.add(candidate)
                values.append(candidate)
    return ";".join(values) if values else NO_DATA


def _notes(
    terms: list[Mapping[str, str]],
    coverage: str,
    process_terms: list[Mapping[str, str]],
    pathway_terms: list[Mapping[str, str]],
    tm_proxy: bool,
    hth_proxy: bool,
) -> str:
    counts: dict[str, int] = {}
    for term in terms:
        aspect = term["aspect"].upper() or "?"
        counts[aspect] = counts.get(aspect, 0) + 1
    aspect_text = (
        "aspectos=" + ",".join(
            f"{aspect}:{counts[aspect]}" for aspect in sorted(counts)
        )
        if counts
        else "aspectos=no_data"
    )
    parts = [
        f"terminos={len(terms)}",
        aspect_text,
        f"procesos={len(process_terms)}",
        f"pathways={len(pathway_terms)}",
        f"cobertura={coverage}",
    ]
    if tm_proxy:
        parts.append("tm_proxy=go_membrane_transport")
    if hth_proxy:
        parts.append("hth_proxy=go_hth")
    parts.append("confianza=cualitativa; probabilidad=no_reportada")
    return "; ".join(parts)


def _empty_record(genome: str, gene_id: str, protein_id: str) -> dict[str, str]:
    routed = route_record({})
    return {
        "genome": genome,
        "gene_id": gene_id,
        "protein_id": protein_id,
        "protein_class": routed["protein_class"],
        "class_confidence": routed["class_confidence"],
        "class_reason": routed["class_reason"],
        "route": routed["route"],
        "process_association": NO_DATA,
        "pathway_association": NO_DATA,
        "source": SOURCE,
        "evidence": NO_DATA,
        "with_from": NO_DATA,
        "coverage": NO_DATA,
        "notes": (
            "no_data; sin evidencia en gene_evidence; clase no inferida; "
            "probabilidad=no_reportada"
        ),
    }


def classify_protein(
    evidence_rows: Iterable[Mapping[str, Any]],
    key: tuple[str, str, str] | None = None,
) -> dict[str, str]:
    """Clasifica una proteína a partir de sus filas de ``gene_evidence``.

    ``evidence_rows`` son las filas de una sola proteína (las entrega
    :func:`aggregate_by_protein`). ``key`` permite conservar los identificadores
    cuando la lista está vacía. La función no muta las filas de entrada.

    Devuelve un diccionario con exactamente :data:`OUTPUT_FIELDS`.
    """
    rows = _dedupe_rows(evidence_rows)
    if key is not None:
        genome, gene_id, protein_id = (str(part).strip() for part in key)
    elif rows:
        genome = rows[0]["genome"]
        gene_id = rows[0]["gene_id"]
        protein_id = rows[0]["protein_id"]
    else:
        genome = gene_id = protein_id = ""

    terms = [row for row in rows if not _is_no_data_row(row)]
    if not terms:
        empty = _empty_record(genome, gene_id, protein_id)
        return {field: _sanitize(empty[field]) for field in OUTPUT_FIELDS}

    summary: dict[str, Any] = {"description": _class_text(terms)}
    ec_numbers = _ec_numbers(terms)
    if ec_numbers:
        summary["ec"] = " ".join(ec_numbers)
    tm_proxy = _tm_proxy(terms)
    if tm_proxy:
        summary["tm"] = True
    hth_proxy = _hth_proxy(terms)
    if hth_proxy:
        summary["hth"] = True

    routed = route_record(summary)

    process_terms = [term for term in terms if term["aspect"].upper() == "P"]
    pathway_terms = [term for term in terms if _is_pathway(term)]
    coverage = _coverage(terms)

    record = {
        "genome": genome,
        "gene_id": gene_id,
        "protein_id": protein_id,
        "protein_class": str(routed["protein_class"]),
        "class_confidence": str(routed["class_confidence"]),
        "class_reason": str(routed["class_reason"]),
        "route": str(routed["route"]),
        "process_association": _format_association(process_terms),
        "pathway_association": _format_association(pathway_terms),
        "source": SOURCE,
        "evidence": _evidence_codes(terms),
        "with_from": _with_from(terms),
        "coverage": coverage,
        "notes": _notes(
            terms, coverage, process_terms, pathway_terms,
            tm_proxy, hth_proxy,
        ),
    }
    # Blindaje del contrato: nunca una probabilidad en ``class_confidence``.
    if record["protein_class"] not in _ALLOWED_CLASSES:
        raise ValueError(
            f"clase fuera de contrato: {record['protein_class']!r}"
        )
    if record["class_confidence"] not in _ALLOWED_CONFIDENCE:
        raise ValueError(
            "class_confidence fuera de contrato: "
            f"{record['class_confidence']!r}"
        )
    if record["coverage"] not in _ALLOWED_COVERAGE:
        raise ValueError(f"coverage fuera de contrato: {record['coverage']!r}")
    return {field: _sanitize(record[field]) for field in OUTPUT_FIELDS}


__all__ = [
    "EVIDENCE_FIELDS",
    "OUTPUT_FIELDS",
    "NO_DATA",
    "aggregate_by_protein",
    "classify_protein",
    "iter_evidence",
]
