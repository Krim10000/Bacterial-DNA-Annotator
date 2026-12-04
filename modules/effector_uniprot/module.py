"""Evidencia funcional UniProt/GO de TF→efector o condición.

El módulo publica **priors funcionales** a partir de anotaciones textuales de
UniProt (``data/allostery/work/uniprot_effectors.tsv``): si el texto de la
anotación menciona literalmente el efector o la condición, el TF local se
conecta con ese efector/condición como ``functional_prior``. No es curación
local, no es una unión demostrada y no usa CASES.

Reglas duras
------------
- Solo se publica una fila si el ``snippet`` de UniProt menciona el efector o
  la condición como palabra completa. ``Arg`` no se expande a ``arginine`` ni
  ``GABA`` a ``gamma-aminobutyric acid``.
- GO se usa **solo como condición/proceso** (aspecto BP). Un término GO nunca
  se copia a ``effector`` ni se interpreta como ligando físico.
- ``claim_level = functional_prior`` y ``status = candidate`` en todas las
  filas. Una tabla vacía no es prueba de ausencia.
- El mapeo del TF local puede ser por nombre/alias (fuerte) o por descripción
  Swiss-Prot (débil). El nivel débil se marca en ``evidence``.

Estados
-------
El contrato canónico de la cadena de efectores exige un ``status``. Aquí solo
se emiten filas con ``status = candidate``; los descartes (sin mención, sin
mapeo, confianza insuficiente) se cuentan en ``summary.json``, no se convierten
en negativos.
"""
from __future__ import annotations

import csv
import html
import json
import re
import tempfile
from collections import Counter, OrderedDict, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "effector_uniprot"

#: Anotaciones funcionales UniProt del proyecto (una fila por TF/efector).
UNIPROT_PATH = Path("allostery/work/uniprot_effectors.tsv")
#: Candidatos TF locales, usados para mapear el TF de la anotación.
TF_CANDIDATES_DIR = Path("tf_candidates")
#: Descripción funcional local (DIAMOND/Swiss-Prot), opcional.
ANNOTATIONS_DIR = Path("annotations_ab_initio")
#: Etiquetas GO locales (``labels/go_*``), opcionales.
GO_LABELS_DIR = Path("labels")

CLAIM_LEVEL = "functional_prior"
STATUS = "candidate"
STATUSES = (STATUS,)

#: Contrato canónico común de la cadena de efectores (22 columnas).
CANONICAL_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "reference_tf", "organism", "source_taxon",
    "effector", "effector_type", "ion", "condition", "sign", "mechanism",
    "source", "pmid", "identity", "coverage", "evalue", "evidence",
    "claim_level", "status", "n_sources", "sources", "conflict",
)
COLUMNS = CANONICAL_COLUMNS

RULES: tuple[str, ...] = (
    "claim_level=functional_prior: es una anotación funcional, no una unión "
    "ni un fenotipo medido en el genoma consultado.",
    "Solo se publica si el snippet de UniProt menciona el efector o la "
    "condición como palabra completa; no se expanden abreviaturas.",
    "GO se usa solo como condición/proceso (aspecto BP); nunca como ligando "
    "físico ni como valor de effector.",
    "El mapeo por descripción Swiss-Prot es débil y se marca "
    "match=description en evidence.",
    "status=candidate en todas las filas; la ausencia de fila no es prueba "
    "de ausencia de efector.",
    "No se usa CASES, no se ejecutan alineamientos, docking, minería de "
    "texto externa ni consultas de red.",
)

#: Orden de confianza declarada por la fuente; ``all`` no filtra.
CONFIDENCE_ORDER = {"baja": 1, "media": 2, "alta": 3}
CONFIDENCE_CHOICES = ("all", "baja", "media", "alta")

_YES = frozenset({"yes", "true", "1", "candidate", "y"})
_TAG_RE = re.compile(r"<[^>]+>")
_SPACE_RE = re.compile(r"\s+")
_PMID_RE = re.compile(r"^(?:PMID:)?(\d{6,9})$", re.IGNORECASE)
_PMID_IN_TEXT_RE = re.compile(r"\bPMID:?\s*(\d{6,9})\b", re.IGNORECASE)
_ION_RE = re.compile(
    r"^(?P<el>NH4|SO4|NO3|PO4|Na|K|Ca|Mg|Zn|Fe|Mn|Ni|Cu|Co|Cd|Hg|Pb|Ag|Cl|F|I|Br)"
    r"(?P<charge>[0-9]{0,2}[+-])$",
    re.IGNORECASE,
)
_ION_ELEMENTS = {
    "nh4": "NH4", "so4": "SO4", "no3": "NO3", "po4": "PO4",
    "na": "Na", "k": "K", "ca": "Ca", "mg": "Mg", "zn": "Zn",
    "fe": "Fe", "mn": "Mn", "ni": "Ni", "cu": "Cu", "co": "Co",
    "cd": "Cd", "hg": "Hg", "pb": "Pb", "ag": "Ag", "cl": "Cl",
    "f": "F", "i": "I", "br": "Br",
}
_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_FAMILY_SUFFIX_RE = re.compile(
    r"^[\s\-]*(?:type|family|like|superfamily)\b", re.IGNORECASE)
_HOMOLOGY_WORDS = ("homolog", "ortholog", "paralog", "similar to",
                   "related to")
_GN_RE = re.compile(r"\bGN=([^\s;]+)", re.IGNORECASE)
_GO_ASPECTS = {
    "p": "P", "bp": "P", "process": "P", "biological_process": "P",
    "biological process": "P", "proceso": "P",
    "f": "F", "mf": "F", "function": "F", "molecular_function": "F",
    "molecular function": "F",
    "c": "C", "cc": "C", "component": "C", "cellular_component": "C",
    "cellular component": "C",
}

#: Columnas de alineamiento que se aceptan si ya existen en tf_candidates.
IDENTITY_COLUMNS = (
    "orthology_identity", "diamond_pident", "identity", "pident",
    "percent_identity",
)
COVERAGE_COLUMNS = (
    "orthology_coverage", "diamond_coverage", "coverage", "qcov", "qcovhsp",
    "alignment_coverage",
)
EVALUE_COLUMNS = (
    "orthology_evalue", "diamond_evalue", "evalue", "bits_evalue",
)


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    return str(value or "").strip()


def clean_markup(value: Any) -> str:
    """Quita etiquetas HTML, entidades y espacios repetidos."""
    text = _text(value)
    if not text:
        return ""
    text = _TAG_RE.sub("", text)
    text = html.unescape(text)
    text = text.replace("\u00a0", " ")
    return _SPACE_RE.sub(" ", text).strip()


def normalize_name(value: Any) -> str:
    """Clave de nombre: solo alfanuméricos y minúsculas."""
    return re.sub(r"[^0-9A-Za-z]+", "", clean_markup(value)).casefold()


def normalize_key(value: Any) -> str:
    """Clave de texto libre (efector, condición, organismo)."""
    return _SPACE_RE.sub(" ", clean_markup(value)).casefold()


def mentions(text: Any, term: Any) -> bool:
    """``True`` si ``term`` aparece como palabra completa en ``text``.

    No hay sinónimos, traducción ni expansión de abreviaturas. La comparación
    ignora mayúsculas, tildes de formato y espacios repetidos. Un prefijo
    estereoquímico separado por guion (``L-arginine``) deja ver la palabra
    ``arginine``; el módulo no interpreta ese prefijo ni lo recorta del
    término de la tabla.
    """
    haystack = normalize_key(text)
    needle = normalize_key(term)
    if not haystack or not needle:
        return False
    pattern = rf"(?<![0-9a-z]){re.escape(needle)}(?![0-9a-z])"
    return re.search(pattern, haystack) is not None


def tf_pattern(value: Any) -> re.Pattern[str]:
    """Patrón de nombre de TF como token, sin recortar sufijos."""
    symbol = re.escape(clean_markup(value))
    return re.compile(
        rf"(?<![0-9A-Za-z]){symbol}(?![0-9A-Za-z])", re.IGNORECASE)


def ion_from_text(value: Any) -> str:
    """Ion solo si el texto completo es una especie iónica."""
    text = clean_markup(value).replace(" ", "")
    match = _ION_RE.fullmatch(text)
    if not match:
        return ""
    element = _ION_ELEMENTS.get(match.group("el").casefold())
    return f"{element}{match.group('charge')}" if element else ""


def sign_from_text(value: Any) -> str:
    """``+``/``-`` solo si el texto declara activación o represión.

    ``regulates`` no basta: es una dirección desconocida. Si el texto declara
    ambas direcciones, se devuelve vacío para no elegir en silencio.
    """
    text = clean_markup(value).casefold()
    if not text:
        return ""
    activated = re.search(r"\bactivat", text) is not None
    repressed = re.search(r"\brepress", text) is not None
    if activated and not repressed:
        return "+"
    if repressed and not activated:
        return "-"
    return ""


def pmid_tokens(value: Any) -> tuple[str, ...]:
    """PMIDs con forma verificable; no índices cortos."""
    out: list[str] = []
    for token in re.split(r"[;,|/\s]+", clean_markup(value)):
        match = _PMID_RE.fullmatch(token)
        if match:
            out.append(match.group(1))
    for match in _PMID_IN_TEXT_RE.finditer(clean_markup(value)):
        out.append(match.group(1))
    return tuple(dict.fromkeys(out))


def safe_genome(value: Any) -> str:
    """Valida un id de genoma para que no escape de ``data_root``."""
    genome = _text(value)
    if not genome or not _GENOME_RE.match(genome) or ".." in genome:
        raise ValueError(f"Genoma inválido: {value!r}")
    return genome


def _read_dicts(path: Path) -> tuple[list[dict[str, str]], list[str]]:
    """Lee un TSV con cabecera y devuelve claves en minúsculas."""
    if not path.exists():
        raise FileNotFoundError(f"No existe la tabla: {path}")
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        raw_fields = list(reader.fieldnames or [])
        fieldnames = [field.casefold().strip() for field in raw_fields]
        rows: list[dict[str, str]] = []
        for raw in reader:
            rows.append({
                (key or "").casefold().strip(): _text(raw.get(key))
                for key in raw
                if key is not None
            })
    return rows, fieldnames


def _first(row: Mapping[str, Any], *names: str) -> str:
    for name in names:
        value = clean_markup(row.get(name))
        if value:
            return value
    return ""


def _has_any(fieldnames: Sequence[str], names: Sequence[str]) -> bool:
    keys = {field.casefold() for field in fieldnames}
    return any(name in keys for name in names)


def _snippet_text(value: Any, limit: int = 280) -> str:
    """Snippet apto para ``evidence``: sin ``;`` y acotado."""
    text = clean_markup(value).replace(";", ",").replace("|", "/")
    if len(text) <= limit:
        return text
    return text[: limit - 1].rstrip() + "…"


def _split_sources(value: Any) -> list[str]:
    return [part.strip() for part in re.split(r"[;]", _text(value))
            if part.strip()]


def _counter_dict(counter: Counter) -> dict[str, int]:
    return {str(key): int(value) for key, value in sorted(counter.items())}


# ---------------------------------------------------------------------------
# Referencia UniProt
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class UniprotEvidence:
    """Una anotación funcional UniProt sobre un TF."""

    taxid: str
    organism: str
    tf: str
    tf_norm: str
    effector: str
    condition: str
    confidence: str
    accession: str
    snippet: str
    source: str
    sign: str
    pmid: str


@dataclass
class UniprotReference:
    """Filas válidas de ``uniprot_effectors.tsv`` y conteos de lectura."""

    rows: tuple[UniprotEvidence, ...]
    stats: dict[str, int]
    path: Path


def load_uniprot(path: Path) -> UniprotReference:
    """Carga la tabla de anotaciones UniProt sin interpretar abreviaturas."""
    rows, fieldnames = _read_dicts(path)
    if not _has_any(fieldnames, ("tf", "tf_name", "factor", "name")):
        raise ValueError(
            f"{path.as_posix()}: falta la columna del TF (tf/tf_name).")
    if not _has_any(fieldnames, ("snippet", "evidence", "text", "annotation")):
        raise ValueError(
            f"{path.as_posix()}: falta el snippet (snippet/evidence/text).")
    if not _has_any(fieldnames, ("efector", "effector", "ligand")):
        raise ValueError(
            f"{path.as_posix()}: falta el efector (efector/effector).")

    evidence: list[UniprotEvidence] = []
    skipped_missing = 0
    for raw in rows:
        tf = _first(raw, "tf", "tf_name", "factor", "name")
        effector = _first(raw, "efector", "effector", "ligand", "metabolite")
        condition = _first(raw, "condicion", "condition", "condición")
        snippet = _first(raw, "snippet", "evidence", "text", "annotation")
        if not tf or not snippet or (not effector and not condition):
            skipped_missing += 1
            continue
        organism = _first(raw, "organismo", "organism", "species")
        taxid = _first(raw, "taxid", "taxon_id", "taxon")
        evidence.append(UniprotEvidence(
            taxid=taxid,
            organism=organism,
            tf=tf,
            tf_norm=normalize_name(tf),
            effector=effector,
            condition=condition,
            confidence=_first(raw, "confianza", "confidence").casefold(),
            accession=_first(raw, "accesion", "accession", "uniprot",
                             "uniprot_id"),
            snippet=snippet,
            source=_first(raw, "fuente", "source") or "uniprot_text",
            sign=sign_from_text(snippet),
            pmid=";".join(pmid_tokens(snippet)),
        ))

    stats = {
        "n_rows": len(rows),
        "n_valid": len(evidence),
        "n_skipped_missing": skipped_missing,
        "n_tfs": len({row.tf_norm for row in evidence}),
        "n_organisms": len({row.organism for row in evidence if row.organism}),
    }
    return UniprotReference(rows=tuple(evidence), stats=stats, path=path)


# ---------------------------------------------------------------------------
# Anotación funcional local
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Description:
    """Descripción de un gen local y su procedencia."""

    text: str
    source: str
    qid: str


def _parse_functional_row(parts: Sequence[str]) -> dict[str, str]:
    """Interpreta una fila DIAMOND sin cabecera (13 columnas)."""
    cells = [_text(cell) for cell in parts]
    while len(cells) < 13:
        cells.append("")
    return {
        "qseqid": cells[0],
        "sseqid": cells[1],
        "pident": cells[2],
        "evalue": cells[10],
        "bitscore": cells[11],
        "stitle": "\t".join(cells[12:]),
    }


def load_functional_descriptions(
        path: Path) -> tuple[dict[str, Description], dict[str, Any]]:
    """Carga ``functional.tsv`` con o sin cabecera.

    Se conserva la mejor fila por ``qseqid`` según bitscore. El texto no se
    recorta: ``GN=argR`` y la descripción Swiss-Prot son evidencia de mapeo.
    """
    stats: dict[str, Any] = {
        "available": Path(path).exists(), "rows": 0, "queries": 0,
        "has_header": None,
    }
    if not Path(path).exists():
        return {}, stats
    try:
        with Path(path).open(encoding="utf-8-sig", errors="replace",
                             newline="") as fh:
            first_line = ""
            for line in fh:
                if line.strip():
                    first_line = line.rstrip("\n")
                    break
    except OSError:
        return {}, stats
    if not first_line:
        return {}, stats

    header = [cell.casefold().strip()
              for cell in first_line.split("\t")]
    has_header = any(cell in {"qseqid", "query", "protein_id", "gene_id",
                              "gene", "locus_tag"} for cell in header)
    stats["has_header"] = has_header

    best: dict[str, tuple[float, Description]] = {}
    try:
        with Path(path).open(encoding="utf-8-sig", errors="replace",
                             newline="") as fh:
            if has_header:
                reader = csv.DictReader(fh, delimiter="\t")
                for raw in reader:
                    row = {(key or "").casefold().strip(): _text(raw.get(key))
                           for key in raw if key is not None}
                    qid = _first(row, "qseqid", "query", "protein_id",
                                 "gene_id", "gene", "locus_tag", "query_id")
                    desc = _first(row, "stitle", "description", "desc",
                                  "product", "subject_description")
                    score_text = _first(row, "bitscore", "score", "bits")
                    if not qid or not desc:
                        stats["rows"] += 1
                        continue
                    try:
                        score = float(score_text) if score_text else 0.0
                    except ValueError:
                        score = 0.0
                    previous = best.get(qid)
                    if previous is None or score > previous[0]:
                        best[qid] = (score, Description(
                            text=desc, source="functional.tsv", qid=qid))
                    stats["rows"] += 1
            else:
                for parts in csv.reader(fh, delimiter="\t"):
                    if not parts:
                        continue
                    row = _parse_functional_row(parts)
                    qid = row["qseqid"]
                    desc = clean_markup(row["stitle"])
                    if not qid or not desc:
                        stats["rows"] += 1
                        continue
                    try:
                        score = float(row["bitscore"]) if row["bitscore"] else 0.0
                    except ValueError:
                        score = 0.0
                    previous = best.get(qid)
                    if previous is None or score > previous[0]:
                        best[qid] = (score, Description(
                            text=desc, source="functional.tsv", qid=qid))
                    stats["rows"] += 1
    except OSError:
        return {}, stats

    stats["queries"] = len(best)
    return {qid: item[1] for qid, item in best.items()}, stats


# ---------------------------------------------------------------------------
# Candidatos locales
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class LocalTF:
    """Un candidato local a TF con sus alias y descripciones."""

    gene: str
    protein_id: str
    aliases: tuple[str, ...]
    descriptions: tuple[Description, ...]
    row: Mapping[str, str]


def tf_candidates_path(data_root: Path, genome: str) -> Path:
    return Path(data_root) / TF_CANDIDATES_DIR / genome / "tf_candidates.tsv"


def functional_path(data_root: Path, genome: str) -> Path:
    return Path(data_root) / ANNOTATIONS_DIR / genome / "functional.tsv"


def load_local_tfs(data_root: Path, genome: str, *,
                   include_non_candidates: bool = False,
                   functional: Mapping[str, Description] | None = None,
                   ) -> tuple[list[LocalTF], dict[str, int]]:
    """Lee ``tf_candidates.tsv`` y arma alias/descripciones del TF local."""
    path = tf_candidates_path(data_root, genome)
    if not path.exists():
        raise FileNotFoundError(f"Falta {path.as_posix()} para {genome}.")
    rows, _ = _read_dicts(path)
    functional = functional or {}
    locals_: list[LocalTF] = []
    stats = {
        "n_rows": len(rows),
        "n_candidates": 0,
        "n_skipped_non_candidate": 0,
        "n_skipped_without_name": 0,
        "n_with_functional": 0,
        "n_with_diamond_target": 0,
        "n_with_component_evidence": 0,
    }
    for raw in rows:
        flag = _first(raw, "tf_candidate").casefold()
        status = _first(raw, "status").casefold()
        if not include_non_candidates and flag not in _YES \
                and status != "candidate":
            stats["n_skipped_non_candidate"] += 1
            continue
        gene = _first(raw, "gene", "gene_name", "protein_id", "gene_id",
                      "locus_tag")
        if not gene:
            stats["n_skipped_without_name"] += 1
            continue
        protein_id = _first(raw, "protein_id", "protein", "proteinid")
        aliases: list[str] = [gene]
        for column in ("gene", "gene_name", "protein_id", "gene_id",
                       "locus_tag", "old_locus_tag", "bnumber", "locus"):
            value = clean_markup(raw.get(column))
            if value:
                aliases.append(value)
        aliases = list(dict.fromkeys(aliases))

        descriptions: list[Description] = []
        for qid in (protein_id, gene, _first(raw, "gene_id"),
                    _first(raw, "locus_tag")):
            if qid and qid in functional:
                descriptions.append(Description(
                    text=functional[qid].text,
                    source="functional.tsv",
                    qid=qid,
                ))
                stats["n_with_functional"] += 1
                break
        diamond_target = clean_markup(raw.get("diamond_target"))
        if diamond_target:
            descriptions.append(Description(
                text=diamond_target,
                source="diamond_target",
                qid=protein_id or gene,
            ))
            stats["n_with_diamond_target"] += 1
        component_evidence = clean_markup(raw.get("component_evidence"))
        if (component_evidence
                and component_evidence != diamond_target
                and (component_evidence.startswith(("sp|", "tr|"))
                     or " GN=" in component_evidence)):
            # ``component_evidence`` es la descripción Swiss-Prot de la
            # anotación base en algunos genomas (p. ej. K-12 y B. subtilis);
            # se acepta solo si tiene forma de entrada UniProt.
            descriptions.append(Description(
                text=component_evidence,
                source="component_evidence",
                qid=protein_id or gene,
            ))
            stats["n_with_component_evidence"] += 1

        locals_.append(LocalTF(
            gene=gene,
            protein_id=protein_id,
            aliases=tuple(aliases),
            descriptions=tuple(descriptions),
            row=raw,
        ))
        stats["n_candidates"] += 1
    return locals_, stats


def local_index(locals_: Iterable[LocalTF]) -> dict[str, list[LocalTF]]:
    """Índice alias normalizado → TF locales (sin duplicados)."""
    index: dict[str, list[LocalTF]] = defaultdict(list)
    seen: dict[str, set[str]] = defaultdict(set)
    for local in locals_:
        for alias in local.aliases:
            key = normalize_name(alias)
            if not key:
                continue
            marker = f"{local.gene}|{local.protein_id}"
            if marker in seen[key]:
                continue
            seen[key].add(marker)
            index[key].append(local)
    return dict(index)


@dataclass(frozen=True)
class Match:
    """Resultado del mapeo de una anotación a un TF local."""

    local: LocalTF
    tier: str
    alias: str = ""
    description_source: str = ""
    description_hit: str = ""


def _description_match(descriptions: Sequence[Description],
                       reference_tf: str) -> tuple[str, str, str] | None:
    """Busca el TF en descripciones; ``GN=`` antes que token libre."""
    ordered = sorted(
        descriptions,
        key=lambda item: {"functional.tsv": 0, "diamond_target": 1,
                          "component_evidence": 2}.get(item.source, 3))
    wanted = normalize_name(reference_tf)
    for description in ordered:
        for gene_name in _GN_RE.findall(description.text):
            if normalize_name(gene_name) == wanted:
                return description.source, f"GN={gene_name}", "description"
        pattern = tf_pattern(reference_tf)
        for match in pattern.finditer(description.text):
            after = description.text[match.end():match.end() + 24]
            before = description.text[max(0, match.start() - 24):match.start()]
            if _FAMILY_SUFFIX_RE.match(after):
                continue
            window = f"{before} {after}".casefold()
            if any(word in window for word in _HOMOLOGY_WORDS):
                continue
            return (description.source, f"token={match.group(0)}",
                    "description")
    return None


def match_reference(reference: UniprotEvidence,
                    locals_: Sequence[LocalTF],
                    by_alias: Mapping[str, Sequence[LocalTF]], *,
                    match_description: bool = True,
                    ) -> list[Match]:
    """Mapea el TF de la anotación a candidatos locales.

    Prioridad: nombre/alias exacto (fuerte) y, si no hay, descripción
    Swiss-Prot (débil). No se suman niveles.
    """
    direct: list[Match] = []
    marker: set[str] = set()
    for local in by_alias.get(reference.tf_norm, ()):
        key = f"{local.gene}|{local.protein_id}"
        if key in marker:
            continue
        marker.add(key)
        tier = "name" if normalize_name(local.gene) == reference.tf_norm \
            else "alias"
        matched_alias = next(
            (candidate for candidate in local.aliases
             if normalize_name(candidate) == reference.tf_norm),
            reference.tf,
        )
        direct.append(Match(local=local, tier=tier, alias=matched_alias))
    if direct:
        return direct

    if not match_description:
        return []
    weak: list[Match] = []
    marker.clear()
    for local in locals_:
        found = _description_match(local.descriptions, reference.tf)
        if not found:
            continue
        key = f"{local.gene}|{local.protein_id}"
        if key in marker:
            continue
        marker.add(key)
        source, hit, tier = found
        weak.append(Match(
            local=local,
            tier=tier,
            alias="",
            description_source=source,
            description_hit=hit,
        ))
    return weak


# ---------------------------------------------------------------------------
# GO local (solo condición/proceso)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class GoTerm:
    """Término GO local usado solo como condición/proceso."""

    go_id: str
    name: str
    aspect: str
    source_label: str
    evidence: str
    keys: tuple[str, ...]


def _go_aspect(value: Any) -> str:
    return _GO_ASPECTS.get(clean_markup(value).casefold(), "")


def go_paths(data_root: Path, genome: str) -> list[Path]:
    """Archivos ``data/labels/go_*/<genoma>/*.tsv`` disponibles."""
    root = Path(data_root) / GO_LABELS_DIR
    if not root.is_dir():
        return []
    paths: list[Path] = []
    for directory in sorted(root.glob("go_*")):
        genome_dir = directory / genome
        if not genome_dir.is_dir():
            continue
        paths.extend(sorted(genome_dir.glob("*.tsv")))
    return paths


def _go_keys(raw: Mapping[str, str]) -> tuple[str, ...]:
    keys: list[str] = []
    for column in ("gene_id", "gene_name", "acc", "protein_id"):
        value = clean_markup(raw.get(column))
        if not value:
            continue
        keys.append(value)
        if value.casefold().endswith("_transcribed"):
            keys.append(value[: -len("_transcribed")])
    return tuple(dict.fromkeys(keys))


def _go_entries(raw: Mapping[str, str],
                source_label: str,
                filename: str) -> list[GoTerm]:
    """Extrae términos de una fila GO (bp_* o genérico); no filtra aspecto."""
    evidence_bits = [
        f"go_file={filename}",
        f"go_evidence={_first(raw, 'evidence')}",
        f"go_origin={_first(raw, 'origin')}",
        f"go_database={_first(raw, 'source')}",
    ]
    evidence = ";".join(bit for bit in evidence_bits if not bit.endswith("="))
    keys = _go_keys(raw)
    entries: list[GoTerm] = []

    generic_id = _first(raw, "go_id", "term_id")
    generic_name = _first(raw, "go_name", "term_name")
    if generic_id and generic_name:
        aspect = _go_aspect(_first(raw, "aspect", "namespace"))
        if not aspect and source_label == "go_bp":
            aspect = "P"
        entries.append(GoTerm(
            go_id=generic_id, name=generic_name, aspect=aspect or "?",
            source_label=source_label, evidence=evidence, keys=keys,
        ))

    for prefix, aspect in (("bp", "P"), ("mf", "F"), ("cc", "C")):
        term_id = _first(raw, f"{prefix}_go_id")
        term_name = _first(raw, f"{prefix}_go_name")
        if not term_id or not term_name:
            continue
        entries.append(GoTerm(
            go_id=term_id, name=term_name, aspect=aspect,
            source_label=source_label, evidence=evidence, keys=keys,
        ))
    return entries


def load_go(data_root: Path, genome: str
            ) -> tuple[dict[str, list[GoTerm]], dict[str, Any]]:
    """Carga GO local y conserva solo términos de proceso (BP).

    GO se indexa por gen/acc; el módulo lo usa como condición. Cualquier
    término MF/CC se descarta aquí, antes de poder convertirse en ligando.
    """
    paths = go_paths(data_root, genome)
    index: dict[str, list[GoTerm]] = defaultdict(list)
    stats: dict[str, Any] = {
        "n_files": len(paths), "n_rows": 0, "n_terms": 0,
        "n_bp_terms": 0, "files": [str(path) for path in paths],
    }
    seen: set[tuple[str, str, str]] = set()
    for path in paths:
        source_label = path.parent.parent.name
        try:
            rows, _ = _read_dicts(path)
        except (OSError, csv.Error):
            continue
        for raw in rows:
            stats["n_rows"] += 1
            entries = _go_entries(raw, source_label, path.name)
            stats["n_terms"] += len(entries)
            for term in entries:
                if term.aspect != "P":
                    continue
                stats["n_bp_terms"] += 1
                for key in term.keys:
                    norm = normalize_name(key)
                    if not norm:
                        continue
                    marker = (norm, term.go_id, term.name)
                    if marker in seen:
                        continue
                    seen.add(marker)
                    index[norm].append(term)
    return dict(index), stats


def go_terms_for(local: LocalTF,
                 index: Mapping[str, Sequence[GoTerm]]) -> list[GoTerm]:
    """Términos GO asociados al TF local, sin duplicados."""
    out: list[GoTerm] = []
    seen: set[tuple[str, str]] = set()
    for key in local.aliases:
        for term in index.get(normalize_name(key), ()):
            marker = (term.go_id, term.name)
            if marker in seen:
                continue
            seen.add(marker)
            out.append(term)
    return sorted(out, key=lambda term: (term.go_id, term.name))


# ---------------------------------------------------------------------------
# Alineamiento ya disponible
# ---------------------------------------------------------------------------
def _first_value(row: Mapping[str, Any],
                 columns: Sequence[str]) -> tuple[str, str]:
    for column in columns:
        value = clean_markup(row.get(column))
        if value:
            return value, column
    return "", ""


def alignment_fields(row: Mapping[str, Any]) -> dict[str, str]:
    """Lee identity/coverage/evalue si ``tf_candidates`` ya los trae.

    No ejecuta DIAMOND. Si ``diamond_tf=no``, no se publica
    ``diamond_pident`` como identidad del mapeo.
    """
    diamond_flag = clean_markup(row.get("diamond_tf")).casefold()
    identity, identity_col = "", ""
    for column in IDENTITY_COLUMNS:
        value = clean_markup(row.get(column))
        if not value:
            continue
        if column == "diamond_pident" and diamond_flag == "no":
            continue
        identity, identity_col = value, column
        break
    coverage, coverage_col = _first_value(row, COVERAGE_COLUMNS)
    evalue, evalue_col = _first_value(row, EVALUE_COLUMNS)
    return {
        "identity": identity,
        "identity_col": identity_col,
        "coverage": coverage,
        "coverage_col": coverage_col,
        "evalue": evalue,
        "evalue_col": evalue_col,
    }


# ---------------------------------------------------------------------------
# Construcción de filas
# ---------------------------------------------------------------------------
def _row_evidence(ev: UniprotEvidence, local: LocalTF, match: Match,
                  alignment: Mapping[str, str],
                  mention_fields: Sequence[str]) -> str:
    parts = [
        f"match={match.tier}",
        f"local_gene={local.gene}",
        f"reference_tf={ev.tf}",
        f"taxid={ev.taxid}" if ev.taxid else "",
        f"uniprot={ev.accession}" if ev.accession else "",
        f"confidence={ev.confidence}" if ev.confidence else "",
        f"mention={'+'.join(mention_fields)}",
        f"snippet={_snippet_text(ev.snippet)}",
        f"source_field={ev.source}",
        "effector_from=uniprot_text" if ev.effector else "",
    ]
    if match.alias and match.tier != "name":
        parts.append(f"matched_alias={match.alias}")
    if match.description_source:
        parts.append(f"description_from={match.description_source}")
    if match.description_hit:
        parts.append(f"description_hit={match.description_hit}")
    if ev.sign:
        parts.append("sign_from=snippet")
    for field_name in ("identity", "coverage", "evalue"):
        if alignment.get(field_name):
            parts.append(
                f"{field_name}_from={alignment.get(field_name + '_col')}")
    return ";".join(part for part in parts if part)


def _base_row(genome: str, ev: UniprotEvidence, local: LocalTF, match: Match,
              alignment: Mapping[str, str],
              mention_fields: Sequence[str]) -> dict[str, str]:
    effector_ion = ion_from_text(ev.effector)
    condition_ion = ion_from_text(ev.condition) if not effector_ion else ""
    ion = effector_ion or condition_ion
    return {
        "genome": genome,
        "tf": local.gene,
        "reference_tf": ev.tf,
        "organism": ev.organism,
        "source_taxon": ev.organism,
        "effector": ev.effector,
        "effector_type": "ion" if effector_ion else "",
        "ion": ion,
        "condition": ev.condition,
        "sign": ev.sign,
        "mechanism": "",
        "source": ev.source,
        "pmid": ev.pmid,
        "identity": alignment.get("identity", ""),
        "coverage": alignment.get("coverage", ""),
        "evalue": alignment.get("evalue", ""),
        "evidence": _row_evidence(ev, local, match, alignment, mention_fields),
        "claim_level": CLAIM_LEVEL,
        "status": STATUS,
        "n_sources": "1",
        "sources": ev.source,
        "conflict": "",
        "_match_tier": match.tier,
    }


def _go_row(base: Mapping[str, str], term: GoTerm) -> dict[str, str]:
    """Copia una fila base y agrega el término GO como condición/proceso.

    ``effector`` no se toca: sigue viniendo de UniProt. GO solo aporta
    ``condition`` y procedencia.
    """
    row = dict(base)
    sources = list(dict.fromkeys(
        _split_sources(base.get("sources")) + [term.source_label]))
    base_condition = base.get("condition", "")
    extra_evidence = ""
    if base_condition and \
            normalize_key(base_condition) != normalize_key(term.name):
        extra_evidence = f"base_condition={base_condition}"
    evidence = ";".join(part for part in (
        base.get("evidence", ""),
        extra_evidence,
        f"go_condition={term.go_id}",
        f"go_name={term.name}",
        "go_aspect=BP",
        "go_used_as=condition_not_ligand",
        f"go_source={term.source_label}",
        term.evidence,
    ) if part)
    row.update({
        "condition": term.name,
        "sources": ";".join(sources),
        "n_sources": str(len(sources)),
        "evidence": evidence,
    })
    return row


def _mentioned_fields(ev: UniprotEvidence) -> tuple[str, ...]:
    """Campos que el snippet menciona literalmente."""
    found: list[str] = []
    if ev.effector and mentions(ev.snippet, ev.effector):
        found.append("effector")
    if ev.condition and mentions(ev.snippet, ev.condition):
        found.append("condition")
    return tuple(found)


def _go_mentions(term: GoTerm, ev: UniprotEvidence,
                 mention_fields: Sequence[str]) -> bool:
    """GO se usa solo si su nombre menciona el efector/condición del snippet."""
    if "effector" in mention_fields and mentions(term.name, ev.effector):
        return True
    if "condition" in mention_fields and ev.condition \
            and mentions(term.name, ev.condition):
        return True
    return False


def _sort_key(row: Mapping[str, str]) -> tuple[str, ...]:
    return (
        normalize_name(row.get("tf", "")),
        normalize_name(row.get("reference_tf", "")),
        normalize_key(row.get("organism", "")),
        normalize_key(row.get("effector", "")),
        normalize_key(row.get("condition", "")),
        row.get("source", ""),
    )


def dedupe(rows: Iterable[dict[str, str]]) -> list[dict[str, str]]:
    """Deduplica por TF local + referencia + organismo + efector + condición.

    Conserva todas las fuentes y los PMIDs. Si dos filas discrepan en el
    signo, se conserva el conflicto y el signo queda vacío.
    """
    buckets: "OrderedDict[tuple[str, ...], list[dict[str, str]]]" = \
        OrderedDict()
    for row in sorted(rows, key=_sort_key):
        key = (
            normalize_key(row.get("genome", "")),
            normalize_name(row.get("tf", "")),
            normalize_name(row.get("reference_tf", "")),
            normalize_key(row.get("organism", "")),
            normalize_key(row.get("effector", "")),
            normalize_key(row.get("condition", "")),
        )
        buckets.setdefault(key, []).append(row)

    merged: list[dict[str, str]] = []
    for group in buckets.values():
        representative = group[0]
        sources: list[str] = []
        for row in group:
            for source in _split_sources(row.get("sources", "")):
                if source not in sources:
                    sources.append(source)
        signs = {row.get("sign", "") for row in group if row.get("sign")}
        conflicts: list[str] = []
        sign = representative.get("sign", "")
        if {"+", "-"} <= signs:
            conflicts.append("sign:+|-")
            sign = ""
        pmids: list[str] = []
        for row in group:
            pmids.extend(part for part in row.get("pmid", "").split(";")
                         if part)
        evidence = " | ".join(dict.fromkeys(
            row.get("evidence", "") for row in group if row.get("evidence")))
        out = dict(representative)
        for column in ("effector_type", "ion", "mechanism", "condition"):
            if not out.get(column):
                out[column] = next(
                    (row[column] for row in group if row.get(column)), "")
        out.update({
            "sign": sign,
            "pmid": ";".join(sorted(set(pmids), key=lambda p: (len(p), p))),
            "evidence": evidence,
            "n_sources": str(len(sources)),
            "sources": ";".join(sources),
            "conflict": ";".join(conflicts),
        })
        merged.append(out)
    return merged


def write_tsv(path: Path, rows: Sequence[Mapping[str, Any]],
              columns: Sequence[str] = CANONICAL_COLUMNS) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


# ---------------------------------------------------------------------------
# Ejecución
# ---------------------------------------------------------------------------
def _config(config: Mapping[str, Any] | None) -> dict[str, Any]:
    values = dict(config or {})
    minimum = str(values.get("min_confidence", "all") or "all").casefold()
    if minimum not in CONFIDENCE_CHOICES:
        raise ValueError(
            "min_confidence debe ser all, baja, media o alta.")
    return {
        "use_go": bool(values.get("use_go", True)),
        "match_description": bool(values.get("match_description", True)),
        "min_confidence": minimum,
        "include_non_candidates": bool(
            values.get("include_non_candidates", False)),
    }


def _confidence_ok(value: str, minimum: str) -> bool:
    if minimum == "all":
        return True
    level = CONFIDENCE_ORDER.get(clean_markup(value).casefold())
    if level is None:
        return False
    return level >= CONFIDENCE_ORDER[minimum]


def available_genomes(data_root: Path) -> list[str]:
    """Genomas con ``tf_candidates.tsv`` disponible."""
    root = Path(data_root) / TF_CANDIDATES_DIR
    if not root.is_dir():
        return []
    return sorted(path.parent.name for path in root.glob("*/tf_candidates.tsv"))


def build_for_genome(data_root: Path, genome: str, out_dir: Path,
                     config: Mapping[str, Any] | None = None
                     ) -> dict[str, Any]:
    """Construye la tabla de priors UniProt/GO y el resumen de un genoma."""
    data_root = Path(data_root)
    out_dir = Path(out_dir)
    genome = safe_genome(genome)
    cfg = _config(config)

    reference = load_uniprot(data_root / UNIPROT_PATH)
    candidates_file = tf_candidates_path(data_root, genome)
    if not candidates_file.exists():
        raise FileNotFoundError(
            f"Falta {candidates_file.as_posix()} para el genoma {genome}.")
    functional_file = functional_path(data_root, genome)
    functional, functional_stats = load_functional_descriptions(functional_file)
    locals_, local_stats = load_local_tfs(
        data_root, genome,
        include_non_candidates=cfg["include_non_candidates"],
        functional=functional,
    )
    by_alias = local_index(locals_)
    if cfg["use_go"]:
        go_index, go_stats = load_go(data_root, genome)
    else:
        go_index, go_stats = {}, {
            "n_files": 0, "n_rows": 0, "n_terms": 0, "n_bp_terms": 0,
            "files": [],
        }

    warnings: list[str] = []
    rows: list[dict[str, str]] = []
    match_tiers: Counter = Counter()
    skipped_not_mentioned = 0
    skipped_confidence = 0
    unmapped: set[str] = set()
    mapped: dict[str, set[str]] = defaultdict(set)
    reference_display: dict[str, str] = {}
    go_used: set[str] = set()

    for ev in reference.rows:
        reference_display.setdefault(ev.tf_norm, ev.tf)
        if not _confidence_ok(ev.confidence, cfg["min_confidence"]):
            skipped_confidence += 1
            continue
        mention_fields = _mentioned_fields(ev)
        if not mention_fields:
            skipped_not_mentioned += 1
            continue
        matches = match_reference(
            ev, locals_, by_alias,
            match_description=cfg["match_description"],
        )
        if not matches:
            unmapped.add(ev.tf_norm)
            continue
        for match in matches:
            local = match.local
            alignment = alignment_fields(local.row)
            base = _base_row(genome, ev, local, match, alignment,
                             mention_fields)
            rows.append(base)
            match_tiers[match.tier] += 1
            mapped[ev.tf_norm].add(local.gene)
            if not cfg["use_go"]:
                continue
            for term in go_terms_for(local, go_index):
                if not _go_mentions(term, ev, mention_fields):
                    continue
                rows.append(_go_row(base, term))
                go_used.add(term.go_id)

    rows = dedupe(rows)
    status_counts = Counter(row["status"] for row in rows)
    match_tiers.pop("", None)

    n_with_go = sum(1 for row in rows if "go_condition=" in row["evidence"])
    metrics = {
        "n_reference_rows": reference.stats["n_valid"],
        "n_reference_rows_read": reference.stats["n_rows"],
        "n_reference_skipped_missing": reference.stats["n_skipped_missing"],
        "n_reference_tfs": reference.stats["n_tfs"],
        "n_reference_organisms": reference.stats["n_organisms"],
        "n_skipped_not_mentioned": skipped_not_mentioned,
        "n_skipped_confidence": skipped_confidence,
        "n_unmapped_reference_tfs": len(unmapped),
        "n_mapped_reference_tfs": len(mapped),
        "n_local_rows": local_stats["n_rows"],
        "n_local_candidates": local_stats["n_candidates"],
        "n_local_skipped_non_candidate": local_stats[
            "n_skipped_non_candidate"],
        "n_local_skipped_without_name": local_stats[
            "n_skipped_without_name"],
        "n_local_with_functional": local_stats["n_with_functional"],
        "n_local_with_diamond_target": local_stats["n_with_diamond_target"],
        "n_local_with_component_evidence": local_stats[
            "n_with_component_evidence"],
        "n_rows": len(rows),
        "n_by_status": _counter_dict(status_counts),
        "n_by_match_tier": _counter_dict(match_tiers),
        "n_by_organism": _counter_dict(Counter(
            row["organism"] for row in rows if row["organism"])),
        "n_by_effector": _counter_dict(Counter(
            row["effector"] for row in rows if row["effector"])),
        "n_by_condition": _counter_dict(Counter(
            row["condition"] for row in rows if row["condition"])),
        "n_with_effector": sum(1 for row in rows if row["effector"]),
        "n_with_condition": sum(1 for row in rows if row["condition"]),
        "n_with_go_condition": n_with_go,
        "n_go_terms_used": len(go_used),
        "n_with_sign": sum(1 for row in rows if row["sign"]),
        "n_with_pmid": sum(1 for row in rows if row["pmid"]),
        "n_with_identity": sum(1 for row in rows if row["identity"]),
        "n_with_coverage": sum(1 for row in rows if row["coverage"]),
        "n_with_evalue": sum(1 for row in rows if row["evalue"]),
        "n_go_files": go_stats["n_files"],
        "n_go_rows_read": go_stats["n_rows"],
        "n_go_terms_bp": go_stats["n_bp_terms"],
    }

    if not reference.rows:
        warnings.append(
            f"{UNIPROT_PATH.as_posix()} no tiene filas válidas: la tabla "
            "queda vacía.")
    if len(reference.rows) == 1:
        warnings.append(
            "Solo hay 1 fila en uniprot_effectors.tsv: la cobertura es "
            "mínima y no se puede generalizar.")
    if skipped_confidence:
        warnings.append(
            f"{skipped_confidence} fila(s) de UniProt no alcanzan "
            f"min_confidence={cfg['min_confidence']}.")
    if skipped_not_mentioned:
        warnings.append(
            f"{skipped_not_mentioned} fila(s) descartadas: el snippet no "
            "menciona literalmente el efector ni la condición. No se "
            "decodifican abreviaturas.")
    if not functional_stats["available"]:
        warnings.append(
            f"Sin {functional_file.as_posix()}: el mapeo por descripción, si "
            "ocurre, usa diamond_target de tf_candidates.")
    if match_tiers.get("description"):
        warnings.append(
            f"{match_tiers['description']} fila(s) por descripción "
            "Swiss-Prot: mapeo débil, no identidad demostrada.")
    if unmapped:
        warnings.append(
            f"{len(unmapped)} TF de referencia sin candidato local: no se "
            "publican filas para ellos; no es ausencia de efector.")
    if cfg["use_go"] and not go_stats["n_files"]:
        warnings.append(
            "Sin etiquetas GO locales para este genoma: no hay condiciones "
            "GO; la evidencia UniProt sigue siendo válida.")
    if n_with_go:
        warnings.append(
            f"{n_with_go} fila(s) usan GO como condición/proceso (BP), no "
            "como ligando físico.")
    if not rows:
        warnings.append(
            "La tabla queda vacía: no es evidencia de ausencia de efector.")
    if not locals_:
        warnings.append(
            "No hay candidatos TF para este genoma; la tabla queda vacía.")
    warnings.extend(RULES)

    tsv_path = out_dir / "effector_uniprot.tsv"
    summary_path = out_dir / "summary.json"
    write_tsv(tsv_path, rows)

    summary: dict[str, Any] = {
        "module": MODULE_ID,
        "genome": genome,
        "claim_level": CLAIM_LEVEL,
        "status": STATUS,
        "statuses": list(STATUSES),
        "benchmark": {
            "status": "partial",
            "gold": "no_gold",
            "note": (
                "No hay gold universal de TF→efector/condición; UniProt es "
                "una anotación funcional, no una verdad local."
            ),
        },
        "uses_cases": False,
        "is_local_curation": False,
        "experimental_validation": False,
        "inputs": {
            "uniprot": str(reference.path),
            "uniprot_present": reference.path.exists(),
            "tf_candidates": str(candidates_file),
            "tf_candidates_present": candidates_file.exists(),
            "functional": str(functional_file),
            "functional_present": functional_file.exists(),
            "functional_rows": functional_stats["rows"],
            "functional_has_header": functional_stats["has_header"],
            "go_files": list(go_stats["files"]),
        },
        "parameters": {
            **cfg,
            "diamond_executed": False,
            "docking_executed": False,
            "network_used": False,
            "mapping_order": ["name", "alias", "description"],
            "go_used_as": "condition_process_bp_only",
            "mention_rule": "literal_full_word_no_abbreviation_expansion",
        },
        "outputs": {
            "tsv": str(tsv_path),
            "summary": str(summary_path),
        },
        "columns": list(CANONICAL_COLUMNS),
        "metrics": metrics,
        "counts": metrics,
        "mapped_reference_tfs": {
            reference_display.get(norm, norm): sorted(genes)
            for norm, genes in sorted(mapped.items())
        },
        "unmapped_reference_tfs": sorted(
            reference_display.get(norm, norm) for norm in unmapped),
        "warnings": list(dict.fromkeys(warnings)),
        "rules": list(RULES),
        "limitations": [
            "No es curación local ni una unión demostrada: es un prior "
            "funcional textual.",
            "Una mención en el snippet no prueba que el efector regule al TF "
            "en el genoma consultado.",
            "GO se usa solo como condición/proceso (BP); no es ligando.",
            "El mapeo por descripción Swiss-Prot es débil y puede confundir "
            "homólogos con el mismo nombre.",
            "No se expanden abreviaturas: un snippet con 'Arg' no se "
            "convierte en 'arginine'.",
            "Sin gold universal de TF→efector; benchmark partial/no_gold.",
        ],
    }
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    return {
        "rows": rows,
        "summary": summary,
        "metrics": metrics,
        "tsv": tsv_path,
        "summary_path": summary_path,
    }


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    """Estado: tabla UniProt y al menos un ``tf_candidates.tsv``."""
    root = Path(data_root)
    reference = root / UNIPROT_PATH
    genomes = available_genomes(root)
    reasons: list[str] = []
    if not reference.exists():
        reasons.append(f"Falta {UNIPROT_PATH.as_posix()}.")
    if not genomes:
        reasons.append(
            "Falta data/tf_candidates/<genoma>/tf_candidates.tsv.")
    detail = {
        "uniprot": str(reference),
        "uniprot_present": reference.exists(),
        "n_genomes": len(genomes),
        "genomes": genomes[:10],
    }
    return ModuleStatus(not reasons, tuple(reasons), detail=detail)


@credit("SRC:uniprot", "SRC:go", role="efectores y ontología")
@credit("SRC:diamond", role="homología")
def run_fn(ctx: RunContext, genome: Any = None) -> ModuleResult:
    """Publica los priors UniProt/GO del genoma consultado."""
    root = Path(ctx.data_root)
    try:
        if genome:
            genome_id = safe_genome(genome)
        else:
            genomes = available_genomes(root)
            if len(genomes) != 1:
                return ModuleResult(
                    MODULE_ID, False,
                    error="Selecciona un genoma con "
                          "data/tf_candidates/<genoma>/tf_candidates.tsv.")
            genome_id = genomes[0]
        result = build_for_genome(
            root, genome_id, Path(ctx.out_root) / MODULE_ID / genome_id,
            config=ctx.config or {},
        )
    except Exception as exc:  # noqa: BLE001 - la GUI muestra el error
        return ModuleResult(MODULE_ID, False, error=str(exc))
    tsv = Path(result["tsv"])
    summary_path = Path(result["summary_path"])
    return ModuleResult(
        MODULE_ID, True,
        outputs={
            "tsv": tsv,
            "table": tsv,
            "effector_uniprot": tsv,
            "summary": summary_path,
            "summary_json": summary_path,
        },
        metrics=result["metrics"],
        warnings=list(result["summary"]["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba rápida, sin red y sin datos del proyecto."""
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp) / "data"
        uniprot = root / UNIPROT_PATH
        uniprot.parent.mkdir(parents=True, exist_ok=True)
        uniprot.write_text(
            "taxid\torganismo\ttf\tefector\tconfianza\taccesion\tsnippet\t"
            "fuente\n"
            "83558\tChlamydia pneumoniae TW-183\targR\targinine\tmedia\t"
            "Q9Z8Z1\tRegulates arginine biosynthesis genes.\tuniprot_text\n",
            encoding="utf-8")
        candidates = root / TF_CANDIDATES_DIR / "g1" / "tf_candidates.tsv"
        candidates.parent.mkdir(parents=True, exist_ok=True)
        candidates.write_text(
            "genome\tprotein_id\tgene\ttf_candidate\tstatus\n"
            "g1\tp1\targR\tyes\tcandidate\n",
            encoding="utf-8")
        go_file = root / GO_LABELS_DIR / "go_bp" / "g1" / "gene_bp.tsv"
        go_file.parent.mkdir(parents=True, exist_ok=True)
        go_file.write_text(
            "genome\tgene_id\tgene_name\tacc\tbp_go_id\tbp_go_name\t"
            "origin\tevidence\tsource\n"
            "g1\tp1\targR\tQ\tGO:0006526\tL-arginine biosynthetic process\t"
            "direct_gaf\tIEA\tTEST.gaf\n",
            encoding="utf-8")
        result = build_for_genome(root, "g1", Path(tmp) / "out" / "g1")
        rows = result["rows"]
        assert rows, rows
        assert all(row["claim_level"] == CLAIM_LEVEL for row in rows)
        assert all(row["status"] == STATUS for row in rows)
        assert any(row["effector"] == "arginine" for row in rows)
        go_rows = [row for row in rows if "go_condition=" in row["evidence"]]
        assert go_rows, rows
        assert go_rows[0]["condition"] == "L-arginine biosynthetic process"
        assert "go_used_as=condition_not_ligand" in go_rows[0]["evidence"]
        assert Path(result["tsv"]).exists()
        assert result["summary"]["benchmark"]["status"] == "partial"
        assert result["summary"]["benchmark"]["gold"] == "no_gold"

    assert mentions("Regulates arginine biosynthesis genes.", "arginine")
    assert not mentions("Regulates Arg biosynthesis.", "arginine")
    assert not mentions("arginine", "Arg")
    assert ion_from_text("Zn<SUP>2+</SUP>") == "Zn2+"
    assert sign_from_text("Represses arginine biosynthesis") == "-"
    assert safe_genome("g1") == "g1"
    return ("effector_uniprot OK: mención literal, GO como condición/proceso "
            "y TSV canónico sin CASES")


MODULE = Module(
    id=MODULE_ID,
    name="Evidencia UniProt/GO de efectores",
    summary="Publica priors funcionales TF→efector/condición desde anotaciones "
            "UniProt y GO local, sin CASES: solo si el texto menciona el "
            "efector/condición; GO solo como condición/proceso.",
    order=41,
    category="regulación",
    scope="reference_species",
    modes=("species",),
    version="0.1.0",
    docs="modules/effector_uniprot/README.md",
    input_kind="genome",
    run_label="Publicar evidencia UniProt/GO",
    options=(
        Option("use_go", "Usar GO como condición", "bool", True,
               help="Agrega condiciones/procesos GO (solo aspecto BP) a las "
                    "filas con evidencia UniProt. Nunca usa GO como efector."),
        Option("match_description", "Mapear por descripción", "bool", True,
               help="Permite el nivel débil: nombre del TF de referencia en "
                    "la descripción Swiss-Prot local. Se marca en evidence."),
        Option("min_confidence", "Confianza mínima", "select", "all",
               choices=CONFIDENCE_CHOICES,
               help="Filtra filas de UniProt por confianza declarada. 'all' "
                    "no filtra; una confianza desconocida no pasa un umbral."),
        Option("include_non_candidates", "Incluir no candidatos", "bool",
               False,
               help="Permite mapear proteínas con tf_candidate=no. Por "
                    "defecto solo se usan candidatos TF."),
    ),
    consumes=("tf_candidates", "uniprot_effectors"),
    produces=("effector_uniprot",),
    deliverable="effector_uniprot",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "segundos: solo cruza tablas; no ejecuta "
                            "alineamientos ni docking",
)

__all__ = [
    "ANNOTATIONS_DIR", "CANONICAL_COLUMNS", "CLAIM_LEVEL", "COLUMNS",
    "CONFIDENCE_CHOICES", "CONFIDENCE_ORDER", "COVERAGE_COLUMNS",
    "Description", "EVALUE_COLUMNS", "GO_LABELS_DIR", "GoTerm",
    "IDENTITY_COLUMNS", "LocalTF", "MODULE", "MODULE_ID", "Match", "RULES",
    "STATUSES", "STATUS", "TF_CANDIDATES_DIR", "UNIPROT_PATH",
    "UniprotEvidence", "UniprotReference", "alignment_fields",
    "available_genomes", "build_for_genome", "clean_markup", "dedupe",
    "functional_path", "go_paths", "go_terms_for", "ion_from_text",
    "load_functional_descriptions", "load_go", "load_local_tfs",
    "load_uniprot", "local_index", "match_reference", "mentions",
    "normalize_key", "normalize_name", "pmid_tokens", "run_fn", "safe_genome",
    "selftest_fn", "sign_from_text", "status_fn", "tf_candidates_path",
    "tf_pattern", "write_tsv",
]
