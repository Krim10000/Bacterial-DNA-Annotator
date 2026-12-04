"""Ortología de efectores TF desde PRODORIC, sin ejecutar DIAMOND.

El módulo toma los **candidatos a TF** de un genoma
(``data/tf_candidates/<genoma>/tf_candidates.tsv``) y los mapea a los TF de la
tabla curada de PRODORIC por nombre normalizado, alias de ``genes.tsv``,
familia o descripción. No busca homología: si DIAMOND no se ejecutó antes, no
hay identidad y la columna queda vacía.

Lo que produce es una **hipótesis de ortología** (``claim_level =
ortholog_candidate``), no curación local. Un TF con el mismo nombre en otra
especie no demuestra la misma función ni el mismo efector. Los TF sin mapeo se
publican como ``not_checked``; los que mapean a un TF de referencia sin
efectores, como ``no_data``.

Estados
-------
``transferred``
    El TF local se mapeó a un TF de PRODORIC con al menos un efector curado.
``not_checked``
    No hubo mapeo, o la identidad/cobertura disponible no superó el umbral.
``no_data``
    El TF de referencia existe pero no tiene efectores en la tabla.
"""
from __future__ import annotations

import csv
import html
import json
import re
import tempfile
from collections import Counter, OrderedDict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Pattern, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "effector_orthology"

#: Directorio de candidatos TF dentro de ``data_root``.
TF_CANDIDATES_DIR = Path("tf_candidates")
#: Tabla curada de efectores de PRODORIC.
PRODORIC_PATH = Path("metabolism/effectors_prodoric.tsv")
#: ``genes.tsv`` opcional para alias y descripción de producto.
GENES_PATH = Path("regulation")

CLAIM_LEVEL = "ortholog_candidate"
STATUSES = ("transferred", "not_checked", "no_data")

#: Contrato canónico común de la cadena de efectores (22 columnas).
CANONICAL_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "reference_tf", "organism", "source_taxon",
    "effector", "effector_type", "ion", "condition", "sign", "mechanism",
    "source", "pmid", "identity", "coverage", "evalue", "evidence",
    "claim_level", "status", "n_sources", "sources", "conflict",
)
COLUMNS = CANONICAL_COLUMNS

#: Familias que no identifican un TF concreto; no se usan para mapear.
GENERIC_FAMILIES = frozenset({
    "", "other", "sigma", "response_regulator", "architectural",
    "antitoxin", "sigma_regulator", "unknown",
})

#: Columnas de alineamiento que el módulo acepta si ya existen. No ejecuta
#: ninguna herramienta para producirlas.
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

RULES: tuple[str, ...] = (
    "claim_level=ortholog_candidate: la fila es una hipótesis de ortología, "
    "no curación local ni evidencia experimental.",
    "No se ejecuta DIAMOND: identity/coverage/evalue solo se usan si ya "
    "están en tf_candidates.tsv; si faltan, quedan vacíos.",
    "Un TF con el mismo nombre no garantiza la misma función ni el mismo "
    "efector.",
    "not_checked no es ausencia: puede faltar el mapeo o el dato de "
    "identidad.",
    "No se rellena un efector para un TF sin referencia: status no_data.",
)

_TAG_RE = re.compile(r"<[^>]+>")
_SPACE_RE = re.compile(r"\s+")
_PMID_RE = re.compile(r"^(?:PMID:)?(\d{6,9})$", re.IGNORECASE)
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
_YES = frozenset({"yes", "true", "1", "candidate", "y"})
_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")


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
    """Clave de texto libre (organismo, efector, condición)."""
    return _SPACE_RE.sub(" ", clean_markup(value)).casefold()


def ion_from_text(value: Any) -> str:
    """Ion solo si el texto completo es una especie iónica."""
    text = clean_markup(value).replace(" ", "")
    match = _ION_RE.fullmatch(text)
    if not match:
        return ""
    element = _ION_ELEMENTS.get(match.group("el").casefold())
    return f"{element}{match.group('charge')}" if element else ""


def sign_from_regulation(value: Any) -> str:
    """Traduce ``regulation`` de PRODORIC a ``+``/``-``."""
    text = clean_markup(value).casefold()
    activated = {"activated", "activation", "activator", "positive", "up", "+"}
    repressed = {"repressed", "repression", "repressor", "negative", "down", "-"}
    if text in activated:
        return "+"
    if text in repressed:
        return "-"
    has_act = "activat" in text
    has_rep = "repress" in text
    if has_act and not has_rep:
        return "+"
    if has_rep and not has_act:
        return "-"
    return ""


def pmid_tokens(value: Any) -> tuple[str, ...]:
    """Solo identificadores con forma de PMID; no índices cortos."""
    out: list[str] = []
    for token in re.split(r"[;,|/\s]+", clean_markup(value)):
        match = _PMID_RE.fullmatch(token)
        if match:
            out.append(match.group(1))
    return tuple(dict.fromkeys(out))


def safe_genome(value: Any) -> str:
    """Valida un id de genoma para que no escape de ``data_root``."""
    genome = _text(value)
    if not genome or not _GENOME_RE.match(genome) or ".." in genome:
        raise ValueError(f"Genoma inválido: {value!r}")
    return genome


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        raise FileNotFoundError(f"No existe la tabla: {path}")
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------------------
# Referencia curada
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ReferenceEffector:
    """Un efector curado de PRODORIC."""

    organism: str
    tf: str
    tf_norm: str
    effector: str
    effector_type: str
    ion: str
    condition: str
    sign: str
    source: str
    pmid: str
    evidence: str


@dataclass
class Reference:
    """Índice de la referencia curada."""

    rows: list[ReferenceEffector]
    by_name: dict[str, list[ReferenceEffector]]
    #: TF conocidos (aunque no tengan efectores) y organismos donde aparecen.
    known: dict[str, dict[str, int]]
    display: dict[str, str]
    patterns: list[tuple[Pattern[str], str]] = field(default_factory=list)


def load_reference(path: Path, *, source_organism: str = "",
                   parse_ions: bool = True) -> Reference:
    """Carga PRODORIC y construye el índice de mapeo.

    ``known`` incluye TF sin efectores para poder distinguir ``no_data`` de un
    TF que no existe en la referencia. El filtro de organismo es opcional y
    solo restringe filas; no inventa taxonomía.
    """
    raw_rows = _read(path)
    rows: list[ReferenceEffector] = []
    for raw in raw_rows:
        organism = clean_markup(raw.get("organism"))
        tf = clean_markup(raw.get("tf"))
        if not organism or not tf:
            continue
        effector = clean_markup(raw.get("effector"))
        condition = clean_markup(raw.get("condition"))
        ion = ""
        if parse_ions:
            ion = ion_from_text(effector) or ion_from_text(condition)
        references = clean_markup(raw.get("references"))
        parts = ["database=PRODORIC"]
        mx = clean_markup(raw.get("mx"))
        if mx:
            parts.append(f"matrix_mx={mx}")
        regulation = clean_markup(raw.get("regulation"))
        if regulation:
            parts.append(f"regulation={regulation}")
        if references:
            parts.append(f"references={references}")
        rows.append(ReferenceEffector(
            organism=organism,
            tf=tf,
            tf_norm=normalize_name(tf),
            effector=effector,
            effector_type=clean_markup(raw.get("effector_type")).casefold(),
            ion=ion,
            condition=condition,
            sign=sign_from_regulation(regulation),
            source=clean_markup(raw.get("source")) or "PRODORIC",
            pmid=";".join(pmid_tokens(references)),
            evidence=";".join(parts),
        ))

    if source_organism:
        needle = clean_markup(source_organism).casefold()
        rows = [row for row in rows if needle in row.organism.casefold()]
        if not rows:
            raise ValueError(
                f"source_organism={source_organism!r} no coincide con ninguna "
                "fila de PRODORIC")

    by_name: dict[str, list[ReferenceEffector]] = {}
    known: dict[str, dict[str, int]] = {}
    display: dict[str, str] = {}
    for row in sorted(rows, key=lambda r: (r.organism.casefold(),
                                           r.tf.casefold(), r.effector.casefold())):
        display.setdefault(row.tf_norm, row.tf)
        per_org = known.setdefault(row.tf_norm, {})
        per_org.setdefault(row.organism, 0)
        if row.effector:
            per_org[row.organism] += 1
            by_name.setdefault(row.tf_norm, []).append(row)

    patterns: list[tuple[Pattern[str], str]] = []
    for norm in sorted(display, key=len, reverse=True):
        if len(norm) < 3:
            continue
        symbol = re.escape(display[norm])
        patterns.append((
            re.compile(rf"(?<![0-9A-Za-z]){symbol}(?![0-9A-Za-z])",
                       re.IGNORECASE),
            norm,
        ))
    return Reference(rows=rows, by_name=by_name, known=known, display=display,
                     patterns=patterns)


# ---------------------------------------------------------------------------
# Candidatos locales
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class LocalCandidate:
    """Un candidato a TF del genoma consultado."""

    gene: str
    row: dict[str, str]


def candidate_rows(path: Path, *, include_non_candidates: bool = False
                   ) -> tuple[list[LocalCandidate], dict[str, int]]:
    """Lee ``tf_candidates.tsv`` y filtra candidatos.

    ``include_non_candidates=false`` deja pasar ``tf_candidate=yes`` y
    ``status=candidate``. El filtro es explícito: el módulo no decide que una
    proteína sea TF.
    """
    raw_rows = _read(path)
    out: list[LocalCandidate] = []
    skipped = 0
    for raw in raw_rows:
        flag = clean_markup(raw.get("tf_candidate")).casefold()
        status = clean_markup(raw.get("status")).casefold()
        if not include_non_candidates and flag not in _YES and status != "candidate":
            continue
        gene = ""
        for column in ("gene", "gene_name", "protein_id", "gene_id",
                       "locus_tag"):
            gene = clean_markup(raw.get(column))
            if gene:
                break
        if not gene:
            skipped += 1
            continue
        out.append(LocalCandidate(gene=gene, row=raw))
    stats = {
        "n_input_rows": len(raw_rows),
        "n_candidates": len(out),
        "n_skipped_without_name": skipped,
    }
    return out, stats


def _split_aliases(value: Any) -> list[str]:
    return [part.strip() for part in re.split(r"[;,|]", clean_markup(value))
            if part.strip()]


def load_genes(path: Path) -> dict[str, dict[str, Any]]:
    """Índice tolerante de ``genes.tsv`` para alias y producto."""
    if not path.exists():
        return {}
    index: dict[str, dict[str, Any]] = {}
    for raw in _read(path):
        aliases: list[str] = []
        for column in ("gene_name", "locus_tag", "gene_id", "protein_id",
                       "alias", "aliases", "gene_synonyms", "synonym",
                       "old_locus_tag"):
            for value in _split_aliases(raw.get(column)):
                aliases.append(value)
        product = ""
        for column in ("product", "description", "function"):
            product = clean_markup(raw.get(column))
            if product:
                break
        record = {
            "gene_name": clean_markup(raw.get("gene_name")),
            "locus_tag": clean_markup(raw.get("locus_tag")),
            "product": product,
            "aliases": tuple(dict.fromkeys(aliases)),
        }
        for alias in aliases:
            index.setdefault(normalize_name(alias), record)
    return index


def _record_for(gene: str, genes: Mapping[str, dict[str, Any]]) -> dict[str, Any] | None:
    return genes.get(normalize_name(gene))


def _aliases_for(candidate: LocalCandidate,
                 record: Mapping[str, Any] | None) -> tuple[str, ...]:
    values = [candidate.gene]
    for column in ("gene", "gene_name", "protein_id", "gene_id", "locus_tag"):
        value = clean_markup(candidate.row.get(column))
        if value:
            values.append(value)
    if record:
        values.extend(record.get("aliases") or ())
    return tuple(dict.fromkeys(v for v in values if v))


def _descriptions_for(candidate: LocalCandidate,
                      record: Mapping[str, Any] | None) -> str:
    """Texto de descripción permitido para el nivel ``description``.

    Solo ``genes.tsv`` (producto) y ``external_tf`` si trae una descripción.
    **No** se usa ``diamond_target``: su mnemónico es el mejor homólogo de
    Swiss-Prot, y usarlo como nombre sería una transferencia por homología que
    este módulo no ejecuta.
    """
    parts: list[str] = []
    if record and record.get("product"):
        parts.append(str(record["product"]))
    external = clean_markup(candidate.row.get("external_tf"))
    if external and external.casefold() not in {"yes", "no", "true", "false",
                                                "1", "0"}:
        parts.append(external)
    return " ".join(parts)


_FAMILY_SUFFIX_RE = re.compile(
    r"^[\s\-]*(?:type|family|like|superfamily)\b", re.IGNORECASE)
_HOMOLOGY_WORDS = ("homolog", "ortholog", "paralog", "similar to")


def _description_hits(text: str,
                      patterns: Sequence[tuple[Pattern[str], str]]
                      ) -> set[str]:
    """Busca un nombre de TF como token, no como familia ni homólogo.

    ``AraC-type``, ``LysR family`` y ``homolog of ZraR`` se descartan: son
    familia/homología, no el mismo TF. El objetivo es no convertir una
    descripción en una identidad inventada.
    """
    if not text:
        return set()
    hits: set[str] = set()
    for pattern, norm in patterns:
        for match in pattern.finditer(text):
            after = text[match.end():match.end() + 24]
            before = text[max(0, match.start() - 24):match.start()]
            if _FAMILY_SUFFIX_RE.match(after):
                continue
            window = f"{before} {after}".casefold()
            if any(word in window for word in _HOMOLOGY_WORDS):
                continue
            hits.add(norm)
            break
    return hits


@dataclass(frozen=True)
class Match:
    """Resultado del mapeo de un TF local."""

    tier: str
    norms: tuple[str, ...]
    aliases: tuple[str, ...]
    descriptions: str


def match_candidate(candidate: LocalCandidate, reference: Reference,
                    genes: Mapping[str, dict[str, Any]], *,
                    match_description: bool = True) -> Match:
    """Mapea un TF local por nombre, alias, familia o descripción.

    Se usa el **mejor** nivel disponible (nombre > alias > familia >
    descripción). No se mezclan niveles para no sumar coincidencias débiles.
    """
    record = _record_for(candidate.gene, genes)
    aliases = _aliases_for(candidate, record)
    descriptions = _descriptions_for(candidate, record)

    gene_norm = normalize_name(candidate.gene)
    if gene_norm in reference.known:
        return Match("name", (gene_norm,), aliases, descriptions)

    for alias in aliases:
        alias_norm = normalize_name(alias)
        if alias_norm and alias_norm in reference.known:
            return Match("alias", (alias_norm,), aliases, descriptions)

    family = clean_markup(candidate.row.get("tf_family"))
    if family and family.casefold() not in GENERIC_FAMILIES:
        family_norm = normalize_name(family)
        if family_norm in reference.known:
            return Match("family", (family_norm,), aliases, descriptions)
        family_hits = _description_hits(family, reference.patterns)
        if family_hits:
            return Match("family", tuple(sorted(family_hits)), aliases,
                         descriptions)

    if match_description and descriptions:
        hits = _description_hits(descriptions, reference.patterns)
        if hits:
            return Match("description", tuple(sorted(hits)), aliases,
                         descriptions)

    return Match("", (), aliases, descriptions)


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

    No ejecuta DIAMOND ni deriva cobertura de la longitud. Si el campo
    ``diamond_pident`` está marcado como ``diamond_tf=no``, no se usa; se
    prueba la siguiente columna disponible.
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


def _below(value: str, minimum: float) -> bool:
    if not value or minimum <= 0:
        return False
    try:
        return float(value) < minimum
    except (TypeError, ValueError):
        return False


# ---------------------------------------------------------------------------
# Construcción de filas
# ---------------------------------------------------------------------------
def _base_row(genome: str, tf: str, alignment: Mapping[str, str],
              status: str) -> dict[str, str]:
    return {
        "genome": genome,
        "tf": tf,
        "reference_tf": "",
        "organism": "",
        "source_taxon": "",
        "effector": "",
        "effector_type": "",
        "ion": "",
        "condition": "",
        "sign": "",
        "mechanism": "",
        "source": "",
        "pmid": "",
        "identity": alignment.get("identity", ""),
        "coverage": alignment.get("coverage", ""),
        "evalue": alignment.get("evalue", ""),
        "evidence": "",
        "claim_level": CLAIM_LEVEL,
        "status": status,
        "n_sources": "0",
        "sources": "",
        "conflict": "",
        "_match_tier": "",
    }


def _alignment_evidence(alignment: Mapping[str, str]) -> list[str]:
    parts: list[str] = []
    for field_name in ("identity", "coverage", "evalue"):
        value = alignment.get(field_name, "")
        if value:
            parts.append(
                f"{field_name}_from={alignment.get(field_name + '_col', '')}")
    return parts


def _rows_for_candidate(genome: str, candidate: LocalCandidate,
                        reference: Reference, match: Match,
                        alignment: Mapping[str, str], *,
                        min_identity: float, min_coverage: float,
                        emit_unmapped: bool) -> list[dict[str, str]]:
    """Genera una fila por efector de referencia, o una fila de estado."""
    tf = candidate.gene
    if not match.norms:
        if not emit_unmapped:
            return []
        # Sin TF de referencia no hay una identidad que transferir: no se
        # publica el pident local como si fuera identidad contra PRODORIC.
        row = _base_row(genome, tf, {}, "not_checked")
        row["evidence"] = ";".join([
            "match=none",
            "diamond=not_run",
            f"local_gene={tf}",
            "identity_not_applicable_without_reference",
        ])
        return [row]

    rows: list[dict[str, str]] = []
    for norm in match.norms:
        display = reference.display.get(norm, norm)
        refs = reference.by_name.get(norm, [])
        if not refs:
            organisms = sorted(reference.known.get(norm, {}))
            row = _base_row(genome, tf, alignment, "no_data")
            row.update({
                "reference_tf": display,
                "organism": ";".join(organisms),
                "source_taxon": ";".join(organisms),
                "source": "PRODORIC",
                "sources": "PRODORIC",
                "n_sources": "1",
                "evidence": ";".join([
                    f"match={match.tier}",
                    f"local_gene={tf}",
                    f"reference_tf={display}",
                    "reference_has_no_effector",
                ] + _alignment_evidence(alignment)),
                "_match_tier": match.tier,
            })
            rows.append(row)
            continue

        for ref in refs:
            row = _base_row(genome, tf, alignment, "transferred")
            row.update({
                "reference_tf": ref.tf,
                "organism": ref.organism,
                "source_taxon": ref.organism,
                "effector": ref.effector,
                "effector_type": ref.effector_type,
                "ion": ref.ion,
                "condition": ref.condition,
                "sign": ref.sign,
                "source": ref.source,
                "pmid": ref.pmid,
                "sources": ref.source,
                "n_sources": "1",
            })
            evidence = [
                f"match={match.tier}",
                f"local_gene={tf}",
                f"reference_tf={ref.tf}",
                ref.evidence,
            ] + _alignment_evidence(alignment)
            status = "transferred"
            if _below(alignment.get("identity", ""), min_identity):
                status = "not_checked"
                evidence.append(
                    f"identity_below_min={alignment['identity']}"
                    f"<{min_identity:g}")
            if _below(alignment.get("coverage", ""), min_coverage):
                status = "not_checked"
                evidence.append(
                    f"coverage_below_min={alignment['coverage']}"
                    f"<{min_coverage:g}")
            row["status"] = status
            row["evidence"] = ";".join(part for part in evidence if part)
            row["_match_tier"] = match.tier
            rows.append(row)
    return rows


def _sort_key(row: Mapping[str, str]) -> tuple[str, ...]:
    return (
        normalize_key(row.get("tf", "")),
        normalize_key(row.get("reference_tf", "")),
        normalize_key(row.get("organism", "")),
        normalize_key(row.get("effector", "")),
        normalize_key(row.get("condition", "")),
        row.get("status", ""),
    )


def dedupe(rows: Iterable[dict[str, str]]) -> list[dict[str, str]]:
    """Deduplica por local TF + referencia + organismo + efector + condición.

    Si dos filas de la referencia discrepan en el signo, se conserva el
    conflicto y el signo queda vacío.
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
        signs = {row.get("sign", "") for row in group if row.get("sign")}
        sources = sorted({row.get("source", "") for row in group
                          if row.get("source")})
        conflicts: list[str] = []
        sign = representative.get("sign", "")
        if {"+", "-"} <= signs:
            conflicts.append("sign:+|-")
            sign = ""
        pmids: list[str] = []
        for row in group:
            pmids.extend(p for p in row.get("pmid", "").split(";") if p)
        evidence = " | ".join(dict.fromkeys(
            row.get("evidence", "") for row in group if row.get("evidence")))
        out = dict(representative)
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


def _counter_dict(counter: Counter) -> dict[str, int]:
    return {str(key): int(value) for key, value in sorted(counter.items())}


def tf_candidates_path(data_root: Path, genome: str) -> Path:
    return Path(data_root) / TF_CANDIDATES_DIR / genome / "tf_candidates.tsv"


def genes_path(data_root: Path, genome: str) -> Path:
    return Path(data_root) / GENES_PATH / genome / "genes.tsv"


def available_genomes(data_root: Path) -> list[str]:
    """Genomas con ``tf_candidates.tsv`` disponible."""
    root = Path(data_root) / TF_CANDIDATES_DIR
    if not root.is_dir():
        return []
    return sorted(path.parent.name for path in root.glob("*/tf_candidates.tsv"))


# ---------------------------------------------------------------------------
# Ejecución
# ---------------------------------------------------------------------------
def _config(config: Mapping[str, Any] | None) -> dict[str, Any]:
    values = dict(config or {})
    return {
        "include_non_candidates": bool(
            values.get("include_non_candidates", False)),
        "match_description": bool(values.get("match_description", True)),
        "source_organism": str(values.get("source_organism", "") or ""),
        "min_identity": float(values.get("min_identity", 0.0) or 0.0),
        "min_coverage": float(values.get("min_coverage", 0.0) or 0.0),
        "emit_unmapped": bool(values.get("emit_unmapped", True)),
        "parse_ions": bool(values.get("parse_ions", True)),
    }


def build_for_genome(data_root: Path, genome: str, out_dir: Path,
                     config: Mapping[str, Any] | None = None
                     ) -> dict[str, Any]:
    """Construye la tabla de ortología y el resumen de un genoma."""
    data_root = Path(data_root)
    out_dir = Path(out_dir)
    genome = safe_genome(genome)
    cfg = _config(config)
    if not 0.0 <= cfg["min_identity"] <= 100.0:
        raise ValueError("min_identity debe estar entre 0 y 100.")
    if not 0.0 <= cfg["min_coverage"] <= 1.0:
        raise ValueError("min_coverage debe estar entre 0 y 1.")

    reference_path = data_root / PRODORIC_PATH
    reference = load_reference(
        reference_path,
        source_organism=cfg["source_organism"],
        parse_ions=cfg["parse_ions"],
    )
    candidates_path = tf_candidates_path(data_root, genome)
    if not candidates_path.exists():
        raise FileNotFoundError(
            f"Falta {candidates_path.as_posix()} para el genoma {genome}.")
    candidates, candidate_stats = candidate_rows(
        candidates_path,
        include_non_candidates=cfg["include_non_candidates"],
    )
    genes_file = genes_path(data_root, genome)
    genes = load_genes(genes_file)

    warnings: list[str] = []
    if not genes_file.exists():
        warnings.append(
            f"Sin {genes_file.as_posix()}: solo se mapea por nombre/familia; "
            "no hay alias ni descripción de producto.")
    if not reference.by_name:
        warnings.append(
            "La referencia no tiene efectores: todas las filas quedan "
            "not_checked o no_data.")

    rows: list[dict[str, str]] = []
    match_tiers: Counter = Counter()
    tiers_by_tf: dict[str, str] = {}
    alignment_rows = 0
    for candidate in candidates:
        alignment = alignment_fields(candidate.row)
        if alignment["identity"] or alignment["coverage"] or alignment["evalue"]:
            alignment_rows += 1
        match = match_candidate(
            candidate, reference, genes,
            match_description=cfg["match_description"],
        )
        if match.tier:
            tiers_by_tf[normalize_name(candidate.gene)] = match.tier
        built = _rows_for_candidate(
            genome, candidate, reference, match, alignment,
            min_identity=cfg["min_identity"],
            min_coverage=cfg["min_coverage"],
            emit_unmapped=cfg["emit_unmapped"],
        )
        for row in built:
            if row.get("_match_tier"):
                match_tiers[row["_match_tier"]] += 1
        rows.extend(built)

    rows = dedupe(rows)
    status_counts = Counter(row["status"] for row in rows)
    n_transferred = status_counts.get("transferred", 0)
    n_not_checked = status_counts.get("not_checked", 0)
    n_no_data = status_counts.get("no_data", 0)
    mapped_tfs = {normalize_name(row["tf"]) for row in rows
                  if row.get("reference_tf")}
    all_tfs = {normalize_name(row["tf"]) for row in rows}
    multi_organism = 0
    by_tf_organisms: dict[str, set[str]] = {}
    for row in rows:
        if row.get("organism"):
            by_tf_organisms.setdefault(normalize_name(row["tf"]), set()).update(
                part for part in row["organism"].split(";") if part)
    multi_organism = sum(1 for organisms in by_tf_organisms.values()
                         if len(organisms) > 1)

    weak_tiers = match_tiers.get("family", 0) + match_tiers.get("description", 0)
    if n_not_checked:
        warnings.append(
            f"{n_not_checked} fila(s) not_checked: sin mapeo o sin superar "
            "el umbral. No es ausencia de efector.")
    if n_no_data:
        warnings.append(
            f"{n_no_data} fila(s) no_data: el TF de referencia existe pero "
            "no tiene efectores.")
    if weak_tiers:
        warnings.append(
            f"{weak_tiers} fila(s) por familia/descripción: coincidencia "
            "débil, no identidad de ortología.")
    if multi_organism:
        warnings.append(
            f"{multi_organism} TF local(es) mapean a más de un organismo de "
            "referencia; revisar antes de transferir.")
    if not candidates:
        warnings.append(
            "No hay candidatos TF para este genoma; la tabla queda vacía.")
    if alignment_rows == 0:
        warnings.append(
            "tf_candidates.tsv no trae identity/coverage/evalue: esas "
            "columnas quedan vacías y DIAMOND no se ejecuta.")
    warnings.extend(RULES)

    metrics = {
        "n_input_rows": candidate_stats["n_input_rows"],
        "n_candidates": candidate_stats["n_candidates"],
        "n_skipped_without_name": candidate_stats["n_skipped_without_name"],
        "n_local_tfs": len(all_tfs),
        "n_mapped_tfs": len(mapped_tfs),
        "n_unmapped_tfs": len(all_tfs - mapped_tfs),
        "n_rows": len(rows),
        "n_transferred": n_transferred,
        "n_not_checked": n_not_checked,
        "n_no_data": n_no_data,
        "n_with_identity": sum(1 for row in rows if row["identity"]),
        "n_with_coverage": sum(1 for row in rows if row["coverage"]),
        "n_with_evalue": sum(1 for row in rows if row["evalue"]),
        "n_reference_rows": len(reference.rows),
        "n_reference_effector_rows": sum(
            1 for row in reference.rows if row.effector),
        "n_reference_tfs": len(reference.known),
        "n_source_organisms": len({row.organism for row in reference.rows}),
        "n_multi_organism_tfs": multi_organism,
        "match_tiers": _counter_dict(match_tiers),
        "tiers_by_tf": _counter_dict(Counter(tiers_by_tf.values())),
        "n_by_status": _counter_dict(status_counts),
        "n_by_organism": _counter_dict(
            Counter(row["organism"] for row in rows if row["organism"])),
    }

    tsv_path = out_dir / "tf_effector_orthology.tsv"
    summary_path = out_dir / "summary.json"
    write_tsv(tsv_path, rows)

    summary: dict[str, Any] = {
        "module": MODULE_ID,
        "genome": genome,
        "claim_level": CLAIM_LEVEL,
        "statuses": list(STATUSES),
        "is_local_curation": False,
        "diamond_used": False,
        "inputs": {
            "tf_candidates": str(candidates_path),
            "tf_candidates_present": candidates_path.exists(),
            "prodoric": str(reference_path),
            "prodoric_present": reference_path.exists(),
            "genes": str(genes_file),
            "genes_present": genes_file.exists(),
        },
        "parameters": {
            **cfg,
            "mapping_order": ["name", "alias", "family", "description"],
            "diamond_executed": False,
        },
        "outputs": {
            "tsv": str(tsv_path),
            "summary": str(summary_path),
        },
        "columns": list(CANONICAL_COLUMNS),
        "metrics": metrics,
        "counts": metrics,
        "warnings": list(dict.fromkeys(warnings)),
        "rules": list(RULES),
        "limitations": [
            "No es curación local: es una transferencia por ortología.",
            "Un ortólogo no garantiza la misma función ni el mismo efector.",
            "No se ejecuta DIAMOND; sin identity/coverage en tf_candidates "
            "esas columnas quedan vacías.",
            "El mapeo por familia o descripción es más débil que el nombre "
            "exacto y se marca en evidence.",
            "No hay gold universal de TF→efector; el benchmark es "
            "partial/no_gold.",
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
    """Estado: PRODORIC y al menos un ``tf_candidates.tsv``."""
    root = Path(data_root)
    reference = root / PRODORIC_PATH
    genomes = available_genomes(root)
    reasons: list[str] = []
    if not reference.exists():
        reasons.append(f"Falta {PRODORIC_PATH.as_posix()}.")
    if not genomes:
        reasons.append(
            "Falta data/tf_candidates/<genoma>/tf_candidates.tsv.")
    detail = {
        "prodoric": str(reference),
        "prodoric_present": reference.exists(),
        "n_genomes": len(genomes),
        "genomes": genomes[:10],
    }
    return ModuleStatus(not reasons, tuple(reasons), detail=detail)


@credit("SRC:prodoric", role="efectores curados")
@credit("SRC:hmmer", "SRC:pfam", "SRC:diamond", "SRC:uniprot", role="dominios y homología")
def run_fn(ctx: RunContext, genome: Any = None) -> ModuleResult:
    """Transfiere efectores curados al genoma consultado."""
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
            "tf_effector_orthology": tsv,
            "summary": summary_path,
            "summary_json": summary_path,
        },
        metrics=result["metrics"],
        warnings=list(result["summary"]["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba rápida, sin red, sin DIAMOND y sin datos del proyecto."""
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp) / "data"
        reference = root / PRODORIC_PATH
        reference.parent.mkdir(parents=True, exist_ok=True)
        reference.write_text(
            "source\torganism\ttf\tmx\teffector_type\teffector\tcondition\t"
            "regulation\tprotein\treferences\n"
            "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t1;2\n"
            "PRODORIC\tEscherichia coli\tNhaR\t5\tmetabolite\tNa+\t\t"
            "activated\t\t3\n",
            encoding="utf-8")
        candidates = root / TF_CANDIDATES_DIR / "g1" / "tf_candidates.tsv"
        candidates.parent.mkdir(parents=True, exist_ok=True)
        candidates.write_text(
            "genome\tprotein_id\tgene\ttf_candidate\tstatus\t"
            "diamond_tf\tdiamond_pident\ttf_family\texternal_tf\n"
            "g1\tp1\tfnr\tyes\tcandidate\tyes\t91.5\tother\tyes\n"
            "g1\tp2\tzzzZ\tyes\tcandidate\tno\t\tother\tyes\n",
            encoding="utf-8")
        result = build_for_genome(root, "g1", Path(tmp) / "out" / "g1")
        rows = result["rows"]
        assert len(rows) == 2, rows
        transferred = [row for row in rows if row["status"] == "transferred"]
        assert len(transferred) == 1, rows
        assert transferred[0]["reference_tf"] == "Fnr"
        assert transferred[0]["identity"] == "91.5"
        assert transferred[0]["coverage"] == ""
        assert transferred[0]["claim_level"] == CLAIM_LEVEL
        assert any(row["status"] == "not_checked" for row in rows)
        assert result["summary"]["diamond_used"] is False
        assert Path(result["tsv"]).exists()
        assert Path(result["summary_path"]).exists()
    assert normalize_name(" NhaR ") == "nhar"
    assert ion_from_text("Zn<SUP>2+</SUP>") == "Zn2+"
    assert sign_from_regulation("activated") == "+"
    assert safe_genome("g1") == "g1"
    return ("effector_orthology OK: mapeo por nombre, identity disponible, "
            "not_checked y TSV canónico sin DIAMOND")


MODULE = Module(
    id=MODULE_ID,
    name="Efectores TF por ortología",
    summary="Mapea TF del genoma a TF curados de PRODORIC por nombre, alias, "
            "familia o descripción; hipótesis de ortología, no curación local.",
    order=38,
    category="regulación",
    scope="reference_species",
    modes=("species",),
    version="0.1.0",
    docs="modules/effector_orthology/README.md",
    input_kind="genome",
    run_label="Transferir efectores por ortología",
    options=(
        Option("include_non_candidates", "Incluir no candidatos", "bool",
               False,
               help="Incluye proteínas con tf_candidate=no. Por defecto solo "
                    "se mapean candidatos."),
        Option("match_description", "Mapear por descripción", "bool", True,
               help="Permite el nivel más débil: nombre de TF dentro del "
                    "producto/descripción. Se marca match=description."),
        Option("source_organism", "Organismo de referencia", "text", "",
               help="Filtra PRODORIC por subcadena de organismo (vacío = "
                    "todos). No inventa el organismo del genoma."),
        Option("min_identity", "Identidad mínima", "float", 0.0,
               help="Si tf_candidates trae identidad y queda por debajo, la "
                    "fila se marca not_checked.",
               min=0.0, max=100.0, step=1.0, unit="%"),
        Option("min_coverage", "Cobertura mínima", "float", 0.0,
               help="Si tf_candidates trae cobertura y queda por debajo, la "
                    "fila se marca not_checked.",
               min=0.0, max=1.0, step=0.05),
        Option("emit_unmapped", "Emitir TF sin mapeo", "bool", True,
               help="Publica una fila not_checked por TF sin referencia; si "
                    "se desactiva, no aparece."),
    ),
    consumes=("tf_candidates", "prodoric_effectors"),
    produces=("tf_effector_orthology",),
    deliverable="tf_effector_orthology",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "segundos: no ejecuta DIAMOND; solo cruza tablas",
)

__all__ = [
    "CANONICAL_COLUMNS", "CLAIM_LEVEL", "COLUMNS", "COVERAGE_COLUMNS",
    "EVALUE_COLUMNS", "GENES_PATH", "GENERIC_FAMILIES", "IDENTITY_COLUMNS",
    "MODULE", "MODULE_ID", "Match", "PRODORIC_PATH", "RULES", "Reference",
    "ReferenceEffector", "STATUSES", "TF_CANDIDATES_DIR", "alignment_fields",
    "available_genomes", "build_for_genome", "candidate_rows", "clean_markup",
    "dedupe", "genes_path", "ion_from_text", "load_genes", "load_reference",
    "match_candidate", "normalize_key", "normalize_name", "pmid_tokens",
    "run_fn", "safe_genome", "selftest_fn", "sign_from_regulation",
    "status_fn", "tf_candidates_path", "write_tsv",
]
