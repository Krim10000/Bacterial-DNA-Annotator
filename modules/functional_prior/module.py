"""Prior funcional de factores de transcripción.

Deriva, desde anotación funcional/proteína **ya disponible en disco**, un prior
revisable por TF:

  * ``role``: repressor, activator, dual, sigma o unknown.
  * ``effector``: metabolito/ion/condición que la anotación menciona.
  * ``condition``: contexto ambiental (anaerobio, daño en ADN, hierro...).
  * ``sign_target`` y ``sign_effector``: signos separados, nunca el mismo
    campo.

El módulo es deliberadamente conservador:

- No lee ``data/cases``, verdades de referencia, RegulonDB/PRODORIC ni
  regulones documentados. No usa red.
- No crea una relación TF→gen diana: eso sigue siendo competencia de
  ``regulon``/``control_loops``.
- ``role`` solo se infiere de texto (producto, descripción funcional, GO,
  familia). Si el texto no lo dice, queda ``unknown``.
- ``effector`` solo se emite si el texto menciona uno de los términos del
  diccionario explícito de este módulo (o una unión GO). El diccionario no es
  una lista exhaustiva de metabolitos y no pretende serlo.
- ``sign_effector`` solo se calcula cuando rol y clase del efector permiten una
  regla explícita. Si no, queda ``unknown``. El signo del efector **no** se
  copia del signo de la diana.

La salida es un *prior*, no una demostración: ``claim_level=functional_prior``
y ``status=candidate|not_checked``.
"""
from __future__ import annotations

import csv
import io
import json
import re
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "functional_prior"
VERSION = "1.0.0"
CLAIM_LEVEL = "functional_prior"

#: Contrato exacto de la tabla, en este orden.
COLUMNS: tuple[str, ...] = (
    "genome", "tf", "role", "effector", "effector_type", "condition",
    "sign_target", "sign_effector", "evidence", "claim_level", "status",
)

ROLES: tuple[str, ...] = ("repressor", "activator", "dual", "sigma", "unknown")
STATUSES: tuple[str, ...] = ("candidate", "not_checked")
SIGNS: tuple[str, ...] = ("+", "-", "unknown")

#: Estados/marcadores de candidato en ``tf_candidates.tsv``.
TRUE_VALUES = frozenset({"yes", "true", "1", "si", "sí", "candidate",
                         "candidato"})
FALSE_VALUES = frozenset({"no", "false", "0", "not_candidate"})
UNKNOWN_VALUES = frozenset({"unknown", "?", "", "na", "n/a"})

#: Genes que el proyecto necesita como accesorios del lazo SOS. No son TF
#: canónicos; se incluyen solo si la opción está activa y se marcan como tales.
SOS_ACCESSORY_GENES = frozenset({"reca", "lexa"})

_GENOME_RE = re.compile(r"^[A-Za-z0-9_.-]+$")


# ---------------------------------------------------------------------------
# Diccionario explícito de efectores
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class EffectorTerm:
    """Un efector reconocido léxicamente.

    ``effect`` es la clase funcional usada para el signo:

    - ``corepressor``: aumenta la actividad represora (TrpR + triptófano).
    - ``inducer``: aumenta la actividad activadora o alivia la represión.
    - ``coactivator``: cofactor que activa al TF (cAMP + CRP).
    - ``inhibitor``: disminuye la actividad del TF (O2 + FNR).
    - ``ligand``: se une, pero el texto no basta para decidir el signo.
    """

    name: str
    kind: str
    effect: str
    aliases: tuple[str, ...]


#: Diccionario pequeño, explícito y documentado. No es una base de datos de
#: ligandos: solo cubre términos que aparecen con frecuencia en anotaciones
#: bacterianas y que el proyecto usa en sus ejemplos (TrpR, AraC, CRP, Fur,
#: FNR). Ampliarlo exige añadir la entrada, su tipo y su clase de efecto aquí
#: y en ``docs/FUNCTIONAL_PRIOR.md``.
EFFECTOR_TERMS: tuple[EffectorTerm, ...] = (
    # Aminoácidos y azúcares
    EffectorTerm("tryptophan", "metabolite", "corepressor",
                 ("tryptophan", "l-tryptophan")),
    EffectorTerm("arabinose", "metabolite", "inducer",
                 ("arabinose", "l-arabinose")),
    EffectorTerm("lactose", "metabolite", "inducer",
                 ("lactose", "allolactose")),
    EffectorTerm("maltose", "metabolite", "inducer",
                 ("maltose", "maltotriose")),
    EffectorTerm("rhamnose", "metabolite", "inducer",
                 ("rhamnose", "l-rhamnose")),
    EffectorTerm("xylose", "metabolite", "inducer",
                 ("xylose", "d-xylose")),
    EffectorTerm("galactose", "metabolite", "inducer",
                 ("galactose", "d-galactose")),
    EffectorTerm("glucose", "metabolite", "ligand", ("glucose",)),
    EffectorTerm("leucine", "metabolite", "ligand", ("leucine",)),
    EffectorTerm("arginine", "metabolite", "ligand", ("arginine",)),
    EffectorTerm("cysteine", "metabolite", "ligand", ("cysteine",)),
    # Señalización y cofactores
    EffectorTerm("cAMP", "small_molecule", "coactivator",
                 ("camp", "cyclic amp", "3',5'-cyclic amp")),
    EffectorTerm("c-di-GMP", "small_molecule", "ligand",
                 ("c-di-gmp", "cyclic di-gmp")),
    EffectorTerm("heme", "cofactor", "ligand", ("heme",)),
    EffectorTerm("biotin", "cofactor", "ligand", ("biotin",)),
    EffectorTerm("thiamine", "cofactor", "ligand",
                 ("thiamine", "thiamin")),
    EffectorTerm("FAD", "cofactor", "ligand", ("fad", "fadh2")),
    EffectorTerm("NAD", "cofactor", "ligand", ("nad+", "nadh")),
    EffectorTerm("pyridoxal phosphate", "cofactor", "ligand",
                 ("pyridoxal phosphate", "plp")),
    EffectorTerm("S-adenosylmethionine", "cofactor", "ligand",
                 ("s-adenosylmethionine",)),
    # Iones y aceptores de electrones
    EffectorTerm("iron", "ion", "corepressor",
                 ("iron", "ferric", "ferrous")),
    EffectorTerm("zinc", "ion", "ligand", ("zinc",)),
    EffectorTerm("copper", "ion", "ligand", ("copper",)),
    EffectorTerm("nickel", "ion", "ligand", ("nickel",)),
    EffectorTerm("manganese", "ion", "ligand", ("manganese",)),
    EffectorTerm("magnesium", "ion", "ligand", ("magnesium",)),
    EffectorTerm("calcium", "ion", "ligand", ("calcium",)),
    EffectorTerm("nitrate", "ion", "inducer", ("nitrate",)),
    EffectorTerm("nitrite", "ion", "inducer", ("nitrite",)),
    # Redox / estrés
    EffectorTerm("oxygen", "condition", "inhibitor", ("oxygen", "o2")),
    EffectorTerm("nitric oxide", "small_molecule", "ligand",
                 ("nitric oxide",)),
    EffectorTerm("hydrogen peroxide", "small_molecule", "ligand",
                 ("hydrogen peroxide", "h2o2")),
    # Ácidos orgánicos
    EffectorTerm("citrate", "metabolite", "ligand", ("citrate",)),
    EffectorTerm("fumarate", "metabolite", "ligand", ("fumarate",)),
    EffectorTerm("succinate", "metabolite", "ligand", ("succinate",)),
    EffectorTerm("malate", "metabolite", "ligand", ("malate",)),
    EffectorTerm("pyruvate", "metabolite", "ligand", ("pyruvate",)),
    EffectorTerm("acetate", "metabolite", "ligand", ("acetate",)),
    # Purinas
    EffectorTerm("purine", "metabolite", "ligand", ("purine",)),
)


@dataclass(frozen=True)
class ConditionTerm:
    """Condición ambiental reconocida léxicamente."""

    name: str
    aliases: tuple[str, ...]


#: Condiciones que el módulo reconoce. No intenta interpretar cualquier frase:
#: solo estas etiquetas. ``condition`` puede quedar vacío aunque haya efector.
CONDITION_TERMS: tuple[ConditionTerm, ...] = (
    ConditionTerm("DNA damage/SOS", (
        "dna damage", "dna repair", "recombination", "recombinase",
        "sos response", "sos", "ssdna", "single-stranded dna")),
    ConditionTerm("anaerobic", ("anaerobic", "anaerobiosis",
                                "anaerobically")),
    ConditionTerm("aerobic", ("aerobic", "aerobiosis")),
    ConditionTerm("oxygen", ("oxygen",)),
    ConditionTerm("iron availability", ("iron", "ferric", "ferrous")),
    ConditionTerm("nitrate", ("nitrate",)),
    ConditionTerm("nitrite", ("nitrite",)),
    ConditionTerm("heat shock", ("heat shock", "heat-shock")),
    ConditionTerm("oxidative stress", ("oxidative stress", "superoxide")),
    ConditionTerm("osmotic stress", ("osmotic",)),
    ConditionTerm("stationary phase", ("stationary phase",
                                       "stationary-phase")),
    ConditionTerm("starvation", ("starvation", "starved")),
    ConditionTerm("acid stress", ("acid stress", "low ph")),
    ConditionTerm("temperature", ("temperature",)),
    ConditionTerm("nitrogen limitation", ("nitrogen limitation",
                                          "nitrogen-limited")),
    ConditionTerm("phosphate limitation", ("phosphate limitation",
                                           "phosphate-limited")),
    ConditionTerm("carbon limitation", ("carbon limitation",
                                        "carbon-limited")),
)


def _word_pattern(alias: str) -> re.Pattern[str]:
    """Patrón de palabra completa; el texto se compara en minúsculas."""
    return re.compile(r"(?<![a-z0-9])" + re.escape(alias.casefold()) +
                      r"(?![a-z0-9])")


_EFFECTOR_PATTERNS = tuple(
    (term, tuple((alias, _word_pattern(alias)) for alias in term.aliases))
    for term in EFFECTOR_TERMS
)
_CONDITION_PATTERNS = tuple(
    (term, tuple(_word_pattern(alias) for alias in term.aliases))
    for term in CONDITION_TERMS
)


# ---------------------------------------------------------------------------
# Utilidades pequeñas
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    return str(value or "").strip()


def _first(row: Mapping[str, Any] | None, *keys: str) -> str:
    if not row:
        return ""
    for key in keys:
        value = _text(row.get(key))
        if value:
            return value
    return ""


def _fold(value: Any) -> str:
    return re.sub(r"\s+", " ", _text(value)).casefold()


def _short(value: Any, limit: int = 180) -> str:
    text = re.sub(r"\s+", " ", _text(value))
    return text[:limit] + ("..." if len(text) > limit else "")


def _as_float(value: Any, default: float = 0.0) -> float:
    try:
        return float(_text(value))
    except (TypeError, ValueError):
        return default


def _unique(values: Iterable[Any]) -> list[str]:
    return sorted({_text(v) for v in values if _text(v)})


def _join(values: Iterable[Any], sep: str = ";") -> str:
    return sep.join(_unique(values))


def _rel(path: Path, root: Path) -> str:
    try:
        return path.relative_to(root).as_posix()
    except ValueError:
        return str(path)


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV con encabezado; devuelve filas no vacías."""
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return [row for row in csv.DictReader(fh, delimiter="\t")
                if any(_text(v) for v in row.values())]


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              columns: Sequence[str] = COLUMNS) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


# ---------------------------------------------------------------------------
# Anotación funcional (functional.tsv / diamond_swissprot.tsv)
# ---------------------------------------------------------------------------
_QID_KEYS = ("qseqid", "query", "protein_id", "gene_id", "orf_id", "qid",
             "gene", "gene_name", "locus_tag", "name", "protein", "orf")
_DESC_KEYS = ("stitle", "description", "product", "subject_description",
              "desc", "annotation", "protein_product", "protein_name",
              "function")
_ACC_KEYS = ("sseqid", "subject", "acc", "accession", "uniprot")
_EVIDENCE_KEYS = ("evalue", "e_value")
_SCORE_KEYS = ("bitscore", "score", "bits")


def _clean_description(value: Any) -> str:
    text = re.sub(r"\s+", " ", _text(value))
    if not text:
        return ""
    # DIAMOND/Swiss-Prot: "sp|P0A9E1|ARAC_ECO57 Arabinose ... OS=..."
    text = re.split(r"\s+(?:OS|OX|GN|PE|SV)=", text)[0].strip()
    first = text.split(" ", 1)
    if first and first[0].startswith(("sp|", "tr|")):
        text = first[1] if len(first) > 1 else ""
    return text.strip()


def _parse_subject(value: Any) -> tuple[str, str]:
    """Devuelve (accesión, entrada) desde ``sp|ACC|ENTRY``."""
    text = _text(value)
    parts = text.split("|")
    if len(parts) >= 3 and parts[0] in {"sp", "tr"}:
        return parts[1], parts[2]
    return text, ""


def _annotation_entry(qid: str, desc: str, subject: str = "",
                      evalue: str = "", bitscore: str = "") -> dict[str, Any]:
    acc, entry = _parse_subject(subject)
    clean = _clean_description(desc)
    gene = ""
    match = re.search(r"\bGN=(\S+)", _text(desc))
    if match:
        gene = match.group(1)
    return {
        "qid": qid,
        "desc": clean,
        "raw_desc": _text(desc),
        "acc": acc,
        "entry": entry,
        "gene_name": gene,
        "evalue": _text(evalue),
        "bitscore": _as_float(bitscore),
    }


def read_annotation_table(path: Path) -> tuple[dict[str, dict[str, Any]], int]:
    """Lee una tabla de anotación funcional con formato variable.

    Acepta:

    - DIAMOND/BLAST outfmt 6 sin encabezado (13 columnas; la última es la
      descripción);
    - un TSV con encabezado y columnas ``qseqid/query/protein_id/gene_id`` y
      ``stitle/description/product``;
    - tablas de 2+ columnas donde la primera es el identificador y la última la
      descripción.

    Devuelve ``({qseqid: entry}, n_filas)``. Si hay varias filas para el mismo
    qseqid, conserva la de mayor bitscore.
    """
    if not path.is_file():
        return {}, 0
    lines = path.read_text(encoding="utf-8-sig", errors="replace").splitlines()
    if not lines:
        return {}, 0

    header = [field.strip().casefold() for field in lines[0].split("\t")]
    has_header = (any(key in header for key in _QID_KEYS)
                  and any(key in header for key in _DESC_KEYS))
    entries: dict[str, dict[str, Any]] = {}
    n_rows = 0

    if has_header:
        def column(keys: Sequence[str]) -> str:
            for key in keys:
                if key in header:
                    return lines[0].split("\t")[header.index(key)].strip()
            return ""

        qid_col = column(_QID_KEYS)
        desc_col = column(_DESC_KEYS)
        acc_col = column(_ACC_KEYS)
        eval_col = column(_EVIDENCE_KEYS)
        score_col = column(_SCORE_KEYS)
        reader = csv.DictReader(io.StringIO("\n".join(lines)),
                                delimiter="\t")
        for row in reader:
            qid = _text(row.get(qid_col))
            desc = _text(row.get(desc_col))
            if not qid:
                continue
            n_rows += 1
            entry = _annotation_entry(
                qid, desc, _text(row.get(acc_col)),
                _text(row.get(eval_col)), _text(row.get(score_col)))
            previous = entries.get(qid)
            if previous is None or entry["bitscore"] > previous["bitscore"]:
                entries[qid] = entry
        return entries, n_rows

    for line in lines:
        if not line.strip():
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 2:
            continue
        qid = _text(fields[0])
        if not qid:
            continue
        n_rows += 1
        if len(fields) >= 13:
            subject, evalue, score, desc = (fields[1], fields[10],
                                            fields[11], fields[12])
        else:
            subject, evalue, score, desc = "", "", "0", fields[-1]
        entry = _annotation_entry(qid, desc, subject, evalue, score)
        previous = entries.get(qid)
        if previous is None or entry["bitscore"] > previous["bitscore"]:
            entries[qid] = entry
    return entries, n_rows


class AnnotationIndex:
    """Índice de anotaciones por qseqid, accesión y nombre de gen."""

    def __init__(self) -> None:
        self.by_qid: dict[str, dict[str, Any]] = {}
        self.by_acc: dict[str, dict[str, Any]] = {}
        self.by_gene: dict[str, dict[str, Any]] = {}
        self.sources: list[dict[str, Any]] = []

    def add(self, source: str, path: Path, entries: Mapping[str, dict[str, Any]],
            n_rows: int) -> None:
        self.sources.append({
            "source": source,
            "path": path.as_posix(),
            "n_rows": n_rows,
            "n_entries": len(entries),
        })
        for entry in entries.values():
            entry.setdefault("source", source)
            self.by_qid.setdefault(entry["qid"], entry)
            if entry["acc"]:
                self.by_acc.setdefault(entry["acc"], entry)
            if entry["gene_name"]:
                self.by_gene.setdefault(entry["gene_name"].casefold(), entry)

    def lookup(self, *keys: str) -> dict[str, Any] | None:
        for key in keys:
            key = _text(key)
            if key and key in self.by_qid:
                return self.by_qid[key]
        for key in keys:
            key = _text(key)
            if key and key in self.by_acc:
                return self.by_acc[key]
        for key in keys:
            key = _text(key)
            if key and key.casefold() in self.by_gene:
                return self.by_gene[key.casefold()]
        return None


# ---------------------------------------------------------------------------
# GO local
# ---------------------------------------------------------------------------
_GO_SPECS = (
    ("go_id", "go_name"),
    ("bp_go_id", "bp_go_name"),
    ("mf_go_id", "mf_go_name"),
)


def _go_paths(data_root: Path, genome: str) -> list[Path]:
    """Rutas de GO locales bajo ``data/labels/go_*/<genoma>``."""
    labels = data_root / "labels"
    if not labels.is_dir():
        return []
    out: list[Path] = []
    for child in sorted(labels.iterdir()):
        if not child.is_dir() or not child.name.startswith("go_"):
            continue
        folder = child / genome
        if not folder.is_dir():
            continue
        for name in ("gene_go.tsv", "gene_bp.tsv", "go_terms.tsv"):
            path = folder / name
            if path.is_file():
                out.append(path)
    return out


def _read_go(path: Path, genome: str
             ) -> tuple[list[tuple[dict[str, Any], Mapping[str, str]]], int]:
    """Devuelve ``[(entry, fila), ...]`` y el número de filas leídas."""
    rows = read_tsv(path)
    records: list[tuple[dict[str, Any], Mapping[str, str]]] = []
    for row in rows:
        row_genome = _first(row, "genome")
        if row_genome and row_genome != genome:
            continue
        seen: set[tuple[str, str]] = set()
        for id_key, name_key in _GO_SPECS:
            go_id = _first(row, id_key)
            go_name = _first(row, name_key)
            if not go_id or not go_name or (go_id, go_name) in seen:
                continue
            seen.add((go_id, go_name))
            records.append(({
                "go_id": go_id,
                "go_name": go_name,
                "aspect": _first(row, "aspect", "namespace"),
                "evidence": _first(row, "evidence", "evidence_class"),
                "source": path.name,
            }, row))
    return records, len(rows)


def _go_for(index: Mapping[str, list[dict[str, Any]]], *keys: str
            ) -> list[dict[str, Any]]:
    out: dict[tuple[str, str], dict[str, Any]] = {}
    for key in keys:
        for entry in index.get(_text(key), ()):
            out.setdefault((entry["go_id"], entry["go_name"]), entry)
    return list(out.values())


# ---------------------------------------------------------------------------
# TF externo, UniProt local y estructuras
# ---------------------------------------------------------------------------
def _external_paths(data_root: Path, genome: str) -> list[Path]:
    base = data_root / "tf_external"
    paths = [base / f"{genome}.tsv"]
    filtered = base / "predicTF_filtered" / f"{genome}.tsv"
    if filtered not in paths:
        paths.append(filtered)
    return [path for path in paths if path.is_file()]


def _read_external(paths: Sequence[Path]) -> tuple[dict[str, dict[str, str]], list[dict[str, Any]]]:
    by_protein: dict[str, dict[str, str]] = {}
    sources: list[dict[str, Any]] = []
    for path in paths:
        rows = read_tsv(path)
        sources.append({"path": path.as_posix(), "n_rows": len(rows)})
        for row in rows:
            pid = _first(row, "protein_id", "gene_id", "protein", "gene")
            if pid:
                by_protein.setdefault(pid, row)
    return by_protein, sources


def _uniprot_path(data_root: Path, acc: str) -> Path | None:
    if not acc:
        return None
    path = data_root / "sigma" / "mapping" / "uniprot" / f"{acc}.json"
    return path if path.is_file() else None


def _read_uniprot(path: Path) -> str:
    try:
        data = json.loads(path.read_text(encoding="utf-8", errors="replace"))
    except (OSError, ValueError, TypeError):
        return ""
    if not isinstance(data, dict):
        return ""
    parts: list[str] = []
    description = data.get("proteinDescription")
    if isinstance(description, dict):
        for key in ("recommendedName", "submissionNames"):
            value = description.get(key)
            if isinstance(value, dict):
                full = value.get("fullName")
                if isinstance(full, dict) and _text(full.get("value")):
                    parts.append(_text(full.get("value")))
            elif isinstance(value, list):
                for item in value:
                    if isinstance(item, dict):
                        full = item.get("fullName")
                        if isinstance(full, dict) and _text(full.get("value")):
                            parts.append(_text(full.get("value")))
    for keyword in data.get("keywords") or []:
        if isinstance(keyword, dict) and _text(keyword.get("name")):
            parts.append(_text(keyword.get("name")))
    for comment in data.get("comments") or []:
        if not isinstance(comment, dict):
            continue
        comment_type = _text(comment.get("commentType"))
        if comment_type not in {"FUNCTION", "COFACTOR", "REGULATION",
                                "INDUCTION", "SUBUNIT"}:
            continue
        for text in comment.get("texts") or []:
            if isinstance(text, dict) and _text(text.get("value")):
                parts.append(_text(text.get("value")))
        for cofactor in comment.get("cofactors") or []:
            if isinstance(cofactor, dict) and _text(cofactor.get("name")):
                parts.append(_text(cofactor.get("name")))
    return "; ".join(dict.fromkeys(part for part in parts if part))


# ---------------------------------------------------------------------------
# Rol, efector, condición y signos
# ---------------------------------------------------------------------------
_DUAL_RE = re.compile(r"\bdual\b|\bbifunctional\b|"
                      r"\brepressor\b[^.;]{0,40}\bactivator\b|"
                      r"\bactivator\b[^.;]{0,40}\brepressor\b", re.IGNORECASE)
_REPRESSOR_RE = re.compile(r"\brepressor\b|\brepressing\b|"
                           r"\bnegative regulator\b", re.IGNORECASE)
_ACTIVATOR_RE = re.compile(r"\bactivator\b|\bactivating\b|"
                           r"\bpositive regulator\b", re.IGNORECASE)
_SIGMA_RE = re.compile(
    r"\bsigma(?:\s*[-]?\s*(?:factor|54|70|38|32|28|24|e|f|h|s|d|k|n))?\b",
    re.IGNORECASE)
_SIGMA_REGULATOR_RE = re.compile(
    r"\b(?:anti[\s-]?sigma|sigma[\s-]?regulator|regulator of sigma|"
    r"sigma factor regulator)\b", re.IGNORECASE)


def _role_from_text(text: str) -> str:
    text = _text(text)
    if not text:
        return "unknown"
    if _DUAL_RE.search(text):
        return "dual"
    if _SIGMA_RE.search(text) and not _SIGMA_REGULATOR_RE.search(text):
        return "sigma"
    if _REPRESSOR_RE.search(text):
        return "repressor"
    if _ACTIVATOR_RE.search(text):
        return "activator"
    return "unknown"


def _role_from_go(entries: Iterable[Mapping[str, Any]]) -> str:
    negative = positive = sigma = False
    for entry in entries:
        name = _fold(entry.get("go_name"))
        if ("repressor activity" in name
                or "negative regulation of dna-templated transcription" in name
                or "negative regulation of transcription" in name):
            negative = True
        if ("activator activity" in name
                or "positive regulation of dna-templated transcription" in name
                or "positive regulation of transcription" in name):
            positive = True
        if "sigma factor activity" in name:
            sigma = True
    if negative and positive:
        return "dual"
    if negative:
        return "repressor"
    if positive:
        return "activator"
    if sigma:
        return "sigma"
    return "unknown"


def _role_from_family(family: str) -> str:
    text = re.sub(r"[_\-]+", " ", _fold(family))
    if not text:
        return "unknown"
    if "dual" in text:
        return "dual"
    if "sigma" in text and "sigma regulator" not in text and "anti sigma" not in text:
        return "sigma"
    if "repressor" in text:
        return "repressor"
    if "activator" in text:
        return "activator"
    return "unknown"


def _derive_role(texts: Sequence[tuple[str, str]],
                 go_entries: Sequence[Mapping[str, Any]],
                 family: str) -> tuple[str, str]:
    combined = " ; ".join(text for _, text in texts if _text(text))
    role = _role_from_text(combined)
    if role != "unknown":
        return role, "anotación"
    role = _role_from_go(go_entries)
    if role == "sigma" and _SIGMA_REGULATOR_RE.search(combined):
        role = "unknown"
    if role != "unknown":
        return role, "GO"
    role = _role_from_family(family)
    if role == "sigma" and _SIGMA_REGULATOR_RE.search(combined):
        role = "unknown"
    if role != "unknown":
        return role, "familia"
    return "unknown", "sin señal"


def _find_effectors(sources: Sequence[tuple[str, str]]
                    ) -> dict[str, dict[str, Any]]:
    found: dict[str, dict[str, Any]] = {}
    for source, text in sources:
        folded = _fold(text)
        if not folded:
            continue
        for term, patterns in _EFFECTOR_PATTERNS:
            for alias, pattern in patterns:
                if pattern.search(folded):
                    item = found.setdefault(term.name, {
                        "term": term, "sources": set(), "aliases": set()})
                    item["sources"].add(source)
                    item["aliases"].add(alias)
                    break
    return found


def _find_conditions(sources: Sequence[tuple[str, str]]) -> dict[str, set[str]]:
    found: dict[str, set[str]] = {}
    for source, text in sources:
        folded = _fold(text)
        if not folded:
            continue
        for term, patterns in _CONDITION_PATTERNS:
            if any(pattern.search(folded) for pattern in patterns):
                found.setdefault(term.name, set()).add(source)
    return found


def _sign_target(role: str) -> tuple[str, str]:
    if role == "repressor":
        return "-", "rol=repressor"
    if role == "activator":
        return "+", "rol=activator"
    if role == "sigma":
        return "+", "rol=sigma (dirección de la ARN polimerasa)"
    if role == "dual":
        return "unknown", "rol=dual: el texto no decide activación o represión"
    return "unknown", "rol=unknown"


def _sign_effector(role: str, effectors: Mapping[str, Mapping[str, Any]]
                   ) -> tuple[str, str]:
    if not effectors:
        return "unknown", "sin efector"
    if role not in {"repressor", "activator"}:
        return "unknown", f"rol={role} no permite un signo del efector"
    signs: list[str] = []
    classes: list[str] = []
    for name in sorted(effectors):
        term: EffectorTerm = effectors[name]["term"]
        classes.append(f"{name}:{term.effect}")
        if term.effect == "corepressor":
            signs.append("+" if role == "repressor" else "-")
        elif term.effect == "inducer":
            signs.append("-" if role == "repressor" else "+")
        elif term.effect == "coactivator":
            signs.append("+" if role == "activator" else "unknown")
        elif term.effect == "inhibitor":
            signs.append("-")
        else:
            signs.append("unknown")
    known = {sign for sign in signs if sign in {"+", "-"}}
    if len(known) == 1 and all(sign in {"+", "-"} for sign in signs):
        return known.pop(), "rol=" + role + "; clase=" + ";".join(classes)
    return "unknown", "clases=" + ";".join(classes)


# ---------------------------------------------------------------------------
# Índices de genes y selección de TF
# ---------------------------------------------------------------------------
def _gene_indexes(rows: Iterable[Mapping[str, str]]
                  ) -> dict[str, dict[str, Mapping[str, str]]]:
    by_id: dict[str, Mapping[str, str]] = {}
    by_name: dict[str, Mapping[str, str]] = {}
    by_locus: dict[str, Mapping[str, str]] = {}
    by_acc: dict[str, Mapping[str, str]] = {}
    for row in rows:
        gene_id = _first(row, "gene_id", "protein_id")
        gene_name = _first(row, "gene_name", "gene", "name")
        locus = _first(row, "locus_tag")
        acc = _first(row, "acc", "accession", "uniprot")
        if gene_id:
            by_id.setdefault(gene_id, row)
        if gene_name:
            by_name.setdefault(gene_name, row)
        if locus:
            by_locus.setdefault(locus, row)
        if acc:
            by_acc.setdefault(acc, row)
    return {"id": by_id, "name": by_name, "locus": by_locus, "acc": by_acc}


def _find_gene(tfc: Mapping[str, str],
               genes: Mapping[str, Mapping[str, Mapping[str, str]]]
               ) -> Mapping[str, str] | None:
    protein_id = _first(tfc, "protein_id", "gene_id")
    gene = _first(tfc, "gene", "gene_name")
    if protein_id and protein_id in genes["id"]:
        return genes["id"][protein_id]
    if gene and gene in genes["name"]:
        return genes["name"][gene]
    if gene and gene in genes["locus"]:
        return genes["locus"][gene]
    if gene and gene in genes["id"]:
        return genes["id"][gene]
    if protein_id and protein_id in genes["acc"]:
        return genes["acc"][protein_id]
    return None


def _is_candidate(tfc: Mapping[str, str], has_flag: bool) -> bool:
    if not has_flag:
        status = _fold(_first(tfc, "status"))
        if status in FALSE_VALUES or status == "not_candidate":
            return False
        return True
    value = _fold(_first(tfc, "tf_candidate", "is_tf"))
    if value in TRUE_VALUES or value in UNKNOWN_VALUES:
        return True
    if value in FALSE_VALUES:
        return False
    return bool(_first(tfc, "tf_family")) or \
        _fold(_first(tfc, "architecture")) in {"tf_like", "tf", "dna_binding"}


def _is_sos_accessory(tfc: Mapping[str, str],
                      gene: Mapping[str, str] | None) -> bool:
    names = {_fold(_first(tfc, "gene")),
             _fold(_first(tfc, "gene_name")),
             _fold(_first(tfc, "protein_id"))}
    if gene:
        names.add(_fold(_first(gene, "gene_name")))
        names.add(_fold(_first(gene, "gene_id")))
    if names & SOS_ACCESSORY_GENES:
        return True
    # Fallback solo si no hay nombre de gen: no se incluye, por ejemplo, a
    # RecX ("RecA inhibitor") por mencionar a RecA en su producto.
    if (_first(tfc, "gene") or _first(tfc, "gene_name")
            or (gene and _first(gene, "gene_name"))):
        return False
    product = " ".join(filter(None, (
        _first(gene, "product") if gene else "",
        _first(tfc, "product", "protein_product", "description"),
    )))
    return bool(re.match(r"^\s*(?:protein\s+)?(?:RecA|LexA)\b", product,
                         re.IGNORECASE))


def _tf_name(tfc: Mapping[str, str], gene: Mapping[str, str] | None) -> str:
    for value in (
        _first(gene, "gene_name") if gene else "",
        _first(tfc, "gene", "gene_name"),
        _first(gene, "locus_tag") if gene else "",
        _first(tfc, "protein_id"),
    ):
        if _text(value):
            return _text(value)
    return ""


# ---------------------------------------------------------------------------
# Construcción
# ---------------------------------------------------------------------------
def _empty_summary(genome: str) -> dict[str, Any]:
    return {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "claim_level": CLAIM_LEVEL,
        "no_cases": True,
        "no_ground_truth": True,
        "network": False,
        "inputs": {},
        "n_rows": 0,
        "n_tfs": 0,
        "n_sos_accessory": 0,
        "by_role": {},
        "by_status": {},
        "n_with_effector": 0,
        "n_with_condition": 0,
        "n_with_sign_target": 0,
        "n_with_sign_effector": 0,
        "by_effector": {},
        "dictionary": {
            "effectors": [
                {"name": term.name, "type": term.kind, "effect": term.effect}
                for term in EFFECTOR_TERMS
            ],
            "conditions": [term.name for term in CONDITION_TERMS],
            "note": "Diccionario léxico explícito; no es una base de ligandos.",
        },
        "warnings": [],
        "benchmark": {
            "status": "partial",
            "gold": False,
            "metric": "cobertura de rol/efector/condición; sin F1",
            "note": "No hay gold universal TF→efector; las filas son priors, no GT.",
        },
    }


def _build_evidence(*, role: str, role_source: str,
                    effectors: Mapping[str, Mapping[str, Any]],
                    conditions: Mapping[str, Iterable[str]],
                    sign_target: str, sign_target_reason: str,
                    sign_effector: str, sign_effector_reason: str,
                    text_sources: Sequence[tuple[str, str]],
                    go_entries: Sequence[Mapping[str, Any]],
                    external: Mapping[str, str] | None,
                    status: str, sos_accessory: bool) -> str:
    parts: list[str] = []
    for source, text in text_sources:
        if _text(text):
            parts.append(f"{source}={_short(text)}")
    if go_entries:
        bits = [f"{_text(e.get('go_id'))} {_short(e.get('go_name'), 80)}"
                for e in go_entries[:8]]
        parts.append("GO=" + " | ".join(bits))
    if external:
        family = _first(external, "tf_class", "family")
        score = _first(external, "score", "class_score")
        if family or score:
            parts.append("tf_external=" + ";".join(filter(None, (
                f"tf_class={family}" if family else "",
                f"score={score}" if score else "",
            ))))
    parts.append(f"role={role} ({role_source})")
    if effectors:
        names = sorted(effectors)
        parts.append("effector=" + ";".join(names))
        for name in names:
            term: EffectorTerm = effectors[name]["term"]
            sources = ",".join(sorted(effectors[name]["sources"]))
            parts.append(f"effector[{name}]={term.kind}/{term.effect};"
                         f"fuente={sources}")
    else:
        parts.append("effector=")
    if conditions:
        parts.append("condition=" + ";".join(sorted(conditions)))
    parts.append(f"sign_target={sign_target} ({sign_target_reason})")
    parts.append(f"sign_effector={sign_effector} ({sign_effector_reason})")
    if status == "candidate":
        parts.append("prior funcional revisable; no usa CASES/GT; "
                     "no demuestra regulación in vivo")
    else:
        parts.append("sin rol/efector/condición derivable; "
                     "not_checked no es ausencia")
    if sos_accessory:
        parts.append("accesorio SOS no-TF; no cierra el ciclo")
    return "; ".join(part for part in parts if part)


def build(data_root: Path | str, genome: str,
          out_root: Path | str | None = None, *,
          include_not_checked: bool = True,
          include_sos_accessory: bool = True,
          include_go_effectors: bool = True,
          include_uniprot: bool = True) -> dict[str, Any]:
    """Construye las filas y el resumen sin escribir en disco.

    ``data_root`` debe contener ``regulation/<genoma>/genes.tsv`` y
    ``tf_candidates/<genoma>/tf_candidates.tsv``. ``out_root`` se acepta por
    compatibilidad con el contrato de módulos, pero este módulo no lo usa para
    leer: todo su input es ``data/``.

    Devuelve ``{"rows": [...], "summary": {...}}``.
    """
    genome = _text(genome)
    if not genome:
        raise ValueError("Falta el genoma.")
    if not _GENOME_RE.match(genome) or ".." in genome:
        raise ValueError(f"Nombre de genoma no válido: {genome!r}")

    data_root = Path(data_root)
    genes_path = data_root / "regulation" / genome / "genes.tsv"
    tfc_path = data_root / "tf_candidates" / genome / "tf_candidates.tsv"
    if not tfc_path.is_file():
        raise FileNotFoundError(
            f"Falta {tfc_path}; ejecuta tf_candidates para {genome}.")

    genes_rows = read_tsv(genes_path)
    genes = _gene_indexes(genes_rows)
    tfc_rows = read_tsv(tfc_path)
    has_flag = bool(tfc_rows) and "tf_candidate" in tfc_rows[0]
    if not tfc_rows:
        raise FileNotFoundError(
            f"{tfc_path} está vacío; no hay candidatos para {genome}.")

    # Anotación funcional: functional.tsv primero; diamond_swissprot como
    # respaldo local cuando el pipeline base no dejó functional.tsv (K-12).
    annotations = AnnotationIndex()
    functional_sources: list[tuple[str, Path]] = []
    for label, path in (
        ("functional", data_root / "annotations_ab_initio" / genome /
         "functional.tsv"),
        ("functional", data_root / "regulation" / genome / "functional.tsv"),
        ("diamond_swissprot", data_root / "regulation" / genome /
         "diamond_swissprot.tsv"),
    ):
        if not path.is_file():
            continue
        entries, n_rows = read_annotation_table(path)
        if entries or n_rows:
            annotations.add(label, path, entries, n_rows)
            functional_sources.append((label, path))

    # GO local (opcional).
    go_index: dict[str, list[dict[str, Any]]] = {}
    go_sources: list[dict[str, Any]] = []
    for path in _go_paths(data_root, genome):
        records, n_rows = _read_go(path, genome)
        if not records and not n_rows:
            continue
        go_sources.append({"path": _rel(path, data_root), "n_rows": n_rows,
                           "n_entries": len(records)})
        for entry, row in records:
            for key in ("gene_id", "gene_name", "acc", "protein_id"):
                value = _text(row.get(key))
                if value:
                    go_index.setdefault(value, []).append(entry)

    # TF externo (opcional): solo aporta contexto/familia, no crea filas.
    external_paths = _external_paths(data_root, genome)
    external_by_protein, external_sources = _read_external(external_paths)

    # UniProt local (opcional): keywords/comentarios ya descargados.
    uniprot_dir = data_root / "sigma" / "mapping" / "uniprot"
    uniprot_files = (list(uniprot_dir.glob("*.json"))
                     if include_uniprot and uniprot_dir.is_dir() else [])
    uniprot_matched = 0

    # Estructuras locales: se detectan, no se interpretan.
    structures_dir = data_root / "structures" / "afdb" / genome
    n_structures = (len(list(structures_dir.glob("*.pdb")))
                    if structures_dir.is_dir() else 0)

    summary = _empty_summary(genome)
    summary["inputs"] = {
        "genes": {
            "path": _rel(genes_path, data_root),
            "present": genes_path.is_file(),
            "n_rows": len(genes_rows),
        },
        "tf_candidates": {
            "path": _rel(tfc_path, data_root),
            "present": True,
            "n_rows": len(tfc_rows),
            "n_candidates": sum(1 for row in tfc_rows
                                if _is_candidate(row, has_flag)),
        },
        "functional": [
            {
                "source": source["source"],
                "path": _rel(Path(source["path"]), data_root),
                "n_rows": source["n_rows"],
                "n_entries": source["n_entries"],
            }
            for source in annotations.sources
        ],
        "go": go_sources,
        "tf_external": [
            {
                "path": _rel(Path(source["path"]), data_root),
                "n_rows": source["n_rows"],
            }
            for source in external_sources
        ],
        "uniprot_keywords": {
            "path": _rel(uniprot_dir, data_root),
            "present": uniprot_dir.is_dir(),
            "n_files": len(uniprot_files),
            "n_matched": 0,
        },
        "structures": {
            "path": _rel(structures_dir, data_root),
            "present": structures_dir.is_dir(),
            "n_pdb": n_structures,
            "used": False,
        },
    }
    if not functional_sources:
        summary["warnings"].append(
            "Sin functional.tsv ni diamond_swissprot.tsv: el prior depende "
            "solo de product/familia/GO.")
    if not genes_rows:
        summary["warnings"].append(
            "Sin genes.tsv: el nombre/producto se toma de tf_candidates.")
    if not go_sources:
        summary["warnings"].append(
            "Sin tablas GO locales para este genoma.")

    rows_out: list[dict[str, str]] = []
    seen_tf: set[str] = set()
    n_selected = 0
    n_sos = 0

    for tfc in tfc_rows:
        gene = _find_gene(tfc, genes)
        selected = _is_candidate(tfc, has_flag)
        sos = include_sos_accessory and _is_sos_accessory(tfc, gene)
        if not selected and not sos:
            continue
        n_selected += 1
        if sos and not selected:
            n_sos += 1
        tf = _tf_name(tfc, gene)
        if not tf:
            continue
        key = tf.casefold()
        if key in seen_tf:
            continue
        seen_tf.add(key)

        gene_product = _first(gene, "product") if gene else ""
        tfc_product = _first(tfc, "product", "protein_product", "description")
        protein_id = _first(tfc, "protein_id", "gene_id")
        gene_id = _first(gene, "gene_id") if gene else ""
        locus = _first(gene, "locus_tag") if gene else ""
        acc = _first(gene, "acc", "accession") if gene else ""
        annotation = annotations.lookup(protein_id, gene_id, locus, tf, acc)
        annotation_desc = _text(annotation.get("desc")) if annotation else ""
        annotation_source = _text(annotation.get("source")) if annotation \
            else "functional"

        go_entries = _go_for(go_index, protein_id, gene_id, tf, acc)
        external = (external_by_protein.get(protein_id)
                    or external_by_protein.get(gene_id)
                    or external_by_protein.get(tf) or None)
        uniprot_text = ""
        if acc and uniprot_files:
            path = _uniprot_path(data_root, acc)
            if path is not None:
                uniprot_text = _read_uniprot(path)
                if uniprot_text:
                    uniprot_matched += 1

        text_sources: list[tuple[str, str]] = []
        if gene_product:
            text_sources.append(("genes.product", gene_product))
        if tfc_product and tfc_product != gene_product:
            text_sources.append(("tf_candidates.product", tfc_product))
        if annotation_desc:
            text_sources.append((annotation_source, annotation_desc))
        if uniprot_text:
            text_sources.append(("uniprot", uniprot_text))

        family = _first(tfc, "tf_family", "family")
        role, role_source = _derive_role(text_sources, go_entries, family)

        effector_sources = list(text_sources)
        if include_go_effectors:
            for entry in go_entries:
                go_name = _text(entry.get("go_name"))
                if re.search(r"\bbinding\b", go_name, re.IGNORECASE):
                    effector_sources.append(
                        (f"GO:{entry.get('go_id')}", go_name))
        effectors = _find_effectors(effector_sources)
        conditions = _find_conditions(
            list(text_sources) +
            [(f"GO:{entry.get('go_id')}", _text(entry.get("go_name")))
             for entry in go_entries])

        sign_target, sign_target_reason = _sign_target(role)
        sign_effector, sign_effector_reason = _sign_effector(role, effectors)
        status = "candidate" if (role != "unknown" or effectors or conditions) \
            else "not_checked"
        if status == "not_checked" and not include_not_checked:
            continue

        evidence = _build_evidence(
            role=role, role_source=role_source, effectors=effectors,
            conditions=conditions, sign_target=sign_target,
            sign_target_reason=sign_target_reason,
            sign_effector=sign_effector,
            sign_effector_reason=sign_effector_reason,
            text_sources=text_sources, go_entries=go_entries,
            external=external, status=status,
            sos_accessory=bool(sos and not selected))

        rows_out.append({
            "genome": genome,
            "tf": tf,
            "role": role,
            "effector": _join(sorted(effectors)),
            "effector_type": _join(
                effectors[name]["term"].kind for name in sorted(effectors)),
            "condition": _join(conditions),
            "sign_target": sign_target,
            "sign_effector": sign_effector,
            "evidence": evidence,
            "claim_level": CLAIM_LEVEL,
            "status": status,
        })

    rows_out.sort(key=lambda row: (row["tf"].casefold(), row["tf"]))
    summary["n_rows"] = len(rows_out)
    summary["n_tfs"] = len(rows_out)
    summary["n_sos_accessory"] = n_sos
    summary["n_selected"] = n_selected
    summary["by_role"] = _counts(row["role"] for row in rows_out)
    summary["by_status"] = _counts(row["status"] for row in rows_out)
    summary["by_effector"] = _counts(
        name for row in rows_out for name in row["effector"].split(";")
        if name)
    summary["n_with_effector"] = sum(1 for row in rows_out
                                     if row["effector"])
    summary["n_with_condition"] = sum(1 for row in rows_out
                                      if row["condition"])
    summary["n_with_sign_target"] = sum(1 for row in rows_out
                                        if row["sign_target"] in {"+", "-"})
    summary["n_with_sign_effector"] = sum(1 for row in rows_out
                                          if row["sign_effector"] in {"+", "-"})
    summary["inputs"]["uniprot_keywords"]["n_matched"] = uniprot_matched
    if summary["by_status"].get("not_checked"):
        summary["warnings"].append(
            f"{summary['by_status']['not_checked']} TF sin rol/efector/"
            "condición derivable; not_checked no es ausencia.")
    return {"rows": rows_out, "summary": summary}


def _counts(values: Iterable[Any]) -> dict[str, int]:
    out: dict[str, int] = {}
    for value in values:
        key = _text(value)
        out[key] = out.get(key, 0) + 1
    return dict(sorted(out.items()))


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    if not root.exists():
        return ModuleStatus(False, ("Falta data_root.",))
    tf_dir = root / "tf_candidates"
    reg_dir = root / "regulation"
    genomes = sorted(path.parent.name for path in tf_dir.glob(
        "*/tf_candidates.tsv")) if tf_dir.is_dir() else []
    detail = {
        "tf_candidates_dir": tf_dir.is_dir(),
        "regulation_dir": reg_dir.is_dir(),
        "n_genomes_with_tf_candidates": len(genomes),
        "genomes": genomes[:20],
        "go_label_dirs": sorted(
            path.name for path in (root / "labels").glob("go_*")
        ) if (root / "labels").is_dir() else [],
        "tf_external": (root / "tf_external").is_dir(),
        "uniprot_local": (root / "sigma" / "mapping" / "uniprot").is_dir(),
    }
    reasons: list[str] = []
    if not tf_dir.is_dir():
        reasons.append("Sin data/tf_candidates: no hay candidatos.")
    elif not genomes:
        reasons.append("data/tf_candidates no tiene tablas por genoma.")
    if not reg_dir.is_dir():
        reasons.append("Sin data/regulation: no hay genes.tsv.")
    return ModuleStatus(tf_dir.is_dir() and bool(genomes),
                        tuple(reasons), detail=detail)


@credit("SRC:uniprot", "SRC:go", "SRC:ncbi", role="anotación y ontología")
@credit("SRC:diamond", "SRC:hmmer", role="homología y dominios")
@credit("SRC:afdb", "SRC:regulondb", "SRC:prodoric", role="estructura y curaduría")
def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    if isinstance(genome, Mapping):
        genome = _text(genome.get("genome") or genome.get("id"))
    genome = _text(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Selecciona un genoma.")
    cfg = MODULE.config(ctx.config or {})
    try:
        result = build(
            Path(ctx.data_root), genome, Path(ctx.out_root),
            include_not_checked=cfg["include_not_checked"],
            include_sos_accessory=cfg["include_sos_accessory"],
            include_go_effectors=cfg["include_go_effectors"],
            include_uniprot=cfg["include_uniprot"],
        )
    except (FileNotFoundError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))

    outdir = Path(ctx.out_root) / MODULE_ID / genome
    table = outdir / "functional_prior.tsv"
    summary_path = outdir / "summary.json"
    result["summary"]["outputs"] = {
        "table": _rel(table, Path(ctx.out_root)),
        "summary": _rel(summary_path, Path(ctx.out_root)),
    }
    write_tsv(table, result["rows"])
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [table, summary_path]
    summary = result["summary"]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"table": table, "summary": summary_path},
        metrics={
            "n_rows": summary["n_rows"],
            "n_tfs": summary["n_tfs"],
            "n_candidate": summary["by_status"].get("candidate", 0),
            "n_not_checked": summary["by_status"].get("not_checked", 0),
            "n_with_effector": summary["n_with_effector"],
            "n_with_condition": summary["n_with_condition"],
            "n_with_sign_effector": summary["n_with_sign_effector"],
            "n_sos_accessory": summary["n_sos_accessory"],
        },
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba sintética, sin red y sin datos del proyecto."""
    with tempfile.TemporaryDirectory() as tmp:
        data = Path(tmp) / "data"
        out = Path(tmp) / "out"
        genome = "g1"

        def write(path: Path, text: str) -> None:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")

        write(data / "regulation" / genome / "genes.tsv",
              "genome\tgene_id\tgene_name\tproduct\tdbxref\n"
              f"{genome}\tP1\ttrpR\tDNA-binding transcriptional repressor "
              "TrpR; tryptophan-binding\t\n"
              f"{genome}\tP2\taraC\tDNA-binding transcriptional activator "
              "AraC; arabinose-responsive\t\n"
              f"{genome}\tP3\trecA\tDNA recombination/repair protein RecA\t\n"
              f"{genome}\tP4\tyxx\t\t\n")
        write(data / "tf_candidates" / genome / "tf_candidates.tsv",
              "genome\tprotein_id\tgene\ttf_candidate\ttf_family\t"
              "architecture\tcomponent\n"
              f"{genome}\tP1\ttrpR\tyes\tother\ttf_like\tother\n"
              f"{genome}\tP2\taraC\tyes\tother\ttf_like\tother\n"
              f"{genome}\tP3\trecA\tno\tother\ttf_like\tother\n"
              f"{genome}\tP4\tyxx\tyes\tother\ttf_like\tother\n")

        result = build(data, genome, out)
        rows = {row["tf"]: row for row in result["rows"]}
        assert rows["trpR"]["role"] == "repressor", rows["trpR"]
        assert rows["trpR"]["effector"] == "tryptophan", rows["trpR"]
        assert rows["trpR"]["sign_target"] == "-", rows["trpR"]
        assert rows["trpR"]["sign_effector"] == "+", rows["trpR"]
        assert rows["araC"]["role"] == "activator", rows["araC"]
        assert rows["araC"]["effector"] == "arabinose", rows["araC"]
        assert rows["araC"]["sign_effector"] == "+", rows["araC"]
        assert rows["recA"]["condition"] == "DNA damage/SOS", rows["recA"]
        assert rows["recA"]["status"] == "candidate", rows["recA"]
        assert rows["yxx"]["status"] == "not_checked", rows["yxx"]
        assert rows["yxx"]["role"] == "unknown", rows["yxx"]
        assert rows["yxx"]["effector"] == "", rows["yxx"]
        assert result["summary"]["benchmark"]["status"] == "partial"
        assert result["summary"]["benchmark"]["gold"] is False
        assert set(COLUMNS) == set(result["rows"][0]) if result["rows"] else True

        ctx = RunContext(data_root=data, out_root=out,
                         config=MODULE.defaults())
        run = MODULE.run(ctx, genome)
        assert run.ok, run.error
        assert (out / MODULE_ID / genome / "functional_prior.tsv").is_file()
        assert (out / MODULE_ID / genome / "summary.json").is_file()
    return ("functional_prior OK: TrpR/tryptophan, AraC/arabinose, "
            "RecA daño/SOS y sin texto=not_checked; signos separados; "
            "sin red ni CASES/GT")


MODULE = Module(
    id=MODULE_ID,
    name="Prior funcional de TF",
    summary="Deriva rol, efector candidato, condición y signos separados de "
            "la anotación funcional/proteína local del TF, sin regulón ni "
            "CASES; claim_level=functional_prior.",
    order=54,
    category="regulación",
    scope="species",
    modes=("species",),
    version=VERSION,
    consumes=("genes", "tf_candidates"),
    produces=("functional_prior",),
    options=(
        Option("include_not_checked", "Incluir TF sin anotación", "bool", True,
               help="Emite not_checked para TF sin rol/efector/condición "
                    "derivable; no es ausencia."),
        Option("include_sos_accessory", "Incluir accesorios SOS", "bool", True,
               help="Incluye recA/lexA no-TF como accesorios del lazo SOS, "
                    "marcados como tales; no cierra el ciclo."),
        Option("include_go_effectors", "Usar uniones GO", "bool", True,
               help="Acepta términos GO 'X binding' como mención de efector."),
        Option("include_uniprot", "Usar UniProt local", "bool", True,
               help="Lee keywords/comentarios de UniProt ya cacheados en "
                    "data/sigma/mapping/uniprot; nunca consulta la red."),
    ),
    docs="modules/functional_prior/README.md",
    input_kind="genome",
    run_label="Derivar prior funcional TF",
    deliverable="functional_prior",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~2 s por genoma (solo lee tablas locales)",
)

__all__ = [
    "CLAIM_LEVEL", "COLUMNS", "CONDITION_TERMS", "EFFECTOR_TERMS", "MODULE",
    "MODULE_ID", "ROLES", "SIGNS", "SOS_ACCESSORY_GENES", "STATUSES",
    "VERSION", "build", "read_annotation_table", "read_tsv", "run_fn",
    "selftest_fn", "status_fn", "write_tsv",
]
