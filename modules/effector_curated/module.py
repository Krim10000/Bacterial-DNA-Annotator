"""Efectores TF curados de PRODORIC y, si existe, RegulonDB GT.

Este módulo **publica** la tabla curada de efectores de factor de
transcripción. No infiere efectores para un genoma, no ejecuta homología y no
rellena filas: cada fila existía ya en una fuente curada.

Fuentes
-------
``data/metabolism/effectors_prodoric.tsv``
    Tabla derivada de la API de PRODORIC. Columnas de entrada:
    ``source, organism, tf, mx, effector_type, effector, condition,
    regulation, protein, references``.
``data/regulondb/gt/gt_tfs.tsv`` (opcional)
    Ground truth de RegulonDB para *E. coli* K-12. Se usa el campo
    ``effector`` y ``active_conformation``.

La salida usa el contrato canónico de la cadena de efectores (22 columnas).
Las filas de catálogo llevan ``genome=__catalog__`` (o ``all`` si se pide) y
``claim_level=status=curated_reference``. La deduplicación es por
``(organism, tf, effector, condition)`` y conserva ``n_sources``, ``sources``
y ``conflict``; nunca se borra una fuente en silencio.
"""
from __future__ import annotations

import csv
import html
import json
import re
import tempfile
from collections import Counter, OrderedDict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "effector_curated"

#: Ruta de la tabla curada de PRODORIC dentro de ``data_root``.
PRODORIC_PATH = Path("metabolism/effectors_prodoric.tsv")
#: Ruta del ground truth de TFs de RegulonDB dentro de ``data_root``.
GT_TFS_PATH = Path("regulondb/gt/gt_tfs.tsv")

#: Etiquetas de genoma permitidas para filas de catálogo.
GENOME_CATALOG = "__catalog__"
GENOME_ALL = "all"
GENOME_LABELS = (GENOME_CATALOG, GENOME_ALL)

#: RegulonDB GT es *E. coli* K-12. Se usa el nombre de especie para poder
#: deduplicar contra PRODORIC, que también declara ``Escherichia coli``.
REGULONDB_ORGANISM = "Escherichia coli"

CLAIM_LEVEL = "curated_reference"
STATUS = "curated_reference"

#: Contrato canónico común de la cadena de efectores (22 columnas).
CANONICAL_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "reference_tf", "organism", "source_taxon",
    "effector", "effector_type", "ion", "condition", "sign", "mechanism",
    "source", "pmid", "identity", "coverage", "evalue", "evidence",
    "claim_level", "status", "n_sources", "sources", "conflict",
)
COLUMNS = CANONICAL_COLUMNS

#: Tipos de efector que declara PRODORIC. ``ion`` solo aparece si una fuente
#: lo declara explícitamente; no se reclasifica un metabolito como ion.
EFFECTOR_TYPES = frozenset({"metabolite", "condition", "protein", "ion"})

RULES: tuple[str, ...] = (
    "claim_level=curated_reference: la fila existía en una fuente curada; no "
    "es curación local de este proyecto.",
    "No se infiere un efector para un genoma: las filas de catálogo no "
    "declaran un genoma local.",
    "Deduplicar no es borrar: n_sources, sources y conflict conservan todas "
    "las fuentes y las discrepancias.",
    "Un efector curado en otra especie no demuestra el mismo lazo en un "
    "genoma consultado.",
    "Las referencias numéricas cortas de PRODORIC son identificadores de la "
    "fuente, no se promueven a PMID sin comprobación.",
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

_SOURCE_ORDER = {"PRODORIC": 0, "RegulonDB": 1}


# ---------------------------------------------------------------------------
# Normalización tolerante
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


def normalize_tf_name(value: Any) -> str:
    """Clave de TF: solo alfanuméricos, sin mayúsculas.

    ``Fnr``, ``FNR`` y ``fnr`` producen la misma clave, como los nombres de gen
    bacterianos. No se recorta ningún sufijo: hacerlo inventaría identidad.
    """
    text = clean_markup(value)
    return re.sub(r"[^0-9A-Za-z]+", "", text).casefold()


def normalize_key(value: Any) -> str:
    """Clave de deduplicación para organismo/efector/condición."""
    return _SPACE_RE.sub(" ", clean_markup(value)).casefold()


def normalize_effector_type(value: Any) -> str:
    """Normaliza el tipo de efector sin inventar uno nuevo."""
    text = clean_markup(value).casefold()
    if not text:
        return ""
    aliases = {
        "metabolite": "metabolite",
        "metabolites": "metabolite",
        "condition": "condition",
        "conditions": "condition",
        "protein": "protein",
        "proteins": "protein",
        "ion": "ion",
        "ions": "ion",
    }
    if text in aliases:
        return aliases[text]
    if text in EFFECTOR_TYPES:
        return text
    return text


def sign_from_regulation(value: Any) -> str:
    """Traduce ``regulation`` de PRODORIC a ``+``/``-``.

    Solo acepta valores que declaren activación o represión. Cualquier otra
    cosa queda vacía: no se asume un signo.
    """
    text = clean_markup(value).casefold()
    if not text:
        return ""
    activated = {
        "activated", "activation", "activator", "positive", "up", "+",
    }
    repressed = {
        "repressed", "repression", "repressor", "negative", "down", "-",
    }
    if text in activated:
        return "+"
    if text in repressed:
        return "-"
    # Frases como "transcriptional activation" / "represión".
    has_act = "activat" in text
    has_rep = "repress" in text
    if has_act and not has_rep:
        return "+"
    if has_rep and not has_act:
        return "-"
    return ""


def sign_from_conformation(value: Any) -> str:
    """Deriva el signo de ``active_conformation`` de RegulonDB GT.

    ``dual regulator`` no fija un signo. El texto es curado por la fuente; el
    módulo solo lo interpreta, no lo completa.
    """
    text = clean_markup(value).casefold()
    if not text:
        return ""
    has_act = "activator" in text or "activation" in text
    has_rep = "repressor" in text or "repression" in text
    if "dual" in text and has_act and has_rep:
        return ""
    if has_act and not has_rep:
        return "+"
    if has_rep and not has_act:
        return "-"
    return ""


def ion_from_text(value: Any) -> str:
    """Devuelve el ion solo si el texto **entero** es una especie iónica.

    ``Na+``, ``Zn2+`` y ``Fe<SUP>2+</SUP>`` son iones; ``sodium nitrate`` no.
    Así no se convierte una frase en una afirmación sobre un ion.
    """
    text = clean_markup(value).replace(" ", "")
    match = _ION_RE.fullmatch(text)
    if not match:
        return ""
    element = _ION_ELEMENTS.get(match.group("el").casefold())
    if not element:
        return ""
    return f"{element}{match.group('charge')}"


def pmid_tokens(value: Any) -> tuple[str, ...]:
    """Extrae solo identificadores con forma de PMID.

    PRODORIC usa referencias cortas (``1;2;3``) que son índices de su propia
    matriz. No se presentan como PMID; si aparece un número de 6–9 dígitos o
    ``PMID:...``, se conserva.
    """
    out: list[str] = []
    for token in re.split(r"[;,|/\s]+", clean_markup(value)):
        match = _PMID_RE.fullmatch(token)
        if match:
            out.append(match.group(1))
    return tuple(dict.fromkeys(out))


def split_regulondb_effectors(value: Any, tf: str = "") -> tuple[str, ...]:
    """Separa ``a|b`` del GT y descarta descripciones, no efectores.

    Ejemplos reales: ``L-tyrosine|L-phenylalanine`` son dos efectores;
    ``ZntR-Zn<sup>2+</sup> transcriptional activator`` es una descripción.
    """
    text = clean_markup(value)
    if not text:
        return ()
    tf_key = clean_markup(tf).casefold()
    out: list[str] = []
    for part in text.split("|"):
        candidate = part.strip()
        if not candidate or len(candidate) > 80:
            continue
        low = candidate.casefold()
        if any(token in low for token in
               ("dna-binding", "transcriptional", "regulator", "repressor",
                "activator")):
            continue
        if re.search(r"\bDNA\b", candidate, re.IGNORECASE):
            continue
        if tf_key and low.startswith(f"{tf_key}-") and len(candidate) > len(tf) + 1:
            continue
        out.append(candidate)
    return tuple(dict.fromkeys(out))


# ---------------------------------------------------------------------------
# Lectura y filas
# ---------------------------------------------------------------------------
def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        raise FileNotFoundError(f"No existe la tabla: {path}")
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@dataclass(frozen=True)
class SourceRow:
    """Una fila de una fuente curada, antes de deduplicar."""

    organism: str
    tf: str
    effector: str
    effector_type: str
    ion: str
    condition: str
    sign: str
    source: str
    pmid: str
    evidence: str

    def as_dict(self, genome: str) -> dict[str, str]:
        return {
            "genome": genome,
            "tf": self.tf,
            "reference_tf": self.tf,
            "organism": self.organism,
            "source_taxon": self.organism,
            "effector": self.effector,
            "effector_type": self.effector_type,
            "ion": self.ion,
            "condition": self.condition,
            "sign": self.sign,
            "mechanism": "",
            "source": self.source,
            "pmid": self.pmid,
            "identity": "",
            "coverage": "",
            "evalue": "",
            "evidence": self.evidence,
            "claim_level": CLAIM_LEVEL,
            "status": STATUS,
            "n_sources": "1",
            "sources": self.source,
            "conflict": "",
        }


def parse_prodoric(path: Path, *, parse_ions: bool = True) -> list[SourceRow]:
    """Lee ``effectors_prodoric.tsv`` y normaliza cada efector."""
    rows: list[SourceRow] = []
    for raw in _read(path):
        organism = clean_markup(raw.get("organism"))
        tf = clean_markup(raw.get("tf"))
        effector = clean_markup(raw.get("effector"))
        condition = clean_markup(raw.get("condition"))
        if not organism or not tf or not effector:
            continue
        etype = normalize_effector_type(raw.get("effector_type"))
        regulation = clean_markup(raw.get("regulation"))
        protein = clean_markup(raw.get("protein"))
        references = clean_markup(raw.get("references"))
        mx = clean_markup(raw.get("mx"))
        source = clean_markup(raw.get("source")) or "PRODORIC"
        ion = ""
        if parse_ions:
            ion = ion_from_text(effector) or ion_from_text(condition)

        parts = [f"database={source}"]
        if mx:
            parts.append(f"matrix_mx={mx}")
        if etype:
            parts.append(f"source_effector_type={etype}")
        if regulation:
            parts.append(f"regulation={regulation}")
        if protein:
            parts.append(f"protein={protein}")
        if references:
            parts.append(f"references={references}")
        rows.append(SourceRow(
            organism=organism,
            tf=tf,
            effector=effector,
            effector_type=etype,
            ion=ion,
            condition=condition,
            sign=sign_from_regulation(regulation),
            source=source,
            pmid=";".join(pmid_tokens(references)),
            evidence=";".join(parts),
        ))
    return rows


def parse_regulondb_gt(path: Path, *, parse_ions: bool = True) -> list[SourceRow]:
    """Lee ``gt_tfs.tsv`` y expande sus efectores separados por ``|``."""
    rows: list[SourceRow] = []
    for raw in _read(path):
        tf = clean_markup(raw.get("name"))
        if not tf:
            continue
        conformation = clean_markup(raw.get("active_conformation"))
        for effector in split_regulondb_effectors(raw.get("effector"), tf):
            ion = ion_from_text(effector) if parse_ions else ""
            etype = "ion" if ion else ""
            parts = [
                "database=RegulonDB",
                f"gt_tf_id={clean_markup(raw.get('tf_id'))}",
            ]
            if clean_markup(raw.get("gene")):
                parts.append(f"gene={clean_markup(raw.get('gene'))}")
            if clean_markup(raw.get("bnumber")):
                parts.append(f"bnumber={clean_markup(raw.get('bnumber'))}")
            if conformation:
                parts.append(f"active_conformation={conformation}")
            if clean_markup(raw.get("effector")):
                parts.append(
                    f"effector_raw={clean_markup(raw.get('effector'))}")
            rows.append(SourceRow(
                organism=REGULONDB_ORGANISM,
                tf=tf,
                effector=effector,
                effector_type=etype,
                ion=ion,
                condition="",
                sign=sign_from_conformation(conformation),
                source="RegulonDB",
                pmid="",
                evidence=";".join(parts),
            ))
    return rows


def _sort_key(row: SourceRow) -> tuple[Any, ...]:
    return (
        normalize_key(row.organism),
        normalize_tf_name(row.tf),
        normalize_key(row.effector),
        normalize_key(row.condition),
        _SOURCE_ORDER.get(row.source, 99),
        row.source,
        row.evidence,
    )


def dedupe(rows: Iterable[SourceRow], genome: str) -> list[dict[str, str]]:
    """Deduplica por ``(organism, tf, effector, condition)``.

    Conserva la primera fila como representante (PRODORIC antes que RegulonDB),
    agrega ``n_sources``/``sources``/``pmid`` y registra discrepancias de signo
    o de tipo en ``conflict``. No elige un signo cuando las fuentes discrepan.
    """
    buckets: "OrderedDict[tuple[str, str, str, str], list[SourceRow]]" = \
        OrderedDict()
    for row in sorted(rows, key=_sort_key):
        key = (normalize_key(row.organism), normalize_tf_name(row.tf),
               normalize_key(row.effector), normalize_key(row.condition))
        buckets.setdefault(key, []).append(row)

    merged: list[dict[str, str]] = []
    for group in buckets.values():
        representative = group[0]
        sources = sorted({row.source for row in group})
        signs = {row.sign for row in group if row.sign}
        types = {row.effector_type for row in group if row.effector_type}
        conflicts: list[str] = []
        sign = representative.sign
        if {"+", "-"} <= signs:
            conflicts.append("sign:+|-")
            sign = ""
        if len(types) > 1:
            conflicts.append("effector_type:" + "|".join(sorted(types)))
        pmids: list[str] = []
        for row in group:
            pmids.extend(p for p in row.pmid.split(";") if p)
        pmids = sorted(set(pmids), key=lambda p: (len(p), p))

        evidence_parts: list[str] = []
        for row in group:
            evidence_parts.append(f"{row.source}[{row.evidence}]")
        evidence = " | ".join(dict.fromkeys(evidence_parts))

        out = representative.as_dict(genome)
        out.update({
            "sign": sign,
            "pmid": ";".join(pmids),
            "evidence": evidence,
            "n_sources": str(len(sources)),
            "sources": ";".join(sources),
            "conflict": ";".join(conflicts),
        })
        merged.append(out)
    return merged


# ---------------------------------------------------------------------------
# Escritura y resumen
# ---------------------------------------------------------------------------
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


def build(data_root: Path, out_dir: Path, *,
          include_regulondb: bool = True,
          genome_label: str = GENOME_CATALOG,
          parse_ions: bool = True) -> dict[str, Any]:
    """Construye la tabla curada y el resumen; escribe ambos en ``out_dir``."""
    data_root = Path(data_root)
    out_dir = Path(out_dir)
    if genome_label not in GENOME_LABELS:
        raise ValueError(
            f"genome_label inválido: {genome_label!r}; usa {GENOME_LABELS}")
    prodoric_path = data_root / PRODORIC_PATH
    gt_path = data_root / GT_TFS_PATH
    warnings: list[str] = []

    source_rows = parse_prodoric(prodoric_path, parse_ions=parse_ions)
    n_prodoric = len(source_rows)
    n_regulondb = 0
    gt_used = False
    if include_regulondb:
        if gt_path.exists():
            gt_rows = parse_regulondb_gt(gt_path, parse_ions=parse_ions)
            n_regulondb = len(gt_rows)
            source_rows.extend(gt_rows)
            gt_used = True
        else:
            warnings.append(
                f"Sin {GT_TFS_PATH.as_posix()} (RegulonDB GT): solo se "
                "publica PRODORIC.")
    elif gt_path.exists():
        warnings.append(
            "include_regulondb=false: se omite RegulonDB GT aunque exista.")
    if not include_regulondb and not gt_path.exists():
        warnings.append(
            "include_regulondb=false y no hay RegulonDB GT: solo PRODORIC.")

    rows = dedupe(source_rows, genome_label)
    conflicts = sum(1 for row in rows if row["conflict"])
    multi_source = sum(1 for row in rows if int(row["n_sources"]) > 1)
    if conflicts:
        warnings.append(
            f"{conflicts} fila(s) con conflicto entre fuentes; se conserva "
            "sources y conflict, no se elige un signo.")
    if multi_source:
        warnings.append(
            f"{multi_source} fila(s) apoyadas por más de una fuente curada.")
    if not rows:
        warnings.append(
            "La tabla de entrada no produjo filas: no se inventan efectores.")
    warnings.extend(RULES)

    metrics = {
        "n_input_prodoric": n_prodoric,
        "n_input_regulondb": n_regulondb,
        "n_rows": len(rows),
        "n_duplicates_removed": len(source_rows) - len(rows),
        "n_multi_source": multi_source,
        "n_conflict": conflicts,
        "n_ion": sum(1 for row in rows if row["ion"]),
        "n_pmid": sum(1 for row in rows if row["pmid"]),
        "n_organisms": len({normalize_key(row["organism"]) for row in rows}),
        "n_tfs": len({normalize_tf_name(row["tf"]) for row in rows}),
        "n_by_source": _counter_dict(Counter(row["source"] for row in rows)),
        "n_by_effector_type": _counter_dict(
            Counter(row["effector_type"] or "(empty)" for row in rows)),
        "n_by_sign": _counter_dict(
            Counter(row["sign"] or "(empty)" for row in rows)),
    }

    tsv_path = out_dir / "effector_curated.tsv"
    summary_path = out_dir / "summary.json"
    write_tsv(tsv_path, rows)

    summary: dict[str, Any] = {
        "module": MODULE_ID,
        "genome_label": genome_label,
        "claim_level": CLAIM_LEVEL,
        "status": STATUS,
        "is_local_curation": False,
        "inputs": {
            "prodoric": str(prodoric_path),
            "prodoric_present": prodoric_path.exists(),
            "regulondb_gt_tfs": str(gt_path),
            "regulondb_gt_tfs_present": gt_path.exists(),
            "regulondb_gt_used": gt_used,
        },
        "parameters": {
            "include_regulondb": bool(include_regulondb),
            "genome_label": genome_label,
            "parse_ions": bool(parse_ions),
            "dedupe_key": ["organism", "tf", "effector", "condition"],
        },
        "outputs": {
            "tsv": str(tsv_path),
            "summary": str(summary_path),
        },
        "columns": list(CANONICAL_COLUMNS),
        "metrics": metrics,
        "counts": metrics,
        "rules": list(RULES),
        "warnings": list(dict.fromkeys(warnings)),
        "limitations": [
            "No es curación local: publica filas ya curadas por PRODORIC o "
            "RegulonDB GT.",
            "No se infiere el efector de un genoma ni se ejecuta DIAMOND.",
            "Las referencias cortas de PRODORIC no se convierten en PMID.",
            "Un efector curado en otra especie no prueba el mismo lazo en el "
            "genoma consultado.",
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
    """Estado: PRODORIC es obligatorio; RegulonDB GT es opcional."""
    root = Path(data_root)
    prodoric = root / PRODORIC_PATH
    gt = root / GT_TFS_PATH
    reasons: list[str] = []
    if not prodoric.exists():
        reasons.append(f"Falta {PRODORIC_PATH.as_posix()}.")
    detail = {
        "prodoric": str(prodoric),
        "prodoric_present": prodoric.exists(),
        "regulondb_gt_tfs": str(gt),
        "regulondb_gt_tfs_present": gt.exists(),
    }
    return ModuleStatus(not reasons, tuple(reasons), detail=detail)


@credit("SRC:prodoric", "SRC:regulondb", role="efectores curados")
def run_fn(ctx: RunContext, _genome: Any = None) -> ModuleResult:
    """Publica el catálogo curado; no usa la especie activa."""
    config = dict(ctx.config or {})
    try:
        include_regulondb = bool(config.get("include_regulondb", True))
        genome_label = str(config.get("genome_label", GENOME_CATALOG))
        parse_ions = bool(config.get("parse_ions", True))
        result = build(
            Path(ctx.data_root),
            Path(ctx.out_root) / MODULE_ID,
            include_regulondb=include_regulondb,
            genome_label=genome_label,
            parse_ions=parse_ions,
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
            "effector_curated": tsv,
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
        prodoric = root / PRODORIC_PATH
        prodoric.parent.mkdir(parents=True, exist_ok=True)
        prodoric.write_text(
            "source\torganism\ttf\tmx\teffector_type\teffector\tcondition\t"
            "regulation\tprotein\treferences\n"
            "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t1;2\n"
            "PRODORIC\tEscherichia coli\tFNR\t4\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t1;2\n"
            "PRODORIC\tBacillus subtilis\tResD\t9\tprotein\tResE\t\t"
            "activated\tResE\t3\n",
            encoding="utf-8")
        result = build(root, Path(tmp) / "out")
        rows = result["rows"]
        assert len(rows) == 2, rows
        by_tf = {normalize_tf_name(row["tf"]): row for row in rows}
        fnr = by_tf["fnr"]
        resd = by_tf["resd"]
        assert fnr["genome"] == GENOME_CATALOG
        assert fnr["claim_level"] == CLAIM_LEVEL
        assert fnr["status"] == STATUS
        assert fnr["n_sources"] == "1"
        assert fnr["sign"] == "-"
        assert resd["sign"] == "+"
        assert all(row["identity"] == "" for row in rows)
        assert Path(result["tsv"]).exists()
        assert Path(result["summary_path"]).exists()
    # Helpers puros.
    assert ion_from_text("Na+") == "Na+"
    assert ion_from_text("Zn<SUP>2+</SUP>") == "Zn2+"
    assert ion_from_text("sodium nitrate") == ""
    assert sign_from_regulation("repressed") == "-"
    assert sign_from_conformation("dual regulator") == ""
    assert normalize_tf_name(" Fnr ") == "fnr"
    assert split_regulondb_effectors("L-tyrosine|L-phenylalanine") == (
        "L-tyrosine", "L-phenylalanine")
    return ("effector_curated OK: PRODORIC/GT, dedupe, iones, signo y TSV "
            "canónico sin red")


MODULE = Module(
    id=MODULE_ID,
    name="Efectores TF curados",
    summary="Publica efectores TF curados de PRODORIC y RegulonDB GT con "
            "procedencia, deduplicación y conflictos; no infiere por genoma.",
    order=37,
    category="regulación",
    scope="catalog",
    modes=("catalog",),
    version="0.1.0",
    docs="modules/effector_curated/README.md",
    input_kind=None,
    run_label="Publicar efectores curados",
    options=(
        Option("include_regulondb", "Incluir RegulonDB GT", "bool", True,
               help="Añade los efectores curados de "
                    "data/regulondb/gt/gt_tfs.tsv si el archivo existe."),
        Option("genome_label", "Etiqueta de genoma", "select", GENOME_CATALOG,
               choices=GENOME_LABELS,
               help="Filas de catálogo: __catalog__ (por defecto) o all. "
                    "No se inventa un genoma local."),
        Option("parse_ions", "Reconocer iones literales", "bool", True,
               help="Rellena ion solo cuando el efector completo es una "
                    "especie iónica (Na+, Zn2+, ...)."),
    ),
    consumes=("regulondb_gt", "prodoric_effectors"),
    produces=("effector_curated",),
    deliverable="effector_curated",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "segundos: solo lee tablas curadas",
)

__all__ = [
    "CANONICAL_COLUMNS", "CLAIM_LEVEL", "COLUMNS", "GENOME_ALL",
    "GENOME_CATALOG", "GENOME_LABELS", "GT_TFS_PATH", "MODULE", "MODULE_ID",
    "PRODORIC_PATH", "REGULONDB_ORGANISM", "RULES", "STATUS", "SourceRow",
    "build", "clean_markup", "dedupe", "ion_from_text", "normalize_effector_type",
    "normalize_key", "normalize_tf_name", "parse_prodoric", "parse_regulondb_gt",
    "pmid_tokens", "run_fn", "selftest_fn", "sign_from_conformation",
    "sign_from_regulation", "split_regulondb_effectors", "status_fn",
    "write_tsv",
]
