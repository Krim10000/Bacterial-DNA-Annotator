"""Efectores TF curados de RegPrecise.

Este módulo **publica** la tabla de efectores de factores de transcripción que
RegPrecise ya declara para un conjunto de genomas bacterianos. No infiere
efectores, no ejecuta homología, no rellena filas ausentes y no inventa un
genoma local.

Fuente
------
``data/allostery/work/regprecise_effectors.tsv``
    Tabla derivada de las páginas ``genome.jsp`` de RegPrecise. Columnas de
    entrada: ``organismo, genome_id, tf, efector, ruta, fuente``. El
    ``genome_id`` es el identificador interno de RegPrecise, **no** un
    ``taxid`` de NCBI.

Salida
------
``out/effector_regprecise/effector_regprecise.tsv``
    Una fila por ``(organism, tf, effector)`` con el contrato canónico de
    efectores (22 columnas) y ``claim_level=status=curated_reference``.
``out/effector_regprecise/summary.json``
    Procedencia, parámetros, conteos, reglas, advertencias y límites.

Decisiones de publicación
-------------------------
- ``organism`` y ``tf`` conservan la grafía de RegPrecise; la deduplicación
  usa claves normalizadas.
- ``genome`` se asigna solo con el mapa explícito de especie a genoma del
  proyecto. Cualquier otro organismo se publica como ``__catalog__``: no se
  deduce un genoma ni se usa ``genome_id`` como si fuera un ensamblado local.
- Los efectores múltiples separados por ``;`` o ``|`` se publican como filas
  canónicas independientes (opción ``split_effectors``); el valor original se
  conserva en ``evidence``.
- ``effector_type`` solo se rellena con ``ion`` cuando el texto del efector
  nombra una especie iónica con carga (``Zinc ion, (Zn2+)``, ``Fe2+``). Para
  el resto queda vacío: RegPrecise no declara el tipo y el módulo no lo
  inventa.
- ``sign``, ``condition``, ``mechanism``, ``pmid``, ``identity``,
  ``coverage`` y ``evalue`` quedan vacíos porque la fuente no los aporta.
"""
from __future__ import annotations

import csv
import html
import json
import re
import tempfile
import unicodedata
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "effector_regprecise"

#: Ruta de la tabla de RegPrecise dentro de ``data_root``.
REGPRECISE_PATH = Path("allostery/work/regprecise_effectors.tsv")

#: Etiqueta para organismos que no están en el mapa explícito.
GENOME_CATALOG = "__catalog__"

CLAIM_LEVEL = "curated_reference"
STATUS = "curated_reference"
SOURCE = "RegPrecise"

#: Contrato canónico común de la cadena de efectores (22 columnas).
CANONICAL_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "reference_tf", "organism", "source_taxon",
    "effector", "effector_type", "ion", "condition", "sign", "mechanism",
    "source", "pmid", "identity", "coverage", "evalue", "evidence",
    "claim_level", "status", "n_sources", "sources", "conflict",
)
COLUMNS = CANONICAL_COLUMNS

#: Mapa explícito especie → etiqueta de genoma del proyecto. No se deduce
#: ningún otro genoma: lo que no está aquí se publica como ``__catalog__``.
GENOME_MAP: dict[str, str] = {
    "Escherichia coli": "ecoli_k12",
    "Bacillus subtilis": "subtilis",
    "Pseudomonas aeruginosa": "paeruginosa",
    "Staphylococcus aureus": "saureus",
    "Mycobacterium tuberculosis": "mtb_h37rv",
    "Vibrio cholerae": "vcholerae",
    "Clostridioides difficile": "cdifficile",
}

#: Alias de especie reconocidos, de más específico a más abreviado. El
#: emparejamiento es por palabras completas sobre el nombre normalizado.
GENOME_ALIASES: tuple[tuple[str, str], ...] = (
    ("Escherichia coli", "ecoli_k12"),
    ("E. coli", "ecoli_k12"),
    ("Bacillus subtilis", "subtilis"),
    ("B. subtilis", "subtilis"),
    ("Pseudomonas aeruginosa", "paeruginosa"),
    ("P. aeruginosa", "paeruginosa"),
    ("Staphylococcus aureus", "saureus"),
    ("S. aureus", "saureus"),
    ("Mycobacterium tuberculosis", "mtb_h37rv"),
    ("M. tuberculosis", "mtb_h37rv"),
    ("Vibrio cholerae", "vcholerae"),
    ("V. cholerae", "vcholerae"),
    ("Clostridioides difficile", "cdifficile"),
    ("Clostridium difficile", "cdifficile"),
    ("C. difficile", "cdifficile"),
)

RULES: tuple[str, ...] = (
    "claim_level=curated_reference: la fila existía en RegPrecise; no es "
    "curación local de este proyecto.",
    "No se infiere un genoma: solo se asigna genome con el mapa explícito de "
    "especie; el resto se publica como __catalog__.",
    "No se infiere un efector: cada fila proviene de una fila de la fuente y "
    "no se completan efectores ausentes.",
    "El campo effector_type solo se rellena con 'ion' cuando el texto nombra "
    "una especie iónica con carga; no se reclasifica el resto.",
    "No se duplica (organism, tf, effector); la deduplicación conserva "
    "sources y evidence.",
)

#: Nombres de elemento → símbolo canónico para el campo ``ion``.
_ELEMENT_SYMBOLS: dict[str, str] = {
    "zinc": "Zn", "iron": "Fe", "nickel": "Ni", "manganese": "Mn",
    "copper": "Cu", "cobalt": "Co", "cadmium": "Cd", "lead": "Pb",
    "silver": "Ag", "magnesium": "Mg", "calcium": "Ca", "sodium": "Na",
    "potassium": "K", "mercury": "Hg", "chromium": "Cr", "arsenic": "As",
    "selenium": "Se", "molybdenum": "Mo", "tungsten": "W",
    "aluminium": "Al", "aluminum": "Al", "barium": "Ba",
    "strontium": "Sr", "cesium": "Cs", "caesium": "Cs", "lithium": "Li",
    "rubidium": "Rb", "beryllium": "Be", "vanadium": "V", "titanium": "Ti",
    "hydrogen": "H",
}

#: Símbolo (en minúsculas) → símbolo canónico aceptado en ``ion``.
_SYMBOL_CANONICAL: dict[str, str] = {
    symbol.casefold(): symbol for symbol in _ELEMENT_SYMBOLS.values()
}

_TAG_RE = re.compile(r"<[^>]+>")
_SPACE_RE = re.compile(r"\s+")
_NON_WORD_RE = re.compile(r"[^a-z0-9]+")
_EFFECTOR_SPLIT_RE = re.compile(r"[;|]")
_NAMED_ION_RE = re.compile(
    r"^(?P<name>[A-Za-z]+)\s*,?\s*ion\s*,?\s*"
    r"\(\s*(?P<symbol>[A-Za-z]{1,3})\s*"
    r"(?P<charge>\d{0,2}[+-])\s*\)$",
    re.IGNORECASE,
)
_BARE_ION_RE = re.compile(
    r"^(?P<symbol>[A-Za-z]{1,3})(?P<charge>\d{0,2}[+-])$",
    re.IGNORECASE,
)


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


def normalize_key(value: Any) -> str:
    """Clave de deduplicación para organismo y efector."""
    return _SPACE_RE.sub(" ", clean_markup(value)).casefold()


def normalize_tf_name(value: Any) -> str:
    """Clave de TF: solo alfanuméricos, sin mayúsculas.

    ``Fnr``, ``FNR`` y ``fnr`` producen la misma clave. La grafía original se
    conserva en la columna ``tf``.
    """
    return re.sub(r"[^0-9A-Za-z]+", "", clean_markup(value)).casefold()


def _fold_words(value: Any) -> str:
    """Minúsculas, sin acentos y con separadores colapsados."""
    text = unicodedata.normalize("NFKD", clean_markup(value))
    text = "".join(char for char in text if not unicodedata.combining(char))
    text = text.casefold()
    text = _NON_WORD_RE.sub(" ", text)
    return _SPACE_RE.sub(" ", text).strip()


def map_organism_to_genome(organism: Any) -> str:
    """Asigna un genoma solo con el mapa explícito de especie.

    Devuelve ``__catalog__`` si el organismo no coincide con ninguna especie
    del mapa. No se usa el ``genome_id`` de RegPrecise como genoma local: ese
    identificador es interno de la base y se conserva en ``evidence``.
    """
    words = _fold_words(organism)
    if not words:
        return GENOME_CATALOG
    for alias, label in GENOME_ALIASES:
        alias_words = _fold_words(alias)
        if not alias_words:
            continue
        pattern = (r"(?<![a-z0-9])" + re.escape(alias_words)
                   + r"(?![a-z0-9])")
        if re.search(pattern, words):
            return label
    return GENOME_CATALOG


def _split_effector_values(value: Any) -> tuple[str, ...]:
    text = clean_markup(value)
    if not text:
        return ()
    parts = [part.strip() for part in _EFFECTOR_SPLIT_RE.split(text)]
    return tuple(dict.fromkeys(part for part in parts if part))


def split_effectors(value: Any) -> tuple[str, ...]:
    """Separa efectores múltiples de RegPrecise sin inventar componentes.

    RegPrecise usa ``;`` (y ocasionalmente ``|``) para enumerar efectores de
    una misma fila, por ejemplo ``Adenine; Guanine``. No se separa por comas:
    ``Zinc ion, (Zn2+)`` es un único efector.
    """
    return _split_effector_values(value)


def ion_from_effector(value: Any) -> str:
    """Devuelve el ion solo si el efector lo declara explícitamente.

    Reconoce ``Zinc ion, (Zn2+)``, ``Cadmium, ion (Cd2+)`` y formas iónicas
    desnudas como ``Fe2+`` o ``Na+``. No convierte ``Molybdate``, ``Iron`` ni
    una frase con varios iones en una afirmación sobre un ion.
    """
    text = clean_markup(value)
    if not text:
        return ""
    named = _NAMED_ION_RE.fullmatch(text)
    if named:
        symbol = _SYMBOL_CANONICAL.get(named.group("symbol").casefold())
        if not symbol:
            return ""
        return f"{symbol}{named.group('charge')}"
    bare = _BARE_ION_RE.fullmatch(text.replace(" ", ""))
    if bare:
        symbol = _SYMBOL_CANONICAL.get(bare.group("symbol").casefold())
        if not symbol:
            return ""
        return f"{symbol}{bare.group('charge')}"
    return ""


# ---------------------------------------------------------------------------
# Lectura y filas
# ---------------------------------------------------------------------------
def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        raise FileNotFoundError(f"No existe la tabla: {path}")
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _column(row: Mapping[str, Any], *names: str) -> str:
    for name in names:
        value = clean_markup(row.get(name))
        if value:
            return value
    return ""


@dataclass(frozen=True)
class SourceRow:
    """Una fila de RegPrecise, antes de deduplicar."""

    organism: str
    tf: str
    effector: str
    raw_effector: str
    genome_id: str
    pathway: str
    source: str
    source_raw: str
    genome: str
    ion: str

    @property
    def effector_type(self) -> str:
        return "ion" if self.ion else ""

    def evidence(self) -> str:
        parts = [f"database={SOURCE}", f"source={self.source_raw}"]
        if self.genome_id:
            parts.append(f"regprecise_genome_id={self.genome_id}")
        if self.pathway:
            parts.append(f"pathway={self.pathway}")
        if self.raw_effector and self.raw_effector != self.effector:
            parts.append(f"effector_raw={self.raw_effector}")
        if self.genome == GENOME_CATALOG:
            parts.append("genome_map=unmapped->__catalog__")
        else:
            parts.append(f"genome_map=species->{self.genome}")
        return f"{SOURCE}[" + ";".join(parts) + "]"

    def as_dict(self) -> dict[str, str]:
        return {
            "genome": self.genome,
            "tf": self.tf,
            "reference_tf": self.tf,
            "organism": self.organism,
            "source_taxon": self.organism,
            "effector": self.effector,
            "effector_type": self.effector_type,
            "ion": self.ion,
            "condition": "",
            "sign": "",
            "mechanism": "",
            "source": SOURCE,
            "pmid": "",
            "identity": "",
            "coverage": "",
            "evalue": "",
            "evidence": self.evidence(),
            "claim_level": CLAIM_LEVEL,
            "status": STATUS,
            "n_sources": "1",
            "sources": SOURCE,
            "conflict": "",
        }


def parse_records(records: Iterable[Mapping[str, Any]], *,
                  split_effectors: bool = True,
                  parse_ions: bool = True) -> list[SourceRow]:
    """Convierte filas de la fuente en ``SourceRow`` normalizadas.

    No rellena campos: si falta organismo, TF o efector, la fila se omite.
    """
    rows: list[SourceRow] = []
    for raw in records:
        organism = _column(raw, "organismo", "organism")
        tf = _column(raw, "tf", "name")
        raw_effector = _column(raw, "efector", "effector")
        if not organism or not tf or not raw_effector:
            continue
        genome_id = _column(raw, "genome_id", "genome")
        pathway = _column(raw, "ruta", "pathway")
        source_raw = _column(raw, "fuente", "source") or "regprecise"
        genome = map_organism_to_genome(organism)
        effectors = _split_effector_values(raw_effector) if split_effectors \
            else (raw_effector,)
        for effector in effectors:
            ion = ion_from_effector(effector) if parse_ions else ""
            rows.append(SourceRow(
                organism=organism,
                tf=tf,
                effector=effector,
                raw_effector=raw_effector,
                genome_id=genome_id,
                pathway=pathway,
                source=SOURCE,
                source_raw=source_raw,
                genome=genome,
                ion=ion,
            ))
    return rows


def parse_regprecise(path: Path, *, split_effectors: bool = True,
                     parse_ions: bool = True) -> list[SourceRow]:
    """Lee ``regprecise_effectors.tsv`` y normaliza cada efector."""
    return parse_records(
        _read(Path(path)),
        split_effectors=split_effectors,
        parse_ions=parse_ions,
    )


def dedupe(rows: Iterable[SourceRow]) -> list[dict[str, str]]:
    """Deduplica por ``(organism, tf, effector)`` sin borrar procedencia.

    Conserva una fila representante, agrega ``n_sources``/``sources`` y une la
    evidencia. Como la fuente es única, ``n_sources`` es 1; aun así la clave
    impide publicar dos veces el mismo lazo si la tabla de entrada repite una
    fila.
    """
    buckets: dict[tuple[str, str, str], list[SourceRow]] = {}
    for row in sorted(rows, key=lambda item: (
            normalize_key(item.organism),
            normalize_tf_name(item.tf),
            normalize_key(item.effector),
            item.source,
            item.pathway,
            item.genome_id)):
        key = (normalize_key(row.organism), normalize_tf_name(row.tf),
               normalize_key(row.effector))
        buckets.setdefault(key, []).append(row)

    merged: list[dict[str, str]] = []
    for group in buckets.values():
        representative = group[0]
        sources = sorted({row.source for row in group})
        evidences = " | ".join(dict.fromkeys(
            row.evidence() for row in group))
        out = representative.as_dict()
        out.update({
            "evidence": evidences,
            "n_sources": str(len(sources)),
            "sources": ";".join(sources),
            "conflict": "",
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


def build(data_root: Path, out_dir: Path, *, split_effectors: bool = True,
          parse_ions: bool = True) -> dict[str, Any]:
    """Construye la tabla publicada y el resumen; escribe ambos en ``out_dir``."""
    data_root = Path(data_root)
    out_dir = Path(out_dir)
    input_path = data_root / REGPRECISE_PATH
    records = _read(input_path)
    source_rows = parse_records(
        records, split_effectors=split_effectors, parse_ions=parse_ions)
    rows = dedupe(source_rows)

    n_multi_input = sum(
        1 for record in records
        if len(_split_effector_values(
                _column(record, "efector", "effector"))) > 1)
    n_from_multi = sum(
        1 for row in source_rows
        if row.raw_effector and row.raw_effector != row.effector)

    metrics = {
        "n_input_rows": len(records),
        "n_rows": len(rows),
        "n_duplicates_removed": len(source_rows) - len(rows),
        "n_input_multi_effector_rows": n_multi_input,
        "n_rows_from_multi_effector": n_from_multi,
        "n_ion": sum(1 for row in rows if row["ion"]),
        "n_mapped_genome": sum(
            1 for row in rows if row["genome"] != GENOME_CATALOG),
        "n_catalog_genome": sum(
            1 for row in rows if row["genome"] == GENOME_CATALOG),
        "n_organisms": len({normalize_key(row["organism"]) for row in rows}),
        "n_tfs": len({normalize_tf_name(row["tf"]) for row in rows}),
        "n_effectors": len({normalize_key(row["effector"]) for row in rows}),
        "n_by_genome": _counter_dict(Counter(row["genome"] for row in rows)),
        "n_by_organism": _counter_dict(
            Counter(row["organism"] for row in rows)),
        "n_by_effector_type": _counter_dict(
            Counter(row["effector_type"] or "(empty)" for row in rows)),
        "n_by_source": _counter_dict(Counter(row["source"] for row in rows)),
    }

    warnings: list[str] = []
    if metrics["n_duplicates_removed"]:
        warnings.append(
            f"{metrics['n_duplicates_removed']} fila(s) duplicada(s) por "
            "(organism, tf, effector); se conservó una y se unió la evidencia.")
    if n_multi_input and split_effectors:
        warnings.append(
            f"{n_multi_input} fila(s) de entrada enumeraban varios efectores "
            f"separados por ';' o '|': se publicaron {n_from_multi} fila(s) "
            "canónicas y el valor original quedó en evidence.")
    if metrics["n_catalog_genome"]:
        warnings.append(
            f"{metrics['n_catalog_genome']} fila(s) con organismo fuera del "
            "mapa de especie: genome=__catalog__; no se inventa un genoma.")
    if metrics["n_ion"]:
        warnings.append(
            f"{metrics['n_ion']} fila(s) declaran un ion explícito: "
            "effector_type=ion.")
    if not rows:
        warnings.append(
            "La tabla de entrada no produjo filas: no se inventan efectores.")
    warnings.extend(RULES)

    tsv_path = out_dir / "effector_regprecise.tsv"
    summary_path = out_dir / "summary.json"
    write_tsv(tsv_path, rows)

    summary: dict[str, Any] = {
        "module": MODULE_ID,
        "claim_level": CLAIM_LEVEL,
        "status": STATUS,
        "is_local_curation": False,
        "is_inference": False,
        "inputs": {
            "regprecise": str(input_path),
            "regprecise_present": input_path.exists(),
            "expected_columns": [
                "organismo", "genome_id", "tf", "efector", "ruta", "fuente"],
        },
        "parameters": {
            "split_effectors": bool(split_effectors),
            "parse_ions": bool(parse_ions),
            "genome_catalog": GENOME_CATALOG,
            "dedupe_key": ["organism", "tf", "effector"],
            "genome_map": dict(GENOME_MAP),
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
            "No es curación local: publica filas ya curadas por RegPrecise.",
            "No se infiere el efector de un genoma ni se ejecuta homología.",
            "El genome_id de RegPrecise no es un ensamblado local: solo se "
            "conserva en evidence.",
            "El mapa de organismo a genoma es de especie; no demuestra que "
            "una cepa concreta tenga el mismo lazo.",
            "effector_type queda vacío cuando la fuente no declara el tipo; "
            "solo se marca ion si el texto lo declara con carga.",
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
    """Estado: la tabla de RegPrecise es obligatoria."""
    root = Path(data_root)
    input_path = root / REGPRECISE_PATH
    reasons: list[str] = []
    if not input_path.exists():
        reasons.append(f"Falta {REGPRECISE_PATH.as_posix()}.")
    detail = {
        "regprecise": str(input_path),
        "regprecise_present": input_path.exists(),
        "genome_catalog": GENOME_CATALOG,
    }
    return ModuleStatus(not reasons, tuple(reasons), detail=detail)


@credit("SRC:regprecise", role="efectores curados")
def run_fn(ctx: RunContext, _genome: Any = None) -> ModuleResult:
    """Publica el catálogo curado; no usa la especie activa."""
    config = dict(ctx.config or {})
    try:
        result = build(
            Path(ctx.data_root),
            Path(ctx.out_root) / MODULE_ID,
            split_effectors=bool(config.get("split_effectors", True)),
            parse_ions=bool(config.get("parse_ions", True)),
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
            "effector_regprecise": tsv,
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
        input_path = root / REGPRECISE_PATH
        input_path.parent.mkdir(parents=True, exist_ok=True)
        input_path.write_text(
            "organismo\tgenome_id\ttf\tefector\truta\tfuente\n"
            "Escherichia coli K-12\t511145\tFNR\tOxygen\t"
            "Energy metabolism\tregprecise\n"
            "Escherichia coli K-12\t511145\tFnr\tOxygen\t"
            "Energy metabolism\tregprecise\n"
            "Bacillus subtilis subsp. subtilis str. 168\t224308\tResD\t"
            "ResE; HPr, phosphocarrier protein\t"
            "Respiratory metabolism\tregprecise\n"
            "Organismo inventado\t999\tX\tZinc ion, (Zn2+)\t"
            "Zinc homeostasis\tregprecise\n",
            encoding="utf-8")
        result = build(root, Path(tmp) / "out")
        rows = result["rows"]
        assert result["metrics"]["n_input_rows"] == 4, rows
        assert len(rows) == 4, rows
        by_tf = {normalize_tf_name(row["tf"]): row for row in rows}
        fnr = by_tf["fnr"]
        assert fnr["genome"] == "ecoli_k12"
        assert fnr["claim_level"] == CLAIM_LEVEL
        assert fnr["status"] == STATUS
        assert fnr["reference_tf"] == "FNR"
        assert fnr["organism"] == "Escherichia coli K-12"
        assert fnr["source"] == SOURCE
        assert fnr["n_sources"] == "1"
        assert fnr["identity"] == fnr["coverage"] == fnr["evalue"] == ""
        resd = [row for row in rows if normalize_tf_name(row["tf"]) == "resd"]
        assert len(resd) == 2, resd
        assert {row["genome"] for row in resd} == {"subtilis"}
        assert {row["effector"] for row in resd} == {
            "ResE", "HPr, phosphocarrier protein"}
        assert all("effector_raw=" in row["evidence"] for row in resd)
        zinc = by_tf["x"]
        assert zinc["genome"] == GENOME_CATALOG
        assert zinc["ion"] == "Zn2+"
        assert zinc["effector_type"] == "ion"
        assert "regprecise_genome_id=999" in zinc["evidence"]
        assert Path(result["tsv"]).exists()
        assert Path(result["summary_path"]).exists()
    # Helpers puros.
    assert map_organism_to_genome("E. coli K-12") == "ecoli_k12"
    assert map_organism_to_genome("B. subtilis") == "subtilis"
    assert map_organism_to_genome("Clostridium difficile") == "cdifficile"
    assert map_organism_to_genome("Organismo inventado") == GENOME_CATALOG
    assert split_effectors("Adenine; Guanine") == ("Adenine", "Guanine")
    assert split_effectors("Zinc ion, (Zn2+)") == ("Zinc ion, (Zn2+)",)
    assert ion_from_effector("Zinc ion, (Zn2+)") == "Zn2+"
    assert ion_from_effector("Cadmium, ion (Cd2+)") == "Cd2+"
    assert ion_from_effector("Fe2+") == "Fe2+"
    assert ion_from_effector("Molybdate") == ""
    assert ion_from_effector("Iron ion, (Fe2+); Manganese ion, (Mn2+)") == ""
    assert normalize_tf_name(" FNR ") == "fnr"
    return ("effector_regprecise OK: mapa de especie, split, iones, dedupe y "
            "TSV canónico sin red")


MODULE = Module(
    id=MODULE_ID,
    name="Efectores curados de RegPrecise",
    summary="Publica los efectores TF curados de RegPrecise con mapa "
            "explícito de especie a genoma, deduplicación y procedencia; no "
            "infiere.",
    order=42,
    category="regulación",
    scope="catalog",
    modes=("catalog",),
    version="0.1.0",
    docs="modules/effector_regprecise/README.md",
    input_kind=None,
    run_label="Publicar efectores RegPrecise",
    options=(
        Option("split_effectors", "Separar efectores múltiples", "bool", True,
               help="Publica una fila por efector cuando RegPrecise enumera "
                    "varios con ';' o '|'; el valor original queda en "
                    "evidence."),
        Option("parse_ions", "Reconocer iones explícitos", "bool", True,
               help="Rellena ion y effector_type=ion solo cuando el texto "
                    "nombra una especie iónica con carga (Zn2+, Fe2+, ...)."),
    ),
    consumes=("regprecise_effectors",),
    produces=("effector_regprecise",),
    deliverable="effector_regprecise",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "segundos: solo lee una tabla curada",
)

__all__ = [
    "CANONICAL_COLUMNS", "CLAIM_LEVEL", "COLUMNS", "GENOME_ALIASES",
    "GENOME_CATALOG", "GENOME_MAP", "MODULE", "MODULE_ID", "REGPRECISE_PATH",
    "RULES", "SOURCE", "STATUS", "SourceRow", "build", "clean_markup",
    "dedupe", "ion_from_effector", "map_organism_to_genome", "normalize_key",
    "normalize_tf_name", "parse_records", "parse_regprecise", "run_fn",
    "selftest_fn", "split_effectors", "status_fn", "write_tsv",
]
