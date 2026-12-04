"""PWMs PRODORIC normalizadas por genoma.

Capa de datos: convierte las matrices curadas de PRODORIC
(``matrices.json.gz``) en una PWM log-odds por TF y genoma. Cruza el nombre
del TF con el inventario ``tf_candidates`` del genoma y solo publica TFs que
existen en ese inventario; no inventa organismos, genes ni TFs.

La entrada es una lista de matrices con ``name``, ``organism``, ``consensus``
y ``pwm`` (listas de cuentas A/C/G/T). La salida es un TSV por genoma con
``tf, width, consensus, pwm`` donde ``pwm`` es una matriz JSON ``width × 4``
en orden A/C/G/T.

Límites: una PWM log-odds no demuestra unión in vivo; una matriz de PRODORIC
es una referencia curada, no una verdad para un genoma nuevo. Las matrices con
hueco (``gap_pos >= 0``) se omiten porque el contrato de salida no representa
espaciadores variables.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import re
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "prodoric_pwms"
VERSION = "1.0.0"

#: Contrato exacto de ``pwms/<genoma>.tsv``.
COLUMNS: tuple[str, ...] = ("tf", "width", "consensus", "pwm")

BASES: tuple[str, ...] = ("A", "C", "G", "T")
#: Fondo uniforme usado por la PWM log-odds (0.25 por base).
BACKGROUND = 0.25

MATRICES_REL = Path("regulatory/external/prodoric/matrices.json.gz")
PWMS_REL = Path("regulatory/external/prodoric/pwms")
OUT_REL = Path("prodoric_pwms")
PROJECT_ROOT = Path(__file__).resolve().parents[2]

#: Mapeo especie PRODORIC → genoma local. Es deliberadamente explícito:
#: un organismo fuera de esta tabla no se asigna ni se aproxima.
ORGANISM_TO_GENOME: dict[str, str] = {
    "escherichia coli": "ecoli_k12",
    "bacillus subtilis": "subtilis",
    "pseudomonas aeruginosa": "paeruginosa",
    "staphylococcus aureus": "saureus",
    "mycobacterium tuberculosis": "mtb_h37rv",
    "vibrio cholerae": "vcholerae",
    "clostridioides difficile": "cdifficile",
}
GENOMES: tuple[str, ...] = tuple(ORGANISM_TO_GENOME.values())
GENOME_TO_ORGANISM: dict[str, str] = {
    "ecoli_k12": "Escherichia coli",
    "subtilis": "Bacillus subtilis",
    "paeruginosa": "Pseudomonas aeruginosa",
    "saureus": "Staphylococcus aureus",
    "mtb_h37rv": "Mycobacterium tuberculosis",
    "vcholerae": "Vibrio cholerae",
    "cdifficile": "Clostridioides difficile",
}

#: Sinónimos curados de TF. Se prueban solo si el nombre normalizado de la
#: matriz no está en el índice del genoma. Varios candidatos permiten que el
#: mismo alias resuelva al símbolo local (p. ej. ``NtrC`` → ``glnG`` en
#: *E. coli* y → ``ntrC`` en *P. aeruginosa*).
TF_ALIASES: dict[str, tuple[str, ...]] = {
    "ntrc": ("glnG", "ntrC"),
    "sigma54": ("rpoN",),
    "sigma28": ("fliA",),
    "emrr": ("mprA",),
    "dnaaatp": ("dnaA",),
    "dinr": ("lexA",),
    "yycf": ("walR",),
    "lrpleucin": ("lrp",),
    "rpoesige": ("rpoE", "algU"),
}

DEFAULTS: dict[str, Any] = {
    "pseudocount": 0.5,
    "include_deprecated": False,
}

_PARENTHETICAL = re.compile(r"\([^)]*\)")
_NON_ALNUM = re.compile(r"[^a-z0-9]+")


# ---------------------------------------------------------------------------
# Normalización
# ---------------------------------------------------------------------------
def _clean(value: Any) -> str:
    """Normaliza una celda: sin tabs, saltos de línea ni ``None``."""
    if value is None:
        return ""
    return re.sub(r"[\t\r\n]+", " ", str(value)).strip()


def _to_int(value: Any, default: int = 0) -> int:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default


def _counted(n: int, singular: str, plural: str) -> str:
    """``1 matriz`` / ``2 matrices`` sin duplicar el formato."""
    return f"{n} {singular if n == 1 else plural}"


def normalize_organism(organism: Any) -> str:
    """Nombre de organismo en minúsculas, con espacios colapsados."""
    if isinstance(organism, dict):
        organism = organism.get("name")
    return re.sub(r"\s+", " ", _clean(organism).casefold()).strip()


def organism_name(entry: dict[str, Any]) -> str:
    """Devuelve el nombre de organismo de una entrada, sea str o dict."""
    organism = entry.get("organism")
    if isinstance(organism, dict):
        return _clean(organism.get("name"))
    return _clean(organism)


def genome_for_organism(organism: Any) -> str | None:
    """Mapea una especie PRODORIC a un genoma local; ``None`` si no mapea.

    El mapeo es por especie. Se aceptan sufijos de cepa (``Escherichia coli
    K-12``) porque la tabla de destino es por especie, pero no se intenta
    adivinar una especie parecida.
    """
    text = normalize_organism(organism)
    if not text:
        return None
    if text in ORGANISM_TO_GENOME:
        return ORGANISM_TO_GENOME[text]
    for species, genome in ORGANISM_TO_GENOME.items():
        if text.startswith(species + " "):
            return genome
    return None


def normalize_tf_name(name: Any) -> str:
    """Clave de cruce de TF: minúsculas, sin paréntesis ni puntuación.

    ``Crp (22mer)``, ``CRP`` y ``crp`` comparten la clave ``crp``. Los alias
    se resuelven después contra el índice del genoma.
    """
    text = _clean(name).casefold()
    text = _PARENTHETICAL.sub(" ", text)
    text = text.replace("+", " ")
    return _NON_ALNUM.sub("", text)


# ---------------------------------------------------------------------------
# Entrada
# ---------------------------------------------------------------------------
def load_matrices(path: Path) -> list[dict[str, Any]]:
    """Carga la lista de matrices de PRODORIC (JSON o JSON.GZ)."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"no existe la tabla de matrices: {path}")
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        data = json.load(fh)
    if isinstance(data, dict):
        data = data.get("matrices") or data.get("data") or []
    if not isinstance(data, list):
        raise ValueError(f"{path}: se esperaba una lista de matrices")
    return [entry for entry in data if isinstance(entry, dict)]


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path or not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _write_if_changed(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        try:
            if path.read_text(encoding="utf-8") == text:
                return
        except OSError:
            pass
    path.write_text(text, encoding="utf-8")


def _write_table(path: Path, rows: Iterable[dict[str, Any]],
                 fieldnames: Sequence[str]) -> None:
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=fieldnames, delimiter="\t",
                            extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    _write_if_changed(path, buffer.getvalue())


def _write_json(path: Path, payload: Any) -> None:
    _write_if_changed(
        path, json.dumps(payload, ensure_ascii=False, indent=2) + "\n")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


# ---------------------------------------------------------------------------
# PWM
# ---------------------------------------------------------------------------
def _pwm_arrays(entry: dict[str, Any]) -> tuple[dict[str, list[float]], int] | None:
    """Valida y devuelve las cuatro listas de cuentas y su ancho."""
    pwm = entry.get("pwm")
    if not isinstance(pwm, dict):
        return None
    arrays: dict[str, list[float]] = {}
    for base in BASES:
        raw = pwm.get(base)
        if not isinstance(raw, (list, tuple)) or not raw:
            return None
        values: list[float] = []
        for item in raw:
            try:
                number = float(item)
            except (TypeError, ValueError):
                return None
            if not math.isfinite(number) or number < 0:
                return None
            values.append(number)
        arrays[base] = values
    width = len(arrays["A"])
    if width < 1 or any(len(values) != width for values in arrays.values()):
        return None
    return arrays, width


def _is_gapped(entry: dict[str, Any]) -> bool:
    pwm = entry.get("pwm") or {}
    return _to_int(pwm.get("gap_pos"), -1) >= 0


def counts_to_pwm(counts: dict[str, Sequence[float]],
                  pseudocount: float = DEFAULTS["pseudocount"],
                  background: float = BACKGROUND) -> list[list[float]]:
    """Convierte cuentas A/C/G/T en una PWM log-odds ``width × 4``.

    Cada columna se normaliza a probabilidad después de sumar
    ``pseudocount`` a las cuatro bases. El log-odds es ``log2(p / background)``
    con fondo uniforme ``background`` (0.25). Las columnas sin cuentas se
    resuelven por el pseudoconteo; con ``pseudocount=0`` una columna toda a
    cero es un error y la matriz se descarta.
    """
    if not math.isfinite(float(pseudocount)) or pseudocount < 0:
        raise ValueError("pseudocount debe ser un número >= 0")
    if not (0.0 < float(background) < 1.0):
        raise ValueError("background debe estar entre 0 y 1")
    widths = {len(counts[base]) for base in BASES}
    if len(widths) != 1:
        raise ValueError("las cuatro listas A/C/G/T deben tener el mismo ancho")
    width = widths.pop()
    matrix: list[list[float]] = []
    for index in range(width):
        values = [float(counts[base][index]) + float(pseudocount)
                  for base in BASES]
        total = sum(values)
        if total <= 0:
            raise ValueError("columna PWM sin cuentas y sin pseudoconteo")
        row = []
        for value in values:
            score = math.log2((value / total) / float(background))
            score = round(score, 4)
            row.append(0.0 if abs(score) < 0.00005 else score)
        matrix.append(row)
    return matrix


def consensus_from_counts(counts: dict[str, Sequence[float]]) -> str:
    """Consenso por base mayoritaria; empate en orden A, C, G, T."""
    width = len(counts["A"])
    letters = []
    for index in range(width):
        best = max(BASES, key=lambda base: counts[base][index])
        letters.append(best)
    return "".join(letters)


# ---------------------------------------------------------------------------
# Índice TF del genoma
# ---------------------------------------------------------------------------
def _record_score(record: dict[str, Any]) -> tuple[int, int, int]:
    return (
        int(bool(record.get("candidate"))),
        int(bool(record.get("gene"))),
        int(bool(record.get("gene_name"))),
    )


def load_genome_index(data_root: Path, genome: str
                      ) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Índice ``nombre normalizado → TF canónico`` para un genoma.

    La fuente de identidad es ``tf_candidates.tsv``. ``genes.tsv`` aporta
    ``gene_name``/``locus_tag`` cuando la tabla de candidatos no trae el
    símbolo (frecuente en genomas no modelo). No se indexan genes que no
    estén en ``tf_candidates``.
    """
    genes_path = Path(data_root) / "regulation" / genome / "genes.tsv"
    tf_path = Path(data_root) / "tf_candidates" / genome / "tf_candidates.tsv"
    genes = _read_tsv(genes_path)
    tf_rows = _read_tsv(tf_path)

    by_id: dict[str, dict[str, str]] = {}
    for row in genes:
        for key in ("gene_id", "locus_tag", "protein_id"):
            value = _clean(row.get(key))
            if value:
                by_id.setdefault(value, row)

    index: dict[str, dict[str, Any]] = {}
    for row in tf_rows:
        protein = _clean(row.get("protein_id"))
        gene = _clean(row.get("gene"))
        gene_row = by_id.get(protein) or by_id.get(gene) or {}
        gene_name = _clean(gene_row.get("gene_name"))
        locus_tag = _clean(gene_row.get("locus_tag"))
        gene_id = _clean(gene_row.get("gene_id"))
        canonical = gene or gene_name or locus_tag or gene_id or protein
        if not canonical:
            continue
        candidate_raw = _clean(row.get("tf_candidate")).casefold()
        candidate = candidate_raw in {"yes", "true", "1"}
        record = {
            "tf": canonical,
            "key": normalize_tf_name(canonical),
            "candidate": candidate,
            "tf_candidate": candidate_raw,
            "status": _clean(row.get("status")),
            "gene": gene or gene_name or locus_tag,
            "gene_name": gene_name,
            "protein_id": protein,
            "source": "tf_candidates",
        }
        for raw in (gene, gene_name, locus_tag, gene_id, protein):
            key = normalize_tf_name(raw)
            if not key:
                continue
            previous = index.get(key)
            if previous is None or _record_score(record) > _record_score(previous):
                index[key] = record

    detail = {
        "genes": str(genes_path),
        "tf_candidates": str(tf_path),
        "genes_present": genes_path.exists(),
        "tf_candidates_present": tf_path.exists(),
        "n_genes": len(genes),
        "n_tf_rows": len(tf_rows),
        "n_names": len(index),
    }
    return index, detail


def resolve_tf(name: Any, index: dict[str, dict[str, Any]]
               ) -> dict[str, Any] | None:
    """Resuelve un nombre PRODORIC contra el índice, probando alias."""
    key = normalize_tf_name(name)
    if not key:
        return None
    for candidate in (key, *TF_ALIASES.get(key, ())):
        canonical_key = normalize_tf_name(candidate)
        if canonical_key in index:
            return index[canonical_key]
    return None


# ---------------------------------------------------------------------------
# Construcción
# ---------------------------------------------------------------------------
def _rank_variant(variant: dict[str, Any]) -> tuple[Any, ...]:
    """Orden estable: matriz no deprecada, sin paréntesis, más ancha, id."""
    return (
        int(bool(variant.get("deprecated"))),
        int(bool(variant.get("has_parenthetical"))),
        -int(variant.get("width") or 0),
        int(variant.get("matrix_id") or 0),
        str(variant.get("source_name") or "").casefold(),
    )


def _prepare_variant(entry: dict[str, Any], match: dict[str, Any],
                     arrays: dict[str, list[float]], width: int,
                     pseudocount: float) -> dict[str, Any]:
    matrix = counts_to_pwm(arrays, pseudocount=pseudocount)
    raw_consensus = _clean(entry.get("consensus"))
    if len(raw_consensus) == width:
        consensus = raw_consensus
    else:
        consensus = consensus_from_counts(arrays)
    source_name = _clean(entry.get("name"))
    return {
        "tf": match["tf"],
        "tf_key": normalize_tf_name(match["tf"]),
        "source_name": source_name,
        "matrix_id": _to_int(entry.get("mx")),
        "width": width,
        "consensus": consensus,
        "pwm": matrix,
        "candidate": bool(match.get("candidate")),
        "status": _clean(match.get("status")),
        "protein_id": _clean(match.get("protein_id")),
        "deprecated": bool(entry.get("deprecated")),
        "has_parenthetical": bool(_PARENTHETICAL.search(source_name)),
        "consensus_matches_width": len(raw_consensus) == width,
    }


def _variant_note(variant: dict[str, Any]) -> dict[str, Any]:
    return {
        "source_name": variant["source_name"],
        "matrix_id": variant["matrix_id"],
        "width": variant["width"],
    }


def _build_genome(data_root: Path, out_root: Path, genome: str,
                  entries: Sequence[dict[str, Any]], pseudocount: float,
                  include_deprecated: bool
                  ) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    index, detail = load_genome_index(data_root, genome)
    counters: Counter[str] = Counter()
    variants: dict[str, list[dict[str, Any]]] = defaultdict(list)
    unmatched: list[dict[str, Any]] = []
    warnings: list[str] = []
    if not detail["tf_candidates_present"]:
        warnings.append("sin tf_candidates.tsv: ningún TF se puede cruzar")
    if not detail["genes_present"]:
        warnings.append("sin genes.tsv: los símbolos pueden quedar incompletos")

    for entry in entries:
        counters["n_matrices"] += 1
        if entry.get("deprecated") and not include_deprecated:
            counters["n_deprecated_skipped"] += 1
            continue
        if _is_gapped(entry):
            counters["n_gapped_skipped"] += 1
            continue
        arrays_width = _pwm_arrays(entry)
        if arrays_width is None:
            counters["n_invalid_skipped"] += 1
            continue
        arrays, width = arrays_width
        match = resolve_tf(entry.get("name"), index)
        if match is None:
            counters["n_unmatched"] += 1
            unmatched.append({
                "name": _clean(entry.get("name")),
                "matrix_id": _to_int(entry.get("mx")),
                "organism": organism_name(entry),
            })
            continue
        try:
            variant = _prepare_variant(
                entry, match, arrays, width, pseudocount)
        except (TypeError, ValueError, ZeroDivisionError):
            counters["n_invalid_skipped"] += 1
            continue
        if not variant["consensus_matches_width"]:
            counters["n_consensus_derived"] += 1
        variants[variant["tf_key"]].append(variant)

    rows: list[dict[str, Any]] = []
    tfs: list[dict[str, Any]] = []
    for key in sorted(variants):
        bucket = sorted(variants[key], key=_rank_variant)
        chosen = bucket[0]
        rows.append(chosen)
        tfs.append({
            "tf": chosen["tf"],
            "source_name": chosen["source_name"],
            "matrix_id": chosen["matrix_id"],
            "width": chosen["width"],
            "candidate": chosen["candidate"],
            "status": chosen["status"],
            "protein_id": chosen["protein_id"],
            "variants": [_variant_note(item) for item in bucket],
        })
    rows.sort(key=lambda row: str(row["tf"]).casefold())
    tfs.sort(key=lambda row: str(row["tf"]).casefold())

    n_variants = sum(len(bucket) for bucket in variants.values())
    n_rows = len(rows)
    n_candidate = sum(1 for row in rows if row["candidate"])
    if not rows:
        warnings.append("0 TF cruzados: no se inventa ninguna PWM")
    if counters["n_gapped_skipped"]:
        omitted = ("omitida" if counters["n_gapped_skipped"] == 1
                   else "omitidas")
        warnings.append(
            f"{_counted(counters['n_gapped_skipped'], 'matriz', 'matrices')} "
            f"con hueco {omitted} (el contrato no representa espaciadores)")
    if counters["n_unmatched"]:
        warnings.append(
            f"{_counted(counters['n_unmatched'], 'matriz', 'matrices')} "
            "sin TF en tf_candidates")
    if counters["n_invalid_skipped"]:
        warnings.append(
            f"{_counted(counters['n_invalid_skipped'], 'matriz', 'matrices')} "
            "con PWM inválida")

    summary = {
        "genome": genome,
        "organism": GENOME_TO_ORGANISM.get(genome, ""),
        "inputs": detail,
        "n_matrices": counters["n_matrices"],
        "n_deprecated_skipped": counters["n_deprecated_skipped"],
        "n_gapped_skipped": counters["n_gapped_skipped"],
        "n_invalid_skipped": counters["n_invalid_skipped"],
        "n_unmatched": counters["n_unmatched"],
        "n_matched_variants": n_variants,
        "n_rows": n_rows,
        "n_deduped": n_variants - n_rows,
        "n_candidate_rows": n_candidate,
        "n_non_candidate_rows": n_rows - n_candidate,
        "n_consensus_derived": counters["n_consensus_derived"],
        "tfs": tfs,
        "unmatched": sorted(
            unmatched, key=lambda row: (row["name"].casefold(),
                                        row["matrix_id"])),
        "warnings": warnings,
        "outputs": {
            "tsv": str(Path(data_root) / PWMS_REL / f"{genome}.tsv"),
            "summary": str(Path(out_root) / OUT_REL / genome / "summary.json"),
        },
    }
    return summary, rows


def _write_pwm_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> None:
    payload = [{
        "tf": row["tf"],
        "width": row["width"],
        "consensus": row["consensus"],
        "pwm": json.dumps(row["pwm"], ensure_ascii=False,
                          separators=(",", ":")),
    } for row in rows]
    _write_table(path, payload, COLUMNS)


def _write_outputs(data_root: Path, out_root: Path,
                   summaries: dict[str, dict[str, Any]],
                   rows_by_genome: dict[str, list[dict[str, Any]]],
                   aggregate: dict[str, Any]) -> None:
    pwms_dir = Path(data_root) / PWMS_REL
    pwms_dir.mkdir(parents=True, exist_ok=True)
    for genome, rows in rows_by_genome.items():
        _write_pwm_tsv(pwms_dir / f"{genome}.tsv", rows)
        _write_json(Path(out_root) / OUT_REL / genome / "summary.json",
                    summaries[genome])
    _write_json(Path(out_root) / OUT_REL / "summary.json", aggregate)


_TOTAL_KEYS = (
    "n_matrices", "n_deprecated_skipped", "n_gapped_skipped",
    "n_invalid_skipped", "n_unmatched", "n_matched_variants", "n_rows",
    "n_deduped", "n_candidate_rows", "n_non_candidate_rows",
    "n_consensus_derived",
)


def build(data_root: Path, out_root: Path, *,
          genomes: Sequence[str] | None = None,
          write: bool = False,
          pseudocount: float = DEFAULTS["pseudocount"],
          include_deprecated: bool = DEFAULTS["include_deprecated"],
          matrices_path: Path | None = None) -> dict[str, Any]:
    """Construye (y opcionalmente escribe) las PWMs por genoma.

    ``write=False`` es un *dry-run*: calcula todo pero no toca ``data/`` ni
    ``out/``. La escritura en ``data/regulatory/external/prodoric/pwms/`` es
    una capa de datos derivada y solo ocurre con ``write=True`` o al ejecutar
    el módulo desde la GUI/CLI con ``--write``.
    """
    data_root = Path(data_root)
    out_root = Path(out_root)
    if genomes is None:
        selected = list(GENOMES)
    else:
        selected = []
        for value in genomes:
            genome = str(value)
            if genome not in GENOMES:
                raise ValueError(
                    f"genoma sin organismo PRODORIC mapeado: {genome!r}; "
                    f"mapeados: {', '.join(GENOMES)}")
            if genome not in selected:
                selected.append(genome)

    if matrices_path is None:
        source_path = data_root / MATRICES_REL
    else:
        source_path = Path(matrices_path).expanduser()
        if not source_path.is_absolute():
            if source_path.exists():
                source_path = source_path.resolve()
            else:
                source_path = data_root / source_path

    entries = load_matrices(source_path)
    by_genome: dict[str, list[dict[str, Any]]] = defaultdict(list)
    unknown: Counter[str] = Counter()
    for entry in entries:
        genome = genome_for_organism(entry.get("organism"))
        if genome is None:
            unknown[organism_name(entry) or "(sin organismo)"] += 1
            continue
        if genome in selected:
            by_genome[genome].append(entry)

    summaries: dict[str, dict[str, Any]] = {}
    rows_by_genome: dict[str, list[dict[str, Any]]] = {}
    explicit = genomes is not None
    for genome in selected:
        entries_for_genome = by_genome.get(genome, [])
        # En modo automático no se inventan archivos vacíos para genomas que
        # ni siquiera aparecen en la fuente. Si el genoma se pidió de forma
        # explícita, sí se documenta su cero.
        if not entries_for_genome and not explicit:
            continue
        summary, rows = _build_genome(
            data_root, out_root, genome, entries_for_genome,
            pseudocount, include_deprecated)
        summaries[genome] = summary
        rows_by_genome[genome] = rows

    totals: dict[str, Any] = {
        key: sum(summary[key] for summary in summaries.values())
        for key in _TOTAL_KEYS
    }
    totals["n_genomes"] = len(summaries)
    totals["n_unknown_organisms"] = sum(unknown.values())
    totals["n_unknown_organism_labels"] = len(unknown)

    warnings: list[str] = []
    if unknown:
        warnings.append(
            f"{_counted(sum(unknown.values()), 'matriz', 'matrices')} de "
            f"{_counted(len(unknown), 'organismo', 'organismos')} sin mapeo; "
            "no se asignan")
    for genome, summary in summaries.items():
        for message in summary["warnings"]:
            warnings.append(f"{genome}: {message}")
    if totals["n_rows"] == 0:
        warnings.append("no se generó ninguna PWM: revisar tf_candidates")

    result: dict[str, Any] = {
        "module": MODULE_ID,
        "version": VERSION,
        "params": {
            "pseudocount": float(pseudocount),
            "include_deprecated": bool(include_deprecated),
            "background": BACKGROUND,
            "order": "A,C,G,T",
            "log_base": 2,
        },
        "source": {
            "matrices": str(source_path),
            "sha256": sha256_file(source_path),
            "n_matrices": len(entries),
            "n_selected": sum(summary["n_matrices"]
                              for summary in summaries.values()),
        },
        "genomes": summaries,
        "totals": totals,
        "unmapped_organisms": dict(sorted(unknown.items())),
        "warnings": warnings,
        "outputs": {
            "data_dir": str(data_root / PWMS_REL),
            "out_dir": str(out_root / OUT_REL),
            "summary": str(out_root / OUT_REL / "summary.json"),
        },
    }
    if write:
        _write_outputs(data_root, out_root, summaries, rows_by_genome, result)
    return result


# ---------------------------------------------------------------------------
# Contrato de módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    data_root = Path(data_root)
    matrices = data_root / MATRICES_REL
    inventory = {
        genome: {
            "genes": str(data_root / "regulation" / genome / "genes.tsv"),
            "tf_candidates": str(
                data_root / "tf_candidates" / genome / "tf_candidates.tsv"),
            "genes_present": (data_root / "regulation" / genome /
                              "genes.tsv").exists(),
            "tf_candidates_present": (
                data_root / "tf_candidates" / genome /
                "tf_candidates.tsv").exists(),
        }
        for genome in GENOMES
    }
    ready = sum(1 for item in inventory.values()
                if item["genes_present"] and item["tf_candidates_present"])
    reasons: list[str] = []
    if not matrices.exists():
        reasons.append(f"falta {MATRICES_REL.as_posix()}")
    if ready == 0:
        reasons.append("faltan genes.tsv/tf_candidates.tsv para los genomas "
                       "mapeados")
    return ModuleStatus(
        available=not reasons,
        reasons=tuple(reasons),
        detail={
            "matrices": str(matrices),
            "matrices_present": matrices.exists(),
            "genomes_with_inventory": ready,
            "genomes": inventory,
            "pwms_dir": str(data_root / PWMS_REL),
            "out_dir": str(OUT_REL),
        },
    )


@credit("SRC:prodoric", role="PWMs curadas")
def run_fn(ctx: RunContext, genome: str = "") -> ModuleResult:
    # Es una capa de catálogo: el genoma activo no limita la conversión. Se
    # recorren todos los genomas mapeados que aparezcan en la fuente; el
    # recorte por genoma queda para la CLI (``--genome``).
    config = ctx.config or {}
    params = {key: config.get(key, value) for key, value in DEFAULTS.items()}
    warnings: list[str] = []
    if genome and genome not in GENOMES:
        warnings.append(
            f"genoma {genome!r} sin organismo PRODORIC mapeado; "
            f"se procesan los {len(GENOMES)} genomas mapeados")
    try:
        result = build(ctx.data_root, ctx.out_root, genomes=None,
                       write=True, **params)
    except Exception as exc:  # noqa: BLE001 - la GUI recibe el error
        return ModuleResult(MODULE_ID, False, error=str(exc))

    totals = result["totals"]
    outputs: dict[str, Path] = {
        "pwms_dir": Path(ctx.data_root) / PWMS_REL,
        "summary": Path(ctx.out_root) / OUT_REL / "summary.json",
    }
    for name in result["genomes"]:
        outputs[f"summary_{name}"] = (
            Path(ctx.out_root) / OUT_REL / name / "summary.json")
    return ModuleResult(
        MODULE_ID, True,
        outputs=outputs,
        metrics={
            "n_genomes": totals["n_genomes"],
            "n_rows": totals["n_rows"],
            "n_matched_variants": totals["n_matched_variants"],
            "n_unmatched": totals["n_unmatched"],
            "n_deprecated_skipped": totals["n_deprecated_skipped"],
            "n_gapped_skipped": totals["n_gapped_skipped"],
            "n_unknown_organisms": totals["n_unknown_organisms"],
        },
        warnings=warnings + list(result.get("warnings") or []),
    )


def _selftest_fixture(root: Path) -> tuple[Path, Path]:
    data = root / "data"
    out = root / "out"
    _write_table(
        data / "regulation" / "ecoli_k12" / "genes.tsv",
        [
            {"genome": "ecoli_k12", "contig": "c", "start": "1",
             "end": "100", "strand": "+", "gene_id": "P1",
             "locus_tag": "b0001", "gene_name": "crp"},
            {"genome": "ecoli_k12", "contig": "c", "start": "101",
             "end": "200", "strand": "+", "gene_id": "P2",
             "locus_tag": "b0002", "gene_name": "glnG"},
            {"genome": "ecoli_k12", "contig": "c", "start": "201",
             "end": "300", "strand": "+", "gene_id": "P3",
             "locus_tag": "b0003", "gene_name": "gapTF"},
        ],
        ("genome", "contig", "start", "end", "strand", "gene_id",
         "locus_tag", "gene_name"),
    )
    _write_table(
        data / "tf_candidates" / "ecoli_k12" / "tf_candidates.tsv",
        [
            {"genome": "ecoli_k12", "protein_id": "P1", "gene": "crp",
             "tf_candidate": "yes", "status": "candidate"},
            {"genome": "ecoli_k12", "protein_id": "P2", "gene": "glnG",
             "tf_candidate": "yes", "status": "candidate"},
            {"genome": "ecoli_k12", "protein_id": "P3", "gene": "gapTF",
             "tf_candidate": "no", "status": "not_candidate"},
        ],
        ("genome", "protein_id", "gene", "tf_candidate", "status"),
    )

    def entry(name: str, organism: str, consensus: str,
              counts: dict[str, list[float]], *, mx: int,
              deprecated: bool = False, gap: int = -1) -> dict[str, Any]:
        pwm = {base: list(counts[base]) for base in BASES}
        pwm.update({"gap_pos": gap, "gap_min": -1, "gap_max": -1})
        return {
            "mx": mx, "name": name, "organism": {"name": organism},
            "consensus": consensus, "pwm": pwm, "deprecated": deprecated,
        }

    four = {
        "A": [4.0, 0.0, 0.0, 0.0],
        "C": [0.0, 4.0, 0.0, 0.0],
        "G": [0.0, 0.0, 4.0, 0.0],
        "T": [0.0, 0.0, 0.0, 4.0],
    }
    variant = {
        "A": [2.0, 0.0, 0.0, 0.0],
        "C": [0.0, 2.0, 0.0, 0.0],
        "G": [0.0, 0.0, 2.0, 0.0],
        "T": [0.0, 0.0, 0.0, 2.0],
    }
    tri = {"A": [2.0, 2.0, 2.0], "C": [0.0, 0.0, 0.0],
           "G": [0.0, 0.0, 0.0], "T": [0.0, 0.0, 0.0]}
    bad = {"A": [1.0, 1.0, 1.0, 1.0], "C": [1.0, 1.0, 1.0],
           "G": [1.0, 1.0, 1.0, 1.0], "T": [1.0, 1.0, 1.0, 1.0]}
    matrices = [
        entry("Crp", "Escherichia coli", "ACGT", four, mx=1),
        entry("Crp (22mer)", "Escherichia coli", "ACGT", variant, mx=2),
        entry("NtrC", "Escherichia coli", "AAA", tri, mx=3),
        entry("GapTF", "Escherichia coli", "ACGT", four, mx=4, gap=2),
        entry("OldTF", "Escherichia coli", "ACGT", four, mx=5,
              deprecated=True),
        entry("BadTF", "Escherichia coli", "ACGT", bad, mx=6),
        entry("Unknown", "Organismo inventado", "ACGT", four, mx=7),
    ]
    matrices_path = data / MATRICES_REL
    matrices_path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(matrices_path, "wt", encoding="utf-8") as fh:
        json.dump(matrices, fh)
    return data, out


def selftest_fn() -> str:
    with tempfile.TemporaryDirectory(prefix="prodoric_pwms_selftest_") as tmp:
        data, out = _selftest_fixture(Path(tmp))
        result = build(data, out, genomes=["ecoli_k12"], write=True)
        summary = result["genomes"]["ecoli_k12"]
        assert summary["n_matrices"] == 6, summary
        assert summary["n_deprecated_skipped"] == 1, summary
        assert summary["n_gapped_skipped"] == 1, summary
        assert summary["n_invalid_skipped"] == 1, summary
        assert summary["n_rows"] == 2, summary
        assert summary["n_deduped"] == 1, summary
        tsv = data / PWMS_REL / "ecoli_k12.tsv"
        rows = _read_tsv(tsv)
        assert [row["tf"] for row in rows] == ["crp", "glnG"], rows
        assert tuple(rows[0]) == COLUMNS
        pwm = json.loads(rows[0]["pwm"])
        assert len(pwm) == 4 and all(len(row) == 4 for row in pwm), pwm
        assert int(rows[0]["width"]) == 4
        first_run = tsv.read_bytes()
        build(data, out, genomes=["ecoli_k12"], write=True)
        assert tsv.read_bytes() == first_run, "la segunda corrida no es idempotente"
        assert result["unmapped_organisms"] == {"Organismo inventado": 1}
    return ("prodoric_pwms OK: cruce crp/NtrC→glnG, hueco/deprecada/Inválida "
            "omitidas, organismo desconocido sin asignar e idempotencia")


MODULE = Module(
    id=MODULE_ID,
    name="PWMs PRODORIC por especie",
    summary=("Convierte matrices curadas de PRODORIC en PWMs log-odds por "
             "genoma, cruzando el nombre TF con tf_candidates; capa de datos, "
             "sin inventar organismos ni TFs."),
    order=46,
    category="regulación",
    scope="catalog",
    modes=("catalog",),
    version=VERSION,
    consumes=("genes", "tf_candidates"),
    produces=("prodoric_pwms",),
    options=(
        Option("pseudocount", "Pseudoconteo por base", "float",
               DEFAULTS["pseudocount"], min=0.0, max=10.0, step=0.1,
               help="Se suma a A/C/G/T antes de normalizar cada columna."),
        Option("include_deprecated", "Incluir matrices deprecadas", "bool",
               DEFAULTS["include_deprecated"], advanced=True,
               help="PRODORIC marca 55 matrices como deprecadas; casi todas "
                    "están vacías."),
    ),
    docs="modules/prodoric_pwms/README.md",
    run_label="Construir PWMs PRODORIC",
    deliverable="prodoric_pwms",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda _cfg: "segundos: solo JSON local y tablas TSV",
)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Convierte matrices PRODORIC en PWMs por genoma. "
                    "Sin --write solo calcula y muestra conteos.")
    parser.add_argument("--data-root", type=Path,
                        default=PROJECT_ROOT / "data")
    parser.add_argument("--out-root", type=Path,
                        default=PROJECT_ROOT / "out")
    parser.add_argument("--matrices", type=Path, default=None,
                        help="matrices.json.gz alternativo")
    parser.add_argument("--genome", action="append", dest="genomes",
                        default=None,
                        help="genoma mapeado (repetible); por defecto, los 7")
    parser.add_argument("--pseudocount", type=float,
                        default=DEFAULTS["pseudocount"])
    parser.add_argument("--include-deprecated", action="store_true")
    parser.add_argument("--write", action="store_true",
                        help="escribe data/regulatory/external/prodoric/pwms/ "
                             "y los resúmenes en out/")
    parser.add_argument("--json", action="store_true",
                        help="imprime el resultado completo en JSON")
    args = parser.parse_args(argv)

    try:
        result = build(
            args.data_root, args.out_root, genomes=args.genomes,
            write=args.write, pseudocount=args.pseudocount,
            include_deprecated=args.include_deprecated,
            matrices_path=args.matrices,
        )
    except (FileNotFoundError, ValueError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
        return 0

    totals = result["totals"]
    print(f"PRODORIC: {result['source']['n_matrices']} matrices · "
          f"{totals['n_genomes']} genomas · {totals['n_rows']} PWMs · "
          f"{totals['n_unmatched']} sin TF · "
          f"{totals['n_gapped_skipped']} con hueco")
    for genome, summary in result["genomes"].items():
        print(f"  {genome:12s} matrices={summary['n_matrices']:3d} "
              f"pwms={summary['n_rows']:3d} "
              f"unmatched={summary['n_unmatched']:3d} "
              f"deprecadas={summary['n_deprecated_skipped']:2d} "
              f"hueco={summary['n_gapped_skipped']:2d}")
    if args.write:
        print(f"escrito: {result['outputs']['data_dir']} · "
              f"{result['outputs']['summary']}")
    else:
        print("dry-run: no se escribió data/; usa --write para materializar")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
