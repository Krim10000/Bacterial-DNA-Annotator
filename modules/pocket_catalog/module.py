"""Catálogo de pockets ya calculados para integrarlos al catálogo de efectores.

Este módulo **no ejecuta P2Rank ni fpocket** y **no reescribe** ``data/``.
Indexa los TSV de P2Rank que ya existen, los normaliza al esquema de
``pocket_candidates_enriched.tsv`` y calcula el pLDDT local de cada pocket
leyendo el B-factor de los PDB AFDB K-12 ya descargados.

Salidas (bajo ``ctx.out_root``; nunca bajo ``data_root``)::

    out/pocket_catalog/<genome>/pockets.tsv
    out/pocket_catalog/<genome>/structure_identity.tsv
    out/pocket_catalog/summary.json

Reglas deliberadamente conservadoras:

- ``p2rank_rank`` se normaliza a ``pocket_rank`` (``" 1.0 "`` -> ``"1"``);
  ``score`` debe ser numérico o la fila se descarta y se cuenta.
- ``evidence="p2rank"`` y ``status="pocket_only"``: geometría, no función.
- ``ligand``, ``foldseek_top`` y ``uniprot_feature_types`` quedan en
  ``not_available``: esta capa no consulta AlphaFill, Foldseek ni UniProt y no
  convierte una cavidad en metal o ligando.
- ``tier`` registra el panel de origen (``priority`` o ``k12``); no es el tier
  global A/B/C del catálogo, que no está en las entradas.
- ``identity=1.0`` y ``coverage=1.0`` solo para una accesión AFDB K-12 que
  coincide exactamente con ``genes.tsv`` (acc -> gene_id) y cuyo PDB tiene CA.
  En cualquier otro caso la identidad queda vacía y el join curado se niega.

El catálogo es *cache-first*: si faltan fuentes, se informa en ``summary.json``
y en ``ModuleStatus``; no se inventan filas ni se completan datos externos.
"""
from __future__ import annotations

import csv
import json
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "pocket_catalog"
VERSION = "1.0.0"
PROJECT_ROOT = Path(__file__).resolve().parents[2]

#: Contrato exacto de la tabla de pockets, en este orden.
POCKET_COLUMNS: tuple[str, ...] = (
    "accession", "tier", "genome", "protein_id", "pocket_rank", "score",
    "probability", "residues", "ligand", "foldseek_top",
    "uniprot_feature_types", "evidence", "confidence", "status",
    "local_plddt_mean", "local_plddt_min", "local_plddt_max",
    "local_class", "local_n_found",
)

#: Contrato exacto de la tabla de identidad, en este orden.
IDENTITY_COLUMNS: tuple[str, ...] = (
    "accession", "genome", "protein_id", "identity", "coverage",
    "curated_join_allowed", "source", "evidence",
)

#: Centinela del catálogo enriquecido para un dato que no se midió.
NA = "not_available"

OUT_NAME = "pocket_catalog"
AFDB_TEMPLATE = Path("structures") / "afdb" / "{genome}"
GENES_TEMPLATE = Path("regulation") / "{genome}" / "genes.tsv"

#: Clases de pLDDT local; las mismas de ``scripts/sigma/108_local_plddt.py``.
LOCAL_CLASSES: tuple[str, ...] = ("high", "medium", "low", NA)


@dataclass(frozen=True)
class PocketSource:
    """Una tabla de P2Rank ya calculada y el panel del que procede."""

    key: str
    tier: str
    path: Path


#: Fuentes por genoma. Solo K-12 tiene pockets calculados en ``results/``.
DEFAULT_SOURCES: dict[str, tuple[PocketSource, ...]] = {
    "ecoli_k12": (
        PocketSource(
            "priority", "priority",
            Path("results/pockets_k12_priority/pockets/pockets.tsv"),
        ),
        PocketSource(
            "k12", "k12",
            Path("results/pockets_k12/pockets/pockets.tsv"),
        ),
    ),
}

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_NOISE = frozenset({
    "", "na", "n/a", "nan", "none", "null", "unknown", "not_available",
    "not available", "-", "--", "sin_dato",
})


# ---------------------------------------------------------------------------
# Utilidades de texto, números y TSV
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    """Texto de una celda sin tabs, saltos ni espacios repetidos."""
    return " ".join(
        str(value or "").replace("\t", " ").replace("\n", " ")
        .replace("\r", " ").split())


def _clean(value: Any) -> str:
    """Como ``_text`` pero convierte centinelas en cadena vacía."""
    text = _text(value)
    return "" if text.casefold() in _NOISE else text


def _accession(value: Any) -> str:
    return _clean(value).upper()


def normalize_rank(value: Any) -> str:
    """Normaliza ``1``, ``1.0`` y ``" 1 "`` al mismo texto (``"1"``)."""
    text = _clean(value)
    try:
        return str(int(float(text)))
    except (TypeError, ValueError, OverflowError):
        return text


def _rank_int(value: Any) -> int | None:
    text = normalize_rank(value)
    try:
        return int(text)
    except (TypeError, ValueError, OverflowError):
        return None


def _to_float(value: Any) -> float | None:
    try:
        number = float(_clean(value))
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _number_text(value: float) -> str:
    """Representación numérica estable (``25.61``, ``3.3``, ``0.908``)."""
    return str(value)


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV; devuelve ``[]`` si el archivo no existe."""
    path = Path(path)
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        rows = []
        for row in csv.DictReader(fh, delimiter="\t"):
            if any(_text(value) for value in row.values()):
                rows.append({str(k or ""): v for k, v in row.items()})
        return rows


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              columns: Sequence[str]) -> None:
    """Escribe el contrato exacto; crea el directorio si falta."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(columns), delimiter="\t",
            lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "")
                             for column in columns})


# ---------------------------------------------------------------------------
# PDB: pLDDT local desde B-factor
# ---------------------------------------------------------------------------
def parse_ca_bfactors(pdb_text: str) -> dict[tuple[str, int], float]:
    """``{(chain, resseq): B-factor}`` usando CA (o el primer átomo).

    Misma regla que ``scripts/sigma/108_local_plddt.py``: el CA manda y, si un
    residuo no tiene CA, se conserva el primer átomo visto.
    """
    out: dict[tuple[str, int], float] = {}
    for line in (pdb_text or "").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        try:
            atom = line[12:16].strip()
            chain = line[21].strip()
            resi = int(line[22:26])
            bfactor = float(line[60:66])
        except (ValueError, IndexError):
            continue
        if atom == "CA" or (chain, resi) not in out:
            out[(chain, resi)] = bfactor
    return out


def parse_residues(value: Any) -> list[tuple[str, int]]:
    """Parsea ``A_109 A_110`` a ``[("A", 109), ("A", 110)]``."""
    residues: list[tuple[str, int]] = []
    for token in _text(value).replace(",", " ").split():
        chain, _, number = token.rpartition("_")
        try:
            residues.append((chain, int(number)))
        except ValueError:
            continue
    return residues


def classify_local(values: Iterable[float]) -> str:
    """Clasifica el pLDDT local; acepta escala 0-1 (ESMFold) o 0-100."""
    values = list(values)
    if not values:
        return NA
    mean = sum(values) / len(values)
    if mean <= 1.5:
        mean *= 100.0
    if mean >= 80:
        return "high"
    if mean >= 70:
        return "medium"
    return "low"


def _rounded(value: float) -> str:
    return str(round(value, 2))


def local_plddt(residues_text: Any,
                bfactors: Mapping[tuple[str, int], float]) -> dict[str, Any]:
    """Columnas locales de un pocket; nunca inventa pLDDT si falta el átomo."""
    residues = parse_residues(residues_text)
    values = [bfactors[item] for item in residues if item in bfactors]
    if not values:
        return {
            "local_plddt_mean": NA,
            "local_plddt_min": NA,
            "local_plddt_max": NA,
            "local_class": NA,
            "local_n_found": 0,
        }
    return {
        "local_plddt_mean": _rounded(sum(values) / len(values)),
        "local_plddt_min": _rounded(min(values)),
        "local_plddt_max": _rounded(max(values)),
        "local_class": classify_local(values),
        "local_n_found": len(values),
    }


def read_pdb_bfactors(path: Path) -> dict[tuple[str, int], float]:
    """B-factors de un PDB; ``{}`` si no se puede leer."""
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return {}
    return parse_ca_bfactors(text)


def _pdb_has_ca(path: Path) -> bool:
    """True si el PDB tiene al menos un CA; evita validar archivos vacíos."""
    try:
        with Path(path).open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                    return True
    except OSError:
        return False
    return False


# ---------------------------------------------------------------------------
# genes.tsv: accession -> protein_id
# ---------------------------------------------------------------------------
def load_genes(path: Path) -> tuple[dict[str, list[dict[str, str]]], int]:
    """Índice ``ACCESO -> filas`` de genes.tsv; devuelve ``(índice, n_filas)``."""
    rows = read_tsv(path)
    index: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        accession = _accession(
            row.get("acc") or row.get("accession") or row.get("uniprot"))
        if accession:
            index[accession].append(row)
    return dict(index), len(rows)


def _gene_protein_id(row: Mapping[str, Any]) -> str:
    return (_clean(row.get("gene_id")) or _clean(row.get("protein_id")))


def resolve_gene(index: Mapping[str, list[dict[str, str]]], accession: str,
                 genome: str) -> tuple[str, str]:
    """Resuelve ``accession -> protein_id`` y explica el motivo si no puede.

    Solo acepta una fila del genoma pedido con un ``gene_id`` no vacío y no
    ambiguo. Un fallo devuelve ``("", motivo)``; nunca adivina.
    """
    accession = _accession(accession)
    if not accession:
        return "", "accession_vacia"
    entries = index.get(accession, [])
    if not entries:
        return "", "accession_ausente_en_genes"
    same_genome = [row for row in entries
                   if _clean(row.get("genome")) == genome]
    if not same_genome:
        return "", "genoma_no_coincide"
    protein_ids = [_gene_protein_id(row) for row in same_genome]
    if any(not protein_id for protein_id in protein_ids):
        return "", "sin_protein_id"
    unique = list(dict.fromkeys(protein_ids))
    if len(unique) > 1:
        return "", "protein_id_ambiguo"
    return unique[0], "accession_gene_exact"


# ---------------------------------------------------------------------------
# Filas de pockets e identidad
# ---------------------------------------------------------------------------
def parse_pocket_row(raw: Mapping[str, Any], *, tier: str, genome: str,
                     genes: Mapping[str, list[dict[str, str]]]
                     ) -> tuple[dict[str, Any] | None, str]:
    """Normaliza una fila P2Rank al contrato; ``(None, motivo)`` si no sirve."""
    accession = _accession(raw.get("structure") or raw.get("accession"))
    if not accession:
        return None, "sin_accession"
    rank = normalize_rank(raw.get("p2rank_rank") or raw.get("pocket_rank"))
    if _rank_int(rank) is None:
        return None, "rank_no_numerico"
    score = _to_float(raw.get("p2rank_score") or raw.get("score"))
    if score is None:
        return None, "score_no_numerico"
    probability = _to_float(raw.get("probability"))
    protein_id, gene_reason = resolve_gene(genes, accession, genome)
    row = {
        "accession": accession,
        "tier": tier,
        "genome": genome,
        "protein_id": protein_id,
        "pocket_rank": rank,
        "score": _number_text(score),
        "probability": (_number_text(probability)
                        if probability is not None else NA),
        "residues": _clean(raw.get("residues")) or NA,
        "ligand": NA,
        "foldseek_top": NA,
        "uniprot_feature_types": NA,
        "evidence": "p2rank",
        "confidence": "low",
        "status": "pocket_only",
        "_gene_reason": gene_reason,
    }
    return row, ""


def _conflicts(first: Mapping[str, Any], second: Mapping[str, Any]) -> bool:
    """Dos fuentes describen el mismo pocket con datos de P2Rank distintos."""
    return any(_text(first.get(key)) != _text(second.get(key))
               for key in ("score", "probability", "residues"))


def _identity_row(accession: str, *, genome: str,
                  genes: Mapping[str, list[dict[str, str]]],
                  afdb_dir: Path) -> dict[str, str]:
    """Una fila de identidad; ``identity`` solo si la correspondencia es exacta."""
    accession = _accession(accession)
    protein_id, gene_reason = resolve_gene(genes, accession, genome)
    pdb = afdb_dir / f"{accession}.pdb"
    if not protein_id:
        evidence = gene_reason
    elif not pdb.is_file():
        evidence = "sin_pdb_afdb_k12"
    elif not _pdb_has_ca(pdb):
        evidence = "pdb_sin_ca"
    else:
        evidence = "accession_gene_exact"
    exact = evidence == "accession_gene_exact"
    return {
        "accession": accession,
        "genome": genome,
        "protein_id": protein_id,
        "identity": "1.0" if exact else "",
        "coverage": "1.0" if exact else "",
        "curated_join_allowed": "yes" if exact else "no",
        "source": "afdb_k12",
        "evidence": evidence,
    }


def _rel(path: Path, project_root: Path) -> str:
    try:
        return str(Path(path).resolve().relative_to(project_root.resolve()))
    except (ValueError, OSError):
        return str(path)


def _guard_output(data_root: Path, out_root: Path) -> None:
    """Impide que una corrida escriba dentro de ``data/``."""
    try:
        data = data_root.resolve()
        out = out_root.resolve()
    except OSError as exc:  # pragma: no cover - defensivo
        raise ValueError(f"ruta inválida: {exc}") from exc
    if out == data or data in out.parents:
        raise ValueError(
            f"out_root={out_root} está dentro de data_root={data_root}; "
            "este módulo no escribe en data/.")


def _as_source(item: Any, position: int) -> PocketSource:
    if isinstance(item, PocketSource):
        return item
    if isinstance(item, Mapping):
        path = Path(str(item.get("path", "")))
        key = str(item.get("key") or path.stem or f"source{position}")
        return PocketSource(key, str(item.get("tier") or key), path)
    path = Path(str(item))
    return PocketSource(path.stem or f"source{position}",
                        path.stem or f"source{position}", path)


# ---------------------------------------------------------------------------
# Build y escritura
# ---------------------------------------------------------------------------
def build(data_root: Path | str, out_root: Path | str | None = None,
          genome: str = "ecoli_k12", *,
          project_root: Path | str | None = None,
          sources: Iterable[Any] | None = None,
          genes_path: Path | str | None = None,
          afdb_dir: Path | str | None = None,
          include_local_plddt: bool = True,
          write: bool = True) -> dict[str, Any]:
    """Construye el catálogo en memoria y, si ``write``, lo escribe en ``out``.

    ``project_root`` es la raíz del proyecto (la que contiene ``results/``);
    por defecto es el padre de ``data_root``. ``sources`` permite inyectar
    tablas sintéticas en pruebas sin tocar los datos reales.
    """
    genome = _clean(genome)
    if not genome or not _GENOME_RE.match(genome) or ".." in genome:
        raise ValueError(f"genoma inválido: {genome!r}")
    data_root = Path(data_root)
    project_root = (Path(project_root) if project_root is not None
                    else data_root.parent)
    out_root = (Path(out_root) if out_root is not None
                else project_root / "out")
    _guard_output(data_root, out_root)

    specs = tuple(_as_source(item, i) for i, item in enumerate(
        sources if sources is not None else DEFAULT_SOURCES.get(genome, ())))
    if not specs:
        raise ValueError(f"No hay fuentes de pockets para {genome!r}.")

    genes_file = (Path(genes_path) if genes_path is not None
                  else data_root / str(GENES_TEMPLATE).format(genome=genome))
    afdb = (Path(afdb_dir) if afdb_dir is not None
            else data_root / str(AFDB_TEMPLATE).format(genome=genome))
    genes, n_gene_rows = load_genes(genes_file)
    if not genes_file.is_file():
        raise FileNotFoundError(f"Falta {genes_file}.")
    if not genes:
        raise ValueError(f"{genes_file} no tiene accesiones utilizables.")

    # 1) Leer y deduplicar fuentes; la primera fuente (priority) gana.
    pockets_by_key: dict[tuple[str, str], dict[str, Any]] = {}
    source_stats: list[dict[str, Any]] = []
    duplicates = 0
    conflicts = 0
    invalid = 0
    invalid_reasons: Counter[str] = Counter()
    existing_sources = 0
    for spec in specs:
        path = spec.path if spec.path.is_absolute() else project_root / spec.path
        present = path.is_file()
        if present:
            existing_sources += 1
        rows = read_tsv(path) if present else []
        used = 0
        source_duplicates = 0
        source_invalid = 0
        for raw in rows:
            row, reason = parse_pocket_row(
                raw, tier=spec.tier, genome=genome, genes=genes)
            if row is None:
                source_invalid += 1
                invalid_reasons[reason] += 1
                continue
            key = (row["accession"], row["pocket_rank"])
            if key in pockets_by_key:
                source_duplicates += 1
                if _conflicts(pockets_by_key[key], row):
                    conflicts += 1
                continue
            pockets_by_key[key] = row
            used += 1
        duplicates += source_duplicates
        invalid += source_invalid
        source_stats.append({
            "key": spec.key,
            "tier": spec.tier,
            "path": _rel(path, project_root),
            "present": present,
            "n_rows": len(rows),
            "n_used": used,
            "n_duplicates": source_duplicates,
            "n_invalid": source_invalid,
        })
    if not existing_sources:
        raise FileNotFoundError(
            "No existe ninguna fuente de pockets: "
            + ", ".join(spec.path.as_posix() for spec in specs))

    pockets = sorted(
        pockets_by_key.values(),
        key=lambda row: (row["accession"], _rank_int(row["pocket_rank"]) or 0))
    for row in pockets:
        row.pop("_gene_reason", None)

    # 2) pLDDT local desde los PDB AFDB K-12 ya descargados.
    bfactor_cache: dict[str, dict[tuple[str, int], float]] = {}
    n_local_missing = 0
    local_classes: Counter[str] = Counter()
    for row in pockets:
        if include_local_plddt:
            accession = row["accession"]
            if accession not in bfactor_cache:
                bfactor_cache[accession] = read_pdb_bfactors(
                    afdb / f"{accession}.pdb")
            local = local_plddt(row["residues"],
                                bfactor_cache[accession])
        else:
            local = local_plddt("", {})
        row.update(local)
        local_classes[local["local_class"]] += 1
        if local["local_class"] == NA:
            n_local_missing += 1

    # 3) Identidad: todos los PDB AFDB K-12 + cualquier accesión con pocket.
    afdb_accessions = sorted(
        _accession(path.stem) for path in afdb.glob("*.pdb")
        if path.is_file() and _accession(path.stem)) \
        if afdb.is_dir() else []
    pocket_accessions = {row["accession"] for row in pockets}
    identity_accessions = sorted(
        set(afdb_accessions) | pocket_accessions)
    identity_rows = [
        _identity_row(accession, genome=genome, genes=genes, afdb_dir=afdb)
        for accession in identity_accessions
    ]
    identity_rows.sort(key=lambda row: row["accession"])
    identity_evidence = Counter(row["evidence"] for row in identity_rows)
    n_identity_verified = sum(
        1 for row in identity_rows if row["curated_join_allowed"] == "yes")
    n_identity_not_allowed = len(identity_rows) - n_identity_verified

    # 4) Resumen determinista y salidas.
    pockets_dir = out_root / OUT_NAME / genome
    pockets_path = pockets_dir / "pockets.tsv"
    identity_path = pockets_dir / "structure_identity.tsv"
    summary_path = out_root / OUT_NAME / "summary.json"
    n_unmapped_pockets = sum(1 for row in pockets if not row["protein_id"])
    summary: dict[str, Any] = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "written": False,
        "n_pockets": len(pockets),
        "n_structures_with_pockets": len(pocket_accessions),
        "n_tiers": dict(sorted(Counter(
            row["tier"] for row in pockets).items())),
        "n_duplicates_skipped": duplicates,
        "n_conflicting_duplicates": conflicts,
        "n_invalid_rows": invalid,
        "invalid_reasons": dict(sorted(invalid_reasons.items())),
        "n_unmapped_pockets": n_unmapped_pockets,
        "local_plddt": {
            "enabled": bool(include_local_plddt),
            "n_with_values": len(pockets) - n_local_missing,
            "n_without_values": n_local_missing,
            "by_class": dict(sorted(local_classes.items())),
        },
        "identity": {
            "n_structures": len(identity_rows),
            "n_verified": n_identity_verified,
            "n_not_allowed": n_identity_not_allowed,
            "by_evidence": dict(sorted(identity_evidence.items())),
        },
        "sources": source_stats,
        "inputs": {
            "genes": {
                "path": _rel(genes_file, project_root),
                "present": genes_file.is_file(),
                "n_rows": n_gene_rows,
                "n_accessions": len(genes),
            },
            "afdb": {
                "path": _rel(afdb, project_root),
                "present": afdb.is_dir(),
                "n_pdb": len(afdb_accessions),
            },
        },
        "outputs": {
            "pockets": _rel(pockets_path, project_root),
            "identity": _rel(identity_path, project_root),
            "summary": _rel(summary_path, project_root),
        },
        "warnings": [
            "Un pocket P2Rank es geometría: no demuestra unión, metal ni "
            "función.",
            "ligand/foldseek_top/uniprot_feature_types quedan "
            "not_available: esta capa no consulta AlphaFill, Foldseek ni "
            "UniProt.",
            "tier registra el panel de origen (priority/k12), no el tier "
            "global A/B/C, que no está en las entradas.",
            "identity=1.0 solo por correspondencia exacta AFDB K-12 <-> "
            "genes.tsv; no es un alineamiento ni una medida de afinidad.",
            "No se reescribe data/: integrar la tabla en el catálogo que lee "
            "effector_structure es un paso manual sobre una copia.",
        ],
    }
    if n_unmapped_pockets:
        summary["warnings"].append(
            f"{n_unmapped_pockets} pockets no tienen protein_id en "
            "genes.tsv; se conservan con protein_id vacío.")
    if not afdb.is_dir():
        summary["warnings"].append(
            f"No existe {_rel(afdb, project_root)}; el pLDDT local y la "
            "identidad AFDB quedan sin verificar.")
    if conflicts:
        summary["warnings"].append(
            f"{conflicts} duplicados entre fuentes discrepan en "
            "score/probability/residues; se conservó la primera fuente.")

    if write:
        write_tsv(pockets_path, pockets, POCKET_COLUMNS)
        write_tsv(identity_path, identity_rows, IDENTITY_COLUMNS)
        summary["written"] = True
        summary_path.parent.mkdir(parents=True, exist_ok=True)
        summary_path.write_text(
            json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")

    return {
        "genome": genome,
        "pockets": pockets,
        "identity": identity_rows,
        "summary": summary,
        "paths": {
            "pockets": pockets_path,
            "identity": identity_path,
            "summary": summary_path,
        },
    }


# ---------------------------------------------------------------------------
# Integración con el contrato de módulos
# ---------------------------------------------------------------------------
def _status(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    project = root.parent
    sources = DEFAULT_SOURCES.get("ecoli_k12", ())
    missing: list[str] = []
    for spec in sources:
        path = spec.path if spec.path.is_absolute() else project / spec.path
        if not path.is_file():
            missing.append(str(path))
    genes = root / str(GENES_TEMPLATE).format(genome="ecoli_k12")
    afdb = root / str(AFDB_TEMPLATE).format(genome="ecoli_k12")
    if not genes.is_file():
        missing.append(str(genes))
    if not afdb.is_dir():
        missing.append(str(afdb))
    detail = {
        "genome": "ecoli_k12",
        "sources": [
            {"key": spec.key, "tier": spec.tier,
             "path": str(spec.path if spec.path.is_absolute()
                         else project / spec.path)}
            for spec in sources
        ],
        "genes": str(genes),
        "afdb": str(afdb),
    }
    if missing:
        return ModuleStatus(False, tuple(f"Falta {path}." for path in missing),
                            detail)
    return ModuleStatus(True, detail=detail)


@credit("SRC:p2rank", "SRC:fpocket", role="bolsillos ya calculados")
def _run(ctx: RunContext, genome: str = "") -> ModuleResult:
    genome = _clean(genome) or _clean(ctx.config.get("genome")) or "ecoli_k12"
    include_local_plddt = bool(ctx.config.get("local_plddt", True))
    dry_run = bool(ctx.config.get("dry_run", False))
    try:
        result = build(
            Path(ctx.data_root), Path(ctx.out_root), genome,
            include_local_plddt=include_local_plddt, write=not dry_run)
    except Exception as exc:  # noqa: BLE001 - se reporta al usuario
        return ModuleResult(MODULE_ID, False, error=str(exc))
    summary = result["summary"]
    outputs: dict[str, Path] = {}
    if summary["written"]:
        outputs = {
            "pockets": Path(result["paths"]["pockets"]),
            "identity": Path(result["paths"]["identity"]),
            "summary": Path(result["paths"]["summary"]),
        }
        ctx.results[MODULE_ID] = list(outputs.values())
    warnings = list(summary["warnings"])
    if dry_run:
        warnings.append("dry_run: no se escribió ningún archivo.")
    return ModuleResult(
        MODULE_ID, True, outputs=outputs,
        metrics={
            "pockets": summary["n_pockets"],
            "structures": summary["n_structures_with_pockets"],
            "identity_verified": summary["identity"]["n_verified"],
            "identity_not_allowed": summary["identity"]["n_not_allowed"],
            "duplicates_skipped": summary["n_duplicates_skipped"],
            "local_with_values": summary["local_plddt"]["n_with_values"],
            "written": summary["written"],
        },
        warnings=warnings)


def _selftest() -> str:
    assert normalize_rank(" 1.0 ") == "1"
    assert normalize_rank("2") == "2"
    assert parse_residues("A_1 A_2,B_3") == [("A", 1), ("A", 2), ("B", 3)]
    assert classify_local([0.90, 0.60]) == "medium"
    assert classify_local([85.0, 90.0]) == "high"
    assert local_plddt("A_1", {})["local_class"] == NA
    local = local_plddt("A_1 A_2", {("A", 1): 90.0, ("A", 2): 70.0})
    assert local["local_plddt_mean"] == "80.0"
    assert local["local_plddt_min"] == "70.0"
    assert local["local_plddt_max"] == "90.0"
    assert local["local_class"] == "high"
    index = {
        "P1": [{"acc": "P1", "genome": "g", "gene_id": "NP_1",
                "gene_name": "g1"}],
        "P2": [{"acc": "P2", "genome": "other", "gene_id": "NP_2"}],
        "P3": [{"acc": "P3", "genome": "g", "gene_id": "NP_3a"},
               {"acc": "P3", "genome": "g", "gene_id": "NP_3b"}],
    }
    assert resolve_gene(index, "P1", "g") == ("NP_1", "accession_gene_exact")
    assert resolve_gene(index, "P2", "g")[1] == "genoma_no_coincide"
    assert resolve_gene(index, "P3", "g")[1] == "protein_id_ambiguo"
    assert resolve_gene(index, "PX", "g")[1] == "accession_ausente_en_genes"
    return "catálogo de pockets OK (sin red)"


MODULE = Module(
    id=MODULE_ID,
    name="Catálogo de pockets K-12",
    summary="Indexa pockets P2Rank ya calculados al esquema del catálogo de "
            "efectores y verifica la identidad AFDB K-12, sin reejecutar "
            "P2Rank/fpocket ni tocar data/.",
    order=39,
    category="estructura",
    scope="catalog",
    modes=("catalog",),
    version=VERSION,
    consumes=("pockets",),
    produces=("pocket_catalog",),
    options=(
        Option("local_plddt", "Calcular pLDDT local", "bool", True,
               help="Lee el B-factor de data/structures/afdb/ecoli_k12/*.pdb; "
                    "no vuelve a correr P2Rank ni fpocket."),
        Option("dry_run", "Solo simular", "bool", False,
               help="Calcula el catálogo y el resumen pero no escribe out/."),
    ),
    docs="modules/pocket_catalog/README.md",
    input_kind=None,
    run_label="Indexar pockets",
    deliverable="pocket_catalog",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "segundos; solo lectura local y sin red",
)


__all__ = [
    "MODULE", "MODULE_ID", "VERSION", "POCKET_COLUMNS", "IDENTITY_COLUMNS",
    "PocketSource", "DEFAULT_SOURCES", "NA", "LOCAL_CLASSES", "build",
    "read_tsv", "write_tsv", "normalize_rank", "parse_residues",
    "parse_ca_bfactors", "read_pdb_bfactors", "classify_local", "local_plddt",
    "load_genes", "resolve_gene", "parse_pocket_row", "run_fn", "selftest_fn",
    "status_fn",
]

# Alias estables para la GUI y para pruebas que importan ``module``.
run_fn = _run
selftest_fn = _selftest
status_fn = _status
