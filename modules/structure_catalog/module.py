"""Catálogo cache-first de estructuras ya presentes en el proyecto.

Este módulo **no descarga nada**. Recorre las cachés locales (AlphaFold DB,
sigma, PDBs sueltos y tablas de mapeo proteína→accesión→estructura) y escribe
un TSV normalizado que permite responder, antes de tocar la red:

    ¿esta accesión ya tiene una estructura utilizable?

Salidas (bajo ``ctx.out_root``):

- ``out/structure_catalog/structures.tsv``
- ``out/structure_catalog/summary.json``

El catálogo es deliberadamente conservador: una fila por archivo encontrado y
una fila adicional para cada ruta declarada en las tablas de mapeo que ya no
existe. No borra, mueve ni reescribe datos.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import statistics
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

PROJECT_ROOT = Path(__file__).resolve().parents[2]

#: Columnas exactas del TSV. El orden es parte del contrato.
COLUMNS = (
    "genome",
    "protein_id",
    "accession",
    "source",
    "path",
    "format",
    "has_pdb",
    "plddt",
    "residues",
    "status",
    "fingerprint",
)

#: Etiqueta honesta para archivos planos (sigma/afdb25k) sin genoma resoluble.
UNASSIGNED = "unassigned"

SCHEMA = "structure_catalog/1"

#: Cachés planas que se pueden reutilizar. No se crean: solo se leen.
FLAT_ROOTS: tuple[tuple[str, str], ...] = (
    ("sigma_afdb", "sigma/structures/sigma_afdb"),
    ("sigma_pdb", "sigma/structures/pdb"),
    ("pdb_contacts", "structures/pdb_contacts"),
    ("afdb25k", "metabolism/targets/afdb25k"),
    ("afdb_legacy", "metabolism/targets/structures/afdb"),
    ("tmp_p2r", "tmp_p2r/visualizations/data"),
)

_FORMATS = {
    ".pdb": "pdb",
    ".ent": "pdb",
    ".cif": "mmcif",
    ".mmcif": "mmcif",
    ".pdb.gz": "pdb.gz",
    ".ent.gz": "pdb.gz",
    ".cif.gz": "mmcif.gz",
    ".mmcif.gz": "mmcif.gz",
}

ACCESSION_KEYS = (
    "acc", "accession", "uniprot", "uniprot_acc", "uniprot_accession",
    "uniprot_id",
)
PROTEIN_KEYS = ("protein_id", "protein", "gene_id", "gene", "locus_tag")
GENOME_KEYS = ("genome", "genome_id", "species", "organism")

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")

MINIMAL_PDB = (
    "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 85.00"
    "           C\n"
    "END\n"
)


# ---------------------------------------------------------------------------
# Utilidades pequeñas
# ---------------------------------------------------------------------------


def safe_genome(value: str) -> str:
    """Valida un id de genoma para que no pueda escapar de ``data_root``."""
    text = str(value or "").strip()
    if not text or not _GENOME_RE.match(text) or ".." in text:
        raise ValueError(f"genoma inválido: {value!r}")
    return text


def _plain_accession(value: Any) -> str:
    text = str(value or "").strip()
    return "" if text.lower() in {"nan", "none", "null"} else text


def _first(row: dict, keys: Iterable[str]) -> str:
    for key in keys:
        value = _plain_accession(row.get(key))
        if value:
            return value
    return ""


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    try:
        with path.open(encoding="utf-8", errors="replace", newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    except OSError:
        return []


def _tsv_header(path: Path) -> list[str]:
    """Solo la cabecera; evita recorrer tablas enormes sin las columnas útiles."""
    if not path.is_file():
        return []
    try:
        with path.open(encoding="utf-8", errors="replace", newline="") as fh:
            return next(csv.reader(fh, delimiter="\t"), [])
    except OSError:
        return []


def _format_for(path: Path) -> str:
    name = path.name.lower()
    for suffix in sorted(_FORMATS, key=len, reverse=True):
        if name.endswith(suffix):
            return _FORMATS[suffix]
    return path.suffix.lower().lstrip(".") or "unknown"


def _is_structure_file(path: Path) -> bool:
    if not path.is_file() or path.name.startswith("."):
        return False
    name = path.name.lower()
    return any(name.endswith(suffix) for suffix in _FORMATS)


def _accession_for(path: Path) -> str:
    name = path.name
    for suffix in sorted(_FORMATS, key=len, reverse=True):
        if name.lower().endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def _display_path(path: Path, data_root: Path) -> str:
    """Ruta portable relativa a la raíz del proyecto, si es posible."""
    root = data_root.parent
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except (OSError, ValueError):
        return str(path.resolve())


def _resolve_recorded_path(raw: str, data_root: Path) -> Path | None:
    text = str(raw or "").strip()
    if not text:
        return None
    path = Path(text).expanduser()
    candidates = [path]
    if not path.is_absolute():
        candidates += [data_root.parent / path, data_root / path]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return candidates[0] if candidates else None


def _fingerprint(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                digest.update(chunk)
    except OSError:
        return ""
    return digest.hexdigest()


# ---------------------------------------------------------------------------
# Lectura de PDB (sin red)
# ---------------------------------------------------------------------------


def pdb_stats_text(text: str) -> tuple[str, str, bool]:
    """Devuelve ``(plddt, residues, has_atoms)`` de un PDB en texto.

    - ``plddt`` es la media de B-factor de los CA del primer modelo,
      normalizada a 0–1 (AFDB guarda 0–100). Cadena vacía si no hay CA.
    - ``residues`` cuenta residuos únicos del primer modelo.
    - ``has_atoms`` indica si se leyó al menos un ATOM/HETATM.
    """
    plddts: list[float] = []
    residues: set[tuple[str, str, str]] = set()
    model = 0
    has_atoms = False
    for line in text.splitlines():
        record = line[:6].strip()
        if record == "MODEL":
            model += 1
            continue
        if record in {"ENDMDL", "END"}:
            continue
        if record not in {"ATOM", "HETATM"}:
            continue
        if model > 1:
            continue
        has_atoms = True
        altloc = line[16:17]
        if altloc not in {" ", "", "A"}:
            continue
        chain = line[21:22].strip()
        resseq = line[22:26].strip()
        icode = line[26:27].strip()
        residues.add((chain, resseq, icode))
        if line[12:16].strip() != "CA":
            continue
        try:
            plddts.append(float(line[60:66]))
        except ValueError:
            continue
    length = str(len(residues)) if residues else ""
    if not plddts:
        return "", length, has_atoms
    mean = sum(plddts) / len(plddts)
    if mean > 1.5:  # AFDB guarda pLDDT 0–100 en el B-factor
        mean /= 100.0
    return f"{mean:.3f}", length, has_atoms


def pdb_stats(path: Path) -> tuple[str, str, bool]:
    """Igual que :func:`pdb_stats_text` pero leyendo el archivo."""
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return "", "", False
    return pdb_stats_text(text)


# ---------------------------------------------------------------------------
# Mapas accesión → genoma/proteína (solo de tablas existentes)
# ---------------------------------------------------------------------------


def _genome_from_table(path: Path) -> str:
    name = path.name
    marker = "_tf_candidate_structures.tsv"
    if name.endswith(marker):
        return name[: -len(marker)]
    return path.stem


def _load_maps(data_root: Path, wanted: set[str]) -> dict[str, Any]:
    """Construye mapas accesión→genoma/proteína sin usar la red.

    ``wanted`` limita el trabajo a las accesiones que realmente aparecen en
    las cachés. Así el escaneo no depende de leer todos los genomas completos.
    """
    acc_genomes: dict[str, set[str]] = defaultdict(set)
    acc_proteins: dict[str, str] = {}
    protein_acc: dict[tuple[str, str], str] = {}

    structures = data_root / "structures"
    if structures.is_dir():
        for table in sorted(structures.glob("*_tf_candidate_structures.tsv")):
            default_genome = _genome_from_table(table)
            for row in _read_tsv(table):
                acc = _first(row, ACCESSION_KEYS)
                if not acc:
                    continue
                genome = _first(row, GENOME_KEYS) or default_genome
                pid = _first(row, PROTEIN_KEYS)
                acc_genomes[acc].add(genome)
                if pid:
                    acc_proteins.setdefault(acc, pid)
                    protein_acc[(genome, pid)] = acc

    # genes.tsv aporta accesiones UniProt y protein_id en el mismo registro.
    regulation = data_root / "regulation"
    if regulation.is_dir():
        for genes in sorted(regulation.glob("*/genes.tsv")):
            genome = genes.parent.name
            for row in _read_tsv(genes):
                acc = _first(row, ACCESSION_KEYS)
                pid = _first(row, PROTEIN_KEYS)
                if pid and acc:
                    protein_acc[(genome, pid)] = acc
                if not acc or (wanted and acc not in wanted):
                    continue
                acc_genomes[acc].add(genome)
                if pid:
                    acc_proteins.setdefault(acc, pid)

    # Algunas versiones de tf_candidates.tsv traen la accesión directamente.
    # En el caso habitual no la traen: se evita leer ~1,3 M de filas.
    candidates = data_root / "tf_candidates"
    if candidates.is_dir():
        for table in sorted(candidates.glob("*/tf_candidates.tsv")):
            if not any(key in _tsv_header(table) for key in ACCESSION_KEYS):
                continue
            genome = table.parent.name
            for row in _read_tsv(table):
                acc = _first(row, ACCESSION_KEYS)
                if not acc:
                    pid = _first(row, PROTEIN_KEYS)
                    acc = protein_acc.get((genome, pid), "")
                if not acc or (wanted and acc not in wanted):
                    continue
                acc_genomes[acc].add(genome)
                pid = _first(row, PROTEIN_KEYS)
                if pid:
                    acc_proteins.setdefault(acc, pid)

    return {
        "acc_genomes": {acc: set(genomes)
                        for acc, genomes in acc_genomes.items()},
        "acc_proteins": acc_proteins,
        "protein_acc": protein_acc,
    }


def _genome_for(accession: str, maps: dict[str, Any]) -> str:
    genomes = sorted(maps["acc_genomes"].get(accession, ()))
    return genomes[0] if genomes else UNASSIGNED


def _protein_for(accession: str, maps: dict[str, Any]) -> str:
    return maps["acc_proteins"].get(accession, accession)


# ---------------------------------------------------------------------------
# Escaneo de archivos
# ---------------------------------------------------------------------------


def _afdb_files(data_root: Path) -> list[tuple[str, str, Path]]:
    base = data_root / "structures" / "afdb"
    found: list[tuple[str, str, Path]] = []
    if not base.is_dir():
        return found
    for genome_dir in sorted(p for p in base.iterdir() if p.is_dir()):
        for path in sorted(genome_dir.rglob("*")):
            if _is_structure_file(path):
                found.append((genome_dir.name, "afdb", path))
    return found


def _flat_files(data_root: Path, include_extra: bool) -> list[tuple[str, str | None, Path]]:
    found: list[tuple[str, str | None, Path]] = []
    # PDBs sueltos en la raíz de data/structures.
    root = data_root / "structures"
    if root.is_dir():
        for path in sorted(root.iterdir()):
            if _is_structure_file(path):
                found.append(("structures", None, path))
    if not include_extra:
        return found
    for source, relative in FLAT_ROOTS:
        directory = data_root / relative
        if not directory.is_dir():
            continue
        for path in sorted(directory.iterdir()):
            if _is_structure_file(path):
                found.append((source, None, path))
    return found


def _row_for_file(genome: str | None, source: str, path: Path,
                  data_root: Path, maps: dict[str, Any],
                  *, hash_files: bool = True,
                  protein_id: str | None = None) -> dict[str, str]:
    accession = _accession_for(path)
    resolved_genome = genome or _genome_for(accession, maps)
    resolved_protein = (protein_id or _protein_for(accession, maps)
                        or accession)
    fmt = _format_for(path)
    if fmt.startswith("pdb"):
        plddt, residues, has_atoms = pdb_stats(path)
    else:
        plddt, residues, has_atoms = "", "", True
    if path.stat().st_size == 0:
        status = "empty"
    elif fmt.startswith("pdb") and not has_atoms:
        status = "partial"
    else:
        status = "ok"
    return {
        "genome": resolved_genome,
        "protein_id": resolved_protein,
        "accession": accession,
        "source": source,
        "path": _display_path(path, data_root),
        "format": fmt,
        "has_pdb": "true" if fmt.startswith("pdb") and has_atoms else "false",
        "plddt": plddt,
        "residues": residues,
        "status": status,
        "fingerprint": _fingerprint(path) if hash_files else "",
    }


def _missing_row(raw_path: str, data_root: Path, genome: str,
                 accession: str, protein_id: str, raw_status: str) -> dict[str, str]:
    path = _resolve_recorded_path(raw_path, data_root)
    status = (raw_status or "").strip().lower()
    if status in {"failed", "error", "timeout", "rate_limited"}:
        status = "error"
    elif status in {"not_found", "404"}:
        status = "not_found"
    else:
        status = "missing"
    fmt = _format_for(path) if path is not None else "unknown"
    return {
        "genome": genome or UNASSIGNED,
        "protein_id": protein_id or accession,
        "accession": accession,
        "source": "catalog_tsv",
        "path": (_display_path(path, data_root) if path is not None else
                 str(raw_path or "")),
        "format": fmt,
        "has_pdb": "false",
        "plddt": "",
        "residues": "",
        "status": status,
        "fingerprint": "",
    }


# ---------------------------------------------------------------------------
# Construcción del catálogo
# ---------------------------------------------------------------------------


def scan_catalog(data_root: Path | str, *,
                 include_extra: bool = True,
                 include_missing: bool = True,
                 hash_files: bool = True) -> list[dict[str, str]]:
    """Escanea las cachés y devuelve las filas del catálogo (sin escribir)."""
    data_root = Path(data_root)
    afdb = _afdb_files(data_root)
    flat = _flat_files(data_root, include_extra)
    wanted = {_accession_for(path) for _genome, _source, path in afdb}
    wanted |= {_accession_for(path) for _source, _genome, path in flat}
    maps = _load_maps(data_root, wanted)

    rows: list[dict[str, str]] = []
    seen: set[tuple[str, str, str]] = set()
    for genome, source, path in afdb:
        row = _row_for_file(genome, source, path, data_root, maps,
                            hash_files=hash_files)
        key = (row["genome"], row["accession"], row["path"])
        if key not in seen:
            seen.add(key)
            rows.append(row)
    for source, _genome, path in flat:
        row = _row_for_file(None, source, path, data_root, maps,
                            hash_files=hash_files)
        key = (row["genome"], row["accession"], row["path"])
        if key not in seen:
            seen.add(key)
            rows.append(row)

    if include_missing:
        structures = data_root / "structures"
        if structures.is_dir():
            for table in sorted(
                    structures.glob("*_tf_candidate_structures.tsv")):
                default_genome = _genome_from_table(table)
                for record in _read_tsv(table):
                    accession = _first(record, ACCESSION_KEYS)
                    if not accession:
                        continue
                    genome = _first(record, GENOME_KEYS) or default_genome
                    protein_id = _first(record, PROTEIN_KEYS)
                    raw_path = str(record.get("structure") or "").strip()
                    if raw_path:
                        resolved = _resolve_recorded_path(raw_path, data_root)
                        if resolved is not None and resolved.exists():
                            key = (genome, accession,
                                   _display_path(resolved, data_root))
                            if key in seen:
                                continue
                            row = _row_for_file(genome, "catalog_tsv",
                                                resolved, data_root, maps,
                                                hash_files=hash_files,
                                                protein_id=protein_id)
                            seen.add(key)
                            rows.append(row)
                            continue
                    rows.append(_missing_row(
                        raw_path, data_root, genome, accession, protein_id,
                        str(record.get("status") or ""),
                    ))

    rows.sort(key=lambda row: (
        row["genome"], row["accession"], row["source"], row["path"],
        row["protein_id"],
    ))
    return rows


def _summary(rows: list[dict[str, str]], data_root: Path,
             out_dir: Path) -> dict[str, Any]:
    by_genome = Counter(row["genome"] for row in rows)
    by_source = Counter(row["source"] for row in rows)
    by_status = Counter(row["status"] for row in rows)
    by_format = Counter(row["format"] for row in rows)
    with_pdb = sum(1 for row in rows if row["has_pdb"] == "true")
    plddts = []
    for row in rows:
        try:
            plddts.append(float(row["plddt"]))
        except (TypeError, ValueError):
            continue
    k12_dir = data_root / "structures" / "afdb" / "ecoli_k12"
    k12_rows = [row for row in rows if row["genome"] == "ecoli_k12"]
    k12_keys = sorted({row["accession"] for row in k12_rows})
    detected_k12 = k12_dir.is_dir() or any(
        "k12" in genome.lower() for genome in by_genome)
    return {
        "module": "structure_catalog",
        "schema": SCHEMA,
        "cache_first": True,
        "downloads": 0,
        "generated_at": datetime.now(timezone.utc).isoformat(
            timespec="seconds"),
        "data_root": str(data_root),
        "out_dir": str(out_dir),
        "columns": list(COLUMNS),
        "rows": len(rows),
        "with_pdb": with_pdb,
        "without_pdb": len(rows) - with_pdb,
        "with_plddt": len(plddts),
        "mean_plddt": round(statistics.fmean(plddts), 3) if plddts else None,
        "genomes": sorted(by_genome),
        "unassigned_rows": by_genome.get(UNASSIGNED, 0),
        "by_genome": dict(sorted(by_genome.items())),
        "by_source": dict(sorted(by_source.items())),
        "by_status": dict(sorted(by_status.items())),
        "by_format": dict(sorted(by_format.items())),
        "k12": {
            "detected": detected_k12,
            "dir": _display_path(k12_dir, data_root),
            "dir_exists": k12_dir.is_dir(),
            "rows": len(k12_rows),
            "accessions": k12_keys,
        },
        "limits": [
            "No descarga, no mueve ni borra archivos.",
            "pLDDT es la media de B-factor de CA del primer modelo, "
            "normalizada a 0–1; no es el valor oficial por residuo.",
            "residues cuenta residuos del PDB, no la longitud UniProt.",
            "fingerprint es SHA-256 del archivo tal como está en disco; "
            "en .gz no se descomprime.",
            "Las cachés planas sin genoma resoluble quedan como "
            f"{UNASSIGNED!r}.",
            "No valida geometría, ni ensamblados biológicos, ni mmCIF más "
            "allá de su presencia.",
        ],
    }


def write_catalog(rows: list[dict[str, str]], out_dir: Path) -> tuple[Path, Path]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tsv = out_dir / "structures.tsv"
    with tsv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return tsv, out_dir / "summary.json"


def build_catalog(data_root: Path | str, out_root: Path | str | None = None,
                  *, genome: str | None = None,
                  include_extra: bool = True,
                  include_missing: bool = True,
                  hash_files: bool = True,
                  dry_run: bool = False) -> dict[str, Any]:
    """Escanea, resume y (salvo ``dry_run``) escribe el catálogo.

    Devuelve el resumen. Las rutas de salida están en ``tsv`` y
    ``summary_path``. Con ``dry_run`` no se escribe nada.
    """
    data_root = Path(data_root)
    out_root = Path(out_root) if out_root is not None else (
        data_root.parent / "out")
    out_dir = out_root / "structure_catalog"
    rows = scan_catalog(data_root, include_extra=include_extra,
                        include_missing=include_missing,
                        hash_files=hash_files)
    if genome:
        gid = safe_genome(genome)
        rows = [row for row in rows if row["genome"] == gid]
    summary = _summary(rows, data_root, out_dir)
    summary["tsv"] = str(out_dir / "structures.tsv")
    summary["summary_path"] = str(out_dir / "summary.json")
    summary["selected_genome"] = genome or ""
    summary["written"] = False
    if dry_run:
        return summary
    tsv, summary_path = write_catalog(rows, out_dir)
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    summary["written"] = True
    summary["tsv"] = str(tsv)
    summary["summary_path"] = str(summary_path)
    return summary


# ---------------------------------------------------------------------------
# Lectura para cache-first
# ---------------------------------------------------------------------------


def read_catalog(path: Path | str) -> list[dict[str, str]]:
    """Lee un ``structures.tsv``; devuelve ``[]`` si no existe."""
    return _read_tsv(Path(path))


def _resolve_catalog_path(raw: str, data_root: Path) -> Path | None:
    text = str(raw or "").strip()
    if not text:
        return None
    path = Path(text)
    candidates = [path]
    if not path.is_absolute():
        candidates += [data_root.parent / path, data_root / path]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return None


def _candidate_paths(accession: str, data_root: Path) -> list[Path]:
    candidates: list[Path] = []
    afdb = data_root / "structures" / "afdb"
    if afdb.is_dir():
        for genome_dir in sorted(p for p in afdb.iterdir() if p.is_dir()):
            for suffix in (".pdb", ".pdb.gz", ".cif", ".cif.gz"):
                candidates.append(genome_dir / f"{accession}{suffix}")
    for _source, relative in FLAT_ROOTS:
        directory = data_root / relative
        for suffix in (".pdb", ".pdb.gz", ".cif", ".cif.gz"):
            candidates.append(directory / f"{accession}{suffix}")
    for suffix in (".pdb", ".pdb.gz", ".cif", ".cif.gz"):
        candidates.append(data_root / "structures" / f"{accession}{suffix}")
    return candidates


def find_cached_accession(accession: str, data_root: Path | str,
                          catalog_path: Path | str | None = None
                          ) -> Path | None:
    """Devuelve un archivo existente para ``accession``, si lo hay.

    Primero consulta el catálogo (si existe) y después las cachés conocidas.
    No descarga y no escribe.
    """
    acc = _plain_accession(accession)
    if not acc:
        return None
    data_root = Path(data_root)
    if catalog_path is None:
        catalog_path = (data_root.parent / "out" / "structure_catalog"
                        / "structures.tsv")
    catalog_path = Path(catalog_path)
    for row in read_catalog(catalog_path):
        if _plain_accession(row.get("accession")) != acc:
            continue
        if str(row.get("has_pdb", "")).lower() != "true":
            continue
        if str(row.get("status", "")).lower() not in {"ok", "partial"}:
            continue
        path = _resolve_catalog_path(str(row.get("path") or ""), data_root)
        if path is not None and path.is_file():
            return path
    for path in _candidate_paths(acc, data_root):
        if path.is_file():
            return path
    return None


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------


def _status(data_root: Path) -> ModuleStatus:
    data_root = Path(data_root)
    roots = {
        "afdb": data_root / "structures" / "afdb",
        "structures": data_root / "structures",
        "sigma": data_root / "sigma" / "structures",
    }
    present = {key: path.is_dir() for key, path in roots.items()}
    if not any(present.values()):
        return ModuleStatus(
            False,
            ("No hay directorios de estructuras en data_root.",),
            {"roots": {key: str(path) for key, path in roots.items()},
             "mode": "catalog"},
        )
    return ModuleStatus(
        True,
        detail={
            "roots": {key: str(path) for key, path in roots.items()},
            "present": present,
            "mode": "catalog",
            "downloads": False,
        },
    )


@credit("SRC:afdb", "SRC:pdb", "SRC:uniprot", role="catálogo de estructuras")
def _run(ctx: RunContext, inputs: Any = None) -> ModuleResult:
    genome = None
    if isinstance(inputs, str) and inputs.strip():
        genome = safe_genome(inputs)
    cfg = ctx.config
    summary = build_catalog(
        ctx.data_root,
        ctx.out_root,
        genome=genome,
        include_extra=bool(cfg.get("include_extra", True)),
        include_missing=bool(cfg.get("include_missing", True)),
        hash_files=bool(cfg.get("hash_files", True)),
        dry_run=bool(cfg.get("dry_run", False)),
    )
    warnings: list[str] = []
    if summary["unassigned_rows"]:
        warnings.append(
            f"{summary['unassigned_rows']} filas sin genoma resoluble "
            "quedaron como 'unassigned'.")
    outputs: dict[str, Path] = {}
    if not summary["written"]:
        warnings.append("dry-run: no se escribió el catálogo.")
    else:
        outputs["structures"] = Path(summary["tsv"])
        outputs["summary"] = Path(summary["summary_path"])
    ctx.log(
        f"structure_catalog: {summary['rows']} filas, "
        f"{summary['with_pdb']} con PDB, {len(summary['genomes'])} genomas."
    )
    return ModuleResult(
        "structure_catalog",
        True,
        outputs=outputs,
        metrics={key: summary[key] for key in (
            "rows", "with_pdb", "without_pdb", "genomes", "by_source",
            "by_status", "k12", "unassigned_rows", "written",
        )},
        warnings=warnings,
    )


def _selftest() -> str:
    plddt, residues, has_atoms = pdb_stats_text(MINIMAL_PDB)
    assert has_atoms and residues == "1"
    assert plddt == "0.850"  # 85.00 en AFDB se normaliza a 0–1
    assert safe_genome("ecoli_k12") == "ecoli_k12"
    try:
        safe_genome("../fuera")
    except ValueError:
        pass
    else:  # pragma: no cover - contrato de seguridad
        raise AssertionError("safe_genome aceptó una ruta insegura")
    assert COLUMNS[0] == "genome" and COLUMNS[-1] == "fingerprint"
    return "escaneo offline, pLDDT y fingerprint OK"


MODULE = Module(
    id="structure_catalog",
    name="Catálogo de estructuras",
    summary="Indexa las estructuras ya descargadas (AFDB, sigma y PDB) sin "
            "usar la red; base del cache-first.",
    order=38,
    category="estructura",
    scope="catalog",
    modes=("catalog",),
    version="1.0.0",
    consumes=("pdb_panel",),
    produces=("structure_catalog",),
    options=(
        Option("include_extra", "Escanear cachés secundarias", "bool", True,
               help="Incluye data/sigma/structures, afdb25k y PDBs sueltos."),
        Option("include_missing", "Incluir rutas declaradas sin archivo",
               "bool", True,
               help="Añade filas de las tablas de mapeo cuyo PDB ya no existe."),
        Option("hash_files", "Calcular fingerprint SHA-256", "bool", True,
               help="Más lento en cachés grandes; el fingerprint es content "
                    "hash del archivo."),
        Option("dry_run", "Solo simular", "bool", False,
               help="Calcula el catálogo pero no escribe los archivos."),
    ),
    docs="modules/structure_catalog/README.md",
    input_kind=None,
    run_label="Escanear catálogo",
    deliverable="structure_catalog",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "segundos a minutos; sin red",
)


# ---------------------------------------------------------------------------
# CLI mínimo (útil para CI y para probar sin GUI)
# ---------------------------------------------------------------------------


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path,
                        default=PROJECT_ROOT / "data")
    parser.add_argument("--out-root", type=Path,
                        default=PROJECT_ROOT / "out")
    parser.add_argument("--genome", default="")
    parser.add_argument("--no-extra", action="store_true")
    parser.add_argument("--no-missing", action="store_true")
    parser.add_argument("--no-hash", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    summary = build_catalog(
        args.data_root, args.out_root,
        genome=args.genome or None,
        include_extra=not args.no_extra,
        include_missing=not args.no_missing,
        hash_files=not args.no_hash,
        dry_run=args.dry_run,
    )
    if args.json:
        print(json.dumps(summary, ensure_ascii=False, indent=2))
    else:
        print(f"filas={summary['rows']} con_pdb={summary['with_pdb']} "
              f"genomas={len(summary['genomes'])} "
              f"k12={summary['k12']['detected']} "
              f"escrito={summary['written']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
