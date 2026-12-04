"""Descarga cache-first de estructuras AlphaFold DB v6.

El módulo **no pliega** ni ejecuta bolsillos. Solo completa el hueco entre las
accesiones que el proyecto ya conoce (``genes.tsv`` / ``tf_candidates.tsv``) y
los PDB que aún no están en disco.

Reglas:

- Si el catálogo, la carpeta destino o cualquier caché local ya tiene la
  accesión, no se descarga.
- Nunca se sobrescribe un archivo existente.
- La descarga usa ``urllib`` (por defecto) o ``curl``, con timeout y reintentos.
- La respuesta se valida como PDB antes de publicarla con un enlace atómico.
- El resumen queda en ``out/structure_fetch/<genome>/fetch_summary.json``.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import tempfile
import time
import urllib.error
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Iterable, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

PROJECT_ROOT = Path(__file__).resolve().parents[2]

AFDB_URL_TEMPLATE = (
    "https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.pdb"
)
SUMMARY_SCHEMA = "structure_fetch/1"
USER_AGENT = (
    "DNA_TOKEN_BAC/structure_fetch (+https://github.com/Krim10000/"
    "Bacterial-DNA-Annotator)"
)

DEFAULT_TIMEOUT = 60
DEFAULT_RETRIES = 3
DEFAULT_RETRY_DELAY = 2.0

#: Cachés planas que se consultan antes de descargar (sin escribir en ellas).
CACHE_ROOTS: tuple[tuple[str, str], ...] = (
    ("sigma_afdb", "sigma/structures/sigma_afdb"),
    ("sigma_pdb", "sigma/structures/pdb"),
    ("pdb_contacts", "structures/pdb_contacts"),
    ("afdb25k", "metabolism/targets/afdb25k"),
    ("afdb_legacy", "metabolism/targets/structures/afdb"),
)

ACCESSION_KEYS = (
    "acc", "accession", "uniprot", "uniprot_acc", "uniprot_accession",
    "uniprot_id",
)
PROTEIN_KEYS = ("protein_id", "protein", "gene_id", "gene", "locus_tag")
GENOME_KEYS = ("genome", "genome_id", "species", "organism")

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_ACCESSION_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")

MINIMAL_PDB = (
    b"HEADER    TEST\n"
    b"ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 85.00"
    b"           C\n"
    b"END\n"
)


# ---------------------------------------------------------------------------
# Validación y lectura de tablas
# ---------------------------------------------------------------------------


def safe_genome(value: str) -> str:
    text = str(value or "").strip()
    if not text or not _GENOME_RE.match(text) or ".." in text:
        raise ValueError(f"genoma inválido: {value!r}")
    return text


def safe_accession(value: str) -> str:
    text = str(value or "").strip()
    if not text or not _ACCESSION_RE.match(text) or ".." in text:
        raise ValueError(f"accesión inválida: {value!r}")
    return text


def _plain(value: Any) -> str:
    text = str(value or "").strip()
    return "" if text.lower() in {"nan", "none", "null"} else text


def _first(row: dict, keys: Iterable[str]) -> str:
    for key in keys:
        value = _plain(row.get(key))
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


def _protein_to_accession(data_root: Path, genome: str
                          ) -> dict[str, str]:
    """``protein_id``/``gene_id`` → accesión desde ``genes.tsv``."""
    mapping: dict[str, str] = {}
    genes = data_root / "regulation" / genome / "genes.tsv"
    for row in _read_tsv(genes):
        acc = _first(row, ACCESSION_KEYS)
        if not acc:
            continue
        for key in PROTEIN_KEYS:
            pid = _plain(row.get(key))
            if pid:
                mapping.setdefault(pid, acc)
    return mapping


def _load_sources(data_root: Path, genome: str) -> list[Path]:
    return [
        data_root / "regulation" / genome / "genes.tsv",
        data_root / "tf_candidates" / genome / "tf_candidates.tsv",
        data_root / "structures" / f"{genome}_tf_candidate_structures.tsv",
    ]


def load_accessions(data_root: Path | str, genome: str, *,
                    include_genes: bool = True,
                    include_tf_candidates: bool = True) -> list[str]:
    """Accesiones conocidas para ``genome``, ordenadas y sin duplicados.

    - ``genes.tsv`` aporta ``acc`` (o ``accession``) y ``protein_id``.
    - ``tf_candidates.tsv`` puede traer ``acc``; si no, se une por
      ``protein_id`` con ``genes.tsv``.
    - La tabla ``data/structures/<genome>_tf_candidate_structures.tsv``
      añade el mapeo que usó la recuperación anterior.
    """
    genome = safe_genome(genome)
    data_root = Path(data_root)
    protein_acc = _protein_to_accession(data_root, genome)
    found: list[str] = []

    genes = data_root / "regulation" / genome / "genes.tsv"
    for row in _read_tsv(genes):
        acc = _first(row, ACCESSION_KEYS)
        if acc and include_genes:
            found.append(acc)

    candidates = data_root / "tf_candidates" / genome / "tf_candidates.tsv"
    for row in _read_tsv(candidates):
        if not include_tf_candidates:
            continue
        acc = _first(row, ACCESSION_KEYS)
        if not acc:
            for key in PROTEIN_KEYS:
                pid = _plain(row.get(key))
                if pid and pid in protein_acc:
                    acc = protein_acc[pid]
                    break
        if acc:
            found.append(acc)

    mapping_table = (data_root / "structures"
                     / f"{genome}_tf_candidate_structures.tsv")
    for row in _read_tsv(mapping_table):
        acc = _first(row, ACCESSION_KEYS)
        if acc:
            found.append(acc)

    out: list[str] = []
    seen: set[str] = set()
    for acc in found:
        if acc and acc not in seen:
            seen.add(acc)
            out.append(acc)
    return sorted(out)


# ---------------------------------------------------------------------------
# Caché local
# ---------------------------------------------------------------------------


def _resolve_catalog_path(raw: str, data_root: Path) -> Path | None:
    text = str(raw or "").strip()
    if not text:
        return None
    path = Path(text)
    candidates = [path]
    if not path.is_absolute():
        candidates += [data_root.parent / path, data_root / path]
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return None


def catalog_index(catalog_path: Path | str | None,
                  data_root: Path | str) -> dict[str, list[dict[str, str]]]:
    """Agrupa por accesión las filas utilizables de ``structures.tsv``."""
    index: dict[str, list[dict[str, str]]] = {}
    if catalog_path is None:
        return index
    data_root = Path(data_root)
    for row in _read_tsv(Path(catalog_path)):
        acc = _plain(row.get("accession"))
        if not acc:
            continue
        if str(row.get("has_pdb", "")).lower() != "true":
            continue
        if str(row.get("status", "")).lower() not in {"ok", "partial"}:
            continue
        path = _resolve_catalog_path(str(row.get("path") or ""), data_root)
        if path is None:
            continue
        index.setdefault(acc, []).append({
            "path": path,
            "source": "catalog",
            "origin": str(row.get("source") or ""),
            "genome": str(row.get("genome") or ""),
        })
    for entries in index.values():
        entries.sort(key=lambda item: (item["origin"], str(item["path"])))
    return index


def _target_candidates(accession: str, genome: str, data_root: Path
                       ) -> list[Path]:
    directory = data_root / "structures" / "afdb" / genome
    return [directory / f"{accession}{suffix}"
            for suffix in (".pdb", ".pdb.gz", ".cif", ".cif.gz")]


def _alternate_candidates(accession: str, genome: str, data_root: Path
                          ) -> list[tuple[str, Path]]:
    out: list[tuple[str, Path]] = []
    afdb = data_root / "structures" / "afdb"
    if afdb.is_dir():
        for genome_dir in sorted(p for p in afdb.iterdir() if p.is_dir()):
            if genome_dir.name == genome:
                continue
            for suffix in (".pdb", ".pdb.gz", ".cif", ".cif.gz"):
                out.append(("afdb_cache", genome_dir / f"{accession}{suffix}"))
    for source, relative in CACHE_ROOTS:
        directory = data_root / relative
        for suffix in (".pdb", ".pdb.gz", ".cif", ".cif.gz"):
            out.append((source, directory / f"{accession}{suffix}"))
    for suffix in (".pdb", ".pdb.gz", ".cif", ".cif.gz"):
        out.append(("structures", data_root / "structures"
                    / f"{accession}{suffix}"))
    return out


def find_cached(accession: str, genome: str, data_root: Path | str, *,
                index: dict[str, list[dict[str, str]]] | None = None
                ) -> dict[str, str] | None:
    """Busca una estructura local usable para ``accession``.

    Orden: carpeta destino → catálogo → otras carpetas AFDB → cachés planas.
    Devuelve ``{"path", "source"}`` o ``None``. No descarga.
    """
    acc = _plain(accession)
    if not acc:
        return None
    genome = safe_genome(genome)
    data_root = Path(data_root)
    for path in _target_candidates(acc, genome, data_root):
        if path.is_file():
            return {"path": str(path), "source": "target"}
    for item in (index or {}).get(acc, ()):
        if Path(item["path"]).is_file():
            return {"path": str(item["path"]), "source": "catalog"}
    for source, path in _alternate_candidates(acc, genome, data_root):
        if path.is_file():
            return {"path": str(path), "source": source}
    return None


def missing_accessions(data_root: Path | str, genome: str, *,
                       accessions: Sequence[str] | None = None,
                       catalog_path: Path | str | None = None) -> list[str]:
    """Accesiones del genoma que no tienen estructura local reutilizable."""
    data_root = Path(data_root)
    values = list(accessions) if accessions is not None else load_accessions(
        data_root, genome)
    index = catalog_index(catalog_path, data_root)
    out = []
    for acc in values:
        if find_cached(acc, genome, data_root, index=index) is None:
            out.append(acc)
    return out


# ---------------------------------------------------------------------------
# Descarga
# ---------------------------------------------------------------------------


def looks_like_pdb(data: bytes) -> bool:
    if not data or len(data) < 20:
        return False
    head = data[:65536]
    return b"ATOM" in head or b"HEADER" in head


def _http_get(url: str, timeout: int) -> bytes:
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": USER_AGENT,
            "Accept": "text/plain, application/octet-stream, */*",
        },
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return bytes(response.read())


def _curl_get(url: str, timeout: int) -> bytes:
    command = [
        "curl", "-L", "--fail", "--silent", "--show-error",
        "--max-time", str(int(timeout)), "-A", USER_AGENT, url,
    ]
    result = subprocess.run(command, capture_output=True, timeout=timeout + 15)
    if result.returncode != 0:
        detail = (result.stderr or b"").decode("utf-8", "replace").strip()
        raise OSError(
            f"curl returncode={result.returncode}: {detail[:300]}")
    return bytes(result.stdout)


def _fetch_bytes(url: str, timeout: int, backend: str,
                 fetcher: Callable[[str, int], bytes] | None) -> bytes:
    if fetcher is not None:
        return bytes(fetcher(url, timeout))
    if backend == "curl":
        return _curl_get(url, timeout)
    return _http_get(url, timeout)


def _write_new(dest: Path, data: bytes) -> bool:
    """Publica ``data`` en ``dest`` sin sobrescribir. ``True`` si lo creó.

    Se escribe primero un temporal en el mismo directorio y se publica con
    ``os.link`` (falla con ``FileExistsError`` si alguien ganó la carrera).
    Si el sistema no permite enlaces, se cae a ``open('xb')``.
    """
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=dest.name + ".", suffix=".part", dir=str(dest.parent))
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
        try:
            os.link(tmp, dest)
            return True
        except FileExistsError:
            return False
        except OSError:
            try:
                with dest.open("xb") as fh:
                    fh.write(data)
            except FileExistsError:
                return False
            return True
    finally:
        try:
            tmp.unlink()
        except FileNotFoundError:
            pass


def download_accession(accession: str, dest: Path, *,
                       timeout: int = DEFAULT_TIMEOUT,
                       retries: int = DEFAULT_RETRIES,
                       retry_delay: float = DEFAULT_RETRY_DELAY,
                       backend: str = "urllib",
                       fetcher: Callable[[str, int], bytes] | None = None
                       ) -> dict[str, Any]:
    """Descarga una accesión AFDB v6 a ``dest``. Nunca sobrescribe."""
    acc = safe_accession(accession)
    dest = Path(dest)
    if dest.exists():
        return {
            "accession": acc, "status": "cached", "path": str(dest),
            "url": AFDB_URL_TEMPLATE.format(acc=acc), "attempts": 0,
            "bytes": dest.stat().st_size, "sha256": "", "error": "",
        }
    if backend not in {"urllib", "curl"}:
        raise ValueError(f"backend inválido: {backend!r}")
    url = AFDB_URL_TEMPLATE.format(acc=acc)
    attempts = 0
    last_error = ""
    for attempt in range(1, max(1, int(retries)) + 1):
        attempts = attempt
        try:
            data = _fetch_bytes(url, int(timeout), backend, fetcher)
            if not looks_like_pdb(data):
                raise ValueError("la respuesta no parece un PDB AlphaFold")
            created = _write_new(dest, data)
            if not created:
                return {
                    "accession": acc, "status": "cached", "path": str(dest),
                    "url": url, "attempts": attempts,
                    "bytes": dest.stat().st_size, "sha256": "", "error": "",
                }
            return {
                "accession": acc,
                "status": "downloaded",
                "path": str(dest),
                "url": url,
                "attempts": attempts,
                "bytes": len(data),
                "sha256": hashlib.sha256(data).hexdigest(),
                "error": "",
            }
        except urllib.error.HTTPError as exc:
            code = getattr(exc, "code", None)
            last_error = f"HTTP {code}: {getattr(exc, 'reason', exc)}"
            if code in {404, 410}:
                break
        except Exception as exc:  # noqa: BLE001 - se reporta al summary
            last_error = f"{type(exc).__name__}: {exc}"
        if attempt < int(retries) and retry_delay > 0:
            time.sleep(min(float(retry_delay) * (2 ** (attempt - 1)), 60.0))
    return {
        "accession": acc, "status": "failed", "path": str(dest), "url": url,
        "attempts": attempts, "bytes": 0, "sha256": "", "error": last_error,
    }


# ---------------------------------------------------------------------------
# Orquestación
# ---------------------------------------------------------------------------


def fetch_accessions(genome: str, accessions: Sequence[str],
                     data_root: Path | str, out_root: Path | str, *,
                     dry_run: bool = False,
                     timeout: int = DEFAULT_TIMEOUT,
                     retries: int = DEFAULT_RETRIES,
                     retry_delay: float = DEFAULT_RETRY_DELAY,
                     backend: str = "urllib",
                     limit: int = 0,
                     catalog_path: Path | str | None = None,
                     fetcher: Callable[[str, int], bytes] | None = None,
                     logger: Callable[[str], None] | None = None
                     ) -> dict[str, Any]:
    """Completa las accesiones que falten y escribe ``fetch_summary.json``."""
    genome = safe_genome(genome)
    data_root = Path(data_root)
    out_root = Path(out_root)
    target_dir = data_root / "structures" / "afdb" / genome
    if catalog_path is None:
        catalog_path = (out_root / "structure_catalog" / "structures.tsv")
    catalog_path = Path(catalog_path)
    index = catalog_index(catalog_path, data_root)

    requested: list[str] = []
    seen: set[str] = set()
    for value in accessions:
        acc = _plain(value)
        if not acc or acc in seen:
            continue
        seen.add(acc)
        requested.append(acc)

    items: list[dict[str, Any]] = []
    network_attempts = 0
    for acc in requested:
        if not _ACCESSION_RE.match(acc) or ".." in acc:
            items.append({
                "accession": acc, "status": "invalid", "path": "",
                "url": "", "attempts": 0, "bytes": 0, "sha256": "",
                "error": "accesión inválida",
            })
            continue
        cached = find_cached(acc, genome, data_root, index=index)
        if cached is not None:
            items.append({
                "accession": acc,
                "status": ("cached" if cached["source"] == "target"
                           else "catalog_cached" if cached["source"] == "catalog"
                           else "cache_hit"),
                "path": cached["path"],
                "cache_source": cached["source"],
                "url": "", "attempts": 0,
                "bytes": (Path(cached["path"]).stat().st_size
                          if Path(cached["path"]).is_file() else 0),
                "sha256": "", "error": "",
            })
            continue
        if dry_run:
            items.append({
                "accession": acc, "status": "planned", "path": "",
                "url": AFDB_URL_TEMPLATE.format(acc=acc), "attempts": 0,
                "bytes": 0, "sha256": "", "error": "",
            })
            continue
        if limit and network_attempts >= int(limit):
            items.append({
                "accession": acc, "status": "deferred", "path": "",
                "url": AFDB_URL_TEMPLATE.format(acc=acc), "attempts": 0,
                "bytes": 0, "sha256": "", "error": "",
            })
            continue
        network_attempts += 1
        result = download_accession(
            acc, target_dir / f"{acc}.pdb",
            timeout=timeout, retries=retries, retry_delay=retry_delay,
            backend=backend, fetcher=fetcher,
        )
        if logger is not None:
            logger(f"structure_fetch: {acc} -> {result['status']}")
        items.append({
            "accession": acc,
            "status": result["status"],
            "path": result.get("path", ""),
            "url": result.get("url", ""),
            "attempts": result.get("attempts", 0),
            "bytes": result.get("bytes", 0),
            "sha256": result.get("sha256", ""),
            "error": result.get("error", ""),
        })

    counts = Counter(item["status"] for item in items)
    summary: dict[str, Any] = {
        "module": "structure_fetch",
        "schema": SUMMARY_SCHEMA,
        "cache_first": True,
        "generated_at": datetime.now(timezone.utc).isoformat(
            timespec="seconds"),
        "genome": genome,
        "dry_run": bool(dry_run),
        "url_template": AFDB_URL_TEMPLATE,
        "target_dir": str(target_dir),
        "catalog": str(catalog_path),
        "catalog_exists": catalog_path.is_file(),
        "requested": len(requested),
        "downloaded": counts.get("downloaded", 0),
        "cached": (counts.get("cached", 0)
                   + counts.get("catalog_cached", 0)
                   + counts.get("cache_hit", 0)),
        "planned": counts.get("planned", 0),
        "failed": counts.get("failed", 0) + counts.get("invalid", 0),
        "deferred": counts.get("deferred", 0),
        "network_attempts": network_attempts,
        "bytes_downloaded": sum(item["bytes"] for item in items
                                if item["status"] == "downloaded"),
        "by_status": dict(sorted(counts.items())),
        "items": items,
        "warnings": [],
        "limits": [
            "Solo AFDB v6; no PDB experimental ni PAE.",
            "No pliega, no ejecuta pockets y no modifica el catálogo.",
            "Nunca sobrescribe un archivo existente.",
            "Una respuesta que no parece PDB se descarta.",
        ],
    }
    if not requested:
        summary["warnings"].append("No se encontraron accesiones para el genoma.")
    if not catalog_path.is_file():
        summary["warnings"].append(
            "No hay catálogo local; se usó el escaneo directo de cachés.")
    if dry_run:
        summary["warnings"].append(
            "dry-run: no se descargó nada; solo se planificó.")
    if summary["cached"]:
        summary["warnings"].append(
            f"{summary['cached']} accesiones ya estaban en caché.")
    if summary["failed"]:
        summary["warnings"].append(
            f"{summary['failed']} accesiones fallaron; revisa items[].error.")

    out_dir = out_root / "structure_fetch" / genome
    out_dir.mkdir(parents=True, exist_ok=True)
    summary_path = out_dir / "fetch_summary.json"
    summary["summary_path"] = str(summary_path)
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    return summary


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------


def _status(data_root: Path) -> ModuleStatus:
    data_root = Path(data_root)
    if not data_root.is_dir():
        return ModuleStatus(
            False,
            ("No existe data_root.",),
            {"mode": "species", "data_root": str(data_root)},
        )
    catalog = data_root.parent / "out" / "structure_catalog" / "structures.tsv"
    return ModuleStatus(
        True,
        detail={
            "mode": "species",
            "data_root": str(data_root),
            "afdb_dir": str(data_root / "structures" / "afdb"),
            "catalog": str(catalog),
            "catalog_exists": catalog.is_file(),
            "network": "no comprobada (solo al ejecutar)",
            "url": AFDB_URL_TEMPLATE,
        },
    )


@credit("SRC:afdb", "SRC:pdb", "SRC:uniprot", role="descarga cache-first")
def _run(ctx: RunContext, inputs: Any = None) -> ModuleResult:
    genome = inputs
    if isinstance(inputs, dict):
        genome = inputs.get("genome") or inputs.get("id") or ""
    genome = str(genome or "").strip()
    if not genome:
        return ModuleResult(
            "structure_fetch", False,
            error="Selecciona un genoma para descargar sus estructuras.",
        )
    try:
        genome = safe_genome(genome)
    except ValueError as exc:
        return ModuleResult("structure_fetch", False, error=str(exc))

    cfg = ctx.config
    accessions = load_accessions(
        ctx.data_root, genome,
        include_genes=bool(cfg.get("include_genes", True)),
        include_tf_candidates=bool(cfg.get("include_tf_candidates", True)),
    )
    summary = fetch_accessions(
        genome, accessions, ctx.data_root, ctx.out_root,
        dry_run=bool(cfg.get("dry_run", False)),
        timeout=int(cfg.get("timeout", DEFAULT_TIMEOUT)),
        retries=int(cfg.get("retries", DEFAULT_RETRIES)),
        retry_delay=float(cfg.get("retry_delay", DEFAULT_RETRY_DELAY)),
        backend=str(cfg.get("backend", "urllib")),
        limit=int(cfg.get("limit", 0)),
        logger=ctx.log,
    )
    ok = not summary["failed"]
    error = None
    if not ok:
        first = next((item for item in summary["items"]
                      if item["status"] in {"failed", "invalid"}), {})
        error = (f"{summary['failed']} accesiones fallaron; "
                 f"ejemplo: {first.get('accession', '?')}: "
                 f"{first.get('error', 'sin detalle')}")
    ctx.log(
        f"structure_fetch: {summary['requested']} accesiones, "
        f"{summary['downloaded']} descargadas, {summary['cached']} en caché, "
        f"{summary['failed']} fallidas."
    )
    return ModuleResult(
        "structure_fetch",
        ok,
        outputs={
            "summary": Path(summary["summary_path"]),
            # Compatibilidad con modules/executor.py, que mapea
            # "structures" -> "source" para este módulo.
            "source": Path(summary["target_dir"]),
        },
        metrics={
            "genome": genome,
            "requested": summary["requested"],
            "downloaded": summary["downloaded"],
            "cached": summary["cached"],
            "planned": summary["planned"],
            "failed": summary["failed"],
            "deferred": summary["deferred"],
            "dry_run": summary["dry_run"],
            "target_dir": summary["target_dir"],
        },
        warnings=list(summary["warnings"]),
        error=error,
    )


def _selftest() -> str:
    url = AFDB_URL_TEMPLATE.format(acc="P00579")
    assert url == ("https://alphafold.ebi.ac.uk/files/"
                   "AF-P00579-F1-model_v6.pdb")
    assert looks_like_pdb(MINIMAL_PDB)
    assert not looks_like_pdb(b"<html>error</html>")
    with tempfile.TemporaryDirectory(prefix="structure_fetch_selftest_") as td:
        dest = Path(td) / "P1.pdb"
        assert _write_new(dest, MINIMAL_PDB) is True
        assert _write_new(dest, MINIMAL_PDB) is False
        assert dest.read_bytes() == MINIMAL_PDB
    assert safe_accession("P00579") == "P00579"
    try:
        safe_accession("../malo")
    except ValueError:
        pass
    else:  # pragma: no cover - contrato de seguridad
        raise AssertionError("safe_accession aceptó una ruta insegura")
    return "URL v6, validación PDB y no-sobrescritura OK"


MODULE = Module(
    id="structure_fetch",
    name="Descargar estructuras AFDB",
    summary="Completa las accesiones sin estructura local descargando "
            "AlphaFold DB v6; reutiliza el catálogo y nunca sobrescribe.",
    order=39,
    category="estructura",
    scope="species",
    modes=("species",),
    version="1.1.0",
    consumes=("genes", "tf_candidates"),
    produces=("structures",),
    options=(
        Option("dry_run", "Solo planificar (sin red)", "bool", False,
               help="No descarga; escribe el resumen con lo que faltaría."),
        Option("timeout", "Timeout por descarga (s)", "int", DEFAULT_TIMEOUT,
               min=5, max=600, step=5),
        Option("retries", "Reintentos por accesión", "int", DEFAULT_RETRIES,
               min=1, max=10, step=1),
        Option("retry_delay", "Espera entre reintentos (s)", "float",
               DEFAULT_RETRY_DELAY, min=0.0, max=60.0, step=0.5,
               advanced=True),
        Option("backend", "Cliente HTTP", "select", "urllib",
               choices=("urllib", "curl"),
               help="urllib usa la biblioteca estándar; curl requiere el binario."),
        Option("limit", "Máximo de descargas nuevas", "int", 0,
               min=0, max=100000, step=1,
               help="0 = todas las que falten; las cachés no cuentan."),
        Option("include_genes", "Leer genes.tsv", "bool", True),
        Option("include_tf_candidates", "Leer tf_candidates.tsv", "bool", True),
    ),
    docs="modules/structure_fetch/README.md",
    input_kind="genome",
    run_label="Descargar faltantes",
    deliverable="structures",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: ("1–3 s por accesión nueva; "
                             "las cacheadas son instantáneas"),
)


# ---------------------------------------------------------------------------
# CLI mínimo
# ---------------------------------------------------------------------------


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--data-root", type=Path,
                        default=PROJECT_ROOT / "data")
    parser.add_argument("--out-root", type=Path,
                        default=PROJECT_ROOT / "out")
    parser.add_argument("--catalog", type=Path, default=None)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--timeout", type=int, default=DEFAULT_TIMEOUT)
    parser.add_argument("--retries", type=int, default=DEFAULT_RETRIES)
    parser.add_argument("--backend", choices=("urllib", "curl"),
                        default="urllib")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    accessions = load_accessions(args.data_root, args.genome)
    summary = fetch_accessions(
        args.genome, accessions, args.data_root, args.out_root,
        dry_run=args.dry_run, timeout=args.timeout, retries=args.retries,
        backend=args.backend, limit=args.limit,
        catalog_path=args.catalog,
    )
    if args.json:
        print(json.dumps(summary, ensure_ascii=False, indent=2))
    else:
        print(f"genoma={summary['genome']} pedidas={summary['requested']} "
              f"descargadas={summary['downloaded']} cacheadas={summary['cached']} "
              f"planificadas={summary['planned']} fallidas={summary['failed']} "
              f"resumen={summary['summary_path']}")
    return 1 if summary["failed"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
