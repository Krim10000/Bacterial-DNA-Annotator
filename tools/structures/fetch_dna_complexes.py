#!/usr/bin/env python3
"""Inventario local y recuperación de complejos proteína-ADN desde RCSB PDB.

Dos subcomandos:

``inventory``
    Recorre ``data/``, detecta cadenas de proteína y de ácido nucleico en
    archivos PDB/mmCIF (incluidos ``.gz``), marca AlphaFold y deduplica por
    PDB ID. No copia ni mueve archivos.

``fetch``
    Consulta la API de búsqueda de RCSB PDB para complejos proteína/ADN cuya
    fuente taxonómica sea Bacteria, excluye los PDB ID ya presentes en
    ``data/`` y descarga los archivos ``.pdb`` que falten en la carpeta de
    destino. No sobrescribe archivos existentes.

El script no modifica módulos ni salidas previas. Escribe inventario,
metadatos y procedencia en ``--meta-dir`` (por defecto
``out/dna_interface_data_recovery``).

Uso:
    python tools/structures/fetch_dna_complexes.py inventory \
        --data-root data --out-dir out/dna_interface_data_recovery

    python tools/structures/fetch_dna_complexes.py fetch \
        --data-root data \
        --out-dir data/structures/pdb_contacts_expanded \
        --meta-dir out/dna_interface_data_recovery \
        --workers 12

Solo red para ``fetch``. Fuente: RCSB PDB (https://www.rcsb.org/), datos bajo
CC0 1.0 Universal.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import gzip
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Iterator

# Permitir ``python tools/structures/fetch_dna_complexes.py`` desde dna_poc/.
_PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from modules.dna_interface_dictionary import (  # noqa: E402
    AA_RESIDUES,
    nucleic_type,
)

SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL_URL = "https://data.rcsb.org/graphql"
DOWNLOAD_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
RCSB_LICENSE_URL = "https://www.rcsb.org/pages/policies"
CC0_URL = "https://creativecommons.org/publicdomain/zero/1.0/"
USER_AGENT = "dna-poc-interface-recovery/1.0 (local research)"

PDB_ID_RE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
PDB_SUFFIXES = {".pdb", ".ent", ".cif", ".mmcif"}

INVENTORY_FIELDS = (
    "path",
    "format",
    "pdb_id",
    "pdb_id_source",
    "is_alphafold",
    "size_kb",
    "protein_chains",
    "dna_chains",
    "rna_chains",
    "has_protein",
    "has_dna",
    "has_rna",
    "has_protein_dna",
    "dna_type",
    "notes",
)

METADATA_FIELDS = (
    "pdb_id",
    "title",
    "experimental_method",
    "resolution",
    "deposited_atom_count",
    "protein_organisms",
    "protein_taxids",
    "dna_organisms",
    "families",
    "priority_bucket",
    "priority_rank",
    "protein_descriptions",
)

MANIFEST_FIELDS = (
    "pdb_id",
    "status",
    "bytes",
    "priority_bucket",
    "title",
    "protein_organisms",
    "families",
    "experimental_method",
    "resolution",
    "url",
    "license",
    "downloaded_at",
    "error",
)

#: Etiquetas descriptivas derivadas del título/descripción de RCSB. No son
#: una anotación funcional curada ni una familia Pfam/CATH.
FAMILY_RULES: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("sigma_factor", (r"\bsigma\s*factor", r"\bsigma\s*[0-9]{1,2}\b", r"\bsigma-?[A-Z]\b")),
    ("transcription_factor", (
        r"transcription factor", r"transcriptional regulator", r"transcriptional activator",
        r"transcriptional repressor", r"\brepressor\b", r"\bactivator\b",
        r"two-component", r"response regulator",
    )),
    ("nucleoid_associated", (
        r"nucleoid", r"\bH-NS\b", r"\bIHF\b", r"\bHU\b", r"\bFis\b", r"\bDps\b",
        r"\bNAP\b", r"histone-like",
    )),
    ("restriction_modification", (r"restriction", r"methyltransferase", r"endonuclease")),
    ("polymerase", (r"polymerase",)),
    ("recombinase_integrase", (r"integrase", r"recombinase", r"\bCre\b", r"\bFlp\b", r"transposase")),
    ("crispr_cas", (r"crispr", r"\bCas[0-9]")),
    ("nuclease_repair", (r"nuclease", r"exonuclease", r"glycosylase", r"\bMut[LSH]\b")),
    ("helicase_topoisomerase", (r"helicase", r"topoisomerase", r"gyrase")),
)

PRIORITY_ORDER = {
    "sigma_factor": 0,
    "nucleoid_associated": 1,
    "transcription_factor": 2,
    "other": 3,
}


# ---------------------------------------------------------------------------
# Utilidades generales
# ---------------------------------------------------------------------------


def _utc_now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", errors="replace")
    return open(path, "rt", errors="replace")


def _rel(path: Path, root: Path) -> str:
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except (ValueError, OSError):
        return path.as_posix()


def _write_tsv(path: Path, fields: Iterable[str], rows: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = tuple(fields)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fields})


def _post_json(url: str, payload: dict[str, Any], *, timeout: int = 60,
               retries: int = 4) -> dict[str, Any]:
    body = json.dumps(payload).encode("utf-8")
    last: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url, data=body,
                headers={"Content-Type": "application/json", "User-Agent": USER_AGENT},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code in (429, 500, 502, 503, 504) and attempt + 1 < retries:
                time.sleep(2 ** attempt)
                continue
            raise
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last = exc
            if attempt + 1 < retries:
                time.sleep(2 ** attempt)
                continue
            raise
    raise RuntimeError(f"fallo de red tras {retries} intentos: {last}")


# ---------------------------------------------------------------------------
# Detección de cadenas
# ---------------------------------------------------------------------------


def _empty_chains() -> dict[str, set[str]]:
    return {}


def _scan_pdb(path: Path) -> tuple[dict[str, set[str]], str]:
    """Devuelve ``{cadena: residuos}`` del primer modelo y una nota."""
    chains: dict[str, set[str]] = {}
    models = 0
    note = ""
    try:
        with _open_text(path) as fh:
            for line in fh:
                record = line[:6]
                if record.startswith("MODEL"):
                    models += 1
                    if models > 1:
                        break
                    continue
                if record not in ("ATOM  ", "HETATM"):
                    continue
                resname = line[17:20].strip()
                chain = line[21:22].strip() or "_"
                if resname:
                    chains.setdefault(chain, set()).add(resname)
    except (OSError, EOFError, gzip.BadGzipFile) as exc:
        note = f"lectura fallida: {type(exc).__name__}"
    if models > 1:
        note = (note + "; " if note else "") + "solo primer modelo"
    return chains, note


def _cif_atom_columns(lines: list[str]) -> tuple[dict[str, int] | None, int]:
    """Localiza el loop ``_atom_site`` y devuelve índices de columnas."""
    tags: list[str] = []
    start = -1
    for idx, line in enumerate(lines):
        stripped = line.strip()
        if stripped.startswith("_atom_site."):
            if start < 0:
                start = idx
            tags.append(stripped.split(".", 1)[1])
        elif start >= 0 and not stripped.startswith("_") and stripped not in ("", "loop_"):
            break
    if not tags:
        return None, -1
    index = {tag: pos for pos, tag in enumerate(tags)}

    def pick(*names: str) -> int | None:
        for name in names:
            if name in index:
                return index[name]
        return None

    cols = {
        "group": pick("group_PDB"),
        "resname": pick("auth_comp_id", "label_comp_id", "pdbx_auth_comp_id"),
        "chain": pick("auth_asym_id", "label_asym_id", "pdbx_auth_asym_id"),
        "model": pick("pdbx_PDB_model_num"),
    }
    if cols["resname"] is None or cols["chain"] is None:
        return None, -1
    return cols, start


def _scan_cif(path: Path) -> tuple[dict[str, set[str]], str]:
    """Parser ligero de ``_atom_site`` (suficiente para inventario)."""
    chains: dict[str, set[str]] = {}
    note = ""
    try:
        with _open_text(path) as fh:
            head: list[str] = []
            for line in fh:
                head.append(line)
                if len(head) >= 400:
                    break
        cols, start = _cif_atom_columns(head)
        if cols is None:
            return {}, "sin _atom_site legible"
        first_model: str | None = None
        with _open_text(path) as fh:
            for idx, line in enumerate(fh):
                if idx <= start:
                    continue
                stripped = line.strip()
                if not stripped or stripped.startswith("#"):
                    if chains:
                        break
                    continue
                if stripped.startswith("_"):
                    continue
                parts = stripped.split()
                if len(parts) <= max(c for c in cols.values() if c is not None):
                    continue
                group = parts[cols["group"]] if cols["group"] is not None else "ATOM"
                if group not in ("ATOM", "HETATM"):
                    continue
                if cols["model"] is not None:
                    model = parts[cols["model"]]
                    if first_model is None:
                        first_model = model
                    elif model != first_model:
                        continue
                resname = parts[cols["resname"]].strip("'\"")
                chain = parts[cols["chain"]].strip("'\"") or "_"
                if resname and resname not in (".", "?"):
                    chains.setdefault(chain, set()).add(resname)
    except (OSError, EOFError, gzip.BadGzipFile) as exc:
        note = f"lectura fallida: {type(exc).__name__}"
    return chains, note


def _classify_chains(chains: dict[str, set[str]]) -> dict[str, Any]:
    protein = 0
    dna = 0
    rna = 0
    types: set[str] = set()
    for resnames in chains.values():
        has_protein = any(r in AA_RESIDUES for r in resnames)
        ntype = nucleic_type(resnames)
        if has_protein:
            protein += 1
        if ntype == "dna":
            dna += 1
            types.add("dna")
        elif ntype == "ambiguous_dna":
            dna += 1
            types.add("ambiguous_dna")
        elif ntype == "rna":
            rna += 1
            types.add("rna")
    return {
        "protein_chains": protein,
        "dna_chains": dna,
        "rna_chains": rna,
        "has_protein": protein > 0,
        "has_dna": dna > 0,
        "has_rna": rna > 0,
        "has_protein_dna": protein > 0 and dna > 0,
        "dna_type": "+".join(sorted(types)) if types else "",
    }


def _pdb_id_from_path(path: Path) -> tuple[str, str]:
    """ID por nombre de archivo o, si no, por cabecera HEADER/_entry.id."""
    name = path.name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    stem = Path(name).stem
    if PDB_ID_RE.match(stem):
        return stem.upper(), "filename"
    try:
        with _open_text(path) as fh:
            for _ in range(200):
                line = fh.readline()
                if not line:
                    break
                if line.startswith("HEADER") and len(line) >= 66:
                    candidate = line[62:66].strip().upper()
                    if PDB_ID_RE.match(candidate):
                        return candidate, "header"
                if line.startswith("_entry.id"):
                    token = line.split()[-1].strip("'\"")
                    if PDB_ID_RE.match(token):
                        return token.upper(), "mmcif_entry_id"
    except (OSError, EOFError, gzip.BadGzipFile):
        pass
    return "", ""


def _is_alphafold(path: Path) -> bool:
    lowered = path.as_posix().lower()
    if "afdb" in lowered or path.name.upper().startswith(("AF-", "AF_")):
        return True
    try:
        with _open_text(path) as fh:
            for _ in range(80):
                line = fh.readline()
                if not line:
                    break
                if "ALPHAFOLD" in line.upper():
                    return True
    except (OSError, EOFError, gzip.BadGzipFile):
        pass
    return False


def scan_structure_file(path: Path) -> dict[str, Any]:
    suffix = path.suffix.lower()
    fmt = "pdb"
    if suffix in (".cif", ".mmcif"):
        fmt = "mmcif"
        chains, note = _scan_cif(path)
    else:
        if suffix == ".gz":
            fmt = "pdb.gz"
        chains, note = _scan_pdb(path)
    info = _classify_chains(chains)
    pdb_id, id_source = _pdb_id_from_path(path)
    try:
        size_kb = round(path.stat().st_size / 1024, 1)
    except OSError:
        size_kb = ""
    return {
        "path": str(path),
        "format": fmt,
        "pdb_id": pdb_id,
        "pdb_id_source": id_source,
        "is_alphafold": _is_alphafold(path),
        "size_kb": size_kb,
        **info,
        "notes": note,
    }


def iter_structure_files(data_root: Path) -> Iterator[Path]:
    for path in sorted(data_root.rglob("*")):
        if not path.is_file():
            continue
        name = path.name.lower()
        suffix = path.suffix.lower()
        if suffix in PDB_SUFFIXES or name.endswith((".pdb.gz", ".cif.gz", ".ent.gz")):
            yield path


def collect_local_pdb_ids(data_root: Path, workers: int = 16,
                         exclude_dirs: Iterable[Path] = ()) -> tuple[dict[str, list[str]], int]:
    """Escanea cabeceras/nombres y devuelve ``{pdb_id: [rutas]}``.

    ``exclude_dirs`` permite no contar la propia carpeta de destino como
    "ya presente" al reejecutar una descarga.
    """
    excludes = [Path(p).resolve() for p in exclude_dirs]

    def excluded(path: Path) -> bool:
        try:
            resolved = path.resolve()
        except OSError:
            return False
        return any(resolved.is_relative_to(base) for base in excludes)

    files = [p for p in data_root.rglob("*")
             if p.is_file() and not excluded(p)
             and (p.suffix.lower() in PDB_SUFFIXES
                  or p.name.lower().endswith(".pdb.gz"))]

    def one(path: Path) -> tuple[str, str]:
        pdb_id, _ = _pdb_id_from_path(path)
        return pdb_id, str(path)

    ids: dict[str, list[str]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        for pdb_id, path in pool.map(one, files, chunksize=64):
            if pdb_id:
                ids.setdefault(pdb_id, []).append(path)
    return ids, len(files)


# ---------------------------------------------------------------------------
# Subcomando: inventory
# ---------------------------------------------------------------------------


def run_inventory(args: argparse.Namespace) -> int:
    data_root = Path(args.data_root)
    out_dir = Path(args.out_dir)
    if not data_root.exists():
        print(f"[inventory] no existe {data_root}", file=sys.stderr)
        return 2
    out_dir.mkdir(parents=True, exist_ok=True)

    files = list(iter_structure_files(data_root))
    print(f"[inventory] {len(files)} archivos de estructura bajo {data_root}")

    rows: list[dict[str, Any]] = []
    errors: list[str] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futures = {pool.submit(scan_structure_file, path): path for path in files}
        for done, future in enumerate(concurrent.futures.as_completed(futures), 1):
            path = futures[future]
            try:
                rows.append(future.result())
            except Exception as exc:  # noqa: BLE001 - se registra y se sigue
                errors.append(f"{path}: {type(exc).__name__}: {exc}")
                rows.append({"path": str(path), "format": path.suffix.lstrip("."),
                             "notes": f"error: {type(exc).__name__}"})
            if done % 2000 == 0:
                print(f"[inventory] {done}/{len(files)}")

    rows.sort(key=lambda r: str(r.get("path", "")))
    tsv_path = out_dir / "local_structure_inventory.tsv"
    _write_tsv(tsv_path, INVENTORY_FIELDS, rows)

    by_format: dict[str, int] = {}
    ids: dict[str, list[str]] = {}
    for row in rows:
        by_format[row.get("format", "?")] = by_format.get(row.get("format", "?"), 0) + 1
        pid = str(row.get("pdb_id") or "")
        if pid:
            ids.setdefault(pid, []).append(str(row.get("path")))

    protein_dna = [r for r in rows if r.get("has_protein_dna")]
    afdb = [r for r in rows if r.get("is_alphafold")]
    summary = {
        "generated_at": _utc_now(),
        "data_root": str(data_root),
        "total_files": len(rows),
        "by_format": dict(sorted(by_format.items())),
        "pdb_ids_unique": len(ids),
        "files_with_pdb_id": sum(len(v) for v in ids.values()),
        "duplicate_pdb_ids": sum(1 for v in ids.values() if len(v) > 1),
        "duplicate_files": sum(len(v) - 1 for v in ids.values() if len(v) > 1),
        "files_with_protein": sum(1 for r in rows if r.get("has_protein")),
        "files_with_dna": sum(1 for r in rows if r.get("has_dna")),
        "files_with_rna": sum(1 for r in rows if r.get("has_rna")),
        "files_with_protein_dna": len(protein_dna),
        "files_with_protein_rna": sum(1 for r in rows if r.get("has_protein") and r.get("has_rna")),
        "alphafold_files": len(afdb),
        "alphafold_with_dna": sum(1 for r in afdb if r.get("has_dna")),
        "protein_dna_ids": sorted({str(r.get("pdb_id")) for r in protein_dna if r.get("pdb_id")}),
        "protein_dna_paths": [str(r.get("path")) for r in protein_dna],
        "duplicate_id_examples": {
            pid: paths[:5] for pid, paths in sorted(ids.items()) if len(paths) > 1
        },
        "errors": errors[:20],
        "error_count": len(errors),
        "notes": [
            "Detección por residuos presentes en _atom_site/ATOM-HETATM; solo primer modelo.",
            "has_protein_dna exige al menos una cadena proteica y una cadena DNA/ambiguous_dna.",
            "AlphaFold se marca por ruta afdb/, prefijo AF- o cabecera ALPHAFOLD.",
            "No se copiaron ni movieron archivos.",
        ],
        "outputs": {"inventory_tsv": str(tsv_path)},
    }
    json_path = out_dir / "local_structure_inventory.json"
    json_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2, sort_keys=True),
                         encoding="utf-8")
    print(f"[inventory] PDB únicos={summary['pdb_ids_unique']} "
          f"proteína+ADN={summary['files_with_protein_dna']} "
          f"AlphaFold={summary['alphafold_files']}")
    print(f"[inventory] escrito {tsv_path}")
    print(f"[inventory] escrito {json_path}")
    return 0


# ---------------------------------------------------------------------------
# Subcomando: fetch
# ---------------------------------------------------------------------------


def search_bacteria_protein_dna() -> dict[str, Any]:
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "text", "parameters": {
                    "attribute": "rcsb_entry_info.polymer_composition",
                    "operator": "exact_match", "value": "protein/na"}},
                {"type": "terminal", "service": "text", "parameters": {
                    "attribute": "entity_poly.rcsb_entity_polymer_type",
                    "operator": "exact_match", "value": "DNA"}},
                {"type": "terminal", "service": "text", "parameters": {
                    "attribute": "rcsb_entity_source_organism.taxonomy_lineage.name",
                    "operator": "exact_match", "value": "Bacteria"}},
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 10000}},
    }
    response = _post_json(SEARCH_URL, query, timeout=90)
    result_set = response.get("result_set") or []
    return {
        "query": query,
        "total_count": response.get("total_count", len(result_set)),
        "ids": [item["identifier"] for item in result_set],
    }


_METADATA_QUERY = """
query($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    struct { title }
    rcsb_entry_info { experimental_method resolution_combined deposited_atom_count polymer_composition }
    polymer_entities {
      entity_poly { rcsb_entity_polymer_type }
      rcsb_entity_source_organism {
        scientific_name
        ncbi_taxonomy_id
        taxonomy_lineage { name }
      }
      rcsb_polymer_entity { pdbx_description }
    }
  }
}
"""


def _is_synthetic(name: str) -> bool:
    lowered = name.lower()
    return any(tok in lowered for tok in ("synthetic", "artificial", "unknown", "unidentified"))


def _families_from_text(text: str) -> list[str]:
    lowered = text.lower()
    found: list[str] = []
    for label, patterns in FAMILY_RULES:
        if any(re.search(pattern, lowered, flags=re.IGNORECASE) for pattern in patterns):
            found.append(label)
    return found or ["other"]


def fetch_metadata(ids: list[str], batch_size: int = 50,
                   workers: int = 4) -> tuple[dict[str, dict[str, Any]], list[str]]:
    batches = [ids[i:i + batch_size] for i in range(0, len(ids), batch_size)]

    def one(batch: list[str]) -> tuple[list[dict[str, Any]], str]:
        try:
            response = _post_json(GRAPHQL_URL, {"query": _METADATA_QUERY,
                                               "variables": {"ids": batch}}, timeout=90)
        except Exception as exc:  # noqa: BLE001
            return [], f"{batch[:2]}...: {type(exc).__name__}: {exc}"
        if response.get("errors"):
            return [], f"{batch[:2]}...: graphql errors: {response['errors'][:1]}"
        return (response.get("data") or {}).get("entries") or [], ""

    metadata: dict[str, dict[str, Any]] = {}
    errors: list[str] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        for entries, error in pool.map(one, batches):
            if error:
                errors.append(error)
            for entry in entries:
                metadata[str(entry["rcsb_id"]).upper()] = entry
    return metadata, errors


def metadata_row(entry: dict[str, Any] | None, pdb_id: str) -> dict[str, Any]:
    if not entry:
        return {"pdb_id": pdb_id, "title": "", "families": "other",
                "priority_bucket": "other", "priority_rank": PRIORITY_ORDER["other"]}
    title = ((entry.get("struct") or {}).get("title") or "").strip()
    info = entry.get("rcsb_entry_info") or {}
    resolution = info.get("resolution_combined") or []
    protein_orgs: list[str] = []
    protein_taxids: list[str] = []
    dna_orgs: list[str] = []
    descriptions: list[str] = []
    for entity in entry.get("polymer_entities") or []:
        etype = ((entity.get("entity_poly") or {}).get("rcsb_entity_polymer_type") or "")
        desc = ((entity.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "").strip()
        if desc:
            descriptions.append(desc)
        for org in entity.get("rcsb_entity_source_organism") or []:
            name = (org.get("scientific_name") or "").strip()
            taxid = str(org.get("ncbi_taxonomy_id") or "")
            if not name or _is_synthetic(name):
                continue
            target = protein_orgs if etype == "Protein" else dna_orgs
            target.append(name)
            if etype == "Protein" and taxid:
                protein_taxids.append(taxid)
    families = _families_from_text(" ".join([title, *descriptions]))
    bucket = families[0] if families else "other"
    if "sigma_factor" in families:
        bucket = "sigma_factor"
    elif "nucleoid_associated" in families:
        bucket = "nucleoid_associated"
    elif "transcription_factor" in families:
        bucket = "transcription_factor"
    else:
        bucket = "other"
    return {
        "pdb_id": pdb_id,
        "title": title,
        "experimental_method": info.get("experimental_method") or "",
        "resolution": resolution[0] if isinstance(resolution, list) and resolution else (resolution or ""),
        "deposited_atom_count": info.get("deposited_atom_count") or "",
        "protein_organisms": "; ".join(sorted(set(protein_orgs))),
        "protein_taxids": ";".join(sorted(set(protein_taxids))),
        "dna_organisms": "; ".join(sorted(set(dna_orgs))),
        "families": ";".join(families),
        "priority_bucket": bucket,
        "priority_rank": PRIORITY_ORDER.get(bucket, PRIORITY_ORDER["other"]),
        "protein_descriptions": " | ".join(descriptions)[:600],
    }


def download_one(pdb_id: str, out_dir: Path, retries: int = 3,
                 timeout: int = 90) -> dict[str, Any]:
    target = out_dir / f"{pdb_id}.pdb"
    if target.exists() and target.stat().st_size > 0:
        stat = target.stat()
        return {"pdb_id": pdb_id, "status": "skipped_existing", "bytes": stat.st_size,
                "downloaded_at": datetime.fromtimestamp(stat.st_mtime, timezone.utc)
                .replace(microsecond=0).isoformat()}
    url = DOWNLOAD_URL.format(pdb_id=pdb_id)
    last_error = ""
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            # Los PDB grandes pueden tener cientos de KB de REMARK antes del
            # primer ATOM: se valida el registro inicial y la presencia de
            # ATOM/HETATM en todo el archivo, no solo en los primeros 200 KB.
            record = data[:6]
            looks_pdb = record.startswith((b"HEADER", b"TITLE", b"COMPND", b"REMARK",
                                           b"CRYST1", b"ATOM  ", b"HETATM", b"MODEL ",
                                           b"EXPDTA", b"SEQRES", b"DBREF", b"AUTHOR",
                                           b"JRNL", b"CAVEAT"))
            has_atoms = b"\nATOM  " in data or data.startswith(b"ATOM  ") \
                or b"\nHETATM" in data or data.startswith(b"HETATM")
            if len(data) < 500 or not (looks_pdb and has_atoms):
                last_error = f"contenido no PDB ({len(data)} bytes)"
                break
            tmp = target.with_suffix(".pdb.part")
            tmp.write_bytes(data)
            os.replace(tmp, target)
            return {"pdb_id": pdb_id, "status": "downloaded", "bytes": len(data),
                    "downloaded_at": _utc_now()}
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return {"pdb_id": pdb_id, "status": "unavailable",
                        "bytes": 0, "error": "HTTP 404 (sin formato PDB)"}
            last_error = f"HTTP {exc.code}"
            if exc.code in (429, 500, 502, 503, 504) and attempt + 1 < retries:
                time.sleep(2 ** attempt)
                continue
            break
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_error = f"{type(exc).__name__}: {exc}"
            if attempt + 1 < retries:
                time.sleep(2 ** attempt)
                continue
            break
    return {"pdb_id": pdb_id, "status": "failed", "bytes": 0, "error": last_error}


def run_fetch(args: argparse.Namespace) -> int:
    data_root = Path(args.data_root)
    out_dir = Path(args.out_dir)
    meta_dir = Path(args.meta_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    meta_dir.mkdir(parents=True, exist_ok=True)

    print("[fetch] consultando RCSB Search API...")
    try:
        search = search_bacteria_protein_dna()
    except Exception as exc:  # noqa: BLE001
        print(f"[fetch] sin red o API no disponible: {type(exc).__name__}: {exc}",
              file=sys.stderr)
        provenance = {
            "generated_at": _utc_now(),
            "status": "network_unavailable",
            "source": "RCSB PDB",
            "search_url": SEARCH_URL,
            "download_url": DOWNLOAD_URL,
            "license": {"name": "CC0 1.0 Universal", "url": CC0_URL,
                        "policy_url": RCSB_LICENSE_URL},
            "error": f"{type(exc).__name__}: {exc}",
        }
        (meta_dir / "rcsb_fetch_provenance.json").write_text(
            json.dumps(provenance, ensure_ascii=False, indent=2, sort_keys=True),
            encoding="utf-8")
        return 3

    ids = search["ids"]
    print(f"[fetch] RCSB reporta {search['total_count']} entradas; "
          f"recibidas {len(ids)}")
    if args.max_structures and args.max_structures > 0:
        ids = ids[:args.max_structures]

    print("[fetch] metadatos GraphQL...")
    metadata, meta_errors = fetch_metadata(ids, batch_size=args.metadata_batch,
                                           workers=args.metadata_workers)
    print(f"[fetch] metadatos para {len(metadata)}/{len(ids)} IDs")

    print("[fetch] deduplicando contra PDB ID locales...")
    local_ids, local_files = collect_local_pdb_ids(data_root, workers=args.workers,
                                                   exclude_dirs=(out_dir,))
    excluded = [pid for pid in ids if pid.upper() in local_ids]
    candidates = [pid for pid in ids if pid.upper() not in local_ids]

    rows = [metadata_row(metadata.get(pid.upper()), pid.upper()) for pid in candidates]
    rows.sort(key=lambda row: (int(row.get("priority_rank", 99)), row["pdb_id"]))
    ordered_ids = [row["pdb_id"] for row in rows]

    _write_tsv(meta_dir / "rcsb_protein_dna_bacteria_metadata.tsv",
               METADATA_FIELDS, rows)

    print(f"[fetch] {len(excluded)} IDs ya presentes en {local_files} archivos locales; "
          f"{len(ordered_ids)} a descargar")
    if args.dry_run:
        _write_tsv(meta_dir / "rcsb_protein_dna_bacteria_manifest.tsv",
                   MANIFEST_FIELDS,
                   [{"pdb_id": pid, "status": "dry_run"} for pid in ordered_ids])
        print("[fetch] --dry-run: no se descargó nada")
        return 0

    results: list[dict[str, Any]] = []
    started = _utc_now()
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futures = {pool.submit(download_one, pid, out_dir): pid for pid in ordered_ids}
        for done, future in enumerate(concurrent.futures.as_completed(futures), 1):
            pid = futures[future]
            try:
                result = future.result()
            except Exception as exc:  # noqa: BLE001
                result = {"pdb_id": pid, "status": "failed", "bytes": 0,
                          "error": f"{type(exc).__name__}: {exc}"}
            results.append(result)
            if done % 250 == 0:
                print(f"[fetch] {done}/{len(ordered_ids)}")

    by_id = {r["pdb_id"]: r for r in results}
    manifest_rows: list[dict[str, Any]] = []
    for row in rows:
        pid = row["pdb_id"]
        result = by_id.get(pid, {"status": "not_attempted"})
        manifest_rows.append({
            **row,
            "status": result.get("status", ""),
            "bytes": result.get("bytes", 0),
            "downloaded_at": result.get("downloaded_at", ""),
            "url": DOWNLOAD_URL.format(pdb_id=pid),
            "license": "CC0 1.0 Universal",
            "error": result.get("error", ""),
        })
    manifest_path = meta_dir / "rcsb_protein_dna_bacteria_manifest.tsv"
    _write_tsv(manifest_path, MANIFEST_FIELDS, manifest_rows)

    counts: dict[str, int] = {}
    for row in manifest_rows:
        counts[row["status"]] = counts.get(row["status"], 0) + 1
    downloaded = [r for r in manifest_rows if r["status"] == "downloaded"]
    present = [r for r in manifest_rows
               if r["status"] in ("downloaded", "skipped_existing")]
    organism_counts: dict[str, int] = {}
    family_counts: dict[str, int] = {}
    for row in present:
        for org in str(row.get("protein_organisms") or "").split(";"):
            org = org.strip()
            if org:
                organism_counts[org] = organism_counts.get(org, 0) + 1
        for fam in str(row.get("families") or "").split(";"):
            fam = fam.strip()
            if fam:
                family_counts[fam] = family_counts.get(fam, 0) + 1

    provenance = {
        "generated_at": _utc_now(),
        "run_started_at": started,
        "status": "ok",
        "source": "RCSB PDB",
        "source_url": "https://www.rcsb.org/",
        "search_url": SEARCH_URL,
        "metadata_url": GRAPHQL_URL,
        "download_url_template": DOWNLOAD_URL,
        "license": {
            "name": "CC0 1.0 Universal (Public Domain Dedication)",
            "url": CC0_URL,
            "policy_url": RCSB_LICENSE_URL,
            "note": "Datos estructurales de PDB distribuidos por RCSB PDB.",
        },
        "query": search["query"],
        "filters": {
            "polymer_composition": "protein/na",
            "entity_polymer_type": "DNA",
            "taxonomy_lineage": "Bacteria",
        },
        "rcsb_total_count": search["total_count"],
        "ids_requested": len(ids),
        "local_pdb_id_count": len(local_ids),
        "local_structure_files_scanned": local_files,
        "excluded_already_local": len(excluded),
        "excluded_ids_sample": excluded[:50],
        "candidates": len(ordered_ids),
        "download_counts": dict(sorted(counts.items())),
        "downloaded_ids": sorted(r["pdb_id"] for r in downloaded),
        "present_ids": sorted(r["pdb_id"] for r in present),
        "present_count": len(present),
        "unavailable_ids": sorted(r["pdb_id"] for r in manifest_rows
                                  if r["status"] == "unavailable"),
        "failed_ids": sorted(r["pdb_id"] for r in manifest_rows
                             if r["status"] == "failed"),
        "protein_organism_counts": dict(sorted(organism_counts.items(),
                                               key=lambda kv: (-kv[1], kv[0]))[:60]),
        "family_counts": dict(sorted(family_counts.items(),
                                     key=lambda kv: (-kv[1], kv[0]))),
        "metadata_errors": meta_errors[:10],
        "metadata_error_count": len(meta_errors),
        "out_dir": str(out_dir),
        "outputs": {
            "structures": str(out_dir),
            "manifest_tsv": str(manifest_path),
            "metadata_tsv": str(meta_dir / "rcsb_protein_dna_bacteria_metadata.tsv"),
        },
        "limits": [
            "La familia es una etiqueta textual derivada del título/descripción de RCSB; no es Pfam/CATH ni una curaduría.",
            "Solo se descarga formato .pdb; entradas sin .pdb (macromoléculas grandes) quedan unavailable.",
            "La ausencia de un PDB ID local se decide por nombre de archivo/cabecera; no se comparan contenidos.",
            "La fuente taxonómica Bacteria proviene de rcsb_entity_source_organism.taxonomy_lineage; puede incluir proteína sintética con ADN bacteriano o viceversa.",
        ],
    }
    provenance_path = meta_dir / "rcsb_fetch_provenance.json"
    provenance_path.write_text(json.dumps(provenance, ensure_ascii=False, indent=2,
                                          sort_keys=True), encoding="utf-8")
    print(f"[fetch] descargas: {counts}")
    print(f"[fetch] escrito {manifest_path}")
    print(f"[fetch] escrito {provenance_path}")
    if counts.get("downloaded", 0) == 0 and counts.get("skipped_existing", 0) == 0:
        return 4
    return 0


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    inv = sub.add_parser("inventory", help="inventario local PDB/mmCIF/AlphaFold")
    inv.add_argument("--data-root", default="data")
    inv.add_argument("--out-dir", default="out/dna_interface_data_recovery")
    inv.add_argument("--workers", type=int, default=16)
    inv.set_defaults(func=run_inventory)

    fet = sub.add_parser("fetch", help="descarga complejos proteína-ADN bacterianos")
    fet.add_argument("--data-root", default="data")
    fet.add_argument("--out-dir", default="data/structures/pdb_contacts_expanded")
    fet.add_argument("--meta-dir", default="out/dna_interface_data_recovery")
    fet.add_argument("--max-structures", type=int, default=0,
                     help="0 = todos los candidatos")
    fet.add_argument("--workers", type=int, default=12)
    fet.add_argument("--metadata-workers", type=int, default=4)
    fet.add_argument("--metadata-batch", type=int, default=50)
    fet.add_argument("--dry-run", action="store_true")
    fet.set_defaults(func=run_fetch)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
