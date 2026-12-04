"""Function analysis with catalog-first reuse.

The module answers one question: *what is already known about this protein
sequence/structure?* and only then, if nothing is known, it runs new analyses.

Evidence order (cheapest and strongest first)
---------------------------------------------
1. Exact sequence hash in our annotated proteomes (``annotations_ab_initio`` /
   ``regulation`` FASTA files).
2. Precomputed structural evidence: AFDB/ESMFold(Kaggle) structures, P2Rank
   pockets, curated metals (MetalPDB/BioLiP/UniProt), LMetalSite predictions.
3. Swiss-Prot homology (DIAMOND) only on demand.
4. New structure analysis (P2Rank + LMetalSite) only on demand.

Nothing is presented as experimentally confirmed: every block carries a
``source`` and an ``evidence_level``. The module reads files; it does not modify
them. It is deliberately independent from Streamlit so it can be tested and
used by the CLI.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import tempfile
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

PROJECT_ROOT = Path(__file__).resolve().parents[1]
INDEX_REL = "function_catalog/sequence_index.tsv"
INDEX_META_REL = "function_catalog/sequence_index.meta.json"
ANALYSIS_REGISTRY_REL = "function_catalog/analysis_registry.json"

STRUCTURE_CATALOG = "metabolism/targets/structure_catalog.tsv"
KAGGLER_CATALOG = "sigma/structures/kaggler_catalog.tsv"
UNCHAR_FILTERS = "metabolism/targets/UNCHAR_AFDB_PRESENT_filters.tsv"
P2RANK_TABLE = "sigma/structures/pocket_candidates_enriched.tsv"
METAL_CURATED = "sigma/structures/pocket_metal_curated.tsv"
LMETALSITE_TABLE = "sigma/structures/pocket_lmetalsite.tsv"
MULTIEVIDENCE = "sigma/structures/pocket_multievidence_v3.tsv"

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}

SEQUENCE_GLOBS = (
    "annotations_ab_initio/*/proteins.faa",
    "regulation/*/proteins.faa",
)
LMETALSITE_PY = PROJECT_ROOT / ".scratch" / "venvs" / "lmetalsite" / "bin" / "python"
LMETALSITE_WRAPPER = PROJECT_ROOT / "scripts" / "structure" / "29_lmetalsite_predict.py"
LMETALSITE_MODEL = PROJECT_ROOT / ".scratch" / "models" / "Prot-T5-XL-U50"
METAL_IONS = ("ZN", "CA", "MG", "MN")


def _tsv(path: str | Path) -> list[dict[str, str]]:
    p = Path(path)
    if not p.is_file():
        return []
    try:
        with p.open(encoding="utf-8", errors="replace", newline="") as fh:
            return [dict(row) for row in csv.DictReader(fh, delimiter="\t")]
    except OSError:
        return []


def _num(value: Any, default: float | None = None) -> float | None:
    try:
        number = float(str(value).replace(",", "."))
    except (TypeError, ValueError):
        return default
    return number if math.isfinite(number) else default


def _seq_hash(sequence: str) -> str:
    return hashlib.sha256(str(sequence).upper().encode("ascii", "ignore")).hexdigest()


def sequence_hash(sequence: str) -> str:
    """Hash público y estable de una secuencia (misma normalización interna)."""
    return _seq_hash(_clean(sequence))


def _clean(sequence: str) -> str:
    return "".join(ch for ch in str(sequence or "").upper()
                   if ch.isalpha() and ch.isascii())


def _root(data_root: str | Path) -> Path:
    return Path(data_root)


def sequence_index_path(out_root: str | Path) -> Path:
    return Path(out_root) / INDEX_REL


def _source_files(data_root: Path) -> list[Path]:
    files: list[Path] = []
    for pattern in SEQUENCE_GLOBS:
        files.extend(sorted(_root(data_root).glob(pattern)))
    return files


def build_sequence_index(
        data_root: str | Path, out_root: str | Path,
        *, sources: Iterable[Path] | None = None,
        force: bool = False) -> Path:
    """Build/cache ``sha256 -> genome/protein`` for the annotated proteomes.

    Reuses the index when the source paths, mtimes and sizes did not change.
    The index is metadata only; sequences themselves are not copied.
    """
    data_root = _root(data_root)
    destination = sequence_index_path(out_root)
    meta_path = Path(out_root) / INDEX_META_REL
    files = list(sources) if sources is not None else _source_files(data_root)
    signature = [(str(p), p.stat().st_mtime_ns, p.stat().st_size)
                 for p in files if p.is_file()]
    if not force and destination.is_file() and meta_path.is_file():
        try:
            old = json.loads(meta_path.read_text(encoding="utf-8"))
            if old.get("signature") == signature:
                return destination
        except (OSError, ValueError):
            pass
    destination.parent.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, str]] = []
    seen: set[str] = set()
    for fasta in files:
        if not fasta.is_file():
            continue
        genome = fasta.parent.name
        name = ""
        chunks: list[str] = []
        for line in fasta.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith(">"):
                if name and chunks:
                    seq = _clean("".join(chunks))
                    digest = _seq_hash(seq)
                    if digest not in seen:
                        seen.add(digest)
                        rows.append({
                            "sha256": digest, "length": str(len(seq)),
                            "genome": genome,
                            "protein_id": name.split()[0],
                            "source": str(fasta),
                        })
                name = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.strip())
        if name and chunks:
            seq = _clean("".join(chunks))
            digest = _seq_hash(seq)
            if digest not in seen:
                seen.add(digest)
                rows.append({
                    "sha256": digest, "length": str(len(seq)),
                    "genome": genome, "protein_id": name.split()[0],
                    "source": str(fasta),
                })
    tmp = destination.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t",
                                fieldnames=["sha256", "length", "genome",
                                            "protein_id", "source"])
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(destination)
    meta_path.write_text(json.dumps({"signature": signature,
                                     "n": len(rows)}, ensure_ascii=False,
                                    indent=2), encoding="utf-8")
    return destination


def _pdb_sequence(path: str | Path) -> str:
    """Sequence from CA atoms of the first PDB model (three-letter -> one)."""
    residues: list[str] = []
    seen: set[tuple[str, str]] = set()
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""
    for line in text.splitlines():
        if not line.startswith("ATOM"):
            continue
        if line[12:16].strip() != "CA":
            continue
        key = (line[21].strip(), line[22:26].strip())
        if key in seen:
            continue
        seen.add(key)
        residues.append(AA3.get(line[17:20].strip(), "X"))
    return "".join(residues).replace("X", "")


def build_structure_index(
        data_root: str | Path, out_root: str | Path,
        *, force: bool = False) -> Path:
    """Fast index of sequences for which we already have structures.

    Sources: ``structure_catalog.tsv`` (AFDB + ESMFold/Kaggle) and the
    accession -> genome/protein map from ``kaggler_catalog.tsv``. This is the
    catalog that matters for reuse and is ~2.000 PDBs, not the 1.35 M proteins
    of all proteomes.
    """
    data_root = _root(data_root)
    destination = sequence_index_path(out_root)
    meta_path = Path(out_root) / INDEX_META_REL
    catalog_path = data_root / STRUCTURE_CATALOG
    kaggle_path = data_root / KAGGLER_CATALOG
    signature = []
    for path in (catalog_path, kaggle_path):
        try:
            signature.append([str(path), path.stat().st_mtime_ns,
                              path.stat().st_size])
        except OSError:
            signature.append([str(path), 0, 0])
    if not force and destination.is_file() and meta_path.is_file():
        try:
            old = json.loads(meta_path.read_text(encoding="utf-8"))
            if (old.get("kind") == "structures"
                    and old.get("signature") == signature):
                return destination
        except (OSError, ValueError):
            pass
    structures = load_structures(data_root)
    kaggle = {}
    for row in _tsv(kaggle_path):
        acc = row.get("accession", "")
        if acc and acc not in kaggle:
            kaggle[acc] = row
    rows: dict[str, dict[str, str]] = {}
    for acc, struct in structures.items():
        seq = _pdb_sequence(struct.get("abs_path", ""))
        if not seq:
            continue
        info = kaggle.get(acc, {})
        digest = _seq_hash(seq)
        if digest in rows:
            continue
        rows[digest] = {
            "sha256": digest, "length": str(len(seq)),
            "genome": info.get("genome", ""),
            "protein_id": info.get("protein_id", ""),
            "accession": acc, "source": struct.get("abs_path", ""),
        }
    destination.parent.mkdir(parents=True, exist_ok=True)
    tmp = destination.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, delimiter="\t",
            fieldnames=["sha256", "length", "genome", "protein_id",
                        "accession", "source"])
        writer.writeheader()
        writer.writerows(rows.values())
    tmp.replace(destination)
    meta_path.write_text(json.dumps(
        {"kind": "structures", "signature": signature, "n": len(rows)},
        ensure_ascii=False, indent=2), encoding="utf-8")
    return destination


def _ensure_structure_index(data_root: Path, out_root: Path) -> Path:
    destination = sequence_index_path(out_root)
    meta_path = Path(out_root) / INDEX_META_REL
    if destination.is_file() and meta_path.is_file():
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            if meta.get("kind") == "structures":
                return destination
        except (OSError, ValueError):
            pass
    return build_structure_index(data_root, out_root)


def analysis_registry_path(out_root: str | Path) -> Path:
    return Path(out_root) / ANALYSIS_REGISTRY_REL


def load_analysis_registry(out_root: str | Path) -> dict[str, dict[str, Any]]:
    """Registro persistente ``sha256(secuencia) -> último análisis``."""
    try:
        data = json.loads(analysis_registry_path(out_root).read_text(
            encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def last_analysis(out_root: str | Path,
                  sequence: str) -> dict[str, Any] | None:
    return load_analysis_registry(out_root).get(_seq_hash(_clean(sequence)))


def record_analysis(out_root: str | Path, sequence: str, *,
                    genome: str = "", protein_id: str = "",
                    match: str = "", found: bool = False,
                    product: str = "", accession: str = "",
                    forced: bool = False, source: str = "") -> dict[str, Any]:
    """Guarda fecha/hora y resultado del análisis de una secuencia."""
    path = analysis_registry_path(out_root)
    rows = load_analysis_registry(out_root)
    digest = _seq_hash(_clean(sequence))
    record = {
        "sequence_sha256": digest,
        "genome": str(genome or ""),
        "protein_id": str(protein_id or ""),
        "match": str(match or ""),
        "found": bool(found),
        "product": str(product or ""),
        "accession": str(accession or ""),
        "source": str(source or ""),
        "analyzed_at": datetime.now(timezone.utc).isoformat(),
        "forced": bool(forced),
    }
    rows[digest] = record
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(rows, ensure_ascii=False, indent=2),
                   encoding="utf-8")
    tmp.replace(path)
    return record


def load_sequence_index(out_root: str | Path) -> dict[str, dict[str, str]]:
    rows = _tsv(sequence_index_path(out_root))
    return {row["sha256"]: row for row in rows if row.get("sha256")}


def load_accession_map(data_root: str | Path) -> dict[tuple[str, str], str]:
    """``(genome, protein_id) -> UniProt accession`` from the Kaggle catalog."""
    rows = _tsv(_root(data_root) / KAGGLER_CATALOG)
    out: dict[tuple[str, str], str] = {}
    for row in rows:
        key = (row.get("genome", ""), row.get("protein_id", ""))
        acc = row.get("accession", "")
        if key != ("", "") and acc and key not in out:
            out[key] = acc
    return out


def load_structures(data_root: str | Path) -> dict[str, dict[str, Any]]:
    """Accession -> unified AFDB/ESMFold structure row with absolute path."""
    root = _root(data_root)
    out: dict[str, dict[str, Any]] = {}
    for row in _tsv(root / STRUCTURE_CATALOG):
        acc = row.get("accession", "")
        if not acc or row.get("status") != "ok":
            continue
        path = Path(row.get("path", ""))
        if not path.is_absolute():
            path = root.parent / path
        item = dict(row)
        item["abs_path"] = str(path)
        item["plddt_num"] = _num(row.get("plddt"))
        item["ptm_num"] = _num(row.get("ptm"))
        out[acc] = item
    return out


def _by_accession(data_root: str | Path, rel: str,
                  key: str = "accession") -> dict[str, list[dict[str, str]]]:
    grouped: dict[str, list[dict[str, str]]] = {}
    for row in _tsv(_root(data_root) / rel):
        acc = row.get(key, "")
        if acc:
            grouped.setdefault(acc, []).append(row)
    return grouped


def load_evidence(data_root: str | Path) -> dict[str, dict[str, Any]]:
    """Precomputed function/pocket/metal evidence grouped by accession."""
    root = _root(data_root)
    function = {row.get("uniprot", ""): row
                for row in _tsv(root / UNCHAR_FILTERS)
                if row.get("uniprot")}
    return {
        "function": function,
        "pockets": _by_accession(data_root, P2RANK_TABLE),
        "metals_curated": _by_accession(data_root, METAL_CURATED),
        "metals_lmetalsite": _by_accession(data_root, LMETALSITE_TABLE),
        "multievidence": _by_accession(data_root, MULTIEVIDENCE),
    }


def _pocket_rows(rows: Iterable[dict[str, str]]) -> list[dict[str, Any]]:
    out = []
    for row in rows:
        out.append({
            "rank": row.get("pocket_rank", ""),
            "score": _num(row.get("score")),
            "probability": _num(row.get("probability")),
            "residues": row.get("residues", ""),
            "local_plddt": _num(row.get("local_plddt_mean")),
            "status": row.get("status", ""),
            "source": row.get("evidence", "p2rank"),
        })
    return sorted(out, key=lambda item: (-(item["score"] or 0.0),
                                         str(item["rank"])))


def _metal_rows(curated: Iterable[dict[str, str]],
                predicted: Iterable[dict[str, str]]) -> dict[str, Any]:
    curated_rows = []
    for row in curated:
        if (row.get("ions") or "").strip():
            curated_rows.append({
                "ions": row.get("ions", ""),
                "residues": row.get("metal_residues", ""),
                "sources": row.get("sources", ""),
                "confidence": row.get("max_confidence", ""),
                "overlap": row.get("n_metal_overlap", ""),
                "source": "curado (MetalPDB/BioLiP/UniProt)",
            })
    predicted_rows = []
    for row in predicted:
        if str(row.get("has_lmetalsite_site", "")).lower() not in (
                "true", "1", "yes", "si", "sí"):
            continue
        predicted_rows.append({
            "ions": row.get("lmetalsite_metals", ""),
            "residues": row.get("lmetalsite_residues", ""),
            "probability": _num(row.get("lmetalsite_max_prob")),
            "source": "predicción LMetalSite",
        })
    level = ("curado" if curated_rows else
             "predicho" if predicted_rows else "no_data")
    return {"curated": curated_rows, "predicted": predicted_rows,
            "evidence_level": level}


def _structure_evidence(accession: str, structures: dict[str, Any],
                        evidence: dict[str, Any]) -> dict[str, Any]:
    structure = structures.get(accession, {})
    function = evidence["function"].get(accession, {})
    metals = _metal_rows(evidence["metals_curated"].get(accession, []),
                         evidence["metals_lmetalsite"].get(accession, []))
    pockets = _pocket_rows(evidence["pockets"].get(accession, []))
    return {
        "accession": accession,
        "structure": structure,
        "function": function,
        "pockets": pockets,
        "metals": metals,
        "found": bool(structure or function or pockets or metals["curated"]
                      or metals["predicted"]),
    }


def protein_fasta(data_root: str | Path, genome: str) -> Path | None:
    """FASTA de proteínas de una especie del catálogo, si existe."""
    root = _root(data_root)
    for base in (root / "annotations_ab_initio", root / "regulation"):
        candidate = base / str(genome) / "proteins.faa"
        if candidate.is_file() and candidate.stat().st_size > 0:
            return candidate
    return None


def _protein_annotation(data_root: Path, genome: str) -> dict[str, dict[str, str]]:
    """``protein_id -> fila de protein_paths.tsv`` (si existe)."""
    path = (_root(data_root) / "annotations_ab_initio" / str(genome) /
            "protein_paths.tsv")
    rows = _tsv(path)
    return {row.get("protein_id", ""): row for row in rows
            if row.get("protein_id")}


def species_proteins(data_root: str | Path, genome: str,
                     out_root: str | Path | None = None) -> list[dict[str, Any]]:
    """Proteínas de una especie con longitud, función y estado de plegado.

    ``folded`` significa que su secuencia exacta ya está en el índice de
    estructuras AFDB/ESMFold-Kaggle; no implica que la función esté resuelta.
    ``identified`` significa que tiene una función nombrada (camino A) o un
    producto no genérico; B/C se marcan como no identificadas.
    """
    genome = str(genome or "").strip()
    if not genome:
        return []
    fasta = protein_fasta(data_root, genome)
    if fasta is None:
        return []
    out = Path(out_root) if out_root is not None else PROJECT_ROOT / "out_fl"
    _ensure_structure_index(_root(data_root), out)
    index = load_sequence_index(out)
    annotations = _protein_annotation(_root(data_root), genome)
    names: list[tuple[str, list[str]]] = []
    name = ""
    chunks: list[str] = []
    for line in fasta.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(">"):
            if name and chunks:
                names.append((name.split()[0], chunks))
            name = line[1:].strip()
            chunks = []
        else:
            chunks.append(line.strip())
    if name and chunks:
        names.append((name.split()[0], chunks))
    rows: list[dict[str, Any]] = []
    for protein_id, parts in names:
        seq = _clean("".join(parts))
        if not seq:
            continue
        digest = _seq_hash(seq)
        hit = index.get(digest, {})
        meta = annotations.get(protein_id, {})
        product = meta.get("product", "")
        path = meta.get("path", "")
        text = f"{product} {meta.get('interpretation', '')}".lower()
        generic = bool(re.search(
            r"uncharacterized|unknown|putative|hypothetical|duf\d+|upf\d+|"
            r"sin hit|no hit", text))
        identified = path == "A" and bool(product) and not generic
        rows.append({
            "protein_id": protein_id,
            "length": len(seq),
            "sequence": seq,
            "product": product,
            "path": path,
            "identified": identified,
            "folded": bool(hit),
            "accession": hit.get("accession", ""),
            "structure_source": "catálogo" if hit else "",
            "genome": genome,
        })
    return rows


def lookup_sequence(
        sequence: str, data_root: str | Path, out_root: str | Path,
        *, allow_homolog: bool = False,
        accession: str = "") -> dict[str, Any]:
    """Catalog-first lookup: exact sequence -> precomputed evidence.

    ``allow_homolog`` optionally runs DIAMOND against Swiss-Prot when there is
    no exact match. It is off by default because it is the first non-trivial
    cost; the GUI calls it only when the user asks.
    """
    seq = _clean(sequence)
    if not seq:
        return {"status": "empty", "match": "none", "found": False}
    started = time.perf_counter()
    _ensure_structure_index(_root(data_root), Path(out_root))
    index = load_sequence_index(out_root)
    accessions = load_accession_map(data_root)
    structures = load_structures(data_root)
    evidence = load_evidence(data_root)
    row = index.get(_seq_hash(seq))
    if row is not None:
        acc = (row.get("accession")
               or accessions.get((row.get("genome", ""), row.get("protein_id", "")),
                                 ""))
        payload = _structure_evidence(acc, structures, evidence) if acc else {
            "accession": "", "structure": {}, "function": {},
            "pockets": [], "metals": {"curated": [], "predicted": [],
                                      "evidence_level": "no_data"},
            "found": True,
        }
        note = ("Coincidencia exacta en el catálogo; no hace falta plegar ni "
                "repetir el análisis.") if payload["found"] else (
                "Coincidencia exacta con una proteína del catálogo, pero sin "
                "estructura/función/bolsillos precalculados para ella.")
        return {
            "status": "ok", "match": "exact", "found": payload["found"],
            "identity": 100.0, "coverage": 1.0, "evalue": 0.0,
            "genome": row.get("genome", ""),
            "protein_id": row.get("protein_id", ""), "accession": acc,
            "catalog": payload, "elapsed": round(time.perf_counter() - started, 3),
            "note": note,
        }
    if accession and accession in structures:
        payload = _structure_evidence(accession, structures, evidence)
        return {
            "status": "ok", "match": "accession", "found": payload["found"],
            "identity": None, "coverage": None, "evalue": None,
            "genome": "", "protein_id": "", "accession": accession,
            "catalog": payload, "elapsed": round(time.perf_counter() - started, 3),
            "note": "Accesión encontrada en el catálogo de estructuras.",
        }
    result: dict[str, Any] = {
        "status": "ok", "match": "none", "found": False,
        "identity": None, "coverage": None, "evalue": None,
        "genome": "", "protein_id": "", "accession": "",
        "catalog": {}, "elapsed": round(time.perf_counter() - started, 3),
        "note": ("Sin coincidencia exacta en el catálogo. Puedes analizar la "
                 "secuencia/estructura bajo demanda."),
    }
    if allow_homolog:
        homolog = find_homolog(seq, data_root, out_root)
        if homolog:
            result.update(homolog)
            result["match"] = "homolog"
            result["found"] = bool(homolog.get("catalog", {}).get("found"))
    return result


def find_homolog(sequence: str, data_root: str | Path,
                 out_root: str | Path) -> dict[str, Any] | None:
    """Best Swiss-Prot DIAMOND hit, mapped to the structure catalog if possible."""
    try:
        import functional  # noqa: F401 - same package/app path
    except ImportError:  # pragma: no cover
        from . import functional  # type: ignore
    db = _root(data_root) / "db" / "swissprot.dmnd"
    if shutil.which("diamond") is None or not db.is_file():
        return None
    folder = Path(out_root) / "function_catalog" / "homolog"
    folder.mkdir(parents=True, exist_ok=True)
    faa = folder / "query.faa"
    faa.write_text(f">query\n{_clean(sequence)}\n", encoding="utf-8")
    raw = folder / "query.m8"
    try:
        functional.run_diamond(faa, db, raw, threads=2)
        hits = functional.parse_m8(raw)
    except Exception as exc:  # noqa: BLE001 - never break the GUI
        return {"error": f"{type(exc).__name__}: {exc}", "catalog": {}}
    hit = hits.get("query")
    if hit is None:
        return None
    structures = load_structures(data_root)
    evidence = load_evidence(data_root)
    acc = hit.uniprot
    payload = _structure_evidence(acc, structures, evidence)
    return {
        "accession": acc,
        "genome": "", "protein_id": hit.gene,
        "identity": round(float(hit.pident), 1),
        "coverage": round(min(1.0, hit.aln_len / max(1, len(sequence))), 3),
        "evalue": hit.evalue,
        "catalog": payload,
        "homolog": {
            "product": hit.product, "organism": hit.organism,
            "ec": hit.ec, "path": hit.path, "label": hit.label,
            "interpretation": hit.interpretation,
        },
        "note": ("Homólogo Swiss-Prot; la función se transfiere por homología, "
                 "no está confirmada experimentalmente."),
    }


def sequence_function(sequence: str, data_root: str | Path,
                      out_root: str | Path, *, threads: int = 2) -> dict[str, Any]:
    """Swiss-Prot function + Pfam domain on demand (no structure needed)."""
    seq = _clean(sequence)
    try:
        import functional
        import domain_layer
    except ImportError:  # pragma: no cover
        from . import functional, domain_layer  # type: ignore
    folder = Path(out_root) / "function_catalog" / "sequence" / _seq_hash(seq)[:16]
    folder.mkdir(parents=True, exist_ok=True)
    proteins = [{"id": "query", "aa": seq}]
    try:
        report = functional.annotate(proteins, _root(data_root), folder,
                                     "query", threads=threads)
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
    row = (report.get("rows") or [{}])[0]
    domain = {}
    try:
        # domain_layer only scans path C; force a copy for descriptive use.
        forced = [{**row, "path": "C"}]
        scanned = domain_layer.run(forced, proteins, folder, "query",
                                   _root(data_root), cpu=threads)
        if scanned.get("rows"):
            domain = scanned["rows"][0]
    except Exception as exc:  # noqa: BLE001
        domain = {"error": f"{type(exc).__name__}: {exc}"}
    return {
        "ok": bool(report.get("ok")),
        "row": row,
        "domain": domain,
        "match_rate": report.get("match_rate"),
        "n_hits": report.get("n_hits"),
        "status": report.get("status"),
        "warnings": report.get("warnings", []),
    }


def parse_p2rank(path: str | Path) -> list[dict[str, Any]]:
    """Parse a P2Rank ``*_predictions.csv`` into pocket rows."""
    rows: list[dict[str, Any]] = []
    try:
        with Path(path).open(encoding="utf-8", errors="replace", newline="") as fh:
            for row in csv.DictReader(fh):
                rows.append({
                    "rank": row.get("rank", ""),
                    "score": _num(row.get("score")),
                    "probability": _num(row.get("probability")),
                    "residues": row.get("residue_ids", ""),
                    "sas_points": row.get("sas_points", ""),
                })
    except OSError:
        return []
    return sorted(rows, key=lambda item: (item["rank"] or "999"))


def run_p2rank(pdb_path: str | Path, out_root: str | Path,
               timeout: int = 900) -> dict[str, Any]:
    exe = shutil.which("p2rank")
    pdb = Path(pdb_path)
    if exe is None:
        return {"ok": False, "error": "p2rank no está en PATH", "pockets": []}
    if not pdb.is_file():
        return {"ok": False, "error": "PDB no encontrado", "pockets": []}
    outdir = Path(out_root) / "function_catalog" / "p2rank" / pdb.stem
    outdir.mkdir(parents=True, exist_ok=True)
    pred = outdir / f"{pdb.name}_predictions.csv"
    if not pred.is_file():
        try:
            subprocess.run([exe, "predict", "-f", str(pdb.resolve()),
                            "-o", str(outdir.resolve())],
                           capture_output=True, text=True, timeout=timeout,
                           check=False)
        except (OSError, subprocess.TimeoutExpired) as exc:
            return {"ok": False, "error": f"{type(exc).__name__}: {exc}",
                    "pockets": []}
    ran = pred.is_file()
    pockets = parse_p2rank(pred)
    return {"ok": ran, "pockets": pockets, "path": str(pred),
            "error": "" if ran else "P2Rank no dejó predicciones"}


def _parse_lmetalsite_csv(path: Path, threshold: float = 0.5) -> dict[str, Any]:
    rows = _tsv(path) if path.suffix == ".tsv" else []
    if not rows:
        try:
            with path.open(encoding="utf-8", errors="replace", newline="") as fh:
                rows = [dict(row) for row in csv.DictReader(fh)]
        except OSError:
            rows = []
    if not rows:
        return {"ok": False, "error": "CSV LMetalSite vacío", "ions": {}}
    row = rows[0]
    ion_summary: dict[str, Any] = {}
    for ion in METAL_IONS:
        prob_key = f"{ion}_prob"
        pred_key = f"{ion}_pred"
        probs = [_num(value) for value in str(row.get(prob_key, "")).split(",")]
        preds = [str(value).strip() for value in str(row.get(pred_key, "")).split(",")]
        sites = [index + 1 for index, flag in enumerate(preds) if flag in ("1", "1.0")]
        max_prob = max((value for value in probs if value is not None), default=None)
        if sites or (max_prob is not None and max_prob >= threshold):
            ion_summary[ion] = {"max_probability": max_prob, "sites": sites}
    return {"ok": True, "ions": ion_summary,
            "residues": [site for item in ion_summary.values()
                         for site in item["sites"]]}


def run_prosite(sequence: str, timeout: int = 60) -> dict[str, Any]:
    """PROSITE local: patrones/motivos sobre la secuencia."""
    try:
        import prosite_adapter
    except ImportError:  # pragma: no cover
        from . import prosite_adapter  # type: ignore
    return prosite_adapter.scan(sequence, timeout=timeout)


def run_fpocket(pdb_path: str | Path, out_root: str | Path,
                timeout: int = 180) -> dict[str, Any]:
    """fpocket sobre un PDB: cavidades geométricas y descriptores."""
    pdb = Path(pdb_path)
    if not pdb.is_file():
        return {"ok": False, "error": "PDB no encontrado", "pockets": []}
    try:
        import fpocket_adapter
    except ImportError:  # pragma: no cover
        from . import fpocket_adapter  # type: ignore
    outdir = Path(out_root) / "function_catalog" / "fpocket" / pdb.stem
    result = fpocket_adapter.run_fpocket(pdb, outdir, timeout=timeout)
    return {
        "ok": not result.get("error"),
        "pockets": result.get("pockets") or [],
        "error": result.get("error", ""),
        "source": "fpocket",
        "limitation": "geometría de cavidades; no función ni ligando",
    }


def run_alphafill(accession: str) -> dict[str, Any]:
    """AlphaFill solo para accesiones UniProt/AFDB (datos precalculados)."""
    accession = str(accession or "").strip()
    if not accession:
        return {"ok": False, "hits": [],
                "error": "AlphaFill requiere una accesión UniProt/AFDB; "
                         "no se ejecuta sobre un PDB arbitrario."}
    try:
        import structure_evidence
    except ImportError:  # pragma: no cover
        from . import structure_evidence  # type: ignore
    result = structure_evidence.alphafill(accession)
    return {
        "ok": not result.get("error"),
        "hits": result.get("hits") or [],
        "error": result.get("error", ""),
        "source": "AlphaFill (precalculado sobre AFDB)",
        "limitation": ("transferencia precalculada para esa accesión; no es "
                       "un análisis de novo del modelo plegado"),
    }


def run_lmetalsite(sequence: str, out_root: str | Path,
                   timeout: int = 3600) -> dict[str, Any]:
    """Optional LMetalSite run for a *new* sequence; never on catalog hits."""
    if not LMETALSITE_PY.is_file() or not LMETALSITE_WRAPPER.is_file():
        return {"ok": False, "error": "LMetalSite local no está instalado",
                "ions": {}}
    started = time.perf_counter()
    folder = Path(out_root) / "function_catalog" / "lmetalsite" / _seq_hash(sequence)[:16]
    folder.mkdir(parents=True, exist_ok=True)
    fasta = folder / "query.fa"
    fasta.write_text(f">query\n{_clean(sequence)}\n", encoding="utf-8")
    try:
        proc = subprocess.run(
            [str(LMETALSITE_PY), str(LMETALSITE_WRAPPER),
             "--fasta", str(fasta), "--out", str(folder / "out"),
             "--prot-t5", str(LMETALSITE_MODEL), "--threads", "2"],
            capture_output=True, text=True, timeout=timeout, check=False,
            cwd=str(PROJECT_ROOT))
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}", "ions": {}}
    candidates = sorted((folder / "out").glob("*_predictions.csv"))
    if proc.returncode != 0 or not candidates:
        return {"ok": False,
                "error": (proc.stderr or proc.stdout or "LMetalSite falló")[-800:],
                "ions": {}}
    parsed = _parse_lmetalsite_csv(candidates[0])
    parsed["path"] = str(candidates[0])
    parsed["minutes"] = round((time.perf_counter() - started) / 60, 1)
    return parsed


def run_enzymm(pdb_path: str | Path, out_root: str | Path,
               timeout: int = 1800) -> dict[str, Any]:
    """Scan a PDB with EnzyMM/PyJess against M-CSA templates (on demand)."""
    pdb = Path(pdb_path)
    if not pdb.is_file():
        return {"ok": False, "error": "PDB no encontrado", "hits": []}
    try:
        import structural_annotation
    except ImportError:  # pragma: no cover
        from . import structural_annotation  # type: ignore
    outdir = Path(out_root) / "function_catalog" / "enzymm" / pdb.stem
    try:
        result = structural_annotation.scan_pdbs([pdb], outdir, jobs=2)
        hits = structural_annotation.summarize(result.get("hits") or [])
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}",
                "hits": []}
    return {
        "ok": not result.get("error"),
        "hits": hits,
        "no_template": result.get("no_template") or [],
        "tsv": result.get("tsv", ""),
        "error": result.get("error", ""),
        "source": "EnzyMM/PyJess · M-CSA",
        "limitation": ("Coincidencia geométrica de plantilla M-CSA; no "
                       "confirma reacción, sustrato ni mecanismo."),
    }


def analyze_new_structure(sequence: str, pdb_path: str | Path,
                          data_root: str | Path, out_root: str | Path,
                          *, run_pockets: bool = True,
                          run_metals: bool = False) -> dict[str, Any]:
    """On-demand analysis of a newly folded structure."""
    started = time.perf_counter()
    result: dict[str, Any] = {
        "status": "ok", "match": "new", "found": False,
        "pockets": [], "metals": {"curated": [], "predicted": [],
                                  "evidence_level": "no_data"},
        "warnings": [], "elapsed": 0.0,
    }
    if run_pockets:
        pockets = run_p2rank(pdb_path, out_root)
        result["pockets"] = pockets.get("pockets", [])
        result["pocket_source"] = "P2Rank (nuevo)"
        if not pockets.get("ok"):
            result["warnings"].append(pockets.get("error", "P2Rank sin bolsillos"))
    if run_metals:
        metals = run_lmetalsite(sequence, out_root)
        result["metals"]["predicted"] = [
            {"ions": ion, **payload} for ion, payload in
            (metals.get("ions") or {}).items()]
        result["metals"]["evidence_level"] = (
            "predicho" if result["metals"]["predicted"] else "no_data")
        result["metal_source"] = "LMetalSite (nuevo)"
        if not metals.get("ok"):
            result["warnings"].append(metals.get("error", "LMetalSite falló"))
    result["found"] = bool(result["pockets"] or result["metals"]["predicted"])
    result["elapsed"] = round(time.perf_counter() - started, 1)
    return result


__all__ = [
    "INDEX_REL", "KAGGLER_CATALOG", "LMETALSITE_TABLE", "METAL_CURATED",
    "MULTIEVIDENCE", "P2RANK_TABLE", "STRUCTURE_CATALOG", "UNCHAR_FILTERS",
    "analyze_new_structure", "build_sequence_index",
    "build_structure_index", "find_homolog",
    "load_accession_map", "load_evidence", "load_sequence_index",
    "load_structures", "lookup_sequence", "parse_p2rank", "run_lmetalsite",
    "run_alphafill", "run_enzymm", "run_fpocket", "run_prosite",
    "run_p2rank",
    "sequence_function", "sequence_index_path",
    "species_proteins", "protein_fasta", "main",
    "analysis_registry_path", "load_analysis_registry", "last_analysis",
    "record_analysis", "sequence_hash",
]


def main(argv: list[str] | None = None) -> int:
    """CLI mínima para construir el índice y verificar el catálogo reutilizable."""
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", default=str(PROJECT_ROOT / "data"))
    parser.add_argument("--out-root", default=str(PROJECT_ROOT / "out_fl"))
    parser.add_argument("--build-index", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)
    if args.build_index:
        path = build_structure_index(args.data_root, args.out_root,
                                     force=args.force)
        rows = load_sequence_index(args.out_root)
        print(f"índice: {path} ({len(rows)} secuencias con estructura)")
        return 0
    index = load_sequence_index(args.out_root)
    print(f"índice: {len(index)} secuencias con estructura "
          f"({sequence_index_path(args.out_root)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
