"""GO transferido por ortología desde genomas curados.

Este módulo es un **productor de DAG**: toma un proteoma nuevo y transfiere
anotaciones GO desde un panel de referencia (GOA) usando la accesión propia o,
si no la hay, un *reciprocal best hit* (RBH) de DIAMOND contra Swiss-Prot.

No es una anotación curada local. Cada fila transferida declara
``assigned_by=go_orthology``, el código de evidencia ``ISS`` (o ``IEA``),
la referencia (``with_from``), la identidad, la cobertura y el taxón de origen.
Los genes sin datos se publican como ``not_checked`` o ``no_data``; nunca se
rellenan con un GO inventado.
"""
from __future__ import annotations

import csv
import json
import re
import shutil
import sqlite3
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

#: Ruta del panel GOA dentro de ``data_root``.
GOA_DB = Path("labels/go_mf_cc/goa.sqlite")
#: Base DIAMOND de Swiss-Prot dentro de ``data_root``.
SWISSPROT_DB = Path("db/swissprot.dmnd")
#: Nombre que se escribe en ``source_genome`` para Swiss-Prot.
SWISSPROT_NAME = "swissprot"

#: Columnas de la salida canónica, en orden.
CANONICAL_COLUMNS = (
    "genome", "gene_id", "gene_name", "protein_id", "go_id", "go_name",
    "aspect", "namespace", "evidence", "evidence_class", "source",
    "source_taxon", "source_genome", "identity", "coverage", "with_from",
    "assignment", "assigned_by",
)
COLUMNS = CANONICAL_COLUMNS

#: Artefactos lógicos. ``proteins`` y el índice GOA son entradas; el artefacto
#: ``go_orthology`` todavía no está registrado en ``modules/artifacts.py``
#: (fuera del alcance de este cambio). El DAG lo muestra como deuda de contrato.
INPUTS = ("proteins", "genes", "go_mf_cc_index", "swissprot_db")
OUTPUTS = ("go_orthology",)

_DEFAULTS = {
    "min_identity": 40.0,
    "min_coverage": 0.70,
    "allow_iea": True,
    "max_targets": 5,
    "threads": 4,
}

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_ACC_RE = re.compile(r"^[A-Z0-9]{6,10}$")


class GoaError(RuntimeError):
    """El panel GOA falta o no tiene el esquema esperado."""


class DiamondError(RuntimeError):
    """DIAMOND no está disponible o falló."""


def _safe_genome(genome: str) -> str:
    value = str(genome or "").strip()
    if not value or not _GENOME_RE.match(value) or ".." in value:
        raise ValueError(f"genoma inválido: {genome!r}")
    return value


def _looks_like_accession(value: str) -> bool:
    return bool(_ACC_RE.match(value)) and any(ch.isdigit() for ch in value)


def normalize_accession(raw: Any) -> str:
    """Devuelve una accesión UniProt limpia (sin ``sp|`` ni versión).

    Acepta ``sp|P00561|AK1H_ECOLI``, ``tr|...``, ``UniProtKB:P00561``,
    ``sp:P00561``, ``P00561.2`` o una accesión desnuda. Si el valor no parece
    una accesión, devuelve el texto recortado para no perder trazabilidad.
    """
    value = str(raw or "").strip()
    if not value:
        return ""
    if "|" in value:
        parts = [p.strip() for p in value.split("|") if p.strip()]
        if parts and parts[0].lower() in {"sp", "tr", "uniprot", "uniprotkb"}:
            if len(parts) > 1:
                value = parts[1]
        elif len(parts) >= 2 and _looks_like_accession(parts[0]):
            value = parts[0]
        else:
            value = parts[0]
    if ":" in value:
        prefix, rest = value.split(":", 1)
        if prefix.lower() in {"sp", "tr", "uniprot", "uniprotkb"}:
            value = rest
    value = value.split()[0].strip().strip(";,[]()")
    value = re.sub(r"\.\d+$", "", value)
    return value


def _parse_header(header: str) -> tuple[str, str, str]:
    """Devuelve ``(protein_id, accession, gene_name)`` de un encabezado FASTA."""
    text = str(header or "").strip().lstrip(">")
    protein_id = text.split()[0] if text else ""
    acc = ""
    match = re.search(r"\b(?:sp|tr)\|([^|]+)\|", text)
    if match:
        acc = normalize_accession(match.group(1))
    else:
        candidate = normalize_accession(protein_id)
        if _looks_like_accession(candidate):
            acc = candidate
    gene_match = re.search(r"\bGN=([^\s;]+)", text)
    gene_name = gene_match.group(1) if gene_match else ""
    return protein_id, acc, gene_name


@dataclass(frozen=True)
class GoAnnotation:
    """Una fila del panel GOA (una evidencia para una accesión)."""

    acc: str
    go_id: str
    go_name: str
    aspect: str
    namespace: str
    evidence: str
    evidence_class: str
    source: str
    taxon: str
    assigned_by: str


@dataclass(frozen=True)
class Target:
    """Un gen/proteína del proteoma nuevo."""

    gene_id: str
    gene_name: str
    protein_id: str
    accession: str = ""
    sequence: str = ""

    @property
    def query_id(self) -> str:
        return self.protein_id or self.gene_id


@dataclass(frozen=True)
class DiamondHit:
    """Un hit de DIAMOND ya normalizado.

    ``identity`` es porcentaje (0–100) y ``coverage`` es fracción (0–1), igual
    que las columnas ``pident`` y ``qcov`` del proyecto.
    """

    query_id: str
    subject_id: str
    identity: float
    coverage: float = 0.0
    evalue: float = 0.0
    bitscore: float = 0.0
    taxon: str = ""
    subject_name: str = ""
    source_genome: str = SWISSPROT_NAME


def load_go_index(db_path: Path) -> dict[str, tuple[GoAnnotation, ...]]:
    """Carga el panel GOA como ``{accesión: anotaciones}``.

    El esquema real del proyecto usa una tabla llamada ``go``; se acepta
    ``goa`` como alias para fixtures y versiones antiguas. La lectura es de
    solo lectura: este módulo nunca escribe en el panel.
    """
    db_path = Path(db_path)
    if not db_path.exists():
        raise GoaError(f"Falta el panel GOA: {db_path}")
    try:
        con = sqlite3.connect(str(db_path))
        con.row_factory = sqlite3.Row
        tables = {row[0] for row in con.execute(
            "SELECT name FROM sqlite_master WHERE type='table'")}
        required = {"acc", "go_id", "go_name", "aspect", "namespace",
                    "evidence", "evidence_class", "source", "taxon",
                    "assigned_by"}
        table = None
        for candidate in ("go", "goa"):
            if candidate not in tables:
                continue
            cols = {row[1] for row in con.execute(
                f"PRAGMA table_info({candidate})")}
            if required <= cols:
                table = candidate
                break
        if table is None:
            raise GoaError(
                f"{db_path}: no hay tabla 'go'/'goa' con las columnas "
                f"{sorted(required)}")
        rows = con.execute(
            f"SELECT acc,go_id,go_name,aspect,namespace,evidence,"
            f"evidence_class,source,taxon,assigned_by FROM {table}").fetchall()
    except sqlite3.Error as exc:
        raise GoaError(f"No se pudo leer {db_path}: {exc}") from exc
    finally:
        try:
            con.close()
        except Exception:  # noqa: BLE001 - cierre defensivo
            pass

    index: dict[str, list[GoAnnotation]] = defaultdict(list)
    for row in rows:
        acc = normalize_accession(row["acc"])
        if not acc:
            continue
        index[acc].append(GoAnnotation(
            acc=acc,
            go_id=str(row["go_id"] or ""),
            go_name=str(row["go_name"] or ""),
            aspect=str(row["aspect"] or ""),
            namespace=str(row["namespace"] or ""),
            evidence=str(row["evidence"] or ""),
            evidence_class=str(row["evidence_class"] or ""),
            source=str(row["source"] or ""),
            taxon=str(row["taxon"] or ""),
            assigned_by=str(row["assigned_by"] or ""),
        ))
    return {acc: tuple(values) for acc, values in index.items()}


def load_proteome(path: Path) -> dict[str, Target]:
    """Lee un FASTA de proteínas y devuelve ``{protein_id: Target}``."""
    path = Path(path)
    if not path.exists():
        return {}
    targets: dict[str, Target] = {}
    protein_id = ""
    acc = ""
    gene_name = ""
    chunks: list[str] = []

    def flush() -> None:
        nonlocal protein_id, acc, gene_name, chunks
        if not protein_id:
            return
        seq = "".join(chunks).strip()
        targets.setdefault(protein_id, Target(
            gene_id=protein_id, gene_name=gene_name,
            protein_id=protein_id, accession=acc, sequence=seq))
        protein_id, acc, gene_name, chunks = "", "", "", []

    with path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith(">"):
                flush()
                protein_id, acc, gene_name = _parse_header(line[1:])
            elif protein_id:
                chunks.append(line.strip())
        flush()
    return targets


def _read_tsv(path: Path) -> list[dict[str, str]]:
    path = Path(path)
    if not path.exists():
        return []
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return [dict(row) for row in csv.DictReader(fh, delimiter="\t")]


def load_targets(data_root: Path, genome: str) -> tuple[list[Target], dict[str, Any]]:
    """Combina ``proteins.faa`` y ``genes.tsv`` en una lista de genes.

    ``proteins.faa`` puede venir de ``annotations_ab_initio`` o de
    ``regulation``. La accesión propia se toma de ``genes.tsv`` (columna
    ``acc``) o del encabezado FASTA cuando sea una accesión UniProt.
    """
    data_root = Path(data_root)
    genome = _safe_genome(genome)
    faa_candidates = (
        data_root / "annotations_ab_initio" / genome / "proteins.faa",
        data_root / "regulation" / genome / "proteins.faa",
    )
    faa = next((p for p in faa_candidates if p.exists()), None)
    genes_path = data_root / "regulation" / genome / "genes.tsv"
    if faa is None and not genes_path.exists():
        raise FileNotFoundError(
            f"Para {genome} falta annotations_ab_initio/{genome}/proteins.faa "
            f"y regulation/{genome}/genes.tsv.")

    proteins = load_proteome(faa) if faa else {}
    proteins_by_acc = {record.accession: record
                       for record in proteins.values() if record.accession}
    genes = _read_tsv(genes_path)
    targets: list[Target] = []
    used: set[str] = set()
    for gene in genes:
        gene_id = (gene.get("gene_id") or gene.get("locus_tag") or
                   gene.get("protein_id") or gene.get("acc") or "").strip()
        if not gene_id:
            continue
        protein_id = (gene.get("protein_id") or gene_id).strip()
        acc = normalize_accession(gene.get("acc") or gene.get("uniprot") or
                                  gene.get("accession") or "")
        record = proteins.get(protein_id) or proteins.get(gene_id)
        if record is None and acc:
            record = proteins_by_acc.get(acc)
        if not acc and record is not None:
            acc = record.accession
        targets.append(Target(
            gene_id=gene_id,
            gene_name=(gene.get("gene_name") or
                       (record.gene_name if record else "")).strip(),
            protein_id=protein_id,
            accession=acc,
            sequence=record.sequence if record else "",
        ))
        used.add(protein_id)
        used.add(gene_id)
        if record is not None:
            used.add(record.protein_id)

    for protein_id, record in proteins.items():
        if protein_id in used:
            continue
        targets.append(record)
        used.add(protein_id)

    # Orden estable y sin duplicar exactamente el mismo par gen/proteína.
    seen: set[tuple[str, str]] = set()
    unique: list[Target] = []
    for target in targets:
        key = (target.gene_id, target.protein_id)
        if key in seen:
            continue
        seen.add(key)
        unique.append(target)
    meta = {
        "proteins_faa": str(faa) if faa else "",
        "genes_tsv": str(genes_path) if genes_path.exists() else "",
        "n_targets": len(unique),
        "n_with_own_accession": sum(1 for t in unique if t.accession),
        "n_with_sequence": sum(1 for t in unique if t.sequence),
    }
    return unique, meta


def _hit_rank(hit: DiamondHit) -> tuple[float, float, str]:
    """Orden ascendente: mejor bitscore, mejor e-value, sujeto estable."""
    return (-float(hit.bitscore), float(hit.evalue), hit.subject_id)


def reciprocal_best_hits(hits: Iterable[DiamondHit],
                         max_targets: int = 5) -> list[DiamondHit]:
    """Filtra a RBH, limitando los sujetos considerados por consulta.

    Solo hay una dirección de búsqueda (nuevo → referencia); el mejor sujeto
    para cada consulta y la mejor consulta para cada sujeto definen el RBH.
    """
    limit = max(1, int(max_targets))
    by_query: dict[str, list[DiamondHit]] = defaultdict(list)
    for hit in hits:
        by_query[str(hit.query_id)].append(hit)

    retained: list[DiamondHit] = []
    for query_id in sorted(by_query):
        best_by_subject: dict[str, DiamondHit] = {}
        for hit in by_query[query_id]:
            subject = str(hit.subject_id)
            current = best_by_subject.get(subject)
            if current is None or _hit_rank(hit) < _hit_rank(current):
                best_by_subject[subject] = hit
        for hit in sorted(best_by_subject.values(), key=_hit_rank)[:limit]:
            retained.append(hit)
    if not retained:
        return []

    best_query: dict[str, DiamondHit] = {}
    for hit in retained:
        query_id = str(hit.query_id)
        current = best_query.get(query_id)
        if current is None or _hit_rank(hit) < _hit_rank(current):
            best_query[query_id] = hit
    best_subject: dict[str, DiamondHit] = {}
    for hit in retained:
        subject = str(hit.subject_id)
        current = best_subject.get(subject)
        if current is None or _hit_rank(hit) < _hit_rank(current):
            best_subject[subject] = hit
    keep = [hit for hit in retained
            if best_query[str(hit.query_id)] is hit
            and best_subject[str(hit.subject_id)] is hit]
    return sorted(keep, key=lambda h: (h.query_id, h.subject_id))


def _parse_diamond_tsv(path: Path,
                       source_genome: str = SWISSPROT_NAME) -> list[DiamondHit]:
    """Parsea el ``outfmt 6`` propio: qlen + stitle (y staxids opcional)."""
    path = Path(path)
    if not path.exists():
        return []
    hits: list[DiamondHit] = []
    with path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 12:
                continue
            try:
                qstart = int(fields[6])
                qend = int(fields[7])
                pident = float(fields[2])
                evalue = float(fields[10])
                bitscore = float(fields[11])
                qlen = int(fields[12]) if len(fields) > 12 and fields[12] else 0
            except (TypeError, ValueError):
                continue
            coverage = 0.0
            if qlen > 0 and qend >= qstart:
                coverage = max(0.0, min(1.0, (qend - qstart + 1) / qlen))
            taxon = ""
            subject_name = ""
            # El ``outfmt`` propio escribe (…, qlen, stitle). Se acepta también
            # el formato con staxids delante de stitle para no romper fixtures
            # o bases que sí incluyan taxonomía.
            if len(fields) > 13:
                first_tail = fields[13].strip()
                if (len(fields) > 14 and first_tail and
                        all(part.isdigit()
                            for part in first_tail.split(";") if part)):
                    taxon = first_tail.split(";")[0]
                    subject_name = fields[14].strip()
                elif len(fields) > 14 and not first_tail:
                    subject_name = fields[14].strip()
                else:
                    subject_name = first_tail
            ox_match = re.search(r"\bOX=(\d+)", subject_name)
            if not taxon and ox_match:
                taxon = ox_match.group(1)
            hits.append(DiamondHit(
                query_id=fields[0].strip(),
                subject_id=fields[1].strip(),
                identity=pident,
                coverage=coverage,
                evalue=evalue,
                bitscore=bitscore,
                taxon=taxon,
                subject_name=subject_name,
                source_genome=source_genome,
            ))
    return hits


def run_diamond(query_faa: Path, db_path: Path, out_tsv: Path, *,
                threads: int = 4, max_targets: int = 5,
                diamond_bin: str | None = None) -> Path:
    """Ejecuta ``diamond blastp`` y escribe el TSV de hits.

    Se mantiene separado de :func:`build_for_genome` para que las pruebas
    inyecten hits y no necesiten red ni el binario real.
    """
    query_faa = Path(query_faa)
    db_path = Path(db_path)
    out_tsv = Path(out_tsv)
    if not query_faa.exists():
        raise DiamondError(f"Falta la consulta FASTA: {query_faa}")
    if not db_path.exists():
        raise DiamondError(f"Falta la base DIAMOND: {db_path}")
    binary = diamond_bin or shutil.which("diamond")
    if not binary:
        raise DiamondError("DIAMOND no está en PATH.")
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    command = [
        str(binary), "blastp",
        "--query", str(query_faa),
        "--db", str(db_path),
        "--out", str(out_tsv),
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length",
        "mismatch", "gapopen", "qstart", "qend", "sstart", "send",
        "evalue", "bitscore", "qlen", "stitle",
        "--evalue", "1e-5",
        "--max-target-seqs", str(max(1, int(max_targets))),
        "--threads", str(max(1, int(threads))),
        "--quiet",
    ]
    try:
        proc = subprocess.run(command, capture_output=True, text=True,
                              timeout=3600)
    except (OSError, subprocess.SubprocessError) as exc:
        raise DiamondError(f"No se pudo ejecutar DIAMOND: {exc}") from exc
    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout or "").strip()[-1500:]
        raise DiamondError(f"DIAMOND falló ({proc.returncode}): {detail}")
    if not out_tsv.exists():
        raise DiamondError(f"DIAMOND no escribió {out_tsv}")
    return out_tsv


def _write_query_fasta(targets: Sequence[Target], path: Path) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with path.open("w", encoding="utf-8") as fh:
        for target in targets:
            if not target.sequence:
                continue
            fh.write(f">{target.query_id}\n")
            seq = target.sequence
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
            n += 1
    return n


def _fmt(value: float, digits: int) -> str:
    return f"{float(value):.{digits}f}"


def _blank_row(genome: str, target: Target, assignment: str, *,
               source_taxon: str = "", source_genome: str = "",
               identity: str = "", coverage: str = "",
               with_from: str = "") -> dict[str, str]:
    return {
        "genome": genome,
        "gene_id": target.gene_id,
        "gene_name": target.gene_name,
        "protein_id": target.protein_id,
        "go_id": "",
        "go_name": "",
        "aspect": "",
        "namespace": "",
        "evidence": "",
        "evidence_class": "",
        "source": "",
        "source_taxon": source_taxon,
        "source_genome": source_genome,
        "identity": identity,
        "coverage": coverage,
        "with_from": with_from,
        "assignment": assignment,
        "assigned_by": "",
    }


def _direct_rows(genome: str, target: Target,
                 annotations: Sequence[GoAnnotation]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for ann in annotations:
        row = _blank_row(genome, target, "direct")
        row.update({
            "go_id": ann.go_id,
            "go_name": ann.go_name,
            "aspect": ann.aspect,
            "namespace": ann.namespace,
            "evidence": ann.evidence,
            "evidence_class": ann.evidence_class,
            "source": ann.source,
            "source_taxon": ann.taxon,
            "assigned_by": ann.assigned_by,
        })
        rows.append(row)
    return rows


def _transferred_rows(genome: str, target: Target, hit: DiamondHit,
                      annotations: Sequence[GoAnnotation]) -> list[dict[str, str]]:
    ref_acc = normalize_accession(hit.subject_id)
    rows: list[dict[str, str]] = []
    for ann in annotations:
        source_evidence = str(ann.evidence or "").upper()
        if source_evidence == "IEA":
            evidence, evidence_class = "IEA", "electronic"
        else:
            evidence, evidence_class = "ISS", "transferred"
        row = _blank_row(
            genome, target, "transferred",
            source_taxon=hit.taxon or ann.taxon,
            source_genome=hit.source_genome or SWISSPROT_NAME,
            identity=_fmt(hit.identity, 1),
            coverage=_fmt(hit.coverage, 3),
            with_from=f"UniProtKB:{ref_acc}",
        )
        row.update({
            "go_id": ann.go_id,
            "go_name": ann.go_name,
            "aspect": ann.aspect,
            "namespace": ann.namespace,
            "evidence": evidence,
            "evidence_class": evidence_class,
            "source": ann.source,
            "assigned_by": "go_orthology",
        })
        rows.append(row)
    return rows


def _dedupe_rows(rows: Sequence[dict[str, str]]) -> list[dict[str, str]]:
    seen: set[tuple[str, ...]] = set()
    out: list[dict[str, str]] = []
    for row in rows:
        key = tuple(row.get(col, "") for col in CANONICAL_COLUMNS)
        if key in seen:
            continue
        seen.add(key)
        out.append(row)
    return out


def _validate_config(config: Mapping[str, Any]) -> dict[str, Any]:
    cfg = dict(_DEFAULTS)
    cfg.update(dict(config or {}))
    cfg["min_identity"] = float(cfg["min_identity"])
    cfg["min_coverage"] = float(cfg["min_coverage"])
    cfg["allow_iea"] = bool(cfg["allow_iea"])
    cfg["max_targets"] = int(cfg["max_targets"])
    cfg["threads"] = int(cfg["threads"])
    if not 0.0 <= cfg["min_identity"] <= 100.0:
        raise ValueError("min_identity debe estar entre 0 y 100")
    if not 0.0 <= cfg["min_coverage"] <= 1.0:
        raise ValueError("min_coverage debe estar entre 0 y 1")
    if cfg["max_targets"] < 1:
        raise ValueError("max_targets debe ser >= 1")
    if cfg["threads"] < 1:
        raise ValueError("threads debe ser >= 1")
    return cfg


def build_for_genome(
    data_root: Path,
    genome: str,
    out_dir: Path,
    *,
    config: Mapping[str, Any] | None = None,
    diamond_hits: Sequence[DiamondHit] | None = None,
    run_diamond_if_available: bool = True,
) -> dict[str, Any]:
    """Construye la tabla GO transferida para un genoma.

    ``diamond_hits`` permite inyectar hits en pruebas sin ejecutar DIAMOND. Si
    es ``None`` y existen la base Swiss-Prot y el binario, se ejecuta DIAMOND
    solo para los genes sin accesión propia.
    """
    data_root = Path(data_root)
    out_dir = Path(out_dir)
    genome = _safe_genome(genome)
    cfg = _validate_config(config or {})
    out_dir.mkdir(parents=True, exist_ok=True)
    targets, input_meta = load_targets(data_root, genome)

    goa_path = data_root / GOA_DB
    goa = load_go_index(goa_path)

    warnings: list[str] = [
        "GO transferido por ortología/accesión: no es anotación local curada "
        "ni prueba experimental.",
    ]
    if not cfg["allow_iea"]:
        warnings.append("Evidencia IEA no transferida (allow_iea=false); "
                        "solo se transfiere evidencia no electrónica como ISS.")

    needed = [t for t in targets if not t.accession and t.sequence]
    hits: list[DiamondHit] = []
    diamond_run = False
    diamond_status = "not_needed"
    diamond_error = ""
    if diamond_hits is not None:
        hits = list(diamond_hits)
        diamond_status = "injected"
    elif needed and run_diamond_if_available:
        db_path = data_root / SWISSPROT_DB
        if not db_path.exists():
            diamond_status = f"skipped: falta {SWISSPROT_DB.as_posix()}"
        elif shutil.which("diamond") is None:
            diamond_status = "skipped: DIAMOND no está en PATH"
        else:
            query_faa = out_dir / "query.faa"
            hits_tsv = out_dir / "diamond_hits.tsv"
            n_queries = _write_query_fasta(needed, query_faa)
            if n_queries == 0:
                diamond_status = "skipped: sin secuencias consultables"
            else:
                try:
                    run_diamond(query_faa, db_path, hits_tsv,
                                threads=cfg["threads"],
                                max_targets=cfg["max_targets"])
                    hits = _parse_diamond_tsv(hits_tsv)
                    diamond_run = True
                    diamond_status = "ok"
                except DiamondError as exc:
                    diamond_error = str(exc)
                    diamond_status = f"error: {exc}"
    elif needed:
        diamond_status = "disabled"

    if diamond_status.startswith(("skipped", "error", "disabled")) and needed:
        warnings.append(
            "DIAMOND no aportó hits para genes sin accesión "
            f"({diamond_status}); quedan not_checked.")

    # Filtros de calidad y RBH. Se aplican antes de asignar, no después.
    n_raw_hits = len(hits)
    hits = [h for h in hits
            if h.identity >= cfg["min_identity"]
            and h.coverage >= cfg["min_coverage"]]
    n_below_threshold = n_raw_hits - len(hits)
    hits = reciprocal_best_hits(hits, max_targets=cfg["max_targets"])
    by_query: dict[str, DiamondHit] = {}
    for hit in hits:
        by_query.setdefault(str(hit.query_id), hit)

    rows: list[dict[str, str]] = []
    status_by_target: dict[str, str] = {}
    for target in targets:
        if target.accession:
            annotations = goa.get(target.accession, ())
            if annotations:
                rows.extend(_direct_rows(genome, target, annotations))
                status_by_target[target.query_id] = "direct"
            else:
                rows.append(_blank_row(genome, target, "no_data"))
                status_by_target[target.query_id] = "no_data"
            continue

        hit = by_query.get(target.query_id) or by_query.get(target.gene_id)
        if hit is None:
            rows.append(_blank_row(genome, target, "not_checked"))
            status_by_target[target.query_id] = "not_checked"
            continue

        ref_acc = normalize_accession(hit.subject_id)
        annotations = goa.get(ref_acc, ())
        if not cfg["allow_iea"]:
            annotations = tuple(a for a in annotations
                                if str(a.evidence or "").upper() != "IEA")
        if annotations:
            rows.extend(_transferred_rows(genome, target, hit, annotations))
            status_by_target[target.query_id] = "transferred"
        else:
            rows.append(_blank_row(
                genome, target, "no_data",
                source_taxon=hit.taxon,
                source_genome=hit.source_genome or SWISSPROT_NAME,
                identity=_fmt(hit.identity, 1),
                coverage=_fmt(hit.coverage, 3),
                with_from=f"UniProtKB:{ref_acc}",
            ))
            status_by_target[target.query_id] = "no_data"

    rows = _dedupe_rows(rows)
    rows.sort(key=lambda row: (
        next((i for i, t in enumerate(targets)
              if t.gene_id == row["gene_id"]
              and t.protein_id == row["protein_id"]), 10 ** 9),
        row["go_id"], row["evidence"], row["source"], row["with_from"],
    ))

    assignments = Counter(status_by_target.values())
    go_rows = [row for row in rows if row["go_id"]]
    summary: dict[str, Any] = {
        "genome": genome,
        "kind": "go_orthology_transfer",
        "is_local_curation": False,
        "method": "accesión propia o RBH DIAMOND contra Swiss-Prot",
        "goa_db": str(goa_path),
        "swissprot_db": str(data_root / SWISSPROT_DB),
        "diamond_run": diamond_run,
        "diamond_status": diamond_status,
        "diamond_error": diamond_error,
        "input": input_meta,
        "params": cfg,
        "assignments": {
            "direct": int(assignments.get("direct", 0)),
            "transferred": int(assignments.get("transferred", 0)),
            "not_checked": int(assignments.get("not_checked", 0)),
            "no_data": int(assignments.get("no_data", 0)),
        },
        "metrics": {
            "n_targets": len(targets),
            "n_direct_genes": int(assignments.get("direct", 0)),
            "n_transferred_genes": int(assignments.get("transferred", 0)),
            "n_not_checked_genes": int(assignments.get("not_checked", 0)),
            "n_no_data_genes": int(assignments.get("no_data", 0)),
            "n_rows": len(rows),
            "n_go_rows": len(go_rows),
            "n_go_terms": len({row["go_id"] for row in go_rows}),
            "n_diamond_queries": len(needed),
            "n_diamond_hits_raw": n_raw_hits,
            "n_diamond_hits_rbh": len(hits),
            "n_hits_below_threshold": n_below_threshold,
            "n_with_own_accession": input_meta["n_with_own_accession"],
            "n_with_sequence": input_meta["n_with_sequence"],
        },
        "warnings": warnings,
        "limitations": [
            "Un hit RBH no demuestra función ni ortología verdadera.",
            "ISS/IEA transferido no es evidencia experimental local.",
            "GOA puede tener taxones y GAF de otras especies; se conserva "
            "source_taxon y source.",
            "Sin gold GO universal no hay una validación absoluta.",
        ],
    }

    tsv_path = out_dir / "go_orthology.tsv"
    with tsv_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=CANONICAL_COLUMNS,
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary_path = out_dir / "go_orthology_summary.json"
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    return {
        "out_dir": str(out_dir),
        "tsv": str(tsv_path),
        "summary": summary,
        "summary_path": str(summary_path),
        "rows": rows,
    }


def status_fn(data_root: Path) -> ModuleStatus:
    """Estado: GOA es obligatorio; Swiss-Prot/DIAMOND son opcionales."""
    data_root = Path(data_root)
    goa = data_root / GOA_DB
    db = data_root / SWISSPROT_DB
    diamond = shutil.which("diamond")
    reasons: list[str] = []
    if not goa.exists():
        reasons.append(f"Falta {GOA_DB.as_posix()}.")
    notes: list[str] = []
    if not db.exists():
        notes.append(f"Sin {SWISSPROT_DB.as_posix()}: no hay transferencia "
                     "por ortología; quedan genes not_checked.")
    if not diamond:
        notes.append("DIAMOND no está en PATH: solo se usan accesiones propias.")
    detail = {
        "goa_db": str(goa),
        "goa_present": goa.exists(),
        "swissprot_db": str(db),
        "swissprot_present": db.exists(),
        "diamond": diamond or "",
        "diamond_present": bool(diamond),
        "notes": notes,
    }
    return ModuleStatus(not reasons, tuple(reasons), detail=detail)


@credit("SRC:go", "SRC:goa", "SRC:uniprot", role="ontología y anotaciones")
@credit("SRC:diamond", role="homología")
def run_fn(ctx: RunContext, genome: str) -> ModuleResult:
    """Ejecuta el módulo para un genoma y devuelve un :class:`ModuleResult`."""
    if not genome:
        return ModuleResult("go_orthology", False,
                            error="Selecciona un genoma.")
    try:
        result = build_for_genome(
            ctx.data_root, str(genome),
            ctx.out_root / "go_orthology" / _safe_genome(str(genome)),
            config=ctx.config or {},
        )
    except Exception as exc:  # noqa: BLE001 - la GUI muestra el error
        return ModuleResult("go_orthology", False, error=str(exc))
    summary = result["summary"]
    tsv = Path(result["tsv"])
    summary_path = Path(result["summary_path"])
    return ModuleResult(
        "go_orthology", True,
        outputs={"tsv": tsv, "table": tsv, "gene_go": tsv,
                 "go_orthology": tsv, "summary": summary_path,
                 "summary_json": summary_path},
        metrics=summary["metrics"],
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba rápida, sin datos externos ni red."""
    assert len(CANONICAL_COLUMNS) == 18
    assert _safe_genome("ecoli_k12") == "ecoli_k12"
    assert normalize_accession("sp|P00561|AK1H_ECOLI") == "P00561"
    assert normalize_accession("UniProtKB:P00561.2") == "P00561"
    assert _parse_header(">sp|P00561|AK1H_ECOLI GN=thrA") == (
        "sp|P00561|AK1H_ECOLI", "P00561", "thrA")
    hits = [
        DiamondHit("q1", "sp|P1|A", 90.0, 0.9, bitscore=100, evalue=1e-20),
        DiamondHit("q1", "sp|P2|B", 80.0, 0.8, bitscore=90, evalue=1e-18),
        DiamondHit("q2", "sp|P1|A", 70.0, 0.7, bitscore=80, evalue=1e-10),
    ]
    rbh = reciprocal_best_hits(hits)
    assert [(h.query_id, h.subject_id) for h in rbh] == [("q1", "sp|P1|A")]
    assert reciprocal_best_hits(hits, max_targets=1) == rbh
    return "go_orthology OK: RBH, TSV canónico y procedencia"


MODULE = Module(
    id="go_orthology",
    name="GO por ortología",
    summary="Transfiere GO desde genomas/proteomas curados por accesión o "
            "RBH DIAMOND, con procedencia y sin presentarlo como curado local.",
    order=36,
    category="anotación",
    scope="catalog_species",
    modes=('species',),
    version="1.0.0",
    consumes=("proteins", "go_mf_cc_index"),
    produces=("go_orthology",),
    options=(
        Option("min_identity", "Identidad mínima", "float", 40.0,
               help="Porcentaje mínimo de identidad del hit DIAMOND.",
               min=0.0, max=100.0, step=1.0, unit="%"),
        Option("min_coverage", "Cobertura mínima", "float", 0.70,
               help="Fracción mínima de la proteína consulta alineada.",
               min=0.0, max=1.0, step=0.05),
        Option("allow_iea", "Permitir IEA", "bool", True,
               help="Transferir también evidencia electrónica IEA; si se "
                    "desactiva solo se transfiere ISS."),
        Option("max_targets", "Máximo de dianas", "int", 5,
               help="Sujetos de referencia considerados por consulta.",
               min=1, max=500),
        Option("threads", "Hilos DIAMOND", "int", 4,
               help="Hilos para DIAMOND.", min=1, max=64),
    ),
    docs="modules/go_orthology/README.md",
    input_kind="genome",
    run_label="Transferir GO",
    deliverable="go_orthology",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1–10 min por genoma con DIAMOND; "
                            "segundos si solo hay accesiones",
)

__all__ = [
    "CANONICAL_COLUMNS", "COLUMNS", "DiamondError", "DiamondHit",
    "GOA_DB", "GoAnnotation", "GoaError", "INPUTS", "MODULE", "OUTPUTS",
    "SWISSPROT_DB", "SWISSPROT_NAME", "Target", "build_for_genome",
    "load_go_index", "load_proteome", "load_targets", "normalize_accession",
    "reciprocal_best_hits", "run_diamond", "run_fn", "selftest_fn",
    "status_fn",
]
