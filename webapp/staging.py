"""Staging de datos para módulos que solo conocen ``data_root``.

El proyecto tiene dos necesidades parecidas:

1. **FASTA anotado en memoria** (``webapp.module_pipeline``): ``run_in_memory``
   deja el resultado en memoria y archivos en ``outdir``, pero los módulos leen
   ``data/<capa>/<genoma>/...``. :func:`build` crea una raíz temporal con
   enlaces a las bases del proyecto y escribe las tablas mínimas del genoma
   nuevo, sin copiar las bases grandes.
2. **Ejecutor del DAG** (``modules.executor``): ejecutar módulos reales sin
   que escriban en ``data/`` ni sobrescriban tablas existentes. :func:`create_workspace`
   y :func:`seed_workspace` preparan una copia de trabajo; :func:`publish`
   publica un artefacto solo si el destino no existe.

No inventa datos: si una capa no existe, escribe la tabla vacía con cabecera o
no la crea, y el módulo decide ``not_available``. Los enlaces simbólicos son de
solo lectura; si el sistema no permite symlinks se copia el recurso.
"""
from __future__ import annotations

import csv
import json
import os
import shutil
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

#: Bases del proyecto que los módulos leen y no se reescriben.
LINKS = ("db", "metabolism", "regulondb", "models", "rfam_models",
         "reactions", "dbtbs", "allostery", "mobile_typing", "complexes",
         "taxonomy")
#: Subdirectorios de solo lectura dentro de carpetas que el staging reescribe.
SUBLINKS = {
    "labels": ("external",),
    "sigma": ("structures",),
}
#: Recursos adicionales que un módulo puede leer sin que los produzca.
EXTRA_LINKS = ("reference_genomes", "reference", "catalog", "curation", "kegg",
               "genomes", "annotations", "raw", "raw_excluded", "taxdump",
               "doric", "regulatory", "terminators")

#: Limite para copiar un artefacto al espacio de trabajo. Por encima se enlaza.
MAX_COPY_BYTES = 64 * 1024 * 1024


@dataclass
class Workspace:
    """Copia de trabajo con ``root/data`` como ``data_root`` de los módulos."""

    root: Path
    data_root: Path

    def cleanup(self) -> None:
        """Elimina el espacio de trabajo completo (idempotente)."""
        shutil.rmtree(self.root, ignore_errors=True)

    def __enter__(self) -> "Workspace":
        return self

    def __exit__(self, *_exc: object) -> None:
        self.cleanup()


def _safe_name(value: str) -> str:
    name = "".join(c for c in str(value or "genoma")
                   if c.isalnum() or c in "._-")
    return name[:80] or "genoma"


def _link(src: Path, dst: Path, *, allow_copy: bool = True) -> bool:
    """Enlaza ``src`` en ``dst``; si no hay symlinks, copia. No sobrescribe."""
    if dst.exists() or dst.is_symlink():
        return False
    dst.parent.mkdir(parents=True, exist_ok=True)
    try:
        os.symlink(src, dst, target_is_directory=src.is_dir())
        return True
    except (OSError, NotImplementedError):
        if not allow_copy:
            return False
        try:
            if src.is_dir():
                shutil.copytree(src, dst, symlinks=True)
            else:
                shutil.copy2(src, dst)
            return True
        except OSError:
            return False


def _tsv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _hit(res: dict, gene_id: str) -> dict:
    hits = (res.get("functional") or {}).get("hits") or {}
    return hits.get(gene_id) or {}


def _genes(res: dict, genome: str) -> list[dict]:
    out = []
    for f in res.get("features") or []:
        if str(f.get("type", "")).upper() != "CDS":
            continue
        gid = str(f.get("id") or f.get("protein_id") or "")
        if not gid:
            continue
        h = _hit(res, gid)
        out.append({
            "genome": genome, "contig": f.get("contig", ""),
            "start": f.get("start", ""), "end": f.get("end", ""),
            "strand": 1 if str(f.get("strand")) in ("+", "1") else -1,
            "gene_id": gid, "locus_tag": gid,
            "gene_name": h.get("gene") or gid,
            "product": h.get("product") or f.get("product", ""),
            "ec": h.get("ec", ""), "acc": h.get("uniprot", ""),
            "gene_type": "CDS", "source": "staging",
            "status": h.get("label", "") or "not_evaluated",
            "evidence": h.get("evidence_toward", "") or "not_evaluated",
            "confidence": h.get("evidence_strength", "") or "unknown",
        })
    return out


def _operons(res: dict, genome: str) -> list[dict]:
    rows = (res.get("regulation") or {}).get("rows") or []
    out = []
    for r in rows:
        out.append({
            "genome": genome, "operon_id": r.get("operon_id", ""),
            "contig": r.get("contig", ""), "strand": r.get("strand", ""),
            "start": r.get("start", ""), "end": r.get("end", ""),
            "length": r.get("length", ""), "n_genes": r.get("n_genes", ""),
            "genes": r.get("genes", ""), "label": r.get("label", ""),
            "evidence": r.get("evidence", ""),
            "confidence": r.get("confidence", ""),
            "status": r.get("status", ""),
            "limitation": r.get("limitation", ""),
        })
    return out


def _operon_genes(res: dict, genes: list[dict], operons: list[dict]) -> list[dict]:
    by_id = {g["gene_id"]: g for g in genes}
    out = []
    for op in operons:
        ids = [x for x in str(op.get("genes") or "").split(";") if x]
        for pos, gid in enumerate(ids, 1):
            g = by_id.get(gid, {})
            out.append({
                "operon_id": op["operon_id"], "position": pos,
                "gene_id": gid, "gene_name": g.get("gene_name", ""),
                "locus_tag": g.get("locus_tag", ""),
                "contig": g.get("contig", op.get("contig", "")),
                "start": g.get("start", ""), "end": g.get("end", ""),
                "strand": g.get("strand", ""),
            })
    return out


def _promoters(res: dict, genome: str) -> list[dict]:
    rows = (res.get("regulation") or {}).get("promoter_rows") or []
    out = []
    for r in rows:
        out.append({
            "genome": genome, "promoter_id": r.get("promoter_id", ""),
            "operon_id": r.get("operon_id", ""),
            "contig": r.get("contig", ""), "strand": r.get("strand", ""),
            "gene_id": r.get("gene_id", ""), "start": r.get("start", ""),
            "end": r.get("end", ""), "sequence": r.get("sequence", ""),
            "box35": r.get("box35", ""), "box10": r.get("box10", ""),
            "spacer": r.get("spacer", ""), "score": r.get("score", ""),
            "evidence": r.get("evidence", ""),
            "confidence": r.get("confidence", ""),
            "status": r.get("status", ""),
        })
    return out


def build(res: dict, data_root: Path | str, out_root: Path | str) -> Path:
    """Crea una raíz temporal con el genoma anotado y devuelve su ruta.

    Mantiene la API que usa ``webapp.module_pipeline``: la raíz devuelta se pasa
    como ``RunContext.data_root`` y contiene ``annotations_ab_initio/``,
    ``regulation/``, ``labels/`` y ``sigma/`` para el genoma nuevo.
    """
    data_root = Path(data_root).resolve()
    out_root = Path(out_root).resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    genome = _safe_name(str(res.get("genome") or "genoma"))
    staged = Path(tempfile.mkdtemp(prefix=f"dna_stage_{genome}_", dir=out_root))
    for name in LINKS:
        src = data_root / name
        if src.exists():
            _link(src, staged / name)
    for name in EXTRA_LINKS:
        src = data_root / name
        if src.exists():
            _link(src, staged / name)
    for parent, subs in SUBLINKS.items():
        (staged / parent).mkdir(parents=True, exist_ok=True)
        for sub in subs:
            src = data_root / parent / sub
            if src.exists():
                _link(src, staged / parent / sub)

    ann = staged / "annotations"
    ann.mkdir(parents=True, exist_ok=True)
    gff = res.get("gff") or ""
    if gff:
        (ann / f"{genome}.gff").write_text(gff, encoding="utf-8")
    seqs = res.get("sequences") or {}
    with (ann / f"{genome}_genomic.fna").open("w", encoding="utf-8") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i + 70] + "\n")

    ab = staged / "annotations_ab_initio" / genome
    ab.mkdir(parents=True, exist_ok=True)
    (ab / "annotation.gff3").write_text(gff, encoding="utf-8")
    (ab / "proteins.faa").write_text(res.get("proteins_fasta") or "",
                                     encoding="utf-8")

    genes = _genes(res, genome)
    operons = _operons(res, genome)
    reg = staged / "regulation" / genome
    reg.mkdir(parents=True, exist_ok=True)
    _tsv(reg / "genes.tsv", genes,
         ["genome", "contig", "start", "end", "strand", "gene_id",
          "locus_tag", "gene_name", "product", "ec", "acc", "gene_type",
          "source", "status", "evidence", "confidence"])
    _tsv(reg / "operons.tsv", operons,
         ["genome", "operon_id", "contig", "strand", "start", "end", "length",
          "n_genes", "genes", "label", "evidence", "confidence", "status",
          "limitation"])
    _tsv(reg / "operon_genes.tsv", _operon_genes(res, genes, operons),
         ["operon_id", "position", "gene_id", "gene_name", "locus_tag",
          "contig", "start", "end", "strand"])
    _tsv(reg / "promoters.tsv", _promoters(res, genome),
         ["genome", "promoter_id", "operon_id", "contig", "strand", "gene_id",
          "start", "end", "sequence", "box35", "box10", "spacer", "score",
          "evidence", "confidence", "status"])
    (reg / "genes_meta.json").write_text(json.dumps({
        "genome": genome,
        "seq_source": {"kind": "fasta", "path": str(ann / f"{genome}_genomic.fna")},
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    # GO MF/CC y labels escriben aquí; el orquestador copia la salida de
    # go_mf_cc para que go_bp la lea.
    (staged / "labels" / "go_mf_cc" / genome).mkdir(parents=True, exist_ok=True)
    (staged / "sigma" / genome).mkdir(parents=True, exist_ok=True)
    return staged


# ---------------------------------------------------------------------------
# Espacio de trabajo para el ejecutor del DAG
# ---------------------------------------------------------------------------
def create_workspace(genome: str, data_root: Path | str,
                     out_root: Path | str, *,
                     prefix: str = "exec") -> Workspace:
    """Crea ``out_root/exec_<genoma>_*`` con un ``data_root`` vacío dentro.

    No copia nada todavía: :func:`seed_workspace` decide qué enlazar o copiar.
    El directorio creado se puede borrar con :meth:`Workspace.cleanup`.
    """
    out_root = Path(out_root)
    out_root.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(
        prefix=f"{prefix}_{_safe_name(genome)}_", dir=out_root))
    data = root / "data"
    data.mkdir()
    return Workspace(root=root, data_root=data)


def _copy_or_link(src: Path, dst: Path, *, scope: str, kind: str) -> bool:
    """Enlaza recursos de solo lectura; copia tablas pequeñas por genoma."""
    if dst.exists() or dst.is_symlink():
        return False
    dst.parent.mkdir(parents=True, exist_ok=True)
    readonly = (scope == "global" or kind in {"external", "gold"}
                or src.is_dir())
    try:
        if readonly or src.stat().st_size > MAX_COPY_BYTES:
            return _link(src, dst)
        shutil.copy2(src, dst)
        return True
    except OSError:
        return _link(src, dst)


def seed_workspace(workspace: Workspace, data_root: Path | str, genome: str,
                   *, registry: Any | None = None) -> dict[str, Any]:
    """Puebla el espacio de trabajo con enlaces/copias de solo lectura.

    ``registry`` es un :class:`modules.artifacts.ArtifactRegistry`. Sus rutas
    por genoma se copian (si son pequeñas) o enlazan; las bases globales se
    enlazan. Devuelve un resumen serializable con lo enlazado y lo omitido.
    """
    data_root = Path(data_root)
    info: dict[str, Any] = {"links": [], "copies": [], "missing": []}

    for name in tuple(dict.fromkeys(LINKS + EXTRA_LINKS)):
        src = data_root / name
        if src.exists():
            if _link(src, workspace.data_root / name):
                info["links"].append(name)
    for parent, subs in SUBLINKS.items():
        (workspace.data_root / parent).mkdir(parents=True, exist_ok=True)
        for sub in subs:
            src = data_root / parent / sub
            if not src.exists():
                continue
            dst = workspace.data_root / parent / sub
            if parent == "sigma":
                # ``pocket_evidence`` escribe nuevas tablas aquí: se materializa
                # un directorio real con copias/enlaces por archivo para no
                # escribir a través de un symlink del proyecto.
                dst.mkdir(parents=True, exist_ok=True)
                for child in src.iterdir():
                    if child.is_dir():
                        _link(child, dst / child.name)
                    else:
                        _copy_or_link(child, dst / child.name,
                                      scope="project", kind="derived")
                info["copies"].append(f"{parent}/{sub}/")
            elif _link(src, dst):
                info["links"].append(f"{parent}/{sub}")

    if registry is not None:
        for spec in registry.artifacts:
            try:
                src = spec.path(genome, data_root)
            except (ValueError, KeyError):
                continue
            if not src.exists():
                continue
            try:
                rel = src.relative_to(data_root)
            except ValueError:
                continue
            dst = workspace.data_root / rel
            if dst.exists() or dst.is_symlink():
                continue
            if _copy_or_link(src, dst, scope=spec.scope, kind=spec.kind):
                (info["copies"] if not dst.is_symlink() else
                 info["links"]).append(spec.id)
    return info


# ---------------------------------------------------------------------------
# Publicación sin sobrescritura
# ---------------------------------------------------------------------------
def publish(source: Path | str, target: Path | str, *,
            overwrite: bool = False) -> str:
    """Copia ``source`` a ``target`` sin pisar lo existente por defecto.

    Devuelve uno de ``published``, ``kept_existing``, ``missing_source`` o
    ``conflict``. La copia de archivos es atómica (temporal + ``os.replace``).
    """
    source = Path(source)
    target = Path(target)
    if not source.exists():
        return "missing_source"
    if target.is_symlink():
        if not overwrite:
            return "kept_existing"
        # No escribir a través de un enlace al proyecto: se reemplaza el
        # enlace por una copia real dentro del espacio de trabajo.
        try:
            target.unlink()
        except OSError:
            return "conflict"
    if target.exists():
        if not overwrite:
            return "kept_existing"
        if target.is_dir() and not source.is_dir():
            return "conflict"
        if source.is_dir() and not target.is_dir():
            return "conflict"

    try:
        if source.is_dir():
            target.mkdir(parents=True, exist_ok=True)
            copied = 0
            for path in source.rglob("*"):
                if not path.is_file():
                    continue
                rel = path.relative_to(source)
                dst = target / rel
                if dst.exists() and not overwrite:
                    continue
                dst.parent.mkdir(parents=True, exist_ok=True)
                tmp = dst.with_name(f".{dst.name}.tmp-{os.getpid()}")
                shutil.copy2(path, tmp)
                os.replace(tmp, dst)
                copied += 1
            return "published" if copied else "kept_existing"
        target.parent.mkdir(parents=True, exist_ok=True)
        tmp = target.with_name(f".{target.name}.tmp-{os.getpid()}")
        shutil.copy2(source, tmp)
        os.replace(tmp, target)
        return "published"
    except OSError:
        return "conflict"


def publish_many(items: Iterable[tuple[Path | str, Path | str]], *,
                 overwrite: bool = False) -> dict[str, str]:
    """Aplica :func:`publish` a pares ``(source, target)``."""
    return {str(Path(target)): publish(source, target, overwrite=overwrite)
            for source, target in items}


__all__ = [
    "EXTRA_LINKS", "LINKS", "MAX_COPY_BYTES", "SUBLINKS", "Workspace",
    "build", "create_workspace", "publish", "publish_many", "seed_workspace",
]
