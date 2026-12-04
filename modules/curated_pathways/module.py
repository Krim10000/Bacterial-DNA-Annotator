"""Reconstrucción de rutas metabólicas por especie con plantillas curadas.

El módulo **no copia un genoma de referencia** ni completa pasos ausentes: lee
las plantillas curadas P1/P2/P3 de ``data/metabolism/targets/targets.tsv`` y
busca, en el proteoma del genoma consultado, evidencia para cada paso.

Orden de evidencia
------------------
1. EC anotada directamente en ``genes.tsv`` o en la cabecera FASTA.
2. Accesión UniProt de ``genes.tsv`` mapeada a Rhea con
   ``rhea2uniprot_sprot.tsv``.
3. Homología DIAMOND contra ``swissprot.dmnd``, transferida a Rhea por accesión
   y filtrada por identidad/cobertura.

Si DIAMOND no está, no se ejecuta: los pasos sin evidencia directa quedan
``not_checked``. ``no_homolog`` tampoco prueba ausencia y ``partial`` no prueba
que la ruta funcione.
"""
from __future__ import annotations

import csv
import json
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "curated_pathways"

OUTPUT_COLUMNS: tuple[str, ...] = (
    "genome",
    "pathway_id",
    "pathway",
    "target_id",
    "target",
    "priority",
    "step_ec",
    "step_rhea",
    "candidate_gene",
    "candidate_protein",
    "identity",
    "coverage",
    "template_taxon",
    "status",
    "evidence",
    "source",
)

SUMMARY_COLUMNS: tuple[str, ...] = (
    "genome",
    "pathway_id",
    "pathway",
    "n_steps",
    "n_complete",
    "n_partial",
    "n_missing",
    "coverage_fraction",
    "status",
    "n_no_homolog",
    "n_not_checked",
)

RULES: tuple[str, ...] = (
    "no_homolog no prueba ausencia: el gen puede no estar anotado, ser divergente "
    "o no estar en la base de referencia.",
    "partial no prueba que la ruta sea funcional: solo hay evidencia incompleta.",
    "No se rellena ninguna brecha: un paso sin evidencia queda vacío.",
    "No se copia K-12 ni otra referencia universal; cada genoma se evalúa contra "
    "la plantilla curada y su propio proteoma.",
)

_EC_IN_TEXT = re.compile(r"(?<![0-9.])([0-9]+\.[0-9]+\.[0-9]+\.[0-9]+)(?![0-9.])")
_PRIORITIES = frozenset({"P1", "P2", "P3"})
_VALID_STATUSES = frozenset({"complete", "partial", "no_homolog", "not_checked"})


# ---------------------------------------------------------------------------
# Modelo de datos
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class TemplateStep:
    """Un paso curado de una ruta."""

    target_id: str
    map_id: str
    pathway: str
    target: str
    tier: str
    priority: str
    ecs: tuple[str, ...]
    rheas: tuple[str, ...]
    template_taxon: str
    order: int


@dataclass(frozen=True)
class Protein:
    """Proteína del proteoma consultado."""

    protein_id: str
    description: str
    length: int
    ecs: tuple[str, ...] = ()
    acc: str = ""


@dataclass(frozen=True)
class Gene:
    """Anotación de gen, si existe ``genes.tsv``."""

    gene_id: str
    locus_tag: str
    ecs: tuple[str, ...] = ()
    acc: str = ""
    protein_id: str = ""


@dataclass(frozen=True)
class DiamondHit:
    """Hit de DIAMOND ya normalizado."""

    query: str
    subject: str
    acc: str
    identity: float
    coverage: float
    evalue: float
    bitscore: float


@dataclass(frozen=True)
class Candidate:
    """Mejor candidato para un paso."""

    rank: int
    status: str
    gene: str
    protein: str
    identity: str
    coverage: str
    evidence: str
    source: str
    sort_key: tuple[float, ...] = ()


# ---------------------------------------------------------------------------
# Parsers tolerantes al formato real
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    return str(value or "").strip()


def _unique(values: Iterable[str]) -> tuple[str, ...]:
    return tuple(dict.fromkeys(v for v in values if v))


def _split_list(value: Any) -> list[str]:
    return [p.strip() for p in re.split(r"[;,|]", _text(value)) if p.strip()]


def _norm_rhea(value: Any) -> str:
    """Normaliza ``16793`` y ``rhea:16793`` a ``RHEA:16793``."""
    raw = _text(value).upper()
    if not raw:
        return ""
    if raw.startswith("RHEA:"):
        raw = raw[5:].strip()
    return f"RHEA:{raw}" if raw else ""


def _parse_ec_field(value: Any) -> tuple[str, ...]:
    """Acepta listas separadas por ``;``, ``,``, ``|`` o espacios."""
    out: list[str] = []
    for token in re.split(r"[;,|\s]+", _text(value)):
        token = token.strip().strip("[]")
        token = re.sub(r"^EC[:\s]*", "", token, flags=re.IGNORECASE)
        if token:
            out.append(token)
    return _unique(out)


def _ecs_from_text(text: str) -> tuple[str, ...]:
    return _unique(_EC_IN_TEXT.findall(text))


def _clean_acc(value: Any) -> str:
    """Normaliza ``sp|P12345|NAME`` y quita el sufijo de isoforma."""
    raw = _text(value)
    if not raw:
        return ""
    raw = re.split(r"[;,]", raw, maxsplit=1)[0].strip()
    if "|" in raw:
        parts = raw.split("|")
        raw = parts[1] if len(parts) > 1 else parts[0]
    raw = raw.strip()
    raw = re.sub(r"(?:-\d+|\.\d+)$", "", raw)
    return raw


def _load_templates(path: Path) -> tuple[TemplateStep, ...]:
    """Lee ``targets.tsv`` y devuelve los pasos curados."""
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = set(reader.fieldnames or ())
        required = {"target_id", "map_id", "pathway", "target", "priority"}
        missing = sorted(required - fields)
        if missing:
            raise ValueError(
                f"{path}: faltan columnas obligatorias: {', '.join(missing)}")
        steps: list[TemplateStep] = []
        for index, row in enumerate(reader):
            target_id = _text(row.get("target_id"))
            if not target_id:
                continue
            ecs = _parse_ec_field(row.get("ec"))
            rheas = _unique(_norm_rhea(v) for v in _split_list(row.get("rhea")))
            taxon = (_text(row.get("template_taxon"))
                     or _text(row.get("taxon"))
                     or "taxon_not_annotated")
            steps.append(TemplateStep(
                target_id=target_id,
                map_id=_text(row.get("map_id")),
                pathway=_text(row.get("pathway")),
                target=_text(row.get("target")),
                tier=_text(row.get("tier")),
                priority=_text(row.get("priority")).upper(),
                ecs=ecs,
                rheas=rheas,
                template_taxon=taxon,
                order=index,
            ))
    return tuple(steps)


def _load_proteome(path: Path) -> dict[str, Protein]:
    """Lee un FASTA de proteínas. Solo guarda longitud y anotación de cabecera."""
    proteins: dict[str, Protein] = {}
    protein_id = ""
    description = ""
    ecs: tuple[str, ...] = ()
    length = 0

    def flush() -> None:
        nonlocal protein_id, description, ecs, length
        if protein_id:
            proteins.setdefault(protein_id, Protein(
                protein_id=protein_id,
                description=description,
                length=length,
                ecs=ecs,
                acc=_clean_acc(protein_id) if "|" in protein_id else "",
            ))
        protein_id, description, ecs, length = "", "", (), 0

    with path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                header = line[1:].strip()
                parts = header.split(None, 1)
                protein_id = parts[0] if parts else ""
                description = parts[1] if len(parts) > 1 else ""
                ecs = _ecs_from_text(header)
            elif protein_id:
                length += len(line.strip())
    flush()
    return proteins


def _load_genes(path: Path) -> tuple[Gene, ...]:
    """Lee ``genes.tsv``; tolera columnas ausentes."""
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        genes: list[Gene] = []
        for row in reader:
            genes.append(Gene(
                gene_id=_text(row.get("gene_id")),
                locus_tag=_text(row.get("locus_tag")),
                ecs=_parse_ec_field(row.get("ec")),
                acc=_clean_acc(row.get("acc")),
                protein_id=_text(row.get("protein_id")),
            ))
    return tuple(genes)


def _index_genes(proteins: Mapping[str, Protein],
                 genes: Sequence[Gene]) -> dict[str, Gene]:
    """Enlaza gen y proteína solo por identificadores exactos."""
    index: dict[str, Gene] = {}
    for gene in genes:
        for key in (gene.gene_id, gene.locus_tag, gene.protein_id):
            if key and key not in index:
                index[key] = gene
    return {pid: index[pid] for pid in proteins if pid in index}


def _find_rhea_map(data_root: Path) -> Path | None:
    """Devuelve el primer mapa Rhea→UniProt disponible."""
    candidates = (
        data_root / "metabolism" / "rhea2uniprot_sprot.tsv",
        data_root / "metabolism" / "tsv" / "rhea2uniprot_sprot.tsv",
        data_root / "reactions" / "tsv" / "rhea2uniprot_sprot.tsv",
        data_root / "reactions" / "rhea2uniprot_sprot.tsv",
    )
    return next((p for p in candidates if p.exists()), None)


def _load_rhea_map(path: Path, wanted: Iterable[str]) -> dict[str, frozenset[str]]:
    """Carga solo las Rhea pedidas: RHEA_ID → accesiones Swiss-Prot."""
    wanted_set = {r for r in wanted if r}
    out: dict[str, set[str]] = {r: set() for r in wanted_set}
    if not wanted_set:
        return {r: frozenset() for r in out}

    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = list(reader.fieldnames or ())
        lower = {f.lower(): f for f in fields}
        rhea_col = (lower.get("rhea_id") or lower.get("rhea")
                    or lower.get("rhea id"))
        acc_col = (lower.get("id") or lower.get("uniprot")
                   or lower.get("uniprot_id") or lower.get("accession"))
        if rhea_col is None:
            raise ValueError(f"{path}: falta la columna RHEA_ID")
        if acc_col is None:
            if not fields:
                raise ValueError(f"{path}: tabla vacía sin columnas")
            acc_col = fields[-1]
        for row in reader:
            rhea = _norm_rhea(row.get(rhea_col))
            if rhea not in wanted_set:
                continue
            acc = _clean_acc(row.get(acc_col))
            if acc:
                out[rhea].add(acc)
    return {r: frozenset(v) for r, v in out.items()}


def _diamond_available() -> str | None:
    """Ruta del binario DIAMOND, o ``None``. No lo ejecuta."""
    return shutil.which("diamond")


def _run_diamond(query: Path, database: Path,
                 threads: int) -> tuple[DiamondHit, ...]:
    """Ejecuta DIAMOND y parsea el outfmt 6. Solo se llama si hay binario."""
    command = [
        "diamond", "blastp",
        "--query", str(query),
        "--db", str(database),
        "--outfmt", "6",
        "qseqid", "sseqid", "pident", "length", "qlen", "slen",
        "qstart", "qend", "sstart", "send", "evalue", "bitscore",
        "--max-target-seqs", "25",
        "--threads", str(int(threads)),
        "--quiet",
    ]
    try:
        proc = subprocess.run(
            command, capture_output=True, text=True, timeout=3600, check=False,
        )
    except FileNotFoundError as exc:
        raise RuntimeError("DIAMOND no está instalado") from exc
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError("DIAMOND agotó el tiempo (3600 s)") from exc
    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout or "DIAMOND falló").strip()
        raise RuntimeError(detail[-800:])

    hits: list[DiamondHit] = []
    for line in (proc.stdout or "").splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 12:
            continue
        (qseqid, sseqid, pident, length, qlen, _slen,
         _qstart, _qend, _sstart, _send, evalue, bitscore) = parts[:12]
        try:
            aln_len = int(length)
            query_len = int(qlen)
            ident = float(pident)
            evalue_f = float(evalue)
            bits = float(bitscore)
        except ValueError:
            continue
        acc = _clean_acc(sseqid)
        if not acc:
            continue
        coverage = min(1.0, aln_len / query_len) if query_len > 0 else 0.0
        hits.append(DiamondHit(
            query=qseqid,
            subject=sseqid,
            acc=acc,
            identity=ident,
            coverage=coverage,
            evalue=evalue_f,
            bitscore=bits,
        ))
    return tuple(hits)


# ---------------------------------------------------------------------------
# Evidencia y clasificación
# ---------------------------------------------------------------------------
def _gene_label(gene: Gene | None) -> str:
    if gene is None:
        return ""
    return gene.gene_id or gene.locus_tag


def _direct_candidate(
    step: TemplateStep,
    proteins: Mapping[str, Protein],
    links: Mapping[str, Gene],
    rhea_acc: Mapping[str, frozenset[str]],
) -> Candidate | None:
    """EC directa o accesión UniProt→Rhea. Sin homología inventada."""
    target_ecs = set(step.ecs)
    if target_ecs:
        for pid in sorted(proteins):
            protein = proteins[pid]
            gene = links.get(pid)
            ecs = set(protein.ecs)
            if gene is not None:
                ecs.update(gene.ecs)
            shared = sorted(ecs & target_ecs)
            if shared:
                source = "targets.tsv+proteins.faa"
                if gene is not None:
                    source = "targets.tsv+genes.tsv+proteins.faa"
                return Candidate(
                    rank=0,
                    status="complete",
                    gene=_gene_label(gene),
                    protein=pid,
                    identity="-",
                    coverage="-",
                    evidence=f"ec={shared[0]};method=direct_ec",
                    source=source,
                )

    for pid in sorted(proteins):
        protein = proteins[pid]
        gene = links.get(pid)
        acc = (gene.acc if gene is not None and gene.acc else protein.acc)
        if not acc:
            continue
        for rhea in step.rheas:
            if acc in rhea_acc.get(rhea, frozenset()):
                source = "targets.tsv+proteins.faa+rhea2uniprot_sprot.tsv"
                if gene is not None:
                    source = "targets.tsv+genes.tsv+rhea2uniprot_sprot.tsv"
                return Candidate(
                    rank=1,
                    status="complete",
                    gene=_gene_label(gene),
                    protein=pid,
                    identity="-",
                    coverage="-",
                    evidence=f"rhea={rhea};acc={acc};method=direct_rhea",
                    source=source,
                )
    return None


def _diamond_candidates(
    step: TemplateStep,
    hits_by_acc: Mapping[str, Sequence[DiamondHit]],
    rhea_acc: Mapping[str, frozenset[str]],
    proteins: Mapping[str, Protein],
    links: Mapping[str, Gene],
    min_identity: float,
    min_coverage: float,
) -> tuple[Candidate | None, Candidate | None]:
    """Devuelve (candidato que pasa umbrales, candidato débil)."""
    complete: Candidate | None = None
    weak: Candidate | None = None
    seen: set[tuple[str, str, str]] = set()

    for rhea in step.rheas:
        for acc in rhea_acc.get(rhea, frozenset()):
            for hit in hits_by_acc.get(acc, ()):
                key = (hit.query, hit.acc, rhea)
                if key in seen:
                    continue
                seen.add(key)
                if hit.query not in proteins:
                    continue
                gene = links.get(hit.query)
                evidence = (
                    f"diamond={hit.subject};acc={hit.acc};rhea={rhea};"
                    f"identity={hit.identity:.2f};coverage={hit.coverage:.4f};"
                    f"evalue={hit.evalue:.3g};bitscore={hit.bitscore:.3g};"
                    "method=homology"
                )
                passed = (hit.identity >= min_identity
                          and hit.coverage >= min_coverage)
                candidate = Candidate(
                    rank=2 if passed else 3,
                    status="complete" if passed else "partial",
                    gene=_gene_label(gene),
                    protein=hit.query,
                    identity=f"{hit.identity:.2f}",
                    coverage=f"{hit.coverage:.4f}",
                    evidence=(evidence if passed
                              else evidence + ";weak=below_threshold"),
                    source=("targets.tsv+proteins.faa+diamond/swissprot.dmnd"
                            "+rhea2uniprot_sprot.tsv"),
                    sort_key=(hit.identity, hit.coverage, hit.bitscore),
                )
                if passed:
                    if complete is None or candidate.sort_key > complete.sort_key:
                        complete = candidate
                elif weak is None or candidate.sort_key > weak.sort_key:
                    weak = candidate
    return complete, weak


def _pick_candidate(*candidates: Candidate | None) -> Candidate | None:
    present = [c for c in candidates if c is not None]
    if not present:
        return None
    return min(present, key=lambda c: (
        c.rank,
        tuple(-v for v in c.sort_key),
        c.protein,
    ))


def _base_row(step: TemplateStep, genome: str) -> dict[str, str]:
    return {
        "genome": genome,
        "pathway_id": step.map_id,
        "pathway": step.pathway,
        "target_id": step.target_id,
        "target": step.target,
        "priority": step.priority,
        "step_ec": ";".join(step.ecs),
        "step_rhea": ";".join(step.rheas),
        "candidate_gene": "",
        "candidate_protein": "",
        "identity": "",
        "coverage": "",
        "template_taxon": step.template_taxon,
        "status": "not_checked",
        "evidence": "",
        "source": "",
    }


def _row_from_candidate(step: TemplateStep, genome: str,
                        candidate: Candidate) -> dict[str, str]:
    row = _base_row(step, genome)
    row.update({
        "candidate_gene": candidate.gene,
        "candidate_protein": candidate.protein,
        "identity": candidate.identity,
        "coverage": candidate.coverage,
        "status": candidate.status,
        "evidence": candidate.evidence,
        "source": candidate.source,
    })
    return row


def _empty_row(step: TemplateStep, genome: str, status: str,
               evidence: str, source: str) -> dict[str, str]:
    if status not in _VALID_STATUSES:
        raise ValueError(f"estado no válido: {status}")
    row = _base_row(step, genome)
    row.update({"status": status, "evidence": evidence, "source": source})
    return row


def _route_status(counts: Mapping[str, int]) -> str:
    """Estado agregado de una ruta; ``partial`` nunca es funcional."""
    n_steps = int(counts.get("n_steps", 0))
    n_complete = int(counts.get("n_complete", 0))
    n_partial = int(counts.get("n_partial", 0))
    n_no_homolog = int(counts.get("n_no_homolog", 0))
    n_not_checked = int(counts.get("n_not_checked", 0))
    if n_steps and n_complete == n_steps:
        return "complete"
    if n_complete > 0 or n_partial > 0:
        return "partial"
    if n_no_homolog > 0 and n_not_checked == 0:
        return "no_homolog"
    return "not_checked"


def _summary_rows(rows: Sequence[Mapping[str, str]]) -> list[dict[str, Any]]:
    """Resumen por ruta. ``coverage_fraction`` solo cuenta pasos completos."""
    groups: dict[tuple[str, str], list[Mapping[str, str]]] = {}
    for row in rows:
        key = (row.get("pathway_id", ""), row.get("pathway", ""))
        groups.setdefault(key, []).append(row)

    summary: list[dict[str, Any]] = []
    for (pathway_id, pathway), group in sorted(groups.items(),
                                               key=lambda kv: (kv[0][0], kv[0][1])):
        n_steps = len(group)
        statuses = [r.get("status", "") for r in group]
        n_complete = statuses.count("complete")
        n_partial = statuses.count("partial")
        n_no_homolog = statuses.count("no_homolog")
        n_not_checked = statuses.count("not_checked")
        n_missing = n_steps - n_complete - n_partial
        counts = {
            "n_steps": n_steps,
            "n_complete": n_complete,
            "n_partial": n_partial,
            "n_no_homolog": n_no_homolog,
            "n_not_checked": n_not_checked,
        }
        summary.append({
            "genome": group[0].get("genome", ""),
            "pathway_id": pathway_id,
            "pathway": pathway,
            "n_steps": n_steps,
            "n_complete": n_complete,
            "n_partial": n_partial,
            "n_missing": n_missing,
            "coverage_fraction": round(n_complete / n_steps, 4) if n_steps else 0.0,
            "status": _route_status(counts),
            "n_no_homolog": n_no_homolog,
            "n_not_checked": n_not_checked,
        })
    return summary


# ---------------------------------------------------------------------------
# Rutas de entrada/salida
# ---------------------------------------------------------------------------
def _targets_path(data_root: Path) -> Path:
    return data_root / "metabolism" / "targets" / "targets.tsv"


def _proteome_path(data_root: Path, genome: str) -> Path:
    return data_root / "annotations_ab_initio" / genome / "proteins.faa"


def _genes_path(data_root: Path, genome: str) -> Path:
    return data_root / "regulation" / genome / "genes.tsv"


def _diamond_db_path(data_root: Path) -> Path:
    return data_root / "db" / "swissprot.dmnd"


def _safe_genome(genome: Any) -> str:
    value = _text(genome)
    if not value or value in {".", ".."}:
        raise ValueError("Nombre de genoma vacío.")
    if Path(value).name != value or "/" in value or "\\" in value:
        raise ValueError(f"Nombre de genoma no válido: {value!r}")
    return value


def _available_genomes(data_root: Path) -> list[str]:
    base = data_root / "annotations_ab_initio"
    if not base.is_dir():
        return []
    return sorted(p.parent.name for p in base.glob("*/proteins.faa") if p.is_file())


def _select_genome(data_root: Path, genome: Any) -> str:
    if _text(genome):
        gid = _safe_genome(genome)
        if not _proteome_path(data_root, gid).exists():
            raise ValueError(
                f"No hay proteoma para {gid} en annotations_ab_initio.")
        return gid
    available = _available_genomes(data_root)
    if len(available) == 1:
        return available[0]
    if not available:
        raise ValueError("No hay proteomas en data/annotations_ab_initio.")
    raise ValueError(
        f"Selecciona un genoma: hay {len(available)} proteomas disponibles.")


def _write_tsv(path: Path, columns: Sequence[str],
               rows: Sequence[Mapping[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({c: row.get(c, "") for c in columns})


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def _status(data_root: Path) -> ModuleStatus:
    """Comprueba plantillas y al menos un proteoma. DIAMOND es opcional."""
    root = Path(data_root)
    targets = _targets_path(root)
    proteomes = _available_genomes(root)
    reasons: list[str] = []
    if not targets.exists():
        reasons.append(
            "Falta data/metabolism/targets/targets.tsv (plantillas curadas).")
    if not proteomes:
        reasons.append(
            "Falta data/annotations_ab_initio/<genoma>/proteins.faa.")
    diamond = _diamond_available()
    rhea_map = _find_rhea_map(root)
    swissprot = _diamond_db_path(root)
    detail = {
        "targets": str(targets),
        "n_proteomes": len(proteomes),
        "diamond": diamond or "",
        "swissprot_db": swissprot.exists(),
        "rhea_map": str(rhea_map) if rhea_map is not None else "",
    }
    if reasons:
        return ModuleStatus(False, tuple(reasons), detail)
    return ModuleStatus(True, detail=detail)


@credit("SRC:kegg", "SRC:rhea", "SRC:uniprot", role="rutas y anotación")
@credit("SRC:diamond", "SRC:ncbi", role="homología y genomas")
def _run(ctx: RunContext, genome: Any = None) -> ModuleResult:
    """Reconstruye las rutas curadas de un genoma."""
    config = dict(ctx.config or {})
    try:
        min_identity = float(config.get("min_identity", 30.0))
        min_coverage = float(config.get("min_coverage", 0.7))
        threads = int(config.get("threads", 4))
        max_steps = int(config.get("max_steps", 0) or 0)
        require_template = bool(config.get("require_template", True))
    except (TypeError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False,
                            error=f"Opciones no válidas: {exc}")
    if not 0.0 <= min_identity <= 100.0:
        return ModuleResult(MODULE_ID, False,
                            error="min_identity debe estar entre 0 y 100.")
    if not 0.0 <= min_coverage <= 1.0:
        return ModuleResult(MODULE_ID, False,
                            error="min_coverage debe estar entre 0 y 1.")
    if threads < 1:
        return ModuleResult(MODULE_ID, False, error="threads debe ser >= 1.")
    if max_steps < 0:
        return ModuleResult(MODULE_ID, False, error="max_steps debe ser >= 0.")

    root = Path(ctx.data_root)
    targets_path = _targets_path(root)
    if not targets_path.exists():
        return ModuleResult(
            MODULE_ID, False,
            error="Falta data/metabolism/targets/targets.tsv.")

    try:
        genome_id = _select_genome(root, genome)
    except ValueError as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))

    proteome_path = _proteome_path(root, genome_id)
    try:
        all_steps = _load_templates(targets_path)
    except (OSError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))

    warnings: list[str] = []
    ignored = [s for s in all_steps if s.priority not in _PRIORITIES]
    steps = [s for s in all_steps if s.priority in _PRIORITIES]
    if ignored:
        warnings.append(
            f"Se ignoraron {len(ignored)} pasos con prioridad fuera de P1/P2/P3.")
    if not steps:
        if require_template:
            return ModuleResult(
                MODULE_ID, False,
                error=(f"No hay plantillas P1/P2/P3 en {targets_path}. "
                       "No se inventan pasos."),
            )
        warnings.append("No hay plantillas: salida vacía (require_template=false).")

    steps = sorted(steps, key=lambda s: (
        0 if s.priority == "P1" else 1 if s.priority == "P2" else 2,
        s.map_id, s.order,
    ))
    if max_steps and len(steps) > max_steps:
        warnings.append(f"max_steps={max_steps}: se truncaron "
                        f"{len(steps) - max_steps} pasos.")
        steps = steps[:max_steps]

    try:
        proteins = _load_proteome(proteome_path)
    except OSError as exc:
        return ModuleResult(MODULE_ID, False,
                            error=f"No se pudo leer el proteoma: {exc}")
    if not proteins:
        return ModuleResult(MODULE_ID, False,
                            error=f"El proteoma está vacío: {proteome_path}")

    genes_path = _genes_path(root, genome_id)
    try:
        genes = _load_genes(genes_path) if genes_path.exists() else ()
    except OSError as exc:
        warnings.append(f"No se pudo leer genes.tsv: {exc}")
        genes = ()
    links = _index_genes(proteins, genes)

    rhea_path = _find_rhea_map(root)
    wanted_rheas = {r for step in steps for r in step.rheas}
    rhea_acc: dict[str, frozenset[str]] = {}
    if rhea_path is not None and wanted_rheas:
        try:
            rhea_acc = _load_rhea_map(rhea_path, wanted_rheas)
        except (OSError, ValueError) as exc:
            warnings.append(f"No se pudo leer el mapa Rhea: {exc}")
            rhea_path = None

    direct: list[Candidate | None] = [
        _direct_candidate(step, proteins, links, rhea_acc) for step in steps
    ]
    unresolved = [
        step for step, candidate in zip(steps, direct) if candidate is None
    ]
    needed = [
        step for step in unresolved
        if any(rhea_acc.get(rhea) for rhea in step.rheas)
    ]

    diamond_status = "not_needed"
    diamond_error = ""
    hits_by_acc: dict[str, list[DiamondHit]] = {}
    if needed:
        binary = _diamond_available()
        db_path = _diamond_db_path(root)
        if binary is None:
            diamond_status = "unavailable_binary"
        elif not db_path.exists():
            diamond_status = "unavailable_db"
        elif rhea_path is None:
            diamond_status = "unavailable_rhea_map"
        else:
            try:
                ctx.log(f"[{MODULE_ID}] DIAMOND: {proteome_path} → {db_path}")
                hits = _run_diamond(proteome_path, db_path, threads)
                for hit in hits:
                    hits_by_acc.setdefault(hit.acc, []).append(hit)
                diamond_status = "ran"
            except Exception as exc:  # noqa: BLE001 - se reporta al usuario
                diamond_status = "failed"
                diamond_error = str(exc)
                warnings.append(f"DIAMOND falló; no se usa homología: {exc}")

    base_source = "targets.tsv+proteins.faa"
    if rhea_path is not None:
        base_source += "+rhea2uniprot_sprot.tsv"

    rows: list[dict[str, str]] = []
    for step, direct_candidate in zip(steps, direct):
        if direct_candidate is not None:
            rows.append(_row_from_candidate(step, genome_id, direct_candidate))
            continue

        searchable = [r for r in step.rheas if rhea_acc.get(r)]
        if not step.rheas:
            rows.append(_empty_row(
                step, genome_id, "not_checked",
                "no_rhea_for_step;diamond=not_applicable", base_source))
            continue
        if not searchable:
            rows.append(_empty_row(
                step, genome_id, "not_checked",
                "no_reference_for_rhea=" + ",".join(step.rheas),
                base_source + ("+rhea2uniprot_sprot.tsv"
                               if rhea_path is not None else "")))
            continue
        if diamond_status != "ran":
            rows.append(_empty_row(
                step, genome_id, "not_checked",
                f"diamond={diamond_status}", base_source))
            continue

        strong, weak = _diamond_candidates(
            step, hits_by_acc, rhea_acc, proteins, links,
            min_identity=min_identity, min_coverage=min_coverage,
        )
        chosen = _pick_candidate(strong, weak)
        if chosen is not None:
            rows.append(_row_from_candidate(step, genome_id, chosen))
            continue

        unsearchable = [r for r in step.rheas if not rhea_acc.get(r)]
        if unsearchable:
            rows.append(_empty_row(
                step, genome_id, "not_checked",
                "reference_gap=" + ",".join(unsearchable) + ";diamond=no_hit",
                base_source + "+diamond/swissprot.dmnd"))
        else:
            rows.append(_empty_row(
                step, genome_id, "no_homolog", "diamond=no_hit",
                base_source + "+diamond/swissprot.dmnd"))

    summary_rows = _summary_rows(rows)
    overall_counts = {
        "n_steps": len(rows),
        "n_complete": sum(1 for r in rows if r["status"] == "complete"),
        "n_partial": sum(1 for r in rows if r["status"] == "partial"),
        "n_no_homolog": sum(1 for r in rows if r["status"] == "no_homolog"),
        "n_not_checked": sum(1 for r in rows if r["status"] == "not_checked"),
    }
    overall_counts["n_missing"] = (overall_counts["n_steps"]
                                   - overall_counts["n_complete"]
                                   - overall_counts["n_partial"])
    overall_counts["n_pathways"] = len(summary_rows)
    overall_counts["coverage_fraction"] = (
        round(overall_counts["n_complete"] / overall_counts["n_steps"], 4)
        if overall_counts["n_steps"] else 0.0
    )
    overall_counts["status"] = _route_status(overall_counts)

    out_dir = Path(ctx.out_root) / MODULE_ID / genome_id
    steps_path = out_dir / "curated_pathways.tsv"
    summary_path = out_dir / "pathway_summary.tsv"
    manifest_path = out_dir / "run.json"
    _write_tsv(steps_path, OUTPUT_COLUMNS, rows)
    _write_tsv(summary_path, SUMMARY_COLUMNS, summary_rows)

    manifest = {
        "module": MODULE_ID,
        "genome": genome_id,
        "inputs": {
            "templates": str(targets_path),
            "proteome": str(proteome_path),
            "genes": str(genes_path) if genes_path.exists() else "",
            "rhea_map": str(rhea_path) if rhea_path is not None else "",
            "diamond_db": str(_diamond_db_path(root)),
        },
        "parameters": {
            "min_identity": min_identity,
            "min_coverage": min_coverage,
            "require_template": require_template,
            "max_steps": max_steps,
            "threads": threads,
        },
        "diamond": {
            "status": diamond_status,
            "binary": _diamond_available() or "",
            "error": diamond_error,
        },
        "counts": overall_counts,
        "rules": list(RULES),
    }
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")

    if not genes_path.exists():
        warnings.append(
            "Sin genes.tsv: no se usan EC de genes ni accesiones UniProt; "
            "solo cabeceras FASTA y homología.")
    if diamond_status == "unavailable_binary" and unresolved:
        warnings.append(
            "DIAMOND no está instalado: los pasos sin evidencia directa quedan "
            "not_checked, no no_homolog.")
    if diamond_status == "unavailable_db" and unresolved:
        warnings.append(
            "Falta data/db/swissprot.dmnd: homología no comprobada.")
    if diamond_status == "unavailable_rhea_map" and unresolved:
        warnings.append(
            "Falta el mapa Rhea→UniProt: homología no transferible.")
    if any(r["template_taxon"] == "taxon_not_annotated" for r in rows):
        warnings.append(
            "targets.tsv no declara taxón de plantilla; se usa "
            "taxon_not_annotated en lugar de inventar una procedencia.")
    warnings.extend(RULES)

    ctx.log(
        f"[{MODULE_ID}] {genome_id}: {overall_counts['n_complete']}/"
        f"{overall_counts['n_steps']} pasos completos; "
        f"estado={overall_counts['status']}")

    return ModuleResult(
        MODULE_ID,
        True,
        outputs={
            "steps": steps_path,
            "pathways": summary_path,
            "run": manifest_path,
            # Alias estables para consumidores del DAG/GUI.
            "tsv": steps_path,
            "summary": summary_path,
            "curated_pathways": steps_path,
        },
        metrics=overall_counts,
        warnings=list(dict.fromkeys(warnings)),
    )


def _selftest() -> str:
    """Autoprueba rápida, sin red, sin datos del proyecto y sin DIAMOND."""
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        templates = root / "targets.tsv"
        templates.write_text(
            "target_id\tmap_id\tpathway\ttarget\ttier\tpriority\trhea\tec\n"
            "mapX::x\tmapX\tRuta X\tx\tcore\tP1\t16793\t1.1.1.1\n",
            encoding="utf-8",
        )
        proteome = root / "proteins.faa"
        proteome.write_text(">p1 [EC:1.1.1.1]\nMKV\n", encoding="utf-8")
        genes = root / "genes.tsv"
        genes.write_text(
            "gene_id\tec\tacc\n"
            "p1\t1.1.1.1\tP12345\n",
            encoding="utf-8",
        )
        steps = _load_templates(templates)
        assert len(steps) == 1
        assert steps[0].rheas == ("RHEA:16793",)
        proteins = _load_proteome(proteome)
        linked = _index_genes(proteins, _load_genes(genes))
        candidate = _direct_candidate(steps[0], proteins, linked, {})
        assert candidate is not None
        assert candidate.status == "complete"
        assert "ec=1.1.1.1" in candidate.evidence
        row = _row_from_candidate(steps[0], "g", candidate)
        summary = _summary_rows([row])
        assert summary[0]["coverage_fraction"] == 1.0
        assert summary[0]["status"] == "complete"
        assert _norm_rhea("16793") == "RHEA:16793"
        assert _clean_acc("sp|P12345|NAME") == "P12345"
    return ("plantillas, FASTA, genes.tsv, EC directo, Rhea y resumen OK "
            "(sin DIAMOND ni red)")


MODULE = Module(
    id=MODULE_ID,
    name="Rutas curadas por especie",
    summary="Reconstruye pasos de rutas P1/P2/P3 con plantillas curadas, "
            "EC/Rhea y homología opcional; no rellena brechas ni copia K-12.",
    order=92,
    category="metabolismo",
    scope="catalog_species",
    modes=('species',),
    version="0.1.0",
    consumes=("proteins", "target_catalog"),
    produces=("curated_pathways",),
    options=(
        Option("min_identity", "Identidad mínima (%)", "float", 30.0,
               min=0.0, max=100.0, step=1.0,
               help="Umbral de identidad para aceptar un hit DIAMOND."),
        Option("min_coverage", "Cobertura mínima", "float", 0.70,
               min=0.0, max=1.0, step=0.05,
               help="Fracción de la proteína consultada cubierta por el hit."),
        Option("require_template", "Exigir plantilla curada", "bool", True,
               help="Sin plantillas P1/P2/P3 no se inventan pasos."),
        Option("max_steps", "Máximo de pasos (0 = todos)", "int", 0,
               min=0, max=10000,
               help="Limita pasos para pruebas; el resumen refleja el subconjunto."),
        Option("threads", "Hilos DIAMOND", "int", 4, min=1, max=64, step=1,
               help="Solo se usa si DIAMOND está disponible."),
    ),
    docs="modules/curated_pathways/README.md",
    input_kind="genome",
    run_label="Reconstruir rutas curadas",
    deliverable="curated_pathways",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "~10–60 s por genoma; más si DIAMOND corre",
)
