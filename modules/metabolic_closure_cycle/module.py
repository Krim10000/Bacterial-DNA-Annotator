"""Ciclo de cierre metabólico: vacíos, proteínas candidatas y prioridades.

Este módulo **no cierra** una ruta metabólica. Ordena el trabajo de cierre en
tres etapas explícitas, usando lo que ya existe en el proyecto:

1. **Red y vacíos** — lee la auditoría de completitud metabólica (rutas KEGG,
   Rhea/EC, red anotada del genoma, medio y transporte). Distingue los huecos
   que son dependencia del medio/transporte/anotación de los que sí apuntan a
   una proteína que falta.
2. **Evidencia y proteínas** — cruza cada hueco con las proteínas no descritas
   ya priorizadas por la auditoría y con el catálogo de funciones/estructuras.
   Opcionalmente pliega candidatas con ESMFold local y las caracteriza con el
   catálogo y las herramientas locales; repite la evaluación tras cada ronda.
3. **Recomendación** — si quedan huecos, dice qué enzimas faltan, qué proteínas
   candidatas hay, su tamaño, la sospecha y si conviene o no plegarlas en local
   (por tamaño o por falta de instalación). Nunca declara un cierre
   experimental.

Vocabulario importante:

- ``asociada`` / ``prioritaria``: la proteína candidata merece revisión.
- ``plegada`` / ``analizada``: existe estructura local o evidencia de catálogo.
- ``cerrada``: **no se usa**. Haría falta un experimento de actividad,
  complementación o transporte medido.

Entradas principales (salidas de ``metabolic_completeness_audit``)::

    out/metabolic_completeness_audit/<genoma>/pathway_completeness.tsv
    out/metabolic_completeness_audit/<genoma>/missing_enzyme_candidates.tsv
    out/metabolic_completeness_audit/<genoma>/review_priority.tsv

Opcionales: ``autopoiesis_audit/<genoma>/autopoiesis_summary.tsv``,
``data/regulation/<genoma>/proteins.faa``, catálogo de funciones en
``out_fl/function_catalog/analysis_registry.json`` y longitudes de referencia
de ``data/metabolism/targets/refs.tsv`` + ``data/db/uniprot_sprot.fasta``.
"""
from __future__ import annotations

import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "metabolic_closure_cycle"
VERSION = "0.1.0"
AUDIT_MODULE = "metabolic_completeness_audit"

OUTPUT_GAPS = "closure_gaps.tsv"
OUTPUT_CANDIDATES = "closure_candidates.tsv"
OUTPUT_RECOMMENDATIONS = "closure_recommendations.tsv"
OUTPUT_FOLD_CHANGES = "closure_fold_changes.tsv"
OUTPUT_SUMMARY = "summary.json"
OUTPUT_REPORT = "closure_report.md"

GAP_COLUMNS: tuple[str, ...] = (
    "genome", "pathway_id", "pathway_name", "step", "reaction_id", "ec",
    "missing", "gap_type", "explanation", "requires_protein",
    "stage1_status", "n_candidates", "best_candidate", "best_suspicion",
    "best_length", "foldable_local", "reference_accession",
    "reference_length", "stage3_recommendation", "status",
)
CANDIDATE_COLUMNS: tuple[str, ...] = (
    "genome", "pathway_id", "step", "ec", "candidate_protein",
    "candidate_gene", "candidate_kind", "claim_level", "suspicion",
    "sequence_length", "strong_channels", "weak_channels",
    "evidence_channels", "analyzed", "folded", "fold_status",
    "function_match", "function_product", "function_accession",
    "foldable_local", "fold_reason", "n_pockets", "pocket_top_rank",
    "pocket_top_score",
)
RECOMMENDATION_COLUMNS: tuple[str, ...] = (
    "genome", "pathway_id", "pathway_name", "step", "ec", "missing_enzyme",
    "missing", "reference_accession", "reference_length",
    "candidate_protein", "candidate_gene", "candidate_length",
    "suspicion", "foldable_local", "fold_reason", "recommendation",
    "status",
)
FOLD_CHANGE_COLUMNS: tuple[str, ...] = (
    "genome", "round", "pathway_id", "step", "ec", "candidate_protein",
    "length", "before_color", "after_color", "change", "folded",
    "fold_status", "function_match", "function_product",
    "function_accession", "n_pockets", "pocket_top_score",
    "pocket_top_rank", "evidence",
)

#: Explicaciones de un vacío. La clave es el ``gap_type`` de la auditoría.
GAP_EXPLANATIONS: dict[str, str] = {
    "present": (
        "El paso ya está en la red anotada (gen/proteína); no es un vacío de "
        "proteína."),
    "enzyme_present": (
        "La anotación enzimática existe aunque el mapeo reacción→gen no sea "
        "perfecto; revisar el mapeo, no buscar una enzima nueva."),
    "missing_annotation": (
        "Hay EC anotada pero la reacción no está en el grafo: es un hueco de "
        "mapeo/anotación, no una prueba de enzima ausente."),
    "missing_transport": (
        "Paso de transporte o metabolito transportable: puede depender del "
        "medio; no es necesariamente una enzima que falte."),
    "environment_supplied": (
        "El producto puede venir del medio declarado: dependencia del entorno, "
        "no una enzima ausente."),
    "auxotrophy_candidate": (
        "Hipótesis de auxotrofía: la ruta depende de un compuesto externo; el "
        "medio y la condición son parte de la explicación."),
    "known_exception": (
        "Excepción curada de la ruta; no se trata como enzima ausente."),
    "missing_enzyme": (
        "Sin evidencia en la red anotada ni explicación por medio/transporte: "
        "candidato a proteína no caracterizada, no una ausencia demostrada."),
    "unknown": (
        "No se pudo comprobar (falta una tabla, Rhea sin mapear o ruta "
        "ambigua); no se convierte en una enzima ausente."),
}

PROTEIN_GAP_KINDS = frozenset({"missing_enzyme", "missing_annotation", "unknown"})
EXPLAINED_KINDS = frozenset({
    "present", "enzyme_present", "missing_transport", "environment_supplied",
    "auxotrophy_candidate", "known_exception",
})
SUSPICION_RANK = {"fuerte": 0, "moderada": 1, "débil": 2, "descartada": 3}
CLAIM_WEIGHT = {"candidate": 3, "weak_candidate": 2, "no_candidate": 0}

#: Canales que la auditoría considera fuertes (``strict``).
STRONG_CHANNEL_NAMES = frozenset({
    "domains", "homology", "structural_match", "partial_ec",
})
#: Canales de contexto; no son suficiente para prioridad alta por sí solos.
WEAK_CHANNEL_NAMES = frozenset({
    "sequence_length", "composition", "synteny", "operon_context", "pocket",
    "ligand", "sequence",
})

FOLD_MIN_DEFAULT = 50
FOLD_MAX_DEFAULT = 400


# ---------------------------------------------------------------------------
# Utilidades de tablas
# ---------------------------------------------------------------------------
def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    try:
        with path.open(encoding="utf-8", errors="replace", newline="") as fh:
            return [{str(k or "").strip(): str(v or "").strip()
                     for k, v in row.items()}
                    for row in csv.DictReader(fh, delimiter="\t")]
    except (OSError, csv.Error):
        return []


def _text(value: Any) -> str:
    return " ".join(str(value or "").split())


def _int(value: Any, default: int | None = None) -> int | None:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return default


def _sort_tsv_rows(rows: Iterable[Mapping[str, Any]],
                   columns: Sequence[str]) -> list[dict[str, str]]:
    return [{column: _text(row.get(column)) for column in columns}
            for row in rows]


def _write_tsv(path: Path, columns: Sequence[str],
               rows: Iterable[Mapping[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: _text(row.get(column))
                             for column in columns})


def _find_input(data_root: Path, out_root: Path, *parts: str) -> Path | None:
    """Busca una entrada en ``out_root`` y, si no, en el ``out/`` del proyecto."""
    candidates = [Path(out_root).joinpath(*parts),
                  Path(data_root).parent.joinpath("out", *parts)]
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return None


def _safe_genome(genome: str) -> str:
    value = str(genome or "").strip()
    if not value or len(value) > 128 or "/" in value or "\\" in value \
            or value in {".", ".."}:
        raise ValueError(f"genoma inválido: {genome!r}")
    return value


# ---------------------------------------------------------------------------
# Configuración
# ---------------------------------------------------------------------------
OPTION_DEFAULTS: dict[str, Any] = {
    "include_environment": True,
    "max_gaps": 500,
    "max_candidates_per_gap": 5,
    "allow_fold": False,
    "fold_rounds": 2,
    "max_fold": 10,
    "analyze_folded": True,
    "analyze_pockets": True,
    "use_reference_lengths": True,
    "max_report_recommendations": 80,
    "include_autopoiesis": True,
}


def _strict_bool(key: str, value: Any) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)) and value in (0, 1):
        return bool(value)
    if isinstance(value, str):
        text = value.strip().casefold()
        if text in {"true", "1", "yes", "si", "sí"}:
            return True
        if text in {"false", "0", "no"}:
            return False
    raise ValueError(f"{key} debe ser booleano (true/false)")


def _read_options(config: Mapping[str, Any] | None) -> dict[str, Any]:
    raw = dict(config or {})
    unknown = sorted(set(raw) - set(OPTION_DEFAULTS))
    if unknown:
        raise ValueError(f"opciones desconocidas: {unknown}")
    cfg = dict(OPTION_DEFAULTS)
    for key, default in OPTION_DEFAULTS.items():
        if key not in raw or raw[key] is None:
            continue
        value = raw[key]
        if isinstance(default, bool):
            cfg[key] = _strict_bool(key, value)
        elif isinstance(default, int):
            try:
                cfg[key] = int(value)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{key} debe ser un entero") from exc
        else:
            cfg[key] = value
    for key, minimum, maximum in (
        ("max_gaps", 0, 100000),
        ("max_candidates_per_gap", 1, 50),
        ("fold_rounds", 0, 3),
        ("max_fold", 0, 100),
        ("max_report_recommendations", 1, 500),
    ):
        if not minimum <= cfg[key] <= maximum:
            raise ValueError(f"{key} debe estar entre {minimum} y {maximum}")
    return cfg


# ---------------------------------------------------------------------------
# Entradas: auditoría, proteínas, catálogo y longitudes de referencia
# ---------------------------------------------------------------------------
def _load_fasta(path: Path) -> dict[str, str]:
    sequences: dict[str, str] = {}
    name = ""
    chunks: list[str] = []
    try:
        if path.suffix == ".gz":
            fh = gzip.open(path, "rt", encoding="utf-8", errors="replace")
        else:
            fh = path.open(encoding="utf-8", errors="replace")
    except OSError:
        return {}
    with fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(";"):
                continue
            if line.startswith(">"):
                if name and chunks:
                    sequences[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append("".join(char for char in line if char.isalpha()))
    if name and chunks:
        sequences[name] = "".join(chunks)
    return sequences


def _load_protein_sequences(data_root: Path,
                            genome: str) -> tuple[Path | None,
                                                  dict[str, str]]:
    """Busca proteínas en la ubicación de especie o en anotaciones del catálogo.

    Los genomas del catálogo suelen tener ``data/annotations/<g>.faa.gz`` en
    lugar de ``data/regulation/<g>/proteins.faa``. Sin esta reserva, la etapa 2
    no podría plegar candidatas aunque la secuencia exista.
    """
    candidates = [
        data_root / "regulation" / genome / "proteins.faa",
        data_root / "annotations" / f"{genome}.faa.gz",
        data_root / "annotations" / f"{genome}.faa",
        data_root / "annotations_ab_initio" / genome / "proteins.faa",
    ]
    for path in candidates:
        if not path.is_file():
            continue
        sequences = _load_fasta(path)
        if sequences:
            return path, sequences
    return None, {}


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open(encoding="utf-8", errors="replace")


def _load_sequence_aliases(data_root: Path, genome: str,
                           sequences: Mapping[str, str]) -> dict[str, str]:
    """Mapea ``gene_id`` de la auditoría a la proteína real del FASTA.

    En genomas del catálogo, la auditoría usa ``gene_id`` (p. ej.
    ``contig__contig_1203``) mientras que el FASTA anotado usa accesiones
    ``WP_...``. Sin este puente, la etapa 2 no encuentra secuencias aunque
    existan. Se mapea por coordenadas del GFF y por ``locus_tag``/``acc`` de
    ``genes.tsv``; nunca se inventa una secuencia.
    """
    aliases: dict[str, str] = {}
    gff_paths = [
        data_root / "annotations" / f"{genome}.gff.gz",
        data_root / "annotations" / f"{genome}.gff3",
        data_root / "annotations" / f"{genome}.gff",
        data_root / "annotations_ab_initio" / genome / "annotation.gff3",
    ]
    by_coord: dict[tuple[str, str], str] = {}
    by_tag: dict[str, str] = {}
    for path in gff_paths:
        if not path.is_file():
            continue
        try:
            with _open_text(path) as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) < 9 or cols[2] != "CDS":
                        continue
                    attrs = cols[8]
                    match = re.search(r"(?:^|;)protein_id=([^;]+)", attrs)
                    if match is None:
                        continue
                    protein = match.group(1).strip()
                    if protein not in sequences:
                        continue
                    by_coord[(cols[0], cols[3])] = protein
                    tag = re.search(r"(?:^|;)locus_tag=([^;]+)", attrs)
                    if tag:
                        by_tag[tag.group(1).strip()] = protein
        except OSError:
            continue
        if by_coord:
            break
    genes = data_root / "regulation" / genome / "genes.tsv"
    if not genes.is_file():
        return aliases
    try:
        with genes.open(encoding="utf-8", errors="replace", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                gene_id = _text(row.get("gene_id"))
                if not gene_id or gene_id in sequences:
                    continue
                contig = _text(row.get("contig"))
                start = _text(row.get("start"))
                protein = by_coord.get((contig, start))
                if protein is None:
                    protein = by_tag.get(_text(row.get("locus_tag")))
                if protein is None:
                    acc = _text(row.get("acc"))
                    if acc in sequences:
                        protein = acc
                if protein and protein in sequences:
                    aliases[gene_id] = sequences[protein]
    except OSError:
        return aliases
    return aliases


def _load_analysis_registry(data_root: Path, out_root: Path
                            ) -> dict[tuple[str, str], dict[str, Any]]:
    """Registro de análisis de función ya hechos (catálogo primero)."""
    candidates = [
        Path(out_root) / "function_catalog" / "analysis_registry.json",
        Path(data_root) / ".." / "out" / "function_catalog" /
        "analysis_registry.json",
        Path(data_root) / ".." / "out_fl" / "function_catalog" /
        "analysis_registry.json",
        Path(data_root) / ".." / "out_fl" / "function_catalog" /
        "analysis_registry.json",
    ]
    for path in candidates:
        if not path.is_file():
            continue
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if not isinstance(payload, dict):
            continue
        registry: dict[tuple[str, str], dict[str, Any]] = {}
        for record in payload.values():
            if not isinstance(record, dict):
                continue
            genome = _text(record.get("genome"))
            protein = _text(record.get("protein_id"))
            if protein:
                registry[(genome, protein)] = record
            if protein:
                registry.setdefault(("", protein), record)
        return registry
    return {}


def _load_autopoiesis(data_root: Path, out_root: Path,
                      genome: str) -> list[dict[str, str]]:
    path = _find_input(data_root, out_root, "autopoiesis_audit", genome,
                       "autopoiesis_summary.tsv")
    if path is None:
        return []
    return _read_tsv(path)


def _load_reference_data(data_root: Path,
                         needed: set[str]) -> tuple[dict[str, str],
                                                    dict[str, int]]:
    """Accesión de referencia por Rhea y longitud de esa accesión.

    Solo se leen las Rhea necesarias; el FASTA de UniProt se recorre una vez.
    Si falta el FASTA, se devuelven accesiones sin longitud (no se inventa).
    """
    accession_by_rhea: dict[str, str] = {}
    refs = data_root / "metabolism" / "targets" / "refs.tsv"
    if refs.is_file():
        for row in _read_tsv(refs):
            rhea = _text(row.get("rhea"))
            acc = _text(row.get("acc"))
            if rhea and acc and rhea in needed:
                accession_by_rhea.setdefault(rhea, acc)
    lengths: dict[str, int] = {}
    fasta = data_root / "db" / "uniprot_sprot.fasta"
    wanted = set(accession_by_rhea.values())
    if not wanted or not fasta.is_file():
        return accession_by_rhea, lengths
    name = ""
    length = 0
    try:
        fh = fasta.open(encoding="utf-8", errors="replace")
    except OSError:
        return accession_by_rhea, lengths
    with fh:
        for line in fh:
            if line.startswith(">"):
                if name in wanted:
                    lengths[name] = length
                parts = line[1:].split("|")
                name = parts[1] if len(parts) >= 2 else line[1:].split()[0]
                length = 0
            elif line.strip():
                length += len(line.strip())
    if name in wanted:
        lengths[name] = length
    return accession_by_rhea, lengths


def _parse_channels(text: str) -> tuple[list[str], list[str]]:
    strong: list[str] = []
    weak: list[str] = []
    for item in str(text or "").split(";"):
        key = item.split("=", 1)[0].strip()
        if not key:
            continue
        if key in STRONG_CHANNEL_NAMES:
            strong.append(key)
        elif key in WEAK_CHANNEL_NAMES:
            weak.append(key)
        elif key in {"partial_ec", "structural_match"}:
            strong.append(key)
    return sorted(set(strong)), sorted(set(weak))


@dataclass
class Candidate:
    protein: str
    gene: str = ""
    kind: str = ""
    claim: str = ""
    suspicion: str = "descartada"
    sequence_length: int | None = None
    strong_channels: list[str] = field(default_factory=list)
    weak_channels: list[str] = field(default_factory=list)
    evidence_channels: str = ""
    score: float = 0.0
    analyzed: bool = False
    folded: bool = False
    fold_status: str = ""
    function_match: str = ""
    function_product: str = ""
    function_accession: str = ""
    analyzed_product: str = ""
    n_pockets: int = 0
    pocket_top_rank: int | None = None
    pocket_top_score: float | None = None
    pocket_top_residues: str = ""


@dataclass
class Gap:
    pathway_id: str
    pathway_name: str
    step: str
    reaction_id: str
    ec: str
    missing: str
    gap_type: str
    status: str
    explanation: str
    candidates: list[Candidate] = field(default_factory=list)
    stage1_status: str = ""
    reference_accession: str = ""
    reference_length: int | None = None
    best: Candidate | None = None
    recommendation: str = ""
    fold_reason: str = ""


def _candidate_kind(row: Mapping[str, str], review: Mapping[str, str]) -> str:
    kind = _text(review.get("candidate_kind"))
    if kind:
        return kind
    channels = _text(row.get("evidence_channels") or review.get("weak_channels"))
    if "partial_ec" in channels or _text(row.get("claim_level")) == "candidate":
        return "parcialmente_descrita"
    return "no_descrita"


def _suspicion(claim: str, strong: Sequence[str], weak: Sequence[str],
               kind: str) -> str:
    if claim == "candidate":
        return "fuerte"
    if claim == "weak_candidate":
        if strong:
            return "moderada"
        if len(weak) >= 2 or kind == "no_descrita":
            return "débil"
        return "débil"
    return "descartada"


def _build_candidates(data_root: Path, out_root: Path, genome: str,
                      proteins: Mapping[str, str],
                      analyses: Mapping[tuple[str, str], dict[str, Any]],
                      cfg: Mapping[str, Any]
                      ) -> dict[tuple[str, str], list[Candidate]]:
    audit_dir = _find_input(data_root, out_root, AUDIT_MODULE, genome,
                            "pathway_completeness.tsv")
    if audit_dir is None:
        return {}
    audit_dir = audit_dir.parent
    rows = _read_tsv(audit_dir / "missing_enzyme_candidates.tsv")
    review_rows = _read_tsv(audit_dir / "review_priority.tsv")
    review_index: dict[tuple[str, str, str], dict[str, str]] = {}
    for row in review_rows:
        key = (_text(row.get("pathway_id")), _text(row.get("step")),
               _text(row.get("candidate_protein")))
        review_index[key] = row
    by_gap: dict[tuple[str, str], dict[str, Candidate]] = defaultdict(dict)
    for row in rows:
        pathway = _text(row.get("pathway_id"))
        step = _text(row.get("step"))
        protein = _text(row.get("candidate_protein"))
        if not pathway or not step or not protein:
            continue
        review = review_index.get((pathway, step, protein), {})
        claim = _text(row.get("claim_level") or review.get("claim_level"))
        channels_text = _text(row.get("evidence_channels"))
        strong = sorted({part.split("=", 1)[0].strip()
                         for part in channels_text.split(";")
                         if "=" in part
                         and part.split("=", 1)[0].strip() in STRONG_CHANNEL_NAMES})
        weak = sorted({part.split("=", 1)[0].strip()
                       for part in channels_text.split(";")
                       if "=" in part
                       and part.split("=", 1)[0].strip() in WEAK_CHANNEL_NAMES})
        review_strong = [item for item in _text(
            review.get("strong_channels")).split(";") if item]
        review_weak = [item for item in _text(
            review.get("weak_channels")).split(";") if item]
        strong = sorted(set(strong) | set(review_strong))
        weak = sorted(set(weak) | set(review_weak))
        kind = _candidate_kind(row, review)
        suspicion = _suspicion(claim, strong, weak, kind)
        length = _int(row.get("sequence_length"), None)
        if length is None and proteins.get(protein):
            length = len(proteins[protein])
        analyzed = False
        record = analyses.get((genome, protein)) or analyses.get(("", protein))
        product = match = accession = ""
        if record:
            analyzed = True
            match = _text(record.get("match"))
            product = _text((record.get("function") or {}).get(
                "description") if isinstance(record.get("function"), dict)
                else record.get("product"))
            accession = _text(record.get("accession"))
        if protein in proteins and not length:
            length = len(proteins[protein])
        candidate = Candidate(
            protein=protein, gene=_text(row.get("candidate_gene")),
            kind=kind, claim=claim, suspicion=suspicion,
            sequence_length=length, strong_channels=strong,
            weak_channels=weak, evidence_channels=channels_text,
            score=float(row.get("score") or 0.0 or 0),
            analyzed=analyzed,
            function_match=match, function_product=product,
            function_accession=accession, analyzed_product=product,
        )
        by_gap[(pathway, step)][protein] = candidate
    result: dict[tuple[str, str], list[Candidate]] = {}
    for key, values in by_gap.items():
        ordered = sorted(values.values(), key=lambda item: (
            SUSPICION_RANK.get(item.suspicion, 9),
            -CLAIM_WEIGHT.get(item.claim, 0),
            -item.score, item.protein))
        result[key] = ordered[:int(cfg["max_candidates_per_gap"])]
    return result


# ---------------------------------------------------------------------------
# Clasificación de la red y etapas
# ---------------------------------------------------------------------------
def _load_gaps(data_root: Path, out_root: Path, genome: str,
               cfg: Mapping[str, Any],
               candidates: Mapping[tuple[str, str], list[Candidate]]
               ) -> tuple[list[Gap], dict[str, int]]:
    path = _find_input(data_root, out_root, AUDIT_MODULE, genome,
                       "pathway_completeness.tsv")
    if path is None:
        raise FileNotFoundError(
            "no existe pathway_completeness.tsv; ejecuta primero "
            "metabolic_completeness_audit para este genoma")
    rows = _read_tsv(path)
    gaps: list[Gap] = []
    counts: Counter[str] = Counter()
    for row in rows:
        status = _text(row.get("status"))
        gap_type = _text(row.get("gap_type"))
        if status == "present":
            kind = "present"
        elif status == "supplied":
            kind = "environment_supplied"
        elif status == "unknown":
            kind = "unknown"
        elif gap_type in GAP_EXPLANATIONS:
            kind = gap_type
        else:
            kind = "unknown"
        counts[kind] += 1
        if kind == "present":
            continue
        if kind in {"environment_supplied", "missing_transport",
                    "auxotrophy_candidate", "known_exception"} \
                and not cfg.get("include_environment", True):
            continue
        gap = Gap(
            pathway_id=_text(row.get("pathway_id")),
            pathway_name=_text(row.get("pathway_name")),
            step=_text(row.get("step")),
            reaction_id=_text(row.get("reaction_id")),
            ec=_text(row.get("ec")),
            missing=_text(row.get("missing")),
            gap_type=gap_type,
            status=status,
            explanation=GAP_EXPLANATIONS.get(kind, GAP_EXPLANATIONS["unknown"]),
            candidates=list(candidates.get(
                (_text(row.get("pathway_id")), _text(row.get("step"))), [])),
        )
        gap.stage1_status = _stage1_status(gap)
        if gap.candidates:
            gap.best = gap.candidates[0]
        gaps.append(gap)
    limit = int(cfg.get("max_gaps") or 0)
    if limit:
        # Prioriza (1) huecos que requieren proteína y (2) candidatas con
        # sospecha fuerte/moderada antes de truncar.
        def _gap_priority(item: Gap) -> tuple:
            if item.gap_type != "missing_enzyme":
                return (3, 3, item.pathway_id, _int(item.step, 0) or 0)
            suspicion = item.best.suspicion if item.best else "sin_candidata"
            rank = {"fuerte": 0, "moderada": 1, "débil": 2}.get(suspicion, 3)
            return (0, rank, item.pathway_id, _int(item.step, 0) or 0)

        gaps.sort(key=_gap_priority)
        gaps = gaps[:limit]
    return gaps, dict(counts)


def _stage1_status(gap: Gap) -> str:
    if gap.gap_type not in PROTEIN_GAP_KINDS:
        return "explicado_sin_proteina"
    if not gap.candidates:
        return "sin_candidata"
    best = gap.candidates[0].suspicion
    return {"fuerte": "prioridad_alta", "moderada": "prioridad_media",
            "débil": "prioridad_baja"}.get(best, "sin_candidata")


def _fold_limits() -> tuple[int, int]:
    try:
        from webapp import folding_everywhere as FE  # noqa: PLC0415
        return int(FE.MIN_LEN), int(FE.MAX_LEN)
    except Exception:  # noqa: BLE001 - el módulo debe funcionar sin la GUI
        return FOLD_MIN_DEFAULT, FOLD_MAX_DEFAULT


def _foldable(length: int | None, min_len: int, max_len: int) -> tuple[bool, str]:
    if length is None or length <= 0:
        return False, "longitud desconocida: sin secuencia/proteína"
    if length < min_len:
        return False, f"demasiado corta ({length} aa; mínimo local {min_len})"
    if length > max_len:
        return False, f"demasiado larga ({length} aa; máximo local {max_len})"
    return True, f"plegable en local ({length} aa, rango {min_len}–{max_len})"


def _fold_available() -> tuple[bool, str]:
    try:
        from webapp import folding_everywhere as FE  # noqa: PLC0415
        state = FE.install_state()
        if state.available:
            return True, "ESMFold local disponible"
        return False, "ESMFold local no instalado: " + ", ".join(state.missing)
    except Exception as exc:  # noqa: BLE001
        return False, f"no se pudo comprobar ESMFold local: {exc}"


def _fold_candidate(candidate: Candidate, sequence: str, data_root: Path,
                    out_root: Path, genome: str,
                    cfg: Mapping[str, Any]) -> dict[str, Any]:
    """Pliega y caracteriza una candidata con las herramientas locales.

    Función separada para poder simularla en tests sin ejecutar ESMFold.
    """
    try:
        from webapp import folding_everywhere as FE  # noqa: PLC0415
        from webapp import function_catalog as FC  # noqa: PLC0415
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "error": f"no se pudo importar el backend: {exc}"}
    fold_root = Path(out_root) / MODULE_ID / genome / "folds"
    fold = FE.fold_sequence(sequence, out_root=fold_root,
                            name=candidate.protein)
    result: dict[str, Any] = {
        "ok": bool(fold.get("ok")),
        "folded": bool(fold.get("ok")),
        "fold_status": "plegada" if fold.get("ok") else "error_plegado",
        "pdb": fold.get("pdb", ""),
        "plddt": fold.get("plddt"),
        "error": fold.get("error", ""),
    }
    if not fold.get("ok"):
        result["fold_status"] = result["error"] or "error_plegado"
        return result
    if cfg.get("analyze_pockets", True):
        try:
            p2 = FC.run_p2rank(result.get("pdb", ""), out_root)
            result["p2rank"] = p2
            result["pockets"] = p2.get("pockets") or []
            if not p2.get("ok"):
                result["p2rank_error"] = p2.get("error", "P2Rank falló")
        except Exception as exc:  # noqa: BLE001
            result["pockets"] = []
            result["p2rank_error"] = f"{type(exc).__name__}: {exc}"
    match = product = accession = ""
    try:
        lookup = FC.lookup_sequence(sequence, data_root, fold_root)
        result["lookup"] = lookup
        match = _text(lookup.get("match"))
        catalog = lookup.get("catalog") or {}
        function = catalog.get("function") or {}
        if isinstance(function, dict):
            product = _text(function.get("description")
                             or function.get("product"))
        accession = _text(lookup.get("accession"))
    except Exception as exc:  # noqa: BLE001
        result["lookup_error"] = f"{type(exc).__name__}: {exc}"
    if cfg.get("analyze_folded", True):
        try:
            fun = FC.sequence_function(sequence, data_root, fold_root)
            result["function"] = fun
            row = fun.get("row") or {}
            product = product or _text(row.get("product")
                                       or row.get("description"))
            accession = accession or _text(row.get("uniprot"))
            match = match or (_text(row.get("path")) and "function")
        except Exception as exc:  # noqa: BLE001
            result["function_error"] = f"{type(exc).__name__}: {exc}"
    result.update({
        "match": match, "product": product, "accession": accession,
        "fold_status": "plegada_y_analizada" if (match or product or accession)
        else "plegada_sin_funcion",
    })
    return result


def _color_before(candidate: Candidate, gap: Gap) -> str:
    """Color didáctico antes de analizar: rojo=sin evidencia, amarillo=parcial."""
    if gap.gap_type != "missing_enzyme":
        return "verde"
    if candidate.analyzed:
        return "amarillo"
    return "rojo"


def _color_after(candidate: Candidate, folded: bool) -> str:
    """Tras plegar: amarillo si hay evidencia funcional/bolsillos; si no, rojo."""
    if folded and (candidate.function_match or candidate.function_product
                   or candidate.function_accession or candidate.n_pockets):
        return "amarillo"
    return "rojo"


def _fold_evidence(candidate: Candidate, folded: bool) -> str:
    parts = []
    if folded:
        parts.append("plegada")
    if candidate.function_match:
        parts.append("match=" + candidate.function_match)
    if candidate.function_product:
        parts.append("producto=" + candidate.function_product)
    if candidate.function_accession:
        parts.append("accesión=" + candidate.function_accession)
    if candidate.n_pockets:
        parts.append(f"P2Rank={candidate.n_pockets} bolsillos")
    return ";".join(parts) or "sin función ni bolsillos"


def _fold_stage(gaps: list[Gap], sequences: Mapping[str, str],
                data_root: Path, out_root: Path, genome: str,
                cfg: Mapping[str, Any],
                log: Any = None) -> tuple[list[dict[str, Any]],
                                          list[str], bool,
                                          list[dict[str, Any]]]:
    """Ejecuta 0..N rondas de plegado/characterización de candidatas.

    Devuelve (rondas, warnings, ejecutada). Nunca inventa un cierre: solo
    actualiza ``candidate.folded/analyzed`` y vuelve a evaluar la etapa 1.
    """
    warnings: list[str] = []
    rounds: list[dict[str, Any]] = []
    log = log or (lambda _message: None)
    if not cfg.get("allow_fold"):
        warnings.append(
            "allow_fold=false: la etapa 2 no se ejecuta. Actívala solo si "
            "ESMFold local está instalado y aceptas el coste.")
        return rounds, warnings, False, []
    available, reason = _fold_available()
    if not available:
        warnings.append("Etapa 2 no ejecutada: " + reason)
        return rounds, warnings, False, []
    min_len, max_len = _fold_limits()
    max_rounds = int(cfg.get("fold_rounds") or 0)
    max_fold = int(cfg.get("max_fold") or 0)
    seen: set[str] = set()
    changes: list[dict[str, Any]] = []
    for round_number in range(1, max_rounds + 1):
        selected: list[tuple[Gap, Candidate]] = []
        for gap in gaps:
            if gap.gap_type != "missing_enzyme":
                continue
            for candidate in gap.candidates:
                if candidate.folded or candidate.analyzed:
                    continue
                if candidate.protein in seen:
                    continue
                foldable, _reason = _foldable(candidate.sequence_length,
                                              min_len, max_len)
                if not foldable:
                    continue
                if candidate.protein not in sequences:
                    continue
                selected.append((gap, candidate))
                seen.add(candidate.protein)
                if max_fold and len(selected) >= max_fold:
                    break
            if max_fold and len(selected) >= max_fold:
                break
        if not selected:
            break
        results: list[dict[str, Any]] = []
        for index, (gap, candidate) in enumerate(selected, start=1):
            log(f"🧬 Cierre: pliegue {index}/{len(selected)} "
                f"({candidate.protein}, {candidate.sequence_length or '?'} aa)")
            before_status = gap.stage1_status
            before_color = _color_before(candidate, gap)
            fold = _fold_candidate(candidate, sequences[candidate.protein],
                                   data_root, out_root, genome, cfg)
            candidate.folded = bool(fold.get("folded"))
            candidate.fold_status = _text(fold.get("fold_status"))
            candidate.analyzed = bool(
                fold.get("match") or fold.get("product")
                or fold.get("accession") or fold.get("lookup"))
            candidate.function_match = _text(fold.get("match"))
            candidate.function_product = _text(fold.get("product"))
            candidate.function_accession = _text(fold.get("accession"))
            if fold.get("pdb"):
                candidate.analyzed_product = _text(fold.get("product"))
            pockets = fold.get("pockets") or []
            candidate.n_pockets = len(pockets)
            if pockets:
                top = min(pockets, key=lambda item: _int(
                    str(item.get("rank", "999")), 999) or 999)
                candidate.pocket_top_rank = _int(top.get("rank"), None)
                candidate.pocket_top_score = _float(top.get("score"), None)
                candidate.pocket_top_residues = _text(top.get("residues"))
            if fold.get("p2rank_error"):
                warnings.append(
                    f"P2Rank no disponible para {candidate.protein}: "
                    f"{_text(fold.get('p2rank_error'))}")
            after_color = _color_after(candidate, candidate.folded)
            after_status = _stage1_status(gap)
            change = f"{before_color}→{after_color}"
            evidence = _fold_evidence(candidate, candidate.folded)
            changes.append({
                "genome": genome, "round": round_number,
                "pathway_id": gap.pathway_id, "step": gap.step,
                "ec": gap.ec, "candidate_protein": candidate.protein,
                "length": candidate.sequence_length,
                "before_color": before_color, "after_color": after_color,
                "change": change, "folded": "sí" if candidate.folded else "no",
                "fold_status": candidate.fold_status,
                "function_match": candidate.function_match,
                "function_product": candidate.function_product,
                "function_accession": candidate.function_accession,
                "n_pockets": candidate.n_pockets,
                "pocket_top_score": candidate.pocket_top_score,
                "pocket_top_rank": candidate.pocket_top_rank,
                "evidence": evidence,
                "before_status": before_status,
                "after_status": after_status,
            })
            results.append({
                "round": round_number, "pathway_id": gap.pathway_id,
                "step": gap.step, "protein": candidate.protein,
                "length": candidate.sequence_length,
                "folded": candidate.folded,
                "fold_status": candidate.fold_status,
                "match": candidate.function_match,
                "product": candidate.function_product,
                "n_pockets": candidate.n_pockets,
                "pocket_top_score": candidate.pocket_top_score,
                "pocket_top_rank": candidate.pocket_top_rank,
                "error": _text(fold.get("error")),
            })
            gap.stage1_status = _stage1_status(gap)
        rounds.append({"round": round_number, "n_selected": len(selected),
                       "n_folded": sum(1 for r in results if r["folded"]),
                       "results": results})
    if not rounds:
        warnings.append(
            "Etapa 2: no había candidatas plegables sin analizar (o no hay "
            "secuencias/proteínas dentro del rango local).")
    return rounds, warnings, bool(rounds), changes


def _stage3_recommendations(gaps: list[Gap],
                            cfg: Mapping[str, Any]) -> list[dict[str, str]]:
    min_len, max_len = _fold_limits()
    rows: list[dict[str, str]] = []
    for gap in gaps:
        if gap.gap_type not in PROTEIN_GAP_KINDS:
            continue
        candidate = gap.best
        foldable = False
        fold_reason = "sin candidata"
        if candidate is not None:
            foldable, fold_reason = _foldable(candidate.sequence_length,
                                              min_len, max_len)
            if candidate.folded:
                fold_reason = "ya plegada"
            elif candidate.analyzed:
                fold_reason = "ya analizada por catálogo"
        suspicion = candidate.suspicion if candidate else "sin_candidata"
        if candidate is not None and candidate.folded:
            recommendation = (
                "Proteína ya plegada/analizada; revisar la evidencia y el "
                "contexto del paso. No es un cierre experimental.")
        elif candidate is not None and candidate.analyzed:
            recommendation = (
                "Proteína ya analizada por catálogo; revisar si su función "
                "encaja con la reacción. No es un cierre experimental.")
        elif candidate is None:
            recommendation = (
                "Sin candidata localizada: buscar homólogos, dominios o "
                "contexto de operón; validar experimentalmente antes de "
                "afirmar la enzima.")
        elif suspicion == "fuerte" and foldable:
            recommendation = (
                "Prioridad alta: plegar y caracterizar localmente esta "
                "proteína (rango de tamaño apto). Sigue siendo una hipótesis.")
        elif suspicion == "moderada" and foldable:
            recommendation = (
                "Prioridad media: plegar y caracterizar localmente; contrastar "
                "con la reacción antes de priorizar más.")
        elif not foldable:
            recommendation = (
                "No recomiendo plegar en local: " + fold_reason +
                ". Usar estructura/homología externa, dominios o validación "
                "experimental.")
        elif suspicion == "débil":
            recommendation = (
                "Sospecha débil: revisar contexto/dominios antes de invertir "
                "plegado; el canal de evidencia es insuficiente.")
        else:
            recommendation = (
                "Revisar la candidata y completar evidencia antes de plegar.")
        rows.append({
            "genome": "",
            "pathway_id": gap.pathway_id,
            "pathway_name": gap.pathway_name,
            "step": gap.step,
            "ec": gap.ec,
            "missing_enzyme": gap.ec or "sin_EC",
            "missing": gap.missing,
            "reference_accession": gap.reference_accession,
            "reference_length": (str(gap.reference_length)
                                 if gap.reference_length is not None else ""),
            "candidate_protein": candidate.protein if candidate else "",
            "candidate_gene": candidate.gene if candidate else "",
            "candidate_length": (str(candidate.sequence_length)
                                 if candidate and candidate.sequence_length
                                 else ""),
            "suspicion": suspicion,
            "foldable_local": "sí" if foldable else "no",
            "fold_reason": fold_reason,
            "recommendation": recommendation,
            "status": "hipotesis_no_cierre",
        })
    # Primero los huecos que requieren proteína y tienen prioridad alta.
    rows.sort(key=lambda row: (
        0 if row["candidate_protein"] else 1,
        SUSPICION_RANK.get(row["suspicion"], 9),
        row["pathway_id"], _int(row["step"], 0) or 0))
    return rows


# ---------------------------------------------------------------------------
# Informe y resumen
# ---------------------------------------------------------------------------
def _report(genome: str, gaps: list[Gap], counts: Mapping[str, int],
            rounds: Sequence[Mapping[str, Any]], recommendations: Sequence[Mapping[str, str]],
            autopoiesis: Sequence[Mapping[str, str]], warnings: Sequence[str],
            cfg: Mapping[str, Any],
            fold_changes: Sequence[Mapping[str, Any]] = ()) -> str:
    total = sum(counts.values())
    explained = sum(counts.get(kind, 0) for kind in EXPLAINED_KINDS)
    protein_gaps = sum(counts.get(kind, 0) for kind in PROTEIN_GAP_KINDS)
    lines = [
        f"# Ciclo de cierre metabólico — `{genome}`",
        "",
        "> La red se reconstruye desde las bases oficiales del proyecto "
        "(KEGG, Rhea, EC y la red anotada del genoma). Este informe **ordena "
        "hipótesis de cierre**; no declara una ruta cerrada.",
        "",
        "## 1. Red construida y vacíos",
        "",
        f"Pasos auditados: **{total}**. Explicados sin buscar una proteína "
        f"nueva (medio, transporte, anotación o excepción): **{explained}**. "
        f"Vacíos que apuntan a proteína: **{protein_gaps}**.",
        "",
        "| tipo | n | interpretación |",
        "|---|---:|---|",
    ]
    for kind in ("present", "enzyme_present", "missing_transport",
                 "environment_supplied", "auxotrophy_candidate",
                 "missing_annotation", "missing_enzyme", "known_exception",
                 "unknown"):
        if kind not in counts:
            continue
        lines.append(f"| `{kind}` | {counts[kind]} | "
                     f"{GAP_EXPLANATIONS.get(kind, '')} |")
    lines += [
        "",
        "Los pasos de medio/transporte no son enzimas ausentes: son "
        "dependencias del entorno o del límite celular. `missing_enzyme` "
        "significa **sin evidencia en la red anotada**, no ausencia demostrada.",
        "",
        "## 2. Proteínas candidatas",
        "",
        "Candidatas por hueco (ordenadas por sospecha; sospecha no es función):",
        "",
        "| ruta | paso | EC | candidata | tamaño | sospecha | analizada |",
        "|---|---|---|---|---:|---|---|",
    ]
    shown = 0
    for gap in gaps:
        if gap.gap_type not in PROTEIN_GAP_KINDS or not gap.candidates:
            continue
        for candidate in gap.candidates[:3]:
            lines.append(
                f"| {gap.pathway_id} | {gap.step} | {gap.ec or '—'} | "
                f"`{candidate.protein}` | "
                f"{candidate.sequence_length or '—'} | {candidate.suspicion} | "
                f"{'sí' if candidate.analyzed else 'no'} |")
            shown += 1
            if shown >= 30:
                break
        if shown >= 30:
            break
    if shown == 0:
        lines.append("| — | — | — | sin candidatas | — | — | — |")
    lines += ["", "## 3. Etapas", ""]
    lines.append("- **Etapa 1**: evidencia ya disponible (catálogo, canales de "
                 "la auditoría y proteínas no descritas).")
    if cfg.get("allow_fold"):
        lines.append("- **Etapa 2**: plegado/characterización local opt-in.")
        if rounds:
            lines.append("")
            lines.append("| ronda | seleccionadas | plegadas |")
            lines.append("|---:|---:|---:|")
            for item in rounds:
                lines.append(f"| {item['round']} | {item['n_selected']} | "
                             f"{item['n_folded']} |")
            lines.append("")
            lines.append("Ninguna ronda cambia un hueco a «cerrado»: solo "
                         "mejora la evidencia de una candidata. Plegar y "
                         "caracterizar no es un cierre; no es un cierre "
                         "experimental.")
            if fold_changes:
                lines += ["", "### Qué se encontró en cada ronda", "",
                          "| ronda | candidata | antes → después | función/evidencia |",
                          "|---:|---|---|---|"]
                for row in fold_changes:  # type: ignore[union-attr]
                    evidence = str(row.get("evidence", "") or "—")
                    if len(evidence) > 180:
                        evidence = evidence[:177] + "…"
                    lines.append(
                        f"| {row.get('round', '')} | "
                        f"`{row.get('candidate_protein', '')}` | "
                        f"{row.get('change', '')} | {evidence} |")
                lines.append("")
                lines.append("🟢 presente · 🟡 posible función/evidencia nueva · "
                             "🔴 sin evidencia. Un amarillo **no** es una "
                             "enzima demostrada ni cierra la ruta.")
            pocket_rows = [
                candidate for gap in gaps for candidate in gap.candidates
                if candidate.folded and candidate.n_pockets]
            if pocket_rows:
                lines += ["", "| candidata | bolsillos P2Rank | top rank | "
                              "top score |", "|---|---:|---:|---:|"]
                for candidate in pocket_rows[:15]:
                    lines.append(
                        f"| `{candidate.protein}` | {candidate.n_pockets} | "
                        f"{candidate.pocket_top_rank or '—'} | "
                        f"{candidate.pocket_top_score if candidate.pocket_top_score is not None else '—'} |")
                lines.append("")
                lines.append("P2Rank detecta cavidades, no función: un "
                             "bolsillo es evidencia geométrica a validar.")
        else:
            lines.append("")
            lines.append("La etapa 2 no se ejecutó (ver avisos).")
    else:
        lines.append("- **Etapa 2** no ejecutada: `allow_fold=false` "
                     "(opt-in).")
    lines += [
        "",
        "## 4. Recomendaciones de la etapa 3",
        "",
        "Si quedan huecos, estas son las prioridades. «No plegar en local» "
        "suele deberse al tamaño o a que la proteína no está en el rango del "
        "backend; no significa que no exista.",
        "",
        "| ruta | paso | EC | longitud ref. | candidata | tamaño cand. | "
        "sospecha | recomendación |",
        "|---|---|---|---:|---|---:|---|---|",
    ]
    limit = int(cfg.get("max_report_recommendations") or 80)
    for row in recommendations[:limit]:
        lines.append(
            f"| {row['pathway_id']} | {row['step']} | {row['ec'] or '—'} | "
            f"{row['reference_length'] or '—'} | "
            f"{('`' + row['candidate_protein'] + '`') if row['candidate_protein'] else '—'} | "
            f"{row['candidate_length'] or '—'} | {row['suspicion']} | "
            f"{row['recommendation']} |")
    if len(recommendations) > limit:
        lines.append("")
        lines.append(f"… y {len(recommendations) - limit} recomendaciones más "
                     "en `closure_recommendations.tsv`.")
    if autopoiesis:
        lines += ["", "## 5. Autopoiesis (contexto)", "",
                  "| subsistema | estado | componentes ausentes |",
                  "|---|---|---:|"]
        for row in autopoiesis[:8]:
            lines.append(f"| {row.get('subsystem', '')} | "
                         f"{row.get('status', '')} | "
                         f"{row.get('n_missing', '')} |")
    lines += [
        "",
        "## Límites",
        "",
        "- **No hay cierre experimental**: actividad, complementación, "
        "transporte medido o estructura con bioquímica siguen siendo "
        "necesarios.",
        "- Una candidata es una prioridad de validación, no una función "
        "demostrada.",
        "- El plegado local solo es geometría/modelo; no demuestra catálisis.",
        "- Los pasos `unknown` no se convierten en `missing_enzyme`.",
        "- El medio declarado y las bases con licencia forman parte de la "
        "explicación; no se inventan reacciones.",
    ]
    if warnings:
        lines += ["", "## Avisos", ""]
        lines += [f"- {warning}" for warning in warnings]
    lines += ["", "---", "",
              "_Informe generado por `metabolic_closure_cycle`._"]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Ejecución
# ---------------------------------------------------------------------------
def _run(ctx: RunContext, inputs: Any = None) -> ModuleResult:
    genome = _safe_genome(inputs if inputs is not None else "")
    try:
        cfg = _read_options(ctx.config)
    except ValueError as exc:
        return ModuleResult(module=MODULE_ID, ok=False,
                            error=f"Opciones no válidas: {exc}")
    data_root = Path(ctx.data_root)
    out_root = Path(ctx.out_root)
    warnings: list[str] = []
    audit_path = _find_input(data_root, out_root, AUDIT_MODULE, genome,
                             "pathway_completeness.tsv")
    if audit_path is None:
        return ModuleResult(
            module=MODULE_ID, ok=False,
            error=("No existe la auditoría de completitud metabólica para "
                   f"{genome}. Ejecuta primero metabolic_completeness_audit "
                   "(en la GUI o con python -m modules)."),
        )
    proteins_path, sequences = _load_protein_sequences(data_root, genome)
    aliases = _load_sequence_aliases(data_root, genome, sequences) \
        if sequences else {}
    if aliases:
        sequences = dict(sequences)
        sequences.update(aliases)
        warnings.append(
            f"{len(aliases)} candidatas mapeadas a proteínas del catálogo por "
            "coordenadas/locus_tag para permitir plegado local.")
    if not sequences:
        warnings.append(
            "Sin proteínas (ni proteins.faa ni annotations/<g>.faa.gz): las "
            "candidatas tendrán longitud solo si la auditoría la trae; no se "
            "puede plegar localmente.")
        proteins = {}
    else:
        proteins = sequences
    analyses = _load_analysis_registry(data_root, out_root)
    candidates = _build_candidates(data_root, out_root, genome, proteins,
                                   analyses, cfg)
    if not candidates:
        warnings.append(
            "No hay filas de missing_enzyme_candidates.tsv: la etapa 1 no "
            "puede priorizar proteínas. Revisa la auditoría.")
    try:
        gaps, counts = _load_gaps(data_root, out_root, genome, cfg, candidates)
    except FileNotFoundError as exc:
        return ModuleResult(module=MODULE_ID, ok=False, error=str(exc))
    fold_available, fold_reason = _fold_available()
    log = ctx.log or (lambda _message: None)
    log("🔄 Cierre: etapa 1 (vacíos y candidatas) completada")
    if cfg.get("allow_fold"):
        log("🧬 Cierre: etapa 2 (plegado/characterization local)…")
    else:
        log("🧬 Cierre: etapa 2 desactivada (allow_fold=false)")
    rounds, fold_warnings, _folded, fold_changes = _fold_stage(
        gaps, sequences, data_root, out_root, genome, cfg, log)
    warnings.extend(fold_warnings)
    autopoiesis = _load_autopoiesis(data_root, out_root, genome) \
        if cfg.get("include_autopoiesis", True) else []
    if not autopoiesis:
        warnings.append(
            "Sin autopoiesis_audit/<genoma>/autopoiesis_summary.tsv: el "
            "contexto de subsistemas no se incluye.")
    # Longitudes de referencia (opcional; solo Rhea presentes en los huecos).
    needed = {gap.reaction_id for gap in gaps
              if gap.gap_type == "missing_enzyme" and gap.reaction_id}
    if cfg.get("use_reference_lengths", True) and needed:
        accession_by_rhea, ref_lengths = _load_reference_data(data_root, needed)
        for gap in gaps:
            if gap.reaction_id in accession_by_rhea:
                gap.reference_accession = accession_by_rhea[gap.reaction_id]
                gap.reference_length = ref_lengths.get(gap.reference_accession)
    else:
        warnings.append(
            "use_reference_lengths=false o sin refs.tsv: no se muestra el "
            "tamaño de referencia de la enzima que falta.")
    log("📋 Cierre: etapa 3 (recomendaciones)…")
    recommendations = _stage3_recommendations(gaps, cfg)
    out_dir = out_root / MODULE_ID / genome
    report = _report(genome, gaps, counts, rounds, recommendations,
                     autopoiesis, warnings, cfg, fold_changes)
    summary = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "sources": {
            "audit": str(audit_path),
            "proteins": (str(proteins_path)
                         if proteins_path is not None and proteins_path.is_file()
                         else ""),
            "autopoiesis": bool(autopoiesis),
            "analysis_registry": bool(analyses),
        },
        "network": {
            "n_steps": sum(counts.values()),
            "counts_by_kind": dict(sorted(counts.items())),
            "explained_without_new_protein": sum(
                counts.get(kind, 0) for kind in EXPLAINED_KINDS),
            "protein_gaps": sum(counts.get(kind, 0)
                                for kind in PROTEIN_GAP_KINDS),
        },
        "stage1": {
            "statuses": dict(Counter(gap.stage1_status for gap in gaps)),
            "n_gaps": len(gaps),
        },
        "stage2": {
            "executed": bool(rounds),
            "allow_fold": bool(cfg.get("allow_fold")),
            "fold_available": bool(fold_available),
            "fold_reason": fold_reason,
            "n_selected": sum(item["n_selected"] for item in rounds),
            "n_folded": sum(item["n_folded"] for item in rounds),
            "n_pockets": sum(candidate.n_pockets
                             for gap in gaps for candidate in gap.candidates
                             if candidate.folded),
            "n_folded_with_pockets": sum(
                1 for gap in gaps for candidate in gap.candidates
                if candidate.folded and candidate.n_pockets),
            "n_fold_changes": len(fold_changes),
            "n_to_yellow": sum(1 for row in fold_changes
                               if row.get("after_color") == "amarillo"),
            "rounds": [{"round": item["round"],
                        "n_selected": item["n_selected"],
                        "n_folded": item["n_folded"]} for item in rounds],
        },
        "stage3": {
            "n_recommendations": len(recommendations),
            "by_suspicion": dict(Counter(row["suspicion"]
                                         for row in recommendations)),
            "n_not_foldable": sum(1 for row in recommendations
                                  if row["foldable_local"] == "no"),
        },
        "config": cfg,
        "warnings": warnings,
        "limits": [
            "no es un cierre experimental",
            "candidata = prioridad de validación, no función demostrada",
            "plegar no demuestra catálisis",
            "unknown no se convierte en missing_enzyme",
        ],
    }
    outputs = {
        "gaps": out_dir / OUTPUT_GAPS,
        "candidates": out_dir / OUTPUT_CANDIDATES,
        "recommendations": out_dir / OUTPUT_RECOMMENDATIONS,
        "fold_changes": out_dir / OUTPUT_FOLD_CHANGES,
        "summary": out_dir / OUTPUT_SUMMARY,
        "report": out_dir / OUTPUT_REPORT,
    }
    _write_tsv(outputs["gaps"], GAP_COLUMNS, _gap_rows(genome, gaps))
    _write_tsv(outputs["candidates"], CANDIDATE_COLUMNS,
               _candidate_rows(genome, gaps))
    _write_tsv(outputs["recommendations"], RECOMMENDATION_COLUMNS,
               [{**row, "genome": genome} for row in recommendations])
    _write_tsv(outputs["fold_changes"], FOLD_CHANGE_COLUMNS, fold_changes)
    outputs["summary"].write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    outputs["report"].write_text(report, encoding="utf-8")
    metrics = {
        "n_steps": summary["network"]["n_steps"],
        "n_explained_without_new_protein": summary["network"][
            "explained_without_new_protein"],
        "n_protein_gaps": summary["network"]["protein_gaps"],
        "n_candidates": sum(len(gap.candidates) for gap in gaps),
        "n_stage2_folded": sum(item["n_folded"] for item in rounds),
        "n_recommendations": len(recommendations),
        "n_not_foldable": summary["stage3"]["n_not_foldable"],
        "n_pockets": summary["stage2"].get("n_pockets", 0),
        "n_fold_changes": len(fold_changes),
    }
    return ModuleResult(
        module=MODULE_ID, ok=True, outputs=outputs, metrics=metrics,
        warnings=warnings,
    )


def _gap_rows(genome: str, gaps: Sequence[Gap]) -> list[dict[str, Any]]:
    min_len, max_len = _fold_limits()
    rows: list[dict[str, Any]] = []
    for gap in gaps:
        best = gap.best
        foldable, _reason = (False, "")
        if best is not None:
            foldable, _reason = _foldable(best.sequence_length, min_len,
                                          max_len)
        rows.append({
            "genome": genome,
            "pathway_id": gap.pathway_id,
            "pathway_name": gap.pathway_name,
            "step": gap.step,
            "reaction_id": gap.reaction_id,
            "ec": gap.ec,
            "missing": gap.missing,
            "gap_type": gap.gap_type,
            "explanation": gap.explanation,
            "requires_protein": ("sí" if gap.gap_type in PROTEIN_GAP_KINDS
                                 else "no"),
            "stage1_status": gap.stage1_status,
            "n_candidates": len(gap.candidates),
            "best_candidate": best.protein if best else "",
            "best_suspicion": best.suspicion if best else "sin_candidata",
            "best_length": (str(best.sequence_length)
                            if best and best.sequence_length else ""),
            "foldable_local": "sí" if foldable else "no",
            "reference_accession": gap.reference_accession,
            "reference_length": (str(gap.reference_length)
                                 if gap.reference_length is not None else ""),
            "stage3_recommendation": _recommendation_for(gap),
            "status": "hipotesis_no_cierre",
        })
    return sorted(rows, key=lambda row: (
        row["pathway_id"], _int(row["step"], 0) or 0,
        row["best_candidate"]))


def _candidate_rows(genome: str, gaps: Sequence[Gap]) -> list[dict[str, Any]]:
    min_len, max_len = _fold_limits()
    rows: list[dict[str, Any]] = []
    for gap in gaps:
        for candidate in gap.candidates:
            foldable, reason = _foldable(candidate.sequence_length,
                                         min_len, max_len)
            if candidate.folded:
                reason = "ya plegada"
            elif candidate.analyzed:
                reason = "ya analizada"
            rows.append({
                "genome": genome,
                "pathway_id": gap.pathway_id,
                "step": gap.step,
                "ec": gap.ec,
                "candidate_protein": candidate.protein,
                "candidate_gene": candidate.gene,
                "candidate_kind": candidate.kind,
                "claim_level": candidate.claim,
                "suspicion": candidate.suspicion,
                "sequence_length": (str(candidate.sequence_length)
                                    if candidate.sequence_length else ""),
                "strong_channels": ";".join(candidate.strong_channels),
                "weak_channels": ";".join(candidate.weak_channels),
                "evidence_channels": candidate.evidence_channels,
                "analyzed": "sí" if candidate.analyzed else "no",
                "folded": "sí" if candidate.folded else "no",
                "fold_status": candidate.fold_status,
                "function_match": candidate.function_match,
                "function_product": candidate.function_product,
                "function_accession": candidate.function_accession,
                "foldable_local": "sí" if foldable else "no",
                "fold_reason": reason,
                "n_pockets": str(candidate.n_pockets),
                "pocket_top_rank": (str(candidate.pocket_top_rank)
                                    if candidate.pocket_top_rank else ""),
                "pocket_top_score": (str(candidate.pocket_top_score)
                                     if candidate.pocket_top_score is not None
                                     else ""),
            })
    return sorted(rows, key=lambda row: (
        row["pathway_id"], _int(row["step"], 0) or 0,
        SUSPICION_RANK.get(row["suspicion"], 9),
        row["candidate_protein"]))


def _recommendation_for(gap: Gap) -> str:
    best = gap.best
    if not best:
        return ("sin candidata; buscar homólogos/dominios y validar "
                "experimentalmente")
    min_len, max_len = _fold_limits()
    foldable, reason = _foldable(best.sequence_length, min_len, max_len)
    if best.folded:
        return "ya plegada; revisar evidencia, no es cierre"
    if best.analyzed:
        return "ya analizada; revisar si su función encaja con la reacción"
    if not foldable:
        return "no recomendar ESMFold local: " + reason
    if best.suspicion == "fuerte":
        return "priorizar plegado/characterización local (hipótesis)"
    if best.suspicion == "moderada":
        return "plegar y contrastar con la reacción (prioridad media)"
    return "sospecha débil: revisar contexto/dominios antes de plegar"


# ---------------------------------------------------------------------------
# Estado y contrato
# ---------------------------------------------------------------------------
def _selftest() -> str:
    if len(GAP_COLUMNS) != len(set(GAP_COLUMNS)):
        raise AssertionError("columnas de gaps duplicadas")
    for name in ("missing_enzyme", "environment_supplied", "unknown"):
        if name not in GAP_EXPLANATIONS:
            raise AssertionError(f"falta explicación para {name}")
    return "OK: contrato y tablas del ciclo de cierre"


def _status(data_root: Path) -> ModuleStatus:
    missing = []
    if not (Path(data_root) / "kegg" / "pathway_reactions.tsv").is_file():
        missing.append("data/kegg/pathway_reactions.tsv")
    if missing:
        return ModuleStatus(False, tuple(f"falta {item}" for item in missing))
    return ModuleStatus(True, detail={"requires": ["pathway_completeness",
                                                   "missing_enzyme_candidates"]})


def _estimate(config: dict[str, Any] | None = None) -> str:
    cfg = config or OPTION_DEFAULTS
    if cfg.get("allow_fold"):
        return (f"etapa 1 rápida; etapa 2 hasta {cfg.get('max_fold')} pliegues "
                f"por ronda y {cfg.get('fold_rounds')} rondas")
    return "segundos: lee tablas y prioriza; el plegado es opt-in"


# Los créditos se adjuntan a la función de ejecución antes de registrar el
# módulo (``credits_for`` lee el ``run_fn`` del módulo).
_run = credit("SRC:kegg", "SRC:rhea", "SRC:uniprot", "SRC:chebi",
              role="rutas, reacciones, EC y nombres de metabolitos")(_run)
_run = credit("SRC:esmfold", "SRC:foldseek", "SRC:pfam", "SRC:diamond",
              role="plegado/caracterización local opt-in")(_run)
_run = credit("SRC:p2rank", role="bolsillos sobre modelos plegados")(_run)

MODULE = Module(
    id=MODULE_ID,
    name="Ciclo de cierre metabólico",
    summary=("Ordena los vacíos metabólicos por explicación y prioridad, cruza "
             "proteínas no descritas y propone etapas de análisis/plegado sin "
             "declarar cierres experimentales."),
    order=95,
    category="metabolismo",
    scope="species",
    modes=("species",),
    version=VERSION,
    consumes=("pathway_completeness", "missing_enzyme_candidates",
               "review_priority", "autopoiesis_summary"),
    produces=("closure_cycle_gaps", "closure_cycle_candidates",
              "closure_cycle_recommendations", "closure_cycle_summary"),
    deliverable="closure_cycle_recommendations",
    options=(
        Option("include_environment", "Incluir vacíos de medio/transporte",
               "bool", True,
               help="Si está activo, el informe distingue dependencias del "
                    "entorno de las enzimas que podrían faltar."),
        Option("max_gaps", "Máximo de vacíos a analizar", "int", 500,
               min=0, max=100000, advanced=True),
        Option("max_candidates_per_gap", "Candidatas por vacío", "int", 5,
               min=1, max=50, advanced=True),
        Option("allow_fold", "Permitir plegado local (etapa 2)", "bool", False,
               help="Ejecuta ESMFold local sobre candidatas. Requiere backend "
                    "instalado y consume CPU/minutos."),
        Option("fold_rounds", "Rondas de plegado", "int", 2, min=0, max=3,
               advanced=True, depends_on="allow_fold"),
        Option("max_fold", "Máximo de pliegues por ronda", "int", 10,
               min=0, max=100, advanced=True, depends_on="allow_fold"),
        Option("analyze_folded", "Caracterizar tras plegar", "bool", True,
               advanced=True, depends_on="allow_fold"),
        Option("analyze_pockets", "Predecir bolsillos con P2Rank", "bool", True,
               advanced=True, depends_on="allow_fold",
               help="P2Rank sobre cada PDB plegado; añade segundos por "
                    "candidata y se puede desactivar."),
        Option("use_reference_lengths", "Mostrar tamaño de referencia",
               "bool", True,
               help="Cruza refs.tsv y UniProt para el tamaño esperado de la "
                    "enzima que falta."),
        Option("max_report_recommendations",
               "Recomendaciones en el informe", "int", 80,
               min=1, max=500, advanced=True),
        Option("include_autopoiesis", "Incluir contexto de autopoiesis",
               "bool", True, advanced=True),
    ),
    docs="docs/METABOLIC_CLOSURE_CYCLE.md",
    input_kind="genome",
    run_label="Ejecutar ciclo de cierre",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=_estimate,
)


__all__ = [
    "MODULE", "MODULE_ID", "VERSION", "GAP_COLUMNS", "CANDIDATE_COLUMNS",
    "RECOMMENDATION_COLUMNS", "GAP_EXPLANATIONS", "_foldable",
    "_suspicion", "_read_options",
]
