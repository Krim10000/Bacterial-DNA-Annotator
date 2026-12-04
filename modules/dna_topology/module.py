"""Arquitectura y topología del ADN: features de secuencia por región.

Este módulo es deliberadamente **descriptivo**, no termodinámico. Calcula
features de secuencia en ventanas regulatorias y emite candidatos con estados
explícitos. No mide supercoiling, no estima ΔLk, no demuestra unión de
proteínas arquitectónicas y no modela loops LacI.

Los cinco problemas se mantienen separados:

1. arquitectura del ADN (A-tracts, AT-richness, curvatura, bendability, GC skew);
2. proteínas arquitectónicas (H-NS/Fis/IHF/HU/StpA), interfaz con
   ``tf_candidates`` y ``not_checked`` mientras no haya ocupación;
3. supercoiling/torsión (ΔLk, topoisomerasas), siempre ``not_checked``;
4. loops de ADN (O1/O2/O3), interfaz futura ``dna_loop``, ``not_checked``;
5. represión por ocupación/roadblock (RNAP, nucleoide, competencia),
   ``not_checked``.

La salida no contiene probabilidades ni scores calibrados contra un gold.
``candidate`` significa “esta feature de secuencia pasó un umbral declarado”,
no “hay supercoiling” ni “hay represión”.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import re
from collections import Counter
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext

from .contracts import (
    CONTRACT_FIELDS,
    INTERFACE_CANDIDATE_FIELDS,
    contracts_as_rows,
)
from .occupancy import (
    OCCUPANCY_FIELDS,
    OCCUPANCY_PATH,
    build_occupancy_rows,
    read_occupancy,
)
from .shape import (
    EXTENDED_FEATURE_KEYS,
    EXTENDED_FIELDS,
    extended_features,
    thresholds_met,
)
from .torsion import (
    MEASUREMENTS_PATH,
    TOPOISOMERASES_PATH,
    TORSION_FIELDS,
    build_torsion_rows,
    read_measurements,
    read_topoisomerases,
)

MODULE_ID = "dna_topology"
VERSION = "0.1.0"

#: Estados permitidos. No se añaden estados intermedios ni probabilidades.
STATUS_CANDIDATE = "candidate"
STATUS_NO_EVIDENCE = "no_evidence"
STATUS_NOT_CHECKED = "not_checked"
STATUSES = (STATUS_CANDIDATE, STATUS_NO_EVIDENCE, STATUS_NOT_CHECKED)

#: Periodo helicoidal usado solo para la coherencia de fase de A-tracts.
PHASE_PERIOD_BP = 10.5
#: Mínimo de A-tracts para que la coherencia circular no sea degenerada.
PHASE_MIN_TRACTS = 3
#: Coherencia circular mínima para llamar ``candidate`` a la curvatura.
CURVATURE_MIN_COHERENCE = 0.50
#: Fracción mínima de pasos YR (pirimidina-purina) para ``bendability``.
BENDABILITY_MIN = 0.35
#: |GC skew| mínimo para un candidato de asimetría.
GC_SKEW_MIN = 0.10
#: Una ventana más corta no se evalúa; queda ``not_checked``.
MIN_WINDOW_BP = 20

#: Pasos pirimidina-purina: apilamiento débil, usados como proxy grueso de
#: flexibilidad. No es una escala medida de bendability.
YR_STEPS = frozenset({"CA", "CG", "TA", "TG"})
_ACGT = frozenset("ACGT")

FEATURE_FIELDS = (
    "genome", "region_id", "region_kind", "region_label", "source",
    "contig", "start", "end", "strand", "window_bp", "window_start",
    "window_end", "window_len", "valid_bp", "status", "reason",
    "gc_frac", "at_frac", "gc_skew", "a_tract_count", "a_tract_bp",
    "a_tract_max", "a_tract_frac", "curvature_proxy", "a_tract_phase_bp",
    "bendability_proxy", "yr_steps", "total_steps", "at_rich",
)

CANDIDATE_FIELDS = (
    "genome", "region_id", "case", "mechanism", "status", "metric_value",
    "metric_kind", "threshold", "evidence", "limits",
)

#: Cada mecanismo pertenece a uno de los cinco casos separados.
MECHANISM_CASE = {
    "at_richness": "dna_architecture",
    "a_tract": "dna_architecture",
    "intrinsic_curvature": "dna_architecture",
    "bendability": "dna_architecture",
    "gc_skew": "dna_architecture",
    "architectural_protein_binding": "architectural_proteins",
    "supercoiling_delta_lk": "supercoiling",
    "topoisomerase_context": "supercoiling",
    "dna_loop": "dna_loops",
    "roadblock_occupancy": "roadblock",
}

#: Mecanismos que este módulo sí evalúa con secuencia.
CHECKED_MECHANISMS = (
    "at_richness", "a_tract", "intrinsic_curvature", "bendability", "gc_skew",
)

#: Mecanismos que requieren datos que este módulo no tiene. Se emiten como
#: ``not_checked`` por región para que la ausencia sea visible, no un cero.
UNCHECKED_MECHANISMS = (
    (
        "architectural_protein_binding",
        "Sin tabla de ocupación o unión de H-NS/Fis/IHF/HU/StpA; la presencia "
        "de la proteína no demuestra unión.",
        "No se infiere unión por nombre ni por motivo.",
    ),
    (
        "supercoiling_delta_lk",
        "Sin ΔLk medido ni gold de supercoiling; este módulo no estima "
        "supercoiling a partir de la secuencia.",
        "No hay medición directa ni modelo termodinámico implementado.",
    ),
    (
        "topoisomerase_context",
        "Sin anotación, expresión o actividad de topoisomerasas en la "
        "entrada; no se infiere susceptibilidad.",
        "La susceptibilidad a torsión no se calcula.",
    ),
    (
        "dna_loop",
        "Interfaz futura ``dna_loop``: no se modelan O1/O2/O3, distancia, "
        "orientación ni fase.",
        "Un loop no se deduce solo de la secuencia de la ventana.",
    ),
    (
        "roadblock_occupancy",
        "Sin datos de RNAP, nucleoide o competencia por el promotor; no se "
        "infiere represión por ocupación.",
        "La ocupación no es una feature de secuencia.",
    ),
)

_OPTIONS = (
    Option(
        "window", "Ventana regulatoria (pb)", "int", 200,
        help="Tamaño de la ventana aguas arriba de la región; se trunca en "
             "los bordes del contig.", min=20, max=2000,
    ),
    Option(
        "min_at", "AT mínimo para candidato (fracción)", "float", 0.60,
        help="Umbral descriptivo de AT-richness; no es una probabilidad.",
        min=0.0, max=1.0,
    ),
    Option(
        "min_a_tract", "A-tract mínimo (pb)", "int", 4,
        help="Longitud mínima de un tracto homopolimérico A o T.",
        min=2, max=12,
    ),
    Option(
        "max_regions", "Máximo de regiones", "int", 200,
        help="Límite de regiones procesadas; no prioriza por score.",
        min=1, max=5000,
    ),
)

_GENOME_RE = re.compile(r"^[A-Za-z0-9_.-]+$")


# ---------------------------------------------------------------------------
# Utilidades de tablas y valores
# ---------------------------------------------------------------------------
def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _to_int(value: Any) -> int | None:
    try:
        text = str(value).strip()
        if not text:
            return None
        return int(float(text))
    except (TypeError, ValueError):
        return None


def _norm_strand(value: Any) -> str:
    text = str(value or "").strip()
    if text in {"1", "+", "+1", "plus", "forward", "fwd"}:
        return "+"
    if text in {"-1", "-", "minus", "reverse", "rev"}:
        return "-"
    return ""


def _fmt(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, float):
        return f"{value:.6f}"
    return str(value)


def _write_tsv(path: Path, rows: list[dict], fields: tuple[str, ...]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(fields), delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: _fmt(row.get(key)) for key in fields})


# ---------------------------------------------------------------------------
# Secuencia: FASTA/GBFF propio, sin red y sin Biopython
# ---------------------------------------------------------------------------
def _read_fasta(path: Path) -> dict[str, str]:
    opener = gzip.open if str(path).endswith(".gz") else open
    out: dict[str, str] = {}
    name: str | None = None
    buf: list[str] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf).upper()
                name = line[1:].strip().split()[0]
                buf = []
            elif name is not None:
                buf.append(line.strip())
    if name:
        out[name] = "".join(buf).upper()
    return {key: value for key, value in out.items() if value}


def _read_gbff(path: Path) -> dict[str, str]:
    """Lector mínimo de GenBank/GBFF: LOCUS + ORIGIN. Sin BioPython."""
    opener = gzip.open if str(path).endswith(".gz") else open
    out: dict[str, str] = {}
    name: str | None = None
    buf: list[str] = []
    in_origin = False
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("LOCUS"):
                if name and buf:
                    out[name] = "".join(buf).upper()
                parts = line.split()
                name = parts[1] if len(parts) > 1 else None
                buf = []
                in_origin = False
            elif line.startswith("ORIGIN"):
                in_origin = True
            elif line.startswith("//"):
                if name and buf:
                    out[name] = "".join(buf).upper()
                name, buf, in_origin = None, [], False
            elif in_origin:
                buf.append("".join(ch for ch in line
                                   if ch in "ACGTNacgtn").upper())
    if name and buf:
        out[name] = "".join(buf).upper()
    return {key: value for key, value in out.items() if value}


def _load_sequence_file(path: Path) -> dict[str, str]:
    lower = path.name.lower()
    if lower.endswith((".gbff", ".gbff.gz", ".gbk", ".gbk.gz", ".gb")):
        return _read_gbff(path)
    return _read_fasta(path)


def _resolve_path(data_root: Path, raw: str) -> Path:
    path = Path(raw)
    if path.is_absolute():
        return path
    for base in (data_root, data_root.parent, Path.cwd()):
        candidate = base / path
        if candidate.exists():
            return candidate
    return data_root / path


def _sequence_candidates(data_root: Path, genome: str) -> list[Path]:
    base = data_root / "regulation" / genome
    candidates: list[Path] = []
    meta: dict[str, Any] = {}
    for name in ("genes_meta.json", "meta.json"):
        path = base / name
        if path.exists():
            try:
                meta = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                meta = {}
            break
    source = meta.get("seq_source") or {}
    if source.get("kind") not in (None, "", "none") and source.get("path"):
        candidates.append(_resolve_path(data_root, str(source["path"])))
    for root, patterns in (
        (data_root / "reference_genomes" / genome,
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna",
          "*.fna.gz", "*.fna", "*.gbff.gz", "*.gbff")),
        (data_root / "annotations",
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna",
          f"{genome}_genomic.gbff.gz", f"{genome}_genomic.gbff",
          f"{genome}.gbff")),
        (data_root / "raw",
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna")),
    ):
        for pattern in patterns:
            if "*" in pattern:
                candidates.extend(sorted(root.glob(pattern)))
            else:
                candidates.append(root / pattern)
    seen: set[str] = set()
    unique: list[Path] = []
    for path in candidates:
        key = str(path)
        if key not in seen:
            seen.add(key)
            unique.append(path)
    return unique


def load_genome_sequence(data_root: Path, genome: str) -> tuple[
        dict[str, str], dict[str, Any]]:
    """Carga la secuencia del genoma; devuelve ``({}, provenance)`` si falta."""
    tried: list[str] = []
    for path in _sequence_candidates(data_root, genome):
        tried.append(str(path))
        if not path.exists() or not path.is_file():
            continue
        try:
            seqs = _load_sequence_file(path)
        except OSError as exc:
            tried.append(f"error:{exc}")
            continue
        if seqs:
            return seqs, {
                "path": str(path),
                "kind": "gbff" if path.name.lower().endswith(
                    (".gbff", ".gbff.gz", ".gbk", ".gbk.gz", ".gb")
                ) else "fasta",
                "contigs": len(seqs),
            }
    return {}, {"error": "sin_secuencia", "tried": tried}


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1].upper()


# ---------------------------------------------------------------------------
# Regiones regulatorias: operones (preferido) o genes
# ---------------------------------------------------------------------------
def _region_from_row(row: dict[str, str], kind: str, source: str,
                     index: int) -> dict[str, Any] | None:
    contig = (row.get("contig") or "").strip()
    start = _to_int(row.get("start"))
    end = _to_int(row.get("end"))
    if not contig or start is None or end is None:
        return None
    if start < 1 or end < start:
        return None
    if kind == "operon":
        region_id = (row.get("operon_id") or "").strip()
        label = (row.get("label") or row.get("gene_names") or "").strip()
    else:
        region_id = (row.get("gene_id") or row.get("locus_tag") or "").strip()
        label = (row.get("gene_name") or row.get("locus_tag") or "").strip()
    region_id = region_id or f"{kind}:{contig}:{start}-{end}:{index}"
    return {
        "region_id": region_id,
        "region_kind": kind,
        "region_label": label,
        "source": source,
        "contig": contig,
        "start": start,
        "end": end,
        "strand": _norm_strand(row.get("strand")),
    }


def extract_regions(data_root: Path, genome: str,
                    max_regions: int = 200) -> list[dict[str, Any]]:
    """Extrae regiones de ``operons.tsv`` y, si no hay, de ``genes.tsv``."""
    base = data_root / "regulation" / genome
    for filename, kind in (("operons.tsv", "operon"), ("genes.tsv", "gene")):
        rows = _read_tsv(base / filename)
        regions: list[dict[str, Any]] = []
        for index, row in enumerate(rows):
            region = _region_from_row(row, kind, filename, index)
            if region is not None:
                regions.append(region)
            if len(regions) >= max_regions:
                break
        if regions:
            return regions
    return []


def _cut_window(region: dict[str, Any], seqs: dict[str, str],
                window: int) -> tuple[str, int | None, int | None, str]:
    """Devuelve la ventana en orientación de transcripción y su coordenada.

    La ventana es aguas arriba del ancla de la región: para ``+`` antes de
    ``start``; para ``-`` después de ``end`` y reverse-complementada. No se
    envuelve el contig: en los bordes la ventana se trunca.
    """
    if not seqs:
        return "", None, None, "sin_secuencia"
    contig = region["contig"]
    seq = seqs.get(contig)
    if not seq:
        return "", None, None, "contig_ausente"
    strand = region["strand"]
    if strand == "+":
        anchor = region["start"] - 1
        start0 = max(0, anchor - window)
        end0 = anchor
        return seq[start0:end0], start0, end0, ""
    if strand == "-":
        start0 = region["end"]
        end0 = min(len(seq), start0 + window)
        return _revcomp(seq[start0:end0]), start0, end0, ""
    return "", None, None, "hebra_desconocida"


# ---------------------------------------------------------------------------
# Features de secuencia
# ---------------------------------------------------------------------------
def _a_tracts(seq: str, min_len: int) -> list[tuple[int, int, str]]:
    """Tractos homopoliméricos A o T de longitud >= ``min_len``."""
    tracts: list[tuple[int, int, str]] = []
    index = 0
    length = len(seq)
    while index < length:
        base = seq[index]
        if base not in "AT":
            index += 1
            continue
        end = index + 1
        while end < length and seq[end] == base:
            end += 1
        if end - index >= min_len:
            tracts.append((index, end, base))
        index = end
    return tracts


def _phase(centers: list[float], period: float) -> tuple[float, float] | None:
    """Coherencia circular (0-1) y fase (pb) de centros de A-tracts."""
    if len(centers) < PHASE_MIN_TRACTS:
        return None
    angles = [2.0 * math.pi * center / period for center in centers]
    cos_mean = sum(math.cos(angle) for angle in angles) / len(angles)
    sin_mean = sum(math.sin(angle) for angle in angles) / len(angles)
    coherence = math.hypot(cos_mean, sin_mean)
    phase_bp = (math.atan2(sin_mean, cos_mean) / (2.0 * math.pi)) * period
    return coherence, phase_bp % period


def sequence_features(seq: str, *, min_at: float = 0.60,
                      min_a_tract: int = 4) -> dict[str, Any]:
    """Calcula features de una ventana. No devuelve probabilidades."""
    seq = "".join(ch for ch in str(seq).upper() if ch in "ACGTN")
    n = len(seq)
    counts = Counter(seq)
    valid = sum(counts[base] for base in _ACGT)
    a = counts.get("A", 0)
    t = counts.get("T", 0)
    g = counts.get("G", 0)
    c = counts.get("C", 0)
    at_frac = ((a + t) / valid) if valid else None
    gc_frac = ((g + c) / valid) if valid else None
    gc_skew = ((g - c) / (g + c)) if (g + c) else None

    tracts = _a_tracts(seq, min_a_tract)
    a_tract_bp = sum(end - start for start, end, _base in tracts)
    a_tract_max = max((end - start for start, end, _base in tracts), default=0)
    a_tract_frac = (a_tract_bp / valid) if valid else None
    centers = [((start + end) / 2.0) for start, end, _base in tracts]
    phase = _phase(centers, PHASE_PERIOD_BP)
    curvature = phase[0] if phase else None
    phase_bp = phase[1] if phase else None

    steps = [seq[index:index + 2] for index in range(max(0, n - 1))
             if seq[index] in _ACGT and seq[index + 1] in _ACGT]
    yr_steps = sum(1 for step in steps if step in YR_STEPS)
    bendability = (yr_steps / len(steps)) if steps else None

    return {
        "n": n,
        "valid_bp": valid,
        "gc_frac": gc_frac,
        "at_frac": at_frac,
        "gc_skew": gc_skew,
        "a_tract_count": len(tracts),
        "a_tract_bp": a_tract_bp,
        "a_tract_max": a_tract_max,
        "a_tract_frac": a_tract_frac,
        "curvature_proxy": curvature,
        "a_tract_phase_bp": phase_bp,
        "bendability_proxy": bendability,
        "yr_steps": yr_steps,
        "total_steps": len(steps),
        "at_rich": (at_frac is not None and at_frac >= min_at),
    }


def _num(value: float | None, digits: int = 3) -> str:
    return "NA" if value is None else f"{value:.{digits}f}"


def _candidate(genome: str, region_id: str, mechanism: str, status: str,
               metric: int | float | None, metric_kind: str,
               threshold: str, evidence: str, limits: str) -> dict[str, Any]:
    return {
        "genome": genome,
        "region_id": region_id,
        "case": MECHANISM_CASE.get(mechanism, "unknown"),
        "mechanism": mechanism,
        "status": status,
        "metric_value": metric,
        "metric_kind": metric_kind,
        "threshold": threshold,
        "evidence": evidence,
        "limits": limits,
    }


def topology_candidates(genome: str, region_id: str,
                        features: dict[str, Any] | None, *,
                        checked: bool, reason: str = "",
                        min_at: float = 0.60,
                        min_a_tract: int = 4) -> list[dict[str, Any]]:
    """Emite candidatos topológicos explícitos para una región.

    ``checked=False`` marca las cinco features de secuencia como
    ``not_checked`` (p. ej. sin secuencia). Los mecanismos que requieren
    ocupación, ΔLk, topoisomerasas o loops siempre quedan ``not_checked``.
    """
    rows: list[dict[str, Any]] = []

    if not checked or features is None:
        detail = reason or "sin_datos"
        for mechanism in CHECKED_MECHANISMS:
            rows.append(_candidate(
                genome, region_id, mechanism, STATUS_NOT_CHECKED, None, "none",
                "", f"No evaluado: {detail}.",
                "Sin ventana evaluable no se emite un valor cero.",
            ))
    else:
        at_frac = features.get("at_frac")
        at_status = (STATUS_CANDIDATE
                     if at_frac is not None and at_frac >= min_at
                     else STATUS_NO_EVIDENCE)
        rows.append(_candidate(
            genome, region_id, "at_richness", at_status, at_frac, "fraction",
            f">={min_at:.2f}",
            f"AT={_num(at_frac)} de bases válidas "
            f"({features.get('valid_bp', 0)} pb).",
            "Composición de la ventana; no implica desnaturalización ni "
            "función.",
        ))

        tract_count = int(features.get("a_tract_count") or 0)
        rows.append(_candidate(
            genome, region_id, "a_tract",
            STATUS_CANDIDATE if tract_count >= 1 else STATUS_NO_EVIDENCE,
            tract_count, "count",
            f">=1 tracto de >={min_a_tract} pb",
            f"{tract_count} A-tract(s); máximo {features.get('a_tract_max', 0)} "
            f"pb; total {features.get('a_tract_bp', 0)} pb.",
            "Un A-tract es una corrida homopolimérica A/T; no toda región "
            "AT-rich contiene A-tracts.",
        ))

        curvature = features.get("curvature_proxy")
        curvature_status = (STATUS_CANDIDATE
                            if curvature is not None
                            and curvature >= CURVATURE_MIN_COHERENCE
                            else STATUS_NO_EVIDENCE)
        if curvature is None:
            curvature_evidence = (
                f"Menos de {PHASE_MIN_TRACTS} A-tracts: la coherencia de fase "
                "no es calculable.")
        else:
            curvature_evidence = (
                f"Coherencia de fase de {tract_count} A-tracts = "
                f"{_num(curvature)} (periodo {PHASE_PERIOD_BP} pb).")
        rows.append(_candidate(
            genome, region_id, "intrinsic_curvature", curvature_status,
            curvature, "coherence_0_1",
            f">={CURVATURE_MIN_COHERENCE:.2f} con >={PHASE_MIN_TRACTS} A-tracts",
            curvature_evidence,
            "Proxy de fase de A-tracts; no es un ángulo de curvatura ni una "
            "predicción de bend.",
        ))

        bendability = features.get("bendability_proxy")
        bend_status = (STATUS_CANDIDATE
                       if bendability is not None
                       and bendability >= BENDABILITY_MIN
                       else STATUS_NO_EVIDENCE)
        rows.append(_candidate(
            genome, region_id, "bendability", bend_status, bendability,
            "fraction",
            f">={BENDABILITY_MIN:.2f} de pasos YR",
            f"{features.get('yr_steps', 0)}/{features.get('total_steps', 0)} "
            f"pasos YR (CA/CG/TA/TG).",
            "Proxy grueso de flexibilidad por pasos pirimidina-purina; no es "
            "una escala medida de bendability.",
        ))

        skew = features.get("gc_skew")
        skew_status = (STATUS_CANDIDATE
                       if skew is not None and abs(skew) >= GC_SKEW_MIN
                       else STATUS_NO_EVIDENCE)
        rows.append(_candidate(
            genome, region_id, "gc_skew", skew_status, skew, "skew",
            f"|skew|>={GC_SKEW_MIN:.2f}",
            f"GC skew (G-C)/(G+C)={_num(skew)}.",
            "Asimetría de composición; no es una medida de torsión.",
        ))

    for mechanism, evidence, limits in UNCHECKED_MECHANISMS:
        rows.append(_candidate(
            genome, region_id, mechanism, STATUS_NOT_CHECKED, None, "none",
            "", evidence, limits,
        ))
    return rows


# ---------------------------------------------------------------------------
# Ejecución
# ---------------------------------------------------------------------------
def _params(config: dict[str, Any] | None) -> dict[str, Any]:
    raw = config or {}
    out: dict[str, Any] = {}
    for option in _OPTIONS:
        out[option.key] = option.clean(raw.get(option.key, option.default))
    return out


def _window_coords(start0: int | None,
                   end0: int | None) -> tuple[int | None, int | None]:
    """Convierte coordenadas 0-based half-open a 1-based inclusive."""
    if start0 is None or end0 is None or end0 <= start0:
        return None, None
    return start0 + 1, end0


def _blank_feature(genome: str, region: dict[str, Any], params: dict[str, Any],
                   status: str, reason: str, window_len: int = 0,
                   window_start: int | None = None,
                   window_end: int | None = None) -> dict[str, Any]:
    return {
        "genome": genome,
        "region_id": region["region_id"],
        "region_kind": region["region_kind"],
        "region_label": region["region_label"],
        "source": region["source"],
        "contig": region["contig"],
        "start": region["start"],
        "end": region["end"],
        "strand": region["strand"],
        "window_bp": params["window"],
        "window_start": window_start,
        "window_end": window_end,
        "window_len": window_len,
        "valid_bp": 0,
        "status": status,
        "reason": reason,
        "gc_frac": None,
        "at_frac": None,
        "gc_skew": None,
        "a_tract_count": None,
        "a_tract_bp": None,
        "a_tract_max": None,
        "a_tract_frac": None,
        "curvature_proxy": None,
        "a_tract_phase_bp": None,
        "bendability_proxy": None,
        "yr_steps": None,
        "total_steps": None,
        "at_rich": None,
    }


def _extended_base(genome: str, region: dict[str, Any],
                   params: dict[str, Any], status: str, reason: str,
                   window_len: int) -> dict[str, Any]:
    """Fila base de ``architecture_components.tsv`` con valores vacíos."""
    row = {key: None for key in EXTENDED_FIELDS}
    row.update({
        "genome": genome,
        "region_id": region["region_id"],
        "contig": region["contig"],
        "start": region["start"],
        "end": region["end"],
        "strand": region["strand"],
        "window_bp": params["window"],
        "window_len": window_len,
        "status": status,
        "reason": reason,
    })
    return row


def _extended_row(genome: str, region: dict[str, Any],
                  params: dict[str, Any], values: dict[str, Any] | None,
                  status: str, reason: str,
                  window_len: int) -> dict[str, Any]:
    """Fila extendida; ``values=None`` deja todo vacío y el estado dado."""
    row = _extended_base(genome, region, params, status, reason, window_len)
    if values is None:
        return row
    row.update({key: values.get(key) for key in EXTENDED_FEATURE_KEYS})
    row["valid_bp"] = values.get("valid_bp")
    met = thresholds_met(values)
    row["thresholds_met"] = ",".join(met)
    row["status"] = STATUS_CANDIDATE if met else STATUS_NO_EVIDENCE
    return row


def run_fn(ctx: RunContext, genome: str) -> ModuleResult:
    """Calcula features y candidatos para un genoma con regiones."""
    genome = str(genome or "").strip()
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Selecciona un genoma.")
    if (not _GENOME_RE.match(genome) or genome in {".", ".."}
            or ".." in genome):
        return ModuleResult(MODULE_ID, False,
                            error=f"Nombre de genoma inválido: {genome!r}.")

    params = _params(ctx.config)
    regions = extract_regions(ctx.data_root, genome, params["max_regions"])
    if not regions:
        return ModuleResult(
            MODULE_ID, False,
            error=f"Sin regiones para {genome}: faltan "
                  f"regulation/{genome}/operons.tsv o genes.tsv.",
        )

    seqs, provenance = load_genome_sequence(ctx.data_root, genome)
    features: list[dict[str, Any]] = []
    candidates: list[dict[str, Any]] = []
    extended: list[dict[str, Any]] = []
    truncated = 0

    for region in regions:
        chunk, start0, end0, why = _cut_window(region, seqs, params["window"])
        window_len = len(chunk)
        if chunk and window_len < params["window"]:
            truncated += 1
        if not why and window_len < MIN_WINDOW_BP:
            why = f"ventana_corta (<{MIN_WINDOW_BP} pb)"

        values: dict[str, Any] | None = None
        if not why:
            values = sequence_features(
                chunk, min_at=params["min_at"],
                min_a_tract=params["min_a_tract"],
            )
            if values["valid_bp"] == 0:
                why = "sin_bases_validas"

        if why or values is None:
            window_start, window_end = _window_coords(start0, end0)
            features.append(_blank_feature(
                genome, region, params, STATUS_NOT_CHECKED, why or "sin_datos",
                window_len=window_len, window_start=window_start,
                window_end=window_end,
            ))
            candidates.extend(topology_candidates(
                genome, region["region_id"], None, checked=False,
                reason=why or "sin_datos",
                min_at=params["min_at"],
                min_a_tract=params["min_a_tract"],
            ))
            extended.append(_extended_row(
                genome, region, params, None, STATUS_NOT_CHECKED,
                why or "sin_datos", window_len,
            ))
            continue

        window_start, window_end = _window_coords(start0, end0)
        row = _blank_feature(
            genome, region, params, STATUS_NO_EVIDENCE, "",
            window_len=window_len, window_start=window_start,
            window_end=window_end,
        )
        row.update({key: values[key] for key in (
            "valid_bp", "gc_frac", "at_frac", "gc_skew", "a_tract_count",
            "a_tract_bp", "a_tract_max", "a_tract_frac", "curvature_proxy",
            "a_tract_phase_bp", "bendability_proxy", "yr_steps",
            "total_steps", "at_rich",
        )})
        region_candidates = topology_candidates(
            genome, region["region_id"], values, checked=True,
            min_at=params["min_at"], min_a_tract=params["min_a_tract"],
        )
        seq_statuses = [
            candidate["status"] for candidate in region_candidates
            if candidate["mechanism"] in CHECKED_MECHANISMS
        ]
        row["status"] = (STATUS_CANDIDATE
                         if STATUS_CANDIDATE in seq_statuses
                         else STATUS_NO_EVIDENCE)
        features.append(row)
        candidates.extend(region_candidates)
        ext_values = extended_features(
            chunk, min_a_tract=params["min_a_tract"])
        extended.append(_extended_row(
            genome, region, params, ext_values, STATUS_NO_EVIDENCE, "",
            window_len,
        ))

    measurement_present = (
        ctx.data_root / MEASUREMENTS_PATH.format(genome=genome)).exists()
    topo_present = (
        ctx.data_root / TOPOISOMERASES_PATH.format(genome=genome)).exists()
    occupancy_present = (
        ctx.data_root / OCCUPANCY_PATH.format(genome=genome)).exists()
    measurements = read_measurements(ctx.data_root, genome)
    topoisomerases = read_topoisomerases(ctx.data_root, genome)
    occupancy_rows = read_occupancy(ctx.data_root, genome)
    region_ids = [region["region_id"] for region in regions]
    torsion_rows = build_torsion_rows(
        genome, region_ids, measurements, topoisomerases,
        measurement_table_present=measurement_present,
        topo_table_present=topo_present,
    )
    occupancy_candidates = build_occupancy_rows(
        genome, region_ids, occupancy_rows, table_present=occupancy_present,
    )
    interface_rows = torsion_rows + occupancy_candidates

    outdir = ctx.out_root / MODULE_ID / genome
    feature_path = outdir / "architectural_features.tsv"
    candidate_path = outdir / "topology_candidates.tsv"
    extended_path = outdir / "architecture_components.tsv"
    torsion_path = outdir / "torsion_context.tsv"
    occupancy_path = outdir / "occupancy_context.tsv"
    interface_path = outdir / "component_candidates.tsv"
    contracts_path = outdir / "component_contracts.tsv"
    _write_tsv(feature_path, features, FEATURE_FIELDS)
    _write_tsv(candidate_path, candidates, CANDIDATE_FIELDS)
    _write_tsv(extended_path, extended, EXTENDED_FIELDS)
    _write_tsv(torsion_path, torsion_rows, TORSION_FIELDS)
    _write_tsv(occupancy_path, occupancy_candidates, OCCUPANCY_FIELDS)
    _write_tsv(interface_path, interface_rows, INTERFACE_CANDIDATE_FIELDS)
    _write_tsv(contracts_path, contracts_as_rows(), CONTRACT_FIELDS)
    ctx.results[MODULE_ID] = [outdir]

    feature_status = Counter(row["status"] for row in features)
    candidate_status = Counter(row["status"] for row in candidates)
    extended_status = Counter(row["status"] for row in extended)
    torsion_status = Counter(row["status"] for row in torsion_rows)
    occupancy_status = Counter(row["status"] for row in occupancy_candidates)
    warnings = [
        "No se mide supercoiling ni ΔLk; los candidatos son proxies de "
        "secuencia.",
        "Proteínas arquitectónicas, topoisomerasas, loops y roadblock quedan "
        "not_checked: no hay datos de ocupación en la entrada.",
        "Las ventanas se truncan en los bordes del contig; no se envuelve "
        "circularmente.",
        "architecture_components.tsv contiene proxies declarados (G4, "
        "repeticiones, fase); no son mediciones ni evidencia de loop.",
        "torsion_context.tsv y occupancy_context.tsv son interfaces: sin "
        "mediciones declaradas no estiman nada.",
    ]
    if not seqs:
        warnings.append(
            f"Sin secuencia para {genome}: todas las features quedan "
            "not_checked.")
    if not measurement_present:
        warnings.append(
            "Sin regulation/<genoma>/torsion_measurements.tsv: ΔLk y "
            "topoisomerasas quedan not_checked.")
    if not occupancy_present:
        warnings.append(
            "Sin regulation/<genoma>/occupancy.tsv: roadblock queda "
            "not_checked.")
    if truncated:
        warnings.append(
            f"{truncated} ventana(s) truncada(s) o demasiado corta(s).")

    return ModuleResult(
        MODULE_ID, True,
        outputs={
            "features": feature_path,
            "candidates": candidate_path,
            "extended_features": extended_path,
            "torsion": torsion_path,
            "occupancy": occupancy_path,
            "component_candidates": interface_path,
            "component_contracts": contracts_path,
        },
        metrics={
            "regions": len(regions),
            "features": len(features),
            "candidates": len(candidates),
            "feature_candidate": feature_status.get(STATUS_CANDIDATE, 0),
            "feature_no_evidence": feature_status.get(STATUS_NO_EVIDENCE, 0),
            "feature_not_checked": feature_status.get(STATUS_NOT_CHECKED, 0),
            "candidate": candidate_status.get(STATUS_CANDIDATE, 0),
            "no_evidence": candidate_status.get(STATUS_NO_EVIDENCE, 0),
            "not_checked": candidate_status.get(STATUS_NOT_CHECKED, 0),
            "extended_features": len(extended),
            "extended_candidate": extended_status.get(STATUS_CANDIDATE, 0),
            "extended_no_evidence": extended_status.get(
                STATUS_NO_EVIDENCE, 0),
            "extended_not_checked": extended_status.get(
                STATUS_NOT_CHECKED, 0),
            "torsion_candidate": torsion_status.get(STATUS_CANDIDATE, 0),
            "torsion_not_checked": torsion_status.get(STATUS_NOT_CHECKED, 0),
            "occupancy_candidate": occupancy_status.get(STATUS_CANDIDATE, 0),
            "occupancy_no_evidence": occupancy_status.get(
                STATUS_NO_EVIDENCE, 0),
            "occupancy_not_checked": occupancy_status.get(
                STATUS_NOT_CHECKED, 0),
            "torsion_table_present": measurement_present,
            "topoisomerase_table_present": topo_present,
            "occupancy_table_present": occupancy_present,
            "component_contracts": len(contracts_as_rows()),
            "sequence_available": bool(seqs),
            "window": params["window"],
            "min_at": params["min_at"],
            "min_a_tract": params["min_a_tract"],
            "sequence_source": provenance.get("path", ""),
        },
        warnings=warnings,
    )


def status_fn(data_root: Path) -> ModuleStatus:
    """Disponible solo si hay al menos un genoma con regiones."""
    regulation = data_root / "regulation"
    if not regulation.exists():
        return ModuleStatus(False, ("Falta data/regulation/.",))
    with_regions: list[str] = []
    for directory in sorted(regulation.iterdir()):
        if not directory.is_dir():
            continue
        if (directory / "operons.tsv").exists() or \
                (directory / "genes.tsv").exists():
            with_regions.append(directory.name)
    if not with_regions:
        return ModuleStatus(
            False,
            ("Sin operons.tsv ni genes.tsv en regulation/<genoma>/.",),
        )
    return ModuleStatus(True, detail={
        "hint": "requiere regiones (operones o genes) y, si existe, secuencia",
        "genomes_with_regions": len(with_regions),
        "examples": with_regions[:5],
        "sequence_optional": True,
    })


def selftest_fn() -> str:
    """Autoprueba rápida con secuencia sintética; sin red ni datos reales."""
    # Tres A-tracts separados 10 pb: fase coherente con periodo 10.5.
    phased = "AAAA" + "CGCGCG" + "AAAA" + "CGCGCG" + "AAAA"
    values = sequence_features(phased, min_at=0.40, min_a_tract=4)
    assert values["a_tract_count"] == 3
    assert values["curvature_proxy"] is not None
    assert values["curvature_proxy"] > 0.90

    # GC skew con signo: G-rich da positivo y su reverse-complement negativo.
    g_rich = sequence_features("GGGGGGGGCC", min_a_tract=4)
    c_rich = sequence_features(_revcomp("GGGGGGGGCC"), min_a_tract=4)
    assert g_rich["gc_skew"] is not None and g_rich["gc_skew"] > 0.0
    assert c_rich["gc_skew"] is not None and c_rich["gc_skew"] < 0.0

    rows = topology_candidates("demo", "r1", values, checked=True,
                               min_at=0.40, min_a_tract=4)
    assert {row["status"] for row in rows} <= set(STATUSES)
    assert any(row["mechanism"] == "intrinsic_curvature"
               and row["status"] == STATUS_CANDIDATE for row in rows)
    assert any(row["mechanism"] == "supercoiling_delta_lk"
               and row["status"] == STATUS_NOT_CHECKED for row in rows)
    unchecked = topology_candidates("demo", "r1", None, checked=False,
                                    reason="sin_secuencia")
    assert all(row["status"] == STATUS_NOT_CHECKED for row in unchecked)
    return "features sintéticas OK: A-tracts/fase, GC skew y estados " \
           "candidate/no_evidence/not_checked"


MODULE = Module(
    id=MODULE_ID,
    name="Topología y arquitectura del ADN (features)",
    summary="Features de secuencia por ventana regulatoria y candidatos "
            "topológicos explícitos; no mide supercoiling.",
    order=49,
    category="regulación",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("genes", "operons"),
    options=_OPTIONS,
    docs="modules/dna_topology/README.md",
    input_kind="genome",
    run_label="Calcular arquitectura del ADN",
    produces=("dna_topology_features", "dna_topology_candidates"),
    deliverable="dna_topology_features",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por 200 regiones (solo secuencia)",
)
