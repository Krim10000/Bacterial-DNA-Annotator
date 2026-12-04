"""Geometría de pares de sitios para ``dna_loop``.

Un par geométricamente compatible es un **loop candidato**, nunca un loop
demostrado. El módulo no mide ocupación, no simula la energía del loop y no
infiere un efecto regulatorio. Solo calcula:

- distancia entre centros de sitios;
- orientación relativa y disposición (tandem/convergente/divergente);
- fase helicoidal con período 10.5 pb y desviación a un giro entero/medio;
- compatibilidad geométrica declarada.

LacI O1/O2/O3 es un caso de estudio, no un set de entrenamiento.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import Any, Iterable

from modules.dna_topology.tableio import norm_strand, read_tsv, to_int

STATUS_CANDIDATE = "candidate"
STATUS_NO_EVIDENCE = "no_evidence"
STATUS_NOT_CHECKED = "not_checked"
STATUSES = (STATUS_CANDIDATE, STATUS_NO_EVIDENCE, STATUS_NOT_CHECKED)

PHASE_PERIOD_BP = 10.5
PHASE_TOLERANCE_BP = 1.5
MIN_LOOP_DISTANCE_BP = 20
MAX_LOOP_DISTANCE_BP = 10000

SITE_FIELDS = (
    "genome", "site_id", "region_id", "contig", "start", "end", "strand",
    "motif", "family", "source", "evidence", "score", "status", "reason",
)

GEOMETRY_FIELDS = (
    "genome", "region_id", "site_a", "site_b", "contig", "distance_bp",
    "turns", "phase_deg", "phase_class", "same_face", "opposite_face",
    "same_face_dev_bp", "opposite_face_dev_bp", "geometry_compatible",
    "relative_orientation", "arrangement", "status", "claim_level",
    "loop_demonstrated", "metric_value", "metric_kind", "evidence", "limits",
)

EVIDENCE_FIELDS = (
    "genome", "region_id", "contig", "n_sites", "n_pairs", "candidate",
    "no_evidence", "not_checked", "status", "evidence", "limits",
)


@dataclass(frozen=True)
class Site:
    """Un sitio de ADN con coordenadas 1-based inclusive."""

    site_id: str
    region_id: str
    contig: str
    start: int
    end: int
    strand: str = "+"
    motif: str = ""
    family: str = ""
    source: str = "coordinates"
    evidence: str = "curated_coordinate"
    score: float | None = None

    @property
    def center(self) -> float:
        return (self.start + self.end) / 2.0

    def validation_error(self) -> str:
        if not self.contig:
            return "sin_contig"
        if self.start < 1 or self.end < self.start:
            return "coordenadas_invalidas"
        if self.strand not in {"+", "-"}:
            return "hebra_desconocida"
        return ""


def site_from_row(row: dict[str, Any], index: int = 0) -> Site:
    """Normaliza una fila TSV a :class:`Site`; no valida biología."""
    site_id = str(row.get("site_id") or row.get("id")
                  or f"site:{index}").strip()
    region_id = str(row.get("region_id") or row.get("operon_id") or "").strip()
    contig = str(row.get("contig") or row.get("seqid") or "").strip()
    start = to_int(row.get("start"))
    end = to_int(row.get("end"))
    try:
        score = float(row["score"]) if str(row.get("score") or "").strip() else None
    except (TypeError, ValueError):
        score = None
    return Site(
        site_id=site_id,
        region_id=region_id,
        contig=contig,
        start=start if start is not None else 0,
        end=end if end is not None else 0,
        strand=norm_strand(row.get("strand")),
        motif=str(row.get("motif") or "").strip(),
        family=str(row.get("family") or "").strip(),
        source=str(row.get("source") or "coordinates").strip(),
        evidence=str(row.get("evidence") or "curated_coordinate").strip(),
        score=score,
    )


def read_sites(path: Path) -> list[Site]:
    """Lee ``dna_sites.tsv``; ``[]`` si no existe."""
    return [site_from_row(row, index)
            for index, row in enumerate(read_tsv(path))]


def site_row(genome: str, site: Site) -> dict[str, Any]:
    reason = site.validation_error()
    return {
        "genome": genome,
        "site_id": site.site_id,
        "region_id": site.region_id,
        "contig": site.contig,
        "start": site.start,
        "end": site.end,
        "strand": site.strand,
        "motif": site.motif,
        "family": site.family,
        "source": site.source,
        "evidence": site.evidence,
        "score": site.score,
        "status": STATUS_NOT_CHECKED if reason else STATUS_CANDIDATE,
        "reason": reason,
    }


# ---------------------------------------------------------------------------
# PWM: sitios candidatos, no unión
# ---------------------------------------------------------------------------
def normalize_pwm(pwm: dict[str, Any]) -> dict[str, Any]:
    """Valida un PWM y devuelve filas normalizadas A/C/G/T."""
    matrix = pwm.get("matrix")
    if not isinstance(matrix, list) or not matrix:
        raise ValueError("PWM sin matrix")
    rows: list[dict[str, float]] = []
    for index, row in enumerate(matrix):
        if isinstance(row, dict):
            values = {base: float(row.get(base, 0.0))
                      for base in "ACGT"}
        elif isinstance(row, (list, tuple)) and len(row) == 4:
            values = {base: float(row[i]) for i, base in enumerate("ACGT")}
        else:
            raise ValueError(f"PWM fila {index} inválida")
        total = sum(values.values())
        if total <= 0:
            raise ValueError(f"PWM fila {index} sin masa")
        rows.append({base: values[base] / total for base in "ACGT"})
    name = str(pwm.get("name") or pwm.get("motif") or "pwm").strip()
    return {"name": name, "matrix": rows, "length": len(rows)}


def read_pwms(path: Path) -> list[dict[str, Any]]:
    """Lee ``dna_pwms.json``; acepta lista o ``{"pwms": [...]}``."""
    if not path.exists():
        return []
    data = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(data, dict):
        data = data.get("pwms") or []
    if not isinstance(data, list):
        return []
    out: list[dict[str, Any]] = []
    for item in data:
        if isinstance(item, dict):
            out.append(normalize_pwm(item))
    return out


def _score_window(matrix: list[dict[str, float]], seq: str,
                  pos: int) -> float | None:
    score = 0.0
    for offset, row in enumerate(matrix):
        base = seq[pos + offset]
        if base not in "ACGT":
            return None
        base_weight = max(row[base], 1e-6)
        score += math.log2(base_weight / 0.25)
    return score


def _overlap_fraction(a: Site, b: Site) -> float:
    start = max(a.start, b.start)
    end = min(a.end, b.end)
    if end < start:
        return 0.0
    overlap = end - start + 1
    return overlap / min(a.end - a.start + 1, b.end - b.start + 1)


def pwm_sites(pwm: dict[str, Any], seq: str, *, contig: str,
              region_id: str, min_score: float = 6.0,
              max_sites: int = 10, both_strands: bool = True) -> list[Site]:
    """Escanea un PWM; los hits son ``pwm_candidate``, no sitios unidos."""
    normalized = normalize_pwm(pwm) if "length" not in pwm else pwm
    matrix = normalized["matrix"]
    length = len(matrix)
    seq = "".join(ch for ch in str(seq).upper() if ch in "ACGTN")
    if len(seq) < length:
        return []
    candidates: list[Site] = []
    strands = ("+", "-") if both_strands else ("+",)
    rc = seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    for strand in strands:
        target = seq if strand == "+" else rc
        for pos in range(0, len(target) - length + 1):
            score = _score_window(matrix, target, pos)
            if score is None or score < min_score:
                continue
            candidates.append(Site(
                site_id=f"{normalized['name']}:{strand}:{pos + 1}",
                region_id=region_id,
                contig=contig,
                start=pos + 1,
                end=pos + length,
                strand=strand,
                motif=normalized["name"],
                family=normalized["name"],
                source="pwm",
                evidence="pwm_candidate",
                score=score,
            ))
    candidates.sort(key=lambda site: (site.score or 0.0), reverse=True)
    accepted: list[Site] = []
    for site in candidates:
        if any(_overlap_fraction(site, other) > 0.5
               for other in accepted):
            continue
        accepted.append(site)
        if len(accepted) >= max_sites:
            break
    return sorted(accepted, key=lambda site: (site.start, site.strand))


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn",
                                       "TGCANtgcan"))[::-1].upper()


def _window(region: dict[str, Any], seqs: dict[str, str],
            window: int) -> tuple[str, int, int, str]:
    if not seqs:
        return "", 0, 0, "sin_secuencia"
    seq = seqs.get(region["contig"])
    if not seq:
        return "", 0, 0, "contig_ausente"
    strand = region["strand"]
    if strand == "+":
        anchor = region["start"] - 1
        start0 = max(0, anchor - window)
        return seq[start0:anchor], start0, anchor, ""
    if strand == "-":
        start0 = region["end"]
        end0 = min(len(seq), start0 + window)
        return _revcomp(seq[start0:end0]), start0, end0, ""
    return "", 0, 0, "hebra_desconocida"


def pwm_sites_from_regions(pwms: list[dict[str, Any]],
                           regions: list[dict[str, Any]],
                           seqs: dict[str, str], *, window: int = 200,
                           min_score: float = 6.0,
                           max_sites: int = 10) -> list[Site]:
    """Escanea PWMs en ventanas regulatorias y mapea a coordenadas genómicas."""
    sites: list[Site] = []
    for region in regions:
        chunk, start0, end0, why = _window(region, seqs, window)
        if why or not chunk:
            continue
        for pwm in pwms:
            hits = pwm_sites(
                pwm, chunk, contig=region["contig"],
                region_id=region["region_id"], min_score=min_score,
                max_sites=max_sites,
            )
            for hit in hits:
                if region["strand"] == "+":
                    start = start0 + hit.start
                    end = start0 + hit.end
                    strand = hit.strand
                else:
                    start = end0 - hit.end + 1
                    end = end0 - hit.start + 1
                    strand = "+" if hit.strand == "-" else "-"
                sites.append(Site(
                    site_id=f"{region['region_id']}:{hit.site_id}",
                    region_id=region["region_id"],
                    contig=region["contig"],
                    start=start,
                    end=end,
                    strand=strand,
                    motif=hit.motif,
                    family=hit.family,
                    source="pwm",
                    evidence="pwm_candidate",
                    score=hit.score,
                ))
    return sites


# ---------------------------------------------------------------------------
# Fase y geometría
# ---------------------------------------------------------------------------
def helical_phase(distance_bp: float, *, period: float = PHASE_PERIOD_BP,
                  tolerance_bp: float = PHASE_TOLERANCE_BP) -> dict[str, Any]:
    """Fase helicoidal de una distancia; no es una energía de loop."""
    if period <= 0:
        raise ValueError("period debe ser > 0")
    if tolerance_bp < 0:
        raise ValueError("tolerance_bp debe ser >= 0")
    if distance_bp < 0:
        raise ValueError("distance_bp debe ser >= 0")
    turns = float(distance_bp) / period
    fraction = turns - math.floor(turns)
    phase_deg = 360.0 * fraction
    nearest_turn = round(turns)
    same_dev = abs(float(distance_bp) - nearest_turn * period)
    half_turn = round(turns - 0.5) + 0.5
    opposite_dev = abs(float(distance_bp) - half_turn * period)
    same_face = same_dev <= tolerance_bp
    opposite_face = opposite_dev <= tolerance_bp
    if same_face:
        phase_class = "same_face"
    elif opposite_face:
        phase_class = "opposite_face"
    else:
        phase_class = "intermediate"
    return {
        "distance_bp": float(distance_bp),
        "turns": turns,
        "phase_deg": phase_deg,
        "phase_class": phase_class,
        "same_face": same_face,
        "opposite_face": opposite_face,
        "same_face_dev_bp": same_dev,
        "opposite_face_dev_bp": opposite_dev,
        "geometry_compatible": same_face or opposite_face,
    }


def relative_orientation(a: Site, b: Site) -> str:
    if a.contig != b.contig:
        return "different_contig"
    if a.strand not in {"+", "-"} or b.strand not in {"+", "-"}:
        return "unknown"
    return "same" if a.strand == b.strand else "inverted"


def arrangement(a: Site, b: Site) -> str:
    if a.contig != b.contig:
        return "different_contig"
    if a.strand not in {"+", "-"} or b.strand not in {"+", "-"}:
        return "unknown"
    left, right = (a, b) if a.start <= b.start else (b, a)
    if left.end >= right.start:
        return "overlapping"
    if left.strand == right.strand:
        return "tandem"
    if left.strand == "+" and right.strand == "-":
        return "convergent"
    if left.strand == "-" and right.strand == "+":
        return "divergent"
    return "unknown"


def pair_geometry(a: Site, b: Site, *, period: float = PHASE_PERIOD_BP,
                  tolerance_bp: float = PHASE_TOLERANCE_BP,
                  min_distance_bp: float = MIN_LOOP_DISTANCE_BP,
                  max_distance_bp: float = MAX_LOOP_DISTANCE_BP,
                  required_orientation: str = "any") -> dict[str, Any]:
    """Geometría de un par; ``claim_level`` siempre es ``geometry_only``."""
    if required_orientation not in {"any", "same", "inverted"}:
        raise ValueError(
            f"required_orientation inválida: {required_orientation!r}")
    base = {
        "region_id": a.region_id or b.region_id,
        "site_a": a.site_id,
        "site_b": b.site_id,
        "contig": a.contig,
        "distance_bp": None,
        "turns": None,
        "phase_deg": None,
        "phase_class": "",
        "same_face": None,
        "opposite_face": None,
        "same_face_dev_bp": None,
        "opposite_face_dev_bp": None,
        "geometry_compatible": None,
        "relative_orientation": "unknown",
        "arrangement": "unknown",
        "status": STATUS_NOT_CHECKED,
        "claim_level": "geometry_only",
        "loop_demonstrated": "no",
        "metric_value": None,
        "metric_kind": "bp_to_nearest_helical_match",
        "evidence": "",
        "limits": ("Solo geometría; sin ensayo de looping no se afirma un "
                   "loop. No demuestra ocupación ni efecto regulatorio."),
    }
    for site, label in ((a, "sitio_a"), (b, "sitio_b")):
        reason = site.validation_error()
        if reason:
            base["evidence"] = f"{label} no usable: {reason}."
            return base
    if a.contig != b.contig:
        base["evidence"] = ("Sitios en contigs distintos: no se puede "
                            "calcular una distancia física.")
        return base

    distance = abs(b.center - a.center)
    orientation = relative_orientation(a, b)
    arrange = arrangement(a, b)
    phase = helical_phase(distance, period=period,
                          tolerance_bp=tolerance_bp)
    base.update({
        "distance_bp": distance,
        "turns": phase["turns"],
        "phase_deg": phase["phase_deg"],
        "phase_class": phase["phase_class"],
        "same_face": phase["same_face"],
        "opposite_face": phase["opposite_face"],
        "same_face_dev_bp": phase["same_face_dev_bp"],
        "opposite_face_dev_bp": phase["opposite_face_dev_bp"],
        "geometry_compatible": phase["geometry_compatible"],
        "relative_orientation": orientation,
        "arrangement": arrange,
        "metric_value": min(phase["same_face_dev_bp"],
                            phase["opposite_face_dev_bp"]),
    })
    if distance <= 0:
        base["evidence"] = "Sitios sin distancia positiva."
        base["status"] = STATUS_NO_EVIDENCE
        return base
    if distance < min_distance_bp or distance > max_distance_bp:
        base["evidence"] = (
            f"Distancia {distance:.1f} pb fuera de "
            f"[{min_distance_bp:.0f}, {max_distance_bp:.0f}] pb.")
        base["status"] = STATUS_NO_EVIDENCE
        return base
    if required_orientation in {"same", "inverted"} and \
            orientation != required_orientation:
        base["evidence"] = (
            f"Orientación relativa {orientation}; se requería "
            f"{required_orientation}.")
        base["status"] = STATUS_NO_EVIDENCE
        return base
    if not phase["geometry_compatible"]:
        base["evidence"] = (
            f"Fase {phase['phase_deg']:.1f}° no está dentro de "
            f"±{tolerance_bp} pb de un giro entero ni medio.")
        base["status"] = STATUS_NO_EVIDENCE
        return base

    base["status"] = STATUS_CANDIDATE
    base["evidence"] = (
        f"Distancia {distance:.1f} pb = {phase['turns']:.3f} giros; "
        f"fase {phase['phase_deg']:.1f}°; {phase['phase_class']}; "
        f"orientación {orientation}; disposición {arrange}; "
        f"desviación {base['metric_value']:.2f} pb. Compatibilidad "
        "geométrica solamente; no demuestra loop."
    )
    return base


def loop_pairs(sites: Iterable[Site], *, period: float = PHASE_PERIOD_BP,
               tolerance_bp: float = PHASE_TOLERANCE_BP,
               min_distance_bp: float = MIN_LOOP_DISTANCE_BP,
               max_distance_bp: float = MAX_LOOP_DISTANCE_BP,
               required_orientation: str = "any",
               max_pairs: int = 500) -> tuple[list[dict[str, Any]], int]:
    """Pares dentro de la misma región (o contig); devuelve filas y truncados."""
    groups: dict[str, list[Site]] = {}
    for site in sites:
        key = site.region_id or site.contig
        groups.setdefault(key, []).append(site)
    rows: list[dict[str, Any]] = []
    truncated = 0
    for key in sorted(groups):
        group = sorted(groups[key], key=lambda site: (site.start, site.end))
        for a, b in combinations(group, 2):
            if len(rows) >= max_pairs:
                truncated += 1
                continue
            rows.append(pair_geometry(
                a, b, period=period, tolerance_bp=tolerance_bp,
                min_distance_bp=min_distance_bp,
                max_distance_bp=max_distance_bp,
                required_orientation=required_orientation,
            ))
    return rows, truncated


def region_evidence(genome: str, regions: list[dict[str, Any]],
                    sites: list[Site],
                    geometry_rows: list[dict[str, Any]]) -> list[
                        dict[str, Any]]:
    """Estado por región; sin dos sitios es ``not_checked``.

    También emite una fila para grupos de sitios cuyo ``region_id`` no aparece
    en ``regions`` (p. ej. ``dna_sites.tsv`` con una región no anotada).
    """
    by_region_sites: dict[str, list[Site]] = {}
    for site in sites:
        if site.validation_error():
            continue
        by_region_sites.setdefault(site.region_id, []).append(site)
    by_region_rows: dict[str, list[dict[str, Any]]] = {}
    for row in geometry_rows:
        by_region_rows.setdefault(str(row.get("region_id") or ""),
                                  []).append(row)

    def _row(region_id: str, contig: str,
             region_sites: list[Site],
             rows: list[dict[str, Any]]) -> dict[str, Any]:
        statuses = [str(row.get("status") or "") for row in rows]
        status = (STATUS_NOT_CHECKED if len(region_sites) < 2
                  else STATUS_CANDIDATE if STATUS_CANDIDATE in statuses
                  else STATUS_NO_EVIDENCE)
        if len(region_sites) < 2:
            evidence = (f"{len(region_sites)} sitio(s); se necesitan >= 2 "
                        "para calcular geometría.")
        else:
            evidence = (
                f"{len(region_sites)} sitios, {len(rows)} par(es); "
                f"candidate={statuses.count(STATUS_CANDIDATE)}, "
                f"no_evidence={statuses.count(STATUS_NO_EVIDENCE)}, "
                f"not_checked={statuses.count(STATUS_NOT_CHECKED)}."
            )
        return {
            "genome": genome,
            "region_id": region_id,
            "contig": contig,
            "n_sites": len(region_sites),
            "n_pairs": len(rows),
            "candidate": statuses.count(STATUS_CANDIDATE),
            "no_evidence": statuses.count(STATUS_NO_EVIDENCE),
            "not_checked": statuses.count(STATUS_NOT_CHECKED),
            "status": status,
            "evidence": evidence,
            "limits": ("Un estado candidate es geometría compatible, no un "
                       "loop demostrado; sin sitios es not_checked."),
        }

    out: list[dict[str, Any]] = []
    covered: set[str] = set()
    for region in regions:
        region_id = region["region_id"]
        covered.add(region_id)
        out.append(_row(
            region_id, region["contig"],
            by_region_sites.get(region_id, []),
            by_region_rows.get(region_id, []),
        ))
    for region_id in sorted(by_region_sites):
        if region_id in covered:
            continue
        group = by_region_sites[region_id]
        out.append(_row(
            region_id, group[0].contig, group,
            by_region_rows.get(region_id, []),
        ))
    return out
