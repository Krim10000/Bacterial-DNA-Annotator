"""Visor 2D por capas para cruzar efectos de topología del ADN.

Prototipo **fuera de la webapp**: genera SVG/HTML autocontenidos a partir de
un caso (sintético o documentado) o de las tablas de salida de
``dna_topology``, ``dna_architectural`` y ``dna_loop``.

Qué es: un eje de coordenadas con pistas de arquitectura, NAPs, torsión,
roadblock y arcos de loops. Qué no es: un modelo físico de bending/twisting,
un genome browser completo ni una prueba de que un loop exista.

Uso CLI::

    python -m modules.dna_topology.view2d --demo docs/examples/dna_topology_view
    python -m modules.dna_topology.view2d --from-modules out ecoli_k12 REGION --out salida
"""
from __future__ import annotations

import argparse
import html
import json
import math
from pathlib import Path
from typing import Any, Iterable

from .tableio import read_tsv

STATUS_COLORS = {
    "candidate": "#1b7f3a",
    "no_evidence": "#b7791f",
    "not_checked": "#8a8f98",
}
STATUS_LABELS = {
    "candidate": "candidate",
    "no_evidence": "no_evidence",
    "not_checked": "not_checked",
}
STATUS_ORDER = ("candidate", "no_evidence", "not_checked")

#: Herramientas evaluadas en docs/DNA_VISUALIZATION_EVALUATION.md. No se copia
#: código de ellas en este prototipo; solo se citan como alternativas.
EVALUATED_TOOLS = (
    "webapp/browser.py (navegador 2D del proyecto)",
    "JBrowse 2",
    "IGV",
    "Circos",
    "pyCirclize",
    "py3Dmol / stmol",
    "NGL",
    "Mol*",
    "DNAshapeR",
    "Curves+ / 3DNA / DSSR",
    "MACS2 / HOMER / deepTools / IDR",
    "HiC-Pro / cooler / Juicer / Mustache",
    "oxDNA / cgDNA / 3SPN2",
)

CREDITS = (
    "Prototipo inspirado en el navegador 2D del proyecto "
    "(webapp/browser.py), sin copiar su código.",
    "LacI O1: coordenada verificada en docs/INTERGENIC_MOTIF_SCAN.md "
    "(PDB 1JWL); O2/O3 no se inventan.",
    "Sin código de terceros. Herramientas evaluadas: "
    + ", ".join(EVALUATED_TOOLS) + ".",
)


def _esc(value: Any) -> str:
    return html.escape(str(value if value is not None else ""), quote=True)


def _status(value: Any) -> str:
    text = str(value or "").strip()
    return text if text in STATUS_COLORS else "not_checked"


def _color(value: Any) -> str:
    return STATUS_COLORS[_status(value)]


def _float(value: Any) -> float | None:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return None


# ---------------------------------------------------------------------------
# Casos
# ---------------------------------------------------------------------------
def demo_case() -> dict[str, Any]:
    """Caso sintético controlado; no son datos biológicos reales."""
    return {
        "case_id": "synthetic_demo",
        "label": "Caso sintético controlado",
        "note": ("Datos inventados para mostrar el visor; no son una medición "
                 "biológica."),
        "genome": "demo_genome",
        "contig": "chr_demo",
        "contig_len": 5000,
        "view_start": 1900,
        "view_end": 2300,
        "region_id": "region_demo",
        "region_start": 2000,
        "region_end": 2200,
        "architecture": {
            "status": "candidate",
            "thresholds_met": "a_tract_phase_coherence,inverted_repeat_pairs",
            "a_tract_count_ext": 3,
            "g4_motif_count": 2,
            "curvature_proxy": 0.82,
            "bendability_proxy": 0.41,
            "note": "proxy de secuencia, no medición",
        },
        "naps": [
            {"factor": "H-NS", "presence": "candidate",
             "occupancy": "candidate", "binding": "no_evidence",
             "evidence": "ChIP sintético; no es unión sitio-específica"},
            {"factor": "Fis", "presence": "candidate",
             "occupancy": "not_checked", "binding": "not_checked",
             "evidence": "presencia candidata; sin ocupación"},
            {"factor": "HU", "presence": "no_evidence",
             "occupancy": "not_checked", "binding": "not_checked",
             "evidence": "no aparece en la tabla sintética"},
        ],
        "torsion": {
            "status": "candidate",
            "metric_value": -6.0,
            "metric_kind": "delta_lk_measured",
            "method": "synthetic_demo",
            "evidence": "ΔLk=-6 (dato sintético, no real)",
        },
        "occupancy": [
            {"factor": "RNAP", "status": "no_evidence",
             "evidence": "ocupación ChIP sintética; roadblock no demostrado"},
        ],
        "genes": [
            {"gene_id": "g1", "name": "genA", "start": 1850, "end": 1980,
             "strand": "+"},
            {"gene_id": "g2", "name": "genB", "start": 2220, "end": 2380,
             "strand": "-"},
        ],
        "sites": {
            "s1": {"start": 2040, "end": 2060, "strand": "-"},
            "s2": {"start": 2061, "end": 2081, "strand": "+"},
        },
        "loops": [
            {"site_a": "s1", "site_b": "s2", "status": "candidate",
             "distance_bp": 21.0, "phase_deg": 0.0, "turns": 2.0,
             "claim_level": "geometry_only",
             "evidence": "21 pb = 2 giros; geometría compatible"},
        ],
        "missing_sites": [],
        "sources": [
            "Caso sintético generado por view2d.demo_case()",
            "Estados y límites de dna_topology/dna_architectural/dna_loop",
        ],
    }


def laci_case() -> dict[str, Any]:
    """Caso documentado LacI: O1 localizado, O2/O3 not_located.

    No inventa coordenadas. Solo O1 tiene coordenada verificada en el
    repositorio (PDB 1JWL). El visor muestra ``not_checked`` para O2/O3.
    """
    return {
        "case_id": "laci_documented",
        "label": "Caso documentado LacI O1/O2/O3",
        "note": ("O1 tiene coordenada verificada; O2/O3 no están localizados "
                 "en este repositorio. No se inventan."),
        "genome": "ecoli_k12",
        "contig": "NC_000913.3",
        "contig_len": 4641652,
        "view_start": 366150,
        "view_end": 366550,
        "region_id": "lacZYA",
        "region_start": 366250,
        "region_end": 366450,
        "architecture": {
            "status": "not_checked",
            "thresholds_met": "",
            "note": "sin ventana de secuencia en este ejemplo",
        },
        "naps": [],
        "torsion": {
            "status": "not_checked", "metric_value": None,
            "metric_kind": "none", "method": "",
            "evidence": "sin medición de ΔLk",
        },
        "occupancy": [],
        "genes": [
            {"gene_id": "lacZ", "name": "lacZ", "start": 366305,
             "end": 366400, "strand": "-"},
        ],
        "sites": {
            "lacO1": {"start": 366323, "end": 366343, "strand": "-"},
        },
        "loops": [],
        "missing_sites": [
            {"site_id": "lacO2", "reason": "coordenada no verificada"},
            {"site_id": "lacO3", "reason": "coordenada no verificada"},
        ],
        "sources": [
            "modules/dna_loop/case_laci.json",
            "docs/INTERGENIC_MOTIF_SCAN.md (PDB 1JWL)",
        ],
    }


def laci_loop_case() -> dict[str, Any]:
    """Caso LacI con O1/O2/O3 derivados de O1 y de offsets documentados.

    O1 está verificado (366323–366343, PDB 1JWL). O2 y O3 se derivan aplicando
    los desplazamientos documentados: O2 ~401 pb corriente abajo de O1 y O3
    ~92 pb corriente arriba. No se verificaron base a base; por eso se marcan
    como ``derived`` y la orientación de O2/O3 queda sin verificar.
    """
    o1_start, o1_end = 366323, 366343
    o1_center = (o1_start + o1_end) / 2.0
    o2_center = o1_center - 401.0
    o3_center = o1_center + 92.0
    o2_start, o2_end = int(o2_center - 10), int(o2_center + 10)
    o3_start, o3_end = int(o3_center - 10), int(o3_center + 10)

    def loop(a: str, b: str, distance: float) -> dict[str, Any]:
        turns = distance / 10.5
        frac = turns - math.floor(turns)
        return {
            "site_a": a, "site_b": b,
            "status": "no_evidence",
            "distance_bp": distance,
            "phase_deg": 360.0 * frac,
            "turns": turns,
            "claim_level": "literature_documented_geometry_not_evidence",
            "evidence_kind": "literature_documented",
            "evidence": (
                f"Loop documentado en la literatura (LacI {a}-{b}, ~{distance:.0f} pb); "
                "la geometría simple con período 10.5 pb y tolerancia 1.5 pb da "
                "fase intermedia, no compatible. La geometría no refuta el loop."
            ),
        }

    return {
        "case_id": "laci_documented_loop",
        "label": "LacI O1–O2/O1–O3: loop documentado",
        "note": ("O1 verificado; O2/O3 derivados de offsets documentados "
                 "(O1–O2 ~401 pb; O1–O3 ~92 pb). La geometría simple da "
                 "no_evidence; el loop es evidencia de literatura, no del "
                 "modelo geométrico."),
        "genome": "ecoli_k12",
        "contig": "NC_000913.3",
        "contig_len": 4641652,
        "view_start": 365800,
        "view_end": 366550,
        "region_id": "lacZYA",
        "region_start": 366250,
        "region_end": 366450,
        "architecture": {
            "status": "not_checked",
            "thresholds_met": "",
            "note": "sin ventana de secuencia en este ejemplo",
        },
        "naps": [],
        "torsion": {
            "status": "not_checked", "metric_value": None,
            "metric_kind": "none", "method": "",
            "evidence": "sin medición de ΔLk",
        },
        "promoter": {
            "start": 366334, "end": 366394,
            "label": "RNAP / P_lac",
            "strand": "-",
            "tss": 366344,
            "evidence": "approx_from_O1_plus11",
            "note": ("promotor aproximado derivado de O1 +11; no verificado "
                     "base a base"),
        },
        "repressor": {"name": "LacI", "sites": ["lacO1", "lacO2", "lacO3"]},
        "occupancy": [],
        "genes": [
            {"gene_id": "lacZ", "name": "lacZ", "start": 361249,
             "end": 366305, "strand": "-"},
            {"gene_id": "lacI", "name": "lacI", "start": 366428,
             "end": 368420, "strand": "-"},
        ],
        "sites": {
            "lacO1": {"start": o1_start, "end": o1_end, "strand": "-",
                      "evidence": "curated_coordinate"},
            "lacO2": {"start": o2_start, "end": o2_end, "strand": "",
                      "evidence": "derived_from_documented_offsets"},
            "lacO3": {"start": o3_start, "end": o3_end, "strand": "",
                      "evidence": "derived_from_documented_offsets"},
        },
        "loops": [
            loop("lacO1", "lacO2", 401.0),
            loop("lacO1", "lacO3", 92.0),
        ],
        "missing_sites": [],
        "sources": [
            "O1: docs/INTERGENIC_MOTIF_SCAN.md (PDB 1JWL), 366323–366343",
            "O2/O3: derivados de O1 con offsets documentados O1–O2 ~401 pb y "
            "O1–O3 ~92 pb; no verificados base a base",
            "Promotor/RNAP: aproximado a partir de O1 +11 (TSS ~366344); no "
            "verificado base a base",
            "Literatura: Oehler et al. 1990; Schleif 1992",
        ],
    }


# ---------------------------------------------------------------------------
# Carga desde las tablas de los módulos
# ---------------------------------------------------------------------------
def _rows(path: Path) -> list[dict[str, str]]:
    return read_tsv(path)


def _rows_by(path: Path, key: str, value: str) -> list[dict[str, str]]:
    return [row for row in _rows(path)
            if str(row.get(key) or "").strip() == value]


def _first(path: Path, key: str, value: str) -> dict[str, str]:
    rows = _rows_by(path, key, value)
    return rows[0] if rows else {}


def _site_coords(loop_dir: Path) -> dict[str, dict[str, int]]:
    out: dict[str, dict[str, int]] = {}
    for row in _rows(loop_dir / "loop_sites.tsv"):
        site_id = str(row.get("site_id") or "").strip()
        try:
            start = int(float(row.get("start") or 0))
            end = int(float(row.get("end") or 0))
        except (TypeError, ValueError):
            continue
        if site_id and start > 0 and end >= start:
            out[site_id] = {"start": start, "end": end}
    return out


def _gene_rows(data_root: Path | None, genome: str,
               contig: str) -> list[dict[str, Any]]:
    if data_root is None:
        return []
    path = Path(data_root) / "regulation" / genome / "genes.tsv"
    rows: list[dict[str, Any]] = []
    for row in _rows(path):
        if str(row.get("contig") or "") != contig:
            continue
        try:
            start = int(float(row.get("start") or 0))
            end = int(float(row.get("end") or 0))
        except (TypeError, ValueError):
            continue
        if start < 1 or end < start:
            continue
        rows.append({
            "gene_id": row.get("gene_id") or row.get("locus_tag") or "",
            "name": row.get("gene_name") or row.get("locus_tag") or "",
            "start": start, "end": end,
            "strand": row.get("strand") or "",
        })
    return rows


def load_case_from_modules(out_root: Path, genome: str, region_id: str,
                           data_root: Path | None = None) -> dict[str, Any]:
    """Construye un caso del visor a partir de las tablas de los módulos."""
    out_root = Path(out_root)
    topo = out_root / "dna_topology" / genome
    arch = out_root / "dna_architectural" / genome
    loop = out_root / "dna_loop" / genome

    base = _first(topo / "architectural_features.tsv", "region_id", region_id)
    ext = _first(topo / "architecture_components.tsv", "region_id", region_id)
    nap_ctx = _first(arch / "nap_context.tsv", "region_id", region_id)
    nap_cands = _rows_by(arch / "nap_candidates.tsv", "region_id", region_id)
    torsion = _rows_by(topo / "torsion_context.tsv", "region_id", region_id)
    occupancy = _rows_by(topo / "occupancy_context.tsv", "region_id",
                         region_id)
    loops = _rows_by(loop / "loop_geometry.tsv", "region_id", region_id)
    coords = _site_coords(loop)

    contig = base.get("contig") or nap_ctx.get("contig") or ""
    try:
        region_start = int(float(base.get("start") or
                                 nap_ctx.get("start") or 1))
        region_end = int(float(base.get("end") or
                               nap_ctx.get("end") or region_start + 200))
    except (TypeError, ValueError):
        region_start, region_end = 1, 200
    view_start = max(0, region_start - 300)
    view_end = region_end + 300

    factors: set[str] = set()
    if nap_ctx.get("nap_factors_present"):
        factors.update(part.strip() for part in
                       str(nap_ctx["nap_factors_present"]).split(",")
                       if part.strip())
    naps: list[dict[str, Any]] = []
    for factor in sorted(factors):
        rows = [row for row in nap_cands
                if str(row.get("factor") or "") == factor]
        by_mech = {str(row.get("mechanism") or ""): row for row in rows}
        naps.append({
            "factor": factor,
            "presence": (by_mech.get("nap_presence") or {}).get(
                "status", "not_checked"),
            "occupancy": (by_mech.get("nap_occupancy") or {}).get(
                "status", "not_checked"),
            "binding": (by_mech.get("nap_binding") or {}).get(
                "status", "not_checked"),
            "evidence": (by_mech.get("nap_binding") or {}).get(
                "evidence", ""),
        })
    if not naps and nap_ctx:
        naps.append({
            "factor": "NAPs",
            "presence": nap_ctx.get("presence_status", "not_checked"),
            "occupancy": nap_ctx.get("occupancy_status", "not_checked"),
            "binding": nap_ctx.get("binding_status", "not_checked"),
            "evidence": nap_ctx.get("evidence", ""),
        })

    torsion_row = next((row for row in torsion
                        if row.get("mechanism") == "supercoiling_delta_lk"),
                       {})
    occupancy_row = next((row for row in occupancy
                          if row.get("mechanism") == "roadblock_occupancy"),
                         {})
    loop_rows: list[dict[str, Any]] = []
    for row in loops:
        a = str(row.get("site_a") or "")
        b = str(row.get("site_b") or "")
        if a not in coords or b not in coords:
            continue
        loop_rows.append({
            "site_a": a, "site_b": b,
            "status": row.get("status", "not_checked"),
            "distance_bp": _float(row.get("distance_bp")),
            "phase_deg": _float(row.get("phase_deg")),
            "turns": _float(row.get("turns")),
            "claim_level": row.get("claim_level", "geometry_only"),
            "evidence": row.get("evidence", ""),
        })

    architecture = {
        "status": base.get("status") or ext.get("status") or "not_checked",
        "thresholds_met": ext.get("thresholds_met", ""),
        "a_tract_count_ext": ext.get("a_tract_count_ext", ""),
        "g4_motif_count": ext.get("g4_motif_count", ""),
        "curvature_proxy": base.get("curvature_proxy", ""),
        "bendability_proxy": base.get("bendability_proxy", ""),
        "note": "proxy de secuencia, no medición",
    }
    contig_len = max(view_end + 500, region_end + 500)
    return {
        "case_id": f"{genome}:{region_id}",
        "label": f"{genome} · {region_id}",
        "note": "Caso construido desde las tablas de los módulos.",
        "genome": genome,
        "contig": contig,
        "contig_len": contig_len,
        "view_start": view_start,
        "view_end": view_end,
        "region_id": region_id,
        "region_start": region_start,
        "region_end": region_end,
        "architecture": architecture,
        "naps": naps,
        "torsion": {
            "status": torsion_row.get("status", "not_checked"),
            "metric_value": _float(torsion_row.get("metric_value")),
            "metric_kind": torsion_row.get("metric_kind", "none"),
            "method": torsion_row.get("evidence", ""),
            "evidence": torsion_row.get("evidence", ""),
        },
        "occupancy": [{
            "factor": "roadblock",
            "status": occupancy_row.get("status", "not_checked"),
            "evidence": occupancy_row.get("evidence", ""),
        }] if occupancy_row else [],
        "genes": _gene_rows(data_root, genome, contig),
        "sites": {site_id: {"start": value["start"],
                            "end": value["end"], "strand": ""}
                  for site_id, value in coords.items()
                  if view_start <= value["start"] <= view_end
                  or view_start <= value["end"] <= view_end},
        "loops": loop_rows,
        "missing_sites": [],
        "sources": [
            str((topo / "architectural_features.tsv").relative_to(
                out_root.parent)) if (topo / "architectural_features.tsv"
                                      ).exists() else "",
            str((topo / "torsion_context.tsv").relative_to(
                out_root.parent)) if (topo / "torsion_context.tsv"
                                      ).exists() else "",
            str((arch / "nap_context.tsv").relative_to(
                out_root.parent)) if (arch / "nap_context.tsv").exists() else "",
            str((loop / "loop_geometry.tsv").relative_to(
                out_root.parent)) if (loop / "loop_geometry.tsv").exists()
            else "",
        ],
    }


# ---------------------------------------------------------------------------
# SVG
# ---------------------------------------------------------------------------
def _x(bp: float, view_start: float, view_end: float, left: float,
       width: float) -> float:
    span = max(1.0, view_end - view_start)
    return left + (float(bp) - view_start) / span * width


def _diamond(cx: float, cy: float, r: float, color: str) -> str:
    return (f'<path d="M {cx:.1f} {cy - r:.1f} L {cx + r:.1f} {cy:.1f} '
            f'L {cx:.1f} {cy + r:.1f} L {cx - r:.1f} {cy:.1f} Z" '
            f'fill="{color}" stroke="#ffffff" stroke-width="1"/>')


def _nice_scale(span_bp: float, target_fraction: float = 0.25) -> int:
    """Elige una distancia redonda para una barra de escala legible."""
    candidates = (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000,
                  10_000, 20_000, 50_000, 100_000, 200_000, 500_000,
                  1_000_000, 2_000_000, 5_000_000, 10_000_000)
    span = max(1.0, float(span_bp))
    target = span * max(0.01, float(target_fraction))
    return min(candidates, key=lambda bp: abs(bp - target))


def render_case_svg(case: dict[str, Any], *, width: int = 1200) -> str:
    """SVG de un caso; es un esquema, no un modelo físico."""
    height = 620
    left, right = 170, 24
    plot_w = width - left - right
    view_start = float(case.get("view_start") or 0)
    view_end = float(case.get("view_end") or view_start + 1000)
    if view_end <= view_start:
        view_end = view_start + 1000
    contig = _esc(case.get("contig"))
    title = _esc(case.get("label") or case.get("case_id"))
    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="0 0 {width} {height}" '
        f'font-family="system-ui, sans-serif" role="img" '
        f'aria-label="{title}">',
        f'<title>{title}</title>',
        f'<desc>Esquema 2D por capas. No es un modelo físico de bending o '
        f'twisting; presencia no es unión; loop candidato no es loop '
        f'demostrado.</desc>',
        f'<rect x="0" y="0" width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="18" y="26" font-size="17" font-weight="700" '
        f'fill="#1f2937">{title}</text>',
        f'<text x="18" y="45" font-size="11" fill="#6b7280">{contig} · '
        f'{_esc(case.get("genome"))} · ventana '
        f'{int(view_start):,}–{int(view_end):,} pb</text>',
    ]

    # Eje
    axis_y = 78
    out.append(f'<line x1="{left}" y1="{axis_y}" x2="{left + plot_w}" '
               f'y2="{axis_y}" stroke="#9ca3af" stroke-width="1"/>')
    step = max(50, int((view_end - view_start) / 10))
    tick = int(view_start // step * step)
    while tick <= view_end:
        if tick >= view_start:
            x = _x(tick, view_start, view_end, left, plot_w)
            out.append(f'<line x1="{x:.1f}" y1="{axis_y}" x2="{x:.1f}" '
                       f'y2="{axis_y + 6}" stroke="#9ca3af"/>')
            out.append(f'<text x="{x:.1f}" y="{axis_y - 6}" font-size="9" '
                       f'text-anchor="middle" fill="#6b7280">'
                       f'{tick:,}</text>')
        tick += step

    # Región
    rx0 = _x(case.get("region_start", view_start), view_start, view_end,
             left, plot_w)
    rx1 = _x(case.get("region_end", view_end), view_start, view_end,
             left, plot_w)
    out.append(f'<rect x="{rx0:.1f}" y="{axis_y + 12}" '
               f'width="{max(1.0, rx1 - rx0):.1f}" height="4" fill="#c7d2fe"/>')

    # Pista: promotor/RNAP (si existe y es aproximado)
    promoter = case.get("promoter") or {}
    if promoter:
        try:
            p_start = float(promoter.get("start"))
            p_end = float(promoter.get("end"))
        except (TypeError, ValueError):
            p_start = p_end = None
        if p_start is not None and p_end is not None and p_end > p_start:
            px0 = _x(p_start, view_start, view_end, left, plot_w)
            px1 = _x(p_end, view_start, view_end, left, plot_w)
            out.append(f'<rect x="{px0:.1f}" y="96" '
                       f'width="{max(2.0, px1 - px0):.1f}" height="12" '
                       f'rx="3" fill="#86efac" opacity="0.55" '
                       f'stroke="#15803d"/>')
            out.append(f'<text x="{px0:.1f}" y="91" font-size="9" '
                       f'fill="#166534">{_esc(promoter.get("label") or "RNAP/P")}'
                       f' (aprox.)</text>')
            tss = _float(promoter.get("tss"))
            if tss is not None:
                tx = _x(tss, view_start, view_end, left, plot_w)
                out.append(f'<line x1="{tx:.1f}" y1="94" x2="{tx:.1f}" '
                           f'y2="112" stroke="#dc2626" stroke-dasharray="3,2"/>')
                out.append(f'<text x="{tx + 3:.1f}" y="108" font-size="8" '
                           f'fill="#dc2626">TSS</text>')

    # Pista: genes
    y_genes = 118
    out.append(f'<text x="14" y="{y_genes + 4}" font-size="11" '
               f'font-weight="600" fill="#374151">Genes</text>')
    for gene in case.get("genes") or []:
        start = _float(gene.get("start"))
        end = _float(gene.get("end"))
        if start is None or end is None:
            continue
        if end < view_start or start > view_end:
            continue
        gx0 = _x(start, view_start, view_end, left, plot_w)
        gx1 = _x(end, view_start, view_end, left, plot_w)
        color = "#4a7ebb" if str(gene.get("strand")) != "-" else "#b07a3a"
        out.append(f'<rect x="{gx0:.1f}" y="{y_genes - 7}" '
                   f'width="{max(2.0, gx1 - gx0):.1f}" height="14" '
                   f'fill="{color}" rx="2"/>')
        out.append(f'<text x="{gx0:.1f}" y="{y_genes - 12}" font-size="9" '
                   f'fill="#374151">{_esc(gene.get("name") or gene.get("gene_id"))}</text>')

    # Pista: arquitectura
    y_arch = 170
    arch = case.get("architecture") or {}
    arch_status = _status(arch.get("status"))
    out.append(f'<text x="14" y="{y_arch + 4}" font-size="11" '
               f'font-weight="600" fill="#374151">Arquitectura</text>')
    out.append(f'<rect x="{rx0:.1f}" y="{y_arch - 8}" '
               f'width="{max(2.0, rx1 - rx0):.1f}" height="16" '
               f'fill="{_color(arch_status)}" opacity="0.22" rx="3"/>')
    arch_text_x = rx0 + 4
    out.append(f'<text x="{arch_text_x:.1f}" y="{y_arch + 4}" font-size="10" '
               f'fill="{_color(arch_status)}">{arch_status} · proxy de secuencia</text>')
    out.append(f'<text x="{left}" y="{y_arch + 24}" font-size="9" '
               f'fill="#4b5563">curvature_proxy='
               f'{_esc(arch.get("curvature_proxy", "NA"))} · '
               f'bendability_proxy={_esc(arch.get("bendability_proxy", "NA"))} · '
               f'thresholds={_esc(arch.get("thresholds_met", "")) or "—"}</text>')

    # Pista: NAPs
    y_nap = 216
    naps = case.get("naps") or []
    out.append(f'<text x="14" y="{y_nap + 4}" font-size="11" '
               f'font-weight="600" fill="#374151">NAPs</text>')
    if not naps:
        out.append(f'<text x="{left}" y="{y_nap + 4}" font-size="10" '
                   f'fill="#8a8f98">sin datos de NAPs</text>')
    for index, nap in enumerate(naps[:4]):
        y = y_nap + index * 26
        binding = _status(nap.get("binding"))
        out.append(f'<rect x="{rx0:.1f}" y="{y - 8}" '
                   f'width="{max(2.0, rx1 - rx0):.1f}" height="15" '
                   f'fill="{_color(binding)}" opacity="0.20" rx="3"/>')
        out.append(f'<text x="{left}" y="{y + 4}" font-size="10" '
                   f'fill="#374151">{_esc(nap.get("factor"))}</text>')
        nap_x = rx0 + 4
        out.append(f'<text x="{nap_x:.1f}" y="{y + 4}" font-size="9" '
                   f'fill="{_color(binding)}">presence='
                   f'{_status(nap.get("presence"))} · occupancy='
                   f'{_status(nap.get("occupancy"))} · binding={binding}</text>')

    # Pista: torsión
    y_tor = 216 + min(len(naps), 4) * 26 + 16
    torsion = case.get("torsion") or {}
    tor_status = _status(torsion.get("status"))
    out.append(f'<text x="14" y="{y_tor + 4}" font-size="11" '
               f'font-weight="600" fill="#374151">Torsión</text>')
    cx = _x((case.get("region_start", view_start) +
             case.get("region_end", view_end)) / 2.0,
            view_start, view_end, left, plot_w)
    out.append(_diamond(cx, y_tor, 7, _color(tor_status)))
    detail = "sin medición"
    if tor_status == "candidate":
        detail = (f"ΔLk={_esc(torsion.get('metric_value', 'NA'))} · "
                  f"{_esc(torsion.get('metric_kind', ''))}")
    out.append(f'<text x="{cx + 12:.1f}" y="{y_tor + 4}" font-size="9" '
               f'fill="{_color(tor_status)}">{detail}</text>')

    # Pista: ocupación/roadblock
    y_occ = y_tor + 34
    occupancy = case.get("occupancy") or []
    out.append(f'<text x="14" y="{y_occ + 4}" font-size="11" '
               f'font-weight="600" fill="#374151">Ocupación</text>')
    if not occupancy:
        out.append(f'<text x="{left}" y="{y_occ + 4}" font-size="10" '
                   f'fill="#8a8f98">sin datos</text>')
    for index, occ in enumerate(occupancy[:2]):
        y = y_occ + index * 22
        status = _status(occ.get("status"))
        out.append(f'<rect x="{rx0:.1f}" y="{y - 8}" '
                   f'width="{max(2.0, rx1 - rx0):.1f}" height="14" '
                   f'fill="{_color(status)}" opacity="0.20" rx="3"/>')
        out.append(f'<text x="{left}" y="{y + 4}" font-size="10" '
                   f'fill="#374151">{_esc(occ.get("factor"))}</text>')
        occ_x = rx0 + 4
        out.append(f'<text x="{occ_x:.1f}" y="{y + 4}" font-size="9" '
                   f'fill="{_color(status)}">{status} · '
                   f'{_esc(occ.get("evidence", ""))[:60]}</text>')

    # Pista: loops
    y_loop = 470
    out.append(f'<text x="14" y="{y_loop + 4}" font-size="11" '
               f'font-weight="600" fill="#374151">Loops</text>')
    sites = case.get("sites") or {}
    loops = case.get("loops") or []
    if not loops:
        out.append(f'<text x="{left}" y="{y_loop + 4}" font-size="10" '
                   f'fill="#8a8f98">sin pares evaluados o sitios insuficientes</text>')
    for index, loop in enumerate(loops[:4]):
        a = sites.get(str(loop.get("site_a"))) or {}
        b = sites.get(str(loop.get("site_b"))) or {}
        if not a or not b:
            continue
        ax = _x((float(a["start"]) + float(a["end"])) / 2.0,
                view_start, view_end, left, plot_w)
        bx = _x((float(b["start"]) + float(b["end"])) / 2.0,
                view_start, view_end, left, plot_w)
        if max(ax, bx) < left or min(ax, bx) > left + plot_w:
            continue
        status = _status(loop.get("status"))
        literature = str(loop.get("evidence_kind") or "") == "literature_documented"
        color = "#1d4ed8" if literature else _color(status)
        lift = 60 + index * 22
        path = (f'M {ax:.1f} {y_loop} Q {(ax + bx) / 2:.1f} '
                f'{y_loop - lift:.1f} {bx:.1f} {y_loop}')
        dash = "" if status == "candidate" else ' stroke-dasharray="5,4"'
        out.append(f'<path d="{path}" fill="none" stroke="{color}" '
                   f'stroke-width="2"{dash}/>')
        out.append(f'<circle cx="{ax:.1f}" cy="{y_loop}" r="3" '
                   f'fill="{color}"/>')
        out.append(f'<circle cx="{bx:.1f}" cy="{y_loop}" r="3" '
                   f'fill="{color}"/>')
        out.append(f'<text x="{ax:.1f}" y="{y_loop + 14}" font-size="9" '
                   f'fill="{color}" text-anchor="middle">'
                   f'{_esc(loop.get("site_a"))}</text>')
        out.append(f'<text x="{bx:.1f}" y="{y_loop + 14}" font-size="9" '
                   f'fill="{color}" text-anchor="middle">'
                   f'{_esc(loop.get("site_b"))}</text>')
        tag = " · literatura" if literature else ""
        phase_value = _float(loop.get("phase_deg"))
        phase_text = f"{phase_value:.1f}°" if phase_value is not None else "NA"
        distance_value = _float(loop.get("distance_bp"))
        distance_text = (f"{distance_value:.1f} pb"
                         if distance_value is not None else "NA")
        label = (f"{_esc(loop.get('site_a'))}–{_esc(loop.get('site_b'))}: "
                 f"{status} · {distance_text} · {phase_text}{tag}")
        out.append(f'<text x="{(ax + bx) / 2:.1f}" '
                   f'y="{y_loop - lift + 12:.1f}" font-size="9" '
                   f'text-anchor="middle" fill="{color}">{label}</text>')
    if case.get("missing_sites"):
        missing = ", ".join(
            f"{_esc(item.get('site_id'))} ({_esc(item.get('reason'))})"
            for item in case["missing_sites"])
        out.append(f'<text x="{left}" y="{y_loop + 26}" font-size="9" '
                   f'fill="#b7791f">No localizados: {missing}</text>')

    # Barra de escala lineal
    scale_y = 536
    bar_bp = _nice_scale(view_end - view_start)
    bar_px = max(2.0, bar_bp / max(1.0, view_end - view_start) * plot_w)
    out.append(f'<line x1="{left}" y1="{scale_y}" x2="{left + bar_px:.1f}" '
               f'y2="{scale_y}" stroke="#374151" stroke-width="2"/>')
    out.append(f'<line x1="{left}" y1="{scale_y - 5}" x2="{left}" '
               f'y2="{scale_y + 5}" stroke="#374151" stroke-width="2"/>')
    out.append(f'<line x1="{left + bar_px:.1f}" y1="{scale_y - 5}" '
               f'x2="{left + bar_px:.1f}" y2="{scale_y + 5}" '
               f'stroke="#374151" stroke-width="2"/>')
    out.append(f'<text x="{left + bar_px / 2:.1f}" y="{scale_y - 8}" '
               f'font-size="9" text-anchor="middle" fill="#374151">'
               f'{bar_bp:,} pb · escala lineal</text>')

    # Leyenda y límites
    legend_y = 565
    x = 18
    for status in STATUS_ORDER:
        out.append(f'<rect x="{x}" y="{legend_y - 10}" width="12" '
                   f'height="12" fill="{STATUS_COLORS[status]}" rx="2"/>')
        out.append(f'<text x="{x + 17}" y="{legend_y}" font-size="10" '
                   f'fill="#374151">{STATUS_LABELS[status]}</text>')
        x += 130
    out.append(f'<text x="18" y="{legend_y + 22}" font-size="9" '
               f'fill="#6b7280">Esquema 2D: no es bending/twisting físico; '
               f'los arcos son distancia genómica, no una trayectoria 3D. '
               f'Presencia ≠ unión. Loop candidato ≠ loop demostrado. '
               f'claim_level=geometry_only; azul = loop documentado en '
               f'literatura.</text>')
    out.append(f'<text x="18" y="{legend_y + 38}" font-size="8" '
               f'fill="#9ca3af">{_esc(case.get("note", ""))}</text>')
    out.append('</svg>')
    return "\n".join(out)


def _circular_polar(cx: float, cy: float, radius: float,
                    angle: float) -> tuple[float, float]:
    rad = math.radians(angle)
    return cx + radius * math.sin(rad), cy - radius * math.cos(rad)


def _circular_arc(cx: float, cy: float, radius: float, a0: float, a1: float,
                  color: str, width: float, *, dash: str = "") -> str:
    if abs(a1 - a0) < 1e-6:
        return ""
    p0 = _circular_polar(cx, cy, radius, a0)
    p1 = _circular_polar(cx, cy, radius, a1)
    large = 1 if abs(a1 - a0) > 180 else 0
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<path d="M {p0[0]:.1f} {p0[1]:.1f} A {radius:.1f} '
            f'{radius:.1f} 0 {large} 1 {p1[0]:.1f} {p1[1]:.1f}" '
            f'fill="none" stroke="{color}" stroke-width="{width}"'
            f'{dash_attr}/>')


def render_circular_case_svg(case: dict[str, Any], *,
                             size: int = 560) -> str:
    """Vista circular general: mapa genómico, no cromosoma físico doblado.

    La posición angular es la coordenada genómica. Los arcos interiores son
    loops candidatos; las marcas exteriores son estados de NAPs/torsión/
    ocupación. No simula enrollamiento ni trayectoria 3D.
    """
    width = height = max(420, int(size))
    cx = width / 2.0
    cy = height / 2.0
    radius = min(width, height) * 0.30
    contig_len = max(1.0, float(case.get("contig_len") or 1))
    region_start = float(case.get("region_start") or 0)
    region_end = float(case.get("region_end") or region_start + 1)
    region_angle0 = 360.0 * (region_start % contig_len) / contig_len
    region_angle1 = 360.0 * (region_end % contig_len) / contig_len
    if region_angle1 <= region_angle0:
        region_angle1 = 360.0
    region_mid_angle = (region_angle0 + region_angle1) / 2.0
    span_deg = max(0.0, region_angle1 - region_angle0)
    title = _esc(case.get("label") or case.get("case_id"))
    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="0 0 {width} {height}" '
        f'font-family="system-ui, sans-serif" role="img" '
        f'aria-label="{title} · vista circular">',
        f'<title>{title} · vista circular general</title>',
        '<desc>Mapa circular del contig. No es un cromosoma físico doblado ni '
        'una simulación de supercoiling; la posición angular es genómica.'
        '</desc>',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="18" y="26" font-size="15" font-weight="700" '
        f'fill="#1f2937">{title} · vista circular</text>',
        f'<text x="18" y="44" font-size="10" fill="#6b7280">'
        f'{_esc(case.get("contig"))} · {int(contig_len):,} pb · mapa '
        f'genómico, no simulación física</text>',
    ]

    # Anillo del genoma y ticks
    out.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{radius:.1f}" '
               f'fill="none" stroke="#d1d5db" stroke-width="14"/>')
    for index in range(4):
        angle = 90.0 * index
        x1, y1 = _circular_polar(cx, cy, radius - 9, angle)
        x2, y2 = _circular_polar(cx, cy, radius + 9, angle)
        out.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" '
                   f'y2="{y2:.1f}" stroke="#9ca3af" stroke-width="1"/>')
        lx, ly = _circular_polar(cx, cy, radius + 24, angle)
        label = int(contig_len * index / 4)
        out.append(f'<text x="{lx:.1f}" y="{ly:.1f}" font-size="9" '
                   f'text-anchor="middle" fill="#6b7280">{label:,}</text>')

    # Región y arquitectura
    arch_status = _status((case.get("architecture") or {}).get("status"))
    out.append(_circular_arc(cx, cy, radius, region_angle0, region_angle1,
                             _color(arch_status), 14))
    if span_deg < 2.0:
        ax, ay = _circular_polar(cx, cy, radius, region_mid_angle)
        out.append(f'<path d="M {ax:.1f} {ay - 10:.1f} L {ax + 8:.1f} '
                   f'{ay:.1f} L {ax:.1f} {ay + 10:.1f} L {ax - 8:.1f} '
                   f'{ay:.1f} Z" fill="{_color(arch_status)}"/>')
        out.append(f'<text x="{ax + 14:.1f}" y="{ay + 4:.1f}" '
                   f'font-size="9" fill="{_color(arch_status)}">'
                   f'región {int(region_start):,}–{int(region_end):,}</text>')

    # NAPs: arcos exteriores
    naps = case.get("naps") or []
    for index, nap in enumerate(naps[:4]):
        r = radius + 18 + index * 9
        status = _status(nap.get("binding"))
        out.append(_circular_arc(cx, cy, r, region_angle0, region_angle1,
                                 _color(status), 6, dash="4,3"))
    if naps:
        out.append(f'<text x="18" y="{height - 74}" font-size="10" '
                   f'fill="#374151">NAPs exteriores: '
                   f'{", ".join(_esc(n.get("factor")) for n in naps[:4])} '
                   f'(binding por color)</text>')

    # Torsión: diamante en el ángulo de la región
    torsion = case.get("torsion") or {}
    tor_status = _status(torsion.get("status"))
    tx, ty = _circular_polar(cx, cy, radius + 60, region_mid_angle)
    out.append(_diamond(tx, ty, 7, _color(tor_status)))
    tor_label = ("ΔLk=" + _esc(torsion.get("metric_value"))
                 if tor_status == "candidate" else "torsión no medida")
    out.append(f'<text x="{tx + 11:.1f}" y="{ty + 4:.1f}" font-size="9" '
               f'fill="{_color(tor_status)}">{tor_label}</text>')

    # Ocupación/roadblock: arco exterior
    occupancy = case.get("occupancy") or []
    if occupancy:
        occ_status = _status(occupancy[0].get("status"))
        out.append(_circular_arc(cx, cy, radius + 76, region_angle0,
                                 region_angle1, _color(occ_status), 6,
                                 dash="2,3"))

    # Loops: cuerdas interiores
    sites = case.get("sites") or {}
    loops = case.get("loops") or []
    for loop in loops[:8]:
        a = sites.get(str(loop.get("site_a"))) or {}
        b = sites.get(str(loop.get("site_b"))) or {}
        if not a or not b:
            continue
        ac = (float(a["start"]) + float(a["end"])) / 2.0
        bc = (float(b["start"]) + float(b["end"])) / 2.0
        a0 = 360.0 * (ac % contig_len) / contig_len
        a1 = 360.0 * (bc % contig_len) / contig_len
        p0 = _circular_polar(cx, cy, radius * 0.86, a0)
        p1 = _circular_polar(cx, cy, radius * 0.86, a1)
        status = _status(loop.get("status"))
        literature = str(loop.get("evidence_kind") or "") == "literature_documented"
        color = "#1d4ed8" if literature else _color(status)
        dash = "" if status == "candidate" else ' stroke-dasharray="5,4"'
        # Control cerca del centro para que la cuerda se vea como un loop.
        ctrl_x = cx + (p0[0] + p1[0] - 2 * cx) * 0.18
        ctrl_y = cy + (p0[1] + p1[1] - 2 * cy) * 0.18
        out.append(f'<path d="M {p0[0]:.1f} {p0[1]:.1f} Q {ctrl_x:.1f} '
                   f'{ctrl_y:.1f} {p1[0]:.1f} {p1[1]:.1f}" fill="none" '
                   f'stroke="{color}" stroke-width="2"{dash}/>')
        out.append(f'<circle cx="{p0[0]:.1f}" cy="{p0[1]:.1f}" r="3" '
                   f'fill="{color}"/>')
        out.append(f'<circle cx="{p1[0]:.1f}" cy="{p1[1]:.1f}" r="3" '
                   f'fill="{color}"/>')

    # Centro
    out.append(f'<text x="{cx:.1f}" y="{cy - 8:.1f}" font-size="12" '
               f'font-weight="700" text-anchor="middle" fill="#374151">'
               f'{_esc(case.get("region_id"))}</text>')
    out.append(f'<text x="{cx:.1f}" y="{cy + 10:.1f}" font-size="9" '
               f'text-anchor="middle" fill="{_color(arch_status)}">'
               f'arquitectura={arch_status}</text>')
    out.append(f'<text x="{cx:.1f}" y="{cy + 26:.1f}" font-size="8" '
               f'text-anchor="middle" fill="#6b7280">'
               f'mapa circular; no simulación</text>')

    # Leyenda
    legend_y = height - 36
    x = 18
    for status in STATUS_ORDER:
        out.append(f'<rect x="{x}" y="{legend_y - 10}" width="11" '
                   f'height="11" fill="{STATUS_COLORS[status]}" rx="2"/>')
        out.append(f'<text x="{x + 15}" y="{legend_y}" font-size="9" '
                   f'fill="#374151">{status}</text>')
        x += 120
    out.append(f'<text x="18" y="{height - 14}" font-size="8" '
               f'fill="#6b7280">Posición angular = coordenada genómica. '
               f'No es un cromosoma doblado ni una trayectoria 3D.</text>')
    out.append('</svg>')
    return "\n".join(out)


def render_twist_svg(case: dict[str, Any], *, width: int = 560,
                     height: int = 300) -> str:
    """Esquema de loop superenrollado (plectonema); ilustrativo, no simulación."""
    width = max(360, int(width))
    height = max(240, int(height))
    torsion = case.get("torsion") or {}
    status = _status(torsion.get("status"))
    color = _color(status)
    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="0 0 {width} {height}" '
        f'font-family="system-ui, sans-serif" role="img" '
        f'aria-label="Esquema de torsión">',
        '<title>Esquema de torsión</title>',
        '<desc>Loop superenrollado esquemático. No es una simulación física '
        'ni una trayectoria 3D calculada.</desc>',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="18" y="24" font-size="14" font-weight="700" '
        f'fill="#1f2937">Esquema de torsión (plectonema)</text>',
        f'<text x="18" y="42" font-size="10" fill="#6b7280">'
        f'Ilustración de un loop superenrollado; no es una simulación.'
        f'</text>',
    ]
    cx, cy = width / 2.0, height * 0.48
    rx, ry = min(190.0, width * 0.32), 70.0
    n = 260
    twists = 7
    amplitude = 16.0
    strand_a: list[tuple[float, float]] = []
    strand_b: list[tuple[float, float]] = []
    for index in range(n + 1):
        t = 2.0 * math.pi * index / n
        x = cx + rx * math.cos(t)
        y = cy + ry * math.sin(t)
        # normal radial aproximada
        nx, ny = math.cos(t), math.sin(t)
        offset = amplitude * math.sin(twists * t) * 0.5
        strand_a.append((x + offset * nx, y + offset * ny))
        strand_b.append((x - offset * nx, y - offset * ny))
    for points in (strand_a, strand_b):
        path = "M " + " L ".join(f"{x:.1f} {y:.1f}" for x, y in points)
        out.append(f'<path d="{path}" fill="none" stroke="{color}" '
                   f'stroke-width="2.2"/>')
    for index in range(0, n, 12):
        xa, ya = strand_a[index]
        xb, yb = strand_b[index]
        out.append(f'<line x1="{xa:.1f}" y1="{ya:.1f}" x2="{xb:.1f}" '
                   f'y2="{yb:.1f}" stroke="{color}" opacity="0.35" '
                   f'stroke-width="1"/>')
    detail = ("ΔLk=" + _esc(torsion.get("metric_value"))
              if status == "candidate" else "torsión no medida")
    out.append(f'<text x="18" y="{height - 44}" font-size="11" '
               f'fill="{color}">Estado: {status} · {detail}</text>')
    out.append(f'<text x="18" y="{height - 24}" font-size="9" '
               f'fill="#6b7280">Para mecánica real: oxDNA/cgDNA/3SPN2. '
               f'Para 3D desde Hi-C: Pastis/TADbit/3D-DNA + NGL/Mol*.</text>')
    out.append('</svg>')
    return "\n".join(out)


def render_loop_geometry_scale_svg(case: dict[str, Any] | None = None, *,
                                   width: int = 1200) -> str:
    """Comparación a escala: distancia lineal, circunferencia, giros y fase.

    La escala horizontal es la misma para todos los loops. La circunferencia
    del círculo idealizado es igual a la distancia genómica. No se calculan
    ángulos de bending ni una trayectoria 3D.
    """
    case = case or laci_loop_case()
    loops = (case.get("loops") or [])[:2]
    if not loops:
        return ""
    width = max(900, int(width))
    px_per_bp = 1.6
    row_h = 330
    height = 80 + row_h * len(loops) + 70
    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="0 0 {width} {height}" '
        f'font-family="system-ui, sans-serif" role="img" '
        f'aria-label="Geometría a escala de los loops LacI">',
        '<title>Geometría a escala de los loops LacI</title>',
        '<desc>Comparación a escala de distancia, circunferencia, giros y '
        'fase helicoidal. No es una simulación 3D.</desc>',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="18" y="26" font-size="16" font-weight="700" '
        f'fill="#1f2937">Loops LacI a escala: distancia, giros y fase</text>',
        f'<text x="18" y="44" font-size="10" fill="#6b7280">'
        f'Misma escala horizontal para todos los loops; la circunferencia del '
        f'círculo idealizado = distancia genómica. No se calculan ángulos de '
        f'bending.</text>',
    ]
    promoter = case.get("promoter") or {}
    sites = case.get("sites") or {}
    for index, loop in enumerate(loops):
        y0 = 70 + index * row_h
        a = str(loop.get("site_a"))
        b = str(loop.get("site_b"))
        distance = _float(loop.get("distance_bp")) or 0.0
        turns = distance / 10.5 if distance else 0.0
        phase = (turns - math.floor(turns)) * 360.0 if distance else 0.0
        nearest = round(turns)
        same_dev = abs(distance - nearest * 10.5)
        half = round(turns - 0.5) + 0.5
        opp_dev = abs(distance - half * 10.5)
        if same_dev <= 1.5:
            phase_class = "same_face"
        elif opp_dev <= 1.5:
            phase_class = "opposite_face"
        else:
            phase_class = "intermediate"
        out.append(f'<text x="18" y="{y0 + 18}" font-size="12" '
                   f'font-weight="700" fill="#1f2937">'
                   f'{_esc(a)}–{_esc(b)} · {distance:.0f} pb · '
                   f'{turns:.2f} giros · fase {phase:.1f}° · '
                   f'{phase_class}</text>')

        # Representación lineal a escala, en orden genómico
        a_c = (float(sites[a]["start"]) + float(sites[a]["end"])) / 2.0
        b_c = (float(sites[b]["start"]) + float(sites[b]["end"])) / 2.0
        left_label, right_label = ((a, b) if a_c <= b_c else (b, a))
        x0 = 70.0
        lin_len = distance * px_per_bp
        x1 = x0 + lin_len
        line_y = y0 + 92
        out.append(f'<text x="18" y="{line_y - 16}" font-size="8" '
                   f'fill="#6b7280">distancia lineal</text>')
        out.append(f'<line x1="{x0}" y1="{line_y}" x2="{x1}" '
                   f'y2="{line_y}" stroke="#1d4ed8" stroke-width="4" '
                   f'stroke-linecap="round"/>')
        for px, label in ((x0, left_label), (x1, right_label)):
            out.append(f'<rect x="{px - 7}" y="{line_y - 7}" width="14" '
                       f'height="14" rx="2" fill="#7c3aed"/>')
            out.append(f'<text x="{px}" y="{line_y + 20}" font-size="8" '
                       f'text-anchor="middle" fill="#5b21b6">'
                       f'{_esc(label)}</text>')
        # Promotor/RNAP en su posición genómica relativa
        if promoter:
            p_start = _float(promoter.get("start"))
            p_end = _float(promoter.get("end"))
            lo, hi = min(a_c, b_c), max(a_c, b_c)
            if p_start is not None and p_end is not None and hi > lo:
                pc = (p_start + p_end) / 2.0
                if lo <= pc <= hi:
                    frac = (pc - lo) / (hi - lo)
                    px = x0 + frac * lin_len
                elif pc > hi:
                    px = x1 + 26
                else:
                    px = x0 - 26
                out.append(f'<rect x="{px - 22}" y="{line_y - 22}" '
                           f'width="44" height="18" rx="4" fill="#fde68a" '
                           f'stroke="#b45309"/>')
                out.append(f'<text x="{px}" y="{line_y - 28}" font-size="7" '
                           f'text-anchor="middle" fill="#92400e">'
                           f'RNAP/P</text>')
        # Cota de distancia
        out.append(f'<line x1="{x0}" y1="{line_y + 34}" x2="{x1}" '
                   f'y2="{line_y + 34}" stroke="#6b7280"/>')
        out.append(f'<line x1="{x0}" y1="{line_y + 30}" x2="{x0}" '
                   f'y2="{line_y + 38}" stroke="#6b7280"/>')
        out.append(f'<line x1="{x1}" y1="{line_y + 30}" x2="{x1}" '
                   f'y2="{line_y + 38}" stroke="#6b7280"/>')
        out.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{line_y + 50}" '
                   f'font-size="8" text-anchor="middle" fill="#4b5563">'
                   f'{distance:.0f} pb</text>')

        # Loop idealizado: circunferencia = distancia a la misma escala
        radius = distance * px_per_bp / (2 * math.pi)
        cx = 930.0
        cy = y0 + 135
        out.append(f'<text x="{cx}" y="{y0 + 18}" font-size="8" '
                   f'text-anchor="middle" fill="#6b7280">'
                   f'loop idealizado · circunferencia = {distance:.0f} pb'
                   f'</text>')
        out.append(f'<circle cx="{cx}" cy="{cy}" r="{radius:.2f}" '
                   f'fill="#7c3aed" opacity="0.10" stroke="#6d28d9" '
                   f'stroke-width="2"/>')
        # Marcas de giro cada 10.5 pb
        n_ticks = max(1, int(round(distance / 10.5)))
        for tick in range(n_ticks):
            angle = 360.0 * tick / n_ticks
            p0 = _circular_polar(cx, cy, max(1.0, radius - 5), angle)
            p1 = _circular_polar(cx, cy, radius + 5, angle)
            out.append(f'<line x1="{p0[0]:.1f}" y1="{p0[1]:.1f}" '
                       f'x2="{p1[0]:.1f}" y2="{p1[1]:.1f}" '
                       f'stroke="#6d28d9" stroke-width="0.8" '
                       f'opacity="0.8"/>')
        # Base del loop y LacI
        base = _circular_polar(cx, cy, radius, 180)
        out.append(f'<rect x="{base[0] - 8:.1f}" y="{base[1] - 6:.1f}" '
                   f'width="16" height="12" rx="2" fill="#7c3aed"/>')
        out.append(f'<ellipse cx="{base[0] - 14:.1f}" cy="{base[1] + 12:.1f}" '
                   f'rx="9" ry="7" fill="#6d28d9"/>')
        out.append(f'<ellipse cx="{base[0] + 14:.1f}" cy="{base[1] + 12:.1f}" '
                   f'rx="9" ry="7" fill="#6d28d9"/>')
        out.append(f'<text x="{base[0]:.1f}" y="{base[1] + 30:.1f}" '
                   f'font-size="7" text-anchor="middle" fill="#5b21b6">'
                   f'LacI une los extremos</text>')
        # Dial de fase
        dial_cx, dial_cy, dial_r = 1130.0, cy, 28.0
        out.append(f'<circle cx="{dial_cx}" cy="{dial_cy}" r="{dial_r}" '
                   f'fill="#ffffff" stroke="#cbd5e1"/>')
        out.append(f'<line x1="{dial_cx}" y1="{dial_cy}" '
                   f'x2="{dial_cx + dial_r - 4}" y2="{dial_cy}" '
                   f'stroke="#cbd5e1" stroke-dasharray="2,2"/>')
        tip = _circular_polar(dial_cx, dial_cy, dial_r - 5, phase)
        out.append(f'<line x1="{dial_cx}" y1="{dial_cy}" '
                   f'x2="{tip[0]:.1f}" y2="{tip[1]:.1f}" '
                   f'stroke="#1d4ed8" stroke-width="2"/>')
        out.append(f'<circle cx="{tip[0]:.1f}" cy="{tip[1]:.1f}" r="3" '
                   f'fill="#1d4ed8"/>')
        out.append(f'<text x="{dial_cx}" y="{dial_cy + dial_r + 16}" '
                   f'font-size="8" text-anchor="middle" fill="#1d4ed8">'
                   f'fase {phase:.1f}°</text>')
        out.append(f'<text x="{dial_cx}" y="{dial_cy + dial_r + 28}" '
                   f'font-size="7" text-anchor="middle" fill="#6b7280">'
                   f'{phase_class}</text>')

    # Barra de escala
    scale_y = height - 30
    bar_bp = 100
    bar_px = bar_bp * px_per_bp
    out.append(f'<line x1="18" y1="{scale_y}" x2="{18 + bar_px}" '
               f'y2="{scale_y}" stroke="#374151" stroke-width="2"/>')
    out.append(f'<text x="{18 + bar_px / 2}" y="{scale_y - 8}" '
               f'font-size="8" text-anchor="middle" fill="#374151">'
               f'100 pb</text>')
    distances = [_float(loop.get("distance_bp")) or 0.0 for loop in loops]
    distances = [value for value in distances if value > 0]
    if len(distances) >= 2:
        ratio = max(distances) / min(distances)
        out.append(f'<text x="18" y="{height - 24}" font-size="8" '
                   f'fill="#6b7280">Relación de tamaños: '
                   f'{max(distances):.0f}/{min(distances):.0f} = '
                   f'{ratio:.2f}×.</text>')
    out.append(f'<text x="18" y="{height - 10}" font-size="8" '
               f'fill="#6b7280">Círculo idealizado (bending total 360°); '
               f'la circunferencia = distancia; la fase es el ángulo '
               f'helicoidal módulo 10.5 pb. La distribución local de bending '
               f'no se calcula; no hay trayectoria 3D.</text>')
    out.append('</svg>')
    return "\n".join(out)

def render_laci_states_svg(case: dict[str, Any] | None = None, *,
                           width: int = 1080, height: int = 600) -> str:
    """Tres estados de LacI: unión, puente O1–O3 y liberación por inductor.

    Es un esquema de **puente proteico**, no de loop extrusion. No simula 3D
    ni cinética; solo muestra la interpretación represor/loop/inductor.
    """
    case = case or laci_loop_case()
    width = max(840, int(width))
    height = max(480, int(height))
    panel_w = 330
    gap = 28
    left = 18
    top = 64
    dna_y = 300
    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="0 0 {width} {height}" '
        f'font-family="system-ui, sans-serif" role="img" '
        f'aria-label="Estados de LacI: unión, loop y liberación">',
        '<title>Estados de LacI: unión, loop y liberación</title>',
        '<desc>Esquema de puente proteico de LacI. No es loop extrusion ni '
        'una simulación 3D.</desc>',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="18" y="26" font-size="16" font-weight="700" '
        f'fill="#1f2937">LacI: unión, loop y liberación</text>',
        f'<text x="18" y="44" font-size="10" fill="#6b7280">'
        f'Puente proteico entre operadores (no loop extrusion). Esquema; '
        f'no es una simulación.</text>',
    ]

    stages = (
        ("1. LacI se une a O1", "bound"),
        ("2. Puente O1–O3: loop", "loop"),
        ("3. Inductor: liberación", "released"),
    )
    for index, (title, kind) in enumerate(stages):
        gx = left + index * (panel_w + gap)
        out.append(f'<g transform="translate({gx},{top})">')
        out.append(f'<rect x="0" y="0" width="{panel_w}" height="430" '
                   f'rx="10" fill="#fbfcfe" stroke="#e5e7eb"/>')
        out.append(f'<text x="14" y="24" font-size="12" font-weight="700" '
                   f'fill="#1f2937">{title}</text>')
        # ADN
        out.append(f'<line x1="18" y1="{dna_y}" x2="{panel_w - 18}" '
                   f'y2="{dna_y}" stroke="#1d4ed8" stroke-width="5" '
                   f'stroke-linecap="round"/>')
        # operadores y promotor
        sites = {"O2": 56, "O1": 152, "O3": 270}
        for label, x in sites.items():
            out.append(f'<rect x="{x - 9}" y="{dna_y - 8}" width="18" '
                       f'height="16" rx="3" fill="#7c3aed" opacity="0.9"/>')
            out.append(f'<text x="{x}" y="{dna_y + 24}" font-size="8" '
                       f'text-anchor="middle" fill="#5b21b6">{label}</text>')
        # promotor / RNAP
        out.append(f'<rect x="176" y="{dna_y - 9}" width="58" height="18" '
                   f'rx="4" fill="#fde68a" stroke="#b45309"/>')
        out.append(f'<text x="205" y="{dna_y - 14}" font-size="8" '
                   f'text-anchor="middle" fill="#92400e">P_lac</text>')
        out.append(f'<ellipse cx="205" cy="{dna_y - 28}" rx="22" ry="13" '
                   f'fill="#86efac" stroke="#15803d"/>')
        out.append(f'<text x="205" y="{dna_y - 25}" font-size="8" '
                   f'text-anchor="middle" fill="#14532d">RNAP</text>')
        # TSS y transcripción
        out.append(f'<line x1="234" y1="{dna_y - 22}" x2="234" '
                   f'y2="{dna_y + 16}" stroke="#dc2626" stroke-dasharray="3,3"/>')
        out.append(f'<text x="234" y="{dna_y - 28}" font-size="8" '
                   f'text-anchor="middle" fill="#dc2626">TSS</text>')
        active = kind != "loop"
        arrow_color = "#15803d" if active else "#9ca3af"
        arrow_dash = "" if active else ' stroke-dasharray="4,3"'
        out.append(f'<line x1="234" y1="{dna_y + 44}" x2="72" '
                   f'y2="{dna_y + 44}" stroke="{arrow_color}" '
                   f'stroke-width="2"{arrow_dash}/>')
        out.append(f'<path d="M 72 {dna_y + 44} l 8 -4 l 0 8 Z" '
                   f'fill="{arrow_color}"/>')
        out.append(f'<text x="153" y="{dna_y + 58}" font-size="8" '
                   f'text-anchor="middle" fill="{arrow_color}">'
                   f'{"transcripción activa" if active else "transcripción bloqueada"}'
                   f'</text>')
        # genes
        out.append(f'<rect x="20" y="{dna_y + 72}" width="105" height="10" '
                   f'rx="2" fill="#93c5fd" opacity="0.8"/>')
        out.append(f'<text x="72" y="{dna_y + 94}" font-size="8" '
                   f'text-anchor="middle" fill="#1d4ed8">lacZ</text>')
        out.append(f'<rect x="278" y="{dna_y + 72}" width="34" height="10" '
                   f'rx="2" fill="#93c5fd" opacity="0.8"/>')
        out.append(f'<text x="295" y="{dna_y + 94}" font-size="8" '
                   f'text-anchor="middle" fill="#1d4ed8">lacI</text>')

        # LacI
        if kind == "bound":
            out.append(f'<ellipse cx="152" cy="{dna_y - 30}" rx="16" ry="12" '
                       f'fill="#6d28d9"/>')
            out.append(f'<ellipse cx="164" cy="{dna_y - 30}" rx="12" ry="10" '
                       f'fill="#7c3aed"/>')
            out.append(f'<text x="168" y="{dna_y - 48}" font-size="8" '
                       f'fill="#5b21b6">LacI</text>')
        elif kind == "loop":
            # loop O1-O3
            mid = 211
            rx, ry = 64, 40
            cy = 145
            out.append(f'<ellipse cx="{mid}" cy="{cy}" rx="{rx}" ry="{ry}" '
                       f'fill="#7c3aed" opacity="0.12" stroke="#6d28d9" '
                       f'stroke-width="2.5"/>')
            out.append(f'<path d="M 152 {dna_y} C 158 235 160 205 170 200" '
                       f'fill="none" stroke="#6d28d9" stroke-width="2.5"/>')
            out.append(f'<path d="M 270 {dna_y} C 264 235 258 205 252 200" '
                       f'fill="none" stroke="#6d28d9" stroke-width="2.5"/>')
            for x in (152, 270):
                out.append(f'<ellipse cx="{x}" cy="{dna_y - 28}" rx="15" '
                           f'ry="11" fill="#6d28d9"/>')
            out.append(f'<text x="{mid}" y="{cy + 5}" font-size="9" '
                       f'text-anchor="middle" fill="#5b21b6">'
                       f'LacI (represor)</text>')
            out.append(f'<text x="{mid}" y="{cy - 52}" font-size="8" '
                       f'text-anchor="middle" fill="#5b21b6">loop</text>')
            # bloqueo
            out.append(f'<line x1="152" y1="{dna_y - 42}" x2="196" '
                       f'y2="{dna_y - 42}" stroke="#dc2626" '
                       f'stroke-dasharray="4,3"/>')
            out.append(f'<text x="174" y="{dna_y - 50}" font-size="7" '
                       f'text-anchor="middle" fill="#dc2626">bloquea RNAP</text>')
            # X sobre RNAP
            out.append(f'<line x1="190" y1="{dna_y - 36}" x2="220" '
                       f'y2="{dna_y - 18}" stroke="#dc2626" stroke-width="2"/>')
            out.append(f'<line x1="220" y1="{dna_y - 36}" x2="190" '
                       f'y2="{dna_y - 18}" stroke="#dc2626" stroke-width="2"/>')
        else:  # released
            out.append(f'<ellipse cx="152" cy="{dna_y - 32}" rx="15" ry="11" '
                       f'fill="#6d28d9"/>')
            out.append(f'<circle cx="168" cy="{dna_y - 38}" r="7" '
                       f'fill="#f59e0b"/>')
            out.append(f'<text x="178" y="{dna_y - 44}" font-size="8" '
                       f'fill="#b45309">inductor</text>')
            out.append(f'<text x="152" y="{dna_y - 50}" font-size="8" '
                       f'fill="#5b21b6">LacI</text>')
        out.append('</g>')
        if index < len(stages) - 1:
            ax = gx + panel_w + gap / 2
            out.append(f'<path d="M {ax - 8} {top + 220} l 16 0 l -5 -5 '
                       f'm 5 5 l -5 5" fill="none" stroke="#94a3b8" '
                       f'stroke-width="2"/>')

    # Leyenda
    legend_y = height - 50
    items = (
        ("#1d4ed8", "ADN"),
        ("#7c3aed", "operador/LacI"),
        ("#fde68a", "promotor"),
        ("#86efac", "RNAP"),
        ("#f59e0b", "inductor"),
        ("#dc2626", "TSS/bloqueo"),
    )
    x = 18
    for fill, label in items:
        out.append(f'<rect x="{x}" y="{legend_y - 9}" width="10" height="10" '
                   f'rx="2" fill="{fill}"/>')
        out.append(f'<text x="{x + 14}" y="{legend_y}" font-size="8" '
                   f'fill="#374151">{label}</text>')
        x += 135
    out.append(f'<text x="18" y="{height - 22}" font-size="8" '
               f'fill="#6b7280">Esquema de puente proteico; no es loop '
               f'extrusion (cohesina/CTCF) ni una simulación 3D. O1 '
               f'verificado; O2/O3/promotor aproximados.</text>')
    out.append('</svg>')
    return "\n".join(out)

def render_loop_fold_svg(case: dict[str, Any], loop: dict[str, Any], *,
                         width: int = 640, height: int = 420) -> str:
    """Sub-ventana regulatoria: promotor/RNAP, operadores y loop plegado.

    La distancia horizontal es genómica; la vertical es arbitraria. No es una
    simulación 3D. El promotor es aproximado y se declara como tal.
    """
    sites = case.get("sites") or {}
    a = sites.get(str(loop.get("site_a"))) or {}
    b = sites.get(str(loop.get("site_b"))) or {}
    if not a or not b:
        return ""
    status = _status(loop.get("status"))
    literature = str(loop.get("evidence_kind") or "") == "literature_documented"
    color = "#1d4ed8" if literature else _color(status)
    distance = _float(loop.get("distance_bp"))
    phase = _float(loop.get("phase_deg"))
    promoter = case.get("promoter") or {}
    repressor = case.get("repressor") or {}
    a_center = (float(a["start"]) + float(a["end"])) / 2.0
    b_center = (float(b["start"]) + float(b["end"])) / 2.0
    points = [a_center, b_center]
    if promoter:
        points += [float(promoter.get("start") or a_center),
                   float(promoter.get("end") or b_center)]
    view_start = min(points) - 30
    view_end = max(points) + 30
    left, right = 56, 24
    plot_w = width - left - right
    base_y = 270

    def X(bp: float) -> float:
        span = max(1.0, view_end - view_start)
        return left + (float(bp) - view_start) / span * plot_w

    xa, xb = X(a_center), X(b_center)
    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="0 0 {width} {height}" '
        f'font-family="system-ui, sans-serif" role="img" '
        f'aria-label="Sub-ventana regulatoria del loop">',
        '<title>Sub-ventana regulatoria del loop</title>',
        '<desc>Esquema de promotor/RNAP, operadores, represor y loop. No es '
        'una simulación 3D.</desc>',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="18" y="24" font-size="14" font-weight="700" '
        f'fill="#1f2937">Sub-ventana: {_esc(loop.get("site_a"))}–'
        f'{_esc(loop.get("site_b"))} · interpretación regulatoria</text>',
        f'<text x="18" y="42" font-size="9" fill="#6b7280">'
        f'{_esc(loop.get("site_a"))} {_esc(a.get("start"))}–'
        f'{_esc(a.get("end"))} · {_esc(loop.get("site_b"))} '
        f'{_esc(b.get("start"))}–{_esc(b.get("end"))} · '
        f'{"" if distance is None else f"{distance:.0f} pb"} · '
        f'{"" if phase is None else f"{phase:.1f}°"} · {status}'
        f'{ " · literatura" if literature else ""}</text>',
    ]

    # Genoma lineal de base
    out.append(f'<line x1="{left}" y1="{base_y}" x2="{left + plot_w}" '
               f'y2="{base_y}" stroke="#9ca3af" stroke-width="2"/>')

    # Promotor / RNAP
    if promoter:
        px0 = max(left, X(float(promoter.get("start") or view_start)))
        px1 = min(left + plot_w, X(float(promoter.get("end") or view_end)))
        if px1 > px0:
            out.append(f'<rect x="{px0:.1f}" y="{base_y - 10}" '
                       f'width="{px1 - px0:.1f}" height="20" rx="4" '
                       f'fill="#86efac" opacity="0.55" stroke="#15803d" '
                       f'stroke-width="1.2"/>')
        tss = _float(promoter.get("tss"))
        if tss is not None:
            tx = X(tss)
            out.append(f'<line x1="{tx:.1f}" y1="{base_y - 36}" '
                       f'x2="{tx:.1f}" y2="{base_y + 16}" stroke="#dc2626" '
                       f'stroke-width="1.4" stroke-dasharray="3,3"/>')
            out.append(f'<text x="{tx:.1f}" y="{base_y - 42}" font-size="8" '
                       f'text-anchor="middle" fill="#dc2626">TSS</text>')
            # flecha de transcripción (hebra -: hacia la izquierda)
            ax0 = tx
            ax1 = max(left + 10, tx - 70)
            out.append(f'<line x1="{ax0:.1f}" y1="{base_y + 30}" '
                       f'x2="{ax1:.1f}" y2="{base_y + 30}" '
                       f'stroke="#dc2626" stroke-width="1.2"/>')
            out.append(f'<path d="M {ax1:.1f} {base_y + 30} l 7 -4 l 0 8 Z" '
                       f'fill="#dc2626"/>')
            out.append(f'<text x="{(ax0 + ax1) / 2:.1f}" '
                       f'y="{base_y + 44}" font-size="8" '
                       f'text-anchor="middle" fill="#dc2626">transcripción'
                       f'</text>')

    # Genes debajo de la línea
    for gene in case.get("genes") or []:
        try:
            g0, g1 = int(gene.get("start")), int(gene.get("end"))
        except (TypeError, ValueError):
            continue
        if g1 < view_start or g0 > view_end:
            continue
        gx0 = max(left, X(g0))
        gx1 = min(left + plot_w, X(g1))
        if gx1 <= gx0:
            continue
        out.append(f'<rect x="{gx0:.1f}" y="{base_y + 54}" '
                   f'width="{gx1 - gx0:.1f}" height="10" rx="2" '
                   f'fill="#93c5fd" opacity="0.65"/>')
        out.append(f'<text x="{(gx0 + gx1) / 2:.1f}" y="{base_y + 78}" '
                   f'font-size="8" text-anchor="middle" fill="#1d4ed8">'
                   f'{_esc(gene.get("name") or gene.get("gene_id"))}</text>')

    # Operadores
    for px, label in ((xa, str(loop.get("site_a"))),
                      (xb, str(loop.get("site_b")))):
        out.append(f'<rect x="{px - 10:.1f}" y="{base_y - 8}" width="20" '
                   f'height="16" rx="3" fill="{color}" opacity="0.9"/>')
        out.append(f'<text x="{px:.1f}" y="{base_y + 18}" font-size="8" '
                   f'text-anchor="middle" fill="{color}">{_esc(label)}</text>')

    # Loop cerrado: cuello en los operadores y globo arriba
    mid = (xa + xb) / 2.0
    radius = min(86.0, max(50.0, abs(xb - xa) * 0.24))
    ry = 64.0
    cy = base_y - 150
    left_c, right_c = mid - radius, mid + radius
    # Dos brazos de ADN que salen de los operadores y entran en el loop
    out.append(f'<path d="M {xa:.1f} {base_y} '
               f'C {xa + 22:.1f} {base_y - 60:.1f} {left_c + 8:.1f} '
               f'{cy + 110:.1f} {left_c:.1f} {cy + ry:.1f}" '
               f'fill="none" stroke="{color}" stroke-width="2.6" '
               f'stroke-linecap="round"/>')
    out.append(f'<path d="M {xb:.1f} {base_y} '
               f'C {xb - 22:.1f} {base_y - 60:.1f} {right_c - 8:.1f} '
               f'{cy + 110:.1f} {right_c:.1f} {cy + ry:.1f}" '
               f'fill="none" stroke="{color}" stroke-width="2.6" '
               f'stroke-linecap="round"/>')
    # Loop cerrado (elipse) claramente separado de los brazos
    out.append(f'<ellipse cx="{mid:.1f}" cy="{cy:.1f}" rx="{radius:.1f}" '
               f'ry="{ry:.1f}" fill="{color}" opacity="0.10" '
               f'stroke="{color}" stroke-width="2.6"/>')
    out.append(f'<text x="{mid:.1f}" y="{cy - ry + 14:.1f}" font-size="9" '
               f'text-anchor="middle" fill="{color}">loop (esquema)</text>')

    # Represor en los operadores
    if repressor:
        name = _esc(repressor.get("name") or "represor")
        for px in (xa, xb):
            out.append(f'<rect x="{px - 15:.1f}" y="{base_y - 38}" '
                       f'width="30" height="24" rx="11" '
                       f'fill="#6d28d9" opacity="0.88"/>')
        out.append(f'<text x="{mid:.1f}" y="{cy + 38:.1f}" font-size="8" '
                   f'text-anchor="middle" fill="#6d28d9">'
                   f'{name} (represor)</text>')
        # Bloqueo esquemático a RNAP
        if promoter:
            target_x = X((float(promoter.get("start") or a_center) +
                           float(promoter.get("end") or b_center)) / 2.0)
            out.append(f'<path d="M {xa:.1f} {base_y - 42:.1f} '
                       f'Q {mid:.1f} {base_y - 70:.1f} {target_x:.1f} '
                       f'{base_y - 12:.1f}" fill="none" stroke="#dc2626" '
                       f'stroke-width="1.6" stroke-dasharray="4,3"/>')
            out.append(f'<text x="{(xa + target_x) / 2:.1f}" '
                       f'y="{base_y - 64}" font-size="8" '
                       f'text-anchor="middle" fill="#dc2626">'
                       f'bloquea RNAP (esquema)</text>')

    # Etiqueta del promotor al final, para que quede encima de O1/LacI
    if promoter:
        px0 = max(left, X(float(promoter.get("start") or view_start)))
        px1 = min(left + plot_w, X(float(promoter.get("end") or view_end)))
        if px1 > px0:
            label_x = (px0 + px1) / 2
            label_anchor = "middle"
            if label_x > width - 110:
                label_x = px1
                label_anchor = "end"
            out.append(f'<text x="{(px0 + px1) / 2:.1f}" '
                       f'y="{base_y + 4}" font-size="8" '
                       f'text-anchor="middle" fill="#14532d">'
                       f'RNAP/P</text>')

    # Leyenda
    legend_y = height - 34
    items = [
        ("#86efac", "RNAP/P (aprox.)"),
        (color, "operador/loop"),
        ("#6d28d9", "represor"),
        ("#dc2626", "TSS/transcripción"),
    ]
    x = 18
    for fill, label in items:
        out.append(f'<rect x="{x}" y="{legend_y - 9}" width="10" height="10" '
                   f'rx="2" fill="{fill}"/>')
        out.append(f'<text x="{x + 14}" y="{legend_y}" font-size="8" '
                   f'fill="#374151">{label}</text>')
        x += 145
    out.append(f'<text x="18" y="{height - 22}" font-size="8" '
               f'fill="#6b7280">Horizontal = distancia genómica; vertical '
               f'arbitraria. No es una simulación 3D.</text>')
    out.append(f'<text x="18" y="{height - 10}" font-size="8" '
               f'fill="#6b7280">O1 verificado; O2/O3 y promotor aproximados; '
               f'no se calcula la longitud física del loop.</text>')
    out.append('</svg>')
    return "\n".join(out)


def render_scale_ladder_svg(cases: Iterable[dict[str, Any]], *,
                            width: int = 560) -> str:
    """Escala logarítmica: loop, región y cromosoma no caben a la misma escala."""
    cases = list(cases)
    width = max(420, int(width))
    height = 150
    left, right = 44, 20
    plot_w = width - left - right
    max_contig = max((float(case.get("contig_len") or 0) for case in cases),
                     default=1.0)
    max_contig = max(max_contig, 10.0)
    region_lengths = [
        float(case.get("region_end") or 0) - float(case.get("region_start") or 0)
        for case in cases
    ]
    region_lengths = [value for value in region_lengths if value > 0]
    region_bp = min(region_lengths) if region_lengths else 200.0
    loop_values: list[float] = []
    for case in cases:
        for loop in case.get("loops") or []:
            value = _float(loop.get("distance_bp"))
            if value and value > 0:
                loop_values.append(value)
    loop_bp = min(loop_values) if loop_values else 21.0
    top = 42
    axis_y = 82
    log_min, log_max = 0.0, 7.0  # 1 pb a 10 Mb
    def x(bp: float) -> float:
        value = max(1.0, min(10_000_000.0, float(bp)))
        return left + (math.log10(value) - log_min) / (log_max - log_min) * plot_w
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="0 0 {width} {height}" '
        f'font-family="system-ui, sans-serif" role="img" '
        f'aria-label="Escala logarítmica de loop, región y cromosoma">',
        '<title>Escala logarítmica</title>',
        '<desc>No se puede ver un loop de decenas de pb y un cromosoma de Mb '
        'a la misma escala lineal; se usa una escala logarítmica.</desc>',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="18" y="24" font-size="13" font-weight="700" '
        f'fill="#1f2937">Escala logarítmica: loop, región y cromosoma</text>',
        f'<text x="18" y="40" font-size="9" fill="#6b7280">'
        f'Un loop de {loop_bp:.0f} pb y un cromosoma de '
        f'{int(max_contig):,} pb no se ven a la misma escala lineal.</text>',
        f'<line x1="{left}" y1="{axis_y}" x2="{left + plot_w}" '
        f'y2="{axis_y}" stroke="#9ca3af" stroke-width="2"/>',
    ]
    for bp, label in ((1, "1 pb"), (10, "10 pb"), (100, "100 pb"),
                      (1_000, "1 kb"), (10_000, "10 kb"),
                      (100_000, "100 kb"), (1_000_000, "1 Mb"),
                      (10_000_000, "10 Mb")):
        px = x(bp)
        out.append(f'<line x1="{px:.1f}" y1="{axis_y - 4}" x2="{px:.1f}" '
                   f'y2="{axis_y + 4}" stroke="#9ca3af"/>')
        out.append(f'<text x="{px:.1f}" y="{axis_y + 18}" font-size="7" '
                   f'text-anchor="middle" fill="#6b7280">{label}</text>')
    marks = (
        (loop_bp, "loop", "#1b7f3a", 56),
        (region_bp, "región", "#4a7ebb", 122),
        (max_contig, "cromosoma", "#8a8f98", 56),
    )
    for bp, label, color, y in marks:
        px = x(bp)
        out.append(f'<line x1="{px:.1f}" y1="{axis_y - 34}" x2="{px:.1f}" '
                   f'y2="{axis_y + 4}" stroke="{color}" stroke-width="2"/>')
        out.append(f'<circle cx="{px:.1f}" cy="{axis_y}" r="3" '
                   f'fill="{color}"/>')
        anchor = "end" if px > width - 90 else "middle"
        tx = px - 4 if anchor == "end" else px
        out.append(f'<text x="{tx:.1f}" y="{y}" font-size="8" '
                   f'text-anchor="{anchor}" fill="{color}">'
                   f'{label} {int(bp):,} pb</text>')
    out.append(f'<text x="18" y="{height - 12}" font-size="8" '
               f'fill="#6b7280">Escala logarítmica; no es una distancia '
               f'lineal ni una simulación.</text>')
    out.append('</svg>')
    return "\n".join(out)


def render_html(cases: Iterable[dict[str, Any]], *,
                title: str = "Visor 2D de topología del ADN") -> str:
    """HTML autocontenido con uno o más casos y sus límites."""
    cases = list(cases)
    parts = [
        '<!DOCTYPE html>',
        '<html lang="es"><head><meta charset="utf-8"/>',
        '<meta name="viewport" content="width=device-width, initial-scale=1"/>',
        f'<title>{_esc(title)}</title>',
        '<style>',
        'body{font-family:system-ui,sans-serif;margin:0;background:#f6f7f9;'
        'color:#1f2937}',
        'main{max-width:1240px;margin:0 auto;padding:24px}',
        'section{background:#fff;border:1px solid #e5e7eb;border-radius:10px;'
        'padding:16px;margin:18px 0}',
        'h1{font-size:22px;margin:0 0 6px}h2{font-size:17px;margin:0 0 4px}',
        '.caption{font-size:11px;color:#6b7280;margin:4px 0 10px}',
        'details{font-size:11px;color:#4b5563}',
        'code{background:#f3f4f6;padding:1px 4px;border-radius:3px}',
        'footer{font-size:10px;color:#6b7280;margin:24px 0}',
        '.grid{display:grid;grid-template-columns:1fr 1fr;gap:12px;'
        'align-items:start}',
        '@media(max-width:900px){.grid{grid-template-columns:1fr}}',
        'h3{font-size:12px;color:#4b5563;margin:8px 0 4px}',
        '</style></head><body><main>',
        f'<h1>{_esc(title)}</h1>',
        '<p class="caption">Prototipo de visualización 2D por capas. '
        'No es un modelo físico de bending/twisting. Los estados '
        '<code>candidate</code>, <code>no_evidence</code> y '
        '<code>not_checked</code> se muestran separados.</p>',
    ]
    if cases:
        parts.append(render_scale_ladder_svg(cases))
    mechanism = next((case for case in cases
                      if case.get("case_id") == "laci_documented_loop"), None)
    if mechanism is not None:
        parts += [
            '<section>',
            '<h2>Mecanismo LacI: unión, loop y liberación</h2>',
            '<p class="caption">Esquema de puente proteico; no es loop '
            'extrusion (cohesina/CTCF) ni una simulación 3D.</p>',
            render_laci_states_svg(mechanism),
            '</section>',
        ]
        parts += [
            '<section>',
            '<h2>Geometría a escala: O1–O2 vs O1–O3</h2>',
            '<p class="caption">Misma escala horizontal; la circunferencia '
            'del círculo idealizado es la distancia genómica. La fase es el '
            'ángulo helicoidal módulo 10.5 pb; no se calculan ángulos de '
            'bending.</p>',
            render_loop_geometry_scale_svg(mechanism),
            '</section>',
        ]
    if len(cases) > 1:
        links = " · ".join(
            f'<a href="#case-{index}">'
            f'{_esc(case.get("label") or case.get("case_id"))}</a>'
            for index, case in enumerate(cases))
        parts.append(f'<nav><strong>Casos:</strong> {links}</nav>')
    for index, case in enumerate(cases):
        sources = "<br/>".join(_esc(item) for item in
                               (case.get("sources") or []) if item)
        parts += [
            f'<section id="case-{index}">',
            f'<h2>{_esc(case.get("label") or case.get("case_id"))}</h2>',
            f'<p class="caption">{_esc(case.get("note", ""))}</p>',
            '<h3>Detalle lineal por capas</h3>',
            render_case_svg(case),
            '<div class="grid">',
            '<div><h3>Vista circular general</h3>',
            render_circular_case_svg(case), '</div>',
            '<div><h3>Esquema de torsión</h3>',
            render_twist_svg(case), '</div>',
            '</div>',
            (('<h3>Sub-ventana de plegado del loop</h3>'
              '<div class="grid">'
              + ''.join(
                  '<div>' + render_loop_fold_svg(case, loop) + '</div>'
                  for loop in (case.get("loops") or [])[:2]
                  if render_loop_fold_svg(case, loop))
              + '</div>') if case.get("loops") else ''),
            f'<details><summary>Fuentes y límites</summary>'
            f'<p>{sources or "sin fuentes declaradas"}</p>'
            f'<p>No se afirma loop demostrado, unión de NAPs ni medición de '
            f'supercoiling. Un <code>candidate</code> es una hipótesis con '
            f'un criterio declarado.</p></details>',
            '</section>',
        ]
    parts += [
        '<footer><strong>Créditos:</strong> ' + _esc(" ".join(CREDITS)) +
        '</footer>',
        '</main></body></html>',
    ]
    return "\n".join(parts)


def write_example(outdir: Path) -> dict[str, Path]:
    """Escribe el ejemplo autocontenido en ``outdir``."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    cases = [demo_case(), laci_case(), laci_loop_case()]
    case_json = outdir / "cases.json"
    case_svg = outdir / "demo_case.svg"
    circular_svg = outdir / "demo_case_circular.svg"
    twist_svg = outdir / "demo_case_twist.svg"
    scale_svg = outdir / "scale_ladder.svg"
    states_svg = outdir / "laci_states.svg"
    geometry_svg = outdir / "loop_geometry_scale.svg"
    index = outdir / "index.html"
    readme = outdir / "README.md"
    case_json.write_text(json.dumps(cases, ensure_ascii=False, indent=2),
                         encoding="utf-8")
    case_svg.write_text(render_case_svg(cases[0]), encoding="utf-8")
    circular_svg.write_text(render_circular_case_svg(cases[0]),
                            encoding="utf-8")
    twist_svg.write_text(render_twist_svg(cases[0]), encoding="utf-8")
    scale_svg.write_text(render_scale_ladder_svg(cases), encoding="utf-8")
    states_svg.write_text(render_laci_states_svg(laci_loop_case()),
                          encoding="utf-8")
    geometry_svg.write_text(
        render_loop_geometry_scale_svg(laci_loop_case()), encoding="utf-8")
    fold_paths: list[Path] = []
    for case in cases[:1]:
        for loop_index, loop in enumerate((case.get("loops") or [])[:1]):
            path = outdir / f"loop_fold_demo_{loop_index}.svg"
            path.write_text(render_loop_fold_svg(case, loop),
                            encoding="utf-8")
            fold_paths.append(path)
    laci_loop = laci_loop_case()
    for loop in (laci_loop.get("loops") or [])[:2]:
        name = f"loop_fold_{loop.get('site_a')}_{loop.get('site_b')}.svg"
        path = outdir / name
        path.write_text(render_loop_fold_svg(laci_loop, loop),
                        encoding="utf-8")
        fold_paths.append(path)
    index.write_text(render_html(cases), encoding="utf-8")
    readme.write_text(
        "# Ejemplo de visor 2D de topología\n\n"
        "Generado por `python -m modules.dna_topology.view2d --demo`.\n\n"
        "- `index.html`: tres casos (sintético, LacI de un sitio y LacI con "
        "loop documentado).\n"
        "- `demo_case.svg`: detalle lineal del caso sintético.\n"
        "- `demo_case_circular.svg`: vista circular general.\n"
        "- `demo_case_twist.svg`: esquema de torsión/plectonema.\n"
        "- `scale_ladder.svg`: escala logarítmica loop/región/cromosoma.\n"
        "- `laci_states.svg`: tres estados de LacI (unión, loop, inductor).\n"
        "- `loop_geometry_scale.svg`: comparación a escala de O1–O2 y O1–O3.\n"
        "- `loop_fold_*.svg`: sub-ventanas con promotor/RNAP, TSS, LacI y "
        "loop plegado.\n"
        "- `cases.json`: datos de entrada del ejemplo.\n\n"
        "**Límites:** esquema 2D; no es bending/twisting físico; la vista "
        "circular es un mapa genómico, no un cromosoma doblado; el plectonema "
        "es ilustrativo, no una simulación; presencia de NAP no es unión; "
        "loop candidato no es loop demostrado. LacI O1 tiene coordenada "
        "verificada; en el caso de un solo sitio O2/O3 quedan `not_checked`; "
        "en el caso de loop, O2/O3 se derivan de offsets documentados y se "
        "marcan como `derived`.\n\n"
        "**Créditos:** " + " ".join(CREDITS) + "\n",
        encoding="utf-8",
    )
    return {"index": index, "svg": case_svg, "circular": circular_svg,
            "twist": twist_svg, "scale": scale_svg, "states": states_svg,
            "geometry": geometry_svg, "json": case_json, "readme": readme,
            "loop_folds": fold_paths}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Genera un visor 2D de topología desde un caso de ejemplo "
                    "o desde las tablas de los módulos.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--demo", type=Path,
                       help="directorio de salida para el ejemplo sintético")
    group.add_argument("--from-modules", nargs=3,
                       metavar=("OUT_ROOT", "GENOME", "REGION_ID"),
                       help="construye un caso desde out/ de los módulos")
    parser.add_argument("--data-root", type=Path, default=None,
                        help="data/ para leer genes.tsv (opcional)")
    parser.add_argument("--out", type=Path, default=None,
                        help="directorio de salida para --from-modules")
    args = parser.parse_args(argv)
    if args.demo:
        paths = write_example(args.demo)
        for name, path in paths.items():
            print(f"{name}: {path}")
        return 0
    out_root, genome, region_id = args.from_modules
    case = load_case_from_modules(Path(out_root), genome, region_id,
                                  args.data_root)
    outdir = args.out or Path("out") / "dna_topology_view" / genome
    outdir.mkdir(parents=True, exist_ok=True)
    stem = region_id.replace(':', '_')
    svg = outdir / f"{stem}.svg"
    circular = outdir / f"{stem}_circular.svg"
    twist = outdir / f"{stem}_twist.svg"
    html_path = outdir / "index.html"
    svg.write_text(render_case_svg(case), encoding="utf-8")
    circular.write_text(render_circular_case_svg(case), encoding="utf-8")
    twist.write_text(render_twist_svg(case), encoding="utf-8")
    html_path.write_text(render_html([case]), encoding="utf-8")
    print(f"svg: {svg}")
    print(f"circular: {circular}")
    print(f"twist: {twist}")
    print(f"html: {html_path}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
