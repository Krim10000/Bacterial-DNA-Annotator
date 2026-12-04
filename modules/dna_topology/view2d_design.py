"""Figura 2D de diseño para la represión del operón lac por LacI.

Renderer SVG puro (stdlib) pensado como pieza de figura publicable: cinta de
ADN bicatenaria, genes como flechas, elementos reguladores sobre la cinta,
dos estados (LacI unido / inductor) y el loop O1–O3 como puente proteico.

Qué es: un **esquema** interpretativo, no una simulación 3D ni una medición
de bending. Qué no es: loop extrusion, un modelo cinético ni una prueba
geométrica de que el loop exista.

Uso CLI::

    python -m modules.dna_topology.view2d_design \
        --demo docs/examples/dna_topology_view

Escribe ``laci_design.svg`` y ``laci_design.html`` (autocontenido) en el
directorio indicado. Sin ``--demo`` imprime el SVG por stdout.
"""
from __future__ import annotations

import argparse
import html
import math
from pathlib import Path
from typing import Any, Sequence

from .view2d import laci_loop_case

# ---------------------------------------------------------------------------
# Lienzo y geometría local de los paneles
# ---------------------------------------------------------------------------
WIDTH = 1200
HEIGHT = 870

PANEL_X = 24
PANEL_W = 1152
PANEL_H = 330
PANEL_A_Y = 100
PANEL_B_Y = 440

#: Línea base del ADN dentro de cada panel (coordenadas locales).
DNA_Y = 240

#: Genes (x, ancho) en orden genómico creciente. Todos en hebra −.
GENE_Y = 222
GENE_H = 36
GENES = {
    "lacA": (56, 60, "url(#laci-gene-a)"),
    "lacY": (124, 100, "url(#laci-gene-y)"),
    "lacZ": (232, 344, "url(#laci-gene-z)"),
    "lacI": (906, 160, "url(#laci-gene-i)"),
}

O2_CX = 527
O1_CX = 640
O3_CX = 860
P_LAC_CX = 711
P_LAC_W = 70
TSS_X = 766

LOOP_CX = 750.0
LOOP_CY = 126.0
LOOP_RX = 125.0
LOOP_RY = 96.0
LOOP_TAPER = 0.10

FONT = "system-ui, -apple-system, 'Segoe UI', Roboto, sans-serif"


# ---------------------------------------------------------------------------
# Helpers numéricos / XML
# ---------------------------------------------------------------------------
def _esc(value: Any) -> str:
    return html.escape(str(value if value is not None else ""), quote=True)


def _num(value: Any, default: float) -> float:
    try:
        number = float(str(value).strip())
    except (TypeError, ValueError):
        return float(default)
    if math.isnan(number) or math.isinf(number):
        return float(default)
    return number


def _path(points: Sequence[tuple[float, float]], *, close: bool = False) -> str:
    if not points:
        return ""
    head = f"M {points[0][0]:.2f} {points[0][1]:.2f}"
    body = "".join(f" L {x:.2f} {y:.2f}" for x, y in points[1:])
    return head + body + (" Z" if close else "")


def _sample_cubic(
    p0: tuple[float, float],
    p1: tuple[float, float],
    p2: tuple[float, float],
    p3: tuple[float, float],
    steps: int = 36,
) -> list[tuple[float, float]]:
    out: list[tuple[float, float]] = []
    for index in range(steps + 1):
        t = index / steps
        u = 1.0 - t
        x = (u ** 3) * p0[0] + 3 * (u ** 2) * t * p1[0] + \
            3 * u * (t ** 2) * p2[0] + (t ** 3) * p3[0]
        y = (u ** 3) * p0[1] + 3 * (u ** 2) * t * p1[1] + \
            3 * u * (t ** 2) * p2[1] + (t ** 3) * p3[1]
        out.append((x, y))
    return out


def _ellipse_points(
    cx: float,
    cy: float,
    rx: float,
    ry: float,
    start_deg: float,
    end_deg: float,
    steps: int = 120,
    taper: float = 0.0,
) -> list[tuple[float, float]]:
    out: list[tuple[float, float]] = []
    for index in range(steps + 1):
        angle = math.radians(start_deg + (end_deg - start_deg) * index / steps)
        narrow = 1.0 - taper * max(0.0, -math.sin(angle))
        out.append((cx + rx * math.cos(angle) * narrow,
                    cy + ry * math.sin(angle)))
    return out


def _ellipse_point(
    cx: float, cy: float, rx: float, ry: float, deg: float,
    taper: float = 0.0,
) -> tuple[float, float]:
    angle = math.radians(deg)
    narrow = 1.0 - taper * max(0.0, -math.sin(angle))
    return cx + rx * math.cos(angle) * narrow, cy + ry * math.sin(angle)


def _tangent_angle(
    cx: float, cy: float, rx: float, ry: float, deg: float
) -> float:
    angle = math.radians(deg)
    dx = -rx * math.sin(angle)
    dy = ry * math.cos(angle)
    return math.degrees(math.atan2(dy, dx))


# ---------------------------------------------------------------------------
# Caso -> datos de diseño
# ---------------------------------------------------------------------------
def _design_data(case: dict[str, Any] | None) -> dict[str, Any]:
    case = case or laci_loop_case()
    sites = case.get("sites") or {}

    def site(name: str) -> dict[str, Any]:
        row = sites.get(name) or {}
        try:
            start = int(round(float(row.get("start"))))
            end = int(round(float(row.get("end"))))
        except (TypeError, ValueError):
            start, end = 0, 0
        if start <= 0:
            start = 1
        if end <= start:
            end = start + 20
        return {"start": start, "end": end, "center": (start + end) / 2.0,
                "evidence": str(row.get("evidence") or "")}

    o1 = site("lacO1")
    o2 = site("lacO2")
    o3 = site("lacO3")

    by_pair: dict[tuple[str, str], dict[str, Any]] = {}
    for loop in case.get("loops") or []:
        by_pair[(str(loop.get("site_a")), str(loop.get("site_b")))] = loop

    def loop_data(pair: tuple[str, str], default_distance: float) -> dict[str, Any]:
        row = by_pair.get(pair) or {}
        distance = _num(row.get("distance_bp"), default_distance)
        turns = _num(row.get("turns"), distance / 10.5)
        phase = _num(row.get("phase_deg"), 360.0 * (turns - math.floor(turns)))
        return {"distance": distance, "turns": turns, "phase": phase,
                "status": str(row.get("status") or "no_evidence")}

    o1_o2 = loop_data(("lacO1", "lacO2"), 401.0)
    o1_o3 = loop_data(("lacO1", "lacO3"), 92.0)

    promoter = case.get("promoter") or {}
    tss = _num(promoter.get("tss"), 366344.0)

    return {
        "case": case,
        "o1": o1,
        "o2": o2,
        "o3": o3,
        "o1_o2": o1_o2,
        "o1_o3": o1_o3,
        "tss": tss,
        "promoter_label": str(promoter.get("label") or "P_lac"),
        "promoter_evidence": str(promoter.get("evidence") or ""),
        "promoter_note": str(promoter.get("note") or ""),
    }


# ---------------------------------------------------------------------------
# Definiciones: gradientes, sombras, patrones
# ---------------------------------------------------------------------------
def _defs() -> str:
    return f"""
<defs>
  <linearGradient id="laci-panel-fill" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#ffffff"/>
    <stop offset="1" stop-color="#f8fbff"/>
  </linearGradient>
  <linearGradient id="laci-accent-a" x1="0" y1="0" x2="1" y2="0">
    <stop offset="0" stop-color="#dc2626"/>
    <stop offset="0.55" stop-color="#f97316"/>
    <stop offset="1" stop-color="#fbbf24"/>
  </linearGradient>
  <linearGradient id="laci-accent-b" x1="0" y1="0" x2="1" y2="0">
    <stop offset="0" stop-color="#047857"/>
    <stop offset="0.55" stop-color="#10b981"/>
    <stop offset="1" stop-color="#84cc16"/>
  </linearGradient>
  <linearGradient id="laci-badge-a" x1="0" y1="0" x2="1" y2="1">
    <stop offset="0" stop-color="#ef4444"/>
    <stop offset="1" stop-color="#991b1b"/>
  </linearGradient>
  <linearGradient id="laci-badge-b" x1="0" y1="0" x2="1" y2="1">
    <stop offset="0" stop-color="#10b981"/>
    <stop offset="1" stop-color="#047857"/>
  </linearGradient>
  <linearGradient id="laci-gene-z" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#fbbf24"/>
    <stop offset="0.55" stop-color="#f59e0b"/>
    <stop offset="1" stop-color="#d97706"/>
  </linearGradient>
  <linearGradient id="laci-gene-y" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#2dd4bf"/>
    <stop offset="0.55" stop-color="#14b8a6"/>
    <stop offset="1" stop-color="#0f766e"/>
  </linearGradient>
  <linearGradient id="laci-gene-a" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#f472b6"/>
    <stop offset="0.55" stop-color="#ec4899"/>
    <stop offset="1" stop-color="#be185d"/>
  </linearGradient>
  <linearGradient id="laci-gene-i" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#a78bfa"/>
    <stop offset="0.55" stop-color="#8b5cf6"/>
    <stop offset="1" stop-color="#6d28d9"/>
  </linearGradient>
  <linearGradient id="laci-dna-strand" x1="0" y1="0" x2="1" y2="0">
    <stop offset="0" stop-color="#1e3a8a"/>
    <stop offset="0.5" stop-color="#244f7d"/>
    <stop offset="1" stop-color="#1e3a8a"/>
  </linearGradient>
  <linearGradient id="laci-dna-strand-2" x1="0" y1="0" x2="1" y2="0">
    <stop offset="0" stop-color="#3b82f6"/>
    <stop offset="0.5" stop-color="#60a5fa"/>
    <stop offset="1" stop-color="#3b82f6"/>
  </linearGradient>
  <linearGradient id="laci-operator" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#8b5cf6"/>
    <stop offset="1" stop-color="#5b21b6"/>
  </linearGradient>
  <linearGradient id="laci-promoter" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#34d399"/>
    <stop offset="1" stop-color="#047857"/>
  </linearGradient>
  <linearGradient id="laci-laci" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#c4b5fd"/>
    <stop offset="0.45" stop-color="#8b5cf6"/>
    <stop offset="1" stop-color="#5b21b6"/>
  </linearGradient>
  <linearGradient id="laci-rnap" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#fde68a"/>
    <stop offset="0.45" stop-color="#fbbf24"/>
    <stop offset="1" stop-color="#d97706"/>
  </linearGradient>
  <linearGradient id="laci-mrna" x1="0" y1="0" x2="1" y2="0">
    <stop offset="0" stop-color="#059669"/>
    <stop offset="1" stop-color="#14b8a6"/>
  </linearGradient>
  <linearGradient id="laci-green-arrow" x1="0" y1="0" x2="1" y2="0">
    <stop offset="0" stop-color="#047857"/>
    <stop offset="1" stop-color="#22c55e"/>
  </linearGradient>
  <linearGradient id="laci-inducer" x1="0" y1="0" x2="1" y2="1">
    <stop offset="0" stop-color="#fde68a"/>
    <stop offset="1" stop-color="#f59e0b"/>
  </linearGradient>
  <radialGradient id="laci-halo-a" cx="0.5" cy="0.42" r="0.6">
    <stop offset="0" stop-color="#fecaca" stop-opacity="0.45"/>
    <stop offset="0.65" stop-color="#fef3c7" stop-opacity="0.18"/>
    <stop offset="1" stop-color="#ffffff" stop-opacity="0"/>
  </radialGradient>
  <radialGradient id="laci-halo-b" cx="0.5" cy="0.5" r="0.6">
    <stop offset="0" stop-color="#a7f3d0" stop-opacity="0.5"/>
    <stop offset="0.7" stop-color="#d1fae5" stop-opacity="0.18"/>
    <stop offset="1" stop-color="#ffffff" stop-opacity="0"/>
  </radialGradient>
  <radialGradient id="laci-bg-wash-a" cx="0.5" cy="0.5" r="0.5">
    <stop offset="0" stop-color="#e0f2fe" stop-opacity="0.7"/>
    <stop offset="1" stop-color="#e0f2fe" stop-opacity="0"/>
  </radialGradient>
  <radialGradient id="laci-bg-wash-b" cx="0.5" cy="0.5" r="0.5">
    <stop offset="0" stop-color="#fef3c7" stop-opacity="0.55"/>
    <stop offset="1" stop-color="#fef3c7" stop-opacity="0"/>
  </radialGradient>
  <pattern id="laci-dots" width="24" height="24" patternUnits="userSpaceOnUse">
    <circle cx="1.2" cy="1.2" r="0.85" fill="#cbd5e1" opacity="0.55"/>
  </pattern>
  <filter id="laci-card-shadow" x="-20%" y="-20%" width="140%" height="160%"
          color-interpolation-filters="sRGB">
    <feDropShadow dx="0" dy="10" stdDeviation="16"
                  flood-color="#0f172a" flood-opacity="0.10"/>
  </filter>
  <filter id="laci-badge-shadow" x="-30%" y="-30%" width="160%" height="180%"
          color-interpolation-filters="sRGB">
    <feDropShadow dx="0" dy="4" stdDeviation="5"
                  flood-color="#0f172a" flood-opacity="0.22"/>
  </filter>
  <filter id="laci-gene-shadow" x="-20%" y="-30%" width="140%" height="180%"
          color-interpolation-filters="sRGB">
    <feDropShadow dx="0" dy="3" stdDeviation="3"
                  flood-color="#0f172a" flood-opacity="0.18"/>
  </filter>
  <filter id="laci-soft-shadow" x="-30%" y="-30%" width="160%" height="180%"
          color-interpolation-filters="sRGB">
    <feDropShadow dx="0" dy="2" stdDeviation="2"
                  flood-color="#0f172a" flood-opacity="0.20"/>
  </filter>
  <filter id="laci-laci-shadow" x="-30%" y="-30%" width="160%" height="190%"
          color-interpolation-filters="sRGB">
    <feDropShadow dx="0" dy="5" stdDeviation="6"
                  flood-color="#4c1d95" flood-opacity="0.22"/>
  </filter>
  <filter id="laci-rnap-shadow" x="-30%" y="-30%" width="160%" height="190%"
          color-interpolation-filters="sRGB">
    <feDropShadow dx="0" dy="6" stdDeviation="8"
                  flood-color="#92400e" flood-opacity="0.22"/>
  </filter>
  <clipPath id="laci-clip-a">
    <rect x="0" y="0" width="{PANEL_W}" height="{PANEL_H}" rx="18"/>
  </clipPath>
  <clipPath id="laci-clip-b">
    <rect x="0" y="0" width="{PANEL_W}" height="{PANEL_H}" rx="18"/>
  </clipPath>
</defs>"""


# ---------------------------------------------------------------------------
# Cinta de ADN
# ---------------------------------------------------------------------------
def _ribbon(
    points: Sequence[tuple[float, float]],
    *,
    amp: float = 6.0,
    band: float = 22.0,
    period: float = 50.0,
    rung_every: float = 11.0,
    band_color: str = "#dbeafe",
    band_opacity: float = 0.62,
    strand_one: str = "url(#laci-dna-strand)",
    strand_two: str = "url(#laci-dna-strand-2)",
    rung_color: str = "#a8c8e8",
) -> list[str]:
    """Cinta de doble hélice a lo largo de una polilínea."""
    if len(points) < 2:
        return []
    normals: list[tuple[float, float]] = []
    lengths: list[float] = [0.0]
    for index, point in enumerate(points):
        if index == 0:
            dx = points[1][0] - point[0]
            dy = points[1][1] - point[1]
        elif index == len(points) - 1:
            dx = point[0] - points[index - 1][0]
            dy = point[1] - points[index - 1][1]
        else:
            dx = points[index + 1][0] - points[index - 1][0]
            dy = points[index + 1][1] - points[index - 1][1]
        length = math.hypot(dx, dy) or 1.0
        normals.append((-dy / length, dx / length))
        if index:
            lengths.append(lengths[-1] + math.hypot(
                point[0] - points[index - 1][0],
                point[1] - points[index - 1][1],
            ))

    one: list[tuple[float, float]] = []
    two: list[tuple[float, float]] = []
    for point, normal, distance in zip(points, normals, lengths):
        phase = 2.0 * math.pi * distance / period
        offset = amp * math.sin(phase)
        one.append((point[0] + normal[0] * offset,
                    point[1] + normal[1] * offset))
        two.append((point[0] - normal[0] * offset,
                    point[1] - normal[1] * offset))

    centerline = _path(points)
    out: list[str] = [
        # Sombra suave de la cinta.
        f'<path d="{centerline}" fill="none" stroke="#0f172a" '
        f'stroke-width="{band + 3:.1f}" stroke-opacity="0.06" '
        f'stroke-linecap="round" stroke-linejoin="round" '
        f'transform="translate(0 2.5)"/>',
        f'<path d="{centerline}" fill="none" stroke="{band_color}" '
        f'stroke-width="{band:.1f}" stroke-opacity="{band_opacity:.2f}" '
        f'stroke-linecap="round" stroke-linejoin="round"/>',
        f'<path d="{centerline}" fill="none" stroke="#ffffff" '
        f'stroke-width="{band * 0.26:.1f}" stroke-opacity="0.20" '
        f'stroke-linecap="round" stroke-linejoin="round"/>',
        f'<path d="{_path(one)}" fill="none" stroke="{strand_one}" '
        f'stroke-width="2.8" stroke-linecap="round" stroke-linejoin="round"/>',
        f'<path d="{_path(two)}" fill="none" stroke="{strand_two}" '
        f'stroke-width="2.35" stroke-linecap="round" stroke-linejoin="round"/>',
    ]

    # Peldaños (rungs) a intervalos de longitud de arco.
    next_rung = rung_every * 0.55
    for point, normal, distance in zip(points, normals, lengths):
        if distance < next_rung:
            continue
        next_rung += rung_every
        phase = 2.0 * math.pi * distance / period
        offset = amp * math.sin(phase)
        if abs(offset) < 1.1:
            continue
        p1 = (point[0] + normal[0] * offset, point[1] + normal[1] * offset)
        p2 = (point[0] - normal[0] * offset, point[1] - normal[1] * offset)
        out.append(
            f'<line x1="{p1[0]:.2f}" y1="{p1[1]:.2f}" '
            f'x2="{p2[0]:.2f}" y2="{p2[1]:.2f}" '
            f'stroke="{rung_color}" stroke-width="1.1" '
            f'stroke-opacity="0.72" stroke-linecap="round"/>'
        )
    return out


def _straight_dna(x0: float, x1: float, y: float = DNA_Y) -> list[str]:
    points = [(x, y) for x in _frange(x0, x1, 4.0)]
    if points[-1][0] < x1:
        points.append((x1, y))
    return _ribbon(points)


def _frange(start: float, stop: float, step: float) -> list[float]:
    out: list[float] = []
    value = start
    while value <= stop + 0.001:
        out.append(value)
        value += step
    return out


def _loop_paths() -> tuple[list[tuple[float, float]],
                           list[tuple[float, float]]]:
    """Centerlines (cuello+anillo, cuello de salida) del loop O1–O3."""
    o1 = (float(O1_CX), float(DNA_Y))
    o3 = (float(O3_CX), float(DNA_Y))
    pr = _ellipse_point(LOOP_CX, LOOP_CY, LOOP_RX, LOOP_RY, 50.0,
                        LOOP_TAPER)
    pl = _ellipse_point(LOOP_CX, LOOP_CY, LOOP_RX, LOOP_RY, 130.0,
                        LOOP_TAPER)

    # El cuello de entrada cruza por delante del de salida: el "cruce" se
    # dibuja aparte para que se lea la entrada al loop.
    neck_in = _sample_cubic(o1, (680.0, 240.0), (780.0, 216.0), pr)
    ring = _ellipse_points(LOOP_CX, LOOP_CY, LOOP_RX, LOOP_RY, 50.0, -230.0,
                           taper=LOOP_TAPER)
    neck_ring = neck_in + ring[1:]
    neck_out = _sample_cubic(pl, (730.0, 216.0), (820.0, 240.0), o3)
    return neck_ring, neck_out


# ---------------------------------------------------------------------------
# Genes, operadores, promotor, TSS
# ---------------------------------------------------------------------------
def _gene_arrow(x: float, width: float, label: str, fill: str) -> list[str]:
    y = GENE_Y
    height = GENE_H
    tip = min(14.0, width * 0.24)
    radius = min(9.0, height * 0.35)
    d = (
        f"M {x + tip:.2f} {y:.2f} "
        f"L {x + width - radius:.2f} {y:.2f} "
        f"Q {x + width:.2f} {y:.2f} {x + width:.2f} {y + radius:.2f} "
        f"L {x + width:.2f} {y + height - radius:.2f} "
        f"Q {x + width:.2f} {y + height:.2f} "
        f"{x + width - radius:.2f} {y + height:.2f} "
        f"L {x + tip:.2f} {y + height:.2f} "
        f"L {x:.2f} {y + height / 2.0:.2f} Z"
    )
    cx = x + width * 0.56
    cy = y + height / 2.0
    return [
        f'<path d="{d}" fill="{fill}" fill-opacity="0.94" '
        f'stroke="#ffffff" stroke-width="1.4" '
        f'stroke-opacity="0.85" filter="url(#laci-gene-shadow)"/>',
        f'<path d="M {x + tip + 3:.2f} {y + 3.2:.2f} '
        f'L {x + width - radius:.2f} {y + 3.2:.2f}" fill="none" '
        f'stroke="#ffffff" stroke-width="1.3" stroke-opacity="0.28" '
        f'stroke-linecap="round"/>',
        f'<text x="{cx:.2f}" y="{cy + 1.0:.2f}" font-size="12.5" '
        f'font-weight="700" text-anchor="middle" fill="#0f172a" '
        f'opacity="0.28">{_esc(label)}</text>',
        f'<text x="{cx:.2f}" y="{cy + 0.2:.2f}" font-size="12.5" '
        f'font-weight="700" text-anchor="middle" fill="#ffffff">'
        f'{_esc(label)}</text>',
    ]


def _pill(
    cx: float,
    cy: float,
    width: float,
    height: float,
    fill: str,
    *,
    angle: float = 0.0,
    opacity: float = 1.0,
) -> str:
    return (
        f'<g transform="translate({cx:.2f} {cy:.2f}) '
        f'rotate({angle:.2f})" opacity="{opacity:.2f}">'
        f'<rect x="{-width / 2:.2f}" y="{-height / 2:.2f}" '
        f'width="{width:.2f}" height="{height:.2f}" '
        f'rx="{height / 2:.2f}" fill="{fill}" stroke="#ffffff" '
        f'stroke-width="1.4" filter="url(#laci-soft-shadow)"/>'
        f'<rect x="{-width / 2 + 4:.2f}" y="{-height / 2 + 2.2:.2f}" '
        f'width="{max(2.0, width - 8):.2f}" height="1.5" rx="0.75" '
        f'fill="#ffffff" opacity="0.35"/>'
        f'</g>'
    )


def _leader(
    x1: float, y1: float, x2: float, y2: float, color: str = "#94a3b8"
) -> str:
    return (
        f'<path d="M {x1:.2f} {y1:.2f} L {x2:.2f} {y2:.2f}" fill="none" '
        f'stroke="{color}" stroke-width="0.9" stroke-linecap="round" '
        f'stroke-dasharray="2.2 2.2" opacity="0.9"/>'
        f'<circle cx="{x2:.2f}" cy="{y2:.2f}" r="1.6" fill="{color}"/>'
    )


def _tss_straight(x: float, y: float = DNA_Y) -> str:
    return (
        f'<line x1="{x:.2f}" y1="{y - 17:.2f}" x2="{x:.2f}" '
        f'y2="{y + 17:.2f}" stroke="#dc2626" stroke-width="2" '
        f'stroke-dasharray="3.5 2.5" stroke-linecap="round"/>'
        f'<path d="M {x:.2f} {y - 17:.2f} l 7 -4 l 0 8 Z" fill="#dc2626"/>'
    )


def _tss_loop(deg: float) -> str:
    px, py = _ellipse_point(LOOP_CX, LOOP_CY, LOOP_RX, LOOP_RY, deg,
                            LOOP_TAPER)
    tangent = _tangent_angle(LOOP_CX, LOOP_CY, LOOP_RX, LOOP_RY, deg)
    nx = math.sin(math.radians(tangent))
    ny = -math.cos(math.radians(tangent))
    x1, y1 = px - nx * 17, py - ny * 17
    x2, y2 = px + nx * 17, py + ny * 17
    return (
        f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" '
        f'y2="{y2:.2f}" stroke="#dc2626" stroke-width="2" '
        f'stroke-dasharray="3.5 2.5" stroke-linecap="round"/>'
        f'<circle cx="{px:.2f}" cy="{py:.2f}" r="2.2" fill="#dc2626"/>'
    )


# ---------------------------------------------------------------------------
# Proteínas y ARN
# ---------------------------------------------------------------------------
def _rnap_group(cx: float, cy: float, *, blocked: bool,
                scale: float = 1.0) -> str:
    body = (
        "M -42 -8 C -46 -34 -26 -48 -2 -48 "
        "C 22 -48 42 -34 44 -10 C 46 12 34 30 18 34 "
        "C 10 36 6 32 4 24 C 3 18 2 10 0 10 "
        "C -2 10 -3 18 -4 24 C -6 32 -10 36 -18 34 "
        "C -34 30 -44 14 -42 -8 Z"
    )
    outline = "#b45309" if not blocked else "#dc2626"
    dash = ' stroke-dasharray="5 4"' if blocked else ""
    extra = ""
    if blocked:
        extra = (
            f'<circle cx="34" cy="-34" r="10" fill="#dc2626"/>'
            f'<path d="M 28 -40 L 40 -28 M 40 -40 L 28 -28" '
            f'stroke="#ffffff" stroke-width="2.2" stroke-linecap="round"/>'
        )
    return (
        f'<g transform="translate({cx:.2f} {cy:.2f}) scale({scale:.3f})" '
        f'filter="url(#laci-rnap-shadow)">'
        f'<path d="{body}" fill="url(#laci-rnap)" stroke="{outline}" '
        f'stroke-width="2"{dash}/>'
        f'<path d="M -32 -18 C -24 -34 -6 -40 10 -36" fill="none" '
        f'stroke="#ffffff" stroke-width="5" stroke-opacity="0.32" '
        f'stroke-linecap="round"/>'
        f'<ellipse cx="-18" cy="-24" rx="13" ry="7" fill="#ffffff" '
        f'opacity="0.28" transform="rotate(-22 -18 -24)"/>'
        f'<path d="M -6 29 C -6 22 -2 17 0 17 C 2 17 6 22 6 29" '
        f'fill="#b45309" opacity="0.35"/>'
        f'<ellipse cx="0" cy="8" rx="4.2" ry="6.5" fill="#92400e" '
        f'opacity="0.30"/>'
        f'{extra}'
        f'</g>'
    )


def _laci_dimer(cx: float, cy: float, scale: float = 1.0,
                *, inducer: bool = False) -> str:
    parts = [
        f'<g transform="translate({cx:.2f} {cy:.2f}) scale({scale:.3f})" '
        f'filter="url(#laci-laci-shadow)">',
        '<circle cx="-10" cy="0" r="13" fill="url(#laci-laci)" '
        'stroke="#4c1d95" stroke-width="1.8"/>',
        '<circle cx="10" cy="0" r="13" fill="url(#laci-laci)" '
        'stroke="#4c1d95" stroke-width="1.8"/>',
        '<circle cx="-14" cy="-4" r="4.6" fill="#ffffff" opacity="0.28"/>',
        '<circle cx="6" cy="-4" r="4.2" fill="#ffffff" opacity="0.22"/>',
        '<path d="M -9 12 L 9 12 L 7 20 L -7 20 Z" fill="#5b21b6" '
        'stroke="#4c1d95" stroke-width="1.4" stroke-linejoin="round"/>',
    ]
    if inducer:
        parts.append(_hexagon(-20, 14, 5.2))
        parts.append(_hexagon(20, 14, 5.2))
    parts.append('</g>')
    return "".join(parts)


def _hexagon(cx: float, cy: float, radius: float) -> str:
    points = []
    for index in range(6):
        angle = math.radians(60 * index - 30)
        points.append((cx + radius * math.cos(angle),
                       cy + radius * math.sin(angle)))
    return (
        f'<path d="{_path(points, close=True)}" fill="url(#laci-inducer)" '
        f'stroke="#b45309" stroke-width="1" stroke-linejoin="round"/>'
        f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{radius * 0.32:.2f}" '
        f'fill="#ffffff" opacity="0.45"/>'
    )


def _laci_bridge(x1: float, x2: float, y: float, dip: float = 48.0) -> str:
    d = (f"M {x1:.2f} {y:.2f} C {x1 + 34:.2f} {y + dip:.2f} "
         f"{x2 - 34:.2f} {y + dip:.2f} {x2:.2f} {y:.2f}")
    return (
        f'<path d="{d}" fill="none" stroke="#4c1d95" stroke-width="15" '
        f'stroke-linecap="round"/>'
        f'<path d="{d}" fill="none" stroke="url(#laci-laci)" '
        f'stroke-width="11" stroke-linecap="round"/>'
        f'<path d="{d}" fill="none" stroke="#ffffff" stroke-width="2.8" '
        f'stroke-opacity="0.26" stroke-linecap="round" '
        f'transform="translate(0 -2)"/>'
    )


def _wavy_mrna(x0: float, y0: float, x1: float, y1: float,
               amp: float = 11.0, waves: float = 5.0) -> str:
    dx = x1 - x0
    dy = y1 - y0
    length = math.hypot(dx, dy) or 1.0
    nx, ny = -dy / length, dx / length
    points: list[tuple[float, float]] = []
    for index in range(121):
        t = index / 120.0
        offset = amp * math.sin(2.0 * math.pi * waves * t)
        points.append((x0 + dx * t + nx * offset,
                       y0 + dy * t + ny * offset))
    ticks: list[str] = []
    for index in range(10, 121, 10):
        px, py = points[index]
        ticks.append(
            f'<line x1="{px - nx * 3.4:.2f}" y1="{py - ny * 3.4:.2f}" '
            f'x2="{px + nx * 3.4:.2f}" y2="{py + ny * 3.4:.2f}" '
            f'stroke="#047857" stroke-width="1" opacity="0.55"/>'
        )
    return (
        f'<path d="{_path(points)}" fill="none" stroke="#0f172a" '
        f'stroke-width="6" stroke-opacity="0.07" stroke-linecap="round" '
        f'transform="translate(0 2)"/>'
        f'<path d="{_path(points)}" fill="none" stroke="url(#laci-mrna)" '
        f'stroke-width="4.2" stroke-linecap="round"/>'
        f'<path d="{_path(points)}" fill="none" stroke="#ffffff" '
        f'stroke-width="1.2" stroke-opacity="0.4" stroke-linecap="round"/>'
        + "".join(ticks)
    )


def _transcription_arrow(x_start: float, x_end: float, y: float) -> list[str]:
    return [
        f'<line x1="{x_start:.2f}" y1="{y:.2f}" x2="{x_end + 12:.2f}" '
        f'y2="{y:.2f}" stroke="url(#laci-green-arrow)" stroke-width="5.5" '
        f'stroke-linecap="round"/>',
        f'<path d="M {x_end:.2f} {y:.2f} l 15 -8.5 l 0 17 Z" '
        f'fill="#047857"/>',
        f'<path d="M {x_start:.2f} {y - 1.4:.2f} L {x_end + 20:.2f} '
        f'{y - 1.4:.2f}" stroke="#ffffff" stroke-width="1.2" '
        f'stroke-opacity="0.35" stroke-linecap="round"/>',
    ]


def _motion_arrow() -> str:
    d = "M 866 230 C 910 214 950 190 992 174"
    return (
        f'<path d="{d}" fill="none" stroke="#7c3aed" stroke-width="2" '
        f'stroke-dasharray="5 4" stroke-linecap="round" opacity="0.75"/>'
        f'<path d="M 992 174 l -10 -1 l 5 8 Z" fill="#7c3aed" opacity="0.85"/>'
    )


# ---------------------------------------------------------------------------
# Paneles
# ---------------------------------------------------------------------------
def _panel_frame(state: str) -> list[str]:
    clip = "laci-clip-a" if state == "repressed" else "laci-clip-b"
    accent = "laci-accent-a" if state == "repressed" else "laci-accent-b"
    halo = "laci-halo-a" if state == "repressed" else "laci-halo-b"
    halo_cx = 750 if state == "repressed" else 742
    halo_cy = 128 if state == "repressed" else 180
    return [
        f'<rect x="0" y="0" width="{PANEL_W}" height="{PANEL_H}" rx="18" '
        f'fill="url(#laci-panel-fill)" stroke="#e2e8f0" '
        f'filter="url(#laci-card-shadow)"/>',
        f'<g clip-path="url(#{clip})">',
        f'<rect x="0" y="0" width="{PANEL_W}" height="5" fill="url(#{accent})"/>',
        f'<rect x="0" y="22" width="5" height="{PANEL_H - 44}" rx="2.5" '
        f'fill="url(#{accent})" opacity="0.95"/>',
        f'<ellipse cx="{halo_cx}" cy="{halo_cy}" rx="190" ry="150" '
        f'fill="url(#{halo})"/>',
        '</g>',
    ]


def _state_header(state: str) -> list[str]:
    if state == "repressed":
        badge = "laci-badge-a"
        title = "A · REPRIMIDO"
        subtitle = "sin transcripción"
        headline = "LacI une O1 y O3: puente proteico"
        subline = ("El ADN intermedio forma un loop; la RNAP queda "
                   "bloqueada.")
        chip = "PUENTE PROTEICO · O1–O3"
        chip_fill, chip_stroke, chip_text = (
            "#f5f3ff", "#ddd6fe", "#6d28d9")
        icon = ('<path d="M 37 38 L 49 50 M 49 38 L 37 50" fill="none" '
                'stroke="#ffffff" stroke-width="2.2" stroke-linecap="round"/>')
    else:
        badge = "laci-badge-b"
        title = "B · ACTIVO"
        subtitle = "transcripción"
        headline = "El inductor libera a LacI del operador"
        subline = "RNAP transcribe lacZYA y produce mRNA."
        chip = "LacI LIBERADO · SIN PUENTE"
        chip_fill, chip_stroke, chip_text = (
            "#ecfdf5", "#a7f3d0", "#047857")
        icon = ('<path d="M 36 44 L 42 50 L 52 38" fill="none" '
                'stroke="#ffffff" stroke-width="2.4" stroke-linecap="round" '
                'stroke-linejoin="round"/>')

    return [
        f'<g filter="url(#laci-badge-shadow)">',
        f'<rect x="24" y="20" width="196" height="48" rx="13" '
        f'fill="url(#{badge})"/>',
        f'<circle cx="43" cy="44" r="9.5" fill="#ffffff" opacity="0.16"/>',
        icon,
        f'<text x="58" y="39" font-size="13" font-weight="700" '
        f'fill="#ffffff" letter-spacing="0.2">{_esc(title)}</text>',
        f'<text x="58" y="55" font-size="9.6" fill="#ffffff" '
        f'opacity="0.92">{_esc(subtitle)}</text>',
        '</g>',
        f'<text x="240" y="39" font-size="13.5" font-weight="700" '
        f'fill="#0f172a">{_esc(headline)}</text>',
        f'<text x="240" y="58" font-size="10.8" fill="#475569">'
        f'{_esc(subline)}</text>',
        f'<rect x="930" y="20" width="198" height="28" rx="14" '
        f'fill="{chip_fill}" stroke="{chip_stroke}"/>',
        f'<text x="1029" y="38.5" font-size="8.4" font-weight="700" '
        f'text-anchor="middle" letter-spacing="0.9" fill="{chip_text}">'
        f'{_esc(chip)}</text>',
    ]


def _genes() -> list[str]:
    out: list[str] = []
    for label, (x, width, fill) in GENES.items():
        out.extend(_gene_arrow(x, width, label, fill))
    return out


def _regulatory_straight(state: str) -> list[str]:
    out = [
        _pill(O2_CX, DNA_Y, 26, 12, "url(#laci-operator)"),
        _pill(O1_CX, DNA_Y, 28, 13, "url(#laci-operator)"),
        _pill(O3_CX, DNA_Y, 28, 13, "url(#laci-operator)"),
    ]
    if state == "active":
        out.append(_pill(P_LAC_CX, DNA_Y, P_LAC_W, 15, "url(#laci-promoter)"))
    return out


def _regulatory_loop() -> list[str]:
    p_lac = _ellipse_point(LOOP_CX, LOOP_CY, LOOP_RX, LOOP_RY, 170.0,
                           LOOP_TAPER)
    angle = _tangent_angle(LOOP_CX, LOOP_CY, LOOP_RX, LOOP_RY, 170.0)
    return [
        _pill(p_lac[0], p_lac[1], 24, 13, "url(#laci-promoter)",
              angle=angle),
        _tss_loop(150.0),
    ]


def _regulatory_labels(state: str) -> list[str]:
    out = [
        # O1 verificado.
        '<text x="600" y="215" font-size="9.8" font-weight="700" '
        'text-anchor="end" fill="#5b21b6">O1 ✓</text>',
        _leader(604, 211, 636, 236, "#7c3aed"),
        # O2 derivado.
        '<text x="527" y="215" font-size="9.8" font-weight="700" '
        'text-anchor="middle" fill="#5b21b6">O2*</text>',
        _leader(527, 219, 527, 231, "#7c3aed"),
        # O3 derivado.
        '<text x="890" y="215" font-size="9.8" font-weight="700" '
        'fill="#5b21b6">O3*</text>',
        _leader(886, 211, 866, 236, "#7c3aed"),
    ]
    if state == "repressed":
        out += [
            '<text x="580" y="125" font-size="9.5" font-weight="700" '
            'text-anchor="end" fill="#047857">P_lac (aprox.)</text>',
            _leader(586, 129, 626, 139, "#059669"),
            '<text x="590" y="181" font-size="9.5" font-weight="700" '
            'text-anchor="end" fill="#b91c1c">TSS ≈ 366344</text>',
            _leader(596, 177, 640, 170, "#dc2626"),
            '<rect x="640" y="189" width="120" height="19" rx="9.5" '
            'fill="#ffffff" opacity="0.94" stroke="#fecaca" '
            'filter="url(#laci-soft-shadow)"/>',
            '<circle cx="651" cy="198.5" r="3.2" fill="#dc2626"/>',
            '<text x="659" y="201.5" font-size="9.2" font-weight="700" '
            'fill="#b91c1c">RNAP bloqueada</text>',
        ]
    else:
        out += [
            '<text x="660" y="190" font-size="9.5" font-weight="700" '
            'text-anchor="end" fill="#047857">P_lac (aprox.)</text>',
            _leader(666, 194, 696, 232, "#059669"),
            '<text x="790" y="215" font-size="9.5" font-weight="700" '
            'fill="#b91c1c">TSS ≈ 366344</text>',
            _leader(786, 211, 764, 236, "#dc2626"),
        ]
    return out


def _dna_for_state(state: str) -> list[str]:
    out: list[str] = []
    if state == "repressed":
        out.extend(_straight_dna(32, O1_CX))
        out.extend(_straight_dna(O3_CX, 1120))
    else:
        out.extend(_straight_dna(32, 1120))
    return out


def _loop_group() -> list[str]:
    neck_ring, neck_out = _loop_paths()
    out: list[str] = [
        # Halo interior del loop.
        f'<ellipse cx="{LOOP_CX}" cy="{LOOP_CY}" rx="{LOOP_RX + 18}" '
        f'ry="{LOOP_RY + 16}" fill="#dbeafe" opacity="0.16"/>',
    ]
    out.extend(_ribbon(neck_ring, band_color="#e0f2fe", band_opacity=0.72,
                       period=47.0, rung_every=10.5))
    # El cuello de salida pasa por encima: halo blanco para leer el cruce.
    out.append(
        f'<path d="{_path(neck_out)}" fill="none" stroke="#ffffff" '
        f'stroke-width="25" stroke-linecap="round" stroke-linejoin="round" '
        f'opacity="0.95"/>'
    )
    out.extend(_ribbon(neck_out, band_color="#e0f2fe", band_opacity=0.72,
                       period=47.0, rung_every=10.5))
    return out


def _panel_repressed() -> list[str]:
    out = _panel_frame("repressed")
    out += _state_header("repressed")
    out += _dna_for_state("repressed")
    out += _genes()
    # RNAP detrás de la cinta del loop (la cinta pasa por su surco).
    out.append(_rnap_group(700, 158, blocked=True, scale=0.90))
    out += _loop_group()
    out += _regulatory_straight("repressed")
    out += _regulatory_loop()
    # Puente y lóbulos de LacI.
    out.append(_laci_bridge(O1_CX, O3_CX, 245.0, dip=48.0))
    out.append(_laci_dimer(O1_CX, 239, 1.0))
    out.append(_laci_dimer(O3_CX, 239, 1.0))
    out += _regulatory_labels("repressed")
    # Etiquetas del loop y del represor.
    out += [
        f'<text x="810" y="96" font-size="12.8" font-weight="700" '
        f'text-anchor="middle" fill="#5b21b6">LOOP O1–O3</text>',
        f'<text x="810" y="113" font-size="9" text-anchor="middle" '
        f'fill="#7c3aed">92 pb · 8.76 giros</text>',
        '<text x="750" y="305" font-size="11.2" font-weight="700" '
        'text-anchor="middle" fill="#5b21b6">LacI tetrámero</text>',
        '<text x="750" y="318" font-size="9.0" text-anchor="middle" '
        'fill="#6d28d9">puente proteico O1–O3</text>',
        _leader(750, 300, 750, 288, "#a78bfa"),
        '<text x="56" y="310" font-size="9.0" fill="#64748b">'
        'hebra − · dirección de transcripción ←</text>',
    ]
    return out


def _panel_active() -> list[str]:
    out = _panel_frame("active")
    out += _state_header("active")
    out += _dna_for_state("active")
    out += _genes()
    out += _regulatory_straight("active")
    out += [
        f'<ellipse cx="720" cy="196" rx="74" ry="58" '
        f'fill="url(#laci-halo-b)" opacity="0.75"/>',
    ]
    out.append(_rnap_group(715, 205, blocked=False))
    out.append(_tss_straight(TSS_X))
    # mRNA y flecha de transcripción.
    out.append(_wavy_mrna(737, 166, 480, 80, amp=11.0, waves=5.0))
    out += _transcription_arrow(820, 280, 278)
    # LacI liberado con inductor.
    out += [
        _motion_arrow(),
        '<g transform="translate(1040 145) rotate(-12)">',
        _laci_bridge(-22, 22, 0, dip=24),
        _laci_dimer(-22, 0, 0.78, inducer=True),
        _laci_dimer(22, 0, 0.78, inducer=True),
        '</g>',
    ]
    out += _regulatory_labels("active")
    out += [
        '<text x="800" y="160" font-size="9.8" font-weight="700" '
        'fill="#92400e">RNAP</text>',
        _leader(796, 164, 768, 180, "#b45309"),
        '<text x="812" y="175" font-size="9.1" font-weight="700" '
        'fill="#047857">activa</text>',
        '<text x="455" y="96" font-size="11.4" font-weight="700" '
        'fill="#047857">mRNA</text>',
        _leader(472, 92, 486, 82, "#059669"),
        '<text x="455" y="82" font-size="8.4" font-weight="700" '
        'fill="#0f766e">5′</text>',
        '<text x="1040" y="92" font-size="10.6" font-weight="700" '
        'text-anchor="middle" fill="#5b21b6">LacI + alolactosa</text>',
        '<text x="1040" y="108" font-size="9.1" text-anchor="middle" '
        'fill="#6d28d9">liberado</text>',
        '<text x="1040" y="206" font-size="8.4" text-anchor="middle" '
        'fill="#b45309">inductor</text>',
        '<text x="520" y="298" font-size="9.8" font-weight="700" '
        'text-anchor="middle" fill="#047857">transcripción lacZYA</text>',
        '<text x="750" y="317" font-size="9.0" text-anchor="middle" '
        'fill="#64748b">sin puente O1–O3 · sin loop</text>',
        '<text x="56" y="310" font-size="9.0" fill="#64748b">'
        'hebra − · dirección de transcripción ←</text>',
    ]
    return out


# ---------------------------------------------------------------------------
# Leyenda, pie y documento
# ---------------------------------------------------------------------------
def _legend() -> str:
    items = [
        ("dna", "ADN bicatenario"),
        ("genes", "Gen (lacZ/Y/A/I)"),
        ("operator", "Operador"),
        ("promoter", "Promotor"),
        ("tss", "TSS"),
        ("laci", "LacI tetrámero"),
        ("rnap", "RNAP"),
        ("mrna", "mRNA"),
        ("inducer", "Inductor"),
    ]
    x_positions = [44, 172, 330, 442, 548, 640, 790, 894, 990]
    out: list[str] = []
    for (kind, label), x in zip(items, x_positions):
        if kind == "dna":
            icon = (
                '<path d="M 0 6 C 4 0 8 12 12 6 C 16 0 20 12 24 6" '
                'fill="none" stroke="#1e3a8a" stroke-width="1.6" '
                'stroke-linecap="round"/>'
                '<path d="M 0 6 C 4 12 8 0 12 6 C 16 12 20 0 24 6" '
                'fill="none" stroke="#60a5fa" stroke-width="1.4" '
                'stroke-linecap="round"/>'
                '<path d="M 3 3.6 L 3 8.4 M 9 3.6 L 9 8.4 M 15 3.6 L 15 8.4 '
                'M 21 3.6 L 21 8.4" stroke="#93c5fd" stroke-width="0.9"/>'
            )
            label_x = x + 30
        elif kind == "genes":
            icon = (
                '<rect x="0" y="2" width="5" height="8" rx="1.2" fill="#f59e0b"/>'
                '<rect x="5" y="2" width="5" height="8" rx="1.2" fill="#14b8a6"/>'
                '<rect x="10" y="2" width="5" height="8" rx="1.2" fill="#ec4899"/>'
                '<rect x="15" y="2" width="5" height="8" rx="1.2" fill="#8b5cf6"/>'
            )
            label_x = x + 24
        elif kind == "operator":
            icon = ('<rect x="0" y="2.5" width="18" height="7" rx="3.5" '
                    'fill="url(#laci-operator)"/>')
            label_x = x + 24
        elif kind == "promoter":
            icon = ('<rect x="0" y="2.5" width="18" height="7" rx="3.5" '
                    'fill="url(#laci-promoter)"/>')
            label_x = x + 24
        elif kind == "tss":
            icon = ('<line x1="9" y1="0" x2="9" y2="12" stroke="#dc2626" '
                    'stroke-width="1.8" stroke-dasharray="2.5 1.8"/>'
                    '<path d="M 9 0 l 4 -2 l 0 4 Z" fill="#dc2626"/>')
            label_x = x + 24
        elif kind == "laci":
            icon = ('<circle cx="5" cy="6" r="4.2" fill="#8b5cf6" '
                    'stroke="#4c1d95" stroke-width="0.8"/>'
                    '<circle cx="12" cy="6" r="4.2" fill="#8b5cf6" '
                    'stroke="#4c1d95" stroke-width="0.8"/>')
            label_x = x + 24
        elif kind == "rnap":
            icon = ('<path d="M 1 8 C 0 2 5 -1 9 0 C 13 1 15 5 14 9 '
                    'C 13 12 9 13 7 11 L 8 8 L 5 8 L 5 11 C 3 11 2 10 1 8 Z" '
                    'fill="url(#laci-rnap)" stroke="#b45309" stroke-width="0.7"/>')
            label_x = x + 24
        elif kind == "mrna":
            icon = ('<path d="M 0 7 C 3 1 6 13 9 7 C 12 1 15 13 18 7" '
                    'fill="none" stroke="#059669" stroke-width="1.8" '
                    'stroke-linecap="round"/>')
            label_x = x + 24
        else:
            icon = _hexagon(9, 6, 5.2)
            label_x = x + 24
        out.append(f'<g transform="translate({x} 785)">{icon}</g>')
        out.append(
            f'<text x="{label_x}" y="795" font-size="8.8" fill="#475569">'
            f'{_esc(label)}</text>'
        )
    out.append(
        '<text x="1176" y="795" font-size="8" font-weight="700" '
        'letter-spacing="1.1" text-anchor="end" fill="#94a3b8">LEYENDA</text>'
    )
    return "".join(out)


def _footer(data: dict[str, Any]) -> str:
    o1 = data["o1"]
    o2 = data["o2"]
    o3 = data["o3"]
    o1_o2 = data["o1_o2"]
    o1_o3 = data["o1_o3"]
    return (
        f'<rect x="24" y="778" width="1152" height="84" rx="14" '
        f'fill="#f8fafc" stroke="#e2e8f0"/>'
        + _legend()
        + f'<text x="44" y="814" font-size="8.8" fill="#475569">'
        f'Esquema; no es una simulación 3D. O1 verificado; O2/O3/promotor '
        f'aproximados. O1: {o1["start"]}–{o1["end"]} (PDB 1JWL).'
        f'</text>'
        f'<text x="44" y="829" font-size="8.8" fill="#475569">'
        f'O2/O3: derivados de O1 + offsets documentados '
        f'(O1–O2 ~{o1_o2["distance"]:.0f} pb; O1–O3 ~{o1_o3["distance"]:.0f} pb); '
        f'no verificados base a base. P_lac/RNAP aproximado desde O1 +11; '
        f'TSS ≈ {data["tss"]:.0f}.</text>'
        f'<text x="44" y="844" font-size="8.8" fill="#475569">'
        f'Loop documentado en literatura (Oehler et al. 1990; Schleif 1992), '
        f'no en la geometría simple (no_evidence). '
        f'O1–O2 {o1_o2["distance"]:.0f} pb · {o1_o2["turns"]:.2f} giros · '
        f'{o1_o2["phase"]:.1f}°; O1–O3 {o1_o3["distance"]:.0f} pb · '
        f'{o1_o3["turns"]:.2f} giros · {o1_o3["phase"]:.1f}° '
        f'(fase mod 10.5 pb; no bending). Puente proteico de LacI; '
        f'no es loop extrusion.</text>'
    )


def _header(data: dict[str, Any]) -> str:
    return (
        '<text x="24" y="28" font-size="9.9" font-weight="700" '
        'letter-spacing="1.7" fill="#0f766e">BIOLOGÍA MOLECULAR · '
        'OPERÓN LAC</text>'
        '<text x="24" y="61" font-size="27" font-weight="800" '
        'fill="#0f172a">Represión del operón lac por looping de LacI</text>'
        '<text x="24" y="82" font-size="11.6" fill="#64748b">'
        'Puente proteico O1–O3 · E. coli K-12 · esquema comparativo de dos '
        'estados</text>'
        '<text x="1176" y="28" font-size="9" font-weight="700" '
        'letter-spacing="1.4" text-anchor="end" fill="#94a3b8">FIG. 1</text>'
        '<text x="1176" y="45" font-size="10" text-anchor="end" '
        'fill="#334155">E. coli K-12 · NC_000913.3</text>'
        '<text x="1176" y="62" font-size="9.6" text-anchor="end" '
        'fill="#6d28d9">LacI · tetrámero · O1–O3</text>'
        '<text x="1176" y="79" font-size="9.1" text-anchor="end" '
        'fill="#94a3b8">vista esquemática, no a escala</text>'
        '<line x1="24" y1="94" x2="1176" y2="94" stroke="#e2e8f0" '
        'stroke-width="1"/>'
        '<line x1="24" y1="94" x2="280" y2="94" stroke="#14b8a6" '
        'stroke-width="2.4" stroke-linecap="round"/>'
    )


def _svg_open(data: dict[str, Any]) -> str:
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" '
        f'height="{HEIGHT}" viewBox="0 0 {WIDTH} {HEIGHT}" '
        f'font-family="{FONT}" role="img" '
        f'aria-labelledby="laci-design-title laci-design-desc">'
        f'<title id="laci-design-title">Represión del operón lac por '
        f'looping de LacI: dos estados</title>'
        f'<desc id="laci-design-desc">Esquema comparativo de dos estados de '
        f'represión del operón lac por el puente proteico del tetrámero LacI '
        f'entre O1 y O3. No es loop extrusion. No es una simulación 3D; no es '
        f'un cálculo de bending. O1 está verificado; O2/O3 y el promotor son '
        f'aproximados. El loop se apoya en literatura, no en la geometría '
        f'simple.</desc>'
        f'<rect x="0" y="0" width="{WIDTH}" height="{HEIGHT}" fill="#ffffff"/>'
        f'<rect x="0" y="0" width="{WIDTH}" height="{HEIGHT}" '
        f'fill="url(#laci-dots)" opacity="0.55"/>'
        f'<circle cx="1080" cy="-20" r="430" fill="url(#laci-bg-wash-a)"/>'
        f'<circle cx="80" cy="890" r="420" fill="url(#laci-bg-wash-b)"/>'
        + _defs()
        + _header(data)
    )


def render_laci_design_svg(case: dict[str, Any] | None = None) -> str:
    """Devuelve la figura SVG autocontenida de los dos estados de LacI."""
    data = _design_data(case)
    out: list[str] = [_svg_open(data)]
    out.append(f'<g transform="translate({PANEL_X} {PANEL_A_Y})">')
    out += _panel_repressed()
    out.append('</g>')
    out.append(f'<g transform="translate({PANEL_X} {PANEL_B_Y})">')
    out += _panel_active()
    out.append('</g>')
    out.append(_footer(data))
    out.append('</svg>')
    return "\n".join(out)


# ---------------------------------------------------------------------------
# HTML autocontenido
# ---------------------------------------------------------------------------
def render_design_html(svg: str | None = None) -> str:
    """Envuelve el SVG en un HTML autocontenido, sin assets externos."""
    svg = svg if svg is not None else render_laci_design_svg()
    return f"""<!DOCTYPE html>
<html lang="es">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>LacI · represión por looping · DNA Token BAC</title>
<style>
  :root {{
    color-scheme: light;
    --ink: #0f172a;
    --muted: #64748b;
    --line: #e2e8f0;
    --teal: #0f766e;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    padding: 32px 20px 48px;
    background:
      radial-gradient(circle at 85% 0%, #e0f2fe 0%, transparent 45%),
      radial-gradient(circle at 10% 100%, #fef3c7 0%, transparent 40%),
      #f1f5f9;
    color: var(--ink);
    font-family: system-ui, -apple-system, "Segoe UI", Roboto, sans-serif;
  }}
  main {{
    max-width: 1240px;
    margin: 0 auto;
  }}
  .topline {{
    display: flex;
    justify-content: space-between;
    align-items: baseline;
    gap: 16px;
    margin: 0 4px 14px;
    color: var(--muted);
    font-size: 12px;
    letter-spacing: .08em;
    text-transform: uppercase;
  }}
  .topline strong {{ color: var(--teal); }}
  .card {{
    background: #fff;
    border: 1px solid var(--line);
    border-radius: 24px;
    padding: 14px;
    box-shadow: 0 24px 70px rgba(15, 23, 42, .12);
    overflow: hidden;
  }}
  .card svg {{ display: block; width: 100%; height: auto; }}
  .caption {{
    display: grid;
    grid-template-columns: minmax(0, 1fr) auto;
    gap: 18px;
    align-items: start;
    margin: 16px 4px 0;
    color: var(--muted);
    font-size: 12.5px;
    line-height: 1.55;
  }}
  .caption strong {{ color: var(--ink); }}
  .links {{
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
    justify-content: flex-end;
  }}
  .links a {{
    display: inline-block;
    padding: 7px 12px;
    border: 1px solid #cbd5e1;
    border-radius: 999px;
    color: #0f172a;
    text-decoration: none;
    background: #fff;
    font-size: 12px;
    white-space: nowrap;
  }}
  .links a:hover {{ border-color: var(--teal); color: var(--teal); }}
  @media (max-width: 760px) {{
    body {{ padding: 18px 10px 32px; }}
    .card {{ padding: 8px; border-radius: 18px; }}
    .caption {{ grid-template-columns: 1fr; }}
    .links {{ justify-content: flex-start; }}
  }}
</style>
</head>
<body>
<main>
  <div class="topline">
    <span><strong>DNA Token BAC</strong> · visualización de topología</span>
    <span>figura esquemática · sin imágenes externas</span>
  </div>
  <div class="card">
    {svg}
  </div>
  <div class="caption">
    <p><strong>Looping de LacI, no loop extrusion.</strong> Dos estados
    comparados: el tetrámero une O1 y O3 y forma un puente proteico que
    secuestra el promotor; el inductor lo libera y la RNAP transcribe
    <em>lacZYA</em>. Esquema sin simulación 3D. O1 verificado
    (366323–366343; PDB 1JWL); O2/O3 y promotor aproximados. El loop se
    apoya en literatura; la geometría simple da <code>no_evidence</code>.</p>
    <div class="links">
      <a href="laci_design.svg" download>Descargar SVG</a>
      <a href="../../DNA_VISUALIZATION_DESIGN.md">Notas de diseño</a>
    </div>
  </div>
</main>
</body>
</html>
"""


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def write_design_example(
    outdir: Path, case: dict[str, Any] | None = None
) -> dict[str, Path]:
    """Escribe ``laci_design.svg`` y ``laci_design.html`` en ``outdir``."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    svg = render_laci_design_svg(case)
    svg_path = outdir / "laci_design.svg"
    html_path = outdir / "laci_design.html"
    svg_path.write_text(svg, encoding="utf-8")
    html_path.write_text(render_design_html(svg), encoding="utf-8")
    return {"svg": svg_path, "html": html_path}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Figura SVG de la represión del operón lac por LacI."
    )
    parser.add_argument(
        "--demo", metavar="DIR",
        help="escribe laci_design.svg y laci_design.html en DIR",
    )
    parser.add_argument(
        "--out", metavar="DIR",
        help="alias de --demo",
    )
    parser.add_argument("--svg", metavar="FILE", help="escribe el SVG en FILE")
    parser.add_argument("--html", metavar="FILE",
                        help="escribe el HTML en FILE")
    args = parser.parse_args(argv)

    if args.demo or args.out:
        paths = write_design_example(Path(args.demo or args.out))
        print(f"SVG:  {paths['svg']}")
        print(f"HTML: {paths['html']}")
        return 0

    svg = render_laci_design_svg()
    wrote = False
    if args.svg:
        path = Path(args.svg)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(svg, encoding="utf-8")
        print(f"SVG:  {path}")
        wrote = True
    if args.html:
        path = Path(args.html)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(render_design_html(svg), encoding="utf-8")
        print(f"HTML: {path}")
        wrote = True
    if not wrote:
        print(svg)
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
