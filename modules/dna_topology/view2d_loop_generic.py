"""Motor genérico de figuras para regulación por loop de ADN.

Recibe un caso declarativo (genes, promotor, operadores, represor, inductor,
loop y estados) y genera una figura SVG de dos estados + un inset a escala.
No está atado a LacI: sirve para cualquier loop de puente proteico.

Qué es: un esquema visual reutilizable. Qué no es: una simulación 3D, un
cálculo de bending ni una prueba de que el loop exista.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

from .view2d_design import (
    DNA_Y,
    FONT,
    PANEL_H,
    PANEL_W,
    _defs,
    _ellipse_point,
    _ellipse_points,
    _esc,
    _gene_arrow,
    _hexagon,
    _laci_bridge,
    _laci_dimer,
    _leader,
    _panel_frame,
    _path,
    _pill,
    _ribbon,
    _rnap_group,
    _sample_cubic,
    _straight_dna,
    _transcription_arrow,
    _wavy_mrna,
)

WIDTH = 1200
HEIGHT = 1010
DNA_X0 = 40.0
DNA_X1 = 1120.0
PANEL_A_Y = 92
PANEL_B_Y = 440


def _x(pos: float) -> float:
    return DNA_X0 + float(pos) * (DNA_X1 - DNA_X0)


def _safe_color(value: Any) -> str:
    """Acepta solo colores SVG conocidos; evita inyección desde JSON."""
    text = str(value or "").strip()
    if text.startswith("url(#") and text.endswith(")") and len(text) < 60:
        inner = text[5:-1]
        if inner.replace("-", "").replace("_", "").isalnum():
            return text
    if (len(text) == 7 and text.startswith("#")
            and all(ch in "0123456789abcdefABCDEF" for ch in text[1:])):
        return text
    return "url(#laci-gene-z)"


def _site_map(case: dict[str, Any]) -> dict[str, float]:
    out: dict[str, float] = {}
    for element in case.get("elements") or []:
        if element.get("kind") == "operator":
            out[str(element["name"])] = _x(float(element["pos"]))
    return out


def _promoter(case: dict[str, Any]) -> dict[str, Any] | None:
    return next((item for item in case.get("elements") or []
                 if item.get("kind") == "promoter"), None)


def _tss(case: dict[str, Any]) -> float | None:
    item = next((item for item in case.get("elements") or []
                 if item.get("kind") == "tss"), None)
    return _x(float(item["pos"])) if item else None


def _loop_sites(case: dict[str, Any]) -> tuple[float, float, str, str]:
    loop = (case.get("loops") or [{}])[0]
    sites = _site_map(case)
    a = str(loop.get("site_a") or "")
    b = str(loop.get("site_b") or "")
    xa = sites.get(a, _x(0.36))
    xb = sites.get(b, _x(0.54))
    if xa > xb:
        xa, xb, a, b = xb, xa, b, a
    return xa, xb, a, b


def _phase(loop: dict[str, Any]) -> tuple[float, float, str]:
    distance = float(loop.get("distance_bp") or 0.0)
    turns = distance / 10.5 if distance else 0.0
    phase = (turns - math.floor(turns)) * 360.0 if distance else 0.0
    nearest = round(turns)
    same_dev = abs(distance - nearest * 10.5)
    half = round(turns - 0.5) + 0.5
    opp_dev = abs(distance - half * 10.5)
    if same_dev <= 1.5:
        label = "same_face"
    elif opp_dev <= 1.5:
        label = "opposite_face"
    else:
        label = "intermediate"
    return turns, phase, label


def _loop_evidenced(case: dict[str, Any]) -> bool:
    loop = (case.get("loops") or [{}])[0]
    status = str(loop.get("status") or "")
    evidence = str(loop.get("evidence_kind") or "")
    return status in {"candidate", "documented", "literature_documented",
                      "synthetic"} or evidence in {
        "literature_documented", "synthetic", "curated", "measured"}


def _panel_header(case: dict[str, Any], state: dict[str, Any]) -> list[str]:
    active = bool(state.get("active"))
    badge_fill = "#dc2626" if not active else "#059669"
    badge_icon = (
        '<path d="M 37 38 L 49 50 M 49 38 L 37 50" fill="none" '
        'stroke="#ffffff" stroke-width="2.2" stroke-linecap="round"/>'
        if not active else
        '<path d="M 36 44 L 42 50 L 52 38" fill="none" stroke="#ffffff" '
        'stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round"/>'
    )
    title = str(state.get("title") or "")
    badge = str(state.get("badge") or "")
    caption = str(state.get("caption") or "")
    return [
        f'<g filter="url(#laci-badge-shadow)">',
        f'<rect x="24" y="20" width="196" height="48" rx="13" '
        f'fill="{badge_fill}"/>',
        f'<circle cx="43" cy="44" r="9.5" fill="#ffffff" opacity="0.16"/>',
        badge_icon,
        f'<text x="58" y="39" font-size="12.4" font-weight="700" '
        f'fill="#ffffff">{_esc(badge)}</text>',
        f'<text x="58" y="55" font-size="9.2" fill="#ffffff" '
        f'opacity="0.92">{_esc(state.get("subtitle") or "")}</text>',
        '</g>',
        f'<text x="240" y="39" font-size="13.2" font-weight="700" '
        f'fill="#0f172a">{_esc(title)}</text>',
        f'<text x="240" y="58" font-size="10.4" fill="#475569">'
        f'{_esc(caption)}</text>',
        f'<rect x="918" y="20" width="210" height="28" rx="14" '
        f'fill="#f8fafc" stroke="#e2e8f0"/>',
        f'<text x="1023" y="38" font-size="8.2" font-weight="700" '
        f'text-anchor="middle" fill="#475569">'
        f'{_esc(case.get("system", ""))}</text>',
    ]


def _genes(case: dict[str, Any]) -> list[str]:
    out: list[str] = []
    for gene in case.get("genes") or []:
        start = float(gene.get("start", 0.0))
        end = float(gene.get("end", start + 0.1))
        out.extend(_gene_arrow(_x(start), max(30.0, _x(end) - _x(start)),
                               str(gene.get("name") or "gen"),
                               _safe_color(gene.get("color"))))
    return out


def _elements(case: dict[str, Any]) -> list[str]:
    out: list[str] = []
    for element in case.get("elements") or []:
        kind = str(element.get("kind") or "")
        cx = _x(float(element.get("pos", 0.5)))
        label = str(element.get("name") or "")
        if kind == "operator":
            width = max(18.0, float(element.get("width", 0.024)) *
                        (DNA_X1 - DNA_X0))
            out.append(_pill(cx, DNA_Y, width, 7, "url(#laci-operator)"))
        elif kind == "promoter":
            width = max(30.0, float(element.get("width", 0.06)) *
                        (DNA_X1 - DNA_X0))
            out.append(_pill(cx, DNA_Y, width, 7, "url(#laci-promoter)"))
        elif kind == "tss":
            out.append(f'<line x1="{cx:.1f}" y1="{DNA_Y - 18}" '
                       f'x2="{cx:.1f}" y2="{DNA_Y + 14}" stroke="#dc2626" '
                       f'stroke-width="1.6" stroke-dasharray="3,2"/>')
    return out


def _element_labels(case: dict[str, Any]) -> list[str]:
    """Etiquetas al final, con fondo blanco para que no las tape el loop."""
    out: list[str] = []
    for element in case.get("elements") or []:
        kind = str(element.get("kind") or "")
        cx = _x(float(element.get("pos", 0.5)))
        label = str(element.get("name") or "")
        if kind == "operator":
            out.append(f'<rect x="{cx - 22:.1f}" y="{DNA_Y + 14}" '
                       f'width="44" height="14" rx="3" fill="#ffffff" '
                       f'opacity="0.90"/>')
            out.append(f'<text x="{cx:.1f}" y="{DNA_Y + 24}" font-size="9" '
                       f'text-anchor="middle" fill="#5b21b6">'
                       f'{_esc(label)}</text>')
        elif kind == "promoter":
            out.append(f'<rect x="{cx - 42:.1f}" y="{DNA_Y - 44}" '
                       f'width="84" height="14" rx="3" fill="#ffffff" '
                       f'opacity="0.90"/>')
            out.append(f'<text x="{cx:.1f}" y="{DNA_Y - 34}" font-size="9" '
                       f'font-weight="700" text-anchor="middle" '
                       f'fill="#047857">{_esc(label)}</text>')
        elif kind == "tss":
            out.append(f'<rect x="{cx - 16:.1f}" y="{DNA_Y + 36}" '
                       f'width="32" height="12" rx="3" fill="#ffffff" '
                       f'opacity="0.90"/>')
            out.append(f'<text x="{cx:.1f}" y="{DNA_Y + 46}" font-size="8" '
                       f'text-anchor="middle" fill="#dc2626">TSS</text>')
    return out


def _loop_paths(x1: float, x2: float) -> tuple[list[tuple[float, float]],
                                              list[tuple[float, float]],
                                              list[tuple[float, float]]]:
    mid = (x1 + x2) / 2.0
    rx = min(125.0, max(55.0, abs(x2 - x1) * 0.42))
    ry = 70.0
    cy = 120.0
    ring = _ellipse_points(mid, cy, rx, ry, 0.0, 360.0)
    left_point = _ellipse_point(mid, cy, rx, ry, 130.0)
    right_point = _ellipse_point(mid, cy, rx, ry, 50.0)
    arm_left = _sample_cubic((x1, DNA_Y), (x1 + 14, 208),
                             (left_point[0] - 12, 202), left_point)
    arm_right = _sample_cubic(right_point, (right_point[0] + 12, 202),
                              (x2 - 14, 208), (x2, DNA_Y))
    return ring, arm_left, arm_right


def _loop_group(x1: float, x2: float, *, evidenced: bool = True) -> list[str]:
    ring, arm_left, arm_right = _loop_paths(x1, x2)
    if evidenced:
        band, strand, rung = "#e0f2fe", "url(#laci-dna-strand)", "#a8c8e8"
        opacity = 0.72
    else:
        band, strand, rung = "#f1f5f9", "#94a3b8", "#cbd5e1"
        opacity = 0.60
    out = [
        f'<ellipse cx="{(x1 + x2) / 2:.1f}" cy="120" rx="150" ry="92" '
        f'fill="#dbeafe" opacity="0.10"/>',
    ]
    for points in (ring, arm_left, arm_right):
        out.extend(_ribbon(points, band_color=band,
                           band_opacity=opacity, period=47.0,
                           rung_every=10.5, strand_one=strand,
                           strand_two=strand, rung_color=rung))
    return out


def _repressor(case: dict[str, Any], x1: float, x2: float,
               *, active: bool, evidenced: bool = True) -> list[str]:
    name = _esc(case.get("repressor", "represor"))
    if active:
        out = [
            '<g transform="translate(1040 150) rotate(-10)">',
            _laci_bridge(-22, 22, 0, dip=24),
            _laci_dimer(-22, 0, 0.78, inducer=True),
            _laci_dimer(22, 0, 0.78, inducer=True),
            '</g>',
            f'<text x="1040" y="98" font-size="10" font-weight="700" '
            f'text-anchor="middle" fill="#5b21b6">{name} + inductor</text>',
            f'<text x="1040" y="214" font-size="8.4" text-anchor="middle" '
            f'fill="#b45309">liberado</text>',
        ]
        return out
    opacity = "1" if evidenced else "0.55"
    label = ("puente proteico" if evidenced
             else "puente no verificado")
    return [
        f'<g opacity="{opacity}">',
        _laci_bridge(x1, x2, 245.0, dip=48.0),
        _laci_dimer(x1, 239, 1.0),
        _laci_dimer(x2, 239, 1.0),
        '</g>',
        f'<text x="{(x1 + x2) / 2:.1f}" y="307" font-size="10.8" '
        f'font-weight="700" text-anchor="middle" fill="#5b21b6">'
        f'{name} · {label}</text>',
    ]


def _state_panel(case: dict[str, Any], state: dict[str, Any]) -> list[str]:
    active = bool(state.get("active"))
    out = _panel_frame("active" if active else "repressed")
    out += _panel_header(case, state)
    promoter = _promoter(case)
    px = _x(float(promoter["pos"])) if promoter else _x(0.5)
    x1, x2, a, b = _loop_sites(case)
    evidenced = _loop_evidenced(case)
    if active:
        out += _straight_dna(32, 1120)
        out += _genes(case)
        out += _elements(case)
        out.append(_rnap_group(px + 6, 186, blocked=False))
        tss = _tss(case)
        if tss is not None:
            out.append(_wavy_mrna(px + 42, 170, 470, 92, amp=10.0, waves=5.0))
            out += _transcription_arrow(820, 300, 280)
        out += [
            f'<rect x="{px - 42:.1f}" y="137" width="96" height="14" '
            f'rx="3" fill="#ffffff" opacity="0.90"/>',
            f'<text x="{px + 6:.1f}" y="148" font-size="9.6" '
            f'font-weight="700" text-anchor="middle" fill="#92400e">'
            f'RNAP activa</text>',
            '<text x="455" y="96" font-size="10.4" font-weight="700" '
            'fill="#047857">mRNA</text>',
        ]
        out += _repressor(case, x1, x2, active=True, evidenced=evidenced)
        out += _element_labels(case)
    else:
        out += _straight_dna(32, x1)
        out += _straight_dna(x2, 1120)
        out += _genes(case)
        out += _elements(case)
        out += _loop_group(x1, x2, evidenced=evidenced)
        out.append(f'<ellipse cx="{px + 6:.1f}" cy="186" rx="74" ry="54" '
                   f'fill="#ffffff" opacity="0.92"/>')
        out.append(_rnap_group(px + 6, 186, blocked=True, scale=0.92))
        out += _repressor(case, x1, x2, active=False, evidenced=evidenced)
        out += _element_labels(case)
        out += [
            f'<rect x="{px - 52:.1f}" y="137" width="116" height="14" '
            f'rx="3" fill="#ffffff" opacity="0.90"/>',
            f'<text x="{px + 6:.1f}" y="148" font-size="9.6" '
            f'font-weight="700" text-anchor="middle" fill="#b91c1c">'
            f'RNAP bloqueada</text>',
            f'<text x="{(x1 + x2) / 2:.1f}" y="96" font-size="12" '
            f'font-weight="700" text-anchor="middle" fill="#5b21b6">'
            f'LOOP {_esc(a)}–{_esc(b)}</text>',
        ]
        if not evidenced:
            out.append(f'<text x="{(x1 + x2) / 2:.1f}" y="112" '
                       f'font-size="8.4" text-anchor="middle" fill="#b45309">'
                       f'loop no verificado</text>')
    return out


def _scale_inset(case: dict[str, Any]) -> str:
    loop = (case.get("loops") or [{}])[0]
    distance = float(loop.get("distance_bp") or 0.0)
    turns, phase, phase_class = _phase(loop)
    px_per_bp = 0.80
    x = 44.0
    y = 900.0
    lin_len = max(40.0, min(330.0, distance * px_per_bp))
    radius = max(8.0, distance * px_per_bp / (2 * math.pi))
    loop_cx = 760.0
    loop_cy = 900.0
    dial_cx, dial_cy, dial_r = 1080.0, 900.0, 28.0
    out: list[str] = [
        '<rect x="24" y="812" width="1152" height="150" rx="14" '
        'fill="#f8fafc" stroke="#e2e8f0"/>',
        '<text x="44" y="836" font-size="11" font-weight="700" '
        'fill="#0f172a">Inset a escala: distancia, giros y fase</text>',
        f'<text x="44" y="852" font-size="8.4" fill="#64748b">'
        f'{_esc(loop.get("site_a"))}–{_esc(loop.get("site_b"))} · '
        f'{distance:.0f} pb · {turns:.2f} giros · fase {phase:.1f}° · '
        f'{phase_class}</text>',
        f'<line x1="{x}" y1="{y}" x2="{x + lin_len}" y2="{y}" '
        f'stroke="#1d4ed8" stroke-width="4" stroke-linecap="round"/>',
        f'<text x="{x + lin_len / 2}" y="{y - 10}" font-size="8" '
        f'text-anchor="middle" fill="#1d4ed8">distancia lineal</text>',
        f'<text x="{x + lin_len / 2}" y="{y + 18}" font-size="8" '
        f'text-anchor="middle" fill="#475569">{distance:.0f} pb</text>',
        f'<circle cx="{loop_cx}" cy="{loop_cy}" r="{radius:.2f}" '
        f'fill="#7c3aed" opacity="0.10" stroke="#6d28d9" stroke-width="2"/>',
        f'<text x="{loop_cx}" y="{loop_cy - radius - 12}" font-size="8" '
        f'text-anchor="middle" fill="#5b21b6">circunferencia = '
        f'{distance:.0f} pb</text>',
    ]
    n_ticks = max(1, int(round(distance / 10.5)))
    for tick in range(n_ticks):
        angle = 360.0 * tick / n_ticks
        rad = math.radians(angle)
        x0 = loop_cx + (radius - 4) * math.cos(rad)
        y0 = loop_cy + (radius - 4) * math.sin(rad)
        x1 = loop_cx + (radius + 4) * math.cos(rad)
        y1 = loop_cy + (radius + 4) * math.sin(rad)
        out.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" '
                   f'y2="{y1:.1f}" stroke="#6d28d9" stroke-width="0.8"/>')
    out += [
        f'<circle cx="{dial_cx}" cy="{dial_cy}" r="{dial_r}" fill="#ffffff" '
        f'stroke="#cbd5e1"/>',
        f'<line x1="{dial_cx}" y1="{dial_cy}" '
        f'x2="{dial_cx + (dial_r - 5) * math.sin(math.radians(phase)):.1f}" '
        f'y2="{dial_cy - (dial_r - 5) * math.cos(math.radians(phase)):.1f}" '
        f'stroke="#1d4ed8" stroke-width="2"/>',
        f'<text x="{dial_cx}" y="{dial_cy + dial_r + 18}" font-size="8" '
        f'text-anchor="middle" fill="#1d4ed8">fase {phase:.1f}°</text>',
        f'<text x="{dial_cx}" y="{dial_cy + dial_r + 30}" font-size="7" '
        f'text-anchor="middle" fill="#6b7280">{phase_class}</text>',
        '<text x="44" y="952" font-size="7.8" fill="#6b7280">'
        'Misma escala horizontal; la circunferencia del círculo idealizado = '
        'distancia genómica. Fase = ángulo helicoidal módulo 10.5 pb; no se '
        'calculan ángulos de bending ni una trayectoria 3D.</text>',
    ]
    return "".join(out)


def render_generic_svg(case: dict[str, Any]) -> str:
    """Figura de dos estados + inset a escala para un caso de loop."""
    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" '
        f'height="{HEIGHT}" viewBox="0 0 {WIDTH} {HEIGHT}" '
        f'font-family="{FONT}" role="img" '
        f'aria-labelledby="loop-design-title loop-design-desc">',
        f'<title id="loop-design-title">{_esc(case.get("title"))}</title>',
        f'<desc id="loop-design-desc">{_esc(case.get("subtitle"))} '
        f'Esquema de puente proteico; no es loop extrusion, no es una '
        f'simulación 3D, no calcula bending.</desc>',
        f'<rect width="{WIDTH}" height="{HEIGHT}" fill="#ffffff"/>',
        f'<rect width="{WIDTH}" height="{HEIGHT}" fill="url(#laci-dots)" '
        f'opacity="0.55"/>',
        f'<circle cx="1080" cy="-20" r="430" fill="url(#laci-bg-wash-a)"/>',
        f'<circle cx="80" cy="1020" r="420" fill="url(#laci-bg-wash-b)"/>',
        _defs(),
        f'<text x="24" y="28" font-size="9.9" font-weight="700" '
        f'letter-spacing="1.7" fill="#0f766e">'
        f'{_esc(case.get("kicker", "REGULACIÓN POR LOOP DE ADN"))}</text>',
        f'<text x="24" y="61" font-size="26" font-weight="800" '
        f'fill="#0f172a">{_esc(case.get("title"))}</text>',
        f'<text x="24" y="82" font-size="11.4" fill="#64748b">'
        f'{_esc(case.get("subtitle"))}</text>',
        f'<text x="1176" y="28" font-size="9" font-weight="700" '
        f'letter-spacing="1.4" text-anchor="end" fill="#94a3b8">FIG. 1</text>',
        f'<text x="1176" y="46" font-size="9.6" text-anchor="end" '
        f'fill="#334155">{_esc(case.get("organism"))} · '
        f'{_esc(case.get("contig"))}</text>',
        f'<text x="1176" y="63" font-size="9.1" text-anchor="end" '
        f'fill="#94a3b8">panel esquemático · inset a escala</text>',
        '<line x1="24" y1="94" x2="1176" y2="94" stroke="#e2e8f0"/>',
        '<line x1="24" y1="94" x2="280" y2="94" stroke="#14b8a6" '
        'stroke-width="2.4" stroke-linecap="round"/>',
    ]
    for state, y in zip(case.get("states") or [],
                        (PANEL_A_Y, PANEL_B_Y)):
        out.append(f'<g transform="translate(24 {y})">')
        out += _state_panel(case, state)
        out.append('</g>')
    out.append(_scale_inset(case))
    raw_notes = case.get("notes") or []
    notes = (raw_notes if isinstance(raw_notes, str)
             else " ".join(str(note) for note in raw_notes))
    out.append(f'<text x="44" y="984" font-size="7.8" fill="#6b7280">'
               f'{_esc(notes)}</text>')
    out.append('</svg>')
    return "".join(out)


def render_generic_html(cases: list[dict[str, Any]], *,
                        title: str = "Motor genérico de loops de ADN") -> str:
    sections = []
    for case in cases:
        svg = render_generic_svg(case)
        sections.append(
            f'<section><h2>{_esc(case.get("title"))}</h2>'
            f'<p>{_esc(case.get("subtitle"))}</p>{svg}</section>')
    return (
        '<!DOCTYPE html><html lang="es"><head><meta charset="utf-8"/>'
        '<meta name="viewport" content="width=device-width, initial-scale=1"/>'
        f'<title>{_esc(title)}</title>'
        '<style>body{font-family:system-ui,sans-serif;margin:0;background:#f6f7f9;'
        'color:#1f2937}main{max-width:1240px;margin:0 auto;padding:24px}'
        'section{background:#fff;border:1px solid #e5e7eb;border-radius:10px;'
        'padding:16px;margin:18px 0}h1{font-size:22px;margin:0 0 6px}'
        'h2{font-size:17px;margin:0 0 4px}p{font-size:11px;color:#6b7280;'
        'margin:4px 0 10px}svg{max-width:100%;height:auto}'
        '</style></head><body><main>'
        f'<h1>{_esc(title)}</h1>'
        '<p>Motor declarativo: genes, promotor, operadores, represor, '
        'inductor, loop y estados. El panel principal es esquemático; el '
        'inset respeta distancia, giros y fase. No es una simulación 3D.</p>'
        + "".join(sections) +
        '<footer style="font-size:10px;color:#6b7280;margin:24px 0">'
        'Inspirado en el lenguaje visual de figuras de biología molecular; '
        'sin código ni assets de terceros.</footer></main></body></html>'
    )


def write_generic_example(outdir: Path) -> dict[str, Path]:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    synthetic = synthetic_case()
    laci = laci_generic_case()
    synthetic_svg = outdir / "loop_generic.svg"
    laci_svg = outdir / "loop_laci_generic.svg"
    html_path = outdir / "loop_generic.html"
    synthetic_svg.write_text(render_generic_svg(synthetic), encoding="utf-8")
    laci_svg.write_text(render_generic_svg(laci), encoding="utf-8")
    html_path.write_text(render_generic_html([synthetic, laci]),
                         encoding="utf-8")
    return {"synthetic": synthetic_svg, "laci": laci_svg, "html": html_path}


def load_case(path: Path) -> dict[str, Any]:
    """Carga un caso declarativo desde JSON.

    Esquema mínimo: ``genes``, ``elements``, ``loops`` y ``states``. No valida
    biología: solo estructura. Un caso sintético debe declararlo en ``notes``.
    """
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    missing = [key for key in ("genes", "elements", "loops", "states")
               if key not in data]
    if missing:
        raise ValueError(f"caso incompleto; faltan: {', '.join(missing)}")
    return data


def write_case_output(case: dict[str, Any], outdir: Path,
                      stem: str = "loop_case") -> dict[str, Path]:
    """Escribe SVG y HTML autocontenido para un caso JSON."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    svg_path = outdir / f"{stem}.svg"
    html_path = outdir / f"{stem}.html"
    svg_path.write_text(render_generic_svg(case), encoding="utf-8")
    html_path.write_text(render_generic_html([case]), encoding="utf-8")
    return {"svg": svg_path, "html": html_path}


def synthetic_case() -> dict[str, Any]:
    """Caso sintético para probar el motor; no es un operón real."""
    return {
        "case_id": "synthetic_loop",
        "kicker": "MOTOR GENÉRICO · CASO SINTÉTICO",
        "title": "Regulación por loop de ADN: caso sintético",
        "subtitle": "Genes, promotor, operadores, represor e inductor "
                    "inventados para probar el motor. No es biología real.",
        "organism": "organismo sintético",
        "system": "operón demo",
        "contig": "chr_demo",
        "genes": [
            {"name": "g1", "start": 0.02, "end": 0.20,
             "color": "url(#laci-gene-a)"},
            {"name": "g2", "start": 0.56, "end": 0.74,
             "color": "url(#laci-gene-z)"},
            {"name": "g3", "start": 0.80, "end": 0.96,
             "color": "url(#laci-gene-i)"},
        ],
        "elements": [
            {"name": "A", "kind": "operator", "pos": 0.34, "width": 0.024},
            {"name": "P_demo", "kind": "promoter", "pos": 0.44,
             "width": 0.06},
            {"name": "TSS", "kind": "tss", "pos": 0.47},
            {"name": "B", "kind": "operator", "pos": 0.54, "width": 0.024},
        ],
        "loops": [{
            "site_a": "A", "site_b": "B", "distance_bp": 150.0,
            "status": "candidate", "evidence_kind": "synthetic",
        }],
        "states": [
            {"key": "repressed", "badge": "A · REPRIMIDO",
             "subtitle": "sin transcripción", "active": False,
             "title": "Represor unido: loop A–B",
             "caption": "El represor puentea A y B; la RNAP queda "
                        "bloqueada."},
            {"key": "active", "badge": "B · ACTIVO",
             "subtitle": "transcripción", "active": True,
             "title": "Inductor: liberación",
             "caption": "El inductor libera al represor; la RNAP transcribe."},
        ],
        "notes": "Caso sintético: distancias, genes y elementos inventados "
                 "para probar el motor; no es un operón real. Esquema, no "
                 "simulación 3D. Inset a escala; panel principal esquemático.",
    }


def laci_generic_case() -> dict[str, Any]:
    """Caso LacI mapeado al motor genérico (posiciones esquemáticas)."""
    return {
        "case_id": "laci_generic",
        "kicker": "MOTOR GENÉRICO · CASO LACI",
        "title": "LacI: puente proteico O1–O3",
        "subtitle": "Caso documentado mapeado al motor genérico; O2/O3 y "
                    "promotor aproximados.",
        "organism": "E. coli K-12",
        "system": "lacZYA",
        "contig": "NC_000913.3",
        "genes": [
            {"name": "lacA", "start": 0.02, "end": 0.08,
             "color": "url(#laci-gene-a)"},
            {"name": "lacY", "start": 0.08, "end": 0.15,
             "color": "url(#laci-gene-y)"},
            {"name": "lacZ", "start": 0.15, "end": 0.62,
             "color": "url(#laci-gene-z)"},
            {"name": "lacI", "start": 0.84, "end": 0.98,
             "color": "url(#laci-gene-i)"},
        ],
        "elements": [
            {"name": "O2*", "kind": "operator", "pos": 0.50,
             "width": 0.024},
            {"name": "O1", "kind": "operator", "pos": 0.70,
             "width": 0.024},
            {"name": "P_lac", "kind": "promoter", "pos": 0.735,
             "width": 0.06},
            {"name": "TSS", "kind": "tss", "pos": 0.75},
            {"name": "O3*", "kind": "operator", "pos": 0.83,
             "width": 0.024},
        ],
        "loops": [{
            "site_a": "O1", "site_b": "O3*", "distance_bp": 92.0,
            "status": "no_evidence", "evidence_kind": "literature_documented",
        }],
        "states": [
            {"key": "repressed", "badge": "A · REPRIMIDO",
             "subtitle": "sin transcripción", "active": False,
             "title": "LacI une O1 y O3",
             "caption": "Puente proteico; el loop bloquea la RNAP."},
            {"key": "active", "badge": "B · ACTIVO",
             "subtitle": "transcripción", "active": True,
             "title": "Inductor: liberación",
             "caption": "El inductor libera a LacI; la RNAP transcribe."},
        ],
        "notes": "O1 verificado (366323–366343, PDB 1JWL); O2/O3 y promotor "
                 "aproximados. El loop es evidencia de literatura; la "
                 "geometría simple da no_evidence. Inset a escala; panel "
                 "principal esquemático. No es loop extrusion.",
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Genera figuras genéricas de regulación por loop de ADN.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--demo", type=Path,
                       help="directorio de salida para los ejemplos")
    group.add_argument("--case", type=Path,
                       help="JSON con un caso declarativo")
    parser.add_argument("--out", type=Path, default=None,
                        help="directorio de salida para --case")
    parser.add_argument("--stem", default="loop_case",
                        help="nombre base para --case")
    args = parser.parse_args(argv)
    if args.demo:
        paths = write_generic_example(args.demo)
        for name, path in paths.items():
            print(f"{name}: {path}")
        return 0
    case = load_case(args.case)
    paths = write_case_output(case, args.out or Path("out") / "dna_loop_view",
                              args.stem)
    for name, path in paths.items():
        print(f"{name}: {path}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
