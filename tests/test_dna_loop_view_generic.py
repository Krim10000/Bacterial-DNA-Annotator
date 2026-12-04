"""Pruebas del motor genérico de figuras de loops de ADN."""
from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path

from modules.dna_topology.view2d_loop_generic import (
    load_case,
    laci_generic_case,
    render_generic_html,
    render_generic_svg,
    synthetic_case,
    write_case_output,
    write_generic_example,
)

ROOT = Path(__file__).resolve().parents[1]


def test_synthetic_generic_svg_is_valid_and_generic():
    svg = render_generic_svg(synthetic_case())
    assert svg.startswith("<svg")
    ET.fromstring(svg)
    for token in ("MOTOR GENÉRICO", "g1", "g2", "g3", "P_demo",
                  "A", "B", "Represor", "Inductor", "LOOP",
                  "Inset a escala", "no es una simulación 3D"):
        assert token in svg, token
    assert "loop demostrado" not in svg.lower()
    assert "cohesina" not in svg.lower()
    assert "ctcf" not in svg.lower()


def test_laci_generic_svg_reports_verified_and_derived_data():
    svg = render_generic_svg(laci_generic_case())
    ET.fromstring(svg)
    for token in ("LacI", "O1", "O2*", "O3*", "P_lac", "92 pb",
                  "8.76", "274.3", "O1 verificado", "no_evidence",
                  "no es loop extrusion"):
        assert token in svg, token
    assert "401 pb" not in svg  # el motor dibuja O1–O3; O1–O2 queda como dato


def test_generic_html_includes_both_cases():
    html = render_generic_html([synthetic_case(), laci_generic_case()])
    assert "Regulación por loop de ADN: caso sintético" in html
    assert "LacI: puente proteico O1–O3" in html
    assert html.count("<svg") == 2


def test_write_generic_example(tmp_path: Path):
    paths = write_generic_example(tmp_path)
    for key in ("synthetic", "laci", "html"):
        assert paths[key].exists(), key
    assert "<svg" in paths["synthetic"].read_text(encoding="utf-8")
    assert "LacI" in paths["laci"].read_text(encoding="utf-8")
    assert "<!DOCTYPE html>" in paths["html"].read_text(encoding="utf-8")


def test_json_template_loads_and_renders(tmp_path: Path):
    template = (ROOT / "docs" / "examples" / "dna_topology_view"
                / "loop_case_template.json")
    case = load_case(template)
    svg = render_generic_svg(case)
    ET.fromstring(svg)
    assert "nuevo caso" in svg
    assert "not_checked" in case["loops"][0]["status"]
    assert "loop no verificado" in svg
    assert "puente no verificado" in svg
    paths = write_case_output(case, tmp_path, stem="template")
    assert paths["svg"].exists() and paths["html"].exists()


def test_generated_example_files_exist():
    base = ROOT / "docs" / "examples" / "dna_topology_view"
    for name in ("loop_generic.svg", "loop_laci_generic.svg",
                 "loop_generic.html"):
        assert (base / name).exists(), name
