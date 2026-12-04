"""Pruebas de la figura de diseño LacI (``view2d_design``).

La figura es un esquema: valida que sea XML/SVG correcto, que contenga los
dos estados, los genes, los operadores, la leyenda y las notas científicas.
También comprueba que **no** aparezcan afirmaciones que el proyecto no
sostiene: loop demostrado por geometría, unión de NAPs, medición de bending
o loop extrusion como mecanismo.
"""
from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from pathlib import Path

from modules.dna_topology.view2d_design import (
    HEIGHT,
    WIDTH,
    render_design_html,
    render_laci_design_svg,
    write_design_example,
)

ROOT = Path(__file__).resolve().parents[1]
SVG_NS = "{http://www.w3.org/2000/svg}"


def test_design_svg_is_valid_xml_and_has_title_desc():
    svg = render_laci_design_svg()
    assert svg.startswith("<svg")
    root = ET.fromstring(svg)
    assert root.tag == f"{SVG_NS}svg"
    assert root.get("viewBox") == f"0 0 {WIDTH} {HEIGHT}"
    assert root.get("width") == str(WIDTH)
    assert root.get("height") == str(HEIGHT)
    assert root.get("role") == "img"
    assert root.get("aria-labelledby") == \
        "laci-design-title laci-design-desc"

    title = root.find(f"{SVG_NS}title")
    desc = root.find(f"{SVG_NS}desc")
    assert title is not None and title.text
    assert desc is not None and desc.text
    assert "LacI" in title.text
    assert "no es una simulación 3d" in desc.text.lower()
    assert "no es loop extrusion" in desc.text.lower()


def test_design_svg_has_two_states_genes_and_regulatory_elements():
    svg = render_laci_design_svg()
    # Los dos estados, con sus badges y textos.
    assert "A · REPRIMIDO" in svg
    assert "sin transcripción" in svg
    assert "B · ACTIVO" in svg
    assert "transcripción" in svg
    assert "RNAP bloqueada" in svg
    assert "RNAP" in svg and "activa" in svg
    assert "mRNA" in svg
    assert "LacI tetrámero" in svg
    assert "puente proteico" in svg.lower()

    # Genes y elementos reguladores.
    for label in ("lacZ", "lacY", "lacA", "lacI", "P_lac", "TSS",
                  "O1", "O2", "O3"):
        assert label in svg, label
    assert "O1 ✓" in svg
    assert "O2*" in svg and "O3*" in svg
    assert "P_lac (aprox.)" in svg

    # Leyenda de colores.
    assert "LEYENDA" in svg
    for item in ("ADN bicatenario", "Operador", "Promotor", "TSS",
                 "LacI tetrámero", "RNAP", "mRNA", "Inductor"):
        assert item in svg, item


def test_design_svg_reports_documented_data_and_limits():
    svg = render_laci_design_svg()
    # O1 verificado y procedencia.
    assert "O1 verificado" in svg
    assert "366323" in svg and "366343" in svg
    assert "PDB 1JWL" in svg
    # O2/O3/promotor aproximados y marcados.
    assert "O2/O3/promotor aproximados" in svg
    assert "derivados" in svg.lower()
    assert "no verificados base a base" in svg
    assert "O1 +11" in svg
    assert "366344" in svg
    # Geometría vs. literatura.
    assert "no_evidence" in svg
    assert "literatura" in svg.lower()
    assert "Oehler et al. 1990" in svg
    assert "Schleif 1992" in svg
    # Datos de distancia, giros y fase, con el límite explícito.
    assert "401 pb" in svg and "92 pb" in svg
    assert "38.19" in svg and "8.76" in svg
    assert "68.6°" in svg and "274.3°" in svg
    assert "10.5 pb" in svg
    assert "no bending" in svg
    assert "no es una simulación 3D" in svg


def test_design_svg_does_not_overclaim():
    svg = render_laci_design_svg()
    lowered = svg.lower()
    # No se afirma que la geometría demuestre el loop.
    assert "loop demostrado" not in lowered
    # No se afirma unión de NAPs.
    assert "unión de naps" not in lowered
    assert "naps" not in lowered
    # No se afirma medición/ángulos de bending.
    assert "bending calculado" not in lowered
    assert "medición de bending" not in lowered
    assert "medicion de bending" not in lowered
    # No se introducen mecanismos de loop extrusion.
    assert "cohesina" not in lowered
    assert "ctcf" not in lowered
    assert re.search(r"\bTAD\b", svg, re.IGNORECASE) is None
    # Los usos de "loop extrusion" son negaciones explícitas.
    assert lowered.count("loop extrusion") >= 1
    assert "no es loop extrusion" in lowered
    # Sin imágenes ni referencias externas.
    assert "<image" not in svg
    assert "xlink:href" not in svg
    assert 'href="http' not in svg
    assert "url(http" not in svg


def test_design_html_is_self_contained_and_links_only_new_files():
    svg = render_laci_design_svg()
    document = render_design_html(svg)
    assert document.startswith("<!DOCTYPE html>")
    assert svg in document
    assert "laci_design.svg" in document
    assert "../../DNA_VISUALIZATION_DESIGN.md" in document
    assert "no es loop extrusion" in document
    assert "no_evidence" in document
    # Autocontenido: sin scripts, hojas externas ni imágenes.
    assert "<script" not in document
    assert "<link" not in document
    assert "<img" not in document


def test_write_design_example_creates_svg_and_html(tmp_path: Path):
    paths = write_design_example(tmp_path)
    assert paths["svg"].exists()
    assert paths["html"].exists()
    svg = paths["svg"].read_text(encoding="utf-8")
    document = paths["html"].read_text(encoding="utf-8")
    assert svg.startswith("<svg")
    ET.fromstring(svg)
    assert document.startswith("<!DOCTYPE html>")
    assert "<svg" in document
    assert "laci_design.svg" in document


def test_checked_in_example_files_exist():
    svg_path = ROOT / "docs" / "examples" / "dna_topology_view" / \
        "laci_design.svg"
    html_path = ROOT / "docs" / "examples" / "dna_topology_view" / \
        "laci_design.html"
    assert svg_path.exists(), svg_path
    assert html_path.exists(), html_path
    svg = svg_path.read_text(encoding="utf-8")
    assert svg.startswith("<svg")
    ET.fromstring(svg)
    document = html_path.read_text(encoding="utf-8")
    assert "laci_design.svg" in document
    assert (html_path.parent / "laci_design.svg").exists()
    assert (html_path.parent / "../../DNA_VISUALIZATION_DESIGN.md").resolve() == \
        (ROOT / "docs" / "DNA_VISUALIZATION_DESIGN.md").resolve()
