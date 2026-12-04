"""Accesibilidad estática de la GUI (Fase 4)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TOOL = ROOT / "tools" / "gui" / "a11y_audit.py"


def _tool():
    spec = importlib.util.spec_from_file_location("a11y_audit", TOOL)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_webapp_has_no_accessibility_violations():
    report = _tool().audit(ROOT / "webapp")
    assert report["violations"] == [], "\n".join(report["violations"][:10])
    assert report["files"] >= 100
    assert report["counts"]["tables"] > 0


def _audit_source(audit_file, tmp_path: Path, source: str) -> list[str]:
    path = tmp_path / "page.py"
    path.write_text(source, encoding="utf-8")
    return audit_file(path)["violations"]


def test_audit_detects_image_without_alt(tmp_path):
    audit_file = _tool().audit_file
    problems = _audit_source(audit_file, tmp_path,
                             'import streamlit as st\nst.image("x.png")\n')
    assert any("st.image sin caption/alt" in item for item in problems)


def test_audit_detects_svg_without_role(tmp_path):
    audit_file = _tool().audit_file
    problems = _audit_source(
        audit_file, tmp_path,
        'SVG = \'<svg xmlns="http://www.w3.org/2000/svg"></svg>\'\n')
    assert any("<svg> sin role" in item for item in problems)


def test_audit_detects_emoji_only_button(tmp_path):
    audit_file = _tool().audit_file
    problems = _audit_source(
        audit_file, tmp_path,
        'import streamlit as st\nst.button("⬇️")\n')
    assert any("etiqueta sin texto" in item for item in problems)


def test_audit_accepts_compliant_svg(tmp_path):
    audit_file = _tool().audit_file
    source = (
        'SVG = (\'<svg xmlns="http://www.w3.org/2000/svg" role="img" '
        'aria-label="Figura de prueba"><title>Figura de prueba</title>'
        '</svg>\')\n')
    assert _audit_source(audit_file, tmp_path, source) == []


def test_accessibility_doc_exists_and_covers_limits():
    text = (ROOT / "docs" / "ACCESSIBILITY.md").read_text(encoding="utf-8")
    assert "WCAG" in text and "a11y_audit.py" in text
    assert "Limitaciones conocidas" in text
    assert len(text.splitlines()) >= 30
