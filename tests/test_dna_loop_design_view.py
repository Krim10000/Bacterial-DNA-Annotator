"""Pruebas del complemento de loop de ADN en la Infografía de control."""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

from webapp.loop_design_view import (
    build_svg_for_subject,
    case_key_for_subject,
)

ROOT = Path(__file__).resolve().parents[1]


def _subject(**kwargs):
    base = {"kind": "loop", "loop_id": "", "operon_label": ""}
    base.update(kwargs)
    return SimpleNamespace(**base)


def test_lac_loop_subject_maps_to_documented_case():
    subject = _subject(loop_id="lac", operon_label="lacZYA")
    assert case_key_for_subject(subject) == "lac"
    payload = build_svg_for_subject(subject)
    assert payload is not None
    svg, height, caption = payload
    assert svg.startswith("<svg")
    assert "LacI" in svg and "O1" in svg and "O3" in svg
    assert height >= 800
    assert ("no_evidence" in caption or "no un loop detectado" in caption)


def test_lac_case_is_not_shown_for_other_species():
    subject = _subject(loop_id="lac", operon_label="lacZYA",
                       genome="bacillus_subtilis")
    assert build_svg_for_subject(subject) is None


def test_non_lac_loop_has_no_complementary_figure():
    subject = _subject(loop_id="trp", operon_label="trpLEDCBA")
    assert case_key_for_subject(subject) is None
    assert build_svg_for_subject(subject) is None


def test_operon_and_regulon_are_not_loops():
    assert case_key_for_subject(_subject(kind="operon",
                                         operon_label="lacZYA")) is None
    assert case_key_for_subject(_subject(kind="regulon",
                                         loop_id="fur_regulon")) is None


def test_lac_label_is_a_fallback_not_free_text():
    assert case_key_for_subject(
        _subject(loop_id="desconocido", operon_label="lacZYA")) == "lac"
    assert case_key_for_subject(
        _subject(loop_id="desconocido", operon_label="mhpR-lacI")) is None


def test_control_view_has_no_separate_loop_tab():
    text = (ROOT / "webapp" / "control_view.py").read_text(encoding="utf-8")
    assert 'tr("Loop de ADN")' not in text
    assert "loop_design_view" not in text


def test_infographic_calls_complementary_only_for_subject():
    text = (ROOT / "webapp" / "control_infographic.py").read_text(
        encoding="utf-8")
    assert "render_complementary" in text
    assert "subject, data_root, selected_genome" in text
