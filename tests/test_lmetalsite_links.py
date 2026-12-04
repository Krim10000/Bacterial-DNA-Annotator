"""Enlaces de descarga del modelo LMetalSite (v2.2.0).

El modelo ProtT5-XL no se redistribuye: la app debe indicar dónde obtenerlo
(Hugging Face + repo oficial) y no descargarlo sola.
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

from webapp import credits, doctor, status_view

ROOT = Path(__file__).resolve().parents[1]


def _check(status: str = "optional"):
    return SimpleNamespace(
        id="model.lmetalsite", category="Modelos opcionales",
        label="LMetalSite + ProtT5-XL", status=status, required=False,
        detail="no instalado", fix="Descarga: https://huggingface.co/…")


def test_status_page_links_to_model_download():
    links = status_view.optional_model_links([_check()], doctor)
    labels = {link["label"] for link in links}
    urls = {link["url"] for link in links}
    assert any("ProtT5-XL" in label for label in labels)
    assert "https://huggingface.co/Rostlab/prot_t5_xl_uniref50" in urls
    assert "https://github.com/biomed-AI/LMetalSite" in urls
    assert any("LMETALSITE.md" in url for url in urls)


def test_no_links_when_model_present_or_absent_from_diagnosis():
    assert status_view.optional_model_links([_check("ok")], doctor) == []
    assert status_view.optional_model_links([], doctor) == []


def test_credits_entry_has_model_download_link():
    entry = next(item for item in credits.CREDITS
                 if item.get("name") == "LMetalSite")
    assert "huggingface.co/Rostlab/prot_t5_xl_uniref50" in entry["download"]
    assert "no se redistribuye" in entry["download"].lower()


def test_doctor_and_script_expose_download_instructions():
    assert doctor.LMETALSITE_MODEL_URL == (
        "https://huggingface.co/Rostlab/prot_t5_xl_uniref50")
    script = (ROOT / "scripts" / "structure" / "run_lmetalsite.sh").read_text(
        encoding="utf-8")
    assert "--download-model" in script
    assert "https://huggingface.co/Rostlab/prot_t5_xl_uniref50" in script
    assert "huggingface-cli" in script
    doc = (ROOT / "docs" / "LMETALSITE.md").read_text(encoding="utf-8")
    assert "huggingface.co/Rostlab/prot_t5_xl_uniref50" in doc
    assert "github.com/biomed-AI/LMetalSite" in doc


def test_credits_page_shows_model_download_link():
    import sys

    import pytest

    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    webapp = ROOT / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "credits"
    at.run()
    assert not list(at.exception)
    texts = [str(m.value) for m in at.markdown]
    assert any("huggingface.co/Rostlab/prot_t5_xl_uniref50" in text
               for text in texts)
    assert any("Descarga del modelo" in text for text in texts)


def test_model_download_button_command_points_to_script():
    command = status_view._model_download_command()
    assert command[0] == "bash"
    script = Path(command[1])
    assert script.is_file()
    assert script.name == "run_lmetalsite.sh"
    assert command[-1] == "--bootstrap"
    assert status_view.MODEL_DOWNLOAD_LABEL
    assert "11,3 GB" in status_view.CONFIRM_MODEL_DOWNLOAD_LABEL
