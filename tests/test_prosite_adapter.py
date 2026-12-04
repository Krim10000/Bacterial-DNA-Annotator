"""Adaptador PROSITE local (opcional)."""
from __future__ import annotations

from webapp import prosite_adapter as P


def test_disponibilidad_y_escaneo_si_esta_instalado():
    ok, _why = P.available()
    if not ok:
        import pytest
        pytest.skip("PROSITE local no instalado")
    result = P.scan("MKKMQSIVLALSLVLVAPMAAQAAEITLVPSVKLQIGDRDNRGYYWDGGHWRDHGWW"
                    "KQHYEWRGNRWHLHGPPPPPRHHKKAPHDHHGGHGPGKHHR")
    assert result["ok"] is True
    assert isinstance(result["hits"], list)
    assert result["source"].startswith("PROSITE")


def test_falta_instalacion(monkeypatch):
    monkeypatch.setattr(P, "SCRIPT", P.HOME / "no-existe")
    result = P.scan("M" * 50)
    assert result["ok"] is False
    assert "install_prosite" in result["install"]
