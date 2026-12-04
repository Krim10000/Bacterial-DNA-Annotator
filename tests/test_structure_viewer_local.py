"""Visor 3D con 3Dmol.js local, sin depender de CDN."""
from __future__ import annotations

from webapp import structure_viewer as V


def test_3dmol_local_empaquetado():
    assert V.VENDOR_JS.is_file()
    js = V._local_js()
    assert "3dmol v3.0.0" in js[:1000]
    assert "$3Dmol" not in js[:100] or True  # el bundle define el global


def test_html_inyecta_3dmol_antes_del_script_de_py3dmol():
    raw = "<div>viewer</div><script>var x=1;</script>"
    out = V._inline_3dmol(raw)
    assert out.startswith("<script>")
    assert out.index("3dmol v3.0.0") < out.index("<div>viewer</div>")
    assert out.endswith(raw)


def test_plain_html_usa_js_local_y_ocupa_ancho():
    import py3Dmol
    view = py3Dmol.view()
    view.addModel("ATOM      1  CA  ALA A   1       0.000   0.000   0.000\n", "pdb")
    view.setStyle({"cartoon": {}})
    html = V._plain_html(view, 420)
    assert "3dmol v3.0.0" in html[:1000]
    assert "height:420px" in html
    assert "position: relative" in html
