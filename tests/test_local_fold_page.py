"""Página Avanzado → Plegado local (ESMFold1 CPU)."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest


def test_pagina_plegado_local_aparece_y_renderiza():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "plegado_local"
    at.run()
    assert not list(at.exception)
    text = " ".join(str(m.value) for m in at.markdown).lower()
    assert "plegado local" in text or "esmfold" in text
    keys = {getattr(b, "key", "") for b in at.button}
    assert any(key.startswith("fe_") for key in keys)


def test_pagina_registrada_en_navegacion():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "webapp"))
    import pages

    page, subview = pages.canonical_page("plegado_local")
    assert page is not None and page.key == "plegado_local" and subview == ""
    assert pages.mode_from_query("plegado-local") == "plegado_local"
    assert pages.mode_from_query("esmfold_cpu") == "plegado_local"
    assert pages.requirement_for("plegado_local") == "none"
    assert pages.page("plegado_local") is not None


def test_pagina_muestra_no_encontrado_y_analisis_bajo_demanda():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "plegado_local"
    at.session_state["fe_sequence_text"] = "A" * 60
    at.run()
    assert not list(at.exception)
    texts = " ".join(str(w.value) for w in at.warning)
    assert "No se encontró" in texts
    keys = {getattr(button, "key", "") for button in at.button}
    assert {"fe_homolog", "fe_function", "fe_structure"} <= keys


def test_pagina_reutiliza_catalogo_si_hay_estructura():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    import function_catalog as FC

    rows = FC.load_structures(root / "data")
    if not rows:
        pytest.skip("catálogo de estructuras no disponible")
    seq = FC._pdb_sequence(next(iter(rows.values()))["abs_path"])
    if not seq:
        pytest.skip("PDB sin secuencia")
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "plegado_local"
    at.session_state["fe_sequence_text"] = seq
    at.run()
    assert not list(at.exception)
    texts = " ".join(str(s.value) for s in at.success)
    assert "Encontrado en el catálogo" in texts


def test_consola_de_job_se_renderiza(tmp_path):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    log = tmp_path / "fold.log"
    log.write_text("cola: 2 proteínas\n[1/2] A (98 aa)…\n", encoding="utf-8")
    job = {"id": "test", "pid": 999999, "log": str(log),
           "out_root": str(tmp_path / "results"),
           "job_json": str(tmp_path / "job.json"), "n": 2}
    (tmp_path / "results").mkdir()
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=120)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "plegado_local"
    at.session_state["local_fold_fold_job"] = job
    at.run()
    assert not list(at.exception)
    assert any("Consola de plegado" in str(m.value) for m in at.markdown)
    assert at.code


def test_boton_rango_recomendado_no_rompe_session_state():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "plegado_local"
    at.session_state["fe_min_len"] = 100
    at.session_state["fe_max_len"] = 300
    at.run()
    button = next(b for b in at.button if getattr(b, "key", "") == "fe_recommended")
    button.click()
    at.run()
    assert not list(at.exception)
    values = {w.key: w.value for w in at.number_input}
    assert values.get("fe_min_len") == 50
    assert values.get("fe_max_len") == 200


def test_tabla_especie_muestra_ultimo_analisis_y_forzar():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "plegado_local"
    at.run()
    assert not list(at.exception)
    frames = at.dataframe
    assert frames
    columns = set(getattr(frames[0].value, "columns", []))
    assert any(str(column).lower().startswith("último análisis")
               for column in columns)
    assert "fe_batch_force" in {getattr(c, "key", "") for c in at.checkbox}


def test_panel_post_plegado_muestra_botones_de_analisis(tmp_path):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    pdb = tmp_path / "x.pdb"
    pdb.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000\n",
                   encoding="utf-8")
    result = {"ok": True, "length": 80, "plddt": 72.0, "ptm": 0.5,
              "seconds": 100, "pdb": str(pdb), "sequence": "M" * 80,
              "per_residue": [], "name": "manual"}
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=120)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "plegado_local"
    at.session_state["local_fold_result"] = result
    at.session_state["fe_sequence_text"] = "M" * 80
    at.run()
    assert not list(at.exception)
    keys = {getattr(b, "key", "") for b in at.button}
    assert "manual_post_start" in keys
    multiselects = {getattr(w, "key", "") for w in at.multiselect}
    assert "manual_post_tools" in multiselects
    assert "manual_pockets" not in keys
    assert any("¿Qué analizar ahora?" in str(m.value) for m in at.markdown)


def test_controles_de_herramientas_y_workers():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "plegado_local"
    at.run()
    assert not list(at.exception)
    multiselect_keys = {getattr(w, "key", "") for w in at.multiselect}
    assert any(key.endswith("_tools") for key in multiselect_keys)
    number_keys = {getattr(w, "key", "") for w in at.number_input}
    assert any(key.endswith("_workers") for key in number_keys)
    assert "fe_species_analyze" in {getattr(b, "key", "") for b in at.button}
