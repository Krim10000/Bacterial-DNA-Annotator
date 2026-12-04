"""Visor 3D del modelo mecánico: estructura, DBD y estados disponibles.

No genera conformaciones nuevas: muestra las estructuras locales y, cuando
existe, el modelo holo candidato con su ligando. El objetivo es inspeccionar
la geometría, no afirmar que un estado fue validado.
"""
from __future__ import annotations

import json
from pathlib import Path

import streamlit as st

from mechanistic_view import load_states

HOLO = {
    "LacI": {
        "receptor": "data/allostery/pilot/LacI_IPTG/receptor_preparado.pdb",
        "ligand": "data/allostery/pilot/LacI_IPTG/ligand_hetatm.pdb",
        "label": "LacI + IPTG/alolactosa (modelo de docking)",
    },
    "PurR": {
        "receptor": "data/allostery/pilot/PurR_hipoxantina/receptor_preparado.pdb",
        "ligand": "data/allostery/pilot/PurR_hipoxantina/ligand_hetatm.pdb",
        "label": "PurR + hipoxantina (modelo de docking)",
    },
}



STATE_NOTES = {
    "AF apo": (
        "**AF apo** = modelo de AlphaFold/ESMFold de la proteína **sin ligando**. "
        "Es una sola conformación predicha, no una estructura experimental. "
        "`apo` significa “sin ligando/cofactor”; no garantiza que sea el estado "
        "fisiológico ni que el bolsillo esté abierto."
    ),
    "Holo candidato": (
        "**Holo candidato** = proteína con un ligando colocado por docking. "
        "`holo` significa “con ligando”, pero acá el ligando es una **pose "
        "candidata**, no una estructura experimental. Puede estar mal orientado, "
        "en el bolsillo equivocado o ser un falso positivo."
    ),
}

def _read_json(path: Path, default):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return default


def load_models(data_root: Path | str) -> list[dict]:
    root = Path(data_root)
    af_dir = root / "allostery" / "work" / "af"
    anm = {r.get("tf"): r for r in _read_json(
        root / "allostery" / "anm_results.json", []) if isinstance(r, dict)}
    states = {r["name"]: r for r in load_states(root).to_dict("records")}
    out = []
    for pdb in sorted(af_dir.glob("*.pdb")):
        name = pdb.stem
        meta = anm.get(name, {})
        state = states.get(name, {})
        out.append({
            "name": name,
            "pdb": str(pdb),
            "holo": HOLO.get(name),
            "dbd_from": meta.get("dbd_from"),
            "dbd_to": meta.get("dbd_to"),
            "role": state.get("role", "sin_rol"),
            "active": state.get("active", "not_available"),
            "inactive": state.get("inactive", "not_available"),
            "effector": state.get("effector", "not_available"),
        })
    return out


def _viewer(pdb_text: str, dbd: tuple[int, int] | None,
            ligand_text: str = "", highlight_ligand: bool = False):
    try:
        import py3Dmol
        from stmol import showmol
    except Exception as exc:  # noqa: BLE001 - falta ipywidgets/ipython_genutils
        st.warning(
            "No se pudo cargar el visor 3D: falta una dependencia de "
            f"stmol/ipywidgets ({type(exc).__name__}: {exc})."
        )
        st.code(".venv/bin/python -m pip install stmol ipywidgets "
                "ipython-genutils", language="bash")
        st.caption("También puedes repararlo desde **Sistema → Estado**, en "
                   "la fila de `ipython_genutils`/`stmol`.")
        return
    view = py3Dmol.view(width=760, height=520)
    view.addModel(pdb_text, "pdb")
    if highlight_ligand:
        view.setStyle({"cartoon": {"color": "spectrum", "opacity": 0.22}})
    else:
        view.setStyle({"cartoon": {"color": "spectrum", "opacity": 0.9}})
    if dbd and dbd[0] and dbd[1]:
        lo, hi = int(dbd[0]), int(dbd[1])
        view.addStyle({"resi": list(range(lo, hi + 1))},
                      {"cartoon": {"color": "orange"},
                       "stick": {"radius": 0.12, "colorscheme": "orangeCarbon"}})
    if ligand_text:
        view.addModel(ligand_text, "pdb")
        if highlight_ligand:
            view.setStyle({"hetflag": True},
                          {"sphere": {"radius": 0.5, "color": "magenta"},
                           "stick": {"radius": 0.28, "color": "magenta"}})
            view.zoomTo({"hetflag": True})
        else:
            view.setStyle({"hetflag": True},
                          {"stick": {"radius": 0.3, "colorscheme": "greenCarbon"}})
            view.zoomTo()
    else:
        view.zoomTo()
    showmol(view, height=520, width=760)


def render(data_root: Path | str) -> None:
    st.markdown("### 🧬 Modelo mecánico en 3D")
    st.caption(
        "Una conformación estática no es un estado validado. El naranja es el "
        "DBD; el ligando verde solo aparece en los casos holo disponibles."
    )
    models = load_models(data_root)
    if not models:
        st.warning("No hay estructuras en `data/allostery/work/af/`.")
        return
    with st.expander("📚 Qué significan AF apo y Holo candidato", expanded=True):
        st.markdown(STATE_NOTES["AF apo"])
        st.markdown(STATE_NOTES["Holo candidato"])

    names = [m["name"] for m in models]
    default = names.index("LacI") if "LacI" in names else 0
    name = st.selectbox("Regulador", names, index=default, key="mech3d_tf")
    m = next(x for x in models if x["name"] == name)
    has_holo = bool(m.get("holo"))

    mode = st.radio(
        "Modelo",
        ["AF apo", "Holo candidato"] if has_holo else ["AF apo"],
        horizontal=True, key="mech3d_mode",
        help="AF apo: AlphaFold sin ligando. Holo candidato: docking con ligando.")
    st.info(STATE_NOTES[mode])
    pdb_text = Path(m["pdb"]).read_text(encoding="utf-8", errors="replace")
    ligand_text = ""
    if mode == "Holo candidato":
        h = m["holo"]
        pdb_text = Path(h["receptor"]).read_text(
            encoding="utf-8", errors="replace")
        ligand_text = Path(h["ligand"]).read_text(
            encoding="utf-8", errors="replace")
        st.caption(h["label"])

    c1, c2, c3 = st.columns(3)
    c1.metric("Rol", m["role"])
    c2.metric("Activo", "sí" if m["active"] != "not_available" else "no")
    c3.metric("Efector", m["effector"][:28])
    dbd = (m.get("dbd_from"), m.get("dbd_to"))
    if dbd[0]:
        st.caption(f"DBD resaltado: residuos {dbd[0]}–{dbd[1]}")
    else:
        st.caption("DBD no anotado en `anm_results.json`; solo cartoon.")
    if not ligand_text:
        st.caption(
            "No hay modelo holo local para este TF. La estructura es una sola "
            "conformación; no representa el par apo/holo."
        )
    highlight = bool(st.session_state.get("mech3d_highlight_ligand", False))
    if ligand_text:
        label = ("🔘 Quitar resaltado del ligando" if highlight
                 else "🎯 Resaltar ligando")
        if st.button(label, key="mech3d_highlight_btn"):
            highlight = not highlight
            st.session_state["mech3d_highlight_ligand"] = highlight
        if highlight:
            st.caption(
                "Ligando en **magenta**: esferas + stick, zoom al ligando y "
                "proteína semitransparente."
            )
    _viewer(pdb_text, dbd if dbd[0] else None, ligand_text, highlight)
    with st.expander("Qué NO prueba este visor"):
        st.markdown(
            "- No prueba que el ligando una el bolsillo.\n"
            "- No prueba que el estado sea activo o inactivo.\n"
            "- No es una trayectoria ni un ensemble.\n"
            "- El modelo holo es un docking, no una estructura experimental.\n"
            "- El DBD es una anotación de rango, no una validación de interfaz."
        )
