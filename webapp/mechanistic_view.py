"""Vista GUI del modelo mecánico de reguladores.

Muestra el documento y la tabla de TFs con estado activo/inactivo y efector
(RegulonDB K-12). No calcula energías ni estados: solo expone el marco y los
datos curados disponibles.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pandas as pd
import streamlit as st

DOC = Path(__file__).resolve().parents[1] / "docs" / "MECHANISTIC_REGULATOR_MODEL.md"
TF_COLS = ("name", "role", "active", "inactive", "effector", "pmid")


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _role(name: str, active: str) -> str:
    text = f"{name} {active}".lower()
    has_rep = "repressor" in text
    has_act = "activator" in text
    if has_rep and has_act:
        return "dual"
    if has_rep:
        return "represor"
    if has_act:
        return "activador"
    return "sin_rol"


def load_states(data_root: Path | str) -> pd.DataFrame:
    """TFs de RegulonDB con ambos estados y efector."""
    rows = _read_tsv(Path(data_root) / "regulondb" / "TFSet.tsv")
    out = []
    for r in rows:
        active = r.get("6)tfActiveConformations", "")
        inactive = r.get("7)tfInactiveConformations", "")
        ae = r.get("10)tfActiveConformationsEffector", "")
        ie = r.get("11)tfInactiveConformationsEffector", "")
        if not active.strip() or not inactive.strip():
            continue
        out.append({
            "name": r.get("2)name", ""),
            "role": _role(r.get("2)name", ""), active),
            "active": active,
            "inactive": inactive,
            "effector": ae or ie or "not_available",
            "pmid": r.get("18)tfConformationPMID", ""),
        })
    return pd.DataFrame(out, columns=TF_COLS)


def resumen(df: pd.DataFrame) -> dict[str, int]:
    return {
        "n": int(len(df)),
        "represor": int((df["role"] == "represor").sum()) if len(df) else 0,
        "activador": int((df["role"] == "activador").sum()) if len(df) else 0,
        "dual": int((df["role"] == "dual").sum()) if len(df) else 0,
        "sin_rol": int((df["role"] == "sin_rol").sum()) if len(df) else 0,
    }


def render(data_root: Path | str) -> None:
    st.markdown("### ⚙️ Modelo mecánico del regulador")
    st.caption(
        "Estados conformacionales, efector, ocupación del ADN y transiciones. "
        "No es una predicción: es el marco para generarlas y falsarlas."
    )
    df = load_states(data_root)
    st.markdown(
        "**Regla:** `c` = conformación, `e` = efector, `b` = unido al ADN. "
        "`activo/inactivo` de RegulonDB es competencia funcional, no una foto 3D."
    )
    if df.empty:
        st.warning("No se encontró `data/regulondb/TFSet.tsv`.")
    else:
        s = resumen(df)
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("TFs con 2 estados", s["n"])
        c2.metric("Represores", s["represor"])
        c3.metric("Activadores", s["activador"])
        c4.metric("Dual/sin rol", s["dual"])

        query = st.text_input(
            "Buscar TF, efector o estado", key="mech_query")
        roles = sorted(df["role"].unique())
        selected = st.multiselect(
            "Rol", roles, default=roles, key="mech_roles")
        view = df[df["role"].isin(selected)]
        if query:
            mask = view.apply(
                lambda c: c.astype(str).str.contains(query, case=False, na=False)
            ).any(axis=1)
            view = view[mask]
        st.dataframe(view, width="stretch", hide_index=True)
        st.caption(
            "Estos 51 TFs son el subconjunto de 243 con estado activo e inactivo "
            "y efector anotado. Los 401 genomas no tienen este catálogo."
        )
        st.download_button(
            "⬇️ Descargar TSV",
            view.to_csv(sep="\t", index=False).encode("utf-8"),
            file_name="regulator_states_gui.tsv",
            mime="text/tab-separated-values",
            key="mech_download",
        )

    with st.expander("📖 Documento completo: modelo mecánico", expanded=False):
        if DOC.exists():
            st.markdown(DOC.read_text(encoding="utf-8"))
        else:
            st.info("Documento no disponible.")
