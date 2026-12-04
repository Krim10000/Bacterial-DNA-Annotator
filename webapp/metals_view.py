#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Vista GUI de la matriz de decisión de candidatos metálicos (138).

No decide por el usuario: muestra todos los candidatos P1–P4 con evidencia
metálica, coordinación, contexto, ecología, cultivo y riesgo. El usuario filtra
y descarga. Nunca se ofrece un protocolo de cultivo para BSL≥2.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

from status_i18n import status_label, translate_status_columns

BASE = Path("sigma") / "structures"
FILE = "candidate_decision_matrix.tsv"
DISPLAY = [
    ("accession", "Accesión"),
    ("pocket_rank", "Pocket"),
    ("organism", "Organismo"),
    ("candidate_priority", "Prioridad"),
    ("functional_class", "Función"),
    ("context_class", "Contexto"),
    ("coordination_priority", "Coordinación"),
    ("conservation_mean", "Conservación"),
    ("culture_status", "Cultivo"),
    ("risk_flag", "Riesgo"),
    ("bsl", "BSL"),
    ("decision_bucket", "Bucket"),
    ("hypothesis", "Hipótesis"),
]
BUCKET_ORDER = ("ready", "heterologous", "review_risk", "exclude_risk",
                "exploratory")
RISK_ORDER = ("low", "review", "bsl_ge_2")


def matrix_path(data_root: Path | str) -> Path:
    return Path(data_root) / BASE / FILE


def load_matrix(data_root: Path | str) -> pd.DataFrame:
    path = matrix_path(data_root)
    if not path.is_file():
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except Exception:  # noqa: BLE001 - la UI no debe romperse
        return pd.DataFrame()


def filter_matrix(df: pd.DataFrame | None, *, genome: str | None = None,
                  buckets=None, priorities=None, risks=None,
                  cultures=None, query: str = "") -> pd.DataFrame:
    if df is None or not isinstance(df, pd.DataFrame) or df.empty:
        return pd.DataFrame()
    out = df.copy()
    if genome and "genome" in out.columns:
        out = out[out["genome"].astype(str) == str(genome)]
    for column, values in (("decision_bucket", buckets),
                           ("candidate_priority", priorities),
                           ("risk_flag", risks),
                           ("culture_status", cultures)):
        wanted = [str(x).strip().lower() for x in (values or []) if str(x).strip()]
        if wanted and column in out.columns:
            out = out[out[column].astype(str).str.lower().isin(wanted)]
    text = str(query or "").strip()
    if text and not out.empty:
        cols = [c for c in ("accession", "organism", "functional_class",
                            "context_class", "hypothesis", "gene_name")
                if c in out.columns]
        mask = pd.Series(False, index=out.index)
        for column in cols:
            mask |= out[column].astype(str).str.contains(
                text, case=False, na=False, regex=False)
        out = out[mask]
    return out.reset_index(drop=True)


def _table(df: pd.DataFrame) -> pd.DataFrame:
    view = pd.DataFrame(index=df.index)
    for source, label in DISPLAY:
        view[label] = df[source] if source in df.columns else ""
    # Solo la copia visible: la matriz TSV descargada no cambia.
    return translate_status_columns(
        view.reset_index(drop=True),
        ["Cultivo", "Riesgo", "Bucket", "Prioridad"])


def render(data_root: Path | str, genome: str | None = None) -> None:
    st.subheader("🧲 Metales y candidatos")
    st.caption(
        "Matriz de decisión: evidencia metálica, coordinación, conservación, "
        "contexto genómico, ecología y bioseguridad. **No** es una confirmación "
        "de unión de metal. `risk_flag != low` no autoriza cultivo."
    )
    df = load_matrix(data_root)
    if df.empty:
        st.warning("No existe `candidate_decision_matrix.tsv`. Ejecuta "
                   "`python scripts/sigma/138_decision_matrix.py`.")
        return

    if genome:
        df = df[df["genome"].astype(str) == str(genome)]
        st.caption(f"Filtrado al genoma activo `{genome}`: {len(df)} candidatos.")
    if df.empty:
        st.info("Este genoma no tiene candidatos P1–P4.")
        return

    c1, c2, c3, c4, c5 = st.columns([1.4, 1.4, 1.4, 1.4, 2.0])
    buckets = sorted(df["decision_bucket"].dropna().unique())
    priorities = sorted(df["candidate_priority"].dropna().unique())
    risks = sorted(df["risk_flag"].dropna().unique())
    cultures = sorted(df["culture_status"].dropna().unique())
    bucket_sel = c1.multiselect("Bucket", buckets, default=buckets,
                                format_func=status_label,
                                key="metals_bucket")
    priority_sel = c2.multiselect("Prioridad", priorities,
                                  default=priorities, key="metals_priority")
    risk_sel = c3.multiselect("Riesgo", risks, default=risks,
                              format_func=status_label,
                              key="metals_risk")
    culture_sel = c4.multiselect("Cultivo", cultures, default=cultures,
                                 format_func=status_label,
                                 key="metals_culture")
    query = c5.text_input("Buscar", key="metals_query",
                          placeholder="accesión, organismo, función…")

    filtered = filter_matrix(df, buckets=bucket_sel, priorities=priority_sel,
                             risks=risk_sel, cultures=culture_sel, query=query)
    if filtered.empty:
        st.info("Ningún candidato coincide con los filtros.")
        return

    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Candidatos", len(filtered))
    m2.metric("Ready", int((filtered["decision_bucket"] == "ready").sum()))
    m3.metric("Revisión de riesgo",
              int((filtered["risk_flag"] == "review").sum()))
    m4.metric("BSL≥2",
              int((filtered["risk_flag"] == "bsl_ge_2").sum()))
    if (filtered["risk_flag"] != "low").any():
        st.warning(
            "Hay filas con riesgo desconocido o BSL≥2. No se debe cultivar sin "
            "evaluación de bioseguridad local. La matriz no contiene protocolos."
        )
    st.dataframe(_table(filtered), width="stretch", hide_index=True)
    st.caption(
        "`ready` = riesgo bajo + cultivable + P2/P3 + coordinación/contexto. "
        "`review_risk` = BSL desconocido o discrepante. `exclude_risk` = BSL≥2. "
        "La columna `decision` del TSV está vacía para que decidas tú."
    )
    st.download_button(
        "⬇️ Descargar matriz filtrada",
        data=filtered.to_csv(sep="\t", index=False).encode("utf-8"),
        file_name="candidate_decision_matrix_filtered.tsv",
        mime="text/tab-separated-values",
        key="metals_download",
    )
