"""Página Avanzado → Plegado local (ESMFold1 CPU) + análisis de aminoácidos."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

try:
    from .i18n import tr
    from . import folding_everywhere as FE
    from . import function_catalog as FC
    from . import catalog as catalog_mod
    from . import context as app_context
    from . import fold_jobs
    from . import fold_benchmarks as FB
    from . import analysis_jobs as AJ
    from . import convergence as CV
    from . import mcsa_mechanism as MC
except ImportError:  # app.py con webapp/ en sys.path
    from i18n import tr  # type: ignore
    import folding_everywhere as FE  # type: ignore
    import function_catalog as FC  # type: ignore
    import catalog as catalog_mod  # type: ignore
    import context as app_context  # type: ignore
    import fold_jobs  # type: ignore
    import fold_benchmarks as FB  # type: ignore
    import analysis_jobs as AJ  # type: ignore
    import convergence as CV  # type: ignore
    import mcsa_mechanism as MC  # type: ignore


TITLE = "🧬 Plegado local (ESMFold1 CPU)"
SETUP_KEY = "folding_everywhere_setup"
SEQ_KEY = "local_fold_sequence"
ANALYSIS_KEY = "local_fold_analysis"
RESULT_KEY = "local_fold_result"
CATALOG_KEY = "local_fold_catalog"
CATALOG_HASH = "local_fold_catalog_hash"
FUNCTION_KEY = "local_fold_function"
NEW_ANALYSIS_KEY = "local_fold_new_analysis"
JOB_KEY = "local_fold_fold_job"
ANALYSIS_JOB_KEY = "local_fold_analysis_job"
CONVERGENCE_JOB_KEY = "local_fold_convergence_job"
TOOL_LABELS = {
    "pockets": "🧩 Bolsillos (P2Rank)",
    "fpocket": "🕳 Bolsillos (fpocket)",
    "enzymm": "⚗️ Sitios activos (EnzyMM/M-CSA)",
    "metals": "🪙 Iones metálicos (LMetalSite)",
    "function": "🧬 Función (Swiss-Prot + Pfam)",
    "prosite": "🔤 PROSITE (motivos/sitios)",
    "alphafill": "🧪 AlphaFill (solo accesión/AFDB)",
}
TOOL_HELP = {
    "pockets": "P2Rank: cavidades geométricas; no asigna función.",
    "fpocket": "fpocket: cavidades, volumen y druggability; no función.",
    "enzymm": "EnzyMM/M-CSA: coincidencia de plantilla catalítica; hipótesis.",
    "metals": "LMetalSite: predicción de unión; lento y no curado.",
    "function": "DIAMOND Swiss-Prot + Pfam: homología/dominio.",
    "prosite": "PROSITE local: patrones/motivos; no confirma función.",
    "alphafill": "AlphaFill reutiliza ligandos precalculados de AFDB; "
                 "requiere accesión y NO analiza un PDB nuevo.",
}


def _value() -> str:
    import streamlit as st

    return str(st.session_state.get(SEQ_KEY) or "")


def _view_pdb(pdb_text: str) -> None:
    import streamlit as st

    try:
        import py3Dmol
        from stmol import showmol
    except Exception as exc:  # noqa: BLE001 - falta ipywidgets/ipython_genutils
        st.warning(tr("No se pudo cargar el visor 3D: {err}").format(
            err=f"{type(exc).__name__}: {exc}"))
        st.code(".venv/bin/python -m pip install stmol ipywidgets "
                "ipython-genutils", language="bash")
        return
    view = py3Dmol.view(width=760, height=500)
    view.addModel(pdb_text, "pdb")
    view.setStyle({"cartoon": {"color": "spectrum", "opacity": 0.9}})
    view.addStyle({"atom": {"b": {">": 70}}},
                  {"cartoon": {"color": "#1b9e77"}})
    view.addStyle({"atom": {"b": {"<": 50}}},
                  {"cartoon": {"color": "#d95f02"}})
    view.setBackgroundColor("white")
    view.zoomTo()
    showmol(view, height=500, width=760)
    st.caption(tr("Verde: pLDDT > 70 · naranja: pLDDT < 50. "
                  "El color base es espectro por residuo."))


def _render_install(out_root: Path) -> Any:
    import streamlit as st

    state = FE.install_state()
    st.markdown("### " + tr("Estado del backend local"))
    if state.available:
        st.success(tr("ESMFold1 CPU instalado y listo."))
        st.caption(tr("Binario: {bin} · Pesos: {w}").format(
            bin=state.binary, w=state.weights))
    else:
        st.warning(tr("ESMFold1 CPU no está instalado todavía."))
        st.markdown(tr(
            "Instala el binario **Folding Everywhere** (MIT, ~1 MB) y los pesos "
            "**ESMFold1** de Meta (~8,4 GB). El plegado corre en CPU, sin GPU ni "
            "PyTorch; RAM ~8 GB. Los pesos no se redistribuyen."))
        st.link_button("📜 " + tr("Términos y pesos ESMFold1"), FE.WEIGHTS_URL,
                       width="stretch")
        st.link_button("🌐 " + tr("Repositorio Folding Everywhere"), FE.REPO_URL,
                       width="stretch")
    if not FE.terms_accepted(out_root):
        confirmed = st.checkbox(tr(
            "He leído el aviso: los pesos ESMFold1 tienen condiciones de uso "
            "propias (incluido uso no comercial), no se redistribuyen y las "
            "predicciones no son estructuras experimentales."),
            key="fe_terms_install")
        if st.button(tr("Acepto los términos"), key="fe_accept_install",
                     disabled=not confirmed):
            FE.record_terms(out_root)
            st.rerun()
    else:
        st.caption("✅ " + tr("Términos aceptados en este equipo."))
    command = " ".join(FE.installer_command())
    if not state.available:
        if st.button("⬇️ " + tr("Abrir instalación en terminal (~8,4 GB)"),
                     key="fe_install", type="primary", width="stretch",
                     disabled=not FE.terms_accepted(out_root)):
            try:
                from repair import open_in_terminal  # type: ignore
                from repair import RepairAction  # type: ignore
            except ImportError:  # pragma: no cover
                try:
                    from .repair import open_in_terminal, RepairAction
                except ImportError:
                    open_in_terminal = None  # type: ignore
            if open_in_terminal is None:
                st.error(tr("El instalador no está disponible; ejecuta: {cmd}").format(
                    cmd=command))
            else:
                action = RepairAction(
                    id="folding_everywhere", kind="terminal",
                    label="Instalar ESMFold1 CPU", command=tuple(
                        FE.installer_command()))
                outcome = open_in_terminal(action)
                st.session_state[SETUP_KEY] = outcome
                st.rerun()
        st.caption(tr("También por CLI: {cmd}").format(cmd=command))
    outcome = st.session_state.get(SETUP_KEY)
    if isinstance(outcome, dict) and outcome:
        if outcome.get("launched"):
            st.info(tr("Terminal abierta. Sigue el progreso allí; al terminar, "
                       "vuelve a comprobar el estado."))
        elif outcome.get("output"):
            st.code(str(outcome["output"])[-2000:], language="bash")
    return state

def _catalog_lookup(sequence: str, data_root: Path, out_root: Path,
                    *, allow_homolog: bool = False) -> dict[str, Any]:
    """Lookup del catálogo cacheado por hash de secuencia."""
    import streamlit as st

    digest = hashlib.sha256(sequence.encode()).hexdigest()
    cached_hash = st.session_state.get(CATALOG_HASH)
    cached = st.session_state.get(CATALOG_KEY)
    if cached_hash == digest and isinstance(cached, dict) and not allow_homolog:
        return cached
    result = FC.lookup_sequence(sequence, data_root, out_root,
                                allow_homolog=allow_homolog)
    st.session_state[CATALOG_KEY] = result
    st.session_state[CATALOG_HASH] = digest
    return result


def _render_catalog_result(result: dict[str, Any]) -> None:
    import pandas as pd
    import streamlit as st

    if not isinstance(result, dict) or not result:
        return
    match = result.get("match", "none")
    found = bool(result.get("found"))
    if found:
        acc = result.get("accession") or result.get("catalog", {}).get(
            "accession", "")
        st.success(tr("✅ Encontrado en el catálogo: {acc}. No hace falta "
                      "repetir el análisis; se reutiliza la evidencia ya "
                      "calculada.").format(acc=acc or tr("sin accesión")))
        st.caption(tr(
            "Tipo de coincidencia: **{match}** · Secuencia/catálogo: "
            "genoma {genome} · proteína {prot}").format(
                match=match, genome=result.get("genome") or "—",
                prot=result.get("protein_id") or "—"))
        catalog = result.get("catalog") or {}
        structure = catalog.get("structure") or {}
        if structure:
            cols = st.columns(3)
            cols[0].metric(tr("Estructura"), structure.get("source", "—"))
            cols[1].metric("pLDDT", structure.get("plddt", "—"))
            cols[2].metric("pTM", structure.get("ptm", "—") or "—")
            st.caption(tr("Origen: {src} · No se ha vuelto a plegar.").format(
                src=structure.get("source", "catálogo")))
        function = catalog.get("function") or {}
        if function:
            st.markdown("#### " + tr("Función precalculada"))
            desc = function.get("description", "")
            if desc:
                st.write(desc)
            filt = {key: function.get(key, "")
                    for key in ("f1_foldseek", "f2_enzymm", "f3_pocket",
                                "f4_alphafill", "f5_active_site")
                    if function.get(key, "")}
            if filt:
                st.caption("Filtros: " + " · ".join(
                    f"{key}={value}" for key, value in filt.items()))
            st.caption(tr("Descripción/hipótesis del catálogo; no es una "
                          "validación experimental."))
        pockets = catalog.get("pockets") or []
        if pockets:
            st.markdown("#### " + tr("Bolsillos reutilizados"))
            frame = pd.DataFrame(pockets)
            st.dataframe(frame, hide_index=True, width="stretch")
        metals = catalog.get("metals") or {}
        curated = metals.get("curated") or []
        predicted = metals.get("predicted") or []
        if curated or predicted:
            st.markdown("#### " + tr("Metales reutilizados"))
            if curated:
                st.dataframe(pd.DataFrame(curated), hide_index=True,
                             width="stretch")
                st.caption(tr("Metal curado: MetalPDB/BioLiP/UniProt. "
                              "Confianza según la tabla de origen."))
            if predicted:
                st.dataframe(pd.DataFrame(predicted), hide_index=True,
                             width="stretch")
                st.caption(tr("Metal predicho por LMetalSite (no curado)."))
            st.info(tr("Nivel de evidencia de metales: {level}").format(
                level=metals.get("evidence_level", "no_data")))
        if result.get("note"):
            st.caption(result["note"])
        return
    st.warning(tr("❌ No se encontró evidencia en el catálogo para esta "
                  "secuencia."))
    st.caption(tr(
        "Puedes (a) buscar un homólogo en Swiss-Prot, (b) analizar función "
        "por secuencia, o (c) analizar la estructura nueva (P2Rank + metales) "
        "si ya la has plegado. Nada se ejecuta automáticamente además del "
        "lookup."))


def _render_function_result(result: dict[str, Any]) -> None:
    import streamlit as st

    if not isinstance(result, dict) or not result:
        return
    if not result.get("ok"):
        st.error(tr("No se pudo anotar la función: {err}").format(
            err=result.get("error", "error")))
        return
    row = result.get("row") or {}
    cols = st.columns(3)
    cols[0].metric(tr("Ruta"), row.get("path", "—"))
    cols[1].metric(tr("Identidad"), f"{row.get('pident', '—')} %")
    cols[2].metric("e-value", row.get("evalue", "—"))
    if row.get("product"):
        st.markdown(f"**{tr('Producto')}:** {row.get('product')}")
    st.write(row.get("interpretation", ""))
    details = st.dataframe({
        "campo": ["uniprot", "gen", "organismo", "EC", "cobertura"],
        "valor": [row.get(k, "") for k in
                  ("uniprot", "gene", "organism", "ec", "coverage")],
    }, hide_index=True, width="stretch")
    del details
    domain = result.get("domain") or {}
    if domain and not domain.get("error"):
        st.markdown("#### " + tr("Dominio Pfam (panel curado)"))
        st.write({key: domain.get(key) for key in
                  ("domain", "accession", "evalue", "score")
                  if domain.get(key) not in (None, "")})
        st.caption(tr("Dominio/familia; no confirma función ni mecanismo."))
    elif domain.get("error"):
        st.caption(tr("Dominio no disponible: {err}").format(
            err=domain["error"]))
    st.caption(tr("Homología Swiss-Prot + panel Pfam; evidencia computacional, "
                  "no experimental."))


def _render_new_analysis(result: dict[str, Any]) -> None:
    import pandas as pd
    import streamlit as st

    if not isinstance(result, dict) or not result:
        return
    st.markdown("### " + tr("Análisis bajo demanda de la estructura nueva"))
    pockets = result.get("pockets") or []
    if pockets:
        st.markdown("#### " + tr("Bolsillos P2Rank (nuevos)"))
        st.dataframe(pd.DataFrame(pockets), hide_index=True, width="stretch")
        st.caption(tr("Bolsillos geométricos: no asignan función ni ligando."))
    predicted = (result.get("metals") or {}).get("predicted") or []
    if predicted:
        st.markdown("#### " + tr("Metales predichos (LMetalSite)"))
        st.dataframe(pd.DataFrame(predicted), hide_index=True,
                     width="stretch")
        st.caption(tr("Predicción de unión a iones; no es metal curado. "
                      "Puede haber falsos positivos."))
    for warning in result.get("warnings") or []:
        st.warning(warning)
    st.caption(tr("Análisis nuevo: solo se ejecuta cuando lo pides tú."))


def _render_analysis(data: dict[str, Any]) -> None:
    import pandas as pd
    import streamlit as st

    cols = st.columns(5)
    cols[0].metric(tr("Longitud"), f"{data['length']} aa")
    cols[1].metric(tr("Masa"), f"{data['mw_kda']:.2f} kDa")
    cols[2].metric(tr("pI"), f"{data['pI']:.2f}")
    cols[3].metric(tr("GRAVY"), f"{data['gravy']:.3f}")
    cols[4].metric(tr("Carga a pH 7"), f"{data['charge_ph7']:+.2f}")
    cols = st.columns(4)
    cols[0].metric(tr("Aromaticidad"), f"{data['aromaticity']:.3f}")
    cols[1].metric(tr("Índice de inestabilidad"),
                   f"{data['instability']:.2f}")
    cols[2].metric(tr("Residuos +"), data["positive"])
    cols[3].metric(tr("Residuos −"), data["negative"])
    comp = pd.DataFrame(
        {"aminoácido": list(data["composition"]),
         "n": list(data["composition"].values())}).set_index("aminoácido")
    left, right = st.columns(2)
    with left:
        st.markdown("#### " + tr("Composición de aminoácidos"))
        st.bar_chart(comp, height=280)
    with right:
        st.markdown("#### " + tr("Hidrofobicidad Kyte-Doolittle"))
        hydro = pd.DataFrame({"posición": range(1, len(data["hydrophobicity"]) + 1),
                              "hidrofobicidad": data["hydrophobicity"]})
        st.line_chart(hydro.set_index("posición"), height=280)
    st.caption(tr(
        "Análisis local de la secuencia: no usa red, ni estructura, ni "
        "servicios externos. pI/GRAVY/aromaticidad con Biopython ProtParam."))


def _render_post_fold_actions(sequence: str, pdb_path: str | Path,
                             data_root: Path, out: Path,
                             key_prefix: str) -> None:
    """Un solo botón con herramientas seleccionables para la proteína plegada."""
    import streamlit as st

    pdb = Path(str(pdb_path or ""))
    if not pdb.is_file() or not sequence:
        return
    st.markdown("### " + tr("¿Qué analizar ahora?"))
    st.caption(tr(
        "Marca una o varias herramientas y pulsa una sola vez. Se ejecuta la "
        "matriz herramientas × proteína en una cola; nada confirma función "
        "experimental."))
    tools, workers, _auto_fold, force = _analysis_controls(
        st, f"{key_prefix}_post", default_tools=("function",))
    if st.button("▶️ " + tr("Iniciar análisis de esta proteína"),
                 key=f"{key_prefix}_post_start", type="primary",
                 disabled=not tools, width="stretch"):
        row = {"protein_id": Path(pdb).stem, "sequence": sequence,
               "genome": "", "length": len(sequence), "folded": True,
               "pdb": str(pdb)}
        try:
            try:
                job = AJ.start_analysis(
                    [row], tools, workers=workers, auto_fold=False,
                    force=force, data_root=data_root, out_root=out)
            except RuntimeError as exc:
                st.error(str(exc))
                return
            st.session_state[ANALYSIS_JOB_KEY] = job
            st.rerun()
        except (ValueError, RuntimeError) as exc:
            st.error(str(exc))


def _render_benchmarks(out: Path) -> None:
    import pandas as pd
    import streamlit as st

    rows = FB.load(out, limit=30)
    if not rows:
        return
    data = FB.stats(rows)
    with st.expander("📈 " + tr("Rendimiento medido del equipo"), expanded=False):
        cols = st.columns(3)
        cols[0].metric(tr("Plegados medidos"), data["n"])
        ratio = data.get("median_seconds_per_aa")
        cols[1].metric(tr("Mediana s/aa"), f"{ratio}" if ratio else "—")
        cols[2].metric(tr("Estimación 100 aa"),
                       f"{round((ratio or 0) * 100 / 60, 1)} min"
                       if ratio else "—")
        frame = pd.DataFrame(rows)[["created_at", "protein_id", "length",
                                    "seconds", "minutes", "plddt",
                                    "source"]]
        st.dataframe(frame, hide_index=True, width="stretch")
        st.caption(tr("Datos locales de esta máquina; se usan para estimar "
                      "tiempos, no para comparar modelos."))


def _render_result(result: dict[str, Any], data_root: Path | None = None,
                   out: Path | None = None) -> None:
    import pandas as pd
    import streamlit as st

    st.markdown("### " + tr("Resultado del plegado local"))
    if not result.get("ok"):
        st.error(tr("No se pudo plegar: {err}").format(
            err=result.get("error", tr("error desconocido"))))
        if result.get("output"):
            st.code(str(result["output"])[-3000:], language="bash")
        return
    if result.get("cached"):
        st.caption("💾 " + tr("Resultado recuperado de la caché local."))
    cols = st.columns(4)
    cols[0].metric("pLDDT", result.get("plddt") if result.get("plddt") is not None else "—")
    cols[1].metric("pTM", result.get("ptm") if result.get("ptm") is not None else "—")
    secs = result.get("seconds")
    cols[2].metric(tr("Tiempo"), f"{float(secs):.0f} s" if secs else "—")
    cols[3].metric(tr("Residuos"), result.get("length", "—"))
    plddt = result.get("plddt")
    if isinstance(plddt, (int, float)):
        if plddt >= 70:
            st.success(tr("pLDDT medio {v}: confianza alta en el modelo global. "
                          "No es evidencia experimental.").format(v=plddt))
        elif plddt >= 50:
            st.warning(tr("pLDDT medio {v}: confianza baja/media; interpreta "
                          "la estructura con cautela.").format(v=plddt))
        else:
            st.error(tr("pLDDT medio {v}: confianza muy baja; no uses el "
                        "modelo para afirmar función o interfaz.").format(v=plddt))
    per = result.get("per_residue") or []
    if per:
        frame = pd.DataFrame(per)
        st.markdown("#### " + tr("pLDDT por residuo"))
        st.line_chart(frame.set_index("resnum")["plddt"], height=240)
    pdb_path = Path(str(result.get("pdb") or ""))
    if pdb_path.is_file():
        pdb_text = pdb_path.read_text(encoding="utf-8", errors="replace")
        st.download_button("⬇️ " + tr("Descargar PDB"), data=pdb_text,
                           file_name=pdb_path.name, mime="chemical/x-pdb",
                           key="fe_download_pdb")
        with st.expander("🧬 " + tr("Ver estructura 3D"), expanded=False):
            _view_pdb(pdb_text)
    st.caption(tr(
        "ESMFold1 (Meta) ejecutado localmente con Folding Everywhere, CPU. "
        "Predicción computacional: no demuestra función, unión ni mecanismo."))
    if data_root is not None and out is not None and result.get("ok"):
        _render_post_fold_actions(str(result.get("sequence") or ""),
                                  str(result.get("pdb") or ""), data_root, out,
                                  "manual")


def _species_options(data_root: Path) -> list[tuple[str, str]]:
    """Especies con proteínas anotadas, con etiqueta organismo."""
    try:
        meta = catalog_mod.genome_metadata(data_root)
    except Exception:  # noqa: BLE001
        meta = {}
    current = ""
    try:
        current = app_context.get_context().genome or ""
    except Exception:  # noqa: BLE001
        current = ""
    ids = {genome for genome in meta if FC.protein_fasta(data_root, genome)}
    for base in (data_root / "annotations_ab_initio",
                 data_root / "regulation"):
        if base.is_dir():
            ids.update(path.name for path in base.iterdir()
                       if path.is_dir() and FC.protein_fasta(data_root, path.name))
    if current and FC.protein_fasta(data_root, current):
        ids.add(current)
    if not ids:
        return []
    rows = []
    for genome in sorted(ids):
        organism = str((meta.get(genome) or {}).get("organism") or "")
        rows.append((genome, f"{genome} · {organism}" if organism else genome))
    return rows


def _filtered_proteins(rows: list[dict[str, Any]], state: str,
                       min_len: int, max_len: int) -> list[dict[str, Any]]:
    out = [row for row in rows if min_len <= int(row["length"]) <= max_len]
    if state == "no_folded":
        out = [row for row in out if not row["folded"]]
    elif state == "unidentified":
        out = [row for row in out if not row["identified"]]
    elif state == "both":
        out = [row for row in out if not row["folded"] and not row["identified"]]
    return out


def _short_analysis_date(record: Any) -> str:
    if not isinstance(record, dict):
        return "—"
    value = str(record.get("analyzed_at") or "")
    return value[:16].replace("T", " ") + " UTC" if value else "—"


def _selected_table(st: Any, frame: Any, key: str) -> list[str]:
    event = st.dataframe(
        frame, hide_index=True, width="stretch", height=360,
        on_select="rerun", selection_mode="multi-row", key=key)
    rows: list[int] = []
    try:
        rows = list(event.selection.rows)
    except Exception:  # noqa: BLE001 - versión antigua de Streamlit
        rows = []
    ids = [str(frame.iloc[index]["proteína"]) for index in rows
           if 0 <= index < len(frame)]
    return ids


def _analysis_controls(st: Any, key: str,
                       default_tools: tuple[str, ...] = ("function",)) -> tuple[list[str], int, bool, bool]:
    """Selección de herramientas + workers + opciones para una cola."""
    tools = st.multiselect(
        tr("Herramientas a ejecutar"), list(TOOL_LABELS),
        default=[tool for tool in default_tools if tool in TOOL_LABELS],
        format_func=lambda tool: TOOL_LABELS[tool],
        key=f"{key}_tools")
    workers = st.number_input(
        tr("Workers (paralelismo cuando sea posible)"), min_value=1,
        max_value=8, value=1, step=1, key=f"{key}_workers",
        help=tr("1 = serie (recomendado). Más workers paralelizan "
                "P2Rank/EnzyMM/función y pueden saturar CPU/RAM; LMetalSite y "
                "el plegado ya son seriales."))
    structural = any(tool in ("pockets", "fpocket", "enzymm", "metals")
                     for tool in tools)
    auto_fold = st.checkbox(
        tr("Plegar las que no tengan estructura catalogada"), value=False,
        key=f"{key}_auto_fold", disabled=not structural,
        help=tr("Catálogo primero: si AFDB/ESMFold-Kaggle ya tiene la "
                "estructura, se reutiliza y no se pliega. Solo se pliega lo "
                "que falta; el plegado es serial por RAM."))
    force = st.checkbox(
        tr("Forzar análisis aunque ya esté registrado"),
        key=f"{key}_force")
    for tool in tools:
        st.caption(f"{TOOL_LABELS[tool]}: {tr(TOOL_HELP[tool])}")
    return tools, int(workers), bool(auto_fold), bool(force)


def _render_mcsa_mechanism(template_ids, key_prefix: str) -> None:
    """Consulta bajo demanda el mecanismo curado M-CSA de una plantilla."""
    import streamlit as st

    ids = sorted({str(i) for i in template_ids if str(i).strip()})
    if not ids:
        return
    st.markdown("#### " + tr("Mecanismo M-CSA (bajo demanda)"))
    chosen = st.selectbox(tr("Plantilla M-CSA"), ids,
                          key=f"{key_prefix}_mcsa_select")
    state_key = f"{key_prefix}_mcsa_{chosen}"
    if st.button("📖 " + tr("Cargar mecanismo M-CSA"),
                 key=f"{key_prefix}_mcsa_load"):
        with st.spinner(tr("Consultando M-CSA…")):
            st.session_state[state_key] = MC.lookup(chosen)
    result = st.session_state.get(state_key)
    if not result:
        st.caption(tr("Se consulta solo al pulsar; se guarda en caché local."))
        return
    if not result.get("ok"):
        st.warning(tr("No se pudo cargar el mecanismo: {error}").format(
            error=result.get("error", "")))
        return
    summary = result.get("summary") or {}
    st.markdown(f"**{summary.get('enzyme_name') or 'M-CSA'}** · "
                f"EC `{summary.get('ec') or '—'}`")
    if summary.get("n_detailed", 0) == 0:
        st.warning(tr("Esta entrada M-CSA no tiene mecanismo detallado."))
    for mech in summary.get("mechanisms") or []:
        title = tr("Mecanismo {id} · rating {rating} · {n} pasos").format(
            id=mech.get("mechanism_id", ""), rating=mech.get("rating", ""),
            n=mech.get("n_steps", 0))
        with st.expander(title):
            if mech.get("text"):
                st.markdown(mech["text"])
            for step in summary.get("steps") or []:
                if str(step.get("mechanism_id")) == str(
                        mech.get("mechanism_id")):
                    st.markdown(f"**{step.get('step_id')}.** "
                                f"{step.get('description')}")
    if summary.get("compounds"):
        st.caption(tr("Compuestos: {names}").format(names=", ".join(
            c.get("name", "") for c in summary["compounds"][:8])))
    st.caption(summary.get("caveat", ""))
    if result.get("cached"):
        st.caption(tr("Resultado desde caché local."))


def _render_convergence(out: Path) -> None:
    """Escanear convergencia catalítica global, con consola en la GUI."""
    import time
    import pandas as pd
    import streamlit as st

    st.markdown("### " + tr("Convergencia catalítica del catálogo"))
    st.caption(tr(
        "Agrupa los hits de EnzyMM por plantilla M-CSA/EC, compara identidad "
        "de secuencia y busca posibles convergencias. Usa los hits ya "
        "calculados; no vuelve a correr EnzyMM."))
    job = st.session_state.get(CONVERGENCE_JOB_KEY)
    if not isinstance(job, dict) or not job:
        latest = CV.latest(out)
        if latest and CV.progress(latest)["status"] == "running":
            job = latest
            st.session_state[CONVERGENCE_JOB_KEY] = latest
    if not isinstance(job, dict) or not job:
        if st.button("🔎 " + tr("Escanear convergencia del catálogo"),
                     key="fe_convergence_start", width="stretch"):
            st.session_state[CONVERGENCE_JOB_KEY] = CV.start_scan(out)
            st.rerun()
        return
    status = CV.progress(job)
    if status["status"] == "running":
        st.info(tr("Escaneando convergencia… la consola se actualiza sola."))
    elif status["status"] == "done":
        st.success(tr("Escaneo de convergencia terminado."))
    else:
        st.warning(tr("El escaneo no está en ejecución."))
    st.code("\n".join(status.get("log") or [])
            or tr("(sin salida todavía)"), language="text", height=180)
    cols = st.columns([1, 1, 3])
    if status["status"] == "running" and cols[0].button(
            "⏹ " + tr("Detener escaneo"), key="fe_conv_stop"):
        fold_jobs.cancel(job)
        st.session_state.pop(CONVERGENCE_JOB_KEY, None)
        st.rerun()
    if cols[1].button("🔄 " + tr("Actualizar consola"), key="fe_conv_refresh"):
        st.rerun()
    cols[2].caption(tr("Salida: {path}").format(
        path=Path(out) / "convergence"))
    if status["status"] == "running":
        time.sleep(2)
        st.rerun()
        return
    data = CV.load_results(out)
    if data.get("rows"):
        st.markdown("#### " + tr("Candidatos de convergencia"))
        st.dataframe(pd.DataFrame(data["rows"]), hide_index=True,
                     width="stretch")
        st.caption(tr("Misma plantilla/EC con identidad baja: hipótesis de "
                      "convergencia catalítica, no función confirmada."))
        _render_mcsa_mechanism(
            [row.get("template_mcsa_id") for row in data["rows"]],
            key_prefix="fe_conv")
    summary = data.get("summary") or {}
    if summary:
        st.caption(tr("Resumen: {summary}").format(summary=summary))


def _render_species_flow(data_root: Path, out: Path, state: Any) -> None:
    import pandas as pd
    import streamlit as st

    st.markdown("### " + tr("Especie activa"))
    options = _species_options(data_root)
    if not options:
        st.info(tr("No hay proteínas anotadas en esta copia. Abre un genoma "
                   "en Mi genoma o usa el FASTA de entrada de abajo."))
        return
    labels = {key: label for key, label in options}
    keys = [key for key, _ in options]
    current = ""
    try:
        current = app_context.get_context().genome or ""
    except Exception:  # noqa: BLE001
        current = ""
    default = keys.index(current) if current in keys else 0
    species = st.selectbox(
        tr("Selecciona la especie"), keys, index=default,
        format_func=lambda key: labels.get(key, key), key="fe_species")
    rows = FC.species_proteins(data_root, species, out)
    if not rows:
        st.warning(tr("No se encontraron proteínas para {g}.").format(g=species))
        return
    folded = sum(1 for row in rows if row["folded"])
    identified = sum(1 for row in rows if row["identified"])
    metrics = st.columns(3)
    metrics[0].metric(tr("Proteínas"), len(rows))
    metrics[1].metric(tr("Plegadas en catálogo"), folded)
    metrics[2].metric(tr("Identificadas"), identified)
    st.caption(tr("Estado leído de proteínas anotadas y del catálogo de "
                  "estructuras AFDB/ESMFold-Kaggle; «plegada» no significa "
                  "función resuelta."))

    filter_cols = st.columns([1, 1, 1, 1])
    state_label = filter_cols[0].selectbox(
        tr("Estado"), ["No plegadas ni identificadas", "No plegadas",
                       "No identificadas", "Todas"],
        key="fe_protein_state")
    state_key = {"No plegadas ni identificadas": "both",
                 "No plegadas": "no_folded",
                 "No identificadas": "unidentified",
                 "Todas": "all"}[state_label]
    min_len = filter_cols[1].number_input(
        tr("Longitud mínima"), min_value=1, max_value=5000, value=50,
        step=10, key="fe_min_len")
    max_len = filter_cols[2].number_input(
        tr("Longitud máxima"), min_value=1, max_value=5000, value=200,
        step=10, key="fe_max_len")
    if min_len > max_len:
        st.error(tr("La longitud mínima no puede ser mayor que la máxima."))
        return
    filter_cols[3].caption(tr("Recomendado: 50–200 aa para CPU interactiva; "
                              "máximo del plegador: {max} aa.").format(
        max=FE.MAX_LEN))
    def _reset_recommended_range() -> None:
        st.session_state["fe_min_len"] = 50
        st.session_state["fe_max_len"] = 200

    st.button(tr("Usar rango recomendado 50–200"), key="fe_recommended",
              on_click=_reset_recommended_range)
    filtered = _filtered_proteins(rows, state_key, int(min_len), int(max_len))
    if not filtered:
        st.info(tr("No hay proteínas que cumplan los filtros."))
        return
    limit = 1200
    visible = filtered[:limit]
    registry = FC.load_analysis_registry(out)
    frame = pd.DataFrame([{
        "proteína": row["protein_id"],
        "longitud": row["length"],
        "producto": row["product"] or "—",
        "función": "anotada" if row["identified"] else "sin anotar",
        "estructura": "catálogo" if row["folded"] else "sin estructura",
        "accesión": row["accession"] or "—",
        tr("Último análisis"): _short_analysis_date(
            registry.get(FC.sequence_hash(row["sequence"]))),
    } for row in visible])
    st.caption(tr("«catálogo» = estructura reutilizable ya disponible; "
                  "«sin estructura» = habrá que plegarla. La tabla no es un "
                  "progreso en vivo: la cola y su consola están más abajo."))
    st.caption(tr("{n} proteínas tras filtros; se muestran {v} para "
                  "seleccionar.").format(n=len(filtered), v=len(visible)))
    all_filtered = st.checkbox(
        tr("Usar todas las filtradas ({n})").format(n=len(filtered)),
        key="fe_use_all")
    manual = _selected_table(st, frame, f"fe_protein_table_{species}")
    selected = [row["protein_id"] for row in filtered] if all_filtered else manual
    selected_rows = [row for row in filtered if row["protein_id"] in set(selected)]
    st.caption(tr("{n} seleccionadas · {minutes} min estimados de plegado si "
                  "hay que plegarlas todas.").format(
        n=len(selected_rows),
        minutes=round(sum(FE.estimate_minutes(row["length"])
                          for row in selected_rows
                          if not row["folded"]), 1)))
    analyzed = [row for row in selected_rows
                if FC.last_analysis(out, row["sequence"])]
    if analyzed:
        st.info(tr("{n} de las seleccionadas ya tienen un análisis registrado; "
                   "se omitirán salvo que marques «Forzar análisis».").format(
            n=len(analyzed)))
    tools, workers, auto_fold, force_analysis = _analysis_controls(
        st, "fe_batch")
    unfolded = [row for row in selected_rows if not row["folded"]]
    if workers > 1:
        st.warning(tr("Workers={n}: se procesarán varias proteínas a la vez. "
                      "Si el equipo se congela, usa 1 (serie).").format(
            n=workers))
    current = fold_jobs.active_job()
    if current:
        st.info(tr("Hay un trabajo pesado en ejecución ({label}, PID {pid}). "
                   "No se puede lanzar otro hasta que termine o lo detengas.").format(
            label=current.get("label", "job"), pid=current.get("pid", "")))
    if tools and any(tool in ("pockets", "fpocket", "enzymm", "metals")
                     for tool in tools) and unfolded and not auto_fold:
        st.warning(tr("{n} seleccionadas no tienen PDB; activa «Plegar las que "
                      "no tengan estructura catalogada» o sus herramientas "
                      "estructurales se omitirán.").format(n=len(unfolded)))
    actions = st.columns([1, 1, 2])
    if actions[0].button("▶️ " + tr("Iniciar análisis seleccionado"),
                         key="fe_species_analyze", type="primary",
                         disabled=not selected_rows or not tools,
                         width="stretch",
                         help=tr("Ejecuta las herramientas marcadas sobre "
                                 "todas las proteínas seleccionadas, en una "
                                 "sola cola.")):
        try:
            job = AJ.start_analysis(
                selected_rows, tools, workers=workers, auto_fold=auto_fold,
                force=force_analysis, data_root=data_root, out_root=out)
            st.session_state[ANALYSIS_JOB_KEY] = job
            st.rerun()
        except (ValueError, RuntimeError) as exc:
            st.error(str(exc))
    if actions[1].button("🧬 " + tr("Plegar seleccionadas en cola"),
                         key="fe_species_fold",
                         disabled=not selected_rows or not state.available
                         or not FE.terms_accepted(out), width="stretch",
                         help=tr("Genera un FASTA y ejecuta la cola en segundo "
                                 "plano con una consola en esta página.")):
        _queue_fold(selected_rows, data_root, out, state)
    actions[2].caption(tr(
        "Un solo botón ejecuta la matriz herramientas × proteínas. El "
        "plegado es serial; P2Rank/EnzyMM/función usan los workers."))
    results = st.session_state.get("fe_species_results")
    if isinstance(results, list) and results:
        st.markdown("#### " + tr("Resultado del análisis seleccionado"))
        st.dataframe(pd.DataFrame(results), hide_index=True, width="stretch")


def _analyze_selected(rows: list[dict[str, Any]], data_root: Path,
                      out: Path, *, force: bool = False) -> None:
    """Analiza proteínas mostrando progreso y consola en vivo."""
    import streamlit as st

    limited = rows[:25]
    st.markdown("#### " + tr("Consola de análisis"))
    progress_bar = st.progress(0.0)
    console = st.empty()
    log: list[str] = []
    results: list[dict[str, Any]] = []
    total = len(limited)
    registry = FC.load_analysis_registry(out)
    skipped = 0
    for index, row in enumerate(limited, 1):
        log.append(f"[{index}/{total}] {row['protein_id']} "
                   f"({row['length']} aa)…")
        console.code("\n".join(log[-20:]), language="text", height=240)
        progress_bar.progress(index / total)
        previous = registry.get(FC.sequence_hash(row["sequence"]))
        if previous and not force:
            skipped += 1
            stamp = _short_analysis_date(previous)
            log.append(f"  ↷ ya analizado el {stamp}; se omite "
                       f"(marca Forzar análisis para repetir)")
            results.append({
                "proteína": row["protein_id"],
                "longitud": row["length"],
                "match": previous.get("match", "—"),
                "accesión": previous.get("accession", "") or row["accession"],
                "producto": previous.get("product", "") or row["product"],
                "plegada": "sí" if row["folded"] else "no",
                "función": previous.get("product", ""),
                "estado": "ya analizado",
                "analizado": stamp,
            })
            console.code("\n".join(log[-20:]), language="text", height=240)
            continue
        try:
            lookup = FC.lookup_sequence(row["sequence"], data_root, out)
            function = None
            if not lookup.get("found"):
                log.append("  catálogo: sin coincidencia → función por secuencia")
                console.code("\n".join(log[-20:]), language="text", height=240)
                function = FC.sequence_function(
                    row["sequence"], data_root, out, threads=2)
            product = ((function or {}).get("row", {}).get("product", "")
                       or (lookup.get("homolog", {}) or {}).get("product", "")
                       or row["product"])
            record = FC.record_analysis(
                out, row["sequence"], genome=row.get("genome", ""),
                protein_id=row["protein_id"], match=lookup.get("match", ""),
                found=bool(lookup.get("found") or function),
                product=product,
                accession=lookup.get("accession", "") or row["accession"],
                forced=force, source="catalogo+funcion")
            registry[FC.sequence_hash(row["sequence"])] = record
            result = {
                "proteína": row["protein_id"],
                "longitud": row["length"],
                "match": lookup.get("match", "none"),
                "accesión": record.get("accession", "") or row["accession"],
                "producto": product,
                "plegada": "sí" if row["folded"] else "no",
                "función": product,
                "estado": "analizado ahora",
                "analizado": _short_analysis_date(record),
            }
            results.append(result)
            log.append(f"  ✅ catálogo={result['match']} · "
                       f"función={result['función'] or '—'}")
        except Exception as exc:  # noqa: BLE001 - un fallo no corta el lote
            log.append(f"  ❌ {type(exc).__name__}: {exc}")
        console.code("\n".join(log[-20:]), language="text", height=240)
    progress_bar.progress(1.0)
    st.session_state["fe_species_results"] = results
    st.session_state["fe_species_log"] = log
    st.success(tr("Análisis terminado: {n} proteínas; {s} omitidas por estar "
                  "ya registradas.").format(n=len(results), s=skipped))
    if len(rows) > 25:
        st.warning(tr("Se analizaron las primeras 25; acota con los filtros "
                      "para el resto."))


def _render_job_console(job: dict[str, Any], data_root: Path,
                        out: Path) -> None:
    """Consola de la cola, con auto-refresco y acciones post-plegado."""
    import time
    import pandas as pd
    import streamlit as st

    st.markdown("### " + tr("Consola de plegado en cola"))
    status = fold_jobs.progress(job)
    n = int(status.get("total") or job.get("n") or 1)
    done = int(status.get("current") or 0)
    st.progress(min(1.0, done / max(1, n)))
    if status["status"] == "running":
        st.info(tr("Procesando… {done}/{n}. La consola se actualiza sola cada "
                   "2 s; el proceso sigue en segundo plano.").format(
            done=done, n=n))
    elif status["status"] == "done":
        st.success(tr("Cola terminada. {line}").format(
            line=status.get("final_line", "")))
        if status.get("summary"):
            st.caption(tr("Resumen: {path}").format(path=status["summary"]))
    elif status["status"] == "error":
        st.error(tr("La cola terminó con errores. {line}").format(
            line=status.get("final_line", "")))
    else:
        st.warning(tr("La cola no está en ejecución. {line}").format(
            line=status.get("final_line", "")))
    st.code("\n".join(status.get("log") or [])
            or tr("(sin salida todavía)"), language="text", height=320)
    cols = st.columns([1, 1, 3])
    if status["status"] == "running" and cols[0].button(
            "⏹ " + tr("Detener cola"), key="fe_job_stop"):
        fold_jobs.cancel(job)
        st.session_state.pop(JOB_KEY, None)
        st.rerun()
    if cols[1].button("🔄 " + tr("Actualizar consola"), key="fe_job_refresh"):
        st.rerun()
    cols[2].caption(tr("Job: {id} · log: {log}").format(
        id=job.get("id", ""), log=job.get("log", "")))

    if status["status"] == "running":
        time.sleep(2)
        st.rerun()
        return

    summary = fold_jobs.load_summary(job)
    results = [item for item in summary.get("results") or []
               if isinstance(item, dict) and item.get("ok")
               and Path(str(item.get("pdb") or "")).is_file()]
    if results:
        st.markdown("#### " + tr("Proteínas plegadas"))
        st.dataframe(pd.DataFrame([{
            "proteína": item.get("name", ""),
            "longitud": item.get("length", ""),
            "segundos": item.get("seconds", ""),
            "pLDDT": item.get("plddt", ""),
            "PDB": item.get("pdb", ""),
        } for item in results]), hide_index=True, width="stretch")
        labels = {index: f"{item.get('name', '')} · "
                         f"{item.get('length', '')} aa"
                  for index, item in enumerate(results)}
        chosen = st.selectbox(
            tr("Elegir una proteína plegada para analizar"),
            list(labels), format_func=lambda index: labels[index],
            key=f"fe_job_choice_{job.get('id', '')}")
        item = results[int(chosen)]
        _render_post_fold_actions(
            str(item.get("sequence") or ""), str(item.get("pdb") or ""),
            data_root, out, f"job_{job.get('id', '')}_{chosen}")


def _render_analysis_console(job: dict[str, Any], out: Path) -> None:
    """Consola de la cola herramientas × proteínas, auto-refrescable."""
    import time
    import pandas as pd
    import streamlit as st

    st.markdown("### " + tr("Consola de análisis en cola"))
    status = fold_jobs.progress(job)
    n = int(status.get("total") or job.get("n") or 1)
    done = int(status.get("current") or 0)
    st.progress(min(1.0, done / max(1, n)))
    if status["status"] == "running":
        st.info(tr("Procesando… {done}/{n}. La consola se actualiza sola cada "
                   "2 s.").format(done=done, n=n))
    elif status["status"] == "done":
        st.success(tr("Análisis terminado. {line}").format(
            line=status.get("final_line", "")))
    elif status["status"] == "error":
        st.error(tr("La cola terminó con errores. {line}").format(
            line=status.get("final_line", "")))
    else:
        st.warning(tr("La cola no está en ejecución. {line}").format(
            line=status.get("final_line", "")))
    st.code("\n".join(status.get("log") or [])
            or tr("(sin salida todavía)"), language="text", height=320)
    cols = st.columns([1, 1, 3])
    if status["status"] == "running" and cols[0].button(
            "⏹ " + tr("Detener análisis"), key="fe_analysis_stop"):
        AJ.cancel(job)
        st.session_state.pop(ANALYSIS_JOB_KEY, None)
        st.rerun()
    if cols[1].button("🔄 " + tr("Actualizar consola"),
                      key="fe_analysis_refresh"):
        st.rerun()
    cols[2].caption(tr("Herramientas: {tools} · workers: {w} · log: {log}").format(
        tools=", ".join(job.get("tools") or []),
        w=job.get("workers", ""), log=job.get("log", "")))
    if status["status"] == "running":
        time.sleep(2)
        st.rerun()
        return
    rows = AJ.results(job)
    if rows:
        st.markdown("#### " + tr("Resultados del análisis"))
        st.dataframe(pd.DataFrame([{
            "proteína": item.get("protein_id", ""),
            "estado": item.get("status", ""),
            "match catálogo": (item.get("catalog") or {}).get("match", ""),
            "bolsillos P2Rank": len(((item.get("tools") or {}).get("pockets") or {}
                                      ).get("pockets") or []),
            "bolsillos fpocket": len(((item.get("tools") or {}).get("fpocket") or {}
                                      ).get("pockets") or []),
            "M-CSA": len(((item.get("tools") or {}).get("enzymm") or {}
                          ).get("hits") or []),
            "PROSITE": len(((item.get("tools") or {}).get("prosite") or {}
                            ).get("hits") or []),
            "cruce bolsillo/M-CSA": len([
                row for row in (item.get("cross") or [])
                if int(row.get("catalytic_overlap") or 0) > 0]),
            "AlphaFill": len(((item.get("tools") or {}).get("alphafill") or {}
                              ).get("hits") or []),
            "metales": len((((item.get("tools") or {}).get("metals") or {}
                            ).get("ions") or {})),
            "función": (((item.get("tools") or {}).get("function") or {}
                         ).get("row") or {}).get("product", ""),
        } for item in rows]), hide_index=True, width="stretch")
        summary = fold_jobs.load_summary(job)
        findings = summary.get("findings") or []
        if findings:
            st.markdown("#### " + tr("Hallazgos interesantes"))
            for line in findings:
                st.info(line)
        shared = summary.get("shared_templates") or []
        if shared:
            st.markdown("#### " + tr("Plantillas M-CSA compartidas"))
            st.dataframe(pd.DataFrame(shared), hide_index=True,
                         width="stretch")
            st.caption(tr("Misma plantilla/EC en proteínas distintas del "
                          "lote: hipótesis de convergencia catalítica, no "
                          "función confirmada."))
        prosite_rows = [dict(hit, proteína=item.get("protein_id", ""))
                        for item in rows
                        for hit in ((item.get("tools") or {}).get("prosite") or {}
                                    ).get("hits") or []]
        if prosite_rows:
            st.markdown("#### " + tr("Motivos PROSITE"))
            st.dataframe(pd.DataFrame(prosite_rows), hide_index=True,
                         width="stretch")
            st.caption(tr("Patrones/motivos de secuencia; no confirman "
                          "función ni mecanismo."))
        cross_rows = [row for item in rows for row in (item.get("cross") or [])]
        if cross_rows:
            st.markdown("#### " + tr("Cruce EnzyMM × bolsillos"))
            st.dataframe(pd.DataFrame(cross_rows), hide_index=True,
                         width="stretch")
            _render_mcsa_mechanism(
                [row.get("template_mcsa_id") for row in cross_rows],
                key_prefix="fe_cross")


def _queue_fold(rows: list[dict[str, Any]], data_root: Path, out: Path,
                state: Any) -> None:
    import streamlit as st

    del data_root, state
    candidates = [row for row in rows
                  if FE.MIN_LEN <= row["length"] <= FE.MAX_LEN
                  and not row["folded"]]
    if not candidates:
        st.info(tr("Todas las seleccionadas ya están plegadas o fuera del "
                   "rango 50–400 aa."))
        return
    existing = fold_jobs.latest_job(out / "folding_queue")
    if existing.get("pid") and fold_jobs.progress(existing)["status"] == "running":
        st.warning(tr("Ya hay una cola en ejecución. Abre su consola abajo."))
        st.session_state[JOB_KEY] = existing
        return
    if len(candidates) > 100:
        st.warning(tr("La cola tiene {n} proteínas; puede tardar horas. "
                      "Puedes pararla desde la consola.").format(
            n=len(candidates)))
    try:
        job = fold_jobs.start_batch(candidates, out / "folding_queue",
                                    max_len=FE.MAX_LEN, min_len=FE.MIN_LEN)
    except RuntimeError as exc:
        st.error(str(exc))
        return
    st.session_state[JOB_KEY] = job
    st.rerun()

def render(data_root: Path | str, out_root: Path | str) -> None:
    import streamlit as st

    data_root = Path(data_root)
    out = Path(out_root)
    st.markdown(f"## {tr(TITLE)}")
    st.caption(tr(
        "Pliega proteínas de 50–400 aa en CPU, sin GPU ni PyTorch, y analiza "
        "la composición de aminoácidos localmente. Backend opcional: "
        "Folding Everywhere + pesos ESMFold1 (~8,4 GB). Nada se envía a "
        "internet durante el plegado."))
    state = _render_install(out)
    _render_benchmarks(out)
    _render_convergence(out)
    st.divider()
    _render_species_flow(data_root, out, state)
    st.divider()

    st.markdown("### " + tr("Secuencia de entrada"))
    uploaded = st.file_uploader(
        tr("Subir FASTA (opcional)"), type=["fasta", "fa", "faa", "txt"],
        key="fe_fasta")
    if uploaded is not None:
        try:
            text = uploaded.getvalue().decode("utf-8", errors="replace")
        except Exception:  # noqa: BLE001
            text = ""
        records = FE.fasta_sequences(text)
        if records:
            names = [name for name, _seq in records]
            chosen = st.selectbox(tr("Secuencia del FASTA"), names,
                                  key="fe_fasta_choice")
            seq = dict(records)[chosen]
            if st.button(tr("Usar esta secuencia"), key="fe_use_fasta"):
                st.session_state[SEQ_KEY] = seq
                st.session_state.pop(ANALYSIS_KEY, None)
                st.session_state.pop(RESULT_KEY, None)
                st.rerun()
            st.caption(tr("FASTA: {n} secuencia(s); se analizará la elegida.").format(
                n=len(records)))
    sequence = st.text_area(
        tr("Secuencia (una letra por aminoácido)"), value=_value(),
        height=130, key="fe_sequence_text",
        placeholder=tr("MKKMQSIVLALSLVLVAPMAAQAAEIT..."))
    clean, error = FE.validate_sequence(sequence)
    if sequence.strip():
        if error:
            st.error(error)
        else:
            st.caption(tr("{n} aa · estimación de plegado: ~{m} min en CPU "
                          "(4 núcleos).").format(
                n=len(clean), m=FE.estimate_minutes(len(clean))))
    catalog_result: dict[str, Any] = {}
    if not error and clean:
        with st.spinner(tr("Buscando en el catálogo de proteínas/estructuras…")):
            catalog_result = _catalog_lookup(clean, data_root, out)
        if isinstance(catalog_result, dict) and catalog_result:
            st.markdown("### " + tr("Comprobación automática del catálogo"))
            _render_catalog_result(catalog_result)

    long_ok = True
    if not error and len(clean) > FE.INTERACTIVE_LEN:
        long_ok = st.checkbox(tr(
            "Entiendo que >{n} aa puede tardar horas; quiero continuar.").format(
                n=FE.INTERACTIVE_LEN), key="fe_long_ok")
    cols = st.columns([1, 1, 3])
    with cols[0]:
        if st.button("🔎 " + tr("Analizar aminoácidos"), key="fe_analyze",
                     disabled=bool(error), width="stretch"):
            try:
                st.session_state[ANALYSIS_KEY] = FE.aa_analysis(clean)
                st.session_state[SEQ_KEY] = clean
            except ValueError as exc:
                st.error(str(exc))
    with cols[1]:
        can_fold = (state.available and FE.terms_accepted(out)
                    and not error and long_ok)
        if st.button("🧬 " + tr("Plegar (ESMFold1 CPU)"), key="fe_fold",
                     type="primary", disabled=not can_fold, width="stretch"):
            with st.spinner(tr("Plegando {n} aa en CPU; puede tardar varios "
                               "minutos u horas. No cierres la pestaña…").format(
                                   n=len(clean))):
                result = FE.fold_sequence(
                    clean, out_root=out / "esmfold_cpu", name="consulta")
            st.session_state[RESULT_KEY] = result
            st.session_state[SEQ_KEY] = clean
            if result.get("ok"):
                FB.record(out, result, protein_id="manual", source="manual")
                catalog_result = FC.lookup_sequence(clean, data_root, out)
                st.session_state[CATALOG_KEY] = catalog_result
                st.session_state[CATALOG_HASH] = hashlib.sha256(
                    clean.encode()).hexdigest()
    if not FE.terms_accepted(out) and state.available:
        st.info(tr("Acepta los términos de los pesos ESMFold1 arriba para "
                   "habilitar el plegado."))

    if not error and clean:
        st.divider()
        st.markdown("### " + tr("Análisis bajo demanda"))
        cols = st.columns([1, 1, 1])
        with cols[0]:
            if st.button("🔎 " + tr("Buscar homólogo Swiss-Prot"),
                         key="fe_homolog", width="stretch"):
                with st.spinner(tr("Buscando homólogos en Swiss-Prot…")):
                    homolog = _catalog_lookup(clean, data_root, out,
                                              allow_homolog=True)
                st.session_state[CATALOG_KEY] = homolog
                st.session_state[CATALOG_HASH] = hashlib.sha256(
                    clean.encode()).hexdigest()
                st.rerun()
        with cols[1]:
            if st.button("🔬 " + tr("Analizar función por secuencia"),
                         key="fe_function", width="stretch"):
                with st.spinner(tr("Anotando función por homología y dominio…")):
                    st.session_state[FUNCTION_KEY] = FC.sequence_function(
                        clean, data_root, out)
        with cols[2]:
            folded = st.session_state.get(RESULT_KEY)
            pdb = Path(str((folded or {}).get("pdb") or ""))
            if pdb.is_file():
                st.caption(tr("Proteína plegada: usa los botones de "
                              "«¿Qué analizar ahora?» al final del resultado."))
            else:
                metal_ok = st.checkbox(
                    tr("Incluir metales (LMetalSite, lento)"), value=False,
                    key="fe_new_metals")
                if st.button("🧩 " + tr("Analizar estructura nueva"),
                             key="fe_structure", width="stretch"):
                    with st.spinner(tr("Analizando bolsillos y metales de la "
                                       "estructura nueva…")):
                        st.session_state[NEW_ANALYSIS_KEY] = \
                            FC.analyze_new_structure(
                                clean, pdb, data_root, out, run_pockets=True,
                                run_metals=metal_ok)
        function = st.session_state.get(FUNCTION_KEY)
        if isinstance(function, dict):
            st.divider()
            st.markdown("### " + tr("Función por secuencia"))
            _render_function_result(function)
        new_analysis = st.session_state.get(NEW_ANALYSIS_KEY)
        if isinstance(new_analysis, dict):
            st.divider()
            _render_new_analysis(new_analysis)

    analysis = st.session_state.get(ANALYSIS_KEY)
    if isinstance(analysis, dict):
        st.divider()
        _render_analysis(analysis)
    result = st.session_state.get(RESULT_KEY)
    if isinstance(result, dict):
        st.divider()
        _render_result(result, data_root, out)
    job = st.session_state.get(JOB_KEY)
    if not isinstance(job, dict) or not job:
        job = fold_jobs.latest_job(out / "folding_queue")
        if job and fold_jobs.progress(job)["status"] == "running":
            st.session_state[JOB_KEY] = job
    if isinstance(job, dict) and job:
        st.divider()
        _render_job_console(job, data_root, out)
    analysis_job = st.session_state.get(ANALYSIS_JOB_KEY)
    if not isinstance(analysis_job, dict) or not analysis_job:
        analysis_job = AJ.latest(out)
        if analysis_job and fold_jobs.progress(analysis_job)["status"] == "running":
            st.session_state[ANALYSIS_JOB_KEY] = analysis_job
        else:
            analysis_job = None
    if isinstance(analysis_job, dict) and analysis_job:
        st.divider()
        _render_analysis_console(analysis_job, out)


__all__ = ["TITLE", "render"]
