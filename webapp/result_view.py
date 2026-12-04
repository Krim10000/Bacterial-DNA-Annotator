"""Plantilla única de resultado: Hallazgos → Evidencia → Técnico.

Sustituye la pared de 11 pestañas del resultado de anotación por una lectura en
tres niveles:

1. **Hallazgos** (respuesta primero): qué se encontró, con qué confianza y qué
   **no** prueba. Es lo primero que ve el perfil Estudiante; el perfil
   Investigación lo tiene disponible como "resumen narrado".
2. **Evidencia**: tablas y estados con procedencia, en subvistas ligeras
   (Genes, Función, Regulación, Metabolismo, Estructura, Descargas). El perfil
   Investigación la ve abierta; el Estudiante la abre con un botón.
3. **Técnico y reproducible**: opciones usadas, estado por capa, manifiesto,
   rutas de salida y comando CLI equivalente. Siempre disponible en un
   expander.

No ejecuta ciencia ni recalcula nada: solo presenta el ``res`` que devuelve
``pipeline_adapter.run_in_memory`` (y la corrida guardada, si existe).
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Callable, Mapping

try:  # paquete
    from . import persona
    from .i18n import tr
except ImportError:  # app.py con webapp/ en sys.path
    import persona  # type: ignore
    from i18n import tr  # type: ignore


#: Texto fijo de límites: se repite en todos los resultados para no ocultarlo.
LIMITS = (
    "Un FASTA nuevo no tiene catálogo, taxonomía local, TSS/TTS "
    "experimentales ni PWMs del proyecto: no se puede concluir regulación "
    "fina ni metabolismo completo con este resultado."
)
NOT_PROVEN = (
    "Esto es una hipótesis computacional, no una confirmación: no prueba "
    "unión in vivo, no cierra un lazo y no sustituye un experimento."
)


def _num(value: Any, default: float = 0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _int(value: Any, default: int = 0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def _layer(res: Mapping[str, Any], name: str) -> Mapping[str, Any]:
    value = res.get(name)
    return value if isinstance(value, Mapping) else {}


# ---------------------------------------------------------------------------
# Hallazgos (puro, testeable)
# ---------------------------------------------------------------------------
def findings(res: Mapping[str, Any]) -> list[dict[str, str]]:
    """3–5 hallazgos en lenguaje claro con su tono (ok/info/warn)."""
    out: list[dict[str, str]] = []
    stats = res.get("stats") or {}
    bp = _int(res.get("bp"))
    gc = _num(res.get("gc"))
    coverage = _num(res.get("coverage"))
    cds = _int(stats.get("cds"))
    trna = _int(stats.get("trna"))
    rrna = _int(stats.get("rrna"))
    ghost = _int(stats.get("ghost_orfs"))
    deserts = len(res.get("deserts") or [])
    if bp:
        out.append({
            "tone": "ok",
            "text": (f"Genoma de {bp:,} pb y {gc * 100:.1f} % GC, "
                     f"anotado en un {coverage * 100:.1f} %."),
        })
    if cds:
        out.append({"tone": "ok", "text": f"{cds:,} genes codificantes (CDS)."})
    if trna or rrna:
        out.append({"tone": "ok",
                    "text": f"{trna:,} tRNA y {rrna:,} rRNA detectados."})
    if ghost:
        out.append({"tone": "info",
                    "text": f"{ghost:,} ORFs candidatos en regiones sin anotar "
                            "(candidatos, no genes confirmados)."})
    if deserts:
        out.append({"tone": "info",
                    "text": f"{deserts} regiones ≥3 kb sin señales de gen."})
    fun = _layer(res, "functional")
    if fun.get("ok"):
        match = _num(fun.get("match_rate"))
        out.append({"tone": "ok",
                    "text": f"{_int(fun.get('n_hits')):,} proteínas con hit "
                            f"Swiss-Prot ({match * 100:.1f} %)."})
    reg = _layer(res, "regulation")
    if reg.get("ok") and _int(reg.get("n_operons")):
        out.append({"tone": "info",
                    "text": f"{_int(reg.get('n_operons')):,} operones y "
                            f"{_int(reg.get('n_promoters')):,} promotores "
                            "putativos por reglas (hipótesis)."})
    met = _layer(res, "metabolic")
    if met:
        out.append({"tone": "info",
                    "text": f"{_int(met.get('reactions')):,} reacciones y "
                            f"{_int(met.get('n_gaps')):,} brechas metabólicas."})
    oric = _layer(res, "oric")
    if oric.get("position"):
        out.append({"tone": "info",
                    "text": f"oriC propuesto en la posición "
                            f"{_int(oric.get('position')):,} "
                            f"(estado: {oric.get('status') or 'sin clasificar'})."})
    if not out:
        out.append({"tone": "warn",
                    "text": "El análisis no produjo hallazgos: revisa el estado "
                            "de las capas en el nivel técnico."})
    return out[:6]


def evidence_groups(res: Mapping[str, Any]) -> list[str]:
    """Subvistas de evidencia disponibles para este resultado."""
    groups = ["genes", "funcion", "regulacion"]
    if res.get("metabolic"):
        groups.append("metabolismo")
    if (_layer(res, "membrane").get("ok") or _layer(res, "oric").get("position")
            or _layer(res, "structural_b_filters").get("ok")):
        groups.append("estructura")
    groups.append("descargas")
    return groups


# ---------------------------------------------------------------------------
# Render
# ---------------------------------------------------------------------------
def _download(path: Any, label: str, key: str) -> None:
    import streamlit as st

    try:
        p = Path(str(path))
    except (TypeError, ValueError, OSError):
        return
    if not p.is_file():
        return
    try:
        if p.stat().st_size > 8_000_000:
            st.caption(f"⬇️ `{p.name}` ({p.stat().st_size // 1024} KB): "
                       "descarga desde el informe/ruta técnica.")
            return
        st.download_button(f"⬇️ {label}", p.read_bytes(), file_name=p.name,
                           key=key)
    except OSError:
        return


def render_header(res: Mapping[str, Any], run: Mapping[str, Any] | None = None) -> None:
    import streamlit as st

    name = res.get("name") or res.get("genome") or "genoma"
    genome = res.get("genome") or ""
    stats = res.get("stats") or {}
    st.markdown(f"### 🧬 {name}")
    bits = [f"`{genome}`" if genome else "",
            f"{_int(res.get('bp')):,} pb",
            f"GC {_num(res.get('gc')) * 100:.1f} %",
            f"anotado {_num(res.get('coverage')) * 100:.1f} %",
            f"{_int(stats.get('cds')):,} CDS"]
    if run and run.get("elapsed"):
        bits.append(f"{_num(run.get('elapsed')):.1f} s")
    st.caption(" · ".join(b for b in bits if b))
    layers = res.get("layer_status") or {}
    if layers:
        ok = sum(1 for v in layers.values() if str(v) == "ok")
        omitted = len(layers) - ok
        st.caption(f"✅ {ok} capas completas · ⏭️ {omitted} omitidas "
                   "(motivo en el nivel técnico)")


def render_findings(res: Mapping[str, Any], profile: str | None = None) -> None:
    import streamlit as st

    profile = profile or persona.get_profile()
    st.markdown("#### " + tr("NIVEL 1 · Hallazgos"))
    for item in findings(res):
        icon = {"ok": "✅", "info": "🔎", "warn": "⚠️"}.get(
            item.get("tone", "info"), "•")
        st.markdown(f"{icon} {item['text']}")
    st.info("⚠️ " + tr(NOT_PROVEN))
    if profile == "estudiante":
        st.caption(tr(LIMITS))
    with st.expander("❓ " + tr("¿Qué significa y qué puedo concluir?")):
        st.markdown(
            "- **Gen**: fragmento de ADN que se traduce a una proteína.\n"
            "- **ORF candidato**: posible gen en una zona sin anotar; aún no "
            "está confirmado.\n"
            "- **Operón**: grupo de genes que probablemente se transcriben "
            "juntos; aquí es una hipótesis por distancia.\n"
            "- **Brecha metabólica**: reacción que parece faltar; puede ser "
            "anotación incompleta, transporte o una ruta ausente.\n\n"
            "Con un FASTA nuevo **no** puedes concluir función confirmada ni "
            "regulación demostrada. Sí puedes describir qué contiene el "
            "genoma y qué hipótesis merecen revisarse.")


def _genes(res: Mapping[str, Any]) -> None:
    import pandas as pd
    import streamlit as st

    stats = res.get("stats") or {}
    c1, c2, c3, c4 = st.columns(4)
    c1.metric(tr("CDS"), _int(stats.get("cds")))
    c2.metric("tRNA / rRNA", f"{_int(stats.get('trna'))} / {_int(stats.get('rrna'))}")
    c3.metric(tr("ORFs candidatos"), len(res.get("candidates") or []))
    c4.metric(tr("Desiertos"), len(res.get("deserts") or []))
    candidates = res.get("candidates") or []
    if candidates:
        df = pd.DataFrame(candidates)
        cols = [c for c in ("contig", "start", "end", "strand", "aa_len",
                            "codon_llr", "rbs", "rank", "label",
                            "label_confidence") if c in df.columns]
        st.caption(tr("Candidatos ordenados por rank; no son genes confirmados."))
        st.dataframe(df.sort_values("rank", ascending=False).head(50)[cols],
                     hide_index=True, width="stretch")
    deserts = res.get("deserts") or []
    if deserts:
        ddf = pd.DataFrame(deserts)
        cols = [c for c in ("contig", "start", "end", "length", "gc",
                            "ghost_orfs", "label") if c in ddf.columns]
        st.caption(tr("Regiones sin señales de gen (≥3 kb)."))
        st.dataframe(ddf.sort_values("length", ascending=False).head(50)[cols],
                     hide_index=True, width="stretch")
    if not candidates and not deserts:
        st.info(tr("No se generaron candidatos ni desiertos."))


def _funcion(res: Mapping[str, Any]) -> None:
    import pandas as pd
    import streamlit as st

    fun = _layer(res, "functional")
    if not fun:
        st.info(tr("Anotación funcional no ejecutada."))
    else:
        c1, c2, c3 = st.columns(3)
        c1.metric(tr("Proteínas"), _int(fun.get("n_proteins")))
        c2.metric(tr("Con hit"), _int(fun.get("n_hits")))
        c3.metric(tr("Cobertura"), f"{_num(fun.get('match_rate')) * 100:.1f} %")
        st.caption(tr("Caminos A/B/C: función nombrada / homólogo no "
                      "caracterizado / sin hit."))
        for warning in fun.get("warnings") or []:
            st.warning(str(warning))
    comp = _layer(res, "complexes")
    if comp.get("ok"):
        st.markdown("**" + tr("Complejos") + "**")
        st.caption(f"{_int(comp.get('n_complete'))} firmas completas · "
                   f"{_int(comp.get('n_candidate'))} candidatos · "
                   f"{_int(comp.get('n_ambiguous'))} ambiguos")
    ctx = _layer(res, "context_c")
    if ctx.get("ok"):
        st.caption(f"Contexto C calculado en {_int(ctx.get('n'))} proteínas.")
    if not fun.get("ok") and not comp.get("ok"):
        st.caption(tr("Para activar función y complejos: `bash install.sh "
                      "--with-data` (Swiss-Prot) y `--with-tools` (DIAMOND)."))


def _regulacion(res: Mapping[str, Any]) -> None:
    import pandas as pd
    import streamlit as st

    reg = _layer(res, "regulation")
    if not reg or not reg.get("ok"):
        st.info(tr("Regulación por reglas no ejecutada."))
        return
    c1, c2 = st.columns(2)
    c1.metric(tr("Operones putativos"), _int(reg.get("n_operons")))
    c2.metric(tr("Promotores putativos"), _int(reg.get("n_promoters")))
    st.caption(tr("Reglas de distancia (≤300 pb) y cajas σ70 −35/−10: son "
                  "hipótesis, no TSS experimentales."))
    outputs = res.get("outputs") or {}
    for name, label in (("operons", tr("Operones")),
                        ("promoters", tr("Promotores"))):
        path = outputs.get(name)
        if not path or not Path(str(path)).is_file():
            continue
        try:
            df = pd.read_csv(path, sep="\t", nrows=50)
        except (OSError, ValueError):
            continue
        if df.empty:
            continue
        st.markdown(f"**{label}**")
        st.dataframe(df, hide_index=True, width="stretch")
    st.caption(tr("Para regulación fina (sigma/TF/regulón) hacen falta los "
                  "datos del proyecto; ver docs/INSTALL.md."))


def _metabolismo(res: Mapping[str, Any]) -> None:
    import pandas as pd
    import streamlit as st

    met = _layer(res, "metabolic")
    if not met:
        st.info(tr("Metabolismo no ejecutado en este análisis. Actívalo en el "
                   "wizard (requiere Swiss-Prot, DIAMOND y Rhea: "
                   "`bash install.sh --full`)."))
        return
    c1, c2, c3 = st.columns(3)
    c1.metric(tr("Reacciones"), _int(met.get("reactions")))
    c2.metric(tr("Brechas"), _int(met.get("n_gaps")))
    c3.metric(tr("Con soporte"), sum(1 for g in (met.get("gaps") or [])
                                     if _int(g.get("support")) > 0))
    gaps = met.get("gaps") or []
    if gaps:
        df = pd.DataFrame(gaps)
        cols = [c for c in ("gap", "chebi", "support", "role", "origin",
                            "status", "direction_status", "transport_status")
                if c in df.columns]
        st.caption(tr("Brechas como sospechas: no son ausencias demostradas."))
        st.dataframe(df.head(100)[cols], hide_index=True, width="stretch")


def _estructura(res: Mapping[str, Any]) -> None:
    import streamlit as st

    st.markdown("**" + tr("Origen de replicación (oriC)") + "**")
    oric = _layer(res, "oric")
    if oric.get("position"):
        st.write(f"Posición propuesta: **{_int(oric.get('position')):,}** · "
                 f"estado `{oric.get('status')}` · "
                 f"confianza {oric.get('confidence', '—')}")
    else:
        _reason = oric.get("reason") or "sin modelo ORCA"
        st.caption(tr("oriC no disponible: {r}").format(r=tr(_reason)))
    mem = _layer(res, "membrane")
    st.markdown("**" + tr("Membrana y transporte") + "**")
    if mem.get("ok"):
        st.write(f"{_int(mem.get('n'))} proteínas con señal de membrana.")
    else:
        st.caption(tr("Membrana no disponible: requiere hmmscan y el panel "
                      "Pfam (`bash install.sh --with-tools --with-panels`)."))
    sbf = _layer(res, "structural_b_filters")
    st.markdown("**" + tr("Filtros estructurales") + "**")
    if sbf.get("ok"):
        st.caption(f"Evaluados: {_int(sbf.get('n'))} · "
                   f"pasan filtros: {_int(sbf.get('n_pass'))}")
    else:
        st.caption(tr("Estructura B no disponible (requiere modelos AFDB del "
                      "proyecto)."))


def _descargas(res: Mapping[str, Any], run: Mapping[str, Any] | None) -> None:
    import streamlit as st

    st.caption(tr("Descargas de este resultado. Cada archivo conserva su "
                  "procedencia y no se recalcula aquí."))
    outputs = res.get("outputs") or {}
    preferred = ("gff", "proteins", "candidates", "report", "summary",
                 "operons", "promoters", "ncrna", "functional")
    shown = 0
    for name in preferred:
        path = outputs.get(name)
        if path:
            _download(path, name, f"res_dl_{name}_{res.get('genome', '')}")
            shown += 1
    if run and run.get("report_path"):
        _download(run["report_path"], tr("Informe (Markdown)"),
                  f"run_report_{run.get('id', '')}")
    if not shown:
        st.caption(tr("No hay archivos descargables registrados."))
    with st.expander(tr("Todas las rutas de salida")):
        for name, path in sorted(outputs.items()):
            st.code(f"{name}: {path}", language="text")


def render_evidence(res: Mapping[str, Any],
                    run: Mapping[str, Any] | None = None,
                    profile: str | None = None) -> None:
    import streamlit as st

    profile = profile or persona.get_profile()
    st.markdown("#### " + tr("NIVEL 2 · Evidencia"))
    groups = evidence_groups(res)
    labels = {
        "genes": tr("Genes y regiones"),
        "funcion": tr("Función y complejos"),
        "regulacion": tr("Regulación"),
        "metabolismo": tr("Metabolismo"),
        "estructura": tr("Estructura y origen"),
        "descargas": tr("Descargas"),
    }
    choice = st.radio(
        tr("Ver evidencia de"), groups,
        format_func=lambda g: labels.get(g, g), horizontal=True,
        key=f"evidence_group_{res.get('genome', 'g')}",
        label_visibility="collapsed")
    if choice == "genes":
        _genes(res)
    elif choice == "funcion":
        _funcion(res)
    elif choice == "regulacion":
        _regulacion(res)
    elif choice == "metabolismo":
        _metabolismo(res)
    elif choice == "estructura":
        _estructura(res)
    else:
        _descargas(res, run)
    if profile == "estudiante":
        st.caption(tr("Las tablas muestran la evidencia, no conclusiones. "
                      "Cada fila conserva su fuente y su estado."))


def render_technical(res: Mapping[str, Any],
                     run: Mapping[str, Any] | None = None) -> None:
    import json as _json
    import streamlit as st

    with st.expander("🔧 " + tr("NIVEL 3 · Técnico y reproducible")):
        opts = res.get("options") or {}
        if run:
            st.caption(f"Corrida: `{run.get('id', '')}` · "
                       f"perfil {run.get('profile', '')} · "
                       f"{_num(run.get('elapsed')):.1f} s")
        st.markdown("**" + tr("Capas de este análisis") + "**")
        try:
            from .onboarding import layer_rows

            rows = layer_rows(res)
        except Exception:  # noqa: BLE001
            rows = [{"layer": k, "status": v, "reason": "", "fix": ""}
                    for k, v in (res.get("layer_status") or {}).items()]
        if rows:
            st.dataframe(
                [{"Capa": r.get("name") or r.get("layer"),
                  "Estado": r.get("status"),
                  "Motivo": r.get("reason"),
                  "Cómo activarla": r.get("fix")} for r in rows],
                hide_index=True, width="stretch")
        if res.get("layer_status"):
            st.caption(tr("Estados crudos:") + " " + ", ".join(
                f"{k}={v}" for k, v in sorted(res["layer_status"].items())))
        st.markdown("**" + tr("Opciones usadas") + "**")
        st.json(opts, expanded=False)
        if run and run.get("run_path"):
            st.caption(tr("Manifiesto de la corrida:") + f" `{run['run_path']}`")
        elif run:
            st.caption(tr("Manifiesto de la corrida:") +
                       f" `{run.get('id', '')}/run.json`")
        command = (f"python -m webapp.pipeline {res.get('name', 'genoma.fna')} "
                   f"--outdir results/ --threads 4")
        st.markdown("**" + tr("Reproducir desde CLI") + "**")
        st.code(command, language="bash")
        st.caption(tr("El CLI escribe GFF3, proteínas, informe y summary.json "
                      "con la misma ruta de capas."))
        if res.get("degraded"):
            st.markdown("**" + tr("Ajustes automáticos por recursos ausentes") + "**")
            for item in res["degraded"]:
                st.caption(f"· {item.get('layer')}/{item.get('option')}: "
                           f"{item.get('reason')}")


def render_annotation_result(res: Mapping[str, Any], *,
                             run: Mapping[str, Any] | None = None,
                             profile: str | None = None,
                             navigate: Callable[[str], None] | None = None) -> None:
    """Plantilla completa para el resultado de un FASTA anotado."""
    import streamlit as st

    profile = profile or persona.get_profile()
    render_header(res, run)
    st.divider()
    if profile == "estudiante":
        render_findings(res, profile)
        st.divider()
        with st.expander("🔬 " + tr("Ver la evidencia")):
            render_evidence(res, run, profile)
    else:
        with st.expander("📖 " + tr("Resumen narrado (nivel 1)"), expanded=False):
            render_findings(res, profile)
        render_evidence(res, run, profile)
    st.divider()
    render_technical(res, run)
    if navigate:
        st.markdown("**" + tr("Siguiente paso") + "**")
        c1, c2, c3 = st.columns(3)
        with c1:
            if st.button("🗂️ " + tr("Ir a Mis análisis"), width="stretch",
                         key="res_go_runs"):
                navigate("runs")
        with c2:
            if st.button("🦠 " + tr("Abrir Mi genoma"), width="stretch",
                         key="res_go_resumen"):
                navigate("resumen")
        with c3:
            if st.button("🩺 " + tr("Ver capas omitidas / instalar"), width="stretch",
                         key="res_go_status"):
                navigate("status")
    st.caption(tr("Informe completo descargable en el nivel técnico · "
                  "manifiesto en Mis análisis."))


__all__ = [
    "LIMITS", "NOT_PROVEN", "evidence_groups", "findings", "render_annotation_result",
    "render_evidence", "render_findings", "render_header", "render_technical",
]
