"""Página **Sistema → Usabilidad**: ejecutar y registrar una sesión.

No sustituye al protocolo de `docs/USABILITY_TEST.md`: lo hace operativo. Un
tercero puede abrir esta página, marcar las tareas que el participante
completó, rellenar el SUS y guardar el resultado **en local** (nunca se envía
a ningún servidor). El JSON/CSV queda en `out/usability/` para analizarlo.
"""
from __future__ import annotations

import csv
import io
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

try:  # paquete
    from .i18n import tr
    from . import persona
except ImportError:  # app.py con webapp/ en sys.path
    from i18n import tr  # type: ignore
    import persona  # type: ignore

TITLE = "🧪 Prueba de usabilidad"

#: (id, perfil, tarea)
TASKS: tuple[tuple[str, str, str], ...] = (
    ("E1", "estudiante", "Abrir la demo y decir cuántos genes tiene."),
    ("E2", "estudiante", "Anotar un FASTA y explicar qué NO prueba el resultado."),
    ("E3", "estudiante", "Encontrar la definición de «operón»."),
    ("I1", "investigacion", "Anotar un FASTA y llegar a la evidencia de regulación."),
    ("I2", "investigacion", "Abrir un genoma del catálogo como Mi genoma y comparar dos."),
    ("I3", "investigacion", "Descargar el informe de una corrida y su run.json."),
    ("I4", "investigacion", "Activar el modo experto y encontrar un benchmark."),
)

#: 10 ítems SUS (escala 1 = nada de acuerdo, 5 = muy de acuerdo).
SUS_ITEMS: tuple[str, ...] = (
    "Creo que me gustaría usar esta herramienta con frecuencia.",
    "Encontré la herramienta innecesariamente compleja.",
    "Pensé que la herramienta era fácil de usar.",
    "Creo que necesitaría ayuda técnica para poder usarla.",
    "Encontré las funciones bien integradas.",
    "Pensé que había demasiada inconsistencia.",
    "Imagino que la mayoría aprendería a usarla muy rápido.",
    "La encontré muy incómoda de usar.",
    "Me sentí muy seguro al usarla.",
    "Necesité aprender muchas cosas antes de empezar.",
)


def sus_score(values: Iterable[int]) -> float:
    """Puntúa el SUS (0–100) a partir de 10 respuestas 1–5.

    Ítems impares (1,3,5,…): valor−1; pares: 5−valor; suma ×2,5.
    """
    scores = [max(1, min(5, int(value))) for value in values]
    if len(scores) != len(SUS_ITEMS):
        raise ValueError(f"el SUS necesita {len(SUS_ITEMS)} respuestas")
    total = sum((value - 1) if index % 2 == 0 else (5 - value)
                for index, value in enumerate(scores))
    return round(total * 2.5, 1)


def session_record(*, profile: str, tasks: Iterable[str], sus: Iterable[int],
                   comments: str = "", times: str = "", errors: str = "",
                   version: str = "") -> dict[str, Any]:
    """Construye el registro serializable de una sesión."""
    done = sorted({str(task) for task in tasks})
    return {
        "schema": 1,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "version": str(version or ""),
        "profile": profile if profile in persona.PROFILES else "investigacion",
        "tasks_done": done,
        "tasks_total": [task[0] for task in TASKS],
        "sus": sus_score(sus),
        "sus_raw": [int(value) for value in sus],
        "comments": str(comments or ""),
        "times": str(times or ""),
        "errors": str(errors or ""),
    }


def sessions_root(out_root: str | Path) -> Path:
    return Path(out_root) / "usability"


def save_session(out_root: str | Path, record: dict[str, Any]) -> Path:
    """Guarda la sesión en ``<out_root>/usability/<timestamp>.json``."""
    folder = sessions_root(out_root)
    folder.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    path = folder / f"session_{stamp}.json"
    suffix = 1
    while path.exists():
        path = folder / f"session_{stamp}_{suffix}.json"
        suffix += 1
    path.write_text(json.dumps(record, ensure_ascii=False, indent=2),
                    encoding="utf-8")
    return path


def list_sessions(out_root: str | Path) -> list[dict[str, Any]]:
    folder = sessions_root(out_root)
    if not folder.is_dir():
        return []
    rows: list[dict[str, Any]] = []
    for path in sorted(folder.glob("session_*.json"), reverse=True):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if isinstance(data, dict):
            rows.append(data)
    return rows


def sessions_csv(rows: Iterable[dict[str, Any]]) -> str:
    rows = list(rows)
    buffer = io.StringIO()
    fields = ("created_at", "version", "profile", "tasks_done", "sus",
              "comments", "times", "errors")
    writer = csv.DictWriter(buffer, fieldnames=fields, extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        item = dict(row)
        if isinstance(item.get("tasks_done"), list):
            item["tasks_done"] = ";".join(map(str, item["tasks_done"]))
        writer.writerow(item)
    return buffer.getvalue()


def render(out_root: str | Path, *, navigate: Any = None) -> None:
    """Dibuja la página y guarda sesiones en local."""
    import streamlit as st

    st.markdown(f"## {tr(TITLE)}")
    st.caption(tr(
        "Formulario local para ejecutar el protocolo de usabilidad. Los datos "
        "se guardan solo en tu equipo (`out/usability/`); no se envían a "
        "ningún servidor. El protocolo completo está en docs/USABILITY_TEST.md."))
    links = st.columns(2)
    links[0].markdown("[📘 " + tr("Protocolo de usabilidad") + "]"
                      "(https://github.com/Krim10000/Bacterial-DNA-Annotator/"
                      "blob/main/dna_poc/docs/USABILITY_TEST.md)")
    links[1].caption(tr("Perfil y tareas E1–E3 / I1–I4 del protocolo."))

    profile = st.radio(tr("Perfil del participante"),
                       list(persona.PROFILES),
                       format_func=lambda key: tr(persona.LABELS.get(key, key)),
                       horizontal=True, key="usab_profile")
    done: list[str] = []
    for task_id, task_profile, text in TASKS:
        if task_profile != profile:
            continue
        if st.checkbox(f"{task_id} · {tr(text)}", key=f"usab_task_{task_id}"):
            done.append(task_id)
    st.caption(tr("Marca las tareas completadas (éxito)."))

    st.markdown("### " + tr("Cuestionario SUS (1 = nada de acuerdo, 5 = muy de acuerdo)"))
    values = [st.slider(f"{index + 1}. {tr(text)}", 1, 5, 3,
                        key=f"usab_sus_{index}")
              for index, text in enumerate(SUS_ITEMS)]
    st.caption(tr("Puntuación SUS calculada: {score}/100").format(
        score=sus_score(values)))
    times = st.text_input(tr("Tiempos por tarea (opcional)"),
                          key="usab_times",
                          placeholder=tr("p. ej. E1 40 s; E2 3 min"))
    errors = st.text_input(tr("Errores o bloqueos observados (opcional)"),
                           key="usab_errors")
    comments = st.text_area(tr("Comentarios abiertos"), key="usab_comments")

    if st.button("💾 " + tr("Guardar sesión local"), key="usab_save",
                 type="primary"):
        try:
            from . import __version__ as _version
        except Exception:  # noqa: BLE001
            _version = ""
        record = session_record(profile=profile, tasks=done, sus=values,
                                comments=comments, times=times,
                                errors=errors, version=str(_version))
        path = save_session(out_root, record)
        st.success(tr("Sesión guardada en {path}").format(path=path))
        st.download_button(tr("⬇️ Descargar esta sesión (JSON)"),
                           data=json.dumps(record, ensure_ascii=False,
                                           indent=2),
                           file_name=path.name, mime="application/json",
                           key="usab_download")
        st.session_state["usab_last"] = record

    rows = list_sessions(out_root)
    st.divider()
    st.markdown(f"### {tr('Sesiones registradas en este equipo')} ({len(rows)})")
    if not rows:
        st.caption(tr("Todavía no hay sesiones guardadas."))
        return
    st.dataframe(rows[:50], hide_index=True, width="stretch")
    st.download_button(tr("⬇️ Descargar todas (CSV)"), data=sessions_csv(rows),
                       file_name="usabilidad_sesiones.csv", mime="text/csv",
                       key="usab_csv")


__all__ = ["SUS_ITEMS", "TASKS", "TITLE", "list_sessions", "render",
           "save_session", "session_record", "sessions_csv", "sessions_root",
           "sus_score"]
