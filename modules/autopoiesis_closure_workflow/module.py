"""Flujo automático: autopoiesis → cierre metabólico → recomendaciones.

Pensado para que una persona ocupada pulse **un solo botón**. El flujo:

1. comprueba datos mínimos y ejecuta las auditorías que falten
   (``metabolic_completeness_audit`` y ``autopoiesis_audit``);
2. ejecuta ``metabolic_closure_cycle`` con etapa 1 y, si ESMFold local está
   instalado y se permite, etapa 2 de plegado/caracterización;
3. vuelve a leer el estado de autopoiesis y genera un informe único con la
   red, los vacíos, las candidatas y las recomendaciones.

Nunca declara una ruta cerrada: el resultado es una lista de hipótesis y
prioridades de validación. Si falta el backend de plegado o una auditoría
opcional, el flujo continúa y lo declara.
"""
from __future__ import annotations

import csv
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "autopoiesis_closure_workflow"
VERSION = "0.1.0"
OUTPUT_SUMMARY = "workflow_summary.json"
OUTPUT_REPORT = "autopoiesis_closure_report.md"
OUTPUT_STATE = "state.json"

AUDIT_MODULE = "metabolic_completeness_audit"
AUTOPOIESIS_MODULE = "autopoiesis_audit"
CLOSURE_MODULE = "metabolic_closure_cycle"

OPTION_DEFAULTS: dict[str, Any] = {
    "auto_audit": True,
    "auto_network": True,
    "auto_fold": True,
    "analyze_pockets": True,
    "max_minutes": 30,
    "max_folds": 20,
    "fold_rounds": 2,
    "include_environment": True,
    "include_regulatory_cycles": True,
    "force_audits": False,
    "resume": True,
}


def _strict_bool(key: str, value: Any) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)) and value in (0, 1):
        return bool(value)
    if isinstance(value, str):
        text = value.strip().casefold()
        if text in {"true", "1", "yes", "si", "sí"}:
            return True
        if text in {"false", "0", "no"}:
            return False
    raise ValueError(f"{key} debe ser booleano (true/false)")


def _read_options(config: Mapping[str, Any] | None) -> dict[str, Any]:
    raw = dict(config or {})
    unknown = sorted(set(raw) - set(OPTION_DEFAULTS))
    if unknown:
        raise ValueError(f"opciones desconocidas: {unknown}")
    cfg = dict(OPTION_DEFAULTS)
    for key, default in OPTION_DEFAULTS.items():
        if key not in raw or raw[key] is None:
            continue
        if isinstance(default, bool):
            cfg[key] = _strict_bool(key, raw[key])
        elif isinstance(default, int):
            try:
                cfg[key] = int(raw[key])
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{key} debe ser un entero") from exc
        else:
            cfg[key] = raw[key]
    if not 0 <= cfg["max_minutes"] <= 1440:
        raise ValueError("max_minutes debe estar entre 0 y 1440")
    if not 0 <= cfg["max_folds"] <= 500:
        raise ValueError("max_folds debe estar entre 0 y 500")
    if not 0 <= cfg["fold_rounds"] <= 5:
        raise ValueError("fold_rounds debe estar entre 0 y 5")
    return cfg


def _safe_genome(genome: str) -> str:
    value = str(genome or "").strip()
    if not value or len(value) > 128 or "/" in value or "\\" in value \
            or value in {".", ".."}:
        raise ValueError(f"genoma inválido: {genome!r}")
    return value


def _read_json(path: Path) -> dict[str, Any]:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
        return payload if isinstance(payload, dict) else {}
    except (OSError, ValueError):
        return {}


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    try:
        with path.open(encoding="utf-8", errors="replace", newline="") as fh:
            return [{str(k or ""): str(v or "") for k, v in row.items()}
                    for row in csv.DictReader(fh, delimiter="\t")]
    except (OSError, csv.Error):
        return []


def _path(out_root: Path, module_id: str, genome: str, name: str) -> Path:
    return out_root / module_id / genome / name


def _fallback_path(data_root: Path, module_id: str, genome: str,
                   name: str) -> Path:
    return data_root.parent / "out" / module_id / genome / name


def _input_path(data_root: Path, out_root: Path, module_id: str,
                genome: str, name: str) -> Path | None:
    for path in (_path(out_root, module_id, genome, name),
                 _fallback_path(data_root, module_id, genome, name)):
        if path.is_file():
            return path
    return None


def _read_status(path: Path) -> str:
    if not path.exists():
        return "missing"
    try:
        if path.stat().st_size <= 0:
            return "missing"
    except OSError:
        return "missing"
    return "ok"


# ---------------------------------------------------------------------------
# Backends y ejecución de módulos
# ---------------------------------------------------------------------------
def _fold_available() -> tuple[bool, str]:
    """Estado del backend ESMFold local; nunca lanza."""
    try:
        from webapp import folding_everywhere as FE

        state = FE.install_state()
        if state.available:
            return True, "ESMFold local disponible"
        return False, "ESMFold local no instalado: " + ", ".join(state.missing)
    except Exception as exc:  # noqa: BLE001
        return False, f"no se pudo comprobar ESMFold local: {exc}"


def _run_module(module_id: str, data_root: Path, out_root: Path,
                config: Mapping[str, Any], genome: str,
                log: Any) -> ModuleResult:
    """Ejecuta un módulo del registro sin acoplar el flujo a su API interna."""
    from modules import get

    module = get(module_id)
    if module is None:
        raise RuntimeError(f"módulo no disponible: {module_id}")
    cfg = module.config(dict(config))
    ctx = RunContext(Path(data_root), Path(out_root), cfg, log=log)
    return module.run(ctx, genome)


def _phase(name: str) -> dict[str, Any]:
    return {"name": name, "status": "pending", "elapsed": 0.0, "detail": ""}


def _finish_phase(phase: dict[str, Any], status: str, elapsed: float,
                  detail: str = "") -> None:
    phase["status"] = status
    phase["elapsed"] = round(elapsed, 2)
    phase["detail"] = detail


# ---------------------------------------------------------------------------
# Preflight y etapas
# ---------------------------------------------------------------------------
def _preflight(data_root: Path) -> list[str]:
    missing = []
    if not (data_root / "kegg" / "pathway_reactions.tsv").is_file():
        missing.append("data/kegg/pathway_reactions.tsv")
    return missing


def _ensure_network(data_root: Path, out_root: Path, genome: str,
                    cfg: Mapping[str, Any], log: Any
                    ) -> tuple[dict[str, Any], list[str]]:
    """Construye la red reacción→metabolito si falta y hay genes anotados.

    La auditoría metabólica necesita
    ``out/metabolic_edges/<genoma>/reaction_metabolite.tsv``. Un genoma del
    catálogo puede tener ``genes.tsv`` y aun así no tener esa tabla; el flujo
    la construye automáticamente con ``metabolic_edges`` (sin DIAMOND), en vez
    de fallar pidiendo al usuario que la ejecute a mano.
    """
    import time

    phase = _phase("metabolic_edges")
    warnings: list[str] = []
    edges = _path(out_root, "metabolic_edges", genome,
                  "reaction_metabolite.tsv")
    if edges.is_file():
        _finish_phase(phase, "cached", 0.0, str(edges))
        return phase, warnings
    fallback = _fallback_path(data_root, "metabolic_edges", genome,
                              "reaction_metabolite.tsv")
    if fallback.is_file():
        _finish_phase(phase, "cached", 0.0, str(fallback))
        return phase, warnings
    if not bool(cfg.get("auto_network", True)):
        _finish_phase(phase, "error", 0.0,
                      "auto_network=false y falta reaction_metabolite.tsv")
        return phase, [
            "Falta out/metabolic_edges/<genoma>/reaction_metabolite.tsv y "
            "auto_network=false. Ejecuta el módulo metabolic_edges."]
    genes = Path(data_root) / "regulation" / genome / "genes.tsv"
    if not genes.is_file():
        _finish_phase(phase, "error", 0.0,
                      "falta data/regulation/<genoma>/genes.tsv")
        return phase, [
            "No se puede construir la red metabólica: falta "
            f"data/regulation/{genome}/genes.tsv. Anota el genoma primero."]
    started = time.time()
    try:
        result = _run_module("metabolic_edges", data_root, out_root,
                             {"mode": "species"}, genome, log)
        if not result.ok:
            raise RuntimeError(result.error or "metabolic_edges falló")
        _finish_phase(phase, "ok", time.time() - started,
                      f"{result.elapsed}s")
        warnings.extend(str(item) for item in (result.warnings or []))
    except Exception as exc:  # noqa: BLE001
        _finish_phase(phase, "error", time.time() - started, str(exc))
        warnings.append(
            "No se pudo construir la red metabólica automáticamente: "
            f"{exc}. Ejecuta el módulo metabolic_edges y reintenta.")
        return phase, warnings
    if not edges.is_file():
        _finish_phase(phase, "error", time.time() - started,
                      "la red no generó reaction_metabolite.tsv")
        warnings.append("metabolic_edges no escribió reaction_metabolite.tsv.")
        return phase, warnings
    # Una red con 0 aristas no permite auditar con sentido: no se inventan
    # reacciones. El flujo se detiene aquí con un mensaje accionable.
    summary = _read_json(edges.parent / "summary.json")
    counts = summary.get("counts") if isinstance(summary, dict) else {}
    n_rows = 0
    try:
        n_rows = int((counts or {}).get("n_rows", 0) or 0)
    except (TypeError, ValueError):
        n_rows = 0
    if n_rows <= 0:
        _finish_phase(phase, "empty", time.time() - started,
                      "red construida con 0 aristas; Rhea no cubrió EC/acc")
        warnings.append(
            "La red metabólica quedó vacía: el genoma no tiene EC/acciones "
            "con reacción Rhea. No se inventan aristas; revisa la anotación "
            "funcional del genoma o usa un genoma anotado del catálogo.")
    return phase, warnings


def _run_audits(data_root: Path, out_root: Path, genome: str,
                cfg: Mapping[str, Any], log: Any) -> tuple[list[dict[str, Any]],
                                                           list[str]]:
    import time

    phases: list[dict[str, Any]] = []
    warnings: list[str] = []
    force = bool(cfg.get("force_audits"))
    auto = bool(cfg.get("auto_audit", True))

    phase = _phase(AUDIT_MODULE)
    audit_file = _input_path(data_root, out_root, AUDIT_MODULE, genome,
                             "pathway_completeness.tsv")
    if not auto:
        _finish_phase(phase, "skipped", 0.0, "auto_audit=false")
        log("⏭️ [2/5] Auditoría metabólica: omitida (auto_audit=false)")
        phases.append(phase)
        if audit_file is None:
            warnings.append(
                "No existe la auditoría metabólica y auto_audit=false; "
                "el cierre no puede ejecutarse.")
            return phases, warnings
    elif audit_file is not None and not force:
        _finish_phase(phase, "cached", 0.0, str(audit_file))
        log("✅ [2/5] Auditoría metabólica: reutilizada")
        phases.append(phase)
    else:
        started = time.time()
        log("🧩 [2/5] Auditoría de completitud metabólica: ejecutando…")
        try:
            result = _run_module(
                AUDIT_MODULE, data_root, out_root,
                {"max_missing_steps": 100000,
                 "max_candidates_per_step": 10}, genome, log)
            if not result.ok:
                raise RuntimeError(result.error or "auditoría falló")
            _finish_phase(phase, "ok", time.time() - started,
                          f"{result.elapsed}s")
            log("✅ [2/5] Auditoría metabólica terminada")
        except Exception as exc:  # noqa: BLE001
            _finish_phase(phase, "error", time.time() - started, str(exc))
            warnings.append(f"Auditoría metabólica falló: {exc}")
            audit_file = _input_path(data_root, out_root, AUDIT_MODULE, genome,
                                     "pathway_completeness.tsv")
            if audit_file is None:
                phases.append(phase)
                return phases, warnings
        phases.append(phase)

    phase = _phase(AUTOPOIESIS_MODULE)
    auto_file = _input_path(data_root, out_root, AUTOPOIESIS_MODULE, genome,
                            "autopoiesis_summary.tsv")
    if not auto:
        _finish_phase(phase, "skipped", 0.0, "auto_audit=false")
        log("⏭️ [3/5] Autopoiesis: omitida (auto_audit=false)")
    elif auto_file is not None and not force:
        _finish_phase(phase, "cached", 0.0, str(auto_file))
        log("✅ [3/5] Autopoiesis: reutilizada")
    else:
        started = time.time()
        log("🦠 [3/5] Auditoría de autopoiesis: ejecutando…")
        try:
            result = _run_module(AUTOPOIESIS_MODULE, data_root, out_root, {},
                                 genome, log)
            if not result.ok:
                raise RuntimeError(result.error or "auditoría falló")
            _finish_phase(phase, "ok", time.time() - started,
                          f"{result.elapsed}s")
            log("✅ [3/5] Autopoiesis terminada")
        except Exception as exc:  # noqa: BLE001
            _finish_phase(phase, "error", time.time() - started, str(exc))
            warnings.append(f"Auditoría de autopoiesis no disponible: {exc}")
    phases.append(phase)
    return phases, warnings


def _closure_config(cfg: Mapping[str, Any]) -> dict[str, Any]:
    fold_ok, fold_reason = _fold_available()
    use_fold = bool(cfg.get("auto_fold", True)) and fold_ok
    return {
        "allow_fold": use_fold,
        "analyze_pockets": bool(cfg.get("analyze_pockets", True)),
        "max_fold": int(cfg.get("max_folds") or 0),
        "fold_rounds": int(cfg.get("fold_rounds") or 0),
        "include_environment": bool(cfg.get("include_environment", True)),
        "max_gaps": 100000,
        "max_report_recommendations": 60,
        "use_reference_lengths": True,
        "include_autopoiesis": True,
        "_fold_available": fold_ok,
        "_fold_reason": fold_reason,
    }


def _run_closure(data_root: Path, out_root: Path, genome: str,
                 cfg: Mapping[str, Any], phase: dict[str, Any],
                 log: Any) -> tuple[ModuleResult | None, list[str]]:
    import time

    warnings: list[str] = []
    closure_cfg = _closure_config(cfg)
    fold_ok = bool(closure_cfg.pop("_fold_available", False))
    fold_reason = str(closure_cfg.pop("_fold_reason", ""))
    if not fold_ok:
        warnings.append(
            "Etapa 2 no ejecutada: " + fold_reason + ". El flujo sigue con "
            "las etapas 1 y 3.")
    started = time.time()
    try:
        result = _run_module(CLOSURE_MODULE, data_root, out_root, closure_cfg,
                             genome, log)
    except Exception as exc:  # noqa: BLE001
        _finish_phase(phase, "error", time.time() - started, str(exc))
        return None, warnings + [f"Ciclo de cierre falló: {exc}"]
    if not result.ok:
        _finish_phase(phase, "error", time.time() - started,
                      result.error or "ciclo de cierre falló")
        return None, warnings + [f"Ciclo de cierre falló: {result.error}"]
    folded = int(result.metrics.get("n_stage2_folded") or 0)
    warnings.extend(str(item) for item in (result.warnings or []))
    _finish_phase(phase, "ok", time.time() - started,
                  f"{result.elapsed}s · pliegues={folded}")
    return result, warnings


# ---------------------------------------------------------------------------
# Informe y salidas
# ---------------------------------------------------------------------------
def _load_recommendations(data_root: Path, out_root: Path,
                          genome: str) -> list[dict[str, str]]:
    path = _input_path(data_root, out_root, CLOSURE_MODULE, genome,
                       "closure_recommendations.tsv")
    return _read_tsv(path) if path is not None else []


def _load_autopoiesis(data_root: Path, out_root: Path,
                      genome: str) -> list[dict[str, str]]:
    path = _input_path(data_root, out_root, AUTOPOIESIS_MODULE, genome,
                       "autopoiesis_summary.tsv")
    return _read_tsv(path) if path is not None else []


def _run_regulatory_cycles(data_root: Path, out_root: Path, genome: str,
                           log: Any) -> tuple[dict[str, Any],
                                               dict[str, Any],
                                               list[dict[str, str]],
                                               list[str]]:
    """Recalcula ciclos regulatorios y compara con la salida anterior.

    Devuelve (fase, resumen, filas nuevas, avisos). Un ciclo topológico no es
    un lazo demostrado; el resumen conserva esa etiqueta.
    """
    import time

    phase = _phase("regulatory_cycles")
    warnings: list[str] = []
    cycles_path = _path(out_root, "regulatory_cycles", genome, "cycles.tsv")
    baseline = _read_tsv(cycles_path) if cycles_path.is_file() else []
    baseline_available = cycles_path.is_file()
    started = time.time()
    try:
        result = _run_module("regulatory_cycles", data_root, out_root, {},
                             genome, log)
        if not result.ok:
            raise RuntimeError(result.error or "regulatory_cycles falló")
    except Exception as exc:  # noqa: BLE001
        _finish_phase(phase, "error", time.time() - started, str(exc))
        return phase, {"executed": False, "error": str(exc)}, [], [
            f"Ciclos regulatorios no disponibles: {exc}"]
    rows = _read_tsv(cycles_path)
    before = {row.get("cycle_id", ""): row for row in baseline
              if row.get("cycle_id")}
    after = {row.get("cycle_id", ""): row for row in rows
             if row.get("cycle_id")}
    new_ids = sorted(set(after) - set(before))
    removed_ids = sorted(set(before) - set(after))
    changed = sum(1 for key in set(before) & set(after)
                  if before[key] != after[key])
    new_rows = [after[key] for key in new_ids]
    # Archivo de trabajo para la GUI y el informe.
    out_dir = out_root / MODULE_ID / genome
    out_dir.mkdir(parents=True, exist_ok=True)
    new_path = out_dir / "new_regulatory_cycles.tsv"
    columns = sorted({key for row in new_rows for key in row}) or [
        "cycle_id", "cycle_type", "tf", "operon", "enzyme", "metabolite",
        "n_edges", "missing", "claim_level", "status"]
    with new_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(new_rows)
    summary = {
        "executed": True,
        "baseline_available": baseline_available,
        "n_before": len(before),
        "n_after": len(after),
        "n_new": len(new_ids),
        "n_removed": len(removed_ids),
        "n_changed": changed,
        "new_cycle_ids": new_ids[:100],
        "by_type": dict(sorted(__import__("collections").Counter(
            row.get("cycle_type", "") for row in new_rows).items())),
        "output": str(new_path),
        "warnings": [str(item) for item in (result.warnings or [])],
    }
    warnings.extend(str(item) for item in (result.warnings or []))
    _finish_phase(phase, "ok", time.time() - started,
                  f"{len(after)} ciclos · nuevos={len(new_ids)}")
    return phase, summary, new_rows, warnings


def _report(genome: str, phases: Sequence[Mapping[str, Any]],
            closure_summary: Mapping[str, Any],
            autopoiesis: Sequence[Mapping[str, str]],
            recommendations: Sequence[Mapping[str, str]],
            regulatory: Mapping[str, Any],
            warnings: Sequence[str], cfg: Mapping[str, Any],
            elapsed: float) -> str:
    network = closure_summary.get("network") or {}
    stage2 = closure_summary.get("stage2") or {}
    stage3 = closure_summary.get("stage3") or {}
    lines = [
        f"# Autopoiesis y cierre metabólico — `{genome}`",
        "",
        "> Flujo automático: auditorías → vacíos y candidatas → plegado "
        "opt-in → recomendaciones. **No declara un cierre experimental.**",
        "",
        "## 1. Qué se ejecutó",
        "",
        "| etapa | estado | tiempo | detalle |",
        "|---|---|---:|---|",
    ]
    for phase in phases:
        lines.append(
            f"| {phase.get('name', '')} | {phase.get('status', '')} | "
            f"{phase.get('elapsed', 0)} s | {phase.get('detail', '')} |")
    lines += [
        "",
        "Tiempo total del flujo: **%.1f s**." % elapsed,
        "",
        "## 2. Red y vacíos",
        "",
        f"Pasos auditados: **{network.get('n_steps', 0)}**. "
        f"Explicados sin una proteína nueva (medio, transporte, anotación): "
        f"**{network.get('explained_without_new_protein', 0)}**. "
        f"Vacíos que apuntan a proteína: "
        f"**{network.get('protein_gaps', 0)}**.",
        "",
        "| tipo | n |",
        "|---|---:|",
    ]
    for kind, count in sorted((network.get("counts_by_kind") or {}).items()):
        lines.append(f"| `{kind}` | {count} |")
    lines += [
        "",
        "Los pasos de medio/transporte no son enzimas ausentes: son "
        "dependencias del entorno. `missing_enzyme` significa «sin evidencia "
        "en la red anotada», no ausencia demostrada.",
        "",
        "## 3. Autopoiesis",
        "",
    ]
    if autopoiesis:
        lines += ["| subsistema | estado | componentes ausentes |",
                  "|---|---|---:|"]
        for row in autopoiesis[:8]:
            lines.append(f"| {row.get('subsystem', '')} | "
                         f"{row.get('status', '')} | "
                         f"{row.get('n_missing', '')} |")
    else:
        lines.append("Sin resumen de autopoiesis disponible en esta corrida.")
    lines += [
        "",
        "La autopoiesis se audita por subsistema y depende del medio declarado; "
        "no es un veredicto global del organismo.",
        "",
        "## 4. Etapa 2 (plegado local)",
        "",
    ]
    if stage2.get("executed"):
        lines.append("Rondas ejecutadas:")
        lines.append("")
        lines.append("| ronda | seleccionadas | plegadas |")
        lines.append("|---:|---:|---:|")
        for item in stage2.get("rounds") or []:
            lines.append(f"| {item.get('round')} | {item.get('n_selected')} | "
                         f"{item.get('n_folded')} |")
        lines.append("")
        lines.append("Plegar y caracterizar no demuestra catálisis ni cierra "
                     "una ruta.")
    elif not stage2.get("allow_fold", False):
        lines.append("No se ejecutó: el plegado local está desactivado "
                     "(`auto_fold=false`). El flujo continúa con "
                     "recomendaciones externas/experimentales.")
    elif not stage2.get("fold_available", True):
        lines.append("No se ejecutó: ESMFold local no está disponible"
                     + (": " + str(stage2.get("fold_reason"))
                        if stage2.get("fold_reason") else "")
                     + ". El flujo continúa con recomendaciones externas/"
                       "experimentales.")
    else:
        lines.append("No se ejecutó: ESMFold local estaba disponible y "
                     "activado, pero no había candidatas con secuencia y "
                     "longitud válidas sin analizar (candidatas mapeadas: "
                     f"{stage2.get('n_selected', 0)} seleccionadas). El flujo "
                     "continúa con recomendaciones externas/experimentales.")
    lines += [
        "",
        "## 5. Prioridades de la etapa 3",
        "",
        f"Recomendaciones generadas: **{stage3.get('n_recommendations', 0)}** "
        f"(no plegables localmente: {stage3.get('n_not_foldable', 0)}).",
        "",
        "| ruta | paso | EC | candidata | longitud | sospecha | recomendación |",
        "|---|---|---|---|---:|---|---|",
    ]
    for row in recommendations[:20]:
        recommendation = str(row.get("recommendation") or "")
        if len(recommendation) > 140:
            recommendation = recommendation[:137] + "…"
        lines.append(
            f"| {row.get('pathway_id', '')} | {row.get('step', '')} | "
            f"{row.get('ec') or '—'} | "
            f"{('`' + row.get('candidate_protein', '') + '`') if row.get('candidate_protein') else '—'} | "
            f"{row.get('candidate_length') or '—'} | "
            f"{row.get('suspicion', '')} | {recommendation} |")
    if len(recommendations) > 20:
        lines.append("")
        lines.append(f"… y {len(recommendations) - 20} más en "
                     "`closure_recommendations.tsv`.")
    lines += [
        "",
        "## 6. Ciclos regulatorios (hipótesis topológicas)",
        "",
    ]
    if regulatory.get("executed"):
        lines.append(
            f"Se recalcularon **{regulatory.get('n_after', 0)}** ciclos "
            f"topológicos. Nuevos respecto a la corrida anterior: "
            f"**{regulatory.get('n_new', 0)}**; cambiados: "
            f"**{regulatory.get('n_changed', 0)}**.")
        lines.append("")
        lines.append("Un ciclo topológico **no es un lazo demostrado**. "
                     "Las candidatas plegadas no se incorporan como aristas "
                     "de la red; esta sección solo refleja la red actual.")
        if not regulatory.get("baseline_available"):
            lines.append("")
            lines.append("No había una corrida anterior de ciclos: se "
                         "muestran los ciclos detectados, no una comparación.")
        for row in (regulatory.get("new_rows") or [])[:10]:
            lines.append("")
            lines.append(
                f"- **{row.get('cycle_type', '')}** · TF "
                f"`{row.get('tf', '—')}` · operón "
                f"`{row.get('operon', '—')}` · enzima "
                f"`{row.get('enzyme', '—')}` · estado "
                f"`{row.get('status', '')}`")
    else:
        lines.append("No se recalcularon ciclos en esta corrida.")
    lines += [
        "",
        "## 7. Límites",
        "",
        "- Una candidata es una prioridad de validación, no una función.",
        "- Plegar no demuestra catálisis.",
        "- `unknown` no se convierte en `missing_enzyme`.",
        "- Los pasos del medio/transporte dependen del entorno declarado.",
        "- No se modifica la red ni se anotan enzimas automáticamente.",
    ]
    if warnings:
        lines += ["", "## Avisos", ""] + [f"- {warning}" for warning in warnings]
    lines += ["", "---", "",
              "_Informe generado por `autopoiesis_closure_workflow`._"]
    return "\n".join(lines) + "\n"


def _run(ctx: RunContext, inputs: Any = None) -> ModuleResult:
    import time

    started = time.time()
    genome = _safe_genome(inputs if inputs is not None else "")
    try:
        cfg = _read_options(ctx.config)
    except ValueError as exc:
        return ModuleResult(module=MODULE_ID, ok=False,
                            error=f"Opciones no válidas: {exc}")
    data_root = Path(ctx.data_root)
    out_root = Path(ctx.out_root)
    log = ctx.log or (lambda _message: None)
    warnings: list[str] = []
    missing = _preflight(data_root)
    if missing:
        return ModuleResult(
            module=MODULE_ID, ok=False,
            error=("Faltan datos mínimos para el flujo: "
                   + ", ".join(missing)
                   + ". Descárgalos desde Sistema → Estado o ejecuta "
                     "install.sh --with-data."))
    log(f"🔗 [1/5] Red metabólica: comprobando o construyendo…")
    network_phase, network_warnings = _ensure_network(
        data_root, out_root, genome, cfg, log)
    log(f"✅ [1/5] Red metabólica: {network_phase.get('status')}")
    phases: list[dict[str, Any]] = [network_phase]
    warnings.extend(network_warnings)
    if network_phase.get("status") in {"error", "empty"} and _input_path(
            data_root, out_root, AUDIT_MODULE, genome,
            "pathway_completeness.tsv") is None:
        return ModuleResult(
            module=MODULE_ID, ok=False,
            error=("No se pudo preparar una red metabólica utilizable: "
                   + str(network_phase.get("detail") or "")
                   + ". No se inventan reacciones; revisa la anotación "
                     "funcional del genoma (EC/UniProt) o usa un genoma "
                     "anotado del catálogo."),
            warnings=warnings, metrics={"phases": phases})
    log(f"🧩 [2/5] Auditoría metabólica y autopoiesis…")
    audit_phases, audit_warnings = _run_audits(
        data_root, out_root, genome, cfg, log)
    phases.extend(audit_phases)
    warnings.extend(audit_warnings)
    audit_ok = _input_path(data_root, out_root, AUDIT_MODULE, genome,
                           "pathway_completeness.tsv") is not None
    if not audit_ok:
        return ModuleResult(
            module=MODULE_ID, ok=False,
            error=("La auditoría metabólica no está disponible y no se pudo "
                   "generar. Revisa datos/regla de red o ejecuta "
                   "metabolic_completeness_audit."),
            warnings=warnings)
    log("🔄 [4/5] Ciclo de cierre: vacíos, candidatas y recomendaciones…")
    closure_phase = _phase(CLOSURE_MODULE)
    closure_result, closure_warnings = _run_closure(
        data_root, out_root, genome, cfg, closure_phase, log)
    phases.append(closure_phase)
    warnings.extend(closure_warnings)
    if closure_result is None:
        return ModuleResult(module=MODULE_ID, ok=False,
                            error="El ciclo de cierre no pudo ejecutarse.",
                            warnings=warnings,
                            metrics={"phases": phases})
    closure_summary = _read_json(
        _path(out_root, CLOSURE_MODULE, genome, "summary.json")
        if _path(out_root, CLOSURE_MODULE, genome, "summary.json").is_file()
        else _fallback_path(data_root, CLOSURE_MODULE, genome, "summary.json"))
    regulatory: dict[str, Any] = {"executed": False}
    new_regulatory: list[dict[str, str]] = []
    new_regulatory_path: Path | None = None
    if cfg.get("include_regulatory_cycles", True):
        log("🔗 [5/5] Ciclos regulatorios: recalculando y comparando…")
        reg_phase, regulatory, new_regulatory, reg_warnings = \
            _run_regulatory_cycles(data_root, out_root, genome, log)
        phases.append(reg_phase)
        warnings.extend(reg_warnings)
        if regulatory.get("output"):
            new_regulatory_path = Path(str(regulatory["output"]))
    else:
        log("⏭️ [5/5] Ciclos regulatorios: omitidos")
        regulatory = {"executed": False, "skipped": True}
    autopoiesis = _load_autopoiesis(data_root, out_root, genome)
    recommendations = _load_recommendations(data_root, out_root, genome)
    if float(cfg.get("max_minutes") or 0) > 0 and \
            (time.time() - started) > int(cfg["max_minutes"]) * 60:
        warnings.append(
            f"Se superó el presupuesto orientativo de {cfg['max_minutes']} "
            "min; el resultado es parcial y se puede reanudar en otra corrida.")
    elapsed = time.time() - started
    regulatory_report = dict(regulatory)
    regulatory_report["new_rows"] = new_regulatory
    report = _report(genome, phases, closure_summary, autopoiesis,
                     recommendations, regulatory_report, warnings, cfg, elapsed)
    state = {
        "schema": 1,
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "updated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "options": cfg,
        "phases": phases,
        "regulatory_cycles": regulatory,
        "closure_outputs": {
            "gaps": str(_path(out_root, CLOSURE_MODULE, genome,
                              "closure_gaps.tsv")),
            "candidates": str(_path(out_root, CLOSURE_MODULE, genome,
                                    "closure_candidates.tsv")),
            "recommendations": str(_path(out_root, CLOSURE_MODULE, genome,
                                         "closure_recommendations.tsv")),
            "summary": str(_path(out_root, CLOSURE_MODULE, genome,
                                 "summary.json")),
        },
    }
    summary = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "elapsed_seconds": round(elapsed, 1),
        "phases": phases,
        "network": closure_summary.get("network") or {},
        "stage2": closure_summary.get("stage2") or {},
        "stage3": closure_summary.get("stage3") or {},
        "regulatory_cycles": regulatory,
        "autopoiesis": [
            {key: row.get(key, "") for key in
             ("subsystem", "status", "n_present", "n_missing")}
            for row in autopoiesis
        ],
        "metrics": closure_result.metrics,
        "config": cfg,
        "warnings": warnings,
        "limits": [
            "no es un cierre experimental",
            "candidata = prioridad de validación",
            "plegar no demuestra catálisis",
            "no se modifica la red automáticamente",
        ],
    }
    out_dir = out_root / MODULE_ID / genome
    outputs = {
        "summary": out_dir / OUTPUT_SUMMARY,
        "report": out_dir / OUTPUT_REPORT,
        "state": out_dir / OUTPUT_STATE,
        "recommendations": closure_result.outputs.get(
            "recommendations", _path(out_root, CLOSURE_MODULE, genome,
                                     "closure_recommendations.tsv")),
        "candidates": closure_result.outputs.get(
            "candidates", _path(out_root, CLOSURE_MODULE, genome,
                                "closure_candidates.tsv")),
        "fold_changes": closure_result.outputs.get(
            "fold_changes", _path(out_root, CLOSURE_MODULE, genome,
                                  "closure_fold_changes.tsv")),
    }
    auto_subsystems = _input_path(
        data_root, out_root, AUTOPOIESIS_MODULE, genome,
        "autopoiesis_subsystems.tsv")
    auto_summary = _input_path(
        data_root, out_root, AUTOPOIESIS_MODULE, genome,
        "autopoiesis_summary.tsv")
    if auto_subsystems is not None:
        outputs["autopoiesis_subsystems"] = auto_subsystems
    if auto_summary is not None:
        outputs["autopoiesis_summary"] = auto_summary
    if new_regulatory_path is not None:
        outputs["new_regulatory_cycles"] = new_regulatory_path
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs["summary"].write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    outputs["state"].write_text(
        json.dumps(state, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    outputs["report"].write_text(report, encoding="utf-8")
    metrics = {
        "n_steps": int((closure_summary.get("network") or {}).get(
            "n_steps", 0) or 0),
        "n_explained_without_new_protein": int(
            (closure_summary.get("network") or {}).get(
                "explained_without_new_protein", 0) or 0),
        "n_protein_gaps": int((closure_summary.get("network") or {}).get(
            "protein_gaps", 0) or 0),
        "n_candidates": int(closure_result.metrics.get("n_candidates", 0) or 0),
        "n_folded": int(closure_result.metrics.get("n_stage2_folded", 0) or 0),
        "n_pockets": int(closure_result.metrics.get("n_pockets", 0) or 0),
        "n_recommendations": len(recommendations),
        "n_cycles": int(regulatory.get("n_after", 0) or 0),
        "n_new_cycles": int(regulatory.get("n_new", 0) or 0),
        "n_changed_cycles": int(regulatory.get("n_changed", 0) or 0),
        "cycles_baseline_available": bool(
            regulatory.get("baseline_available", False)),
        "elapsed_seconds": round(elapsed, 1),
    }
    return ModuleResult(
        module=MODULE_ID, ok=True, outputs=outputs, metrics=metrics,
        warnings=warnings,
    )


def _selftest() -> str:
    if len(OPTION_DEFAULTS) != 11:
        raise AssertionError("opciones del flujo incompletas")
    return "OK: flujo automático autopoiesis→cierre→recomendaciones"


def _status(data_root: Path) -> ModuleStatus:
    missing = []
    if not (Path(data_root) / "kegg" / "pathway_reactions.tsv").is_file():
        missing.append("data/kegg/pathway_reactions.tsv")
    fold_ok, fold_reason = _fold_available()
    return ModuleStatus(
        not missing,
        tuple(f"falta {item}" for item in missing),
        detail={"fold": fold_reason, "fold_available": fold_ok},
    )


def _estimate(config: dict[str, Any] | None = None) -> str:
    cfg = config or OPTION_DEFAULTS
    if cfg.get("auto_fold"):
        return (f"auditorías + cierre; plegado automático si ESMFold está "
                f"instalado (máx. {cfg.get('max_folds')} pliegues, "
                f"{cfg.get('fold_rounds')} rondas)")
    return "auditorías + cierre sin plegado local"


_run = credit("SRC:kegg", "SRC:rhea", "SRC:uniprot", "SRC:chebi",
              role="red, reacciones, EC y metabolitos")(_run)
_run = credit("SRC:esmfold", "SRC:foldseek", "SRC:pfam", "SRC:diamond",
              role="plegado/caracterización local opt-in")(_run)
_run = credit("SRC:go", "SRC:goa", role="subsistemas de información")(_run)

MODULE = Module(
    id=MODULE_ID,
    name="Autopoiesis y cierre automático",
    summary=("Ejecuta en un solo paso las auditorías, el ciclo de cierre, el "
             "plegado opt-in de candidatas y un informe con prioridades para "
             "revisión; nunca declara un cierre experimental."),
    order=96,
    category="metabolismo",
    scope="species",
    modes=("species",),
    version=VERSION,
    consumes=("pathway_completeness", "missing_enzyme_candidates",
               "autopoiesis_summary"),
    produces=("autopoiesis_closure_summary", "autopoiesis_closure_report",
              "autopoiesis_closure_state"),
    deliverable="autopoiesis_closure_report",
    options=(
        Option("auto_audit", "Ejecutar auditorías automáticamente", "bool",
               True,
               help="Si falta la auditoría metabólica o de autopoiesis, la "
                    "ejecuta antes del cierre."),
        Option("auto_network", "Construir red metabólica si falta", "bool",
               True,
               help="Si falta reaction_metabolite.tsv y hay genes.tsv, "
                    "ejecuta metabolic_edges automáticamente."),
        Option("auto_fold", "Plegar candidatas si ESMFold está disponible",
               "bool", True,
               help="Solo usa el backend local si está instalado; si no, "
                    "continúa sin plegado."),
        Option("analyze_pockets",
               "Predecir bolsillos con P2Rank tras plegar", "bool", True,
               help="Añade P2Rank sobre cada PDB; es barato frente a ESMFold "
                    "pero suma segundos por candidata."),
        Option("max_minutes", "Presupuesto orientativo (min)", "int", 30,
               min=0, max=1440, advanced=True),
        Option("max_folds", "Máximo de pliegues", "int", 20,
               min=0, max=500, advanced=True, depends_on="auto_fold"),
        Option("fold_rounds", "Rondas de plegado", "int", 2,
               min=0, max=5, advanced=True, depends_on="auto_fold"),
        Option("include_environment", "Incluir medio/transporte", "bool", True,
               advanced=True),
        Option("include_regulatory_cycles",
               "Recalcular ciclos regulatorios al final", "bool", True,
               advanced=True,
               help="Compara los ciclos topológicos con la corrida anterior y "
                    "avisa solo de los nuevos; no incorpora candidatas "
                    "plegadas como aristas."),
        Option("force_audits", "Recalcular auditorías aunque existan", "bool",
               False, advanced=True),
        Option("resume", "Reutilizar resultados de una corrida previa", "bool",
               True, advanced=True),
    ),
    docs="docs/AUTOPOIESIS_CLOSURE_WORKFLOW.md",
    input_kind="genome",
    run_label="🦠 Analizar autopoiesis y cerrar brechas",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=_estimate,
)

__all__ = ["MODULE", "MODULE_ID", "VERSION", "_read_options",
           "_fold_available", "_run_audits", "_run_closure"]
