"""Productor: Ejecuta la búsqueda de candidatos de targets existente.

Envoltorio del script existente. No reimplementa el algoritmo.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = Path("scripts/targets/run_all.sh")


def _status(data_root: Path) -> ModuleStatus:
    script = PROJECT_ROOT / SCRIPT
    if not script.exists():
        return ModuleStatus(False, (f"Falta {SCRIPT}.",))
    return ModuleStatus(True, detail={"script": str(script)})


def _status_mode(data_root: Path, mode: str) -> ModuleStatus:
    base = _status(data_root)
    if mode == "catalog":
        return base
    if mode != "species":
        return ModuleStatus(False, (f"Modo no soportado: {mode}",))
    cache = data_root / "metabolism" / "targets" / "target_candidates.tsv"
    import shutil
    pfam = PROJECT_ROOT / ".cache" / "pfam" / "Pfam-A.hmm"
    de_novo = (shutil.which("diamond") is not None
               and shutil.which("hmmsearch") is not None
               and pfam.exists())
    detail = {**base.detail, "cache": cache.exists(), "de_novo": de_novo,
              "pfam": str(pfam)}
    if cache.exists() or de_novo:
        return ModuleStatus(True, detail=detail)
    return ModuleStatus(
        False, ("Sin cache de targets y sin diamond/hmmsearch/Pfam-A.hmm.",),
        detail=detail)


def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("target_map", False, error="Selecciona un genoma.")
    mode = str(ctx.config.get("mode") or "species").strip().lower()
    denovo = False
    cache = ctx.data_root / "metabolism" / "targets" / "target_candidates.tsv"
    if mode == "species":
        if not cache.exists():
            if not bool(ctx.config.get("allow_denovo", True)):
                return ModuleResult(
                    "target_map", False,
                    error=(f"No hay {cache} y allow_denovo=False. Ejecuta el "
                           "productor de catálogo o activa de novo."))
            outdir = ctx.out_root / "target_map" / f"{genome}_work"
            outdir.mkdir(parents=True, exist_ok=True)
            env = dict(__import__("os").environ)
            env.update({"TARGET_DIR": str(outdir), "TARGET_GENOMES": genome})
            script = PROJECT_ROOT / SCRIPT
            try:
                r = subprocess.run(
                    ["bash", str(script)], cwd=str(PROJECT_ROOT), env=env,
                    capture_output=True, text=True,
                    timeout=int(ctx.config.get("timeout", 3600) or 3600))
            except Exception as exc:  # noqa: BLE001
                return ModuleResult("target_map", False, error=str(exc))
            if r.returncode != 0:
                return ModuleResult(
                    "target_map", False,
                    error=(r.stderr or r.stdout or "target pipeline falló")[-1200:])
            cache = outdir / "target_candidates.tsv"
            denovo = True
            if not cache.exists():
                return ModuleResult(
                    "target_map", False,
                    error=f"El pipeline terminó sin {cache}.")
        import csv
        with cache.open(encoding="utf-8", errors="replace", newline="") as fh:
            rows = [r for r in csv.DictReader(fh, delimiter="\t")
                    if r.get("genome", "") == genome]
        if not rows:
            return ModuleResult(
                "target_map", False,
                error=(f"{genome} no está en {cache}; ejecuta el productor "
                       "de catálogo o revisa el genoma."))
        outdir = ctx.out_root / "target_map"
        outdir.mkdir(parents=True, exist_ok=True)
        out = outdir / f"{genome}_target_candidates.tsv"
        with out.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(rows)
        import json
        summary = outdir / f"{genome}_target_map_summary.json"
        summary.write_text(json.dumps({
            "mode": "species", "genome": genome,
            "source": "de_novo_targets" if denovo else "catalog_cache",
            "denovo": denovo,
            "rows": len(rows),
            "targets": sorted({r.get("target_id", "") for r in rows}),
        }, ensure_ascii=False, indent=2), encoding="utf-8")
        ctx.results["target_map"] = [out]
        return ModuleResult(
            "target_map", True, outputs={"targets": out, "summary": summary},
            metrics={"rows": len(rows), "mode": "species"},
            warnings=[("Modo especie de novo: pipeline aislado por genoma."
                       if denovo else
                       "Modo especie: se reutiliza el catálogo; no se "
                       "recalculó el pipeline de targets.")])
    script = PROJECT_ROOT / SCRIPT
    try:
        r = subprocess.run(
            ["bash", str(script)],
            cwd=str(PROJECT_ROOT), capture_output=True, text=True,
            timeout=int(ctx.config.get("timeout", 3600) or 3600),
        )
    except Exception as exc:  # noqa: BLE001
        return ModuleResult("target_map", False, error=str(exc))
    out = ctx.data_root / "metabolism" / "targets" / "target_candidates.tsv"
    if r.returncode != 0:
        return ModuleResult("target_map", False,
                            error=(r.stderr or r.stdout or "script falló")[-1200:])
    if not out.exists():
        return ModuleResult("target_map", False,
                            error=f"El script terminó sin {out}.")
    return ModuleResult(
        "target_map", True, outputs={"source": out},
        metrics={"exists": True},
        warnings=[
            "La lista P1/P2/P3 es curaduría del proyecto, no esencialidad universal.",
            "Es un productor de proyecto: revisa cobertura y procedencia.",
        ],
    )


def _selftest() -> str:
    return f"script existe: {SCRIPT.exists()}"


MODULE = Module(
    id="target_map",
    name="Mapa de targets",
    summary="Ejecuta la búsqueda de candidatos de targets existente.",
    order=91,
    category="metabolismo",
    scope="catalog_species",
    modes=('catalog', 'species'),
    version="1.0.0",
    consumes=('gaps', 'target_catalog'),
    produces=("target_map",),
    options=(
        Option("mode", "Fuente", "select", "species",
               choices=("species", "catalog"),
               help="Especie: cache si existe; si falta, de novo por genoma. Catálogo: productor completo."),
        Option("allow_denovo", "Permitir de novo", "bool", False,
               help="Si no hay cache, ejecuta el pipeline solo para este genoma."),
        Option("timeout", "Timeout (s)", "int", 3600, min=60, max=28800,
               advanced=True),
    ),
    docs="modules/target_map/README.md",
    input_kind="genome",
    run_label="Ejecutar productor",
    deliverable="target_map",
    run_fn=_run,
    status_fn=_status,
    mode_status_fn=_status_mode,
    estimate_fn=lambda cfg: ("~1 s (cache) o minutos (de novo)" if cfg.get("mode") == "species"
                             else "minutos; depende de DB y genoma"),
)
