"""Prior alostérico por bolsillo: PASSer + AlloPred + consenso."""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

PASSER = Path("sigma/structures/pocket_allosteric_prior.tsv")
CROSS = Path("sigma/structures/pocket_catalytic_cross.tsv")
PASSER_SCRIPT = Path("scripts/sigma/118_pocket_allosteric_passer.py")
ALLOPRED_SCRIPT = Path("scripts/sigma/119_pocket_allosteric_allopred.py")
CONSENSUS_SCRIPT = Path("scripts/sigma/120_allosteric_consensus.py")
ALLOPRED = Path("sigma/structures/pocket_allosteric_allopred.tsv")
CONSENSUS = Path("sigma/structures/allosteric_consensus.tsv")


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _rank(value: str) -> int:
    return {"none": 0, "low": 1, "medium": 2, "high": 3}.get(
        (value or "none").strip().lower(), 0)


def _label(passer: str, allopred: str, consensus: str) -> str:
    p, a = _rank(passer), _rank(allopred)
    if p >= 3 and a >= 3 and (consensus or "").lower() == "ok":
        return "allosteric"
    if p >= 2 or a >= 2:
        return "allosteric_candidate"
    if p or a:
        return "weak"
    return "no_data"


def _denovo_allostery(ctx: RunContext, genome: str,
                      max_structures: int) -> tuple[list[dict], list[dict], list[dict]]:
    """PASSer + AlloPred + consenso solo para un genoma.

    Es opt-in y requiere PDBs locales; no inventa resultados si falta una
    estructura o un servicio. Los JSON quedan en ``out_root``.
    """
    root = Path(__file__).resolve().parents[2]
    cross_path = ctx.data_root / CROSS
    if not cross_path.exists():
        raise RuntimeError(f"Falta {cross_path}.")
    with cross_path.open(encoding="utf-8", errors="replace", newline="") as fh:
        cross = [r for r in csv.DictReader(fh, delimiter="\t")
                 if r.get("genome", "") == genome]
    if not cross:
        raise RuntimeError(f"No hay pockets catalíticos para {genome}.")
    pdb_dir = ctx.data_root / "sigma" / "structures" / "pdb"
    missing = [r.get("accession", "") for r in cross
               if r.get("accession") and not (pdb_dir / f"{r['accession']}.pdb").exists()]
    if missing:
        raise RuntimeError(
            f"Faltan PDB para {len(missing)} accesiones de {genome}: "
            f"{', '.join(missing[:3])}...")
    work = ctx.out_root / "pocket_allostery" / f"{genome}_denovo"
    work.mkdir(parents=True, exist_ok=True)
    subset = work / "cross.tsv"
    with subset.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cross[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(cross)
    env = dict(__import__("os").environ)
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    limit = max(1, int(max_structures))
    passer_cmd = [sys.executable, str(root / PASSER_SCRIPT),
                  "--cross", str(subset), "--out", str(work),
                  "--cache", str(work / "passer"), "--jobs", "1",
                  "--limit", str(limit)]
    allopred_cmd = [sys.executable, str(root / ALLOPRED_SCRIPT),
                    "--cross", str(subset), "--out", str(work),
                    "--cache", str(work / "allopred"), "--jobs", "1",
                    "--limit", str(limit)]
    for cmd, label in ((passer_cmd, "PASSer"), (allopred_cmd, "AlloPred")):
        try:
            r = subprocess.run(cmd, cwd=str(root), env=env,
                               capture_output=True, text=True, timeout=7200)
        except Exception as exc:  # noqa: BLE001
            raise RuntimeError(f"{label} falló: {exc}") from exc
        if r.returncode != 0:
            raise RuntimeError((r.stderr or r.stdout or f"{label} falló")[-1200:])
    passer_file = work / "pocket_allosteric_prior.tsv"
    allopred_file = work / "pocket_allosteric_allopred.tsv"
    for f in (passer_file, allopred_file):
        if not f.exists():
            raise RuntimeError(f"{f} no existe tras la ejecución.")
    consensus_cmd = [sys.executable, str(root / CONSENSUS_SCRIPT),
                     "--cross", str(subset), "--passer", str(work / "passer"),
                     "--allopred", str(work / "allopred"), "--out", str(work)]
    try:
        r = subprocess.run(consensus_cmd, cwd=str(root), env=env,
                           capture_output=True, text=True, timeout=1200)
    except Exception as exc:  # noqa: BLE001
        raise RuntimeError(f"consenso falló: {exc}") from exc
    if r.returncode != 0:
        raise RuntimeError((r.stderr or r.stdout or "consenso falló")[-1200:])
    def read(path: Path) -> list[dict]:
        with path.open(encoding="utf-8", errors="replace", newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    return read(passer_file), read(allopred_file), read(work / "allosteric_consensus.tsv")


def _status(data_root: Path) -> ModuleStatus:
    if not (data_root / PASSER).exists():
        return ModuleStatus(False, (
            f"Falta {PASSER}.",
            "Ejecuta el pipeline de alostería (PASSer/AlloPred).",
        ))
    return ModuleStatus(True, detail={"passer": str(data_root / PASSER),
                                      "allopred": (data_root / ALLOPRED).exists()})


def _status_mode(data_root: Path, mode: str) -> ModuleStatus:
    base = _status(data_root)
    if mode == "catalog":
        return base
    if mode != "species":
        return ModuleStatus(False, (f"Modo no soportado: {mode}",))
    root = Path(__file__).resolve().parents[2]
    pdb_dir = data_root / "sigma" / "structures" / "pdb"
    de_novo = all((root / p).exists() for p in
                  (PASSER_SCRIPT, ALLOPRED_SCRIPT, CONSENSUS_SCRIPT)) and pdb_dir.exists()
    detail = {**base.detail, "catalog_cache": base.available,
              "de_novo": de_novo,
              "de_novo_note": ("PASSer/AlloPred/consenso opt-in" if de_novo
                               else "faltan scripts o PDB")}
    return ModuleStatus(base.available or de_novo, base.reasons if not (base.available or de_novo) else (), detail=detail)


@credit("SRC:passer", "SRC:allopred", role="alostería")
@credit("SRC:fpocket", "SRC:p2rank", role="bolsillos")
@credit("SRC:asd", role="sitios alostéricos curados")
def _run(ctx: RunContext, genome: str = "") -> ModuleResult:
    data = ctx.data_root
    mode = str(ctx.config.get("mode") or "catalog").strip().lower()
    passer = _read(data / PASSER)
    if not passer:
        return ModuleResult("pocket_allostery", False, error=f"Falta {PASSER}.")
    if mode == "species":
        if not genome:
            return ModuleResult("pocket_allostery", False,
                                error="Selecciona un genoma para el modo especie.")
        passer = [r for r in passer if r.get("genome", "") == genome]
        if passer:
            denovo_used = False
            allopred = {(r.get("accession", ""), str(r.get("pocket_rank", ""))): r
                        for r in _read(data / ALLOPRED)}
            consensus = {r.get("accession", ""): r for r in _read(data / CONSENSUS)}
        else:
            if not bool(ctx.config.get("allow_denovo", False)):
                return ModuleResult(
                    "pocket_allostery", False,
                    error=(f"No hay PASSer/AlloPred cacheados para {genome} y "
                           "allow_denovo=False."))
            try:
                passer, allopred_rows, consensus_rows = _denovo_allostery(
                    ctx, genome, int(ctx.config.get("max_structures", 25) or 25))
            except Exception as exc:  # noqa: BLE001
                return ModuleResult("pocket_allostery", False, error=str(exc))
            allopred = {(r.get("accession", ""), str(r.get("pocket_rank", ""))): r
                        for r in allopred_rows}
            consensus = {r.get("accession", ""): r for r in consensus_rows}
            denovo_used = True
            passer = [r for r in passer if r.get("genome", "") == genome]
    else:
        denovo_used = False
        allopred = {(r.get("accession", ""), str(r.get("pocket_rank", ""))): r
                    for r in _read(data / ALLOPRED)}
        consensus = {r.get("accession", ""): r for r in _read(data / CONSENSUS)}
    minimum = _rank(str(ctx.config.get("min_prior") or "low"))
    only = bool(ctx.config.get("only_candidates", False))

    rows: list[dict[str, Any]] = []
    for row in passer:
        acc = row.get("accession", "")
        rank = str(row.get("pocket_rank", ""))
        ap = allopred.get((acc, rank), {})
        label = _label(row.get("allosteric_prior", ""),
                       ap.get("allosteric_prior", ""),
                       consensus.get(acc, {}).get("status", ""))
        if _rank(row.get("allosteric_prior", "")) < minimum and _rank(
                ap.get("allosteric_prior", "")) < minimum:
            continue
        if only and label not in {"allosteric", "allosteric_candidate"}:
            continue
        rows.append({
            "accession": acc,
            "pocket_rank": rank,
            "genome": row.get("genome", ""),
            "protein_id": row.get("protein_id", ""),
            "pocket_type": row.get("pocket_type", ""),
            "score": row.get("score", ""),
            "passer_prior": row.get("allosteric_prior", ""),
            "passer_prob": row.get("passer_prob", ""),
            "passer_jaccard": row.get("passer_jaccard", ""),
            "allopred_prior": ap.get("allosteric_prior", ""),
            "allopred_score": ap.get("allopred_score", ""),
            "consensus": consensus.get(acc, {}).get("status", ""),
            "allosteric_label": label,
            "catalytic_overlap": row.get("catalytic_overlap", ""),
            "notes": ("prior alostérico; no demuestra alostería" if label in
                      {"allosteric", "allosteric_candidate"} else
                      "sin prior suficiente"),
        })

    outdir = ctx.out_root / "pocket_allostery"
    outdir.mkdir(parents=True, exist_ok=True)
    stem = f"{genome}_pocket_allostery" if mode == "species" else "pocket_allostery"
    path = outdir / f"{stem}.tsv"
    fields = list(rows[0]) if rows else ["accession"]
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    counts: dict[str, int] = {}
    for row in rows:
        counts[row["allosteric_label"]] = counts.get(row["allosteric_label"], 0) + 1
    summary = outdir / "pocket_allostery_summary.json"
    summary.write_text(json.dumps({"rows": len(rows), "by_label": counts,
                                   "mode": mode,
                                   "genome": genome if mode == "species" else "",
                                   "de_novo_available": True,
                                   "denovo_used": denovo_used,
                                   "max_structures": int(ctx.config.get("max_structures", 25) or 25),
                                   "source": ("de_novo_allostery" if denovo_used
                                              else "catalog_cache" if mode == "species"
                                              else "catalog"),
                                   "sources": {"passer": str(data / PASSER),
                                               "allopred": str(data / ALLOPRED),
                                               "consensus": str(data / CONSENSUS)}},
                                  ensure_ascii=False, indent=2), encoding="utf-8")
    ctx.results["pocket_allostery"] = [path]
    return ModuleResult("pocket_allostery", True,
                        outputs={"labels": path, "summary": summary},
                        metrics={"rows": len(rows), **counts},
                        warnings=[
                            "Un prior alto no demuestra alostería; la prueba es experimental.",
                            ("Modo especie de novo: PASSer/AlloPred limitados a "
                             f"max_structures={ctx.config.get('max_structures', 25)}."
                             if denovo_used else
                             "Modo especie: se reutiliza PASSer/AlloPred del "
                             "catálogo; no se recalcularon." if mode == "species"
                             else "Modo catálogo: no usa una especie activa."),
                        ])


def _selftest() -> str:
    assert _label("high", "high", "ok") == "allosteric"
    assert _label("high", "low", "") == "allosteric_candidate"
    assert _label("low", "low", "") == "weak"
    assert _label("", "", "") == "no_data"
    return "reglas de prior alostérico OK"


MODULE = Module(
    id="pocket_allostery",
    name="Alostería en bolsillos",
    summary="Cruza PASSer, AlloPred y el consenso para etiquetar bolsillos "
            "alostéricos o candidatos.",
    order=43,
    category="estructura",
    scope="catalog_species",
    modes=('catalog', 'species'),
    options=(
        Option("mode", "Fuente", "select", "species",
               choices=("catalog", "species"),
               help="Catálogo global o subconjunto de la especie activa (cache)."),
        Option("min_prior", "Prior mínimo", "select", "low",
               choices=("low", "medium", "high"),
               help="Filtro de presentación sobre PASSer/AlloPred."),
        Option("allow_denovo", "Permitir de novo", "bool", False,
               help="Si no hay cache, ejecuta PASSer/AlloPred para este genoma."),
        Option("max_structures", "Máximo de estructuras de novo", "int", 25,
               min=1, max=100, step=1, advanced=True,
               help="Límite de seguridad para PASSer/AlloPred CPU."),
        Option("only_candidates", "Solo candidatos", "bool", False,
               help="Excluye bolsillos sin prior suficiente."),
    ),
    docs="modules/pocket_allostery/README.md",
    input_kind="genome",
    run_label="Clasificar alostería",
    consumes=("pockets", "allostery_prior", "pocket_allosteric_allopred",
             "allosteric_consensus",),
    produces=("pocket_allostery_labels",),
    deliverable="pocket_allostery_labels",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    mode_status_fn=_status_mode,
    estimate_fn=lambda cfg: ("~2 s (cache de especie)" if cfg.get("mode") == "species"
                             else "~2 s (catálogo)"),
)
