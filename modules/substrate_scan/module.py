"""Sustratos candidatos por candidato (141 → 142) con tarjeta de identidad.

No es un módulo de especie puro: combina un candidato del catálogo, el proteoma
de la especie activa y el PWM M16 de referencia. La tarjeta 144 se emite antes
de buscar sustratos; si la identidad es remota, el resultado es exploratorio.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
CARD = Path("scripts/sigma/144_candidate_card.py")
FUNNEL = Path("scripts/sigma/141_catalytic_funnel.py")
REFINE = Path("scripts/sigma/142_substrate_refine.py")
PWM = Path("data/reference/merops_m16_pwm.tsv")


def _status(data_root: Path) -> ModuleStatus:
    missing = [str(p) for p in (CARD, FUNNEL, REFINE) if not (ROOT / p).exists()]
    if not (ROOT / PWM).exists():
        missing.append(str(PWM))
    matrix = data_root / "sigma" / "structures" / "candidate_decision_matrix.tsv"
    if not matrix.exists():
        missing.append(str(matrix))
    if missing:
        return ModuleStatus(False, tuple(f"Falta {p}." for p in missing))
    return ModuleStatus(True, detail={"pwm": str(PWM), "matrix": str(matrix)})


def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("substrate_scan", False,
                            error="Selecciona el genoma activo.")
    acc = str(ctx.config.get("accession") or "").strip().upper()
    rank = str(ctx.config.get("pocket_rank") or "").strip()
    if not acc or not rank:
        return ModuleResult("substrate_scan", False,
                            error="Indica accession y pocket_rank.")
    import csv
    matrix = data_root = ctx.data_root / "sigma" / "structures" / "candidate_decision_matrix.tsv"
    with matrix.open(encoding="utf-8", errors="replace", newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if r.get("accession", "") == acc and r.get("pocket_rank", "") == rank]
    if rows:
        row = rows[0]
    else:
        cross_path = ctx.data_root / "sigma" / "structures" / "pocket_catalytic_cross.tsv"
        cross_rows = []
        if cross_path.exists():
            with cross_path.open(encoding="utf-8", errors="replace", newline="") as fh:
                cross_rows = [r for r in csv.DictReader(fh, delimiter="\t")
                              if r.get("accession", "") == acc
                              and r.get("pocket_rank", "") == rank]
        if not cross_rows:
            return ModuleResult(
                "substrate_scan", False,
                error=f"{acc} p{rank} no está en la matriz ni en el cruce catalítico.")
        row = {"genome": cross_rows[0].get("genome", ""),
               "protein_id": cross_rows[0].get("protein_id", "")}
    if row.get("genome", "") != genome and not bool(ctx.config.get("allow_cross", False)):
        return ModuleResult(
            "substrate_scan", False,
            error=(f"El candidato es de {row.get('genome')} y la especie activa "
                   f"es {genome}. Activa allow_cross si es intencional."))
    tag = f"{acc}_p{rank}"
    work = ctx.out_root / "substrate_scan" / tag
    work.mkdir(parents=True, exist_ok=True)
    proteome = ctx.data_root / "annotations_ab_initio" / genome / "proteins.faa"
    if not proteome.exists():
        return ModuleResult("substrate_scan", False,
                            error=f"Falta {proteome}.")
    pwm_cfg = str(ctx.config.get("pwm") or PWM).strip()
    pwm = Path(pwm_cfg)
    if not pwm.is_absolute():
        pwm = ROOT / pwm
    if not pwm.exists():
        return ModuleResult("substrate_scan", False,
                            error=f"Falta PWM: {pwm}")
    python = sys.executable
    # 144 tarjeta
    card = work / f"{tag}_card.json"
    cmd = [python, str(ROOT / CARD), "--accession", acc,
           "--pocket-rank", rank, "--out", str(work),
           "--docs", str(work / "docs")]
    r = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True,
                       timeout=300)
    if r.returncode != 0:
        return ModuleResult("substrate_scan", False,
                            error=(r.stderr or r.stdout)[-1200:])
    card_data = json.loads(card.read_text(encoding="utf-8"))
    if card_data.get("status", "").startswith("exploratory") and not bool(
            ctx.config.get("allow_remote", True)):
        return ModuleResult(
            "substrate_scan", False,
            error="Identidad remota; allow_remote=False.")
    # 141 funnel
    cmd = [python, str(ROOT / FUNNEL), "--protease", acc,
           "--pocket", rank, "--proteome", str(proteome),
           "--pwm", str(pwm),
           "--top", str(int(ctx.config.get("top", 50) or 50)),
           "--out", str(work)]
    if bool(ctx.config.get("skip_motif", False)):
        cmd.append("--skip-motif")
    r = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True,
                       timeout=1800)
    if r.returncode != 0:
        return ModuleResult("substrate_scan", False,
                            error=(r.stderr or r.stdout)[-1200:])
    funnel = work / f"catalytic_funnel_{tag}.tsv"
    if not funnel.exists():
        return ModuleResult("substrate_scan", False,
                            error=f"141 no escribió {funnel}.")
    outputs = {"card": card, "funnel": funnel}
    warnings = list(card_data.get("warnings", []))
    if bool(ctx.config.get("run_refine", True)):
        cmd = [python, str(ROOT / REFINE), "--candidates", str(funnel),
               "--proteome", str(proteome), "--out", str(work),
               "--top", str(min(20, int(ctx.config.get("top", 50) or 50)))]
        r = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True,
                           timeout=1800)
        if r.returncode != 0:
            return ModuleResult("substrate_scan", False,
                                error=(r.stderr or r.stdout)[-1200:])
        refined = work / f"substrate_refined_{tag}.tsv"
        queue = work / f"docking_queue_{tag}.tsv"
        if refined.exists():
            outputs["refined"] = refined
        if queue.exists():
            outputs["docking_queue"] = queue
    summary = work / "substrate_scan_summary.json"
    summary.write_text(json.dumps({
        "accession": acc, "pocket_rank": rank, "genome": genome,
        "status": card_data.get("status"),
        "identity_class": card_data.get("identity", {}).get("class"),
        "mode": "species", "source": "catalog_candidate + pwm",
        "outputs": {k: str(v) for k, v in outputs.items()},
        "warnings": warnings,
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    outputs["summary"] = summary
    ctx.results["substrate_scan"] = list(outputs.values())
    return ModuleResult(
        "substrate_scan", True, outputs=outputs,
        metrics={"status": card_data.get("status"),
                 "identity_class": card_data.get("identity", {}).get("class")},
        warnings=warnings + [
            "El top de péptidos es una hipótesis; no es un sustrato validado.",
            "No se ejecutó docking ni peptidómica.",
        ])


def _selftest() -> str:
    assert (ROOT / CARD).exists() and (ROOT / FUNNEL).exists()
    assert (ROOT / REFINE).exists() and (ROOT / PWM).exists()
    return "substrate_scan wiring OK"


MODULE = Module(
    id="substrate_scan",
    name="Sustratos candidatos de proteasas",
    summary="Tarjeta de identidad + PWM de la familia + refinamiento de péptidos "
            "para un candidato del catálogo, usando el proteoma de la especie activa.",
    order=46,
    category="estructura",
    scope="catalog_species",
    modes=("species",),
    version="1.0.0",
    consumes=("pocket_catalysis", "candidate_decision_matrix"),
    produces=("substrate_scan",),
    options=(
        Option("accession", "Candidato (UniProt)", "text", "Q68XF0",
               help="Accesión del candidato en candidate_decision_matrix.tsv."),
        Option("pwm", "PWM del adaptador", "text", str(PWM),
               help="Ruta al PWM de la familia; por defecto M16."),
        Option("pocket_rank", "Pocket rank", "text", "4",
               help="Rango del pocket del candidato."),
        Option("top", "Top de péptidos", "int", 50, min=5, max=200, step=5),
        Option("skip_motif", "No exigir motivo M16", "bool", False,
               help="Para PWMs de familias no M16 (p. ej. S1)."),
        Option("run_refine", "Refinar dominio/localización", "bool", True),
        Option("allow_remote", "Permitir anotación remota", "bool", True,
               help="Si es False, bloquea candidatos con identity_class=none."),
        Option("allow_cross", "Permitir cruce de especie", "bool", False,
               advanced=True),
    ),
    docs="modules/substrate_scan/README.md",
    input_kind="genome",
    run_label="Buscar sustratos candidatos",
    deliverable="substrate_scan",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "segundos–minutos (141/142); sin docking",
)
