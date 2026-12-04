"""Buscador general de sustratos: enruta a adaptadores con benchmark.

No predice cualquier sustrato. El adaptador actual implementado es M16
(proteasas); el resto son stubs que bloquean hasta tener modelo y benchmark.
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

from modules import get
from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from .adapters import ADAPTERS, choose_adapter

ROOT = Path(__file__).resolve().parents[2]
CARD = Path("scripts/sigma/144_candidate_card.py")
BENCH = Path("data/benchmark/substrate_search/m16_group_benchmark.json")
M20 = Path("scripts/sigma/147_m20_cterm_scan.py")
SMALL = Path("scripts/sigma/150_small_molecule.py")


def _status(data_root: Path) -> ModuleStatus:
    matrix = data_root / "sigma" / "structures" / "candidate_decision_matrix.tsv"
    missing = []
    if not (ROOT / CARD).exists():
        missing.append(str(CARD))
    if not matrix.exists():
        missing.append(str(matrix))
    if missing:
        return ModuleStatus(False, tuple(f"Falta {p}." for p in missing))
    return ModuleStatus(True, detail={"adapters": sorted(ADAPTERS)})


def _read_tsv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _write_contract(work: Path, acc: str, rank: str, genome: str,
                    adapter: str, spec: dict, card: dict,
                    status: str, method: str, warnings: list[str],
                    rows: list[dict], source: str,
                    blocked_reason: str = "") -> tuple[Path, Path]:
    """Contrato común: result.json + hypotheses.tsv para cualquier ruta."""
    hyp = work / "hypotheses.tsv"
    fields = ["accession", "pocket_rank", "adapter", "substrate_type",
              "substrate_id", "evidence", "score", "tier", "source"]
    with hyp.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})
    result = work / "result.json"
    result.write_text(json.dumps({
        "version": "substrate_search_result_v1_2026-11-30",
        "accession": acc, "pocket_rank": rank, "genome": genome,
        "adapter": adapter, "substrate_type": spec["substrate_type"],
        "status": status,
        "identity_class": card.get("identity", {}).get("class", ""),
        "benchmark_status": spec.get("benchmark_status", "none"),
        "experimental_status": spec.get("experimental_status", "not_tested"),
        "method": method,
        "n_hypotheses": len(rows),
        "warnings": warnings,
        "blocked_reason": blocked_reason,
        "hypotheses": str(hyp), "source": source,
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return result, hyp


def _rows_protease(path: Path, adapter: str, spec: dict) -> list[dict]:
    rows = []
    for r in _read_tsv(path):
        rows.append({
            "accession": r.get("protease", ""),
            "pocket_rank": r.get("pocket_rank", ""),
            "adapter": adapter,
            "substrate_type": spec["substrate_type"],
            "substrate_id": r.get("protein_id", ""),
            "evidence": "PWM " + adapter.split("/")[-1].upper(),
            "score": r.get("pwm_score", ""),
            "tier": r.get("tier", "pwm"),
            "source": path.name,
        })
    return rows


def _rows_cterm(path: Path, adapter: str, spec: dict) -> list[dict]:
    return [{
        "accession": "", "pocket_rank": "",
        "adapter": adapter, "substrate_type": spec["substrate_type"],
        "substrate_id": r.get("protein_id", ""),
        "evidence": "M20 C-terminal (P2–P1–P1′)",
        "score": r.get("m20_cterm_score", ""),
        "tier": "cterm", "source": path.name,
    } for r in _read_tsv(path)]


def _rows_small(path: Path, adapter: str, spec: dict) -> list[dict]:
    return [{
        "accession": r.get("accession", ""),
        "pocket_rank": r.get("pocket_rank", ""),
        "adapter": adapter, "substrate_type": spec["substrate_type"],
        "substrate_id": r.get("chebi", "") or r.get("name", ""),
        "evidence": "EC→Rhea→ChEBI: " + r.get("ec", ""),
        "score": r.get("compatibility", ""),
        "tier": "rhea_lookup", "source": path.name,
    } for r in _read_tsv(path)]


def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("substrate_search", False,
                            error="Selecciona la especie activa.")
    acc = str(ctx.config.get("accession") or "").strip().upper()
    rank = str(ctx.config.get("pocket_rank") or "").strip()
    if not acc or not rank:
        return ModuleResult("substrate_search", False,
                            error="Indica accession y pocket_rank.")
    work = ctx.out_root / "substrate_search" / f"{acc}_p{rank}"
    work.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, str(ROOT / CARD), "--accession", acc,
           "--pocket-rank", rank, "--out", str(work),
           "--docs", str(work / "docs")]
    r = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True,
                       timeout=300)
    if r.returncode != 0:
        return ModuleResult("substrate_search", False,
                            error=(r.stderr or r.stdout)[-1200:])
    card_path = work / f"{acc}_p{rank}_card.json"
    card = json.loads(card_path.read_text(encoding="utf-8"))
    adapter, reason = choose_adapter(card)
    if adapter is None:
        return ModuleResult("substrate_search", False,
                            error=f"Sin adaptador: {reason}")
    spec = ADAPTERS[adapter]
    if not spec["implemented"]:
        summary = work / "substrate_search_summary.json"
        summary.write_text(json.dumps({
            "accession": acc, "pocket_rank": rank, "adapter": adapter,
            "substrate_type": spec["substrate_type"],
            "status": "blocked", "reason": reason,
            "requires": spec["requires"],
            "benchmark_status": spec["benchmark_status"],
        }, ensure_ascii=False, indent=2), encoding="utf-8")
        result, hyp = _write_contract(
            work, acc, rank, genome, adapter, spec, card,
            "blocked", "not_implemented", card.get("warnings", []),
            [], "stub", f"Adaptador {adapter}: {spec['requires']}")
        return ModuleResult(
            "substrate_search", False,
            error=(f"Adaptador {adapter} no implementado; requiere "
                   f"{spec['requires']}."),
            outputs={"summary": summary, "result": result, "hypotheses": hyp})
    if spec.get("small_molecule"):
        cmd = [sys.executable, str(ROOT / SMALL), "--accession", acc,
               "--pocket-rank", rank, "--out", str(work),
               "--card", str(card_path),
               "--top", str(int(ctx.config.get("top", 50) or 50))]
        r = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True,
                           timeout=900)
        if r.returncode != 0:
            return ModuleResult("substrate_search", False,
                                error=(r.stderr or r.stdout)[-1200:])
        table = work / f"{acc}_p{rank}_small_molecule.tsv"
        summary = work / "substrate_search_summary.json"
        summary.write_text(json.dumps({
            "accession": acc, "pocket_rank": rank, "genome": genome,
            "adapter": adapter, "substrate_type": spec["substrate_type"],
            "benchmark_status": spec["benchmark_status"],
            "method": "EC→Rhea→sustratos + química de pocket",
            "status": "exploratory",
            "outputs": {"candidates": str(table), "card": str(card_path)},
            "warnings": card.get("warnings", []),
        }, ensure_ascii=False, indent=2), encoding="utf-8")
        hrows = _rows_small(table, adapter, spec)
        result, hyp = _write_contract(
            work, acc, rank, genome, adapter, spec, card,
            "exploratory", "rhea_lookup",
            card.get("warnings", []) + ["Cobertura no es accuracy."],
            hrows, str(table))
        return ModuleResult(
            "substrate_search", True,
            outputs={"candidates": table, "summary": summary,
                     "card": card_path, "result": result,
                     "hypotheses": hyp},
            metrics={"adapter": adapter,
                     "benchmark_status": "coverage",
                     "method": "rhea_lookup"},
            warnings=card.get("warnings", []) + [
                "Sustratos vienen de Rhea/EC; la química del pocket solo ordena.",
                "No se ejecutó docking ni validación experimental.",
                "Cobertura del benchmark no es accuracy.",
            ])
    if spec.get("cterm"):
        model = ROOT / spec["model"]
        proteome = ctx.data_root / "annotations_ab_initio" / genome / "proteins.faa"
        if not model.exists() or not proteome.exists():
            return ModuleResult(
                "substrate_search", False,
                error=(f"Falta {model} o {proteome} para M20 C-terminal."))
        cmd = [sys.executable, str(ROOT / M20), "--model", str(model),
               "--proteome", str(proteome), "--out", str(work),
               "--tag", f"{acc}_p{rank}",
               "--top", str(int(ctx.config.get("top", 50) or 50))]
        r = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True,
                           timeout=900)
        if r.returncode != 0:
            return ModuleResult("substrate_search", False,
                                error=(r.stderr or r.stdout)[-1200:])
        cterm = work / f"m20_cterm_scan_{acc}_p{rank}.tsv"
        summary = work / "substrate_search_summary.json"
        summary.write_text(json.dumps({
            "accession": acc, "pocket_rank": rank, "genome": genome,
            "adapter": adapter, "substrate_type": spec["substrate_type"],
            "benchmark_status": spec["benchmark_status"],
            "experimental_status": spec.get("experimental_status", "not_tested"),
            "method": "M20 C-terminal",
            "status": "exploratory",
            "outputs": {"cterm": str(cterm), "card": str(card_path)},
            "warnings": card.get("warnings", []),
        }, ensure_ascii=False, indent=2), encoding="utf-8")
        hrows = _rows_cterm(cterm, adapter, spec)
        result, hyp = _write_contract(
            work, acc, rank, genome, adapter, spec, card,
            "exploratory", "cterm",
            card.get("warnings", []) + ["M20 C-terminal; orientación no validada."],
            hrows, str(cterm))
        return ModuleResult(
            "substrate_search", True,
            outputs={"cterm": cterm, "summary": summary,
                     "card": card_path, "result": result,
                     "hypotheses": hyp},
            metrics={"adapter": adapter, "benchmark_status": spec["benchmark_status"],
                     "method": "cterm"},
            warnings=card.get("warnings", []) + [
                "M20 C-terminal: orientación P1/P1′ pendiente de validación.",
                "No es un predictor P4–P4′; no se ejecutó docking.",
            ])
    child = get("substrate_scan")
    if child is None:
        return ModuleResult("substrate_search", False,
                            error="Falta el módulo substrate_scan.")
    child_values = {"accession": acc, "pocket_rank": rank,
                    "top": int(ctx.config.get("top", 50) or 50),
                    "allow_remote": bool(ctx.config.get("allow_remote", True)),
                    "allow_cross": False}
    if spec.get("pwm"):
        child_values["pwm"] = spec["pwm"]
    if spec.get("skip_motif"):
        child_values["skip_motif"] = True
    config = child.config(child_values)
    child_ctx = RunContext(data_root=ctx.data_root, out_root=ctx.out_root,
                           config=config, results=ctx.results, log=ctx.log)
    res = child.run(child_ctx, genome)
    if not res.ok:
        return ModuleResult("substrate_search", False, error=res.error,
                            outputs=res.outputs)
    summary = work / "substrate_search_summary.json"
    summary.write_text(json.dumps({
        "accession": acc, "pocket_rank": rank, "genome": genome,
        "adapter": adapter, "substrate_type": spec["substrate_type"],
        "benchmark_status": spec["benchmark_status"],
        "experimental_status": spec.get("experimental_status", "not_tested"),
        "status": "exploratory" if card.get("status", "").startswith("exploratory")
                  else "ready",
        "reason": reason,
        "outputs": {k: str(v) for k, v in res.outputs.items()},
        "warnings": res.warnings,
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    source_path = res.outputs.get("refined") or res.outputs.get("funnel")
    hrows = _rows_protease(source_path, adapter, spec) if source_path else []
    result, hyp = _write_contract(
        work, acc, rank, genome, adapter, spec, card,
        "exploratory" if card.get("status", "").startswith("exploratory") else "ready",
        "pwm", res.warnings, hrows, str(source_path or ""))
    outputs = dict(res.outputs)
    outputs["summary"] = summary
    outputs["result"] = result
    outputs["hypotheses"] = hyp
    return ModuleResult(
        "substrate_search", True, outputs=outputs,
        metrics={"adapter": adapter, "benchmark_status": spec["benchmark_status"],
                 "identity_class": card.get("identity", {}).get("class")},
        warnings=res.warnings + [
            f"Adaptador {adapter}; benchmark {spec['benchmark_status']}.",
            "No es una predicción universal de sustrato.",
        ])


def _selftest() -> str:
    assert choose_adapter({"candidate": {"catalytic_ecs": "3.4.24.-",
                                         "motifs": "HxH"}})[0] == "protease/m16"
    assert choose_adapter({"candidate": {"catalytic_ecs": "3.2.1.17",
                                         "motifs": ""}})[0] == "glycan"
    assert choose_adapter({"candidate": {"catalytic_ecs": "", "motifs": ""}})[0] is None
    return "substrate_search adapters OK"


MODULE = Module(
    id="substrate_search",
    name="Sustratos candidatos",
    summary="Enruta un candidato a un adaptador de sustrato con benchmark "
            "(proteasa/M16, M13 y S1 implementados; otros adaptadores bloqueados).",
    order=47,
    category="estructura",
    scope="catalog_species",
    modes=("species",),
    version="1.0.0",
    options=(
        Option("accession", "Candidato (UniProt)", "text", "Q68XF0"),
        Option("pocket_rank", "Pocket rank", "text", "4"),
        Option("top", "Top de péptidos", "int", 50, min=5, max=200, step=5),
        Option("allow_remote", "Permitir anotación remota", "bool", True),
    ),
    docs="modules/substrate_search/README.md",
    input_kind="genome",
    run_label="Buscar sustratos candidatos",
    consumes=("proteins", "candidate_decision_matrix"),
    produces=("substrate_hypotheses",),
    deliverable="substrate_hypotheses",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "segundos–minutos; depende del adaptador",
)
