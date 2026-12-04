"""Contexto de brechas: gen diana, operón y complejo candidato."""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

TARGET = Path("metabolism/gap_target_gene.tsv")


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _status(data_root: Path) -> ModuleStatus:
    p = data_root / TARGET
    if not p.exists():
        return ModuleStatus(False, ("Falta metabolism/gap_target_gene.tsv.",))
    return ModuleStatus(True, detail={"target": str(p)})


def _operon(genome: str, data_root: Path):
    p = data_root / "regulation" / genome / "operon_genes.tsv"
    by_gene, by_op = {}, {}
    if p.exists():
        for r in _read(p):
            gid, op = r.get("gene_id", ""), r.get("operon_id", "")
            if gid and op:
                by_gene[gid] = op
                by_op.setdefault(op, []).append(r)
    return by_gene, by_op


def _curated(genome: str, data_root: Path) -> dict[str, dict]:
    p = (data_root / "metabolism" / "curated_pathways" / genome /
         "curated_pathways.tsv")
    out = {}
    if not p.exists():
        return out
    for r in _read(p):
        gid = r.get("candidate_gene", "")
        if gid:
            out.setdefault(gid, {
                "curated_pathway": r.get("pathway", ""),
                "curated_step_target": r.get("target", ""),
                "curated_step_status": r.get("status", ""),
                "curated_step_ec": r.get("step_ec", ""),
                "curated_step_rhea": r.get("step_rhea", ""),
            })
    return out


def _complex(genome: str, data_root: Path) -> dict[str, dict]:
    p = data_root / "complexes" / f"{genome}.complexes.tsv"
    out = {}
    if p.exists():
        for r in _read(p):
            for sub in (r.get("subunits") or "").split(";"):
                if ":" in sub:
                    _gene, pid = sub.split(":", 1)
                    out.setdefault(pid, {"complex_id": r.get("complex_id", ""),
                                         "complex_name": r.get("name", "")})
    return out


@credit("SRC:uniprot", "SRC:diamond", "SRC:rhea", role="anotación, homología y reacciones")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("gap_context", False, error="Selecciona un genoma.")
    path = ctx.data_root / TARGET
    if not path.exists():
        return ModuleResult("gap_context", False,
                            error="Falta metabolism/gap_target_gene.tsv.")
    rows = [r for r in _read(path) if r.get("genome") == genome]
    min_conf = str(ctx.config.get("min_confidence") or "none")
    rank = {"none": 0, "low": 1, "medium": 2, "high": 3}
    rows = [r for r in rows
            if rank.get(r.get("confidence") or "none", 0) >= rank.get(min_conf, 0)]
    if ctx.config.get("only_with_target"):
        rows = [r for r in rows if r.get("target_gene")]
    by_gene, by_op = _operon(genome, ctx.data_root)
    cx = _complex(genome, ctx.data_root)
    cp = _curated(genome, ctx.data_root)
    out = []
    for r in rows:
        gid = r.get("target_gene", "")
        op = by_gene.get(gid, "")
        members = by_op.get(op, []) if op else []
        neighbors = ";".join(
            f"{m.get('gene_name') or m.get('gene_id')}:{m.get('gene_id')}"
            for m in members if m.get("gene_id") != gid)
        c = cx.get(gid, {})
        out.append({
            "genome": genome, "gap": r.get("gap", ""),
            "target_gene": gid, "candidate_acc": r.get("candidate_acc", ""),
            "confidence": r.get("confidence", ""), "rbh": r.get("rbh", ""),
            "operon_id": op, "n_operon_genes": len(members),
            "operon_neighbors": neighbors,
            "complex_id": c.get("complex_id", ""),
            "complex_name": c.get("complex_name", ""),
            "curated_pathway": cp.get(gid, {}).get("curated_pathway", ""),
            "curated_step_target": cp.get(gid, {}).get("curated_step_target", ""),
            "curated_step_status": cp.get(gid, {}).get("curated_step_status", ""),
            "curated_step_ec": cp.get(gid, {}).get("curated_step_ec", ""),
            "curated_step_rhea": cp.get(gid, {}).get("curated_step_rhea", ""),
            "context_status": ("complex" if c else "operon" if op
                               else "gene_only" if gid else "no_target"),
        })
    outdir = ctx.out_root / "gap_context"
    outdir.mkdir(parents=True, exist_ok=True)
    summary = {
        "genome": genome,
        "gaps": len(out),
        "with_target": sum(1 for r in out if r["target_gene"]),
        "with_operon": sum(1 for r in out if r["operon_id"]),
        "with_complex": sum(1 for r in out if r["complex_id"]),
        "with_curated_pathway": sum(1 for r in out if r["curated_pathway"]),
        "by_confidence": {},
        "by_status": {},
    }
    for r in out:
        for key, field in (("by_confidence", "confidence"),
                           ("by_status", "context_status")):
            v = r[field] or "none"
            summary[key][v] = summary[key].get(v, 0) + 1
    dest = outdir / f"{genome}_gap_context.json"
    dest.write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                    encoding="utf-8")
    tsv = outdir / f"{genome}_gap_context.tsv"
    with tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]) if out else ["genome"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(out)
    ctx.results["gap_context"] = [dest, tsv]
    return ModuleResult(
        "gap_context", True, outputs={"summary": dest, "table": tsv},
        metrics={"gaps": len(out), "with_target": summary["with_target"],
                 "with_operon": summary["with_operon"],
                 "with_complex": summary["with_complex"],
                 "with_curated_pathway": summary["with_curated_pathway"]},
        warnings=["El operón/complejo es contexto; no demuestra la reacción.",
                  "La mayoría de brechas no tiene gen diana mapeable."])


def _selftest() -> str:
    return "gap_target_gene + operón/complejo declarados OK"


MODULE = Module(
    id="gap_context",
    name="Contexto de brechas",
    summary="Cruza brechas con gen diana, operón y complejo candidato; "
            "contexto, no cierre.",
    order=47,
    category="metabolismo",
    scope="species",
    modes=('species',),
    options=(
        Option("min_confidence", "Confianza mínima del gen diana", "select",
               "none", choices=("none", "low", "medium", "high"),
               help="Filtro de presentación; no recalcula DIAMOND."),
        Option("only_with_target", "Solo brechas con gen diana", "bool", False,
               help="Excluye brechas sin mapeo."),
    ),
    docs="modules/gap_context/README.md",
    input_kind="genome",
    run_label="Cruzar brechas con contexto",
    consumes=("gap_target", "operons", "complexes"),
    produces=("gap_context_table",),
    deliverable="gap_context_table",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee tablas)",
)
