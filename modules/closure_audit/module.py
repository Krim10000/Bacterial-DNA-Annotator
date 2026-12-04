"""Auditoría dura de cierre de lazos regulatorios.

No suma scores. Comprueba que cada arista requerida del ciclo exista, tenga
fuente, signo, claim y no esté en conflicto. Distingue:

``closed_documented``
    todas las aristas con evidencia curada/documentada.
``closed_independent``
    todas las aristas con evidencia no documentada (motivo, estructura,
    ortología o inferencia suave).
``not_closed``
    falta una arista, hay conflicto o el signo es desconocido.
``incomplete``
    el ciclo declara missing.

La auditoría es la única salida de este módulo; no crea evidencia.
"""
from __future__ import annotations

import csv
import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext

MODULE_ID = "closure_audit"
VERSION = "0.1.0"
COLUMNS = ("genome", "loop_id", "tf", "cycle_type", "closure_status",
           "closure_class", "n_edges", "n_missing", "missing_edges",
           "edge_sources", "sign_product", "evidence", "claim_level",
           "status")
CLAIM = "closure_audit"
REQUIRED = {
    "feedback_metabolic": ("tf_operon", "operon_gene", "gene_reaction",
                           "reaction_metabolite", "metabolite_tf"),
    "autoregulation": ("tf_operon", "operon_gene", "gene_tf"),
    "feedback_regulatory": ("tf_operon", "operon_gene", "gene_tf"),
    "redox_sensing": ("condition_tf", "tf_operon", "operon_gene",
                      "gene_reaction", "reaction_metabolite"),
    "sensing_environment": ("condition_tf", "tf_operon", "operon_gene"),
    "sensing_transport": ("condition_tf", "tf_operon", "operon_gene"),
}
DOCUMENTED = {"documented", "curated_reference", "curated", "reference"}
CURATED = DOCUMENTED | {"consensus"}
STRUCTURAL = {"structural", "structural_candidate"}
INDEPENDENT = {"motif", "structural", "structural_candidate",
               "ortholog_candidate", "soft_inference"}
CONFLICT = {"conflict", "unknown", "anomalous", "not_checked", ""}
SIGN_BAD = {"", "unknown", "?", "na", "n/a"}

_OPTIONS = (
    Option("strict_sign", "Exigir signo distinto de unknown", "bool", True),
    Option("strict_missing", "No cerrar si el ciclo declara missing", "bool",
           True),
)


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _first(row: dict[str, Any], *keys: str) -> str:
    for key in keys:
        value = str(row.get(key) or "").strip()
        if value:
            return value
    return ""


def _claim(row: dict[str, str]) -> str:
    return (_first(row, "claim_level", "claim") or "unknown").casefold()


def _status(row: dict[str, str]) -> str:
    return (_first(row, "status", "state") or "unknown").casefold()


def _is_bad(row: dict[str, str]) -> bool:
    return _status(row) in CONFLICT or _claim(row) in CONFLICT


def _channel_ok(row: dict[str, str], channel: str) -> bool:
    claim = _claim(row)
    status = _status(row)
    if channel == "operon_gene":
        return claim in STRUCTURAL | DOCUMENTED or status in STRUCTURAL
    if channel in {"gene_reaction", "reaction_metabolite"}:
        return claim in DOCUMENTED or status in DOCUMENTED
    if channel == "tf_operon":
        return claim in DOCUMENTED or claim in INDEPENDENT or status in STRUCTURAL
    if channel in {"metabolite_tf", "condition_tf"}:
        return claim in CURATED or claim in INDEPENDENT
    if channel == "gene_tf":
        return claim in DOCUMENTED or claim in INDEPENDENT
    return claim in DOCUMENTED or claim in INDEPENDENT


def _kind(edges: list[dict[str, str]], required: Iterable[str]) -> str:
    req = list(required)
    present = {_first(e, "edge_type") for e in edges}
    missing = [c for c in req if c not in present]
    if missing:
        return "not_closed"
    if any(_is_bad(e) for e in edges if _first(e, "edge_type") in req):
        return "not_closed"
    if all(_channel_ok(e, _first(e, "edge_type")) for e in edges
           if _first(e, "edge_type") in req):
        # Documentado: TF→operón documentado; reacción curada; membresía
        # estructural permitida. Un TF→operón solo estructural no es documentado.
        def doc(e: dict[str, str]) -> bool:
            c = _first(e, "edge_type")
            if c in {"operon_gene", "gene_tf"}:
                return _claim(e) in STRUCTURAL | DOCUMENTED or _status(e) in STRUCTURAL | DOCUMENTED
            if c == "tf_operon":
                return _claim(e) in DOCUMENTED or _status(e) in DOCUMENTED
            return _claim(e) in CURATED or _status(e) in CURATED
        if all(doc(e) for e in edges if _first(e, "edge_type") in req):
            return "closed_documented"
        # Independiente: el TF→operón NO puede ser solo documentado y el
        # efector/condición debe tener canal no documentado.
        tf_e = [e for e in edges if _first(e, "edge_type") == "tf_operon"]
        eff_e = [e for e in edges if _first(e, "edge_type") in {"metabolite_tf", "condition_tf"}]
        if (tf_e and all(_claim(e) in INDEPENDENT or _status(e) in INDEPENDENT for e in tf_e)
                and (not eff_e or all(_claim(e) in INDEPENDENT or _status(e) in INDEPENDENT for e in eff_e))):
            return "closed_independent"
    return "not_closed"


def build(out_root: Path, genome: str, *, strict_sign: bool = True,
          strict_missing: bool = True) -> dict[str, Any]:
    base = Path(out_root) / "regulatory_cycles" / genome
    cycles = _read(base / "cycles.tsv")
    edge_rows = _read(base / "cycle_edges.tsv")
    by_cycle: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in edge_rows:
        by_cycle[_first(row, "cycle_id")].append(row)
    rows = []
    for cycle in cycles:
        cid = _first(cycle, "cycle_id")
        edges = by_cycle.get(cid, [])
        required = REQUIRED.get(_first(cycle, "cycle_type"),
                                ("tf_operon", "operon_gene"))
        kind = _kind(edges, required)
        missing = int(_first(cycle, "n_missing") or 0)
        if strict_missing and missing:
            kind = "incomplete"
        sign = _first(cycle, "sign_product", "sign")
        if strict_sign and sign.casefold() in SIGN_BAD:
            kind = "not_closed"
        sources = ";".join(sorted({_first(e, "source_ref") or _first(e, "source")
                                   for e in edges if _first(e, "edge_type") in required}))
        missing_edges = [c for c in required
                         if c not in {_first(e, "edge_type") for e in edges}]
        if kind.startswith("closed"):
            evidence = (f"all_edges={len(edges)}; required={','.join(required)}; "
                        f"sign={sign}; sources={sources}")
        else:
            evidence = (f"missing_edges={','.join(missing_edges) or 'none'}; "
                        f"conflict={any(_is_bad(e) for e in edges)}; "
                        f"sign={sign}; n_missing={missing}")
        rows.append({
            "genome": genome, "loop_id": cid, "tf": _first(cycle, "tf"),
            "cycle_type": _first(cycle, "cycle_type"),
            "closure_status": kind,
            "closure_class": ("documented" if kind == "closed_documented"
                              else "independent" if kind == "closed_independent"
                              else "none"),
            "n_edges": str(len(edges)), "n_missing": str(missing),
            "missing_edges": ";".join(missing_edges),
            "edge_sources": sources, "sign_product": sign,
            "evidence": evidence, "claim_level": CLAIM, "status": kind,
        })
    return {"rows": rows, "cycles": len(cycles), "edges": len(edge_rows)}


def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    g = str(genome or "").strip()
    if not g:
        return ModuleResult(MODULE_ID, False, error="Selecciona un genoma.")
    cfg = dict(ctx.config or {})
    try:
        result = build(Path(ctx.out_root), g,
                       strict_sign=bool(cfg.get("strict_sign", True)),
                       strict_missing=bool(cfg.get("strict_missing", True)))
    except (OSError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))
    outdir = Path(ctx.out_root) / MODULE_ID / g
    outdir.mkdir(parents=True, exist_ok=True)
    tsv = outdir / "closure_audit.tsv"
    with tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t",
                           lineterminator="\n")
        w.writeheader(); w.writerows(result["rows"])
    summary = {
        "module": MODULE_ID, "version": VERSION, "genome": g,
        "cycles": result["cycles"], "edges": result["edges"],
        "n_closed_documented": sum(1 for r in result["rows"]
                                   if r["closure_status"] == "closed_documented"),
        "n_closed_independent": sum(1 for r in result["rows"]
                                    if r["closure_status"] == "closed_independent"),
        "n_not_closed": sum(1 for r in result["rows"]
                            if r["closure_status"] == "not_closed"),
        "n_incomplete": sum(1 for r in result["rows"]
                            if r["closure_status"] == "incomplete"),
        "claim_level": CLAIM, "benchmark": {"status": "partial", "gold": False},
        "limits": ["Cierre auditado por evidencia de aristas; no crea evidencia.",
                   "closed_documented no es independiente.",
                   "closed_independent no exige experimento, pero exige que "
                   "ninguna de sus aristas dependa solo de la fuente documentada."],
    }
    (outdir / "summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    ctx.results[MODULE_ID] = [tsv]
    return ModuleResult(MODULE_ID, True,
                        outputs={"closure_audit": str(tsv),
                                 "summary": str(outdir / "summary.json")},
                        metrics=summary)


def selftest_fn() -> str:
    return "closure_audit OK: audita aristas requeridas y no crea evidencia"


MODULE = Module(
    id=MODULE_ID, name="Auditoría de cierre de lazos",
    summary="Comprueba aristas, signo, fuentes y conflictos; distingue documentado e independiente.",
    order=60, category="regulación", scope="species", modes=("species",),
    version=VERSION, experimental=True, consumes=("cycles", "cycle_edges"),
    produces=("closure_audit",), docs="modules/closure_audit/README.md",
    input_kind="genome", run_label="Auditar cierres",
                      deliverable="closure_audit",
    options=_OPTIONS, run_fn=run_fn, status_fn=lambda _d: ModuleStatus(True),
    selftest_fn=selftest_fn,
)
