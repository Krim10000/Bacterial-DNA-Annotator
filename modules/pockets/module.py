"""Detección geométrica de bolsillos con P2Rank y fpocket.

No asigna función: un bolsillo es una cavidad, no un sitio activo. La
clasificación biológica (catálisis, metal, alostería, ADN) es otro módulo.
"""
from __future__ import annotations

import csv
import json
import re
import tempfile
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

SUFFIXES = (".pdb", ".ent", ".cif", ".mmcif")


def _status(_data_root: Path) -> ModuleStatus:
    import shutil
    exe = shutil.which("p2rank") or str(Path.home() / ".local/bin/p2rank")
    if not Path(exe).exists():
        return ModuleStatus(False, (
            "Falta P2Rank (p2rank).",
            "Instala P2Rank y asegúrate de que `p2rank` esté en PATH.",
        ), {"p2rank": exe})
    return ModuleStatus(True, detail={"p2rank": exe})


def _safe(name: str) -> str:
    stem = Path(name).name
    for ext in SUFFIXES:
        if stem.lower().endswith(ext):
            stem = stem[: -len(ext)]
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", stem)[:80] or "estructura"


@credit("SRC:p2rank", "SRC:fpocket", role="detección de bolsillos")
def _run(ctx: RunContext, inputs: Any) -> ModuleResult:
    from fpocket_adapter import run_fpocket
    from pocket_compare import best_match
    from structural_filters import p2rank

    if not inputs:
        return ModuleResult("pockets", False,
                            error="Sube al menos una estructura PDB/mmCIF.")
    outdir = ctx.out_root / "pockets"
    outdir.mkdir(parents=True, exist_ok=True)
    use_fpocket = bool(ctx.config.get("fpocket", True))
    min_score = float(ctx.config.get("min_score", 0.0) or 0.0)
    max_pockets = int(ctx.config.get("max_pockets", 0) or 0)
    timeout = int(ctx.config.get("timeout", 120) or 120)

    rows: list[dict[str, Any]] = []
    metrics: dict[str, Any] = {}
    warnings: list[str] = []
    for item in inputs:
        name, data = (item.get("name", "estructura.pdb"), item.get("data", b"")) \
            if isinstance(item, dict) else item
        stem = _safe(str(name))
        suffix = next((s for s in SUFFIXES if str(name).lower().endswith(s)), ".pdb")
        with tempfile.TemporaryDirectory(prefix="pockets_") as td:
            pdb = Path(td) / f"{stem}{suffix}"
            pdb.write_bytes(bytes(data))
            p2 = p2rank(pdb, timeout=timeout)
            if p2.get("error"):
                warnings.append(f"{name}: P2Rank: {p2['error']}")
            pockets = p2.get("pockets", [])
            fp = run_fpocket(pdb, Path(td) / "fp") if use_fpocket else {"pockets": []}
            if fp.get("error"):
                warnings.append(f"{name}: fpocket: {fp['error']}")
            fp_by_id = {p.get("pocket_id"): p for p in fp.get("pockets", [])}
            n = 0
            for pocket in pockets:
                try:
                    score = float(str(pocket.get("score", "nan")).strip())
                except ValueError:
                    score = float("nan")
                if min_score and score < min_score:
                    continue
                if max_pockets and n >= max_pockets:
                    break
                match = best_match(pocket, fp.get("pockets", [])) if use_fpocket else {}
                f = fp_by_id.get(match.get("fpocket_id"), {})
                rows.append({
                    "structure": stem,
                    "p2rank_pocket": pocket.get("name", ""),
                    "p2rank_rank": pocket.get("rank", ""),
                    "p2rank_score": pocket.get("score", ""),
                    "probability": pocket.get("probability", ""),
                    "residues": pocket.get("residue_ids", ""),
                    "fpocket_id": match.get("fpocket_id", "") or "",
                    "jaccard": match.get("jaccard", "") if use_fpocket else "",
                    "fpocket_score": f.get("score", ""),
                    "druggability": f.get("druggability", ""),
                    "volume": f.get("volume", ""),
                    "sasa_total": f.get("sasa_total", ""),
                    "hydrophobicity": f.get("hydrophobicity", ""),
                    "charge": f.get("charge", ""),
                })
                n += 1
            metrics[stem] = {"pockets": n, "fpocket_pockets": len(fp.get("pockets", []))}

    path = outdir / "pockets.tsv"
    fields = ["structure", "p2rank_pocket", "p2rank_rank", "p2rank_score",
              "probability", "residues", "fpocket_id", "jaccard",
              "fpocket_score", "druggability", "volume", "sasa_total",
              "hydrophobicity", "charge"]
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    summary = outdir / "pockets_summary.json"
    summary.write_text(json.dumps({"rows": len(rows), "structures": metrics},
                                  ensure_ascii=False, indent=2), encoding="utf-8")
    ctx.results["pockets"] = [path]
    return ModuleResult("pockets", True,
                        outputs={"pockets": path, "summary": summary},
                        metrics={"pockets": len(rows), "structures": len(metrics)},
                        warnings=warnings)


def _selftest() -> str:
    from fpocket_adapter import run_fpocket
    from pocket_compare import best_match
    from structural_filters import p2rank
    assert callable(p2rank) and callable(run_fpocket) and callable(best_match)
    return "P2Rank, fpocket y comparador de bolsillos OK"


MODULE = Module(
    id="pockets",
    name="Bolsillos (P2Rank/fpocket)",
    summary="Detecta cavidades y sus descriptores geométricos; no decide qué "
            "tipo de sitio es.",
    order=41,
    category="estructura",
    scope="species",
    modes=('species',),
    options=(
        Option("fpocket", "Comparar con fpocket", "bool", True,
               help="Añade descriptores de fpocket y el mejor solapamiento."),
        Option("min_score", "Score mínimo P2Rank", "float", 0.0,
               min=0.0, max=100.0, step=1.0,
               help="0 = todos los bolsillos; sube para reducir ruido."),
        Option("max_pockets", "Máximo por estructura", "int", 0,
               min=0, max=100, step=1,
               help="0 = sin límite."),
        Option("timeout", "Timeout por estructura (s)", "int", 120,
               min=10, max=600, step=10, advanced=True),
    ),
    docs="modules/pockets/README.md",
    input_kind="structure",
    run_label="Detectar bolsillos",
    consumes=("structures",),
    produces=("pockets",),
    deliverable="pockets",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "~1–10 s por estructura (P2Rank/fpocket, CPU)",
)
