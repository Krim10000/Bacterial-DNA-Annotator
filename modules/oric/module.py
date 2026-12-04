"""OriC: ORCA + GC skew + cajas DnaA/iterones sobre un FASTA nuevo."""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit


def _status(data_root: Path) -> ModuleStatus:
    import importlib.util
    model = data_root / "models" / "ORCA_RFC_model_1_4_0.pkl.gz"
    if importlib.util.find_spec("orcapy") is None:
        return ModuleStatus(False, ("Falta orcapy (pip install orcapy).",))
    if not model.exists():
        return ModuleStatus(False, (
            f"Falta el modelo {model.relative_to(data_root)}.",
            "Descárgalo con `python -m webapp.setup_data --only orca`.",
        ))
    return ModuleStatus(True, detail={"model": str(model)})


def _safe(name: str) -> str:
    stem = Path(name).name
    for ext in (".gz", ".fna", ".fa", ".fasta", ".fas"):
        if stem.lower().endswith(ext):
            stem = stem[: -len(ext)]
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", stem)[:80] or "genoma"


@credit("SRC:orca", role="predicción de oriC")
@credit("SRC:doric", role="verdad curada")
@credit("SRC:pyrodigal", role="composición/skew del genoma")
def _run(ctx: RunContext, inputs: Any) -> ModuleResult:
    from annotator import annotate
    from oric import run as oric_run

    if not inputs:
        return ModuleResult("oric", False, error="No hay archivos FASTA.")
    outdir = ctx.out_root / "oric"
    outdir.mkdir(parents=True, exist_ok=True)
    accession = str(ctx.config.get("accession") or "").strip()
    rows: dict[str, Any] = {}
    warnings: list[str] = []
    for item in inputs:
        name, data = (item.get("name", "genoma.fna"), item.get("data", b"")) \
            if isinstance(item, dict) else item
        stem = _safe(str(name))
        ann = annotate(str(name), bytes(data), {
            "cds": True, "trna": False, "rrna": False, "ghost": False,
            "esm": False, "deserts": False, "compare": False,
        })
        res = oric_run(ann, ctx.data_root, accession=accession)
        res["genome"] = stem
        (outdir / f"{stem}.json").write_text(
            json.dumps(res, ensure_ascii=False, indent=2, default=str),
            encoding="utf-8")
        rows[stem] = {k: res.get(k) for k in
                      ("status", "position", "confidence", "reason")}
        if res.get("status") in {"anomalous", "unresolved", "unavailable"}:
            warnings.append(f"{name}: oriC {res.get('status')} — {res.get('reason', '')}")
    ctx.results["oric"] = list(rows)
    summary = outdir / "oric_summary.json"
    summary.write_text(json.dumps(rows, ensure_ascii=False, indent=2),
                       encoding="utf-8")
    return ModuleResult("oric", True,
                        outputs={"summary": summary},
                        metrics={"genomes": len(rows)},
                        warnings=warnings + [
                            "ORCA es un prior estadístico; no confirma un oriC experimental.",
                            "DoriC solo se usa si aportas un accession conocido.",
                        ])


def _selftest() -> str:
    from oric import run as oric_run
    from origin_pipeline import classify
    assert callable(oric_run) and callable(classify)
    return "ORCA y clasificador de oriC OK"


MODULE = Module(
    id="oric",
    name="Origen de replicación (oriC)",
    summary="Predice oriC con ORCA, GC skew, cajas DnaA/iterones y DoriC "
            "opcional.",
    order=15,
    category="genómica",
    scope="species",
    modes=('species',),
    options=(
        Option("accession", "Accession DoriC (opcional)", "text", "",
               help="Solo si el genoma tiene accession conocido en DoriC."),
    ),
    docs="modules/oric/README.md",
    input_kind="fasta",
    run_label="Predecir oriC",
    consumes=("genome", "orca_model"),
    produces=("oric_prediction",),
    deliverable="oric_prediction",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "~10–30 s por genoma (CPU)",
)
