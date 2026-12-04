"""Cadena de módulos derivados sobre un FASTA ya anotado.

No reemplaza ``pipeline_adapter``: lo usa como **capa 0** (FASTA → anotación en
memoria) y luego ejecuta los módulos de la rama declarada
``post_anotacion`` de :mod:`modules.branches`. El orden y las dependencias se
derivan del DAG de módulos (``modules.dag``); este archivo no mantiene una
lista propia de ids.

Un módulo no arranca si una dependencia anterior falló. Las capas de
catálogo/estructura se omiten con motivo, no se fuerzan: ``include_metabolism``
sigue existiendo para conservar la API histórica de ``run_chain``.

Uso CLI:
    python -m webapp.module_pipeline genoma.fna --outdir results/
"""
from __future__ import annotations

import argparse
import json
import shutil
import time
from pathlib import Path
from typing import Any

from modules.base import RunContext
from modules.branches import (branch_dependencies, get_branch,
                              ordered_modules)
from modules.registry import get

try:
    from . import staging
    from .pipeline_adapter import DEFAULT_OPTIONS, run_in_memory
except ImportError:  # ejecución con webapp/ en sys.path
    import staging
    from pipeline_adapter import DEFAULT_OPTIONS, run_in_memory


#: Rama declarada que define la cadena derivada post-anotación.
POST_ANOTACION_BRANCH = "post_anotacion"


def derived_modules() -> tuple[str, ...]:
    """Ids de la rama ``post_anotacion`` en orden topológico del DAG.

    Es la única fuente de la lista: ya no existe un tuple ``DERIVED``
    hardcodeado. Si la rama no estuviera disponible, devuelve ``()`` para que
    la cadena no rompa la app.
    """
    branch = get_branch(POST_ANOTACION_BRANCH)
    if branch is None:  # pragma: no cover - el registro siempre la declara
        return ()
    try:
        return ordered_modules(branch)
    except Exception:  # noqa: BLE001 - sin DAG se usa el orden declarado
        return branch.modules


def derived_dependencies() -> dict[str, tuple[str, ...]]:
    """Dependencias internas de la cadena derivada, según el DAG."""
    try:
        return branch_dependencies(POST_ANOTACION_BRANCH)
    except Exception:  # noqa: BLE001 - degradar a cadena sin bloqueos
        return {}


def _ctx(data_root: Path, out_root: Path, module) -> RunContext:
    return RunContext(data_root=data_root, out_root=out_root,
                      config=module.config(module.defaults()))


def _copy_go_output(out_root: Path, staged: Path, genome: str) -> None:
    src = out_root / "go_mf_cc" / genome / "gene_go.tsv"
    if not src.exists():
        return
    dst = staged / "labels" / "go_mf_cc" / genome
    dst.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst / "gene_go.tsv")


def run_chain(res: dict[str, Any], data_root: Path | str, out_root: Path | str,
              *, include_metabolism: bool = False,
              only: tuple[str, ...] | None = None) -> dict[str, Any]:
    """Ejecuta los módulos derivados después de la anotación.

    Los módulos y sus dependencias salen de la rama ``post_anotacion`` de
    :mod:`modules.branches` (orden topológico del DAG), no de una lista local.
    Devuelve un informe con cada paso, su estado y el motivo de omisión. No
    lanza por un módulo que falla: lo registra y bloquea a sus dependientes
    internos.
    """
    data_root = Path(data_root)
    out_root = Path(out_root)
    genome = str(res.get("genome") or "genoma")
    started = time.perf_counter()
    staged = staging.build(res, data_root, out_root)
    report: dict[str, Any] = {
        "genome": genome, "staging": str(staged), "ok": True,
        "steps": [], "branch": POST_ANOTACION_BRANCH,
    }
    done: dict[str, bool] = {}
    chain = derived_modules()
    dependencies = derived_dependencies()
    wanted = set(only or chain)

    for mid in chain:
        if mid not in wanted:
            continue
        module = get(mid)
        if module is None:
            report["steps"].append({
                "module": mid, "status": "skipped",
                "reason": "módulo no encontrado en discover()",
            })
            done[mid] = False
            continue
        # Dependencias: solo las de la propia rama. Las capas core ya las
        # ejecutó `pipeline_adapter` y se dan por completadas.
        missing = [dep for dep in dependencies.get(mid, ())
                   if dep in done and not done[dep]]
        if missing:
            report["steps"].append({
                "module": mid, "status": "skipped",
                "reason": f"dependencia fallida: {', '.join(missing)}",
            })
            done[mid] = False
            continue
        if mid == "metabolism" and not include_metabolism:
            report["steps"].append({
                "module": mid, "status": "skipped",
                "reason": "metabolismo desactivado en esta ejecución",
            })
            done[mid] = False
            continue
        status = module.status(staged)
        if not status.available:
            report["steps"].append({
                "module": mid, "status": "skipped",
                "reason": "; ".join(status.reasons) or "no disponible",
            })
            done[mid] = False
            continue
        ctx = _ctx(staged, out_root, module)
        t0 = time.perf_counter()
        try:
            inputs = res.get("proteins") if mid == "metabolism" else genome
            if mid == "metabolism" and not inputs:
                raise ValueError("sin proteínas para metabolismo")
            result = module.run(ctx, inputs)
            elapsed = round(time.perf_counter() - t0, 2)
            ok = bool(result.ok)
            report["steps"].append({
                "module": mid, "status": "done" if ok else "error",
                "reason": result.error or "",
                "elapsed": elapsed,
                "outputs": {k: str(v) for k, v in (result.outputs or {}).items()},
            })
            done[mid] = ok
            if mid == "go_mf_cc" and ok:
                _copy_go_output(out_root, staged, genome)
        except Exception as exc:  # noqa: BLE001
            report["steps"].append({
                "module": mid, "status": "error",
                "reason": f"{type(exc).__name__}: {exc}",
                "elapsed": round(time.perf_counter() - t0, 2),
            })
            done[mid] = False
        report["ok"] = report["ok"] and done.get(mid, False)
    report["elapsed"] = round(time.perf_counter() - started, 2)
    report["ok"] = all(step["status"] in {"done", "skipped"}
                       for step in report["steps"])
    return report


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fasta", type=Path)
    ap.add_argument("--outdir", type=Path, default=Path("results"))
    ap.add_argument("--data-root", type=Path, default=Path("data"))
    ap.add_argument("--metabolism", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()
    res = run_in_memory(args.fasta.name, args.fasta.read_bytes(), args.outdir,
                        args.data_root, DEFAULT_OPTIONS, threads=args.threads)
    report = run_chain(res, args.data_root, args.outdir,
                       include_metabolism=args.metabolism)
    (args.outdir / f"{res['genome']}_modules.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
