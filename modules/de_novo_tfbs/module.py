"""Motivos de novo por promotor, sin usar regulón documentado.

No asigna nombre de TF: publica clase de motivo TREEMM y promotor. Es la capa
independiente que luego debe cruzarse con inventario/estructura para nombrar.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "de_novo_tfbs"
VERSION = "0.1.0"
COLUMNS = ("genome", "operon_id", "contig", "strand", "tss", "window_start",
           "window_end", "motif_class", "source", "evidence", "claim_level",
           "status")


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        import csv
        return list(csv.DictReader(fh, delimiter="\t"))


def _write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    import csv
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader(); w.writerows(rows)


def build(data_root: Path, out_root: Path, genome: str,
          *, include_no_motif: bool = False) -> dict[str, Any]:
    candidates = out_root / "sigma_general" / genome / "promoter_candidates.tsv"
    rows = _read_tsv(candidates)
    out: list[dict[str, str]] = []
    for row in rows:
        motif = (row.get("treemm_motif") or "").strip()
        if not motif and not include_no_motif:
            continue
        out.append({
            "genome": genome,
            "operon_id": row.get("operon_id", ""),
            "contig": row.get("contig", ""),
            "strand": row.get("strand", ""),
            "tss": row.get("tss", ""),
            "window_start": row.get("window_start", ""),
            "window_end": row.get("window_end", ""),
            "motif_class": motif,
            "source": "sigma_general/treemm",
            "evidence": ("TREEMM class asignada por sigma_general; "
                         "no es TF nombrado" if motif else
                         "sin clase TREEMM"),
            "claim_level": "de_novo_motif" if motif else "not_checked",
            "status": "candidate" if motif else "not_checked",
        })
    return {"genome": genome, "rows": out,
            "available": bool(rows),
            "n_rows": len(out),
            "n_motifs": len({r["motif_class"] for r in out if r["motif_class"]}),
            "source": str(candidates)}


def status_fn(data_root: Path) -> ModuleStatus:
    return ModuleStatus(True, detail={"inputs": "sigma_general output"})


@credit("SRC:treemm", role="motivos de promotor")
def run_fn(ctx: RunContext, genome: str = "") -> ModuleResult:
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Falta genoma.")
    result = build(ctx.data_root, ctx.out_root, genome)
    out = ctx.out_root / MODULE_ID / genome / "de_novo_tfbs.tsv"
    _write_tsv(out, result["rows"])
    summary = ctx.out_root / MODULE_ID / genome / "summary.json"
    import json
    summary.parent.mkdir(parents=True, exist_ok=True)
    summary.write_text(json.dumps({k: v for k, v in result.items() if k != "rows"},
                                  ensure_ascii=False, indent=2), encoding="utf-8")
    warnings = [] if result["available"] else [
        "sin salida sigma_general; ejecutar sigma_general primero"]
    return ModuleResult(MODULE_ID, True, outputs={"table": out, "summary": summary},
                        metrics={"n_rows": result["n_rows"],
                                 "n_motifs": result["n_motifs"]},
                        warnings=tuple(warnings))


def selftest_fn() -> str:
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp); data = root / "data"; out = root / "out"
        d = out / "sigma_general" / "g"; d.mkdir(parents=True)
        (d / "promoter_candidates.tsv").write_text(
            "operon_id\tcontig\tstrand\ttss\twindow_start\twindow_end\ttreemm_motif\n"
            "o1\tc\t+\t10\t1\t9\ttreemm:1\n"
            "o2\tc\t-\t20\t11\t19\t\n", encoding="utf-8")
        r = build(data, out, "g")
        assert r["n_rows"] == 1 and r["n_motifs"] == 1
        assert r["rows"][0]["motif_class"] == "treemm:1"
    return "de_novo_tfbs OK: TREEMM sin nombre de TF"


MODULE = Module(
    id=MODULE_ID, name="Motivos de novo por promotor",
    summary="Publica clases TREEMM por promotor sin usar regulón documentado; "
            "no asigna nombre de TF.",
    order=47, category="regulación", scope="catalog_species",
    modes=("species",), version=VERSION, experimental=True,
    consumes=("promoter_candidates",), produces=("de_novo_tfbs",),
    options=(Option("include_no_motif", "Incluir sin motivo", "bool", False),),
    docs="modules/de_novo_tfbs/README.md", input_kind="genome",
                                         deliverable="de_novo_tfbs",
    run_label="Extraer motivos de novo", run_fn=run_fn,
    selftest_fn=selftest_fn, status_fn=status_fn,
)
