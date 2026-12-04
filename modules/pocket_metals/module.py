"""Clasifica bolsillos por evidencia de iones metálicos.

No predice un sitio metálico de novo: integra evidencia ya calculada
(MetalPDB/BioLiP/UniProt, BioMetAll, LMetalSite) y deja una etiqueta explícita
por bolsillo. La etiqueta `metal_weak` es una hipótesis geométrica, no una
confirmación.
"""
from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

CURATED = Path("sigma/structures/pocket_metal_curated.tsv")
PREDICTED = Path("sigma/structures/pocket_metal_predictions_by_pocket.tsv")
CANDIDATES = Path("sigma/structures/pocket_candidates_enriched.tsv")


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _norm_rank(value: Any) -> str:
    try:
        return str(int(float(str(value).strip())))
    except (TypeError, ValueError):
        return str(value or "").strip()


def _int(value: Any) -> int:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return 0


def _classify(curated: dict[str, str] | None, predicted: list[dict[str, str]],
              min_sources: int = 1) -> dict[str, Any]:
    curated = curated or {}
    sources = _int(curated.get("n_sources"))
    overlap = _int(curated.get("n_metal_overlap"))
    n_sites = sum(_int(p.get("n_sites")) for p in predicted)
    tools = sorted({p.get("tool", "") for p in predicted if p.get("tool")})
    if overlap > 0 and sources >= min_sources:
        label = "metal"
    elif n_sites > 0:
        label = "metal_weak"
    elif curated:
        label = "no_metal"
    else:
        label = "no_data"
    return {
        "metal_label": label,
        "n_sites": n_sites,
        "tools": ";".join(tools),
    }


LMETALSITE_PY = Path(".scratch/venvs/lmetalsite/bin/python")
LMETALSITE_PREDICT = Path("scripts/structure/29_lmetalsite_predict.py")
LMETALSITE_MAP = Path("scripts/sigma/129_lmetalsite_map.py")
LMETALSITE_MODEL = Path(".scratch/models/Prot-T5-XL-U50")
CROSS = Path("sigma/structures/pocket_catalytic_cross.tsv")


def _denovo_lmetalsite(ctx: RunContext, genome: str,
                       max_proteins: int) -> tuple[list[dict], dict]:
    """LMetalSite de novo solo para los pockets del genoma activo.

    No ejecuta P2Rank/fpocket: exige que el genoma ya tenga pockets en
    ``pocket_catalytic_cross.tsv``. Es caro; se limita con ``max_proteins``.
    """
    root = Path(__file__).resolve().parents[2]
    cross_path = ctx.data_root / CROSS
    if not cross_path.exists():
        raise RuntimeError(f"Falta {cross_path}.")
    with cross_path.open(encoding="utf-8", errors="replace", newline="") as fh:
        cross = [r for r in csv.DictReader(fh, delimiter="\t")
                 if r.get("genome", "") == genome]
    if not cross:
        raise RuntimeError(f"No hay pockets en el catálogo para {genome}.")
    accessions = sorted({r.get("accession", "") for r in cross if r.get("accession")})
    if len(accessions) > max_proteins:
        raise RuntimeError(
            f"{len(accessions)} proteínas con pockets > max_proteins={max_proteins}. "
            "Sube el límite o usa el catálogo.")
    fasta_path = ctx.data_root / "annotations_ab_initio" / genome / "proteins.faa"
    seqs = {}
    if fasta_path.exists():
        name, chunks = "", []
        for line in fasta_path.read_text(errors="replace").splitlines():
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]; chunks = []
            else:
                chunks.append(line.strip())
        if name:
            seqs[name] = "".join(chunks)
    work = ctx.out_root / "pocket_metals" / f"{genome}_denovo"
    work.mkdir(parents=True, exist_ok=True)
    fasta = work / "targets.faa"
    written = 0
    with fasta.open("w", encoding="utf-8") as fh:
        for row in cross:
            acc = row.get("accession", "")
            pid = row.get("protein_id", "")
            seq = seqs.get(pid)
            if acc and seq:
                fh.write(f">{acc}\n{seq}\n"); written += 1
    if not written:
        raise RuntimeError("No se pudo mapear accession→proteína para el FASTA.")
    for req in (root / LMETALSITE_PY, root / LMETALSITE_PREDICT,
                root / LMETALSITE_MAP, root / LMETALSITE_MODEL):
        if not req.exists():
            raise RuntimeError(f"Falta prerrequisito LMetalSite: {req}")
    pred = work / "lmetalsite"
    cmd = [str(root / LMETALSITE_PY), str(root / LMETALSITE_PREDICT),
           "--fasta", str(fasta), "--out", str(pred),
           "--prot-t5", str(root / LMETALSITE_MODEL),
           "--threads", "1"]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True,
                       cwd=str(root), timeout=7200)
    except Exception as exc:  # noqa: BLE001
        raise RuntimeError(f"LMetalSite falló: {exc}") from exc
    pred_csv = pred / f"{fasta.stem}_predictions.csv"
    if not pred_csv.exists():
        raise RuntimeError(f"LMetalSite no escribió {pred_csv}.")
    sub = work / "cross.tsv"
    with sub.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cross[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(cross)
    pocket_out = work / "pocket_lmetalsite.tsv"
    cmd = [sys.executable, str(root / LMETALSITE_MAP),
           "--predictions", str(pred_csv), "--cross", str(sub),
           "--out", str(work), "--prefix", f"{genome}_lmetalsite",
           "--pocket-out", str(pocket_out)]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True,
                       cwd=str(root), timeout=1200)
    except Exception as exc:  # noqa: BLE001
        raise RuntimeError(f"mapeo LMetalSite falló: {exc}") from exc
    ls_by = {}
    with pocket_out.open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ls_by[(row.get("accession", ""), _norm_rank(row.get("pocket_rank")))] = row
    curated = []
    for row in cross:
        res = row.get("residues", "")
        curated.append({
            "accession": row.get("accession", ""),
            "pocket_rank": _norm_rank(row.get("pocket_rank")),
            "n_sources": "0", "n_metal_overlap": "0", "ions": "",
            "metal_residues": "", "sources": "", "max_confidence": "",
            "n_residues_pocket": str(len(res.split())),
            "pocket_type": row.get("pocket_type", ""),
        })
    return curated, ls_by


def _status(data_root: Path) -> ModuleStatus:
    curated = data_root / CURATED
    if not curated.exists():
        return ModuleStatus(False, (
            f"Falta {CURATED}.",
            "Genera la tabla de metales curados con el pipeline de bolsillos.",
        ))
    detail = {"curated": str(curated), "predicted": (data_root / PREDICTED).exists()}
    return ModuleStatus(True, detail=detail)


def _status_mode(data_root: Path, mode: str) -> ModuleStatus:
    base = _status(data_root)
    if mode == "catalog":
        return base
    if mode != "species":
        return ModuleStatus(False, (f"Modo no soportado: {mode}",))
    cross = data_root / CROSS
    lm = (Path(__file__).resolve().parents[2] / LMETALSITE_PY).exists()
    model = (Path(__file__).resolve().parents[2] / LMETALSITE_MODEL).exists()
    de_novo = cross.exists() and lm and model
    detail = {**base.detail, "catalog_cache": base.available,
              "de_novo_lmetalsite": de_novo, "cross": str(cross)}
    if de_novo:
        return ModuleStatus(True, detail=detail)
    return ModuleStatus(
        base.available,
        () if base.available else (
            "Sin cache de metales y sin prerrequisitos LMetalSite.",),
        detail=detail)


@credit("SRC:metalpdb", "SRC:biolip3", "SRC:uniprot", role="sitios metálicos curados")
@credit("SRC:biometall", "SRC:lmetalsite", "SRC:mib2", role="predicción geométrica")
@credit("SRC:p2rank", role="bolsillos")
def _run(ctx: RunContext, genome: str = "") -> ModuleResult:
    data = ctx.data_root
    mode = str(ctx.config.get("mode") or "catalog").strip().lower()
    custom = str(ctx.config.get("pockets_tsv") or "").strip()
    base_rows = _read_tsv(data / CURATED)
    curated_rows = _read_tsv(Path(custom)) if custom else base_rows
    if not curated_rows:
        return ModuleResult("pocket_metals", False,
                            error=f"Falta {CURATED} o la tabla indicada.")
    base_by = {(r.get("accession", ""), _norm_rank(r.get("pocket_rank"))): r
               for r in base_rows}
    pred_rows = _read_tsv(data / PREDICTED)
    cand_rows = _read_tsv(data / CANDIDATES)
    cand_by = {(r.get("accession", ""), _norm_rank(r.get("pocket_rank"))): r
               for r in cand_rows}
    denovo_used = False
    if mode == "species":
        if not genome:
            return ModuleResult("pocket_metals", False,
                                error="Selecciona un genoma para el modo especie.")
        curated_rows = [
            r for r in curated_rows
            if cand_by.get((r.get("accession", ""),
                            _norm_rank(r.get("pocket_rank"))), {}).get("genome")
            == genome
        ]
        lmetalsite_by = {}
        if not curated_rows:
            if not bool(ctx.config.get("allow_denovo", True)):
                return ModuleResult(
                    "pocket_metals", False,
                    error=(f"No hay pockets cacheados para {genome} y "
                           "allow_denovo=False."))
            try:
                curated_rows, lmetalsite_by = _denovo_lmetalsite(
                    ctx, genome, int(ctx.config.get("max_proteins", 50) or 50))
                denovo_used = True
            except Exception as exc:  # noqa: BLE001
                return ModuleResult("pocket_metals", False, error=str(exc))
        accessions = {r.get("accession", "") for r in curated_rows}
        pred_rows = [r for r in pred_rows if r.get("accession", "") in accessions]
    else:
        lmetalsite_by = {}
    min_sources = int(ctx.config.get("min_sources", 1) or 1)
    include_weak = bool(ctx.config.get("include_weak", True))
    only_metal = bool(ctx.config.get("only_metal", False))

    pred_by: dict[tuple[str, str], list[dict[str, str]]] = {}
    for row in pred_rows:
        key = (row.get("accession", ""), _norm_rank(row.get("pocket_rank")))
        pred_by.setdefault(key, []).append(row)
    rows: list[dict[str, Any]] = []
    for cur in curated_rows:
        acc = cur.get("accession", "")
        rank = _norm_rank(cur.get("pocket_rank"))
        if "n_sources" not in cur:
            cur = base_by.get((acc, rank), cur)
        preds = pred_by.get((acc, rank), [])
        cls = _classify(cur, preds, min_sources)
        label = cls["metal_label"]
        ls = lmetalsite_by.get((acc, rank), {})
        if str(ls.get("has_lmetalsite_site", "")).lower() in ("true", "1", "yes") and label == "no_metal":
            label = "metal_weak"
            cls["n_sites"] = max(cls["n_sites"], 1)
            cls["tools"] = ";".join(filter(None, [cls["tools"], "lmetalsite"]))
        if only_metal and label not in {"metal", "metal_weak"}:
            continue
        if not include_weak and label == "metal_weak":
            label = "no_metal"
        cand = cand_by.get((acc, rank), {})
        rows.append({
            "accession": acc,
            "pocket_rank": rank,
            "genome": cand.get("genome", ""),
            "protein_id": cand.get("protein_id", ""),
            "pocket_type": cur.get("pocket_type", ""),
            "score": cand.get("score", ""),
            "residues": cur.get("n_residues_pocket", ""),
            "metal_label": label,
            "ions": cur.get("ions", ""),
            "metal_residues": cur.get("metal_residues", ""),
            "curated_sources": cur.get("sources", ""),
            "curated_confidence": cur.get("max_confidence", ""),
            "curated_overlap": cur.get("n_metal_overlap", ""),
            "predicted_sites": cls["n_sites"],
            "predicted_tools": cls["tools"],
            "lmetalsite_site": ls.get("has_lmetalsite_site", ""),
            "lmetalsite_residues": ls.get("lmetalsite_residues", ""),
            "lmetalsite_metals": ls.get("lmetalsite_metals", ""),
            "lmetalsite_prob": ls.get("lmetalsite_max_prob", ""),
            "notes": ("metal curado" if label == "metal" else
                      "predicción geométrica; no confirma metal" if label == "metal_weak"
                      else "sin evidencia de metal" if label == "no_metal"
                      else "sin datos"),
        })

    outdir = ctx.out_root / "pocket_metals"
    outdir.mkdir(parents=True, exist_ok=True)
    stem = f"{genome}_pocket_metal_labels" if mode == "species" else "pocket_metal_labels"
    path = outdir / f"{stem}.tsv"
    fields = ["accession", "pocket_rank", "genome", "protein_id", "pocket_type",
              "score", "residues", "metal_label", "ions", "metal_residues",
              "curated_sources", "curated_confidence", "curated_overlap",
              "predicted_sites", "predicted_tools", "lmetalsite_site",
              "lmetalsite_residues", "lmetalsite_metals", "lmetalsite_prob",
              "notes"]
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    counts: dict[str, int] = {}
    for row in rows:
        counts[row["metal_label"]] = counts.get(row["metal_label"], 0) + 1
    summary = outdir / "pocket_metals_summary.json"
    summary.write_text(json.dumps({
        "rows": len(rows),
        "by_label": dict(sorted(counts.items())),
        "mode": mode,
        "genome": genome if mode == "species" else "",
        "denovo_used": denovo_used,
        "max_proteins": int(ctx.config.get("max_proteins", 50) or 50),
        "source": ("de_novo_lmetalsite" if denovo_used
                   else "catalog_cache" if mode == "species" else "catalog"),
        "sources": {
            "curated": str(data / CURATED),
            "predicted": str(data / PREDICTED),
            "candidates": str(data / CANDIDATES),
        },
        "rule": "metal = curado con solapamiento y fuentes; metal_weak = predicción geométrica; no_metal = sin evidencia",
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    ctx.results["pocket_metals"] = [path]
    return ModuleResult("pocket_metals", True,
                        outputs={"labels": path, "summary": summary},
                        metrics={"rows": len(rows), **counts},
                        warnings=[
            "`metal_weak` no confirma un ion; solo prioriza.",
            ("Modo especie de novo: LMetalSite calculado solo para este "
             "genoma." if denovo_used else
             "Modo especie: se reutiliza el catálogo; no se recalcularon "
             "P2Rank/LMetalSite/BioMetAll." if mode == "species" else
             "Modo catálogo: no usa una especie activa."),
        ])


def _selftest() -> str:
    assert _classify(None, [], 1)["metal_label"] == "no_data"
    assert _classify({"n_metal_overlap": "2", "n_sources": "1"}, [], 1)["metal_label"] == "metal"
    assert _classify({}, [{"n_sites": "3", "tool": "biometall"}], 1)["metal_label"] == "metal_weak"
    return "reglas de etiqueta metálica OK"


MODULE = Module(
    id="pocket_metals",
    name="Metales en bolsillos",
    summary="Clasifica cada bolsillo como metal, metal_weak o sin evidencia, "
            "con iones, fuentes y confianza.",
    order=42,
    category="estructura",
    scope="catalog_species",
    modes=('catalog', 'species'),
    options=(
        Option("mode", "Fuente", "select", "species",
               choices=("catalog", "species"),
               help="Catálogo global o subconjunto de la especie activa (cache)."),
        Option("include_weak", "Incluir metal_weak", "bool", True,
               help="Mantiene la predicción geométrica como etiqueta débil."),
        Option("allow_denovo", "Permitir de novo", "bool", False,
               help="Si no hay cache, corre LMetalSite solo para este genoma."),
        Option("max_proteins", "Máximo de proteínas de novo", "int", 50,
               min=1, max=500, step=1, advanced=True,
               help="Límite de seguridad para LMetalSite CPU."),
        Option("only_metal", "Solo bolsillos con metal", "bool", False,
               help="Filtra metal y metal_weak; excluye no_metal/no_data."),
        Option("min_sources", "Fuentes curadas mínimas", "int", 1,
               min=1, max=5, step=1, advanced=True,
               help="Cuántas fuentes curadas debe tener un metal para etiquetarlo."),
        Option("pockets_tsv", "Tabla de bolsillos (opcional)", "text", "",
               advanced=True,
               help="Ruta a una tabla con accession/pocket_rank; vacío usa la del proyecto."),
    ),
    docs="modules/pocket_metals/README.md",
    input_kind="genome",
    run_label="Clasificar metales",
    consumes=("pockets", "metal_evidence"),
    produces=("pocket_metal_labels",),
    deliverable="pocket_metal_labels",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    mode_status_fn=_status_mode,
    estimate_fn=lambda cfg: ("~2 s (cache de especie)" if cfg.get("mode") == "species"
                             else "~2 s (catálogo)"),
)
