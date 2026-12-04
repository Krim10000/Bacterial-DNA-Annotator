#!/usr/bin/env python3
"""Analiza proteínas seleccionadas con herramientas elegidas por el usuario.

Lee un ``selection.json`` generado por la GUI, ejecuta catálogo-primero y luego
las herramientas seleccionadas. El plegado previo (si se pide) es serial por
RAM; el resto puede usar varios workers.
"""
from __future__ import annotations

import argparse
import json
import sys
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "webapp"))

import function_catalog as FC  # noqa: E402
import folding_everywhere as FE  # noqa: E402
import fold_benchmarks as FB  # noqa: E402
import structure_cross as SC  # noqa: E402

LOCK = threading.Lock()


def log(message: str, lines: list[str]) -> None:
    with LOCK:
        lines.append(message)
        print(message, flush=True)


def pdb_for(row: dict, catalog: dict) -> str:
    structure = (catalog or {}).get("structure") or {}
    path = structure.get("abs_path") or row.get("pdb") or ""
    return str(path) if path and Path(path).is_file() else ""


def analyze_one(row: dict, tools: list[str], data_root: Path, project_out: Path,
                force: bool, lines: list[str]) -> dict:
    protein_id = row.get("protein_id", "")
    seq = row.get("sequence", "")
    result: dict = {"protein_id": protein_id, "genome": row.get("genome", ""),
                    "length": row.get("length", len(seq)), "tools": {},
                    "status": "ok"}
    previous = FC.last_analysis(project_out, seq)
    if previous and not force:
        result.update({"status": "skipped", "catalog": {"match": "registro"},
                       "analyzed_at": previous.get("analyzed_at", "")})
        log(f"  ↷ {protein_id}: ya analizado; omitido", lines)
        return result
    lookup = FC.lookup_sequence(seq, data_root, project_out)
    result["catalog"] = {
        "match": lookup.get("match", "none"),
        "found": bool(lookup.get("found")),
        "accession": lookup.get("accession", ""),
        "product": (lookup.get("function") or {}).get("description", ""),
    }
    catalog_evidence = lookup.get("catalog") or {}
    source = "catalogo"
    if "function" in tools:
        result["tools"]["function"] = FC.sequence_function(seq, data_root,
                                                           project_out)
        source = "catalogo+funcion"
    pdb = pdb_for(row, catalog_evidence)
    if tools and any(tool in ("pockets", "fpocket", "enzymm") for tool in tools):
        if not pdb:
            result["status"] = "requires_fold"
            result["note"] = "requiere pliegue antes de analizar la estructura"
            log(f"  ⚠ {protein_id}: sin PDB; herramientas estructurales omitidas",
                lines)
        else:
            if "pockets" in tools:
                reused = catalog_evidence.get("pockets") or []
                result["tools"]["pockets"] = (
                    {"ok": True, "pockets": reused, "reused": True}
                    if reused else FC.run_p2rank(pdb, project_out))
                log(f"  🧩 {protein_id}: "
                    f"{len(result['tools']['pockets'].get('pockets') or [])} "
                    f"bolsillos", lines)
            if "fpocket" in tools:
                result["tools"]["fpocket"] = FC.run_fpocket(pdb, project_out)
                log(f"  🕳 {protein_id}: "
                    f"{len(result['tools']['fpocket'].get('pockets') or [])} "
                    f"bolsillos fpocket", lines)
            if "enzymm" in tools:
                result["tools"]["enzymm"] = FC.run_enzymm(pdb, project_out)
                log(f"  ⚗ {protein_id}: "
                    f"{len(result['tools']['enzymm'].get('hits') or [])} "
                    f"plantillas M-CSA", lines)
            p2 = (result["tools"].get("pockets") or {}).get("pockets") or []
            fp = (result["tools"].get("fpocket") or {}).get("pockets") or []
            if "enzymm" in tools and (p2 or fp):
                result["cross"] = SC.cross_hits(
                    (result["tools"].get("enzymm") or {}).get("hits") or [],
                    p2, fp)
                log(f"  🔗 {protein_id}: "
                    f"{sum(1 for row in result['cross'] if row['catalytic_overlap'])} "
                    f"hits dentro de bolsillos", lines)
    if "prosite" in tools:
        result["tools"]["prosite"] = FC.run_prosite(seq)
        log(f"  🔤 {protein_id}: "
            f"{len(result['tools']['prosite'].get('hits') or [])} "
            f"motivos PROSITE", lines)
    if "alphafill" in tools:
        accession = (lookup.get("accession") or row.get("accession")
                     or (catalog_evidence.get("structure") or {}).get("accession", ""))
        if accession:
            result["tools"]["alphafill"] = FC.run_alphafill(accession)
            log(f"  🧪 {protein_id}: AlphaFill reutilizado", lines)
        else:
            result["tools"]["alphafill"] = FC.run_alphafill("")
            log(f"  ⚠ {protein_id}: AlphaFill omitido (sin accesión)", lines)
    if "metals" in tools:
        reused = (catalog_evidence.get("metals") or {}).get("predicted") or []
        if reused:
            result["tools"]["metals"] = {"ok": True, "ions": {},
                                         "reused": True, "predicted": reused}
        else:
            result["tools"]["metals"] = FC.run_lmetalsite(seq, project_out)
        log(f"  🪙 {protein_id}: metales", lines)
    product = ""
    function = result["tools"].get("function") or {}
    product = (function.get("row") or {}).get("product", "")
    record = FC.record_analysis(
        project_out, seq, genome=row.get("genome", ""), protein_id=protein_id,
        match=lookup.get("match", ""), found=bool(lookup.get("found") or function),
        product=product, accession=lookup.get("accession", ""),
        forced=force, source=source)
    result["analyzed_at"] = record["analyzed_at"]
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", type=Path, required=True)
    args = parser.parse_args(argv)
    spec = json.loads(args.spec.read_text(encoding="utf-8"))
    data_root = Path(spec["data_root"])
    out_root = Path(spec["out_root"])
    project_out = Path(spec.get("project_out_root") or out_root)
    proteins = list(spec.get("proteins") or [])
    tools = list(spec.get("tools") or [])
    workers = max(1, min(8, int(spec.get("workers") or 1)))
    auto_fold = bool(spec.get("auto_fold"))
    force = bool(spec.get("force"))
    if "metals" in tools:
        # LMetalSite es pesado en CPU/RAM; no lanzar muchos en paralelo.
        capped = 1
        if capped != workers:
            print(f"AVISO: LMetalSite limita workers a {capped} "
                  f"(pediste {workers})", flush=True)
            workers = capped
    lines: list[str] = []
    total = len(proteins)
    print(f"cola de análisis: {total} proteínas · herramientas={tools} · "
          f"workers={workers} · auto_fold={auto_fold}", flush=True)
    if auto_fold:
        print("fase de plegado: catálogo primero; solo se pliega lo que no "
              "tenga estructura catalogada", flush=True)
        for index, row in enumerate(proteins, 1):
            if not row.get("sequence"):
                continue
            if row.get("folded") and row.get("pdb"):
                continue
            if row.get("length", 0) > FE.MAX_LEN:
                continue
            # Catálogo primero: no gastar CPU plegando una estructura que ya
            # existe (AFDB/ESMFold-Kaggle/PDB catalogado).
            lookup = FC.lookup_sequence(row["sequence"], data_root, project_out)
            structure = (lookup.get("catalog") or {}).get("structure") or {}
            catalog_pdb = structure.get("abs_path") or row.get("pdb") or ""
            if catalog_pdb and Path(catalog_pdb).is_file():
                row["folded"] = True
                row["pdb"] = str(catalog_pdb)
                print(f"catálogo [{index}/{total}] {row['protein_id']}: "
                      f"estructura {structure.get('source', 'catalogada')} "
                      f"reutilizada; no se pliega", flush=True)
                continue
            print(f"plegando estructura [{index}/{total}] {row['protein_id']} "
                  f"({row['length']} aa)…", flush=True)
            try:
                folded = FE.fold_sequence(row["sequence"],
                                          out_root=project_out / "esmfold_cpu",
                                          name=row["protein_id"])
                row["folded"] = bool(folded.get("ok"))
                row["pdb"] = folded.get("pdb", "")
                if folded.get("ok"):
                    FB.record(project_out, folded, protein_id=row["protein_id"],
                              genome=row.get("genome", ""), source="analisis")
            except Exception as exc:  # noqa: BLE001
                print(f"  ❌ pliegue falló: {type(exc).__name__}: {exc}",
                      flush=True)
    results: list[dict] = []
    completed = 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(analyze_one, row, tools, data_root, project_out,
                        force, lines): row
            for row in proteins
        }
        for future in as_completed(futures):
            completed += 1
            row = futures[future]
            try:
                result = future.result()
            except Exception as exc:  # noqa: BLE001
                result = {"protein_id": row.get("protein_id", ""),
                          "status": "error",
                          "error": f"{type(exc).__name__}: {exc}"}
            results.append(result)
            print(f"[{completed}/{total}] {result.get('protein_id', '')} · "
                  f"{result.get('status', '')}", flush=True)
            summary = {"n": total, "done": completed, "tools": tools,
                       "workers": workers, "results": results,
                       "shared_templates": SC.shared_templates(results),
                       "findings": SC.interesting_findings(results)}
            out_root.mkdir(parents=True, exist_ok=True)
            (out_root / "analysis_summary.json").write_text(
                json.dumps(summary, ensure_ascii=False, indent=2),
                encoding="utf-8")
    ok = sum(1 for item in results if item.get("status") == "ok")
    print(f"terminado: {ok}/{total} analizadas "
          f"({sum(1 for item in results if item.get('status') == 'skipped')} "
          f"omitidas por registro)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
