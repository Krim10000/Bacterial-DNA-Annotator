#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Runner multi-caso para substrate_scan (144 → 141 → 142).

Lee un TSV de casos y ejecuta cada uno en un directorio aislado. Reanudable:
si el resumen existe y status=done, se omite salvo --force.

Columnas:
    case_id accession pocket_rank genome pwm top skip_motif status notes
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
DEFAULT_CASES = ROOT / "data" / "cases" / "substrate_cases.tsv"
DEFAULT_OUT = ROOT / "data" / "sigma" / "structures" / "cases"
VERSION = "substrate_cases_v1_2026-11-29"


def read_cases(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run_case(case: dict, out: Path, force: bool = False) -> dict:
    case_id = str(case.get("case_id") or "").strip()
    if not case_id:
        raise ValueError("case_id vacío")
    work = out / case_id
    work.mkdir(parents=True, exist_ok=True)
    summary = work / "substrate_scan_summary.json"
    if summary.exists() and not force:
        data = json.loads(summary.read_text(encoding="utf-8"))
        if data.get("status") == "done":
            return {"case_id": case_id, "status": "skipped", "reason": "done"}
    acc = case["accession"].strip().upper()
    rank = str(case["pocket_rank"]).strip()
    genome = case["genome"].strip()
    pwm = ROOT / case.get("pwm", "data/reference/merops_m16_pwm.tsv")
    top = int(case.get("top", 50) or 50)
    skip_motif = str(case.get("skip_motif", "")).lower() in {"1", "true", "yes", "si", "sí"}
    adapter = str(case.get("adapter") or "").strip().lower()
    if not adapter:
        adapter = "m20" if "m20" in str(case.get("pwm", "")) else "small_molecule" if "small" in str(case.get("pwm", "")) else "protease"
    proteome = ROOT / "data" / "annotations_ab_initio" / genome / "proteins.faa"
    if not proteome.exists():
        return {"case_id": case_id, "status": "blocked",
                "reason": f"falta {proteome}"}
    python = sys.executable
    card = work / f"{acc}_p{rank}_card.json"
    steps = [
        [python, str(ROOT / "scripts/sigma/144_candidate_card.py"),
         "--accession", acc, "--pocket-rank", rank,
         "--out", str(work), "--docs", str(work / "docs")],
    ]
    if adapter == "small_molecule":
        steps.append([python, str(ROOT / "scripts/sigma/150_small_molecule.py"),
                      "--accession", acc, "--pocket-rank", rank,
                      "--out", str(work), "--card", str(card),
                      "--top", str(top)])
    elif adapter == "m20":
        steps.append([python, str(ROOT / "scripts/sigma/147_m20_cterm_scan.py"),
                      "--model", str(ROOT / "data/reference/merops_m20_cterm_model.json"),
                      "--proteome", str(proteome), "--out", str(work),
                      "--tag", f"{acc}_p{rank}", "--top", str(top)])
    else:
        steps.append([python, str(ROOT / "scripts/sigma/141_catalytic_funnel.py"),
                      "--protease", acc, "--pocket", rank,
                      "--proteome", str(proteome),
                      "--pwm", str(pwm), "--top", str(top), "--out", str(work)]
                     + (["--skip-motif"] if skip_motif else []))
        steps.append([python, str(ROOT / "scripts/sigma/142_substrate_refine.py"),
                      "--candidates", str(work / f"catalytic_funnel_{acc}_p{rank}.tsv"),
                      "--proteome", str(proteome), "--out", str(work),
                      "--top", str(min(20, top))])
    logs = []
    for i, cmd in enumerate(steps, 1):
        r = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True,
                           timeout=3600)
        logs.append({"step": i, "returncode": r.returncode,
                     "stderr": (r.stderr or "")[-800:]})
        if r.returncode != 0:
            (work / "case_status.json").write_text(json.dumps({
                "case_id": case_id, "status": "failed", "logs": logs,
            }, ensure_ascii=False, indent=2), encoding="utf-8")
            return {"case_id": case_id, "status": "failed",
                    "reason": logs[-1]["stderr"]}
    card_data = json.loads(card.read_text(encoding="utf-8")) if card.exists() else {}
    outputs = {"card": str(card)}
    if adapter == "small_molecule":
        outputs["candidates"] = str(work / f"{acc}_p{rank}_small_molecule.tsv")
    elif adapter == "m20":
        outputs["cterm"] = str(work / f"m20_cterm_scan_{acc}_p{rank}.tsv")
    else:
        outputs["funnel"] = str(work / f"catalytic_funnel_{acc}_p{rank}.tsv")
        outputs["refined"] = str(work / f"substrate_refined_{acc}_p{rank}.tsv")
        outputs["docking_queue"] = str(work / f"docking_queue_{acc}_p{rank}.tsv")
    from modules.substrate_search.adapters import ADAPTERS
    from modules.substrate_search.module import (
        _rows_cterm, _rows_protease, _rows_small, _write_contract)
    key = {"m16": "protease/m16", "m13": "protease/m13",
           "s1": "protease/s1", "m20": "protease/m20",
           "small_molecule": "small_molecule"}.get(adapter)
    spec = ADAPTERS.get(key or "", {"substrate_type": "unknown",
                                    "benchmark_status": "none",
                                    "experimental_status": "not_tested"})
    if adapter == "small_molecule":
        source = outputs.get("candidates", "")
        hrows = _rows_small(Path(source), key, spec) if source else []
    elif adapter == "m20":
        source = outputs.get("cterm", "")
        hrows = _rows_cterm(Path(source), key, spec) if source else []
    else:
        source = outputs.get("refined") or outputs.get("funnel") or ""
        hrows = _rows_protease(Path(source), key, spec) if source else []
    result_path, hyp_path = _write_contract(
        work, acc, rank, genome, key or adapter, spec, card_data,
        "exploratory", adapter, card_data.get("warnings", []),
        hrows, source)
    outputs["result"] = str(result_path)
    outputs["hypotheses"] = str(hyp_path)
    data = {
        "version": VERSION, "case_id": case_id, "status": "done",
        "accession": acc, "pocket_rank": rank, "genome": genome,
        "adapter": adapter,
        "identity_class": card_data.get("identity", {}).get("class"),
        "candidate_status": card_data.get("status"),
        "warnings": card_data.get("warnings", []),
        "outputs": outputs, "logs": logs,
    }
    summary.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n",
                       encoding="utf-8")
    return {"case_id": case_id, "status": "done",
            "identity_class": data["identity_class"]}


def selftest() -> str:
    cases = read_cases(DEFAULT_CASES)
    assert cases and "case_id" in cases[0]
    return "substrate cases OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cases", type=Path, default=DEFAULT_CASES)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    cases = read_cases(args.cases)
    if args.limit:
        cases = cases[:args.limit]
    args.out.mkdir(parents=True, exist_ok=True)
    results = []
    for case in cases:
        if args.dry_run:
            results.append({"case_id": case.get("case_id"), "status": "dry_run"})
            continue
        results.append(run_case(case, args.out, args.force))
    with (args.out / "cases_status.tsv").open("w", encoding="utf-8",
                                              newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["case_id", "status", "identity_class",
                                           "reason"], delimiter="\t")
        w.writeheader()
        for r in results:
            w.writerow({k: r.get(k, "") for k in w.fieldnames})
    print(json.dumps(results, ensure_ascii=False, indent=1))
    return 0 if all(r["status"] in {"done", "skipped", "dry_run"} for r in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
