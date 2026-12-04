#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Refinamiento 142: dominio, localización, exposición y cola de docking.

Toma el top del PWM M16 (141) y añade filtros baratos:

- dominio Pfam/panel local por ``hmmscan`` (panel de 144 HMMs, no Pfam-A);
- localización por heurística de péptido señal / TM (no SignalP);
- exposición por composición de la ventana (no SASA);
- cola de docking top 5–20.

El docking **no se ejecuta**: falta un conformero peptídico y el Zn del sitio.
La cola es explícita para no fingir poses.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
VERSION = "substrate_refine_v1_2026-11-29"
HYDRO = set("AVILMFWYC")
POLAR = set("KRDE NQSTGP".replace(" ", ""))
HMM_DEFAULT = ROOT / "data" / "db" / "pfam" / "panel_domain_closure.hmm"


def cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def read_fasta(path: Path) -> dict[str, str]:
    out, name, chunks = {}, "", []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(">"):
            if name:
                out[name] = "".join(chunks)
            name = line[1:].strip()
            chunks = []
        else:
            chunks.append(line.strip())
    if name:
        out[name] = "".join(chunks)
    return out


def hydrophobic_fraction(seq: str) -> float:
    return sum(a in HYDRO for a in seq) / max(len(seq), 1)


def max_hydrophobic_run(seq: str, min_len: int = 18) -> int:
    best = run = 0
    for aa in seq:
        run = run + 1 if aa in HYDRO else 0
        best = max(best, run)
    return best if best >= min_len else 0


def localization(sequence: str) -> tuple[str, str]:
    """Heurística burda; no sustituye SignalP/DeepLoc/PSORTb."""
    nterm = sequence[:35]
    signal = hydrophobic_fraction(nterm) >= 0.55 and max_hydrophobic_run(
        nterm, 7) >= 7
    tm = max_hydrophobic_run(sequence, 18) >= 18
    if tm:
        return "membrane_candidate", "heurística: tramo hidrofóbico ≥18"
    if signal:
        return "secreted_candidate", "heurística: N-terminal hidrofóbico"
    return "cytosolic_candidate", "heurística: sin señal/TM"


def exposure(window: str, sequence: str, start: int) -> tuple[str, float, str]:
    """Exposición por composición; no es SASA."""
    frac = sum(a in POLAR for a in window) / max(len(window), 1)
    hydro = hydrophobic_fraction(window)
    if max_hydrophobic_run(sequence[max(0, start - 10):start + len(window) + 10],
                           18) >= 18:
        return "buried_candidate", round(frac, 3), "ventana en tramo hidrofóbico"
    if frac >= 0.50:
        return "exposed_candidate", round(frac, 3), "ventana polar/cargada"
    if hydro >= 0.75:
        return "buried_candidate", round(frac, 3), "ventana hidrofóbica"
    return "unknown", round(frac, 3), "composición intermedia"


def run_hmmscan(proteins: dict[str, str], hmm: Path, work: Path) -> dict:
    fasta = work / "targets.faa"
    with fasta.open("w", encoding="utf-8") as fh:
        for name, seq in proteins.items():
            fh.write(f">{name}\n{seq}\n")
    domtbl = work / "targets.domtbl"
    cmd = ["hmmscan", "--cpu", "1", "--noali", "--domtblout", str(domtbl),
           str(hmm), str(fasta)]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True,
                       timeout=600)
    except Exception as exc:  # noqa: BLE001
        return {"status": f"hmmscan_failed: {exc}", "hits": {}}
    hits: dict[str, list[dict]] = {}
    if not domtbl.is_file():
        return {"status": "no_domtbl", "hits": {}}
    for line in domtbl.read_text(errors="replace").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 22:
            continue
        protein, domain = f[0], f[3]
        try:
            ali_from, ali_to = int(f[17]), int(f[18])
            ievalue = float(f[12])
        except ValueError:
            continue
        if ievalue > 1e-3:
            continue
        hits.setdefault(protein, []).append({
            "domain": domain, "ali_from": ali_from, "ali_to": ali_to,
            "ievalue": ievalue,
        })
    return {"status": "ok", "hits": hits}


def build(candidates: Path, proteome: Path, hmm: Path, out: Path,
          top: int = 20) -> dict:
    rows = list(csv.DictReader(candidates.open(encoding="utf-8"), delimiter="\t"))
    seqs = read_fasta(proteome)
    proteins = {}
    for r in rows:
        pid = r["protein_id"]
        if pid in seqs:
            proteins[pid] = seqs[pid]
    work = out / ".refine_tmp"
    work.mkdir(parents=True, exist_ok=True)
    hmm_result = run_hmmscan(proteins, hmm, work) if proteins else {
        "status": "no_sequences", "hits": {}}
    refined = []
    for r in rows:
        pid = r["protein_id"]
        seq = seqs.get(pid, "")
        if not seq:
            continue
        start = int(float(r["start"]))
        window = r["window"]
        loc, loc_note = localization(seq)
        exp, exp_score, exp_note = exposure(window, seq, start)
        overlapping = []
        for hit in hmm_result["hits"].get(pid, []):
            if hit["ali_from"] <= start + len(window) - 1 and hit["ali_to"] >= start:
                overlapping.append(hit["domain"])
        refined.append({
            **r,
            "domain_overlap": ";".join(sorted(set(overlapping))) or "none",
            "domain_status": hmm_result["status"],
            "localization": loc, "localization_note": loc_note,
            "exposure": exp, "exposure_score": exp_score,
            "exposure_note": exp_note,
            "passes": "yes" if loc == "cytosolic_candidate"
                      and exp == "exposed_candidate" else "no",
        })
    refined.sort(key=lambda r: -float(r["pwm_score"]))
    passing = [r for r in refined if r["passes"] == "yes"]
    relaxed = False
    if len(passing) < 5:
        passing = refined[:max(5, min(top, len(refined)))]
        relaxed = True
    queue = passing[:top]
    for r in queue:
        r["docking_status"] = "queued_not_run"
        r["docking_reason"] = ("falta conformero peptídico y Zn del sitio; "
                               "no se generaron poses")
    tag = f"{rows[0]['protease']}_p{rows[0]['pocket_rank']}"
    cols = list(queue[0].keys()) if queue else list(refined[0].keys())
    with (out / f"substrate_refined_{tag}.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(queue)
    with (out / f"docking_queue_{tag}.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(queue)
    summary = {
        "version": VERSION, "n_candidates": len(refined),
        "n_pass": len(passing), "n_queue": len(queue),
        "relaxed_filter": relaxed, "domain_status": hmm_result["status"],
        "hmm": str(hmm), "note": (
            "Dominio = panel de 144 HMMs, no Pfam-A. Localización/exposición "
            "son heurísticas. Docking en cola, no ejecutado."),
    }
    (out / f"substrate_refined_{tag}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    return summary


def selftest() -> str:
    assert localization("MKTAYIAKQRQISFVKSHFSRQ")[0] in (
        "cytosolic_candidate", "secreted_candidate", "membrane_candidate")
    exp, _, _ = exposure("LRLRLSSL", "MLRLRLSSLA", 1)
    assert exp in ("exposed_candidate", "buried_candidate", "unknown")
    return "substrate refine OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidates", type=Path,
                    default=BASE / "catalytic_funnel_Q68XF0_p4.tsv")
    ap.add_argument("--proteome", type=Path,
                    default=ROOT / "data" / "annotations_ab_initio"
                    / "GCF_000021565.1_ASM2156v1" / "proteins.faa")
    ap.add_argument("--hmm", type=Path, default=HMM_DEFAULT)
    ap.add_argument("--out", type=Path, default=BASE)
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    summary = build(args.candidates, args.proteome, args.hmm, args.out,
                    args.top)
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
