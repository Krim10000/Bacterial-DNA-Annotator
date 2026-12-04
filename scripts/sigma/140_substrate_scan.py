#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Escaneo exploratorio de compatibilidad péptido–pocket (módulo 140).

No es docking ni predicción de sustrato. Dado un pocket metálico y el proteoma
del organismo, genera ventanas peptídicas y las ordena por compatibilidad
fisicoquímica global con el pocket (hidrofobicidad, carga, aromaticidad,
volumen y motivo S1/S1'). Es un filtro para generar hipótesis.

Salidas:
    data/sigma/structures/substrate_scan_<acc>_p<rank>.tsv
    data/sigma/structures/substrate_scan_<acc>_p<rank>_summary.json
    docs/POCKET_SUBSTRATE_SCAN.md
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
VERSION = "substrate_scan_v1_2026-11-28"
HYDRO = set("AVILMFWYC")
AROM = set("FWYH")
POS = set("KRH")
NEG = set("DE")
POLAR = set("STNQ")
VOLUME = {"A": 1, "G": 1, "S": 2, "C": 2, "T": 3, "V": 4, "I": 4,
          "L": 4, "M": 4, "F": 5, "W": 5, "Y": 5, "H": 3, "D": 3,
          "E": 3, "N": 3, "Q": 3, "K": 4, "R": 4, "P": 3}


def cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def pdb_sequence(path: Path) -> str:
    aa3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
           "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
           "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
           "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
    residues, order = {}, []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM") or line[12:16].strip() != "CA":
            continue
        if line[21] != "A":
            continue
        key = line[22:26]
        if key not in residues:
            residues[key] = aa3.get(line[17:20].strip(), "X")
            order.append(key)
    return "".join(residues[k] for k in order)


def profile(sequence: str) -> dict:
    n = max(len(sequence), 1)
    charge = sum(1 for a in sequence if a in POS) - sum(
        1 for a in sequence if a in NEG)
    return {
        "n": len(sequence),
        "hydro": sum(a in HYDRO for a in sequence) / n,
        "charge": charge / n,
        "arom": sum(a in AROM for a in sequence) / n,
        "volume": sum(VOLUME.get(a, 3) for a in sequence) / (5 * n),
    }


def score_window(window: str, pocket: dict) -> dict:
    pep = profile(window)
    hydro = 1 - abs(pep["hydro"] - pocket["hydro"])
    charge = 1 - abs((pep["charge"] + 1) / 2 - (pocket["charge"] + 1) / 2)
    arom = 1 - abs(pep["arom"] - pocket["arom"])
    volume = 1 - abs(pep["volume"] - pocket["volume"])
    center = window[len(window) // 2] if window else "X"
    next_aa = window[len(window) // 2 + 1] if len(window) > 1 else "X"
    motif = (1.0 if center in HYDRO | AROM else 0.0) * 0.6 + \
            (1.0 if next_aa in POLAR | set("AG") else 0.0) * 0.4
    score = (0.35 * hydro + 0.25 * charge + 0.15 * arom +
             0.15 * volume + 0.10 * motif)
    return {
        "score": round(score, 4), "hydro": round(hydro, 4),
        "charge": round(charge, 4), "arom": round(arom, 4),
        "volume": round(volume, 4), "motif": round(motif, 4),
        "center": center,
    }


def read_fasta(path: Path) -> list[tuple[str, str]]:
    out, name, chunks = [], "", []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(">"):
            if name:
                out.append((name, "".join(chunks)))
            name = line[1:].strip()
            chunks = []
        else:
            chunks.append(line.strip())
    if name:
        out.append((name, "".join(chunks)))
    return out


def build(accession: str, rank: str, pocket_seq: str, proteome: Path,
          window: int, top: int, self_id: str = "") -> tuple[list[dict], dict]:
    pocket = profile(pocket_seq)
    candidates = []
    for protein_id, sequence in read_fasta(proteome):
        if self_id and protein_id == self_id:
            continue
        if len(sequence) < window:
            continue
        for start in range(0, len(sequence) - window + 1):
            pep = sequence[start:start + window]
            if "X" in pep or "*" in pep:
                continue
            scored = score_window(pep, pocket)
            candidates.append({
                "accession": accession, "pocket_rank": rank,
                "protein_id": protein_id, "substrate_length": len(sequence),
                "start": start + 1, "end": start + window,
                "window": pep, **scored,
            })
    best_by_protein: dict[str, dict] = {}
    for candidate in candidates:
        protein = candidate["protein_id"]
        if protein not in best_by_protein or \
                candidate["score"] > best_by_protein[protein]["score"]:
            best_by_protein[protein] = candidate
    ranked = sorted(best_by_protein.values(), key=lambda r: -r["score"])
    summary = {
        "version": VERSION,
        "accession": accession,
        "pocket_rank": rank,
        "n_proteins": len({c["protein_id"] for c in candidates}),
        "n_windows": len(candidates),
        "window": window,
        "top": top,
        "pocket_profile": {k: round(v, 3) for k, v in pocket.items()},
        "note": ("Compatibilidad fisicoquímica global; no docking, no "
                 "predicción de corte, no validación experimental."),
    }
    return ranked[:top], summary


def report(path: Path, rows: list[dict], summary: dict) -> None:
    lines = [
        "# Escaneo de compatibilidad péptido–pocket (140)",
        "",
        f"Versión {VERSION} · **{summary['accession']}** pocket "
        f"{summary['pocket_rank']} · {summary['n_windows']} ventanas · "
        f"{summary['n_proteins']} proteínas.",
        "",
        "> **Exploratorio.** No es docking, no predice el sitio de corte y no "
        "sustituye peptidómica/mutagénesis. Ordena ventanas por compatibilidad "
        "fisicoquímica global con el pocket.",
        "",
        "## Perfil del pocket",
        "",
        "```json",
        json.dumps(summary["pocket_profile"], ensure_ascii=False, indent=2),
        "```",
        "",
        f"## Top {len(rows)} proteínas (mejor ventana por proteína)",
        "",
        "| proteína | inicio | ventana | score | hidro | carga | arom | centro |",
        "|---|---:|---|---:|---:|---:|---:|---|",
    ]
    for r in rows:
        lines.append(
            f"| {r['protein_id']} | {r['start']} | `{r['window']}` | "
            f"{r['score']} | {r['hydro']} | {r['charge']} | {r['arom']} | "
            f"{r['center']} |")
    lines += [
        "",
        "## Límites",
        "",
        "1. El score es una heurística, no una energía de unión.",
        "2. No hay docking ni ion Zn explícito.",
        "3. No se conocen los subsitios S1/S1′; el motivo es genérico.",
        "4. Una ventana compatible no implica que sea cortada.",
        "5. Próximo paso experimental: peptidómica ± proteasa y mutantes.",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def selftest() -> str:
    pocket = profile("CHHEH")
    assert pocket["n"] == 5
    score = score_window("AAAFAAA", pocket)
    assert 0 <= score["score"] <= 1
    assert score["center"] == "F"
    return "substrate scan OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--accession", default="Q68XF0")
    ap.add_argument("--pocket-rank", default="4")
    ap.add_argument("--proteome", type=Path, default=None)
    ap.add_argument("--window", type=int, default=9)
    ap.add_argument("--top", type=int, default=50)
    ap.add_argument("--out", type=Path, default=BASE)
    ap.add_argument("--docs", type=Path, default=ROOT / "docs")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    # localizar genoma y residuos del pocket
    with (BASE / "candidate_decision_matrix.tsv").open(encoding="utf-8") as fh:
        matrix = list(csv.DictReader(fh, delimiter="\t"))
    row = next((r for r in matrix if r["accession"] == args.accession
                and r["pocket_rank"] == args.pocket_rank), None)
    if row is None:
        raise SystemExit("Candidato no encontrado en candidate_decision_matrix.tsv")
    genome = row["genome"]
    with (BASE / "pocket_catalytic_cross.tsv").open(encoding="utf-8") as fh:
        cross = next((r for r in csv.DictReader(fh, delimiter="\t")
                      if r["accession"] == args.accession
                      and r["pocket_rank"] == args.pocket_rank), None)
    if cross is None:
        raise SystemExit("Pocket no encontrado en pocket_catalytic_cross.tsv")
    # reconstruir secuencia del pocket desde el PDB
    seq = pdb_sequence(BASE / "pdb" / f"{args.accession}.pdb")
    numbers = [int(x.split("_")[1]) for x in cross["residues"].split()
               if "_" in x]
    pocket_seq = "".join(seq[n - 1] for n in sorted(numbers)
                         if 0 < n <= len(seq))
    proteome = args.proteome or (ROOT / "data" / "annotations_ab_initio"
                                 / genome / "proteins.faa")
    if not proteome.is_file():
        raise SystemExit(f"No hay proteoma: {proteome}")
    rows, summary = build(args.accession, args.pocket_rank, pocket_seq,
                          proteome, args.window, args.top,
                          row.get("protein_id", ""))
    tag = f"{args.accession}_p{args.pocket_rank}"
    out = args.out / f"substrate_scan_{tag}.tsv"
    with out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    (args.out / f"substrate_scan_{tag}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    report(args.docs / "POCKET_SUBSTRATE_SCAN.md", rows, summary)
    print(f"{tag}: {summary['n_windows']} ventanas · top {len(rows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
