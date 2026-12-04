#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Química de coordinación + conservación para candidatos metálicos v3.

Para cada pocket P2 (o el subconjunto que se pida):
1. Lee sus residuos del PDB y cuenta Cys/His/Asp/Glu/Met/Asn/Gln/Ser/Thr/Tyr.
2. Detecta motivos de coordinación (CxxC, CxxxC, HxH, HExxH, DxDxDG,
   Cys-rich, His-rich) y propone un tipo de metal **orientativo**.
3. Alinea homólogos del propio conjunto (DIAMOND contra
   ``sigma_proteins.dmnd``) y mide si los residuos de coordinación se conservan.

No es un predictor nuevo ni una probabilidad: es una capa ortogonal de
plausibilidad química y conservación.

Salidas:
    data/sigma/structures/coordination_conservation.tsv
    data/sigma/structures/coordination_conservation_summary.json
    docs/POCKET_COORDINATION_CONSERVATION.md
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
VERSION = "coordination_conservation_v1_2026-11-28"
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
       "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
       "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
       "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
COORD = set("CHDEMNQSTY")
CHEM = {
    "C": {"C"}, "H": {"H"}, "D": {"D", "E"}, "E": {"D", "E"},
    "N": {"N", "Q"}, "Q": {"N", "Q"}, "S": {"S", "T"}, "T": {"S", "T"},
    "Y": {"Y", "F", "W"}, "F": {"Y", "F", "W"}, "W": {"Y", "F", "W"},
    "K": {"K", "R"}, "R": {"K", "R"}, "M": {"M"}, "I": {"I", "L", "V"},
    "L": {"I", "L", "V"}, "V": {"I", "L", "V"}, "A": {"A", "G"},
    "G": {"A", "G"}, "P": {"P"},
}
COLS = [
    "accession", "pocket_rank", "tier", "candidate_priority",
    "metal_evidence_level", "candidate_class", "n_pocket_residues",
    "n_cys", "n_his", "n_asp", "n_glu", "n_met", "n_asn", "n_gln",
    "n_ser", "n_thr", "n_tyr", "n_strong", "n_oxygen",
    "coordination_class", "metal_type_hint", "motifs",
    "coord_residues", "n_homologs", "conservation_mean",
    "conservation_min", "conserved_frac", "conservation_support",
    "coordination_priority", "reasons",
]


def pdb_map(path: Path) -> dict[int, tuple[str, int]]:
    """``resSeq -> (aa, seq_index_1based)`` para la cadena A."""
    out: dict[int, tuple[str, int]] = {}
    index = 0
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM") or line[12:16].strip() != "CA":
            continue
        if line[21] != "A":
            continue
        index += 1
        try:
            number = int(line[22:26])
        except ValueError:
            continue
        out[number] = (AA3.get(line[17:20].strip(), "X"), index)
    return out


def pocket_letters(pocket_numbers: list[int],
                   mapping: dict[int, tuple[str, int]]) -> tuple[str, str, list[str]]:
    ordered = []
    labels = []
    for number in sorted(set(pocket_numbers)):
        item = mapping.get(number)
        if item is None:
            continue
        letter, seq_index = item
        ordered.append((seq_index, letter))
        labels.append(f"A_{number}({letter})")
    ordered.sort()
    return "".join(letter for _, letter in ordered), ";".join(labels), [x[1] for x in ordered]


def coordination_features(sequence: str) -> dict:
    counts = {aa: sequence.count(aa) for aa in "CHDEMNQSTY"}
    strong = counts["C"] + counts["H"]
    oxygen = sum(counts[aa] for aa in "DENQSTY")
    motifs = []
    checks = {
        "CxxC": r"C..C", "CxxxC": r"C...C", "HxH": r"H.H",
        "HExxH": r"HE..H", "HxxxH": r"H...H", "DxDxDG": r"D.D.DG",
    }
    for name, pattern in checks.items():
        if re.search(pattern, sequence):
            motifs.append(name)
    if counts["C"] >= 3:
        motifs.append("Cys-rich")
    if counts["H"] >= 3:
        motifs.append("His-rich")
    if strong >= 2 and strong >= oxygen:
        cls = "Cys/His (Zn/Ni/Co-like)"
    elif oxygen >= 4 and strong <= 1:
        cls = "O-rich (Ca/Mg-like)"
    elif strong + oxygen:
        cls = "mixed/ambiguous"
    else:
        cls = "none"
    if counts["C"] >= 2 and counts["H"] >= 1:
        hint = "Zn/Ni/Co (Cys/His)"
    elif strong >= 2:
        hint = "Zn/Ni/Co (His-rich)"
    elif oxygen >= 4:
        hint = "Ca/Mg (O-rich)"
    elif counts["M"] >= 1 and strong >= 1:
        hint = "Cu (Met/His)"
    else:
        hint = "ambiguous/none"
    return {"counts": counts, "strong": strong, "oxygen": oxygen,
            "class": cls, "hint": hint, "motifs": motifs}


def parse_diamond(path: Path) -> dict[str, list[dict]]:
    hits: dict[str, list[dict]] = defaultdict(list)
    with path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 13:
                continue
            qid, sid, pident, qlen, slen, qstart, qend, sstart, send, evalue, bits, qseq, sseq = fields[:13]
            hits[qid].append({
                "sid": sid, "pident": float(pident),
                "qlen": int(qlen), "slen": int(slen),
                "qstart": int(qstart), "qend": int(qend),
                "evalue": float(evalue), "bits": float(bits),
                "qseq": qseq, "sseq": sseq,
            })
    return hits


def conservation_for(sequence: str, hits: list[dict], positions: set[int],
                     max_hits: int = 20) -> dict:
    selected = []
    for hit in sorted(hits, key=lambda h: -h["bits"]):
        if not (25.0 <= hit["pident"] <= 95.0):
            continue
        covered = (hit["qend"] - hit["qstart"] + 1) / max(hit["qlen"], 1)
        if covered < 0.70:
            continue
        selected.append(hit)
        if len(selected) >= max_hits:
            break
    if not selected or not positions:
        return {"n_homologs": len(selected), "mean": None, "min": None,
                "conserved_frac": None}
    per_position: dict[int, list[str]] = defaultdict(list)
    for hit in selected:
        qpos = hit["qstart"]
        for qa, sa in zip(hit["qseq"], hit["sseq"]):
            if qa == "-":
                continue
            if qpos in positions and sa != "-":
                per_position[qpos].append(sa.upper())
            qpos += 1
    exact, chem = [], []
    for pos in sorted(positions):
        observed = per_position.get(pos, [])
        if not observed:
            continue
        query = sequence[pos - 1]
        exact.append(sum(1 for aa in observed if aa == query) / len(observed))
        chem.append(sum(1 for aa in observed if aa in CHEM.get(query, {query})) / len(observed))
    if not exact:
        return {"n_homologs": len(selected), "mean": None, "min": None,
                "conserved_frac": None}
    return {
        "n_homologs": len(selected),
        "mean": round(sum(chem) / len(chem), 3),
        "min": round(min(chem), 3),
        "conserved_frac": round(sum(1 for x in chem if x >= 0.8) / len(chem), 3),
    }


def support(strong: int, oxygen: int, cons_mean: float | None,
            n_homologs: int) -> tuple[str, str]:
    plausible = strong >= 2 or oxygen >= 4
    conserved = (cons_mean is not None and cons_mean >= 0.70
                 and n_homologs >= 3)
    if plausible and conserved:
        return "strong", "A"
    if plausible or conserved:
        return "partial", "B"
    return "none", "C"


def build(v3_rows: list[dict], cross_rows: list[dict],
          hits: dict[str, list[dict]], pdb_dir: Path,
          max_hits: int) -> list[dict]:
    cross = {(r["accession"], str(int(float(r["pocket_rank"])))): r
             for r in cross_rows}
    out = []
    for row in v3_rows:
        acc = row["accession"]
        rank = str(int(float(row["pocket_rank"])))
        cross_row = cross.get((acc, rank))
        if cross_row is None:
            continue
        numbers = []
        for token in str(cross_row.get("residues") or "").split():
            if "_" in token:
                try:
                    numbers.append(int(token.split("_")[1]))
                except ValueError:
                    continue
        mapping = pdb_map(pdb_dir / f"{acc}.pdb")
        letters, labels, _ = pocket_letters(numbers, mapping)
        feat = coordination_features(letters)
        positions = {mapping[n][1] for n in numbers if n in mapping and mapping[n][0] in COORD}
        sequence = "".join(aa for aa, _ in sorted(mapping.values(), key=lambda x: x[1]))
        cons = conservation_for(sequence, hits.get(acc, []), positions, max_hits)
        sup, prio = support(feat["strong"], feat["oxygen"], cons["mean"], cons["n_homologs"])
        reasons = []
        if feat["motifs"]:
            reasons.append("motivos " + ",".join(feat["motifs"]))
        if cons["mean"] is not None:
            reasons.append(f"conservación media {cons['mean']:.2f} "
                           f"({cons['n_homologs']} homólogos)")
        out.append({
            "accession": acc, "pocket_rank": rank,
            "tier": row.get("tier", ""),
            "candidate_priority": row.get("candidate_priority", ""),
            "metal_evidence_level": row.get("metal_evidence_level", ""),
            "candidate_class": row.get("candidate_class", ""),
            "n_pocket_residues": len(letters),
            "n_cys": feat["counts"]["C"], "n_his": feat["counts"]["H"],
            "n_asp": feat["counts"]["D"], "n_glu": feat["counts"]["E"],
            "n_met": feat["counts"]["M"], "n_asn": feat["counts"]["N"],
            "n_gln": feat["counts"]["Q"], "n_ser": feat["counts"]["S"],
            "n_thr": feat["counts"]["T"], "n_tyr": feat["counts"]["Y"],
            "n_strong": feat["strong"], "n_oxygen": feat["oxygen"],
            "coordination_class": feat["class"],
            "metal_type_hint": feat["hint"],
            "motifs": ";".join(feat["motifs"]),
            "coord_residues": labels,
            "n_homologs": cons["n_homologs"],
            "conservation_mean": cons["mean"],
            "conservation_min": cons["min"],
            "conserved_frac": cons["conserved_frac"],
            "conservation_support": sup,
            "coordination_priority": prio,
            "reasons": "; ".join(reasons) or "sin motivos ni homólogos",
        })
    order = {"A": 0, "B": 1, "C": 2}
    out.sort(key=lambda r: (order.get(r["coordination_priority"], 9),
                            -(r["conservation_mean"] or 0),
                            -r["n_strong"], -r["n_oxygen"]))
    return out


def write(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def report(path: Path, rows: list[dict], summary: dict, scope: str = "P2") -> None:
    lines = [
        "# Química de coordinación y conservación",
        "",
        f"Versión {VERSION} · {summary['n_pockets']} pockets {scope}.",
        "",
        "> Capa ortogonal de plausibilidad. **No** predice metal ni confirma "
        "función: cuenta residuos coordinantes, detecta motivos y mide "
        "conservación de homólogos.",
        "",
        "## Resumen",
        "",
        "| métrica | valor |",
        "|---|---:|",
        f"| Pockets | {summary['n_pockets']} |",
        f"| Con soporte de coordinación + conservación (`A`) | {summary['by_priority'].get('A', 0)} |",
        f"| Soporte parcial (`B`) | {summary['by_priority'].get('B', 0)} |",
        f"| Sin soporte (`C`) | {summary['by_priority'].get('C', 0)} |",
        f"| Con ≥2 Cys/His | {summary['n_strong']} |",
        f"| Con ≥4 O-dadores | {summary['n_oxygen']} |",
        "",
        "## Top 25",
        "",
        "| accesión | pocket | clase | motivo | C/H | O | conservación | soporte |",
        "|---|---:|---|---|---:|---:|---:|---|",
    ]
    for row in rows[:25]:
        cons = ("—" if row["conservation_mean"] is None
                else f"{row['conservation_mean']:.2f}")
        lines.append(
            f"| {row['accession']} | {row['pocket_rank']} | "
            f"{row['coordination_class']} | {row['motifs'] or '—'} | "
            f"{row['n_strong']} | {row['n_oxygen']} | {cons} | "
            f"{row['conservation_support']} |")
    lines += [
        "",
        "## Método",
        "",
        "- Residuos del pocket desde P2Rank; identidad desde el PDB.",
        "- Motivos: CxxC, CxxxC, HxH, HExxH, HxxxH, DxDxDG, Cys-rich, His-rich.",
        "- Conservación: DIAMOND contra `all_proteomes` (1.337.745 secuencias); "
        "alineamientos con 25–95 % de identidad y ≥70 % de cobertura; hasta 20 "
        "homólogos; conservación química por posición.",
        "",
        "## Límites",
        "",
        "1. Los motivos son necesarios pero no suficientes: un CxxC no prueba unión de metal.",
        "2. La conservación se mide contra proteomas completos; no es una filogenia.",
        "3. Un residuo conservado puede deberse a plegamiento, no a metal.",
        "4. No sustituye validación experimental (ICP-MS, ITC, estructura con ion).",
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def selftest() -> str:
    feat = coordination_features("ACHDEHHC")
    assert feat["counts"]["C"] == 2
    assert feat["counts"]["H"] == 3
    assert "Cys-rich" in feat["motifs"] or "His-rich" in feat["motifs"]
    assert coordination_features("DDEDDD")["class"].startswith("O-rich")
    assert coordination_features("CHCH")["class"].startswith("Cys/His")
    hits = [{"sid": "x", "pident": 50, "qlen": 8, "slen": 8,
             "qstart": 1, "qend": 8, "evalue": 1e-9, "bits": 50,
             "qseq": "ACHDEHHC", "sseq": "ACHDEHHC"}]
    cons = conservation_for("ACHDEHHC", hits, {1, 2, 8})
    assert cons["mean"] == 1.0
    assert cons["n_homologs"] == 1
    return "coordination/conservation OK"


def build_db(db_prefix: Path, identity: Path, pdb_dir: Path,
             fasta: Path) -> None:
    """Construye una base DIAMOND con las 2.187 secuencias del proyecto."""
    with identity.open(encoding="utf-8", newline="") as fh:
        accessions = sorted({r["accession"] for r in csv.DictReader(
            fh, delimiter="\t")})
    fasta.parent.mkdir(parents=True, exist_ok=True)
    with fasta.open("w", encoding="utf-8") as fh:
        for acc in accessions:
            path = pdb_dir / f"{acc}.pdb"
            if not path.is_file():
                continue
            mapping = pdb_map(path)
            seq = "".join(aa for aa, _ in sorted(mapping.values(),
                                                 key=lambda x: x[1]))
            fh.write(f">{acc}\n{seq}\n")
    db_prefix.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["diamond", "makedb", "--in", str(fasta),
                    "-d", str(db_prefix), "--quiet"], check=True)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--v3", type=Path, default=BASE / "pocket_multievidence_v3.tsv")
    ap.add_argument("--cross", type=Path, default=BASE / "pocket_catalytic_cross.tsv")
    ap.add_argument("--pdb-dir", type=Path, default=BASE / "pdb")
    ap.add_argument("--db", type=Path,
                    default=ROOT / "data" / "terminators" / "all_proteomes.dmnd")
    ap.add_argument("--build-db", action="store_true")
    ap.add_argument("--priority", default="P2",
                    help="P2, P1,P2,P3,P4 o all")
    ap.add_argument("--tag", default="",
                    help="sufijo para no sobrescribir la salida P2")
    ap.add_argument("--max-homologs", type=int, default=20)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--out", type=Path, default=BASE)
    ap.add_argument("--docs", type=Path, default=ROOT / "docs")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0

    if args.priority == "all":
        wanted = {"P1", "P2", "P3", "P4", "P5"}
    else:
        wanted = {x.strip() for x in args.priority.split(",") if x.strip()}
    with args.v3.open(encoding="utf-8", newline="") as fh:
        v3 = [r for r in csv.DictReader(fh, delimiter="\t")
              if r.get("candidate_priority") in wanted]
    with args.cross.open(encoding="utf-8", newline="") as fh:
        cross = list(csv.DictReader(fh, delimiter="\t"))
    accessions = sorted({r["accession"] for r in v3})
    work = args.out.parent / ".scratch" / "coordination"
    work.mkdir(parents=True, exist_ok=True)
    db_file = args.db if str(args.db).endswith(".dmnd") else Path(str(args.db) + ".dmnd")
    if args.build_db or not db_file.is_file():
        build_db(args.db, ROOT / "data" / "sigma" / "structures"
                 / "structure_identity.tsv", args.pdb_dir,
                 work / "sigma_all.faa")
    fasta = work / f"queries{args.tag}.fa"
    fasta.parent.mkdir(parents=True, exist_ok=True)
    with fasta.open("w", encoding="utf-8") as fh:
        for acc in accessions:
            mapping = pdb_map(args.pdb_dir / f"{acc}.pdb")
            seq = "".join(mapping[n][0] for n in sorted(mapping))
            fh.write(f">{acc}\n{seq}\n")
    raw = work / f"diamond{args.tag}.tsv"
    cmd = ["diamond", "blastp", "-q", str(fasta), "-d", str(args.db),
           "--outfmt", "6", "qseqid", "sseqid", "pident", "qlen", "slen",
           "qstart", "qend", "sstart", "send", "evalue", "bitscore",
           "qseq", "sseq", "--max-target-seqs", "50", "--evalue", "1e-5",
           "--threads", str(args.threads), "--quiet"]
    with raw.open("w", encoding="utf-8") as fh:
        subprocess.run(cmd, stdout=fh, check=True)
    hits = parse_diamond(raw)
    rows = build(v3, cross, hits, args.pdb_dir, args.max_homologs)
    write(args.out / f"coordination_conservation{args.tag}.tsv", rows)
    summary = {
        "version": VERSION,
        "n_pockets": len(rows),
        "by_priority": dict(Counter(r["coordination_priority"] for r in rows)),
        "by_support": dict(Counter(r["conservation_support"] for r in rows)),
        "by_class": dict(Counter(r["coordination_class"] for r in rows)),
        "by_metal_hint": dict(Counter(r["metal_type_hint"] for r in rows)),
        "n_strong": sum(1 for r in rows if r["n_strong"] >= 2),
        "n_oxygen": sum(1 for r in rows if r["n_oxygen"] >= 4),
        "note": ("Motivos y conservación son plausibilidad, no prueba de unión "
                 "de metal."),
    }
    (args.out / f"coordination_conservation{args.tag}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    report(args.docs / f"POCKET_COORDINATION_CONSERVATION{args.tag}.md",
           rows, summary, args.priority)
    print(f"pockets {len(rows)} · A {summary['by_priority'].get('A', 0)} · "
          f"B {summary['by_priority'].get('B', 0)} · "
          f"C {summary['by_priority'].get('C', 0)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
