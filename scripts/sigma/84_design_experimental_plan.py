#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Diseña un plan experimental para 5 candidatos sigma priorizados.

Extrae la región promotora, propone primers de reportero y qPCR, y declara
mutante/control/lectura. Los primers son **candidatos in silico**: hay que
verificar especificidad antes de sintetizar.

Uso:
    python scripts/sigma/84_design_experimental_plan.py --all
    python scripts/sigma/84_design_experimental_plan.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

try:
    from Bio.SeqUtils import MeltingTemp as _mt
except Exception:  # pragma: no cover
    _mt = None

VERSION = "1.0.0"
COMP = str.maketrans("ACGT", "TGCA")

#: 5 candidatos: 2 controles positivos + 3 candidatos nuevos.
CANDIDATES = [
    {
        "id": "k12_sigma32_chaperone",
        "genome": "ecoli_k12", "sigma": "sigma32",
        "operon": "dnaKJ", "gene": "dnaK", "mutant": "ΔrpoH",
        "role": "control_positivo",
        "readout": "Reportero P_dnaKJ y qPCR de dnaK en WT vs ΔrpoH",
        "acceptance": "Cambio ≥2× en ΔrpoH y restauración con rpoH+",
        "caveat": "Regulón σ32 canónico; valida el ensayo, no descubre.",
    },
    {
        "id": "k12_sigma28_flagellar",
        "genome": "ecoli_k12", "sigma": "sigma28",
        "operon": "flgBCDEFGHIJKL", "gene": "flgB", "mutant": "ΔfliA",
        "role": "control_positivo",
        "readout": "Reportero P_flgB y qPCR de flgB en WT vs ΔfliA",
        "acceptance": "Cambio ≥2× en ΔfliA y restauración con fliA+",
        "caveat": "Regulón σ28 canónico; control positivo.",
    },
    {
        "id": "k12_sigma38_oxidative",
        "genome": "ecoli_k12", "sigma": "sigma38",
        "operon": "sodB", "gene": "sodB", "mutant": "ΔrpoS",
        "role": "candidato_nuevo",
        "readout": "Reportero P_sodB y qPCR de sodB en WT vs ΔrpoS",
        "acceptance": "Cambio ≥2× en ΔrpoS, restauración y control FNR",
        "caveat": "Módulo nominal; puede ser regulación combinada con FNR.",
    },
    {
        "id": "k12_sigma54_phosphorus",
        "genome": "ecoli_k12", "sigma": "sigma54",
        "operon": "ppk-ppx", "gene": "ppk", "mutant": "ΔrpoN",
        "role": "candidato_nuevo",
        "readout": "Reportero P_ppk y qPCR de ppk en WT vs ΔrpoN",
        "acceptance": "Cambio ≥2× en ΔrpoN y dependencia de bEBP/IHF",
        "caveat": "σ54 requiere bEBP/IHF; el PWM solo no basta.",
    },
    {
        "id": "sub_sigma54_ec1814",
        "genome": "subtilis", "sigma": "sigma54",
        "operon": "BSGatlas-operon-1364", "gene": "bkdB", "mutant": "ΔsigL",
        "role": "candidato_nuevo",
        "readout": "Reportero P_bkd y qPCR de bkdB en WT vs ΔsigL",
        "acceptance": "Cambio ≥2× en ΔsigL y restauración con sigL+",
        "caveat": "Gold auxiliar de Subtilis; no es regulón de predicción.",
    },
]


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def _load_fasta(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    name = None
    buf: list[str] = []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name:
        out[name] = "".join(buf).upper()
    return out


def _sequence(data_root: Path, genome: str) -> dict[str, str]:
    if genome == "ecoli_k12":
        for p in (data_root / "allostery" / "work" / "ecoli_k12.fna",
                  data_root / "test_ecoli.gbff"):
            if p.exists() and p.suffix == ".fna":
                return _load_fasta(p)
    if genome == "subtilis":
        p = data_root / "dbtbs" / "genome.fna"
        if p.exists():
            return _load_fasta(p)
    return {}


def _operon(data_root: Path, genome: str, label: str) -> dict[str, str]:
    if genome == "subtilis":
        for r in csv.DictReader(open(data_root / "dbtbs" / "gt_operons.tsv"),
                                delimiter="\t"):
            if r.get("operon_name") == label or r.get("operon_id") == label:
                return {"contig": "basu168", "start": r["start"], "end": r["end"],
                        "strand": r["strand"], "genes": r.get("gene_names", "")}
        return {}
    for r in csv.DictReader(open(data_root / "regulation" / genome / "operons.tsv"),
                            delimiter="\t"):
        if r.get("label") == label:
            return r
    return {}


def _gene(data_root: Path, genome: str, name: str) -> dict[str, str]:
    path = data_root / "regulation" / genome / "genes.tsv"
    for r in csv.DictReader(open(path), delimiter="\t"):
        if r.get("gene_name") == name:
            return r
    return {}


def promoter(seq: str, start: int, end: int, strand: str,
             up: int = 300, down: int = 50) -> tuple[str, int, int]:
    """Región -up/+down del inicio del operón, en orientación de transcripción."""
    if not seq:
        return "", 0, 0
    if strand in {"+", "1"}:
        a = max(0, start - 1 - up)
        b = min(len(seq), start - 1 + down)
        return seq[a:b], a + 1, b
    a = max(0, end - down)
    b = min(len(seq), end + up)
    return revcomp(seq[a:b]), a + 1, b


def _tm(seq: str) -> float | None:
    if _mt is None or not seq:
        return None
    try:
        return round(float(_mt.Tm_NN(seq)), 1)
    except Exception:  # noqa: BLE001
        return None


def _gc(seq: str) -> float:
    return round(100 * sum(1 for b in seq if b in "GC") / len(seq), 1) if seq else 0.0


def _ok_primer(seq: str) -> bool:
    if not 17 <= len(seq) <= 25:
        return False
    if not 35 <= _gc(seq) <= 65:
        return False
    if re.search(r"(A{5}|C{5}|G{5}|T{5})", seq):
        return False
    tm = _tm(seq)
    return tm is None or 55 <= tm <= 65


def _best_primer(seq: str, lengths=(20, 21, 22, 23, 24)) -> str:
    for ln in lengths:
        if len(seq) >= ln and _ok_primer(seq[:ln]):
            return seq[:ln]
    return seq[:20] if len(seq) >= 20 else seq


def _pick_reporter_primer(seq: str, max_shift: int = 60) -> str:
    """Busca un primer válido desplazándose hacia adentro desde el extremo."""
    for shift in range(0, min(max_shift, max(0, len(seq) - 20)) + 1):
        for ln in (20, 21, 22, 23, 24):
            cand = seq[shift:shift + ln]
            if len(cand) == ln and _ok_primer(cand):
                return cand
    # último recurso: elegir el de Tm más cercana a 60 entre los primeros 80 nt
    best = seq[:20]
    best_d = 999
    for shift in range(0, min(80, max(0, len(seq) - 20)) + 1):
        for ln in (20, 22, 24):
            cand = seq[shift:shift + ln]
            tm = _tm(cand)
            if tm is None:
                continue
            d = abs(tm - 60)
            if d < best_d:
                best, best_d = cand, d
    return best


def reporter_primers(amplicon: str) -> tuple[str, str, float | None, float | None]:
    f = _pick_reporter_primer(amplicon)
    r = _pick_reporter_primer(revcomp(amplicon))
    return f, r, _tm(f), _tm(r)


def qpcr_primers(cds: str, min_prod: int = 80, max_prod: int = 220) -> tuple[str, str, int]:
    """Primers candidatos dentro del CDS; producto 80-220 bp."""
    n = len(cds)
    for prod in range(min_prod, min(max_prod, n - 1) + 1):
        for start in range(0, min(120, n - prod)):
            f = _best_primer(cds[start:start + 24])
            r = _best_primer(revcomp(cds[start + prod - 24:start + prod]))
            if _ok_primer(f) and _ok_primer(r):
                return f, r, prod
    # fallback: extremos del CDS
    f = _best_primer(cds)
    r = _best_primer(revcomp(cds))
    return f, r, len(cds)


def build(data_root: Path) -> list[dict[str, Any]]:
    cache: dict[str, dict[str, str]] = {}
    out = []
    for c in CANDIDATES:
        genome = c["genome"]
        seqs = cache.setdefault(genome, _sequence(data_root, genome))
        if not seqs:
            out.append({**c, "status": "no_sequence"})
            continue
        contig = next(iter(seqs))
        op = _operon(data_root, genome, c["operon"])
        if not op:
            out.append({**c, "status": "no_operon"})
            continue
        seq = seqs.get(op.get("contig") or contig, "")
        try:
            start, end = int(op["start"]), int(op["end"])
        except (KeyError, ValueError):
            out.append({**c, "status": "bad_coordinates"})
            continue
        amplicon, pstart, pend = promoter(seq, start, end, op.get("strand", "+"))
        f, r, tf, tr = reporter_primers(amplicon)
        gene = _gene(data_root, genome, c["gene"])
        qf = qr = ""
        qprod = 0
        if gene:
            gseq = seq[int(gene["start"]) - 1:int(gene["end"])]
            if str(gene.get("strand")) in {"-", "-1"}:
                gseq = revcomp(gseq)
            qf, qr, qprod = qpcr_primers(gseq)
        out.append({
            **c,
            "contig": op.get("contig") or contig,
            "start": start, "end": end, "strand": op.get("strand", ""),
            "operon_genes": op.get("genes", ""),
            "promoter_start": pstart, "promoter_end": pend,
            "promoter_len": len(amplicon),
            "promoter_seq": amplicon,
            "reporter_F": f, "reporter_R": r,
            "reporter_Tm_F": tf, "reporter_Tm_R": tr,
            "qpcr_gene": c["gene"], "qpcr_F": qf, "qpcr_R": qr,
            "qpcr_product": qprod,
            "control": "WT + mutante + complementación + gen no regulado",
            "primer_status": "candidato_in_silico; verificar especificidad",
            "status": "hypothesis_prioritized",
        })
    return out


COLS = ["id", "role", "genome", "sigma", "operon", "operon_genes", "contig",
        "start", "end", "strand", "promoter_start", "promoter_end",
        "promoter_len", "reporter_F", "reporter_R", "reporter_Tm_F",
        "reporter_Tm_R", "qpcr_gene", "qpcr_F", "qpcr_R", "qpcr_product",
        "mutant", "control", "readout", "acceptance", "caveat",
        "primer_status", "status"]


def _write(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(COLS) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in COLS) + "\n")


def _fasta(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for r in rows:
            if r.get("promoter_seq"):
                fh.write(f">{r['id']} {r['genome']} {r['sigma']} {r['operon']}\n")
                seq = r["promoter_seq"]
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")


def _report(rows: list[dict[str, Any]]) -> str:
    lines = ["# Plan experimental sigma", "",
             "5 candidatos con promotor, primers candidatos y controles.", "",
             "| id | rol | sigma | operón | mutante | lectura |",
             "|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r.get('id')} | {r.get('role')} | {r.get('sigma')} | "
                     f"{r.get('operon')} | {r.get('mutant')} | {r.get('readout')} |")
    lines += ["", "## Reglas", "",
              "- Los primers son candidatos in silico; verificar especificidad.",
              "- Control: WT, mutante, complementación y gen no regulado.",
              "- Un cambio de reportero no prueba unión directa del sigma.",
              "- K-12 no alcanza FDR; los casos nuevos son nominales.",
              "- Subtilis usa gold auxiliar, no regulón de predicción.", ""]
    return "\n".join(lines)


def selftest() -> str:
    assert revcomp("ACGT") == "ACGT"
    assert revcomp("AAGC") == "GCTT"
    assert _gc("GGCC") == 100.0
    assert _ok_primer("GCGTACGTACGTACGTACGC")
    assert len(CANDIDATES) == 5
    return "plan experimental sigma OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "validation")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    if not args.all:
        ap.error("indica --all o --selftest")
    rows = build(ROOT / "data")
    _write(args.out / "experimental_plan.tsv", rows)
    _fasta(args.out / "promoters.fa", rows)
    (args.out / "experimental_plan.md").write_text(_report(rows), encoding="utf-8")
    print(f"plan: {len(rows)} candidatos -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
