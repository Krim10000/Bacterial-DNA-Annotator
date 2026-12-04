#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Asigna gen diana a cada brecha con DIAMOND + reciprocal best hit.

Reutiliza:
  data/db/uniprot_sprot.fasta          secuencias de homologos
  data/metabolism/gap_interpretation.tsv
  data/metabolism/evidence/gap_evidence_all.tsv
  data/annotations_ab_initio/<genoma>/proteins.faa

No usa red ni GPU. No cierra brechas: solo propone el gen del genoma que mejor
corresponde al homólogo, con evidencia y confianza.
"""
from __future__ import annotations

import argparse
import csv
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SPROT = ROOT / "data/db/uniprot_sprot.fasta"
GAPS = ROOT / "data/metabolism/gap_interpretation.tsv"
EVID = ROOT / "data/metabolism/evidence/gap_evidence_all.tsv"
OUT = ROOT / "data/metabolism/gap_target_gene.tsv"
WORK = ROOT / "data/metabolism/evidence/target_gene"
ACC_FIELDS = ("homolog_acc", "mapping_acc", "mapping_current_acc",
              "transporter_acc")


def read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def accs(value: str) -> list[str]:
    out = []
    for part in re.split(r"[;,\s]+", value or ""):
        part = part.strip()
        if "|" in part:
            bits = [x for x in part.split("|") if x]
            part = bits[1] if len(bits) >= 2 else bits[0]
        if re.fullmatch(r"[A-Z0-9]{6,10}", part):
            out.append(part)
    return out


def extract_sprot(wanted: set[str], dst: Path) -> int:
    dst.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with SPROT.open(encoding="utf-8", errors="ignore") as fh, \
            dst.open("w", encoding="utf-8") as out:
        keep = False
        for line in fh:
            if line.startswith(">"):
                h = line[1:].split()[0]
                a = h.split("|")[1] if "|" in h else h
                keep = a in wanted
                if keep:
                    out.write(f">{a}\n")
                    n += 1
            elif keep:
                out.write(line)
    return n


def write_targets(dst: Path) -> tuple[int, dict[str, str]]:
    d = ROOT / "data/annotations_ab_initio"
    n = 0
    by_id = {}
    with dst.open("w", encoding="utf-8") as out:
        for gdir in sorted(d.iterdir()):
            f = gdir / "proteins.faa"
            if not f.exists():
                continue
            g = gdir.name
            name = None
            for line in f.open(encoding="utf-8", errors="ignore"):
                if line.startswith(">"):
                    pid = line[1:].split()[0]
                    name = f"{g}|{pid}"
                    by_id[name] = g
                    out.write(f">{name}\n")
                    n += 1
                else:
                    out.write(line)
    return n, by_id


def diamond(cmd: list[str]) -> None:
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=7200)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-1500:])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--min-pident", type=float, default=30.0)
    ap.add_argument("--min-qcov", type=float, default=0.6)
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()
    gaps = read(GAPS)
    ev = {(r["genome"], r["gap"]): r for r in read(EVID)}
    wanted = set()
    for r in gaps:
        for f in ACC_FIELDS:
            wanted.update(accs(r.get(f, "")))
        e = ev.get((r["genome"], r["gap"]))
        if e:
            wanted.update(accs(e.get("best_acc", "")))
    wanted.discard("")
    WORK.mkdir(parents=True, exist_ok=True)
    cand = WORK / "candidates.faa"
    n = extract_sprot(wanted, cand)
    print(f"candidatos: {len(wanted)} accesiones, {n} secuencias")
    target = WORK / "targets.faa"
    nt, _ = write_targets(target)
    print(f"targets: {nt} proteínas")
    cdb = WORK / "candidates"
    tdb = WORK / "targets"
    diamond(["diamond", "makedb", "--in", str(cand), "--db", str(cdb),
             "--threads", str(args.threads), "--quiet"])
    diamond(["diamond", "makedb", "--in", str(target), "--db", str(tdb),
             "--threads", str(args.threads), "--quiet"])
    m8 = WORK / "cand_vs_targets.m8"
    diamond(["diamond", "blastp", "-q", str(cand), "-d", str(tdb),
             "-o", str(m8), "--outfmt", "6", "qseqid", "sseqid", "pident",
             "length", "qcovhsp", "evalue", "bitscore", "qlen", "slen",
             "--max-target-seqs", "5", "--id", str(args.min_pident),
             "--evalue", "1e-5", "--threads", str(args.threads),
             "--quiet"])
    # RBH: best candidate for each target
    rbh_m8 = WORK / "targets_vs_candidates.m8"
    diamond(["diamond", "blastp", "-q", str(target), "-d", str(cdb),
             "-o", str(rbh_m8), "--outfmt", "6", "qseqid", "sseqid",
             "pident", "qcovhsp", "bitscore", "--max-target-seqs", "1",
             "--id", str(args.min_pident), "--evalue", "1e-5",
             "--threads", str(args.threads), "--quiet"])
    best_for_target = {}
    for row in csv.reader(rbh_m8.open(), delimiter="\t"):
        if len(row) >= 5:
            best_for_target[row[0]] = row[1]
    # best hit per (gap genome, candidate)
    hits = {}
    for row in csv.reader(m8.open(), delimiter="\t"):
        if len(row) < 9:
            continue
        q, s, pident, _aln, qcov, evalue, bits, _ql, _sl = row[:9]
        g, pid = s.split("|", 1)
        key = (g, q)
        rec = {"target": pid, "target_id": s, "pident": float(pident),
               "qcov": float(qcov), "evalue": float(evalue),
               "bitscore": float(bits),
               "rbh": best_for_target.get(s) == q}
        if key not in hits or rec["bitscore"] > hits[key]["bitscore"]:
            hits[key] = rec
    out = []
    for r in gaps:
        g, gap = r["genome"], r["gap"]
        cands = []
        for f in ACC_FIELDS:
            cands += accs(r.get(f, ""))
        e = ev.get((g, gap))
        if e:
            cands += accs(e.get("best_acc", ""))
        best = None
        for a in dict.fromkeys(cands):
            h = hits.get((g, a))
            if h and (best is None or h["bitscore"] > best[1]["bitscore"]):
                best = (a, h)
        if not best:
            out.append({"genome": g, "gap": gap, "candidate_acc": ";".join(dict.fromkeys(cands)),
                        "target_gene": "", "target_id": "", "pident": "",
                        "qcov": "", "evalue": "", "bitscore": "",
                        "rbh": "no", "confidence": "none", "route": "no_hit"})
            continue
        a, h = best
        conf = ("high" if h["rbh"] and h["pident"] >= 50 and h["qcov"] >= 0.8
                else "medium" if h["pident"] >= args.min_pident and h["qcov"] >= args.min_qcov
                else "low")
        out.append({"genome": g, "gap": gap, "candidate_acc": a,
                    "target_gene": h["target"], "target_id": h["target_id"],
                    "pident": h["pident"], "qcov": h["qcov"],
                    "evalue": h["evalue"], "bitscore": h["bitscore"],
                    "rbh": "yes" if h["rbh"] else "no",
                    "confidence": conf, "route": "diamond_rbh" if h["rbh"] else "diamond_best"})
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    from collections import Counter
    print("filas", len(out), "conf", Counter(x["confidence"] for x in out),
          "rbh", Counter(x["rbh"] for x in out), "->", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
