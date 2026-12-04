#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Recupera estructuras para los candidatos TF de B. subtilis y P. aeruginosa.

Prioriza estructuras locales:
  data/sigma/structures/pdb/<acc>.pdb
  data/metabolism/targets/afdb25k/<acc>.pdb

Si faltan, descarga AlphaFold DB con User-Agent de navegador (el endpoint
devuelve 403 sin él). Guarda en data/structures/afdb/<genoma>/<acc>.pdb y una
tabla de mapeo proteína→accesión→estructura.
"""
from __future__ import annotations

import argparse
import csv
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOCAL = [ROOT / "data/sigma/structures/pdb",
         ROOT / "data/metabolism/targets/afdb25k"]
OUT = ROOT / "data/structures/afdb"
UA = "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36"


def fasta(path: Path) -> dict[str, str]:
    out, name, buf = {}, None, []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(">"):
            if name:
                out[name] = "".join(buf)
            name = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out


def uniprot_by_sequence(path: Path) -> dict[str, str]:
    out = {}
    for header, seq in fasta(path).items():
        parts = header.split("|")
        acc = parts[1] if len(parts) >= 2 else header.split()[0]
        out.setdefault(seq.rstrip("*"), acc)
    return out


def local_path(acc: str) -> Path | None:
    for d in LOCAL:
        p = d / f"{acc}.pdb"
        if p.exists():
            return p
    return None


def download(acc: str, dst: Path) -> tuple[str, bool]:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size > 1000:
        return acc, True
    time.sleep(1.0)
    url = f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.pdb"
    cmd = ["curl", "-L", "-A", UA, "--max-time", "60", "-s",
           "--retry", "4", "--retry-delay", "5", "--retry-all-errors",
           "-o", str(dst), url]
    r = subprocess.run(cmd, capture_output=True, text=True)
    ok = r.returncode == 0 and dst.exists() and dst.stat().st_size > 1000
    if ok:
        head = dst.read_text(errors="ignore")[:80]
        ok = "HEADER" in head or "ATOM" in head
    if not ok and dst.exists():
        dst.unlink()
    return acc, ok


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    mapping = {"subtilis": ROOT / ".scratch/structures/up_bsu.fasta",
               "paeruginosa": ROOT / ".scratch/structures/up_pae.fasta"}
    for genome, up in mapping.items():
        if not up.exists():
            print(f"FALTA {up}", file=sys.stderr)
            continue
        target = fasta(ROOT / "data/regulation" / genome / "proteins.faa")
        seq2acc = uniprot_by_sequence(up)
        rows = list(csv.DictReader(
            (ROOT / "data/tf_candidates" / genome / "tf_candidates.tsv").open(),
            delimiter="\t"))
        cand = [r for r in rows if r.get("tf_candidate") == "yes"]
        todo = []
        table = []
        for r in cand:
            pid = r["protein_id"]
            acc = seq2acc.get(target.get(pid, "").rstrip("*"), "")
            local = local_path(acc) if acc else None
            if local:
                table.append({"genome": genome, "protein_id": pid,
                              "accession": acc, "structure": str(local),
                              "status": "local", "source": "local"})
            elif acc:
                todo.append(acc)
                table.append({"genome": genome, "protein_id": pid,
                              "accession": acc,
                              "structure": str(OUT / genome / f"{acc}.pdb"),
                              "status": "pending", "source": "AlphaFoldDB"})
            else:
                table.append({"genome": genome, "protein_id": pid,
                              "accession": "", "structure": "",
                              "status": "no_accession", "source": ""})
        results = {}
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(download, acc, OUT / genome / f"{acc}.pdb"): acc
                    for acc in sorted(set(todo))}
            for fut in as_completed(futs):
                acc, ok = fut.result()
                results[acc] = ok
        for r in table:
            if r["status"] == "pending":
                r["status"] = "downloaded" if results.get(r["accession"]) else "failed"
        out = ROOT / "data/structures" / f"{genome}_tf_candidate_structures.tsv"
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(table[0]), delimiter="\t")
            w.writeheader()
            w.writerows(table)
        print(genome, "candidates", len(cand), "table", out,
              "downloaded", sum(1 for x in results.values() if x),
              "failed", sum(1 for x in results.values() if not x))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
