#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ejecuta DeepTFactor sobre un FASTA y escribe la evidencia externa.

DeepTFactor no está vendorizado: hay que clonarlo e instalar torch CPU.
El módulo `tf_candidates` solo lee el TSV resultante; no ejecuta el modelo.

Uso:
    python scripts/regulatory/17_run_deeptfactor.py \
      --genome ecoli_k12 \
      --fasta data/regulation/ecoli_k12/proteins.faa \
      --deeptfactor-dir .scratch/external/deeptfactor
"""
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--deeptfactor-dir", type=Path,
                    default=ROOT / ".scratch/external/deeptfactor")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    runner = args.deeptfactor_dir / "tf_running.py"
    model = args.deeptfactor_dir / "trained_model/DeepTFactor_ckpt.pt"
    if not runner.exists() or not model.exists():
        raise SystemExit(f"Falta DeepTFactor en {args.deeptfactor_dir}")
    out = args.out or ROOT / "data/tf_external" / f"{args.genome}.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="dtf_") as tmp:
        tmpdir = Path(tmp)
        subprocess.run([sys.executable, str(runner), "-i", str(args.fasta),
                        "-o", str(tmpdir), "-g", "cpu"],
                       cwd=str(args.deeptfactor_dir), check=True)
        raw = tmpdir / "prediction_result.txt"
        with raw.open(encoding="utf-8") as fh, \
                out.open("w", newline="", encoding="utf-8") as dst:
            w = csv.writer(dst, delimiter="\t")
            w.writerow(["protein_id", "tf", "score", "source"])
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 3 and f[0] != "sequence_ID":
                    w.writerow([f[0], f[1], f[2], "DeepTFactor"])
    print(f"{out}: {sum(1 for _ in out.open()) - 1} predicciones")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
