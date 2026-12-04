#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Evalúa una salida de PredicTF contra un `sets.tsv` de benchmark.

La métrica principal deduplica por ``protein_id``: el set K-12 contiene 19
proteínas repetidas a propósito (una vez como negativo y otra como negativo
difícil) y no son observaciones independientes. También se reporta la métrica
por fila para comparar con scripts previos.

Uso:
    .venv/bin/python scripts/regulatory/18_benchmark_predicTF.py \
      --sets-tsv data/benchmark/tf_detection/k12_sets.tsv \
      --pred .scratch/external/predicTF_db/bench/k12.tsv \
      --fasta data/benchmark/tf_detection/sets.faa
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_FEATURES = (ROOT / ".scratch" / "external" / "PredicTF" / "BacTFDB" /
                    "database" / "v2" / "features.fasta")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _is_tf(row: dict[str, str]) -> bool:
    return str(row.get("tf", "")).strip().lower() in {"true", "yes", "1"}


def _metrics(pairs: list[tuple[str, bool]]) -> dict:
    tp = sum(1 for label, call in pairs if label == "positive" and call)
    fn = sum(1 for label, call in pairs if label == "positive" and not call)
    fp = sum(1 for label, call in pairs if label != "positive" and call)
    tn = sum(1 for label, call in pairs if label != "positive" and not call)
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * p * r / (p + r) if p + r else 0.0
    return {"tp": tp, "fn": fn, "fp": fp, "tn": tn,
            "precision": round(p, 4), "recall": round(r, 4),
            "f1": round(f1, 4)}


def _unique_labels(rows: list[dict[str, str]]) -> dict[str, str]:
    """Un label por proteína; si aparece como positivo y negativo, gana positivo."""
    out: dict[str, str] = {}
    for row in rows:
        pid = row.get("protein_id", "")
        if not pid:
            continue
        label = "positive" if row.get("label") == "positive" else "negative"
        if out.get(pid) != "positive":
            out[pid] = label
    return out


def _read_fasta(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    name = None
    buf: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(">"):
            if name is not None:
                out.setdefault(name, "".join(buf))
            name = line[1:].split()[0] if line[1:].split() else None
            buf = []
        elif name is not None:
            buf.append(line.strip())
    if name is not None:
        out.setdefault(name, "".join(buf))
    return out


def exact_overlap(rows: list[dict[str, str]], fasta: Path,
                  features: Path) -> dict:
    """Cuenta proteínas del set con secuencia idéntica en BacTFDB (leakage)."""
    query = _read_fasta(fasta)
    ref = _read_fasta(features)
    ref_seqs = set(ref.values())
    seen: dict[str, str] = {}
    for row in rows:
        pid = row.get("protein_id", "")
        if pid and pid not in seen:
            seen[pid] = row.get("label", "")
    counts: dict[str, int] = {}
    total: dict[str, int] = {}
    for pid, label in seen.items():
        seq = query.get(pid)
        if not seq:
            continue
        total[label] = total.get(label, 0) + 1
        if seq in ref_seqs:
            counts[label] = counts.get(label, 0) + 1
    return {"with_exact_match": counts, "n_by_label": total}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--sets-tsv", required=True, type=Path)
    ap.add_argument("--pred", required=True, type=Path,
                    help="TSV de 18_run_predicTF_py3.py")
    ap.add_argument("--fasta", type=Path, default=None,
                    help="FASTA del set para cuantificar solapamiento con la DB.")
    ap.add_argument("--features-fasta", type=Path, default=DEFAULT_FEATURES)
    ap.add_argument("--out-json", type=Path, default=None)
    args = ap.parse_args()

    rows = read_tsv(args.sets_tsv)
    preds = {r.get("protein_id", ""): r for r in read_tsv(args.pred)}
    unique = _unique_labels(rows)

    pairs_unique = [(label, _is_tf(preds.get(pid, {})))
                    for pid, label in unique.items()]
    pairs_rows = [(("positive" if r.get("label") == "positive" else "negative"),
                   _is_tf(preds.get(r.get("protein_id", ""), {})))
                  for r in rows]

    result = {
        "sets_tsv": str(args.sets_tsv),
        "pred": str(args.pred),
        "n_rows": len(rows),
        "n_unique": len(unique),
        "unique": _metrics(pairs_unique),
        "per_row": _metrics(pairs_rows),
    }
    if args.fasta and args.features_fasta.exists():
        result["exact_overlap_bactfdb"] = exact_overlap(
            rows, args.fasta, args.features_fasta)

    text = json.dumps(result, indent=2, ensure_ascii=False)
    print(text)
    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(text + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
