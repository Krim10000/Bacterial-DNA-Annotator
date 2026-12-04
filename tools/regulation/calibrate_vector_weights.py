#!/usr/bin/env python3
"""Calibración simple de pesos del consenso vectorial.

No inventa un gold: usa las etiquetas ya publicadas en
``docs/documented_loops_benchmark.tsv`` y los ciclos que el benchmark logró
enlazar. Calcula, por canal, la diferencia de soporte neto entre lazos
documentados cerrados y abiertos. Es una calibración descriptiva, no una
probabilidad ni una validación experimental.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCH = ROOT / "docs" / "documented_loops_benchmark.tsv"
DEFAULT_OUT = ROOT / "out" / "evidence_vector_consensus"
CHANNELS = ("cycle_sign", "tf_operon", "reaction", "ligand", "transport", "condition", "ptm", "sign")
DEFAULTS = {"cycle_sign": .20, "tf_operon": .20, "reaction": .15, "ligand": .15,
            "transport": .10, "condition": .10, "ptm": .05, "sign": .05}
_V = re.compile(r"(?:^|\|)v=([+-]?\d+(?:\.\d+)?)")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def channel_values(text: str, channel: str) -> tuple[float, float]:
    pos = neg = 0.0
    for part in (text or "").split(";"):
        if not part.startswith(channel + "|"):
            continue
        m = _V.search(part)
        if not m:
            continue
        value = float(m.group(1))
        if value > 0:
            pos = max(pos, value)
        elif value < 0:
            neg = max(neg, -value)
    return pos, neg


def load_vectors(out_root: Path, genome: str) -> dict[str, dict[str, str]]:
    path = out_root / genome / "evidence_vectors.tsv"
    return {row["loop_id"]: row for row in read_tsv(path)} if path.exists() else {}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bench", type=Path, default=DEFAULT_BENCH)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--prior-mix", type=float, default=0.5,
                    help="Mezcla con los pesos por defecto para evitar ceros por sobreajuste.")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    bench = read_tsv(args.bench)
    labels: list[tuple[str, bool, dict[str, str]]] = []
    for row in bench:
        ids = [x.strip() for x in (row.get("detected_ids") or "").split(";") if x.strip()]
        if not ids:
            continue
        expected = (row.get("expected_closed") or "").strip().lower() in {"true", "1", "yes"}
        vectors = load_vectors(args.out, row.get("genome") or "")
        for cid in ids:
            if cid in vectors:
                labels.append((cid, expected, vectors[cid]))
    # Deduplicar por ciclo: un ciclo puede servir a dos filas del corpus.
    uniq: dict[str, tuple[str, bool, dict[str, str]]] = {}
    for cid, expected, vector in labels:
        uniq.setdefault(cid, (cid, expected, vector))
    labels = list(uniq.values())
    if not labels:
        print("sin ciclos enlazados al benchmark; no se calibra")
        return 2
    per: dict[str, list[tuple[float, float]]] = defaultdict(list)
    for _cid, expected, vector in labels:
        for channel in CHANNELS:
            pos, neg = channel_values(vector.get("evidence", ""), channel)
            per[channel].append((pos - neg, expected))
    rows = []
    deltas = {}
    for channel in CHANNELS:
        values = per.get(channel, [])
        closed = [v for v, y in values if y]
        opened = [v for v, y in values if not y]
        mean_closed = sum(closed) / len(closed) if closed else 0.0
        mean_open = sum(opened) / len(opened) if opened else 0.0
        delta = mean_closed - mean_open
        deltas[channel] = delta
        rows.append({"channel": channel, "mean_closed": mean_closed,
                     "mean_open": mean_open, "delta": delta,
                     "n_closed": len(closed), "n_open": len(opened)})
    positive = {c: max(0.0, deltas[c]) for c in CHANNELS}
    total = sum(positive.values())
    empirical = ({c: positive[c] / total for c in CHANNELS} if total > 0
                 else dict(DEFAULTS))
    mix = max(0.0, min(1.0, float(args.prior_mix)))
    blended = {c: mix * DEFAULTS[c] + (1.0 - mix) * empirical[c]
               for c in CHANNELS}
    norm = sum(blended.values())
    weights = {c: blended[c] / norm for c in CHANNELS} if norm > 0 else dict(DEFAULTS)
    payload = {
        "status": "descriptive",
        "gold": False,
        "source": str(args.bench),
        "n_loops": len(labels),
        "n_closed": sum(1 for _cid, y, _v in labels if y),
        "n_open": sum(1 for _cid, y, _v in labels if not y),
        "weights": weights,
        "prior_mix": mix,
        "empirical_weights": empirical,
        "channel_stats": rows,
        "note": ("Calibración descriptiva sobre ciclos enlazados; no es gold, "
                 "no es probabilidad y puede sobreajustar. Validar dejando "
                 "fuera especie."),
    }
    print(json.dumps(payload, ensure_ascii=False, indent=2))
    if args.write:
        args.out.mkdir(parents=True, exist_ok=True)
        (args.out / "calibrated_weights.json").write_text(
            json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
