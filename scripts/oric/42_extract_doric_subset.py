#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""42_extract_doric_subset.py — subconjunto compacto de la verdad DoriC.

``data/doric_ground_truth.json`` pesa ~166 MB y tiene ~797k claves; cargarlo
completo en cada build es lento y consume memoria. Este script conserva solo
las accesiones/replicones de los 400 genomas del proyecto, en un JSON pequeño
que ``41_build_region_index.py`` lee por defecto.

No modifica ``doric_ground_truth.json`` ni la release DoriC: solo lee.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ACCESSION_RE = re.compile(r"^(GC[AF]_\d+\.\d+)")


def _read_json(path: Path) -> dict:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root", type=Path, default=ROOT)
    p.add_argument("--gt", type=Path, default=None,
                   help="doric_ground_truth.json (por defecto data/)")
    p.add_argument("--out", type=Path, default=None,
                   help="subconjunto (por defecto data/oric_regions/"
                        "doric_ground_truth_400.json)")
    args = p.parse_args(argv)
    root = args.data_root.resolve()
    gt_path = (args.gt or root / "data" / "doric_ground_truth.json").resolve()
    out_path = (args.out or root / "data" / "oric_regions" /
                "doric_ground_truth_400.json").resolve()
    if not gt_path.exists():
        print(f"no existe {gt_path}", file=sys.stderr)
        return 2

    status_path = root / "data" / "orca_predictions_fix" / "oriC_status.tsv"
    genomes = set()
    if status_path.exists():
        for i, line in enumerate(status_path.read_text(encoding="utf-8").splitlines()):
            if i and line.strip():
                genomes.add(line.split("\t", 1)[0])
    pred_dir = root / "data" / "orca_predictions"
    replicons = {}
    if pred_dir.exists():
        for path in pred_dir.glob("*.json"):
            data = _read_json(path)
            if data.get("replicon") and data.get("orca_position") is not None:
                replicons[data.get("genome") or path.stem] = data["replicon"]

    wanted = set()
    for genome in genomes:
        match = ACCESSION_RE.match(genome)
        if match:
            wanted.add(match.group(1))
        if genome in replicons:
            wanted.add(replicons[genome])
    print(f"claves buscadas: {len(wanted)}", file=sys.stderr)

    full = _read_json(gt_path)
    if not full:
        print(f"no se pudo leer {gt_path}", file=sys.stderr)
        return 2
    print(f"verdad DoriC completa: {len(full):,} claves", file=sys.stderr)
    subset = {k: full[k] for k in wanted if k in full}
    del full
    payload = {
        "schema": "doric_ground_truth_subset_v1",
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "source": str(gt_path),
        "genomes_requested": len(genomes),
        "keys_requested": len(wanted),
        "keys_found": len(subset),
        "genomes_with_orics": sum(1 for v in subset.values()
                                  if isinstance(v, dict) and v.get("orics")),
        "entries": subset,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, ensure_ascii=False, indent=1),
                        encoding="utf-8")
    print(f"subconjunto: {out_path} ({out_path.stat().st_size:,} bytes; "
          f"{len(subset)} claves)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
