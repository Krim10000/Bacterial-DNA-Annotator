#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Mapea pasos de GapMind → EC → Rhea → ChEBI y compara con nuestras brechas.

GapMind describe cada paso en `gaps/aa/*.steps` / `gaps/carbon/*.steps`.
No es gold: un paso con candidato no cierra la brecha.
"""
from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_step_defs(steps_dir: Path) -> dict[str, set[str]]:
    out = defaultdict(set)
    for p in sorted(steps_dir.glob("*.steps")):
        for line in p.read_text(encoding="utf-8", errors="replace").splitlines():
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 2:
                continue
            step = f[0].strip()
            ecs = re.findall(r"EC:([0-9.]+)", line)
            if step and ecs:
                out[step].update(ecs)
    return dict(out)


def rhea_id(value: str) -> str:
    v = (value or "").strip()
    if v.startswith("RHEA:"):
        v = v.split(":", 1)[1]
    return v if v.isdigit() else ""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--gapmind-dir", type=Path, required=True)
    ap.add_argument("--steps-dir", type=Path,
                    default=ROOT / ".scratch/external/PaperBLAST/gaps/aa")
    ap.add_argument("--gap-table", type=Path,
                    default=ROOT / "data/metabolism/gap_interpretation.tsv")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    step_ec = read_step_defs(args.steps_dir)
    ec2rhea = defaultdict(set)
    for r in read(ROOT / "data/metabolism/rhea2ec.tsv"):
        ec = (r.get("ID") or "").strip()
        rid = rhea_id(r.get("RHEA_ID", ""))
        if ec and rid:
            ec2rhea[ec].add(rid)
    rhea2chebi = defaultdict(set)
    for r in read(ROOT / "data/metabolism/tsv/rhea_participants.tsv"):
        rid = rhea_id(r.get("RHEA_ID", ""))
        ch = (r.get("CHEBI_ID") or "").strip()
        if rid and ch:
            rhea2chebi[rid].add(ch)
    gaps = [r for r in read(args.gap_table) if r.get("genome") == args.genome]
    by_chebi = defaultdict(list)
    for r in gaps:
        if r.get("chebi"):
            by_chebi[r["chebi"]].append(r)
    rows = []
    for r in read(args.gapmind_dir / "aa.sum.steps"):
        step = r.get("step", "")
        ecs = step_ec.get(step, set())
        rids = set()
        for ec in ecs:
            rids |= ec2rhea.get(ec, set())
        chebis = set()
        for rid in rids:
            chebis |= rhea2chebi.get(rid, set())
        hits = []
        for ch in chebis:
            hits.extend(by_chebi.get(ch, []))
        for g in hits or [{}]:
            rows.append({
                "genome": args.genome, "source": "GapMind",
                "pathway": r.get("pathway", ""), "step": step,
                "locus_id": r.get("locusId", ""), "score": r.get("score", ""),
                "ec": ";".join(sorted(ecs)[:5]),
                "rhea": ";".join(sorted(rids)[:5]),
                "chebi": ";".join(sorted(chebis)[:5]),
                "our_gap": g.get("gap", ""),
                "our_status": g.get("status", ""),
                "match": "yes" if g.get("gap") else "no",
            })
    out = args.out or ROOT / "data" / "regulation" / args.genome / "gapmind_gap_matches.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    cols = ["genome", "source", "pathway", "step", "locus_id", "score",
            "ec", "rhea", "chebi", "our_gap", "our_status", "match"]
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    n = sum(1 for r in rows if r["match"] == "yes")
    print(f"{args.genome}: {n} step-gap matches, {len(rows)} rows -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
