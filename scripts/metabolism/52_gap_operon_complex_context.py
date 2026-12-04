#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Contexto de operón/complejo para las brechas metabólicas.

No cierra brechas. Para cada fila de `gap_interpretation.tsv` busca la accesión
del candidato (homólogo/mapeo/transportador), la convierte en gen del genoma y
reporta:

  - operón que contiene ese gen;
  - vecinos y productos del operón;
  - complejo candidato, si existe.

Salidas:
    reports/gap_operon_complex_context.tsv
    docs/GAP_OPERON_COMPLEX_CONTEXT.md
"""
from __future__ import annotations

import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GAPS = ROOT / "data/metabolism/gap_interpretation.tsv"
ESSENTIAL = ROOT / "data/metabolism/essential/essential_gap_queue.tsv"
TARGET = ROOT / "data/metabolism/gap_target_gene.tsv"
OUT = ROOT / "reports/gap_operon_complex_context.tsv"
DOC = ROOT / "docs/GAP_OPERON_COMPLEX_CONTEXT.md"
ACC_FIELDS = ("homolog_acc", "mapping_acc", "mapping_current_acc",
              "transporter_acc")


def read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def acc_tokens(value: str) -> list[str]:
    """Normaliza `sp|P12345|...`, `P12345;Q9...` y similares."""
    out = []
    for part in re.split(r"[;,\s]+", value or ""):
        part = part.strip()
        if not part:
            continue
        if "|" in part:
            bits = [b for b in part.split("|") if b]
            if len(bits) >= 2:
                part = bits[1]
            else:
                part = bits[0]
        if re.fullmatch(r"[A-Z0-9]{6,10}", part):
            out.append(part)
    return out


def gene_index(genome: str, data: Path) -> tuple[dict[str, str], dict[str, str]]:
    p = data / "regulation" / genome / "genes.tsv"
    by_acc, by_id = {}, {}
    if not p.exists():
        return by_acc, by_id
    for r in read(p):
        gid = r.get("gene_id", "")
        if not gid:
            continue
        by_id[gid] = gid
        acc = (r.get("acc") or "").strip()
        if acc:
            by_acc.setdefault(acc, gid)
    return by_acc, by_id


def operon_index(genome: str, data: Path) -> tuple[dict[str, dict], dict[str, list[dict]]]:
    p = data / "regulation" / genome / "operon_genes.tsv"
    by_gene, by_op = {}, defaultdict(list)
    if not p.exists():
        return by_gene, {}
    for r in read(p):
        gid = r.get("gene_id", "")
        op = r.get("operon_id", "")
        if gid and op:
            by_gene[gid] = {"operon_id": op, "position": r.get("position", ""),
                            "gene_name": r.get("gene_name", "")}
            by_op[op].append(r)
    return by_gene, dict(by_op)


def complex_index(genome: str, data: Path) -> dict[str, dict]:
    p = data / "complexes" / f"{genome}.complexes.tsv"
    out = {}
    if not p.exists():
        return out
    for r in read(p):
        for sub in (r.get("subunits") or "").split(";"):
            if ":" not in sub:
                continue
            _gene, pid = sub.split(":", 1)
            out.setdefault(pid, {
                "complex_id": r.get("complex_id", ""),
                "complex_name": r.get("name", ""),
                "complex_status": r.get("status", ""),
            })
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()
    data = ROOT / "data"
    gaps = read(GAPS)
    essential = {(r.get("genome", ""), r.get("gap", "")): r
                 for r in read(ESSENTIAL)}
    target = {(r.get("genome", ""), r.get("gap", "")): r
              for r in read(TARGET)} if TARGET.exists() else {}
    cache = {}
    out = []
    for r in gaps:
        genome = r.get("genome", "")
        if genome not in cache:
            cache[genome] = (gene_index(genome, data),
                             operon_index(genome, data),
                             complex_index(genome, data))
        (by_acc, by_id), (operon_by_gene, operon_by_id), complexes = cache[genome]
        tr = target.get((genome, r.get("gap", "")), {})
        accs = acc_tokens(tr.get("candidate_acc", ""))
        if not accs:
            for f in ACC_FIELDS:
                accs.extend(acc_tokens(r.get(f, "")))
        genes = []
        if tr.get("target_gene"):
            genes.append(tr["target_gene"])
        else:
            for acc in accs:
                gid = by_acc.get(acc)
                if gid and gid not in genes:
                    genes.append(gid)
        ess = essential.get((genome, r.get("gap", "")), {})
        if not genes:
            out.append({
                "genome": genome, "gap": r.get("gap", ""),
                "map_id": ess.get("map_id", ""), "pathway": ess.get("pathway", ""),
                "tier": ess.get("tier", ""), "candidate_acc": ";".join(accs),
                "candidate_gene": "", "operon_id": "", "n_operon_genes": "",
                "operon_neighbors": "", "complex_id": "", "complex_name": "",
                "context_status": "no_candidate_gene",
                "context_route": "diamond_target" if tr.get("target_gene") else "acc_target",
                "target_confidence": tr.get("confidence", ""),
            })
            continue
        gid = genes[0]
        op = operon_by_gene.get(gid, {})
        op_id = op.get("operon_id", "")
        members = operon_by_id.get(op_id, []) if op_id else []
        neighbors = ";".join(
            f"{m.get('gene_name') or m.get('gene_id')}:{m.get('gene_id')}"
            for m in members if m.get("gene_id") != gid
        )
        cx = complexes.get(gid, {})
        status = ("complex" if cx else "operon" if op_id else "gene_only")
        out.append({
            "genome": genome, "gap": r.get("gap", ""),
            "map_id": ess.get("map_id", ""), "pathway": ess.get("pathway", ""),
            "tier": ess.get("tier", ""), "candidate_acc": ";".join(accs),
            "candidate_gene": gid, "operon_id": op_id,
            "n_operon_genes": len(members), "operon_neighbors": neighbors,
            "complex_id": cx.get("complex_id", ""),
            "complex_name": cx.get("complex_name", ""),
            "context_status": status,
            "context_route": "diamond_target" if tr.get("target_gene") else "acc_target",
            "target_confidence": tr.get("confidence", ""),
        })
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    status = Counter(r["context_status"] for r in out)
    with_op = sum(1 for r in out if r["operon_id"])
    with_cx = sum(1 for r in out if r["complex_id"])
    lines = [
        "# Contexto de operón/complejo para brechas",
        "",
        "> **Última modificación:** 2026-11-28",
        "> **Qué es:** une cada brecha con el gen candidato, su operón y su",
        "> complejo candidato. No cierra la brecha.",
        "",
        "## Resumen",
        "",
        f"- Filas: **{len(out)}**",
        f"- Con gen candidato: **{sum(1 for r in out if r['candidate_gene'])}**",
        f"- Con operón: **{with_op}**",
        f"- Con complejo: **{with_cx}**",
        "",
        "| Estado | Filas |",
        "|---|---:|",
    ]
    for k, v in status.most_common():
        lines.append(f"| {k} | {v} |")
    lines += [
        "",
        "## Estados",
        "",
        "- `complex`: el gen candidato está en un complejo candidato.",
        "- `operon`: está en un operón, sin complejo.",
        "- `gene_only`: hay gen candidato, pero no operón.",
        "- `no_candidate_gene`: no se pudo mapear ninguna accesión a un gen.",
        "",
        "## Límite",
        "",
        "El operón y el complejo son **contexto**, no prueba de que la reacción",
        "ocurra. Un gen en el mismo operón no es la enzima de la brecha; un",
        "complejo candidato no demuestra interacción.",
        "",
        "## Salida",
        "",
        "```text",
        "reports/gap_operon_complex_context.tsv",
        "```",
        "",
        "Script: `scripts/metabolism/52_gap_operon_complex_context.py`.",
    ]
    DOC.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"{len(out)} filas; operón {with_op}; complejo {with_cx}; {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
