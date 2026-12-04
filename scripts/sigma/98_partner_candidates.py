#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prioriza proteínas que podrían unirse a un regulador (partner candidato).

Fuentes K-12:
  - STRING (`data/complexes/raw/string_511145_full.txt.gz`)
  - productos génicos / anti-sigma / sensor / chaperona
  - mismo operón o vecindad
No confirma interacción: prioriza candidatos.

Uso:
    python scripts/sigma/98_partner_candidates.py --genome ecoli_k12
    python scripts/sigma/98_partner_candidates.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"
REG_RE = re.compile(
    r"rna polymerase sigma|sigma-\d+|sigma\d+|dna-binding transcriptional|"
    r"transcriptional regulator|two-component|response regulator|sensor kinase",
    re.I,
)
PARTNER_RE = re.compile(
    r"anti-sigma|anti-sigma factor|anti-activator|chaperone|"
    r"sensor kinase|response regulator|phosphatase|inhibitor|"
    r"modulator|stabilizing protein|partner",
    re.I,
)


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _string(path: Path, min_score: int = 700) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    out = []
    with gzip.open(path, "rt", errors="replace") as fh:
        r = csv.DictReader(fh, delimiter=" ")
        for row in r:
            try:
                score = int(row.get("combined_score") or 0)
            except ValueError:
                continue
            if score < min_score:
                continue
            out.append(row)
    return out


def _anti_sigma_ok(reg_gene: dict[str, str], reg_name: str,
                   partner_product: str) -> bool:
    """Un anti-sigma debe corresponder a un sigma, no a cualquier TF."""
    text = ((reg_gene.get("product") or "") + " " + reg_name).lower()
    m = re.search(r"anti-sigma[\s-]?([a-z0-9]+)", (partner_product or "").lower())
    if m:
        token = m.group(1)
        if token in {"b", "e", "f", "h", "k", "l", "s", "d", "g", "i", "j", "m", "n"}:
            return any(x in text for x in (f"sig{token}", f"sigma{token}", f"rpo{token}"))
        if re.search(r"\b" + re.escape(token) + r"\b", text):
            return True
        return False
    return "sigma factor" in text or "sigma-" in text


def build(data_root: Path, genome: str, min_score: int = 700) -> dict[str, Any]:
    genes = _read(data_root / "regulation" / genome / "genes.tsv")
    by_b = {r.get("locus_tag", ""): r for r in genes if r.get("locus_tag")}
    op_genes = _read(data_root / "regulation" / genome / "operon_genes.tsv")
    op_of = {}
    for r in op_genes:
        if r.get("gene_name"):
            op_of[r["gene_name"].lower()] = r.get("operon_id", "")
    regset = _read(data_root / "regulondb" / "RegulatorSet.tsv")
    regs = set()
    for r in regset:
        for key in ("2)name", "4)geneCodingForRegulator"):
            v = (r.get(key) or "").strip().lower()
            if v:
                regs.add(v)
    for r in genes:
        if REG_RE.search((r.get("product") or "") + " " + (r.get("gene_name") or "")):
            if r.get("gene_name"):
                regs.add(r["gene_name"].lower())
    # STRING solo existe para K-12; en otros genomas se usa operón/producto.
    rows = _string(data_root / "complexes" / "raw" / "string_511145_full.txt.gz",
                   min_score) if genome == "ecoli_k12" else []
    pairs = []
    for r in rows:
        p1 = (r.get("protein1") or "").split(".")[-1]
        p2 = (r.get("protein2") or "").split(".")[-1]
        g1, g2 = by_b.get(p1), by_b.get(p2)
        if not g1 or not g2:
            continue
        n1 = (g1.get("gene_name") or "").lower()
        n2 = (g2.get("gene_name") or "").lower()
        if not n1 or not n2 or n1 == n2:
            continue
        if n1 in regs and n2 in regs:
            continue
        if n1 in regs:
            reg, part, gr, gp = n1, n2, g1, g2
        elif n2 in regs:
            reg, part, gr, gp = n2, n1, g2, g1
        else:
            continue
        prod = gp.get("product") or ""
        txt = f"{prod} {part}"
        partner_kind = ("anti_sigma" if "anti-sigma" in txt.lower() else
                        "sensor" if "sensor kinase" in txt.lower() else
                        "response_regulator" if "response regulator" in txt.lower() else
                        "chaperone" if "chaperone" in txt.lower() else
                        "other")
        same_op = bool(op_of.get(reg) and op_of.get(reg) == op_of.get(part))
        pairs.append({
            "genome": genome,
            "regulator": reg,
            "regulator_product": gr.get("product", ""),
            "partner": part,
            "partner_product": prod,
            "partner_kind": partner_kind,
            "combined_score": int(r.get("combined_score") or 0),
            "experiments": r.get("experiments", "0"),
            "database": r.get("database", "0"),
            "textmining": r.get("textmining", "0"),
            "neighborhood": r.get("neighborhood", "0"),
            "same_operon": "yes" if same_op else "no",
            "evidence": "STRING+" + ("operon" if same_op else "product"),
            "status": "partner_candidate_not_confirmed",
        })
    # Fallback para genomas sin STRING: mismo operón + producto partner.
    if not pairs:
        by_op: dict[str, list[dict[str, str]]] = {}
        for r in op_genes:
            by_op.setdefault(r.get("operon_id", ""), []).append(r)
        for op, members in by_op.items():
            names = {}
            for m in members:
                name = (m.get("gene_name") or "").lower()
                if name:
                    names[name] = m
            regs_here = [n for n in names if n in regs]
            for reg in regs_here:
                for part, m in names.items():
                    if part == reg or part in regs:
                        continue
                    prod = m.get("product") or ""
                    if not PARTNER_RE.search(prod):
                        continue
                    txt = f"{prod} {part}".lower()
                    kind = ("anti_sigma" if "anti-sigma" in txt else
                            "sensor" if "sensor kinase" in txt else
                            "response_regulator" if "response regulator" in txt else
                            "chaperone" if "chaperone" in txt else "other")
                    if kind == "anti_sigma" and not _anti_sigma_ok(
                            names[reg], reg, prod):
                        continue
                    pairs.append({
                        "genome": genome,
                        "regulator": reg,
                        "regulator_product": names[reg].get("product", ""),
                        "partner": part,
                        "partner_product": prod,
                        "partner_kind": kind,
                        "combined_score": 0,
                        "experiments": "0",
                        "database": "0",
                        "textmining": "0",
                        "neighborhood": "1",
                        "same_operon": "yes",
                        "evidence": "operon_product",
                        "status": "partner_candidate_not_confirmed",
                    })
    # Fallback de vecindad para genomas sin operón/STRING: mismo contig ±10 kb.
    if not pairs:
        by_contig: dict[str, list[dict[str, str]]] = {}
        for g in genes:
            by_contig.setdefault(g.get("contig", ""), []).append(g)
        for contig, gs in by_contig.items():
            gs = sorted(gs, key=lambda x: int(x.get("start") or 0))
            for i, reg_g in enumerate(gs):
                reg = (reg_g.get("gene_name") or "").lower()
                if reg not in regs:
                    continue
                rstart = int(reg_g.get("start") or 0)
                # Ventana local: no comparar contra todo el genoma.
                for j in range(max(0, i - 30), min(len(gs), i + 31)):
                    part_g = gs[j]
                    part = (part_g.get("gene_name") or "").lower()
                    if not part or part == reg or part in regs:
                        continue
                    if abs(int(part_g.get("start") or 0) - rstart) > 10000:
                        continue
                    prod = part_g.get("product") or ""
                    if not PARTNER_RE.search(prod):
                        continue
                    txt = f"{prod} {part}".lower()
                    kind = ("anti_sigma" if "anti-sigma" in txt else
                            "sensor" if "sensor kinase" in txt else
                            "response_regulator" if "response regulator" in txt else
                            "chaperone" if "chaperone" in txt else "other")
                    if kind == "anti_sigma" and not _anti_sigma_ok(
                            reg_g, reg, prod):
                        continue
                    pairs.append({
                        "genome": genome, "regulator": reg,
                        "regulator_product": reg_g.get("product", ""),
                        "partner": part, "partner_product": prod,
                        "partner_kind": kind, "combined_score": 0,
                        "experiments": "0", "database": "0",
                        "textmining": "0", "neighborhood": "1",
                        "same_operon": "no", "evidence": "neighborhood_product",
                        "status": "partner_candidate_not_confirmed",
                    })
    seen = set()
    unique = []
    for p in pairs:
        key = tuple(sorted((p["regulator"], p["partner"])))
        if key in seen:
            continue
        seen.add(key)
        unique.append(p)
    pairs = unique
    pairs.sort(key=lambda x: (-x["combined_score"], x["regulator"], x["partner"]))
    return {"version": VERSION, "genome": genome, "n_genes": len(genes),
            "n_pairs": len(pairs), "pairs": pairs,
            "n_by_kind": dict(Counter(p["partner_kind"] for p in pairs).most_common())}


COLS = ["genome", "regulator", "regulator_product", "partner", "partner_product",
        "partner_kind", "combined_score", "experiments", "database",
        "textmining", "neighborhood", "same_operon", "evidence", "status"]


def _write(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ")
                              .replace("\n", " ") for c in cols) + "\n")


def _report(res: dict[str, Any]) -> str:
    lines = [f"# Partners candidatos de reguladores — {res['genome']}", "",
             f"Pares STRING≥700: {res['n_pairs']} · tipos: {res['n_by_kind']}", "",
             "| regulador | partner | tipo | score | mismo operón |", "|---|---|---|---:|---|"]
    for p in res["pairs"][:30]:
        lines.append(f"| {p['regulator']} | {p['partner']} | {p['partner_kind']} | "
                     f"{p['combined_score']} | {p['same_operon']} |")
    lines += ["", "## Límites", "",
              "STRING es interacción funcional/física, no prueba unión directa.",
              "No hay estructura/co-folding en esta tabla.",
              "Para genomas no anotados no hay STRING: usar operón/dominio/ortología.",
              ""]
    return "\n".join(lines)


def selftest() -> str:
    assert PARTNER_RE.search("anti-sigma factor for FliA")
    assert REG_RE.search("RNA polymerase sigma factor FliA")
    return "partners sigma OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", default="ecoli_k12")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "partners")
    ap.add_argument("--min-score", type=int, default=700)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    genomes = [args.genome]
    if args.all:
        genomes = sorted(p.parent.name for p in (
            ROOT / "data" / "regulation").glob("*/genes.tsv"))
        if args.limit:
            genomes = genomes[:args.limit]
    all_rows = []
    summaries = []
    for genome in genomes:
        res = build(ROOT / "data", genome, args.min_score)
        out = args.out / genome
        _write(out / "partner_candidates.tsv", res["pairs"], COLS)
        (out / "partner_summary.json").write_text(
            json.dumps({k: v for k, v in res.items() if k != "pairs"},
                       ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        (out / "partner_report.md").write_text(_report(res), encoding="utf-8")
        all_rows.extend(res["pairs"])
        summaries.append({k: v for k, v in res.items() if k != "pairs"})
        print(f"{genome}: {res['n_pairs']} partners")
    if args.all:
        _write(args.out / "partners_all.tsv", all_rows, COLS)
        (args.out / "partners_all_summary.json").write_text(
            json.dumps({
                "n_genomes": len(genomes),
                "n_pairs": len(all_rows),
                "n_by_kind": dict(Counter(r["partner_kind"] for r in all_rows).most_common()),
                "n_anti_sigma": sum(1 for r in all_rows if r["partner_kind"] == "anti_sigma"),
                "genomes": summaries,
            }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"salida: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
