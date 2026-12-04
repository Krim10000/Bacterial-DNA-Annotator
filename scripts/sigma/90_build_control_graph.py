#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Construye un grafo de control candidato sigma/TF/operón y detecta ciclos.

Cruza:
  * sigma → operón (sigma_promoters.tsv)
  * TF → operón (regulon.json)
  * sigma → gen TF (si el operón del TF tiene promotor sigma)
  * TF → gen sigma (si el TF regula el operón del sigma)
  * módulos funcionales (sigma_modules.tsv) como evidencia
  * gold (opcional) para marcar soporte

No inventa signo: sigma→operón es `+` por mecanismo; TF→operón usa el signo
curado de regulon.json; si falta, `unknown`. Un ciclo topológico sin signo se
reporta como `structural_cycle_candidate`, no como lazo confirmado.

Uso:
    python scripts/sigma/90_build_control_graph.py --genome ecoli_k12
    python scripts/sigma/90_build_control_graph.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

try:
    import networkx as nx
except Exception:  # pragma: no cover
    nx = None

VERSION = "1.0.0"

#: Gen canónico del factor sigma en K-12.
SIGMA_GENES = {
    "sigma70": "rpoD", "sigma54": "rpoN", "sigma38": "rpoS",
    "sigma32": "rpoH", "sigma28": "fliA", "sigma24": "rpoE",
}


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _conf_rank(value: str) -> int:
    return {"high": 3, "medium": 2, "low": 1}.get((value or "").lower(), 0)


def _conf_label(rank: int) -> str:
    return {3: "high", 2: "medium", 1: "low"}.get(rank, "low")


def _gene_operons(data_root: Path, genome: str) -> dict[str, str]:
    rows = _read(data_root / "regulation" / genome / "operon_genes.tsv")
    out = {}
    for r in rows:
        name = (r.get("gene_name") or "").strip().lower()
        if name:
            out[name] = r.get("operon_id", "")
    return out


def _sigma_promoters(data_root: Path, genome: str) -> list[dict[str, str]]:
    return _read(data_root / "sigma" / genome / "sigma_promoters.tsv")


def _regulon(data_root: Path, genome: str) -> list[dict[str, str]]:
    path = data_root / "regulation" / genome / "regulon.json"
    if not path.exists():
        return []
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    return list(data.get("edges") or [])


def _tf_sigma_edges(data_root: Path, genome: str) -> list[dict[str, str]]:
    """Aristas TF→gen sigma curadas (RegulonDB/PRODORIC)."""
    return _read(data_root / "regulatory" / "tf_sigma_edges.tsv")


def _modules(data_root: Path, genome: str) -> dict[str, dict[str, str]]:
    rows = _read(data_root / "sigma" / "modules" / genome / "sigma_modules.tsv")
    out = {}
    for r in rows:
        sig = r.get("sigma", "")
        term = r.get("term", "")
        out[(sig, term)] = r
    return out


def build(data_root: Path, genome: str) -> dict[str, Any]:
    if nx is None:
        raise RuntimeError("networkx no está instalado")
    gene_op = _gene_operons(data_root, genome)
    sigma_rows = _sigma_promoters(data_root, genome)
    tf_edges = _regulon(data_root, genome)
    tf_sigma = [r for r in _tf_sigma_edges(data_root, genome)
                if r.get("genome", genome) == genome]
    modules = _modules(data_root, genome)
    G = nx.DiGraph()
    edges: list[dict[str, Any]] = []

    def add_edge(src: str, dst: str, etype: str, sign: str, conf: str,
                 evidence: str, source: str, **extra: Any) -> None:
        G.add_node(src)
        G.add_node(dst)
        G.add_edge(src, dst, etype=etype, sign=sign, confidence=conf,
                   evidence=evidence, source=source, **extra)
        edges.append({"source": src, "target": dst, "type": etype,
                      "sign": sign, "confidence": conf,
                      "evidence": evidence, "source_ref": source, **extra})

    # sigma -> operón
    sigma_by_operon: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in sigma_rows:
        op = r.get("operon_id", "")
        sig = r.get("sigma", "")
        if not op or not sig:
            continue
        sigma_by_operon[op].append(r)
        conf = {"sospecha_fuerte": "high", "sospecha_media": "medium"}.get(
            r.get("confidence_label", ""), "low")
        add_edge(f"sigma:{sig}", f"operon:{op}", "sigma_promoter", "+", conf,
                 r.get("evidence", ""), "sigma_promoters.tsv",
                 module_term="", operon_label=r.get("operon_label", ""),
                 sigma_status=r.get("sigma_status", ""))

    # TF -> operón
    for r in tf_edges:
        tf = r.get("tf", "")
        op = r.get("target_operon", "")
        if not tf or not op:
            continue
        sign = r.get("sign", "") or "unknown"
        if sign in {"bend", "?"}:
            sign = "unknown"
        conf = {"high": "high", "medium": "medium"}.get(
            r.get("confidence", ""), "low")
        add_edge(f"tf:{tf}", f"operon:{op}", "tf_regulon", sign, conf,
                 r.get("evidence", ""), "regulon.json",
                 tf_target_genes=r.get("target_genes", ""))

    # sigma -> gen TF
    for tf in sorted({r.get("tf", "") for r in tf_edges if r.get("tf")}):
        op = gene_op.get(tf) or gene_op.get(tf.lower())
        if not op:
            continue
        for r in sigma_by_operon.get(op, []):
            sig = r.get("sigma", "")
            conf = {"sospecha_fuerte": "high", "sospecha_media": "medium"}.get(
                r.get("confidence_label", ""), "low")
            add_edge(f"sigma:{sig}", f"tf:{tf}", "sigma_to_tf_gene", "+", conf,
                     r.get("evidence", ""), "sigma_promoters.tsv",
                     tf_gene=tf, tf_operon=op)

    # TF -> gen sigma: tabla curada (prioridad 1)
    seen_tf_sigma: set[tuple[str, str]] = set()
    for r in tf_sigma:
        tf = (r.get("tf_name") or "").strip()
        sig = (r.get("sigma_type") or "").strip()
        if not tf or not sig:
            continue
        sign = (r.get("sign") or "unknown").strip()
        if sign not in {"+", "-"}:
            sign = "unknown"
        conf = (r.get("confidence") or "low").strip()
        add_edge(f"tf:{tf}", f"sigma:{sig}", "tf_to_sigma_gene", sign, conf,
                 r.get("evidence_code", "curated"), "tf_sigma_edges.tsv",
                 source_db=r.get("source_db", ""),
                 sources=r.get("sources", ""),
                 pmids=r.get("pmids", ""),
                 n_sources=r.get("n_sources", ""),
                 position_class=r.get("position_class", ""),
                 dist_to_promoter=r.get("dist_to_promoter", ""),
                 sigma_gene=r.get("sigma_gene", ""),
                 sigma_operon="")
        seen_tf_sigma.add((tf, sig))

    # TF -> gen sigma (fallback desde regulon; no duplica la tabla)
    sigma_genes = {r.get("sigma", "") for r in sigma_rows if r.get("sigma")}
    for sig in sorted(sigma_genes):
        gene = SIGMA_GENES.get(sig)
        op = gene_op.get(gene.lower()) if gene else None
        if not op:
            continue
        for r in tf_edges:
            if r.get("target_operon") != op:
                continue
            tf = r.get("tf", "")
            if (tf, sig) in seen_tf_sigma:
                continue
            sign = r.get("sign", "") or "unknown"
            if sign in {"bend", "?"}:
                sign = "unknown"
            conf = {"high": "high", "medium": "medium"}.get(
                r.get("confidence", ""), "low")
            add_edge(f"tf:{tf}", f"sigma:{sig}", "tf_to_sigma_gene", sign, conf,
                     r.get("evidence", ""), "regulon.json",
                     sigma_gene=sig, sigma_operon=op)

    # Ciclos topológicos entre sigma/TF (2-4 nodos)
    st_nodes = [n for n in G.nodes if n.startswith(("sigma:", "tf:"))]
    H = G.subgraph(st_nodes).copy()
    cycles = []
    if H.number_of_nodes() <= 80:
        for cycle in nx.simple_cycles(H, length_bound=4):
            if len(cycle) < 2:
                continue
            # rotación canónica para no duplicar
            rots = []
            for i in range(len(cycle)):
                rots.append(tuple(cycle[i:] + cycle[:i]))
            canon = min(rots)
            if any(c["nodes"] == list(canon) for c in cycles):
                continue
            es = []
            for a, b in zip(cycle, cycle[1:] + cycle[:1]):
                d = H.get_edge_data(a, b) or {}
                es.append(d)
            signs = [d.get("sign", "unknown") for d in es]
            known = [s for s in signs if s in {"+", "-"}]
            net = "+"
            for s in known:
                if s == "-":
                    net = "-" if net == "+" else "+"
            sign_status = "known" if len(known) == len(signs) else "unknown"
            rank = min((_conf_rank(d.get("confidence", "")) for d in es),
                       default=0)
            cycles.append({
                "cycle_id": f"cyc{len(cycles)+1:04d}",
                "nodes": list(canon),
                "length": len(canon),
                "edges": [{"source": a, "target": b, "type": d.get("etype", ""),
                           "sign": d.get("sign", "unknown")} for (a, b), d in
                          zip(zip(cycle, cycle[1:] + cycle[:1]), es)],
                "signs": signs,
                "net_sign": net if sign_status == "known" else "unknown",
                "sign_status": sign_status,
                "confidence": _conf_label(rank),
                "status": "structural_cycle_candidate" if sign_status == "unknown"
                          else "signed_cycle_candidate",
            })
    cycles.sort(key=lambda c: (c["length"], c["cycle_id"]))
    # Motivos de control: cascada sigma→TF→operón y FFL si sigma también
    # regula el operón directly.
    motifs = []
    sig_to_tf = [e for e in edges if e["type"] == "sigma_to_tf_gene"]
    tf_to_op = [e for e in edges if e["type"] == "tf_regulon"]
    sig_to_op = {(e["source"], e["target"]): e for e in edges
                 if e["type"] == "sigma_promoter"}
    for s2t in sig_to_tf:
        sig, tf = s2t["source"], s2t["target"]
        for t2o in tf_to_op:
            if t2o["source"] != tf:
                continue
            direct = sig_to_op.get((sig, t2o["target"]))
            if direct:
                kind = "coherent_ffl" if t2o["sign"] == "+" else (
                    "incoherent_ffl" if t2o["sign"] == "-" else "unknown_ffl")
            else:
                kind = "cascade_candidate"
            motifs.append({
                "motif": kind, "sigma": sig, "tf": tf,
                "operon": t2o["target"], "tf_sign": t2o["sign"],
                "sigma_direct": "yes" if direct else "no",
                "sigma_confidence": s2t.get("confidence", ""),
                "tf_confidence": t2o.get("confidence", ""),
                "min_confidence": _conf_label(min(
                    _conf_rank(s2t.get("confidence", "")),
                    _conf_rank(t2o.get("confidence", "")))),
                "status": "structural_motif_candidate",
            })
    motifs.sort(key=lambda m: (m["motif"], m["sigma"], m["tf"], m["operon"]))
    # co-regulación sigma+TF sobre el mismo operón
    co = []
    by_op = defaultdict(lambda: {"sigma": set(), "tf": set()})
    for e in edges:
        if e["type"] == "sigma_promoter":
            by_op[e["target"]]["sigma"].add(e["source"])
        elif e["type"] == "tf_regulon":
            by_op[e["target"]]["tf"].add(e["source"])
    for op, v in by_op.items():
        for sig in sorted(v["sigma"]):
            for tf in sorted(v["tf"]):
                co.append({"operon": op, "sigma": sig, "tf": tf,
                           "status": "co_regulation_candidate"})
    return {
        "version": VERSION,
        "genome": genome,
        "n_nodes": G.number_of_nodes(),
        "n_edges": G.number_of_edges(),
        "n_sigma_nodes": sum(1 for n in G.nodes if n.startswith("sigma:")),
        "n_tf_nodes": sum(1 for n in G.nodes if n.startswith("tf:")),
        "n_operon_nodes": sum(1 for n in G.nodes if n.startswith("operon:")),
        "n_cycles": len(cycles),
        "n_signed_cycles": sum(1 for c in cycles if c["sign_status"] == "known"),
        "n_co_regulation": len(co),
        "n_motifs": len(motifs),
        "n_ffl": sum(1 for m in motifs if m["motif"].endswith("_ffl")),
        "n_cascade": sum(1 for m in motifs if m["motif"] == "cascade_candidate"),
        "edges": edges,
        "motifs": motifs,
        "cycles": cycles,
        "co_regulation": co,
    }


def _write_tsv(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            vals = []
            for c in cols:
                v = row.get(c, "")
                if isinstance(v, (list, dict)):
                    v = json.dumps(v, ensure_ascii=False, sort_keys=True)
                vals.append(str(v).replace("\t", " ").replace("\n", " "))
            fh.write("\t".join(vals) + "\n")


def _report(res: dict) -> str:
    lines = [f"# Grafo de control — {res['genome']}", "",
             f"Nodos: {res['n_nodes']} · aristas: {res['n_edges']} · "
             f"ciclos: {res['n_cycles']} · con signo: {res['n_signed_cycles']} · "
             f"co-regulación: {res['n_co_regulation']} · "
             f"motivos: {res.get('n_motifs', 0)} "
             f"(FFL {res.get('n_ffl', 0)}, cascada {res.get('n_cascade', 0)})", "",
             "## Ciclos topológicos", ""]
    if not res["cycles"]:
        lines.append("No se detectaron ciclos de longitud 2–4 entre sigma y TF.")
    else:
        lines += ["| id | largo | nodos | signo | estado | confianza |",
                  "|---|---:|---|---|---|---|"]
        for c in res["cycles"][:20]:
            lines.append(f"| {c['cycle_id']} | {c['length']} | "
                         f"{' → '.join(c['nodes'])} | {c['net_sign']} | "
                         f"{c['status']} | {c['confidence']} |")
    lines += ["", "## Límites", "",
              "Un ciclo topológico no es un lazo funcional.",
              "Sin signo y condición se reporta `structural_cycle_candidate`.",
              "La co-regulación sigma+TF no implica interacción física.",
              ""]
    return "\n".join(lines)


def selftest() -> str:
    assert _conf_rank("high") == 3
    assert _conf_label(2) == "medium"
    return "grafo de control sigma OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "sigma" / "control")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest()); return 0
    if not args.genome:
        ap.error("indica --genome o --selftest")
    data_root = ROOT / "data"
    res = build(data_root, args.genome)
    out = args.out / args.genome
    _write_tsv(out / "control_edges.tsv", res["edges"],
               ["source", "target", "type", "sign", "confidence", "evidence",
                "source_ref", "module_term", "operon_label", "sigma_status",
                "tf_target_genes", "tf_gene", "tf_operon", "sigma_gene",
                "sigma_operon", "source_db", "sources", "pmids", "n_sources",
                "position_class", "dist_to_promoter"])
    _write_tsv(out / "control_cycles.tsv", res["cycles"],
               ["cycle_id", "length", "nodes", "signs", "net_sign",
                "sign_status", "confidence", "status", "edges"])
    _write_tsv(out / "control_co_regulation.tsv", res["co_regulation"],
               ["operon", "sigma", "tf", "status"])
    _write_tsv(out / "control_motifs.tsv", res.get("motifs", []),
               ["motif", "sigma", "tf", "operon", "tf_sign", "sigma_direct",
                "sigma_confidence", "tf_confidence", "min_confidence",
                "status"])
    (out / "control_graph.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "control_report.md").write_text(_report(res), encoding="utf-8")
    print(f"{args.genome}: {res['n_nodes']} nodos, {res['n_edges']} aristas, "
          f"{res['n_cycles']} ciclos ({res['n_signed_cycles']} con signo), "
          f"{res.get('n_motifs', 0)} motivos")
    print(f"salida: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
