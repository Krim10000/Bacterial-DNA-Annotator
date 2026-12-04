#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Construye la tabla TF → gen sigma con evidencia y signo.

Fuentes:
  * RegulonDB NetworkRegulatorGene (TF/sRNA → gen, signo curado);
  * RegulonDB TF-RISet (sitio, distancia al promotor, PMIDs);
  * PRODORIC (aristas curadas de otras especies).

La tabla resultante es la arista de vuelta que falta para cerrar ciclos
σ↔TF. No inventa un signo: si las fuentes discrepan, escribe `conflict`.

Salida:
    data/regulatory/tf_sigma_edges.tsv
    data/regulatory/tf_sigma_edges_summary.json

Uso:
    python scripts/regulatory/03_build_tf_sigma_edges.py
    python scripts/regulatory/03_build_tf_sigma_edges.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = DATA / "regulatory" / "tf_sigma_edges.tsv"
SUMMARY = DATA / "regulatory" / "tf_sigma_edges_summary.json"

#: K-12 fallback si no existe sigma_factors.tsv.
K12_SIGMA = {
    "rpoD": "sigma70", "rpoS": "sigma38", "rpoH": "sigma32",
    "rpoN": "sigma54", "rpoE": "sigma24", "fliA": "sigma28",
    "fecI": "sigma19", "rseD": "sigma24",
}
COLS = [
    "genome", "tf_name", "sigma_gene", "sigma_type", "target", "sign",
    "sign_status", "mechanism", "position_class", "dist_to_promoter",
    "source_db", "source_table", "evidence_code", "confidence",
    "n_sources", "sources", "pmids", "source_id", "notes",
]


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _sign(value: str) -> str:
    v = (value or "").strip().lower()
    if v in {"+", "activator", "activation", "up"}:
        return "+"
    if v in {"-", "repressor", "repression", "down"}:
        return "-"
    if v in {"dual", "both", "dual_function"}:
        return "dual"
    if v in {"bend", "architectural", "architectural_bend"}:
        return "bend"
    return "unknown"


def _conf(value: str) -> str:
    v = (value or "").strip().upper()
    return {"S": "high", "A": "high", "B": "medium", "C": "medium",
            "D": "low", "W": "low", "HIGH": "high", "MEDIUM": "medium",
            "LOW": "low"}.get(v, "low")


def _tokens(target: str) -> list[str]:
    """Genes candidatos dentro de un target TU/gen (rpoE-rseABC → rpoE)."""
    text = (target or "").strip()
    if ":" in text:
        text = text.split(":", 1)[1]
    return [x for x in re.split(r"[-;,/| ]+", text) if x]


def _sigma_genes(data_root: Path, genome: str) -> dict[str, str]:
    rows = _read(data_root / "sigma" / genome / "sigma_factors.tsv")
    out = {}
    for r in rows:
        gene = (r.get("gene_name") or "").strip().lower()
        if gene:
            out[gene] = (r.get("sigma_type") or "").strip()
    if out:
        return out
    return dict(K12_SIGMA) if genome == "ecoli_k12" else {}


def _position_class(sign: str, dist: Any) -> str:
    try:
        d = float(str(dist).strip())
    except (TypeError, ValueError):
        d = None
    if sign == "bend":
        return "architectural_bend"
    if d is None:
        return "not_available"
    if d > 0:
        return "downstream_of_promoter"
    if sign == "+":
        if d <= -70:
            return "activator_class_I_candidate"
        if d <= -20:
            return "activator_class_II_candidate"
        return "promoter_proximal"
    if sign == "-":
        if d >= -20:
            return "repressor_steric_candidate"
        if d >= -70:
            return "repressor_upstream_candidate"
        return "repressor_far_upstream"
    return "unknown_sign"


def _add(rows: list[dict[str, Any]], **kw: Any) -> None:
    rows.append({c: kw.get(c, "") for c in COLS})


def build(data_root: Path = DATA) -> dict[str, Any]:
    out: list[dict[str, Any]] = []
    sig = _sigma_genes(data_root, "ecoli_k12")
    if sig:
        net = _read(data_root / "regulondb" / "NetworkRegulatorGene.tsv")
        for r in net:
            gene = (r.get("5)regulatedGeneName") or "").strip().lower()
            if gene not in sig:
                continue
            sign = _sign(r.get("6)function", ""))
            _add(out, genome="ecoli_k12",
                 tf_name=(r.get("2)regulatorName") or "").strip(),
                 sigma_gene=gene, sigma_type=sig.get(gene, ""),
                 target=gene, sign=sign,
                 sign_status="known" if sign in {"+", "-"} else "unknown",
                 mechanism="unknown",
                 position_class=_position_class(sign, None),
                 dist_to_promoter="",
                 source_db="RegulonDB", source_table="NetworkRegulatorGene",
                 evidence_code="curated_same_species",
                 confidence=_conf(r.get("7)confidenceLevel", "")),
                 n_sources=1, sources="RegulonDB:NetworkRegulatorGene",
                 pmids="", source_id="SRC:regulondb",
                 notes="signo curado; posición no disponible en esta tabla")
        for r in _read(data_root / "regulondb" / "TF-RISet.tsv"):
            target = r.get("19)targetTuOrGene", "")
            genes = _tokens(target)
            gene = next((g.lower() for g in genes if g.lower() in sig), "")
            if not gene:
                continue
            sign = _sign(r.get("11)riFunction", ""))
            dist = r.get("16)tfrsDistToPm", "")
            _add(out, genome="ecoli_k12",
                 tf_name=(r.get("4)regulatorName") or "").strip(),
                 sigma_gene=gene, sigma_type=sig.get(gene, ""),
                 target=target, sign=sign,
                 sign_status="known" if sign in {"+", "-"} else "unknown",
                 mechanism="site_distance_rule",
                 position_class=_position_class(sign, dist),
                 dist_to_promoter=dist,
                 source_db="RegulonDB", source_table="TF-RISet",
                 evidence_code="curated_same_species",
                 confidence=_conf(r.get("20)confidenceLevel", "")),
                 n_sources=1, sources="RegulonDB:TF-RISet",
                 pmids=(r.get("26)tfrsPMIDS") or "").strip(),
                 source_id="SRC:regulondb",
                 notes=f"sigmaF={r.get('15)sigmaF','')}; {r.get('21)tfrsEvidence','')[:80]}")
    # PRODORIC: aristas curadas de otras especies.
    sigma_cache: dict[str, dict[str, str]] = {"ecoli_k12": sig}
    for r in _read(data_root / "regulatory" / "evidence_edges.tsv"):
        if (r.get("source_db") or "").strip().upper() != "PRODORIC":
            continue
        genome = (r.get("genome") or "").strip()
        if genome not in sigma_cache:
            sigma_cache[genome] = _sigma_genes(data_root, genome)
        sig_g = sigma_cache[genome]
        if not sig_g:
            continue
        gene = next((g.lower() for g in _tokens(r.get("target", ""))
                     if g.lower() in sig_g), "")
        if not gene:
            continue
        sign = _sign(r.get("regulation", ""))
        _add(out, genome=genome,
             tf_name=(r.get("tf_name") or "").strip(),
             sigma_gene=gene, sigma_type=sig_g.get(gene, ""),
             target=r.get("target", ""), sign=sign,
             sign_status="known" if sign in {"+", "-"} else "unknown",
             mechanism="curated_other_species",
             position_class=_position_class(sign, None),
             dist_to_promoter="",
             source_db="PRODORIC", source_table="evidence_edges",
             evidence_code="curated_other_species",
             confidence=_conf(r.get("confidence", "")),
             n_sources=1, sources="PRODORIC:evidence_edges",
             pmids="", source_id="SRC:prodoric",
             notes="arista curada de otra especie; no transferida por ortología")
    # Agregar por (genoma, TF, sigma) conservando fuentes y conflictos.
    by: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for r in out:
        by[(r["genome"], r["tf_name"], r["sigma_gene"])].append(r)
    merged: list[dict[str, Any]] = []
    for (genome, tf, gene), group in sorted(by.items()):
        signs = sorted({g["sign"] for g in group if g["sign"] not in {"", "unknown"}})
        sign = signs[0] if len(signs) == 1 else ("conflict" if signs else "unknown")
        best = max(group, key=lambda g: {"high": 3, "medium": 2, "low": 1}.get(
            g["confidence"], 0))
        # La posición viene de TF-RISet, no de la tabla de red; no se pierde al
        # agregar por confianza.
        positioned = next((g for g in group
                           if g["position_class"] not in {"", "not_available"}
                           and g["dist_to_promoter"]), None)
        pmids = sorted({p for g in group for p in re.split(r"[|,; ]+", g["pmids"]) if p})
        sources = sorted({g["source_table"] for g in group})
        merged.append({
            **best,
            **({"position_class": positioned["position_class"],
                "dist_to_promoter": positioned["dist_to_promoter"],
                "mechanism": positioned["mechanism"]} if positioned else {}),
            "sign": sign,
            "sign_status": ("known" if sign in {"+", "-"} else
                            "conflict" if sign == "conflict" else "unknown"),
            "n_sources": len(group),
            "sources": ";".join(sources),
            "pmids": ";".join(pmids[:8]),
            "notes": (best.get("notes", "") + " | " +
                      f"signs={','.join(signs) or 'unknown'}; n={len(group)}").strip(" |"),
        })
    merged.sort(key=lambda r: (r["genome"], r["tf_name"], r["sigma_gene"]))
    return {"rows": merged, "genomes": sorted({r["genome"] for r in merged})}

def _write(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    res = build(DATA)
    if args.selftest:
        assert res["rows"], "sin aristas TF→sigma"
        assert all(r["sign"] in {"+", "-", "unknown", "conflict", "dual", "bend"}
                   for r in res["rows"])
        print(f"TF→sigma OK: {len(res['rows'])} aristas")
        return 0
    _write(args.out, res["rows"])
    summary = {
        "rows": len(res["rows"]),
        "genomes": len({r["genome"] for r in res["rows"]}),
        "by_sign": {},
        "by_source": {},
        "conflicts": sum(1 for r in res["rows"] if r["sign"] == "conflict"),
        "output": str(args.out),
    }
    for r in res["rows"]:
        summary["by_sign"][r["sign"]] = summary["by_sign"].get(r["sign"], 0) + 1
        summary["by_source"][r["source_db"]] = summary["by_source"].get(
            r["source_db"], 0) + 1
    SUMMARY.write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                       encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
