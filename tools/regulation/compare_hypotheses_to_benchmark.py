#!/usr/bin/env python3
"""Comparar hipótesis parciales con el set documentado 49.

No exige cierre ni aristas. Mide si el TF del caso documentado tiene una
hipótesis en el catálogo y cuál es su mejor estado.

Fuente de las hipótesis (``--source``)
--------------------------------------
``auto`` (por defecto)
    Prefiere el GenomeIR (``out/genome_ir/<genoma>/ir_circuits.tsv``) si está
    generado; si no, cae al catálogo legacy
    (``out/loop_hypothesis_catalog/<genoma>/hypotheses.tsv``).
``ir``
    Fuerza el GenomeIR. Usa el mismo mapeo de estados que
    ``loop_hypothesis_catalog.py --source ir`` (función compartida), para que
    ambos no divergan.
``legacy``
    Fuerza el catálogo legacy (comportamiento histórico).

Las columnas y el resumen de salida no cambian; solo se añade ``source`` al
``summary.json`` para trazabilidad. No se reporta F1 ni cierre.
"""
from __future__ import annotations
import argparse, csv, json, sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
TOOLS = Path(__file__).resolve().parent
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

import loop_hypothesis_catalog as catalog  # noqa: E402  (herramienta hermana)

RANK = {"strong_suspicion": 6, "multi_evidence": 5, "role_suspected": 4,
        "candidate": 3, "topology_partial": 2, "regulator_missing": 1}
SOURCE_CHOICES = ("auto", "ir", "legacy")

def read(p):
    p=Path(p)
    if not p.exists(): return []
    with p.open(encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def norm_tf(value: str) -> str:
    text=str(value or "").lower().replace("~p","").replace(" (","(").strip()
    text=text.split("(")[0].strip()
    return text


def hypotheses_from_catalog(catalog_dir: Path):
    """Hipótesis del catálogo legacy (una fila por circuito/ciclo)."""
    hyps=defaultdict(list)
    for p in Path(catalog_dir).glob("*/hypotheses.tsv"):
        for row in read(p):
            hyps[(row.get("genome",""), norm_tf(row.get("tf","")))].append(row)
    return hyps


def hypotheses_from_ir(data_root: Path, out_root: Path):
    """Hipótesis construidas desde el GenomeIR con el mapeo del catálogo."""
    hyps=defaultdict(list)
    base = Path(out_root) / "genome_ir"
    if not base.exists():
        return hyps
    for path in sorted(base.glob("*/ir_circuits.tsv")):
        genome = path.parent.name
        for row in catalog.ir_catalog_rows(data_root, out_root, genome):
            hyps[(row.get("genome", genome), norm_tf(row.get("tf","")))].append(row)
    return hyps


def resolve_source(requested: str, out_root: Path) -> str:
    """Resuelve ``auto|ir|legacy`` a la fuente efectiva."""
    requested = (requested or "auto").strip().lower()
    if requested not in SOURCE_CHOICES:
        raise ValueError(f"--source inválido: {requested!r}; usa {SOURCE_CHOICES}")
    if requested == "auto":
        has_ir = any((Path(out_root) / "genome_ir").glob("*/ir_circuits.tsv")) \
            if (Path(out_root) / "genome_ir").exists() else False
        return "ir" if has_ir else "legacy"
    if requested == "ir" and not any(
            (Path(out_root) / "genome_ir").glob("*/ir_circuits.tsv")):
        raise FileNotFoundError(
            f"No hay GenomeIR en {Path(out_root) / 'genome_ir'}; ejecuta el "
            "módulo genome_ir o usa --source legacy.")
    return requested


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bench", type=Path, default=ROOT/"docs/documented_loops_benchmark.tsv")
    ap.add_argument("--catalog", type=Path, default=ROOT/"out/loop_hypothesis_catalog",
                    help="Catálogo legacy (solo se usa con --source legacy).")
    ap.add_argument("--data-root", type=Path, default=ROOT/"data")
    ap.add_argument("--out-root", type=Path, default=ROOT/"out",
                    help="Raíz de salidas; de ahí se lee genome_ir/ en modo ir.")
    ap.add_argument("--source", choices=SOURCE_CHOICES, default="auto",
                    help="Origen de las hipótesis: auto (prefiere IR), ir o legacy.")
    ap.add_argument("--out", type=Path, default=ROOT/"out/hypothesis_benchmark")
    ap.add_argument("--write", action="store_true")
    args=ap.parse_args()
    try:
        effective=resolve_source(args.source, args.out_root)
    except (FileNotFoundError, ValueError) as exc:
        raise SystemExit(str(exc))
    bench=read(args.bench)
    if effective=="ir":
        hyps=hypotheses_from_ir(args.data_root, args.out_root)
    else:
        hyps=hypotheses_from_catalog(args.catalog)
    rows=[]
    for b in bench:
        g=b.get("genome",""); tf=norm_tf(b.get("tf",""))
        matches=hyps.get((g,tf), [])
        best=max(matches, key=lambda r: RANK.get(r.get("status",""),0), default={})
        rows.append({"loop_id":b.get("loop_id",""),"genome":g,"tf":b.get("tf",""),
                     "expected_closed":b.get("expected_closed",""),
                     "best_status":best.get("status",""),
                     "best_loop_id":best.get("loop_id",""),
                     "n_hypotheses":str(len(matches)),
                     "is_strong":"yes" if best.get("status")=="strong_suspicion" else "no",
                     "matched":"yes" if matches else "no"})
    by_expected=defaultdict(Counter)
    for r in rows:
        key="closed" if r["expected_closed"].lower() in {"true","1","yes"} else "open"
        by_expected[key][r["is_strong"]]+=1
        by_expected[key]["matched" if r["matched"]=="yes" else "missing"]+=1
    summary={"n_cases":len(rows),
             "closed":dict(by_expected["closed"]),
             "open":dict(by_expected["open"]),
             "source":effective,
             "note":"Comparación por TF; no exige aristas ni cierre. no_gold."}
    print(json.dumps(summary,indent=2,ensure_ascii=False))
    if args.write:
        args.out.mkdir(parents=True,exist_ok=True)
        with (args.out/"hypothesis_vs_benchmark.tsv").open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
            w.writeheader(); w.writerows(rows)
        (args.out/"summary.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding="utf-8")
        print(f"escrito {args.out} (fuente={effective})")

if __name__=="__main__":
    main()
