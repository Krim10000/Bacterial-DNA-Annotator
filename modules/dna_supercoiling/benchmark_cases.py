"""Cruza casos documentados de supercoiling con candidatos intergénicos.

Solo evaluación: corre el módulo por especie con datos locales y busca el
primer candidato que flanquee el gen/operón del caso. No usa los casos para
puntuar.
"""
from __future__ import annotations

import argparse
import csv
import re
from collections import Counter
from pathlib import Path
from typing import Any

from modules import get
from modules.base import RunContext

SPECIES_MAP = {
    "Escherichia coli": "ecoli_k12",
    "E. coli": "ecoli_k12",
    "Salmonella typhimurium": "styphimurium",
    "S. typhimurium": "styphimurium",
    "Bacillus subtilis": "subtilis",
    "B. subtilis": "subtilis",
    "Streptococcus pneumoniae": "spneumoniae",
    "S. pneumoniae": "spneumoniae",
    "Mycobacterium tuberculosis": "mtb_h37rv",
    "M. tuberculosis": "mtb_h37rv",
    "Staphylococcus aureus": "saureus",
    "S. aureus": "saureus",
    "Streptomyces coelicolor": "scoelicolor",
    "S. coelicolor": "scoelicolor",
    "Vibrio cholerae": "vcholerae",
    "V. cholerae": "vcholerae",
}
ALIASES = {"topoi": "topa", "topoiii": "topb", "topoiv": "parc",
           "prou": "prov", "ilvpg": "ilvg"}


def _read(path: Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _tokens(text: str) -> list[str]:
    out: list[str] = []
    raw = str(text or "").lower()
    for part in re.split(r"[;,]", raw):
        part = part.strip()
        for inside in re.findall(r"\((.*?)\)", part):
            for token in re.split(r"[;,\s]+", inside):
                token = re.sub(r"[^a-z0-9\-]", "", token)
                if len(token) >= 2:
                    out.append(ALIASES.get(token, token))
        part = re.sub(r"\(.*?\)", " ", part)
        for token in re.split(r"\s+", part):
            token = re.sub(r"[^a-z0-9\-]", "", token)
            if len(token) >= 2:
                out.append(ALIASES.get(token, token))
    return list(dict.fromkeys(out))


def _match(token: str, names: set[str]) -> bool:
    for name in names:
        n = name.lower().strip()
        if not n:
            continue
        if n == token:
            return True
        if len(n) >= 3 and token.startswith(n):
            return True
        if len(token) >= 3 and n.startswith(token):
            return True
    return False


def _operon_labels(data_root: Path, genome: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for row in _read(data_root / "regulation" / genome / "operons.tsv"):
        oid = str(row.get("operon_id") or "").strip()
        label = str(row.get("label") or "").strip()
        if oid:
            out[oid] = label
    return out


def _candidate_names(row: dict[str, str], labels: dict[str, str]) -> set[str]:
    names = set()
    for key in ("left_gene", "right_gene"):
        for value in str(row.get(key) or "").split(","):
            if value.strip():
                names.add(value.strip())
    for key in ("gene", "gene_operon", "operon_left", "operon_right"):
        value = str(row.get(key) or "").strip()
        if value:
            names.add(value)
            if value in labels:
                names.add(labels[value])
    return names


def run_species_cases(data_root: Path, out_root: Path, cases: list[dict[str, str]],
                      genome: str, *, top_k: int = 50) -> list[dict[str, Any]]:
    mod = get("dna_supercoiling")
    ctx = RunContext(data_root=data_root, out_root=out_root,
                     config=mod.config({"max_regions": 5000, "window": 300}))
    result = mod.run(ctx, genome)
    if not result.ok:
        return [{"case_id": c.get("case_id", ""), "genome": genome,
                 "hit": "no", "reason": result.error} for c in cases]
    candidates = _read(result.outputs.get("gene_candidates")
                       or result.outputs["intergenic"])
    candidates.sort(key=lambda r: float(r.get("score") or 0), reverse=True)
    labels = _operon_labels(data_root, genome)
    rows = []
    for case in cases:
        tokens = _tokens(case.get("genes_operon", ""))
        best = None
        for rank, cand in enumerate(candidates, 1):
            names = _candidate_names(cand, labels)
            if any(_match(t, names) for t in tokens):
                best = (rank, cand)
                break
        if best:
            rank, cand = best
            rows.append({
                "case_id": case.get("case_id", ""),
                "species": case.get("species", ""),
                "genome": genome,
                "matched_region": cand.get("region_id", ""),
                "rank": rank,
                "hit": "yes" if rank <= top_k and cand.get("status") == "candidate" else "no",
                "candidate_status": cand.get("status", ""),
                "tier": cand.get("tier", ""),
                "score": cand.get("score", ""),
                "direction": case.get("direction", ""),
                "tokens": ";".join(tokens),
            })
        else:
            rows.append({
                "case_id": case.get("case_id", ""),
                "species": case.get("species", ""),
                "genome": genome,
                "matched_region": "", "rank": "", "hit": "no",
                "candidate_status": "", "tier": "", "score": "",
                "direction": case.get("direction", ""),
                "tokens": ";".join(tokens),
            })
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cases", type=Path,
                        default=Path("docs/examples/dna_supercoiling/cases.tsv"))
    parser.add_argument("--data-root", type=Path, default=Path("data"))
    parser.add_argument("--out-root", type=Path,
                        default=Path(".scratch/supercoiling_benchmark"))
    parser.add_argument("--out", type=Path,
                        default=Path("docs/examples/dna_supercoiling/benchmark_cases.tsv"))
    parser.add_argument("--top-k", type=int, default=50)
    args = parser.parse_args(argv)
    cases = _read(args.cases)
    by_species: dict[str, list[dict[str, str]]] = {}
    for case in cases:
        species = str(case.get("species") or "").strip()
        genome = SPECIES_MAP.get(species)
        if not genome:
            for key, value in SPECIES_MAP.items():
                if key.lower() in species.lower():
                    genome = value
                    break
        if genome:
            by_species.setdefault(genome, []).append(case)
    rows = []
    for genome, group in by_species.items():
        print(f"evaluando {genome}: {len(group)} casos")
        rows.extend(run_species_cases(args.data_root, args.out_root, group,
                                      genome, top_k=args.top_k))
    fields = ["case_id", "species", "genome", "matched_region", "rank",
              "hit", "candidate_status", "tier", "score", "direction",
              "tokens", "reason"]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=fields,
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    hits = sum(1 for r in rows if r["hit"] == "yes")
    print(f"casos={len(rows)} hits@{args.top_k}={hits}")
    print(f"escrito: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
