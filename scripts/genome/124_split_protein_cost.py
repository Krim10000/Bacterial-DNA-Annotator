#!/usr/bin/env python3
"""Parte el detalle de coste por proteína en un fichero por especie.

``123_protein_cost_stats.py`` escribe ``protein_cost_proteins.tsv.gz`` con las
1,34 M de proteínas juntas (~37 MB). La webapp necesita abrir **una** especie
para pintar el mapa de calor y listar las proteínas de una casilla, así que este
script reparte ese fichero en ``by_genome/<genoma>.tsv.gz`` y añade la
anotación disponible (producto, nombre de gen, locus) para reutilizar la ficha
de gen.

No recalcula nada: sólo lee el TSV.gz de 123 y los ``protein_paths.tsv`` /
``genes.tsv`` ya existentes.
"""
from __future__ import annotations
import argparse, csv, gzip, json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DIR = ROOT / "data/sigma/protein_cost"
AB = ROOT / "data/annotations_ab_initio"
REG = ROOT / "data/regulation"

OUT_COLS = ["genome", "protein_id", "length", "cost_mean", "cost_index",
            "cost_z", "expensive_frac", "n_per_res", "c_per_res", "len_class",
            "cost_class", "flag_small_expensive", "flag_large_cheap", "known",
            "product", "gene_name", "locus_tag"]


def _annotation(genome: str) -> dict[str, dict[str, str]]:
    """``protein_id -> {product, gene_name, locus_tag}`` para una especie."""
    out: dict[str, dict[str, str]] = {}
    paths = AB / genome / "protein_paths.tsv"
    if paths.is_file():
        with paths.open(newline="", encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                pid = (row.get("protein_id") or "").strip()
                if not pid:
                    continue
                out[pid] = {"product": (row.get("product") or "").strip(),
                            "gene_name": (row.get("gene") or "").strip(),
                            "locus_tag": ""}
    genes = REG / genome / "genes.tsv"
    if not genes.is_file() and genome == "ecoli_k12":
        genes = REG / "ecoli_k12" / "genes.tsv"
    if genes.is_file():
        with genes.open(newline="", encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                gid = (row.get("gene_id") or "").strip()
                if not gid:
                    continue
                cur = out.setdefault(gid, {"product": "", "gene_name": "", "locus_tag": ""})
                if not cur["product"]:
                    cur["product"] = (row.get("product") or "").strip()
                if not cur["gene_name"]:
                    cur["gene_name"] = (row.get("gene_name") or "").strip()
                if not cur["locus_tag"]:
                    cur["locus_tag"] = (row.get("locus_tag") or "").strip()
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", type=Path, default=DEFAULT_DIR)
    ap.add_argument("--global-tsv", type=Path, default=None,
                    help="por defecto <dir>/protein_cost_proteins.tsv.gz")
    a = ap.parse_args()
    src = a.global_tsv or (a.dir / "protein_cost_proteins.tsv.gz")
    if not src.is_file():
        raise SystemExit(f"falta {src}; ejecuta antes 123_protein_cost_stats.py")
    outdir = a.dir / "by_genome"
    outdir.mkdir(parents=True, exist_ok=True)

    shown: dict[str, int] = defaultdict(int)
    current, writer, fh = None, None, None
    try:
        with gzip.open(src, "rt", encoding="utf-8", newline="") as fh_in:
            reader = csv.DictReader(fh_in, delimiter="\t")
            for row in reader:
                genome = row["genome"]
                if genome != current:
                    if genome in shown:
                        raise SystemExit(
                            f"{genome} aparece en dos bloques; se esperaba orden por especie")
                    if fh is not None:
                        fh.close()
                    ann = _annotation(genome)
                    fh = gzip.open(outdir / f"{genome}.tsv.gz", "wt",
                                   encoding="utf-8", newline="")
                    writer = csv.DictWriter(fh, fieldnames=OUT_COLS, delimiter="\t",
                                            extrasaction="ignore")
                    writer.writeheader()
                    current = genome
                info = ann.get(row["protein_id"], {})
                writer.writerow({**row, **{
                    "product": info.get("product", ""),
                    "gene_name": info.get("gene_name", ""),
                    "locus_tag": info.get("locus_tag", ""),
                }})
                shown[genome] += 1
    finally:
        if fh is not None:
            fh.close()

    manifest = {"source": str(src), "genomes": len(shown),
                "proteins": sum(shown.values()),
                "counts": dict(sorted(shown.items()))}
    (outdir / "manifest.json").write_text(
        json.dumps(manifest, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: manifest[k] for k in ("genomes", "proteins")}, indent=1))
    big = sorted(shown.items(), key=lambda kv: kv[1], reverse=True)[:3]
    print("mayores:", big)


if __name__ == "__main__":
    main()
