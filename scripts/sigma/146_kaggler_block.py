#!/usr/bin/env python3
"""Procesa un bloque nuevo de ESMFold/Kaggler de principio a fin.

Encadena lo que hasta ahora se hacía a mano, en este orden y sin saltos:

1. ``99_ingest_kaggler.py``                     catálogo desde los zips
2. ``102_p2rank_batch.py --missing`` (A/B/C)    pockets de las que faltan
3. LMetalSite local (si hay venv + pesos)       predicción de metales
4. ``129_lmetalsite_map.py``                    metales -> pockets
5. cadena v3 (105 -> 108 -> 109 -> 117 -> 126 -> 134) y promoción

Es idempotente: cada paso mira qué falta antes de repetir trabajo. Los pasos
caros (P2Rank, LMetalSite) se pueden omitir con ``--skip-p2rank`` y
``--skip-metal``; ``--dry-run`` sólo cuenta y no ejecuta nada.

Uso:
    python scripts/sigma/146_kaggler_block.py --dry-run
    python scripts/sigma/146_kaggler_block.py
    python scripts/sigma/146_kaggler_block.py --skip-metal --skip-v3

Salida:
    data/sigma/structures/kaggler_block_report.json
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
STRUCT = DATA / "sigma" / "structures"
PY = ROOT / ".venv" / "bin" / "python"
LS_PY = ROOT / ".scratch" / "venvs" / "lmetalsite" / "bin" / "python"
LS_SCRIPT = ROOT / "scripts" / "structure" / "29_lmetalsite_predict.py"
LS_WEIGHTS = ROOT / ".scratch" / "models" / "Prot-T5-XL-U50"
MASTER_PRED = STRUCT / "lmetalsite_all_predictions.csv"
CATALOG = STRUCT / "kaggler_catalog.tsv"
WORK = ROOT / ".scratch" / "block_work"

#: Columnas que la cadena v3 necesita de las capas externas (no se regeneran).
LAYER_FILES = ("pocket_metal_curated.tsv", "pocket_metal_predictions_by_pocket.tsv",
               "pocket_allosteric_prior.tsv", "pocket_allosteric_allopred.tsv",
               "allosteric_consensus.tsv", "structure_identity.tsv")
#: Artefactos que se promocionan al directorio canónico tras la cadena.
PROMOTE = ("pocket_candidates.tsv", "pocket_candidates_enriched.tsv",
           "pocket_candidates_enriched_summary.json",
           "pocket_candidates_enriched_report.md",
           "pocket_catalytic_cross.tsv", "pocket_catalytic_candidates.tsv",
           "pocket_catalytic_cross_summary.json",
           "pocket_catalytic_cross_report.md", "pocket_local_plddt.tsv",
           "pocket_multievidence.tsv", "pocket_multievidence_v3.tsv",
           "pocket_multievidence_v3_summary.json", "metal_candidates_v3.tsv")
VERSION = "1.0.0"


def log(msg: str) -> None:
    print(f"[146] {msg}", flush=True)


def run(cmd: list) -> None:
    log("+ " + " ".join(str(c) for c in cmd))
    subprocess.run([str(c) for c in cmd], check=True)


def read_catalog(path: Path = CATALOG) -> list[dict]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_ids(path: Path) -> set[str]:
    """IDs con predicción LMetalSite ya hecha."""
    if not path.is_file():
        return set()
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        return {row.get("ID", "") for row in csv.DictReader(fh)} - {""}


def p2rank_missing(struct_dir: Path, accessions: list[str]) -> list[str]:
    """Accesiones del catálogo sin ``*_predictions.csv`` de P2Rank."""
    out = []
    for acc in accessions:
        if not (struct_dir / "p2rank" / acc / f"{acc}.pdb_predictions.csv").is_file():
            out.append(acc)
    return out


def proteome_path(data_root: Path, genome: str) -> Path | None:
    for cand in (data_root / "annotations_ab_initio" / genome / "proteins.faa",
                 data_root / "regulation" / genome / "proteins.faa"):
        if cand.is_file():
            return cand
    return None


def build_fasta(rows: list[dict], data_root: Path, out: Path) -> tuple[int, list[str]]:
    """FASTA con la secuencia del proteoma deducido de cada accesión.

    El ``*`` final del ORF se quita: LMetalSite espera la proteína sin parada.
    """
    cache: dict[Path, dict[str, str]] = {}
    written, missing = [], []
    for row in rows:
        genome, pid = row["genome"], row["protein_id"]
        path = proteome_path(data_root, genome)
        if path is None:
            missing.append(row["accession"])
            continue
        if path not in cache:
            seqs: dict[str, str] = {}
            key, chunks = None, []
            with path.open("r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    line = line.rstrip()
                    if line.startswith(">"):
                        if key is not None:
                            seqs[key] = "".join(chunks)
                        key, chunks = line[1:].split()[0], []
                    elif line:
                        chunks.append(line)
            if key is not None:
                seqs[key] = "".join(chunks)
            cache[path] = seqs
        seq = cache[path].get(pid, "")
        if not seq:
            missing.append(row["accession"])
            continue
        written.append(f">{row['accession']}\n{seq.replace('*', '')}\n")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("".join(written), encoding="utf-8")
    return len(written), missing


def merge_predictions(master: Path, new: Path) -> int:
    """Añade al maestro las predicciones nuevas (por ``ID``), sin duplicar."""
    if not new.is_file():
        return 0
    with master.open(newline="", encoding="utf-8", errors="replace") as fh:
        old = list(csv.DictReader(fh))
    with new.open(newline="", encoding="utf-8", errors="replace") as fh:
        fresh = list(csv.DictReader(fh))
    if not old:
        return 0
    cols, ids = list(old[0]), {r.get("ID") for r in old}
    add = [r for r in fresh if r.get("ID") not in ids]
    if not add:
        return 0
    with master.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols)
        writer.writeheader()
        writer.writerows(old + add)
    return len(add)


def union_pockets(struct_dir: Path, out: Path) -> int:
    """Concatena los pockets de los tres tiers en un solo fichero."""
    rows, cols = [], None
    for tier in "abc":
        path = struct_dir / f"p2rank_tier_{tier}" / "pockets.tsv"
        if not path.is_file():
            continue
        with path.open(newline="", encoding="utf-8", errors="replace") as fh:
            part = list(csv.DictReader(fh, delimiter="\t"))
        cols = cols or list(part[0]) if part else cols
        rows += part
    if not rows:
        return 0
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def extend_cross(base_cross: Path, struct_dir: Path, out: Path) -> int:
    """Añade al cruce catalítico los pockets que aún no están en él."""
    if not base_cross.is_file():
        return 0
    with base_cross.open(newline="", encoding="utf-8", errors="replace") as fh:
        base = list(csv.DictReader(fh, delimiter="\t"))
    cols = list(base[0]) if base else []
    seen = {r.get("accession") for r in base}
    extra = []
    for tier in "abc":
        path = struct_dir / f"p2rank_tier_{tier}" / "pockets.tsv"
        if not path.is_file():
            continue
        with path.open(newline="", encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("accession") in seen or not row.get("residue_ids"):
                    continue
                extra.append({"accession": row["accession"], "tier": row.get("tier", ""),
                              "pocket_rank": row.get("pocket_rank", ""),
                              "score": row.get("score", ""),
                              "residues": row["residue_ids"]})
    with out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                               extrasaction="ignore")
        writer.writeheader()
        writer.writerows(base + extra)
    return len(base) + len(extra)


def pending_targets(data_root: Path, struct_dir: Path, out: Path | None = None) -> list[dict]:
    """Dianas desconocidas sin estructura: ni Kaggler ni AFDB.

    Sirve para pedir el siguiente lote de plegado sabiendo qué falta y cuánto
    mide: las que quedan son sistemáticamente las largas.
    """
    tpath = data_root / "metabolism" / "targets" / "UNCHAR_UNIQUE_3931.tsv"
    if not tpath.is_file():
        return []
    with tpath.open(newline="", encoding="utf-8", errors="replace") as fh:
        targets = list(csv.DictReader(fh, delimiter="\t"))
    kag = {r["accession"] for r in read_catalog(struct_dir / "kaggler_catalog.tsv")}
    af = {t["uniprot"] for t in targets
          if t.get("pdb") and Path(t["pdb"]).exists()}
    miss = [t for t in targets
            if t["uniprot"] not in kag and t["uniprot"] not in af]
    cache: dict[str, dict[str, str]] = {}
    rows = []
    for t in miss:
        genome = t["genome"]
        if genome not in cache:
            path = proteome_path(data_root, genome)
            seqs: dict[str, str] = {}
            if path is not None:
                key, chunks = None, []
                with path.open("r", encoding="utf-8", errors="replace") as fh:
                    for line in fh:
                        line = line.rstrip()
                        if line.startswith(">"):
                            if key is not None:
                                seqs[key] = "".join(chunks)
                            key, chunks = line[1:].split()[0], []
                        elif line:
                            chunks.append(line)
                if key is not None:
                    seqs[key] = "".join(chunks)
            cache[genome] = seqs
        seq = cache[genome].get(t["protein_id"], "").rstrip("*")
        rows.append({"uniprot": t["uniprot"], "genome": genome,
                     "protein_id": t["protein_id"], "length": len(seq),
                     "description": t.get("description", "")})
    rows.sort(key=lambda r: -r["length"])
    if out is not None and rows:
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=["uniprot", "genome", "protein_id",
                                                   "length", "description"],
                                   delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
    return rows


def counts(path: Path, key: str = "accession") -> tuple[int, int]:
    if not path.is_file():
        return 0, 0
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return len(rows), len({r.get(key, "") for r in rows} - {""})


def v3_chain(work: Path, struct_dir: Path, jobs: int, dry: bool) -> dict:
    """Rehace la cadena v3 en un directorio de trabajo y la promociona."""
    work.mkdir(parents=True, exist_ok=True)
    pockets = work / "pockets_all.tsv"
    n_pockets = union_pockets(struct_dir, pockets)
    log(f"union de pockets: {n_pockets}")
    steps = [
        [PY, ROOT / "scripts/sigma/105_build_pocket_dictionary.py",
         "--pockets", pockets, "--out", work],
        [PY, ROOT / "scripts/sigma/108_local_plddt.py",
         "--pockets", pockets, "--out", work],
        [PY, ROOT / "scripts/sigma/109_join_local_plddt.py",
         "--pockets", work / "pocket_candidates.tsv",
         "--plddt", work / "pocket_local_plddt.tsv", "--out", work],
        [PY, ROOT / "scripts/sigma/117_pocket_catalytic_cross.py",
         "--pockets", work / "pocket_candidates_enriched.tsv",
         "--enzymm", struct_dir / "pocket_enzymm" / "enzymm.tsv", "--out", work],
    ]
    for cmd in steps:
        if not dry:
            run(cmd)
    for name in LAYER_FILES:
        src = struct_dir / name
        if src.is_file():
            (work / name).write_bytes(src.read_bytes())
    ls = struct_dir / "pocket_lmetalsite_all.tsv"
    if ls.is_file():
        (work / "pocket_lmetalsite.tsv").write_bytes(ls.read_bytes())
    if not dry:
        run([PY, ROOT / "scripts/sigma/126_pocket_multievidence.py",
             "--structures", work, "--out", work])
        run([PY, ROOT / "scripts/sigma/134_pocket_metal_v3.py",
             "--mv", work / "pocket_multievidence.tsv",
             "--cross", work / "pocket_catalytic_cross.tsv",
             "--plddt", work / "pocket_local_plddt.tsv",
             "--curated", work / "pocket_metal_curated.tsv",
             "--out", work, "--docs", work])
    backup = ROOT / ".scratch" / f"backup_v3_{time.strftime('%Y%m%d_%H%M%S')}"
    if not dry:
        backup.mkdir(parents=True, exist_ok=True)
        for name in PROMOTE:
            src = struct_dir / name
            if src.is_file():
                (backup / name).write_bytes(src.read_bytes())
            new = work / name
            if new.is_file():
                (struct_dir / name).write_bytes(new.read_bytes())
        doc = work / "POCKET_CANDIDATES_V3.md"
        if doc.is_file():
            (ROOT / "docs" / "POCKET_CANDIDATES_V3.md").write_bytes(doc.read_bytes())
    rows, accs = counts(work / "metal_candidates_v3.tsv")
    return {"pockets": n_pockets, "candidates": rows, "candidate_accessions": accs,
            "backup": str(backup)}


def metal_step(rows: list[dict], data_root: Path, work: Path, accessions: list[str],
               jobs: int, dry: bool, max_n: int = 0) -> dict:
    """LMetalSite sólo para las accesiones que aún no tienen predicción.

    Se ordenan por bloque de más nuevo a más viejo: con ``max_n`` se atiende
    primero lo recién llegado y el resto queda para la siguiente pasada.
    """
    have = read_ids(MASTER_PRED)
    todo = [r for r in rows if r["accession"] in set(accessions) and r["accession"] not in have]
    todo.sort(key=lambda r: r.get("block", ""), reverse=True)
    if max_n:
        todo = todo[:max_n]
    if not todo:
        return {"ran": False, "pending": 0, "added": 0}
    fa = work / "pending.fa"
    n, missing = build_fasta(todo, data_root, fa)
    log(f"LMetalSite: {n} secuencias pendientes ({len(missing)} sin proteoma)")
    if dry or n == 0:
        return {"ran": False, "pending": n, "added": 0, "missing": len(missing)}
    if not (LS_PY.is_file() and LS_SCRIPT.is_file() and LS_WEIGHTS.is_dir()):
        log("LMetalSite no disponible (venv/pesos): se omite el paso de metales")
        return {"ran": False, "pending": n, "added": 0, "skipped": True}
    out_dir = work / "lmetalsite_out"
    run(["nice", "-n", "10", LS_PY, LS_SCRIPT, "--fasta", fa, "--out", out_dir,
         "--threads", str(max(1, jobs))])
    added = merge_predictions(MASTER_PRED, out_dir / "pending_predictions.csv")
    return {"ran": True, "pending": n, "added": added, "missing": len(missing)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true", help="sólo cuenta, no ejecuta")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--skip-p2rank", action="store_true")
    ap.add_argument("--skip-metal", action="store_true")
    ap.add_argument("--skip-v3", action="store_true")
    ap.add_argument("--list-pending", action="store_true",
                    help="sólo lista las dianas sin estructura y sale")
    ap.add_argument("--metal-max", type=int, default=0,
                    help="máximo de secuencias nuevas a plegar con LMetalSite "
                         "(0 = todas las pendientes; se atienden las más recientes)")
    ap.add_argument("--data-root", type=Path, default=DATA)
    ap.add_argument("--structures", type=Path, default=STRUCT)
    ap.add_argument("--work", type=Path, default=WORK)
    args = ap.parse_args(argv)
    t0 = time.time()
    if args.list_pending:
        rows = pending_targets(args.data_root, args.structures,
                               args.structures / "kaggler_pending_targets.tsv")
        lens = [r["length"] for r in rows if r["length"]]
        print(json.dumps({"pending": len(rows), "genomes": len({r["genome"] for r in rows}),
                          "median_length": sorted(lens)[len(lens) // 2] if lens else 0,
                          "out": str(args.structures / "kaggler_pending_targets.tsv")},
                         indent=1, ensure_ascii=False))
        return 0
    report: dict = {"version": VERSION, "dry_run": args.dry_run}
    before = json.loads((args.structures / "kaggler_summary.json").read_text()) \
        if (args.structures / "kaggler_summary.json").is_file() else {}

    # 1. ingesta -----------------------------------------------------------
    if not args.dry_run:
        run([PY, ROOT / "scripts/sigma/99_ingest_kaggler.py"])
    rows = read_catalog(args.structures / "kaggler_catalog.tsv")
    after = json.loads((args.structures / "kaggler_summary.json").read_text()) \
        if (args.structures / "kaggler_summary.json").is_file() else {}
    report["catalog_before"] = before
    report["catalog_after"] = after
    accs = [r["accession"] for r in rows]
    log(f"catálogo: {len(accs)} estructuras")

    # 2. P2Rank ------------------------------------------------------------
    pend = p2rank_missing(args.structures, accs)
    report["p2rank_pending"] = len(pend)
    if pend and not args.skip_p2rank and not args.dry_run:
        for tier in "ABC":
            run([PY, ROOT / "scripts/sigma/102_p2rank_batch.py", "--tier", tier,
                 "--jobs", str(args.jobs), "--missing"])
    elif pend:
        log(f"P2Rank pendiente: {len(pend)} estructuras")

    # 3-4. metales + mapeo -------------------------------------------------
    if not args.skip_metal:
        # Se mira TODO el catálogo, no sólo lo pendiente de P2Rank: puede haber
        # estructuras con pockets ya hechos y sin predicción de metales.
        report["metal"] = metal_step(rows, args.data_root, args.work, accs,
                                     args.jobs, args.dry_run, args.metal_max)
    n_cross = extend_cross(args.structures / "pocket_catalytic_cross.tsv",
                           args.structures, args.structures / "pocket_cross_ext.tsv")
    report["cross_ext_pockets"] = n_cross
    if not args.dry_run and (args.structures / "pocket_cross_ext.tsv").is_file():
        run([PY, ROOT / "scripts/sigma/129_lmetalsite_map.py",
             "--predictions", MASTER_PRED,
             "--cross", args.structures / "pocket_cross_ext.tsv",
             "--out", args.structures, "--prefix", "lmetalsite_all"])

    # 5. cadena v3 ---------------------------------------------------------
    if not args.skip_v3:
        report["v3"] = v3_chain(args.work, args.structures, args.jobs, args.dry_run)
    report["seconds"] = round(time.time() - t0, 1)
    out = args.structures / "kaggler_block_report.json"
    if not args.dry_run:
        out.write_text(json.dumps(report, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(report, indent=1, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
