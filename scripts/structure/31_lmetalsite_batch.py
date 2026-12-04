#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Batch LMetalSite reanudable, de baja prioridad y con tope de CPU.

- Procesa las accesiones que aún no tienen predicción, en chunks.
- Si el proceso muere, al relanzarlo retoma desde ``done.tsv`` y los CSV de
  chunk ya escritos.
- Lanza cada chunk con ``nice 19``, ``ionice -c3`` y ``taskset`` a 2 CPUs.
- Un watchdog lee ``/proc/<pid>/stat``: si el chunk supera ``--cpu-cap``
  (150 %), lo pausa con SIGSTOP; lo reanuda cuando baja.

Uso:
    python3 scripts/structure/31_lmetalsite_batch.py --status
    python3 scripts/structure/31_lmetalsite_batch.py --plan
    python3 scripts/structure/31_lmetalsite_batch.py --limit 2 --chunk-size 2
    python3 scripts/structure/31_lmetalsite_batch.py --chunk-size 100 --threads 2
    python3 scripts/structure/31_lmetalsite_batch.py --merge

Salidas:
    .scratch/lmetalsite_all/done.tsv
    .scratch/lmetalsite_all/chunks/chunk_XXXX_predictions.csv
    .scratch/lmetalsite_all/run.log
    data/sigma/structures/lmetalsite_all_predictions.csv   (--merge)

No modifica tablas existentes.
"""
from __future__ import annotations

import argparse
import csv
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_WORK = ROOT / ".scratch" / "lmetalsite_all"
DEFAULT_MASTER = ROOT / "data" / "sigma" / "structures" / "structure_identity.tsv"
DEFAULT_SEEDS = [
    ROOT / "data" / "sigma" / "structures" / "lmetalsite_275_predictions.csv",
    ROOT / "data" / "sigma" / "structures" / "lmetalsite_positional10_predictions.csv",
]
DEFAULT_PYTHON = ROOT / ".scratch" / "venvs" / "lmetalsite" / "bin" / "python"
DEFAULT_PROT = ROOT / ".scratch" / "models" / "Prot-T5-XL-U50"
WRAPPER = ROOT / "scripts" / "structure" / "29_lmetalsite_predict.py"

AA = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
      "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
      "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
      "TYR": "Y", "VAL": "V"}


def log(msg: str, work: Path) -> None:
    stamp = time.strftime("%Y-%m-%dT%H:%M:%S")
    line = f"[{stamp}] {msg}"
    print(line, flush=True)
    with (work / "run.log").open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def pdb_sequence(path: Path, chain: str = "A") -> str:
    residues, order = {}, []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM") or line[12:16].strip() != "CA":
            continue
        if chain and line[21] != chain:
            continue
        key = line[22:26]
        if key not in residues:
            residues[key] = AA.get(line[17:20].strip(), "X")
            order.append(key)
    return "".join(residues[k] for k in order)


def read_master(path: Path) -> list[str]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return sorted({r["accession"] for r in csv.DictReader(fh, delimiter="\t")})


def read_ids(path: Path) -> set[str]:
    if not path.is_file():
        return set()
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh)
        key = "ID" if "ID" in (reader.fieldnames or []) else "accession"
        return {r.get(key, "") for r in reader if r.get(key)}


def read_done(work: Path) -> set[str]:
    path = work / "done.tsv"
    if not path.is_file():
        return set()
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return {r["accession"] for r in csv.DictReader(fh, delimiter="\t")}


def append_done(work: Path, accessions: list[str], chunk: int) -> None:
    path = work / "done.tsv"
    exists = path.is_file()
    with path.open("a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["accession", "chunk", "finished_at"],
                                delimiter="\t")
        if not exists:
            writer.writeheader()
        stamp = time.strftime("%Y-%m-%dT%H:%M:%S")
        for acc in accessions:
            writer.writerow({"accession": acc, "chunk": chunk, "finished_at": stamp})


def chunk_predictions(work: Path) -> dict[int, Path]:
    out = {}
    for path in sorted((work / "chunks").glob("chunk_*_predictions.csv")):
        try:
            out[int(path.stem.split("_")[1])] = path
        except (IndexError, ValueError):
            continue
    return out


def load_existing_ids(work: Path) -> set[str]:
    done = read_done(work)
    for path in chunk_predictions(work).values():
        done |= read_ids(path)
    return done


def write_fasta(accessions: list[str], path: Path,
                pdb_dir: Path) -> tuple[list[str], list[str]]:
    written, missing = [], []
    with path.open("w", encoding="utf-8") as fh:
        for acc in accessions:
            pdb = pdb_dir / f"{acc}.pdb"
            if not pdb.is_file():
                missing.append(acc)
                continue
            seq = pdb_sequence(pdb)
            if len(seq) < 10:
                missing.append(acc)
                continue
            fh.write(f">{acc}\n{seq}\n")
            written.append(acc)
    return written, missing


def _cpu_ticks(pid: int) -> int | None:
    try:
        fields = Path(f"/proc/{pid}/stat").read_text().split()
        return int(fields[13]) + int(fields[14])
    except (FileNotFoundError, IndexError, ValueError):
        return None


def monitor(proc: subprocess.Popen, cap: float, sample: float,
            pause: float) -> None:
    clk = os.sysconf("SC_CLK_TCK")
    last_ticks = None
    last_time = None
    stopped_at = None
    while proc.poll() is None:
        ticks = _cpu_ticks(proc.pid)
        now = time.time()
        if ticks is not None and last_ticks is not None and now > last_time:
            pct = 100.0 * (ticks - last_ticks) / ((now - last_time) * clk)
            if cap > 0 and pct > cap and stopped_at is None:
                try:
                    os.killpg(proc.pid, signal.SIGSTOP)
                    stopped_at = now
                except ProcessLookupError:
                    break
            elif stopped_at is not None and now - stopped_at >= pause:
                try:
                    os.killpg(proc.pid, signal.SIGCONT)
                except ProcessLookupError:
                    break
                stopped_at = None
        last_ticks, last_time = ticks, now
        time.sleep(sample)
    if stopped_at is not None:
        try:
            os.killpg(proc.pid, signal.SIGCONT)
        except ProcessLookupError:
            pass


def run_chunk(accessions: list[str], index: int, args, work: Path,
              log_path: Path) -> bool:
    chunks = work / "chunks"
    chunks.mkdir(parents=True, exist_ok=True)
    fasta = chunks / f"chunk_{index:04d}.fa"
    outdir = chunks / f"chunk_{index:04d}"
    outdir.mkdir(parents=True, exist_ok=True)
    written, missing = write_fasta(accessions, fasta, args.pdb_dir)
    if missing:
        log(f"chunk {index}: sin PDB/secuencia para {missing[:5]}", work)
    if not written:
        return True
    cmd = [
        "nice", "-n", "19", "ionice", "-c", "3", "taskset", "-c", args.cpus,
        str(args.python), str(WRAPPER),
        "--fasta", str(fasta), "--out", str(outdir),
        "--prot-t5", str(args.prot_t5),
        "--threads", str(args.threads),
        "--feat-bs", str(args.feat_bs), "--pred-bs", str(args.pred_bs),
    ]
    env = os.environ.copy()
    for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[var] = str(args.threads)
    with log_path.open("w", encoding="utf-8") as lf:
        lf.write("CMD " + " ".join(cmd) + "\n")
        lf.flush()
        proc = subprocess.Popen(cmd, cwd=ROOT, env=env, stdout=lf,
                                stderr=subprocess.STDOUT,
                                start_new_session=True)
        monitor(proc, args.cpu_cap, args.sample, args.pause)
        code = proc.wait()
    expected = outdir / f"{fasta.stem}_predictions.csv"
    if code != 0 or not expected.is_file():
        log(f"chunk {index}: fallo code={code} pred={expected.is_file()}",
            work)
        return False
    final = chunks / f"chunk_{index:04d}_predictions.csv"
    expected.replace(final)
    ids = sorted(read_ids(final))
    append_done(work, ids, index)
    log(f"chunk {index}: {len(ids)} secuencias OK", work)
    return True


def merge(work: Path, args) -> int:
    rows, seen = [], set()
    paths = [p for p in args.seeds if p.is_file()] + list(
        chunk_predictions(work).values())
    for path in paths:
        with path.open(encoding="utf-8", errors="replace", newline="") as fh:
            for row in csv.DictReader(fh):
                acc = row.get("ID", "")
                if acc and acc not in seen:
                    seen.add(acc)
                    rows.append(row)
    out = args.out / "lmetalsite_all_predictions.csv"
    if rows:
        with out.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
    print(f"merged {len(rows)} secuencias -> {out}")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--master", type=Path, default=DEFAULT_MASTER)
    ap.add_argument("--seeds", type=Path, nargs="*", default=DEFAULT_SEEDS)
    ap.add_argument("--workdir", type=Path, default=DEFAULT_WORK)
    ap.add_argument("--pdb-dir", type=Path,
                    default=ROOT / "data" / "sigma" / "structures" / "pdb")
    ap.add_argument("--python", type=Path, default=DEFAULT_PYTHON)
    ap.add_argument("--prot-t5", type=Path, default=DEFAULT_PROT)
    ap.add_argument("--out", type=Path,
                    default=ROOT / "data" / "sigma" / "structures")
    ap.add_argument("--chunk-size", type=int, default=100)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--feat-bs", type=int, default=1)
    ap.add_argument("--pred-bs", type=int, default=8)
    ap.add_argument("--cpus", default="0,1")
    ap.add_argument("--cpu-cap", type=float, default=150.0)
    ap.add_argument("--sample", type=float, default=5.0)
    ap.add_argument("--pause", type=float, default=10.0)
    ap.add_argument("--retries", type=int, default=2)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--max-chunks", type=int, default=0)
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args(argv)

    args.workdir.mkdir(parents=True, exist_ok=True)
    (args.workdir / "chunks").mkdir(parents=True, exist_ok=True)
    master = read_master(args.master)
    seed_ids = set().union(*[read_ids(p) for p in args.seeds if p.is_file()])
    done = load_existing_ids(args.workdir) | seed_ids
    pending = [a for a in master if a not in done]
    if args.limit:
        pending = pending[:args.limit]
    chunks = [pending[i:i + args.chunk_size]
              for i in range(0, len(pending), args.chunk_size)]

    if args.status:
        print(f"master={len(master)} seeds={len(seed_ids)} done={len(done)} "
              f"pending={len(pending)} chunks={len(chunks)}")
        return 0
    if args.plan:
        print(f"pending={len(pending)} chunk_size={args.chunk_size} "
              f"chunks={len(chunks)} threads={args.threads} "
              f"cpu_cap={args.cpu_cap}% cpus={args.cpus}")
        return 0
    if args.merge:
        return merge(args.workdir, args)

    start_index = max([0] + list(chunk_predictions(args.workdir).keys())) + 1
    log(f"start: master={len(master)} done={len(done)} pending={len(pending)} "
        f"chunks={len(chunks)} threads={args.threads} cap={args.cpu_cap}%",
        args.workdir)
    started = time.time()
    processed = 0
    for offset, group in enumerate(chunks):
        if args.max_chunks and offset >= args.max_chunks:
            break
        index = start_index + offset
        ok = False
        for attempt in range(args.retries + 1):
            ok = run_chunk(group, index, args, args.workdir,
                           args.workdir / "chunks" / f"chunk_{index:04d}.log")
            if ok:
                break
            log(f"chunk {index}: reintento {attempt + 1}/{args.retries}",
                args.workdir)
            time.sleep(30)
        if not ok:
            log(f"chunk {index}: se omite tras reintentos; quedan pendientes",
                args.workdir)
            continue
        processed += len(group)
        elapsed = time.time() - started
        rate = processed / elapsed if elapsed else 0
        remaining = len(pending) - processed
        eta = remaining / rate / 3600 if rate else 0
        log(f"progress: {processed}/{len(pending)} · {rate * 60:.2f} seq/min "
            f"· ETA {eta:.1f} h", args.workdir)
    merge(args.workdir, args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
