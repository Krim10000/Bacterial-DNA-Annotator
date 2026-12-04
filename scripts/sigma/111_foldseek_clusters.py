#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Clustering estructural y búsqueda de templates PDB/AlphaFold con Foldseek.

Agrupa estructuras Kaggler/ESMFold por fold (no por secuencia) y, opcionalmente,
busca templates estructurales en una base Foldseek local. **No asigna función**:
solo produce clusters y hits estructurales para revisión posterior.

Uso:
    # Muestra pequeña (recomendado para validar la instalación)
    python scripts/sigma/111_foldseek_clusters.py --limit 15 --threads 2 \
        --out data/sigma/foldseek_clusters/sample_15

    # Sin templates (más rápido)
    python scripts/sigma/111_foldseek_clusters.py --limit 20 --skip-templates

    # Corrida completa (2.223 estructuras; puede tardar horas)
    python scripts/sigma/111_foldseek_clusters.py --threads 2 \
        --out data/sigma/foldseek_clusters/full

Salidas en ``--out``:
    clusters.tsv   accession, cluster, representative, cluster_size,
                   tm_score, lddt, fident, alnlen, prob
    templates.tsv  query, target, prob, fident, alnlen, evalue, bits
    summary.json   parámetros, tiempos, conteos y límites
    foldseek.log   comandos y stderr de Foldseek

Recursos: todos los comandos pesados se ejecutan con ``nice -n 19``, 2 threads
por defecto, sin GPU. No lanza procesos en background.

``--selftest`` valida la lógica pura (asignación de clusters, parseo y comandos)
sin requerir Foldseek.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

VERSION = "1.0.0"
NICE = ["nice", "-n", "19"]

DEFAULT_STRUCTURES = ROOT / "data" / "sigma" / "structures" / "pdb"
DEFAULT_CATALOG = ROOT / "data" / "sigma" / "structures" / "kaggler_catalog.tsv"
DEFAULT_OUT = ROOT / "data" / "sigma" / "foldseek_clusters"
DEFAULT_TEMPLATE_DB = ROOT / "data" / "db" / "foldseek_swissprot"

CLUSTER_COLS = ["accession", "cluster", "representative", "cluster_size",
                "tm_score", "lddt", "fident", "alnlen", "prob"]
TEMPLATE_COLS = ["query", "target", "prob", "fident", "alnlen", "evalue", "bits"]
SCORE_COLS = ("tm_score", "lddt", "fident", "alnlen", "prob")
# El representante asignado debe estar entre los primeros hits; no hace falta
# recuperar 1000 hits por miembro para puntuar contra su propio cluster.
MEMBER_SCORE_MAX_SEQS = 20


# ---------------------------------------------------------------------------
# Utilidades de TSV / números
# ---------------------------------------------------------------------------

def _read_rows(path: Path) -> list[list[str]]:
    """Lee un TSV sin encabezado como listas de columnas."""
    rows: list[list[str]] = []
    if not path.exists():
        return rows
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line:
                continue
            rows.append(line.split("\t"))
    return rows


def _read_dicts(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _write_tsv(path: Path, cols: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            vals = [str(row.get(c, "")).replace("\t", " ").replace("\n", " ")
                    for c in cols]
            fh.write("\t".join(vals) + "\n")


def _f(value: Any, default: float = math.inf) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _ca_count(path: Path) -> int:
    """Cuenta CAs de un PDB; sirve para descartar estructuras vacías."""
    n = 0
    try:
        with path.open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith(("ATOM  ", "HETATM")) and line[12:16].strip() == "CA":
                    n += 1
    except OSError:
        return 0
    return n


# ---------------------------------------------------------------------------
# Comandos Foldseek (siempre con nice -n 19)
# ---------------------------------------------------------------------------

def fs_cmd(exe: str, args: list[str]) -> list[str]:
    """Prefija cualquier comando Foldseek con ``nice -n 19``."""
    return [*NICE, exe, *[str(a) for a in args]]


def cluster_args(db: Path, cluster_db: Path, tmp: Path, *, threads: int,
                 coverage: float, cov_mode: int, min_seq_id: float,
                 cluster_mode: int, sensitivity: float, alignment_type: int,
                 max_seqs: int) -> list[str]:
    """Argumentos de ``foldseek cluster`` (función pura, testeable)."""
    return [
        "cluster", str(db), str(cluster_db), str(tmp),
        "--threads", str(threads),
        "-c", f"{coverage:g}",
        "--cov-mode", str(cov_mode),
        "--min-seq-id", f"{min_seq_id:g}",
        "--cluster-mode", str(cluster_mode),
        "-s", f"{sensitivity:g}",
        "--alignment-type", str(alignment_type),
        "--max-seqs", str(max_seqs),
        "-v", "1",
    ]


def _run(cmd: list[str], log_path: Path, timeout: int = 0) -> float:
    """Ejecuta un comando en foreground, lo registra y devuelve segundos."""
    started = time.monotonic()
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a", encoding="utf-8") as fh:
        fh.write(f"$ {shlex.join(cmd)}\n")
    try:
        res = subprocess.run(cmd, capture_output=True, text=True,
                             timeout=timeout or None)
    except subprocess.TimeoutExpired as exc:
        elapsed = time.monotonic() - started
        with log_path.open("a", encoding="utf-8") as fh:
            fh.write(f"[timeout tras {elapsed:.1f}s]\n")
        raise RuntimeError(f"timeout tras {elapsed:.0f}s: {shlex.join(cmd[:4])}") from exc
    elapsed = time.monotonic() - started
    out = ((res.stdout or "") + (res.stderr or "")).strip()
    with log_path.open("a", encoding="utf-8") as fh:
        if out:
            fh.write(out[-4000:] + "\n")
        fh.write(f"[rc={res.returncode} {elapsed:.2f}s]\n")
    if res.returncode != 0:
        tail = out[-800:] or "(sin salida)"
        raise RuntimeError(f"Foldseek falló ({res.returncode}):\n{tail}")
    return elapsed


def foldseek_version(exe: str, log_path: Path) -> str:
    try:
        res = subprocess.run([*NICE, exe, "version"], capture_output=True,
                             text=True, timeout=30)
        return (res.stdout or res.stderr or "").strip().splitlines()[0]
    except (OSError, subprocess.SubprocessError, IndexError):
        return "unknown"


# ---------------------------------------------------------------------------
# Descubrimiento de estructuras (PDBs extraídos + zips vía StructureStore)
# ---------------------------------------------------------------------------

def select_inputs(structures_dir: Path, catalog: Path | None, *, limit: int,
                  staging_dir: Path, offset: int = 0
                  ) -> tuple[list[dict[str, Any]], list[list[str]], int]:
    """Selecciona hasta ``limit`` accesiones y materializa PDBs faltantes.

    Prioriza ``data/sigma/structures/pdb/*.pdb``. Si ``catalog`` está presente,
    las accesiones del catálogo que aún no fueron extraídas se leen del zip con
    ``StructureStore`` y se escriben en ``staging_dir`` (no muta ``data/``).

    Devuelve ``(seleccionadas, omitidas, n_disponibles)``; cada seleccionada es
    ``{"accession", "path", "n_ca", "origin"}``.
    """
    existing = {p.stem: p for p in sorted(structures_dir.glob("*.pdb"))
                if p.is_file()}
    catalog_rows = _read_dicts(catalog) if catalog and catalog.exists() else []
    catalog_accs = {r.get("accession", "").strip() for r in catalog_rows}
    catalog_accs.discard("")
    available = sorted(set(existing) | catalog_accs)
    n_available = len(available)
    if offset and offset > 0:
        available = available[offset:]
    if limit and limit > 0:
        available = available[:limit]

    store = None
    missing = [a for a in available if a not in existing]
    if missing:
        try:
            from scripts.sigma.structure_store import StructureStore
            store = StructureStore(catalog=catalog, cache_dir=structures_dir)
        except (ImportError, OSError) as exc:
            print(f"aviso: no se pudo abrir StructureStore ({exc}); "
                  f"se usan solo PDBs extraídos", file=sys.stderr)
            store = None

    selected: list[dict[str, Any]] = []
    skipped: list[list[str]] = []
    staging_dir.mkdir(parents=True, exist_ok=True)
    for acc in available:
        path = existing.get(acc)
        origin = "extracted"
        if path is None:
            if store is None:
                skipped.append([acc, "sin_store_para_leer_zip"])
                continue
            text = store.read_pdb(acc)
            if not text:
                skipped.append([acc, "sin_pdb_en_zip"])
                continue
            path = staging_dir / f"{acc}.pdb"
            path.write_text(text, encoding="utf-8")
            origin = "zip"
        n_ca = _ca_count(path)
        if n_ca < 3:
            skipped.append([acc, f"pocos_CA:{n_ca}"])
            continue
        selected.append({"accession": acc, "path": path, "n_ca": n_ca,
                         "origin": origin})
    return selected, skipped, n_available


def stage_inputs(selected: list[dict[str, Any]], input_dir: Path) -> None:
    """Enlaza/copia los PDBs seleccionados a un directorio plano para createdb."""
    input_dir.mkdir(parents=True, exist_ok=True)
    for item in selected:
        src = Path(item["path"])
        dst = input_dir / f"{item['accession']}.pdb"
        if dst.exists():
            continue
        try:
            os.link(src, dst)
        except OSError:
            shutil.copy2(src, dst)


# ---------------------------------------------------------------------------
# Parseo y construcción de resultados
# ---------------------------------------------------------------------------

def parse_members(path: Path) -> list[tuple[str, str]]:
    """Lee la salida de ``foldseek createtsv``: ``representante\\tmiembro``."""
    members: list[tuple[str, str]] = []
    for parts in _read_rows(path):
        if len(parts) < 2:
            continue
        rep, member = parts[0].strip(), parts[1].strip()
        if not rep or not member or rep.lower() == "representative":
            continue
        members.append((rep, member))
    return members


def assign_clusters(members: list[tuple[str, str]]) -> list[dict[str, Any]]:
    """Asigna IDs ``C0001...`` por tamaño (mayor primero) y accesión.

    Un miembro repetido se conserva una sola vez (primer cluster encontrado).
    """
    groups: dict[str, list[str]] = {}
    seen_members: dict[str, str] = {}
    for rep, member in members:
        groups.setdefault(rep, [])
        if member in seen_members and seen_members[member] != rep:
            continue
        seen_members[member] = rep
        if member not in groups[rep]:
            groups[rep].append(member)
    order = sorted(groups, key=lambda rep: (-len(groups[rep]), rep))
    rows: list[dict[str, Any]] = []
    for idx, rep in enumerate(order, 1):
        cluster_id = f"C{idx:04d}"
        for member in sorted(groups[rep]):
            rows.append({"accession": member, "cluster": cluster_id,
                         "representative": rep,
                         "cluster_size": len(groups[rep])})
    return rows


def parse_scores(path: Path) -> dict[tuple[str, str], dict[str, str]]:
    """Lee convertalis (query,target,prob,fident,alnlen,alntmscore,lddt)."""
    best: dict[tuple[str, str], dict[str, str]] = {}
    for parts in _read_rows(path):
        if len(parts) < 7 or parts[0].lower() == "query":
            continue
        row = {"query": parts[0], "target": parts[1], "prob": parts[2],
               "fident": parts[3], "alnlen": parts[4],
               "tm_score": parts[5], "lddt": parts[6]}
        key = (row["query"], row["target"])
        if key not in best or (
                _f(row["tm_score"], -1.0), _f(row["prob"], -1.0)) > (
                _f(best[key]["tm_score"], -1.0), _f(best[key]["prob"], -1.0)):
            best[key] = row
    return best


def build_cluster_rows(members: list[tuple[str, str]],
                       scores: dict[tuple[str, str], dict[str, str]]
                       ) -> list[dict[str, Any]]:
    rows = assign_clusters(members)
    for row in rows:
        score = scores.get((row["accession"], row["representative"]), {})
        for col in SCORE_COLS:
            row[col] = score.get(col, "")
    return rows


def parse_templates(path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for parts in _read_rows(path):
        if len(parts) < 7 or parts[0].lower() == "query":
            continue
        rows.append({"query": parts[0], "target": parts[1], "prob": parts[2],
                     "fident": parts[3], "alnlen": parts[4],
                     "evalue": parts[5], "bits": parts[6]})
    rows.sort(key=lambda r: (r["query"], _f(r["evalue"]), -_f(r["bits"], 0.0)))
    return rows


# ---------------------------------------------------------------------------
# Pipeline
# ---------------------------------------------------------------------------

def _singleton_scores(selected: list[dict[str, Any]]
                      ) -> dict[tuple[str, str], dict[str, str]]:
    """Autoscores exactos cuando no hay ningún cluster con >1 miembro."""
    return {(item["accession"], item["accession"]):
            {"tm_score": "1.0", "lddt": "1.0", "fident": "1.0",
             "prob": "1.0", "alnlen": str(item["n_ca"])}
            for item in selected}


def build(args: argparse.Namespace) -> dict[str, Any]:
    t0 = time.monotonic()
    timings: dict[str, float] = {}
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    log_path = out / "foldseek.log"
    for stale in ("clusters.tsv", "templates.tsv", "summary.json"):
        (out / stale).unlink(missing_ok=True)
    log_path.write_text(
        f"# foldseek clusters v{VERSION} · "
        f"{datetime.now(timezone.utc).isoformat()}\n", encoding="utf-8")

    exe = shutil.which("foldseek")
    if exe is None:
        raise RuntimeError("foldseek no está en PATH")
    if shutil.which("nice") is None:
        raise RuntimeError("nice no está disponible; se exige nice -n 19")
    version = foldseek_version(exe, log_path)

    work_root = Path(args.work_dir) if args.work_dir else out
    work_root.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="foldseek_work_", dir=work_root))
    try:
        input_dir = work / "inputs"
        catalog = (None if args.no_catalog
                   else (Path(args.catalog) if args.catalog else None))
        selected, skipped, n_available = select_inputs(
            Path(args.structures), catalog,
            limit=max(args.limit, 0), staging_dir=input_dir,
            offset=max(args.offset, 0))
        if not selected:
            raise RuntimeError("no hay estructuras PDB válidas para procesar")
        stage_inputs(selected, input_dir)

        db = work / "query_db"
        timings["createdb"] = _run(fs_cmd(exe, [
            "createdb", str(input_dir), str(db),
            "--threads", str(args.threads), "-v", "1"]),
            log_path, args.timeout)

        cluster_db = work / "clusters_db"
        timings["cluster"] = _run(fs_cmd(exe, cluster_args(
            db, cluster_db, work / "tmp_cluster",
            threads=args.threads, coverage=args.coverage,
            cov_mode=args.cov_mode, min_seq_id=args.min_seq_id,
            cluster_mode=args.cluster_mode, sensitivity=args.sensitivity,
            alignment_type=args.alignment_type, max_seqs=args.max_seqs)),
            log_path, args.timeout)

        members_tsv = work / "members.tsv"
        timings["createtsv"] = _run(fs_cmd(exe, [
            "createtsv", str(db), str(db), str(cluster_db), str(members_tsv),
            "-v", "1"]), log_path, args.timeout)
        members = parse_members(members_tsv)
        if not members:
            raise RuntimeError("Foldseek no devolvió miembros de cluster")

        cluster_rows = assign_clusters(members)
        multi = any(int(r["cluster_size"]) > 1 for r in cluster_rows)
        scores: dict[tuple[str, str], dict[str, str]] = {}
        scoring_status = "singleton_self"
        if multi:
            scoring_status = "ok"
            try:
                reps_db = work / "reps_db"
                timings["reps"] = _run(fs_cmd(exe, [
                    "createsubdb", str(cluster_db), str(db), str(reps_db),
                    "-v", "1"]), log_path, args.timeout)
                scores_db = work / "scores_db"
                timings["member_search"] = _run(fs_cmd(exe, [
                    "search", str(db), str(reps_db), str(scores_db),
                    str(work / "tmp_scores"), "--threads", str(args.threads),
                    "--max-seqs", str(MEMBER_SCORE_MAX_SEQS), "-a", "-v", "1"]),
                    log_path, args.timeout)
                scores_tsv = work / "scores.tsv"
                timings["member_convert"] = _run(fs_cmd(exe, [
                    "convertalis", str(db), str(reps_db), str(scores_db),
                    str(scores_tsv), "--threads", str(args.threads),
                    "--format-output",
                    "query,target,prob,fident,alnlen,alntmscore,lddt", "-v", "1"]),
                    log_path, args.timeout)
                scores = parse_scores(scores_tsv)
            except RuntimeError as exc:
                scoring_status = f"error: {exc}"
                print(f"aviso: no se pudieron puntuar los miembros ({exc}); "
                      f"las columnas de score quedarán vacías", file=sys.stderr)
        else:
            scores = _singleton_scores(selected)
            timings["member_search"] = 0.0
            timings["member_convert"] = 0.0
            timings["reps"] = 0.0

        cluster_rows = build_cluster_rows(members, scores)

        templates: list[dict[str, str]] = []
        templates_status = "skipped"
        template_db = Path(args.template_db) if args.template_db else None
        if not args.skip_templates:
            if template_db is None or not template_db.exists():
                templates_status = "missing_db"
                print(f"aviso: no existe la base de templates {template_db}; "
                      f"templates.tsv quedará vacío", file=sys.stderr)
            else:
                templates_status = "ok"
                tpl_db = work / "templates_db"
                try:
                    timings["template_search"] = _run(fs_cmd(exe, [
                        "search", str(db), str(template_db), str(tpl_db),
                        str(work / "tmp_templates"), "--threads",
                        str(args.threads), "--max-seqs", str(args.max_templates),
                        "-e", f"{args.evalue:g}",
                        "--alignment-type", str(args.alignment_type),
                        "-a", "-v", "1"]), log_path, args.timeout)
                    tpl_tsv = work / "templates_raw.tsv"
                    timings["template_convert"] = _run(fs_cmd(exe, [
                        "convertalis", str(db), str(template_db), str(tpl_db),
                        str(tpl_tsv), "--threads", str(args.threads),
                        "--format-output",
                        "query,target,prob,fident,alnlen,evalue,bits", "-v", "1"]),
                        log_path, args.timeout)
                    templates = parse_templates(tpl_tsv)
                except RuntimeError as exc:
                    templates_status = f"error: {exc}"
                    templates = []
                    print(f"aviso: falló la búsqueda de templates ({exc}); "
                          f"templates.tsv quedará vacío", file=sys.stderr)

        clusters_tsv = out / "clusters.tsv"
        templates_tsv = out / "templates.tsv"
        _write_tsv(clusters_tsv, CLUSTER_COLS, cluster_rows)
        _write_tsv(templates_tsv, TEMPLATE_COLS, templates)

        sizes = {}
        for row in cluster_rows:
            sizes.setdefault(row["cluster"], int(row["cluster_size"]))
        n_singletons = sum(1 for v in sizes.values() if v == 1)
        timings["total"] = time.monotonic() - t0
        return {
            "version": VERSION,
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "status": "ok",
            "inputs": {
                "structures_dir": str(args.structures),
                "catalog": ("" if args.no_catalog
                            else (str(args.catalog) if args.catalog else "")),
                "include_catalog": not args.no_catalog,
                "n_available": n_available,
                "n_selected": len(selected),
                "offset": args.offset,
                "n_skipped": len(skipped),
                "n_from_zip": sum(1 for s in selected if s["origin"] == "zip"),
                "skipped_examples": skipped[:10],
            },
            "parameters": {
                "limit": args.limit,
                "offset": args.offset,
                "coverage": args.coverage,
                "cov_mode": args.cov_mode,
                "min_seq_id": args.min_seq_id,
                "cluster_mode": args.cluster_mode,
                "sensitivity": args.sensitivity,
                "alignment_type": args.alignment_type,
                "max_seqs": args.max_seqs,
                "max_templates": args.max_templates,
                "evalue": args.evalue,
                "template_db": str(template_db) if template_db else "",
                "templates_status": templates_status,
                "scoring_status": scoring_status,
                "skip_templates": bool(args.skip_templates),
            },
            "resources": {"threads": args.threads, "nice": 19, "gpu": False},
            "foldseek": {"path": exe, "version": version},
            "timings_seconds": {k: round(v, 2) for k, v in timings.items()},
            "outputs": {
                "clusters_tsv": str(clusters_tsv),
                "templates_tsv": str(templates_tsv),
                "n_clusters": len(sizes),
                "n_singletons": n_singletons,
                "n_multi": len(sizes) - n_singletons,
                "largest_cluster": max(sizes.values()) if sizes else 0,
                "n_cluster_rows": len(cluster_rows),
                "n_template_rows": len(templates),
                "n_queries_with_templates": len({r["query"] for r in templates}),
            },
            "limits": [
                f"muestra: {len(selected)} de {n_available} estructuras disponibles"
                if args.limit else f"corrida completa: {len(selected)} estructuras",
                f"offset: {args.offset}",
                f"{args.threads} threads",
                "nice -n 19",
                "sin GPU",
                "clustering estructural; no asigna función",
                "tm_score = alntmscore de Foldseek (aproximado salvo --exact-tmscore)",
            ],
        }
    finally:
        if args.keep_work:
            print(f"workdir conservado: {work}", file=sys.stderr)
        else:
            shutil.rmtree(work, ignore_errors=True)


def selftest() -> str:
    members = [("R2", "R2"), ("R1", "R1"), ("R2", "M2"), ("R1", "M1")]
    rows = assign_clusters(members)
    assert len(rows) == 4
    assert rows[0]["representative"] == "R1" and rows[0]["cluster"] == "C0001"
    assert rows[0]["cluster_size"] == 2
    assert rows[2]["representative"] == "R2" and rows[2]["cluster"] == "C0002"

    scores = {("M1", "R1"): {"tm_score": "0.91", "lddt": "0.84",
                             "fident": "0.22", "alnlen": "150", "prob": "1.0"}}
    built = build_cluster_rows(members, scores)
    m1 = next(r for r in built if r["accession"] == "M1")
    assert m1["tm_score"] == "0.91" and m1["cluster"] == "C0001"
    assert next(r for r in built if r["accession"] == "M2")["tm_score"] == ""

    assert NICE == ["nice", "-n", "19"]
    cmd = fs_cmd("foldseek", ["version"])
    assert cmd[:4] == ["nice", "-n", "19", "foldseek"]
    args = cluster_args(Path("db"), Path("clu"), Path("tmp"), threads=2,
                        coverage=0.8, cov_mode=0, min_seq_id=0.0,
                        cluster_mode=0, sensitivity=4.0, alignment_type=2,
                        max_seqs=1000)
    assert args[0] == "cluster" and "--threads" in args
    assert args[args.index("--threads") + 1] == "2"
    return "foldseek clusters OK"


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="Clustering estructural y templates con Foldseek "
                    "(nice -n 19, sin GPU).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--structures", type=Path, default=DEFAULT_STRUCTURES,
                    help="directorio con PDBs extraídos")
    ap.add_argument("--catalog", type=Path, default=DEFAULT_CATALOG,
                    help="catálogo Kaggler para leer PDBs faltantes de los zips")
    ap.add_argument("--no-catalog", action="store_true",
                    help="usar solo PDBs ya extraídos (ignora el catálogo)")
    ap.add_argument("--limit", type=int, default=0,
                    help="máximo de estructuras (0 = todas); se toman las "
                         "primeras N por accesión")
    ap.add_argument("--offset", type=int, default=0,
                    help="desplazamiento sobre la lista ordenada por accesión "
                         "(para lotes)")
    ap.add_argument("--threads", type=int, default=2,
                    help="threads para Foldseek")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT,
                    help="directorio de salida")
    ap.add_argument("--template-db", type=Path, default=DEFAULT_TEMPLATE_DB,
                    help="base Foldseek de templates (PDB/AlphaFold)")
    ap.add_argument("--skip-templates", action="store_true",
                    help="no buscar templates (solo clustering)")
    ap.add_argument("--max-templates", type=int, default=5,
                    help="hits de template por query")
    ap.add_argument("--evalue", type=float, default=10.0,
                    help="E-value máximo en la búsqueda de templates")
    ap.add_argument("--coverage", type=float, default=0.8,
                    help="cobertura mínima del alineamiento (-c)")
    ap.add_argument("--cov-mode", type=int, default=0, choices=range(6),
                    help="modo de cobertura de Foldseek")
    ap.add_argument("--min-seq-id", type=float, default=0.0,
                    help="identidad mínima; 0.0 agrupa por fold")
    ap.add_argument("--cluster-mode", type=int, default=0, choices=(0, 1, 2, 3),
                    help="0=set-cover, 1=componentes conexas, 2/3=CD-HIT")
    ap.add_argument("--sensitivity", type=float, default=4.0,
                    help="sensibilidad del prefilter (-s)")
    ap.add_argument("--alignment-type", type=int, default=2, choices=(0, 1, 2),
                    help="0=3Di, 1=TM, 2=3Di+AA")
    ap.add_argument("--max-seqs", type=int, default=1000,
                    help="máximo de hits por query en el prefilter")
    ap.add_argument("--timeout", type=int, default=0,
                    help="timeout por comando en segundos (0 = sin límite)")
    ap.add_argument("--work-dir", type=Path, default=None,
                    help="directorio base para DBs temporales (por defecto --out)")
    ap.add_argument("--keep-work", action="store_true",
                    help="no borrar DBs temporales (debug)")
    ap.add_argument("--selftest", action="store_true",
                    help="valida lógica pura sin ejecutar Foldseek")
    return ap


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    if args.limit < 0:
        print("error: --limit debe ser >= 0", file=sys.stderr)
        return 2
    if args.offset < 0:
        print("error: --offset debe ser >= 0", file=sys.stderr)
        return 2
    if args.timeout < 0:
        print("error: --timeout debe ser >= 0", file=sys.stderr)
        return 2
    if args.threads < 1:
        print("error: --threads debe ser >= 1", file=sys.stderr)
        return 2
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        summary = build(args)
    except Exception as exc:  # noqa: BLE001 - se reporta al usuario
        error = {
            "version": VERSION,
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "status": "error",
            "error": str(exc),
            "resources": {"threads": args.threads, "nice": 19, "gpu": False},
        }
        (out / "summary.json").write_text(
            json.dumps(error, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")
        print(f"error: {exc}", file=sys.stderr)
        return 1
    (out / "summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    o = summary["outputs"]
    print(f"estructuras: {summary['inputs']['n_selected']} · "
          f"clusters: {o['n_clusters']} "
          f"(singletons {o['n_singletons']}, multi {o['n_multi']}) · "
          f"templates: {o['n_template_rows']} filas")
    print(f"salida: {out} · tiempo total "
          f"{summary['timings_seconds'].get('total', 0):.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
