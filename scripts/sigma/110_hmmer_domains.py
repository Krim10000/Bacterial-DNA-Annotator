#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Escaneo HMMER/Pfam reusable de proteínas desconocidas o nuevas.

Dado un FASTA y un panel HMM, corre ``hmmsearch`` con ``nice -n 19`` y un
número fijo de hilos (2 por defecto). Devuelve una fila por dominio con
accession / dominio / e-value / bitscore / from-to. Si una secuencia no tiene
hit **no se le asigna familia**: queda listada en ``summary.json`` dentro de
``sequences_without_hits`` y no aparece en ``domains.tsv``.

Uso:
    python scripts/sigma/110_hmmer_domains.py \\
        --fasta data/regulation/ecoli_k12/proteins.faa \\
        --panel data/db/pfam/panel_focus.hmm \\
        --out data/sigma/hmmer_domains/k12_focus_limit20 \\
        --limit 20

    python scripts/sigma/110_hmmer_domains.py --selftest

Salidas (dentro de ``--out``):
    domains.tsv    una fila por dominio Pfam que pasa el umbral
    summary.json   metadatos, conteos, familias y accesiones sin hit

El escaneo es de baja prioridad: siempre se ejecuta ``nice -n 19``, usa como
máximo ``--jobs`` hilos (2 por defecto) y tiene un timeout (30 min por
defecto) para no dejar procesos colgados.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterator, TextIO

ROOT = Path(__file__).resolve().parents[2]

VERSION = "1.0.0"
DEFAULT_PANEL = ROOT / "data" / "db" / "pfam" / "panel_focus.hmm"
DEFAULT_OUT = ROOT / "data" / "sigma" / "hmmer_domains"
DEFAULT_JOBS = 2
DEFAULT_EVALUE = 1e-5
DEFAULT_TIMEOUT = 1800
NICE_LEVEL = 19

COLS = [
    "accession", "domain", "pfam_acc", "evalue", "bitscore",
    "from", "to", "hmm_from", "hmm_to", "env_from", "env_to",
    "full_evalue", "full_bitscore", "seq_len", "hmm_len",
    "domain_index", "n_domains", "accuracy",
]

NO_HIT_POLICY = (
    "Sin hit no se asigna familia: la accesión queda en "
    "summary.json:sequences_without_hits y no aparece en domains.tsv. "
    "Las familias de domains.tsv son siempre modelos Pfam que pasaron el "
    "umbral, nunca una predicción por nombre o por similitud."
)

GA_DESC = "GA de Pfam (--cut_ga): umbral curado por familia en el propio panel"
CUT_DESC = {
    "ga": GA_DESC,
    "evalue": "E-value por secuencia y por dominio (--domE con el mismo corte)",
    "none": "sin umbral explícito: defaults de HMMER (E<=10)",
}


class ScanError(RuntimeError):
    """Error de entrada o de ejecución que se reporta sin traceback."""


# --------------------------------------------------------------------------
# Lectura de FASTA y preparación del subconjunto
# --------------------------------------------------------------------------
def _open_text(path: Path) -> TextIO:
    """Abre texto plano o gzip según la extensión."""
    if path.suffix.lower() in {".gz", ".gzip"}:
        return gzip.open(path, "rt", encoding="utf-8", errors="replace",
                         newline="")
    return path.open("r", encoding="utf-8", errors="replace", newline="")


def iter_fasta(path: Path) -> Iterator[tuple[str, str, str]]:
    """Itera ``(accession, descripción, secuencia)`` de un FASTA.

    La accesión es el primer token de la cabecera, que es exactamente lo que
    HMMER usa como ``target name`` en el ``domtblout``.
    """
    sid = ""
    desc = ""
    chunks: list[str] = []
    with _open_text(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if sid:
                    yield sid, desc, "".join(chunks)
                header = line[1:].strip()
                parts = header.split(None, 1)
                if not parts:
                    raise ScanError(f"cabecera FASTA vacía en {path}")
                sid = parts[0]
                desc = parts[1] if len(parts) > 1 else ""
                chunks = []
            else:
                if not sid:
                    raise ScanError(
                        f"FASTA sin cabecera antes de la primera secuencia: {path}")
                chunks.append(line)
        if sid:
            yield sid, desc, "".join(chunks)


@dataclass
class PreparedFasta:
    scanned: Path
    ids: list[str]
    total: int
    duplicated: int
    duplicate_samples: list[str]
    empty: int
    empty_samples: list[str]
    copied: bool


def prepare_fasta(src: Path, limit: int, workdir: Path) -> PreparedFasta:
    """Valida el FASTA y, si hace falta, escribe el subconjunto escaneado.

    Se copia cuando ``--limit`` recorta o cuando la entrada está comprimida
    (``.gz``), porque HMMER recibe una ruta plana. Con límite 0 y FASTA plano
    se usa el archivo original sin duplicarlo.
    """
    if not src.is_file():
        raise ScanError(f"no existe el FASTA: {src}")
    if limit < 0:
        raise ScanError("--limit debe ser >= 0 (0 = todas las secuencias)")
    needs_copy = limit > 0 or src.suffix.lower() in {".gz", ".gzip"}
    dest = workdir / "input.faa"
    out: TextIO | None = dest.open("w", encoding="utf-8", newline="") \
        if needs_copy else None

    ids: list[str] = []
    seen: set[str] = set()
    duplicate_samples: list[str] = []
    empty_samples: list[str] = []
    duplicated = empty = total = 0
    try:
        for sid, desc, seq in iter_fasta(src):
            total += 1
            if sid in seen:
                duplicated += 1
                if len(duplicate_samples) < 20:
                    duplicate_samples.append(sid)
            else:
                seen.add(sid)
            if limit and total > limit:
                continue
            ids.append(sid)
            clean = seq.replace(" ", "").replace("\t", "")
            if not clean:
                empty += 1
                if len(empty_samples) < 20:
                    empty_samples.append(sid)
            if out is not None:
                out.write(f">{sid}" + (f" {desc}" if desc else "") + "\n")
                if clean:
                    for i in range(0, len(clean), 60):
                        out.write(clean[i:i + 60] + "\n")
                else:
                    out.write("\n")
    finally:
        if out is not None:
            out.close()

    if total == 0:
        raise ScanError(f"el FASTA no tiene secuencias: {src}")
    if not ids:
        raise ScanError(f"el FASTA no tiene secuencias escaneables: {src}")
    return PreparedFasta(
        scanned=dest if needs_copy else src,
        ids=ids,
        total=total,
        duplicated=duplicated,
        duplicate_samples=duplicate_samples,
        empty=empty,
        empty_samples=empty_samples,
        copied=needs_copy,
    )


# --------------------------------------------------------------------------
# Panel HMM, umbrales y comando
# --------------------------------------------------------------------------
def panel_stats(path: Path) -> tuple[int, int]:
    """Devuelve ``(n_modelos, n_lineas_GA)`` del panel HMM."""
    if not path.is_file():
        raise ScanError(f"no existe el panel HMM: {path}")
    if path.suffix.lower() in {".gz", ".gzip"}:
        raise ScanError("el panel HMM debe estar descomprimido (hmmsearch no lee .gz)")
    models = ga = 0
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("HMMER3"):
                models += 1
            elif line.startswith("GA "):
                ga += 1
    if models == 0:
        raise ScanError(f"el panel no contiene modelos HMMER3: {path}")
    return models, ga


def resolve_cut(requested: str, models: int, ga_lines: int,
                evalue: float) -> dict[str, Any]:
    """Decide el umbral efectivo, sin cambiar de corte en silencio."""
    if evalue <= 0:
        raise ScanError("--evalue debe ser > 0")
    if requested == "auto":
        if ga_lines >= models:
            return {"requested": requested, "mode": "ga", "evalue": None,
                    "reason": f"GA presente en los {models} modelos",
                    "description": GA_DESC}
        return {"requested": requested, "mode": "evalue", "evalue": evalue,
                "reason": (f"GA incompleto ({ga_lines}/{models} modelos); "
                           f"se usa E-value {evalue:g}"),
                "description": CUT_DESC["evalue"]}
    if requested == "ga" and ga_lines < models:
        raise ScanError(
            f"--cut ga pidió GA, pero solo {ga_lines}/{models} modelos lo "
            "tienen; usá --cut auto o --cut evalue")
    return {"requested": requested, "mode": requested,
            "evalue": evalue if requested == "evalue" else None,
            "reason": "", "description": CUT_DESC[requested]}


def _threshold_text(evalue: float) -> str:
    return f"{evalue:g}"


def build_command(panel: Path, fasta: Path, domtbl: Path, jobs: int = 2,
                  cut: str = "ga", evalue: float = DEFAULT_EVALUE,
                  hmmsearch_bin: str = "hmmsearch",
                  nice_bin: str = "nice") -> list[str]:
    """Construye el comando ``nice -n 19 hmmsearch ...`` (sin ejecutarlo)."""
    if jobs < 1:
        raise ScanError("--jobs debe ser >= 1")
    if cut not in {"ga", "evalue", "none"}:
        raise ScanError(f"modo de corte desconocido: {cut}")
    cmd = [nice_bin, "-n", str(NICE_LEVEL), hmmsearch_bin,
           "--cpu", str(jobs), "--noali",
           "--domtblout", str(domtbl), "-o", os.devnull]
    if cut == "ga":
        cmd.append("--cut_ga")
    elif cut == "evalue":
        cmd += ["-E", _threshold_text(evalue),
                "--domE", _threshold_text(evalue)]
    cmd += [str(panel), str(fasta)]
    return cmd


# --------------------------------------------------------------------------
# Ejecución con timeout y limpieza de procesos
# --------------------------------------------------------------------------
def _kill_group(proc: subprocess.Popen[bytes]) -> None:
    """Mata el grupo del proceso (``nice`` hace exec, mismo PID/grupo)."""
    if proc.poll() is not None:
        return
    try:
        os.killpg(proc.pid, signal.SIGTERM)
    except (ProcessLookupError, PermissionError):
        pass
    try:
        proc.wait(timeout=5)
        return
    except subprocess.TimeoutExpired:
        pass
    try:
        os.killpg(proc.pid, signal.SIGKILL)
    except (ProcessLookupError, PermissionError):
        pass
    try:
        proc.wait(timeout=5)
    except subprocess.TimeoutExpired:
        pass


def run_hmmsearch(cmd: list[str], timeout: int,
                  workdir: Path) -> tuple[int, str]:
    """Ejecuta el comando; devuelve ``(returncode, stderr)``.

    ``timeout=0`` desactiva el timeout. Al vencer, se mata el grupo completo
    para no dejar ``hmmsearch`` huérfano.
    """
    stderr_path = workdir / "hmmsearch.stderr"
    try:
        with stderr_path.open("wb") as err:
            proc = subprocess.Popen(
                cmd, stdout=subprocess.DEVNULL, stderr=err,
                start_new_session=True)
            try:
                proc.wait(timeout=timeout if timeout > 0 else None)
                rc = proc.returncode
            except subprocess.TimeoutExpired:
                _kill_group(proc)
                return 124, f"timeout de {timeout} s"
            except KeyboardInterrupt:
                _kill_group(proc)
                raise
    except FileNotFoundError as exc:
        raise ScanError(f"no se pudo ejecutar HMMER: {exc}") from exc
    except OSError as exc:
        raise ScanError(f"error ejecutando HMMER: {exc}") from exc
    msg = ""
    if stderr_path.exists():
        msg = stderr_path.read_text(encoding="utf-8", errors="replace").strip()
    return rc, msg[-2000:]


# --------------------------------------------------------------------------
# Parseo del domtblout
# --------------------------------------------------------------------------
def parse_domtbl_lines(lines: Iterator[str] | list[str]) \
        -> tuple[list[dict[str, Any]], int]:
    """Parsea líneas de ``domtblout``; devuelve ``(filas, líneas_raras)``."""
    rows: list[dict[str, Any]] = []
    bad = 0
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        f = line.rstrip("\n").split()
        if len(f) < 22:
            bad += 1
            continue
        try:
            rows.append({
                "accession": f[0],
                "domain": f[3],
                "pfam_acc": f[4],
                "evalue": float(f[12]),        # i-Evalue del dominio
                "bitscore": float(f[13]),      # score del dominio
                "from": int(f[17]),            # ali from (target)
                "to": int(f[18]),              # ali to (target)
                "hmm_from": int(f[15]),
                "hmm_to": int(f[16]),
                "env_from": int(f[19]),
                "env_to": int(f[20]),
                "full_evalue": float(f[6]),
                "full_bitscore": float(f[7]),
                "seq_len": int(f[2]),
                "hmm_len": int(f[5]),
                "domain_index": int(f[9]),
                "n_domains": int(f[10]),
                "accuracy": float(f[21]) if f[21] != "-" else "",
            })
        except (ValueError, IndexError):
            bad += 1
    return rows, bad


def parse_domtbl(path: Path) -> tuple[list[dict[str, Any]], int]:
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        return parse_domtbl_lines(fh)


def read_domtbl_meta(path: Path) -> dict[str, str]:
    """Lee el encabezado ``# Program:`` / ``# Version:`` del domtblout."""
    meta: dict[str, str] = {}
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            if ":" not in line:
                continue
            key, _, value = line[1:].partition(":")
            meta[key.strip().lower()] = value.strip()
    return meta


# --------------------------------------------------------------------------
# Resumen: familias y accesiones sin hit
# --------------------------------------------------------------------------
def summarize_hits(rows: list[dict[str, Any]],
                   scanned_ids: list[str]) -> dict[str, Any]:
    """Agrega familias y separa explícitamente las secuencias sin hit."""
    fam: dict[str, dict[str, Any]] = {}
    hit_ids: set[str] = set()
    for r in rows:
        hit_ids.add(r["accession"])
        entry = fam.setdefault(r["domain"], {
            "pfam_acc": r["pfam_acc"],
            "n_hits": 0,
            "sequences": set(),
            "best_evalue": r["evalue"],
            "best_bitscore": r["bitscore"],
        })
        entry["n_hits"] += 1
        entry["sequences"].add(r["accession"])
        if r["evalue"] < entry["best_evalue"]:
            entry["best_evalue"] = r["evalue"]
        if r["bitscore"] > entry["best_bitscore"]:
            entry["best_bitscore"] = r["bitscore"]

    families = {
        name: {
            "pfam_acc": info["pfam_acc"],
            "n_hits": info["n_hits"],
            "n_sequences": len(info["sequences"]),
            "best_evalue": info["best_evalue"],
            "best_bitscore": info["best_bitscore"],
        }
        for name, info in sorted(fam.items())
    }
    no_hit: list[str] = []
    seen: set[str] = set()
    for sid in scanned_ids:
        if sid not in hit_ids and sid not in seen:
            seen.add(sid)
            no_hit.append(sid)
    return {
        "families": families,
        "hit_ids": hit_ids,
        "sequences_without_hits": no_hit,
    }


# --------------------------------------------------------------------------
# Escritura atómica
# --------------------------------------------------------------------------
def _atomic_write(path: Path, writer: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        with tmp.open("w", encoding="utf-8", newline="") as fh:
            writer(fh)
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def _cell(value: Any) -> str:
    text = "" if value is None else str(value)
    return text.replace("\t", " ").replace("\n", " ").replace("\r", " ")


def write_domains(path: Path, rows: list[dict[str, Any]]) -> None:
    def _write(fh: TextIO) -> None:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t",
                           lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow({c: _cell(row.get(c, "")) for c in COLS})
    _atomic_write(path, _write)


def write_json(path: Path, data: dict[str, Any]) -> None:
    _atomic_write(
        path,
        lambda fh: fh.write(json.dumps(data, ensure_ascii=False, indent=2)
                            + "\n"))


# --------------------------------------------------------------------------
# Hash
# --------------------------------------------------------------------------
def sha256_path(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


# --------------------------------------------------------------------------
# Flujo principal
# --------------------------------------------------------------------------
def scan(fasta: Path, panel: Path, out: Path, jobs: int = DEFAULT_JOBS,
         limit: int = 0, cut: str = "auto", evalue: float = DEFAULT_EVALUE,
         timeout: int = DEFAULT_TIMEOUT) -> dict[str, Any]:
    """Corre el escaneo y escribe ``domains.tsv`` + ``summary.json``."""
    if jobs < 1:
        raise ScanError("--jobs debe ser >= 1 (se recomienda 2)")
    if timeout < 0:
        raise ScanError("--timeout debe ser >= 0 (0 = sin timeout)")
    hmmsearch_bin = shutil.which("hmmsearch")
    nice_bin = shutil.which("nice")
    if not hmmsearch_bin:
        raise ScanError("hmmsearch no está en PATH; instalá HMMER 3.x")
    if not nice_bin:
        raise ScanError("nice no está en PATH; el escaneo debe correr con "
                        "nice -n 19")

    panel = panel.resolve()
    fasta = fasta.resolve()
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    models, ga_lines = panel_stats(panel)
    cut_info = resolve_cut(cut, models, ga_lines, evalue)

    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix=".hmmer_scan_", dir=out) as td:
        workdir = Path(td)
        prep = prepare_fasta(fasta, limit, workdir)
        if prep.duplicated:
            print(f"aviso: {prep.duplicated} accesiones duplicadas; HMMER "
                  "las reporta con el mismo target name", file=sys.stderr)
        if prep.empty:
            print(f"aviso: {prep.empty} secuencias vacías en el FASTA",
                  file=sys.stderr)
        domtbl = workdir / "hits.domtbl"
        cmd = build_command(panel, prep.scanned, domtbl, jobs=jobs,
                            cut=cut_info["mode"],
                            evalue=cut_info["evalue"] or DEFAULT_EVALUE,
                            hmmsearch_bin=hmmsearch_bin, nice_bin=nice_bin)
        rc, stderr = run_hmmsearch(cmd, timeout, workdir)
        if rc != 0:
            raise ScanError(
                f"hmmsearch falló (código {rc})"
                + (f": {stderr}" if stderr else ""))
        if not domtbl.is_file():
            raise ScanError("hmmsearch terminó sin escribir el domtblout")
        rows, bad = parse_domtbl(domtbl)
        meta = read_domtbl_meta(domtbl)
        rows.sort(key=lambda r: (r["accession"], r["from"], r["domain"],
                                 r["evalue"]))
        elapsed = time.monotonic() - started
        scanned_sha = sha256_path(prep.scanned)
        source_sha = scanned_sha if not prep.copied else sha256_path(fasta)

    agg = summarize_hits(rows, prep.ids)
    families = agg["families"]
    no_hit = agg["sequences_without_hits"]
    summary: dict[str, Any] = {
        "version": VERSION,
        "status": "ok",
        "generated_at": datetime.now(timezone.utc).isoformat(
            timespec="seconds"),
        "elapsed_seconds": round(elapsed, 3),
        "tool": {
            "name": meta.get("program", "hmmsearch"),
            "version": meta.get("version", ""),
            "nice": NICE_LEVEL,
            "cpu": jobs,
            "timeout_seconds": timeout,
        },
        "inputs": {
            "source_fasta": str(fasta),
            "source_sha256": source_sha,
            "source_sequences": prep.total,
            "scanned_fasta": str(prep.scanned) if not prep.copied else None,
            "scanned_sha256": scanned_sha,
            "scanned_temporary_copy": prep.copied,
            "sequences_scanned": len(prep.ids),
            "limit": limit,
            "limit_applied": bool(limit and prep.total > limit),
            "panel": str(panel),
            "panel_sha256": sha256_path(panel),
            "panel_models": models,
            "panel_models_with_ga": ga_lines,
            "duplicate_accessions": prep.duplicated,
            "duplicate_samples": prep.duplicate_samples,
            "empty_sequences": prep.empty,
            "empty_samples": prep.empty_samples,
        },
        "thresholds": cut_info,
        "counts": {
            "hits": len(rows),
            "malformed_domtbl_lines": bad,
            "sequences_scanned": len(prep.ids),
            "sequences_with_hits": len(agg["hit_ids"]),
            "sequences_without_hits": len(no_hit),
            "families": len(families),
        },
        "families": families,
        "sequences_without_hits": no_hit,
        "no_hit_policy": NO_HIT_POLICY,
        "outputs": {
            "domains_tsv": str(out / "domains.tsv"),
            "summary_json": str(out / "summary.json"),
        },
        "run": {
            "command": cmd,
            "command_note": (
                "El domtblout se escribe en un temporal dentro de --out que "
                "se borra al terminar; para repetir el escaneo usá la misma "
                "invocación CLI (incluido --limit)."),
        },
    }
    write_domains(out / "domains.tsv", rows)
    write_json(out / "summary.json", summary)
    return summary


# --------------------------------------------------------------------------
# Selftest y CLI
# --------------------------------------------------------------------------
def selftest() -> str:
    """Chequeos sin HMMER ni red: parser, umbrales, comando y política sin hit."""
    domtbl = [
        "# target name accession tlen query name accession qlen "
        "E-value score bias # of c-Evalue i-Evalue score bias "
        "from to from to from to acc description\n",
        "NP_1 - 100 Thymidylat_synt PF00303.26 265 1.7e-132 438.4 0.0 "
        "1 1 1e-140 1.7e-132 438.4 0.0 2 264 2 264 1 265 0.98 thyA\n",
        "linea rota\n",
    ]
    rows, bad = parse_domtbl_lines(domtbl)
    assert bad == 1, bad
    assert len(rows) == 1
    row = rows[0]
    assert row["accession"] == "NP_1"
    assert row["domain"] == "Thymidylat_synt"
    assert row["evalue"] == 1.7e-132
    assert (row["from"], row["to"]) == (2, 264)

    agg = summarize_hits([], ["A", "B"])
    assert agg["families"] == {}
    assert agg["sequences_without_hits"] == ["A", "B"]
    assert "no se asigna familia" in NO_HIT_POLICY

    cut = resolve_cut("auto", models=2, ga_lines=2, evalue=1e-5)
    assert cut["mode"] == "ga"
    cut = resolve_cut("auto", models=2, ga_lines=1, evalue=1e-5)
    assert cut["mode"] == "evalue" and cut["evalue"] == 1e-5

    cmd = build_command(Path("panel.hmm"), Path("in.faa"),
                        Path("hits.domtbl"), jobs=2, cut="ga")
    assert cmd[:4] == ["nice", "-n", "19", "hmmsearch"], cmd
    assert "--cpu" in cmd and cmd[cmd.index("--cpu") + 1] == "2"
    assert "--cut_ga" in cmd and "--noali" in cmd
    cmd = build_command(Path("panel.hmm"), Path("in.faa"),
                        Path("hits.domtbl"), cut="evalue")
    assert "--cut_ga" not in cmd
    assert cmd[cmd.index("-E") + 1] == cmd[cmd.index("--domE") + 1] == "1e-05"
    return "hmmer domains OK"


def _print_summary(summary: dict[str, Any], out: Path) -> None:
    c = summary["counts"]
    thr = summary["thresholds"]
    print(f"secuencias: {c['sequences_scanned']} · "
          f"panel: {summary['inputs']['panel_models']} modelos · "
          f"umbral: {thr['mode']} · "
          f"hits: {c['hits']} dominios en {c['sequences_with_hits']} secuencias")
    print(f"sin hit: {c['sequences_without_hits']} (sin familia asignada)")
    print(f"familias: {c['families']} · tiempo: {summary['elapsed_seconds']} s")
    print(f"salida: {out / 'domains.tsv'}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", type=Path, required=False,
                    help="FASTA de proteínas (plano o .gz)")
    ap.add_argument("--panel", type=Path, default=DEFAULT_PANEL,
                    help=f"panel HMM (def: {DEFAULT_PANEL})")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT,
                    help="directorio de salida para domains.tsv y summary.json")
    ap.add_argument("--jobs", type=int, default=DEFAULT_JOBS,
                    help="hilos para hmmsearch --cpu (def: 2)")
    ap.add_argument("--limit", type=int, default=0,
                    help="escanea solo las primeras N secuencias (0 = todas)")
    ap.add_argument("--cut", choices=["auto", "ga", "evalue", "none"],
                    default="auto",
                    help="umbral: auto usa GA si está completo (def), "
                         "o E-value fijo si no")
    ap.add_argument("--evalue", type=float, default=DEFAULT_EVALUE,
                    help=f"corte E-value para --cut evalue (def: {DEFAULT_EVALUE:g})")
    ap.add_argument("--timeout", type=int, default=DEFAULT_TIMEOUT,
                    help="segundos antes de matar hmmsearch (0 = sin límite; "
                         f"def: {DEFAULT_TIMEOUT})")
    ap.add_argument("--selftest", action="store_true",
                    help="chequeos internos sin HMMER")
    args = ap.parse_args(argv)

    if args.selftest:
        print(selftest())
        return 0
    if args.fasta is None:
        ap.error("--fasta es obligatorio (o usá --selftest)")

    try:
        summary = scan(args.fasta, args.panel, args.out, jobs=args.jobs,
                       limit=args.limit, cut=args.cut, evalue=args.evalue,
                       timeout=args.timeout)
    except ScanError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("interrumpido", file=sys.stderr)
        return 130
    _print_summary(summary, args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
