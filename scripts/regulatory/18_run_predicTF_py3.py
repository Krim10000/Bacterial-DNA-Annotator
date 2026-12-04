#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""PredicTF en Python 3: forward pass numpy + alineamientos DIAMOND.

Reimplementa la parte de inferencia de PredicTF/DeepARG sin Theano, Lasagne ni
nolearn. El modelo se entrenó con `deepARG --genes` (modelo _LS) y esta rutina
reproduce su preprocesamiento:

  1. DIAMOND blastp de las proteínas contra BacTFDB (features.fasta);
  2. por query y por feature se conserva el mayor bitscore que pasa los filtros
     (identidad >= 30 %, e-value <= 1e-10 y cobertura >= 80 % de la longitud de
     la feature de referencia);
  3. matriz query x feature en el orden exacto de ``metadata_LS.pkl['features']``
     (orden de DictVectorizer, lexicográfico);
  4. MinMaxScaler por lote de hasta 10000 queries (igual que DeepARG);
  5. red densa 11952 -> 2000 -> 1000 -> 500 -> 100 -> 755 con ReLU en las capas
     ocultas y softmax en la salida;
  6. TSV con una fila por proteína, ``tf`` booleano y la familia predicha.

El modelo es un clasificador multiclase de 755 familias de BacTFDB: **no tiene
una clase "no-TF"**. Por tanto ``tf=true`` significa "asignación de familia con
probabilidad softmax >= --min-prob", no una demostración independiente de que
la proteína sea un factor de transcripción. Ver docs/PREDICTF_PY3.md.

El script no descarga nada. La base DIAMOND se construye/reutiliza localmente.

Uso:
    .venv/bin/python scripts/regulatory/18_run_predicTF_py3.py \
      --genome ecoli_k12 \
      --fasta data/regulation/ecoli_k12/proteins.faa \
      --threads 8
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import pickle
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from sklearn.preprocessing import MinMaxScaler

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_MODEL_DIR = ROOT / "data" / "Modelo_TF"
DEFAULT_FEATURES = (ROOT / ".scratch" / "external" / "PredicTF" / "BacTFDB" /
                    "database" / "v2" / "features.fasta")
DEFAULT_DB_DIR = ROOT / ".scratch" / "external" / "predicTF_db"
DEFAULT_OUT_DIR = ROOT / "data" / "tf_external" / "predicTF"

HIDDEN_LAYERS = ("dense1", "dense3", "dense5", "dense7")
OUTPUT_LAYER = "dense8"
COLUMNS = ("protein_id", "tf", "score", "source", "tf_class", "class_score",
           "top2_class", "top2_score", "n_features_hit", "best_hit",
           "best_pident", "best_bitscore", "best_evalue")
CLASS_UNKNOWN = "unclassified"


# ---------------------------------------------------------------------------
# FASTA y features
# ---------------------------------------------------------------------------
def read_fasta(path: Path) -> dict[str, str]:
    """FASTA -> {primer_token: secuencia}; ignora duplicados idénticos.

    DIAMOND usa como identificador el primer token del header, igual que
    ``SeqRecord.id`` de Biopython. Por eso las features del metadata están
    truncadas en el primer espacio (p. ej. ``...|zinc-containing``).
    """
    out: dict[str, str] = {}
    name: str | None = None
    skip = False
    buf: list[str] = []

    def flush() -> None:
        if name and not skip and name not in out:
            out[name] = "".join(buf)

    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(">"):
            flush()
            token = line[1:].split()[0] if line[1:].split() else ""
            if not token:
                name, skip = None, True
            elif token in out:
                # K-12 sets.faa repite 19 proteínas; se analiza una sola vez.
                name, skip = token, True
            else:
                name, skip = token, False
            buf = []
        elif not skip:
            buf.append(line.strip())
    flush()
    return out


def load_metadata(model_dir: Path) -> dict:
    meta_path = model_dir / "metadata_LS.pkl"
    model_path = model_dir / "model_LS.pkl"
    if not meta_path.exists() or not model_path.exists():
        raise FileNotFoundError(
            f"Faltan {meta_path.name} o {model_path.name} en {model_dir}")
    with meta_path.open("rb") as fh:
        meta = pickle.load(fh, encoding="latin1")
    with model_path.open("rb") as fh:
        model = pickle.load(fh, encoding="latin1")
    if not isinstance(meta, dict) or "features" not in meta:
        raise ValueError("metadata_LS.pkl no tiene el formato esperado")
    return {"metadata": meta, "model": model}


def validate_model(meta: dict, model: dict) -> None:
    features = list(meta["features"])
    y_rev = {int(k): str(v) for k, v in dict(meta["Y_rev"]).items()}
    if int(meta["input_nodes"]) != len(features):
        raise ValueError("input_nodes no coincide con len(features)")
    if int(meta["output_nodes"]) != len(y_rev):
        raise ValueError("output_nodes no coincide con Y_rev")
    prev = len(features)
    for name in HIDDEN_LAYERS + (OUTPUT_LAYER,):
        if name not in model:
            raise ValueError(f"El modelo no contiene la capa {name}")
        W, b = model[name]
        W = np.asarray(W)
        b = np.asarray(b)
        if W.ndim != 2 or b.ndim != 1 or W.shape != (prev, b.shape[0]):
            raise ValueError(f"Shapes inconsistentes en {name}: {W.shape}, {b.shape}")
        prev = b.shape[0]
    if prev != len(y_rev):
        raise ValueError("La salida de la red no coincide con Y_rev")
    if tuple(model[OUTPUT_LAYER][0].shape) != (100, len(y_rev)):
        raise ValueError("dense8 no tiene 100 x n_clases")


def feature_index(meta: dict, fasta: dict[str, str]) -> dict[str, int]:
    """Índice columna -> feature, en el orden exacto del metadata."""
    features = list(meta["features"])
    missing = [f for f in features if f not in fasta]
    if missing:
        raise ValueError(
            f"{len(missing)} features del modelo no están en el FASTA; "
            f"ejemplo: {missing[0]}")
    if len(set(features)) != len(features):
        raise ValueError("metadata['features'] contiene duplicados")
    return {feat: i for i, feat in enumerate(features)}


def load_gene_lengths(path: Path, fasta: dict[str, str]) -> dict[str, int]:
    """Longitudes de referencia; usa features.gene.length si existe.

    El fichero original tiene una línea ``<feature>\\t<longitud>``. Si no está,
    se calculan del FASTA (misma semántica: primer token del header).
    """
    lengths: dict[str, int] = {}
    if path.exists():
        for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                parts = line.split()
            if len(parts) < 2:
                continue
            key = parts[0].split()[0]
            try:
                value = int(float(parts[1]))
            except ValueError:
                continue
            if value > 0 and key not in lengths:
                lengths[key] = value
    for key, seq in fasta.items():
        lengths.setdefault(key, len(seq))
    return lengths


# ---------------------------------------------------------------------------
# DIAMOND
# ---------------------------------------------------------------------------
def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _diamond_version() -> str:
    try:
        r = subprocess.run(["diamond", "version"], capture_output=True,
                           text=True, timeout=30)
    except (OSError, subprocess.SubprocessError) as exc:
        raise RuntimeError(f"DIAMOND no está disponible: {exc}") from exc
    text = (r.stdout or r.stderr or "").strip().splitlines()
    return text[0] if text else "unknown"


def _db_sequences(db_prefix: Path) -> int | None:
    """Número de secuencias del .dmnd según dbinfo, o None si no se puede leer."""
    dmnd = db_prefix.with_suffix(".dmnd")
    if not dmnd.exists():
        return None
    try:
        r = subprocess.run(["diamond", "dbinfo", "-d", str(db_prefix)],
                           capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return None
    for line in (r.stdout or "").splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0] == "Sequences":
            try:
                return int(parts[1])
            except ValueError:
                return None
    return None


def ensure_diamond_db(features_fasta: Path, db_dir: Path, *,
                      threads: int = 2, force: bool = False) -> Path:
    """Construye/reutiliza ``<db_dir>/features.dmnd`` de forma verificable.

    La huella (SHA-256 del FASTA + versión de DIAMOND) se guarda en
    ``features.meta.json``. Si no coincide se reconstruye; nunca se reutiliza
    una base de otra versión, como la ``features.dmnd`` original (formato 0 de
    DIAMOND 0.9.x, incompatible con 2.1.11).
    """
    if not features_fasta.exists():
        raise FileNotFoundError(f"No existe {features_fasta}")
    db_dir.mkdir(parents=True, exist_ok=True)
    db_prefix = db_dir / "features"
    dmnd = db_prefix.with_suffix(".dmnd")
    meta_path = db_dir / "features.meta.json"
    fasta_hash = _sha256(features_fasta)
    version = _diamond_version()
    n_fasta = sum(1 for line in features_fasta.read_text(
        encoding="utf-8", errors="ignore").splitlines()
        if line.startswith(">"))
    expected = {"source_sha256": fasta_hash, "sequences": n_fasta,
                "diamond": version}
    reusable = False
    if dmnd.exists() and not force:
        try:
            saved = json.loads(meta_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            saved = {}
        reusable = (saved.get("source_sha256") == fasta_hash
                    and saved.get("sequences") == n_fasta
                    and saved.get("diamond") == version)
    if reusable:
        if _db_sequences(db_prefix) == n_fasta:
            return db_prefix
        reusable = False
    if dmnd.exists():
        dmnd.unlink()
    if meta_path.exists():
        meta_path.unlink()
    cmd = ["diamond", "makedb", "--in", str(features_fasta),
           "--db", str(db_prefix), "--threads", str(max(1, int(threads))),
           "--quiet"]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        raise RuntimeError(f"diamond makedb falló: {r.stderr[-1200:]}")
    got = _db_sequences(db_prefix)
    if got != n_fasta:
        raise RuntimeError(
            f"La base DIAMOND tiene {got} secuencias; se esperaban {n_fasta}")
    meta_path.write_text(json.dumps(expected, indent=2, sort_keys=True) + "\n",
                         encoding="utf-8")
    return db_prefix


def run_diamond(fasta: Path, db_prefix: Path, m8: Path, *,
                threads: int = 2, min_identity: float = 30.0,
                max_evalue: float = 1e-10, max_target_seqs: int = 1000) -> None:
    """DIAMOND blastp con los parámetros de PredicTF (--genes)."""
    m8.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "diamond", "blastp",
        "-q", str(fasta),
        "-d", str(db_prefix),
        "-o", str(m8),
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length",
        "qstart", "qend", "sstart", "send", "evalue", "bitscore",
        "qlen", "slen",
        "--max-target-seqs", str(max(1, int(max_target_seqs))),
        "--max-hsps", "1",
        "--id", str(min_identity),
        "--evalue", str(max_evalue),
        "--sensitive",
        "--threads", str(max(1, int(threads))),
        "--quiet",
    ]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=7200)
    if r.returncode != 0:
        raise RuntimeError(f"diamond blastp falló: {r.stderr[-1200:]}")


def read_alignments(m8: Path, columns: dict[str, int], lengths: dict[str, int],
                    *, min_identity: float = 30.0,
                    max_evalue: float = 1e-10,
                    min_coverage: float = 0.8
                    ) -> tuple[dict[str, dict[str, float]],
                               dict[str, dict], dict]:
    """Lee el m8 y aplica los filtros de PredicTF.

    Devuelve ``hits[query][feature] = max(bitscore)`` y el mejor hit global de
    cada query. Los sujetos que no sean columnas del modelo se ignoran (las 8
    secuencias extra de features.fasta).
    """
    hits: dict[str, dict[str, float]] = {}
    best: dict[str, dict] = {}
    stats = {"rows": 0, "kept": 0, "ignored_subject": 0,
             "bad_identity": 0, "bad_evalue": 0, "bad_coverage": 0}
    if not m8.exists():
        raise FileNotFoundError(m8)
    with m8.open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 12:
                continue
            stats["rows"] += 1
            q, s = row[0], row[1]
            if s not in columns:
                stats["ignored_subject"] += 1
                continue
            try:
                pident = float(row[2])
                aln_len = int(float(row[3]))
                evalue = float(row[8])
                bitscore = float(row[9])
            except ValueError:
                continue
            ref_len = lengths.get(s, 0)
            if pident < min_identity:
                stats["bad_identity"] += 1
                continue
            if evalue > max_evalue:
                stats["bad_evalue"] += 1
                continue
            if not ref_len or aln_len / ref_len < min_coverage:
                stats["bad_coverage"] += 1
                continue
            stats["kept"] += 1
            qhits = hits.setdefault(q, {})
            if bitscore > qhits.get(s, float("-inf")):
                qhits[s] = bitscore
            old = best.get(q)
            if old is None or bitscore > old["bitscore"]:
                best[q] = {"hit": s, "pident": pident, "length": aln_len,
                           "evalue": evalue, "bitscore": bitscore}
    return hits, best, stats


# ---------------------------------------------------------------------------
# Matriz / red
# ---------------------------------------------------------------------------
def build_matrix(query_ids: list[str], hits: dict[str, dict[str, float]],
                 feature_to_idx: dict[str, int]) -> np.ndarray:
    """Matriz densa query x feature con bitscores; 0 si no hay hit."""
    X = np.zeros((len(query_ids), len(feature_to_idx)), dtype=np.float64)
    for i, q in enumerate(query_ids):
        for feat, score in hits.get(q, {}).items():
            idx = feature_to_idx.get(feat)
            if idx is not None:
                X[i, idx] = float(score)
    return X


def forward(X: np.ndarray, model: dict) -> np.ndarray:
    """Forward pass numpy: ReLU en capas ocultas, softmax estable al final."""
    h = np.asarray(X, dtype=np.float64)
    for name in HIDDEN_LAYERS:
        W, b = model[name]
        h = np.maximum(0.0, h @ np.asarray(W, dtype=np.float64)
                       + np.asarray(b, dtype=np.float64))
    W, b = model[OUTPUT_LAYER]
    z = h @ np.asarray(W, dtype=np.float64) + np.asarray(b, dtype=np.float64)
    z = z - np.max(z, axis=1, keepdims=True)
    e = np.exp(z)
    return e / np.sum(e, axis=1, keepdims=True)


def predict_batches(query_ids: list[str], hits: dict[str, dict[str, float]],
                    feature_to_idx: dict[str, int], model: dict, *,
                    batch_size: int = 10000) -> dict[str, np.ndarray]:
    """Normaliza y predice por lotes, como DeepARG (chunks de 10000)."""
    probas: dict[str, np.ndarray] = {}
    ids = sorted(query_ids)
    for start in range(0, len(ids), batch_size):
        chunk = ids[start:start + batch_size]
        X = build_matrix(chunk, hits, feature_to_idx)
        X = MinMaxScaler().fit_transform(X)
        p = forward(X, model)
        for q, row in zip(chunk, p):
            probas[q] = row
    return probas


def rows_for_output(query_ids: list[str], hits: dict[str, dict[str, float]],
                    best: dict[str, dict], probas: dict[str, np.ndarray],
                    y_rev: dict[int, str], *, min_prob: float = 0.8
                    ) -> list[dict[str, str]]:
    """Una fila por query; las que no alinean quedan como no-TF/unclassified."""
    rows: list[dict[str, str]] = []
    for q in query_ids:
        p = probas.get(q)
        b = best.get(q, {})
        if p is None:
            rows.append({
                "protein_id": q, "tf": "false", "score": "0",
                "source": "PredicTF", "tf_class": CLASS_UNKNOWN,
                "class_score": "0", "top2_class": "", "top2_score": "",
                "n_features_hit": str(len(hits.get(q, {}))),
                "best_hit": b.get("hit", ""),
                "best_pident": _fmt(b.get("pident")),
                "best_bitscore": _fmt(b.get("bitscore")),
                "best_evalue": _fmt(b.get("evalue")),
            })
            continue
        order = np.argsort(-p, kind="stable")
        top1, top2 = int(order[0]), int(order[1])
        score = float(p[top1])
        rows.append({
            "protein_id": q,
            "tf": "true" if score >= min_prob else "false",
            "score": f"{score:.8f}",
            "source": "PredicTF",
            "tf_class": y_rev.get(top1, CLASS_UNKNOWN),
            "class_score": f"{score:.8f}",
            "top2_class": y_rev.get(top2, CLASS_UNKNOWN),
            "top2_score": f"{float(p[top2]):.8f}",
            "n_features_hit": str(len(hits.get(q, {}))),
            "best_hit": b.get("hit", ""),
            "best_pident": _fmt(b.get("pident")),
            "best_bitscore": _fmt(b.get("bitscore")),
            "best_evalue": _fmt(b.get("evalue")),
        })
    return rows


def _fmt(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(COLUMNS), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(row)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="PredicTF en Python 3 (numpy) con alineamientos DIAMOND.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--genome", required=True,
                    help="Nombre del genoma; solo se usa para la ruta de salida.")
    ap.add_argument("--fasta", required=True, type=Path,
                    help="Proteoma/set en aminoácidos (FASTA).")
    ap.add_argument("--model-dir", type=Path, default=DEFAULT_MODEL_DIR,
                    help="Directorio con model_LS.pkl y metadata_LS.pkl.")
    ap.add_argument("--features-fasta", type=Path, default=DEFAULT_FEATURES,
                    help="BacTFDB features.fasta.")
    ap.add_argument("--gene-lengths", type=Path, default=None,
                    help="features.gene.length (por defecto junto al FASTA).")
    ap.add_argument("--db-dir", type=Path, default=DEFAULT_DB_DIR,
                    help="Directorio de la base DIAMOND de features.")
    ap.add_argument("--out", type=Path, default=None,
                    help="TSV de salida (por defecto data/tf_external/predicTF/<genome>.tsv).")
    ap.add_argument("--threads", type=int, default=2,
                    help="Hilos para DIAMOND.")
    ap.add_argument("--min-prob", type=float, default=0.8,
                    help="Umbral de probabilidad softmax para tf=true.")
    ap.add_argument("--min-identity", type=float, default=30.0,
                    help="Identidad mínima de alineamiento (%%).")
    ap.add_argument("--max-evalue", type=float, default=1e-10,
                    help="E-value máximo de alineamiento.")
    ap.add_argument("--min-coverage", type=float, default=0.8,
                    help="Cobertura mínima respecto a la feature de referencia.")
    ap.add_argument("--max-target-seqs", type=int, default=1000,
                    help="Máximo de alineamientos DIAMOND por query.")
    ap.add_argument("--batch-size", type=int, default=10000,
                    help="Queries por lote para MinMaxScaler (original: 10000).")
    ap.add_argument("--force-db", action="store_true",
                    help="Reconstruir la base DIAMOND aunque exista.")
    ap.add_argument("--keep-alignments", type=Path, default=None,
                    help="Guardar el m8 de DIAMOND en esta ruta.")
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.batch_size < 1:
        raise SystemExit("--batch-size debe ser >= 1")
    fasta_path: Path = args.fasta
    out = args.out or (DEFAULT_OUT_DIR / f"{args.genome}.tsv")
    gene_lengths = (args.gene_lengths or
                    args.features_fasta.parent / "features.gene.length")

    fasta = read_fasta(fasta_path)
    if not fasta:
        raise SystemExit(f"FASTA vacío: {fasta_path}")
    meta_bundle = load_metadata(args.model_dir)
    meta, model = meta_bundle["metadata"], meta_bundle["model"]
    validate_model(meta, model)
    features = list(meta["features"])
    y_rev = {int(k): str(v) for k, v in dict(meta["Y_rev"]).items()}
    ref = read_fasta(args.features_fasta)
    feat_to_idx = feature_index(meta, ref)
    lengths = load_gene_lengths(gene_lengths, ref)
    missing_len = [f for f in features if not lengths.get(f)]
    if missing_len:
        raise SystemExit(
            f"Sin longitud para {len(missing_len)} features; ejemplo: "
            f"{missing_len[0]}")

    db_prefix = ensure_diamond_db(args.features_fasta, args.db_dir,
                                  threads=args.threads, force=args.force_db)
    if args.keep_alignments is not None:
        m8 = args.keep_alignments
        tmp = None
    else:
        tmp = tempfile.TemporaryDirectory(prefix="predicTF_")
        m8 = Path(tmp.name) / "hits.m8"
    try:
        run_diamond(fasta_path, db_prefix, m8, threads=args.threads,
                    min_identity=args.min_identity,
                    max_evalue=args.max_evalue,
                    max_target_seqs=args.max_target_seqs)
        hits, best, stats = read_alignments(
            m8, feat_to_idx, lengths,
            min_identity=args.min_identity,
            max_evalue=args.max_evalue,
            min_coverage=args.min_coverage)
    finally:
        if tmp is not None:
            tmp.cleanup()

    query_ids = list(fasta)
    active = sorted(hits)
    probas = predict_batches(active, hits, feat_to_idx, model,
                             batch_size=args.batch_size)
    rows = rows_for_output(query_ids, hits, best, probas, y_rev,
                           min_prob=args.min_prob)
    write_tsv(out, rows)
    called = sum(1 for r in rows if r["tf"] == "true")
    print(f"{args.genome}: {len(rows)} proteínas, {len(active)} con hit, "
          f"{called} tf=true (prob>={args.min_prob}) -> {out}")
    print("DIAMOND: " + ", ".join(f"{k}={v}" for k, v in stats.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
