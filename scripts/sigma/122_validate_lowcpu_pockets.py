#!/usr/bin/env python3
"""Valida las predicciones P2Rank de ``p2rank_lowcpu`` y su tabla agregada.

Sólo lee texto: no ejecuta P2Rank ni lanza trabajos pesados. Comprueba

- que cada accesión de ``queue.tsv`` tiene directorio y ``*_predictions.csv``;
- que cada CSV parsea con las 11 columnas de P2Rank y valores coherentes
  (rank consecutivo, ``probability`` en [0,1], ``sas_points``/``surf_atoms``
  positivos, ids de residuo y de átomo bien formados);
- que ``p2rank_lowcpu_pockets.tsv`` coincide fila a fila con los CSV;
- que ``p2rank_lowcpu_summary.json`` dice la verdad (incluidas las 191
  estructuras sin cavidad: ``without_pocket``).

Sale con código 1 si hay errores; avisos no cambian el código de salida.
"""
from __future__ import annotations
import argparse, csv, json, re, statistics
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]

PRED_COLS = 11
TSV_COLS = ["accession", "origin", "pdb", "pocket_id", "pocket_rank", "score",
            "probability", "sas_points", "surf_atoms", "residues"]
RESIDUE_RE = re.compile(r"^[A-Za-z0-9]+_-?\d+$")


def parse_pocket_csv(path: Path) -> list[list[str]]:
    """Filas de pocket de un ``*_predictions.csv``, sin cabecera."""
    rows: list[list[str]] = []
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        for fields in csv.reader(fh, skipinitialspace=True):
            fields = [f.strip() for f in fields]
            if not any(fields):
                continue
            if fields[0].lower() == "name":
                continue
            rows.append(fields)
    return rows


def _quantiles(values: list[float]) -> dict:
    if not values:
        return {}
    vs = sorted(values)
    def q(p: float) -> float:
        idx = (len(vs) - 1) * p
        lo, hi = int(idx), min(int(idx) + 1, len(vs) - 1)
        return round(vs[lo] + (vs[hi] - vs[lo]) * (idx - lo), 3)
    return {"min": round(vs[0], 3), "p25": q(0.25), "median": q(0.5),
            "p75": q(0.75), "max": round(vs[-1], 3),
            "mean": round(statistics.fmean(vs), 3)}


def validate(root: Path) -> dict:
    """Devuelve el informe de validación de ``root`` (no escribe nada)."""
    errors: list[str] = []
    warnings: list[str] = []
    qpath, tpath = root / "queue.tsv", root / "p2rank_lowcpu_pockets.tsv"
    spath = root / "p2rank_lowcpu_summary.json"
    report: dict = {"root": str(root), "errors": errors, "warnings": warnings}

    if not qpath.is_file():
        errors.append(f"falta {qpath.name}")
        report["ok"] = False
        return report
    queue_rows = list(csv.DictReader(qpath.open(), delimiter="\t"))
    queue = {r["accession"]: r for r in queue_rows}
    if len(queue) != len(queue_rows):
        errors.append(f"accesiones duplicadas en queue.tsv: "
                      f"{len(queue_rows) - len(queue)} filas de más")

    dirs = {p.name: p for p in root.iterdir() if p.is_dir()}
    missing_dir = sorted(set(queue) - set(dirs))
    extra_dir = sorted(set(dirs) - set(queue))
    if missing_dir:
        errors.append(f"{len(missing_dir)} accesiones de la cola sin directorio: "
                      f"{missing_dir[:5]}")
    if extra_dir:
        errors.append(f"{len(extra_dir)} directorios fuera de la cola: {extra_dir[:5]}")

    # --- CSV por estructura -------------------------------------------------
    file_rows: dict[tuple[str, str], list[str]] = {}
    with_pocket, without_pocket = [], []
    missing_pred, multi_pred = [], []
    scores, probs = [], []
    for acc in sorted(set(queue) & set(dirs)):
        preds = sorted(dirs[acc].glob("*_predictions.csv"))
        if not preds:
            missing_pred.append(acc)
            continue
        if len(preds) > 1:
            multi_pred.append(acc)
        try:
            pockets = parse_pocket_csv(preds[0])
        except Exception as exc:  # noqa: BLE001
            errors.append(f"{acc}: CSV ilegible ({exc})")
            continue
        if not pockets:
            without_pocket.append(acc)
            continue
        with_pocket.append(acc)
        for i, f in enumerate(pockets, 1):
            where = f"{acc} pocket#{i}"
            if len(f) != PRED_COLS:
                errors.append(f"{where}: {len(f)} columnas, se esperaban {PRED_COLS}")
                continue
            try:
                rank = int(f[1]); score = float(f[2]); prob = float(f[3])
                sas = int(f[4]); satoms = int(f[5])
                floats = [float(f[6]), float(f[7]), float(f[8])]
            except ValueError:
                errors.append(f"{where}: valor no numérico ({f[1]}, {f[2]}, {f[3]})")
                continue
            if rank != i:
                errors.append(f"{where}: rank={rank}, se esperaba {i}")
            if f[0] != f"pocket{rank}":
                warnings.append(f"{where}: id '{f[0]}' no casa con rank {rank}")
            if not 0.0 <= prob <= 1.0:
                errors.append(f"{where}: probability={prob} fuera de [0,1]")
            if sas <= 0 or satoms <= 0:
                errors.append(f"{where}: sas_points={sas} surf_atoms={satoms} no positivos")
            if not all(abs(x) < 1e6 for x in floats):
                errors.append(f"{where}: centro fuera de rango {floats}")
            residues = f[9].split() if f[9] else []
            if not residues:
                errors.append(f"{where}: sin residue_ids")
            bad_res = [r for r in residues if not RESIDUE_RE.match(r)]
            if bad_res:
                errors.append(f"{where}: residuos mal formados {bad_res[:3]}")
            atom_ids = f[10].split() if f[10] else []
            if len(atom_ids) != satoms:
                errors.append(f"{where}: {len(atom_ids)} surf_atom_ids != surf_atoms={satoms}")
            file_rows[(acc, str(rank))] = [acc, queue[acc].get("origin", ""),
                                           queue[acc].get("pdb", ""), f[0], str(rank),
                                           f"{score:.2f}", f"{prob:.3f}",
                                           str(sas), str(satoms), f[9]]
            scores.append(score); probs.append(prob)
    if missing_pred:
        errors.append(f"{len(missing_pred)} estructuras sin *_predictions.csv: "
                      f"{missing_pred[:5]}")
    if multi_pred:
        warnings.append(f"{len(multi_pred)} estructuras con más de un CSV "
                        f"(se usa el primero): {multi_pred[:5]}")

    per_struct = Counter(acc for acc, _ in file_rows)
    report["structures"] = {
        "queue": len(queue), "dirs": len(dirs),
        "with_pocket": len(with_pocket), "without_pocket": len(without_pocket),
        "missing_dir": len(missing_dir), "missing_prediction": len(missing_pred),
        "multi_prediction": len(multi_pred),
    }
    report["pockets"] = {
        "rows": len(file_rows), "structures": len(per_struct),
        "mean_per_structure": round(len(file_rows) / len(per_struct), 2) if per_struct else 0.0,
        "max_per_structure": max(per_struct.values()) if per_struct else 0,
    }
    report["scores"] = {"score": _quantiles(scores), "probability": _quantiles(probs)}

    # --- tabla agregada -----------------------------------------------------
    if not tpath.is_file():
        errors.append(f"falta {tpath.name}")
        report["aggregate"] = {"matches_files": False}
        report["ok"] = not errors
        return report
    agg = list(csv.DictReader(tpath.open(), delimiter="\t"))
    if agg and list(agg[0]) != TSV_COLS:
        errors.append(f"{tpath.name}: columnas {list(agg[0])} != {TSV_COLS}")
    agg_keys = Counter((r["accession"], r.get("pocket_rank", "")) for r in agg)
    dup = [k for k, v in agg_keys.items() if v > 1]
    if dup:
        errors.append(f"{tpath.name}: {len(dup)} claves duplicadas, p.ej. {dup[:3]}")
    only_tsv = sorted(set(agg_keys) - set(file_rows))
    only_files = sorted(set(file_rows) - set(agg_keys))
    if only_tsv:
        errors.append(f"{len(only_tsv)} filas del TSV no están en los CSV: {only_tsv[:3]}")
    if only_files:
        errors.append(f"{len(only_files)} pockets de los CSV no están en el TSV: {only_files[:3]}")
    agg_map = {(r["accession"], r.get("pocket_rank", "")): r for r in agg}
    mismatch = []
    for key in set(agg_keys) & set(file_rows):
        row = agg_map[key]
        want = file_rows[key]
        for col, w in zip(TSV_COLS, want):
            got = row.get(col, "")
            if col in ("score", "probability"):
                try:
                    if abs(float(got) - float(w)) > 1e-6:
                        mismatch.append(f"{key}: {col}={got} != {w}")
                        break
                except ValueError:
                    mismatch.append(f"{key}: {col}={got!r} no numérico")
                    break
            elif got != w:
                mismatch.append(f"{key}: {col}={got!r} != {w!r}")
                break
    if mismatch:
        errors.append(f"{len(mismatch)} filas del TSV no coinciden con su CSV: {mismatch[:3]}")
    tsv_accs = {r["accession"] for r in agg}
    if tsv_accs != set(with_pocket):
        errors.append(f"accesiones del TSV ({len(tsv_accs)}) != con pocket "
                      f"({len(with_pocket)}); faltan {sorted(set(with_pocket) - tsv_accs)[:3]}")
    report["aggregate"] = {
        "rows": len(agg),
        "matches_files": not (only_tsv or only_files or mismatch or dup),
        "structures": len(tsv_accs),
        "without_pocket_absent": not (tsv_accs & set(without_pocket)),
    }
    if tsv_accs & set(without_pocket):
        errors.append("estructuras sin cavidad aparecen en el TSV")

    # --- resumen ------------------------------------------------------------
    if not spath.is_file():
        errors.append(f"falta {spath.name}")
    else:
        try:
            summ = json.loads(spath.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            errors.append(f"{spath.name}: JSON inválido ({exc})")
            summ = {}
        want = {"structures_done": len(with_pocket) + len(without_pocket),
                "with_pocket": len(with_pocket),
                "without_pocket": len(without_pocket),
                "pocket_rows": len(file_rows)}
        for k, v in want.items():
            if k in summ and summ[k] != v:
                errors.append(f"{spath.name}: {k}={summ[k]} != {v}")
        if not summ:
            pass
        elif summ.get("origins") and dict(Counter(r["origin"] for r in agg)) != summ["origins"]:
            warnings.append(f"{spath.name}: 'origins' no coincide con el TSV")
        report["summary"] = {k: summ.get(k) for k in want}

    report["ok"] = not errors
    return report


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path,
                    default=ROOT / "data/sigma/structures/p2rank_lowcpu")
    ap.add_argument("--json", type=Path, default=None,
                    help="ruta del informe JSON (por defecto <root>/p2rank_lowcpu_validation.json)")
    a = ap.parse_args()
    rep = validate(a.root)
    out = a.json or (a.root / "p2rank_lowcpu_validation.json")
    out.write_text(json.dumps(rep, indent=1, ensure_ascii=False), encoding="utf-8")
    brief = {"ok": rep["ok"], "structures": rep.get("structures"),
             "pockets": rep.get("pockets"), "aggregate": rep.get("aggregate"),
             "errors": rep["errors"][:10], "n_errors": len(rep["errors"]),
             "warnings": rep["warnings"][:5], "out": str(out)}
    print(json.dumps(brief, indent=1, ensure_ascii=False))
    raise SystemExit(0 if rep["ok"] else 1)


if __name__ == "__main__":
    main()
