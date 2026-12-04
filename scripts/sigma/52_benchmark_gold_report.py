#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Consolida el benchmark TSS-sigma evaluado contra el gold curado.

Entradas:
  - ``data/sigma/gold/<genoma>/tss_sigma.tsv`` (verdad, solo genomas completos);
  - ``reports/sigma_benchmark/layers/<genoma>/layer_metrics.json`` y vecinos,
    producidos por ``scripts/sigma/50_eval_layers.py --gold-root ... --all``.

Salidas (en ``reports/sigma_benchmark/`` por defecto):
  - ``sigma_benchmark_gold.json``: reporte canónico, separado por genoma;
  - ``sigma_benchmark_gold.md``: reporte legible con tablas y límites;
  - ``confidence_<genoma>.tsv``: una fila por TSS con la confianza post-hoc.

El reporte principal NO mezcla golds parciales. Los directorios de gold que no
están declarados en ``schema.json`` se listan como excluidos y no se evalúan.

La calibración se calcula post-hoc con ``_confidence`` del módulo, a partir del
top-1 ya puntuado por ``50_eval_layers.py``. No se re-puntúa ni se descarga nada.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
import xml.etree.ElementTree as ET
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.sigma.sigma_annotator import (  # noqa: E402
    DEFAULT_MAX_P,
    DEFAULT_MIN_MARGIN,
    DEFAULT_MIN_Z,
    SIGMA_ORDER,
    _confidence,
    load_pwm_library,
)

VERSION = "1.0.0"
SIGMA_LABELS = tuple(SIGMA_ORDER)
CONFIDENCE_LABELS = (
    "sospecha_fuerte", "sospecha_media", "sospecha_baja", "sin_sospecha",
)
DATASETS = (
    {
        "id": "ecoli_k12",
        "name": "K-12",
        "species": "Escherichia coli K-12 MG1655",
        "source": "RegulonDB",
        "gold_rel": "data/sigma/gold/ecoli_k12/tss_sigma.tsv",
        "source_rel": "data/regulondb/gt/gt_promoters.tsv",
    },
    {
        "id": "subtilis",
        "name": "B. subtilis",
        "species": "Bacillus subtilis 168",
        "source": "DBTBS",
        "gold_rel": "data/sigma/gold/subtilis/tss_sigma.tsv",
        "source_rel": "data/dbtbs/gt_tss.tsv",
    },
)
BSU_MAP = {"A": "sigma70", "B": "sigma38", "D": "sigma28",
           "I": "sigma32", "L": "sigma54"}


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _read_tsv(path: Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _write_tsv(path: Path, rows: list[dict[str, Any]],
               columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([row.get(col, "") for col in columns])


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _rel(path: Path | str) -> str:
    try:
        return str(Path(path).resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def _num(value: Any, digits: int = 3) -> str:
    if value is None:
        return "—"
    return f"{float(value):.{digits}f}"


def _pct(value: Any, digits: int = 2) -> str:
    if value is None:
        return "—"
    return f"{100.0 * float(value):.{digits}f} %"


def _pp(value: Any, digits: int = 2) -> str:
    if value is None:
        return "—"
    return f"{100.0 * float(value):+.{digits}f} pp"


def _r(value: float | None, digits: int = 6) -> float | None:
    if value is None:
        return None
    return round(float(value), digits)


def _div(num: float, den: float) -> float | None:
    return (float(num) / float(den)) if den else None


# ---------------------------------------------------------------------------
# Gold e insumos
# ---------------------------------------------------------------------------
def gold_overview(gold_root: Path) -> dict[str, Any]:
    schema_path = gold_root / "schema.json"
    schema = json.loads(schema_path.read_text(encoding="utf-8"))
    declared = set(schema.get("genomes", {}))
    main_ids = {item["id"] for item in DATASETS}
    missing = main_ids - declared
    if missing:
        raise ValueError(f"el schema no declara los genomas principales: {missing}")

    files: dict[str, Any] = {}
    for item in DATASETS:
        path = gold_root / item["id"] / "tss_sigma.tsv"
        rows = _read_tsv(path)
        keys = {(r["contig"], int(r["pos"]), r["strand"], r["sigma"])
                for r in rows}
        tss_keys = {(r["contig"], int(r["pos"]), r["strand"]) for r in rows}
        if len(keys) != len(rows):
            raise ValueError(f"{item['id']}: clave primaria duplicada en gold")
        tss_counts = Counter((r["contig"], int(r["pos"]), r["strand"])
                             for r in rows)
        files[item["id"]] = {
            "path": _rel(path),
            "rows": len(rows),
            "unique_tss": len(tss_keys),
            "multi_sigma_tss": sum(1 for value in tss_counts.values()
                                   if value > 1),
            "sha256": _sha256(path),
            "sigma_counts": dict(sorted(Counter(r["sigma"] for r in rows).items())),
            "source_counts": dict(sorted(Counter(r["source"] for r in rows).items())),
            "confidence_counts": dict(sorted(
                Counter(r["confidence"] for r in rows).items())),
            "rows_with_gene": sum(1 for r in rows if r["gene"]),
            "rows_with_pmid": sum(1 for r in rows if r["pmid"]),
        }

    partials = []
    for path in sorted(gold_root.glob("*/tss_sigma.tsv")):
        genome = path.parent.name
        if genome in declared:
            continue
        rows = _read_tsv(path)
        partials.append({
            "genome_id": genome,
            "path": _rel(path),
            "rows": len(rows),
            "unique_tss": len({(r.get("contig"), r.get("pos"), r.get("strand"))
                               for r in rows}),
            "evaluated": False,
            "reason": ("no declarado completo en data/sigma/gold/schema.json; "
                       "50_eval_layers.py --all lo omite"),
        })

    return {
        "root": _rel(gold_root),
        "schema_version": schema.get("version"),
        "snapshot_date": schema.get("snapshot_date"),
        "declared_complete_genomes": sorted(declared),
        "files": files,
        "partial_golds_excluded": partials,
        "excluded_rows_total": sum(p["rows"] for p in partials),
        "total_rows": sum(f["rows"] for f in files.values()),
    }


def _valid_k12(row: dict[str, str]) -> bool:
    try:
        pos = int(float((row.get("tss") or "").strip()))
    except (TypeError, ValueError):
        return False
    return pos > 0 and (row.get("strand") or "").strip() in {"+", "-"}


def source_funnel(dataset: dict[str, Any], gold_rows: int,
                  gold_tss: int, gold_multi: int) -> dict[str, Any]:
    path = ROOT / dataset["source_rel"]
    rows = _read_tsv(path)
    six = set(SIGMA_LABELS)
    if dataset["id"] == "ecoli_k12":
        raw = [(r.get("sigma_factor") or "").strip() for r in rows]
        labelled = [r for r, s in zip(rows, raw) if s in six]
        labelled_valid = [r for r in labelled if _valid_k12(r)]
        keys = {(int(float(r["tss"])), r["strand"].strip(), r["sigma_factor"].strip())
                for r in labelled_valid}
        unlabeled = sum(1 for s in raw if not s)
        sigma19 = sum(1 for s in raw if s == "sigma19")
        mapped_valid = len(keys)
        duplicate = len(labelled_valid) - mapped_valid
        invalid = len(labelled) - len(labelled_valid)
        no_pwm = sigma19
        unlabeled_valid = sum(1 for r, s in zip(rows, raw)
                              if not s and _valid_k12(r))
        unlabeled_invalid = unlabeled - unlabeled_valid
        eligible = len(labelled)
    else:
        raw = [(r.get("sigma") or "").strip() for r in rows]
        mapped = [r for r, s in zip(rows, raw) if s in BSU_MAP]
        mapped_valid = [r for r in mapped
                        if _valid_k12({"tss": r.get("pos"),
                                       "strand": r.get("strand")})]
        keys = {(int(float(r["pos"])), r["strand"].strip(),
                 BSU_MAP[r["sigma"].strip()]) for r in mapped_valid}
        unlabeled = sum(1 for s in raw if s in {"", "?"})
        no_pwm = sum(1 for s in raw if s and s not in BSU_MAP and s != "?")
        invalid = len(mapped) - len(mapped_valid)
        duplicate = len(mapped_valid) - len(keys)
        unlabeled_valid = unlabeled
        unlabeled_invalid = 0
        eligible = len(mapped)

    total = len(rows)
    return {
        "source_path": dataset["source_rel"],
        "rows_source": total,
        "eligible_rows_with_pwm": eligible,
        "rows_invalid_coordinate": invalid,
        "rows_unlabeled": unlabeled,
        "unlabeled_with_valid_coordinate": unlabeled_valid,
        "unlabeled_without_valid_coordinate": unlabeled_invalid,
        "no_pwm_rows": no_pwm,
        "duplicate_primary_key_collapsed": duplicate,
        "gold_rows": gold_rows,
        "gold_unique_tss": gold_tss,
        "excluded_rows_total": total - gold_rows,
        "coverage_gold_over_source": _r(_div(gold_rows, total)),
        "coverage_gold_over_eligible": _r(_div(gold_rows, eligible)),
        "no_pwm_over_source": _r(_div(no_pwm, total)),
        "unlabeled_over_source": _r(_div(unlabeled, total)),
        "note": ("el gold conserva solo TSS con coordenada válida y sigma con "
                 "PWM; las filas excluidas son no evaluables, no negativos"),
    }


def inputs_block(gold_root: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    overview = gold_overview(gold_root)
    pwms = load_pwm_library(ROOT / "data")
    pwm_path = ROOT / "data" / "regulondb" / "gt" / "promoter_pwms.tsv"
    pwm_block = {
        "path": _rel(pwm_path),
        "sha256": _sha256(pwm_path),
        "sigmas": sorted(pwms),
        "n": len(pwms),
    }
    return overview, pwm_block


# ---------------------------------------------------------------------------
# Capa 3, confianza y calibración
# ---------------------------------------------------------------------------
def _inventory_for(genome: str) -> set[str]:
    """Tipos sigma del inventario, con el alias sigmaE -> sigma24.

    Replica ``_inventory_for_confidence`` de ``30_validate_sigma.py``; la
    columna ``inventory`` de ``50_eval_layers.py`` no aplica ese alias.
    """
    path = ROOT / "data" / "sigma" / genome / "sigma_factors.tsv"
    out: set[str] = set()
    if not path.exists():
        return out
    for row in _read_tsv(path):
        sigma = (row.get("sigma_type") or "").strip()
        if sigma == "sigmaE":
            sigma = "sigma24"
        if sigma in SIGMA_LABELS:
            out.add(sigma)
    return out


def confidence_rows(preds: list[dict[str, str]],
                    feats: list[dict[str, str]],
                    inventory: set[str]
                    ) -> tuple[list[dict[str, Any]], int]:
    top1: dict[tuple[str, str, str], dict[str, str]] = {}
    for row in feats:
        if row.get("is_top1") == "yes":
            top1[(row["contig"], row["tss"], row["strand"])] = row
    out: list[dict[str, Any]] = []
    missing = 0
    for pred in preds:
        key = (pred["contig"], pred["tss"], pred["strand"])
        feat = top1.get(key)
        if feat is None:
            missing += 1
            continue
        pvalue = float(feat["pvalue"])
        z = float(feat["z"])
        margin = float(feat["margin"])
        inv = pred["pred_top1"] in inventory
        confidence, label, score = _confidence(
            pvalue, z, margin, inv, False, "not_available",
            DEFAULT_MAX_P, DEFAULT_MIN_Z, DEFAULT_MIN_MARGIN,
        )
        true_sigmas = [s for s in pred["true_sigmas"].split(",") if s]
        out.append({
            "genome": feat["genome"],
            "contig": pred["contig"],
            "tss": int(pred["tss"]),
            "strand": pred["strand"],
            "true_sigmas": true_sigmas,
            "n_true": int(pred["n_true"]),
            "pred_top1": pred["pred_top1"],
            "pred_top3": [s for s in pred["pred_top3"].split(",") if s],
            "class": pred["class"],
            "correct_top1": pred["class"] in {"correct", "hit_one_of_multi"},
            "pred_z": z,
            "pred_pvalue": pvalue,
            "pred_margin": margin,
            "inventory": inv,
            "confidence": confidence,
            "confidence_label": label,
            "confidence_score": score,
        })
    return out, missing


def _stats(rows: list[dict[str, Any]]) -> dict[str, Any]:
    n = len(rows)
    correct = sum(1 for r in rows if r["correct_top1"])
    mean_score = sum(r["confidence_score"] for r in rows) / n if n else None
    accuracy = _div(correct, n)
    return {
        "n": n,
        "correct": correct,
        "accuracy": _r(accuracy),
        "mean_confidence_score": _r(mean_score),
        "gap": _r(accuracy - mean_score)
        if accuracy is not None and mean_score is not None else None,
    }


def calibration(rows: list[dict[str, Any]]) -> dict[str, Any]:
    if not rows:
        return {"status": "not_available", "reason": "sin predicciones"}
    by_label: dict[str, Any] = {}
    for label in CONFIDENCE_LABELS:
        subset = [r for r in rows if r["confidence_label"] == label]
        if subset:
            item = _stats(subset)
            item["share_of_evaluable"] = _r(len(subset) / len(rows))
            by_label[label] = item

    score_bins = [(0.0, 0.2), (0.2, 0.4), (0.4, 0.6),
                  (0.6, 0.8), (0.8, 1.0001)]
    by_score = []
    for low, high in score_bins:
        subset = [r for r in rows if low <= r["confidence_score"] < high]
        if not subset:
            continue
        item = _stats(subset)
        item.update({"low": low, "high": min(high, 1.0)})
        by_score.append(item)

    z_bins = [(-math.inf, 1.0), (1.0, 2.0), (2.0, 3.0),
              (3.0, 4.0), (4.0, math.inf)]
    by_z = []
    for low, high in z_bins:
        subset = [r for r in rows if low <= r["pred_z"] < high]
        if not subset:
            continue
        item = _stats(subset)
        item.update({
            "low": None if math.isinf(low) else low,
            "high": None if math.isinf(high) else high,
        })
        by_z.append(item)

    total = len(rows)
    ece = sum((item["n"] / total) * abs(item["gap"] or 0.0)
              for item in by_score)
    brier = sum((r["confidence_score"] - int(r["correct_top1"])) ** 2
                for r in rows) / total
    return {
        "status": "available",
        "n": total,
        "method": ("_confidence(p, z, margin, inv, pathway=False, "
                   "expr='not_available') sobre el top-1 ya puntuado"),
        "by_confidence_label": by_label,
        "by_score_bin": by_score,
        "by_z_bin": by_z,
        "expected_calibration_error": _r(ece),
        "brier_score": _r(brier),
        "score_is_probability": False,
        "note": ("confidence_score es una heurística del módulo, no una "
                 "probabilidad calibrada; ECE/Brier son diagnósticos. "
                 "K-12 usa inventario sigma con alias sigmaE→sigma24; "
                 "B. subtilis no tiene inventario, por eso no alcanza "
                 "sospecha_media. No hay ruta ni expresión."),
    }


def confusion_single(rows: list[dict[str, Any]]) -> dict[str, Any]:
    single = [r for r in rows if r["n_true"] == 1]
    labels = list(SIGMA_LABELS)
    index = {label: i for i, label in enumerate(labels)}
    matrix = [[0 for _ in labels] for _ in labels]
    for row in single:
        truth = row["true_sigmas"][0]
        pred = row["pred_top1"]
        if truth in index and pred in index:
            matrix[index[truth]][index[pred]] += 1
    return {
        "labels": labels,
        "matrix": matrix,
        "row_totals": {label: sum(matrix[i]) for i, label in enumerate(labels)},
        "col_totals": {label: sum(matrix[i][j] for i in range(len(labels)))
                       for j, label in enumerate(labels)},
        "n_single": len(single),
        "n_multi_excluded": len(rows) - len(single),
        "note": ("solo TSS con una etiqueta; los TSS multietiqueta se reportan "
                 "aparte porque un top-1 no puede cubrir varios sigma"),
    }


def multi_stats(rows: list[dict[str, Any]]) -> dict[str, Any]:
    multi = [r for r in rows if r["n_true"] > 1]
    if not multi:
        return {"n_multi": 0, "status": "not_applicable"}
    top3_any = sum(1 for r in multi
                   if set(r["pred_top3"]) & set(r["true_sigmas"]))
    top3_all = sum(1 for r in multi
                   if set(r["true_sigmas"]) <= set(r["pred_top3"]))
    return {
        "n_multi": len(multi),
        "top1_hit_one_of_multi": sum(
            1 for r in multi if r["class"] == "hit_one_of_multi"),
        "top1_exact_all_labels": 0,
        "top3_any": top3_any,
        "top3_all": top3_all,
        "mean_n_true": _r(sum(r["n_true"] for r in multi) / len(multi)),
        "note": ("un top-1 no puede expresar varios sigma; 'exacto con todos' "
                 "es 0 por construcción"),
    }


def per_sigma_table(metrics: dict[str, Any],
                    preds: list[dict[str, str]]) -> dict[str, Any]:
    pred_counts = Counter(p["pred_top1"] for p in preds)
    out: dict[str, Any] = {}
    for sigma in SIGMA_LABELS:
        item = metrics["per_sigma"].get(sigma)
        predicted = pred_counts.get(sigma, 0)
        if item is None:
            out[sigma] = {
                "support": 0,
                "tp": 0,
                "fp": predicted,
                "fn": 0,
                "precision": 0.0 if predicted else None,
                "recall": None,
                "f1": None,
                "predicted_top1": predicted,
                "definition": ("clase sin apoyo en el gold; si hay "
                               "predicciones son falsos positivos"),
            }
            continue
        out[sigma] = {
            **item,
            "predicted_top1": predicted,
            "precision": _r(item["precision"]),
            "recall": _r(item["recall"]),
            "f1": _r(item["f1"]),
            "definition": ("top-1 para TSS de una etiqueta; top-3 para TSS "
                           "multietiqueta"),
        }
    return out


def dataset_result(item: dict[str, Any], layers_dir: Path,
                   gold_files: dict[str, Any]) -> dict[str, Any]:
    genome = item["id"]
    layer_dir = layers_dir / genome
    metrics = json.loads((layer_dir / "layer_metrics.json").read_text(
        encoding="utf-8"))
    preds = _read_tsv(layer_dir / "layer_predictions.tsv")
    feats = _read_tsv(layer_dir / "layer_sigma_features.tsv")
    if metrics.get("source") != "gold":
        raise ValueError(f"{genome}: layer_metrics no declara source=gold")
    if metrics.get("genome") != genome:
        raise ValueError(f"{genome}: layer_metrics de otro genoma")

    conf, missing = confidence_rows(preds, feats, _inventory_for(genome))
    gold = gold_files[genome]
    l0 = metrics["layer0_data"]
    l1 = metrics["layer1_localization"]
    l3 = metrics["layer3_assignment"]
    n_eval = l3["n_evaluable"]
    if n_eval != len(conf):
        raise ValueError(f"{genome}: {n_eval} evaluables vs {len(conf)} confianzas")

    classes = metrics["classes"]
    correct_top1 = classes.get("correct", 0) + classes.get("hit_one_of_multi", 0)
    correct_top3 = n_eval - classes.get("missed", 0)
    accuracy = {
        "n_evaluable": n_eval,
        "n_top1_correct": correct_top1,
        "n_top3_any_correct": correct_top3,
        "top1": _r(l3["top1_accuracy"]),
        "top3_any": _r(l3["top3_any"]),
        "top3_all": _r(l3["top3_all"]),
        "single_top1": _r(l3["single_top1"]),
        "multi_top1_any": _r(l3["multi_top1_any"]),
        "multi_exact_top1": _r(l3["multi_exact_top1"]),
        "majority_class": l3["majority_class"],
        "majority_baseline": _r(l3["majority_baseline"]),
        "gain_over_majority": _r(l3["top1_accuracy"] - l3["majority_baseline"]),
    }

    coverage = {
        "gold_rows": gold["rows"],
        "gold_unique_tss": gold["unique_tss"],
        "gold_multi_sigma_tss": gold["multi_sigma_tss"],
        "evaluated_tss": n_eval,
        "coverage_over_gold_tss": _r(_div(n_eval, gold["unique_tss"])),
        "sequence_coverage": _r(l0["coverage_sequence"]),
        "non_evaluable_in_gold": {
            "unlabeled": l0["n_unlabeled"],
            "no_pwm": l0["n_no_pwm"],
            "missing_sequence": l0["n_missing_sequence"],
            "total": (l0["n_unlabeled"] + l0["n_no_pwm"]
                      + l0["n_missing_sequence"]),
        },
        "source_funnel": source_funnel(
            item, gold["rows"], gold["unique_tss"], gold["multi_sigma_tss"]),
    }

    cal = calibration(conf)
    result = {
        "genome_id": genome,
        "name": item["name"],
        "species": item["species"],
        "gold_source": item["source"],
        "config": metrics["config"],
        "coverage": coverage,
        "accuracy": accuracy,
        "per_sigma": per_sigma_table(metrics["layer3_assignment"], preds),
        "confusion_single_label": confusion_single(conf),
        "multi_label": multi_stats(conf),
        "classes": dict(classes),
        "confidence_calibration": cal,
        "layer1_localization": {
            "n": l1["n"],
            "n_supported": l1["n_supported"],
            "frac_supported": _r(l1["frac_supported"]),
            "note": l1["note"],
        },
        "layer2_motif": {
            sigma: {
                "n": value["n"],
                "supported": value["supported"],
                "pct_supported": _r(value["pct_supported"]),
                "median_pct_decoy": _r(value["median_pct_decoy"]),
            }
            for sigma, value in metrics["layer2_motif"].items()
        },
        "confidence_rows_without_top1_feature": missing,
        "confidence_tsv": f"confidence_{genome}.tsv",
    }
    return result, conf


# ---------------------------------------------------------------------------
# Markdown
# ---------------------------------------------------------------------------
def _table(headers: list[str], rows: list[list[Any]]) -> str:
    lines = ["| " + " | ".join(headers) + " |",
             "|" + "|".join(["---"] * len(headers)) + "|"]
    for row in rows:
        lines.append("| " + " | ".join(str(cell) for cell in row) + " |")
    return "\n".join(lines)


def _dataset_md(result: dict[str, Any]) -> list[str]:
    name = result["name"]
    cov = result["coverage"]
    acc = result["accuracy"]
    src = cov["source_funnel"]
    lines = [f"## {name} (`{result['genome_id']}`)", ""]
    lines += [
        _table(
            ["métrica", "valor"],
            [
                ["Gold (filas TSS–sigma)", f"{cov['gold_rows']:,}"],
                ["Gold (TSS únicos)", f"{cov['gold_unique_tss']:,}"],
                ["TSS multietiqueta", f"{cov['gold_multi_sigma_tss']:,}"],
                ["TSS evaluados", f"{cov['evaluated_tss']:,}"],
                ["Cobertura sobre TSS del gold", _pct(cov["coverage_over_gold_tss"])],
                ["Cobertura de secuencia", _pct(cov["sequence_coverage"])],
                ["No evaluables dentro del gold", f"{cov['non_evaluable_in_gold']['total']:,}"],
            ],
        ),
        "",
        _table(
            ["accuracy", "valor"],
            [
                ["Top-1", _pct(acc["top1"])],
                ["Top-3 (cualquiera)", _pct(acc["top3_any"])],
                ["Top-3 (todos los sigma del TSS)", _pct(acc["top3_all"])],
                ["Top-1 en TSS de una etiqueta", _pct(acc["single_top1"])],
                ["Top-1 en TSS multietiqueta (acierta alguno)", _pct(acc["multi_top1_any"])],
                ["Mayoría trivial", f"{acc['majority_class']} ({_pct(acc['majority_baseline'])})"],
                ["Ganancia sobre mayoría", _pp(acc["gain_over_majority"])],
            ],
        ),
        "",
        "### P/R/F1 por sigma (top-1; top-3 en multietiqueta)",
        "",
    ]
    rows = []
    for sigma in SIGMA_LABELS:
        item = result["per_sigma"].get(sigma)
        if not item:
            continue
        rows.append([
            sigma, item["support"], item["predicted_top1"], item["tp"],
            item["fp"], item["fn"], _num(item["precision"]),
            _num(item["recall"]), _num(item["f1"]),
        ])
    lines += [_table(
        ["sigma", "support", "pred_top1", "TP", "FP", "FN",
         "precision", "recall", "F1"], rows), ""]
    lines += [
        "`pred_top1` cuenta predicciones top-1; no equivale a TP+FP en TSS "
        "multietiqueta, donde el P/R/F1 oficial usa el top-3. Las clases con "
        "`support=0` se listan igualmente: si hay predicciones son falsos "
        "positivos y recall/F1 quedan no disponibles.",
        "",
        "### Matriz de confusión (TSS de una etiqueta)",
        "",
    ]
    conf = result["confusion_single_label"]
    header = ["verdad \\ pred"] + conf["labels"]
    matrix_rows = [[label] + conf["matrix"][i]
                   for i, label in enumerate(conf["labels"])]
    lines += [_table(header, matrix_rows), ""]
    lines += [
        f"TSS de una etiqueta: {conf['n_single']}; multietiqueta excluidos: "
        f"{conf['n_multi_excluded']}.",
        "",
        "### Multietiqueta",
        "",
    ]
    multi = result["multi_label"]
    if multi.get("n_multi"):
        lines += [
            f"- TSS multietiqueta: **{multi['n_multi']}**.",
            f"- Top-1 acierta al menos uno: **{multi['top1_hit_one_of_multi']}** "
            f"({_pct(_div(multi['top1_hit_one_of_multi'], multi['n_multi']))}).",
            f"- Top-3 contiene alguno: **{multi['top3_any']}** "
            f"({_pct(_div(multi['top3_any'], multi['n_multi']))}); top-3 "
            f"contiene **todos** los sigma del TSS: **{multi['top3_all']}** "
            f"({_pct(_div(multi['top3_all'], multi['n_multi']))}).",
            "- Top-1 exacto con todos: **0** por construcción (un top-1 no puede "
            "expresar varios sigma).",
            "",
        ]
    else:
        lines += ["- No hay TSS multietiqueta en este gold.", ""]

    lines += ["### Calibración de confianza", ""]
    cal = result["confidence_calibration"]
    if cal.get("status") != "available":
        lines += [f"**not_available**: {cal.get('reason')}", ""]
    else:
        label_rows = []
        for label in CONFIDENCE_LABELS:
            item = cal["by_confidence_label"].get(label)
            if not item:
                continue
            label_rows.append([
                label, item["n"], item["correct"], _pct(item["accuracy"]),
                _num(item["mean_confidence_score"]), _num(item["gap"]),
                _pct(item["share_of_evaluable"]),
            ])
        lines += [_table(
            ["etiqueta", "n", "correctos", "accuracy", "score medio",
             "gap (acc − score)", "share"], label_rows), ""]
        score_rows = []
        for item in cal["by_score_bin"]:
            score_rows.append([
                f"{item['low']:.1f}–{item['high']:.1f}", item["n"],
                _pct(item["accuracy"]), _num(item["mean_confidence_score"]),
                _num(item["gap"]),
            ])
        lines += [_table(
            ["bin de score", "n", "accuracy", "score medio", "gap"],
            score_rows), ""]
        z_rows = []
        for item in cal["by_z_bin"]:
            low = "−∞" if item["low"] is None else _num(item["low"], 1)
            high = "+∞" if item["high"] is None else _num(item["high"], 1)
            z_rows.append([f"{low}–{high}", item["n"], _pct(item["accuracy"])])
        lines += [_table(["bin de z", "n", "accuracy"], z_rows), ""]
        lines += [
            f"- ECE (diagnóstico): **{_num(cal['expected_calibration_error'])}**",
            f"- Brier (diagnóstico): **{_num(cal['brier_score'])}**",
            "- `confidence_score` **no es una probabilidad**; los bins miden "
            "ordenamiento, no calibración probabilística.",
            "",
        ]

    lines += ["### Casos no evaluables y embudo de curación", ""]
    lines += [
        _table(
            ["etapa", "filas"],
            [
                ["Filas en la fuente", f"{src['rows_source']:,}"],
                ["Etiqueta sigma con PWM (pre-coordenada)",
                 f"{src['eligible_rows_with_pwm']:,}"],
                ["→ de ellas, coordenada inválida",
                 f"{src['rows_invalid_coordinate']:,}"],
                ["Sin etiqueta sigma", f"{src['rows_unlabeled']:,}"],
                ["Sigma sin PWM", f"{src['no_pwm_rows']:,}"],
                ["→ de las elegibles, clave duplicada colapsada",
                 f"{src['duplicate_primary_key_collapsed']:,}"],
                ["Filas fuera del gold (no evaluables)",
                 f"{src['excluded_rows_total']:,}"],
                ["**Gold final**", f"**{src['gold_rows']:,}**"],
            ],
        ),
        "",
        f"- Cobertura del gold sobre la fuente: "
        f"{_pct(src['coverage_gold_over_source'])} "
        f"({src['gold_rows']:,}/{src['rows_source']:,}).",
        f"- Cobertura del gold sobre filas elegibles con PWM: "
        f"{_pct(src['coverage_gold_over_eligible'])}.",
        f"- `no_pwm` sobre la fuente: {_pct(src['no_pwm_over_source'])}; "
        f"sin etiqueta: {_pct(src['unlabeled_over_source'])}.",
        "- Las filas excluidas son **no evaluables**, no negativos: no se "
        "cuentan como fallo del scanner.",
        "",
    ]
    lines += ["### Localización y motivo (capas 1–2)", ""]
    lines += [
        f"- TSS con soporte de motivo: {result['layer1_localization']['n_supported']}"
        f"/{result['layer1_localization']['n']} "
        f"({_pct(result['layer1_localization']['frac_supported'])}).",
        "",
    ]
    motif_rows = []
    for sigma in SIGMA_LABELS:
        item = result["layer2_motif"].get(sigma)
        if not item:
            continue
        motif_rows.append([
            sigma, item["n"], item["supported"], _pct(item["pct_supported"]),
            _num(item["median_pct_decoy"]),
        ])
    lines += [_table(
        ["sigma", "n", "soportados", "%", "mediana percentil señuelo"],
        motif_rows), ""]
    return lines


def render_markdown(report: dict[str, Any]) -> str:
    k12 = report["evaluation"]["ecoli_k12"]
    bsu = report["evaluation"]["subtilis"]
    inputs = report["inputs"]
    gold = inputs["gold"]
    k12_acc = k12["accuracy"]
    bsu_acc = bsu["accuracy"]
    k12_cal = k12["confidence_calibration"]
    bsu_cal = bsu["confidence_calibration"]
    media = k12_cal["by_confidence_label"].get("sospecha_media", {})
    sin_k12 = k12_cal["by_confidence_label"].get("sin_sospecha", {})
    baja_bsu = bsu_cal["by_confidence_label"].get("sospecha_baja", {})
    sin_bsu = bsu_cal["by_confidence_label"].get("sin_sospecha", {})
    best_sigma, best = max(
        ((sigma, value) for sigma, value in k12["per_sigma"].items()
         if value["f1"] is not None), key=lambda item: item[1]["f1"])
    worst_sigma, worst = min(
        ((sigma, value) for sigma, value in k12["per_sigma"].items()
         if value["f1"] is not None), key=lambda item: item[1]["f1"])
    k12_s38 = k12["per_sigma"]["sigma38"]
    bsu_s24 = bsu["per_sigma"]["sigma24"]
    bsu_s70 = bsu["per_sigma"]["sigma70"]
    k12_s70 = k12["per_sigma"]["sigma70"]

    lines = [
        "# Benchmark sigma con gold curado (TSS-level)",
        "",
        f"**Fecha:** {report['generated_at']} · **Gold:** "
        f"`{gold['root']}` v{gold['schema_version']} · "
        f"**Commit:** `{report['git']['commit'] or 'desconocido'}`",
        "",
        "> **Alcance:** evaluación top-1/top-3 del scanner de PWMs contra "
        "`data/sigma/gold/`. K-12 y *B. subtilis* se reportan por separado; "
        "**no se mezclan** golds parciales. No se descargó nada ni se modificó "
        "el modelo o los golds.",
        "",
        "## Respuesta corta",
        "",
        f"- **K-12:** top-1 **{_pct(k12_acc['top1'])}**, top-3 cualquiera "
        f"**{_pct(k12_acc['top3_any'])}**, mayoría trivial "
        f"**{_pct(k12_acc['majority_baseline'])}** "
        f"({_pp(k12_acc['gain_over_majority'])} de ganancia). "
        f"Sobre {k12_acc['n_evaluable']:,} TSS evaluados.",
        f"- ***B. subtilis*:** top-1 **{_pct(bsu_acc['top1'])}**, top-3 "
        f"cualquiera **{_pct(bsu_acc['top3_any'])}**, mayoría trivial "
        f"**{_pct(bsu_acc['majority_baseline'])}** "
        f"({_pp(bsu_acc['gain_over_majority'])}). "
        f"Sobre {bsu_acc['n_evaluable']:,} TSS evaluados.",
        f"- **Confianza K-12:** `sospecha_media` **{_pct(media.get('accuracy'))}** "
        f"(n={media.get('n', 0):,}, "
        f"{'por encima' if (media.get('accuracy') or 0) > k12_acc['majority_baseline'] else 'por debajo'} "
        f"de la mayoría {_pct(k12_acc['majority_baseline'])}) vs "
        f"`sin_sospecha` **{_pct(sin_k12.get('accuracy'))}** "
        f"(n={sin_k12.get('n', 0):,}); ordena, pero no es una probabilidad.",
        f"- **Confianza *B. subtilis*:** `sospecha_baja` "
        f"**{_pct(baja_bsu.get('accuracy'))}** vs `sin_sospecha` "
        f"**{_pct(sin_bsu.get('accuracy'))}**; sin inventario sigma solo hay "
        "esas dos etiquetas.",
        f"- **Cobertura:** {k12['coverage']['evaluated_tss']:,}/"
        f"{k12['coverage']['gold_unique_tss']:,} TSS de K-12 y "
        f"{bsu['coverage']['evaluated_tss']:,}/"
        f"{bsu['coverage']['gold_unique_tss']:,} de *B. subtilis* "
        "(100 % del gold; el gold ya excluye `no_pwm` y sin etiqueta).",
        f"- **Mejor/peor F1 K-12:** {best_sigma} {best['f1']:.3f} vs "
        f"{worst_sigma} {worst['f1']:.3f}.",
        f"- **Sesgo K-12:** sigma38 se predice {k12_s38['predicted_top1']:,} "
        f"veces para {k12_s38['support']:,} TSS reales "
        f"(precision {_num(k12_s38['precision'])}, recall "
        f"{_num(k12_s38['recall'])}); sigma70 recall "
        f"{_num(k12_s70['recall'])}.",
        f"- **Sesgo B. subtilis:** sigma24 se predice "
        f"{bsu_s24['predicted_top1']:,} veces sin ningún TSS real; sigma70 "
        f"recall {_num(bsu_s70['recall'])}.",
        "",
        "## Insumos y separación de golds",
        "",
        _table(
            ["genoma", "gold", "filas", "TSS únicos", "fuente"],
            [[d["name"], inputs["gold"]["files"][d["id"]]["path"],
              f"{inputs['gold']['files'][d['id']]['rows']:,}",
              f"{inputs['gold']['files'][d['id']]['unique_tss']:,}",
              d["source"]] for d in DATASETS],
        ),
        "",
        f"- Total del snapshot principal: **{gold['total_rows']:,}** filas "
        "TSS–sigma en dos genomas completos.",
        f"- PWMs: `{inputs['pwms']['path']}` "
        f"({inputs['pwms']['n']} sigma: {', '.join(inputs['pwms']['sigmas'])}).",
        f"- Golds parciales excluidos: **{len(gold['partial_golds_excluded'])}** "
        f"directorios, **{gold['excluded_rows_total']:,}** filas; no entran en "
        "ninguna métrica de este reporte.",
        "",
        _table(
            ["gold parcial excluido", "filas", "TSS únicos", "motivo"],
            [[p["genome_id"], f"{p['rows']:,}", f"{p['unique_tss']:,}",
              "fuera de `schema.json`; `--all` lo omite"]
             for p in gold["partial_golds_excluded"]],
        ),
        "",
        "## Método",
        "",
        f"- Ventana **{report['method']['window'][0]} / +"
        f"{report['method']['window'][1]}** ({report['method']['window_length']} nt), "
        "orientada a transcripción; TSS en el índice 0-based "
        f"{report['method']['window_length'] - report['method']['window'][1] - 1}.",
        f"- Se puntúan las seis PWMs con `score_sigma`; ranking por z contra "
        f"**{report['method']['decoys']}** señuelos genómicos, semilla "
        f"**{report['method']['seed']}**.",
        "- `top-1` = primer sigma del ranking; `top-3` = los tres primeros. "
        "En TSS multietiqueta se reporta `top3_any` y `top3_all`.",
        "- P/R/F1 por sigma: top-1 para TSS de una etiqueta y top-3 para TSS "
        "multietiqueta (definición de `50_eval_layers.py`).",
        "- Confianza: `_confidence(p, z, margin, inv, pathway=False, "
        "expr='not_available')`, con inventario sigma solo en K-12 y alias "
        "`sigmaE→sigma24`. Se calcula post-hoc desde el top-1 de "
        "`layer_sigma_features.tsv`.",
        "- Calibración: bins por etiqueta, por `confidence_score` y por z; "
        "ECE/Brier como diagnósticos. **No** se interpreta el score como "
        "probabilidad.",
        "",
        "## Resultados",
        "",
    ]
    lines += _dataset_md(k12)
    lines += _dataset_md(bsu)
    lines += [
        "## Límites",
        "",
    ]
    for i, item in enumerate(report["limitations"], 1):
        lines.append(f"{i}. {item}")
    lines += [
        "",
        "## Reproducción",
        "",
        "```bash",
        "cd /home/camilo/Documentos/GitHub/DNA_TOKEN_BAC/dna_poc",
        "",
        "# 1) Validar el gold (offline)",
        ".venv/bin/python scripts/sigma/40_validate_gold.py --json \\",
        "  > reports/sigma_benchmark/gold_validation.json",
        "",
        "# 2) Evaluación oficial contra el gold (solo genomas completos)",
        ".venv/bin/python scripts/sigma/50_eval_layers.py \\",
        "  --gold-root data/sigma/gold --all \\",
        "  --out reports/sigma_benchmark/layers",
        "",
        "# 3) Consolidar calibración y reporte",
        ".venv/bin/python scripts/sigma/52_benchmark_gold_report.py",
        "",
        "# 4) Tests",
        ".venv/bin/python -m pytest tests/test_sigma_validation.py \\",
        "  tests/test_sigma_gold.py -q -o addopts='' \\",
        "  --junitxml=reports/sigma_benchmark/tests.xml",
        "```",
        "",
        "## Verificación",
        "",
    ]
    tests = report.get("verification", {}).get("tests", {})
    if tests.get("status") == "available":
        lines += [
            f"- `pytest tests/test_sigma_validation.py tests/test_sigma_gold.py`: "
            f"**{tests['tests']} tests**, {tests['failures']} fallos, "
            f"{tests['errors']} errores, {tests['skipped']} saltados "
            f"({tests['time_s']:.2f} s).",
            f"- XML: `{tests['source']}`.",
        ]
    else:
        lines.append("- Tests: no disponible en el momento de generar el reporte.")
    lines += [
        f"- Validación del gold: `{report['verification']['gold_validation']}` "
        f"(ok={report['verification']['gold_ok']}).",
        "",
        "## Archivos",
        "",
        _table(
            ["archivo", "contenido"],
            [[path, description] for path, description
             in report["files"].items()],
        ),
        "",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Metadatos de verificación
# ---------------------------------------------------------------------------
def git_info() -> dict[str, Any]:
    def _run(args: list[str]) -> str:
        try:
            return subprocess.check_output(
                ["git", "-C", str(ROOT), *args], text=True,
                stderr=subprocess.DEVNULL,
            ).strip()
        except (OSError, subprocess.CalledProcessError):
            return ""

    commit = _run(["rev-parse", "HEAD"])
    short = _run(["rev-parse", "--short", "HEAD"])
    dirty = bool(_run(["status", "--porcelain"]))
    return {"commit": commit, "short": short, "dirty": dirty}


def test_info(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {"status": "not_available", "source": _rel(path)}
    root = ET.parse(path).getroot()
    suite = root if root.tag == "testsuite" else root.find("testsuite")
    if suite is None:
        return {"status": "not_available", "source": _rel(path)}
    return {
        "status": "available",
        "source": _rel(path),
        "tests": int(suite.get("tests", 0)),
        "failures": int(suite.get("failures", 0)),
        "errors": int(suite.get("errors", 0)),
        "skipped": int(suite.get("skipped", 0)),
        "time_s": float(suite.get("time", 0.0)),
    }


def gold_validation_info(path: Path) -> tuple[str, bool | None]:
    if not path.exists():
        return _rel(path), None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return _rel(path), None
    return _rel(path), bool(payload.get("ok"))


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def build(gold_root: Path, layers_dir: Path, out_dir: Path,
          tests_xml: Path, generated_at: str | None = None) -> dict[str, Any]:
    gold, pwms = inputs_block(gold_root)
    expected = {item["id"] for item in DATASETS}
    found = {p.name for p in layers_dir.iterdir() if p.is_dir()} \
        if layers_dir.exists() else set()
    extra = found - expected
    if extra:
        raise ValueError(f"hay capas de genomas no principales: {sorted(extra)}")
    if found != expected:
        raise ValueError(f"faltan capas: {sorted(expected - found)}")

    evaluation: dict[str, Any] = {}
    confidence_outputs: list[tuple[str, list[dict[str, Any]]]] = []
    for item in DATASETS:
        result, conf = dataset_result(item, layers_dir, gold["files"])
        evaluation[item["id"]] = result
        confidence_outputs.append((item["id"], conf))

    limitations = [
        ("Circularidad en K-12: las PWMs del repositorio se derivaron de "
         "RegulonDB/GT y el gold de K-12 también es RegulonDB. Mide "
         "consistencia interna, no generalización a un conjunto independiente."),
        ("Transferencia entre especies en B. subtilis: se usan PWMs de E. coli "
         "sobre etiquetas homologadas (A→sigma70, B→sigma38, D→sigma28, "
         "I→sigma32, L→sigma54). Una coincidencia no demuestra que la PWM sea "
         "la correcta para esa especie."),
        ("El gold está pre-filtrado: solo contiene TSS con coordenada válida y "
         "sigma con PWM. Por eso `no_pwm`, `unlabeled` y `missing_sequence` son "
         "0 dentro del gold; los casos no evaluables se documentan en el "
         "embudo de la fuente y no se cuentan como fallos."),
        ("Golds parciales (M. tuberculosis, S. coelicolor, S. aureus, "
         "P. aeruginosa PAO1, C. glutamicum) quedan fuera del resultado "
         "principal; sus filas no se mezclan con K-12 ni B. subtilis."),
        ("124 TSS de K-12 tienen más de un sigma. Un top-1 único no puede "
         "acertarlos todos; por eso se reportan top3_any, top3_all, "
         "`hit_one_of_multi` y una matriz de confusión solo con TSS de una "
         "etiqueta. El top-1 exacto con todos los sigma de un TSS "
         "multietiqueta es 0 por construcción."),
        ("Desbalance de clases: sigma70 es el 62.6 % de K-12 y el 87.6 % de "
         "B. subtilis. El top-3 está inflado por la clase mayoritaria y no debe "
         "presentarse como accuracy; se reporta la mayoría trivial como "
         "baseline."),
        ("`confidence_score` es una heurística del módulo, no una probabilidad "
         "calibrada. La calibración se calcula post-hoc desde z/p/margin "
         "redondeados por `50_eval_layers.py`; ECE/Brier son diagnósticos. En "
         "B. subtilis no hay inventario sigma ni contexto/expresión, así que "
         "no puede alcanzar `sospecha_media`."),
        ("El fondo nulo son 200 ventanas genómicas aleatorias (semilla 17); "
         "incluyen promotores reales y regiones no promotoras. El z-score es "
         "una referencia interna, no un p-valor biológico. No es el mismo "
         "fondo de 500 ventanas de `30_validate_sigma.py`."),
        ("Ventana fija -80/+20 (101 nt): no captura elementos reguladores "
         "lejanos, UP-elements, cambios de conformación ni la geometría "
         "completa de todos los promotores."),
        ("Límites de las fuentes: la confianza S/W/C de RegulonDB no está "
         "calibrada; todas las filas de B. subtilis son `curated`, solo el "
         "19.3 % tiene PMID y ninguna trae gen. El gold no es un conjunto "
         "negativo ni el universo de TSS."),
        ("`30_validate_sigma.py` es el benchmark adaptador de las fuentes "
         "antiguas (`gt_promoters.tsv` / `gt_tss.tsv`) y no consume "
         "`data/sigma/gold/`; la evaluación oficial con gold es "
         "`50_eval_layers.py --gold-root ... --all`."),
        ("Este reporte no evalúa el nivel operón/gen ni el pipeline completo "
         "de anotación; esas comparaciones viven en `SIGMA_BENCHMARK.md` y "
         "`SIGMA_LAYERED_EVAL.md`."),
    ]

    commands = [
        ".venv/bin/python scripts/sigma/40_validate_gold.py --json > "
        "reports/sigma_benchmark/gold_validation.json",
        ".venv/bin/python scripts/sigma/50_eval_layers.py --gold-root "
        "data/sigma/gold --all --out reports/sigma_benchmark/layers",
        ".venv/bin/python scripts/sigma/52_benchmark_gold_report.py",
        ".venv/bin/python -m pytest tests/test_sigma_validation.py "
        "tests/test_sigma_gold.py -q -o addopts='' "
        "--junitxml=reports/sigma_benchmark/tests.xml",
    ]

    gold_ok_path = out_dir / "gold_validation.json"
    gold_val_rel, gold_ok = gold_validation_info(gold_ok_path)
    tests_path = tests_xml
    report: dict[str, Any] = {
        "name": "sigma-benchmark-gold",
        "version": VERSION,
        "generated_at": generated_at or datetime.now().astimezone().isoformat(
            timespec="seconds"),
        "git": git_info(),
        "commands": commands,
        "inputs": {
            "gold": gold,
            "pwms": pwms,
        },
        "method": {
            "window": [-80, 20],
            "window_length": 101,
            "orientation": "transcripción",
            "ranking": "z descendente, luego -p, luego score",
            "top1_rule": "primer sigma del ranking",
            "top3_rule": "tres primeros sigma del ranking",
            "decoys": 200,
            "seed": 17,
            "null": "ventanas genómicas aleatorias del mismo genoma",
            "confidence": ("_confidence(p, z, margin, inv, pathway=False, "
                           "expr='not_available') sobre el top-1"),
            "per_sigma_definition": ("top-1 para TSS de una etiqueta; top-3 "
                                     "para TSS multietiqueta"),
            "gold_policy": ("solo genomas declarados completos en schema.json; "
                            "los parciales se listan y excluyen"),
        },
        "evaluation": evaluation,
        "partial_golds_excluded": gold["partial_golds_excluded"],
        "limitations": limitations,
        "verification": {
            "gold_validation": gold_val_rel,
            "gold_ok": gold_ok,
            "tests": test_info(tests_path),
        },
        "files": {},
    }
    report["files"] = {
        "reports/sigma_benchmark/sigma_benchmark_gold.json":
            "reporte canónico (métricas, calibración, límites)",
        "reports/sigma_benchmark/sigma_benchmark_gold.md":
            "este reporte legible",
        "reports/sigma_benchmark/gold_validation.json":
            "validación offline de `data/sigma/gold/`",
        "reports/sigma_benchmark/gold_validation.txt":
            "la misma validación en texto",
        "reports/sigma_benchmark/layers/ecoli_k12/layer_metrics.json":
            "métricas crudas K-12 de `50_eval_layers.py`",
        "reports/sigma_benchmark/layers/ecoli_k12/layer_predictions.tsv":
            "predicciones top-1/top-3 por TSS de K-12",
        "reports/sigma_benchmark/layers/ecoli_k12/layer_sigma_features.tsv":
            "features z/p/margin por sigma de K-12",
        "reports/sigma_benchmark/layers/ecoli_k12/layer_report.md":
            "reporte crudo de capas de K-12",
        "reports/sigma_benchmark/layers/subtilis/layer_metrics.json":
            "métricas crudas de B. subtilis",
        "reports/sigma_benchmark/layers/subtilis/layer_predictions.tsv":
            "predicciones top-1/top-3 por TSS de B. subtilis",
        "reports/sigma_benchmark/layers/subtilis/layer_sigma_features.tsv":
            "features z/p/margin por sigma de B. subtilis",
        "reports/sigma_benchmark/layers/subtilis/layer_report.md":
            "reporte crudo de capas de B. subtilis",
        "reports/sigma_benchmark/layers_run.log":
            "log de la corrida de `50_eval_layers.py` (incluye parciales omitidos)",
        "reports/sigma_benchmark/confidence_ecoli_k12.tsv":
            "confianza post-hoc por TSS de K-12",
        "reports/sigma_benchmark/confidence_subtilis.tsv":
            "confianza post-hoc por TSS de B. subtilis",
        "reports/sigma_benchmark/tests.log":
            "salida de los tests requeridos",
        "reports/sigma_benchmark/tests.xml":
            "resultado JUnit de los tests",
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    for genome, conf in confidence_outputs:
        columns = [
            "genome", "contig", "tss", "strand", "true_sigmas", "n_true",
            "pred_top1", "pred_top3", "class", "correct_top1", "pred_z",
            "pred_pvalue", "pred_margin", "inventory", "confidence",
            "confidence_label", "confidence_score",
        ]
        rows = [{**row, "true_sigmas": ",".join(row["true_sigmas"]),
                 "pred_top3": ",".join(row["pred_top3"]),
                 "correct_top1": int(row["correct_top1"])} for row in conf]
        _write_tsv(out_dir / f"confidence_{genome}.tsv", rows, columns)

    _write_json(out_dir / "sigma_benchmark_gold.json", report)
    (out_dir / "sigma_benchmark_gold.md").write_text(
        render_markdown(report) + "\n", encoding="utf-8")
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Consolida el benchmark sigma contra el gold curado.")
    parser.add_argument("--gold-root", type=Path,
                        default=ROOT / "data" / "sigma" / "gold")
    parser.add_argument("--layers-dir", type=Path,
                        default=ROOT / "reports" / "sigma_benchmark" / "layers")
    parser.add_argument("--out-dir", type=Path,
                        default=ROOT / "reports" / "sigma_benchmark")
    parser.add_argument("--tests-xml", type=Path,
                        default=ROOT / "reports" / "sigma_benchmark" / "tests.xml")
    parser.add_argument("--generated-at", default=None,
                        help="timestamp ISO fijo (para reproducibilidad)")
    args = parser.parse_args(argv)

    report = build(args.gold_root, args.layers_dir, args.out_dir,
                   args.tests_xml, args.generated_at)
    for item in DATASETS:
        result = report["evaluation"][item["id"]]
        acc = result["accuracy"]
        print(f"{item['id']}: n={acc['n_evaluable']} "
              f"top1={_pct(acc['top1'])} top3_any={_pct(acc['top3_any'])} "
              f"mayoría={_pct(acc['majority_baseline'])}")
    print(f"salida: {_rel(args.out_dir)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
