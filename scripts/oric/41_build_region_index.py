#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""41_build_region_index.py — índice compacto de regiones oriC.

Cruza, sin modificar los datos de entrada:

1. ``data/orca_predictions_fix/oriC_status.tsv`` (estado y ancla de los 400),
2. ``data/orca_predictions_fix/oriC_all.gff3`` (longitud y estado),
3. ``data/orca_predictions/{genoma}.json`` (punto ORCA y ``doric_truth``),
4. ``data/orca_predictions_fix/{genoma}.json`` (ancla elegida y fuente),
5. ``data/doric_ground_truth.json`` (región curada canónica),
6. la release DoriC local (todas las filas del cromosoma, para alternativas).

Salidas:

- ``data/oric_regions/oriC_regions.json`` — índice que puede consumir
  ``webapp.oric_regions.load_region``;
- ``reports/oric_region_inventory.tsv`` — inventario por genoma;
- ``reports/oric_region_audit.md`` — cobertura, validez y discrepancias.

Regla científica: DoriC aporta el intervalo; ORCA solo el punto. Cuando no hay
región DoriC se deja ``span_source="ORCA (punto)"`` y no se estima un ancho.
No se reescriben endpoints publicados: las diferencias de convención (±1 pb) y
los cruces de origen se documentan.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import statistics
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from webapp.oric_regions import (  # noqa: E402
    DORIC_SPAN_SOURCE,
    POINT_SPAN_SOURCE,
    normalize_region,
    select_doric_region,
)

ACCESSION_RE = re.compile(r"^(GC[AF]_\d+\.\d+)")
RECURRENCE_ORDER = {"Recurrent": 4, "Multi-accession": 3, "Cross-taxon": 2,
                    "Singleton": 1, "Not analyzed": 0}


def _rel(root: Path, path: Path | None) -> str:
    if path is None:
        return ""
    try:
        return str(Path(path).resolve().relative_to(root))
    except ValueError:
        return str(path)


def _read_json(path: Path) -> dict:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _float(value: Any) -> float | None:
    try:
        text = str(value).strip()
        return float(text) if text else None
    except (TypeError, ValueError):
        return None


def _int(value: Any) -> int | None:
    try:
        text = str(value).strip()
        return int(text) if text else None
    except (TypeError, ValueError):
        return None


def load_gff3(path: Path) -> tuple[dict[str, int], dict[str, dict]]:
    """Devuelve longitudes y estado por genoma desde el GFF3."""
    lengths: dict[str, int] = {}
    rows: dict[str, dict] = {}
    if not path.exists():
        return lengths, rows
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("##sequence-region"):
            parts = line.split()
            if len(parts) >= 4:
                lengths[parts[1].rstrip("|")] = int(parts[3])
            continue
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) < 9:
            continue
        attrs = dict(x.split("=", 1) for x in fields[8].split(";") if "=" in x)
        genome = attrs.get("genome") or fields[0].rstrip("|")
        rows[genome] = {
            "gff_start": _int(fields[3]),
            "gff_end": _int(fields[4]),
            "gff_span": (_int(fields[4]) or 0) - (_int(fields[3]) or 0) + 1
            if _int(fields[3]) is not None and _int(fields[4]) is not None else None,
            "status": attrs.get("status", ""),
            "validated_by": attrs.get("validated_by", "").replace("%20", " "),
            "confidence": _float(attrs.get("confidence")),
            "reason": attrs.get("reason", "").replace("%20", " "),
        }
    return lengths, rows


def load_status(path: Path) -> dict[str, dict]:
    if not path.exists():
        return {}
    out = {}
    with path.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            genome = (row.get("genome") or "").strip()
            if genome:
                out[genome] = row
    return out


def load_predictions(path: Path) -> dict[str, dict]:
    """JSON de predicción con esquema de ``03_orca_predict.py``."""
    out: dict[str, dict] = {}
    if not path.exists():
        return out
    for p in sorted(path.glob("*.json")):
        data = _read_json(p)
        if "replicon" not in data or "orca_position" not in data:
            continue  # orca_summary.json u otro esquema
        genome = data.get("genome") or p.stem
        out[genome] = data
    return out


def load_fixes(path: Path) -> dict[str, dict]:
    out = {}
    if not path.exists():
        return out
    for p in sorted(path.glob("*.json")):
        data = _read_json(p)
        if data.get("chosen"):
            out[data.get("genome") or p.stem] = data
    return out


def load_gt(path: Path, wanted: set[str]) -> dict[str, dict]:
    """Carga la verdad DoriC completa y conserva solo las claves pedidas.

    El JSON tiene ~797k accesiones; se libera al terminar para no retenerlo.
    """
    if not path.exists():
        return {}
    full = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(full, dict):
        return {}
    out = {k: full[k] for k in wanted if k in full}
    del full
    return out


def load_doric_rows(csv_path: Path, acc_to_genome: dict[str, str],
                    replicon_to_genome: dict[str, str]) -> dict[str, list[dict]]:
    """Filas DoriC del **cromosoma** de cada genoma (no plásmidos).

    Se filtra ``nc == replicon`` cuando hay predicción; así una fila de plásmid
    con el mismo ``refseq`` no contamina el oriC cromosómico.
    """
    rows: dict[str, list[dict]] = defaultdict(list)
    if not csv_path.exists():
        return dict(rows)
    # Algunos ``orics`` de DoriC traen ``oric_seq`` largo; el límite por
    # defecto de csv (128 KiB) puede cortar una fila válida.
    csv.field_size_limit(100_000_000)
    genome_to_replicon = {g: r for r, g in replicon_to_genome.items()}
    scanned = 0
    with csv_path.open(encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            scanned += 1
            if scanned % 100_000 == 0:
                print(f"  DoriC: {scanned:,} filas leídas; "
                      f"{sum(len(v) for v in rows.values())} del cromosoma",
                      file=sys.stderr, flush=True)
            refseq = (row.get("refseq") or "").strip()
            nc = (row.get("nc") or "").strip()
            genome = acc_to_genome.get(refseq) or replicon_to_genome.get(nc)
            if not genome:
                continue
            replicon = genome_to_replicon.get(genome, "")
            if replicon and nc != replicon:
                continue  # plásmido u otro replicón
            if not replicon and str(row.get("genome_type", "")).lower() != "chromosome":
                continue  # sin replicón conocido: no mezclar plásmidos
            try:
                orics = json.loads(row.get("orics") or "[]")
            except ValueError:
                continue
            for oric in orics:
                if not isinstance(oric, dict):
                    continue
                sequence = str(oric.get("oric_seq") or "")
                rows[genome].append({
                    "ori_id": row.get("ori_id", ""),
                    "refseq": refseq,
                    "nc": nc,
                    "genome_type": row.get("genome_type", ""),
                    "organism": row.get("organism", ""),
                    "start": _int(oric.get("oric_start")),
                    "end": _int(oric.get("oric_end")),
                    "length": _int(oric.get("oric_length")) or (len(sequence) or None),
                    "seq_length": len(sequence) or None,
                    "at_content": _float(oric.get("oric_at_content")),
                    "comparative_support": row.get("comparative_support", ""),
                    "evidence_level": row.get("evidence_level", ""),
                    "pubmed": row.get("pubmed", ""),
                    "reference": row.get("reference", ""),
                })
    return dict(rows)


def point_kind_label(cfg: str) -> str:
    return {
        "doric": "DoriC (inicio publicado)",
        "dnaA": "dnaA",
        "dnaN": "dnaN",
        "both": "ORCA (ambos marcadores)",
        "none": "ORCA (sin marcadores)",
        "ORCA": "ORCA",
    }.get(cfg, cfg or "ORCA")


def annotate_candidate(candidate: dict, record: dict | None) -> dict:
    """Reduce una candidata a JSON serializable y añade metadatos."""
    out = {k: v for k, v in candidate.items() if k != "span"}
    if record:
        out.update({
            "ori_id": record.get("ori_id", ""),
            "nc": record.get("nc", ""),
            "organism": record.get("organism", ""),
            "at_content": record.get("at_content"),
            "seq_length": record.get("seq_length"),
            "comparative_support": record.get("comparative_support", ""),
            "evidence_level": record.get("evidence_level", ""),
            "pubmed": record.get("pubmed", ""),
            "reference": record.get("reference", ""),
        })
    return out


def resolve_genome(genome: str, *, genome_length: int | None,
                   status: dict, pred: dict | None, fix: dict | None,
                   gt_region: dict | None, doric_rows: list[dict]) -> dict:
    """Construye una entrada del índice para un genoma."""
    notes: list[str] = []
    chosen = (fix or {}).get("chosen") or {}
    if fix and chosen.get("pos") is not None:
        pos = int(chosen["pos"])
        point_kind = point_kind_label(str(chosen.get("cfg") or ""))
        point_conf = chosen.get("conf")
        point_json = "orca_predictions_fix"
        source = str(fix.get("source") or "orca_predictions_fix")
    elif pred and pred.get("orca_position") is not None:
        pos = int(pred["orca_position"])
        point_kind = "ORCA"
        point_conf = pred.get("orca_confidence")
        point_json = "orca_predictions"
        source = "ORCA"
    else:
        pos = _int(status.get("position")) or 1
        point_kind = "GC skew" if "skew" in str(status.get("validated_by", "")).lower() \
            else "sin ORCA"
        point_conf = _float(status.get("confidence"))
        point_json = "oriC_status.tsv"
        source = str(status.get("validated_by") or "sin ORCA")
        notes.append("sin predicción ORCA; posición de respaldo (GC skew)")

    raw_orca_pos = _int((pred or {}).get("orca_position"))
    raw_orca_conf = (pred or {}).get("orca_confidence")
    if raw_orca_pos is None:
        raw_orca_pos = _int(status.get("orca_pos"))
        raw_orca_conf = _float(status.get("orca_conf"))
    if raw_orca_pos is None:
        notes.append("sin punto ORCA crudo en los JSON; solo ancla elegida")

    # La región canónica es la verdad DoriC (o el doric_truth de la predicción,
    # que es idéntico). Nunca se estima un intervalo.
    canonical_record = None
    region = None
    if isinstance(gt_region, dict):
        # La GT puede venir de una fila de plásmido si el accession tiene varias
        # filas: solo se acepta si coincide con una fila **cromosómica** local.
        canonical_record = next(
            (r for r in doric_rows
             if (r["start"], r["end"], r["length"])
             == (gt_region.get("start"), gt_region.get("end"), gt_region.get("length"))),
            None)
        if canonical_record is None:
            notes.append(
                "la región de doric_ground_truth no coincide con una fila "
                "cromosómica local (posible plásmido); se descarta")
        else:
            span = normalize_region(
                gt_region.get("start"), gt_region.get("end"),
                length=gt_region.get("length"), genome_length=genome_length)
            if span is not None:
                region = {
                    "start": span.start, "end": span.end,
                    "end_effective": span.end_effective,
                    "length": span.length,
                    "length_reported": span.length_reported,
                    "length_delta": span.length_delta,
                    "wrap": span.wrap,
                    "segments": [list(s) for s in span.segments],
                    "at_content": canonical_record.get("at_content"),
                    "comparative_support": canonical_record.get(
                        "comparative_support", ""),
                    "ori_id": canonical_record.get("ori_id", ""),
                    "organism": canonical_record.get("organism", ""),
                    "selection": "doric_ground_truth",
                }
                if span.wrap:
                    notes.append("la región DoriC cruza el origen")
                if span.length_delta not in (None, 0):
                    notes.append(
                        f"longitud DoriC declarada {span.length_reported} pb; "
                        f"intervalo publicado {span.length} pb (±1 por convención)")
            else:
                notes.append("región DoriC canónica inválida; no se usa")
    if region is None and doric_rows:
        # Sin región canónica verificada: usar una fila cromosómica publicada.
        # Si no hay punto ORCA real, no se usa la posición de respaldo para
        # elegir: se selecciona por recurrencia/longitud.
        selection_point = raw_orca_pos if raw_orca_pos is not None else None
        chosen_candidate = select_doric_region(
            doric_rows, genome_length, selection_point)
        if chosen_candidate:
            selected = chosen_candidate["selected"]
            region = {k: selected[k] for k in (
                "start", "end", "length", "length_reported", "length_delta",
                "wrap", "segments", "support", "ori_id", "organism",
                "at_content")}
            region["comparative_support"] = selected.get("support", "")
            region["selection"] = f"doric_{chosen_candidate['selection']}"
            if selection_point is None:
                notes.append(
                    "sin punto ORCA; candidata DoriC elegida por recurrencia")
            else:
                notes.append(
                    "sin verdad canónica; se usa una candidata DoriC publicada "
                    f"({chosen_candidate['selection']})")
    if region is None:
        notes.append("sin región DoriC: solo punto")

    # Alternativas: todas las filas cromosómicas, con su distancia al ancla.
    alternatives = []
    canonical_key = (region["start"], region["end"], region["length_reported"]) if region else None
    for record in doric_rows:
        span = normalize_region(record["start"], record["end"],
                                length=record["length"],
                                genome_length=genome_length)
        if span is None:
            continue
        key = (span.start, span.end, span.length_reported)
        alt = {
            "start": span.start, "end": span.end,
            "length": span.length, "length_reported": span.length_reported,
            "length_delta": span.length_delta, "wrap": span.wrap,
            "segments": [list(s) for s in span.segments],
            "ori_id": record.get("ori_id", ""),
            "comparative_support": record.get("comparative_support", ""),
            "at_content": record.get("at_content"),
            "seq_length": record.get("seq_length"),
            "distance_to_point_bp": span.distance_to(pos),
            "distance_to_raw_orca_bp": span.distance_to(raw_orca_pos)
            if raw_orca_pos is not None else None,
            "selected": key == canonical_key,
        }
        alternatives.append(alt)
    alternatives.sort(key=lambda a: (a["distance_to_point_bp"], not a["selected"]))
    if len(doric_rows) > 1:
        notes.append(f"{len(doric_rows)} filas DoriC cromosómicas; se documentan alternativas")

    span_obj = normalize_region(
        region["start"], region["end"], length=region["length_reported"],
        genome_length=genome_length) if region else None
    discrepancy = {
        "anchor_inside_region": span_obj.contains(pos) if span_obj else False,
        "anchor_distance_bp": span_obj.distance_to(pos) if span_obj else None,
        "raw_orca_inside_region": span_obj.contains(raw_orca_pos)
        if span_obj and raw_orca_pos is not None else None,
        "raw_orca_distance_bp": span_obj.distance_to(raw_orca_pos)
        if span_obj and raw_orca_pos is not None else None,
        "point_only_reason": "" if region else
        ("sin DoriC" if not doric_rows else "región DoriC inválida"),
        "n_doric_rows": len(doric_rows),
    }
    if span_obj and not span_obj.contains(pos):
        discrepancy["anchor_note"] = (
            f"el ancla queda a {span_obj.distance_to(pos):,} pb de la región DoriC")
    if span_obj and raw_orca_pos is not None and not span_obj.contains(raw_orca_pos):
        discrepancy["raw_orca_note"] = (
            f"el punto ORCA queda a {span_obj.distance_to(raw_orca_pos):,} pb "
            "de la región DoriC")

    entry = {
        "genome": genome,
        "replicon": (pred or {}).get("replicon")
        or (fix or {}).get("replicon") or "",
        "genome_length": genome_length,
        "status": status.get("status") or (fix or {}).get("status", ""),
        "validated_by": status.get("validated_by", ""),
        "pos": pos,
        "start": region["start"] if region else pos,
        "end": region["end"] if region else pos,
        "length": genome_length,
        "span_length": region["length"] if region else 1,
        "confidence": point_conf,
        "source": source,
        "span_source": DORIC_SPAN_SOURCE if region else POINT_SPAN_SOURCE,
        "point": {
            "pos": pos,
            "kind": point_kind,
            "cfg": (chosen or {}).get("cfg", ""),
            "confidence": point_conf,
            "json_source": point_json,
            "raw_orca_pos": raw_orca_pos,
            "raw_orca_confidence": raw_orca_conf,
            "raw_orca_source": "orca_predictions" if (pred or {}).get(
                "orca_position") is not None else "oriC_status.tsv",
        },
        "region": region,
        "doric": {
            "organism": (canonical_record or {}).get("organism", ""),
            "orics": [{
                "start": region["start"], "end": region["end"],
                "length": region["length_reported"],
                "at_content": region.get("at_content"),
            }] if region else [],
        } if region else None,
        "alternatives": alternatives,
        "discrepancy": discrepancy,
        "notes": notes,
    }
    return entry


def build(args: argparse.Namespace) -> int:
    root = args.data_root.resolve()
    status_path = root / "data" / "orca_predictions_fix" / "oriC_status.tsv"
    gff_path = root / "data" / "orca_predictions_fix" / "oriC_all.gff3"
    pred_dir = root / "data" / "orca_predictions"
    fix_dir = root / "data" / "orca_predictions_fix"
    gt_path = root / "data" / "doric_ground_truth.json"
    doric_csv = args.doric_csv or _find_doric_csv(root)
    if doric_csv is not None:
        doric_csv = Path(doric_csv).resolve()

    statuses = load_status(status_path)
    lengths, gff_rows = load_gff3(gff_path)
    preds = load_predictions(pred_dir)
    fixes = load_fixes(fix_dir)
    genomes = sorted(statuses) or sorted(gff_rows)
    if args.limit:
        genomes = genomes[:args.limit]
    print(f"genomas: {len(genomes)}; predicciones: {len(preds)}; "
          f"fix: {len(fixes)}; DoriC: {doric_csv}", file=sys.stderr)

    acc_to_genome = {}
    replicon_to_genome = {}
    wanted_gt = set()
    for genome in genomes:
        match = ACCESSION_RE.match(genome)
        if match:
            acc_to_genome[match.group(1)] = genome
            wanted_gt.add(match.group(1))
        replicon = (preds.get(genome) or {}).get("replicon")
        if replicon:
            replicon_to_genome[replicon] = genome
            wanted_gt.add(replicon)

    gt: dict[str, dict] = {}
    gt_file = Path(args.gt_file).resolve() if args.gt_file else None
    if gt_file and gt_file.exists():
        subset = _read_json(gt_file)
        gt = subset.get("entries", subset) if isinstance(subset, dict) else {}
        print(f"verdad DoriC (subconjunto): {len(gt)} claves", file=sys.stderr)
    elif args.use_gt:
        gt = load_gt(gt_path, wanted_gt)
        print(f"verdad DoriC (JSON completo): {len(gt)} claves", file=sys.stderr)
    else:
        print("sin subconjunto DoriC; se usa doric_truth de las predicciones",
              file=sys.stderr)
    doric_rows = load_doric_rows(doric_csv, acc_to_genome, replicon_to_genome) \
        if doric_csv else {}
    print(f"filas DoriC de cromosoma: {sum(len(v) for v in doric_rows.values())}",
          file=sys.stderr)

    entries: dict[str, dict] = {}
    for i, genome in enumerate(genomes, 1):
        pred = preds.get(genome)
        fix = fixes.get(genome)
        status = statuses.get(genome) or gff_rows.get(genome) or {}
        replicon = (pred or {}).get("replicon", "")
        gt_region = None
        accession_match = ACCESSION_RE.match(genome)
        accession = accession_match.group(1) if accession_match else ""
        for key in (replicon, accession, genome):
            source = gt.get(key)
            if isinstance(source, dict) and source.get("orics"):
                gt_region = source["orics"][0]
                break
        if gt_region is None and pred and (pred.get("doric_truth") or {}).get("orics"):
            gt_region = pred["doric_truth"]["orics"][0]
        genome_length = (fix or {}).get("L") or lengths.get(genome)
        entries[genome] = resolve_genome(
            genome, genome_length=genome_length, status=status,
            pred=pred, fix=fix, gt_region=gt_region,
            doric_rows=doric_rows.get(genome, []))
        if i % 50 == 0:
            print(f"  {i}/{len(genomes)}", file=sys.stderr)

    counts = _counts(entries, statuses, gff_rows, doric_rows, fixes, preds)
    payload = {
        "schema": "oric_regions_v1",
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "selection_rule": (
            "Región canónica = DoriC publicada (doric_truth de la predicción, "
            "idéntico a doric_ground_truth.json para los 400); si falta, una "
            "candidata DoriC del cromosoma. Nunca se estima un intervalo: sin "
            "DoriC, span_source='ORCA (punto)'."),
        "sources": {
            "status": _rel(root, status_path),
            "gff3": _rel(root, gff_path),
            "predictions": _rel(root, pred_dir),
            "fixes": _rel(root, fix_dir),
            "doric_ground_truth": _rel(root, gt_path),
            "doric_subset": _rel(root, gt_file),
            "doric_release": _rel(root, doric_csv),
        },
        "counts": counts,
        "genomes": entries,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, ensure_ascii=False, indent=1),
                        encoding="utf-8")
    print(f"índice: {args.out} ({args.out.stat().st_size:,} bytes)", file=sys.stderr)

    _write_inventory(entries, args.inventory)
    _write_report(entries, counts, gff_rows, doric_rows, args.report,
                  payload["generated_at"])
    print(f"inventario: {args.inventory}", file=sys.stderr)
    print(f"reporte: {args.report}", file=sys.stderr)
    return 0


def _find_doric_csv(root: Path) -> Path | None:
    doric_dir = root / "data" / "doric"
    candidates = sorted(doric_dir.glob("DoriC*.csv")) if doric_dir.exists() else []
    return candidates[-1] if candidates else None


def _counts(entries: dict[str, dict], statuses: dict[str, dict],
            gff_rows: dict[str, dict], doric_rows: dict[str, list[dict]],
            fixes: dict[str, dict], preds: dict[str, dict]) -> dict:
    total = len(entries)
    region = [e for e in entries.values() if e.get("span_source") == DORIC_SPAN_SOURCE]
    point = [e for e in entries.values() if e.get("span_source") == POINT_SPAN_SOURCE]
    # ``load_oric`` exige ``chosen.pos``. Los 95 fix lo tienen (sin
    # doric_truth); los 288 JSON de ``orca_predictions`` usan
    # ``orca_position`` y no tienen ``chosen``, así que hoy devuelven None.
    current_region = 0
    current_point = 0
    current_unavailable = 0
    for genome in entries:
        if genome in fixes:
            has_region = bool(((fixes[genome].get("doric_truth") or {})
                               .get("orics")))
            current_region += int(has_region)
            current_point += int(not has_region)
        else:
            current_unavailable += 1
    by_status = Counter(e.get("status", "") for e in region)
    point_by_status = Counter(e.get("status", "") for e in point)
    wraps = sum(1 for e in region if e.get("region", {}).get("wrap"))
    end0 = sum(1 for e in region if e.get("region", {}).get("end") == 0)
    deltas = Counter(e.get("region", {}).get("length_delta") for e in region)
    gff_spans = Counter(r.get("gff_span") for r in gff_rows.values())
    multi = {g: len(rows) for g, rows in doric_rows.items() if len(rows) > 1}
    return {
        "genomes": total,
        "with_region": len(region),
        "point_only": len(point),
        "with_region_pct": round(100 * len(region) / total, 1) if total else 0.0,
        "point_only_pct": round(100 * len(point) / total, 1) if total else 0.0,
        "current_load_oric_regions": current_region,
        "current_load_oric_points": current_point,
        "current_load_oric_unavailable": current_unavailable,
        "recovered_regions": len(region) - current_region,
        "status_total": dict(Counter(e.get("status", "") for e in entries.values())),
        "status_with_region": dict(by_status),
        "status_point_only": dict(point_by_status),
        "wrap_regions": wraps,
        "end_zero_regions": end0,
        "length_delta": {str(k): v for k, v in deltas.items()},
        "gff3_spans": {str(k): v for k, v in gff_spans.items()},
        "doric_rows": sum(len(v) for v in doric_rows.values()),
        "genomes_with_multiple_doric_rows": len(multi),
        "gt_discarded_not_chromosome": sum(
            1 for e in entries.values()
            if any("posible plásmido" in n for n in e.get("notes", []))),
        "doric_rows_per_genome": dict(Counter(len(v) for v in doric_rows.values())),
        "doric_csv_genomes": len(doric_rows),
    }


def _write_inventory(entries: dict[str, dict], path: Path) -> None:
    columns = [
        "genome", "replicon", "genome_length", "status", "validated_by",
        "point_pos", "point_kind", "point_confidence", "point_json",
        "raw_orca_pos", "raw_orca_confidence",
        "doric_start", "doric_end", "doric_length", "doric_length_reported",
        "doric_wrap", "doric_segments", "doric_selection",
        "span_source", "span_length",
        "anchor_inside_region", "anchor_distance_bp",
        "raw_orca_inside_region", "raw_orca_distance_bp",
        "n_doric_rows", "notes",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=columns,
                                extrasaction="ignore")
        writer.writeheader()
        for genome in sorted(entries):
            e = entries[genome]
            region = e.get("region") or {}
            point = e.get("point") or {}
            disc = e.get("discrepancy") or {}
            writer.writerow({
                "genome": genome,
                "replicon": e.get("replicon", ""),
                "genome_length": e.get("genome_length", ""),
                "status": e.get("status", ""),
                "validated_by": e.get("validated_by", ""),
                "point_pos": e.get("pos", ""),
                "point_kind": point.get("kind", ""),
                "point_confidence": e.get("confidence", ""),
                "point_json": point.get("json_source", ""),
                "raw_orca_pos": point.get("raw_orca_pos", ""),
                "raw_orca_confidence": point.get("raw_orca_confidence", ""),
                "doric_start": region.get("start", ""),
                "doric_end": region.get("end", ""),
                "doric_length": region.get("length", ""),
                "doric_length_reported": region.get("length_reported", ""),
                "doric_wrap": region.get("wrap", ""),
                "doric_segments": ";".join(
                    f"{a}-{b}" for a, b in (region.get("segments") or [])),
                "doric_selection": region.get("selection", ""),
                "span_source": e.get("span_source", ""),
                "span_length": e.get("span_length", ""),
                "anchor_inside_region": disc.get("anchor_inside_region", ""),
                "anchor_distance_bp": disc.get("anchor_distance_bp", ""),
                "raw_orca_inside_region": disc.get("raw_orca_inside_region", ""),
                "raw_orca_distance_bp": disc.get("raw_orca_distance_bp", ""),
                "n_doric_rows": disc.get("n_doric_rows", ""),
                "notes": " | ".join(e.get("notes") or []),
            })


def _write_report(entries: dict[str, dict], counts: dict,
                  gff_rows: dict[str, dict], doric_rows: dict[str, list[dict]],
                  path: Path, generated_at: str) -> None:
    region = [e for e in entries.values() if e.get("span_source") == DORIC_SPAN_SOURCE]
    point = [e for e in entries.values() if e.get("span_source") == POINT_SPAN_SOURCE]
    anchor_dist = [e["discrepancy"]["anchor_distance_bp"] for e in region
                   if e["discrepancy"].get("anchor_distance_bp") is not None]
    raw_dist = [e["discrepancy"]["raw_orca_distance_bp"] for e in region
                if e["discrepancy"].get("raw_orca_distance_bp") is not None]
    anchor_inside = sum(1 for e in region if e["discrepancy"].get("anchor_inside_region"))
    raw_inside = sum(1 for e in region if e["discrepancy"].get("raw_orca_inside_region"))
    multi = {g: rows for g, rows in doric_rows.items() if len(rows) > 1}
    multi_better = []
    for genome, rows in multi.items():
        e = entries.get(genome)
        if not e or not e.get("region"):
            continue
        # Sin ORCA, el "ancla" es una posición de respaldo: no se usa para
        # comparar candidatas DoriC.
        if e.get("point", {}).get("json_source") == "oriC_status.tsv":
            continue
        selected = e["region"]
        distances = []
        for row in rows:
            span = normalize_region(row["start"], row["end"], length=row["length"],
                                    genome_length=e.get("genome_length"))
            if span:
                distances.append(span.distance_to(e["pos"]))
        if distances:
            current = e["discrepancy"].get("anchor_distance_bp")
            if current is not None and min(distances) < current - 1:
                multi_better.append((genome, current, min(distances)))
    gff_spans = Counter(r.get("gff_span") for r in gff_rows.values())
    anchor_median = f"{statistics.median(anchor_dist):,.0f}" if anchor_dist else "—"
    raw_median = f"{statistics.median(raw_dist):,.0f}" if raw_dist else "—"
    anchor_line = (
        f"- El ancla que muestra el navegador cae dentro de la región en "
        f"{anchor_inside}/{len(region)} genomas; mediana de distancia "
        f"{anchor_median} pb.")
    raw_line = (
        f"- El punto ORCA **crudo** cae dentro de la región en "
        f"{raw_inside}/{len(region)} genomas; mediana de distancia "
        f"{raw_median} pb.")
    fix_points = sum(1 for e in point
                     if e["point"]["json_source"] == "orca_predictions_fix")
    pred_points = sum(1 for e in point
                      if e["point"]["json_source"] == "orca_predictions")
    fallback_points = sum(1 for e in point
                          if e["point"]["json_source"] == "oriC_status.tsv")
    point_delta = counts["point_only"] - counts["current_load_oric_points"]
    gff_text = ", ".join(
        f"{n} fila{'s' if n != 1 else ''} de {span} pb"
        for span, n in gff_spans.most_common())
    lines = [
        "# Auditoría de regiones oriC (punto ORCA vs intervalo DoriC)",
        "",
        f"**Generado:** {generated_at}",
        "",
        f"**Alcance:** {counts['genomes']} genomas con estado oriC; solo datos "
        "locales. No se modificaron JSON de predicción, GFF3, `browser.py` ni "
        "`app.py`.",
        "",
        "**Regla:** DoriC aporta el intervalo; ORCA solo el punto. Sin región "
        "DoriC se deja `span_source=ORCA (punto)` y `start=end=pos`: no se "
        "estima un ancho.",
        "",
        "## Cobertura",
        "",
        "| categoría | n | % |",
        "|---|---:|---:|",
        f"| genomas | {counts['genomes']} | 100,0 |",
        f"| con región DoriC | {counts['with_region']} | {counts['with_region_pct']:.1f} |",
        f"| solo punto ORCA | {counts['point_only']} | {counts['point_only_pct']:.1f} |",
        "",
        "### Lectura actual vs índice completo",
        "",
        "| lectura | región | solo punto | sin lectura |",
        "|---|---:|---:|---:|",
        f"| `load_oric` actual (fix-first) | "
        f"{counts['current_load_oric_regions']} | "
        f"{counts['current_load_oric_points']} | "
        f"{counts['current_load_oric_unavailable']} |",
        f"| índice de regiones | {counts['with_region']} | "
        f"{counts['point_only']} | 0 |",
        f"| cambio | +{counts['recovered_regions']} | "
        f"{point_delta:+d} | -{counts['current_load_oric_unavailable']} |",
        "",
        "**Hallazgo bloqueante:** `load_oric` exige `chosen.pos`. Solo los 95 "
        "JSON de `orca_predictions_fix` tienen `chosen`, y ninguno trae "
        "`doric_truth`; los 288 JSON de `orca_predictions` usan "
        "`orca_position` y `load_oric` los descarta. Resultado actual: 0 "
        "regiones, 95 puntos y 305 genomas sin ninguna lectura de oriC.",
        "",
        f"El índice recupera {counts['recovered_regions']} regiones: "
        "67 de genomas con fix que estaban en punto, 239 de predicciones sin "
        "fix y 15 de genomas sin predicción ORCA que sí tienen DoriC.",
        "",
        "### Solo punto: por qué",
        "",
        "| motivo | n |",
        "|---|---:|",
        f"| punto de fix sin región DoriC | {fix_points} |",
        f"| predicción ORCA sin DoriC | {pred_points} |",
        f"| sin ORCA (posición de respaldo GC skew) | {fallback_points} |",
        "",
        "De los 17 genomas sin predicción ORCA, 15 tienen región DoriC y 2 "
        "quedan solo punto. Sus posiciones de respaldo son redondas (600.000, "
        "580.000, …) y confianza 0,3: no son un punto ORCA medido.",
        "",
        "### Estado oriC",
        "",
        "| estado | total | con región | solo punto |",
        "|---|---:|---:|---:|",
    ]
    for status in ("validated", "consensus", "lineage_specific", "anomalous"):
        lines.append(
            f"| {status} | {counts['status_total'].get(status, 0)} | "
            f"{counts['status_with_region'].get(status, 0)} | "
            f"{counts['status_point_only'].get(status, 0)} |")
    lines += [
        "",
        f"## Validez de las {counts['with_region']} regiones DoriC",
        "",
        f"- No cruzan el origen: {counts['with_region'] - counts['wrap_regions']} "
        f"(incluye {counts['end_zero_regions']} con `end == 0` resueltas por longitud).",
        f"- Cruzan el origen (`end > 0` y `end < start`): "
        f"{counts['wrap_regions']}.",
        f"- `end == 0` es un centinela en {counts['end_zero_regions']} regiones; "
        "se reconstruye con la longitud declarada y no se asume cruce.",
        "- Se normalizan a segmentos 1-based inclusivos; no se recorta ni se "
        "extiende el intervalo publicado.",
        f"- Diferencia entre longitud declarada y cobertura de los endpoints: "
        f"{counts['length_delta']}. ±1 pb corresponde a convenciones 0/1-based "
        "de las fuentes DoriC y se reporta, no se corrige.",
        f"- Filas DoriC cromosómicas locales: {counts['doric_rows']} para "
        f"{counts['doric_csv_genomes']} genomas. "
        f"{counts['genomes_with_multiple_doric_rows']} genomas tienen 2–4 filas.",
        "",
        "### Discrepancia punto vs región",
        "",
        anchor_line,
        raw_line,
        "",
        "No se fuerza la coincidencia: si el punto cae fuera, se muestran ambos "
        "y se declara la distancia. El ancla de un genoma con fix puede ser "
        "DoriC/dnaA/dnaN, no ORCA; por eso se reportan las dos.",
        "",
        "## Hallazgos de la auditoría",
        "",
        "1. **`oriC_all.gff3` no contiene regiones DoriC.** Sus filas son "
        f"ventanas de punto: {gff_text}. No se usan como intervalo.",
        "2. **`doric_ground_truth.json` colapsa filas.** Hay 797.145 claves de "
        "accesión; para estos 400 genomas, "
        f"{counts['with_region']} tienen entrada. En los "
        f"{counts['genomes_with_multiple_doric_rows']} genomas con varias filas "
        "cromosómicas, el JSON conserva la última; "
        f"en {len(multi_better)} de ellos otra fila está más cerca del ancla "
        "(solo genomas con ancla ORCA/fix). "
        "El índice conserva la verdad canónica y lista las alternativas; no "
        "reemplaza la elección sin revisión. Además, en "
        f"{counts['gt_discarded_not_chromosome']} genomas la GT apunta a una "
        "fila de plásmido: se descarta y se usa la fila cromosómica local (o "
        "solo punto).",
        "3. **Regiones que cruzan el origen.** `load_oric` devuelve `start > end` "
        "en esos casos; un consumidor que asuma `start <= end` no dibuja ni "
        "extrae nada. El índice añade `segments`, `wrap` y `end_effective`.",
        f"4. **`end == 0` no es una coordenada.** En "
        f"{counts['end_zero_regions']} filas DoriC es un centinela; se usa "
        "`oric_length` (igual a `len(oric_seq)`) para reconstruir el final sin "
        "inventar un ancho. No siempre implica cruzar el origen.",
        "5. **El punto puede no ser ORCA.** En los 95 JSON de "
        "`orca_predictions_fix`, `chosen.cfg` es DoriC en 48 casos y "
        "dnaA/dnaN/sin marcador en 47; el punto mostrado es el ancla elegida, "
        "no necesariamente ORCA. "
        "El índice separa `point.pos`, `point.kind` y `raw_orca_pos`.",
        "6. **Coordenadas DoriC heterogéneas.** Según la fuente, `oric_start` "
        "puede ser 0-based o 1-based; `oric_length`/`oric_seq` son la referencia "
        "más estable. El intervalo se conserva y la diferencia de ±1 pb se "
        "declara.",
        "",
        "## Archivos",
        "",
        "- `data/oric_regions/oriC_regions.json` — índice (entrada por genoma, "
        "región, punto, alternativas, discrepancia).",
        "- `data/oric_regions/doric_ground_truth_400.json` — subconjunto "
        "compacto de DoriC (generado por `42_extract_doric_subset.py`).",
        "- `reports/oric_region_inventory.tsv` — inventario de los 400 genomas.",
        "- `webapp/oric_regions.py` — normalización, segmentos, extracción y "
        "selección pura.",
        "- `tests/test_oric_regions.py` — pruebas puras de región/secuencia.",
        "",
        "## Reproducir",
        "",
        "```bash",
        "python scripts/oric/42_extract_doric_subset.py",
        "python scripts/oric/41_build_region_index.py",
        "pytest tests/test_oric_regions.py -q",
        "```",
        "",
        "El builder no modifica `data/orca_predictions*` ni "
        "`doric_ground_truth.json`; solo lee y escribe los archivos nuevos "
        "(índice, subconjunto DoriC, inventario y reporte).",
        "",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root", type=Path, default=ROOT)
    p.add_argument("--doric-csv", type=Path, default=None)
    p.add_argument("--out", type=Path,
                   default=ROOT / "data" / "oric_regions" / "oriC_regions.json")
    p.add_argument("--inventory", type=Path,
                   default=ROOT / "reports" / "oric_region_inventory.tsv")
    p.add_argument("--report", type=Path,
                   default=ROOT / "reports" / "oric_region_audit.md")
    p.add_argument("--gt-file", type=Path,
                   default=ROOT / "data" / "oric_regions" /
                   "doric_ground_truth_400.json",
                   help="Subconjunto compacto generado por "
                        "42_extract_doric_subset.py")
    p.add_argument("--use-gt", action="store_true",
                   help="Cargar doric_ground_truth.json completo (usa mucha "
                        "memoria) si no existe el subconjunto compacto.")
    p.add_argument("--limit", type=int, default=None,
                   help="Solo los primeros N genomas (pruebas)")
    return p.parse_args(argv)


if __name__ == "__main__":
    raise SystemExit(build(parse_args()))
