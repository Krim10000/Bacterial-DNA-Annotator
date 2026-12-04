#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Embudo catalítico 141 con adaptadores y benchmark oficial.

Motor común:
- mismo genoma/proteoma,
- familia/EC,
- motivo o PWM,
- reducción por dominios/localización/exposición (stubs documentados),
- solo el top pasa a docking.

Implementado: adaptador de **proteasas** por motivo (HExxH/HxH/HxxxH/CxxC).
Los adaptadores de esterasas, glicosidasas, oxidorreductasas y transferasas
quedan como stubs explícitos: requieren Rhea/BRENDA/CAZy y no se finge que ya
estén resueltos.

Benchmark:
- ``labels.tsv``: 40 enzimas RCSB EC vs 40 sigma factors curados.
- ``labels_audited.tsv``: 20 enzimas curadas vs 30 no enzimas; ambiguas fuera.
- Subconjunto de proteasas: solo 2 EC 3.4; se reporta n y no se calibra.
- No hay etiquetas oficiales de **sustrato** en local; el benchmark de sustrato
  no es posible y se declara como tal.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data" / "sigma" / "structures"
BENCH = ROOT / "data" / "benchmark" / "structural_filters"
OUT_BENCH = ROOT / "data" / "benchmark" / "catalytic_funnel"
VERSION = "catalytic_funnel_v1_2026-11-29"
MOTIFS = {
    "HExxH": r"HE..H",
    "HxH": r"H.H",
    "HxxxH": r"H...H",
    "CxxC": r"C..C",
    "HXXEH": r"H..EH",
}
#: Adaptadores previstos. Solo ``protease`` está implementado; el resto
#: declara explícitamente qué dato falta. No se finge una implementación.
ADAPTERS = {
    "protease": {"substrate": "proteome", "specificity": "motif/PWM",
                 "implemented": True, "requires": "MEROPS PWM"},
    "esterase_phosphatase": {"substrate": "metabolome", "specificity": "Rhea/BRENDA",
                             "implemented": False, "requires": "Rhea/BRENDA"},
    "glycosidase": {"substrate": "glycome", "specificity": "CAZy",
                    "implemented": False, "requires": "CAZy"},
    "oxidoreductase": {"substrate": "metabolome", "specificity": "Rhea/BRENDA",
                       "implemented": False, "requires": "Rhea/BRENDA"},
    "transferase": {"substrate": "metabolome", "specificity": "Rhea/BRENDA",
                    "implemented": False, "requires": "Rhea/BRENDA"},
}
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
       "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
       "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
       "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


def cell(value: Any) -> str:
    return "" if value is None else str(value).strip()


def pdb_sequence(path: Path) -> str:
    chains: dict[str, list[tuple[str, int]]] = {}
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM") or line[12:16].strip() != "CA":
            continue
        chain = line[21]
        try:
            number = int(line[22:26])
        except ValueError:
            continue
        chains.setdefault(chain, []).append(
            (AA3.get(line[17:20].strip(), "X"), number))
    if not chains:
        return ""
    best = max(chains.values(), key=len)
    best.sort(key=lambda x: x[1])
    return "".join(aa for aa, _ in best)


def motif_hits(sequence: str) -> list[dict]:
    hits = []
    for name, pattern in MOTIFS.items():
        for match in re.finditer(pattern, sequence):
            hits.append({"motif": name, "start": match.start() + 1,
                         "end": match.end(), "sequence": match.group(0)})
    return sorted(hits, key=lambda h: h["start"])


def load_pwm(path: Path) -> dict[str, dict[str, float]]:
    table: dict[str, dict[str, float]] = {}
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            table.setdefault(row["position"], {})[row["aa"]] = float(
                row["log_odds"])
    return table


def score_pwm(window: str, pwm: dict[str, dict[str, float]]) -> float:
    order = ("P4", "P3", "P2", "P1", "P1p", "P2p", "P3p", "P4p")
    if len(window) != len(order):
        return float("-inf")
    return sum(pwm.get(pos, {}).get(aa, -4.0)
               for pos, aa in zip(order, window))


def read_fasta(path: Path) -> list[tuple[str, str]]:
    out, name, chunks = [], "", []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(">"):
            if name:
                out.append((name, "".join(chunks)))
            name = line[1:].strip()
            chunks = []
        else:
            chunks.append(line.strip())
    if name:
        out.append((name, "".join(chunks)))
    return out


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return 0.0, 0.0
    p = k / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return max(0.0, centre - half), min(1.0, centre + half)


def metrics(y_true: list[int], y_pred: list[int]) -> dict:
    tp = sum(1 for t, p in zip(y_true, y_pred) if t == 1 and p == 1)
    fp = sum(1 for t, p in zip(y_true, y_pred) if t == 0 and p == 1)
    fn = sum(1 for t, p in zip(y_true, y_pred) if t == 1 and p == 0)
    tn = sum(1 for t, p in zip(y_true, y_pred) if t == 0 and p == 0)
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    f1 = (2 * precision * recall / (precision + recall)
          if precision + recall else 0.0)
    return {"n": len(y_true), "pos": sum(y_true), "neg": len(y_true) - sum(y_true),
            "tp": tp, "fp": fp, "fn": fn, "tn": tn,
            "precision": round(precision, 4), "recall": round(recall, 4),
            "f1": round(f1, 4),
            "precision_ci": [round(x, 4) for x in wilson(tp, tp + fp)],
            "recall_ci": [round(x, 4) for x in wilson(tp, tp + fn)]}


def load_labels(path: Path, audited: bool) -> list[dict]:
    rows = []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if audited:
                label = cell(r.get("recommended_label"))
                if label not in ("0", "1"):
                    continue
                status = cell(r.get("label_status"))
                if status == "construct_mismatch":
                    continue
                rows.append({"pdb": cell(r.get("pdb")), "label": int(label)})
            else:
                rows.append({"pdb": cell(r.get("pdb")),
                             "label": int(cell(r.get("label")))})
    return rows


def read_sites(path: Path) -> list[dict]:
    rows = []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            window = "".join(r.get(p, "") for p in
                             ("P4", "P3", "P2", "P1", "P1p", "P2p",
                              "P3p", "P4p"))
            if len(window) == 8 and all(a in "ACDEFGHIKLMNPQRSTVWY"
                                        for a in window):
                rows.append({"window": window, "substrate": r.get("substrate", ""),
                             "family": r.get("merops_id", "")})
    return rows


def pwm_from_sites(rows: list[dict]) -> dict[str, dict[str, float]]:
    aa = "ACDEFGHIKLMNPQRSTVWY"
    positions = ("P4", "P3", "P2", "P1", "P1p", "P2p", "P3p", "P4p")
    pwm = {}
    for idx, pos in enumerate(positions):
        counts = {a: sum(1 for r in rows if r["window"][idx] == a) + 0.5
                  for a in aa}
        total = sum(counts.values())
        pwm[pos] = {a: math.log2((counts[a] / total) / 0.05) for a in aa}
    return pwm


def _auc(pos: list[float], neg: list[float]) -> float:
    if not pos or not neg:
        return 0.0
    wins = sum(1 for p in pos for n in neg if p > n)
    ties = sum(1 for p in pos for n in neg if p == n)
    return round((wins + 0.5 * ties) / (len(pos) * len(neg)), 4)


def _best_threshold(pos: list[float], neg: list[float]) -> float:
    values = sorted(set(pos + neg))
    best, threshold = -1.0, 0.0
    for value in values:
        tp = sum(1 for x in pos if x >= value)
        fp = sum(1 for x in neg if x >= value)
        fn = len(pos) - tp
        precision = tp / (tp + fp) if tp + fp else 0.0
        recall = tp / (tp + fn) if tp + fn else 0.0
        f1 = (2 * precision * recall / (precision + recall)
              if precision + recall else 0.0)
        if f1 > best:
            best, threshold = f1, value
    return threshold


def heldout_benchmark(sites_path: Path, seed: int = 42) -> dict:
    import random
    rows = read_sites(sites_path)
    rng = random.Random(seed)
    groups = sorted({r["substrate"] for r in rows})
    rng.shuffle(groups)
    folds = [set(groups[i::5]) for i in range(5)]
    results = []
    for fold in folds:
        train = [r for r in rows if r["substrate"] not in fold]
        test = [r for r in rows if r["substrate"] in fold]
        if not train or not test:
            continue
        pwm = pwm_from_sites(train)
        train_pos = [score_pwm(r["window"], pwm) for r in train]
        train_neg = []
        for r in train:
            chars = list(r["window"])
            for _ in range(10):
                rng.shuffle(chars)
                train_neg.append(score_pwm("".join(chars), pwm))
        threshold = _best_threshold(train_pos, train_neg)
        test_pos = [score_pwm(r["window"], pwm) for r in test]
        test_neg = []
        for r in test:
            chars = list(r["window"])
            for _ in range(10):
                rng.shuffle(chars)
                test_neg.append(score_pwm("".join(chars), pwm))
        tp = sum(1 for x in test_pos if x >= threshold)
        fp = sum(1 for x in test_neg if x >= threshold)
        fn = len(test_pos) - tp
        precision = tp / (tp + fp) if tp + fp else 0.0
        recall = tp / (tp + fn) if tp + fn else 0.0
        f1 = (2 * precision * recall / (precision + recall)
              if precision + recall else 0.0)
        results.append({"fold": len(results) + 1, "n_train": len(train),
                        "n_test": len(test), "auc": _auc(test_pos, test_neg),
                        "threshold": round(threshold, 4),
                        "precision": round(precision, 4),
                        "recall": round(recall, 4), "f1": round(f1, 4)})
    family = []
    for fam in sorted({r["family"] for r in rows}):
        train = [r for r in rows if r["family"] != fam]
        test = [r for r in rows if r["family"] == fam]
        if len(test) < 5 or not train:
            continue
        pwm = pwm_from_sites(train)
        pos = [score_pwm(r["window"], pwm) for r in test]
        neg = []
        for r in test:
            chars = list(r["window"])
            for _ in range(10):
                rng.shuffle(chars)
                neg.append(score_pwm("".join(chars), pwm))
        family.append({"family": fam, "n_test": len(test),
                       "auc": _auc(pos, neg)})
    return {"n_sites": len(rows), "folds": results,
            "leave_one_family_out": family,
            "note": ("GroupKFold por sustrato; negativos = barajado del sitio; "
                     "no son sustratos negativos biológicos.")}


def pwm_benchmark(sites_path: Path) -> dict:
    """Benchmark retrospectivo del PWM M16 (in-sample, no held-out)."""
    rows = []
    with sites_path.open(encoding="utf-8", errors="replace", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            window = "".join(r.get(p, "") for p in
                             ("P4", "P3", "P2", "P1", "P1p", "P2p",
                              "P3p", "P4p"))
            if len(window) == 8 and all(a in "ACDEFGHIKLMNPQRSTVWY"
                                        for a in window):
                rows.append(window)
    if not rows:
        return {"n": 0, "auc": None, "note": "sin sitios completos"}
    aa = "ACDEFGHIKLMNPQRSTVWY"
    positions = ("P4", "P3", "P2", "P1", "P1p", "P2p", "P3p", "P4p")
    pwm = {}
    for idx, pos in enumerate(positions):
        counts = {a: sum(1 for w in rows if w[idx] == a) + 0.5 for a in aa}
        total = sum(counts.values())
        pwm[pos] = {a: math.log2((counts[a] / total) / 0.05) for a in aa}
    import random
    rng = random.Random(42)
    site_scores = [score_pwm(w, pwm) for w in rows]
    background = []
    for w in rows:
        for _ in range(10):
            chars = list(w)
            rng.shuffle(chars)
            background.append(score_pwm("".join(chars), pwm))
    wins = sum(1 for s in site_scores for b in background if s > b)
    total = len(site_scores) * len(background)
    return {"n": len(rows), "auc": round(wins / total, 4),
            "median_site": round(sorted(site_scores)[len(site_scores) // 2], 4),
            "median_shuffled": round(sorted(background)[len(background) // 2], 4),
            "note": ("retrospectivo/in-sample; mismo MEROPS que el PWM; "
                     "no es benchmark de sustrato held-out")}


def benchmark() -> dict:
    OUT_BENCH.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, path, audited in (
            ("labels80", BENCH / "labels.tsv", False),
            ("labels_audited60", BENCH / "labels_audited.tsv", True)):
        labels = load_labels(path, audited)
        y_true, y_pred = [], []
        for item in labels:
            folder = "pos" if item["label"] == 1 else "neg"
            pdb = BENCH / "pdb" / folder / item["pdb"]
            if not pdb.is_file():
                continue
            seq = pdb_sequence(pdb)
            if not seq:
                continue
            y_true.append(item["label"])
            y_pred.append(1 if motif_hits(seq) else 0)
        m = metrics(y_true, y_pred)
        m.update({"dataset": name, "predictor": "motif_gate",
                  "note": "HExxH/HxH/HxxxH/CxxC/HXXEH; no es un clasificador de enzima"})
        rows.append(m)
    # subconjunto de proteasas oficiales (EC 3.4)
    v4 = BENCH / "v4" / "run" / "v4_mcsa_ec_coverage.tsv"
    protease_pdbs = set()
    if v4.is_file():
        with v4.open(encoding="utf-8", errors="replace", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if cell(r.get("ec")).startswith("3.4"):
                    protease_pdbs.add(cell(r.get("pdb")))
    labels = load_labels(BENCH / "labels.tsv", False)
    y_true, y_pred = [], []
    for item in labels:
        is_protease = item["pdb"] in protease_pdbs
        if item["label"] == 1 and not is_protease:
            continue
        folder = "pos" if item["label"] == 1 else "neg"
        pdb = BENCH / "pdb" / folder / item["pdb"]
        if not pdb.is_file():
            continue
        seq = pdb_sequence(pdb)
        if not seq:
            continue
        y_true.append(1 if is_protease else 0)
        y_pred.append(1 if motif_hits(seq) else 0)
    m = metrics(y_true, y_pred)
    m.update({"dataset": "protease_ec34_subset", "predictor": "motif_gate",
              "note": f"solo {sum(y_true)} proteasas EC 3.4; n insuficiente"})
    rows.append(m)
    with (OUT_BENCH / "benchmark.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    pwm = pwm_benchmark(ROOT / "data" / "reference" / "merops_m16_sites.tsv")
    (OUT_BENCH / "pwm_m16_benchmark.json").write_text(
        json.dumps({"version": VERSION, **pwm}, ensure_ascii=False,
                   indent=2) + "\n", encoding="utf-8")
    (OUT_BENCH / "benchmark.json").write_text(
        json.dumps({"version": VERSION, "rows": rows, "pwm_m16": pwm,
                    "limit": ("No hay etiquetas oficiales de sustrato; no se "
                              "puede calibrar el sustrato. El benchmark mide el "
                              "gate de motivo y el PWM retrospectivo, no la "
                              "especificidad held-out.")},
                   ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    return {"rows": rows, "pwm": pwm}


def funnel(protease: str, pocket: str, proteome: Path, out: Path,
           pwm_path: Path | None = None, top: int = 50,
           skip_motif: bool = False) -> dict:
    with (BASE / "candidate_decision_matrix.tsv").open(encoding="utf-8") as fh:
        matrix = list(csv.DictReader(fh, delimiter="\t"))
    row = next((r for r in matrix if r["accession"] == protease
                and r["pocket_rank"] == pocket), None)
    if row is None:
        cross = next((r for r in csv.DictReader(
            (BASE / "pocket_catalytic_cross.tsv").open(encoding="utf-8"),
            delimiter="\t") if r.get("accession") == protease
            and r.get("pocket_rank") == pocket), None)
        if cross is None:
            raise SystemExit("Proteasa no encontrada en matriz ni cruce catalítico.")
        row = {"accession": protease, "pocket_rank": pocket,
               "genome": cross.get("genome", ""),
               "protein_id": cross.get("protein_id", "")}
    seq = pdb_sequence(BASE / "pdb" / f"{protease}.pdb")
    hits = motif_hits(seq)
    if not hits and not skip_motif:
        raise SystemExit("La proteasa no tiene motivos HExxH/HxH/HxxxH/CxxC")
    pwm = load_pwm(pwm_path) if pwm_path else None
    candidates = []
    if pwm:
        for protein_id, target in read_fasta(proteome):
            if protein_id == row.get("protein_id"):
                continue
            best = None
            for start in range(0, len(target) - 8 + 1):
                window = target[start:start + 8]
                if "X" in window or "*" in window:
                    continue
                score = score_pwm(window, pwm)
                if best is None or score > best[0]:
                    best = (score, start + 1, window)
            if best is not None:
                candidates.append({
                    "protease": protease, "pocket_rank": pocket,
                    "genome": row.get("genome", ""),
                    "protein_id": protein_id, "pwm_score": round(best[0], 4),
                    "start": best[1], "window": best[2],
                    "tier": "pwm_m16",
                    "note": "PWM MEROPS M16; sin dominio/exposición/localización",
                })
        scored = len(candidates)
        candidates.sort(key=lambda r: -r["pwm_score"])
        candidates = candidates[:top]
    else:
        motifs = {h["motif"] for h in hits}
        for protein_id, target in read_fasta(proteome):
            if protein_id == row.get("protein_id"):
                continue
            target_hits = [h for h in motif_hits(target) if h["motif"] in motifs]
            if not target_hits:
                continue
            candidates.append({
                "protease": protease, "pocket_rank": pocket,
                "genome": row.get("genome", ""),
                "protein_id": protein_id,
                "n_hits": len(target_hits),
                "motifs": ";".join(h["motif"] for h in target_hits),
                "positions": ";".join(str(h["start"]) for h in target_hits),
                "tier": "motif_only",
                "note": "sin PWM MEROPS, sin dominio/exposición/localización",
            })
    tag = f"{protease}_p{pocket}"
    with (out / f"catalytic_funnel_{tag}.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(candidates[0].keys()),
                           delimiter="\t") if candidates else None
        if w:
            w.writeheader(); w.writerows(candidates)
    summary = {
        "version": VERSION, "adapter": "protease",
        "protease": protease, "pocket": pocket,
        "proteome_proteins": len(read_fasta(proteome)),
        "protease_motifs": sorted({h["motif"] for h in hits}),
        "n_scored_proteins": scored if pwm else len(candidates),
        "candidate_proteins": len(candidates),
        "status": ("pwm_scored" if pwm else "uncalibrated_prefilter"),
        "note": ("PWM M16 MEROPS" if pwm else
                 "solo motivo: sin PWM, sin dominio, sin exposición, sin "
                 "localización; no es predicción de sustrato"),
    }
    (out / f"catalytic_funnel_{tag}_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    return summary


def selftest() -> str:
    assert motif_hits("MHEAAH")[0]["motif"] == "HExxH"
    assert any(h["motif"] == "HXXEH" for h in motif_hits("MHEAAH")) is False
    assert any(h["motif"] == "HXXEH" for h in motif_hits("MHAAEH"))
    m = metrics([1, 1, 0, 0], [1, 0, 1, 0])
    assert m["tp"] == 1 and m["fn"] == 1 and m["fp"] == 1 and m["tn"] == 1
    return "catalytic funnel OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--benchmark", action="store_true")
    ap.add_argument("--benchmark-heldout", action="store_true")
    ap.add_argument("--adapter", default="protease")
    ap.add_argument("--list-adapters", action="store_true")
    ap.add_argument("--protease", default="Q68XF0")
    ap.add_argument("--pwm", type=Path, default=None)
    ap.add_argument("--skip-motif", action="store_true",
                    help="No exige motivos M16; usar con PWM de otra familia.")
    ap.add_argument("--top", type=int, default=50)
    ap.add_argument("--pocket", default="4")
    ap.add_argument("--proteome", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=BASE)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest())
        return 0
    if args.list_adapters:
        print(json.dumps(ADAPTERS, ensure_ascii=False, indent=1))
        return 0
    if args.adapter != "protease":
        spec = ADAPTERS.get(args.adapter, {})
        raise SystemExit(f"Adaptador {args.adapter!r} no implementado; "
                         f"requiere: {spec.get('requires', 'datos no definidos')}")
    if args.benchmark_heldout:
        result = heldout_benchmark(ROOT / "data" / "reference"
                                   / "merops_m16_sites.tsv")
        (OUT_BENCH / "pwm_heldout.json").write_text(
            json.dumps(result, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")
        print(json.dumps(result, ensure_ascii=False, indent=1))
        return 0
    if args.benchmark:
        result = benchmark()
        print(json.dumps(result, ensure_ascii=False, indent=1))
        return 0
    proteome = args.proteome
    if proteome is None:
        with (BASE / "candidate_decision_matrix.tsv").open(encoding="utf-8") as fh:
            matrix = list(csv.DictReader(fh, delimiter="\t"))
        row = next(r for r in matrix if r["accession"] == args.protease
                   and r["pocket_rank"] == args.pocket)
        proteome = (ROOT / "data" / "annotations_ab_initio"
                    / row["genome"] / "proteins.faa")
    summary = funnel(args.protease, args.pocket, proteome, args.out,
                     args.pwm, args.top, args.skip_motif)
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
