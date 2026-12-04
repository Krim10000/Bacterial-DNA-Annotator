"""Ruta TREEMM: motivos descubiertos por TREEMM, sin PWM curada.

TREEMM devuelve modelos bipartitos (`box1` + spacer + `box2`). Construimos una
PWM contigua con el spacer medio; es una aproximación al modelo completo, no
una implementación exacta de TREEMM.
"""
from __future__ import annotations

import math
import re
import subprocess
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
BINARY = ROOT / "tools" / "bin" / "treemm"
BASES = "ACGT"


def _consensus(matrix: list[dict[str, float]]) -> str:
    out = []
    for row in matrix:
        best = max(row, key=row.get)
        out.append("N" if max(row.values()) < 0.30 else best)
    return "".join(out)


def _information(matrix: list[dict[str, float]]) -> float:
    return sum(math.log2(max(max(row.values()), 1e-9) * 4.0)
               for row in matrix)


def _normalize(rows: list[dict[str, float]]) -> list[dict[str, float]]:
    out = []
    for row in rows:
        total = sum(row.values())
        if total <= 0:
            continue
        out.append({b: row[b] / total for b in BASES})
    return out


def parse_oparams(path: Path) -> list[dict[str, Any]]:
    """Extrae `box1 + spacer + box2` de un `oparams.txt` de TREEMM."""
    motifs: list[dict[str, Any]] = []
    motif_re = re.compile(r"^\s*motif\s+(\d+)\b")
    box1_re = re.compile(r"^\s*(\d+)\s+_pmatbox1\s+([0-9eE+\-. ]+)\s*$")
    box2_re = re.compile(r"^\s*(\d+)\s+_pmatbox2\s+([0-9eE+\-. ]+)\s*$")
    spacer_re = re.compile(r"\blspacer\s+(\d+)")
    box1_len_re = re.compile(r"\b_lbox1\s+(\d+)")
    box2_len_re = re.compile(r"\b_lbox2\s+(\d+)")
    current: dict[str, Any] | None = None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if motif_re.match(line):
            if current and current.get("box1"):
                motifs.append(_finish(current))
            current = {
                "spacer": int(spacer_re.search(line).group(1))
                if spacer_re.search(line) else 0,
                "lbox1": int(box1_len_re.search(line).group(1))
                if box1_len_re.search(line) else 0,
                "lbox2": int(box2_len_re.search(line).group(1))
                if box2_len_re.search(line) else 0,
                "box1": [], "box2": [],
            }
            continue
        if current is None:
            continue
        m1 = box1_re.match(line)
        if m1:
            vals = [float(x) for x in m1.group(2).split()[:4]]
            if len(vals) == 4:
                current["box1"].append(dict(zip(BASES, vals)))
            continue
        m2 = box2_re.match(line)
        if m2:
            vals = [float(x) for x in m2.group(2).split()[:4]]
            if len(vals) == 4:
                current["box2"].append(dict(zip(BASES, vals)))
    if current and current.get("box1"):
        motifs.append(_finish(current))
    return motifs


def _finish(raw: dict[str, Any]) -> dict[str, Any]:
    box1 = _normalize(raw["box1"])
    box2 = _normalize(raw["box2"])
    spacer = max(0, min(30, int(raw.get("spacer") or 0)))
    matrix = list(box1)
    if box2:
        matrix += [{b: 0.25 for b in BASES} for _ in range(spacer)]
        matrix += box2
    return {
        "matrix": matrix,
        "width": len(matrix),
        "consensus": _consensus(matrix),
        "information": round(_information(matrix), 2),
        "box1_width": len(box1),
        "box2_width": len(box2),
        "spacer_bp": spacer,
    }


def run_treemm(promoter_seqs: list[str], outdir: Path, *,
               nmotifs: int = 4, seed: int = 0,
               timeout: int = 300) -> list[dict[str, Any]]:
    if not BINARY.is_file():
        return []
    valid = [s for s in promoter_seqs if s]
    if len(valid) < 6:
        return []
    length = min(100, min(len(s) for s in valid))
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    seq_path = outdir / "promoters.seq"
    with seq_path.open("w", encoding="utf-8") as fh:
        fh.write(f"{len(valid)} {length}\n")
        for i, seq in enumerate(valid):
            fh.write(f"p{i}\t{seq[-length:]}\n")
    try:
        subprocess.run(
            [str(BINARY), "-seq", str(seq_path.resolve()),
             "-nmotifs", str(nmotifs), "-niter", "80",
             "-nheur", "20", "-rseed", str(seed)],
            cwd=str(outdir), capture_output=True, text=True,
            timeout=timeout, check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return []
    params = outdir / "oparams.txt"
    if not params.exists():
        return []
    motifs = parse_oparams(params)[:nmotifs]
    for index, motif in enumerate(motifs, 1):
        motif.update({
            "motif_id": f"treemm:{index}",
            "seed": "TREEMM",
            "source": "treemm",
            "n_sites": 0,
            "enrichment": 1.0,
        })
    return motifs
