#!/usr/bin/env python3
"""Construye regiones intergénicas de E. coli K-12 y las escanea con los motivos TF.

Reutiliza las funciones de ``33_scan_tf_motifs.py`` (sin modificarlo).
Salida: regiones intergénicas y hits candidatos, **no** regulación confirmada.

Construcción de regiones
------------------------
1. Se ordenan los genes por ``contig/start/end`` y se calculan los huecos
   literales ``gap = next.start - prev.end - 1`` (solo ``gap > 0``).
2. Se calcula la unión de intervalos génicos para depurar anotaciones
   solapadas/anidadas: 10 huecos literales caen por completo dentro de otro gen
   y 33 empiezan dentro de un gen que se extiende más allá del gen anterior.
   Las regiones finales son los segmentos **no codificantes** entre genes.
3. Los extremos del cromosoma (antes del primer gen / después del último) no
   son intergénicos y se excluyen, pero se cuantifican en el resumen.

Escaneo
-------
- PWMs de GntR/CytR/GalR (``data/regulondb/gt/tf_pwms.tsv``).
- Secuencias exactas de LacI/Zur (``tf_motif_evidence.tsv``).
- Ambas hebras. Las coordenadas de los hits son 1-based sobre la hebra forward;
  ``hit_sequence`` se escribe en la orientación del motivo.
- Umbral PWM fijo (por defecto 5.0), heredado de ``33_scan_tf_motifs.py`` y
  ``34_motif_background.py``. No es un umbral calibrado ni una probabilidad.

Uso
---
    python3 scripts/structure/35_scan_intergenic_motifs.py \\
        --genes data/regulation/ecoli_k12/genes.tsv \\
        --operons data/regulation/ecoli_k12/operons.tsv \\
        --motifs data/benchmark/structural_filters/v4/run/tf_motif_evidence.tsv \\
        --pwms data/regulondb/gt/tf_pwms.tsv \\
        --genome data/allostery/work/ecoli_k12.fna \\
        --regions-out data/benchmark/structural_filters/v4/run/intergenic_regions.tsv \\
        --hits-out data/benchmark/structural_filters/v4/run/motif_hits_intergenic.tsv
"""
from __future__ import annotations

import argparse
import bisect
import csv
import json
import sys
from importlib import import_module
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/structure"))
scan = import_module("33_scan_tf_motifs")  # noqa: E402  (módulo empieza con dígito)

try:  # numpy acelera el barrido de PWMs; hay fallback puro si no está.
    import numpy as np
except Exception:  # pragma: no cover - entorno sin numpy
    np = None

REGION_FIELDS = [
    "genome", "region_id", "contig", "start", "end", "length_bp",
    "left_gene", "left_locus_tag", "left_strand", "left_end",
    "right_gene", "right_locus_tag", "right_strand", "right_start",
    "operon_id", "left_operon_id", "right_operon_id", "operon_context",
    "within_max_len", "notes",
]
HIT_FIELDS = [
    "genome", "region_id", "contig", "start", "end", "tf", "motif_type",
    "hit_sequence", "score", "strand", "source", "evidence", "confidence",
    "notes", "hit_rank", "region_start", "region_end", "left_gene", "right_gene",
    "operon_id",
]

_COMP = str.maketrans("ACGT", "TGCA")
if np is not None:
    _CODE = np.full(256, 255, dtype=np.int16)
    for _k, _b in enumerate("ACGT"):
        _CODE[ord(_b)] = _k


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


# ---------------------------------------------------------------------------
# Genes, unión de intervalos y regiones
# ---------------------------------------------------------------------------
def load_genes(path: Path) -> list[dict]:
    rows = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        try:
            r["start"] = int(r["start"])
            r["end"] = int(r["end"])
        except (KeyError, ValueError):
            continue
        if r["start"] < 1 or r["end"] < r["start"]:
            continue
        rows.append(r)
    return rows


def merge_intervals(genes: list[dict]) -> list[list[int]]:
    """Unión de intervalos 1-based inclusivos (genes que se tocan se fusionan)."""
    iv = sorted((g["start"], g["end"]) for g in genes)
    union: list[list[int]] = []
    for s, e in iv:
        if union and s <= union[-1][1] + 1:
            union[-1][1] = max(union[-1][1], e)
        else:
            union.append([s, e])
    return union


def complement(union: list[list[int]], genome_len: int) -> list[tuple[int, int]]:
    """Segmentos no codificantes 1-based inclusivos, incluidos los terminales."""
    out: list[tuple[int, int]] = []
    prev = 1
    for s, e in union:
        if s > prev:
            out.append((prev, s - 1))
        prev = max(prev, e + 1)
    if prev <= genome_len:
        out.append((prev, genome_len))
    return out


def load_operon_map(path: Path) -> tuple[dict[str, str], set[str]]:
    """locus_tag -> operon_id (solo mapeos inequívocos)."""
    mapping: dict[str, str] = {}
    ambiguous: set[str] = set()
    for r in csv.DictReader(open(path), delimiter="\t"):
        oid = r.get("operon_id", "")
        for tag in (r.get("genes") or "").split(","):
            tag = tag.strip()
            if not tag:
                continue
            if tag in mapping and mapping[tag] != oid:
                ambiguous.add(tag)
            else:
                mapping[tag] = oid
    for tag in ambiguous:
        mapping.pop(tag, None)
    return mapping, ambiguous


def build_regions(genes: list[dict], contig_lens: dict[str, int],
                  operon_map: dict[str, str], max_len: int
                  ) -> tuple[list[dict], dict]:
    """Regiones no codificantes entre genes + estadísticas de construcción."""
    by_contig: dict[str, list[dict]] = {}
    for g in genes:
        by_contig.setdefault(g["contig"], []).append(g)

    regions: list[dict] = []
    stats = {
        "literal_gaps": 0, "regions_trimmed": 0, "regions_dropped_nested": 0,
        "terminal_segments_excluded": 0, "region_bp": 0, "max_region_bp": 0,
        "regions_gt_max_len": 0,
        "operon_context": {}, "ambiguous_operon_tags": 0,
    }
    for contig in sorted(by_contig):
        cgenes = sorted(by_contig[contig], key=lambda g: (g["start"], g["end"]))
        union = merge_intervals(cgenes)
        segments = complement(union, contig_lens[contig])

        # Gen(es) que terminan justo antes / empiezan justo después de un corte.
        by_end: dict[int, list[dict]] = {}
        by_start: dict[int, list[dict]] = {}
        for g in cgenes:
            by_end.setdefault(g["end"], []).append(g)
            by_start.setdefault(g["start"], []).append(g)

        # Huecos literales: entre genes consecutivos ordenados por start.
        literal: list[tuple[int, int, dict, dict]] = []
        for a, b in zip(cgenes, cgenes[1:]):
            gap = b["start"] - a["end"] - 1
            if gap > 0:
                literal.append((a["end"] + 1, b["start"] - 1, a, b))
        stats["literal_gaps"] += len(literal)

        # Cada hueco literal se reconcilia con los segmentos no codificantes.
        seg_starts = [s for s, _ in segments]
        seg_of_literal: dict[tuple[int, int], tuple[int, int]] = {}
        dropped: set[tuple[int, int]] = set()
        for ls, le, _la, _lb in literal:
            j = bisect.bisect_left(seg_starts, ls)
            hits = []
            for k in (j - 1, j, j + 1):
                if 0 <= k < len(segments):
                    rs, re = segments[k]
                    if rs <= le and re >= ls and not (re < ls or rs > le):
                        hits.append((rs, re))
            hits = [h for h in hits if h[0] >= ls and h[1] <= le]
            if hits:
                seg_of_literal[(ls, le)] = hits[0]
            else:
                dropped.add((ls, le))
        stats["regions_dropped_nested"] += len(dropped)
        stats["regions_trimmed"] += sum(
            1 for (ls, le), (rs, re) in seg_of_literal.items()
            if (rs, re) != (ls, le)
        )

        # Mapa inverso: segmento -> hueco literal que lo origina (para notas).
        seg_to_literal = {v: k for k, v in seg_of_literal.items()}

        for rs, re in segments:
            left_list = by_end.get(rs - 1, [])
            right_list = by_start.get(re + 1, [])
            if not left_list or not right_list:
                stats["terminal_segments_excluded"] += 1
                continue
            # Gen que realmente alcanza la frontera (mayor start si hay empate).
            left = max(left_list, key=lambda g: (g["start"], g["end"], g["gene_id"]))
            # Gen que realmente empieza en la frontera (menor end si hay empate).
            right = min(right_list, key=lambda g: (g["end"], g["start"], g["gene_id"]))

            lop = operon_map.get(left["locus_tag"], "")
            rop = operon_map.get(right["locus_tag"], "")
            shared = lop if (lop and lop == rop) else ""
            if lop and rop:
                context = "intra_operon" if lop == rop else "inter_operon"
            elif lop or rop:
                context = "one_operon_unmapped"
            else:
                context = "unmapped"
            stats["operon_context"][context] = stats["operon_context"].get(context, 0) + 1

            length = re - rs + 1
            if length > max_len:
                stats["regions_gt_max_len"] += 1
            stats["max_region_bp"] = max(stats["max_region_bp"], length)
            stats["region_bp"] += length

            notes = []
            lit = seg_to_literal.get((rs, re))
            if lit and (lit[0], lit[1]) != (rs, re):
                # El hueco literal empezaba dentro de otro gen (anotación anidada).
                la, lb = _literal_left_right(cgenes, lit)
                notes.append(
                    f"recortada: hueco literal {la['gene_name']}->{lb['gene_name']} "
                    f"({lit[0]}..{lit[1]}) solapaba genes anotados"
                )
            if length > max_len:
                notes.append(f"region >{max_len} pb; escaneada completa")

            regions.append({
                "genome": cgenes[0]["genome"],
                "region_id": f"{cgenes[0]['genome']}:{contig}:{rs}-{re}",
                "contig": contig,
                "start": rs,
                "end": re,
                "length_bp": length,
                "left_gene": left["gene_name"],
                "left_locus_tag": left["locus_tag"],
                "left_strand": "+" if str(left["strand"]) == "1" else "-",
                "left_end": left["end"],
                "right_gene": right["gene_name"],
                "right_locus_tag": right["locus_tag"],
                "right_strand": "+" if str(right["strand"]) == "1" else "-",
                "right_start": right["start"],
                "operon_id": shared,
                "left_operon_id": lop,
                "right_operon_id": rop,
                "operon_context": context,
                "within_max_len": "yes" if length <= max_len else "no",
                "notes": "; ".join(notes),
            })
    regions.sort(key=lambda r: (r["contig"], r["start"], r["end"]))
    return regions, stats


def _literal_left_right(cgenes: list[dict], lit: tuple[int, int]) -> tuple[dict, dict]:
    """Recupera los genes literales que bordean un hueco (solo para notas)."""
    ls, le = lit
    left = max((g for g in cgenes if g["end"] == ls - 1),
               key=lambda g: (g["start"], g["end"], g["gene_id"]))
    right = min((g for g in cgenes if g["start"] == le + 1),
                key=lambda g: (g["end"], g["start"], g["gene_id"]))
    return left, right


# ---------------------------------------------------------------------------
# Escaneo de motivos
# ---------------------------------------------------------------------------
def _pwm_scores_np(seq: str, pwm: list[list[float]]):
    """Scores forward/reverse para todas las ventanas (vectorizado)."""
    w = len(pwm)
    arr = _CODE[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    if (arr > 3).any():
        return None, None
    win = np.lib.stride_tricks.sliding_window_view(arr, w)
    p = np.asarray(pwm, dtype=np.float64)
    cols = np.arange(w)
    fwd = p[cols, win].sum(axis=1)
    rev = p[cols, 3 - win[:, ::-1]].sum(axis=1)
    return fwd, rev


def pwm_hits(seq: str, pwm: list[list[float]], min_score: float
             ) -> list[tuple[float, int, int, str, str]]:
    """Hits PWM no solapados (por TF), ambas hebras.

    Devuelve (score, offset_ini, offset_fin, strand, hit_sequence) con offsets
    0-based dentro de ``seq``. El score se recalcula con ``scan.score_pwm`` para
    que coincida exactamente con la implementación de referencia.
    """
    w = len(pwm)
    if len(seq) < w:
        return []
    candidates: list[tuple[float, int, int, str, str]] = []
    fwd_scores = rev_scores = None
    if np is not None:
        fwd_scores, rev_scores = _pwm_scores_np(seq, pwm)
    if fwd_scores is not None:
        for i in np.nonzero(fwd_scores >= min_score - 1e-9)[0]:
            i = int(i)
            s = scan.score_pwm(seq[i:i + w], pwm)
            if s >= min_score:
                candidates.append((s, i, i + w - 1, "+", seq[i:i + w]))
        for i in np.nonzero(rev_scores >= min_score - 1e-9)[0]:
            i = int(i)
            rc = revcomp(seq[i:i + w])
            s = scan.score_pwm(rc, pwm)
            if s >= min_score:
                candidates.append((s, i, i + w - 1, "-", rc))
    else:  # fallback sin numpy
        for i in range(len(seq) - w + 1):
            fwd = seq[i:i + w]
            if set(fwd) - set("ACGT"):
                continue  # N u otro símbolo: no puntuar
            s = scan.score_pwm(fwd, pwm)
            if s >= min_score:
                candidates.append((s, i, i + w - 1, "+", fwd))
            rc = revcomp(fwd)
            s = scan.score_pwm(rc, pwm)
            if s >= min_score:
                candidates.append((s, i, i + w - 1, "-", rc))

    # Greedy: mejor score primero; se descartan solapamientos con el mismo TF.
    candidates.sort(key=lambda c: (-c[0], c[1], c[3]))
    kept: list[tuple[float, int, int, str, str]] = []
    for c in candidates:
        if all(c[2] < k[1] or c[1] > k[2] for k in kept):
            kept.append(c)
    return sorted(kept, key=lambda c: (c[1], c[3]))


def _find_all(seq: str, sub: str) -> list[int]:
    out = []
    i = seq.find(sub)
    while i >= 0:
        out.append(i)
        i = seq.find(sub, i + 1)
    return out


def exact_hits(seq: str, motif: str) -> list[tuple[int, int, str, str]]:
    """Todas las coincidencias exactas, ambas hebras, sin duplicar palíndromos."""
    motif = motif.upper()
    rc = revcomp(motif)
    out: list[tuple[int, int, str, str]] = []
    for i in _find_all(seq, motif):
        out.append((i, i + len(motif) - 1, "+", motif))
    if rc != motif:
        for i in _find_all(seq, rc):
            out.append((i, i + len(motif) - 1, "-", motif))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genes", type=Path, required=True)
    ap.add_argument("--operons", type=Path, required=True)
    ap.add_argument("--motifs", type=Path, required=True)
    ap.add_argument("--pwms", type=Path, required=True)
    ap.add_argument("--genome", type=Path, required=True)
    ap.add_argument("--regions-out", type=Path, required=True)
    ap.add_argument("--hits-out", type=Path, required=True)
    ap.add_argument("--min-pwm-score", type=float, default=5.0,
                    help="umbral PWM fijo; no calibrado (default: 5.0)")
    ap.add_argument("--max-len", type=int, default=1000,
                    help="longitud de referencia para marcar regiones largas (default: 1000)")
    ap.add_argument("--enforce-max-len", action="store_true",
                    help="si se indica, descarta regiones > --max-len (no es el default)")
    a = ap.parse_args()

    genes = load_genes(a.genes)
    if not genes:
        raise SystemExit(f"sin genes válidos en {a.genes}")
    genomes = scan.load_genome(a.genome)
    genome_name = genes[0]["genome"]

    # Longitud del genoma del contig (los genes son de un solo contig aquí).
    contig_lens = {k: len(v) for k, v in genomes.items()}
    for g in genes:
        if g["contig"] not in genomes:
            raise SystemExit(f"contig {g['contig']} no está en {a.genome}")
        if g["end"] > len(genomes[g["contig"]]):
            raise SystemExit(f"gen {g['gene_id']} fuera del genoma")

    operon_map, ambiguous = load_operon_map(a.operons)
    regions, stats = build_regions(genes, contig_lens, operon_map, a.max_len)
    stats["ambiguous_operon_tags"] = len(ambiguous)

    if a.enforce_max_len:
        before = len(regions)
        regions = [r for r in regions if r["length_bp"] <= a.max_len]
        stats["regions_enforced_out"] = before - len(regions)
        stats["region_bp"] = sum(r["length_bp"] for r in regions)
        stats["max_region_bp"] = max((r["length_bp"] for r in regions), default=0)
    else:
        stats["regions_enforced_out"] = 0

    # Motivos: PWMs + exactas.
    motif_rows = list(csv.DictReader(open(a.motifs), delimiter="\t"))
    pwms = scan.load_pwm(a.pwms)
    pwm_motifs = []
    exact_motifs = []
    for m in motif_rows:
        tf = m["tf"]
        if m["motif_type"] == "degenerate":
            if tf not in pwms:
                raise SystemExit(f"PWM no encontrada para {tf}")
            pwm_motifs.append({"tf": tf, "pwm": pwms[tf], "pdb": m.get("pdb", "")})
        else:
            exact_motifs.append({
                "tf": tf, "seq": m["sequence_or_consensus"].upper(),
                "pdb": m.get("pdb", ""),
            })

    hits: list[dict] = []
    regions_with_hits: set[str] = set()
    for r in regions:
        seq = genomes[r["contig"]][r["start"] - 1:r["end"]]
        for pm in pwm_motifs:
            width = len(pm["pwm"])
            for sc, i, j, strand, hseq in pwm_hits(seq, pm["pwm"], a.min_pwm_score):
                hits.append({
                    "genome": r["genome"], "region_id": r["region_id"],
                    "contig": r["contig"], "start": r["start"] + i,
                    "end": r["start"] + j, "tf": pm["tf"], "motif_type": "PWM",
                    "hit_sequence": hseq, "score": round(sc, 3),
                    "strand": strand, "source": "RegulonDB PWM",
                    "evidence": "PWM", "confidence": "low",
                    "notes": f"candidato PWM width={width}; no prueba regulación",
                    "region_start": r["start"], "region_end": r["end"],
                    "left_gene": r["left_gene"], "right_gene": r["right_gene"],
                    "operon_id": r["operon_id"],
                })
                regions_with_hits.add(r["region_id"])
        for em in exact_motifs:
            for i, j, strand, hseq in exact_hits(seq, em["seq"]):
                hits.append({
                    "genome": r["genome"], "region_id": r["region_id"],
                    "contig": r["contig"], "start": r["start"] + i,
                    "end": r["start"] + j, "tf": em["tf"], "motif_type": "exact",
                    "hit_sequence": hseq, "score": len(em["seq"]),
                    "strand": strand, "source": f"PDB {em['pdb']}".strip(),
                    "evidence": "contact", "confidence": "medium",
                    "notes": f"coincidencia exacta {em['pdb']}; no prueba regulación",
                    "region_start": r["start"], "region_end": r["end"],
                    "left_gene": r["left_gene"], "right_gene": r["right_gene"],
                    "operon_id": r["operon_id"],
                })
                regions_with_hits.add(r["region_id"])

    # Deduplicar hits exactos idénticos (misma región/coordenadas/hebra/secuencia).
    seen = set()
    deduped = []
    for h in hits:
        key = (h["region_id"], h["tf"], h["motif_type"], h["start"], h["end"],
               h["strand"], h["hit_sequence"])
        if key in seen:
            continue
        seen.add(key)
        deduped.append(h)
    hits = deduped
    # Ranking por (región, TF): hit_rank=1 es el mejor hit de ese TF en la región.
    by_region_tf: dict[tuple[str, str], list[dict]] = {}
    for h in hits:
        by_region_tf.setdefault((h["region_id"], h["tf"]), []).append(h)
    for group in by_region_tf.values():
        group.sort(key=lambda h: (-float(h["score"]), h["start"], h["strand"]))
        for rank, h in enumerate(group, 1):
            h["hit_rank"] = rank
    region_order = {r["region_id"]: n for n, r in enumerate(regions)}
    hits.sort(key=lambda h: (region_order[h["region_id"]], h["tf"], h["start"], h["strand"]))

    a.regions_out.parent.mkdir(parents=True, exist_ok=True)
    with a.regions_out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=REGION_FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(regions)
    a.hits_out.parent.mkdir(parents=True, exist_ok=True)
    with a.hits_out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=HIT_FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(hits)

    by_tf: dict[str, int] = {}
    by_type: dict[str, int] = {}
    by_strand: dict[str, int] = {}
    for h in hits:
        by_tf[h["tf"]] = by_tf.get(h["tf"], 0) + 1
        by_type[h["motif_type"]] = by_type.get(h["motif_type"], 0) + 1
        by_strand[h["strand"]] = by_strand.get(h["strand"], 0) + 1
    best_hits = sum(1 for h in hits if h["hit_rank"] == 1)
    best_by_tf: dict[str, int] = {}
    for h in hits:
        if h["hit_rank"] == 1:
            best_by_tf[h["tf"]] = best_by_tf.get(h["tf"], 0) + 1

    summary = {
        "genome": genome_name,
        "contigs": sorted({g["contig"] for g in genes}),
        "genes": len(genes),
        "regions": len(regions),
        "regions_with_hits": len(regions_with_hits),
        "region_bp": stats["region_bp"],
        "max_region_bp": stats["max_region_bp"],
        "literal_gaps": stats["literal_gaps"],
        "regions_trimmed": stats["regions_trimmed"],
        "regions_dropped_nested": stats["regions_dropped_nested"],
        "terminal_segments_excluded": stats["terminal_segments_excluded"],
        "regions_gt_max_len": stats["regions_gt_max_len"],
        "regions_enforced_out": stats["regions_enforced_out"],
        "operon_context": stats["operon_context"],
        "ambiguous_operon_tags": stats["ambiguous_operon_tags"],
        "min_pwm_score": a.min_pwm_score,
        "hits": len(hits),
        "hits_by_tf": by_tf,
        "hits_by_type": by_type,
        "hits_by_strand": by_strand,
        "best_hits": best_hits,
        "best_hits_by_tf": best_by_tf,
        "regions_out": str(a.regions_out),
        "hits_out": str(a.hits_out),
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
