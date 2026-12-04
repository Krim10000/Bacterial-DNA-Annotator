#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""36_motif_context.py — contexto posicional de hits de motivos en promotores.

Anota cada hit de `motif_hits_ecoli.tsv` con:

  * posición del hit y distancia firmada al TSS / al ancla del promotor;
  * hebra del hit frente a la hebra del operón (misma/opuesta);
  * si cae aguas arriba o aguas abajo;
  * promotor asociado (status consensus/unresolved, cajas -35/-10, sigma);
  * operón y genes vecinos;
  * proxies de composición: GC local, entropía de bases y una clase
    descriptiva (baja complejidad / AT-rich / GC-rich).

NO calcula conservación evolutiva. En el repo no hay phastCons/phyloP,
bigWig ni alineamiento múltiple; GC/entropía son proxies de composición y así
se declaran. `context_score` es una heurística ordinal (0-7), NO una
probabilidad ni P(regulación). Un hit sigue siendo un candidato.

Convenciones (verificadas contra la secuencia y `promoters.tsv`):

  * en el TSV de hits, `start` es 0-based (índice en la secuencia del genoma);
    el footprint es [start, start+len(hit_sequence)) en 0-based.
  * `promoter_anchor` es el 5' del primer gen del operón en orientación de
    transcripción: `operons.start` para hebra +, `operons.end` para hebra -.
  * distancia firmada en orientación de transcripción:
    d = (centro_del_hit - posición) * hebra. d < 0 = aguas arriba.
  * la caja -10 empieza `dist_10_to_start` pb aguas arriba del ancla; la -35,
    `spacer + 6 + 2*ext10` pb aguas arriba de la -10.
  * para hits exactos de hebra -, `hit_sequence` es la subcadena de la hebra
    forward (no el reverso complementario); se contempla al verificar.

Uso:
  python scripts/structure/36_motif_context.py
  python scripts/structure/36_motif_context.py --limit 100 --out /tmp/ctx.tsv
"""
from __future__ import annotations

import argparse
import bisect
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RUN = DATA / "benchmark" / "structural_filters" / "v4" / "run"

DEFAULTS = {
    "hits": RUN / "motif_hits_ecoli.tsv",
    "promoters": DATA / "regulation" / "ecoli_k12" / "promoters.tsv",
    "operons": DATA / "regulation" / "ecoli_k12" / "operons.tsv",
    "operon_genes": DATA / "regulation" / "ecoli_k12" / "operon_genes.tsv",
    "genes": DATA / "regulation" / "ecoli_k12" / "genes.tsv",
    "genome": DATA / "terminators" / "ecoli_k12.fna",
    "tss": (f"{DATA / 'regulondb' / 'tss_k12.tsv'},"
            f"{DATA / 'regulondb' / 'tss_k12_union.tsv'}"),
    "out": RUN / "motif_hits_context.tsv",
}

PROMOTER_WINDOW = 150      # ventana usada por 12_promoters_sigma.py
SCAN_FLANK = 250           # ventana usada por 33_scan_tf_motifs.py
NEIGHBOR_SPAN = 50_000     # pb a explorar hacia atrás para solapes de genes
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")

ORIGINAL_COLS = ["genome", "operon_id", "tf", "motif_type", "hit_sequence",
                 "score", "start", "strand", "source", "evidence",
                 "confidence", "notes"]

CONTEXT_COLS = [
    # posición / TSS
    "promoter_anchor", "operon_strand", "tss_pos", "tss_source",
    "tss_offset", "tss_sigma", "tss_evidence",
    "hit_start_0based", "hit_start", "hit_end", "hit_center",
    "hit_strand", "hit_orientation",
    "dist_to_tss", "dist_to_promoter_anchor", "side", "context_zone",
    "in_promoter_model_window",
    # promotor
    "promoter_status", "promoter_confidence", "promoter_sigma",
    "sigma_status", "box35", "box10", "spacer", "ext10",
    "dist_to_minus10", "dist_to_minus35",
    "overlap_minus10_bp", "overlap_minus35_bp",
    # operón y vecinos
    "operon_label", "operon_status", "operon_confidence", "operon_n_genes",
    "operon_gene_names", "operon_first_gene", "operon_last_gene",
    "gene_overlap", "nearest_gene", "nearest_gene_strand",
    "nearest_gene_dist", "nearest_gene_side",
    "neighbor_left_gene", "neighbor_left_dist",
    "neighbor_right_gene", "neighbor_right_dist",
    # composición (proxy, NO conservación evolutiva)
    "gc_hit", "gc_flank25", "gc_promoter", "gc_genome", "gc_local_delta",
    "entropy_hit", "entropy_flank25", "composition_class",
    # score de contexto (heurístico, NO probabilidad)
    "pos_points", "promoter_points", "element_points",
    "context_score", "context_confidence",
]


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_fasta(path: Path) -> dict[str, str]:
    """FASTA -> {contig: secuencia en mayúsculas}."""
    out: dict[str, str] = {}
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif name:
                buf.append(line.strip())
    if name:
        out[name] = "".join(buf).upper()
    return out


def revcomp(s: str) -> str:
    return s.translate(COMPLEMENT)[::-1]


def gc_frac(seq: str) -> float | None:
    """GC sobre A/C/G/T; N y otros se excluyen del denominador."""
    s = seq.upper()
    valid = sum(1 for c in s if c in "ACGT")
    if not valid:
        return None
    return (s.count("G") + s.count("C")) / valid


def entropy_bits(seq: str) -> float | None:
    """Entropía de Shannon de la composición de bases (bits, 0-2)."""
    s = seq.upper()
    valid = [c for c in s if c in "ACGT"]
    n = len(valid)
    if not n:
        return None
    h = 0.0
    for base in "ACGT":
        p = valid.count(base) / n
        if p > 0:
            h -= p * math.log2(p)
    return h


def fmt(x, nd: int = 3) -> str:
    if x is None or x == "":
        return ""
    if isinstance(x, float):
        return f"{x:.{nd}f}"
    return str(x)


def parse_operon_id(oid: str) -> dict:
    parts = oid.split(":")
    if len(parts) < 4:
        return {}
    try:
        pos = int(parts[2])
    except ValueError:
        return {}
    return {"genome": parts[0], "contig": parts[1], "pos": pos,
            "id_strand": parts[3]}


def interval_tx(start_tx: int, length: int, strand: int) -> tuple[int, int]:
    """Intervalo genómico 1-based cerrado a partir del inicio 5' transcripcional.

    En hebra - el 5' transcripcional es la coordenada genómica mayor, así que el
    intervalo genómico queda [start_tx-length+1, start_tx].
    """
    if strand == 1:
        return start_tx, start_tx + length - 1
    return start_tx - length + 1, start_tx


def overlap_bp(a: tuple[int, int], b: tuple[int, int]) -> int:
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)


class GeneIndex:
    """Genes por contig con vecinos y solapes en O(log n)."""

    def __init__(self, genes: list[dict]):
        self.by_contig: dict[str, dict] = {}
        grouped: dict[str, list[dict]] = {}
        for g in genes:
            try:
                g["_start"] = int(g["start"])
                g["_end"] = int(g["end"])
            except (KeyError, ValueError):
                continue
            grouped.setdefault(g["contig"], []).append(g)
        for contig, rows in grouped.items():
            rows.sort(key=lambda r: r["_start"])
            starts = [r["_start"] for r in rows]
            ends = [r["_end"] for r in rows]
            pref_max = []
            pref_arg = []
            cur, cur_i = -1, -1
            for i, e in enumerate(ends):
                if e > cur:
                    cur, cur_i = e, i
                pref_max.append(cur)
                pref_arg.append(cur_i)
            self.by_contig[contig] = {
                "genes": rows, "starts": starts, "ends": ends,
                "pref_max": pref_max, "pref_arg": pref_arg,
            }

    @staticmethod
    def label(g: dict) -> str:
        locus = (g.get("locus_tag") or "").strip()
        name = (g.get("gene_name") or "").strip()
        if locus and name and locus != name:
            return f"{locus}:{name}"
        return locus or name or g.get("gene_id", "")

    def neighbors(self, contig: str, hit: tuple[int, int]) -> dict:
        idx = self.by_contig.get(contig)
        if not idx:
            return {}
        rows, starts = idx["genes"], idx["starts"]
        hs, he = hit

        # solapes: genes con start <= he y end >= hs
        overlaps = []
        j = bisect.bisect_right(starts, he)
        k = j - 1
        while k >= 0 and starts[k] >= hs - NEIGHBOR_SPAN:
            if idx["ends"][k] >= hs:
                overlaps.append(rows[k])
            k -= 1

        # vecino izquierdo: mayor end < hs (vía prefijo de máximos)
        left = None
        q = bisect.bisect_left(idx["pref_max"], hs)
        if q > 0:
            left = rows[idx["pref_arg"][q - 1]]
            if left["_end"] >= hs:      # el máximo no es estrictamente izquierdo
                left = None
                k = q - 1
                while k >= 0 and starts[k] >= hs - NEIGHBOR_SPAN:
                    if idx["ends"][k] < hs:
                        left = rows[k]
                        break
                    k -= 1

        # vecino derecho: menor start > he
        r = bisect.bisect_right(starts, he)
        right = rows[r] if r < len(rows) else None

        cands = []
        for g in overlaps:
            ov = overlap_bp((hs, he), (g["_start"], g["_end"]))
            cands.append((0, -ov, g, "overlap"))
        if left:
            cands.append((max(0, hs - left["_end"] - 1), 0, left, "left"))
        if right:
            cands.append((max(0, right["_start"] - he - 1), 0, right, "right"))
        nearest, side, dist = None, "", ""
        if cands:
            cands.sort(key=lambda c: (c[0], c[1]))
            dist, _, nearest, side = cands[0]
        return {
            "overlaps": overlaps,
            "nearest": nearest,
            "nearest_side": side,
            "nearest_dist": dist,
            "left": left,
            "right": right,
        }


def load_tss_sources(paths: list[Path]) -> list[dict]:
    """Fuentes TSS ordenadas por prioridad (primera = curada)."""
    out = []
    for path in paths:
        if not path.exists():
            print(f"[aviso] TSS no encontrado: {path}")
            continue
        rows = []
        for r in read_tsv(path):
            try:
                pos = int(r["pos"])
            except (KeyError, ValueError):
                continue
            strand = (r.get("strand") or "").strip()
            if strand not in ("+", "-"):
                continue
            rows.append({"pos": pos, "strand": strand,
                         "sigma": (r.get("sigma") or "").strip(),
                         "evidence": (r.get("evidence") or "").strip()})
        if not rows:
            continue
        rows.sort(key=lambda r: r["pos"])
        out.append({"name": "regulondb:" + path.stem, "rows": rows,
                    "plus": [r["pos"] for r in rows if r["strand"] == "+"],
                    "minus": [r["pos"] for r in rows if r["strand"] == "-"]})
    return out


def find_tss(sources: list[dict], anchor: int, strand: int,
             max_dist: int) -> dict | None:
    """TSS más cercano aguas arriba del ancla, por prioridad de fuente."""
    key = "plus" if strand == 1 else "minus"
    for src in sources:
        positions = src[key]
        if not positions:
            continue
        if strand == 1:
            i = bisect.bisect_right(positions, anchor)
            best = positions[i - 1] if i > 0 else None
            if best is not None and best < anchor - max_dist:
                best = None
        else:
            i = bisect.bisect_left(positions, anchor)
            best = positions[i] if i < len(positions) else None
            if best is not None and best > anchor + max_dist:
                best = None
        if best is None:
            continue
        # recuperar sigma/evidence de la fila
        row = next(r for r in src["rows"]
                   if r["pos"] == best and r["strand"] == ("+" if strand == 1 else "-"))
        return {"pos": best, "source": src["name"],
                "sigma": row["sigma"], "evidence": row["evidence"]}
    return None


def composition_class(gc: float | None, ent: float | None) -> str:
    """Clase descriptiva de composición (NO penaliza el score).

    `low_complexity` (entropía < 0.9) es el único caso con riesgo de artefacto;
    `at_rich`/`gc_rich` son solo descripción (los motivos de CytR/GalR/GntR son
    AT-rich por biología, no por defecto).
    """
    if ent is not None and ent < 0.9:
        return "low_complexity"
    if gc is not None and gc < 0.25:
        return "at_rich"
    if gc is not None and gc > 0.75:
        return "gc_rich"
    return "ok"


def context_zone(dist_tss: int) -> str:
    if -75 <= dist_tss <= 5:
        return "core_promoter"
    if -PROMOTER_WINDOW <= dist_tss < -75:
        return "proximal_upstream"
    if -SCAN_FLANK <= dist_tss < -PROMOTER_WINDOW:
        return "distal_upstream"
    if 5 < dist_tss <= SCAN_FLANK:
        return "downstream"
    return "outside"


def position_points(dist_tss: int) -> int:
    """Prior posicional ordinal (NO probabilidad).

    Premia la ventana del promotor core (-75..+5) y, menos, el tramo
    upstream proximal/distal; un hit downstream inmediato recibe 1.
    """
    if -75 <= dist_tss <= 5:
        return 3
    if -150 <= dist_tss < -75:
        return 2
    if -250 <= dist_tss < -150:
        return 1
    if 5 < dist_tss <= 50:
        return 1
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Anota contexto posicional/operónico de hits de motivos.")
    ap.add_argument("--hits", type=Path, default=DEFAULTS["hits"])
    ap.add_argument("--promoters", type=Path, default=DEFAULTS["promoters"])
    ap.add_argument("--operons", type=Path, default=DEFAULTS["operons"])
    ap.add_argument("--operon-genes", type=Path,
                    default=DEFAULTS["operon_genes"])
    ap.add_argument("--genes", type=Path, default=DEFAULTS["genes"])
    ap.add_argument("--genome", type=Path, default=DEFAULTS["genome"])
    ap.add_argument("--tss", default=DEFAULTS["tss"],
                    help="lista separada por comas, en orden de prioridad")
    ap.add_argument("--out", type=Path, default=DEFAULTS["out"])
    ap.add_argument("--tss-max-dist", type=int, default=150,
                    help="pb máximos TSS↔ancla (default 150); más lejos se "
                         "prefiere el ancla del promotor")
    ap.add_argument("--coord-base", choices=("auto", "0", "1"), default="auto",
                    help="base de la columna start de los hits (auto detecta)")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()

    if a.out.resolve() == a.hits.resolve():
        raise SystemExit("--out no puede ser el mismo archivo que --hits")

    hits = read_tsv(a.hits)
    if a.limit:
        hits = hits[:a.limit]
    promoters = {r["operon_id"]: r for r in read_tsv(a.promoters)}
    operons = {r["operon_id"]: r for r in read_tsv(a.operons)}
    operon_genes: dict[str, list[dict]] = {}
    for r in read_tsv(a.operon_genes):
        operon_genes.setdefault(r["operon_id"], []).append(r)
    for rows in operon_genes.values():
        rows.sort(key=lambda r: int(r["position"]))

    genomes = load_fasta(a.genome)
    genes = read_tsv(a.genes)
    gene_index = GeneIndex(genes)
    tss_sources = load_tss_sources(
        [Path(p.strip()) for p in a.tss.split(",") if p.strip()])

    # ----- convención de coordenadas de `start` -----------------------------
    sample = hits[:200]
    score0 = score1 = 0
    for h in sample:
        try:
            s = int(h["start"])
            w = len(h["hit_sequence"])
        except ValueError:
            continue
        seq_all = next(iter(genomes.values()), "")
        sub0 = seq_all[s:s + w]
        sub1 = seq_all[s - 1:s - 1 + w]
        for sub, is0 in ((sub0, True), (sub1, False)):
            ok = (sub == h["hit_sequence"] if h["strand"] == "+"
                  or h["motif_type"] == "exact" else revcomp(sub) == h["hit_sequence"])
            if ok:
                if is0:
                    score0 += 1
                else:
                    score1 += 1
    if a.coord_base == "auto":
        coord_base = 0 if score0 >= score1 else 1
    else:
        coord_base = int(a.coord_base)
    if score0 == 0 and score1 == 0:
        print("[aviso] no se pudo verificar la convención de coordenadas; "
              "asumo start 0-based")

    # ----- contexto por promotor (se calcula una vez) -----------------------
    prom_ctx: dict[str, dict] = {}
    for oid, p in promoters.items():
        o = operons.get(oid)
        if not o:
            continue
        try:
            strand = int(o["strand"])
        except ValueError:
            continue
        anchor = int(o["end"]) if strand == -1 else int(o["start"])
        tss = find_tss(tss_sources, anchor, strand, a.tss_max_dist)
        ctx = {"anchor": anchor, "strand": strand, "tss": tss,
               "operon": o, "promoter": p}
        # cajas -35/-10 (inicio 5' transcripcional y flag de extensión)
        try:
            dist10 = int(p["dist_10_to_start"])
            spacer = int(p["spacer"])
            ext = int(p["ext10"] or 0)
        except (KeyError, ValueError):
            dist10 = spacer = ext = None
        if dist10 is not None:
            b10 = anchor - strand * dist10
            b35 = b10 - strand * (spacer + 6 + 2 * ext)
            ctx["b10"] = b10
            ctx["b35"] = b35
            ctx["ext"] = ext
        prom_ctx[oid] = ctx

    # ----- composición del promotor y del genoma ----------------------------
    genome_gc: dict[str, float | None] = {}
    for contig, seq_all in genomes.items():
        genome_gc[contig] = gc_frac(seq_all)

    rows_out = []
    n_seq_match = 0
    context_counts: dict[str, int] = {}
    near: dict[str, int] = {}
    by_tf: dict[str, dict] = {}
    n_in_window = 0
    n_tss_real = 0
    n_no_ctx = 0

    for h in hits:
        oid = h["operon_id"]
        p = promoters.get(oid, {})
        ctx = prom_ctx.get(oid)
        contig = p.get("contig") or "NC_000913.3"
        seq_all = genomes.get(contig) or next(iter(genomes.values()), "")
        row = {c: h.get(c, "") for c in ORIGINAL_COLS}

        try:
            start_raw = int(h["start"])
            width = len(h["hit_sequence"])
        except (KeyError, ValueError):
            rows_out.append(row)
            continue
        s0 = start_raw if coord_base == 0 else start_raw - 1
        hs = s0 + 1
        he = s0 + width
        # centro 1-based = floor((inicio_1based + fin_1based) / 2)
        center = s0 + (width + 1) // 2
        # footprint genómico real (independiente de la hebra del motivo)
        footprint = (hs, he)

        # verificación de secuencia
        sub = seq_all[s0:s0 + width]
        if h.get("strand") == "+" or h.get("motif_type") == "exact":
            seq_ok = sub == h["hit_sequence"]
        else:
            seq_ok = revcomp(sub) == h["hit_sequence"]
        n_seq_match += int(seq_ok)

        row.update({
            "hit_start_0based": start_raw,
            "hit_start": hs,
            "hit_end": he,
            "hit_center": center,
            "hit_strand": h.get("strand", ""),
        })

        if not ctx:
            n_no_ctx += 1
            rows_out.append(row)
            continue

        strand = ctx["strand"]
        anchor = ctx["anchor"]
        tss = ctx["tss"]
        tss_pos = tss["pos"] if tss else anchor
        tss_source = tss["source"] if tss else "promoter_anchor"
        n_tss_real += int(bool(tss))
        tss_offset = (anchor - tss_pos) * strand
        d_tss = (center - tss_pos) * strand
        d_anchor = (center - anchor) * strand

        in_window = -PROMOTER_WINDOW <= d_anchor < 0
        n_in_window += int(in_window)
        zone = context_zone(d_tss)
        side = ("upstream" if d_tss < 0 else
                "downstream" if d_tss > 0 else "at_tss")
        orientation = ("same" if h.get("strand") ==
                       ("+" if strand == 1 else "-") else "opposite")

        # promotor
        pr = ctx["promoter"]
        box10 = (pr.get("box10") or "").upper()
        box35 = (pr.get("box35") or "").upper()
        dist_m10 = dist_m35 = ""
        ov10 = ov35 = 0
        b10 = ctx.get("b10")
        b35 = ctx.get("b35")
        if b10 is not None:
            dist_m10 = (center - b10) * strand
            # el elemento -10 incluye el TG extendido cuando ext10=1
            int10 = interval_tx(b10 - strand * 2 * ctx.get("ext", 0),
                                6 + 2 * ctx.get("ext", 0), strand)
            ov10 = overlap_bp(footprint, int10)
            if b35 is not None:
                dist_m35 = (center - b35) * strand
                ov35 = overlap_bp(footprint, interval_tx(b35, 6, strand))
        promoter_status = pr.get("status", "")

        # operón y vecinos
        o = ctx["operon"]
        og = operon_genes.get(oid, [])
        first_gene = last_gene = ""
        if og:
            fg, lg = og[0], og[-1]
            first_gene = fg.get("gene_name") or fg.get("gene_id", "")
            last_gene = lg.get("gene_name") or lg.get("gene_id", "")
        nb = gene_index.neighbors(contig, footprint)

        def glabel(g):
            return GeneIndex.label(g) if g else ""

        # composición
        gc_hit = gc_frac(seq_all[s0:s0 + width])
        c0 = center - 1
        lo = max(0, c0 - 25)
        flank = seq_all[lo:lo + 51]
        gc_flank = gc_frac(flank)
        ent_hit = entropy_bits(seq_all[s0:s0 + width])
        ent_flank = entropy_bits(flank)
        if strand == 1:
            plo, phi = max(0, anchor - 1 - PROMOTER_WINDOW), max(0, anchor - 1)
        else:
            plo, phi = anchor, min(len(seq_all), anchor + PROMOTER_WINDOW)
        gc_prom = gc_frac(seq_all[plo:phi])
        gc_gen = genome_gc.get(contig)
        gc_delta = (None if gc_flank is None or gc_gen is None
                    else gc_flank - gc_gen)
        comp_class = composition_class(gc_hit, ent_hit)

        # score de contexto (ordinal, no probabilidad)
        pos_points = position_points(d_tss)
        promoter_points = 2 if promoter_status == "consensus" else 0
        element_points = 2 if (ov10 > 0 or ov35 > 0) else 0
        cscore = pos_points + promoter_points + element_points
        if cscore >= 6:
            cconf = "strong"
        elif cscore >= 4:
            cconf = "medium"
        elif cscore >= 1:
            cconf = "weak"
        else:
            cconf = "minimal"

        row.update({
            "promoter_anchor": anchor,
            "operon_strand": "+" if strand == 1 else "-",
            "tss_pos": tss_pos,
            "tss_source": tss_source,
            "tss_offset": tss_offset,
            "tss_sigma": (tss or {}).get("sigma", ""),
            "tss_evidence": (tss or {}).get("evidence", ""),
            "hit_orientation": orientation,
            "dist_to_tss": d_tss,
            "dist_to_promoter_anchor": d_anchor,
            "side": side,
            "context_zone": zone,
            "in_promoter_model_window": "yes" if in_window else "no",
            "promoter_status": promoter_status,
            "promoter_confidence": pr.get("confidence", ""),
            "promoter_sigma": pr.get("sigma", ""),
            "sigma_status": pr.get("sigma_status", ""),
            "box35": box35,
            "box10": box10,
            "spacer": pr.get("spacer", ""),
            "ext10": pr.get("ext10", ""),
            "dist_to_minus10": dist_m10,
            "dist_to_minus35": dist_m35,
            "overlap_minus10_bp": ov10,
            "overlap_minus35_bp": ov35,
            "operon_label": o.get("label", ""),
            "operon_status": o.get("status", ""),
            "operon_confidence": o.get("confidence", ""),
            "operon_n_genes": o.get("n_genes", ""),
            "operon_gene_names": o.get("gene_names", ""),
            "operon_first_gene": first_gene,
            "operon_last_gene": last_gene,
            "gene_overlap": ("yes" if nb.get("overlaps") else "no"),
            "nearest_gene": glabel(nb.get("nearest")),
            "nearest_gene_strand": ("+" if nb["nearest"].get("strand") == "1" else "-")
            if nb.get("nearest") and nb["nearest"].get("strand") else "",
            "nearest_gene_dist": nb.get("nearest_dist", ""),
            "nearest_gene_side": nb.get("nearest_side", ""),
            "neighbor_left_gene": glabel(nb.get("left")),
            "neighbor_left_dist": (max(0, hs - nb["left"]["_end"] - 1)
                                   if nb.get("left") else ""),
            "neighbor_right_gene": glabel(nb.get("right")),
            "neighbor_right_dist": (max(0, nb["right"]["_start"] - he - 1)
                                    if nb.get("right") else ""),
            "gc_hit": fmt(gc_hit, 4),
            "gc_flank25": fmt(gc_flank, 4),
            "gc_promoter": fmt(gc_prom, 4),
            "gc_genome": fmt(gc_gen, 4),
            "gc_local_delta": fmt(gc_delta, 4),
            "entropy_hit": fmt(ent_hit, 4),
            "entropy_flank25": fmt(ent_flank, 4),
            "composition_class": comp_class,
            "pos_points": pos_points,
            "promoter_points": promoter_points,
            "element_points": element_points,
            "context_score": cscore,
            "context_confidence": cconf,
        })
        rows_out.append(row)

        ad = abs(d_tss)
        context_counts[cconf] = context_counts.get(cconf, 0) + 1
        for thr in (30, 50, 75, 100, 150, 250):
            if ad <= thr:
                near[str(thr)] = near.get(str(thr), 0) + 1
        b = by_tf.setdefault(h.get("tf", ""),
                             {"hits": 0, "strong": 0, "near50": 0})
        b["hits"] += 1
        b["strong"] += int(cconf == "strong")
        b["near50"] += int(ad <= 50)

    a.out.parent.mkdir(parents=True, exist_ok=True)
    cols = ORIGINAL_COLS + CONTEXT_COLS
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows_out)

    summary = {
        "hits": len(rows_out),
        "hits_input": len(hits),
        "coord_base_detected": coord_base,
        "seq_matches": n_seq_match,
        "tss_mapped_hits": n_tss_real,
        "in_promoter_model_window": n_in_window,
        "near_tss": near,
        "context_confidence": context_counts,
        "by_tf": by_tf,
        "hits_without_operon_context": n_no_ctx,
        "out": str(a.out),
    }
    if n_no_ctx:
        print(f"[aviso] {n_no_ctx} hits sin operón/promotor asociado")
    if not a.quiet:
        print(json.dumps(summary, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
