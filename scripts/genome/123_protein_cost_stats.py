#!/usr/bin/env python3
"""Caracteriza las proteínas bacterianas por longitud y coste de aminoácidos.

Motivación
----------
El coste biosintético de un residuo varía casi 7x entre aminoácidos (Trp 74,3 ~P
frente a Ala/Gly/Ser 11,7 ~P). Una proteína pequeña hecha de residuos caros
cuesta lo mismo que una grande "normal", y para las proteínas sin función
conocida ese desequilibrio es una pista estructural: no prueba función, pero
separa "grande y barata" (candidata a housekeeping) de "pequeña y carísima"
(candidata a proteína accesoria, de estrés o recién adquirida).

Método
------
* Coste por residuo: Akashi & Gojobori 2002, PNAS 99:3695, tabla 4
  ("cost, ~P", crecimiento en glucosa), en fosfatos de alta energía por residuo.
* ``cost_sum``  = suma de costes; ``cost_mean`` = cost_sum / longitud canónica.
* ``cost_z``    = z-score de ``cost_mean`` dentro de la especie (permiten
  comparar proteínas de la misma especie, que comparten GC y metabolismo).
* Terciles de ``cost_mean`` y clases de longitud por especie.
* ``flag_small_expensive`` = L <= 150 y cost_z >= +1
* ``flag_large_cheap``     = L >= 300 y cost_z <= -1

Sólo lee FASTA y TSV; no ejecuta nada externo. Nunca toca P2Rank.

Salidas (bajo ``data/sigma/protein_cost/``):
  protein_cost_proteins.tsv.gz        detalle por proteína (todas las especies)
  protein_cost_by_species.tsv         tabla por especie
  protein_cost_grid.tsv               longitud x coste por especie
  protein_cost_unknown_vs_known.tsv   desconocidas frente a anotadas
  protein_cost_summary.json           resumen global
"""
from __future__ import annotations
import argparse, csv, gzip, json, math, statistics
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
AB = ROOT / "data/annotations_ab_initio"
REG = ROOT / "data/regulation"
OUT = ROOT / "data/sigma/protein_cost"

#: Coste biosintético en fosfatos de alta energía (~P) por residuo.
#: Akashi & Gojobori 2002, PNAS 99:3695-3700, tabla 4 (glucosa).
COST_AG = {
    "A": 11.7, "R": 27.3, "N": 14.7, "D": 12.7, "C": 24.7, "E": 15.3,
    "Q": 16.3, "G": 11.7, "H": 38.3, "I": 32.3, "L": 27.3, "K": 30.3,
    "M": 34.3, "F": 52.0, "P": 20.3, "S": 11.7, "T": 18.7, "W": 74.3,
    "Y": 50.0, "V": 23.3,
}
#: Átomos de nitrógeno y de carbono por residuo (composición elemental, sin tabla
#: externa; sirve de contraste independiente del coste energético).
N_ATOMS = {"A": 1, "R": 4, "N": 2, "D": 1, "C": 1, "E": 1, "Q": 2, "G": 1,
           "H": 3, "I": 1, "L": 1, "K": 2, "M": 1, "F": 1, "P": 1, "S": 1,
           "T": 1, "W": 2, "Y": 1, "V": 1}
C_ATOMS = {"A": 3, "R": 6, "N": 4, "D": 4, "C": 3, "E": 5, "Q": 5, "G": 2,
           "H": 6, "I": 6, "L": 6, "K": 6, "M": 5, "F": 9, "P": 5, "S": 3,
           "T": 4, "W": 11, "Y": 9, "V": 5}

#: Aminoácidos caros (>=34,3 ~P) y baratos (<=15,3 ~P).
EXPENSIVE = tuple(a for a, c in COST_AG.items() if c >= 34.3)
CHEAP = tuple(a for a, c in COST_AG.items() if c <= 15.3)

LEN_BINS = [(1, 50, "1-50"), (51, 100, "51-100"), (101, 200, "101-200"),
            (201, 300, "201-300"), (301, 500, "301-500"),
            (501, 10**9, "501+")]
COST_CLASSES = ("bajo", "medio", "alto")

#: Umbrales de los flags (documentados y parametrizables por CLI).
SMALL_LEN = 150
LARGE_LEN = 300
Z_EDGE = 1.0
MIN_LEN_STATS = 30

PROTEIN_COLS = ["genome", "protein_id", "length", "n_ambig", "cost_sum",
                "cost_mean", "cost_index", "cost_z", "expensive_frac",
                "n_per_res", "c_per_res", "len_class", "cost_class",
                "flag_small_expensive", "flag_large_cheap", "known"]


def parse_fasta(path: Path):
    """Genera ``(protein_id, secuencia)`` de un FASTA (tolera gzip y líneas vacías)."""
    opener = gzip.open if path.suffix == ".gz" else open
    pid, chunks = None, []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if pid is not None:
                    yield pid, "".join(chunks)
                pid = line[1:].split()[0]
                chunks = []
            elif line:
                chunks.append(line)
    if pid is not None:
        yield pid, "".join(chunks)


def len_class(n: int) -> str:
    for lo, hi, name in LEN_BINS:
        if lo <= n <= hi:
            return name
    return LEN_BINS[-1][2]


def aa_counts(seq: str) -> tuple[Counter, int]:
    """Cuenta residuos canónicos y devuelve (contadores, n_ambiguos)."""
    counts = Counter(ch for ch in seq.upper() if ch in COST_AG)
    return counts, len(seq) - sum(counts.values())


def protein_metrics(pid: str, seq: str) -> dict:
    """Métricas intrínsecas de una proteína (sin estadísticos de especie)."""
    counts, namb = aa_counts(seq)
    length = sum(counts.values())
    cost = sum(COST_AG[a] * n for a, n in counts.items())
    nit = sum(N_ATOMS[a] * n for a, n in counts.items())
    carb = sum(C_ATOMS[a] * n for a, n in counts.items())
    exp = sum(n for a, n in counts.items() if a in EXPENSIVE)
    return {
        "protein_id": pid, "length": length, "n_ambig": namb,
        "cost_sum": round(cost, 2),
        "cost_mean": round(cost / length, 4) if length else 0.0,
        "expensive_frac": round(exp / length, 4) if length else 0.0,
        "n_per_res": round(nit / length, 4) if length else 0.0,
        "c_per_res": round(carb / length, 4) if length else 0.0,
    }


def _quantile(sorted_vals: list[float], p: float) -> float:
    if not sorted_vals:
        return 0.0
    idx = (len(sorted_vals) - 1) * p
    lo, hi = int(idx), min(int(idx) + 1, len(sorted_vals) - 1)
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (idx - lo)


def _spearman(xs: list[float], ys: list[float]) -> float:
    """Spearman por rangos medios (sin scipy)."""
    if len(xs) < 3:
        return 0.0
    def ranks(vs):
        order = sorted(range(len(vs)), key=lambda i: vs[i])
        r = [0.0] * len(vs)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and vs[order[j + 1]] == vs[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = ranks(xs), ranks(ys)
    mx, my = statistics.fmean(rx), statistics.fmean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else 0.0


def load_labels(genome_dir: Path) -> dict[str, bool]:
    """``protein_id -> known`` desde ``protein_paths.tsv`` (ab initio)."""
    path = genome_dir / "protein_paths.tsv"
    if not path.is_file():
        return {}
    out: dict[str, bool] = {}
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            pid = row.get("protein_id") or ""
            label = (row.get("label") or "")
            toward = (row.get("evidence_toward") or "")
            unknown = label.startswith("C_") or toward in {"unknown", "uncharacterized_family"}
            out[pid] = not unknown
    return out


def _ecoli_labels(genes: Path) -> dict[str, bool]:
    """``ecoli_k12``: producto vacío o 'hypothetical/putative/unknown' = desconocida."""
    if not genes.is_file():
        return {}
    out: dict[str, bool] = {}
    with genes.open(newline="", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            gid = row.get("gene_id") or ""
            prod = (row.get("product") or "").strip().lower()
            unknown = (not prod or prod.startswith("hypothetical")
                       or prod.startswith("putative") or prod.startswith("unknown")
                       or prod.startswith("uncharacterized"))
            out[gid] = not unknown
    return out


def proteomes(limit: str | None = None) -> list[tuple[str, Path, dict[str, bool]]]:
    """Proteomas disponibles: ab initio (400) + ecoli_k12.

    Las etiquetas de ``protein_paths.tsv`` se cargan sólo para el proteoma
    pedido: leerlas para los 400 costaba más que todo el cálculo junto.
    """
    found: list[tuple[str, Path, dict[str, bool]]] = []
    if AB.is_dir():
        for d in sorted(p for p in AB.iterdir() if p.is_dir()):
            if limit and d.name != limit:
                continue
            faa = d / "proteins.faa"
            if faa.is_file():
                found.append((d.name, faa, load_labels(d)))
    ecoli = REG / "ecoli_k12" / "proteins.faa"
    if ecoli.is_file() and (not limit or limit == "ecoli_k12"):
        found.append(("ecoli_k12", ecoli, _ecoli_labels(REG / "ecoli_k12" / "genes.tsv")))
    return found


def characterize(genome: str, faa: Path, labels: dict[str, bool]) -> tuple[list[dict], dict]:
    """Métricas de todas las proteínas de una especie + estadísticos de especie."""
    rows = []
    for pid, seq in parse_fasta(faa):
        m = protein_metrics(pid, seq)
        m["genome"] = genome
        m["known"] = int(labels.get(pid, False))
        rows.append(m)
    base = [r["cost_mean"] for r in rows if r["length"] >= MIN_LEN_STATS]
    mean = statistics.fmean(base) if base else 0.0
    sd = statistics.pstdev(base) if len(base) > 1 else 0.0
    ordered = sorted(base)
    t1, t2 = _quantile(ordered, 1 / 3), _quantile(ordered, 2 / 3)
    for r in rows:
        z = (r["cost_mean"] - mean) / sd if sd else 0.0
        r["cost_z"] = round(z, 3)
        r["cost_index"] = round(r["cost_mean"] / mean, 4) if mean else 1.0
        if r["length"] < MIN_LEN_STATS:
            r["cost_class"] = "na"
        elif r["cost_mean"] <= t1:
            r["cost_class"] = COST_CLASSES[0]
        elif r["cost_mean"] <= t2:
            r["cost_class"] = COST_CLASSES[1]
        else:
            r["cost_class"] = COST_CLASSES[2]
        r["len_class"] = len_class(r["length"])
        # Los flags sólo se aplican con longitud suficiente: por debajo de
        # MIN_LEN_STATS el coste medio es ruido (ORFs de 20 aa).
        solid = r["length"] >= MIN_LEN_STATS
        r["flag_small_expensive"] = int(solid and r["length"] <= SMALL_LEN and z >= Z_EDGE)
        r["flag_large_cheap"] = int(solid and r["length"] >= LARGE_LEN and z <= -Z_EDGE)
    lens = [r["length"] for r in rows]
    costs = [r["cost_mean"] for r in rows if r["length"] >= MIN_LEN_STATS]
    stats = {
        "genome": genome, "n_proteins": len(rows),
        "n_known": sum(r["known"] for r in rows),
        "n_unknown": len(rows) - sum(r["known"] for r in rows),
        "median_len": statistics.median(lens) if lens else 0,
        "mean_len": round(statistics.fmean(lens), 1) if lens else 0.0,
        "p90_len": round(_quantile(sorted(lens), 0.9), 1) if lens else 0.0,
        "mean_cost": round(mean, 4),
        "median_cost": round(statistics.median(costs), 4) if costs else 0.0,
        "sd_cost": round(sd, 4),
        "cv_cost": round(sd / mean, 4) if mean else 0.0,
        "spearman_len_cost": round(_spearman([r["length"] for r in rows if r["length"] >= MIN_LEN_STATS],
                                             costs), 4) if len(costs) > 2 else 0.0,
        "frac_expensive": round(statistics.fmean([r["expensive_frac"] for r in rows if r["length"] >= MIN_LEN_STATS]), 4) if costs else 0.0,
        "mean_n_per_res": round(statistics.fmean([r["n_per_res"] for r in rows if r["length"] >= MIN_LEN_STATS]), 4) if costs else 0.0,
        "n_small_expensive": sum(r["flag_small_expensive"] for r in rows),
        "n_large_cheap": sum(r["flag_large_cheap"] for r in rows),
        "frac_small_expensive": round(sum(r["flag_small_expensive"] for r in rows) / len(rows), 4) if rows else 0.0,
        "tercile_low": round(t1, 4), "tercile_high": round(t2, 4),
    }
    return rows, stats


def unknown_vs_known(genome: str, rows: list[dict]) -> dict:
    """Compara desconocidas frente a anotadas dentro de una especie."""
    def block(sel: list[dict]) -> dict:
        lens = [r["length"] for r in sel]
        costs = [r["cost_mean"] for r in sel if r["length"] >= MIN_LEN_STATS]
        return {
            "n": len(sel),
            "median_len": statistics.median(lens) if lens else 0,
            "median_cost": round(statistics.median(costs), 4) if costs else 0.0,
            "frac_small_expensive": round(
                sum(r["flag_small_expensive"] for r in sel) / len(sel), 4) if sel else 0.0,
        }
    unk = block([r for r in rows if not r["known"]])
    kno = block([r for r in rows if r["known"]])
    return {
        "genome": genome,
        "n_unknown": unk["n"], "n_known": kno["n"],
        "median_len_unknown": unk["median_len"], "median_len_known": kno["median_len"],
        "median_cost_unknown": unk["median_cost"], "median_cost_known": kno["median_cost"],
        "delta_cost": round(unk["median_cost"] - kno["median_cost"], 4),
        "delta_len": round(float(unk["median_len"]) - float(kno["median_len"]), 1),
        "frac_se_unknown": unk["frac_small_expensive"],
        "frac_se_known": kno["frac_small_expensive"],
    }


def grid_rows(genome: str, rows: list[dict]) -> list[dict]:
    """Matriz longitud x clase de coste (el 'cuadro' por especie)."""
    cnt: Counter = Counter()
    for r in rows:
        cls = r["cost_class"] if r["cost_class"] != "na" else "na"
        cnt[(r["len_class"], cls)] += 1
    out = []
    for _, _, lname in LEN_BINS:
        for cname in COST_CLASSES + ("na",):
            out.append({"genome": genome, "len_bin": lname, "cost_class": cname,
                        "n": cnt.get((lname, cname), 0)})
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome", default=None, help="sólo esta especie")
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--no-detail", action="store_true",
                    help="no escribir el TSV.gz de detalle por proteína")
    ap.add_argument("--plot", default=None, metavar="GENOME",
                    help="genera un PNG con el cuadro longitud x coste de esa especie")
    ap.add_argument("--plot-summary", action="store_true",
                    help="genera el PNG de síntesis desconocidas vs anotadas")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    species_stats, unk_rows, grid = [], [], []
    n_all = n_small_exp = n_large_cheap = 0
    cost_sum, cost_n, lens_all = 0.0, 0, []
    detail = None
    if not a.no_detail:
        detail = gzip.open(a.out / "protein_cost_proteins.tsv.gz", "wt",
                           encoding="utf-8", newline="")
        detail_w = csv.DictWriter(detail, fieldnames=PROTEIN_COLS, delimiter="\t",
                                  extrasaction="ignore")
        detail_w.writeheader()
    for genome, faa, labels in proteomes(a.genome):
        rows, stats = characterize(genome, faa, labels)      # una especie en memoria
        species_stats.append(stats)
        unk_rows.append(unknown_vs_known(genome, rows))
        grid.extend(grid_rows(genome, rows))
        if detail is not None:
            detail_w.writerows(rows)
        n_all += len(rows)
        n_small_exp += stats["n_small_expensive"]
        n_large_cheap += stats["n_large_cheap"]
        for r in rows:
            lens_all.append(r["length"])
            if r["length"] >= MIN_LEN_STATS:
                cost_sum += r["cost_mean"]
                cost_n += 1
        if a.plot == genome:
            plot_genome(genome, rows, a.out)
        print(f"{genome}: {stats['n_proteins']} proteínas, "
              f"coste medio {stats['mean_cost']:.2f} ~P, "
              f"pequeñas-carás {stats['n_small_expensive']}, "
              f"grandes-baratas {stats['n_large_cheap']}", flush=True)
    if detail is not None:
        detail.close()

    if not species_stats:
        raise SystemExit("sin proteomas: revisa data/annotations_ab_initio y data/regulation")

    def write_tsv(path: Path, cols: list[str], rows: list[dict]) -> None:
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                               extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)

    write_tsv(a.out / "protein_cost_by_species.tsv",
              list(species_stats[0].keys()), species_stats)
    write_tsv(a.out / "protein_cost_unknown_vs_known.tsv",
              list(unk_rows[0].keys()), unk_rows)
    write_tsv(a.out / "protein_cost_grid.tsv",
              ["genome", "len_bin", "cost_class", "n"], grid)

    by_cost = sorted(species_stats, key=lambda s: s["mean_cost"], reverse=True)
    summary = {
        "genomes": len(species_stats),
        "proteins": n_all,
        "mean_cost_global": round(cost_sum / cost_n, 4) if cost_n else 0.0,
        "median_len_global": statistics.median(lens_all) if lens_all else 0,
        "small_expensive": n_small_exp,
        "small_expensive_frac": round(n_small_exp / n_all, 5) if n_all else 0.0,
        "large_cheap": n_large_cheap,
        "large_cheap_frac": round(n_large_cheap / n_all, 5) if n_all else 0.0,
        "top_cost_species": [{"genome": s["genome"], "mean_cost": s["mean_cost"]}
                             for s in by_cost[:5]],
        "bottom_cost_species": [{"genome": s["genome"], "mean_cost": s["mean_cost"]}
                                for s in by_cost[-5:]],
        "cost_table": "Akashi & Gojobori 2002, PNAS 99:3695, tabla 4 (~P, glucosa)",
        "thresholds": {"small_len": SMALL_LEN, "large_len": LARGE_LEN,
                       "z_edge": Z_EDGE, "min_len_stats": MIN_LEN_STATS},
        "out": str(a.out),
    }
    (a.out / "protein_cost_summary.json").write_text(
        json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=1, ensure_ascii=False))
    if a.plot_summary:
        plot_summary(a.out)


def plot_summary(outdir: Path) -> None:
    """PNG de síntesis: coste por especie y desconocidas frente a anotadas."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sp = list(csv.DictReader((outdir / "protein_cost_by_species.tsv").open(),
                             delimiter="\t"))
    unk = [u for u in csv.DictReader(
        (outdir / "protein_cost_unknown_vs_known.tsv").open(), delimiter="\t")
        if u["n_unknown"] != "0" and u["n_known"] != "0"]
    if not sp or not unk:
        return
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    ax = axes[0]
    ax.hist([float(s["mean_cost"]) for s in sp], bins=30, color="#4c72b0")
    ax.axvline(statistics.median([float(s["mean_cost"]) for s in sp]),
               color="k", ls="--", lw=1)
    ax.set_xlabel("coste medio de la especie (~P/residuo)")
    ax.set_ylabel("genomas")
    ax.set_title(f"coste medio por especie (n={len(sp)})")
    ax = axes[1]
    dx = [float(u["delta_len"]) for u in unk]
    dy = [float(u["delta_cost"]) for u in unk]
    ax.axhline(0, color="grey", lw=0.8)
    ax.axvline(0, color="grey", lw=0.8)
    ax.scatter(dx, dy, s=10, alpha=0.5, linewidths=0)
    ax.set_xlabel("Δ longitud (desconocida − anotada)")
    ax.set_ylabel("Δ coste (~P/residuo)")
    ax.set_title(f"desconocidas vs anotadas ({sum(1 for y in dy if y > 0)}/{len(unk)} con Δcoste>0)")
    ax = axes[2]
    ax.scatter([float(u["frac_se_known"]) for u in unk],
               [float(u["frac_se_unknown"]) for u in unk],
               s=10, alpha=0.5, linewidths=0)
    lim = max(max(float(u["frac_se_known"]) for u in unk),
              max(float(u["frac_se_unknown"]) for u in unk)) * 1.05
    ax.plot([0, lim], [0, lim], color="grey", ls="--", lw=0.8)
    ax.set_xlabel("fracción pequeña+caras (anotadas)")
    ax.set_ylabel("fracción pequeña+caras (desconocidas)")
    ax.set_title("enriquecimiento de pequeñas caras")
    fig.tight_layout()
    path = outdir / "protein_cost_unknown_vs_known.png"
    fig.savefig(path, dpi=140)
    plt.close(fig)
    print(f"figura: {path}")


def plot_genome(genome: str, rows: list[dict], outdir: Path) -> None:
    """PNG con el cuadro longitud x coste y el dispersión de la especie."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sel = [r for r in rows if r["genome"] == genome]
    if not sel:
        return
    grid = {}
    for r in grid_rows(genome, sel):
        grid[(r["len_bin"], r["cost_class"])] = r["n"]
    lnames = [b[2] for b in LEN_BINS]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    mat = [[grid.get((ln, c), 0) for c in COST_CLASSES] for ln in lnames]
    ax = axes[0]
    im = ax.imshow(mat, aspect="auto", cmap="viridis")
    ax.set_xticks(range(len(COST_CLASSES)), COST_CLASSES)
    ax.set_yticks(range(len(lnames)), lnames)
    ax.set_xlabel("clase de coste (terciles de la especie)")
    ax.set_ylabel("longitud (residuos)")
    ax.set_title(f"{genome}: cuadro longitud x coste")
    for i in range(len(lnames)):
        for j in range(len(COST_CLASSES)):
            ax.text(j, i, str(mat[i][j]), ha="center", va="center",
                    color="white" if mat[i][j] < max(max(r_) for r_ in mat) * 0.6 else "black",
                    fontsize=8)
    fig.colorbar(im, ax=ax, shrink=0.8, label="proteínas")
    ax2 = axes[1]
    ax2.scatter([r["length"] for r in sel], [r["cost_index"] for r in sel],
                s=6, alpha=0.35, linewidths=0)
    ax2.axhline(1.0, color="grey", lw=0.8, ls="--")
    ax2.set_xscale("log")
    ax2.set_xlabel("longitud (log)")
    ax2.set_ylabel("coste relativo a la especie")
    ax2.set_title(f"{genome}: longitud vs coste (n={len(sel)})")
    fig.tight_layout()
    path = outdir / f"protein_cost_{genome}.png"
    fig.savefig(path, dpi=140)
    plt.close(fig)
    print(f"figura: {path}")


if __name__ == "__main__":
    main()
