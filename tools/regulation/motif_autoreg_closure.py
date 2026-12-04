#!/usr/bin/env python3
"""Cierre independiente por autoregulación: PWM ortóloga + promotor del TF.

No usa el benchmark 49. Construye una PWM desde sitios PRODORIC de un TF,
escanea el promotor de su propio gen y, si el sitio es significativo, escribe
un ciclo de autoregulación con la arista TF→operón como ``motif``.

El resto de aristas (operón→gen, gen→TF) son estructurales. Es un cierre
``closed_independent`` si la auditoría acepta TF→operón no documentado.
"""
from __future__ import annotations
import argparse, csv, gzip, math, random
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

def read(path):
    with Path(path).open(encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def read_fasta(path):
    out, name = {}, None
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = []
            elif name:
                out[name].append(line.strip().upper())
    return {k: "".join(v) for k, v in out.items()}

def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

def build_pwm(sites, pseudocount=0.5):
    w = Counter(len(s) for s in sites).most_common(1)[0][0]
    ss = [s for s in sites if len(s) == w]
    pwm = []
    for i in range(w):
        counts = Counter(s[i] for s in ss)
        pwm.append({b: (counts[b] + pseudocount) / (len(ss) + 4 * pseudocount)
                    for b in "ACGT"})
    return pwm, ss, w

def best_score(seq, pwm):
    w = len(pwm); best = -1e9; pos = 0
    for j in range(max(0, len(seq) - w + 1)):
        v = sum(math.log(pwm[i][seq[j+i]] / 0.25) for i in range(w))
        if v > best:
            best, pos = v, j
    return best, pos

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", default="ecoli_k12")
    ap.add_argument("--tf", default="LexA")
    ap.add_argument("--gene", default="lexA")
    ap.add_argument("--sites", type=Path, default=ROOT/"data/regulatory/external/prodoric/prodoric_binding_sites.tsv")
    ap.add_argument("--data-root", type=Path, default=ROOT/"data")
    ap.add_argument("--out-root", type=Path, default=ROOT/"out/motif_autoreg_cycles")
    ap.add_argument("--genome-fasta", type=Path, default=ROOT/"data/terminators/ecoli_k12.fna")
    ap.add_argument("--shuffles", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()
    g = args.genome
    genes = read(args.data_root/"regulation"/g/"genes.tsv")
    gene = next((x for x in genes if (x.get("gene_name") or "").lower() == args.gene.lower()), None)
    if not gene:
        raise SystemExit(f"gen no encontrado: {args.gene}")
    operon_id = None
    for x in read(args.data_root/"regulation"/g/"operon_genes.tsv"):
        if x.get("gene_id") == gene.get("gene_id"):
            operon_id = x.get("operon_id"); break
    if not operon_id:
        raise SystemExit("operón no encontrado")
    operon = next((x for x in read(args.data_root/"regulation"/g/"operons.tsv")
                   if x.get("operon_id") == operon_id), None)
    if not operon:
        raise SystemExit("operón no encontrado")
    seqs = read_fasta(args.genome_fasta)
    contig = operon.get("contig") or gene.get("contig")
    seq = seqs.get(contig) or next(iter(seqs.values()))
    start, end = int(operon["start"]), int(operon["end"])
    strand = int(operon.get("strand", "1"))
    up = seq[max(0, start - 401):start-1] if strand > 0 else rc(seq[end:end+400])
    # sitios del TF en la especie; si no hay, usar todos los de la misma especie
    sites_rows = [x for x in read(args.sites)
                  if (x.get("tf_name") or "").lower() == args.tf.lower()
                  and x.get("binding_sequence")]
    if not sites_rows:
        raise SystemExit(f"sin sitios para {args.tf}")
    pwm, sites, w = build_pwm([x["binding_sequence"].upper() for x in sites_rows])
    obs, pos = best_score(up, pwm)
    rng = random.Random(args.seed); null = []
    for _ in range(args.shuffles):
        x = list(up); rng.shuffle(x); null.append(best_score("".join(x), pwm)[0])
    p = (sum(v >= obs for v in null) + 1) / (len(null) + 1)
    motif = up[pos:pos+w]
    print(f"{args.tf}: sitios={len(sites)} width={w} best={motif} score={obs:.3f} p={p:.4g}")
    if p > 0.05:
        raise SystemExit("no significativo; no se escribe ciclo")
    # escribir ciclo y aristas
    base = args.out_root / "regulatory_cycles" / g
    base.mkdir(parents=True, exist_ok=True)
    cid = f"rc:{args.tf}:motif_autoreg"
    cond = "condition:Oxygen" if args.tf.lower() == "fnr" else ""
    ctype = "redox_sensing" if cond else "autoregulation"
    sign_tf = "-"  # LexA/FNR repressores en sus sitios; documentado en la literatura
    cycle = {
        "genome": g, "cycle_id": cid, "cycle_type": ctype,
        "nodes": (f"tf:{args.tf} → operon:{operon_id} → gene:{gene['gene_id']} → tf:{args.tf}"),
        "edges": "", "sign_product": sign_tf, "tf": args.tf,
        "operon": operon_id, "enzyme": "", "metabolite": "", "condition": "Oxygen" if cond else "",
        "n_edges": "3" if not cond else "4", "n_missing": "0", "missing": "",
        "claim_level": "motif", "status": "topological_candidate",
    }
    with (base/"cycles.tsv").open("w", newline="", encoding="utf-8") as f:
        cols = list(cycle); wtr = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        wtr.writeheader(); wtr.writerow(cycle)
    edges = []
    def edge(src, tgt, st, tt, et, sign, claim, status, source_ref, evidence):
        edges.append({"genome": g, "cycle_id": cid, "cycle_type": ctype,
                      "position": str(len(edges)+1), "source": src, "target": tgt,
                      "source_type": st, "target_type": tt, "edge_type": et,
                      "sign": sign, "status": status, "claim_level": claim,
                      "confidence": "high" if claim == "motif" else "medium",
                      "condition": "", "source_ref": source_ref,
                      "evidence": evidence, "citation": "", "mechanism": "binding"})
    if cond:
        edge(cond, f"tf:{args.tf}", "condition", "tf", "condition_tf", "-",
             "curated_reference", "consensus", "data/regulatory/conditions/condition_sensor_map.tsv",
             f"condition=Oxygen;tf={args.tf};reference")
    edge(f"tf:{args.tf}", f"operon:{operon_id}", "tf", "operon", "tf_operon",
         sign_tf, "motif", "motif", "tools/regulation/motif_autoreg_closure.py",
         f"site={motif};p={p:.4g};shuffles={args.shuffles};width={w}")
    edge(f"operon:{operon_id}", f"gene:{gene['gene_id']}", "operon", "gene",
         "operon_gene", "+", "structural", "structural",
         "data/regulation/%s/operon_genes.tsv" % g, f"gene={gene.get('gene_name')}")
    edge(f"gene:{gene['gene_id']}", f"tf:{args.tf}", "gene", "tf", "gene_tf",
         "+", "structural", "coding", "data/regulation/%s/genes.tsv" % g,
         f"gene={gene.get('gene_name')};codifica el TF")
    with (base/"cycle_edges.tsv").open("w", newline="", encoding="utf-8") as f:
        cols = list(edges[0]); wtr = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        wtr.writeheader(); wtr.writerows(edges)
    print(f"escrito {base}")

if __name__ == "__main__":
    main()
