#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prueba de detección de TF con set positivo y negativo (K-12).

No usa la anotación como entrada del detector. La anotación solo se usa para
construir los conjuntos:

  * positivos: genes de RegulonDB TFSet;
  * negativos: enzimas/transportadores/ribosomales bien anotados que no están
    en TFSet y cuyo producto no dice TF/regulador.

Capas evaluadas:
  1. dominio HMM (panel TF de 299 modelos, solo DBD);
  2. homología DIAMOND contra Swiss-Prot TF;
  3. unión HMM ∪ DIAMOND;
  4. baseline de producto (para mostrar por qué no se usa como detector).

Salidas:
    data/benchmark/tf_detection/k12_sets.tsv
    data/benchmark/tf_detection/results.json
    docs/TF_DETECTION_BENCHMARK.md
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RD = DATA / "regulondb"
GENES = DATA / "regulation" / "ecoli_k12" / "genes.tsv"
PROTEINS = DATA / "regulation" / "ecoli_k12" / "proteins.faa"
HMM = DATA / "allostery" / "work" / "tf_domains.hmm"
ARCH_HMM = DATA / "mobile_typing" / "_work" / "pfam_panel" / "panel.hmm"
DMND = DATA / "allostery" / "work" / "sprot_tf.dmnd"
OUT = DATA / "benchmark" / "tf_detection"
DOC = ROOT / "docs" / "TF_DETECTION_BENCHMARK.md"

DBD_OK = ("HTH", "LacI", "TetR_N", "MerR", "DtxR", "Fur", "PadR", "Rrf2",
          "NrdR", "MetJ", "HxlR", "NikR", "CopY", "CsoR", "MarR", "AsnC",
          "IclR", "RpiR", "SorC", "Trp_repressor", "LysR", "DeoR", "UTRA",
          "AraC", "GntR", "AbrB", "Crp", "Fnr", "OmpR", "NarL", "LuxR",
          "Xre", "Cro", "CI", "LexA")
ENZYME = re.compile(r"(synthase|dehydrogenase|kinase|transferase|peptidase|"
                    r"protease|reductase|oxidase|hydrolase|lyase|isomerase|"
                    r"ligase|phosphatase|polymerase|permease|transporter|"
                    r"ribosomal protein|chaperone|ATPase|aminotransferase)", re.I)
NON_TF = re.compile(r"(transcription|regulator|repressor|sigma factor|"
                    r"DNA-binding|HTH|two-component|response regulator|"
                    r"antiterminator|anti-sigma)", re.I)
#: Negativos difíciles: pliegues de unión a ADN que no son TF clásicos.
HARD_NEG = re.compile(r"(integrase|recombinase|transposase|restriction|"
                      r"helicase|ATPase|toxin|antitoxin|pilin|secretion|"
                      r"structural|chaperone|protease)", re.I)
TF_LIKE = re.compile(r"(transcriptional regulator|transcriptional repressor|"
                     r"DNA-binding transcriptional|sigma factor)", re.I)
#: Dominios móviles que indican recombinación/transposición, no TF.
ARCH_NON_TF = re.compile(r"^(DDE_Tnp|Phage_integrase|Integrase|Resolvase|"
                         r"Recombinase|rve)")


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _fasta(path: Path) -> dict[str, str]:
    out, name, buf = {}, None, []
    for line in path.read_text(errors="ignore").splitlines():
        if line.startswith(">"):
            if name:
                out[name] = "".join(buf)
            name = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out


def _write_fasta(path: Path, seqs: dict[str, str], ids: list[str]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for pid in ids:
            fh.write(f">{pid}\n{seqs[pid]}\n")


def build_sets() -> dict:
    tf = _read(RD / "TFSet.tsv")
    names = {(r["2)name"] or "").strip().lower() for r in tf if r.get("2)name")}
    bnums = {(r["5)geneBnumberCodingForTF"] or "").strip().lower()
             for r in tf if r.get("5)geneBnumberCodingForTF")}
    genes = _read(GENES)
    prot = _fasta(PROTEINS)
    pos, neg = [], []
    for g in genes:
        pid = (g.get("gene_id") or "").strip()
        if pid not in prot:
            continue
        name = (g.get("gene_name") or "").strip().lower()
        bnum = (g.get("locus_tag") or "").strip().lower()
        product = (g.get("product") or "")
        if name in names or bnum in bnums:
            pos.append({"protein_id": pid, "gene_name": g.get("gene_name", ""),
                        "locus_tag": g.get("locus_tag", ""), "label": "positive",
                        "category": "RegulonDB_TFSet", "product": product,
                        "ec": g.get("ec", ""), "length": len(prot[pid])})
        elif (not NON_TF.search(product) and (g.get("ec") or ENZYME.search(product))
              and 50 <= len(prot[pid]) <= 1500):
            neg.append({"protein_id": pid, "gene_name": g.get("gene_name", ""),
                        "locus_tag": g.get("locus_tag", ""), "label": "negative",
                        "category": "enzyme_transport_ribosomal", "product": product,
                        "ec": g.get("ec", ""), "length": len(prot[pid])})
    # Negativos deterministas, mismo tamaño que positivos; orden por locus.
    neg.sort(key=lambda r: (r["locus_tag"], r["protein_id"]))
    neg = neg[:len(pos)]
    # Negativos difíciles: proteínas con pliegue/función de unión a ADN que no
    # están en TFSet (integrasas, transposasas, ATPasas, etc.). No son un gold
    # perfecto: podrían ser TF no anotados; por eso se reportan aparte.
    hard = []
    for g in genes:
        pid = (g.get("gene_id") or "").strip()
        if pid not in prot:
            continue
        name = (g.get("gene_name") or "").strip().lower()
        bnum = (g.get("locus_tag") or "").strip().lower()
        product = (g.get("product") or "")
        if name in names or bnum in bnums:
            continue
        if HARD_NEG.search(product) and not TF_LIKE.search(product):
            hard.append({"protein_id": pid, "gene_name": g.get("gene_name", ""),
                         "locus_tag": g.get("locus_tag", ""), "label": "hard_negative",
                         "category": "non_tf_DBD_fold", "product": product,
                         "ec": g.get("ec", ""), "length": len(prot[pid])})
    hard.sort(key=lambda r: (r["locus_tag"], r["protein_id"]))
    hard = hard[:120]
    return {"positives": pos, "negatives": neg, "hard": hard, "seqs": prot}


def run_hmm(faa: Path, out: Path) -> dict[str, dict]:
    dom = out / "tf.domtbl"
    cmd = ["hmmsearch", "--domtblout", str(dom), "--cut_ga", "--noali",
           "--cpu", "4", str(HMM), str(faa)]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-1000:])
    best: dict[str, dict] = {}
    for line in dom.read_text(errors="ignore").splitlines():
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 23:
            continue
        hmm = f[3]
        if not hmm.startswith(DBD_OK):
            continue
        pid = f[0]
        try:
            ev = float(f[12])
            score = float(f[13])
        except ValueError:
            continue
        if pid not in best or score > best[pid]["score"]:
            best[pid] = {"hmm": hmm, "evalue": ev, "score": score,
                         "from": int(f[19]), "to": int(f[20])}
    return best


def run_diamond(faa: Path, out: Path) -> dict[str, dict]:
    tsv = out / "sprot.diamond.tsv"
    cmd = ["diamond", "blastp", "-q", str(faa), "-d", str(DMND),
           "-o", str(tsv), "--outfmt", "6", "qseqid", "sseqid", "pident",
           "length", "qlen", "evalue", "bitscore", "qcovhsp",
           "--max-target-seqs", "1", "--threads", "4", "--quiet"]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-1000:])
    best = {}
    for line in tsv.read_text(errors="ignore").splitlines():
        f = line.split("\t")
        if len(f) < 8:
            continue
        try:
            rec = {"target": f[1], "pident": float(f[2]), "evalue": float(f[5]),
                   "bitscore": float(f[6]), "qcov": float(f[7])}
        except ValueError:
            continue
        if rec["pident"] >= 40 and rec["qcov"] >= 70 and rec["evalue"] <= 1e-5:
            best[f[0]] = rec
    return best


def run_arch(faa: Path, out: Path) -> dict[str, list[str]]:
    """Dominios móviles (transposasa/integrasa/recombinasa) por proteína."""
    if not ARCH_HMM.exists():
        return {}
    dom = out / "arch.domtbl"
    cmd = ["hmmsearch", "--domtblout", str(dom), "--cut_ga", "--noali",
           "--cpu", "4", str(ARCH_HMM), str(faa)]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1200)
    if r.returncode != 0:
        return {}
    out_dom: dict[str, list[str]] = {}
    for line in dom.read_text(errors="ignore").splitlines():
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 23:
            continue
        out_dom.setdefault(f[0], []).append(f[3])
    return out_dom


def add_context(rows: list[dict]) -> dict:
    """Contexto genómico: operón, sigma del operón, vecinos TF/móviles."""
    op_file = DATA / "regulation" / "ecoli_k12" / "operon_genes.tsv"
    op_rows = _read(op_file) if op_file.exists() else []
    sig_file = DATA / "sigma" / "ecoli_k12" / "sigma_promoters.tsv"
    sig_rows = _read(sig_file) if sig_file.exists() else []
    gene_op = {}
    op_genes: dict[str, list[str]] = {}
    for r in op_rows:
        gid = (r.get("gene_id") or "").strip()
        op = (r.get("operon_id") or "").strip()
        if gid and op:
            gene_op[gid] = op
            op_genes.setdefault(op, []).append(gid)
    op_sigma = {}
    for r in sig_rows:
        op = (r.get("operon_id") or "").strip()
        sig = (r.get("sigma") or "").strip()
        if op and sig:
            op_sigma.setdefault(op, set()).add(sig)
    genes = _read(GENES)
    order = sorted(genes, key=lambda g: (g.get("contig", ""),
                                        int(g.get("start", 0) or 0)))
    pos = {g.get("gene_id"): i for i, g in enumerate(order)}
    tf_ids = {r["protein_id"] for r in rows if r["label"] == "positive"}
    mobile_ids = {r["protein_id"] for r in rows if r.get("arch_non_tf")}
    for r in rows:
        pid = r["protein_id"]
        op = gene_op.get(pid, "")
        r["context_operon"] = op
        r["context_operon_size"] = len(op_genes.get(op, [])) if op else 0
        r["context_has_sigma"] = bool(op and op_sigma.get(op))
        r["context_sigmas"] = ";".join(sorted(op_sigma.get(op, set()))) if op else ""
        i = pos.get(pid)
        neigh = []
        if i is not None:
            for j in (i - 2, i - 1, i + 1, i + 2):
                if 0 <= j < len(order):
                    neigh.append(order[j].get("gene_id"))
        r["context_neighbor_tf"] = any(n in tf_ids for n in neigh)
        r["context_neighbor_mobile"] = any(n in mobile_ids for n in neigh)
        r["context_score"] = sum((bool(op), bool(r["context_has_sigma"]),
                                  bool(r["context_neighbor_tf"]),
                                  not bool(r["context_neighbor_mobile"])))
        r["context_tf"] = bool(r["arch_union"] and r["context_score"] >= 1)
    return {
        "positives_with_operon": sum(1 for r in rows if r["label"] == "positive"
                                     and r["context_operon"]),
        "hard_with_operon": sum(1 for r in rows if r["label"] == "hard_negative"
                                and r["context_operon"]),
        "positives_with_sigma": sum(1 for r in rows if r["label"] == "positive"
                                    and r["context_has_sigma"]),
        "hard_with_sigma": sum(1 for r in rows if r["label"] == "hard_negative"
                               and r["context_has_sigma"]),
    }


def metrics(rows: list[dict], flag: str) -> dict:
    neg = {"negative", "hard_negative"}
    tp = sum(1 for r in rows if r["label"] == "positive" and r[flag])
    fn = sum(1 for r in rows if r["label"] == "positive" and not r[flag])
    fp = sum(1 for r in rows if r["label"] in neg and r[flag])
    tn = sum(1 for r in rows if r["label"] in neg and not r[flag])
    p = tp / (tp + fp) if tp + fp else 0.0
    rec = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * p * rec / (p + rec) if p + rec else 0.0
    return {"tp": tp, "fn": fn, "fp": fp, "tn": tn,
            "precision": round(p, 4), "recall": round(rec, 4),
            "f1": round(f1, 4)}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    sets = build_sets()
    rows = sets["positives"] + sets["negatives"] + sets["hard"]
    ids = [r["protein_id"] for r in rows]
    _write_fasta(out / "sets.faa", sets["seqs"], ids)
    with (out / "k12_sets.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    hmm = run_hmm(out / "sets.faa", out)
    dia = run_diamond(out / "sets.faa", out)
    arch = run_arch(out / "sets.faa", out)
    for r in rows:
        pid = r["protein_id"]
        r["hmm_tf"] = pid in hmm
        r["mobile_domains"] = ";".join(sorted(set(arch.get(pid, []))))
        r["arch_non_tf"] = any(ARCH_NON_TF.search(d)
                               for d in arch.get(pid, []))
        r["arch_tf"] = r["hmm_tf"] and not r["arch_non_tf"]
        r["hmm_domain"] = hmm.get(pid, {}).get("hmm", "")
        r["diamond_tf"] = pid in dia
        r["diamond_target"] = dia.get(pid, {}).get("target", "")
        r["arch_union"] = r["arch_tf"] or r["diamond_tf"]
        r["union_tf"] = r["hmm_tf"] or r["diamond_tf"]
        r["both_tf"] = r["hmm_tf"] and r["diamond_tf"]
        r["annotation_tf"] = bool(NON_TF.search(r["product"]) or
                                  "transcription" in r["product"].lower())

    context_stats = add_context(rows)
    easy_rows = sets["positives"] + sets["negatives"]
    hard_rows = sets["positives"] + sets["hard"]
    result = {
        "n_positive": len(sets["positives"]),
        "n_negative": len(sets["negatives"]),
        "n_hard_negative": len(sets["hard"]),
        "hmm": metrics(rows, "hmm_tf"),
        "diamond": metrics(rows, "diamond_tf"),
        "union": metrics(rows, "union_tf"),
        "intersection": metrics(rows, "both_tf"),
        "annotation_baseline": metrics(rows, "annotation_tf"),
        "arch": metrics(rows, "arch_tf"),
        "arch_union": metrics(rows, "arch_union"),
        "easy_hmm": metrics(easy_rows, "hmm_tf"),
        "easy_diamond": metrics(easy_rows, "diamond_tf"),
        "easy_union": metrics(easy_rows, "union_tf"),
        "hard_hmm": metrics(hard_rows, "hmm_tf"),
        "hard_diamond": metrics(hard_rows, "diamond_tf"),
        "hard_union": metrics(hard_rows, "union_tf"),
        "hard_arch_union": metrics(hard_rows, "arch_union"),
        "context": metrics(rows, "context_tf"),
        "hard_context": metrics(hard_rows, "context_tf"),
        "context_stats": context_stats,
        "hard_false_positives_arch": [
            {"protein_id": r["protein_id"], "gene": r["gene_name"],
             "product": r["product"], "domain": r["hmm_domain"]}
            for r in sets["hard"] if r["arch_union"]][:20],
        "false_negatives_hmm": [
            {"protein_id": r["protein_id"], "gene": r["gene_name"],
             "product": r["product"]}
            for r in rows if r["label"] == "positive" and not r["hmm_tf"]][:20],
        "false_positives_hmm": [
            {"protein_id": r["protein_id"], "gene": r["gene_name"],
             "product": r["product"], "domain": r["hmm_domain"]}
            for r in rows if r["label"] == "negative" and r["hmm_tf"]][:20],
        "false_negatives_union": [
            {"protein_id": r["protein_id"], "gene": r["gene_name"],
             "product": r["product"]}
            for r in rows if r["label"] == "positive" and not r["union_tf"]][:20],
        "false_positives_union": [
            {"protein_id": r["protein_id"], "gene": r["gene_name"],
             "product": r["product"], "domain": r["hmm_domain"],
             "diamond": r["diamond_target"]}
            for r in rows if r["label"] in {"negative", "hard_negative"} and r["union_tf"]][:20],
        "hard_false_positives_hmm": [
            {"protein_id": r["protein_id"], "gene": r["gene_name"],
             "product": r["product"], "domain": r["hmm_domain"]}
            for r in sets["hard"] if r["hmm_tf"]][:20],
        "hard_false_positives_union": [
            {"protein_id": r["protein_id"], "gene": r["gene_name"],
             "product": r["product"], "domain": r["hmm_domain"],
             "diamond": r["diamond_target"]}
            for r in sets["hard"] if r["union_tf"]][:20],
    }
    (out / "results.json").write_text(json.dumps(result, ensure_ascii=False,
                                                  indent=2), encoding="utf-8")

    lines = [
        "# Detección de TF sin anotación: prueba positiva/negativa",
        "",
        "> **Última modificación:** 2026-11-27",
        "> **Genoma:** *E. coli* K-12.",
        "> **Positivos:** genes de RegulonDB `TFSet`.",
        "> **Negativos:** enzimas, transportadores y ribosomales bien anotados,",
        "> fuera de `TFSet`, sin producto de TF/regulador.",
        "",
        "## Conjuntos",
        "",
        f"- Positivos: **{result['n_positive']}**",
        f"- Negativos fáciles: **{result['n_negative']}**",
        f"- Negativos difíciles (pliegues DBD no-TF): **{result['n_hard_negative']}**",
        "",
        "## Resultados",
        "",
        "| Capa | TP | FN | FP | TN | precision | recall | F1 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for label, key in (("HMM de dominio DBD (todos)", "hmm"),
                       ("DIAMOND vs Swiss-Prot TF (todos)", "diamond"),
                       ("Unión HMM ∪ DIAMOND (todos)", "union"),
                       ("Arquitectura HMM (sin dominios móviles)", "arch"),
                       ("Arquitectura ∪ DIAMOND", "arch_union"),
                       ("Arquitectura ∪ DIAMOND + contexto", "context"),
                       ("Intersección HMM ∩ DIAMOND", "intersection"),
                       ("HMM solo negativos fáciles", "easy_hmm"),
                       ("Unión solo negativos fáciles", "easy_union"),
                       ("HMM con negativos difíciles", "hard_hmm"),
                       ("Unión con negativos difíciles", "hard_union"),
                       ("Arquitectura ∪ DIAMOND con difíciles", "hard_arch_union"),
                       ("Baseline de producto", "annotation_baseline")):
        m = result[key]
        lines.append(f"| {label} | {m['tp']} | {m['fn']} | {m['fp']} | {m['tn']} | "
                     f"{m['precision']:.3f} | {m['recall']:.3f} | {m['f1']:.3f} |")
    lines += [
        "",
        "## Falsos negativos HMM (muestra)",
        "",
    ]
    for r in result["false_negatives_hmm"][:10]:
        lines.append(f"- `{r['gene']}` — {r['product'][:90]}")
    lines += ["", "## Falsos positivos en negativos difíciles (muestra)", ""]
    for r in result["hard_false_positives_union"][:10]:
        lines.append(f"- `{r['gene']}` — {r['product'][:90]} · dominio `{r['domain']}`")
    lines += ["", "## Falsos positivos tras arquitectura (muestra)", ""]
    for r in result["hard_false_positives_arch"][:10]:
        lines.append(f"- `{r['gene']}` — {r['product'][:90]} · dominio `{r['domain']}`")
    lines += ["", "## Falsos positivos HMM en negativos fáciles (muestra)", ""]
    for r in result["false_positives_hmm"][:10]:
        lines.append(f"- `{r['gene']}` — {r['product'][:90]} · dominio `{r['domain']}`")
    lines += [
        "",
        "## Contexto genómico",
        "",
        f"- Positivos con operón: **{context_stats['positives_with_operon']}/{result['n_positive']}**",
        f"- Negativos difíciles con operón: **{context_stats['hard_with_operon']}/{result['n_hard_negative']}**",
        f"- Positivos con sigma en el operón: **{context_stats['positives_with_sigma']}/{result['n_positive']}**",
        f"- Negativos difíciles con sigma en el operón: **{context_stats['hard_with_sigma']}/{result['n_hard_negative']}**",
        "",
        "El contexto no se usa para excluir: se usa como prior y para ordenar",
        "candidatos. Un TF puede estar en un operón sin sigma anotado.",
        "",
        "## Lectura",
        "",
        "El HMM de dominio tiene buena sensibilidad pero no distingue un TF de",
        "una proteína con HTH u otro dominio de unión. DIAMOND contra Swiss-Prot",
        "aporta homología, pero no cubre familias sin representante. La unión",
        "mejora el recall a costa de precisión; la intersección es conservadora.",
        "",
        "Ninguna capa sola es suficiente. El siguiente paso es añadir",
        "arquitectura de dominios, contexto y ortología, y repetir con negativos",
        "difíciles (proteínas con HTH que no son TF).",
        "",
        "## Reproducir",
        "",
        "```bash",
        "python scripts/regulatory/05_benchmark_tf_detection.py",
        "```",
    ]
    DOC.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({k: result[k] for k in ("n_positive", "n_negative", "hmm",
                                             "diamond", "union", "intersection")},
                     ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
