#!/usr/bin/env python3
"""Transferir rol/efector documentado de TF de referencia a otro genoma.

Dos modos:
1. ``ortholog``: DIAMOND proteína-proteína, identidad/cobertura.
2. ``family``: misma clase DBD/HMM o familia cuando no hay ortólogo 1:1.

No usa el nombre del gen como prueba. Toda fila es ``ortholog_annotation`` o
``family_annotation``; no es documentación local, gold ni cierre.
"""
from __future__ import annotations
import argparse, csv, re, subprocess, tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
COLS = ("genome", "tf", "protein_id", "reference_tf", "reference_protein",
        "mode", "identity", "coverage", "role", "effector", "condition",
        "sign_target", "sign_effector", "source", "claim_level", "status")

def read(p):
    p = Path(p)
    if not p.exists(): return []
    with p.open(encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def first(row, *keys):
    for k in keys:
        v = str(row.get(k) or "").strip()
        if v: return v
    return ""

def class_key(*values):
    """Clase DBD estable: HTH_1 -> HTH, LysR_substrate -> LYSR."""
    for value in values:
        text = re.sub(r"[^A-Za-z0-9]+", "_", str(value or "")).strip("_").upper()
        if not text or text in {"OTHER", "NONE", "UNKNOWN", "NA", "N/A"}:
            continue
        head = text.split("_")[0]
        if len(head) >= 3:
            return head
    return ""

def prior_index(out_root, ref):
    rows = read(out_root/"functional_prior"/ref/"functional_prior.tsv")
    if not rows:
        rows = read(out_root.parent/"results"/"five_species"/"functional_prior"/ref/"functional_prior.tsv")
    return {first(x, "tf").lower(): x for x in rows if first(x, "tf")}

def unique_value(rows, field):
    vals = sorted({first(x, field) for x in rows if first(x, field)})
    return vals[0] if len(vals) == 1 else ""

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reference", default="ecoli_k12")
    ap.add_argument("--target", default="subtilis")
    ap.add_argument("--data-root", type=Path, default=ROOT/"data")
    ap.add_argument("--out-root", type=Path, default=ROOT/"out")
    ap.add_argument("--min-identity", type=float, default=50.0)
    ap.add_argument("--min-coverage", type=float, default=0.6)
    ap.add_argument("--no-family", action="store_true")
    args = ap.parse_args()
    ref, tgt = args.reference, args.target
    ref_dir = args.data_root/"regulation"/ref
    tgt_dir = args.data_root/"regulation"/tgt
    ref_faa, tgt_faa = ref_dir/"proteins.faa", tgt_dir/"proteins.faa"
    if not ref_faa.exists() or not tgt_faa.exists():
        raise SystemExit("faltan proteomas")
    ref_gene = {first(x, "gene_id"): x for x in read(ref_dir/"genes.tsv")}
    ref_cand = {first(x, "protein_id"): x for x in
                read(args.data_root/"tf_candidates"/ref/"tf_candidates.tsv")}
    tgt_cand = {first(x, "protein_id"): x for x in
                read(args.data_root/"tf_candidates"/tgt/"tf_candidates.tsv")
                if first(x, "tf_candidate") == "yes" or first(x, "tf_family") not in ("", "other")}
    ref_prior = prior_index(args.out_root, ref)
    rows, used = [], set()
    # ---- modo ortólogo ----
    with tempfile.TemporaryDirectory() as tmp:
        db = Path(tmp)/"ref"
        subprocess.run(["diamond", "makedb", "--in", str(ref_faa), "--db", str(db), "--quiet"], check=True)
        out = Path(tmp)/"hits.tsv"
        subprocess.run(["diamond", "blastp", "--query", str(tgt_faa), "--db", str(db),
                        "--out", str(out), "--outfmt", "6", "--max-target-seqs", "1",
                        "--evalue", "1e-5", "--quiet"], check=True)
        hits = read(out)
    qlen = {}
    for line in Path(tgt_faa).read_text(errors="replace").splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]; qlen[name] = 0
        elif name:
            qlen[name] += len(line.strip())
    for h in hits:
        vals = list(h.values())
        if len(vals) < 4: continue
        pid, sid = vals[0], vals[1]
        try:
            ident, alen = float(vals[2]), int(float(vals[3]))
        except ValueError:
            continue
        cov = alen/max(1, qlen.get(pid, alen))
        if ident < args.min_identity or cov < args.min_coverage: continue
        cand = tgt_cand.get(pid)
        rg = ref_gene.get(sid)
        if not cand or not rg: continue
        ref_tf = first(rg, "gene_name")
        pr = ref_prior.get(ref_tf.lower())
        if not ref_tf or not pr: continue
        tf = first(cand, "gene", "gene_name") or ref_tf
        used.add(tf.lower())
        rows.append({"genome": tgt, "tf": tf, "protein_id": pid,
                     "reference_tf": ref_tf, "reference_protein": sid,
                     "mode": "ortholog", "identity": f"{ident:.3f}",
                     "coverage": f"{cov:.3f}", "role": first(pr, "role"),
                     "effector": first(pr, "effector"), "condition": first(pr, "condition"),
                     "sign_target": first(pr, "sign_target"),
                     "sign_effector": first(pr, "sign_effector"),
                     "source": "ortholog_annotation",
                     "claim_level": "ortholog_annotation", "status": "candidate"})
    # ---- modo DBD exacto (solo rol) ----
    if not args.no_family:
        ref_by_dbd = defaultdict(list)
        for pid, c in ref_cand.items():
            if first(c, "tf_candidate") != "yes": continue
            dbd = first(c, "hmm_dbd").lower()
            if not dbd or dbd in {"hth", "hth_1", "hth_3", "hth_16"}: continue
            rg = ref_gene.get(pid); ref_tf = first(rg, "gene_name") if rg else ""
            pr = ref_prior.get(ref_tf.lower())
            if not ref_tf or not pr: continue
            ref_by_dbd[dbd].append((ref_tf, pid, pr))
        for pid, c in tgt_cand.items():
            tf = first(c, "gene", "gene_name"); dbd = first(c, "hmm_dbd").lower()
            if not tf or not dbd or tf.lower() in used: continue
            refs = ref_by_dbd.get(dbd) or []
            if not refs: continue
            roles = {first(r[2], "role").lower() for r in refs}
            roles = {r for r in roles if r in {"repressor", "activator", "dual"}}
            if len(roles) != 1: continue
            role = roles.pop()
            ref_tf, ref_pid, pr = refs[0]
            rows.append({"genome": tgt, "tf": tf, "protein_id": pid,
                         "reference_tf": ref_tf, "reference_protein": ref_pid,
                         "mode": "dbd", "identity": "0", "coverage": "0",
                         "role": role, "effector": "", "condition": "",
                         "sign_target": unique_value([r[2] for r in refs], "sign_target"),
                         "sign_effector": "", "source": "dbd_annotation",
                         "claim_level": "dbd_annotation", "status": "candidate"})
            used.add(tf.lower())

    # ---- modo familia / DBD ----
    if not args.no_family:
        ref_by_key = defaultdict(list)
        for pid, c in ref_cand.items():
            if first(c, "tf_candidate") != "yes": continue
            family = first(c, "tf_family").lower()
            if family in {"", "other", "unknown"}: continue
            rg = ref_gene.get(pid)
            ref_tf = first(rg, "gene_name") if rg else ""
            pr = ref_prior.get(ref_tf.lower())
            if not ref_tf or not pr: continue
            ref_by_key[family].append((ref_tf, pid, pr))
        for pid, c in tgt_cand.items():
            tf = first(c, "gene", "gene_name")
            family = first(c, "tf_family").lower()
            if not tf or tf.lower() in used: continue
            if family in {"", "other", "unknown"}: continue
            for key in (family,):
                refs = ref_by_key.get(key) or []
                if not refs: continue
                role, eff = unique_value([r[2] for r in refs], "role"), unique_value([r[2] for r in refs], "effector")
                # Las familias amplias (sigma, RR, arquitecturales) solo
                # transfieren el rol, nunca un efector específico.
                if key in {"sigma", "sigma_regulator", "response_regulator",
                           "architectural", "antitoxin"}:
                    role = {"sigma": "sigma", "sigma_regulator": "sigma_regulator",
                            "response_regulator": "response_regulator",
                            "architectural": "architectural",
                            "antitoxin": "antitoxin"}[key]
                    eff = ""
                if not role and not eff: continue
                ref_tf, ref_pid, pr = refs[0]
                rows.append({"genome": tgt, "tf": tf, "protein_id": pid,
                             "reference_tf": ref_tf, "reference_protein": ref_pid,
                             "mode": "family", "identity": "0", "coverage": "0",
                             "role": role, "effector": eff,
                             "condition": unique_value([r[2] for r in refs], "condition"),
                             "sign_target": unique_value([r[2] for r in refs], "sign_target"),
                             "sign_effector": unique_value([r[2] for r in refs], "sign_effector"),
                             "source": "family_annotation",
                             "claim_level": "family_annotation", "status": "candidate"})
                used.add(tf.lower())
                break
    outdir = args.out_root/"ortholog_annotation"/tgt
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir/"tf_annotation.tsv"
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(f"escrito {path}: {len(rows)} anotaciones")
    print("modos:", {m: sum(1 for r in rows if r['mode'] == m) for m in {r['mode'] for r in rows}})
    for r in rows[:20]: print(r["tf"], "<-", r["reference_tf"], r["mode"], r["identity"], r["role"], r["effector"])

if __name__ == "__main__":
    main()
