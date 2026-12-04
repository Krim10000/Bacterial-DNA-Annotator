#!/usr/bin/env python3
"""Mide el efecto de las etiquetas como prior sobre predicciones sigma K-12."""
from __future__ import annotations
import argparse, csv, json, re, statistics
from collections import Counter, defaultdict
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXPECTED={"sigma32":"heat_shock","sigma28":"flagellum","sigma54":"nitrogen",
          "sigma38":"stationary","sigma24":"envelope"}


def read(p):
    if not p.exists(): return []
    with p.open(encoding="utf-8",errors="replace") as fh:
        return list(csv.DictReader(fh,delimiter="\t"))


def label_set(path):
    out={}
    for r in read(path):
        out[r.get("operon_id","")] = {x for x in (r.get("labels") or "").replace(",",";").split(";") if x}
    return out


def metrics(rows, labels, bonus, use_labels=True):
    tp=fp=fn=0; singles=[]; per=defaultdict(lambda:[0,0,0])
    for r in rows:
        true=set(r["true"])
        cands=[]
        for x in r["cands"]:
            add=bonus if (use_labels and x["sigma"] in EXPECTED and EXPECTED[x["sigma"]] in labels.get(r["operon_id"],set())) else 0
            cands.append((x["z"]+add,x["sigma"]))
        cands.sort(reverse=True)
        pred=cands[0][1] if cands else ""
        if len(true)==1: singles.append(pred in true)
        use=set([pred]) if len(true)<=1 else {s for _,s in cands[:3]}
        for s in set(EXPECTED) | true:
            if s in true and s in use: per[s][0]+=1
            elif s in use: per[s][1]+=1
            elif s in true: per[s][2]+=1
    f1s=[]
    for s,(t,f,m) in per.items():
        p=t/(t+f) if t+f else 0; rec=t/(t+m) if t+m else 0
        if t+m: f1s.append(2*p*rec/(p+rec) if p+rec else 0)
    return {"top1":round(sum(singles)/len(singles),4) if singles else None,
            "macro_f1":round(statistics.mean(f1s),4) if f1s else None,
            "per_sigma":{s:{"tp":v[0],"fp":v[1],"fn":v[2]} for s,v in per.items()}}


def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument("--data-root",type=Path,default=ROOT/"data"); ap.add_argument("--out",type=Path,default=ROOT/"reports/sigma_label_prior")
    a=ap.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
    ops={r["label"]:r["operon_id"] for r in read(a.data_root/"regulation/ecoli_k12/operons.tsv")}
    targets=defaultdict(set)
    for r in read(a.data_root/"regulondb/NetworkSigmaTU.tsv"):
        s=(r.get("1)sigmaName") or "").strip(); tu=re.split(r"[\[\s]",(r.get("2)regulatedTUName") or "").strip())[0]
        if s and tu in ops: targets[ops[tu]].add(s)
    labels=defaultdict(set)
    for p in (ROOT/"reports/labels_pilot/ecoli_k12_operon_labels.tsv",ROOT/"reports/labels_pilot/ecoli_k12_go_operon_labels.tsv"):
        for oid,x in label_set(p).items(): labels[oid]|=x
    for oid,x in label_set(ROOT/"reports/labels_pilot/ecoli_k12_kegg_pathway_operons.tsv").items():
        labels[oid]|={f"KEGG::{y}" for y in x}
    rows=[]
    for r in read(a.data_root/"sigma/ecoli_k12/sigma_promoters.tsv"):
        oid=r.get("operon_id",""); true=targets.get(oid,set())
        if not true: continue
        cands=[{"sigma":r.get("sigma",""),"z":float(r.get("zscore") or 0)}]
        try:
            for x in json.loads(r.get("alternatives") or "[]"):
                if isinstance(x,dict) and x.get("sigma"): cands.append({"sigma":x["sigma"],"z":float(x.get("z") or 0)})
        except Exception: pass
        rows.append({"operon_id":oid,"true":sorted(true),"cands":cands})
    out={}
    for b in (0,0.25,0.5,1.0,2.0):
        out[str(b)]=metrics(rows,labels,b)
    (a.out/"k12.json").write_text(json.dumps({"n_operons":len(rows),"results":out},indent=1),encoding="utf-8")
    print(json.dumps({"n_operons":len(rows),"results":out},indent=1)[:3000])

if __name__=="__main__": raise SystemExit(main())
