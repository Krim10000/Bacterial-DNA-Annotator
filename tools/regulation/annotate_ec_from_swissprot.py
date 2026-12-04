#!/usr/bin/env python3
"""Asigna EC a genes.tsv usando DIAMOND vs Swiss-Prot + Rhea2EC."""
from __future__ import annotations
import csv,re,subprocess,tempfile
from collections import defaultdict
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
DB=ROOT/'data'/'db'/'swissprot.dmnd'
def read(p):
 with p.open(encoding='utf-8',errors='replace',newline='') as fh: return list(csv.DictReader(fh,delimiter='\t'))
def acc(x):
 m=re.search(r'\|([A-Z0-9]+)\|',x or ''); return m.group(1) if m else (x or '').split('|')[0]
def main():
 r2u=read(ROOT/'data'/'metabolism'/'rhea2uniprot_sprot.tsv')
 r2e=read(ROOT/'data'/'metabolism'/'rhea2ec.tsv')
 acc_rhea=defaultdict(set); rhea_ec=defaultdict(set)
 for r in r2u: acc_rhea[acc(r.get('ID'))].add((r.get('RHEA_ID') or '').split(':')[-1])
 for r in r2e: rhea_ec[(r.get('RHEA_ID') or '').split(':')[-1]].add((r.get('ID') or '').strip())
 for g in ['saureus','mtb_h37rv','vcholerae','cdifficile','subtilis']:
  prot=ROOT/'data'/'annotations_ab_initio'/g/'proteins.faa'
  if not prot.exists(): prot=ROOT/'data'/'regulation'/g/'proteins.faa'
  if not prot.exists(): print(g,'no proteins'); continue
  with tempfile.TemporaryDirectory() as td:
   out=Path(td)/'hits.m8'
   subprocess.run(['diamond','blastp','-q',str(prot),'-d',str(DB),'-o',str(out),
                   '--outfmt','6','qseqid','sseqid','pident','length','evalue','bitscore',
                   '--max-target-seqs','5','--threads','4','--quiet'],check=True)
   best={}
   for line in out.read_text().splitlines():
    q,s,p,l,e,b=line.split('\t')[:6]
    b=float(b)
    if q not in best or b>best[q][1]: best[q]=(acc(s),b)
  ec_by_gene={}
  for q,(a,b) in best.items():
   ecs=set()
   for rid in acc_rhea.get(a,()): ecs |= rhea_ec.get(rid,set())
   ecs={x for x in ecs if re.match(r'^\d+\.\d+\.\d+\.\d+$',x)}
   if ecs: ec_by_gene[q]=';'.join(sorted(ecs))
  gp=ROOT/'data'/'regulation'/g/'genes.tsv'
  rows=read(gp); n=0
  if rows and 'ec' not in rows[0]: 
   for r in rows: r['ec']=''
  for r in rows:
   ec=ec_by_gene.get(r.get('gene_id',''))
   if ec: r['ec']=ec; n+=1
  with gp.open('w',newline='') as fh:
   w=csv.DictWriter(fh,fieldnames=list(rows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(rows)
  print(g,'genes',len(rows),'with_ec',n,'diamond_hits',len(best))
if __name__=='__main__': main()
