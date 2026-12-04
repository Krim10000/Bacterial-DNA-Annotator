#!/usr/bin/env python3
"""Recupera TF→operón desde PRODORIC binding sites y los añade a regulon.json.

No copia casos K-12 ni CASES. Usa organismos y dianas de PRODORIC; si la diana
no se puede mapear a un operón local, no inventa la arista.
"""
from __future__ import annotations
import csv, json, re
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
SITES=ROOT/'data'/'regulatory'/'external'/'prodoric'/'prodoric_binding_sites.tsv'
SPECIES={
 'escherichia coli':'ecoli_k12','bacillus subtilis':'subtilis',
 'pseudomonas aeruginosa':'paeruginosa','staphylococcus aureus':'saureus',
 'mycobacterium tuberculosis':'mtb_h37rv','vibrio cholerae':'vcholerae',
 'clostridioides difficile':'cdifficile',
}
def norm(x): return re.sub(r'[^a-z0-9]+','',(x or '').lower())
def read_tsv(p):
 with p.open(encoding='utf-8',errors='replace',newline='') as fh:
  return list(csv.DictReader(fh,delimiter='\t'))
def match(label, ops):
 n=norm(label)
 if not n: return None
 exact=[o for o in ops if norm(o.get('label'))==n or norm(o.get('operon_id'))==n]
 if exact: return exact[0]
 # match by any gene name or by prefix of concatenated names
 for o in ops:
  genes=norm(o.get('gene_names')); ids=norm(o.get('genes'))
  if n and (n==genes or n==ids): return o
  for g in (o.get('gene_names') or '').split(','):
   gg=norm(g)
   if gg and (n==gg or n.startswith(gg) or gg.startswith(n) and len(gg)>2):
    return o
 return None
def main():
 sites=read_tsv(SITES); print('sites',len(sites))
 by=Counter(); imported=Counter(); unresolved=Counter()
 for g in sorted(set(SPECIES.values())):
  p=ROOT/'data'/'regulation'/g
  if not (p/'genes.tsv').exists(): continue
  ops=read_tsv(p/'operons.tsv') if (p/'operons.tsv').exists() else []
  gene_to_op={}
  if (p/'operon_genes.tsv').exists():
   for row in read_tsv(p/'operon_genes.tsv'):
    for key in (row.get('gene_name'), row.get('locus_tag')):
     if key: gene_to_op[norm(key)]=row.get('operon_id')
  regpath=p/'regulon.json'
  d=json.loads(regpath.read_text()) if regpath.exists() else {'genome':g,'edges':[],'nodes':[]}
  edges=d.setdefault('edges',[])
  seen={(e.get('tf'),e.get('target_operon'),e.get('site')) for e in edges}
  for r in sites:
   org=r.get('source_organism','').casefold()
   if SPECIES.get(org)!=g: continue
   by[g]+=1
   target=r.get('target_operon') or ''
   op=match(target,ops)
   if op is None:
    oid=gene_to_op.get(norm(target))
    if oid:
     op=next((o for o in ops if o.get('operon_id')==oid), {'operon_id':oid,'genes':'','label':target})
   if not op:
    unresolved[g]+=1; continue
   tf=r.get('tf_name') or ''
   if not tf: continue
   sign={'repression':'-','activation':'+','dual':'dual','bend':'bend'}.get((r.get('regulation') or '').casefold(),'unknown')
   key=(tf,op['operon_id'],r.get('binding_sequence'))
   if key in seen: continue
   seen.add(key)
   edges.append({
    'attempted':'prodoric_external','confidence':'medium',
    'dist_to_start':0,'effector':'','evidence':f"PRODORIC {r.get('matrix_id','')};{r.get('evidence','')};{r.get('experiments','')}",
    'mismatches':0,'sign':sign,'site':r.get('binding_sequence',''),
    'source':'prodoric_external','status':'documented_reference',
    'target_genes':op.get('genes',''),'target_label':op.get('label',''),
    'target_operon':op['operon_id'],'tf':tf,
   })
   imported[g]+=1
  d['summary']=d.get('summary') or {}
  d['summary']['prodoric_imported']=imported[g]
  d['summary']['prodoric_unmapped']=unresolved[g]
  regpath.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
  print(g,'sites',by[g],'imported',imported[g],'unmapped',unresolved[g])
if __name__=='__main__': main()
