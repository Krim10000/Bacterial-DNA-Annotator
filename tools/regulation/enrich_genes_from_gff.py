#!/usr/bin/env python3
"""Añade locus_tag/gene/product/EC desde el GFF original a genes.tsv."""
from __future__ import annotations
import csv,gzip,re
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
SPECIES={'saureus':'saureus','mtb_h37rv':'mtb_h37rv','vcholerae':'vcholerae','cdifficile':'cdifficile'}
def gff(g):
 p=ROOT/'data'/'reference_genomes'/g/f'{g}_genomic.gff.gz'
 rows=[]
 with gzip.open(p,'rt',errors='replace') as fh:
  for line in fh:
   if line.startswith('#'): continue
   f=line.rstrip('\n').split('\t')
   if len(f)<9 or f[2] not in {'CDS','gene'}: continue
   attrs={k:v for k,v in (x.split('=',1) for x in f[8].split(';') if '=' in x)}
   rows.append((f[0],int(f[3]),int(f[4]),f[6],attrs))
 return rows
def main():
 for g in SPECIES:
  gff_rows=gff(g); idx={}
  for contig,s,e,strand,attrs in gff_rows:
   key=(contig,s,e,strand)
   idx.setdefault(key,attrs)
  p=ROOT/'data'/'regulation'/g/'genes.tsv'
  rows=list(csv.DictReader(p.open(),delimiter='\t')); n=0; ec=0
  for r in rows:
   key=(r['contig'],int(r['start']),int(r['end']),r['strand'])
   a=idx.get(key)
   if not a: continue
   name=a.get('gene') or a.get('Name')
   loc=a.get('locus_tag') or a.get('ID')
   prod=a.get('product')
   ecv=a.get('EC_number') or a.get('ec_number') or ''
   if name: r['gene_name']=name; n+=1
   if loc: r['locus_tag']=loc
   if prod: r['product']=prod
   if ecv: r['ec']=ecv.replace('EC:','').strip(); ec+=1
  fields=list(rows[0].keys())
  with p.open('w',newline='') as fh:
   w=csv.DictWriter(fh,fieldnames=fields,delimiter='\t'); w.writeheader(); w.writerows(rows)
  # operon_genes names
  op=p.parent/'operon_genes.tsv'
  if op.exists():
   orows=list(csv.DictReader(op.open(),delimiter='\t'))
   by={r['gene_id']:r for r in rows}
   for o in orows:
    x=by.get(o.get('gene_id'))
    if x:
     if x.get('gene_name'): o['gene_name']=x['gene_name']
     if x.get('locus_tag'): o['locus_tag']=x['locus_tag']
   with op.open('w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=list(orows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(orows)
  print(g,'genes',len(rows),'named',n,'ec',ec)
if __name__=='__main__': main()
