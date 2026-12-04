#!/usr/bin/env python3
"""Compara los 49 lazos documentados con regulatory_cycles detectados."""
from __future__ import annotations
import csv, json
from collections import Counter, defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
CORPUS=ROOT/'docs'/'documented_regulatory_loops.tsv'
SPECIES={
 'escherichia coli k-12':'ecoli_k12','bacillus subtilis':'subtilis',
 'pseudomonas aeruginosa':'paeruginosa','staphylococcus aureus':'saureus',
 'mycobacterium tuberculosis':'mtb_h37rv','vibrio cholerae':'vcholerae',
 'clostridioides difficile':'cdifficile',
}
def cycles_for(g):
 for p in [ROOT/'out'/'regulatory_cycles'/g/'cycles.tsv', ROOT/'results'/'five_species'/'regulatory_cycles'/g/'cycles.tsv']:
  if p.exists():
   return list(csv.DictReader(p.open(),delimiter='\t'))
 return []
def main():
 rows=list(csv.DictReader(CORPUS.open(),delimiter='\t'))
 by=defaultdict(list); results=[]
 for r in rows:
  g=SPECIES.get(r['species'].strip().casefold(),'')
  cyc=cycles_for(g) if g else []
  tf=r['tf'].strip().casefold()
  found=[c for c in cyc if c.get('tf','').strip().casefold()==tf]
  expected=r['closure_status'].startswith('closed')
  results.append({
   'loop_id':r['loop_id'],'species':r['species'],'genome':g,'tf':r['tf'],
   'closure_status':r['closure_status'],'expected_closed':expected,
   'detected':bool(found),'detected_types':';'.join(sorted({c['cycle_type'] for c in found})),
   'detected_ids':';'.join(c['cycle_id'] for c in found),
  })
 out=ROOT/'docs'/'DOCUMENTED_LOOPS_BENCHMARK.md'
 closed=[x for x in results if x['expected_closed']]
 opened=[x for x in results if not x['expected_closed']]
 tp=sum(x['detected'] for x in closed); fn=len(closed)-tp
 fp=sum(x['detected'] for x in opened); tn=len(opened)-fp
 lines=['# Comparación con 49 lazos documentados','',
        '> **Última modificación:** 2026-11-30','',
        '## Resumen','', '```text',
        f'lazos documentados: {len(rows)}',
        f'cerrados esperados: {len(closed)}',
        f'abiertos esperados: {len(opened)}',
        f'cerrados recuperados: {tp}',
        f'cerrados no recuperados: {fn}',
        f'abiertos detectados (no esperados): {fp}',
        f'abiertos no detectados: {tn}',
        '```','',
        'No es F1: solo coincidencia de TF y tipo; no valida nodos ni dirección.','',
        '## Detalle','',
        '| loop | especie | TF | esperado | detectado | tipos |',
        '|---|---|---|---|---|---|']
 for x in results:
  lines.append(f"| `{x['loop_id']}` | {x['species']} | {x['tf']} | "
               f"{x['closure_status']} | {'sí' if x['detected'] else 'no'} | "
               f"{x['detected_types'] or '—'} |")
 out.write_text('\n'.join(lines)+'\n',encoding='utf-8')
 (ROOT/'docs'/'documented_loops_benchmark.tsv').write_text(
  '\n'.join(['\t'.join(results[0].keys())]+['\t'.join(str(v) for v in x.values()) for x in results])+'\n',
  encoding='utf-8')
 print('tp',tp,'fn',fn,'fp',fp,'tn',tn,'report',out)
if __name__=='__main__': main()
