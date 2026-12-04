#!/usr/bin/env python3
"""Pipeline de evidencia para las 5 especies del corpus."""
from __future__ import annotations
import json, os, sys, time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from modules import get
from modules.base import RunContext
SPECIES=['subtilis','saureus','mtb_h37rv','vcholerae','cdifficile']
PIPELINE=['sigma_general','de_novo_tfbs','motif_tf_assignment','metabolic_edges',
          'effector_orthology','effector_context','effector_consensus',
          'transport_inference','regulatory_network','regulatory_cycles']
def main():
 os.nice(19); out=ROOT/'results'/'five_species'; out.mkdir(parents=True,exist_ok=True)
 log=out/'batch_log.jsonl'
 for g in SPECIES:
  for mid in PIPELINE:
   m=get(mid); cfg={'use_fimo':False} if mid=='sigma_general' else {}
   ctx=RunContext(data_root=ROOT/'data',out_root=out,config=m.config(cfg))
   t=time.time()
   try: r=m.run(ctx,g); rec={'genome':g,'module':mid,'ok':r.ok,'error':r.error or '', 'metrics':r.metrics}
   except Exception as exc: rec={'genome':g,'module':mid,'ok':False,'error':str(exc),'metrics':{}}
   rec['elapsed_s']=round(time.time()-t,1)
   with log.open('a',encoding='utf-8') as fh: fh.write(json.dumps(rec,ensure_ascii=False)+'\n')
   print(json.dumps(rec,ensure_ascii=False),flush=True)
if __name__=='__main__': main()
