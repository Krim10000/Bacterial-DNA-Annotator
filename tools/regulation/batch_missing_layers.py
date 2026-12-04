#!/usr/bin/env python3
"""Completa tf_candidates/regulon para especies del corpus."""
from __future__ import annotations
import json, os, sys, time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from modules import get
from modules.base import RunContext
SPECIES=['subtilis','saureus','mtb_h37rv','vcholerae','cdifficile']
def main():
 os.nice(19)
 out=ROOT/'results'/'missing_layers'; out.mkdir(parents=True,exist_ok=True)
 log=out/'batch_log.jsonl'
 for g in SPECIES:
  for mid in ('tf_candidates','regulon'):
   m=get(mid); ctx=RunContext(data_root=ROOT/'data',out_root=out,config=m.config({}))
   t=time.time(); r=m.run(ctx,g)
   rec={'genome':g,'module':mid,'ok':r.ok,'error':r.error or '','elapsed_s':round(time.time()-t,1),'metrics':r.metrics}
   with log.open('a',encoding='utf-8') as fh: fh.write(json.dumps(rec,ensure_ascii=False)+'\n')
   print(json.dumps(rec,ensure_ascii=False),flush=True)
if __name__=='__main__': main()
