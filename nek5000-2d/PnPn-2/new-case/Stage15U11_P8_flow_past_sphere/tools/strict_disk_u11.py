#!/usr/bin/env python3
import sys,json
from pathlib import Path
from diagnose_checkpoints import run
if __name__=='__main__':
    gate,old,new,out=map(Path,sys.argv[1:])
    steps=[k+j for k in range(5000,40001,1000) for j in (-2,-1,0)]
    r=run(gate,{'restart':(old,[3998,3999,4000]),'continuation':(new,steps)})
    out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    raise SystemExit(int(any(v['status']!='PASS' for v in r['groups'].values())))
