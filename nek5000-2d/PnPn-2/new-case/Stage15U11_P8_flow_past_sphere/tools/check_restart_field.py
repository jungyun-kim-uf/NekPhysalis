#!/usr/bin/env python3
"""Read-only startup field gate, run on rank 0 after collective XUP output."""
import json,sys
from pathlib import Path
import numpy as np
from verify_fields import read_nek
from layout_audit import need
ROOT=Path(__file__).resolve().parent.parent
START=4000
def compare_restart(a,b):
    need(a['step']==b['step']==START and abs(a['time']-b['time'])<1e-10,'restart field header')
    i=np.argsort(a['ids']);j=np.argsort(b['ids']);need(np.array_equal(a['ids'][i],b['ids'][j]),'restart field IDs')
    out={}
    for k in ['x','u','p']:
        x=a[k][i];y=b[k][j];diff=y-x
        out[k]={'rms':float(np.sqrt(np.mean(diff**2))),'max':float(np.max(np.abs(diff))),'relative_rms':float(np.linalg.norm(diff.ravel())/max(np.linalg.norm(x.ravel()),1e-300))}
    need(out['x']['max']<=1e-10 and out['u']['rms']<=1e-8 and (out['p']['rms']<=1e-9 or out['p']['relative_rms']<=1e-6),'U10R restart XUP regression')
    return out

if __name__=='__main__':
    try:
        d=compare_restart(read_nek(ROOT/'tests/u10r_step4000_reference.xup'),read_nek(Path(sys.argv[1])))
        Path('restart_field_gate.json').write_text(json.dumps({'status':'PASS','difference':d},indent=2,allow_nan=False)+'\n')
        print('U11_RESTART_XUP_PASS',flush=True)
    except Exception as e:
        print('FATAL: U11 historical restart field regression: '+str(e),file=sys.stderr,flush=True);sys.exit(2)
