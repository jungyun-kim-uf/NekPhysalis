#!/usr/bin/env python3
import argparse,json
from pathlib import Path
from threadpoolctl import threadpool_limits
import interface_Z as z
p=argparse.ArgumentParser();p.add_argument('--base',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--threads',type=int,default=32)
a=p.parse_args()
with threadpool_limits(limits=a.threads):
    _,_,_,c=z.y.verify.verify_base(a.base)
    r={'radial':z.selftest()}
    print(r,flush=True)
    for mode,cls in [('trace',z.TraceModel),('mortar',z.MortarModel),('traction',z.TractionModel)]:
        r[mode]=z.model_test(cls(32),c[20000]); print(mode,r[mode],flush=True)
    z.dump(a.out,r)
