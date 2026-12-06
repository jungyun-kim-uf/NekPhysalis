#!/usr/bin/env python3
"""Validate ALL short/full capture samples. Does not modify fields."""
import argparse
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
import Stage10G as g
import Stage10A as a
import Stage10C as tc
import Stage10E as e
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--capture",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--threads",type=int,default=32)
    x=p.parse_args()
    if x.out.exists():raise FileExistsError(x.out)
    with threadpool_limits(limits=x.threads):
        P=a.Patch();N=P.assemble("native",9)
        Dn=tc.div_matrix(P,"native",9)
        GT=np.hstack([N["Gz"].T,N["Gr"].T])
        rows=g.read_capture(x.capture,P,N,Dn,GT,audit_all=True)
        e.dump(x.out,{"scope":__doc__,"samples":{str(k):v["audit"] for k,v in rows.items()},"threads":x.threads})
    print("CAPTURE AUDIT PASS",len(rows))
