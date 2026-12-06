#!/usr/bin/env python3
"""Check measured central differences against a supplied discrete Jacobian.
Input arrays: eps (L,), directions (K,N), plus/minus (L,K,M),
J (M,N), base (M,), row_scale (M,). No solver calls or inferred RHS.
"""
import argparse,json
from pathlib import Path
import numpy as np
def audit(eps,directions,plus,minus,J,base,row_scale):
    if np.any(eps<=0) or np.any(row_scale<=0): raise ValueError("positive eps/scale required")
    pred=(directions@J.T)/row_scale
    fd=(plus-minus)/(2*eps[:,None,None])/row_scale
    even=(plus+minus-2*base)/row_scale
    err=np.linalg.norm(fd-pred,axis=-1)/np.maximum(np.linalg.norm(pred,axis=-1),1e-30)
    return dict(eps=eps.tolist(),relative_error=err.tolist(),even_defect=np.linalg.norm(even,axis=-1).tolist(),
      best_error_per_direction=err.min(axis=0).tolist(),gate=bool(np.all(err.min(axis=0)<1e-5)))
def main():
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    with np.load(a.input,allow_pickle=False) as z:
        r=audit(**{k:z[k] for k in ('eps','directions','plus','minus','J','base','row_scale')})
    with a.output.open('x') as f:json.dump(r,f,indent=2,allow_nan=False)
if __name__=='__main__':main()
