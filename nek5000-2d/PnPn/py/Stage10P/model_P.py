#!/usr/bin/env python3
"""Independent BF-model diagnostic at the new geometry-admissible q/a=1.06.
Reuses the exact O1 field reader and Original Physalis scalar-product formulas.
BF data never enter CFD case generation, coefficient targets, or forcing.
"""
import argparse,json
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9R_combined_32 as sr
from model_O import rule,extract,errors,wall_errors
from prepare_P import test_rule
BF_SHA="0d061ca9bbdabc68fb7872b6bf447dfd14a84925c0e85a9e5469e4be942b53f6"
def main(args):
    q=1.06
    sp.req(sp.sha(args.bf)==BF_SHA,"BF binary does not match verified O1 reference")
    f=sp.Field(args.bf)
    sp.req(f.n==25 and abs(f.time-.4)<1e-8 and not f.affine,
           "expected curved BF P24 t=0.4 XUP")
    m,w=sp.gauss_wall();wall,geometry=f.bf_wall(m)
    vals,_=sp.wall_values(wall,m,w);ref=vals[:,2:5]
    sp.req(max(sp.wrms(vals[:,0],w),sp.wrms(vals[:,1],w))<1e-6,"BF wall sanity")
    sr.validate_bf(args.reference)
    with np.load(args.reference,allow_pickle=False) as b:
        mask=b["grid"][:,3]==1
        near=b["grid"][mask].copy(); nearv=b["data"][mask,:3].copy()
        old,_=sp.wall_values(b["wall"],b["mu"],b["w"])
        sp.req(np.max(abs(vals[:,2:5]-old[:,2:5]))<2e-5,
               "BF wall differs from archived reference")
    args.out.mkdir(parents=True,exist_ok=False)
    report={"scope":__doc__,"CFD_steps":0,"q_over_a":q,"BF_time":f.time,
            "BF_sha256":BF_SHA,"geometry":geometry,"synthetic_recovery":test_rule(q),
            "quadrature":{}}
    prev=None
    for n in (16,32,64):
        x,wq=rule(q,n);xy=q*np.c_[x,np.sqrt(1-x*x)]
        d,valid=f.curved_sample(xy)
        sp.req(valid.all(),"BF shell sampling incomplete")
        c=extract(q,x,wq,d)
        L,_=sp.lamb_wall(m,c,w)
        row={"coeff":c.tolist(),"wall":wall_errors(ref,L,w),
             "near_wall":errors(nearv,sp.lamb(near[:,0],near[:,1],c,True),near[:,2]),
             "shell":errors(d[:,:3],sp.lamb(*xy.T,c,True),wq),
             "matrix_condition_by_mode":[float(np.linalg.cond(sp.extraction_matrix(k,q))) for k in range(1,6)],
             "coefficient_change_from_previous_Q":None if prev is None else float(np.linalg.norm(c-prev)/np.linalg.norm(c))}
        report["quadrature"][str(n)]=row
        np.savez(args.out/f"shell_1.06_Q{n}.npz",xy=xy,mu=x,w=wq,BF=d,coeff=c)
        (args.out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
        prev=c
    print(json.dumps(report,indent=2),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--bf",required=True,type=Path)
    p.add_argument("--reference",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    with threadpool_limits(limits=32):main(p.parse_args())
