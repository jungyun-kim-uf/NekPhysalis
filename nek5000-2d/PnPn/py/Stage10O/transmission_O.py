#!/usr/bin/env python3
"""O2a: frozen target representation vs actual 9R field. Not a manufactured CFD solve."""
import argparse,json
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
import NekPhysalis_stage9Q_parallel_improvements as sq
from threadpoolctl import threadpool_limits
sp.ACTIVE_HN=5

def main(x):
    src,manifest,bf,com=v.verify_base(x.baseline)
    with np.load(src/"sp_ghost_map.npz") as f:
        z,r,E,G=[f[k] for k in ("z","r","E","G")]
    Z,R=np.meshgrid(z,r,indexing="ij");zz,rr=Z.ravel(),R.ravel()
    mu,w=sp.gauss_wall();rad=np.sqrt(1-mu*mu)
    B,DZ,DR=sq.matrices(z,r,mu,rad)
    Bp=np.asarray(B)
    s0=v.read_s0(src)
    x.out.mkdir(parents=True,exist_ok=False)
    report={"scope":__doc__,"CFD_steps":0,"samples":{}}
    for step in (20000,40000):
        c=com[step];f=sp.Field(src/f"set0.f{step//10000:05d}")
        U=(E+G)@c;P=v.core_pressure(zz,rr,c,s0)
        uv=B@U;dz=DZ@U/sp.A;dr=DR@U/sp.A
        target=np.c_[uv,Bp@P,dz[:,0],dr[:,0],dz[:,1],dr[:,1]]
        actual=f.wall(mu)
        tv,_=sp.wall_values(target,mu,w);av,_=sp.wall_values(actual,mu,w)
        L,_=sp.lamb_wall(mu,c,w)
        truth=np.c_[np.zeros((len(mu),2)),L]
        T=tv[:,:5]-truth; S=av[:,:5]-tv[:,:5]; A=av[:,:5]-truth
        def met(a):return dict(zip(("Un","Ut","p","shear","normal_traction"),[sp.wrms(a[:,i],w) for i in range(5)]))
        report["samples"][str(step)]={"target_minus_Lamb":met(T),"actual_minus_target":met(S),"actual_minus_Lamb":met(A),
             "closure_max":float(np.max(abs(T+S-A))),"target_div_RMS":sp.wrms(tv[:,5],w),"actual_div_RMS":sp.wrms(av[:,5],w),
             "warning":"target uses analytical values at ALL exterior patch nodes, including free nodes. Not the actual imposed boundary and not a causal PDE-error decomposition."}
        np.savez(x.out/f"wall_{step}.npz",mu=mu,w=w,target=tv,actual=av,Lamb=truth)
    (x.out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(report,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--baseline",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    with threadpool_limits(limits=32):main(p.parse_args())
