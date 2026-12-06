#!/usr/bin/env python3
"""Audit three actual CFD trajectories. Pulse is one directional sensitivity, not full Jacobian."""
import argparse,json
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
from threadpoolctl import threadpool_limits
sp.ACTIVE_HN=5
def main(x):
    cfg=json.loads((x.root/"QH_PAIR.json").read_text()); hs={};metrics={};final={}
    for name in ("O3_CONTROL","O3_PLUS","O3_MINUS"):
        d=x.root/name;c=cfg[name];steps=c["steps"];pulse=c["pulse_step"]
        sp.req((d/"QH_COMPLETE").read_text().strip()==f"{steps} 32",name+" incomplete")
        h,raw,com,last,_=sp.coefficient_history(d)
        sp.req(last==steps,name+" history coverage")
        pred=.99*np.vstack([np.zeros((1,10)),com[:-1]])+.01*raw
        pred[pulse]*=1+c["pulse_relative"]
        rec=np.max(np.linalg.norm(com-pred,axis=1)/np.maximum(1,np.linalg.norm(com,axis=1)))
        sp.req(rec<1e-10,name+" pulse-adjusted recurrence")
        files=[sp.Field(f) for f in sorted(d.glob("set0.f[0-9]*"))]
        ff=[f for f in files if f.step==steps]
        sp.req(len(ff)==1,name+" final checkpoint")
        f=ff[0];m,w=sp.gauss_wall();v,_=sp.wall_values(f.wall(m),m,w)
        L,_=sp.lamb_wall(m,com[-1],w)
        metrics[name]=sp.wall_metrics(v,L,m,w);metrics[name]["pulse_adjusted_recurrence"]=float(rec)
        hs[name]=(raw,com);final[name]=v
    rc,cc=hs["O3_CONTROL"];rp,cp=hs["O3_PLUS"];rm,cm=hs["O3_MINUS"]
    for arr in (cp,cm):
        sp.req(np.max(abs(arr[:pulse]-cc[:pulse]))<1e-8,"pre-pulse trajectory mismatch")
    dc=(cp-cm)/2e-4;dr=(rp-rm)/2e-4
    den=np.linalg.norm(dc[pulse]);sp.req(den>0,"zero pulse")
    nonlin=np.linalg.norm(cp+cm-2*cc,axis=1)/np.maximum(np.linalg.norm(cp-cm,axis=1),1e-30)
    out={"scope":__doc__,"pulse_step":pulse,"final_step":steps,"metrics":metrics,
         "directional_committed_gain":{str(k):float(np.linalg.norm(dc[k])/den) for k in (pulse,pulse+1,min(pulse+10,steps),min(pulse+100,steps),steps)},
         "max_even_to_odd_ratio_after_pulse":float(max(nonlin[pulse:])),
         "final_surface_directional_RMS": [sp.wrms(((final["O3_PLUS"]-final["O3_MINUS"])/2e-4)[:,k],w) for k in range(5)]}
    x.out.mkdir(parents=True,exist_ok=False)
    np.savez(x.out/"directional_response.npz",steps=np.arange(steps+1),committed_derivative=dc,raw_derivative=dr,even_to_odd=nonlin)
    (x.out/"report.json").write_text(json.dumps(out,indent=2,allow_nan=False))
    print(json.dumps(out,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    with threadpool_limits(limits=32):main(p.parse_args())
