#!/usr/bin/env python3
"""Read-only same-reference Stage10S audit; also supports completed Stage10R."""
import argparse,json
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
import audit_R as ar
from model_O import rule,extract
import NekPhysalis_stage9P_all_orders as sp

def replay(d,q,raw,steps,qe=16):
    n=6*qe; x,w=rule(q,qe)
    a=np.loadtxt(d/f"ne_samples_qe{qe}.dat",ndmin=2)
    sp.req(a.shape[1]==11 and len(a)%n==0 and np.isfinite(a).all(),"invalid samples")
    ids=[];errs=[]
    for b in a.reshape(-1,n,11):
        k=int(b[0,0])
        sp.req(0<=k<=steps and np.all(b[:,0]==k) and
               np.array_equal(b[:,1],np.arange(1,n+1)) and
               np.max(abs(b[:,3]-x))<1e-12 and np.max(abs(b[:,4]-w))<1e-12,
               "live rule mismatch")
        c=extract(q,b[:,3],b[:,4],b[:,8:11])
        errs.append(float(np.linalg.norm(c-raw[k])/max(np.linalg.norm(raw[k]),1.)))
        ids.append(k)
    sp.req(max(ids)==steps and len(set(ids))==len(ids) and max(errs)<1e-9,"replay mismatch")
    common=set.intersection(*[{int(p.stem.split("_t")[-1]) for p in d.glob(f"sp_quad_QE{k}_t*.dat")} for k in (8,16,32,64)])
    sp.req(bool(common),"missing all common independent quadrature milestones")
    last=max(common);quad={}
    for k in (8,16,32,64):
        a=np.loadtxt(d/f"sp_quad_QE{k}_t{last:06d}.dat",ndmin=2);mx,ww=rule(q,k)
        sp.req(a.shape==(6*k,7) and np.all(a[:,0]==last) and
               np.max(abs(a[:,2]-mx))<1e-12 and np.max(abs(a[:,3]-ww))<1e-12,"independent rule mismatch")
        quad[k]=extract(q,a[:,2],a[:,3],a[:,4:7])
    return {"live_QE_samples":len(ids),"active_QE":qe,"replay_max_relative":max(errs),
            "independent_quadrature_step":last,"final_independent_quadrature_available":last==steps,
            "independent_quadrature_relative_to_QE64":{str(k):float(np.linalg.norm(quad[k]-quad[64])/max(np.linalg.norm(quad[64]),1e-30)) for k in quad}}
orig=ar.audit_one
def audit_one(d,cfg,mu,w,out):
    a=orig(d,cfg,mu,w,out)
    if "stage10s" in cfg:
        log=(d/"qh_runtime.log").read_text(errors="replace")
        a["diagnostic_constraint_scope"]={"velocity_active":cfg["velocity_cage_active"],
             "pressure_active":cfg["pressure_cage_active"],"weak_continuum_load":cfg["weak_continuum_load"],
             "runtime_geometry_only":True}
        a["NEKUSE_coordinate_warning_count"]=log.count("S NEKUSE coordinate discrepancy")
        a["mass_mismatch_count"]=log.count("S FATAL native mass mismatch")
        sp.req(a["mass_mismatch_count"]==0,"native weak-load mass guard failed")
        sp.req(a["coefficient_replay"]["final_independent_quadrature_available"],"S final independent quadrature missing")
        # Presence of histories validates actual selected application paths.
        for active,files in ((cfg["velocity_cage_active"],["sm_velocity_history.dat"]),
          (cfg["pressure_cage_active"],["sm_pressure_history.dat","sm_pressure_cage_history.dat","sm_core_history.dat"])):
            for fn in files:
                sp.req((d/fn).is_file()==active,"unexpected cage history presence: "+fn)
        ar.dump(out/d.name/"report.json",a)
    return a
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    ar.replay=replay;ar.audit_one=audit_one
    with threadpool_limits(limits=32):ar.main(p.parse_args())
