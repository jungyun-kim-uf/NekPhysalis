#!/usr/bin/env python3
"""Fixed-history local response to a coefficient-dependent co-located pressure cage.
This is not a global simulation or a candidate time integration. No BF data enters the solve.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag,cho_factor,cho_solve
import Stage10A as a
import Stage10E as e
import Stage10G as g
def run(d,cap,bf,out):
    P=a.Patch(); N=P.assemble("native",9); n=P.n
    _,_,_,mask,pc,q,w,D,Gt,audit=e.audit_source(d,P,N)
    fixed,ip,iv=e.fixed_indices(P,mask)
    data=g.read_capture(cap,P,N,D,Gt)
    rows=np.vstack([np.loadtxt(x,ndmin=2) for x in cap.glob("tg_vector_rank*.dat") if x.stat().st_size])
    rad=np.hypot(*P.xy.T)
    new=(~mask[:,0])&(~P.inside)&(~P.outer)&(~fixed[:,2])
    assert new.sum()>0
    assert np.min(rad[new])>=1-1e-10 and np.max(rad[new])<1.14
    K=N["K"];G=np.vstack([N["Gz"],N["Gr"]]);m=np.diag(N["M"])
    H=block_diag(1.5*a.A/a.DT*N["M"]+a.NU/a.A*N["K"],
                 1.5*a.A/a.DT*N["M"]+a.NU/a.A*(N["K"]+N["R"]))
    solveH=cho_factor(H[np.ix_(iv,iv)])
    report={"scope":__doc__,"new_patch_pressure_nodes":int(new.sum()),
            "new_radius_min":float(rad[new].min()),"new_radius_max":float(rad[new].max()),
            "native_audit":audit,"samples":{}}
    for st,act in data.items():
        base=act["base"];c=act["coeff"]
        def metrics(y):
            return e.full_metrics(P,N,D,Gt,ip,y,c,q,w,
              tuple(np.load(bf)[k] for k in ("mu","w","wall")) if st==20000 else None)
        # All comparisons use original pressure test rows, including newly fixed rows.
        pp0=base[:,2]; vel=e.flat(base[:,:2])
        pA=a.exact(P.xy[pc,0],P.xy[pc,1],c)[0][:,2]
        shift=np.average(pp0[pc]-pA,weights=m[pc])
        ans={"baseline":metrics(base),"native_replay":act["audit"]}
        rr=rows[rows[:,0]==st]; dist,idx=P.tree.query(rr[:,5:7]/a.A)
        acc=np.zeros((n,2)); counts=np.zeros(n)
        np.add.at(acc,idx,rr[:,34:36]);np.add.at(counts,idx,1)
        acc/=counts[:,None]
        rhs_native=a.A*(Gt@e.flat(acc))
        replay=e.rel(rhs_native[ip],act["native_rhs"][ip])
        assert replay<1e-3,replay
        for label,add,release in [("native_replay",np.zeros(n,bool),np.zeros(n,bool)),("colocated",new,np.zeros(n,bool)),("relocated",new,pc&~P.outer)]:
            pp=pp0.copy(); free=np.flatnonzero((~fixed[:,2]|release)&~add)
            if np.any(add):pp[add]=a.exact(P.xy[add,0],P.xy[add,1],c)[0][:,2]+shift
            rhs=act["native_rhs"]
            # incremental solve about actual field to avoid contaminating comparison by native replay tolerance
            res=-K@(pp-pp0)
            res[release]+=(rhs_native-K@pp0)[release]
            pp[free]+=cho_solve(cho_factor(K[np.ix_(free,free)]),res[free])
            du=np.zeros(2*n);du[iv]=cho_solve(solveH,(-G@(pp-pp0))[iv])
            y=e.unflat(np.r_[vel+du,pp],n)
            ans[label]={"metrics":metrics(y),"max_dp":e.mx(pp-pp0),"max_du":e.mx(du),
                        "removed_rows":int(add.sum()),"remaining_pressure_rows":len(free),
                        "released_rows":int(release.sum()),"unmasked_rhs_replay":replay, "pressure_increment_free_residual":e.mx((K@(pp-pp0)-np.where(release,rhs_native-K@pp0,0))[free]),
                        "momentum_increment_free_residual":e.mx((H@du+G@(pp-pp0))[iv]),
                        "pressure_reaction_on_removed_rows_l2":e.norm((K@(pp-pp0))[add])}
        report["samples"][str(st)]=ans
    e.dump(out,report)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("d","capture","bf","out"):p.add_argument("--"+name,type=Path,required=True)
    x=p.parse_args();run(x.d,x.capture,x.bf,x.out)
