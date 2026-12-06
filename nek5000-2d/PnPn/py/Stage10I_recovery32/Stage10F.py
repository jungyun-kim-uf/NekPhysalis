#!/usr/bin/env python3
"""Stage10F: frozen actual-RHS analytical defect response. NOT a CFD solver.
All forcing is derived from analytical Lamb modes, never from BF.
Native PLAN4 pressure source and momentum increment share the same force.
Outer patch fixed; convection, curlcurl, history and ORTHO response frozen.
"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]="1"
import argparse, json
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag, cho_factor, cho_solve
import Stage10E as e
import Stage10C as tc
import Stage10B as tb
import Stage10A as a
CASES=("CONTROL","CUT_DEFECT","FULL_DEFECT","CUT_E5")
def run(args):
    P=a.Patch(); n=P.n; N=P.assemble("native",9)
    raw,hist,qw=tc.load_inputs(args.b); q,w=qw.T
    fields,coeff,actual,mask,cage,qd,wd,D,GT,audit=e.audit_source(args.d,P,N)
    e.req(np.max(abs(qw-np.c_[qd,wd]))<1e-12,"quadrature mismatch")
    B=np.column_stack([e.flat(f) for f in fields[:10]])/100
    fixed,p,v=e.fixed_indices(P,mask)
    mass=np.diag(N["M"])
    K=N["K"]; G=np.vstack([N["Gz"],N["Gr"]])
    Hs=block_diag(a.NU/a.A*K,a.NU/a.A*(K+N["R"]))
    H=Hs+block_diag(1.5*a.A/a.DT*N["M"],1.5*a.A/a.DT*N["M"])
    X=e.extraction_matrix(P,q,w)
    C=P.assemble("fluid",args.order)
    Hc=block_diag(a.NU/a.A*C["K"],a.NU/a.A*(C["K"]+C["R"]))
    Gc=np.vstack([C["Gz"],C["Gr"]])
    Z=B.copy()
    if args.case=="CUT_E5":
        with np.load(Path(__file__).with_name("E5_map.npz")) as m:
            e.req(np.max(abs(m["xy"]-P.xy))<1e-12,"E5 geometry")
            Z=m["target_map"].copy()
        # candidate map units verified against stored delta map
        with np.load(Path(__file__).with_name("E5_map.npz")) as m:
            e.req(e.rel(Z,B+m["delta_target"])<1e-9,"E5 units")
    F=np.zeros((2*n,10))
    for i in range(10):
        c=np.eye(10)[i]
        if args.case in ("CUT_DEFECT","CUT_E5"):
            flux=P.exact_flux(c,max(96,2*args.order))
            F[:,i]=Hc@Z[:2*n,i]+Gc@Z[2*n:,i]-a.NU/a.A*e.flat(flux[:,:2])
        elif args.case=="FULL_DEFECT":
            # Independent analytic regular-extension volume forcing, not A_h x.
            force=P.forced(c,"solid",args.order)
            F[:,i]=Hs@Z[:2*n,i]+G@Z[2*n:,i]-e.flat(force[:,:2])
    # No forcing outside patch; all velocity rows including constrained rows
    # enter pressure CDTP, as in PLAN4. No physical wall trace constraint.
    F[np.r_[P.outer,P.outer]]=0
    F[n+np.flatnonzero(P.axis)]=0  # axisymmetric radial acceleration parity
    Jp=GT@(F/np.r_[mass,mass][:,None])
    e.req(e.mx(F[n+np.flatnonzero(P.axis)])==0,"radial axis forcing")
    kp=cho_factor(K[np.ix_(p,p)]); hv=cho_factor(H[np.ix_(v,v)])
    pf=fixed[:,2]; vf=np.r_[fixed[:,0],fixed[:,1]]
    def response(T,force,prhs):
        T=np.asarray(T); pp=np.zeros_like(T[2*n:]); uu=np.zeros_like(T[:2*n])
        pp[pf]=T[2*n:][pf]; uu[vf]=T[:2*n][vf]
        pp[p]=cho_solve(kp,prhs[p]-K[p]@pp)
        uu[v]=cho_solve(hv,force[v]-G[v]@pp-H[v]@uu)
        return np.concatenate([uu,pp],axis=0)
    # coefficient lift derivative; frozen outer and pressure cage mean.
    lift=Z.copy()
    lift[np.r_[P.outer,P.outer,P.outer]]=0
    lift[2*n:][P.inside]-=np.average(lift[2*n:][cage],axis=0,weights=mass[cage])
    Y=response(lift,F,Jp)
    J=X@Y
    eye=np.eye(10); beta=.01
    report={"scope":__doc__,"case":args.case,"order":args.order,
            "native_audit":audit,"steps":0,"threads_requested":args.threads,"frozen_feedback_radius":float(max(abs(np.linalg.eigvals((1-beta)*eye+beta*J)))),
            "frozen_equilibrium_condition":float(np.linalg.cond(eye-J)),"samples":{}}
    args.out.mkdir(parents=True,exist_ok=False)
    for step in (20000,40000):
        rr=raw[raw[:,0]==step]; u,_=tb.local_rows(P,rr)
        base=np.c_[u[:,12:14],u[:,11]]
        with np.load(args.b/f"reference_10A_mature_{step}.npz") as m:
            c=m["coeff"]; ref=m["field"]
        e.req(e.mx(base[:,:2]-ref[:,:2])<1e-8,"reference mismatch")
        e.req(np.array_equal(fixed,np.c_[~(u[:,3]>.5)|P.outer,~(u[:,4]>.5)|P.outer|P.axis,~(u[:,2]>.5)|P.outer]),"actual masks")
        src=(u[:,28]-u[:,14])/a.A
        replay=src-K@base[:,2]
        e.req(e.norm(replay[p])/max(e.norm(src[p]),1e-30)<1e-3,"actual RHS replay")
        bf=None
        if step==20000:
            with np.load(args.b/"bf_reference_t0p4.npz") as f: bf=tuple(f[k] for k in ("mu","w","wall"))
        t=(Z-B)@c
        t[np.r_[P.outer,P.outer,P.outer]]=0
        t[2*n:][P.inside]-=np.average(t[2*n:][cage],weights=mass[cage])
        force=F@c; prhs=Jp@c+replay
        dx=response(t,force,prhs)
        trial=e.flat(base)+dx
        def metrics(z,co): return e.full_metrics(P,N,D,GT,p,e.unflat(z,n),co,q,w,bf)
        vals={"baseline":metrics(e.flat(base),c),"trial":metrics(trial,c)}
        dc=np.linalg.solve(eye-J,X@trial-c)
        eq=trial+Y@dc
        vals["frozen_equilibrium"]=metrics(eq,c+dc)
        keys=("Un_RMS","Ut_RMS","max_Un","max_Ut","wall_compat_0_12_Pa_m","physical_div_RMS_s_inv","physical_cut_div_RMS_s_inv","OPDIV_RMS_s_inv","CDTP_RMS_s_inv")
        gate={key:bool(vals["frozen_equilibrium"][key]<=vals["baseline"][key]*(1+1e-6)) for key in keys}
        if bf is not None:
            for key in ("pressure_relative","traction_relative"):
                gate["BF_"+key]=bool(vals["frozen_equilibrium"]["BF_wall_metrics"][key]<=vals["baseline"]["BF_wall_metrics"][key]*(1+1e-6))
        report["samples"][str(step)]={"metrics":vals,
            "screen_no_regression":gate,"screen_pass":all(gate.values()),
            "actual_rhs_replay_relative":e.norm(replay[p])/max(e.norm(src[p]),1e-30),
            "pressure_increment_residual":e.norm((K@dx[2*n:]-prhs)[p]),
            "momentum_increment_residual":e.norm((H@dx[:2*n]+G@dx[2*n:]-force)[v]),
            "force_norm":e.norm(force),"coefficient_update_relative":e.norm(dc)/max(e.norm(c),1e-30),
            "equilibrium_extraction_relative":e.rel(X@eq,c+dc)}
        np.savez_compressed(args.out/f"fields_{step}.npz",xy=P.xy,base=base,trial=e.unflat(trial,n),equilibrium=e.unflat(eq,n),coeff=c,coeff_equilibrium=c+dc,force=force,pressure_rhs_increment=prhs)
    report["all_mature_screens_pass"]=all(x["screen_pass"] for x in report["samples"].values())
    (args.out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(args.case,"COMPLETE; 0 CFD steps",flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--b",type=Path,required=True);ap.add_argument("--d",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True);ap.add_argument("--case",choices=CASES,required=True)
    ap.add_argument("--order",type=int,default=48)
    ap.add_argument("--threads",type=int,default=1)
    args=ap.parse_args()
    e.req(args.threads>=1,"threads must be positive")
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=args.threads):
        run(args)
