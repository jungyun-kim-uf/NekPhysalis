#!/usr/bin/env python3
"""Independent local one-step response with same-run 10J vector capture.
Artificial outer values fixed; native assembled acceleration on patch edge
is read from capture. M4 solves a provisional Helmholtz velocity with fixed patch edge;
its Schur uses the artificial patch free velocity rows, not the global counterpart. No new CFD and no feedback/history update.
"""
import argparse
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag,cho_factor,cho_solve
import Stage10A as a
import Stage10E as e
import Stage10G as g
import Stage10B as tb
import operators_M as op
def run(d,cap,bf,out,order,ghost):
    P,bs=op.make(order);op.reference_matrices(P,bs,ghost);N,C=op.assemble(P,bs);n=P.n
    _,_,_,mask,cage,q,w,Dn,GT,verification=e.audit_source(d,P,N)
    fixed,ip,iv=e.fixed_indices(P,mask)
    data=g.read_capture(cap,P,N,Dn,GT)
    raw=np.vstack([np.loadtxt(f,ndmin=2) for f in sorted(cap.glob("tb_rows_rank*.dat")) if f.stat().st_size])
    vec=np.vstack([np.loadtxt(f,ndmin=2) for f in sorted(cap.glob("tg_vector_rank*.dat")) if f.stat().st_size])
    m=np.diag(N["M"]);mass=np.tile(m,2)
    Kn=N["K"];Kf=C["K"];Gn=np.vstack([N["Gz"],N["Gr"]]);Gf=np.vstack([C["Gz"],C["Gr"]])
    Hn=block_diag(1.5*a.A/a.DT*N["M"]+a.NU/a.A*N["K"],
                  1.5*a.A/a.DT*N["M"]+a.NU/a.A*(N["K"]+N["R"]))
    Hf=block_diag(1.5*a.A/a.DT*N["M"]+a.NU/a.A*C["K"],
                  1.5*a.A/a.DT*N["M"]+a.NU/a.A*(C["K"]+C["R"]))
    # Real velocity masks, not artificial patch boundary, for local S action.
    # Outer velocity rows have incomplete assembled G; M4 is only a local estimate.
    free=mask[:,:2].T.ravel().copy();free[n:][P.axis]=False
    localfree=np.zeros(2*n,bool);localfree[iv]=True
    S=Gf.T@((localfree/mass)[:,None]*Gf)
    Ks=op.THETA*Kf+(1-op.THETA)*S
    report={"scope":__doc__,"quadrature":order,"CFD_steps":0,
            "native_audit":verification,"operator_tests":op.preflight(P,bs,fixed),"samples":{}}
    def solve(A,b,xx,idx):
        y=xx.copy();delta=cho_solve(cho_factor(A[np.ix_(idx,idx)]),(b-A@y)[idx])
        y[idx]+=delta;return y
    for st,act in data.items():
        u,_=tb.local_rows(P,raw[raw[:,0]==st]);base=act["base"];coef=act["coeff"]
        pred=np.c_[u[:,6:8],u[:,5]];pred[:,:2]=np.where(fixed[:,:2],base[:,:2],pred[:,:2])
        pred[P.outer,:2]=u[P.outer,6:8]
        xx=vec[vec[:,0]==st]
        dist,ids=P.tree.query(xx[:,5:7]/a.A);a.req(dist.max()<1e-9,"capture node locations")
        acc=np.zeros((n,2));cnt=np.zeros(n);np.add.at(acc,ids,xx[:,34:36]);np.add.at(cnt,ids,1)
        acc/=cnt[:,None]
        # Actual current cage/boundary velocity in prepressure data.
        # tb rows fields: see Stage10B.local_rows; final values at fixed nodes
        # equal prepressure cage velocities for this stationary case.
        av=e.flat(acc);vel=e.flat(base[:,:2])
        dvis=np.zeros((n,2));flux=np.zeros((n,2))
        for b in bs:
            ii=b["el"]["ids"];c=coef
            ff=(b["flux"]@c).reshape(2,81).T
            dv=np.column_stack([b["dK"]@pred[ii,0],(b["dK"]+b["dR"])@pred[ii,1]])*a.NU/a.A+ff
            np.add.at(dvis,ii,dv);np.add.at(flux,ii,ff)
        acc3=av-e.flat(dvis)/(a.A*mass)
        metrics=lambda y:e.full_metrics(P,N,Dn,GT,ip,y,coef,q,w,
                     tuple(np.load(bf)[k] for k in ("mu","w","wall")) if st==20000 else None)
        sample={"baseline":metrics(base),"native_replay":act["audit"],"modes":{}}
        for mode,name in enumerate(op.ALL_MODES):
            KK=Kn if mode==0 else Ks if mode>=4 else Kf
            HH=Hf if mode==3 else Hn
            GG=Gn if mode<2 else Gf
            rhs=act["native_rhs"].copy()
            if mode:
                rhs+=a.A*(Gf.T@(acc3 if mode==3 else av)-Gn.T@av)
            FF=act["native_force"].copy()
            if mode==3:FF-=e.flat(flux)
            if mode>=4:
                lift=pred[:,2].copy();lift[P.outer]=base[P.outer,2]
                ustar=solve(Hn,FF-Gf@lift,vel,iv)
                # Interior test rows vanish at patch outer boundary.
                # Analytical zero sphere flux is a weak target, not a trace constraint.
                inc_rhs=1.5*a.A/a.DT*(Gf.T@ustar)
                if mode==5:
                    ref=np.zeros(n)
                    for b in bs:
                        np.add.at(ref,b["el"]["ids"],b["ref"]@coef)
                    inc_rhs-=1.5*a.A/a.DT*ref
                pp=lift+solve(KK,inc_rhs,np.zeros(n),ip)
                rhs=inc_rhs+KK@lift
            else:
                pp=solve(KK,rhs,base[:,2],ip)
            uu=solve(HH,FF-GG@pp,vel,iv)
            trial=e.unflat(np.r_[uu,pp],n)
            sample["modes"][name]={"metrics":metrics(trial),
                "max_delta_pressure_Pa":float(np.max(abs(pp-base[:,2]))),
                "max_delta_velocity_m_s":float(np.max(abs(uu-vel))),
                "pressure_relative_residual":e.norm((KK@pp-rhs)[ip])/max(e.norm(rhs[ip]),1e-30),
                "momentum_relative_residual":e.norm((HH@uu+GG@pp-FF)[iv])/max(e.norm(FF[iv]),1e-30)}
        report["samples"][str(st)]=sample
    a.dump(out,report)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("d","capture","bf","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--order",type=int,default=48)
    p.add_argument("--baseline-usr",type=Path,required=True)
    x=p.parse_args();import NekPhysalis_stage9V_verify_32 as v
    run(x.d,x.capture,x.bf,x.out,x.order,v.parse_map(x.baseline_usr.read_text(),8))
