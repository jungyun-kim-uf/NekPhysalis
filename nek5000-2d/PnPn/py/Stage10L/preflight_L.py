#!/usr/bin/env python3
"""Recorded mature predictor and forcing: local native inverse response.
No new CFD, no change of reference, no coefficient evolution or ORTHO update."""
import argparse
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag,cho_factor,cho_solve
import Stage10A as a
import Stage10E as e
import Stage10G as g
import Stage10B as tb
import operators_L as ol
def run(d,cap,bf,out,order):
    P,blocks=ol.make(order);N=P.assemble("native",9);n=P.n
    fields,_,_,mask,cage,q,w,Dn,GT,audit=e.audit_source(d,P,N)
    fixed,ip,iv=e.fixed_indices(P,mask)
    data=g.read_capture(cap,P,N,Dn,GT)
    raw=np.vstack([np.loadtxt(f,ndmin=2) for f in sorted(cap.glob("tb_rows_rank*.dat")) if f.stat().st_size])
    vec=np.vstack([np.loadtxt(f,ndmin=2) for f in sorted(cap.glob("tg_vector_rank*.dat")) if f.stat().st_size])
    mass=np.diag(N["M"]);K=N["K"];G=np.vstack([N["Gz"],N["Gr"]])
    alpha=1.5*a.A/a.DT
    H=block_diag(alpha*N["M"]+a.NU/a.A*K,alpha*N["M"]+a.NU/a.A*(K+N["R"]))
    kp=cho_factor(K[np.ix_(ip,ip)]);hv=cho_factor(H[np.ix_(iv,iv)])
    report={"scope":__doc__,"quadrature":order,"CFD_steps":0,"weak_tests":ol.preflight(P,blocks),"samples":{}}
    for st,act in data.items():
        u,_=tb.local_rows(P,raw[raw[:,0]==st]);pred=np.c_[u[:,6:8],u[:,5]]
        base=act["base"];c=act["coeff"]
        pred[:,:2]=np.where(fixed[:,:2],base[:,:2],pred[:,:2])
        # Outer patch is artificial: captured predictor is needed there.
        pred[P.outer,:2]=u[P.outer,6:8]
        ex=a.exact(*P.xy[cage].T,c)[0][:,2]
        gauge=np.average(pred[cage,2]-ex,weights=mass[cage])
        gaugeerr=e.mx(pred[cage,2]-ex-gauge)
        a.req(gaugeerr<1e-8,"cage pressure gauge mismatch")
        metrics=lambda yy:e.full_metrics(P,N,Dn,GT,ip,yy,c,q,w,
                      tuple(np.load(bf)[k] for k in ("mu","w","wall")) if st==20000 else None)
        sample={"native_replay":act["audit"],"gauge_reconstruction_max":gaugeerr,"baseline":metrics(base),"modes":{}}
        for mode in range(1,5):
            load=np.zeros((n,2));maxkick=0.;matrix_mass_err=0.
            for b in blocks:
                el=b["el"];ids=el["ids"];S,M,C,gg=ol.matrices(b,mode)
                x=vec[(vec[:,0]==st)&(vec[:,1]==b["eid"])]
                dist,ix=P.tree.query(x[:,5:7]/a.A);x=x[np.argsort(ix)]
                a.req(e.mx(dist)<1e-9,"capture geometry")
                matrix_mass_err=max(matrix_mass_err,e.rel(x[:,7]/a.A**3,b["mn"]))
                tem=alpha*pred[ids,:2]-act["forces"][(el["i"],el["j"])]
                df=(S@e.flat(pred[ids])+C@c+gg*gauge).reshape(2,81).T+M@tem
                df=np.where(fixed[ids,:2],0,df)
                np.add.at(load,ids,df)
                maxkick=max(maxkick,e.mx(a.DT/a.A*df/b["mn"][:,None]))
            f=e.flat(load)
            pdelta=np.zeros(n);vdelta=np.zeros(2*n)
            bp=GT@(f/np.tile(mass,2));pdelta[ip]=cho_solve(kp,bp[ip])
            vdelta[iv]=cho_solve(hv,(f-G@pdelta)[iv])
            trial=base+e.unflat(np.r_[vdelta,pdelta],n)
            sample["modes"][ol.MODES[mode]]={"mass_replay_relative":matrix_mass_err,"max_local_dt_force_over_mass_m_s":maxkick,
                "pressure_increment_relative_residual":e.norm((K@pdelta-bp)[ip])/max(e.norm(bp[ip]),1e-30),
                "momentum_increment_relative_residual":e.norm((H@vdelta+G@pdelta-f)[iv])/max(e.norm(f[iv]),1e-30),
                "max_pressure_increment_Pa":e.mx(pdelta),"max_velocity_increment_m_s":e.mx(vdelta),"metrics":metrics(trial)}
        report["samples"][str(st)]=sample
    a.dump(out,report)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("d","capture","bf","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--order",type=int,default=48)
    x=p.parse_args();run(x.d,x.capture,x.bf,x.out,x.order)
