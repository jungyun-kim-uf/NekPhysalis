#!/usr/bin/env python3
"""Nonlinear steady physical-domain mixed solve, with actual numerical extraction.
Local patch only; no transient PLAN4 or production modification.
"""
import argparse
from pathlib import Path
import numpy as np
from scipy.linalg import solve, block_diag
from threadpoolctl import threadpool_limits
import Stage10G as g
import Stage10E as e
import Stage10A as a
import Stage10B as tb
import Stage10C as tc

CASES=("BASE_PSPG","E5_PSPG","BASE_MIXED","E5_MIXED")
def run(args):
    P=a.Patch(); n=P.n
    N=P.assemble("native",9); C=P.assemble("fluid",args.order)
    fields,_,_,mask,cage,q,w,Dn,GT,audit=e.audit_source(args.d,P,N)
    fixed,ip,iv=e.fixed_indices(P,mask)
    free=np.r_[iv,2*n+ip]; fi=np.flatnonzero(e.flat(fixed))
    X=e.extraction_matrix(P,q,w)
    B=np.column_stack([e.flat(f) for f in fields[:10]])/100
    Z=B.copy()
    if args.case.startswith("E5"):
        with np.load(Path(__file__).with_name("E5_map.npz")) as m:
            e.req(e.mx(m["xy"]-P.xy)<1e-12 and e.rel(m["target_map"],B+m["delta_target"])<1e-9,"E5 map")
            Z=m["target_map"].copy()
    # Steady operator; no fabricated BDF vector. tau from viscous spectral scale.
    old=g.ALPHA; g.ALPHA=0.
    try: H,D,Gs,T,tau,blocks,W=g.local_mats(P,N,C,args.order)
    finally: g.ALPHA=old
    if args.case.endswith("MIXED"): tau=0.; T*=0.
    G=-D.T
    L=np.block([[H,G],[D+T,tau*C["K"]]])
    e.req(e.rel((D+Gs.T)[np.ix_(ip,iv)],W[np.ix_(ip,iv)])<1e-8,"Green identity")
    mass=np.diag(N["M"])
    lift=Z.copy(); lift[np.r_[P.outer,P.outer,P.outer]]=0
    shift=-np.average(lift[2*n:][cage],axis=0,weights=mass[cage])
    lift[2*n:][P.inside]+=shift
    flux0=np.column_stack([np.r_[g.flux(P,np.eye(10)[j],args.order,True),np.zeros(n)] for j in range(10)])
    fluxL=np.column_stack([np.r_[g.flux(P,np.eye(10)[j],args.order,True,shift[j]),np.zeros(n)] for j in range(10)])
    raw,hist,qw=tc.load_inputs(args.b)
    e.req(e.mx(qw-np.c_[q,w])<1e-12,"rule")
    def nonlinear(y, jac=False, exact=None):
        f=np.zeros(3*n); J=np.zeros((3*n,3*n)) if jac else None
        for el,z,r,wt,Bb,DZ,DR,Az,Ar in blocks:
            ids=el["ids"]; ix=np.r_[ids,n+ids]
            if exact is None:
                U=y[ids]; V=y[n+ids]
                u=Bb@U; v=Bb@V
                uz=DZ@U; ur=DR@U; vz=DZ@V; vr=DR@V
            else:
                value,dz,dr=a.exact(z,r,exact)
                u,v=value[:,:2].T; uz,vz=dz[:,:2].T; ur,vr=dr[:,:2].T
            cz=u*uz+v*ur; cr=u*vz+v*vr
            f[ids]+=Bb.T@(wt*cz)
            f[n+ids]+=Bb.T@(wt*cr)
            f[2*n+ids]+=tau*(DZ.T@(wt*cz)+DR.T@(wt*cr))
            if jac:
                adv=u[:,None]*DZ+v[:,None]*DR
                zz=adv+uz[:,None]*Bb; zr=ur[:,None]*Bb
                rz=vz[:,None]*Bb; rr=adv+vr[:,None]*Bb
                J[np.ix_(ids,ix)]+=Bb.T@(wt[:,None]*np.c_[zz,zr])
                J[np.ix_(n+ids,ix)]+=Bb.T@(wt[:,None]*np.c_[rz,rr])
                J[np.ix_(2*n+ids,ix)]+=tau*(DZ.T@(wt[:,None]*np.c_[zz,zr])+DR.T@(wt[:,None]*np.c_[rz,rr]))
        return f,J
    def fit(y0,c0,manufactured):
        # Actual constrained values retained at c0; candidate lift changes only
        # existing constrained target nodes. Outer boundary immutable.
        target=y0.copy()
        if not manufactured:
            delta=(Z-B)@c0;delta[np.r_[P.outer,P.outer,P.outer]]=0
            delta[2*n:][P.inside]-=np.average(delta[2*n:][cage],weights=mass[cage])
            target[fi]+=delta[fi]
        cscale=max(np.linalg.norm(c0),1.)
        targetL=lift[fi]*cscale
        if manufactured:
            load=nonlinear(y0,exact=c0)[0]+flux0@c0
        else:
            # No body force; analytical sphere traction, pressure gauge from
            # actual fixed cage mean. Frozen artificial outer boundary.
            gauge=np.average(target[2*n:][cage]-(Z@c0)[2*n:][cage],weights=mass[cage])
            load=np.r_[g.flux(P,c0,args.order,True,gauge),np.zeros(n)]
        x=np.r_[y0[free],np.zeros(0 if manufactured else 10)]
        def unpack(x):
            y=target.copy();y[free]=x[:len(free)]
            dc=np.zeros(10) if manufactured else x[len(free):]*cscale
            if not manufactured:y[fi]+=targetL@x[len(free):]
            return y,c0+dc
        def residual(x,jac=False):
            y,c=unpack(x)
            conv,J=nonlinear(y,jac)
            r=(L@y+conv-load-fluxL@(c-c0))[free]
            if not manufactured:r=np.r_[r,(c-X@y)/cscale]
            if not jac:return r
            M=L+J
            if manufactured:return r,M[np.ix_(free,free)]
            A=M[np.ix_(free,free)]
            K=M[np.ix_(free,fi)]@targetL-fluxL[free]*cscale
            return r,np.block([[A,K],[-X[:,free]/cscale,np.eye(10)-X[:,fi]@targetL/cscale]])
        r,J=residual(x,True)
        rs=1/np.maximum(np.linalg.norm(J,axis=1),1e-14)
        # independent directional derivative test of the nonlinear coupled residual
        rng=np.random.default_rng(101); d=rng.normal(size=len(x));d/=np.linalg.norm(d)
        eps=1e-5
        fd=(residual(x+eps*d)-residual(x-eps*d))/(2*eps)
        fd_err=e.rel(fd,J@d);e.req(fd_err<1e-7,"Jacobian derivative")
        history=[e.norm(rs*r)]
        status="iteration_limit"
        for k in range(args.max_iter):
            if history[-1]<1e-10:
                status="converged";break
            M=rs[:,None]*J
            cs=1/np.maximum(np.linalg.norm(M,axis=0),1e-14)
            dx=cs*solve(M*cs[None,:],-rs*r,check_finite=True)
            for j in range(18):
                trial=x+dx*(.5**j); rt=residual(trial)
                if e.norm(rs*rt)<history[-1]*(1-1e-4*.5**j):
                    x=trial;break
            else:
                status="line_search_failed";break
            r,J=residual(x,True);history.append(e.norm(rs*r))
        if history[-1]<1e-10:status="converged"
        y,c=unpack(x)
        return y,c,dict(status=status,scaled_residual_history=history,jacobian_fd_relative=fd_err,
                         free_momentum_residual=e.norm(r[:len(iv)]),
                         free_continuity_residual=e.norm(r[len(iv):len(free)]),
                         fixed_outer_max=e.mx((y-y0)[np.r_[P.outer,P.outer,P.outer]]),
                         coefficient_relative=e.rel(X@y,c),
                         coefficient_shift_relative=e.rel(c,c0))
    args.out.mkdir(parents=True,exist_ok=False)
    report=dict(scope=__doc__,case=args.case,order=args.order,tau=tau,threads=args.threads,CFD_steps=0,native_audit=audit,samples={})
    c=np.array([-200.,400.,100.,-40.,-30.,5.,4.,-1.,2.,-.2])
    # Exact analytical outer values, BASE/E5 targets elsewhere; exact forcing
    # is independently evaluated at quadrature points (not A_h x_exact).
    y=Z@c; idx=np.flatnonzero(P.outer)
    ex=a.exact(*P.xy[idx].T,c)[0]
    for j in range(3):y[j*n+idx]=ex[:,j]
    samples=[("manufactured",y,c,True,None)]
    for step in (20000,40000):
        u,_=tb.local_rows(P,raw[raw[:,0]==step])
        base=np.c_[u[:,12:14],u[:,11]]
        with np.load(args.b/f"reference_10A_mature_{step}.npz") as f:c=f["coeff"]
        bf=None
        if step==20000:
            with np.load(args.b/"bf_reference_t0p4.npz") as f:bf=tuple(f[k] for k in ("mu","w","wall"))
        samples.append((str(step),e.flat(base),c,False,bf))
    for name,y,c,man,bf in samples:
        z,cc,info=fit(y,c,man)
        met=lambda yy,co:e.full_metrics(P,N,Dn,GT,ip,e.unflat(yy,n),co,q,w,bf)
        info["metrics"]=met(z,cc);info["initial_metrics"]=met(y,c)
        if man:info["volume"]=a.volume_metrics(P,e.unflat(z,n),c,32)
        keys=("Un_RMS","Ut_RMS","max_Un","max_Ut","wall_compat_0_12_Pa_m","physical_div_RMS_s_inv","physical_cut_div_RMS_s_inv","OPDIV_RMS_s_inv","CDTP_RMS_s_inv")
        info["no_regression"]={k:bool(info["metrics"][k]<=info["initial_metrics"][k]*(1+1e-6)) for k in keys}
        if bf is not None:
            for k in ("pressure_relative","traction_relative"):
                info["no_regression"]["BF_"+k]=bool(info["metrics"]["BF_wall_metrics"][k]<=info["initial_metrics"]["BF_wall_metrics"][k]*(1+1e-6))
        info["promotion"]=False # local steady only, never a transient promotion
        report["samples"][name]=info
        np.savez_compressed(args.out/f"field_{name}.npz",xy=P.xy,initial=e.unflat(y,n),field=e.unflat(z,n),coeff_initial=c,coeff=cc)
        e.dump(args.out/"report.json",report)
        print(args.case,name,info["status"],info["scaled_residual_history"][-1],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--b",type=Path,required=True);ap.add_argument("--d",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True);ap.add_argument("--case",choices=CASES,required=True)
    ap.add_argument("--order",type=int,default=32);ap.add_argument("--threads",type=int,default=32)
    ap.add_argument("--max-iter",type=int,default=25)
    args=ap.parse_args()
    with threadpool_limits(limits=args.threads):run(args)
