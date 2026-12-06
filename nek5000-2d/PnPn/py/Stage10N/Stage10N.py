#!/usr/bin/env python3
"""Frozen-history physical mixed patch; enrichment is part of the trial/test space.
No global CFD, no wall velocity constraint, no BF fitting, coefficients frozen."""
import argparse
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag, eigh, cho_factor, cho_solve
from numpy.polynomial.legendre import Legendre
from threadpoolctl import threadpool_limits
import Stage10A as a
import Stage10E as e
import Stage10G as g

CASES={"N0_CONTROL":(8,False),"N1_CUT_P10":(10,False),"N2_CUT_P12":(12,False),
       "N3_PATCH_P10":(10,True),"N4_PATCH_P12":(12,True)}
def bubble(el,z,r,p):
    # Difference from P8 nodal interpolation of tensor bubble: zero at ALL
    # original nodes and on all element faces, including GLJ axis elements.
    pairs=[(i,j) for i in range(2,p+1) for j in range(2,p+1) if max(i,j)>8]
    def one(t,nodes,I):
        x=2*(t-nodes[0])/(nodes[-1]-nodes[0])-1
        xn=2*(nodes-nodes[0])/(nodes[-1]-nodes[0])-1
        L=[Legendre.basis(k)-Legendre.basis(k-2) for k in range(2,p+1)]
        V=np.column_stack([l(x) for l in L]); D=np.column_stack([l.deriv()(x) for l in L])*2/(nodes[-1]-nodes[0])
        nod=np.column_stack([l(xn) for l in L])
        return V,D,I(t)@nod,I.derivative(t)@nod
    Z,Zd,ZI,ZId=one(z,el["x"],el["X"]); R,Rd,RI,RId=one(r,el["r"],el["R"])
    i,j=np.array(pairs).T-2
    return Z[:,i]*R[:,j]-ZI[:,i]*RI[:,j], Zd[:,i]*R[:,j]-ZId[:,i]*RI[:,j], Z[:,i]*Rd[:,j]-ZI[:,i]*RId[:,j]
def run(args):
    P=a.Patch(); n=P.n; p,patch=CASES[args.case]; N=P.assemble("native",9)
    fields,_,_,mask,cage,q,w,Dn,GT,audit=e.audit_source(args.d,P,N)
    fixed,ip,iv=e.fixed_indices(P,mask)
    data=g.read_capture(args.capture,P,N,Dn,GT)
    nb=(p-1)**2-49; maps={}; nv=n
    for el in P.els:
        key=el["i"],el["j"]
        ids=el["ids"]
        if nb and (patch or el["cut"]):
            ids=np.r_[ids,np.arange(nv,nv+nb)];nv+=nb
        maps[key]=ids
    def basis(el,z,r):
        B,Z,R=P.basis(el,z,r)
        if len(maps[el["i"],el["j"]])>81:
            b,dz,dr=bubble(el,z,r,p)
            B=np.c_[B,b];Z=np.c_[Z,dz];R=np.c_[R,dr]
        return B,Z,R
    kappa=a.NU/a.A; alpha=1.5*a.A/a.DT
    H=np.zeros((2*nv,2*nv)); K=H.copy(); D=np.zeros((n,2*nv)); Mp=np.zeros((n,n))
    vols=[]; traces=[]; node_error=0.;face_error=0.
    for el in P.els:
        ids=maps[el["i"],el["j"]]; pi=el["ids"]
        z,r,wt=P.quad(el,"fluid",args.order); B,Z,R=basis(el,z,r); Q=P.basis(el,z,r)[0]; W=wt[:,None]
        T=B/r[:,None]; T[:,np.flatnonzero(P.axis[pi])]=0
        # radial axis nodal basis never participates in free solution.
        m=B.T@(W*B); zz=2*Z.T@(W*Z)+R.T@(W*R); rr=Z.T@(W*Z)+2*R.T@(W*R)+2*T.T@(W*T); zr=R.T@(W*Z)
        ix=np.ix_; v=np.r_[ids,nv+ids]
        local=kappa*np.block([[zz,zr],[zr.T,rr]])
        K[ix(v,v)]+=local;H[ix(v,v)]+=local+alpha*block_diag(m,m)
        D[ix(pi,v)]+=Q.T@(W*np.c_[Z,R+T]);Mp[ix(pi,pi)]+=Q.T@(W*Q)
        vols.append((el,ids,pi,z,r,wt,B,Z,R,Q))
        if len(ids)>81:
            zn,rn=a.tensor(el["x"],el["r"]);node_error=max(node_error,float(np.max(abs(bubble(el,zn,rn,p)[0]))))
            t=np.linspace(0,1,101);xx=el["x"][0]+t;rrr=el["r"][0]+t
            for zz0,rr0 in [(xx,np.full_like(t,el["r"][0])),(xx,np.full_like(t,el["r"][-1])),(np.full_like(t,el["x"][0]),rrr),(np.full_like(t,el["x"][-1]),rrr)]:
                face_error=max(face_error,float(np.max(abs(bubble(el,zz0,rr0,p)[0]))))
        if el["cut"]:
            z,r,wt=P.wall(max(96,2*args.order)); keep=z<0 if el["i"]==1 else z>=0
            z,r,wt=z[keep],r[keep],wt[keep]
            traces.append((ids,pi,z,r,wt,*basis(el,z,r)))
    a.req(max(node_error,face_error)<1e-10,"bubble constraints")
    free=np.r_[iv[iv<n],np.arange(n,nv),nv+iv[iv>=n]-n,nv+np.arange(n,nv)]
    Dp=D[np.ix_(ip,free)]
    # Diagonal scaling and explicit spectral rank check; no hidden pressure penalty.
    def factor(A):
        sc=1/np.sqrt(np.diag(A)); B=sc[:,None]*A*sc[None,:]
        lam,U=eigh((B+B.T)/2); keep=lam>lam[-1]*1e-12
        a.req(lam[0]>-lam[-1]*1e-10,"indefinite energy")
        return sc,U[:,keep],lam[keep],int((~keep).sum())
    def inverse(f,b):
        sc,U,l,_=f; b=np.asarray(b); vector=b.ndim==1
        if vector:b=b[:,None]
        x=sc[:,None]*(U@((U.T@(sc[:,None]*b))/l[:,None]))
        return x[:,0] if vector else x
    hf=factor(H[np.ix_(free,free)]); kf=factor(K[np.ix_(free,free)])
    Wp=Mp[np.ix_(ip,ip)]
    S0=Dp@inverse(kf,Dp.T)
    ev=eigh((S0+S0.T)/2,Wp,eigvals_only=True)
    keep=ev>max(ev[-1],1e-30)*1e-12
    S=Dp@inverse(hf,Dp.T); sf=factor(S)
    report={"scope":__doc__,"case":args.case,"order":args.order,"threads":args.threads,"CFD_steps":0,
            "bubble_scalar_dofs":nv-n,"free_velocity":len(free),"free_pressure":len(ip),"node_error":node_error,"face_error":face_error,
            "energy_dropped":hf[3],"stiffness_dropped":kf[3],"schur_dropped":sf[3],
            "inf_sup_rank":int(keep.sum()),"inf_sup_min_retained":float(np.sqrt(ev[keep][0])) if keep.any() else None,
            "inf_sup_min_all":float(np.sqrt(max(ev[0],0))),"samples":{}}
    args.out.mkdir(parents=True,exist_ok=False)
    def evaluate(u,pp,c):
        un=[];ut=[];weights=[];div=[];volw=[]; traction=[]; reftr=[];perr=[];pref=[]
        for ids,pi,z,r,wt,B,Z,R in traces:
            U=u[ids];V=u[nv+ids];uz=B@U;ur=B@V; Q=P.sample(pp,z,r)[0]
            un.extend(z*uz+r*ur);ut.extend(-r*uz+z*ur);weights.extend(wt)
            va,dz,dr=a.exact(z,r,c)
            shear=R@U+Z@V
            traction.extend(np.c_[kappa*(2*z*(Z@U)+r*shear)-z*Q,kappa*(z*shear+2*r*(R@V))-r*Q])
            reftr.extend(np.c_[kappa*(2*z*dz[:,0]+r*(dr[:,0]+dz[:,1]))-z*va[:,2],kappa*(z*(dr[:,0]+dz[:,1])+2*r*dr[:,1])-r*va[:,2]])
            perr.extend(Q);pref.extend(va[:,2])
        for el,ids,pi,z,r,wt,B,Z,R,Q in vols:
            div.extend((Z@u[ids]+R@u[nv+ids]+(B@u[nv+ids])/r)/a.A);volw.extend(wt)
        w0=np.array(weights); pe=np.array(perr)-np.array(pref); shift=np.average(pe,weights=w0)
        mu,rad,_=P.wall(max(96,2*args.order))
        # traces follow left then right order
        tr=np.asarray(traction)-np.asarray(reftr)+shift*np.c_[mu,rad]
        return dict(Un_RMS=a.rms(un,w0),Ut_RMS=a.rms(ut,w0),max_Un=float(np.max(abs(np.array(un)))),max_Ut=float(np.max(abs(np.array(ut)))),physical_div_RMS_s_inv=a.rms(div,np.array(volw)),pressure_gauge_free_RMS_Pa=a.rms(pe-shift,w0),traction_mismatch_RMS_Pa=float(np.sqrt(np.sum(w0[:,None]*tr**2)/w0.sum())))
    for label,act in [("manufactured",None),*[(str(s),v) for s,v in data.items()]]:
        c=np.array([-200.,400.,100.,-40.,-30.,5.,4.,-1.,2.,-.2]) if act is None else act["coeff"]
        base=np.tensordot(c/100,fields[:10],axes=1) if act is None else act["base"].copy()
        if act is None:
            outside=~P.inside;base[outside]=a.exact(*P.xy[outside].T,c)[0];base[P.axis,1]=0
        else:a.req(np.array_equal(act["fixed"],fixed),"capture masks")
        u=np.zeros(2*nv);u[:n]=base[:,0];u[nv:nv+n]=base[:,1];pp=base[:,2].copy()
        F=np.zeros(2*nv); exact_res=np.zeros_like(F);exact_scale=np.zeros_like(F)
        # Actual cage pressure gauge preserved; no BF used.
        shift=0. if act is None else np.average((base[:,2]-np.tensordot(c/100,fields[:10],axes=1)[:,2])[cage],weights=np.diag(N["M"])[cage])
        for el,ids,pi,z,r,wt,B,Z,R,Q in vols:
            va,dz,dr=a.exact(z,r,c)
            f=alpha*va[:,:2] if act is None else Q@act["forces"][el["i"],el["j"]]
            v=np.r_[ids,nv+ids]
            F[v]+=np.r_[B.T@(wt*f[:,0]),B.T@(wt*f[:,1])]
            # Independent continuous stress identity (no discrete A*x forcing).
            sh=dr[:,0]+dz[:,1]
            term=np.r_[Z.T@(wt*(2*kappa*dz[:,0]-va[:,2]))+R.T@(wt*kappa*sh),
                       Z.T@(wt*kappa*sh)+R.T@(wt*(2*kappa*dr[:,1]-va[:,2]))+B.T@(wt*(2*kappa*va[:,1]/r-va[:,2])/r)]
            exact_res[v]+=term;exact_scale[v]+=abs(term)
        for ids,pi,z,r,wt,B,Z,R in traces:
            va,dz,dr=a.exact(z,r,c);sh=dr[:,0]+dz[:,1]
            tz=kappa*(2*z*dz[:,0]+r*sh)-z*(va[:,2]+shift)
            tr=kappa*(z*sh+2*r*dr[:,1])-r*(va[:,2]+shift)
            v=np.r_[ids,nv+ids];F[v]-=np.r_[B.T@(wt*tz),B.T@(wt*tr)]
            term=np.r_[B.T@(wt*(tz+z*shift)),B.T@(wt*(tr+r*shift))]
            exact_res[v]+=term;exact_scale[v]+=abs(term)
        def extracted(u,pp):
            rad=np.sqrt(1-q*q); z=1.14*q; r=1.14*rad
            uz=np.zeros_like(q);ur=uz.copy();pressure=P.sample(pp,z,r)[0]
            for el in P.els:
                ii=(np.clip(np.floor(z+2+1e-13).astype(int),0,3)==el["i"])&(np.clip(np.floor(r+1e-13).astype(int),0,1)==el["j"])
                if ii.any():
                    B,_,_=basis(el,z[ii],r[ii]);ids=maps[el["i"],el["j"]]
                    uz[ii]=B@u[ids];ur[ii]=B@u[nv+ids]
            result=[]
            for k in range(1,6):
                L=Legendre.basis(k);scale=np.sqrt((2*k+1)/(4*np.pi))
                Y=scale*L(q);dy=-scale*rad*L.deriv()(q)
                pv=w*Y-np.sum(w*Y)*w/w.sum()
                rhs=[2*np.pi*a.A*a.A/a.NU**2*(pv@pressure),
                     2*np.pi*a.A/a.NU*np.sum(w*dy*(-rad*uz+q*ur))]
                result.extend(np.linalg.solve(a.sp.extraction_matrix(k,1.14),rhs))
            return np.asarray(result)
        baseline=evaluate(u,pp,c)
        initial_extract=extracted(u,pp)
        u[free]=0;pp[ip]=0
        rhs=(F-H@u+D.T@pp)[free]; b=-(D@u)[ip]
        uf=inverse(hf,rhs); pf=inverse(sf,b-Dp@uf)
        u[free]=uf+inverse(hf,Dp.T@pf);pp[ip]=pf
        mom=(H@u-D.T@pp-F)[free]; cont=(D@u)[ip]
        raw=np.zeros_like(u);raw[:n]=u[:n];raw[nv:nv+n]=u[nv:nv+n]
        item={"baseline":baseline,"enriched":evaluate(u,pp,c),"P8_nodal_only":evaluate(raw,pp,c),
              "momentum_relative":a.norm(mom)/max(a.norm(rhs),1e-30),"weak_continuity_absolute":a.norm(cont),
              "independent_stokes_identity_relative":a.norm(exact_res[free])/max(a.norm(exact_scale[free]),1e-30),
              "fixed_velocity_error":float(np.max(abs(np.r_[u[:n]-base[:,0],u[nv:nv+n]-base[:,1]][np.r_[fixed[:,0],fixed[:,1]]]))),
              "fixed_pressure_error":float(np.max(abs((pp-base[:,2])[fixed[:,2]]))),
              "coefficient_extraction_relative_baseline":a.rel(initial_extract,c),
              "coefficient_extraction_relative_enriched":a.rel(extracted(u,pp),c),
              "coefficient_extraction_relative_P8":a.rel(extracted(raw,pp),c),
              "promotion":False}
        report["samples"][label]=item
        np.savez_compressed(args.out/f"field_{label}.npz",xy=P.xy,baseline=base,velocity=u,pressure=pp,coeff=c,scalar_dofs=nv)
        a.dump(args.out/"report.json",report)
        print(args.case,label,item["enriched"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ("d","capture","out"):ap.add_argument("--"+k,type=Path,required=True)
    ap.add_argument("--case",choices=CASES,required=True);ap.add_argument("--order",type=int,default=48);ap.add_argument("--threads",type=int,default=32)
    x=ap.parse_args()
    with threadpool_limits(limits=x.threads):run(x)
