#!/usr/bin/env python3
"""Export a portable fixed-step modal kernel and an actual mixed-SEM replay fixture.
The outer-response matrix in the fixture comes from Python's local SEM, NOT Nek.
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
from pathlib import Path
import argparse,json
import numpy as np
from scipy.linalg import lu_solve,solve
from scipy.interpolate import BarycentricInterpolator,CubicSpline
import transient_11K as k11
import research_11J as j
from outer_11J import rad,m,k,norm
HERE=Path(__file__).resolve().parent
def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--order',type=int,choices=[1,2],default=2);args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    C=k11.Coupled(10,8,16,41,.004,order=args.order);I,O,F=C.I,C.O,C.F
    n,nr,nf=I.N,I.nr,F.n
    # Independent linear radial response maps from the original collocation LU.
    rhs=np.zeros((4*nr,2*nr+2))
    rhs[2*(nr-1):3*(nr-1),nr:2*nr]=I.B
    rhs[3*(nr-1):4*(nr-1),:nr]=-I.B
    rhs[4*(nr-1)+1,2*nr]=1
    rhs[4*(nr-1)+3,2*nr+1]=1
    lin=np.stack([lu_solve(lu,rhs) for lu in I.lu],axis=2)
    spl=CubicSpline(I.r,-np.eye(nr),axis=0).antiderivative()
    p0map=spl(I.r)-spl(1.)
    def trace(z,r):
        s=np.hypot(z,r);mu=z/s;h=r/s;Y,D,_=m.harmonics(mu,n)
        B=BarycentricInterpolator(I.r,np.eye(nr),axis=0)(s)
        U=np.einsum('qi,qj->qji',B,Y).reshape(len(s),n*nr) # n, then radial
        V=np.einsum('qi,qj->qji',B,D).reshape(len(s),n*nr)
        return np.block([[mu[:,None]*U,-h[:,None]*V],[h[:,None]*U,mu[:,None]*V]])
    N=trace(*O.P.xy[F.ids].T);Q=trace(F.z,F.r)
    W=F.B.T*F.w
    H=np.block([[W,np.zeros_like(W)],[np.zeros_like(W),W]])
    RR=H@Q
    rr=RR[F.free]-F.H[np.ix_(F.free,F.fix)]@N[F.fix]
    flux=-F.flux[F.fix]@N[F.fix]
    sol=solve(F.mat,np.vstack((rr,flux[None,:])),assume_a='sym')
    face=N.copy();face[F.free]=sol[:-1]
    mu,w=C.mu,C.w;h=np.sqrt(1-mu*mu);Y,D,_=m.harmonics(mu,n)
    cp=2*np.pi/k*Y.T*w
    cp-=cp.sum(axis=1)[:,None]*w[None,:]/w.sum()
    ct=2*np.pi*D.T*w/np.sqrt(I.L)[:,None]
    # Actual local mixed-SEM replay with nonidentical BDF history.
    b=np.load(HERE/'results/J7_P10_L2_q16/last.npz')
    base=(b['inner_state'],b['p0'],b['source'],b['u'],b['p'])
    old=k11.perturb_state(C,base,.01);older=k11.perturb_state(C,base,.0099)
    outerbc=np.zeros((O.P.n,3));nn=O.P.n
    outerbc[O.P.outer,:2]=np.c_[b['u'][:nn],b['u'][nn:]][O.P.outer]
    b1,b2,e1,e2=(-2.,.5,2.,-1.) if args.order==2 else (-1.,0.,1.,0.)
    f=(b1*I.mass_source(old[0])+b2*I.mass_source(older[0]))/C.step+e1*I.source(old[0],old[1])+e2*I.source(older[0],older[1])
    r0=-(C.outer.M@((b1*old[3]+b2*older[3])/C.step))[O.free]-e1*O.conv(old[3])-e2*O.conv(older[3])
    g0=np.zeros(n);s0,p0=I.linear(g0,g0,f)
    bc,_=F.boundary(O,outerbc,lambda z,r:I.values(s0,p0,z,r))
    out=C.outer.solve(bc,r0)
    outerbase=O.sample(out,C.z,C.r)[0]
    ir=np.column_stack([j.inner_measure(I,C.sresp[...,i],C.q) for i in range(2*n)])
    oraw=C.T@C.J+ir
    g=lu_solve(C.Jlu,-C.residual(out,s0))
    s,p=I.linear(g[:n],g[n:]/np.sqrt(I.L),f)
    bc,fl=F.boundary(O,outerbc,lambda z,r:I.values(s,p,z,r))
    vv=np.c_[bc[:nn],bc[nn:]][F.ids].T.ravel()
    face_err=norm(face@s[:,:,:2].ravel(order='F')-vv)/norm(vv)
    assert face_err<1e-10,face_err
    # Cross-check exported radial maps on the actual final state.
    ss=np.zeros_like(s)
    for i in range(n):
        ss[:,i,:]=(lin[:,:,i]@np.r_[f[:,i],f[:,n+i],g[i],g[n+i]/np.sqrt(I.L[i])]).reshape(4,nr).T
    lin_err=norm(ss-s)/norm(s);assert lin_err<1e-8,lin_err
    arrays=[I.r,I.D,I.Y,I.Yt,I.Ytt,I.w,I.L,lin,p0map,face,cp,ct,mu,h,O.P.xy[F.ids],
            old[0],older[0],outerbase,oraw,ir,f,s0,s,p,g,vv]
    with (args.out/'fixture.txt').open('w') as fp:
        fp.write(f'{nr} {n} {len(I.mu)} {len(mu)} {nf} {args.order} {C.step:.17e} {k:.17e}\n')
        for arr in arrays:
            x=np.asarray(arr).ravel(order='F')
            # Fortran list-directed read consumes the specified array only.
            for i in range(0,len(x),8):fp.write(' '.join(f'{v:.17e}' for v in x[i:i+8])+'\n')
    meta={'order':args.order,'physical_dt_s':C.step*.005,'face_relative':face_err,'radial_map_relative':lin_err,'nface':nf,'modes':n,'radial_nodes':nr,'native_outer_verified':False}
    (args.out/'export_report.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta)
if __name__=='__main__':main()
