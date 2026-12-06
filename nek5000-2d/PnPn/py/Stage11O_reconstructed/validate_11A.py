#!/usr/bin/env python3
"""Independent generalized radial/gradient and wall convention checks."""
import argparse
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from interface_11A import a,z,y,k,RI,Q,Lift,harmonics,poly,norm,dump

def run():
    out={}
    for N in (5,8):
        L=np.arange(1,N+1)*np.arange(2,N+2);c=np.arange(1.,N+1)
        def exact(x):
            d=x-1;U=c*d**3;Up=3*c*d*d;Upp=6*c*d;Uppp=6*c
            V=(x*Up+2*U)/L;W=(x*Upp+3*Up)/L;Wp=(x*Uppp+4*Upp)/L
            P=c*d*d;Pp=2*c*d
            fr=Upp+2*Up/x-(L+2)*U/x**2+2*L*V/x**2-Pp
            ft=Wp+2*W/x-L*V/x**2+2*U/x**2-P/x
            return np.r_[np.stack([U,V,W,P],axis=1).ravel(),d*d],np.r_[fr,ft,-2*d]
        ri=np.linspace(1,RI,65);ro=np.linspace(RI,Q,65)
        lift=Lift(ri,ro,np.array([exact(x)[1] for x in ri]),np.array([exact(x)[1] for x in ro]),N)
        x=np.linspace(1,Q,150)
        ss=np.stack([lift.sol[int(v>RI)](v) for v in x])
        er=float(np.max(abs(ss-np.array([exact(v)[0] for v in x]))))
        assert er<1e-8,er
        x=np.linspace(1.002,Q-.002,200);m=np.linspace(-.95,.95,200);h=np.sqrt(1-m*m);zz=x*m;rr=x*h
        sel=abs(x-RI)>1e-4;zz=zz[sel];rr=rr[sel]
        v,dz,dr=lift.eval(zz,rr);eps=1e-6
        fdz=(lift.eval(zz+eps,rr)[0]-lift.eval(zz-eps,rr)[0])/(2*eps)
        fdr=(lift.eval(zz,rr+eps)[0]-lift.eval(zz,rr-eps)[0])/(2*eps)
        ge=max(norm(fdz-dz),norm(fdr-dr))/max(norm(dz),norm(dr),1e-30)
        div=float(np.max(abs(dz[:,0]+dr[:,1]+v[:,1]/rr)))
        assert ge<1e-7 and div<1e-10,(ge,div)
        coef=np.arange(1.,2*N+1)
        vv=a.exact(zz,rr,coef)[0];ref=a.sp.lamb(zz,rr,coef,True)
        compare=norm(vv-ref)/norm(ref)
        mw=np.linspace(-.999,.999,100);wall=a.exact(mw,np.sqrt(1-mw*mw),coef)[0]
        assert compare<1e-10 and np.max(abs(wall[:,:2]))<1e-10
        out[str(N)]=dict(radial_recovery_max=er,gradient_relative=ge,
                         divergence_dimensionless_max=div,independent_Lamb_relative=compare,
                         wall_velocity_max=float(np.max(abs(wall[:,:2]))))
        if N==5:
            old=z.Lift(ri,ro,lift.fi,lift.fo)
            out[str(N)]['old_Z_replay_relative']=norm(old.eval(zz,rr)[0]-v)/norm(v)
            assert out[str(N)]['old_Z_replay_relative']<1e-10
    # Verify independently derived continuum forcing for nonzero correction.
    rng=np.random.default_rng(73);zz=rng.uniform(-1.8,1.8,400);rr=rng.uniform(.15,1.8,400)
    sel=np.hypot(zz,rr)>RI+.05;zz=zz[sel];rr=rr[sel];h=2e-4
    f=lambda z,r:poly(z,r)[0]
    d=lambda axis:sum(c*f(zz+i*h*(axis==0),rr+i*h*(axis==1)) for i,c in zip([-2,-1,0,1,2],[1,-8,0,8,-1]))/(12*h)
    dd=lambda axis:sum(c*f(zz+i*h*(axis==0),rr+i*h*(axis==1)) for i,c in zip([-2,-1,0,1,2],[-1,16,-30,16,-1]))/(12*h*h)
    dz,dr=d(0),d(1);lap=dd(0)+dd(1)+dr/rr[:,None];lap[:,1]-=f(zz,rr)[:,1]/rr**2
    force=np.c_[dz[:,2],dr[:,2]]-k*lap[:,:2];ref=poly(zz,rr)[1]
    err=norm(force-ref)/norm(ref)
    assert err<1e-6,err
    out['poly_continuum_force_FD_relative']=err
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--threads',type=int,default=32)
    q=p.parse_args()
    with threadpool_limits(limits=q.threads):dump(q.out,run())
