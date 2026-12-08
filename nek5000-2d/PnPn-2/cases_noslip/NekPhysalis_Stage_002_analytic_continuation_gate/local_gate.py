#!/usr/bin/env python3
"""Optimistic local representability diagnostic; NOT a CFD solver or cage modification.
U20 final P8 active coefficients, native affine two cut elements. Exterior Lamb is
used as a frozen mathematical target over the cut-element exterior, not asserted
as physical truth beyond q. No constraints fitted to the true surface.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from scipy.special import roots_jacobi, eval_legendre
from numpy.polynomial.legendre import Legendre, leggauss, legvander
from scipy.linalg import lstsq
import csv, json, argparse
from pathlib import Path
P_COEF=np.array([-301.38409451069,492.73009277642,-202.57567194889])
F_COEF=np.array([519.42644220045,-133.55424112734,22.282404038896])
DEGREES=[3,5,6,8,10,12,14,16,18,20,22,24]

def lamb(z,r):
    s=np.hypot(z,r); x=z/s; st=r/s
    ur=np.zeros_like(s); ut=np.zeros_like(s); p=np.zeros_like(s)
    for n,(pc,fc) in enumerate(zip(P_COEF,F_COEF),1):
        norm=np.sqrt((2*n+1)/(4*np.pi)); y=norm*eval_legendre(n,x)
        dy=np.divide(norm*n*(x*eval_legendre(n,x)-eval_legendre(n-1,x)),st,out=np.zeros_like(s),where=st>1e-14)
        a1=n*(n+3)/(2*(2*n+3))*s**(n+1); a2=.25*n*(n-2)*s**(-n); a3=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
        b1=n*(n+1)*s**(n-1); b2=.5*n*(n-2)*(2*n+1)*s**(-n); b3=-.5*n*n*(2*n-1)*s**(-n-2)
        pr=(a1/(n+3)-a3/n)*pc; pt=(a1+a3)/(n*(n+1))*pc
        fr=(b1/(n+1)-b3/n)*fc; ft=(b1+b3)/(n*(n+1))*fc
        if n==2:
            pr-=.25*n*s**(-n)*pc; fr-=.5*n*(2*n+1)*s**(-n)*fc
        else:
            pr+=a2/(2-n)*pc; pt+=a2/(n*(n+1))*pc
            fr+=b2/(2-n)*fc; ft+=b2/(n*(n+1))*fc
        ur+=.02*(pr+fr)*y; ut+=.02*(pt+ft)*dy
        p+=.0004*((1-.5*n*(2*n-1)/(n+1)*s**(-2*n-1))*s**n*pc-n*(2*n-1)*(2*n+1)/(n+1)*s**(-n-1)*fc)*y
    return np.stack([ur*x-ut*st,ur*st+ut*x,p],axis=-1)

def nodes(P,axis):
    return np.r_[-1,roots_jacobi(P-1,1,2)[0] if axis else Legendre.basis(P).deriv().roots(),1]

def mat(z,r,side,P,ix,iy):
    bx=legvander(2*(z-side)-1,P)@ix; by=legvander(2*r-1,P)@iy
    return (by[:,:,None]*bx[:,None,:]).reshape(len(z),-1)

def quad(side,N,outer=True):
    x,w=leggauss(N); t0=0 if side==0 else np.pi/2
    theta=np.concatenate([t0+(x+1)*np.pi/8,t0+np.pi/4+(x+1)*np.pi/8]); wt=np.tile(w*np.pi/8,2)
    co=np.cos(theta); si=np.sin(theta)
    lo=np.ones_like(theta) if outer else np.zeros_like(theta)
    hi=1/np.maximum(abs(co),si) if outer else np.ones_like(theta)
    s=(lo[:,None]+hi[:,None])/2+(hi-lo)[:,None]/2*x[None,:]
    ww=wt[:,None]*w[None,:]*(hi-lo)[:,None]/2*s*s*si[:,None]
    return (s*co[:,None]).ravel(),(s*si[:,None]).ravel(),ww.ravel()

def errsum(v,w): return float(np.sum(w*np.sum(v*v,axis=1)))

def run(P,N):
    acc={}; peak={}
    for side in (-1,0):
        x=nodes(P,False); y=nodes(P,True); ix=np.linalg.inv(legvander(x,P)); iy=np.linalg.inv(legvander(y,P))
        Z,R=np.meshgrid(side+(x+1)/2,(y+1)/2); zz=Z.ravel(); rr=R.ravel(); inside=np.hypot(zz,rr)<1-1e-12
        z,r,w=quad(side,N); A=mat(z,r,side,P,ix,iy); target=lamb(z,r)[:,:2]
        zt,rt,wt=quad(side,N+13); At=mat(zt,rt,side,P,ix,iy); ref=lamb(zt,rt)[:,:2]
        zi,ri,wi=quad(side,max(18,P+3),False); Ai=mat(zi,ri,side,P,ix,iy)
        mu,wm=leggauss(384); mu=(mu+1)/2 if side==0 else (mu-1)/2; wm=wm/2
        sw=np.sqrt(1-mu*mu); Aw=mat(mu,sw,side,P,ix,iy)
        base=np.zeros((len(zz),2)); base[~inside]=lamb(zz[~inside],rr[~inside])[:,:2]
        variants={'rigid_nodal':base}
        for name,fixinside,lam in [('rigid_exterior_L2',True,0),('free_exterior_L2',False,0),('bounded_exterior_L2_1e-6',False,1e-6),('bounded_exterior_L2_1e-3',False,1e-3)]:
            v=np.zeros_like(base)
            for c in range(2):
                free=~inside if fixinside else np.ones_like(inside)
                if c==1: free=free & (rr>1e-13)
                B=A[:,free]*np.sqrt(w[:,None]); b=target[:,c]*np.sqrt(w)
                if lam:
                    B=np.vstack([B,np.sqrt(lam*wi[:,None])*Ai[:,free]])
                    b=np.r_[b,np.zeros(len(wi))]
                v[free,c]=lstsq(B,b,cond=1e-12,lapack_driver='gelsd')[0]
            variants[name]=v
        for name,v in variants.items():
            e=At@v-ref; wall=Aw@v; un=wall[:,0]*mu+wall[:,1]*sw; ut=-wall[:,0]*sw+wall[:,1]*mu
            nw=np.hypot(zt,rt)<=1.14
            d=acc.setdefault(name,np.zeros(8));d+= [errsum(e,wt),errsum(ref,wt),errsum(e[nw],wt[nw]),errsum(ref[nw],wt[nw]),np.sum(wm*un*un),np.sum(wm*ut*ut),errsum(Ai@v,wi),wi.sum()]
            pk=peak.setdefault(name,np.zeros(3));pk[:]=np.maximum(pk,[np.max(abs(un)),np.max(abs(ut)),np.max(np.linalg.norm(v,axis=1))])
    out=[]
    for name,d in acc.items():
        pk=peak[name];out.append(dict(P=P,method=name,outer_rel_L2=np.sqrt(d[0]/d[1]),near_rel_L2=np.sqrt(d[2]/d[3]),Un_RMS=np.sqrt(d[4]/2),Ut_RMS=np.sqrt(d[5]/2),Un_sample_max=pk[0],Ut_sample_max=pk[1],interior_RMS=np.sqrt(d[6]/d[7]),max_nodal_speed=pk[2]))
    return out

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--orders',nargs='+',type=int,default=DEGREES);ap.add_argument('--out',default='local_results');a=ap.parse_args(); out=Path(a.out);out.mkdir(exist_ok=True)
    m=np.linspace(-1,1,1001); wall=lamb(m,np.sqrt(np.maximum(0,1-m*m)))[:,:2]; assert np.max(abs(wall))<1e-12
    rows=[]
    for P in a.orders:
        rows.extend(run(P,max(26,P+7))); print('P',P,'done',flush=True)
    with (out/'representation.csv').open('w') as f:
        cw=csv.DictWriter(f,fieldnames=rows[0].keys());cw.writeheader();cw.writerows(rows)
    (out/'metadata.json').write_text(json.dumps({'scope':'frozen analytic target, optimistic independent cut elements, no cage or physical PDE enforcement, not a CFD result','source_commit':'238b947e15d144fbf0eae413d97a657f36bcdbcc','P8_coefficients':P_COEF.tolist(),'Phi8_coefficients':F_COEF.tolist(),'analytic_wall_max':float(np.max(abs(wall))),'orders':a.orders},indent=2))
if __name__=='__main__': main()
