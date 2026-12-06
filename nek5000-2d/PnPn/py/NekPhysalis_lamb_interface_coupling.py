#!/usr/bin/env python3
"""Two-region axisymmetric Stokes Galerkin verification, not Nek5000 integration.
Requires previous NekPhysalis_lamb_galerkin_stokes_verification.py, numpy, scipy.
All coordinates dimensionless; pressure scaled by mu U/a.
"""
import argparse, csv, json
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial as Poly
from numpy.polynomial.legendre import Legendre, leggauss
from scipy.linalg import solve
from NekPhysalis_lamb_galerkin_stokes_verification import lamb, lamb_strain

def radial(lo,hi,k):
    t=Poly([-lo/(hi-lo),1/(hi-lo)])
    h=hi-lo
    return [1-3*t**2+2*t**3,h*(t-2*t**2+t**3),3*t**2-2*t**3,h*(-t**2+t**3)]+[t**2*(1-t)**2*Legendre.basis(j).convert(kind=Poly)(2*t-1) for j in range(k)]

def evaluate(f,l,s,x):
    P=Legendre.basis(l); y=P(x); dy=-np.sqrt(1-x*x)*P.deriv()(x)
    ddy=x*0-l*(l+1)*y-x/np.sqrt(1-x*x)*dy
    L=l*(l+1)
    F,F1,F2,F3=[f.deriv(i)(s) for i in range(4)]
    A=L*F/s**2; B=F1/s
    Ap=L*(F1/s**2-2*F/s**3); Bp=F2/s-F1/s**2
    App=L*(F2/s**2-4*F1/s**3+6*F/s**4)
    Bpp=F3/s-2*F2/s**2+2*F1/s**3
    u=np.stack([A*y,B*dy],axis=-1)
    E=np.stack([Ap*y,(B*ddy+A*y)/s,(A*y+x/np.sqrt(1-x*x)*B*dy)/s,
                (Bp*dy+(A-B)*dy/s)/np.sqrt(2)],axis=-1)
    lap=np.stack([(App+2*Ap/s-(L+2)*A/s**2+2*L*B/s**2)*y,
                  (Bpp+2*Bp/s-L*B/s**2+2*A/s**2)*dy],axis=-1)
    return u,E,lap

def quadrature(lo,hi,n):
    x,w=leggauss(n); s=lo+(x+1)*(hi-lo)/2
    S,X=np.meshgrid(s,x,indexing='ij')
    W=2*np.pi*S**2*w[:,None]*w[None,:]*(hi-lo)/2
    return S.ravel(),X.ravel(),W.ravel()

def norm(a,w): return np.sqrt(np.sum(w*np.sum(a.reshape(len(w),-1)**2,axis=1)))
def run(a):
    data=np.loadtxt(a.case/'stage35AD_coeff8.dat'); rows=data[data[:,0]==40000]
    assert len(rows)==3 and np.array_equal(np.sort(rows[:,2]),[1,2,3])
    cL=rows[np.argsort(rows[:,2]),5:7]
    def L(p): return lamb(p*a.radius,cL,a.radius,a.nu,1.)/np.array([a.speed,a.speed,a.nu*a.speed/a.radius])
    b,c=a.interface,a.outer
    assert 1<b<c
    a.out.mkdir(parents=True,exist_ok=False)
    results=[]
    for n in a.orders:
      for k in a.bubbles:
       for kind in ['lamb','transmitted','higher']:
        # Both shells have independent bubbles; shared interface f,f' DOFs.
        # Exact manufactured correction is global smooth polynomial; outer trace nonzero.
        sP=Poly([0,1]); exact=.025*(sP-1)**2*(1+.3*sP)
        if kind=='higher': exact=exact*(1+.2*sP**4)
        if kind=='lamb': exact=Poly([0.])
        # nonzero pressure independent of velocity, continuous at interface
        pe=Poly([0.,.12,.03]) if kind!='lamb' else Poly([0.])
        l=2
        N=2+2*k
        K=np.zeros((N,N)); rhs=np.zeros(N); pieces=[]
        for side,(lo,hi) in enumerate([(1,b),(b,c)]):
            f=radial(lo,hi,k)
            ids=([None,None,0,1]+list(range(2,2+k))) if side==0 else ([0,1,None,None]+list(range(2+k,N)))
            lift=Poly([0.]) if side==0 else exact(c)*f[2]+exact.deriv()(c)*f[3]
            s,x,w=quadrature(lo,hi,n)
            B=np.zeros((len(s),2,N)); E=np.zeros((len(s),4,N))
            for j,idx in enumerate(ids):
                if idx is not None: B[:,:,idx],E[:,:,idx],_=evaluate(f[j],l,s,x)
            _,El,_=evaluate(lift,l,s,x)
            _,_,lap=evaluate(exact,l,s,x)
            P=Legendre.basis(l); dy=-np.sqrt(1-x*x)*P.deriv()(x)
            force=-lap+np.stack([pe.deriv()(s)*P(x),pe(s)/s*dy],axis=-1)
            # rotate Cartesian Lamb strains into spherical tensor components.
            st=np.sqrt(1-x*x); z=s*x; r=s*st
            e=lamb_strain(L,z,r,1e-4); zz,rr,tt,zr=e.T; zr=zr/np.sqrt(2)
            Es=np.stack([x*x*zz+st*st*rr+2*x*st*zr,st*st*zz+x*x*rr-2*x*st*zr,tt,
                         np.sqrt(2)*(-x*st*zz+x*st*rr+(x*x-st*st)*zr)],axis=-1)
            K+=2*np.einsum('qci,qcj,q->ij',E,E,w)
            rhs+=np.einsum('qci,qc,q->i',B,force,w)-2*np.einsum('qci,qc,q->i',E,El+Es,w)
            pieces.append((lo,hi,f,ids,lift))
        scale=np.sqrt(np.diag(K)); A=K/scale[:,None]/scale[None,:]
        coef=solve(A,rhs/scale,assume_a='pos')/scale
        sol=[]; err2=ref2=pres2=moment2=0.
        for lo,hi,f,ids,lift in pieces:
            F=lift+sum((coef[idx]*f[j] for j,idx in enumerate(ids) if idx is not None),Poly([0.]))
            sol.append(F)
            s,x,w=quadrature(lo,hi,max(48,n+8))
            u,E,lap=evaluate(F,l,s,x); ue,_,le=evaluate(exact,l,s,x)
            err2+=norm(u-ue,w)**2; ref2+=norm(ue,w)**2
            # Pressure amplitude from tangential strong momentum, independent of prescribed pressure value.
            # lap tangential amplitude evaluated at x=.5 (nonzero angular derivative).
            xx=np.full_like(s,.5); P=Legendre.basis(l); dy=-np.sqrt(1-.25)*P.deriv()(.5)
            _,_,ls=evaluate(F,l,s,xx); _,_,lex=evaluate(exact,l,s,xx)
            ph=pe(s)+s*(ls[:,1]-lex[:,1])/dy
            pres2+=norm((ph-pe(s))*P(x),w)**2
            # radial momentum consistency using derivative of recovered pressure amplitude.
            def pp(t):
                _,_,v=evaluate(F,l,t,np.full_like(t,.5)); _,_,ve=evaluate(exact,l,t,np.full_like(t,.5))
                return pe(t)+t*(v[:,1]-ve[:,1])/dy
            hh=1e-5
            dp=(pp(s+hh)-pp(s-hh))/(2*hh)
            moment2+=norm((dp-pe.deriv()(s))*P(x)-(lap[:,0]-le[:,0]),w)**2
        x,w=leggauss(256); s=np.full_like(x,b)
        u0,e0,lap0=evaluate(sol[0],l,s,x); u1,e1,lap1=evaluate(sol[1],l,s,x)
        dy=-np.sqrt(1-.25)*Legendre.basis(l).deriv()(.5)
        def pint(F):
            _,_,v=evaluate(F,l,np.array([b]),np.array([.5])); _,_,ve=evaluate(exact,l,np.array([b]),np.array([.5]))
            return pe(b)+b*(v[0,1]-ve[0,1])/dy
        jump=np.stack([2*(e0[:,0]-e1[:,0])-(pint(sol[0])-pint(sol[1]))*Legendre.basis(l)(x),np.sqrt(2)*(e0[:,3]-e1[:,3])],axis=-1)
        wall,_,_=evaluate(sol[0],l,np.ones_like(x),x)
        st=np.sqrt(1-x*x); ul=L(np.stack([x,st],axis=-1))[:,:2]
        wall+=np.stack([ul[:,0]*x+ul[:,1]*st,-ul[:,0]*st+ul[:,1]*x],axis=-1)
        rec=dict(test=kind,quadrature=n,bubbles=k,unknowns=N,condition_scaled=float(np.linalg.cond(A)),relative_residual=float(np.linalg.norm(K@coef-rhs)/max(np.linalg.norm(rhs),1e-30)),correction_error_L2=np.sqrt(err2),relative_correction_error=np.sqrt(err2/ref2) if ref2 else None,pressure_error_L2=np.sqrt(pres2),radial_momentum_residual_L2=np.sqrt(moment2),interface_velocity_jump_RMS=norm(u0-u1,w/2),interface_traction_jump_RMS=norm(jump,w/2),wall_normal_RMS=norm(wall[:,0],w/2),wall_tangent_RMS=norm(wall[:,1],w/2))
        results.append(rec); print(rec,flush=True)
    with (a.out/'metrics.csv').open('w') as f:
        wr=csv.DictWriter(f,fieldnames=list(results[0]));wr.writeheader();wr.writerows(results)
    (a.out/'audit.json').write_text(json.dumps(dict(coefficients=cL.tolist(),interface=b,outer=c,extraction_radius=1.14,limitations=['Two spherical shell Galerkin spaces, not exterior Nek5000 SEM','Lamb lifting extends across both shells; no coefficient feedback','Only angular mode l=2 correction tested; pressure recovered in that mode','Traction jump uses recovered pressure with common manufactured gauge','No N13 exterior field boundary data, no CFD time integration']),indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',type=Path,default=Path('NATIVE_EXTRACTION_FULL_RUNS/N13_NATIVE_V_NATIVE_P'))
    p.add_argument('--out',type=Path,default=Path('LAMB_INTERFACE_COUPLING'))
    p.add_argument('--orders',type=int,nargs='+',default=[16,24,40])
    p.add_argument('--bubbles',type=int,nargs='+',default=[0,2,4])
    p.add_argument('--interface',type=float,default=1.8);p.add_argument('--outer',type=float,default=2.5)
    p.add_argument('--radius',type=float,default=.005);p.add_argument('--nu',type=float,default=.0001);p.add_argument('--speed',type=float,default=1.)
    run(p.parse_args())
