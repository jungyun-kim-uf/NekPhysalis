#!/usr/bin/env python3
"""Independent axisymmetric Galerkin Stokes verification; NOT a Nek5000 solver.
Dimensionless z,R scaled by a, u by U, pressure by mu U/a.
Requires numpy, scipy. Reads committed N13 coefficients; no CFD files modified.
"""
import argparse, csv, json, hashlib
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss
from numpy.polynomial.polynomial import polyval2d, polyder, polymul
from scipy.linalg import eigh
from scipy.signal import convolve2d

def lamb(zr,c,a,nu,rho):
    z,r=np.moveaxis(np.asarray(zr),-1,0)
    s=np.hypot(z,r)/a
    if np.any(s<=1e-12): raise ValueError("singular Lamb continuation")
    x=z/(a*s); st=r/(a*s)
    un=np.zeros_like(s); ut=un.copy(); p=un.copy()
    for n,(P,F) in enumerate(c,1):
        L=Legendre.basis(n); norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(x); dY=-norm*st*L.deriv()(x)
        A=n*(n+3)/(2*(2*n+3))*s**(n+1)
        B=.25*n*(n-2)*s**(-n)
        C=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
        H=n*(n+1)*s**(n-1)
        I=.5*n*(n-2)*(2*n+1)*s**(-n)
        K=-.5*n*n*(2*n-1)*s**(-n-2)
        pr=A/(n+3)-C/n; fr=H/(n+1)-K/n
        pt=(A+C)/(n*(n+1)); ft=(H+K)/(n*(n+1))
        if n==2:
            pr-=.25*n*s**(-n); fr-=.5*n*(2*n+1)*s**(-n)
        else:
            pr+=B/(2-n); fr+=I/(2-n)
            pt+=B/(n*(n+1)); ft+=I/(n*(n+1))
        un+=nu/a*(pr*P+fr*F)*Y
        ut+=nu/a*(pt*P+ft*F)*dY
        p+=rho*nu**2/a**2*((s**n-.5*n*(2*n-1)/(n+1)*s**(-n-1))*P-n*(2*n-1)*(2*n+1)/(n+1)*s**(-n-1)*F)*Y
    return np.stack([un*x-ut*st,un*st+ut*x,p],axis=-1)
def derivative(p,i,j):
    return polyder(polyder(p,m=i,axis=0),m=j,axis=1)
def ev(p,z,r,i=0,j=0):
    return polyval2d(z,r,derivative(p,i,j))
def mul(a,b): return convolve2d(a,b)
def modes(d): return [(i,j) for i in range(d+1) for j in range(d//2+1) if i+2*j<=d]
def velpoly(i,j,b):
    # Psi=R^2 (s^2-1)^2 (b^2-s^2)^2 z^i R^(2j).
    g=np.zeros((3,3)); g[0,0]=-1; g[2,0]=g[0,2]=1
    h=-g.copy(); h[0,0]=b*b
    q=np.zeros((i+1,2*j+3)); q[i,2*j+2]=1
    psi=mul(mul(mul(g,g),mul(h,h)),q)
    return derivative(psi,0,1)[:,1:], -derivative(psi,1,0)[:,1:]
def evalmode(poly,z,r):
    u,v=poly
    U=ev(u,z,r); V=ev(v,z,r)
    uz,ur,vz,vr=ev(u,z,r,1,0),ev(u,z,r,0,1),ev(v,z,r,1,0),ev(v,z,r,0,1)
    # axisymmetric strain: zz, RR, theta-theta, sqrt(2)*zR
    strain=np.array([uz,vr,V/r,(ur+vz)/np.sqrt(2)]).T
    lap=np.array([ev(u,z,r,2,0)+ev(u,z,r,0,2)+ur/r,
                  ev(v,z,r,2,0)+ev(v,z,r,0,2)+vr/r-V/r**2]).T
    return np.array([U,V]).T,strain,lap,uz+vr+V/r
def grid(n,b):
    x,w=leggauss(n); rr=1+(x+1)*(b-1)/2
    S,X=np.meshgrid(rr,x,indexing='ij')
    W=2*np.pi*S*S*w[:,None]*w[None,:]*(b-1)/2
    return (S*X).ravel(),(S*np.sqrt(1-X*X)).ravel(),W.ravel()
def ring(n,b):
    x,w=leggauss(n); return b*x,b*np.sqrt(1-x*x),w/2
def norm(v,w):
    v=np.asarray(v); return float(np.sqrt(np.sum(w*np.sum(v.reshape(len(w),-1)**2,axis=1))))
def lamb_strain(L,z,r,h):
    p=np.column_stack([z,r]); u=L(p)[:,:2]
    ds=[]
    for e in np.eye(2)*h:
        ds.append((L(p-2*e)[:,:2]-8*L(p-e)[:,:2]+8*L(p+e)[:,:2]-L(p+2*e)[:,:2])/(12*h))
    dz,dr=ds
    return np.column_stack([dz[:,0],dr[:,1],u[:,1]/r,(dr[:,0]+dz[:,1])/np.sqrt(2)])
def basis_arrays(d,b,z,r):
    vals=[evalmode(velpoly(i,j,b),z,r) for i,j in modes(d)]
    return tuple(np.stack(v,axis=-1) for v in zip(*vals))
def solve(K,rhs):
    scale=np.sqrt(np.diag(K)); A=K/scale[:,None]/scale[None,:]
    eig,V=eigh(A)
    if eig[0]<=1e-13*eig[-1]: raise RuntimeError("scaled stiffness numerically singular")
    c=(V@((V.T@(rhs/scale))/eig))/scale
    return c,float(eig[-1]/eig[0]),float(np.linalg.cond(K))
def exact(z,r,b,kind):
    terms=[(0,0,.02),(1,0,-.013),(0,1,.009),(2,0,.007)]
    if kind=='higher': terms += [(5,0,.008),(2,2,-.006)]
    out=None
    for i,j,c in terms:
        a=evalmode(velpoly(i,j,b),z,r)
        out=[c*v for v in a] if out is None else [x+c*v for x,v in zip(out,a)]
    return out
def pressure(z,r):
    return .2*z+.15*z*z+.3*r*r,np.column_stack([.2+.3*z,.6*r])
def recover(z,r,w,grad):
    # gauge-free pressure correction using independent gradient projection.
    D=np.stack([np.column_stack([np.ones_like(z),np.zeros_like(z)]),
                np.column_stack([2*z,np.zeros_like(z)]),
                np.column_stack([np.zeros_like(z),2*r])],axis=-1)
    c=np.linalg.lstsq((D*np.sqrt(w)[:,None,None]).reshape(-1,3),
                      (grad*np.sqrt(w)[:,None]).ravel(),rcond=None)[0]
    return c,np.column_stack([z,z*z,r*r])@c
def run(args):
    case=args.case
    data=np.loadtxt(case/'stage35AD_coeff8.dat')
    rows=data[data[:,0]==40000]
    if len(rows)!=3 or not np.array_equal(np.sort(rows[:,2]),[1,2,3]): raise ValueError("Need step 40000 HN3 coefficients")
    cL=rows[np.argsort(rows[:,2]),5:7]
    a=args.radius; nu=args.nu; U=args.speed
    def L(p):
        v=lamb(np.asarray(p)*a,cL,a,nu,1.)
        return v/np.array([U,U,nu*U/a])
    b=args.outer
    if b<=1: raise ValueError("outer radius must exceed 1")
    args.out.mkdir(exist_ok=False,parents=True)
    records=[]
    # Independent, finer verification quadrature.
    zv,rv,wv=grid(max(48,max(args.orders)+8),b)
    for n in args.orders:
      z,r,w=grid(n,b)
      for d in args.degrees:
        B,E,lap,div=basis_arrays(d,b,z,r)
        M=np.einsum('qci,qcj,q->ij',B,B,w)
        K=2*np.einsum('qci,qcj,q->ij',E,E,w)
        # Lamb lifting is included explicitly in weak residual; zero correction
        # expected for homogeneous test traces on both shell boundaries.
        rhsL=-2*np.einsum('qci,qc,q->i',E,lamb_strain(L,z,r,args.fd),w)
        rhsL2=-2*np.einsum('qci,qc,q->i',E,lamb_strain(L,z,r,args.fd/2),w)
        Bv,Ev,Lapv,Dv=basis_arrays(d,b,zv,rv)
        for kind in ('lamb','represented','higher'):
            if kind=='lamb':
                rhs=rhsL2
                exactv=np.zeros((len(zv),2))
                f=np.zeros_like(exactv); pe=np.zeros(len(zv))
            else:
                _,_,le,_=exact(z,r,b,kind)
                # Independent strong manufactured forcing, not K*c.
                force=-le+pressure(z,r)[1]
                rhs=np.einsum('qci,qc,q->i',B,force,w)+rhsL2
                exactv,_,lev,_=exact(zv,rv,b,kind)
                pe,pg=pressure(zv,rv); f=-lev+pg
            c,cond,raw=solve(K,rhs)
            uv=Bv@c; gradp=f+Lapv@c
            pc,pr=recover(zv,rv,wv,gradp)
            pe=pe-np.average(pe,weights=wv); pr=pr-np.average(pr,weights=wv)
            err=norm(uv-exactv,wv); ref=norm(exactv,wv)
            # Surface velocity computed using factored streamfunction identity
            # plus expanded polynomial evaluation to expose cancellation.
            zw,rw,ww=ring(384,1.)
            Bw,Ew,_,_=basis_arrays(d,b,zw,rw)
            wall=L(np.column_stack([zw,rw]))[:,:2]+Bw@c
            normal=wall[:,0]*zw+wall[:,1]*rw
            tangent=-wall[:,0]*rw+wall[:,1]*zw
            zo,ro,wo=ring(384,b); Bo,_,_,_=basis_arrays(d,b,zo,ro)
            # Surface tangential viscous traction; dimensionless.
            es=Ew@c; zz,rr,tt,zr=es.T; zr=zr/np.sqrt(2)
            shear=2*(-rw*(zz*zw+zr*rw)+zw*(zr*zw+rr*rw))
            rec=dict(test=kind,quadrature=n,degree=d,modes=len(c),
                condition_scaled=cond,condition_raw=raw,mass_condition=float(np.linalg.cond(M)),
                algebraic_residual=float(np.linalg.norm(K@c-rhs)/max(np.linalg.norm(rhs),1e-30)),
                lamb_load_norm=float(np.linalg.norm(rhsL2)),lamb_load_fd_change=float(np.linalg.norm(rhsL2-rhsL)),
                correction_L2=norm(uv,wv),velocity_error_L2=err,
                relative_velocity_error=err/ref if ref else None,
                pressure_error_L2=norm(pr-pe,wv),pressure_gradient_residual_L2=norm(gradp-np.column_stack([pc[0]+2*pc[1]*zv,2*pc[2]*rv]),wv),
                divergence_L2=norm(Dv@c,wv),
                wall_normal_RMS=norm(normal,ww),wall_tangent_RMS=norm(tangent,ww),
                wall_normal_MSE=norm(normal,ww)**2,wall_tangent_MSE=norm(tangent,ww)**2,
                wall_normal_L2_physical=norm(normal,ww)*U*a*np.sqrt(4*np.pi),
                wall_tangent_L2_physical=norm(tangent,ww)*U*a*np.sqrt(4*np.pi),
                wall_max=float(np.max(np.linalg.norm(wall,axis=1))),
                outer_correction_RMS=norm(Bo@c,wo),wall_correction_shear_RMS=norm(shear,ww))
            records.append(rec)
            print(kind,n,d,'error',err,'wall',rec['wall_tangent_RMS'],'cond',cond,flush=True)
    with (args.out/'metrics.csv').open('w') as f:
        wr=csv.DictWriter(f,fieldnames=list(records[0])); wr.writeheader(); wr.writerows(records)
    audit=dict(coefficients=cL.tolist(),coeff_sha256=hashlib.sha256((case/'stage35AD_coeff8.dat').read_bytes()).hexdigest(),
       step=40000,outer_shell=b,physical_radius=a,extraction_radius_unchanged=1.14,
       nondimensionalization='length=a, velocity=U, pressure=nu*U/a at rho=1',
       boundary='Lamb velocity at inner and outer shell; correction homogeneous on both',
       limitations=['Independent shell Galerkin prototype, not global SEM or cut-cell solver',
       'Pressure correction recovered in prescribed quadratic space; not PNPN-2 pressure solve',
       'N13 outer boundary data and traction coupling not solved',
       'Lamb strain uses fourth-order finite differences and two step sizes',
       'Polynomial expansion can introduce cancellation; surface residual measured without hard zero'])
    (args.out/'audit.json').write_text(json.dumps(audit,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',type=Path,default=Path('NATIVE_EXTRACTION_FULL_RUNS/N13_NATIVE_V_NATIVE_P'))
    p.add_argument('--out',type=Path,default=Path('LAMB_GALERKIN_STOKES'))
    p.add_argument('--orders',type=int,nargs='+',default=[16,24,40])
    p.add_argument('--degrees',type=int,nargs='+',default=[0,2,4,6])
    p.add_argument('--outer',type=float,default=1.8)
    p.add_argument('--radius',type=float,default=.005)
    p.add_argument('--nu',type=float,default=.0001)
    p.add_argument('--speed',type=float,default=1.)
    p.add_argument('--fd',type=float,default=2e-4)
    run(p.parse_args())
