"""Independent axisymmetric HN5 manufactured continuum solution.
Coordinates z,r in units a; return physical velocities, p, accelerations.
The polynomial solid harmonics and radial powers reproduce original Lamb on 1<=s<=1.45.
A C3 streamfunction cutoff in t=s^2 makes the far field uniform.
No BF fit, no discretized RHS.
"""
import numpy as np
from numpy.polynomial import Legendre, Polynomial
from math import comb, factorial, pi
from pathlib import Path
import json
A=.005; NU=1e-4
T0=1.45**2; T1=2.0**2
COEFF=np.array(json.loads((Path(__file__).parent/"reference_coeff.json").read_text())["coeff"])
CUT=Polynomial([1,0,0,0,-35,84,-70,20])
PAIRS=[(i,j) for i in range(4) for j in range(4-i)]

def fall(e,k):
    q=1.
    for i in range(k):q*=e-i
    return q

def polys(n,derivative):
    p=Legendre.basis(n).convert(kind=Polynomial).deriv(derivative)
    return [(k,(n-derivative-k)//2,v) for k,v in enumerate(p.coef) if abs(v)>1e-14]

def radial_terms(n,c):
    p,f=c[2*n-2:2*n]; N=np.sqrt((2*n+1)/(4*pi))
    # psi=r^2 H_{n-1}(z,t) V_n(t) with H=s^(n-1) L'_n(z/s)
    v=NU/A*N/(n*(n+1))*np.array([n*p/(2*(2*n+3)),n*f,
        -n*p/4-n*(2*n+1)*f/2,
        n*(2*n+1)*p/(4*(2*n+3))+n*(2*n-1)*f/2])
    vp=[1.,0.,.5-n,-.5-n]
    # p=H_n(z,t) P_n(t), H=s^n L_n(z/s)
    pr=NU**2/A**2*N*np.array([p,-.5*n*(2*n-1)/(n+1)*p-
        n*(2*n-1)*(2*n+1)/(n+1)*f])
    return (list(zip(vp,v)),list(zip([0.,-n-.5],pr)))

def base_rad(t,terms,k,degree):
    # inner Taylor in t at 1, C^degree matching, cutoff outside
    a=np.zeros_like(t); ts=np.maximum(t,1.)
    for exponent,v in terms:
        a+=v*fall(exponent,k)*ts**(exponent-k)
    inner=np.zeros_like(t)
    for j in range(k,degree+1):
        inner+=sum(v*fall(e,j) for e,v in terms)/factorial(j-k)*(t-1)**(j-k)
    return np.where(t<=1,inner,a)

def rad_der(t,terms,k,degree):
    return base_rad(t,terms,k,degree)

def blend(t,k):
    x=np.clip((t-T0)/(T1-T0),0,1)
    return np.where(t<=T0,1. if k==0 else 0.,np.where(t>=T1,0.,CUT.deriv(k)(x)/(T1-T0)**k))

def derivatives(z,r,c):
    z,r=np.broadcast_arrays(np.asarray(z,float),np.asarray(r,float)); t=z*z+r*r
    f={ij:np.zeros_like(t) for ij in PAIRS}; p={ij:np.zeros_like(t) for ij in [(0,0),(1,0),(0,1)]}
    for n in range(1,6):
        for mode,out,degree,terms in [(1,f,3,radial_terms(n,c)[0]),(0,p,2,radial_terms(n,c)[1])]:
            # multiply radial factors by cutoff; independent uniform background f=(1-cut)/2
            vd=[sum(comb(k,j)*blend(t,j)*rad_der(t,terms,k-j,degree) for j in range(k+1)) for k in range(degree+1)]
            for (i,j) in out:
                for a,b,h in polys(n,mode):
                    if a<i:continue
                    for k in range(min(j,b)+1):
                        out[i,j]+=h*fall(a,i)*z**(a-i)*comb(j,k)*fall(b,k)*t**(b-k)*vd[j-k]
    for j in range(4):
        f[0,j]+=.5*((1. if j==0 else 0.)-blend(t,j))
    return f,p

def fields(z,r,c=COEFF):
    z,r=np.broadcast_arrays(np.asarray(z,float),np.asarray(r,float))
    f,p=derivatives(z,r,c)
    F=f.__getitem__
    u=2*F((0,0))+2*r*r*F((0,1)); k=F((1,0))+2*z*F((0,1)); v=-r*k
    uz=2*k+2*r*r*(F((1,1))+2*z*F((0,2)))
    ur=8*r*F((0,1))+4*r**3*F((0,2))
    vz=-r*(F((2,0))+2*F((0,1))+4*z*F((1,1))+4*z*z*F((0,2)))
    vr=-k-2*r*r*(F((1,1))+2*z*F((0,2)))
    lu=2*(F((2,0))+4*z*F((1,1))+2*F((0,1))+4*z*z*F((0,2)))+2*r*r*(F((2,1))+4*z*F((1,2))+2*F((0,2))+4*z*z*F((0,3)))+16*F((0,1))+32*r*r*F((0,2))+8*r**4*F((0,3))
    lv=-r*(F((3,0))+6*z*F((2,1))+6*F((1,1))+12*z*z*F((1,2))+12*z*F((0,2))+8*z**3*F((0,3))+8*(F((1,1))+2*z*F((0,2)))+4*r*r*(F((1,2))+2*z*F((0,3))))
    fx=(u*uz+v*ur+p[1,0]+2*z*p[0,1])/A-NU*lu/A**2
    fy=(u*vz+v*vr+2*r*p[0,1])/A-NU*lv/A**2
    return np.stack([u,v,p[0,0],fx,fy],axis=-1)
