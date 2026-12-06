"""Independent smooth manufactured reference; no discrete residual forcing.
Classical Stokes sphere near R/a=1, uniform far field, steady forced NS.
"""
import numpy as np
from numpy.polynomial import Polynomial
from math import comb
A=.005; NU=1e-4; U=1.
G=Polynomial([0,0,.375,-.625])(Polynomial([-1,1]))
H=Polynomial([-1.5,2.25,-2.8125])(Polynomial([-1,1]))
COEFF=np.array([0.,A/NU*np.sqrt(4*np.pi/3),0,0,0,0,0,0,0,0])
def fields(z,r):
    """z,r in units of a. Return physical uz,ur,p,fx,fy."""
    z,r=np.broadcast_arrays(np.asarray(z,float),np.asarray(r,float))
    t=z*z+r*r; s=np.sqrt(np.maximum(t,1.)); inner=t<=1; mid=(t>25)&(t<36)
    x=np.clip((t-25)/11,0,1);poly=Polynomial([1,0,0,0,-35,84,-70,20])
    ch=[np.where(mid,poly.deriv(k)(x)/11**k,np.where(t<=25,1. if k==0 else 0.,0.)) for k in range(4)]
    E=[-1.5/s+.5/s**3,.75/s**3-.75/s**5,-1.125/s**5+1.875/s**7,2.8125/s**7-6.5625/s**9]
    gd=[sum(comb(k,i)*ch[i]*E[k-i] for i in range(k+1))+(1. if k==0 else 0.) for k in range(4)]
    g,g1,g2,g3=[np.where(inner,G.deriv(k)(t),gd[k]) for k in range(4)]
    h=np.where(inner,H(t),ch[0]*(-1.5/s**3))
    h1=np.where(inner,H.deriv(1)(t),ch[1]*(-1.5/s**3)+ch[0]*2.25/s**5)
    u=U*(g+r*r*g1);v=-U*z*r*g1;p=NU*U/A*z*h
    uz_z=2*z*(g1+r*r*g2);uz_r=2*r*(2*g1+r*r*g2)
    ur_z=-r*(g1+2*z*z*g2);ur_r=-z*(g1+2*r*r*g2)
    ell=14*g2+4*t*g3
    lz=10*g1+4*t*g2+r*r*ell;lr=-z*r*ell
    fx=U/A*(u*uz_z+v*uz_r)+NU*U/A**2*(h+2*z*z*h1-lz)
    fy=U/A*(u*ur_z+v*ur_r)+NU*U/A**2*(2*z*r*h1-lr)
    return np.stack((u,v,p,fx,fy),axis=-1)
