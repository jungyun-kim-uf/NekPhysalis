
"""General HN5 regular continuation, independently differentiated in z,r.
Coordinates dimensionless; velocity/pressure/force returned in physical units.
"""
import numpy as np
import sympy as sy
from functools import lru_cache
from scipy.special import binom
import Stage9X as x
z,r=sy.symbols("z r",real=True)
t=z*z+r*r

def series(power,degree,at=1.0):
    # Taylor in t about at, independent of discrete operators.
    return sum(sy.binomial(sy.Rational(str(power)),k)*sy.Rational(str(at))**(sy.Rational(str(power))-k)*(t-sy.Rational(str(at)))**k
               for k in range(degree+1))

@lru_cache(None)
def expressions(n,k):
    # Q=s^n Y_n(z/s); construct as a polynomial without singular evaluation.
    w=sy.Symbol("w")
    pol=sy.Poly(sy.legendre(n,w),w)
    Q=sy.sqrt(sy.Rational(2*n+1,1)/(4*sy.pi))*sum(
        coeff*z**i[0]*t**((n-i[0])//2) for i,coeff in pol.terms())
    T=sy.Symbol("T")
    if k==0:
        terms=[(n/(2*(2*n+3)),1),(.25*n*(2*n+1)/(2*n+3),-n-.5),(-.25*n,-n+.5)]
        cp=1.;cs=-.5*n*(2*n-1)/(n+1)
    else:
        terms=[(n,0),(.5*n*(2*n-1),-n-.5),(-.5*n*(2*n+1),-n+.5)]
        cp=0.;cs=-n*(2*n-1)*(2*n+1)/(n+1)
    Ap=sum(sy.Rational(str(a)).limit_denominator(100000)*sum(sy.binomial(sy.Rational(str(e)),j)*(T-1)**j for j in range(4)) for a,e in terms)
    Bp=((n+1)*Ap+2*T*sy.diff(Ap,T))/(n*(n+1))
    C=-2*sy.diff(Ap,T)/(n+1)
    u=sy.expand((Bp.subs(T,t)*sy.diff(Q,z)+C.subs(T,t)*Q*z)*(sy.Rational(str(x.NU))/sy.Rational(str(x.A))))
    v=sy.expand((Bp.subs(T,t)*sy.diff(Q,r)+C.subs(T,t)*Q*r)*(sy.Rational(str(x.NU))/sy.Rational(str(x.A))))
    p=sy.expand(Q*(sy.Rational(str(cp))+sy.Rational(str(cs)).limit_denominator(100000)*series(-n-.5,2))*(sy.Rational(str(x.NU))**2/sy.Rational(str(x.A))**2))
    def over_r(expr):
        return sy.cancel(expr/r)
    def lap(f,radial=False):
        return sy.expand(sy.diff(f,z,2)+sy.diff(f,r,2)+over_r(sy.diff(f,r))-(over_r(over_r(f)) if radial else 0))
    # radial Laplacian cancellation done symbolically, not using SEM.
    fz=sy.expand(-(sy.Rational(str(x.NU))/sy.Rational(str(x.A))**2)*lap(u)+sy.diff(p,z)/sy.Rational(str(x.A)))
    fr=sy.expand(-(sy.Rational(str(x.NU))/sy.Rational(str(x.A))**2)*lap(v,True)+sy.diff(p,r)/sy.Rational(str(x.A)))
    # div f = lap p analytically, because div u = 0. Check independently below.
    df=sy.expand(lap(p)/sy.Rational(str(x.A))**2)
    if sy.expand(sy.diff(u,z)+sy.diff(v,r)+over_r(v)) != 0:
        raise RuntimeError("regular velocity is not analytically solenoidal")
    if sy.expand((sy.diff(fz,z)+sy.diff(fr,r)+over_r(fr))/sy.Rational(str(x.A))-df) != 0:
        raise RuntimeError("independent force divergence identity failed")
    expr=[u,v,p,fz,fr,df]
    expr=[sy.cancel(e) for e in expr]
    # use exact parity for vector Laplacian to eliminate radial singular terms
    return expr

def regular(zv,rv,c):
    zv,rv=np.broadcast_arrays(np.asarray(zv,float),np.asarray(rv,float))
    out=np.zeros(zv.shape+(6,))
    # Evaluate regular polynomials directly, including the axis.
    for n in range(1,6):
        for k in range(2):
            if c[2*(n-1)+k]==0:continue
            vals=sy.lambdify((z,r),expressions(n,k),"numpy",cse=True)(zv,rv)
            out+=c[2*(n-1)+k]*np.stack([np.broadcast_to(v,zv.shape) for v in vals],axis=-1)
    if not np.isfinite(out).all():raise RuntimeError("nonfinite regular polynomial")
    return out

def core_c2(z,r,c,s0):
    s=np.hypot(z,r);p=np.zeros_like(s);nz=s>1e-12
    for n,(P,F) in enumerate(c.reshape(-1,2),1):
        coef=-.5*n*(2*n-1)/(n+1)*P-n*(2*n-1)*(2*n+1)/(n+1)*F
        q=s[nz];h=(q/s0)**2-1
        rad=np.where(q>=s0,q**(-n-1),s0**(-n-1)*(q/s0)**n*(1-(2*n+1)/2*h+(2*n+1)*(2*n+3)/8*h*h))
        p[nz]+=x.NU**2/x.A**2*(P*q**n+coef*rad)*np.sqrt((2*n+1)/(4*np.pi))*x.sp.Legendre.basis(n)(z[nz]/q)
    return p

if __name__=="__main__":
    import json
    from pathlib import Path
    result={}
    for n in range(1,6):
        for k in range(2):
            result[f"{n},{k}"]=[[[int(i),int(j),float(c)] for (i,j),c in sy.Poly(e,z,r).terms()] for e in expressions(n,k)]
    target=Path(__file__).parent/"SY_regular_basis_regenerated.json"
    if target.exists():raise RuntimeError("regenerated file already exists")
    target.write_text(json.dumps(result,separators=(",",":")))
    print(target)
