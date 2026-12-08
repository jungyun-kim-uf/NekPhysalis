#!/usr/bin/env python3
"""Interior radial minimum-energy extension of actual Lamb streamfunction.
Only analytic jet at s=a is used; no wall trace fit of numerical velocity.
"""
import continuation_gate as cg
from local_gate import *
from scipy.special import binom
from functools import lru_cache
from numpy.polynomial.legendre import legvander,legder,legval

def radial(s,n,pc,fc,m,k,c=None):
    t=s*s;q=t-1
    a=np.array([sum(v*binom((j-n-1)/2,i) for j,v in cg.terms(n,pc,fc)) for i in range(m+1)])
    v=np.polynomial.polynomial.polyval(q,a);d=np.polynomial.polynomial.polyval(q,np.polynomial.polynomial.polyder(a))
    # correction q^(m+1) times Legendre basis, leaves matched jet unchanged
    B=legvander(2*t-1,k-1);D=np.zeros_like(B)
    for j in range(1,k):D[:,j]=2*sum((2*i+1)*B[:,i] for i in range(j-1,-1,-2))
    W=q[:,None]**(m+1)*B;Wd=(m+1)*q[:,None]**m*B+q[:,None]**(m+1)*D
    if c is None:return s**(n-1)*v,(n+1)*s**(n-1)*v+2*s**(n+1)*d,s[:,None]**(n-1)*W,(n+1)*s[:,None]**(n-1)*W+2*s[:,None]**(n+1)*Wd
    v+=W@c;d+=Wd@c
    return s**(n-1)*v,(n+1)*s**(n-1)*v+2*s**(n+1)*d

@lru_cache(None)
def coeff(n,pc,fc,m,k):
    s,w=leggauss(160);s=(s+1)/2;w=w/2;v,d,B,D=radial(s,n,pc,fc,m,k)
    w1=np.sqrt(w)*s*n*(n+1);w2=np.sqrt(w*n*(n+1))*s
    return lstsq(np.vstack([w1[:,None]*B,w2[:,None]*D]),-np.r_[w1*v,w2*d],cond=1e-13)[0]

def extension(z,r,params,_):
    m,k=params;s=np.hypot(z,r);x=np.divide(z,s,out=np.zeros_like(s),where=s>0);st=np.divide(r,s,out=np.zeros_like(s),where=s>0);us=np.zeros_like(s);ut=np.zeros_like(s);out=s>=1;inside=~out
    for n,(pc,fc) in enumerate(zip(P_COEF,F_COEF),1):
        norm=np.sqrt((2*n+1)/(4*np.pi));Y=norm*eval_legendre(n,x);dY=np.divide(norm*n*(x*eval_legendre(n,x)-eval_legendre(n-1,x)),st,out=np.zeros_like(s),where=st>1e-13)
        F=np.zeros_like(s);D=np.zeros_like(s);ss=s[out];F[out]=sum(c*ss**(j-2) for j,c in cg.terms(n,pc,fc));D[out]=sum(j*c*ss**(j-2) for j,c in cg.terms(n,pc,fc));F[inside],D[inside]=radial(s[inside],n,pc,fc,m,k,coeff(n,pc,fc,m,k));us+=n*(n+1)*F*Y;ut+=D*dY
    uz=us*x-ut*st;ur=us*st+ut*x;zero=s==0
    if np.any(zero):
        F,_=radial(np.array([0.]),1,P_COEF[0],F_COEF[0],m,k,coeff(1,P_COEF[0],F_COEF[0],m,k));uz[zero]=2*np.sqrt(3/(4*np.pi))*F[0];ur[zero]=0
    return np.c_[uz,ur]

def main():
    cg.extend=extension
    m,w=leggauss(384);r=np.sqrt(1-m*m);n=np.c_[m,r];t=np.c_[-r,m];sx,sw=leggauss(20);sm,wm=leggauss(192);S,M=np.meshgrid(1+.07*(sx+1),sm,indexing='ij');z=(S*M).ravel();rr=(S*np.sqrt(1-M*M)).ravel();ww=(S*S*sw[:,None]*wm[None,:]).ravel();ref=lamb(z,rr)[:,:2];exact_shear=np.sum(lamb(m*1.000001,r*1.000001)[:,:2]*t,axis=1)/1e-6
    ci=np.linspace(0,1,121);cm=np.linspace(-1,1,121);CS,CM=np.meshgrid(ci,cm);cz=(CS*CM).ravel();cr=(CS*np.sqrt(1-CM*CM)).ravel();rows=[]
    for jet in [3,4,5,6,8]:
      for k in [1,2,3,4,6]:
        mx=np.max(np.linalg.norm(extension(cz,cr,(jet,k),0),axis=1))
        for P in [6,8,12,16,24]:
          a,di,sh,ma=cg.sample(P,1.,(jet,k),0,m,r);v,dv,_,mv=cg.sample(P,1.,(jet,k),0,z,rr);un=np.sum(a*n,1);ut=np.sum(a*t,1)
          rows.append(dict(P=P,jet=jet,k=k,Un_RMS=np.sqrt(w@(un*un)/2),Ut_RMS=np.sqrt(w@(ut*ut)/2),Un_max=max(abs(un)),Ut_max=max(abs(ut)),near_relative_L2=np.sqrt(errsum(v-ref,ww)/errsum(ref,ww)),near_div_RMS=np.sqrt(ww@(dv*dv)/ww.sum()),wall_shear_relative_L2=np.sqrt(w@((sh-exact_shear)**2)/(w@(exact_shear**2))),core_max_speed=mx))
    with open('minimum_energy.csv','w') as f:c=csv.DictWriter(f,fieldnames=rows[0]);c.writeheader();c.writerows(rows)
if __name__=='__main__':main()
