#!/usr/bin/env python3
"""Smooth compactly-supported solenoidal interior continuation, frozen Lamb only."""
import continuation_gate as cg
from local_gate import *
from scipy.special import betainc, beta

def cutoff(z,r,params,m):
    lo,hi=params;s=np.hypot(z,r);x=np.divide(z,s,out=np.zeros_like(s),where=s>0);st=np.divide(r,s,out=np.zeros_like(s),where=s>0);us=np.zeros_like(s);ut=np.zeros_like(s);active=s>lo;ss=s[active];xx=x[active];si=st[active];q=np.clip((ss-lo)/(hi-lo),0,1);chi=betainc(m+1,m+1,q);dc=q**m*(1-q)**m/beta(m+1,m+1)/(hi-lo)
    for n,(pc,fc) in enumerate(zip(P_COEF,F_COEF),1):
        norm=np.sqrt((2*n+1)/(4*np.pi));Y=norm*eval_legendre(n,xx);dY=np.divide(norm*n*(xx*eval_legendre(n,xx)-eval_legendre(n-1,xx)),si,out=np.zeros_like(ss),where=si>1e-13)
        F=sum(c*ss**(k-2) for k,c in cg.terms(n,pc,fc));D=sum(k*c*ss**(k-2) for k,c in cg.terms(n,pc,fc));us[active]+=n*(n+1)*chi*F*Y;ut[active]+=(chi*D+ss*dc*F)*dY
    return np.c_[us*x-ut*st,us*st+ut*x]

def main():
    cg.extend=cutoff
    mu,w=leggauss(384);r=np.sqrt(1-mu*mu);n=np.c_[mu,r];t=np.c_[-r,mu];sx,sw=leggauss(20);sm,wm=leggauss(192);S,M=np.meshgrid(1+.07*(sx+1),sm,indexing='ij');z=(S*M).ravel();rr=(S*np.sqrt(1-M*M)).ravel();ww=(S*S*sw[:,None]*wm[None,:]).ravel();ref=lamb(z,rr)[:,:2]; exact_shear=np.sum(lamb(mu*1.000001,r*1.000001)[:,:2]*t,axis=1)/1e-6
    assert np.max(abs(cutoff(z,rr,(.5,.9),4)-ref))<1e-11
    ci=np.linspace(0,1,121);cm=np.linspace(-1,1,121);CS,CM=np.meshgrid(ci,cm);cz=(CS*CM).ravel();cr=(CS*np.sqrt(1-CM*CM)).ravel();rows=[]
    for h in [1.,.5,.25]:
      for lo,hi in [(.35,.85),(.4,.9),(.45,.95),(.5,.9),(.5,.99),(.6,.95),(.65,.99)]:
        for k in [2,4,6,8]:
          mx=np.max(np.linalg.norm(cutoff(cz,cr,(lo,hi),k),axis=1))
          for P in [8,12,16,24]:
            a,di,sh,ma=cg.sample(P,h,(lo,hi),k,mu,r);v,dv,_,mv=cg.sample(P,h,(lo,hi),k,z,rr);un=np.sum(a*n,1);ut=np.sum(a*t,1)
            rows.append(dict(h_a=h,P=P,lo=lo,hi=hi,k=k,Un_RMS=np.sqrt(w@(un*un)/2),Ut_RMS=np.sqrt(w@(ut*ut)/2),Un_max=max(abs(un)),Ut_max=max(abs(ut)),near_relative_L2=np.sqrt(errsum(v-ref,ww)/errsum(ref,ww)),near_div_RMS=np.sqrt(ww@(dv*dv)/ww.sum()),wall_shear_relative_L2=np.sqrt(w@((sh-exact_shear)**2)/(w@(exact_shear**2))),core_max_speed=mx))
    with open('cutoff.csv','w') as f:c=csv.DictWriter(f,fieldnames=rows[0]);c.writeheader();c.writerows(rows)
if __name__=='__main__':main()
