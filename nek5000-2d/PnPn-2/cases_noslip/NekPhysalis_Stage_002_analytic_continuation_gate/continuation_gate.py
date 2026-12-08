#!/usr/bin/env python3
"""Frozen U20 Lamb streamfunction extension; no CFD, no wall fit."""
from local_gate import *
from scipy.special import binom
from functools import lru_cache

def terms(n,pc,fc):
    A=n*(n+3)/(2*(2*n+3)); B=-.25*n*n*(2*n+1)/(2*n+3); C=n*(n+1); D=-.5*n*n*(2*n-1)
    return [(k+2,.02*c/(n*(n+1))) for k,c in [(n+1,A/(n+3)*pc),(-n-2,-B/n*pc-D/n*fc),(-n,-.25*n*pc-.5*n*(2*n+1)*fc),(n-1,C/(n+1)*fc)]]

def extend(z,r,rc,m):
    s=np.hypot(z,r); safe=np.maximum(s,1e-300); x=z/safe; st=r/safe; us=np.zeros_like(s); ut=np.zeros_like(s); core=s<rc
    for n,(pc,fc) in enumerate(zip(P_COEF,F_COEF),1):
        norm=np.sqrt((2*n+1)/(4*np.pi));Y=norm*eval_legendre(n,x);dY=np.divide(norm*n*(x*eval_legendre(n,x)-eval_legendre(n-1,x)),st,out=np.zeros_like(s),where=st>1e-13)
        f2=np.zeros_like(s);f1=np.zeros_like(s)
        for k,c in terms(n,pc,fc):
            t=~core;f2[t]+=c*s[t]**(k-2);f1[t]+=k*c*s[t]**(k-2)
            b=(k-n-1)/2; ss=s[core]; q=(ss/rc)**2-1
            co=np.array([c*rc**(2*b)*binom(b,j) for j in range(m+1)])
            v=np.polynomial.polynomial.polyval(q,co);d=np.polynomial.polynomial.polyval(q,np.polynomial.polynomial.polyder(co))/rc**2
            f2[core]+=ss**(n-1)*v;f1[core]+=(n+1)*ss**(n-1)*v+2*ss**(n+1)*d
        us+=n*(n+1)*f2*Y;ut+=f1*dY
    uz=us*x-ut*st;ur=us*st+ut*x;zero=s==0
    if np.any(zero):
        val=sum(c*rc**(k-2)*sum(binom((k-2)/2,j)*(-1)**j for j in range(m+1)) for k,c in terms(1,P_COEF[0],F_COEF[0]))
        uz[zero]=2*np.sqrt(3/(4*np.pi))*val;ur[zero]=0
    return np.c_[uz,ur]

@lru_cache(None)
def interp(P,axis):
    x=nodes(P,False);y=nodes(P,axis);return x,y,np.linalg.inv(legvander(x,P)),np.linalg.inv(legvander(y,P))

def bases(x,P,iv):
    b=legvander(x,P);d=np.zeros_like(b)
    for k in range(1,P+1):d[:,k]=sum((2*j+1)*b[:,j] for j in range(k-1,-1,-2))
    return b@iv,d@iv

def sample(P,h,rc,m,z,r):
    ij=np.floor(np.c_[z,r]/h).astype(int); out=np.zeros((len(z),2)); div=np.zeros(len(z)); shear=np.zeros(len(z)); maxnode=0
    for i,j in np.unique(ij,axis=0):
        ids=np.where((ij[:,0]==i)&(ij[:,1]==j))[0];x,y,ix,iy=interp(P,j==0);Z,R=np.meshgrid(h*(i+(x+1)/2),h*(j+(y+1)/2));zn=Z.ravel();rn=R.ravel()
        if rc is None:
            v=np.zeros((len(zn),2));mask=np.hypot(zn,rn)>=1-1e-12;v[mask]=lamb(zn[mask],rn[mask])[:,:2]
        else:v=extend(zn,rn,rc,m)
        maxnode=max(maxnode,np.max(np.linalg.norm(v,axis=1))); v=v.reshape(P+1,P+1,2)
        bx,dx=bases(2*(z[ids]/h-i)-1,P,ix);by,dy=bases(2*(r[ids]/h-j)-1,P,iy)
        val=np.einsum('ia,ib,abk->ik',by,bx,v,optimize=True);dz=2/h*np.einsum('ia,ib,abk->ik',by,dx,v,optimize=True);dr=2/h*np.einsum('ia,ib,abk->ik',dy,bx,v,optimize=True);out[ids]=val;div[ids]=dz[:,0]+dr[:,1]+val[:,1]/r[ids]
        s=np.hypot(z[ids],r[ids]);n=np.c_[z[ids]/s,r[ids]/s];t=np.c_[-n[:,1],n[:,0]];G=np.stack([dz,dr],axis=-1);shear[ids]=np.einsum('ni,nij,nj->n',t,G+G.transpose(0,2,1),n)
    return out,div,shear,maxnode

def main():
    m,w=leggauss(512);r=np.sqrt(1-m*m); n=np.c_[m,r];t=np.c_[-r,m];sx,sw=leggauss(24);sm,wm=leggauss(256);s=1+.07*(sx+1);S,M=np.meshgrid(s,sm,indexing='ij');z=(S*M).ravel();rr=(S*np.sqrt(1-M*M)).ravel();ww=(S*S*sw[:,None]*wm[None,:]).ravel();ref=lamb(z,rr)[:,:2]; exact=lamb(m*1.000001,r*1.000001)[:,:2]; exact_shear=np.sum(exact*t,axis=1)/1e-6
    ev=extend(z,rr,.7,2); assert np.max(abs(ev-ref))<1e-11, np.max(abs(ev-ref))
    rows=[]
    for h in [1.,.5,.25]:
      for P in [6,8,12,16,24]:
        for rc,order in [(None,0),(.8,2),(.65,2),(.5,2),(.8,4)]:
          a,di,sh,ma=sample(P,h,rc,order,m,r);v,dv,_,mv=sample(P,h,rc,order,z,rr);un=np.sum(a*n,1);ut=np.sum(a*t,1)
          # core maximum from independent interior sample, not just cut-element nodes
          ci=np.linspace(0,1,101); cm=np.linspace(-1,1,101); CS,CM=np.meshgrid(ci,cm);cv=extend((CS*CM).ravel(),(CS*np.sqrt(1-CM*CM)).ravel(),rc,order) if rc else np.zeros((CS.size,2))
          row=dict(h_a=h,P=P,method='rigid' if rc is None else 'streamfunction',core=rc,match_order=order,Un_RMS=np.sqrt(w@(un*un)/2),Ut_RMS=np.sqrt(w@(ut*ut)/2),Un_max=max(abs(un)),Ut_max=max(abs(ut)),near_relative_L2=np.sqrt(errsum(v-ref,ww)/errsum(ref,ww)),near_div_RMS=np.sqrt(ww@(dv*dv)/ww.sum()),wall_shear_relative_L2=np.sqrt(w@((sh-exact_shear)**2)/(w@(exact_shear**2))),max_sampled_element_nodal_speed=max(ma,mv),core_max_speed=np.max(np.linalg.norm(cv,axis=1)))
          rows.append(row); print(row,flush=True)
    with open('continuation.csv','w') as f:c=csv.DictWriter(f,fieldnames=rows[0]);c.writeheader();c.writerows(rows)
if __name__=='__main__':main()
