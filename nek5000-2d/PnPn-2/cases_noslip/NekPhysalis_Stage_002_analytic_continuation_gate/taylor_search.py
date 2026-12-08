#!/usr/bin/env python3
"""Local screen: analytic radial Taylor core with varying core radius/order."""
import continuation_gate as cg
from local_gate import *
def main():
    m,w=leggauss(384);r=np.sqrt(1-m*m);n=np.c_[m,r];t=np.c_[-r,m];sx,sw=leggauss(20);sm,wm=leggauss(192);S,M=np.meshgrid(1+.07*(sx+1),sm,indexing='ij');z=(S*M).ravel();rr=(S*np.sqrt(1-M*M)).ravel();ww=(S*S*sw[:,None]*wm[None,:]).ravel();ref=lamb(z,rr)[:,:2];exact_shear=np.sum(lamb(m*1.000001,r*1.000001)[:,:2]*t,axis=1)/1e-6
    ci=np.linspace(0,1,121);cm=np.linspace(-1,1,121);CS,CM=np.meshgrid(ci,cm);cz=(CS*CM).ravel();cr=(CS*np.sqrt(1-CM*CM)).ravel();rows=[]
    for rc in [.8,.85,.9,.925,.95,.975,1.]:
      for k in [2,3,4,5,6,8,10]:
        mx=np.max(np.linalg.norm(cg.extend(cz,cr,rc,k),axis=1))
        for P in [8,12,16,24]:
          a,di,sh,ma=cg.sample(P,1.,rc,k,m,r);v,dv,_,mv=cg.sample(P,1.,rc,k,z,rr);un=np.sum(a*n,1);ut=np.sum(a*t,1)
          rows.append(dict(P=P,core=rc,k=k,Un_RMS=np.sqrt(w@(un*un)/2),Ut_RMS=np.sqrt(w@(ut*ut)/2),Un_max=max(abs(un)),Ut_max=max(abs(ut)),near_relative_L2=np.sqrt(errsum(v-ref,ww)/errsum(ref,ww)),near_div_RMS=np.sqrt(ww@(dv*dv)/ww.sum()),wall_shear_relative_L2=np.sqrt(w@((sh-exact_shear)**2)/(w@(exact_shear**2))),core_max_speed=mx))
    with open('taylor_search.csv','w') as f:c=csv.DictWriter(f,fieldnames=rows[0]);c.writeheader();c.writerows(rows)
if __name__=='__main__':main()
