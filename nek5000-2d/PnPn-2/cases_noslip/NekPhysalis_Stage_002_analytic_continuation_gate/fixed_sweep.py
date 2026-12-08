#!/usr/bin/env python3
"""Independently sample fixed jet6,k1, same U20 mesh, all degrees, multiple live histories.
No fit to numerical wall values, only analytical Lamb modes. Frozen tests only.
"""
import continuation_gate as cg
import minimum_energy_gate as mg
from local_gate import *
# Actual U20 stage37+stage35AD active final modes at t=.8, source BASELINE_FINAL/baseline_P_history.csv.
COEFS={3:([-424.77086022148,654.38635996118,-262.01423169719],[542.3010011579,-153.92868984356,28.324118320225]),6:([-336.68613680806,517.27439909091,-198.13005433334],[517.69448103622,-134.3253179439,21.282423634243]),8:(P_COEF.copy(),F_COEF.copy())}
def main():
    cg.extend=mg.extension;rows=[];m,w=leggauss(768);r=np.sqrt(1-m*m);n=np.c_[m,r];t=np.c_[-r,m]
    sx,sw=leggauss(32);sm,wm=leggauss(384);S,M=np.meshgrid(1+.07*(sx+1),sm,indexing='ij');z=(S*M).ravel();rr=(S*np.sqrt(1-M*M)).ravel();ww=(S*S*sw[:,None]*wm[None,:]).ravel();th=np.linspace(1e-7,np.pi-1e-7,8193);dm=np.cos(th);dr=np.sin(th);dn=np.c_[dm,dr];dt=np.c_[-dr,dm]
    for source,(pc,fc) in COEFS.items():
        P_COEF[:]=pc;F_COEF[:]=fc;ref=lamb(z,rr)[:,:2];eps=1e-5;exact_shear=np.sum((lamb(m*(1+eps),r*(1+eps))[:,:2]-lamb(m*(1-eps),r*(1-eps))[:,:2])*t,axis=1)/(2*eps)
        ci=np.linspace(0,1,161);cm=np.linspace(-1,1,161);CS,CM=np.meshgrid(ci,cm);cv=mg.extension((CS*CM).ravel(),(CS*np.sqrt(1-CM*CM)).ravel(),(6,1),0);mx=np.max(np.linalg.norm(cv,axis=1))
        for P in DEGREES:
            for kind in ['rigid','extension']:
                param=None if kind=='rigid' else (6,1);a,di,sh,_=cg.sample(P,1.,param,0,m,r);v,dv,_,_=cg.sample(P,1.,param,0,z,rr);dense,_,_,_=cg.sample(P,1.,param,0,dm,dr);un=np.sum(a*n,1);ut=np.sum(a*t,1)
                rows.append(dict(coefficient_source_P=source,P=P,kind=kind,Un_RMS=np.sqrt(w@(un*un)/2),Ut_RMS=np.sqrt(w@(ut*ut)/2),Un_max=max(abs(np.sum(dense*dn,1))),Ut_max=max(abs(np.sum(dense*dt,1))),near_relative_L2=np.sqrt(errsum(v-ref,ww)/errsum(ref,ww)),near_div_RMS=np.sqrt(ww@(dv*dv)/ww.sum()),wall_shear_relative_L2=np.sqrt(w@((sh-exact_shear)**2)/(w@(exact_shear**2))),core_max_speed=mx if kind=='extension' else 0.))
    with open('fixed_sweep.csv','w') as f:c=csv.DictWriter(f,fieldnames=rows[0]);c.writeheader();c.writerows(rows)
if __name__=='__main__':main()
