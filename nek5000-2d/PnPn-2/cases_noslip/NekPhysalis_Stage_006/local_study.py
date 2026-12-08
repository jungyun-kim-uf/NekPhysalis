#!/usr/bin/env python3
"""Native vs GLL-parametrized GLJ sampling; frozen Lamb representation h/P study.
Legacy is a mathematical surrogate of findpts, not a replay of GSLIB.
No fitting to wall samples; no CFD or native MPI claim.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import csv,json
from pathlib import Path
import numpy as np
from scipy.interpolate import BarycentricInterpolator
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss,legvander
from local_gate import nodes,DEGREES,lamb,P_COEF,F_COEF
from screen004 import mode
HERE=Path(__file__).resolve().parent
maps=json.loads((HERE/'maps.json').read_text());hist=json.loads((HERE/'actual_coefficients.json').read_text())
def interp(P,h,z,r,co,kind,warp=False):
    v=np.empty((len(z),2)); cells=np.floor(np.c_[z,r]/h).astype(int)
    P_COEF[:]=co[::2]; F_COEF[:]=co[1::2]
    x=nodes(P,False); ix=np.linalg.inv(legvander(x,P))
    for i,j in np.unique(cells,axis=0):
        ids=np.flatnonzero(np.all(cells==[i,j],axis=1)); y=nodes(P,j==0); yy=nodes(P,False) if warp else y
        iy=np.linalg.inv(legvander(yy,P)); Z,R=np.meshgrid(h*(i+(x+1)/2),h*(j+(y+1)/2)); Z=Z.ravel();R=R.ravel();s=np.hypot(Z,R); b=s>=1-1e-12; vals=np.zeros((len(Z),2));vals[b]=lamb(Z[b],R[b])[:,:2]
        if kind=='extension': vals[~b]=sum(co[k]*mode(Z[~b],R[~b],k//2+1,a) for k,a in enumerate(maps['stage002']))
        qr=2*(r[ids]/h-j)-1
        if warp and j==0:
            g=BarycentricInterpolator(yy,y); qr=np.array([brentq(lambda t:float(g(t))-q,-1,1,xtol=1e-14) for q in qr])
        Bx=legvander(2*(z[ids]/h-i)-1,P)@ix; By=legvander(qr,P)@iy
        v[ids]=np.einsum('ia,ib,abk->ik',By,Bx,vals.reshape(P+1,P+1,2),optimize=True)
    return v

def main():
    mu,w=leggauss(384);r=np.sqrt(1-mu*mu);n=np.c_[mu,r];t=np.c_[-r,mu];q,qw=leggauss(48);qr=np.sqrt(1-q*q);rows=[];test=[]
    for P in DEGREES:
        x=nodes(P,False);y=nodes(P,True);g=BarycentricInterpolator(x,y);qr0=np.linspace(-.99,.99,181);ref=(qr0+1)**2/4;rr=np.array([brentq(lambda t:float(g(t))-s,-1,1,xtol=1e-14) for s in qr0]);old=BarycentricInterpolator(x,(y+1)**2/4)(rr);new=BarycentricInterpolator(y,(y+1)**2/4)(qr0);test.append(dict(P=P,legacy_warp_max=float(max(abs(old-ref))),native_max=float(max(abs(new-ref)))))
        for h in [1.,.5,.25]:
            for name in ['U20_P8_t08','P08_new_step1000']:
                co=np.array(hist[name])
                for kind in ['rigid','extension']:
                    a=interp(P,h,mu,r,co,kind);v=interp(P,h,1.14*q,1.14*qr,co,kind);old=interp(P,h,1.14*q,1.14*qr,co,kind,True);un=np.sum(a*n,axis=1);ut=np.sum(a*t,axis=1);d=old-v
                    rows.append(dict(P=P,h_a=h,history=name,kind=kind,Un_RMS=float(np.sqrt(w@(un*un)/2)),Ut_RMS=float(np.sqrt(w@(ut*ut)/2)),Un_sample_max=float(max(abs(un))),Ut_sample_max=float(max(abs(ut))),q_legacy_minus_native_RMS=float(np.sqrt(qw@np.sum(d*d,1)/2)),q_legacy_minus_native_max=float(max(np.linalg.norm(d,axis=1)))))
        print('P',P,'done',flush=True)
    for name,rr in [('local_hp.csv',rows),('local_warp.csv',test)]:
        with (HERE/name).open('w') as f: c=csv.DictWriter(f,fieldnames=rr[0]);c.writeheader();c.writerows(rr)
    assert max(x['native_max'] for x in test)<1e-12
if __name__=='__main__':main()
