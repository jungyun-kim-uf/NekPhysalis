#!/usr/bin/env python3
"""Re-evaluate archived Stage004 saved physical ring samples at original GL48.
Velocity output polynomial proxy; pressure is the saved M1 output, NOT native M2.
No inverse fitting to wall or raw coefficient data. Check interpolation order.
"""
import argparse,csv
from pathlib import Path
import numpy as np
from scipy.interpolate import BarycentricInterpolator
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_legendre

def products(mu,w,values):
    st=np.sqrt(1-mu*mu); ut=-st*values[:,0]+mu*values[:,1]; p=values[:,2]-np.average(values[:,2],weights=w); out=[]
    for n in range(1,4):
        norm=np.sqrt((2*n+1)/(4*np.pi)); pol=eval_legendre(n,mu); dy=norm*n*(mu*pol-eval_legendre(n-1,mu))/st
        out.append([2*np.pi*np.sum(w*norm*pol*p),2*np.pi*np.sum(w*dy*ut)])
    return np.array(out)

def cell(mu):
    return np.floor(1.14*np.c_[mu,np.sqrt(1-mu*mu)]).astype(int)
def interp(src,mu,k):
    a=np.empty((len(mu),3)); s=src[:,1]; c=cell(s); cc=cell(mu);theta=np.arccos(s)
    for i,m in enumerate(mu):
        ids=np.flatnonzero(np.all(c==cc[i],axis=1));t=np.arccos(m);ids=ids[np.argsort(abs(theta[ids]-t))[:k]]
        if len(ids)<k:raise ValueError('insufficient ring samples')
        a[i]=BarycentricInterpolator(theta[ids],src[ids,3:6],axis=0)(t)
    return a

def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('--out',type=Path,default=Path('replay004.csv'));a=p.parse_args();rows=[];mu,w=leggauss(48)
    for c in [a.root/'P05_new',a.root/'P08_new']:
        phase=np.array([list(map(float,l.split())) for l in (c/'stage004_coeff_phase.dat').read_text().splitlines() if len(l.split())==11]);
        import json
        for f in json.loads((c/'probe_metrics/report.json').read_text())['fields']:
            d=np.loadtxt(c/'probe_metrics'/f['file']/'rings.csv',delimiter=',',skiprows=1);s=d[np.isclose(d[:,0],1.14)];v=interp(s,mu,10);v2=interp(s,mu,14);sp=products(mu,w,v2);sp0=products(mu,w,v);r=phase[phase[:,0]==f['step']];assert list(r[:,1])==[1,2,3]
            for j in range(3):rows.append(dict(case=c.name,step=f['step'],time=f['time'],n=j+1,legacy_pressure_product=r[j,8],output_pressure_product=sp[j,0],legacy_tangent_product=r[j,9],output_tangent_product=sp[j,1],tangent_product_diff=sp[j,1]-r[j,9],pressure_product_diff=sp[j,0]-r[j,8],tangent_product_order_delta=sp[j,1]-sp0[j,1],pressure_product_order_delta=sp[j,0]-sp0[j,0],sample_velocity_order_max=float(np.max(abs(v2[:,:2]-v[:,:2])))))
    with a.out.open('w') as f: cw=csv.DictWriter(f,fieldnames=rows[0]);cw.writeheader();cw.writerows(rows)
    print('Archived field ring replay:',len(rows),'mode rows')
if __name__=='__main__':main()
