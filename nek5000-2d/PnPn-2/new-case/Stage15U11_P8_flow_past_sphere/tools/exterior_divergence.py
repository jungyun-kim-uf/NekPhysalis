#!/usr/bin/env python3
"""Strong axisymmetric divergence on the accepted exterior polynomial only.
No patch reconstruction or weak-divergence claim. Coordinates in m, velocity in m/s.
Gauss-Legendre integration on each physical cell, r>0 (no axis division).
"""
import numpy as np
from verify_fields import read_nek
from layout_audit import need,transfer

def basis(nodes,q):
    nodes=np.asarray(nodes);q=np.asarray(q)
    L=transfer(nodes,q)
    d=nodes[:,None]-nodes[None,:];np.fill_diagonal(d,1.)
    w=1/np.prod(d,axis=1)
    D=(w[None,:]/w[:,None])/d;np.fill_diagonal(D,0.)
    np.fill_diagonal(D,-D.sum(axis=1))
    return L,L@D

def measure(h,nq=18):
    x,u=h['x'],h['u'];g,w=np.polynomial.legendre.leggauss(nq);g=(g+1)/2;w=w/2
    a=.005;u_ref=1.;z0=x[:,0].min(axis=(1,2));r0=x[:,1].min(axis=(1,2));hz=x[:,0].max(axis=(1,2))-z0;hr=x[:,1].max(axis=(1,2))-r0
    need(np.max(np.abs(hz-a))<1e-10 and np.max(np.abs(hr-a))<1e-10,'unexpected cell size')
    need(np.min(r0)>-1e-10,'negative radial origin')
    sums=np.zeros(3);maximum=0.;cellmax=0.;near_sum=np.zeros(3);near_max=0.;near_count=0
    for axis in (True,False):
        ids=np.flatnonzero((r0<1e-10)==axis);need(len(ids)>0,'missing axis/off-axis')
        j=ids[0];zx=(x[j,0,:,0]-z0[j])/hz[j];ry=(x[j,1,0,:]-r0[j])/hr[j]
        need(np.max(np.abs((x[ids,0,:,0]-z0[ids,None])/hz[ids,None]-zx))<2e-8 and np.max(np.abs((x[ids,1,0,:]-r0[ids,None])/hr[ids,None]-ry))<2e-8,'nonuniform nodal basis')
        Lz,Dz=basis(zx,g);Lr,Dr=basis(ry,g)
        for k in range(0,len(ids),256):
            i=ids[k:k+256];uz=u[i,0];ur=u[i,1];r=r0[i,None,None]+hr[i,None,None]*g[None,None,:]
            div=(Dz@uz@Lr.T)/hz[i,None,None]+(Lz@ur@Dr.T)/hr[i,None,None]+(Lz@ur@Lr.T)/r
            vol=2*np.pi*r*hz[i,None,None]*hr[i,None,None]*w[None,:,None]*w[None,None,:]
            need(np.isfinite(div).all() and np.all(vol>0),'bad quadrature')
            vals=np.stack([vol.sum(axis=(1,2)),(vol*div**2).sum(axis=(1,2)),(vol*div).sum(axis=(1,2))],axis=1)
            sums+=vals.sum(axis=0);maximum=max(maximum,float(np.max(np.abs(div))));cellmax=max(cellmax,float(np.max(np.sqrt(vals[:,1]/vals[:,0]))))
            # Near-particle exterior subset: cell centers within 5a, NOT the full near-wall shell.
            mask=np.hypot(z0[i]+hz[i]/2,r0[i]+hr[i]/2)<=5*a
            if mask.any():near_sum+=vals[mask].sum(axis=0);near_max=max(near_max,float(np.max(np.abs(div[mask]))));near_count+=int(mask.sum())
    need(sums[0]>0 and near_count>0,'empty diagnostic domain')
    def result(v,m):
        rms=float(np.sqrt(v[1]/v[0]));return dict(volume_m3=float(v[0]),rms_per_s=rms,sampled_max_per_s=m,rms_nondimensional_a_over_U=rms*a/u_ref,integrated_divergence_m3_s=float(v[2]))
    return dict(step=h['step'],time_s=h['time'],quadrature_per_direction=nq,scope='exterior only, no analytical patch; strong pointwise divergence',all_exterior=result(sums,maximum),max_cell_rms_per_s=cellmax,near_exterior_cell_centers_within_5a=result(near_sum,near_max),near_elements=near_count)

if __name__=='__main__':
    import sys,json
    print(json.dumps([measure(read_nek(p)) for p in sys.argv[1:]],indent=2,allow_nan=False))
