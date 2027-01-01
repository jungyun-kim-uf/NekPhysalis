#!/usr/bin/env python3
"""(compute() copied verbatim from postprocess_gll.py)
Strong differential momentum incl. BDF2, evaluated at native GLL/GLJ
velocity points, per-element copies, NOT native unmasked discrete residual.
Use same code on fixed-radius baseline and new runs for comparisons.
Axis points use the cylindrical regular limit only if regularity is verified.
"""
from pathlib import Path
import argparse,json,csv
import numpy as np
from scipy.special import roots_legendre,roots_jacobi
from field_tools import Field,quad_weights,A,RHO,MU,gll,glj
from verified_residual import native_pressure_from_export,element_residual,tensor,bdf2
REGIONS=('exterior','near_1_1p3','shell_1p3_2','shell_2_5','cut_exterior','noncut_exterior')
def compute(f,f1,f2,dt):
    x=f.nodes;n=f.n;px=roots_legendre(n-2)[0];pa=roots_jacobi(n-2,0,1)[0]
    wx=quad_weights(x);stats={k:dict(npoints=0,axis_rejected=0,mass=0.,sum2=0.,mx=0.) for k in REGIONS}
    for e in range(len(f.xy)):
        lo,hi=f.lo[e],f.hi[e];axis=abs(lo[1])<1e-10
        y=glj(n) if axis else x;py=pa if axis else px
        xx,yy=np.meshgrid(x,y);xi=xx.ravel();eta=yy.ravel()
        z=lo[0]+(xi+1)*(hi[0]-lo[0])/2;r=lo[1]+(eta+1)*(hi[1]-lo[1])/2;s=np.hypot(z,r)
        jac=np.prod(hi-lo)/4
        w=np.outer(quad_weights(y,axis=axis),wx).ravel()*jac*( (hi[1]-lo[1])/2 if axis else r)
        ext=s>=1-1e-12; ids=np.flatnonzero(ext)
        if not len(ids):continue
        cut=np.linalg.norm(np.maximum(np.maximum(lo,-hi),0))<1-1e-9 and np.linalg.norm(np.maximum(abs(lo),abs(hi)))>1+1e-9
        mask={'exterior':ext,'near_1_1p3':ext&(s<1.3),'shell_1p3_2':(s>=1.3)&(s<2),'shell_2_5':(s>=2)&(s<=5),'cut_exterior':ext&cut,'noncut_exterior':ext&(not cut)}
        p,err=native_pressure_from_export(f.f[e,2],x,x,px,py)
        if err>2e-9*max(1.,np.max(abs(f.f[e,2]))):raise ValueError('pressure roundtrip')
        def vals(i):
            a=element_residual(f.xy[e],f.f[e,:2],p,x,x,px,py,xi[i],eta[i],Rea=RHO*f.velocity_scale*A/MU)
            u1=tensor(f1.f[e,:2],x,x,xi[i],eta[i])[0];u2=tensor(f2.f[e,:2],x,x,xi[i],eta[i])[0]
            return np.linalg.norm(a['spatial']+RHO*A*A/MU*bdf2(a['velocity'],u1,u2,dt),axis=1)
        v=np.full(n*n,np.nan);off=ids[r[ids]>1e-12];on=ids[r[ids]<=1e-12]
        if len(off):v[off]=vals(off)
        if len(on):
            try:v[on]=vals(on)
            except ValueError as ex:
                if 'nonregular axis trace' not in str(ex): raise
        if not np.isfinite(v[off]).all(): raise ValueError('nonfinite off-axis residual')
        for k,m in mask.items():
            good=m&np.isfinite(v);st=stats[k];st['axis_rejected']+=int(np.count_nonzero(m&~np.isfinite(v)));st['npoints']+=int(np.count_nonzero(good))
            if good.any():st['mass']+=float(w[good].sum());st['sum2']+=float(np.dot(w[good],v[good]**2));st['mx']=max(st['mx'],float(v[good].max()))
    return [dict(region=k,npoints=st['npoints'],axis_rejected=st['axis_rejected'],weight_sum=st['mass'],
                 Rm_GLL_valid_nodes_RMS=np.sqrt(st['sum2']/st['mass']) if st['mass']>0 else '',
                 Rm_GLL_valid_nodes_Linf=st['mx'] if st['npoints'] else '',
                 all_nodes_valid=(st['axis_rejected']==0)) for k,st in stats.items()]
