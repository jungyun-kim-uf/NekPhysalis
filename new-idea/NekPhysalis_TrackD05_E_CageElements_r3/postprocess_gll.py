#!/usr/bin/env python3
"""Strong differential momentum incl. BDF2, evaluated at native GLL/GLJ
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
REGIONS=('exterior','near_1_1p3','shell_1p3_2','shell_2_5','cut_exterior','noncut_exterior','cage_elements','cage_exterior','free_exterior','free_interior')
def compute(f,f1,f2,dt):
    x=f.nodes;n=f.n;px=roots_legendre(n-2)[0];pa=roots_jacobi(n-2,0,1)[0]
    wx=quad_weights(x);stats={k:dict(npoints=0,axis_rejected=0,mass=0.,sum2=0.,mx=0.,div2=0.,divmax=0.) for k in REGIONS}
    for e in range(len(f.xy)):
        lo,hi=f.lo[e],f.hi[e];axis=abs(lo[1])<1e-10
        y=glj(n) if axis else x;py=pa if axis else px
        xx,yy=np.meshgrid(x,y);xi=xx.ravel();eta=yy.ravel()
        z=lo[0]+(xi+1)*(hi[0]-lo[0])/2;r=lo[1]+(eta+1)*(hi[1]-lo[1])/2;s=np.hypot(z,r)
        jac=np.prod(hi-lo)/4
        w=np.outer(quad_weights(y,axis=axis),wx).ravel()*jac*( (hi[1]-lo[1])/2 if axis else r)
        ext=s>=1-1e-12
        cage=np.linalg.norm(np.maximum(np.maximum(lo,-hi),0))<=1+1e-10 and np.linalg.norm(np.maximum(abs(lo),abs(hi)))>=1-1e-10
        ids=np.arange(n*n)
        if not len(ids):continue
        cut=np.linalg.norm(np.maximum(np.maximum(lo,-hi),0))<1-1e-9 and np.linalg.norm(np.maximum(abs(lo),abs(hi)))>1+1e-9
        mask={'exterior':ext,'near_1_1p3':ext&(s<1.3),'shell_1p3_2':(s>=1.3)&(s<2),'shell_2_5':(s>=2)&(s<=5),'cut_exterior':ext&cut,'noncut_exterior':ext&(not cut),'cage_elements':np.full(n*n,cage),'cage_exterior':ext&cage,'free_exterior':ext&(not cage),'free_interior':(~ext)&(not cage)}
        p,err=native_pressure_from_export(f.f[e,2],x,x,px,py)
        if err>2e-9*max(1.,np.max(abs(f.f[e,2]))):raise ValueError('pressure roundtrip')
        def vals(i):
            a=element_residual(f.xy[e],f.f[e,:2],p,x,x,px,py,xi[i],eta[i],Rea=RHO*f.velocity_scale*A/MU)
            u1=tensor(f1.f[e,:2],x,x,xi[i],eta[i])[0];u2=tensor(f2.f[e,:2],x,x,xi[i],eta[i])[0]
            return np.linalg.norm(a['spatial']+RHO*A*A/MU*bdf2(a['velocity'],u1,u2,dt),axis=1),a['div']
        v=np.full(n*n,np.nan);dv=np.full(n*n,np.nan);off=ids[r[ids]>1e-12];on=ids[r[ids]<=1e-12]
        if len(off):v[off],dv[off]=vals(off)
        if len(on):
            try:v[on],dv[on]=vals(on)
            except ValueError as ex:
                if 'nonregular axis trace' not in str(ex): raise
        if not np.isfinite(v[off]).all(): raise ValueError('nonfinite off-axis residual')
        for k,m in mask.items():
            good=m&np.isfinite(v);st=stats[k];st['axis_rejected']+=int(np.count_nonzero(m&~np.isfinite(v)));st['npoints']+=int(np.count_nonzero(good))
            if good.any():st['mass']+=float(w[good].sum());st['sum2']+=float(np.dot(w[good],v[good]**2));st['mx']=max(st['mx'],float(v[good].max()));st['div2']+=float(np.dot(w[good],dv[good]**2));st['divmax']=max(st['divmax'],float(np.max(abs(dv[good]))))
    return [dict(region=k,npoints=st['npoints'],axis_rejected=st['axis_rejected'],weight_sum=st['mass'],
                 Rm_GLL_valid_nodes_RMS=np.sqrt(st['sum2']/st['mass']) if st['mass']>0 else '',
                 Rm_GLL_valid_nodes_Linf=st['mx'] if st['npoints'] else '',
                 Rc_GLL_strong_valid_nodes_RMS=np.sqrt(st['div2']/st['mass']) if st['mass']>0 else '',Rc_GLL_strong_valid_nodes_Linf=st['divmax'] if st['npoints'] else '',all_nodes_valid=(st['axis_rejected']==0)) for k,st in stats.items()]
def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path(__file__).resolve().parent);p.add_argument('--case',action='append');a=p.parse_args()
    output=[]
    for m in json.loads((a.root/'PREPARED.json').read_text())['cases']:
        name=m['case'];c=a.root/name
        if a.case and name not in a.case:continue
        if not (c/'RUN_COMPLETE.json').exists():continue
        v=json.loads((c/'RUN_COMPLETE.json').read_text());end=v['fields'][-1];adj=sorted(v['adjacent_fields'],key=lambda x:x['step'])
        assert [x['step'] for x in adj]==[end['step']-2,end['step']-1] and abs(end['time']-1)<1e-8
        f=Field(c/end['file'],velocity_scale=1.);f2=Field(c/adj[0]['file'],geometry=f,velocity_scale=1.);f1=Field(c/adj[1]['file'],geometry=f,velocity_scale=1.)
        for t in (f,f1,f2):t.make_cart(m['Nx'],m['Nr'])
        for t in (f1,f2):assert np.allclose(t.xy,f.xy,atol=1e-12,rtol=0)
        for s in compute(f,f1,f2,m['dt']):output.append(dict(case=name,variation=m['variation'],P=m['P'],h_over_a=m['h_over_a'],time=end['time'],**s))
        print('GLL momentum:',name,flush=True)
    if not output:raise SystemExit('No verified cases')
    out=a.root/'00Post_hP';out.mkdir(exist_ok=True)
    with (out/'gll_momentum.csv').open('w') as fp:
        w=csv.DictWriter(fp,fieldnames=output[0].keys());w.writeheader();w.writerows(output)
if __name__=='__main__':main()
