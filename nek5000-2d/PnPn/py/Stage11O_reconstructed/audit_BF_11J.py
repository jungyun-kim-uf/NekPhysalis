#!/usr/bin/env python3
"""Independent BF comparison; no reference enters any solver equation.
Usage: python3 audit_BF_11J.py --bf /path/bf_reference_t0p4.npz --name J7_P10_L2_q16
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import outer_11J as e
import research_11J as j
HERE=Path(__file__).resolve().parent
EXPECTED="f3933c8b72049911f363d11503294f50b21b5ea7ef419cfc9f1e7be976fd1350"
def main():
    p=argparse.ArgumentParser();p.add_argument("--bf",type=Path,required=True);p.add_argument("--name",required=True)
    p.add_argument("--out",type=Path,required=True);args=p.parse_args()
    if args.out.exists():raise FileExistsError(args.out)
    digest=hashlib.sha256(args.bf.read_bytes()).hexdigest()
    if digest!=EXPECTED:raise ValueError(f"BF provenance mismatch {digest}")
    b=np.load(args.bf);time=float(b['time'])
    if abs(time-.4)>1e-8:raise ValueError("Not the stored BF t=.4 reference")
    path=HERE/'results'/args.name
    if args.name=='E2':
        cfg=dict(degree=8,pdegree=6,modes=16)
        sol=np.load(HERE/'E2_state.npz')
    else:
        cfg=json.loads((path/'report.json').read_text())['config'];sol=np.load(path/'last.npz')
    O=e.Outer(4,max(16,int(np.ceil(1.5*cfg['degree']))+2),True,cfg['degree'],cfg['pdegree'])
    I=e.rad.Annulus(1.6,cfg['modes'],41)
    assert np.max(abs(sol['xy']-O.P.xy))<1e-13
    s,p0,f=sol['inner_state'],sol['p0'],sol['source'];o=(sol['u'],sol['p'])
    mu,w,wall=b['mu'],b['w'],b['wall'];h=np.sqrt(1-mu**2)
    v,dz,dr=I.values(s,p0,mu,h);pp=v[:,2]-np.average(v[:,2],weights=w)
    sh=dr[:,0]+dz[:,1]
    tz=e.k*(2*mu*dz[:,0]+h*sh)-mu*pp
    tr=e.k*(mu*sh+2*h*dr[:,1])-h*pp
    tn=mu*tz+h*tr;tt=-h*tz+mu*tr
    rw,_=e.a.sp.wall_values(wall,mu,w/w.sum())
    grid,ref,ok=b['grid'],b['data'],b['valid']
    mask=ok&(abs(grid[:,0])<=4)&(grid[:,1]<=4);g=grid[mask];ref=ref[mask]
    inside=np.hypot(*g[:,:2].T)<=I.R;pred=np.zeros((len(g),2))
    pred[inside]=I.values(s,p0,*g[inside,:2].T)[0][:,:2]
    pred[~inside]=O.sample(o,*g[~inside,:2].T)[0][:,:2]
    rms=e.rms
    result={'reference_sha256':digest,'reference_time':time,'candidate_scope':'local steady patch with archived 9R boundary',
        'wall_pressure_BF_relative':rms(pp-rw[:,2],w)/rms(rw[:,2],w),
        'wall_traction_BF_relative':rms(np.c_[tn-rw[:,4],tt-rw[:,3]],w)/rms(rw[:,3:5],w),
        'wall_shear_BF_relative':rms(tt-rw[:,3],w)/rms(rw[:,3],w),
        'wall_normal_RMS':rms(mu*v[:,0]+h*v[:,1],w),'wall_tangential_RMS':rms(-h*v[:,0]+mu*v[:,1],w)}
    for name,sel in [('patch_exterior',g[:,3]>=3),('patch_near_wall',g[:,3]==1)]:
        result[name+'_relative']=rms(pred[sel]-ref[sel,:2],g[sel,2])/rms(ref[sel,:2],g[sel,2])
        result[name+'_samples']=int(sel.sum())
    result['Cd_pressure']=float(8*np.average(-pp*mu,weights=w))
    result['Cd_viscous']=float(8*np.average(e.k*(2*mu*dz[:,0]+h*sh),weights=w))
    result['Cd_total']=result['Cd_pressure']+result['Cd_viscous']
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result)
if __name__=='__main__':main()
