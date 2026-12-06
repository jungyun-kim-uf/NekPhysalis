#!/usr/bin/env python3
"""Re-evaluate saved local solutions and set a physical gate. Never writes CFD inputs."""
import argparse,json
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from interface_Y import a, RI, Q, A, k, ring, split, polynomial_correction, norm
import NekPhysalis_stage9V_verify_32 as verify
def run(args):
    src,_,bf,com=verify.verify_base(args.base)
    P=a.Patch();n=P.n
    c0=com[20000];f=a.sp.Field(src/'set0.f00002');base=f.affine_sample(P.xy)[:,:3]
    rpt=json.loads((args.run/'report.json').read_text())
    mu,w=ring(RI,64);r=np.sqrt(1-mu*mu)
    L,Lz,Lr=a.exact(RI*mu,RI*r,c0)
    bv,bz,br=P.sample(base,RI*mu,RI*r)
    def mismatch(v,dz,dr,L,Lz,Lr):
        p=v[:,2]-L[:,2];p-=np.average(p,weights=w)
        z=dz-Lz;rr=dr-Lr
        t=np.c_[k*(2*mu*z[:,0]+r*(rr[:,0]+z[:,1]))-mu*p,k*(mu*(rr[:,0]+z[:,1])+2*r*rr[:,1])-r*p]
        rms=lambda x:float(np.sqrt(np.average(np.sum(x*x,axis=1),weights=w)))
        return rms(v[:,:2]-L[:,:2]),rms(t)
    vu,tr=mismatch(bv,bz,br,L,Lz,Lr)
    parts=[];ss=ww=0.
    for e in P.els:
        z,r0,wt=split(e,RI,32);B,Z,R=P.basis(e,z,r0);ids=e['ids']
        v=base[ids];div=Z@v[:,0]+R@v[:,1]+(B@v[:,1])/r0
        ss+=wt@(div*div);ww+=wt.sum();parts.append((z,r0,wt,B,ids))
    baseline={'interface_velocity_RMS':vu,'interface_traction_jump_gauge_free_RMS':tr,
              'same_outer_domain_divergence_RMS_s_inv':float(np.sqrt(ss/ww)/A)}
    with np.load(bf) as b:
        grid,data,valid=b['grid'],b['data'],b['valid'];sel=valid&(grid[:,3]==1)
        g=grid[sel];ref=data[sel,:2]
        v=P.sample(base,*g[:,:2].T)[0][:,:2]
        rmsrel=lambda x,y:float(np.sqrt(np.average(np.sum((x-y)**2,axis=1),weights=g[:,2])/np.average(np.sum(y*y,axis=1),weights=g[:,2])))
        baseline['raw_near_wall_BF_relative']=rmsrel(v,ref)
    # Re-evaluate pressure error using two-pass centered norm, not subtracting
    # two large squared quantities. Compare reference only for manufactured cases.
    cases={}
    for name,info in rpt['cases'].items():
        fn=args.run/(name+'.npz')
        if not fn.exists():continue
        with np.load(fn) as d:u,p,c=[d[x] for x in ['residual_u','residual_p','coeff']]
        fld=np.c_[u[:n],u[n:],p]
        if name!='Y3_ACTUAL_NS_LIVE':
            refc=c0.copy()
            if name in ('Y0_HN1_STOKES_FIXED','Y2B_NONZERO_STOKES_LIVE'):refc[2:]=0
            errs=[];ws=[]
            for z,r0,wt,B,ids in parts:
                pv=(B@fld[ids])[:,2]+a.exact(z,r0,c)[0][:,2]-a.exact(z,r0,refc)[0][:,2]
                if name=='Y2B_NONZERO_STOKES_LIVE':pv-=polynomial_correction(z,r0)[0][:,2]
                errs.append(pv);ws.append(wt)
            pv=np.concatenate(errs);wt=np.concatenate(ws)
            cases[name]={'stable_centered_pressure_RMS_Pa':float(np.sqrt(np.average((pv-np.average(pv,weights=wt))**2,weights=wt)))}
        else:
            checks={'algebraic':info.get('status')=='converged' and info.get('residual',1)<1e-9,
                'matching':info.get('extraction_relative',1)<1e-8,
                'hybrid_near_wall':info.get('hybrid_near_wall_BF_relative',1)<=.005,
                'analytical_wall_pressure':info.get('analytical_wall_BF_pressure_relative',1)<=.01,
                'analytical_wall_traction':info.get('analytical_wall_BF_traction_relative',1)<=.01,
                'interface_velocity':info.get('interface_velocity_RMS',1)<=1e-4,
                'interface_traction_nonworse':info.get('interface_traction_jump_gauge_free_RMS',1)<=baseline['interface_traction_jump_gauge_free_RMS'],
                'physical_divergence_nonworse':info.get('physical_divergence_RMS_s_inv',1)<=baseline['same_outer_domain_divergence_RMS_s_inv'],
                'raw_SEM_wall_defined':False}
            cases[name]={'checks':checks,'local_screen_pass':all(checks.values())}
    out={'baseline':baseline,'cases':cases,'production_ready':False,
         'decision':'STOP_NO_GLOBAL_CFD' if not cases.get('Y3_ACTUAL_NS_LIVE',{}).get('local_screen_pass',False) else 'LOCAL_SCREEN_ONLY'}
    (args.run/'physical_gate.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);p.add_argument('--run',type=Path,required=True);p.add_argument('--threads',type=int,default=32)
    q=p.parse_args()
    with threadpool_limits(limits=q.threads):run(q)
