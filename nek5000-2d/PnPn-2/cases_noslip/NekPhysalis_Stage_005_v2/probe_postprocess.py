#!/usr/bin/env python3
"""Actual checkpoint diagnostics for the short cold-start CFD probe (not BF).
Read raw SEM velocity/output pressure. No wall overwrite, no Lamb reconstruction
used in reported actual error. All output is read-only relative to Nek fields.
"""
import argparse,json,csv,hashlib,traceback
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from postprocess import load_module,Uniform,A,U,RHO,VISC,rms,stress,div

def snapshot(mod,case,p,field,out):
    f=mod.field(case,field.name)
    if f.n!=p+1:raise ValueError('field degree mismatch')
    unif=Uniform(f);out.mkdir();mu,w=leggauss(768);n=np.c_[mu,np.sqrt(1-mu*mu)];t=np.c_[-n[:,1],n[:,0]];xy=A*n;v=unif.sample(xy);un=np.sum(v[:,:2]*n,axis=1);ut=np.sum(v[:,:2]*t,axis=1)
    th=np.linspace(1e-8,np.pi-1e-8,8193);dn=np.c_[np.cos(th),np.sin(th)];dv=unif.sample(A*dn);du=np.sum(dv[:,:2]*dn,axis=1);dt=np.sum(dv[:,:2]*np.c_[-dn[:,1],dn[:,0]],axis=1)
    pmean=np.average(v[:,2],weights=w);tr=stress(v,n,pmean);shear=np.sum(tr*t,axis=1);tn=np.sum(tr*n,axis=1)
    np.savetxt(out/'surface.csv',np.c_[mu,w,un,ut,v[:,2]-pmean,shear,tn,div(v,xy)*A/U],delimiter=',',header='mu,weight,Un,Ut,p_gf,shear,normal_traction,div_a_Uinf',comments='')
    # Same physical ring coordinates in all cases; no BF available at these short times.
    all_rings=[]
    for s in [1.,1.001,1.005,1.01,1.02,1.05,1.1,1.14,1.2,1.3,1.5,2.,3.]:
        a=unif.sample(A*s*n);ap=a[:,2]-np.average(a[:,2],weights=w);all_rings.append(np.c_[np.full(len(mu),s),mu,w,a[:,:2],ap,div(a,A*s*n)*A/U])
    np.savetxt(out/'rings.csv',np.concatenate(all_rings),delimiter=',',header='s_a,mu,weight,Uz,Ur,p_gf,div_a_Uinf',comments='')
    # Common near-wall shell and exterior sample grid for paired comparisons.
    sx,sw=leggauss(24);ss=1+.07*(sx+1);m,mw=leggauss(192);S,M=np.meshgrid(ss,m,indexing='ij');q=A*np.c_[(S*M).ravel(),(S*np.sqrt(1-M*M)).ravel()];ww=(S*S*sw[:,None]*mw[None,:]).ravel();shell=unif.sample(q);zz,rr=np.meshgrid(np.linspace(-5,10,121),np.linspace(.025,5,100));ext=A*np.c_[zz.ravel(),rr.ravel()];ext=ext[np.linalg.norm(ext,axis=1)>=2*A];ev=unif.sample(ext)
    np.savez_compressed(out/'samples.npz',shell_xy=q,shell_w=ww,shell=shell,ext_xy=ext,ext=ev,ext_w=ext[:,1])
    # Native node values are recovered by source-verified GLJ/GLL transform.
    nx,nu,_=mod.native_arrays(f,A);mask=np.linalg.norm(nx,axis=-1)<A*(1-1e-9);max_inside=float(np.max(np.linalg.norm(nu[mask],axis=1))/U) if mask.any() else None
    scale=2*np.pi*A*A;cdscale=.5*RHO*U*U*np.pi*A*A;pcd=scale*np.sum(w*(-(v[:,2]-pmean)*n[:,0]))/cdscale;vcd=scale*np.sum(w*(tr[:,0]+(v[:,2]-pmean)*n[:,0]))/cdscale
    return dict(step=f.step,time=f.time,file=field.name,sha256=hashlib.sha256(field.read_bytes()).hexdigest(),Un_RMS=rms(un,w)/U,Ut_RMS=rms(ut,w)/U,Un_sample_max=float(max(abs(du))/U),Ut_sample_max=float(max(abs(dt))/U),net_flux_normalized=float(w@un/(2*U)),absolute_flux_normalized=float(w@abs(un)/(2*U)),surface_div_RMS_a_Uinf=rms(div(v,xy),w)*A/U,near_shell_div_RMS_a_Uinf=rms(div(shell,q),ww)*A/U,exterior_sample_div_RMS_a_Uinf=rms(div(ev,ext),ext[:,1])*A/U,native_interior_max_Uinf=max_inside,raw_surface_Cd_pressure=float(pcd),raw_surface_Cd_viscous=float(vcd),raw_surface_Cd_total=float(pcd+vcd),affine_max=unif.affine_max)
def main():
    p=argparse.ArgumentParser();p.add_argument('--case',required=True,type=Path);p.add_argument('--baseline-module',required=True,type=Path);a=p.parse_args();case=a.case.resolve();meta=json.loads((case/'CASE_META.json').read_text());mod=load_module(a.baseline_module);out=case/'probe_metrics';out.mkdir(exist_ok=False);rows=[];errors=[]
    for f in sorted(case.glob('set0.f[0-9][0-9][0-9][0-9][0-9]')):
        try:rows.append(snapshot(mod,case,meta['P'],f,out/f.name))
        except Exception as e:errors.append({'file':str(f),'error':str(e),'traceback':traceback.format_exc()})
    (out/'report.json').write_text(json.dumps(dict(meta=meta,fields=rows,errors=errors,final_step_present=any(x['step']==meta['numSteps'] for x in rows),scope='actual cold-start numerical fields; no independent BF comparison at short time'),indent=2))
    if not rows or errors or not any(x['step']==meta['numSteps'] for x in rows):raise SystemExit('incomplete probe; inspect report.json')
if __name__=='__main__':main()
