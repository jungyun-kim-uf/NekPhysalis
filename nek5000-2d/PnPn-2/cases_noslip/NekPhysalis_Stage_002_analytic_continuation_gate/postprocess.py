#!/usr/bin/env python3
"""Stage001 read-only matched-time BF/U20 checkpoint audit. No Nek time advance.
Uses the inspected U20 verification Field and bf_surface functions from the pinned
Git commit. Pressure here is the saved output interpolant, not native GL DOFs.
"""
import argparse, importlib.util, json, hashlib, csv
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
A=.005; U=1.; RHO=1.; VISC=.0001

def coordinate_tol(expected):
    # Only stored geometry/point-location checks, not physical acceptance gates.
    # BF output coordinates include binary32 rounding (~1.43e-8 at z=-.36).
    x=np.asarray(expected,float)
    return np.maximum(1e-6*A,2*np.abs(np.spacing(np.abs(x).astype(np.float32))))

def load_module(path):
    spec=importlib.util.spec_from_file_location('u20baseline',path); mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);return mod

def basis(x,p):
    b=legvander(x,p);d=np.zeros_like(b)
    for k in range(1,p+1):d[:,k]=sum((2*j+1)*b[:,j] for j in range(k-1,-1,-2))
    return b,d

class Uniform:
    def __init__(self,f):
        self.f=f; self.lo=np.array([-72*A,0.]); self.h=A; self.shape=(160,40)
        self.index=np.full(self.shape,-1,int); c=(f.lo+f.hi)/2; ij=np.floor((c-self.lo)/A).astype(int)
        if len(ij)!=6400 or np.any(ij<0) or np.any(ij>=self.shape):raise ValueError('not the U6400 mesh')
        for e,(i,j) in enumerate(ij):
            if self.index[i,j]>=0:raise ValueError('duplicate cell')
            self.index[i,j]=e
        if np.any(self.index<0):raise ValueError('missing cell')
        self.elo=self.lo+ij*A
        x=f.nodes; exp=self.elo[:,None,None,:]+A/2*(np.stack(np.meshgrid(x,x),axis=-1)[None]+1)
        self.affine_max=float(np.max(abs(f.xy-exp)))
        if self.affine_max>1e-7*A:raise ValueError(f'non-affine/output coordinate mismatch: {self.affine_max}')
    def sample(self,xy):
        xy=np.asarray(xy);t=(xy-self.lo)/A
        hi=self.lo+A*np.array(self.shape)
        if np.any(xy < self.lo-coordinate_tol(self.lo)) or np.any(xy>hi+coordinate_tol(hi)):raise ValueError('query outside U20 domain')
        ij=np.clip(np.floor(t).astype(int),0,np.array(self.shape)-1); e=self.index[ij[:,0],ij[:,1]]
        q=2*(xy-self.elo[e])/A-1; bx,dx=basis(q[:,0],self.f.n-1);by,dy=basis(q[:,1],self.f.n-1)
        out=np.empty((len(xy),7)); order=np.argsort(e); es=e[order]; cuts=np.r_[0,np.flatnonzero(np.diff(es))+1,len(es)]
        for a,b in zip(cuts[:-1],cuts[1:]):
            ids=order[a:b];c=self.f.coef[es[a],:,:,2:5]
            out[ids,:3]=np.einsum('ia,ib,abk->ik',by[ids],bx[ids],c,optimize=True)
            out[ids,3:]=np.stack([np.einsum('ia,ib,abk->ik',by[ids],dx[ids],c[:,:,:2],optimize=True),np.einsum('ia,ib,abk->ik',dy[ids],bx[ids],c[:,:,:2],optimize=True)],axis=-1).reshape(-1,4)*2/A
        if not np.isfinite(out).all():raise ValueError('nonfinite uniform samples')
        return out

def bf_volume(f,n):
    x,w=leggauss(n);b,d=basis(x,f.n-1);ww=w[:,None]*w[None,:];pts=[];vals=[];weights=[]; min_jac=np.inf
    for c in f.coef:
        v=np.einsum('ia,jb,abk->ijk',b,b,c,optimize=True); dx=np.einsum('ia,jb,abk->ijk',b,d,c,optimize=True);dy=np.einsum('ia,jb,abk->ijk',d,b,c,optimize=True)
        J=np.stack([dx[...,:2],dy[...,:2]],axis=-1); jac=np.linalg.det(J); min_jac=min(min_jac,float(jac.min()))
        if np.any(jac<=0):raise ValueError('non-positive BF element Jacobian')
        if np.any(v[...,1]<-1e-10*A):raise ValueError('negative BF radial coordinate')
        # d(u_z,u_r)/d(z,r) = d(u_z,u_r)/d(xi,eta) J^-1
        g=np.stack([dx[...,2:4],dy[...,2:4]],axis=-1)@np.linalg.inv(J)
        pts.append(v[...,:2].reshape(-1,2)); vals.append(np.concatenate([v[...,2:5],g.reshape(n,n,4)],axis=-1).reshape(-1,7));weights.append((ww*jac*2*np.pi*v[...,1]).ravel())
    return np.concatenate(pts),np.concatenate(vals),np.concatenate(weights),min_jac

def rms(x,w):
    x=np.asarray(x);return float(np.sqrt(np.average(x*x if x.ndim==1 else (x*x).sum(-1),weights=w)))
def div(v,xy):return v[:,3]+v[:,6]+v[:,1]/xy[:,1]
def region(xy,u,b,w,gauge,bmean,name):
    if not len(w) or np.any(w<=0):raise ValueError('empty or invalid region '+name)
    e=u[:,:2]-b[:,:2]; dp=u[:,2]-b[:,2]-gauge
    return dict(region=name,n=len(w),volume=float(w.sum()),velocity_RMS_Uinf=rms(e,w)/U,velocity_relative_L2=rms(e,w)/rms(b[:,:2],w),axial_RMS_Uinf=rms(e[:,0],w)/U,radial_RMS_Uinf=rms(e[:,1],w)/U,pressure_gf_RMS=rms(dp,w),pressure_gf_relative_L2=rms(dp,w)/max(rms(b[:,2]-bmean,w),1e-30),SEM_div_RMS_a_Uinf=rms(div(u,xy),w)*A/U,BF_div_RMS_a_Uinf=rms(div(b,xy),w)*A/U)

def shell(bf,npfield,lo,hi,nr,nmu,gauge,bmean):
    s,wr=leggauss(nr);s=(lo+hi)/2+(hi-lo)/2*s;wr=wr*(hi-lo)/2;m,wm=leggauss(nmu);R,M=np.meshgrid(s,m,indexing='ij');xy=A*np.c_[ (R*M).ravel(),(R*np.sqrt(1-M*M)).ravel()];w=(2*np.pi*A**3*R**2*wr[:,None]*wm[None,:]).ravel()
    b=bf.sample(xy)
    if not np.isfinite(b).all():raise ValueError(f'BF shell uncovered {np.sum(~np.isfinite(b[:,0]))} points')
    return region(xy,npfield.sample(xy),b,w,gauge,bmean,f'shell_{lo:g}_{hi:g}')

def stress(v,n,pgauge):
    g=v[:,3:].reshape(-1,2,2); p=v[:,2]-pgauge;return np.einsum('nij,nj->ni',VISC*(g+g.transpose(0,2,1))-p[:,None,None]*np.eye(2),n)

def surface(mod,bf,f,nmu,out,gauge):
    m,w=leggauss(nmu);n=np.c_[m,np.sqrt(1-m*m)];t=np.c_[-n[:,1],n[:,0]];xy=A*n;v=f.sample(xy);un=(v[:,:2]*n).sum(1);ut=(v[:,:2]*t).sum(1)
    bp,b,bn,ids,off=mod.bf_surface(bf,A,0.,m);sv=f.sample(bp);bt=np.c_[-bn[:,1],bn[:,0]]
    # Same gauge for raw traction: BF surface mean defines zero; SEM relative
    # gauge is the independently measured common whole-domain pressure shift.
    # Also report surface-mean gauge-free pressure/traction comparison.
    b0=np.average(b[:,2],weights=w);s0=np.average(sv[:,2],weights=w)
    bs=stress(b,bn,b0);ns=stress(sv,bn,s0); tr=ns-bs
    bsh=(bs*bt).sum(1);nsh=(ns*bt).sum(1)
    scale=2*np.pi*A*A; cdscale=.5*RHO*U*U*np.pi*A*A
    def force(x,norm):
        p=x[:,2]-np.average(x[:,2],weights=w); total=stress(x,norm,np.average(x[:,2],weights=w));pcd=scale*np.sum(w*(-p*norm[:,0]))/cdscale;vcd=scale*np.sum(w*(total[:,0]+p*norm[:,0]))/cdscale;return [float(pcd),float(vcd),float(pcd+vcd)]
    # Both use nominal sphere dS. BF face offset documented below.
    ff=force(v,n);bb=force(b,bn)
    dense=np.linspace(0,np.pi,8193);dn=np.c_[np.cos(dense),np.sin(dense)];dv=f.sample(A*dn);du=(dv[:,:2]*dn).sum(1);dt=(dv[:,:2]*np.c_[-dn[:,1],dn[:,0]]).sum(1)
    np.savetxt(out/'surface.csv',np.c_[m,w,xy/A,un,ut,v[:,2],sv[:,2]-s0,b[:,2]-b0,nsh,bsh,(ns*bn).sum(1),(bs*bn).sum(1)],delimiter=',',header='mu,weight,z_a,r_a,Un,Ut,SEM_p_exact_wall,SEM_p_at_BF_gf,BF_p_gf,SEM_shear,BF_shear,SEM_normal_traction,BF_normal_traction',comments='')
    return dict(nmu=nmu,Un_RMS_Uinf=rms(un,w)/U,Ut_RMS_Uinf=rms(ut,w)/U,Un_sample_max_Uinf=float(np.max(abs(du))/U),Ut_sample_max_Uinf=float(np.max(abs(dt))/U),net_flux=float(scale*(w@un)),abs_flux=float(scale*(w@abs(un))),surface_pressure_relative_L2=rms((sv[:,2]-s0)-(b[:,2]-b0),w)/rms(b[:,2]-b0,w),surface_traction_relative_L2=rms(tr,w)/rms(bs,w),surface_shear_relative_L2=rms(nsh-bsh,w)/rms(bsh,w),common_volume_gauge_traction_relative_L2=rms(stress(sv,bn,b0+gauge)-bs,w)/rms(bs,w),BF_wall_speed_RMS_Uinf=rms(b[:,:2],w)/U,BF_face_max_offset_a=float(max(abs(off))),SEM_Cd_pressure_viscous_total=ff,BF_Cd_pressure_viscous_total=bb,force_note='nominal sphere area; BF geometry offset reported; signed force normal points solid to fluid; no Lamb/CV force recomputation')

def main():
    p=argparse.ArgumentParser();p.add_argument('--baseline-module',required=True,type=Path);p.add_argument('--root',required=True,type=Path);p.add_argument('--bf',required=True,type=Path);p.add_argument('--order',type=int,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--field',default='set0.f00002');p.add_argument('--bf-field',default='set0.f00004');p.add_argument('--nq',nargs='+',type=int,default=[16,32]);p.add_argument('--shell-nr',nargs='+',type=int,default=[16,24]);p.add_argument('--shell-nmu',nargs='+',type=int,default=[96,192]);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    mod=load_module(a.baseline_module);case=mod.locate(a.root,a.order);npf=mod.field(case,a.field);bf=mod.field(a.bf,a.bf_field)
    if npf.n!=a.order+1 or bf.n!=25:raise ValueError('P mismatch')
    if abs(npf.time-bf.time)>1e-9 or abs(npf.time-.4)>1e-9:raise ValueError(f'matched t=.4 required; actual NP={npf.time}, BF={bf.time}')
    f=Uniform(npf); rows=[]; gauges=[]; surface_results=[]
    expected_lo=np.array([-72*A,0.]);expected_hi=np.array([88*A,40*A]);bf_bounds=np.array([bf.lo.min(axis=0),bf.hi.max(axis=0)])
    expected_bounds=np.array([expected_lo,expected_hi]); bound_tol=coordinate_tol(expected_bounds)
    if np.any(abs(bf_bounds-expected_bounds)>bound_tol):raise ValueError(f'BF domain bounds differ from U20: {bf_bounds.tolist()} tolerance={bound_tol.tolist()}')
    expected_volume=np.pi*(40*A)**2*(160*A)-4*np.pi*A**3/3
    if len(a.nq)!=len(a.shell_nr) or len(a.nq)!=len(a.shell_nmu):raise ValueError('quadrature lengths must match')
    for nq,nr,nmu in zip(a.nq,a.shell_nr,a.shell_nmu):
        xy,b,w,jac=bf_volume(bf,nq);s=np.linalg.norm(xy,axis=1)/A
        if np.any(s<1-1e-6):raise ValueError('BF volume quadrature inside nominal particle')
        if abs(w.sum()-expected_volume)/expected_volume>1e-5:raise ValueError('BF total volume differs from expected common domain')
        v=f.sample(xy);g=float(np.average(v[:,2]-b[:,2],weights=w));bmean=float(np.average(b[:,2],weights=w));gauges.append(dict(nq=nq,shift=g,BF_mean=bmean,min_jac=jac,total_volume=float(w.sum()),min_s_a=float(s.min())))
        for name,mask in [('all',np.ones(len(w),bool)),('exterior',s>=2),('wake', (xy[:,0]/A>=1)&(xy[:,0]/A<=20)&(xy[:,1]/A<=4))]:
            rows.append(dict(nq=nq,**region(xy[mask],v[mask],b[mask],w[mask],g,bmean,name)))
        for lo,hi in [(1,1.14),(1.14,2)]:rows.append(dict(nq=nq,**shell(bf,f,lo,hi,nr,nmu,g,bmean)))
        so=a.out/f'surface_n{nmu}';so.mkdir();surface_results.append(surface(mod,bf,f,nmu,so,g));print('P',a.order,'quadrature',nq,'done',flush=True)
    with (a.out/'volume.csv').open('w') as fp:
        cw=csv.DictWriter(fp,fieldnames=rows[0].keys());cw.writeheader();cw.writerows(rows)
    (a.out/'report.json').write_text(json.dumps(dict(P=a.order,NP_path=str(npf.path),BF_path=str(bf.path),NP_step=npf.step,BF_step=bf.step,time=npf.time,affine_max=f.affine_max,baseline_module_sha256=hashlib.sha256(a.baseline_module.read_bytes()).hexdigest(),BF_bounds=bf_bounds.tolist(),BF_bounds_tol=bound_tol.tolist(),expected_volume=expected_volume,gauges=gauges,surface=surface_results,limitations=['saved output pressure, not native pressure DOFs','reference temporal/spatial uncertainty remains','quadrature-refined diagnostics, not pass declaration','no new CFD trajectory','no exact global maximum proof']),indent=2))
if __name__=='__main__':main()
