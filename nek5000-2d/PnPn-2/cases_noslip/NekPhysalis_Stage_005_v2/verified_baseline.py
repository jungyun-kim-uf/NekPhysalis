#!/usr/bin/env python3
"""NekPhysalis PNPN-2 baseline verification, release 1.0.0 (Python >=3.9).
Single-file successor to V4.1 (field/diagnostic) and V4.2 (Stage38).
Dependencies: numpy scipy pandas matplotlib pymech==2.0.1.
Usage: python NekPhysalis_baseline_verification.py --root . --out BASELINE_FINAL
Read-only inputs; new output directory required. No solver changes or CFD launches.
Development benchmark is distinct from publication validation. Review flags require
independent evidence; no-slip at the exact Lamb surface is not tested by Stage38.
Native geometric-node RMS is distinct from diagnostic mask RMS and volume RMS.
All tolerance defaults are proposed audit thresholds, not theoretical error bounds.
"""
import argparse, json, hashlib, re, traceback, difflib, sys, platform
from importlib.metadata import version, PackageNotFoundError
from pathlib import Path
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import leggauss, legvander, legder, legval, Legendre

ORDERS=(3,5,6,8,10,12)
RADII=(1,1.001,1.005,1.01,1.02,1.05,1.075,1.10,1.14,1.20,1.30,1.50)
KEY=['step','rank','local_element','i','j','k']
def rms(x,w=None):
    x=np.asarray(x,float)
    if not np.all(np.isfinite(x)) or not x.size: raise ValueError("empty/nonfinite RMS")
    q=x*x if x.ndim==1 else np.sum(x*x,axis=-1)
    return float(np.sqrt(np.average(q,weights=w)))
def rel(x,y,w=None):
    return rms(np.asarray(x)-y,w)/max(rms(y,w),1e-30)
def gf(p,w=None): return p-np.average(p,weights=w)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def table(p,names=None):
    if names is None: return pd.read_csv(p,sep=r'\s+',comment='#',header=None)
    return pd.read_csv(p,sep=r'\s+',comment='#',header=None,names=names)
HIST='step time dt Fz_legacy coeff_resid cage_u_res cage_p_res div_norm P10_active Phi10_active CFL P10_raw Phi10_raw'.split()
SIG=['step','time','Unorm','PmfNorm']+[f'P{i}' for i in range(1,9)]+[f'Phi{i}' for i in range(1,9)]
def hist(p): return table(p/'stage37_convergence_history.dat',HIST)
def sig(p): return table(p/'stage35AD_signature.dat',SIG)
def at(d,step):
    x=d[d.step==step]
    if len(x)!=1: raise ValueError(f"expected one row at step {step}, got {len(x)}")
    return x.iloc[0]
def gll(n):
    return np.r_[-1.,Legendre.basis(n-1).deriv().roots(),1.]
def global_ids(data):
    """Pymech readnek: elem[global_id-1]; elmap is file order."""
    ids=np.asarray(data.elmap,dtype=int)
    n=len(data.elem)
    if len(ids)!=n or not np.array_equal(np.sort(ids),np.arange(1,n+1)):
        raise ValueError("incomplete or invalid global element map")
    return np.arange(1,n+1)


def glj(n):
    from scipy.special import roots_jacobi
    return np.r_[-1., roots_jacobi(n-2,1,2)[0], 1.]

def native_arrays(f,a):
    """prepost_map(0) maps y and velocity GLJ -> GLL on ifrzer elements.
    Recover native values by polynomial evaluation, not nearest output node.
    x is not transformed by prepost_map; retain native x array.
    Axis face is required at eta=-1 (Nek axis convention).
    """
    xy=getattr(f,"raw_xy",f.xy).copy(); u=f.u.copy()
    tol=max(a*1e-9,1e-13)
    axis=np.max(np.abs(xy[:,0,:,1]),axis=1)<=tol
    other=np.max(np.abs(xy[:,-1,:,1]),axis=1)<=tol
    if np.any(other): raise ValueError("axis at eta=+1; inspect element orientation")
    J=legvander(glj(f.n),f.n-1)@f.inv
    xy[axis,:,:,1]=np.einsum('ij,ejk->eik',J,xy[axis,:,:,1])
    u[axis]=np.einsum('ij,ejkc->eikc',J,u[axis])
    return xy,u,axis

class Field:
    """2D tensor-product spectral interpolation. x=axis, y=radial.
    Field pressure is the OUTPUT representation, not native GL pressure DOFs.
    """
    def __init__(self,path,coords=None):
        from pymech.neksuite import readnek
        from scipy.spatial import cKDTree
        self.path=Path(path)
        f=readnek(str(path))
        if not hasattr(f,'elem') or f.ndim!=2: raise ValueError("not a readable 2D field")
        if f.var[1]<2 or f.var[2]<1: raise ValueError("velocity/pressure missing")
        self.step=int(f.istep); self.time=float(f.time)
        self.n=int(f.lr1[0])
        if int(f.lr1[1])!=self.n or int(f.lr1[2])!=1: raise ValueError("unexpected grid")
        # readnek stores elem[global_id-1], not elem[file_position].
        self.ids=global_ids(f)
        self.file_map=np.asarray(f.elmap,dtype=int)
        if f.var[0]<2:
            if coords is None: raise ValueError("coordinates absent; supply coordinate field")
            c=readnek(str(coords))
            if c.var[0]<2 or tuple(c.lr1)!=tuple(f.lr1): raise ValueError("coordinate field mismatch")
            if not np.array_equal(global_ids(c),self.ids): raise ValueError("coordinate element set mismatch")
            pos=[e.pos[:2,0] for e in c.elem]
            self.coordinate_path=str(coords)
        else:
            pos=[e.pos[:2,0] for e in f.elem]
            self.coordinate_path=str(path)
        self.xy=np.asarray(pos).transpose(0,2,3,1)
        self.u=np.asarray([e.vel[:2,0] for e in f.elem]).transpose(0,2,3,1)
        self.p=np.asarray([e.pres[0,0] for e in f.elem])
        if not all(np.isfinite(x).all() for x in (self.xy,self.u,self.p)): raise ValueError("nonfinite field")
        self.nodes=gll(self.n)
        self.inv=np.linalg.inv(legvander(self.nodes,self.n-1))
        # prepost_map transforms ym1, vx, vy, but not xm1. Put xm1 on the
        # same output grid for physical interpolation, preserving raw xm1.
        self.raw_xy=self.xy.copy()
        axis=np.max(np.abs(self.xy[:,0,:,1]),axis=1)<=1e-12
        if np.any(axis):
            J=legvander(self.nodes,self.n-1)@np.linalg.inv(legvander(glj(self.n),self.n-1))
            self.xy[axis,:,:,0]=np.einsum('ij,ejk->eik',J,self.raw_xy[axis,:,:,0])
        self.axis_count=int(axis.sum())
        self.axial_coordinate_remap_max=float(np.max(np.abs(self.xy[...,0]-self.raw_xy[...,0])))
        self.dmat=np.array([[legval(x,legder(np.eye(self.n)[i])) for i in range(self.n)] for x in self.nodes])@self.inv
        self.lo=self.xy.min(axis=(1,2)); self.hi=self.xy.max(axis=(1,2))
        self.center=(self.lo+self.hi)/2
        self.tree=cKDTree(self.center)
        self.search_radius=float(np.max(np.linalg.norm(self.hi-self.lo,axis=1)))*1.15
        self.values=np.concatenate((self.xy,self.u,self.p[...,None]),axis=-1)
        # coefficients in reference eta,xi
        self.coef=np.einsum('aj,ejik,bi->eabk',self.inv,self.values,self.inv,optimize=True)
    def ev(self,e,q):
        x,y=q
        bx=legvander(np.array([x]),self.n-1)[0]; by=legvander(np.array([y]),self.n-1)[0]
        dx=np.zeros(self.n); dy=np.zeros(self.n)
        for k in range(1,self.n):
            dx[k]=sum((2*j+1)*bx[j] for j in range(k-1,-1,-2))
            dy[k]=sum((2*j+1)*by[j] for j in range(k-1,-1,-2))
        c=self.coef[e]
        val=np.einsum('a,b,abk->k',by,bx,c)
        grad=np.stack([np.einsum('a,b,abk->k',by,dx,c),np.einsum('a,b,abk->k',dy,bx,c)],axis=1)
        return val,grad
    def sample(self,points):
        out=np.full((len(points),7),np.nan)
        for i,pt in enumerate(points):
            candidates=self.tree.query_ball_point(pt,self.search_radius)
            candidates=sorted(candidates,key=lambda e:np.linalg.norm(self.center[e]-pt))
            for e in candidates:
                size=np.maximum(self.hi[e]-self.lo[e],1e-30)
                if np.any(pt<self.lo[e]-.15*size) or np.any(pt>self.hi[e]+.15*size): continue
                q0=np.clip(2*(pt-self.lo[e])/size-1,-1,1)
                seeds=[q0,np.zeros(2)]
                if self.n>=15:
                    near=np.unravel_index(np.argmin(np.linalg.norm(self.xy[e]-pt,axis=-1)),(self.n,self.n))
                    seeds.append(np.array([self.nodes[near[1]],self.nodes[near[0]]]))
                found=False
                for q in seeds:
                    q=q.copy()
                    for _ in range(35):
                        val,d=self.ev(e,q)
                        err=np.linalg.norm(val[:2]-pt)
                        if err<=max(1e-13,1e-10*np.max(size)): break
                        try: step=np.linalg.solve(d[:2],val[:2]-pt)
                        except np.linalg.LinAlgError: break
                        accepted=False
                        for alpha in (1,.5,.25,.125,.0625):
                            trial=q-alpha*step
                            if np.max(np.abs(trial))>1.5: continue
                            if np.linalg.norm(self.ev(e,trial)[0][:2]-pt)<err:
                                q=trial; accepted=True; break
                        if not accepted: break
                    val,d=self.ev(e,q)
                    if np.max(np.abs(q))<=1+1e-7 and np.linalg.norm(val[:2]-pt)<=max(1e-12,1e-9*np.max(size)):
                        try: grad=d[2:4]@np.linalg.inv(d[:2])
                        except np.linalg.LinAlgError: continue
                        out[i]=np.r_[val[2:5],grad.ravel()]
                        found=True; break
                if found: break
        return out
    def aligned(self,other):
        if self.n!=other.n: raise ValueError("different polynomial orders")
        lookup={int(k):i for i,k in enumerate(other.ids)}
        idx=np.array([lookup[int(k)] for k in self.ids])
        if len(idx)!=len(other.ids): raise ValueError("different element counts")
        delta=float(np.max(np.linalg.norm(self.xy-other.xy[idx],axis=-1)))
        if delta>1e-9: raise ValueError(f"different geometry/order; max coordinate difference={delta:.9g}")
        return idx
    def weights(self):
        w=2/(self.n*(self.n-1)*Legendre.basis(self.n-1)(self.nodes)**2)
        x=self.xy
        dx=np.einsum('ij,eyjk->eyik',self.dmat,x)
        dy=np.einsum('ij,ejxk->eixk',self.dmat,x)
        jac=np.abs(dx[...,0]*dy[...,1]-dx[...,1]*dy[...,0])
        return jac*w[None,:,None]*w[None,None,:]*2*np.pi*np.maximum(x[...,1],0)
def locate(root,order):
    hits=[p.parent for p in root.rglob('stage37_convergence_history.dat')
          if re.search(r'(?:^|[_-])P0*'+str(order)+r'(?:$|[_-])',p.parent.name,re.I)]
    # Prefer the original U20 production case, never a cage/dt experiment.
    production = [p for p in hits if re.fullmatch(
        rf'P0*{order}_U6400_HN3_GL048_S1S1_Q1140_(?:32|64)MPI', p.name, re.I)
        and p.parent.resolve() == root.resolve()]
    if len(production) == 1:
        return production[0]
    if len(hits)!=1: raise ValueError(f"P{order}: {len(hits)} case candidates: {hits}")
    return hits[0]
def field(case,name):
    p=case/name
    if not p.is_file(): raise FileNotFoundError(p)
    c=case/'set0.f00001'
    return Field(p,c if c.exists() else None)
def source_audit(a,b,out):
    rows=[]; diffs=[]
    def files(root):
        return {str(p.relative_to(root)):p for p in root.rglob('*')
                if p.is_file() and (p.suffix.lower() in ('.f','.f90','.h','.c','.inc','.usr','.par','.rea','.re2','.map','.ma2') or p.name in ('SIZE','SIZE.inc','TOTAL','INPUT','SOLN','GEOM','MASS','TOPOL','PARALLEL','NEKUSE','TSTEP','DXYZ','OPCTR','SCRCT','SCRNS','CTIMER','WZ','IXYZ','makefile','makenek'))}
    fa,fb=files(a),files(b)
    for k in sorted(fa.keys()|fb.keys()):
        x,y=fa.get(k),fb.get(k)
        h1=sha(x) if x else ''; h2=sha(y) if y else ''
        rows.append(dict(file=k,baseline_sha256=h1,diagnostic_sha256=h2,status='SAME' if h1==h2 else 'DIFFERENT'))
        if x and y and h1!=h2 and x.suffix.lower() not in ('.re2','.map','.ma2'):
            try: diffs.extend(difflib.unified_diff(x.read_text().splitlines(True),y.read_text().splitlines(True),fromfile='baseline/'+k,tofile='diagnostic/'+k))
            except UnicodeError: pass
    pd.DataFrame(rows).to_csv(out/'source_manifest.csv',index=False)
    (out/'source_diff.patch').write_text(''.join(diffs))
    return len(rows),sum(r['status']!='SAME' for r in rows)
def ring_values(f,a,z0,r,mu,w):
    sn=np.sqrt(1-mu*mu); n=np.stack((mu,sn),axis=1); t=np.stack((-sn,mu),axis=1)
    pts=np.stack((z0+a*r*mu,a*r*sn),axis=1)
    v=f.sample(pts)
    if not np.isfinite(v).all(): raise ValueError(f"{f.path}: failed ring s/a={r}, missing={np.sum(~np.isfinite(v[:,0]))}")
    return pts,v,n,t
def bf_surface(f,a,z0,mu):
    """Evaluate actual sphere-like mesh faces, not extrapolation.
    Select faces whose GLL nodes lie on the prescribed sphere.
    Reject missing or ambiguous angles; log geometric offset.
    """
    from scipy.optimize import brentq
    center=np.array([z0,0.])
    faces=[]
    from collections import Counter
    def edgekey(xy):
        return tuple(sorted(tuple(np.rint(p/(a*1e-8)).astype(np.int64)) for p in xy[[0,-1]]))
    counts=Counter()
    for e in range(len(f.ids)):
        for axis in (0,1):
            for ix in (0,-1):
                xy=f.xy[e,:,ix] if axis==0 else f.xy[e,ix,:]
                counts[edgekey(xy)]+=1
    for e in range(len(f.ids)):
        for axis in (0,1):
            for side in (-1.,1.):
                ix=0 if side<0 else -1
                xy=f.xy[e,:,ix] if axis==0 else f.xy[e,ix,:]
                rad=np.linalg.norm(xy-center,axis=1)
                if counts[edgekey(xy)]!=1 or np.max(np.abs(rad[[0,-1]]/a-1))>1e-3 or np.max(np.abs(rad/a-1))>0.05: continue
                ang=np.arctan2(xy[:,1],xy[:,0]-z0)
                if np.min(xy[:,1]) < -1e-5*a or abs(ang[-1]-ang[0])<1e-8: continue
                faces.append((e,axis,side,min(ang[0],ang[-1]),max(ang[0],ang[-1])))
    if not faces: raise ValueError("no sphere-like BF mesh faces found; verify geometry and BCs")
    pts=[]; vals=[]; normals=[]; ids=[]; offsets=[]
    for m in mu:
        theta=np.arccos(m)
        hits=[]
        for e,axis,side,lo,hi in faces:
            if theta<lo-1e-10 or theta>hi+1e-10: continue
            def ref(t): return (side,t) if axis==0 else (t,side)
            def fun(t):
                xy=f.ev(e,ref(t))[0][:2]-center
                return np.arctan2(max(0.,xy[1]),xy[0])-theta
            l,h=fun(-1),fun(1)
            if abs(l)<1e-12: root=-1.
            elif abs(h)<1e-12: root=1.
            elif l*h>0: continue
            else: root=brentq(fun,-1,1,xtol=1e-13)
            val,d=f.ev(e,ref(root))
            g=d[2:4]@np.linalg.inv(d[:2])
            radial=val[:2]-center
            off=np.linalg.norm(radial)/a-1
            tangent=d[:2,1-axis]; normal=np.array([tangent[1],-tangent[0]])
            normal/=np.linalg.norm(normal)
            if np.dot(normal,radial)<0: normal=-normal
            hits.append((val[:2],np.r_[val[2:5],g.ravel()],normal,int(f.ids[e]),off))
        if len(hits)!=1: raise ValueError(f"BF surface theta={theta}: {len(hits)} candidate faces")
        pt,val,normal,eid,off=hits[0]
        if abs(off)>0.05: raise ValueError("BF surface geometric deviation too large")
        pts.append(pt); vals.append(val); normals.append(normal); ids.append(eid); offsets.append(off)
    return np.array(pts),np.array(vals),np.array(normals),np.array(ids),np.array(offsets)

def stress(v,n,t,visc,w):
    p=gf(v[:,2],w); grad=v[:,3:].reshape(-1,2,2)
    S=visc*(grad+grad.transpose(0,2,1))-p[:,None,None]*np.eye(2)
    tr=np.einsum('nij,nj->ni',S,n)
    return np.sum(tr*n,axis=1),np.sum(tr*t,axis=1)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=Path('.'))
    ap.add_argument('--diag',type=Path)
    ap.add_argument('--bf',type=Path)
    ap.add_argument('--bf-field',default='set0.f00004')
    ap.add_argument('--field',default='set0.f00004')
    ap.add_argument('--out',type=Path,default=Path('BASELINE_FINAL'))
    ap.add_argument('--step',type=int,default=40000)
    ap.add_argument('--a',type=float,default=.005,help='particle radius in actual field coordinates, required for geometry checks')
    ap.add_argument('--z0',type=float,default=0.)
    ap.add_argument('--Uinf',type=float,default=1.)
    ap.add_argument('--viscosity',type=float,default=.0001,help='dynamic viscosity in consistent field units (required for stress)')
    ap.add_argument('--rho',type=float,default=1.)
    ap.add_argument('--n-angle',type=int,default=96)
    ap.add_argument('--n-radius',type=int,default=24)
    ap.add_argument('--repro-tol',type=float,default=1e-3)
    ap.add_argument('--node-tol',type=float,default=1e-6)
    ap.add_argument('--final-cage-tol',type=float,default=1e-6)
    ap.add_argument('--pressure-tol',type=float,default=1e-6,help='absolute pressure units, not normalized')
    ap.add_argument('--expected-diag-ranks',type=int,default=8)
    ap.add_argument('--mpi-log',type=Path,help='actual diagnostic stdout/Slurm log for provenance review')
    ap.add_argument('--bf-reviewed',action='store_true',help='manual review of BF convergence, physical conditions and field time completed')
    ap.add_argument('--case-reviewed',action='store_true',help='manual review of actual case inputs and MPI provenance completed')
    ap.add_argument('--baseline-core',type=Path)
    ap.add_argument('--diag-core',type=Path)
    ap.add_argument('--source-reviewed',action='store_true',help='ONLY after manual review of actual compiled source and build provenance')
    ap.add_argument('--lamb-csv',type=Path,help='optional exact-source reconstruction CSV: P,step,s_a,z_a,R_a,uz,ur,p (physical units); optional tn,tt (gauge-free with same convention)')
    ap.add_argument('--lamb-reviewed',action='store_true',help='confirm exact source, phase and coverage of Lamb CSV')
    ap.add_argument('--diagnostic-only',action='store_true',help='analyze existing diagnostic archive extracted into --diag')
    ap.add_argument('--stage38-only',action='store_true',help='only compare logged Stage38 samples with BF; does not certify complete baseline')
    ap.add_argument('--self-test',action='store_true')
    args=ap.parse_args()
    if args.self_test: selftest(); stage38_selftest(); return
    args.root=args.root.resolve()
    if args.expected_diag_ranks<1: ap.error('invalid MPI rank count')
    if args.diag is None: args.diag=args.root.parent/'NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_8MPI'
    if args.bf is None: args.bf=Path('/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re100_P_24')
    args.bf=args.bf.resolve()
    if args.baseline_core is None: args.baseline_core=args.root/'P06_U6400_HN3_GL048_S1S1_Q1140_32MPI/.nek_uniformmesh/core'
    args.diag=args.diag.resolve()
    args.baseline_core=args.baseline_core.resolve()
    if args.diag_core is None: args.diag_core=args.diag/'.nek_uniformmesh/core'
    args.diag_core=args.diag_core.resolve()
    if args.stage38_only:
        if args.diagnostic_only: ap.error('incompatible modes')
        if args.a<=0 or args.Uinf<=0: ap.error('invalid scales')
        cases={n:locate(args.root,n) for n in ORDERS}
        bf=field(args.bf,args.bf_field)
        out=args.out; out.mkdir(parents=True,exist_ok=False)
        write_manifest(out,args)
        checks=[]
        def record(name,status,detail):
            checks.append(dict(check=name,status=status,detail=str(detail)))
            print(f'[{status}] {name}: {detail}',flush=True)
        stage38_audit(cases,bf,args,out,record)
        pd.DataFrame(checks).to_csv(out/'stage38_status.csv',index=False)
        summarize(out,args,checks,partial=True)
        print('STAGE38_ONLY_NOT_FULL_CLOSURE')
        return
    if not args.diagnostic_only:
        for path in (args.diag/'Q6_DIAGNOSTIC_ANALYSIS/Q6diag_velocity_phase_metrics.csv',
                     args.diag/'stage37_convergence_history.dat',args.diag/args.field,
                     args.baseline_core/'induct.f',args.diag_core/'induct.f'):
            if not path.is_file(): ap.error(f'required input missing: {path}; supply explicit --diag and core paths')

    if args.Uinf<=0 or (args.a is not None and args.a<=0) or args.n_angle<4 or args.n_radius<4: ap.error("invalid scales or quadrature")
    out=args.out; out.mkdir(parents=True,exist_ok=False)
    write_manifest(out,args)
    checks=[]
    def record(name,status,detail):
        checks.append(dict(check=name,status=status,detail=str(detail)))
        print(f'[{status}] {name}: {detail}',flush=True)
    def run(name,fn):
        try: return fn()
        except Exception as e:
            record(name,'BLOCKED',f'{type(e).__name__}: {e}')
            with (out/'errors.log').open('a') as h: h.write(name+'\n'+traceback.format_exc()+'\n')
            return None
    diag=args.diag or args.root.parent/'NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_64MPI'
    d=diag/'Q6_DIAGNOSTIC_ANALYSIS'
    def diagnostic():
        v=pd.read_csv(d/'Q6diag_velocity_phase_metrics.csv')
        p=pd.read_csv(d/'Q6diag_pressure_phase_metrics.csv')
        nodes=pd.read_csv(d/'Q6diag_PCORR_actual_node_changes.csv')
        maps=pd.read_csv(d/'Q6diag_actual_velocity_GLL_map.csv')
        if nodes.duplicated(KEY).any(): raise ValueError("duplicate PCORR node records")
        base=maps[maps.step==maps.step.min()].drop(columns=['step'])
        join=['rank','local_element','i','j','k']
        if base.duplicated(join).any(): raise ValueError("duplicate map IDs")
        x=nodes.merge(base[join+['z_a','R_a','s_a','zone']],on=join,how='left',validate='many_to_one',suffixes=('','_map'))
        if x.s_a.isna().any() or (x.zone!=x.zone_map).any(): raise ValueError("map mismatch")
        for phase in ('before','after'):
            u=x[[f'{k}_{phase}' for k in ('uz','ur','uw')]].values
            b=x[[f'{k}_bc_{phase}' for k in ('uz','ur','uw')]].values
            x['r_'+phase]=np.linalg.norm(u-b,axis=1)/args.Uinf
        x['delta_n_Uinf']=np.divide(x.delta_uz*x.z_a+x.delta_ur*x.R_a,x.s_a,out=np.zeros(len(x)),where=x.s_a>0)/args.Uinf
        x['delta_t_Uinf']=np.divide(-x.delta_uz*x.R_a+x.delta_ur*x.z_a,x.s_a,out=np.zeros(len(x)),where=x.s_a>0)/args.Uinf
        x.to_csv(out/'PCORR_nodes_with_coordinates.csv',index=False)
        rows=[]
        for (step,zone),g in x.groupby(['step','zone']):
            rows.append(dict(step=step,zone=zone,n=len(g),before=rms(g.r_before),after=rms(g.r_after),max_after=g.r_after.max(),delta_n=rms(g.delta_n_Uinf),delta_t=rms(g.delta_t_Uinf)))
        h=pd.DataFrame(rows); h.to_csv(out/'PCORR_recomputed.csv',index=False)
        verify=h.merge(v[v.phase=='PCORR_AFTER'],on=['step','zone'],suffixes=('','_log'))
        good=len(verify)==len(h) and np.all(verify.n==verify.n_log) and np.allclose(verify.after,verify.rms_bc_error_Uinf,rtol=1e-6,atol=1e-12)
        record('PCORR node residual recomputation','PASS' if good else 'FAIL','element-local values compared to solver phase summary')
        g=h[(h.step==args.step)&(h.zone==2)].iloc[0]
        gi=h[(h.step==args.step)&(h.zone==1)].iloc[0]
        record('final interior constrained velocity residual','PASS' if gi.after<=args.final_cage_tol else 'FAIL',gi.after)
        record('final cage residual','PASS' if g.after<=args.final_cage_tol else 'FAIL',g.after)
        record('transient cage preservation','OBSERVED',f"peak sampled RMS={h[h.zone==2].after.max():.8g}; known baseline limitation, not closure failure")
        pp=p[(p.step==args.step)&(p.zone==2)&(p.phase=='POST_PLAN3_P')].iloc[0]
        record('pressure gauge-free matching','PASS' if pp.pressure_gaugefree_RMS<=args.pressure_tol else 'FAIL',f"raw={pp.pressure_raw_RMS}, gauge-free={pp.pressure_gaugefree_RMS}; absolute pressure units")
        v.to_csv(out/'velocity_phases.csv',index=False); p.to_csv(out/'pressure_phases.csv',index=False)
        rg=pd.read_csv(d/'Q6diag_stage38_SEM_Lamb_rings.csv'); rg.to_csv(out/'logged_SEM_Lamb_rings.csv',index=False)
        try:
            import matplotlib; matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            fig,ax=plt.subplots()
            for zone,label in ((1,'interior'),(2,'cage')):
                q=h[h.zone==zone]; ax.loglog(q.step,np.maximum(q.after,1e-30),'o-',label=label)
            ax.set(xlabel='Step',ylabel='Post-PCORR RMS / Uinf'); ax.legend(); fig.tight_layout(); fig.savefig(out/'PCORR_history.png',dpi=180); plt.close(fig)
            fig,ax=plt.subplots()
            for st,g in rg.groupby('step'):
                ax.semilogy(g.s_a,np.maximum(g.rms_SEM_Lamb,1e-30),'o-',label=str(st))
            ax.set(xlabel='s/a',ylabel='Logged SEM-Lamb RMS (original units)'); ax.legend(); fig.tight_layout(); fig.savefig(out/'logged_ring_history.png',dpi=180); plt.close(fig)
            for st in [1,3,100,args.step]:
                g=x[(x.step==st)&(x.zone==2)]
                if len(g):
                    fig,ax=plt.subplots(); im=ax.scatter(g.z_a,g.R_a,c=g.r_after); fig.colorbar(im,ax=ax,label='BC residual / Uinf'); ax.set(xlabel='z/a',ylabel='R/a',aspect='equal'); fig.tight_layout(); fig.savefig(out/f'PCORR_cage_map_step{st}.png',dpi=180); plt.close(fig)
        except ImportError: pass
        info=json.loads((d/'Q6diag_validation.json').read_text())
        counts=info.get('mpi_rank_files',{})
        logs=[args.mpi_log] if args.mpi_log else sorted(p for p in diag.iterdir()
              if p.is_file() and (p.suffix in ('.log','.out') or p.name.startswith('logfile')))
        evidence=[]
        for log in logs:
            if log and log.is_file():
                for line in log.read_text(errors='replace').splitlines():
                    m=re.search(r'Number of MPI ranks\s*:\s*(\d+)',line,re.I)
                    if m: evidence.append((log.name,int(m.group(1))))
        (out/'MPI_log_excerpt.txt').write_text('\n'.join(f'{n}: {k}' for n,k in evidence))
        actual=sorted(set(k for _,k in evidence))
        expected=args.expected_diag_ranks
        ok=actual==[expected] and all(counts.get(k)==expected for k in ('velocity','pressure'))
        record('MPI rank evidence','PASS' if ok else 'REVIEW',
               dict(actual_log_ranks=actual,expected=expected,diagnostic_counts=counts,
                    note='archive legacy expected value is not authoritative'))
        return x,base,v
    dg=run('diagnostic archive',diagnostic)
    if not args.diagnostic_only:
        cases={}
        for n in ORDERS:
            c=run(f'locate P{n}',lambda n=n:locate(args.root,n))
            if c: cases[n]=c
        summaries=[]
        for n,c in cases.items():
            def one():
                h=hist(c); s=sig(c); r=at(h,args.step); q=at(s,args.step)
                if not np.isclose(r.time,q.time): raise ValueError('history/signature time mismatch')
                entry=dict(P=n,**r.to_dict(),**{k:q[k] for k in SIG[4:]})
                tail=h[h.step<=args.step].tail(5)
                entry['last5_force_relative_range']=(tail.Fz_legacy.max()-tail.Fz_legacy.min())/max(abs(r.Fz_legacy),1e-30)
                pp=c/'stage27_postsolve_diag.dat'
                if pp.exists():
                    g=table(pp,'step time pnmax meanPr meanPbc rawRes gaugeFreeRes'.split())
                    gg=at(g,args.step)
                    entry.update(pressure_raw_logged=gg.rawRes,pressure_gaugefree_logged=gg.gaugeFreeRes)
                    g.assign(P=n).to_csv(out/f'P{n:02d}_pressure_history.csv',index=False)
                else: record(f'P{n} pressure gauge history','BLOCKED',pp)
                h.to_csv(out/f'P{n:02d}_convergence_history.csv',index=False)
                if args.rho is not None and args.a is not None:
                    entry['CD_if_Fz_is_total_force']=r.Fz_legacy/(.5*args.rho*args.Uinf**2*np.pi*args.a**2)
                summaries.append(entry)
            run(f'P{n} logs',one)
        pd.DataFrame(summaries).to_csv(out/'baseline_P_history.csv',index=False)
        record('P sweep log coverage','PASS' if len(summaries)==len(ORDERS) else 'BLOCKED',f'{len(summaries)}/6')
        if 6 in cases:
            def reproduction_logs():
                a,b=hist(cases[6]),hist(diag)
                x=a.merge(b,on='step',suffixes=('_base','_diag'))
                x.to_csv(out/'P6_history_comparison.csv',index=False)
                r=at(x,args.step)
                if not np.isclose(r.time_base,r.time_diag): raise ValueError('different times')
                f=abs(r.Fz_legacy_diag-r.Fz_legacy_base)/max(abs(r.Fz_legacy_base),1e-30)
                aa,bb=at(sig(cases[6]),args.step),at(sig(diag),args.step)
                co=rel(bb[SIG[4:]].values.astype(float),aa[SIG[4:]].values.astype(float))
                record('P6 force and coefficient reproducibility','PASS' if max(f,co)<=args.repro_tol else 'FAIL',f'force relative={f:.8g}, coefficient vector relative={co:.8g}')
                pd.DataFrame({'coefficient':SIG[4:],'baseline':aa[SIG[4:]].values,'diagnostic':bb[SIG[4:]].values}).to_csv(out/'P6_coefficients.csv',index=False)
            run('P6 log comparison',reproduction_logs)
            run('case input diff',lambda:case_inputs(cases[6],diag,out,record,args.case_reviewed))
        for label,case in [(f'P{n:02d}',c) for n,c in cases.items()]+[('diag',diag),('BF',args.bf)]:
            if case is None: continue
            for name in ('set.par','SIZE','validation_input_audit.dat','stage37_cage_audit.dat'):
                p=case/name
                if p.is_file(): (out/f'{label}_{name}.txt').write_text(p.read_text(errors='replace'))
            logrows=[]
            for p in case.iterdir() if case.is_dir() else []:
                if p.is_file() and (p.suffix in ('.log','.out') or p.name.startswith('logfile')):
                    with p.open(errors='replace') as h:
                        for line in h:
                            if re.search(r'number of processors|mpi tasks|mpi ranks|number of ranks|np\s*=|MPI_COMM_WORLD',line,re.I):
                                logrows.append(p.name+': '+line.strip())
            (out/f'{label}_MPI_evidence.txt').write_text('\n'.join(logrows[:500]))
        if args.baseline_core and args.diag_core:
            def sources():
                n,k=source_audit(args.baseline_core,args.diag_core,out)
                record('source provenance','PASS' if n and args.source_reviewed else 'REVIEW',f'{n} files, {k} differences; manual numerical diff/build review required')
            run('source audit',sources)
        else: record('source provenance','BLOCKED','supply actual baseline and diagnostic core paths')
        if args.a is None: record('geometry and field audit','BLOCKED','supply verified --a (physical radius), --z0, and viscosity')
        else:
            U=args.Uinf; a=args.a; z0=args.z0
            mu,w=leggauss(args.n_angle)
            bf=run('BF field',lambda:field(args.bf,args.bf_field)) if args.bf else None
            if bf is None: record('BF reference','BLOCKED','provide BF case and correct field')
            else:
                (out/'BF_metadata.json').write_text(json.dumps(dict(path=str(bf.path),step=bf.step,time=bf.time,polynomial_order=bf.n-1,element_count=len(bf.ids),axis_elements=bf.axis_count,axial_coordinate_remap_max=bf.axial_coordinate_remap_max),indent=2))
                for name in ('set.par','SIZE','validation_input_audit.dat'):
                    p=args.bf/name
                    if p.is_file():
                        (out/('BF_'+name+'.txt')).write_text(p.read_text(errors='replace'))
                record('BF checkpoint time','REVIEW' if not np.isclose(bf.time,0.8) and not args.bf_reviewed else 'OBSERVED',
                       f'BF step={bf.step}, time={bf.time}; compare actual NP field time and steady convergence')
                if bf.n!=25: record('BF reference polynomial order','REVIEW',f'expected P24, found P{bf.n-1}')
            if bf:
                def bf_steady():
                    prev=field(args.bf,'set0.f00003')
                    idx=bf.aligned(prev)
                    if prev.time>=bf.time: raise ValueError('BF previous checkpoint time invalid')
                    wt=bf.weights().ravel()
                    du=(bf.u-prev.u[idx]).reshape(-1,2)
                    dp=(bf.p-prev.p[idx]).ravel()
                    row=dict(previous_time=prev.time,final_time=bf.time,
                             velocity_RMS_Uinf=rms(du/U,wt),
                             pressure_gf_RMS=rms(gf(dp,wt),wt))
                    pd.DataFrame([row]).to_csv(out/'BF_checkpoint_convergence.csv',index=False)
                    record('BF temporal convergence','REVIEW',row)
                run('BF checkpoint comparison',bf_steady)
            bf_rings={}
            if bf:
                for r in RADII:
                    def load_ring(r=r):
                        if r==1:
                            bp,bv,bn,ids,off=bf_surface(bf,a,z0,mu)
                            pd.DataFrame(dict(mu=mu,z_a=(bp[:,0]-z0)/a,R_a=bp[:,1]/a,
                                element_global=ids,radial_offset_over_a=off,
                                normal_z=bn[:,0],normal_R=bn[:,1],uz=bv[:,0],ur=bv[:,1],
                                p=bv[:,2])).to_csv(out/'BF_actual_surface.csv',index=False)
                            record('BF surface geometry','PASS' if np.max(np.abs(off))<=1e-4 else 'REVIEW',f'max radial offset/a={np.max(np.abs(off)):.8g}; geometric face identification, confirm wall BC')
                            return bp,bv,bn
                        bp,bv,bn,bt=ring_values(bf,a,z0,r,mu,w)
                        return bp,bv,bn
                    b=run(f'BF ring {r}',load_ring)
                    if b is not None: bf_rings[r]=b
            f6=run('P6 baseline field',lambda:field(cases[6],args.field)) if 6 in cases else None
            fd=run('P6 diagnostic field',lambda:field(diag,args.field))
            if f6 and fd:
                pd.DataFrame([dict(case=label,field=str(f.path),coordinate_file=f.coordinate_path,step=f.step,time=f.time,
                    n=f.n,nel=len(f.ids),file_map_nonidentity=int(np.sum(f.file_map!=f.ids)),
                    zmin=f.xy[...,0].min(),zmax=f.xy[...,0].max(),Rmin=f.xy[...,1].min(),Rmax=f.xy[...,1].max())
                    for label,f in [('baseline',f6),('diagnostic',fd)]]).to_csv(out/'field_mapping_audit.csv',index=False)
                def reproduce_fields():
                    idx=f6.aligned(fd)
                    if f6.step!=args.step or fd.step!=args.step or not np.isclose(f6.time,fd.time): raise ValueError('field checkpoint mismatch')
                    s=np.linalg.norm(f6.xy-[z0,0],axis=-1)
                    wt=f6.weights()
                    rows=[]
                    for label,m in [('all',np.ones(s.shape,bool)),('exterior',s>=a),('interior',s<a)]:
                        ww=wt[m]
                        u1,u2=f6.u[m],fd.u[idx][m]
                        p1,p2=f6.p[m],fd.p[idx][m]
                        rows.append(dict(region=label,velocity_RMS_Uinf=rms((u2-u1)/U,ww),velocity_relative_L2=rel(u2,u1,ww),pressure_gf_RMS=rms(gf(p2-p1,ww),ww)))
                    pd.DataFrame(rows).to_csv(out/'P6_field_reproducibility.csv',index=False)
                    record('P6 field reproducibility','PASS' if max(row['velocity_relative_L2'] for row in rows[:2])<=args.repro_tol else 'FAIL',rows)
                    record('P6 field pressure reproducibility','PASS' if max(row['pressure_gf_RMS'] for row in rows)<=args.pressure_tol else 'FAIL','absolute pressure units; all/exterior/interior')
                run('P6 aligned field',reproduce_fields)
            if fd and dg:
                def nodes_verify():
                    from scipy.spatial import cKDTree
                    if fd.step!=args.step: raise ValueError('diagnostic field step mismatch')
                    x=dg[0]; x=x[x.step==args.step].copy()
                    pts=np.c_[z0+a*x.z_a,a*x.R_a]
                    native_xy,native_u,axis=native_arrays(fd,a)
                    tree=cKDTree(native_xy.reshape(-1,2)); dist,idx=tree.query(pts)
                    if dist.max()>max(a*1e-6,1e-12):
                        x['coordinate_distance']=dist
                        nearest=native_xy.reshape(-1,2)[idx]
                        x['nearest_z']=nearest[:,0]; x['nearest_R']=nearest[:,1]
                        x.to_csv(out/'P6_node_coordinate_mismatch.csv',index=False)
                        raise ValueError(f'node coordinate mismatch {dist.max()}')
                    flat=native_u.reshape(-1,2)
                    actual=flat[idx]
                    matches=tree.query_ball_point(pts,max(a*1e-6,1e-12))
                    expected=x[['uz_after','ur_after']].values
                    spread=np.array([np.max(np.linalg.norm(flat[js]-actual[i],axis=1)) for i,js in enumerate(matches)])
                    worst=np.array([np.max(np.linalg.norm(flat[js]-expected[i],axis=1)) for i,js in enumerate(matches)])
                    x['coordinate_distance']=dist
                    x['axis_element']=axis[idx//(fd.n**2)]
                    x['matching_field_copies']=[len(js) for js in matches]
                    x['shared_copy_velocity_spread_Uinf']=spread/U
                    x['worst_copy_error_Uinf']=worst/U
                    expected=x[['uz_after','ur_after']].values
                    x['field_uz']=actual[:,0]; x['field_ur']=actual[:,1]; x['field_vs_logged_Uinf']=np.linalg.norm(actual-expected,axis=1)/U
                    x.to_csv(out/'P6_actual_node_field_crosscheck.csv',index=False)
                    err=rms((actual-expected)/U)
                    record('P6 actual GLL field crosscheck','PASS' if max(err,float(worst.max()/U))<=args.node_tol else 'FAIL',f'RMS={err}; max coordinate distance={dist.max()}; max copy error={worst.max()/U}')
                run('actual GLL crosscheck',nodes_verify)
            # Independent solver-logged Stage38 comparisons on original sample coordinates.
            # Do not infer an undocumented positional schema.
            run('Stage38 raw samples',lambda:stage38_audit(cases,bf,args,out,record))
            rings=[]; interior=[]; distrows=[]
            rr,wr=leggauss(args.n_radius); rr=(rr+1)/2; wr=wr/2
            R,M=np.meshgrid(rr,mu,indexing='ij')
            pts=np.c_[z0+a*(R*M).ravel(),a*(R*np.sqrt(1-M*M)).ravel()]
            vw=(wr[:,None]*w[None,:]*R**2).ravel()
            lamb=pd.read_csv(args.lamb_csv) if args.lamb_csv else None
            for n,c in list(cases.items())+[('diag',diag)]:
                def process(n=n,c=c):
                    f=f6 if n==6 and f6 else fd if n=='diag' and fd else field(c,args.field)
                    if f.step!=args.step: raise ValueError('field step mismatch')
                    if n!='diag' and f.n!=n+1: raise ValueError('field polynomial order mismatch')
                    s=np.linalg.norm(f.xy-[z0,0],axis=-1)/a
                    for label,mask in [('all_inside',s<1-1e-9),('deep',s<=.7),('near_inside',(s>.7)&(s<1-1e-9))]:
                        if np.any(mask):
                            u=f.u[mask]/U
                            interior.append(dict(P=n,region=label,kind='output_GLL_not_native',n=len(u),rms=rms(u),max=np.linalg.norm(u,axis=1).max()))
                    nx,nu,axis=native_arrays(f,a)
                    ns=np.linalg.norm(nx-[z0,0],axis=-1)/a
                    for label,mask in [('all_inside',ns<1-1e-9),('deep',ns<=.7),('near_inside',(ns>.7)&(ns<1-1e-9))]:
                        if np.any(mask):
                            u=nu[mask]/U
                            interior.append(dict(P=n,region=label,kind='native_GLJ_GLL_geometric',n=len(u),rms=rms(u),max=np.linalg.norm(u,axis=1).max()))
                    def volume_check():
                        vals=f.sample(pts)
                        if not np.isfinite(vals).all(): raise ValueError('interior quadrature sample missing')
                        for label,mask in [('all_inside',np.ones(len(pts),bool)),('deep',R.ravel()<=.7),('near_inside',R.ravel()>.7)]:
                            u=vals[mask,:2]/U
                            interior.append(dict(P=n,region=label,kind='volume_quadrature',n=len(u),rms=rms(u,vw[mask]),max=np.linalg.norm(u,axis=1).max()))
                    run(f'P{n} interior volume',volume_check)
                    def process_ring(r):
                        pts1,v,normal,tangent=ring_values(f,a,z0,r,mu,w)
                        un=np.sum(v[:,:2]*normal,axis=1); ut=np.sum(v[:,:2]*tangent,axis=1)
                        area=4*np.pi*(a*r)**2
                        div=v[:,3]+v[:,6]+v[:,1]/pts1[:,1]
                        row=dict(P=n,s_a=r,SEM_normal_RMS_Uinf=rms(un/U,w),SEM_tangential_RMS_Uinf=rms(ut/U,w),SEM_speed_RMS_Uinf=rms(v[:,:2]/U,w),SEM_normal_squared_integral=area*np.average(un**2,weights=w),SEM_abs_flux=area*np.average(abs(un),weights=w),SEM_net_flux=area*np.average(un,weights=w),SEM_KE_mean=.5*np.average(np.sum(v[:,:2]**2,axis=1),weights=w),SEM_div_rms_a_Uinf=rms(div*a/U,w))
                        detail=dict(P=n,s_a=r,mu=mu,z_a=(pts1[:,0]-z0)/a,R_a=pts1[:,1]/a,SEM_uz=v[:,0],SEM_ur=v[:,1],SEM_p=gf(v[:,2],w),SEM_un=un,SEM_ut=ut)
                        if args.viscosity is not None:
                            tn,tt=stress(v,normal,tangent,args.viscosity,w); detail.update(SEM_tn=tn,SEM_tt=tt)
                        b=None
                        if r in bf_rings:
                            bp,b,bnormal=bf_rings[r]
                            btangent=np.c_[-bnormal[:,1],bnormal[:,0]]
                            # Surface comparison uses actual BF face coordinates and face normal;
                            # exact-sphere SEM metrics above remain unchanged.
                            cv=f.sample(bp) if r==1 else v
                            if not np.isfinite(cv).all(): raise ValueError("SEM sampling at BF face failed")
                            row['BF_comparison_max_radial_offset_over_a']=float(np.max(np.abs(np.linalg.norm(bp-[z0,0],axis=1)/a-r)))
                            detail.update(BF_z_a=(bp[:,0]-z0)/a,BF_R_a=bp[:,1]/a,
                                          SEM_at_BF_uz=cv[:,0],SEM_at_BF_ur=cv[:,1])
                            row.update(SEM_BF_velocity_RMS_Uinf=rms((cv[:,:2]-b[:,:2])/U,w),SEM_BF_pressure_gf_RMS=rms(gf(cv[:,2]-b[:,2],w),w))
                            detail.update(BF_uz=b[:,0],BF_ur=b[:,1],BF_p=gf(b[:,2],w),BF_un=np.sum(b[:,:2]*normal,axis=1),BF_ut=np.sum(b[:,:2]*tangent,axis=1))
                            if args.viscosity is not None:
                                bn,bt=stress(b,bnormal,btangent,args.viscosity,w)
                                cn,ct=stress(cv,bnormal,btangent,args.viscosity,w)
                                row.update(SEM_BF_traction_RMS=rms(np.c_[cn-bn,ct-bt],w),SEM_BF_traction_squared_nominal_sphere_integral=area*np.average((cn-bn)**2+(ct-bt)**2,weights=w))
                                detail.update(BF_tn=bn,BF_tt=bt)
                        if lamb is not None and n!='diag':
                            l=lamb[(lamb.P==n)&(lamb.step==args.step)&np.isclose(lamb.s_a,r,atol=1e-10,rtol=0)].sort_values('z_a')
                            if len(l)==len(mu) and np.allclose(l.z_a,r*mu,atol=1e-8,rtol=0) and np.allclose(l.R_a,r*np.sqrt(1-mu**2),atol=1e-8,rtol=0):
                                lu=l[['uz','ur']].values
                                row['SEM_Lamb_velocity_RMS_Uinf']=rms((v[:,:2]-lu)/U,w)
                                if b is not None and r!=1:
                                    row['Lamb_BF_velocity_RMS_Uinf']=rms((lu-b[:,:2])/U,w)
                                    row['Lamb_BF_pressure_gf_RMS']=rms(gf(l.p.values-b[:,2],w),w)
                                detail.update(Lamb_uz=lu[:,0],Lamb_ur=lu[:,1],Lamb_p=gf(l.p.values,w))
                                if b is not None and r!=1 and args.viscosity is not None and {'tn','tt'}.issubset(l):
                                    row['Lamb_BF_traction_RMS']=rms(np.c_[l.tn-bn,l.tt-bt],w)
                        rings.append(row); distrows.append(pd.DataFrame(detail))
                    for r in RADII:
                        run(f'P{n} ring {r}',lambda r=r:process_ring(r))
                    record(f'P{n} sampling','PASS' if sum(row['P']==n for row in rings)==len(RADII) and any(row['P']==n and row['kind']=='volume_quadrature' for row in interior) else 'BLOCKED','SEM ring coverage and interior quadrature')
                run(f'P{n} field sampling',process)
            pd.DataFrame(interior).to_csv(out/'interior_metrics.csv',index=False)
            rt=pd.DataFrame(rings); rt.to_csv(out/'ring_metrics.csv',index=False)
            if distrows: pd.concat(distrows,ignore_index=True).to_csv(out/'ring_distributions.csv',index=False)
            if len(rt):
                try:
                    import matplotlib; matplotlib.use('Agg')
                    import matplotlib.pyplot as plt
                    for col in [c for c in rt if c not in ('P','s_a')]:
                        fig,ax=plt.subplots()
                        for n,g in rt.groupby('P',sort=False):
                            ax.plot(g.s_a,g[col],'-o',ms=3,label=str(n))
                        ax.set(xlabel='s/a',ylabel=col); ax.legend(); fig.tight_layout(); fig.savefig(out/(col+'.png'),dpi=160); plt.close(fig)
                    for col in [c for c in rt if c not in ('P','s_a')]:
                        fig,ax=plt.subplots()
                        for r in (1.,1.05,1.14,1.3):
                            g=rt[(rt.P!='diag')&np.isclose(rt.s_a,r)].copy()
                            if len(g): ax.plot(g.P.astype(int),g[col],'-o',label=f's/a={r}')
                        ax.set(xlabel='P',ylabel=col); ax.legend(); fig.tight_layout(); fig.savefig(out/('vs_P_'+col+'.png'),dpi=160); plt.close(fig)
                except ImportError: pass
            for n in ORDERS:
                rows=[r for r in interior if r['P']==n and r['region']=='all_inside' and r['kind']=='native_GLJ_GLL_geometric']
                record(f'P{n} native interior RMS','PASS' if len(rows)==1 and rows[0]['rms']<=args.node_tol else 'FAIL' if rows else 'BLOCKED',rows)
            count=len(ORDERS)*len(RADII)
            covered=rt[rt.P!='diag'] if len(rt) else rt
            record('BF exterior and surface coverage',('PASS' if args.bf_reviewed else 'REVIEW') if bf and len(covered)==count and 'SEM_BF_velocity_RMS_Uinf' in rt and covered.SEM_BF_velocity_RMS_Uinf.notna().all() else 'BLOCKED','inspect numerical errors and verify BF physical conditions/time/mesh convergence; SEM surface is background trace')
            record('Optional independent Lamb reconstruction',('PASS' if args.lamb_reviewed else 'REVIEW') if lamb is not None and len(covered)==count and 'Lamb_BF_velocity_RMS_Uinf' in covered and covered.loc[covered.s_a>1,'Lamb_BF_velocity_RMS_Uinf'].notna().all() else 'REVIEW','optional independent exact-surface reconstruction; Stage38 logged rings evaluated separately; requires source-verified phase')
            record('traction validation',('PASS' if args.bf_reviewed else 'REVIEW') if args.viscosity is not None and bf and len(covered)==count and 'SEM_BF_traction_RMS' in covered and covered.SEM_BF_traction_RMS.notna().all() else 'BLOCKED','requires verified viscosity and BF; inspect stress and pressure gauge convention')
            record('physical leakage causality','LIMITATION','SEM trace/interior velocity cannot establish physical leakage; requires independent physical-field definition and controlled comparison')
    pd.DataFrame(checks).to_csv(out/'closure_status.csv',index=False)
    status='NOT_CLOSED' if any(c['status'] in ('BLOCKED','FAIL','REVIEW') for c in checks) else 'NUMERICAL_CHECKS_COMPLETE'
    if args.diagnostic_only: status='DIAGNOSTIC_ONLY_NOT_CLOSED'
    (out/'closure_status.json').write_text(json.dumps(dict(status=status,checks=checks,arguments={k:str(v) for k,v in vars(args).items()}),indent=2))
    summarize(out,args,checks,partial=args.diagnostic_only)
    print(status)
def stage38_audit(cases,bf,args,out,record):
    """Read the exact U20 Stage38 writer schema and merge MPI shards first."""
    inventory=[]; results=[]; points=[]; problems=[]
    raw_header="ringID thetaID step time s/a mu GLweight z/a R/a Uz Ur pGlobal UzLamb UrLamb pLamb dUz_dz dUz_dR dUr_dz dUr_dR rc".split()
    names="ring_id theta_id step time s_a mu weight z_a R_a sem_uz sem_ur sem_p lamb_uz lamb_ur lamb_p dUz_dz dUz_dR dUr_dz dUr_dR rc".split()
    radii=(1.05,1.10,1.14,1.15,1.20,1.30,1.50)
    x,w=leggauss(48)
    for P,case in cases.items():
        usr=case/'set.usr'
        if usr.exists():
            lines=usr.read_text(errors='replace').splitlines()
            selected=[]; active=False
            for i,line in enumerate(lines):
                if re.match(r'^\s*subroutine\s+',line,re.I):
                    active=bool(re.search(r'stage38|s35ad_axisym8_vel|s35ad_axisym8_press|s35ad_write_signature',line,re.I))
                if active: selected.append(f'{i+1}: {line}')
            (out/f'P{P:02d}_Lamb_Stage38_source.txt').write_text('\n'.join(selected))
        shards=[]
        for file in sorted(case.glob('stage38_rings_*.dat')):
            lines=[line.strip() for line in file.read_text(errors='replace').splitlines() if line.strip()]
            if not lines: continue
            inventory.append(dict(P=P,file=file.name,header=' | '.join(lines[:3])[:1500]))
            if not file.name.endswith(f'_t{args.step:06d}.dat'): continue
            if lines[0].lstrip('#').split()!=raw_header:
                problems.append(f'P{P} {file.name}: unexpected header'); continue
            try:
                body=[l.replace('D','E').replace('d','e') for l in lines[1:] if not l.startswith('#')]
                if not body: continue
                arr=np.loadtxt(body,ndmin=2)
                if arr.shape[1]!=len(names) or not np.isfinite(arr).all(): raise ValueError('width/nonfinite')
                shard=pd.DataFrame(arr,columns=names)
                if not (shard.step==args.step).all(): raise ValueError('step mismatch')
                shards.append(shard.assign(file=file.name))
            except Exception as e: problems.append(f'P{P} {file.name}: {e}')
        if not shards:
            problems.append(f'P{P}: no valid final shards'); continue
        df=pd.concat(shards,ignore_index=True)
        if len(df)!=336 or df.duplicated(['ring_id','theta_id']).any():
            problems.append(f'P{P}: incomplete/duplicate samples ({len(df)}/336)'); continue
        if not np.isclose(df.time,df.time.iloc[0],rtol=0,atol=1e-10).all():
            problems.append(f'P{P}: inconsistent times'); continue
        for k,radius in enumerate(radii,1):
            g=df[df.ring_id==k].sort_values('theta_id').copy()
            if (len(g)!=48 or not np.array_equal(g.theta_id.values,np.arange(1,49))
                or not np.allclose(g.s_a,radius,atol=1e-10,rtol=0)
                or not np.allclose(g.mu,x,atol=1e-10,rtol=0)
                or not np.allclose(g.weight,w,atol=1e-10,rtol=0)
                or not np.allclose(g.z_a,radius*x,atol=1e-10,rtol=0)
                or not np.allclose(g.R_a,radius*np.sqrt(1-x*x),atol=1e-10,rtol=0)
                or not g.rc.isin([0,1]).all()):
                problems.append(f'P{P} ring {k}: invalid quadrature/coordinates/findpts'); continue
            sv=g[['sem_uz','sem_ur']].values; lv=g[['lamb_uz','lamb_ur']].values
            row=dict(P=P,step=args.step,time=g.time.iloc[0],s_a=radius,n=len(g),
                     metric='sphere_GL_weighted_RMS',SEM_Lamb_RMS_Uinf=rms((sv-lv)/args.Uinf,w),
                     SEM_Lamb_pressure_gf_RMS=rms(gf(g.sem_p.values-g.lamb_p.values,w),w))
            if bf is not None:
                try:
                    bv=bf.sample(np.c_[args.z0+args.a*g.z_a,args.a*g.R_a])
                    row['BF_coverage']=int(np.isfinite(bv).all(axis=1).sum())
                    if row['BF_coverage']==48:
                        row.update(SEM_BF_RMS_Uinf=rms((sv-bv[:,:2])/args.Uinf,w),
                                   Lamb_BF_RMS_Uinf=rms((lv-bv[:,:2])/args.Uinf,w),
                                   SEM_BF_pressure_gf_RMS=rms(gf(g.sem_p.values-bv[:,2],w),w),
                                   Lamb_BF_pressure_gf_RMS=rms(gf(g.lamb_p.values-bv[:,2],w),w))
                        g=g.assign(BF_uz=bv[:,0],BF_ur=bv[:,1],BF_p=bv[:,2])
                    else: problems.append(f'P{P} ring {k}: incomplete BF coverage')
                except Exception as e: problems.append(f'P{P} ring {k}: BF sampling {e}')
            results.append(row); points.append(g.assign(P=P))
    pd.DataFrame(inventory).to_csv(out/'stage38_file_inventory.csv',index=False)
    pd.DataFrame(results).to_csv(out/'stage38_threeway_metrics.csv',index=False)
    if points: pd.concat(points,ignore_index=True).to_csv(out/'stage38_threeway_points.csv',index=False)
    (out/'stage38_issues.txt').write_text('\n'.join(problems))
    complete=len(cases)==len(ORDERS) and len(results)==len(ORDERS)*7 and all(r.get('BF_coverage')==48 for r in results) and not problems
    record('Stage38 direct logged three-way','PASS' if complete else 'BLOCKED',
           f'{len(results)}/{len(cases)*7} complete logged rings; {len(problems)} issues; review phase and BF time separately')
    record('Stage38 coefficient phase','REVIEW','writer checkpoint phase and BF reference time require independent review')
def case_inputs(a,b,out,record,reviewed=False):
    rows=[]
    for name in ('set.usr','set.par','SIZE','set.re2','set.ma2','set.map'):
        x,y=a/name,b/name
        rows.append(dict(file=name,baseline=sha(x) if x.exists() else '',diagnostic=sha(y) if y.exists() else ''))
    pd.DataFrame(rows).to_csv(out/'case_input_hashes.csv',index=False)
    for name in ('set.usr','set.par','SIZE'):
        x,y=a/name,b/name
        if x.exists() and y.exists():
            (out/(name+'.diff')).write_text(''.join(difflib.unified_diff(x.read_text().splitlines(True),y.read_text().splitlines(True),fromfile='baseline/'+name,tofile='diagnostic/'+name)))
    record('case configuration review','PASS' if reviewed else 'REVIEW','inspect case_input_hashes.csv and diffs; confirm actual inputs and MPI log')

def write_manifest(out,args):
    packages={}
    for pkg in ('numpy','scipy','pandas','matplotlib','pymech'):
        try: packages[pkg]=version(pkg)
        except PackageNotFoundError: packages[pkg]='not installed'
    (out/'run_manifest.json').write_text(json.dumps(dict(
        release='1.0.0',script_sha256=sha(Path(__file__)),python=sys.version,
        platform=platform.platform(),packages=packages,
        arguments={k:str(v) for k,v in vars(args).items()}),indent=2))

def summarize(out,args,checks,partial=False):
    """Compact machine-readable comparison table; never import stale results."""
    def read(name):
        p=out/name
        if not p.exists() or p.stat().st_size<=1: return pd.DataFrame()
        try: return pd.read_csv(p)
        except pd.errors.EmptyDataError: return pd.DataFrame()
    h=read('baseline_P_history.csv')
    i=read('interior_metrics.csv')
    r=read('ring_metrics.csv')
    t=read('stage38_threeway_metrics.csv')
    rows=[]
    for n in ORDERS:
        row={'P':n}
        def copy_one(df,mask,cols,prefix=''):
            sub=df.loc[mask]
            if len(sub)==1:
                for c in cols:
                    if c in sub: row[prefix+c]=sub.iloc[0][c]
        if len(h):
            copy_one(h,h.P.astype(str)==str(n),['Fz_legacy','CD_if_Fz_is_total_force','cage_u_res','pressure_gaugefree_logged','div_norm','CFL','last5_force_relative_range'])
        if len(i):
            for kind in ('native_GLJ_GLL_geometric','output_GLL_not_native','volume_quadrature'):
                copy_one(i,(i.P.astype(str)==str(n))&(i.region=='all_inside')&(i.kind==kind),['rms','max'],kind+'_')
        if len(r):
            for rad in (1.,1.14,1.5):
                copy_one(r,(r.P.astype(str)==str(n))&np.isclose(r.s_a,rad),
                         ['SEM_normal_RMS_Uinf','SEM_tangential_RMS_Uinf','SEM_BF_velocity_RMS_Uinf','SEM_BF_pressure_gf_RMS','SEM_BF_traction_RMS','SEM_div_rms_a_Uinf'],f'ring_{rad:g}_')
        if len(t):
            copy_one(t,(t.P.astype(str)==str(n))&np.isclose(t.s_a,1.14),
                     ['SEM_Lamb_RMS_Uinf','SEM_BF_RMS_Uinf','Lamb_BF_RMS_Uinf','SEM_Lamb_pressure_gf_RMS','SEM_BF_pressure_gf_RMS','Lamb_BF_pressure_gf_RMS'],'stage38_1.14_')
        rows.append(row)
    pd.DataFrame(rows).to_csv(out/'benchmark_summary.csv',index=False)
    required=['PCORR node residual recomputation','final interior constrained velocity residual',
              'final cage residual','pressure gauge-free matching','MPI rank evidence','P sweep log coverage',
              'P6 force and coefficient reproducibility','P6 field reproducibility',
              'P6 field pressure reproducibility','P6 actual GLL field crosscheck',
              'BF surface geometry','Stage38 direct logged three-way']
    required += [f'P{n} sampling' for n in ORDERS]+[f'P{n} native interior RMS' for n in ORDERS]
    by={c['check']:c['status'] for c in checks}
    missing=[k for k in required if by.get(k)!='PASS']
    # Do not conflate data coverage with verification of BF accuracy or build provenance.
    decision='PARTIAL_RUN' if partial else ('DEVELOPMENT_NUMERICAL_CHECKS_PASS' if not missing and not any(c['status'] in ('FAIL','BLOCKED') for c in checks) else 'DEVELOPMENT_CHECKS_INCOMPLETE')
    (out/'freeze_decision.json').write_text(json.dumps(dict(
        numerical_development_status=decision,required_checks_not_passed=missing,
        publication_status='REVIEW_REQUIRED',
        publication_open_items=['BF local spatial and temporal uncertainty and wall BC',
          'Lamb coefficient evaluation phase','exact Lamb surface velocity, pressure and traction',
          'compiled binary provenance','quadrature refinement of interior volume metric'],
        note='No automatic git freeze; no claim of physical leakage or exact surface no-slip verification.'
    ),indent=2))
    if len(t):
        try:
            import matplotlib; matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            for suffix,cols in [('velocity',['SEM_BF_RMS_Uinf','Lamb_BF_RMS_Uinf','SEM_Lamb_RMS_Uinf']),
                                ('pressure',['SEM_BF_pressure_gf_RMS','Lamb_BF_pressure_gf_RMS','SEM_Lamb_pressure_gf_RMS'])]:
                if not set(cols).issubset(t): continue
                for n,g in t.groupby('P'):
                    fig,ax=plt.subplots()
                    for col in cols: ax.plot(g.s_a,g[col],'-o',label=col)
                    ax.set(xlabel='s/a',ylabel='RMS',title=f'P{n} Stage38 {suffix}')
                    ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(out/f'Stage38_P{n}_{suffix}.png',dpi=160); plt.close(fig)
                fig,ax=plt.subplots()
                g=t[np.isclose(t.s_a,1.14)].sort_values('P')
                for col in cols: ax.plot(g.P,g[col],'-o',label=col)
                ax.set(xlabel='P',ylabel='RMS',title='Stage38 s/a=1.14')
                ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(out/f'Stage38_P_convergence_{suffix}.png',dpi=160); plt.close(fig)
        except ImportError: pass

def stage38_selftest():
    """Regression for filename selection, empty ranks, global GL quadrature."""
    from tempfile import TemporaryDirectory
    from types import SimpleNamespace
    x,w=leggauss(48)
    header='ringID thetaID step time s/a mu GLweight z/a R/a Uz Ur pGlobal UzLamb UrLamb pLamb dUz_dz dUz_dR dUr_dz dUr_dR rc'
    data=[]
    for k,r in enumerate((1.05,1.10,1.14,1.15,1.20,1.30,1.50),1):
        for j,(mu,wt) in enumerate(zip(x,w),1):
            data.append([k,j,40000,.8,r,mu,wt,r*mu,r*np.sqrt(1-mu*mu),1,0,4,1.25,0,7,0,0,0,0,0])
    class BF:
        def sample(self,pts):
            v=np.zeros((len(pts),7)); v[:,0]=.5; v[:,2]=2.; return v
    with TemporaryDirectory() as tmp:
        root=Path(tmp); cases={}
        for n in ORDERS:
            c=root/f'P{n}'; c.mkdir(); cases[n]=c
            for rank in range(8):
                np.savetxt(c/f'stage38_rings_{rank:04d}_t040000.dat',np.array(data)[rank::7] if rank<7 else np.empty((0,20)),header=header)
            (c/'stage38_rings_0000_t030000.dat').write_text('# ignored earlier checkpoint\n')
        statuses=[]
        stage38_audit(cases,BF(),SimpleNamespace(step=40000,Uinf=1.,a=.005,z0=0.),root,
                      lambda *x: statuses.append(x))
        q=pd.read_csv(root/'stage38_threeway_metrics.csv')
        assert len(q)==42 and (q.BF_coverage==48).all()
        assert np.allclose(q.SEM_Lamb_RMS_Uinf,.25) and np.allclose(q.SEM_BF_RMS_Uinf,.5) and np.allclose(q.Lamb_BF_RMS_Uinf,.75)
        assert statuses[0][1]=='PASS'
        assert (root/'stage38_issues.txt').read_text()==''
    print('SELF-TEST PASS: Stage38 six orders, 42 rings, 2016 samples, MPI shards and weighted RMS')

def selftest():
    # synthetic curved tensor field, exact polynomial velocity and derivatives
    f=Field.__new__(Field); f.n=5; f.nodes=gll(5); f.inv=np.linalg.inv(legvander(f.nodes,4))
    X,Y=np.meshgrid(f.nodes,f.nodes)
    Z=2+X+.05*X*Y; R=1+.5*Y
    u=Z**2+R; v=Z*R; p=Z-R
    f.values=np.stack((Z,R,u,v,p),axis=-1)[None]
    f.coef=np.einsum('aj,ejik,bi->eabk',f.inv,f.values,f.inv,optimize=True)
    q=np.array([.2,-.3]); val,grad=f.ev(0,q)
    z=2+q[0]+.05*q[0]*q[1]; r=1+.5*q[1]
    assert np.allclose(val,[z,r,z*z+r,z*r,z-r])
    assert np.allclose(grad[2:4]@np.linalg.inv(grad[:2]),[[2*z,1],[r,z]])
    assert abs(rms(np.array([[3,4],[0,0]]))-np.sqrt(12.5))<1e-12
    assert rms(gf(np.ones(10)*4))<1e-12
    # Regression: file-order permutation, globally indexed element arrays.
    from types import SimpleNamespace
    d=SimpleNamespace(elmap=[3,1,4,2],elem=list(range(4)))
    assert np.array_equal(global_ids(d),[1,2,3,4])
    try:
        global_ids(SimpleNamespace(elmap=[1,1],elem=[0,1]))
    except ValueError: pass
    else: raise AssertionError("invalid map accepted")
    # Curved P24 semicircular face with known velocity and physical normal.
    f=Field.__new__(Field); f.n=25; f.nodes=gll(f.n)
    f.inv=np.linalg.inv(legvander(f.nodes,f.n-1))
    X,Y=np.meshgrid(f.nodes,f.nodes)
    th=(X+1)*np.pi/2; rad=1+(Y+1)*.1
    Z,R=rad*np.cos(th),rad*np.sin(th)
    f.xy=np.stack((Z,R),axis=-1)[None]; f.ids=np.array([1])
    f.values=np.stack((Z,R,Z,R,Z),axis=-1)[None]
    f.coef=np.einsum('aj,ejik,bi->eabk',f.inv,f.values,f.inv,optimize=True)
    mu,w=leggauss(96)
    bp,bv,bn,ids,off=bf_surface(f,1.,0.,mu)
    assert np.max(np.abs(off))<1e-10
    assert np.allclose(bp,bv[:,:2]) and np.allclose(bn,bp)
    f=Field.__new__(Field); f.n=7; f.nodes=gll(7); f.inv=np.linalg.inv(legvander(f.nodes,6))
    X,Y=np.meshgrid(f.nodes,f.nodes); Z=X*.0025; R=(Y+1)*.0025
    f.xy=np.stack((Z,R),axis=-1)[None]; f.u=np.stack((Z+R**2,R),axis=-1)[None]
    nx,nu,axis=native_arrays(f,.005)
    assert axis[0] and abs(nx[0,2,0,1]/.005-.3230736829357723)<1e-12
    assert np.allclose(nu[0,:,:,0],nx[0,:,:,0]+nx[0,:,:,1]**2)
    print('SELF-TEST PASS: polynomial evaluation, mapped gradients, RMS, pressure gauge, global element map, curved BF face, GLJ recovery')
if __name__=='__main__': main()
