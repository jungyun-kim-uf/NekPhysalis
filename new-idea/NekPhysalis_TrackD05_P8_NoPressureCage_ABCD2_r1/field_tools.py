#!/usr/bin/env python3
"""Read-only h/p/q/N/GL/Re postprocessor. Run beside the study folders.

Outputs under 00Post/: H_POSTPROCESS/, P_POSTPROCESS/,
QA_POSTPROCESS/{S1S1,S2S2}/, QA_A03_POSTPROCESS/{S1S1,S2S2}/,
N_Q1140_POSTPROCESS/, N_Q1200_POSTPROCESS/.
GL_Q1140_POSTPROCESS/, GL_Q1200_POSTPROCESS/,
RE_Q1140_POSTPROCESS/, RE_Q1200_POSTPROCESS/.
Only completed configured final-time fields enter convergence figures; running cases are recorded
in case_status.csv and automatically included once their final field is valid.

HPC q/a sweep: python3 postprocess.py --qa-only
Redraw cached q/a CSVs: python3 postprocess.py --qa-only --plots-only
Select one topology: add --topology S1S1 (or --topology S2S2).
Use --section31-only for surface BC and native-grid equation-residual figures.
New A03-consistent q/a and two N sweeps: python3 postprocess.py --new-sweeps-only
N sweeps only: python3 postprocess.py --n-only
Four GL/Re sweeps: python3 postprocess.py --gl-re-only
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ.setdefault(k,'1')
import argparse, csv, json, math, re, struct, traceback
from pathlib import Path
from functools import lru_cache
import numpy as np
try:
    from scipy.special import roots_jacobi, roots_legendre
    from scipy.spatial import cKDTree
    from scipy.integrate import trapezoid
except ImportError:
    roots_jacobi = roots_legendre = cKDTree = trapezoid = None
from numpy.polynomial.legendre import legvander, legder, legval
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

A=.005; U=1.; RHO=1.; MU=1e-4; CD_REF=1.088542
# Measured Re100 BF P24 final row (step 200000, t=.4), not P-infinity.
# Source: Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/
# 02_polynomial_order_convergence_updated_dt/BF_Re100_P_24/drag.dat
BF24_CD=1.0885388083
BF24_CD_PRESSURE=.51195275864
BF24_CD_VISCOUS=.57658604967
# Measured final BF P24 drag rows (not P-infinity extrapolations).
# Source: BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/
# BF_Re{1,10,100}_P_24/drag.dat, final row. Used only for Re-sweep reference curves.
BF24_BY_RE={1:(27.512986983,9.1966329077,18.316354076),
            10:(4.3128809466,1.5288603129,2.7840206337),
            100:(BF24_CD,BF24_CD_PRESSURE,BF24_CD_VISCOUS)}
REFERENCE_LINE_AUDIT=[]
POSTPROCESS_VERSION = 'a03-GL-and-Re-sweeps-r9'
GROUP_POLICY = 'shared_velocity_cut_incidence_v2'
STUDY_FOLDER = 'Nekphysalis_stage01_h-refinement'
P_STUDY_FOLDER = 'Nekphysalis_stage02_p-refinement'
QA_STUDY_FOLDER = 'Nekphysalis_stage04_qa-test'
STUDY_FOLDERS = {'h':STUDY_FOLDER,'p':P_STUDY_FOLDER,'qa':QA_STUDY_FOLDER,
    'qa_a03':'Nekphysalis_stage04_qa-test_A03consistent',
    'n114':'Nekphysalis_stage05_N-test_Q1140_A03consistent',
    'n120':'Nekphysalis_stage05_N-test_Q1200_A03consistent',
    'gl114':'Nekphysalis_stage06_GL-test_Q1140','gl120':'Nekphysalis_stage06_GL-test_Q1200',
    're114':'Nekphysalis_stage07_Re_validation_Q1140','re120':'Nekphysalis_stage07_Re_validation_Q1200'}
STUDY_ALIASES = {'n114':('Nekphysalis_stage05_N-test_Q1140',),
                 'n120':('Nekphysalis_stage05_N-test_Q1200',),
                 're114':('Nekphysalis_stage07_Re_validation_A03consistent',),
                 're120':('Nekphysalis_stage07_Re_validation_Q1200_A03consistent',)}
OUTPUT_FOLDERS = {'h':'H_POSTPROCESS','p':'P_POSTPROCESS','qa':'QA_POSTPROCESS',
    'qa_a03':'QA_A03_POSTPROCESS','n114':'N_Q1140_POSTPROCESS','n120':'N_Q1200_POSTPROCESS',
    'gl114':'GL_Q1140_POSTPROCESS','gl120':'GL_Q1200_POSTPROCESS',
    're114':'RE_Q1140_POSTPROCESS','re120':'RE_Q1200_POSTPROCESS'}
Q_STUDIES = ('qa','qa_a03')
N_STUDIES = ('n114','n120')
GL_STUDIES = ('gl114','gl120')
RE_STUDIES = ('re114','re120')
PARAMETER_STUDIES=Q_STUDIES+N_STUDIES+GL_STUDIES+RE_STUDIES
STUDY_AXES = {'h':'h','p':'P','qa':'q_over_a','qa_a03':'q_over_a','n114':'N','n120':'N',
              'gl114':'GL','gl120':'GL','re114':'Re','re120':'Re'}
ACTIVE_STUDY = 'h'
P_ORDERS = []
Q_VALUES = []
N_VALUES = []
GL_VALUES = []
RE_VALUES = []
COMPLETE_STATUS = 'COMPLETE_FIELD_FINAL'
EXCLUDED_H_MESHES = {(140,35),(73,18)}


def study_case_dirs(root):
    return sorted(d for d in Path(root).iterdir() if d.is_dir() and (d/'set.box').is_file()) if Path(root).is_dir() else []


def default_output_parent(script_dir):
    # Reuse the user's exact spelling on Linux as well as Windows.
    found=[p for p in script_dir.iterdir() if p.is_dir() and p.name.lower()=='00post']
    if len(found)>1:raise ValueError('Both 00post and 00Post exist; keep a single output folder')
    return found[0] if found else script_dir/'00post'


def read_cartesian_vertices(path,ne):
    """Read original FP64 straight-sided re2 vertices for legacy FP32 fields."""
    with path.open('rb') as fp:
        h=fp.read(80).decode('ascii').split();marker=fp.read(4)
        if h[0]!='#v002' or int(h[1])!=ne or int(h[2])!=2:raise ValueError('Unsupported Cartesian re2 header')
        endian=next((e for e in ('<','>') if abs(struct.unpack(e+'f',marker)[0]-6.54321)<1e-4),None)
        if endian is None:raise ValueError('Invalid re2 endian marker')
        values=np.frombuffer(fp.read(ne*9*8),dtype=endian+'f8').reshape(ne,9)
        curves=struct.unpack(endian+'d',fp.read(8))[0]
        if curves!=0:raise ValueError('Curved re2 cannot be used as a Cartesian native-geometry reconstruction')
    return values[:,1:].reshape(ne,2,4).copy()
REGIONS={'A':(1.05,2.),'B':(2.,5.),'C':(5.,10.),'near_wall':(1.,1.05)}
TIMES=[.2,.4,.6,.8,1.]
# Fraction of the data span added above AND below every y axis.
# For log axes Matplotlib applies this in logarithmic coordinates.
Y_MARGIN = .25
Y_RANGE_AUDIT = []

@lru_cache(None)
def gll(n):
    return np.r_[-1.,roots_jacobi(n-2,1,1)[0],1.] if n>2 else np.array([-1.,1.])
@lru_cache(None)
def glj(n):
    return np.r_[-1.,roots_jacobi(n-2,1,2)[0],1.] if n>2 else np.array([-1.,1.])
@lru_cache(None)
def coefficients(nodes):
    return np.linalg.inv(legvander(np.array(nodes),len(nodes)-1))
def basis(nodes,x,d=0):
    nodes=tuple(nodes); x=np.asarray(x); C=coefficients(nodes)
    if d: C=legder(C,m=d,axis=0)
    return legvander(x,C.shape[0]-1)@C

def quad_weights(nodes,axis=False):
    # Integrate interpolating Lagrange basis with weight 1 or 1+eta.
    m=np.zeros(len(nodes));m[0]=2
    if axis: m[1]=2/3
    return np.linalg.solve(legvander(nodes,len(nodes)-1).T,m)

def header(p):
    with open(p,'rb') as f:
        h=f.read(132).decode('ascii').split(); marker=f.read(4)
    if h[0]!='#std': raise ValueError('not #std: '+str(p))
    w,nx,ny,nz,ne,ng=map(int,h[1:7]); t=float(h[7].replace('D','E')); step,fid,nf=map(int,h[8:11]); code=h[11]
    if w not in (4,8) or nx!=ny or nz!=1 or ne!=ng or fid!=0 or nf!=1: raise ValueError('requires single-file 2D full mesh field: '+str(h))
    endian=next((e for e in ('<','>') if abs(struct.unpack(e+'f',marker)[0]-6.54321)<1e-4),None)
    if endian is None: raise ValueError('bad endian marker')
    if not all(c in code for c in 'UP'): raise ValueError('U/P missing')
    if len(h)>13 and h[13]=='T': raise ValueError('full native pressure output unsupported')
    size=136+4*ne+w*ne*nx*ny*(2*('X'in code)+2+1)
    if p.stat().st_size<size: raise ValueError('truncated field')
    return dict(w=w,n=nx,ne=ne,t=t,step=step,code=code,endian=endian,header=h)

class Field:
    def __init__(self,p,geometry=None,bf=False,velocity_scale=None):
        self.velocity_scale=float(U if velocity_scale is None else velocity_scale)
        if not np.isfinite(self.velocity_scale) or self.velocity_scale<=0:raise ValueError('Velocity scale must be positive')
        self.path=Path(p); self.h=header(self.path); h=self.h;n=h['n'];ne=h['ne']; self.n=n;self.nodes=gll(n)
        self.ids=np.memmap(p,dtype=h['endian']+'i4',mode='r',offset=136,shape=(ne,)).copy()
        if not np.array_equal(np.sort(self.ids),np.arange(1,ne+1)): raise ValueError('invalid global element IDs')
        self.order=np.argsort(self.ids); off=136+4*ne; dt=h['endian']+'f'+str(h['w']); stride=h['w']*ne*n*n
        if 'X' in h['code']:
            self.xy=np.array(np.memmap(p,dtype=dt,mode='r',offset=off,shape=(ne,2,n,n))[self.order],dtype=float);off+=2*stride
            # Keep original dimensional output coordinates. Replacing these
            # with an ideal Cartesian grid changes strict sphere-side tests at
            # nodes within roundoff of s=a (observed for the h/a=.4 case).
            self.raw_xy=self.xy.copy()
            # prepost_map maps y and fields GLJ->GLL, but not x. For BF axis elements restore x to GLL.
            if bf:
                ax=np.max(np.abs(self.xy[:,1,0,:]),axis=1)<1e-10*A
                if np.any(ax): self.xy[ax,0]=np.einsum('ij,ejk->eik',basis(glj(n),self.nodes),self.xy[ax,0])
        elif geometry is not None:
            self.xy=geometry.xy if isinstance(geometry,Field) else geometry
            if isinstance(geometry,Field) and hasattr(geometry,'raw_xy'):self.raw_xy=geometry.raw_xy
        else: raise ValueError('X missing; supply earlier geometry')
        self.f=np.empty((ne,3,n,n)); self.f[:,:2]=np.memmap(p,dtype=dt,mode='r',offset=off,shape=(ne,2,n,n))[self.order]; off+=2*stride
        self.f[:,2]=np.memmap(p,dtype=dt,mode='r',offset=off,shape=(ne,n,n))[self.order]
        if not np.isfinite(self.f).all() or not np.isfinite(self.xy).all(): raise ValueError('nonfinite field')
        self.xy=self.xy/A if 'X' in h['code'] else self.xy # stored nondimensional geometry
        self.f[:,:2]/=self.velocity_scale; self.f[:,2]/=(RHO*self.velocity_scale*self.velocity_scale)
        self.lo=self.xy.min(axis=(2,3));self.hi=self.xy.max(axis=(2,3))
        self.center=(self.lo+self.hi)/2
        self.tree=cKDTree(self.center)
    def make_cart(self,nz,nr):
        hx=160/nz;hy=40/nr; self.hx=hx;self.hy=hy
        if len(self.xy)!=nz*nr: raise ValueError('metadata element count mismatch')
        iz=np.rint((self.lo[:,0]+72)/hx).astype(int);ir=np.rint(self.lo[:,1]/hy).astype(int)
        if np.any(iz<0)|np.any(iz>=nz)|np.any(ir<0)|np.any(ir>=nr): raise ValueError('mesh indices out of range')
        self.lookup=np.full((nr,nz),-1); self.lookup[ir,iz]=np.arange(len(iz)); self.nz=nz;self.nr=nr
        if (self.lookup<0).any(): raise ValueError('mesh not complete Cartesian')
        x=self.lo[:,0,None,None]+hx*(1+self.nodes[None,None,:])/2
        y=self.lo[:,1,None,None]+hy*(1+self.nodes[None,:,None])/2
        tol=2e-5 if self.h['w']==4 else 2e-9
        if max(np.max(abs(self.xy[:,0]-x)),np.max(abs(self.xy[:,1]-y)))>tol: raise ValueError('non-affine or non-GLL uniform geometry')
        self.lo=np.column_stack((-72+iz*hx,ir*hy));self.hi=self.lo+[hx,hy]
        self.cart=True
        self.cage_geometry_source='FP64_saved_native_coordinates' if self.h['w']==8 else 'FP32_saved_coordinates'
        if self.h['w']==4 and self.path.with_name('set.re2').is_file():
            vertices=read_cartesian_vertices(self.path.with_name('set.re2'),len(self.xy))
            ext=np.array([vertices[:,0].min(),vertices[:,0].max(),vertices[:,1].min(),vertices[:,1].max()])
            if np.allclose(ext,[-72,88,0,40],rtol=0,atol=1e-8):self.vertex_scale=A
            elif np.allclose(ext,np.array([-72,88,0,40])*A,rtol=0,atol=1e-10):self.vertex_scale=1.
            else:raise ValueError('re2 physical domain does not match this field')
            self.mesh_vertices=vertices
            self.cage_geometry_source='FP64_re2_bilinear_native_geometry'
    def sample(self,z,r,grad=False):
        z,r=np.broadcast_arrays(z,r); shape=z.shape; p=np.column_stack((z.ravel(),r.ravel())); result=np.full((len(p),3,3 if grad else 1),np.nan)
        for start in range(0,len(p),512):
            q=p[start:start+512]
            if getattr(self,'cart',False):
                iz=np.clip(np.floor((q[:,0]+72)/self.hx).astype(int),0,self.nz-1);ir=np.clip(np.floor(q[:,1]/self.hy).astype(int),0,self.nr-1)
                e=self.lookup[ir,iz]; xi=2*(q[:,0]+72-iz*self.hx)/self.hx-1; eta=2*(q[:,1]-ir*self.hy)/self.hy-1
                good=(abs(xi)<=1+1e-9)&(abs(eta)<=1+1e-9)
            else:
                e,xi,eta,good=self.locate(q)
            if not good.any(): continue
            e=e[good];xi=xi[good];eta=eta[good]; bx=basis(self.nodes,xi);by=basis(self.nodes,eta);f=self.f[e]
            val=np.einsum('qi,qcij,qj->qc',by,f,bx);rr=result[start:start+len(q)];rr[good,:,0]=val
            if grad:
                dx=basis(self.nodes,xi,1);dy=basis(self.nodes,eta,1);fx=np.einsum('qi,qcij,qj->qc',by,f,dx);fy=np.einsum('qi,qcij,qj->qc',dy,f,bx)
                if getattr(self,'cart',False): rr[good,:,1]=fx*2/self.hx;rr[good,:,2]=fy*2/self.hy
                else:
                    m=self.xy[e]; gx=np.einsum('qi,qcij,qj->qc',by,m,dx);gy=np.einsum('qi,qcij,qj->qc',dy,m,bx);det=gx[:,0]*gy[:,1]-gx[:,1]*gy[:,0]
                    rr[good,:,1]=(fx*gy[:,1,None]-fy*gx[:,1,None])/det[:,None];rr[good,:,2]=(-fx*gy[:,0,None]+fy*gx[:,0,None])/det[:,None]
        return result.reshape(shape+(3,3 if grad else 1)) if grad else result[:,:,0].reshape(shape+(3,))
    def locate(self,q):
        # Invert actual spectral geometry; no linear scattered interpolation.
        k=min(40,len(self.xy)); cand=np.asarray(self.tree.query(q,k=k)[1]).reshape(len(q),k)
        chosen=np.zeros(len(q),int); xi=np.zeros(len(q));eta=np.zeros(len(q));good=np.zeros(len(q),bool)
        for j in range(k):
            ii=np.flatnonzero(~good); e=cand[ii,j]; qq=q[ii]; lo=self.lo[e];hi=self.hi[e]; pad=.03*np.maximum(hi-lo,1e-9)
            select=np.all((qq>=lo-pad)&(qq<=hi+pad),axis=1);ii=ii[select];e=e[select];qq=qq[select];lo=lo[select];hi=hi[select]
            if not len(ii): continue
            x=np.clip(2*(qq[:,0]-lo[:,0])/np.maximum(hi[:,0]-lo[:,0],1e-12)-1,-1,1);y=np.clip(2*(qq[:,1]-lo[:,1])/np.maximum(hi[:,1]-lo[:,1],1e-12)-1,-1,1); m=self.xy[e]
            for _ in range(18):
                bx=basis(self.nodes,x);by=basis(self.nodes,y);dx=basis(self.nodes,x,1);dy=basis(self.nodes,y,1)
                v=np.einsum('qi,qcij,qj->qc',by,m,bx)-qq;gx=np.einsum('qi,qcij,qj->qc',by,m,dx);gy=np.einsum('qi,qcij,qj->qc',dy,m,bx);det=gx[:,0]*gy[:,1]-gx[:,1]*gy[:,0]
                with np.errstate(divide='ignore',invalid='ignore'):
                    sx=(v[:,0]*gy[:,1]-v[:,1]*gy[:,0])/det;sy=(-v[:,0]*gx[:,1]+v[:,1]*gx[:,0])/det
                x=np.clip(x-np.nan_to_num(sx,nan=0,posinf=0,neginf=0),-1.5,1.5);y=np.clip(y-np.nan_to_num(sy,nan=0,posinf=0,neginf=0),-1.5,1.5)
                if np.max(np.abs(v))<1e-10: break
            v=np.einsum('qi,qcij,qj->qc',basis(self.nodes,y),m,basis(self.nodes,x))-qq
            tol=3e-6 if self.h['w']==4 else 2e-8
            ok=(abs(x)<=1+tol)&(abs(y)<=1+tol)&(np.max(abs(v),axis=1)<tol)
            sel=ii[ok];chosen[sel]=e[ok];xi[sel]=x[ok];eta[sel]=y[ok];good[sel]=True
            if good.all(): break
        return chosen,xi,eta,good

def rms(x,w): return float(np.sqrt(np.sum(w*x*x)/np.sum(w))) if len(w) and np.sum(w)>0 else np.nan

def surface(f,n):
    x,w=roots_legendre(n);r=np.sqrt(1-x*x);v=f.sample(x,r); un=v[:,0]*x+v[:,1]*r;ut=-v[:,0]*r+v[:,1]*x
    en=rms(un,w);et=rms(ut,w)
    # True sphere-area average, not an unweighted average of angular samples:
    # <f>_S = (4*pi*a^2)^-1 integral_S f dS = .5 integral_-1^1 f(mu) dmu.
    # ut is the signed meridional component along (-sin(theta),cos(theta)).
    return dict(En_rms=en,Et_rms=et,En_squared=en*en,Et_squared=et*et,
                un_surface_mean=float(np.dot(w,un)/2),ut_surface_mean=float(np.dot(w,ut)/2),
                un_surface_mean_absolute=float(np.dot(w,abs(un))/2),ut_surface_mean_absolute=float(np.dot(w,abs(ut))/2),
                En_max_sampled=float(np.max(abs(un))),Et_max_sampled=float(np.max(abs(ut))),Qnet_over_4pi_a2U=float(np.dot(w,un)/2),Qabs_over_4pi_a2U=float(np.dot(w,abs(un))/2),surface_KE_over_U2=float(np.dot(w,un*un+ut*ut)/4))


def native_topology(f,cage_layer=1):
    """Native nodes plus global cut-element incidence for element-local traces.

    Include every neighbour of a cut element. A shared velocity node belongs to
    G2 on ALL incident elements when ANY of them is cut (v12, pp.14 and 17).
    Group membership is global; differential residual values remain local.
    """
    hx,hy=f.hx,f.hy;n=f.n;lo,hi=f.lo,f.hi
    nearest=np.hypot(np.maximum(np.maximum(lo[:,0],-hi[:,0]),0),lo[:,1])
    far=np.hypot(np.maximum(abs(lo[:,0]),abs(hi[:,0])),hi[:,1])
    cut=(nearest<1-1e-12)&(far>1+1e-12)
    base=(nearest<=max(1.3,1+max(hx,hy))+1e-12)&(far>=1-1e-12)
    # Structured indices, independent of element numbering or output order.
    iz=np.rint((lo[:,0]+72)/hx).astype(int);ir=np.rint(lo[:,1]/hy).astype(int)
    neighbours={(int(iz[e])+dz,int(ir[e])+dr) for e in np.flatnonzero(cut)
                for dz in (-1,0,1) for dr in (-1,0,1)}
    base|=np.array([(int(i),int(j)) in neighbours for i,j in zip(iz,ir)])
    sel=np.flatnonzero(base);axis=lo[sel,1]<1e-10
    data=[];cage_keys=set();touching=set()
    for ax in (False,True):
        e=sel[axis==ax];xn=gll(n);yn=glj(n) if ax else xn
        if not len(e):continue
        z=np.broadcast_to(lo[e,0,None,None]+hx*(xn[None,None,:]+1)/2,(len(e),n,n))
        r=np.broadcast_to(lo[e,1,None,None]+hy*(yn[None,:,None]+1)/2,(len(e),n,n))
        s=np.hypot(z,r)
        if hasattr(f,'mesh_vertices'):
            v=f.mesh_vertices[e];lx=(1-xn)/2;rx=(1+xn)/2;ly=(1-yn)/2;ry=(1+yn)/2
            bottom=v[:,:,0,None]*lx+v[:,:,1,None]*rx
            top=v[:,:,3,None]*lx+v[:,:,2,None]*rx
            raw=(bottom[:,:,None,:]*ly[None,None,:,None]+top[:,:,None,:]*ry[None,None,:,None])*f.vertex_scale
            # Native and output radial grids differ beside the axis; verify the
            # original mesh against saved coordinates on a common GLL grid.
            out_raw=raw.copy()
            if ax:out_raw[:,1]=np.einsum('ij,ejk->eik',basis(yn,gll(n)),raw[:,1])
            if np.max(abs(out_raw-f.raw_xy[e]))>8*np.finfo(np.float32).eps*max(np.max(abs(out_raw)),A):
                raise ValueError('re2 reconstruction disagrees with saved field coordinates')
            physical_radius=np.sqrt(raw[:,0]**2+raw[:,1]**2)
            inside=physical_radius<A;s=physical_radius/A
        elif hasattr(f,'raw_xy'):
            raw=f.raw_xy[e].copy()
            # prepost maps the radial coordinate from GLJ to GLL. Restore its
            # native GLJ representation before reconstructing the solver mask.
            if ax:
                stored_radial=raw[:,1].copy()
                raw[:,1]=np.einsum('ij,ejk->eik',basis(gll(n),yn),stored_radial)
                # GLJ and output GLL share the exact two endpoint rows. Keep
                # their stored coordinates, avoiding inverse-interpolation
                # roundoff that can flip rp<a at sphere/element intersections.
                raw[:,1,0,:]=stored_radial[:,0,:]
                raw[:,1,-1,:]=stored_radial[:,-1,:]
            physical_radius=np.sqrt(raw[:,0]**2+raw[:,1]**2)
            inside=physical_radius<A  # production set.usr: if (rp.lt.phys_a)
            s=physical_radius/A
        else:
            # Geometry-only manufactured tests do not carry binary coordinates.
            inside=s<1-1e-12
        cross=np.zeros_like(inside)
        cross[:,1:,:]|=inside[:,1:,:]!=inside[:,:-1,:];cross[:,:-1,:]|=inside[:,1:,:]!=inside[:,:-1,:]
        cross[:,:,1:]|=inside[:,:,1:]!=inside[:,:,:-1];cross[:,:,:-1]|=inside[:,:,1:]!=inside[:,:,:-1]
        keys=np.round(np.column_stack((z.ravel(),r.ravel())),10)
        cage_keys.update(map(tuple,keys[(cross&~inside).ravel()]))
        touching.update(map(tuple,keys[np.broadcast_to(cut[e,None,None],s.shape).ravel()]))
        data.append((ax,e,xn,yn,z,r,s,keys,inside))
    # Single-layer S2: grow from globally synchronized S1, then EXCLUDE S1.
    # Shared coordinate keys reproduce the source's dsop('MXA') shell sync.
    # Preserve the existing S1 reconstruction unchanged for h/p and S1S1.
    seen=set(cage_keys)
    for layer in range(2,cage_layer+1):
        nxt=set()
        for ax,e,xn,yn,z,r,s,keys,inside in data:
            active=np.array([tuple(k) in cage_keys for k in keys]).reshape(s.shape)
            adjacent=np.zeros_like(active)
            adjacent[:,1:,:]|=active[:,:-1,:];adjacent[:,:-1,:]|=active[:,1:,:]
            adjacent[:,:,1:]|=active[:,:,:-1];adjacent[:,:,:-1]|=active[:,:,1:]
            nxt.update(map(tuple,keys[(adjacent&~inside).ravel()]))
        cage_keys=nxt-seen
        seen.update(cage_keys)
    # This is a reconstruction, not a native mask export. The production audit
    # count/min/max guard below MUST pass; it is necessary but not proof of full
    # mask identity. No tolerance or surface offset is adjusted to force a pass.
    return data,cut,cage_keys,touching


def velocity_cage_layer(case):
    """Read the actual selected U layer and reject unsupported topologies.

    Legacy h/p metadata may omit topology; their established default is S1.
    """
    path=case/'CASE_META.json'
    m=json.loads(path.read_text()) if path.is_file() else {}
    topology=m.get('u_topology',m.get('topology','S1S1'))
    match=re.fullmatch(r'Uout[_-]S([12])',topology) or re.fullmatch(r'S([12])S[12]',topology)
    if not match:raise ValueError('Unsupported exterior velocity-cage topology: '+str(topology))
    return int(match.group(1))


def native_groups(grid,ss,cut_element,keys,cage,cut_incident):
    exterior=ss>1+1e-10;group=np.zeros(ss.shape,int)
    if grid=='velocity':
        near_cut=np.array([tuple(k) in cut_incident for k in keys]).reshape(ss.shape)
    else:
        near_cut=np.broadcast_to(cut_element[:,None,None],ss.shape)
    group[exterior&~near_cut&(ss<=1.3)]=1
    group[exterior&near_cut]=2
    if grid=='velocity':group[exterior&cage]=3
    return group

def surface_traction(f,x):
    r=np.sqrt(np.maximum(0,1-x*x)); v=f.sample(x,r,True)
    n=np.column_stack((x,r)); tang=np.column_stack((-r,x)); G=v[:,:2,1:]
    S=G+G.transpose(0,2,1)
    visc=np.einsum('qi,qij,qj->q',n,S,n)
    shear=np.einsum('qi,qij,qj->q',tang,S,n)
    return v[:,2,0],visc,shear

def surface_bf_errors(f,bf,ns):
    x,w=roots_legendre(ns);p,v,t=surface_traction(f,x);bp,bv,bt=surface_traction(bf,x)
    ok=np.isfinite(np.column_stack((p,v,t,bp,bv,bt))).all(axis=1)
    row=dict(coverage=float(w[ok].sum()/w.sum()),points=int(ok.sum()),total_points=ns)
    if not ok.all(): return row
    p-=np.average(p,weights=w);bp-=np.average(bp,weights=w);Rea=RHO*getattr(f,'velocity_scale',U)*A/MU
    sig=-Rea*p+v;bsig=-Rea*bp+bv
    for k,d,b in [('p_surface_gaugefree',p-bp,bp),('shear_surface',t-bt,bt),('traction_normal_gaugefree',sig-bsig,bsig)]:
        row[k+'_L2']=rms(d,w)/max(rms(b,w),1e-300);row[k+'_L2_absolute']=rms(d,w);row[k+'_Linf_sampled']=float(np.max(abs(d)))
    return row

def native_group_metrics(f,case,older=None):
    # On native velocity GLL/GLJ and pressure GL/GJ grids, reconstructed from postpost GLL fields.
    # Physical coordinates normalized by a; u by U; p by rho U^2.
    hx,hy=f.hx,f.hy;n=f.n;P=n-1;Rea=RHO*getattr(f,'velocity_scale',U)*A/MU
    lo,hi=f.lo,f.hi
    cage_layer=velocity_cage_layer(case)
    data,cut,cage_keys,cut_incident=native_topology(f,cage_layer)
    out=[];total=0;minc=np.inf;maxc=-np.inf
    samples={}
    def add(metric,g,v,w):
        if len(v):samples.setdefault((metric,g),[]).append((np.array(v),np.array(w)))
    for ax,e,xn,yn,z,r,s,keys,inside in data:
        cage=np.array([tuple(k) in cage_keys for k in keys]).reshape(s.shape)&~inside;total+=int(cage.sum())
        if cage.any():minc=min(minc,s[cage].min());maxc=max(maxc,s[cage].max())
        for grid in ('velocity','pressure'):
            xx=xn if grid=='velocity' else roots_legendre(n-2)[0]
            yy=yn if grid=='velocity' else (roots_jacobi(n-2,0,1)[0] if ax else roots_legendre(n-2)[0])
            bx=basis(f.nodes,xx);by=basis(f.nodes,yy);dx=basis(f.nodes,xx,1)*2/hx;dy=basis(f.nodes,yy,1)*2/hy;dxx=basis(f.nodes,xx,2)*(2/hx)**2;dyy=basis(f.nodes,yy,2)*(2/hy)**2
            ff=f.f[e];eval2=lambda b,c:np.einsum('ij,ecjk,lk->ecil',b,ff,c,optimize=True)
            v=eval2(by,bx);vz=eval2(by,dx);vr=eval2(dy,bx)
            zz=np.broadcast_to(lo[e,0,None,None]+hx*(xx[None,None,:]+1)/2,(len(e),len(yy),len(xx)));rr=np.broadcast_to(lo[e,1,None,None]+hy*(yy[None,:,None]+1)/2,zz.shape);ss=np.hypot(zz,rr)
            onaxis=abs(rr)<1e-12; inv=np.divide(1.,rr,out=np.zeros_like(rr),where=~onaxis)
            div=vz[:,0]+vr[:,1]+np.where(onaxis,vr[:,1],v[:,1]*inv)
            wx=quad_weights(xx);wy=quad_weights(yy,ax);w=np.broadcast_to((hx/2)*(hy/2)*wx[None,None,:]*wy[None,:,None],zz.shape).copy()*2*np.pi
            w*=hy/2 if ax else rr
            group=native_groups(grid,ss,cut[e],keys,cage,cut_incident)
            # Pin-S1 pressure cages are interior; no exterior pressure-cage G3.
            for g in (1,2,3):
                mask=group==g;add('continuity_'+grid,g,div[mask],w[mask])
            if grid=='velocity':
                vzz=eval2(by,dxx);vrr=eval2(dyy,bx)
                lapz=vzz[:,0]+vrr[:,0]+np.where(onaxis,vrr[:,0],vr[:,0]*inv)
                lapr=vzz[:,1]+vrr[:,1]+np.where(onaxis,.5*vrr[:,1],vr[:,1]*inv-v[:,1]*inv**2)
                # dimensionless a^2/(mu U) times steady spatial NS residual.
                mz=Rea*(v[:,0]*vz[:,0]+v[:,1]*vr[:,0]+vz[:,2])-lapz
                mr=Rea*(v[:,0]*vz[:,1]+v[:,1]*vr[:,1]+vr[:,2])-lapr
                mom=np.hypot(mz,mr)
                for g in (1,2,3):
                    mask=group==g;add('momentum_spatial',g,mom[mask],w[mask])
                if older is not None:
                    # Coarse checkpoint derivative, NOT the actual solver BDF2 residual.
                    f06,f08=older
                    dfield=(3*ff[:,:2]-4*f08.f[e,:2]+f06.f[e,:2])/(2*.2)
                    dtime=np.einsum('ij,ecjk,lk->ecil',by,dfield,bx,optimize=True)
                    fac=RHO*A*A/MU # seconds multiplying du*/dt
                    proxy=np.hypot(mz+fac*dtime[:,0],mr+fac*dtime[:,1])
                    for g in (1,2,3):
                        mask=group==g;add('momentum_checkpoint_proxy',g,proxy[mask],w[mask])
    audit=case/'stage37_cage_audit.dat';expected=np.nan;emin=np.nan;emax=np.nan;radius_tolerance=1e-8;audit_source='missing'
    if audit.is_file():
        lines=[l.split() for l in audit.read_text().splitlines() if l.strip() and not l.lstrip().startswith('#')];
        if lines:
            expected,emin,emax=map(float,(lines[-1][2],lines[-1][4],lines[-1][5]));audit_source=str(audit.resolve())
    else:
        info=cage_log_info(case)
        expected=info.get('Ucage_count',np.nan);emin=info.get('Ucage_min',np.nan);emax=info.get('Ucage_max',np.nan)
        radius_tolerance=1e-7  # legacy log prints only 8 significant digits
        audit_source=info.get('cage_audit_source','missing')
    valid=bool(np.isfinite(expected) and expected==total and abs(emin-minc)<radius_tolerance and abs(emax-maxc)<radius_tolerance)
    # Fail closed on unverified cage reconstruction (e.g. FP roundoff at surface).
    for metric in ('continuity_velocity','continuity_pressure','momentum_spatial','momentum_checkpoint_proxy'):
        for g in (1,2,3):
            arr=samples.get((metric,g),[]);v=np.concatenate([a[0] for a in arr]) if arr else np.array([]);w=np.concatenate([a[1] for a in arr]) if arr else np.array([])
            good=valid or metric=='continuity_pressure'
            out.append(dict(metric=metric,group='G'+str(g),count=len(v),L2_rms=rms(v,w) if good else np.nan,Linf_sampled=float(np.max(abs(v))) if len(v) and good else np.nan,cage_reconstructed=total,cage_expected=expected,cage_count_match=valid,cage_min=minc,cage_max=maxc,cage_expected_min=emin,cage_expected_max=emax,cage_audit_source=audit_source,cage_radius_tolerance=radius_tolerance,cage_geometry_source=getattr(f,'cage_geometry_source','manufactured'),group_policy=GROUP_POLICY,residual_form='pointwise_differential',velocity_values='element_local_traces',cage_validation='aggregate_count_and_radius_only',original_discrete_momentum=False,postprocess_version=POSTPROCESS_VERSION))
    return out

def volume_grid(lo,hi,ns,nt):
    a,wa=roots_legendre(ns);b,wb=roots_legendre(nt);s=(hi+lo)/2+(hi-lo)/2*a
    z=s[:,None]*b[None,:];r=s[:,None]*np.sqrt(1-b[None,:]**2);w=2*np.pi*s[:,None]**2*(hi-lo)/2*wa[:,None]*wb[None,:]
    return z,r,w

def reference_errors(f,bf,ns,nt):
    result=[]
    for region,(lo,hi) in REGIONS.items():
        z,r,w=volume_grid(lo,hi,ns,nt);v=f.sample(z,r,True)
        cache=getattr(bf,'sample_cache',{});key=(region,ns,nt)
        if key not in cache:cache[key]=bf.sample(z,r,True)
        bf.sample_cache=cache;b=cache[key]
        ok=np.isfinite(v).all(axis=(2,3))&np.isfinite(b).all(axis=(2,3)); coverage=float(w[ok].sum()/w.sum());row=dict(region=region,coverage=coverage,points=int(ok.sum()),total_points=ok.size)
        if not ok.all():result.append(row);continue
        v=v[ok];b=b[ok];w=w[ok];diff=v-b;rad=r[ok]
        # Full 3D axisymmetric vector gradient includes u_R/R.
        gd=np.sqrt(np.sum(diff[:,:2,1:]**2,axis=(1,2))+(diff[:,1,0]/rad)**2);gb=np.sqrt(np.sum(b[:,:2,1:]**2,axis=(1,2))+(b[:,1,0]/rad)**2)
        pn=v[:,2,0]-np.average(v[:,2,0],weights=w);pb=b[:,2,0]-np.average(b[:,2,0],weights=w);dp=pn-pb
        for key,d,ref in [('u_L2',np.linalg.norm(diff[:,:2,0],axis=1),np.linalg.norm(b[:,:2,0],axis=1)),('uz_L2',diff[:,0,0],b[:,0,0]),('ur_L2',diff[:,1,0],b[:,1,0]),('p_L2_gaugefree',dp,pb),('u_H1_semi',gd,gb)]:
            row[key]=rms(d,w)/max(rms(ref,w),1e-300);row[key+'_absolute']=rms(d,w);row[key+'_Linf_sampled']=float(np.max(abs(d)))
        result.append(row)
    return result

def numeric_rows(path,ncol):
    if not path.is_file(): return np.empty((0,ncol))
    rows=[]
    for line in path.read_text(errors='replace').splitlines():
        if not line.strip() or line.lstrip().startswith('#'):continue
        try: row=[float(s.replace('D','E')) for s in line.split()[:ncol]]
        except ValueError:continue
        if len(row)==ncol and np.isfinite(row).all():rows.append(row)
    return np.array(rows).reshape(-1,ncol)


@lru_cache(None)
def cage_log_info(case):
    info={}
    number=r'([0-9.EeDd+\-]+)'
    for path in sorted(case.glob('slurm_*.log'),key=lambda p:p.stat().st_mtime,reverse=True):
        text=path.read_text(errors='replace')
        for kind,key in (('u','U'),('p','P')):
            pattern=r'Physalis cage_'+kind+r' nodes=\s*(\d+)\s+r/a\[min,max\]=\s*'+number+r'\s+'+number
            found=re.findall(pattern,text)
            if found:
                count,lo,hi=found[-1];info.update({key+'cage_count':int(count),key+'cage_min':float(lo.replace('D','E')),key+'cage_max':float(hi.replace('D','E'))})
        if info:return {**info,'cage_audit_source':str(path.resolve())}
    return info

def writecsv(p,rows):
    if not rows:
        # Do not leave data from an earlier processing run behind.
        p.parent.mkdir(parents=True,exist_ok=True);p.write_text('',encoding='utf-8');return
    keys=list(dict.fromkeys(k for row in rows for k in row));p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)

def getmeta(case,study='h'):
    m=json.loads((case/'CASE_META.json').read_text()) if (case/'CASE_META.json').is_file() else {}
    # geometry authority is set.box, not rounded directory names / stale cases.csv.
    lines=[x.strip() for x in (case/'set.box').read_text().splitlines() if x.strip() and not x.lstrip().startswith('#')];i=next(i for i,x in enumerate(lines) if x.lower()=='box');nz,nr=map(lambda x:abs(int(x)),lines[i+1].split()[:2]);hz=160/nz;hr=40/nr
    if m.get('Nel',nz*nr)!=nz*nr:raise ValueError('metadata/box disagreement')
    par={}
    if (case/'set.par').is_file():
        for line in (case/'set.par').read_text().splitlines():
            if '=' in line and not line.strip().startswith(('#',';')):
                k,v=line.split('=',1);par[k.strip().lower()]=v.strip().split()[0]
    dt=float(par.get('dt',m.get('dt',np.nan)));steps=int(par.get('numsteps',m.get('numSteps',0)));
    config={'P':m.get('P',7-1),'N':m.get('harmonic_degree_N',m.get('N',m.get('HN','unknown'))),'GL':m.get('GL',m.get('GL_order','unknown')),'q_over_a':m.get('q_over_a','unknown'),'topology':m.get('topology','unknown')}
    checks=[] if study in GL_STUDIES else [('GL',48 if study in RE_STUDIES else 64)]
    if study not in N_STUDIES:checks.append(('N',3 if study in GL_STUDIES+RE_STUDIES else 4))
    fixed_q={'n114':1.14,'n120':1.2,'gl114':1.14,'gl120':1.2,'re114':1.14,'re120':1.2}
    if study not in Q_STUDIES:checks.append(('q_over_a',fixed_q.get(study,1.3)))
    if study=='h':checks.insert(0,('P',6))
    elif (nz,nr)!=(160,40):raise ValueError(study+'-study requires fixed h/a=1 (160 x 40 elements)')
    if study in PARAMETER_STUDIES:
        checks.insert(0,('P',6))
        allowed=('S1S1','S2S2') if study in Q_STUDIES else ('S1S1',)
        if config['topology'] not in allowed:raise ValueError(study+'-study topology is not supported: '+str(config['topology']))
        if not np.isfinite(float(config['q_over_a'])) or float(config['q_over_a'])<=1:raise ValueError('Invalid sampling radius q/a')
        match=re.search(r'_Q(\d+)_',case.name)
        if match and not np.isclose(int(match.group(1))/1000,float(config['q_over_a']),rtol=0,atol=1e-10):raise ValueError('Directory/metadata q/a disagreement')
        expected_mode=1008 if config['topology']=='S1S1' else 1023
        if m.get('stage9_cage_mode')!=expected_mode:raise ValueError('q/a cage topology/mode disagreement')
        config.update(u_topology=m['u_topology'],p_topology=m['p_topology'],stage9_cage_mode=expected_mode,
                      a03_free_velocity_mask_active=m.get('a03_free_velocity_mask_active',expected_mode==1008),
                      harmonic_sampling_q_over_a=m.get('harmonic_sampling_q_over_a',config['q_over_a']),
                      cv_control_surface_q_over_a=m.get('cv_control_surface_q_over_a',1.3 if study=='qa' else 'unknown'),
                      source_stage=m.get('stage','unknown'),source_usr_blob=m.get('source_usr_blob','unknown'),
                      reference_usr_sha256=m.get('reference_usr_sha256',m.get('source_usr_sha256','unknown')))
        uinf=float(m.get('Uinf',U));reynolds=float(m.get('Re',2*A*RHO*uinf/MU))
        if not np.isfinite(uinf) or uinf<=0 or not np.isclose(reynolds,2*A*RHO*uinf/MU,rtol=1e-10,atol=1e-10):raise ValueError('Re/Uinf/fluid-scale disagreement')
        if not np.isclose(float(par.get('density',RHO)),RHO) or not np.isclose(abs(float(par.get('viscosity',MU))),MU):raise ValueError('This postprocessor requires rho=1 and mu=1e-4 in physical units')
        config.update(Uinf=uinf,Re=reynolds,velocity_normalization=uinf,pressure_normalization=RHO*uinf*uinf)
    if study in N_STUDIES:
        degree=float(config['N'])
        if not np.isfinite(degree) or degree!=int(degree) or not 1<=degree<=8:raise ValueError('Active harmonic degree N must be an integer from 1 to 8')
        config['N']=int(degree)  # harmonic_degree_N is authoritative; legacy lmax remains 3.
        match=re.search(r'_HN(\d+)_',case.name)
        if match and int(match.group(1))!=config['N']:raise ValueError('Directory/metadata harmonic N disagreement')
    if study in GL_STUDIES:
        order=float(config['GL'])
        if not np.isfinite(order) or order!=int(order) or order<2:raise ValueError('GL order must be an integer >=2')
        config['GL']=int(order)
        match=re.fullmatch(r'GL0*(\d+)',case.name)
        if match and int(match.group(1))!=config['GL']:raise ValueError('Directory/metadata GL order disagreement')
    if study in RE_STUDIES:
        if 'Uinf' not in m or 'Re' not in m:raise ValueError('Re validation requires explicit Re and Uinf metadata')
        if config['Re'] not in (1,10,100):raise ValueError('Re validation expects Re=1,10,100')
        match=re.fullmatch(r'Re0*(\d+)',case.name)
        if match and int(match.group(1))!=config['Re']:raise ValueError('Directory/metadata Reynolds number disagreement')
        ref=BF24_BY_RE[int(config['Re'])]
        config.update(Cd_BF24=ref[0],Cd_BF24_pressure=ref[1],Cd_BF24_viscous=ref[2],
                      drag_reference_kind='measured final BF P24, same Re')
    if int(config['P'])<3:raise ValueError('PN-PN-2 study requires P>=3')
    for key,val in checks:
        if config[key]!='unknown' and not np.isclose(float(config[key]),val,rtol=0,atol=1e-10):raise ValueError(study+'-study configuration mismatch: '+key)
    return dict(case=case.name,dataset=case.parent.parent.name,input_directory=str(case.resolve()),study=study,final_time=dt*steps,h=math.sqrt(hz*hr),hz=hz,hr=hr,Nz=nz,Nr=nr,Nel=nz*nr,mesh_family='square' if nz==4*nr else 'rectangular_uniform',MPI=m.get('MPI_ranks','unknown'),dt=dt,expected_steps=steps,**config)

def fields(case):
    out={}; rejected=[]
    for p in sorted(case.glob('set0.f[0-9][0-9][0-9][0-9][0-9]')):
        try:
            h=header(p);t=round(h['t'],8)
            if t in out:raise ValueError('duplicate checkpoint time')
            out[t]=p
        except Exception as e:rejected.append(str(p)+': '+str(e))
    return out,rejected


def bf_reynolds(path):
    """Identify a BF field's Re without assuming every reference is Re100."""
    for part in reversed(Path(path).parts):
        match=re.search(r'(?:^|_)Re0*(\d+)(?:_|$)',part)
        if match:return int(match.group(1))
    return None


def load_bf_fields(args,reynolds=None,velocity_scale=U):
    if args.section31_only:return {}
    bfdir=args.bf_dir or Path('/blue/bala1s/jungyun.kim/NekPhysalis_GitHub/nek5000-2d/Reference_BF/BF_Re100_P_24')
    if reynolds is None:
        paths=list(args.bf_field)+list(bfdir.glob('set0.f[0-9][0-9][0-9][0-9][0-9]'))
    else:
        # An unknown or different-Re explicit field is not silently reused.
        paths=[p for p in args.bf_field if bf_reynolds(p)==int(reynolds)]
        candidates=[bfdir] if bf_reynolds(bfdir)==int(reynolds) else []
        parent=bfdir.parent if bf_reynolds(bfdir) is not None else bfdir
        candidates.extend(p for p in parent.glob('*') if p.is_dir() and bf_reynolds(p)==int(reynolds))
        for directory in set(candidates):paths.extend(directory.glob('set0.f[0-9][0-9][0-9][0-9][0-9]'))
    result={};geometry=None
    for path in sorted(set(paths)):
        try:
            h=header(path)
            if h['n']!=25:raise ValueError('BF reference requires P24 (25 points per direction)')
            if 'X' in h['code'] and geometry is None:geometry=Field(path,bf=True,velocity_scale=velocity_scale).xy
            if round(h['t'],8) not in (.4,1.):continue
            b=Field(path,geometry=geometry,bf=True,velocity_scale=velocity_scale)
            if not np.allclose([b.lo[:,0].min(),b.hi[:,0].max(),b.lo[:,1].min(),b.hi[:,1].max()],[-72,88,0,40],atol=2e-4,rtol=0):raise ValueError('BF physical domain mismatch')
            result[round(h['t'],8)]=b
        except Exception as exc:print('BF WARNING:',path,exc,flush=True)
    if not result:print('No same-Re BF field at matching checkpoint time; BF field comparisons skipped.',flush=True)
    return result

# Fixed publication selection; keep physical h values for the log axis.
SELECTED = [(96,24,'1.667'),(100,25,'1.600'),(132,33,'1.212'),
            (136,34,'1.176'),
            (144,36,'1.111'),(160,40,'1.000'),
            (200,50,'0.800'),(256,64,'0.625'),(320,80,'0.500'),
            (400,100,'0.400'),(512,128,'0.3125')]
H_TICKS = [math.sqrt(6400/(nz*nr)) for nz,nr,_ in SELECTED]
H_LABELS = [label for _,_,label in SELECTED]
SELECTED_GEOMETRY = {(nz,nr) for nz,nr,_ in SELECTED}
PLOT_POINTS = []

def selected_row(row):
    """Apply the same mesh selection to cached and freshly computed data."""
    if row.get('study') in ('p',)+PARAMETER_STUDIES:return int(row['P'])>=3
    if 'Nz' in row and 'Nr' in row:
        return (int(row['Nz']),int(row['Nr'])) not in EXCLUDED_H_MESHES
    if 'h' in row:
        return any(np.isclose(float(row['h']),h,rtol=0,atol=1e-10) for h in H_TICKS)
    return True


def case_label(row):
    if row.get('study') in Q_STUDIES:return f'{row["topology"]}, q/a={float(row["q_over_a"]):.3f}'
    if row.get('study') in N_STUDIES:return f'N={int(row["N"])}'
    if row.get('study') in GL_STUDIES:return f'GL={int(row["GL"])}'
    if row.get('study') in RE_STUDIES:return f'Re={float(row["Re"]):g}'
    return f'P={int(row["P"])}' if row.get('study')=='p' else f'h/a={row["h"]:.6g}'


def study_sort_key(row):
    key=STUDY_AXES[ACTIVE_STUDY]
    return -row[key] if key=='h' else float(row[key])


def table_filename(name,study):
    summary=('qa_summary' if study in Q_STUDIES else 'n_summary' if study in N_STUDIES
             else 'gl_summary' if study in GL_STUDIES else 're_summary' if study in RE_STUDIES
             else 'p_summary' if study=='p' else 'h_summary')
    return (summary if name=='h_summary' else name)+'.csv'


def configure_plot_study(tables,study):
    global ACTIVE_STUDY,P_ORDERS,Q_VALUES,N_VALUES,GL_VALUES,RE_VALUES,H_TICKS,H_LABELS,SELECTED_GEOMETRY
    ACTIVE_STUDY=study
    if study=='h':
        selected=[r for r in tables['h_summary'] if r.get('status')==COMPLETE_STATUS and selected_row(r)]
        H_TICKS=sorted({float(r['h']) for r in selected},reverse=True)
        H_LABELS=[f'{h:.4f}' if np.isclose(h,.3125) else f'{h:.3f}' for h in H_TICKS]
        SELECTED_GEOMETRY={(int(r['Nz']),int(r['Nr'])) for r in selected}
    P_ORDERS=sorted({int(r['P']) for r in tables['h_summary']
                     if r.get('status')==COMPLETE_STATUS and selected_row(r)})
    Q_VALUES=sorted({float(r['q_over_a']) for r in tables['h_summary']
                     if r.get('status')==COMPLETE_STATUS and selected_row(r)}) if study in Q_STUDIES else []
    N_VALUES=sorted({int(r['N']) for r in tables['h_summary']
                     if r.get('status')==COMPLETE_STATUS and selected_row(r)}) if study in N_STUDIES else []
    GL_VALUES=sorted({int(r['GL']) for r in tables['h_summary']
                     if r.get('status')==COMPLETE_STATUS and selected_row(r)}) if study in GL_STUDIES else []
    RE_VALUES=sorted({float(r['Re']) for r in tables['h_summary']
                     if r.get('status')==COMPLETE_STATUS and selected_row(r)}) if study in RE_STUDIES else []

def readcsv(path):
    """Read cached numeric values without converting missing values to zero."""
    if not path.is_file():return []
    def value(x):
        if x=='':return np.nan
        if x in ('True','False'):return x=='True'
        if re.fullmatch(r'[+-]?\d+',x):return int(x)
        try:return float(x)
        except ValueError:return x
    with path.open(newline='',encoding='utf-8-sig') as f:
        return [{k:value(v) for k,v in r.items()} for r in csv.DictReader(f)]

TABLE_NAMES = ('case_status','BF_status','h_summary','surface_history','surface_quadrature',
               'regional_residuals','BF_field_errors','BF_surface_errors','BF_quadrature_check',
               'force_history','lamb_history','cage_geometry','surface_checkpoint_fluctuation_proxy')

def cached_profiles(out,tables):
    """Reconstruct only plotting inputs; do not recalculate or overwrite raw CSVs."""
    meta={r['case']:r for r in tables['h_summary'] if selected_row(r)}
    profiles=[];stress=[];profiledata={}
    for case,m in meta.items():
        p=out/'surface'/f'{case}_t{m["time"]:g}.csv'
        rows=readcsv(p)
        if not rows:continue
        angle=np.array([r['theta_deg'] for r in rows])
        profiles.append((case_label(m),angle,np.array([[r['un_over_U'],r['ut_over_U'],r['p_gaugefree_over_rhoU2']] for r in rows])))
        stress.append((case_label(m),angle,np.array([[r['p_gaugefree_over_rhoU2'],r['shear_over_muU_a'],r['normal_traction_gaugefree_over_muU_a']] for r in rows])))
    for path in sorted((out/'profiles').glob('BF_profiles*.csv')):
        match=re.fullmatch(r'BF_profiles_(?:Re([^_]+)_)?t([^_]+)_z(.+)\.csv',path.name)
        if not match:continue
        d={}
        for row in readcsv(path):
            case=row['case']
            if case!='BF' and case not in meta:continue
            d.setdefault(case,[]).append(row)
        if d:
            reynolds,t,z=match.groups();key=(float(t),float(z),float(reynolds)) if reynolds is not None else (float(t),float(z))
            profiledata[key]={case:(np.array([r['R_over_a'] for r in rr]),
                np.array([[r['uz_over_U'],r['ur_over_U'],r['p_profile_gaugefree'],r['speed_over_U']] for r in rr])) for case,rr in d.items()}
    return profiles,stress,profiledata

def selected_case(d):
    # Match exact mesh dimensions, not rounded directory names.
    lines=[x.strip() for x in (d/'set.box').read_text().splitlines()
           if x.strip() and not x.lstrip().startswith('#')]
    i=next(i for i,x in enumerate(lines) if x.lower()=='box')
    return tuple(abs(int(x)) for x in lines[i+1].split()[:2]) not in EXCLUDED_H_MESHES


def resolve_study_root(root,study='h'):
    """Accept either the case parent or its containing 2d-pnpn2-a03 folder."""
    root=Path(root).resolve()
    has_cases=lambda p:bool(study_case_dirs(p))
    direct=has_cases(root)
    # Prefer the explicit A03consistent folder when both versions exist;
    # accept the shorter folder names shown in the user's HPC layout.
    candidates=[root/name for name in (STUDY_FOLDERS[study],)+STUDY_ALIASES.get(study,())]
    nested=next((p for p in candidates if has_cases(p)),candidates[0])
    known_names={name:key for key,canonical in STUDY_FOLDERS.items()
                 for name in (canonical,)+STUDY_ALIASES.get(key,())}
    if direct and root.name in known_names and known_names[root.name]!=study:
        return candidates[0]  # A direct N1140 collection is not an N1200 collection.
    if direct and has_cases(nested):
        raise ValueError('Two case collections found. Pass --root to the intended case parent explicitly.')
    return nested if not direct and has_cases(nested) else root


def section31_assessment(out,tables):
    final=[r for r in tables['h_summary'] if selected_row(r) and r.get('status')==COMPLETE_STATUS]
    regional=[r for r in tables['regional_residuals'] if selected_row(r) and r.get('time')==r.get('final_time',1.)]
    current=[r for r in regional if r.get('group_policy')==GROUP_POLICY]
    quad=[]
    for r in final:
        q={int(a['Ns']):a for a in tables['surface_quadrature'] if a['case']==r['case']}
        ns=int(r.get('surface_Ns',1024));high=q.get(2*ns);low=q.get(ns)
        changes={k:abs(high[k]-low[k])/max(abs(high[k]),1e-300) for k in ('En_rms','Et_rms')} if low and high else {}
        quad.append(dict(case=r['case'],h=r['h'],surface_Ns=ns,comparison_Ns=2*ns,
            **{k+'_relative_change':v for k,v in changes.items()},
            quadrature_pass=bool(changes and max(changes.values())<=.001),relative_tolerance=.001))
    invalid=sorted({r['case'] for r in current if not r.get('cage_count_match',False)})
    expected={(int(r['Nz']),int(r['Nr'])) for r in tables['case_status'] if r.get('Nz') and selected_row(r)}
    available={(int(r['Nz']),int(r['Nr'])) for r in final}
    result=dict(postprocess_version=POSTPROCESS_VERSION,draft='NekPhysalis_draft_v12, section 3.1, pp.13-17',
        surface_equations='45-47 / 52-54: raw SEM velocity, independent GL quadrature on s/a=1',
        surface_RMS_and_mean_square=True,
        surface_average='sphere-area weighted independent GL quadrature; signed meridional ut and absolute-value averages reported separately',
        native_continuity_points='GL(P-1) x GL(P-1); axis-adjacent radial Gauss-Jacobi(0,1)',
        native_momentum_points='GLL(P+1) x GLL(P+1); axis-adjacent radial GLJ(0,1)',
        residual_equation='49: differential; spatial is steady-only; checkpoint proxy is not solver BDF',
        original_unmasked_discrete_momentum_equations_48_55='NOT_AVAILABLE: runtime H, G, b_u and assembled M_u residual were not exported',
        all_section31_requirements_satisfied=False,group_policy=GROUP_POLICY,
        mass_norm='axisymmetric mass-weighted RMS; Linf over native samples; separate element traces for differential GLL residuals',
        study=ACTIVE_STUDY,
        datasets=sorted({r.get('dataset','unknown') for r in final}),
        input_directories=sorted({r.get('input_directory','unknown') for r in final}),
        snapshot_times=sorted({float(r['time']) for r in final}),
        field_precision_bytes=sorted({int(r['field_precision_bytes']) for r in final}),
        completed_polynomial_orders=P_ORDERS if ACTIVE_STUDY=='p' else [],
        completed_sampling_radii=Q_VALUES if ACTIVE_STUDY in Q_STUDIES else [],
        completed_harmonic_degrees=N_VALUES if ACTIVE_STUDY in N_STUDIES else [],
        completed_GL_orders=GL_VALUES if ACTIVE_STUDY in GL_STUDIES else [],
        completed_Reynolds_numbers=RE_VALUES if ACTIVE_STUDY in RE_STUDIES else [],
        topologies=sorted({r.get('topology','unknown') for r in final}),
        pending_sampling_cases=[dict(case=r['case'],q_over_a=r.get('q_over_a'),status=r['status']) for r in tables['case_status'] if r.get('status')!=COMPLETE_STATUS] if ACTIVE_STUDY in Q_STUDIES else [],
        pending_harmonic_degrees=sorted({int(r['N']) for r in tables['case_status'] if r.get('N') is not None and r.get('status')!=COMPLETE_STATUS}) if ACTIVE_STUDY in N_STUDIES else [],
        pending_GL_orders=sorted({int(r['GL']) for r in tables['case_status'] if r.get('GL') is not None and r.get('status')!=COMPLETE_STATUS}) if ACTIVE_STUDY in GL_STUDIES else [],
        pending_Reynolds_numbers=sorted({float(r['Re']) for r in tables['case_status'] if r.get('Re') is not None and r.get('status')!=COMPLETE_STATUS}) if ACTIVE_STUDY in RE_STUDIES else [],
        normalization='u/Uinf and p/(rho*Uinf^2); Uinf from each case; momentum scaled by a^2/(mu*Uinf)',
        velocity_scales=sorted({float(r.get('Uinf',U)) for r in final}),
        free_velocity_mask_active=sorted({str(r.get('a03_free_velocity_mask_active','unknown')) for r in final}) if ACTIVE_STUDY in PARAMETER_STUDIES else [],
        control_surface_radii=sorted({str(r.get('cv_control_surface_q_over_a','unknown')) for r in final}) if ACTIVE_STUDY in PARAMETER_STUDIES else [],
        source_stages=sorted({r.get('source_stage','unknown') for r in final}) if ACTIVE_STUDY in PARAMETER_STUDIES else [],
        velocity_cage_reconstruction='single graph layer read from U topology (S1 or S2); shared-node shell synchronization',
        pending_polynomial_orders=sorted({int(r['P']) for r in tables['case_status'] if r.get('P') is not None and r.get('status')!=COMPLETE_STATUS}) if ACTIVE_STUDY=='p' else [],
        fixed_h_over_a=1.0 if ACTIVE_STUDY in ('p',)+PARAMETER_STUDIES else None,
        missing_final_meshes=[dict(Nz=i,Nr=j,h_over_a=math.sqrt(6400/(i*j))) for i,j in sorted(expected-available)] if ACTIVE_STUDY=='h' else [],
        finest_h03125_complete=(512,128) in available if ACTIVE_STUDY=='h' and (512,128) in expected else None,
        excluded_meshes=[dict(Nz=140,Nr=35,h_over_a=160/140),dict(Nz=73,Nr=18,h_over_a=math.sqrt(6400/(73*18)))] if ACTIVE_STUDY=='h' else [],
        cases_with_unverified_cage_reconstruction=invalid,legacy_regional_rows_not_usable=len(regional)-len(current),
        surface_quadrature=quad,
        limitations=['Reconstructed cage count and radius checks are not a full native-mask identity check.',
                     'GLL pointwise divergence is an auxiliary diagnostic, not the GL continuity constraint.',
                     'Original weak momentum residual cannot be recovered from five sparse saved fields.',
                     'No h=0.3125 values are inferred from other meshes or incomplete cached fields.'])
    writecsv(out/'surface_quadrature_independence.csv',quad)
    (out/'section31_methodology_status.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    return result

def reference_line(ax,value,label,name):
    line=ax.axhline(value,color='black',ls='--',lw=1.3,label=label,zorder=4)
    line.set_gid('reference_zero' if value==0 else 'reference_bf24')
    REFERENCE_LINE_AUDIT.append(dict(figure=name,panel=ax.figure.axes.index(ax),
        value=float(value),label=label,color='black',linestyle='--'))


def zero_reference(ax,name,log=False):
    values=np.concatenate([np.asarray(line.get_ydata(),dtype=float).ravel()
                           for line in ax.lines]) if ax.lines else np.array([])
    finite=values[np.isfinite(values)]
    ax._reference_nonnegative=bool(len(finite) and np.min(finite)>=0)
    if log:
        positive=np.abs(finite[finite!=0])
        threshold=10.**(math.floor(math.log10(float(positive.min())))-1) if len(positive) else 1e-6
        ax.set_yscale('symlog',linthresh=threshold,linscale=.5)
    reference_line(ax,0.,'Theoretical = 0',name)


def saveplot(out,name,rows,ys,ylabel,log=True,group=None,href=None,zero=False,reference_lines=None,reference_curves=None):
    fig,ax=plt.subplots(figsize=(10.4,4.4)); anydata=False
    xkey=STUDY_AXES[ACTIVE_STUDY]
    for series,(key,label) in enumerate(ys):
        for typ,marker in [('square','o'),('rectangular_uniform','s')]:
            rr=sorted([r for r in rows if selected_row(r) and r.get('mesh_family')==typ and (group is None or r.get('group')==group) and np.isfinite(r.get(key,np.nan)) and (not log or zero or r[key]>0)],key=lambda r:r[xkey])
            PLOT_POINTS.extend(dict(figure=name,series=key,case=r['case'],study=ACTIVE_STUDY,h=r['h'],P=r['P'],N=r.get('N'),GL=r.get('GL'),Re=r.get('Re'),Uinf=r.get('Uinf',U),q_over_a=r.get('q_over_a'),topology=r.get('topology'),x=r[xkey],value=r[key]) for r in rr)
            if rr:ax.plot([r[xkey] for r in rr],[r[key] for r in rr],color=f'C{series}',marker=marker,ls='-' if typ=='square' else 'none',label=label+(' (rect.)' if typ!='square' else ''));anydata=True
    if not anydata:
        plt.close(fig)
        for ext in ('.png','.pdf'):(out/(name+ext)).unlink(missing_ok=True)
        return
    if href is not None:reference_line(ax,href,r'$C_{d,\mathrm{BF24}}$',name)
    for value,label in reference_lines or []:reference_line(ax,value,label,name)
    for key,label in reference_curves or []:
        rr=sorted([r for r in rows if selected_row(r) and np.isfinite(r.get(key,np.nan))],key=lambda r:r[xkey])
        if rr:
            # One BF reference per Re, never a Re100 horizontal line for all Re.
            distinct={r[xkey]:r for r in rr};rr=[distinct[x] for x in sorted(distinct)]
            ax.plot([r[xkey] for r in rr],[r[key] for r in rr],color='black',ls='--',lw=1.3,label=label,zorder=4)
            PLOT_POINTS.extend(dict(figure=name,series=key,case=r['case'],study=ACTIVE_STUDY,h=r['h'],P=r['P'],Re=r.get('Re'),x=r[xkey],value=r[key]) for r in rr)
    if ACTIVE_STUDY=='p':
        ax.set_xticks(P_ORDERS);ax.set_xlim(min(P_ORDERS)-.4,max(P_ORDERS)+.4)
        xlabel=r'Polynomial order, $P$'
    elif ACTIVE_STUDY in N_STUDIES:
        ax.set_xticks(N_VALUES);ax.set_xlim(min(N_VALUES)-.4,max(N_VALUES)+.4)
        xlabel=r'Harmonic degree, $N$'
    elif ACTIVE_STUDY in GL_STUDIES:
        ax.set_xscale('log',base=2);ax.set_xticks(GL_VALUES,labels=[str(n) for n in GL_VALUES])
        ax.xaxis.set_minor_formatter(plt.NullFormatter());ax.set_xlim(min(GL_VALUES)/1.12,max(GL_VALUES)*1.12)
        xlabel=r'Gauss–Legendre order, $GL$'
    elif ACTIVE_STUDY in RE_STUDIES:
        ax.set_xscale('log');ax.set_xticks(RE_VALUES,labels=[f'{n:g}' for n in RE_VALUES])
        ax.xaxis.set_minor_formatter(plt.NullFormatter());ax.set_xlim(min(RE_VALUES)/1.2,max(RE_VALUES)*1.2)
        xlabel=r'$Re$'
    elif ACTIVE_STUDY in Q_STUDIES:
        # Plot every actual q value at its physical position. Keep ticks legible
        # through the dense 0.005 interval and the coarser 0.05 interval.
        ticks=sorted({min(Q_VALUES),max(Q_VALUES)}|{q for q in Q_VALUES if np.isclose(q/.05,round(q/.05),atol=1e-8,rtol=0)})
        ax.set_xticks(ticks,labels=[f'{q:.2f}' for q in ticks])
        pad=max(.005,(max(Q_VALUES)-min(Q_VALUES))*.025)
        ax.set_xlim(min(Q_VALUES)-pad,max(Q_VALUES)+pad)
        xlabel=r'$q/a$'
    else:
        ax.set_xscale('log');ax.set_xticks(H_TICKS, labels=H_LABELS, rotation=90, ha='center', fontsize=9);ax.set_xlim(max(H_TICKS)*1.06,min(H_TICKS)/1.06)
        ax.xaxis.set_minor_formatter(plt.NullFormatter());ax.tick_params(axis='x',which='minor',bottom=False)
        xlabel='$h/a$'
    if zero:zero_reference(ax,name,log=log)
    elif log:ax.set_yscale('log')
    ax.set_xlabel(xlabel);ax.set_ylabel(ylabel);ax.grid(True,which='both',alpha=.25);ax.legend(fontsize=8);expand_y_ranges(fig,name);fig.tight_layout();fig.savefig(out/(name+'.png'),dpi=220);fig.savefig(out/(name+'.pdf'));plt.close(fig)

def expand_y_ranges(fig,name):
    """Increase y padding consistently without changing the values or scale."""
    for i,ax in enumerate(fig.axes):
        before=ax.get_ylim()
        ax.margins(y=Y_MARGIN)
        if any(line.get_gid()=='reference_zero' for line in ax.lines):
            if ax.get_yscale()=='symlog':
                ax.set_ylim(bottom=-.15*ax.yaxis.get_transform().linthresh)
            elif getattr(ax,'_reference_nonnegative',False):
                ax.set_ylim(bottom=-.03*max(ax.get_ylim()[1],1e-12))
        after=ax.get_ylim()
        Y_RANGE_AUDIT.append(dict(figure=name,panel=i,scale=ax.get_yscale(),
            previous_ymin=before[0],previous_ymax=before[1],
            ymin=after[0],ymax=after[1],margin_each_side=Y_MARGIN))

def profiles_plot(out,profiles,keys,name,xlabel,zero=False):
    fig,axs=plt.subplots(len(keys),1,figsize=(7,3.4*len(keys)),sharex=True,squeeze=False)
    for label,x,values in profiles:
        for j,(k,yl) in enumerate(keys):axs[j,0].plot(x,values[:,k],label=label,lw=1);axs[j,0].set_ylabel(yl);axs[j,0].grid(alpha=.2)
    if zero:
        for ax in axs[:,0]:zero_reference(ax,name)
    axs[-1,0].set_xlabel(xlabel);axs[0,0].legend(fontsize=7,ncol=3);expand_y_ranges(fig,name);fig.tight_layout();fig.savefig(out/(name+'.png'),dpi=220);fig.savefig(out/(name+'.pdf'));plt.close(fig)


def plot_surface_averages(plots,final):
    if any('ut_surface_mean' not in r for r in final):
        print('Surface-average columns absent from cached CSVs: rerun without --plots-only to read the original fields.',flush=True)
    saveplot(plots,'01c_surface_average',final,
             [('un_surface_mean',r'$\langle u_n\rangle_S/U_\infty$'),
              ('ut_surface_mean',r'$\langle u_t\rangle_S/U_\infty$')],
             'Signed surface-average velocity',log=False,zero=True)
    saveplot(plots,'01d_surface_mean_absolute',final,
             [('un_surface_mean_absolute',r'$\langle |u_n|\rangle_S/U_\infty$'),
              ('ut_surface_mean_absolute',r'$\langle |u_t|\rangle_S/U_\infty$')],
             'Mean absolute surface velocity',zero=True)


def render_section31(out,tables):
    """Publish only the assessments justified by the available saved fields."""
    plots=out/'figures_section31';plots.mkdir(parents=True,exist_ok=True)
    PLOT_POINTS.clear();Y_RANGE_AUDIT.clear();REFERENCE_LINE_AUDIT.clear()
    final=[dict(r,En_squared=r.get('En_squared',r['En_rms']**2),Et_squared=r.get('Et_squared',r['Et_rms']**2))
           for r in tables['h_summary'] if selected_row(r) and r.get('status')==COMPLETE_STATUS]
    saveplot(plots,'01_surface_RMS',final,[('En_rms',r'$E_n$'),('Et_rms',r'$E_t$')],'Surface velocity RMS',zero=True)
    plot_surface_averages(plots,final)
    saveplot(plots,'01b_surface_max',final,[('En_max_sampled','normal'),('Et_max_sampled','tangential')],'Sampled max / U',zero=True)
    saveplot(plots,'02_surface_mean_square',final,[('En_squared',r'$E_n^2$'),('Et_squared',r'$E_t^2$')],'Surface mean-square velocity',zero=True)
    regional=[r for r in tables['regional_residuals'] if selected_row(r) and r.get('time')==r.get('final_time',1.) and r.get('group_policy')==GROUP_POLICY]
    labels={'continuity_pressure':r'$\mathcal{R}_c^*$: GL continuity',
            'momentum_spatial':r'$|\mathcal{R}_{m,\mathrm{spatial}}^*|$: GLL differential (steady)',
            'momentum_checkpoint_proxy':r'$|\mathcal{R}_{m,\mathrm{checkpoint}}^*|$: GLL differential proxy',
            'continuity_velocity':'Auxiliary GLL divergence'}
    for metric,label in labels.items():
        for norm in ('L2_rms','Linf_sampled'):
            rows=[{**r,r['group']:r[norm]} for r in regional if r['metric']==metric]
            saveplot(plots,f'03_{metric}_{norm}',rows,[(g,g) for g in ('G1','G2','G3')],label+' / '+norm,zero=True)
    rows=[r for r in tables['surface_quadrature'] if selected_row(r)]
    if rows:
        fig,axs=plt.subplots(2,1,figsize=(7,6),sharex=True)
        for case in sorted({r['case'] for r in rows}):
            rr=sorted([r for r in rows if r['case']==case],key=lambda r:r['Ns'])
            for ax,key in zip(axs,('En_rms','Et_rms')):
                ax.plot([r['Ns'] for r in rr],[r[key] for r in rr],'o-',ms=3,label=case_label(rr[0]))
                ax.set_xscale('log',base=2);ax.set_ylabel(key);ax.grid(alpha=.2)
        for ax in axs:zero_reference(ax,'04_surface_quadrature')
        axs[0].legend(fontsize=7,ncol=3);axs[-1].set_xlabel(r'Independent surface GL order $N_s$')
        expand_y_ranges(fig,'04_surface_quadrature');fig.tight_layout()
        for ext in ('.png','.pdf'):fig.savefig(plots/('04_surface_quadrature'+ext),dpi=220)
        plt.close(fig)
    writecsv(out/'section31_plot_points.csv',PLOT_POINTS);writecsv(out/'section31_y_axis_ranges.csv',Y_RANGE_AUDIT)
    writecsv(out/'section31_reference_lines.csv',REFERENCE_LINE_AUDIT)
    status=section31_assessment(out,tables)
    writecsv(out/'final_surface_values.csv',[{k:r[k] for k in ('case','dataset','input_directory','field','field_precision_bytes','study','P','N','GL','Re','Uinf','velocity_normalization','pressure_normalization','h','q_over_a','harmonic_sampling_q_over_a','cv_control_surface_q_over_a','source_stage','topology','a03_free_velocity_mask_active','Nz','Nr','Nel','dt','final_time','time','convective_time_Ut_over_a','convective_time_Ut_over_D','un_surface_mean','ut_surface_mean','un_surface_mean_absolute','ut_surface_mean_absolute','En_rms','Et_rms','En_squared','Et_squared','En_max_sampled','Et_max_sampled') if k in r} for r in sorted(final,key=study_sort_key)])
    writecsv(out/'surface_average_values.csv',[{k:r[k] for k in ('case','dataset','study','P','N','GL','Re','Uinf','h','q_over_a','topology','time','surface_Ns','un_surface_mean','ut_surface_mean','un_surface_mean_absolute','ut_surface_mean_absolute') if k in r} for r in sorted(final,key=study_sort_key)])
    # Keep all postprocessing products inside the single output directory.
    (out/'RESULTS_INFO.txt').write_text(
        f'Current version: {POSTPROCESS_VERSION}\nCurrent output: {out.resolve()}\n'
        f'Section 3.1 figures: {plots.resolve()}\n'
        f'Study: {ACTIVE_STUDY}\nCompleted P orders: {P_ORDERS if ACTIVE_STUDY=="p" else "not applicable"}\n'
        + (f'Finest h/a=0.3125 included: {status["finest_h03125_complete"]}\n' if ACTIVE_STUDY=='h' else 'Only configured final-time snapshots enter the sweep curves.\n')
        + (f'Completed q/a values: {Q_VALUES}\nTopology: {status["topologies"]}\n'
           'The S2S2 source gate does not activate the A03 free-velocity projector.\n'
           'S2 is reconstructed as the second single layer, excluding S1.\n' if ACTIVE_STUDY in Q_STUDIES else '')
        + (f'Completed active harmonic degrees: {N_VALUES}\n'
           'Harmonic degree comes from harmonic_degree_N metadata, not legacy lmax.\n' if ACTIVE_STUDY in N_STUDIES else '')
        + (f'Completed GL sampling orders: {GL_VALUES}\n'
           'The extraction GL order is independent of postprocessing surface quadrature.\n' if ACTIVE_STUDY in GL_STUDIES else '')
        + (f'Completed Reynolds numbers: {RE_VALUES}\n'
           'Each case uses its own Uinf for velocity and pressure normalization.\n'
           'BF field comparisons require the same Re and physical checkpoint time.\n'
           'BF drag reference curves use measured same-Re P24 values.\n'
           'Equal final physical times do not establish equal convective time or steadiness.\n' if ACTIVE_STUDY in RE_STUDIES else '')
        + (f'Sampling radii and CV radii are recorded separately in summary CSV.\n'
           f'CV radius/a values: {status["control_surface_radii"]}\n' if ACTIVE_STUDY in PARAMETER_STUDIES else '')
        + 'Read final_surface_values.csv for the plotted final-time numerical values.\n'
        'Case input and solver output files are not modified.\n',encoding='utf-8')
    print('Section 3.1 saved-field figures:',plots,flush=True)
    print('Original discrete Galerkin momentum residual Eq.48/55: NOT AVAILABLE (not replaced with differential values).',flush=True)
    if status['finest_h03125_complete'] is False:print('WARNING: h/a=0.3125 final t=1 field has not been processed. A plots-only run cannot add server-only data.',flush=True)
    if status['legacy_regional_rows_not_usable']:print('WARNING: legacy regional CSV rows were omitted; rerun from raw fields for the corrected G1/G2 classification.',flush=True)
    if status['cases_with_unverified_cage_reconstruction']:print('WARNING: cage reconstruction not validated:',', '.join(status['cases_with_unverified_cage_reconstruction']),flush=True)
    if any(not r['quadrature_pass'] for r in status['surface_quadrature']):print('WARNING: some surface quadratures did not pass the 0.1% refinement check. Inspect surface_quadrature_independence.csv before using the h trend.',flush=True)
    return status

def render_figures(out,tables,profiles=None,surface_stress_profiles=None,profiledata=None,write_profiles=False):
    original=tables
    tables={key:[r for r in rows if selected_row(r)] for key,rows in tables.items()}
    summary=tables['h_summary'];hist=tables['surface_history'];convergence=tables['surface_quadrature']
    resid=[r for r in tables['regional_residuals'] if r.get('group_policy')==GROUP_POLICY];refrows=tables['BF_field_errors'];bf_surface=tables['BF_surface_errors'];forcehist=tables['force_history']
    if profiles is None:profiles,surface_stress_profiles,profiledata=cached_profiles(out,tables)
    plots=out/'figures';plots.mkdir(parents=True,exist_ok=True)
    PLOT_POINTS.clear()
    Y_RANGE_AUDIT.clear()
    REFERENCE_LINE_AUDIT.clear()
    final=[r for r in summary if r['status']==COMPLETE_STATUS];rr=[r for r in resid if r['time']==r.get('final_time',1.)]
    saveplot(plots,'01_surface_RMS',final,[('En_rms','normal'),('Et_rms','tangential')],'Surface RMS / U',zero=True)
    plot_surface_averages(plots,final)
    saveplot(plots,'02_surface_max',final,[('En_max_sampled','normal'),('Et_max_sampled','tangential')],'Sampled max / U',zero=True)
    saveplot(plots,'03_surface_leakage',final,[('Qabs_over_4pi_a2U','absolute')],'Absolute leakage / (4πa²U)',zero=True)
    saveplot(plots,'03b_net_leakage',final,[('Qnet_over_4pi_a2U','net')],'Signed leakage / (4πa²U)',False,zero=True)
    saveplot(plots,'04_surface_KE',final,[('surface_KE_over_U2','surface KE')],'Surface mean KE / U²',zero=True)
    if profiles:profiles_plot(plots,profiles,[(0,'$u_n/U$'),(1,'$u_t/U$')],'05_surface_angular','θ (degrees)',zero=True)
    if surface_stress_profiles:profiles_plot(plots,surface_stress_profiles,[(0,'gauge-free p/(ρU²)'),(1,'shear/(μU/a)'),(2,'normal traction/(μU/a)')],'05b_surface_stress','θ (degrees)')
    for t in sorted({r['time'] for r in bf_surface}):
        a=[r for r in bf_surface if r['time']==t];saveplot(plots,f'10b_BF_surface_errors_t{t:g}',a,[('p_surface_gaugefree_L2','pressure'),('shear_surface_L2','shear'),('traction_normal_gaugefree_L2','normal traction')],'Relative surface L2 error',zero=True)
    for metric in ('continuity_pressure','continuity_velocity','momentum_spatial','momentum_checkpoint_proxy'):
        for norm in ('L2_rms','Linf_sampled'):
            # separate curves by group; rectangular cases are markers only.
            rows=[]
            for r in rr:
                if r['metric']==metric:rows.append({**r,r['group']:r[norm]})
            saveplot(plots,f'06_{metric}_{norm}',rows,[(g,g) for g in ('G1','G2','G3')],metric+' '+norm,zero=True)
    re_sweep=ACTIVE_STUDY in RE_STUDIES
    saveplot(plots,'07_Cd',final,[('Cd_Lamb','Lamb'),('Cd_CV','CV')],'Drag coefficient',False,
             href=None if re_sweep else BF24_CD,reference_curves=[('Cd_BF24','BF P24')] if re_sweep else None)
    saveplot(plots,'07b_raw_surface_drag',final,[('Cd_raw_surface_total','total'),('Cd_raw_surface_pressure','pressure'),('Cd_raw_surface_viscous','viscous')],'Raw SEM traction drag (diagnostic)',False,
             reference_lines=None if re_sweep else [(BF24_CD,'BF P24 total'),(BF24_CD_PRESSURE,'BF P24 pressure'),(BF24_CD_VISCOUS,'BF P24 viscous')],
             reference_curves=[('Cd_BF24','BF P24 total'),('Cd_BF24_pressure','BF P24 pressure'),('Cd_BF24_viscous','BF P24 viscous')] if re_sweep else None)
    saveplot(plots,'08_Cd_error',final,[('Cd_Lamb_error_pct','Lamb'),('Cd_CV_error_pct','CV'),('Cd_gap_pct','gap')],
             'Error relative to same-Re BF P24 (%)' if re_sweep else 'Error relative to Cd=1.088542 (%)',zero=True)
    saveplot(plots,'14_solver_time_per_step',final,[('solver_s_per_step','solver time/step')],'Seconds per step (mixed ranks)')
    saveplot(plots,'15_core_hours',final,[('allocated_core_hours_proxy','elapsed × MPI')],'Core-hours proxy (mixed ranks)')
    saveplot(plots,'09_cage_radius',final,[('Ucage_min','U min'),('Ucage_max','U max'),('Pcage_min','P min'),('Pcage_max','P max')],'Cage s/a',False)
    for t in sorted({r['time'] for r in refrows}):
        for key,yl in [('u_L2','Relative velocity L2'),('p_L2_gaugefree','Relative gauge-free pressure L2'),('u_H1_semi','Relative velocity H1 seminorm'),('uz_L2','Relative axial velocity L2'),('ur_L2','Relative radial velocity L2')]:
            rows=[{**r,r['region']:r.get(key,np.nan)} for r in refrows if r['time']==t]
            saveplot(plots,f'10_BF_{key}_t{t:g}',rows,[(g,g) for g in REGIONS],yl,zero=True)
    for key,d in profiledata.items():
        t,z=key[:2];tag=f'Re{key[2]:g}_' if len(key)==3 else ''
        if write_profiles:writecsv(out/'profiles'/f'BF_profiles_{tag}t{t:g}_z{z:g}.csv',[dict(case=k,R_over_a=float(r),uz_over_U=float(a[0]),ur_over_U=float(a[1]),p_profile_gaugefree=float(a[2]),speed_over_U=float(a[3])) for k,(x,v) in d.items() for r,a in zip(x,v)])
        profiles_plot(plots,[(k,x,v) for k,(x,v) in d.items()],[(0,'$u_z/U$'),(1,'$u_R/U$'),(3,'$|u|/U$'),(2,'profile gauge-free p/(ρU²)')],f'11_BF_profiles_{tag}t{t:g}_z{z:g}','R/a')
    for name,rows,keys in [('12_drag_history',forcehist,[('Cd_Lamb','Lamb'),('Cd_CV','CV')]),('13_surface_history',hist,[('En_rms','normal'),('Et_rms','tangential')])]:
        if not rows:continue
        fig,axs=plt.subplots(len(keys),1,figsize=(7,3.3*len(keys)),sharex=True,squeeze=False)
        for case in sorted({r['case'] for r in rows}):
            a=sorted([r for r in rows if r['case']==case],key=lambda r:r['time']);
            for i,(k,l) in enumerate(keys):axs[i,0].plot([r['time'] for r in a],[r[k] for r in a],label=case_label(a[0]));axs[i,0].set_ylabel(l);axs[i,0].grid(alpha=.2)
        for ax in axs[:,0]:
            if name=='13_surface_history':zero_reference(ax,name)
            elif re_sweep:
                for reynolds in sorted({int(r['Re']) for r in rows}):
                    reference_line(ax,BF24_BY_RE[reynolds][0],f'BF P24, Re={reynolds}',name)
            else:reference_line(ax,BF24_CD,r'$C_{d,\mathrm{BF24}}$',name)
        axs[0,0].legend(fontsize=7,ncol=3);axs[-1,0].set_xlabel('t (s)');expand_y_ranges(fig,name);fig.tight_layout();fig.savefig(plots/(name+'.png'),dpi=220);fig.savefig(plots/(name+'.pdf'));plt.close(fig)
    if convergence:
        fig,axs=plt.subplots(2,1,figsize=(7,6),sharex=True)
        for case in sorted({r['case'] for r in convergence}):
            a=sorted([r for r in convergence if r['case']==case],key=lambda r:r['Ns']);ref=a[-1]
            for ax,key in zip(axs,('En_rms','Et_rms')):
                ax.plot([r['Ns'] for r in a],[r[key] for r in a],marker='o',ms=3,label=case_label(a[0]));ax.set_xscale('log',base=2);ax.set_ylabel(key);ax.grid(alpha=.2)
        for ax in axs:zero_reference(ax,'16_surface_quadrature')
        axs[0].legend(fontsize=7,ncol=3);axs[-1].set_xlabel('Independent surface quadrature Ns');expand_y_ranges(fig,'16_surface_quadrature');fig.tight_layout();fig.savefig(plots/'16_surface_quadrature.png',dpi=220);fig.savefig(plots/'16_surface_quadrature.pdf');plt.close(fig)
    writecsv(out/'reference_lines.csv',REFERENCE_LINE_AUDIT)
    writecsv(out/'plot_selection_audit.csv',PLOT_POINTS)
    writecsv(out/'y_axis_ranges.csv',Y_RANGE_AUDIT)
    missing=[]
    for r in resid:
        if r.get('time')!=r.get('final_time',1.):continue
        if int(r.get('count',0))==0:
            reason='EMPTY_GROUP: no qualifying native nodes; value is undefined, not zero'
        elif not r.get('cage_count_match',True) and r['metric']!='continuity_pressure':
            reason='UNVERIFIED_CAGE: existing validity guard preserved'
        elif not np.isfinite(r.get('L2_rms',np.nan)):
            reason='NONFINITE_VALUE'
        else:continue
        missing.append({**r,'omission_reason':reason})
    writecsv(out/'regional_missing_points.csv',missing)
    manifest=dict(study=ACTIVE_STUDY,excluded_mesh={'Nz':140,'Nr':35,'h_over_a':160/140} if ACTIVE_STUDY=='h' else None,
        excluded_meshes=[dict(Nz=140,Nr=35,h_over_a=160/140),dict(Nz=73,Nr=18,h_over_a=math.sqrt(6400/(73*18)))] if ACTIVE_STUDY=='h' else [],
        retained_h_labels=H_LABELS if ACTIVE_STUDY=='h' else [],
        completed_polynomial_orders=P_ORDERS if ACTIVE_STUDY=='p' else [],
        completed_sampling_radii=Q_VALUES if ACTIVE_STUDY in Q_STUDIES else [],
        completed_harmonic_degrees=N_VALUES if ACTIVE_STUDY in N_STUDIES else [],
        completed_GL_orders=GL_VALUES if ACTIVE_STUDY in GL_STUDIES else [],
        completed_Reynolds_numbers=RE_VALUES if ACTIVE_STUDY in RE_STUDIES else [],
        topologies=sorted({r.get('topology','unknown') for r in summary}),
        plotted_qa_points=len(PLOT_POINTS) if ACTIVE_STUDY in Q_STUDIES else 0,
        plotted_n_points=len(PLOT_POINTS) if ACTIVE_STUDY in N_STUDIES else 0,
        plotted_GL_points=len(PLOT_POINTS) if ACTIVE_STUDY in GL_STUDIES else 0,
        plotted_Re_points=len(PLOT_POINTS) if ACTIVE_STUDY in RE_STUDIES else 0,
        selected_cases=sorted({r['case'] for r in summary}),
        excluded_cached_cases=sorted({r['case'] for r in original['h_summary'] if not selected_row(r)}),
        plotted_h_points=len(PLOT_POINTS) if ACTIVE_STUDY=='h' else 0,
        plotted_p_points=len(PLOT_POINTS) if ACTIVE_STUDY=='p' else 0,
        y_margin_each_side=Y_MARGIN,
        G1_definition='Exterior velocity nodes incident exclusively to uncut elements, 1<s/a<=1.3; pressure nodes in uncut elements',
        G1_h1p6='count=0 on both velocity and pressure grids; not a zero residual. The nearby elements are cut by the sphere.',
        originals='Original cached CSV inputs preserved in --plots-only mode; selection applies to every regenerated figure.')
    (out/'plot_selection.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')

def load_tables(out,study):
    return {name:readcsv(out/table_filename(name,study)) for name in TABLE_NAMES}


def run_study(root,out,args,study,topology=None):
    root=resolve_study_root(root,study);out=out.resolve()
    out.mkdir(parents=True,exist_ok=True);plots=out/'figures';plots.mkdir(exist_ok=True)
    if args.plots_only:
        tables=load_tables(out,study)
        for records in tables.values():
            for r in records:
                if r.get('status')=='COMPLETE_FIELD_T1':r['status']=COMPLETE_STATUS
        configure_plot_study(tables,study)
        if not tables['h_summary']:
            raise FileNotFoundError('Cached '+table_filename('h_summary',study)+' missing or empty in '+str(out)+
                                    '. Run without --plots-only first to read the saved fields and create the CSV.')
        if not args.section31_only:render_figures(out,tables)
        render_section31(out,tables)
        print('Regenerated '+study+'-study figures from cached CSVs:',plots,flush=True)
        return
    if roots_legendre is None:raise ImportError('Full field processing requires scipy; --plots-only needs only numpy and matplotlib.')
    bfmap={} if study in RE_STUDIES else load_bf_fields(args)
    bf_cache={}
    summary=[];hist=[];convergence=[];resid=[];refrows=[];status=[];profiles=[];forcehist=[];cagehist=[];coeffhist=[];profiledata={};temporal=[];quadrature_ref=[];bf_surface=[];surface_stress_profiles=[];bf_status=[]
    bf_status=[] if study in RE_STUDIES else [dict(time=t,status='MATCHED_REFERENCE_AVAILABLE' if t in bfmap else 'NO_MATCHED_REFERENCE',file=str(bfmap[t].path) if t in bfmap else '') for t in (.4,1.)]
    dirs=[d for d in study_case_dirs(root) if (study!='h' or selected_case(d)) and (not args.case or d.name in args.case)]
    if topology is not None:
        dirs=[d for d in dirs if json.loads((d/'CASE_META.json').read_text()).get('topology')==topology]
    if not dirs:raise FileNotFoundError('No selected '+study+'-study case folders containing set.box found in '+str(root))
    for case in dirs:
        print('CASE',case.name,flush=True)
        try:
            m=getmeta(case,study);target=round(m['final_time'],8);fs,rejected=fields(case);complete=target in fs
            velocity_scale=float(m.get('Uinf',U))
            if study in RE_STUDIES:
                reynolds=int(m['Re'])
                if reynolds not in bf_cache:bf_cache[reynolds]=load_bf_fields(args,reynolds,velocity_scale)
                bfmap=bf_cache[reynolds]
                bf_status.extend(dict(case=case.name,Re=reynolds,Uinf=velocity_scale,time=t,status='MATCHED_REFERENCE_AVAILABLE' if t in bfmap else 'NO_MATCHED_REFERENCE',file=str(bfmap[t].path) if t in bfmap else '') for t in (.4,1.))
            if complete and m['expected_steps'] and header(fs[target])['step']!=m['expected_steps']:raise ValueError('final field step inconsistent with set.par')
            if complete and np.isfinite(m['dt']) and m['expected_steps'] and not np.isclose(header(fs[target])['t'],m['dt']*m['expected_steps'],rtol=0,atol=1e-8):raise ValueError('field final time differs from set.par')
            st={**m,'status':COMPLETE_STATUS if complete else 'INCOMPLETE','available_times':','.join(map(str,fs)),'rejected':'; '.join(rejected)};status.append(st)
            if not complete and not args.include_incomplete:continue
            if not fs:continue
            geo=None; last=None; vals=[]; surface_fields=[]
            for t,p in sorted(fs.items()):
                if t not in TIMES and t!=target:continue
                f=Field(p,geometry=geo,velocity_scale=velocity_scale);geo=f;f.make_cart(m['Nz'],m['Nr']);last=f
                if f.n!=int(m['P'])+1:raise ValueError('field polynomial order disagrees with CASE_META.json')
                if f.h['w']!=8:print('WARNING: FP32 field',p,flush=True)
                row={**m,'time':t,'step':f.h['step'],'field_precision_bytes':f.h['w'],'field':p.name,'surface_Ns':args.surface_n,'postprocess_version':POSTPROCESS_VERSION,**surface(f,args.surface_n)};hist.append(row);vals.append(row)
                if study in RE_STUDIES:row.update(convective_time_Ut_over_a=velocity_scale*t/A,convective_time_Ut_over_D=velocity_scale*t/(2*A))
                angle=np.linspace(0,np.pi,721);x=np.cos(angle);y=np.sin(angle);vv=f.sample(x,y);un=vv[:,0]*x+vv[:,1]*y;ut=-vv[:,0]*y+vv[:,1]*x
                surface_fields.append((t,vv[:,:2]))
                if t in bfmap:
                    for r in reference_errors(f,bfmap[t],args.volume_n,args.volume_theta):refrows.append({**m,'time':t,'BF_field':str(bfmap[t].path),**r})
                    for rr in reference_errors(f,bfmap[t],args.volume_n*2,args.volume_theta*2):quadrature_ref.append({**m,'time':t,'Ns':args.volume_n*2,'Ntheta':args.volume_theta*2,**rr})
                    bf_surface.append({**m,'time':t,'BF_field':str(bfmap[t].path),**surface_bf_errors(f,bfmap[t],args.surface_n)})
                    # Profiles at shared coordinates (dimensionless physical coordinates).
                    for zz in (-2.,2.,5.,10.):
                        rr=np.linspace(0,5,401);a=f.sample(np.full_like(rr,zz),rr);b=bfmap[t].sample(np.full_like(rr,zz),rr); a=np.c_[a,np.linalg.norm(a[:,:2],axis=1)];b=np.c_[b,np.linalg.norm(b[:,:2],axis=1)]
                        # gauge-free pressure using the same profile mean for each field
                        a[:,2]-=np.nanmean(a[:,2]);b[:,2]-=np.nanmean(b[:,2]);key=(t,zz,m['Re']) if study in RE_STUDIES else (t,zz);profiledata.setdefault(key,{'BF':(rr,b)})[case.name]=(rr,a)
                if t==target or (not complete and t==max(fs)):
                    if not args.section31_only:
                        profiles.append((case_label(m),np.degrees(angle),np.c_[un,ut,vv[:,2]-np.average(vv[:,2],weights=np.maximum(y,1e-300))]))
                        gx,gw=roots_legendre(args.surface_n);gp,gv,gt=surface_traction(f,gx);pmean=np.average(gp,weights=gw);Rea=RHO*velocity_scale*A/MU
                        Cp=4/Rea*np.dot(gw,-Rea*(gp-pmean)*gx);Cv=4/Rea*np.dot(gw,gv*gx-gt*np.sqrt(1-gx*gx))
                        row.update(Cd_raw_surface_pressure=float(Cp),Cd_raw_surface_viscous=float(Cv),Cd_raw_surface_total=float(Cp+Cv))
                        pp,visc,shear=surface_traction(f,x);pg=pp-pmean;tr=-Rea*pg+visc
                        surface_stress_profiles.append((case_label(m),np.degrees(angle),np.c_[pg,shear,tr]))
                        writecsv(out/'surface'/f'{case.name}_t{t:g}.csv',[dict(theta_deg=float(a),un_over_U=float(n),ut_over_U=float(u),uz_over_U=float(v[0]),ur_over_U=float(v[1]),p_over_rhoU2=float(v[2]),p_gaugefree_over_rhoU2=float(p),shear_over_muU_a=float(sh),normal_traction_gaugefree_over_muU_a=float(trac)) for a,n,u,v,p,sh,trac in zip(np.degrees(angle),un,ut,vv,pg,shear,tr)])
                    for n in sorted(set((64,128,256,512,1024,2048,args.surface_n,2*args.surface_n))):convergence.append({**m,'time':t,'Ns':n,**surface(f,n)})
                    older=None
                    if t==1. and .6 in fs and .8 in fs:
                        f06=Field(fs[.6],geometry=geo,velocity_scale=velocity_scale);f08=Field(fs[.8],geometry=geo,velocity_scale=velocity_scale);f06.make_cart(m['Nz'],m['Nr']);f08.make_cart(m['Nz'],m['Nr'])
                        if np.array_equal(f06.xy,f.xy) and np.array_equal(f08.xy,f.xy): older=(f06,f08)
                    for rr in native_group_metrics(f,case,older):resid.append({**m,'time':t,**rr})
                    if older is not None:del older,f06,f08
                    
            if not vals:continue
            if complete and vals[-1]['time']!=target: raise ValueError('final checkpoint not processed')
            row=vals[-1].copy();row['status']=st['status'];forces=numeric_rows(case/'stage35AR_forces.dat',11)
            for x in forces:forcehist.append({**m,'step':int(x[0]),'time':x[1],'Cd_CV':x[2],'Cd_Lamb':x[3],'Cd_Lamb_signed':x[4]})
            if len(forces):
                match=forces[np.isclose(forces[:,1],row['time'],atol=1e-8,rtol=0)]
                if len(match):
                    reference=m['Cd_BF24'] if study in RE_STUDIES else CD_REF
                    x=match[-1];row.update(Cd_CV=x[2],Cd_Lamb=x[3],Cd_CV_error_pct=100*abs(x[2]-reference)/reference,Cd_Lamb_error_pct=100*abs(x[3]-reference)/reference,Cd_gap_pct=100*abs(x[2]-x[3])/reference)
            coeff=numeric_rows(case/'stage35AD_coeff8.dat',7)
            for x in coeff:coeffhist.append({**m,'step':int(x[0]),'time':x[1],'n':int(x[2]),'Praw':x[3],'Phiraw':x[4],'Pcommit':x[5],'Phicommit':x[6]})
            hh=numeric_rows(case/'stage37_convergence_history.dat',13)
            if len(hh):row.update(sampled_max_CFL=float(hh[:,10].max()),last_history_time=float(hh[-1,1]));
            audit=case/'stage37_cage_audit.dat'
            if audit.exists():
                ar=numeric_rows(audit,13)
                if len(ar):
                    x=ar[-1]; row.update(Ucage_count=x[2],Pcage_count=x[3],Ucage_min=x[4],Ucage_max=x[5],Pcage_min=x[6],Pcage_max=x[7],cage_gap=x[8]);cagehist.append(row.copy())
            elif not audit.exists():
                ar=cage_log_info(case)
                if ar:
                    row.update(ar);row['cage_gap']=float(m['q_over_a'])-ar.get('Ucage_max',np.nan);cagehist.append(row.copy())
            # Runtime extracted only from a successful log (not from aborted attempts).
            for lp in sorted(case.glob('slurm_*.log'),key=lambda q:q.stat().st_mtime,reverse=True):
                ls=lp.read_text(errors='replace')
                if 'run successful' not in ls:continue
                for pattern,key in [(r'total elapsed time\s*:\s*([0-9.Ee+-]+)','elapsed_s'),(r'total solver time w/o IO\s*:\s*([0-9.Ee+-]+)','solver_s_noIO'),(r'time/timestep\s*:\s*([0-9.Ee+-]+)','solver_s_per_step'),(r'total max memory usage\s*:\s*([0-9.Ee+-]+)','reported_max_memory_GB')]:
                    match=re.search(pattern,ls)
                    if match:row[key]=float(match.group(1))
                row['runtime_log']=lp.name
                if isinstance(m['MPI'],int) and 'elapsed_s' in row:row['allocated_core_hours_proxy']=row['elapsed_s']*m['MPI']/3600
                break
            summary.append(row)
            # Checkpoint fluctuations are not turbulence statistics; keep label explicit.
            if len(surface_fields)>1:
                tv=np.stack([v for t,v in surface_fields]);fluc=tv-tv.mean(axis=0);theta=np.linspace(0,np.pi,721);q=.5*np.mean(np.sum(fluc**2,axis=2),axis=0)
                temporal.append({**m,'n_snapshots':len(tv),'first_time':surface_fields[0][0],'last_time':surface_fields[-1][0],'surface_checkpoint_variance_KE_proxy':float(trapezoid(q*np.sin(theta),theta)/2)})
        except Exception as e:
            print('CASE ERROR',case.name,e,flush=True);traceback.print_exc();status[:]=[r for r in status if r.get('case')!=case.name];status.append({'case':case.name,'status':'ERROR','error':str(e)})
            for table in (summary,hist,convergence,resid,refrows,quadrature_ref,bf_surface,forcehist,cagehist,coeffhist,temporal):table[:]=[r for r in table if r.get('case')!=case.name]
    for name,rows in [('case_status',status),('BF_status',bf_status),('h_summary',summary),('surface_history',hist),('surface_quadrature',convergence),('regional_residuals',resid),('BF_field_errors',refrows),('BF_surface_errors',bf_surface),('BF_quadrature_check',quadrature_ref),('force_history',forcehist),('lamb_history',coeffhist),('cage_geometry',cagehist),('surface_checkpoint_fluctuation_proxy',temporal)]:writecsv(out/table_filename(name,study),rows)
    tables=dict(zip(TABLE_NAMES,(status,bf_status,summary,hist,convergence,resid,refrows,bf_surface,quadrature_ref,forcehist,coeffhist,cagehist,temporal)))
    configure_plot_study(tables,study)
    if not args.section31_only:render_figures(out,tables,profiles,surface_stress_profiles,profiledata,write_profiles=True)
    render_section31(out,tables)
    final=[r for r in summary if r['status']==COMPLETE_STATUS]
    print('Done:',out,'complete cases:',len(final),'BF comparisons:',len(refrows),flush=True)
    if any(r['status']=='ERROR' for r in status):raise SystemExit(2)

def main():
    script_dir=Path(__file__).resolve().parent
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=script_dir,help='Parent of the h/p/q/N/GL/Re study folders, or the selected study case parent')
    ap.add_argument('--out',type=Path,help='Output path for one selected study; parent output path for multiple studies. QA topologies get subfolders.')
    ap.add_argument('--bf-dir',type=Path);ap.add_argument('--bf-field',type=Path,action='append',default=[])
    ap.add_argument('--surface-n',type=int,default=1024);ap.add_argument('--volume-n',type=int,default=96);ap.add_argument('--volume-theta',type=int,default=128)
    ap.add_argument('--include-incomplete',action='store_true');ap.add_argument('--case',action='append')
    ap.add_argument('--plots-only',action='store_true',help='Redraw existing CSV results; cannot add newly completed fields')
    ap.add_argument('--section31-only',action='store_true')
    group=ap.add_mutually_exclusive_group();group.add_argument('--h-only',action='store_true');group.add_argument('--p-only',action='store_true')
    group.add_argument('--qa-only','--q-only',action='store_true',help='Process the sampling-radius sweep, separated into S1S1 and S2S2')
    group.add_argument('--qa-a03-only',action='store_true',help='Process the separate A03consistent q/a sweep')
    group.add_argument('--n-only',action='store_true',help='Process both N=1..8 sweeps at fixed q/a=1.14 and 1.20')
    group.add_argument('--n-q1140-only',action='store_true')
    group.add_argument('--n-q1200-only',action='store_true')
    group.add_argument('--new-sweeps-only',action='store_true',help='Process A03consistent q/a and both N sweeps, preserving earlier outputs')
    group.add_argument('--gl-only',action='store_true',help='Process GL sweeps at q/a=1.14 and 1.20')
    group.add_argument('--re-only',action='store_true',help='Process Re validation at q/a=1.14 and 1.20')
    group.add_argument('--gl-re-only',action='store_true',help='Process the four GL/Re studies only')
    group.add_argument('--gl-q1140-only',action='store_true')
    group.add_argument('--gl-q1200-only',action='store_true')
    group.add_argument('--re-q1140-only',action='store_true')
    group.add_argument('--re-q1200-only',action='store_true')
    ap.add_argument('--topology',choices=('S1S1','S2S2'),action='append',help='Select q/a topology (default: both)')
    args=ap.parse_args()
    if args.surface_n<2:ap.error('--surface-n must be at least 2')
    studies=(['h'] if args.h_only else ['p'] if args.p_only else ['qa'] if args.qa_only
             else ['qa_a03'] if args.qa_a03_only else list(N_STUDIES) if args.n_only
             else ['n114'] if args.n_q1140_only else ['n120'] if args.n_q1200_only
             else ['qa_a03','n114','n120'] if args.new_sweeps_only
             else list(GL_STUDIES) if args.gl_only else list(RE_STUDIES) if args.re_only
             else list(GL_STUDIES+RE_STUDIES) if args.gl_re_only
             else ['gl114'] if args.gl_q1140_only else ['gl120'] if args.gl_q1200_only
             else ['re114'] if args.re_q1140_only else ['re120'] if args.re_q1200_only
             else list(STUDY_FOLDERS))
    found=[]
    for study in studies:
        root=resolve_study_root(args.root,study)
        if any(not args.case or d.name in args.case for d in study_case_dirs(root)):found.append((study,root))
        else:print('Study not found, skipped:',study,root,flush=True)
    if not found:raise FileNotFoundError('No selected h/p/q/N/GL/Re case folders found. Extract the study archives before processing.')
    had_errors=False
    for study,root in found:
        if args.out is None:out=default_output_parent(script_dir)/OUTPUT_FOLDERS[study]
        else:
            out=args.out if args.out.is_absolute() else script_dir/args.out
            if len(found)>1:out=out/OUTPUT_FOLDERS[study]
        if study in Q_STUDIES:
            selected=[d for d in study_case_dirs(root) if not args.case or d.name in args.case]
            available={json.loads((d/'CASE_META.json').read_text()).get('topology') for d in selected}
            topologies=[t for t in (args.topology or ['S1S1','S2S2']) if t in available]
            if not topologies:raise FileNotFoundError('No selected q/a topology cases in '+str(root))
        else:topologies=[None]
        for topology in topologies:
            dest=out/topology if topology else out
            print('STUDY',study,topology or '', 'input:',root,'output:',dest,flush=True)
            try:run_study(root,dest,args,study,topology)
            except SystemExit as exc:
                if exc.code!=2:raise
                # A failed case must not prevent processing the other topology.
                had_errors=True
    if had_errors:raise SystemExit(2)


if __name__=='__main__':main()
