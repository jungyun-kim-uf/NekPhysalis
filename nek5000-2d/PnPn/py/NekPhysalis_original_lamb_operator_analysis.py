#!/usr/bin/env python3
"""Original Lamb operator diagnostics on fixed uniform axisymmetric Nek5000 mesh. Read-only; numpy scipy pandas."""
import argparse, json, hashlib, re, traceback, difflib, sys, platform
from importlib.metadata import version, PackageNotFoundError
from pathlib import Path
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import leggauss, legvander, legder, legval, Legendre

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
        from scipy.spatial import cKDTree
        from types import SimpleNamespace
        def readnek(path):
            return read_single_field(path)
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
    def sample(self,points,locations=False):
        loc=[]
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
            loc.append((e,q.copy()) if found else None)
        return (out,loc) if locations else out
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

def lamb(zr,c,a,nu,rho):
    z,r=np.moveaxis(np.asarray(zr),-1,0)
    s=np.hypot(z,r)/a
    if np.any(s<=1e-12): raise ValueError("singular Lamb continuation")
    x=z/(a*s); st=r/(a*s)
    un=np.zeros_like(s); ut=un.copy(); p=un.copy()
    for n,(P,F) in enumerate(c,1):
        L=Legendre.basis(n); norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(x); dY=-norm*st*L.deriv()(x)
        A=n*(n+3)/(2*(2*n+3))*s**(n+1)
        B=.25*n*(n-2)*s**(-n)
        C=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
        H=n*(n+1)*s**(n-1)
        I=.5*n*(n-2)*(2*n+1)*s**(-n)
        K=-.5*n*n*(2*n-1)*s**(-n-2)
        pr=A/(n+3)-C/n; fr=H/(n+1)-K/n
        pt=(A+C)/(n*(n+1)); ft=(H+K)/(n*(n+1))
        if n==2:
            pr-=.25*n*s**(-n); fr-=.5*n*(2*n+1)*s**(-n)
        else:
            pr+=B/(2-n); fr+=I/(2-n)
            pt+=B/(n*(n+1)); ft+=I/(n*(n+1))
        un+=nu/a*(pr*P+fr*F)*Y
        ut+=nu/a*(pt*P+ft*F)*dY
        p+=rho*nu**2/a**2*((s**n-.5*n*(2*n-1)/(n+1)*s**(-n-1))*P-n*(2*n-1)*(2*n+1)/(n+1)*s**(-n-1)*F)*Y
    return np.stack([un*x-ut*st,un*st+ut*x,p],axis=-1)


def read_single_field(path):
    """Strict Nek #std single-file 2D XUP reader; rejects other layouts."""
    from types import SimpleNamespace
    b=Path(path).read_bytes()
    h=b[:132].decode('ascii').split()
    if h[0]!='#std' or h[11]!='XUP' or int(h[10])!=1 or int(h[9])!=0:
        raise ValueError('requires single-file #std XUP field, file id 0')
    word,nx,ny,nz,nel,nelgt=map(int,h[1:7])
    if nx!=ny or nz!=1 or nel!=nelgt or word not in (4,8):
        raise ValueError('unsupported field dimensions')
    endian=next((e for e in ('<','>') if abs(np.frombuffer(b[132:136],dtype=e+'f4')[0]-6.54321)<1e-4),None)
    if endian is None: raise ValueError('invalid endian marker')
    ids=np.frombuffer(b,dtype=endian+'i4',count=nel,offset=136)
    if not np.array_equal(np.sort(ids),np.arange(1,nel+1)): raise ValueError('invalid element map')
    off=136+4*nel; count=nel*nx*ny
    vals=np.frombuffer(b,dtype=endian+'f'+str(word),count=5*count,offset=off)
    if len(b)!=off+5*count*word: raise ValueError('unexpected field payload/trailer')
    pos=vals[:2*count].reshape(nel,2,1,ny,nx)
    vel=vals[2*count:4*count].reshape(nel,2,1,ny,nx)
    pres=vals[4*count:].reshape(nel,1,1,ny,nx)
    elem=[None]*nel
    for i,k in enumerate(ids): elem[k-1]=SimpleNamespace(pos=pos[i],vel=vel[i],pres=pres[i])
    return SimpleNamespace(elem=elem,ndim=2,var=[2,2,1],istep=int(h[8]),time=float(h[7]),lr1=(nx,ny,nz),elmap=ids)
def rms(v,w): return np.sqrt(np.average(np.asarray(v)**2,weights=w))
def components(v,x):
    st=np.sqrt(np.maximum(0,1-x*x))
    return np.stack([v[:,0]*x+v[:,1]*st,-v[:,0]*st+v[:,1]*x],axis=1)
def coeff(case,step):
    d=np.loadtxt(case/'stage35AD_coeff8.dat')
    d=d[d[:,0]==step]
    if len(d)!=3 or not np.array_equal(np.sort(d[:,2]),[1,2,3]): raise ValueError('missing/duplicate HN3 coefficients')
    return d[np.argsort(d[:,2]),5:7]

def basis(x,inv,k=0):
    n=len(inv)
    return np.array([legval(x,legder(np.eye(n)[i],m=k)) for i in range(n)])@inv

def local_ops(f,e,q,axis,invj):
    # affine elements only: physical derivatives of the actual native basis
    hy,hx=(f.hi[e]-f.lo[e])[::-1]
    x,y=q; ix=f.inv; iy=invj if axis[e] else ix
    X=[basis(x,ix,k)*(2/hx)**k for k in range(3)]
    Y=[basis(y,iy,k)*(2/hy)**k for k in range(3)]
    return np.stack([np.outer(Y[j],X[i]) for i,j in [(0,0),(1,0),(0,1),(2,0),(0,2),(1,1)]])

def analytic_ops(L,pt,h):
    # centered fourth-order first/second derivatives; valid local continuation
    a=L(pt[None])[0]; v=[a]
    for k in range(2):
        e=np.eye(2)[k]*h
        m2,m1,p1,p2=L(np.array([pt-2*e,pt-e,pt+e,pt+2*e]))
        v.append((m2-8*m1+8*p1-p2)/(12*h))
    for k in range(2):
        e=np.eye(2)[k]*h
        m2,m1,p1,p2=L(np.array([pt-2*e,pt-e,pt+e,pt+2*e]))
        v.append((-m2+16*m1-30*a+16*p1-p2)/(12*h*h))
    return np.array(v)

def quantities(v,R,mu):
    # v rows value,z,R,zz,RR; columns uz,uR,p
    uz,ur,p=v[0]; dz,dr=v[1],v[2]
    lap=v[3,:2]+v[4,:2]+dr[:2]/R
    lap[1]-=ur/R**2
    div=dz[0]+dr[1]+ur/R
    mom=mu*lap-np.array([dz[2],dr[2]])
    return np.r_[uz,ur,div,lap,mom]

def main():
    ap=argparse.ArgumentParser(description='Original Lamb / native SEM diagnostic; no solver modifications')
    ap.add_argument('--case',type=Path,default=Path('STAGE1_FULL_RUNS/A03_CONSISTENT'))
    ap.add_argument('--field',default='set0.f00004')
    ap.add_argument('--out',type=Path,default=Path('ORIGINAL_LAMB_OPERATOR_ANALYSIS'))
    ap.add_argument('--order',type=int,default=384)
    ap.add_argument('--offsets',type=int,default=9)
    ap.add_argument('--radius',type=float,default=.005)
    ap.add_argument('--center',type=float,default=0.)
    ap.add_argument('--nu',type=float,default=.0001)
    ap.add_argument('--rho',type=float,default=1.)
    args=ap.parse_args()
    if args.order<16 or args.offsets<2: raise ValueError('insufficient samples')
    a=args.radius; z0=args.center; mu=args.nu*args.rho
    f=Field(args.case/args.field); c=coeff(args.case,f.step)
    def L(pt,center=z0): return lamb(pt-[center,0],c,a,args.nu,args.rho)
    xy,uv,axis=native_arrays(f,a)
    invj=np.linalg.inv(legvander(glj(f.n),f.n-1))
    # actual static cage map, not a guessed radial criterion
    maps=list(args.case.rglob('Q6diag_actual_velocity_GLL_map.csv'))
    if len(maps)!=1: raise ValueError('need unique actual Q6 velocity cage map')
    m=pd.read_csv(maps[0]); lookup={}
    for _,r in m.iterrows():
        key=tuple(np.round([r.z_a,r.R_a],9))
        val=(bool(r.inside_u),bool(r.cage_u))
        if key in lookup and lookup[key]!=val: raise ValueError('inconsistent duplicate cage flags')
        lookup[key]=val
    mask=np.zeros(xy.shape[:-1],dtype=int)
    for e in np.where(np.linalg.norm(f.center-[z0,0],axis=1)<3*a)[0]:
        for j,i in np.ndindex(f.n,f.n):
            key=tuple(np.round((xy[e,j,i]-[z0,0])/a,9))
            ins,cage=lookup.get(key,(False,False))
            mask[e,j,i]=2 if cage else (1 if ins else 0)
    # verify all actual map coordinates found, and all strict interior nodes mapped
    actualkeys={tuple(np.round((p-[z0,0])/a,9)) for p in xy[mask>0]}
    if actualkeys!=set(k for k,v in lookup.items() if any(v)): raise ValueError('native cage map coordinates did not match')
    if np.any((np.linalg.norm(xy-[z0,0],axis=-1)<a*(1-1e-9)) & (mask==0)): raise ValueError('unclassified interior nodes')
    # affine mesh verification and uniform spacing
    widths=f.hi-f.lo; hmesh=float(np.median(widths[:,0]))
    if np.max(abs(widths-hmesh))>1e-8*hmesh: raise ValueError('nonuniform mesh; this diagnostic requires uniform square elements')
    for e in np.where(np.linalg.norm(f.center-[z0,0],axis=1)<4*a)[0]:
        xn=f.nodes; yn=glj(f.n) if axis[e] else xn
        expected=np.stack(np.meshgrid(f.lo[e,0]+(xn+1)*hmesh/2,f.lo[e,1]+(yn+1)*hmesh/2),axis=-1)
        if np.max(abs(expected-xy[e]))>1e-8*hmesh: raise ValueError('nonaffine or unexpected native orientation')
    args.out.mkdir(parents=True,exist_ok=False)
    # phase verification against independent runtime Lamb values
    rings=list(args.case.glob(f'stage38_rings_r*_t{f.step:06d}.dat'))
    if not rings: raise ValueError('missing Stage38 phase data')
    r=np.concatenate([np.loadtxt(p,ndmin=2) for p in rings])
    if len(r)!=336 or len(np.unique(r[:,:2],axis=0))!=336 or np.any(r[:,2]!=f.step) or np.max(abs(r[:,3]-f.time))>1e-9: raise ValueError('invalid Stage38 records')
    pts=r[:,7:9]*a+[z0,0]; pred=L(pts); actual=f.sample(pts)
    phase=float(np.max(abs(pred-r[:,12:15])))
    if phase>1e-8: raise ValueError('Lamb phase mismatch')
    audit=dict(step=f.step,time=f.time,order=f.n-1,h_over_a=hmesh/a,uniform_mesh=True,
      field_sha256=hashlib.sha256(f.path.read_bytes()).hexdigest(),
      source_sha256=hashlib.sha256((args.case/'set.usr').read_bytes()).hexdigest(),
      mask_unique_cage=sum(v[1] for v in lookup.values()),mask_element_local_cage=int(np.sum(mask==2)),lamb_runtime_max=phase,
      sem_runtime_velocity_max=float(np.max(abs(actual[:,:2]-r[:,9:11]))),
      sem_runtime_pressure_gf_max=float(np.max(abs((actual[:,2]-r[:,11])-np.mean(actual[:,2]-r[:,11])))),
      limitations=['Stored field derivatives only; not assembled Nek Helmholtz, mass or Schur operator.',
       'Pressure is output polynomial, not recovered native pressure DOFs.',
       'Local weak matrix blocks use independent Gauss integration and equal-order test basis; not native PNPN-2 operators. Radial hoop integral is quadrature-dependent for non-axis-regular basis functions.',
       'Shift sweep is frozen-coefficient manufactured field, not moving-particle CFD.',
       'Interior continuation is diagnostic only; singular core never evaluated.',
       'Cage map is static startup map; not independently verified each timestep.'])
    audit['runtime_velocity_check_pass']=audit['sem_runtime_velocity_max']<1e-5
    audit['runtime_pressure_check_pass']=audit['sem_runtime_pressure_gf_max']<1e-5
    (args.out/'audit.json').write_text(json.dumps(audit,indent=2))
    x,w=leggauss(args.order); metrics=[]; rows=[]; nodes=[]; cross=[]; shifts=[]
    def summary(label,v,ww,**extra):
        rr=rms(v,ww); metrics.append(dict(quantity=label,rms=rr,mse=rr**2,L2=np.sqrt(2*np.pi*(a*extra.get("radius",1.))**2*np.sum(ww*v*v)),max_abs=np.max(abs(v)),**extra))
    for rad in [1.,1.001,1.01,1.05,1.14,1.2]:
        pts=np.column_stack([z0+a*rad*x,a*rad*np.sqrt(1-x*x)])
        sem,loc=f.sample(pts,True)
        if any(k is None for k in loc): raise ValueError('point location failed')
        vals=[]
        for j,(e,q) in enumerate(loc):
            op=local_ops(f,e,q,axis,invj)
            pnative=(legvander(glj(f.n),f.n-1)@f.inv@f.p[e]) if axis[e] else f.p[e]
            arr=np.concatenate([uv[e],pnative[...,None]],axis=-1)
            vs=np.einsum('kij,ijc->kc',op,arr)
            if np.max(abs(vs[0,:2]-sem[j,:2]))>1e-8: raise ValueError('native/output evaluation mismatch')
            rr=np.linalg.norm(xy[e]-[z0,0],axis=-1)/a
            ext=rr>=1-1e-12
            d2=np.zeros_like(arr); d2[ext]=L(xy[e][ext])
            # no pressure comparison for D2: zero interior pressure is artificial
            vd=np.einsum('kij,ijc->kc',op,d2)
            vl=analytic_ops(L,pts[j],a*1e-4)
            vl2=analytic_ops(L,pts[j],a*5e-5)
            qs=quantities(vs,pts[j,1],mu); ql=quantities(vl,pts[j,1],mu)
            qd=quantities(vd,pts[j,1],mu)
            ql2=quantities(vl2,pts[j,1],mu)
            proj=np.array([[x[j],np.sqrt(1-x[j]**2)],[-np.sqrt(1-x[j]**2),x[j]]])
            contrib=np.array([proj@np.einsum('ij,ijc->c',op[0]*(mask[e]==k),uv[e]) for k in (1,2,0)])
            sn=proj@vs[0,:2]; ln=proj@vl[0,:2]; dn=proj@vd[0,:2]
            row=dict(radius=rad,theta_deg=np.degrees(np.arccos(x[j])),weight=w[j],element=int(f.ids[e]),
                sem_un=sn[0],sem_ut=sn[1],lamb_un=ln[0],lamb_ut=ln[1],d2_un=dn[0],d2_ut=dn[1],
                closure=np.max(abs(contrib.sum(0)-sn)),
                sem_div=qs[2],lamb_div=ql[2],d2_div=qd[2],
                lap_z_error=qs[3]-ql[3],lap_R_error=qs[4]-ql[4],
                d2_lap_z_error=qd[3]-ql[3],d2_lap_R_error=qd[4]-ql[4],
                sem_stokes_z=qs[5],sem_stokes_R=qs[6],
                lamb_stokes_z=ql[5],lamb_stokes_R=ql[6],
                fd_lap_delta=np.max(abs(ql[3:5]-ql2[3:5])),
                fd_stokes_delta=np.max(abs(ql[5:]-ql2[5:])),
                shear_error=mu*(proj[1]@(vs[1:3,:2].T+vs[1:3,:2])@proj[0]-proj[1]@(vl[1:3,:2].T+vl[1:3,:2])@proj[0]))
            for k,name in enumerate(['solid','cage','free']):
                row[name+'_un'],row[name+'_ut']=contrib[k]
            for k,axisname in enumerate(['z','R']):
                for l,der in enumerate(['z','R']):
                    row[f'grad_{axisname}_{der}_error']=vs[l+1,k]-vl[l+1,k]
            rows.append(row);vals.append(row)
            if rad==1:
                for jj,ii in np.ndindex(f.n,f.n):
                    nodes.append(dict(element=int(f.ids[e]),i=ii+1,j=jj+1,zone=int(mask[e,jj,ii]),
                        z_a=(xy[e,jj,ii,0]-z0)/a,R_a=xy[e,jj,ii,1]/a,weight=w[j],
                        trace_basis=op[0,jj,ii],grad_basis_norm=np.linalg.norm(op[1:3,jj,ii]),
                        lap_basis=op[3,jj,ii]+op[4,jj,ii]+op[2,jj,ii]/pts[j,1],
                        contribution_un=op[0,jj,ii]*(proj@uv[e,jj,ii])[0],
                        contribution_ut=op[0,jj,ii]*(proj@uv[e,jj,ii])[1]))
        df=pd.DataFrame(vals)
        for key in df.columns:
            if key not in ['radius','theta_deg','weight','element']:
                summary(key,df[key],w,radius=rad)
        for comp in ['un','ut']:
            E=df[[k+'_'+comp for k in ['solid','cage','free']]].values.T
            G=(E*w)@E.T/w.sum()
            for i in range(3):
                for j in range(3): cross.append(dict(radius=rad,component=comp,i=i,j=j,mean_product=G[i,j]))
    nd=pd.DataFrame(nodes)
    for k in ['trace_basis','grad_basis_norm','lap_basis','contribution_un','contribution_ut']:
        nd[k+'_weighted_sq']=nd.weight*nd[k]**2/2
    agg=nd.groupby(['element','i','j','zone','z_a','R_a'],as_index=False)[[k for k in nd if k.endswith('_weighted_sq')]].sum()
    # frozen Lamb coefficients on unchanged mesh, axial translations only
    for offset in np.linspace(0,hmesh,args.offsets,endpoint=False):
        center=z0+offset; pts=np.column_stack([center+a*x,a*np.sqrt(1-x*x)])
        _,loc=f.sample(pts,True); cache={}
        for continuation in [1.,.95,.9,.85,.8]:
            vv=[]
            for e,q in loc:
                if e not in cache: cache[e]=np.linalg.norm(xy[e]-[center,0],axis=-1)/a
                rr=cache[e]; keep=rr>=continuation-1e-12
                v=np.zeros_like(uv[e]); v[keep]=L(xy[e][keep],center)[:,:2]
                op=local_ops(f,e,q,axis,invj)
                vv.append(np.einsum('ij,ijc->c',op[0],v))
            v=components(np.array(vv),x)
            shifts.append(dict(offset_over_h=offset/hmesh,offset_over_a=offset/a,continuation_min_s_a=continuation,
                cut_elements=len(set(e for e,q in loc)),normal_rms=rms(v[:,0],w),tangential_rms=rms(v[:,1],w),
                normal_max=np.max(abs(v[:,0])),tangential_max=np.max(abs(v[:,1]))))
    for name,data in [('surface_and_ring_metrics',metrics),('surface_and_ring_distribution',rows),('zone_gram',cross),('node_sensitivity',agg),('uniform_mesh_offset_sweep',shifts)]:
        pd.DataFrame(data).to_csv(args.out/(name+'.csv'),index=False)

    # Independent exact-quadrature local reference matrices; not Nek's collocated/assembled operator.
    # Per-radian cylindrical weak mass, scalar stiffness and radial hoop term.
    matrix_rows=[]
    xx,ww=leggauss(f.n+2)
    cut=sorted(set(int(e) for e,q in f.sample(np.column_stack([z0+a*x,a*np.sqrt(1-x*x)]),True)[1]))
    for e in cut:
        n=f.n**2; M=np.zeros((n,n)); K=M.copy(); KR=M.copy(); D=np.zeros((n,2*n))
        jac=hmesh*hmesh/4
        for j,y in enumerate(xx):
            R=f.lo[e,1]+(y+1)*hmesh/2
            for i,z in enumerate(xx):
                op=local_ops(f,e,(z,y),axis,invj).reshape(6,n)
                v,dz,dr=op[:3]; wt=ww[i]*ww[j]*jac*R
                M+=wt*np.outer(v,v)
                K+=wt*(np.outer(dz,dz)+np.outer(dr,dr))
                KR+=wt*np.outer(v,v)/R**2
                D+=wt*np.outer(v,np.r_[dz,dr+v/R])
        zones=mask[e].ravel()
        # Weak reference Helmholtz for BDF2, no global assembly/BC.
        H=1.5/2e-5*M+args.nu*K
        for name,A in [('mass',M),('scalar_stiffness',K),('radial_stiffness',K+KR),('helmholtz_reference',H),('equal_order_weak_divergence_z',D[:,:n]),('equal_order_weak_divergence_R',D[:,n:])]:
            for ri in range(3):
                for ci in range(3):
                    block=A[np.ix_(zones==ri,zones==ci)]
                    matrix_rows.append(dict(element=int(f.ids[e]),operator=name,row_zone=ri,col_zone=ci,
                        rows=block.shape[0],cols=block.shape[1],frobenius=np.linalg.norm(block),
                        fraction_of_matrix=np.linalg.norm(block)/max(np.linalg.norm(A),1e-300)))
    pd.DataFrame(matrix_rows).to_csv(args.out/'local_weak_operator_blocks.csv',index=False)
    # Pole/equator checks (value only; cylindrical differential expressions singular on axis).
    poles=np.array([-1.,0.,1.])
    ppts=np.column_stack([z0+a*poles,a*np.sqrt(1-poles*poles)])
    pv=f.sample(ppts); pl=L(ppts)
    pc=components(pv[:,:2],poles); lc=components(pl[:,:2],poles)
    pd.DataFrame(dict(theta_deg=np.degrees(np.arccos(poles)),sem_un=pc[:,0],sem_ut=pc[:,1],lamb_un=lc[:,0],lamb_ut=lc[:,1])).to_csv(args.out/'surface_poles_equator.csv',index=False)


    # Actual extraction circle interpolation stencil (static A03 only).
    erows=[]
    qp=np.column_stack([z0+1.14*a*x,1.14*a*np.sqrt(1-x*x)])
    _,qloc=f.sample(qp,True)
    for j,(e,q) in enumerate(qloc):
        b=local_ops(f,e,q,axis,invj)[0]
        erows.append(dict(theta_deg=np.degrees(np.arccos(x[j])),weight=w[j],element=int(f.ids[e]),
            solid_abs_basis=np.sum(abs(b[mask[e]==1])),
            cage_abs_basis=np.sum(abs(b[mask[e]==2])),
            free_abs_basis=np.sum(abs(b[mask[e]==0])),
            solid_signed_basis=np.sum(b[mask[e]==1]),cage_signed_basis=np.sum(b[mask[e]==2]),
            free_signed_basis=np.sum(b[mask[e]==0])))
    pd.DataFrame(erows).to_csv(args.out/'extraction_support_q114.csv',index=False)

    print(json.dumps(audit,indent=2))
    print(pd.DataFrame(shifts).to_string(index=False))
if __name__=='__main__': main()
