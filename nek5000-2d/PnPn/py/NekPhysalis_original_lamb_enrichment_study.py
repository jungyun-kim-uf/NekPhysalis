#!/usr/bin/env python3
"""Stationary N13 enrichment prototype. Offline only; no Nek solver changes."""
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
    ap=argparse.ArgumentParser(description="Stationary original-Lamb enrichment prototype")
    ap.add_argument("--case",type=Path,default=Path("NATIVE_EXTRACTION_FULL_RUNS/N13_NATIVE_V_NATIVE_P"))
    ap.add_argument("--out",type=Path,default=Path("ORIGINAL_LAMB_ENRICHMENT_STUDY"))
    ap.add_argument("--order",type=int,default=384)
    ap.add_argument("--fit-order",type=int,default=14)
    ap.add_argument("--weak-orders",type=int,nargs="+",default=[12,24,48])
    ap.add_argument("--rcond",type=float,default=1e-10)
    args=ap.parse_args()
    if args.order<24 or args.fit_order<8 or min(args.weak_orders)<8: raise ValueError("quadrature too low")
    a=.005; nu=.0001; rho=1.; mu=nu
    f=Field(args.case/"set0.f00004"); c=coeff(args.case,f.step)
    if f.step!=40000 or abs(f.time-.8)>1e-9 or f.n!=7: raise ValueError("not N13 final P6 snapshot")
    if np.max(abs((f.hi-f.lo)/a-1))>1e-8: raise ValueError("nonuniform mesh")
    xy,uv,axis=native_arrays(f,a)
    L=lambda x:lamb(np.asarray(x)*a,c,a,nu,rho)
    # dimensionless coordinates, derivatives with respect to z/a,R/a
    lo=f.lo/a; hi=f.hi/a
    near=np.linalg.norm(np.maximum(np.maximum(lo,0),-hi),axis=1)
    far=np.linalg.norm(np.maximum(abs(lo),abs(hi)),axis=1)
    cut=np.flatnonzero((near<1-1e-9)&(far>1+1e-9))
    patch=np.flatnonzero((near<2.0-1e-9)&(far>1+1e-9))
    if len(cut)!=2: raise ValueError("unexpected cut topology")
    # smooth quintic switch, flat at endpoints; cutoff radii are exploratory, not cage changes
    def switch(s,l,h):
        t=np.clip((s-l)/(h-l),0,1)
        return t**3*(10-15*t+6*t*t),30*t*t*(1-t)**2/(h-l)
    def lift(x,sol=False):
        x=np.asarray(x); s=np.linalg.norm(x,axis=-1); r=x[...,1]; z=x[...,0]
        b,db=switch(s,1.05,1.8); u=L(x)[...,:2]*(1-b)[...,None]
        if sol:
            # Psi/R^2 from original radial harmonic; nondimensional streamfunction
            xcos=z/s; k=np.zeros_like(s)
            for n,(P,F) in enumerate(c,1):
                A=n*(n+3)/(2*(2*n+3))*s**(n+1)
                B=.25*n*(n-2)*s**(-n)
                C=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
                H=n*(n+1)*s**(n-1)
                I=.5*n*(n-2)*(2*n+1)*s**(-n)
                K=-.5*n*n*(2*n-1)*s**(-n-2)
                pr=A/(n+3)-C/n; fr=H/(n+1)-K/n
                if n==2: pr-=.25*n*s**(-n); fr-=.5*n*(2*n+1)*s**(-n)
                else: pr+=B/(2-n); fr+=I/(2-n)
                k+=nu/a*(pr*P+fr*F)*np.sqrt((2*n+1)/(4*np.pi))*Legendre.basis(n).deriv()(xcos)/(n*(n+1))
            u+=np.stack([-db*r*r/s*k,db*z*r/s*k],axis=-1)
        return u
    def factor(x,power):
        if power==0:return np.ones(len(x))
        s=np.linalg.norm(x,axis=1); b,_=switch(s,1.05,1.8)
        g=np.maximum(s*s-1,0)
        return (1-b)*g**power+b
    # global nodal IDs on patch; boundary trace is retained via fixed shared DOFs
    keys={}; ids={}; coords=[]; values=[]; membership={}
    for e in patch:
        ids[e]=[]
        for j,i in np.ndindex(f.n,f.n):
            pt=xy[e,j,i]/a; key=tuple(np.round(pt,10))
            if key not in keys:
                keys[key]=len(coords);coords.append(pt);values.append(uv[e,j,i])
            k=keys[key];ids[e].append(k);membership.setdefault(k,set()).add(int(e))
        ids[e]=np.array(ids[e])
    coords=np.array(coords); values=np.array(values); N=len(coords)
    # fixed outer patch boundary: all nodes on edges adjacent to nonpatch elements
    fixed=np.zeros(N,bool); patchset=set(patch)
    for e in patch:
        for dim in range(2):
            for side in (0,1):
                edge=lo[e,dim] if side==0 else hi[e,dim]
                if dim==1 and abs(edge)<1e-10: continue
                mid=(lo[e]+hi[e])/2;mid[dim]=edge+(-1 if side==0 else 1)*1e-5
                adj=np.flatnonzero(np.all((mid>=lo-1e-10)&(mid<=hi+1e-10),axis=1))
                if not any(k in patchset for k in adj):
                    kk=ids[e][abs(coords[ids[e],dim]-edge)<1e-9];fixed[kk]=True
    invj=np.linalg.inv(legvander(glj(f.n),f.n-1))
    def B(e,x):
        q=2*(np.asarray(x)-lo[e])/(hi[e]-lo[e])-1
        bx=legvander(q[:,0],f.n-1)@f.inv
        by=legvander(q[:,1],f.n-1)@(invj if axis[e] else f.inv)
        return np.einsum("ni,nj->nij",by,bx).reshape(len(q),-1)
    def quad(e,n):
        # fluid-only integration, split axial range at circle/radial edge intersections
        gx,gw=leggauss(n); zl,rl=lo[e]; zh,rh=hi[e]
        breaks=[zl,zh]
        for r in (rl,rh):
            if 0<=r<=1:
                for z in (-np.sqrt(1-r*r),np.sqrt(1-r*r)):
                    if zl<z<zh:breaks.append(z)
        pts=[]; weights=[]
        for l,h in zip(sorted(set(breaks))[:-1],sorted(set(breaks))[1:]):
            for z,w in zip((l+h)/2+(h-l)/2*gx,gw*(h-l)/2):
                r0=max(rl,np.sqrt(max(0,1-z*z)))
                if r0>=rh:continue
                r=(rh+r0)/2+(rh-r0)/2*gx
                pts.extend(np.column_stack([np.full(n,z),r]))
                weights.extend(w*gw*(rh-r0)/2*2*np.pi*r)
        return np.asarray(pts),np.asarray(weights)
    X=[]; W=[]; A=[]; Y=[]
    for e in patch:
        x,w=quad(e,args.fit_order)
        if not len(x):continue
        b=B(e,x); mat=np.zeros((len(x),N));mat[:,ids[e]]=b
        X.append(x);W.append(w);A.append(mat);Y.append(b@uv[e].reshape(-1,2))
    X=np.concatenate(X); W=np.concatenate(W); A=np.concatenate(A);Y=np.concatenate(Y)
    results=[]; models={}
    for label,power,sol,ridge in [("L01",0,False,0),("L02",1,False,0),("L03",2,False,0),("L05",1,True,0),("L02R",1,False,1e-3),("L05R",1,True,1e-3)]:
        mat=A*factor(X,power)[:,None]; target=Y-lift(X,sol)
        coeffs=values.copy()
        for d in range(2):
            lock=fixed.copy()
            if d==1:lock|=abs(coords[:,1])<1e-10;coeffs[abs(coords[:,1])<1e-10,d]=0
            free=~lock
            M=mat[:,free]*np.sqrt(W[:,None]); rhs=(target[:,d]-mat[:,lock]@coeffs[lock,d])*np.sqrt(W)
            rawsv=np.linalg.svd(M,compute_uv=False)
            if ridge:
                alpha=ridge*rawsv[0]
                M=np.vstack([M,alpha*np.eye(int(free.sum()))])
                rhs=np.r_[rhs,alpha*values[free,d]]
            v,_,rank,sv=np.linalg.lstsq(M,rhs,rcond=args.rcond);coeffs[free,d]=v
            results.append(dict(case=label,component=d,ridge=ridge,raw_rank=int(np.sum(rawsv>rawsv[0]*args.rcond)),raw_condition=float(rawsv[0]/max(rawsv[-1],1e-300)),unknowns=int(free.sum()),rank=int(rank),condition=float(sv[0]/sv[rank-1]) if rank else None,coefficient_max=float(np.max(abs(v))) if len(v) else 0))
        models[label]=(power,sol,coeffs)
    # L04 local divergence-free correction from streamfunction R^2*g^2*Q;
    # local annulus only, not a globally conforming mixed velocity space.
    powers=[(i,j) for i in range(5) for j in range(5-i)]
    def stream_basis(x):
        z,r=x.T; g=z*z+r*r-1
        Q=np.column_stack([z**i*r**(2*j) for i,j in powers])
        Qz=np.column_stack([i*z**(i-1)*r**(2*j) if i else np.zeros(len(z)) for i,j in powers])
        Qr=np.column_stack([2*j*z**i*r**(2*j-1) if j else np.zeros(len(z)) for i,j in powers])
        return np.stack([(2*g*g+4*r*r*g)[:,None]*Q+(r*g*g)[:,None]*Qr,-(4*r*z*g)[:,None]*Q-(r*g*g)[:,None]*Qz],axis=1)
    sel=np.linalg.norm(X,axis=1)<=1.5
    m=stream_basis(X[sel]); w=np.sqrt(W[sel]); target=Y[sel]-L(X[sel])[:,:2]
    cc,_,rank,sv=np.linalg.lstsq((m*w[:,None,None]).reshape(-1,len(powers)),(target*w[:,None]).ravel(),rcond=args.rcond)
    results.append(dict(case="L04",component="stream",unknowns=len(cc),rank=int(rank),condition=float(sv[0]/sv[rank-1]),coefficient_max=float(max(abs(cc)))))
    def evaluate(label,e,x):
        x=np.atleast_2d(x); b=B(e,x); u=b@uv[e].reshape(-1,2)
        if label=="L00":return u
        if label=="L04":return L(x)[:,:2]+stream_basis(x)@cc
        if e not in ids:return u
        power,sol,v=models[label]
        return lift(x,sol)+factor(x,power)[:,None]*(b@v[ids[e]])
    # independent surface validation against recorded runtime native surface
    rr=np.concatenate([np.loadtxt(k,ndmin=2) for k in sorted(args.case.glob("es_native_r*_t040000.dat")) if any(line.strip() and not line.startswith("#") for line in k.read_text().splitlines())])
    rr=rr[rr[:,3]>0]; xx=rr[:,2]; pts=np.column_stack([xx,np.sqrt(1-xx*xx)])
    native=f.sample(pts*a)
    err=float(np.max(abs(native[:,:2]-rr[:,13:15])))
    # columns 13/14 are uz/ur (header verified)
    lamb_err=float(np.max(abs(components(L(pts)[:,:2],xx)-rr[:,6:8])))
    if err>1e-8 or lamb_err>1e-8:raise ValueError(f"runtime phase mismatch {err} {lamb_err}")
    args.out.mkdir(parents=True,exist_ok=False)
    metrics=[]; distribution=[]
    labels=["L00","L01","L02","L03","L04","L05","L02R","L05R"]
    x,w=leggauss(args.order)
    for rad in [1,1.001,1.01,1.05,1.14,1.2,1.5,1.8,2.0]:
        pts=np.column_stack([rad*x,rad*np.sqrt(1-x*x)])
        sem,loc=f.sample(pts*a,True)
        lv=L(pts); hh=1e-5
        lg=np.stack([(L(pts+hh*d)[:,:2]-L(pts-hh*d)[:,:2])/(2*hh) for d in np.eye(2)],axis=2)
        nn=pts/rad; tt=np.column_stack([-nn[:,1],nn[:,0]])
        ls=mu/a*np.einsum("ni,nij,nj->n",tt,lg+lg.transpose(0,2,1),nn)
        pdiff=sem[:,2]-lv[:,2]; pdiff-=np.average(pdiff,weights=w)
        for label in labels:
            if label=="L04" and rad>1.5:continue
            u=[];grad=[]
            for pt,(e,q) in zip(pts,loc):
                u.append(evaluate(label,e,pt)[0])
                # one-sided radial-safe derivatives at wall using analytical local continuation
                # factor uses signed g on exterior; at wall use outward one-sided directional derivatives
                h=1e-5
                if rad==1:
                    n=pt/rad;t=np.array([-n[1],n[0]])
                    f0=evaluate(label,e,pt)[0]
                    dn=(-3*f0+4*evaluate(label,e,pt+h*n)[0]-evaluate(label,e,pt+2*h*n)[0])/(2*h)
                    dt=(evaluate(label,e,pt*np.cos(h)+t*np.sin(h))[0]-evaluate(label,e,pt*np.cos(h)-t*np.sin(h))[0])/(2*h)
                    grad.append(np.outer(dn,n)+np.outer(dt,t))
                else:
                    grad.append(np.column_stack([(evaluate(label,e,pt+h*d)[0]-evaluate(label,e,pt-h*d)[0])/(2*h) for d in np.eye(2)]))
            u=np.array(u);grad=np.array(grad); comp=components(u,x)
            n=pts/rad;t=np.column_stack([-n[:,1],n[:,0]])
            div=(grad[:,0,0]+grad[:,1,1]+u[:,1]/pts[:,1])/a
            shear=mu/a*np.einsum("ni,nij,nj->n",t,grad+grad.transpose(0,2,1),n)
            row=dict(case=label,radius=rad,normal_rms=rms(comp[:,0],w),tangent_rms=rms(comp[:,1],w),normal_max=max(abs(comp[:,0])),tangent_max=max(abs(comp[:,1])),div_rms=rms(div,w),shear_rms=rms(shear,w),velocity_change_rms=np.sqrt(np.average(np.sum((u-sem[:,:2])**2,axis=1),weights=w)),flux=2*np.pi*(a*rad)**2*np.dot(w,comp[:,0]))
            row["shear_lamb_difference_rms"]=rms(shear-ls,w)
            row["stored_pressure_lamb_gauge_free_rms"]=rms(pdiff,w)
            for k in ["normal","tangent"]:
                row[k+"_mse"]=row[k+"_rms"]**2;row[k+"_L2"]=np.sqrt(4*np.pi)*a*rad*row[k+"_rms"]
            metrics.append(row)
            distribution.extend(dict(case=label,radius=rad,mu=xx,weight=ww,un=v[0],ut=v[1],div=d,shear=s,lamb_shear=sl,stored_p=pp,lamb_p=pl) for xx,ww,v,d,s,sl,pp,pl in zip(x,w,comp,div,shear,ls,sem[:,2],lv[:,2]))
    poles=[]
    pp=np.array([[-1.,0.],[0.,1.],[1.,0.]])
    _,loc=f.sample(pp*a,True)
    for label in labels:
        for pt,(e,q) in zip(pp,loc):
            val=evaluate(label,e,pt)[0]; comp=components(val[None],pt[:1])[0]
            poles.append(dict(case=label,z_a=pt[0],R_a=pt[1],un=comp[0],ut=comp[1]))
    # interface jumps on shared patch edges and patch-to-background boundary
    interfaces=[]; seen=set()
    for e in patch:
        for dim in range(2):
            for side in (0,1):
                edge=hi[e,dim] if side else lo[e,dim]
                mid=(lo[e]+hi[e])/2;mid[dim]=edge+(1 if side else -1)*1e-5
                adj=np.flatnonzero(np.all((mid>=lo-1e-10)&(mid<=hi+1e-10),axis=1))
                if not len(adj):continue
                k=int(adj[0]); key=tuple(sorted([int(e),k]))
                if key in seen:continue
                seen.add(key)
                q=np.tile(mid,(65,1));q[:,dim]=edge;q[:,1-dim]=np.linspace(lo[e,1-dim],hi[e,1-dim],65)
                q=q[np.linalg.norm(q,axis=1)>1+1e-8]
                if not len(q):continue
                for label in ["L00","L01","L02","L03","L05","L02R","L05R"]:
                    interfaces.append(dict(case=label,e1=int(e+1),e2=k+1,max_jump=float(np.max(abs(evaluate(label,e,q)-evaluate(label,k,q))))))
    # weak local operators on fluid cut portions, dimensionless. Pressure basis P4 tensor.
    weak=[]
    for order in args.weak_orders:
        for e in cut:
            pts,ww=quad(e,order); b=B(e,pts); h=1e-5
            db=[(B(e,pts+h*d)-B(e,pts-h*d))/(2*h) for d in np.eye(2)]
            q=2*(pts-lo[e])/(hi[e]-lo[e])-1
            P=np.einsum("ni,nj->nij",legvander(q[:,1],4),legvander(q[:,0],4)).reshape(len(q),25)
            for power in [0,1,2]:
                g=factor(pts,power); dg=[(factor(pts+h*d,power)-factor(pts-h*d,power))/(2*h) for d in np.eye(2)]
                V=b*g[:,None]; Dz=db[0]*g[:,None]+b*dg[0][:,None]; Dr=db[1]*g[:,None]+b*dg[1][:,None]
                keep=abs(xy[e].reshape(-1,2)[:,1])>1e-10
                def gram(v):return v.T@(ww[:,None]*v)
                M=gram(V); K=gram(Dz)+gram(Dr)
                Mr=M[np.ix_(keep,keep)]; Kr=K[np.ix_(keep,keep)]+gram(V[:,keep]/pts[:,1,None])
                D=P.T@(ww[:,None]*np.column_stack([Dz,Dr[:,keep]+V[:,keep]/pts[:,1,None]]))
                for name,matrix in [("M_z",M),("M_r",Mr),("K_z",K),("K_r",Kr),("D",D)]:
                    sv=np.linalg.svd(matrix,compute_uv=False);rk=int(np.sum(sv>sv[0]*args.rcond))
                    weak.append(dict(order=order,element=int(e+1),power=power,operator=name,rows=matrix.shape[0],cols=matrix.shape[1],rank=rk,condition_retained=sv[0]/sv[rk-1],norm_fro=np.linalg.norm(matrix),smallest=sv[-1]))
    for name,data in [("metrics",metrics),("surface_distribution",distribution),("fit_rank",results),("interface_jumps",interfaces),("weak_local",weak),("surface_poles",poles)]:
        pd.DataFrame(data).to_csv(args.out/(name+".csv"),index=False)
    audit=dict(step=f.step,time=f.time,cut_elements=(cut+1).tolist(),patch_elements=(patch+1).tolist(),unique_nodes=N,fixed_outer_nodes=int(fixed.sum()),runtime_velocity_max=err,runtime_lamb_max=lamb_err,coefficients=c.tolist(),field_sha256=hashlib.sha256(f.path.read_bytes()).hexdigest(),source_sha256=hashlib.sha256((args.case/"set.usr").read_bytes()).hexdigest(),limitations=["Offline least squares to N13, not CFD or a manufactured Stokes solve","L04 local annulus only; no interface continuity claim","L01-L05 pressure unchanged/not solved; no pressure or traction accuracy claim","L06 independent fluid-only local quadrature, not assembled PNPN-2 or inf-sup certification","Weak derivatives finite differences; quadrature convergence required","Lifting and correction cutoff 1.05 to 1.8 exploratory, not changed extraction radius","Raw local matrix condition depends on basis scaling; no solver convergence claim","R variants use exploratory ridge 1e-3 times largest singular value, biased toward baseline nodal values","Surface derivatives use finite differences and local element continuation; not native discrete operators","No momentum residual or manufactured Stokes solve in this prototype"])
    (args.out/"audit.json").write_text(json.dumps(audit,indent=2))
    print(pd.DataFrame(metrics).query("radius == 1").to_string(index=False))
if __name__=="__main__":main()
