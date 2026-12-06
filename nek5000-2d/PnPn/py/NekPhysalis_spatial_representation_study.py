#!/usr/bin/env python3
"""Stage 1 surface error decomposition, read-only, numpy scipy pandas pymech."""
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

def rms(v,w): return np.sqrt(np.average(np.asarray(v)**2,weights=w))
def components(v,x):
    st=np.sqrt(np.maximum(0,1-x*x))
    return np.stack([v[:,0]*x+v[:,1]*st,-v[:,0]*st+v[:,1]*x],axis=1)
def coeff(case,step):
    d=np.loadtxt(case/'stage35AD_coeff8.dat')
    d=d[d[:,0]==step]
    if len(d)!=3 or not np.array_equal(np.sort(d[:,2]),[1,2,3]): raise ValueError('missing/duplicate HN3 coefficients')
    return d[np.argsort(d[:,2]),5:7]

def extension(x,c,a,nu,mode):
    """Regular interior auxiliary field, never a physical rigid-body velocity.
    Axisymmetric streamfunction modes for R03: f=s^(n+1)(1-s^2)^2 b.
    u_n=n(n+1) f/s^2 Y, u_t=f'/s dY.
    """
    shape=x.shape; x=np.reshape(x,(-1,2)); s=np.linalg.norm(x,axis=1)/a
    out=np.zeros_like(x); mask=s>1e-12
    q=s[mask]; mu=x[mask,0]/(a*q); st=x[mask,1]/(a*q)
    un=np.zeros_like(q); ut=un.copy()
    for n in range(1,4):
        cc=np.zeros_like(c); cc[n-1]=c[n-1]
        # At equator-like angle with nonzero dY, recover radial tangential coefficient derivative.
        th=.73; xx=np.cos(th); yy=np.sin(th)
        norm=np.sqrt((2*n+1)/(4*np.pi)); L=Legendre.basis(n)
        dy=-norm*yy*L.deriv()(xx)
        h=1e-5
        pts=a*np.array([[xx,yy]])*np.array([[1],[1+h],[1+2*h]])
        vv=lamb(pts,cc,a,nu,1)[:,:2]@np.array([-yy,xx])
        k=(-3*vv[0]+4*vv[1]-vv[2])/(2*h*dy)
        Y=norm*L(mu); dY=-norm*st*L.deriv()(mu)
        if mode=='R01':
            # regular Cartesian vector polynomial via gradient of solid harmonic times (s^2-1)
            b=k/2; un+=b*n*q**(n-1)*(q*q-1)*Y
            ut+=b*q**(n-1)*(q*q-1)*dY
        elif mode=='R02':
            # tangent-only wall derivative matching; regular at origin
            ut+=.5*k*q**(n+1)*(q*q-1)*dY
        elif mode=='R03':
            b=k/8
            ff=b*q**(n+1)*(1-q*q)**2
            fp=b*((n+1)*q**n*(1-q*q)**2-4*q**(n+2)*(1-q*q))
            un+=n*(n+1)*ff/q**2*Y; ut+=fp/q*dY
    if mode in ('R01','R03'):
        cc=np.zeros_like(c); cc[0]=c[0]
        th=.73; xx=np.cos(th); yy=np.sin(th); dy=-np.sqrt(3/(4*np.pi))*yy
        h=1e-5; pts=a*np.array([[xx,yy]])*np.array([[1],[1+h],[1+2*h]])
        vv=lamb(pts,cc,a,nu,1)[:,:2]@np.array([-yy,xx])
        k=(-3*vv[0]+4*vv[1]-vv[2])/(2*h*dy)
        out[~mask,0]=(-.5 if mode=='R01' else .25)*k*np.sqrt(3/(4*np.pi))
    out[mask,0]=un*mu-ut*st; out[mask,1]=un*st+ut*mu
    return out.reshape(shape)

def local_operator(f,loc,axis):
    invj=np.linalg.inv(legvander(glj(f.n),f.n-1))
    E=[]; W=[]; G=[]
    for e,q in loc:
        bx=legvander(np.array([q[0]]),f.n-1)[0]
        by=legvander(np.array([q[1]]),f.n-1)[0]
        dx=np.array([legval(q[0],legder(np.eye(f.n)[k])) for k in range(f.n)])
        dy=np.array([legval(q[1],legder(np.eye(f.n)[k])) for k in range(f.n)])
        ix=f.inv; iy=invj if axis[e] else ix
        wx=bx@ix; wy=by@iy
        W.append(np.outer(wy,wx).ravel())
        dg=np.stack([np.outer(wy,dx@ix).ravel(),np.outer(dy@iy,wx).ravel()],axis=1)
        G.append(dg@np.linalg.inv(f.ev(e,q)[1][:2]))
        E.append(e)
    return np.array(E),np.array(W),np.array(G)

def run_study(args):
    case=args.root/args.case; out=args.out
    out.mkdir(parents=True,exist_ok=False)
    f=Field(case/args.field)
    if f.step!=args.step: raise ValueError('field step mismatch')
    c=coeff(case,f.step); a=args.radius; nu=args.nu; rho=args.rho
    origin=np.array([args.center,0.])
    L=lambda x:lamb(x-origin,c,a,nu,rho)
    xy,u,axis=native_arrays(f,a)
    rad=np.linalg.norm(xy-origin,axis=-1)/a
    rings=list(case.glob(f'stage38_rings_r*_t{f.step:06d}.dat'))
    rr=np.concatenate([np.loadtxt(k,ndmin=2) for k in rings])
    if len(rr)!=336 or len(np.unique(rr[:,:2],axis=0))!=336 or np.any(rr[:,2]!=f.step) or np.max(abs(rr[:,3]-f.time))>1e-9: raise ValueError('Stage38 identity check')
    rp=rr[:,7:9]*a+origin
    lv=L(rp); rv=f.sample(rp)
    lpmax=float(np.max(abs(lv[:,2]-rr[:,14])))
    lvmax=float(np.max(abs(lv[:,:2]-rr[:,12:14])))
    if max(lpmax,lvmax)>1e-8: raise ValueError('Lamb formula/phase mismatch')
    audit=dict(step=f.step,time=f.time,field_sha256=hashlib.sha256((case/args.field).read_bytes()).hexdigest(),source_sha256=hashlib.sha256((case/'set.usr').read_bytes()).hexdigest() if (case/'set.usr').exists() else None,
               lamb_ring_velocity_max=lvmax,lamb_ring_pressure_max=lpmax,runtime_sem_velocity_max=float(np.max(abs(rv[:,:2]-rr[:,9:11]))),
               runtime_sem_pressure_gaugefree_max=float(np.max(abs(rv[:,2]-rr[:,11]-np.mean(rv[:,2]-rr[:,11])))),
               note='Offline feasibility only. No momentum/pressure solve. R04 is non-polynomial physical reconstruction; R05 is a hypothetical nodal change. All pressure remains unchanged; no traction accuracy certification.')
    # Fit only at independent training nodes, not validation quadrature.
    xt,_=leggauss(args.fit_points)
    pt=origin+a*np.column_stack([xt,np.sqrt(1-xt*xt)])
    _,loc=f.sample(pt,True)
    if any(k is None for k in loc): raise ValueError('training surface location failed')
    et,wt,gt=local_operator(f,loc,axis)
    cut=np.unique(et)
    # Include any element containing the sampled interface nodes in shared-node update.
    # coordinate keys are quantized at a tiny fraction of a. Audit actual match.
    keys=np.rint((xy-origin)/(a*1e-9)).astype(np.int64).reshape(-1,2)
    _,gid=np.unique(keys,axis=0,return_inverse=True)
    gid=gid.reshape(rad.shape)
    base=u.copy()
    # R00..R03 use the actual exterior nodal field, changing only auxiliary interior.
    # Companion synthetic Lamb exterior controls separate interpolation from coupling.
    ext=rad>=1
    synthetic=np.zeros_like(u)
    synthetic[ext]=L(xy[ext])[...,:2]
    candidates={'D3_actual':base,'D2_piecewise':synthetic}
    for mode in ['R00','R01','R02','R03']:
        for tag,src in [('actual',base),('lamb',synthetic)]:
            v=src.copy()
            v[~ext]=0 if mode=='R00' else extension(xy[~ext]-origin,c,a,nu,mode)
            candidates[mode+'_'+tag]=v
    # R05: shared-node least-squares changes; no alterations beyond extraction radius.
    # Protect axis radial component. Two variants expose tradeoff, not a solver.
    train=np.einsum('ij,ijc->ic',wt,base[et].reshape(len(et),-1,2))
    fits=[]
    for label,allowed in [('R05_interior',rad<1),('R05_near',rad<args.lock_radius)]:
        ids=np.unique(gid[cut][allowed[cut]])
        # exclude any shared coordinate with a locked copy
        ids=np.setdiff1d(ids,np.unique(gid[~allowed]))
        idx={int(k):i for i,k in enumerate(ids)}
        A=np.zeros((len(et),len(ids)))
        for i,e in enumerate(et):
            for k,w in zip(gid[e].ravel(),wt[i]):
                if int(k) in idx: A[i,idx[int(k)]]+=w
        v=base.copy(); fitinfo={'case':label,'dofs':len(ids)}
        for comp in range(2):
            active=np.ones(len(ids),bool)
            if comp==1:
                axisids=np.unique(gid[np.abs(xy[...,1])<a*1e-10])
                active=~np.isin(ids,axisids)
            M=A[:,active]
            U,S,Vh=np.linalg.svd(M,full_matrices=False)
            keep=S>args.rcond*S[0] if len(S) else np.zeros(0,bool)
            delta=-(Vh[keep].T@((U[:,keep].T@train[:,comp])/S[keep])) if np.any(keep) else np.zeros(M.shape[1])
            all_delta=np.zeros(int(gid.max())+1); all_delta[ids[active]]=delta
            v[...,comp]+=all_delta[gid]
            fitinfo.update({f'rank_{comp}':int(keep.sum()),f'condition_{comp}':float(S[0]/S[keep][-1]) if np.any(keep) else None,
                f'fit_residual_rms_{comp}':float(np.sqrt(np.mean((train[:,comp]+M@delta)**2))),
                f'max_delta_{comp}':float(np.max(abs(delta))) if len(delta) else 0.})
        candidates[label]=v; fits.append(fitinfo)
    pd.DataFrame(fits).to_csv(out/'constraint_rank.csv',index=False)
    node_rows=[]
    for name,v in candidates.items():
        delta=np.linalg.norm(v-base,axis=-1)
        # shared coordinate consistency for the represented velocity
        flat=v.reshape(-1,2); idsflat=gid.ravel()
        lo=np.full((int(gid.max())+1,2),np.inf); hi=-lo.copy()
        np.minimum.at(lo,idsflat,flat); np.maximum.at(hi,idsflat,flat)
        node_rows.append(dict(case=name,max_nodal_change=float(delta.max()),
            max_exterior_node_change=float(delta[ext].max()),max_locked_node_change=float(delta[rad>=args.lock_radius].max()),
            max_shared_copy_difference=float(np.max(hi-lo))))
    pd.DataFrame(node_rows).to_csv(out/'nodal_audit.csv',index=False)
    # Independent surface quadrature and exterior rings; evaluate velocity gradients
    # directly from the same native tensor basis.
    rows=[]; metrics=[]
    def evaluate(points,mu,weights,order,radius):
        sem,loc=f.sample(points,True)
        if any(k is None for k in loc): raise ValueError('validation location failed')
        E,W,G=local_operator(f,loc,axis)
        normal=np.column_stack([mu,np.sqrt(np.maximum(0,1-mu*mu))]); tangent=np.column_stack([-normal[:,1],normal[:,0]])
        lp=L(points)
        # exterior analytical derivatives (one-sided radial; angular centered).
        h=1e-5; th=np.arccos(mu)
        l1=L(points+a*h*normal)[:,:2]; l2=L(points+2*a*h*normal)[:,:2]
        ds=(-3*lp[:,:2]+4*l1-l2)/(2*h*a)
        # derivative of Cartesian velocity along arc; avoids pole ambiguity (Gauss nodes exclude poles)
        pp=lambda ang:origin+a*radius*np.column_stack([np.cos(ang),np.sin(ang)])
        dt=(L(pp(th+h))[:,:2]-L(pp(th-h))[:,:2])/(2*h*a*radius)
        lg=ds[:,:,None]*normal[:,None,:]+dt[:,:,None]*tangent[:,None,:]
        vals={}
        for name,v in candidates.items():
            vv=v[E].reshape(len(E),-1,2)
            vals[name]=(np.einsum('ij,ijc->ic',W,vv),np.einsum('ijc,ijd->icd',vv,G))
        if np.max(abs(vals['D3_actual'][0]-sem[:,:2]))>1e-9: raise ValueError('native/output polynomial trace mismatch')
        vals['Lamb']=(lp[:,:2],lg)
        # R04 smooth blend with SEM, exact wall by construction, zero blend derivative at wall.
        # This is not a nodal SEM field and not a solved PDE.
        q=np.clip((radius-1)/(args.lock_radius-1),0,1); b=q*q*(3-2*q)
        db=6*q*(1-q)/(a*(args.lock_radius-1))
        bv,bg=vals['D3_actual']
        vals['R04_lifting']=(lp[:,:2]+b*(bv-lp[:,:2]),lg+b*(bg-lg)+db*(bv-lp[:,:2])[:,:,None]*normal[:,None,:])
        for name,(v,g) in vals.items():
            comp=components(v,mu)
            stress=rho*nu*(g+g.transpose(0,2,1))
            shear=np.einsum('ni,nij,nj->n',tangent,stress,normal)
            ns=np.einsum('ni,nij,nj->n',normal,stress,normal)
            ls=rho*nu*np.einsum('ni,nij,nj->n',tangent,lg+lg.transpose(0,2,1),normal)
            div=g[:,0,0]+g[:,1,1]+v[:,1]/points[:,1]
            err=v-bv
            rec=dict(case=name,order=order,radius=radius,
                un_rms=rms(comp[:,0],weights),ut_rms=rms(comp[:,1],weights),
                un_mse=rms(comp[:,0],weights)**2,ut_mse=rms(comp[:,1],weights)**2,
                un_L2=np.sqrt(2*np.pi*(a*radius)**2*np.sum(weights*comp[:,0]**2)),
                ut_L2=np.sqrt(2*np.pi*(a*radius)**2*np.sum(weights*comp[:,1]**2)),
                un_max=np.max(abs(comp[:,0])),ut_max=np.max(abs(comp[:,1])),
                net_flux=2*np.pi*(a*radius)**2*np.sum(weights*comp[:,0]),
                divergence_rms=rms(div,weights),shear_rms=rms(shear,weights),
                shear_vs_lamb_rms=rms(shear-ls,weights),
                velocity_change_rms=np.sqrt(np.average(np.sum(err**2,axis=1),weights=weights)),
                gradient_change_rms=np.sqrt(np.average(np.sum((g-bg)**2,axis=(1,2)),weights=weights)))
            metrics.append(rec)
            if radius==1 and order==max(args.orders):
                pg=sem[:,2]-np.average(sem[:,2],weights=weights)
                for j in range(len(mu)):
                    rows.append(dict(case=name,mu=mu[j],theta_deg=np.degrees(th[j]),weight=weights[j],un=comp[j,0],ut=comp[j,1],un2=comp[j,0]**2,ut2=comp[j,1]**2,shear=shear[j],divergence=div[j],p_output_gf=pg[j] if name!='Lamb' else lp[j,2]-np.average(lp[:,2],weights=weights),normal_viscous_stress=ns[j]))
    for n in args.orders:
        mu,w=leggauss(n)
        for radius in ([1.,1.001,1.01,1.05,1.10,1.14,1.20,1.30] if n==max(args.orders) else [1.]):
            points=origin+a*radius*np.column_stack([mu,np.sqrt(1-mu*mu)])
            evaluate(points,mu,w,n,radius)
    # Pole values, independent of quadrature; shear/divergence not evaluated here.
    mu=np.array([-1.,1.]); pts=origin+a*np.column_stack([mu,np.zeros(2)])
    _,loc=f.sample(pts,True)
    if any(k is None for k in loc): raise ValueError('pole location failed')
    E,W,G=local_operator(f,loc,axis)
    pole_rows=[]
    for name,v in candidates.items():
        vv=np.einsum('ij,ijc->ic',W,v[E].reshape(len(E),-1,2))
        for j in range(2):
            pole_rows.append(dict(case=name,theta_deg=np.degrees(np.arccos(mu[j])),un=vv[j,0]*mu[j],ut=vv[j,1]*mu[j]))
    for name in ('Lamb','R04_lifting'):
        vv=L(pts)[:,:2]
        for j in range(2):
            pole_rows.append(dict(case=name,theta_deg=np.degrees(np.arccos(mu[j])),un=vv[j,0]*mu[j],ut=vv[j,1]*mu[j]))
    pd.DataFrame(pole_rows).to_csv(out/'surface_poles.csv',index=False)
    pd.DataFrame(metrics).to_csv(out/'metrics.csv',index=False)
    pd.DataFrame(rows).to_csv(out/'surface_distribution.csv',index=False)
    audit['runtime_crosscheck_pass']=max(audit['runtime_sem_velocity_max'],audit['runtime_sem_pressure_gaugefree_max'])<1e-5
    audit['status']='REVIEW_OFFLINE_ONLY'
    audit['fit_points']=args.fit_points; audit['validation_orders']=args.orders; audit['lock_radius']=args.lock_radius; audit['rcond']=args.rcond
    (out/'audit.json').write_text(json.dumps(audit,indent=2))
    print(pd.DataFrame(metrics).query('radius==1 and order==@n')[['case','un_rms','ut_rms','shear_vs_lamb_rms','divergence_rms']].to_string(index=False))

def main():
    ap=argparse.ArgumentParser(description='NekPhysalis offline spatial representation feasibility study')
    ap.add_argument('--root',type=Path,default=Path('STAGE1_FULL_RUNS'))
    ap.add_argument('--case',default='A03_CONSISTENT')
    ap.add_argument('--out',type=Path,default=Path('STAGE1_SPATIAL_STUDY'))
    ap.add_argument('--field',default='set0.f00004')
    ap.add_argument('--step',type=int,default=40000)
    ap.add_argument('--radius',type=float,default=.005)
    ap.add_argument('--center',type=float,default=0.)
    ap.add_argument('--nu',type=float,default=.0001)
    ap.add_argument('--rho',type=float,default=1.)
    ap.add_argument('--orders',type=int,nargs='+',default=[48,96,192,384])
    ap.add_argument('--fit-points',type=int,default=64)
    ap.add_argument('--lock-radius',type=float,default=1.14)
    ap.add_argument('--rcond',type=float,default=1e-6)
    args=ap.parse_args()
    if args.fit_points in args.orders or min(args.orders)<2 or args.lock_radius<=1 or not 0<args.rcond<1: ap.error('independent fit/validation quadrature and valid parameters required')
    run_study(args)
if __name__=='__main__': main()
