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
def run(case,field,out,args):
    f=Field(field)
    if f.step!=args.step: raise ValueError('wrong field timestep')
    c=coeff(case,f.step)
    a=args.radius; nu=args.nu; rho=args.rho; z0=args.center
    def L(x): return lamb(x-np.array([z0,0]),c,a,nu,rho)
    rings=list(case.glob(f'stage38_rings_r*_t{f.step:06d}.dat'))
    if not rings: raise ValueError('Stage38 phase check unavailable')
    r=np.concatenate([np.loadtxt(k,ndmin=2) for k in rings])
    if len(r)!=336 or len(np.unique(r[:,:2],axis=0))!=336: raise ValueError('incomplete/duplicate Stage38')
    if np.max(abs(r[:,3]-f.time))>1e-9 or np.any(r[:,2]!=f.step): raise ValueError('Stage38 time mismatch')
    pts=r[:,7:9]*a+[z0,0]
    pred=L(pts)
    audit={'step':f.step,'time':f.time,'coefficients':c.tolist(),
      'lamb_ring_velocity_max':float(np.max(abs(pred[:,:2]-r[:,12:14]))),
      'lamb_ring_pressure_max':float(np.max(abs(pred[:,2]-r[:,14])))}
    # Stage38 pressure indexing: columns 9,10,11 SEM; 12,13,14 Lamb
    actual=f.sample(pts)
    audit['sem_ring_velocity_max']=float(np.max(abs(actual[:,:2]-r[:,9:11])))
    audit['sem_ring_pressure_gaugefree_max']=float(np.max(abs((actual[:,2]-r[:,11])-np.mean(actual[:,2]-r[:,11]))))
    audit['phase_check_pass']=bool(audit['lamb_ring_velocity_max']<1e-8 and audit['lamb_ring_pressure_max']<1e-8)
    audit['runtime_sem_check_pass']=bool(audit['sem_ring_velocity_max']<1e-5)
    audit['runtime_sem_pressure_check_pass']=bool(audit['sem_ring_pressure_gaugefree_max']<1e-5)
    audit['source_sha256']=hashlib.sha256((case/'set.usr').read_bytes()).hexdigest() if (case/'set.usr').exists() else None
    audit['field_sha256']=hashlib.sha256(Path(field).read_bytes()).hexdigest()
    audit['interpretation']='Stored output trace only; do not certify physical surface accuracy if runtime crosscheck fails.'
    ring_rows=[]
    for radius in np.unique(r[:,4]):
        ii=r[:,4]==radius; ww=r[ii,6]
        delta=actual[ii,:2]-r[ii,9:11]
        pp=actual[ii,2]-r[ii,11]; pp-=np.average(pp,weights=ww)
        ring_rows.append(dict(radius=radius,velocity_vector_rms=np.sqrt(np.average(np.sum(delta**2,axis=1),weights=ww)),pressure_gaugefree_rms=rms(pp,ww),velocity_max=np.max(abs(delta))))
    pd.DataFrame(ring_rows).to_csv(out/'ring_crosscheck.csv',index=False)
    (out/'audit.json').write_text(json.dumps(audit,indent=2))
    if not audit['phase_check_pass']: raise ValueError('Lamb phase/formula crosscheck failed; see audit.json')
    xy,uv,axis=native_arrays(f,a)
    native_inv=np.linalg.inv(legvander(glj(f.n),f.n-1))
    rows=[]; metrics=[]; cross=[]; pole_rows=[]
    for n in args.orders:
        x,w=leggauss(n); pts=np.column_stack([z0+a*x,a*np.sqrt(1-x*x)])
        sem,loc=f.sample(pts,True)
        if any(k is None for k in loc): raise ValueError('surface location failed')
        v0=L(pts); v1=np.full((n,2),np.nan); v2=v1.copy(); regs={cut:np.zeros((n,2)) for cut in (.25,.5,.75)}
        for j,(e,q) in enumerate(loc):
            # local native nodes, with exact same polynomial space
            nodes=xy[e]; rad=np.linalg.norm(nodes-[z0,0],axis=-1)
            invy=native_inv if axis[e] else f.inv
            wx=legvander(np.array([q[0]]),f.n-1)[0]@f.inv
            wy=legvander(np.array([q[1]]),f.n-1)[0]@invy
            # D1 deliberately omitted on elements touching the singular origin
            if np.min(rad)>a*1e-10:
                v1[j]=np.einsum('i,j,ijc->c',wy,wx,L(nodes)[...,:2])
            for cut,rv in regs.items():
                # C2 smooth cutoff of singular continuation; arbitrary interior diagnostic.
                # Smoothstep transitions from zero at cut/2 to full Lamb at cut.
                tt=np.clip((rad/a-cut/2)/(cut/2),0,1)
                blend=tt**3*(10-15*tt+6*tt**2)
                vv=np.zeros_like(nodes); nz=blend>0
                vv[nz]=L(nodes[nz])[...,:2]*blend[nz,None]
                rv[j]=np.einsum('i,j,ijc->c',wy,wx,vv)
            exterior=rad>=a
            vals=np.zeros_like(nodes)
            vals[exterior]=L(nodes[exterior])[...,:2]
            v2[j]=np.einsum('i,j,ijc->c',wy,wx,vals)
        d=np.stack([components(v,x) for v in [v0[:,:2],v1,v2,sem[:,:2]]])
        errors=np.stack([d[0],d[1]-d[0],d[2]-d[1],d[3]-d[2]])
        # D1 undefined on singular elements: report common-support only, no silent imputation
        valid=np.isfinite(errors).all(axis=(0,2))
        st=np.sqrt(1-x*x); normal=np.column_stack([x,st]); tangent=np.column_stack([-st,x])
        grad=sem[:,3:7].reshape(-1,2,2)
        stress=rho*nu*(grad+grad.transpose(0,2,1))
        shear=np.einsum('ni,nij,nj->n',tangent,stress,normal)
        normalstress=np.einsum('ni,nij,nj->n',normal,stress,normal)
        # exterior analytical derivative (second-order one-sided); full angular term via finite difference
        h=1e-5
        l1=components(L(pts+ h*a*normal)[:,:2],x)
        l2=components(L(pts+2*h*a*normal)[:,:2],x)
        ds=(-3*d[0]+4*l1-l2)/(2*h*a)
        th=np.arccos(x); eps=1e-5
        def atangle(th):
            xx=np.cos(th); pp=np.column_stack([z0+a*xx,a*np.sin(th)])
            return components(L(pp)[:,:2],xx)
        dunth=(atangle(th+eps)[:,0]-atangle(th-eps)[:,0])/(2*eps)
        ls=rho*nu*(ds[:,1]-d[0,:,1]/a+dunth/a)
        pg=sem[:,2]-np.average(sem[:,2],weights=w)
        lp=v0[:,2]-np.average(v0[:,2],weights=w)
        regcomp={cut:components(rv,x) for cut,rv in regs.items()}
        native_trace=np.zeros((n,2))
        for j,(e,q) in enumerate(loc):
            wx=legvander(np.array([q[0]]),f.n-1)[0]@f.inv
            wy=legvander(np.array([q[1]]),f.n-1)[0]@(native_inv if axis[e] else f.inv)
            native_trace[j]=np.einsum('i,j,ijc->c',wy,wx,uv[e])
        metrics.append(dict(order=n,quantity='native_remap_roundtrip_vector_max',max_abs=np.max(abs(native_trace-sem[:,:2])),coverage=1))
        for m,key in enumerate(('un','ut')):
            for k in range(4):
                if np.isfinite(errors[k,:,m]).all():
                    v=errors[k,:,m]
                    metrics.append(dict(order=n,quantity=f'e{k}_{key}',coverage=1,rms=rms(v,w),mean_square=rms(v,w)**2,L2=np.sqrt(2*np.pi*a*a*np.sum(w*v*v)),max_abs=np.max(abs(v)),signed_mean=np.average(v,weights=w)))
        for j in range(n):
            row=dict(order=n,theta_deg=np.degrees(th[j]),mu=x[j],weight=w[j],element=int(loc[j][0]+1),D1_valid=bool(valid[j]),pSEM=sem[j,2],pLamb=v0[j,2],pSEM_gf=pg[j],pLamb_gf=lp[j],shearSEM=shear[j],shearLamb=ls[j],normal_traction_SEM_gf=normalstress[j]-pg[j],normal_traction_Lamb_gf=2*rho*nu*ds[j,0]-lp[j])
            for k in range(4):
                for m,key in enumerate(('un','ut')):
                    row[f'D{k}_{key}']=d[k,j,m];row[f'D{k}_{key}2']=d[k,j,m]**2;row[f'e{k}_{key}']=errors[k,j,m]
            for cut,rv in regcomp.items():
                for m,key in enumerate(('un','ut')):
                    row[f'D1R{cut}_{key}']=rv[j,m]
            rows.append(row)
        for k in range(4):
            mask=np.isfinite(d[k]).all(axis=1)
            for m,key in enumerate(('un','ut')):
                v=d[k,mask,m]; ww=w[mask]
                if not len(v):
                    metrics.append(dict(order=n,quantity=f"D{k}_{key}",coverage=0,rms=np.nan)); continue
                rr=rms(v,ww)
                metrics.append(dict(order=n,quantity=f'D{k}_{key}',coverage=ww.sum()/2,rms=rr,rms_over_U=rr/args.uinf,mean_square=rr**2,L2=np.sqrt(2*np.pi*a*a*np.sum(ww*v*v)),max_abs=np.max(abs(v)),signed_mean=np.average(v,weights=ww)))
        for m,key in enumerate(('un','ut')):
            for label,v in [('D2_minus_D0',d[2,:,m]-d[0,:,m]),('D3_minus_D2',d[3,:,m]-d[2,:,m])]+[(f'D1R{cut}',rv[:,m]) for cut,rv in regcomp.items()]:
                metrics.append(dict(order=n,quantity=label+'_'+key,coverage=1,rms=rms(v,w),mean_square=rms(v,w)**2,L2=np.sqrt(2*np.pi*a*a*np.sum(w*v*v)),max_abs=np.max(abs(v)),signed_mean=np.average(v,weights=w)))
            # Reduced exact decomposition, even where D1 is undefined
            E=np.stack([d[0,:,m],d[2,:,m]-d[0,:,m],d[3,:,m]-d[2,:,m]])
            G=(E*w)@E.T/w.sum()
            for i in range(3):
                for j in range(3): cross.append(dict(order=n,component=key,i=i,j=j,mean_product=G[i,j],coverage=1,scheme='reduced_D0_D2_D3'))
        for key,v in [('pressure_gf_difference',pg-lp),('shear_difference',shear-ls),('normal_traction_gf_difference',normalstress-pg-(2*rho*nu*ds[:,0]-lp))]:
            metrics.append(dict(order=n,quantity=key,coverage=1,rms=rms(v,w),mean_square=rms(v,w)**2,L2=np.sqrt(2*np.pi*a*a*np.sum(w*v*v)),max_abs=np.max(abs(v)),signed_mean=np.average(v,weights=w)))
        if valid.any():
            for m,key in enumerate(('un','ut')):
                E=errors[:,valid,m]; ww=w[valid]
                G=(E*ww)@E.T/ww.sum()
                for i in range(4):
                    for j in range(4): cross.append(dict(order=n,component=key,i=i,j=j,mean_product=G[i,j],coverage=ww.sum()/2,scheme='full_D0_D1_D2_D3'))
                metrics.append(dict(order=n,quantity=f'decomposition_closure_{key}',coverage=ww.sum()/2,rms=rms(E.sum(axis=0)-d[3,valid,m],ww)))
        metrics.append(dict(order=n,quantity='net_penetration_flux_D3',signed_mean=2*np.pi*a*a*np.sum(w*d[3,:,0])))
    # Poles are excluded from Gauss quadrature but checked independently.
    poles=np.array([-1.,1.]); ppts=np.column_stack([z0+a*poles,np.zeros(2)])
    ps=f.sample(ppts); pl=L(ppts)
    for j in range(2):
        pole_rows.append(dict(theta_deg=np.degrees(np.arccos(poles[j])),SEM_un=components(ps[:,:2],poles)[j,0],SEM_ut=components(ps[:,:2],poles)[j,1],Lamb_un=components(pl[:,:2],poles)[j,0],Lamb_ut=components(pl[:,:2],poles)[j,1]))
    pd.DataFrame(pole_rows).to_csv(out/'surface_poles.csv',index=False)
    pd.DataFrame(rows).to_csv(out/'surface_distribution.csv',index=False)
    pd.DataFrame(metrics).to_csv(out/'surface_metrics.csv',index=False)
    pd.DataFrame(cross).to_csv(out/'error_gram.csv',index=False)
    audit['D1_coverage_finest']=float(pd.DataFrame(metrics).query("order==@n and quantity=='D1_ut'").coverage.iloc[0])
    audit['D1_note']='Unregularized continuation undefined for origin-containing elements; D1R is cutoff sensitivity only.'
    (out/'audit.json').write_text(json.dumps(audit,indent=2))
    print(case.name,audit)
    print(pd.DataFrame(metrics).query("order==@n")[['quantity','rms','coverage']].to_string(index=False))
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=Path('STAGE1_FULL_RUNS'))
    ap.add_argument('--out',type=Path,default=Path('STAGE1_ROOT_CAUSE'))
    ap.add_argument('--cases',nargs='+',default=['A00_BASE','A03_CONSISTENT'])
    ap.add_argument('--orders',nargs='+',type=int,default=[48,96,192,384])
    ap.add_argument('--radius',type=float,default=.005)
    ap.add_argument('--center',type=float,default=0.)
    ap.add_argument('--nu',type=float,default=.0001)
    ap.add_argument('--rho',type=float,default=1.)
    ap.add_argument('--uinf',type=float,default=1.)
    ap.add_argument('--step',type=int,default=40000)
    ap.add_argument('--field',default='set0.f00004')
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    failures={}; reviews={}
    for name in args.cases:
        out=args.out/name;out.mkdir()
        try:
            run(args.root/name,args.root/name/args.field,out,args)
            au=json.loads((out/'audit.json').read_text())
            reviews[name]=[k for k in ('runtime_sem_check_pass','runtime_sem_pressure_check_pass') if not au[k]]
            if au['D1_coverage_finest']<1-1e-12: reviews[name].append('D1 incomplete')
            reviews[name].append('BF reference and physical traction not independently validated')
        except Exception as e:
            failures[name]=str(e); traceback.print_exc()
    (args.out/'status.json').write_text(json.dumps({'failures':failures,'reviews':reviews,'note':'Diagnostic decomposition, not proof of causal dominance; D1 continuation is hypothetical; pressure/shear are SEM trace versus Lamb, not BF truth.'},indent=2))
    return bool(failures)
if __name__=='__main__': sys.exit(main())
