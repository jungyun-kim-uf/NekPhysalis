#!/usr/bin/env python3
"""Independent assembled mixed Stokes patch on actual N13 uniform mesh.
Not a Nek5000 core modification. Dimensionless a,U,mu U/a.
Requires numpy scipy pandas and original_lamb_enrichment_study.py beside this file.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,svd,null_space
from numpy.polynomial.legendre import leggauss,legvander,Legendre
from NekPhysalis_original_lamb_enrichment_study import Field,native_arrays,glj,coeff,lamb

def run(args):
    f=Field(args.case/'set0.f00004'); a=.005; nu=.0001
    c=coeff(args.case,40000)
    if f.step!=40000 or f.n!=7 or abs(f.time-.8)>1e-9: raise ValueError("Require N13 P6 final snapshot")
    lo=f.lo/a; hi=f.hi/a
    if np.max(abs(hi-lo-1))>1e-8: raise ValueError("Require uniform affine mesh")
    xy,uv,axis=native_arrays(f,a)
    patch=np.flatnonzero(np.linalg.norm(np.maximum(np.maximum(lo,0),-hi),axis=1)<2-1e-9)
    if len(patch)!=8: raise ValueError("Unexpected patch topology")
    keys={}; coords=[]; vals=[]; ids={}
    for e in patch:
        ids[e]=[]
        for pt,v in zip(xy[e].reshape(-1,2)/a,uv[e].reshape(-1,2)):
            k=tuple(np.round(pt,9))
            if k not in keys: keys[k]=len(coords);coords.append(pt);vals.append(v)
            elif np.max(abs(vals[keys[k]]-v))>1e-8: raise ValueError("Discontinuous snapshot")
            ids[e].append(keys[k])
        ids[e]=np.array(ids[e])
    coords=np.array(coords); vals=np.array(vals); N=len(coords); nv=2*N; npres=25*len(patch)
    fixed=np.zeros((2,N),bool)
    edge=(abs(coords[:,0])>2-1e-9)|(coords[:,1]>2-1e-9)
    fixed[:,edge]=True;fixed[1,abs(coords[:,1])<1e-9]=True
    free=np.flatnonzero(~fixed.ravel()); lock=np.flatnonzero(fixed.ravel())
    invj=np.linalg.inv(legvander(glj(7),6))
    def L(x):
        return lamb(x*a,c,a,nu,1)/np.array([1,1,nu/a])
    def switch(s):
        t=np.clip((s-1.05)/.75,0,1)
        return t**3*(10-15*t+6*t*t),30*t*t*(1-t)**2/.75
    def lift(x,localized):
        u=L(x)[:,:2]
        if not localized:return u
        z,r=x.T;s=np.hypot(z,r);b,db=switch(s)
        k=np.zeros(len(x))
        for n,(P,F) in enumerate(c,1):
            A=n*(n+3)/(2*(2*n+3))*s**(n+1)
            C=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
            H=n*(n+1)*s**(n-1);K=-.5*n*n*(2*n-1)*s**(-n-2)
            pr=A/(n+3)-C/n-.25*n*s**(-n)
            fr=H/(n+1)-K/n-.5*n*(2*n+1)*s**(-n)
            k+=nu/a*(pr*P+fr*F)*np.sqrt((2*n+1)/(4*np.pi))*Legendre.basis(n).deriv()(z/s)/(n*(n+1))
        return (1-b[:,None])*u+np.column_stack([-db*r*r/s*k,db*z*r/s*k])
    def strain_l(x,localized):
        u=lift(x,localized); h=2e-5
        dz,dr=[(lift(x-2*d,localized)-8*lift(x-d,localized)+8*lift(x+d,localized)-lift(x+2*d,localized))/(12*h) for d in np.eye(2)*h]
        return np.column_stack([dz[:,0],dr[:,1],u[:,1]/x[:,1],(dr[:,0]+dz[:,1])/np.sqrt(2)]),dz[:,0]+dr[:,1]+u[:,1]/x[:,1]
    def quad(e,n):
        gx,gw=leggauss(n); zl,rl=lo[e];zh,rh=hi[e]
        breaks=[zl,zh]
        # split at sphere intersection and localization radii where feasible
        for rad in (1.,1.05,1.8):
            for r in (rl,rh):
                if r<=rad:
                    for z in (-np.sqrt(rad*rad-r*r),np.sqrt(rad*rad-r*r)):
                        if zl<z<zh:breaks.append(z)
        pts=[];ws=[]
        for l,h in zip(sorted(set(breaks))[:-1],sorted(set(breaks))[1:]):
            for z,w in zip((l+h)/2+(h-l)/2*gx,gw*(h-l)/2):
                r0=max(rl,np.sqrt(max(0,1-z*z)))
                if r0>=rh:continue
                rb=[r0,rh]
                for rad in (1.05,1.8):
                    rr=np.sqrt(max(0,rad*rad-z*z))
                    if r0<rr<rh:rb.append(rr)
                rb.sort()
                for l2,h2 in zip(rb[:-1],rb[1:]):
                    r=(h2+l2)/2+(h2-l2)/2*gx
                    pts.extend(np.column_stack([np.full(n,z),r]))
                    ws.extend(w*gw*(h2-l2)/2*2*np.pi*r)
        return np.asarray(pts),np.asarray(ws)
    def basis(e,x):
        q=2*(x-lo[e])-1
        def b(t,inv):
            v=legvander(t,6)
            dv=np.column_stack([Legendre.basis(i).deriv()(t) for i in range(7)])
            return v@inv,2*dv@inv
        X,Xz=b(q[:,0],f.inv);Y,Yr=b(q[:,1],invj if axis[e] else f.inv)
        prod=lambda a,b:np.einsum('ni,nj->nij',a,b).reshape(len(x),49)
        B=prod(Y,X);Z=prod(Y,Xz);R=prod(Yr,X)
        s=np.linalg.norm(x,axis=1); g=s*s-1; b,db=switch(s)
        fac=(1-b)*g+b
        df=2*s*(1-b)+db*(1-g)
        Z=fac[:,None]*Z+(df*x[:,0]/s)[:,None]*B
        R=fac[:,None]*R+(df*x[:,1]/s)[:,None]*B
        B=fac[:,None]*B
        P=prod5(q)
        return B,Z,R,P
    def prod5(q):
        return np.einsum('ni,nj->nij',legvander(q[:,1],4),legvander(q[:,0],4)).reshape(len(q),25)
    def arrays(e,x):
        B,Z,R,P=basis(e,x);m=len(x)
        V=np.zeros((m,2,98)); E=np.zeros((m,4,98))
        V[:,0,:49]=B;V[:,1,49:]=B
        E[:,0,:49]=Z;E[:,1,49:]=R;E[:,2,49:]=B/x[:,1,None]
        E[:,3,:49]=R/np.sqrt(2);E[:,3,49:]=Z/np.sqrt(2)
        return V,E,E[:,0]+E[:,1]+E[:,2],P
    records=[]
    for order in args.orders:
        K=np.zeros((nv,nv));M=K.copy();D=np.zeros((npres,nv));W=np.zeros((npres,npres))
        rhs=np.zeros((4,nv)); divrhs=np.zeros((4,npres)); mean=np.zeros(npres)
        blocks=[]
        for j,e in enumerate(patch):
            x,w=quad(e,order); V,E,B,P=arrays(e,x); vi=np.r_[ids[e],ids[e]+N]; pi=np.arange(j*25,(j+1)*25)
            vw=V*np.sqrt(w[:,None,None]);ew=E*np.sqrt(w[:,None,None])
            K[np.ix_(vi,vi)]+=2*ew.reshape(-1,98).T@ew.reshape(-1,98)
            M[np.ix_(vi,vi)]+=vw.reshape(-1,98).T@vw.reshape(-1,98)
            D[np.ix_(pi,vi)]+=P.T@(w[:,None]*B)
            W[np.ix_(pi,pi)]+=P.T@(w[:,None]*P);mean[pi]=P.T@w
            for k in range(4):
                EL,DL=strain_l(x,k>=2)
                rhs[k,vi]-=2*np.einsum('qci,qc,q->i',E,EL,w)
                PL=L(x)[:,2]*(1-switch(np.linalg.norm(x,axis=1))[0] if k>=2 else 1)
                rhs[k,vi]+=B.T@(w*PL)
                divrhs[k,pi]-=P.T@(w*DL)
                if k==1:
                    # independent exact pressure-only solution p*=z+R^2.
                    rhs[k,vi]+=np.einsum('qci,qc,q->i',V,np.column_stack([np.ones(len(x)),2*x[:,1]]),w)
            blocks.append((e,vi,pi))
        A=K[np.ix_(free,free)]; scale=np.sqrt(np.diag(A)); As=A/scale[:,None]/scale[None,:]
        ev,Q=eigh(As); keep=ev>args.rcond*ev[-1]; T=(Q[:,keep]/np.sqrt(ev[keep]))/scale[:,None]
        # Pressure whitening with explicit numerical rank reduction.
        ps=np.sqrt(np.diag(W)); ew,Qw=eigh(W/ps[:,None]/ps[None,:]); kp=ew>args.rcond*ew[-1]
        J=(Qw[:,kp]/np.sqrt(ew[kp]))/ps[:,None]
        J=J@null_space((mean@J)[None,:])
        G=J.T@D[:,free]@T
        U,s,Vh=svd(G,full_matrices=False); good=s>args.schur_tol*s[0]
        for k,name in enumerate(['S00_LAMB','S01_PRESSURE','S02_N13_BOUNDARY','S03_FLUX_COMPATIBLE']):
            u=np.zeros(nv)
            if k>=2:u[lock]=vals.T.ravel()[lock]
            # Independent surface flux of the prescribed polynomial boundary.
            # Integral of top correction shape 1-z^2/4 times 2*pi*R at R=2.
            def boundary_flux(v):
                gx,gw=leggauss(16); flux=0.
                for e,vi,pi in blocks:
                    for dim in (0,1):
                        for side in (-1,1):
                            edgeval=(lo if side==-1 else hi)[e,dim]
                            if not (dim==0 and abs(abs(edgeval)-2)<1e-9 or dim==1 and abs(edgeval-2)<1e-9):continue
                            pp=np.zeros((len(gx),2));pp[:,dim]=edgeval
                            pp[:,1-dim]=(lo[e,1-dim]+hi[e,1-dim])/2+gx/2
                            vv=arrays(e,pp)[0]@v[vi]
                            flux+=np.sum(gw/2*2*np.pi*pp[:,1]*side*vv[:,dim])
                return float(flux)
            rawflux=boundary_flux(u) if k>=2 else 0.
            amp=0.
            if k==3:
                amp=-rawflux/(32*np.pi/3)
                top=abs(coords[:,1]-2)<1e-9
                u[N+np.flatnonzero(top)]+=amp*(1-coords[top,0]**2/4)
            imposed_flux=boundary_flux(u) if k>=2 else 0.
            b=T.T@(rhs[k,free]-K[np.ix_(free,lock)]@u[lock])
            d=J.T@(divrhs[k]-D[:,lock]@u[lock])
            # K u - D^T p = rhs; D u = d.
            y=U[:,good]@((U[:,good].T@(d-G@b))/s[good]**2)
            u[free]=T@(b+G.T@y); pr=J@y
            # subtract constant pressure gauge (one P0 per element)
            gauge=mean@pr/mean[::25].sum();pr[::25]-=gauge
            mom=K@u-D.T@pr-rhs[k]
            mass=D@u-divrhs[k]
            rec=dict(order=order,case=name,velocity_dofs=len(free),retained_velocity=int(keep.sum()),pressure_dofs=npres,retained_pressure=int(kp.sum()),schur_rank=int(good.sum()),schur_nullity_beyond_gauge=int(J.shape[1]-good.sum()),scaled_K_condition=float(ev[-1]/ev[keep][0]),schur_condition=float((s[0]/s[good][-1])**2),projected_momentum=float(np.linalg.norm(T.T@mom[free])),relative_projected_momentum=float(np.linalg.norm(T.T@mom[free])/max(np.linalg.norm(b),1e-30)),full_momentum=float(np.linalg.norm(mom[free])),projected_divergence=float(np.linalg.norm(J.T@mass)),net_flux=float(mass[::25].sum()),raw_boundary_flux=rawflux,imposed_boundary_flux=imposed_flux,boundary_correction_amplitude=float(amp))
            err=0.; norm=0.; strong=0.; pe=0.; vol=0.
            for e,vi,pi in blocks:
                x,w=quad(e,max(order+4,24));V,E,B,P=arrays(e,x)
                v=V@u[vi]; EL,DL=strain_l(x,k>=2)
                total=v+lift(x,k>=2)
                target=L(x)[:,:2] if k<2 else (np.einsum('ni,nj->nij',legvander((2*(x-lo[e])-1)[:,1],6)@(invj if axis[e] else f.inv),legvander((2*(x-lo[e])-1)[:,0],6)@f.inv).reshape(len(x),49)@uv[e].reshape(49,2))
                err+=np.sum(w*np.sum((total-target)**2,axis=1));norm+=np.sum(w*np.sum(target**2,axis=1))
                strong+=np.sum(w*(B@u[vi]+DL)**2);vol+=sum(w)
                if k==1:
                    # gauge-free manufactured pressure checked in separate pass below
                    pass
            rec.update(relative_velocity_error_or_N13_difference=float(np.sqrt(err/norm)),strong_divergence_rms=float(np.sqrt(strong/vol)),correction_mass_norm=float(np.sqrt(max(0,u@M@u))))
            # Surface evaluation independently from geometric factor; no hard zero.
            mu,w=leggauss(384);x=np.column_stack([mu,np.sqrt(1-mu*mu)])
            v=np.empty_like(x)
            for e,vi,pi in blocks:
                sel=np.all((x>=lo[e]-1e-10)&(x<=hi[e]+1e-10),axis=1)
                if sel.any():v[sel]=arrays(e,x[sel])[0]@u[vi]+lift(x[sel],k>=2)
            un=np.sum(v*x,axis=1);ut=np.sum(v*np.column_stack([-x[:,1],x[:,0]]),axis=1)
            jumps=[]
            for e,vi,pi in blocks:
                for ee,vii,pii in blocks:
                    if ee<=e:continue
                    for dim in (0,1):
                        if abs(hi[e,dim]-lo[ee,dim])<1e-9 or abs(hi[ee,dim]-lo[e,dim])<1e-9:
                            od=1-dim; l=max(lo[e,od],lo[ee,od]);h=min(hi[e,od],hi[ee,od])
                            if h-l<1e-9:continue
                            pp=np.zeros((64,2));pp[:,od]=np.linspace(l,h,66)[1:-1];pp[:,dim]=max(lo[e,dim],lo[ee,dim])
                            pp=pp[np.linalg.norm(pp,axis=1)>1+1e-9]
                            if len(pp):
                                jumps.extend(np.linalg.norm(arrays(e,pp)[0]@u[vi]-arrays(ee,pp)[0]@u[vii],axis=1))
            rec['internal_velocity_jump_max']=float(max(jumps,default=0))
            rec.update(normal_rms=float(np.sqrt(w@un**2/2)),tangent_rms=float(np.sqrt(w@ut**2/2)),normal_max=float(max(abs(un))),tangent_max=float(max(abs(ut))))
            if k==1:
                xx=[];ww=[];pp=[]
                for e,vi,pi in blocks:
                    x,w=quad(e,order+4);xx.extend(x);ww.extend(w);pp.extend(prod5(2*(x-lo[e])-1)@pr[pi])
                xx=np.array(xx);ww=np.array(ww);diff=np.array(pp)-xx[:,0]-xx[:,1]**2
                rec['pressure_error_rms']=float(np.sqrt(np.average((diff-np.average(diff,weights=ww))**2,weights=ww)))
            records.append(rec);print(json.dumps(rec),flush=True)
    args.out.mkdir(parents=True,exist_ok=False)
    import csv
    fields=sorted(set().union(*(r.keys() for r in records)))
    with (args.out/'metrics.csv').open('w') as ff:
        wr=csv.DictWriter(ff,fieldnames=fields);wr.writeheader();wr.writerows(records)
    (args.out/'audit.json').write_text(json.dumps(dict(elements=(patch+1).tolist(),nodes=N,orders=args.orders,rcond=args.rcond,schur_tol=args.schur_tol,scope="Independent mixed patch; no Nek time integration, no traction coupling to exterior; S02 unmodified N13 boundary; S03 diagnostic top-edge flux correction",pressure="Original analytical pressure lifting plus discontinuous Q4 correction, not native assembled PNPN-2 operator"),indent=2))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--case',type=Path,default=Path('NATIVE_EXTRACTION_FULL_RUNS/N13_NATIVE_V_NATIVE_P'))
    ap.add_argument('--out',type=Path,default=Path('ENRICHED_SEM_COUPLING'))
    ap.add_argument('--orders',type=int,nargs='+',default=[12,20,32])
    ap.add_argument('--rcond',type=float,default=1e-10)
    ap.add_argument('--schur-tol',type=float,default=1e-7)
    run(ap.parse_args())
