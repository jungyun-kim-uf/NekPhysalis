#!/usr/bin/env python3
"""Stage 2C-6: independent BDF2/EXT2 mixed enriched SEM patch.
Same N13 mesh and localization as Stage 2C-5. Manufactured SEM-discrete forcing,
not an independent continuum MMS, not Nek5000 integration or coefficient feedback.
Pressure scale rho U^2; time scale a/U; viscosity nu/(a U).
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

    from scipy.linalg import cho_factor,cho_solve
    import csv
    order=args.order
    K=np.zeros((nv,nv)); M=K.copy(); D=np.zeros((npres,nv)); W=np.zeros((npres,npres))
    lm=np.zeros(nv); lk=lm.copy(); lp=lm.copy(); ld=np.zeros(npres); mean=ld.copy()
    blocks=[]; lnorm=0.
    for j,e in enumerate(patch):
        x,w=quad(e,order); V,E,B,P=arrays(e,x)
        vi=np.r_[ids[e],ids[e]+N]; pi=np.arange(j*25,(j+1)*25)
        vw=V*np.sqrt(w[:,None,None]); ew=E*np.sqrt(w[:,None,None])
        K[np.ix_(vi,vi)]+=2*ew.reshape(-1,98).T@ew.reshape(-1,98)
        M[np.ix_(vi,vi)]+=vw.reshape(-1,98).T@vw.reshape(-1,98)
        D[np.ix_(pi,vi)]+=P.T@(w[:,None]*B)
        W[np.ix_(pi,pi)]+=P.T@(w[:,None]*P); mean[pi]=P.T@w
        U=lift(x,True); EL,DL=strain_l(x,True)
        PL=L(x)[:,2]*(1-switch(np.linalg.norm(x,axis=1))[0])
        lm[vi]+=np.einsum('qci,qc,q->i',V,U,w)
        lk[vi]+=2*np.einsum('qci,qc,q->i',E,EL,w)
        lp[vi]+=B.T@(w*PL)
        ld[pi]+=P.T@(w*DL)
        lnorm+=np.sum(w[:,None]*U**2)
        B0,Z,R,_=basis(e,x)
        h=2e-5
        dz,dr=[(lift(x-2*d,True)-8*lift(x-d,True)+8*lift(x+d,True)-lift(x+2*d,True))/(12*h) for d in np.eye(2)*h]
        blocks.append((vi,B0,Z,R,w,U,dz,dr))
    A=K[np.ix_(free,free)]; scale=np.sqrt(np.diag(A)); As=A/scale[:,None]/scale[None,:]
    ev,Q=eigh(As); keep=ev>args.rcond*ev[-1]
    T=(Q[:,keep]/np.sqrt(ev[keep]))/scale[:,None]
    ps=np.sqrt(np.diag(W)); ew,Qw=eigh(W/ps[:,None]/ps[None,:]); kp=ew>args.rcond*ew[-1]
    J=(Qw[:,kp]/np.sqrt(ew[kp]))/ps[:,None]; J=J@null_space((mean@J)[None,:])
    Mf=T.T@M[np.ix_(free,free)]@T; Kf=T.T@A@T; G=J.T@D[:,free]@T
    U,s,Vh=svd(G,full_matrices=False)
    if s[-1]<=1e-7*s[0]: raise RuntimeError('Additional reduced pressure null modes')
    lm0=T.T@lm[free]; lk0=T.T@lk[free]; lp0=T.T@lp[free]
    d=-J.T@ld
    part=Vh.T@((U.T@d)/s)
    # smooth chosen SEM correction, projected into retained divergence null space
    z,r=coords.T
    seed=np.r_[.03*(1-z*z/4)*(1-r*r/4),.02*r*z*(1-z*z/4)*(1-r*r/4)]
    seed0=T.T@A@seed[free]
    seed0-=Vh.T@(Vh@seed0)
    seed0*=.05/np.sqrt(seed0@Mf@seed0)
    # Independent pressure test mode, represented in reduced pressure space.
    pp=np.zeros(npres)
    for j,e in enumerate(patch):
        pp[25*j]=lo[e,0]+.5; pp[25*j+1]=.5
    p0=J.T@W@pp
    def liftamp(t): return 1+.12*np.sin(3*t)
    def liftder(t): return .36*np.cos(3*t)
    def wave(t): return np.sin(4*t)+.2*np.cos(2*t)
    def waveder(t): return 4*np.cos(4*t)-.4*np.sin(2*t)
    def exact(t): return liftamp(t)*part+wave(t)*seed0
    def pressure(t): return .1*np.cos(2*t)*p0
    def convection(y,amp):
        v=np.zeros(nv); v[free]=T@y; out=np.zeros(nv)
        for vi,B,Z,R,w,U0,dz0,dr0 in blocks:
            vv=v[vi].reshape(2,49).T
            u=B@vv+amp*U0; dz=Z@vv+amp*dz0; dr=R@vv+amp*dr0
            adv=u[:,0,None]*dz+u[:,1,None]*dr
            out[vi]+=(B.T@(w[:,None]*adv)).T.ravel()
        return T.T@out[free]
    visc=nu/a
    # manufactured SEM-discrete forcing with analytic time derivative, exact
    # convection at time t (not BDF/EXT residual). Thus time convergence nontrivial.
    def forcing(t,nonlinear):
        y=exact(t); amp=liftamp(t)
        return (Mf@(liftder(t)*part+waveder(t)*seed0)+liftder(t)*lm0
                +visc*(Kf@y+amp*(lk0-lp0))-G.T@pressure(t)
                +(convection(y,amp) if nonlinear else 0))
    def massnorm(x): return float(np.sqrt(max(0,x@Mf@x)))
    def surf(y,amp):
        mu,w=leggauss(384); x=np.column_stack([mu,np.sqrt(1-mu*mu)])
        v=np.zeros(nv);v[free]=T@y; u=amp*lift(x,True)
        for e in patch:
            sel=np.all((x>=lo[e]-1e-10)&(x<=hi[e]+1e-10),axis=1)
            if sel.any():
                vi=np.r_[ids[e],ids[e]+N]
                u[sel]+=basis(e,x[sel])[0]@v[vi].reshape(2,49).T
        un=np.sum(u*x,axis=1);ut=np.sum(u*np.column_stack([-x[:,1],x[:,0]]),axis=1)
        return float(np.sqrt(w@un**2/2)),float(np.sqrt(w@ut**2/2))
    records=[]; history=[]
    for dt0 in args.dts:
        steps=round(args.end/dt0)
        if steps<2: raise ValueError("Require at least two timesteps")
        dt=args.end/steps
        H=1.5/dt*Mf+visc*Kf
        hf=cho_factor(H); X=cho_solve(hf,G.T); S=G@X; sf=cho_factor((S+S.T)/2)
        for name in ('T_STOKES','T_NS_EXT2','T_OMIT_LIFT_DT'):
            nonlinear=name=='T_NS_EXT2'
            old=exact(0); now=exact(dt)
            cn=convection(now,liftamp(dt)) if nonlinear else 0
            co=convection(old,liftamp(0)) if nonlinear else 0
            peak=0.; maxfull=0.; maxsurf=0.; maxsch=0.; maxmom=0.; maxun=0.; maxut=0.; maxpred=0.; maxflux=0.
            for n in range(2,steps+1):
                t=n*dt; amp=liftamp(t)
                rhs=forcing(t,nonlinear)+Mf@(2*now-.5*old)/dt-visc*amp*(lk0-lp0)
                if name!='T_OMIT_LIFT_DT':
                    rhs-=lm0*(1.5*amp-2*liftamp(t-dt)+.5*liftamp(t-2*dt))/dt
                if nonlinear: rhs-=2*cn-co
                pred=cho_solve(hf,rhs); target=amp*d
                pnew=cho_solve(sf,target-G@pred); new=pred+X@pnew
                # same H inverse for Schur and correction; exact block solve check at final step
                res=np.linalg.norm(G@new-target); mom=np.linalg.norm(H@new-G.T@pnew-rhs)
                full=np.zeros(nv);full[free]=T@new
                mass=D@full+amp*ld
                peak=max(peak,res);maxfull=max(maxfull,np.linalg.norm(mass));maxmom=max(maxmom,mom)
                un,ut=surf(new,amp);maxsurf=max(maxsurf,un,ut);maxun=max(maxun,un);maxut=max(maxut,ut)
                pu,pt=surf(pred,amp);maxpred=max(maxpred,pu,pt);maxflux=max(maxflux,abs(mass[::25].sum()))
                if nonlinear: co,cn=cn,convection(new,amp)
                old,now=now,new
                if n==steps:
                    block=np.block([[H,-G.T],[G,np.zeros((G.shape[0],G.shape[0]))]])
                    ref=np.linalg.solve(block,np.r_[rhs,target])
                    maxsch=np.linalg.norm(ref[:len(new)]-new)/max(np.linalg.norm(new),1e-30)
                history.append(dict(case=name,dt=dt,step=n,time=t,velocity_error=massnorm(new-exact(t)),weak_divergence=res,full_divergence=float(np.linalg.norm(mass)),net_flux=float(mass[::25].sum()),normal_rms=un,tangent_rms=ut))
            records.append(dict(case=name,dt=dt,physical_dt=dt*a,steps=steps,velocity_error=massnorm(now-exact(args.end)),pressure_error=float(np.linalg.norm(pnew-pressure(args.end))),max_projected_divergence=peak,max_full_divergence=maxfull,max_momentum=maxmom,max_surface_rms=maxsurf,max_normal_rms=maxun,max_tangent_rms=maxut,max_predictor_surface_rms=maxpred,max_net_flux=maxflux,schur_vs_block_relative=maxsch,helmholtz_condition=float(np.linalg.cond(H)),schur_condition=float(np.linalg.cond(S))))
            print(records[-1],flush=True)
    args.out.mkdir(parents=True,exist_ok=False)
    for name,rows in [('metrics',records),('history',history)]:
        with (args.out/(name+'.csv')).open('w') as f0:
            wr=csv.DictWriter(f0,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
    (args.out/'audit.json').write_text(json.dumps(dict(elements=(patch+1).tolist(),velocity_free=len(free),velocity_retained=int(keep.sum()),pressure_original=npres,pressure_retained_before_gauge=int(kp.sum()),pressure_after_gauge=J.shape[1],rcond=args.rcond,quadrature=order,viscosity_dimensionless=visc,scope='Independent local SEM-discrete manufactured time problem; exact first two states; zero correction at outer patch boundary; localized prescribed time-dependent Lamb amplitudes, no coefficient feedback, no exterior coupling, no Nek5000 integration; truncation retained and full divergence reported separately'),indent=2))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--case',type=Path,default=Path('NATIVE_EXTRACTION_FULL_RUNS/N13_NATIVE_V_NATIVE_P'))
    ap.add_argument('--out',type=Path,default=Path('ENRICHED_TEMPORAL_SOLVER'))
    ap.add_argument('--order',type=int,default=16)
    ap.add_argument('--rcond',type=float,default=1e-10)
    ap.add_argument('--dts',type=float,nargs='+',default=[.04,.02,.01])
    ap.add_argument('--end',type=float,default=.4)
    run(ap.parse_args())
