#!/usr/bin/env python3
"""Stage10Y: analytical enrichment + cut-interface mixed Nitsche prototype.
Local 8-element patch, independently assembled steady Stokes/NS equations.
No production changes; no BF data enter solves. Exact Lamb is evaluated as
a function, not interpolated into the velocity or pressure polynomial."""
import argparse, json
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag, eigh, null_space, solve, svdvals
from scipy.interpolate import BarycentricInterpolator
from threadpoolctl import threadpool_limits
import Stage10A as a
import NekPhysalis_stage9V_verify_32 as verify

A=a.A; k=a.NU/A; RI=1.10; Q=1.14
def norm(x): return float(np.linalg.norm(x))
def rel(x,y): return norm(x)/max(norm(y),1e-30)
def dump(path,x): Path(path).write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def assert_finite(x):
    if not np.isfinite(x).all(): raise ValueError("nonfinite data")
def split(e,radius,n):
    zl,zh=e['x'][[0,-1]];rl,rh=e['r'][[0,-1]]
    edges=[zl,zh]
    for rr in [0,rl,rh]:
        if rr<radius:
            t=np.sqrt(radius**2-rr**2)
            edges += [v for v in (-t,t) if zl+1e-13<v<zh-1e-13]
    edges=sorted(set(edges));zz=[];rr=[];ww=[]
    for l,h in zip(edges[:-1],edges[1:]):
        if h-l<1e-13: continue
        if abs((l+h)/2)<radius:
            th,wx=a.grid(n,np.arcsin(np.clip(l/radius,-1,1)),np.arcsin(np.clip(h/radius,-1,1)))
            z=radius*np.sin(th);wx*=radius*np.cos(th)
        else:z,wx=a.grid(n,l,h)
        lo=np.maximum(rl,np.sqrt(np.maximum(0,radius**2-z*z)))
        if np.max(lo)>=rh-1e-14 and np.min(lo)>=rh-1e-14:continue
        lo=np.minimum(lo,rh);r,w=a.grid(n)
        yy=lo[:,None]+(rh-lo)[:,None]*r
        zz.extend(np.repeat(z,n));rr.extend(yy.ravel())
        ww.extend((wx[:,None]*w*(rh-lo)[:,None]*yy).ravel())
    return tuple(np.asarray(x) for x in (zz,rr,ww))
def ring(radius,n):
    # exact split at crossings of horizontal/vertical integer element edges.
    edges=[-1.,0.,1.]
    if radius>1:
        t=np.sqrt(1-1/radius**2)
        edges+= [-1/radius,1/radius,-t,t]
    edges=sorted(set(edges));m,w=np.polynomial.legendre.leggauss(n)
    th=np.arccos(np.array(edges)[::-1]); t=np.concatenate([.5*(h+l)+.5*(h-l)*m for l,h in zip(th[:-1],th[1:])]); wt=np.concatenate([.5*(h-l)*w for l,h in zip(th[:-1],th[1:])]); return np.cos(t),wt*np.sin(t)*radius**2
def extension(K,xy,axis):
    # Algebraic residual extension only. Its fictitious-region energy is NOT
    # added to the physical equations. Physical integration excludes s<RI.
    inside=np.hypot(*xy.T)<RI-1e-12
    I=np.flatnonzero(inside&~axis);O=np.flatnonzero(~inside&~axis)
    E=np.zeros((len(xy),len(O)));E[O,np.arange(len(O))]=1
    B=K[np.ix_(I,I)];C=K[np.ix_(I,O)]
    E[I]=solve(B,-C,assume_a='pos')
    return E,O,rel((K@E)[I],C)
def pressure_prolong(P):
    z,y=a.sp.nodes(6);g=np.r_[0.,z[7:]]
    zz=np.r_[g-2,(g-1)[1:],g[1:],(g+1)[1:]]
    rr=np.r_[y,(g+1)[1:]];xy=np.c_[a.tensor(zz,rr)]
    Z=np.zeros((P.n,len(xy)));cnt=np.zeros(P.n)
    for el in P.els:
        i,j=el['i'],el['j'];iz=np.arange(i*6,i*6+7);ir=np.arange(j*6,j*6+7)
        ids=(iz[:,None]*len(rr)+ir[None,:]).ravel()
        vz,vr=P.xy[el['ids']].T
        bx=BarycentricInterpolator(zz[iz],np.eye(7),axis=0)(vz)
        br=BarycentricInterpolator(rr[ir],np.eye(7),axis=0)(vr)
        Z[np.ix_(el['ids'],ids)]+=np.einsum('qi,qj->qij',bx,br).reshape(81,49)
        cnt[el['ids']]+=1
    Z/=cnt[:,None];return Z,xy
def analytical(z,r):
    # coefficient scaling 100 merely equilibrates units
    return tuple(np.stack([a.exact(z,r,100*np.eye(10)[i])[j] for i in range(10)],axis=-1) for j in range(3))
def polynomial_correction(z,r):
    """Independent nonzero Stokes residual from streamfunction r^2 f(z^2+r^2).
    f has double roots on interface and extraction shell, so velocity
    residual vanishes on both. Pressure correction vanishes on extraction.
    The forcing is a continuum differential expression, never A_h*x."""
    from numpy.polynomial import Polynomial
    t=z*z+r*r
    f=1.e-5*Polynomial([-RI**2,1.])**2*Polynomial([-Q**2,1.])**2
    h=f(t);h1=f.deriv(1)(t);h2=f.deriv(2)(t);h3=f.deriv(3)(t)
    uz=2*h+2*r*r*h1;ur=-2*z*r*h1
    p=.001*(t-Q**2)*z
    lapz=20*h1+(8*t+28*r*r)*h2+8*r*r*t*h3
    lapr=-28*z*r*h2-8*z*r*t*h3
    force=np.c_[.001*(t-Q**2+2*z*z)-k*lapz,.002*z*r-k*lapr]
    return np.c_[uz,ur,p],force

class Model:
    def __init__(self,order):
        self.P=P=a.Patch();self.n=n=P.n
        self.parts=[]
        K=np.zeros((2*n,2*n));M=np.zeros((n,n));D=np.zeros((n,2*n))
        # analytic action on polynomial tests, independent continuous quadrature
        KL=np.zeros((2*n,10));DL=np.zeros((n,10));pmean=np.zeros(10)
        N=P.assemble('full',16)
        U,iu,eu=extension(N['K'],P.xy,np.zeros(n,bool))
        V,iv,ev=extension(N['K']+N['R'],P.xy,P.axis)
        self.E=block_diag(U,V);ind=np.r_[iu,n+iv]
        outer=np.r_[P.outer,P.outer][ind]
        self.R=self.E[:,~outer];self.Ro=self.E[:,outer];self.outerids=ind[outer]
        Z,px=pressure_prolong(P)
        PE,ip,ep=extension(Z.T@N['K']@Z,px,np.zeros(len(px),bool))
        PP=Z@PE
        self.ext_err=[eu,ev,ep]
        # interface operators
        mu,wt=ring(RI,max(48,order));r=np.sqrt(1-mu*mu)
        B,Zb,Rb=P.sample(np.eye(n),RI*mu,RI*r)
        zero=np.zeros_like(B);nx=-mu[:,None];ny=-r[:,None]
        T=np.block([[B,zero],[zero,B]])
        S=k*np.block([[2*nx*Zb+ny*Rb,ny*Zb],[nx*Rb,nx*Zb+2*ny*Rb]])
        # note second diagonal radial stress term uses derivative in r
        # above expression is nx*Zb+2*ny*Rb, correct.
        Ntrace=np.hstack((nx*B,ny*B))
        W=np.tile(wt,2)
        self.interface=(mu,r,wt,T,S,Ntrace)
        L,Lz,Lr=analytical(RI*mu,RI*r)
        LT=np.concatenate([L[:,0],L[:,1]])
        LS=k*np.concatenate([2*nx*Lz[:,0]+ny*(Lr[:,0]+Lz[:,1]),
                             nx*(Lr[:,0]+Lz[:,1])+2*ny*Lr[:,1]])
        LP=L[:,2]
        # residual momentum physical interface flux; pressure term included by D.
        for e in P.els:
            z,r,w=split(e,RI,order)
            B,Zb,Rb=P.basis(e,z,r);rat=B/r[:,None];rat[:,P.axis[e['ids']]]=0
            ids=e['ids'];v=np.r_[ids,n+ids];Wq=w[:,None]
            zz=2*Zb.T@(Wq*Zb)+Rb.T@(Wq*Rb)
            rr=Zb.T@(Wq*Zb)+2*Rb.T@(Wq*Rb)+2*rat.T@(Wq*rat)
            zr=Rb.T@(Wq*Zb)
            K[np.ix_(v,v)]+=k*np.block([[zz,zr],[zr.T,rr]])
            M[np.ix_(ids,ids)]+=B.T@(Wq*B)
            D[np.ix_(ids,v)]+=np.hstack((B.T@(Wq*Zb),B.T@(Wq*(Rb+rat))))
            L,Lz,Lr=analytical(z,r)
            sh=Lr[:,0]+Lz[:,1]
            KL[v]+=np.vstack((k*(2*Zb.T@(Wq*Lz[:,0])+Rb.T@(Wq*sh))-Zb.T@(Wq*L[:,2]),
                k*(Zb.T@(Wq*sh)+2*Rb.T@(Wq*Lr[:,1])+2*rat.T@(Wq*(L[:,1]/r[:,None])))-(Rb+rat).T@(Wq*L[:,2])))
            DL[ids]+=B.T@(Wq*(Lz[:,0]+Lr[:,1]+L[:,1]/r[:,None]))
            pmean+=w@L[:,2]
            self.parts.append((ids,B,Zb,Rb,rat,w,z,r,L,Lz,Lr))
        # Exact analytic lift: no mismatch term (u_total-u_L = residual).
        KL-=T.T@(W[:,None]*LS)
        KL+=Ntrace.T@(wt[:,None]*LP)
        # consistent Nitsche pressure coupling
        D-=B0(P,RI,mu).T@(wt[:,None]*Ntrace)
        # gauge for pressure correction
        mean=np.ones(n)@M;vol=mean.sum()
        self.pressure_mass=mean;self.vol=vol
        self.PP=PP@null_space((mean@PP)[None,:])
        self.lpmean=pmean/vol
        # use computed trace bound in reduced free velocity space
        R=self.R
        H=R.T@K@R
        J=(S@R).T@(W[:,None]*(S@R))
        lam=float(eigh(J,H,subset_by_index=[H.shape[0]-1,H.shape[0]-1],eigvals_only=True)[0])
        self.gamma=2.1*lam
        self.K=K-T.T@(W[:,None]*S)-S.T@(W[:,None]*T)+self.gamma*T.T@(W[:,None]*T)
        self.D=D;self.KL=KL;self.DL=DL
        # pressure constant cancels in velocity rows (gauge independent)
        self.gauge_action=norm(R.T@D.T@np.ones(n))
        self.analytic_weak_action=norm(R.T@KL);self.analytic_divergence_action=norm(DL);self.trace_bound=lam;self.coercivity=float(eigh(R.T@self.K@R,H,subset_by_index=[0,0],eigvals_only=True)[0])
        # exact extraction maps (on composite field)
        q,w=a.sp.split_rule(32).T;B=B0(P,Q,q);r=np.sqrt(1-q*q)
        from numpy.polynomial.legendre import Legendre
        X=np.zeros((10,3*n))
        for i in range(1,6):
            Lg=Legendre.basis(i);s=np.sqrt((2*i+1)/(4*np.pi));Y=s*Lg(q);dy=-s*r*Lg.deriv()(q)
            X[2*i-2:2*i]=solve(a.sp.extraction_matrix(i,Q),2*np.pi*np.vstack((np.r_[np.zeros(2*n),A*A/a.NU**2*((w*Y-np.sum(w*Y)*w/w.sum())@B)],np.r_[A/a.NU*((-w*dy*r)@B),A/a.NU*((w*dy*q)@B),np.zeros(n)])))
        self.X=X
        self.extract_replay=norm(np.column_stack([a.sp.raw_from_rule(q,w,*a.exact(Q*q,Q*r,100*np.eye(10)[j])[0].T) for j in range(10)])-100*np.eye(10))/100
        # analytical velocity at outer residual nodes
        z,r=P.xy.T;sel=P.outer
        LL=analytical(z[sel],r[sel])[0]
        LV=np.zeros((2*n,10));LV[:n][sel]=LL[:,0];LV[n:][sel]=LL[:,1]
        self.Lo=self.Ro@LV[self.outerids]
        self.Bv=R;self.Bp=self.PP
        self.Lmat=np.block([[R.T@self.K@R,-R.T@D.T@self.PP],[-self.PP.T@D@R,np.zeros((self.PP.shape[1],self.PP.shape[1]))]])
        # c-dependent outer compensation cancels at outer nodes.
        # lower equation uses -div; analytic lift mean is pressure gauge only.
        self.Cmat=np.vstack((R.T@(KL-self.K@self.Lo),self.PP.T@(-DL+D@self.Lo)))
        self.Cmat-=np.vstack((R.T@(-D.T@np.ones(n))[:,None]*self.lpmean[None,:],np.zeros((self.PP.shape[1],10))))
        self.Xres=np.c_[X[:,:2*n]@R,X[:,2*n:]@self.PP]
        self.Xlo=-X[:,:2*n]@self.Lo
        self.mat=np.block([[self.Lmat,self.Cmat],[self.Xres,self.Xlo]])
        # extraction equation is E(residual)=0; exact L(c) extracts c.
        # rank and Schur stability are measured, not assumed.
        d=np.sqrt(np.maximum(np.diag(R.T@self.K@R),1e-30))
        Pm=self.PP.T@M@self.PP
        # scaled pressure Schur generalized inf-sup, no pressure stabilization
        eig=eigh(self.PP.T@D@R@solve(R.T@self.K@R,R.T@D.T@self.PP,assume_a='pos'),Pm,eigvals_only=True)
        self.schur_min=float(eig[0]);self.schur_max=float(eig[-1])
    def setup(self,outer,cref=None,live=True):
        # outer is total velocity at P8 nodes; exact manufactured case uses
        # exact analytical boundary function plus residual compensation.
        # for manufactured, use reference analytical trace as known offset
        # so boundary is exact when c=cref. Actual uses nodal trace.
        n=self.n;R=self.R;PP=self.PP
        o=self.Ro@outer[self.outerids]
        b=-np.r_[R.T@self.K@o,-PP.T@self.D@o]
        if live:
            rhs=np.r_[b,-self.X[:,:2*n]@o];mat=self.mat.copy()
        else:
            rhs=b-self.Cmat@(cref/100);mat=self.Lmat.copy()
        return o,mat,rhs
    def state(self,x,o,cref,live):
        nv=self.R.shape[1];np_=self.PP.shape[1]
        c=x[nv+np_:]*100 if live else cref
        u=o+self.R@x[:nv]-self.Lo@(c/100)
        p=self.PP@x[nv:nv+np_]-np.ones(self.n)*(self.lpmean@(c/100))
        return u,p,c
    def nonlinear(self,u,p,c,cref=None,jac=False,live=True):
        # actual convection of the composite field, no frozen BDF/AB.
        n=self.n;f=np.zeros(2*n)
        J=np.zeros((2*n,2*n));JL=np.zeros((2*n,10))
        for ids,B,Zb,Rb,rat,w,z,r,L,Lz,Lr in self.parts:
            v=np.r_[ids,n+ids];uz,ur=u[ids],u[n+ids]
            C=c/100
            val=np.c_[B@uz,B@ur]+L[:,:2]@C
            dz=np.c_[Zb@uz,Zb@ur]+Lz[:,:2]@C;dr=np.c_[Rb@uz,Rb@ur]+Lr[:,:2]@C
            adv=val[:,0,None]*dz+val[:,1,None]*dr
            if cref is not None:
                v0=L[:,:2]@(cref/100);z0=Lz[:,:2]@(cref/100);r0=Lr[:,:2]@(cref/100)
                adv-=v0[:,0,None]*z0+v0[:,1,None]*r0
            f[v]+=np.concatenate([B.T@(w*adv[:,0]),B.T@(w*adv[:,1])])
            if jac:
                O=val[:,0,None]*Zb+val[:,1,None]*Rb
                blocks=[[O+dz[:,0,None]*B,dr[:,0,None]*B],[dz[:,1,None]*B,O+dr[:,1,None]*B]]
                J[np.ix_(v,v)]+=np.block([[B.T@(w[:,None]*blocks[i][j]) for j in range(2)] for i in range(2)])
                la=val[:,0,None,None]*Lz[:,:2]+val[:,1,None,None]*Lr[:,:2]+dz[:,:,None]*L[:,0,None,:]+dr[:,:,None]*L[:,1,None,:]
                JL[v]+=np.vstack([B.T@(w[:,None]*la[:,i]) for i in range(2)])
        res=np.r_[self.R.T@f,np.zeros(self.PP.shape[1]+(10 if live else 0))]
        if not jac:return res
        top=np.c_[self.R.T@J@self.R,np.zeros((self.R.shape[1],self.PP.shape[1]))]
        if live:top=np.c_[top,self.R.T@(JL-J@self.Lo)]
        return res,np.vstack((top,np.zeros((len(res)-top.shape[0],len(res)))))
    def solve_case(self,outer,cref,live,conv,maxit=20,poly=False):
        o,mat,rhs=self.setup(outer,cref,live)
        if poly:
            load=np.zeros(2*self.n)
            for ids,B,Zb,Rb,rat,w,z,r,L,Lz,Lr in self.parts:
                f=polynomial_correction(z,r)[1]
                load[np.r_[ids,self.n+ids]]+=np.r_[B.T@(w*f[:,0]),B.T@(w*f[:,1])]
            rhs[:self.R.shape[1]]+=self.R.T@load
        # row/column equilibration; report full singular spectrum endpoints.
        row=1/np.maximum(np.linalg.norm(mat,axis=1),1e-30)
        col=1/np.maximum(np.linalg.norm(row[:,None]*mat,axis=0),1e-30)
        scaled=row[:,None]*mat*col
        s=svdvals(scaled);rank=int((s>s[0]*1e-12).sum())
        if rank!=len(s):return None,dict(rank=rank,dimension=len(s),condition=float(s[0]/s[-1]),status='rank_failure')
        x=col*solve(scaled,row*rhs)
        trace=[]
        def residual(x,j=False):
            u,p,c=self.state(x,o,cref,live)
            if conv:
                if j:
                    f,J=self.nonlinear(u,p,c,cref,jac=True,live=live)
                    return mat@x-rhs+f,mat+J
                return mat@x-rhs+self.nonlinear(u,p,c,cref,live=live)
            return mat@x-rhs
        denom=max(norm(row*rhs),1.)
        for it in range(maxit if conv else 0):
            rr,j=residual(x,True);r0=norm(row*rr)/denom;trace.append(r0)
            if r0<1e-10:break
            dx=col*solve(row[:,None]*j*col,-row*rr)
            step=1.
            while step>=1/128:
                xt=x+step*dx
                if norm(row*residual(xt))<norm(row*rr):break
                step/=2
            if step<1/128:break
            x=xt
        u,p,c=self.state(x,o,cref,live)
        er=norm(row*residual(x))/denom
        return (u,p,c),dict(rank=rank,dimension=len(s),condition=float(s[0]/s[-1]),residual=er,nonlinear_history=trace,status='converged' if er<1e-9 else 'not_converged')
    def sample(self,state,z,r):
        u,p,c=state;n=self.n
        vv,dz,dr=self.P.sample(np.c_[u[:n],u[n:],p],z,r)
        L,Lz,Lr=a.exact(z,r,c)
        return vv+L,dz+Lz,dr+Lr
    def metrics(self,state,cref=None,poly=False):
        mu,w=ring(RI,64);r=np.sqrt(1-mu*mu)
        v,dz,dr=self.sample(state,RI*mu,RI*r);L,Lz,Lr=a.exact(RI*mu,RI*r,state[2])
        rms=lambda x:float(np.sqrt(np.sum(w*np.sum(x*x,axis=1))/w.sum()))
        # traction jump in analytical velocity matching interface, gauge align
        pp=v[:,2]-L[:,2];pp-=np.average(pp,weights=w)
        def tr(dz,dr,p):
            return np.c_[k*(2*mu*dz[:,0]+r*(dr[:,0]+dz[:,1]))-mu*p,k*(mu*(dr[:,0]+dz[:,1])+2*r*dr[:,1])-r*p]
        t=tr(dz-Lz,dr-Lr,pp)
        jump=rms(v[:,:2]-L[:,:2]); tjump=rms(t)
        ss=ww=ee=refnorm=0.;flux=0.;maxv=0.;ps=ps2=0.
        for ids,B,Zb,Rb,rat,wt,z,r,L,Lz,Lr in self.parts:
            u,p,c=state;n=self.n
            val=np.c_[B@u[ids],B@u[n+ids],B@p[ids]]+L@(c/100)
            zder=np.c_[Zb@u[ids],Zb@u[n+ids],Zb@p[ids]]+Lz@(c/100)
            rder=np.c_[Rb@u[ids],Rb@u[n+ids],Rb@p[ids]]+Lr@(c/100)
            dv=zder[:,0]+rder[:,1]+val[:,1]/r
            ss+=wt@(dv*dv);flux+=wt@dv;ww+=wt.sum();maxv=max(maxv,float(np.max(abs(val[:,:2]))))
            if cref is not None:
                ref=L@(cref/100)
                if poly:ref+=polynomial_correction(z,r)[0]
                ee+=wt@np.sum((val[:,:2]-ref[:,:2])**2,axis=1);refnorm+=wt@np.sum(ref[:,:2]**2,axis=1)
                dp=val[:,2]-ref[:,2];ps+=wt@dp;ps2+=wt@(dp*dp)
        q,wq=a.sp.split_rule(32).T;val=self.sample(state,Q*q,Q*np.sqrt(1-q*q))[0]
        cc=a.sp.raw_from_rule(q,wq,*val.T)
        out=dict(interface_velocity_RMS=jump,interface_traction_jump_gauge_free_RMS=tjump,physical_divergence_RMS_s_inv=float(np.sqrt(ss/ww)/A),integrated_divergence_dimensionless=float(flux),max_physical_velocity=maxv,extraction_relative=rel(cc-state[2],state[2]),coeff=state[2].tolist())
        if cref is not None:out.update(coefficient_error=rel(state[2]-cref,cref),outer_domain_velocity_relative=float(np.sqrt(ee/refnorm)),outer_domain_pressure_RMS_Pa=float(np.sqrt(max(0,ps2/ww-(ps/ww)**2))))
        return out
def B0(P,radius,q):
    return P.sample(np.eye(P.n),radius*q,radius*np.sqrt(1-q*q))[0]
def run(args):
    src,manifest,bf,com=verify.verify_base(args.base)
    P=a.Patch();n=P.n
    args.out.mkdir(parents=True,exist_ok=False)
    M=Model(args.order)
    out=dict(scope=__doc__,interface_radius=RI,extraction_radius=Q,quadrature=args.order,
             extension_stationarity=M.ext_err,trace_bound=M.trace_bound,penalty=M.gamma,coercivity_ratio=M.coercivity,pressure_gauge_action=M.gauge_action,analytic_weak_action=M.analytic_weak_action,analytic_divergence_action=M.analytic_divergence_action,schur_min=M.schur_min,schur_max=M.schur_max,extraction_basis_replay=M.extract_replay,cases={})
    c=com[20000].copy(); print('assembly',out,flush=True)
    f=a.sp.Field(src/'set0.f00002');base=f.affine_sample(P.xy)[:,:3]
    sel=P.outer;outer=np.zeros(2*n)
    # Exact outer data (all boundary nodal coordinates); no volume forcing for Stokes.
    c1=np.zeros(10);c1[:2]=c[:2]
    for name,ref,live,conv in [('Y0_HN1_STOKES_FIXED',c1,False,False),('Y1_HN5_STOKES_LIVE',c,True,False),('Y2_HN5_FORCED_NS_LIVE',c,True,True),('Y2B_NONZERO_STOKES_LIVE',c1,True,False),('Y3_ACTUAL_NS_LIVE',None,True,True)]:
        if args.case and name!=args.case:continue
        outer[:]=0
        vals=base[sel] if ref is None else a.exact(*P.xy[sel].T,ref)[0]
        poly=name=='Y2B_NONZERO_STOKES_LIVE'
        if poly:vals+=polynomial_correction(*P.xy[sel].T)[0]
        outer[:n][sel]=vals[:,0];outer[n:][sel]=vals[:,1]
        try:
            state,info=M.solve_case(outer,ref,live,conv,poly=poly)
            if state is not None:
                info.update(M.metrics(state,ref,poly=poly))
                t,wt=a.grid(80,0,2)
                z=np.r_[np.full(len(t),-2.),np.full(len(t),2.),2*t-2]
                r=np.r_[t,t,np.full(len(t),2.)]
                wout=np.r_[wt*t,wt*t,4*wt]
                actual_boundary=M.sample(state,z,r)[0][:,:2]
                target_boundary=P.sample(base,z,r)[0][:,:2] if ref is None else a.exact(z,r,ref)[0][:,:2]
                if poly:target_boundary+=polynomial_correction(z,r)[0][:,:2]
                info['outer_boundary_velocity_RMS']=float(np.sqrt(np.average(np.sum((actual_boundary-target_boundary)**2,axis=1),weights=wout)))
                info['outer_boundary_velocity_max']=float(np.max(np.linalg.norm(actual_boundary-target_boundary,axis=1)))
                info['wall_trace_kind']='analytic_inner_only_not_raw_SEM'
                info['raw_SEM_wall_defined']=False
                np.savez_compressed(args.out/(name+'.npz'),xy=P.xy,residual_u=state[0],residual_p=state[1],coeff=state[2])
                if ref is None:
                    # BF evaluation ONLY after solve, hybrid inner and outer are distinct.
                    with np.load(bf) as b:
                        mu,w,wall=b['mu'],b['w'],b['wall'];L,_,_=a.exact(mu,np.sqrt(1-mu*mu),state[2])
                        lw,_=a.sp.lamb_wall(mu,state[2],w/w.sum());rw,_=a.sp.wall_values(wall,mu,w/w.sum())
                        info['analytical_wall_BF_pressure_relative']=a.rms(lw[:,0]-rw[:,2],w)/a.rms(rw[:,2],w)
                        info['analytical_wall_BF_traction_relative']=float(np.sqrt(np.average((lw[:,1]-rw[:,3])**2+(lw[:,2]-rw[:,4])**2,weights=w)/np.average(rw[:,3]**2+rw[:,4]**2,weights=w)))
                        grid,data,valid=b['grid'],b['data'],b['valid'];g=grid[valid&(grid[:,3]==1)];d=data[valid&(grid[:,3]==1),:2]
                        inner=np.hypot(*g[:,:2].T)<RI
                        pred=np.zeros_like(d)
                        pred[inner]=a.exact(*g[inner,:2].T,state[2])[0][:,:2]
                        pred[~inner]=M.sample(state,*g[~inner,:2].T)[0][:,:2]
                        info['hybrid_near_wall_BF_relative']=float(np.sqrt(np.average(np.sum((pred-d)**2,axis=1),weights=g[:,2])/np.average(np.sum(d*d,axis=1),weights=g[:,2])))
            out['cases'][name]=info
        except Exception as e:
            import traceback
            out['cases'][name]={'status':'exception','error':str(e),'traceback':traceback.format_exc()}
        print(name,out['cases'][name],flush=True);dump(args.out/'report.json',out)
    out['production_ready']=False
    out['decision']='LOCAL_PROTOTYPE_ONLY_NO_MPI'
    dump(args.out/'report.json',out)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--base',type=Path,required=True);ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--threads',type=int,default=32);ap.add_argument('--order',type=int,default=32)
    ap.add_argument('--case',choices=['Y0_HN1_STOKES_FIXED','Y1_HN5_STOKES_LIVE','Y2_HN5_FORCED_NS_LIVE','Y2B_NONZERO_STOKES_LIVE','Y3_ACTUAL_NS_LIVE'])
    args=ap.parse_args()
    with threadpool_limits(limits=args.threads):run(args)
