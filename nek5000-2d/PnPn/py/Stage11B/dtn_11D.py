#!/usr/bin/env python3
"""11D: local two-way nonlinear Dirichlet-to-Neumann SEM/spherical-annulus coupling.
Actual 9R boundary only. No BF in equations. Inner radial numerical solve
condensed into outer mixed SEM equation. Physical interface R=1.30a,
square patch extent 4a. Not a global Nek5000 transient implementation.
"""
import argparse,json
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve,splu
from scipy.linalg import solve
from scipy.interpolate import BarycentricInterpolator
from scipy.optimize import root
from threadpoolctl import threadpool_limits
import annulus_11C as rad
from annulus_11C import m,a,y,k,A,norm,rms
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
class Patch(a.Patch):
    def __init__(self,L):
        self.L=L
        zn,rn=a.sp.nodes(8);g=np.r_[0.,zn[9:]]
        self.z=np.r_[g-L,*[(g+i)[1:] for i in range(-L+1,L)]]
        self.r=np.r_[rn,*[(g+i)[1:] for i in range(1,L)]]
        self.xy=np.c_[a.tensor(self.z,self.r)];self.n=len(self.xy);self.nr=len(self.r)
        self.outer=np.isclose(abs(self.xy[:,0]),L)|np.isclose(self.xy[:,1],L)
        self.axis=np.isclose(self.xy[:,1],0);self.els=[]
        for j in range(L):
            for i in range(2*L):
                iz=np.arange(8*i,8*i+9);ir=np.arange(8*j,8*j+9)
                x,r=self.z[iz],self.r[ir];ids=(iz[:,None]*self.nr+ir[None,:]).ravel()
                self.els.append(dict(i=i,j=j,ids=ids,x=x,r=r,
                    X=BarycentricInterpolator(x,np.eye(9),axis=0),
                    R=BarycentricInterpolator(r,np.eye(9),axis=0)))
    def sample(self,vals,z,r):
        vals=np.asarray(vals);vector=vals.ndim==2
        if not vector:vals=vals[:,None]
        out=[np.zeros((len(z),vals.shape[1])) for _ in range(3)]
        i=np.clip(np.floor(z+self.L+1e-13).astype(int),0,2*self.L-1)
        j=np.clip(np.floor(r+1e-13).astype(int),0,self.L-1)
        for e in self.els:
            sel=(i==e['i'])&(j==e['j'])
            if sel.any():
                for d,b in zip(out,self.basis(e,z[sel],r[sel])):d[sel]=b@vals[e['ids']]
        return out if vector else [v[:,0] for v in out]
    def trace(self,z,r):
        i=np.clip(np.floor(z+self.L+1e-13).astype(int),0,2*self.L-1)
        j=np.clip(np.floor(r+1e-13).astype(int),0,self.L-1)
        rows=[];cols=[];vals=[[],[],[]]
        for e in self.els:
            q=np.flatnonzero((i==e['i'])&(j==e['j']))
            if len(q):
                rows.extend(np.repeat(q,81));cols.extend(np.tile(e['ids'],len(q)))
                for v,b in zip(vals,self.basis(e,z[q],r[q])):v.extend(b.ravel())
        return tuple(sp.csr_matrix((v,(rows,cols)),shape=(len(z),self.n)) for v in vals)
def coo(parts,shape):
    rr,cc,v=[],[],[]
    for i,j,x in parts:rr.extend(np.repeat(i,len(j)));cc.extend(np.tile(j,len(i)));v.extend(x.ravel())
    return sp.coo_matrix((v,(rr,cc)),shape=shape).tocsr()
def extension(K,xy,R,axis):
    inside=np.hypot(*xy.T)<R-1e-12
    I=np.flatnonzero(inside&~axis);O=np.flatnonzero(~inside&~axis)
    # Full-element stiffness is used solely to extend residual polynomial;
    # no interior energy is included in the physical momentum equation.
    C=K[I][:,O].tocsc()
    ids=np.flatnonzero(np.asarray(C.getnnz(axis=0)).ravel())
    ext=-splu(K[I][:,I].tocsc()).solve(C[:,ids].toarray())
    E=sp.coo_matrix((np.r_[np.ones(len(O)),ext.ravel()],
      (np.r_[O,np.repeat(I,len(ids))],np.r_[np.arange(len(O)),np.tile(ids,len(I))])),shape=(len(xy),len(O))).tocsr()
    E.eliminate_zeros()
    err=norm((K[I]@E).data)/max(norm(C.data),1e-30)
    return E,O,err
def pressure(P):
    zn,rn=a.sp.nodes(6);g=np.r_[0.,zn[7:]];L=P.L
    z=np.r_[g-L,*[(g+i)[1:] for i in range(-L+1,L)]]
    r=np.r_[rn,*[(g+i)[1:] for i in range(1,L)]]
    xy=np.c_[a.tensor(z,r)];parts=[];cnt=np.zeros(P.n)
    for e in P.els:
        i,j=e['i'],e['j'];iz=np.arange(6*i,6*i+7);ir=np.arange(6*j,6*j+7)
        ids=(iz[:,None]*len(r)+ir[None,:]).ravel();zz,rr=P.xy[e['ids']].T
        bx=BarycentricInterpolator(z[iz],np.eye(7),axis=0)(zz)
        br=BarycentricInterpolator(r[ir],np.eye(7),axis=0)(rr)
        B=np.einsum('qi,qj->qij',bx,br).reshape(81,49)
        parts.append((e['ids'],ids,B));cnt[e['ids']]+=1
    return sp.diags(1/cnt)@coo(parts,(P.n,len(xy))),xy
def flux(P,v):
    L=P.L;f=0.
    for j in range(L):
        r,w=a.grid(24,j,j+1)
        f+=w@(r*(P.sample(v,np.full_like(r,L),r)[0][:,0]-P.sample(v,np.full_like(r,-L),r)[0][:,0]))
    for i in range(-L,L):
        z,w=a.grid(24,i,i+1)
        f+=L*(w@P.sample(v,z,np.full_like(z,L))[0][:,1])
    return float(f)
def compatible(P,v):
    g=np.zeros_like(v);z,r=P.xy.T;ix=np.isclose(abs(z),P.L)
    g[ix,0]=np.sign(z[ix])*(1-(r[ix]/P.L)**2)**2
    before=flux(P,v);c=before/flux(P,g);out=v-c*g
    return out,dict(before=before,after=flux(P,out),max_change=float(np.max(abs(c*g))))
class Model:
    def __init__(self,L,R,N,nr,quad,high=False):
        self.P=P=Patch(L);self.Ri=R;self.N=N;self.inner=rad.Annulus(R,N,nr)
        n=P.n;ks=[];rs=[]
        for e in P.els:
            zz,rr,w=P.quad(e,'full',12);B,Z,D=P.basis(e,zz,rr)
            i=e['ids'];W=w[:,None];rat=B/rr[:,None];rat[:,P.axis[i]]=0
            ks.append((i,i,Z.T@(W*Z)+D.T@(W*D)))
            rs.append((i,i,rat.T@(W*rat)))
        K=coo(ks,(n,n));KR=K+coo(rs,(n,n))
        Eu,iu,eu=extension(K,P.xy,R,np.zeros(n,bool));Ev,iv,ev=extension(KR,P.xy,R,P.axis)
        E=sp.block_diag((Eu,Ev),format='csr');ids=np.r_[iu,n+iv]
        outer=np.r_[P.outer,P.outer][ids]
        self.E=E;self.activeids=ids;self.R=E[:,~outer];self.Ro=E[:,outer];self.outerids=ids[outer]
        self.freeids=ids[~outer];self.nv=self.R.shape[1]
        Zp,px=pressure(P);Ep,ip,ep=extension(Zp.T@K@Zp,px,R,np.zeros(len(px),bool))
        PP=Zp@Ep;self.PPfull=PP;self.pxy=px[ip]
        # One pressure value is fixed ONLY as global gauge, no internal pins.
        gauge=np.argmax(np.hypot(*px[ip].T));self.PP=PP[:,np.arange(PP.shape[1])!=gauge].tocsr()
        self.np=self.PP.shape[1];self.gauge_node=px[ip[gauge]]
        self.ext_err=[eu,ev,ep]
        parts=[];st=[];dd=[];self.volume=0.
        for e in P.els:
            zz,rr,w=y.split(e,R,quad)
            if len(zz)==0:continue
            B,Z,D=P.basis(e,zz,rr);i=e['ids'];v=np.r_[i,n+i];rat=B/rr[:,None];rat[:,P.axis[i]]=0
            W=w[:,None]
            az=2*Z.T@(W*Z)+D.T@(W*D);ar=Z.T@(W*Z)+2*D.T@(W*D)+2*rat.T@(W*rat)
            cr=D.T@(W*Z)
            st.append((v,v,k*np.block([[az,cr],[cr.T,ar]])))
            dd.append((i,v,np.hstack((B.T@(W*Z),B.T@(W*(D+rat))))))
            parts.append((i,v,B,Z,D,rat,w,zz,rr));self.volume+=w.sum()
        self.parts=parts;self.K=coo(st,(2*n,2*n));self.D=coo(dd,(n,2*n))
        self.H=(self.R.T@self.K@self.R).tocsr()
        self.Div=(self.PP.T@self.D@self.R).tocsr()
        mu,w=rad.shell_rule(R,48);h=np.sqrt(1-mu*mu)
        B,Z,D=P.trace(R*mu,R*h)
        T=sp.block_diag((B,B),format='csr')
        Y,Yt,_=m.harmonics(mu,N);Y=np.c_[np.full(len(mu),1/np.sqrt(4*np.pi)),Y]
        Lm=self.inner.L;Bmod=np.block([[mu[:,None]*Y,-h[:,None]*Yt/np.sqrt(Lm)],
            [h[:,None]*Y,mu[:,None]*Yt/np.sqrt(Lm)]])
        W=np.tile(w*R*R,2)
        self.gram=Bmod.T@(W[:,None]*Bmod)
        self.Bm=np.asarray((T.T@(W[:,None]*Bmod)).T)
        self.G=solve(self.gram,self.Bm);self.Gr=np.asarray((self.R.T@self.G.T).T)
        self.Br=np.asarray((self.R.T@self.Bm.T).T)
        self.mu,self.w,self.Bmod,self.T=mu,w,Bmod,T
        self.high=high;self.gamma=None;self.highdata=None
        if high:
            # Symmetric Nitsche on unresolved trace modes only, low modes
            # retain physical DtN traction. Outer normal is -e_s.
            nx=sp.diags(-mu);ny=sp.diags(-h)
            S=k*sp.bmat([[2*nx@Z+ny@D,ny@Z],[nx@D,nx@Z+2*ny@D]],format='csr')
            ix=np.unique(np.r_[T.indices,S.indices]);Tr=T[:,ix].toarray()
            Sr=S[:,ix].toarray();Gsmall=self.G[:,ix]
            Tp=Tr-Bmod@Gsmall
            Sp=Sr-Bmod@solve(self.gram,Bmod.T@(W[:,None]*Sr))
            # Computed trace bound relative to the physical reduced stiffness.
            F=(self.R[ix].T@Sp.T).T*np.sqrt(W)[:,None]
            Kfac=splu(self.H.tocsc())
            tmp=F@Kfac.solve(F.T)
            lam=float(np.linalg.eigvalsh((tmp+tmp.T)/2)[-1])
            self.gamma=2.1*lam;self.highdata=(ix,Tp,Sp,W,B)
            cor=-Tp.T@(W[:,None]*Sp)-Sp.T@(W[:,None]*Tp)+self.gamma*Tp.T@(W[:,None]*Tp)
            self.K=self.K+coo([(ix,ix,cor)],self.K.shape)
            Np=-mu[:,None]*Tp[:len(mu)]-h[:,None]*Tp[len(mu):]
            pi=np.unique(B.indices)
            dc=B[:,pi].T@((w*R*R)[:,None]*Np)
            self.D=self.D-coo([(pi,ix,dc)],self.D.shape)
            self.H=(self.R.T@self.K@self.R).tocsr()
            self.Div=(self.PP.T@self.D@self.R).tocsr()
        self.traction_stokes=np.column_stack([self.traction(*self.inner.linear(*self.unpack(g),np.zeros((nr,2*N+1)))) for g in np.eye(2*N)])
        self.stokes_dtn_symmetry=norm(self.traction_stokes-self.traction_stokes.T)/norm(self.traction_stokes)
        self.stokes_dtn_min_eigen=float(np.linalg.eigvalsh((self.traction_stokes+self.traction_stokes.T)/2)[0])
        if self.stokes_dtn_min_eigen<=0 or self.stokes_dtn_symmetry>1e-7:raise RuntimeError('DtN energy/sign check failed')
        self.set_enrichment(None)
    def cutoff(self,zz,rr):
        x=np.hypot(zz,rr);lo=np.sqrt(5.)+1e-3;hi=min(self.P.L-.2,lo+1.1)
        if hi<=lo:raise ValueError('patch too small for shifted enrichment')
        t=np.clip((x-lo)/(hi-lo),0,1)
        w=1-10*t**3+15*t**4-6*t**5
        dw=(-30*t*t+60*t**3-30*t**4)/(hi-lo)
        return w,dw*zz/x,dw*rr/x
    def enrich_at(self,zz,rr,poly=None):
        if self.ec is None:return (np.zeros((len(zz),3)),)*3
        if poly is None:poly=self.P.sample(self.interp,zz,rr)
        w,dz,dr=self.cutoff(zz,rr);L,Lz,Lr=a.exact(zz,rr,self.ec)
        d=L-poly[0]
        return w[:,None]*d,w[:,None]*(Lz-poly[1])+dz[:,None]*d,w[:,None]*(Lr-poly[2])+dr[:,None]*d
    def set_enrichment(self,c):
        self.ec=None if c is None else np.asarray(c).copy()
        P=self.P;n=P.n
        self.lm=np.zeros(self.nv);self.ld=np.zeros(self.np);self.lg=np.zeros(2*self.N+1)
        self.liftparts=[]
        if c is None:
            self.liftparts=[(np.zeros((len(w),3)),)*3 for i,v,B,Z,D,rat,w,*_ in self.parts]
            return
        i=self.activeids;ids=i%n;comp=i//n
        vv=a.exact(*P.xy[ids].T,c)[0][np.arange(len(ids)),comp]
        uv=self.E@vv;pp=self.PPfull@a.exact(*self.pxy.T,c)[0][:,2]
        self.interp=np.c_[uv[:n],uv[n:],pp]
        lm=np.zeros(2*n);ld=np.zeros(n)
        for i,v,B,Z,D,rat,w,zz,rr in self.parts:
            poly=tuple(B0@self.interp[i] for B0 in (B,Z,D))
            val,zder,rder=self.enrich_at(zz,rr,poly)
            sh=rder[:,0]+zder[:,1]
            lm[v]+=np.r_[k*(2*Z.T@(w*zder[:,0])+D.T@(w*sh))-Z.T@(w*val[:,2]),
                k*(Z.T@(w*sh)+2*D.T@(w*rder[:,1])+2*rat.T@(w*val[:,1]/rr))-(D+rat).T@(w*val[:,2])]
            ld[i]+=B.T@(w*(zder[:,0]+rder[:,1]+val[:,1]/rr))
            self.liftparts.append((val,zder,rder))
        mu,w=self.mu,self.w;h=np.sqrt(1-mu*mu)
        val,dz,dr=self.enrich_at(self.Ri*mu,self.Ri*h)
        vl=np.r_[val[:,0],val[:,1]];wt=np.tile(w*self.Ri**2,2)
        self.lg=solve(self.gram,self.Bmod.T@(wt*vl))
        if self.highdata is not None:
            # highdata quadrature is exactly the same as self.mu,self.w.
            ix,Tp,Sp,W,B=self.highdata
            vp=vl-self.Bmod@self.lg
            tl=m.traction(val,dz,dr,mu,h)
            tp=tl-self.Bmod@solve(self.gram,self.Bmod.T@(wt*tl))
            lm[ix]+=-Tp.T@(W*tp)-Sp.T@(W*vp)+self.gamma*Tp.T@(W*vp)
            ld-=B.T@(w*self.Ri**2*(-mu*vp[:len(mu)]-h*vp[len(mu):]))
        self.lm=self.R.T@lm;self.ld=self.PP.T@ld
    def sample_total(self,u,p,zz,rr):
        n=self.P.n
        v=self.P.sample(np.c_[u[:n],u[n:],p],zz,rr)
        l=self.enrich_at(zz,rr)
        return tuple(a+b for a,b in zip(v,l))
    def wall_coeff(self,s):
        N=self.N;c=np.zeros(10);mu,w=np.polynomial.legendre.leggauss(96)
        from audit_11A import modal
        for i in range(5):
            mat=[]
            for j in range(2):
                q=np.zeros(10);q[2*i+j]=100
                mat.append(modal(lambda z,r:a.exact(z,r,q),1,5,64)[:20].reshape(5,4)[i,2:])
            c[2*i:2*i+2]=100*np.linalg.solve(np.column_stack(mat),s[0,i,2:])
        return c
    def unpack(self,g):
        return g[:self.N],g[self.N:]/np.sqrt(self.inner.L)
    def traction(self,s,p0):
        U,V,W,P=s[-1].T;R=self.Ri;L=self.inner.L
        return k*np.r_[2*(L*V-2*U)/R-P,np.sqrt(L)*(W+(U-V)/R)]
    def inner_solve(self,g,f=None,conv=True):
        Ub,Vb=self.unpack(g);I=self.inner
        if not conv:
            f=np.zeros((I.nr,2*self.N+1));s,p0=I.linear(Ub,Vb,f)
        elif f is None:
            s,p0,f,h,_,eta=I.solve_homotopy(Ub,Vb)
            if eta<1 or h[-1]>1e-8:raise RuntimeError('inner homotopy failed')
        else:
            def residual(v):
                ff=v.reshape(f.shape);s,p0=I.linear(Ub,Vb,ff)
                return (ff-I.source(s,p0)).ravel()
            opt=root(residual,f.ravel(),method='krylov',options={'fatol':1e-9,'maxiter':50})
            ff=opt.x.reshape(f.shape);rr=norm(residual(opt.x))/max(norm(ff),1e-30)
            if not np.isfinite(rr) or rr>1e-8:raise RuntimeError(f'inner source failed {rr}')
            f=ff;s,p0=I.linear(Ub,Vb,f)
        return self.traction(s,p0),s,p0,f
    def convection(self,u,jac=False):
        out=np.zeros(2*self.P.n);p=[]
        for (i,v,B,Z,R,rat,w,*_), (lv,lz,lr) in zip(self.parts,self.liftparts):
            uv=u[v].reshape(2,-1).T
            val=B@uv+lv[:,:2];dz=Z@uv+lz[:,:2];dr=R@uv+lr[:,:2];adv=val[:,0,None]*dz+val[:,1,None]*dr
            out[v]+=np.r_[B.T@(w*adv[:,0]),B.T@(w*adv[:,1])]
            if jac:
                C=val[:,0,None]*Z+val[:,1,None]*R
                blocks=[[C+dz[:,0,None]*B,dr[:,0,None]*B],[dz[:,1,None]*B,C+dr[:,1,None]*B]]
                p.append((v,v,np.block([[B.T@(w[:,None]*blocks[i][j]) for j in range(2)] for i in range(2)])))
        f=self.R.T@out
        return (f,(self.R.T@coo(p,(len(u),len(u)))@self.R).tocsr()) if jac else f
    def dtn_jac(self,g,t,f,conv):
        if not conv:return self.traction_stokes
        eps=1e-5*max(1.,norm(g));cols=[]
        for j in range(len(g)):
            gg=g.copy();gg[j]+=eps
            tt,*_=self.inner_solve(gg,f,True);cols.append((tt-t)/eps)
        return np.column_stack(cols)
    def matrix(self,J,T):
        # extra trace modal unknowns preserve sparse low-rank coupling.
        nv,np_=self.nv,self.np;ng=2*self.N
        return sp.bmat([[self.H+J,-self.Div.T,sp.csr_matrix(self.Br[1:].T@T),sp.csr_matrix(self.Br[0,:,None])],
         [-self.Div,None,sp.csr_matrix((np_,ng)),sp.csr_matrix((np_,1))],
         [-sp.csr_matrix(self.Gr[1:]),sp.csr_matrix((ng,np_)),sp.eye(ng),sp.csr_matrix((ng,1))],
         [sp.csr_matrix(self.Br[0,None,:]),sp.csr_matrix((1,np_)),sp.csr_matrix((1,ng)),sp.csr_matrix((1,1))]],format='csc')
    def run(self,bc,conv,seed=None,maxit=12):
        n=self.P.n;nv,np_=self.nv,self.np
        u0=self.Ro@bc[self.outerids]
        Ku=self.R.T@(self.K@u0)+self.lm;Du=self.PP.T@(self.D@u0)+self.ld;g0=self.G@u0+self.lg
        # initialize Stokes coupled solve or actual prior boundary field.
        if seed is None:
            J=sp.csr_matrix(self.H.shape)
            mat=self.matrix(J,self.traction_stokes)
            rhs=np.r_[-Ku,Du,g0[1:],-(self.Bm@u0+self.gram@self.lg)[0]]
            xx=spsolve(mat,rhs)
            x=xx[:nv];p=xx[nv:nv+np_];l=xx[-1];f=None
        else:
            x=seed[self.freeids].copy();p=np.zeros(np_);l=0.;f=None
        hist=[]
        def eval(x,p,l,f,jac=False):
            u=u0+self.R@x;g=(self.G@u+self.lg)[1:]
            t,s,p0,f=self.inner_solve(g,f,conv)
            rm=self.R.T@(self.K@u)+self.lm-self.Div.T@p+self.Br[1:].T@t+self.Br[0]*l
            if conv:rm+=self.convection(u)
            rd=-(self.PP.T@(self.D@u)+self.ld);rf=(self.Bm@u+self.gram@self.lg)[0]
            r=np.r_[rm,rd,rf]
            return r,(u,g,t,s,p0,f)
        for it in range(maxit):
            rr,state=eval(x,p,l,f);u,g,t,s,p0,f=state
            er=norm(rr);hist.append(er);print('coupled iteration',it,er,flush=True)
            if er<1e-10:break
            J=self.convection(u,True)[1] if conv else sp.csr_matrix(self.H.shape)
            T=self.dtn_jac(g,t,f,conv);mat=self.matrix(J,T)
            dx=spsolve(mat,-np.r_[rr[:-1],np.zeros(2*self.N),rr[-1]])
            if not np.isfinite(dx).all():raise RuntimeError('outer linear solve failed')
            step=1
            while step>=1/128:
                xt=x+step*dx[:nv];pt=p+step*dx[nv:nv+np_];lt=l+step*dx[-1]
                try:
                    rtry,st=eval(xt,pt,lt,f)
                    if norm(rtry)<er:break
                except RuntimeError:pass
                step/=2
            if step<1/128:break
            x,p,l,f=xt,pt,lt,st[-1]
        rr,state=eval(x,p,l,f)
        u,g,t,s,p0,f=state
        # Mean inner pressure is set by the interface mean traction multiplier.
        p0=p0+(-l/(np.sqrt(4*np.pi)*k)-p0[-1])
        pr=self.PP@p
        return (u,pr,s,p0,f,l),dict(residual=norm(rr),history=hist,converged=norm(rr)<1e-8)
    def outer_extraction(self,state):
        # Direct outer SEM extraction at the actual artificial interface R;
        # q=1.14 is INSIDE the modal annulus and not an outer SEM sample.
        from scipy.integrate import solve_ivp
        from scipy.interpolate import BarycentricInterpolator
        from numpy.polynomial.legendre import Legendre
        u,p,s,p0,f,l=state;N=self.N;R=self.Ri
        ff=np.c_[f[:,:5],f[:,N:N+5],f[:,-1]]
        interp=BarycentricInterpolator(self.inner.r,ff,axis=0)
        L=np.arange(1,6)*np.arange(2,7)
        def rhs(x,v):
            U,V,W,P=v[:20].reshape(5,4).T;g=interp(x)
            return np.r_[np.stack(((L*V-2*U)/x,W,g[5:10]+P/x-2*W/x+(L*V-2*U)/x**2,
                    L*(W/x+(V-U)/x**2)-g[:5]),axis=1).ravel(),-g[-1]]
        sol=solve_ivp(rhs,(1,R),np.zeros(21),rtol=1e-11,atol=1e-13,max_step=.005)
        if not sol.success:raise RuntimeError(sol.message)
        mu,w=rad.shell_rule(R,64);h=np.sqrt(1-mu*mu)
        Y,D,_=m.harmonics(mu,5);U,V,W,P=sol.y[:20,-1].reshape(5,4).T
        ur=Y@U;ut=D@V
        part=np.c_[mu*ur-h*ut,h*ur+mu*ut,k*(Y@P+sol.y[-1,-1])]
        def raw(v):
            p=v[:,2]-np.average(v[:,2],weights=w);ut=-h*v[:,0]+mu*v[:,1]
            return np.concatenate([np.linalg.solve(a.sp.extraction_matrix(n,R),
                 2*np.pi*np.array([A*A/a.NU**2*((w*Y[:,n-1])@p),A/a.NU*((w*D[:,n-1])@ut)]))
                for n in range(1,6)])
        cc=raw(self.sample_total(u,p,R*mu,R*h)[0]-part)
        ic=raw(self.inner.values(s,p0,R*mu,R*h)[0]-part)
        dc=self.wall_coeff(s)
        return {'outer_SEM_scalar_product_radius':R,
             'outer_SEM_scalar_product_vs_inner_wall_relative':norm(cc-dc)/norm(dc),
             'inner_continuation_scalar_product_vs_inner_wall_relative':norm(ic-dc)/norm(dc),
             'actual_outer_SEM_coeff':cc.tolist(),'inner_wall_coeff_HN5':dc.tolist(),
             'not_enforced_as_closure':True}
    def metrics(self,state):
        u,p,s,p0,f,l=state;n=self.P.n;P=self.P;R=self.Ri
        vals=np.c_[u[:n],u[n:],p];mu,w=rad.shell_rule(R,64);h=np.sqrt(1-mu*mu)
        ov,oz,orr=self.sample_total(u,p,R*mu,R*h);iv,iz,irr=self.inner.values(s,p0,R*mu,R*h)
        tr=m.traction(ov-iv,oz-iz,orr-irr,mu,h)
        ss=0.
        for (i,v,B,Z,D,rat,wq,zz,rr),(lv,lz,lr) in zip(self.parts,self.liftparts):
            dv=Z@u[i]+(D+rat)@u[n+i]+lz[:,0]+lr[:,1]+lv[:,1]/rr
            ss+=wq@(dv*dv)
        return dict(interface_velocity_RMS=rms(ov[:,:2]-iv[:,:2],w),
            interface_pressure_RMS_Pa=rms(ov[:,2]-iv[:,2],w),
            interface_traction_RMS_Pa=rms(np.c_[tr[:len(mu)],tr[len(mu):]],w),
            interface_flux=float(w@(mu*ov[:,0]+h*ov[:,1])*R*R),
            outer_divergence_RMS_s_inv=float(np.sqrt(ss/self.volume)/A),
            inner_source_relative=norm(f-self.inner.source(s,p0))/max(norm(f),1e-30))
def main(args):
    src,_,bf,com=y.verify.verify_base(args.base);args.out.mkdir(parents=True,exist_ok=False)
    M=Model(args.extent,args.radius,args.modes,args.nr,args.quad,args.high);P=M.P;c=com[20000]
    out=dict(scope=__doc__,outer_nodes=P.n,free_velocity=M.nv,pressure_unknowns=M.np,
        extension_stationarity=M.ext_err,high_mode_Nitsche=M.high,high_mode_gamma=M.gamma,stokes_DtN_symmetry=M.stokes_dtn_symmetry,
        stokes_DtN_min_eigen=M.stokes_dtn_min_eigen,cases={})
    # independent exact Stokes case: both subdomains solve; no analytical enrichment in outer.
    if not args.skip_test:
        ct=c.copy()
        if args.classical_test:ct[:]=0;ct[1]=A/a.NU*np.sqrt(4*np.pi/3)
        if args.enriched:M.set_enrichment(ct)
        vv=np.zeros((P.n,3));vv[P.outer]=a.exact(*P.xy[P.outer].T,ct)[0]
        b=np.r_[vv[:,0],vv[:,1]];s,info=M.run(b,False)
        u,p,ss,p0,f,l=s
        mu,w=np.polynomial.legendre.leggauss(128);h=np.sqrt(1-mu*mu)
        # compare wall pressure/shear on actual radial solution vs Lamb exact.
        va,dz,dr=M.inner.values(ss,p0,mu,h)
        ve,ez,er=a.exact(mu,h,ct)
        dp=va[:,2]-ve[:,2];dp-=np.average(dp,weights=w)
        info.update(M.metrics(s),wall_pressure_RMS_vs_Lamb=rms(dp,w),
            wall_velocity_RMS=rms(va[:,:2],w),wall_derivative_RMS_vs_Lamb=rms((dz-ez)[:,:2],w))
        info.pop('inner_source_relative',None);out['cases']['stokes']=info;dump(args.out/'report.json',out);print('stokes',info,flush=True)
    raw=a.sp.Field(src/'set0.f00002').affine_sample(P.xy)[:,:3]
    bc,fl=compatible(P,raw);out['flux']=fl
    b=np.r_[bc[:,0],bc[:,1]];seed=np.r_[raw[:,0],raw[:,1]]
    if args.enriched:
        if args.lift_seed:
            with np.load(args.lift_seed) as q:cc=M.wall_coeff(q['state'])
        else:cc=c.copy()
        M.set_enrichment(cc)
    s,info=M.run(b,True,seed,maxit=args.iters)
    if args.enriched:
        hist=[]
        for jj in range(args.lift_updates+1):
            new=M.wall_coeff(s[2]);err=norm(new-M.ec)/max(norm(new),1e-30)
            hist.append({'update':jj,'relative':err,'coeff':M.ec.tolist(),'inner':new.tolist(),'equation':info['residual']})
            print('enrichment update',jj,err,flush=True)
            if err<1e-6 or jj==args.lift_updates or not info['converged']:break
            M.set_enrichment(.5*(M.ec+new))
            s,info=M.run(b,True,s[0],maxit=args.iters)
        info['enrichment_history']=hist
    info.update(M.metrics(s))
    u,p,ss,p0,f,l=s
    if info['converged']:
        info.update(rad.metrics(M.inner,ss,p0,f,bf,c));info.update(M.outer_extraction(s))
        # Compare hybrid velocity at all BF points within actual patch, never use BF to solve.
        with np.load(bf) as d:
            g,ref,ok=d['grid'],d['data'],d['valid']
            mask=ok&(abs(g[:,0])<=P.L)&(g[:,1]<=P.L)
            gg=g[mask];rr=ref[mask];inside=np.hypot(*gg[:,:2].T)<=M.Ri
            pred=np.zeros((len(gg),2))
            pred[inside]=M.inner.values(ss,p0,*gg[inside,:2].T)[0][:,:2]
            pred[~inside]=M.sample_total(u,p,*gg[~inside,:2].T)[0][:,:2]
            for name,sel in [('patch_exterior',gg[:,3]>=3),('patch_near_wall',gg[:,3]==1)]:
                info[name+'_relative']=rms(pred[sel]-rr[sel,:2],gg[sel,2])/rms(rr[sel,:2],gg[sel,2])
    out['cases']['actual']=info;out['production_ready']=False;dump(args.out/'report.json',out)
    np.savez_compressed(args.out/'last.npz',xy=P.xy,u=u,p=p,rad=M.inner.r,inner_state=ss,p0=p0,source=f,mean_traction=l,enrichment=np.asarray(M.ec if M.ec is not None else []))
    print('actual',info,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--extent',type=int,default=4);p.add_argument('--radius',type=float,default=1.30)
    p.add_argument('--modes',type=int,default=12);p.add_argument('--nr',type=int,default=33)
    p.add_argument('--quad',type=int,default=16);p.add_argument('--iters',type=int,default=12)
    p.add_argument('--threads',type=int,default=32);p.add_argument('--skip-test',action='store_true');p.add_argument('--classical-test',action='store_true');p.add_argument('--high',action='store_true');p.add_argument('--enriched',action='store_true');p.add_argument('--lift-seed',type=Path);p.add_argument('--lift-updates',type=int,default=0)
    args=p.parse_args()
    with threadpool_limits(limits=args.threads):main(args)
