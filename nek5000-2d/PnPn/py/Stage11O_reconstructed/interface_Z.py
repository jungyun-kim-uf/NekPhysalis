#!/usr/bin/env python3
"""Stage10Z: flux-compatible local analytical/SEM transmission with forced
spherical harmonic lift. Steady local model, NOT a global Nek5000 patch."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import Legendre
from threadpoolctl import threadpool_limits
import interface_Y as y
a=y.a; A=y.A; k=y.k; RI=y.RI; Q=y.Q
N=np.arange(1,6); L=N*(N+1); REND=1.40; START=1.18
def norm(v):return float(np.linalg.norm(v))
def rms(v,w):return float(np.sqrt(np.average(np.sum(v*v,axis=1),weights=w)))
def dump(p,x):y.dump(p,x)
def flux(P,v):
    t,w=a.grid(32);ans=0.
    for j in (0,1):
        r=t+j
        for z,sg in [(-2.,-1),(2.,1)]:
            ans+=sg*np.dot(w*r,P.sample(v,np.full(len(t),z),r)[0][:,0])
    for j in (-2,-1,0,1):
        z=t+j
        ans+=2*np.dot(w,P.sample(v,z,np.full(len(t),2.))[0][:,1])
    return float(ans)
def compatible(P,v):
    # Smooth normal profile on left/right only, vanishes at corners;
    # pressure and interior velocity untouched. Diagnostic boundary change.
    z,r=P.xy.T;g=np.zeros_like(v)
    m=np.isclose(abs(z),2.)
    g[m,0]=np.sign(z[m])*(1-(r[m]/2)**2)**2
    coeff=flux(P,v)/flux(P,g)
    corrected=v-coeff*g
    assert abs(flux(P,corrected))<1e-12
    return corrected,dict(before=flux(P,v),after=flux(P,corrected),
                          max_boundary_change=float(np.max(abs(coeff*g))),
                          profile_amplitude=float(coeff),
                          physical_volume_flux_before_m3_s=2*np.pi*A*A*flux(P,v))
def harmonics(m):
    s=np.sqrt(np.maximum(0,1-m*m))
    Y=[];D=[];DD=[]
    for n in N:
        p=Legendre.basis(n);sc=np.sqrt((2*n+1)/(4*np.pi))
        Y.append(sc*p(m));D.append(-sc*s*p.deriv()(m))
        DD.append(sc*(s*s*p.deriv(2)(m)-m*p.deriv()(m)))
    return np.array(Y).T,np.array(D).T,np.array(DD).T
def projected(sample,rs,inner):
    f=[]
    for x in rs:
        m,w=y.ring(x,24)
        w=w/x**2 # d cos(theta) weights
        h=np.sqrt(1-m*m)
        v,dz,dr=sample(x*m,x*h,inner)
        acc=v[:,0,None]*dz[:,:2]+v[:,1,None]*dr[:,:2]
        fr=m*acc[:,0]+h*acc[:,1];ft=-h*acc[:,0]+m*acc[:,1]
        Y,D,_=harmonics(m)
        # dimensionless velocity derivatives -> f=a/nu * u.grad_x u
        f.append(np.r_[2*np.pi*Y.T@(w*fr)/k,2*np.pi*D.T@(w*ft)/L/k,
                       np.average(fr,weights=w)/k])
    return np.asarray(f)
class Lift:
    def __init__(self,ri,ro,fi,fo):
        self.ri=ri;self.ro=ro;self.fi=fi;self.fo=fo
        self.spl=[CubicSpline(ri,fi,axis=0),CubicSpline(ro,fo,axis=0)]
        self.sol=[];initial=np.zeros(21)
        for i,rs in enumerate((ri,ro)):
            sol=solve_ivp(lambda x,s:self.rhs(x,s,self.spl[i](x)),(rs[0],rs[-1]),initial,
                          rtol=2e-10,atol=2e-12,max_step=.0025,dense_output=True)
            if not sol.success:raise RuntimeError(sol.message)
            self.sol.append(sol.sol);initial=sol.y[:,-1]
    @staticmethod
    def rhs(x,s,f):
        U,V,W,P=s[:20].reshape(5,4).T;fr,ft=f[:5],f[5:10]
        return np.r_[np.stack([(L*V-2*U)/x,W,ft+P/x-2*W/x+(L*V-2*U)/x**2,
                              L*(W/x+(V-U)/x**2)-fr],axis=1).ravel(),-f[10]]
    def radial(self,x):
        x=np.asarray(x);out=np.zeros((len(x),21));der=out.copy()
        for i,select in enumerate((x<=RI,x>RI)):
            if not select.any():continue
            xx=x[select];ss=self.sol[i](xx).T
            out[select]=ss
            der[select]=np.array([self.rhs(q,v,f) for q,v,f in zip(xx,ss,self.spl[i](xx))])
        return out,der
    def eval(self,z,r):
        z,r=np.asarray(z),np.asarray(r);x=np.hypot(z,r)
        out=np.zeros((len(x),3));zz=out.copy();rr=out.copy()
        use=(x>=1-1e-12)&(x<REND)
        if not use.any():return out,zz,rr
        x=np.maximum(x[use],1.);m=z[use]/x;h=r[use]/x
        state,der=self.radial(x);U,V,W,P=state[:,:20].reshape(-1,5,4).transpose(2,0,1)
        Up,_,_,Pp=der[:,:20].reshape(-1,5,4).transpose(2,0,1)
        # C3 cutoff applied to streamfunction, NOT velocity. Maintains div=0.
        t=np.clip((x-START)/(REND-START),0,1)
        b=1-35*t**4+84*t**5-70*t**6+20*t**7
        bp=(-140*t**3+420*t**4-420*t**5+140*t**6)/(REND-START)
        bpp=(-420*t**2+1680*t**3-2100*t**4+840*t**5)/(REND-START)**2
        b,bp,bpp=b[:,None],bp[:,None],bpp[:,None];xx=x[:,None]
        u=b*U;v=b*V+bp*xx*U/L
        ud=bp*U+b*Up
        vd=bp*V+b*W+(bpp*xx*U+bp*U+bp*xx*Up)/L
        p=b*P;pd=bp*P+b*Pp
        Y,D,DD=harmonics(m)
        dot=lambda c,h:np.sum(c*h,axis=1)
        ur,ut=dot(u,Y),dot(v,D);urs,uts=dot(ud,Y),dot(vd,D)
        urt,utt=dot(u,D),dot(v,DD)
        val=np.c_[m*ur-h*ut,h*ur+m*ut,k*(dot(p,Y)+b[:,0]*state[:,20])]
        ds=np.c_[m*urs-h*uts,h*urs+m*uts,k*(dot(pd,Y)+bp[:,0]*state[:,20]+b[:,0]*der[:,20])]
        dt=np.c_[m*urt-h*ur-h*utt-m*ut,h*urt+m*ur+m*utt-h*ut,k*dot(p,D)]
        out[use]=val;zz[use]=m[:,None]*ds-h[:,None]*dt/x[:,None];rr[use]=h[:,None]*ds+m[:,None]*dt/x[:,None]
        return out,zz,rr
class Model(y.Model):
    def set_lift(self,lift):
        self.lift=lift;self.pdata=[];n=self.n;F=np.zeros(2*n);D=np.zeros(n)
        if lift is None:
            self.shift=np.zeros(self.R.shape[1]+self.PP.shape[1]);return
        for ids,B,Z,R,rat,w,z,r,L,Lz,Lr in self.parts:
            v,dz,dr=lift.eval(z,r);self.pdata.append((v,dz,dr))
            sh=dr[:,0]+dz[:,1];q=w*v[:,2]
            F[ids]+=k*(2*Z.T@(w*dz[:,0])+R.T@(w*sh))-Z.T@q
            F[n+ids]+=k*(Z.T@(w*sh)+2*R.T@(w*dr[:,1])+2*rat.T@(w*v[:,1]/r))-(R+rat).T@q
            D[ids]+=B.T@(w*(dz[:,0]+dr[:,1]+v[:,1]/r))
        mu,r,w,T,S,Ntrace=self.interface
        v,dz,dr=lift.eval(RI*mu,RI*r)
        # Outer fluid normal points inward. Subtract the particular traction.
        nx=-mu;ny=-r;sh=dr[:,0]+dz[:,1]
        tr=k*np.r_[2*nx*dz[:,0]+ny*sh,nx*sh+2*ny*dr[:,1]]
        F-=T.T@(np.tile(w,2)*tr)
        F+=Ntrace.T@(w*v[:,2])
        self.shift=np.r_[self.R.T@F,-self.PP.T@D]
    def setup(self,outer,cref=None,live=True):
        o,mat,rhs=super().setup(outer,cref,live)
        rhs[:len(self.shift)]-=self.shift
        return o,mat,rhs
    def nonlinear(self,u,p,c,cref=None,jac=False,live=True):
        if self.lift is None:return super().nonlinear(u,p,c,cref,jac,live)
        n=self.n;f=np.zeros(2*n);J=np.zeros((2*n,2*n));JL=np.zeros((2*n,10))
        for part,pd in zip(self.parts,self.pdata):
            ids,B,Zb,Rb,rat,w,z,r,L,Lz,Lr=part;vp,zp,rp=pd
            v=np.r_[ids,n+ids];uz,ur=u[ids],u[n+ids];C=c/100
            val=np.c_[B@uz,B@ur]+L[:,:2]@C+vp[:,:2]
            dz=np.c_[Zb@uz,Zb@ur]+Lz[:,:2]@C+zp[:,:2]
            dr=np.c_[Rb@uz,Rb@ur]+Lr[:,:2]@C+rp[:,:2]
            adv=val[:,0,None]*dz+val[:,1,None]*dr
            f[v]+=np.r_[B.T@(w*adv[:,0]),B.T@(w*adv[:,1])]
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
    def sample(self,state,z,r):
        out=super().sample(state,z,r)
        if self.lift is None:return out
        return tuple(x+y for x,y in zip(out,self.lift.eval(z,r)))
    def inner(self,state,z,r):
        out=a.exact(z,r,state[2])
        if self.lift is None:return out
        return tuple(x+y for x,y in zip(out,self.lift.eval(z,r)))

class TraceModel(y.Model):
    """The particular field belongs to inner model and extraction, not outer
    trial field. No arbitrary outer cutoff or added outer forcing."""
    def set_lift(self,lift):
        self.lift=lift
        self.shift=np.zeros(self.R.shape[1]+self.PP.shape[1]+10)
        if lift is None:return
        mu,r,w,T,S,Ntrace=self.interface
        v=lift.eval(RI*mu,RI*r)[0]
        uv=np.r_[v[:,0],v[:,1]];wt=np.tile(w,2)
        # e = w_h - u_P, same Nitsche terms on both equations.
        self.shift[:self.R.shape[1]]=self.R.T@(S.T@(wt*uv)-self.gamma*T.T@(wt*uv))
        self.shift[self.R.shape[1]:-10]=self.PP.T@(y.B0(self.P,RI,mu).T@(w*(mu*v[:,0]+r*v[:,1])))
        q,wq=a.sp.split_rule(32).T
        pv=lift.eval(Q*q,Q*np.sqrt(1-q*q))[0]
        self.shift[-10:]=-a.sp.raw_from_rule(q,wq,*pv.T)
    def setup(self,outer,cref=None,live=True):
        if not live:raise ValueError('TraceModel requires live matching')
        o,mat,rhs=super().setup(outer,cref,live)
        rhs-=self.shift
        return o,mat,rhs
    def inner(self,state,z,r):
        out=a.exact(z,r,state[2])
        if self.lift is None:return out
        return tuple(x+y for x,y in zip(out,self.lift.eval(z,r)))


class MortarModel(TraceModel):
    """Flux-conforming modal mortar. Interface traction is an unknown,
    not a second Dirichlet condition. The mean normal moment is included."""
    def __init__(self,order):
        super().__init__(order)
        mu,r,w,T,S,Ntrace=self.interface;wt=np.tile(w,2)
        self.Kb=self.K+T.T@(wt[:,None]*S)+S.T@(wt[:,None]*T)-self.gamma*T.T@(wt[:,None]*T)
        self.Db=self.D+y.B0(self.P,RI,mu).T@(w[:,None]*Ntrace)
        Y,D,_=harmonics(mu)
        Y=np.c_[np.full(len(mu),1/np.sqrt(4*np.pi)),Y]
        # Outward normal of outer domain is -radial; tangential is e_theta.
        basis=np.block([[-mu[:,None]*Y,-r[:,None]*D/np.sqrt(L)],
                        [-r[:,None]*Y,mu[:,None]*D/np.sqrt(L)]])
        self.Bm=basis.T@(wt[:,None]*T)
        self.modalbasis=basis;self.nm=basis.shape[1]
        R=self.R;PP=self.PP
        H=R.T@self.Kb@R;G=-R.T@self.Db.T@PP
        B=self.Bm@R
        nv=R.shape[1];np_=PP.shape[1]
        lm=np.block([[H,G],[G.T,np.zeros((np_,np_))]])
        cm=np.vstack((R.T@(self.KL-self.Kb@self.Lo)+
                       (R.T@self.Db.T@np.ones(self.n))[:,None]*self.lpmean,
                      PP.T@(-self.DL+self.Db@self.Lo)))
        self.mat_m=np.block([[lm,cm,np.vstack((-B.T,np.zeros((np_,self.nm))))],
                        [self.Xres,self.Xlo,np.zeros((10,self.nm))],
                        [np.c_[B,np.zeros((self.nm,np_))],-self.Bm@self.Lo,np.zeros((self.nm,self.nm))]])
        # Modal mortar stability: norm-scaled coupling singular values,
        # not a uniform-in-cut inf-sup theorem.
        self.mortar_rank=int(np.linalg.matrix_rank(B))
        self.mortar_svals=np.linalg.svd(B,compute_uv=False)
    def set_lift(self,lift):
        self.lift=lift
        self.target=np.zeros(self.nm);self.raw_target=np.zeros(10);self.targ_tr=np.zeros(10)
        if lift is None:return
        mu,r,w,T,S,Ntrace=self.interface
        v=lift.eval(RI*mu,RI*r)[0]
        self.target=self.modalbasis.T@(np.tile(w,2)*np.r_[v[:,0],v[:,1]])
        q,wq=a.sp.split_rule(32).T
        pv=lift.eval(Q*q,Q*np.sqrt(1-q*q))[0]
        self.raw_target=a.sp.raw_from_rule(q,wq,*pv.T)
        v,dz,dr=lift.eval(RI*mu,RI*r)
        nx=-mu;ny=-r;sh=dr[:,0]+dz[:,1]
        tr=np.r_[k*(2*nx*dz[:,0]+ny*sh)-nx*v[:,2],
                 k*(nx*sh+2*ny*dr[:,1])-ny*v[:,2]]
        B=self.modalbasis;wt=np.tile(w,2)
        self.targ_tr=np.linalg.solve(B.T@(wt[:,None]*B),B.T@(wt*tr))[1:]
    def setup(self,outer,cref=None,live=True):
        if not live:raise ValueError('mortar requires live matching')
        o=self.Ro@outer[self.outerids]
        R=self.R;PP=self.PP
        rhs=np.r_[-R.T@self.Kb@o,PP.T@self.Db@o,
                  self.raw_target-self.X[:,:2*self.n]@o,
                  self.target-self.Bm@o]
        return o,self.mat_m.copy(),rhs
    def state(self,x,o,cref,live):
        self.last_lambda=x[-self.nm:].copy()
        return super().state(x[:-self.nm],o,cref,live)
    def nonlinear(self,u,p,c,cref=None,jac=False,live=True):
        out=y.Model.nonlinear(self,u,p,c,cref,jac,live)
        if not jac:return np.r_[out,np.zeros(self.nm)]
        f,J=out
        return np.r_[f,np.zeros(self.nm)],np.pad(J,((0,self.nm),(0,self.nm)))


class TractionModel(MortarModel):
    """Independent interface-equilibrium comparator. It deliberately does
    NOT enforce scalar-product matching. Never a production candidate.
    The 10 nonconstant traction multiplier modes are balanced against the
    inner particular stress. Mean normal traction is left as pressure gauge."""
    def __init__(self,order):
        super().__init__(order)
        m=self.R.shape[1]+self.PP.shape[1]
        self.mat_m[m:m+10,:]=0
        self.mat_m[m:m+10,-10:]=np.eye(10)
    def setup(self,outer,cref=None,live=True):
        o,mat,rhs=super().setup(outer,cref,live)
        m=self.R.shape[1]+self.PP.shape[1]
        rhs[m:m+10]=self.targ_tr
        return o,mat,rhs

def assess(M,state,bf):
    c=state[2];mu,w=y.ring(RI,64);r=np.sqrt(1-mu*mu)
    v,dz,dr=M.sample(state,RI*mu,RI*r);iv,iz,ir=M.inner(state,RI*mu,RI*r)
    dp=v[:,2]-iv[:,2];pmean=float(np.average(dp,weights=w));dp-=pmean
    zz=dz-iz;rr=dr-ir;sh=rr[:,0]+zz[:,1]
    traction=np.c_[k*(2*mu*zz[:,0]+r*sh)-mu*dp,k*(mu*sh+2*r*rr[:,1])-r*dp]
    inner_flux=float(np.dot(w,mu*v[:,0]+r*v[:,1])); target_flux=float(np.dot(w,mu*iv[:,0]+r*iv[:,1]))
    ss=vol=divint=0.
    for ids,B,Z,R,rat,wt,z,r,L,Lz,Lr in M.parts:
        u,p,c=state;n=M.n
        v=np.c_[B@u[ids],B@u[n+ids],B@p[ids]]+L@(c/100)
        dz=np.c_[Z@u[ids],Z@u[n+ids],Z@p[ids]]+Lz@(c/100)
        dr=np.c_[R@u[ids],R@u[n+ids],R@p[ids]]+Lr@(c/100)
        if M.lift is not None and isinstance(M,Model):
            vp,zp,rp=M.lift.eval(z,r)
            v+=vp;dz+=zp;dr+=rp
        div=dz[:,0]+dr[:,1]+v[:,1]/r
        ss+=wt@(div*div);vol+=wt.sum();divint+=wt@div
    q,wq=a.sp.split_rule(32).T;zz=Q*q;rr=Q*np.sqrt(1-q*q)
    shell=M.sample(state,zz,rr)[0]
    prediction=M.inner(state,zz,rr)[0]
    error=shell-prediction
    qh=np.sqrt(1-q*q)
    radial_RMS=float(np.sqrt(np.average((q*error[:,0]+qh*error[:,1])**2,weights=wq)))
    tangent_RMS=float(np.sqrt(np.average((-qh*error[:,0]+q*error[:,1])**2,weights=wq)))
    if M.lift is not None:shell-=M.lift.eval(zz,rr)[0]
    cc=a.sp.raw_from_rule(q,wq,*shell.T)
    result=dict(interface_velocity_RMS=rms(M.sample(state,RI*mu,RI*np.sqrt(1-mu*mu))[0][:,:2]-iv[:,:2],w),
                interface_traction_gauge_free_RMS=rms(traction,w),interface_pressure_offset_Pa=pmean,
                physical_outer_divergence_RMS_s_inv=float(np.sqrt(ss/vol)/A),
                integrated_divergence_dimensionless=float(divint),
                inner_radial_flux_dimensionless=inner_flux, target_radial_flux_dimensionless=target_flux,
                constant_continuity_row_dimensionless=float(divint+inner_flux-target_flux),
                corrected_matching_relative=norm(cc-c)/max(norm(c),1e-30),
                extraction_shell_normal_velocity_holdout_RMS=radial_RMS,
                extraction_shell_tangential_velocity_full_RMS=tangent_RMS,coeff=c.tolist())
    # Independent reference used only here, after solve.
    with np.load(bf) as b:
        mu,w,wall=b['mu'],b['w'],b['wall'];lw,_=a.sp.lamb_wall(mu,c,w/w.sum());rw,_=a.sp.wall_values(wall,mu,w/w.sum())
        result['wall_pressure_BF_relative']=a.rms(lw[:,0]-rw[:,2],w)/a.rms(rw[:,2],w)
        result['wall_traction_BF_relative']=float(np.sqrt(np.average((lw[:,1]-rw[:,3])**2+(lw[:,2]-rw[:,4])**2,weights=w)/np.average(rw[:,3]**2+rw[:,4]**2,weights=w)))
        grid,data,valid=b['grid'],b['data'],b['valid'];g=grid[valid&(grid[:,3]==1)];d=data[valid&(grid[:,3]==1),:2]
        inner=np.hypot(*g[:,:2].T)<RI;pred=np.zeros_like(d)
        pred[inner]=M.inner(state,*g[inner,:2].T)[0][:,:2]
        pred[~inner]=M.sample(state,*g[~inner,:2].T)[0][:,:2]
        result['hybrid_near_wall_BF_relative']=rms(pred-d,g[:,2])/rms(d,g[:,2])
    return result

def selftest():
    ri=np.linspace(1,RI,17);ro=np.linspace(RI,Q,17)
    def exact(x):
        d=x-1; c=np.arange(1.,6.)
        U=c*d**3;Up=3*c*d*d;Upp=6*c*d;Uppp=6*c
        V=(x*Up+2*U)/L;W=(x*Upp+3*Up)/L;Wp=(x*Uppp+4*Upp)/L
        P=c*d*d;Pp=2*c*d
        fr=Upp+2*Up/x-(L+2)*U/x**2+2*L*V/x**2-Pp
        ft=Wp+2*W/x-L*V/x**2+2*U/x**2-P/x
        return np.r_[np.stack([U,V,W,P],axis=1).ravel(),d*d],np.r_[fr,ft,-2*d]
    lift=Lift(ri,ro,np.array([exact(x)[1] for x in ri]),np.array([exact(x)[1] for x in ro]))
    x=np.linspace(1.,Q,100);state,_=lift.radial(x);ref=np.array([exact(t)[0] for t in x])
    # spline interpolates rational source, so this is a convergence check,
    # not roundoff equality. Rebuild at 65 rings.
    ri2=np.linspace(1,RI,65);ro2=np.linspace(RI,Q,65)
    fine=Lift(ri2,ro2,np.array([exact(t)[1] for t in ri2]),np.array([exact(t)[1] for t in ro2]))
    fs,_=fine.radial(x)
    er=float(np.max(abs(state-ref)));ef=float(np.max(abs(fs-ref)))
    assert ef<1e-8 and ef<=er+1e-11,(er,ef)
    q=np.linspace(1.002,Q-.002,99);m=np.linspace(-.95,.95,99);z=q*m;r=q*np.sqrt(1-m*m)
    # Avoid crossing the source-piece join in finite differences.
    keep=abs(q-RI)>1e-4;z=z[keep];r=r[keep]
    val,dz,dr=fine.eval(z,r);h=1e-6
    fd1=(fine.eval(z+h,r)[0]-fine.eval(z-h,r)[0])/(2*h)
    fd2=(fine.eval(z,r+h)[0]-fine.eval(z,r-h)[0])/(2*h)
    err=max(norm(fd1-dz),norm(fd2-dr))/max(norm(dz),norm(dr),1e-30)
    assert err<1e-7,err
    return dict(radial_17_max_error=er,radial_65_max_error=ef,
                analytic_gradient_relative_error=err,
                mean_pressure_radial_error=float(np.max(abs(fs[:,-1]-ref[:,-1]))))
def model_test(M,c):
    M.set_lift(None);P=M.P;n=P.n
    v=np.zeros((P.n,3));v[P.outer]=a.exact(*P.xy[P.outer].T,c)[0]
    outer=np.r_[v[:,0],v[:,1]]
    state,info=M.solve_case(outer,c,True,False)
    if state is None:raise RuntimeError(info)
    zz,rr=a.tensor(np.linspace(-1.95,1.95,41),np.linspace(.04,1.95,23))
    keep=np.hypot(zz,rr)>RI+.01;zz=zz[keep];rr=rr[keep]
    pred=M.sample(state,zz,rr)[0];ref=a.exact(zz,rr,c)[0]
    dp=pred[:,2]-ref[:,2]
    ans=dict(status=info['status'],rank=info['rank'],dimension=info['dimension'],
             coefficient_relative=norm(state[2]-c)/norm(c),
             velocity_relative=norm(pred[:,:2]-ref[:,:2])/norm(ref[:,:2]),
             gauge_free_pressure_RMS=float(np.std(dp)))
    assert ans['status']=='converged' and ans['coefficient_relative']<1e-8 and ans['velocity_relative']<1e-8,ans
    if isinstance(M,MortarModel):
        ans['mortar_moment_error']=norm(M.Bm@state[0])
    return ans

def run(args):
    src,_,bf,com=y.verify.verify_base(args.base)
    P=a.Patch();n=P.n
    f=a.sp.Field(src/'set0.f00002');base=f.affine_sample(P.xy)[:,:3]
    corrected,fl=compatible(P,base)
    args.out.mkdir(parents=True,exist_ok=False)
    M={'trace':TraceModel,'lift':Model,'mortar':MortarModel,'traction':TractionModel}[args.mode](args.order)
    report=dict(scope=__doc__,mode=args.mode,flux=fl,order=args.order,raw_SEM_wall_defined=False,cases={},
                independent_radial_test=selftest(),exact_Lamb_transmission_test=model_test(M,com[20000]))
    def save():dump(args.out/'report.json',report)
    outer=np.r_[corrected[:,0],corrected[:,1]]
    ri=np.linspace(1,RI,args.rings);ro=np.linspace(RI,Q if args.mode!='lift' else REND, args.rings if args.mode!='lift' else 3*args.rings-2)
    def base_sample(z,r,inner):
        return P.sample(base,z,r)
    def evaluate(name,lift):
        M.set_lift(lift)
        state,info=M.solve_case(outer,None,True,True)
        if state is None:raise RuntimeError(info)
        info.update(assess(M,state,bf))
        if isinstance(M,MortarModel):
            u,p,c=state
            info['mortar_moment_error']=norm(M.Bm@u-M.target)
            info['mortar_multiplier']=M.last_lambda.tolist()
            info['mortar_rank']=M.mortar_rank
            info['mortar_min_singular_value']=float(M.mortar_svals[-1])
            info['modal_traction_equilibrium_error']=norm(M.last_lambda[1:]-M.targ_tr)
            info['modal_traction_target']=M.targ_tr.tolist()
        report['cases'][name]=info
        np.savez_compressed(args.out/(name+'.npz'),xy=P.xy,residual_u=state[0],residual_p=state[1],coeff=state[2],
                            ri=ri,ro=ro,fi=np.zeros((len(ri),11)) if lift is None else lift.fi,
                            fo=np.zeros((len(ro),11)) if lift is None else lift.fo)
        save();print(name,info,flush=True)
        return state
    print('flux',fl,flush=True)
    s0=evaluate('Z0_FLUX_HOMOGENEOUS',None)
    fi=projected(base_sample,ri,True);fo=projected(base_sample,ro,False)
    lift=Lift(ri,ro,fi,fo)
    # Wall and analytic solenoidality checks on independently chosen points.
    mu,w=y.ring(1.,32);v,dz,dr=lift.eval(mu,np.sqrt(1-mu*mu))
    q=np.linspace(1.001,(Q if args.mode!='lift' else REND)-.001,300);m=np.linspace(-.98,.98,300);r=q*np.sqrt(1-m*m)
    v2,z2,r2=lift.eval(q*m,r)
    div=z2[:,0]+r2[:,1]+v2[:,1]/r
    report['lift_checks']={'wall_value_max':float(np.max(abs(v))), 'divergence_max_s_inv':float(np.max(abs(div))/A)}
    assert report['lift_checks']['wall_value_max']<1e-12 and report['lift_checks']['divergence_max_s_inv']<1e-8
    s=evaluate('Z1_FROZEN_PARTICULAR',lift)
    hist=[]
    for it in range(args.iters):
        if report['cases'][('Z1_FROZEN_PARTICULAR' if it==0 else f'Z2_LIVE_{it:02d}')]['status']!='converged':break
        def live_sample(z,r,inner):
            return M.inner(s,z,r) if inner else M.sample(s,z,r)
        ni=projected(live_sample,ri,True);no=projected(live_sample,ro,False)
        err=norm(np.r_[ni-fi,no-fo])/max(norm(np.r_[fi,fo]),1e-30)
        hist.append(float(err));report['live_force_fixed_point_relative']=hist;save()
        print('live force residual',it,err,flush=True)
        if err<1e-5:break
        if not np.isfinite(err) or err>10:break
        # One fixed relaxation, no parameter sweep.
        fi=.5*fi+.5*ni;fo=.5*fo+.5*no
        s=evaluate(f'Z2_LIVE_{it+1:02d}',Lift(ri,ro,fi,fo))
    # Re-evaluate source residual of last saved state, not prior iteration.
    def final_sample(z,r,inner):return M.inner(s,z,r) if inner else M.sample(s,z,r)
    ni=projected(final_sample,ri,True);no=projected(final_sample,ro,False)
    report['final_live_force_relative']=norm(np.r_[ni-fi,no-fo])/max(norm(np.r_[fi,fo]),1e-30)
    report['gate']={}
    for name,info in report['cases'].items():
        report['gate'][name]={'algebraic':info['status']=='converged' and info['residual']<1e-9,
            'matching':info['corrected_matching_relative']<1e-8,
            'interface_velocity':info['interface_velocity_RMS']<=1e-4,
            'pressure':info['wall_pressure_BF_relative']<=.01,
            'traction':info['wall_traction_BF_relative']<=.01,
            'near_wall':info['hybrid_near_wall_BF_relative']<=.005,
            'divergence_nonworse':info['physical_outer_divergence_RMS_s_inv']<=5.275223171019327,
            'traction_jump_nonworse':info['interface_traction_gauge_free_RMS']<=.011688879077983135,
            'constant_continuity':abs(info['constant_continuity_row_dimensionless'])<1e-10,
            'interface_flux':abs(info['inner_radial_flux_dimensionless']-info['target_radial_flux_dimensionless'])<1e-10}
    report['live_force_converged']=report['final_live_force_relative']<=1e-5
    report['closure_is_original_scalar_product']=args.mode!='traction'
    report['local_screen_pass']=bool(all(report['gate'][list(report['cases'])[-1]].values()) and report['live_force_converged'] and report['closure_is_original_scalar_product'])
    report['global_promotion_allowed']=False # local study: no global PDE, raw wall undefined
    report['production_ready']=False
    report['decision']='LOCAL_ONLY_NO_GLOBAL_CFD';save()
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=32);p.add_argument('--order',type=int,default=32)
    p.add_argument('--mode',choices=['trace','lift','mortar','traction'],default='traction');p.add_argument('--rings',type=int,default=17);p.add_argument('--iters',type=int,default=20)
    q=p.parse_args()
    if q.rings<5 or q.iters<0:raise ValueError('rings/iters')
    with threadpool_limits(limits=q.threads):run(q)
