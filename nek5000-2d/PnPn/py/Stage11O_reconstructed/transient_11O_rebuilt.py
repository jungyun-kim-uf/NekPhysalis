#!/usr/bin/env python3
"""11K: time-dependent mixed local SEM-modal coupling, BDF2/EXT2.
A common time level for outer and inner; actual scalar-product feedback at R.
Manufactured body forcing uses independent continuum derivatives.
Local research prototype, NOT Nek5000 PLAN4 or global production code.
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
import argparse,json,time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.interpolate import BarycentricInterpolator,CubicSpline
from scipy.linalg import lu_factor,lu_solve,solve
import outer_11O_rebuilt as e
import steady_11O_rebuilt as j
from outer_11O_rebuilt import a,d,rad,m,k,A,norm,rms
HERE=Path(__file__).resolve().parent

class Inner(rad.Annulus):
    def __init__(self,R,N,nr,alpha):
        super().__init__(R,N,nr,max(64,3*N+4))
        self.alpha=alpha
        x=1+(R-1)*(np.polynomial.legendre.leggauss(nr-1)[0]+1)/2
        interp=BarycentricInterpolator(self.r,np.eye(nr),axis=0)
        B=interp(x);D=interp.derivative(x);Z=np.zeros_like(B)
        bc=np.zeros((4,4*nr));bc[0,0]=1;bc[1,nr-1]=1;bc[2,nr]=1;bc[3,2*nr-1]=1
        self.lu=[]
        for L in self.L:
            mat=np.block([[D+2/x[:,None]*B,-L/x[:,None]*B,Z,Z],
              [Z,D,-B,Z],
              [2/x[:,None]**2*B,-L/x[:,None]**2*B-alpha/k*B,D+2/x[:,None]*B,-B/x[:,None]],
              [(L/x[:,None]**2+alpha/k)*B,-L/x[:,None]**2*B,-L/x[:,None]*B,D]])
            self.lu.append(lu_factor(np.vstack((mat,bc))))
    def mass_source(self,s):
        return np.c_[s[:,:,0],s[:,:,1],np.zeros(self.nr)]/k
    def vector_source(self,fn):
        r=self.r[:,None];mu=self.mu[None,:];h=self.h[None,:]
        z=(r*mu).ravel();R=(r*h).ravel();F=fn(z,R).reshape(self.nr,len(self.mu),2)
        fr=F[:,:,0]*mu+F[:,:,1]*h;ft=-F[:,:,0]*h+F[:,:,1]*mu
        return np.c_[2*np.pi*(fr*self.w)@self.Y/k,2*np.pi*(ft*self.w)@self.Yt/self.L/k,(fr@self.w)/2/k]
    def time_defect(self,s,source):
        return self.ode_defect(s,source+self.alpha*self.mass_source(s))

class Outer:
    def __init__(self,O,alpha):
        self.O=O;self.alpha=alpha;n=O.P.n
        terms=[]
        for i,v,B,Z,D,rat,w,*_ in O.parts:
            terms.append((i,i,B.T@(w[:,None]*B)))
        M=d.coo(terms,(n,n))
        self.M=sp.block_diag((M,M),format='csr')
        self.H=O.K+alpha*self.M
        self.mat=sp.bmat([[self.H[O.free][:,O.free],-O.Div.T],[-O.Div,None]],format='csc')
        self.lu=splu(self.mat)
    def solve(self,bc,rhs):
        O=self.O
        R=np.r_[rhs-(self.H@bc)[O.free],O.Dp@bc]
        x=self.lu.solve(R);u=bc.copy();u[O.free]=x[:O.nv]
        return u,x[O.nv:]
    def audit(self,state,rhs):
        O=self.O;u,p=state
        rm=(self.H@u)[O.free]-O.Div.T@p-rhs
        return {'momentum_residual':norm(rm),'weak_divergence':norm(O.Dp@u),'strong_divergence_s_inv':O.divergence(state)}
    def load(self,fn):
        O=self.O;f=np.zeros(2*O.P.n)
        for i,v,B,Z,D,rat,w,z,r in O.parts:
            F=fn(z,r);f[v]+=np.r_[B.T@(w*F[:,0]),B.T@(w*F[:,1])]
        return f[O.free]

class Coupled:
    def __init__(self,degree,pdegree,N,nr,step,q=2.4,order=2):
        self.step=step;self.order=order;self.alpha=(1.5 if order==2 else 1.)/step
        self.O=O=e.Outer(4,max(16,int(np.ceil(1.5*degree))+2),True,degree,pdegree)
        self.I=I=Inner(2.4,N,nr,self.alpha);self.outer=Outer(O,self.alpha)
        self.F=j.FaceTransfer(O);self.q=q
        self.mu,self.w=rad.shell_rule(q,64);self.z=q*self.mu;self.r=q*np.sqrt(1-self.mu**2)
        self.T=j.maps(I,q)
        sresp=[];p0resp=[];uresp=[];presp=[];gresp=[]
        zf=np.zeros((nr,2*N+1));rhs0=np.zeros(O.nv);outer0=np.zeros((O.P.n,3))
        for g in np.eye(2*N):
            s,p0=I.linear(g[:N],g[N:]/np.sqrt(I.L),zf)
            bc,_=self.F.boundary(O,outer0,lambda z,r:I.values(s,p0,z,r))
            u,p=self.outer.solve(bc,rhs0)
            r=self.residual((u,p),s)
            sresp.append(s);p0resp.append(p0);uresp.append(u);presp.append(p);gresp.append(r)
        self.sresp=np.stack(sresp,axis=-1);self.p0resp=np.stack(p0resp,axis=-1)
        self.uresp=np.column_stack(uresp);self.presp=np.column_stack(presp);self.J=np.column_stack(gresp)
        self.Jlu=lu_factor(self.J)
        self.condition=float(np.linalg.cond(self.J))
        if not np.isfinite(self.condition) or self.condition>1e12:raise RuntimeError(f'coupling matrix ill conditioned {self.condition}')
    def residual(self,o,s):
        v=self.O.sample(o,self.z,self.r)[0]
        return solve(self.T,j.raw_measure(v,self.mu,self.w,self.I.N)-j.inner_measure(self.I,s,self.q))
    def advance(self,old,older,outerbc,forcing=None,convection=True):
        I,O=self.I,self.O;so,po,fo,uo,pp=old;ss,ps,fs,us,pps=older;h=self.step
        # BDF2 history, explicit second-order extrapolated convection.
        # physical time is A*h; dimensions in equations are U and Pa, z/a,r/a.
        b1,b2,a1,a2=(-2.,.5,2.,-1.) if self.order==2 else (-1.,0.,1.,0.)
        si=(b1*I.mass_source(so)+b2*I.mass_source(ss))/h
        rhs=-(self.outer.M@((b1*uo+b2*us)/h))[O.free]
        if convection:
            si+=a1*I.source(so,po)+a2*I.source(ss,ps)
            rhs-=a1*O.conv(uo)+a2*O.conv(us)
        if forcing is not None:
            si-=I.vector_source(forcing);rhs+=self.outer.load(forcing)
        g0=np.zeros(I.N);s,p0=I.linear(g0,g0,si)
        bc,fl=self.F.boundary(O,outerbc,lambda z,r:I.values(s,p0,z,r))
        u,p=self.outer.solve(bc,rhs)
        g=lu_solve(self.Jlu,-self.residual((u,p),s))
        s+=np.tensordot(self.sresp,g,axes=1);p0+=self.p0resp@g
        u+=self.uresp@g;p+=self.presp@g
        f=si+self.alpha*I.mass_source(s)
        er=norm(self.residual((u,p),s))/max(norm(g),1e-30)
        outeraudit=self.outer.audit((u,p),rhs)
        # Validate actual final transmitted boundary independently, not only algebraic linear combination.
        bc,fl=self.F.boundary(O,outerbc,lambda z,r:I.values(s,p0,z,r))
        fixed=np.r_[O.bound,O.bound]
        ba=norm((u-bc)[fixed])
        ia=I.time_defect(s,si)
        if max(er,outeraudit['momentum_residual'],outeraudit['weak_divergence'],ba,ia['relative_all'])>5e-7:
            raise RuntimeError(dict(coupling=er,outer=outeraudit,face=ba,inner=ia))
        return (s,p0,f,u,p),dict(coupling=er,outer=outeraudit,inner=ia,face_replay=ba,hole_flux=fl['hole_flux_after'])

# Independent manufactured exact polynomial. No discrete RHS multiplication.
C=.001;CP=.3*k
def polynomial(z,r):
    T=z*z+r*r-1
    u=np.c_[2*C*T*(z*z+3*r*r-1),-4*C*z*r*T]
    dz=np.c_[8*C*z*(z*z+2*r*r-1),-4*C*r*(3*z*z+r*r-1)]
    dr=np.c_[8*C*r*(2*z*z+3*r*r-2),-4*C*z*(z*z+3*r*r-1)]
    lap=np.c_[2*C*(28*z*z+56*r*r-20),-56*C*z*r]
    return u,dz,dr,lap,CP*z
def amp(t):return 1+.25*np.sin(2*t)
def ampder(t):return .5*np.cos(2*t)
def manufactured_force(t,z,r,convection=True):
    u,dz,dr,lap,p=polynomial(z,r);F=ampder(t)*u-k*amp(t)*lap
    if convection:F+=amp(t)**2*(u[:,0,None]*dz+u[:,1,None]*dr)
    F[:,0]+=amp(t)*CP
    return F
def exact_state(Cou,t):
    I,O=Cou.I,Cou.O
    u,_,_,_,p=polynomial(*O.P.xy.T);u=amp(t)*u
    # construct exact modal data using independent angular projection
    s=np.zeros((I.nr,I.N,4))
    for i,x in enumerate(I.r):
        z=x*I.mu;r=x*I.h
        v,_,_,_,p=polynomial(z,r)
        U,V,_=rad.modes(z,r,amp(t)*v,I.w,I.N)
        s[i,:,0]=U;s[i,:,1]=V
        s[i,:,3]=2*np.pi*I.Y.T@(I.w*(amp(t)*p))/k
    s[:,:,2]=I.D@s[:,:,1]
    return s,np.zeros(I.nr),np.zeros((I.nr,2*I.N+1)),u.T.ravel(),np.zeros(O.np)
def exact_outerbc(Cou,t):
    O=Cou.O
    v=np.zeros((O.P.n,3));v[O.P.outer,:2]=amp(t)*polynomial(*O.P.xy[O.P.outer].T)[0]
    v,fl=d.compatible(O.P,v)
    if fl['max_change']>1e-11:raise RuntimeError('manufactured outer flux not exact')
    return v
def exact_errors(Cou,state,t):
    I,O=Cou.I,Cou.O;s,p0,f,u,p=state
    # independent quadrature, not assembly quadrature
    sv=0.;ev=0.;sp0=0.;sp1=0.;wtotal=0.;pc=[]
    for el in O.els:
        z,r,w=O.P.quad(el,'full',O.P.degree+4)
        v=O.sample((u,p),z,r)[0]
        ex=polynomial(z,r);u0=amp(t)*ex[0];p0e=amp(t)*ex[-1]
        ev+=w@np.sum((v[:,:2]-u0)**2,axis=1);sv+=w@np.sum(u0**2,axis=1)
        pe=v[:,2]-p0e;sp0+=w@pe;sp1+=w@(pe*pe);wtotal+=w.sum()
    ep=np.sqrt(max(sp1-sp0*sp0/wtotal,0)/wtotal)
    # inner true fluid domain and no-slip
    r,wr=a.grid(32,1,I.R);mu,w=np.polynomial.legendre.leggauss(64);S,M=np.meshgrid(r,mu,indexing='ij')
    z=(S*M).ravel();rr=(S*np.sqrt(1-M*M)).ravel();w=(wr[:,None]*w[None,:]*S**2).ravel()
    v=I.values(s,p0,z,rr)[0];ex=polynomial(z,rr)
    ie=rms(v[:,:2]-amp(t)*ex[0],w);pp=v[:,2]-amp(t)*ex[-1];pp-=np.average(pp,weights=w)
    inner_p=rms(pp,w)
    mu,w=a.sp.gauss_wall();val=I.values(s,p0,mu,np.sqrt(1-mu*mu))[0]
    return {'outer_velocity_relative':float(np.sqrt(ev/sv)),'outer_pressure_RMS':float(ep),'inner_velocity_RMS':ie,'inner_pressure_RMS':inner_p,'wall_velocity_RMS':rms(val[:,:2],w)}

def perturb_velocity(z,r):
    # Independent divergence-free polynomial streamfunction. Vanishes with
    # first derivatives at the true sphere and the outer square boundaries.
    t=z*z+r*r-1;G=(1-z*z/16)**2;H=(1-r*r/16)**2
    Gz=-z/4*(1-z*z/16);Hr=-r/4*(1-r*r/16)
    F=t*t*G*H;Fz=4*z*t*G*H+t*t*Gz*H;Fr=4*r*t*G*H+t*t*G*Hr
    return np.c_[2*F+r*Fr,-r*Fz]
def perturb_state(C,st,target):
    I,O=C.I,C.O;s,p0,f,u,p=st
    v=perturb_velocity(*O.P.xy.T);scale=target/np.max(np.linalg.norm(v[O.active],axis=1))
    d=np.zeros_like(s)
    for i,x in enumerate(I.r):
        U,V,_=rad.modes(x*I.mu,x*I.h,scale*perturb_velocity(x*I.mu,x*I.h),I.w,I.N)
        d[i,:,0]=U;d[i,:,1]=V
    d[:,:,2]=I.D@d[:,:,1]
    return s+d,p0.copy(),f.copy(),u+scale*v.T.ravel(),p.copy()
def zero_state(C):
    O,I=C.O,C.I
    return (np.zeros((I.nr,I.N,4)),np.zeros(I.nr),np.zeros((I.nr,2*I.N+1)),np.zeros(2*O.P.n),np.zeros(O.np))
def velocity_energy(C,state):
    O=C.O;u=state[3];v=u[O.free]
    # Physical overlap energy counted only once is an independent future
    # diagnostic. This is a numerical outer-domain kinetic norm.
    return float(np.sqrt(u@(C.outer.M@u)))
def overlap_check(C,state):
    I,O=C.I,C.O;s,p0,f,u,p=state;out=[]
    rows=j.partial_shell_audit(O,I,(u,p),(s,p0,f))
    return max(x['velocity_RMS'] for x in rows)
def main():
    p=argparse.ArgumentParser();p.add_argument('--name',required=True);p.add_argument('--degree',type=int,default=8);p.add_argument('--pdegree',type=int,default=6)
    p.add_argument('--modes',type=int,default=24);p.add_argument('--nr',type=int,default=65);p.add_argument('--step',type=float,required=True);p.add_argument('--steps',type=int,required=True)
    p.add_argument('--mature',type=Path,default=None);p.add_argument('--no-convection',action='store_true');p.add_argument('--perturb',type=float,default=0.);p.add_argument('--cold',action='store_true');p.add_argument('--ramp-steps',type=int,default=None);args=p.parse_args()
    out=HERE/'results'/args.name;out.mkdir(parents=True,exist_ok=False)
    start=time.monotonic();C=Coupled(args.degree,args.pdegree,args.modes,args.nr,args.step)
    print('COUPLING MATRIX',C.condition,flush=True)
    if args.mature is None:
        older=exact_state(C,0);old=exact_state(C,args.step)
    else:
        b=np.load(args.mature);assert np.max(abs(b['xy']-C.O.P.xy))<1e-13
        assert b['inner_state'].shape==(C.I.nr,C.I.N,4)
        base=(b['inner_state'],b['p0'],b['source'],b['u'],b['p']);old=older=base
        if args.perturb:old=older=perturb_state(C,base,args.perturb)
        if args.cold:old=older=zero_state(C)
        outerbc=np.zeros((C.O.P.n,3));n=C.O.P.n
        outerbc[C.O.P.outer,:2]=np.c_[b['u'][:n],b['u'][n:]][C.O.P.outer]
    h=[];initial_energy=velocity_energy(C,old)
    if args.cold:
        # BDF1 first step from zero velocity. Ramp external 9R-based patch
        # Dirichlet data to avoid an instantaneous incompatible jump.
        C1=Coupled(args.degree,args.pdegree,args.modes,args.nr,args.step,order=1)
        ramp_steps=args.ramp_steps or args.steps
        if ramp_steps<1:raise ValueError('ramp-steps must be positive')
        ramp=lambda it: min(1.,it/ramp_steps)**2*(3-2*min(1.,it/ramp_steps))
        new,report=C1.advance(old,older,outerbc*ramp(1),None,not args.no_convection);older,old=old,new;report['max_overlap_velocity_jump']=overlap_check(C1,new);h.append(report)
    for it in range(2,args.steps+1):
        t=it*args.step
        if args.mature is None:
            bc=exact_outerbc(C,t);force=lambda z,r:manufactured_force(t,z,r,not args.no_convection)
        else:bc=outerbc*(ramp(it) if args.cold else 1.);force=None
        new,report=C.advance(old,older,bc,force,not args.no_convection);older,old=old,new
        if args.mature is not None:
            report['relative_outer_velocity_vs_base']=norm(new[3]-base[3])/norm(base[3])
            report['max_overlap_velocity_jump']=overlap_check(C,new)
        h.append(report)
        maxu=float(np.max(np.abs(new[3])))
        print(it,report['coupling'],report['outer']['strong_divergence_s_inv'],maxu,flush=True)
        if maxu>20:raise RuntimeError(f'physical velocity growth guard: {maxu}')
    s,p0,f,u,p=old
    result={'config':vars(args)|{'mature':str(args.mature) if args.mature else None},'physical_dt_s':A*args.step,
          'physical_final_time_s':A*args.step*args.steps,'condensed_condition':C.condition,'steps':h,'walltime_s':time.monotonic()-start,'initial_outer_energy_norm':initial_energy,'final_outer_energy_norm':velocity_energy(C,old),'production_ready':False}
    if args.mature is None:result['errors']=exact_errors(C,old,t)
    else:
        result['relative_velocity_change']=norm(u-b['u'])/norm(b['u'])
        result['relative_inner_change']=norm(s-b['inner_state'])/norm(b['inner_state'])
        result['overlap']=[j.closure(C.O,C.I,(u,p),(s,p0,f),q) for q in (2.25,2.3,2.35,2.4)]
    e.dump(out/'report.json',result)
    np.savez_compressed(out/'last.npz',xy=C.O.P.xy,u=u,p=p,rad=C.I.r,inner_state=s,p0=p0,source=f)
    print('DONE',result.get('errors',result.get('relative_velocity_change')),flush=True)
if __name__=='__main__':main()
