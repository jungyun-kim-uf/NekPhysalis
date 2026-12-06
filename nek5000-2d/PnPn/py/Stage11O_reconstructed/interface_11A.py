#!/usr/bin/env python3
"""Stage11A: independent inner forced-Stokes response + outer SEM mortar.
Physical inner amplitudes and outer scalar-product amplitudes are distinct.
Local steady comparator, not a production Physalis solver. No BF in solve."""
import argparse
from pathlib import Path
import numpy as np
from scipy.linalg import solve
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import Legendre
from threadpoolctl import threadpool_limits
import interface_Z as z
y=z.y;a=z.a;A=z.A;k=z.k;RI=z.RI;Q=z.Q
norm=z.norm;rms=z.rms;dump=z.dump

def harmonics(m,N):
    m=np.asarray(m);h=np.sqrt(np.maximum(0,1-m*m))
    P=[Legendre.basis(n) for n in range(1,N+1)]
    sc=np.sqrt((2*np.arange(1,N+1)+1)/(4*np.pi))
    return (np.stack([p(m) for p in P],1)*sc,
            np.stack([-h*p.deriv()(m) for p in P],1)*sc,
            np.stack([h*h*p.deriv(2)(m)-m*p.deriv()(m) for p in P],1)*sc)

def project(sample,rs,inner,N):
    f=[];L=np.arange(1,N+1)*np.arange(2,N+2)
    for x in rs:
        m,w=y.ring(x,32);w=w/x**2;h=np.sqrt(1-m*m)
        v,dz,dr=sample(x*m,x*h,inner)
        acc=v[:,0,None]*dz[:,:2]+v[:,1,None]*dr[:,:2]
        fr=m*acc[:,0]+h*acc[:,1];ft=-h*acc[:,0]+m*acc[:,1]
        Y,D,_=harmonics(m,N)
        f.append(np.r_[2*np.pi*Y.T@(w*fr)/k,2*np.pi*D.T@(w*ft)/L/k,np.average(fr,weights=w)/k])
    return np.asarray(f)

class Lift:
    """No outer cutoff. Evaluations permitted only on [1,Q]."""
    def __init__(self,ri,ro,fi,fo,N):
        self.ri,self.ro,self.fi,self.fo,self.N=ri,ro,fi,fo,N
        self.L=np.arange(1,N+1)*np.arange(2,N+2)
        self.spl=[CubicSpline(ri,fi,axis=0),CubicSpline(ro,fo,axis=0)]
        self.sol=[];initial=np.zeros(4*N+1)
        for i,rs in enumerate((ri,ro)):
            sol=solve_ivp(lambda x,s:self.rhs(x,s,self.spl[i](x)),(rs[0],rs[-1]),initial,
                          rtol=2e-10,atol=2e-12,max_step=.0025,dense_output=True)
            if not sol.success:raise RuntimeError(sol.message)
            self.sol.append(sol.sol);initial=sol.y[:,-1]
    def rhs(self,x,s,f):
        N=self.N;L=self.L
        U,V,W,P=s[:4*N].reshape(N,4).T;fr,ft=f[:N],f[N:2*N]
        return np.r_[np.stack([(L*V-2*U)/x,W,ft+P/x-2*W/x+(L*V-2*U)/x**2,
                              L*(W/x+(V-U)/x**2)-fr],axis=1).ravel(),-f[-1]]
    def eval(self,zp,rp):
        x=np.hypot(zp,rp)
        if np.any(x<1-1e-11) or np.any(x>Q+1e-11):raise ValueError('particular outside domain')
        x=np.clip(x,1,Q);m=zp/x;h=rp/x;N=self.N
        s=np.zeros((len(x),4*N+1));d=s.copy()
        for i,sel in enumerate((x<=RI,x>RI)):
            if sel.any():
                s[sel]=self.sol[i](x[sel]).T
                d[sel]=np.array([self.rhs(q,v,f) for q,v,f in zip(x[sel],s[sel],self.spl[i](x[sel]))])
        U,V,W,P=s[:,:4*N].reshape(-1,N,4).transpose(2,0,1)
        Up,_,_,Pp=d[:,:4*N].reshape(-1,N,4).transpose(2,0,1)
        Y,D,DD=harmonics(m,N);dot=lambda c,t:np.sum(c*t,axis=1)
        ur,ut=dot(U,Y),dot(V,D);urs,uts=dot(Up,Y),dot(W,D)
        urt,utt=dot(U,D),dot(V,DD)
        val=np.c_[m*ur-h*ut,h*ur+m*ut,k*(dot(P,Y)+s[:,-1])]
        ds=np.c_[m*urs-h*uts,h*urs+m*uts,k*(dot(Pp,Y)+d[:,-1])]
        dt=np.c_[m*urt-h*ur-h*utt-m*ut,h*urt+m*ur+m*utt-h*ut,k*dot(P,D)]
        return val,m[:,None]*ds-h[:,None]*dt/x[:,None],h[:,None]*ds+m[:,None]*dt/x[:,None]

def traction(v,dz,dr,m,h):
    # Same orientation as outward normal of outer fluid: -e_r.
    sh=dr[:,0]+dz[:,1]
    return np.r_[-k*(2*m*dz[:,0]+h*sh)+m*v[:,2],
                 -k*(m*sh+2*h*dr[:,1])+h*v[:,2]]

class Model(y.Model):
    def __init__(self,order,N):
        super().__init__(order);self.N=N
        mu,r,w,T,S,Ntrace=self.interface;wt=np.tile(w,2)
        self.Kb=self.K+T.T@(wt[:,None]*S)+S.T@(wt[:,None]*T)-self.gamma*T.T@(wt[:,None]*T)
        self.Db=self.D+y.B0(self.P,RI,mu).T@(w[:,None]*Ntrace)
        Y,D,_=harmonics(mu,N);Y=np.c_[np.full(len(mu),1/np.sqrt(4*np.pi)),Y]
        L=np.arange(1,N+1)*np.arange(2,N+2)
        B=np.block([[-mu[:,None]*Y,-r[:,None]*D/np.sqrt(L)],
                    [-r[:,None]*Y,mu[:,None]*D/np.sqrt(L)]])
        self.B=B;self.wt=wt;self.Gram=B.T@(wt[:,None]*B)
        self.Bm=B.T@(wt[:,None]*T);self.nm=2*N+1
        C=np.eye(2*N)*100
        # Inner amplitude maps: exact analytical basis, no nodal interpolation.
        v,dz,dr=(np.stack([a.exact(RI*mu,RI*r,c)[j] for c in C],axis=-1) for j in range(3))
        self.inner_trace=B.T@(wt[:,None]*np.concatenate([v[:,0],v[:,1]]))
        tr=np.column_stack([traction(v[:,:,i],dz[:,:,i],dr[:,:,i],mu,r) for i in range(2*N)])
        self.inner_traction=solve(self.Gram,B.T@(wt[:,None]*tr))
        # Recover full analytic volume action from Y's boundary-subtracted KL.
        KLfull=self.KL+T.T@(wt[:,None]*tr[:,:10])
        R=self.R;PP=self.PP;nv=R.shape[1];np_=PP.shape[1]
        H=R.T@self.Kb@R;G=-R.T@self.Db.T@PP
        Bv=self.Bm@R
        lm=np.block([[H,G],[G.T,np.zeros((np_,np_))]])
        cm=np.vstack((R.T@(KLfull-self.Kb@self.Lo)+
                       (R.T@self.Db.T@np.ones(self.n))[:,None]*self.lpmean,
                      PP.T@(-self.DL+self.Db@self.Lo)))
        # outer c from original extraction; inner d from physical traction.
        # unknown ordering: outer velocity, pressure, c, total lambda, d.
        m=nv+np_;nm=self.nm;nd=2*N
        self.mat_dual=np.block([
          [lm,cm,np.vstack((-Bv.T,np.zeros((np_,nm)))),np.zeros((m,nd))],
          [self.Xres,self.Xlo,np.zeros((10,nm+nd))],
          [np.c_[Bv,np.zeros((nm,np_))],self.inner_trace[:,:10]-self.Bm@self.Lo,
           np.zeros((nm,nm)),-self.inner_trace],
          [np.zeros((nd,m+10)),np.c_[np.zeros(nd),np.eye(nd)],-self.inner_traction[1:]]
        ])
        self.body=np.zeros(nv);self.set_lift(None)
    def set_lift(self,lift):
        self.lift=lift;self.target=np.zeros(self.nm);self.raw_target=np.zeros(10);self.targ_tr=np.zeros(self.nm)
        if lift is None:return
        mu,r,w,T,S,Ntrace=self.interface
        v,dz,dr=lift.eval(RI*mu,RI*r)
        self.target=self.B.T@(self.wt*np.r_[v[:,0],v[:,1]])
        self.targ_tr=solve(self.Gram,self.B.T@(self.wt*traction(v,dz,dr,mu,r)))
        q,wq=a.sp.split_rule(32).T;pv=lift.eval(Q*q,Q*np.sqrt(1-q*q))[0]
        self.raw_target=a.sp.raw_from_rule(q,wq,*pv.T)
    def setup(self,outer,cref=None,live=True):
        if not live:raise ValueError('requires live outer extraction')
        o=self.Ro@outer[self.outerids];R=self.R;PP=self.PP
        rhs=np.r_[self.body-R.T@self.Kb@o,PP.T@self.Db@o,
                  self.raw_target-self.X[:,:2*self.n]@o,
                  self.target-self.Bm@o,self.targ_tr[1:]]
        return o,self.mat_dual.copy(),rhs
    def state(self,x,o,cref,live):
        self.d=x[-2*self.N:].copy()*100
        self.last_lambda=x[-(2*self.N+self.nm):-2*self.N].copy()
        return super().state(x[:-(2*self.N+self.nm)],o,cref,live)
    def nonlinear(self,u,p,c,cref=None,jac=False,live=True):
        result=super().nonlinear(u,p,c,cref,jac,live)
        m=self.nm+2*self.N
        if not jac:return np.r_[result,np.zeros(m)]
        f,J=result
        return np.r_[f,np.zeros(m)],np.pad(J,((0,m),(0,m)))
    def inner(self,state,zp,rp):
        val,dz,dr=a.exact(zp,rp,self.d)
        if self.lift is not None:
            v,b,c=self.lift.eval(zp,rp);val+=v;dz+=b;dr+=c
        # constant inner pressure aligns the mean total multiplier.
        # normal basis = -e_r Y00; stress from pressure constant has -p times this basis/Y00.
        val[:,2]+=(self.inner_traction[0]@(self.d/100)+self.targ_tr[0]-self.last_lambda[0])/np.sqrt(4*np.pi)
        return val,dz,dr

def metrics(M,s,bf=None):
    mu,w=y.ring(RI,64);h=np.sqrt(1-mu*mu)
    ov,oz,orr=M.sample(s,RI*mu,RI*h);iv,iz,irr=M.inner(s,RI*mu,RI*h)
    tr=traction(ov-iv,oz-iz,orr-irr,mu,h);n=len(mu)
    c=s[2];d=M.d.copy()
    mt=M.inner_traction@(d/100)+M.targ_tr
    mt[0]=M.last_lambda[0] # mean pressure gauge alignment
    q,wq=a.sp.split_rule(32).T;qh=np.sqrt(1-q*q)
    shell=M.sample(s,Q*q,Q*qh)[0]
    pv=np.zeros_like(shell) if M.lift is None else M.lift.eval(Q*q,Q*qh)[0]
    cc=a.sp.raw_from_rule(q,wq,*(shell-pv).T)
    hold=M.inner(s,Q*q,Q*qh)[0]
    # continuation to extraction is diagnostic only, not part of physical domain.
    ss=vol=0.
    for ids,B,Z,R,rat,wt,zp,rp,L,Lz,Lr in M.parts:
        u,p,c=s;n0=M.n
        v=np.c_[B@u[ids],B@u[n0+ids],B@p[ids]]+L@(c/100)
        dz=np.c_[Z@u[ids],Z@u[n0+ids],Z@p[ids]]+Lz@(c/100)
        dr=np.c_[R@u[ids],R@u[n0+ids],R@p[ids]]+Lr@(c/100)
        div=dz[:,0]+dr[:,1]+v[:,1]/rp
        ss+=wt@(div*div);vol+=wt.sum()
    out=dict(outer_coeff=c.tolist(),inner_coeff=d.tolist(),
      outer_extraction_relative=norm(cc-c)/max(norm(c),1e-30),
      inner_vs_outer_extraction_relative=norm(d[:10]-cc)/max(norm(cc),1e-30),
      interface_velocity_RMS=rms(ov[:,:2]-iv[:,:2],w),
      interface_total_traction_RMS_Pa=rms(np.c_[tr[:n],tr[n:]],w),
      interface_weak_traction_modal_residual_Pa=norm(mt-M.last_lambda),
      interface_normal_flux_dimensionless=float(w@(mu*ov[:,0]+h*ov[:,1])),
      outer_divergence_RMS_s_inv=float(np.sqrt(ss/vol)/A),
      extraction_continuation_normal_RMS=float(np.sqrt(np.average((q*(shell[:,0]-hold[:,0])+qh*(shell[:,1]-hold[:,1]))**2,weights=wq))),
      extraction_continuation_velocity_RMS=rms(shell[:,:2]-hold[:,:2],wq))
    m,r,w0,T,_,_=M.interface
    jump=M.Bm@s[0]+M.inner_trace[:,:10]@(c/100)-M.inner_trace@(d/100)-M.target
    out['mortar_residual']=norm(jump)
    # Pressure and wall stresses evaluated from actual inner coefficient and lift.
    if bf is not None:
        with np.load(bf) as b:
            mu,w,wall=b['mu'],b['w'],b['wall'];h=np.sqrt(1-mu*mu)
            vv,dz,dr=M.inner(s,mu,h)
            pp=vv[:,2]-np.average(vv[:,2],weights=w)
            # physical traction in solid-to-fluid convention, gauge-free.
            vv=vv.copy();vv[:,2]=pp
            tr=-traction(vv,dz,dr,mu,h);nn=len(mu)
            tn=mu*tr[:nn]+h*tr[nn:];tt=-h*tr[:nn]+mu*tr[nn:]
            rw,_=a.sp.wall_values(wall,mu,w/w.sum())
            out['wall_pressure_BF_relative']=a.rms(pp-rw[:,2],w)/a.rms(rw[:,2],w)
            out['wall_traction_BF_relative']=float(np.sqrt(np.average((tn-rw[:,4])**2+(tt-rw[:,3])**2,weights=w)/np.average(rw[:,3]**2+rw[:,4]**2,weights=w)))
            grid,data,valid=b['grid'],b['data'],b['valid'];g=grid[valid&(grid[:,3]==1)];ref=data[valid&(grid[:,3]==1),:2]
            sel=np.hypot(*g[:,:2].T)<RI;pred=np.zeros_like(ref)
            pred[sel]=M.inner(s,*g[sel,:2].T)[0][:,:2];pred[~sel]=M.sample(s,*g[~sel,:2].T)[0][:,:2]
            out['hybrid_near_wall_BF_relative']=rms(pred-ref,g[:,2])/rms(ref,g[:,2])
    return out

def poly(zp,rp):
    # Independent continuum nonzero correction; u and grad u vanish at RI;
    # u and p vanish at Q, so exact outer extraction remains c.
    from numpy.polynomial import Polynomial
    t=zp*zp+rp*rp
    f=1e-6*Polynomial([-RI**2,1.])**3*Polynomial([-Q**2,1.])**2
    h,h1,h2,h3=(f.deriv(i)(t) for i in range(4))
    uz=2*h+2*rp*rp*h1;ur=-2*zp*rp*h1
    g=1e-4*Polynomial([-RI**2,1.])*Polynomial([-Q**2,1.])
    p=zp*g(t)
    lapz=20*h1+(8*t+28*rp*rp)*h2+8*rp*rp*t*h3
    lapr=-28*zp*rp*h2-8*zp*rp*t*h3
    force=np.c_[g(t)+2*zp*zp*g.deriv()(t)-k*lapz,2*zp*rp*g.deriv()(t)-k*lapr]
    return np.c_[uz,ur,p],force

def test(M,c):
    P=M.P;v=np.zeros((P.n,3));v[P.outer]=a.exact(*P.xy[P.outer].T,c)[0]
    results={}
    for name in ('exact','nonzero'):
        M.set_lift(None);M.body[:]=0
        vv=v.copy()
        if name=='nonzero':
            vv[P.outer]+=poly(*P.xy[P.outer].T)[0]
            load=np.zeros(2*M.n)
            for ids,B,Z,R,rat,w,zp,rp,L,Lz,Lr in M.parts:
                f=poly(zp,rp)[1]
                load[np.r_[ids,M.n+ids]]+=np.r_[B.T@(w*f[:,0]),B.T@(w*f[:,1])]
            M.body=M.R.T@load
        s,info=M.solve_case(np.r_[vv[:,0],vv[:,1]],c,True,False)
        if s is None:raise RuntimeError(info)
        zz,rr=a.tensor(np.linspace(-1.95,1.95,41),np.linspace(.04,1.95,23));sel=np.hypot(zz,rr)>RI+.01;zz=zz[sel];rr=rr[sel]
        pred=M.sample(s,zz,rr)[0];ref=a.exact(zz,rr,c)[0]
        if name=='nonzero':ref+=poly(zz,rr)[0]
        info.update(metrics(M,s))
        info.update(velocity_relative=norm(pred[:,:2]-ref[:,:2])/norm(ref[:,:2]),
          inner_coefficient_relative=norm(M.d-np.pad(c,(0,2*M.N-10)))/norm(c),
          outer_coefficient_relative=norm(s[2]-c)/norm(c),
          pressure_RMS=float(np.std(pred[:,2]-ref[:,2])))
        if name=='nonzero':
            corr=poly(zz,rr)[0][:,:2]
            info['correction_amplitude_relative']=norm(corr)/norm(ref[:,:2])
            info['velocity_error_relative_to_correction']=norm(pred[:,:2]-ref[:,:2])/norm(corr)
        if name=='exact':
            assert info['velocity_relative']<1e-8 and info['inner_coefficient_relative']<1e-8,info
        results[name]=info
    M.body[:]=0
    return results

def run(args):
    src,_,bf,com=y.verify.verify_base(args.base)
    args.out.mkdir(parents=True,exist_ok=False)
    M=Model(args.order,args.modes);P=M.P
    report=dict(scope=__doc__,order=args.order,modes=args.modes,raw_SEM_wall_defined=False,
                tests=test(M,com[20000]),cases={},source_history=[])
    def save():dump(args.out/'report.json',report)
    save();print('tests',report['tests'],flush=True)
    f=a.sp.Field(src/'set0.f00002');base=f.affine_sample(P.xy)[:,:3]
    corrected,fl=z.compatible(P,base);report['flux']=fl
    outer=np.r_[corrected[:,0],corrected[:,1]]
    ri=np.linspace(1,RI,args.rings);ro=np.linspace(RI,Q,args.rings)
    fi=project(lambda zp,rp,inner:P.sample(base,zp,rp),ri,True,M.N)
    fo=project(lambda zp,rp,inner:P.sample(base,zp,rp),ro,False,M.N)
    def evaluate(name,lift):
        M.set_lift(lift);s,info=M.solve_case(outer,None,True,True)
        if s is None:raise RuntimeError(info)
        info.update(metrics(M,s,bf));report['cases'][name]=info
        np.savez_compressed(args.out/(name+'.npz'),residual_u=s[0],residual_p=s[1],outer_coeff=s[2],
           inner_coeff=M.d,traction=M.last_lambda,ri=ri,ro=ro,fi=fi,fo=fo)
        save();print(name,info,flush=True)
        return s
    s=evaluate('A0_HOMOGENEOUS',None)
    for i in range(args.iters+1):
        s=evaluate(f'A1_SOURCE_{i:02d}',Lift(ri,ro,fi,fo,M.N))
        def live(zp,rp,inner):return M.inner(s,zp,rp) if inner else M.sample(s,zp,rp)
        ni=project(live,ri,True,M.N);no=project(live,ro,False,M.N)
        err=norm(np.r_[ni-fi,no-fo])/max(norm(np.r_[fi,fo]),1e-30)
        report['source_history'].append(err);save();print('source residual',err,flush=True)
        if err<1e-5 or not np.isfinite(err) or err>10:break
        if report['cases'][f'A1_SOURCE_{i:02d}']['status']!='converged':break
        if i<args.iters:fi=.5*(fi+ni);fo=.5*(fo+no)
    last=report['cases'][list(report['cases'])[-1]]
    report['gate']={'source':err<1e-5,'equation':last['status']=='converged',
      'outer_extraction':last['outer_extraction_relative']<1e-8,
      'physical_inner_matches_extraction':last['inner_vs_outer_extraction_relative']<1e-8,
      'velocity_jump':last['interface_velocity_RMS']<=1e-4,
      'traction_jump':last['interface_total_traction_RMS_Pa']<=.001,
      'pressure':last['wall_pressure_BF_relative']<=.01,
      'traction':last['wall_traction_BF_relative']<=.01,
      'near_wall':last['hybrid_near_wall_BF_relative']<=.005,
      'interface_flux':abs(last['interface_normal_flux_dimensionless'])<1e-10,
      'divergence_nonworse':last['outer_divergence_RMS_s_inv']<=5.275223171019327}
    report['local_gate_pass']=all(report['gate'].values())
    report['production_ready']=False;report['decision']='LOCAL_TWO_SIDED_COMPARATOR_ONLY'
    save()
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=32);p.add_argument('--order',type=int,default=32)
    p.add_argument('--modes',type=int,choices=[5,8],default=5);p.add_argument('--rings',type=int,default=33)
    p.add_argument('--iters',type=int,default=20)
    args=p.parse_args()
    if args.rings<5 or args.iters<0:raise ValueError('invalid settings')
    with threadpool_limits(limits=args.threads):run(args)
