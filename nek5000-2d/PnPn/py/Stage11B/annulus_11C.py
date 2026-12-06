#!/usr/bin/env python3
"""11C: independent axisymmetric spherical annulus Navier–Stokes BVP.
Dirichlet velocity at outer sphere; no-slip at particle; modal radial PDE.
BF boundary mode is a diagnostic oracle only. Not a background SEM solver.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.interpolate import BarycentricInterpolator,CubicSpline
from scipy.linalg import lu_factor,lu_solve
from scipy.integrate import solve_ivp
from threadpoolctl import threadpool_limits
import interface_11A as m
from audit_11A import modal
a,y,z,A,k,Q=m.a,m.y,m.z,m.A,m.k,m.Q
norm=m.norm
def rms(v,w):
    v=np.asarray(v);return float(np.sqrt(np.average(v*v if v.ndim==1 else np.sum(v*v,axis=1),weights=w)))
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def shell_rule(R,n=48):
    edges=[-1.,0.,1.]
    for j in range(1,int(np.ceil(R))):
        if j<R:
            edges.extend([-j/R,j/R,-np.sqrt(1-(j/R)**2),np.sqrt(1-(j/R)**2)])
    edges=np.unique(edges)
    q,w=np.polynomial.legendre.leggauss(n)
    return np.concatenate([.5*(b+a)+.5*(b-a)*q for a,b in zip(edges[:-1],edges[1:])]),np.concatenate([.5*(b-a)*w for a,b in zip(edges[:-1],edges[1:])])
def modes(zz,rr,v,w,N):
    x=np.hypot(zz,rr);mu=zz/x;h=rr/x;w=w/w.sum()*2
    Y,D,_=m.harmonics(mu,N);L=np.arange(1,N+1)*np.arange(2,N+2)
    ur=mu*v[:,0]+h*v[:,1];ut=-h*v[:,0]+mu*v[:,1]
    U=2*np.pi*Y.T@(w*ur);V=2*np.pi*D.T@(w*ut)/L
    pr=np.c_[mu*(Y@U)-h*(D@V),h*(Y@U)+mu*(D@V)]
    return U,V,{'removed_mean_radial_velocity':float(np.average(ur,weights=w)),
      'boundary_velocity_truncation_RMS':rms(v[:,:2]-pr,w),
      'boundary_velocity_RMS':rms(v[:,:2],w)}
class Annulus:
    def __init__(self,R,N,nr,nang=64):
        self.R,self.N,self.nr=R,N,nr
        self.r=1+(R-1)*(1-np.cos(np.linspace(0,np.pi,nr)))/2
        self.D=BarycentricInterpolator(self.r,np.eye(nr),axis=0).derivative(self.r)
        self.mu,self.w=np.polynomial.legendre.leggauss(nang)
        self.h=np.sqrt(1-self.mu**2)
        self.Y,self.Yt,self.Ytt=m.harmonics(self.mu,N);self.L=np.arange(1,N+1)*np.arange(2,N+2)
        self.lu=[];n=nr
        x=1+(R-1)*(np.polynomial.legendre.leggauss(n-1)[0]+1)/2
        interp=BarycentricInterpolator(self.r,np.eye(n),axis=0)
        B=interp(x);D=interp.derivative(x);Z=np.zeros_like(B);self.B=B
        bc=np.zeros((4,4*n));bc[0,0]=1;bc[1,n-1]=1;bc[2,n]=1;bc[3,2*n-1]=1
        for L in self.L:
            mat=np.block([[D+2/x[:,None]*B,-L/x[:,None]*B,Z,Z],
              [Z,D,-B,Z],
              [2/x[:,None]**2*B,-L/x[:,None]**2*B,D+2/x[:,None]*B,-B/x[:,None]],
              [L/x[:,None]**2*B,-L/x[:,None]**2*B,-L/x[:,None]*B,D]])
            self.lu.append(lu_factor(np.vstack((mat,bc))))
    def linear(self,Ub,Vb,source):
        n=self.nr;N=self.N;s=np.zeros((n,N,4))
        for i in range(N):
            f=np.r_[np.zeros(2*(n-1)),self.B@source[:,N+i],-self.B@source[:,i],0,Ub[i],0,Vb[i]]
            s[:,i,:]=lu_solve(self.lu[i],f).reshape(4,n).T
        # n=0 radial velocity is identically zero, pressure is fixed at wall.
        sp=CubicSpline(self.r,-source[:,-1]).antiderivative()
        return s,sp(self.r)-sp(1)
    def states(self,s,p0,source,r):
        interp=BarycentricInterpolator(self.r,s,axis=0);ip=BarycentricInterpolator(self.r,p0)
        return interp(r),interp.derivative(r),ip(r),ip.derivative(r)
    def values(self,s,p0,zz,rr):
        x=np.hypot(zz,rr);mu=zz/x;h=rr/x;Y,D,DD=m.harmonics(mu,self.N)
        S,Ds,P0,DP0=self.states(s,p0,None,x)
        U,V,W,P=S.transpose(2,0,1);Up,Vp,Wp,Pp=Ds.transpose(2,0,1)
        dot=lambda v,w:np.sum(v*w,axis=1)
        ur,ut=dot(U,Y),dot(V,D);urs,uts=dot(Up,Y),dot(Vp,D)
        urt,utt=dot(U,D),dot(V,DD)
        val=np.c_[mu*ur-h*ut,h*ur+mu*ut,k*(dot(P,Y)+P0)]
        ds=np.c_[mu*urs-h*uts,h*urs+mu*uts,k*(dot(Pp,Y)+DP0)]
        dt=np.c_[mu*urt-h*ur-h*utt-mu*ut,h*urt+mu*ur+mu*utt-h*ut,k*dot(P,D)]
        return val,mu[:,None]*ds-h[:,None]*dt/x[:,None],h[:,None]*ds+mu[:,None]*dt/x[:,None]
    def source(self,s,p0):
        # at collocation nodes: avoid interpolation to evaluate derivatives
        N=self.N;Y,D,DD=self.Y,self.Yt,self.Ytt;mu=self.mu;h=self.h
        ds=np.einsum('ij,jkl->ikl',self.D,s)
        U,V,W,P=s.transpose(2,0,1);Up,Vp,Wp,Pp=ds.transpose(2,0,1)
        ur=U@Y.T;ut=V@D.T;urs=Up@Y.T;uts=Vp@D.T;urt=U@D.T;utt=V@DD.T
        # spherical material acceleration (no swirl)
        fr=ur*urs+(ut*urt-ut**2)/self.r[:,None]
        ft=ur*uts+(ut*utt+ur*ut)/self.r[:,None]
        return np.c_[2*np.pi*(fr*self.w)@Y/k,2*np.pi*(ft*self.w)@D/self.L/k,(fr@self.w)/2/k]
    def ode_defect(self,s,source):
        d=np.einsum('ij,jkl->ikl',self.D,s)
        U,V,W,P=s.transpose(2,0,1);r=self.r[:,None];L=self.L
        rhs=np.stack(((L*V-2*U)/r,W,source[:,self.N:2*self.N]+P/r-2*W/r+(L*V-2*U)/r**2,
                       L*(W/r+(V-U)/r**2)-source[:,:self.N]),axis=-1)
        # evaluate all rows, including four dropped endpoints
        return {'relative_all':norm(d-rhs)/max(norm(rhs),1e-30),
          'max_all':float(np.max(abs(d-rhs))),
          'max_interior':float(np.max(abs((d-rhs)[1:-1])))}
    def solve_homotopy(self,Ub,Vb):
        from scipy.optimize import root
        f=np.zeros((self.nr,2*self.N+1))
        eta=0.;step=.125;history=[]
        while eta<1-1e-14:
            target=min(1.,eta+step)
            def residual(x):
                v=x.reshape(f.shape);s,p0=self.linear(Ub,Vb,v)
                return (v-target*self.source(s,p0)).ravel()
            opt=root(residual,f.ravel(),method='krylov',
                     options={'fatol':1e-8,'maxiter':60,'jac_options':{'inner_maxiter':100}})
            v=opt.x.reshape(f.shape);rr=norm(residual(opt.x))/max(norm(v),1e-30)
            history.append({'eta':target,'relative':rr,'success':bool(opt.success),'nfev':int(opt.nfev)})
            if np.isfinite(rr) and rr<1e-8:
                f=v;eta=target;step=min(.25,step*1.5)
            else:
                step*=.5
                if step<1/128:break
        s,p0=self.linear(Ub,Vb,f);err=norm(f-self.source(s,p0))/max(norm(self.source(s,p0)),1e-30)
        return s,p0,f,[err],history,eta
    def solve(self,Ub,Vb,maxit=100):
        f=np.zeros((self.nr,2*self.N+1));history=[]
        for i in range(maxit+1):
            s,p0=self.linear(Ub,Vb,f)
            fs=self.source(s,p0);err=norm(fs-f)/max(norm(fs),1e-30);history.append(err)
            if err<1e-9 or not np.isfinite(err) or np.max(abs(s))>1e8:break
            f=.5*(f+fs)
        return s,p0,f,history
def independent_defect(M,s,p0,f):
    # Evaluate full (not merely projected) continuum momentum in spherical components.
    # For retained velocity modes the linear viscous/pressure part is analytic in
    # angle. Higher angular residual is the unresolved actual convection.
    x=1+(M.R-1)*(np.polynomial.legendre.leggauss(2*M.nr)[0]+1)/2
    mu,w=np.polynomial.legendre.leggauss(96)
    Y,T,TT=m.harmonics(mu,M.N);L=M.L
    ip=BarycentricInterpolator(M.r,s,axis=0)
    S=ip(x);Ds=ip.derivative(x);D2=ip.derivative(x,2)
    U,V,W,P=S.transpose(2,0,1);Up,Vp,Wp,Pp=Ds.transpose(2,0,1)
    U2,V2=D2[:,:,:2].transpose(2,0,1)
    x=x[:,None]
    ur=U@Y.T;ut=V@T.T;urs=Up@Y.T;uts=Vp@T.T
    urt=U@T.T;utt=V@TT.T
    fr=ur*urs+(ut*urt-ut**2)/x
    ft=ur*uts+(ut*utt+ur*ut)/x
    # vector Laplacian in spherical coordinates, no swirl
    lr=U2+2*Up/x-(L+2)*U/x**2+2*L*V/x**2
    lt=V2+2*Vp/x-L*V/x**2+2*U/x**2
    pmean=BarycentricInterpolator(M.r,p0).derivative(x[:,0])
    mr=fr+k*((Pp-lr)@Y.T+pmean[:,None])
    mt=ft+k*((P/x-lt)@T.T)
    div=((Up+(2*U-L*V)/x)@Y.T)/A
    wr=np.polynomial.legendre.leggauss(2*M.nr)[1]*x[:,0]**2
    weights=wr[:,None]*w
    rms2=lambda u:float(np.sqrt(np.sum(weights*u*u)/weights.sum()))
    return {'momentum_acceleration_RMS_m_s2':float(np.hypot(rms2(mr),rms2(mt))/A),
        'convection_acceleration_RMS_m_s2':float(np.hypot(rms2(fr),rms2(ft))/A),
        'physical_divergence_RMS_s_inv':rms2(div)}

def test(M,c):
    N=M.N
    c=np.pad(c,(0,2*N-len(c)))
    sample=lambda zz,rr:a.exact(zz,rr,c)
    ref=np.array([modal(sample,r,N,order=64)[:4*N].reshape(N,4) for r in M.r])
    s,p0=M.linear(ref[-1,:,0],ref[-1,:,1],np.zeros((M.nr,2*N+1)))
    err=norm(s-ref)/norm(ref);return {'lamb_state_relative':err,'ode':M.ode_defect(s,np.zeros((M.nr,2*N+1)))}
def metrics(M,s,p0,f,bf,c):
    with np.load(bf) as b:
        mu,w,wall=b['mu'],b['w'],b['wall'];h=np.sqrt(1-mu**2)
        v,dz,dr=M.values(s,p0,mu,h)
        pp=v[:,2]-np.average(v[:,2],weights=w)
        sh=dr[:,0]+dz[:,1]
        tz=k*(2*mu*dz[:,0]+h*sh)-mu*pp
        tr=k*(mu*sh+2*h*dr[:,1])-h*pp
        tn=mu*tz+h*tr;tt=-h*tz+mu*tr
        rw,_=a.sp.wall_values(wall,mu,w/w.sum())
        grid,ref,ok=b['grid'],b['data'],b['valid'];g=grid[ok&(grid[:,3]==1)];r=ref[ok&(grid[:,3]==1)]
        pred=M.values(s,p0,*g[:,:2].T)[0]
        result={'wall_pressure_BF_relative':rms(pp-rw[:,2],w)/rms(rw[:,2],w),
            'wall_traction_BF_relative':float(np.sqrt(np.average((tn-rw[:,4])**2+(tt-rw[:,3])**2,weights=w)/np.average(rw[:,3]**2+rw[:,4]**2,weights=w))),
            'wall_shear_BF_relative':rms(tt-rw[:,3],w)/rms(rw[:,3],w),
            'near_wall_BF_relative':rms(pred[:,:2]-r[:,:2],g[:,2])/rms(r[:,:2],g[:,2]),
            'wall_velocity_RMS':rms(v[:,:2],w),
            'wall_velocity_max':float(np.max(np.linalg.norm(v[:,:2],axis=1)))}
        vq,zq,rq=M.values(s,p0,*g[:,:2].T)
        result['near_wall_divergence_RMS_s_inv']=rms(zq[:,0]+rq[:,1]+vq[:,1]/g[:,1],g[:,2])/A
        # Gauge-free pressure on the actual outer boundary, where BF data exists.
    # Determine wall homogeneous amplitudes from independent wall Cauchy state.
    N=M.N;ref=np.zeros((N,2,2))
    for j in range(2):
        cc=np.zeros(2*N)
        for i in range(N):cc[2*i+j]=100
        sv=modal(lambda z,r:a.exact(z,r,cc),1,N,64)[:4*N].reshape(N,4)
        ref[:,:,j]=sv[:,2:]
    d=np.array([np.linalg.solve(ref[i],s[0,i,2:])*100 for i in range(N)]).ravel()
    # Original scalar products on the actual annulus velocity and pressure
    # after subtracting a zero-wall-state particular solution with the SAME source.
    spl=CubicSpline(M.r,f,axis=0)
    def rhs(x,v):
        U,V,W,P=v[:4*N].reshape(N,4).T;ff=spl(x);L=M.L
        return np.r_[np.stack(((L*V-2*U)/x,W,ff[N:2*N]+P/x-2*W/x+(L*V-2*U)/x**2,L*(W/x+(V-U)/x**2)-ff[:N]),axis=1).ravel(),-ff[-1]]
    sol=solve_ivp(rhs,(1,Q),np.zeros(4*N+1),rtol=1e-11,atol=1e-13,max_step=.001)
    if not sol.success:raise RuntimeError(sol.message)
    mu,w=a.sp.split_rule(32).T;h=np.sqrt(1-mu*mu);Y,D,_=m.harmonics(mu,N)
    U,V,W,P=sol.y[:-1,-1].reshape(N,4).T;ur=Y@U;ut=D@V
    part=np.c_[mu*ur-h*ut,h*ur+mu*ut,k*(Y@P+sol.y[-1,-1])]
    v=M.values(s,p0,Q*mu,Q*h)[0]
    cc=a.sp.raw_from_rule(mu,w,*(v-part).T)
    result.update(inner_wall_coeff=d.tolist(),outer_corrected_coeff=cc.tolist(),
       inner_outer_matching_relative=norm(cc-d[:10])/max(norm(d[:10]),1e-30),
       wall_coeff_change_vs_9R=norm(d[:10]-c)/norm(c),ode=M.ode_defect(s,f))
    return result
def main(args):
    src,_,bf,com=y.verify.verify_base(args.base);args.out.mkdir(parents=True,exist_ok=False)
    P=a.Patch();c=com[20000];field=a.sp.Field(src/'set0.f00002');raw=field.affine_sample(P.xy)[:,:3]
    out={'scope':__doc__,'cases':{}}
    with np.load(bf) as b:
        g=b['grid'];ok=b['valid'];data=b['data'];rad=np.hypot(*g[:,:2].T)
        # exact stored BF rings just outside q and at the edge of the extraction region.
        rings=([] if args.only_extra else [float(np.min(rad[g[:,3]==2])),float(np.max(rad[g[:,3]==2]))])+args.extra_radius
        for R in rings:
            idx=ok&(np.abs(rad-R)<1e-11)&(g[:,3]==2)
            for N in args.modes:
                M=Annulus(R,N,args.nr)
                testres=test(M,c)
                if testres['lamb_state_relative']>1e-7:raise RuntimeError(testres)
                for source in (['9R','BF_ORACLE'] if idx.any() else ['9R']):
                    if source=='9R':
                        mu,w=shell_rule(R,64);h=np.sqrt(1-mu**2);zz=R*mu;rr=R*h
                        vv=field.affine_sample(np.c_[zz,rr])[:,:3]
                    else:
                        zz,rr=g[idx,:2].T;w=g[idx,2];vv=data[idx,:3]
                    Ub,Vb,bd=modes(zz,rr,vv,w,N)
                    hom=[];eta=1.
                    if R>=1.4:s,p0,f,history,hom,eta=M.solve_homotopy(Ub,Vb)
                    else:s,p0,f,history=M.solve(Ub,Vb,args.iters)
                    met=metrics(M,s,p0,f,bf,c) if history[-1]<1e-7 else {'status':'nonconverged_no_physical_claim'}
                    met['homotopy_history']=hom;met['homotopy_final_eta']=eta
                    if history[-1]<1e-7 and source=='9R':
                        mu,w=shell_rule(R,64);h=np.sqrt(1-mu*mu)
                        zz,rr=R*mu,R*h
                        bval=field.affine_sample(np.c_[zz,rr])
                        v,dz,dr=M.values(s,p0,zz,rr)
                        # field columns: uz,ur,p,duz/dz,duz/dr,dur/dz,dur/dr.
                        bdz=np.c_[bval[:,3]*A,bval[:,5]*A,np.zeros(len(mu))]
                        bdr=np.c_[bval[:,4]*A,bval[:,6]*A,np.zeros(len(mu))]
                        diff=v-bval[:,:3];diff[:,2]-=np.average(diff[:,2],weights=w)
                        tr=m.traction(diff,dz-bdz,dr-bdr,mu,h)
                        met['actual_SEM_interface_velocity_jump_RMS']=rms(diff[:,:2],w)
                        met['actual_SEM_interface_gaugefree_traction_jump_RMS_Pa']=rms(np.c_[tr[:len(mu)],tr[len(mu):]],w)
                        met['actual_SEM_interface_pressure_jump_RMS_Pa']=rms(diff[:,2],w)
                        met['raw_SEM_wall_unchanged']=True
                    met.update(independent_full_PDE=independent_defect(M,s,p0,f),boundary=bd,source_iterations=len(history),source_residual=history[-1],history=history,
                               test=testres,R=R,N=N,nr=args.nr)
                    name=f'{source}_R{R:.6f}_N{N}'
                    out['cases'][name]=met
                    np.savez_compressed(args.out/(name+'.npz'),rad=M.r,state=s,p0=p0,source=f)
                    dump(args.out/'report.json',out);print(name,met,flush=True)
    out['production_ready']=False;dump(args.out/'report.json',out)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=32);p.add_argument('--nr',type=int,default=33);p.add_argument('--modes',nargs='+',type=int,default=[5,12]);p.add_argument('--iters',type=int,default=100);p.add_argument('--extra-radius',nargs='*',type=float,default=[]);p.add_argument('--only-extra',action='store_true')
    args=p.parse_args()
    with threadpool_limits(limits=args.threads):main(args)
