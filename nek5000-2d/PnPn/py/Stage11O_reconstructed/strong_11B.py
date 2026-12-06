#!/usr/bin/env python3
"""11B: constrained strong-residual spectral-element interface comparator.
Not Nek5000 MPI; no BF values in the equations. Common Lamb coefficient.
Physical stress is constitutive (not an independent stress variable).
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.linalg import qr, solve, lstsq
from threadpoolctl import threadpool_limits
import interface_11A as m
a,y,z,A,k,RI,Q=m.a,m.y,m.z,m.A,m.k,m.RI,m.Q
norm=m.norm
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def tensor(x,r):return a.tensor(x,r)
def maps(M,outer):
    n=M.n;nv=M.R.shape[1];np_=M.PP.shape[1];d=nv+np_+10
    U=np.c_[M.R,np.zeros((2*n,np_)),-M.Lo]
    P=np.c_[np.zeros((n,nv)),M.PP,-np.ones((n,1))*M.lpmean[None,:]]
    u0=M.Ro@outer[M.outerids]
    return U,P,u0
def second(e,z,r):
    X,R=e['X'],e['R']
    f=lambda x,y:np.einsum('qi,qj->qij',x,y).reshape(len(z),81)
    return f(X.derivative(z,2),R(r)),f(X.derivative(z),R.derivative(r)),f(X(z),R.derivative(r,2))
class Solver:
    def __init__(self,M,outer,quad,weak=False):
        self.M=M;self.U,self.P,self.u0=maps(M,outer);self.n=M.n;self.d=self.U.shape[1]
        self.parts=[];self.linear=[];self.offset=[];self.divrows=0
        n=self.n;U=self.U;P=self.P;u0=self.u0
        for e in M.P.els:
            zz,rr,w=y.split(e,RI,quad);B,Z,R=M.P.basis(e,zz,rr);ZZ,ZR,RR=second(e,zz,rr)
            ids=e['ids'];j=ids+n;h=rr[:,None];wv=np.sqrt(w)[:,None]
            ua,va=U[ids],U[j];pa=P[ids];u00,v00=u0[ids],u0[j]
            # Constitutive stress divergence (axisymmetric) and pressure gradient.
            az=2*ZZ+RR+R/h;cross=ZR+Z/h
            ar=ZZ+2*RR+2*(R/h-B/h**2)
            fz=-az@ua-cross@va+Z@pa/k
            fr=-ZR@ua-ar@va+R@pa/k
            div=Z@ua+(R+B/h)@va
            offz=-az@u00-cross@v00;offr=-ZR@u00-ar@v00;offd=Z@u00+(R+B/h)@v00
            # Total velocities and derivatives, including exact homogeneous Lamb.
            L,Lz,Lr=y.analytical(zz,rr)
            def total(D,an):
                x=np.stack((D@ua,D@va),axis=1)
                x[:,:,-10:]+=an[:,:2]
                return x,np.c_[D@u00,D@v00]
            V,v0=total(B,L);Dz,dz0=total(Z,Lz);Dr,dr0=total(R,Lr)
            self.parts.append((V,v0,Dz,dz0,Dr,dr0,wv,zz,rr))
            self.linear.append(np.vstack((wv*fz,wv*fr,wv*div)))
            self.offset.append(np.r_[wv[:,0]*offz,wv[:,0]*offr,wv[:,0]*offd])
        # Distributional momentum: account for stress jumps across element faces.
        # Faces are split at circle/edge crossings; no pressure jump for C0 p.
        faces=[]
        for e in M.P.els:
            for axis in (0,1):
                i,j=e['i'],e['j']
                if (axis==0 and i==3) or (axis==1 and j==1):continue
                other=next(b for b in M.P.els if b['i']==i+(axis==0) and b['j']==j+(axis==1))
                if axis==0:
                    fixed=e['x'][-1];lo=e['r'][0];hi=e['r'][-1]
                    if abs(fixed)<RI:lo=max(lo,np.sqrt(RI**2-fixed**2))
                    ranges=[(lo,hi)] if hi>lo else []
                else:
                    fixed=e['r'][-1];lo=e['x'][0];hi=e['x'][-1]
                    if fixed>=RI:ranges=[(lo,hi)]
                    else:
                        rcut=np.sqrt(RI**2-fixed**2)
                        ranges=[(l,h) for l,h in [(lo,min(hi,-rcut)),(max(lo,rcut),hi)] if h>l]
                for lo,hi in ranges:
                    t,w=a.grid(quad,lo,hi)
                    zz,rr=(np.full_like(t,fixed),t) if axis==0 else (t,np.full_like(t,fixed))
                    def tr(e):
                        B,Z,R=M.P.basis(e,zz,rr);i=e['ids'];j=i+n
                        if axis==0:
                            return np.stack((2*Z@U[i]-B@P[i]/k,R@U[i]+Z@U[j])),np.stack((2*Z@u0[i],R@u0[i]+Z@u0[j]))
                        return np.stack((R@U[i]+Z@U[j],2*R@U[j]-B@P[i]/k)),np.stack((R@u0[i]+Z@u0[j],2*R@u0[j]))
                    l,b=tr(e);r,c=tr(other);ww=np.sqrt(w*rr)
                    faces.append(((l-r)*ww[None,:,None],(b-c)*ww[None,:]))
        self.A=np.vstack(self.linear+[v[0].reshape(-1,self.d) for v in faces])
        self.b=np.concatenate(self.offset+[v[1].ravel() for v in faces])
        self.nvol=sum(len(v) for v in self.offset)
        # Equality constraints: extraction, velocity moments, actual strong traction moments.
        mu,r,w,T,S,Ntrace=M.interface;B=y.B0(M.P,RI,mu)
        # S is viscous traction with normal -e_r. Pressure traction = -p*n.
        Ptrace=np.vstack((mu[:,None]*B,r[:,None]*B))
        projection=M.B.T*M.wt
        self.C=np.vstack((np.c_[M.Xres,M.Xlo],projection@T@U,
                           (projection@(S@U+Ptrace@P))[1:]))
        self.C0=np.r_[M.X[:,:2*n]@u0,projection@T@u0,(projection@S@u0)[1:]]
        self.weak=weak
        if weak:
            D=M.PP.T@M.Db
            self.C=np.vstack((self.C,D@U))
            self.C0=np.r_[self.C0,D@u0]
        # Stress residual scaling: physical momentum/k, div in U/a units;
        # face jump stress/k with h=a. No fitting to reference data.
        scale=1/np.maximum(np.linalg.norm(self.A,axis=0),1e-12)
        self.scale=scale
        C=self.C*scale
        self.cs=1/np.maximum(np.linalg.norm(C,axis=1),1e-30)
        C=C*self.cs[:,None]
        q,r=qr(C.T,mode='full')
        self.Z=q[:,len(C):];self.Qc=q[:,:len(C)];self.Rc=r[:len(C)]
        if np.min(abs(np.diag(self.Rc)))<1e-11:raise ValueError('rank deficient constraints')
        self.Az=(self.A*scale)@self.Z
    def constraint(self,lift):
        M=self.M;M.set_lift(lift)
        rhs=np.r_[M.raw_target,M.target,(M.Gram@M.targ_tr)[1:]]
        if self.weak:rhs=np.r_[rhs,np.zeros(M.PP.shape[1])]
        return rhs-self.C0
    def residual(self,x,conv,force=None,jac=False):
        f=self.A@x+self.b
        J=self.A.copy() if jac else None
        off=0
        for V,v0,Dz,dz0,Dr,dr0,w,zz,rr in self.parts:
            n=len(w);val=V@x+v0;dz=Dz@x+dz0;dr=Dr@x+dr0
            if conv:
                adv=val[:,0,None]*dz+val[:,1,None]*dr
                f[off:off+2*n]+=np.r_[w[:,0]*adv[:,0]/k,w[:,0]*adv[:,1]/k]
                if jac:
                    ja=val[:,0,None,None]*Dz+val[:,1,None,None]*Dr+dz[:,:,None]*V[:,0,None,:]+dr[:,:,None]*V[:,1,None,:]
                    J[off:off+2*n]+=np.vstack((w*ja[:,0]/k,w*ja[:,1]/k))
            if force is not None:
                v=force(zz,rr);f[off:off+2*n]-=np.r_[w[:,0]*v[:,0]/k,w[:,0]*v[:,1]/k]
            off+=3*n
        return (f,J) if jac else f
    def solve(self,lift,conv=True,force=None,start=None,iters=12):
        rhs=self.constraint(lift);s=self.scale;Z=self.Z
        x0=self.Qc@solve(self.Rc.T,self.cs*rhs)
        offset=s*x0
        AZ=self.Az
        f0=self.residual(offset,False,force)
        # Orthogonal QR least-squares, not normal equations.
        v,_,rank,_=lstsq(AZ,-f0,cond=1e-12,lapack_driver='gelsy')
        if rank!=AZ.shape[1]:raise RuntimeError(f'LS rank {rank}/{AZ.shape[1]}')
        if start is not None:v=Z.T@(start/s-x0)
        x=offset+s*(Z@v)
        hist=[]
        for _ in range(iters if conv else 0):
            f,J=self.residual(x,conv,force,True);Jz=(J*s)@Z
            dv,_,r,_=lstsq(Jz,-f,cond=1e-12,lapack_driver='gelsy')
            step=1.;old=norm(f);relstep=norm(dv)/max(norm(v),1.)
            hist.append({'residual':old,'relative_step':relstep,'rank':int(r)})
            if relstep<1e-8:break
            while step>=1/128:
                t=x+step*s*(Z@dv)
                if norm(self.residual(t,conv,force))<old:break
                step/=2
            if step<1/128:break
            x=t;v+=step*dv
        f=self.residual(x,conv,force);M=self.M
        u=self.U@x+self.u0;p=self.P@x;c=x[-10:]*100
        state=(u,p,c);M.d=c.copy()
        # align only the mean pressure gauge; no multiplier is asserted.
        mu,r,w,*_=M.interface
        vv,dz,dr=M.sample(state,RI*mu,RI*r)
        mt=M.inner_traction@(c/100)+M.targ_tr
        mt[0]=solve(M.Gram,M.B.T@(M.wt*m.traction(vv,dz,dr,mu,r)))[0]
        M.last_lambda=mt
        metrics=m.metrics(M,state)
        metrics.pop('interface_weak_traction_modal_residual_Pa',None)
        metrics.update(ls_residual=norm(f),constraint_relative=norm(self.C@x-rhs)/max(norm(rhs),1e-30),
                       rank=int(rank),unknowns=self.d,constraints=len(rhs),history=hist,
                       max_abs_residual_nodal_velocity=float(np.max(abs(u))),
                       max_abs_residual_nodal_pressure=float(np.max(abs(p))),
                       face_jump_objective=norm(f[self.nvol:]))
        return state,x,metrics
def main(args):
    src,_,bf,com=y.verify.verify_base(args.base);args.out.mkdir(parents=True,exist_ok=False)
    if args.pressure==8:y.pressure_prolong=lambda P:(np.eye(P.n),P.xy.copy())
    M=m.Model(args.quad,5);P=M.P
    c=com[20000].copy()
    def bf_metrics(s):
        d=m.metrics(M,s,bf);d.pop('interface_weak_traction_modal_residual_Pa',None);return d
    out={'scope':__doc__,'pressure_order':args.pressure,'quad':args.quad,'weak_continuity':args.weak,'seed_start':args.seed_start,'cases':{}}
    def save():dump(args.out/'report.json',out)
    # exact and nonzero Stokes tests; exact outer nodal data.
    for name in ['exact','nonzero']:
        v=np.zeros((P.n,3));v[P.outer]=a.exact(*P.xy[P.outer].T,c)[0]
        if name=='nonzero':v[P.outer]+=m.poly(*P.xy[P.outer].T)[0]
        S=Solver(M,np.r_[v[:,0],v[:,1]],args.quad,args.weak)
        s,x,res=S.solve(None,False,(lambda zz,rr:m.poly(zz,rr)[1]) if name=='nonzero' else None)
        zz,rr=a.tensor(np.linspace(-1.95,1.95,41),np.linspace(.04,1.95,23));sel=np.hypot(zz,rr)>RI+.01;zz=zz[sel];rr=rr[sel]
        ref=a.exact(zz,rr,c)[0];corr=m.poly(zz,rr)[0] if name=='nonzero' else np.zeros_like(ref)
        pred=M.sample(s,zz,rr)[0];ref+=corr
        res.update(velocity_relative=norm(pred[:,:2]-ref[:,:2])/norm(ref[:,:2]),
                   coefficient_relative=norm(s[2]-c)/norm(c),
                   pressure_RMS=float(np.std(pred[:,2]-ref[:,2])))
        if name=='nonzero':res['velocity_error_relative_to_correction']=norm(pred[:,:2]-ref[:,:2])/norm(corr[:,:2])
        out['cases'][name]=res;save();print(name,res,flush=True)
        if name=='exact' and (res['velocity_relative']>1e-8 or res['coefficient_relative']>1e-8):raise RuntimeError('exact test failed')
        del S
    f=a.sp.Field(src/'set0.f00002');base=f.affine_sample(P.xy)[:,:3];v,fl=z.compatible(P,base)
    out['flux']=fl
    S=Solver(M,np.r_[v[:,0],v[:,1]],args.quad,args.weak)
    with np.load(args.seed) as b:
        ri,ro,fi,fo=[b[k].copy() for k in ('ri','ro','fi','fo')]
        c=b['outer_coeff']/100
        xu=lstsq(M.R,b['residual_u']-S.u0+M.Lo@c,lapack_driver='gelsy')[0]
        xp=lstsq(M.PP,b['residual_p']+np.ones(M.n)*(M.lpmean@c),lapack_driver='gelsy')[0]
        x=np.r_[xu,xp,c] if args.seed_start else None
    for i in range(args.updates+1):
        lift=m.Lift(ri,ro,fi,fo,5)
        s,x,res=S.solve(lift,True,start=x,iters=args.iters)
        res.update(bf_metrics(s));M.d=s[2].copy()
        def live(zz,rr,inner):return M.inner(s,zz,rr) if inner else M.sample(s,zz,rr)
        ni=m.project(live,ri,True,5);no=m.project(live,ro,False,5)
        err=norm(np.r_[ni-fi,no-fo])/max(norm(np.r_[fi,fo]),1e-30)
        res['source_relative']=err
        out['cases'][f'actual_{i:02d}']=res;save();print('actual',i,res,flush=True)
        np.savez_compressed(args.out/'last.npz',residual_u=s[0],residual_p=s[1],outer_coeff=s[2],inner_coeff=s[2],ri=ri,ro=ro,fi=fi,fo=fo,x=x)
        if err<1e-5:break
        fi=.5*(fi+ni);fo=.5*(fo+no)
    out['production_ready']=False
    out['gate']={'source':err<1e-5,'pressure':res['wall_pressure_BF_relative']<=.01,'traction':res['wall_traction_BF_relative']<=.01,'near_wall':res['hybrid_near_wall_BF_relative']<=.005,'velocity_jump':res['interface_velocity_RMS']<=1e-4,'traction_jump':res['interface_total_traction_RMS_Pa']<=.001,'divergence_nonworse':res['outer_divergence_RMS_s_inv']<=5.275223171019327,'constraints':res['constraint_relative']<1e-8}
    out['decision']='LOCAL_COMPARATOR_ONLY';save()
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',required=True,type=Path);p.add_argument('--out',required=True,type=Path)
    p.add_argument('--seed',required=True,type=Path);p.add_argument('--pressure',type=int,choices=[6,8],default=6)
    p.add_argument('--quad',type=int,default=16);p.add_argument('--updates',type=int,default=0)
    p.add_argument('--weak',action='store_true');p.add_argument('--seed-start',action='store_true');p.add_argument('--iters',type=int,default=12);p.add_argument('--threads',type=int,default=32)
    args=p.parse_args()
    with threadpool_limits(limits=args.threads):main(args)
