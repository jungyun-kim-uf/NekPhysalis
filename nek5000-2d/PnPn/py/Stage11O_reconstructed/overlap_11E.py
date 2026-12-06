#!/usr/bin/env python3
"""11E: overlapping Schwarz on an element-aligned SEM hole and modal annulus.
No cut elements, ghost extension, pressure pins, or BF data in the coupled solve.
Local steady comparator; NOT a global Nek5000 transient implementation.
"""
import argparse,json
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.optimize import root
from threadpoolctl import threadpool_limits
import dtn_11D as d
from dtn_11D import a,y,k,A,m,rad,norm,rms,dump
class Outer:
    def __init__(self,L,quad,dg=False):
        self.P=P=d.Patch(L);n=P.n;self.dg=dg
        self.els=[e for e in P.els if not (e['j']==0 and e['i'] in (L-1,L))]
        active=np.zeros(n,bool)
        for e in self.els:active[e['ids']]=True
        z,r=P.xy.T
        self.hole=active&((np.isclose(r,1)&(abs(z)<=1+1e-12))|(np.isclose(abs(z),1)&(r<=1+1e-12)))
        self.bound=P.outer|self.hole
        free=np.r_[active&~self.bound,active&~self.bound&~P.axis]
        self.free=np.flatnonzero(free);self.active=active;self.nv=len(self.free)
        self.R=sp.csr_matrix((np.ones(self.nv),(self.free,np.arange(self.nv))),shape=(2*n,self.nv))
        self.pbasis={}
        if dg:
            from scipy.interpolate import BarycentricInterpolator
            for ie,e in enumerate(self.els):
                x,_=a.grid(7,e['x'][0],e['x'][-1]);r,_=a.grid(7,e['r'][0],e['r'][-1])
                self.pbasis[(e['i'],e['j'])]=(np.arange(49*ie,49*(ie+1)),BarycentricInterpolator(x,np.eye(7),axis=0),BarycentricInterpolator(r,np.eye(7),axis=0))
            self.np0=49*len(self.els);self.pkeep=np.arange(self.np0-1);self.np=len(self.pkeep)
        else:
            Z,px=d.pressure(P);z,r=px.T
            keep=~((abs(z)<1-1e-12)&(r<1-1e-12))
            ids=np.flatnonzero(keep);gauge=ids[np.argmax(np.hypot(*px[ids].T))]
            self.PP=Z[:,ids[ids!=gauge]].tocsr();self.np=self.PP.shape[1]
        st=[];dd=[];self.parts=[];self.vol=0.
        for e in self.els:
            zz,rr,w=P.quad(e,'full',quad);B,Z,D=P.basis(e,zz,rr);i=e['ids'];v=np.r_[i,n+i]
            rat=B/rr[:,None];rat[:,P.axis[i]]=0;W=w[:,None]
            az=2*Z.T@(W*Z)+D.T@(W*D);ar=Z.T@(W*Z)+2*D.T@(W*D)+2*rat.T@(W*rat)
            cr=D.T@(W*Z)
            st.append((v,v,k*np.block([[az,cr],[cr.T,ar]])))
            if dg:
                ii,Xp,Rp=self.pbasis[(e['i'],e['j'])]
                Bp=np.einsum('qi,qj->qij',Xp(zz),Rp(rr)).reshape(len(zz),49)
                dd.append((ii,v,np.hstack((Bp.T@(W*Z),Bp.T@(W*(D+rat))))))
            else:dd.append((i,v,np.hstack((B.T@(W*Z),B.T@(W*(D+rat))))))
            self.parts.append((i,v,B,Z,D,rat,w,zz,rr));self.vol+=w.sum()
        self.K=d.coo(st,(2*n,2*n))
        if dg:self.Dp=d.coo(dd,(self.np0,2*n))[self.pkeep]
        else:self.Dp=self.PP.T@d.coo(dd,(n,2*n))
        self.H=self.K[self.free][:,self.free].tocsr();self.Div=self.Dp[:,self.free].tocsr()
        self.mat=sp.bmat([[self.H,-self.Div.T],[-self.Div,None]],format='csc')
    def holeflux(self,v):
        P=self.P;z,w=a.grid(40,-1,1);r,wr=a.grid(40,0,1)
        # outward normal of rectangular hole, i.e. negative outer-domain normal.
        return float(w@P.sample(v,z,np.ones_like(z))[0][:,1]+wr@(r*(P.sample(v,np.ones_like(r),r)[0][:,0]-P.sample(v,-np.ones_like(r),r)[0][:,0])))
    def bc(self,outer,inner_fn):
        P=self.P;v=np.zeros((P.n,2));v[P.outer]=outer[P.outer,:2]
        v[self.hole]=inner_fn(*P.xy[self.hole].T)[0][:,:2]
        v[P.axis,1]=0.
        # Preserve particle tangent points and corners: correction is zero there.
        zz,rr=P.xy.T;g=np.zeros_like(v)
        sel=self.hole&np.isclose(rr,1.)
        g[sel,1]=zz[sel]**2*(1-zz[sel]**2)**2
        b=self.holeflux(v);cor=b/self.holeflux(g);v-=cor*g
        return np.r_[v[:,0],v[:,1]],dict(hole_flux_before=b,hole_flux_after=self.holeflux(v),max_change=float(np.max(abs(cor*g))))
    def conv(self,u,jac=False):
        n=self.P.n;f=np.zeros(2*n);p=[]
        for i,v,B,Z,R,rat,w,*_ in self.parts:
            uv=u[v].reshape(2,-1).T
            val=B@uv;dz=Z@uv;dr=R@uv;adv=val[:,0,None]*dz+val[:,1,None]*dr
            f[v]+=np.r_[B.T@(w*adv[:,0]),B.T@(w*adv[:,1])]
            if jac:
                C=val[:,0,None]*Z+val[:,1,None]*R
                blocks=[[C+dz[:,0,None]*B,dr[:,0,None]*B],[dz[:,1,None]*B,C+dr[:,1,None]*B]]
                p.append((v,v,np.block([[B.T@(w[:,None]*blocks[i][j]) for j in range(2)] for i in range(2)])))
        if jac:return f[self.free],d.coo(p,(2*n,2*n))[self.free][:,self.free]
        return f[self.free]
    def solve(self,bc,conv,seed=None):
        nv=self.nv;P=self.P
        u=bc.copy()
        if seed is None:
            rhs=np.r_[-(self.K@u)[self.free],self.Dp@u]
            x=spsolve(self.mat,rhs);u[self.free]=x[:nv];p=x[nv:]
        else:u[self.free]=seed[0][self.free];p=seed[1].copy()
        def residual(u,p):
            rm=(self.K@u)[self.free]-self.Div.T@p
            if conv:rm+=self.conv(u)
            return np.r_[rm,-self.Dp@u]
        hist=[]
        for it in range(15):
            rr=residual(u,p);er=norm(rr);hist.append(er)
            if er<1e-10:break
            J=self.conv(u,True)[1] if conv else sp.csr_matrix(self.H.shape)
            mat=sp.bmat([[self.H+J,-self.Div.T],[-self.Div,None]],format='csc')
            dx=spsolve(mat,-rr)
            step=1.
            while step>=1/128:
                ut=u.copy();ut[self.free]+=step*dx[:nv];pt=p+step*dx[nv:]
                if norm(residual(ut,pt))<er:break
                step/=2
            if step<1/128:break
            u,p=ut,pt
        er=norm(residual(u,p))
        if er>1e-8 or not np.isfinite(er):raise RuntimeError(f'outer Newton failed {er}')
        return u,p,{'residual':er,'iterations':hist}
    def sample(self,state,zz,rr):
        u,p=state;n=self.P.n
        if not self.dg:return self.P.sample(np.c_[u[:n],u[n:],self.PP@p],zz,rr)
        out=self.P.sample(np.c_[u[:n],u[n:],np.zeros(n)],zz,rr)
        pfull=np.zeros(self.np0);pfull[self.pkeep]=p
        i=np.clip(np.floor(zz+self.P.L+1e-13).astype(int),0,2*self.P.L-1)
        j=np.clip(np.floor(rr+1e-13).astype(int),0,self.P.L-1)
        for (ii,jj),(ids,X,R) in self.pbasis.items():
            ix=(i==ii)&(j==jj)
            if ix.any():
                ff=lambda x,r:np.einsum('qi,qj->qij',x,r).reshape(ix.sum(),49)
                x,r=zz[ix],rr[ix]
                for v,B in zip(out,(ff(X(x),R(r)),ff(X.derivative(x),R(r)),ff(X(x),R.derivative(r)))):
                    v[ix,2]=B@pfull[ids]
        if not np.all(np.isin(i+2*self.P.L*j,[ii+2*self.P.L*jj for ii,jj in self.pbasis])):
            raise ValueError('DG pressure sample in removed hole')
        return out
    def divergence(self,state):
        u,p=state;n=self.P.n;ss=0.
        for i,v,B,Z,D,rat,w,*_ in self.parts:
            dv=Z@u[i]+(D+rat)@u[n+i];ss+=w@(dv*dv)
        return float(np.sqrt(ss/self.vol)/A)
def inner_solve(I,g,f=None,conv=True):
    Ub,Vb=g[:I.N],g[I.N:]/np.sqrt(I.L)
    if not conv:
        f=np.zeros((I.nr,2*I.N+1));s,p0=I.linear(Ub,Vb,f)
    elif f is None:
        s,p0,f,h,_,eta=I.solve_homotopy(Ub,Vb)
        if eta<1 or h[-1]>1e-8:raise RuntimeError('inner homotopy failed')
    else:
        def residual(x):
            ff=x.reshape(f.shape);s,p0=I.linear(Ub,Vb,ff)
            return (ff-I.source(s,p0)).ravel()
        opt=root(residual,f.ravel(),method='krylov',options={'fatol':1e-9,'maxiter':50})
        ff=opt.x.reshape(f.shape);rr=norm(residual(opt.x))/max(norm(ff),1e-30)
        if rr>1e-8 or not np.isfinite(rr):raise RuntimeError(f'inner solve failed {rr}')
        f=ff;s,p0=I.linear(Ub,Vb,f)
    return s,p0,f
def project(I,zz,rr,v,w):
    U,V,bd=rad.modes(zz,rr,v,w,I.N);return np.r_[U,V*np.sqrt(I.L)],bd
def matching(I,outer,outerstate,innerstate,q):
    # Actual outer SEM samples, in overlap q>sqrt(2), independently compared
    # to inner wall amplitudes after subtracting physical particular source.
    from scipy.integrate import solve_ivp
    from scipy.interpolate import BarycentricInterpolator
    from audit_11A import modal
    s,p0,f=innerstate;N=I.N
    F=BarycentricInterpolator(I.r,np.c_[f[:,:5],f[:,N:N+5],f[:,-1]],axis=0)
    L=np.arange(1,6)*np.arange(2,7)
    def rhs(x,v):
        U,V,W,P=v[:20].reshape(5,4).T;g=F(x)
        return np.r_[np.stack(((L*V-2*U)/x,W,g[5:10]+P/x-2*W/x+(L*V-2*U)/x**2,
                 L*(W/x+(V-U)/x**2)-g[:5]),axis=1).ravel(),-g[-1]]
    so=solve_ivp(rhs,(1,q),np.zeros(21),rtol=1e-11,atol=1e-13,max_step=.003)
    mu,w=rad.shell_rule(q,64);h=np.sqrt(1-mu*mu);Y,D,_=m.harmonics(mu,5)
    U,V,W,P=so.y[:20,-1].reshape(5,4).T;ur=Y@U;ut=D@V
    pv=np.c_[mu*ur-h*ut,h*ur+mu*ut,k*(Y@P+so.y[-1,-1])]
    def raw(v):
        v=v-pv;p=v[:,2]-np.average(v[:,2],weights=w);ut=-h*v[:,0]+mu*v[:,1]
        return np.concatenate([np.linalg.solve(a.sp.extraction_matrix(n,q),2*np.pi*np.array(
          [A*A/a.NU**2*((w*Y[:,n-1])@p),A/a.NU*((w*D[:,n-1])@ut)])) for n in range(1,6)])
    ov,oz,orr=outer.sample(outerstate,q*mu,q*h);iv,iz,irr=I.values(s,p0,q*mu,q*h)
    co,ci=raw(ov),raw(iv)
    d0=np.zeros(10)
    for i in range(5):
        cols=[]
        for j in range(2):
            cc=np.zeros(10);cc[2*i+j]=100
            cols.append(modal(lambda z,r:a.exact(z,r,cc),1,5,64)[:20].reshape(5,4)[i,2:])
        d0[2*i:2*i+2]=100*np.linalg.solve(np.column_stack(cols),s[0,i,2:])
    dp=ov-iv;dp[:,2]-=np.average(dp[:,2],weights=w)
    tr=m.traction(dp,oz-iz,orr-irr,mu,h)
    return {'q':q,'actual_SEM_coefficient_vs_inner_relative':norm(co-d0)/norm(d0),
       'inner_continuation_coefficient_vs_wall_relative':norm(ci-d0)/norm(d0),
       'velocity_jump_RMS':rms(dp[:,:2],w),'gauge_free_pressure_jump_RMS_Pa':rms(dp[:,2],w),
       'gauge_free_traction_jump_RMS_Pa':rms(np.c_[tr[:len(mu)],tr[len(mu):]],w)}
def schwarz(O,I,outerbc,g0,conv,maxit=50):
    mu,w=rad.shell_rule(I.R,64);h=np.sqrt(1-mu*mu);zz,rr=I.R*mu,I.R*h
    history=[];prev=None;inner=None;cache={}
    def residual(g):
        nonlocal prev,inner
        s,p0,f=inner_solve(I,g,None if inner is None else inner[2],conv)
        bc,fl=O.bc(outerbc,lambda z,r:I.values(s,p0,z,r))
        u,p,info=O.solve(bc,conv,prev)
        prev=(u,p);inner=(s,p0,f)
        gn,bd=project(I,zz,rr,O.sample(prev,zz,rr)[0],w)
        er=norm(gn-g)/max(norm(g),1e-30)
        history.append({'relative':er,'outer_residual':info['residual'],'flux':fl,'boundary_projection':bd})
        print('Schwarz evaluation',len(history),er,flush=True)
        cache.update(g=g.copy(),outer=prev,inner=inner)
        return gn-g
    # Anderson acceleration with safeguarded fallback; solve actual fixed-point equation.
    from scipy.optimize import root
    result=root(residual,g0,method='anderson',options={'fatol':1e-9,'maxiter':maxit,'jac_options':{'M':5,'alpha':1.0}})
    r=residual(result.x);err=norm(r)/max(norm(result.x),1e-30)
    return cache['outer'],cache['inner'],{'converged':err<1e-7,'schwarz_relative':err,'history':history}
def main(args):
    src,_,bf,com=y.verify.verify_base(args.base);args.out.mkdir(parents=True,exist_ok=False)
    O=Outer(args.extent,args.quad,args.dg);P=O.P;I=rad.Annulus(args.radius,args.modes,args.nr)
    mu,w=rad.shell_rule(I.R,64);h=np.sqrt(1-mu*mu);zz,rr=I.R*mu,I.R*h
    c=com[20000];out={'scope':__doc__,'elements':len(O.els),'outer_velocity_unknowns':O.nv,'pressure_unknowns':O.np,'pressure_space':'element-local P6' if O.dg else 'continuous P6','cases':{}}
    if not args.skip_test:
        cc=np.zeros(10);cc[1]=A/a.NU*np.sqrt(4*np.pi/3)
        vals=np.zeros((P.n,3));vals[P.outer]=a.exact(*P.xy[P.outer].T,cc)[0]
        vals,fl=d.compatible(P,vals)
        g,bd=project(I,zz,rr,a.exact(zz,rr,cc)[0],w)
        o,s,info=schwarz(O,I,vals,g,False,args.iters)
        v,dz,dr=I.values(s[0],s[1],mu,h);ve,ez,er=a.exact(mu,h,cc)
        dp=v[:,2]-ve[:,2];dp-=np.average(dp,weights=w)
        info.update(wall_pressure_RMS_vs_Lamb=rms(dp,w),wall_derivative_RMS_vs_Lamb=rms((dz-ez)[:,:2],w),
              outer_divergence=O.divergence(o),overlap=matching(I,O,o,s,args.extract))
        out['cases']['stokes']=info;dump(args.out/'report.json',out);print('Stokes',info,flush=True)
    field=a.sp.Field(src/'set0.f00002');raw=field.affine_sample(P.xy)[:,:3]
    vals,fl=d.compatible(P,raw);out['outer_flux']=fl
    g,bd=project(I,zz,rr,field.affine_sample(np.c_[zz,rr])[:,:3],w)
    o,s,info=schwarz(O,I,vals,g,True,args.iters)
    info['outer_divergence']=O.divergence(o)
    info['overlap']=matching(I,O,o,s,args.extract)
    info['outer_sphere']=matching(I,O,o,s,I.R)
    if info['converged']:
        info.update(rad.metrics(I,*s,bf,c))
        info['independent_full_PDE']=rad.independent_defect(I,*s)
        with np.load(bf) as b:
            grid,ref,ok=b['grid'],b['data'],b['valid']
            mask=ok&(abs(grid[:,0])<=P.L)&(grid[:,1]<=P.L);g=grid[mask];rr=ref[mask]
            inside=np.hypot(*g[:,:2].T)<=I.R;pred=np.zeros((len(g),2))
            pred[inside]=I.values(s[0],s[1],*g[inside,:2].T)[0][:,:2]
            pred[~inside]=O.sample(o,*g[~inside,:2].T)[0][:,:2]
            for name,sel in [('patch_exterior',g[:,3]>=3),('patch_near_wall',g[:,3]==1)]:
                info[name+'_relative']=rms(pred[sel]-rr[sel,:2],g[sel,2])/rms(rr[sel,:2],g[sel,2])
    out['cases']['actual']=info;out['production_ready']=False;dump(args.out/'report.json',out)
    np.savez_compressed(args.out/'last.npz',xy=P.xy,u=o[0],p=o[1] if O.dg else O.PP@o[1],pressure_space='element-local P6' if O.dg else 'continuous P6',rad=I.r,inner_state=s[0],p0=s[1],source=s[2])
    print('actual',info,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--extent',type=int,default=4);p.add_argument('--radius',type=float,default=1.60);p.add_argument('--extract',type=float,default=1.50)
    p.add_argument('--modes',type=int,default=16);p.add_argument('--nr',type=int,default=41);p.add_argument('--quad',type=int,default=16)
    p.add_argument('--dg',action='store_true');p.add_argument('--iters',type=int,default=50);p.add_argument('--threads',type=int,default=32);p.add_argument('--skip-test',action='store_true')
    args=p.parse_args()
    if not np.sqrt(2)<args.extract<=args.radius<args.extent:raise ValueError('overlap geometry')
    with threadpool_limits(limits=args.threads):main(args)
