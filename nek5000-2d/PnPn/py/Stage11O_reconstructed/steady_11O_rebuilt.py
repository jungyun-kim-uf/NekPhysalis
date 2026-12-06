#!/usr/bin/env python3
"""11J: reconstruct coefficient feedback from archived E2; conservative L2
face transfer versus nodal transfer. Local steady research, not production.
No BF values in residual. All quantities in original 11E scaling.
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
import argparse,json,time
from pathlib import Path
import numpy as np
from scipy.optimize import root
from scipy.interpolate import BarycentricInterpolator
from scipy.linalg import solve
from threadpoolctl import threadpool_limits
import outer_11O_rebuilt as e
from outer_11O_rebuilt import a,d,rad,m,k,A,norm,rms
HERE=Path(__file__).resolve().parent

def load_E2():
    b=np.load(HERE/'E2_state.npz')
    P=d.Patch(4);n=P.n
    assert np.max(abs(P.xy-b['xy']))<1e-13
    I=rad.Annulus(1.6,16,41)
    return P,np.c_[b['u'][:n],b['u'][n:],np.zeros(n)],I,(b['inner_state'],b['p0'],b['source'])

class FaceTransfer:
    """Axisymmetric L2 projection on element faces, constrained to preserve
    total flux and analytical tangent/axis values. All normals point out of hole.
    """
    def __init__(self,O):
        P=O.P;n=P.n;ids=np.flatnonzero(O.hole);self.ids=ids
        self.n=len(ids);lookup={i:j for j,i in enumerate(ids)}
        mats=[];zs=[];rs=[];weights=[];normals=[]
        vertices=set()
        for el,side in O.faces:
            ne=P.degree+1;ii=el['ids'].reshape(ne,ne)
            if side in ('top','bottom'):
                x,w=a.grid(40,el['x'][0],el['x'][-1])
                z=x;r=np.full_like(x,el['r'][-1 if side=='top' else 0])
                normal=(0,1 if side=='top' else -1)
                B=el['X'](x);ids0=ii[:,-1 if side=='top' else 0]
            else:
                x,w=a.grid(40,el['r'][0],el['r'][-1])
                z=np.full_like(x,el['x'][0 if side=='left' else -1]);r=x
                normal=(-1 if side=='left' else 1,0)
                B=el['R'](x);ids0=ii[0 if side=='left' else -1,:]
            vertices.update((ids0[0],ids0[-1]))
            Q=np.zeros((len(w),self.n));Q[:,[lookup[j] for j in ids0]]=B
            mats.append(Q);zs.extend(z);rs.extend(r);weights.extend(w*r);normals.extend([normal]*len(w))
        self.B=np.vstack(mats);self.z=np.array(zs);self.r=np.array(rs);self.w=np.array(weights);self.normal=np.array(normals)
        H=self.B.T@(self.w[:,None]*self.B)
        self.H=np.kron(np.eye(2),H)
        self.flux=np.r_[self.B.T@(self.w*self.normal[:,0]),self.B.T@(self.w*self.normal[:,1])]
        xy=P.xy[ids];tangent=np.isclose(np.hypot(*xy.T),1,atol=1e-12,rtol=0)
        vertex=np.isin(ids,list(vertices))
        fixed=np.r_[vertex|tangent,vertex|tangent|np.isclose(xy[:,1],0)]
        self.free=np.flatnonzero(~fixed);self.fix=np.flatnonzero(fixed)
        f=self.flux[self.free];self.mat=np.block([[self.H[np.ix_(self.free,self.free)],f[:,None]],[f[None,:],np.zeros((1,1))]])
    def boundary(self,O,outer,inner_fn):
        P=O.P;n=P.n;v=np.zeros((n,2));v[P.outer]=outer[P.outer,:2]
        v0=inner_fn(*P.xy[self.ids].T)[0][:,:2];x=v0.T.ravel()
        target=inner_fn(self.z,self.r)[0][:,:2]
        rhs=(self.B.T@(self.w[:,None]*target)).T.ravel()
        y=solve(self.mat,np.r_[rhs[self.free]-self.H[np.ix_(self.free,self.fix)]@x[self.fix],-self.flux[self.fix]@x[self.fix]],assume_a='sym')
        x[self.free]=y[:-1];v[self.ids]=x.reshape(2,-1).T;v[P.axis,1]=0
        diff=self.B@v[self.ids]-target
        flux=float(self.flux@x)
        return v.T.ravel(),{'hole_flux_after':flux,'max_change':float(np.max(abs(v[self.ids]-v0))),'face_RMS':rms(diff,self.w)}
def raw_measure(v,mu,w,N):
    h=np.sqrt(1-mu**2);Y,D,_=m.harmonics(mu,N);L=np.arange(1,N+1)*np.arange(2,N+2)
    p=v[:,2]-np.average(v[:,2],weights=w);ut=-h*v[:,0]+mu*v[:,1]
    return np.r_[2*np.pi*Y.T@(w*p)/k,2*np.pi*D.T@(w*ut)/np.sqrt(L)]

def inner_measure(I,s,q):
    s0=BarycentricInterpolator(I.r,s,axis=0)(q)
    return np.r_[s0[:,3],s0[:,1]*np.sqrt(I.L)]
def maps(I,q):
    f=np.zeros((I.nr,2*I.N+1));T=np.column_stack([inner_measure(I,I.linear(g[:I.N],g[I.N:]/np.sqrt(I.L),f)[0],q) for g in np.eye(2*I.N)])
    return T
def closure(O,I,o,ins,q,order=64):
    mu,w=rad.shell_rule(q,order);h=np.sqrt(1-mu*mu);z,r=q*mu,q*h
    v,dz,dr=O.sample(o,z,r);iv,iz,ir=I.values(ins[0],ins[1],z,r)
    delta=v-iv;delta[:,2]-=np.average(delta[:,2],weights=w)
    tr=m.traction(delta,dz-iz,dr-ir,mu,h)
    Y,D,_=m.harmonics(mu,I.N)
    def extract(v):
        vals=np.column_stack((A*A/a.NU**2*(Y.T@(w*v[:,2])),A/a.NU*(D.T@(w*(-h*v[:,0]+mu*v[:,1])))))*2*np.pi
        return np.array([np.linalg.solve(a.sp.extraction_matrix(j,q),vals[j-1]) for j in range(1,I.N+1)]).ravel()
    # Wall coefficients from analytical homogeneous wall Cauchy map (no particular subtraction needed in difference).
    from audit_11A import modal
    cmat=[]
    for j in range(2):
        cc=np.zeros(2*I.N);cc[j::2]=100
        cmat.append(modal(lambda z,r:a.exact(z,r,cc),1,I.N,64)[:4*I.N].reshape(I.N,4)[:,2:]/100)
    mat=np.stack(cmat,axis=2)
    coeff=np.linalg.solve(mat,ins[0][0,:,2:,None]).ravel()
    dc=extract(delta)
    return dict(q=q,coefficient_relative_HN5=norm(dc[:10])/norm(coeff[:10]),coefficient_relative_all=norm(dc)/norm(coeff),
       velocity_jump=rms(delta[:,:2],w),pressure_jump=rms(delta[:,2],w),traction_jump=rms(np.c_[tr[:len(mu)],tr[len(mu):]],w),
       normal_velocity_jump=rms(delta[:,0]*mu+delta[:,1]*h,w),net_radial_flux_outer=float(w@(v[:,0]*mu+v[:,1]*h)*2*np.pi*(A*q)**2))
def wall_values(I,ins,mu,w):
    h=np.sqrt(1-mu*mu);v,dz,dr=I.values(ins[0],ins[1],mu,h);v[:,2]-=np.average(v[:,2],weights=w)
    tr=m.traction(v,dz,dr,mu,h)
    return v,np.c_[tr[:len(mu)],tr[len(mu):]]
def compare(O,I,o,ins,E0,I0,baseinner):
    mu,w=a.sp.gauss_wall();v,t=wall_values(I,ins,mu,w);v0,t0=wall_values(I0,baseinner,mu,w)
    ep,et=rms(v[:,2]-v0[:,2],w),rms(t-t0,w)
    old=json.loads((HERE/'E2_report.json').read_text())['cases']['actual']
    grid=a.sp.common_grid();mask=(grid[:,3]==1);z,r,wt=grid[mask,:3].T
    vn=I.values(ins[0],ins[1],z,r)[0][:,:2];vo=I0.values(baseinner[0],baseinner[1],z,r)[0][:,:2]
    near=rms(vn-vo,wt)
    # Triangle-inequality upper bounds using E2 reported BF errors and
    # same wall quadrature, not a new direct BF comparison.
    # Near-wall bound conditional on identical validity mask, not asserted.
    def bound(diff,base,err):return err+diff*(1+err)/base
    return dict(wall_velocity=rms(v[:,:2],w),wall_pressure_change_Pa=ep,wall_traction_change_Pa=et,near_wall_change_m_s=near,
      wall_pressure_BF_upper_bound=bound(ep,rms(v0[:,2],w),old['wall_pressure_BF_relative']),
      wall_traction_BF_upper_bound=bound(et,rms(t0,w),old['wall_traction_BF_relative']),
      near_wall_BF_upper_bound_if_same_valid_mask=bound(near,rms(vo,wt),old['near_wall_BF_relative']))

def tangent_source(I,s,ds):
    Y,D,DD=I.Y,I.Yt,I.Ytt;N=I.N
    def vel(v):
        U,V=v[:,:,0],v[:,:,1];Up,Vp=I.D@U,I.D@V
        return U@Y.T,V@D.T,Up@Y.T,Vp@D.T,U@D.T,V@DD.T
    u,v,uz,vz,ut,vt=vel(s);du,dv,duz,dvz,dut,dvt=vel(ds);r=I.r[:,None]
    fr=du*uz+u*duz+(dv*ut+v*dut-2*v*dv)/r
    ft=du*vz+u*dvz+(dv*vt+v*dvt+du*v+u*dv)/r
    return np.c_[2*np.pi*(fr*I.w)@Y/k,2*np.pi*(ft*I.w)@D/I.L/k,(fr@I.w)/2/k]
def condensed_jacobian(O,I,cache,transfer,T,q,mu,w,feedback):
    from scipy.sparse.linalg import gmres,LinearOperator,splu
    from scipy import sparse as sp
    s,p0,f=cache['ins'];u,p=cache['o'];N=I.N
    fzero=np.zeros_like(f);gzero=np.zeros(N)
    def matvec(ff):
        ds,_=I.linear(gzero,gzero,ff.reshape(f.shape))
        return ff-tangent_source(I,s,ds).ravel()
    lin=LinearOperator((f.size,f.size),matvec=matvec,dtype=float)
    # Independent finite-difference derivative consistency at actual inner state.
    dg=np.eye(2*N)[0];dss,_=I.linear(dg[:N],dg[N:]/np.sqrt(I.L),fzero)
    h=1e-5
    err=norm((I.source(s+h*dss,p0)-I.source(s-h*dss,p0))/(2*h)-tangent_source(I,s,dss))/max(norm(tangent_source(I,s,dss)),1e-30)
    if err>2e-7: raise RuntimeError(f'inner derivative check {err}')
    B=[];S=[];gmerr=[];outer0=np.zeros((O.P.n,3))
    for g in np.eye(2*N):
        ds,_=I.linear(g[:N],g[N:]/np.sqrt(I.L),fzero)
        rhs=tangent_source(I,s,ds).ravel()
        df,flag=gmres(lin,rhs,rtol=1e-10,atol=1e-12,restart=60,maxiter=15)
        er=norm(matvec(df)-rhs)/max(norm(rhs),1e-30);gmerr.append(er)
        if flag!=0 or er>1e-8:raise RuntimeError(f'inner tangent GMRES {flag} {er}')
        ds,dp0=I.linear(g[:N],g[N:]/np.sqrt(I.L),df.reshape(f.shape))
        fn=lambda z,r:I.values(ds,dp0,z,r)
        bc,_=transfer.boundary(O,outer0,fn) if transfer else O.bc(outer0,fn)
        B.append(bc);S.append(inner_measure(I,ds,q))
    B=np.column_stack(B);S=np.column_stack(S)
    J=O.conv(u,True,True)[1];L=O.K[O.free]+J
    M=sp.bmat([[L[:,O.free],-O.Div.T],[-O.Div,None]],format='csc')
    R=np.vstack((-L@B,O.Dp@B))
    X=splu(M).solve(R);B[O.free]+=X[:O.nv]
    lerr=norm(M@X-R)/max(norm(R),1e-30)
    h=np.sqrt(1-mu*mu);C=[]
    for i in range(2*N):
        v=O.sample((B[:,i],X[O.nv:,i]),q*mu,q*h)[0]
        if feedback=='coefficient':C.append(raw_measure(v,mu,w,N))
        else:C.append(e.project(I,q*mu,q*h,v,w)[0])
    C=np.column_stack(C)
    result=solve(T,C-S) if feedback=='coefficient' else C-np.eye(2*N)
    print('TANGENT',dict(inner_fd=err,inner_linear=max(gmerr),outer_linear=lerr,condition=float(np.linalg.cond(result))),flush=True)
    return result
def partial_shell_audit(O,I,o,ins):
    rows=[]
    for q in np.linspace(1.025,I.R,37):
        mu,w=rad.shell_rule(q,48);h=np.sqrt(1-mu*mu);z,r=q*mu,q*h
        ii=np.floor(z+O.P.L+1e-13).astype(int);jj=np.floor(r+1e-13).astype(int)
        keep=np.array([(i,j) not in O.removed for i,j in zip(ii,jj)])
        if not keep.any():continue
        v=O.sample(o,z[keep],r[keep])[0];iv=I.values(ins[0],ins[1],z[keep],r[keep])[0]
        rows.append(dict(q=float(q),coverage=float(w[keep].sum()/w.sum()),velocity_RMS=rms((v-iv)[:,:2],w[keep])))
    return rows
def main():
    p=argparse.ArgumentParser();p.add_argument('--name',required=True);p.add_argument('--degree',type=int,default=8);p.add_argument('--pdegree',type=int,default=6)
    p.add_argument('--modes',type=int,default=24);p.add_argument('--nr',type=int,default=65);p.add_argument('--q',type=float,default=2.4);p.add_argument('--graddiv',type=float,default=0)
    p.add_argument('--method',choices=['newton','anderson'],default='newton');p.add_argument('--transfer',choices=['nodal','l2'],default='l2');p.add_argument('--feedback',choices=['coefficient','velocity'],default='coefficient')
    args=p.parse_args();out=HERE/'results'/args.name;out.mkdir(parents=True,exist_ok=False)
    E0,v0,I0,baseinner=load_E2()
    O=e.Outer(4,max(16,int(np.ceil(1.5*args.degree))+2),True,args.degree,args.pdegree,args.graddiv)
    I=rad.Annulus(2.4,args.modes,args.nr,max(64,3*args.modes+4))
    if args.transfer!='l2' or args.feedback!='coefficient' or not np.isclose(args.q,I.R):raise ValueError('Rebuilt baseline uses L2 and coefficient feedback at R=2.4')
    outerbc=np.zeros((O.P.n,3));outerbc[O.P.outer]=E0.sample(v0,*O.P.xy[O.P.outer].T)[0]
    outerbc,flux=d.compatible(O.P,outerbc)
    transfer=FaceTransfer(O) if args.transfer=='l2' else None
    N=I.N
    mu0,w0=rad.shell_rule(I.R,64);h0=np.sqrt(1-mu0**2)
    g0,_=e.project(I,I.R*mu0,I.R*h0,E0.sample(v0,I.R*mu0,I.R*h0)[0],w0)
    f0=None
    mu,w=rad.shell_rule(args.q if args.feedback=='coefficient' else I.R,64);h=np.sqrt(1-mu*mu);q=args.q if args.feedback=='coefficient' else I.R
    zz,rsample=q*mu,q*h
    T=maps(I,q) if args.feedback=='coefficient' else np.eye(2*N)
    cache={'o':None,'f':f0};hist=[]
    def residual(g):
        ins=e.inner_solve(I,g,cache['f'],True)
        fn=lambda z,r:I.values(ins[0],ins[1],z,r)
        bc,fl=transfer.boundary(O,outerbc,fn) if transfer else O.bc(outerbc,fn)
        u,p,info=O.solve(bc,True,cache['o'])
        o=(u,p);v=O.sample(o,zz,rsample)[0]
        if args.feedback=='coefficient':R=solve(T,raw_measure(v,mu,w,N)-inner_measure(I,ins[0],q))
        else:R=e.project(I,zz,rsample,v,w)[0]-g
        er=norm(R)/max(norm(g),1e-30)
        hist.append({'relative':er,'outer_residual':info['residual'],'flux':fl})
        cache.update(o=o,ins=ins,f=ins[2],g=g.copy())
        print(len(hist),er,flush=True)
        return R
    if args.method=='newton':
        g=g0.copy();res=residual(g)
        for it in range(10):
            if norm(res)/norm(g)<2e-10:break
            Jac=condensed_jacobian(O,I,cache,transfer,T,q,mu,w,args.feedback)
            step=solve(Jac,-res)
            alpha=1.
            while alpha>=1/64:
                gt=g+alpha*step;rt=residual(gt)
                if norm(rt)<norm(res):break
                alpha/=2
            if alpha<1/64:raise RuntimeError('condensed Newton line search failed')
            g,res=gt,rt
        rr=residual(g)
    else:
        opt=root(residual,g0,method='anderson',options={'fatol':2e-10,'maxiter':30,'jac_options':{'M':8,'alpha':.5}})
        g=opt.x;rr=residual(g)
        if norm(rr)/norm(g)>1e-8:
            opt=root(residual,g,method='hybr',options={'xtol':1e-9,'maxfev':160})
            g=opt.x;rr=residual(g)
    o,ins=cache['o'],cache['ins']
    result=dict(config=vars(args),outer_flux=flux,converged=norm(rr)/norm(g)<1e-8,coupling_relative=norm(rr)/norm(g),history=hist,
        outer_divergence=O.divergence(o),overlap=[closure(O,I,o,ins,q0,96) for q0 in [2.25,2.3,2.35,2.4]],
        partial_shell=partial_shell_audit(O,I,o,ins),
        inner_defect=rad.independent_defect(I,*ins),comparison=compare(O,I,o,ins,E0,I0,baseinner),production_ready=False)
    e.dump(out/'report.json',result)
    np.savez_compressed(out/'last.npz',xy=O.P.xy,u=o[0],p=o[1],rad=I.r,inner_state=ins[0],p0=ins[1],source=ins[2],g=g)
    print('DONE',result['coupling_relative'],result['comparison'],flush=True)
if __name__=='__main__':main()
