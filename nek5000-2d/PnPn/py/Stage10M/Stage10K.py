#!/usr/bin/env python3
"""Stage10K: local time-dependent physical stress and native pressure companion solver.
Uses captured Stage10J trajectory; frozen reference after recorded window. No global CFD.
"""
import argparse
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, vstack
from scipy.linalg import solve, svd, cholesky, solve_triangular, block_diag
from threadpoolctl import threadpool_limits
import Stage10A as a
import Stage10B as tb
import Stage10C as tc
import Stage10E as e
import Stage10G as g

def run(args):
    P=a.Patch();n=P.n; nv=3*n+10; kappa=a.NU/a.A
    N=P.assemble("native",9)
    Cfluid=P.assemble("fluid",args.order)
    alpha=1.5*a.A/a.DT if (args.capture or args.bdf_manufactured) else 0.
    if args.momentum_form!="strong" and not alpha:
        raise ValueError("weak/hybrid implemented only for actual BDF2 or independent BDF2 manufactured test")
    fields,_,_,mask,cage,q,w,Dn,GT,audit=e.audit_source(args.d,P,N)
    fixed,ip,iv=e.fixed_indices(P,mask); free=np.r_[iv,2*n+ip];fi=np.flatnonzero(e.flat(fixed))
    X=e.extraction_matrix(P,q,w)
    B=np.column_stack([e.flat(f) for f in fields[:10]])/100
    Z=B.copy()
    if args.map_mode == "E5":
        with np.load(Path(__file__).with_name("E5_map.npz")) as m:
            e.req(e.mx(m["xy"]-P.xy)<1e-12 and e.rel(m["target_map"],B+m["delta_target"])<1e-9,"E5")
            Z=m["target_map"].copy()
    mass=np.diag(N["M"]);lift=Z.copy();lift[np.r_[P.outer,P.outer,P.outer]]=0
    shift=-np.average(lift[2*n:][cage],axis=0,weights=mass[cage]);lift[2*n:][P.inside]+=shift
    def sparse(M,ids):
        return coo_matrix((M.ravel(),(np.repeat(np.arange(M.shape[0]),len(ids)),np.tile(ids,M.shape[0]))),shape=(M.shape[0],nv)).tocsr()
    volume=[];voldata=[]
    # Weak form with fluid-domain test space and physical stress.  All
    # free velocity test functions vanish on outer patch boundary.
    # Particle outward fluid normal is -n (n points solid->fluid).
    Wm=np.zeros((2*n,nv))
    Wmass=np.zeros((n,n))
    weak_on=args.momentum_form!="strong"
    strong_scale={"strong":1.,"weak":0.,"hybrid":2**-.5}[args.momentum_form]
    weak_scale={"strong":0.,"weak":1.,"hybrid":2**-.5}[args.momentum_form]
    for el,z,r,wt,Bb,DZ,DR,rat in P.parts("fluid",args.order):
        ids=el["ids"]; axis=P.axis[ids]; xx,rr=el["X"],el["R"]
        prod=lambda x,y:np.einsum("qi,qj->qij",x,y).reshape(len(z),81)
        ZZ=prod(xx.derivative(z,der=2),rr(r)); RR=prod(xx(z),rr.derivative(r,der=2)); ZR=prod(xx.derivative(z),rr.derivative(r))
        # Stress-divergence form: -nu*(lap(u)+grad(div u)), axisymmetric.
        Azz=alpha*Bb-kappa*(2*ZZ+RR+DR/r[:,None])
        Azr=-kappa*(ZR+DZ/r[:,None])
        Arz=-kappa*ZR
        Arr=alpha*Bb-kappa*(ZZ+2*RR+2*DR/r[:,None]-2*Bb/r[:,None]**2)
        for v in (Azr,Arr):v[:,axis]=0
        sw=np.sqrt(wt)[:,None]
        M=np.vstack([np.c_[Azz,Azr,DZ]*sw,np.c_[Arz,Arr,DR]*sw,
                     np.c_[DZ,DR+rat,np.zeros_like(Bb)]*sw])
        M[:2*len(wt)]*=strong_scale
        volume.append(sparse(M,np.r_[ids,n+ids,2*n+ids]))
        if weak_on:
            wv=wt[:,None]; ix=np.ix_
            M0=Bb.T@(wv*Bb)
            Wmass[ix(ids,ids)]+=M0
            Wm[ix(ids,ids)]+=alpha*M0+kappa*(2*DZ.T@(wv*DZ)+DR.T@(wv*DR))
            Wm[ix(ids,n+ids)]+=kappa*DR.T@(wv*DZ)
            Wm[ix(n+ids,ids)]+=kappa*DZ.T@(wv*DR)
            Wm[ix(n+ids,n+ids)]+=alpha*M0+kappa*(DZ.T@(wv*DZ)+2*DR.T@(wv*DR)+2*rat.T@(wv*rat))
            Wm[ix(ids,2*n+ids)]-=DZ.T@(wv*Bb)
            Wm[ix(n+ids,2*n+ids)]-=(DR+rat).T@(wv*Bb)
        voldata.append((el,z,r,wt,Bb,DZ,DR))
    # The strong residual must not silently ignore C0 inter-element flux jumps.
    def traction(el,z,r,nz,nr):
        Bb,DZ,DR=P.basis(el,z,r);o=np.zeros_like(Bb)
        return np.vstack([np.c_[kappa*(2*nz[:,None]*DZ+nr[:,None]*DR),kappa*nr[:,None]*DZ,-nz[:,None]*Bb],
                          np.c_[kappa*nz[:,None]*DR,kappa*(nz[:,None]*DZ+2*nr[:,None]*DR),-nr[:,None]*Bb]])
    faces=[]
    for el in P.els:
        for di,dj in ((1,0),(0,1)):
            other=next((x for x in P.els if x["i"]==el["i"]+di and x["j"]==el["j"]+dj),None)
            if other is None:continue
            if di:
                zz=el["x"][-1]; lo=max(el["r"][0],np.sqrt(max(0,1-zz*zz)));hi=el["r"][-1]
                if hi-lo<1e-12:continue
                r,ww=a.grid(args.order,lo,hi);z=np.full_like(r,zz);nz=np.ones_like(r);nr=np.zeros_like(r)
            else:
                r0=el["r"][-1];z,ww=a.grid(args.order,el["x"][0],el["x"][-1]);r=np.full_like(z,r0);nz=np.zeros_like(r);nr=np.ones_like(r)
            ww=np.sqrt(np.tile(ww*r,2))[:,None] # h_e/a=1 for this uniform patch
            cols=lambda x:np.r_[x["ids"],n+x["ids"],2*n+x["ids"]]
            faces.append(sparse(ww*traction(el,z,r,nz,nr),cols(el))-sparse(ww*traction(other,z,r,nz,nr),cols(other)))
    # Analytic traction is coefficient dependent. No wall velocity samples
    # enter the objective. Outer boundary and cage targets retain original roles.
    mu,rad,ww=P.wall(max(96,2*args.order)); surf=[]
    def exact_tr(c,mu,r):
        val,dz,dr=a.exact(mu,r,c)
        return np.r_[kappa*(2*mu*dz[:,0]+r*(dr[:,0]+dz[:,1]))-mu*val[:,2],
                     kappa*(mu*(dr[:,0]+dz[:,1])+2*r*dr[:,1])-r*val[:,2]]
    weak_boundary=[]
    for el in P.els:
        if not el["cut"]:continue
        ii=mu<0 if el["i"]==1 else mu>=0
        z,r=mu[ii],rad[ii];sw=np.sqrt(np.tile(ww[ii],2))[:,None]
        M=traction(el,z,r,z,r)
        C=np.column_stack([exact_tr(np.eye(10)[j],z,r)-shift[j]*np.r_[z,r] for j in range(10)])
        ids=el["ids"];surf.append(sparse(sw*np.c_[M,-C],np.r_[ids,n+ids,2*n+ids,3*n+np.arange(10)]))
        if weak_on:
            Bs,_,_=P.basis(el,z,r); k=len(z)
            # + traction on solid->fluid normal on LHS, because n_f=-n.
            Wm[np.ix_(ids,3*n+np.arange(10))]+=Bs.T@(ww[ii,None]*C[:k])
            Wm[np.ix_(n+ids,3*n+np.arange(10))]+=Bs.T@(ww[ii,None]*C[k:])
            weak_boundary.append((ids,Bs,ww[ii],z,r))

    # Match the analytical solution at the existing extraction shell, not
    # the particle wall. Use the overlap thickness as the length scale
    # for the velocity mismatch. Pressure is gauge-free and scaled by rho U.
    # No BF reference enters these equations.
    shell=[]
    radq=np.sqrt(1-q*q); radius=1.14; gap=radius-1.
    Bq=P.sample(np.eye(n),radius*q,radius*radq)[0]
    Lq=np.stack([a.exact(radius*q,radius*radq,np.eye(10)[j])[0] for j in range(10)],axis=2)
    O=np.zeros_like(Bq)
    swq=np.sqrt(w*radius**2/gap)[:,None]
    cols=np.arange(nv)
    if args.case in ("E5_RADIAL","E5_VELOCITY","E5_VP","E5_VP_DIV"):
        M=np.c_[q[:,None]*Bq,radq[:,None]*Bq,O,-(q[:,None]*Lq[:,0,:]+radq[:,None]*Lq[:,1,:])]
        shell.append(sparse(swq*M,cols))
    if args.case in ("E5_VELOCITY","E5_VP","E5_VP_DIV"):
        M=np.c_[-radq[:,None]*Bq,q[:,None]*Bq,O,-(-radq[:,None]*Lq[:,0,:]+q[:,None]*Lq[:,1,:])]
        shell.append(sparse(swq*M,cols))
    if args.case in ("E5_VP","E5_VP_DIV"):
        center=lambda m:m-np.average(m,axis=0,weights=w)
        shell.append(sparse(swq*np.c_[O,O,center(Bq),-center(Lq[:,2,:])],cols))
    countsphere=sum(x.shape[0] for x in surf)
    A=vstack(volume+faces+surf+shell).tocsr()
    base_nrows=A.shape[0]
    if weak_on:
        # L2 dual norm on the same fluid-domain free velocity test space.
        WM=block_diag(Wmass,Wmass)[np.ix_(iv,iv)]
        LL=cholesky(WM,lower=True)
        Wwhite=weak_scale*solve_triangular(LL,Wm[iv],lower=True)
        A=vstack([A,coo_matrix(Wwhite)]).tocsr()
    countvol=sum(x.shape[0] for x in volume);countface=sum(x.shape[0] for x in faces)
    def conv(y,jac=False,exact=None):
        if alpha:
            from scipy.sparse import csr_matrix
            return np.zeros(A.shape[0]),csr_matrix(A.shape) if jac else None
        f=[];J=[]
        for el,z,r,wt,Bb,DZ,DR in voldata:
            ids=el["ids"]
            if exact is None:
                U=y[ids]; V=y[n+ids];u=Bb@U;v=Bb@V;uz=DZ@U;ur=DR@U;vz=DZ@V;vr=DR@V
            else:
                value,dz,dr=a.exact(z,r,exact);u,v=value[:,:2].T;uz,vz=dz[:,:2].T;ur,vr=dr[:,:2].T
            sw=np.sqrt(wt);f.append(np.r_[sw*(u*uz+v*ur),sw*(u*vz+v*vr),np.zeros(len(sw))])
            if jac:
                adv=u[:,None]*DZ+v[:,None]*DR
                M=np.vstack([np.c_[adv+uz[:,None]*Bb,ur[:,None]*Bb],np.c_[vz[:,None]*Bb,adv+vr[:,None]*Bb],np.zeros((len(sw),162))])
                J.append(sparse(M*np.tile(sw,3)[:,None],np.r_[ids,n+ids]))
        f.append(np.zeros(A.shape[0]-countvol))
        if jac:
            from scipy.sparse import csr_matrix
            J.append(csr_matrix((A.shape[0]-countvol,nv)))
        return np.concatenate(f),vstack(J).tocsr() if jac else None
    raw,hist,qw=tc.load_inputs(args.b)
    e.req(e.mx(qw-np.c_[q,w])<1e-12,"rule")
    Dphys=tc.div_matrix(P,"fluid",args.order)
    actualdata=g.read_capture(args.capture,P,N,Dn,GT,audit_all=True) if args.capture else {}
    from dynamic_K import evolve
    evolve(args, locals())

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--b",type=Path,required=True);ap.add_argument("--d",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True);ap.add_argument("--case",choices=("E5_LS","E5_RADIAL","E5_VELOCITY","E5_VP","E5_VP_DIV"),required=True)
    ap.add_argument("--capture",type=Path);ap.add_argument("--bdf-manufactured",action="store_true")
    ap.add_argument("--order",type=int,default=48);ap.add_argument("--threads",type=int,default=32);ap.add_argument("--max-iter",type=int,default=30)
    ap.add_argument("--map-mode",choices=("BASE","E5"),default="E5")
    ap.add_argument("--momentum-form",choices=("strong","weak","hybrid"),default="strong")
    ap.add_argument("--dynamic",choices=("frozen","bdf","ab","pressure","pressure_div"),required=True)
    ap.add_argument("--steps",type=int,default=30)
    ap.add_argument("--transition",choices=("instant","relaxed"),default="instant")
    ap.add_argument("--beta",type=float,default=.01)
    args=ap.parse_args()
    if not args.capture or args.steps<5 or not (0<args.beta<=1): ap.error("capture, >=5 steps and positive beta required")
    with threadpool_limits(limits=args.threads):run(args)
