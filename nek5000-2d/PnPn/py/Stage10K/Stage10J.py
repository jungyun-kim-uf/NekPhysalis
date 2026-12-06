#!/usr/bin/env python3
"""Stage10J local BDF2 physical stress residual: strong/weak/hybrid momentum tests.
Frozen actual history, no production field overwrite, no independent wall velocity constraint.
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
    actualdata=g.read_capture(args.capture,P,N,Dn,GT) if args.capture else {}
    def fit(y0,c0,manufactured,actual=None):
        target=y0.copy()
        if not manufactured:
            delta=(Z-B)@c0;delta[np.r_[P.outer,P.outer,P.outer]]=0
            delta[2*n:][P.inside]-=np.average(delta[2*n:][cage],weights=mass[cage])
            target[fi]+=delta[fi]
        # Eliminate coefficient equation exactly, not a penalty. Let x be
        # free field DOFs, c = c0 + (I-Xfi Lfi)^-1 (X y_fixed+c residual).
        R=np.zeros((nv,len(free)));R[free,np.arange(len(free))]=1
        offset=np.r_[target,c0];offset[free]=0
        if not manufactured:
            Q=np.eye(10)-X[:,fi]@lift[fi]
            e.req(np.linalg.cond(Q)<1e8,"feedback elimination conditioning")
            R[3*n:]=solve(Q,X[:,free])
            d0=solve(Q,X@offset[:3*n]-c0)
            offset[fi]+=lift[fi]@d0;offset[3*n:]+=d0
            R[fi]=lift[fi]@R[3*n:]
        # independent manufactured source; analytic pressure gauge on surface.
        load=np.zeros(A.shape[0])
        if manufactured and not alpha:load+=conv(offset,exact=c0)[0]
        if alpha:
            weak_load=np.zeros(2*n)
            # Captured BDF/AB load already includes explicit convection.
            # Do not add convection a second time. Use independent continuous
            # exact BDF2 mass forcing in the manufactured control.
            pos=0
            for el,z,r,wt,Bb,DZ,DR in voldata:
                if manufactured: f=alpha*a.exact(z,r,c0)[0][:,:2]
                else: f=Bb@actual["forces"][(el["i"],el["j"])]
                sw=np.sqrt(wt);nn=len(sw)
                load[pos:pos+3*nn]=np.r_[strong_scale*sw*f[:,0],strong_scale*sw*f[:,1],np.zeros(nn)]
                if weak_on:
                    ids=el["ids"]
                    weak_load[ids]+=Bb.T@(wt*f[:,0])
                    weak_load[n+ids]+=Bb.T@(wt*f[:,1])
                pos+=3*nn
        # A includes coefficient flux with gauge shift derivative; remove
        # constant discrepancy at reference c0; gauge actual cage anchor.
        gauge=0. if manufactured else np.average(target[2*n:][cage]-(Z@c0)[2*n:][cage],weights=mass[cage])
        start=countvol+countface
        for el in P.els:
            if not el["cut"]:continue
            ii=mu<0 if el["i"]==1 else mu>=0
            # A traction - analytic traction + shift*c*n; target gauge is gauge at c0 + shift*(c-c0).
            v=np.sqrt(np.tile(ww[ii],2))*(shift@c0-gauge)*np.r_[mu[ii],rad[ii]]
            load[start:start+len(v)]=v;start+=len(v)
        if weak_on:
            # Analytical target traction = C*c + (shift*c0-gauge)*n.
            # Known traction constant is moved to RHS with minus sign.
            for ids,Bs,wt,z,r in weak_boundary:
                const=shift@c0-gauge
                weak_load[ids]-=Bs.T@(wt*const*z)
                weak_load[n+ids]-=Bs.T@(wt*const*r)
            load[base_nrows:]=weak_scale*solve_triangular(LL,weak_load[iv],lower=True)
        x=y0[free].copy()
        equality={}
        if args.case.endswith("_DIV"):
            # Exact physical weak continuity in the pressure test space.
            # Unlike 10C, pressure is not selected by an old-space Schur
            # complement; it minimizes full stress-momentum residual.
            weight=1/np.sqrt(np.diag(Cfluid["M"])[ip])
            F=weight[:,None]*(Dphys[ip]@R[:2*n])
            b=-weight*(Dphys[ip]@offset[:2*n])
            uu,ss,vv=svd(F,full_matrices=True)
            rank=int(np.sum(ss>ss[0]*1e-12))
            dx=vv[:rank].T@((uu[:,:rank].T@(b-F@x))/ss[:rank])
            x=x+dx
            eqerr=e.norm(F@x-b)
            e.req(eqerr<1e-9*max(1.,e.norm(b)),"weak continuity constraint incompatible")
            null=vv[rank:].T
            offset=offset+R@x;R=R@null;x=np.zeros(R.shape[1])
            equality={"rank":rank,"reduced_unknowns":len(x),"initial_equality_residual":eqerr,
                      "condition":float(ss[0]/ss[rank-1]),"initial_projection_norm":e.norm(dx)}
        def residual(x,jac=False):
            y=offset+R@x
            f,J=conv(y,jac)
            return A@y+f-load,(A+J) if jac else None
        r,J=residual(x,True); rng=np.random.default_rng(11);d=rng.normal(size=len(x));d/=np.linalg.norm(d)
        eps=1e-5
        fd=(residual(x+eps*d)[0]-residual(x-eps*d)[0])/(2*eps)
        ferr=e.rel(fd,J@(R@d));e.req(ferr<1e-7,"LS derivative")
        history=[e.norm(r)];grad_hist=[];status="iteration_limit"
        for k in range(args.max_iter):
            grad=R.T@(J.T@r); H=R.T@((J.T@J)@R)
            sc=1/np.sqrt(np.maximum(np.diag(H),1e-30))
            gg=sc*grad; grad_hist.append(e.norm(gg))
            if grad_hist[-1]<1e-9:status="stationary";break
            S=sc[:,None]*H*sc[None,:]
            # Normal-equation roundoff safeguard, explicit disclosed damping.
            dx=-sc*solve(S+1e-10*np.eye(len(x)),gg,assume_a="pos")
            for j in range(20):
                trial=x+dx*.5**j;rt,_=residual(trial)
                if e.norm(rt)<history[-1]:x=trial;break
            else:status="line_search_failed";break
            r,J=residual(x,True);history.append(e.norm(r))
        y=offset+R@x;c=y[3*n:]
        grad=R.T@(J.T@r); H=R.T@((J.T@J)@R)
        finalgrad=e.norm(grad/np.sqrt(np.maximum(np.diag(H),1e-30)))
        if finalgrad<1e-9:status="stationary"
        info=dict(status=status,residual_history=history,scaled_gradient_history=grad_hist,final_scaled_gradient=finalgrad,jacobian_fd_relative=ferr,
                  volume_residual=e.norm(r[:countvol]),face_jump_residual=e.norm(r[countvol:countvol+countface]),sphere_traction_residual=e.norm(r[countvol+countface:countvol+countface+countsphere]),shell_residual=e.norm(r[countvol+countface+countsphere:base_nrows]),weak_momentum_dual_residual=e.norm(r[base_nrows:]),
                  coefficient_relative=e.rel(X@y[:3*n],c),coefficient_shift_relative=e.rel(c,c0),fixed_outer_max=e.mx((y[:3*n]-y0)[np.r_[P.outer,P.outer,P.outer]]),
                  weak_physical_continuity_norm=e.norm((Dphys@y[:2*n])[ip]),equality=equality)
        if actual is not None:
            info["same_run_native_replay"]=actual["audit"]
            HN=block_diag(alpha*N["M"]+kappa*N["K"],alpha*N["M"]+kappa*(N["K"]+N["R"]))
            GN=np.vstack([N["Gz"],N["Gr"]])
            fm=actual["native_force"]
            def native_momentum(yy):
                # Report unscaled residual and relative to small net load,
                # not just relative to dominant BDF history.
                v=yy[:2*n];p=yy[2*n:3*n]
                res=(HN@v+GN@p-fm)[iv]
                cur=alpha*np.tile(np.diag(N["M"]),2)*v
                return {"absolute":e.norm(res),"relative_net":e.norm(res)/max(e.norm((fm-cur)[iv]),1e-30)}
            info["native_momentum_before"]=native_momentum(y0)
            info["native_momentum_after"]=native_momentum(y[:3*n])
            info["native_pressure_equation_relative_after"]=e.rel((N["K"]@y[2*n:3*n])[ip],actual["native_rhs"][ip])
            info["native_pressure_equation_relative_before"]=e.rel((N["K"]@y0[2*n:3*n])[ip],actual["native_rhs"][ip])
        return y[:3*n],c,info
    args.out.mkdir(parents=True,exist_ok=False)
    report=dict(scope=__doc__,case=args.case,map_mode=args.map_mode,momentum_form=args.momentum_form,order=args.order,threads=args.threads,CFD_steps=0,time_discrete_alpha=alpha,actual_capture=str(args.capture) if args.capture else None,native_audit=audit,samples={},residual_weights="U=1 m/s; rho=1; dimensionless length a; face length scale h/a=1; no BF or wall velocity objective; shell matching length q/a-1=0.14; pressure scaled by rho U")
    c=np.array([-200.,400.,100.,-40.,-30.,5.,4.,-1.,2.,-.2])
    y=Z@c; idx=np.flatnonzero(P.outer);ex=a.exact(*P.xy[idx].T,c)[0]
    for j in range(3):y[j*n+idx]=ex[:,j]
    samples=[("manufactured",y,c,True,None,None)]
    for step in (() if args.bdf_manufactured and not args.capture else (20000,40000)):
        if args.capture:
            e.req(step in actualdata,"missing mature capture")
            act=actualdata[step];base=act["base"];c=act["coeff"]
            e.req(np.array_equal(act["fixed"],fixed),"same-run mask")
        else:
            act=None
            u,_=tb.local_rows(P,raw[raw[:,0]==step]);base=np.c_[u[:,12:14],u[:,11]]
            with np.load(args.b/f"reference_10A_mature_{step}.npz") as f:c=f["coeff"]
        bf=None
        if step==20000:
            with np.load(args.b/"bf_reference_t0p4.npz") as f:bf=tuple(f[k] for k in ("mu","w","wall"))
        samples.append((str(step),e.flat(base),c,False,bf,act))
    for name,y,c,man,bf,act in samples:
        z,cc,info=fit(y,c,man,act)
        met=lambda yy,co:e.full_metrics(P,N,Dn,GT,ip,e.unflat(yy,n),co,q,w,bf)
        info["metrics"]=met(z,cc);info["initial_metrics"]=met(y,c)
        if man:info["volume"]=a.volume_metrics(P,e.unflat(z,n),c,32)
        keys=("Un_RMS","Ut_RMS","max_Un","max_Ut","wall_compat_0_12_Pa_m","physical_div_RMS_s_inv","physical_cut_div_RMS_s_inv","OPDIV_RMS_s_inv","CDTP_RMS_s_inv")
        info["no_regression"]={k:bool(info["metrics"][k]<=info["initial_metrics"][k]*(1+1e-6)) for k in keys}
        if bf is not None:
            # Held-out common-grid subset. Near-wall and extraction shells
            # lie entirely inside this patch; exterior is patch-only.
            with np.load(args.b/"bf_reference_t0p4.npz") as bref:
                e.req(abs(float(bref["time"])-.4)<1e-10,"BF matched time")
                grid=bref["grid"];data=bref["data"];valid=bref["valid"]
                inside=(np.abs(grid[:,0])<=2)&(grid[:,1]<=2)&valid
                def local_bf(yy):
                    result={}
                    for lab,reg in (("near_wall",grid[:,3]==1),("extraction",grid[:,3]==2),("exterior_patch_only",grid[:,3]>=3)):
                        ii=inside&reg;ww=grid[ii,2]
                        uh=P.sample(e.unflat(yy,n),grid[ii,0],grid[ii,1])[0][:,:2]
                        ref=data[ii,:2];err=uh-ref
                        result[lab]={"count":int(ii.sum()),"relative":float(np.sqrt(np.sum(ww[:,None]*err**2)/np.sum(ww[:,None]*ref**2))),
                            "absolute_rms":float(np.sqrt(np.sum(ww[:,None]*err**2)/ww.sum()))}
                    return result
                info["BF_local_velocity"]=local_bf(z)
                info["BF_local_velocity_baseline"]=local_bf(y)
            for k in ("pressure_relative","traction_relative"):
                info["no_regression"]["BF_"+k]=bool(info["metrics"]["BF_wall_metrics"][k]<=info["initial_metrics"]["BF_wall_metrics"][k]*(1+1e-6))
        info["promotion"]=False
        report["samples"][name]=info
        np.savez_compressed(args.out/f"field_{name}.npz",xy=P.xy,initial=e.unflat(y,n),field=e.unflat(z,n),coeff_initial=c,coeff=cc)
        e.dump(args.out/"report.json",report)
        print(args.case,name,info["status"],info["residual_history"][-1],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--b",type=Path,required=True);ap.add_argument("--d",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True);ap.add_argument("--case",choices=("E5_LS","E5_RADIAL","E5_VELOCITY","E5_VP","E5_VP_DIV"),required=True)
    ap.add_argument("--capture",type=Path);ap.add_argument("--bdf-manufactured",action="store_true")
    ap.add_argument("--order",type=int,default=32);ap.add_argument("--threads",type=int,default=32);ap.add_argument("--max-iter",type=int,default=30)
    ap.add_argument("--map-mode",choices=("BASE","E5"),default="E5")
    ap.add_argument("--momentum-form",choices=("strong","weak","hybrid"),default="strong")
    args=ap.parse_args()
    with threadpool_limits(limits=args.threads):run(args)
