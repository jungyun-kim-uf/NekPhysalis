#!/usr/bin/env python3
"""Stage10G local mixed physical-domain PSPG solver.
Independent analytic manufactured loads; actual loads require new vector capture.
Not a production CFD implementation. No trace enforcement or BF fitting.
"""
import argparse,json,os
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag, lu_factor, lu_solve, eigvalsh, svd
from threadpoolctl import threadpool_limits
import Stage10A as a
import Stage10B as tb
import Stage10C as tc
import Stage10E as e

CASES=("SPLIT_CONTROL","MIXED","PSPG","SPLIT_E5","PSPG_E5","PSPG_STRONG")
A=a.A; NU=a.NU; ALPHA=1.5*A/a.DT; KAPPA=NU/A
def require(test,msg):
    if not test:raise RuntimeError(msg)
def local_mats(P,N,C,order):
    n=P.n; D=tc.div_matrix(P,"fluid",order)
    Gstrong=np.vstack([C["Gz"],C["Gr"]])
    # tau from max full native velocity stiffness eigenvalue in mass coordinates.
    m=np.diag(N["M"]); active=np.flatnonzero(~P.axis)
    s=1/np.sqrt(m)
    lamz=eigvalsh(s[:,None]*N["K"]*s[None,:],subset_by_index=[n-1,n-1])[0]
    lamar=eigvalsh((s[:,None]*(N["K"]+N["R"])*s[None,:])[np.ix_(active,active)],subset_by_index=[len(active)-1,len(active)-1])[0]
    tau=1/np.hypot(ALPHA,KAPPA*max(lamz,lamar))
    T=np.zeros((n,2*n)); blocks=[]
    for el,z,r,w,B,DZ,DR,rat in P.parts("fluid",order):
        ids=el["ids"]; X,R=el["X"],el["R"]
        prod=lambda x,y:np.einsum("qi,qj->qij",x,y).reshape(len(z),81)
        L=prod(X.derivative(z,der=2),R(r))+prod(X(z),R.derivative(r,der=2))+DR/r[:,None]
        Lr=L-B/r[:,None]**2
        Lr[:,P.axis[ids]]=0
        Az=ALPHA*B-KAPPA*L
        Ar=ALPHA*B-KAPPA*Lr;Ar[:,P.axis[ids]]=0
        T[np.ix_(ids,ids)]+=tau*DZ.T@(w[:,None]*Az)
        T[np.ix_(ids,ids+n)]+=tau*DR.T@(w[:,None]*Ar)
        blocks.append((el,z,r,w,B,DZ,DR,Az,Ar))
    H=block_diag(ALPHA*C["M"]+KAPPA*C["K"],ALPHA*C["M"]+KAPPA*(C["K"]+C["R"]))
    # Independent integration of sphere pressure/velocity boundary matrix.
    mu,r,w=P.wall(max(96,2*order))
    W=np.zeros((n,2*n))
    for el in P.els:
        if not el["cut"]:continue
        k=(mu<0) if el["i"]==1 else (mu>=0)
        B,_,_=P.basis(el,mu[k],r[k]);ids=el["ids"]
        W[np.ix_(ids,ids)]+=B.T@((-w[k]*mu[k])[:,None]*B)
        W[np.ix_(ids,ids+n)]+=B.T@((-w[k]*r[k])[:,None]*B)
    return H,D,Gstrong,T,tau,blocks,W
def source(P,blocks,tau,c,actual=None):
    n=P.n; f=np.zeros((2*n,)); g=np.zeros(n); exact_div=np.zeros(n)
    for el,z,r,w,B,DZ,DR,Az,Ar in blocks:
        ids=el["ids"]
        if actual is None:
            val,dz,dr=a.exact(z,r,c)
            load=ALPHA*val[:,:2] # independent exact steady-in-time Stokes history
            exact_div[ids]+=B.T@(w*(dz[:,0]+dr[:,1]+val[:,1]/r))
        else:
            # Actual element-local mass-weighted momentum force / local mass.
            # No global averaging of element-local AB convection values.
            load=B@actual[(el["i"],el["j"])]
        f[ids]+=B.T@(w*load[:,0]);f[ids+n]+=B.T@(w*load[:,1])
        g[ids]+=tau*(DZ.T@(w*load[:,0])+DR.T@(w*load[:,1]))
    return f,g,exact_div
def flux(P,c,order,adjoint,shift=0.):
    mu,r,w=P.wall(max(96,2*order));val,dz,dr=a.exact(mu,r,c)
    v=-KAPPA*(mu[:,None]*dz[:,:2]+r[:,None]*dr[:,:2])
    if adjoint:v+=(val[:,2]+shift)[:,None]*np.c_[mu,r]
    return e.flat(P.flux(mu,r,w,v))
def factor_scaled(L,rows,cols):
    # Row/column equilibration, diagnose rank rather than hiding with SVD cutoff.
    mat=L[np.ix_(rows,cols)]
    rs=1/np.maximum(np.linalg.norm(mat,axis=1),1e-30)
    cs=1/np.maximum(np.linalg.norm(rs[:,None]*mat,axis=0),1e-30)
    M=rs[:,None]*mat*cs[None,:]
    sv=svd(M,compute_uv=False)
    rank=int(np.sum(sv>sv[0]*1e-12))
    audit={"equilibrated_rank":rank,"size":len(sv),"condition":float(sv[0]/sv[-1]) if sv[-1]>0 else None}
    if rank!=len(sv):return None,audit
    lu=lu_factor(M)
    return lambda b:cs[:,None]*lu_solve(lu,rs[:,None]*b),audit
def run(args):
    P=a.Patch();n=P.n;N=P.assemble("native",9);C=P.assemble("fluid",args.order)
    fields,coeff,act,mask,cage,q,w,Dn,GT,audit=e.audit_source(args.d,P,N)
    B=np.column_stack([e.flat(f) for f in fields[:10]])/100
    Z=B.copy()
    if args.case in ("PSPG_E5","SPLIT_E5"):
        with np.load(Path(__file__).with_name("E5_map.npz")) as m:
            require(e.mx(m["xy"]-P.xy)<1e-12 and e.rel(m["target_map"],B+m["delta_target"])<1e-9,"E5 map")
            Z=m["target_map"].copy()
    fixed,p,v=e.fixed_indices(P,mask);free=np.r_[v,2*n+p];fi=np.flatnonzero(e.flat(fixed))
    X=e.extraction_matrix(P,q,w)
    H,D,Gs,T,tau,blocks,W=local_mats(P,N,C,args.order)
    adjoint=args.case!="PSPG_STRONG"
    G=-D.T if adjoint else Gs
    # For free trial/test DOFs, integration by parts: D + Gs^T = sphere boundary W
    green=e.rel((D+Gs.T)[np.ix_(p,v)],W[np.ix_(p,v)])
    require(green<1e-8,"physical Green identity")
    pspg=args.case in ("PSPG","PSPG_E5","PSPG_STRONG")
    if args.case in ("SPLIT_CONTROL","SPLIT_E5"):
        # Decoupled physical PPE, same physical momentum and boundary values.
        # Analytic pressure is harmonic; exact pressure flux independent of interpolation.
        L=np.block([[H,Gs],[np.zeros((n,2*n)),C["K"]]])
    else:
        L=np.block([[H,G],[D+(T if pspg else 0),tau*C["K"] if pspg else np.zeros((n,n))]])
    solve,aud=factor_scaled(L,free,free)
    out={"scope":__doc__,"case":args.case,"order":args.order,"threads":args.threads,"native_audit":audit,
         "tau":tau if pspg else 0.,"green_relative":green,"linear":aud,"samples":{},"CFD_steps":0}
    args.out.mkdir(parents=True,exist_ok=False)
    if solve is None:
        e.dump(args.out/"report.json",out);print(args.case,"rank failure");return
    # Fixed analytical lift response, except outer boundary and gauge anchor.
    # Pressure shift at mature state chosen to keep native mass-weighted cage mean.
    m=np.diag(N["M"]);lift=Z.copy()
    lift[np.r_[P.outer,P.outer,P.outer]]=0
    # For manufactured comparison fixed reference coefficients, not feedback iteration.
    def solution(rhs,target,operator=None,inverse=None):
        operator=L if operator is None else operator
        inverse=solve if inverse is None else inverse
        y=np.zeros_like(target);y[fi]=target[fi]
        y[free]=inverse(rhs[free]-operator[free]@y)
        return y
    cs={"classical":np.r_[0,A/(NU*np.sqrt(3/(4*np.pi))),np.zeros(8)],
        "mixed":np.array([-200.,400.,100.,-40.,-30.,5.,4.,-1.,2.,-.2])}
    if args.capture:
        # Actual scalar RHS replay and actual vector forcing must be from SAME run.
        actualdata=read_capture(args.capture,P,N,Dn,GT)
        for step in (20000,40000):
            if step in actualdata:cs[str(step)]=actualdata[step]["coeff"]
    else:actualdata={}
    for name,c in cs.items():
        actual=actualdata.get(int(name)) if name.isdigit() else None
        f,g,div=source(P,blocks,tau,c,actual["forces"] if actual else None)
        target=Z@c;shift=0.
        operator=L;inverse=solve
        split=args.case in ("SPLIT_CONTROL","SPLIT_E5")
        if actual is not None:
            base=actual["base"]
            # Preserve the exact captured constraints, modifying only analytical map
            # differences and their gauge. Verify archived masks match the replay.
            require(np.array_equal(actual["fixed"],fixed),"same-run masks differ from 10D")
            dtarget=(Z-B)@c
            dtarget[np.r_[P.outer,P.outer,P.outer]]=0.
            dtarget[2*n:][P.inside]-=np.average(dtarget[2*n:][cage],weights=m[cage])
            target=e.flat(base)+dtarget
            shift=np.average(target[2*n:][cage]-(Z@c)[2*n:][cage],weights=m[cage])
            if split:
                Hn=block_diag(ALPHA*N["M"]+KAPPA*N["K"],ALPHA*N["M"]+KAPPA*(N["K"]+N["R"]))
                Gn=np.vstack([N["Gz"],N["Gr"]])
                operator=np.block([[Hn,Gn],[np.zeros((n,2*n)),N["K"]]])
                inverse,native_rank=factor_scaled(operator,free,free)
                require(inverse is not None,"native split rank")
                rhs=np.r_[actual["native_force"],actual["native_rhs"]]
            else:
                rhs=np.r_[f+flux(P,c,args.order,adjoint,shift),g if pspg else np.zeros(n)]
        elif split:
            rhs=np.r_[f+flux(P,c,args.order,False),P.exact_flux(c,max(96,2*args.order))[:,2]]
        else:
            rhs=np.r_[f+flux(P,c,args.order,adjoint,shift),g if pspg else np.zeros(n)]
        y=solution(rhs[:,None],target[:,None],operator,inverse)[:,0]
        # Actual forcing, history, and artificial outer boundary remain frozen.
        if actual is not None:
            lift2=lift.copy()
            shifts=-np.average(lift2[2*n:][cage],axis=0,weights=m[cage])
            lift2[2*n:][P.inside]+=shifts
            load=np.zeros((3*n,10)) if split else np.column_stack([np.r_[flux(P,np.eye(10)[j],args.order,adjoint,shifts[j]),np.zeros(n)] for j in range(10)])
            Y=solution(load,lift2,operator,inverse);J=X@Y
            dc=np.linalg.solve(np.eye(10)-J,X@y-c)
            eq=y+Y@dc
            eqrhs=rhs+load@dc
            eqc=c+dc
        else:
            eq=y;eqrhs=rhs;eqc=c;J=None
        bf=None
        if name=="20000" and args.b:
            with np.load(args.b/"bf_reference_t0p4.npz") as f:bf=tuple(f[k] for k in ("mu","w","wall"))
        vals=e.unflat(eq,n);metrics=e.full_metrics(P,N,Dn,GT,p,vals,eqc,q,w,bf)
        r=operator@eq-eqrhs
        res={"momentum_relative":e.norm(r[v])/max(e.norm((operator@eq)[v])+e.norm(eqrhs[v]),1e-30),
             "continuity_or_ppe_relative":e.norm(r[2*n+p])/max(e.norm(operator[2*n+p,:n]@eq[:n])+e.norm(operator[2*n+p,n:2*n]@eq[n:2*n])+e.norm(operator[2*n+p,2*n:]@eq[2*n:])+e.norm(eqrhs[2*n+p]),1e-30),
             "continuity_or_ppe_absolute":e.norm(r[2*n+p])}
        require(max(res["momentum_relative"],res["continuity_or_ppe_relative"])<1e-8,"linear solve residual")
        rec={"metrics":metrics,"linear_residual":res,"unmodified_physical_weak_div_norm":e.norm((D@eq[:2*n])[p]),"coeff_error_relative":e.rel(X@eq,eqc)}
        if actual is None:
            rec["exact_independent_weak"]=P.exact_weak(c,args.order)
            rec["exact_continuity_weak_norm"]=e.norm(div[p])
            rec["volume"]=a.volume_metrics(P,vals,c,32)
        else:
            rec.update(baseline=e.full_metrics(P,N,Dn,GT,p,base,c,q,w,bf),native_replay=actual["audit"],frozen_feedback_radius=float(max(abs(np.linalg.eigvals(.99*np.eye(10)+.01*J)))),coefficient_shift_relative=e.rel(eqc,c),
                       pre_feedback_native_field_relative=e.rel(y,e.flat(base)),frozen_feedback_condition=float(np.linalg.cond(np.eye(10)-J)))
            if args.case=="SPLIT_CONTROL":
                require(e.mx(e.unflat(y,n)-base)<1e-3,"actual native split control failed to reproduce captured field")
        out["samples"][name]=rec
        np.savez_compressed(args.out/f"field_{name}.npz",xy=P.xy,field=vals,coeff=eqc)
    e.dump(args.out/"report.json",out)
    print(args.case,"COMPLETE, 0 CFD steps")
def read_capture(root,P,N,Dn,GT,audit_all=False):
    # Source vector fields are not in earlier 10B archive: require Stage10G capture.
    require((root/"TG_COMPLETE").is_file(),"capture incomplete")
    paths=sorted(root.glob("tg_vector_rank*.dat"));require(len(paths)==32,"rank files")
    rows=np.vstack([np.loadtxt(x,ndmin=2) for x in paths if x.stat().st_size])
    require(rows.shape[1]==36 and np.isfinite(rows).all(),"vector schema")
    ps=sorted(root.glob("tb_rows_rank*.dat"))
    require(len(ps)==32,"pressure files")
    rr=np.vstack([np.loadtxt(x,ndmin=2) for x in ps if x.stat().st_size])
    _,_,com,last,rec=a.sp.coefficient_history(root)
    require(last in (10,40000) and rec<1e-10,"coefficient history")
    require((root/"QH_COMPLETE").read_text().strip()==f"{last} 32","CFD completion")
    hist=np.loadtxt(root/"tb_rhs_history.dat",ndmin=2)
    expected=tuple(k for k in (1,2,3,10,100,1000,2500,5000,10000,19998,19999,20000,20001,20002,30000,39998,39999,40000) if k<=last)
    require(np.array_equal(hist[:,0],expected),"history sample coverage")
    require(rows.shape==(648*len(expected),36) and rr.shape==(648*len(expected),52),"capture row coverage")
    data={}
    n=P.n
    for step in (expected if audit_all else (20000,40000)):
        x=rows[rows[:,0]==step];r=rr[rr[:,0]==step]
        if not len(x):continue
        require(x.shape==(648,36) and len(np.unique(x[:,1:4],axis=0))==648,"vector coverage")
        bd1=float(hist[hist[:,0]==step,2][0]);alpha=bd1*A/a.DT
        require(np.max(abs(x[:,33]-bd1))<1e-12 and np.all(x[:,7]>0),"BDF / mass")
        require(np.max(abs(x[:,4]-step*a.DT))<1e-10,"physical time")
        require(step<3 or abs(bd1-1.5)<1e-12,"BDF2")
        u,_=tb.local_rows(P,r);base=np.c_[u[:,12:14],u[:,11]]
        forces={};F=np.zeros((n,2));V=np.zeros((n,2));ACC=np.zeros((n,2));counts=np.zeros(n)
        for el in P.els:
            ids=el["ids"];d,ix=P.tree.query(x[:,5:7]/A)
            eidset=np.unique(x[np.isin(ix,ids)&(d<1e-10),1])
            # Select element by all 81 local node coordinates, not shared coordinates alone.
            hits=[]
            for eid in eidset:
                y=x[x[:,1]==eid]
                dist,ind=P.tree.query(y[:,5:7]/A)
                if len(y)==81 and set(ind)==set(ids):hits.append((y,ind))
            require(len(hits)==1,"element mapping")
            y,ind=hits[0];order=np.argsort(ind);y=y[order];ind=ind[order]
            require(np.array_equal(ind,ids),"element node order")
            require(e.mx(y[:,27:30]-base[ids])<1e-8,"same-run final field")
            forces[(el["i"],el["j"])]=A*y[:,9:11]/y[:,7,None]
            np.add.at(F,ids,y[:,9:11]);np.add.at(V,ids,y[:,25:27])
            np.add.at(ACC,ids,y[:,34:36]);np.add.at(counts,ids,1)
        p=np.flatnonzero((u[:,2]>.5)&~P.outer)
        v=np.r_[np.flatnonzero((u[:,3]>.5)&~P.outer),n+np.flatnonzero((u[:,4]>.5)&~P.outer&~P.axis)]
        m=np.diag(N["M"])
        H=block_diag(alpha*N["M"]+KAPPA*N["K"],alpha*N["M"]+KAPPA*(N["K"]+N["R"]))
        G=np.vstack([N["Gz"],N["Gr"]])
        f=e.flat(F)/A**2
        mom=e.rel((H@e.flat(base[:,:2])+G@base[:,2])[v],f[v])
        # Native pressure volume action, from same B-W vector and actual binvm1.
        acc=ACC/counts[:,None]
        inner=~P.outer
        accel_replay=e.rel(((F-V)*u[:,0,None])[inner],acc[inner])
        require(accel_replay<1e-8,"independent interior acceleration replay")
        current=alpha*e.flat(np.c_[m*base[:,0],m*base[:,1]])
        mom_net=e.rel((H@e.flat(base[:,:2])+G@base[:,2]-current)[v],(f-current)[v])
        pv=A**2*(GT@e.flat(acc))
        pressure=e.rel(pv[p],u[p,24]) # local_rows column 14+10 actual volume
        rhs=(u[:,28]-u[:,14])/A
        replay=e.rel((N["K"]@base[:,2])[p],rhs[p])
        # Absolute fallback for startup rows whose exact RHS is nearly zero.
        checks={"momentum_relative":mom,"momentum_net_relative":mom_net,
                "acceleration_replay_relative":accel_replay,
                "pressure_volume_relative":pressure,"pressure_rhs_relative":replay}
        require(mom<1e-3 and (mom_net<1e-2 or step<=3) and pressure<1e-6 and replay<1e-3,
                f"native same-run replay failed at {step}: {checks}")
        data[step]={"base":base,"coeff":com[step-1],"forces":forces,"native_force":f,"native_rhs":rhs,"fixed":np.c_[~(u[:,3]>.5)|P.outer,~(u[:,4]>.5)|P.outer|P.axis,~(u[:,2]>.5)|P.outer],
                    "audit":{"momentum_relative":mom,"momentum_net_relative":mom_net,"acceleration_replay_relative":accel_replay,"pressure_volume_relative":pressure,"pressure_rhs_relative":replay}}
    require(data,"no mature steps in capture; short capture only verifies I/O")
    return data
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--d",type=Path,required=True);ap.add_argument("--b",type=Path)
    ap.add_argument("--capture",type=Path);ap.add_argument("--case",choices=CASES,required=True)
    ap.add_argument("--out",type=Path,required=True);ap.add_argument("--order",type=int,default=48);ap.add_argument("--threads",type=int,default=32)
    args=ap.parse_args()
    require(args.threads>0,"threads")
    with threadpool_limits(limits=args.threads):run(args)
