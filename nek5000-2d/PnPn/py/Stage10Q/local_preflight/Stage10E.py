#!/usr/bin/env python3
"""Stage10E: coefficient-linear interior target map design, not a CFD solver.
Five independent designs, identical P8 masks, exact exterior Lamb values.
Train on 10 unit modes only; evaluate independent mixtures and actual frozen fields.
Never modify original fields, source files, or production equations.
"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[k]="1"
import argparse, hashlib, json, shutil, subprocess, tarfile
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor,cho_solve,null_space,block_diag
from scipy.optimize import minimize
from scipy.sparse import csr_matrix, coo_matrix, vstack
from numpy.polynomial.legendre import Legendre
import Stage10A as ta
import Stage10C as tc
import Stage10D as td
sp=ta.sp
A=ta.A
NU=ta.NU
DT=ta.DT
CASES=("E1_U_ONLY","E2_P_CORE","E3_UP_CORE","E4_UP_ALL","E5_UP_SOLVED")
PRIMARY=("OPDIV","CDTP","physical_div","wall_pn","Un","Ut","extract")
SLACK=1e-6
# These are explicit design study bounds, NOT production tuning parameters.
U_BUDGET=.25
P_BUDGET=1.0
HERE=Path(__file__).resolve().parent
def req(x,m):
    if not x: raise RuntimeError(m)
def sha(p):
    h=hashlib.sha256()
    with open(p,"rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()
def norm(x):return float(np.linalg.norm(x))
def rel(x,y):return norm(x-y)/max(norm(y),1e-30)
def mx(x):return float(np.max(np.abs(x))) if np.size(x) else 0.
def dump(p,x):
    tmp=p.with_suffix(p.suffix+".tmp")
    tmp.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
    tmp.replace(p)
def flat(x):return x.T.reshape(-1)
def unflat(x,n):return x.reshape(3,n).T
def check(out):
    for line in (out/"INPUT_SHA256.txt").read_text().splitlines():
        h,n=line.split(maxsplit=1)
        req(sha(out/n.strip())==h,"input hash mismatch: "+n)
def audit_source(prev,P,N):
    d=prev/"P8_D_NATIVE"
    req((d/"TD_COMPLETE").read_text().strip()=="28 divergence probes complete","10D incomplete")
    req("STAGE10D PROBE COMPLETE" in (d/"qh_runtime.log").read_text(),"10D runtime marker")
    checked=[]
    for line in (d/"QH_INPUT_SHA256.txt").read_text().splitlines():
        h,n=line.split(maxsplit=1);n=n.strip()
        if (d/n).is_file():
            req(sha(d/n)==h,"10D source hash "+n);checked.append(n)
    paths=sorted(d.glob("td_rows_rank*.dat"))
    req(len(paths)==32,"10D rank count")
    rows=np.vstack([np.loadtxt(f,ndmin=2) for f in paths if f.stat().st_size])
    req(rows.shape==(18144,22) and np.isfinite(rows).all(),"10D raw records")
    with np.load(prev/"TD_native_fields.npz") as f:
        fields,ops,xy,coeff,mask,cage,mass=[f[k] for k in ("fields","operators","xy","coeff","mask","pressure_cage","mass")]
    req(fields.shape==(28,P.n,3) and ops.shape==(28,P.n,2),"10D stored shape")
    req(mx(P.xy-xy)<1e-12,"10D geometry")
    D=tc.div_matrix(P,"native",9)
    G=np.hstack([N["Gz"].T,N["Gr"].T])
    inner=~P.outer
    mx_action=mx_replay=mx_asm=mx_mass=0.;control=[];checks=[]
    for k in range(28):
        rr=rows[rows[:,0]==k+1]
        req(len(rr)==648 and len(np.unique(rr[:,1:4],axis=0))==648,"10D missing/duplicate probe row")
        dist,ids=P.tree.query(rr[:,4:6]/A)
        req(mx(dist)<1e-10,"10D raw geometry")
        uniq,first=np.unique(ids,return_index=True)
        req(np.array_equal(uniq,np.arange(P.n)),"10D unique nodes")
        vals=rr[first,12:15];op=rr[first][:,[16,18]]
        req(np.array_equal(rr[:,9:12]>.5,mask[ids]) and np.array_equal(rr[:,21]>.5,cage[ids]),"10D masks")
        req(mx(vals[ids]-rr[:,12:15])<1e-9,"10D shared field")
        loc=np.zeros((P.n,2));np.add.at(loc,ids,rr[:,[15,17]])
        mx_asm=max(mx_asm,mx(loc[inner]-op[inner]))
        mx_replay=max(mx_replay,mx(vals-fields[k]),mx(op-ops[k]))
        mm=1/rr[first,7];mx_mass=max(mx_mass,rel(mm[inner],(A**3*np.diag(N["M"]))[inner]))
        vel=flat(vals[:,:2])
        pred=A*A*np.column_stack([D@vel,G@vel])
        action=[rel(pred[inner,j],op[inner,j]) for j in range(2)]
        mx_action=max(mx_action,*action)
        checks.append(action)
        if k>=26:control.append(rel(op[inner,0],(k-25)/A*mm[inner]))
    req(mx_replay<1e-9 and mx_asm<1e-11 and mx_action<1e-8 and max(control)<1e-8 and mx_mass<1e-8,"10D independent replay failed")
    q,w=np.loadtxt(d/"QH_RULE.dat").T
    req(len(q)==96 and mx(np.c_[q,w]-sp.split_rule(16))<1e-12,"QE16")
    pre=json.loads((prev/"TD_preflight.json").read_text())
    req(mx(coeff[:10]-100*np.eye(10))<1e-12,"basis scale")
    actual=np.array(pre["actual_coeff"])
    req(actual.shape==(2,10),"actual coefficient shape")
    # combined HN5 fields must be independent probes, not reconstructed data.
    mix_errors=[rel(np.tensordot(coeff[-1]/100,fields[k:k+10],axes=1),fields[k+11]) for k in (0,12)]
    req(max(mix_errors)<1e-12,"unit-mode superposition")
    audit={"checked_manifest_files":checked,"raw_rows":list(rows.shape),"rank_files":len(paths),
           "max_raw_vs_npz":mx_replay,"assembly_max_absolute_inner":mx_asm,
           "mass_relative_inner":mx_mass,"max_native_action_relative":mx_action,
           "linear_control_relative":control,"basis_superposition_relative":mix_errors,
           "probe_action_relative":checks,"source_npz_sha256":sha(prev/"TD_native_fields.npz"),
           "source_audit_sha256":sha(prev/"TD_audit.json")}
    return fields,coeff,actual,mask,cage,q,w,D,G,audit
def fixed_indices(P,mask):
    fixed=np.c_[~mask[:,0]|P.outer,~mask[:,1]|P.outer|P.axis,~mask[:,2]|P.outer]
    p=np.flatnonzero(~fixed[:,2])
    v=np.r_[np.flatnonzero(~fixed[:,0]),P.n+np.flatnonzero(~fixed[:,1])]
    return fixed,p,v
def response_factory(P,N,fixed,p,v,steady=False):
    n=P.n;K=N["K"]
    H=block_diag(NU/A*K,NU/A*(K+N["R"]))
    if not steady:
        H+=block_diag(1.5*A/DT*N["M"],1.5*A/DT*N["M"])
    G=np.vstack([N["Gz"],N["Gr"]])
    kp=cho_factor(K[np.ix_(p,p)])
    hv=cho_factor(H[np.ix_(v,v)])
    pf=fixed[:,2]
    vf=np.r_[fixed[:,0],fixed[:,1]]
    def solve(T):
        # All prescribed values in T, zero source. For increments, T has zero outer rows.
        PP=np.zeros((n,T.shape[1]));U=np.zeros((2*n,T.shape[1]))
        PP[pf]=T[2*n:][pf]
        U[vf]=T[:2*n][vf]
        PP[p]=cho_solve(kp,-K[p]@PP)
        U[v]=cho_solve(hv,-H[v]@U-G[v]@PP)
        pres=norm(K[p]@PP)/max(norm(K[np.ix_(p,np.flatnonzero(pf))]@PP[pf]),1e-30)
        mom=norm(H[v]@U+G[v]@PP)/max(norm(H[np.ix_(v,np.flatnonzero(vf))]@U[vf])+norm(G[v]@PP),1e-30)
        req(pres<1e-8 and mom<1e-8,"linear inverse response closure")
        return np.vstack([U,PP]),dict(pressure_closure=pres,momentum_closure=mom)
    return solve,H,G
def support_matrix(P,N,fixed,cage):
    n=P.n;mass=np.diag(N["M"]);r=np.hypot(*P.xy.T)
    support=P.inside&(r>=.5-1e-12)
    u=np.r_[np.flatnonzero(support&fixed[:,0]&~P.outer),n+np.flatnonzero(support&fixed[:,1]&~P.outer&~P.axis)]
    core=np.flatnonzero(P.inside&fixed[:,2]&~cage)
    pc=np.flatnonzero(cage)
    req(len(u)>0 and len(core)>0 and len(pc)>1,"empty support")
    req(np.all(P.inside[pc]) and np.all(fixed[pc,2]),"pressure cage support")
    T=np.zeros((3*n,len(u)+len(core)+len(pc)-1))
    T[u,np.arange(len(u))]=1/np.sqrt(np.r_[mass,mass][u])
    T[2*n+core,len(u)+np.arange(len(core))]=1/np.sqrt(mass[core])
    Z=null_space(np.sqrt(mass[pc])[None,:])
    T[np.ix_(2*n+pc,np.arange(len(u)+len(core),T.shape[1]))]=Z/np.sqrt(mass[pc,None])
    req(mx(mass[pc]@T[2*n+pc])<1e-12,"gauge anchor")
    return T,u,core,pc,mass
def extraction_matrix(P,q,w):
    n=P.n;r=np.sqrt(1-q*q);B=P.sample(np.eye(n),1.14*q,1.14*r)[0]
    X=np.zeros((10,3*n))
    for k in range(1,6):
        L=Legendre.basis(k);s=np.sqrt((2*k+1)/(4*np.pi))
        Y=s*L(q);dy=-s*r*L.deriv()(q)
        v=w*Y-np.sum(w*Y)*w/w.sum()
        rhs=np.zeros((2,3*n))
        rhs[0,2*n:]=2*np.pi*A*A/NU**2*(v@B)
        rhs[1,:n]=2*np.pi*A/NU*((-w*dy*r)@B)
        rhs[1,n:2*n]=2*np.pi*A/NU*((w*dy*q)@B)
        X[2*(k-1):2*k]=np.linalg.solve(sp.extraction_matrix(k,1.14),rhs)
    return X
def features(P,N,D,G,p,X,order):
    """Linear residual features. Quadrature-normalized row norms.
    Exact Lamb targets used only where known (no BF or actual snapshots)."""
    n=P.n
    mu,r,w=P.wall(96 if order<=32 else 160);sw=np.sqrt(w/w.sum())
    B,Z,R=P.sample(np.eye(n),mu,r)
    zero=np.zeros_like(B)
    cent=lambda a:a-np.average(a,axis=0,weights=w)
    cat=lambda a,b,c:np.hstack([a,b,c])
    wmat=lambda a:sw[:,None]*a
    szz=2*NU/A*Z;srr=2*NU/A*R;szr_u=NU/A*R;szr_r=NU/A*Z
    shear_u=-r[:,None]*(mu[:,None]*szz+r[:,None]*szr_u)+mu[:,None]*(mu[:,None]*szr_u)
    shear_r=-r[:,None]*(r[:,None]*szr_r)+mu[:,None]*(mu[:,None]*szr_r+r[:,None]*srr)
    nt_u=mu[:,None]*(mu[:,None]*szz+r[:,None]*szr_u)+r[:,None]*(mu[:,None]*szr_u)
    nt_r=mu[:,None]*(r[:,None]*szr_r)+r[:,None]*(mu[:,None]*szr_r+r[:,None]*srr)
    f={
      "Un":(wmat(cat(mu[:,None]*B,r[:,None]*B,zero)),np.zeros((len(mu),10))),
      "Ut":(wmat(cat(-r[:,None]*B,mu[:,None]*B,zero)),np.zeros((len(mu),10))),
      "wall_p":(wmat(cat(zero,zero,cent(B))),None),
      "wall_pn":(wmat(cat(zero,zero,(mu[:,None]*Z+r[:,None]*R)/A)),None),
      "shear":(wmat(cat(shear_u,shear_r,zero)),None),
      "normal_traction":(wmat(cat(nt_u,nt_r,-cent(B))),None),
      "wall_div":(wmat(cat(Z/A,(R+B/r[:,None])/A,zero)),np.zeros((len(mu),10))),
      "extract":(X,100*np.eye(10)),
    }
    vals=[];pns=[];sh=[];nt=[]
    for c in 100*np.eye(10):
        vv,dz,dr=ta.exact(mu,r,c)
        tr,_=sp.wall_values(np.c_[vv,dz[:,0]/A,dr[:,0]/A,dz[:,1]/A,dr[:,1]/A],mu,w/w.sum())
        vals.append(sw*tr[:,2]);pns.append(sw*(mu*dz[:,2]+r*dr[:,2])/A)
        sh.append(sw*tr[:,3]);nt.append(sw*tr[:,4])
    for key,val in [("wall_p",vals),("wall_pn",pns),("shear",sh),("normal_traction",nt)]:
        f[key]=(f[key][0],np.array(val).T)
    m=np.diag(N["M"])[p]
    for key,M in [("OPDIV",D),("CDTP",G)]:
        M=M[p]/(A*np.sqrt(m*m.sum())[:,None])
        f[key]=(np.hstack([M,np.zeros((len(p),n))]),np.zeros((len(p),10)))
    # Physical strong divergence and volume velocity error.
    # Sparse assembly preserves physical quadrature rows (not projected moments).
    drs=[];vzs=[];vrs=[];vz=[];vr=[];weights=[]
    for e,z,r,w,B,DZ,DR,rat in P.parts("fluid",order):
        ids=e["ids"];k=len(w);idx=np.repeat(np.arange(k),81)
        sw=np.sqrt(w)
        dv=coo_matrix((np.c_[(DZ/A)*sw[:,None],((DR+rat)/A)*sw[:,None]].ravel(),
               (np.repeat(np.arange(k),162),np.tile(np.r_[ids,n+ids],k))),shape=(k,3*n)).tocsr()
        drs.append(dv)
        vzs.append(coo_matrix(((sw[:,None]*B).ravel(),(idx,np.tile(ids,k))),shape=(k,3*n)).tocsr())
        vrs.append(coo_matrix(((sw[:,None]*B).ravel(),(idx,np.tile(n+ids,k))),shape=(k,3*n)).tocsr())
        ex=np.stack([ta.exact(z,r,c)[0] for c in 100*np.eye(10)],axis=2)
        vz.append(sw[:,None]*ex[:,0]);vr.append(sw[:,None]*ex[:,1]);weights.append(w.sum())
    den=np.sqrt(sum(weights));div=vstack(drs)/den
    f["physical_div"]=(div,np.zeros((div.shape[0],10)))
    f["volume_velocity"]=(vstack(vzs+vrs)/den,np.vstack(vz+vr)/den)
    return f
def feature_quads(features,B,R):
    # Q, linear vector, baseline squared error, in physical units.
    out={}
    for key,(L,t) in features.items():
        Z=L@R; b=L@B-t
        out[key]=(np.asarray(Z.T@Z),np.asarray(Z.T@b),np.sum(b*b,axis=0))
    return out
def prepare(args):
    prev=args.previous.resolve();out=args.out.resolve()
    req(not out.exists(),"output exists; use fresh path")
    P=ta.Patch();N=P.assemble("native",9)
    fields,coeff,actual,mask,cage,q,w,D,G,audit=audit_source(prev,P,N)
    fixed,p,v=fixed_indices(P,mask)
    T,u,core,pc,mass=support_matrix(P,N,fixed,cage)
    B=np.stack([flat(x) for x in fields[:10]],axis=1)
    solve_s,_,_=response_factory(P,N,fixed,p,v,True)
    solve_b,_,_=response_factory(P,N,fixed,p,v,False)
    S,sc=solve_s(B);RS,rsc=solve_s(T);RB,rbc=solve_b(T)
    X=extraction_matrix(P,q,w)
    for i in range(28):
        samples=P.sample(fields[i],1.14*q,1.14*np.sqrt(1-q*q))[0]
        req(rel(X@flat(fields[i]),sp.raw_from_rule(q,w,*samples.T))<1e-8,"extraction operator replay")
    F=features(P,N,D,G,p,X,32)
    tq=feature_quads(F,B,T)
    sq=feature_quads(F,S,RS)
    # Trust budgets use dimensionless SEM mass; coordinate columns orthonormal.
    ub=U_BUDGET*np.linalg.norm(B[u]*np.sqrt(np.r_[mass,mass][u,None]),axis=0)
    pb=P_BUDGET*np.linalg.norm(B[2*P.n+np.r_[core,pc]]*np.sqrt(mass[np.r_[core,pc],None]),axis=0)
    req(np.all(ub>0) and np.all(pb>0),"zero basis trust budget")
    out.mkdir(parents=True)
    for name in CASES:(out/name).mkdir()
    data=dict(B=B,S=S,T=T,RS=RS,RB=RB,coeff=coeff,actual=actual,fields=fields,mask=mask,
          cage=cage,xy=P.xy,q=q,w=w,ub=ub,pb=pb,u=u,core=core,pc=pc,
          mass=mass,fixed=fixed,X=X)
    for pre,quads in [("T",tq),("S",sq)]:
        for name,(Q,L,C) in quads.items():
            data[pre+"_"+name+"_Q"]=Q;data[pre+"_"+name+"_L"]=L;data[pre+"_"+name+"_C"]=C
    np.savez_compressed(out/"design_input.npz",**data)
    pre=dict(scope=__doc__,audit=audit,steps=0,cores_per_case=32,cases=CASES,
        ghost_components=len(u),pressure_core_nodes=len(core),pressure_cage_nodes=len(pc),
        independent_pressure_cage_directions=len(pc)-1,free_p=len(p),free_u=len(v),
        velocity_budget=U_BUDGET,pressure_budget=P_BUDGET,cap_relative_slack=SLACK,
        training_metrics=list(F),primary_objective=list(PRIMARY),
        response_closures={"steady_baseline":sc,"steady_increments":rsc,"BDF2_increments":rbc},
        training="100 times each independent coefficient; no mature snapshots or BF in fit",
        evaluation="10 unit probes, classical, actual HN5 combination, 18 deterministic synthetic mixed coefficients, 2 actual mature snapshots")
    if args.bf:
        shutil.copy2(args.bf,out/"bf_reference_t0p4.npz")
        pre["bf_sha256"]=sha(out/"bf_reference_t0p4.npz")
        req(pre["bf_sha256"]=="f3933c8b72049911f363d11503294f50b21b5ea7ef419cfc9f1e7be976fd1350","unexpected BF reference")
    dump(out/"preflight.json",pre)
    names=["design_input.npz","preflight.json"]+["bf_reference_t0p4.npz"]*bool(args.bf)
    (out/"INPUT_SHA256.txt").write_text("".join(f"{sha(out/n)}  {n}\n" for n in names))
    check(out);print("Stage10E prepare PASS",pre["ghost_components"],pre["pressure_core_nodes"],flush=True)
def design_indices(d,case):
    nu=len(d["u"]);nc=len(d["core"]);n=d["T"].shape[1]
    if case=="E1_U_ONLY": return np.arange(nu)
    if case=="E2_P_CORE": return np.arange(nu,nu+nc)
    if case=="E3_UP_CORE": return np.arange(nu+nc)
    return np.arange(n)
def evaluate_quad(Q,L,C,x):
    return float(x@(Q@x)+2*L@x+C)
def fit(args):
    out=args.out;check(out);case=args.case
    rank=args.rank if args.rank is not None else int(os.environ["SLURM_PROCID"])
    req(0<=rank<10,"unit basis rank")
    target=out/case/f"basis_{rank+1:02d}.npz"
    req(not target.exists(),"basis output exists")
    with np.load(out/"design_input.npz") as d:
        ids=design_indices(d,case);nu=len(d["u"])
        scale=np.where(ids<nu,d["ub"][rank],d["pb"][rank])
        keys=[k[2:-2] for k in d.files if k.startswith("T_") and k.endswith("_Q")]
        Qs={}; obj=[]
        for pre in ("T","S") if case=="E5_UP_SOLVED" else ("T",):
            for name in keys:
                Q=d[f"{pre}_{name}_Q"][np.ix_(ids,ids)]*scale[:,None]*scale[None,:]
                l=d[f"{pre}_{name}_L"][ids,rank]*scale;C=float(d[f"{pre}_{name}_C"][rank])
                # Numerical floor only for exact/near-zero modes. Report raw residuals too.
                floor={"extract":1e-9,"wall_pn":1e-8,"OPDIV":1e-8,"CDTP":1e-8,
                       "physical_div":1e-8,"wall_div":1e-8}.get(name,1e-11)
                cap=max(np.sqrt(max(C,0))*(1+SLACK),floor)
                if norm(Q)+norm(l)<1e-26:
                    continue # invariant metric: validated separately at merge/evaluation
                item=(Q/cap**2,l/cap**2,C/cap**2)
                Qs[pre+"_"+name]=item
                if name in PRIMARY and C>floor**2:
                    obj.append(item)
        req(len(obj)>0,"no active objective")
        n=len(ids)
        Q=sum(x[0] for x in obj)/len(obj);l=sum(x[1] for x in obj)/len(obj);C=sum(x[2] for x in obj)/len(obj)
        def fun(x):return evaluate_quad(Q,l,C,x)
        def jac(x):return 2*(Q@x+l)
        cons=[dict(type="ineq",fun=lambda x,t=t:1-evaluate_quad(*t,x),
                   jac=lambda x,t=t:-2*(t[0]@x+t[1])) for t in Qs.values()]
        for k in (ids<nu,ids>=nu):
            if k.any():
                kk=k.astype(float)
                cons.append(dict(type="ineq",fun=lambda x,k=kk:1-float((x*k)@x),jac=lambda x,k=kk:-2*x*k))
        res=minimize(fun,np.zeros(n),jac=jac,method="SLSQP",bounds=[(-1,1)]*n,
                  constraints=cons,options=dict(ftol=1e-9,maxiter=350,disp=False))
        xx=res.x
        def violation_at(x):
            return max([0.]+[max(0.,-float(c["fun"](x))) for c in cons])
        finite=bool(np.isfinite(xx).all())
        violation=violation_at(xx) if finite else None
        # Convex feasibility along a ray from the known feasible baseline.
        # Recover a feasible descent even when SLSQP reaches its iteration
        # limit. This certifies only the candidate bounds, NOT optimality.
        ray=1.
        if finite and violation>1e-8:
            lo,hi=0.,1.
            for _ in range(60):
                mid=(lo+hi)/2
                if violation_at(mid*xx)<=1e-10:lo=mid
                else:hi=mid
            ray=lo
        trial=ray*xx if finite else np.zeros(n)
        final_violation=violation_at(trial)
        admissible=bool(finite and final_violation<=2e-7 and fun(trial)<=fun(np.zeros(n))+1e-10)
        x=trial if admissible else np.zeros(n)
        delta=np.zeros(d["T"].shape[1]);delta[ids]=scale*x
        metrics={}
        for pre in ("T","S"):
            for name in keys:
                c=float(d[f"{pre}_{name}_C"][rank]);v=evaluate_quad(d[f"{pre}_{name}_Q"],d[f"{pre}_{name}_L"][:,rank],c,delta)
                metrics[pre+"_"+name]={"base":float(np.sqrt(max(0,c))),"trial":float(np.sqrt(max(0,v)))}
        np.savez_compressed(target,delta=delta)
        dump(target.with_suffix(".json"),dict(case=case,basis=rank+1,success=bool(res.success),message=str(res.message),
             iterations=int(res.nit),admissible=admissible,max_raw_violation=violation,
             feasible_ray_fraction=ray,final_violation=final_violation,optimality_certified=False,
             objective_before=fun(np.zeros(n)),objective_after=fun(x),
             velocity_budget_used=norm(x[ids<nu]),pressure_budget_used=norm(x[ids>=nu]),metrics=metrics))
    print(case,"unit",rank+1,"admissible",admissible,"objective",fun(x),flush=True)
def merge(args):
    out=args.out;check(out);case=args.case
    target=out/case/"candidate_map.npz"
    req(not target.exists(),"map exists")
    with np.load(out/"design_input.npz") as d:
        alpha=np.column_stack([np.load(out/case/f"basis_{k+1:02d}.npz")["delta"] for k in range(10)])
        Delta=d["T"]@alpha;DeltaS=d["RS"]@alpha;DeltaB=d["RB"]@alpha
        n=len(d["xy"]);vel=Delta[:2*n].reshape(2,n,10)
        P=ta.Patch();s=np.hypot(*P.xy.T)
        req(mx(vel[:,~(P.inside&(s>=.5-1e-12))])==0 and mx(vel[1,P.axis])==0,"velocity support violation")
        req(mx(Delta[2*n:][~P.inside])==0,"pressure outside changed")
        if case in ("E1_U_ONLY","E2_P_CORE","E3_UP_CORE"):
            req(mx(Delta[2*n:][d["cage"]])==0,"pressure cage changed")
        req(mx(d["mass"][d["cage"]]@Delta[2*n:][d["cage"]])<1e-12,"pressure gauge mean")
        # Frozen loop for full candidate target, identical model to 10D.
        N=P.assemble("native",9);fixed,p,v=fixed_indices(P,d["mask"])
        solve_b,H,G=response_factory(P,N,fixed,p,v,False)
        base=np.array(d["B"]);B=base+Delta
        def loop(B):
            Z=B.copy();Z[np.r_[P.outer,P.outer,P.outer]]=0
            # preserve radial axis, fixed pressure cage mean, subtract from all interior.
            sh=np.average(Z[2*n:][d["cage"]],axis=0,weights=d["mass"][d["cage"]])
            Z[2*n:][P.inside]-=sh
            Y,cl=solve_b(Z)
            J=d["X"]@Y/100
            Jb=.99*np.eye(10)+.01*J
            # Nonnormal transient growth over up to 1000 coefficient updates.
            # Also use diagonal physical coefficient scale to disclose basis dependence.
            diag=np.maximum(np.abs(d["coeff"][-1]),100.)
            Jscaled=Jb*diag[None,:]/diag[:,None]
            def transient(M):
                Z=np.eye(10);peak=1.;at=0
                for k in range(1,1001):
                    Z=Z@M;v=float(np.linalg.norm(Z,2))
                    if v>peak:peak=v;at=k
                return dict(peak=peak,step=at,norm2_one=float(np.linalg.norm(M,2)))
            return dict(loop_matrix=J.tolist(),spectral_radius=float(max(abs(np.linalg.eigvals(J)))),
                relaxed_spectral_radius=float(max(abs(np.linalg.eigvals(Jb)))),
                raw_basis_transient=transient(Jb),scaled_basis_transient=transient(Jscaled),**cl)
        loop_base=loop(base);loop_trial=loop(B)
        # Store per unit coefficient, NOT per 100; immutable map data.
        np.savez_compressed(target,delta_target=Delta/100,delta_steady=DeltaS/100,delta_bdf=DeltaB/100,
                           target_map=B/100,xy=P.xy,alpha=alpha)
        rep=dict(case=case,scope="frozen inverse response, NOT nonlinear stability",
            baseline=loop_base,candidate=loop_trial,max_velocity_map_change_per_unit=mx(Delta[:2*n])/100,
            max_pressure_map_change_per_unit=mx(Delta[2*n:])/100,
            training=[json.loads((out/case/f"basis_{k+1:02d}.json").read_text()) for k in range(10)])
        dump(out/case/"map_audit.json",rep)
        (out/case/"MAP_SHA256.txt").write_text(f"{sha(target)}  candidate_map.npz\n")
    print(case,"map merged",flush=True)
def test_coeffs(d):
    # 10 training mode controls; two exact mixed controls; 18 held-out synthetic
    # combinations, no claim that random mixtures represent actual NS flows.
    rng=np.random.default_rng(10500)
    mix=rng.normal(size=(18,10));mix/=np.linalg.norm(mix,axis=1)[:,None]
    # Realistic coefficient magnitude envelope, not fitting to mature fields.
    scale=np.maximum(np.abs(d["coeff"][-1]),100.)
    mix*=scale[None,:]
    c=np.vstack([100*np.eye(10),d["coeff"][10:12],mix,d["actual"]])
    labels=[f"unit_{i+1:02d}" for i in range(10)]+["classical","HN5"]+[f"mixed_{i+1:02d}" for i in range(18)]+["actual_t0p4","actual_t0p8"]
    req(c.shape==(32,10),"evaluation count")
    return labels,c
def volume_div(P,f,order=48):
    return tc.strong_div_rms(P,f,"fluid",order),tc.strong_cut_div_rms(P,f,order)
def full_metrics(P,N,D,G,p,f,c,q,w,bf=None,manufactured=False):
    m=np.diag(N["M"])[p];vel=flat(f[:,:2])
    ans=ta.wall_metrics(P,f,c,q,w,bf)
    for name,M in [("OPDIV",D),("CDTP",G)]:
        ans[name+"_RMS_s_inv"]=tc.weighted_rms((M@vel)[p],m)
    ans["physical_div_RMS_s_inv"],ans["physical_cut_div_RMS_s_inv"]=volume_div(P,f)
    if manufactured:ans["volume"]=ta.volume_metrics(P,f,c,32)
    return ans
def evaluate(args):
    out=args.out;check(out);case=args.case
    rank=args.rank if args.rank is not None else int(os.environ["SLURM_PROCID"])
    req(0<=rank<32,"eval rank")
    target=out/case/f"test_{rank:02d}.json"
    req(not target.exists(),"test exists")
    mp=out/case/"candidate_map.npz"
    req(sha(mp)==(out/case/"MAP_SHA256.txt").read_text().split()[0],"candidate map hash")
    P=ta.Patch();N=P.assemble("native",9);D=tc.div_matrix(P,"native",9)
    G=np.hstack([N["Gz"].T,N["Gr"].T])
    with np.load(out/"design_input.npz") as d,np.load(mp) as mm:
        labels,coeffs=test_coeffs(d);c=coeffs[rank];label=labels[rank]
        fixed,p,v=fixed_indices(P,d["mask"]);n=P.n
        dt=mm["delta_target"]@c;ds=mm["delta_steady"]@c;db=mm["delta_bdf"]@c
        req(mx(dt[np.r_[P.outer,P.outer,P.outer]])==0,"target outer changed")
        bf=None
        if rank==30 and (out/"bf_reference_t0p4.npz").exists():
            with np.load(out/"bf_reference_t0p4.npz") as f:bf=tuple(f[k] for k in ("mu","w","wall"))
        if rank>=30:
            base=d["fields"][rank-6];trial=base+unflat(db,n)
            _,H,Gm=response_factory(P,N,fixed,p,v,False)
            closure=norm(H[v]@db[:2*n]+Gm[v]@db[2*n:])/max(norm(H[v]@db[:2*n])+norm(Gm[v]@db[2*n:]),1e-30)
            values={"actual_base":base,"actual_trial":trial}
            # Re-equilibrate coefficients in the SAME frozen affine model. This
            # is not a time-integrated or nonlinear closed-loop simulation.
            solve_b,_,_=response_factory(P,N,fixed,p,v,False)
            Z=mm["target_map"].copy()
            Z[np.r_[P.outer,P.outer,P.outer]]=0
            sh=np.average(Z[2*n:][d["cage"]],axis=0,weights=d["mass"][d["cage"]])
            Z[2*n:][P.inside]-=sh
            Y,_=solve_b(Z)
            J=d["X"]@Y
            C=np.eye(10)-J
            cond=float(np.linalg.cond(C))
            fp={"condition_I_minus_J":cond if np.isfinite(cond) else None,"scope":"frozen RHS and outer values only"}
            if np.isfinite(cond) and cond<1e12:
                dc=np.linalg.solve(C,d["X"]@flat(trial)-c)
                c_new=c+dc
                z=flat(trial)+Y@dc
                fp.update(relative_coefficient_update=norm(dc)/max(norm(c),1e-30),
                          coefficients=c_new.tolist(),
                          extraction_closure_relative=rel(d["X"]@z,c_new))
                values["actual_fixedpoint"]=unflat(z,n)
            scope="actual mature snapshot; fixed RHS, outer values, BDF2 response; no history or nonlinear feedback update"
        else:
            B=d["B"]@(c/100);S=d["S"]@(c/100)
            values={"target_base":unflat(B,n),"target_trial":unflat(B+dt,n),
                    "steady_base":unflat(S,n),"steady_trial":unflat(S+ds,n)}
            _,H,Gm=response_factory(P,N,fixed,p,v,True)
            closure=norm(H[v]@ds[:2*n]+Gm[v]@ds[2*n:])/max(norm(H[v]@ds[:2*n])+norm(Gm[v]@ds[2*n:]),1e-30)
            scope="exact exterior Lamb target and native masked zero-source decoupled steady BVP; not monolithic Stokes"
        # For zero perturbation the denominator is zero but residual is exactly zero.
        metrics={k:full_metrics(P,N,D,G,p,f,c_new if k=="actual_fixedpoint" else c,
                     d["q"],d["w"],bf,rank<30) for k,f in values.items()}
        rep=dict(case=case,label=label,rank=rank,scope=scope,coeff=c.tolist(),
            momentum_increment_relative_closure=closure,metrics=metrics)
        if rank>=30:rep["frozen_fixed_point"]=fp
        dump(target,rep)
        # retain actual snapshots and named exact HN5 control for independent reanalysis
        if rank in (10,11,30,31):np.savez_compressed(target.with_suffix(".npz"),xy=P.xy,coeff=c,**values)
    print(case,label,"COMPLETE",flush=True)
def analyze(args):
    out=args.out;check(out)
    names=[args.case] if args.case else list(CASES);res={}
    critical=["Un_RMS","Ut_RMS","max_Un","max_Ut","OPDIV_RMS_s_inv","CDTP_RMS_s_inv","physical_div_RMS_s_inv",
              "physical_cut_div_RMS_s_inv","wall_divergence_RMS_s_inv","pressure_gauge_free_RMS_vs_Lamb_Pa",
              "normal_gradient_RMS_vs_Lamb_Pa_m","wall_compat_0_12_Pa_m","shear_RMS_vs_Lamb_Pa",
              "traction_RMS_vs_Lamb_Pa","coefficient_relative_vs_applied"]
    for case in names:
        folder=out/case
        trials=[json.loads((folder/f"test_{i:02d}.json").read_text()) for i in range(32)]
        map_audit=json.loads((folder/"map_audit.json").read_text())
        stats={}
        for typ in ("target","steady","actual"):
            relevant=[t for t in trials if typ+"_base" in t["metrics"]]
            subset=[t for t in relevant if t["rank"]>=10] # mixed and actual, no training unit control
            stats[typ]={}
            for key in critical:
                ratios=[t["metrics"][typ+"_trial"][key]/max(t["metrics"][typ+"_base"][key],1e-30) for t in subset]
                stats[typ][key]=dict(median_ratio=float(np.median(ratios)),worst_ratio=max(ratios),
                    improved=sum(r<1-1e-6 for r in ratios),tests=len(ratios))
        # A deliberately strict promotion screen. Not a proof of production stability.
        # Must improve both actual divergence measures, retain wall/extraction, and avoid
        # worsening held-out steady fields. No external BF data used in map fitting.
        actual_checks={}
        for t in trials[-2:]:
            b=t["metrics"]["actual_base"];z=t["metrics"]["actual_trial"]
            keys=("Un_RMS","Ut_RMS","max_Un","max_Ut","OPDIV_RMS_s_inv","CDTP_RMS_s_inv",
                  "physical_div_RMS_s_inv","physical_cut_div_RMS_s_inv","wall_compat_0_12_Pa_m",
                  "traction_RMS_vs_Lamb_Pa","coefficient_relative_vs_applied")
            actual_checks[t["label"]]={k:z[k]<=b[k]*(1+1e-6)+1e-12 for k in keys}
            actual_checks[t["label"]]["both_divergences_improved"]=all(z[k]<.99*b[k] for k in ("CDTP_RMS_s_inv","physical_div_RMS_s_inv"))
        # Mixed test constraints: no more than 1% increase in important metrics.
        mixed_keys=("Un_RMS","Ut_RMS","CDTP_RMS_s_inv","physical_div_RMS_s_inv",
                    "normal_gradient_RMS_vs_Lamb_Pa_m","coefficient_relative_vs_applied")
        mixed_pass=all(stats[typ][k]["worst_ratio"]<=1.01 for typ in ("target","steady") for k in mixed_keys)
        baseline=map_audit["baseline"];candidate=map_audit["candidate"]
        loop_pass=(candidate["relaxed_spectral_radius"]<1 and candidate["scaled_basis_transient"]["peak"]<=baseline["scaled_basis_transient"]["peak"]*1.01)
        all_fit=all(x["admissible"] for x in map_audit["training"])
        promotion=bool(all_fit and mixed_pass and loop_pass and all(all(v.values()) for v in actual_checks.values()))
        res[case]=dict(training_admissible=sum(x["admissible"] for x in map_audit["training"]),
            heldout=stats,actual_checks=actual_checks,mixed_pass=mixed_pass,loop_pass=loop_pass,
            promotion_screen=promotion,scope="offline screen only, production tests still required",
            named={t["label"]:t["metrics"] for t in trials if t["rank"] in (10,11,30,31)},
            max_momentum_closure=max(t["momentum_increment_relative_closure"] for t in trials),
            map_audit=map_audit)
        dump(folder/"case_summary.json",res[case])
        (folder/"TE_COMPLETE").write_text("10 basis fits; 32 evaluations; 0 CFD steps\n")
    if not args.case:dump(out/"Stage10E_summary.json",dict(scope=__doc__,cases=res))
    print("Stage10E analysis complete:",names,flush=True)
def collect(args):
    out=args.out;req(not args.archive.exists(),"archive exists")
    with tarfile.open(args.archive,"w:gz") as t:t.add(out,arcname=out.name)
    print(args.archive,args.archive.stat().st_size)
def main():
    p=argparse.ArgumentParser(description=__doc__);s=p.add_subparsers(dest="cmd",required=True)
    for cmd in ("prepare","check","fit","merge","evaluate","analyze","collect"):
        a=s.add_parser(cmd);a.add_argument("--out",type=Path,required=True)
        if cmd=="prepare":
            a.add_argument("--previous",type=Path,required=True);a.add_argument("--bf",type=Path)
        if cmd in ("fit","merge","evaluate","analyze"):
            a.add_argument("--case",choices=CASES,required=cmd!="analyze")
        if cmd in ("fit","evaluate"):a.add_argument("--rank",type=int)
        if cmd=="collect":a.add_argument("--archive",type=Path,required=True)
    a=p.parse_args()
    if a.cmd=="check":check(a.out);print("Stage10E checksum PASS")
    else:globals()[a.cmd](a)
if __name__=="__main__":main()
